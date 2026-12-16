#include "MzmlWriter.h"
#include "MzmlBinaryCodec.h"
#include "MzmlWriterSupport.h"

#include <QBuffer>
#include <QCryptographicHash>
#include <QHash>
#include <QSaveFile>
#include <QSet>
#include <QStringList>
#include <QXmlStreamWriter>
#include <cmath>
#include <limits>

namespace ms {
namespace {

using mzml_writer_detail::activationAccessionForMethod;
using mzml_writer_detail::writeCvParam;

bool isCancelled(const std::atomic<bool>* cancelFlag) {
    return cancelFlag && cancelFlag->load(std::memory_order_relaxed);
}

} // namespace

MSExportResult MzmlWriter::writeBytes(const MSExperiment& experiment,
                                      QByteArray& outBytes,
                                      const MSExportOptions& options,
                                      const std::atomic<bool>* cancelFlag) {
    MSExportResult res;
    outBytes.clear();
    if (isCancelled(cancelFlag)) {
        res.error = QStringLiteral("Export cancelled");
        return res;
    }

    // Reserve source IDs before generating replacements so unique IDs keep their spelling,
    // while keeping sourceIdCounts strictly reflecting original spectrum IDs for spectrumRef checks.
    QHash<QString, qsizetype> sourceIdCounts;
    QSet<QString> reservedIds;
    for (const MSSpectrum& spec : experiment.spectra) {
        if (!spec.id.isEmpty()) {
            ++sourceIdCounts[spec.id];
            reservedIds.insert(spec.id);
        }
    }
    std::vector<QString> spectrumIds(experiment.spectra.size());
    for (size_t i = 0; i < experiment.spectra.size(); ++i) {
        const QString& id = experiment.spectra[i].id;
        if (!id.isEmpty() && sourceIdCounts.value(id) == 1) {
            spectrumIds[i] = id;
        } else if (id.isEmpty()) {
            const QString fallback = QStringLiteral("scan=%1").arg(i + 1);
            if (!reservedIds.contains(fallback)) {
                reservedIds.insert(fallback);
                spectrumIds[i] = fallback;
            }
        }
    }
    size_t nextId = 0;
    for (QString& id : spectrumIds) {
        if (!id.isEmpty()) continue;
        do {
            id = QStringLiteral("index=%1").arg(nextId++);
        } while (reservedIds.contains(id));
        reservedIds.insert(id);
    }

    // Check for metadata loss before and during serialization
    int duplicateIdCount = 0;
    int emptyIdCount = 0;
    for (size_t i = 0; i < experiment.spectra.size(); ++i) {
        const QString& id = experiment.spectra[i].id;
        if (id.isEmpty()) ++emptyIdCount;
        else if (spectrumIds[i] != id) ++duplicateIdCount;
    }
    if (duplicateIdCount > 0 || emptyIdCount > 0) {
        res.metadataLossWarnings.append(
            QStringLiteral("%1 spectrum ID(s) were regenerated on export (%2 duplicated source ID(s), %3 empty); "
                           "the original IDs are not preserved for those spectra.")
                .arg(duplicateIdCount + emptyIdCount)
                .arg(duplicateIdCount)
                .arg(emptyIdCount));
    }
    if (!experiment.softwareProvenance.isEmpty()) {
        res.metadataLossWarnings.append(
            QStringLiteral("Source software provenance [%1] was not written; the output lists QtSketch only.")
                .arg(experiment.softwareProvenance.join(QStringLiteral("; "))));
    }
    if (!experiment.processingProvenance.isEmpty()) {
        res.metadataLossWarnings.append(
            QStringLiteral("Source processing provenance [%1] was not written; the output records only the QtSketch conversion step.")
                .arg(experiment.processingProvenance.join(QStringLiteral("; "))));
    }
    int ceUnitUnstated = 0;
    if (!experiment.extraMetadata.isEmpty()) {
        QStringList keys = experiment.extraMetadata.keys();
        res.metadataLossWarnings.append(
            QStringLiteral("Experiment-level non-mzML metadata [%1] has no standard PSI-MS CV mapping and was omitted from standard CV elements.")
                .arg(keys.join(QStringLiteral(", "))));
    }

    for (size_t si = 0; si < experiment.spectra.size(); ++si) {
        const MSSpectrum& spec = experiment.spectra[si];
        const QString specLabel = spec.id.isEmpty() ? QStringLiteral("index=%1").arg(si) : spec.id;
        if (spec.peaks.size() > static_cast<size_t>(MzmlBinaryCodec::kMaxPointsPerSpectrum)) {
            res.error = QStringLiteral("Cannot export spectrum '%1': peak count (%2) exceeds maximum supported (%3)")
                            .arg(specLabel)
                            .arg(spec.peaks.size())
                            .arg(MzmlBinaryCodec::kMaxPointsPerSpectrum);
            return res;
        }

        int annotatedPeakCount = 0;
        for (const MSPeak& pk : spec.peaks) {
            if (!std::isfinite(pk.mz) || !std::isfinite(pk.intensity) || pk.mz < 0.0 || pk.intensity < 0.0) {
                res.error = QStringLiteral("Cannot export spectrum '%1': invalid peak (m/z=%2, intensity=%3)")
                                .arg(specLabel)
                                .arg(pk.mz)
                                .arg(pk.intensity);
                return res;
            }
            if (!pk.annotation.isEmpty()) {
                ++annotatedPeakCount;
            }
        }
        if (annotatedPeakCount > 0) {
            res.metadataLossWarnings.append(
                QStringLiteral("Spectrum '%1': %2 inline peak annotation(s) have no standard 2-array mzML representation and were omitted.")
                    .arg(specLabel)
                    .arg(annotatedPeakCount));
        }

        if (!spec.extraMetadata.isEmpty()) {
            QStringList droppedArrays;
            QStringList nonCvKeys;
            for (auto it = spec.extraMetadata.cbegin(); it != spec.extraMetadata.cend(); ++it) {
                if (it.key().startsWith(QLatin1String("supplementary_array:"))) {
                    droppedArrays.append(it.key().mid(20));
                } else {
                    nonCvKeys.append(it.key());
                }
            }
            if (!droppedArrays.isEmpty()) {
                res.metadataLossWarnings.append(
                    QStringLiteral("Spectrum '%1': supplementary binary arrays [%2] were not retained in canonical m/z-intensity export.")
                        .arg(specLabel, droppedArrays.join(QStringLiteral(", "))));
            }
            if (!nonCvKeys.isEmpty()) {
                res.metadataLossWarnings.append(
                    QStringLiteral("Spectrum '%1': format-specific metadata [%2] has no standard PSI-MS CV mapping (written only as <userParam>).")
                        .arg(specLabel, nonCvKeys.join(QStringLiteral(", "))));
            }
        }

        if (spec.hasRetentionTime && !std::isfinite(spec.retentionTimeSeconds)) {
            res.error = QStringLiteral("Cannot export spectrum '%1': non-finite retention time").arg(specLabel);
            return res;
        }
        for (const MSPrecursorInfo& prec : spec.precursors) {
            if (!prec.spectrumRef.isEmpty() && sourceIdCounts.value(prec.spectrumRef) != 1) {
                // The reference cannot be resolved in this file; it is omitted when writing.
                res.metadataLossWarnings.append(
                    QStringLiteral("Spectrum '%1': %2 precursor spectrum reference '%3' was omitted from the export.")
                        .arg(specLabel,
                             sourceIdCounts.contains(prec.spectrumRef) ? QStringLiteral("ambiguous")
                                                                       : QStringLiteral("unresolved"),
                             prec.spectrumRef));
            }
            const bool writeLower = prec.hasIsolationLowerOffset ||
                                    (prec.hasIsolationOffsets && !prec.hasIsolationUpperOffset);
            const bool writeUpper = prec.hasIsolationUpperOffset ||
                                    (prec.hasIsolationOffsets && !prec.hasIsolationLowerOffset);
            if ((prec.hasIsolationTargetMz && !std::isfinite(prec.isolationTargetMz)) ||
                (writeLower && !std::isfinite(prec.isolationLowerOffset)) ||
                (writeUpper && !std::isfinite(prec.isolationUpperOffset)) ||
                (prec.hasSelectedIonMz && (!std::isfinite(prec.selectedIonMz) || prec.selectedIonMz <= 0.0)) ||
                (prec.hasPeakIntensity && !std::isfinite(prec.peakIntensity)) ||
                (prec.hasCollisionEnergy && !std::isfinite(prec.collisionEnergy))) {
                res.error = QStringLiteral("Cannot export spectrum '%1': invalid precursor metadata scalar")
                                .arg(specLabel);
                return res;
            }
            if (prec.hasCollisionEnergy && prec.collisionEnergyUnit.isEmpty()) {
                ++ceUnitUnstated;
            }
            QString dummyName;
            if (!prec.activationMethod.isEmpty() && activationAccessionForMethod(prec, dummyName).isEmpty()) {
                res.metadataLossWarnings.append(
                    QStringLiteral("Spectrum '%1': unrecognized activation method '%2' has no standard PSI-MS CV accession.")
                        .arg(specLabel, prec.activationMethod));
            }
            if (prec.hasCollisionEnergy && !prec.collisionEnergyUnit.isEmpty() &&
                prec.collisionEnergyUnit != QLatin1String("%") &&
                prec.collisionEnergyUnit.compare(QLatin1String("eV"), Qt::CaseInsensitive) != 0 &&
                prec.collisionEnergyUnit.compare(QLatin1String("electronvolt"), Qt::CaseInsensitive) != 0) {
                res.metadataLossWarnings.append(
                    QStringLiteral("Spectrum '%1': collision energy unit '%2' has no standard PSI-MS/UO mapping; the value was written as a userParam without a unit.")
                        .arg(specLabel, prec.collisionEnergyUnit));
            }
        }
    }

    if (ceUnitUnstated > 0) {
        res.metadataLossWarnings.append(
            QStringLiteral("%1 precursor(s) have a collision energy whose unit was not stated; it was written as a userParam without a unit.")
                .arg(ceUnitUnstated));
    }

    // Build core <mzML> body using QXmlStreamWriter so all text/attributes are properly escaped.
    QByteArray mzmlCore;
    QBuffer buf(&mzmlCore);
    buf.open(QIODevice::WriteOnly);

    QXmlStreamWriter w(&buf);
    w.setAutoFormatting(true);
    w.setAutoFormattingIndent(2);

    if (!options.indexed) {
        w.writeStartDocument(QStringLiteral("1.0"));
    }

    w.writeStartElement(QStringLiteral("mzML"));
    w.writeDefaultNamespace(QStringLiteral("http://psi.hupo.org/ms/mzml"));
    w.writeNamespace(QStringLiteral("http://www.w3.org/2001/XMLSchema-instance"), QStringLiteral("xsi"));
    w.writeAttribute(QStringLiteral("http://www.w3.org/2001/XMLSchema-instance"),
                     QStringLiteral("schemaLocation"),
                     QStringLiteral("http://psi.hupo.org/ms/mzml http://psidev.info/files/ms/mzML/xsd/mzML1.1.0.xsd"));
    w.writeAttribute(QStringLiteral("id"), experiment.id.isEmpty() ? QStringLiteral("qtsketch_ms_export") : experiment.id);
    w.writeAttribute(QStringLiteral("version"), QStringLiteral("1.1.0"));

    // cvList
    w.writeStartElement(QStringLiteral("cvList"));
    w.writeAttribute(QStringLiteral("count"), QStringLiteral("2"));
    w.writeEmptyElement(QStringLiteral("cv"));
    w.writeAttribute(QStringLiteral("id"), QStringLiteral("MS"));
    w.writeAttribute(QStringLiteral("fullName"), QStringLiteral("Proteomics Standards Initiative Mass Spectrometry Ontology"));
    w.writeAttribute(QStringLiteral("version"), QStringLiteral("4.1.0"));
    w.writeAttribute(QStringLiteral("URI"), QStringLiteral("https://raw.githubusercontent.com/HUPO-PSI/psi-ms-CV/master/psi-ms.obo"));
    w.writeEmptyElement(QStringLiteral("cv"));
    w.writeAttribute(QStringLiteral("id"), QStringLiteral("UO"));
    w.writeAttribute(QStringLiteral("fullName"), QStringLiteral("Unit Ontology"));
    w.writeAttribute(QStringLiteral("version"), QStringLiteral("09:04:2014"));
    w.writeAttribute(QStringLiteral("URI"), QStringLiteral("http://obo.cvs.sourceforge.net/viewvc/obo/obo/ontology/phenotype/unit.obo"));
    w.writeEndElement(); // cvList

    // fileDescription
    w.writeStartElement(QStringLiteral("fileDescription"));
    w.writeStartElement(QStringLiteral("fileContent"));
    bool hasMs1 = false;
    bool hasMsn = false;
    for (const MSSpectrum& s : experiment.spectra) {
        if (s.msLevel <= 1) hasMs1 = true;
        else hasMsn = true;
    }
    if (hasMs1 || experiment.spectra.empty()) {
        writeCvParam(w, QStringLiteral("MS:1000579"), QStringLiteral("MS1 spectrum"));
    }
    if (hasMsn) {
        writeCvParam(w, QStringLiteral("MS:1000580"), QStringLiteral("MSn spectrum"));
    }
    w.writeEndElement(); // fileContent
    w.writeEndElement(); // fileDescription

    // softwareList
    w.writeStartElement(QStringLiteral("softwareList"));
    w.writeAttribute(QStringLiteral("count"), QStringLiteral("1"));
    w.writeStartElement(QStringLiteral("software"));
    w.writeAttribute(QStringLiteral("id"), QStringLiteral("QtSketch_MS"));
    w.writeAttribute(QStringLiteral("version"), QStringLiteral("0.1"));
    writeCvParam(w, QStringLiteral("MS:1000799"), QStringLiteral("custom unreleased software tool"), QStringLiteral("QtSketch"));
    w.writeEndElement(); // software
    w.writeEndElement(); // softwareList

    // instrumentConfigurationList
    w.writeStartElement(QStringLiteral("instrumentConfigurationList"));
    w.writeAttribute(QStringLiteral("count"), QStringLiteral("1"));
    w.writeStartElement(QStringLiteral("instrumentConfiguration"));
    w.writeAttribute(QStringLiteral("id"), QStringLiteral("IC1"));
    writeCvParam(w,
                 QStringLiteral("MS:1000031"),
                 experiment.instrumentModel.isEmpty() ? QStringLiteral("instrument model") : experiment.instrumentModel);
    w.writeEndElement(); // instrumentConfiguration
    w.writeEndElement(); // instrumentConfigurationList

    // dataProcessingList
    w.writeStartElement(QStringLiteral("dataProcessingList"));
    w.writeAttribute(QStringLiteral("count"), QStringLiteral("1"));
    w.writeStartElement(QStringLiteral("dataProcessing"));
    w.writeAttribute(QStringLiteral("id"), QStringLiteral("DP1"));
    w.writeStartElement(QStringLiteral("processingMethod"));
    w.writeAttribute(QStringLiteral("order"), QStringLiteral("1"));
    w.writeAttribute(QStringLiteral("softwareRef"), QStringLiteral("QtSketch_MS"));
    writeCvParam(w, QStringLiteral("MS:1000544"), QStringLiteral("Conversion to mzML"));
    w.writeEndElement(); // processingMethod
    w.writeEndElement(); // dataProcessing
    w.writeEndElement(); // dataProcessingList

    // run + spectrumList
    w.writeStartElement(QStringLiteral("run"));
    w.writeAttribute(QStringLiteral("id"), QStringLiteral("run_1"));
    w.writeAttribute(QStringLiteral("defaultInstrumentConfigurationRef"), QStringLiteral("IC1"));

    w.writeStartElement(QStringLiteral("spectrumList"));
    w.writeAttribute(QStringLiteral("count"), QString::number(experiment.spectra.size()));
    w.writeAttribute(QStringLiteral("defaultDataProcessingRef"), QStringLiteral("DP1"));

    for (size_t i = 0; i < experiment.spectra.size(); ++i) {
        if (isCancelled(cancelFlag)) {
            res.error = QStringLiteral("Export cancelled");
            return res;
        }
        const MSSpectrum& spec = experiment.spectra[i];
        const QString& specId = spectrumIds[i];

        w.writeStartElement(QStringLiteral("spectrum"));
        w.writeAttribute(QStringLiteral("index"), QString::number(i));
        w.writeAttribute(QStringLiteral("id"), specId);
        w.writeAttribute(QStringLiteral("defaultArrayLength"), QString::number(spec.peaks.size()));

        writeCvParam(w,
                     spec.msLevel <= 1 ? QStringLiteral("MS:1000579") : QStringLiteral("MS:1000580"),
                     spec.msLevel <= 1 ? QStringLiteral("MS1 spectrum") : QStringLiteral("MSn spectrum"));
        writeCvParam(w, QStringLiteral("MS:1000511"), QStringLiteral("ms level"), QString::number(std::max(1, spec.msLevel)));

        if (spec.representation == MSSpectrumRepresentation::Profile) {
            // Preserve profile representation explicitly — never flatten to centroid.
            writeCvParam(w, QStringLiteral("MS:1000128"), QStringLiteral("profile spectrum"));
        } else if (spec.representation == MSSpectrumRepresentation::Centroid) {
            writeCvParam(w, QStringLiteral("MS:1000127"), QStringLiteral("centroid spectrum"));
        }

        if (spec.polarity == MSPolarity::Positive) {
            writeCvParam(w, QStringLiteral("MS:1000130"), QStringLiteral("positive scan"));
        } else if (spec.polarity == MSPolarity::Negative) {
            writeCvParam(w, QStringLiteral("MS:1000129"), QStringLiteral("negative scan"));
        }

        if (!spec.title.isEmpty()) {
            writeCvParam(w, QStringLiteral("MS:1000796"), QStringLiteral("spectrum title"), spec.title);
        }
        if (spec.hasTic && std::isfinite(spec.tic)) {
            writeCvParam(w, QStringLiteral("MS:1000285"), QStringLiteral("total ion current"), QString::number(spec.tic, 'g', 17));
        }
        if (spec.hasBasePeakMz && std::isfinite(spec.basePeakMz)) {
            writeCvParam(w, QStringLiteral("MS:1000504"), QStringLiteral("base peak m/z"),
                         QString::number(spec.basePeakMz, 'g', 17),
                         QStringLiteral("MS"), QStringLiteral("MS:1000040"), QStringLiteral("m/z"));
        }
        if (spec.hasBasePeakIntensity && std::isfinite(spec.basePeakIntensity)) {
            writeCvParam(w, QStringLiteral("MS:1000505"), QStringLiteral("base peak intensity"),
                         QString::number(spec.basePeakIntensity, 'g', 17));
        }

        for (auto it = spec.extraMetadata.cbegin(); it != spec.extraMetadata.cend(); ++it) {
            if (it.key().startsWith(QLatin1String("supplementary_array:"))) continue;
            w.writeEmptyElement(QStringLiteral("userParam"));
            w.writeAttribute(QStringLiteral("name"), it.key());
            w.writeAttribute(QStringLiteral("value"), it.value());
        }

        // scanList
        w.writeStartElement(QStringLiteral("scanList"));
        w.writeAttribute(QStringLiteral("count"), QStringLiteral("1"));
        writeCvParam(w, QStringLiteral("MS:1000795"), QStringLiteral("no combination"));
        w.writeStartElement(QStringLiteral("scan"));
        if (spec.hasRetentionTime) {
            writeCvParam(w,
                         QStringLiteral("MS:1000016"),
                         QStringLiteral("scan start time"),
                         QString::number(spec.retentionTimeSeconds, 'g', 17),
                         QStringLiteral("UO"),
                         QStringLiteral("UO:0000010"),
                         QStringLiteral("second"));
        }
        w.writeEndElement(); // scan
        w.writeEndElement(); // scanList

        // precursorList
        if (!spec.precursors.empty()) {
            w.writeStartElement(QStringLiteral("precursorList"));
            w.writeAttribute(QStringLiteral("count"), QString::number(spec.precursors.size()));
            for (const MSPrecursorInfo& prec : spec.precursors) {
                w.writeStartElement(QStringLiteral("precursor"));
                if (!prec.spectrumRef.isEmpty() && sourceIdCounts.value(prec.spectrumRef) == 1) {
                    w.writeAttribute(QStringLiteral("spectrumRef"), prec.spectrumRef);
                }

                const bool writeLower = prec.hasIsolationLowerOffset ||
                                        (prec.hasIsolationOffsets && !prec.hasIsolationUpperOffset);
                const bool writeUpper = prec.hasIsolationUpperOffset ||
                                        (prec.hasIsolationOffsets && !prec.hasIsolationLowerOffset);
                if (prec.hasIsolationTargetMz || writeLower || writeUpper) {
                    w.writeStartElement(QStringLiteral("isolationWindow"));
                    if (prec.hasIsolationTargetMz) {
                        writeCvParam(w, QStringLiteral("MS:1000827"), QStringLiteral("isolation window target m/z"),
                                     QString::number(prec.isolationTargetMz, 'g', 17),
                                     QStringLiteral("MS"), QStringLiteral("MS:1000040"), QStringLiteral("m/z"));
                    }
                    if (writeLower) {
                        writeCvParam(w, QStringLiteral("MS:1000828"), QStringLiteral("isolation window lower offset"),
                                     QString::number(prec.isolationLowerOffset, 'g', 17),
                                     QStringLiteral("MS"), QStringLiteral("MS:1000040"), QStringLiteral("m/z"));
                    }
                    if (writeUpper) {
                        writeCvParam(w, QStringLiteral("MS:1000829"), QStringLiteral("isolation window upper offset"),
                                     QString::number(prec.isolationUpperOffset, 'g', 17),
                                     QStringLiteral("MS"), QStringLiteral("MS:1000040"), QStringLiteral("m/z"));
                    }
                    w.writeEndElement(); // isolationWindow
                }

                if (prec.hasSelectedIonMz || prec.hasChargeState || prec.hasPeakIntensity) {
                    w.writeStartElement(QStringLiteral("selectedIonList"));
                    w.writeAttribute(QStringLiteral("count"), QStringLiteral("1"));
                    w.writeStartElement(QStringLiteral("selectedIon"));
                    if (prec.hasSelectedIonMz) {
                        writeCvParam(w, QStringLiteral("MS:1000744"), QStringLiteral("selected ion m/z"),
                                     QString::number(prec.selectedIonMz, 'g', 17),
                                     QStringLiteral("MS"), QStringLiteral("MS:1000040"), QStringLiteral("m/z"));
                    }
                    if (prec.hasChargeState) {
                        writeCvParam(w, QStringLiteral("MS:1000041"), QStringLiteral("charge state"),
                                     QString::number(prec.chargeState));
                    }
                    if (prec.hasPeakIntensity) {
                        writeCvParam(w, QStringLiteral("MS:1000042"), QStringLiteral("peak intensity"),
                                     QString::number(prec.peakIntensity, 'g', 17));
                    }
                    w.writeEndElement(); // selectedIon
                    w.writeEndElement(); // selectedIonList
                }

                w.writeStartElement(QStringLiteral("activation"));
                QString actName;
                const QString actAcc = activationAccessionForMethod(prec, actName);
                if (!actAcc.isEmpty()) {
                    writeCvParam(w, actAcc, actName);
                }
                if (prec.hasCollisionEnergy) {
                    const QString ceValue = QString::number(prec.collisionEnergy, 'g', 17);
                    const bool isEv = prec.collisionEnergyUnit.compare(QLatin1String("eV"), Qt::CaseInsensitive) == 0 ||
                                      prec.collisionEnergyUnit.compare(QLatin1String("electronvolt"), Qt::CaseInsensitive) == 0;
                    if (isEv) {
                        writeCvParam(w, QStringLiteral("MS:1000045"), QStringLiteral("collision energy"), ceValue,
                                     QStringLiteral("UO"), QStringLiteral("UO:0000266"), QStringLiteral("electronvolt"));
                    } else if (prec.collisionEnergyUnit == QLatin1String("%")) {
                        writeCvParam(w, QStringLiteral("MS:1000138"), QStringLiteral("normalized collision energy"), ceValue,
                                     QStringLiteral("UO"), QStringLiteral("UO:0000187"), QStringLiteral("percent"));
                    } else {
                        // Unit unknown or unmapped: do not claim eV.
                        w.writeEmptyElement(QStringLiteral("userParam"));
                        w.writeAttribute(QStringLiteral("name"), QStringLiteral("collision energy"));
                        w.writeAttribute(QStringLiteral("value"), ceValue);
                    }
                }
                w.writeEndElement(); // activation
                w.writeEndElement(); // precursor
            }
            w.writeEndElement(); // precursorList
        }

        // binaryDataArrayList (m/z + intensity); promote to 64-bit if any value overflows float32
        bool specUse64Mz = options.use64BitMz;
        bool specUse64Int = options.use64BitIntensity;
        std::vector<double> mzVec(spec.peaks.size());
        std::vector<double> intVec(spec.peaks.size());
        constexpr double kMaxFloat32 = static_cast<double>(std::numeric_limits<float>::max());
        for (size_t pi = 0; pi < spec.peaks.size(); ++pi) {
            mzVec[pi] = spec.peaks[pi].mz;
            intVec[pi] = spec.peaks[pi].intensity;
            if (!specUse64Mz && (!std::isfinite(mzVec[pi]) || std::fabs(mzVec[pi]) > kMaxFloat32)) {
                specUse64Mz = true;
            }
            if (!specUse64Int && (!std::isfinite(intVec[pi]) || std::fabs(intVec[pi]) > kMaxFloat32)) {
                specUse64Int = true;
            }
        }
        const QByteArray mzB64 = MzmlBinaryCodec::encodeBase64Floats(mzVec, specUse64Mz, options.zlibCompress);
        const QByteArray intB64 = MzmlBinaryCodec::encodeBase64Floats(intVec, specUse64Int, options.zlibCompress);
        if (!spec.peaks.empty() && (mzB64.isEmpty() || intB64.isEmpty())) {
            res.error = QStringLiteral("Cannot export spectrum '%1': binary encoding failed").arg(specId);
            return res;
        }

        w.writeStartElement(QStringLiteral("binaryDataArrayList"));
        w.writeAttribute(QStringLiteral("count"), QStringLiteral("2"));

        // 1) m/z array
        w.writeStartElement(QStringLiteral("binaryDataArray"));
        w.writeAttribute(QStringLiteral("encodedLength"), QString::number(mzB64.size()));
        writeCvParam(w,
                     specUse64Mz ? QStringLiteral("MS:1000523") : QStringLiteral("MS:1000521"),
                     specUse64Mz ? QStringLiteral("64-bit float") : QStringLiteral("32-bit float"));
        writeCvParam(w,
                     options.zlibCompress ? QStringLiteral("MS:1000574") : QStringLiteral("MS:1000576"),
                     options.zlibCompress ? QStringLiteral("zlib compression") : QStringLiteral("no compression"));
        writeCvParam(w, QStringLiteral("MS:1000514"), QStringLiteral("m/z array"), QString(),
                     QStringLiteral("MS"), QStringLiteral("MS:1000040"), QStringLiteral("m/z"));
        w.writeTextElement(QStringLiteral("binary"), QString::fromLatin1(mzB64));
        w.writeEndElement(); // binaryDataArray

        // 2) intensity array
        w.writeStartElement(QStringLiteral("binaryDataArray"));
        w.writeAttribute(QStringLiteral("encodedLength"), QString::number(intB64.size()));
        writeCvParam(w,
                     specUse64Int ? QStringLiteral("MS:1000523") : QStringLiteral("MS:1000521"),
                     specUse64Int ? QStringLiteral("64-bit float") : QStringLiteral("32-bit float"));
        writeCvParam(w,
                     options.zlibCompress ? QStringLiteral("MS:1000574") : QStringLiteral("MS:1000576"),
                     options.zlibCompress ? QStringLiteral("zlib compression") : QStringLiteral("no compression"));
        writeCvParam(w, QStringLiteral("MS:1000515"), QStringLiteral("intensity array"), QString(),
                     QStringLiteral("MS"), QStringLiteral("MS:1000131"), QStringLiteral("number of detector counts"));
        w.writeTextElement(QStringLiteral("binary"), QString::fromLatin1(intB64));
        w.writeEndElement(); // binaryDataArray

        w.writeEndElement(); // binaryDataArrayList
        w.writeEndElement(); // spectrum
    }

    w.writeEndElement(); // spectrumList
    w.writeEndElement(); // run
    w.writeEndElement(); // mzML
    w.writeEndDocument();
    if (w.hasError()) {
        res.error = QStringLiteral("Failed to serialize mzML XML");
        return res;
    }
    if (isCancelled(cancelFlag)) {
        res.error = QStringLiteral("Export cancelled");
        return res;
    }
    if (!options.indexed) {
        outBytes = std::move(mzmlCore);
        res.ok = true;
        return res;
    }

    // Wrap in <indexedmzML> with exact byte offsets and SHA-1 <fileChecksum>
    const QByteArray header = QByteArrayLiteral(
        "<?xml version=\"1.0\" encoding=\"UTF-8\"?>\n"
        "<indexedmzML xmlns=\"http://psi.hupo.org/ms/mzml\" "
        "xmlns:xsi=\"http://www.w3.org/2001/XMLSchema-instance\" "
        "xsi:schemaLocation=\"http://psi.hupo.org/ms/mzml http://psidev.info/files/ms/mzML/xsd/mzML1.1.2_idx.xsd\">\n");

    outBytes.reserve(header.size() + mzmlCore.size() + 1024);
    outBytes.append(header);
    const qsizetype coreStartOffset = outBytes.size();
    outBytes.append(mzmlCore);
    if (!outBytes.endsWith('\n')) outBytes.append('\n');

    // Locate each <spectrum index="i" ...> opening tag inside outBytes for accurate byte offsets
    std::vector<qint64> spectrumOffsets(experiment.spectra.size(), 0);
    qsizetype searchPos = coreStartOffset;
    for (size_t i = 0; i < experiment.spectra.size(); ++i) {
        const QByteArray needle = QByteArrayLiteral("<spectrum index=\"") + QByteArray::number(static_cast<qulonglong>(i)) + QByteArrayLiteral("\"");
        const qsizetype found = outBytes.indexOf(needle, searchPos);
        if (found >= 0) {
            spectrumOffsets[i] = static_cast<qint64>(found);
            searchPos = found + needle.size();
        }
    }

    outBytes.append("  ");
    const qint64 indexListOffset = static_cast<qint64>(outBytes.size());
    outBytes.append("<indexList count=\"1\">\n");
    outBytes.append("    <index name=\"spectrum\">\n");
    for (size_t i = 0; i < spectrumIds.size(); ++i) {
        QByteArray idXml;
        {
            QXmlStreamWriter esc(&idXml);
            esc.writeStartElement(QStringLiteral("offset"));
            esc.writeAttribute(QStringLiteral("idRef"), spectrumIds[i]);
            esc.writeCharacters(QString::number(spectrumOffsets[i]));
            esc.writeEndElement();
            if (esc.hasError()) {
                outBytes.clear();
                res.error = QStringLiteral("Failed to serialize mzML spectrum index");
                return res;
            }
        }
        outBytes.append("      ");
        outBytes.append(idXml);
        outBytes.append('\n');
    }
    outBytes.append("    </index>\n");
    outBytes.append("  </indexList>\n");
    outBytes.append("  <indexListOffset>");
    outBytes.append(QByteArray::number(indexListOffset));
    outBytes.append("</indexListOffset>\n");
    outBytes.append("  <fileChecksum>");

    // PSI mzML specification: SHA-1 is computed from byte 0 through the end of "<fileChecksum>"
    const QByteArray sha1Hex = QCryptographicHash::hash(outBytes, QCryptographicHash::Sha1).toHex();
    outBytes.append(sha1Hex);
    outBytes.append("</fileChecksum>\n");
    outBytes.append("</indexedmzML>\n");

    res.ok = true;
    return res;
}

MSExportResult MzmlWriter::writeFile(const MSExperiment& experiment,
                                     const QString& filePath,
                                     const MSExportOptions& options,
                                     const std::atomic<bool>* cancelFlag) {
    QByteArray bytes;
    MSExportResult res = writeBytes(experiment, bytes, options, cancelFlag);
    if (!res.ok) return res;
    if (isCancelled(cancelFlag)) {
        res.ok = false;
        res.error = QStringLiteral("Export cancelled");
        return res;
    }

    QSaveFile saveFile(filePath);
    if (!saveFile.open(QIODevice::WriteOnly)) {
        res.ok = false;
        res.error = QStringLiteral("Cannot open '%1' for writing: %2").arg(filePath, saveFile.errorString());
        return res;
    }
    const qint64 written = saveFile.write(bytes);
    if (isCancelled(cancelFlag)) {
        saveFile.cancelWriting();
        res.ok = false;
        res.error = QStringLiteral("Export cancelled");
        return res;
    }
    if (written != bytes.size() || !saveFile.commit()) {
        res.ok = false;
        res.error = QStringLiteral("Failed to write mzML file '%1': %2").arg(filePath, saveFile.errorString());
        return res;
    }
    return res;
}

} // namespace ms
