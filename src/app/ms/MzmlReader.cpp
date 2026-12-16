#include "MzmlReader.h"
#include "MzmlCvHelpers.h"

#include <QBuffer>
#include <QFile>
#include <QFileInfo>
#include <QHash>
#include <QXmlStreamReader>

namespace ms {
namespace {

enum class ArrayRole {
    Unknown,
    Mz,
    Intensity,
    Supplementary
};

struct SpectrumArraySink {
    bool hasMz = false;
    bool hasIntensity = false;
    std::vector<double> mz;
    std::vector<double> intensity;
};

bool decodeSupplementaryBinaryArray(const QString& base64Payload,
                                    int arrayLen,
                                    MzmlFloatPrecision precision,
                                    MzmlCompressionMode compression,
                                    QString& errorOut) {
    if (precision == MzmlFloatPrecision::Int32 || precision == MzmlFloatPrecision::Int64) {
        QByteArray dummyRaw;
        const int intBytes = (precision == MzmlFloatPrecision::Int64) ? 8 : 4;
        if (!MzmlBinaryCodec::decodeRawBinaryPayload(base64Payload, arrayLen, intBytes, compression, dummyRaw, errorOut)) {
            return false;
        }
        return true;
    }
    std::vector<double> dummyDecoded;
    if (!MzmlBinaryCodec::decodeBase64Floats(base64Payload, arrayLen, precision, compression, dummyDecoded, errorOut)) {
        return false;
    }
    return true;
}

// Binary arrays that were left out. The same array is often missing from every scan, so each
// reason gives one warning for the whole file.
struct MzmlSkippedArrays {
    struct Reason { QString text; QString firstSpectrum; int count; };
    QList<Reason> reasons;

    void add(const QString& text, const QString& spectrumId) {
        for (Reason& reason : reasons) {
            if (reason.text != text) continue;
            ++reason.count;
            return;
        }
        reasons.append({text, spectrumId, 1});
    }
    void appendWarnings(QStringList& warnings) const {
        constexpr int kMaxListed = 10;
        int rest = 0;
        for (int i = 0; i < reasons.size(); ++i) {
            const Reason& reason = reasons[i];
            if (i >= kMaxListed) { rest += reason.count; continue; }
            warnings.append(QStringLiteral("mzML: %1; the array was skipped %2 time(s), first in spectrum '%3'.")
                                .arg(reason.text).arg(reason.count).arg(reason.firstSpectrum));
        }
        if (rest > 0) warnings.append(QStringLiteral("mzML: %1 more binary array(s) were skipped for other reasons.").arg(rest));
    }
};

bool parseBinaryDataArrayElement(QXmlStreamReader& xml,
                                 int defaultArrayLength,
                                 const QHash<QString, MzmlParamBlock>& refGroups,
                                 MSSpectrum& spec,
                                 SpectrumArraySink& sink,
                                 MzmlSkippedArrays& skippedArrays,
                                 QString& errorOut) {
    const QString& specId = spec.id;
    int arrayLen = defaultArrayLength;
    if (xml.attributes().hasAttribute(QLatin1String("arrayLength")) &&
        (!parseMzmlStrictInt(xml.attributes().value(QLatin1String("arrayLength")), arrayLen) ||
         arrayLen < 0 || arrayLen > MzmlReader::kMaxPointsPerSpectrum)) {
        errorOut = QStringLiteral("Invalid override arrayLength in spectrum '%1'").arg(specId);
        return false;
    }

    std::vector<MzmlCvParam> bdaCvs;
    std::vector<MzmlUserParam> bdaUsers;
    QString base64Payload;
    bool sawBinaryTag = false;

    while (!(xml.isEndElement() && xml.name() == QLatin1String("binaryDataArray")) && !xml.atEnd()) {
        if (xml.readNext() == QXmlStreamReader::StartElement) {
            if (xml.name() == QLatin1String("cvParam")) {
                bdaCvs.push_back(readMzmlCvParamAttributes(xml.attributes()));
            } else if (xml.name() == QLatin1String("userParam")) {
                bdaUsers.push_back(readMzmlUserParamAttributes(xml.attributes()));
            } else if (xml.name() == QLatin1String("referenceableParamGroupRef")) {
                const QString refId = xml.attributes().value(QLatin1String("ref")).toString();
                if (!appendMzmlReferencedGroup(refId, refGroups, bdaCvs, bdaUsers, errorOut)) return false;
            } else if (xml.name() == QLatin1String("binary")) {
                sawBinaryTag = true;
                base64Payload = xml.readElementText();
            }
        }
    }

    ArrayRole role = ArrayRole::Unknown;
    MzmlFloatPrecision precision = MzmlFloatPrecision::Unknown;
    MzmlCompressionMode compression = MzmlCompressionMode::Unknown;
    QString suppArrayName;
    QString numpressAccession;

    for (const MzmlCvParam& cv : bdaCvs) {
        if (cv.accession == QLatin1String("MS:1000514")) role = ArrayRole::Mz;
        else if (cv.accession == QLatin1String("MS:1000515")) role = ArrayRole::Intensity;
        else if (cv.accession == QLatin1String("MS:1000516") || cv.accession == QLatin1String("MS:1000517") ||
                 cv.accession == QLatin1String("MS:1000595") || cv.accession == QLatin1String("MS:1000786") ||
                 cv.accession == QLatin1String("MS:1002476") || cv.accession == QLatin1String("MS:1002477") ||
                 cv.accession == QLatin1String("MS:1002816") || cv.accession == QLatin1String("MS:1002893") ||
                 cv.accession == QLatin1String("MS:1003006")) {
            role = ArrayRole::Supplementary;
            if (cv.accession == QLatin1String("MS:1000786") && !cv.value.trimmed().isEmpty()) {
                const QString base = cv.name.isEmpty() ? cv.accession : cv.name;
                suppArrayName = QStringLiteral("%1 (%2)").arg(base, cv.value.trimmed());
            } else {
                suppArrayName = cv.name.isEmpty() ? cv.accession : cv.name;
            }
        } else if (cv.accession == QLatin1String("MS:1000523")) precision = MzmlFloatPrecision::Float64;
        else if (cv.accession == QLatin1String("MS:1000521")) precision = MzmlFloatPrecision::Float32;
        else if (cv.accession == QLatin1String("MS:1000519")) precision = MzmlFloatPrecision::Int32;
        else if (cv.accession == QLatin1String("MS:1000522")) precision = MzmlFloatPrecision::Int64;
        else if (cv.accession == QLatin1String("MS:1000520")) precision = MzmlFloatPrecision::UnsupportedInteger;
        else if (cv.accession == QLatin1String("MS:1000576")) compression = MzmlCompressionMode::None;
        else if (cv.accession == QLatin1String("MS:1000574")) compression = MzmlCompressionMode::Zlib;
        else if (cv.accession == QLatin1String("MS:1002312") || cv.accession == QLatin1String("MS:1002313") ||
                 cv.accession == QLatin1String("MS:1002314") || cv.accession == QLatin1String("MS:1002746") ||
                 cv.accession == QLatin1String("MS:1002747") || cv.accession == QLatin1String("MS:1002748")) {
            // Decided after the loop: the array role may come later in the list.
            if (numpressAccession.isEmpty()) numpressAccession = cv.accession;
        } else if (cv.name.contains(QLatin1String("compression"), Qt::CaseInsensitive)) {
            compression = MzmlCompressionMode::Unsupported;
        }
    }

    // Only the m/z and intensity arrays are essential; other arrays are skipped with a warning.
    if (role == ArrayRole::Unknown) {
        skippedArrays.add(QStringLiteral("a binaryDataArray has no recognized array-type CV"), specId);
        return true;
    }
    // MS-Numpress is not decoded. That is fatal for m/z and intensity only.
    if (role == ArrayRole::Supplementary && !numpressAccession.isEmpty()) {
        skippedArrays.add(QStringLiteral("supplementary array '%1' uses MS-Numpress encoding (%2), which is not supported")
                              .arg(suppArrayName, numpressAccession), specId);
        return true;
    }
    if (!numpressAccession.isEmpty()) {
        errorOut = QStringLiteral("Unsupported MS-Numpress encoding (%1) in spectrum '%2'").arg(numpressAccession, specId);
        return false;
    }
    if (role == ArrayRole::Supplementary &&
        (!sawBinaryTag || compression == MzmlCompressionMode::Unsupported)) {
        skippedArrays.add(QStringLiteral("supplementary array '%1' has no <binary> element or an unsupported compression")
                              .arg(suppArrayName), specId);
        return true;
    }
    if (!sawBinaryTag) { errorOut = QStringLiteral("Missing <binary> element in spectrum '%1'").arg(specId); return false; }
    if (compression == MzmlCompressionMode::Unsupported) { errorOut = QStringLiteral("Unsupported binary compression in spectrum '%1'").arg(specId); return false; }
    if (role == ArrayRole::Supplementary) {
        QString suppErr;
        if (!decodeSupplementaryBinaryArray(base64Payload, arrayLen, precision, compression, suppErr)) {
            skippedArrays.add(QStringLiteral("supplementary array '%1' could not be decoded (%2)").arg(suppArrayName, suppErr), specId);
            return true;
        }
        QString key = QStringLiteral("supplementary_array:") + suppArrayName;
        int dupIndex = 2;
        while (spec.extraMetadata.contains(key)) {
            key = QStringLiteral("supplementary_array:%1#%2").arg(suppArrayName).arg(dupIndex++);
        }
        spec.extraMetadata.insert(key, QString::number(arrayLen));
        return true;
    }
    if (precision != MzmlFloatPrecision::Float32 && precision != MzmlFloatPrecision::Float64) {
        errorOut = QStringLiteral("Integer or unsupported spectrum binaryDataArray encoding in '%1'").arg(specId);
        return false;
    }
    if (arrayLen != defaultArrayLength) {
        errorOut = QStringLiteral("Primary m/z or intensity arrayLength (%1) disagrees with defaultArrayLength (%2) in spectrum '%3'")
                       .arg(arrayLen).arg(defaultArrayLength).arg(specId);
        return false;
    }

    std::vector<double> decoded;
    QString decErr;
    if (!MzmlBinaryCodec::decodeBase64Floats(base64Payload, arrayLen, precision, compression, decoded, decErr)) {
        errorOut = QStringLiteral("Spectrum '%1': %2").arg(specId, decErr);
        return false;
    }
    if (role == ArrayRole::Mz) {
        if (sink.hasMz) { errorOut = QStringLiteral("Duplicate m/z binaryDataArray in spectrum '%1'").arg(specId); return false; }
        sink.hasMz = true;
        sink.mz = std::move(decoded);
    } else {
        if (sink.hasIntensity) { errorOut = QStringLiteral("Duplicate intensity binaryDataArray in spectrum '%1'").arg(specId); return false; }
        sink.hasIntensity = true;
        sink.intensity = std::move(decoded);
    }
    return true;
}

bool parseSpectrumElement(QXmlStreamReader& xml,
                          const QHash<QString, MzmlParamBlock>& refGroups,
                          const std::atomic<bool>* cancelFlag,
                          int fallbackIndex,
                          qint64& nextPeakId,
                          MSSpectrum& spec,
                          MzmlIgnoredCvs& ignored,
                          int& negativeIntensityCount,
                          MzmlSkippedArrays& skippedArrays,
                          QString& errorOut) {
    const QXmlStreamAttributes sAttrs = xml.attributes();
    spec.id = sAttrs.value(QLatin1String("id")).toString();
    if (spec.id.isEmpty()) {
        errorOut = QStringLiteral("<spectrum> missing required 'id' attribute");
        return false;
    }
    int idxVal = fallbackIndex;
    if (sAttrs.hasAttribute(QLatin1String("index")) &&
        (!parseMzmlStrictInt(sAttrs.value(QLatin1String("index")), idxVal) || idxVal < 0)) {
        errorOut = QStringLiteral("Invalid spectrum index on '%1'").arg(spec.id);
        return false;
    }
    spec.index = idxVal;
    spec.scanNumber = extractMzmlScanNumberFromId(spec.id, fallbackIndex + 1);

    int defaultArrayLength = -1;
    if (!sAttrs.hasAttribute(QLatin1String("defaultArrayLength")) ||
        !parseMzmlStrictInt(sAttrs.value(QLatin1String("defaultArrayLength")), defaultArrayLength) ||
        defaultArrayLength < 0 || defaultArrayLength > MzmlReader::kMaxPointsPerSpectrum) {
        errorOut = QStringLiteral("Spectrum '%1' has missing or invalid defaultArrayLength").arg(spec.id);
        return false;
    }

    std::vector<MzmlCvParam> specCvs;
    std::vector<MzmlUserParam> specUsers;
    SpectrumArraySink sink;
    int wrapperDepth = 0;

    while (!(xml.isEndElement() && xml.name() == QLatin1String("spectrum")) && !xml.atEnd()) {
        if (cancelFlag && cancelFlag->load(std::memory_order_relaxed)) {
            errorOut = QStringLiteral("Import cancelled");
            return false;
        }
        const auto token = xml.readNext();
        if (token == QXmlStreamReader::EndElement) {
            const QStringView eTag = xml.name();
            if (eTag == QLatin1String("scanList") || eTag == QLatin1String("precursorList") ||
                eTag == QLatin1String("productList") || eTag == QLatin1String("binaryDataArrayList")) {
                wrapperDepth = std::max(0, wrapperDepth - 1);
            }
            continue;
        }
        if (token != QXmlStreamReader::StartElement) continue;
        const QStringView sTag = xml.name();

        if (sTag == QLatin1String("scanList") || sTag == QLatin1String("precursorList") ||
            sTag == QLatin1String("productList") || sTag == QLatin1String("binaryDataArrayList")) {
            ++wrapperDepth;
            continue;
        }

        if (wrapperDepth == 0 && sTag == QLatin1String("cvParam")) {
            specCvs.push_back(readMzmlCvParamAttributes(xml.attributes()));
        } else if (wrapperDepth == 0 && sTag == QLatin1String("userParam")) {
            specUsers.push_back(readMzmlUserParamAttributes(xml.attributes()));
        } else if (wrapperDepth == 0 && sTag == QLatin1String("referenceableParamGroupRef")) {
            const QString refId = xml.attributes().value(QLatin1String("ref")).toString();
            if (!appendMzmlReferencedGroup(refId, refGroups, specCvs, specUsers, errorOut)) return false;
        } else if (sTag == QLatin1String("scan")) {
            std::vector<MzmlCvParam> scanCvs;
            std::vector<MzmlUserParam> scanUsers;
            if (!readMzmlElementParams(xml, QLatin1String("scan"), refGroups, scanCvs, scanUsers, errorOut)) return false;
            for (const MzmlCvParam& cv : scanCvs) {
                if (cv.accession == QLatin1String("MS:1000016")) {
                    double rt = 0.0;
                    if (!parseMzmlStrictDouble(cv.value, rt)) {
                        errorOut = QStringLiteral("Invalid scan start time in spectrum '%1'").arg(spec.id);
                        return false;
                    }
                    if (cv.unitAccession == QLatin1String("UO:0000031") ||
                        cv.unitName.contains(QLatin1String("minute"), Qt::CaseInsensitive)) rt *= 60.0;
                    else if (cv.unitAccession == QLatin1String("UO:0000032") ||
                             cv.unitName.contains(QLatin1String("hour"), Qt::CaseInsensitive)) rt *= 3600.0;
                    else if (cv.unitAccession == QLatin1String("UO:0000028") ||
                             cv.unitName.contains(QLatin1String("millisecond"), Qt::CaseInsensitive)) rt *= 0.001;
                    if (!std::isfinite(rt)) {
                        errorOut = QStringLiteral("Invalid scan start time in spectrum '%1'").arg(spec.id);
                        return false;
                    }
                    spec.hasRetentionTime = true;
                    spec.retentionTimeSeconds = rt;
                } else {
                    ignored.add(cv);
                }
            }
            for (const MzmlUserParam& u : scanUsers) if (!u.name.isEmpty()) spec.extraMetadata.insert(u.name, u.value);
        } else if (sTag == QLatin1String("precursor")) {
            MSPrecursorInfo prec;
            if (!parseMzmlPrecursorElement(xml, spec.id, refGroups, prec, errorOut, &ignored)) return false;
            prec.peakIntensity = clampNegativeIntensity(prec.peakIntensity, negativeIntensityCount);
            spec.precursors.push_back(std::move(prec));
        } else if (sTag == QLatin1String("binaryDataArray")) {
            if (!parseBinaryDataArrayElement(xml, defaultArrayLength, refGroups, spec, sink, skippedArrays, errorOut)) {
                return false;
            }
        }
    }

    if (!applyMzmlSpectrumCvs(specCvs, specUsers, spec, errorOut, &ignored)) return false;

    if (defaultArrayLength > 0 && (!sink.hasMz || !sink.hasIntensity)) {
        errorOut = QStringLiteral("Spectrum '%1' is missing required m/z or intensity binaryDataArray").arg(spec.id);
        return false;
    }
    if (sink.mz.size() != sink.intensity.size()) {
        errorOut = QStringLiteral("Spectrum '%1' m/z count (%2) does not match intensity count (%3)")
                       .arg(spec.id).arg(sink.mz.size()).arg(sink.intensity.size());
        return false;
    }
    spec.peaks.resize(sink.mz.size());
    for (size_t i = 0; i < sink.mz.size(); ++i) {
        if (sink.mz[i] < 0.0) {
            errorOut = QStringLiteral("Spectrum '%1' contains a negative m/z value").arg(spec.id);
            return false;
        }
        spec.peaks[i] = MSPeak{nextPeakId++, sink.mz[i],
                               clampNegativeIntensity(sink.intensity[i], negativeIntensityCount), {}};
    }
    // A negative summary value of the file belongs to the values before they were set to 0.
    if (spec.hasBasePeakIntensity && spec.basePeakIntensity < 0.0) {
        spec.basePeakIntensity = clampNegativeIntensity(spec.basePeakIntensity, negativeIntensityCount);
        spec.hasBasePeakIntensity = spec.peaks.empty();
    }
    if (spec.hasTic && spec.tic < 0.0) {
        spec.tic = clampNegativeIntensity(spec.tic, negativeIntensityCount);
        spec.hasTic = spec.peaks.empty();
    }
    spec.recomputeSummaryMetrics();
    return true;
}

} // namespace

MSIOResult MzmlReader::readFile(const QString& filePath, const std::atomic<bool>* cancelFlag) {
    QFile file(filePath);
    if (!file.open(QIODevice::ReadOnly)) {
        MSIOResult res;
        res.error = QStringLiteral("Cannot open mzML file '%1': %2").arg(filePath, file.errorString());
        return res;
    }
    return parseDevice(&file, filePath, cancelFlag);
}

MSIOResult MzmlReader::readBytes(const QByteArray& bytes,
                                 const QString& sourceLabel,
                                 const std::atomic<bool>* cancelFlag) {
    QBuffer buf;
    buf.setData(bytes);
    buf.open(QIODevice::ReadOnly);
    return parseDevice(&buf, sourceLabel, cancelFlag);
}

MSIOResult MzmlReader::parseDevice(QIODevice* device,
                                   const QString& sourceLabel,
                                   const std::atomic<bool>* cancelFlag) {
    MSIOResult res;
    if (!device || !device->isReadable()) {
        res.error = QStringLiteral("mzML input stream is not readable");
        return res;
    }

    QXmlStreamReader xml(device);
    MSExperiment exp;
    exp.sourcePath = sourceLabel;
    exp.sourceFormat = QStringLiteral("mzML");
    if (!sourceLabel.isEmpty()) exp.id = QFileInfo(sourceLabel).completeBaseName();

    bool sawMzmlRoot = false;
    bool isIndexedWrapper = false;
    QHash<QString, MzmlParamBlock> refGroups;
    qint64 nextPeakId = 1;
    int negativeIntensityCount = 0;
    MzmlIgnoredCvs ignoredCvs;
    MzmlSkippedArrays skippedArrays;
    int chromatogramCount = 0;
    int suppArrayCount = 0;
    int suppSpectrumCount = 0;
    QStringList suppArrayNames;

    while (!xml.atEnd()) {
        if (cancelFlag && cancelFlag->load(std::memory_order_relaxed)) {
            res.error = QStringLiteral("Import cancelled");
            return res;
        }
        if (xml.readNext() != QXmlStreamReader::StartElement) continue;
        const QStringView tag = xml.name();

        if (!sawMzmlRoot) {
            if (tag == QLatin1String("indexedmzML")) { isIndexedWrapper = true; continue; }
            if (tag == QLatin1String("mzML")) {
                sawMzmlRoot = true;
                const QString idAttr = xml.attributes().value(QLatin1String("id")).toString();
                if (!idAttr.isEmpty()) exp.id = idAttr;
                if (isIndexedWrapper) exp.processingProvenance.append(QStringLiteral("Loaded from indexedmzML container"));
                continue;
            }
            res.error = QStringLiteral("Invalid mzML root element '<%1>'").arg(tag.toString());
            return res;
        }

        if (tag == QLatin1String("referenceableParamGroup")) {
            const QString groupId = xml.attributes().value(QLatin1String("id")).toString();
            if (groupId.isEmpty()) {
                res.error = QStringLiteral("<referenceableParamGroup> missing required 'id' attribute");
                return res;
            }
            MzmlParamBlock block;
            if (!readMzmlElementParams(xml, QLatin1String("referenceableParamGroup"), refGroups, block.cvParams, block.userParams, res.error)) return res;
            refGroups.insert(groupId, std::move(block));
        } else if (tag == QLatin1String("software")) {
            const QString swId = xml.attributes().value(QLatin1String("id")).toString();
            const QString swVer = xml.attributes().value(QLatin1String("version")).toString();
            std::vector<MzmlCvParam> swCvs;
            std::vector<MzmlUserParam> swUsers;
            if (!readMzmlElementParams(xml, QLatin1String("software"), refGroups, swCvs, swUsers, res.error)) return res;
            QString swName = (!swCvs.empty() && !swCvs.front().name.isEmpty()) ? swCvs.front().name : swId;
            exp.softwareProvenance.append(swVer.isEmpty() ? swName : QStringLiteral("%1 (%2)").arg(swName, swVer));
        } else if (tag == QLatin1String("instrumentConfiguration")) {
            std::vector<MzmlCvParam> icCvs;
            std::vector<MzmlUserParam> icUsers;
            if (!readMzmlElementParams(xml, QLatin1String("instrumentConfiguration"), refGroups, icCvs, icUsers, res.error)) return res;
            for (const MzmlCvParam& cv : icCvs) {
                if (exp.instrumentModel.isEmpty() && !cv.name.isEmpty() && cv.accession.startsWith(QLatin1String("MS:"))) {
                    exp.instrumentModel = cv.name;
                }
            }
        } else if (tag == QLatin1String("spectrum")) {
            MSSpectrum spec;
            if (!parseSpectrumElement(xml, refGroups, cancelFlag, static_cast<int>(exp.spectra.size()), nextPeakId, spec, ignoredCvs,
                                      negativeIntensityCount, skippedArrays, res.error)) {
                return res;
            }
            int suppInSpectrum = 0;
            for (auto it = spec.extraMetadata.cbegin(); it != spec.extraMetadata.cend(); ++it) {
                if (!it.key().startsWith(QLatin1String("supplementary_array:"))) continue;
                ++suppInSpectrum;
                const QString name = it.key().mid(20);
                if (!suppArrayNames.contains(name)) suppArrayNames.append(name);
            }
            if (suppInSpectrum > 0) {
                suppArrayCount += suppInSpectrum;
                ++suppSpectrumCount;
            }
            exp.spectra.push_back(std::move(spec));
        } else if (tag == QLatin1String("chromatogramList")) {
            while (!(xml.isEndElement() && xml.name() == QLatin1String("chromatogramList")) && !xml.atEnd()) {
                if (cancelFlag && cancelFlag->load(std::memory_order_relaxed)) {
                    res.error = QStringLiteral("Import cancelled");
                    return res;
                }
                if (xml.readNext() == QXmlStreamReader::StartElement &&
                    xml.name() == QLatin1String("chromatogram")) {
                    ++chromatogramCount;
                }
            }
            res.warnings.append(QStringLiteral("mzML: <chromatogramList> with %1 chromatogram(s) was skipped; chromatogram data is not imported.")
                                    .arg(chromatogramCount));
        } else if (tag == QLatin1String("indexList")) {
            xml.skipCurrentElement();
        }
    }

    if (xml.hasError()) {
        res.error = QStringLiteral("Malformed mzML XML at line %1, column %2: %3")
                        .arg(xml.lineNumber()).arg(xml.columnNumber()).arg(xml.errorString());
        return res;
    }
    if (!sawMzmlRoot) {
        res.error = QStringLiteral("File does not contain an <mzML> document");
        return res;
    }
    if (!ignoredCvs.counts.isEmpty()) {
        int total = 0;
        QStringList examples;
        for (auto it = ignoredCvs.counts.cbegin(); it != ignoredCvs.counts.cend(); ++it) {
            total += it.value();
            if (examples.size() < 5) {
                const QString name = ignoredCvs.names.value(it.key());
                examples.append(name.isEmpty() || name == it.key() ? it.key()
                                                                   : QStringLiteral("%1 %2").arg(it.key(), name));
            }
        }
        const int distinct = static_cast<int>(ignoredCvs.counts.size());
        res.warnings.append(QStringLiteral("mzML: %1 cvParam occurrence(s) of %2 kind(s) have no mapping and were not imported (e.g. %3%4).")
                                .arg(total)
                                .arg(distinct)
                                .arg(examples.join(QStringLiteral("; ")))
                                .arg(distinct > examples.size() ? QStringLiteral("; ...") : QString()));
    }
    if (suppArrayCount > 0) {
        res.warnings.append(QStringLiteral("mzML: %1 supplementary binary array(s) [%2] in %3 spectrum/spectra were checked but only their names and lengths were kept; values are not retained.")
                                .arg(suppArrayCount)
                                .arg(suppArrayNames.join(QStringLiteral(", ")))
                                .arg(suppSpectrumCount));
    }
    if (exp.spectra.empty()) {
        res.warnings.append(QStringLiteral("mzML: file contains no spectra."));
    }
    skippedArrays.appendWarnings(res.warnings);
    appendNegativeIntensityWarning(res.warnings, QStringLiteral("mzML"), negativeIntensityCount);
    res.ok = true;
    res.experiment = std::move(exp);
    return res;
}

} // namespace ms
