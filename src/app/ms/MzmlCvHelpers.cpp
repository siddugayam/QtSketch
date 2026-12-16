#include "MzmlCvHelpers.h"

#include <QRegularExpression>
#include <cmath>

namespace ms {
namespace {

// Returns false when the cvParam was not mapped.
bool applyActivationCv(const MzmlCvParam& cv, MSPrecursorInfo& prec) {
    if (cv.accession == QLatin1String("MS:1000133")) {
        prec.activationMethod = QStringLiteral("CID");
        prec.activationCvAccession = cv.accession;
    } else if (cv.accession == QLatin1String("MS:1000422")) {
        prec.activationMethod = QStringLiteral("HCD");
        prec.activationCvAccession = cv.accession;
    } else if (cv.accession == QLatin1String("MS:1000598")) {
        prec.activationMethod = QStringLiteral("ETD");
        prec.activationCvAccession = cv.accession;
    } else if (cv.accession == QLatin1String("MS:1000250")) {
        prec.activationMethod = QStringLiteral("ECD");
        prec.activationCvAccession = cv.accession;
    } else if (cv.accession == QLatin1String("MS:1000262")) {
        prec.activationMethod = QStringLiteral("IRMPD");
        prec.activationCvAccession = cv.accession;
    } else if (cv.accession == QLatin1String("MS:1000599")) {
        prec.activationMethod = QStringLiteral("PQD");
        prec.activationCvAccession = cv.accession;
    } else if (cv.accession == QLatin1String("MS:1000435")) {
        prec.activationMethod = QStringLiteral("UVPD");
        prec.activationCvAccession = cv.accession;
    } else if (cv.accession == QLatin1String("MS:1001880")) {
        prec.activationMethod = QStringLiteral("In-source CID");
        prec.activationCvAccession = cv.accession;
    } else if (cv.accession == QLatin1String("MS:1000045") || cv.accession == QLatin1String("MS:1000509") ||
               cv.accession == QLatin1String("MS:1000138")) {
        double ce = 0.0;
        if (!parseMzmlStrictDouble(cv.value, ce)) return false;
        {
            prec.hasCollisionEnergy = true;
            prec.collisionEnergy = ce;
            if (cv.accession == QLatin1String("MS:1000138")) {
                prec.collisionEnergyUnit = QStringLiteral("%");
            } else if (cv.unitAccession == QLatin1String("UO:0000266") ||
                cv.unitName.compare(QLatin1String("electronvolt"), Qt::CaseInsensitive) == 0) {
                prec.collisionEnergyUnit = QStringLiteral("eV");
            } else if (cv.unitAccession == QLatin1String("UO:0000187") ||
                       cv.unitName.contains(QLatin1String("percent"), Qt::CaseInsensitive)) {
                prec.collisionEnergyUnit = QStringLiteral("%");
            } else {
                prec.collisionEnergyUnit = cv.unitName;
            }
        }
    } else {
        return false;
    }
    return true;
}

} // namespace

bool parseMzmlStrictDouble(QStringView sv, double& out) {
    const QByteArray utf8 = sv.trimmed().toUtf8();
    if (utf8.isEmpty()) return false;
    bool ok = false;
    const double v = utf8.toDouble(&ok);
    if (!ok || !std::isfinite(v)) return false;
    out = v;
    return true;
}

bool parseMzmlStrictInt(QStringView sv, int& out) {
    const QByteArray utf8 = sv.trimmed().toUtf8();
    if (utf8.isEmpty()) return false;
    bool ok = false;
    const int v = utf8.toInt(&ok);
    if (!ok) return false;
    out = v;
    return true;
}

int extractMzmlScanNumberFromId(const QString& id, int fallbackOneBased) {
    static const QRegularExpression kScanRe(QStringLiteral("(?:scan|index)=(\\d+)"));
    const QRegularExpressionMatch m = kScanRe.match(id);
    if (m.hasMatch()) {
        bool ok = false;
        const int n = m.captured(1).toInt(&ok);
        if (ok && n >= 0) return n;
    }
    return fallbackOneBased;
}

MzmlCvParam readMzmlCvParamAttributes(const QXmlStreamAttributes& attrs) {
    MzmlCvParam p;
    p.accession = attrs.value(QLatin1String("accession")).toString();
    p.name = attrs.value(QLatin1String("name")).toString();
    p.value = attrs.value(QLatin1String("value")).toString();
    p.unitAccession = attrs.value(QLatin1String("unitAccession")).toString();
    p.unitName = attrs.value(QLatin1String("unitName")).toString();
    return p;
}

MzmlUserParam readMzmlUserParamAttributes(const QXmlStreamAttributes& attrs) {
    MzmlUserParam u;
    u.name = attrs.value(QLatin1String("name")).toString();
    u.value = attrs.value(QLatin1String("value")).toString();
    return u;
}

bool appendMzmlReferencedGroup(const QString& refId,
                               const QHash<QString, MzmlParamBlock>& groups,
                               std::vector<MzmlCvParam>& dstCv,
                               std::vector<MzmlUserParam>& dstUser,
                               QString& errorOut) {
    const auto it = groups.constFind(refId);
    if (it == groups.cend()) {
        errorOut = QStringLiteral("Unresolved referenceableParamGroupRef: '%1'").arg(refId);
        return false;
    }
    dstCv.insert(dstCv.end(), it->cvParams.begin(), it->cvParams.end());
    dstUser.insert(dstUser.end(), it->userParams.begin(), it->userParams.end());
    return true;
}

bool readMzmlElementParams(QXmlStreamReader& xml,
                           QLatin1String stopElement,
                           const QHash<QString, MzmlParamBlock>& groups,
                           std::vector<MzmlCvParam>& outCv,
                           std::vector<MzmlUserParam>& outUser,
                           QString& errorOut) {
    while (!(xml.isEndElement() && xml.name() == stopElement) && !xml.atEnd()) {
        if (xml.readNext() == QXmlStreamReader::StartElement) {
            if (xml.name() == QLatin1String("cvParam")) {
                outCv.push_back(readMzmlCvParamAttributes(xml.attributes()));
            } else if (xml.name() == QLatin1String("userParam")) {
                outUser.push_back(readMzmlUserParamAttributes(xml.attributes()));
            } else if (xml.name() == QLatin1String("referenceableParamGroupRef")) {
                const QString refId = xml.attributes().value(QLatin1String("ref")).toString();
                if (!appendMzmlReferencedGroup(refId, groups, outCv, outUser, errorOut)) return false;
            }
        }
    }
    return true;
}

bool parseMzmlPrecursorElement(QXmlStreamReader& xml,
                               const QString& specId,
                               const QHash<QString, MzmlParamBlock>& refGroups,
                               MSPrecursorInfo& prec,
                               QString& errorOut,
                               MzmlIgnoredCvs* ignored) {
    bool sawSelectedIon = false;
    prec.spectrumRef = xml.attributes().value(QLatin1String("spectrumRef")).toString();
    while (!(xml.isEndElement() && xml.name() == QLatin1String("precursor")) && !xml.atEnd()) {
        if (xml.readNext() != QXmlStreamReader::StartElement) continue;
        const QStringView pTag = xml.name();
        if (pTag == QLatin1String("isolationWindow")) {
            std::vector<MzmlCvParam> iwCvs;
            std::vector<MzmlUserParam> iwUsers;
            if (!readMzmlElementParams(xml, QLatin1String("isolationWindow"), refGroups, iwCvs, iwUsers, errorOut)) return false;
            for (const MzmlCvParam& cv : iwCvs) {
                double val = 0.0;
                if (cv.accession == QLatin1String("MS:1000827") && parseMzmlStrictDouble(cv.value, val)) {
                    prec.hasIsolationTargetMz = true;
                    prec.isolationTargetMz = val;
                } else if (cv.accession == QLatin1String("MS:1000828") && parseMzmlStrictDouble(cv.value, val)) {
                    prec.hasIsolationOffsets = true;
                    prec.hasIsolationLowerOffset = true;
                    prec.isolationLowerOffset = val;
                } else if (cv.accession == QLatin1String("MS:1000829") && parseMzmlStrictDouble(cv.value, val)) {
                    prec.hasIsolationOffsets = true;
                    prec.hasIsolationUpperOffset = true;
                    prec.isolationUpperOffset = val;
                } else if (ignored) {
                    ignored->add(cv);
                }
            }
        } else if (pTag == QLatin1String("selectedIon")) {
            if (sawSelectedIon) {
                errorOut = QStringLiteral("Multiple selected ions per precursor are unsupported in spectrum '%1'").arg(specId);
                return false;
            }
            sawSelectedIon = true;
            std::vector<MzmlCvParam> siCvs;
            std::vector<MzmlUserParam> siUsers;
            if (!readMzmlElementParams(xml, QLatin1String("selectedIon"), refGroups, siCvs, siUsers, errorOut)) return false;
            for (const MzmlCvParam& cv : siCvs) {
                if (cv.accession == QLatin1String("MS:1000744")) {
                    double mz = 0.0;
                    if (!parseMzmlStrictDouble(cv.value, mz) || mz <= 0.0) {
                        errorOut = QStringLiteral("Invalid selected ion m/z in spectrum '%1'").arg(specId);
                        return false;
                    }
                    prec.hasSelectedIonMz = true;
                    prec.selectedIonMz = mz;
                } else if (cv.accession == QLatin1String("MS:1000041")) {
                    int z = 0;
                    if (parseMzmlStrictInt(cv.value, z) && z != 0) {
                        prec.hasChargeState = true;
                        prec.chargeState = z;
                    } else if (ignored) {
                        ignored->add(cv);
                    }
                } else if (cv.accession == QLatin1String("MS:1000042")) {
                    double pint = 0.0;
                    if (parseMzmlStrictDouble(cv.value, pint)) {
                        prec.hasPeakIntensity = true;
                        prec.peakIntensity = pint;
                    } else if (ignored) {
                        ignored->add(cv);
                    }
                } else if (ignored) {
                    ignored->add(cv);
                }
            }
        } else if (pTag == QLatin1String("activation")) {
            std::vector<MzmlCvParam> actCvs;
            std::vector<MzmlUserParam> actUsers;
            if (!readMzmlElementParams(xml, QLatin1String("activation"), refGroups, actCvs, actUsers, errorOut)) return false;
            for (const MzmlCvParam& cv : actCvs) {
                // Only one dissociation method and one collision energy are stored: keep the first, report any other.
                const QString method = prec.activationMethod;
                const QString accession = prec.activationCvAccession;
                const bool hadCe = prec.hasCollisionEnergy;
                const double prevCe = prec.collisionEnergy;
                const QString prevCeUnit = prec.collisionEnergyUnit;
                bool mapped = applyActivationCv(cv, prec);
                if (!accession.isEmpty() && prec.activationCvAccession != accession) {
                    prec.activationMethod = method;
                    prec.activationCvAccession = accession;
                    mapped = false;
                } else if (hadCe && (cv.accession == QLatin1String("MS:1000045") ||
                                     cv.accession == QLatin1String("MS:1000509") ||
                                     cv.accession == QLatin1String("MS:1000138"))) {
                    prec.hasCollisionEnergy = hadCe;
                    prec.collisionEnergy = prevCe;
                    prec.collisionEnergyUnit = prevCeUnit;
                    mapped = false;
                }
                if (!mapped && ignored) ignored->add(cv);
            }
            // A collision energy written without a unit comes back as a plain userParam.
            for (const MzmlUserParam& u : actUsers) {
                double ce = 0.0;
                if (!prec.hasCollisionEnergy && u.name == QLatin1String("collision energy") &&
                    parseMzmlStrictDouble(u.value, ce)) {
                    prec.hasCollisionEnergy = true;
                    prec.collisionEnergy = ce;
                }
            }
        }
    }
    return true;
}

bool applyMzmlSpectrumCvs(const std::vector<MzmlCvParam>& specCvs,
                          const std::vector<MzmlUserParam>& specUsers,
                          MSSpectrum& spec,
                          QString& errorOut,
                          MzmlIgnoredCvs* ignored) {
    for (const MzmlCvParam& cv : specCvs) {
        if (cv.accession == QLatin1String("MS:1000511")) {
            int lvl = 1;
            if (!parseMzmlStrictInt(cv.value, lvl) || lvl < 1) {
                errorOut = QStringLiteral("Invalid MS level '%1' in spectrum '%2'").arg(cv.value, spec.id);
                return false;
            }
            spec.msLevel = lvl;
        } else if (cv.accession == QLatin1String("MS:1000127")) {
            spec.representation = MSSpectrumRepresentation::Centroid;
        } else if (cv.accession == QLatin1String("MS:1000128")) {
            spec.representation = MSSpectrumRepresentation::Profile;
        } else if (cv.accession == QLatin1String("MS:1000130")) {
            spec.polarity = MSPolarity::Positive;
        } else if (cv.accession == QLatin1String("MS:1000129")) {
            spec.polarity = MSPolarity::Negative;
        } else if (cv.accession == QLatin1String("MS:1000796")) {
            spec.title = cv.value;
        } else if (cv.accession == QLatin1String("MS:1000285")) {
            double v = 0.0;
            if (parseMzmlStrictDouble(cv.value, v)) { spec.hasTic = true; spec.tic = v; }
        } else if (cv.accession == QLatin1String("MS:1000504")) {
            double v = 0.0;
            if (parseMzmlStrictDouble(cv.value, v)) { spec.hasBasePeakMz = true; spec.basePeakMz = v; }
        } else if (cv.accession == QLatin1String("MS:1000505")) {
            double v = 0.0;
            if (parseMzmlStrictDouble(cv.value, v)) { spec.hasBasePeakIntensity = true; spec.basePeakIntensity = v; }
        } else if (ignored &&
                   cv.accession != QLatin1String("MS:1000579") && cv.accession != QLatin1String("MS:1000580") &&
                   cv.accession != QLatin1String("MS:1000795")) {
            // MS1/MSn spectrum type and "no combination" are implied by the data model.
            ignored->add(cv);
        }
    }
    for (const MzmlUserParam& u : specUsers) {
        if (!u.name.isEmpty()) spec.extraMetadata.insert(u.name, u.value);
    }
    return true;
}

void MzmlSkippedArrays::add(const QString& text, const QString& spectrumId) {
    for (Reason& reason : reasons) {
        if (reason.text != text) continue;
        ++reason.count;
        return;
    }
    reasons.append({text, spectrumId, 1});
}

void MzmlSkippedArrays::appendWarnings(QStringList& warnings) const {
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

} // namespace ms
