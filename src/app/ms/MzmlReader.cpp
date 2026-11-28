#include "MzmlReader.h"

#include <QBuffer>
#include <QFile>
#include <QFileInfo>
#include <QHash>
#include <QRegularExpression>
#include <QXmlStreamReader>
#include <QtEndian>
#include <cmath>
#include <cstring>

namespace ms {
namespace {

struct CvParamEntry {
    QString accession;
    QString name;
    QString value;
    QString unitAccession;
    QString unitName;
};

struct UserParamEntry {
    QString name;
    QString value;
};

struct ParamBlock {
    std::vector<CvParamEntry> cvParams;
    std::vector<UserParamEntry> userParams;
};

enum class ArrayRole {
    Unknown,
    Mz,
    Intensity,
    Supplementary
};

enum class FloatPrecision {
    Unknown,
    Float32,
    Float64,
    UnsupportedInteger
};

enum class CompressionMode {
    Unknown,
    None,
    Zlib,
    Unsupported
};

bool parseStrictDouble(QStringView sv, double& out) {
    const QByteArray utf8 = sv.trimmed().toUtf8();
    if (utf8.isEmpty()) return false;
    bool ok = false;
    const double v = utf8.toDouble(&ok);
    if (!ok || !std::isfinite(v)) return false;
    out = v;
    return true;
}

bool parseStrictInt(QStringView sv, int& out) {
    const QByteArray utf8 = sv.trimmed().toUtf8();
    if (utf8.isEmpty()) return false;
    bool ok = false;
    const int v = utf8.toInt(&ok);
    if (!ok) return false;
    out = v;
    return true;
}

int extractScanNumberFromId(const QString& id, int fallbackOneBased) {
    static const QRegularExpression kScanRe(QStringLiteral("(?:scan|index)=(\\d+)"));
    const QRegularExpressionMatch m = kScanRe.match(id);
    if (m.hasMatch()) {
        bool ok = false;
        const int n = m.captured(1).toInt(&ok);
        if (ok && n >= 0) return n;
    }
    return fallbackOneBased;
}

QByteArray stripAsciiWhitespace(const QString& text) {
    QByteArray out;
    out.reserve(text.size());
    for (QChar ch : text) {
        const ushort u = ch.unicode();
        if (u == ' ' || u == '\n' || u == '\r' || u == '\t') continue;
        if (u > 0x7F) {
            // Non-ASCII byte inside base64 triggers failure below.
            out.append(char(0xFF));
        } else {
            out.append(static_cast<char>(u));
        }
    }
    return out;
}

bool decodeBinaryArray(const QString& base64Text,
                       int expectedCount,
                       FloatPrecision precision,
                       CompressionMode compression,
                       std::vector<double>& outValues,
                       QString& errorOut) {
    outValues.clear();
    if (expectedCount < 0 || expectedCount > MzmlReader::kMaxPointsPerSpectrum) {
        errorOut = QStringLiteral("Invalid spectrum defaultArrayLength: %1").arg(expectedCount);
        return false;
    }

    const int elemSize = (precision == FloatPrecision::Float64) ? 8
                       : (precision == FloatPrecision::Float32) ? 4
                                                                : 0;
    if (elemSize == 0) {
        errorOut = QStringLiteral("Missing or unsupported floating-point precision CV in binaryDataArray");
        return false;
    }
    if (compression != CompressionMode::None && compression != CompressionMode::Zlib) {
        errorOut = QStringLiteral("Missing or unsupported binary compression CV in binaryDataArray");
        return false;
    }

    const QByteArray cleanB64 = stripAsciiWhitespace(base64Text);
    if (expectedCount == 0 && cleanB64.isEmpty()) {
        return true;
    }

    const auto decodedRes = QByteArray::fromBase64Encoding(
        cleanB64, QByteArray::Base64Encoding | QByteArray::AbortOnBase64DecodingErrors);
    if (decodedRes.decodingStatus != QByteArray::Base64DecodingStatus::Ok) {
        errorOut = QStringLiteral("Malformed Base64 payload in binaryDataArray");
        return false;
    }
    const QByteArray& rawOrCompressed = decodedRes.decoded;

    const qint64 expectedByteCount64 = static_cast<qint64>(expectedCount) * elemSize;
    if (expectedByteCount64 > 0x7FFFFFFFLL) {
        errorOut = QStringLiteral("Spectrum binary payload exceeds maximum supported byte size");
        return false;
    }
    const qsizetype expectedBytes = static_cast<qsizetype>(expectedByteCount64);

    QByteArray rawBytes;
    if (compression == CompressionMode::None) {
        if (rawOrCompressed.size() != expectedBytes) {
            errorOut = QStringLiteral("Uncompressed binaryDataArray byte length mismatch (expected %1 bytes, got %2)")
                           .arg(expectedBytes)
                           .arg(rawOrCompressed.size());
            return false;
        }
        rawBytes = rawOrCompressed;
    } else {
        // mzML MS:1000574 stores a raw RFC 1950 zlib stream with no length prefix,
        // whereas Qt's qUncompress expects a 4-byte big-endian uncompressed byte count.
        const qsizetype maxCompressed = std::max<qsizetype>(65536, expectedBytes * 2 + 1024);
        if (rawOrCompressed.size() > maxCompressed) {
            errorOut = QStringLiteral("Compressed zlib stream exceeds safety bound (%1 bytes)").arg(rawOrCompressed.size());
            return false;
        }
        if (expectedBytes == 0 && rawOrCompressed.isEmpty()) {
            return true;
        }
        QByteArray qtFramed;
        qtFramed.resize(4 + rawOrCompressed.size());
        const quint32 beLen = qToBigEndian<quint32>(static_cast<quint32>(expectedBytes));
        std::memcpy(qtFramed.data(), &beLen, 4);
        if (!rawOrCompressed.isEmpty()) {
            std::memcpy(qtFramed.data() + 4, rawOrCompressed.constData(), static_cast<size_t>(rawOrCompressed.size()));
        }
        rawBytes = qUncompress(qtFramed);
        if (expectedBytes > 0 && rawBytes.isEmpty()) {
            errorOut = QStringLiteral("Corrupt or truncated zlib stream in binaryDataArray");
            return false;
        }
        if (rawBytes.size() != expectedBytes) {
            errorOut = QStringLiteral("Decompressed zlib byte length mismatch (expected %1 bytes, got %2)")
                           .arg(expectedBytes)
                           .arg(rawBytes.size());
            return false;
        }
    }

    outValues.resize(static_cast<size_t>(expectedCount));
    const uchar* ptr = reinterpret_cast<const uchar*>(rawBytes.constData());
    if (precision == FloatPrecision::Float64) {
        for (int i = 0; i < expectedCount; ++i) {
            const quint64 bits = qFromLittleEndian<quint64>(ptr + static_cast<size_t>(i) * 8);
            double val = 0.0;
            std::memcpy(&val, &bits, sizeof(double));
            if (!std::isfinite(val)) {
                errorOut = QStringLiteral("Non-finite 64-bit float encountered at index %1").arg(i);
                return false;
            }
            outValues[static_cast<size_t>(i)] = val;
        }
    } else {
        for (int i = 0; i < expectedCount; ++i) {
            const quint32 bits = qFromLittleEndian<quint32>(ptr + static_cast<size_t>(i) * 4);
            float fval = 0.0f;
            std::memcpy(&fval, &bits, sizeof(float));
            const double val = static_cast<double>(fval);
            if (!std::isfinite(val)) {
                errorOut = QStringLiteral("Non-finite 32-bit float encountered at index %1").arg(i);
                return false;
            }
            outValues[static_cast<size_t>(i)] = val;
        }
    }
    return true;
}

CvParamEntry readCvParamAttributes(const QXmlStreamAttributes& attrs) {
    CvParamEntry p;
    p.accession = attrs.value(QLatin1String("accession")).toString();
    p.name = attrs.value(QLatin1String("name")).toString();
    p.value = attrs.value(QLatin1String("value")).toString();
    p.unitAccession = attrs.value(QLatin1String("unitAccession")).toString();
    p.unitName = attrs.value(QLatin1String("unitName")).toString();
    return p;
}

UserParamEntry readUserParamAttributes(const QXmlStreamAttributes& attrs) {
    UserParamEntry u;
    u.name = attrs.value(QLatin1String("name")).toString();
    u.value = attrs.value(QLatin1String("value")).toString();
    return u;
}

bool appendReferencedGroup(const QString& refId,
                           const QHash<QString, ParamBlock>& groups,
                           std::vector<CvParamEntry>& dstCv,
                           std::vector<UserParamEntry>& dstUser,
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

void applyActivationCv(const CvParamEntry& cv, MSPrecursorInfo& prec) {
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
    } else if (cv.accession == QLatin1String("MS:1000045") || cv.accession == QLatin1String("MS:1000509")) {
        double ce = 0.0;
        if (parseStrictDouble(cv.value, ce)) {
            prec.hasCollisionEnergy = true;
            prec.collisionEnergy = ce;
            if (cv.unitAccession == QLatin1String("UO:0000266") || cv.unitName.compare(QLatin1String("electronvolt"), Qt::CaseInsensitive) == 0) {
                prec.collisionEnergyUnit = QStringLiteral("eV");
            } else if (cv.unitAccession == QLatin1String("UO:0000187") || cv.unitName.contains(QLatin1String("percent"), Qt::CaseInsensitive)) {
                prec.collisionEnergyUnit = QStringLiteral("%");
            } else {
                prec.collisionEnergyUnit = cv.unitName;
            }
        }
    }
}

} // namespace

MSIOResult MzmlReader::readFile(const QString& filePath, const std::atomic<bool>* cancelFlag) {
    QFile file(filePath);
    if (!file.open(QIODevice::ReadOnly)) {
        MSIOResult res;
        res.error = QStringLiteral("Cannot open mzML file '%1': %2").arg(filePath, file.errorString());
        return res;
    }
    return read(&file, filePath, cancelFlag);
}

MSIOResult MzmlReader::readBytes(const QByteArray& bytes,
                                 const QString& sourceLabel,
                                 const std::atomic<bool>* cancelFlag) {
    QBuffer buf;
    buf.setData(bytes);
    buf.open(QIODevice::ReadOnly);
    return read(&buf, sourceLabel, cancelFlag);
}

MSIOResult MzmlReader::read(QIODevice* device,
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
    if (!sourceLabel.isEmpty()) {
        exp.id = QFileInfo(sourceLabel).completeBaseName();
    }

    bool sawMzmlRoot = false;
    bool isIndexedWrapper = false;
    QHash<QString, ParamBlock> refGroups;
    qint64 nextPeakId = 1;

    while (!xml.atEnd()) {
        if (cancelFlag && cancelFlag->load(std::memory_order_relaxed)) {
            res.error = QStringLiteral("Import cancelled");
            return res;
        }
        const auto token = xml.readNext();
        if (token != QXmlStreamReader::StartElement) continue;

        const QStringView tag = xml.name();
        if (!sawMzmlRoot) {
            if (tag == QLatin1String("indexedmzML")) {
                isIndexedWrapper = true;
                continue;
            }
            if (tag == QLatin1String("mzML")) {
                sawMzmlRoot = true;
                const QString idAttr = xml.attributes().value(QLatin1String("id")).toString();
                if (!idAttr.isEmpty()) exp.id = idAttr;
                if (isIndexedWrapper) {
                    exp.processingProvenance.append(QStringLiteral("Loaded from indexedmzML container"));
                }
                continue;
            }
            res.error = QStringLiteral("Invalid mzML root element '<%1>' (expected <mzML> or <indexedmzML>)")
                            .arg(tag.toString());
            return res;
        }

        if (tag == QLatin1String("referenceableParamGroup")) {
            const QString groupId = xml.attributes().value(QLatin1String("id")).toString();
            if (groupId.isEmpty()) {
                res.error = QStringLiteral("<referenceableParamGroup> missing required 'id' attribute");
                return res;
            }
            ParamBlock block;
            while (!(xml.isEndElement() && xml.name() == QLatin1String("referenceableParamGroup")) && !xml.atEnd()) {
                if (xml.readNext() == QXmlStreamReader::StartElement) {
                    if (xml.name() == QLatin1String("cvParam")) {
                        block.cvParams.push_back(readCvParamAttributes(xml.attributes()));
                    } else if (xml.name() == QLatin1String("userParam")) {
                        block.userParams.push_back(readUserParamAttributes(xml.attributes()));
                    }
                }
            }
            refGroups.insert(groupId, std::move(block));
        } else if (tag == QLatin1String("software")) {
            const QString swId = xml.attributes().value(QLatin1String("id")).toString();
            const QString swVer = xml.attributes().value(QLatin1String("version")).toString();
            QString swName = swId;
            while (!(xml.isEndElement() && xml.name() == QLatin1String("software")) && !xml.atEnd()) {
                if (xml.readNext() == QXmlStreamReader::StartElement && xml.name() == QLatin1String("cvParam")) {
                    const CvParamEntry cv = readCvParamAttributes(xml.attributes());
                    if (!cv.name.isEmpty()) swName = cv.name;
                }
            }
            exp.softwareProvenance.append(swVer.isEmpty() ? swName : QStringLiteral("%1 (%2)").arg(swName, swVer));
        } else if (tag == QLatin1String("instrumentConfiguration")) {
            std::vector<CvParamEntry> icCvs;
            std::vector<UserParamEntry> icUsers;
            while (!(xml.isEndElement() && xml.name() == QLatin1String("instrumentConfiguration")) && !xml.atEnd()) {
                if (xml.readNext() == QXmlStreamReader::StartElement) {
                    if (xml.name() == QLatin1String("cvParam")) {
                        icCvs.push_back(readCvParamAttributes(xml.attributes()));
                    } else if (xml.name() == QLatin1String("referenceableParamGroupRef")) {
                        const QString refId = xml.attributes().value(QLatin1String("ref")).toString();
                        if (!appendReferencedGroup(refId, refGroups, icCvs, icUsers, res.error)) return res;
                    }
                }
            }
            for (const CvParamEntry& cv : icCvs) {
                if (exp.instrumentModel.isEmpty() && !cv.name.isEmpty()
                    && cv.accession.startsWith(QLatin1String("MS:"))) {
                    exp.instrumentModel = cv.name;
                }
            }
        } else if (tag == QLatin1String("spectrum")) {
            MSSpectrum spec;
            const QXmlStreamAttributes sAttrs = xml.attributes();
            spec.id = sAttrs.value(QLatin1String("id")).toString();
            if (spec.id.isEmpty()) {
                res.error = QStringLiteral("<spectrum> missing required 'id' attribute");
                return res;
            }
            int idxVal = static_cast<int>(exp.spectra.size());
            if (sAttrs.hasAttribute(QLatin1String("index"))) {
                if (!parseStrictInt(sAttrs.value(QLatin1String("index")), idxVal) || idxVal < 0) {
                    res.error = QStringLiteral("Invalid spectrum index on '%1'").arg(spec.id);
                    return res;
                }
            }
            spec.index = idxVal;
            spec.scanNumber = extractScanNumberFromId(spec.id, static_cast<int>(exp.spectra.size()) + 1);

            int defaultArrayLength = -1;
            if (!sAttrs.hasAttribute(QLatin1String("defaultArrayLength")) ||
                !parseStrictInt(sAttrs.value(QLatin1String("defaultArrayLength")), defaultArrayLength) ||
                defaultArrayLength < 0 || defaultArrayLength > kMaxPointsPerSpectrum) {
                res.error = QStringLiteral("Spectrum '%1' has missing or invalid defaultArrayLength").arg(spec.id);
                return res;
            }

            std::vector<CvParamEntry> specCvs;
            std::vector<UserParamEntry> specUsers;
            std::vector<double> mzValues;
            std::vector<double> intensityValues;
            bool hasMzArray = false;
            bool hasIntensityArray = false;

            while (!(xml.isEndElement() && xml.name() == QLatin1String("spectrum")) && !xml.atEnd()) {
                if (cancelFlag && cancelFlag->load(std::memory_order_relaxed)) {
                    res.error = QStringLiteral("Import cancelled");
                    return res;
                }
                const auto st = xml.readNext();
                if (st != QXmlStreamReader::StartElement) continue;
                const QStringView sTag = xml.name();

                if (sTag == QLatin1String("cvParam")) {
                    specCvs.push_back(readCvParamAttributes(xml.attributes()));
                } else if (sTag == QLatin1String("userParam")) {
                    specUsers.push_back(readUserParamAttributes(xml.attributes()));
                } else if (sTag == QLatin1String("referenceableParamGroupRef")) {
                    const QString refId = xml.attributes().value(QLatin1String("ref")).toString();
                    if (!appendReferencedGroup(refId, refGroups, specCvs, specUsers, res.error)) return res;
                } else if (sTag == QLatin1String("scan")) {
                    std::vector<CvParamEntry> scanCvs;
                    std::vector<UserParamEntry> scanUsers;
                    while (!(xml.isEndElement() && xml.name() == QLatin1String("scan")) && !xml.atEnd()) {
                        if (xml.readNext() == QXmlStreamReader::StartElement) {
                            if (xml.name() == QLatin1String("cvParam")) {
                                scanCvs.push_back(readCvParamAttributes(xml.attributes()));
                            } else if (xml.name() == QLatin1String("userParam")) {
                                scanUsers.push_back(readUserParamAttributes(xml.attributes()));
                            } else if (xml.name() == QLatin1String("referenceableParamGroupRef")) {
                                const QString refId = xml.attributes().value(QLatin1String("ref")).toString();
                                if (!appendReferencedGroup(refId, refGroups, scanCvs, scanUsers, res.error)) return res;
                            }
                        }
                    }
                    for (const CvParamEntry& cv : scanCvs) {
                        if (cv.accession == QLatin1String("MS:1000016")) {
                            double rt = 0.0;
                            if (!parseStrictDouble(cv.value, rt)) {
                                res.error = QStringLiteral("Invalid scan start time in spectrum '%1'").arg(spec.id);
                                return res;
                            }
                            if (cv.unitAccession == QLatin1String("UO:0000031") ||
                                cv.unitName.contains(QLatin1String("minute"), Qt::CaseInsensitive)) {
                                rt *= 60.0;
                            } else if (cv.unitAccession == QLatin1String("UO:0000028") ||
                                       cv.unitName.contains(QLatin1String("millisecond"), Qt::CaseInsensitive)) {
                                rt *= 0.001;
                            }
                            spec.hasRetentionTime = true;
                            spec.retentionTimeSeconds = rt;
                        }
                    }
                    for (const UserParamEntry& u : scanUsers) {
                        if (!u.name.isEmpty()) spec.extraMetadata.insert(u.name, u.value);
                    }
                } else if (sTag == QLatin1String("precursor")) {
                    MSPrecursorInfo prec;
                    prec.spectrumRef = xml.attributes().value(QLatin1String("spectrumRef")).toString();
                    while (!(xml.isEndElement() && xml.name() == QLatin1String("precursor")) && !xml.atEnd()) {
                        if (xml.readNext() != QXmlStreamReader::StartElement) continue;
                        const QStringView pTag = xml.name();
                        if (pTag == QLatin1String("isolationWindow")) {
                            std::vector<CvParamEntry> iwCvs;
                            std::vector<UserParamEntry> iwUsers;
                            while (!(xml.isEndElement() && xml.name() == QLatin1String("isolationWindow")) && !xml.atEnd()) {
                                if (xml.readNext() == QXmlStreamReader::StartElement) {
                                    if (xml.name() == QLatin1String("cvParam")) {
                                        iwCvs.push_back(readCvParamAttributes(xml.attributes()));
                                    } else if (xml.name() == QLatin1String("referenceableParamGroupRef")) {
                                        const QString refId = xml.attributes().value(QLatin1String("ref")).toString();
                                        if (!appendReferencedGroup(refId, refGroups, iwCvs, iwUsers, res.error)) return res;
                                    }
                                }
                            }
                            for (const CvParamEntry& cv : iwCvs) {
                                double val = 0.0;
                                if (cv.accession == QLatin1String("MS:1000827") && parseStrictDouble(cv.value, val)) {
                                    prec.hasIsolationTargetMz = true;
                                    prec.isolationTargetMz = val;
                                } else if (cv.accession == QLatin1String("MS:1000828") && parseStrictDouble(cv.value, val)) {
                                    prec.hasIsolationOffsets = true;
                                    prec.isolationLowerOffset = val;
                                } else if (cv.accession == QLatin1String("MS:1000829") && parseStrictDouble(cv.value, val)) {
                                    prec.hasIsolationOffsets = true;
                                    prec.isolationUpperOffset = val;
                                }
                            }
                        } else if (pTag == QLatin1String("selectedIon")) {
                            std::vector<CvParamEntry> siCvs;
                            std::vector<UserParamEntry> siUsers;
                            while (!(xml.isEndElement() && xml.name() == QLatin1String("selectedIon")) && !xml.atEnd()) {
                                if (xml.readNext() == QXmlStreamReader::StartElement) {
                                    if (xml.name() == QLatin1String("cvParam")) {
                                        siCvs.push_back(readCvParamAttributes(xml.attributes()));
                                    } else if (xml.name() == QLatin1String("referenceableParamGroupRef")) {
                                        const QString refId = xml.attributes().value(QLatin1String("ref")).toString();
                                        if (!appendReferencedGroup(refId, refGroups, siCvs, siUsers, res.error)) return res;
                                    }
                                }
                            }
                            for (const CvParamEntry& cv : siCvs) {
                                if (cv.accession == QLatin1String("MS:1000744")) {
                                    double mz = 0.0;
                                    if (!parseStrictDouble(cv.value, mz) || mz <= 0.0) {
                                        res.error = QStringLiteral("Invalid selected ion m/z in spectrum '%1'").arg(spec.id);
                                        return res;
                                    }
                                    prec.hasSelectedIonMz = true;
                                    prec.selectedIonMz = mz;
                                } else if (cv.accession == QLatin1String("MS:1000041")) {
                                    int z = 0;
                                    if (parseStrictInt(cv.value, z) && z != 0) {
                                        prec.hasChargeState = true;
                                        prec.chargeState = z;
                                    }
                                } else if (cv.accession == QLatin1String("MS:1000042")) {
                                    double pint = 0.0;
                                    if (parseStrictDouble(cv.value, pint)) {
                                        prec.hasPeakIntensity = true;
                                        prec.peakIntensity = pint;
                                    }
                                }
                            }
                        } else if (pTag == QLatin1String("activation")) {
                            std::vector<CvParamEntry> actCvs;
                            std::vector<UserParamEntry> actUsers;
                            while (!(xml.isEndElement() && xml.name() == QLatin1String("activation")) && !xml.atEnd()) {
                                if (xml.readNext() == QXmlStreamReader::StartElement) {
                                    if (xml.name() == QLatin1String("cvParam")) {
                                        actCvs.push_back(readCvParamAttributes(xml.attributes()));
                                    } else if (xml.name() == QLatin1String("referenceableParamGroupRef")) {
                                        const QString refId = xml.attributes().value(QLatin1String("ref")).toString();
                                        if (!appendReferencedGroup(refId, refGroups, actCvs, actUsers, res.error)) return res;
                                    }
                                }
                            }
                            for (const CvParamEntry& cv : actCvs) {
                                applyActivationCv(cv, prec);
                            }
                        }
                    }
                    spec.precursors.push_back(std::move(prec));
                } else if (sTag == QLatin1String("binaryDataArray")) {
                    int arrayLen = defaultArrayLength;
                    if (xml.attributes().hasAttribute(QLatin1String("arrayLength"))) {
                        if (!parseStrictInt(xml.attributes().value(QLatin1String("arrayLength")), arrayLen) ||
                            arrayLen < 0 || arrayLen > kMaxPointsPerSpectrum) {
                            res.error = QStringLiteral("Invalid override arrayLength in spectrum '%1'").arg(spec.id);
                            return res;
                        }
                    }

                    std::vector<CvParamEntry> bdaCvs;
                    std::vector<UserParamEntry> bdaUsers;
                    QString base64Payload;
                    bool sawBinaryTag = false;

                    while (!(xml.isEndElement() && xml.name() == QLatin1String("binaryDataArray")) && !xml.atEnd()) {
                        if (xml.readNext() == QXmlStreamReader::StartElement) {
                            if (xml.name() == QLatin1String("cvParam")) {
                                bdaCvs.push_back(readCvParamAttributes(xml.attributes()));
                            } else if (xml.name() == QLatin1String("userParam")) {
                                bdaUsers.push_back(readUserParamAttributes(xml.attributes()));
                            } else if (xml.name() == QLatin1String("referenceableParamGroupRef")) {
                                const QString refId = xml.attributes().value(QLatin1String("ref")).toString();
                                if (!appendReferencedGroup(refId, refGroups, bdaCvs, bdaUsers, res.error)) return res;
                            } else if (xml.name() == QLatin1String("binary")) {
                                sawBinaryTag = true;
                                base64Payload = xml.readElementText();
                            }
                        }
                    }

                    ArrayRole role = ArrayRole::Unknown;
                    FloatPrecision precision = FloatPrecision::Unknown;
                    CompressionMode compression = CompressionMode::Unknown;
                    QString suppArrayName;

                    for (const CvParamEntry& cv : bdaCvs) {
                        if (cv.accession == QLatin1String("MS:1000514")) {
                            role = ArrayRole::Mz;
                        } else if (cv.accession == QLatin1String("MS:1000515")) {
                            role = ArrayRole::Intensity;
                        } else if (cv.accession == QLatin1String("MS:1000516") ||
                                   cv.accession == QLatin1String("MS:1000517") ||
                                   cv.accession == QLatin1String("MS:1000595") ||
                                   cv.accession == QLatin1String("MS:1000786") ||
                                   cv.accession == QLatin1String("MS:1002477") ||
                                   cv.accession == QLatin1String("MS:1002893") ||
                                   cv.accession == QLatin1String("MS:1003006")) {
                            role = ArrayRole::Supplementary;
                            suppArrayName = cv.name.isEmpty() ? cv.accession : cv.name;
                        } else if (cv.accession == QLatin1String("MS:1000523")) {
                            precision = FloatPrecision::Float64;
                        } else if (cv.accession == QLatin1String("MS:1000521")) {
                            precision = FloatPrecision::Float32;
                        } else if (cv.accession == QLatin1String("MS:1000519") ||
                                   cv.accession == QLatin1String("MS:1000522") ||
                                   cv.accession == QLatin1String("MS:1000520")) {
                            precision = FloatPrecision::UnsupportedInteger;
                        } else if (cv.accession == QLatin1String("MS:1000576")) {
                            compression = CompressionMode::None;
                        } else if (cv.accession == QLatin1String("MS:1000574")) {
                            compression = CompressionMode::Zlib;
                        } else if (cv.accession == QLatin1String("MS:1002312") ||
                                   cv.accession == QLatin1String("MS:1002313") ||
                                   cv.accession == QLatin1String("MS:1002314") ||
                                   cv.accession == QLatin1String("MS:1002746") ||
                                   cv.accession == QLatin1String("MS:1002747") ||
                                   cv.accession == QLatin1String("MS:1002748")) {
                            res.error = QStringLiteral("Unsupported MS-Numpress encoding (%1) in spectrum '%2'")
                                            .arg(cv.accession, spec.id);
                            return res;
                        } else if (cv.name.contains(QLatin1String("compression"), Qt::CaseInsensitive)) {
                            compression = CompressionMode::Unsupported;
                        }
                    }

                    if (!sawBinaryTag) {
                        res.error = QStringLiteral("Missing <binary> element in spectrum '%1'").arg(spec.id);
                        return res;
                    }
                    if (compression == CompressionMode::Unsupported) {
                        res.error = QStringLiteral("Unsupported binary compression in spectrum '%1'").arg(spec.id);
                        return res;
                    }
                    if (role == ArrayRole::Unknown) {
                        res.error = QStringLiteral("binaryDataArray in spectrum '%1' lacks a recognized array-type CV")
                                        .arg(spec.id);
                        return res;
                    }
                    if (role == ArrayRole::Supplementary) {
                        spec.extraMetadata.insert(QStringLiteral("supplementary_array:") + suppArrayName,
                                                  QString::number(arrayLen));
                        continue;
                    }
                    if (precision == FloatPrecision::UnsupportedInteger) {
                        res.error = QStringLiteral("Integer spectrum m/z or intensity encoding is not supported in '%1'")
                                        .arg(spec.id);
                        return res;
                    }
                    if (arrayLen != defaultArrayLength) {
                        res.error = QStringLiteral("Primary m/z or intensity arrayLength (%1) disagrees with defaultArrayLength (%2) in spectrum '%3'")
                                        .arg(arrayLen)
                                        .arg(defaultArrayLength)
                                        .arg(spec.id);
                        return res;
                    }

                    std::vector<double> decoded;
                    QString decErr;
                    if (!decodeBinaryArray(base64Payload, arrayLen, precision, compression, decoded, decErr)) {
                        res.error = QStringLiteral("Spectrum '%1': %2").arg(spec.id, decErr);
                        return res;
                    }

                    if (role == ArrayRole::Mz) {
                        if (hasMzArray) {
                            res.error = QStringLiteral("Duplicate m/z binaryDataArray in spectrum '%1'").arg(spec.id);
                            return res;
                        }
                        hasMzArray = true;
                        mzValues = std::move(decoded);
                    } else if (role == ArrayRole::Intensity) {
                        if (hasIntensityArray) {
                            res.error = QStringLiteral("Duplicate intensity binaryDataArray in spectrum '%1'").arg(spec.id);
                            return res;
                        }
                        hasIntensityArray = true;
                        intensityValues = std::move(decoded);
                    }
                }
            }

            // Apply spectrum-level CV params
            for (const CvParamEntry& cv : specCvs) {
                if (cv.accession == QLatin1String("MS:1000511")) {
                    int lvl = 1;
                    if (!parseStrictInt(cv.value, lvl) || lvl < 1) {
                        res.error = QStringLiteral("Invalid MS level '%1' in spectrum '%2'").arg(cv.value, spec.id);
                        return res;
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
                    if (parseStrictDouble(cv.value, v)) { spec.hasTic = true; spec.tic = v; }
                } else if (cv.accession == QLatin1String("MS:1000504")) {
                    double v = 0.0;
                    if (parseStrictDouble(cv.value, v)) { spec.hasBasePeakMz = true; spec.basePeakMz = v; }
                } else if (cv.accession == QLatin1String("MS:1000505")) {
                    double v = 0.0;
                    if (parseStrictDouble(cv.value, v)) { spec.hasBasePeakIntensity = true; spec.basePeakIntensity = v; }
                }
            }
            for (const UserParamEntry& u : specUsers) {
                if (!u.name.isEmpty()) spec.extraMetadata.insert(u.name, u.value);
            }

            if (defaultArrayLength > 0 && (!hasMzArray || !hasIntensityArray)) {
                res.error = QStringLiteral("Spectrum '%1' is missing required m/z or intensity binaryDataArray")
                                .arg(spec.id);
                return res;
            }
            if (mzValues.size() != intensityValues.size()) {
                res.error = QStringLiteral("Spectrum '%1' m/z count (%2) does not match intensity count (%3)")
                                .arg(spec.id)
                                .arg(mzValues.size())
                                .arg(intensityValues.size());
                return res;
            }

            spec.peaks.resize(mzValues.size());
            for (size_t i = 0; i < mzValues.size(); ++i) {
                if (mzValues[i] < 0.0) {
                    res.error = QStringLiteral("Spectrum '%1' contains negative m/z value %2")
                                    .arg(spec.id)
                                    .arg(mzValues[i]);
                    return res;
                }
                MSPeak pk;
                pk.id = nextPeakId++;
                pk.mz = mzValues[i];
                pk.intensity = intensityValues[i];
                spec.peaks[i] = pk;
            }
            spec.recomputeSummaryMetrics();
            exp.spectra.push_back(std::move(spec));
        } else if (tag == QLatin1String("chromatogramList") || tag == QLatin1String("indexList")) {
            // Skip chromatograms and trailing index list cleanly while still checking XML well-formedness.
            xml.skipCurrentElement();
        }
    }

    if (xml.hasError()) {
        res.error = QStringLiteral("Malformed mzML XML at line %1, column %2: %3")
                        .arg(xml.lineNumber())
                        .arg(xml.columnNumber())
                        .arg(xml.errorString());
        return res;
    }
    if (!sawMzmlRoot) {
        res.error = QStringLiteral("File does not contain an <mzML> document");
        return res;
    }

    res.ok = true;
    res.experiment = std::move(exp);
    return res;
}

} // namespace ms
