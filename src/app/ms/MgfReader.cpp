#include "MgfReader.h"

#include <QBuffer>
#include <QFile>
#include <QFileInfo>
#include <QRegularExpression>
#include <cmath>

namespace ms {
namespace {

bool parseCNumber(const QByteArray& tok, double& out) {
    if (tok.isEmpty()) return false;
    bool ok = false;
    const double v = tok.toDouble(&ok);
    if (!ok || !std::isfinite(v)) return false;
    out = v;
    return true;
}

// polarity stays Unknown when the charge carries no sign. firstOnly is set when a
// multi-charge value was cut to its first charge.
bool parseMgfCharge(const QString& raw, int& charge, MSPolarity& polarity, bool& firstOnly) {
    QString s = raw.trimmed();
    if (s.isEmpty()) return false;
    // Handle multi-charge strings like "2+ and 3+" by taking the primary first token
    const qsizetype commaOrAnd = s.indexOf(QRegularExpression(QStringLiteral("(?:,|\\band\\b)"), QRegularExpression::CaseInsensitiveOption));
    if (commaOrAnd > 0) {
        s = s.left(commaOrAnd).trimmed();
        firstOnly = true;
    }

    MSPolarity pol = MSPolarity::Unknown;
    if (s.endsWith('+')) {
        pol = MSPolarity::Positive;
        s.chop(1);
    } else if (s.endsWith('-')) {
        pol = MSPolarity::Negative;
        s.chop(1);
    } else if (s.startsWith('+')) {
        pol = MSPolarity::Positive;
        s.remove(0, 1);
    } else if (s.startsWith('-')) {
        pol = MSPolarity::Negative;
        s.remove(0, 1);
    }

    bool ok = false;
    const int z = s.trimmed().toInt(&ok);
    if (!ok || z <= 0) return false;
    charge = pol == MSPolarity::Negative ? -z : z;
    polarity = pol;
    return true;
}

// True for an empty CHARGE value or a zero charge ("0", "0+"), which both mean "unknown".
bool isUnknownMgfCharge(const QString& raw) {
    QString s = raw.trimmed();
    if (s.isEmpty()) return true;
    if (s.endsWith('+') || s.endsWith('-')) s.chop(1);
    else if (s.startsWith('+') || s.startsWith('-')) s.remove(0, 1);
    return s.trimmed() == QLatin1String("0");
}

} // namespace

MSIOResult MgfReader::readFile(const QString& filePath, const std::atomic<bool>* cancelFlag) {
    QFile file(filePath);
    if (!file.open(QIODevice::ReadOnly)) {
        MSIOResult res;
        res.error = QStringLiteral("Cannot open MGF file '%1': %2").arg(filePath, file.errorString());
        return res;
    }
    return parseDevice(&file, filePath, cancelFlag);
}

MSIOResult MgfReader::readBytes(const QByteArray& bytes,
                                const QString& sourceLabel,
                                const std::atomic<bool>* cancelFlag) {
    QBuffer buf;
    buf.setData(bytes);
    buf.open(QIODevice::ReadOnly);
    return parseDevice(&buf, sourceLabel, cancelFlag);
}

MSIOResult MgfReader::parseDevice(QIODevice* device,
                                  const QString& sourceLabel,
                                  const std::atomic<bool>* cancelFlag) {
    MSIOResult res;
    if (!device || !device->isReadable()) {
        res.error = QStringLiteral("MGF input stream is not readable");
        return res;
    }

    MSExperiment exp;
    exp.sourcePath = sourceLabel;
    exp.sourceFormat = QStringLiteral("MGF");
    exp.id = sourceLabel.isEmpty() ? QStringLiteral("mgf_import") : QFileInfo(sourceLabel).completeBaseName();

    bool inIons = false;
    bool sawPeakInBlock = false;
    int defaultCharge = 0;
    MSPolarity defaultPolarity = MSPolarity::Unknown;
    MSSpectrum curSpec;
    MSPrecursorInfo precursorDefaults;
    // Per block: whether a CHARGE line was seen, and which charges came without a sign.
    // Signs are settled at END IONS, so the order of the lines does not matter.
    bool blockChargeSeen = false;
    bool pepmassPolaritySet = false;
    bool defaultsUnsigned = false;
    std::vector<bool> precursorUnsigned;
    std::vector<bool> precursorExplicitUnknown;
    qint64 nextPeakId = 1;
    int negativeIntensityCount = 0;
    qint64 lineNum = 0;
    int multiChargeCount = 0;
    int unknownChargeCount = 0;

    while (!device->atEnd()) {
        if (cancelFlag && cancelFlag->load(std::memory_order_relaxed)) {
            res.error = QStringLiteral("Import cancelled");
            return res;
        }
        QByteArray rawLine = device->readLine();
        ++lineNum;
        if (lineNum == 1 && rawLine.startsWith("\xEF\xBB\xBF")) {
            rawLine.remove(0, 3);
        }
        const QByteArray line = rawLine.trimmed();
        if (line.isEmpty()) continue;

        if (!inIons) {
            const char c0 = line[0];
            if (c0 == '#' || c0 == ';' || c0 == '!' || c0 == '/') continue;

            if (line.compare("BEGIN IONS", Qt::CaseInsensitive) == 0) {
                inIons = true;
                sawPeakInBlock = false;
                curSpec = MSSpectrum{};
                curSpec.index = static_cast<int>(exp.spectra.size());
                curSpec.scanNumber = curSpec.index + 1;
                curSpec.id = QStringLiteral("index=%1").arg(curSpec.index);
                curSpec.msLevel = 2;
                curSpec.representation = MSSpectrumRepresentation::Centroid;
                curSpec.polarity = defaultPolarity;

                precursorDefaults = MSPrecursorInfo{};
                precursorDefaults.hasChargeState = defaultCharge != 0;
                precursorDefaults.chargeState = defaultCharge;
                blockChargeSeen = false;
                pepmassPolaritySet = false;
                defaultsUnsigned = false;
                precursorUnsigned.clear();
                precursorExplicitUnknown.clear();
                continue;
            }

            const qsizetype eq = line.indexOf('=');
            if (eq > 0) {
                const QString key = QString::fromUtf8(line.left(eq).trimmed()).toUpper();
                const QString val = QString::fromUtf8(line.mid(eq + 1).trimmed());
                if (key == QLatin1String("CHARGE") && isUnknownMgfCharge(val)) {
                    ++unknownChargeCount;
                    defaultCharge = 0;
                    defaultPolarity = MSPolarity::Unknown;
                } else if (key == QLatin1String("CHARGE")) {
                    int z = 0;
                    MSPolarity pol = MSPolarity::Unknown;
                    bool firstOnly = false;
                    if (!parseMgfCharge(val, z, pol, firstOnly)) {
                        res.error = QStringLiteral("MGF line %1: invalid global CHARGE='%2'").arg(lineNum).arg(val);
                        return res;
                    }
                    if (firstOnly) ++multiChargeCount;
                    defaultCharge = z;
                    defaultPolarity = pol;
                } else if (key == QLatin1String("COM")) {
                    exp.extraMetadata.insert(QStringLiteral("COM"), val);
                } else {
                    exp.extraMetadata.insert(key, val);
                }
                continue;
            }

            res.error = QStringLiteral("MGF line %1: unexpected content outside BEGIN IONS block: '%2'")
                            .arg(lineNum)
                            .arg(QString::fromUtf8(line.left(80)));
            return res;
        }

        // Inside BEGIN IONS ... END IONS
        if (line.compare("END IONS", Qt::CaseInsensitive) == 0) {
            // A charge without a sign takes the sign of a negative-mode spectrum.
            if (curSpec.polarity == MSPolarity::Negative) {
                if (defaultsUnsigned && precursorDefaults.chargeState > 0)
                    precursorDefaults.chargeState = -precursorDefaults.chargeState;
                for (size_t i = 0; i < curSpec.precursors.size() && i < precursorUnsigned.size(); ++i) {
                    MSPrecursorInfo& prec = curSpec.precursors[i];
                    if (precursorUnsigned[i] && prec.hasChargeState && prec.chargeState > 0) prec.chargeState = -prec.chargeState;
                }
            }
            if (curSpec.msLevel >= 2 && curSpec.precursors.empty() &&
                (precursorDefaults.hasChargeState || !precursorDefaults.activationMethod.isEmpty() ||
                 precursorDefaults.hasCollisionEnergy)) {
                curSpec.precursors.push_back(precursorDefaults);
            }
            for (size_t i = 0; i < curSpec.precursors.size(); ++i) {
                MSPrecursorInfo& prec = curSpec.precursors[i];
                const bool suppressGlobal = (i < precursorExplicitUnknown.size() && precursorExplicitUnknown[i]) && !blockChargeSeen;
                if (!prec.hasChargeState && !suppressGlobal) {
                    prec.hasChargeState = precursorDefaults.hasChargeState;
                    prec.chargeState = precursorDefaults.chargeState;
                }
                prec.activationMethod = precursorDefaults.activationMethod;
                prec.hasCollisionEnergy = precursorDefaults.hasCollisionEnergy;
                prec.collisionEnergy = precursorDefaults.collisionEnergy;
                prec.collisionEnergyUnit = precursorDefaults.collisionEnergyUnit;
            }
            curSpec.recomputeSummaryMetrics();
            exp.spectra.push_back(std::move(curSpec));
            inIons = false;
            continue;
        }
        if (line.compare("BEGIN IONS", Qt::CaseInsensitive) == 0) {
            res.error = QStringLiteral("MGF line %1: nested BEGIN IONS without matching END IONS").arg(lineNum);
            return res;
        }
        const char c0 = line[0];
        if (c0 == '#' || c0 == ';' || c0 == '!' || c0 == '/') continue;

        const qsizetype eq = line.indexOf('=');
        if (eq > 0 && !sawPeakInBlock) {
            const QString rawKey = QString::fromUtf8(line.left(eq).trimmed());
            const QString key = rawKey.toUpper();
            const QString val = QString::fromUtf8(line.mid(eq + 1).trimmed());

            if (key == QLatin1String("TITLE")) {
                curSpec.title = val;
            } else if (key == QLatin1String("PEPMASS")) {
                const QList<QByteArray> parts = line.mid(eq + 1).simplified().split(' ');
                double pmz = 0.0;
                if (parts.isEmpty() || !parseCNumber(parts[0], pmz) || pmz <= 0.0) {
                    res.error = QStringLiteral("MGF line %1: invalid PEPMASS '%2'").arg(lineNum).arg(val);
                    return res;
                }
                MSPrecursorInfo curPrec;
                bool unsignedCharge = false;
                bool explicitUnknownCharge = false;
                curPrec.hasSelectedIonMz = true;
                curPrec.selectedIonMz = pmz;
                curPrec.hasIsolationTargetMz = true;
                curPrec.isolationTargetMz = pmz;
                if (parts.size() >= 2) {
                    double pint = 0.0;
                    if (!parseCNumber(parts[1], pint)) {
                        res.error = QStringLiteral("MGF line %1: invalid PEPMASS intensity '%2'").arg(lineNum).arg(val);
                        return res;
                    }
                    curPrec.hasPeakIntensity = true;
                    curPrec.peakIntensity = clampNegativeIntensity(pint, negativeIntensityCount);
                }
                if (parts.size() >= 3 && isUnknownMgfCharge(QString::fromUtf8(parts[2]))) {
                    // Charge 0 means unknown, as for CHARGE=0; leave hasChargeState false.
                    // Track per-precursor so file-level CHARGE does not fill this precursor at END IONS,
                    // without clearing shared defaults for sibling PEPMASS entries; a block CHARGE still applies.
                    ++unknownChargeCount;
                    explicitUnknownCharge = true;
                    curPrec.hasChargeState = false;
                    curPrec.chargeState = 0;
                } else if (parts.size() >= 3) {
                    int z = 0;
                    MSPolarity pol = MSPolarity::Unknown;
                    bool firstOnly = false;
                    if (!parseMgfCharge(QString::fromUtf8(parts[2]), z, pol, firstOnly)) {
                        res.error = QStringLiteral("MGF line %1: invalid PEPMASS charge '%2'").arg(lineNum).arg(val);
                        return res;
                    }
                    unsignedCharge = pol == MSPolarity::Unknown;
                    curPrec.hasChargeState = true;
                    curPrec.chargeState = z;
                    if (firstOnly) ++multiChargeCount;
                    if (pol != MSPolarity::Unknown) {
                        curSpec.polarity = pol;
                        pepmassPolaritySet = true;
                    }
                }
                curSpec.precursors.push_back(std::move(curPrec));
                precursorUnsigned.push_back(unsignedCharge);
                precursorExplicitUnknown.push_back(explicitUnknownCharge);
            } else if (key == QLatin1String("CHARGE") && isUnknownMgfCharge(val)) {
                // Charge 0 or empty means unknown; leave hasChargeState false.
                ++unknownChargeCount;
                blockChargeSeen = true;
                defaultsUnsigned = false;
                precursorDefaults.hasChargeState = false;
                precursorDefaults.chargeState = 0;
                if (!pepmassPolaritySet) curSpec.polarity = MSPolarity::Unknown;
            } else if (key == QLatin1String("CHARGE")) {
                int z = 0;
                MSPolarity pol = MSPolarity::Unknown;
                bool firstOnly = false;
                if (!parseMgfCharge(val, z, pol, firstOnly)) {
                    res.error = QStringLiteral("MGF line %1: invalid CHARGE '%2'").arg(lineNum).arg(val);
                    return res;
                }
                if (firstOnly) ++multiChargeCount;
                blockChargeSeen = true;
                defaultsUnsigned = pol == MSPolarity::Unknown;
                precursorDefaults.hasChargeState = true;
                precursorDefaults.chargeState = z;
                if (pol != MSPolarity::Unknown) curSpec.polarity = pol;
            } else if (key == QLatin1String("RTINSECONDS")) {
                QString rtToken = val;
                // A '-' right after an exponent marker ("1.5e-3") is not a range separator.
                qsizetype dash = -1;
                for (qsizetype i = 1; i < rtToken.size(); ++i) {
                    if (rtToken[i] == QLatin1Char('-') && rtToken[i - 1] != QLatin1Char('e') &&
                        rtToken[i - 1] != QLatin1Char('E')) {
                        dash = i;
                        break;
                    }
                }
                if (dash > 0) rtToken = rtToken.left(dash);
                double rt = 0.0;
                if (!parseCNumber(rtToken.toUtf8(), rt)) {
                    res.error = QStringLiteral("MGF line %1: invalid RTINSECONDS '%2'").arg(lineNum).arg(val);
                    return res;
                }
                curSpec.hasRetentionTime = true;
                curSpec.retentionTimeSeconds = rt;
            } else if (key == QLatin1String("SCANS")) {
                bool ok = false;
                const int sc = val.section('-', 0, 0).trimmed().toInt(&ok);
                if (ok && sc >= 0) {
                    curSpec.scanNumber = sc;
                    curSpec.id = QStringLiteral("scan=%1").arg(sc);
                } else {
                    curSpec.extraMetadata.insert(rawKey, val);
                }
            } else if (key == QLatin1String("MSLEVEL") || key == QLatin1String("MS_LEVEL")) {
                bool ok = false;
                const int lvl = val.toInt(&ok);
                if (!ok || lvl < 1) {
                    res.error = QStringLiteral("MGF line %1: invalid MSLEVEL '%2'").arg(lineNum).arg(val);
                    return res;
                }
                curSpec.msLevel = lvl;
            } else if (key == QLatin1String("ACTIVATION")) {
                precursorDefaults.activationMethod = val;
            } else if (key == QLatin1String("COLLISION_ENERGY") || key == QLatin1String("CE")) {
                double ce = 0.0;
                static const QRegularExpression kCeRe(
                    QStringLiteral("^\\s*(?:(NCE|normalized|normalised)\\s+)?([+-]?(?:\\d+\\.?\\d*|\\.\\d+)(?:[eE][+-]?\\d+)?)(?:\\s*(%|eV|NCE|normalized|normalised))?\\s*$"),
                    QRegularExpression::CaseInsensitiveOption);
                const QRegularExpressionMatch m = kCeRe.match(val);
                const QString prefixUnit = (m.hasMatch() && !m.captured(1).isEmpty()) ? collisionEnergyUnitFromText(m.captured(1)) : QString();
                const QString suffixUnit = (m.hasMatch() && !m.captured(3).isEmpty()) ? collisionEnergyUnitFromText(m.captured(3)) : QString();
                const bool unitConflict = !prefixUnit.isEmpty() && !suffixUnit.isEmpty() && prefixUnit != suffixUnit;
                if (m.hasMatch() && !unitConflict && parseCNumber(m.captured(2).toUtf8(), ce)) {
                    precursorDefaults.hasCollisionEnergy = true;
                    precursorDefaults.collisionEnergy = ce;
                    precursorDefaults.collisionEnergyUnit = !suffixUnit.isEmpty() ? suffixUnit : prefixUnit;
                } else {
                    curSpec.extraMetadata.insert(rawKey, val);
                }
            } else {
                curSpec.extraMetadata.insert(rawKey, val);
            }
            continue;
        }

        // Peak line: <mz> <intensity> [optional fragment charge / annotation]
        sawPeakInBlock = true;
        const QByteArray norm = QByteArray(line).replace('\t', ' ').simplified();
        const QList<QByteArray> cols = norm.split(' ');
        if (cols.size() < 2) {
            res.error = QStringLiteral("MGF line %1: malformed peak line '%2'")
                            .arg(lineNum)
                            .arg(QString::fromUtf8(line.left(80)));
            return res;
        }
        double mz = 0.0;
        double intensity = 0.0;
        if (!parseCNumber(cols[0], mz) || !parseCNumber(cols[1], intensity) || mz < 0.0) {
            res.error = QStringLiteral("MGF line %1: invalid peak m/z or intensity '%2'")
                            .arg(lineNum)
                            .arg(QString::fromUtf8(line.left(80)));
            return res;
        }
        if (static_cast<int>(curSpec.peaks.size()) >= 5000000) {
            res.error = QStringLiteral("MGF line %1: spectrum exceeds maximum supported peak count (5000000)").arg(lineNum);
            return res;
        }
        MSPeak pk;
        pk.id = nextPeakId++;
        pk.mz = mz;
        pk.intensity = clampNegativeIntensity(intensity, negativeIntensityCount);
        if (cols.size() >= 3) {
            QByteArray extra;
            for (qsizetype ci = 2; ci < cols.size(); ++ci) {
                if (!extra.isEmpty()) extra.append(' ');
                extra.append(cols[ci]);
            }
            pk.annotation = QString::fromUtf8(extra);
        }
        curSpec.peaks.push_back(std::move(pk));
    }

    if (inIons) {
        res.error = QStringLiteral("MGF file ended inside an unclosed BEGIN IONS block");
        return res;
    }
    if (exp.spectra.empty()) {
        res.error = QStringLiteral("MGF file contains no BEGIN IONS spectra");
        return res;
    }

    if (multiChargeCount > 0) {
        res.warnings.append(QStringLiteral("MGF: %1 CHARGE value(s) listed several charge states; only the first charge of each was kept.")
                                .arg(multiChargeCount));
    }
    if (unknownChargeCount > 0) {
        res.warnings.append(QStringLiteral("MGF: %1 CHARGE value(s) were 0 or empty and were treated as unknown charge.")
                                .arg(unknownChargeCount));
    }
    appendNegativeIntensityWarning(res.warnings, QStringLiteral("MGF"), negativeIntensityCount);
    res.ok = true;
    res.experiment = std::move(exp);
    return res;
}

} // namespace ms
