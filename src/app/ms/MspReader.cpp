#include "MspReader.h"

#include <QBuffer>
#include <QFile>
#include <QFileInfo>
#include <QRegularExpression>
#include <cmath>

namespace ms {
namespace {

bool parseMspDouble(const QByteArray& tok, double& out) {
    if (tok.isEmpty()) return false;
    bool ok = false;
    const double v = tok.toDouble(&ok);
    if (!ok || !std::isfinite(v)) return false;
    out = v;
    return true;
}

// "2", "2+", "+2", "-1", "1-". Unsigned values give a positive charge.
bool parseMspCharge(const QString& text, int& charge) {
    static const QRegularExpression kRe(QStringLiteral("^\\s*([+-]?)\\s*(\\d+)\\s*([+-]?)\\s*$"));
    const QRegularExpressionMatch m = kRe.match(text);
    if (!m.hasMatch() || (!m.captured(1).isEmpty() && !m.captured(3).isEmpty())) return false;
    bool ok = false;
    const int z = m.captured(2).toInt(&ok);
    if (!ok || z <= 0 || z > 99) return false;
    const bool neg = m.captured(1) == QLatin1String("-") || m.captured(3) == QLatin1String("-");
    charge = neg ? -z : z;
    return true;
}

// Charge of an adduct such as "[M+H]+", "[M+2H]2+", "[M-H]-". A missing digit means
// one charge, so a multi-adduct body with no digit after the bracket ("[M+2H]+")
// is ambiguous and is skipped.
bool parseMspAdductCharge(const QString& text, int& charge) {
    static const QRegularExpression kRe(QStringLiteral("^\\s*\\[([^\\[\\]]+)\\]\\s*(\\d*)([+-])\\s*$"));
    static const QRegularExpression kMultiAdduct(QStringLiteral("[+-]\\d+[A-Za-z]"));
    const QRegularExpressionMatch m = kRe.match(text);
    if (!m.hasMatch()) return false;
    int z = 1;
    if (!m.captured(2).isEmpty()) {
        bool ok = false;
        z = m.captured(2).toInt(&ok);
        if (!ok || z <= 0 || z > 99) return false;
    } else if (m.captured(1).contains(kMultiAdduct)) {
        return false;
    }
    charge = m.captured(3) == QLatin1String("-") ? -z : z;
    return true;
}

} // namespace

MSIOResult MspReader::readFile(const QString& filePath, const std::atomic<bool>* cancelFlag) {
    QFile file(filePath);
    if (!file.open(QIODevice::ReadOnly)) {
        MSIOResult res;
        res.error = QStringLiteral("Cannot open MSP file '%1': %2").arg(filePath, file.errorString());
        return res;
    }
    return parseDevice(&file, filePath, cancelFlag);
}

MSIOResult MspReader::readBytes(const QByteArray& bytes,
                                const QString& sourceLabel,
                                const std::atomic<bool>* cancelFlag) {
    QBuffer buf;
    buf.setData(bytes);
    buf.open(QIODevice::ReadOnly);
    return parseDevice(&buf, sourceLabel, cancelFlag);
}

MSIOResult MspReader::parseDevice(QIODevice* device,
                                  const QString& sourceLabel,
                                  const std::atomic<bool>* cancelFlag) {
    MSIOResult res;
    if (!device || !device->isReadable()) {
        res.error = QStringLiteral("MSP input stream is not readable");
        return res;
    }

    MSExperiment exp;
    exp.sourcePath = sourceLabel;
    exp.sourceFormat = QStringLiteral("MSP");
    exp.id = sourceLabel.isEmpty() ? QStringLiteral("msp_import") : QFileInfo(sourceLabel).completeBaseName();

    enum class State { Idle, InHeaders, InPeaks };
    State state = State::Idle;

    MSSpectrum curSpec;
    MSPrecursorInfo curPrec;
    bool hasCurPrec = false;
    bool chargeFromField = false;
    int expectedPeaks = -1;
    qint64 nextPeakId = 1;
    int negativeIntensityCount = 0;
    qint64 lineNum = 0;

    auto finalizeRecord = [&]() -> bool {
        if (state == State::Idle) return true;
        if (expectedPeaks < 0) {
            res.error = QStringLiteral("MSP line %1: record '%2' missing required 'Num Peaks' field")
                            .arg(lineNum)
                            .arg(curSpec.title);
            return false;
        }
        if (static_cast<int>(curSpec.peaks.size()) != expectedPeaks) {
            res.error = QStringLiteral("MSP line %1: record '%2' declared Num Peaks=%3, but parsed %4 peaks")
                            .arg(lineNum)
                            .arg(curSpec.title)
                            .arg(expectedPeaks)
                            .arg(curSpec.peaks.size());
            return false;
        }
        if (hasCurPrec || curPrec.hasChargeState || !curPrec.activationMethod.isEmpty() || curPrec.hasCollisionEnergy) {
            curSpec.precursors.push_back(curPrec);
        }
        curSpec.recomputeSummaryMetrics();
        exp.spectra.push_back(std::move(curSpec));
        state = State::Idle;
        expectedPeaks = -1;
        hasCurPrec = false;
        return true;
    };

    auto startNewRecord = [&]() {
        curSpec = MSSpectrum{};
        curSpec.index = static_cast<int>(exp.spectra.size());
        curSpec.scanNumber = curSpec.index + 1;
        curSpec.id = QStringLiteral("scan=%1").arg(curSpec.scanNumber);
        curSpec.msLevel = 1;
        curSpec.representation = MSSpectrumRepresentation::Centroid;
        curPrec = MSPrecursorInfo{};
        hasCurPrec = false;
        chargeFromField = false;
        expectedPeaks = -1;
        state = State::InHeaders;
    };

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
        const QByteArray trimmed = rawLine.trimmed();

        if (trimmed.isEmpty()) {
            if (state != State::Idle) {
                if (!finalizeRecord()) return res;
            }
            continue;
        }

        if (state == State::Idle && trimmed.startsWith('#')) {
            continue;
        }

        // If we already read all declared peaks and the next record starts immediately without a blank line
        if (state == State::InPeaks && expectedPeaks >= 0 &&
            static_cast<int>(curSpec.peaks.size()) == expectedPeaks &&
            trimmed.contains(':')) {
            const qsizetype colonPos = trimmed.indexOf(':');
            const QByteArray maybeKey = trimmed.left(colonPos).trimmed();
            if (maybeKey.compare("Name", Qt::CaseInsensitive) == 0) {
                if (!finalizeRecord()) return res;
            }
        }

        if (state == State::Idle) {
            startNewRecord();
        }

        if (state == State::InHeaders) {
            const qsizetype colonPos = trimmed.indexOf(':');
            if (colonPos <= 0) {
                res.error = QStringLiteral("MSP line %1: malformed header line '%2' (expected 'Key: Value')")
                                .arg(lineNum)
                                .arg(QString::fromUtf8(trimmed.left(80)));
                return res;
            }
            const QString rawKey = QString::fromUtf8(trimmed.left(colonPos).trimmed());
            const QString key = rawKey.toLower();
            const QString val = QString::fromUtf8(trimmed.mid(colonPos + 1).trimmed());

            if (key == QLatin1String("num peaks") || key == QLatin1String("num_peaks")) {
                bool ok = false;
                const int n = val.toInt(&ok);
                if (!ok || n < 0 || n > 5000000) {
                    res.error = QStringLiteral("MSP line %1: invalid Num Peaks '%2'").arg(lineNum).arg(val);
                    return res;
                }
                expectedPeaks = n;
                state = State::InPeaks;
            } else if (key == QLatin1String("name")) {
                curSpec.title = val;
            } else if (key == QLatin1String("ion_mode") || key == QLatin1String("ion mode") || key == QLatin1String("ionmode")) {
                const QString u = val.toUpper();
                if (u.startsWith('P')) curSpec.polarity = MSPolarity::Positive;
                else if (u.startsWith('N')) curSpec.polarity = MSPolarity::Negative;
            } else if (key == QLatin1String("spectrum_type") || key == QLatin1String("spectrum type") || key == QLatin1String("ms_level") || key == QLatin1String("mslevel")) {
                const QString u = val.toUpper();
                if (u == QLatin1String("MS1") || u == QLatin1String("1") || u == QLatin1String("EI-B") || u == QLatin1String("MS")) {
                    curSpec.msLevel = 1;
                } else if (u.startsWith(QLatin1String("MS")) && u.size() >= 3) {
                    bool ok = false;
                    const int lvl = u.mid(2).toInt(&ok);
                    curSpec.msLevel = (ok && lvl >= 1) ? lvl : 2;
                } else {
                    bool ok = false;
                    const int lvl = u.toInt(&ok);
                    if (ok && lvl >= 1) curSpec.msLevel = lvl;
                }
            } else if (key == QLatin1String("precursormz") || key == QLatin1String("precursor_mz") || key == QLatin1String("precursor m/z")) {
                double pmz = 0.0;
                if (!parseMspDouble(val.toUtf8(), pmz) || pmz <= 0.0) {
                    res.error = QStringLiteral("MSP line %1: invalid PrecursorMZ '%2'").arg(lineNum).arg(val);
                    return res;
                }
                curPrec.hasSelectedIonMz = true;
                curPrec.selectedIonMz = pmz;
                curPrec.hasIsolationTargetMz = true;
                curPrec.isolationTargetMz = pmz;
                hasCurPrec = true;
                if (curSpec.msLevel < 2) curSpec.msLevel = 2;
            } else if (key == QLatin1String("collision_energy") || key == QLatin1String("collision energy")) {
                static const QRegularExpression kNumRe(QStringLiteral("([+-]?(?:\\d+\\.?\\d*|\\.\\d+)(?:[eE][+-]?\\d+)?)"));
                const QRegularExpressionMatch m = kNumRe.match(val);
                if (m.hasMatch()) {
                    double ce = 0.0;
                    if (parseMspDouble(m.captured(1).toUtf8(), ce)) {
                        curPrec.hasCollisionEnergy = true;
                        curPrec.collisionEnergy = ce;
                        curPrec.collisionEnergyUnit = collisionEnergyUnitNearMatch(val, m.capturedStart(1), m.capturedEnd(1));
                    }
                }
                if (val.contains(QLatin1String("HCD"), Qt::CaseInsensitive)) curPrec.activationMethod = QStringLiteral("HCD");
                else if (val.contains(QLatin1String("CID"), Qt::CaseInsensitive)) curPrec.activationMethod = QStringLiteral("CID");
                curSpec.extraMetadata.insert(rawKey, val);
            } else if (key == QLatin1String("charge")) {
                int z = 0;
                if (parseMspCharge(val, z)) {
                    curPrec.hasChargeState = true;
                    curPrec.chargeState = z;
                    chargeFromField = true;
                }
                curSpec.extraMetadata.insert(rawKey, val);
            } else if (key == QLatin1String("precursor_type") || key == QLatin1String("precursor type") ||
                       key == QLatin1String("precursortype")) {
                int z = 0;
                if (!chargeFromField && parseMspAdductCharge(val, z)) {
                    curPrec.hasChargeState = true;
                    curPrec.chargeState = z;
                }
                curSpec.extraMetadata.insert(rawKey, val);
            } else if (key == QLatin1String("retention_time") || key == QLatin1String("retentiontime") || key == QLatin1String("rt")) {
                static const QRegularExpression kNumRe(QStringLiteral("([+-]?(?:\\d+\\.?\\d*|\\.\\d+)(?:[eE][+-]?\\d+)?)"));
                const QRegularExpressionMatch m = kNumRe.match(val);
                double rt = 0.0;
                if (m.hasMatch() && parseMspDouble(m.captured(1).toUtf8(), rt)) {
                    if (val.contains(QLatin1String("min"), Qt::CaseInsensitive)) rt *= 60.0;
                    if (std::isfinite(rt)) {
                        curSpec.hasRetentionTime = true;
                        curSpec.retentionTimeSeconds = rt;
                    } else {
                        curSpec.extraMetadata.insert(rawKey, val);
                    }
                } else {
                    curSpec.extraMetadata.insert(rawKey, val);
                }
            } else if (key == QLatin1String("instrument") || key == QLatin1String("instrument_type")) {
                if (exp.instrumentModel.isEmpty()) exp.instrumentModel = val;
                curSpec.extraMetadata.insert(rawKey, val);
            } else {
                curSpec.extraMetadata.insert(rawKey, val);
            }
            continue;
        }

        // Tokenize peak pairs outside quoted annotations. A semicolon ends a peak entry.
        bool hasMz = false;
        bool canAnnotate = false;
        double mz = 0.0;
        auto malformedPeak = [&] {
            res.error = QStringLiteral("MSP line %1: malformed peak entry '%2'")
                            .arg(lineNum)
                            .arg(QString::fromUtf8(trimmed.left(60)));
        };
        auto isDelimiter = [](char ch) {
            return ch == ' ' || ch == '\t' || ch == ',' || ch == '(' || ch == ')' || ch == ';';
        };
        for (qsizetype pos = 0; pos < trimmed.size();) {
            const char ch = trimmed[pos];
            if (ch == '"') {
                const qsizetype end = trimmed.indexOf('"', pos + 1);
                if (end < 0 || hasMz || !canAnnotate) {
                    malformedPeak();
                    return res;
                }
                const QString annotation = QString::fromUtf8(trimmed.mid(pos + 1, end - pos - 1)).trimmed();
                if (!annotation.isEmpty()) {
                    QString& peakAnnotation = curSpec.peaks.back().annotation;
                    if (!peakAnnotation.isEmpty()) peakAnnotation += QLatin1Char(' ');
                    peakAnnotation += annotation;
                }
                pos = end + 1;
            } else if (isDelimiter(ch)) {
                if (ch == ';') {
                    if (hasMz) {
                        malformedPeak();
                        return res;
                    }
                    canAnnotate = false;
                }
                ++pos;
            } else {
                const qsizetype start = pos++;
                while (pos < trimmed.size() && !isDelimiter(trimmed[pos]) && trimmed[pos] != '"') ++pos;
                double value = 0.0;
                if (!parseMspDouble(trimmed.sliced(start, pos - start), value) ||
                    (!hasMz && value < 0.0)) {
                    res.error = QStringLiteral("MSP line %1: invalid peak m/z or intensity '%2'")
                                    .arg(lineNum)
                                    .arg(QString::fromUtf8(trimmed.left(60)));
                    return res;
                }
                if (hasMz) {
                    if (static_cast<int>(curSpec.peaks.size()) >= 5000000) {
                        res.error = QStringLiteral("MSP line %1: spectrum exceeds maximum supported peak count (5000000)").arg(lineNum);
                        return res;
                    }
                    MSPeak pk;
                    pk.id = nextPeakId++;
                    pk.mz = mz;
                    pk.intensity = clampNegativeIntensity(value, negativeIntensityCount);
                    curSpec.peaks.push_back(std::move(pk));
                    canAnnotate = true;
                } else {
                    mz = value;
                }
                hasMz = !hasMz;
            }
        }
        if (hasMz) {
            malformedPeak();
            return res;
        }
    }

    if (state != State::Idle) {
        if (!finalizeRecord()) return res;
    }

    if (exp.spectra.empty()) {
        res.error = QStringLiteral("MSP file contains no spectrum records");
        return res;
    }

    appendNegativeIntensityWarning(res.warnings, QStringLiteral("MSP"), negativeIntensityCount);
    res.ok = true;
    res.experiment = std::move(exp);
    return res;
}

} // namespace ms
