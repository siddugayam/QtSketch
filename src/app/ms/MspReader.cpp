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

// Split an MSP peak line on `;` outside double-quoted peak comments
QList<QByteArray> splitMspSegmentsOutsideQuotes(const QByteArray& line) {
    QList<QByteArray> segments;
    QByteArray cur;
    bool inQuotes = false;
    for (qsizetype i = 0; i < line.size(); ++i) {
        const char ch = line[i];
        if (ch == '"') {
            inQuotes = !inQuotes;
            cur.append(ch);
        } else if (ch == ';' && !inQuotes) {
            segments.append(cur);
            cur.clear();
        } else {
            cur.append(ch);
        }
    }
    if (!cur.isEmpty()) {
        segments.append(cur);
    }
    return segments;
}

// Separate numeric m/z-intensity tokens from optional double-quoted peak annotation
void extractMspSegmentParts(const QByteArray& seg, QByteArray& unquotedOut, QString& annotationOut) {
    unquotedOut.clear();
    unquotedOut.reserve(seg.size());
    QByteArray quotedBytes;
    bool inQuotes = false;
    for (qsizetype i = 0; i < seg.size(); ++i) {
        const char ch = seg[i];
        if (ch == '"') {
            if (inQuotes && !quotedBytes.isEmpty()) {
                quotedBytes.append(' ');
            }
            inQuotes = !inQuotes;
            continue;
        }
        if (inQuotes) {
            quotedBytes.append(ch);
        } else {
            unquotedOut.append(ch);
        }
    }
    annotationOut = QString::fromUtf8(quotedBytes).trimmed();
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
    int expectedPeaks = -1;
    qint64 nextPeakId = 1;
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
        expectedPeaks = -1;
        state = State::InHeaders;
    };

    while (!device->atEnd()) {
        if (cancelFlag && cancelFlag->load(std::memory_order_relaxed)) {
            res.error = QStringLiteral("Import cancelled");
            return res;
        }
        const QByteArray rawLine = device->readLine();
        ++lineNum;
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
                        curPrec.collisionEnergyUnit = val.contains('%') ? QStringLiteral("%") : QStringLiteral("eV");
                    }
                }
                if (val.contains(QLatin1String("HCD"), Qt::CaseInsensitive)) curPrec.activationMethod = QStringLiteral("HCD");
                else if (val.contains(QLatin1String("CID"), Qt::CaseInsensitive)) curPrec.activationMethod = QStringLiteral("CID");
                curSpec.extraMetadata.insert(rawKey, val);
            } else if (key == QLatin1String("retention_time") || key == QLatin1String("retentiontime") || key == QLatin1String("rt")) {
                static const QRegularExpression kNumRe(QStringLiteral("([+-]?(?:\\d+\\.?\\d*|\\.\\d+)(?:[eE][+-]?\\d+)?)"));
                const QRegularExpressionMatch m = kNumRe.match(val);
                double rt = 0.0;
                if (m.hasMatch() && parseMspDouble(m.captured(1).toUtf8(), rt)) {
                    if (val.contains(QLatin1String("min"), Qt::CaseInsensitive)) rt *= 60.0;
                    curSpec.hasRetentionTime = true;
                    curSpec.retentionTimeSeconds = rt;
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

        // State::InPeaks — supports both single pair per line and `;`-delimited NIST multi-pair lines
        const QList<QByteArray> segments = splitMspSegmentsOutsideQuotes(trimmed);
        for (const QByteArray& seg : segments) {
            QByteArray norm;
            QString peakAnnotation;
            extractMspSegmentParts(seg, norm, peakAnnotation);
            norm.replace('\t', ' ');
            norm.replace(',', ' ');
            norm = norm.simplified();
            if (norm.isEmpty()) continue;

            const QList<QByteArray> cols = norm.split(' ');
            if (cols.size() < 2) {
                res.error = QStringLiteral("MSP line %1: malformed peak entry '%2'")
                                .arg(lineNum)
                                .arg(QString::fromUtf8(seg.trimmed().left(60)));
                return res;
            }
            double mz = 0.0;
            double intensity = 0.0;
            if (!parseMspDouble(cols[0], mz) || !parseMspDouble(cols[1], intensity) || mz < 0.0 || intensity < 0.0) {
                res.error = QStringLiteral("MSP line %1: invalid peak m/z or intensity '%2'")
                                .arg(lineNum)
                                .arg(QString::fromUtf8(seg.trimmed().left(60)));
                return res;
            }
            MSPeak pk;
            pk.id = nextPeakId++;
            pk.mz = mz;
            pk.intensity = intensity;
            pk.annotation = peakAnnotation;
            curSpec.peaks.push_back(pk);
        }
    }

    if (state != State::Idle) {
        if (!finalizeRecord()) return res;
    }

    if (exp.spectra.empty()) {
        res.error = QStringLiteral("MSP file contains no spectrum records");
        return res;
    }

    res.ok = true;
    res.experiment = std::move(exp);
    return res;
}

} // namespace ms
