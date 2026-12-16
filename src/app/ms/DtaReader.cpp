#include "DtaReader.h"

#include <QBuffer>
#include <QFile>
#include <QFileInfo>
#include <cmath>

namespace ms {
namespace {

bool parseDtaDouble(const QByteArray& tok, double& out) {
    if (tok.isEmpty()) return false;
    bool ok = false;
    const double v = tok.toDouble(&ok);
    if (!ok || !std::isfinite(v)) return false;
    out = v;
    return true;
}

bool parseStrictPositiveInt(const QByteArray& tok, int& out) {
    if (tok.isEmpty()) return false;
    bool ok = false;
    const int v = tok.toInt(&ok);
    if (!ok || v <= 0) return false;
    out = v;
    return true;
}

} // namespace

MSIOResult DtaReader::readFile(const QString& filePath, const std::atomic<bool>* cancelFlag) {
    QFile file(filePath);
    if (!file.open(QIODevice::ReadOnly)) {
        MSIOResult res;
        res.error = QStringLiteral("Cannot open DTA file '%1': %2").arg(filePath, file.errorString());
        return res;
    }
    return parseDevice(&file, filePath, cancelFlag);
}

MSIOResult DtaReader::readBytes(const QByteArray& bytes,
                                const QString& sourceLabel,
                                const std::atomic<bool>* cancelFlag) {
    QBuffer buf;
    buf.setData(bytes);
    buf.open(QIODevice::ReadOnly);
    return parseDevice(&buf, sourceLabel, cancelFlag);
}

MSIOResult DtaReader::parseDevice(QIODevice* device,
                                  const QString& sourceLabel,
                                  const std::atomic<bool>* cancelFlag) {
    MSIOResult res;
    if (!device || !device->isReadable()) {
        res.error = QStringLiteral("DTA input stream is not readable");
        return res;
    }

    MSExperiment exp;
    exp.sourcePath = sourceLabel;
    exp.sourceFormat = QStringLiteral("DTA");
    exp.id = sourceLabel.isEmpty() ? QStringLiteral("dta_import") : QFileInfo(sourceLabel).completeBaseName();

    bool inRecord = false;
    MSSpectrum curSpec;
    qint64 nextPeakId = 1;
    int negativeIntensityCount = 0;
    qint64 lineNum = 0;

    auto finalizeCurrent = [&]() {
        if (!inRecord) return;
        curSpec.recomputeSummaryMetrics();
        exp.spectra.push_back(std::move(curSpec));
        inRecord = false;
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
            if (inRecord) {
                finalizeCurrent();
            }
            continue;
        }
        if (trimmed.startsWith('#')) continue;

        const QByteArray norm = QByteArray(trimmed).replace('\t', ' ').simplified();
        const QList<QByteArray> cols = norm.split(' ');
        if (cols.size() != 2) {
            res.error = QStringLiteral("DTA line %1: expected 2 whitespace-separated values, got %2")
                            .arg(lineNum)
                            .arg(cols.size());
            return res;
        }

        if (!inRecord) {
            double mhPlus = 0.0;
            int charge = 0;
            if (!parseDtaDouble(cols[0], mhPlus) || mhPlus <= 0.0 || !parseStrictPositiveInt(cols[1], charge)) {
                res.error = QStringLiteral("DTA line %1: invalid '<MH+> <charge>' header '%2'")
                                .arg(lineNum)
                                .arg(QString::fromUtf8(trimmed.left(80)));
                return res;
            }
            curSpec = MSSpectrum{};
            curSpec.index = static_cast<int>(exp.spectra.size());
            curSpec.scanNumber = curSpec.index + 1;
            curSpec.id = QStringLiteral("scan=%1").arg(curSpec.scanNumber);
            curSpec.msLevel = 2;
            curSpec.polarity = MSPolarity::Positive;
            curSpec.representation = MSSpectrumRepresentation::Centroid;
            curSpec.extraMetadata.insert(QStringLiteral("DTA_MHPlus"), QString::number(mhPlus, 'g', 12));

            MSPrecursorInfo prec;
            prec.hasChargeState = true;
            prec.chargeState = charge;
            const double precMz = (mhPlus + static_cast<double>(charge - 1) * kProtonMassDa) / static_cast<double>(charge);
            prec.hasSelectedIonMz = true;
            prec.selectedIonMz = precMz;
            prec.hasIsolationTargetMz = true;
            prec.isolationTargetMz = precMz;
            curSpec.precursors.push_back(prec);

            inRecord = true;
        } else {
            double mz = 0.0;
            double intensity = 0.0;
            if (!parseDtaDouble(cols[0], mz) || !parseDtaDouble(cols[1], intensity) || mz < 0.0) {
                res.error = QStringLiteral("DTA line %1: invalid peak pair '%2'")
                                .arg(lineNum)
                                .arg(QString::fromUtf8(trimmed.left(80)));
                return res;
            }
            if (static_cast<int>(curSpec.peaks.size()) >= 5000000) {
                res.error = QStringLiteral("DTA line %1: spectrum exceeds maximum supported peak count (5000000)").arg(lineNum);
                return res;
            }
            MSPeak pk;
            pk.id = nextPeakId++;
            pk.mz = mz;
            pk.intensity = clampNegativeIntensity(intensity, negativeIntensityCount);
            curSpec.peaks.push_back(pk);
        }
    }

    finalizeCurrent();

    if (exp.spectra.empty()) {
        res.error = QStringLiteral("DTA file contains no spectrum records");
        return res;
    }

    appendNegativeIntensityWarning(res.warnings, QStringLiteral("DTA"), negativeIntensityCount);
    res.ok = true;
    res.experiment = std::move(exp);
    return res;
}

} // namespace ms
