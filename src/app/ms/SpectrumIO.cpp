#include "SpectrumIO.h"

#include "DtaReader.h"
#include "MgfReader.h"
#include "MspReader.h"
#include "MzmlReader.h"
#include "MzmlWriter.h"

#include <QFile>
#include <QFileInfo>

namespace ms {

namespace {

bool looksLikeDtaContent(const QByteArray& trimmed) {
    const QList<QByteArray> lines = trimmed.split('\n');
    QList<QByteArray> nonEmpty;
    for (const QByteArray& raw : lines) {
        const QByteArray line = raw.trimmed();
        if (!line.isEmpty() && !line.startsWith('#')) {
            nonEmpty.push_back(line);
            if (nonEmpty.size() == 2) break;
        }
    }
    if (nonEmpty.size() < 2) return false;
    const QStringList hdr = QString::fromLatin1(nonEmpty[0]).split(QChar(' '), Qt::SkipEmptyParts);
    const QStringList pk = QString::fromLatin1(nonEmpty[1]).split(QChar(' '), Qt::SkipEmptyParts);
    if (hdr.size() != 2 || pk.size() < 2) return false;
    bool okMh = false, okZ = false, okMz = false, okInt = false;
    const double mh = hdr[0].toDouble(&okMh);
    const int z = hdr[1].toInt(&okZ);
    const double mz = pk[0].toDouble(&okMz);
    const double inten = pk[1].toDouble(&okInt);
    return okMh && mh > 0.0 && okZ && z > 0 && okMz && mz > 0.0 && okInt && inten >= 0.0;
}

} // namespace

QString SpectrumIO::detectFormat(const QString& filePath, const QByteArray& headBytes) {
    const QString ext = QFileInfo(filePath).suffix().toLower();
    if (ext == QLatin1String("mzml")) return QStringLiteral("mzML");
    if (ext == QLatin1String("mgf")) return QStringLiteral("MGF");
    if (ext == QLatin1String("dta")) return QStringLiteral("DTA");
    if (ext == QLatin1String("msp")) return QStringLiteral("MSP");

    QByteArray stripped = headBytes;
    if (stripped.startsWith("\xEF\xBB\xBF")) {
        stripped.remove(0, 3);
    }
    const QByteArray trimmed = stripped.trimmed();
    const QByteArray upper = trimmed.toUpper();
    if (upper.startsWith("<?XML") || upper.contains("<MZML") || upper.contains("<INDEXEDMZML")) {
        return QStringLiteral("mzML");
    }
    if (upper.contains("BEGIN IONS")) {
        return QStringLiteral("MGF");
    }
    if (upper.startsWith("NAME:") || upper.contains("NUM PEAKS:") || upper.contains("NUM_PEAKS:")) {
        return QStringLiteral("MSP");
    }
    if (looksLikeDtaContent(trimmed)) {
        return QStringLiteral("DTA");
    }
    return {};
}

MSIOResult SpectrumIO::readFile(const QString& filePath, const std::atomic<bool>* cancelFlag) {
    QFile file(filePath);
    if (!file.open(QIODevice::ReadOnly)) {
        MSIOResult res;
        res.error = QStringLiteral("Cannot open file '%1': %2").arg(filePath, file.errorString());
        return res;
    }

    const QByteArray head = file.peek(2048);
    const QString fmt = detectFormat(filePath, head);
    if (fmt == QLatin1String("mzML")) return MzmlReader::parseDevice(&file, filePath, cancelFlag);
    if (fmt == QLatin1String("MGF"))  return MgfReader::parseDevice(&file, filePath, cancelFlag);
    if (fmt == QLatin1String("DTA"))  return DtaReader::parseDevice(&file, filePath, cancelFlag);
    if (fmt == QLatin1String("MSP"))  return MspReader::parseDevice(&file, filePath, cancelFlag);

    MSIOResult res;
    res.error = QStringLiteral("Unsupported or unrecognized mass spectrometry file format for '%1' (supported in P0: mzML, MGF, DTA, MSP)")
                    .arg(QFileInfo(filePath).fileName());
    return res;
}

MSIOResult SpectrumIO::readUrl(const QUrl& url, const std::atomic<bool>* cancelFlag) {
    const QString localPath = url.isLocalFile() ? url.toLocalFile() : url.toString();
    if (localPath.isEmpty()) {
        MSIOResult res;
        res.error = QStringLiteral("Invalid spectrum file URL");
        return res;
    }
    return readFile(localPath, cancelFlag);
}

MSIOResult SpectrumIO::readBytes(const QByteArray& bytes,
                                 const QString& formatHint,
                                 const QString& sourceLabel,
                                 const std::atomic<bool>* cancelFlag) {
    QString fmt = formatHint.trimmed();
    if (fmt.compare(QLatin1String("mzml"), Qt::CaseInsensitive) == 0) fmt = QStringLiteral("mzML");
    else if (fmt.compare(QLatin1String("mgf"), Qt::CaseInsensitive) == 0) fmt = QStringLiteral("MGF");
    else if (fmt.compare(QLatin1String("dta"), Qt::CaseInsensitive) == 0) fmt = QStringLiteral("DTA");
    else if (fmt.compare(QLatin1String("msp"), Qt::CaseInsensitive) == 0) fmt = QStringLiteral("MSP");
    else fmt = detectFormat(sourceLabel, bytes.left(2048));

    if (fmt == QLatin1String("mzML")) return MzmlReader::readBytes(bytes, sourceLabel, cancelFlag);
    if (fmt == QLatin1String("MGF"))  return MgfReader::readBytes(bytes, sourceLabel, cancelFlag);
    if (fmt == QLatin1String("DTA"))  return DtaReader::readBytes(bytes, sourceLabel, cancelFlag);
    if (fmt == QLatin1String("MSP"))  return MspReader::readBytes(bytes, sourceLabel, cancelFlag);

    MSIOResult res;
    res.error = QStringLiteral("Unsupported spectrum format '%1'").arg(formatHint);
    return res;
}

MSExportResult SpectrumIO::writeMzmlFile(const MSExperiment& experiment,
                                         const QString& filePath,
                                         const MSExportOptions& options,
                                         const std::atomic<bool>* cancelFlag) {
    return MzmlWriter::writeFile(experiment, filePath, options, cancelFlag);
}

MSExportResult SpectrumIO::writeMzmlUrl(const MSExperiment& experiment,
                                        const QUrl& url,
                                        const MSExportOptions& options,
                                        const std::atomic<bool>* cancelFlag) {
    const QString localPath = url.isLocalFile() ? url.toLocalFile() : url.toString();
    if (localPath.isEmpty()) {
        MSExportResult res;
        res.error = QStringLiteral("Invalid export file URL");
        return res;
    }
    return MzmlWriter::writeFile(experiment, localPath, options, cancelFlag);
}

MSExportResult SpectrumIO::writeMzmlBytes(const MSExperiment& experiment,
                                          QByteArray& outBytes,
                                          const MSExportOptions& options,
                                          const std::atomic<bool>* cancelFlag) {
    return MzmlWriter::writeBytes(experiment, outBytes, options, cancelFlag);
}

} // namespace ms
