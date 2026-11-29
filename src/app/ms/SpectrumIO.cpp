#include "SpectrumIO.h"

#include "DtaReader.h"
#include "MgfReader.h"
#include "MspReader.h"
#include "MzmlReader.h"
#include "MzmlWriter.h"

#include <QFile>
#include <QFileInfo>

namespace ms {

QString SpectrumIO::detectFormat(const QString& filePath, const QByteArray& headBytes) {
    const QString ext = QFileInfo(filePath).suffix().toLower();
    if (ext == QLatin1String("mzml")) return QStringLiteral("mzML");
    if (ext == QLatin1String("mgf")) return QStringLiteral("MGF");
    if (ext == QLatin1String("dta")) return QStringLiteral("DTA");
    if (ext == QLatin1String("msp")) return QStringLiteral("MSP");

    const QByteArray trimmed = headBytes.trimmed();
    if (trimmed.startsWith("<?xml") || trimmed.contains("<mzML") || trimmed.contains("<indexedmzML")) {
        return QStringLiteral("mzML");
    }
    if (trimmed.contains("BEGIN IONS")) {
        return QStringLiteral("MGF");
    }
    if (trimmed.startsWith("Name:") || trimmed.startsWith("NAME:") || trimmed.contains("Num Peaks:")) {
        return QStringLiteral("MSP");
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
