#pragma once

#include "MSTypes.h"
#include <QByteArray>
#include <QString>
#include <QUrl>
#include <atomic>

namespace ms {

class SpectrumIO {
public:
    static QString detectFormat(const QString& filePath, const QByteArray& headBytes = {});

    static MSIOResult readFile(const QString& filePath,
                               const std::atomic<bool>* cancelFlag = nullptr);
    static MSIOResult readUrl(const QUrl& url,
                              const std::atomic<bool>* cancelFlag = nullptr);
    static MSIOResult readBytes(const QByteArray& bytes,
                                const QString& formatHint,
                                const QString& sourceLabel = {},
                                const std::atomic<bool>* cancelFlag = nullptr);

    static MSExportResult writeMzmlFile(const MSExperiment& experiment,
                                        const QString& filePath,
                                        const MSExportOptions& options = {},
                                        const std::atomic<bool>* cancelFlag = nullptr);
    static MSExportResult writeMzmlUrl(const MSExperiment& experiment,
                                       const QUrl& url,
                                       const MSExportOptions& options = {},
                                       const std::atomic<bool>* cancelFlag = nullptr);
    static MSExportResult writeMzmlBytes(const MSExperiment& experiment,
                                         QByteArray& outBytes,
                                         const MSExportOptions& options = {},
                                         const std::atomic<bool>* cancelFlag = nullptr);
};

} // namespace ms
