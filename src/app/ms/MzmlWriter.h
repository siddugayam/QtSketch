#pragma once

#include "MSTypes.h"
#include <QByteArray>
#include <QString>
#include <atomic>

namespace ms {

class MzmlWriter {
public:
    static MSExportResult writeBytes(const MSExperiment& experiment,
                                     QByteArray& outBytes,
                                     const MSExportOptions& options = {},
                                     const std::atomic<bool>* cancelFlag = nullptr);
    static MSExportResult writeFile(const MSExperiment& experiment,
                                    const QString& filePath,
                                    const MSExportOptions& options = {},
                                    const std::atomic<bool>* cancelFlag = nullptr);
};

} // namespace ms
