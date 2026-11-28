#pragma once

#include "MSTypes.h"
#include <QByteArray>
#include <QString>

namespace ms {

class MzmlWriter {
public:
    static MSExportResult writeBytes(const MSExperiment& experiment,
                                     QByteArray& outBytes,
                                     const MSExportOptions& options = {});
    static MSExportResult writeFile(const MSExperiment& experiment,
                                    const QString& filePath,
                                    const MSExportOptions& options = {});
};

} // namespace ms
