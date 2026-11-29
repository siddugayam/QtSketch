#pragma once

#include "MSTypes.h"
#include "MzmlBinaryCodec.h"
#include <QByteArray>
#include <QIODevice>
#include <QString>
#include <atomic>

namespace ms {

class MzmlReader {
public:
    static constexpr int kMaxPointsPerSpectrum = MzmlBinaryCodec::kMaxPointsPerSpectrum;

    static MSIOResult parseDevice(QIODevice* device,
                                  const QString& sourceLabel = {},
                                  const std::atomic<bool>* cancelFlag = nullptr);
    static MSIOResult readFile(const QString& filePath,
                               const std::atomic<bool>* cancelFlag = nullptr);
    static MSIOResult readBytes(const QByteArray& bytes,
                                const QString& sourceLabel = {},
                                const std::atomic<bool>* cancelFlag = nullptr);
};

} // namespace ms
