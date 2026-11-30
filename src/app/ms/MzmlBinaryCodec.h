#pragma once

#include <QByteArray>
#include <QString>
#include <vector>

namespace ms {

enum class MzmlFloatPrecision {
    Unknown = 0,
    Float32,
    Float64,
    Int32,
    Int64,
    UnsupportedInteger
};

enum class MzmlCompressionMode {
    Unknown = 0,
    None,
    Zlib,
    Unsupported
};

class MzmlBinaryCodec {
public:
    static constexpr int kMaxPointsPerSpectrum = 5000000;

    static bool decodeRawBinaryPayload(const QString& base64Text,
                                       int expectedCount,
                                       int elemSize,
                                       MzmlCompressionMode compression,
                                       QByteArray& outRawBytes,
                                       QString& errorOut);

    static bool decodeBase64Floats(const QString& base64Text,
                                   int expectedCount,
                                   MzmlFloatPrecision precision,
                                   MzmlCompressionMode compression,
                                   std::vector<double>& outValues,
                                   QString& errorOut);

    static QByteArray encodeBase64Floats(const std::vector<double>& values,
                                         bool use64Bit,
                                         bool zlibCompress);
};

} // namespace ms
