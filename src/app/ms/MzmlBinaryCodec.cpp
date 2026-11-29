#include "MzmlBinaryCodec.h"

#include <QtEndian>
#include <zlib.h>
#include <algorithm>
#include <bit>
#include <cmath>
#include <limits>

namespace ms {
namespace {

QByteArray stripAsciiWhitespace(const QString& text) {
    QByteArray out;
    out.reserve(text.size());
    for (QChar ch : text) {
        const ushort u = ch.unicode();
        if (u == ' ' || u == '\n' || u == '\r' || u == '\t') continue;
        if (u > 0x7F) {
            out.append(char(0xFF));
        } else {
            out.append(static_cast<char>(u));
        }
    }
    return out;
}

} // namespace

bool MzmlBinaryCodec::decodeBase64Floats(const QString& base64Text,
                                         int expectedCount,
                                         MzmlFloatPrecision precision,
                                         MzmlCompressionMode compression,
                                         std::vector<double>& outValues,
                                         QString& errorOut) {
    outValues.clear();
    if (expectedCount < 0 || expectedCount > kMaxPointsPerSpectrum) {
        errorOut = QStringLiteral("Invalid spectrum defaultArrayLength: %1").arg(expectedCount);
        return false;
    }

    const int elemSize = (precision == MzmlFloatPrecision::Float64) ? 8
                       : (precision == MzmlFloatPrecision::Float32) ? 4
                                                                    : 0;
    if (elemSize == 0) {
        errorOut = QStringLiteral("Missing or unsupported floating-point precision CV in binaryDataArray");
        return false;
    }
    if (compression != MzmlCompressionMode::None && compression != MzmlCompressionMode::Zlib) {
        errorOut = QStringLiteral("Missing or unsupported binary compression CV in binaryDataArray");
        return false;
    }

    const QByteArray cleanB64 = stripAsciiWhitespace(base64Text);
    if (expectedCount == 0 && cleanB64.isEmpty()) {
        return true;
    }

    const auto decodedRes = QByteArray::fromBase64Encoding(
        cleanB64, QByteArray::Base64Encoding | QByteArray::AbortOnBase64DecodingErrors);
    if (decodedRes.decodingStatus != QByteArray::Base64DecodingStatus::Ok) {
        errorOut = QStringLiteral("Malformed Base64 payload in binaryDataArray");
        return false;
    }
    const QByteArray& rawOrCompressed = decodedRes.decoded;

    const qint64 expectedByteCount64 = static_cast<qint64>(expectedCount) * elemSize;
    if (expectedByteCount64 > 0x7FFFFFFFLL) {
        errorOut = QStringLiteral("Spectrum binary payload exceeds maximum supported byte size");
        return false;
    }
    const qsizetype expectedBytes = static_cast<qsizetype>(expectedByteCount64);

    QByteArray rawBytes;
    if (compression == MzmlCompressionMode::None) {
        if (rawOrCompressed.size() != expectedBytes) {
            errorOut = QStringLiteral("Uncompressed binaryDataArray byte length mismatch (expected %1 bytes, got %2)")
                           .arg(expectedBytes)
                           .arg(rawOrCompressed.size());
            return false;
        }
        rawBytes = rawOrCompressed;
    } else {
        // mzML MS:1000574 stores an RFC 1950 zlib stream with no length prefix.
        const qsizetype maxCompressed = std::max<qsizetype>(65536, expectedBytes * 2 + 1024);
        if (rawOrCompressed.size() > maxCompressed) {
            errorOut = QStringLiteral("Compressed zlib stream exceeds safety bound (%1 bytes)").arg(rawOrCompressed.size());
            return false;
        }
        if (expectedBytes == 0 && rawOrCompressed.isEmpty()) {
            return true;
        }
        // Allow one extra byte to detect oversized output, even for a declared length of zero.
        rawBytes.resize(expectedBytes + 1);
        uLongf outputSize = static_cast<uLongf>(rawBytes.size());
        const int status = uncompress(reinterpret_cast<Bytef*>(rawBytes.data()), &outputSize,
                                      reinterpret_cast<const Bytef*>(rawOrCompressed.constData()),
                                      static_cast<uLong>(rawOrCompressed.size()));
        if (status == Z_BUF_ERROR || (status == Z_OK && outputSize != static_cast<uLongf>(expectedBytes))) {
            errorOut = QStringLiteral("Decompressed zlib byte length mismatch (expected %1 bytes)").arg(expectedBytes);
            return false;
        }
        if (status != Z_OK) {
            errorOut = QStringLiteral("Corrupt or truncated zlib stream in binaryDataArray");
            return false;
        }
        rawBytes.truncate(expectedBytes);
    }

    outValues.resize(static_cast<size_t>(expectedCount));
    const uchar* ptr = reinterpret_cast<const uchar*>(rawBytes.constData());
    if (precision == MzmlFloatPrecision::Float64) {
        for (int i = 0; i < expectedCount; ++i) {
            const quint64 bits = qFromLittleEndian<quint64>(ptr + static_cast<size_t>(i) * 8);
            const double val = std::bit_cast<double>(bits);
            if (!std::isfinite(val)) {
                errorOut = QStringLiteral("Non-finite 64-bit float encountered at index %1").arg(i);
                return false;
            }
            outValues[static_cast<size_t>(i)] = val;
        }
    } else {
        for (int i = 0; i < expectedCount; ++i) {
            const quint32 bits = qFromLittleEndian<quint32>(ptr + static_cast<size_t>(i) * 4);
            const float fval = std::bit_cast<float>(bits);
            const double val = static_cast<double>(fval);
            if (!std::isfinite(val)) {
                errorOut = QStringLiteral("Non-finite 32-bit float encountered at index %1").arg(i);
                return false;
            }
            outValues[static_cast<size_t>(i)] = val;
        }
    }
    return true;
}

QByteArray MzmlBinaryCodec::encodeBase64Floats(const std::vector<double>& values,
                                               bool use64Bit,
                                               bool zlibCompress) {
    if (values.empty()) {
        return {};
    }
    const qsizetype elemSize = use64Bit ? 8 : 4;
    QByteArray raw(static_cast<qsizetype>(values.size()) * elemSize, '\0');
    uchar* dst = reinterpret_cast<uchar*>(raw.data());

    if (use64Bit) {
        for (size_t i = 0; i < values.size(); ++i) {
            const quint64 bits = std::bit_cast<quint64>(values[i]);
            qToLittleEndian<quint64>(bits, dst + static_cast<size_t>(i) * 8);
        }
    } else {
        constexpr double kMaxF32 = static_cast<double>(std::numeric_limits<float>::max());
        constexpr double kMinF32 = static_cast<double>(std::numeric_limits<float>::lowest());
        for (size_t i = 0; i < values.size(); ++i) {
            const double v = std::isfinite(values[i]) ? std::clamp(values[i], kMinF32, kMaxF32) : values[i];
            const float fv = static_cast<float>(v);
            const quint32 bits = std::bit_cast<quint32>(fv);
            qToLittleEndian<quint32>(bits, dst + static_cast<size_t>(i) * 4);
        }
    }

    QByteArray payload = raw;
    if (zlibCompress) {
        // Qt's qCompress prepends a 4-byte big-endian uncompressed length header;
        // mzML MS:1000574 requires a pure RFC 1950 zlib stream without that prefix.
        const QByteArray qtCompressed = qCompress(raw, 6);
        payload = (qtCompressed.size() > 4) ? qtCompressed.mid(4) : QByteArray();
    }
    return payload.toBase64();
}

} // namespace ms
