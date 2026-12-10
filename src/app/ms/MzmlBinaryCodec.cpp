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

bool inflateZlibExact(const QByteArray& compressed,
                      qsizetype expectedBytes,
                      QByteArray& outRawBytes,
                      QString& errorOut) {
    const qsizetype maxCompressed = std::max<qsizetype>(65536, expectedBytes * 2 + 1024);
    if (compressed.size() > maxCompressed) {
        errorOut = QStringLiteral("Compressed zlib stream exceeds safety bound (%1 bytes)").arg(compressed.size());
        return false;
    }
    if (expectedBytes == 0 && compressed.isEmpty()) {
        return true;
    }

    outRawBytes.resize(expectedBytes + 1);
    z_stream strm{};
    strm.next_in = reinterpret_cast<Bytef*>(const_cast<char*>(compressed.constData()));
    strm.avail_in = static_cast<uInt>(compressed.size());
    strm.next_out = reinterpret_cast<Bytef*>(outRawBytes.data());
    strm.avail_out = static_cast<uInt>(outRawBytes.size());

    if (inflateInit(&strm) != Z_OK) {
        errorOut = QStringLiteral("Failed to initialize zlib decoder");
        return false;
    }
    const int rc = inflate(&strm, Z_FINISH);
    const uInt remIn = strm.avail_in;
    const qsizetype produced = static_cast<qsizetype>(outRawBytes.size()) - static_cast<qsizetype>(strm.avail_out);
    inflateEnd(&strm);

    if (rc == Z_BUF_ERROR || (rc == Z_STREAM_END && produced != expectedBytes)) {
        errorOut = QStringLiteral("Decompressed zlib byte length mismatch (expected %1 bytes)").arg(expectedBytes);
        return false;
    }
    if (rc != Z_STREAM_END || remIn != 0) {
        errorOut = QStringLiteral("Corrupt, truncated, or trailing-garbage zlib stream in binaryDataArray");
        return false;
    }
    outRawBytes.truncate(expectedBytes);
    return true;
}

} // namespace

bool MzmlBinaryCodec::decodeRawBinaryPayload(const QString& base64Text,
                                             int expectedCount,
                                             int elemSize,
                                             MzmlCompressionMode compression,
                                             QByteArray& outRawBytes,
                                             QString& errorOut) {
    outRawBytes.clear();
    if (expectedCount < 0 || expectedCount > kMaxPointsPerSpectrum) {
        errorOut = QStringLiteral("Invalid spectrum defaultArrayLength: %1").arg(expectedCount);
        return false;
    }
    if (elemSize <= 0) {
        errorOut = QStringLiteral("Missing or unsupported precision CV in binaryDataArray");
        return false;
    }
    if (compression != MzmlCompressionMode::None && compression != MzmlCompressionMode::Zlib) {
        errorOut = QStringLiteral("Missing or unsupported binary compression CV in binaryDataArray");
        return false;
    }

    const qint64 expectedByteCount64 = static_cast<qint64>(expectedCount) * elemSize;
    if (expectedByteCount64 > 0x7FFFFFFFLL) {
        errorOut = QStringLiteral("Spectrum binary payload exceeds maximum supported byte size");
        return false;
    }
    const qsizetype expectedBytes = static_cast<qsizetype>(expectedByteCount64);

    const QByteArray cleanB64 = stripAsciiWhitespace(base64Text);
    if (expectedCount == 0 && cleanB64.isEmpty()) {
        return true;
    }
    const qsizetype maxDecodedBytes = (compression == MzmlCompressionMode::None)
        ? (expectedBytes + 16)
        : std::max<qsizetype>(65536, expectedBytes * 2 + 1024);
    const qint64 maxBase64Chars = ((static_cast<qint64>(maxDecodedBytes) + 2) / 3) * 4 + 16;
    if (cleanB64.size() > maxBase64Chars) {
        errorOut = QStringLiteral("Base64 payload exceeds safety bound (%1 chars)").arg(cleanB64.size());
        return false;
    }

    const auto decodedRes = QByteArray::fromBase64Encoding(
        cleanB64, QByteArray::Base64Encoding | QByteArray::AbortOnBase64DecodingErrors);
    if (decodedRes.decodingStatus != QByteArray::Base64DecodingStatus::Ok) {
        errorOut = QStringLiteral("Malformed Base64 payload in binaryDataArray");
        return false;
    }
    const QByteArray& rawOrCompressed = decodedRes.decoded;

    if (compression == MzmlCompressionMode::None) {
        if (rawOrCompressed.size() != expectedBytes) {
            errorOut = QStringLiteral("Uncompressed binaryDataArray byte length mismatch (expected %1 bytes, got %2)")
                           .arg(expectedBytes)
                           .arg(rawOrCompressed.size());
            return false;
        }
        outRawBytes = rawOrCompressed;
        return true;
    }

    return inflateZlibExact(rawOrCompressed, expectedBytes, outRawBytes, errorOut);
}

bool MzmlBinaryCodec::decodeBase64Floats(const QString& base64Text,
                                         int expectedCount,
                                         MzmlFloatPrecision precision,
                                         MzmlCompressionMode compression,
                                         std::vector<double>& outValues,
                                         QString& errorOut) {
    outValues.clear();
    const int elemSize = (precision == MzmlFloatPrecision::Float64) ? 8
                       : (precision == MzmlFloatPrecision::Float32) ? 4
                                                                    : 0;
    if (elemSize == 0) {
        errorOut = QStringLiteral("Missing or unsupported floating-point precision CV in binaryDataArray");
        return false;
    }

    QByteArray rawBytes;
    if (!decodeRawBinaryPayload(base64Text, expectedCount, elemSize, compression, rawBytes, errorOut)) {
        return false;
    }
    if (expectedCount == 0) {
        return true;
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
    if (values.size() > static_cast<size_t>(kMaxPointsPerSpectrum)) {
        return {};
    }
    if (values.empty() && !zlibCompress) {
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
        const uLong srcLen = static_cast<uLong>(raw.size());
        uLongf bound = compressBound(srcLen);
        QByteArray compressed(static_cast<qsizetype>(bound), '\0');
        const Bytef emptyDummy = 0;
        const Bytef* srcPtr = raw.isEmpty() ? &emptyDummy : reinterpret_cast<const Bytef*>(raw.constData());
        if (compress2(reinterpret_cast<Bytef*>(compressed.data()), &bound, srcPtr, srcLen, 6) != Z_OK) {
            return {};
        }
        compressed.truncate(static_cast<qsizetype>(bound));
        payload = std::move(compressed);
    }
    return payload.toBase64();
}

} // namespace ms
