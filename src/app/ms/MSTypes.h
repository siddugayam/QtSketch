#pragma once

#include <QMap>
#include <QRegularExpression>
#include <QString>
#include <QStringList>
#include <QVariantMap>
#include <cstdint>
#include <optional>
#include <vector>

namespace ms {

enum class MSPolarity {
    Unknown = 0,
    Positive,
    Negative
};

enum class MSSpectrumRepresentation {
    Unknown = 0,
    Centroid,
    Profile
};

enum class MSIonizationMethod {
    Unknown = 0,
    EI,
    ESI,
    MALDI,
    APCI
};

enum class MSMappingStatus {
    Unmapped = 0,
    Mapped,
    Stale
};

inline QString polarityToString(MSPolarity p) {
    switch (p) {
        case MSPolarity::Positive: return QStringLiteral("Positive");
        case MSPolarity::Negative: return QStringLiteral("Negative");
        default: return QStringLiteral("Unknown");
    }
}

inline QString representationToString(MSSpectrumRepresentation r) {
    switch (r) {
        case MSSpectrumRepresentation::Centroid: return QStringLiteral("Centroid");
        case MSSpectrumRepresentation::Profile: return QStringLiteral("Profile");
        default: return QStringLiteral("Unknown");
    }
}

// Collision-energy unit stated in free text: "%" for percent or NCE/normalized,
// "eV" for electronvolt, empty when the text does not say.
inline QString collisionEnergyUnitFromText(const QString& text) {
    auto hasWord = [&text](QLatin1String word) {
        qsizetype from = 0;
        for (;;) {
            const qsizetype pos = text.indexOf(word, from, Qt::CaseInsensitive);
            if (pos < 0) return false;
            const qsizetype end = pos + word.size();
            const bool leftOk = pos == 0 || !text.at(pos - 1).isLetter();
            const bool rightOk = end >= text.size() || !text.at(end).isLetter();
            if (leftOk && rightOk) return true;
            from = pos + 1;
        }
    };
    if (text.contains(QLatin1Char('%')) || hasWord(QLatin1String("NCE")) ||
        text.contains(QLatin1String("normalized"), Qt::CaseInsensitive) ||
        text.contains(QLatin1String("normalised"), Qt::CaseInsensitive)) {
        return QStringLiteral("%");
    }
    if (hasWord(QLatin1String("eV"))) return QStringLiteral("eV");
    return {};
}

// Unit immediately attached to the numeric collision-energy token at [matchStart, matchEnd).
// Avoids picking up a unit from a second annotation later in the same field, e.g. "20 eV (NCE 30)".
inline QString collisionEnergyUnitNearMatch(const QString& text, qsizetype matchStart, qsizetype matchEnd) {
    static const QRegularExpression kSuffixRe(
        QStringLiteral("^\\s*(%|eV\\b|NCE\\b|normalized\\b|normalised\\b)"),
        QRegularExpression::CaseInsensitiveOption);
    const QRegularExpressionMatch sm = kSuffixRe.match(text.mid(matchEnd));
    if (sm.hasMatch()) return collisionEnergyUnitFromText(sm.captured(1));

    static const QRegularExpression kPrefixRe(
        QStringLiteral("(?:\\b(NCE|normalized|normalised))\\s*$"),
        QRegularExpression::CaseInsensitiveOption);
    const QRegularExpressionMatch pm = kPrefixRe.match(text.left(matchStart));
    if (pm.hasMatch()) return collisionEnergyUnitFromText(pm.captured(1));

    static const QRegularExpression kAnyNumRe(QStringLiteral("\\d"));
    const bool hasOtherNumber = text.left(matchStart).contains(kAnyNumRe) || text.mid(matchEnd).contains(kAnyNumRe);
    return hasOtherNumber ? QString() : collisionEnergyUnitFromText(text);
}

struct MSPeak {
    qint64 id = 0;
    double mz = 0.0;
    double intensity = 0.0;
    QString annotation;
};

struct MSPrecursorInfo {
    QString spectrumRef;
    bool hasIsolationTargetMz = false;
    double isolationTargetMz = 0.0;
    bool hasIsolationOffsets = false;
    bool hasIsolationLowerOffset = false;
    bool hasIsolationUpperOffset = false;
    double isolationLowerOffset = 0.0;
    double isolationUpperOffset = 0.0;

    bool hasSelectedIonMz = false;
    double selectedIonMz = 0.0;
    bool hasChargeState = false;
    int chargeState = 0;
    bool hasPeakIntensity = false;
    double peakIntensity = 0.0;

    QString activationMethod;     // e.g. "CID", "HCD", "ETD", "ECD", "IRMPD", "PQD"
    QString activationCvAccession; // e.g. "MS:1000133"
    bool hasCollisionEnergy = false;
    double collisionEnergy = 0.0;
    QString collisionEnergyUnit;  // "eV", "%", or empty when the source does not state it

    double effectivePrecursorMz() const {
        if (hasSelectedIonMz) return selectedIonMz;
        if (hasIsolationTargetMz) return isolationTargetMz;
        return 0.0;
    }
};

struct MSSpectrum {
    QString id;
    int index = 0;
    int scanNumber = 0;
    QString title;
    int msLevel = 1;
    MSPolarity polarity = MSPolarity::Unknown;
    MSSpectrumRepresentation representation = MSSpectrumRepresentation::Unknown;

    bool hasRetentionTime = false;
    double retentionTimeSeconds = 0.0;

    bool hasTic = false;
    double tic = 0.0;
    bool hasBasePeakMz = false;
    double basePeakMz = 0.0;
    bool hasBasePeakIntensity = false;
    double basePeakIntensity = 0.0;

    std::vector<MSPrecursorInfo> precursors;
    std::vector<MSPeak> peaks;

    // Non-standard / format-specific attributes (e.g. MSP SMILES/Formula/CAS#,
    // MGF custom tags, DTA neutral MH+, or dropped supplementary binary array names)
    // tracked explicitly so export can report metadata loss rather than silently
    // discarding information.
    QMap<QString, QString> extraMetadata;

    void recomputeSummaryMetrics() {
        if (peaks.empty()) {
            if (!hasTic) tic = 0.0;
            return;
        }
        double sumInt = 0.0;
        double maxInt = -1.0;
        double bestMz = peaks.front().mz;
        for (const MSPeak& pk : peaks) {
            sumInt += pk.intensity;
            if (pk.intensity > maxInt) {
                maxInt = pk.intensity;
                bestMz = pk.mz;
            }
        }
        if (!hasTic && std::isfinite(sumInt)) {
            tic = sumInt;
            hasTic = true;
        }
        if (!hasBasePeakMz && maxInt >= 0.0 && std::isfinite(bestMz)) {
            basePeakMz = bestMz;
            hasBasePeakMz = true;
        }
        if (!hasBasePeakIntensity && maxInt >= 0.0 && std::isfinite(maxInt)) {
            basePeakIntensity = maxInt;
            hasBasePeakIntensity = true;
        }
    }
};

struct MSExperiment {
    QString id;
    QString sourcePath;
    QString sourceFormat; // "mzML", "MGF", "DTA", "MSP"
    QString instrumentModel;
    QStringList softwareProvenance;
    QStringList processingProvenance;
    QMap<QString, QString> extraMetadata;
    std::vector<MSSpectrum> spectra;
};

struct IonizationProfile {
    MSIonizationMethod method = MSIonizationMethod::ESI;
    MSPolarity polarity = MSPolarity::Positive;
    int charge = 1;
    QString adduct; // e.g. "[M+H]+", "[M+Na]+", "[M+NH4]+", "[M-H]-", "[M]+."
    QString activationMethod;
    std::optional<double> activationEnergy;
    QString activationEnergyUnit;
};

struct FragmentHypothesis {
    QString id;
    QString formula;
    int charge = 1;
    bool isRadical = false;
    double calculatedMz = 0.0;
    std::optional<double> predictedIntensity;
    QString fragmentSmiles;
    std::vector<int> retainedAtomOrdinals;
    std::vector<int> cleavedBondOrdinals;
    QString ruleId;
    QString backendProvenance;
};

struct PeakAnnotation {
    QString spectrumId;
    qint64 peakId = 0;
    FragmentHypothesis hypothesis;
    double signedMassErrorDa = 0.0;
    double signedMassErrorPpm = 0.0;
    double massFitScore = 0.0;
    double rulePlausibilityScore = 0.0;
    double spectrumCoverageScore = 0.0;
    std::optional<double> intensityAgreementScore;
    double rankingScore = 0.0;
    QString provenance;
    MSMappingStatus mappingStatus = MSMappingStatus::Unmapped;
};

struct MSIOResult {
    bool ok = false;
    MSExperiment experiment;
    QString error;
    QStringList warnings;
};

// Subtracting a baseline can leave small negative intensities. The readers set
// them to 0 and count them, and report the count once per file.
inline double clampNegativeIntensity(double intensity, int& clampedCount) {
    if (!(intensity < 0.0)) return intensity;
    ++clampedCount;
    return 0.0;
}

inline void appendNegativeIntensityWarning(QStringList& warnings, const QString& format, int clampedCount) {
    if (clampedCount <= 0) return;
    warnings.append(QStringLiteral("%1: %2 negative intensity value(s) were set to 0.").arg(format).arg(clampedCount));
}

struct MSExportOptions {
    bool zlibCompress = true;
    bool use64BitMz = true;
    bool use64BitIntensity = false;
    bool indexed = true;
};

struct MSExportResult {
    bool ok = false;
    QString error;
    QStringList metadataLossWarnings;
};

} // namespace ms
