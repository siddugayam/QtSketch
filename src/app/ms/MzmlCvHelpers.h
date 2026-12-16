#pragma once

#include "MSTypes.h"

#include <QHash>
#include <QList>
#include <QMap>
#include <QString>
#include <QStringList>
#include <QStringView>
#include <QXmlStreamReader>
#include <vector>

namespace ms {

struct MzmlCvParam {
    QString accession;
    QString name;
    QString value;
    QString unitAccession;
    QString unitName;
};

// cvParams the reader has no mapping for, counted per accession for one import warning.
struct MzmlIgnoredCvs {
    QMap<QString, int> counts;
    QMap<QString, QString> names;
    void add(const MzmlCvParam& cv) {
        const QString key = cv.accession.isEmpty() ? cv.name : cv.accession;
        ++counts[key];
        if (!names.contains(key)) names.insert(key, cv.name);
    }
};

// Binary arrays that were left out. The same array is often missing from every scan, so each
// reason gives one warning for the whole file.
struct MzmlSkippedArrays {
    struct Reason { QString text; QString firstSpectrum; int count; };
    QList<Reason> reasons;

    void add(const QString& text, const QString& spectrumId);
    void appendWarnings(QStringList& warnings) const;
};

struct MzmlUserParam {
    QString name;
    QString value;
};

struct MzmlParamBlock {
    std::vector<MzmlCvParam> cvParams;
    std::vector<MzmlUserParam> userParams;
};

bool parseMzmlStrictDouble(QStringView sv, double& out);
bool parseMzmlStrictInt(QStringView sv, int& out);
int extractMzmlScanNumberFromId(const QString& id, int fallbackOneBased);

MzmlCvParam readMzmlCvParamAttributes(const QXmlStreamAttributes& attrs);
MzmlUserParam readMzmlUserParamAttributes(const QXmlStreamAttributes& attrs);

bool appendMzmlReferencedGroup(const QString& refId,
                               const QHash<QString, MzmlParamBlock>& groups,
                               std::vector<MzmlCvParam>& dstCv,
                               std::vector<MzmlUserParam>& dstUser,
                               QString& errorOut);

bool readMzmlElementParams(QXmlStreamReader& xml,
                           QLatin1String stopElement,
                           const QHash<QString, MzmlParamBlock>& groups,
                           std::vector<MzmlCvParam>& outCv,
                           std::vector<MzmlUserParam>& outUser,
                           QString& errorOut);

bool parseMzmlPrecursorElement(QXmlStreamReader& xml,
                               const QString& specId,
                               const QHash<QString, MzmlParamBlock>& refGroups,
                               MSPrecursorInfo& prec,
                               QString& errorOut,
                               MzmlIgnoredCvs* ignored = nullptr);

bool applyMzmlSpectrumCvs(const std::vector<MzmlCvParam>& specCvs,
                          const std::vector<MzmlUserParam>& specUsers,
                          MSSpectrum& spec,
                          QString& errorOut,
                          MzmlIgnoredCvs* ignored = nullptr);

} // namespace ms
