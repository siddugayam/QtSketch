#pragma once

#include "MSTypes.h"

#include <QHash>
#include <QString>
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
                               QString& errorOut);

bool applyMzmlSpectrumCvs(const std::vector<MzmlCvParam>& specCvs,
                          const std::vector<MzmlUserParam>& specUsers,
                          MSSpectrum& spec,
                          QString& errorOut);

} // namespace ms
