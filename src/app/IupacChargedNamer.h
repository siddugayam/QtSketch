#pragma once

#include "GraphTypes.h"
#include "IupacNamer.h"
#include <QString>
#include <map>
#include <set>
#include <vector>

// Charged-species, oxy-acid anion, alkoxide, nitrogen-anion, and azinium
// naming helpers extracted verbatim from IupacNamer.cpp (Phase 13 WS1).

struct LocantDepthOccurrence {
    QString locant;
    int depth;
    int startPos;
    int endPos;
};

std::vector<LocantDepthOccurrence> extractFluoroTokensWithDepth(const QString &nm);

bool findDeprotonatedHydroxyLocant(int neutMol,
                                   int oIdxInMol,
                                   const QString &neutName,
                                   QString &outLocant,
                                   int &outDepth,
                                   QString *outProbeName = nullptr);

QString replaceHydroxyLocantWithOxido(const QString &neutName,
                                      const QString &locant,
                                      int targetDepth);

void compactIndigoMol(int &m);

std::vector<int> collectPostRemovalONegAndNeutralize(int &cl);

QString applyOxyAcidAnionList(int neutMol,
                                const QString &neutName,
                                const std::vector<int> &oxyAcidOIndices);

QString replaceDeprotonatedAcidHydroxyOxo(const QString &name);

QString neutralAcidOrAlcoholToAnionName(QString mainNm, int anionCount = 1);

bool isOxyAcidAnionOxygen(int oNegHandle);

bool buildLocalGraphForChargeHandler(int mol,
                                     Graph &outG,
                                     std::map<int, int> &outIndigoToGraph,
                                     std::vector<std::set<int>> &outRings);

bool collectBranchForQuatRemoval(const Graph &g,
                                 int startG,
                                 int blockG,
                                 const std::vector<std::set<int>> &rings,
                                 const std::set<int> &forbiddenIndigoIdx,
                                 std::vector<int> &outIndigoIndices,
                                 int &outRingAtoms,
                                 bool &outHitsForbidden);

QString duplicateMethylLocantsInTopLevelSpan(const QString &baseName,
                                               int spanStart,
                                               int spanEnd,
                                               const std::vector<QString> &addLocs);

QString upgradeNeutralRingToQuatToken(const QString &baseName,
                                      const QString &remName,
                                      int ringBondCount,
                                      bool nIsAttach,
                                      const QString &expectedStem = QString());

bool isExemptNitroOrNitrateNitrogen(int atomHandle);
bool isExemptAzideNitrogenPos(int atomHandle);
bool isExemptDipolarChargeAtom(int atomHandle);

QString rewriteQuaternaryLength2Result(const QString &baseName2, const QString &alkylPrefix2);
QString rewriteQuaternaryLength1Result(const QString &baseName1, const QString &alkylPrefix1);

bool tryNameRingNitrogenAnion(int mol, int nIdxOrig, IupacResult &outRes);
bool tryNameAcyclicNitrogenAnion(int mol, int nIdxOrig, IupacResult &outRes);
bool tryNameAlkoxideOrBisPhenolateAnion(int mol, IupacResult &outRes);
bool tryNameHeteroAromaticAzinium(int mol, IupacResult &outRes);
bool tryNameProtonatedAmineZwitterion(int mol, IupacResult &outRes);
bool tryNameGeneralOrganicSalt(int mol, IupacResult &outRes);
