#pragma once

#include "IupacSpecialtyFunctionalNamer.h"
#include <QString>
#include <QStringList>
#include <set>
#include <vector>

namespace specialty_internal {

bool isValidIdx(const Graph &g, int idx);
bool isHalogenZ(int z);
QString normalizeSubstituentEnclosure(const QString &tok);
QString encloseForNesting(const QString &rawTok);
QString wrapIfComplex(const QString &rawTok);
QString formatMultipliedSub(int count, const QString &rawTok);
QString cleanAlphaKey(const QString &tok);
bool alphaSubLess(const QString &a, const QString &b);
QString unwrapEsterLeadWord(const QString &rawTok);
QString mergeImidicNSubBeforeTail(const QString &baseStem,
                                  const QString &nSubName,
                                  const QString &tailRegex);
QString specMergeLeadAndNSubsBeforeTail(const QString &leadSpan,
                                        const QStringList &addedSubTokens,
                                        const QString &parentTail);
bool nodeInRings(int idx, const std::vector<std::set<int>> &rings);
bool collectCHalogenBranch(const Graph &g,
                           int startC,
                           int attachParent,
                           const std::set<int> &forbiddenTargets,
                           std::set<int> &outVisited);
bool specAtomHasStereocenter(int mol, int indigoIdx);
bool specEmitBalancedName(const QString &name, IupacResult &outResult);
QString specNameLeadWord(const SpecialtyNamerContext &ctx,
                         int node,
                         int parent,
                         const std::set<int> &extraForbid);
bool specMatchDivalentArm(const Graph &g,
                          int nb,
                          int anchor,
                          int zTarget,
                          const std::vector<std::set<int>> &rings,
                          int &outCarbon);
bool specIsTermChalc(const GraphNode &nn, int ord, int zTarget);
bool specIsGraphNitroTriad(const Graph &g, int mol, int nIdx, std::vector<int> &outOxos);
bool specHasCleanNeutralOrNitroState(int mol, const Graph &g);
bool specRemoveAtomsWithExplicitH(int probe, const std::vector<int> &heavyRemIndigo);
bool specAddBondedAtom(int probe, int anchorHandle, const char *sym, int ord);

bool tryNameSulfonimidamide(const SpecialtyNamerContext &ctx, IupacResult &outResult);
bool tryNameThiocarbonateOrThiocarbamate(const SpecialtyNamerContext &ctx, IupacResult &outResult);
bool tryNameCarbodiimide(const SpecialtyNamerContext &ctx, IupacResult &outResult);
bool tryNameSufexOrSulfamoylParent(const SpecialtyNamerContext &ctx, IupacResult &outResult);
bool tryNameOrganoseleniumOxoacid(const SpecialtyNamerContext &ctx, IupacResult &outResult);
bool tryNamePhosphorusOrImidateParent(const SpecialtyNamerContext &ctx, IupacResult &outResult);
bool tryNameSulfurAzideAnhydrideEsterOrImidoyl(const SpecialtyNamerContext &ctx, IupacResult &outResult);
bool tryNameThiocarbamateSulfoximinePhosphothioOxime(const SpecialtyNamerContext &ctx, IupacResult &outResult);
bool tryNameCarbamoylPhosphamideTelluriumSeleninateSulfamide(const SpecialtyNamerContext &ctx, IupacResult &outResult);
bool tryNameSulfatePhosphiteSulfenylThioimidate(const SpecialtyNamerContext &ctx, IupacResult &outResult);
bool tryNameSelenoacylSelenonylSulfinylamineSulfondiimine(const SpecialtyNamerContext &ctx, IupacResult &outResult);
bool tryNamePeroxySelenoamideBorateArsenicCarbonimidate(const SpecialtyNamerContext &ctx, IupacResult &outResult);
bool tryNamePhosphorohalidateThioanhydrideSulfinimidamideGermane(const SpecialtyNamerContext &ctx, IupacResult &outResult);
bool tryNameHaloboranePhosphaneTrisulfane(const SpecialtyNamerContext &ctx, IupacResult &outResult);
bool tryNameBoranamineGroup14Antimony(const SpecialtyNamerContext &ctx, IupacResult &outResult);
bool tryNamePnictogenAmineChalcogenoborane(const SpecialtyNamerContext &ctx, IupacResult &outResult);
bool tryNameGroup14AmineChalcogen(const SpecialtyNamerContext &ctx, IupacResult &outResult);
bool tryNameStibanamineGroup14Ester(const SpecialtyNamerContext &ctx, IupacResult &outResult);
bool tryNameOctasubstitutedTrisilane(const HeteroParentInput &in,
                                     const std::vector<int> &siNodes,
                                     IupacResult &outResult);
bool tryNamePhosphoselenoTelluro(const SpecialtyNamerContext &ctx, IupacResult &outResult);
bool tryNamePhosphohalideTelluronyl(const SpecialtyNamerContext &ctx, IupacResult &outResult);
bool tryNameMonoOrganotellanylSilane(const HeteroParentInput &in, int siNode, IupacResult &outResult);
bool tryNameTelluroPhosphorusPolynuclear(const SpecialtyNamerContext &ctx, IupacResult &outResult);

} // namespace specialty_internal
