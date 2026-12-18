#pragma once

#include "IupacSpecialtyFunctionalNamer.h"
#include <QString>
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
bool nodeInRings(int idx, const std::vector<std::set<int>> &rings);
bool collectCHalogenBranch(const Graph &g,
                           int startC,
                           int attachParent,
                           const std::set<int> &forbiddenTargets,
                           std::set<int> &outVisited);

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

} // namespace specialty_internal
