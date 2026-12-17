#pragma once

#include "GraphTypes.h"
#include "IupacNamer.h"
#include <QString>
#include <functional>
#include <set>
#include <vector>

struct SpecialtyNamerContext {
    const Graph &g;
    int mol = -1;
    const std::vector<std::set<int>> &localRings;
    std::function<QString(int rootIdx, int parentIdx, const std::set<int> &forbidden)> nameBranch;
};

bool tryNameSpecialtyFunctionalParent(const SpecialtyNamerContext &ctx, IupacResult &outResult);

bool isChalcogenocyanateCarbon(const Graph &g, int cIdx);
bool isChalcogenocyanateChalcogen(const Graph &g, int chalcIdx, int parentCarbonIdx);
QString chalcogenocyanatePrefixForZ(int chalcZ);

bool isDialkoxyboranylBoron(const Graph &g,
                            int bIdx,
                            int parentCarbonIdx,
                            const std::vector<std::set<int>> &rings);
QString formatDialkoxyboranylPrefix(const SpecialtyNamerContext &ctx,
                                    int bIdx,
                                    int parentCarbonIdx);

struct HeteroParentInput {
    const Graph &g;
    int mol = -1;
    int ringCount = 0;
    bool hasStereo = false;
    const std::vector<std::set<int>> &localRings;
};

bool tryNameEarlyHeteroFunctionalParent(const HeteroParentInput &in, IupacResult &outResult);
bool tryNameDinuclearInorganicOxoacid(const Graph &g, IupacResult &outResult);
bool tryNameExtendedOrganosilicon(const HeteroParentInput &in, IupacResult &outResult);
bool tryNameSilylEsterFromHetero(const HeteroParentInput &in, IupacResult &outResult);
bool tryNameIsocyanideViaProxy(int mol, IupacResult &outResult);
bool tryNameIsoselenocyanateOrNitrone(int mol, IupacResult &outResult);
