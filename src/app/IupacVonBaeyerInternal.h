#pragma once

#include "IupacVonBaeyerNamer.h"

namespace von_baeyer_internal {

struct SecBridgeExtracted {
    int u; // start attachment node
    int v; // end attachment node
    std::vector<int> internalNodes; // from u to v
    int length = 0;
    int dependencyTier = 0; // 0 = independent (both endpoints in coreNodes), >= 1 = dependent
};

bool compareVonBaeyerUnsaturation(
    const NumberingCand &a,
    const NumberingCand &b,
    bool &outDecided);

bool extractAllSecondaryBridgeDecompositions(
    const std::set<std::pair<int, int>> &remEdges,
    const std::set<int> &coreNodes,
    const std::set<int> &remNodes,
    int expectedCount,
    std::vector<std::vector<SecBridgeExtracted>> &outDecomps);

std::vector<Graph> resolveLocalAromaticKekule(
    const Graph &g,
    const std::set<int> &ringUnionNodes);

std::vector<Graph> enumerateCanonicalKekuleCandidates(
    const Graph &g,
    const std::set<int> &ringUnionNodes,
    const std::map<std::pair<int, int>, int> &seedBondOrders,
    Graph &&fallbackGraph);

} // namespace von_baeyer_internal
