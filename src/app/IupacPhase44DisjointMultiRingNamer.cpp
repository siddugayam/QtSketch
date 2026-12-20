#include "IupacCoreInternal.h"
#include "NameAssembly.h"
#include <algorithm>

namespace iupac_core {

std::optional<IupacResult> iupacTryNamePhase44MultiRingSystem(const FusedRuntimeEnv &env, int ringCount,
                                                              Phase2CallbackEnv &p2) {
    if (ringCount < 3) return std::nullopt;
    Phase44WorkState ws;
    if (auto connRes = iupacTryNamePhase44ConnectedFusion(env, ringCount, ws)) return connRes;
    const bool allDisjoint = ws.allDisjoint;
    const std::vector<std::set<int>> &sssrRings = ws.sssrRings;
    const std::map<int, int> &indigoToGraphIdx = env.indigoToGraphIdx;
    const Graph &g = env.g;
    const std::set<int> &allSSSRNodes = env.allSSSRNodes;
    const std::vector<std::set<int>> &allSSSRRings = env.allSSSRRings;
    const FunctionalGroupClassification &fgcSubScan = *env.fgcSubScan;
    const QString &deferredSection5Error = p2.deferredSection5Error;
    const std::function<IupacResult()> &namePhase2Monocyclic = p2.namePhase2Monocyclic;
    auto tryAssemblePolycyclicVonBaeyerParent = [&](const std::set<int> &rUnion, const std::vector<std::pair<int, QString>> &extraSubs, const std::set<int> &extraSkip, IupacResult &outRes, bool allowGen = false, const std::set<int> &extraS = {}, const std::set<std::pair<int, int>> &extraB = {}) -> bool { return iupacTryAssemblePolycyclicVonBaeyerParent(env, VonBaeyerAssembleQuery{rUnion, extraSubs, extraSkip, outRes, allowGen, false, extraS, extraB}); };
    auto ringSeniorityRank = [&](const std::set<int> &candRing) -> std::pair<bool, int> { return iupacRingSeniorityRank(env, candRing); };
    auto countPrincipalGroupSites = [&](const std::set<int> &candRing, int targetRank) -> int { return iupacCountPrincipalGroupSites(env, candRing, targetRank); };
    auto tryNameSymmetricMultiplicativePair = [&](const std::set<int> &ringA, const std::set<int> &ringB) -> IupacResult { return iupacTryNameSymmetricMultiplicativePair(env, ringA, ringB); };
    auto tryNameRingNAcylMethanone = [&]() -> IupacResult { return iupacTryNameRingNAcylMethanone(env); };
    if (allDisjoint) {
            std::vector<std::set<int>> graphRings;
            for (const auto &ring : sssrRings) {
                std::set<int> graphRing;
                for (int idx : ring) {
                    if (indigoToGraphIdx.count(idx)) {
                        graphRing.insert(indigoToGraphIdx.at(idx));
                    }
                }
                graphRings.push_back(graphRing);
            }

            std::vector<std::pair<int, int>> rankedCandidates;
            for (size_t i = 0; i < graphRings.size(); ++i) {
                auto sr = ringSeniorityRank(graphRings[i]);
                if (sr.first) {
                    rankedCandidates.push_back({sr.second, static_cast<int>(i)});
                }
            }
            if (fgcSubScan.winningChainGroup != GroupType::NONE) {
                GroupType winChain = fgcSubScan.winningChainGroup;
                int chainRk = groupSeniorityRank(winChain);
                bool heteroRingBeatsOrTiesChain = false;
                for (const auto &gr : graphRings) {
                    auto sr = ringSeniorityRank(gr);
                    bool hasHet = false;
                    for (int n : gr) if (g.nodes[n].atomicNumber != 6) { hasHet = true; break; }
                    if (hasHet && sr.second <= chainRk) {
                        heteroRingBeatsOrTiesChain = true; break;
                    }
                }
                if (!heteroRingBeatsOrTiesChain) {
                    std::set<int> winNodes;
                    std::vector<int> qWin;
                    for (const auto &pr : fgcSubScan.carbonGroup) {
                        if (pr.second != winChain || allSSSRNodes.count(pr.first)) continue;
                        bool directRingBond = isExocyclicPrincipalCarbonOnRing(g, pr.first, winChain, allSSSRNodes);
                        if (!directRingBond && winNodes.insert(pr.first).second) qWin.push_back(pr.first);
                    }
                    for (size_t qi = 0; qi < qWin.size(); ++qi) {
                        int u = qWin[qi];
                        for (int v : g.nodes[u].neighbors) {
                            if (!allSSSRNodes.count(v) && g.nodes[v].atomicNumber == 6 && winNodes.insert(v).second) {
                                qWin.push_back(v);
                            }
                        }
                    }
                    for (size_t i = 0; i < graphRings.size(); ++i) {
                        bool touchesWinChain = false;
                        for (int rNode : graphRings[i]) {
                            for (int nei : g.nodes[rNode].neighbors) {
                                if (winNodes.count(nei)) { touchesWinChain = true; break; }
                                int bz = g.nodes[nei].atomicNumber;
                                if ((bz == 8 || bz == 16) && !allSSSRNodes.count(nei)) {
                                    for (int oNei : g.nodes[nei].neighbors) {
                                        if (winNodes.count(oNei)) { touchesWinChain = true; break; }
                                    }
                                }
                                if (touchesWinChain) break;
                            }
                            if (touchesWinChain) break;
                        }
                        if (touchesWinChain) {
                            bool already = false;
                            for (auto &rc : rankedCandidates) {
                                if (rc.second == static_cast<int>(i)) {
                                    rc.first = std::min(rc.first, chainRk);
                                    already = true; break;
                                }
                            }
                            if (!already) rankedCandidates.push_back({chainRk, static_cast<int>(i)});
                        }
                    }
                }
            }
            if (!rankedCandidates.empty()) {
                const int demotedMonoIdx =
                    (iupacGetDemoteParentRingIndigoIdx() >= 0 && indigoToGraphIdx.count(iupacGetDemoteParentRingIndigoIdx()))
                        ? indigoToGraphIdx.at(iupacGetDemoteParentRingIndigoIdx())
                        : -1;
                std::sort(rankedCandidates.begin(), rankedCandidates.end(), [&](const auto &a, const auto &b) {
                    if (a.first != b.first) return a.first < b.first;
                    int aCnt = countPrincipalGroupSites(graphRings[a.second], a.first);
                    int bCnt = countPrincipalGroupSites(graphRings[b.second], b.first);
                    if (aCnt != bCnt) return aCnt > bCnt;
                    int cmp = compareRingSeniority(g, graphRings[a.second], graphRings[b.second]);
                    if (cmp != 0) return cmp > 0;
                    if (demotedMonoIdx >= 0) {
                        bool aDem = graphRings[a.second].count(demotedMonoIdx) > 0;
                        bool bDem = graphRings[b.second].count(demotedMonoIdx) > 0;
                        if (aDem != bDem) return !aDem;
                    }
                    return false;
                });
                int topRank = rankedCandidates[0].first;
                bool haveBestMult = false;
                IupacResult bestMultRes;
                if (topRank < 99) {
                    std::vector<int> topIndices;
                    for (const auto &rc : rankedCandidates) {
                        if (rc.first == topRank) topIndices.push_back(rc.second);
                    }
                    for (size_t i = 0; i < topIndices.size(); ++i) {
                        for (size_t j = i + 1; j < topIndices.size(); ++j) {
                            IupacResult multRes = tryNameSymmetricMultiplicativePair(graphRings[topIndices[i]], graphRings[topIndices[j]]);
                            if (multRes.success && (!haveBestMult || multRes.name < bestMultRes.name)) {
                                bestMultRes = multRes;
                                haveBestMult = true;
                            }
                        }
                    }
                }
                if (haveBestMult) return bestMultRes;
                auto sameTier = [&](const std::pair<int, int> &a, const std::pair<int, int> &b) {
                    if (a.first != b.first) return false;
                    if (countPrincipalGroupSites(graphRings[a.second], a.first) !=
                        countPrincipalGroupSites(graphRings[b.second], b.first)) return false;
                    if (compareRingSeniority(g, graphRings[a.second], graphRings[b.second]) != 0) return false;
                    if (demotedMonoIdx >= 0) {
                        bool aDem = graphRings[a.second].count(demotedMonoIdx) > 0;
                        bool bDem = graphRings[b.second].count(demotedMonoIdx) > 0;
                        if (aDem != bDem) return false;
                    }
                    return true;
                };
                int triedCount = 0;
                bool foundWinningTier = false;
                size_t winTierStart = 0;
                IupacResult bestMonoRes;
                AtomLocantStrMap bestMonoLocs;
                bool haveBestMono = false;
                for (size_t idx = 0; idx < rankedCandidates.size(); ++idx) {
                    const auto &rc = rankedCandidates[idx];
                    if (rc.first != topRank || triedCount >= 4) break;
                    if (foundWinningTier && !sameTier(rankedCandidates[winTierStart], rc)) break;
                    ++triedCount;
                    AtomLocantTrialGuard locTrial(env.mol);
                    p2.phase2ForcedHandledStereoIds.clear();
                    p2.phase2ForcedHandledBranchBonds.clear();
                    p2.phase2ForcedRingSubstituentNames.clear();
                    p2.phase2ForcedRingNodeSet = graphRings[rc.second];
                    IupacResult res = namePhase2Monocyclic();
                    p2.phase2ForcedRingNodeSet.clear();
                    if (res.success) {
                        if (!foundWinningTier) {
                            foundWinningTier = true;
                            winTierStart = idx;
                            bestMonoRes = res;
                            bestMonoLocs = std::move(locTrial.trialMap);
                            haveBestMono = true;
                        } else if (res.name < bestMonoRes.name) {
                            bestMonoRes = res;
                            bestMonoLocs = std::move(locTrial.trialMap);
                        }
                    }
                }
                if (haveBestMono) {
                    iupacCommitCapturedAtomLocants(env.mol, bestMonoLocs);
                    return bestMonoRes;
                }
            }
        }
        if (!allDisjoint) {
            bool isNonOrthoPoly = detectPeriFusion(g, allSSSRRings);
            for (size_t i = 0; i < allSSSRRings.size() && !isNonOrthoPoly; ++i) {
                if (allSSSRRings[i].size() >= 9) { isNonOrthoPoly = true; break; }
                for (size_t j = i + 1; j < allSSSRRings.size(); ++j) {
                    int shared = 0;
                    for (int n : allSSSRRings[i]) if (allSSSRRings[j].count(n)) ++shared;
                    if (shared != 0 && shared != 2) { isNonOrthoPoly = true; break; }
                }
            }
            bool hasExoCarbonylPoly = false;
            for (int rn : allSSSRNodes) {
                for (size_t k = 0; k < g.nodes[rn].neighbors.size(); ++k) {
                    int nei = g.nodes[rn].neighbors[k];
                    if (!allSSSRNodes.count(nei) && g.nodes[rn].bondOrders[k] == 2 &&
                        (g.nodes[nei].atomicNumber == 8 || g.nodes[nei].atomicNumber == 16)) {
                        hasExoCarbonylPoly = true;
                        break;
                    }
                }
                if (hasExoCarbonylPoly) break;
            }
            int aromRingEdgesPoly = 0, nonAromRingEdgesPoly = 0;
            for (const auto &gb : g.bonds) {
                if (allSSSRNodes.count(gb.u) && allSSSRNodes.count(gb.v)) {
                    if (gb.order == 4) ++aromRingEdgesPoly;
                    else ++nonAromRingEdgesPoly;
                }
            }
            bool isMajorityAliphaticPoly = (allSSSRRings.size() >= 4 && nonAromRingEdgesPoly > aromRingEdgesPoly);
            bool allowGenDearom = isNonOrthoPoly || hasExoCarbonylPoly || isMajorityAliphaticPoly ||
                                 (countRingHeteroatoms(g, allSSSRNodes) >= 2);
            IupacResult polyRes;
            if (tryAssemblePolycyclicVonBaeyerParent(allSSSRNodes, {}, {}, polyRes, allowGenDearom)) {
                return polyRes;
            }
        }
        if (deferredSection5Error.isEmpty()) {
            IupacResult methRes = tryNameRingNAcylMethanone();
            if (methRes.success) return methRes;
        }
        return IupacResult{false, "", deferredSection5Error.isEmpty() ? "Fused, bridged, spiro, or multiple ring systems are not supported in Phase 2." : deferredSection5Error};
}

} // namespace iupac_core
