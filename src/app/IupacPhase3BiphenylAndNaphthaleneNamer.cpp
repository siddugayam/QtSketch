#include "IupacCoreInternal.h"
#include "NameAssembly.h"
#include <algorithm>

namespace iupac_core {

std::optional<IupacResult> iupacTryNamePhase3TwoRingSystem(const FusedRuntimeEnv &env, int ringCount,
                                                           Phase2CallbackEnv &p2) {
    if (ringCount != 2) return std::nullopt;
    Phase3WorkState ws;
    if (auto pairRes = iupacTryNamePhase3DirectEligiblePair(env, ringCount, p2, ws)) return pairRes;
    const std::set<int> &ring1Nodes = ws.ring1Nodes;
    const std::set<int> &ring2Nodes = ws.ring2Nodes;
    const int attach1 = ws.attach1;
    const int attach2 = ws.attach2;
    const bool ring1Eligible = ws.sr1.first;
    const bool ring2Eligible = ws.sr2.first;
    int mol = env.mol;
    const Graph &g = env.g;
    const std::map<int, QChar> &stereoByGraphId = env.stereoByGraphId;
    const std::function<void()> &ensureStereo = env.ensureStereo;
    const std::set<int> &allSSSRNodes = env.allSSSRNodes;
    const std::vector<std::set<int>> &allSSSRRings = env.allSSSRRings;
    const FunctionalGroupClassification &fgcSubScan = *env.fgcSubScan;
    const std::map<int, int> &carbonSulfonamide = env.fg.carbonSulfonamide;
    const std::map<int, int> &carbonSulfinamide = env.fg.carbonSulfinamide;
    const std::function<IupacResult()> &namePhase2Monocyclic = p2.namePhase2Monocyclic;
    auto tryAssembleBicyclicVonBaeyerParent = [&](const std::set<int> &rUnion, const std::vector<std::pair<int, QString>> &extraSubs, const std::set<int> &extraSkip, IupacResult &outRes, bool allowArom = false, bool allowUnsat = false, const std::set<int> &extraS = {}, const std::set<std::pair<int, int>> &extraB = {}) -> bool { return iupacTryAssembleBicyclicVonBaeyerParent(env, VonBaeyerAssembleQuery{rUnion, extraSubs, extraSkip, outRes, allowArom, allowUnsat, extraS, extraB}); };
    auto ringSeniorityRank = [&](const std::set<int> &candRing) -> std::pair<bool, int> { return iupacRingSeniorityRank(env, candRing); };
    auto countPrincipalGroupSites = [&](const std::set<int> &candRing, int targetRank) -> int { return iupacCountPrincipalGroupSites(env, candRing, targetRank); };
    auto tryNameSymmetricMultiplicativePair = [&](const std::set<int> &ringA, const std::set<int> &ringB) -> IupacResult { return iupacTryNameSymmetricMultiplicativePair(env, ringA, ringB); };
    auto nameNaphthaleneFusion = [&](const std::set<int> &r1, const std::set<int> &r2, const std::vector<std::pair<int, QString>> &extraSubs = {}) -> IupacResult { return iupacNameNaphthaleneFusion(env, NaphthaleneFusionQuery{r1, r2, extraSubs}); };
    if (ws.disjoint) {
        if (attach1 != -1 && attach2 != -1) {
            const std::map<std::pair<int, int>, QChar> directPairBondCIP =
                molHasStereoOrCisTrans(mol) ? env.computeGraphBondCIP() : std::map<std::pair<int, int>, QChar>{};
            auto wrapDirectPairAttachment = [&](QString &sName, int ord, int uNode, int vNode,
                                                std::set<std::pair<int, int>> &outBonds) -> bool {
                if (sName.isEmpty() || !convertAttachPrefixByBondOrder(sName, ord)) return false;
                if (ord == 2) {
                    auto bk = std::make_pair(std::min(uNode, vNode), std::max(uNode, vNode));
                    auto bit = directPairBondCIP.find(bk);
                    if (bit != directPairBondCIP.end()) {
                        outBonds.insert(bk);
                        sName = prependDescriptorWithEnclosure(QString(bit->second), sName);
                    }
                }
                return true;
            };
            if (!ring1Eligible && !ring2Eligible) {
                    if (ring1Nodes.size() == 6 && ring2Nodes.size() == 6) {
                        bool allCarbon1 = true, allCarbon2 = true;
                        bool allAromatic1 = true, allAromatic2 = true;
                        for (int n : ring1Nodes) {
                            if (g.nodes[n].atomicNumber != 6) allCarbon1 = false;
                        }
                        for (int n : ring2Nodes) {
                            if (g.nodes[n].atomicNumber != 6) allCarbon2 = false;
                        }
                        for (const auto &gb : g.bonds) {
                            if (ring1Nodes.count(gb.u) && ring1Nodes.count(gb.v) && gb.order != 4) allAromatic1 = false;
                            if (ring2Nodes.count(gb.u) && ring2Nodes.count(gb.v) && gb.order != 4) allAromatic2 = false;
                        }
                        if (allCarbon1 && allCarbon2 && allAromatic1 && allAromatic2) {
                            bool sub1 = false, sub2 = false;
                            for (int n : ring1Nodes) {
                                for (size_t j = 0; j < g.nodes[n].neighbors.size(); ++j) {
                                    int nei = g.nodes[n].neighbors[j];
                                    if (!ring1Nodes.count(nei) && g.nodes[nei].atomicNumber != 1) {
                                        sub1 = true;
                                        break;
                                    }
                                }
                                if (sub1) break;
                            }
                            for (int n : ring2Nodes) {
                                for (size_t j = 0; j < g.nodes[n].neighbors.size(); ++j) {
                                    int nei = g.nodes[n].neighbors[j];
                                    if (!ring2Nodes.count(nei) && g.nodes[nei].atomicNumber != 1) {
                                        sub2 = true;
                                        break;
                                    }
                                }
                                if (sub2) break;
                            }
                            if (!sub1 && !sub2) {
                                return IupacResult{true, "biphenyl", ""};
                            }
                        }
                    } else if (ring1Nodes.size() != ring2Nodes.size()) {
                        const std::set<int> &parentRing = (ring1Nodes.size() > ring2Nodes.size()) ? ring1Nodes : ring2Nodes;
                        const std::set<int> &subRing = (ring1Nodes.size() > ring2Nodes.size()) ? ring2Nodes : ring1Nodes;
                        int attParent = (ring1Nodes.size() > ring2Nodes.size()) ? attach1 : attach2;
                        int attSub = (ring1Nodes.size() > ring2Nodes.size()) ? attach2 : attach1;
                        const int interOrderUnequal = graphBondOrder(g, attParent, attSub);
                        ensureStereo();
                        {
                            AtomLocantTrialGuard locTrial(mol);
                            p2.phase2ForcedHandledStereoIds.clear();
                            p2.phase2ForcedHandledBranchBonds.clear();
                            QString subName = nameRingAsSubstituent({g, subRing, attSub, attParent, allSSSRRings, parentRing, stereoByGraphId, &p2.phase2ForcedHandledStereoIds, carbonSulfonamide, carbonSulfinamide, nullptr, mol, directPairBondCIP, &p2.phase2ForcedHandledBranchBonds});
                            if (wrapDirectPairAttachment(subName, interOrderUnequal, attParent, attSub, p2.phase2ForcedHandledBranchBonds)) {
                                p2.phase2ForcedRingNodeSet = parentRing;
                                p2.phase2ForcedRingSubstituentNames[{attParent, attSub}] = subName;
                                p2.phase2ForcedRingSubstituentNames[{attSub, attParent}] = subName;
                                IupacResult rUnequal = namePhase2Monocyclic();
                                p2.phase2ForcedRingNodeSet.clear();
                                p2.phase2ForcedRingSubstituentNames.clear();
                                if (rUnequal.success) { locTrial.commit(); return rUnequal; }
                            }
                        }
                    }
                    for (const std::set<int> *candRing : {&ring1Nodes, &ring2Nodes}) {
                        if (selectSeniorParent(g, *candRing, allSSSRRings, fgcSubScan).kind != SeniorParentKind::CHAIN_PARENT) {
                            continue;
                        }
                        AtomLocantTrialGuard locTrial(mol);
                        p2.phase2ForcedHandledStereoIds.clear();
                        p2.phase2ForcedHandledBranchBonds.clear();
                        p2.phase2ForcedRingSubstituentNames.clear();
                        p2.phase2ForcedRingNodeSet = *candRing;
                        IupacResult res = namePhase2Monocyclic();
                        p2.phase2ForcedRingNodeSet.clear();
                        if (res.success) { locTrial.commit(); return res; }
                    }
                }
            } else {
                {
                    IupacResult multRes = tryNameSymmetricMultiplicativePair(ring1Nodes, ring2Nodes);
                    if (multRes.success) return multRes;
                }
                auto sr1d = ringSeniorityRank(ring1Nodes);
                auto sr2d = ringSeniorityRank(ring2Nodes);
                int cmp = 0;
                if (sr1d.second != sr2d.second) {
                    cmp = (sr1d.second < sr2d.second) ? 1 : -1;
                } else {
                    int cnt1d = countPrincipalGroupSites(ring1Nodes, sr1d.second);
                    int cnt2d = countPrincipalGroupSites(ring2Nodes, sr2d.second);
                    if (cnt1d != cnt2d) cmp = (cnt1d > cnt2d) ? 1 : -1;
                    else cmp = compareRingSeniority(g, ring1Nodes, ring2Nodes);
                }
                std::vector<const std::set<int> *> candRings =
                    (cmp < 0) ? std::vector<const std::set<int> *>{&ring2Nodes, &ring1Nodes}
                              : std::vector<const std::set<int> *>{&ring1Nodes, &ring2Nodes};
                if (cmp == 0) {
                    IupacResult bestRes;
                    AtomLocantStrMap bestLocs;
                    bool haveRes = false;
                    for (const std::set<int> *candRing : candRings) {
                        AtomLocantTrialGuard locTrial(mol);
                        p2.phase2ForcedHandledStereoIds.clear();
                        p2.phase2ForcedHandledBranchBonds.clear();
                        p2.phase2ForcedRingSubstituentNames.clear();
                        p2.phase2ForcedRingNodeSet = *candRing;
                        IupacResult res = namePhase2Monocyclic();
                        p2.phase2ForcedRingNodeSet.clear();
                        if (res.success && (!haveRes || res.name < bestRes.name)) {
                            bestRes = res;
                            bestLocs = std::move(locTrial.trialMap);
                            haveRes = true;
                        }
                    }
                    if (haveRes) {
                        iupacCommitCapturedAtomLocants(mol, bestLocs);
                        return bestRes;
                    }
                } else {
                    for (const std::set<int> *candRing : candRings) {
                        AtomLocantTrialGuard locTrial(mol);
                        p2.phase2ForcedHandledStereoIds.clear();
                        p2.phase2ForcedHandledBranchBonds.clear();
                        p2.phase2ForcedRingSubstituentNames.clear();
                        p2.phase2ForcedRingNodeSet = *candRing;
                        IupacResult res = namePhase2Monocyclic();
                        p2.phase2ForcedRingNodeSet.clear();
                        if (res.success) {
                            locTrial.commit();
                            return res;
                        }
                    }
                }
            }
            return IupacResult{false, "", "Fused, bridged, spiro, or multiple ring systems are not supported in Phase 2."};
        }

        IupacResult naphRes = nameNaphthaleneFusion(ring1Nodes, ring2Nodes);
        if (naphRes.success) return naphRes;
        bool bicycHasHet = false;
        for (int n : allSSSRNodes) {
            if (g.nodes[n].atomicNumber != 6) { bicycHasHet = true; break; }
        }
        IupacResult vbBicycRes;
        if (tryAssembleBicyclicVonBaeyerParent(allSSSRNodes, {}, {}, vbBicycRes, bicycHasHet, bicycHasHet)) {
            return vbBicycRes;
        }
        return naphRes;
}

} // namespace iupac_core
