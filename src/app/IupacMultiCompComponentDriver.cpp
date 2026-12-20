#include "IupacCoreInternal.h"
#include "NameAssembly.h"
#include "IupacSpecialtyFunctionalNamer.h"
#include "IupacSpiroPeripheralNamer.h"
#include "indigo.h"
#include <QRegularExpression>
#include <QStringList>
#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <set>
#include <tuple>
#include <vector>

namespace iupac_core {

void iupacTryMultiCompThreePlusFallbackVBAndSpiro(const FusedRuntimeEnv &env, MultiCompComponentCtx &cc) {
    const auto &indigoToGraphIdx = env.indigoToGraphIdx;
    const Graph &g = env.g;
    auto &realComponentIndigo = cc.realComponentIndigo;
    auto &isoOutranksReal = cc.isoOutranksReal;
    auto &isolatedGraphRings = cc.isolatedGraphRings;
    auto &endsC = cc.endsC;
    auto &centersC = cc.centersC;
    auto &isoHandledStereo = cc.isoHandledStereo;
    auto &isoHandledBonds = cc.isoHandledBonds;
    auto &extraSubs = cc.extraSubs;
    auto &mcSuccess = cc.mcSuccess;
    auto &mcName = cc.mcName;
                                    if (!mcSuccess && !isoOutranksReal) {
                                        std::vector<std::set<int>> rcGraphRingsSp;
                                        for (const auto &rInd : realComponentIndigo) {
                                            std::set<int> rg;
                                            for (int a : rInd) if (indigoToGraphIdx.count(a)) rg.insert(indigoToGraphIdx.at(a));
                                            rcGraphRingsSp.push_back(std::move(rg));
                                        }
                                        std::vector<int> spPar(cc.NC);
                                        for (int i = 0; i < cc.NC; ++i) spPar[i] = i;
                                        auto spFind = [&](int x) { while (spPar[x] != x) x = spPar[x]; return x; };
                                        for (int i = 0; i < cc.NC; ++i) {
                                            for (int j = i + 1; j < cc.NC; ++j) {
                                                int sh = 0;
                                                for (int a : rcGraphRingsSp[i]) if (rcGraphRingsSp[j].count(a)) ++sh;
                                                if (sh >= 2) {
                                                    int ri = spFind(i), rj = spFind(j);
                                                    if (ri != rj) spPar[ri] = rj;
                                                }
                                            }
                                        }
                                        std::map<int, std::vector<int>> spComps;
                                        for (int i = 0; i < cc.NC; ++i) spComps[spFind(i)].push_back(i);
                                        if (spComps.size() == 2) {
                                            std::set<int> extraIsoNodes;
                                            for (const auto &ir : isolatedGraphRings) {
                                                extraIsoNodes.insert(ir.begin(), ir.end());
                                            }
                                            auto itA = spComps.begin();
                                            auto itB = std::next(itA);
                                            IupacResult spMCRes;
                                            if (iupacTryAssembleFusedSpiroParent(env, FusedSpiroAssembleQuery{itA->second, itB->second, rcGraphRingsSp, extraSubs, extraIsoNodes, spMCRes,
                                                                            isoHandledStereo, isoHandledBonds})) {
                                                mcSuccess = true;
                                                mcName = spMCRes.name;
                                            }
                                        }
                                    }
                                    if (!mcSuccess && !isoOutranksReal) {
                                        bool nonOrthoComp = !cc.validFusionC;
                                        if (!nonOrthoComp) {
                                            std::vector<std::set<int>> rcGraphRingsChk;
                                            for (const auto &rInd : realComponentIndigo) {
                                                std::set<int> rg;
                                                for (int a : rInd) if (indigoToGraphIdx.count(a)) rg.insert(indigoToGraphIdx.at(a));
                                                rcGraphRingsChk.push_back(std::move(rg));
                                            }
                                            if (detectPeriFusion(g, rcGraphRingsChk)) nonOrthoComp = true;
                                        }
                                        std::set<int> extraIsoNodes;
                                        for (const auto &ir : isolatedGraphRings) {
                                            extraIsoNodes.insert(ir.begin(), ir.end());
                                        }
                                        bool hasExoCarbonylMC = false;
                                        for (int rn : cc.realComponentGraphUnion) {
                                            for (size_t k = 0; k < g.nodes[rn].neighbors.size(); ++k) {
                                                int nei = g.nodes[rn].neighbors[k];
                                                if (!cc.realComponentGraphUnion.count(nei) && g.nodes[rn].bondOrders[k] == 2 &&
                                                    (g.nodes[nei].atomicNumber == 8 || g.nodes[nei].atomicNumber == 16)) {
                                                    hasExoCarbonylMC = true;
                                                    break;
                                                }
                                            }
                                            if (hasExoCarbonylMC) break;
                                        }
                                        IupacResult polyMCRes;
                                        if (iupacTryAssemblePolycyclicVonBaeyerParent(env, VonBaeyerAssembleQuery{cc.realComponentGraphUnion, extraSubs, extraIsoNodes, polyMCRes,
                                                                                 nonOrthoComp || hasExoCarbonylMC || countRingHeteroatoms(g, cc.realComponentGraphUnion) >= 2,
                                                                                 false, isoHandledStereo, isoHandledBonds})) {
                                            mcSuccess = true;
                                            mcName = polyMCRes.name;
                                        }
                                    }
                                    // validFusionC && endsC==2 && centersC==NC-2 but NC!=3: no
                                    // existing substituent-locant mechanism supports this --
                                    // correctly fall through unchanged (not attempted above).
}

std::optional<IupacResult> iupacTryNameMultiComponentRingSystem(const FusedRuntimeEnv &env, Phase2CallbackEnv &p2) {
    const int mol = env.mol;
    const auto &indigoToGraphIdx = env.indigoToGraphIdx;
    const Graph &g = env.g;
    auto &stereoByGraphId = env.stereoByGraphId;
    const auto &ensureStereo = env.ensureStereo;
    const auto &computeGraphBondCIP = env.computeGraphBondCIP;
    const auto &allSSSRRings = env.allSSSRRings;
    const auto &carbonSulfonamide = env.fg.carbonSulfonamide;
    const auto &carbonSulfinamide = env.fg.carbonSulfinamide;
    auto &phase2ForcedRingSubstituentNames = p2.phase2ForcedRingSubstituentNames;
    auto &phase2ForcedHandledStereoIds = p2.phase2ForcedHandledStereoIds;
    auto &phase2ForcedHandledBranchBonds = p2.phase2ForcedHandledBranchBonds;
    MultiCompWorkState mc;
    if (!iupacBuildMultiCompTopology(env, mc)) return mc.earlyResult;
    const auto &allRingsIndigo = mc.allRingsIndigo;
    const auto &componentsMC = mc.componentsMC;
    const auto &realComponentRoots = mc.realComponentRoots;
    const auto &isolatedRingIndices = mc.isolatedRingIndices;
    (void)allRingsIndigo; (void)componentsMC; (void)realComponentRoots; (void)isolatedRingIndices;
                for (int realComponentRoot : realComponentRoots) {
                    MultiCompComponentCtx cc{mc, realComponentRoot};
                    auto &realComponentIndigo = cc.realComponentIndigo;
                    auto &realComponentGraphUnion = cc.realComponentGraphUnion;
                    auto &realComponentSize = cc.realComponentSize;
                    auto &isolatedAttachPairs = cc.isolatedAttachPairs;
                    auto &isolatedGraphRings = cc.isolatedGraphRings;
                    auto &mcBondCIP = cc.mcBondCIP;
                    auto &isoHandledStereo = cc.isoHandledStereo;
                    auto &isoHandledBonds = cc.isoHandledBonds;

                    cc.realComponentIndigo.clear();
                    cc.realComponentGraphUnion.clear();
                    for (int ri : componentsMC.at(realComponentRoot)) {
                        realComponentIndigo.push_back(allRingsIndigo[ri]);
                        for (int a : allRingsIndigo[ri]) {
                            if (indigoToGraphIdx.count(a)) realComponentGraphUnion.insert(indigoToGraphIdx.at(a));
                        }
                    }
                    cc.realComponentSize = static_cast<int>(cc.realComponentIndigo.size());

                    // An "isolated" ring is only processed here if it has a DIRECT bond to
                    // the real component. A ring that is instead bonded only to ANOTHER
                    // isolated ring (a substituent chain of two or more rings -- e.g. a
                    // piperazine directly on the real component, itself bearing a
                    // pyrimidine on its own other nitrogen, confirmed live as a real,
                    // previously-mishandled case this session) is deliberately skipped
                    // here, not treated as a failure: nameRingAsSubstituent, when called
                    // on the directly-attached ring (the piperazine), already recurses
                    // into naming whatever is attached to IT (the pyrimidine) via its own
                    // generic nameBranchGraph fallback -- trying to also name the
                    // transitively-attached ring separately here would double-handle it.
                    std::vector<int> directIsolatedRingIndices;
                    for (int ri : isolatedRingIndices) {
                        bool hasDirectBond = false;
                        for (int a : allRingsIndigo[ri]) {
                            if (!indigoToGraphIdx.count(a)) continue;
                            int n = indigoToGraphIdx.at(a);
                            for (int nei : g.nodes[n].neighbors) {
                                if (realComponentGraphUnion.count(nei)) { hasDirectBond = true; break; }
                            }
                            if (hasDirectBond) break;
                        }
                        if (hasDirectBond) directIsolatedRingIndices.push_back(ri);
                    }

                    // realComponentSize==2 (nameNaphthaleneFusion) supports any number of
                    // isolated rings via its own extraSubstituentNodes-based skip; the 3+
                    // ring mechanisms (nameLinearChainFusion/nameBranchingFusion) only have
                    // a single-atom freeValenceAtom skip in their own substituent scans, so
                    // restrict those to exactly one DIRECTLY-attached isolated ring for now
                    // (a transitively-attached ring further out doesn't need its own slot
                    // on the real component, so it doesn't count against this limit).
                    // Relaxed check (matching this session's own sub-project 3 fix to the
                    // other two disjoint-ring handlers elsewhere in this file): don't
                    // pre-require each isolated ring to be exactly "plain" (5-or-6-membered,
                    // zero substituents beyond the one attachment) before even trying to
                    // name it -- nameRingAsSubstituent already correctly handles a ring
                    // that has its own further substituents (including another whole ring),
                    // confirmed by sub-project 3's own real-drug test cases. Only still
                    // require finding a real attachment point to the real component; trust
                    // nameRingAsSubstituent's own internal validity (empty return =
                    // failure) for everything else.
                    bool allIsolatedPlain = true;
                    cc.isolatedAttachPairs.clear();
                    cc.isolatedGraphRings.clear();
                    for (int ri : directIsolatedRingIndices) {
                        std::set<int> isoGraph;
                        for (int a : allRingsIndigo[ri]) {
                            if (indigoToGraphIdx.count(a)) isoGraph.insert(indigoToGraphIdx.at(a));
                        }

                        int attachIso = -1, attachReal = -1;
                        for (int n : isoGraph) {
                            for (int nei : g.nodes[n].neighbors) {
                                if (realComponentGraphUnion.count(nei)) { attachIso = n; attachReal = nei; break; }
                            }
                            if (attachIso != -1) break;
                        }
                        if (attachIso == -1) { allIsolatedPlain = false; break; }

                        isolatedAttachPairs.push_back({attachReal, attachIso});
                        isolatedGraphRings.push_back(isoGraph);
                    }

                    if (allIsolatedPlain) {
                        cc.attachNodesSeen.clear();
                        for (const auto &p : isolatedAttachPairs) {
                            cc.attachNodesSeen.insert(p.first);
                        }

                        if (!cc.attachNodesSeen.empty() || isolatedAttachPairs.empty()) {
                            int realGroupRank = iupacRingSeniorityRank(env, realComponentGraphUnion).second;
                            int effectiveRealGroupRank = realGroupRank;
                            if (realGroupRank == groupSeniorityRank(GroupType::AMINE)) {
                                bool hasUnsubstitutedAmine = false;
                                for (int rn : realComponentGraphUnion) {
                                    auto itCG = env.fgcSubScan->carbonGroup.find(rn);
                                    if (itCG != env.fgcSubScan->carbonGroup.end() && itCG->second == GroupType::AMINE &&
                                        !checkPrincipalHeteroatomsUnsubstituted(g, std::set<int>{rn}, GroupType::AMINE, realComponentGraphUnion).hasError) {
                                        hasUnsubstitutedAmine = true;
                                        break;
                                    }
                                }
                                if (!hasUnsubstitutedAmine) {
                                    effectiveRealGroupRank = 99;
                                }
                            }
                            int esterRank = groupSeniorityRank(GroupType::ESTER);
                            bool isoEsterOutranksBareReal = false;
                            cc.isoOutranksReal = false;
                            for (const auto &isoR : isolatedGraphRings) {
                                int isoRk = iupacRingSeniorityRank(env, isoR).second;
                                if (isoRk < effectiveRealGroupRank) cc.isoOutranksReal = true;
                                if (realGroupRank == 99 && isoRk == esterRank) {
                                    isoEsterOutranksBareReal = true;
                                }
                            }
                            if (!cc.isoOutranksReal && effectiveRealGroupRank == 99) {
                                for (int ri : isolatedRingIndices) {
                                    std::set<int> isoG;
                                    for (int a : allRingsIndigo[ri]) {
                                        if (indigoToGraphIdx.count(a)) isoG.insert(indigoToGraphIdx.at(a));
                                    }
                                    if (!isoG.empty() && iupacRingSeniorityRank(env, isoG).second < effectiveRealGroupRank) {
                                        cc.isoOutranksReal = true;
                                        break;
                                    }
                                }
                            }
                            if (isoEsterOutranksBareReal) continue;

                            ensureStereo();
                            cc.mcBondCIP = computeGraphBondCIP();
                            cc.isoHandledStereo.clear();
                            cc.isoHandledBonds.clear();
                            cc.extraSubs.clear();
                            bool namesOk = true;
                            for (size_t k = 0; k < isolatedAttachPairs.size(); ++k) {
                                int attachReal = isolatedAttachPairs[k].first;
                                int attachIso = isolatedAttachPairs[k].second;
                                QString subName = nameRingAsSubstituent({
                                    g, isolatedGraphRings[k], attachIso, attachReal, allSSSRRings, realComponentGraphUnion,
                                    stereoByGraphId, &isoHandledStereo, carbonSulfonamide, carbonSulfinamide, nullptr, mol, mcBondCIP, &isoHandledBonds});
                                if (subName.isEmpty()) { namesOk = false; break; }
                                if (graphBondOrder(g, attachReal, attachIso) == 2) {
                                    if (!convertAttachPrefixByBondOrder(subName, 2)) {
                                        namesOk = false;
                                        break;
                                    }
                                    auto bk = std::make_pair(std::min(attachReal, attachIso),
                                                             std::max(attachReal, attachIso));
                                    auto bit = mcBondCIP.find(bk);
                                    if (bit != mcBondCIP.end()) {
                                        isoHandledBonds.insert(bk);
                                        subName = prependDescriptorWithEnclosure(QString(bit->second), subName);
                                    }
                                }
                                cc.extraSubs.push_back({attachReal, subName});
                            }

                            if (namesOk) {
                                cc.mcSuccess = false;
                                cc.mcName.clear();

        if (cc.realComponentSize == 2) {
            iupacTryMultiCompTwoRingFusedAndSpiro(env, cc);
            iupacTryMultiCompTwoRingHeteroBicyclic(env, cc);
        } else if (cc.realComponentSize >= 3) {
            iupacTryMultiCompThreePlusRetainedAndFusion(env, cc);
            iupacTryMultiCompThreePlusFallbackVBAndSpiro(env, cc);
        }
        if (cc.mcSuccess) return IupacResult{true, cc.mcName, ""};
    }
}
}
}
                    // If real component was not named as parent (e.g. an isolated ring holds
                    // a more senior principal group like carboxylic acid per P-41), try each
                    // isolated ring as the Phase 2 monocyclic parent, senior ring first.
                    std::vector<std::set<int>> candIsolatedRings;
                    for (int ri : isolatedRingIndices) {
                        std::set<int> isoGraph;
                        for (int a : allRingsIndigo[ri]) {
                            if (indigoToGraphIdx.count(a)) isoGraph.insert(indigoToGraphIdx.at(a));
                        }
                        candIsolatedRings.push_back(isoGraph);
                    }
                    std::sort(candIsolatedRings.begin(), candIsolatedRings.end(), [&](const std::set<int> &rA, const std::set<int> &rB) {
                        auto srA = iupacRingSeniorityRank(env, rA);
                        auto srB = iupacRingSeniorityRank(env, rB);
                        if (srA.second != srB.second) return srA.second < srB.second;
                        return compareRingSeniority(g, rA, rB) > 0;
                    });
                    auto sameIsoTier = [&](const std::set<int> &rA, const std::set<int> &rB) {
                        return iupacRingSeniorityRank(env, rA).second == iupacRingSeniorityRank(env, rB).second &&
                               compareRingSeniority(g, rA, rB) == 0;
                    };
                    bool foundIsoTier = false;
                    size_t isoWinIdx = 0;
                    IupacResult bestIsoRes;
                    AtomLocantStrMap bestIsoLocs;
                    bool haveBestIso = false;
                    int triedIso = 0;
                    for (size_t idx = 0; idx < candIsolatedRings.size(); ++idx) {
                        if (triedIso >= 8) break;
                        if (foundIsoTier && !sameIsoTier(candIsolatedRings[isoWinIdx], candIsolatedRings[idx])) break;
                        ++triedIso;
                        AtomLocantTrialGuard locTrial(env.mol);
                        phase2ForcedHandledStereoIds.clear();
                        phase2ForcedHandledBranchBonds.clear();
                        phase2ForcedRingSubstituentNames.clear();
                        p2.phase2ForcedRingNodeSet = candIsolatedRings[idx];
                        IupacResult res = iupacNamePhase2Monocyclic(env, p2);
                        p2.phase2ForcedRingNodeSet.clear();
                        if (res.success) {
                            if (!foundIsoTier) {
                                foundIsoTier = true;
                                isoWinIdx = idx;
                                bestIsoRes = res;
                                bestIsoLocs = std::move(locTrial.trialMap);
                                haveBestIso = true;
                            } else if (res.name < bestIsoRes.name) {
                                bestIsoRes = res;
                                bestIsoLocs = std::move(locTrial.trialMap);
                            }
                        }
                    }
                    if (haveBestIso) {
                        iupacCommitCapturedAtomLocants(env.mol, bestIsoLocs);
                        return bestIsoRes;
                    }
    return std::nullopt;
}

} // namespace iupac_core
