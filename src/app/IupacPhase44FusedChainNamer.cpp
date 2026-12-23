#include "IupacCoreInternal.h"
#include "indigo.h"
#include "FusionConstruction.h"
#include "NameAssembly.h"
#include <algorithm>

namespace iupac_core {

std::optional<IupacResult> iupacTryNamePhase44ConnectedFusion(const FusedRuntimeEnv &env, int ringCount,
                                                              Phase44WorkState &ws) {
    if (ringCount < 3) return std::nullopt;
    int mol = env.mol;
    const std::map<int, int> &indigoToGraphIdx = env.indigoToGraphIdx;
    const Graph &g = env.g;
    const std::set<int> &allSSSRNodes = env.allSSSRNodes;
    const std::vector<std::set<int>> &allSSSRRings = env.allSSSRRings;
    auto tryChainParentWithRingAndNSub = [&](const std::set<int> &sysNodes, const FunctionalGroupClassification &fgcIn, QString *outHardError = nullptr) -> QString { return iupacTryChainParentWithRingAndNSub(env, sysNodes, fgcIn, outHardError); };
    auto prepareFusedParentContext = [&](const std::set<int> &ringNodeSet, const FunctionalGroupClassification &fgcIn, const std::set<int> &extraSkipNodes = {}) -> PreparedFusedContext { return iupacPrepareFusedParentContext(env, ringNodeSet, fgcIn, extraSkipNodes); };
    auto applyFusedRingResultStereo = [&](const RingSystemNameResult &res, const std::set<int> &handledS, const std::set<std::pair<int, int>> &handledB, const QString &esterPfx, QString &outName, QString &outErr) -> bool { return iupacApplyFusedRingResultStereo(env, FusedResultStereoQuery{res, handledS, handledB, esterPfx, outName, outErr}); };
    auto tryNameSubstitutedRetainedSystem = [&](bool allowAllC, bool checkPref, const std::vector<std::set<int>> *overrideR = nullptr) -> std::optional<IupacResult> { return iupacTryNameSubstitutedRetainedSystem(env, RetainedSubSystemQuery{allowAllC, checkPref, overrideR}); };
    auto tryAssemblePolycyclicVonBaeyerParent = [&](const std::set<int> &rUnion, const std::vector<std::pair<int, QString>> &extraSubs, const std::set<int> &extraSkip, IupacResult &outRes, bool allowGen = false, const std::set<int> &extraS = {}, const std::set<std::pair<int, int>> &extraB = {}) -> bool { return iupacTryAssemblePolycyclicVonBaeyerParent(env, VonBaeyerAssembleQuery{rUnion, extraSubs, extraSkip, outRes, allowGen, false, extraS, extraB}); };
    bool matched = true;
    IupacResult outRes = [&](bool &didMatch) -> IupacResult {
        int sssrIter = indigoIterateSSSR(mol);
        bool &allDisjoint = ws.allDisjoint; allDisjoint = true;
        std::vector<std::set<int>> &sssrRings = ws.sssrRings; sssrRings.clear();
        if (sssrIter >= 0) {
            int subMol = 0;
            while ((subMol = indigoNext(sssrIter)) != 0) {
                std::set<int> rAtoms;
                int ringAtomIter = indigoIterateAtoms(subMol);
                if (ringAtomIter >= 0) {
                    int ringAtomHandle = 0;
                    while ((ringAtomHandle = indigoNext(ringAtomIter)) != 0) {
                        rAtoms.insert(indigoIndex(ringAtomHandle));
                        indigoFree(ringAtomHandle);
                    }
                    indigoFree(ringAtomIter);
                }
                sssrRings.push_back(rAtoms);
                indigoFree(subMol);
            }
            indigoFree(sssrIter);
            for (size_t i = 0; i < sssrRings.size() && allDisjoint; ++i) {
                for (size_t j = i + 1; j < sssrRings.size(); ++j) {
                    for (int a : sssrRings[i]) {
                        if (sssrRings[j].count(a)) {
                            allDisjoint = false;
                            break;
                        }
                    }
                    if (!allDisjoint) break;
                }
            }
        } else {
            allDisjoint = false;
        }

        if (!allDisjoint) {
            int N = sssrRings.size();
            std::vector<std::vector<int>> shared(N, std::vector<int>(N, 0));
            std::vector<std::vector<std::vector<int>>> sharedNodesPairs(N, std::vector<std::vector<int>>(N));
            for (int i = 0; i < N; ++i) {
                for (int j = i + 1; j < N; ++j) {
                    for (int a : sssrRings[i]) {
                        if (sssrRings[j].count(a)) {
                            if (indigoToGraphIdx.count(a)) {
                                sharedNodesPairs[i][j].push_back(indigoToGraphIdx.at(a));
                                sharedNodesPairs[j][i].push_back(indigoToGraphIdx.at(a));
                            }
                        }
                    }
                    shared[i][j] = shared[j][i] = sharedNodesPairs[i][j].size();
                }
            }

            std::vector<int> degree(N, 0);
            bool validFusion = true;
            for (int i = 0; i < N; ++i) {
                for (int j = 0; j < N; ++j) {
                    if (shared[i][j] == 2) degree[i]++;
                    else if (shared[i][j] != 0) validFusion = false;
                }
            }

            int ends = 0, centers = 0;
            bool hasBranching = false;
            for (int i = 0; i < N; ++i) {
                if (degree[i] == 1) ends++;
                else if (degree[i] == 2) centers++;
                else if (degree[i] > 2) hasBranching = true;
            }

            if (auto resRetained = tryNameSubstitutedRetainedSystem(true, true)) {
                return *resRetained;
            }

            bool hasExoSub = (allSSSRNodes.size() != g.nodes.size());
            bool hasSaturatedCarbon = false;
            for (int n : allSSSRNodes) {
                if (g.nodes[n].atomicNumber == 6) {
                    int doubleOrAromCount = 0;
                    for (int order : g.nodes[n].bondOrders) {
                        if (order >= 2) doubleOrAromCount++;
                    }
                    if (doubleOrAromCount == 0) {
                        hasSaturatedCarbon = true;
                        break;
                    }
                }
            }

            if (!hasExoSub && !hasSaturatedCarbon) {
                FusedRingSystemInput fusionInput = detectFusedRingDirections(mol);
                ComponentTree fusionTree = decomposeComponentTree(g, allSSSRRings, fusionInput, mol);
                bool hasMergedBenzo = false;
                bool hasRetainedBenzoheterocycle = false;
                bool hasMultiRingBridge = false;
                int parentCount = 0;
                QString parentName;
                if (fusionTree.parentIndex >= 0 && fusionTree.parentIndex < static_cast<int>(fusionTree.components.size())) {
                    parentName = fusionTree.components[fusionTree.parentIndex].name;
                }
                for (const auto &c : fusionTree.components) {
                    if (c.isMergedBenzoheterocycle) hasMergedBenzo = true;
                    if (c.order >= 1 && c.ringCount >= 2) hasMultiRingBridge = true;
                    if (c.name.contains("benzo") && c.seniorityRank < 100) hasRetainedBenzoheterocycle = true;
                    if (!parentName.isEmpty() && c.name == parentName) parentCount++;
                }
                bool isMultiParentBridge = (hasMultiRingBridge && parentCount >= 2 &&
                                            fusionTree.parentIndex >= 0 &&
                                            fusionTree.components[fusionTree.parentIndex].ringCount == 1);
                bool isNonRetainedCarbocycle = (N >= 4 && !hasBranching && ends == 2 && centers == N - 2);
                if (isNonRetainedCarbocycle) {
                    for (int node = 0; node < static_cast<int>(g.nodes.size()); ++node) {
                        if (g.nodes[node].atomicNumber != 6) { isNonRetainedCarbocycle = false; break; }
                    }
                }
                if (fusionTree.valid && !hitsFr32Limitation(fusionTree) &&
                    ((fusionTree.components.size() >= 2 &&
                      (hasMergedBenzo || hasRetainedBenzoheterocycle || isMultiParentBridge || isNonRetainedCarbocycle)) ||
                     (isNonRetainedCarbocycle && fusionTree.components.size() == 1))) {
                    QString name = constructFusionName(fusionTree, g, mol);
                    if (!name.isEmpty()) {
                        return {true, name, "", NamingStatus::SystematicIupacName};
                    }
                }
            }

            bool linearChainApplies = false;
            std::vector<RingSystemNameResult> chainResults;
            std::set<int> fusedHandledStereo;
            std::set<std::pair<int, int>> fusedHandledBonds;
            if (validFusion && ends == 2 && centers == N - 2) {
                chainResults = nameLinearChainFusion({g, mol, indigoToGraphIdx, ringCount, -1, nullptr, {}, nullptr, false, &fusedHandledStereo, &fusedHandledBonds});
                linearChainApplies = !chainResults.empty() && chainResults[0].error != "Linear chain: no match";
            }
            if (linearChainApplies) {
                if (!chainResults[0].success) {
                    if (chainResults[0].error == "Substituents on fused ring systems named via this mechanism are not yet supported.") {
                        std::set<int> ringNodeSet;
                        for (const auto &ring : sssrRings) {
                            for (int idx : ring) {
                                if (indigoToGraphIdx.count(idx)) {
                                    ringNodeSet.insert(indigoToGraphIdx.at(idx));
                                }
                            }
                        }
                        FunctionalGroupClassification fgc = iupacClassifyFunctionalGroupsImpl(ClassifyFGQuery{env.g, env.mol, ringNodeSet, env.allSSSRRings, env.fg});
                        if (fgc.hasEarlyResult) return fgc.earlyResult;
                        ParentChoice pChoice = selectSeniorParent(g, ringNodeSet, allSSSRRings, fgc);
                        if (pChoice.kind == SeniorParentKind::CHAIN_PARENT) {
                            QString chainName = tryChainParentWithRingAndNSub(ringNodeSet, fgc);
                            if (!chainName.isEmpty()) {
                                return {true, chainName, ""};
                            }
                        } else {
                            PreparedFusedContext prep = prepareFusedParentContext(ringNodeSet, fgc);
                            if (prep.supported && (!prep.ctx.suffixWord.isEmpty() || !prep.ctx.nSubFragments.empty() || !prep.extraSubs.empty())) {
                                std::set<int> rHS;
                                std::set<std::pair<int, int>> rHB;
                                auto retryResults = nameLinearChainFusion({g, mol, indigoToGraphIdx, ringCount, -1, nullptr, prep.extraSubs, &prep.ctx, false, &rHS, &rHB});
                                if (!retryResults.empty() && retryResults[0].success) {
                                    rHS.insert(prep.handledStereoIds.begin(), prep.handledStereoIds.end());
                                    rHB.insert(prep.handledBonds.begin(), prep.handledBonds.end());
                                    QString finalNm, stereoErr;
                                    if (!applyFusedRingResultStereo(retryResults[0], rHS, rHB, iupacResolveFusedEsterPrefix(prep.ctx, retryResults[0].locantMap), finalNm, stereoErr)) {
                                        return {false, "", stereoErr};
                                    }
                                    return {true, finalNm, ""};
                                }
                            }
                        }
                    }
                    if (chainResults[0].error != "All-carbon fused ring systems (e.g. anthracene, phenanthrene, benzo[c]cycloheptatriene) have mandatory Blue Book retained names; systematic fusion nomenclature via this mechanism is not applicable.") {
                        IupacResult polyRes;
                        if (tryAssemblePolycyclicVonBaeyerParent(allSSSRNodes, {}, {}, polyRes, countRingHeteroatoms(g, allSSSRNodes) >= 2)) {
                            return polyRes;
                        }
                    }
                    return {false, "", chainResults[0].error};
                }
                QString finalNm, stereoErr;
                if (!applyFusedRingResultStereo(chainResults[0], fusedHandledStereo, fusedHandledBonds, QString(), finalNm, stereoErr)) {
                    return {false, "", stereoErr};
                }
                return {true, finalNm, ""};
            }
            bool branchingApplies = false;
            std::vector<RingSystemNameResult> branchResults;
            std::set<int> branchHandledStereo;
            std::set<std::pair<int, int>> branchHandledBonds;
            if (validFusion && hasBranching) {
                branchResults = nameBranchingFusion({g, mol, indigoToGraphIdx, ringCount, -1, nullptr, {}, nullptr, false, &branchHandledStereo, &branchHandledBonds});
                branchingApplies = !branchResults.empty() && branchResults[0].error != "Branching fusion: no match";
            }
            if (branchingApplies) {
                if (!branchResults[0].success) {
                    if (branchResults[0].error == "Substituents on branching fused ring systems are not yet supported.") {
                        std::set<int> ringNodeSet;
                        for (const auto &ring : sssrRings) {
                            for (int idx : ring) {
                                if (indigoToGraphIdx.count(idx)) {
                                    ringNodeSet.insert(indigoToGraphIdx.at(idx));
                                }
                            }
                        }
                        FunctionalGroupClassification fgc = iupacClassifyFunctionalGroupsImpl(ClassifyFGQuery{env.g, env.mol, ringNodeSet, env.allSSSRRings, env.fg});
                        if (fgc.hasEarlyResult) return fgc.earlyResult;
                        ParentChoice pChoice = selectSeniorParent(g, ringNodeSet, allSSSRRings, fgc);
                        if (pChoice.kind == SeniorParentKind::CHAIN_PARENT) {
                            QString chainName = tryChainParentWithRingAndNSub(ringNodeSet, fgc);
                            if (!chainName.isEmpty()) {
                                return {true, chainName, ""};
                            }
                        } else {
                            PreparedFusedContext prep = prepareFusedParentContext(ringNodeSet, fgc);
                            if (prep.supported && (!prep.ctx.suffixWord.isEmpty() || !prep.ctx.nSubFragments.empty() || !prep.extraSubs.empty())) {
                                std::set<int> rHS;
                                std::set<std::pair<int, int>> rHB;
                                auto retryResults = nameBranchingFusion({g, mol, indigoToGraphIdx, ringCount, -1, nullptr, prep.extraSubs, &prep.ctx, false, &rHS, &rHB});
                                if (!retryResults.empty() && retryResults[0].success) {
                                    rHS.insert(prep.handledStereoIds.begin(), prep.handledStereoIds.end());
                                    rHB.insert(prep.handledBonds.begin(), prep.handledBonds.end());
                                    QString finalNm, stereoErr;
                                    if (!applyFusedRingResultStereo(retryResults[0], rHS, rHB, iupacResolveFusedEsterPrefix(prep.ctx, retryResults[0].locantMap), finalNm, stereoErr)) {
                                        return {false, "", stereoErr};
                                    }
                                    return {true, finalNm, ""};
                                }
                            }
                        }
                    }
                    if (branchResults[0].error != "This all-carbocyclic branching ring system may require a retained name not yet recognized by this mechanism.") {
                        IupacResult polyRes;
                        if (tryAssemblePolycyclicVonBaeyerParent(allSSSRNodes, {}, {}, polyRes, countRingHeteroatoms(g, allSSSRNodes) >= 2)) {
                            return polyRes;
                        }
                    }
                    return {false, "", branchResults[0].error};
                }
                QString finalNm, stereoErr;
                if (!applyFusedRingResultStereo(branchResults[0], branchHandledStereo, branchHandledBonds, QString(), finalNm, stereoErr)) {
                    return {false, "", stereoErr};
                }
                return {true, finalNm, ""};
            }
        }
        didMatch = false;
        return {};
    }(matched);
    if (matched) return outRes;
    return std::nullopt;
}

} // namespace iupac_core
