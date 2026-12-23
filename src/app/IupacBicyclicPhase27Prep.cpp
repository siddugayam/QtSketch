#include "IupacCoreInternal.h"
#include "indigo.h"
#include "NameAssembly.h"
#include <algorithm>

namespace iupac_core {

void iupacPrepareBicyclicPhase27(const FusedRuntimeEnv &env, int ringCount, BicyclicPhase27State &st) {
    int mol = env.mol;
    const std::map<int, int> &indigoToGraphIdx = env.indigoToGraphIdx;
    const Graph &g = env.g;
    const std::map<int, QChar> &stereoByGraphId = env.stereoByGraphId;
    const std::function<void()> &ensureStereo = env.ensureStereo;
    const std::function<const std::map<std::pair<int, int>, QChar> &()> &computeGraphBondCIP = env.computeGraphBondCIP;
    const std::set<int> &allSSSRNodes = env.allSSSRNodes;
    const std::vector<std::set<int>> &allSSSRRings = env.allSSSRRings;
    const std::map<int, std::vector<int>> &carbonAzide = env.fg.carbonAzide;
    if (ringCount == 2) {
        int sssrIter = indigoIterateSSSR(mol);
        if (sssrIter >= 0) {
            std::vector<std::set<int>> sssrRings;
            bool iterOk = true;
            int subMol = 0;
            while ((subMol = indigoNext(sssrIter)) > 0) {
                std::set<int> rAtoms;
                int ringAtomIter = indigoIterateAtoms(subMol);
                if (ringAtomIter >= 0) {
                    int ringAtomHandle = 0;
                    while ((ringAtomHandle = indigoNext(ringAtomIter)) > 0) {
                        rAtoms.insert(indigoIndex(ringAtomHandle));
                        indigoFree(ringAtomHandle);
                    }
                    if (ringAtomHandle < 0) iterOk = false;
                    indigoFree(ringAtomIter);
                } else {
                    iterOk = false;
                }
                sssrRings.push_back(rAtoms);
                indigoFree(subMol);
                if (!iterOk) break;
            }
            if (subMol < 0) iterOk = false;
            indigoFree(sssrIter);

            if (iterOk && sssrRings.size() == 2) {
                st.active = true;
                std::set<int> &ringUnionNodes = st.ringUnionNodes;
                for (const auto &r : sssrRings) {
                    for (int idx : r) {
                        if (indigoToGraphIdx.count(idx)) {
                            ringUnionNodes.insert(indigoToGraphIdx.at(idx));
                        }
                    }
                }

                bool &validPreconditions = st.validPreconditions;

                for (int n : ringUnionNodes) {
                    if (g.nodes[n].atomicNumber != 6 && hwSeniorityRank(g.nodes[n].atomicNumber) == 99) { validPreconditions = false; break; }
                }

                Graph &gBicycKek = st.gBicycKek;
                bool &useBenzoSmallKekule = st.useBenzoSmallKekule;
                if (validPreconditions && ((sssrRings[0].size() == 6 && (sssrRings[1].size() == 3 || sssrRings[1].size() == 4)) ||
                                           (sssrRings[1].size() == 6 && (sssrRings[0].size() == 3 || sssrRings[0].size() == 4)))) {
                    bool allC = true;
                    for (int n : ringUnionNodes) if (g.nodes[n].atomicNumber != 6) { allC = false; break; }
                    if (allC) {
                        std::set<int> r1G, r2G;
                        for (int idx : sssrRings[0]) if (indigoToGraphIdx.count(idx)) r1G.insert(indigoToGraphIdx.at(idx));
                        for (int idx : sssrRings[1]) if (indigoToGraphIdx.count(idx)) r2G.insert(indigoToGraphIdx.at(idx));
                        const std::set<int> &sixNodes = (r1G.size() == 6) ? r1G : r2G;
                        const std::set<int> &smallNodes = (r1G.size() == 6) ? r2G : r1G;
                        std::vector<int> sharedBH;
                        for (int n : sixNodes) if (smallNodes.count(n)) sharedBH.push_back(n);
                        if (sharedBH.size() == 2) {
                            int bhA = sharedBH[0], bhB = sharedBH[1];
                            bool bhBonded = false;
                            for (int nei : g.nodes[bhA].neighbors) if (nei == bhB) { bhBonded = true; break; }
                            bool sixAllArom = true, smallNonArom = true;
                            for (const auto &gb : g.bonds) {
                                if (sixNodes.count(gb.u) && sixNodes.count(gb.v)) {
                                    if (gb.order != 4) sixAllArom = false;
                                } else if (smallNodes.count(gb.u) && smallNodes.count(gb.v)) {
                                    if (gb.order != 1 && gb.order != 2) smallNonArom = false;
                                }
                            }
                            if (bhBonded && sixAllArom && smallNonArom) {
                                std::vector<int> cycle6 = {bhA, bhB};
                                int prev = bhA, cur = bhB;
                                while (cycle6.size() < 6) {
                                    int nxt = -1;
                                    for (int nei : g.nodes[cur].neighbors) {
                                        if (sixNodes.count(nei) && nei != prev) { nxt = nei; break; }
                                    }
                                    if (nxt == -1) break;
                                    cycle6.push_back(nxt);
                                    prev = cur; cur = nxt;
                                }
                                bool closed = (cycle6.size() == 6);
                                if (closed) {
                                    bool back = false;
                                    for (int nei : g.nodes[cycle6.back()].neighbors) if (nei == bhA) { back = true; break; }
                                    closed = back;
                                }
                                if (closed) {
                                    gBicycKek = g;
                                    auto setKekOrder = [&](int u, int v, int ord) {
                                        for (auto &gb : gBicycKek.bonds) {
                                            if ((gb.u == u && gb.v == v) || (gb.u == v && gb.v == u)) gb.order = ord;
                                        }
                                        for (size_t k = 0; k < gBicycKek.nodes[u].neighbors.size(); ++k) {
                                            if (gBicycKek.nodes[u].neighbors[k] == v) gBicycKek.nodes[u].bondOrders[k] = ord;
                                        }
                                        for (size_t k = 0; k < gBicycKek.nodes[v].neighbors.size(); ++k) {
                                            if (gBicycKek.nodes[v].neighbors[k] == u) gBicycKek.nodes[v].bondOrders[k] = ord;
                                        }
                                    };
                                    for (int k = 0; k < 6; ++k) {
                                        setKekOrder(cycle6[k], cycle6[(k + 1) % 6], (k % 2 == 0) ? 1 : 2);
                                    }
                                    useBenzoSmallKekule = true;
                                }
                            }
                        }
                    }
                }
                const Graph &bg = useBenzoSmallKekule ? gBicycKek : g;

                if (validPreconditions) {
                    for (const auto &gb : bg.bonds) {
                        if (ringUnionNodes.count(gb.u) && ringUnionNodes.count(gb.v) && gb.order != 1 && gb.order != 2 && gb.order != 3) {
                            validPreconditions = false; break;
                        }
                    }
                }

                bool &bicyclicSkeletonValid = st.bicyclicSkeletonValid; bicyclicSkeletonValid = validPreconditions;
                bool bicycloHasHet = false;
                for (int n : ringUnionNodes) {
                    if (g.nodes[n].atomicNumber != 6) { bicycloHasHet = true; break; }
                }
                if (bicyclicSkeletonValid) {
                    BicyclicEvalResult evalCheck = evaluateBicyclicSystem(bg, ringUnionNodes, {});
                    if (!evalCheck.valid) {
                        bicyclicSkeletonValid = false;
                    } else if (evalCheck.lengths.size() == 3 && evalCheck.lengths[2] == 0 && !useBenzoSmallKekule) {
                        st.allowSmall4RingAlkene = (bicycloHasHet && evalCheck.lengths[1] == 2 && evalCheck.lengths[0] <= 4);
                        for (const auto &gb : bg.bonds) {
                            if (ringUnionNodes.count(gb.u) && ringUnionNodes.count(gb.v) && gb.order != 1 &&
                                (!st.allowSmall4RingAlkene || gb.order != 2)) {
                                bicyclicSkeletonValid = false;
                                break;
                            }
                        }
                    }
                }

                std::set<int> &handledBicycBranchStereo = st.handledBicycBranchStereo;
                std::set<std::pair<int, int>> &handledBicycBranchBonds = st.handledBicycBranchBonds;

                if (bicyclicSkeletonValid) {
                    GroupType &winningType = st.winningType;
                    std::set<int> &principalExocyclicAtoms = st.principalExocyclicAtoms;
                    auto myGroupRank = [](GroupType gt) -> int {
                        if (gt == GroupType::ACID) return 1;
                        if (gt == GroupType::AMIDE) return 2;
                        if (gt == GroupType::THIOAMIDE) return 3;
                        if (gt == GroupType::HYDRAZIDE) return 4;
                        if (gt == GroupType::AMIDINE) return 5;
                        if (gt == GroupType::NITRILE) return 6;
                        if (gt == GroupType::ALDEHYDE) return 7;
                        if (gt == GroupType::THIAL) return 8;
                        if (gt == GroupType::KETONE) return 9;
                        if (gt == GroupType::THIONE) return 10;
                        if (gt == GroupType::ALCOHOL) return 11;
                        if (gt == GroupType::THIOL) return 12;
                        if (gt == GroupType::AMINE) return 13;
                        if (gt == GroupType::IMINE) return 14;
                        return 99;
                    };

                    struct DetectedGroup {
                        GroupType type;
                        int ringNode;
                        int exocyclicNode;
                        int groupCarbon;
                    };
                    std::vector<DetectedGroup> detectedGroups;

                    for (int rIdx : ringUnionNodes) {
                        for (size_t j = 0; j < g.nodes[rIdx].neighbors.size(); ++j) {
                            int nei = g.nodes[rIdx].neighbors[j];
                            if (ringUnionNodes.count(nei)) continue;
                            int order = g.nodes[rIdx].bondOrders[j];
                            int z = g.nodes[nei].atomicNumber;

                            if (z == 8) {
                                if (order == 2) {
                                    detectedGroups.push_back({GroupType::KETONE, rIdx, nei, rIdx});
                                } else if (order == 1 && (g.nodes[nei].totalH >= 1 || g.nodes[nei].neighbors.size() == 1)) {
                                    detectedGroups.push_back({GroupType::ALCOHOL, rIdx, nei, rIdx});
                                }
                            } else if (z == 7) {
                                if (order == 1) {
                                    bool isNitroIsoOrAzide = false;
                                    if (carbonAzide.count(rIdx) && std::find(carbonAzide.at(rIdx).begin(), carbonAzide.at(rIdx).end(), nei) != carbonAzide.at(rIdx).end()) isNitroIsoOrAzide = true;
                                    if (isIsocyanateNitrogen(nei, rIdx, g)) isNitroIsoOrAzide = true;
                                    if (isNitroNitrogen(nei, rIdx, g)) isNitroIsoOrAzide = true;
                                    if (isNitrosoNitrogen(nei, rIdx, g)) isNitroIsoOrAzide = true;
                                    auto azoName = tryNameAzoCompound(rIdx, nei, g, allSSSRRings, mol);
                                    if (azoName.has_value()) {
                                        if (!azoName->isEmpty()) { st.earlyResult = IupacResult{true, *azoName, ""}; return; }
                                        else { st.earlyResult = IupacResult{false, "", "Could not generate names for both sides of the azo group, or a competing principal group elsewhere in the molecule is not supported alongside azo naming."}; return; }
                                    }
                                    auto nitrosoName = tryNameNitrosamine(rIdx, nei, g, allSSSRRings, mol);
                                    if (nitrosoName.has_value()) {
                                        if (!nitrosoName->isEmpty()) { st.earlyResult = IupacResult{true, *nitrosoName, ""}; return; }
                                        else { st.earlyResult = IupacResult{false, "", "Could not generate names for all sides of the nitrosamine, or a competing principal group elsewhere in the molecule is not supported alongside nitrosamine naming."}; return; }
                                    }
                                    if (!isNitroIsoOrAzide && !isAzoNitrogen(nei, rIdx, g) && !isTriazenylNitrogen(nei, rIdx, g)) {
                                        detectedGroups.push_back({GroupType::AMINE, rIdx, nei, rIdx});
                                    }
                                } else if (order == 2 && (g.nodes[nei].totalH >= 1 || g.nodes[nei].neighbors.size() == 1)) {
                                    detectedGroups.push_back({GroupType::IMINE, rIdx, nei, rIdx});
                                }
                            } else if (z == 16) {
                                if (order == 2) {
                                    detectedGroups.push_back({GroupType::THIONE, rIdx, nei, rIdx});
                                } else if (order == 1 && (g.nodes[nei].totalH >= 1 || g.nodes[nei].neighbors.size() == 1)) {
                                    detectedGroups.push_back({GroupType::THIOL, rIdx, nei, rIdx});
                                }
                            } else if (z == 6 && order == 1) {
                                int otherC = 0;
                                for (int n2 : g.nodes[nei].neighbors) {
                                    if (g.nodes[n2].atomicNumber == 6 && n2 != rIdx) otherC++;
                                }
                                if (otherC == 0) {
                                    bool hasDblO = false, hasSglO_OH = false, hasSglN = false, hasDblS = false, hasTrpN = false, hasDblN = false;
                                    for (size_t k = 0; k < g.nodes[nei].neighbors.size(); ++k) {
                                        int n2 = g.nodes[nei].neighbors[k];
                                        if (n2 == rIdx) continue;
                                        int o2 = g.nodes[nei].bondOrders[k];
                                        int z2 = g.nodes[n2].atomicNumber;
                                        if (z2 == 8 && o2 == 2) hasDblO = true;
                                        if (z2 == 16 && o2 == 2) hasDblS = true;
                                        if (z2 == 8 && o2 == 1 && (g.nodes[n2].totalH >= 1 || g.nodes[n2].neighbors.size() == 1)) hasSglO_OH = true;
                                        if (z2 == 7 && o2 == 1) hasSglN = true;
                                        if (z2 == 7 && o2 == 2) hasDblN = true;
                                        if (z2 == 7 && o2 == 3) hasTrpN = true;
                                    }
                                    if (hasDblO && hasSglO_OH) {
                                        detectedGroups.push_back({GroupType::ACID, rIdx, nei, nei});
                                    } else if (hasDblO && hasSglN) {
                                        bool isHydrazide = false;
                                        for (size_t k = 0; k < g.nodes[nei].neighbors.size(); ++k) {
                                            int n2 = g.nodes[nei].neighbors[k];
                                            if (n2 == rIdx) continue;
                                            if (g.nodes[n2].atomicNumber == 7 && g.nodes[nei].bondOrders[k] == 1) {
                                                for (size_t m = 0; m < g.nodes[n2].neighbors.size(); ++m) {
                                                    int n3 = g.nodes[n2].neighbors[m];
                                                    if (n3 != nei && g.nodes[n3].atomicNumber == 7 && g.nodes[n2].bondOrders[m] == 1 && !allSSSRNodes.count(n3)) {
                                                        isHydrazide = true;
                                                        break;
                                                    }
                                                }
                                            }
                                        }
                                        detectedGroups.push_back({isHydrazide ? GroupType::HYDRAZIDE : GroupType::AMIDE, rIdx, nei, nei});
                                    } else if (hasDblS && hasSglN) {
                                        detectedGroups.push_back({GroupType::THIOAMIDE, rIdx, nei, nei});
                                    } else if (hasDblN && hasSglN) {
                                        detectedGroups.push_back({GroupType::AMIDINE, rIdx, nei, nei});
                                    } else if (hasTrpN) {
                                        detectedGroups.push_back({GroupType::NITRILE, rIdx, nei, nei});
                                    } else if (hasDblO && (g.nodes[nei].totalH >= 1 || g.nodes[nei].neighbors.size() <= 2)) {
                                        detectedGroups.push_back({GroupType::ALDEHYDE, rIdx, nei, nei});
                                    }
                                }
                            }
                        }
                    }

                    for (const auto &dg : detectedGroups) {
                        if (winningType == GroupType::NONE || myGroupRank(dg.type) < myGroupRank(winningType)) {
                            winningType = dg.type;
                        }
                    }

                    if (winningType != GroupType::NONE) {
                        std::set<int> &principalRingAtoms = st.principalRingAtoms;
                        std::set<int> &principalGroupCarbons = st.principalGroupCarbons;
                        for (const auto &dg : detectedGroups) {
                            if (dg.type == winningType) {
                                principalRingAtoms.insert(dg.ringNode);
                                principalExocyclicAtoms.insert(dg.exocyclicNode);
                                principalGroupCarbons.insert(dg.groupCarbon);
                            }
                        }
                    }

                    if (validPreconditions) {
                        std::vector<std::pair<int, QString>> &ringSubstituents = st.ringSubstituents;
                        std::map<std::pair<int, int>, QChar> &bicycBondCIP = st.bicycBondCIP;
                        bool bicycSeniorChecked = false;
                        bool bicycChainWins = false;
                        ensureStereo();
                        bicycBondCIP = computeGraphBondCIP();
                        for (int n : ringUnionNodes) {
                            for (size_t j = 0; j < g.nodes[n].neighbors.size(); ++j) {
                                int nei = g.nodes[n].neighbors[j];
                                if (ringUnionNodes.count(nei)) continue;
                                if (principalExocyclicAtoms.count(nei)) continue;
                                QString subName;
                                if (g.nodes[n].bondOrders[j] == 2 && g.nodes[nei].atomicNumber == 8 &&
                                    g.nodes[nei].neighbors.size() == 1) {
                                    subName = "oxo";
                                } else if (g.nodes[n].bondOrders[j] == 2 && g.nodes[nei].atomicNumber == 16 &&
                                           g.nodes[nei].neighbors.size() == 1) {
                                    subName = "sulfanylidene";
                                } else {
                                    if (!iupacBranchHasStereoOrCIP(BranchStereoCheckQuery{g, nei, n, ringUnionNodes, stereoByGraphId, bicycBondCIP})) {
                                        subName = simpleRingSubstituentName(g, n, nei, ringUnionNodes, mol);
                                    }
                                    if (subName.isEmpty()) {
                                        if (!bicycSeniorChecked) {
                                            bicycSeniorChecked = true;
                                            FunctionalGroupClassification fgcB = iupacClassifyFunctionalGroupsImpl(ClassifyFGQuery{env.g, env.mol, ringUnionNodes, env.allSSSRRings, env.fg});
                                            if (fgcB.hasEarlyResult ||
                                                selectSeniorParent(g, ringUnionNodes, allSSSRRings, fgcB, true).kind == SeniorParentKind::CHAIN_PARENT) {
                                                bicycChainWins = true;
                                            }
                                        }
                                        if (!bicycChainWins) {
                                            bool allowSubGroup = (winningType != GroupType::NONE &&
                                                                  groupSeniorityRank(winningType) < groupSeniorityRank(GroupType::KETONE));
                                            subName = iupacNameFusedRingSubstituentImpl(FusedRingSubQuery{g, n, nei, ringUnionNodes, allSSSRRings, mol, allowSubGroup,
                                                                               stereoByGraphId, &handledBicycBranchStereo,
                                                                               bicycBondCIP, &handledBicycBranchBonds});
                                            if (subName.isEmpty()) {
                                                subName = nameBranchGraph({g, nei, n, allSSSRRings, ringUnionNodes,
                                                                          stereoByGraphId, &handledBicycBranchStereo,
                                                                          mol, bicycBondCIP, &handledBicycBranchBonds});
                                                if (!subName.isEmpty() && iupacBranchHasStereoOrCIP(BranchStereoCheckQuery{g, nei, n, ringUnionNodes, stereoByGraphId, bicycBondCIP,
                                                                                                &handledBicycBranchStereo, &handledBicycBranchBonds})) {
                                                    subName = spliceAcyclicBranchStereo({subName, g, nei, n, allSSSRRings, stereoByGraphId,
                                                                                        &handledBicycBranchStereo, bicycBondCIP, &handledBicycBranchBonds});
                                                }
                                            }
                                        }
                                    }
                                }
                                if (subName.isEmpty()) { validPreconditions = false; break; }
                                if (subName.startsWith("(") && subName.endsWith(")")) {
                                    QString inner = subName.mid(1, subName.length() - 2);
                                    if (!inner.isEmpty() && !inner[0].isDigit() && !inner.contains("oxo") &&
                                        !inner.contains('(') && !inner.contains('[') && !inner.contains('{')) subName = inner;
                                }
                                ringSubstituents.push_back({n, subName});
                            }
                            if (!validPreconditions) break;
                        }
                        if (validPreconditions) {
                            for (const auto &kv : bicycBondCIP) {
                                if ((!ringUnionNodes.count(kv.first.first) || !ringUnionNodes.count(kv.first.second)) &&
                                    !handledBicycBranchBonds.count(kv.first)) {
                                    validPreconditions = false;
                                    break;
                                }
                            }
                        }
                    }
                }
            }
        }
    }
}

} // namespace iupac_core
