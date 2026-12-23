#include "IupacCoreInternal.h"
#include "indigo.h"
#include "NameAssembly.h"
#include <algorithm>

namespace iupac_core {

std::optional<IupacResult> iupacTryNamePhase28SpiroAndEpoxyNaphthalene(const FusedRuntimeEnv &env, int ringCount) {
    int mol = env.mol;
    const std::map<int, int> &indigoToGraphIdx = env.indigoToGraphIdx;
    const Graph &g = env.g;
    const std::vector<std::set<int>> &allSSSRRings = env.allSSSRRings;
    auto tryAssembleTwoRingSpiroParent = [&](const std::set<int> &r1, const std::set<int> &r2, const std::vector<std::pair<int, QString>> &extraSubs, const std::set<int> &extraSkip, IupacResult &outRes, const std::set<int> &extraS = {}, const std::set<std::pair<int, int>> &extraB = {}) -> bool { return iupacTryAssembleTwoRingSpiroParent(env, TwoRingSpiroQuery{r1, r2, extraSubs, extraSkip, outRes, extraS, extraB}); };
    bool matched = true;
    IupacResult outRes = [&](bool &didMatch) -> IupacResult {
    if (ringCount == 2) {
        int sssrIter = indigoIterateSSSR(mol);
        if (sssrIter >= 0) {
            std::vector<std::set<int>> sssrRings;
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

            if (sssrRings.size() == 2) {
                std::set<int> ring1Nodes, ring2Nodes;
                for (int idx : sssrRings[0]) {
                    if (indigoToGraphIdx.count(idx)) ring1Nodes.insert(indigoToGraphIdx.at(idx));
                }
                for (int idx : sssrRings[1]) {
                    if (indigoToGraphIdx.count(idx)) ring2Nodes.insert(indigoToGraphIdx.at(idx));
                }

                IupacResult spiroRes28;
                if (tryAssembleTwoRingSpiroParent(ring1Nodes, ring2Nodes, {}, {}, spiroRes28)) {
                    return spiroRes28;
                }
            }
        }
    }

    if (allSSSRRings.size() == 3 && !molHasStereoOrCisTrans(mol)) {
        int sixRing = -1;
        int bridgeRing1 = -1;
        int bridgeRing2 = -1;
        
        int numSix = 0, numFive = 0;
        for (int i = 0; i < 3; ++i) {
            if (allSSSRRings[i].size() == 6) numSix++;
            else if (allSSSRRings[i].size() == 5) numFive++;
        }
        
        if (numSix == 1 && numFive == 2) {
            for (int i = 0; i < 3; ++i) {
                if (allSSSRRings[i].size() == 6) sixRing = i;
                else if (bridgeRing1 == -1) bridgeRing1 = i;
                else bridgeRing2 = i;
            }
        } else if (numSix == 3) {
            for (int i = 0; i < 3; ++i) {
                for (int j = i + 1; j < 3; ++j) {
                    int shared = 0;
                    for (int n : allSSSRRings[i]) if (allSSSRRings[j].count(n)) shared++;
                    if (shared == 4) {
                        bridgeRing1 = i;
                        bridgeRing2 = j;
                        sixRing = 3 - i - j;
                    }
                }
            }
        }
        
        if (sixRing >= 0 && bridgeRing1 != -1 && bridgeRing2 != -1) {
            std::vector<int> sharedBetweenBridgeRings;
            for (int n : allSSSRRings[bridgeRing1]) if (allSSSRRings[bridgeRing2].count(n)) sharedBetweenBridgeRings.push_back(n);
            
            if (sharedBetweenBridgeRings.size() == 3 || sharedBetweenBridgeRings.size() == 4) {
                std::vector<int> bridgeAtoms;
                std::vector<int> bridgeheads;
                QString bridgePrefix;
                for (int n : sharedBetweenBridgeRings) {
                    if (g.nodes[n].atomicNumber == 8) {
                        bridgeAtoms.push_back(n);
                        bridgePrefix = "epoxy";
                    } else if (g.nodes[n].atomicNumber == 6 && g.nodes[n].totalH == 2 && g.nodes[n].neighbors.size() == 2) {
                        bridgeAtoms.push_back(n);
                    } else {
                        bridgeheads.push_back(n);
                    }
                }
                
                if (bridgePrefix.isEmpty() && bridgeAtoms.size() > 0) {
                    if (bridgeAtoms.size() == 1) bridgePrefix = "methano";
                    else if (bridgeAtoms.size() == 2) bridgePrefix = "ethano";
                }
                
                if (!bridgePrefix.isEmpty() && bridgeheads.size() == 2 && bridgeAtoms.size() == (sharedBetweenBridgeRings.size() - 2)) {
                    bool validBridge = false;
                    if (bridgeAtoms.size() == 1) {
                        int b = bridgeAtoms[0];
                        if (g.nodes[b].neighbors.size() == 2) {
                            int n1 = g.nodes[b].neighbors[0];
                            int n2 = g.nodes[b].neighbors[1];
                            if ((n1 == bridgeheads[0] && n2 == bridgeheads[1]) || (n1 == bridgeheads[1] && n2 == bridgeheads[0])) {
                                validBridge = true;
                            }
                        }
                    } else if (bridgeAtoms.size() == 2) {
                        int b1 = bridgeAtoms[0];
                        int b2 = bridgeAtoms[1];
                        if (g.nodes[b1].neighbors.size() == 2 && g.nodes[b2].neighbors.size() == 2) {
                            int b1_n1 = g.nodes[b1].neighbors[0], b1_n2 = g.nodes[b1].neighbors[1];
                            int b2_n1 = g.nodes[b2].neighbors[0], b2_n2 = g.nodes[b2].neighbors[1];
                            bool b1_to_b2 = (b1_n1 == b2 || b1_n2 == b2);
                            if (b1_to_b2) {
                                int b1_bh = (b1_n1 == b2) ? b1_n2 : b1_n1;
                                int b2_bh = (b2_n1 == b1) ? b2_n2 : b2_n1;
                                if ((b1_bh == bridgeheads[0] && b2_bh == bridgeheads[1]) || (b1_bh == bridgeheads[1] && b2_bh == bridgeheads[0])) {
                                    validBridge = true;
                                }
                            }
                        }
                    }
                    
                    if (validBridge) {
                        std::set<int> bridgedSixNodes;
                        for (int n : allSSSRRings[bridgeRing1]) {
                            bool isB = false;
                            for (int b : bridgeAtoms) if (n == b) isB = true;
                            if (!isB) bridgedSixNodes.insert(n);
                        }
                        for (int n : allSSSRRings[bridgeRing2]) {
                            bool isB = false;
                            for (int b : bridgeAtoms) if (n == b) isB = true;
                            if (!isB) bridgedSixNodes.insert(n);
                        }
                        
                        if (bridgedSixNodes.size() == 6) {
                            std::vector<int> sharedFusion;
                            for (int n : bridgedSixNodes) if (allSSSRRings[sixRing].count(n)) sharedFusion.push_back(n);
                            
                            if (sharedFusion.size() == 2) {
                                std::set<int> ringNodeSet;
                                for (int n : bridgedSixNodes) ringNodeSet.insert(n);
                                for (int n : allSSSRRings[sixRing]) ringNodeSet.insert(n);
                                
                                bool validSkeleton = (ringNodeSet.size() == 10);
                                if (validSkeleton) {
                                    for (int n : ringNodeSet) if (g.nodes[n].atomicNumber != 6) validSkeleton = false;
                                    
                                    for (int n : ringNodeSet) {
                                        for (int nei : g.nodes[n].neighbors) {
                                            bool isB = false;
                                            for (int b : bridgeAtoms) if (nei == b) isB = true;
                                            if (!ringNodeSet.count(nei) && !isB) {
                                                validSkeleton = false;
                                            }
                                        }
                                    }
                                    
                                    int bhA = sharedFusion[0];
                                    int bhB = sharedFusion[1];
                                    bool bhBonded = false;
                                    for (int nei : g.nodes[bhA].neighbors) if (nei == bhB) bhBonded = true;
                                    if (!bhBonded) validSkeleton = false;
                                    
                                    int bridgedDblBonds = 0;
                                    for (const auto &gb : g.bonds) {
                                        if (allSSSRRings[sixRing].count(gb.u) && allSSSRRings[sixRing].count(gb.v)) {
                                            if (gb.order != 4) validSkeleton = false;
                                        } else if (bridgedSixNodes.count(gb.u) && bridgedSixNodes.count(gb.v)) {
                                            const bool bridgeheadBond = (gb.u == bridgeheads[0] || gb.u == bridgeheads[1] ||
                                                                         gb.v == bridgeheads[0] || gb.v == bridgeheads[1]);
                                            if (gb.order == 2 && !bridgeheadBond) bridgedDblBonds++;
                                            else if (gb.order != 1) validSkeleton = false;
                                        }
                                    }
                                    if (bridgedDblBonds != 1) validSkeleton = false;
                                    
                                    if (validSkeleton) {
                                        int p1_start = -1;
                                        for (int nei : g.nodes[bhA].neighbors) {
                                            if (bridgedSixNodes.count(nei) && nei != bhB) {
                                                p1_start = nei;
                                                break;
                                            }
                                        }
                                        std::vector<int> ring1Path;
                                        if (p1_start != -1) {
                                            int curr = p1_start;
                                            int prev = bhA;
                                            for (int i = 0; i < 4; ++i) {
                                                ring1Path.push_back(curr);
                                                int nextNode = -1;
                                                for (int nei : g.nodes[curr].neighbors) {
                                                    if (bridgedSixNodes.count(nei) && nei != prev) {
                                                        nextNode = nei;
                                                        break;
                                                    }
                                                }
                                                prev = curr;
                                                curr = nextNode;
                                            }
                                            if (ring1Path.size() != 4 || curr != bhB) validSkeleton = false;
                                        } else validSkeleton = false;
                                        
                                        int p2_start = -1;
                                        for (int nei : g.nodes[bhA].neighbors) {
                                            if (allSSSRRings[sixRing].count(nei) && nei != bhB) {
                                                p2_start = nei;
                                                break;
                                            }
                                        }
                                        std::vector<int> ring2Path;
                                        if (p2_start != -1) {
                                            int curr = p2_start;
                                            int prev = bhA;
                                            for (int i = 0; i < 4; ++i) {
                                                ring2Path.push_back(curr);
                                                int nextNode = -1;
                                                for (int nei : g.nodes[curr].neighbors) {
                                                    if (allSSSRRings[sixRing].count(nei) && nei != prev) {
                                                        nextNode = nei;
                                                        break;
                                                    }
                                                }
                                                prev = curr;
                                                curr = nextNode;
                                            }
                                            if (ring2Path.size() != 4 || curr != bhB) validSkeleton = false;
                                        } else validSkeleton = false;
                                        
                                        if (validSkeleton) {
                                            std::vector<std::map<int, int>> candidateMaps(4);
                                            for (int i = 0; i < 4; ++i) candidateMaps[0][ring1Path[i]] = i + 1;
                                            for (int i = 0; i < 4; ++i) candidateMaps[0][ring2Path[3 - i]] = i + 5;
                                            
                                            for (int i = 0; i < 4; ++i) candidateMaps[1][ring2Path[i]] = i + 1;
                                            for (int i = 0; i < 4; ++i) candidateMaps[1][ring1Path[3 - i]] = i + 5;
                                            
                                            for (int i = 0; i < 4; ++i) candidateMaps[2][ring1Path[3 - i]] = i + 1;
                                            for (int i = 0; i < 4; ++i) candidateMaps[2][ring2Path[i]] = i + 5;
                                            
                                            for (int i = 0; i < 4; ++i) candidateMaps[3][ring2Path[3 - i]] = i + 1;
                                            for (int i = 0; i < 4; ++i) candidateMaps[3][ring1Path[i]] = i + 5;
                                            
                                            std::pair<int, int> bestPair = {999, 999};
                                            int bestCandIdx = -1;
                                            for (int i = 0; i < 4; ++i) {
                                                if (candidateMaps[i].count(bridgeheads[0]) && candidateMaps[i].count(bridgeheads[1])) {
                                                    int l1 = candidateMaps[i][bridgeheads[0]];
                                                    int l2 = candidateMaps[i][bridgeheads[1]];
                                                    if (l1 > l2) std::swap(l1, l2);
                                                    const std::pair<int, int> p = {l1, l2};
                                                    if (p < bestPair) {
                                                        bestPair = p;
                                                        bestCandIdx = i;
                                                    }
                                                }
                                            }
                                            if (bestPair.first != 999 && bestCandIdx >= 0) {
                                                const auto &winMap = candidateMaps[bestCandIdx];
                                                AtomLocantStrMap indLocMap;
                                                for (const auto &kv : winMap) {
                                                    if (g.nodes[kv.first].indigoIdx >= 0) {
                                                        indLocMap[g.nodes[kv.first].indigoIdx] = QString::number(kv.second);
                                                    }
                                                }
                                                const int c4a = (bestCandIdx < 2) ? bhB : bhA;
                                                const int c8a = (bestCandIdx < 2) ? bhA : bhB;
                                                if (g.nodes[c4a].indigoIdx >= 0) indLocMap[g.nodes[c4a].indigoIdx] = QStringLiteral("4a");
                                                if (g.nodes[c8a].indigoIdx >= 0) indLocMap[g.nodes[c8a].indigoIdx] = QStringLiteral("8a");
                                                if (bridgeAtoms.size() == 1 && g.nodes[bridgeAtoms[0]].indigoIdx >= 0) {
                                                    indLocMap[g.nodes[bridgeAtoms[0]].indigoIdx] = QStringLiteral("9");
                                                } else if (bridgeAtoms.size() == 2) {
                                                    for (int ba : bridgeAtoms) {
                                                        for (int nb : g.nodes[ba].neighbors) {
                                                            const auto bIt = winMap.find(nb);
                                                            if (bIt != winMap.end() && g.nodes[ba].indigoIdx >= 0) {
                                                                indLocMap[g.nodes[ba].indigoIdx] =
                                                                    (bIt->second == bestPair.second) ? QStringLiteral("9") : QStringLiteral("10");
                                                            }
                                                        }
                                                    }
                                                }
                                                iupacCommitCapturedAtomLocants(env.mol, indLocMap);
                                                QString fullName = QString("%1,%2-dihydro-%1,%2-%3naphthalene").arg(bestPair.first).arg(bestPair.second).arg(bridgePrefix);
                                                return {true, fullName, ""};
                                            }
                                        }
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
    }
        didMatch = false;
        return {};
    }(matched);
    if (matched) return outRes;
    return std::nullopt;
}

std::optional<IupacResult> iupacTryNamePhase29_4PolycyclicSpiro(const FusedRuntimeEnv &env, int ringCount) {
    const std::vector<std::set<int>> &allSSSRRings = env.allSSSRRings;
    auto tryAssembleFusedSpiroParent = [&](const std::vector<int> &cA, const std::vector<int> &cB, const std::vector<std::set<int>> &rList, const std::vector<std::pair<int, QString>> &extraSubs, const std::set<int> &extraSkip, IupacResult &outRes, const std::set<int> &extraS = {}, const std::set<std::pair<int, int>> &extraB = {}) -> bool { return iupacTryAssembleFusedSpiroParent(env, FusedSpiroAssembleQuery{cA, cB, rList, extraSubs, extraSkip, outRes, extraS, extraB}); };
    bool matched = true;
    IupacResult outRes = [&](bool &didMatch) -> IupacResult {
    if (ringCount >= 3 && static_cast<int>(allSSSRRings.size()) == ringCount) {
        std::vector<int> sbParent(ringCount);
        for (int i = 0; i < ringCount; ++i) sbParent[i] = i;
        auto sbFind = [&](int x) {
            while (sbParent[x] != x) x = sbParent[x];
            return x;
        };
        for (int i = 0; i < ringCount; ++i) {
            for (int j = i + 1; j < ringCount; ++j) {
                int sh = 0;
                for (int a : allSSSRRings[i]) if (allSSSRRings[j].count(a)) sh++;
                if (sh >= 2) {
                    int ri = sbFind(i), rj = sbFind(j);
                    if (ri != rj) sbParent[ri] = rj;
                }
            }
        }
        std::map<int, std::vector<int>> sbComps;
        for (int i = 0; i < ringCount; ++i) sbComps[sbFind(i)].push_back(i);
        if (sbComps.size() == 2) {
            auto itA = sbComps.begin();
            auto itB = std::next(itA);
            IupacResult spRes;
            if (tryAssembleFusedSpiroParent(itA->second, itB->second, allSSSRRings, {}, {}, spRes)) {
                return spRes;
            }
        }
    }
        didMatch = false;
        return {};
    }(matched);
    if (matched) return outRes;
    return std::nullopt;
}

} // namespace iupac_core
