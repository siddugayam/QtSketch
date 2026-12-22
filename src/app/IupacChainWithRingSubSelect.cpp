#include "IupacCoreInternal.h"
#include <algorithm>
#include <tuple>

namespace iupac_core {

void selectWinningChainComponentForRingSub(const ChainWithRingSubQuery &q, ChainWithRingSubSelection &outSel) {
    int mol = q.mol;
    const auto &indigoToGraphIdx = q.indigoToGraphIdx;
    const auto &g = q.g;
    const auto &ringNodeSet = q.ringNodeSet;
    const auto &allSSSRRings = q.allSSSRRings;
    const auto &carbonGroup = q.carbonGroup;
    GroupType winningType = q.winningType;
    const auto &stereoByGraphId = q.stereoByGraphId;
    std::set<int> *handledBranchStereoIds = q.handledBranchStereoIds;
    const auto &carbonSulfonamide = q.carbonSulfonamide;
    const auto &carbonSulfinamide = q.carbonSulfinamide;
    const auto &ensureStereoFn = q.ensureStereoFn;
    const auto &branchBondStereo = q.branchBondStereo;
    std::set<std::pair<int, int>> *handledBranchBonds = q.handledBranchBonds;
    std::set<int> *outSelectedPrincipalCarbons = q.outSelectedPrincipalCarbons;
    // 1. Collect the pure-chain principal carbons of the winning class (carbons
    //    of winningType that are neither part of the ring nor exocyclic to it).
    //    These are the chain-parent's principal characteristic groups; the
    //    ring-side principal groups stay on the ring (now a substituent).
    std::set<int> principalCarbons;
    for (const auto &pr : carbonGroup) {
        if (pr.second != winningType) continue;
        int cNode = pr.first;
        if (ringNodeSet.count(cNode)) continue;
        principalCarbons.insert(cNode);
    }
    if (principalCarbons.empty()) { outSel.rejected = true; return; }
    // If only exocyclic chain carbons have the winning type and the ring can carry
    // them as a suffix (e.g. cyclohexanecarboxylic acid), chain-as-parent does not apply.
    // For non-carbo suffix classes (ALCOHOL, THIOL, AMINE, etc.), the exocyclic carbon
    // cannot be absorbed into a ring suffix, so the chain parent wins (e.g. cyclohexylmethanol).
    bool ringCanCarryExocyclicCarbon = (winningType == GroupType::ACID ||
                                        winningType == GroupType::AMIDE ||
                                        winningType == GroupType::THIOAMIDE ||
                                        winningType == GroupType::HYDRAZIDE ||
                                        winningType == GroupType::AMIDINE ||
                                        winningType == GroupType::NITRILE ||
                                        winningType == GroupType::ALDEHYDE ||
                                        winningType == GroupType::ESTER ||
                                        winningType == GroupType::ACYL_HALIDE);
    if (ringCanCarryExocyclicCarbon) {
        bool hasDeep = false;
        for (int pc : principalCarbons) {
            bool exo = false;
            for (int nei : g.nodes[pc].neighbors) {
                if (ringNodeSet.count(nei)) { exo = true; break; }
            }
            if (!exo) { hasDeep = true; break; }
        }
        if (!hasDeep) { outSel.rejected = true; return; }
    }
    // 2. Partition non-ring principalCarbons by maximal connected acyclic carbon component.
    //    If multiple disconnected components carry principal groups of winningType (e.g.
    //    e.g., an ethanol branch vs ring-attached CH2OH, a hept-2-enoic vs amino-acid branch,
    //    or a tertiary amine CH(CH3) vs N-CH3), select the strictly senior single
    //    component per P-44.4.1; return "" if tied (multiplicative nomenclature cases).
    std::set<int> chainSet;
    {
        struct ChainComp {
            std::set<int> nodes;
            std::set<int> principals;
            std::tuple<int, int, int, int> score;
        };
        std::set<int> allSSSRNodesLocal;
        for (const auto &r : allSSSRRings) {
            allSSSRNodesLocal.insert(r.begin(), r.end());
        }
        std::vector<ChainComp> comps;
        std::set<int> assigned;
        for (int seedPc : principalCarbons) {
            if (assigned.count(seedPc)) continue;
            ChainComp cc;
            std::vector<int> stack = {seedPc};
            std::set<int> vis = {seedPc};
            while (!stack.empty()) {
                int cur = stack.back();
                stack.pop_back();
                cc.nodes.insert(cur);
                if (principalCarbons.count(cur)) {
                    cc.principals.insert(cur);
                    assigned.insert(cur);
                }
                for (int nei : g.nodes[cur].neighbors) {
                    if (g.nodes[nei].atomicNumber == 6 && !ringNodeSet.count(nei) && !vis.count(nei)) {
                        vis.insert(nei);
                        stack.push_back(nei);
                    }
                }
            }
            // Skip components entering any ring (e.g. a substituent nitrile on another ring);
            // preventing exponential simple-path search on polycyclic ring skeletons (Step 2b guard).
            bool entersAnyRing = false;
            for (int cNode : cc.nodes) {
                for (const auto &ring : allSSSRRings) {
                    if (ring.count(cNode)) { entersAnyRing = true; break; }
                }
                if (entersAnyRing) break;
            }
            if (entersAnyRing) continue;
            // Measure longest simple path among carbons in cc.nodes and unsaturation/hetero count.
            int longestC = 1;
            int unsatBonds = 0;
            int subHeavyCount = 0;
            for (int u : cc.nodes) {
                for (size_t k = 0; k < g.nodes[u].neighbors.size(); ++k) {
                    int v = g.nodes[u].neighbors[k];
                    int bo = g.nodes[u].bondOrders[k];
                    if (cc.nodes.count(v)) {
                        if (u < v && (bo == 2 || bo == 3)) ++unsatBonds;
                    } else if (g.nodes[v].atomicNumber > 1 && !allSSSRNodesLocal.count(v)) {
                        ++subHeavyCount;
                    }
                }
                std::set<int> pVis{u};
                auto dfsLen = [&](auto self, int cur, int depth) -> void {
                    if (depth > longestC) longestC = depth;
                    for (int nxt : g.nodes[cur].neighbors) {
                        if (cc.nodes.count(nxt) && !pVis.count(nxt)) {
                            pVis.insert(nxt);
                            self(self, nxt, depth + 1);
                            pVis.erase(nxt);
                        }
                    }
                };
                dfsLen(dfsLen, u, 1);
            }
            cc.score = std::make_tuple(static_cast<int>(cc.principals.size()), longestC, unsatBonds, subHeavyCount);
            comps.push_back(std::move(cc));
        }
        if (comps.empty()) { outSel.rejected = true; return; }
        if (comps.size() == 1) {
            principalCarbons = comps[0].principals;
            chainSet = comps[0].nodes;
        } else {
            size_t bestIdx = 0;
            bool tieAtTop = false;
            for (size_t i = 1; i < comps.size(); ++i) {
                if (comps[i].score > comps[bestIdx].score) {
                    bestIdx = i;
                    tieAtTop = false;
                } else if (comps[i].score == comps[bestIdx].score) {
                    tieAtTop = true;
                }
            }
            if (tieAtTop) {
                bool isSingleMonocyclicRingSet = false;
                for (const auto &r : allSSSRRings) {
                    if (r == ringNodeSet) { isSingleMonocyclicRingSet = true; break; }
                }
                if ((allSSSRRings.size() == 1 || (winningType == GroupType::ACID && isSingleMonocyclicRingSet)) &&
                    comps.size() == 2 && comps[0].score == comps[1].score) {
                    auto tryMultMode = [&]() -> QString {
                        if (ensureStereoFn) ensureStereoFn();
                        AtomLocantTrialGuard multLocTrial(mol);
                        std::set<int> allRingNodes;
                        for (const auto &r : allSSSRRings) allRingNodes.insert(r.begin(), r.end());

                        int rAttach[2] = {-1, -1}, cAttach[2] = {-1, -1}, bridgeNode[2] = {-1, -1}, bridgeZ[2] = {0, 0};
                        if (winningType == GroupType::ESTER) {
                            for (int k = 0; k < 2; ++k) {
                                if (comps[k].principals.size() != 1) return "";
                                int pc = *comps[k].principals.begin();
                                int cnt = 0;
                                for (size_t bi = 0; bi < g.nodes[pc].neighbors.size(); ++bi) {
                                    int sO = g.nodes[pc].neighbors[bi];
                                    if (g.nodes[sO].atomicNumber == 8 && g.nodes[pc].bondOrders[bi] == 1 &&
                                        g.nodes[sO].neighbors.size() == 2 &&
                                        g.nodes[sO].bondOrders[0] == 1 && g.nodes[sO].bondOrders[1] == 1) {
                                        int other = (g.nodes[sO].neighbors[0] == pc) ? g.nodes[sO].neighbors[1] : g.nodes[sO].neighbors[0];
                                        if (ringNodeSet.count(other)) {
                                            ++cnt;
                                            rAttach[k] = other;
                                            bridgeNode[k] = sO;
                                            bridgeZ[k] = 8;
                                            cAttach[k] = pc;
                                        }
                                    }
                                }
                                if (cnt != 1) return "";
                            }
                        } else {
                            for (int k = 0; k < 2; ++k) {
                                int directCnt = 0;
                                for (int rNode : ringNodeSet) {
                                    for (size_t ni = 0; ni < g.nodes[rNode].neighbors.size(); ++ni) {
                                        int nei = g.nodes[rNode].neighbors[ni];
                                        if (comps[k].nodes.count(nei) && g.nodes[rNode].bondOrders[ni] == 1) {
                                            ++directCnt;
                                            rAttach[k] = rNode;
                                            cAttach[k] = nei;
                                        }
                                    }
                                }
                                if (directCnt == 1) continue;
                                if (directCnt > 1) return "";
                                int brCnt = 0;
                                for (int rNode : ringNodeSet) {
                                    for (size_t bi = 0; bi < g.nodes[rNode].neighbors.size(); ++bi) {
                                        int bNei = g.nodes[rNode].neighbors[bi];
                                        if (ringNodeSet.count(bNei) || allRingNodes.count(bNei)) continue;
                                        int bz = g.nodes[bNei].atomicNumber;
                                        bool validBridge = ((bz == 8 || bz == 16 || (bz == 7 && g.nodes[bNei].totalH == 1)) &&
                                                            g.nodes[rNode].bondOrders[bi] == 1 &&
                                                            g.nodes[bNei].neighbors.size() == 2 &&
                                                            g.nodes[bNei].bondOrders.size() == 2 &&
                                                            g.nodes[bNei].bondOrders[0] == 1 && g.nodes[bNei].bondOrders[1] == 1);
                                        if (!validBridge) continue;
                                        int other = (g.nodes[bNei].neighbors[0] == rNode) ? g.nodes[bNei].neighbors[1] : g.nodes[bNei].neighbors[0];
                                        if (comps[k].nodes.count(other)) {
                                            ++brCnt;
                                            rAttach[k] = rNode;
                                            bridgeNode[k] = bNei;
                                            bridgeZ[k] = bz;
                                            cAttach[k] = other;
                                        }
                                    }
                                }
                                if (brCnt != 1) return "";
                            }
                            if ((bridgeNode[0] == -1) != (bridgeNode[1] == -1) || bridgeZ[0] != bridgeZ[1]) return "";
                        }
                        if (rAttach[0] < 0 || rAttach[1] < 0) return "";
                        int link0 = (bridgeNode[0] >= 0) ? bridgeNode[0] : cAttach[0];
                        int link1 = (bridgeNode[1] >= 0) ? bridgeNode[1] : cAttach[1];
                        if (rAttach[0] == rAttach[1] && link0 == link1) return "";

                        std::set<int> halfReach[2];
                        for (int k = 0; k < 2; ++k) {
                            std::vector<int> q(comps[k].nodes.begin(), comps[k].nodes.end());
                            halfReach[k].insert(q.begin(), q.end());
                            for (size_t qi = 0; qi < q.size(); ++qi) {
                                for (int nb : g.nodes[q[qi]].neighbors) {
                                    if (g.nodes[nb].atomicNumber <= 1) continue;
                                    if (ringNodeSet.count(nb) || nb == bridgeNode[0] || nb == bridgeNode[1]) continue;
                                    if (halfReach[k].insert(nb).second) q.push_back(nb);
                                }
                            }
                        }
                        for (int n : halfReach[0]) if (halfReach[1].count(n)) return "";
                        if (allSSSRRings.size() > 1) {
                            for (int k = 0; k < 2; ++k) {
                                for (int hn : halfReach[k]) {
                                    if (allRingNodes.count(hn)) return "";
                                }
                            }
                        }

                        std::set<int> localHandledStereo = handledBranchStereoIds ? *handledBranchStereoIds : std::set<int>();
                        std::set<std::pair<int, int>> localHandledBonds = handledBranchBonds ? *handledBranchBonds : std::set<std::pair<int, int>>();
                        bool firstAttachLower = true;
                        QString divRing = iupacNameMonocyclicRingAsDivalentSubstituentImpl(DivalentRingSubQuery{g, ringNodeSet, rAttach[0], link0, rAttach[1], link1, allSSSRRings, stereoByGraphId, &localHandledStereo, carbonSulfonamide, carbonSulfinamide, mol, branchBondStereo, &localHandledBonds, &firstAttachLower});
                        if (divRing.isEmpty()) return "";

                        QString halfNames[2];
                        int cLocs[2] = {-1, -1};
                        std::map<int, int> halfNodeLocs[2];
                        for (int k = 0; k < 2; ++k) {
                            std::set<int> excl = ringNodeSet;
                            excl.insert(halfReach[1 - k].begin(), halfReach[1 - k].end());
                            if (bridgeNode[0] >= 0) excl.insert(bridgeNode[0]);
                            if (bridgeNode[1] >= 0) excl.insert(bridgeNode[1]);
                            std::map<int, QChar> halfStereo;
                            for (const auto &kv : stereoByGraphId) if (halfReach[k].count(kv.first)) halfStereo[kv.first] = kv.second;
                            std::map<std::pair<int, int>, QChar> halfBonds;
                            for (const auto &kv : branchBondStereo) {
                                if (halfReach[k].count(kv.first.first) && halfReach[k].count(kv.first.second)) {
                                    halfBonds[kv.first] = kv.second;
                                }
                            }
                            std::map<int, int> nodeLocs;
                            std::set<int> hS;
                            std::set<std::pair<int, int>> hB;
                            int multHalZ = -1;
                            if (winningType == GroupType::ACYL_HALIDE && q.acylHalideHalogen != nullptr) {
                                for (int pc : comps[k].principals) {
                                    const auto hIt = q.acylHalideHalogen->find(pc);
                                    if (hIt != q.acylHalideHalogen->end()) { multHalZ = hIt->second; break; }
                                }
                            }
                            halfNames[k] = iupacNameAcyclicChainParentImpl(AcyclicChainParentQuery{g, comps[k].principals, comps[k].principals, excl, {}, winningType, multHalZ, mol, allSSSRRings, halfStereo, &hS, halfBonds, &hB, &nodeLocs});
                            if (halfNames[k].isEmpty()) return "";
                            if (winningType == GroupType::AMINE || winningType == GroupType::AMIDE ||
                                winningType == GroupType::THIOAMIDE || winningType == GroupType::SULFONAMIDE ||
                                winningType == GroupType::SULFINAMIDE || winningType == GroupType::HYDRAZIDE) {
                                if (bridgeNode[k] >= 0 && bridgeZ[k] == 7 && comps[k].principals.count(cAttach[k])) {
                                    return "";
                                }
                                int subNCount = countSubstitutedPrincipalNitrogens(g, comps[k].principals, allRingNodes, winningType);
                                if (subNCount > 0) {
                                    auto nsub = iupacTryBuildPrincipalNSubPrefixImpl(PrincipalNSubQuery{
                                        g, comps[k].principals, winningType, allSSSRRings, {}, mol,
                                        halfStereo, &hS, halfBonds, &hB, ensureStereoFn, &nodeLocs});
                                    if (!nsub.handled || nsub.fragments.empty() || nsub.coveredSubstitutedNitrogens != subNCount) {
                                        return "";
                                    }
                                    halfNames[k] = joinNPrefixWithChainName(formatSortedNFragments(nsub.fragments), halfNames[k]);
                                } else if (checkPrincipalHeteroatomsUnsubstituted(g, comps[k].principals, winningType).hasError) {
                                    return "";
                                }
                            }
                            localHandledStereo.insert(hS.begin(), hS.end());
                            localHandledBonds.insert(hB.begin(), hB.end());
                            auto lit = nodeLocs.find(cAttach[k]);
                            if (lit == nodeLocs.end()) return "";
                            cLocs[k] = lit->second;
                            halfNodeLocs[k] = nodeLocs;
                        }
                        if (halfNames[0] != halfNames[1] || cLocs[0] != cLocs[1]) return "";
                        for (const auto &kv : stereoByGraphId) if (!localHandledStereo.count(kv.first)) return "";
                        for (const auto &kv : branchBondStereo) if (!localHandledBonds.count(kv.first)) return "";

                        if (handledBranchStereoIds) *handledBranchStereoIds = std::move(localHandledStereo);
                        if (handledBranchBonds) *handledBranchBonds = std::move(localHandledBonds);
                        if (winningType != GroupType::ESTER) {
                            const int unprimedK = firstAttachLower ? 0 : 1;
                            const int primedK = 1 - unprimedK;
                            for (const auto &kv : halfNodeLocs[unprimedK]) {
                                if (kv.first >= 0 && kv.first < static_cast<int>(g.nodes.size()) && g.nodes[kv.first].indigoIdx >= 0) {
                                    multLocTrial.trialMap[g.nodes[kv.first].indigoIdx] = QString::number(kv.second);
                                }
                            }
                            for (const auto &kv : halfNodeLocs[primedK]) {
                                if (kv.first >= 0 && kv.first < static_cast<int>(g.nodes.size()) && g.nodes[kv.first].indigoIdx >= 0) {
                                    multLocTrial.trialMap[g.nodes[kv.first].indigoIdx] = QString::number(kv.second) + QLatin1Char('\'');
                                }
                            }
                        }
                        multLocTrial.commit();
                        const QString wrappedHalf = halfNames[0].contains('[') ? ("{" + halfNames[0] + "}")
                                                  : (halfNames[0].contains('(') ? ("[" + halfNames[0] + "]")
                                                                                : ("(" + halfNames[0] + ")"));
                        if (winningType == GroupType::ESTER) {
                            return divRing + " bis" + wrappedHalf;
                        }
                        QString wrappedRing = divRing;
                        if (wrappedRing.contains('[')) wrappedRing = "{" + wrappedRing + "}";
                        else if (wrappedRing.contains('(')) wrappedRing = "[" + wrappedRing + "]";
                        else wrappedRing = "(" + wrappedRing + ")";
                        if (bridgeNode[0] >= 0) {
                            QString bWord = (bridgeZ[0] == 7) ? QStringLiteral("azanediyl")
                                          : ((bridgeZ[0] == 8) ? QStringLiteral("oxy") : QStringLiteral("sulfanediyl"));
                            QString mid = wrappedRing + "bis(" + bWord + ")";
                            mid = mid.contains('[') ? ("{" + mid + "}") : ("[" + mid + "]");
                            return QString("%1,%1'-%2bis%3").arg(cLocs[0]).arg(mid, wrappedHalf);
                        }
                        return QString("%1,%1'-%2bis%3").arg(cLocs[0]).arg(wrappedRing, wrappedHalf);
                    };
                    QString multName = tryMultMode();
                    if (!multName.isEmpty()) {
                        if (q.outIsMultiplicative) *q.outIsMultiplicative = true;
                        if (outSelectedPrincipalCarbons) {
                            outSelectedPrincipalCarbons->insert(comps[0].principals.begin(), comps[0].principals.end());
                            outSelectedPrincipalCarbons->insert(comps[1].principals.begin(), comps[1].principals.end());
                        }
                        outSel.earlyName = multName;
                        return;
                    }
                }
                bool pickedUniqueTouching = false;
                if (allSSSRRings.size() >= 2 && comps.size() >= 2) {
                    int touchCount = 0;
                    size_t onlyIdx = 0;
                    for (size_t ti = 0; ti < comps.size(); ++ti) {
                        if (comps[ti].score != comps[bestIdx].score) continue;
                        bool touches = false;
                        for (int cn : comps[ti].nodes) {
                            for (int nei : g.nodes[cn].neighbors) {
                                if (ringNodeSet.count(nei)) { touches = true; break; }
                                int nz = g.nodes[nei].atomicNumber;
                                if (nz == 8 || nz == 16 || nz == 7) {
                                    bool isRingHet = false;
                                    for (const auto &r : allSSSRRings) {
                                        if (r.count(nei)) { isRingHet = true; break; }
                                    }
                                    if (!isRingHet) {
                                        for (int n2 : g.nodes[nei].neighbors) {
                                            if (ringNodeSet.count(n2)) { touches = true; break; }
                                        }
                                    }
                                }
                                if (touches) break;
                            }
                            if (touches) break;
                        }
                        if (touches) {
                            ++touchCount;
                            onlyIdx = ti;
                        }
                    }
                    if (touchCount == 1) {
                        bestIdx = onlyIdx;
                        pickedUniqueTouching = true;
                    }
                }
                if (!pickedUniqueTouching) { outSel.rejected = true; return; }
            }
            principalCarbons = comps[bestIdx].principals;
            chainSet = comps[bestIdx].nodes;
        }
        if (ringCanCarryExocyclicCarbon) {
            bool selectedHasDeep = false;
            for (int pc : principalCarbons) {
                bool exo = false;
                for (int nei : g.nodes[pc].neighbors) {
                    if (ringNodeSet.count(nei)) { exo = true; break; }
                }
                if (!exo) { selectedHasDeep = true; break; }
            }
            if (!selectedHasDeep) { outSel.rejected = true; return; }
        }
    }
    if (outSelectedPrincipalCarbons) {
        *outSelectedPrincipalCarbons = principalCarbons;
    }

    // 2b. Check if the acyclic chain contains atoms from ANY other ring.
    // This codebase's chain-as-parent namer currently only supports injecting EXACTLY ONE
    // ring substituent (the one in ringNodeSet). If the chain touches other rings,
    // the DFS would wander into them and fabricate a wrong long chain (e.g. heptan-1-one).
    // Reject rather than guess.
    for (int cNode : chainSet) {
        for (const auto &ring : allSSSRRings) {
            if (ring.count(cNode)) {
                { outSel.rejected = true; return; }
            }
        }
    }


    outSel.principalCarbons = std::move(principalCarbons);
    outSel.chainSet = std::move(chainSet);
}

} // namespace iupac_core
