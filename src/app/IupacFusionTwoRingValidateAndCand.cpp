#include "IupacFusionInternal.h"
#include "indigo.h"
#include <algorithm>
#include <set>
#include <utility>
#include <vector>

namespace iupac_fusion {

bool validateTwoRingHeteroHydrogenState(const TwoRingHeteroQuery &q, TwoRingHeteroState &st) {
    const Graph &g = q.g;
    bool validH = true;
    int nhNode = -1;
    int addedHNode = -1;
    bool needsIndH = false;
    std::set<int> hydroNodeSet(st.hydroNodes.begin(), st.hydroNodes.end());

    if (st.type1IsNH && st.type2IsNH) {
        return false;
    }

    int ringNhNode = -1;
    int lactamNhNode = -1;
    int exoOxoNode = -1;
    auto isLactamOxoC = [&](int n) -> bool {
        if (!q.allowOxoLactam) return false;
        if (n == st.bhA || n == st.bhB || g.nodes[n].atomicNumber != 6 || g.nodes[n].totalH != 0) return false;
        int oxoNb = -1;
        for (size_t k = 0; k < g.nodes[n].neighbors.size(); ++k) {
            int nb = g.nodes[n].neighbors[k];
            if (st.allSystemNodes.count(nb)) continue;
            if (oxoNb == -1 && g.nodes[nb].atomicNumber == 8 && g.nodes[n].bondOrders[k] == 2 &&
                g.nodes[nb].neighbors.size() == 1) {
                oxoNb = nb;
            } else {
                return false;
            }
        }
        return oxoNb != -1;
    };

    for (int n : st.allSystemNodes) {
        if (hydroNodeSet.count(n)) continue;
        int exoCount = 0;
        for (int nb : g.nodes[n].neighbors) {
            if (!st.allSystemNodes.count(nb)) ++exoCount;
        }
        if (n == st.bhA || n == st.bhB) {
            if (n == st.bhN) {
                int nCharge = 0;
                if (g.nodes[n].indigoIdx >= 0) {
                    int aH = indigoGetAtom(q.mol, g.nodes[n].indigoIdx);
                    if (aH >= 0) {
                        indigoGetCharge(aH, &nCharge);
                        indigoFree(aH);
                    }
                }
                if (nCharge != 0 || g.nodes[n].totalH != 0 || exoCount != 0) { validH = false; break; }
            } else if (g.nodes[n].atomicNumber != 6 || g.nodes[n].totalH != 0 || exoCount != 0) {
                validH = false;
                break;
            }
        } else if (g.nodes[n].atomicNumber != 6) {
            bool ringIsNH = (st.type1IsNH && st.ring1Nodes.count(n)) || (st.type2IsNH && st.ring2Nodes.count(n));
            bool lactamPartnerN = !ringIsNH && q.allowOxoLactam && (
                (st.ring1Nodes.count(n) && std::any_of(st.ring1Nodes.begin(), st.ring1Nodes.end(), [&](int rc) { return !hydroNodeSet.count(rc) && isLactamOxoC(rc); })) ||
                (st.ring2Nodes.count(n) && std::any_of(st.ring2Nodes.begin(), st.ring2Nodes.end(), [&](int rc) { return !hydroNodeSet.count(rc) && isLactamOxoC(rc); }))
            );
            if (g.nodes[n].atomicNumber == 7 && (ringIsNH || lactamPartnerN) &&
                ((g.nodes[n].totalH == 1 && exoCount == 0) || (g.nodes[n].totalH == 0 && exoCount == 1))) {
                int nCharge = 0;
                if (g.nodes[n].indigoIdx >= 0) {
                    int aH = indigoGetAtom(q.mol, g.nodes[n].indigoIdx);
                    if (aH >= 0) {
                        indigoGetCharge(aH, &nCharge);
                        indigoFree(aH);
                    }
                }
                if (nCharge != 0) { validH = false; break; }
                if (ringIsNH) {
                    if (ringNhNode != -1) { validH = false; break; }
                    ringNhNode = n;
                } else {
                    if (lactamNhNode != -1) { validH = false; break; }
                    lactamNhNode = n;
                }
            } else if (g.nodes[n].totalH > 0 || exoCount > 0) {
                validH = false;
                break;
            }
        } else {
            if (isLactamOxoC(n)) {
                if (exoOxoNode != -1) { validH = false; break; }
                exoOxoNode = n;
            } else if (!((exoCount == 0 && g.nodes[n].totalH == 1) || (exoCount == 1 && g.nodes[n].totalH == 0))) {
                validH = false;
                break;
            }
        }
    }

    if (validH) {
        bool oxoInNH = (exoOxoNode != -1) &&
                       ((st.type1IsNH && st.ring1Nodes.count(exoOxoNode)) ||
                        (st.type2IsNH && st.ring2Nodes.count(exoOxoNode)));
        int activeLactamN = -1;
        if (exoOxoNode != -1) {
            if (lactamNhNode != -1 &&
                ((st.ring1Nodes.count(exoOxoNode) && st.ring1Nodes.count(lactamNhNode)) ||
                 (st.ring2Nodes.count(exoOxoNode) && st.ring2Nodes.count(lactamNhNode)))) {
                activeLactamN = lactamNhNode;
            } else if (oxoInNH && ringNhNode != -1) {
                activeLactamN = ringNhNode;
            }
            if (st.bhN == -1 && activeLactamN == -1 && !st.usedLactamPartner && lactamNhNode == -1) {
                exoOxoNode = -1;
            }
        }
        if (exoOxoNode != -1) {
            if (st.bhN == -1 && activeLactamN == -1) {
                validH = false;
            } else if (!st.type1IsNH && !st.type2IsNH && activeLactamN == -1) {
                if (ringNhNode != -1 || lactamNhNode != -1 || (!hydroNodeSet.empty() && st.bhN == -1)) validH = false;
                else {
                    nhNode = exoOxoNode;
                    needsIndH = true;
                }
            } else if (activeLactamN == -1 || (oxoInNH && lactamNhNode != -1)) {
                validH = false;
            } else {
                int lactamNExo = 0;
                for (int nb : g.nodes[activeLactamN].neighbors) if (!st.allSystemNodes.count(nb)) ++lactamNExo;
                if (g.nodes[activeLactamN].totalH == 1 && lactamNExo == 0) {
                    addedHNode = activeLactamN;
                }
                if (!oxoInNH && (st.type1IsNH || st.type2IsNH)) {
                    if (st.bhN != -1 && ringNhNode != -1) validH = false;
                    else {
                        nhNode = (ringNhNode != -1) ? ringNhNode : st.bhN;
                        if (nhNode == -1) validH = false;
                        needsIndH = (nhNode != -1 && nhNode != st.bhN);
                    }
                } else {
                    nhNode = -1;
                    needsIndH = false;
                }
            }
        } else {
            if (lactamNhNode != -1 || (st.bhN != -1 && ringNhNode != -1)) validH = false;
            if (validH) {
                nhNode = (ringNhNode != -1) ? ringNhNode : ((st.type1IsNH || st.type2IsNH) ? st.bhN : -1);
                if ((st.type1IsNH || st.type2IsNH) && nhNode == -1) validH = false;
                if (!st.type1IsNH && !st.type2IsNH && nhNode != -1) validH = false;
                if (st.type1IsNH && !st.ring1Nodes.count(nhNode)) validH = false;
                if (st.type2IsNH && !st.ring2Nodes.count(nhNode)) validH = false;
                if (st.bhN != -1 && !(st.type1IsNH || st.type2IsNH)) validH = false;
                needsIndH = (st.type1IsNH || st.type2IsNH) && nhNode != -1 && nhNode != st.bhN;
            }
        }
    }

    if (!validH) return false;
    st.nhNode = nhNode;
    st.addedHNode = addedHNode;
    st.needsIndicatedH = needsIndH;
    return true;
}

IntVecVec buildTwoRingCandidates(const Graph &g, RingType t, const std::vector<int> &hNodes, int rSize, const std::vector<int> &rCycle) {
    IntVecVec cands;
    if (t == RingType::FURAN || t == RingType::THIOPHENE || t == RingType::SELENOPHENE || t == RingType::TELLUROPHENE || t == RingType::PHOSPHININE || t == RingType::PYRIDINE || t == RingType::PYRROLE ||
        t == RingType::PYRAN || t == RingType::THIOPYRAN ||
        t == RingType::AZEPINE || t == RingType::OXEPINE ||
        t == RingType::THIEPINE || t == RingType::SELENEPINE ||
        t == RingType::TELLUREPINE) {
        if (hNodes.size() == 1) {
            int hNode = hNodes[0];
            int hIdx = -1;
            for (int i = 0; i < rSize; ++i) {
                if (rCycle[i] == hNode) { hIdx = i; break; }
            }
            if (hIdx != -1) {
                std::vector<int> fwd(rSize), bwd(rSize);
                for (int i = 0; i < rSize; ++i) {
                    fwd[i] = rCycle[(hIdx + i) % rSize];
                    bwd[i] = rCycle[(hIdx - i + rSize) % rSize];
                }
                cands.push_back(fwd);
                cands.push_back(bwd);
            }
        }
    } else if (t == RingType::PYRIMIDINE || t == RingType::PYRIDAZINE || t == RingType::PYRAZINE) {
        if (hNodes.size() == 2) {
            int n1 = hNodes[0], n2 = hNodes[1];
            int idx1 = -1, idx2 = -1;
            for (int i = 0; i < rSize; ++i) {
                if (rCycle[i] == n1) idx1 = i;
                if (rCycle[i] == n2) idx2 = i;
            }
            if (idx1 != -1 && idx2 != -1) {
                int reqOtherIdx = (t == RingType::PYRIDAZINE) ? 1 : ((t == RingType::PYRIMIDINE) ? 2 : 3);
                std::vector<int> fwd1(rSize), bwd1(rSize);
                for (int i = 0; i < rSize; ++i) {
                    fwd1[i] = rCycle[(idx1 + i) % rSize];
                    bwd1[i] = rCycle[(idx1 - i + rSize) % rSize];
                }
                if (fwd1[reqOtherIdx] == n2) cands.push_back(fwd1);
                if (bwd1[reqOtherIdx] == n2) cands.push_back(bwd1);

                std::vector<int> fwd2(rSize), bwd2(rSize);
                for (int i = 0; i < rSize; ++i) {
                    fwd2[i] = rCycle[(idx2 + i) % rSize];
                    bwd2[i] = rCycle[(idx2 - i + rSize) % rSize];
                }
                if (fwd2[reqOtherIdx] == n1) cands.push_back(fwd2);
                if (bwd2[reqOtherIdx] == n1) cands.push_back(bwd2);
            }
        }
    } else if (t == RingType::IMIDAZOLE || t == RingType::PYRAZOLE) {
        if (hNodes.size() == 2) {
            int hNH = (g.nodes[hNodes[0]].totalH >= 1 || g.nodes[hNodes[0]].neighbors.size() == 3) ? hNodes[0] : hNodes[1];
            int hN = (hNH == hNodes[0]) ? hNodes[1] : hNodes[0];
            int hIdx = -1;
            for (int i = 0; i < rSize; ++i) {
                if (rCycle[i] == hNH) { hIdx = i; break; }
            }
            if (hIdx != -1) {
                std::vector<int> fwd(rSize), bwd(rSize);
                for (int i = 0; i < rSize; ++i) {
                    fwd[i] = rCycle[(hIdx + i) % rSize];
                    bwd[i] = rCycle[(hIdx - i + rSize) % rSize];
                }
                int reqOtherIdx = (t == RingType::IMIDAZOLE) ? 2 : 1;
                if (fwd[reqOtherIdx] == hN) cands.push_back(fwd);
                if (bwd[reqOtherIdx] == hN) cands.push_back(bwd);
            }
        }
    } else if (t == RingType::OXAZOLE || t == RingType::ISOXAZOLE || t == RingType::THIAZOLE || t == RingType::ISOTHIAZOLE || t == RingType::SELENAZOLE || t == RingType::ISOSELENAZOLE) {
        if (hNodes.size() == 2) {
            int z0 = g.nodes[hNodes[0]].atomicNumber;
            int hOS = (z0 == 8 || z0 == 16 || z0 == 34) ? hNodes[0] : hNodes[1];
            int hN = (hOS == hNodes[0]) ? hNodes[1] : hNodes[0];
            int hIdx = -1;
            for (int i = 0; i < rSize; ++i) {
                if (rCycle[i] == hOS) { hIdx = i; break; }
            }
            if (hIdx != -1) {
                std::vector<int> fwd(rSize), bwd(rSize);
                for (int i = 0; i < rSize; ++i) {
                    fwd[i] = rCycle[(hIdx + i) % rSize];
                    bwd[i] = rCycle[(hIdx - i + rSize) % rSize];
                }
                int reqNIdx = (t == RingType::ISOXAZOLE || t == RingType::ISOTHIAZOLE || t == RingType::ISOSELENAZOLE) ? 1 : 2;
                if (fwd[reqNIdx] == hN) cands.push_back(fwd);
                if (bwd[reqNIdx] == hN) cands.push_back(bwd);
            }
        }
    } else if (t == RingType::BENZENE || t == RingType::CYCLOPENTADIENE || t == RingType::CYCLOHEPTATRIENE) {
        for (int startIdx = 0; startIdx < rSize; ++startIdx) {
            std::vector<int> fwd(rSize), bwd(rSize);
            for (int i = 0; i < rSize; ++i) {
                fwd[i] = rCycle[(startIdx + i) % rSize];
                bwd[i] = rCycle[(startIdx - i + rSize) % rSize];
            }
            cands.push_back(fwd);
            cands.push_back(bwd);
        }
    } else if (t == RingType::GENERAL_HETEROCYCLE && rSize >= 3) {
        auto heteroKey = [&](const std::vector<int> &perm) {
            std::vector<int> sortedLocs;
            std::vector<std::pair<int, int>> seniorLocs;
            for (int i = 0; i < rSize; ++i) {
                int z = g.nodes[perm[i]].atomicNumber;
                if (z != 6) {
                    sortedLocs.push_back(i + 1);
                    seniorLocs.push_back({hwSeniorityRank(z), i + 1});
                }
            }
            std::sort(seniorLocs.begin(), seniorLocs.end());
            std::vector<int> orderedSenior;
            for (const auto &p : seniorLocs) orderedSenior.push_back(p.second);
            return std::make_pair(sortedLocs, orderedSenior);
        };
        int minHetRank = 99;
        for (int u : rCycle) {
            if (g.nodes[u].atomicNumber != 6) {
                minHetRank = std::min(minHetRank, hwSeniorityRank(g.nodes[u].atomicNumber));
            }
        }
        using KeyT = std::pair<std::vector<int>, std::vector<int>>;
        KeyT bestKey;
        bool hasKey = false;
        for (int startIdx = 0; startIdx < rSize; ++startIdx) {
            const int startZ = g.nodes[rCycle[startIdx]].atomicNumber;
            if (minHetRank < 99 && (startZ == 6 || hwSeniorityRank(startZ) != minHetRank)) continue;
            std::vector<int> fwd(rSize), bwd(rSize);
            for (int i = 0; i < rSize; ++i) {
                fwd[i] = rCycle[(startIdx + i) % rSize];
                bwd[i] = rCycle[(startIdx - i + rSize) % rSize];
            }
            for (const auto &perm : {fwd, bwd}) {
                KeyT key = heteroKey(perm);
                if (!hasKey || key < bestKey) {
                    bestKey = key;
                    cands = {perm};
                    hasKey = true;
                } else if (key == bestKey) {
                    cands.push_back(perm);
                }
            }
        }
    }
    return cands;
}

IntPair computeTwoRingFusionLocants(const Graph &g, RingType t, const std::vector<int> &hNodes, const std::vector<int> &rCycle, IntPair bhPair) {
    int rSize = static_cast<int>(rCycle.size());
    IntVecVec cands = buildTwoRingCandidates(g, t, hNodes, rSize, rCycle);
    IntPair best = {999, 999};
    for (const auto &cand : cands) {
        int posA = -1, posB = -1;
        for (int i = 0; i < rSize; ++i) {
            if (cand[i] == bhPair.first) posA = i;
            if (cand[i] == bhPair.second) posB = i;
        }
        if (posA != -1 && posB != -1) {
            int locA = posA + 1;
            int locB = posB + 1;
            IntPair pairVal = {std::min(locA, locB), std::max(locA, locB)};
            if (pairVal < best) best = pairVal;
        }
    }
    return best;
}

} // namespace iupac_fusion
