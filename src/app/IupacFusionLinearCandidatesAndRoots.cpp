#include "IupacFusionInternal.h"
#include <algorithm>
#include <map>
#include <set>
#include <utility>
#include <vector>

namespace iupac_fusion {

IntVecVec buildLinearRingCandidates(const Graph &g, const LinearCandArgs &args) {
    const RingType t = args.t;
    const std::vector<int> &hNodes = args.hNodes;
    const int rSize = args.rSize;
    const std::vector<int> &rCycle = args.rCycle;
    const LocantMap &periphMap = args.periphMap;
    const int totalRings = args.totalRings;
    const bool periphMapValid = args.periphMapValid;

    IntVecVec cands;
    if (t == RingType::BENZENE || t == RingType::CYCLOPENTADIENE || t == RingType::CYCLOHEPTATRIENE) {
        if (hNodes.empty()) {
            if (totalRings >= 4 && periphMapValid) {
                SubPairVec ringAtomsWithLocants;
                bool allAtomsFound = true;
                for (int atom : rCycle) {
                    auto it = periphMap.find(atom);
                    if (it != periphMap.end()) {
                        ringAtomsWithLocants.emplace_back(atom, it->second);
                    } else {
                        allAtomsFound = false;
                        break;
                    }
                }
                if (allAtomsFound && !ringAtomsWithLocants.empty()) {
                    std::sort(ringAtomsWithLocants.begin(), ringAtomsWithLocants.end(),
                        [](const auto &a, const auto &b) { return fusionLocantLess(a.second, b.second); });
                    std::vector<int> sortedCycle;
                    for (const auto &p : ringAtomsWithLocants) sortedCycle.push_back(p.first);
                    cands.push_back(sortedCycle);
                }
            }
            if (cands.empty()) {
                for (int start = 0; start < rSize; ++start) {
                    std::vector<int> fwd(rSize), bwd(rSize);
                    for (int i = 0; i < rSize; ++i) {
                        fwd[i] = rCycle[(start + i) % rSize];
                        bwd[i] = rCycle[(start - i + rSize) % rSize];
                    }
                    cands.push_back(fwd);
                    cands.push_back(bwd);
                }
            }
        }
    } else if (t == RingType::FURAN || t == RingType::THIOPHENE || t == RingType::SELENOPHENE || t == RingType::TELLUROPHENE || t == RingType::PHOSPHININE || t == RingType::PYRIDINE || t == RingType::PYRROLE ||
               t == RingType::AZEPINE || t == RingType::OXEPINE || t == RingType::THIEPINE || t == RingType::SELENEPINE || t == RingType::TELLUREPINE ||
               t == RingType::PYRAN || t == RingType::THIOPYRAN ||
               t == RingType::PIPERIDINE || t == RingType::PYRROLIDINE ||
               t == RingType::TETRAHYDROFURAN || t == RingType::TETRAHYDROTHIOPHENE) {
        if (hNodes.size() == 1) {
            int hIdx = -1;
            for (int i = 0; i < rSize; ++i) if (rCycle[i] == hNodes[0]) { hIdx = i; break; }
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
            for (int i = 0; i < rSize; ++i) { if (rCycle[i] == n1) idx1 = i; if (rCycle[i] == n2) idx2 = i; }
            if (idx1 != -1 && idx2 != -1) {
                int reqOtherIdx = (t == RingType::PYRIDAZINE) ? 1 : ((t == RingType::PYRIMIDINE) ? 2 : 3);
                std::vector<int> fwd1(rSize), bwd1(rSize);
                for (int i = 0; i < rSize; ++i) { fwd1[i] = rCycle[(idx1 + i) % rSize]; bwd1[i] = rCycle[(idx1 - i + rSize) % rSize]; }
                if (fwd1[reqOtherIdx] == n2) cands.push_back(fwd1);
                if (bwd1[reqOtherIdx] == n2) cands.push_back(bwd1);
                std::vector<int> fwd2(rSize), bwd2(rSize);
                for (int i = 0; i < rSize; ++i) { fwd2[i] = rCycle[(idx2 + i) % rSize]; bwd2[i] = rCycle[(idx2 - i + rSize) % rSize]; }
                if (fwd2[reqOtherIdx] == n1) cands.push_back(fwd2);
                if (bwd2[reqOtherIdx] == n1) cands.push_back(bwd2);
            }
        }
    } else if (t == RingType::IMIDAZOLE || t == RingType::PYRAZOLE ||
               t == RingType::IMIDAZOLIDINE || t == RingType::PYRAZOLIDINE) {
        if (hNodes.size() == 2) {
            int hNH = (g.nodes[hNodes[0]].totalH >= 1 || g.nodes[hNodes[0]].neighbors.size() == 3) ? hNodes[0] : hNodes[1];
            int hN = (hNH == hNodes[0]) ? hNodes[1] : hNodes[0];
            int hIdx = -1;
            for (int i = 0; i < rSize; ++i) if (rCycle[i] == hNH) { hIdx = i; break; }
            if (hIdx != -1) {
                std::vector<int> fwd(rSize), bwd(rSize);
                for (int i = 0; i < rSize; ++i) { fwd[i] = rCycle[(hIdx + i) % rSize]; bwd[i] = rCycle[(hIdx - i + rSize) % rSize]; }
                int reqOtherIdx = (t == RingType::IMIDAZOLE || t == RingType::IMIDAZOLIDINE) ? 2 : 1;
                if (fwd[reqOtherIdx] == hN) cands.push_back(fwd);
                if (bwd[reqOtherIdx] == hN) cands.push_back(bwd);
            }
        }
    } else if (t == RingType::OXAZOLE || t == RingType::ISOXAZOLE || t == RingType::THIAZOLE || t == RingType::ISOTHIAZOLE || t == RingType::SELENAZOLE || t == RingType::ISOSELENAZOLE ||
               t == RingType::OXAZOLIDINE || t == RingType::ISOXAZOLIDINE ||
               t == RingType::THIAZOLIDINE || t == RingType::ISOTHIAZOLIDINE) {
        if (hNodes.size() == 2) {
            int z0 = g.nodes[hNodes[0]].atomicNumber;
            int hOS = (z0 == 8 || z0 == 16 || z0 == 34) ? hNodes[0] : hNodes[1];
            int hN = (hOS == hNodes[0]) ? hNodes[1] : hNodes[0];
            int hIdx = -1;
            for (int i = 0; i < rSize; ++i) if (rCycle[i] == hOS) { hIdx = i; break; }
            if (hIdx != -1) {
                std::vector<int> fwd(rSize), bwd(rSize);
                for (int i = 0; i < rSize; ++i) { fwd[i] = rCycle[(hIdx + i) % rSize]; bwd[i] = rCycle[(hIdx - i + rSize) % rSize]; }
                int reqNIdx = (t == RingType::ISOXAZOLE || t == RingType::ISOTHIAZOLE || t == RingType::ISOSELENAZOLE ||
                               t == RingType::ISOXAZOLIDINE || t == RingType::ISOTHIAZOLIDINE) ? 1 : 2;
                if (fwd[reqNIdx] == hN) cands.push_back(fwd);
                if (bwd[reqNIdx] == hN) cands.push_back(bwd);
            }
        }
    } else if (t == RingType::GENERAL_HETEROCYCLE) {
        int minRank = 99;
        for (int nodeIdx : hNodes) {
            minRank = std::min(minRank, hwSeniorityRank(g.nodes[nodeIdx].atomicNumber));
        }
        IntVecVec seededCands;
        for (int st2 = 0; st2 < rSize; ++st2) {
            if (hwSeniorityRank(g.nodes[rCycle[st2]].atomicNumber) == minRank) {
                std::vector<int> fwd3(rSize), bwd3(rSize);
                for (int i = 0; i < rSize; ++i) {
                    fwd3[i] = rCycle[(st2 + i) % rSize];
                    bwd3[i] = rCycle[(st2 - i + rSize) % rSize];
                }
                seededCands.push_back(fwd3);
                seededCands.push_back(bwd3);
            }
        }
        auto heteroLocantSet = [&](const std::vector<int> &cand) {
            std::vector<int> locs;
            for (int i = 0; i < rSize; ++i) {
                if (g.nodes[cand[i]].atomicNumber != 6) locs.push_back(i + 1);
            }
            return locs;
        };
        std::vector<int> bestSet;
        for (const auto &c : seededCands) {
            std::vector<int> s = heteroLocantSet(c);
            if (bestSet.empty() || s < bestSet) bestSet = s;
        }
        for (const auto &c : seededCands) {
            if (heteroLocantSet(c) == bestSet) cands.push_back(c);
        }
    }
    return cands;
}

bool selectLinearFusionRoots(const FusionChainQuery &q, LinearFusionState &st) {
    const Graph &g = q.g;
    const int N = st.N;

    auto getRankHetero = [](RingType t) {
        if (t == RingType::BENZENE || t == RingType::CYCLOPENTADIENE || t == RingType::CYCLOHEPTATRIENE) return 100;
        if (t == RingType::PYRIDINE || t == RingType::PYRIMIDINE || t == RingType::PYRIDAZINE || t == RingType::PYRAZINE || t == RingType::OXAZOLE || t == RingType::ISOXAZOLE || t == RingType::THIAZOLE || t == RingType::ISOTHIAZOLE || t == RingType::SELENAZOLE || t == RingType::ISOSELENAZOLE || t == RingType::PYRROLE || t == RingType::IMIDAZOLE || t == RingType::PYRAZOLE || t == RingType::AZEPINE) return 1;
        if (t == RingType::FURAN || t == RingType::OXEPINE || t == RingType::PYRAN) return 2;
        if (t == RingType::THIOPHENE || t == RingType::THIEPINE || t == RingType::THIOPYRAN) return 3;
        if (t == RingType::SELENOPHENE || t == RingType::SELENEPINE) return 4;
        if (t == RingType::TELLUROPHENE || t == RingType::TELLUREPINE) return 5;
        if (t == RingType::PHOSPHININE) return 6;
        return 99;
    };
    auto getNumHetero = [](RingType t) {
        if (t == RingType::BENZENE || t == RingType::CYCLOPENTADIENE || t == RingType::CYCLOHEPTATRIENE) return 0;
        if (t == RingType::PYRIMIDINE || t == RingType::PYRIDAZINE || t == RingType::PYRAZINE || t == RingType::OXAZOLE || t == RingType::ISOXAZOLE || t == RingType::THIAZOLE || t == RingType::ISOTHIAZOLE || t == RingType::SELENAZOLE || t == RingType::ISOSELENAZOLE || t == RingType::IMIDAZOLE || t == RingType::PYRAZOLE) return 2;
        return 1;
    };
    auto getVariety = [&](const std::vector<int> &hNodes) {
        std::set<int> elems;
        for (int n : hNodes) elems.insert(g.nodes[n].atomicNumber);
        return static_cast<int>(elems.size());
    };
    auto altRank = [](int z) {
        switch (z) {
            case 9: return 1; case 17: return 2; case 35: return 3; case 53: return 4;
            case 8: return 5; case 16: return 6; case 34: return 7; case 52: return 8;
            case 7: return 9; case 15: return 10; default: return 99;
        }
    };
    auto getTopAltRank = [&](const std::vector<int> &hNodes) {
        int best = 99;
        for (int n : hNodes) best = std::min(best, altRank(g.nodes[n].atomicNumber));
        return best;
    };
    auto getOwnLocants = [](RingType t) -> std::vector<int> {
        switch (t) {
            case RingType::BENZENE: case RingType::CYCLOPENTADIENE: case RingType::CYCLOHEPTATRIENE:
            case RingType::PYRIDINE: case RingType::PYRROLE: case RingType::FURAN: case RingType::THIOPHENE:
            case RingType::SELENOPHENE: case RingType::TELLUROPHENE: case RingType::PHOSPHININE:
            case RingType::AZEPINE: case RingType::OXEPINE: case RingType::THIEPINE: case RingType::SELENEPINE:
            case RingType::TELLUREPINE: case RingType::PYRAN: case RingType::THIOPYRAN: return {1};
            case RingType::PYRIDAZINE: case RingType::ISOXAZOLE: case RingType::ISOTHIAZOLE:
            case RingType::PYRAZOLE: case RingType::ISOSELENAZOLE: return {1, 2};
            case RingType::PYRIMIDINE: case RingType::OXAZOLE: case RingType::THIAZOLE:
            case RingType::IMIDAZOLE: case RingType::SELENAZOLE: return {1, 3};
            case RingType::PYRAZINE: return {1, 4};
            default: return {};
        }
    };
    auto getRankHeteroDyn = [&](RingType t, const std::vector<int> &hNodes) {
        if (t != RingType::GENERAL_HETEROCYCLE) return getRankHetero(t);
        int best = 99;
        for (int n : hNodes) {
            int z = g.nodes[n].atomicNumber;
            int r = (z == 7) ? 1 : (z == 8) ? 2 : (z == 16) ? 3 : (z == 34) ? 4 : (z == 52) ? 5 : (z == 15) ? 6 : 99;
            if (r < best) best = r;
        }
        return best;
    };
    auto getNumHeteroDyn = [&](RingType t, const std::vector<int> &hNodes) {
        return (t != RingType::GENERAL_HETEROCYCLE) ? getNumHetero(t) : static_cast<int>(hNodes.size());
    };

    IntVecVec ownLocantsCacheDyn(N);
    std::vector<bool> ownLocantsCachedDyn(N, false);
    auto getOwnLocantsDyn = [&](RingType t, int idx) -> std::vector<int> {
        if (t != RingType::GENERAL_HETEROCYCLE) return getOwnLocants(t);
        if (ownLocantsCachedDyn[idx]) return ownLocantsCacheDyn[idx];
        const std::vector<int> &cyc = st.cyclesN[idx];
        const std::vector<int> &hNodes = st.rHeteroN[idx];
        int rSize = static_cast<int>(cyc.size());
        int minRank = 99;
        for (int n : hNodes) minRank = std::min(minRank, hwSeniorityRank(g.nodes[n].atomicNumber));
        std::vector<int> bestSet;
        for (int st2 = 0; st2 < rSize; ++st2) {
            if (hwSeniorityRank(g.nodes[cyc[st2]].atomicNumber) != minRank) continue;
            for (int dir = 0; dir < 2; ++dir) {
                std::vector<int> locs;
                for (int i = 0; i < rSize; ++i) {
                    int pos = dir == 0 ? (st2 + i) % rSize : (st2 - i + rSize) % rSize;
                    if (g.nodes[cyc[pos]].atomicNumber != 6) locs.push_back(i + 1);
                }
                if (bestSet.empty() || locs < bestSet) bestSet = locs;
            }
        }
        ownLocantsCacheDyn[idx] = bestSet;
        ownLocantsCachedDyn[idx] = true;
        return bestSet;
    };

    auto compareLinearRingSeniority = [&](int idx1, int idx2) -> int {
        RingType t1 = st.typesN[idx1], t2 = st.typesN[idx2];
        if (t1 != t2 || t1 == RingType::GENERAL_HETEROCYCLE) {
            int r1 = getRankHeteroDyn(t1, st.rHeteroN[idx1]), r2 = getRankHeteroDyn(t2, st.rHeteroN[idx2]);
            if (r1 != r2) return (r1 < r2) ? -1 : 1;
            int size1 = static_cast<int>(st.nodesN[idx1].size()), size2 = static_cast<int>(st.nodesN[idx2].size());
            if (size1 != size2) return (size1 > size2) ? -1 : 1;
            int nHet1 = getNumHeteroDyn(t1, st.rHeteroN[idx1]), nHet2 = getNumHeteroDyn(t2, st.rHeteroN[idx2]);
            if (nHet1 != nHet2) return (nHet1 > nHet2) ? -1 : 1;
            int v1 = getVariety(st.rHeteroN[idx1]), v2 = getVariety(st.rHeteroN[idx2]);
            if (v1 != v2) return (v1 > v2) ? -1 : 1;
            int alt1 = getTopAltRank(st.rHeteroN[idx1]), alt2 = getTopAltRank(st.rHeteroN[idx2]);
            if (alt1 != alt2) return (alt1 < alt2) ? -1 : 1;
            std::vector<int> own1 = getOwnLocantsDyn(t1, idx1), own2 = getOwnLocantsDyn(t2, idx2);
            if (own1 != own2) return (own1 < own2) ? -1 : 1;
        }
        return 0;
    };

    auto getTopo = [&](int root) {
        std::vector<int> depths(N, -1), qVec = {root}, counts(N + 1, 0);
        depths[root] = 0;
        int maxD = 0;
        for (size_t head = 0; head < qVec.size(); ++head) {
            int u = qVec[head];
            for (int v = 0; v < N; ++v) {
                if (st.shared[u][v] == 2 && depths[v] == -1) {
                    depths[v] = depths[u] + 1;
                    maxD = std::max(maxD, depths[v]);
                    counts[depths[v]]++;
                    qVec.push_back(v);
                }
            }
        }
        return std::make_pair(maxD, counts);
    };

    std::vector<std::pair<int, std::vector<int>>> allTopos(N);
    for (int i = 0; i < N; ++i) allTopos[i] = getTopo(i);

    st.bestRoots.clear();
    for (int root = 0; root < N; ++root) {
        if (st.bestRoots.empty()) {
            st.bestRoots.push_back(root);
        } else {
            int senCmp = compareLinearRingSeniority(root, st.bestRoots[0]);
            if (senCmp < 0) {
                st.bestRoots = {root};
            } else if (senCmp == 0) {
                const auto &topoR = allTopos[root];
                const auto &topoB = allTopos[st.bestRoots[0]];
                if (topoR.first < topoB.first) {
                    st.bestRoots = {root};
                } else if (topoR.first == topoB.first) {
                    bool better = false, worse = false;
                    for (size_t d = 1; d < topoR.second.size(); ++d) {
                        if (topoR.second[d] > topoB.second[d]) { better = true; break; }
                        if (topoR.second[d] < topoB.second[d]) { worse = true; break; }
                    }
                    if (better) st.bestRoots = {root};
                    else if (!worse) st.bestRoots.push_back(root);
                }
            }
        }
    }

    if (q.parentCtx) {
        st.principalRingAtomsSet.insert(q.parentCtx->principalRingAtoms.begin(),
                                        q.parentCtx->principalRingAtoms.end());
    }

    StereoByGraphMap fusedStereoPre;
    BondStereoMap fusedBondStereoPre;
    const std::set<int> fusedTraversed = collectFusedTraversedNodes(g, st.allSystemNodesUnion, q.freeValenceAtom, q.parentCtx);
    bool fusedStereoRefused = false;
    FusionStereoQuery sq{q.mol, g, q.indigoToGraphIdx, st.allSystemNodesUnion, &fusedTraversed, &fusedStereoRefused};
    computeStereoMapsForFusedImpl(sq, fusedStereoPre, fusedBondStereoPre);
    if (fusedStereoRefused) {
        st.fusedStereoRefused = true;
        return false;
    }

    std::set<int> scannedNodesPre;
    for (int i = 0; i < N; ++i) {
        for (int node : st.nodesN[i]) {
            if (!scannedNodesPre.insert(node).second) continue;
            const GraphNode &n = g.nodes[node];
            for (size_t j = 0; j < n.neighbors.size(); ++j) {
                int nei = n.neighbors[j];
                if (!st.allSystemNodesUnion.count(nei) && g.nodes[nei].atomicNumber != 1) {
                    if (node == q.freeValenceAtom) continue;
                    if (q.parentCtx && q.parentCtx->handledExocyclicNeighbors.count(nei)) continue;
                    if (N >= 2) {
                        QString subName = iupacNameFusedRingSubstituent({
                            g, node, nei, st.allSystemNodesUnion, st.allMoleculeRings, q.mol,
                            (q.parentCtx != nullptr || q.freeValenceAtom != -1),
                            fusedStereoPre, &st.fusedHandledStereoPre,
                            fusedBondStereoPre, &st.fusedHandledBondsPre});
                        if (subName.isEmpty()) st.hasUnsupportedSubstituentPre = true;
                        else st.collectedSubstituents.push_back({node, subName});
                    } else {
                        st.hasUnsupportedSubstituentPre = true;
                    }
                }
            }
        }
    }
    for (const auto &sub : st.collectedSubstituents) {
        st.substituentBearingNodes.insert(sub.first);
    }
    return true;
}

} // namespace iupac_fusion
