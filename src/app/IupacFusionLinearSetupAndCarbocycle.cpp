#include "IupacFusionInternal.h"
#include "FusionGraphContext.h"
#include "indigo.h"
#include <algorithm>
#include <set>
#include <utility>
#include <vector>

namespace iupac_fusion {

bool setupLinearChainAndCarbocycles(const FusionChainQuery &q, LinearFusionState &st, std::vector<RingSystemNameResult> &earlyOut) {
    const Graph &g = q.g;
    if (q.ringCount < 3) {
        earlyOut = {RingSystemNameResult{false, "Linear chain: no match", "", {}}};
        return false;
    }

    FusionGraphContext ctx(g, q.mol, q.ringSubsetOverride);
    const auto &sssrRings = ctx.sssrRings();
    if (ctx.allDisjoint()) {
        earlyOut = {RingSystemNameResult{false, "Linear chain: no match", "", {}}};
        return false;
    }

    int N = static_cast<int>(sssrRings.size());
    st.N = N;
    st.shared.assign(N, std::vector<int>(N, 0));
    st.sharedNodesPairs.assign(N, IntVecVec(N));
    for (int i = 0; i < N; ++i) {
        for (int j = i + 1; j < N; ++j) {
            for (int a : sssrRings[i]) {
                if (sssrRings[j].count(a) && q.indigoToGraphIdx.count(a)) {
                    int gn = q.indigoToGraphIdx.at(a);
                    st.sharedNodesPairs[i][j].push_back(gn);
                    st.sharedNodesPairs[j][i].push_back(gn);
                }
            }
            st.shared[i][j] = st.shared[j][i] = static_cast<int>(st.sharedNodesPairs[i][j].size());
        }
    }

    st.degree.assign(N, 0);
    bool validFusion = true;
    for (int i = 0; i < N; ++i) {
        for (int j = 0; j < N; ++j) {
            if (st.shared[i][j] == 2) st.degree[i]++;
            else if (st.shared[i][j] != 0) validFusion = false;
        }
    }

    st.ends = 0;
    st.centers = 0;
    for (int i = 0; i < N; ++i) {
        if (st.degree[i] == 1) st.ends++;
        else if (st.degree[i] == 2) st.centers++;
    }

    if (!validFusion || st.ends != 2 || st.centers != N - 2) {
        earlyOut = {RingSystemNameResult{false, "Linear chain: no match", "", {}}};
        return false;
    }

    st.nodesN.assign(N, {});
    for (int i = 0; i < N; ++i) {
        for (int a : sssrRings[i]) {
            if (q.indigoToGraphIdx.count(a)) st.nodesN[i].insert(q.indigoToGraphIdx.at(a));
        }
        st.allSystemNodesUnion.insert(st.nodesN[i].begin(), st.nodesN[i].end());
    }

    if (q.mol >= 0) {
        int sIter = indigoIterateSSSR(q.mol);
        if (sIter >= 0) {
            int subMol = 0;
            while ((subMol = indigoNext(sIter)) > 0) {
                std::set<int> rNodes;
                int aIter = indigoIterateAtoms(subMol);
                bool ringOk = (aIter >= 0);
                if (aIter >= 0) {
                    int aHandle = 0;
                    while ((aHandle = indigoNext(aIter)) > 0) {
                        int idx = indigoIndex(aHandle);
                        if (q.indigoToGraphIdx.count(idx)) rNodes.insert(q.indigoToGraphIdx.at(idx));
                        indigoFree(aHandle);
                    }
                    if (aHandle < 0) ringOk = false;
                    indigoFree(aIter);
                }
                indigoFree(subMol);
                if (!ringOk) { st.allMoleculeRings.clear(); break; }
                st.allMoleculeRings.push_back(std::move(rNodes));
            }
            if (subMol < 0) st.allMoleculeRings.clear();
            indigoFree(sIter);
        }
    }
    if (st.allMoleculeRings.empty()) {
        st.allMoleculeRings = st.nodesN;
    }

    st.cyclesN.assign(N, {});
    st.rHeteroN.assign(N, {});
    st.typesN.assign(N, RingType::BENZENE);
    st.classOkN.assign(N, false);
    st.heteroRingHasSaturatedAtom.assign(N, false);
    st.allClassified = true;

    for (int i = 0; i < N; ++i) {
        st.cyclesN[i] = buildGraphRingCycleSimple(g, st.nodesN[i]);
        for (int n : st.nodesN[i]) {
            if (g.nodes[n].atomicNumber != 6) st.rHeteroN[i].push_back(n);
        }
        if (st.cyclesN[i].size() == st.nodesN[i].size()) {
            QString d1, d2;
            BondPairVec ringIFusionBonds;
            for (int j = 0; j < N; ++j) {
                if (j != i && st.shared[i][j] == 2 && st.sharedNodesPairs[i][j].size() == 2) {
                    ringIFusionBonds.push_back({st.sharedNodesPairs[i][j][0], st.sharedNodesPairs[i][j][1]});
                }
            }

            if (st.rHeteroN[i].empty() && (st.nodesN[i].size() == 6 || (N == 3 && st.nodesN[i].size() == 7)) && N >= 3) {
                bool hasTripleInRing = false;
                for (size_t bi = 0; bi < st.cyclesN[i].size(); ++bi) {
                    int a = st.cyclesN[i][bi];
                    int b2 = st.cyclesN[i][(bi + 1) % st.cyclesN[i].size()];
                    for (size_t ni = 0; ni < g.nodes[a].neighbors.size(); ++ni) {
                        if (g.nodes[a].neighbors[ni] == b2 && g.nodes[a].bondOrders[ni] == 3) {
                            hasTripleInRing = true;
                        }
                    }
                }
                if (!hasTripleInRing) {
                    int rSzC = static_cast<int>(st.nodesN[i].size());
                    st.typesN[i] = (rSzC == 5) ? RingType::CYCLOPENTADIENE
                                 : ((rSzC == 7) ? RingType::CYCLOHEPTATRIENE : RingType::BENZENE);
                    st.classOkN[i] = true;

                    std::vector<int> ringSingleNodes;
                    for (size_t bi = 0; bi < st.cyclesN[i].size(); ++bi) {
                        int node = st.cyclesN[i][bi];
                        int prevNode = st.cyclesN[i][(bi - 1 + st.cyclesN[i].size()) % st.cyclesN[i].size()];
                        int nextNode = st.cyclesN[i][(bi + 1) % st.cyclesN[i].size()];
                        bool bothSingle = true;
                        for (int neigh : {prevNode, nextNode}) {
                            int order = -1;
                            for (size_t ni = 0; ni < g.nodes[node].neighbors.size(); ++ni) {
                                if (g.nodes[node].neighbors[ni] == neigh) {
                                    order = g.nodes[node].bondOrders[ni];
                                    break;
                                }
                            }
                            if (order != 1) bothSingle = false;
                        }
                        if (bothSingle) ringSingleNodes.push_back(node);
                    }
                    if (rSzC == 6 || ringSingleNodes.size() % 2 == 0) {
                        for (int hn : ringSingleNodes) st.hydroPositionNodes.insert(hn);
                    } else if (ringSingleNodes.size() == 3) {
                        std::set<int> rSet(ringSingleNodes.begin(), ringSingleNodes.end());
                        std::vector<int> adjPair;
                        for (size_t si = 0; si < st.cyclesN[i].size(); ++si) {
                            int u = st.cyclesN[i][si];
                            int v = st.cyclesN[i][(si + 1) % st.cyclesN[i].size()];
                            if (rSet.count(u) && rSet.count(v)) { adjPair = {u, v}; break; }
                        }
                        if (adjPair.size() == 2) {
                            st.hydroPositionNodes.insert(adjPair[0]);
                            st.hydroPositionNodes.insert(adjPair[1]);
                        }
                    }
                }
            } else {
                MonocyclicHeteroOptions mhOpts;
                mhOpts.allowSaturated = true;
                mhOpts.fusionBonds = ringIFusionBonds;
                st.classOkN[i] = classifyMonocyclicHeteroRing(
                    g, st.rHeteroN[i], static_cast<int>(st.nodesN[i].size()),
                    st.cyclesN[i], st.typesN[i], d1, d2, mhOpts);
                if (st.classOkN[i]) {
                    for (size_t bi = 0; bi < st.cyclesN[i].size(); ++bi) {
                        int node = st.cyclesN[i][bi];
                        if (g.nodes[node].atomicNumber != 6) continue;
                        int prevNode = st.cyclesN[i][(bi - 1 + st.cyclesN[i].size()) % st.cyclesN[i].size()];
                        int nextNode = st.cyclesN[i][(bi + 1) % st.cyclesN[i].size()];
                        bool bothSingle = true;
                        for (int neigh : {prevNode, nextNode}) {
                            int order = -1;
                            for (size_t ni = 0; ni < g.nodes[node].neighbors.size(); ++ni) {
                                if (g.nodes[node].neighbors[ni] == neigh) {
                                    order = g.nodes[node].bondOrders[ni];
                                    break;
                                }
                            }
                            if (order != 1) bothSingle = false;
                        }
                        if (bothSingle) { st.heteroRingHasSaturatedAtom[i] = true; break; }
                    }
                }
            }
        }
        if (!st.classOkN[i]) st.allClassified = false;
    }
    return true;
}

} // namespace iupac_fusion
