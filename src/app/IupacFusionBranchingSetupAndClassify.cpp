#include "IupacFusionInternal.h"
#include "FusionGraphContext.h"
#include "indigo.h"
#include <algorithm>
#include <functional>
#include <map>
#include <set>
#include <utility>
#include <vector>

namespace iupac_fusion {

BranchingSaturationResult modelBranchingSystemSaturation(
    const Graph &g,
    const RingNodeSetVec &nodesN_d,
    const std::set<int> &allSystemNodes,
    int freeValenceAtom,
    const FusedParentContext *parentCtx) {
    BranchingSaturationResult result;
    if (nodesN_d.empty()) return result;

    std::vector<int> V(allSystemNodes.begin(), allSystemNodes.end());
    int numV = static_cast<int>(V.size());
    std::map<int, int> vToLocal;
    for (int i = 0; i < numV; ++i) vToLocal[V[i]] = i;

    BondPairVec E;
    std::vector<int> edgeBondOrder;
    for (const auto &gb : g.bonds) {
        if (allSystemNodes.count(gb.u) && allSystemNodes.count(gb.v)) {
            E.push_back({vToLocal[gb.u], vToLocal[gb.v]});
            edgeBondOrder.push_back(gb.order);
        }
    }

    std::vector<int> capacity(numV, 0);
    for (int i = 0; i < numV; ++i) {
        int v = V[i];
        int z = g.nodes[v].atomicNumber;
        bool hasExoDouble = false;
        bool hasExoSingle = false;
        for (size_t ni = 0; ni < g.nodes[v].neighbors.size(); ++ni) {
            int nei = g.nodes[v].neighbors[ni];
            if (!allSystemNodes.count(nei) && g.nodes[nei].atomicNumber != 1) {
                if (v == freeValenceAtom) continue;
                if (parentCtx && parentCtx->handledExocyclicNeighbors.count(nei)) continue;
                int order = g.nodes[v].bondOrders[ni];
                if (order >= 2) hasExoDouble = true;
                else hasExoSingle = true;
            }
        }
        if (z == 8 || z == 16 || z == 34 || z == 52) {
            capacity[i] = 0;
        } else if (hasExoDouble) {
            capacity[i] = 0;
        } else if (z == 6) {
            capacity[i] = 1;
        } else if (z == 7) {
            int ringDegree = 0;
            for (const auto &e : E) {
                if (e.first == i || e.second == i) ringDegree++;
            }
            capacity[i] = (ringDegree >= 3 || hasExoSingle) ? 0 : 1;
        } else {
            capacity[i] = 1;
        }
    }

    std::vector<int> candEdges;
    for (size_t ei = 0; ei < E.size(); ++ei) {
        if (capacity[E[ei].first] >= 1 && capacity[E[ei].second] >= 1) {
            candEdges.push_back(static_cast<int>(ei));
        }
    }

    std::vector<bool> matched(numV, false);
    std::vector<int> currentMatching;
    int maxMatchingSize = 0;
    IntVecVec allMaxMatchings;
    int matchSteps = 0;
    constexpr int kMaxMatchSteps = 32768;
    constexpr size_t kMaxSavedMatchings = 1024;

    std::function<void(int)> dfsMatch = [&](int edgeIdx) {
        if (++matchSteps > kMaxMatchSteps) return;
        if (edgeIdx == static_cast<int>(candEdges.size())) {
            int sz = static_cast<int>(currentMatching.size());
            if (sz > maxMatchingSize) {
                maxMatchingSize = sz;
                allMaxMatchings.clear();
                allMaxMatchings.push_back(currentMatching);
            } else if (sz == maxMatchingSize && sz > 0 && allMaxMatchings.size() < kMaxSavedMatchings) {
                allMaxMatchings.push_back(currentMatching);
            }
            return;
        }
        int unmatchedCap1 = 0;
        for (int vi = 0; vi < numV; ++vi) {
            if (capacity[vi] >= 1 && !matched[vi]) unmatchedCap1++;
        }
        if (static_cast<int>(currentMatching.size()) + (unmatchedCap1 / 2) < maxMatchingSize) return;

        int ei = candEdges[edgeIdx];
        int u = E[ei].first, w = E[ei].second;
        if (!matched[u] && !matched[w]) {
            matched[u] = matched[w] = true;
            currentMatching.push_back(ei);
            dfsMatch(edgeIdx + 1);
            currentMatching.pop_back();
            matched[u] = matched[w] = false;
        }
        int remainingEdges = static_cast<int>(candEdges.size()) - 1 - edgeIdx;
        if (static_cast<int>(currentMatching.size()) + remainingEdges >= maxMatchingSize) {
            dfsMatch(edgeIdx + 1);
        }
    };

    dfsMatch(0);

    if (maxMatchingSize > 0 && !allMaxMatchings.empty()) {
        std::set<int> unmatchedInAny;
        for (const auto &m : allMaxMatchings) {
            std::vector<bool> mMatched(numV, false);
            for (int ei : m) {
                mMatched[E[ei].first] = true;
                mMatched[E[ei].second] = true;
            }
            for (int i = 0; i < numV; ++i) {
                if (capacity[i] == 1 && !mMatched[i]) unmatchedInAny.insert(V[i]);
            }
        }
        for (int node : unmatchedInAny) result.indicatedHCandidates.push_back(node);
    }

    for (int i = 0; i < numV; ++i) {
        int v = V[i];
        int z = g.nodes[v].atomicNumber;
        if (z == 8 || z == 16 || z == 34 || z == 52) continue;
        if (z == 7) {
            int ringDeg = 0;
            for (const auto &e : E) {
                if (e.first == i || e.second == i) ringDeg++;
            }
            if (ringDeg >= 3) continue;
        }
        bool hasExoDouble = false;
        for (size_t ni = 0; ni < g.nodes[v].neighbors.size(); ++ni) {
            int nei = g.nodes[v].neighbors[ni];
            if (!allSystemNodes.count(nei) && g.nodes[nei].atomicNumber != 1) {
                if (v == freeValenceAtom) continue;
                if (parentCtx && parentCtx->handledExocyclicNeighbors.count(nei)) continue;
                if (g.nodes[v].bondOrders[ni] >= 2) hasExoDouble = true;
            }
        }
        if (hasExoDouble) continue;

        bool allRingBondsSingle = true;
        for (size_t ei = 0; ei < E.size(); ++ei) {
            if ((E[ei].first == i || E[ei].second == i) && edgeBondOrder[ei] != 1) {
                allRingBondsSingle = false;
                break;
            }
        }
        if (allRingBondsSingle) result.hydroNodes.insert(v);
    }

    result.success = true;
    return result;
}

bool setupAndClassifyBranchingRings(const FusionChainQuery &q, BranchingFusionState &st, std::vector<RingSystemNameResult> &earlyOut) {
    const Graph &g = q.g;
    FusionGraphContext ctx(g, q.mol, q.ringSubsetOverride);
    const auto &sssrRings = ctx.sssrRings();
    if (ctx.allDisjoint()) {
        earlyOut = {RingSystemNameResult{false, "Branching fusion: no match", "", {}}};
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

    std::vector<int> degree(N, 0);
    bool validFusion = true;
    for (int i = 0; i < N; ++i) {
        for (int j = 0; j < N; ++j) {
            if (st.shared[i][j] == 2) degree[i]++;
            else if (st.shared[i][j] != 0) validFusion = false;
        }
    }

    bool hasBranching = false;
    for (int i = 0; i < N; ++i) {
        if (degree[i] > 2) hasBranching = true;
    }

    if (validFusion && hasBranching) {
        std::map<int, int> atomRingMembership;
        int orthoEdgeDoubled = 0;
        for (int i = 0; i < N; ++i) {
            orthoEdgeDoubled += degree[i];
            for (int a : sssrRings[i]) {
                if (++atomRingMembership[a] >= 3) { validFusion = false; break; }
            }
            if (!validFusion) break;
        }
        if ((orthoEdgeDoubled / 2) >= N) validFusion = false;
    }

    if (!validFusion || !hasBranching) {
        earlyOut = {RingSystemNameResult{false, "Branching fusion: no match", "", {}}};
        return false;
    }

    FusedRingSystemInput detectedInput = detectFusedRingDirections(q.mol, q.ringSubsetOverride);
    if (!detectedInput.interiorAtoms.empty()) {
        earlyOut = {RingSystemNameResult{false, "Branching fusion: no match", "", {}}};
        return false;
    }
    if (detectedInput.ringSizes.empty()) {
        earlyOut = {RingSystemNameResult{false, "Fused, bridged, spiro, or multiple ring systems are not supported in Phase 2.", "", {}}};
        return false;
    }

    st.detectedInputGraph = detectedInput;
    for (auto &ring : st.detectedInputGraph.ringAtoms) {
        std::set<int> converted;
        for (int idx : ring) {
            if (q.indigoToGraphIdx.count(idx)) converted.insert(q.indigoToGraphIdx.at(idx));
        }
        ring = converted;
    }
    for (auto &cyc : st.detectedInputGraph.ringDirectedCycles) {
        for (int &idx : cyc) {
            if (q.indigoToGraphIdx.count(idx)) idx = q.indigoToGraphIdx.at(idx);
        }
    }

    FusedRingOrientationResult orientation = computePreferredOrientation(st.detectedInputGraph);
    if (!orientation.success) {
        earlyOut = {RingSystemNameResult{false, orientation.error.c_str(), "", {}}};
        return false;
    }

    int N_d = static_cast<int>(st.detectedInputGraph.ringAtoms.size());
    st.N_d = N_d;
    st.nodesN_d.assign(N_d, {});
    st.cyclesN_d.assign(N_d, {});
    st.typesN_d.assign(N_d, RingType::BENZENE);
    st.rHeteroN_d.assign(N_d, {});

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

    for (int i = 0; i < N_d; ++i) st.nodesN_d[i] = st.detectedInputGraph.ringAtoms[i];
    if (st.allMoleculeRings.empty()) st.allMoleculeRings = st.nodesN_d;

    for (int i = 0; i < N_d; ++i) {
        st.cyclesN_d[i] = buildGraphRingCycleSimple(g, st.nodesN_d[i]);
        for (int n : st.nodesN_d[i]) {
            if (g.nodes[n].atomicNumber != 6) st.rHeteroN_d[i].push_back(n);
        }
        BondPairVec ringIFusionBonds;
        for (int j = 0; j < N_d; ++j) {
            if (j == i) continue;
            std::vector<int> sharedPair;
            for (int a : st.nodesN_d[i]) {
                if (st.nodesN_d[j].count(a)) sharedPair.push_back(a);
            }
            if (sharedPair.size() == 2) ringIFusionBonds.push_back({sharedPair[0], sharedPair[1]});
        }
        if (st.cyclesN_d[i].size() != st.nodesN_d[i].size()) {
            earlyOut = {RingSystemNameResult{false, "Failed to build cycle for ring in branching system.", "", {}}};
            return false;
        }
        QString d1, d2;
        MonocyclicHeteroOptions mhOpts;
        mhOpts.allowSaturated = true;
        mhOpts.fusionBonds = ringIFusionBonds;
        bool classOk = classifyMonocyclicHeteroRing(
            g, st.rHeteroN_d[i], static_cast<int>(st.nodesN_d[i].size()),
            st.cyclesN_d[i], st.typesN_d[i], d1, d2, mhOpts);
        if (!classOk && st.rHeteroN_d[i].empty()) {
            int ringSize = static_cast<int>(st.nodesN_d[i].size());
            bool allAromatic = true, allSingle = true, hasDouble = false, hasTriple = false;
            for (const auto &gb : g.bonds) {
                if (st.nodesN_d[i].count(gb.u) && st.nodesN_d[i].count(gb.v)) {
                    bool isAromaticFusionBond = false;
                    if (gb.order == 4) {
                        for (const auto &fb : ringIFusionBonds) {
                            if ((fb.first == gb.u && fb.second == gb.v) || (fb.first == gb.v && fb.second == gb.u)) {
                                isAromaticFusionBond = true;
                                break;
                            }
                        }
                    }
                    if (isAromaticFusionBond) continue;
                    if (gb.order != 4) allAromatic = false;
                    if (gb.order != 1) allSingle = false;
                    if (gb.order == 2) hasDouble = true;
                    if (gb.order == 3) hasTriple = true;
                }
            }
            if (!hasTriple) {
                if (ringSize == 6 && (allAromatic || (!allSingle && !hasDouble))) {
                    st.typesN_d[i] = RingType::BENZENE;
                    classOk = true;
                } else if (allSingle) {
                    st.typesN_d[i] = RingType::CYCLOALKANE;
                    classOk = true;
                } else {
                    st.typesN_d[i] = RingType::CYCLOALKENE;
                    classOk = true;
                }
            }
        }
        if (!classOk) {
            earlyOut = {RingSystemNameResult{false, "Failed to classify ring type in branching system.", "", {}}};
            return false;
        }
    }
    return true;
}

} // namespace iupac_fusion
