#include "IupacFusionInternal.h"
#include "NamingValidation.h"
#include "PeripheralNumbering.h"
#include <set>
#include <vector>

namespace iupac_fusion {

BuiltFusedInput buildLinearFusedSystemInput(const Graph &g, const LinearFusionState &st) {
    const int N = st.N;
    FusedRingSystemInput input;
    input.ringSizes.resize(N);
    input.ringDirectedCycles.resize(N);
    for (int i = 0; i < N; ++i) {
        input.ringSizes[i] = static_cast<int>(st.nodesN[i].size());
    }
    input.ringAtoms = st.nodesN;

    auto buildGraphRingCycle = [&](const std::set<int> &rNodes, int u, int v) {
        std::vector<int> cyc = {u, v};
        int prev = u, curr = v;
        while (cyc.size() < rNodes.size()) {
            int nxt = -1;
            for (int nei : g.nodes[curr].neighbors) {
                if (rNodes.count(nei) && nei != prev) { nxt = nei; break; }
            }
            if (nxt == -1) break;
            cyc.push_back(nxt);
            prev = curr;
            curr = nxt;
        }
        return cyc;
    };

    IntVecVec rAdj(N);
    for (int i = 0; i < N; ++i) {
        for (int j = i + 1; j < N; ++j) {
            if (st.shared[i][j] == 2 && st.sharedNodesPairs[i][j].size() == 2) {
                rAdj[i].push_back(j);
                rAdj[j].push_back(i);
            }
        }
    }
    int rootR = 0;
    for (int i = 0; i < N; ++i) {
        if (rAdj[i].size() <= 1) { rootR = i; break; }
    }
    bool treeOk = !rAdj[rootR].empty();
    if (treeOk) {
        std::vector<bool> visR(N, false);
        visR[rootR] = true;
        int firstNei = rAdj[rootR][0];
        struct QItem { int r; int u; int v; };
        std::vector<QItem> bfsQ = {{rootR, st.sharedNodesPairs[rootR][firstNei][0], st.sharedNodesPairs[rootR][firstNei][1]}};
        for (size_t qi = 0; qi < bfsQ.size(); ++qi) {
            QItem cur = bfsQ[qi];
            std::vector<int> cyc = buildGraphRingCycle(st.nodesN[cur.r], cur.u, cur.v);
            if (cyc.size() != st.nodesN[cur.r].size()) { treeOk = false; break; }
            input.ringDirectedCycles[cur.r] = cyc;
            for (int nextR : rAdj[cur.r]) {
                if (visR[nextR]) continue;
                visR[nextR] = true;
                int bhA = st.sharedNodesPairs[cur.r][nextR][0];
                int bhB = st.sharedNodesPairs[cur.r][nextR][1];
                int kFound = -1, outU = -1, outV = -1;
                for (size_t c = 0; c < cyc.size(); ++c) {
                    int c1 = cyc[c], c2 = cyc[(c + 1) % cyc.size()];
                    if ((c1 == bhA && c2 == bhB) || (c1 == bhB && c2 == bhA)) {
                        kFound = static_cast<int>(c);
                        outU = c1;
                        outV = c2;
                        break;
                    }
                }
                if (kFound == -1) { treeOk = false; break; }
                input.fusions.push_back({cur.r, nextR, CycleEdgeIndex(kFound)});
                bfsQ.push_back({nextR, outV, outU});
            }
            if (!treeOk) break;
        }
        if (bfsQ.size() != static_cast<size_t>(N)) treeOk = false;
    }
    if (!treeOk || !validateFusionInput(g, input)) return {false, FusedRingSystemInput{}};
    return {true, input};
}

bool precompLinearAndCheckRetained(const FusionChainQuery &q, LinearFusionState &st, std::vector<RingSystemNameResult> &earlyOut) {
    const Graph &g = q.g;
    const int N = st.N;

    if (N >= 4 && !st.hasUnsupportedSubstituentPre) {
        bool hasFusionHeteroN4 = false;
        for (int ii = 0; ii < N && !hasFusionHeteroN4; ++ii) {
            for (int jj = ii + 1; jj < N; ++jj) {
                if (st.shared[ii][jj] == 2) {
                    for (int bh : st.sharedNodesPairs[ii][jj]) {
                        if (g.nodes[bh].atomicNumber != 6) { hasFusionHeteroN4 = true; break; }
                    }
                }
            }
        }
        BuiltFusedInput built = buildLinearFusedSystemInput(g, st);
        if (built.first) {
            st.periphMapN4Precomp = computePeripheralNumberingGeneral(
                g, built.second, st.substituentBearingNodes, st.hydroPositionNodes,
                &st.tiedPeriphMaps, hasFusionHeteroN4, st.principalRingAtomsSet);
        }
        if (!st.periphMapN4Precomp.empty()) {
            st.periphMapN4PrecompValid = true;
        }
        if (st.tiedPeriphMaps.empty() && st.periphMapN4PrecompValid) {
            st.tiedPeriphMaps.push_back(st.periphMapN4Precomp);
        }
    }

    for (int i = 0; i < N; ++i) {
        LinearCandArgs ca{st.typesN[i], st.rHeteroN[i], static_cast<int>(st.nodesN[i].size()),
                          st.cyclesN[i], st.periphMapN4Precomp, N, st.periphMapN4PrecompValid};
        if (buildLinearRingCandidates(g, ca).empty()) {
            earlyOut = {RingSystemNameResult{false, "Linear chain: no match", "", {}}};
            return false;
        }
    }

    if (st.hasUnsupportedSubstituentPre) {
        earlyOut = {RingSystemNameResult{false, "Substituents on fused ring systems named via this mechanism are not yet supported.", "", {}}};
        return false;
    }

    if (N == 3 && st.ends == 2 && st.centers == 1 && st.hydroPositionNodes.empty() &&
        (q.freeValenceAtom != -1 || (st.collectedSubstituents.empty() && q.extraSubstituents.empty() && st.principalRingAtomsSet.empty()))) {
        int centerIdx = -1;
        std::vector<int> endIndices;
        for (int i = 0; i < N; ++i) {
            if (st.degree[i] == 2) centerIdx = i;
            else if (st.degree[i] == 1) endIndices.push_back(i);
        }
        if (centerIdx != -1 && endIndices.size() == 2) {
            int end1 = endIndices[0], end2 = endIndices[1];
            if (st.typesN[end1] == RingType::BENZENE && st.typesN[end2] == RingType::BENZENE) {
                if (st.typesN[centerIdx] == RingType::PYRIDINE) {
                    bool isLinearAcridine = true;
                    const auto &cCyc = st.cyclesN[centerIdx];
                    int cSz = static_cast<int>(cCyc.size());
                    for (int ci = 0; ci < cSz; ++ci) {
                        int u = cCyc[ci], v = cCyc[(ci + 1) % cSz];
                        if ((st.nodesN[end1].count(u) && st.nodesN[end2].count(v)) ||
                            (st.nodesN[end2].count(u) && st.nodesN[end1].count(v))) {
                            isLinearAcridine = false;
                            break;
                        }
                    }
                    if (isLinearAcridine) {
                        if (q.freeValenceAtom != -1) {
                            earlyOut = {RingSystemNameResult{false, "", "", {}}};
                            return false;
                        }
                        if (st.collectedSubstituents.empty() && q.extraSubstituents.empty() && st.principalRingAtomsSet.empty()) {
                            earlyOut = {RingSystemNameResult{true, "", "acridine", {}}};
                            return false;
                        }
                    }
                } else if (st.typesN[centerIdx] == RingType::PYRROLE) {
                    earlyOut = {RingSystemNameResult{false, "", "", {}}};
                    return false;
                }
            }
        }
    }

    int cpCount = 0, benzoCount = 0;
    for (int i = 0; i < N; ++i) {
        if (st.typesN[i] == RingType::CYCLOPENTADIENE) cpCount++;
        else if (st.typesN[i] == RingType::BENZENE) benzoCount++;
    }
    if (N == 3 && cpCount == 1 && benzoCount == 2 && st.hydroPositionNodes.empty()) {
        int cpIdx = -1;
        for (int i = 0; i < N; ++i) if (st.typesN[i] == RingType::CYCLOPENTADIENE) { cpIdx = i; break; }
        if (cpIdx != -1) {
            bool fusedToCp[3] = {false, false, false};
            for (int i = 0; i < N; ++i) {
                for (int j = i + 1; j < N; ++j) {
                    if (st.shared[i][j] == 2) {
                        if (i == cpIdx) fusedToCp[j] = true;
                        if (j == cpIdx) fusedToCp[i] = true;
                    }
                }
            }
            int benzoFusedToCp = 0;
            for (int i = 0; i < N; ++i) if (i != cpIdx && st.typesN[i] == RingType::BENZENE && fusedToCp[i]) benzoFusedToCp++;
            if (benzoFusedToCp == 2) {
                bool hasNonHSubstituent = false;
                for (int i = 0; i < N && !hasNonHSubstituent; ++i) {
                    for (int node : st.nodesN[i]) {
                        for (int neighbor : g.nodes[node].neighbors) {
                            bool inAnyRing = false;
                            for (int r = 0; r < N; ++r) {
                                if (st.nodesN[r].count(neighbor)) { inAnyRing = true; break; }
                            }
                            if (!inAnyRing && g.nodes[neighbor].atomicNumber != 1) {
                                hasNonHSubstituent = true;
                                break;
                            }
                        }
                        if (hasNonHSubstituent) break;
                    }
                }
                if (!hasNonHSubstituent) {
                    earlyOut = {RingSystemNameResult{true, "", "9H-fluorene", {}}};
                    return false;
                }
            }
        }
    }

    bool allCarbocyclic = true;
    int sevenMemberedCount = 0;
    for (int i = 0; i < N; ++i) {
        if (st.typesN[i] == RingType::CYCLOHEPTATRIENE) sevenMemberedCount++;
        for (int node : st.nodesN[i]) {
            if (g.nodes[node].atomicNumber != 6) { allCarbocyclic = false; break; }
        }
        if (!allCarbocyclic) break;
    }
    if (allCarbocyclic && !(N == 3 && sevenMemberedCount == 1)) {
        earlyOut = {RingSystemNameResult{false, "All-carbon fused ring systems (e.g. anthracene, phenanthrene, benzo[c]cycloheptatriene) have mandatory Blue Book retained names; systematic fusion nomenclature via this mechanism is not applicable.", "", {}}};
        return false;
    }
    return true;
}

} // namespace iupac_fusion
