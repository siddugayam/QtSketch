#include "IupacFusionInternal.h"
#include "FusionConstruction.h"
#include "PeripheralNumbering.h"
#include <queue>
#include <set>
#include <vector>

namespace iupac_fusion {

static bool isBranchingAllowedType(RingType t) {
    return t == RingType::BENZENE || t == RingType::FURAN || t == RingType::THIOPHENE ||
           t == RingType::PYRIDINE || t == RingType::PYRIMIDINE ||
           t == RingType::PYRIDAZINE || t == RingType::PYRAZINE ||
           t == RingType::OXAZOLE || t == RingType::ISOXAZOLE ||
           t == RingType::THIAZOLE || t == RingType::ISOTHIAZOLE ||
           t == RingType::SELENAZOLE || t == RingType::ISOSELENAZOLE ||
           t == RingType::PYRROLE || t == RingType::IMIDAZOLE ||
           t == RingType::PYRAZOLE || t == RingType::SELENOPHENE ||
           t == RingType::TELLUROPHENE || t == RingType::PHOSPHININE ||
           t == RingType::CYCLOPENTADIENE || t == RingType::CYCLOHEPTATRIENE ||
           t == RingType::AZEPINE || t == RingType::OXEPINE ||
           t == RingType::THIEPINE || t == RingType::SELENEPINE ||
           t == RingType::TELLUREPINE || t == RingType::GENERAL_HETEROCYCLE ||
           t == RingType::PIPERIDINE || t == RingType::PYRROLIDINE ||
           t == RingType::TETRAHYDROFURAN || t == RingType::TETRAHYDROTHIOPHENE ||
           t == RingType::PYRAZOLIDINE || t == RingType::ISOXAZOLIDINE ||
           t == RingType::ISOTHIAZOLIDINE || t == RingType::IMIDAZOLIDINE ||
           t == RingType::OXAZOLIDINE || t == RingType::THIAZOLIDINE ||
           t == RingType::CYCLOALKANE || t == RingType::CYCLOALKENE ||
           t == RingType::PYRAN || t == RingType::THIOPYRAN ||
           t == RingType::PIPERAZINE || t == RingType::MORPHOLINE ||
           t == RingType::THIOMORPHOLINE;
}

bool prepareBranchingParentAndTree(const FusionChainQuery &q, BranchingFusionState &st, std::vector<RingSystemNameResult> &earlyOut) {
    const Graph &g = q.g;
    const int N_d = st.N_d;

    for (int i = 0; i < N_d; ++i) {
        if (!isBranchingAllowedType(st.typesN_d[i])) {
            earlyOut = {RingSystemNameResult{false, "Ring type not supported in branching system.", "", {}}};
            return false;
        }
        if (st.typesN_d[i] == RingType::GENERAL_HETEROCYCLE &&
            isOxineAzineExcluded(g, st.rHeteroN_d[i], static_cast<int>(st.nodesN_d[i].size()))) {
            earlyOut = {RingSystemNameResult{false, "Ring type not supported in branching system.", "", {}}};
            return false;
        }
    }

    for (const auto &ringNodes : st.nodesN_d) {
        st.allSystemNodesUnion.insert(ringNodes.begin(), ringNodes.end());
    }

    st.satModel = modelBranchingSystemSaturation(
        g, st.nodesN_d, st.allSystemNodesUnion, q.freeValenceAtom, q.parentCtx);

    if (!st.satModel.hydroNodes.empty()) {
        for (int i = 0; i < N_d; ++i) {
            if (st.typesN_d[i] == RingType::CYCLOALKANE || st.typesN_d[i] == RingType::CYCLOALKENE) {
                const size_t sz = st.nodesN_d[i].size();
                if (sz == 6) st.typesN_d[i] = RingType::BENZENE;
                else if (sz == 5) st.typesN_d[i] = RingType::CYCLOPENTADIENE;
                else if (sz == 7) st.typesN_d[i] = RingType::CYCLOHEPTATRIENE;
                else {
                    earlyOut = {RingSystemNameResult{false, "Ring type not supported in branching system.", "", {}}};
                    return false;
                }
            } else if (st.typesN_d[i] == RingType::PIPERIDINE) st.typesN_d[i] = RingType::PYRIDINE;
            else if (st.typesN_d[i] == RingType::PIPERAZINE) st.typesN_d[i] = RingType::PYRAZINE;
            else if (st.typesN_d[i] == RingType::PYRROLIDINE) st.typesN_d[i] = RingType::PYRROLE;
            else if (st.typesN_d[i] == RingType::TETRAHYDROFURAN) st.typesN_d[i] = RingType::FURAN;
            else if (st.typesN_d[i] == RingType::TETRAHYDROTHIOPHENE) st.typesN_d[i] = RingType::THIOPHENE;
            else if (st.typesN_d[i] == RingType::MORPHOLINE || st.typesN_d[i] == RingType::THIOMORPHOLINE ||
                       st.typesN_d[i] == RingType::GENERAL_HETEROCYCLE) {
                RingType mancudeType;
                QString mancudeNameRoot;
                if (classifyMancudeFusionComponent(g, st.rHeteroN_d[i], static_cast<int>(st.nodesN_d[i].size()), st.cyclesN_d[i], mancudeType, mancudeNameRoot)) {
                    st.typesN_d[i] = mancudeType;
                }
            }
        }
    }

    for (int i = 0; i < N_d; ++i) {
        if (st.typesN_d[i] != RingType::TETRAHYDROTHIOPHENE || st.rHeteroN_d[i].size() != 1) continue;
        const int sNode = st.rHeteroN_d[i][0];
        if (g.nodes[sNode].atomicNumber != 16) continue;
        bool hasExoDblO = false;
        for (size_t k = 0; k < g.nodes[sNode].neighbors.size(); ++k) {
            int nei = g.nodes[sNode].neighbors[k];
            if (!st.nodesN_d[i].count(nei) && g.nodes[sNode].bondOrders[k] == 2 &&
                g.nodes[nei].atomicNumber == 8 && g.nodes[nei].neighbors.size() == 1) {
                hasExoDblO = true;
                break;
            }
        }
        if (!hasExoDblO) continue;
        bool allCarbonsUnsat = true;
        for (int u : st.nodesN_d[i]) {
            if (g.nodes[u].atomicNumber != 6) continue;
            bool hasUnsatRingBond = false;
            for (size_t k = 0; k < g.nodes[u].neighbors.size(); ++k) {
                int v = g.nodes[u].neighbors[k];
                if (st.nodesN_d[i].count(v) && (g.nodes[u].bondOrders[k] == 2 || g.nodes[u].bondOrders[k] == 4)) {
                    hasUnsatRingBond = true;
                    break;
                }
            }
            if (!hasUnsatRingBond) { allCarbonsUnsat = false; break; }
        }
        if (allCarbonsUnsat) st.typesN_d[i] = RingType::THIOPHENE;
    }

    bool hasAnyExocyclicSubstituent = false;
    for (int node : st.allSystemNodesUnion) {
        for (int nei : g.nodes[node].neighbors) {
            if (!st.allSystemNodesUnion.count(nei) && g.nodes[nei].atomicNumber != 1 && node != q.freeValenceAtom) {
                hasAnyExocyclicSubstituent = true;
                break;
            }
        }
        if (hasAnyExocyclicSubstituent) break;
    }

    if (st.satModel.hydroNodes.empty()) {
        bool allBenzeneBranching = true;
        for (int i = 0; i < N_d; ++i) {
            if (st.typesN_d[i] != RingType::BENZENE) { allBenzeneBranching = false; break; }
        }
        if (allBenzeneBranching) {
            const bool isBareStandalone = !hasAnyExocyclicSubstituent && q.freeValenceAtom < 0 &&
                                          q.extraSubstituents.empty() && !q.parentCtx && !q.omitPrefixInBaseName;
            if (isBareStandalone) {
                std::vector<int> ringDegree(N_d, 0);
                for (const auto &f : st.detectedInputGraph.fusions) {
                    ringDegree[f.ring1]++;
                    ringDegree[f.ring2]++;
                }
                int degree3Count = 0, degree1Count = 0;
                for (int i = 0; i < N_d; ++i) {
                    if (ringDegree[i] == 3) degree3Count++;
                    else if (ringDegree[i] == 1) degree1Count++;
                }
                if (N_d == 4 && degree3Count == 1 && degree1Count == 3) {
                    earlyOut = {RingSystemNameResult{true, "", "triphenylene", {}}};
                    return false;
                }
            }
            earlyOut = {RingSystemNameResult{false, "This all-carbocyclic branching ring system may require a retained name not yet recognized by this mechanism.", "", {}}};
            return false;
        }
    }

    bool hasUnsupportedSubstituent = false;
    StereoByGraphMap branchingStereo;
    BondStereoMap branchingBondStereo;
    const std::set<int> branchingTraversed = collectFusedTraversedNodes(g, st.allSystemNodesUnion, q.freeValenceAtom, q.parentCtx);
    bool branchingStereoRefused = false;
    FusionStereoQuery sq{q.mol, g, q.indigoToGraphIdx, st.allSystemNodesUnion, &branchingTraversed, &branchingStereoRefused};
    computeStereoMapsForFusedImpl(sq, branchingStereo, branchingBondStereo);
    if (branchingStereoRefused) {
        earlyOut = {RingSystemNameResult{false, "Stereochemistry in this structure is not supported for naming yet.", "", {}}};
        return false;
    }

    if (q.parentCtx) {
        st.principalRingAtomsSet.insert(q.parentCtx->principalRingAtoms.begin(),
                                        q.parentCtx->principalRingAtoms.end());
    }

    std::set<int> scannedNodesBranching;
    for (int i = 0; i < N_d; ++i) {
        for (int node : st.nodesN_d[i]) {
            if (!scannedNodesBranching.insert(node).second) continue;
            const GraphNode &n = g.nodes[node];
            for (size_t j = 0; j < n.neighbors.size(); ++j) {
                int nei = n.neighbors[j];
                if (!st.allSystemNodesUnion.count(nei) && g.nodes[nei].atomicNumber != 1) {
                    if (node == q.freeValenceAtom) continue;
                    if (q.parentCtx && q.parentCtx->handledExocyclicNeighbors.count(nei)) continue;
                    QString subName = iupacNameFusedRingSubstituent({
                        g, node, nei, st.allSystemNodesUnion, st.allMoleculeRings, q.mol,
                        (q.parentCtx != nullptr || q.freeValenceAtom != -1),
                        branchingStereo, &st.branchingHandledStereo,
                        branchingBondStereo, &st.branchingHandledBonds});
                    if (subName.isEmpty()) hasUnsupportedSubstituent = true;
                    else st.collectedSubstituents.push_back({node, subName});
                }
            }
        }
    }
    if (hasUnsupportedSubstituent) {
        earlyOut = {RingSystemNameResult{false, "Substituents on branching fused ring systems are not yet supported.", "", {}}};
        return false;
    }

    for (const auto &es : q.extraSubstituents) st.collectedSubstituents.push_back(es);
    for (const auto &sub : st.collectedSubstituents) st.substituentBearingNodes.insert(sub.first);

    if (!st.satModel.hydroNodes.empty()) {
        for (int rSz : st.detectedInputGraph.ringSizes) {
            if (rSz != 6) { st.hasSaturatedNonSixBranch = true; break; }
        }
    }

    std::vector<LocantMap> tiedPeriphMaps;
    st.periphNum = computePeripheralNumberingGeneral(
        g, st.detectedInputGraph, st.substituentBearingNodes, st.satModel.hydroNodes,
        &tiedPeriphMaps, st.hasSaturatedNonSixBranch, st.principalRingAtomsSet);
    if (st.periphNum.empty()) {
        earlyOut = {RingSystemNameResult{false, "Failed to compute peripheral numbering for branching system.", "", {}}};
        return false;
    }

    std::vector<int> seniorRings;
    int bestSeniorityIdx = 0;
    for (int i = 1; i < N_d; ++i) {
        if (compareRingSeniority(g, st.nodesN_d[bestSeniorityIdx], st.nodesN_d[i]) < 0) {
            bestSeniorityIdx = i;
        }
    }
    for (int i = 0; i < N_d; ++i) {
        if (compareRingSeniority(g, st.nodesN_d[bestSeniorityIdx], st.nodesN_d[i]) == 0) {
            seniorRings.push_back(i);
        }
    }

    auto minLocantInRing = [&](int rIdx) -> QString {
        QString minLoc;
        for (int node : st.detectedInputGraph.ringAtoms[rIdx]) {
            auto it = st.periphNum.find(node);
            if (it == st.periphNum.end()) continue;
            bool isPureDigit = true;
            for (QChar c : it->second) {
                if (!c.isDigit()) { isPureDigit = false; break; }
            }
            if (isPureDigit && (minLoc.isEmpty() || fusionLocantLess(it->second, minLoc))) {
                minLoc = it->second;
            }
        }
        return minLoc;
    };

    st.parentRing = seniorRings[0];
    QString bestMinLoc = minLocantInRing(st.parentRing);
    for (size_t i = 1; i < seniorRings.size(); ++i) {
        int cand = seniorRings[i];
        QString candMinLoc = minLocantInRing(cand);
        if (!candMinLoc.isEmpty() && (bestMinLoc.isEmpty() || fusionLocantLess(candMinLoc, bestMinLoc))) {
            bestMinLoc = candMinLoc;
            st.parentRing = cand;
        }
    }

    st.fusionAdj.assign(N_d, {});
    for (const auto &f : st.detectedInputGraph.fusions) {
        st.fusionAdj[f.ring1].push_back(f.ring2);
        st.fusionAdj[f.ring2].push_back(f.ring1);
    }

    for (int i = 0; i < st.N; ++i) {
        for (int j = i + 1; j < st.N; ++j) {
            if (st.shared[i][j] == 2) {
                st.fusionAtomsMap[{i, j}] = st.sharedNodesPairs[i][j];
                st.fusionAtomsMap[{j, i}] = st.sharedNodesPairs[i][j];
            }
        }
    }

    st.parentBaseName = (st.typesN_d[st.parentRing] == RingType::GENERAL_HETEROCYCLE)
        ? buildCanonicalGeneralHeterocycleName(g, st.cyclesN_d[st.parentRing], st.rHeteroN_d[st.parentRing])
        : getBaseNameShared(st.typesN_d[st.parentRing]);
    if (st.parentBaseName.isEmpty()) {
        earlyOut = {RingSystemNameResult{false, "Parent ring type not supported for branching system.", "", {}}};
        return false;
    }

    st.levels.clear();
    st.levels.push_back({st.parentRing});
    st.ringLevel.assign(N_d, -1);
    st.ringLevel[st.parentRing] = 0;
    st.children.assign(N_d, {});
    std::queue<int> bfs;
    bfs.push(st.parentRing);
    while (!bfs.empty()) {
        int current = bfs.front();
        bfs.pop();
        for (int neighbor : st.fusionAdj[current]) {
            if (st.ringLevel[neighbor] == -1) {
                st.ringLevel[neighbor] = st.ringLevel[current] + 1;
                st.children[current].push_back(neighbor);
                bfs.push(neighbor);
                if (st.ringLevel[neighbor] >= static_cast<int>(st.levels.size())) st.levels.push_back({});
                st.levels[st.ringLevel[neighbor]].push_back(neighbor);
            }
        }
    }

    st.maxLevel = 0;
    for (int i = 0; i < N_d; ++i) {
        if (st.ringLevel[i] > st.maxLevel) st.maxLevel = st.ringLevel[i];
    }
    if (st.maxLevel > 2) {
        earlyOut = {RingSystemNameResult{false, "Branching fused ring systems with more than 2 levels of attachment are not yet supported.", "", {}}};
        return false;
    }

    st.levelComponents.assign(st.maxLevel + 1, {});
    return true;
}

} // namespace iupac_fusion
