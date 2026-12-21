#include "IupacFusionInternal.h"
#include "PeripheralNumbering.h"
#include <algorithm>
#include <set>
#include <vector>

namespace iupac_fusion {

static bool isLinearAllowedType(RingType t) {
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
           t == RingType::TELLUREPINE || t == RingType::PYRAN ||
           t == RingType::THIOPYRAN || t == RingType::GENERAL_HETEROCYCLE ||
           t == RingType::PIPERIDINE || t == RingType::PYRROLIDINE ||
           t == RingType::TETRAHYDROFURAN || t == RingType::TETRAHYDROTHIOPHENE ||
           t == RingType::PYRAZOLIDINE || t == RingType::ISOXAZOLIDINE ||
           t == RingType::ISOTHIAZOLIDINE || t == RingType::IMIDAZOLIDINE ||
           t == RingType::OXAZOLIDINE || t == RingType::THIAZOLIDINE;
}

bool reclassifyLinearHeterocycles(const FusionChainQuery &q, LinearFusionState &st, std::vector<RingSystemNameResult> &earlyOut) {
    const Graph &g = q.g;
    const int N = st.N;

    if (N == 3 && st.ends == 2 && st.centers == 1) {
        int midC = -1;
        std::vector<int> endRs;
        for (int ri = 0; ri < 3; ++ri) {
            if (st.degree[ri] == 2) midC = ri;
            else if (st.degree[ri] == 1) endRs.push_back(ri);
        }
        if (midC != -1 && st.typesN[midC] == RingType::BENZENE && endRs.size() == 2) {
            int candP = -1, candB = -1;
            if ((st.typesN[endRs[0]] == RingType::PYRROLE || st.typesN[endRs[0]] == RingType::PYRROLIDINE) &&
                st.typesN[endRs[1]] == RingType::BENZENE) {
                candP = endRs[0]; candB = endRs[1];
            } else if ((st.typesN[endRs[1]] == RingType::PYRROLE || st.typesN[endRs[1]] == RingType::PYRROLIDINE) &&
                       st.typesN[endRs[0]] == RingType::BENZENE) {
                candP = endRs[1]; candB = endRs[0];
            }
            if (candP != -1 && st.shared[midC][candP] == 2 && st.shared[midC][candB] == 2 &&
                st.rHeteroN[candP].size() == 1 && g.nodes[st.rHeteroN[candP][0]].atomicNumber == 7 &&
                st.sharedNodesPairs[midC][candP].size() == 2 && st.sharedNodesPairs[midC][candB].size() == 2) {
                int p0 = st.sharedNodesPairs[midC][candP][0], p1 = st.sharedNodesPairs[midC][candP][1];
                int b0 = st.sharedNodesPairs[midC][candB][0], b1 = st.sharedNodesPairs[midC][candB][1];
                auto areBonded = [&](int u, int v) {
                    return std::find(g.nodes[u].neighbors.begin(), g.nodes[u].neighbors.end(), v) != g.nodes[u].neighbors.end();
                };
                int bayP = -1, outerP = -1, bayB = -1, outerB = -1;
                for (int p : {p0, p1}) {
                    for (int b : {b0, b1}) {
                        if (areBonded(p, b)) {
                            bayP = p;
                            outerP = (p == p0) ? p1 : p0;
                            bayB = b;
                            outerB = (b == b0) ? b1 : b0;
                        }
                    }
                }
                if (bayP != -1 && !st.nodesN[candP].count(bayB) && !st.nodesN[candB].count(bayP)) {
                    int nNode = st.rHeteroN[candP][0];
                    bool nBay = areBonded(nNode, bayP);
                    bool nOuter = areBonded(nNode, outerP);
                    if (nBay != nOuter) {
                        st.isAngularBenzoIndoleSys = true;
                        st.isBenzoGIndole = nBay;
                        st.abiEndP = candP; st.abiMidB = midC; st.abiEndB = candB;
                        st.abiBayP = bayP; st.abiOuterP = outerP;
                        st.abiBayB = bayB; st.abiOuterB = outerB;
                    }
                }
            }
        }
    }

    st.hadCarbocycleHydroBeforeHetero = !st.hydroPositionNodes.empty();
    bool anyHeteroRingTrulySaturated = false;
    for (int i = 0; i < N; ++i) {
        if (st.heteroRingHasSaturatedAtom[i] && !st.rHeteroN[i].empty()) {
            anyHeteroRingTrulySaturated = true;
            break;
        }
    }

    if (st.hadCarbocycleHydroBeforeHetero || anyHeteroRingTrulySaturated) {
        bool hasFusionHeteroatomSys = false;
        std::set<int> bheadsSys;
        std::set<int> allSysNodesReclass;
        for (int ii = 0; ii < N; ++ii) {
            allSysNodesReclass.insert(st.nodesN[ii].begin(), st.nodesN[ii].end());
            for (int jj = ii + 1; jj < N; ++jj) {
                if (st.shared[ii][jj] == 2) {
                    for (int bh : st.sharedNodesPairs[ii][jj]) {
                        bheadsSys.insert(bh);
                        if (g.nodes[bh].atomicNumber != 6) hasFusionHeteroatomSys = true;
                    }
                }
            }
        }

        auto isAromaticDibenzoCenter = [&](int idx) -> bool {
            if (N != 3 || st.degree[idx] != 2) return false;
            int aromBenzenePartners = 0;
            for (int j = 0; j < N; ++j) {
                if (j == idx || st.shared[idx][j] != 2) continue;
                if (st.typesN[j] != RingType::BENZENE || st.cyclesN[j].empty()) return false;
                bool allUnsaturatedEdges = true;
                int cSz = static_cast<int>(st.cyclesN[j].size());
                for (int bi = 0; bi < cSz; ++bi) {
                    int u = st.cyclesN[j][bi];
                    int v = st.cyclesN[j][(bi + 1) % cSz];
                    int order = -1;
                    for (size_t ni = 0; ni < g.nodes[u].neighbors.size(); ++ni) {
                        if (g.nodes[u].neighbors[ni] == v) { order = g.nodes[u].bondOrders[ni]; break; }
                    }
                    if (order != 4) { allUnsaturatedEdges = false; break; }
                }
                if (!allUnsaturatedEdges) return false;
                aromBenzenePartners++;
            }
            return aromBenzenePartners == 2;
        };

        std::vector<int> reclassifiedRings;
        const std::vector<RingType> origTypesN = st.typesN;
        for (int i = 0; i < N; ++i) {
            if (st.rHeteroN[i].empty()) continue;
            bool aromDibenzoCenter = isAromaticDibenzoCenter(i);
            bool hasPyrrolePartner = false;
            bool hasPyrrolidinePartner = false;
            for (int j = 0; j < N; ++j) {
                if (j != i && st.shared[i][j] == 2) {
                    if (origTypesN[j] == RingType::PYRROLE) hasPyrrolePartner = true;
                    if (origTypesN[j] == RingType::PYRROLIDINE) hasPyrrolidinePartner = true;
                }
            }
            bool reclassifyRetainedN = (N == 3) ? (
                (st.typesN[i] == RingType::PYRROLIDINE && (hasFusionHeteroatomSys || hasPyrrolePartner || hasPyrrolidinePartner || st.isAngularBenzoIndoleSys)) ||
                (st.typesN[i] == RingType::PIPERIDINE && (hasFusionHeteroatomSys || hasPyrrolePartner)) ||
                (st.typesN[i] == RingType::PYRIMIDINE && hasFusionHeteroatomSys))
                : (N >= 4 && st.typesN[i] == RingType::PYRROLIDINE && hasFusionHeteroatomSys);
            if (!st.hadCarbocycleHydroBeforeHetero && st.typesN[i] != RingType::GENERAL_HETEROCYCLE && !aromDibenzoCenter && !reclassifyRetainedN) continue;
            if (st.heteroRingHasSaturatedAtom[i]) {
                int partner = -1, bh1 = -1, bh2 = -1;
                std::set<int> allBhForRing;
                for (int j = 0; j < N; ++j) {
                    if (j != i && st.shared[i][j] == 2 && st.sharedNodesPairs[i][j].size() == 2) {
                        if (partner == -1) {
                            partner = j;
                            bh1 = st.sharedNodesPairs[i][j][0];
                            bh2 = st.sharedNodesPairs[i][j][1];
                        }
                        allBhForRing.insert(st.sharedNodesPairs[i][j][0]);
                        allBhForRing.insert(st.sharedNodesPairs[i][j][1]);
                    }
                }
                RingType mancudeType;
                QString mancudeNameRoot;
                bool reclassified = false;
                if (partner != -1 &&
                    classifyMancudeFusionComponent(g, st.rHeteroN[i], static_cast<int>(st.nodesN[i].size()), st.cyclesN[i], mancudeType, mancudeNameRoot)) {
                    RingCHydrogenationCandidates hydroModel = (allBhForRing.size() > 2)
                        ? computeRingCHydrogenationCandidatesMulti(g, st.cyclesN[i], allBhForRing)
                        : computeRingCHydrogenationCandidates(g, st.cyclesN[i], bh1, bh2);
                    if (hydroModel.success && hydroModel.oddRuns.size() <= 1) {
                        st.typesN[i] = mancudeType;
                        for (int node : hydroModel.hydroNodes) st.hydroPositionNodes.insert(node);
                        if (!hydroModel.oddRuns.empty()) {
                            for (int node : hydroModel.oddRuns[0]) st.hydroPositionNodes.insert(node);
                            st.mancudeIndicatedHCandidates.insert(st.mancudeIndicatedHCandidates.end(),
                                hydroModel.indicatedHCandidates[0].begin(), hydroModel.indicatedHCandidates[0].end());
                        }
                        reclassified = true;
                    } else if (hydroModel.success && hydroModel.oddRuns.size() == 2 &&
                               hydroModel.oddRuns[0].size() == 1 && hydroModel.oddRuns[1].size() == 1) {
                        st.typesN[i] = mancudeType;
                        for (int node : hydroModel.hydroNodes) st.hydroPositionNodes.insert(node);
                        st.hydroPositionNodes.insert(hydroModel.oddRuns[0][0]);
                        st.hydroPositionNodes.insert(hydroModel.oddRuns[1][0]);
                        reclassified = true;
                    }
                }
                if (!reclassified) {
                    earlyOut = {RingSystemNameResult{false, "Combining hydro-prefix carbocycle saturation with a saturated heterocyclic ring in the same fused system is not yet supported.", "", {}}};
                    return false;
                }
                reclassifiedRings.push_back(i);
            }
        }

        for (int rIdx : reclassifiedRings) {
            for (int n : st.nodesN[rIdx]) {
                if (g.nodes[n].atomicNumber != 6 || !bheadsSys.count(n)) continue;
                bool allSingleInSys = true;
                bool hasExoDbl = false;
                for (size_t k = 0; k < g.nodes[n].neighbors.size(); ++k) {
                    int nei = g.nodes[n].neighbors[k];
                    int ord = g.nodes[n].bondOrders[k];
                    if (allSysNodesReclass.count(nei)) {
                        if (ord != 1) { allSingleInSys = false; break; }
                    } else if (ord >= 2) {
                        hasExoDbl = true;
                    }
                }
                if (allSingleInSys && !hasExoDbl) st.hydroPositionNodes.insert(n);
            }
        }

        if (st.hydroPositionNodes.size() % 2 == 0) {
            st.mancudeIndicatedHCandidates.clear();
        } else if (st.mancudeIndicatedHCandidates.empty() && !reclassifiedRings.empty()) {
            std::set<int> pAtomsReclass;
            if (q.parentCtx) {
                pAtomsReclass.insert(q.parentCtx->principalRingAtoms.begin(), q.parentCtx->principalRingAtoms.end());
            }
            for (int hn : st.hydroPositionNodes) {
                if (!bheadsSys.count(hn) && pAtomsReclass.count(hn)) {
                    st.mancudeIndicatedHCandidates.push_back(hn);
                }
            }
            if (st.mancudeIndicatedHCandidates.empty()) {
                for (int hn : st.hydroPositionNodes) {
                    if (!bheadsSys.count(hn)) st.mancudeIndicatedHCandidates.push_back(hn);
                }
            }
        }
    }

    for (int i = 0; i < N; ++i) {
        if (st.typesN[i] != RingType::TETRAHYDROTHIOPHENE || st.rHeteroN[i].size() != 1) continue;
        const int sNode = st.rHeteroN[i][0];
        if (g.nodes[sNode].atomicNumber != 16) continue;
        bool hasExoDblO = false;
        for (size_t k = 0; k < g.nodes[sNode].neighbors.size(); ++k) {
            int nei = g.nodes[sNode].neighbors[k];
            if (!st.nodesN[i].count(nei) && g.nodes[sNode].bondOrders[k] == 2 &&
                g.nodes[nei].atomicNumber == 8 && g.nodes[nei].neighbors.size() == 1) {
                hasExoDblO = true;
                break;
            }
        }
        if (!hasExoDblO) continue;
        bool allCarbonsUnsat = true;
        for (int u : st.nodesN[i]) {
            if (g.nodes[u].atomicNumber != 6) continue;
            bool hasUnsatRingBond = false;
            for (size_t k = 0; k < g.nodes[u].neighbors.size(); ++k) {
                int v = g.nodes[u].neighbors[k];
                if (st.nodesN[i].count(v) && (g.nodes[u].bondOrders[k] == 2 || g.nodes[u].bondOrders[k] == 4)) {
                    hasUnsatRingBond = true;
                    break;
                }
            }
            if (!hasUnsatRingBond) { allCarbonsUnsat = false; break; }
        }
        if (allCarbonsUnsat) st.typesN[i] = RingType::THIOPHENE;
    }

    bool allAllowed = st.allClassified;
    for (int i = 0; i < N && allAllowed; ++i) {
        if (!isLinearAllowedType(st.typesN[i])) allAllowed = false;
        else if (st.typesN[i] == RingType::GENERAL_HETEROCYCLE &&
                 isOxineAzineExcluded(g, st.rHeteroN[i], static_cast<int>(st.nodesN[i].size()))) {
            allAllowed = false;
        }
    }
    if (!allAllowed) {
        earlyOut = {RingSystemNameResult{false, "Linear chain: no match", "", {}}};
        return false;
    }
    return true;
}

} // namespace iupac_fusion
