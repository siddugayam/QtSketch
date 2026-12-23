#include "IupacFusionInternal.h"
#include "NameAssembly.h"
#include "PeripheralNumbering.h"
#include "indigo.h"
#include <algorithm>
#include <cmath>
#include <map>
#include <set>
#include <vector>

namespace iupac_fusion {

bool classifyPhase31BenzoPartner(const BenzoFusionQuery &q, BenzoFusionState &st, RingSystemNameResult &earlyOut) {
    const Graph &g = q.g;
    if (q.ringCount != 2) {
        earlyOut = {false, "Phase 31: no match", "", {}};
        return false;
    }

    std::vector<std::set<int>> sssrRings;
    if (q.ringSubsetOverride) {
        sssrRings = *q.ringSubsetOverride;
    } else {
        int sssrIter = indigoIterateSSSR(q.mol);
        if (sssrIter >= 0) {
            int subMol = 0;
            while ((subMol = indigoNext(sssrIter)) > 0) {
                std::set<int> rAtoms;
                int ringAtomIter = indigoIterateAtoms(subMol);
                bool ringOk = (ringAtomIter >= 0);
                if (ringAtomIter >= 0) {
                    int ringAtomHandle = 0;
                    while ((ringAtomHandle = indigoNext(ringAtomIter)) > 0) {
                        rAtoms.insert(indigoIndex(ringAtomHandle));
                        indigoFree(ringAtomHandle);
                    }
                    if (ringAtomHandle < 0) ringOk = false;
                    indigoFree(ringAtomIter);
                }
                indigoFree(subMol);
                if (!ringOk) { sssrRings.clear(); break; }
                sssrRings.push_back(std::move(rAtoms));
            }
            if (subMol < 0) sssrRings.clear();
            indigoFree(sssrIter);
        }
    }

    if (sssrRings.size() != 2) {
        earlyOut = {false, "Phase 31: no match", "", {}};
        return false;
    }

    for (int idx : sssrRings[0]) {
        if (q.indigoToGraphIdx.count(idx)) st.ring1Nodes.insert(q.indigoToGraphIdx.at(idx));
    }
    for (int idx : sssrRings[1]) {
        if (q.indigoToGraphIdx.count(idx)) st.ring2Nodes.insert(q.indigoToGraphIdx.at(idx));
    }

    std::vector<int> sharedNodes;
    for (int n : st.ring1Nodes) {
        if (st.ring2Nodes.count(n)) sharedNodes.push_back(n);
    }
    if (sharedNodes.size() != 2) {
        earlyOut = {false, "Phase 31: no match", "", {}};
        return false;
    }

    st.bhA = sharedNodes[0];
    st.bhB = sharedNodes[1];
    bool bhBonded = false;
    for (int nei : g.nodes[st.bhA].neighbors) {
        if (nei == st.bhB) { bhBonded = true; break; }
    }
    if (!bhBonded || g.nodes[st.bhA].atomicNumber != 6 || g.nodes[st.bhB].atomicNumber != 6) {
        earlyOut = {false, "Phase 31: no match", "", {}};
        return false;
    }

    st.allSystemNodes = st.ring1Nodes;
    st.allSystemNodes.insert(st.ring2Nodes.begin(), st.ring2Nodes.end());

    auto isBenzoRing = [&](const std::set<int> &rNodes) -> bool {
        if (rNodes.size() != 6) return false;
        for (int n : rNodes) {
            if (g.nodes[n].atomicNumber != 6) return false;
        }
        for (const auto &gb : g.bonds) {
            if (rNodes.count(gb.u) && rNodes.count(gb.v) && gb.order != 4) return false;
        }
        return true;
    };

    st.r1Benzo = isBenzoRing(st.ring1Nodes);
    bool r2Benzo = isBenzoRing(st.ring2Nodes);
    if (st.r1Benzo == r2Benzo) {
        earlyOut = {false, "Phase 31: no match", "", {}};
        return false;
    }

    for (int nei : g.nodes[st.bhA].neighbors) {
        if (!st.allSystemNodes.count(nei)) {
            earlyOut = {false, "Fused ring systems other than naphthalene are not supported in this phase.", "", {}};
            return false;
        }
    }
    for (int nei : g.nodes[st.bhB].neighbors) {
        if (!st.allSystemNodes.count(nei)) {
            earlyOut = {false, "Fused ring systems other than naphthalene are not supported in this phase.", "", {}};
            return false;
        }
    }
    for (int n : st.allSystemNodes) {
        int exocyclicCount = 0;
        for (int nei : g.nodes[n].neighbors) {
            if (!st.allSystemNodes.count(nei)) exocyclicCount++;
        }
        if (exocyclicCount > 2) {
            earlyOut = {false, "Fused ring systems other than naphthalene are not supported in this phase.", "", {}};
            return false;
        }
    }

    st.heteroNodes = st.r1Benzo ? st.ring2Nodes : st.ring1Nodes;
    st.hSize = static_cast<int>(st.heteroNodes.size());
    if (st.hSize != 5 && st.hSize != 6 && st.hSize != 7) {
        earlyOut = {false, "Phase 31: no match", "", {}};
        return false;
    }

    int startNode = *st.heteroNodes.begin();
    int current = startNode;
    int previous = -1;
    for (int step = 0; step < st.hSize; ++step) {
        st.heteroCycle.push_back(current);
        int nextNode = -1;
        for (int nei : g.nodes[current].neighbors) {
            if (st.heteroNodes.count(nei) && nei != previous) {
                nextNode = nei;
                break;
            }
        }
        if (nextNode == -1) break;
        previous = current;
        current = nextNode;
    }
    if (static_cast<int>(st.heteroCycle.size()) != st.hSize) {
        earlyOut = {false, "Phase 31: no match", "", {}};
        return false;
    }

    for (int n : st.heteroNodes) {
        if (g.nodes[n].atomicNumber != 6) st.ringHeteroNodes.push_back(n);
    }

    auto getDistInCycle = [&](int uIdx, int vIdx) {
        int diff = std::abs(uIdx - vIdx);
        return std::min(diff, st.hSize - diff);
    };
    for (int i = 0; i < st.hSize; ++i) {
        if (st.heteroCycle[i] == st.bhA) st.idxA = i;
        if (st.heteroCycle[i] == st.bhB) st.idxB = i;
    }

    QString dummyNameRoot, classErr;
    MonocyclicHeteroOptions mhOpts;
    mhOpts.allowSaturated = false;
    mhOpts.fusionBonds = {{st.bhA, st.bhB}};
    st.cOk = classifyMonocyclicHeteroRing(g, st.ringHeteroNodes, st.hSize, st.heteroCycle, st.hType, dummyNameRoot, classErr, mhOpts);

    if (!st.cOk && st.hSize == 5 && st.ringHeteroNodes.size() == 1 && st.idxA != -1 && st.idxB != -1) {
        int hNode = st.ringHeteroNodes[0];
        int hZ = g.nodes[hNode].atomicNumber;
        if (hZ == 8 || hZ == 16 || hZ == 34 || hZ == 52) {
            bool nonFusionAllSingle = true;
            for (const auto &gb : g.bonds) {
                if (!st.heteroNodes.count(gb.u) || !st.heteroNodes.count(gb.v)) continue;
                if ((gb.u == st.bhA && gb.v == st.bhB) || (gb.u == st.bhB && gb.v == st.bhA)) continue;
                if (gb.order != 1) { nonFusionAllSingle = false; break; }
            }
            int ketoCarbonCount = 0;
            int plainCarbonCount = 0;
            bool validAnhydrideOrLactone = true;
            for (int n : st.heteroNodes) {
                if (n == st.bhA || n == st.bhB || n == hNode) continue;
                if (g.nodes[n].atomicNumber != 6) { validAnhydrideOrLactone = false; break; }
                bool hasExocyclicDoubleO = false;
                bool hasOtherExocyclicDouble = false;
                for (size_t j = 0; j < g.nodes[n].neighbors.size(); ++j) {
                    int nei = g.nodes[n].neighbors[j];
                    if (!st.heteroNodes.count(nei) && g.nodes[n].bondOrders[j] >= 2) {
                        if (g.nodes[n].bondOrders[j] == 2 && g.nodes[nei].atomicNumber == 8) hasExocyclicDoubleO = true;
                        else hasOtherExocyclicDouble = true;
                    }
                }
                if (hasOtherExocyclicDouble) { validAnhydrideOrLactone = false; break; }
                if (hasExocyclicDoubleO) ketoCarbonCount++;
                else plainCarbonCount++;
            }
            int idxH = -1;
            for (int i = 0; i < st.hSize; ++i) if (st.heteroCycle[i] == hNode) idxH = i;
            if (nonFusionAllSingle && validAnhydrideOrLactone &&
                idxH != -1 && std::min(getDistInCycle(idxH, st.idxA), getDistInCycle(idxH, st.idxB)) == 2) {
                QString chalc2Benzo = (hZ == 8) ? "2-benzofuran"
                    : ((hZ == 16) ? "2-benzothiophene"
                    : ((hZ == 34) ? "2-benzoselenophene" : "2-benzotellurophene"));
                if (ketoCarbonCount == 2 || (ketoCarbonCount == 1 && plainCarbonCount == 1)) {
                    st.matchedKetoAnhydride = true;
                    st.resultName = chalc2Benzo;
                } else if (ketoCarbonCount == 0 && plainCarbonCount == 2) {
                    st.matchedKetoAnhydride = true;
                    st.resultName = "1,3-dihydro-" + chalc2Benzo;
                }
            }
        }
    } else if (!st.cOk && st.hSize == 7 && st.ringHeteroNodes.size() >= 2 && st.idxA != -1 && st.idxB != -1 &&
               tryGeneralHeterocycle(g, st.ringHeteroNodes, st.hSize, dummyNameRoot)) {
        bool hasNonFusionDouble = false;
        auto cycleBondOrder = [&](int a, int b) -> int {
            for (size_t j = 0; j < g.nodes[a].neighbors.size(); ++j) {
                if (g.nodes[a].neighbors[j] == b) return g.nodes[a].bondOrders[j];
            }
            return -1;
        };
        std::vector<int> satAtoms;
        for (int i = 0; i < st.hSize; ++i) {
            int u = st.heteroCycle[i];
            int prev = st.heteroCycle[(i - 1 + st.hSize) % st.hSize];
            int next = st.heteroCycle[(i + 1) % st.hSize];
            int o1 = cycleBondOrder(u, prev);
            int o2 = cycleBondOrder(u, next);
            if (!((u == st.bhA && next == st.bhB) || (u == st.bhB && next == st.bhA)) && o2 == 2) {
                hasNonFusionDouble = true;
            }
            if (u == st.bhA || u == st.bhB) continue;
            if (o1 == 1 && o2 == 1) satAtoms.push_back(u);
        }
        std::vector<int> ketoSatAtoms;
        for (int u : satAtoms) {
            for (size_t j = 0; j < g.nodes[u].neighbors.size(); ++j) {
                int nei = g.nodes[u].neighbors[j];
                if (!st.allSystemNodes.count(nei) && g.nodes[u].bondOrders[j] == 2 && g.nodes[nei].atomicNumber == 8) {
                    ketoSatAtoms.push_back(u);
                    break;
                }
            }
        }
        if (hasNonFusionDouble && satAtoms.size() >= 3 && satAtoms.size() % 2 == 1 &&
            ketoSatAtoms.size() == 1 && !multiPrefix(static_cast<int>(satAtoms.size() - 1)).isEmpty()) {
            st.p31IndicatedHNode = ketoSatAtoms[0];
            for (int u : satAtoms) {
                if (u != st.p31IndicatedHNode) st.p31HydroNodes.push_back(u);
            }
            st.hType = RingType::GENERAL_HETEROCYCLE;
            st.matchedPartialDiazepinone = true;
            st.cOk = true;
        }
    } else if (!st.cOk && st.hSize == 6 && (st.ringHeteroNodes.size() == 2 || st.ringHeteroNodes.size() == 3) && st.idxA != -1 && st.idxB != -1 &&
               tryGeneralHeterocycle(g, st.ringHeteroNodes, st.hSize, dummyNameRoot)) {
        int chalcCount = 0, nCountExo = 0;
        bool otherElem = false;
        for (int hn : st.ringHeteroNodes) {
            int hz = g.nodes[hn].atomicNumber;
            if (hz == 7) nCountExo++;
            else if (hz == 8 || hz == 16 || hz == 34 || hz == 52) chalcCount++;
            else otherElem = true;
        }
        bool hasChalcAndN = (!otherElem && ((chalcCount == 1 && (nCountExo == 1 || nCountExo == 2)) ||
                                            (chalcCount == 2 && nCountExo == 0)));
        bool nonFusionAllSingle = true;
        for (const auto &gb : g.bonds) {
            if (!st.heteroNodes.count(gb.u) || !st.heteroNodes.count(gb.v)) continue;
            if ((gb.u == st.bhA && gb.v == st.bhB) || (gb.u == st.bhB && gb.v == st.bhA)) continue;
            if (gb.order != 1) { nonFusionAllSingle = false; break; }
        }
        bool anyUnsupportedExoDouble = false;
        for (int n : st.heteroNodes) {
            if (n == st.bhA || n == st.bhB) continue;
            for (size_t j = 0; j < g.nodes[n].neighbors.size(); ++j) {
                int nei = g.nodes[n].neighbors[j];
                if (!st.allSystemNodes.count(nei) && g.nodes[n].bondOrders[j] >= 2) {
                    if (!(g.nodes[n].atomicNumber != 6 && g.nodes[n].bondOrders[j] == 2 &&
                          g.nodes[nei].atomicNumber == 8 && g.nodes[nei].neighbors.size() == 1)) {
                        anyUnsupportedExoDouble = true; break;
                    }
                }
            }
            if (anyUnsupportedExoDouble) break;
        }
        if (hasChalcAndN && nonFusionAllSingle && !anyUnsupportedExoDouble) {
            RingCHydrogenationCandidates hm = computeRingCHydrogenationCandidates(g, st.heteroCycle, st.bhA, st.bhB);
            if (hm.success && hm.oddRuns.size() == 1 && hm.hydroNodes.size() % 2 == 0 && !hm.indicatedHCandidates.empty()) {
                LocantMap initLocMap = computePeripheralNumbering(g, st.ring1Nodes, st.ring2Nodes, st.bhA, st.bhB);
                QString bestIhLoc;
                int bestIhNode = -1;
                for (int candIh : hm.indicatedHCandidates[0]) {
                    if (!initLocMap.count(candIh)) continue;
                    QString ls = initLocMap[candIh];
                    if (ls.endsWith("a") || ls.endsWith("b")) continue;
                    if (bestIhNode == -1 || fusionLocantLess(ls, bestIhLoc)) {
                        bestIhLoc = ls;
                        bestIhNode = candIh;
                    }
                }
                if (bestIhNode != -1 &&
                    !multiPrefix(static_cast<int>(hm.hydroNodes.size() + hm.oddRuns[0].size() - 1)).isEmpty()) {
                    st.p31IndicatedHNode = bestIhNode;
                    st.p31HydroNodes = hm.hydroNodes;
                    for (int u : hm.oddRuns[0]) {
                        if (u != st.p31IndicatedHNode) st.p31HydroNodes.push_back(u);
                    }
                    st.hType = RingType::GENERAL_HETEROCYCLE;
                    st.matchedPartialDiazepinone = true;
                    st.cOk = true;
                }
            } else if (hm.success && chalcCount == 2 && nCountExo == 0 && hm.oddRuns.empty() &&
                       hm.hydroNodes.size() >= 2 && hm.hydroNodes.size() % 2 == 0 &&
                       !multiPrefix(static_cast<int>(hm.hydroNodes.size())).isEmpty()) {
                st.p31IndicatedHNode = -1;
                st.p31HydroNodes = hm.hydroNodes;
                st.hType = RingType::GENERAL_HETEROCYCLE;
                st.matchedPartialDiazepinone = true;
                st.cOk = true;
            }
        } else if (hasChalcAndN && chalcCount == 1 && !nonFusionAllSingle && !anyUnsupportedExoDouble) {
            std::vector<int> satPos;
            for (int i = 0; i < st.hSize; ++i) {
                int u = st.heteroCycle[i];
                if (u == st.bhA || u == st.bhB) continue;
                int uz = g.nodes[u].atomicNumber;
                if (uz == 8 || uz == 16 || uz == 34 || uz == 52) continue;
                int prev = st.heteroCycle[(i - 1 + st.hSize) % st.hSize];
                int next = st.heteroCycle[(i + 1) % st.hSize];
                int o1 = 0, o2 = 0;
                for (size_t k = 0; k < g.nodes[u].neighbors.size(); ++k) {
                    if (g.nodes[u].neighbors[k] == prev) o1 = g.nodes[u].bondOrders[k];
                    if (g.nodes[u].neighbors[k] == next) o2 = g.nodes[u].bondOrders[k];
                }
                if (o1 == 1 && o2 == 1) satPos.push_back(u);
            }
            if (satPos.size() == 1) {
                st.p31IndicatedHNode = satPos[0];
                st.hType = RingType::GENERAL_HETEROCYCLE;
                st.matchedPartialDiazepinone = true;
                st.cOk = true;
            }
        }
    }
    return true;
}

} // namespace iupac_fusion
