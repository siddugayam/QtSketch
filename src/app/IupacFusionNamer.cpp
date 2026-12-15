#include "IupacFusionNamer.h"
#include "IupacRingClassifier.h"
#include "BondStereoPerception.h"
#include "FusedRingOrientation.h"
#include "FusedRingDirectionDetector.h"
#include "BareFusedHydrocarbonNamer.h"
#include "NamingTrace.h"
#include "NamingValidation.h"
#include "RetainedRingMatcher.h"
#include "PeripheralNumbering.h"
#include "FusionGraphContext.h"
#include "FusedSystemTopology.h"
#include "SystemLocant.h"
#include "NameAssembly.h"
#include "IupacVonBaeyerNamer.h"
#include "IupacSpiroPeripheralNamer.h"
#include "FusionConstruction.h"
#include "indigo.h"
#include <QStringList>
#include <algorithm>
#include <cctype>
#include <climits>
#include <cmath>
#include <functional>
#include <map>
#include <queue>
#include <set>
#include <utility>
#include <vector>

RingSystemNameResult namePhase31BenzoFusion(
    const Graph &g,
    int mol,
    const std::map<int, int> &indigoToGraphIdx,
    int ringCount,
    const std::vector<std::set<int>> *ringSubsetOverride) {
    // --- Phase 31: Benzo-fused Heterobicyclic Ring Systems (ringCount == 2) ---
    if (ringCount == 2) {
        std::vector<std::set<int>> sssrRings;
        if (ringSubsetOverride) {
            sssrRings = *ringSubsetOverride;
        } else {
            int sssrIter = indigoIterateSSSR(mol);
            if (sssrIter >= 0) {
                int subMol = 0;
                while ((subMol = indigoNext(sssrIter)) != 0) {
                    std::set<int> rAtoms;
                    int ringAtomIter = indigoIterateAtoms(subMol);
                    if (ringAtomIter >= 0) {
                        int ringAtomHandle = 0;
                        while ((ringAtomHandle = indigoNext(ringAtomIter)) != 0) {
                            int idx = indigoIndex(ringAtomHandle);
                            rAtoms.insert(idx);
                            indigoFree(ringAtomHandle);
                        }
                        indigoFree(ringAtomIter);
                    }
                    sssrRings.push_back(rAtoms);
                    indigoFree(subMol);
                }
                indigoFree(sssrIter);
            }
        }

            if (sssrRings.size() == 2) {
                std::set<int> ring1Nodes, ring2Nodes;
                for (int idx : sssrRings[0]) {
                    if (indigoToGraphIdx.count(idx)) ring1Nodes.insert(indigoToGraphIdx.at(idx));
                }
                for (int idx : sssrRings[1]) {
                    if (indigoToGraphIdx.count(idx)) ring2Nodes.insert(indigoToGraphIdx.at(idx));
                }

                std::vector<int> sharedNodes;
                for (int n : ring1Nodes) {
                    if (ring2Nodes.count(n)) sharedNodes.push_back(n);
                }

                if (sharedNodes.size() == 2) {
                    int bhA = sharedNodes[0];
                    int bhB = sharedNodes[1];
                    bool bhBonded = false;
                    for (int nei : g.nodes[bhA].neighbors) {
                        if (nei == bhB) { bhBonded = true; break; }
                    }

                    if (bhBonded && g.nodes[bhA].atomicNumber == 6 && g.nodes[bhB].atomicNumber == 6) {
                        std::set<int> allSystemNodes = ring1Nodes;
                        allSystemNodes.insert(ring2Nodes.begin(), ring2Nodes.end());

                        auto isBenzoRing = [&](const std::set<int> &rNodes) -> bool {
                            if (rNodes.size() != 6) return false;
                            for (int n : rNodes) {
                                if (g.nodes[n].atomicNumber != 6) return false;
                            }
                            for (const auto &gb : g.bonds) {
                                if (rNodes.count(gb.u) && rNodes.count(gb.v)) {
                                    if (gb.order != 4) return false;
                                }
                            }
                            return true;
                        };

                        bool r1Benzo = isBenzoRing(ring1Nodes);
                        bool r2Benzo = isBenzoRing(ring2Nodes);

                        if (r1Benzo != r2Benzo) {
                            // Fusion atoms bhA and bhB must NOT bear exocyclic substituents
                            for (int nei : g.nodes[bhA].neighbors) {
                                if (!allSystemNodes.count(nei)) return {false, "Fused ring systems other than naphthalene are not supported in this phase.", "", {}};
                            }
                            for (int nei : g.nodes[bhB].neighbors) {
                                if (!allSystemNodes.count(nei)) return {false, "Fused ring systems other than naphthalene are not supported in this phase.", "", {}};
                            }

                            // Every other ring atom may have at most 2 exocyclic substituents (e.g. S(=O)(=O) or gem-dimethyl)
                            for (int n : allSystemNodes) {
                                int exocyclicCount = 0;
                                for (int nei : g.nodes[n].neighbors) {
                                    if (!allSystemNodes.count(nei)) exocyclicCount++;
                                }
                                if (exocyclicCount > 2) {
                                    return {false, "Fused ring systems other than naphthalene are not supported in this phase.", "", {}};
                                }
                            }

                            const std::set<int> &heteroNodes = r1Benzo ? ring2Nodes : ring1Nodes;
                            int hSize = static_cast<int>(heteroNodes.size());

                            if (hSize == 5 || hSize == 6 || hSize == 7) {
                                std::vector<int> heteroCycle;
                                int startNode = *heteroNodes.begin();
                                int current = startNode;
                                int previous = -1;
                                for (int step = 0; step < hSize; ++step) {
                                    heteroCycle.push_back(current);
                                    int nextNode = -1;
                                    for (int nei : g.nodes[current].neighbors) {
                                        if (heteroNodes.count(nei) && nei != previous) {
                                            nextNode = nei;
                                            break;
                                        }
                                    }
                                    if (nextNode == -1) break;
                                    previous = current;
                                    current = nextNode;
                                }

                                if (static_cast<int>(heteroCycle.size()) == hSize) {
                                    std::vector<int> ringHeteroNodes;
                                    for (int n : heteroNodes) {
                                        if (g.nodes[n].atomicNumber != 6) {
                                            ringHeteroNodes.push_back(n);
                                        }
                                    }

                                    RingType hType;
                                    QString dummyNameRoot, classErr;
                                    bool matchedKetoAnhydride = false;
                                    bool matchedPartialDiazepinone = false;
                                    int p31IndicatedHNode = -1;
                                    std::vector<int> p31HydroNodes;
                                    QString resultName = "";

                                    auto getDistInCycle = [&](int uIdx, int vIdx) {
                                        int diff = std::abs(uIdx - vIdx);
                                        return std::min(diff, hSize - diff);
                                    };
                                    int idxA = -1, idxB = -1;
                                    for (int i = 0; i < hSize; ++i) {
                                        if (heteroCycle[i] == bhA) idxA = i;
                                        if (heteroCycle[i] == bhB) idxB = i;
                                    }

                                    bool cOk = classifyMonocyclicHeteroRing(g, ringHeteroNodes, hSize, heteroCycle, hType, dummyNameRoot, classErr, false, {{bhA, bhB}});
                                    if (!cOk && hSize == 5 && ringHeteroNodes.size() == 1 && idxA != -1 && idxB != -1) {
                                        // Cyclic 5-ring chalcogen anhydrides/lactones/dihydro-2-benzochalcogens
                                        // (e.g. 2-benzofuran-1,3-dione, 1,3-dihydro-2-benzofuran).
                                        int hNode = ringHeteroNodes[0];
                                        int hZ = g.nodes[hNode].atomicNumber;
                                        if (hZ == 8 || hZ == 16 || hZ == 34 || hZ == 52) {
                                            bool nonFusionAllSingle = true;
                                            for (const auto &gb : g.bonds) {
                                                if (!heteroNodes.count(gb.u) || !heteroNodes.count(gb.v)) continue;
                                                if ((gb.u == bhA && gb.v == bhB) || (gb.u == bhB && gb.v == bhA)) continue;
                                                if (gb.order != 1) { nonFusionAllSingle = false; break; }
                                            }
                                            int ketoCarbonCount = 0;
                                            int plainCarbonCount = 0;
                                            bool validAnhydrideOrLactone = true;
                                            for (int n : heteroNodes) {
                                                if (n == bhA || n == bhB || n == hNode) continue;
                                                if (g.nodes[n].atomicNumber != 6) { validAnhydrideOrLactone = false; break; }
                                                bool hasExocyclicDoubleO = false;
                                                bool hasOtherExocyclicDouble = false;
                                                for (size_t j = 0; j < g.nodes[n].neighbors.size(); ++j) {
                                                    int nei = g.nodes[n].neighbors[j];
                                                    if (!heteroNodes.count(nei) && g.nodes[n].bondOrders[j] >= 2) {
                                                        if (g.nodes[n].bondOrders[j] == 2 && g.nodes[nei].atomicNumber == 8) hasExocyclicDoubleO = true;
                                                        else hasOtherExocyclicDouble = true;
                                                    }
                                                }
                                                if (hasOtherExocyclicDouble) { validAnhydrideOrLactone = false; break; }
                                                if (hasExocyclicDoubleO) ketoCarbonCount++;
                                                else plainCarbonCount++;
                                            }
                                            int idxH = -1;
                                            for (int i = 0; i < hSize; ++i) if (heteroCycle[i] == hNode) idxH = i;
                                            if (nonFusionAllSingle && validAnhydrideOrLactone &&
                                                idxH != -1 && std::min(getDistInCycle(idxH, idxA), getDistInCycle(idxH, idxB)) == 2) {
                                                QString chalc2Benzo = (hZ == 8) ? "2-benzofuran"
                                                    : ((hZ == 16) ? "2-benzothiophene"
                                                    : ((hZ == 34) ? "2-benzoselenophene" : "2-benzotellurophene"));
                                                if (ketoCarbonCount == 2 || (ketoCarbonCount == 1 && plainCarbonCount == 1)) {
                                                    matchedKetoAnhydride = true;
                                                    resultName = chalc2Benzo;
                                                } else if (ketoCarbonCount == 0 && plainCarbonCount == 2) {
                                                    matchedKetoAnhydride = true;
                                                    resultName = "1,3-dihydro-" + chalc2Benzo;
                                                }
                                            }
                                        }
                                    } else if (!cOk && hSize == 7 && ringHeteroNodes.size() >= 2 && idxA != -1 && idxB != -1 &&
                                               tryGeneralHeterocycle(g, ringHeteroNodes, hSize, dummyNameRoot)) {
                                        // Partially saturated 7-ring multi-heteroatom keto lactam (e.g. 1,3-dihydro-2H-1,4-benzodiazepin-2-one)
                                        bool hasNonFusionDouble = false;
                                        auto cycleBondOrder = [&](int a, int b) -> int {
                                            for (size_t j = 0; j < g.nodes[a].neighbors.size(); ++j) {
                                                if (g.nodes[a].neighbors[j] == b) return g.nodes[a].bondOrders[j];
                                            }
                                            return -1;
                                        };
                                        std::vector<int> satAtoms;
                                        for (int i = 0; i < hSize; ++i) {
                                            int u = heteroCycle[i];
                                            int prev = heteroCycle[(i - 1 + hSize) % hSize];
                                            int next = heteroCycle[(i + 1) % hSize];
                                            int o1 = cycleBondOrder(u, prev);
                                            int o2 = cycleBondOrder(u, next);
                                            if (!((u == bhA && next == bhB) || (u == bhB && next == bhA)) && o2 == 2) {
                                                hasNonFusionDouble = true;
                                            }
                                            if (u == bhA || u == bhB) continue;
                                            if (o1 == 1 && o2 == 1) satAtoms.push_back(u);
                                        }
                                        std::vector<int> ketoSatAtoms;
                                        for (int u : satAtoms) {
                                            for (size_t j = 0; j < g.nodes[u].neighbors.size(); ++j) {
                                                int nei = g.nodes[u].neighbors[j];
                                                if (!allSystemNodes.count(nei) && g.nodes[u].bondOrders[j] == 2 && g.nodes[nei].atomicNumber == 8) {
                                                    ketoSatAtoms.push_back(u);
                                                    break;
                                                }
                                            }
                                        }
                                        if (hasNonFusionDouble && satAtoms.size() >= 3 && satAtoms.size() % 2 == 1 &&
                                            ketoSatAtoms.size() == 1 && !multiPrefix(static_cast<int>(satAtoms.size() - 1)).isEmpty()) {
                                            p31IndicatedHNode = ketoSatAtoms[0];
                                            for (int u : satAtoms) {
                                                if (u != p31IndicatedHNode) p31HydroNodes.push_back(u);
                                            }
                                            hType = RingType::GENERAL_HETEROCYCLE;
                                            matchedPartialDiazepinone = true;
                                            cOk = true;
                                        }
                                    } else if (!cOk && hSize == 6 && (ringHeteroNodes.size() == 2 || ringHeteroNodes.size() == 3) && idxA != -1 && idxB != -1 &&
                                               tryGeneralHeterocycle(g, ringHeteroNodes, hSize, dummyNameRoot)) {
                                        // Saturated/partially saturated 6-ring mixed (chalcogen + 1-2 N) benzo-heterocycles
                                        // (e.g. 3,4-dihydro-2H-1,4-benzoxazine, 3,4-dihydro-2H-1,2,4-benzothiadiazine 1,1-dioxide).
                                        int chalcCount = 0, nCountExo = 0;
                                        bool otherElem = false;
                                        for (int hn : ringHeteroNodes) {
                                            int hz = g.nodes[hn].atomicNumber;
                                            if (hz == 7) nCountExo++;
                                            else if (hz == 8 || hz == 16 || hz == 34 || hz == 52) chalcCount++;
                                            else otherElem = true;
                                        }
                                        bool hasChalcAndN = (!otherElem && ((chalcCount == 1 && (nCountExo == 1 || nCountExo == 2)) ||
                                                                            (chalcCount == 2 && nCountExo == 0)));
                                        bool nonFusionAllSingle = true;
                                        for (const auto &gb : g.bonds) {
                                            if (!heteroNodes.count(gb.u) || !heteroNodes.count(gb.v)) continue;
                                            if ((gb.u == bhA && gb.v == bhB) || (gb.u == bhB && gb.v == bhA)) continue;
                                            if (gb.order != 1) { nonFusionAllSingle = false; break; }
                                        }
                                        bool anyUnsupportedExoDouble = false;
                                        for (int n : heteroNodes) {
                                            if (n == bhA || n == bhB) continue;
                                            for (size_t j = 0; j < g.nodes[n].neighbors.size(); ++j) {
                                                int nei = g.nodes[n].neighbors[j];
                                                if (!allSystemNodes.count(nei) && g.nodes[n].bondOrders[j] >= 2) {
                                                    // Allow terminal =O on ring chalcogen (e.g. S(=O)(=O))
                                                    if (!(g.nodes[n].atomicNumber != 6 && g.nodes[n].bondOrders[j] == 2 &&
                                                          g.nodes[nei].atomicNumber == 8 && g.nodes[nei].neighbors.size() == 1)) {
                                                        anyUnsupportedExoDouble = true; break;
                                                    }
                                                }
                                            }
                                            if (anyUnsupportedExoDouble) break;
                                        }
                                        if (hasChalcAndN && nonFusionAllSingle && !anyUnsupportedExoDouble) {
                                            RingCHydrogenationCandidates hm = computeRingCHydrogenationCandidates(g, heteroCycle, bhA, bhB);
                                            if (hm.success && hm.oddRuns.size() == 1 && hm.hydroNodes.size() % 2 == 0 && !hm.indicatedHCandidates.empty()) {
                                                std::map<int, QString> initLocMap = computePeripheralNumbering(g, ring1Nodes, ring2Nodes, bhA, bhB);
                                                QString bestIhLoc;
                                                int bestIhNode = -1;
                                                for (int candIh : hm.indicatedHCandidates[0]) {
                                                    if (!initLocMap.count(candIh)) continue;
                                                    QString ls = initLocMap[candIh];
                                                    if (ls.endsWith("a") || ls.endsWith("b")) continue;
                                                    if (bestIhNode == -1 || locantLess(ls, bestIhLoc)) {
                                                        bestIhLoc = ls;
                                                        bestIhNode = candIh;
                                                    }
                                                }
                                                if (bestIhNode != -1 &&
                                                    !multiPrefix(static_cast<int>(hm.hydroNodes.size() + hm.oddRuns[0].size() - 1)).isEmpty()) {
                                                    p31IndicatedHNode = bestIhNode;
                                                    p31HydroNodes = hm.hydroNodes;
                                                    for (int u : hm.oddRuns[0]) {
                                                        if (u != p31IndicatedHNode) p31HydroNodes.push_back(u);
                                                    }
                                                    hType = RingType::GENERAL_HETEROCYCLE;
                                                    matchedPartialDiazepinone = true;
                                                    cOk = true;
                                                }
                                            } else if (hm.success && chalcCount == 2 && nCountExo == 0 && hm.oddRuns.empty() &&
                                                       hm.hydroNodes.size() >= 2 && hm.hydroNodes.size() % 2 == 0 &&
                                                       !multiPrefix(static_cast<int>(hm.hydroNodes.size())).isEmpty()) {
                                                p31IndicatedHNode = -1;
                                                p31HydroNodes = hm.hydroNodes;
                                                hType = RingType::GENERAL_HETEROCYCLE;
                                                matchedPartialDiazepinone = true;
                                                cOk = true;
                                            }
                                        } else if (hasChalcAndN && chalcCount == 1 && !nonFusionAllSingle && !anyUnsupportedExoDouble) {
                                            // e.g. 2H-1,2,4-benzothiadiazine 1,1-dioxide (CHLOROTHIAZIDE): one saturated N/C position in hetero ring
                                            std::vector<int> satPos;
                                            for (int i = 0; i < hSize; ++i) {
                                                int u = heteroCycle[i];
                                                if (u == bhA || u == bhB) continue;
                                                int uz = g.nodes[u].atomicNumber;
                                                if (uz == 8 || uz == 16 || uz == 34 || uz == 52) continue;
                                                int prev = heteroCycle[(i - 1 + hSize) % hSize];
                                                int next = heteroCycle[(i + 1) % hSize];
                                                int o1 = 0, o2 = 0;
                                                for (size_t k = 0; k < g.nodes[u].neighbors.size(); ++k) {
                                                    if (g.nodes[u].neighbors[k] == prev) o1 = g.nodes[u].bondOrders[k];
                                                    if (g.nodes[u].neighbors[k] == next) o2 = g.nodes[u].bondOrders[k];
                                                }
                                                if (o1 == 1 && o2 == 1) satPos.push_back(u);
                                            }
                                            if (satPos.size() == 1) {
                                                p31IndicatedHNode = satPos[0];
                                                hType = RingType::GENERAL_HETEROCYCLE;
                                                matchedPartialDiazepinone = true;
                                                cOk = true;
                                            }
                                        } else if (!cOk && hSize == 7 && ringHeteroNodes.size() == 1 && idxA != -1 && idxB != -1) {
                                            int hNode = ringHeteroNodes[0];
                                            int hZ = g.nodes[hNode].atomicNumber;
                                            if (hZ == 7 || hZ == 8 || hZ == 16 || hZ == 34 || hZ == 52) {
                                                bool nonFusionAllSingle = true;
                                                for (const auto &gb : g.bonds) {
                                                    if (!heteroNodes.count(gb.u) || !heteroNodes.count(gb.v)) continue;
                                                    if ((gb.u == bhA && gb.v == bhB) || (gb.u == bhB && gb.v == bhA)) continue;
                                                    if (gb.order != 1) { nonFusionAllSingle = false; break; }
                                                }
                                                bool anyUnsupportedExoDouble = false;
                                                for (int n : heteroNodes) {
                                                    if (n == bhA || n == bhB) continue;
                                                    for (size_t j = 0; j < g.nodes[n].neighbors.size(); ++j) {
                                                        int nei = g.nodes[n].neighbors[j];
                                                        if (!allSystemNodes.count(nei) && g.nodes[n].bondOrders[j] >= 2) {
                                                            if (!(g.nodes[n].atomicNumber != 6 && g.nodes[n].bondOrders[j] == 2 &&
                                                                  g.nodes[nei].atomicNumber == 8 && g.nodes[nei].neighbors.size() == 1)) {
                                                                anyUnsupportedExoDouble = true; break;
                                                            }
                                                        }
                                                    }
                                                    if (anyUnsupportedExoDouble) break;
                                                }
                                                if (nonFusionAllSingle && !anyUnsupportedExoDouble) {
                                                    RingCHydrogenationCandidates hm = computeRingCHydrogenationCandidates(g, heteroCycle, bhA, bhB);
                                                    int bestIhNode = -1;
                                                    std::vector<int> pickedHydro;
                                                    if (hZ == 7 && hm.success && hm.oddRuns.size() == 1 && hm.hydroNodes.empty() && !hm.indicatedHCandidates.empty()) {
                                                        std::set<int> subNodesP31;
                                                        for (int n : allSystemNodes) {
                                                            for (int nei : g.nodes[n].neighbors) {
                                                                if (!allSystemNodes.count(nei)) subNodesP31.insert(n);
                                                            }
                                                        }
                                                        std::map<int, QString> initLocMap = computePeripheralNumbering(g, ring1Nodes, ring2Nodes, bhA, bhB, subNodesP31);
                                                        QString bestIhLoc;
                                                        for (int candIh : hm.indicatedHCandidates[0]) {
                                                            if (!initLocMap.count(candIh)) continue;
                                                            QString ls = initLocMap[candIh];
                                                            if (ls.endsWith("a") || ls.endsWith("b")) continue;
                                                            if (bestIhNode == -1 || locantLess(ls, bestIhLoc)) {
                                                                bestIhLoc = ls;
                                                                bestIhNode = candIh;
                                                            }
                                                        }
                                                        if (bestIhNode != -1) {
                                                            for (int u : hm.oddRuns[0]) {
                                                                if (u != bestIhNode) pickedHydro.push_back(u);
                                                            }
                                                        }
                                                    } else if (hm.success && hm.oddRuns.empty() && hm.hydroNodes.size() == 4) {
                                                        bestIhNode = -1;
                                                        pickedHydro = hm.hydroNodes;
                                                    }
                                                    if (pickedHydro.size() == 4) {
                                                        p31IndicatedHNode = bestIhNode;
                                                        p31HydroNodes = pickedHydro;
                                                        matchedPartialDiazepinone = true;
                                                        if (hZ == 7) hType = RingType::AZEPINE;
                                                        else if (hZ == 8) hType = RingType::OXEPINE;
                                                        else if (hZ == 16) hType = RingType::THIEPINE;
                                                        else if (hZ == 34) hType = RingType::SELENEPINE;
                                                        else hType = RingType::TELLUREPINE;
                                                        cOk = true;
                                                    }
                                                }
                                            }
                                        }
                                    }

                                    if (cOk && !matchedKetoAnhydride) {
                                        if (idxA != -1 && idxB != -1) {

                                            if (hType == RingType::FURAN || hType == RingType::THIOPHENE ||
                                                hType == RingType::SELENOPHENE || hType == RingType::TELLUROPHENE ||
                                                hType == RingType::PHOSPHININE ||
                                                hType == RingType::PYRROLE || hType == RingType::PYRIDINE ||
                                                hType == RingType::PYRAN || hType == RingType::THIOPYRAN) {
                                                if (ringHeteroNodes.size() == 1) {
                                                    int hNode = ringHeteroNodes[0];
                                                    int idxH = -1;
                                                    for (int i = 0; i < hSize; ++i) {
                                                        if (heteroCycle[i] == hNode) idxH = i;
                                                    }
                                                    if (idxH != -1) {
                                                        int dA = getDistInCycle(idxH, idxA);
                                                        int dB = getDistInCycle(idxH, idxB);
                                                        int minDist = std::min(dA, dB);

                                                        if (minDist == 1) {
                                                            if (hType == RingType::FURAN) resultName = "benzofuran";
                                                            else if (hType == RingType::THIOPHENE) resultName = "benzothiophene";
                                                            else if (hType == RingType::SELENOPHENE) resultName = "benzoselenophene";
                                                            else if (hType == RingType::TELLUROPHENE) resultName = "benzotellurophene";
                                                            else if (hType == RingType::PHOSPHININE) resultName = "benzophosphinine";
                                                            else if (hType == RingType::PYRROLE) resultName = "indole";
                                                            else if (hType == RingType::PYRIDINE) {
                                                                bool n1UnsubstitutedNH = (g.nodes[hNode].totalH >= 1);
                                                                if (n1UnsubstitutedNH) {
                                                                    for (int nei : g.nodes[hNode].neighbors) {
                                                                        if (!allSystemNodes.count(nei) && g.nodes[nei].atomicNumber > 1) {
                                                                            n1UnsubstitutedNH = false;
                                                                            break;
                                                                        }
                                                                    }
                                                                }
                                                                int c4 = (hSize == 6) ? heteroCycle[(idxH + 3) % hSize] : -1;
                                                                bool c4HasDblO = false;
                                                                if (c4 != -1 && g.nodes[c4].atomicNumber == 6) {
                                                                    for (size_t j = 0; j < g.nodes[c4].neighbors.size(); ++j) {
                                                                        int nei = g.nodes[c4].neighbors[j];
                                                                        if (!allSystemNodes.count(nei) && g.nodes[c4].bondOrders[j] == 2 &&
                                                                            g.nodes[nei].atomicNumber == 8 && g.nodes[nei].neighbors.size() == 1) {
                                                                            c4HasDblO = true;
                                                                            break;
                                                                        }
                                                                    }
                                                                }
                                                                int totalChalcC = 0;
                                                                bool hasOtherAcylC = false;
                                                                for (int rn : allSystemNodes) {
                                                                    if (g.nodes[rn].atomicNumber != 6) continue;
                                                                    for (size_t j = 0; j < g.nodes[rn].neighbors.size(); ++j) {
                                                                        int nei = g.nodes[rn].neighbors[j];
                                                                        if (allSystemNodes.count(nei)) continue;
                                                                        int bo = g.nodes[rn].bondOrders[j];
                                                                        int nz = g.nodes[nei].atomicNumber;
                                                                        if (bo == 2 && (nz == 8 || nz == 16) && g.nodes[nei].neighbors.size() == 1) {
                                                                            totalChalcC++;
                                                                        } else if (rn != c4 && bo == 1 && nz == 6 && !hasOtherAcylC) {
                                                                            for (size_t m = 0; m < g.nodes[nei].neighbors.size(); ++m) {
                                                                                int cNei = g.nodes[nei].neighbors[m];
                                                                                if (g.nodes[cNei].atomicNumber == 8 && g.nodes[nei].bondOrders[m] == 2) {
                                                                                    hasOtherAcylC = true;
                                                                                    break;
                                                                                }
                                                                            }
                                                                        }
                                                                    }
                                                                }
                                                                resultName = (n1UnsubstitutedNH && c4HasDblO && totalChalcC == 1 && hasOtherAcylC)
                                                                    ? QStringLiteral("1,4-dihydroquinoline")
                                                                    : QStringLiteral("quinoline");
                                                            }
                                                            else if (hType == RingType::PYRAN || hType == RingType::THIOPYRAN) {
                                                                QString stemC = (hType == RingType::PYRAN) ? "chromene" : "thiochromene";
                                                                std::set<int> subNodesP31;
                                                                for (int n : allSystemNodes) {
                                                                    for (int nei : g.nodes[n].neighbors) {
                                                                        if (!allSystemNodes.count(nei)) subNodesP31.insert(n);
                                                                    }
                                                                }
                                                                std::map<int, QString> localLocMap = computePeripheralNumbering(g, ring1Nodes, ring2Nodes, bhA, bhB, subNodesP31);
                                                                int indH = findIndicatedHydrogenLocant(g, heteroCycle);
                                                                QString ihPfx;
                                                                if (indH > 0) {
                                                                    int ihNode = heteroCycle[indH - 1];
                                                                    if (localLocMap.count(ihNode) && !localLocMap[ihNode].endsWith("a") && !localLocMap[ihNode].endsWith("b")) {
                                                                        ihPfx = localLocMap[ihNode] + "H-";
                                                                    }
                                                                }
                                                                resultName = ihPfx + stemC;
                                                            }
                                                        } else if (minDist == 2) {
                                                            if (hType == RingType::FURAN) resultName = "isobenzofuran";
                                                            else if (hType == RingType::THIOPHENE) resultName = "isobenzothiophene";
                                                            else if (hType == RingType::SELENOPHENE) resultName = "isobenzoselenophene";
                                                            else if (hType == RingType::TELLUROPHENE) resultName = "isobenzotellurophene";
                                                            else if (hType == RingType::PHOSPHININE) resultName = "isobenzophosphinine";
                                                            else if (hType == RingType::PYRROLE) resultName = "isoindole";
                                                            else if (hType == RingType::PYRIDINE) resultName = "isoquinoline";
                                                            else if (hType == RingType::PYRAN || hType == RingType::THIOPYRAN) {
                                                                QString stemC = (hType == RingType::PYRAN) ? "isochromene" : "isothiochromene";
                                                                std::set<int> subNodesP31;
                                                                for (int n : allSystemNodes) {
                                                                    for (int nei : g.nodes[n].neighbors) {
                                                                        if (!allSystemNodes.count(nei)) subNodesP31.insert(n);
                                                                    }
                                                                }
                                                                std::map<int, QString> localLocMap = computePeripheralNumbering(g, ring1Nodes, ring2Nodes, bhA, bhB, subNodesP31);
                                                                int indH = findIndicatedHydrogenLocant(g, heteroCycle);
                                                                QString ihPfx;
                                                                if (indH > 0) {
                                                                    int ihNode = heteroCycle[indH - 1];
                                                                    if (localLocMap.count(ihNode) && !localLocMap[ihNode].endsWith("a") && !localLocMap[ihNode].endsWith("b")) {
                                                                        ihPfx = localLocMap[ihNode] + "H-";
                                                                    }
                                                                }
                                                                resultName = ihPfx + stemC;
                                                            }
                                                        }
                                                    }
                                                }
                                            } else if (hType == RingType::IMIDAZOLE) {
                                                resultName = "benzimidazole";
                                            } else if (hType == RingType::THIAZOLE) {
                                                resultName = "[1,3]benzothiazole";
                                            } else if (hType == RingType::OXAZOLE) {
                                                resultName = "[1,3]benzoxazole";
                                            } else if (hType == RingType::PYRIMIDINE) {
                                                resultName = "quinazoline";
                                            } else if (hType == RingType::PYRAZINE) {
                                                resultName = "quinoxaline";
                                            } else if (hType == RingType::PYRIDAZINE) {
                                                if (ringHeteroNodes.size() == 2) {
                                                    int h1 = ringHeteroNodes[0];
                                                    int h2 = ringHeteroNodes[1];
                                                    int idxH1 = -1, idxH2 = -1;
                                                    for (int i = 0; i < hSize; ++i) {
                                                        if (heteroCycle[i] == h1) idxH1 = i;
                                                        if (heteroCycle[i] == h2) idxH2 = i;
                                                    }
                                                    if (idxH1 != -1 && idxH2 != -1) {
                                                        int minDist = std::min({
                                                            getDistInCycle(idxH1, idxA),
                                                            getDistInCycle(idxH1, idxB),
                                                            getDistInCycle(idxH2, idxA),
                                                            getDistInCycle(idxH2, idxB)
                                                        });
                                                        if (minDist == 1) resultName = "cinnoline";
                                                        else if (minDist == 2) resultName = "phthalazine";
                                                    }
                                                }
                                            } else if (hType == RingType::AZEPINE || hType == RingType::OXEPINE ||
                                                       hType == RingType::THIEPINE || hType == RingType::SELENEPINE ||
                                                       hType == RingType::TELLUREPINE) {
                                                if (ringHeteroNodes.size() == 1) {
                                                    int hNode = ringHeteroNodes[0];
                                                    int idxH = -1;
                                                    for (int i = 0; i < hSize; ++i) {
                                                        if (heteroCycle[i] == hNode) idxH = i;
                                                    }
                                                    if (idxH != -1) {
                                                        int minDist = std::min(getDistInCycle(idxH, idxA), getDistInCycle(idxH, idxB));
                                                        if (minDist >= 1 && minDist <= 3) {
                                                            QString stem;
                                                            if (hType == RingType::AZEPINE) stem = "azepine";
                                                            else if (hType == RingType::OXEPINE) stem = "oxepine";
                                                            else if (hType == RingType::THIEPINE) stem = "thiepine";
                                                            else if (hType == RingType::SELENEPINE) stem = "selenepine";
                                                            else stem = "tellurepine";

                                                            QString benzoPfx = (isVowel(stem[0])) ? "benz" : "benzo";
                                                            std::set<int> subNodesP31;
                                                            for (int n : allSystemNodes) {
                                                                for (int nei : g.nodes[n].neighbors) {
                                                                    if (!allSystemNodes.count(nei)) subNodesP31.insert(n);
                                                                }
                                                            }
                                                            std::map<int, QString> localLocMap = computePeripheralNumbering(g, ring1Nodes, ring2Nodes, bhA, bhB, subNodesP31);
                                                            if (matchedPartialDiazepinone) {
                                                                QString ihLocStr = (p31IndicatedHNode != -1 && localLocMap.count(p31IndicatedHNode))
                                                                    ? localLocMap[p31IndicatedHNode] : QString();
                                                                bool hasIh = (p31IndicatedHNode != -1);
                                                                QStringList hydroLocStrs;
                                                                bool hydroValid = !hasIh || (!ihLocStr.isEmpty() && !ihLocStr.endsWith("a") && !ihLocStr.endsWith("b"));
                                                                for (int hn : p31HydroNodes) {
                                                                    QString hLoc = localLocMap.count(hn) ? localLocMap[hn] : QString();
                                                                    if (hLoc.isEmpty() || hLoc.endsWith("a") || hLoc.endsWith("b")) { hydroValid = false; break; }
                                                                    hydroLocStrs.append(hLoc);
                                                                }
                                                                if (hydroValid) {
                                                                    std::sort(hydroLocStrs.begin(), hydroLocStrs.end(), locantLess);
                                                                    QString hydroPfx = hydroLocStrs.isEmpty()
                                                                        ? QString()
                                                                        : (hydroLocStrs.join(",") + "-" + multiPrefix(static_cast<int>(hydroLocStrs.size())) + "hydro-");
                                                                    QString ihPart = hasIh ? (ihLocStr + "H-") : QString();
                                                                    resultName = hydroPfx + ihPart + QString::number(minDist) + "-" + benzoPfx + stem;
                                                                }
                                                            } else {
                                                                QString ihPfx;
                                                                for (int hn : heteroNodes) {
                                                                    if (hn == bhA || hn == bhB) continue;
                                                                    bool allSingleInSys = true;
                                                                    for (size_t j = 0; j < g.nodes[hn].neighbors.size(); ++j) {
                                                                        if (allSystemNodes.count(g.nodes[hn].neighbors[j]) && g.nodes[hn].bondOrders[j] != 1) {
                                                                            allSingleInSys = false;
                                                                            break;
                                                                        }
                                                                    }
                                                                    if (allSingleInSys && g.nodes[hn].totalH >= 1 && localLocMap.count(hn)) {
                                                                        const QString &ihLoc = localLocMap[hn];
                                                                        if (!ihLoc.isEmpty() && !ihLoc.endsWith("a") && !ihLoc.endsWith("b")) {
                                                                            ihPfx = ihLoc + "H-";
                                                                        }
                                                                        break;
                                                                    }
                                                                }
                                                                resultName = ihPfx + QString::number(minDist) + "-" + benzoPfx + stem;
                                                            }
                                                        }
                                                    }
                                                }
                                            } else if (hType == RingType::ISOTHIAZOLE || hType == RingType::ISOXAZOLE) {
                                                if (ringHeteroNodes.size() == 2) {
                                                    int het1 = ringHeteroNodes[0];
                                                    int het2 = ringHeteroNodes[1];
                                                    int idxHet1 = -1, idxHet2 = -1;
                                                    for (int i = 0; i < hSize; ++i) {
                                                        if (heteroCycle[i] == het1) idxHet1 = i;
                                                        if (heteroCycle[i] == het2) idxHet2 = i;
                                                    }
                                                    if (idxHet1 != -1 && idxHet2 != -1) {
                                                        int hetChalcogen = -1, hetN = -1;
                                                        int idxChalcogen = -1, idxN = -1;
                                                        if (g.nodes[het1].atomicNumber == 7) {
                                                            hetN = het1; idxN = idxHet1;
                                                            hetChalcogen = het2; idxChalcogen = idxHet2;
                                                        } else if (g.nodes[het2].atomicNumber == 7) {
                                                            hetN = het2; idxN = idxHet2;
                                                            hetChalcogen = het1; idxChalcogen = idxHet1;
                                                        }
                                                        if (hetN != -1 && hetChalcogen != -1 && idxN != -1 && idxChalcogen != -1) {
                                                            int minDistN = std::min(getDistInCycle(idxN, idxA), getDistInCycle(idxN, idxB));
                                                            int minDistChalcogen = std::min(getDistInCycle(idxChalcogen, idxA), getDistInCycle(idxChalcogen, idxB));
                                                            if (minDistN < minDistChalcogen) {
                                                                if (hType == RingType::ISOTHIAZOLE) resultName = "[2,1]benzothiazole";
                                                                else if (hType == RingType::ISOXAZOLE) resultName = "[2,1]benzoxazole";
                                                            } else {
                                                                if (hType == RingType::ISOTHIAZOLE) resultName = "[1,2]benzothiazole";
                                                                else if (hType == RingType::ISOXAZOLE) resultName = "[1,2]benzoxazole";
                                                            }
                                                        }
                                                    }
                                                }
                                            } else if (hType == RingType::GENERAL_HETEROCYCLE) {
                                                if (isOxineAzineExcluded(g, ringHeteroNodes, hSize)) {
                                                    return {false, "Phase 31: no match", "", {}};
                                                }
                                                auto buildFromFusionAtom = [&](int fusionIdx, int otherFusionIdx) {
                                                    int dir = ((fusionIdx + 1) % hSize == otherFusionIdx) ? -1 : 1;
                                                    int startIdx = (fusionIdx + dir + hSize) % hSize;
                                                    std::vector<int> cand(hSize);
                                                    for (int i = 0; i < hSize; ++i) {
                                                        cand[i] = heteroCycle[((startIdx + dir * i) % hSize + hSize) % hSize];
                                                    }
                                                    return cand;
                                                };
                                                std::vector<int> candFromA = buildFromFusionAtom(idxA, idxB);
                                                std::vector<int> candFromB = buildFromFusionAtom(idxB, idxA);

                                                auto heteroLocants = [&](const std::vector<int> &cand) {
                                                    std::vector<int> locs;
                                                    for (int i = 0; i < hSize; ++i) {
                                                        if (g.nodes[cand[i]].atomicNumber != 6) locs.push_back(i + 1);
                                                    }
                                                    return locs;
                                                };
                                                std::vector<int> locsA = heteroLocants(candFromA);
                                                std::vector<int> locsB = heteroLocants(candFromB);
                                                const std::vector<int> &chosenCand = (locsA <= locsB) ? candFromA : candFromB;

                                                std::map<int, QString> localLocantMap = computePeripheralNumbering(g, ring1Nodes, ring2Nodes, bhA, bhB);

                                                if (ringHeteroNodes.size() == 2) {
                                                    int zA0 = g.nodes[ringHeteroNodes[0]].atomicNumber;
                                                    int zB0 = g.nodes[ringHeteroNodes[1]].atomicNumber;
                                                    bool exactlyOneIsN = (zA0 == 7) != (zB0 == 7);
                                                    if (exactlyOneIsN) {
                                                        int nNode = (zA0 == 7) ? ringHeteroNodes[0] : ringHeteroNodes[1];
                                                        int xNode = (zA0 == 7) ? ringHeteroNodes[1] : ringHeteroNodes[0];
                                                        int xZ0 = g.nodes[xNode].atomicNumber;
                                                        if (hwSeniorityRank(xZ0) < hwSeniorityRank(7)) {
                                                            auto numericLocantPart = [](const QString &s) -> int {
                                                                QString digits;
                                                                for (QChar c : s) { if (c.isDigit()) digits += c; else break; }
                                                                return digits.isEmpty() ? -1 : digits.toInt();
                                                            };
                                                            QString nLocStr = localLocantMap.count(nNode) ? localLocantMap[nNode] : QString();
                                                            QString xLocStr = localLocantMap.count(xNode) ? localLocantMap[xNode] : QString();
                                                            int nNum = numericLocantPart(nLocStr), xNum = numericLocantPart(xLocStr);
                                                            if (nNum >= 0 && xNum >= 0 && nNum < xNum) {
                                                                return {false, "Heteroatom seniority between nitrogen and a more senior chalcogen (O/S/Se/Te) in this fused ring could not be verified as correctly numbered; rejecting rather than risk an incorrectly ordered locant.", "", {}};
                                                            }
                                                        }
                                                    }
                                                }

                                                static const int citOrd[] = {8, 16, 34, 52, 7, 15, 33, 51, 83, 14, 32, 50, 82, 5};
                                                static const int citOrdLen = 14;
                                                std::map<int, std::vector<QString>> locStrsByZ;
                                                std::vector<int> allZ;
                                                bool allLocantsNumeric = true;
                                                for (int i = 0; i < hSize; ++i) {
                                                    int node = chosenCand[i];
                                                    int zz = g.nodes[node].atomicNumber;
                                                    if (zz != 6) {
                                                        QString locStr = localLocantMap.count(node) ? localLocantMap[node] : QString();
                                                        if (locStr.isEmpty() || locStr.endsWith("a") || locStr.endsWith("b")) {
                                                            allLocantsNumeric = false;
                                                        }
                                                        locStrsByZ[zz].push_back(locStr);
                                                        allZ.push_back(zz);
                                                    }
                                                }

                                                if (allLocantsNumeric) {
                                                    QStringList allLStrs;
                                                    for (int k = 0; k < citOrdLen; ++k) {
                                                        auto it2 = locStrsByZ.find(citOrd[k]);
                                                        if (it2 != locStrsByZ.end()) {
                                                            std::sort(it2->second.begin(), it2->second.end(), locantLess);
                                                            for (const QString &l : it2->second) allLStrs.append(l);
                                                        }
                                                    }
                                                    QString locPfx = allLStrs.join(",") + "-";
                                                    QString ePfxs;
                                                    for (int k = 0; k < citOrdLen; ++k) {
                                                        int zz = citOrd[k];
                                                        auto it2 = locStrsByZ.find(zz);
                                                        if (it2 == locStrsByZ.end()) continue;
                                                        int cnt = static_cast<int>(it2->second.size());
                                                        QString ap = hwAPrefix(zz);
                                                        QString mp = multiPrefix(cnt);
                                                        if (mp.endsWith('a') && isVowel(ap[0])) mp.chop(1);
                                                        QString chunk = mp + ap;
                                                        if (!ePfxs.isEmpty() && ePfxs.endsWith('a') && chunk.startsWith('a')) ePfxs.chop(1);
                                                        ePfxs += chunk;
                                                    }
                                                    QString st = hwGeneralRingStem(hSize, allZ);
                                                    if (!st.isEmpty()) {
                                                        if (ePfxs.endsWith('a') && isVowel(st[0])) ePfxs.chop(1);
                                                        QString bareStem = ePfxs + st;
                                                        QString benzoPrefix = "benzo";
                                                        if (!bareStem.isEmpty() && isVowel(bareStem[0])) benzoPrefix.chop(1);

                                                        if (matchedPartialDiazepinone) {
                                                            QString ihLocStr = (p31IndicatedHNode != -1 && localLocantMap.count(p31IndicatedHNode))
                                                                ? localLocantMap[p31IndicatedHNode] : QString();
                                                            bool hasIh = (p31IndicatedHNode != -1);
                                                            QStringList hydroLocStrs;
                                                            bool hydroValid = !hasIh || (!ihLocStr.isEmpty() && !ihLocStr.endsWith("a") && !ihLocStr.endsWith("b"));
                                                            for (int hn : p31HydroNodes) {
                                                                QString hLoc = localLocantMap.count(hn) ? localLocantMap[hn] : QString();
                                                                if (hLoc.isEmpty() || hLoc.endsWith("a") || hLoc.endsWith("b")) { hydroValid = false; break; }
                                                                hydroLocStrs.append(hLoc);
                                                            }
                                                            if (hydroValid) {
                                                                std::sort(hydroLocStrs.begin(), hydroLocStrs.end(), locantLess);
                                                                QString hydroPfx = hydroLocStrs.isEmpty()
                                                                    ? QString()
                                                                    : (hydroLocStrs.join(",") + "-" + multiPrefix(static_cast<int>(hydroLocStrs.size())) + "hydro-");
                                                                QString ihPart = hasIh ? (ihLocStr + "H-") : QString();
                                                                resultName = hydroPfx + ihPart + locPfx + benzoPrefix + bareStem;
                                                            }
                                                        } else {
                                                            int indicatedH = findIndicatedHydrogenLocant(g, chosenCand);
                                                            QString ihPfx;
                                                            if (indicatedH > 0) {
                                                                int ihNode = chosenCand[indicatedH - 1];
                                                                QString ihLocStr = localLocantMap.count(ihNode) ? localLocantMap[ihNode] : QString();
                                                                if (!ihLocStr.isEmpty() && !ihLocStr.endsWith("a") && !ihLocStr.endsWith("b")) {
                                                                    ihPfx = ihLocStr + "H-";
                                                                }
                                                            }
                                                            resultName = ihPfx + locPfx + benzoPrefix + bareStem;
                                                        }
                                                    }
                                                }
                                            }
                                        }
                                    }

                                    if (!resultName.isEmpty()) {
                                        std::vector<std::pair<int, int>> ringSubstituents;
                                        for (int n : allSystemNodes) {
                                            for (int nei : g.nodes[n].neighbors) {
                                                if (!allSystemNodes.count(nei)) {
                                                    ringSubstituents.push_back({n, nei});
                                                }
                                            }
                                        }

                                        std::set<int> substituentBearingNodes;
                                        for (const auto &subPair : ringSubstituents) {
                                            substituentBearingNodes.insert(subPair.first);
                                        }
                                        std::set<int> p31PrincipalNodes;
                                        for (int n : allSystemNodes) {
                                            if (g.nodes[n].atomicNumber != 6) continue;
                                            for (size_t k = 0; k < g.nodes[n].neighbors.size(); ++k) {
                                                int nei = g.nodes[n].neighbors[k];
                                                if (!allSystemNodes.count(nei) && g.nodes[n].bondOrders[k] == 2 &&
                                                    (g.nodes[nei].atomicNumber == 8 || g.nodes[nei].atomicNumber == 16) &&
                                                    g.nodes[nei].neighbors.size() == 1) {
                                                    p31PrincipalNodes.insert(n);
                                                    break;
                                                }
                                            }
                                        }

                                        std::map<int, QString> locantMap = computePeripheralNumbering(g, ring1Nodes, ring2Nodes, bhA, bhB, substituentBearingNodes, false, p31PrincipalNodes);
                                        if (locantMap.empty()) {
                                            return {false, "Fused ring systems other than naphthalene are not supported in this phase.", "", {}};
                                        }
                                        return {true, "", resultName, locantMap};
                                    }
                                }
                            }
                        }
                    }
                }
            }
    }
    return {false, "Phase 31: no match", "", {}};
}

TwoRingHeteroResult detectTwoRingHeteroFusion(
    const Graph &g,
    int mol,
    const std::map<int, int> &indigoToGraphIdx,
    const std::vector<std::set<int>> *ringSubsetOverride,
    bool allowOxoLactam) {
    TwoRingHeteroResult out;
    std::vector<std::set<int>> sssrRings;
    if (ringSubsetOverride) {
        sssrRings = *ringSubsetOverride;
    } else {
        int sssrIter = indigoIterateSSSR(mol);
        if (sssrIter >= 0) {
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
        }
    }

    if (sssrRings.size() != 2 ||
        (sssrRings[0].size() != 5 && sssrRings[0].size() != 6) ||
        (sssrRings[1].size() != 5 && sssrRings[1].size() != 6)) {
        return out;
    }

    std::set<int> ring1Nodes, ring2Nodes;
    for (int idx : sssrRings[0]) {
        if (indigoToGraphIdx.count(idx)) ring1Nodes.insert(indigoToGraphIdx.at(idx));
    }
    for (int idx : sssrRings[1]) {
        if (indigoToGraphIdx.count(idx)) ring2Nodes.insert(indigoToGraphIdx.at(idx));
    }
    if ((ring1Nodes.size() != 5 && ring1Nodes.size() != 6) ||
        (ring2Nodes.size() != 5 && ring2Nodes.size() != 6)) {
        return out;
    }

    std::vector<int> sharedNodes;
    for (int n : ring1Nodes) {
        if (ring2Nodes.count(n)) sharedNodes.push_back(n);
    }
    if (sharedNodes.size() != 2) return out;

    int bhA = sharedNodes[0];
    int bhB = sharedNodes[1];
    bool bhBonded = false;
    for (int nei : g.nodes[bhA].neighbors) {
        if (nei == bhB) { bhBonded = true; break; }
    }
    bool bhBothC = (g.nodes[bhA].atomicNumber == 6 && g.nodes[bhB].atomicNumber == 6);
    bool bhOneN = ((g.nodes[bhA].atomicNumber == 7 && g.nodes[bhB].atomicNumber == 6) ||
                   (g.nodes[bhA].atomicNumber == 6 && g.nodes[bhB].atomicNumber == 7));
    if (!bhBonded || (!bhBothC && !bhOneN)) return out;

    int bhN = (g.nodes[bhA].atomicNumber == 7) ? bhA : ((g.nodes[bhB].atomicNumber == 7) ? bhB : -1);
    std::set<int> allSystemNodes = ring1Nodes;
    allSystemNodes.insert(ring2Nodes.begin(), ring2Nodes.end());
    if (allSystemNodes.size() != ring1Nodes.size() + ring2Nodes.size() - 2) return out;

    auto buildCycle = [&](const std::set<int> &rNodes) -> std::vector<int> {
        int rSize = static_cast<int>(rNodes.size());
        std::vector<int> cycle;
        int startNode = *rNodes.begin();
        cycle.push_back(startNode);
        int current = startNode;
        int previous = -1;
        for (int step = 1; step < rSize; ++step) {
            int nextNode = -1;
            for (int nei : g.nodes[current].neighbors) {
                if (rNodes.count(nei) && nei != previous) {
                    if (step == rSize - 1) {
                        bool connectedToStart = false;
                        for (int startNei : g.nodes[nei].neighbors) {
                            if (startNei == startNode) { connectedToStart = true; break; }
                        }
                        if (!connectedToStart) continue;
                    }
                    nextNode = nei;
                    break;
                }
            }
            if (nextNode == -1) break;
            previous = current;
            current = nextNode;
            cycle.push_back(current);
        }
        if (static_cast<int>(cycle.size()) != rSize) return {};
        return cycle;
    };

    std::vector<int> cycle1 = buildCycle(ring1Nodes);
    std::vector<int> cycle2 = buildCycle(ring2Nodes);
    if (cycle1.size() != ring1Nodes.size() || cycle2.size() != ring2Nodes.size()) return out;

    std::vector<int> rHetero1, rHetero2;
    for (int n : ring1Nodes) if (g.nodes[n].atomicNumber != 6) rHetero1.push_back(n);
    for (int n : ring2Nodes) if (g.nodes[n].atomicNumber != 6) rHetero2.push_back(n);

    RingType type1, type2;
    QString dummyRoot1, dummyRoot2, classErr1, classErr2;
    bool c1Ok = classifyMonocyclicHeteroRing(g, rHetero1, static_cast<int>(ring1Nodes.size()), cycle1, type1, dummyRoot1, classErr1);
    bool c2Ok = classifyMonocyclicHeteroRing(g, rHetero2, static_cast<int>(ring2Nodes.size()), cycle2, type2, dummyRoot2, classErr2);

    auto isSupportedGeneralFusionHetero = [&](RingType t, const std::vector<int> &hNodes, int rSize) -> bool {
        if (t != RingType::GENERAL_HETEROCYCLE) return false;
        if (rSize == 5 && hNodes.size() >= 3 && hNodes.size() <= 4) {
            for (int n : hNodes) {
                int z = g.nodes[n].atomicNumber;
                if (z != 7 && z != 8 && z != 16) return false;
            }
            return true;
        }
        if (rSize == 6 && hNodes.size() >= 3 && hNodes.size() <= 4) {
            for (int n : hNodes) {
                if (g.nodes[n].atomicNumber != 7) return false;
            }
            return true;
        }
        return false;
    };

    auto isAllowedType = [&](RingType t, const std::vector<int> &hNodes, int rSize) {
        return t == RingType::BENZENE ||
               t == RingType::PYRAN || t == RingType::THIOPYRAN ||
               t == RingType::FURAN || t == RingType::THIOPHENE ||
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
               t == RingType::TELLUREPINE ||
               isSupportedGeneralFusionHetero(t, hNodes, rSize);
    };

    auto isNHType = [&](RingType t, const std::vector<int> &hNodes, int rSize) {
        if (t == RingType::PYRROLE || t == RingType::IMIDAZOLE || t == RingType::PYRAZOLE) return true;
        if (rSize == 5 && isSupportedGeneralFusionHetero(t, hNodes, rSize)) {
            for (int n : hNodes) {
                if (g.nodes[n].atomicNumber != 7) return false;
            }
            return true;
        }
        return false;
    };

    std::vector<int> hydroNodes;
    bool c1Sat = false, c2Sat = false;
    auto classifyLactamMancudePartner = [&](const std::set<int> &rNodes,
                                           const std::vector<int> &cycle,
                                           const std::vector<int> &hetero,
                                           RingType &outType,
                                           QString &outRoot) -> bool {
        if (!allowOxoLactam || (rNodes.size() != 5 && rNodes.size() != 6)) return false;
        if (hetero.empty() || hetero.size() > 4) return false;
        for (int hn : hetero) {
            if (g.nodes[hn].atomicNumber != 7) return false;
        }
        int lactamCCount = 0;
        int lactamNCount = 0;
        int maxLactam = (rNodes.size() == 6 && hetero.size() == 2) ? 2 : 1;
        for (int n : rNodes) {
            if (n == bhA || n == bhB) continue;
            if (g.nodes[n].atomicNumber == 6 && g.nodes[n].totalH == 0) {
                int oxoExo = 0;
                int singleExo = 0;
                for (size_t k = 0; k < g.nodes[n].neighbors.size(); ++k) {
                    int nb = g.nodes[n].neighbors[k];
                    if (!allSystemNodes.count(nb)) {
                        if (g.nodes[n].bondOrders[k] == 2 && g.nodes[nb].atomicNumber == 8 && g.nodes[nb].neighbors.size() == 1) {
                            oxoExo++;
                        } else if (g.nodes[n].bondOrders[k] == 1) {
                            singleExo++;
                        } else {
                            return false;
                        }
                    }
                }
                if (oxoExo == 1 && singleExo == 0) {
                    if (++lactamCCount > maxLactam) return false;
                } else if (!(oxoExo == 0 && singleExo == 1)) {
                    return false;
                }
            } else if (g.nodes[n].atomicNumber == 7) {
                int exo = 0;
                for (size_t k = 0; k < g.nodes[n].neighbors.size(); ++k) {
                    int nb = g.nodes[n].neighbors[k];
                    if (!allSystemNodes.count(nb)) {
                        if (g.nodes[n].bondOrders[k] != 1) return false;
                        exo++;
                    }
                }
                if ((g.nodes[n].totalH == 1 && exo == 0) || (g.nodes[n].totalH == 0 && exo == 1)) {
                    if (++lactamNCount > maxLactam) return false;
                }
            }
        }
        if (lactamCCount == 0) return false;
        int rSz = static_cast<int>(rNodes.size());
        if (rSz == 6) {
            if (hetero.size() == 1) { outType = RingType::PYRIDINE; outRoot = "pyridine"; return true; }
            if (hetero.size() == 2) {
                int i0 = -1, i1 = -1;
                for (int i = 0; i < 6; ++i) {
                    if (cycle[i] == hetero[0]) i0 = i;
                    if (cycle[i] == hetero[1]) i1 = i;
                }
                int sep = std::min(std::abs(i0 - i1), 6 - std::abs(i0 - i1));
                if (sep == 1) { outType = RingType::PYRIDAZINE; outRoot = "pyridazine"; return true; }
                if (sep == 2) { outType = RingType::PYRIMIDINE; outRoot = "pyrimidine"; return true; }
                if (sep == 3) { outType = RingType::PYRAZINE; outRoot = "pyrazine"; return true; }
                return false;
            }
            if (tryGeneralHeterocycle(g, hetero, rSz, outRoot)) {
                outType = RingType::GENERAL_HETEROCYCLE;
                return true;
            }
        }
        return false;
    };

    auto classifySaturatedPartner6 = [&](const std::set<int> &rNodes,
                                         const std::vector<int> &cycle,
                                         const std::vector<int> &hetero,
                                         RingType &outType,
                                         QString &outRoot,
                                         std::vector<int> &outHydro) -> bool {
        outHydro.clear();
        if (rNodes.size() != 6 || (!bhBothC && !bhOneN)) return false;
        if (hetero.size() > 2) return false;
        if (hetero.size() == 1) {
            int z = g.nodes[hetero[0]].atomicNumber;
            if (z != 7 && z != 8 && z != 16) return false;
        } else if (hetero.size() == 2) {
            for (int hn : hetero) {
                if (g.nodes[hn].atomicNumber != 7) return false;
            }
        }
        for (size_t i = 0; i < cycle.size(); ++i) {
            int u = cycle[i];
            int v = cycle[(i + 1) % cycle.size()];
            int bOrder = 0;
            for (size_t k = 0; k < g.nodes[u].neighbors.size(); ++k) {
                if (g.nodes[u].neighbors[k] == v) { bOrder = g.nodes[u].bondOrders[k]; break; }
            }
            bool isBhEdge = (u == bhA && v == bhB) || (u == bhB && v == bhA);
            if (isBhEdge) {
                if (bhBothC) {
                    if (bOrder != 2 && bOrder != 4) return false;
                } else {
                    if (bOrder != 1 && bOrder != 2 && bOrder != 4) return false;
                }
            } else {
                if (bOrder != 1) return false;
            }
        }
        for (int n : rNodes) {
            if (n == bhA || n == bhB) continue;
            int exoCount = 0;
            bool badExoOrder = false;
            int z = g.nodes[n].atomicNumber;
            for (size_t k = 0; k < g.nodes[n].neighbors.size(); ++k) {
                int nb = g.nodes[n].neighbors[k];
                if (!allSystemNodes.count(nb)) {
                    if (z == 16 && g.nodes[nb].atomicNumber == 8 && g.nodes[n].bondOrders[k] == 2 &&
                        g.nodes[nb].neighbors.size() == 1) {
                        continue;
                    }
                    ++exoCount;
                    if (g.nodes[n].bondOrders[k] != 1) badExoOrder = true;
                }
            }
            if (badExoOrder) return false;
            if (z == 6) {
                if (g.nodes[n].totalH + exoCount != 2) return false;
            } else if (z == 7) {
                int nCharge = 0;
                if (g.nodes[n].indigoIdx >= 0) {
                    int aH = indigoGetAtom(mol, g.nodes[n].indigoIdx);
                    if (aH >= 0) { indigoGetCharge(aH, &nCharge); indigoFree(aH); }
                }
                if (nCharge != 0 || g.nodes[n].totalH + exoCount != 1) return false;
            } else if (z == 8 || z == 16) {
                if (g.nodes[n].totalH + exoCount != 0) return false;
            } else {
                return false;
            }
            outHydro.push_back(n);
        }
        if (hetero.empty()) {
            outType = RingType::BENZENE;
            outRoot = QStringLiteral("benzene");
            return true;
        }
        if (hetero.size() == 1) {
            int z = g.nodes[hetero[0]].atomicNumber;
            if (z == 7) { outType = RingType::PYRIDINE; outRoot = QStringLiteral("pyridine"); return true; }
            if (z == 8) { outType = RingType::PYRAN; outRoot = QStringLiteral("pyran"); return true; }
            if (z == 16) { outType = RingType::THIOPYRAN; outRoot = QStringLiteral("thiopyran"); return true; }
            return false;
        }
        int idx0 = -1, idx1 = -1;
        for (int i = 0; i < 6; ++i) {
            if (cycle[i] == hetero[0]) idx0 = i;
            if (cycle[i] == hetero[1]) idx1 = i;
        }
        if (idx0 < 0 || idx1 < 0) return false;
        int dist = std::abs(idx0 - idx1);
        int sep = std::min(dist, 6 - dist);
        if (sep == 1) { outType = RingType::PYRIDAZINE; outRoot = QStringLiteral("pyridazine"); return true; }
        if (sep == 2) { outType = RingType::PYRIMIDINE; outRoot = QStringLiteral("pyrimidine"); return true; }
        if (sep == 3) { outType = RingType::PYRAZINE; outRoot = QStringLiteral("pyrazine"); return true; }
        return false;
    };

    bool usedLactamPartner = false;
    bool m1Ok = c1Ok && isAllowedType(type1, rHetero1, static_cast<int>(ring1Nodes.size()));
    bool m2Ok = c2Ok && isAllowedType(type2, rHetero2, static_cast<int>(ring2Nodes.size()));
    if (!m1Ok && m2Ok) {
        if (classifyLactamMancudePartner(ring1Nodes, cycle1, rHetero1, type1, dummyRoot1)) {
            c1Ok = true; m1Ok = isAllowedType(type1, rHetero1, static_cast<int>(ring1Nodes.size()));
            usedLactamPartner = m1Ok;
        } else {
            c1Sat = classifySaturatedPartner6(ring1Nodes, cycle1, rHetero1, type1, dummyRoot1, hydroNodes);
            if (c1Sat) { c1Ok = true; m1Ok = true; }
        }
    } else if (!m2Ok && m1Ok) {
        if (classifyLactamMancudePartner(ring2Nodes, cycle2, rHetero2, type2, dummyRoot2)) {
            c2Ok = true; m2Ok = isAllowedType(type2, rHetero2, static_cast<int>(ring2Nodes.size()));
            usedLactamPartner = m2Ok;
        } else {
            c2Sat = classifySaturatedPartner6(ring2Nodes, cycle2, rHetero2, type2, dummyRoot2, hydroNodes);
            if (c2Sat) { c2Ok = true; m2Ok = true; }
        }
    } else if (!m1Ok && !m2Ok) {
        if (classifyLactamMancudePartner(ring1Nodes, cycle1, rHetero1, type1, dummyRoot1)) {
            c2Sat = classifySaturatedPartner6(ring2Nodes, cycle2, rHetero2, type2, dummyRoot2, hydroNodes);
            if (c2Sat && isAllowedType(type1, rHetero1, static_cast<int>(ring1Nodes.size()))) {
                c1Ok = true; m1Ok = true; usedLactamPartner = true;
                c2Ok = true; m2Ok = true;
            } else {
                hydroNodes.clear();
            }
        }
        if ((!m1Ok || !m2Ok) && classifyLactamMancudePartner(ring2Nodes, cycle2, rHetero2, type2, dummyRoot2)) {
            c1Sat = classifySaturatedPartner6(ring1Nodes, cycle1, rHetero1, type1, dummyRoot1, hydroNodes);
            if (c1Sat && isAllowedType(type2, rHetero2, static_cast<int>(ring2Nodes.size()))) {
                c1Ok = true; m1Ok = true;
                c2Ok = true; m2Ok = true; usedLactamPartner = true;
            } else {
                hydroNodes.clear();
            }
        }
    }

    if (!m1Ok || !m2Ok) {
        return out;
    }
    if (rHetero1.empty() && rHetero2.empty()) {
        return out;
    }

    bool type1IsNH = !c1Sat && isNHType(type1, rHetero1, static_cast<int>(ring1Nodes.size()));
    bool type2IsNH = !c2Sat && isNHType(type2, rHetero2, static_cast<int>(ring2Nodes.size()));
    bool validH = true;
    int nhNode = -1;
    int addedHNode = -1;
    bool needsIndH = false;
    std::set<int> hydroNodeSet(hydroNodes.begin(), hydroNodes.end());

    if (type1IsNH && type2IsNH) {
        validH = false;
    } else {
        int ringNhNode = -1;
        int lactamNhNode = -1;
        int exoOxoNode = -1;
        auto isLactamOxoC = [&](int n) -> bool {
            if (!allowOxoLactam) return false;
            if (n == bhA || n == bhB || g.nodes[n].atomicNumber != 6 || g.nodes[n].totalH != 0) return false;
            int oxoNb = -1;
            for (size_t k = 0; k < g.nodes[n].neighbors.size(); ++k) {
                int nb = g.nodes[n].neighbors[k];
                if (allSystemNodes.count(nb)) continue;
                if (oxoNb == -1 && g.nodes[nb].atomicNumber == 8 && g.nodes[n].bondOrders[k] == 2 &&
                    g.nodes[nb].neighbors.size() == 1) {
                    oxoNb = nb;
                } else {
                    return false;
                }
            }
            return oxoNb != -1;
        };
        for (int n : allSystemNodes) {
            if (hydroNodeSet.count(n)) continue;
            int exoCount = 0;
            for (int nb : g.nodes[n].neighbors) {
                if (!allSystemNodes.count(nb)) ++exoCount;
            }
            if (n == bhA || n == bhB) {
                if (n == bhN) {
                    int nCharge = 0;
                    if (g.nodes[n].indigoIdx >= 0) {
                        int aH = indigoGetAtom(mol, g.nodes[n].indigoIdx);
                        if (aH >= 0) {
                            indigoGetCharge(aH, &nCharge);
                            indigoFree(aH);
                        }
                    }
                    if (nCharge != 0 || g.nodes[n].totalH != 0 || exoCount != 0) { validH = false; break; }
                } else {
                    if (g.nodes[n].atomicNumber != 6 || g.nodes[n].totalH != 0 || exoCount != 0) { validH = false; break; }
                }
            } else if (g.nodes[n].atomicNumber != 6) {
                bool ringIsNH = (type1IsNH && ring1Nodes.count(n)) || (type2IsNH && ring2Nodes.count(n));
                bool lactamPartnerN = !ringIsNH && allowOxoLactam && (
                    (ring1Nodes.count(n) && std::any_of(ring1Nodes.begin(), ring1Nodes.end(), [&](int rc) { return !hydroNodeSet.count(rc) && isLactamOxoC(rc); })) ||
                    (ring2Nodes.count(n) && std::any_of(ring2Nodes.begin(), ring2Nodes.end(), [&](int rc) { return !hydroNodeSet.count(rc) && isLactamOxoC(rc); }))
                );
                if (g.nodes[n].atomicNumber == 7 && (ringIsNH || lactamPartnerN) &&
                    ((g.nodes[n].totalH == 1 && exoCount == 0) || (g.nodes[n].totalH == 0 && exoCount == 1))) {
                    int nCharge = 0;
                    if (g.nodes[n].indigoIdx >= 0) {
                        int aH = indigoGetAtom(mol, g.nodes[n].indigoIdx);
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
                } else {
                    if (g.nodes[n].totalH > 0 || exoCount > 0) {
                        validH = false;
                        break;
                    }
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
                           ((type1IsNH && ring1Nodes.count(exoOxoNode)) ||
                            (type2IsNH && ring2Nodes.count(exoOxoNode)));
            int activeLactamN = -1;
            if (exoOxoNode != -1) {
                if (lactamNhNode != -1 &&
                    ((ring1Nodes.count(exoOxoNode) && ring1Nodes.count(lactamNhNode)) ||
                     (ring2Nodes.count(exoOxoNode) && ring2Nodes.count(lactamNhNode)))) {
                    activeLactamN = lactamNhNode;
                } else if (oxoInNH && ringNhNode != -1) {
                    activeLactamN = ringNhNode;
                }
                if (bhN == -1 && activeLactamN == -1 && !usedLactamPartner && lactamNhNode == -1) {
                    exoOxoNode = -1;
                }
            }
            if (exoOxoNode != -1) {
                if (bhN == -1 && activeLactamN == -1) {
                    validH = false;
                } else if (!type1IsNH && !type2IsNH && activeLactamN == -1) {
                    if (ringNhNode != -1 || lactamNhNode != -1 || (!hydroNodeSet.empty() && bhN == -1)) validH = false;
                    else {
                        nhNode = exoOxoNode;
                        needsIndH = true;
                    }
                } else {
                    if (activeLactamN == -1 || (oxoInNH && lactamNhNode != -1)) {
                        validH = false;
                    } else {
                        int lactamNExo = 0;
                        for (int nb : g.nodes[activeLactamN].neighbors) if (!allSystemNodes.count(nb)) ++lactamNExo;
                        if (g.nodes[activeLactamN].totalH == 1 && lactamNExo == 0) {
                            addedHNode = activeLactamN;
                        }
                        if (!oxoInNH && (type1IsNH || type2IsNH)) {
                            if (bhN != -1 && ringNhNode != -1) validH = false;
                            else {
                                nhNode = (ringNhNode != -1) ? ringNhNode : bhN;
                                if (nhNode == -1) validH = false;
                                needsIndH = (nhNode != -1 && nhNode != bhN);
                            }
                        } else {
                            nhNode = -1;
                            needsIndH = false;
                        }
                    }
                }
            } else {
                if (lactamNhNode != -1 || (bhN != -1 && ringNhNode != -1)) validH = false;
                if (validH) {
                    nhNode = (ringNhNode != -1) ? ringNhNode : ((type1IsNH || type2IsNH) ? bhN : -1);
                    if ((type1IsNH || type2IsNH) && nhNode == -1) validH = false;
                    if (!type1IsNH && !type2IsNH && nhNode != -1) validH = false;
                    if (type1IsNH && !ring1Nodes.count(nhNode)) validH = false;
                    if (type2IsNH && !ring2Nodes.count(nhNode)) validH = false;
                    if (bhN != -1 && !(type1IsNH || type2IsNH)) validH = false;
                    needsIndH = (type1IsNH || type2IsNH) && nhNode != -1 && nhNode != bhN;
                }
            }
        }
    }
    if (!validH) return out;

    auto getCandidates = [&](RingType t, const std::vector<int> &hNodes, int rSize, const std::vector<int> &rCycle) {
        std::vector<std::vector<int>> cands;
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
                int n1 = hNodes[0];
                int n2 = hNodes[1];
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
                int hNH = -1, hN = -1;
                if (g.nodes[hNodes[0]].totalH >= 1 || g.nodes[hNodes[0]].neighbors.size() == 3) {
                    hNH = hNodes[0];
                    hN = hNodes[1];
                } else {
                    hNH = hNodes[1];
                    hN = hNodes[0];
                }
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
                int hOS = -1, hN = -1;
                int z0 = g.nodes[hNodes[0]].atomicNumber;
                if (z0 == 8 || z0 == 16 || z0 == 34) {
                    hOS = hNodes[0];
                    hN = hNodes[1];
                } else {
                    hOS = hNodes[1];
                    hN = hNodes[0];
                }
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
        } else if (t == RingType::BENZENE) {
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
            using KeyT = std::pair<std::vector<int>, std::vector<int>>;
            KeyT bestKey;
            bool hasKey = false;
            for (int startIdx = 0; startIdx < rSize; ++startIdx) {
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
    };

    auto getFusionLocants = [&](RingType t, const std::vector<int> &hNodes, int rSize, const std::vector<int> &rCycle) -> std::pair<int, int> {
        std::vector<std::vector<int>> cands = getCandidates(t, hNodes, rSize, rCycle);
        std::pair<int, int> best = {999, 999};
        for (const auto &cand : cands) {
            int posA = -1, posB = -1;
            for (int i = 0; i < rSize; ++i) {
                if (cand[i] == bhA) posA = i;
                if (cand[i] == bhB) posB = i;
            }
            if (posA != -1 && posB != -1) {
                int locA = posA + 1;
                int locB = posB + 1;
                std::pair<int, int> pairVal = {std::min(locA, locB), std::max(locA, locB)};
                if (pairVal < best) best = pairVal;
            }
        }
        return best;
    };

    auto getRankHetero = [&](RingType t, const std::vector<int> &hNodes) {
        if (t == RingType::GENERAL_HETEROCYCLE) {
            int best = 99;
            for (int n : hNodes) {
                int z = g.nodes[n].atomicNumber;
                if (z == 7) return 1;
                if (z == 8) best = std::min(best, 2);
                else if (z == 16) best = std::min(best, 3);
                else if (z == 34) best = std::min(best, 4);
                else if (z == 52) best = std::min(best, 5);
                else if (z == 15) best = std::min(best, 6);
            }
            return best;
        }
        if (t == RingType::PYRIDINE || t == RingType::PYRIMIDINE ||
            t == RingType::PYRIDAZINE || t == RingType::PYRAZINE ||
            t == RingType::OXAZOLE || t == RingType::ISOXAZOLE ||
            t == RingType::THIAZOLE || t == RingType::ISOTHIAZOLE ||
            t == RingType::SELENAZOLE || t == RingType::ISOSELENAZOLE ||
            t == RingType::PYRROLE || t == RingType::IMIDAZOLE ||
            t == RingType::PYRAZOLE ||
            t == RingType::AZEPINE) return 1;
        if (t == RingType::FURAN || t == RingType::PYRAN || t == RingType::OXEPINE) return 2;
        if (t == RingType::THIOPHENE || t == RingType::THIOPYRAN || t == RingType::THIEPINE) return 3;
        if (t == RingType::SELENOPHENE || t == RingType::SELENEPINE) return 4;
        if (t == RingType::TELLUROPHENE || t == RingType::TELLUREPINE) return 5;
        if (t == RingType::PHOSPHININE) return 6;
        return 99;
    };

    auto getNumHetero = [](RingType t, const std::vector<int> &hNodes) {
        if (t == RingType::GENERAL_HETEROCYCLE) return static_cast<int>(hNodes.size());
        if (t == RingType::PYRIMIDINE || t == RingType::PYRIDAZINE ||
            t == RingType::PYRAZINE || t == RingType::OXAZOLE ||
            t == RingType::ISOXAZOLE || t == RingType::THIAZOLE ||
            t == RingType::ISOTHIAZOLE || t == RingType::SELENAZOLE ||
            t == RingType::ISOSELENAZOLE || t == RingType::IMIDAZOLE ||
            t == RingType::PYRAZOLE) return 2;
        return 1;
    };

    int rHetero1Rank = getRankHetero(type1, rHetero1);
    int rHetero2Rank = getRankHetero(type2, rHetero2);
    int size1 = static_cast<int>(ring1Nodes.size());
    int size2 = static_cast<int>(ring2Nodes.size());
    int nHet1 = getNumHetero(type1, rHetero1);
    int nHet2 = getNumHetero(type2, rHetero2);

    int baseChoice = 0;
    if (type1 == type2 && type1 != RingType::GENERAL_HETEROCYCLE) {
        baseChoice = 1;
    } else if (rHetero1Rank != rHetero2Rank) {
        baseChoice = (rHetero1Rank < rHetero2Rank) ? 1 : 2;
    } else if (size1 != size2) {
        baseChoice = (size1 > size2) ? 1 : 2;
    } else if (nHet1 != nHet2) {
        baseChoice = (nHet1 > nHet2) ? 1 : 2;
    } else {
        auto getVariety = [&](const std::vector<int> &hNodes) {
            std::set<int> elems;
            for (int n : hNodes) elems.insert(g.nodes[n].atomicNumber);
            return static_cast<int>(elems.size());
        };
        int variety1 = getVariety(rHetero1);
        int variety2 = getVariety(rHetero2);
        if (variety1 != variety2) {
            baseChoice = (variety1 > variety2) ? 1 : 2;
        } else {
            auto altRank = [](int z) {
                switch (z) {
                    case 9: return 1;
                    case 17: return 2;
                    case 35: return 3;
                    case 53: return 4;
                    case 8: return 5;
                    case 16: return 6;
                    case 34: return 7;
                    case 52: return 8;
                    case 7: return 9;
                    case 15: return 10;
                    default: return 99;
                }
            };
            auto getTopAltRank = [&](const std::vector<int> &hNodes) {
                int best = 99;
                for (int n : hNodes) best = std::min(best, altRank(g.nodes[n].atomicNumber));
                return best;
            };
            int alt1 = getTopAltRank(rHetero1);
            int alt2 = getTopAltRank(rHetero2);
            if (alt1 != alt2) {
                baseChoice = (alt1 < alt2) ? 1 : 2;
            } else {
                auto getOwnLocants = [&](RingType t, const std::vector<int> &hNodes, int rSize, const std::vector<int> &rCycle) -> std::vector<int> {
                    if (t == RingType::GENERAL_HETEROCYCLE) {
                        std::vector<std::vector<int>> cands = getCandidates(t, hNodes, rSize, rCycle);
                        std::vector<int> locs;
                        if (!cands.empty()) {
                            for (int i = 0; i < rSize; ++i) {
                                if (g.nodes[cands[0][i]].atomicNumber != 6) locs.push_back(i + 1);
                            }
                        }
                        return locs;
                    }
                    switch (t) {
                        case RingType::BENZENE:
                        case RingType::CYCLOPENTADIENE:
                        case RingType::CYCLOHEPTATRIENE:
                        case RingType::PYRIDINE:
                        case RingType::PYRAN:
                        case RingType::THIOPYRAN:
                        case RingType::PYRROLE:
                        case RingType::FURAN:
                        case RingType::THIOPHENE:
                        case RingType::SELENOPHENE:
                        case RingType::TELLUROPHENE:
                        case RingType::PHOSPHININE:
                        case RingType::AZEPINE:
                        case RingType::OXEPINE:
                        case RingType::THIEPINE:
                        case RingType::SELENEPINE:
                        case RingType::TELLUREPINE:
                            return {1};
                        case RingType::PYRIDAZINE:
                        case RingType::ISOXAZOLE:
                        case RingType::ISOTHIAZOLE:
                        case RingType::PYRAZOLE:
                        case RingType::ISOSELENAZOLE:
                            return {1, 2};
                        case RingType::PYRIMIDINE:
                        case RingType::OXAZOLE:
                        case RingType::THIAZOLE:
                        case RingType::IMIDAZOLE:
                        case RingType::SELENAZOLE:
                            return {1, 3};
                        case RingType::PYRAZINE:
                            return {1, 4};
                        default:
                            return {};
                    }
                };
                std::vector<int> ownLoc1 = getOwnLocants(type1, rHetero1, size1, cycle1);
                std::vector<int> ownLoc2 = getOwnLocants(type2, rHetero2, size2, cycle2);
                if (ownLoc1 != ownLoc2) {
                    baseChoice = (ownLoc1 < ownLoc2) ? 1 : 2;
                } else {
                    std::pair<int, int> fusionLoc1 = getFusionLocants(type1, rHetero1, size1, cycle1);
                    std::pair<int, int> fusionLoc2 = getFusionLocants(type2, rHetero2, size2, cycle2);
                    if (fusionLoc1 < fusionLoc2) baseChoice = 1;
                    else if (fusionLoc2 < fusionLoc1) baseChoice = 2;
                }
            }
        }
    }
    if (baseChoice == 0) return out;

    RingType baseType = (baseChoice == 1) ? type1 : type2;
    RingType attType  = (baseChoice == 1) ? type2 : type1;
    const QString &baseRoot = (baseChoice == 1) ? dummyRoot1 : dummyRoot2;
    const QString &attRoot  = (baseChoice == 1) ? dummyRoot2 : dummyRoot1;
    const std::vector<int> &baseCycle = (baseChoice == 1) ? cycle1 : cycle2;
    const std::vector<int> &attCycle  = (baseChoice == 1) ? cycle2 : cycle1;
    const std::vector<int> &baseHetero = (baseChoice == 1) ? rHetero1 : rHetero2;
    const std::vector<int> &attHetero  = (baseChoice == 1) ? rHetero2 : rHetero1;
    int baseSize = static_cast<int>(baseCycle.size());
    int attSize  = static_cast<int>(attCycle.size());

    std::vector<std::vector<int>> baseCands = getCandidates(baseType, baseHetero, baseSize, baseCycle);
    std::vector<std::vector<int>> attCands  = getCandidates(attType, attHetero, attSize, attCycle);
    if (baseCands.empty() || attCands.empty()) return out;

    struct BaseInfo {
        int letterIdx;
        int nodeStart;
        int nodeEnd;
    };
    std::vector<BaseInfo> validBaseInfos;
    int minLetterIdx = 999;

    for (const auto &bCand : baseCands) {
        int posA = -1, posB = -1;
        for (int i = 0; i < baseSize; ++i) {
            if (bCand[i] == bhA) posA = i;
            if (bCand[i] == bhB) posB = i;
        }
        if (posA != -1 && posB != -1) {
            int locA = posA + 1;
            int locB = posB + 1;
            int minL = std::min(locA, locB);
            int maxL = std::max(locA, locB);
            int letterIdx = -1;
            int nStart = -1, nEnd = -1;
            if (maxL == minL + 1) {
                letterIdx = minL - 1;
                nStart = (locA == minL) ? bhA : bhB;
                nEnd = (locA == minL) ? bhB : bhA;
            } else if (minL == 1 && maxL == baseSize) {
                letterIdx = baseSize - 1;
                nStart = (locA == baseSize) ? bhA : bhB;
                nEnd = (locA == 1) ? bhA : bhB;
            }
            if (letterIdx != -1) {
                if (letterIdx < minLetterIdx) {
                    minLetterIdx = letterIdx;
                    validBaseInfos.clear();
                    validBaseInfos.push_back({letterIdx, nStart, nEnd});
                } else if (letterIdx == minLetterIdx) {
                    validBaseInfos.push_back({letterIdx, nStart, nEnd});
                }
            }
        }
    }
    if (minLetterIdx >= 999 || validBaseInfos.empty()) return out;

    std::pair<int, int> bestAttPair = {999, 999};
    for (const auto &bInfo : validBaseInfos) {
        for (const auto &aCand : attCands) {
            int posStart = -1, posEnd = -1;
            for (int i = 0; i < attSize; ++i) {
                if (aCand[i] == bInfo.nodeStart) posStart = i;
                if (aCand[i] == bInfo.nodeEnd) posEnd = i;
            }
            if (posStart != -1 && posEnd != -1) {
                std::pair<int, int> pairVal = {posStart + 1, posEnd + 1};
                if (pairVal < bestAttPair) bestAttPair = pairVal;
            }
        }
    }
    if (bestAttPair.first >= 999) return out;

    QString effAttRoot = (attType == RingType::GENERAL_HETEROCYCLE)
        ? buildGeneralHeterocycleName(g, attCands[0], attSize)
        : attRoot;
    QString effBaseRoot = (baseType == RingType::GENERAL_HETEROCYCLE)
        ? buildGeneralHeterocycleName(g, baseCands[0], baseSize)
        : baseRoot;
    auto getFusionPrefix = [&](RingType t, const QString &root) -> QString {
        if (t == RingType::GENERAL_HETEROCYCLE) return toFusionPrefixBracketed(root);
        return getFusionPrefixShared(t);
    };
    auto getBaseName = [&](RingType t, const QString &root) -> QString {
        if (t == RingType::GENERAL_HETEROCYCLE) return root;
        return getBaseNameShared(t);
    };

    char baseLetterChar = 'a' + minLetterIdx;
    out.matched = true;
    out.bareBaseName = QString("%1[%2,%3-%4]%5")
        .arg(getFusionPrefix(attType, effAttRoot))
        .arg(bestAttPair.first)
        .arg(bestAttPair.second)
        .arg(baseLetterChar)
        .arg(getBaseName(baseType, effBaseRoot));
    out.ring1Nodes = std::move(ring1Nodes);
    out.ring2Nodes = std::move(ring2Nodes);
    out.bhA = bhA;
    out.bhB = bhB;
    out.nhNode = nhNode;
    out.needsIndicatedH = needsIndH;
    out.hydroNodes = std::move(hydroNodes);
    out.addedHNode = addedHNode;
    return out;
}

bool formatTwoRingHeteroBaseName(
    const TwoRingHeteroResult &t2,
    const std::map<int, QString> &periphMap,
    QString &outBaseName) {
    QString base = t2.bareBaseName;
    if (t2.needsIndicatedH) {
        auto itIh = periphMap.find(t2.nhNode);
        if (itIh == periphMap.end() || itIh->second.isEmpty() || !itIh->second.back().isDigit()) {
            return false;
        }
        base = itIh->second + "H-" + base;
    }
    if (!t2.hydroNodes.empty()) {
        std::vector<int> locs;
        for (int hn : t2.hydroNodes) {
            auto itH = periphMap.find(hn);
            if (itH == periphMap.end()) return false;
            bool ok = false;
            int v = itH->second.toInt(&ok);
            if (!ok) return false;
            locs.push_back(v);
        }
        std::sort(locs.begin(), locs.end());
        QStringList ls;
        for (int v : locs) ls.append(QString::number(v));
        QString hydroPfx = ls.join(",") + "-" + multiPrefix(static_cast<int>(locs.size())) + "hydro";
        base = t2.needsIndicatedH ? (hydroPfx + "-" + base) : (hydroPfx + base);
    }
    outBaseName = base;
    return true;
}

void computeStereoMapsForFused(
    int mol,
    const Graph &g,
    const std::map<int, int> &indigoToGraphIdx,
    const std::set<int> &ringUnionNodes,
    std::map<int, QChar> &outStereoByGraphId,
    std::map<std::pair<int, int>, QChar> &outBondStereo)
{
    if (mol < 0 || !iupacMolHasStereoOrCisTrans(mol)) return;
    for (const auto &kv : computeAtomCIP(mol)) {
        auto gIt = indigoToGraphIdx.find(kv.first);
        if (gIt != indigoToGraphIdx.end()) {
            outStereoByGraphId[gIt->second] = kv.second;
        }
    }
    std::map<int, int> dummyLocs;
    for (int n : ringUnionNodes) dummyLocs[n] = 1;
    iupacProcessDoubleBondStereo(mol, g, ringUnionNodes, dummyLocs, outStereoByGraphId, outBondStereo, false, ringUnionNodes);
}

std::vector<RingSystemNameResult> nameLinearChainFusion(
    const Graph &g,
    int mol,
    const std::map<int, int> &indigoToGraphIdx,
    int ringCount,
    int freeValenceAtom,
    const std::vector<std::set<int>> *ringSubsetOverride,
    const std::vector<std::pair<int, QString>> &extraSubstituents,
    const FusedParentContext *parentCtx,
    bool omitPrefixInBaseName,
    std::set<int> *outHandledStereo,
    std::set<std::pair<int, int>> *outHandledBonds) {

    // --- Phase 44 & 48: N-Heterocycle Fusion Chain Nomenclature (linear-chain branch) ---
    if (ringCount < 3) {
        return {RingSystemNameResult{false, "Linear chain: no match", "", {}}};
    }

    FusionGraphContext ctx(g, mol, ringSubsetOverride);
    const auto &sssrRings = ctx.sssrRings();
    bool allDisjoint = ctx.allDisjoint();

    if (!allDisjoint) {
        int N = sssrRings.size();
        std::vector<std::vector<int>> shared(N, std::vector<int>(N, 0));
        std::vector<std::vector<std::vector<int>>> sharedNodesPairs(N, std::vector<std::vector<int>>(N));
        for (int i = 0; i < N; ++i) {
            for (int j = i + 1; j < N; ++j) {
                for (int a : sssrRings[i]) {
                    if (sssrRings[j].count(a)) {
                        if (indigoToGraphIdx.count(a)) {
                            sharedNodesPairs[i][j].push_back(indigoToGraphIdx.at(a));
                            sharedNodesPairs[j][i].push_back(indigoToGraphIdx.at(a));
                        }
                    }
                }
                shared[i][j] = shared[j][i] = sharedNodesPairs[i][j].size();
            }
        }

        std::vector<int> degree(N, 0);
        bool validFusion = true;
        for (int i = 0; i < N; ++i) {
            for (int j = 0; j < N; ++j) {
                if (shared[i][j] == 2) degree[i]++;
                else if (shared[i][j] != 0) validFusion = false;
            }
        }

        int ends = 0, centers = 0;
        bool hasBranching = false;
        for (int i = 0; i < N; ++i) {
            if (degree[i] == 1) ends++;
            else if (degree[i] == 2) centers++;
            else if (degree[i] > 2) hasBranching = true;
        }

            if (validFusion && ends == 2 && centers == N - 2) {
                std::vector<std::set<int>> nodesN(N);
                for (int i = 0; i < N; ++i) {
                    for (int a : sssrRings[i]) if (indigoToGraphIdx.count(a)) nodesN[i].insert(indigoToGraphIdx.at(a));
                }

                std::vector<std::set<int>> allMoleculeRings;
                if (mol >= 0) {
                    int sIter = indigoIterateSSSR(mol);
                    if (sIter >= 0) {
                        int subMol = 0;
                        while ((subMol = indigoNext(sIter)) != 0) {
                            std::set<int> rNodes;
                            int aIter = indigoIterateAtoms(subMol);
                            if (aIter >= 0) {
                                int aHandle = 0;
                                while ((aHandle = indigoNext(aIter)) != 0) {
                                    int idx = indigoIndex(aHandle);
                                    if (indigoToGraphIdx.count(idx)) {
                                        rNodes.insert(indigoToGraphIdx.at(idx));
                                    }
                                    indigoFree(aHandle);
                                }
                                indigoFree(aIter);
                            }
                            allMoleculeRings.push_back(rNodes);
                            indigoFree(subMol);
                        }
                        indigoFree(sIter);
                    }
                }
                if (allMoleculeRings.empty()) {
                    allMoleculeRings = nodesN;
                }


                auto buildCycleN = [&](const std::set<int> &rNodes) -> std::vector<int> {
                    int rSize = static_cast<int>(rNodes.size());
                    std::vector<int> cycle;
                    int startNode = *rNodes.begin();
                    cycle.push_back(startNode);
                    int current = startNode;
                    int previous = -1;
                    for (int step = 1; step < rSize; ++step) {
                        int nextNode = -1;
                        for (int nei : g.nodes[current].neighbors) {
                            if (rNodes.count(nei) && nei != previous) {
                                if (step == rSize - 1) {
                                    bool connectedToStart = false;
                                    for (int startNei : g.nodes[nei].neighbors) {
                                        if (startNei == startNode) { connectedToStart = true; break; }
                                    }
                                    if (!connectedToStart) continue;
                                }
                                nextNode = nei;
                                break;
                            }
                        }
                        if (nextNode == -1) break;
                        previous = current;
                        current = nextNode;
                        cycle.push_back(current);
                    }
                    if (static_cast<int>(cycle.size()) != rSize) return {};
                    return cycle;
                };

                std::vector<std::vector<int>> cyclesN(N);
                std::vector<std::vector<int>> rHeteroN(N);
                std::vector<RingType> typesN(N);
                std::vector<bool> classOkN(N, false);
                bool allClassified = true;
                // Hydro-prefix fused-ring plan, Task 3: graph node indices that are
                // saturated relative to their ring's mancude ideal. Populated only in
                // the N==3 all-carbon-6-ring reclassification branch below (final
                // whole-branch review: an earlier version of this comment claimed this
                // ran "across every ring regardless of classification" -- not accurate;
                // it is scoped to that one branch).
                std::set<int> hydroPositionNodes;
                // Hydro-prefix fused-ring plan, Task 3 fix round 1 (re-review finding:
                // the I4 guard's enumerated RingType list missed GENERAL_HETEROCYCLE,
                // which classifyMonocyclicHeteroRing also returns for its own saturated
                // Hantzsch-Widman fallback branches, not just mancude ones -- a type
                // list can't distinguish the two uses of the same RingType value).
                // Tracks, per heteroatom ring, whether it has a genuinely saturated
                // position (both ring-internal bonds order 1) -- the real structural
                // signature of "this ring was classified via a saturated branch",
                // independent of which specific RingType it ended up as.
                std::vector<bool> heteroRingHasSaturatedAtom(N, false);
                // The single odd-length participant run's candidate atoms (at most
                // one such run exists across this plan's six supported shapes), to
                // be resolved into exactly one indicated-H node once periphMap is
                // available (lowest-locant candidate wins); the rest of the run
                // stays in hydroPositionNodes.
                std::vector<int> mancudeIndicatedHCandidates;

                for (int i = 0; i < N; ++i) {
                    cyclesN[i] = buildCycleN(nodesN[i]);
                    for (int n : nodesN[i]) if (g.nodes[n].atomicNumber != 6) rHeteroN[i].push_back(n);
                    if (cyclesN[i].size() == nodesN[i].size()) {
                        QString d1, d2;
                        // A ring's own saturation check must not be confused by a bond it
                        // shares with a fused neighbor (that bond's order reflects the
                        // NEIGHBOR's aromaticity, not this ring's) -- pass every bond this
                        // ring shares with another ring in the fused system so
                        // classifyMonocyclicHeteroRing can exclude it from allSingleInRing/
                        // heteroAromatic.
                        std::vector<std::pair<int,int>> ringIFusionBonds;
                        for (int j = 0; j < N; ++j) {
                            if (j != i && shared[i][j] == 2 && sharedNodesPairs[i][j].size() == 2) {
                                ringIFusionBonds.push_back({sharedNodesPairs[i][j][0], sharedNodesPairs[i][j][1]});
                            }
                        }

                        if (rHeteroN[i].empty() && (nodesN[i].size() == 6 || (N == 3 && nodesN[i].size() == 7)) && N >= 3) {
                            // Hydro-prefix fused-ring plan / P-25.3.3 orientation plan:
                            // N>=4 hydro-prefix/substituent support: Bugs A and B now fixed.
                            // Bug A (incomplete orientation candidate set) fixed by adding 180-degree
                            // rotation partners to each fusion bond's candidate rotation in
                            // FusedRingOrientation.cpp. Bug B (invalid start selection) fixed by
                            // restricting candidate starts to bridgehead-adjacent atoms in
                            // computePeripheralNumberingGeneral.
                            //
                            // Two REAL, independently-verified geometry bugs were found and
                            // FIXED (and stay fixed -- they benefit nameBranchingFusion's
                            // existing N>=4 use too, confirmed via live testing and a fresh
                            // independent review, both before AND after this latest
                            // revert): (1) walkPeripheryClockwise's ring-placement step
                            // picked each ring's reference atom pair by raw ATOM-INDEX
                            // sorting, unrelated to the real directed-cycle convention
                            // `FusedRingEdge::bondIndex`/`orientation.ringRotation` were
                            // computed under -- fixed via the new
                            // `FusedRingSystemInput::ringDirectedCycles` field (populated by
                            // `detectFusedRingDirections`, exposing the exact atom sequence
                            // `bondIndex` was derived from), eliminating the independent,
                            // buggy BFS-placement logic entirely. (2) A reflected orientation
                            // (`FusedRingOrientationResult::reflected`, newly exposed) had a
                            // wrong sign on its rotation formula AND didn't walk a ring's own
                            // atom cycle backward to match its reversed winding -- both
                            // confirmed wrong via independent numeric re-derivation by a
                            // fresh reviewer, both now fixed.
                            //
                            // Those two fixes were NOT, however, the whole root cause of
                            // N>=4's atom-order dependence -- a fresh review (after this
                            // attempt's own 10-SMILES-ordering spot check looked clean)
                            // stress-tested with 16 RDKit-randomized orderings per molecule
                            // across several shapes and found TWO FURTHER, deeper bugs which
                            // have NOW been fixed:
                            // (A) The candidate orientation set itself was incomplete.
                            //     `candidateRotations` (FusedRingOrientation.cpp, built from
                            //     `-edgeMidpointAngle(...)` per real fusion bond) generated
                            //     each bond's own alignment-to-+x rotation plus a Y-reflection,
                            //     but never that rotation's 180-degree (X-mirror) partner.
                            //     FIXED: now adds both rotation and rotation+PI for each bond.
                            //     For a linear chain, both terminal rings can now be "uppermost"
                            //     regardless of BFS root choice, eliminating atom-order dependence.
                            // (B) computePeripheralNumberingGeneral's own candidate-start
                            //     search (every non-fused atom of the uppermost ring, scored
                            //     by lowest heteroatom locant) was actively WRONG: a mid-run
                            //     (non-bridgehead-adjacent) start, including starting directly ON a
                            //     heteroatom, could and did WIN over the true bridgehead-adjacent
                            //     start specifically BECAUSE it scored a lower heteroatom locant.
                            //     FIXED: candidate starts now restricted to atoms that are both
                            //     non-fused AND preceded by a bridgehead in the perimeter cycle,
                            //     matching the P-25.3.3.1.1 rule's "most counterclockwise nonfused
                            //     atom adjacent to a bridgehead" requirement.
                            // 
                            // Both bugs (A) and (B) are now fixed, enabling N>=4 support.
                            // The shoelace-sign check in walkPeripheryClockwise was confirmed by
                            // a fresh reviewer to produce a COUNTERCLOCKWISE perimeter, but
                            // this is acceptable because both orientation reflections get
                            // scored as candidates and the correct one wins via locant scoring.
                            //
                            // Hydro-prefix fused-ring plan, Task 3: an all-carbon 6-ring has
                            // NO path through classifyMonocyclicHeteroRing at all (confirmed
                            // by direct investigation -- its saturated-ring branches are
                            // gated on ringHeteroNodes being non-empty; the all-carbon case
                            // is handled by a completely different function, the
                            // ring-as-substituent namer, never reached from here). Real IUPAC
                            // convention for a plain fused cyclohexane is not a separate
                            // "cyclohexano" fusion grammar -- it's named via the mancude
                            // (BENZENE) parent plus a hydro-prefix, so classify it as BENZENE
                            // for naming identity regardless of real saturation, reusing the
                            // existing, unmodified aromatic fusion machinery for parent name
                            // and fusion-letter assignment. Scoped to 6-membered rings only;
                            // 5/7-membered all-carbon rings are an explicit follow-on.
                            bool hasTripleInRing = false;
                            for (size_t bi = 0; bi < cyclesN[i].size(); ++bi) {
                                int a = cyclesN[i][bi];
                                int b2 = cyclesN[i][(bi + 1) % cyclesN[i].size()];
                                for (size_t ni = 0; ni < g.nodes[a].neighbors.size(); ++ni) {
                                    if (g.nodes[a].neighbors[ni] == b2 && g.nodes[a].bondOrders[ni] == 3) {
                                        hasTripleInRing = true;
                                    }
                                }
                            }
                            if (!hasTripleInRing) {
                                int rSzC = static_cast<int>(nodesN[i].size());
                                typesN[i] = (rSzC == 5) ? RingType::CYCLOPENTADIENE
                                          : ((rSzC == 7) ? RingType::CYCLOHEPTATRIENE : RingType::BENZENE);
                                classOkN[i] = true;

                                // Detect real saturation: for a mancude 6-ring, every atom
                                // should have exactly one ring-internal double (or aromatic,
                                // order 4) bond; a saturated position has BOTH its
                                // ring-internal bonds at order 1. NO fusion-bond carve-out here
                                // (unlike Task 1's allSingleInRing fix) -- a bridgehead atom
                                // whose fusion bond is order 4 (aromatic, shared with a mancude
                                // neighbor) is correctly NOT saturated: that order-4 bond itself
                                // disqualifies it. Confirmed against TACRINE: without this
                                // simplification, the bridgehead carbons were wrongly marked
                                // saturated, producing letter-suffixed (4a-style) hydro locants
                                // this mechanism can't cite -- real TACRINE saturation is only
                                // at the 4 plain-integer positions (1,2,3,4), never bridgeheads.
                                std::vector<int> ringSingleNodes;
                                for (size_t bi = 0; bi < cyclesN[i].size(); ++bi) {
                                    int node = cyclesN[i][bi];
                                    int prevNode = cyclesN[i][(bi - 1 + cyclesN[i].size()) % cyclesN[i].size()];
                                    int nextNode = cyclesN[i][(bi + 1) % cyclesN[i].size()];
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
                                if (rSzC == 6) {
                                    for (int hn : ringSingleNodes) hydroPositionNodes.insert(hn);
                                } else if (ringSingleNodes.size() % 2 == 0) {
                                    for (int hn : ringSingleNodes) hydroPositionNodes.insert(hn);
                                } else if (ringSingleNodes.size() == 3) {
                                    // Odd 5/7-ring with 1 indicated-H position + 2 adjacent dihydro carbons (e.g. 10,11-dihydro-5H-dibenzo[a,d][7]annulene)
                                    std::set<int> rSet(ringSingleNodes.begin(), ringSingleNodes.end());
                                    std::vector<int> adjPair;
                                    for (size_t si = 0; si < cyclesN[i].size(); ++si) {
                                        int u = cyclesN[i][si];
                                        int v = cyclesN[i][(si + 1) % cyclesN[i].size()];
                                        if (rSet.count(u) && rSet.count(v)) { adjPair = {u, v}; break; }
                                    }
                                    if (adjPair.size() == 2) {
                                        hydroPositionNodes.insert(adjPair[0]);
                                        hydroPositionNodes.insert(adjPair[1]);
                                    }
                                }
                            }
                        } else {
                            classOkN[i] = classifyMonocyclicHeteroRing(g, rHeteroN[i], static_cast<int>(nodesN[i].size()), cyclesN[i], typesN[i], d1, d2, true, ringIFusionBonds);
                            if (classOkN[i]) {
                                for (size_t bi = 0; bi < cyclesN[i].size(); ++bi) {
                                    int node = cyclesN[i][bi];
                                    // Fix round 2 -> fix round 3 (re-review): restrict this
                                    // check to CARBON ring atoms only. A mancude-but-not-
                                    // fully-aromatic ring (AZEPINE/OXEPINE/etc.) has real
                                    // alternating single/double ring bonds -- its O/S/NH
                                    // heteroatom always has two SINGLE ring bonds in that
                                    // legitimate pattern (the double bonds fall on carbon-
                                    // carbon positions), which the carbon-only all-carbon
                                    // version of this check never had to account for. Without
                                    // this restriction, a mancude oxepine/azepine ring was
                                    // wrongly flagged as "saturated" via its own heteroatom,
                                    // producing a false rejection for a perfectly valid mancude
                                    // molecule (re-review probes:
                                    // "C1CCc2cc3OC=CC=Cc3cc2C1" and
                                    // "C1CCc2cc3NC=CC=Cc3cc2C1", both wrongly rejected before
                                    // this fix). A genuine saturated position is always a ring
                                    // CARBON with both ring bonds single; checking only carbon
                                    // atoms still catches every real saturated-heteroring case
                                    // this guard exists for (PIPERIDINE, the 5 Hantzsch-Widman
                                    // shapes from fix round 2, etc.) since each has at least one
                                    // sp3 ring carbon.
                                    if (g.nodes[node].atomicNumber != 6) continue;
                                    int prevNode = cyclesN[i][(bi - 1 + cyclesN[i].size()) % cyclesN[i].size()];
                                    int nextNode = cyclesN[i][(bi + 1) % cyclesN[i].size()];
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
                                    if (bothSingle) { heteroRingHasSaturatedAtom[i] = true; break; }
                                }
                            }
                        }
                    }
                    if (!classOkN[i]) allClassified = false;
                }

                // Hydro-prefix fused-ring plan, Task 3 fix round 4 (re-re-review):
                // Handle cases where carbocycle saturation is absent (hydroPositionNodes
                // was empty), but a saturated heterocyclic ring is present (e.g., azepane).
                // Treatment of retained-name types differs by branch:
                // 1) hadCarbocycleHydroBeforeHetero == true (carbocycle side needed
                //    reclassification): all saturated heterocycles (including retained
                //    names like PIPERIDINE) are reclassified to mancude + hydro-prefix
                //    so the whole fused system shares a consistent mancude framework.
                // 2) hadCarbocycleHydroBeforeHetero == false (carbocycle side fully mancude):
                //    rings with retained names (e.g. PIPERIDINE) already have a working,
                //    correct naming path downstream (e.g. piperidino) and must be left alone;
                //    only GENERAL_HETEROCYCLE rings (lacking retained names) are reclassified.
                // In both branches, rings without heteroatoms (rHeteroN[i].empty()) are skipped
                // so indicated-H carbons in all-carbon rings (e.g., fluorene, cyclopenta, cyclohepta)
                // never wrongly trigger reclassification or rejection.
                bool isAngularBenzoIndoleSys = false;
                bool isBenzoGIndole = false;
                int abiEndP = -1, abiMidB = -1, abiEndB = -1;
                int abiBayP = -1, abiOuterP = -1, abiBayB = -1, abiOuterB = -1;
                if (N == 3 && ends == 2 && centers == 1) {
                    int midC = -1;
                    std::vector<int> endRs;
                    for (int ri = 0; ri < 3; ++ri) {
                        if (degree[ri] == 2) midC = ri;
                        else if (degree[ri] == 1) endRs.push_back(ri);
                    }
                    if (midC != -1 && typesN[midC] == RingType::BENZENE && endRs.size() == 2) {
                        int candP = -1, candB = -1;
                        if ((typesN[endRs[0]] == RingType::PYRROLE || typesN[endRs[0]] == RingType::PYRROLIDINE) &&
                            typesN[endRs[1]] == RingType::BENZENE) {
                            candP = endRs[0]; candB = endRs[1];
                        } else if ((typesN[endRs[1]] == RingType::PYRROLE || typesN[endRs[1]] == RingType::PYRROLIDINE) &&
                                   typesN[endRs[0]] == RingType::BENZENE) {
                            candP = endRs[1]; candB = endRs[0];
                        }
                        if (candP != -1 && shared[midC][candP] == 2 && shared[midC][candB] == 2 &&
                            rHeteroN[candP].size() == 1 && g.nodes[rHeteroN[candP][0]].atomicNumber == 7 &&
                            sharedNodesPairs[midC][candP].size() == 2 && sharedNodesPairs[midC][candB].size() == 2) {
                            int p0 = sharedNodesPairs[midC][candP][0], p1 = sharedNodesPairs[midC][candP][1];
                            int b0 = sharedNodesPairs[midC][candB][0], b1 = sharedNodesPairs[midC][candB][1];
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
                            if (bayP != -1 && !nodesN[candP].count(bayB) && !nodesN[candB].count(bayP)) {
                                int nNode = rHeteroN[candP][0];
                                bool nBay = areBonded(nNode, bayP);
                                bool nOuter = areBonded(nNode, outerP);
                                if (nBay != nOuter) {
                                    isAngularBenzoIndoleSys = true;
                                    isBenzoGIndole = nBay;
                                    abiEndP = candP; abiMidB = midC; abiEndB = candB;
                                    abiBayP = bayP; abiOuterP = outerP;
                                    abiBayB = bayB; abiOuterB = outerB;
                                }
                            }
                        }
                    }
                }
                bool hadCarbocycleHydroBeforeHetero = !hydroPositionNodes.empty();
                bool anyHeteroRingTrulySaturated = false;
                for (int i = 0; i < N; ++i) {
                    if (heteroRingHasSaturatedAtom[i] && !rHeteroN[i].empty()) {
                        anyHeteroRingTrulySaturated = true;
                        break;
                    }
                }
                if (hadCarbocycleHydroBeforeHetero || anyHeteroRingTrulySaturated) {
                    bool hasFusionHeteroatomSys = false;
                    std::set<int> bheadsSys;
                    std::set<int> allSysNodesReclass;
                    for (int ii = 0; ii < N; ++ii) {
                        allSysNodesReclass.insert(nodesN[ii].begin(), nodesN[ii].end());
                        for (int jj = ii + 1; jj < N; ++jj) {
                            if (shared[ii][jj] == 2) {
                                for (int bh : sharedNodesPairs[ii][jj]) {
                                    bheadsSys.insert(bh);
                                    if (g.nodes[bh].atomicNumber != 6) hasFusionHeteroatomSys = true;
                                }
                            }
                        }
                    }
                    auto isAromaticDibenzoCenter = [&](int idx) -> bool {
                        if (N != 3 || degree[idx] != 2) return false;
                        int aromBenzenePartners = 0;
                        for (int j = 0; j < N; ++j) {
                            if (j == idx || shared[idx][j] != 2) continue;
                            if (typesN[j] != RingType::BENZENE || cyclesN[j].empty()) return false;
                            bool allUnsaturatedEdges = true;
                            int cSz = static_cast<int>(cyclesN[j].size());
                            for (int bi = 0; bi < cSz; ++bi) {
                                int u = cyclesN[j][bi];
                                int v = cyclesN[j][(bi + 1) % cSz];
                                int order = -1;
                                for (size_t ni = 0; ni < g.nodes[u].neighbors.size(); ++ni) {
                                    if (g.nodes[u].neighbors[ni] == v) {
                                        order = g.nodes[u].bondOrders[ni];
                                        break;
                                    }
                                }
                                if (order != 4) {
                                    allUnsaturatedEdges = false;
                                    break;
                                }
                            }
                            if (!allUnsaturatedEdges) return false;
                            aromBenzenePartners++;
                        }
                        return aromBenzenePartners == 2;
                    };
                    std::vector<int> reclassifiedRings;
                    for (int i = 0; i < N; ++i) {
                        if (rHeteroN[i].empty()) continue;
                        bool aromDibenzoCenter = isAromaticDibenzoCenter(i);
                        bool hasPyrrolePartner = false;
                        bool hasPyrrolidinePartner = false;
                        for (int j = 0; j < N; ++j) {
                            if (j != i && shared[i][j] == 2) {
                                if (typesN[j] == RingType::PYRROLE) hasPyrrolePartner = true;
                                if (typesN[j] == RingType::PYRROLIDINE) hasPyrrolidinePartner = true;
                            }
                        }
                        bool reclassifyRetainedN = (N == 3) ? (
                            (typesN[i] == RingType::PYRROLIDINE && (hasFusionHeteroatomSys || hasPyrrolePartner || hasPyrrolidinePartner || isAngularBenzoIndoleSys)) ||
                            (typesN[i] == RingType::PIPERIDINE && (hasFusionHeteroatomSys || hasPyrrolePartner)) ||
                            (typesN[i] == RingType::PYRIMIDINE && hasFusionHeteroatomSys))
                            : (N >= 4 && typesN[i] == RingType::PYRROLIDINE && hasFusionHeteroatomSys);
                        if (!hadCarbocycleHydroBeforeHetero && typesN[i] != RingType::GENERAL_HETEROCYCLE && !aromDibenzoCenter && !reclassifyRetainedN) continue;
                        if (heteroRingHasSaturatedAtom[i]) {
                            int partner = -1, bh1 = -1, bh2 = -1;
                            std::set<int> allBhForRing;
                            for (int j = 0; j < N; ++j) {
                                if (j != i && shared[i][j] == 2 && sharedNodesPairs[i][j].size() == 2) {
                                    if (partner == -1) {
                                        partner = j;
                                        bh1 = sharedNodesPairs[i][j][0];
                                        bh2 = sharedNodesPairs[i][j][1];
                                    }
                                    allBhForRing.insert(sharedNodesPairs[i][j][0]);
                                    allBhForRing.insert(sharedNodesPairs[i][j][1]);
                                }
                            }
                            RingType mancudeType;
                            QString mancudeNameRoot;
                            bool reclassified = false;
                            if (partner != -1 &&
                                classifyMancudeFusionComponent(g, rHeteroN[i], static_cast<int>(nodesN[i].size()), cyclesN[i], mancudeType, mancudeNameRoot)) {
                                RingCHydrogenationCandidates hydroModel = (allBhForRing.size() > 2)
                                    ? computeRingCHydrogenationCandidatesMulti(g, cyclesN[i], allBhForRing)
                                    : computeRingCHydrogenationCandidates(g, cyclesN[i], bh1, bh2);
                                if (hydroModel.success && hydroModel.oddRuns.size() <= 1) {
                                    typesN[i] = mancudeType;
                                    for (int node : hydroModel.hydroNodes) hydroPositionNodes.insert(node);
                                    if (!hydroModel.oddRuns.empty()) {
                                        for (int node : hydroModel.oddRuns[0]) hydroPositionNodes.insert(node);
                                        mancudeIndicatedHCandidates.insert(mancudeIndicatedHCandidates.end(),
                                            hydroModel.indicatedHCandidates[0].begin(), hydroModel.indicatedHCandidates[0].end());
                                    }
                                    reclassified = true;
                                } else if (hydroModel.success && hydroModel.oddRuns.size() == 2 &&
                                           hydroModel.oddRuns[0].size() == 1 && hydroModel.oddRuns[1].size() == 1) {
                                    typesN[i] = mancudeType;
                                    for (int node : hydroModel.hydroNodes) hydroPositionNodes.insert(node);
                                    hydroPositionNodes.insert(hydroModel.oddRuns[0][0]);
                                    hydroPositionNodes.insert(hydroModel.oddRuns[1][0]);
                                    reclassified = true;
                                }
                            }
                            if (!reclassified) {
                                return {RingSystemNameResult{false, "Combining hydro-prefix carbocycle saturation with a saturated heterocyclic ring in the same fused system is not yet supported.", "", {}}};
                            }
                            reclassifiedRings.push_back(i);
                        }
                    }
                    // Include saturated sp3 bridgehead carbons of reclassified rings (e.g. C3a/C8a, C11b).
                    for (int rIdx : reclassifiedRings) {
                        for (int n : nodesN[rIdx]) {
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
                            if (allSingleInSys && !hasExoDbl) hydroPositionNodes.insert(n);
                        }
                    }
                    if (hydroPositionNodes.size() % 2 == 0) {
                        mancudeIndicatedHCandidates.clear();
                    } else if (mancudeIndicatedHCandidates.empty() && !reclassifiedRings.empty()) {
                        std::set<int> pAtomsReclass;
                        if (parentCtx) {
                            pAtomsReclass.insert(parentCtx->principalRingAtoms.begin(), parentCtx->principalRingAtoms.end());
                        }
                        for (int hn : hydroPositionNodes) {
                            if (!bheadsSys.count(hn) && pAtomsReclass.count(hn)) {
                                mancudeIndicatedHCandidates.push_back(hn);
                            }
                        }
                        if (mancudeIndicatedHCandidates.empty()) {
                            for (int hn : hydroPositionNodes) {
                                if (!bheadsSys.count(hn)) mancudeIndicatedHCandidates.push_back(hn);
                            }
                        }
                    }
                }

                // Cyclic thiophene sulfone/sulfoxide (e.g. dibenzothiophene 5,5-dioxide):
                // if classified as TETRAHYDROTHIOPHENE solely due to S=O bonds while every ring
                // carbon is sp2/aromatic, upgrade to THIOPHENE so fusion assembly stays mancude.
                for (int i = 0; i < N; ++i) {
                    if (typesN[i] != RingType::TETRAHYDROTHIOPHENE || rHeteroN[i].size() != 1) continue;
                    const int sNode = rHeteroN[i][0];
                    if (g.nodes[sNode].atomicNumber != 16) continue;
                    bool hasExoDblO = false;
                    for (size_t k = 0; k < g.nodes[sNode].neighbors.size(); ++k) {
                        int nei = g.nodes[sNode].neighbors[k];
                        if (!nodesN[i].count(nei) && g.nodes[sNode].bondOrders[k] == 2 &&
                            g.nodes[nei].atomicNumber == 8 && g.nodes[nei].neighbors.size() == 1) {
                            hasExoDblO = true;
                            break;
                        }
                    }
                    if (!hasExoDblO) continue;
                    bool allCarbonsUnsat = true;
                    for (int u : nodesN[i]) {
                        if (g.nodes[u].atomicNumber != 6) continue;
                        bool hasUnsatRingBond = false;
                        for (size_t k = 0; k < g.nodes[u].neighbors.size(); ++k) {
                            int v = g.nodes[u].neighbors[k];
                            if (nodesN[i].count(v) && (g.nodes[u].bondOrders[k] == 2 || g.nodes[u].bondOrders[k] == 4)) {
                                hasUnsatRingBond = true;
                                break;
                            }
                        }
                        if (!hasUnsatRingBond) { allCarbonsUnsat = false; break; }
                    }
                    if (allCarbonsUnsat) typesN[i] = RingType::THIOPHENE;
                }

                auto isAllowedType = [](RingType t) {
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
                };

                bool allAllowed = allClassified;
                for (int i = 0; i < N && allAllowed; ++i) {
                    if (!isAllowedType(typesN[i])) allAllowed = false;
                    // I5 fix: a GENERAL_HETEROCYCLE 6-ring with a sole O/S/Se/Te/Bi
                    // heteroatom has no real Hantzsch-Widman name (P-22.2.2.1.1 --
                    // the mandatory retained name "pyran" etc applies instead).
                    else if (typesN[i] == RingType::GENERAL_HETEROCYCLE &&
                             isOxineAzineExcluded(g, rHeteroN[i], static_cast<int>(nodesN[i].size()))) {
                        allAllowed = false;
                    }
                }

                if (allAllowed) {
                    auto getCandidates = [&](RingType t, const std::vector<int> &hNodes, int rSize, const std::vector<int> &rCycle,
                                           const std::map<int, QString> &periphMap, const auto &locantLess, int totalRings, bool periphMapValid) {
                        std::vector<std::vector<int>> cands;
                        if (t == RingType::BENZENE || t == RingType::CYCLOPENTADIENE || t == RingType::CYCLOHEPTATRIENE) {
                            // Benzene has no heteroatoms.
                            if (hNodes.empty()) {
                                // For N>=4 with periphMap available, local numbering is INDUCED
                                // by the whole-system peripheral numbering (FR-5.3) -- never
                                // anchored on an atom-order-dependent graph index. This ring's
                                // own atoms sorted by their already-computed peripheral rank is
                                // the one canonical candidate; genuine tied-orientation symmetry
                                // (if any) is handled upstream by computePeripheralNumberingGeneral
                                // retaining every tied orientation, not by rotation search here.
                                if (totalRings >= 4 && periphMapValid) {
                                    std::vector<std::pair<int, QString>> ringAtomsWithLocants;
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
                                            [&](const auto &a, const auto &b) { return locantLess(a.second, b.second); });
                                        std::vector<int> sortedCycle;
                                        for (const auto &p : ringAtomsWithLocants) sortedCycle.push_back(p.first);
                                        cands.push_back(sortedCycle);
                                    }
                                }
                                if (cands.empty()) {
                                    // Fallback for N<4, or if periphMap computation failed. No
                                    // heteroatom anchors this ring's own numbering start, so
                                    // every rotation x both windings is a legitimate candidate --
                                    // the downstream NameScore comparator (FR-4.5 lowest-locants
                                    // tie-break) picks the canonical one from whatever candidate
                                    // set it's given. Previously this only tried fwd/bwd anchored
                                    // at rCycle[0] -- an atom-order-dependent position, since
                                    // rCycle's own starting atom comes from ring detection over
                                    // the input atom order -- so the winding/start choice drifted
                                    // with input atom order instead of being canonicalized. Same
                                    // "incomplete candidate set" bug class already fixed for
                                    // whole-system N>=4 orientation (see the walkPeripheryClockwise
                                    // candidate-rotation fix above); this is the analogous fix for
                                    // a single plain (no-heteroatom) ring's own local numbering.
                                    for (int start = 0; start < rSize; ++start) {
                                        std::vector<int> fwd(rSize), bwd(rSize);
                                        for (int i = 0; i < rSize; ++i) { fwd[i] = rCycle[(start + i) % rSize]; bwd[i] = rCycle[(start - i + rSize) % rSize]; }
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
                                int hNode = hNodes[0];
                                int hIdx = -1;
                                for (int i = 0; i < rSize; ++i) if (rCycle[i] == hNode) { hIdx = i; break; }
                                if (hIdx != -1) {
                                    std::vector<int> fwd(rSize), bwd(rSize);
                                    for (int i = 0; i < rSize; ++i) { fwd[i] = rCycle[(hIdx + i) % rSize]; bwd[i] = rCycle[(hIdx - i + rSize) % rSize]; }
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
                                int hNH = -1, hN = -1;
                                if (g.nodes[hNodes[0]].totalH >= 1 || g.nodes[hNodes[0]].neighbors.size() == 3) { hNH = hNodes[0]; hN = hNodes[1]; }
                                else { hNH = hNodes[1]; hN = hNodes[0]; }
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
                                int hOS = -1, hN = -1;
                                int z0 = g.nodes[hNodes[0]].atomicNumber;
                                if (z0 == 8 || z0 == 16 || z0 == 34) { hOS = hNodes[0]; hN = hNodes[1]; }
                                else { hOS = hNodes[1]; hN = hNodes[0]; }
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
                            // P-22.2.2.1.3: locant 1 goes to a most-senior-element
                            // heteroatom (candidates seeded below only from those
                            // positions); if there's still a choice, the real rule
                            // is "lowest locants to heteroatoms as a set" -- this
                            // ring's OWN citation name (e.g. "1,2,4-triazolo") must
                            // use its own canonical numbering, fixed independent of
                            // whatever rotation would be most convenient for this
                            // molecule's overall fusion-locant/letter assignment
                            // (real fusion names always cite a heterocycle's fixed
                            // internal locants, e.g. "[1,2,4]triazolo", regardless
                            // of fusion orientation). So: generate every senior-
                            // seeded rotation as before, then keep only the one(s)
                            // achieving the lexicographically lowest heteroatom-
                            // locant SET -- not every senior-seeded rotation, which
                            // would let the outer multi-ring search pick whichever
                            // rotation is most convenient for fusion letters instead
                            // of this ring's own correct numbering.
                            int minRank = 99;
                            for (int nodeIdx : hNodes) {
                                int r2 = hwSeniorityRank(g.nodes[nodeIdx].atomicNumber);
                                if (r2 < minRank) minRank = r2;
                            }
                            std::vector<std::vector<int>> seededCands;
                            for (int st2 = 0; st2 < rSize; ++st2) {
                                int zz = g.nodes[rCycle[st2]].atomicNumber;
                                if (hwSeniorityRank(zz) == minRank) {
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
                    };

                    auto getRankHetero = [](RingType t) {
                        // BENZENE has no heteroatom, so per Blue Book P-25.3.2.4 (a) it must rank
                        // below every heteroatom-bearing type (e.g. "pyridine is senior to azulene").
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
                        switch (z) { case 9: return 1; case 17: return 2; case 35: return 3; case 53: return 4; case 8: return 5; case 16: return 6; case 34: return 7; case 52: return 8; case 7: return 9; case 15: return 10; default: return 99; }
                    };
                    auto getTopAltRank = [&](const std::vector<int> &hNodes) {
                        int best = 99;
                        for (int n : hNodes) best = std::min(best, altRank(g.nodes[n].atomicNumber));
                        return best;
                    };
                    auto getOwnLocants = [](RingType t) -> std::vector<int> {
                        switch (t) {
                            case RingType::BENZENE: case RingType::CYCLOPENTADIENE: case RingType::CYCLOHEPTATRIENE: case RingType::PYRIDINE: case RingType::PYRROLE: case RingType::FURAN: case RingType::THIOPHENE: case RingType::SELENOPHENE: case RingType::TELLUROPHENE: case RingType::PHOSPHININE: case RingType::AZEPINE: case RingType::OXEPINE: case RingType::THIEPINE: case RingType::SELENEPINE: case RingType::TELLUREPINE: case RingType::PYRAN: case RingType::THIOPYRAN: return {1};
                            case RingType::PYRIDAZINE: case RingType::ISOXAZOLE: case RingType::ISOTHIAZOLE: case RingType::PYRAZOLE: case RingType::ISOSELENAZOLE: return {1, 2};
                            case RingType::PYRIMIDINE: case RingType::OXAZOLE: case RingType::THIAZOLE: case RingType::IMIDAZOLE: case RingType::SELENAZOLE: return {1, 3};
                            case RingType::PYRAZINE: return {1, 4};
                            default: return {};
                        }
                    };

                    // GENERAL_HETEROCYCLE has no single fixed seniority bucket --
                    // its real heteroatom composition varies per instance, unlike
                    // every other RingType here. Derive its rank from its own
                    // most-senior heteroatom (same N > O > S > Se > Te > P order
                    // getRankHetero already encodes for the named types) and its
                    // own real heteroatom count, rather than a fixed per-type value.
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
                        if (t != RingType::GENERAL_HETEROCYCLE) return getNumHetero(t);
                        return static_cast<int>(hNodes.size());
                    };
                    // Same reasoning as getRankHeteroDyn/getNumHeteroDyn: getOwnLocants
                    // only takes a RingType, with no fixed citation-locant pattern
                    // possible for a composition that varies per instance. Compute the
                    // ring's own canonical (lexicographically lowest) heteroatom-locant
                    // set directly -- the same notion getCandidates' own GENERAL_HETEROCYCLE
                    // branch now filters its candidates down to, re-derived here from
                    // rHeteroN[idx]/cyclesN[idx] since this tie-break only has the ring
                    // index, not a candidate ordering, to work from.
                    // Memoized per ring index: I2's fix (below) made this get called
                    // unconditionally whenever two GENERAL_HETEROCYCLE rings are compared
                    // (previously short-circuited away entirely for same-type pairs), and
                    // compareRingSeniority is invoked repeatedly across this mechanism's
                    // own combinatorial candidate search -- without caching, the same
                    // ring's O(ringSize^2) rotation search was being recomputed from
                    // scratch on every comparison, causing a real, measured ~5x wall-clock
                    // slowdown on a 5-ring real-drug molecule (NILOTINIB) during FDA-sweep
                    // verification. Caching by ring index (not by molecule or call site)
                    // is safe: the result depends only on that ring's own fixed cycle/
                    // heteroatom data, never on which other ring it's being compared against.
                    std::vector<std::vector<int>> ownLocantsCacheDyn(N);
                    std::vector<bool> ownLocantsCachedDyn(N, false);
                    auto getOwnLocantsDyn = [&](RingType t, int idx) -> std::vector<int> {
                        if (t != RingType::GENERAL_HETEROCYCLE) return getOwnLocants(t);
                        if (ownLocantsCachedDyn[idx]) return ownLocantsCacheDyn[idx];
                        const std::vector<int> &cyc = cyclesN[idx];
                        const std::vector<int> &hNodes = rHeteroN[idx];
                        int rSize = static_cast<int>(cyc.size());
                        int minRank = 99;
                        for (int n : hNodes) {
                            int r2 = hwSeniorityRank(g.nodes[n].atomicNumber);
                            if (r2 < minRank) minRank = r2;
                        }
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

                    auto compareRingSeniority = [&](int idx1, int idx2) -> int {
                        RingType t1 = typesN[idx1], t2 = typesN[idx2];
                        if (t1 != t2 || t1 == RingType::GENERAL_HETEROCYCLE) {
                            int r1 = getRankHeteroDyn(t1, rHeteroN[idx1]), r2 = getRankHeteroDyn(t2, rHeteroN[idx2]);
                            if (r1 != r2) return (r1 < r2) ? -1 : 1;
                            int size1 = static_cast<int>(nodesN[idx1].size()), size2 = static_cast<int>(nodesN[idx2].size());
                            if (size1 != size2) return (size1 > size2) ? -1 : 1;
                            int nHet1 = getNumHeteroDyn(t1, rHeteroN[idx1]), nHet2 = getNumHeteroDyn(t2, rHeteroN[idx2]);
                            if (nHet1 != nHet2) return (nHet1 > nHet2) ? -1 : 1;
                            int v1 = getVariety(rHeteroN[idx1]), v2 = getVariety(rHeteroN[idx2]);
                            if (v1 != v2) return (v1 > v2) ? -1 : 1;
                            int alt1 = getTopAltRank(rHeteroN[idx1]), alt2 = getTopAltRank(rHeteroN[idx2]);
                            if (alt1 != alt2) return (alt1 < alt2) ? -1 : 1;
                            std::vector<int> own1 = getOwnLocantsDyn(t1, idx1), own2 = getOwnLocantsDyn(t2, idx2);
                            if (own1 != own2) return (own1 < own2) ? -1 : 1;
                        }
                        return 0;
                    };

                    auto getTopo = [&](int root) {
                        std::vector<int> depths(N, -1);
                        std::vector<int> q;
                        q.push_back(root);
                        depths[root] = 0;
                        int head = 0;
                        int maxD = 0;
                        std::vector<int> counts(N + 1, 0);
                        while (head < (int)q.size()) {
                            int u = q[head++];
                            for (int v = 0; v < N; ++v) {
                                if (shared[u][v] == 2 && depths[v] == -1) {
                                    depths[v] = depths[u] + 1;
                                    maxD = std::max(maxD, depths[v]);
                                    counts[depths[v]]++;
                                    q.push_back(v);
                                }
                            }
                        }
                        return std::make_pair(maxD, counts);
                    };

                    std::vector<std::pair<int, std::vector<int>>> allTopos(N);
                    std::vector<int> candidateRoots;
                    for (int i = 0; i < N; ++i) {
                        allTopos[i] = getTopo(i);
                        candidateRoots.push_back(i);
                    }

                    std::vector<int> bestRoots;
                    for (int root : candidateRoots) {
                        if (bestRoots.empty()) {
                            bestRoots.push_back(root);
                        } else {
                            int senCmp = compareRingSeniority(root, bestRoots[0]);
                            if (senCmp < 0) { // root is better in seniority
                                bestRoots.clear();
                                bestRoots.push_back(root);
                            } else if (senCmp == 0) { // tied in seniority, compare topology
                                const auto& topoR = allTopos[root];
                                const auto& topoB = allTopos[bestRoots[0]];
                                if (topoR.first < topoB.first) {
                                    bestRoots.clear();
                                    bestRoots.push_back(root);
                                } else if (topoR.first == topoB.first) {
                                    bool better = false;
                                    bool worse = false;
                                    for (size_t d = 1; d < topoR.second.size(); ++d) {
                                        if (topoR.second[d] > topoB.second[d]) { better = true; break; }
                                        if (topoR.second[d] < topoB.second[d]) { worse = true; break; }
                                    }
                                    if (better) {
                                        bestRoots.clear();
                                        bestRoots.push_back(root);
                                    } else if (!worse) {
                                        bestRoots.push_back(root);
                                    }
                                }
                            }
                        }
                    }

                    // Locant comparator for peripheral numbering labels: "3" < "3a" < "3b" < "4".
                    auto locantLess = [](const QString &a, const QString &b) {
                        int numA = 0, numB = 0;
                        int i = 0, j = 0;
                        while (i < a.size() && a[i].isDigit()) { numA = numA * 10 + a[i].digitValue(); i++; }
                        while (j < b.size() && b[j].isDigit()) { numB = numB * 10 + b[j].digitValue(); j++; }
                        if (numA != numB) return numA < numB;
                        return a.mid(i) < b.mid(j);
                    };

                    // Pre-compute substituent info and periphMap for N>=4 BEFORE building
                    // allCands, so getCandidates' no-heteroatom branch can induce each ring's
                    // local numbering from the whole-system peripheral numbering instead of
                    // generating atom-order-dependent rotation candidates.
                    std::set<int> allSystemNodesUnion;
                    for (const auto &ringNodes : nodesN) {
                        allSystemNodesUnion.insert(ringNodes.begin(), ringNodes.end());
                    }
                    // Wave 3 Part 2: ring atoms bearing the principal characteristic
                    // group suffix, per-flagged by the caller's FusedParentContext.
                    std::set<int> principalRingAtomsSet;
                    if (parentCtx) {
                        principalRingAtomsSet.insert(parentCtx->principalRingAtoms.begin(),
                                                      parentCtx->principalRingAtoms.end());
                    }
                    std::vector<std::pair<int, QString>> collectedSubstituents;
                    bool hasUnsupportedSubstituentPre = false;
                    std::map<int, QChar> fusedStereoPre;
                    std::map<std::pair<int, int>, QChar> fusedBondStereoPre;
                    std::set<int> fusedHandledStereoPre;
                    std::set<std::pair<int, int>> fusedHandledBondsPre;
                    computeStereoMapsForFused(mol, g, indigoToGraphIdx, allSystemNodesUnion, fusedStereoPre, fusedBondStereoPre);
                    std::set<int> scannedNodesPre;
                    for (int i = 0; i < N; ++i) {
                        for (int node : nodesN[i]) {
                            // A bridgehead atom belongs to more than one ring's nodesN[i] set;
                            // scan its exocyclic neighbors only once (confirmed real double-
                            // citation otherwise -- a single substituent on a bridgehead was
                            // being collected once per ring it's shared between).
                            if (!scannedNodesPre.insert(node).second) continue;
                            const GraphNode &n = g.nodes[node];
                            for (size_t j = 0; j < n.neighbors.size(); ++j) {
                                int nei = n.neighbors[j];
                                if (!allSystemNodesUnion.count(nei) && g.nodes[nei].atomicNumber != 1) {
                                    if (node == freeValenceAtom) continue;
                                    if (parentCtx && parentCtx->handledExocyclicNeighbors.count(nei)) continue;
                                    if (N >= 2) {
                                        QString subName = iupacNameFusedRingSubstituent(g, node, nei, allSystemNodesUnion, allMoleculeRings, mol,
                                                                                   (parentCtx != nullptr || freeValenceAtom != -1),
                                                                                   fusedStereoPre, &fusedHandledStereoPre,
                                                                                   fusedBondStereoPre, &fusedHandledBondsPre);
                                        if (subName.isEmpty()) {
                                            hasUnsupportedSubstituentPre = true;
                                        } else {
                                            collectedSubstituents.push_back({node, subName});
                                        }
                                    } else {
                                        hasUnsupportedSubstituentPre = true;
                                    }
                                }
                            }
                        }
                    }
                    std::set<int> substituentBearingNodes;
                    for (const auto &sub : collectedSubstituents) {
                        substituentBearingNodes.insert(sub.first);
                    }
                    auto buildFusedSystemInput = [&]() -> std::pair<bool, FusedRingSystemInput> {
                        FusedRingSystemInput input;
                        input.ringSizes.resize(N);
                        input.ringDirectedCycles.resize(N);
                        for (int i = 0; i < N; ++i) {
                            input.ringSizes[i] = static_cast<int>(nodesN[i].size());
                        }
                        input.ringAtoms = nodesN;

                        auto buildGraphRingCycle = [&](const std::set<int> &rNodes, int u, int v) {
                            std::vector<int> cyc;
                            cyc.push_back(u);
                            cyc.push_back(v);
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

                        std::vector<std::vector<int>> rAdj(N);
                        for (int i = 0; i < N; ++i) {
                            for (int j = i + 1; j < N; ++j) {
                                if (shared[i][j] == 2 && sharedNodesPairs[i][j].size() == 2) {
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
                            std::vector<QItem> bfsQ = {{rootR, sharedNodesPairs[rootR][firstNei][0], sharedNodesPairs[rootR][firstNei][1]}};
                            for (size_t qi = 0; qi < bfsQ.size(); ++qi) {
                                QItem cur = bfsQ[qi];
                                std::vector<int> cyc = buildGraphRingCycle(nodesN[cur.r], cur.u, cur.v);
                                if (cyc.size() != nodesN[cur.r].size()) { treeOk = false; break; }
                                input.ringDirectedCycles[cur.r] = cyc;
                                for (int nextR : rAdj[cur.r]) {
                                    if (visR[nextR]) continue;
                                    visR[nextR] = true;
                                    int bhA = sharedNodesPairs[cur.r][nextR][0];
                                    int bhB = sharedNodesPairs[cur.r][nextR][1];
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
                    };
                    std::map<int, QString> periphMapN4Precomp;
                    bool periphMapN4PrecompValid = false;
                    std::vector<std::map<int, QString>> tiedPeriphMaps;
                    if (N >= 4 && !hasUnsupportedSubstituentPre) {
                        bool hasFusionHeteroN4 = false;
                        for (int ii = 0; ii < N && !hasFusionHeteroN4; ++ii) {
                            for (int jj = ii + 1; jj < N; ++jj) {
                                if (shared[ii][jj] == 2) {
                                    for (int bh : sharedNodesPairs[ii][jj]) {
                                        if (g.nodes[bh].atomicNumber != 6) { hasFusionHeteroN4 = true; break; }
                                    }
                                }
                            }
                        }
                        auto built = buildFusedSystemInput();
                        if (built.first) {
                            periphMapN4Precomp = computePeripheralNumberingGeneral(g, built.second, substituentBearingNodes, hydroPositionNodes, &tiedPeriphMaps, hasFusionHeteroN4, principalRingAtomsSet);
                        }
                        if (!periphMapN4Precomp.empty()) {
                            periphMapN4PrecompValid = true;
                        }
                        if (tiedPeriphMaps.empty() && periphMapN4PrecompValid) {
                            // Defensive fallback: bestIt is always itself one of
                            // scoredCandidates, so tiedMapsOut should never come
                            // back empty when periphMapN4PrecompValid is true --
                            // but don't silently lose the single-candidate case.
                            tiedPeriphMaps.push_back(periphMapN4Precomp);
                        }
                    }

                    std::vector<std::vector<std::vector<int>>> allCands(N);
                    bool hasValidCands = true;
                    for (int i = 0; i < N; ++i) {
                        allCands[i] = getCandidates(typesN[i], rHeteroN[i], static_cast<int>(nodesN[i].size()), cyclesN[i], periphMapN4Precomp, locantLess, N, periphMapN4PrecompValid);
                        if (allCands[i].empty()) hasValidCands = false;
                    }

                    if (hasValidCands) {
                        // Use the pre-computed substituent scan from above (N>=4) or re-scan now
                        // (N<4, where it wasn't needed for periphMap hoisting).
                        bool hasUnsupportedSubstituent = hasUnsupportedSubstituentPre;
                        if (N < 4) {
                            std::set<int> allSystemNodesUnion2;
                            for (const auto &ringNodes : nodesN) {
                                allSystemNodesUnion2.insert(ringNodes.begin(), ringNodes.end());
                            }
                            collectedSubstituents.clear();
                            hasUnsupportedSubstituent = false;
                            std::map<int, QChar> fusedStereo2;
                            std::map<std::pair<int, int>, QChar> fusedBondStereo2;
                            std::set<int> fusedHandledStereo2;
                            std::set<std::pair<int, int>> fusedHandledBonds2;
                            computeStereoMapsForFused(mol, g, indigoToGraphIdx, allSystemNodesUnion2, fusedStereo2, fusedBondStereo2);
                            std::set<int> scannedNodes2;
                            for (int i = 0; i < N; ++i) {
                                for (int node : nodesN[i]) {
                                    // See scannedNodesPre above: a bridgehead atom must only be
                                    // scanned once, not once per ring it's shared between.
                                    if (!scannedNodes2.insert(node).second) continue;
                                    const GraphNode &n = g.nodes[node];
                                    for (size_t j = 0; j < n.neighbors.size(); ++j) {
                                        int nei = n.neighbors[j];
                                        if (!allSystemNodesUnion2.count(nei) && g.nodes[nei].atomicNumber != 1) {
                                            if (node == freeValenceAtom) continue;
                                            if (parentCtx && parentCtx->handledExocyclicNeighbors.count(nei)) continue;
                                            if (N >= 2) {
                                                QString subName = iupacNameFusedRingSubstituent(g, node, nei, allSystemNodesUnion2, allMoleculeRings, mol,
                                                                                           (parentCtx != nullptr || freeValenceAtom != -1),
                                                                                           fusedStereo2, &fusedHandledStereo2,
                                                                                           fusedBondStereo2, &fusedHandledBonds2);
                                                if (subName.isEmpty()) {
                                                    hasUnsupportedSubstituent = true;
                                                } else {
                                                    collectedSubstituents.push_back({node, subName});
                                                }
                                            } else {
                                                return {RingSystemNameResult{false, "Substituents on fused ring systems named via this mechanism are not yet supported.", "", {}}};
                                            }
                                        }
                                    }
                                }
                            }
                            if (!hasUnsupportedSubstituent) {
                                fusedHandledStereoPre.insert(fusedHandledStereo2.begin(), fusedHandledStereo2.end());
                                fusedHandledBondsPre.insert(fusedHandledBonds2.begin(), fusedHandledBonds2.end());
                            }
                        }
                        if (hasUnsupportedSubstituent) {
                            return {RingSystemNameResult{false, "Substituents on fused ring systems named via this mechanism are not yet supported.", "", {}}};
                        }

                        // Part A.6: Exclude acridine and carbazole (Blue Book mandatory retained names)
                        // Check for 3-ring linear chain with both ends BENZENE and center PYRIDINE (acridine) or PYRROLE (carbazole)
                        // Hydro-prefix fused-ring plan, Task 3: skip this shortcut when any ring
                        // was reclassified to BENZENE from real saturation (hydroPositionNodes
                        // non-empty) -- acridine/carbazole are the FULLY mancude retained names,
                        // not valid for a partially saturated ring system like TACRINE's core.
                        if (N == 3 && ends == 2 && centers == 1 && hydroPositionNodes.empty() &&
                            (freeValenceAtom != -1 || (collectedSubstituents.empty() && extraSubstituents.empty() && principalRingAtomsSet.empty()))) {
                            // Find which indices are ends (degree 1) and which is center (degree 2)
                            int centerIdx = -1;
                            std::vector<int> endIndices;
                            for (int i = 0; i < N; ++i) {
                                if (degree[i] == 2) {
                                    centerIdx = i;
                                } else if (degree[i] == 1) {
                                    endIndices.push_back(i);
                                }
                            }
                            if (centerIdx != -1 && endIndices.size() == 2) {
                                int end1 = endIndices[0];
                                int end2 = endIndices[1];
                                if (typesN[end1] == RingType::BENZENE && typesN[end2] == RingType::BENZENE) {
                                    if (typesN[centerIdx] == RingType::PYRIDINE) {
                                        bool isLinearAcridine = true;
                                        const auto &cCyc = cyclesN[centerIdx];
                                        int cSz = static_cast<int>(cCyc.size());
                                        for (int ci = 0; ci < cSz; ++ci) {
                                            int u = cCyc[ci], v = cCyc[(ci + 1) % cSz];
                                            if ((nodesN[end1].count(u) && nodesN[end2].count(v)) ||
                                                (nodesN[end2].count(u) && nodesN[end1].count(v))) {
                                                isLinearAcridine = false;
                                                break;
                                            }
                                        }
                                        if (isLinearAcridine) {
                                            if (freeValenceAtom != -1) {
                                                // ACRIDINE substituent - mandatory retained name; route to RetainedRingMatcher.
                                                return {RingSystemNameResult{false, "", "", {}}};
                                            }
                                            if (collectedSubstituents.empty() && extraSubstituents.empty() && principalRingAtomsSet.empty()) {
                                                // ACRIDINE - mandatory retained name (PIN)
                                                return {RingSystemNameResult{true, "", "acridine", {}}};
                                            }
                                        }
                                    } else if (typesN[centerIdx] == RingType::PYRROLE) {
                                        // CARBAZOLE - mandatory retained name; route to RetainedRingMatcher.
                                        return {RingSystemNameResult{false, "", "", {}}};
                                    }
                                }
                            }
                        }

                        // Fluorene: one central cyclopentadiene ring fused to exactly 2 benzo rings
                        // Check: N == 3, one CYCLOPENTADIENE, two BENZENE
                        int cpCount = 0, benzoCount = 0;
                        for (int i = 0; i < N; ++i) {
                            if (typesN[i] == RingType::CYCLOPENTADIENE) cpCount++;
                            else if (typesN[i] == RingType::BENZENE) benzoCount++;
                        }
                        // Hydro-prefix fused-ring plan, Task 3 fix round 1 (review finding
                        // M3): same guard as the Part A.6 acridine/carbazole shortcut -- a
                        // BENZENE-typed ring here could be a secretly-saturated ring this
                        // task reclassified, which the fluorene retained name doesn't
                        // account for.
                        if (N == 3 && cpCount == 1 && benzoCount == 2 && hydroPositionNodes.empty()) {
                            // Verify fusion topology: central CYCLOPENTADIENE fused to both BENZENE rings
                            // Find the CYCLOPENTADIENE index
                            int cpIdx = -1;
                            for (int i = 0; i < N; ++i) if (typesN[i] == RingType::CYCLOPENTADIENE) { cpIdx = i; break; }
                            if (cpIdx != -1) {
                                // Check both BENZENE rings are fused to the CYCLOPENTADIENE (not to each other)
                                bool fusedToCp[3] = {false, false, false};
                                for (int i = 0; i < N; ++i) {
                                    for (int j = i + 1; j < N; ++j) {
                                        if (shared[i][j] == 2) {
                                            if (i == cpIdx) fusedToCp[j] = true;
                                            if (j == cpIdx) fusedToCp[i] = true;
                                        }
                                    }
                                }
                                int benzoFusedToCp = 0;
                                for (int i = 0; i < N; ++i) if (i != cpIdx && typesN[i] == RingType::BENZENE && fusedToCp[i]) benzoFusedToCp++;
                                        if (benzoFusedToCp == 2) {
                                    // Check that ALL ring atoms have no non-H substituents
                                    bool hasNonHSubstituent = false;
                                    for (int i = 0; i < N; ++i) {
                                        for (int node : nodesN[i]) {
                                            for (int neighbor : g.nodes[node].neighbors) {
                                                // If neighbor is not in any of the three rings, and not hydrogen (Z=1), it's a substituent
                                                bool inAnyRing = false;
                                                for (int r = 0; r < N; ++r) {
                                                    if (nodesN[r].count(neighbor)) { inAnyRing = true; break; }
                                                }
                                                if (!inAnyRing && g.nodes[neighbor].atomicNumber != 1) {
                                                    hasNonHSubstituent = true;
                                                    break;
                                                }
                                            }
                                            if (hasNonHSubstituent) break;
                                        }
                                        if (hasNonHSubstituent) break;
                                    }
                                    if (!hasNonHSubstituent) {
                                        return {RingSystemNameResult{true, "", "9H-fluorene", {}}};
                                    }
                                    // Fall through to normal rejection if substituents exist
                                }
                            }
                        }

                        // All-carbon systems (e.g. anthracene, phenanthrene) have their own Blue Book
                        // mandatory retained PINs with special numbering; reject rather than construct
                        // a systematic fusion name for them. This covers BENZENE, CYCLOPENTADIENE, and CYCLOHEPTATRIENE.
                        {
                            bool allCarbocyclic = true;
                            int sevenMemberedCount = 0;
                            for (int i = 0; i < N; ++i) {
                                if (typesN[i] == RingType::CYCLOHEPTATRIENE) sevenMemberedCount++;
                                // Check if all atoms in this ring are carbon
                                for (int node : nodesN[i]) {
                                    if (g.nodes[node].atomicNumber != 6) {
                                        allCarbocyclic = false;
                                        break;
                                    }
                                }
                                if (!allCarbocyclic) break;
                            }
                            if (allCarbocyclic && !(N == 3 && sevenMemberedCount == 1)) {
                                return {RingSystemNameResult{false, "All-carbon fused ring systems (e.g. anthracene, phenanthrene, benzo[c]cycloheptatriene) have mandatory Blue Book retained names; systematic fusion nomenclature via this mechanism is not applicable.", "", {}}};
                            }
                        }

                        struct Block {
                            QString text;
                            QString sortKey; // citation order per P-25.3.4.2.3: alphabetical by the
                                              // fusion-prefix WORD itself, ignoring any locants that
                                              // precede it -- plain `text < o.text` breaks for
                                              // GENERAL_HETEROCYCLE, whose own prefix can start with a
                                              // locant (e.g. "1,2,4-triazolo"), which would otherwise
                                              // sort before a plain letter-led prefix like "benzo".
                            std::vector<char> letters;
                            std::vector<int> firstOrder;
                            std::map<int, std::vector<int>> lowerLocs;
                            std::map<int, std::vector<int>> higherLocs;

                            bool isFirstOrderSingle = false;
                            RingType cType = RingType::BENZENE;
                            QString cPrefix;
                            QString cLocants;
                            int parentFaceL1 = -1;
                            int parentFaceL2 = -1;
                            char ownLetter = 0;

                            bool operator<(const Block& o) const {
                                if (sortKey != o.sortKey) return sortKey < o.sortKey;
                                if (letters != o.letters) return letters < o.letters;
                                return text < o.text;
                            }
                        };

                        auto formatLocants = [](std::pair<int, int> locs, int level) -> QString {
                            QString primes = "";
                            for (int i = 1; i < level; ++i) primes += "'";
                            return QString("%1%2,%3%4").arg(locs.first).arg(primes).arg(locs.second).arg(primes);
                        };

                        auto getFaceLocants = [](const std::vector<int>& num, int nA, int nB) -> std::tuple<int, int, int, int> {
                            int S = num.size();
                            int idxA = -1, idxB = -1;
                            for (int i = 0; i < S; ++i) {
                                if (num[i] == nA) idxA = i;
                                if (num[i] == nB) idxB = i;
                            }
                            if ((idxA + 1) % S == idxB) return {idxA + 1, idxB + 1, nA, nB};
                            if ((idxB + 1) % S == idxA) return {idxB + 1, idxA + 1, nB, nA};
                            return {-1, -1, -1, -1};
                        };

                        struct NameScore {
                            std::vector<char> parentLettersSet;
                            std::vector<char> parentLettersCitation;
                            std::vector<int> firstOrderLocantsSet;
                            std::vector<int> firstOrderLocantsCitation;
                            std::map<int, std::vector<int>> lowerLocsSet;
                            std::map<int, std::vector<int>> lowerLocsCitation;
                            std::map<int, std::vector<int>> higherLocsSet;
                            std::map<int, std::vector<int>> higherLocsCitation;
                            QString finalName;
                            
                            bool operator<(const NameScore& o) const {
                                if (parentLettersSet != o.parentLettersSet) return parentLettersSet < o.parentLettersSet;
                                if (parentLettersCitation != o.parentLettersCitation) return parentLettersCitation < o.parentLettersCitation;
                                if (firstOrderLocantsSet != o.firstOrderLocantsSet) return firstOrderLocantsSet < o.firstOrderLocantsSet;
                                if (firstOrderLocantsCitation != o.firstOrderLocantsCitation) return firstOrderLocantsCitation < o.firstOrderLocantsCitation;
                                for (auto it = lowerLocsSet.begin(); it != lowerLocsSet.end(); ++it) {
                                    int d = it->first;
                                    auto itO = o.lowerLocsSet.find(d);
                                    if (itO == o.lowerLocsSet.end()) return true;
                                    if (it->second != itO->second) return it->second < itO->second;
                                    
                                    const auto& c1 = lowerLocsCitation.at(d);
                                    const auto& c2 = o.lowerLocsCitation.at(d);
                                    if (c1 != c2) return c1 < c2;
                                    
                                    const auto& h1 = higherLocsSet.at(d);
                                    const auto& h2 = o.higherLocsSet.at(d);
                                    if (h1 != h2) return h1 < h2;
                                    
                                    const auto& hc1 = higherLocsCitation.at(d);
                                    const auto& hc2 = o.higherLocsCitation.at(d);
                                    if (hc1 != hc2) return hc1 < hc2;
                                }
                                // FR-4.5's locant-set comparisons above are the complete,
                                // correct tie-break -- no lexicographic string compare on
                                // the assembled name. (Confirmed independently: comparing
                                // name strings broke 16 previously-correct tests, since the
                                // string interleaves component prefixes in alphabetical
                                // CITATION order, not locant-comparison order.)
                                return false;
                            }
                        };

                        // Evaluate each genuinely-tied whole-system peripheral numbering
                        // (N>=4: tiedPeriphMaps; N<4, or N>=4 fallback: the single
                        // periphMapN4Precomp, which is empty/unused by getCandidates for
                        // N<4 anyway) as its own complete, correlated context -- never mix
                        // one context's ring numbering with another's in the same
                        // assembly, which is why allCands is rebuilt fresh per context
                        // rather than pooling per-ring candidates across contexts.
                        std::vector<std::map<int, QString>> candidateContexts =
                            (N >= 4 && !tiedPeriphMaps.empty()) ? tiedPeriphMaps
                                                                 : std::vector<std::map<int, QString>>{periphMapN4Precomp};

                        NameScore bestScore;
                        bool scoreInit = false;
                        std::map<int, QString> winningPeriphMap = periphMapN4Precomp;

                        for (const auto &periphMapCtx : candidateContexts) {
                        std::vector<std::vector<std::vector<int>>> allCandsCtx(N);
                        bool hasValidCandsCtx = true;
                        for (int i = 0; i < N; ++i) {
                            allCandsCtx[i] = getCandidates(typesN[i], rHeteroN[i], static_cast<int>(nodesN[i].size()), cyclesN[i], periphMapCtx, locantLess, N, periphMapN4PrecompValid);
                            if (allCandsCtx[i].empty()) hasValidCandsCtx = false;
                        }
                        if (!hasValidCandsCtx) continue;

                        for (int root : bestRoots) {
                            std::vector<int> depths(N, -1);
                            std::vector<int> q;
                            q.push_back(root);
                            depths[root] = 0;
                            int head = 0;
                            while (head < (int)q.size()) {
                                int u = q[head++];
                                for (int v = 0; v < N; ++v) {
                                    if (shared[u][v] == 2 && depths[v] == -1) {
                                        depths[v] = depths[u] + 1;
                                        q.push_back(v);
                                    }
                                }
                            }

                            std::vector<int> assign(N, 0);
                            bool done = false;
                            while (!done) {
                                std::vector<std::vector<int>> currentNum(N);
                                for (int i = 0; i < N; ++i) currentNum[i] = allCandsCtx[i][assign[i]];

                                std::function<std::pair<bool, Block>(int, int)> buildBlock = [&](int u, int p) -> std::pair<bool, Block> {
                                    std::vector<Block> cBlocks;
                                    for (int v = 0; v < N; ++v) {
                                        if (shared[u][v] == 2 && v != p) {
                                            auto res = buildBlock(v, u);
                                            if (!res.first) return {false, Block()};
                                            cBlocks.push_back(res.second);
                                        }
                                    }
                                    std::sort(cBlocks.begin(), cBlocks.end());
                                    
                                    Block b;
                                    b.cType = typesN[u];
                                    
                                    QString myPrefix;
                                    if (typesN[u] == RingType::GENERAL_HETEROCYCLE) {
                                        // getBaseNameShared/getFusionPrefixShared have no case for
                                        // this type (its real name depends on this specific ring's
                                        // own heteroatom composition, not a fixed per-type string) --
                                        // build it from the winning candidate's own atom ordering
                                        // (currentNum[u]) and apply P-25.3.1.3's mechanical "e"->"o"
                                        // transform when this ring is an attached (non-root) component.
                                        QString bareName = buildGeneralHeterocycleName(g, currentNum[u], static_cast<int>(nodesN[u].size()));
                                        if (u == root) {
                                            myPrefix = bareName;
                                            b.sortKey = alphabetizationKey(myPrefix);
                                        } else {
                                            // Citation order (sortKey) is by the bare prefix WORD per
                                            // P-25.3.4.2.3, computed before bracket-wrapping -- the
                                            // bracketed display form starts with "[", which
                                            // alphabetizationKey() does not parse the same way as a
                                            // plain locant-dash prefix (it would strip only the "["
                                            // and leave a stray "]"), so it must not see that form.
                                            b.sortKey = alphabetizationKey(toFusionPrefix(bareName));
                                            myPrefix = toFusionPrefixBracketed(bareName);
                                        }
                                    } else if (u == root) {
                                        myPrefix = getBaseNameShared(typesN[u]);
                                        b.sortKey = alphabetizationKey(myPrefix);
                                    } else {
                                        myPrefix = getFusionPrefixShared(typesN[u]);
                                        b.sortKey = alphabetizationKey(myPrefix);
                                    }

                                    if (u == root) {
                                        auto bracketLeadingLocs = [&](QString &pfx) {
                                            if (typesN[root] != RingType::GENERAL_HETEROCYCLE || cBlocks.size() != 2) return;
                                            int dashPos = pfx.indexOf('-');
                                            if (dashPos > 0) {
                                                bool allLocChars = true;
                                                for (int ci = 0; ci < dashPos; ++ci) {
                                                    QChar ch = pfx[ci];
                                                    if (!ch.isDigit() && ch != ',') { allLocChars = false; break; }
                                                }
                                                if (allLocChars) {
                                                    pfx = "[" + pfx.left(dashPos) + "]" + pfx.mid(dashPos + 1);
                                                }
                                            }
                                        };
                                        if (cBlocks.size() == 2 &&
                                            cBlocks[0].isFirstOrderSingle && cBlocks[1].isFirstOrderSingle &&
                                            cBlocks[0].cType != RingType::GENERAL_HETEROCYCLE &&
                                            cBlocks[0].cType == cBlocks[1].cType &&
                                            cBlocks[0].cPrefix == cBlocks[1].cPrefix) {
                                            
                                            if (cBlocks[0].cType == typesN[root]) {
                                                QString locStr1 = QString("%1,%2-%3").arg(cBlocks[0].parentFaceL1).arg(cBlocks[0].parentFaceL2).arg(cBlocks[0].ownLetter);
                                                QString locStr2 = QString("%1,%2-%3").arg(cBlocks[1].parentFaceL1).arg(cBlocks[1].parentFaceL2).arg(cBlocks[1].ownLetter);
                                                b.text = getFusionPrefixShared(typesN[root]) + "[" + locStr1 + ":" + locStr2 + "]" + "di" + getBaseNameShared(cBlocks[0].cType);
                                                
                                                b.letters.push_back(cBlocks[0].ownLetter);
                                                b.letters.push_back(cBlocks[1].ownLetter);
                                                
                                                b.firstOrder.push_back(cBlocks[0].parentFaceL1);
                                                b.firstOrder.push_back(cBlocks[0].parentFaceL2);
                                                b.firstOrder.push_back(cBlocks[1].parentFaceL1);
                                                b.firstOrder.push_back(cBlocks[1].parentFaceL2);
                                                return {true, b};
                                            } else {
                                                if (cBlocks[0].cType == RingType::BENZENE && !cBlocks[0].letters.empty() && !cBlocks[1].letters.empty()) {
                                                    char l0 = cBlocks[0].letters[0];
                                                    char l1 = cBlocks[1].letters[0];
                                                    if (l1 < l0) std::swap(l0, l1);
                                                    b.text = QString("dibenzo[%1,%2]").arg(l0).arg(l1);
                                                    if (typesN[root] == RingType::CYCLOHEPTATRIENE) {
                                                        myPrefix = "[7]annulene";
                                                    }
                                                } else {
                                                    QString c2Locs = cBlocks[1].cLocants;
                                                    if (typesN[root] == RingType::GENERAL_HETEROCYCLE) {
                                                        int dashIdx = c2Locs.indexOf('-');
                                                        if (dashIdx > 0) {
                                                            QString nums = c2Locs.left(dashIdx);
                                                            QStringList parts = nums.split(',');
                                                            for (QString &pt : parts) pt += "'";
                                                            c2Locs = parts.join(",") + c2Locs.mid(dashIdx);
                                                        }
                                                    }
                                                    b.text = "di" + cBlocks[0].cPrefix + "[" + cBlocks[0].cLocants + ":" + c2Locs + "]";
                                                }
                                                
                                                b.letters.insert(b.letters.end(), cBlocks[0].letters.begin(), cBlocks[0].letters.end());
                                                b.letters.insert(b.letters.end(), cBlocks[1].letters.begin(), cBlocks[1].letters.end());
                                                
                                                b.firstOrder.insert(b.firstOrder.end(), cBlocks[0].firstOrder.begin(), cBlocks[0].firstOrder.end());
                                                b.firstOrder.insert(b.firstOrder.end(), cBlocks[1].firstOrder.begin(), cBlocks[1].firstOrder.end());
                                            }
                                        } else {
                                            for (const auto& cb : cBlocks) {
                                                b.text += cb.text;
                                                b.letters.insert(b.letters.end(), cb.letters.begin(), cb.letters.end());
                                                b.firstOrder.insert(b.firstOrder.end(), cb.firstOrder.begin(), cb.firstOrder.end());
                                                for (const auto& kv : cb.lowerLocs) {
                                                    b.lowerLocs[kv.first].insert(b.lowerLocs[kv.first].end(), kv.second.begin(), kv.second.end());
                                                }
                                                for (const auto& kv : cb.higherLocs) {
                                                    b.higherLocs[kv.first].insert(b.higherLocs[kv.first].end(), kv.second.begin(), kv.second.end());
                                                }
                                            }
                                        }
                                        bracketLeadingLocs(myPrefix);
                                        b.text += myPrefix;
                                        return {true, b};
                                    } else {
                                        for (const auto& cb : cBlocks) {
                                            b.text += cb.text;
                                            b.letters.insert(b.letters.end(), cb.letters.begin(), cb.letters.end());
                                            b.firstOrder.insert(b.firstOrder.end(), cb.firstOrder.begin(), cb.firstOrder.end());
                                            for (const auto& kv : cb.lowerLocs) {
                                                b.lowerLocs[kv.first].insert(b.lowerLocs[kv.first].end(), kv.second.begin(), kv.second.end());
                                            }
                                            for (const auto& kv : cb.higherLocs) {
                                                b.higherLocs[kv.first].insert(b.higherLocs[kv.first].end(), kv.second.begin(), kv.second.end());
                                            }
                                        }

                                        int d = depths[u];
                                        int bhA = sharedNodesPairs[u][p][0];
                                        int bhB = sharedNodesPairs[u][p][1];
                                        
                                        auto tP = getFaceLocants(currentNum[p], bhA, bhB);
                                        int pL1 = std::get<0>(tP), pL2 = std::get<1>(tP), ns = std::get<2>(tP), ne = std::get<3>(tP);
                                        if (pL1 == -1) return {false, Block()};
                                        
                                        int S = currentNum[p].size();
                                        int uL1 = -1, uL2 = -1;
                                        for (int i = 0; i < (int)currentNum[u].size(); ++i) {
                                            if (currentNum[u][i] == ns) uL1 = i + 1;
                                            if (currentNum[u][i] == ne) uL2 = i + 1;
                                        }
                                        if (uL1 == -1 || uL2 == -1) return {false, Block()};

                                        if (d == 1) {
                                            char faceLetter;
                                            if (std::min(pL1, pL2) == 1 && std::max(pL1, pL2) == S) faceLetter = 'a' + S - 1;
                                            else faceLetter = 'a' + std::min(pL1, pL2) - 1;
                                            
                                            b.letters.push_back(faceLetter);
                                            b.firstOrder.push_back(uL1); b.firstOrder.push_back(uL2);
                                            
                                            bool hasFusionHeteroatomN = false;
                                            for (int ii = 0; ii < N && !hasFusionHeteroatomN; ++ii) {
                                                for (int jj = ii + 1; jj < N; ++jj) {
                                                    if (shared[ii][jj] == 2) {
                                                        for (int bh : sharedNodesPairs[ii][jj]) {
                                                            if (g.nodes[bh].atomicNumber != 6) { hasFusionHeteroatomN = true; break; }
                                                        }
                                                    }
                                                }
                                            }
                                            bool omitBenzeneLocs = (typesN[u] == RingType::BENZENE) &&
                                                ((cBlocks.empty() && (typesN[root] != RingType::PYRIDINE || hasFusionHeteroatomN)) ||
                                                 (cBlocks.size() == 1 && cBlocks[0].cType == RingType::FURAN && typesN[root] == RingType::PYRAN));
                                            QString locsStr = omitBenzeneLocs
                                                ? QString(faceLetter)
                                                : QString("%1-%2").arg(formatLocants({uL1, uL2}, d)).arg(faceLetter);
                                            b.text += myPrefix + "[" + locsStr + "]";
                                            
                                            if (cBlocks.empty()) {
                                                b.isFirstOrderSingle = true;
                                                b.cType = typesN[u];
                                                b.cPrefix = myPrefix;
                                                b.cLocants = locsStr;
                                                int Su = currentNum[u].size();
                                                bool isStandard = (uL1 < uL2 && !(uL1 == 1 && uL2 == Su)) || (uL1 == Su && uL2 == 1);
                                                if (isStandard) {
                                                    b.parentFaceL1 = pL1;
                                                    b.parentFaceL2 = pL2;
                                                } else {
                                                    b.parentFaceL1 = pL2;
                                                    b.parentFaceL2 = pL1;
                                                }
                                                if (std::min(uL1,uL2) == 1 && std::max(uL1,uL2) == Su) {
                                                    b.ownLetter = 'a' + Su - 1;
                                                } else {
                                                    b.ownLetter = 'a' + std::min(uL1,uL2) - 1;
                                                }
                                            }
                                        } else {
                                            b.lowerLocs[d].push_back(pL1); b.lowerLocs[d].push_back(pL2);
                                            b.higherLocs[d].push_back(uL1); b.higherLocs[d].push_back(uL2);
                                            if (d >= 3 && typesN[u] == RingType::BENZENE && cBlocks.empty()) {
                                                b.text += myPrefix + QString("[%1]").arg(formatLocants({pL1, pL2}, d - 1));
                                            } else {
                                                b.text += myPrefix + QString("[%1:%2]").arg(formatLocants({uL1, uL2}, d)).arg(formatLocants({pL1, pL2}, d - 1));
                                            }
                                        }
                                        return {true, b};
                                    }
                                };

                                auto res = buildBlock(root, -1);
                                if (res.first) {
                                    Block b = res.second;
                                    NameScore score;
                                    score.finalName = b.text;
                                    score.parentLettersCitation = b.letters;
                                    score.parentLettersSet = b.letters; std::sort(score.parentLettersSet.begin(), score.parentLettersSet.end());
                                    score.firstOrderLocantsCitation = b.firstOrder;
                                    score.firstOrderLocantsSet = b.firstOrder; std::sort(score.firstOrderLocantsSet.begin(), score.firstOrderLocantsSet.end());
                                    
                                    for (const auto& kv : b.lowerLocs) {
                                        score.lowerLocsCitation[kv.first] = kv.second;
                                        score.lowerLocsSet[kv.first] = kv.second; std::sort(score.lowerLocsSet[kv.first].begin(), score.lowerLocsSet[kv.first].end());
                                    }
                                    for (const auto& kv : b.higherLocs) {
                                        score.higherLocsCitation[kv.first] = kv.second;
                                        score.higherLocsSet[kv.first] = kv.second; std::sort(score.higherLocsSet[kv.first].begin(), score.higherLocsSet[kv.first].end());
                                    }

                                    if (!scoreInit || score < bestScore) {
                                        bestScore = score;
                                        scoreInit = true;
                                        winningPeriphMap = periphMapCtx;
                                    }
                                }

                                for (int i = 0; i < N; ++i) {
                                    assign[i]++;
                                    if (assign[i] < (int)allCandsCtx[i].size()) break;
                                    assign[i] = 0;
                                    if (i == N - 1) done = true;
                                }
                            }
                        }
                        } // end for (periphMapCtx : candidateContexts)

                        if (N >= 4 && scoreInit) {
                            // Carry the winning context's peripheral map forward for the
                            // hydro-locant/substituent-locant extraction block below, so both
                            // the bracket name and those locants agree on the SAME whole-
                            // system numbering -- not just whichever context happened to be
                            // precomputed first.
                            periphMapN4Precomp = winningPeriphMap;
                        }

                        if (scoreInit) {
                            QString resultName = bestScore.finalName;
                            if (isAngularBenzoIndoleSys) {
                                resultName = isBenzoGIndole ? QStringLiteral("benzo[g]indole") : QStringLiteral("benzo[e]indole");
                            }

                            // Inject any caller-supplied extra substituents (e.g. a whole
                            // separate ring system attached elsewhere in the molecule, named
                            // by the caller since this mechanism's own substituent scan only
                            // handles simple non-ring substituents) -- only consumed when
                            // N==3 below, matching this mechanism's own existing substituent-
                            // locant support; callers must not use this for N!=3.
                            for (const auto &es : extraSubstituents) collectedSubstituents.push_back(es);


                            // Hydro-prefix fused-ring plan / P-25.3.3 orientation plan:
                            // N>=4 substituent + hydro-prefix locant citation via
                            // computePeripheralNumberingGeneral has been attempted and
                            // reverted four times now (see the mancude-reclassification
                            // gate's own comment above, search "four times", for the full
                            // writeup of what was fixed, what still isn't, and what a real
                            // future attempt needs). Since the reclassification gate above
                            // stays restricted to N==3, hydroPositionNodes is always empty
                            // for N>=4, so there is nothing for an N>=4 block to cite here
                            // even if one existed.

                            // Substituent / indicated-hydrogen / hydro-prefix locants for
                            // exactly 3 rings, per original Phase 44 logic, extended by the
                            // hydro-prefix fused-ring plan (Task 3, fix round 1). All three
                            // locant classes are resolved from ONE shared
                            // computePeripheralNumbering3Ring call -- task review (finding B1)
                            // found the original split (a separate call for substituents, then
                            // a separate call for indicated-H/hydro) could win DIFFERENT
                            // numbering directions on a heteroatomLocants tie, producing
                            // locants that overlap/conflict (a substituent and a saturated
                            // position both reported at the same locant).
                            std::map<int, QString> periphMap;
                            if (N >= 2) {
                                // Collect ALL indicated-hydrogen positions across all rings
                                std::vector<int> ihNodes;
                                std::vector<QString> ihLocants;
                                
                                // Collect substituent-bearing nodes (needed for both N==3 and N>=4)
                                std::set<int> substituentBearingNodes;
                                for (const auto &sub : collectedSubstituents) {
                                    substituentBearingNodes.insert(sub.first);
                                }
                                
                                // For N >= 4, reuse the periphMap already hoisted/computed
                                // before the bracket-name candidate search (so the bracket
                                // name's induced ring numbering and these hydro/substituent
                                // locants agree on the SAME peripheral numbering) instead of
                                // recomputing via detectFusedRingDirections here.
                                // For N == 3, use computePeripheralNumbering3Ring (existing logic).
                                if (N >= 4) {
                                    if (!periphMapN4PrecompValid) {
                                        return {RingSystemNameResult{false, "Failed to compute peripheral numbering for N>=4 system.", "", {}}};
                                    }
                                    periphMap = periphMapN4Precomp;
                                }

                                bool isDibenzoCenter = false;
                                if (N == 3 && ends == 2 && centers == 1) {
                                    int bEnds = 0;
                                    for (int i = 0; i < 3; ++i) {
                                        if (degree[i] == 1 && typesN[i] == RingType::BENZENE) bEnds++;
                                    }
                                    isDibenzoCenter = (bEnds == 2);
                                }

                                std::set<int> bheadsAll;
                                for (int i = 0; i < N; ++i) {
                                    for (int j = i + 1; j < N; ++j) {
                                        if (shared[i][j] == 2) {
                                            bheadsAll.insert(sharedNodesPairs[i][j][0]);
                                            bheadsAll.insert(sharedNodesPairs[i][j][1]);
                                        }
                                    }
                                }
                                // Check nitrogen-based NH types (existing logic)
                                auto isNHType = [&](RingType t) {
                                    return t == RingType::PYRROLE || t == RingType::IMIDAZOLE || t == RingType::PYRAZOLE ||
                                           (t == RingType::AZEPINE && hydroPositionNodes.empty());
                                };
                                for (int i = 0; i < N; ++i) {
                                    if (isNHType(typesN[i])) {
                                        for (int n : nodesN[i]) {
                                            // Exclude fusion-bridgehead N (already trisubstituted by ring bonds) and
                                            // N atoms already placed into hydroPositionNodes by ring reclassification.
                                            if (!bheadsAll.count(n) && !hydroPositionNodes.count(n) &&
                                                g.nodes[n].atomicNumber == 7 && (g.nodes[n].totalH >= 1 || g.nodes[n].neighbors.size() == 3)) {
                                                ihNodes.push_back(n);
                                                break; // One per NH ring
                                            }
                                        }
                                    } else if (N == 3 && ends == 2 && centers == 1 && degree[i] == 2 &&
                                               typesN[i] == RingType::GENERAL_HETEROCYCLE &&
                                               nodesN[i].size() == 7 && hydroPositionNodes.empty()) {
                                        int nCount = 0, nhCount = 0, nhNode = -1;
                                        for (int n : nodesN[i]) {
                                            if (g.nodes[n].atomicNumber == 7) {
                                                nCount++;
                                                if (!bheadsAll.count(n) && (g.nodes[n].totalH >= 1 || g.nodes[n].neighbors.size() == 3)) {
                                                    nhNode = n;
                                                    nhCount++;
                                                }
                                            }
                                        }
                                        if (nCount == 2 && nhCount == 1 && nhNode != -1) {
                                            ihNodes.push_back(nhNode);
                                        }
                                    }
                                }

                                // Check carbocycle types with indicated hydrogen (CYCLOPENTADIENE, CYCLOHEPTATRIENE)
                                // and keto-substituted PYRAN/THIOPYRAN rings requiring explicit indicated-H (e.g. 2H-pyran-2-one, 5H-chromen-5-one).
                                for (int i = 0; i < N; ++i) {
                                    bool isCarbIH = (typesN[i] == RingType::CYCLOPENTADIENE || typesN[i] == RingType::CYCLOHEPTATRIENE);
                                    bool isPyranIH = ((typesN[i] == RingType::PYRAN || typesN[i] == RingType::THIOPYRAN) && hydroPositionNodes.empty());
                                    if (isCarbIH || isPyranIH) {
                                        // Find the sp3 carbon atom in this ring
                                        for (int n : nodesN[i]) {
                                            if (g.nodes[n].atomicNumber != 6) continue;
                                            if (isPyranIH && bheadsAll.count(n)) continue;
                                            int prevIdx = -1, nextIdx = -1;
                                            for (size_t j = 0; j < cyclesN[i].size(); ++j) {
                                                if (cyclesN[i][j] == n) {
                                                    prevIdx = cyclesN[i][(j - 1 + cyclesN[i].size()) % cyclesN[i].size()];
                                                    nextIdx = cyclesN[i][(j + 1) % cyclesN[i].size()];
                                                    break;
                                                }
                                            }
                                            if (prevIdx != -1 && nextIdx != -1) {
                                                int orderToPrev = -1, orderToNext = -1;
                                                for (size_t k = 0; k < g.nodes[n].neighbors.size(); ++k) {
                                                    if (g.nodes[n].neighbors[k] == prevIdx) orderToPrev = g.nodes[n].bondOrders[k];
                                                    if (g.nodes[n].neighbors[k] == nextIdx) orderToNext = g.nodes[n].bondOrders[k];
                                                }
                                                bool eligiblePos = false;
                                                if (isCarbIH) {
                                                    eligiblePos = (g.nodes[n].totalH >= 1 || g.nodes[n].neighbors.size() > 2);
                                                } else {
                                                    for (size_t k = 0; k < g.nodes[n].neighbors.size(); ++k) {
                                                        int nei = g.nodes[n].neighbors[k];
                                                        if (!nodesN[i].count(nei) && g.nodes[n].bondOrders[k] == 2 &&
                                                            (g.nodes[nei].atomicNumber == 8 || g.nodes[nei].atomicNumber == 16) &&
                                                            g.nodes[nei].neighbors.size() == 1) {
                                                            eligiblePos = true;
                                                            break;
                                                        }
                                                    }
                                                }
                                                if (orderToPrev == 1 && orderToNext == 1 && !hydroPositionNodes.count(n) && eligiblePos) {
                                                    ihNodes.push_back(n);
                                                    break; // One per ring
                                                }
                                            }
                                        }
                                    }
                                }

                                // Reject if more than one indicated hydrogen - conceptually wrong for some real fused systems
                                if (ihNodes.size() > 1) {
                                    return {RingSystemNameResult{false, "Multiple indicated hydrogen positions detected; this mechanism currently only supports single indicated-H cases.", "", {}}};
                                }

                                // Hydro-prefix fused-ring plan, Task 3 fix round 1 (review
                                // finding I1): the Part A.6 carbazole rejection above
                                // intentionally rejects cleanly rather than guess an
                                // indicated-H prefix (its real locant is fixed by the retained
                                // name's own canonical numbering, not this mechanism's generic
                                // lowest-locant search). Part A.6 itself checks
                                // hydroPositionNodes, but only to SKIP ITSELF ENTIRELY when
                                // non-empty (correct for the acridine/fully-reclassified-
                                // BENZENE case) -- it has no way to distinguish that from "a
                                // PYRROLE-type ring elsewhere ALSO needs carbazole's clean
                                // rejection for its own indicated-H", so skipping itself here
                                // would otherwise fall through to this mechanism's generic
                                // fusion derivation, guessing an indicated-H locant (e.g. real
                                // 2,3,4,9-tetrahydro-1H-carbazole's "9H" is not this
                                // mechanism's generic pick). This guard catches that combined
                                // case directly, rejecting the same way rather than guess. As
                                // of the final whole-branch review, this guard's own condition
                                // (`!ihNodes.empty() && !hydroPositionNodes.empty()`) rejects
                                // EVERY combination of indicated-H with hydro positions, not
                                // only the carbazole case specifically (also covers
                                // CYCLOPENTADIENE/CYCLOHEPTATRIENE's own indicated-H combined
                                // with hydro elsewhere) -- intentionally conservative, and it
                                // means the hydro+indicated-H joining logic further below
                                // (search "2,3-dihydro-1H-indene") is currently unreachable in
                                // practice, not independently verified against a real combined
                                // example.
                                if (!ihNodes.empty() && !hydroPositionNodes.empty()) {
                                    if (ihNodes.size() == 1 && !mancudeIndicatedHCandidates.empty() &&
                                        (!collectedSubstituents.empty() || freeValenceAtom != -1 || !principalRingAtomsSet.empty())) {
                                        // e.g. ETODOLAC (1,3,4,9-tetrahydropyrano[3,4-b]indole):
                                        // PYRROLE NH + PYRAN odd-run position saturate together into even hydro count.
                                        hydroPositionNodes.insert(ihNodes[0]);
                                        ihNodes.clear();
                                        mancudeIndicatedHCandidates.clear();
                                    } else if (ihNodes.size() == 1 && (hydroPositionNodes.size() % 2 == 0) &&
                                               !hadCarbocycleHydroBeforeHetero &&
                                               (!collectedSubstituents.empty() || freeValenceAtom != -1 || !principalRingAtomsSet.empty())) {
                                        // Non-reclassified ring's single indicated-H alongside even heterocycle hydro positions (e.g. ALOSETRON).
                                    } else {
                                        bool carbocycleOnlyIH = true;
                                        for (int ihn : ihNodes) if (g.nodes[ihn].atomicNumber != 6) { carbocycleOnlyIH = false; break; }
                                        bool carbocycleOnlyHydro = true;
                                        for (int hn : hydroPositionNodes) if (g.nodes[hn].atomicNumber != 6) { carbocycleOnlyHydro = false; break; }
                                        if (!(carbocycleOnlyIH && carbocycleOnlyHydro)) {
                                            return {RingSystemNameResult{false, "", "", {}}};
                                        }
                                    }
                                }

                                QString hydroPrefix;
                                QString ihPrefix;
                                QString prefixPart;

                                if (N == 2 && (!collectedSubstituents.empty() || !ihNodes.empty() || !hydroPositionNodes.empty() || freeValenceAtom != -1 || !principalRingAtomsSet.empty())) {
                                    std::vector<int> sharedBH2;
                                    for (int rn : nodesN[0]) if (nodesN[1].count(rn)) sharedBH2.push_back(rn);
                                    if (sharedBH2.size() == 2) {
                                        periphMap = computePeripheralNumbering(g, nodesN[0], nodesN[1], sharedBH2[0], sharedBH2[1], substituentBearingNodes, true, principalRingAtomsSet);
                                    }
                                }
                                // Compute periphMap for N==3 (not already computed for N>=4 above)
                                if (N == 3 && (!collectedSubstituents.empty() || !ihNodes.empty() || !hydroPositionNodes.empty() || freeValenceAtom != -1 || !principalRingAtomsSet.empty())) {
                                    // Build bridgehead set for peripheral numbering
                                    std::set<int> bheads;
                                    for (int i = 0; i < 3; ++i) {
                                        for (int j = i + 1; j < 3; ++j) {
                                            if (shared[i][j] == 2) {
                                                bheads.insert(sharedNodesPairs[i][j][0]);
                                                bheads.insert(sharedNodesPairs[i][j][1]);
                                            }
                                        }
                                    }
                                    // Task 3 fix round 1 (review finding B1): ONE shared call
                                    // for substituent, indicated-H, AND hydro-prefix locants --
                                    // replaces the original two independent calls.
                                    // preferIndicatedHydrogenLocant is now unconditionally true:
                                    // an NH-type nitrogen should be preferred for the lowest
                                    // locant whenever one exists, regardless of whether
                                    // substituents are also being cited in the same call (the
                                    // old false-when-citing-substituents branch had no cited
                                    // chemical justification for differing).
                                    std::set<int> effectivePrincipalNodes = principalRingAtomsSet;
                                    if (isDibenzoCenter && freeValenceAtom != -1) {
                                        effectivePrincipalNodes.insert(freeValenceAtom);
                                    }
                                    bool hasFusionHeteroatom = false;
                                    for (int bh : bheads) {
                                        if (g.nodes[bh].atomicNumber != 6) { hasFusionHeteroatom = true; break; }
                                    }
                                    if (isAngularBenzoIndoleSys) {
                                        auto walkBetween = [&](const std::set<int> &rNodes, int startA, int avoidA, int stopA) {
                                            std::vector<int> path;
                                            int prev = avoidA;
                                            int curr = startA;
                                            while (true) {
                                                int nxt = -1;
                                                for (int nei : g.nodes[curr].neighbors) {
                                                    if (rNodes.count(nei) && nei != prev && nei != avoidA) {
                                                        nxt = nei;
                                                        break;
                                                    }
                                                }
                                                if (nxt == -1 || nxt == stopA) break;
                                                path.push_back(nxt);
                                                prev = curr;
                                                curr = nxt;
                                            }
                                            return path;
                                        };
                                        auto pAtoms = walkBetween(nodesN[abiEndP], abiBayP, abiOuterP, abiOuterP);
                                        auto mAtoms = walkBetween(nodesN[abiMidB], abiOuterP, abiBayP, abiOuterB);
                                        auto bAtoms = walkBetween(nodesN[abiEndB], abiOuterB, abiBayB, abiBayB);
                                        if (pAtoms.size() == 3 && mAtoms.size() == 2 && bAtoms.size() == 4) {
                                            periphMap[pAtoms[0]] = QStringLiteral("1");
                                            periphMap[pAtoms[1]] = QStringLiteral("2");
                                            periphMap[pAtoms[2]] = QStringLiteral("3");
                                            periphMap[abiOuterP] = QStringLiteral("3a");
                                            periphMap[mAtoms[0]] = QStringLiteral("4");
                                            periphMap[mAtoms[1]] = QStringLiteral("5");
                                            periphMap[abiOuterB] = QStringLiteral("5a");
                                            periphMap[bAtoms[0]] = QStringLiteral("6");
                                            periphMap[bAtoms[1]] = QStringLiteral("7");
                                            periphMap[bAtoms[2]] = QStringLiteral("8");
                                            periphMap[bAtoms[3]] = QStringLiteral("9");
                                            periphMap[abiBayB] = QStringLiteral("9a");
                                            periphMap[abiBayP] = QStringLiteral("9b");
                                        }
                                    }
                                    if (periphMap.empty() && hasFusionHeteroatom) {
                                        bool hasFiveMemberCenter = false;
                                        for (int ci = 0; ci < 3; ++ci) {
                                            if (degree[ci] == 2 && nodesN[ci].size() == 5) {
                                                hasFiveMemberCenter = true;
                                                break;
                                            }
                                        }
                                        auto built3 = buildFusedSystemInput();
                                        if (built3.first) {
                                            periphMap = computePeripheralNumberingGeneral(g, built3.second, substituentBearingNodes, hydroPositionNodes, nullptr, true, effectivePrincipalNodes, true, hasFiveMemberCenter);
                                        }
                                    }
                                    if (periphMap.empty()) {
                                        periphMap = computePeripheralNumbering3Ring(g, nodesN[0], nodesN[1], nodesN[2], bheads, substituentBearingNodes, true, hydroPositionNodes, effectivePrincipalNodes, true);
                                    }
                                }

                                // Mixed hydro-prefix and heterocycle saturation plan: resolve
                                // the reclassified heterocycle's odd-length run into exactly
                                // one indicated-H node now that real locants exist -- the
                                // candidate with the lowest locant wins (real precedent:
                                // 1H-azepine, the 1H-1,4-diazepine tautomer), and the rest of
                                // the run stays in hydroPositionNodes where it was already
                                // provisionally placed above.
                                if (!mancudeIndicatedHCandidates.empty()) {
                                    int bestNode = -1;
                                    QString bestLocant;
                                    for (int node : mancudeIndicatedHCandidates) {
                                        if (!periphMap.count(node)) continue;
                                        QString locStr = periphMap[node];
                                        if (bestNode == -1 || locantLess(locStr, bestLocant)) {
                                            bestNode = node;
                                            bestLocant = locStr;
                                        }
                                    }
                                    if (bestNode == -1) {
                                        return {RingSystemNameResult{false, "Failed to compute peripheral locant for indicated hydrogen.", "", {}}};
                                    }
                                    hydroPositionNodes.erase(bestNode);
                                    ihNodes.push_back(bestNode);
                                }

                                if (!collectedSubstituents.empty() || !ihNodes.empty() || !hydroPositionNodes.empty() || !principalRingAtomsSet.empty() || (parentCtx && !parentCtx->nSubFragments.empty())) {

                                    // --- substituent locants ---
                                    std::vector<std::pair<QString, QString>> namedSubstituents; // (substituentName, locantStr)
                                    for (const auto &sub : collectedSubstituents) {
                                        int ringNode = sub.first;
                                        QString subName = sub.second;
                                        if (!periphMap.count(ringNode)) {
                                            return {RingSystemNameResult{false, "Failed to compute peripheral locant for substituent.", "", {}}};
                                        }
                                        QString locStr = periphMap[ringNode];
                                        namedSubstituents.push_back({subName, locStr});
                                    }

                                    std::map<QString, std::vector<QString>> prefixLocantsMap;
                                    for (const auto &ns : namedSubstituents) {
                                        prefixLocantsMap[ns.first].push_back(ns.second);
                                    }

                                    struct PrefixGroup {
                                        QString baseName;
                                        QString formattedStr;
                                    };
                                    std::vector<PrefixGroup> pGroups;
                                    for (auto it = prefixLocantsMap.begin(); it != prefixLocantsMap.end(); ++it) {
                                        QString pName = it->first;
                                        std::vector<QString> locs = it->second;
                                        std::sort(locs.begin(), locs.end(), locantLess);

                                        QStringList locStrs;
                                        for (const QString &l : locs) locStrs.append(l);

                                        QString pStr = joinLocantsAndSubstituent(locStrs, pName);

                                        PrefixGroup pg;
                                        pg.baseName = alphabetizationKey(pName);
                                        pg.formattedStr = pStr;
                                        pGroups.push_back(pg);
                                    }
                                    if (parentCtx) {
                                        for (const auto &frag : parentCtx->nSubFragments) {
                                            pGroups.push_back({alphabetizationKey(frag.first), frag.second});
                                        }
                                    }

                                    std::sort(pGroups.begin(), pGroups.end(), [](const PrefixGroup &a, const PrefixGroup &b) {
                                        return a.baseName.toLower() < b.baseName.toLower();
                                    });

                                    if (!pGroups.empty()) {
                                        QStringList pStrs;
                                        for (const auto &pg : pGroups) pStrs.append(pg.formattedStr);
                                        prefixPart = pStrs.join("-");
                                    }

                                    // --- indicated-H locants ---
                                    for (int node : ihNodes) {
                                        if (!periphMap.count(node)) {
                                            return {RingSystemNameResult{false, "Failed to compute peripheral locant for indicated hydrogen.", "", {}}};
                                        }
                                        QString locStr = periphMap[node];
                                        ihLocants.push_back(locStr);
                                    }
                                    std::sort(ihLocants.begin(), ihLocants.end(), locantLess);
                                    // Format: EACH locant gets its own "H", joined by commas.
                                    // Verified real PIN at BlueBookV2.md:9580: "1H,3H-thieno[3,4-c]thiophene"
                                    // -- the format is "1H,3H-", NOT "1,3H-" (a single trailing H would be wrong).
                                    QStringList ihParts;
                                    for (const QString &loc : ihLocants) ihParts.append(loc + "H");
                                    ihPrefix = ihParts.isEmpty() ? "" : (ihParts.join(",") + "-");

                                    // --- hydro-prefix locants ---
                                    std::vector<QString> hydroLocStrs;
                                    for (int node : hydroPositionNodes) {
                                        if (!periphMap.count(node)) {
                                            return {RingSystemNameResult{false, "Failed to compute peripheral locant for hydro-prefix.", "", {}}};
                                        }
                                        QString locStr = periphMap[node];
                                        hydroLocStrs.push_back(locStr);
                                    }
                                    std::sort(hydroLocStrs.begin(), hydroLocStrs.end(), locantLess);

                                    // P-31 hydro-prefix format: "<locants>-<count-word>hydro", e.g.
                                    // "4a,5,8,8a-tetrahydro". Count word by position count: 2->di,
                                    // 4->tetra, 6->hexa, 8->octa, 10->deca (always even, since each
                                    // saturated ring-internal position pairs with the loss of one
                                    // mancude double bond -- the azocane-shaped case's 10 adds the
                                    // Mixed hydro-prefix and heterocycle saturation plan's one new
                                    // entry) -- verified against real PINs this file already uses
                                    // the same multiplying-prefix words for elsewhere (di/tetra/
                                    // hexa/octa/deca, not "bis"/"tetrakis" style, matching simple
                                    // locant sets). An odd count or >10 positions is outside what
                                    // this mechanism can produce; reject rather than guess a word
                                    // for it. No trailing hyphen here
                                    // (fix round 1, review finding B3b) -- the separator before
                                    // whatever follows (indicated-H or the parent name) is added
                                    // once, below, not baked into this prefix.
                                    if (!hydroLocStrs.empty()) {
                                        QString countWord;
                                        switch (hydroLocStrs.size()) {
                                            case 2: countWord = "di"; break;
                                            case 4: countWord = "tetra"; break;
                                            case 6: countWord = "hexa"; break;
                                            case 8: countWord = "octa"; break;
                                            case 10: countWord = "deca"; break;
                                            default:
                                                return {RingSystemNameResult{false, "Unsupported hydro-prefix position count.", "", {}}};
                                        }
                                        QStringList hydroLocQList;
                                        for (const QString &s : hydroLocStrs) hydroLocQList.append(s);
                                        hydroPrefix = hydroLocQList.join(",") + "-" + countWord + "hydro";
                                    }
                                }

                                // Assemble in Blue Book P-31.1.4.2.4 order (fix round 1, review
                                // finding I2): detachable substituent prefixes first
                                // (alphabetized, already built above as prefixPart), then
                                // hydro/indicated-H (non-alphabetized, cited immediately before
                                // the parent, NOT before the substituents as the original code
                                // had it), then the parent name itself -- e.g.
                                // "5-methyl-2,3-dihydro-1H-indene", not
                                // "2,3-dihydro-1H-5-methylindene".
                                // Fix round 1 (review finding B3b, caught again on
                                // re-verification): a hydro-prefix with NO indicated-H
                                // following it fuses directly onto the parent name with NO
                                // hyphen -- real PINs write "tetrahydronaphthalene" and
                                // "5,6,7,8-tetrahydroquinoline" as one word, not
                                // "tetrahydro-naphthalene". indicated-H's own prefix always
                                // keeps its trailing hyphen regardless of what follows
                                // (ihPrefix already includes it, e.g. "1H-" in "1H-indene"),
                                // and a hyphen is needed between hydroPrefix and ihPrefix
                                // when both are present (hydroPrefix is alphabetic, ihPrefix
                                // starts with a digit -- "2,3-dihydro-1H-indene").
                                // Wave 3 Part 2: append the principal characteristic group
                                // suffix (e.g. "-4-amine") to the parent stem BEFORE the
                                // hydro/indicated-H prefix is prepended below, so satPart +
                                // resultName carries the complete "...amine"-suffixed parent.
                                if (parentCtx && !parentCtx->principalRingAtoms.empty() && !parentCtx->suffixWord.isEmpty()) {
                                    std::vector<QString> pLocStrs;
                                    for (int pNode : parentCtx->principalRingAtoms) {
                                        if (!periphMap.count(pNode)) {
                                            return {RingSystemNameResult{false, "Failed to compute peripheral locant for principal group.", "", {}}};
                                        }
                                        QString locStr = periphMap[pNode];
                                        bool okInt = false;
                                        locStr.toInt(&okInt);
                                        if (!okInt) {
                                            return {RingSystemNameResult{false, "Principal group on bridgehead atom of fused ring system is not supported.", "", {}}};
                                        }
                                        pLocStrs.push_back(locStr);
                                    }
                                    std::sort(pLocStrs.begin(), pLocStrs.end(), locantLess);
                                    QStringList pLocQList;
                                    for (const QString &s : pLocStrs) pLocQList.append(s);
                                    if (parentCtx->elideTerminalE && resultName.endsWith('e')) {
                                        resultName.chop(1);
                                    }
                                    resultName += "-" + pLocQList.join(",") + "-" + parentCtx->suffixWord;
                                }

                                QString satPart = hydroPrefix;
                                if (!ihPrefix.isEmpty()) {
                                    if (!satPart.isEmpty()) satPart += "-";
                                    satPart += ihPrefix;
                                }
                                QString satPlusParent = satPart + resultName;

                                if (!omitPrefixInBaseName && !prefixPart.isEmpty()) {
                                    // See the equivalent fix in Phase 31 for why this hyphen is
                                    // needed: a locant-led name must not concatenate directly
                                    // onto a substituent prefix's own trailing locant.
                                    QString sep = (!satPlusParent.isEmpty() && satPlusParent[0].isDigit()) ? "-" : "";
                                    resultName = prefixPart + sep + satPlusParent;
                                } else {
                                    resultName = satPlusParent;
                                }
                                if (parentCtx && !parentCtx->esterPrefix.isEmpty()) {
                                    resultName = parentCtx->esterPrefix + " " + resultName;
                                }
                            }
                            if (resultName.isEmpty()) {
                                return {RingSystemNameResult{false, "Failed to generate valid generic fusion nomenclature components (unsupported ring type).", "", {}}};
                            }
                            if (outHandledStereo) {
                                outHandledStereo->insert(fusedHandledStereoPre.begin(), fusedHandledStereoPre.end());
                            }
                            if (outHandledBonds) {
                                outHandledBonds->insert(fusedHandledBondsPre.begin(), fusedHandledBondsPre.end());
                            }
                            return {RingSystemNameResult{true, "", resultName, periphMap}};
                        }
                    }
                }
            }
        } else {
            return {RingSystemNameResult{false, "Linear chain: no match", "", {}}};
        }
    return {RingSystemNameResult{false, "Linear chain: no match", "", {}}};
}

struct BranchingSaturationResult {
    bool success = false;
    std::set<int> hydroNodes;
    std::vector<int> indicatedHCandidates;
};

static BranchingSaturationResult modelBranchingSystemSaturation(
    const Graph &g,
    const std::vector<std::set<int>> &nodesN_d,
    const std::set<int> &allSystemNodes,
    int freeValenceAtom,
    const FusedParentContext *parentCtx) {
    BranchingSaturationResult result;
    if (nodesN_d.empty()) return result;

    std::vector<int> V(allSystemNodes.begin(), allSystemNodes.end());
    int numV = static_cast<int>(V.size());
    std::map<int, int> vToLocal;
    for (int i = 0; i < numV; ++i) vToLocal[V[i]] = i;

    // Collect internal bonds in the fused system
    std::vector<std::pair<int, int>> E;
    std::vector<int> edgeBondOrder;
    for (const auto &gb : g.bonds) {
        if (allSystemNodes.count(gb.u) && allSystemNodes.count(gb.v)) {
            E.push_back({vToLocal[gb.u], vToLocal[gb.v]});
            edgeBondOrder.push_back(gb.order);
        }
    }

    // Determine double-bond capacity in the mancude assignment for each atom in V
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
            // Divalent heteroatoms (O, S, Se, Te) have valence 2, already satisfied by ring bonds
            capacity[i] = 0;
        } else if (hasExoDouble) {
            capacity[i] = 0;
        } else if (z == 6) {
            capacity[i] = 1;
        } else if (z == 7) {
            // Nitrogen: bridgehead has 3 ring single bonds (valence 3) -> capacity 0
            // Peripheral N with exocyclic single bond -> capacity 0
            // Peripheral N without exocyclic bond -> capacity 1
            int ringDegree = 0;
            for (const auto &e : E) {
                if (e.first == i || e.second == i) ringDegree++;
            }
            if (ringDegree >= 3 || hasExoSingle) capacity[i] = 0;
            else capacity[i] = 1;
        } else {
            capacity[i] = 1;
        }
    }

    // Candidate edges for double bonds in mancude system
    std::vector<int> candEdges;
    for (size_t ei = 0; ei < E.size(); ++ei) {
        int u = E[ei].first;
        int w = E[ei].second;
        if (capacity[u] >= 1 && capacity[w] >= 1) {
            candEdges.push_back(static_cast<int>(ei));
        }
    }

    // Enumerate noncumulative mancude double bond assignments (maximum matchings)
    std::vector<bool> matched(numV, false);
    std::vector<int> currentMatching;
    int maxMatchingSize = 0;
    std::vector<std::vector<int>> allMaxMatchings;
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
        if (static_cast<int>(currentMatching.size()) + (unmatchedCap1 / 2) < maxMatchingSize) {
            return;
        }

        int ei = candEdges[edgeIdx];
        int u = E[ei].first;
        int w = E[ei].second;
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

    // Any capacity-1 atom that is left unmatched in ALL maximum matchings is an indicated-H candidate
    if (maxMatchingSize > 0 && !allMaxMatchings.empty()) {
        std::set<int> unmatchedInAny;
        for (const auto &m : allMaxMatchings) {
            std::vector<bool> mMatched(numV, false);
            for (int ei : m) {
                mMatched[E[ei].first] = true;
                mMatched[E[ei].second] = true;
            }
            for (int i = 0; i < numV; ++i) {
                if (capacity[i] == 1 && !mMatched[i]) {
                    unmatchedInAny.insert(V[i]);
                }
            }
        }
        for (int node : unmatchedInAny) {
            result.indicatedHCandidates.push_back(node);
        }
    }

    // Compare actual bond pattern against mancude model to derive hydroNodes
    for (int i = 0; i < numV; ++i) {
        int v = V[i];
        int z = g.nodes[v].atomicNumber;
        if (z == 8 || z == 16 || z == 34 || z == 52) continue; // divalent heteroatoms never cited as hydro
        if (z == 7) {
            int ringDeg = 0;
            for (const auto &e : E) {
                if (e.first == i || e.second == i) ringDeg++;
            }
            if (ringDeg >= 3) continue; // trivalent bridgehead N already has valence 3 in mancude parent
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

        // Check internal ring bonds
        bool allRingBondsSingle = true;
        for (size_t ei = 0; ei < E.size(); ++ei) {
            if (E[ei].first == i || E[ei].second == i) {
                if (edgeBondOrder[ei] != 1) {
                    allRingBondsSingle = false;
                    break;
                }
            }
        }

        if (allRingBondsSingle) {
            result.hydroNodes.insert(v);
        }
    }

    result.success = true;
    return result;
}

std::vector<RingSystemNameResult> nameBranchingFusion(
    const Graph &g,
    int mol,
    const std::map<int, int> &indigoToGraphIdx,
    int ringCount,
    int freeValenceAtom,
    const std::vector<std::set<int>> *ringSubsetOverride,
    const std::vector<std::pair<int, QString>> &extraSubstituents,
    const FusedParentContext *parentCtx,
    bool omitPrefixInBaseName,
    std::set<int> *outHandledStereo,
    std::set<std::pair<int, int>> *outHandledBonds) {

    // --- Degree-3+ branching fusion mechanism ---
    // This function duplicates the ring-detection setup from the linear chain
    // mechanism (per this codebase's established preference for duplication over
    // new shared-state interfaces between independently-evolving mechanisms).
    
    // SSSR ring computation
    FusionGraphContext ctx(g, mol, ringSubsetOverride);
    const auto &sssrRings = ctx.sssrRings();
    bool allDisjoint = ctx.allDisjoint();

    if (!allDisjoint) {
        int N = sssrRings.size();
        std::vector<std::vector<int>> shared(N, std::vector<int>(N, 0));
        std::vector<std::vector<std::vector<int>>> sharedNodesPairs(N, std::vector<std::vector<int>>(N));
        for (int i = 0; i < N; ++i) {
            for (int j = i + 1; j < N; ++j) {
                for (int a : sssrRings[i]) {
                    if (sssrRings[j].count(a)) {
                        if (indigoToGraphIdx.count(a)) {
                            sharedNodesPairs[i][j].push_back(indigoToGraphIdx.at(a));
                            sharedNodesPairs[j][i].push_back(indigoToGraphIdx.at(a));
                        }
                    }
                }
                shared[i][j] = shared[j][i] = sharedNodesPairs[i][j].size();
            }
        }

        std::vector<int> degree(N, 0);
        bool validFusion = true;
        for (int i = 0; i < N; ++i) {
            for (int j = 0; j < N; ++j) {
                if (shared[i][j] == 2) degree[i]++;
                else if (shared[i][j] != 0) validFusion = false;
            }
        }

        int ends = 0, centers = 0;
        bool hasBranching = false;
        for (int i = 0; i < N; ++i) {
            if (degree[i] == 1) ends++;
            else if (degree[i] == 2) centers++;
            else if (degree[i] > 2) hasBranching = true;
        }

        // Reject peri-fused / cyclic ring-adjacency topologies: this mechanism builds
        // a BFS tree over ortho-fused components and cannot represent interior atoms
        // (shared by >=3 rings) or ring-adjacency cycles.
        if (validFusion && hasBranching) {
            std::map<int, int> atomRingMembership;
            int orthoEdgeDoubled = 0;
            for (int i = 0; i < N; ++i) {
                orthoEdgeDoubled += degree[i];
                for (int a : sssrRings[i]) {
                    if (++atomRingMembership[a] >= 3) {
                        validFusion = false;
                        break;
                    }
                }
                if (!validFusion) break;
            }
            if ((orthoEdgeDoubled / 2) >= N) {
                validFusion = false;
            }
        }

        if (validFusion && hasBranching) { // Branching case: valid ortho-fusion but at least one ring has degree > 2
            // Call detectFusedRingDirections to get proper orientation
            FusedRingSystemInput detectedInput = detectFusedRingDirections(mol, ringSubsetOverride);
            if (!detectedInput.interiorAtoms.empty()) {
                return {RingSystemNameResult{false, "Branching fusion: no match", "", {}}};
            }
            if (detectedInput.ringSizes.empty()) {
                // detectFusedRingDirections only handles 6-membered rings
                // Fall through to the standard rejection for non-6-membered systems
                return {RingSystemNameResult{false, "Fused, bridged, spiro, or multiple ring systems are not supported in Phase 2.", "", {}}};
            }
            
            // Convert ringAtoms from indigo indices to graph indices for consistency with g
            FusedRingSystemInput detectedInputGraph = detectedInput;
            for (auto &ring : detectedInputGraph.ringAtoms) {
                std::set<int> converted;
                for (int idx : ring) {
                    if (indigoToGraphIdx.count(idx)) {
                        converted.insert(indigoToGraphIdx.at(idx));
                    }
                }
                ring = converted;
            }
            // Same conversion for each ring's own directed cycle (used by
            // walkPeripheryClockwise to place atoms consistently with the
            // bondIndex/rotation convention -- must stay in the same index
            // space as ringAtoms/g).
            for (auto &cyc : detectedInputGraph.ringDirectedCycles) {
                for (int &idx : cyc) {
                    if (indigoToGraphIdx.count(idx)) idx = indigoToGraphIdx.at(idx);
                }
            }

            // Use the detected input which has proper directions
            FusedRingOrientationResult orientation = computePreferredOrientation(detectedInputGraph);
            if (!orientation.success) {
                return {RingSystemNameResult{false, orientation.error.c_str(), "", {}}};
            }
            
            int N_d = static_cast<int>(detectedInputGraph.ringAtoms.size());
            
            // Build nodesN, cyclesN, typesN, rHeteroN from detectedInputGraph
            std::vector<std::set<int>> nodesN_d(N_d);
            std::vector<std::vector<int>> cyclesN_d(N_d);
            std::vector<RingType> typesN_d(N_d, RingType::BENZENE);
            std::vector<std::vector<int>> rHeteroN_d(N_d);

                std::vector<std::set<int>> allMoleculeRings;
                if (mol >= 0) {
                    int sIter = indigoIterateSSSR(mol);
                    if (sIter >= 0) {
                        int subMol = 0;
                        while ((subMol = indigoNext(sIter)) != 0) {
                            std::set<int> rNodes;
                            int aIter = indigoIterateAtoms(subMol);
                            if (aIter >= 0) {
                                int aHandle = 0;
                                while ((aHandle = indigoNext(aIter)) != 0) {
                                    int idx = indigoIndex(aHandle);
                                    if (indigoToGraphIdx.count(idx)) {
                                        rNodes.insert(indigoToGraphIdx.at(idx));
                                    }
                                    indigoFree(aHandle);
                                }
                                indigoFree(aIter);
                            }
                            allMoleculeRings.push_back(rNodes);
                            indigoFree(subMol);
                        }
                        indigoFree(sIter);
                    }
                }
                if (allMoleculeRings.empty()) {
                    allMoleculeRings = nodesN_d;
                }

            
            for (int i = 0; i < N_d; ++i) {
                nodesN_d[i] = detectedInputGraph.ringAtoms[i];
            }
            
            for (int i = 0; i < N_d; ++i) {
                // Build cycle from ring atoms
                auto buildCycle = [&](const std::set<int> &rNodes) -> std::vector<int> {
                    int rSize = static_cast<int>(rNodes.size());
                    std::vector<int> cycle;
                    if (rNodes.empty()) return cycle;
                    int startNode = *rNodes.begin();
                    cycle.push_back(startNode);
                    int current = startNode;
                    int previous = -1;
                    for (int step = 1; step < rSize; ++step) {
                        int nextNode = -1;
                        for (int nei : g.nodes[current].neighbors) {
                            if (rNodes.count(nei) && nei != previous) {
                                if (step == rSize - 1) {
                                    bool connectedToStart = false;
                                    for (int startNei : g.nodes[nei].neighbors) {
                                        if (startNei == startNode) { connectedToStart = true; break; }
                                    }
                                    if (!connectedToStart) continue;
                                }
                                nextNode = nei;
                                break;
                            }
                        }
                        if (nextNode == -1) break;
                        previous = current;
                        current = nextNode;
                        cycle.push_back(current);
                    }
                    if (static_cast<int>(cycle.size()) != rSize) return {};
                    return cycle;
                };
                cyclesN_d[i] = buildCycle(nodesN_d[i]);
                
                // Classify ring type
                for (int n : nodesN_d[i]) {
                    if (g.nodes[n].atomicNumber != 6) {
                        rHeteroN_d[i].push_back(n);
                    }
                }
                
                // Compute fusion bonds for ring i
                std::vector<std::pair<int, int>> ringIFusionBonds;
                for (int j = 0; j < N_d; ++j) {
                    if (j == i) continue;
                    std::vector<int> shared;
                    for (int a : nodesN_d[i]) {
                        if (nodesN_d[j].count(a)) shared.push_back(a);
                    }
                    if (shared.size() == 2) {
                        ringIFusionBonds.push_back({shared[0], shared[1]});
                    }
                }

                // Use the same classification as linear chain
                if (cyclesN_d[i].size() == nodesN_d[i].size()) {
                    QString d1, d2;
                    bool classOk = classifyMonocyclicHeteroRing(g, rHeteroN_d[i], static_cast<int>(nodesN_d[i].size()), cyclesN_d[i], typesN_d[i], d1, d2, true, ringIFusionBonds);
                    if (!classOk && rHeteroN_d[i].empty()) {
                        int ringSize = static_cast<int>(nodesN_d[i].size());
                        bool allAromatic = true;
                        bool allSingle = true;
                        bool hasDouble = false;
                        bool hasTriple = false;
                        for (const auto &gb : g.bonds) {
                            if (nodesN_d[i].count(gb.u) && nodesN_d[i].count(gb.v)) {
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
                                typesN_d[i] = RingType::BENZENE;
                                classOk = true;
                            } else if (allSingle) {
                                typesN_d[i] = RingType::CYCLOALKANE;
                                classOk = true;
                            } else {
                                typesN_d[i] = RingType::CYCLOALKENE;
                                classOk = true;
                            }
                        }
                    }
                    if (!classOk) {
                        return {RingSystemNameResult{false, "Failed to classify ring type in branching system.", "", {}}};
                    }
                } else {
                    return {RingSystemNameResult{false, "Failed to build cycle for ring in branching system.", "", {}}};
                }
            }
            
            // Check all ring types are allowed. Non-6-membered rings
            // (CYCLOPENTADIENE/CYCLOHEPTATRIENE and the 5 single-heteroatom
            // 7-membered types) are deliberately excluded from the branching
            // mechanism -- out of scope per this plan's own spec (not worth
            // the engineering cost there), unlike the linear chain mechanism
            // above, which does support them.
            auto isAllowedType = [](RingType t) {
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
            };

            for (int i = 0; i < N_d; ++i) {
                if (!isAllowedType(typesN_d[i])) {
                    return {RingSystemNameResult{false, "Ring type not supported in branching system.", "", {}}};
                }
                // I5 fix: a GENERAL_HETEROCYCLE 6-ring with a sole O/S/Se/Te/Bi
                // heteroatom has no real Hantzsch-Widman name (P-22.2.2.1.1 --
                // the mandatory retained name "pyran" etc applies instead).
                if (typesN_d[i] == RingType::GENERAL_HETEROCYCLE &&
                    isOxineAzineExcluded(g, rHeteroN_d[i], static_cast<int>(nodesN_d[i].size()))) {
                    return {RingSystemNameResult{false, "Ring type not supported in branching system.", "", {}}};
                }
            }

            // Union all system nodes for whole-system saturation and substituent analysis
            std::set<int> allSystemNodesUnion;
            for (const auto &ringNodes : nodesN_d) {
                allSystemNodesUnion.insert(ringNodes.begin(), ringNodes.end());
            }

            // Phase 3: Model saturation across the whole branching fused ring system
            BranchingSaturationResult satModel = modelBranchingSystemSaturation(
                g, nodesN_d, allSystemNodesUnion, freeValenceAtom, parentCtx);

            if (!satModel.hydroNodes.empty()) {
                for (int i = 0; i < N_d; ++i) {
                    if (typesN_d[i] == RingType::CYCLOALKANE || typesN_d[i] == RingType::CYCLOALKENE) {
                        typesN_d[i] = RingType::BENZENE;
                    } else if (typesN_d[i] == RingType::PIPERIDINE) {
                        typesN_d[i] = RingType::PYRIDINE;
                    } else if (typesN_d[i] == RingType::PIPERAZINE) {
                        typesN_d[i] = RingType::PYRAZINE;
                    } else if (typesN_d[i] == RingType::PYRROLIDINE) {
                        typesN_d[i] = RingType::PYRROLE;
                    } else if (typesN_d[i] == RingType::TETRAHYDROFURAN) {
                        typesN_d[i] = RingType::FURAN;
                    } else if (typesN_d[i] == RingType::TETRAHYDROTHIOPHENE) {
                        typesN_d[i] = RingType::THIOPHENE;
                    } else if (typesN_d[i] == RingType::MORPHOLINE || typesN_d[i] == RingType::THIOMORPHOLINE ||
                               typesN_d[i] == RingType::GENERAL_HETEROCYCLE) {
                        RingType mancudeType;
                        QString mancudeNameRoot;
                        if (classifyMancudeFusionComponent(g, rHeteroN_d[i], static_cast<int>(nodesN_d[i].size()), cyclesN_d[i], mancudeType, mancudeNameRoot)) {
                            typesN_d[i] = mancudeType;
                        }
                    }
                }
            }

            // Cyclic thiophene sulfone/sulfoxide upgrade in branching fusion systems.
            for (int i = 0; i < N_d; ++i) {
                if (typesN_d[i] != RingType::TETRAHYDROTHIOPHENE || rHeteroN_d[i].size() != 1) continue;
                const int sNode = rHeteroN_d[i][0];
                if (g.nodes[sNode].atomicNumber != 16) continue;
                bool hasExoDblO = false;
                for (size_t k = 0; k < g.nodes[sNode].neighbors.size(); ++k) {
                    int nei = g.nodes[sNode].neighbors[k];
                    if (!nodesN_d[i].count(nei) && g.nodes[sNode].bondOrders[k] == 2 &&
                        g.nodes[nei].atomicNumber == 8 && g.nodes[nei].neighbors.size() == 1) {
                        hasExoDblO = true;
                        break;
                    }
                }
                if (!hasExoDblO) continue;
                bool allCarbonsUnsat = true;
                for (int u : nodesN_d[i]) {
                    if (g.nodes[u].atomicNumber != 6) continue;
                    bool hasUnsatRingBond = false;
                    for (size_t k = 0; k < g.nodes[u].neighbors.size(); ++k) {
                        int v = g.nodes[u].neighbors[k];
                        if (nodesN_d[i].count(v) && (g.nodes[u].bondOrders[k] == 2 || g.nodes[u].bondOrders[k] == 4)) {
                            hasUnsatRingBond = true;
                            break;
                        }
                    }
                    if (!hasUnsatRingBond) { allCarbonsUnsat = false; break; }
                }
                if (allCarbonsUnsat) typesN_d[i] = RingType::THIOPHENE;
            }

            // Retained-name-collision guard (P-25.1 mandatory retained PINs): an
            // all-carbocyclic branching topology can collide with a Blue Book name that
            // has its own special numbering, rather than being named systematically.
            // Heterocyclic branching systems can never collide with an all-carbocyclic
            // retained name and proceed through the normal path below unaffected.
            //
            // This guard must not fire when the ring system carries any exocyclic
            // substituent, nor when any ring has saturation (satModel.hydroNodes non-empty):
            // triphenylene is a fully mancude name.
            bool hasAnyExocyclicSubstituent = false;
            for (int node : allSystemNodesUnion) {
                for (int nei : g.nodes[node].neighbors) {
                    if (!allSystemNodesUnion.count(nei) && g.nodes[nei].atomicNumber != 1 && node != freeValenceAtom) {
                        hasAnyExocyclicSubstituent = true;
                        break;
                    }
                }
                if (hasAnyExocyclicSubstituent) break;
            }

            if (!hasAnyExocyclicSubstituent && satModel.hydroNodes.empty()) {
                bool allBenzeneBranching = true;
                for (int i = 0; i < N_d; ++i) {
                    if (typesN_d[i] != RingType::BENZENE) { allBenzeneBranching = false; break; }
                }
                if (allBenzeneBranching) {
                    std::vector<int> ringDegree(N_d, 0);
                    for (const auto &f : detectedInputGraph.fusions) {
                        ringDegree[f.ring1]++;
                        ringDegree[f.ring2]++;
                    }
                    int degree3Count = 0, degree1Count = 0;
                    for (int i = 0; i < N_d; ++i) {
                        if (ringDegree[i] == 3) degree3Count++;
                        else if (ringDegree[i] == 1) degree1Count++;
                    }
                    // Triphenylene: one central benzo ring fused to exactly 3 other benzo
                    // rings (each a degree-1 leaf) on alternating sides.
                    if (N_d == 4 && degree3Count == 1 && degree1Count == 3) {
                        return {RingSystemNameResult{true, "", "triphenylene", {}}};
                    }
                    return {RingSystemNameResult{false, "This all-carbocyclic branching ring system may require a retained name not yet recognized by this mechanism.", "", {}}};
                }
            }

            // Check for substituents on any ring atom - classify and collect
            std::vector<std::pair<int, QString>> collectedSubstituents;
            bool hasUnsupportedSubstituent = false;
            std::map<int, QChar> branchingStereo;
            std::map<std::pair<int, int>, QChar> branchingBondStereo;
            std::set<int> branchingHandledStereo;
            std::set<std::pair<int, int>> branchingHandledBonds;
            computeStereoMapsForFused(mol, g, indigoToGraphIdx, allSystemNodesUnion, branchingStereo, branchingBondStereo);
            std::set<int> scannedNodesBranching;
            // Wave 3 Part 2: ring atoms bearing the principal characteristic
            // group suffix, per the caller's FusedParentContext.
            std::set<int> principalRingAtomsSet;
            if (parentCtx) {
                principalRingAtomsSet.insert(parentCtx->principalRingAtoms.begin(),
                                              parentCtx->principalRingAtoms.end());
            }

            for (int i = 0; i < N_d; ++i) {
                for (int node : nodesN_d[i]) {
                    // A bridgehead atom belongs to more than one ring's nodesN_d[i] set;
                    // scan its exocyclic neighbors only once.
                    if (!scannedNodesBranching.insert(node).second) continue;
                    const GraphNode &n = g.nodes[node];
                    for (size_t j = 0; j < n.neighbors.size(); ++j) {
                        int nei = n.neighbors[j];
                        if (!allSystemNodesUnion.count(nei) && g.nodes[nei].atomicNumber != 1) {
                            // Skip the free valence atom's own exocyclic bond (it's the attachment point, not a substituent)
                            if (node == freeValenceAtom) continue;
                            if (parentCtx && parentCtx->handledExocyclicNeighbors.count(nei)) continue;
                            QString subName = iupacNameFusedRingSubstituent(g, node, nei, allSystemNodesUnion, allMoleculeRings, mol,
                                                                       (parentCtx != nullptr || freeValenceAtom != -1),
                                                                       branchingStereo, &branchingHandledStereo,
                                                                       branchingBondStereo, &branchingHandledBonds);
                            if (subName.isEmpty()) {
                                hasUnsupportedSubstituent = true;
                            } else {
                                collectedSubstituents.push_back({node, subName});
                            }
                        }
                    }
                }
            }
            if (hasUnsupportedSubstituent) {
                return {RingSystemNameResult{false, "Substituents on branching fused ring systems are not yet supported.", "", {}}};
            }

            // Inject any caller-supplied extra substituents
            for (const auto &es : extraSubstituents) collectedSubstituents.push_back(es);

            std::set<int> substituentBearingNodes;
            for (const auto &sub : collectedSubstituents) {
                substituentBearingNodes.insert(sub.first);
            }

            bool hasSaturatedNonSixBranch = false;
            if (!satModel.hydroNodes.empty()) {
                for (int rSz : detectedInputGraph.ringSizes) {
                    if (rSz != 6) { hasSaturatedNonSixBranch = true; break; }
                }
            }

            // STEP 2: Jointly evaluate all candidate parent rings and tied peripheral numberings
            std::vector<std::map<int, QString>> tiedPeriphMaps;
            std::map<int, QString> periphNumInitial = computePeripheralNumberingGeneral(
                g, detectedInputGraph, substituentBearingNodes, satModel.hydroNodes, &tiedPeriphMaps, hasSaturatedNonSixBranch, principalRingAtomsSet);
            if (periphNumInitial.empty()) {
                return {RingSystemNameResult{false, "Failed to compute peripheral numbering for branching system.", "", {}}};
            }
            if (tiedPeriphMaps.empty()) {
                tiedPeriphMaps.push_back(periphNumInitial);
            }

            std::map<int, QString> periphNum = periphNumInitial;

            // Find all rings tied for highest seniority
            std::vector<int> seniorRings;
            int bestSeniorityIdx = 0;
            for (int i = 1; i < N_d; ++i) {
                int cmp = compareRingSeniority(g, nodesN_d[bestSeniorityIdx], nodesN_d[i]);
                if (cmp < 0) {
                    bestSeniorityIdx = i;
                }
            }
            for (int i = 0; i < N_d; ++i) {
                if (compareRingSeniority(g, nodesN_d[bestSeniorityIdx], nodesN_d[i]) == 0) {
                    seniorRings.push_back(i);
                }
            }

            auto locantLess = [](const QString &a, const QString &b) {
                int numA = 0, numB = 0;
                int i = 0, j = 0;
                while (i < a.size() && a[i].isDigit()) { numA = numA * 10 + a[i].digitValue(); i++; }
                while (j < b.size() && b[j].isDigit()) { numB = numB * 10 + b[j].digitValue(); j++; }
                if (numA != numB) return numA < numB;
                return a.mid(i) < b.mid(j);
            };

            auto minLocantInRing = [&](int rIdx, const std::map<int, QString> &pMap) -> QString {
                QString minLoc;
                for (int node : detectedInputGraph.ringAtoms[rIdx]) {
                    auto it = pMap.find(node);
                    if (it != pMap.end()) {
                        bool isPureDigit = true;
                        for (QChar c : it->second) {
                            if (!c.isDigit()) { isPureDigit = false; break; }
                        }
                        if (isPureDigit) {
                            if (minLoc.isEmpty() || locantLess(it->second, minLoc)) {
                                minLoc = it->second;
                            }
                        }
                    }
                }
                return minLoc;
            };

            int parentRing = seniorRings[0];
            QString bestMinLoc = minLocantInRing(parentRing, periphNum);
            for (size_t i = 1; i < seniorRings.size(); ++i) {
                int cand = seniorRings[i];
                QString candMinLoc = minLocantInRing(cand, periphNum);
                if (!candMinLoc.isEmpty() && (bestMinLoc.isEmpty() || locantLess(candMinLoc, bestMinLoc))) {
                    bestMinLoc = candMinLoc;
                    parentRing = cand;
                }
            }
            
            // Build adjacency from detectedInputGraph.fusions
            std::vector<std::vector<int>> fusionAdj(N_d);
            for (const auto &f : detectedInputGraph.fusions) {
                fusionAdj[f.ring1].push_back(f.ring2);
                fusionAdj[f.ring2].push_back(f.ring1);
            }
            
            // Helper functions
            auto getBaseName = [](RingType t) -> QString { return getBaseNameShared(t); };
            
            // Get side letter from numeric locants
            auto getSideLetter = [](int loc1, int loc2) -> char {
                // Normalize: ensure loc1 < loc2
                if (loc1 > loc2) std::swap(loc1, loc2);
                // Side letters for 6-membered rings: a=1-2, b=2-3, c=3-4, d=4-5, e=5-6, f=6-1
                if (loc1 == 1 && loc2 == 2) return 'a';
                if (loc1 == 2 && loc2 == 3) return 'b';
                if (loc1 == 3 && loc2 == 4) return 'c';
                if (loc1 == 4 && loc2 == 5) return 'd';
                if (loc1 == 5 && loc2 == 6) return 'e';
                if (loc1 == 6 && loc2 == 1) return 'f';
                return '?';
            };
            
            // Get side letter from a pair of locant strings
            auto getSideLetterFromLocants = [&getSideLetter](const QString& loc1, const QString& loc2) -> char {
                // Peripheral numbering for fusion atoms can have letter suffixes like "12a", "8b", etc.
                // The numeric part is the base locant, the letter is a suffix for fusion atoms.
                // We need to extract just the numeric part and use it with getSideLetter.
                
                // Extract numeric part from loc1 (strip trailing letters)
                QString num1;
                for (QChar c : loc1) {
                    if (c.isDigit()) {
                        num1 += c;
                    } else {
                        break; // Stop at first non-digit
                    }
                }
                
                // Extract numeric part from loc2
                QString num2;
                for (QChar c : loc2) {
                    if (c.isDigit()) {
                        num2 += c;
                    } else {
                        break;
                    }
                }
                
                if (num1.isEmpty() || num2.isEmpty()) {
                    return '?';
                }
                
                bool ok1 = false, ok2 = false;
                int n1 = num1.toInt(&ok1);
                int n2 = num2.toInt(&ok2);
                if (!ok1 || !ok2) return '?';
                return getSideLetter(n1, n2);
            };
            
            // Collect all fusion atom pairs between rings
            std::map<std::pair<int, int>, std::vector<int>> fusionAtomsMap;
            for (int i = 0; i < N; ++i) {
                for (int j = i + 1; j < N; ++j) {
                    if (shared[i][j] == 2) {
                        fusionAtomsMap[{i, j}] = sharedNodesPairs[i][j];
                        fusionAtomsMap[{j, i}] = sharedNodesPairs[i][j];
                    }
                }
            }
            
            // REPLACE WITH REAL GENERAL ALGORITHM
            // Walk the fusion tree from parent and build name components
            
            // Get fusion prefix for a ring type (reusing existing linear-chain logic)
            auto getFusionPrefix = [](RingType t) -> QString { return getFusionPrefixShared(t); };
            
            // Check if a ring type is a plain symmetric monocyclic hydrocarbon (P-25.3.8.1: locants omitted)
            auto isPlainSymmetricHydrocarbon = [](RingType t) -> bool {
                return t == RingType::BENZENE;
            };
            
            // Get the base name for parent ring. getBaseName (this mechanism's
            // own local lambda, separate from the chain mechanism's hwNameRoot-
            // based approach) has no case for GENERAL_HETEROCYCLE since its real
            // name depends on this specific ring's own heteroatom composition --
            // build it directly from this ring's own cycle/heteroatom list,
            // same as the base (unmodified) case needs no fusion-prefix transform.
            QString parentBaseName = (typesN_d[parentRing] == RingType::GENERAL_HETEROCYCLE)
                ? buildCanonicalGeneralHeterocycleName(g, cyclesN_d[parentRing], rHeteroN_d[parentRing])
                : getBaseName(typesN_d[parentRing]);
            if (parentBaseName.isEmpty()) {
                return {RingSystemNameResult{false, "Parent ring type not supported for branching system.", "", {}}};
            }
            
            // Build the attached component tree and collect name fragments
            // For each ring in the system (except parent), determine its relationship to parent
            
            // First, build a proper tree structure with parent at root
            // We need to identify which rings are attached to which
            // For now, handle the case where we have a parent and direct attached components
            
            // Separate rings into levels: first-order (attached to parent), second-order (attached to first-order), etc.
            std::vector<std::vector<int>> levels;
            levels.push_back({parentRing}); // Level 0: parent
            
            // BFS from parent to identify levels
            std::vector<int> ringLevel(N_d, -1); // -1 = unassigned
            ringLevel[parentRing] = 0;
            std::vector<std::vector<int>> children(N_d); // children[i] = rings directly fused to i that are further from parent
            
            // Build tree: parent first, then its neighbors, then their neighbors
            std::queue<int> q;
            q.push(parentRing);
            
            while (!q.empty()) {
                int current = q.front();
                q.pop();
                
                for (int neighbor : fusionAdj[current]) {
                    if (ringLevel[neighbor] == -1) {
                        ringLevel[neighbor] = ringLevel[current] + 1;
                        children[current].push_back(neighbor);
                        q.push(neighbor);
                        
                        // Ensure we have enough levels
                        if (ringLevel[neighbor] >= static_cast<int>(levels.size())) {
                            levels.push_back({});
                        }
                        levels[ringLevel[neighbor]].push_back(neighbor);
                    }
                }
            }
            
            // Now process from outermost level inward (P-25.3.1.2: attached components are cited in order)
            // For branching systems with multiple levels, we need to handle this carefully
            
            // For now, implement support for first-order and second-order attached components
            // Third-order and beyond: reject with honest message
            int maxLevel = 0;
            for (int i = 0; i < N_d; ++i) {
                if (ringLevel[i] > maxLevel) {
                    maxLevel = ringLevel[i];
                }
            }
            
            if (maxLevel > 2) {
                return {RingSystemNameResult{false, "Branching fused ring systems with more than 2 levels of attachment are not yet supported.", "", {}}};
            }
            
            // Collect name components at each level
            // We'll build strings for each level, then combine them
            // Per P-25.3.1.2.3: components at same level are grouped together
            
            struct AttachedComponent {
                QString prefix;  // display text, e.g., "benzo", "pyrido", "[1,2,3]triazolo"
                QString sortKey; // citation-order key per P-25.3.4.2.3: alphabetical by the
                                 // prefix WORD itself, ignoring any bracketed/locant-prefixed
                                 // run in front of it -- grouping+ordering below uses this, not
                                 // `prefix` directly, since a GENERAL_HETEROCYCLE prefix can
                                 // start with "[", which would sort before every letter-led prefix in plain QString
                                 // comparison, same class of bug the chain mechanism's own Block::sortKey fixes).
                QString locant;  // e.g., "[b]", "[c,e]" for multiple
                bool locantOmittable; // true for plain symmetric monocyclic hydrocarbons
                RingType ringType;
            };
            
            std::vector<std::vector<AttachedComponent>> levelComponents(maxLevel + 1);

            if (hasSaturatedNonSixBranch) {
                auto buildRingNumberingCands = [&](int rIdx) -> std::vector<std::vector<int>> {
                    std::vector<std::vector<int>> cands;
                    RingType rt = typesN_d[rIdx];
                    const auto &rHet = rHeteroN_d[rIdx];
                    const auto &rCyc = cyclesN_d[rIdx];
                    int rSize = static_cast<int>(rCyc.size());
                    if (rHet.size() == 1) {
                        int hIdx = -1;
                        for (int i = 0; i < rSize; ++i) {
                            if (rCyc[i] == rHet[0]) { hIdx = i; break; }
                        }
                        if (hIdx != -1) {
                            std::vector<int> fwd(rSize), bwd(rSize);
                            for (int i = 0; i < rSize; ++i) {
                                fwd[i] = rCyc[(hIdx + i) % rSize];
                                bwd[i] = rCyc[(hIdx - i + rSize) % rSize];
                            }
                            cands.push_back(fwd);
                            cands.push_back(bwd);
                        }
                    } else if (rHet.size() == 2 && (rt == RingType::PYRAZINE || rt == RingType::PYRIMIDINE || rt == RingType::PYRIDAZINE)) {
                        int n1 = rHet[0], n2 = rHet[1];
                        int idx1 = -1, idx2 = -1;
                        for (int i = 0; i < rSize; ++i) {
                            if (rCyc[i] == n1) idx1 = i;
                            if (rCyc[i] == n2) idx2 = i;
                        }
                        if (idx1 != -1 && idx2 != -1) {
                            int reqIdx = (rt == RingType::PYRIDAZINE) ? 1 : ((rt == RingType::PYRIMIDINE) ? 2 : 3);
                            for (int st : {idx1, idx2}) {
                                int other = (st == idx1) ? n2 : n1;
                                std::vector<int> fwd(rSize), bwd(rSize);
                                for (int i = 0; i < rSize; ++i) {
                                    fwd[i] = rCyc[(st + i) % rSize];
                                    bwd[i] = rCyc[(st - i + rSize) % rSize];
                                }
                                if (fwd[reqIdx] == other) cands.push_back(fwd);
                                if (bwd[reqIdx] == other) cands.push_back(bwd);
                            }
                        }
                    } else if (!rHet.empty()) {
                        int minRank = 99;
                        for (int n : rHet) minRank = std::min(minRank, hwSeniorityRank(g.nodes[n].atomicNumber));
                        std::vector<int> bestSet;
                        for (int st = 0; st < rSize; ++st) {
                            if (hwSeniorityRank(g.nodes[rCyc[st]].atomicNumber) != minRank) continue;
                            for (int dir = 0; dir < 2; ++dir) {
                                std::vector<int> cand(rSize), locs;
                                for (int i = 0; i < rSize; ++i) {
                                    int pos = (dir == 0) ? (st + i) % rSize : (st - i + rSize) % rSize;
                                    cand[i] = rCyc[pos];
                                    if (g.nodes[cand[i]].atomicNumber != 6) locs.push_back(i + 1);
                                }
                                if (bestSet.empty() || locs < bestSet) { bestSet = locs; cands = {cand}; }
                                else if (locs == bestSet) cands.push_back(cand);
                            }
                        }
                    } else {
                        cands.push_back(rCyc);
                        std::vector<int> rev = rCyc;
                        std::reverse(rev.begin(), rev.end());
                        cands.push_back(rev);
                    }
                    return cands;
                };

                auto getSharedAtomsBetween = [&](int rA, int rB) -> std::vector<int> {
                    std::vector<int> shared;
                    for (int a : detectedInputGraph.ringAtoms[rA]) {
                        if (detectedInputGraph.ringAtoms[rB].count(a)) shared.push_back(a);
                    }
                    return shared;
                };

                struct BranchCompScore {
                    std::vector<char> parentLettersSet;
                    std::vector<char> parentLettersCit;
                    std::vector<int> lvl1LocsSet;
                    std::vector<int> lvl2HostLocsSet;
                    std::vector<int> lvl1LocsCit;
                    std::vector<std::vector<AttachedComponent>> comps;
                    bool operator<(const BranchCompScore &o) const {
                        if (parentLettersSet != o.parentLettersSet) return parentLettersSet < o.parentLettersSet;
                        if (parentLettersCit != o.parentLettersCit) return parentLettersCit < o.parentLettersCit;
                        if (lvl1LocsSet != o.lvl1LocsSet) return lvl1LocsSet < o.lvl1LocsSet;
                        if (lvl2HostLocsSet != o.lvl2HostLocsSet) return lvl2HostLocsSet < o.lvl2HostLocsSet;
                        return lvl1LocsCit < o.lvl1LocsCit;
                    }
                };

                bool haveBestScore = false;
                BranchCompScore bestBranchScore;
                for (const auto &pCyc : buildRingNumberingCands(parentRing)) {
                    int pSize = static_cast<int>(pCyc.size());
                    BranchCompScore curScore;
                    curScore.comps.resize(maxLevel + 1);
                    bool okCand = true;

                    for (int r1 : levels[1]) {
                        std::vector<int> fa = getSharedAtomsBetween(r1, parentRing);
                        if (fa.size() != 2) { okCand = false; break; }
                        int idx0 = -1, idx1 = -1;
                        for (int i = 0; i < pSize; ++i) {
                            if (pCyc[i] == fa[0]) idx0 = i;
                            if (pCyc[i] == fa[1]) idx1 = i;
                        }
                        if (idx0 == -1 || idx1 == -1) { okCand = false; break; }
                        int pStartAtom = -1, pEndAtom = -1;
                        char sideLetter = '?';
                        if ((idx0 + 1) % pSize == idx1) {
                            pStartAtom = fa[0]; pEndAtom = fa[1]; sideLetter = static_cast<char>('a' + idx0);
                        } else if ((idx1 + 1) % pSize == idx0) {
                            pStartAtom = fa[1]; pEndAtom = fa[0]; sideLetter = static_cast<char>('a' + idx1);
                        } else {
                            okCand = false; break;
                        }

                        RingType rt1 = typesN_d[r1];
                        QString pfx1, sk1;
                        if (rt1 == RingType::GENERAL_HETEROCYCLE) {
                            QString bareName = buildCanonicalGeneralHeterocycleName(g, cyclesN_d[r1], rHeteroN_d[r1]);
                            pfx1 = toFusionPrefixBracketed(bareName);
                            sk1 = alphabetizationKey(toFusionPrefix(bareName));
                        } else {
                            pfx1 = getFusionPrefix(rt1);
                            sk1 = alphabetizationKey(pfx1);
                        }
                        if (pfx1.isEmpty()) { okCand = false; break; }
                        bool omittable1 = isPlainSymmetricHydrocarbon(rt1);

                        auto r1Cands = buildRingNumberingCands(r1);
                        bool haveBestR1 = false;
                        std::tuple<std::vector<int>, std::vector<int>, std::pair<int, int>> bestR1Key;
                        int bestUL1 = -1, bestUL2 = -1;
                        std::vector<int> bestR1Cyc;
                        for (const auto &r1Cyc : r1Cands) {
                            int uL1 = -1, uL2 = -1;
                            for (int i = 0; i < static_cast<int>(r1Cyc.size()); ++i) {
                                if (r1Cyc[i] == pStartAtom) uL1 = i + 1;
                                if (r1Cyc[i] == pEndAtom) uL2 = i + 1;
                            }
                            if (uL1 == -1 || uL2 == -1) continue;
                            std::vector<int> lvl1Pair = {std::min(uL1, uL2), std::max(uL1, uL2)};
                            std::vector<int> lvl2HostLocs;
                            bool r2Ok = true;
                            for (int r2 : children[r1]) {
                                std::vector<int> fa2 = getSharedAtomsBetween(r2, r1);
                                if (fa2.size() != 2) { r2Ok = false; break; }
                                int h0 = -1, h1 = -1;
                                for (int i = 0; i < static_cast<int>(r1Cyc.size()); ++i) {
                                    if (r1Cyc[i] == fa2[0]) h0 = i + 1;
                                    if (r1Cyc[i] == fa2[1]) h1 = i + 1;
                                }
                                if (h0 == -1 || h1 == -1) { r2Ok = false; break; }
                                lvl2HostLocs.push_back(h0);
                                lvl2HostLocs.push_back(h1);
                            }
                            if (!r2Ok) continue;
                            std::sort(lvl2HostLocs.begin(), lvl2HostLocs.end());
                            std::tuple<std::vector<int>, std::vector<int>, std::pair<int, int>> key = omittable1
                                ? std::make_tuple(std::vector<int>{}, lvl2HostLocs, std::make_pair(0, 0))
                                : std::make_tuple(lvl1Pair, lvl2HostLocs, std::make_pair(uL1, uL2));
                            if (!haveBestR1 || key < bestR1Key) {
                                haveBestR1 = true;
                                bestR1Key = key;
                                bestUL1 = uL1;
                                bestUL2 = uL2;
                                bestR1Cyc = r1Cyc;
                            }
                        }
                        if (!haveBestR1) { okCand = false; break; }

                        QString loc1Str = omittable1
                            ? QString("[%1]").arg(sideLetter)
                            : QString("[%1,%2-%3]").arg(bestUL1).arg(bestUL2).arg(sideLetter);
                        curScore.parentLettersCit.push_back(sideLetter);
                        if (!omittable1) {
                            curScore.lvl1LocsSet.push_back(bestUL1);
                            curScore.lvl1LocsSet.push_back(bestUL2);
                            curScore.lvl1LocsCit.push_back(bestUL1);
                            curScore.lvl1LocsCit.push_back(bestUL2);
                        }
                        curScore.comps[1].push_back({pfx1, sk1, loc1Str, omittable1, rt1});

                        for (int r2 : children[r1]) {
                            std::vector<int> fa2 = getSharedAtomsBetween(r2, r1);
                            RingType rt2 = typesN_d[r2];
                            bool isSupportedLevel2 = (rt2 == RingType::BENZENE || rt2 == RingType::PYRIDINE ||
                                                      rt2 == RingType::PYRAZINE || rt2 == RingType::PYRIMIDINE ||
                                                      rt2 == RingType::PYRIDAZINE || rt2 == RingType::PYRAN ||
                                                      rt2 == RingType::THIOPYRAN || rt2 == RingType::GENERAL_HETEROCYCLE);
                            if (!isSupportedLevel2 || !isPlainSymmetricHydrocarbon(rt2)) {
                                return {RingSystemNameResult{false, QString("Fusion of a non-hydrocarbon component to another attached component (level 2) is not yet supported.").toStdString().c_str(), "", {}}};
                            }
                            int h0 = -1, h1 = -1;
                            for (int i = 0; i < static_cast<int>(bestR1Cyc.size()); ++i) {
                                if (bestR1Cyc[i] == fa2[0]) h0 = i + 1;
                                if (bestR1Cyc[i] == fa2[1]) h1 = i + 1;
                            }
                            if (h0 == -1 || h1 == -1) { okCand = false; break; }
                            if (h1 < h0) std::swap(h0, h1);
                            curScore.lvl2HostLocsSet.push_back(h0);
                            curScore.lvl2HostLocsSet.push_back(h1);
                            QString pfx2 = getFusionPrefix(rt2);
                            curScore.comps[2].push_back({pfx2, alphabetizationKey(pfx2), QString("[%1,%2]").arg(h0).arg(h1), true, rt2});
                        }
                        if (!okCand) break;
                    }
                    if (!okCand) continue;
                    curScore.parentLettersSet = curScore.parentLettersCit;
                    std::sort(curScore.parentLettersSet.begin(), curScore.parentLettersSet.end());
                    std::sort(curScore.lvl1LocsSet.begin(), curScore.lvl1LocsSet.end());
                    std::sort(curScore.lvl2HostLocsSet.begin(), curScore.lvl2HostLocsSet.end());
                    if (!haveBestScore || curScore < bestBranchScore) {
                        haveBestScore = true;
                        bestBranchScore = curScore;
                    }
                }
                if (haveBestScore) {
                    levelComponents = std::move(bestBranchScore.comps);
                } else {
                    return {RingSystemNameResult{false, "Failed to compute fusion descriptors for non-6-membered branching system.", "", {}}};
                }
            } else {
            // Existing all-6-membered branching fusion descriptor path (preserved untouched)
            // Process from outer levels inward
            for (int level = maxLevel; level >= 1; --level) {
                for (int ringIdx : levels[level]) {
                    // Get fusion atoms between this ring and its parent in the tree
                    int treeParent = -1;
                    for (int potentialParent : fusionAdj[ringIdx]) {
                        if (ringLevel[potentialParent] == level - 1) {
                            treeParent = potentialParent;
                            break;
                        }
                    }
                    
                    if (treeParent == -1) {
                        continue; // Shouldn't happen if tree is built correctly
                    }
                    
                    // Find fusion atoms between ringIdx and treeParent
                    std::vector<int> fusionAtoms;
                    for (const auto &f : detectedInputGraph.fusions) {
                        if ((f.ring1 == ringIdx && f.ring2 == treeParent) ||
                            (f.ring1 == treeParent && f.ring2 == ringIdx)) {
                            // Get the shared atoms (using graph indices from detectedInputGraph)
                            for (int a : detectedInputGraph.ringAtoms[ringIdx]) {
                                if (detectedInputGraph.ringAtoms[treeParent].count(a)) {
                                    fusionAtoms.push_back(a);
                                }
                            }
                            break;
                        }
                    }
                    
                    if (fusionAtoms.size() != 2) {
                        // Expected 2 fusion atoms for ortho-fused rings
                        continue;
                    }
                    
                    // Get peripheral locants for these fusion atoms
                    QString loc1 = periphNum.count(fusionAtoms[0]) ? periphNum.at(fusionAtoms[0]) : "";
                    QString loc2 = periphNum.count(fusionAtoms[1]) ? periphNum.at(fusionAtoms[1]) : "";

                    // Determine side letter
                    // The peripheral numbering gives global locants. We need ring-local positions.
                    // For a 6-membered ring, we need to determine which two positions (in the ring's local numbering)
                    // the fusion atoms are at, then determine the bond between them.

                    // P-25.3.1.3 / P-25.3.8.1-2: a letter side descriptor (a,b,c...) is only
                    // meaningful for fusion directly to the actual PARENT component -- the
                    // parent alone has a fixed, conventional numbering that letters refer to.
                    // Fusion of a component to any OTHER attached component (second-order or
                    // higher) instead cites numeric peripheral locants of the host ring being
                    // fused into (P-25.3.8.2 example: cyclopenta[4,5]pyrrolo[2,3-c]pyridine --
                    // "[4,5]" are pyrrolo's own numbers, not a letter).
                    bool fusedToTrueParent = (treeParent == parentRing);

                    char sideLetter = '?';
                    if (fusedToTrueParent) {
                        // buildCycle starts at an arbitrary atom (lowest raw index) and an
                        // arbitrary direction, neither tied to the parent's own conventional
                        // numbering. The parent's real numbering fixes a heteroatom at position 1
                        // (e.g. pyridine's N); rotate a local copy of its cycle to match. Winding
                        // direction is still free (a symmetric ring like pyridine has no reason to
                        // prefer one), so try both and keep whichever gives the LOWER side letter
                        // (lowest-locants convention) -- this is what makes "b" (locants 2,3), not
                        // its mirror-equivalent "e" (locants 5,6), come out for a fusion bond one
                        // step from N, matching quinoline's own confirmed C2-C3 precedent.
                        auto letterForCycle = [&](const std::vector<int> &cyc) -> char {
                            int pos0 = -1, pos1 = -1;
                            for (int i = 0; i < static_cast<int>(cyc.size()); ++i) {
                                if (cyc[i] == fusionAtoms[0]) pos0 = i;
                                if (cyc[i] == fusionAtoms[1]) pos1 = i;
                            }
                            if (pos0 == -1 || pos1 == -1) return '?';
                            int p0 = pos0, p1 = pos1;
                            if (p0 > p1) std::swap(p0, p1);
                            int diff = p1 - p0;
                            if (diff == 1) {
                                return getSideLetter(p0 + 1, p1 + 1);
                            } else if (diff == static_cast<int>(cyc.size()) - 1) {
                                return getSideLetter(static_cast<int>(cyc.size()), 1);
                            }
                            return '?';
                        };

                        std::vector<std::vector<int>> parentCands;
                        RingType pt = typesN_d[treeParent];
                        const auto &pHetero = rHeteroN_d[treeParent];
                        int pSize = static_cast<int>(cyclesN_d[treeParent].size());
                        const auto &pCycle = cyclesN_d[treeParent];

                        if (pHetero.size() == 1) {
                            int hNode = pHetero[0];
                            int hIdx = -1;
                            for (int i = 0; i < pSize; ++i) {
                                if (pCycle[i] == hNode) { hIdx = i; break; }
                            }
                            if (hIdx != -1) {
                                std::vector<int> fwd(pSize), bwd(pSize);
                                for (int i = 0; i < pSize; ++i) {
                                    fwd[i] = pCycle[(hIdx + i) % pSize];
                                    bwd[i] = pCycle[(hIdx - i + pSize) % pSize];
                                }
                                parentCands.push_back(fwd);
                                parentCands.push_back(bwd);
                            }
                        } else if (pHetero.size() == 2 && (pt == RingType::PYRAZINE || pt == RingType::PYRIMIDINE || pt == RingType::PYRIDAZINE)) {
                            int n1 = pHetero[0];
                            int n2 = pHetero[1];
                            int idx1 = -1, idx2 = -1;
                            for (int i = 0; i < pSize; ++i) {
                                if (pCycle[i] == n1) idx1 = i;
                                if (pCycle[i] == n2) idx2 = i;
                            }
                            if (idx1 != -1 && idx2 != -1) {
                                int reqOtherIdx = (pt == RingType::PYRIDAZINE) ? 1 : ((pt == RingType::PYRIMIDINE) ? 2 : 3);
                                std::vector<int> fwd1(pSize), bwd1(pSize);
                                for (int i = 0; i < pSize; ++i) {
                                    fwd1[i] = pCycle[(idx1 + i) % pSize];
                                    bwd1[i] = pCycle[(idx1 - i + pSize) % pSize];
                                }
                                if (fwd1[reqOtherIdx] == n2) parentCands.push_back(fwd1);
                                if (bwd1[reqOtherIdx] == n2) parentCands.push_back(bwd1);

                                std::vector<int> fwd2(pSize), bwd2(pSize);
                                for (int i = 0; i < pSize; ++i) {
                                    fwd2[i] = pCycle[(idx2 + i) % pSize];
                                    bwd2[i] = pCycle[(idx2 - i + pSize) % pSize];
                                }
                                if (fwd2[reqOtherIdx] == n1) parentCands.push_back(fwd2);
                                if (bwd2[reqOtherIdx] == n1) parentCands.push_back(bwd2);
                            }
                        } else {
                            parentCands.push_back(pCycle);
                            std::vector<int> rev = pCycle;
                            std::reverse(rev.begin(), rev.end());
                            parentCands.push_back(rev);
                        }

                        for (const auto &cand : parentCands) {
                            char letter = letterForCycle(cand);
                            if (letter != '?') {
                                if (sideLetter == '?' || letter < sideLetter) {
                                    sideLetter = letter;
                                }
                            }
                        }
                        if (sideLetter == '?') {
                            sideLetter = getSideLetterFromLocants(loc1, loc2);
                        }
                    }

                    // Get ring type and prefix. getFusionPrefix (this mechanism's
                    // own local lambda) has no case for GENERAL_HETEROCYCLE -- same
                    // reasoning as the parent base name above, but this ring is an
                    // ATTACHED component, so P-25.3.1.3's "e"->"o" transform applies.
                    RingType rt = typesN_d[ringIdx];
                    QString prefix, prefixSortKey;
                    if (rt == RingType::GENERAL_HETEROCYCLE) {
                        QString bareName = buildCanonicalGeneralHeterocycleName(g, cyclesN_d[ringIdx], rHeteroN_d[ringIdx]);
                        prefix = toFusionPrefixBracketed(bareName);
                        prefixSortKey = alphabetizationKey(toFusionPrefix(bareName));
                    } else {
                        prefix = getFusionPrefix(rt);
                        prefixSortKey = alphabetizationKey(prefix);
                    }

                    if (prefix.isEmpty()) {
                        return {RingSystemNameResult{false, QString("Ring type not supported for attached component at level %1.").arg(level).toStdString().c_str(), "", {}}};
                    }

                    bool locantOmittable = isPlainSymmetricHydrocarbon(rt);
                    QString locantStr;

                    if (fusedToTrueParent) {
                        // P-25.3.8.1: the attached component's OWN numbering is omitted for a
                        // plain symmetric monocyclic hydrocarbon, but the letter bracket itself
                        // (referring to the PARENT's own side) is always cited.
                        locantStr = QString("[%1]").arg(sideLetter);
                    } else {
                        // Fusion to a non-parent attached component: cite the numeric peripheral
                        // locants of the host ring at the fusion bond (lowest-first).
                        // Generalize for Phase 4: allow 6-membered aromatic/heteroaromatic components
                        // whose saturation is modeled across the system (e.g. pyridine, pyrazine);
                        // unsaturated non-benzo carbocycles (like CYCLOPENTADIENE) remain honestly rejected.
                        bool isSupportedLevel2 = (rt == RingType::BENZENE || rt == RingType::PYRIDINE ||
                                                  rt == RingType::PYRAZINE || rt == RingType::PYRIMIDINE ||
                                                  rt == RingType::PYRIDAZINE || rt == RingType::PYRAN ||
                                                  rt == RingType::THIOPYRAN || rt == RingType::GENERAL_HETEROCYCLE);
                        if (!isSupportedLevel2) {
                            return {RingSystemNameResult{false, QString("Fusion of a non-hydrocarbon component to another attached component (level %1) is not yet supported.").arg(level).toStdString().c_str(), "", {}}};
                        }
                        auto locantKey = [](const QString &s) -> std::pair<int, QString> {
                            int i = 0;
                            QString num;
                            for (; i < s.size() && s[i].isDigit(); ++i) num += s[i];
                            return {num.isEmpty() ? -1 : num.toInt(), s.mid(i)};
                        };
                        QString a = loc1, b = loc2;
                        if (locantKey(b) < locantKey(a)) std::swap(a, b);
                        locantStr = QString("[%1,%2]").arg(a, b);
                    }

                    levelComponents[level].push_back({prefix, prefixSortKey, locantStr, locantOmittable, rt});
                }
            }
            } // end else (!hasSaturatedNonSixBranch)
            
            // Now we have components organized by level
            // Build the name from outermost to innermost (reverse level order)
            // Per IUPAC P-25.3.1.2: attached components are cited in order of increasing complexity/decreasing seniority
            // For same-level components, we need to handle grouping
            
            // Start with outermost level and work inward
            QStringList nameParts;
            
            // We need to handle this carefully for branching
            // For the ground truth case (dibenzo[c,e]benzo[b]pyridine):
            // - Level 2: two benzene leaves attached to central benzene -> dibenzo[c,e]
            // - Level 1: one benzene (central) attached to parent pyridine -> benzo[b]
            // - Level 0: parent pyridine -> pyridine
            
            // Strategy: process levels from highest to lowest
            // For each level, group identical components with multiplying prefix
            
            for (int level = maxLevel; level >= 1; --level) {
                if (levelComponents[level].empty()) {
                    continue;
                }
                
                // Group components at this level by their real prefix word, keyed and
                // thus citation-ordered by sortKey (not the raw display `prefix` text --
                // a GENERAL_HETEROCYCLE prefix can start with "[", which would sort
                // before every letter-led prefix in plain QString comparison, same class
                // of bug the chain mechanism's own Block::sortKey fixes).
                std::map<QString, std::vector<AttachedComponent>> groupedComponents;
                for (const auto &comp : levelComponents[level]) {
                    groupedComponents[comp.sortKey].push_back(comp);
                }

                // Build component string for this level
                QStringList levelParts;

                for (const auto &group : groupedComponents) {
                    const QString &prefix = group.second.front().prefix;
                    const auto &comps = group.second;
                    
                    if (comps.size() == 1) {
                        // Single component: prefix + bracket always cited (P-25.3.8.1: only the
                        // component's own numbering is omittable, never the bracket itself).
                        levelParts.append(prefix + comps[0].locant);
                    } else {
                        // Multiple identical components: use multiplying prefix, combine locants.
                        // Level 1 (fused to the true parent): each locant is a single letter,
                        // e.g. dibenzo[c,e] -- comma-joined inside one bracket.
                        // Level >=2 (fused to a non-parent attached component): each locant is
                        // already a sorted numeric pair, e.g. "8a,12a" -- separate components'
                        // pairs are colon-joined, per the general P-25.3.8.3 multi-locant-set
                        // convention (e.g. furo[3,4:5,6]pyrazino[2,3-c]pyridazine).
                        QStringList contents;
                        for (const auto &c : comps) {
                            QString locant = c.locant;
                            if (locant.startsWith('[') && locant.endsWith(']')) {
                                contents.append(locant.mid(1, locant.size() - 2));
                            } else {
                                contents.append(locant);
                            }
                        }

                        QString combinedLocant;
                        if (level == 1) {
                            std::sort(contents.begin(), contents.end());
                            combinedLocant = "[" + contents.join(",") + "]";
                        } else {
                            std::sort(contents.begin(), contents.end());
                            combinedLocant = "[" + contents.join(":") + "]";
                        }

                        levelParts.append(multiPrefix(comps.size()) + prefix + combinedLocant);
                    }
                }
                
                // Sort level parts alphabetically (for consistent ordering)
                std::sort(levelParts.begin(), levelParts.end());
                
                // Join level parts with nothing (they're already in the right format)
                // But we need to prefix with the multiplying prefix if there are multiple
                // Actually, we already did that per-group above
                
                // Add to name parts. The outer loop already runs from maxLevel down to 1,
                // i.e. outermost (highest-order) attached components first -- exactly the
                // citation order P-25.3.2 requires (each second-order component cited in
                // front of the first-order component it's fused to) -- so appending here
                // preserves that order; prepending would reverse it.
                for (const QString &part : levelParts) {
                    nameParts.append(part);
                }
            }
            
            // Finally, add the parent name
            nameParts.append(parentBaseName);
            
            // Join all parts
            QString resultName = nameParts.join("");

            // Handle substituents and hydro prefix for branching case
            if (!collectedSubstituents.empty() || !principalRingAtomsSet.empty() || !satModel.hydroNodes.empty() || (parentCtx && !parentCtx->nSubFragments.empty())) {
                // Build named substituents with locants
                std::vector<std::pair<QString, QString>> namedSubstituents;
                for (const auto &sub : collectedSubstituents) {
                    int ringNode = sub.first;
                    QString subName = sub.second;
                    if (!periphNum.count(ringNode)) {
                        return {RingSystemNameResult{false, "Failed to compute peripheral locant for substituent.", "", {}}};
                    }
                    QString locStr = periphNum[ringNode];
                    namedSubstituents.push_back({subName, locStr});
                }
                
                // Build prefix string: group by substituent name, alphabetize
                std::map<QString, std::vector<QString>> prefixLocantsMap;
                for (const auto &ns : namedSubstituents) {
                    prefixLocantsMap[ns.first].push_back(ns.second);
                }
                
                struct PrefixGroup {
                    QString baseName;
                    QString formattedStr;
                };
                std::vector<PrefixGroup> pGroups;
                for (auto it = prefixLocantsMap.begin(); it != prefixLocantsMap.end(); ++it) {
                    QString pName = it->first;
                    std::vector<QString> locs = it->second;
                    std::sort(locs.begin(), locs.end(), locantLess);
                    
                    QStringList locStrs;
                    for (const QString &l : locs) locStrs.append(l);
                    
                    QString pStr = joinLocantsAndSubstituent(locStrs, pName);
                    
                    PrefixGroup pg;
                    pg.baseName = alphabetizationKey(pName);
                    pg.formattedStr = pStr;
                    pGroups.push_back(pg);
                }
                if (parentCtx) {
                    for (const auto &frag : parentCtx->nSubFragments) {
                        pGroups.push_back({alphabetizationKey(frag.first), frag.second});
                    }
                }
                
                std::sort(pGroups.begin(), pGroups.end(), [](const PrefixGroup &a, const PrefixGroup &b) {
                    return a.baseName.toLower() < b.baseName.toLower();
                });
                
                QString prefixPart;
                if (!pGroups.empty()) {
                    QStringList pStrs;
                    for (const auto &pg : pGroups) pStrs.append(pg.formattedStr);
                    prefixPart = pStrs.join("-");
                }

                // Format hydro prefix (and single indicated-H when hydro node count is odd, e.g. 2,3,3a,12b-tetrahydro-1H-)
                QString hydroPrefix;
                QString ihPrefix;
                if (!satModel.hydroNodes.empty()) {
                    std::vector<QString> hydroLocStrs;
                    for (int node : satModel.hydroNodes) {
                        if (!periphNum.count(node)) {
                            return {RingSystemNameResult{false, "Failed to compute peripheral locant for hydro-prefix.", "", {}}};
                        }
                        hydroLocStrs.push_back(periphNum[node]);
                    }
                    auto locantLess = [](const QString &a, const QString &b) {
                        int numA = 0, numB = 0;
                        int i = 0, j = 0;
                        while (i < a.size() && a[i].isDigit()) { numA = numA * 10 + a[i].digitValue(); i++; }
                        while (j < b.size() && b[j].isDigit()) { numB = numB * 10 + b[j].digitValue(); j++; }
                        if (numA != numB) return numA < numB;
                        return a.mid(i) < b.mid(j);
                    };
                    std::sort(hydroLocStrs.begin(), hydroLocStrs.end(), locantLess);

                    if (hydroLocStrs.size() % 2 == 1) {
                        QString bestIhLoc;
                        for (int ihCand : satModel.indicatedHCandidates) {
                            if (!periphNum.count(ihCand)) continue;
                            QString l = periphNum.at(ihCand);
                            bool okInt = false;
                            l.toInt(&okInt);
                            if (okInt && std::find(hydroLocStrs.begin(), hydroLocStrs.end(), l) != hydroLocStrs.end()) {
                                if (bestIhLoc.isEmpty() || locantLess(l, bestIhLoc)) bestIhLoc = l;
                            }
                        }
                        if (bestIhLoc.isEmpty()) {
                            for (const QString &l : hydroLocStrs) {
                                bool okInt = false;
                                l.toInt(&okInt);
                                if (okInt && (bestIhLoc.isEmpty() || locantLess(l, bestIhLoc))) bestIhLoc = l;
                            }
                        }
                        if (!bestIhLoc.isEmpty()) {
                            auto itRm = std::find(hydroLocStrs.begin(), hydroLocStrs.end(), bestIhLoc);
                            if (itRm != hydroLocStrs.end()) hydroLocStrs.erase(itRm);
                            ihPrefix = bestIhLoc + "H-";
                        }
                    }

                    if (!hydroLocStrs.empty()) {
                        QString countWord = multiPrefix(static_cast<int>(hydroLocStrs.size()));
                        if (countWord.isEmpty()) {
                            return {RingSystemNameResult{false, "Unsupported hydro-prefix position count.", "", {}}};
                        }
                        QStringList hydroLocQList;
                        for (const QString &s : hydroLocStrs) hydroLocQList.append(s);
                        hydroPrefix = hydroLocQList.join(",") + "-" + countWord + "hydro";
                    }
                }
                
                if (!ihPrefix.isEmpty()) {
                    resultName = ihPrefix + resultName;
                }
                if (!hydroPrefix.isEmpty()) {
                    resultName = hydroPrefix + (ihPrefix.isEmpty() ? "" : "-") + resultName;
                }
                if (!omitPrefixInBaseName && !prefixPart.isEmpty()) {
                    // See the equivalent fix in Phase 31 / the chain mechanism.
                    QString sep = (!resultName.isEmpty() && resultName[0].isDigit()) ? "-" : "";
                    resultName = prefixPart + sep + resultName;
                }

                // Wave 3 Part 2: append the principal characteristic group suffix
                // (e.g. "-4-amine") using the SAME periphNum that just
                // numbered the detachable substituents, so both agree on one
                // winning numbering -- same pattern as nameLinearChainFusion.
                if (parentCtx && !parentCtx->principalRingAtoms.empty() && !parentCtx->suffixWord.isEmpty()) {
                    std::vector<QString> pLocStrs;
                    for (int pNode : parentCtx->principalRingAtoms) {
                        if (!periphNum.count(pNode)) {
                            return {RingSystemNameResult{false, "Failed to compute peripheral locant for principal group.", "", {}}};
                        }
                        QString locStr = periphNum[pNode];
                        bool okInt = false;
                        locStr.toInt(&okInt);
                        if (!okInt) {
                            return {RingSystemNameResult{false, "Principal group on bridgehead atom of fused ring system is not supported.", "", {}}};
                        }
                        pLocStrs.push_back(locStr);
                    }
                    // Numeric-then-letter compare (matches nameLinearChainFusion's
                    // own locantLess) so a bridgehead locant like "9b" sorts by its
                    // leading number, not as a plain string.
                    auto principalLocantLess = [](const QString &a, const QString &b) {
                        int numA = 0, numB = 0;
                        int i = 0, j = 0;
                        while (i < a.size() && a[i].isDigit()) { numA = numA * 10 + a[i].digitValue(); i++; }
                        while (j < b.size() && b[j].isDigit()) { numB = numB * 10 + b[j].digitValue(); j++; }
                        if (numA != numB) return numA < numB;
                        return a.mid(i) < b.mid(j);
                    };
                    std::sort(pLocStrs.begin(), pLocStrs.end(), principalLocantLess);
                    QStringList pLocQList;
                    for (const QString &s : pLocStrs) pLocQList.append(s);
                    if (parentCtx->elideTerminalE && resultName.endsWith('e')) {
                        resultName.chop(1);
                    }
                    resultName += "-" + pLocQList.join(",") + "-" + parentCtx->suffixWord;
                }
                if (parentCtx && !parentCtx->esterPrefix.isEmpty()) {
                    resultName = parentCtx->esterPrefix + " " + resultName;
                }
            }
            
            if (outHandledStereo) {
                outHandledStereo->insert(branchingHandledStereo.begin(), branchingHandledStereo.end());
            }
            if (outHandledBonds) {
                outHandledBonds->insert(branchingHandledBonds.begin(), branchingHandledBonds.end());
            }
            return {RingSystemNameResult{true, "", resultName, periphNum}};
        } else {
            // validFusion is false or hasBranching is false: this doesn't apply at all
            // Return the "no match" sentinel for the call site to recognize as "fall through"
            return {RingSystemNameResult{false, "Branching fusion: no match", "", {}}};
        }
    } else {
        // allDisjoint is true: this doesn't apply at all
        // Return the "no match" sentinel for the call site to recognize as "fall through"
        return {RingSystemNameResult{false, "Branching fusion: no match", "", {}}};
    }
}
