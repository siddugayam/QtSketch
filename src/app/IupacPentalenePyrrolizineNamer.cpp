#include "IupacCoreInternal.h"
#include "indigo.h"
#include "NameAssembly.h"
#include <algorithm>

namespace iupac_core {

std::optional<IupacResult> iupacTryNamePhase33PentaleneAnd34Pyrrolizine(const FusedRuntimeEnv &env, int ringCount) {
    int mol = env.mol;
    const std::map<int, int> &indigoToGraphIdx = env.indigoToGraphIdx;
    const Graph &g = env.g;
    bool matched = true;
    IupacResult outRes = [&](bool &didMatch) -> IupacResult {
    if (ringCount == 2) {
        int sssrIter = indigoIterateSSSR(mol);
        if (sssrIter >= 0) {
            std::vector<std::set<int>> sssrRings;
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

            if (sssrRings.size() == 2 && sssrRings[0].size() == 5 && sssrRings[1].size() == 5) {
                std::set<int> ring1Nodes, ring2Nodes;
                for (int idx : sssrRings[0]) {
                    if (indigoToGraphIdx.count(idx)) ring1Nodes.insert(indigoToGraphIdx.at(idx));
                }
                for (int idx : sssrRings[1]) {
                    if (indigoToGraphIdx.count(idx)) ring2Nodes.insert(indigoToGraphIdx.at(idx));
                }

                if (ring1Nodes.size() == 5 && ring2Nodes.size() == 5) {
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

                            if (allSystemNodes.size() == 8) {
                                bool validPentalene = true;

                                for (int n : allSystemNodes) {
                                    if (g.nodes[n].atomicNumber != 6) {
                                        validPentalene = false;
                                        break;
                                    }
                                    for (int nei : g.nodes[n].neighbors) {
                                        if (!allSystemNodes.count(nei)) {
                                            validPentalene = false;
                                            break;
                                        }
                                    }
                                    if (!validPentalene) break;
                                }

                                if (validPentalene) {
                                    for (const auto &gb : g.bonds) {
                                        if (allSystemNodes.count(gb.u) && allSystemNodes.count(gb.v)) {
                                            if (gb.order != 1 && gb.order != 2) {
                                                validPentalene = false;
                                                break;
                                            }
                                        }
                                    }
                                }

                                if (validPentalene) {
                                    for (int n : allSystemNodes) {
                                        if (n == bhA || n == bhB) {
                                            if (g.nodes[n].totalH != 0) {
                                                validPentalene = false;
                                                break;
                                            }
                                        } else {
                                            if (g.nodes[n].totalH != 1) {
                                                validPentalene = false;
                                                break;
                                            }
                                        }
                                    }
                                }

                                if (validPentalene) {
                                    return {true, "pentalene", ""};
                                }
                            }
                        }
                    }
                }
            }
        }
        {
        int sssrIter34 = indigoIterateSSSR(mol);
        if (sssrIter34 >= 0) {
            std::vector<std::set<int>> sssrRings;
            int subMol = 0;
            while ((subMol = indigoNext(sssrIter34)) != 0) {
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
            indigoFree(sssrIter34);

            if (sssrRings.size() == 2 && sssrRings[0].size() == 5 && sssrRings[1].size() == 5) {
                std::set<int> ring1Nodes, ring2Nodes;
                for (int idx : sssrRings[0]) {
                    if (indigoToGraphIdx.count(idx)) ring1Nodes.insert(indigoToGraphIdx.at(idx));
                }
                for (int idx : sssrRings[1]) {
                    if (indigoToGraphIdx.count(idx)) ring2Nodes.insert(indigoToGraphIdx.at(idx));
                }

                if (ring1Nodes.size() == 5 && ring2Nodes.size() == 5) {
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

                        if (bhBonded && ((g.nodes[bhA].atomicNumber == 7 && g.nodes[bhB].atomicNumber == 6) || (g.nodes[bhA].atomicNumber == 6 && g.nodes[bhB].atomicNumber == 7))) {
                            std::set<int> allSystemNodes = ring1Nodes;
                            allSystemNodes.insert(ring2Nodes.begin(), ring2Nodes.end());

                            if (allSystemNodes.size() == 8 && g.nodes.size() == 8) {
                                bool validPyrrolizine = true;
                                int nCount = 0;
                                int cCount = 0;

                                for (int n : allSystemNodes) {
                                    if (g.nodes[n].atomicNumber == 7) {
                                        nCount++;
                                    } else if (g.nodes[n].atomicNumber == 6) {
                                        cCount++;
                                    } else {
                                        validPyrrolizine = false;
                                        break;
                                    }

                                    for (int nei : g.nodes[n].neighbors) {
                                        if (!allSystemNodes.count(nei)) {
                                            validPyrrolizine = false;
                                            break;
                                        }
                                    }
                                    if (!validPyrrolizine) break;
                                }

                                if (validPyrrolizine && nCount == 1 && cCount == 7) {
                                    for (const auto &gb : g.bonds) {
                                        if (allSystemNodes.count(gb.u) && allSystemNodes.count(gb.v)) {
                                            if (gb.order != 1 && gb.order != 2 && gb.order != 4) {
                                                validPyrrolizine = false;
                                                break;
                                            }
                                        }
                                    }
                                } else {
                                    validPyrrolizine = false;
                                }

                                if (validPyrrolizine) {
                                    if (g.nodes[bhA].totalH != 0 || g.nodes[bhB].totalH != 0) {
                                        validPyrrolizine = false;
                                    } else {
                                        int countH1 = 0;
                                        int countH2 = 0;
                                        for (int n : allSystemNodes) {
                                            if (n == bhA || n == bhB) continue;
                                            if (g.nodes[n].totalH == 1) countH1++;
                                            else if (g.nodes[n].totalH == 2) countH2++;
                                            else {
                                                validPyrrolizine = false;
                                                break;
                                            }
                                        }
                                        if (countH1 != 5 || countH2 != 1) {
                                            validPyrrolizine = false;
                                        }
                                    }
                                }

                                if (validPyrrolizine) {
                                    return {true, "3H-pyrrolizine", ""};
                                }
                            }
                        }
                    }
                }
            }
        }
        }
    }
        didMatch = false;
        return {};
    }(matched);
    if (matched) return outRes;
    return std::nullopt;
}

} // namespace iupac_core
