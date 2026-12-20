#include "IupacFusionInternal.h"
#include "indigo.h"
#include <algorithm>
#include <cmath>
#include <set>
#include <vector>

namespace iupac_fusion {

bool setupAndClassifyTwoRingHetero(const TwoRingHeteroQuery &q, TwoRingHeteroState &st) {
    const Graph &g = q.g;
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

    if (sssrRings.size() != 2 ||
        (sssrRings[0].size() != 5 && sssrRings[0].size() != 6) ||
        (sssrRings[1].size() != 5 && sssrRings[1].size() != 6)) {
        return false;
    }

    for (int idx : sssrRings[0]) {
        if (q.indigoToGraphIdx.count(idx)) st.ring1Nodes.insert(q.indigoToGraphIdx.at(idx));
    }
    for (int idx : sssrRings[1]) {
        if (q.indigoToGraphIdx.count(idx)) st.ring2Nodes.insert(q.indigoToGraphIdx.at(idx));
    }
    if ((st.ring1Nodes.size() != 5 && st.ring1Nodes.size() != 6) ||
        (st.ring2Nodes.size() != 5 && st.ring2Nodes.size() != 6)) {
        return false;
    }

    std::vector<int> sharedNodes;
    for (int n : st.ring1Nodes) {
        if (st.ring2Nodes.count(n)) sharedNodes.push_back(n);
    }
    if (sharedNodes.size() != 2) return false;

    st.bhA = sharedNodes[0];
    st.bhB = sharedNodes[1];
    bool bhBonded = false;
    for (int nei : g.nodes[st.bhA].neighbors) {
        if (nei == st.bhB) { bhBonded = true; break; }
    }
    st.bhBothC = (g.nodes[st.bhA].atomicNumber == 6 && g.nodes[st.bhB].atomicNumber == 6);
    st.bhOneN = ((g.nodes[st.bhA].atomicNumber == 7 && g.nodes[st.bhB].atomicNumber == 6) ||
                 (g.nodes[st.bhA].atomicNumber == 6 && g.nodes[st.bhB].atomicNumber == 7));
    if (!bhBonded || (!st.bhBothC && !st.bhOneN)) return false;

    st.bhN = (g.nodes[st.bhA].atomicNumber == 7) ? st.bhA : ((g.nodes[st.bhB].atomicNumber == 7) ? st.bhB : -1);
    st.allSystemNodes = st.ring1Nodes;
    st.allSystemNodes.insert(st.ring2Nodes.begin(), st.ring2Nodes.end());
    if (st.allSystemNodes.size() != st.ring1Nodes.size() + st.ring2Nodes.size() - 2) return false;

    st.cycle1 = buildGraphRingCycleSimple(g, st.ring1Nodes);
    st.cycle2 = buildGraphRingCycleSimple(g, st.ring2Nodes);
    if (st.cycle1.size() != st.ring1Nodes.size() || st.cycle2.size() != st.ring2Nodes.size()) return false;

    for (int n : st.ring1Nodes) if (g.nodes[n].atomicNumber != 6) st.rHetero1.push_back(n);
    for (int n : st.ring2Nodes) if (g.nodes[n].atomicNumber != 6) st.rHetero2.push_back(n);

    QString classErr1, classErr2;
    bool c1Ok = classifyMonocyclicHeteroRing(g, st.rHetero1, static_cast<int>(st.ring1Nodes.size()), st.cycle1, st.type1, st.dummyRoot1, classErr1);
    bool c2Ok = classifyMonocyclicHeteroRing(g, st.rHetero2, static_cast<int>(st.ring2Nodes.size()), st.cycle2, st.type2, st.dummyRoot2, classErr2);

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

    auto classifyLactamMancudePartner = [&](const std::set<int> &rNodes,
                                           const std::vector<int> &cycle,
                                           const std::vector<int> &hetero,
                                           RingType &outType,
                                           QString &outRoot) -> bool {
        if (!q.allowOxoLactam || (rNodes.size() != 5 && rNodes.size() != 6)) return false;
        if (hetero.empty() || hetero.size() > 4) return false;
        for (int hn : hetero) {
            if (g.nodes[hn].atomicNumber != 7) return false;
        }
        int lactamCCount = 0;
        int lactamNCount = 0;
        int maxLactam = (rNodes.size() == 6 && hetero.size() == 2) ? 2 : 1;
        for (int n : rNodes) {
            if (n == st.bhA || n == st.bhB) continue;
            if (g.nodes[n].atomicNumber == 6 && g.nodes[n].totalH == 0) {
                int oxoExo = 0;
                int singleExo = 0;
                for (size_t k = 0; k < g.nodes[n].neighbors.size(); ++k) {
                    int nb = g.nodes[n].neighbors[k];
                    if (!st.allSystemNodes.count(nb)) {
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
                    if (!st.allSystemNodes.count(nb)) {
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
        if (rNodes.size() != 6 || (!st.bhBothC && !st.bhOneN)) return false;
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
            bool isBhEdge = (u == st.bhA && v == st.bhB) || (u == st.bhB && v == st.bhA);
            if (isBhEdge) {
                if (st.bhBothC) {
                    if (bOrder != 2 && bOrder != 4) return false;
                } else {
                    if (bOrder != 1 && bOrder != 2 && bOrder != 4) return false;
                }
            } else if (bOrder != 1) {
                return false;
            }
        }
        for (int n : rNodes) {
            if (n == st.bhA || n == st.bhB) continue;
            int exoCount = 0;
            bool badExoOrder = false;
            int z = g.nodes[n].atomicNumber;
            for (size_t k = 0; k < g.nodes[n].neighbors.size(); ++k) {
                int nb = g.nodes[n].neighbors[k];
                if (!st.allSystemNodes.count(nb)) {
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
                    int aH = indigoGetAtom(q.mol, g.nodes[n].indigoIdx);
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
        int sep = std::min(std::abs(idx0 - idx1), 6 - std::abs(idx0 - idx1));
        if (sep == 1) { outType = RingType::PYRIDAZINE; outRoot = QStringLiteral("pyridazine"); return true; }
        if (sep == 2) { outType = RingType::PYRIMIDINE; outRoot = QStringLiteral("pyrimidine"); return true; }
        if (sep == 3) { outType = RingType::PYRAZINE; outRoot = QStringLiteral("pyrazine"); return true; }
        return false;
    };

    bool m1Ok = c1Ok && isAllowedType(st.type1, st.rHetero1, static_cast<int>(st.ring1Nodes.size()));
    bool m2Ok = c2Ok && isAllowedType(st.type2, st.rHetero2, static_cast<int>(st.ring2Nodes.size()));
    if (!m1Ok && m2Ok) {
        if (classifyLactamMancudePartner(st.ring1Nodes, st.cycle1, st.rHetero1, st.type1, st.dummyRoot1)) {
            m1Ok = isAllowedType(st.type1, st.rHetero1, static_cast<int>(st.ring1Nodes.size()));
            st.usedLactamPartner = m1Ok;
        } else {
            st.c1Sat = classifySaturatedPartner6(st.ring1Nodes, st.cycle1, st.rHetero1, st.type1, st.dummyRoot1, st.hydroNodes);
            if (st.c1Sat) m1Ok = true;
        }
    } else if (!m2Ok && m1Ok) {
        if (classifyLactamMancudePartner(st.ring2Nodes, st.cycle2, st.rHetero2, st.type2, st.dummyRoot2)) {
            m2Ok = isAllowedType(st.type2, st.rHetero2, static_cast<int>(st.ring2Nodes.size()));
            st.usedLactamPartner = m2Ok;
        } else {
            st.c2Sat = classifySaturatedPartner6(st.ring2Nodes, st.cycle2, st.rHetero2, st.type2, st.dummyRoot2, st.hydroNodes);
            if (st.c2Sat) m2Ok = true;
        }
    } else if (!m1Ok && !m2Ok) {
        if (classifyLactamMancudePartner(st.ring1Nodes, st.cycle1, st.rHetero1, st.type1, st.dummyRoot1)) {
            st.c2Sat = classifySaturatedPartner6(st.ring2Nodes, st.cycle2, st.rHetero2, st.type2, st.dummyRoot2, st.hydroNodes);
            if (st.c2Sat && isAllowedType(st.type1, st.rHetero1, static_cast<int>(st.ring1Nodes.size()))) {
                m1Ok = true; m2Ok = true; st.usedLactamPartner = true;
            } else {
                st.hydroNodes.clear();
            }
        }
        if ((!m1Ok || !m2Ok) && classifyLactamMancudePartner(st.ring2Nodes, st.cycle2, st.rHetero2, st.type2, st.dummyRoot2)) {
            st.c1Sat = classifySaturatedPartner6(st.ring1Nodes, st.cycle1, st.rHetero1, st.type1, st.dummyRoot1, st.hydroNodes);
            if (st.c1Sat && isAllowedType(st.type2, st.rHetero2, static_cast<int>(st.ring2Nodes.size()))) {
                m1Ok = true; m2Ok = true; st.usedLactamPartner = true;
            } else {
                st.hydroNodes.clear();
            }
        }
    }

    if (!m1Ok || !m2Ok) return false;
    if (st.rHetero1.empty() && st.rHetero2.empty()) return false;

    st.type1IsNH = !st.c1Sat && isNHType(st.type1, st.rHetero1, static_cast<int>(st.ring1Nodes.size()));
    st.type2IsNH = !st.c2Sat && isNHType(st.type2, st.rHetero2, static_cast<int>(st.ring2Nodes.size()));
    return true;
}

} // namespace iupac_fusion
