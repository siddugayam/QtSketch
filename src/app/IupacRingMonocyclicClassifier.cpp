#include "IupacRingClassifier.h"
#include "IupacVonBaeyerNamer.h"
#include "NameAssembly.h"
#include <QStringList>
#include <algorithm>
#include <climits>
#include <map>
#include <set>
#include <utility>
#include <vector>

// P-44.2.1 criterion (c) and (g) heteroatom seniority ranks.
// Lower rank = occurs earlier in the Blue Book sequence = more senior.
// Criterion (c): F > Cl > Br > I > O > S > Se > Te > P > As > Sb > Bi > Si > Ge > Sn > Pb > B > Al > Ga > In > Tl
//   (used when comparing heteroatoms "in the absence of nitrogen")
// Criterion (g): F > Cl > Br > I > O > S > Se > Te > N > P > As > Sb > Bi > Si > Ge > Sn > Pb > B > Al > Ga > In > Tl
//   (used when comparing heteroatoms of any kind, N now appears after Te)
#include "IupacRingClassifierInternal.h"

namespace ring_classifier_internal {

bool isValidSevenMemberMancudeHeterocycle(
    const Graph &g,
    const std::vector<int> &ringCycle,
    int heteroNode)
{
    if (ringCycle.size() != 7) return false;
    int doubleOrAromEdges = 0;
    int aromEdges = 0;
    int edgeOrders[7] = {0};
    for (int i = 0; i < 7; ++i) {
        int u = ringCycle[i];
        int v = ringCycle[(i + 1) % 7];
        int ord = 0;
        const GraphNode &nu = g.nodes[u];
        for (size_t k = 0; k < nu.neighbors.size(); ++k) {
            if (nu.neighbors[k] == v) {
                ord = nu.bondOrders[k];
                break;
            }
        }
        if (ord == 0 || ord == 3) return false;
        edgeOrders[i] = ord;
        if (ord == 2 || ord == 4) ++doubleOrAromEdges;
        if (ord == 4) ++aromEdges;
    }
    if (aromEdges == 7) {
        return findIndicatedHydrogenLocant(g, ringCycle) > 0;
    }
    int singleOnlyVertices = 0;
    int singleOnlyVertex = -1;
    int singleOnlyIdx = -1;
    for (int i = 0; i < 7; ++i) {
        int prevOrd = edgeOrders[(i + 6) % 7];
        int nextOrd = edgeOrders[i];
        if (prevOrd == 2 && nextOrd == 2) return false;
        if (prevOrd == 1 && nextOrd == 1) {
            ++singleOnlyVertices;
            singleOnlyVertex = ringCycle[i];
            singleOnlyIdx = i;
        }
    }
    if (doubleOrAromEdges < 3 || singleOnlyVertices != 1) return false;
    const auto canBeDouble = [&](int idx) { return edgeOrders[idx] == 2 || edgeOrders[idx] == 4; };
    if (!canBeDouble((singleOnlyIdx + 1) % 7) || edgeOrders[(singleOnlyIdx + 2) % 7] == 2 ||
        !canBeDouble((singleOnlyIdx + 3) % 7) || edgeOrders[(singleOnlyIdx + 4) % 7] == 2 ||
        !canBeDouble((singleOnlyIdx + 5) % 7)) {
        return false;
    }
    int indicatedH = findIndicatedHydrogenLocant(g, ringCycle);
    return indicatedH > 0 || (indicatedH == -1 && singleOnlyVertex == heteroNode);
}

bool classifySaturatedSmallHeteroRing(
    const SmallHeteroClassifyCtx &ctx,
    RingType &outType,
    QString &outNameRoot)
{
    if (!ctx.opts.allowSaturated || !ctx.allSingleInRing) return false;
    const Graph &g = ctx.g;
    const std::vector<int> &ringHeteroNodes = ctx.ringHeteroNodes;
    const int ringSize = ctx.ringSize;
    const std::vector<int> &ringCycle = ctx.ringCycle;

    if (ringHeteroNodes.size() == 1) {
        int hNode = ringHeteroNodes[0];
        int hZ = g.nodes[hNode].atomicNumber;
        if (ringSize == 6 && hZ == 7) {
            outType = RingType::PIPERIDINE; outNameRoot = "piperidine"; return true;
        } else if (ringSize == 5 && hZ == 7) {
            outType = RingType::PYRROLIDINE; outNameRoot = "pyrrolidine"; return true;
        } else if (ringSize == 5 && hZ == 8) {
            outType = RingType::TETRAHYDROFURAN; outNameRoot = "tetrahydrofuran"; return true;
        } else if (ringSize == 5 && hZ == 16) {
            outType = RingType::TETRAHYDROTHIOPHENE; outNameRoot = "tetrahydrothiophene"; return true;
        } else if ((ringSize >= 3 && ringSize <= 4) ||
                   ((ringSize == 5 || ringSize == 6) && hZ == 5) ||
                   (ringSize == 6 && (hZ == 8 || hZ == 16 || hZ == 34 || hZ == 52 || hZ == 15)) ||
                   (ringSize >= 7 && ringSize <= 10)) {
            if (tryGeneralHeterocycle(g, ringHeteroNodes, ringSize, outNameRoot)) {
                outType = RingType::GENERAL_HETEROCYCLE; return true;
            }
        }
    } else if (ringHeteroNodes.size() == 2) {
        int z0 = g.nodes[ringHeteroNodes[0]].atomicNumber;
        int z1 = g.nodes[ringHeteroNodes[1]].atomicNumber;
        bool isNN = (z0 == 7 && z1 == 7);
        bool isON = (z0 == 8 && z1 == 7) || (z0 == 7 && z1 == 8);
        bool isSN = (z0 == 16 && z1 == 7) || (z0 == 7 && z1 == 16);
        bool isOO = (z0 == 8 && z1 == 8);
        bool isSS = (z0 == 16 && z1 == 16);
        if (isNN || isON || isSN || isOO || isSS) {
            int idx0 = -1, idx1 = -1;
            for (int i = 0; i < ringSize; ++i) {
                if (ringCycle[i] == ringHeteroNodes[0]) idx0 = i;
                if (ringCycle[i] == ringHeteroNodes[1]) idx1 = i;
            }
            int dist = std::abs(idx0 - idx1);
            int sep = std::min(dist, ringSize - dist);

            if (ringSize == 5) {
                if (sep == 1) {
                    if (isNN) { outType = RingType::PYRAZOLIDINE; outNameRoot = "pyrazolidine"; return true; }
                    if (isON) { outType = RingType::ISOXAZOLIDINE; outNameRoot = "isoxazolidine"; return true; }
                    if (isSN) { outType = RingType::ISOTHIAZOLIDINE; outNameRoot = "isothiazolidine"; return true; }
                } else if (sep == 2) {
                    if (isNN) { outType = RingType::IMIDAZOLIDINE; outNameRoot = "imidazolidine"; return true; }
                    if (isON) { outType = RingType::OXAZOLIDINE; outNameRoot = "oxazolidine"; return true; }
                    if (isSN) { outType = RingType::THIAZOLIDINE; outNameRoot = "thiazolidine"; return true; }
                }
            } else if (ringSize == 6 && sep == 3) {
                if (isNN) { outType = RingType::PIPERAZINE; outNameRoot = "piperazine"; return true; }
                if (isON) { outType = RingType::MORPHOLINE; outNameRoot = "morpholine"; return true; }
                if (isSN) { outType = RingType::THIOMORPHOLINE; outNameRoot = "thiomorpholine"; return true; }
            }

            if (isOO || isSS) {
                QString locantPrefix = QString("1,%1-").arg(sep + 1);
                if (ringSize == 5) {
                    outType = isOO ? RingType::DIOXOLANE : RingType::DITHIOLANE;
                    outNameRoot = locantPrefix + (isOO ? "dioxolane" : "dithiolane");
                    return true;
                } else if (ringSize == 6) {
                    outType = isOO ? RingType::DIOXANE : RingType::DITHIANE;
                    outNameRoot = locantPrefix + (isOO ? "dioxane" : "dithiane");
                    return true;
                }
            }
        }

        if ((ringSize >= 3 && ringSize <= 5) || (ringSize >= 7 && ringSize <= 10) ||
            (ringSize == 6 && (isON || isSN || z0 == 5 || z1 == 5))) {
            if (tryGeneralHeterocycle(g, ringHeteroNodes, ringSize, outNameRoot)) {
                outType = RingType::GENERAL_HETEROCYCLE; return true;
            }
        }
    } else if (ringHeteroNodes.size() >= 3 && ringSize >= 3 && ringSize <= 10) {
        if (tryGeneralHeterocycle(g, ringHeteroNodes, ringSize, outNameRoot)) {
            outType = RingType::GENERAL_HETEROCYCLE;
            return true;
        }
    }
    return false;
}

bool classifySevenMemberSingleHeteroMancude(
    const Graph &g,
    const std::vector<int> &ringCycle,
    int heteroNode,
    RingType &outType,
    QString &outNameRoot)
{
    if (!isValidSevenMemberMancudeHeterocycle(g, ringCycle, heteroNode)) return false;
    switch (g.nodes[heteroNode].atomicNumber) {
        case 7:  outType = RingType::AZEPINE;     outNameRoot = "azepine";     return true;
        case 8:  outType = RingType::OXEPINE;     outNameRoot = "oxepine";     return true;
        case 16: outType = RingType::THIEPINE;    outNameRoot = "thiepine";    return true;
        case 34: outType = RingType::SELENEPINE;  outNameRoot = "selenepine";  return true;
        case 52: outType = RingType::TELLUREPINE; outNameRoot = "tellurepine"; return true;
        default: return false;
    }
}

} // namespace ring_classifier_internal


bool classifyMonocyclicHeteroRing(const Graph &g, const std::vector<int> &ringHeteroNodes, int ringSize, const std::vector<int> &ringCycle, RingType &outType, QString &outNameRoot, QString &outErrorMsg, const MonocyclicHeteroOptions &opts) {
    const auto &fusionBonds = opts.fusionBonds;
    outErrorMsg.clear();
    bool heteroAromatic = true;
    bool allSingleInRing = true;
    for (const auto &gb : g.bonds) {
        bool uIn = (std::find(ringCycle.begin(), ringCycle.end(), gb.u) != ringCycle.end());
        bool vIn = (std::find(ringCycle.begin(), ringCycle.end(), gb.v) != ringCycle.end());
        if (uIn && vIn) {
            // A bond this ring shares with an AROMATIC fused neighbor (order 4)
            // reflects the neighbor's own aromaticity, not this ring's own
            // saturation -- skip it from the saturation check when the caller
            // tells us which bonds are fusion bonds (callers outside a
            // fused-ring context pass none, preserving this function's
            // original behavior exactly). Only order-4 bonds are skipped: a
            // fusion bond shared with a MANCUDE-but-not-fully-aromatic
            // neighbor (AZEPINE/OXEPINE/THIEPINE/SELENEPINE/TELLUREPINE/
            // CYCLOHEPTATRIENE, which have real alternating single/double
            // bonds, not uniform order 4) must still count if it happens to
            // land on a real double bond -- excluding it unconditionally
            // would let a ring that's genuinely only partially saturated
            // (one of its own edges has a real double bond) misclassify as
            // fully saturated (e.g. wrongly PIPERIDINE instead of a
            // tetrahydropyridine-shaped partial form).
            bool isAromaticFusionBond = false;
            if (gb.order == 4) {
                for (const auto &fb : fusionBonds) {
                    if ((fb.first == gb.u && fb.second == gb.v) || (fb.first == gb.v && fb.second == gb.u)) {
                        isAromaticFusionBond = true;
                        break;
                    }
                }
            }
            if (isAromaticFusionBond) continue;
            if (gb.order != 4) heteroAromatic = false;
            if (gb.order != 1) allSingleInRing = false;
        }
    }

    // P-22.2.2: 7-membered single-heteroatom rings (AZEPINE, OXEPINE, THIEPINE, SELENEPINE, TELLUREPINE)
    // Valid mancude form needs the one sp3 position occupied by either a carbon
    // (cited as indicated-H) or the heteroatom itself (no citation needed).
    if (ringHeteroNodes.size() == 1 && ringSize == 7 &&
        ring_classifier_internal::classifySevenMemberSingleHeteroMancude(
            g, ringCycle, ringHeteroNodes[0], outType, outNameRoot)) {
        return true;
    }

    // P-22.2.2: 7-membered multi-heteroatom mancude rings (e.g. 1H-1,4-diazepine, 1H-1,5-diazepine)
    if (ringHeteroNodes.size() >= 2 && ringSize == 7 && !allSingleInRing && !fusionBonds.empty()) {
        int indicatedH = findIndicatedHydrogenLocant(g, ringCycle);
        bool hasSaturatedHet = false;
        if (indicatedH == -1) {
            for (int hn : ringHeteroNodes) {
                if (heteroatomAtSaturatedPosition(g, ringCycle, hn)) { hasSaturatedHet = true; break; }
            }
        }
        if ((indicatedH > 0 || hasSaturatedHet) && tryGeneralHeterocycle(g, ringHeteroNodes, ringSize, outNameRoot)) {
            outType = RingType::GENERAL_HETEROCYCLE;
            return true;
        }
    }

    // P-22.2.3/P-22.2.4: heteromonocycles of 11-20 ring members use skeletal
    // replacement ('a') nomenclature (cyclo+root+ane, or a mancude '-ene' chain)
    if (!ringHeteroNodes.empty() && ringSize >= 11 && ringSize <= 40 && !chainRoot(ringSize).isEmpty()) {
        bool allSupportedElements = true;
        for (int nIdx : ringHeteroNodes) {
            if (hwSeniorityRank(g.nodes[nIdx].atomicNumber) == 99) { allSupportedElements = false; break; }
        }
        // A genuine simple monocycle has every ring atom with exactly 2
        // ring-internal neighbors; a fusion/bridge/spiro atom has 3+. This
        // permits exocyclic substituents (which don't count as ring-internal)
        // while still rejecting non-monocyclic topologies, which belong to
        // separate fused/bridged/spiro handling elsewhere in this file.
        bool isSimpleMonocycle = true;
        for (int nIdx : ringCycle) {
            int ringInternalDegree = 0;
            for (int nb : g.nodes[nIdx].neighbors) {
                if (std::find(ringCycle.begin(), ringCycle.end(), nb) != ringCycle.end()) ringInternalDegree++;
            }
            if (ringInternalDegree != 2) { isSimpleMonocycle = false; break; }
        }
        if (allSupportedElements && isSimpleMonocycle) {
            bool hasDouble = false;
            for (const auto &gb : g.bonds) {
                bool uIn = (std::find(ringCycle.begin(), ringCycle.end(), gb.u) != ringCycle.end());
                bool vIn = (std::find(ringCycle.begin(), ringCycle.end(), gb.v) != ringCycle.end());
                if (uIn && vIn && gb.order == 2) {
                    hasDouble = true;
                }
            }
            if (!allSingleInRing && (hasDouble || heteroAromatic)) {
                std::vector<int> spareValence(ringSize);
                int zeroSpareCount = 0;
                for (int i = 0; i < ringSize; ++i) {
                    int z = g.nodes[ringCycle[i]].atomicNumber;
                    if (z == 8 || z == 16 || z == 34 || z == 52) {
                        spareValence[i] = 0;
                        zeroSpareCount++;
                    } else {
                        spareValence[i] = 1;
                    }
                }

                bool parityCheckOk = true;
                if (zeroSpareCount > 0) {
                    int startIdx = 0;
                    while (spareValence[startIdx] != 0) startIdx++;

                    int runLength = 0;
                    for (int i = 1; i <= ringSize; ++i) {
                        int idx = (startIdx + i) % ringSize;
                        if (spareValence[idx] == 1) {
                            runLength++;
                        } else {
                            if (runLength > 0 && runLength % 2 != 0) {
                                parityCheckOk = false;
                                break;
                            }
                            runLength = 0;
                        }
                    }
                } else if (ringSize % 2 != 0) {
                    parityCheckOk = false;
                }

                if (parityCheckOk) {
                    if (!heteroAromatic) {
                        bool validBonding = true;
                        for (int i = 0; i < ringSize; ++i) {
                            int u = ringCycle[i];
                            int v = ringCycle[(i + 1) % ringSize];
                            int bondOrder = 1;
                            for (const auto &gb : g.bonds) {
                                if ((gb.u == u && gb.v == v) || (gb.u == v && gb.v == u)) {
                                    bondOrder = gb.order;
                                    break;
                                }
                            }
                            if (bondOrder == 2 && (spareValence[i] == 0 || spareValence[(i + 1) % ringSize] == 0)) {
                                validBonding = false;
                            }
                        }

                        for (int i = 0; i < ringSize; ++i) {
                            int u = ringCycle[(i - 1 + ringSize) % ringSize];
                            int v = ringCycle[i];
                            int w = ringCycle[(i + 1) % ringSize];
                            int bo1 = 1, bo2 = 1;
                            for (const auto &gb : g.bonds) {
                                if ((gb.u == u && gb.v == v) || (gb.u == v && gb.v == u)) bo1 = gb.order;
                                if ((gb.u == v && gb.v == w) || (gb.u == w && gb.v == v)) bo2 = gb.order;
                            }
                            if (bo1 == 2 && bo2 == 2) validBonding = false;
                        }

                        if (!validBonding) {
                            outErrorMsg = "Invalid double bond arrangement for mancude form.";
                            return false;
                        }
                    }
                } else {
                    bool hasExoCarbonylOnRing = false;
                    for (int u : ringCycle) {
                        if (g.nodes[u].atomicNumber != 6) continue;
                        for (size_t k = 0; k < g.nodes[u].neighbors.size(); ++k) {
                            int nb = g.nodes[u].neighbors[k];
                            int bo = g.nodes[u].bondOrders[k];
                            if (bo == 2 && (g.nodes[nb].atomicNumber == 8 || g.nodes[nb].atomicNumber == 16) &&
                                std::find(ringCycle.begin(), ringCycle.end(), nb) == ringCycle.end()) {
                                hasExoCarbonylOnRing = true;
                                break;
                            }
                        }
                        if (hasExoCarbonylOnRing) break;
                    }
                    auto isEndoUnsat = [&](int u) -> bool {
                        for (const auto &gb : g.bonds) {
                            if ((gb.u == u || gb.v == u) && gb.order >= 2) {
                                int other = (gb.u == u) ? gb.v : gb.u;
                                if (std::find(ringCycle.begin(), ringCycle.end(), other) != ringCycle.end()) return true;
                            }
                        }
                        return false;
                    };
                    bool hasAdjSatRingCarbons = false;
                    for (int i = 0; i < ringSize; ++i) {
                        int u = ringCycle[i], v = ringCycle[(i + 1) % ringSize];
                        if (g.nodes[u].atomicNumber == 6 && g.nodes[v].atomicNumber == 6 &&
                            !isEndoUnsat(u) && !isEndoUnsat(v)) {
                            hasAdjSatRingCarbons = true;
                            break;
                        }
                    }
                    if (!hasExoCarbonylOnRing && !hasAdjSatRingCarbons) {
                        outErrorMsg = "Ring composition cannot support a valid mancude form due to parity failure.";
                        return false;
                    }
                }
            }

            outType = RingType::LARGE_HETEROCYCLE;
            outNameRoot = "cyclo" + chainRoot(ringSize); // Defer the "ane" / "ene" ending
            return true;
        }
    }

    // Handle all-carbon rings (no heteroatoms)
    if (ringHeteroNodes.empty()) {
        if (ringSize == 6 && heteroAromatic) {
            outType = RingType::BENZENE; outNameRoot = "benzene"; return true;
        } else if (ringSize == 5) {
            // All-carbon 5-membered ring: must have exactly one sp3 position for mancude form
            // Note: After indigoAromatize(), bonds in cyclopentadiene may not all be order 4,
            // so we check the bond orders directly via findIndicatedHydrogenLocant
            int indicatedH = findIndicatedHydrogenLocant(g, ringCycle);
            if (indicatedH == -1) {
                // No sp3 position — ring is MORE saturated than mancude allows
                return false;
            } else if (indicatedH == -2) {
                // Multiple sp3 positions — under-conjugated, not the maximally-unsaturated mancude form
                return false;
            }
            // Exactly one sp3 position: valid CYCLOPENTADIENE
            outType = RingType::CYCLOPENTADIENE; outNameRoot = "cyclopentadiene"; return true;
        } else if (ringSize == 7) {
            // All-carbon 7-membered ring: same check
            int indicatedH = findIndicatedHydrogenLocant(g, ringCycle);
            if (indicatedH == -1) {
                return false;
            } else if (indicatedH == -2) {
                return false;
            }
            outType = RingType::CYCLOHEPTATRIENE; outNameRoot = "cycloheptatriene"; return true;
        }
        // Falls through to the existing "return false;" (Non-aromatic all-carbon rings
        // are not classified here as BENZENE / any other size) for anything else.
        return false;
    }


    const ring_classifier_internal::SmallHeteroClassifyCtx ctx{
        g, ringHeteroNodes, ringSize, ringCycle, heteroAromatic, allSingleInRing, opts
    };
    return ring_classifier_internal::classifySmallAndMediumHeteroRing(ctx, outType, outNameRoot, outErrorMsg);
}
