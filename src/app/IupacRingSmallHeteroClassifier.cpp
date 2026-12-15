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

bool classifySmallAndMediumHeteroRing(
    const SmallHeteroClassifyCtx &ctx,
    RingType &outType,
    QString &outNameRoot,
    QString &outErrorMsg)
{
    const Graph &g = ctx.g;
    const std::vector<int> &ringHeteroNodes = ctx.ringHeteroNodes;
    const int ringSize = ctx.ringSize;
    const std::vector<int> &ringCycle = ctx.ringCycle;
    const bool heteroAromatic = ctx.heteroAromatic;
    const bool allSingleInRing = ctx.allSingleInRing;
    const bool allowSaturated = ctx.opts.allowSaturated;
    std::vector<int> *outHydroNodes = ctx.opts.outHydroNodes;
    const auto &fusionBonds = ctx.opts.fusionBonds;

    if (!ringHeteroNodes.empty() && !heteroAromatic) {
        if (allowSaturated && allSingleInRing && ringHeteroNodes.size() == 1) {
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
                // Sizes 3/4 (aziridine/oxirane/thiirane, azetidine/oxetane/
                // thietane) have no dedicated retained-name RingType here --
                // route through the same general Hantzsch-Widman machinery
                // already proven correct for sizes 7-10 (azepane, azocane,
                // ...); hwGeneralRingStem's own saturated branch for sizes
                // 3-5 produces the right "-iridine"/"-irane",
                // "-etidine"/"-etane" endings.
                if (tryGeneralHeterocycle(g, ringHeteroNodes, ringSize, outNameRoot)) {
                    outType = RingType::GENERAL_HETEROCYCLE; return true;
                }
            }
        }
        // Saturated two-heteroatom monocyclic rings: each one the saturated
        // analogue of an already-supported AROMATIC type, at the exact same
        // heteroatom-pair ring relationship that type requires (1,2 for the
        // pyrazole-type family, 1,3 for the imidazole-type family, 1,4 for
        // the pyrazine-type family). N/N, O/N, and S/N pairs are handled
        // this way; any six-membered 1,2-/1,3-relationship N/N/O/N/S/N pair
        // (e.g. hexahydropyridazine, hexahydropyrimidine) remains a
        // documented, separate follow-on.
        if (allowSaturated && allSingleInRing && ringHeteroNodes.size() == 2) {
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
                    if (sep == 1) { // 1,2-relationship (pyrazole-type family)
                        if (isNN) { outType = RingType::PYRAZOLIDINE; outNameRoot = "pyrazolidine"; return true; }
                        if (isON) { outType = RingType::ISOXAZOLIDINE; outNameRoot = "isoxazolidine"; return true; }
                        if (isSN) { outType = RingType::ISOTHIAZOLIDINE; outNameRoot = "isothiazolidine"; return true; }
                    } else if (sep == 2) { // 1,3-relationship (imidazole-type family)
                        if (isNN) { outType = RingType::IMIDAZOLIDINE; outNameRoot = "imidazolidine"; return true; }
                        if (isON) { outType = RingType::OXAZOLIDINE; outNameRoot = "oxazolidine"; return true; }
                        if (isSN) { outType = RingType::THIAZOLIDINE; outNameRoot = "thiazolidine"; return true; }
                    }
                } else if (ringSize == 6 && sep == 3) { // 1,4-relationship (pyrazine-type family)
                    if (isNN) { outType = RingType::PIPERAZINE; outNameRoot = "piperazine"; return true; }
                    if (isON) { outType = RingType::MORPHOLINE; outNameRoot = "morpholine"; return true; }
                    if (isSN) { outType = RingType::THIOMORPHOLINE; outNameRoot = "thiomorpholine"; return true; }
                }

                // A same-element pair (O/O, S/S) has no single fixed
                // relationship the way piperazine/morpholine do -- 1,2-,
                // 1,3-, and 1,4-dioxane/dithiane/dioxolane/dithiolane are
                // all real, distinct compounds (lipoic acid's own
                // 1,2-dithiolane and the 1,3-dioxolane acetal/ketal
                // protecting group among them), so the OBSERVED separation
                // becomes part of the citable name itself, baked in here
                // (sep is a structural fact of this exact ring, already
                // reduced to its own lowest-locants-compliant form via the
                // min() above, so it never needs re-deriving downstream).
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

            // Fallback for every other two-heteroatom case this file has no
            // dedicated retained-name RingType for: sizes 3/4/7/8/9/10 for
            // any element pair (diaziridine, oxaziridine, dioxetane,
            // diazepane, dioxepane, ...), plus a five-membered pair the
            // explicit branches above don't cover, e.g. a mixed O/S pair
            // (1,3-oxathiolane, a real ring found in lamivudine/
            // emtricitabine). hwGeneralRingStem's own saturated branch
            // covers sizes 3-5 and 7-10 correctly, and now also size 6 for
            // an O,N or S,N pair (Theme 4: confirmed against the real PIN
            // "1,3-oxazinane" -- hwGeneralRingStem's own size-6 saturated
            // case returns "inane" for any-N composition, matching the
            // size3/4/5 "any N -> -idine family" pattern, and the existing
            // elision rules in buildGeneralHeterocycleName produce
            // "1,2-oxazinane"/"1,3-oxazinane"/"1,2-thiazinane"/
            // "1,3-thiazinane" correctly with no further changes needed).
            // An N,N pair (sep 1/2) is deliberately excluded here even
            // though it's also size 6/any-N: hexahydropyridazine/
            // hexahydropyrimidine use the RETAINED pyridazine/pyrimidine
            // word stem (no systematic "diazinane" spelling is in common
            // use), so those fall through to the later mancude-parent +
            // hexahydro-prefix mechanism instead (search
            // "classifyMancudeFusionComponent" below).
            if ((ringSize >= 3 && ringSize <= 5) || (ringSize >= 7 && ringSize <= 10) ||
                (ringSize == 6 && (isON || isSN || z0 == 5 || z1 == 5))) {
                if (tryGeneralHeterocycle(g, ringHeteroNodes, ringSize, outNameRoot)) {
                    outType = RingType::GENERAL_HETEROCYCLE; return true;
                }
            }
        }
        if (allowSaturated && allSingleInRing && ringHeteroNodes.size() >= 3 && ringSize >= 3 && ringSize <= 10) {
            if (tryGeneralHeterocycle(g, ringHeteroNodes, ringSize, outNameRoot)) {
                outType = RingType::GENERAL_HETEROCYCLE;
                return true;
            }
        }
        // P-22.2.2: 7-membered single-heteroatom rings (AZEPINE, OXEPINE, THIEPINE, SELENEPINE, TELLUREPINE)
        // All require proper mancude unsaturation and exactly one sp3 position.
        if (ringHeteroNodes.size() == 1 && ringSize == 7) {
            if (isValidSevenMemberMancudeHeterocycle(g, ringCycle, ringHeteroNodes[0])) {
                int hZ = g.nodes[ringHeteroNodes[0]].atomicNumber;
                if (hZ == 7) {
                    outType = RingType::AZEPINE; outNameRoot = "azepine"; return true;
                } else if (hZ == 8) {
                    outType = RingType::OXEPINE; outNameRoot = "oxepine"; return true;
                } else if (hZ == 16) {
                    outType = RingType::THIEPINE; outNameRoot = "thiepine"; return true;
                } else if (hZ == 34) {
                    outType = RingType::SELENEPINE; outNameRoot = "selenepine"; return true;
                } else if (hZ == 52) {
                    outType = RingType::TELLUREPINE; outNameRoot = "tellurepine"; return true;
                }
            }
        }
        // Theme 4: a monocyclic ring that is neither mancude (heteroAromatic)
        // nor fully saturated (allSingleInRing) may still cite a mancude
        // parent plus a hydro-prefix -- e.g. real 1,2- or 1,4-dihydropyridine
        // (single-N, 2 extra H), or a fully saturated two-heteroatom 6-ring
        // lacking its own retained saturated name (hexahydropyridazine,
        // hexahydropyrimidine, 1,2-/1,3-oxazinane/thiazinane; fully
        // saturated via this same SRP-count==ringSize branch, not the
        // partial one). A ring atom with BOTH ring bonds single ("SRP",
        // saturated ring position) is a hydro-prefix candidate. Validity
        // (real precedent: 1,2-dihydropyridine's own 4-5 bond is single,
        // NOT double, so "every non-SRP bond must be double" is wrong):
        // split the cycle into runs of consecutive non-SRP atoms between
        // SRP boundaries, and each run's internal bonds must alternate
        // double,single,double,... starting with a double adjacent to each
        // boundary -- the standard conjugated-polyene pattern, same
        // even-run model as computeRingCHydrogenationCandidates (a run of
        // odd length has no perfect matching and would need an indicated-H
        // this mechanism doesn't attempt, so it's rejected, not guessed). A
        // zero-length run (two SRPs directly adjacent) is trivially valid.
        // Scoped to ring size 6 and the two counts this file has real
        // naming infrastructure for (2 -> dihydro on a single heteroatom,
        // ringSize -> hexahydro on a 1,2-/1,3- two-heteroatom pair);
        // anything else falls through to the same honest rejection below
        // rather than guess. Gated on fusionBonds.empty() -- a fused ring
        // component has its own bridgehead-aware mechanism
        // (computeRingCHydrogenationCandidates) already; this one assumes
        // no bridgeheads and walks the whole cycle.
        if (allowSaturated && outHydroNodes && ringSize == 6 && fusionBonds.empty()) {
            auto bondOrderOf = [&](int a, int b) -> int {
                for (const auto &gb : g.bonds) {
                    if ((gb.u == a && gb.v == b) || (gb.u == b && gb.v == a)) return gb.order;
                }
                return -1;
            };
            std::set<int> srp;
            for (int i = 0; i < ringSize; ++i) {
                int u = ringCycle[i];
                int prev = ringCycle[(i - 1 + ringSize) % ringSize];
                int next = ringCycle[(i + 1) % ringSize];
                if (bondOrderOf(u, prev) == 1 && bondOrderOf(u, next) == 1) srp.insert(u);
            }
            int srpCount = static_cast<int>(srp.size());
            bool validMancudeMinusSrp = true;
            if (srpCount > 0 && srpCount < ringSize) {
                int startIdx = -1;
                for (int i = 0; i < ringSize; ++i) {
                    int prevIdx = (i - 1 + ringSize) % ringSize;
                    if (!srp.count(ringCycle[i]) && srp.count(ringCycle[prevIdx])) { startIdx = i; break; }
                }
                std::vector<int> run;
                for (int step = 0; step < ringSize; ++step) {
                    int node = ringCycle[(startIdx + step) % ringSize];
                    if (srp.count(node)) {
                        int k = static_cast<int>(run.size());
                        if (k > 0) {
                            if (k % 2 != 0) {
                                validMancudeMinusSrp = false;
                            } else {
                                for (int i = 0; i + 1 < k; ++i) {
                                    int expected = (i % 2 == 0) ? 2 : 1;
                                    if (bondOrderOf(run[i], run[i + 1]) != expected) { validMancudeMinusSrp = false; break; }
                                }
                            }
                        }
                        run.clear();
                        if (!validMancudeMinusSrp) break;
                    } else {
                        run.push_back(node);
                    }
                }
            }
            bool dihydroCase = (ringHeteroNodes.size() == 1 && srpCount == 2);
            bool dihydroPyranCase = (ringSize == 6 && ringHeteroNodes.size() == 1 &&
                                     (g.nodes[ringHeteroNodes[0]].atomicNumber == 8 ||
                                      g.nodes[ringHeteroNodes[0]].atomicNumber == 16) &&
                                     srpCount == 4 && srp.count(ringHeteroNodes[0]));
            bool tetrahydroPyridine = (ringHeteroNodes.size() == 1 && g.nodes[ringHeteroNodes[0]].atomicNumber == 7 && srpCount == 4);
            bool partialNN6 = (ringHeteroNodes.size() == 2 &&
                               g.nodes[ringHeteroNodes[0]].atomicNumber == 7 &&
                               g.nodes[ringHeteroNodes[1]].atomicNumber == 7 &&
                               (srpCount == 2 || srpCount == 4));
            bool hexahydroCase = (ringHeteroNodes.size() == 2 && srpCount == ringSize);
            if (validMancudeMinusSrp && (dihydroCase || dihydroPyranCase || tetrahydroPyridine || partialNN6 || hexahydroCase)) {
                RingType mancudeType;
                QString mancudeNameRoot;
                if (classifyMancudeFusionComponent(g, ringHeteroNodes, ringSize, ringCycle, mancudeType, mancudeNameRoot, partialNN6)) {
                    outType = mancudeType;
                    outNameRoot = mancudeNameRoot;
                    if (outHydroNodes) {
                        std::vector<int> hydroVec;
                        for (int n : srp) {
                            if (dihydroPyranCase && n == ringHeteroNodes[0]) continue;
                            hydroVec.push_back(n);
                        }
                        *outHydroNodes = std::move(hydroVec);
                    }
                    return true;
                }
            }
        }
        // Partially unsaturated 5-membered single-heteroatom rings (e.g. 2,3-/2,5-dihydrofuran,
        // furan-2(5H)-one, maleic anhydride furan-2,5-dione, maleimide pyrrole-2,5-dione):
        // heteroatom has two single ring bonds, two ring carbons form one internal double bond,
        // and the remaining two ring carbons have both ring bonds single.
        if (allowSaturated && outHydroNodes && ringSize == 5 && fusionBonds.empty() &&
            ringHeteroNodes.size() == 1 && !allSingleInRing) {
            int hNode = ringHeteroNodes[0];
            int hZ = g.nodes[hNode].atomicNumber;
            if (hZ == 7 || hZ == 8 || hZ == 16 || hZ == 34 || hZ == 52) {
                auto bondOrderOf = [&](int a, int b) -> int {
                    for (const auto &gb : g.bonds) {
                        if ((gb.u == a && gb.v == b) || (gb.u == b && gb.v == a)) return gb.order;
                    }
                    return -1;
                };
                int hIdx = -1;
                for (int i = 0; i < 5; ++i) if (ringCycle[i] == hNode) { hIdx = i; break; }
                if (hIdx >= 0 && bondOrderOf(hNode, ringCycle[(hIdx + 4) % 5]) == 1 &&
                    bondOrderOf(hNode, ringCycle[(hIdx + 1) % 5]) == 1) {
                    std::vector<int> srpCarbons;
                    std::vector<int> dblCarbons;
                    for (int i = 0; i < 5; ++i) {
                        int u = ringCycle[i];
                        if (u == hNode) continue;
                        int prev = ringCycle[(i + 4) % 5];
                        int next = ringCycle[(i + 1) % 5];
                        if (bondOrderOf(u, prev) == 1 && bondOrderOf(u, next) == 1) {
                            srpCarbons.push_back(u);
                        } else {
                            dblCarbons.push_back(u);
                        }
                    }
                    if (srpCarbons.size() == 2 && dblCarbons.size() == 2 &&
                        bondOrderOf(dblCarbons[0], dblCarbons[1]) == 2) {
                        if (hZ == 8) { outType = RingType::FURAN; outNameRoot = "furan"; }
                        else if (hZ == 16) { outType = RingType::THIOPHENE; outNameRoot = "thiophene"; }
                        else if (hZ == 34) { outType = RingType::SELENOPHENE; outNameRoot = "selenophene"; }
                        else if (hZ == 52) { outType = RingType::TELLUROPHENE; outNameRoot = "tellurophene"; }
                        else { outType = RingType::PYRROLE; outNameRoot = "pyrrole"; }
                        *outHydroNodes = srpCarbons;
                        return true;
                    }
                }
            }
        }
        // Partially unsaturated 5-membered 2-heteroatom dihydro azoles (2-imidazolines,
        // 2-pyrazolines, 2-oxazolines, 2-thiazolines, 2-isoxazolines, 2-isothiazolines):
        // exactly one internal double bond (with a nitrogen endpoint), one single-bonded
        // ring heteroatom (N/O/S/Se), and two saturated ring carbons -> 4,5-dihydro<azole>.
        if (allowSaturated && outHydroNodes && ringSize == 5 && fusionBonds.empty() &&
            ringHeteroNodes.size() == 2 && !allSingleInRing) {
            auto bondOrderOf = [&](int a, int b) -> int {
                for (const auto &gb : g.bonds) {
                    if ((gb.u == a && gb.v == b) || (gb.u == b && gb.v == a)) return gb.order;
                }
                return -1;
            };
            bool ordersOk = true;
            int dblBondCount = 0;
            int d0 = -1, d1 = -1;
            for (int i = 0; i < 5; ++i) {
                int u = ringCycle[i];
                int v = ringCycle[(i + 1) % 5];
                int bo = bondOrderOf(u, v);
                if (bo == 2) {
                    dblBondCount++;
                    d0 = u; d1 = v;
                } else if (bo != 1) {
                    ordersOk = false;
                    break;
                }
            }
            if (ordersOk && dblBondCount == 1) {
                int h0 = ringHeteroNodes[0], h1 = ringHeteroNodes[1];
                auto isDoubleEndpoint = [&](int node) { return node == d0 || node == d1; };
                int hSrp = -1, hDbl = -1;
                if (!isDoubleEndpoint(h0) && isDoubleEndpoint(h1)) { hSrp = h0; hDbl = h1; }
                else if (!isDoubleEndpoint(h1) && isDoubleEndpoint(h0)) { hSrp = h1; hDbl = h0; }
                if (hSrp >= 0 && hDbl >= 0 && g.nodes[hDbl].atomicNumber == 7) {
                    int zSrp = g.nodes[hSrp].atomicNumber;
                    bool srpValid = (zSrp == 8 || zSrp == 16 || zSrp == 34) ||
                                    (zSrp == 7 && (g.nodes[hSrp].totalH >= 1 || g.nodes[hSrp].neighbors.size() >= 3));
                    if (srpValid) {
                        int idxSrp = -1, idxDbl = -1;
                        std::vector<int> srpCarbons;
                        for (int i = 0; i < 5; ++i) {
                            int u = ringCycle[i];
                            if (u == hSrp) idxSrp = i;
                            else if (u == hDbl) idxDbl = i;
                            else if (!isDoubleEndpoint(u) && g.nodes[u].atomicNumber == 6) srpCarbons.push_back(u);
                        }
                        if (srpCarbons.size() == 2 && idxSrp >= 0 && idxDbl >= 0) {
                            int diff = std::abs(idxSrp - idxDbl);
                            int sep = std::min(diff, 5 - diff);
                            if (zSrp == 7 && sep == 2) { outType = RingType::IMIDAZOLE; outNameRoot = "imidazole"; *outHydroNodes = srpCarbons; return true; }
                            if (zSrp == 7 && sep == 1) { outType = RingType::PYRAZOLE; outNameRoot = "pyrazole"; *outHydroNodes = srpCarbons; return true; }
                            if (zSrp == 8 && sep == 2) { outType = RingType::OXAZOLE; outNameRoot = "oxazole"; *outHydroNodes = srpCarbons; return true; }
                            if (zSrp == 8 && sep == 1) { outType = RingType::ISOXAZOLE; outNameRoot = "isoxazole"; *outHydroNodes = srpCarbons; return true; }
                            if (zSrp == 16 && sep == 2) { outType = RingType::THIAZOLE; outNameRoot = "thiazole"; *outHydroNodes = srpCarbons; return true; }
                            if (zSrp == 16 && sep == 1) { outType = RingType::ISOTHIAZOLE; outNameRoot = "isothiazole"; *outHydroNodes = srpCarbons; return true; }
                            if (zSrp == 34 && sep == 2) { outType = RingType::SELENAZOLE; outNameRoot = "selenazole"; *outHydroNodes = srpCarbons; return true; }
                            if (zSrp == 34 && sep == 1) { outType = RingType::ISOSELENAZOLE; outNameRoot = "isoselenazole"; *outHydroNodes = srpCarbons; return true; }
                        }
                    }
                }
            }
        }
        if (!heteroAromatic && ringSize == 6 && ringHeteroNodes.size() == 1) {
            int hZ = g.nodes[ringHeteroNodes[0]].atomicNumber;
            if (hZ == 8 || hZ == 16) {
                std::set<int> cycleSet(ringCycle.begin(), ringCycle.end());
                std::set<int> fusionAtomSet;
                for (const auto &fb : fusionBonds) {
                    fusionAtomSet.insert(fb.first);
                    fusionAtomSet.insert(fb.second);
                }
                bool validPyranShape = true;
                int sp3NoOxo = 0;
                int exoOxo = 0;
                for (int u : ringCycle) {
                    if (u == ringHeteroNodes[0]) continue;
                    if (g.nodes[u].atomicNumber != 6) { validPyranShape = false; break; }
                    if (fusionAtomSet.count(u)) continue;
                    bool hasRingUnsat = false;
                    for (size_t k = 0; k < g.nodes[u].neighbors.size(); ++k) {
                        int v = g.nodes[u].neighbors[k];
                        if (cycleSet.count(v) && (g.nodes[u].bondOrders[k] == 2 || g.nodes[u].bondOrders[k] == 4)) {
                            hasRingUnsat = true;
                            break;
                        }
                    }
                    if (hasRingUnsat) continue;
                    bool hasExoChalc = false;
                    for (size_t k = 0; k < g.nodes[u].neighbors.size(); ++k) {
                        int v = g.nodes[u].neighbors[k];
                        if (!cycleSet.count(v) && g.nodes[u].bondOrders[k] == 2 &&
                            (g.nodes[v].atomicNumber == 8 || g.nodes[v].atomicNumber == 16) &&
                            g.nodes[v].neighbors.size() == 1) {
                            hasExoChalc = true;
                            break;
                        }
                    }
                    if (hasExoChalc) exoOxo++;
                    else sp3NoOxo++;
                }
                if (validPyranShape && sp3NoOxo <= 1 && (sp3NoOxo + exoOxo) >= 1 && (exoOxo >= 1)) {
                    outType = (hZ == 8) ? RingType::PYRAN : RingType::THIOPYRAN;
                    outNameRoot = (hZ == 8) ? "pyran" : "thiopyran";
                    return true;
                }
            }
        }
        if (!heteroAromatic) {
            outErrorMsg = "Saturated or partially unsaturated heterocycles are not yet supported; only the fully aromatic (maximally unsaturated) forms are supported in this phase.";
            return false;
        }
    }

    if (ringHeteroNodes.size() == 1) {
        int hNode = ringHeteroNodes[0];
        int hZ = g.nodes[hNode].atomicNumber;
        if (ringSize == 5 && hZ == 8) {
            outType = RingType::FURAN; outNameRoot = "furan"; return true;
        } else if (ringSize == 5 && hZ == 16) {
            outType = RingType::THIOPHENE; outNameRoot = "thiophene"; return true;
        } else if (ringSize == 5 && hZ == 34) {
            outType = RingType::SELENOPHENE; outNameRoot = "selenophene"; return true;
        } else if (ringSize == 5 && hZ == 52) {
            outType = RingType::TELLUROPHENE; outNameRoot = "tellurophene"; return true;
        } else if (ringSize == 5 && hZ == 7) {
            outType = RingType::PYRROLE; outNameRoot = "pyrrole"; return true;
        } else if (ringSize == 6 && hZ == 7) {
            outType = RingType::PYRIDINE; outNameRoot = "pyridine"; return true;
        } else if (ringSize == 6 && hZ == 15) {
            outType = RingType::PHOSPHININE; outNameRoot = "phosphinine"; return true;
        } else if (ringSize == 6 && (hZ == 8 || hZ == 16)) {
            bool hasExoChalc = false;
            std::set<int> cycleSet(ringCycle.begin(), ringCycle.end());
            for (int u : ringCycle) {
                for (size_t k = 0; k < g.nodes[u].neighbors.size(); ++k) {
                    int v = g.nodes[u].neighbors[k];
                    if (!cycleSet.count(v) && g.nodes[u].bondOrders[k] == 2 &&
                        (g.nodes[v].atomicNumber == 8 || g.nodes[v].atomicNumber == 16) &&
                        g.nodes[v].neighbors.size() == 1) {
                        hasExoChalc = true;
                        break;
                    }
                }
                if (hasExoChalc) break;
            }
            if (hasExoChalc) {
                outType = (hZ == 8) ? RingType::PYRAN : RingType::THIOPYRAN;
                outNameRoot = (hZ == 8) ? "pyran" : "thiopyran";
                return true;
            }
            outErrorMsg = "Heterocycles other than furan, thiophene, pyrrole, pyridine, pyrazole, oxazole, isoxazole, thiazole, isothiazole, imidazole, pyridazine, pyrimidine, and pyrazine are not supported in Phase 2.";
            return false;
        } else if (ringSize == 7) {
            if (isValidSevenMemberMancudeHeterocycle(g, ringCycle, ringHeteroNodes[0])) {
                if (hZ == 7) {
                    outType = RingType::AZEPINE; outNameRoot = "azepine"; return true;
                } else if (hZ == 8) {
                    outType = RingType::OXEPINE; outNameRoot = "oxepine"; return true;
                } else if (hZ == 16) {
                    outType = RingType::THIEPINE; outNameRoot = "thiepine"; return true;
                } else if (hZ == 34) {
                    outType = RingType::SELENEPINE; outNameRoot = "selenepine"; return true;
                } else if (hZ == 52) {
                    outType = RingType::TELLUREPINE; outNameRoot = "tellurepine"; return true;
                }
            }
        } else {
            if (tryGeneralHeterocycle(g, ringHeteroNodes, ringSize, outNameRoot)) {
                outType = RingType::GENERAL_HETEROCYCLE; return true;
            } else {
                outErrorMsg = "Heterocycles other than furan, thiophene, pyrrole, pyridine, pyrazole, oxazole, isoxazole, thiazole, isothiazole, imidazole, pyridazine, pyrimidine, and pyrazine are not supported in Phase 2.";
                return false;
            }
        }
    } else if (ringHeteroNodes.size() == 2) {
        int h1 = ringHeteroNodes[0];
        int h2 = ringHeteroNodes[1];
        int z1 = g.nodes[h1].atomicNumber;
        int z2 = g.nodes[h2].atomicNumber;
        auto getRingDist = [&](int u, int v) {
            int idxU = -1, idxV = -1;
            for (int i = 0; i < ringSize; ++i) {
                if (ringCycle[i] == u) idxU = i;
                if (ringCycle[i] == v) idxV = i;
            }
            if (idxU == -1 || idxV == -1) return -1;
            int diff = std::abs(idxU - idxV);
            return std::min(diff, ringSize - diff);
        };
        int dist = getRingDist(h1, h2);

        if (z1 == 7 && z2 == 7) {
            int h1Count = g.nodes[h1].totalH;
            int h2Count = g.nodes[h2].totalH;

            int h1Deg = g.nodes[h1].neighbors.size();
            int h2Deg = g.nodes[h2].neighbors.size();
            bool h1Pyrrole = (h1Count >= 1 || h1Deg == 3);
            bool h1Pyridine = (h1Deg == 2 && h1Count <= 0);
            bool h2Pyrrole = (h2Count >= 1 || h2Deg == 3);
            bool h2Pyridine = (h2Deg == 2 && h2Count <= 0);
            bool isAzole = (h1Pyrrole && h2Pyridine) || (h1Pyridine && h2Pyrrole);
            if (ringSize == 5 && dist == 1 && isAzole) {
                outType = RingType::PYRAZOLE; outNameRoot = "pyrazole"; return true;
            } else if (ringSize == 5 && dist == 2 && isAzole) {
                outType = RingType::IMIDAZOLE; outNameRoot = "imidazole"; return true;
            } else if (ringSize == 6 && dist == 1 && h1Count <= 0 && h2Count <= 0) {
                outType = RingType::PYRIDAZINE; outNameRoot = "pyridazine"; return true;
            } else if (ringSize == 6 && dist == 2 && h1Count <= 0 && h2Count <= 0) {
                outType = RingType::PYRIMIDINE; outNameRoot = "pyrimidine"; return true;
            } else if (ringSize == 6 && dist == 3 && h1Count <= 0 && h2Count <= 0) {
                outType = RingType::PYRAZINE; outNameRoot = "pyrazine"; return true;
            } else {
                if (tryGeneralHeterocycle(g, ringHeteroNodes, ringSize, outNameRoot)) {
                    outType = RingType::GENERAL_HETEROCYCLE; return true;
                } else {
                    outErrorMsg = "Heterocycles other than furan, thiophene, pyrrole, pyridine, pyrazole, oxazole, isoxazole, thiazole, isothiazole, imidazole, pyridazine, pyrimidine, and pyrazine are not supported in Phase 2.";
                    return false;
                }
            }
        } else if ((z1 == 8 && z2 == 7) || (z1 == 7 && z2 == 8)) {
            if (ringSize == 5 && dist == 1) {
                outType = RingType::ISOXAZOLE; outNameRoot = "isoxazole"; return true;
            } else if (ringSize == 5 && dist == 2) {
                outType = RingType::OXAZOLE; outNameRoot = "oxazole"; return true;
            } else {
                if (tryGeneralHeterocycle(g, ringHeteroNodes, ringSize, outNameRoot)) {
                    outType = RingType::GENERAL_HETEROCYCLE; return true;
                } else {
                    outErrorMsg = "Heterocycles other than furan, thiophene, pyrrole, pyridine, pyrazole, oxazole, isoxazole, thiazole, isothiazole, imidazole, pyridazine, pyrimidine, and pyrazine are not supported in Phase 2.";
                    return false;
                }
            }
        } else if ((z1 == 16 && z2 == 7) || (z1 == 7 && z2 == 16)) {
            if (ringSize == 5 && dist == 1) {
                outType = RingType::ISOTHIAZOLE; outNameRoot = "isothiazole"; return true;
            } else if (ringSize == 5 && dist == 2) {
                outType = RingType::THIAZOLE; outNameRoot = "thiazole"; return true;
            } else {
                if (tryGeneralHeterocycle(g, ringHeteroNodes, ringSize, outNameRoot)) {
                    outType = RingType::GENERAL_HETEROCYCLE; return true;
                } else {
                    outErrorMsg = "Heterocycles other than furan, thiophene, pyrrole, pyridine, pyrazole, oxazole, isoxazole, thiazole, isothiazole, imidazole, pyridazine, pyrimidine, and pyrazine are not supported in Phase 2.";
                    return false;
                }
            }
        } else if ((z1 == 34 && z2 == 7) || (z1 == 7 && z2 == 34)) {
            if (ringSize == 5 && dist == 1) {
                outType = RingType::ISOSELENAZOLE; outNameRoot = "isoselenazole"; return true;
            } else if (ringSize == 5 && dist == 2) {
                outType = RingType::SELENAZOLE; outNameRoot = "selenazole"; return true;
            } else {
                if (tryGeneralHeterocycle(g, ringHeteroNodes, ringSize, outNameRoot)) {
                    outType = RingType::GENERAL_HETEROCYCLE; return true;
                } else {
                    outErrorMsg = "Heterocycles other than furan, thiophene, pyrrole, pyridine, pyrazole, oxazole, isoxazole, thiazole, isothiazole, imidazole, pyridazine, pyrimidine, and pyrazine are not supported in Phase 2.";
                    return false;
                }
            }
        } else {
            if (tryGeneralHeterocycle(g, ringHeteroNodes, ringSize, outNameRoot)) {
                outType = RingType::GENERAL_HETEROCYCLE; return true;
            } else {
                outErrorMsg = "Heterocycles other than furan, thiophene, pyrrole, pyridine, pyrazole, oxazole, isoxazole, thiazole, isothiazole, imidazole, pyridazine, pyrimidine, and pyrazine are not supported in Phase 2.";
                return false;
            }
        }
    } else if (ringHeteroNodes.size() > 2) {
        if (tryGeneralHeterocycle(g, ringHeteroNodes, ringSize, outNameRoot)) {
            outType = RingType::GENERAL_HETEROCYCLE; return true;
        } else {
            outErrorMsg = "Heterocycles other than furan, thiophene, pyrrole, pyridine, pyrazole, oxazole, isoxazole, thiazole, isothiazole, imidazole, pyridazine, pyrimidine, and pyrazine are not supported in Phase 2.";
            return false;
        }
    }
    return false;
}

} // namespace ring_classifier_internal
