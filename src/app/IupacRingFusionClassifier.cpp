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

QString getFusionPrefixShared(RingType t) {
    if (t == RingType::BENZENE) return "benzo";
    if (t == RingType::FURAN) return "furo";
    if (t == RingType::THIOPHENE) return "thieno";
    if (t == RingType::SELENOPHENE) return "selenolo";
    if (t == RingType::TELLUROPHENE) return "tellurolo";
    if (t == RingType::PHOSPHININE) return "phosphinino";
    if (t == RingType::PYRIDINE) return "pyrido";
    if (t == RingType::PYRIMIDINE) return "pyrimido";
    if (t == RingType::PYRIDAZINE) return "pyridazino";
    if (t == RingType::PYRAZINE) return "pyrazino";
    if (t == RingType::OXAZOLE) return "oxazolo";
    if (t == RingType::ISOXAZOLE) return "isoxazolo";
    if (t == RingType::THIAZOLE) return "thiazolo";
    if (t == RingType::ISOTHIAZOLE) return "isothiazolo";
    if (t == RingType::SELENAZOLE) return "selenazolo";
    if (t == RingType::ISOSELENAZOLE) return "isoselenazolo";
    if (t == RingType::PYRROLE) return "pyrrolo";
    if (t == RingType::IMIDAZOLE) return "imidazo";
    if (t == RingType::PYRAZOLE) return "pyrazolo";
    if (t == RingType::CYCLOPENTADIENE) return "cyclopenta";
    if (t == RingType::CYCLOHEPTATRIENE) return "cyclohepta";
    if (t == RingType::AZEPINE) return "azepino";
    if (t == RingType::OXEPINE) return "oxepino";
    if (t == RingType::THIEPINE) return "thiepino";
    if (t == RingType::SELENEPINE) return "selenepino";
    if (t == RingType::TELLUREPINE) return "tellurepino";
    if (t == RingType::PYRAN) return "pyrano";
    if (t == RingType::THIOPYRAN) return "thiopyrano";
    // KNOWN GAP (hydro-prefix fused-ring plan, final whole-branch review):
    // these 10 entries (Task 1) name a saturated heterocyclic fusion
    // component via its OWN dedicated retained-name/fusion-prefix (e.g.
    // "piperidino", a real PIN "benzo[2,1-b]piperidino[3,4-e]pyridine" --
    // confirmed real driver output, pinned in tests/iupac_namer_test.cpp).
    // Task 3's own comment two sections below states the opposite general
    // principle for all-carbon rings: real IUPAC names a saturated
    // component via its MANCUDE parent plus a hydro-prefix, not a
    // dedicated "cyclohexano"-style saturated fusion grammar -- the SAME
    // P-25.3.1.3/P-31.1.4.2.4 rule applies to heterocycles too, meaning
    // the real PIN for e.g. the piperidine case above may actually be a
    // hydro-prefixed pyrido name instead. The Task 1 brief's own Step 5
    // asked for these specific word forms to be verified against
    // BlueBookV2.md; that verification was never actually recorded
    // (confirmed by the final whole-branch review -- the ledger/report
    // only show the word forms being read off existing irregular-stem
    // entries elsewhere in this same table, not independently checked
    // against Blue Book text for THIS specific saturated-heterocycle-as-
    // fusion-component case). "piperidino" is also the standard
    // substituent prefix for piperidin-1-yl, so a name using it as a
    // FUSION component is additionally ambiguous to a reader. No real
    // corpus molecule reaching this code path was found during this
    // plan's own search budget (Task 1's test molecules are synthetic).
    // Real fix: reclassify these saturated heterocycles to their mancude
    // parent (PIPERIDINE -> PYRIDINE, etc.) for naming identity, same as
    // Task 3's all-carbon mechanism, tracking real saturation separately
    // as hydro-locants -- a separate, scoped follow-on task, not fixed
    // here.
    if (t == RingType::PIPERIDINE) return "piperidino";
    if (t == RingType::PYRROLIDINE) return "pyrrolidino";
    if (t == RingType::TETRAHYDROFURAN) return "tetrahydrofuro";
    if (t == RingType::TETRAHYDROTHIOPHENE) return "tetrahydrothieno";
    if (t == RingType::PYRAZOLIDINE) return "pyrazolidino";
    if (t == RingType::ISOXAZOLIDINE) return "isoxazolidino";
    if (t == RingType::ISOTHIAZOLIDINE) return "isothiazolidino";
    if (t == RingType::IMIDAZOLIDINE) return "imidazolidino";
    if (t == RingType::OXAZOLIDINE) return "oxazolidino";
    if (t == RingType::THIAZOLIDINE) return "thiazolidino";
    if (t == RingType::PIPERAZINE) return "piperazino";
    if (t == RingType::MORPHOLINE) return "morpholino";
    if (t == RingType::THIOMORPHOLINE) return "thiomorpholino";
    if (t == RingType::CYCLOALKANE) return "cyclohexano";
    if (t == RingType::CYCLOALKENE) return "cyclohexeno";
    return "";
}

QString getBaseNameShared(RingType t) {
    if (t == RingType::BENZENE) return "benzene";
    if (t == RingType::FURAN) return "furan";
    if (t == RingType::THIOPHENE) return "thiophene";
    if (t == RingType::SELENOPHENE) return "selenophene";
    if (t == RingType::TELLUROPHENE) return "tellurophene";
    if (t == RingType::PHOSPHININE) return "phosphinine";
    if (t == RingType::PYRIDINE) return "pyridine";
    if (t == RingType::PYRIMIDINE) return "pyrimidine";
    if (t == RingType::PYRIDAZINE) return "pyridazine";
    if (t == RingType::PYRAZINE) return "pyrazine";
    if (t == RingType::OXAZOLE) return "oxazole";
    if (t == RingType::ISOXAZOLE) return "isoxazole";
    if (t == RingType::THIAZOLE) return "thiazole";
    if (t == RingType::ISOTHIAZOLE) return "isothiazole";
    if (t == RingType::SELENAZOLE) return "selenazole";
    if (t == RingType::ISOSELENAZOLE) return "isoselenazole";
    if (t == RingType::PYRROLE) return "pyrrole";
    if (t == RingType::IMIDAZOLE) return "imidazole";
    if (t == RingType::PYRAZOLE) return "pyrazole";
    if (t == RingType::CYCLOPENTADIENE) return "cyclopentadiene";
    if (t == RingType::CYCLOHEPTATRIENE) return "cycloheptatriene";
    if (t == RingType::AZEPINE) return "azepine";
    if (t == RingType::OXEPINE) return "oxepine";
    if (t == RingType::THIEPINE) return "thiepine";
    if (t == RingType::SELENEPINE) return "selenepine";
    if (t == RingType::TELLUREPINE) return "tellurepine";
    if (t == RingType::PYRAN) return "pyran";
    if (t == RingType::THIOPYRAN) return "thiopyran";
    if (t == RingType::PIPERIDINE) return "piperidine";
    if (t == RingType::PYRROLIDINE) return "pyrrolidine";
    if (t == RingType::TETRAHYDROFURAN) return "tetrahydrofuran";
    if (t == RingType::TETRAHYDROTHIOPHENE) return "tetrahydrothiophene";
    if (t == RingType::PYRAZOLIDINE) return "pyrazolidine";
    if (t == RingType::ISOXAZOLIDINE) return "isoxazolidine";
    if (t == RingType::ISOTHIAZOLIDINE) return "isothiazolidine";
    if (t == RingType::IMIDAZOLIDINE) return "imidazolidine";
    if (t == RingType::OXAZOLIDINE) return "oxazolidine";
    if (t == RingType::THIAZOLIDINE) return "thiazolidine";
    if (t == RingType::PIPERAZINE) return "piperazine";
    if (t == RingType::MORPHOLINE) return "morpholine";
    if (t == RingType::THIOMORPHOLINE) return "thiomorpholine";
    if (t == RingType::CYCLOALKANE) return "cyclohexane";
    if (t == RingType::CYCLOALKENE) return "cyclohexene";
    return "";
}

// Classifies a fused-ring heterocycle component's MANCUDE identity purely
// from ring size and heteroatom composition/positions -- real bond orders
// and hydrogen counts play no part, unlike classifyMonocyclicHeteroRing
// (which decides mancude-vs-saturated from the real structure and is left
// unchanged for its existing callers). This is the heteroatom analogue of
// the all-carbon ring's forced-BENZENE trick (Hydro-prefix fused-ring
// plan, Task 3), extended to a genuinely saturated heterocycle (PIPERIDINE,
// azepane, etc.) fused alongside a hydro-reclassified all-carbon ring in
// the same system -- real saturation is tracked separately by the caller's
// own hydro-prefix mechanism, not by this function.
//
// Scoped to exactly the six supported shapes (Mixed hydro-prefix and
// heterocycle saturation plan, Section 2): single N in a 6-ring (pyridine),
// single N or O in a 7-ring (azepine/oxepine), single N in an 8-ring
// (azocine), two N's in a 7-ring (1,4-diazepine), and an O+S pair in a
// 5-ring (1,3-oxathiole). Anything else returns false so the caller's
// existing rejection stands.
bool classifyMancudeFusionComponent(const Graph &g, const std::vector<int> &ringHeteroNodes,
                                            int ringSize, const std::vector<int> &ringCycle,
                                            RingType &outType, QString &outNameRoot,
                                            bool allowPyrazine) {
    if (ringHeteroNodes.size() == 1) {
        int z = g.nodes[ringHeteroNodes[0]].atomicNumber;
        if (ringSize == 5 && z == 7) { outType = RingType::PYRROLE; outNameRoot = "pyrrole"; return true; }
        if (ringSize == 6 && z == 7) { outType = RingType::PYRIDINE; outNameRoot = "pyridine"; return true; }
        if (ringSize == 6 && z == 8) { outType = RingType::PYRAN; outNameRoot = "pyran"; return true; }
        if (ringSize == 6 && z == 16) { outType = RingType::THIOPYRAN; outNameRoot = "thiopyran"; return true; }
        if (ringSize == 7 && z == 7) { outType = RingType::AZEPINE; outNameRoot = "azepine"; return true; }
        if (ringSize == 7 && z == 8) { outType = RingType::OXEPINE; outNameRoot = "oxepine"; return true; }
        if (ringSize == 7 && z == 16) { outType = RingType::THIEPINE; outNameRoot = "thiepine"; return true; }
        if (ringSize == 8 && z == 7) {
            outNameRoot = buildCanonicalGeneralHeterocycleName(g, ringCycle, ringHeteroNodes);
            if (outNameRoot.isEmpty()) return false;
            outType = RingType::GENERAL_HETEROCYCLE;
            return true;
        }
    } else if (ringHeteroNodes.size() == 2) {
        if (ringSize == 7) {
            bool bothN = true;
            for (int n : ringHeteroNodes) if (g.nodes[n].atomicNumber != 7) bothN = false;
            if (bothN) {
                outNameRoot = buildCanonicalGeneralHeterocycleName(g, ringCycle, ringHeteroNodes);
                if (outNameRoot.isEmpty()) return false;
                outType = RingType::GENERAL_HETEROCYCLE;
                return true;
            }
        } else if (ringSize == 5) {
            std::set<int> zs;
            for (int n : ringHeteroNodes) zs.insert(g.nodes[n].atomicNumber);
            if (zs.size() == 2 && zs.count(8) && zs.count(16)) {
                outNameRoot = buildCanonicalGeneralHeterocycleName(g, ringCycle, ringHeteroNodes);
                if (outNameRoot.isEmpty()) return false;
                outType = RingType::GENERAL_HETEROCYCLE;
                return true;
            }
        } else if (ringSize == 6) {
            // Theme 4 (partially/fully saturated monocyclic heterocycles):
            // an N,N pair at a 1,2-/1,3-relationship has no retained
            // saturated name (pyridazine/pyrimidine themselves ARE the
            // mancude parent a hexahydro-prefix cites; the 1,4-pair already
            // has one -- piperazine -- via classifyMonocyclicHeteroRing's
            // own allSingleInRing branch, so sep==3 is deliberately not
            // added here). An O,N or S,N pair at the same relationship
            // takes a different, systematic route instead (the real PIN
            // "1,3-oxazinane" is a direct Hantzsch-Widman saturated name,
            // not a hydro-prefixed mancude parent) -- handled earlier in
            // classifyMonocyclicHeteroRing's own allSingleInRing branch,
            // never reaching this function.
            int z1 = g.nodes[ringHeteroNodes[0]].atomicNumber;
            int z2 = g.nodes[ringHeteroNodes[1]].atomicNumber;
            bool isNN = (z1 == 7 && z2 == 7);
            if (isNN) {
                int idx0 = -1, idx1 = -1;
                for (int i = 0; i < ringSize; ++i) {
                    if (ringCycle[i] == ringHeteroNodes[0]) idx0 = i;
                    if (ringCycle[i] == ringHeteroNodes[1]) idx1 = i;
                }
                int d = std::abs(idx0 - idx1);
                int sep = std::min(d, ringSize - d);
                if (sep == 1) { outType = RingType::PYRIDAZINE; outNameRoot = "pyridazine"; return true; }
                if (sep == 2) { outType = RingType::PYRIMIDINE; outNameRoot = "pyrimidine"; return true; }
                if (allowPyrazine && sep == 3) { outType = RingType::PYRAZINE; outNameRoot = "pyrazine"; return true; }
            }
        }
    }
    return false;
}

// Picks the pyrrolic/amine nitrogen (both ring-internal bonds single, or NH/deg-3
// fallback for aromatic order-4 rings) in a 2-nitrogen 5-membered azole/azoline ring.
int pickAzolePyrrolicNitrogen(const Graph &g, const std::vector<int> &ringCycle, int h0, int h1) {
    int n = static_cast<int>(ringCycle.size());
    auto countSingleRingBonds = [&](int target) -> int {
        int cnt = 0;
        for (int i = 0; i < n; ++i) {
            if (ringCycle[i] != target) continue;
            int prev = ringCycle[(i - 1 + n) % n];
            int next = ringCycle[(i + 1) % n];
            for (const auto &gb : g.bonds) {
                if (((gb.u == target && gb.v == prev) || (gb.u == prev && gb.v == target) ||
                     (gb.u == target && gb.v == next) || (gb.u == next && gb.v == target)) &&
                    gb.order == 1) {
                    cnt++;
                }
            }
            break;
        }
        return cnt;
    };
    int s0 = countSingleRingBonds(h0);
    int s1 = countSingleRingBonds(h1);
    if (s0 == 2 && s1 != 2) return h0;
    if (s1 == 2 && s0 != 2) return h1;
    if (g.nodes[h0].totalH >= 1 || g.nodes[h0].neighbors.size() == 3) return h0;
    return h1;
}

QString formatMonocyclicHydroPrefix(const std::vector<int> &hydroNodes,
                                           const std::map<int, int> &graphIdToLocant,
                                           int ringSize,
                                           const QString &baseNameRoot,
                                           QString &outErrorMsg) {
    if (hydroNodes.empty()) return "";
    std::vector<int> hydroLocs;
    hydroLocs.reserve(hydroNodes.size());
    for (int node : hydroNodes) {
        auto it = graphIdToLocant.find(node);
        if (it == graphIdToLocant.end()) {
            outErrorMsg = "Failed to compute locant for hydro-prefix position.";
            return "";
        }
        hydroLocs.push_back(it->second);
    }
    std::sort(hydroLocs.begin(), hydroLocs.end());
    QString countWord;
    switch (hydroLocs.size()) {
        case 2: countWord = "di"; break;
        case 4: countWord = "tetra"; break;
        case 6: countWord = "hexa"; break;
        default:
            outErrorMsg = "Unsupported hydro-prefix position count.";
            return "";
    }
    QString sep = (!baseNameRoot.isEmpty() && baseNameRoot[0].isDigit()) ? "-" : "";
    if (static_cast<int>(hydroLocs.size()) == ringSize) {
        return countWord + "hydro" + sep;
    }
    QStringList locQList;
    for (int l : hydroLocs) locQList.append(QString::number(l));
    return locQList.join(",") + "-" + countWord + "hydro" + sep;
}

QString formatDihydroPyranIndicatedStem(const std::vector<int> &hydroNodes,
                                               const std::map<int, int> &graphIdToLocant,
                                               const QString &baseNameRoot,
                                               QString &outErrorMsg,
                                               const std::set<int> *preferredIndicatedHNodes) {
    std::vector<int> locs;
    locs.reserve(hydroNodes.size());
    for (int node : hydroNodes) {
        auto it = graphIdToLocant.find(node);
        if (it == graphIdToLocant.end()) {
            outErrorMsg = "Failed to compute locant for dihydropyran position.";
            return "";
        }
        locs.push_back(it->second);
    }
    int indH = 0;
    if (preferredIndicatedHNodes) {
        for (int node : hydroNodes) {
            if (!preferredIndicatedHNodes->count(node)) continue;
            int loc = graphIdToLocant.at(node);
            if ((loc == 2 || loc == 4 || loc == 6) && (indH == 0 || loc < indH)) {
                indH = loc;
            }
        }
    }
    std::sort(locs.begin(), locs.end());
    if (indH == 0) {
        for (int l : locs) {
            if (l == 2 || l == 4 || l == 6) {
                indH = l;
                break;
            }
        }
    }
    if ((locs.size() != 1 && locs.size() != 3) || indH == 0) {
        outErrorMsg = "Unsupported dihydropyran hydrogenation pattern.";
        return "";
    }
    if (locs.size() == 1) {
        return QString::number(indH) + "H-" + baseNameRoot;
    }
    QStringList hydroLocStrs;
    for (int l : locs) {
        if (l == indH) continue;
        hydroLocStrs.append(QString::number(l));
    }
    return hydroLocStrs.join(",") + "-dihydro-" + QString::number(indH) + "H-" + baseNameRoot;
}

// Candidate hydro/indicated-H split for a mancude-reclassified fused-ring
// heterocycle component (ring C), given its full ordered cycle and the two
// bridgehead atoms it shares with the adjacent (always-aromatic) ring.
//
// Key insight (Mixed hydro-prefix and heterocycle saturation plan, Section
// 2): a bridgehead's two bonds into its aromatic neighbor ring already sum
// to exactly 3 bond-order-units in any Kekule structure of that neighbor
// (one single + one double), so a carbon bridgehead's THIRD bond -- the one
// into this ring -- is always forced single, regardless of which Kekule
// structure the neighbor ring takes. The bridgehead therefore never
// participates in this ring's own double-bond matching; neither does a
// divalent heteroatom (O/S/Se/Te), whose two ring bonds are always single
// since its valence is already satisfied by them alone. Both kinds of atom
// keep the same H count (zero) whether the ring is mancude or fully
// saturated, so neither ever needs a hydro-prefix citation.
// Everything else (C, N, and other valence>=3 ring atoms) CAN carry a ring
// double bond, so walking the span between the two bridgeheads and
// splitting it at every divalent-heteroatom boundary gives one or more
// maximal "participant" runs. A run of even length admits a perfect
// matching (no indicated hydrogen needed; all its atoms gain one H each --
// standard "dihydro"-per-position hydro-prefix accounting -- when really
// saturated). A run of odd length always leaves exactly one atom unmatched
// in any maximum matching; real precedent (1H-azepine, the 1H-1,4-diazepine
// tautomer) confirms the valid unmatched positions are exactly the
// alternating ones counted from either end of the run (indices 0,2,4,...).
// Those are returned as this run's indicated-H candidates; the caller tries
// each and keeps whichever produces the lowest overall locants (plan
// Section 3) -- this function does not pick a winner itself.

static std::set<int> collectRingInternalDoubleNodes(
    const Graph &g, const std::vector<int> &ringCycle) {
    // Atoms carrying a ring-internal double bond are already unsaturation endpoints
    // and split adjacent saturated spans cleanly (e.g. diazepine imine/pyrimidine carbons).
    std::set<int> internalDoubleNodes;
    int n = static_cast<int>(ringCycle.size());
    for (int idx = 0; idx < n; ++idx) {
        int node = ringCycle[idx];
        int prev = ringCycle[(idx - 1 + n) % n];
        int next = ringCycle[(idx + 1) % n];
        for (size_t k = 0; k < g.nodes[node].neighbors.size(); ++k) {
            int nei = g.nodes[node].neighbors[k];
            if ((nei == prev || nei == next) && g.nodes[node].bondOrders[k] == 2) {
                internalDoubleNodes.insert(node);
                break;
            }
        }
    }
    return internalDoubleNodes;
}

RingCHydrogenationCandidates computeRingCHydrogenationCandidates(
    const Graph &g, const std::vector<int> &ringCycle, int bridgehead1, int bridgehead2) {
    RingCHydrogenationCandidates result;
    int n = static_cast<int>(ringCycle.size());
    int idx1 = -1, idx2 = -1;
    for (int i = 0; i < n; ++i) {
        if (ringCycle[i] == bridgehead1) idx1 = i;
        if (ringCycle[i] == bridgehead2) idx2 = i;
    }
    if (idx1 < 0 || idx2 < 0) return result;

    bool adjacentForward = (idx2 == (idx1 + 1) % n);
    bool adjacentBackward = (idx1 == (idx2 + 1) % n);
    std::vector<int> span; // non-bridgehead atoms, the long way around from bridgehead1 to bridgehead2
    if (adjacentForward) {
        for (int i = (idx1 - 1 + n) % n; i != idx2; i = (i - 1 + n) % n) span.push_back(ringCycle[i]);
    } else if (adjacentBackward) {
        for (int i = (idx1 + 1) % n; i != idx2; i = (i + 1) % n) span.push_back(ringCycle[i]);
    } else {
        // The two bridgeheads must share the fusion edge directly; anything
        // else isn't the simple ortho-fusion shape this is scoped for.
        return result;
    }

    const std::set<int> internalDoubleNodes = collectRingInternalDoubleNodes(g, ringCycle);
    std::vector<std::vector<int>> runs;
    std::vector<int> currentRun;
    for (int node : span) {
        int z = g.nodes[node].atomicNumber;
        bool isDivalentBoundary = (z == 8 || z == 16 || z == 34 || z == 52) || internalDoubleNodes.count(node);
        if (isDivalentBoundary) {
            if (!currentRun.empty()) { runs.push_back(currentRun); currentRun.clear(); }
        } else {
            currentRun.push_back(node);
        }
    }
    if (!currentRun.empty()) runs.push_back(currentRun);

    for (const auto &run : runs) {
        int m = static_cast<int>(run.size());
        if (m % 2 == 0) {
            for (int node : run) result.hydroNodes.push_back(node);
        } else {
            std::vector<int> candidates;
            for (int i = 0; i < m; i += 2) candidates.push_back(run[i]);
            result.oddRuns.push_back(run);
            result.indicatedHCandidates.push_back(candidates);
        }
    }
    result.success = true;
    return result;
}

RingCHydrogenationCandidates computeRingCHydrogenationCandidatesMulti(
    const Graph &g, const std::vector<int> &ringCycle, const std::set<int> &allBridgeheads) {
    RingCHydrogenationCandidates result;
    int n = static_cast<int>(ringCycle.size());
    if (n == 0) return result;
    const std::set<int> internalDoubleNodes = collectRingInternalDoubleNodes(g, ringCycle);
    auto isBoundary = [&](int node) {
        if (allBridgeheads.count(node) || internalDoubleNodes.count(node)) return true;
        int z = g.nodes[node].atomicNumber;
        return z == 8 || z == 16 || z == 34 || z == 52;
    };
    int startIdx = -1;
    for (int i = 0; i < n; ++i) {
        if (isBoundary(ringCycle[i])) {
            startIdx = i;
            break;
        }
    }
    if (startIdx < 0) return result;

    std::vector<std::vector<int>> runs;
    std::vector<int> currentRun;
    for (int step = 1; step <= n; ++step) {
        int node = ringCycle[(startIdx + step) % n];
        if (isBoundary(node)) {
            if (!currentRun.empty()) {
                runs.push_back(currentRun);
                currentRun.clear();
            }
        } else {
            currentRun.push_back(node);
        }
    }
    if (!currentRun.empty()) runs.push_back(currentRun);

    for (const auto &run : runs) {
        int m = static_cast<int>(run.size());
        if (m % 2 == 0) {
            for (int node : run) result.hydroNodes.push_back(node);
        } else {
            std::vector<int> candidates;
            for (int i = 0; i < m; i += 2) candidates.push_back(run[i]);
            result.oddRuns.push_back(run);
            result.indicatedHCandidates.push_back(candidates);
        }
    }
    result.success = true;
    return result;
}

