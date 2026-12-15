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
static int p44_2_1_c_rank(int z) {
    switch (z) {
        case  9: return 0;  // F
        case 17: return 1;  // Cl
        case 35: return 2;  // Br
        case 53: return 3;  // I
        case  8: return 4;  // O
        case 16: return 5;  // S
        case 34: return 6;  // Se
        case 52: return 7;  // Te
        case 15: return 8;  // P
        case 33: return 9;  // As
        case 51: return 10; // Sb
        case 83: return 11; // Bi
        case 14: return 12; // Si
        case 32: return 13; // Ge
        case 50: return 14; // Sn
        case 82: return 15; // Pb
        case  5: return 16; // B
        case 13: return 17; // Al
        case 31: return 18; // Ga
        case 49: return 19; // In
        case 81: return 20; // Tl
        default: return 99; // unsupported / not in sequence
    }
}

static int p44_2_1_g_rank(int z) {
    switch (z) {
        case  9: return 0;  // F
        case 17: return 1;  // Cl
        case 35: return 2;  // Br
        case 53: return 3;  // I
        case  8: return 4;  // O
        case 16: return 5;  // S
        case 34: return 6;  // Se
        case 52: return 7;  // Te
        case  7: return 8;  // N
        case 15: return 9;  // P
        case 33: return 10; // As
        case 51: return 11; // Sb
        case 83: return 12; // Bi
        case 14: return 13; // Si
        case 32: return 14; // Ge
        case 50: return 15; // Sn
        case 82: return 16; // Pb
        case  5: return 17; // B
        case 13: return 18; // Al
        case 31: return 19; // Ga
        case 49: return 20; // In
        case 81: return 21; // Tl
        default: return 99; // unsupported / not in sequence
    }
}

// P-44.2.1 / P-44.4.1 / FR-2.3 tie-break: reconstructs cyclic traversal order for a simple
// monocyclic ring and computes its canonical (lowest) heteroatom locant set under all
// 2 * ringSize candidate numberings.
static std::vector<int> getCanonicalHeteroatomLocants(const Graph &g, const std::set<int> &ringNodes) {
    int ringSize = static_cast<int>(ringNodes.size());
    if (ringSize < 3) return {};

    // Validate simple monocycle: every ring atom must have exactly 2 ring-internal neighbors
    for (int n : ringNodes) {
        int deg = 0;
        for (int nei : g.nodes[n].neighbors) {
            if (ringNodes.count(nei)) deg++;
        }
        if (deg != 2) return {};
    }

    // Reconstruct cyclic traversal order
    std::vector<int> ringCycle;
    int startNode = *ringNodes.begin();
    int current = startNode;
    int previous = -1;
    for (int step = 0; step < ringSize; ++step) {
        ringCycle.push_back(current);
        int nextNode = -1;
        for (int nei : g.nodes[current].neighbors) {
            if (ringNodes.count(nei) && nei != previous) {
                nextNode = nei;
                break;
            }
        }
        if (nextNode == -1) return {};
        previous = current;
        current = nextNode;
    }
    if (static_cast<int>(ringCycle.size()) != ringSize) return {};
    if (current != startNode) return {};

    std::set<int> visited(ringCycle.begin(), ringCycle.end());
    if (static_cast<int>(visited.size()) != ringSize) return {};

    // Try all 2 * ringSize candidate numberings (rotations & directions)
    bool hasBest = false;
    std::vector<int> bestLocs;
    for (int st = 0; st < ringSize; ++st) {
        for (int dir = 0; dir < 2; ++dir) {
            std::vector<int> candLocs;
            for (int i = 0; i < ringSize; ++i) {
                int pos = (dir == 0) ? (st + i) % ringSize : (st - i + ringSize) % ringSize;
                int node = ringCycle[pos];
                if (g.nodes[node].atomicNumber != 6) {
                    candLocs.push_back(i + 1);
                }
            }
            if (!hasBest || candLocs < bestLocs) {
                bestLocs = candLocs;
                hasBest = true;
            }
        }
    }
    return bestLocs;
}

// P-44.2.1 tie-break comparison for two candidate rings.
// Returns: 1 if ring1 wins (is senior), -1 if ring2 wins, 0 if tied through all criteria.
// Both rings are assumed to be parent-eligible (pass isParentEligible) for this use case.
// Implements criteria (a) through (g) from Blue Book P-44.2.1 in order, stopping at first distinction.
int compareRingSeniority(const Graph &g, const std::set<int> &ring1, const std::set<int> &ring2) {
    // Criterion (a): is a heterocycle
    bool r1_hasHetero = false, r2_hasHetero = false;
    for (int n : ring1) {
        if (g.nodes[n].atomicNumber != 6) { r1_hasHetero = true; break; }
    }
    for (int n : ring2) {
        if (g.nodes[n].atomicNumber != 6) { r2_hasHetero = true; break; }
    }
    // Since both rings passed isParentEligible, both must have at least one heteroatom
    // OR an exocyclic double/triple to O/N/S. But isParentEligible returns true for
    // exocyclic double/triple to O/N/S even on a carbocycle. However, for true rings
    // (SSSR rings), the exocyclic double bond check in isParentEligible is meant
    // for cases like cyclohexene (C=C exocyclic to the ring carbon). But in the
    // disjoint-ring context, we're dealing with the rings themselves.
    // For criterion (a), we need to check if the ring IS a heterocycle (has a
    // heteroatom in the ring itself).
    if (r1_hasHetero != r2_hasHetero) {
        return r1_hasHetero ? 1 : -1; // heterocycle > carbocycle
    }
    if (!r1_hasHetero && !r2_hasHetero) {
        // Both carbocycles - (a) doesn't distinguish
    }

    // Criterion (b): has at least one nitrogen atom
    bool r1_hasN = false, r2_hasN = false;
    for (int n : ring1) {
        if (g.nodes[n].atomicNumber == 7) { r1_hasN = true; break; }
    }
    for (int n : ring2) {
        if (g.nodes[n].atomicNumber == 7) { r2_hasN = true; break; }
    }
    if (r1_hasN != r2_hasN) {
        return r1_hasN ? 1 : -1; // has N > no N
    }

    // Criterion (c): has at least one heteroatom (in the absence of nitrogen)
    // that occurs earlier in the sequence F > Cl > Br > I > O > S > Se > Te > P > As > Sb > Bi > Si > Ge > Sn > Pb > B > Al > Ga > In > Tl
    // Only applies if both have the same nitrogen status (both have N or both don't)
    if (!r1_hasN && !r2_hasN) {
        // Find the earliest-ranked heteroatom in each ring
        int r1_earliest = 99, r2_earliest = 99;
        for (int n : ring1) {
            int z = g.nodes[n].atomicNumber;
            if (z != 6) {
                int rank = p44_2_1_c_rank(z);
                if (rank < r1_earliest) r1_earliest = rank;
            }
        }
        for (int n : ring2) {
            int z = g.nodes[n].atomicNumber;
            if (z != 6) {
                int rank = p44_2_1_c_rank(z);
                if (rank < r2_earliest) r2_earliest = rank;
            }
        }
        if (r1_earliest != r2_earliest) {
            return (r1_earliest < r2_earliest) ? 1 : -1;
        }
    }

    // Criterion (d): has the greater number of rings
    // In this code path, both rings are monocyclic SSSR rings, so both have exactly 1 ring
    // This will always be a tie for disjoint monocyclic rings
    // int r1_rings = 1, r2_rings = 1; // always equal for this use case

    // Criterion (e): has the greater number of skeletal atoms
    size_t r1_size = ring1.size();
    size_t r2_size = ring2.size();
    if (r1_size != r2_size) {
        return (r1_size > r2_size) ? 1 : -1;
    }

    // Criterion (f): has the greater number of heteroatoms of any kind
    int r1_numHetero = 0, r2_numHetero = 0;
    for (int n : ring1) {
        if (g.nodes[n].atomicNumber != 6) r1_numHetero++;
    }
    for (int n : ring2) {
        if (g.nodes[n].atomicNumber != 6) r2_numHetero++;
    }
    if (r1_numHetero != r2_numHetero) {
        return (r1_numHetero > r2_numHetero) ? 1 : -1;
    }

    // Criterion (g): has the greater number of heteroatoms occurring earlier in the sequence
    // F > Cl > Br > I > O > S > Se > Te > N > P > As > Sb > Bi > Si > Ge > Sn > Pb > B > Al > Ga > In > Tl
    // Count heteroatoms at each rank level for each ring, compare from most senior
    int r1_heteroAtRank[99] = {0}; // initialize to 0
    int r2_heteroAtRank[99] = {0};
    for (int n : ring1) {
        int z = g.nodes[n].atomicNumber;
        if (z != 6) {
            int rank = p44_2_1_g_rank(z);
            if (rank < 99) r1_heteroAtRank[rank]++;
        }
    }
    for (int n : ring2) {
        int z = g.nodes[n].atomicNumber;
        if (z != 6) {
            int rank = p44_2_1_g_rank(z);
            if (rank < 99) r2_heteroAtRank[rank]++;
        }
    }
    // Compare from rank 0 (most senior) upwards
    for (int rank = 0; rank < 99; rank++) {
        if (r1_heteroAtRank[rank] != r2_heteroAtRank[rank]) {
            return (r1_heteroAtRank[rank] > r2_heteroAtRank[rank]) ? 1 : -1;
        }
    }

    // Criterion (h): lowest locants for heteroatoms as a set (P-44.2.1 / P-44.4.1 / FR-2.3)
    // The ring whose heteroatoms occupy the lowest locant set (first point of difference,
    // ascending) is senior.
    std::vector<int> r1_locs = getCanonicalHeteroatomLocants(g, ring1);
    std::vector<int> r2_locs = getCanonicalHeteroatomLocants(g, ring2);
    if (!r1_locs.empty() && !r2_locs.empty()) {
        if (r1_locs < r2_locs) return 1;
        if (r2_locs < r1_locs) return -1;
    }

    // All criteria exhausted, still tied
    return 0;
}

// P-22.2.2.1.6: For 6-membered rings, find least-senior heteroatom present.
// Group A (O,S,Se,Te,Bi) and Group B (N,Si,Ge,Sn,Pb) -> mancude stem '-ine'.
// Group C (P,As,Sb,B) -> mancude stem '-inine'.

static QString hwSixMemberStem(const std::vector<int> &heteroAtomicNumbers) {
    // Find the element with the highest (least-senior) rank
    int leastSeniorRank = -1;
    int leastSeniorZ = -1;
    for (int z : heteroAtomicNumbers) {
        int r = hwSeniorityRank(z);
        if (r > leastSeniorRank) {
            leastSeniorRank = r;
            leastSeniorZ = z;
        }
    }
    // Group C elements: P(15), As(33), Sb(51), B(5)
    if (leastSeniorZ == 15 || leastSeniorZ == 33 || leastSeniorZ == 51 || leastSeniorZ == 5) {
        return "inine";
    }
    // Group A: O,S,Se,Te,Bi; Group B: N,Si,Ge,Sn,Pb -- both use '-ine'
    return "ine";
}

// P-22.2.2.1.5.1 / Table 2.5: General Hantzsch-Widman stem selection for ring sizes 3-10.
// Returns the mancude (unsaturated) or saturated stem for the given ring size and
// heteroatom composition, per the caller's own `saturated` flag. Verified against
// Blue Book Table 2.5 and specific PIN examples:
//   size 3: unsaturated "irine" (all-N) / "irene" (otherwise); saturated "iridine"
//           (any N present, e.g. aziridine/oxaziridine) / "irane" (no N, e.g.
//           oxirane/thiirane)
//   size 4: unsaturated "ete" (always); saturated "etidine" (any N present, e.g.
//           azetidine) / "etane" (no N, e.g. oxetane/thietane)
//   size 5: unsaturated "ole" (always); saturated "olidine" (any N present, e.g.
//           pyrrolidine/oxazolidine) / "olane" (no N, e.g. dioxolane/dithiolane)
//   size 6: delegates to hwSixMemberStem (ine/inine by least-senior element) for
//           the unsaturated form; the saturated form is left to this file's own
//           retained-name RingTypes (piperidine, piperazine, morpholine, dioxane,
//           ...) rather than a systematic fallback here, since the exact
//           systematic saturated 6-ring suffix spelling for an UNretained
//           combination is not yet confirmed against a PIN example.
//   size 7: "epine" / saturated "epane" (azepine/azepane)
//   size 8: "ocine" / saturated "ocane" (diazocine/azocane)
//   size 9: "onine" / saturated "onane" (dioxonine/azonane)
//   size 10: "ecine" / saturated "ecane" (diazecine/azecane)
// For any other size, returns empty string (caller must guard against this).
QString hwGeneralRingStem(int ringSize, const std::vector<int> &heteroAtomicNumbers, bool saturated) {
    bool anyN = false;
    for (int z : heteroAtomicNumbers) {
        if (z == 7) { anyN = true; break; }
    }
    switch (ringSize) {
        case 3: {
            if (saturated) return anyN ? "iridine" : "irane";
            // P-22.2.2.1.5.1: stem 'irine' is used in place of 'irene' for rings ONLY containing
            // nitrogen heteroatoms. Mixed composition (e.g. O+N) still uses '-irene'.
            if (heteroAtomicNumbers.empty()) return "irene"; // safety: no heteroatoms -> default
            for (int z : heteroAtomicNumbers) {
                if (z != 7) return "irene"; // 7 = nitrogen
            }
            return "irine";
        }
        case 4: return saturated ? (anyN ? "etidine" : "etane") : "ete";   // Confirmed by PINs: oxete, azete, azetidine, oxetane
        case 5: return saturated ? (anyN ? "olidine" : "olane") : "ole";   // 5-ring always "ole" unsaturated
        case 6:
            if (saturated) {
                int leastSeniorRank = -1;
                int leastSeniorZ = -1;
                for (int z : heteroAtomicNumbers) {
                    int r = hwSeniorityRank(z);
                    if (r > leastSeniorRank) { leastSeniorRank = r; leastSeniorZ = z; }
                }
                // Blue Book Table 2.5: O/S/Se/Te saturated 6-rings take '-ane' (oxane, thiane);
                // N/P/As/Sb/B/Si/Ge/Sn/Pb take '-inane' (1,3-oxazinane, phosphinane).
                if (leastSeniorZ == 8 || leastSeniorZ == 16 || leastSeniorZ == 34 || leastSeniorZ == 52) {
                    return "ane";
                }
                return "inane";
            }
            return hwSixMemberStem(heteroAtomicNumbers);
        case 7: return saturated ? "epane" : "epine"; // Confirmed by PINs: azepine, azepane
        case 8: return saturated ? "ocane" : "ocine"; // Confirmed by PIN: diazocine, azocane
        case 9: return saturated ? "onane" : "onine"; // Confirmed by PIN: dioxonine, azonane
        case 10: return saturated ? "ecane" : "ecine"; // Confirmed by PIN: diazecine, azecane
        default: return ""; // should never happen for sizes accepted by tryGeneralHeterocycle
    }
}

// Builds the bare Hantzsch-Widman name (e.g. "1,2,4-triazole") for a
// GENERAL_HETEROCYCLE ring given one specific atom ordering (cand, a
// ring-size-length array of graph node indices -- the chosen candidate's
// own rotation/direction). Mirrors the bare-ring builder's own logic
// exactly (same citOrd citation order, same multiplying-prefix elision
// rules, same hwGeneralRingStem call) so both call sites produce
// identical names for the same ring, just reusable at any call site
// that already has its own candidate ordering (e.g. the N-ring chain
// fusion mechanism, which generates its own candidates independently of
// the bare-ring path). Does not add an indicated-hydrogen prefix --
// callers that need one handle it separately, matching every other
// RingType's own getBaseNameShared/getFusionPrefixShared contract.
QString buildGeneralHeterocycleName(const Graph &g, const std::vector<int> &cand, int ringSize, bool saturated) {
    static const int citOrd[] = {8, 16, 34, 52, 7, 15, 33, 51, 83, 14, 32, 50, 82, 5};
    static const int citOrdLen = 14;
    std::map<int, std::vector<int>> locsByZ;
    std::vector<int> allZ;
    for (int ii = 0; ii < ringSize; ++ii) {
        int zz = g.nodes[cand[ii]].atomicNumber;
        if (zz != 6) { locsByZ[zz].push_back(ii + 1); allZ.push_back(zz); }
    }
    std::vector<int> allLs;
    for (int k = 0; k < citOrdLen; ++k) {
        auto it2 = locsByZ.find(citOrd[k]);
        if (it2 != locsByZ.end()) for (int l : it2->second) allLs.push_back(l);
    }
    QStringList lStrs;
    for (int l : allLs) lStrs.append(QString::number(l));
    QString locPfx = lStrs.join(",") + "-";
    QString ePfxs;
    for (int k = 0; k < citOrdLen; ++k) {
        int zz = citOrd[k];
        auto it2 = locsByZ.find(zz);
        if (it2 == locsByZ.end()) continue;
        int cnt = static_cast<int>(it2->second.size());
        QString ap = hwAPrefix(zz);
        QString mp = multiPrefix(cnt);
        if (mp.endsWith('a') && isVowel(ap[0])) mp.chop(1);
        QString chunk = mp + ap;
        if (!ePfxs.isEmpty() && ePfxs.endsWith('a') && chunk.startsWith('a')) ePfxs.chop(1);
        ePfxs += chunk;
    }
    QString st = hwGeneralRingStem(ringSize, allZ, saturated);
    if (st.isEmpty()) return QString();
    if (ePfxs.endsWith('a') && isVowel(st[0])) ePfxs.chop(1);
    return locPfx + ePfxs + st;
}

// P-25.3.1.3: the fusion prefix for an attached component is formed by
// replacing the component name's final letter 'e' by 'o' (indeno from
// indene), or by adding 'o' when no final 'e' is present (pyrano from
// pyran). Every Hantzsch-Widman stem this file produces ends in 'e'
// (Table 2.5: -irene/-irine, -ete, -ole, -ine/-inine, -epine, -ocine,
// -onine, -ecine), so the first branch is the one that fires in
// practice; the second branch is kept for correctness per the rule's
// own text, not because a real case here is expected to need it.
QString toFusionPrefix(const QString &name) {
    if (name.isEmpty()) return name;
    if (name.endsWith('e')) return name.left(name.length() - 1) + "o";
    return name + "o";
}

// When a GENERAL_HETEROCYCLE ring is cited as an ATTACHED component (a
// fusion prefix before another ring's name), its own embedded heteroatom
// locants must be in square brackets -- real Blue Book PINs confirm this
// repeatedly for both prefix and base components with internal locants,
// e.g. "pyrido[2,3-d][1,2]oxazine", "imidazo[2,1-b][1,3]thiazole"
// (BlueBookV2.md:8213/8257). toFusionPrefix() alone (used when this ring
// is the unmodified BASE/root component, e.g. Task 1's own "2,1,3-
// benzoxadiazole" -- correct unbracketed per BlueBookV2.md:7847) doesn't
// add these brackets; this wraps the leading locant run from
// buildGeneralHeterocycleName/buildCanonicalGeneralHeterocycleName's own
// output before applying the same "e"->"o" transform to the stem.
QString toFusionPrefixBracketed(const QString &name) {
    int i = 0;
    while (i < name.length() && (name[i].isDigit() || name[i] == ',')) i++;
    if (i > 0 && i < name.length() && name[i] == '-') {
        QString locants = name.left(i);
        QString rest = name.mid(i + 1);
        return "[" + locants + "]" + toFusionPrefix(rest);
    }
    return toFusionPrefix(name);
}

// I5 fix (final whole-branch review): P-22.2.2.1.1 forbids Hantzsch-Widman
// names for a monocyclic 6-ring whose sole heteroatom is O/S/Se/Te/Bi --
// "oxine"/"thiine"/etc are not real names; the mandatory retained names
// (pyran, thiopyran, etc) apply instead and are not implemented by the
// GENERAL_HETEROCYCLE mechanisms. Originally written inline only in the
// Phase 31 benzo-fusion mechanism; extracted here so the chain and
// branching mechanisms can reject the same case instead of producing a
// forbidden "...oxino.../...thiino..." name. Applies only to the single-
// heteroatom, 6-membered case -- a second heteroatom or a different ring
// size is unaffected (those already get a real Hantzsch-Widman name).
bool isOxineAzineExcluded(const Graph &g, const std::vector<int> &hNodes, int ringSize) {
    if (ringSize != 6 || hNodes.size() != 1) return false;
    int z = g.nodes[hNodes[0]].atomicNumber;
    return z == 8 || z == 16 || z == 34 || z == 52 || z == 83;
}

// Builds a GENERAL_HETEROCYCLE ring's own canonical HW name directly from
// its real ring cycle (any fixed order -- e.g. straight from
// classifyMonocyclicHeteroRing's own buildCycle, not a pre-chosen
// candidate), self-contained rather than depending on an outer
// combinatorial search to have already picked the right rotation. Finds
// every rotation seeded from a most-senior heteroatom position (per
// P-22.2.2.1.3, locant 1 must go to one), keeps only the one(s) achieving
// the lexicographically lowest heteroatom-locant set, and builds the name
// from that. Used by mechanisms (like the branching one) that number each
// ring independently rather than running the chain mechanism's own
// multi-ring rotation search.
QString buildCanonicalGeneralHeterocycleName(const Graph &g, const std::vector<int> &ringCycle, const std::vector<int> &hNodes, bool saturated) {
    int ringSize = static_cast<int>(ringCycle.size());
    int minRank = 99;
    for (int n : hNodes) {
        int r = hwSeniorityRank(g.nodes[n].atomicNumber);
        if (r < minRank) minRank = r;
    }
    std::vector<int> bestCand;
    std::vector<int> bestSet;
    for (int st = 0; st < ringSize; ++st) {
        if (hwSeniorityRank(g.nodes[ringCycle[st]].atomicNumber) != minRank) continue;
        for (int dir = 0; dir < 2; ++dir) {
            std::vector<int> cand(ringSize);
            std::vector<int> locs;
            for (int i = 0; i < ringSize; ++i) {
                int pos = dir == 0 ? (st + i) % ringSize : (st - i + ringSize) % ringSize;
                cand[i] = ringCycle[pos];
                if (g.nodes[cand[i]].atomicNumber != 6) locs.push_back(i + 1);
            }
            if (bestCand.empty() || locs < bestSet) { bestSet = locs; bestCand = cand; }
        }
    }
    if (bestCand.empty()) return QString();
    return buildGeneralHeterocycleName(g, bestCand, ringSize, saturated);
}

// P-14.7.1: Helper to find indicated hydrogen position in a monocyclic general heterocycle.
// Returns a sorted vector of all 1-based locants of saturated positions (where both ring bonds are single
// and the atom carries at least one H) in the given ring chain.
// Only checks ring-internal bonds (bonds to the two adjacent ring atoms).
// Note: After indigoAromatize(), bonds in aromatic systems have order 4 (not alternating 1/2).
// However, for odd-membered rings that cannot be fully aromatic (e.g., 7-membered with 4N),
// the bonds are still explicit single/double (not all order 4).
std::vector<int> findIndicatedHydrogenLocants(const Graph &g, const std::vector<int> &ringChain) {
    int ringSize = static_cast<int>(ringChain.size());
    std::vector<int> indicatedHLocants;
    if (ringSize < 3) return indicatedHLocants; // not a valid ring

    // First pass: collect all positions with explicit single bonds to both neighbors
    for (int i = 0; i < ringSize; ++i) {
        int nodeIdx = ringChain[i];
        const GraphNode &node = g.nodes[nodeIdx];

        // Find the two ring neighbors in the chain
        int prevIdx = ringChain[(i - 1 + ringSize) % ringSize];
        int nextIdx = ringChain[(i + 1) % ringSize];

        // Find bond orders to prev and next in the ring
        int orderToPrev = -1;
        int orderToNext = -1;

        for (size_t j = 0; j < node.neighbors.size(); ++j) {
            if (node.neighbors[j] == prevIdx) {
                orderToPrev = node.bondOrders[j];
            } else if (node.neighbors[j] == nextIdx) {
                orderToNext = node.bondOrders[j];
            }
        }

        // An atom has an indicated hydrogen position if:
        // - Both ring bonds are NOT double or aromatic (i.e., both are single, order 1)
        //   This means the atom is sp3-hybridized in the ring (saturated).
        // - The atom carries at least one hydrogen (totalH >= 1)
        // Note: In a Kekulized structure (after aromatization), aromatic bonds are order 4,
        // and explicit single/double bonds are orders 1/2. An atom with two single bonds
        // to its ring neighbors is the saturated position.
        
        if (orderToPrev == 1 && orderToNext == 1 && node.totalH >= 1) {
            indicatedHLocants.push_back(i + 1); // 1-based locant
        }
    }

    // If no indicated hydrogen found via bond order check, but ring is odd-membered,
    // check if all bonds are aromatic (order 4). This can happen when Indigo treats
    // an odd-membered ring as aromatic even though it cannot be by Huckel's rule.
    // In such cases, structurally there MUST be one saturated position.
    if (indicatedHLocants.empty() && (ringSize == 3 || ringSize == 7 || ringSize == 9)) {
        bool allBondsAromatic = true;
        std::vector<int> hAtoms;
        
        for (int i = 0; i < ringSize; ++i) {
            int nodeIdx = ringChain[i];
            const GraphNode &node = g.nodes[nodeIdx];

            int prevIdx = ringChain[(i - 1 + ringSize) % ringSize];
            int nextIdx = ringChain[(i + 1) % ringSize];

            int orderToPrev = -1;
            int orderToNext = -1;

            for (size_t j = 0; j < node.neighbors.size(); ++j) {
                if (node.neighbors[j] == prevIdx) {
                    orderToPrev = node.bondOrders[j];
                } else if (node.neighbors[j] == nextIdx) {
                    orderToNext = node.bondOrders[j];
                }
            }

            if (orderToPrev != 4 || orderToNext != 4) {
                allBondsAromatic = false;
            }

            // Track atoms with totalH >= 1
            if (node.totalH >= 1) {
                hAtoms.push_back(i + 1); // 1-based locant
            }
        }

        // If all bonds are aromatic and this is an odd-membered ring,
        // there must be exactly one saturated position. Use the first atom
        // with totalH >= 1 as the indicated hydrogen position.
        // Note: For odd-membered rings, structural constraints guarantee
        // exactly one such position exists in the mancude form.
        if (allBondsAromatic && !hAtoms.empty()) {
            indicatedHLocants.push_back(hAtoms[0]);
        }
    }

    std::sort(indicatedHLocants.begin(), indicatedHLocants.end());
    return indicatedHLocants;
}

// Returns the 1-based locant of the saturated position (where both ring bonds are single
// and the atom carries at least one H), or -1 if no such position, or -2 if 2+ positions.
// Only checks ring-internal bonds (bonds to the two adjacent ring atoms).
// Note: After indigoAromatize(), bonds in aromatic systems have order 4 (not alternating 1/2).
// However, for odd-membered rings that cannot be fully aromatic (e.g., 7-membered with 4N),
// the bonds are still explicit single/double (not all order 4).
int findIndicatedHydrogenLocant(const Graph &g, const std::vector<int> &ringChain) {
    std::vector<int> locants = findIndicatedHydrogenLocants(g, ringChain);
    if (locants.empty()) return -1;
    if (locants.size() == 1) return locants[0];
    return -2; // 2+ positions
}

// A single-heteroatom mancude ring (furan, pyridine, oxepine, ...) needs no
// indicated-hydrogen citation when the heteroatom itself -- not a carbon --
// occupies the ring's one position with two single bonds (it has no H to
// cite there regardless). findIndicatedHydrogenLocant requires totalH >= 1
// at that position, so it correctly returns -1 for this case, but -1 also
// covers a genuinely over-conjugated ring with no such position at all;
// this check distinguishes the two by looking at the heteroatom's own ring
// bonds directly, independent of its H count.
bool heteroatomAtSaturatedPosition(const Graph &g, const std::vector<int> &ringChain, int heteroNode) {
    int ringSize = static_cast<int>(ringChain.size());
    int pos = -1;
    for (int i = 0; i < ringSize; ++i) if (ringChain[i] == heteroNode) { pos = i; break; }
    if (pos == -1) return false;
    int prevIdx = ringChain[(pos - 1 + ringSize) % ringSize];
    int nextIdx = ringChain[(pos + 1) % ringSize];
    const GraphNode &node = g.nodes[heteroNode];
    int orderToPrev = -1, orderToNext = -1;
    for (size_t j = 0; j < node.neighbors.size(); ++j) {
        if (node.neighbors[j] == prevIdx) orderToPrev = node.bondOrders[j];
        else if (node.neighbors[j] == nextIdx) orderToNext = node.bondOrders[j];
    }
    return orderToPrev == 1 && orderToNext == 1;
}

// P-22.2.2.1: tryGeneralHeterocycle -- gates entry into GENERAL_HETEROCYCLE path.
// Validates all ring heteroatoms are in the P-22.2.2.1.3 supported set.
// Actual name is assembled downstream in the GENERAL_HETEROCYCLE branch at ~line 7251.
// Returns false (triggering rejection) for any unsupported element or ring size.
bool tryGeneralHeterocycle(const Graph &g, const std::vector<int> &ringHeteroNodes, int ringSize, QString &outNameFragment) {
    // P-22.2.2.1.1: Hantzsch-Widman applies to monocyclic rings of size 3-10.
    // P-22.2.4 covers rings of size 11+ (out of scope for this phase).
    if (ringSize < 3 || ringSize > 10) return false;
    for (int nIdx : ringHeteroNodes) {
        int z = g.nodes[nIdx].atomicNumber;
        if (hwSeniorityRank(z) == 99) return false; // unsupported element
    }
    // Return true with a non-empty placeholder; downstream code builds the real name.
    outNameFragment = "<GENERAL_HETEROCYCLE>";
    return true;
}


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
    if (locs.size() != 3 || indH == 0) {
        outErrorMsg = "Unsupported dihydropyran hydrogenation pattern.";
        return "";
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

bool classifyMonocyclicHeteroRing(const Graph &g, const std::vector<int> &ringHeteroNodes, int ringSize, const std::vector<int> &ringCycle, RingType &outType, QString &outNameRoot, QString &outErrorMsg, bool allowSaturated, const std::vector<std::pair<int,int>> &fusionBonds, std::vector<int> *outHydroNodes) {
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
    if (ringHeteroNodes.size() == 1 && ringSize == 7) {
        int indicatedH = findIndicatedHydrogenLocant(g, ringCycle);
        // Valid mancude form: either a carbon carries the one sp3 position
        // (indicatedH > 0, cited as "nH-"), or the heteroatom itself occupies
        // it (indicatedH == -1 but heteroatom has two single ring bonds --
        // no citation needed, same as furan/pyridine).
        if (indicatedH > 0 || (indicatedH == -1 && heteroatomAtSaturatedPosition(g, ringCycle, ringHeteroNodes[0]))) {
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
    if (ringSize >= 11 && ringSize <= 40 && !chainRoot(ringSize).isEmpty()) {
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
            bool hasTriple = false;
            bool hasDouble = false;
            for (const auto &gb : g.bonds) {
                bool uIn = (std::find(ringCycle.begin(), ringCycle.end(), gb.u) != ringCycle.end());
                bool vIn = (std::find(ringCycle.begin(), ringCycle.end(), gb.v) != ringCycle.end());
                if (uIn && vIn) {
                    if (gb.order == 3) hasTriple = true;
                    if (gb.order == 2) hasDouble = true;
                }
            }

            bool validMancude = false;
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
                int maxDoubleBonds = 0;
                if (zeroSpareCount > 0) {
                    int startIdx = 0;
                    while (spareValence[startIdx] != 0) startIdx++;

                    int runLength = 0;
                    for (int i = 1; i <= ringSize; ++i) {
                        int idx = (startIdx + i) % ringSize;
                        if (spareValence[idx] == 1) {
                            runLength++;
                        } else {
                            if (runLength > 0) {
                                if (runLength % 2 != 0) {
                                    parityCheckOk = false;
                                    break;
                                }
                                maxDoubleBonds += runLength / 2;
                            }
                            runLength = 0;
                        }
                    }
                } else {
                    if (ringSize % 2 != 0) {
                        parityCheckOk = false;
                    } else {
                        maxDoubleBonds = ringSize / 2;
                    }
                }

                if (parityCheckOk) {
                    if (heteroAromatic) {
                        validMancude = true;
                    } else {
                        int actualDoubleBonds = 0;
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
                            if (bondOrder == 2) {
                                actualDoubleBonds++;
                                if (spareValence[i] == 0 || spareValence[(i + 1) % ringSize] == 0) {
                                    validBonding = false;
                                }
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

                        if (validBonding && actualDoubleBonds == maxDoubleBonds) {
                            validMancude = true;
                        } else if (!validBonding) {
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
        // All require exactly one sp3 position (mancude form) - no heteroatom exceptions.
        if (ringHeteroNodes.size() == 1 && ringSize == 7) {
            int indicatedH = findIndicatedHydrogenLocant(g, ringCycle);
            if (indicatedH == -1 && !heteroatomAtSaturatedPosition(g, ringCycle, ringHeteroNodes[0])) {
                // No sp3 position anywhere -- ring is MORE saturated than mancude allows
                // Fall through to error
            } else if (indicatedH == -2) {
                // Multiple sp3 positions -- under-conjugated, not the maximally-unsaturated mancude form
                // Fall through to error
            } else {
                // Valid mancude form: a carbon's sp3 position (indicatedH > 0), or
                // the heteroatom itself at the ring's one single-bonded position (indicatedH == -1).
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
            // Valid mancude form: a carbon's sp3 position (indicatedH > 0), or
            // the heteroatom itself at the ring's one single-bonded position
            // (indicatedH == -1) -- same two cases as the two near-duplicate
            // 7-ring blocks above.
            int indicatedH = findIndicatedHydrogenLocant(g, ringCycle);
            if (indicatedH > 0 || (indicatedH == -1 && heteroatomAtSaturatedPosition(g, ringCycle, ringHeteroNodes[0]))) {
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
