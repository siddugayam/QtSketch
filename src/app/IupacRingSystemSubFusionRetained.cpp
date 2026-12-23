#include "IupacCoreInternal.h"
#include "BondStereoPerception.h"
#include "FusedRingOrientation.h"
#include "FusedRingDirectionDetector.h"
#include "BareFusedHydrocarbonNamer.h"
#include "PeripheralNumbering.h"
#include "NameAssembly.h"
#include "IupacIsotopeNamer.h"
#include "IupacVonBaeyerNamer.h"
#include "IupacSpiroPeripheralNamer.h"
#include "IupacRingClassifier.h"
#include "IupacFusionNamer.h"
#include "IupacSpecialtyFunctionalNamer.h"
#include "RetainedRingMatcher.h"
#include "indigo.h"
#include <QRegularExpression>
#include <QStringList>
#include <algorithm>
#include <cctype>
#include <map>
#include <set>
#include <tuple>
#include <vector>

namespace iupac_core {

bool iupacPopulateFusedAndRetainedSubCands(const RingSystemAsSubQuery &q, RingSystemSubWorkState &st) {
    const Graph &g = q.g;
    int mol = q.mol;
    int rootAtom = q.rootAtom;
    const std::vector<std::set<int>> &allIndependentRings = q.allIndependentRings;
    int parentIdx = q.parentIdx;
    const std::map<int, int> &indigoToGraphIdx = st.indigoToGraphIdx;
    const std::set<int> &fusedSystemRingIdx = st.fusedSystemRingIdx;
    int ringCount = st.ringCount;
    bool isBridgedPolyCage = st.isBridgedPolyCage;
    const std::set<int> &fullSystemNodes = st.fullSystemNodes;
    const std::vector<std::set<int>> &systemRingsIndigo = st.systemRingsIndigo;
    std::vector<RingSystemNameResult> &candidates = st.candidates;
    // Try each mechanism in order, falling through to the next whenever one
    // reports its own "doesn't apply" sentinel -- never short-circuiting on
    // a shape mismatch, since e.g. a ringCount>=3 system that ISN'T a linear
    // chain may still be a real branching system, and only nameBranchingFusion
    // itself can tell. A real (non-sentinel) rejection from ANY mechanism
    // means this specific ring system is genuinely out of scope.
    // Bridged polycyclic cages (shared>=3 between some SSSR rings, e.g. Dolasetron, Scopolamine)
    // must bypass planar ortho-fusion/retained dispatchers so they never name a 2-ring subset.
    if (candidates.empty() && !isBridgedPolyCage && ringCount == 2) {
        RingSystemNameResult p31 = namePhase31BenzoFusion(g, mol, indigoToGraphIdx, ringCount, &systemRingsIndigo);
        if (p31.success) {
            candidates.push_back(p31);
        } else if (p31.error != "Phase 31: no match") {
            return false;
        }
    }

    bool deferredHardReject = false;
    bool deferredCombinedHydroReject = false;

    if (candidates.empty() && !isBridgedPolyCage) {
        // Confirmed at lines 7046/7372: empty extraSubstituents leaves prefixPart empty, so baseName has no extra substituent text.
        std::vector<RingSystemNameResult> chainResults = nameLinearChainFusion({g, mol, indigoToGraphIdx, ringCount, rootAtom, &systemRingsIndigo, {}, nullptr, true});

        for (const auto &result : chainResults) {
            if (result.success && !result.locantMap.empty()) {
                candidates.push_back(result);
            } else if (result.error == "Combining hydro-prefix carbocycle saturation with a saturated heterocyclic ring in the same fused system is not yet supported.") {
                deferredCombinedHydroReject = true;
            } else if (result.error != "Linear chain: no match" &&
                       // Mandatory-retained-name rejections (anthracene, phenanthrene,
                       // etc.) mean this specific all-carbon system is out of scope for
                       // THIS mechanism, not a hard structural failure -- fall through to
                       // the anthracene-specific case below instead of hard-failing, same
                       // reasoning as the "no match" sentinel itself.
                       result.error != "All-carbon fused ring systems (e.g. anthracene, phenanthrene, benzo[c]cycloheptatriene) have mandatory Blue Book retained names; systematic fusion nomenclature via this mechanism is not applicable.") {
                deferredHardReject = true;
            }
        }
    }

    if (candidates.empty() && !isBridgedPolyCage && !deferredHardReject) {
        // Confirmed at lines 8169/8260: empty extraSubstituents leaves prefixPart empty, so baseName has no extra substituent text.
        std::vector<RingSystemNameResult> branchResults = nameBranchingFusion({g, mol, indigoToGraphIdx, ringCount, rootAtom, &systemRingsIndigo, {}, nullptr, true});
        for (const auto &result : branchResults) {
            if (result.success && !result.locantMap.empty()) {
                candidates.push_back(result);
            } else if (result.error != "Branching fusion: no match" &&
                       result.error != "This all-carbocyclic branching ring system may require a retained name not yet recognized by this mechanism.") {
                deferredHardReject = true;
            }
        }
    }

    if (candidates.empty() && !isBridgedPolyCage && systemRingsIndigo.size() >= 2) {
        bool sysHasHeteroatom = false;
        for (int n : fullSystemNodes) {
            if (g.nodes[n].atomicNumber != 6) { sysHasHeteroatom = true; break; }
        }
        std::vector<RingSystemNameResult> retainedCands;
        if (auto retRes = tryRetainedBaseDecomposition(mol, &systemRingsIndigo, &retainedCands)) {
            bool parentInAnyRing = false;
            if (parentIdx >= 0) {
                for (const auto &indR : allIndependentRings) {
                    if (indR.count(parentIdx)) { parentInAnyRing = true; break; }
                }
            }
            int parentZ = (parentIdx >= 0 && parentIdx < static_cast<int>(g.nodes.size())) ? g.nodes[parentIdx].atomicNumber : 0;
            bool sysHasAromaticBond = false;
            for (const auto &gb : g.bonds) {
                if (fullSystemNodes.count(gb.u) && fullSystemNodes.count(gb.v) && gb.order == 4) {
                    sysHasAromaticBond = true;
                    break;
                }
            }
            bool isAllowedHydroCarboSub =
                (parentIdx >= 0 && !fullSystemNodes.count(parentIdx) && !parentInAnyRing &&
                 (parentZ == 7 || parentZ == 8 || parentZ == 16 || (parentZ == 6 && !sysHasAromaticBond))) &&
                (retRes->baseName.endsWith("naphthalene") || retRes->baseName.endsWith("indene") ||
                 retRes->baseName.endsWith("phenanthrene") || retRes->baseName.endsWith("anthracene") ||
                 retRes->baseName.endsWith("fluorene") || retRes->baseName.endsWith("azulene"));
            if (sysHasHeteroatom || !retRes->baseName.contains("hydro") || isAllowedHydroCarboSub) {
                for (auto &rc : retainedCands) {
                    RingSystemNameResult graphMapped;
                    graphMapped.success = rc.success;
                    graphMapped.error = rc.error;
                    graphMapped.baseName = rc.baseName;
                    for (const auto &kv : rc.locantMap) {
                        if (indigoToGraphIdx.count(kv.first)) {
                            graphMapped.locantMap[indigoToGraphIdx.at(kv.first)] = kv.second;
                        }
                    }
                    if (graphMapped.locantMap.size() == fullSystemNodes.size()) {
                        candidates.push_back(std::move(graphMapped));
                    }
                }
            }
        }
    }

    if (candidates.empty() && !isBridgedPolyCage && ringCount == 2) {
        TwoRingHeteroResult t2 = detectTwoRingHeteroFusion(g, mol, indigoToGraphIdx, &systemRingsIndigo, true);
        if (t2.matched) {
            const std::vector<std::pair<int, QString>> &extraBranches = st.extraBranches;
            std::set<int> subNodes = {rootAtom};
            for (const auto &eb : extraBranches) subNodes.insert(eb.first);
            if (t2.addedHNode != -1) {
                int oxoC = -1;
                for (const auto &eb : extraBranches) {
                    if (eb.second == "oxo" && (t2.ring1Nodes.count(eb.first) || t2.ring2Nodes.count(eb.first))) {
                        int nSingleExo = 0;
                        for (size_t k = 0; k < g.nodes[eb.first].neighbors.size(); ++k) {
                            int nb = g.nodes[eb.first].neighbors[k];
                            if (!fullSystemNodes.count(nb) && g.nodes[eb.first].bondOrders[k] != 2) nSingleExo++;
                        }
                        if (nSingleExo == 0) { oxoC = eb.first; break; }
                    }
                }
                if (oxoC != -1) {
                    t2.hydroNodes.push_back(t2.addedHNode);
                    t2.hydroNodes.push_back(oxoC);
                } else {
                    t2.matched = false;
                }
            }
            if (t2.matched) {
                std::set<int> hydroSet(t2.hydroNodes.begin(), t2.hydroNodes.end());
                PeripheralNumberingOptions pnOpts;
                pnOpts.substituentBearingNodes = subNodes;
                pnOpts.preferIndicatedHydrogenLocant = t2.needsIndicatedH;
                pnOpts.hydroLocantBearingNodes = hydroSet;
                pnOpts.mol = mol;
                pnOpts.allSSSRRings = &allIndependentRings;
                if (parentIdx >= 0) pnOpts.ignoredExocyclicNeighbors.insert(parentIdx);
                std::map<int, QString> periphMap = computePeripheralNumbering(
                    g, t2.ring1Nodes, t2.ring2Nodes, t2.bhA, t2.bhB, pnOpts);
                QString baseNm;
                if (!periphMap.empty() && formatTwoRingHeteroBaseName(t2, periphMap, baseNm)) {
                    candidates.push_back(RingSystemNameResult{true, "", baseNm, periphMap});
                }
            }
        }
    }

    if (candidates.empty() && ringCount >= 3) {
        iupacTryBuildPolyRingSub(q, st, false, true);
        if (candidates.empty()) {
            iupacTryBuildPolyRingSub(q, st, true, true);
        }
    }

    if (candidates.empty() && (deferredHardReject || deferredCombinedHydroReject)) {
        return false;
    }

    // Naphthalene (a mandatory IUPAC retained name) is deliberately out of
    // scope for all three systematic-fusion mechanisms above -- Phase 31
    // requires a heteroatom, and linear-chain/branching both explicitly
    // reject all-carbocyclic systems (same reasoning as their own anthracene/
    // phenanthrene rejections). It still needs its own real locant map here
    // (not just a hardcoded "1 or 2" like the special case this replaces),
    // reusing computePeripheralNumbering -- the same numbering helper
    // namePhase31BenzoFusion itself relies on -- rather than reinventing
    // perimeter-walking logic for this one retained name.
    if (candidates.empty() && ringCount == 2 && fusedSystemRingIdx.size() == 2) {
        auto it = fusedSystemRingIdx.begin();
        const std::set<int> &ring1Nodes = allIndependentRings[*it];

        const std::set<int> &ring2Nodes = allIndependentRings[*std::next(it)];
        if (ring1Nodes.size() == 6 && ring2Nodes.size() == 6) {
            std::vector<int> shared;
            for (int n : ring1Nodes) if (ring2Nodes.count(n)) shared.push_back(n);
            if (shared.size() == 2) {
                int bhA = shared[0], bhB = shared[1];
                bool bhBonded = false;
                for (int nei : g.nodes[bhA].neighbors) if (nei == bhB) { bhBonded = true; break; }
                if (bhBonded) {
                    std::set<int> naphNodes = ring1Nodes;
                    for (int n : ring2Nodes) naphNodes.insert(n);
                    bool allCarbon = true;
                    for (int n : naphNodes) {
                        if (g.nodes[n].atomicNumber != 6) { allCarbon = false; break; }
                    }
                    bool allAromatic = true;
                    for (const auto &gb : g.bonds) {
                        if (naphNodes.count(gb.u) && naphNodes.count(gb.v)) {
                            if (gb.order != 4) { allAromatic = false; break; }
                        }
                    }
                    if (allCarbon && allAromatic && naphNodes.size() == 10) {
                        for (int swapRings = 0; swapRings < 2; ++swapRings) {
                            for (int swapBh = 0; swapBh < 2; ++swapBh) {
                                const std::set<int> &r1 = swapRings ? ring2Nodes : ring1Nodes;
                                const std::set<int> &r2 = swapRings ? ring1Nodes : ring2Nodes;
                                int b1 = swapBh ? bhB : bhA;
                                int b2 = swapBh ? bhA : bhB;
                                std::map<int, QString> locantMap = computePeripheralNumbering(g, r1, r2, b1, b2);
                                if (!locantMap.empty()) {
                                    candidates.push_back(RingSystemNameResult{true, "", "naphthalene", locantMap});
                                }
                            }
                        }
                    }
                }
            }
        }
    }

    if (candidates.empty() && !isBridgedPolyCage && ringCount == 2) {
        bool bicycHasHetSub = false;
        for (int n : fullSystemNodes) {
            if (g.nodes[n].atomicNumber != 6) { bicycHasHetSub = true; break; }
        }
        bool bicycHas4RingSub = false;
        for (int idx : fusedSystemRingIdx) {
            if (allIndependentRings[idx].size() == 4) { bicycHas4RingSub = true; break; }
        }
        const bool allowBicycAromSub = bicycHasHetSub || bicycHas4RingSub;
        std::vector<Graph> bicycCandGraphs = buildBicyclicCandidateGraphs(
            g, mol, &indigoToGraphIdx, fullSystemNodes, allowBicycAromSub);
        if (!bicycCandGraphs.empty()) {
            std::optional<std::vector<std::pair<int, int>>> bestDbLocs;
            std::vector<RingSystemNameResult> bestBicycResults;
            for (const Graph &candG : bicycCandGraphs) {
                BicyclicEvalResult evalRes = evaluateBicyclicSystem(candG, fullSystemNodes, {});
                if (!evalRes.valid || evalRes.bestCands.empty()) continue;
                std::vector<RingSystemNameResult> phaseResults;
                for (const auto &cand : evalRes.bestCands) {
                    bool outRejected = false;
                    QString baseStemName = buildBicyclicBaseName(candG, fullSystemNodes, evalRes, cand, outRejected, allowBicycAromSub);
                    if (!outRejected && !baseStemName.isEmpty()) {
                        std::map<int, QString> locMap;
                        for (const auto &kv : cand.locantOf) {
                            locMap[kv.first] = QString::number(kv.second);
                        }
                        phaseResults.push_back(RingSystemNameResult{true, "", baseStemName, locMap});
                    }
                }
                if (phaseResults.empty()) continue;
                const auto &dbLocs = evalRes.bestCands[0].doubleBondLocants;
                if (!bestDbLocs || lessDoubleBondLocants(dbLocs, *bestDbLocs)) {
                    bestDbLocs = dbLocs;
                    bestBicycResults = std::move(phaseResults);
                }
            }
            for (auto &r : bestBicycResults) {
                candidates.push_back(std::move(r));
            }
        }
    }

    // Anthracene (a mandatory IUPAC retained name, like naphthalene) is also
    // out of scope for all three systematic-fusion mechanisms (Phase 31
    // requires a heteroatom, and linear-chain/branching both explicitly reject
    // all-carbocyclic systems). It needs its own real locant map, reusing
    // computePeripheralNumbering3Ring, with symmetry-equivalent numbering
    // candidates generated to let Step 2's own lowest-locant selection pick
    // the canonical attachment position.
    //
    // 2026-10-23: a later attempt (reverted) tried to canonicalize the
    // central-ring-identification by computing fusion degrees dynamically
    // (std::vector<int> rIdx(fusedSystemRingIdx...); centerIdx = ring with
    // degree 2) instead of hardcoding fusedSystemRingIdx[1] as the center.
    // That part was a real, legitimate fix for a genuine accept/reject gate
    // bug (row 441 sometimes REJECTED outright for some atom orders because
    // the hardcoded ring1Nodes/ring2Nodes/ring3Nodes assumption picked the
    // wrong ring as "center", failing the bridgehead check). But it also
    // replaced computePeripheralNumbering3Ring's call with a brand-new
    // peripheral-numbering generator that assigns locants via simple
    // SEQUENTIAL counting around the periphery from each of 4 valid starting
    // points. For anthracene specifically that is the wrong algorithm: real
    // IUPAC anthracene numbering is a FIXED retained pattern
    // (1,2,3,4,4a,10,10a,5,6,7,8,8a,9,9a -- the textbook fact behind
    // "9,10-anthraquinone"), not a simple "start after any bridgehead and
    // count up". Verified by hand-tracing the new candidate generator's own
    // periphGraph/cycle logic against this molecule's real connectivity: its
    // 4 valid (start, direction) candidates always pair the two meso atoms
    // as locants {5, 10} -- NEVER {9, 10} -- because sequential counting from
    // an arbitrary bridgehead-adjacent start can never reproduce anthracene's
    // real fixed numbering. Step 2's lowest-locant selector then picks 5,
    // which is a real anthracene locant NUMBER but assigned to the wrong
    // atom (position 5 is a real, distinct, non-meso atom on the second end
    // ring in the true fixed numbering) -- not a chemically valid answer for
    // this attachment point. This reproduces, word for word, the exact
    // mistake this comment block's own prior investigation (see below) had
    // already ruled out once for locant 9: "unverified, and in one attempt
    // genuinely wrong". Reverted back to the single-candidate
    // computePeripheralNumbering3Ring call (this comment block, unchanged
    // since before that attempt) as the known-safe, previously-verified
    // state; row 441's accept/reject-gate half of the bug (the dynamic
    // center/end ring identification) is real and worth re-fixing properly,
    // but needs its own locant-correctness fix (ideally a real fixed
    // anthracene-numbering lookup, not sequential counting), not bundled
    // with a broken numbering scheme. Row 441 stays in
    // known_determinism_failures.txt.
    if (candidates.empty() && ringCount == 3 && fusedSystemRingIdx.size() == 3) {
        auto it = fusedSystemRingIdx.begin();
        const std::set<int> &ring1Nodes = allIndependentRings[*it];

        const std::set<int> &ring2Nodes = allIndependentRings[*std::next(it)];
        const std::set<int> &ring3Nodes = allIndependentRings[*std::next(it, 2)];
        if (ring1Nodes.size() == 6 && ring2Nodes.size() == 6 && ring3Nodes.size() == 6) {
            // Find bridgeheads: collect ALL distinct atoms shared between any pair of rings
            std::vector<int> shared12, shared23;
            for (int n : ring1Nodes) if (ring2Nodes.count(n)) shared12.push_back(n);
            for (int n : ring2Nodes) if (ring3Nodes.count(n)) shared23.push_back(n);
            std::vector<int> shared13;
            for (int n : ring1Nodes) if (ring3Nodes.count(n)) shared13.push_back(n);

            const std::set<int> *centerRing = nullptr;
            const std::set<int> *end1Ring = nullptr;
            const std::set<int> *end2Ring = nullptr;
            std::vector<int> sharedCenterEnd1, sharedCenterEnd2;

            if (shared12.size() == 2 && shared13.size() == 2 && shared23.empty()) {
                centerRing = &ring1Nodes; end1Ring = &ring2Nodes; end2Ring = &ring3Nodes;
                sharedCenterEnd1 = shared12; sharedCenterEnd2 = shared13;
            } else if (shared12.size() == 2 && shared23.size() == 2 && shared13.empty()) {
                centerRing = &ring2Nodes; end1Ring = &ring1Nodes; end2Ring = &ring3Nodes;
                sharedCenterEnd1 = shared12; sharedCenterEnd2 = shared23;
            } else if (shared13.size() == 2 && shared23.size() == 2 && shared12.empty()) {
                centerRing = &ring3Nodes; end1Ring = &ring1Nodes; end2Ring = &ring2Nodes;
                sharedCenterEnd1 = shared13; sharedCenterEnd2 = shared23;
            }

            // Anthracene: ring1 shares 2 atoms with ring2, ring2 shares 2 atoms with ring3,
            // ring1 and ring3 share 0 atoms (linear 3-ring chain). Each fusion has exactly
            // 2 bridgehead atoms, total 4 bridgeheads for anthracene.
            if (centerRing != nullptr && sharedCenterEnd1 != sharedCenterEnd2) {
                // Collect all 4 bridgeheads
                std::set<int> bridgeheads;
                for (int n : sharedCenterEnd1) bridgeheads.insert(n);
                for (int n : sharedCenterEnd2) bridgeheads.insert(n);

                // Verify bridgeheads are bonded (ortho-fusion)
                bool bh12Bonded = false;
                for (int nei : g.nodes[sharedCenterEnd1[0]].neighbors) {
                    if (nei == sharedCenterEnd1[1]) { bh12Bonded = true; break; }
                }
                bool bh23Bonded = false;
                for (int nei : g.nodes[sharedCenterEnd2[0]].neighbors) {
                    if (nei == sharedCenterEnd2[1]) { bh23Bonded = true; break; }
                }

                if (bh12Bonded && bh23Bonded) {
                    std::set<int> anthNodes = ring1Nodes;
                    for (int n : ring2Nodes) anthNodes.insert(n);
                    for (int n : ring3Nodes) anthNodes.insert(n);

                    // Verify all 14 atoms are carbon and all bonds are aromatic
                    bool allCarbon = true;
                    for (int n : anthNodes) {
                        if (g.nodes[n].atomicNumber != 6) { allCarbon = false; break; }
                    }
                    bool allAromatic = true;
                    for (const auto &gb : g.bonds) {
                        if (anthNodes.count(gb.u) && anthNodes.count(gb.v)) {
                            if (gb.order != 4) { allAromatic = false; break; }
                        }
                    }
                    if (allCarbon && allAromatic && anthNodes.size() == 14) {
                        // Anthracene retained numbering (IUPAC Blue Book P-25.1.1):
                        // Ring 1 (end1): positions 1, 2, 3, 4
                        // Ring 2 (center): meso positions 9, 10
                        // Ring 3 (end2): positions 5, 6, 7, 8
                        // Bridgeheads: 4a, 10a, 8a, 9a
                        // Generate all 4 symmetry-equivalent valid IUPAC numberings so Step 2's
                        // lowest-locant selector deterministically picks the canonical locant
                        // (1 for alpha, 2 for beta, 9 for meso per P-14.4).
                        std::vector<int> mesoAtoms;
                        for (int n : *centerRing) {
                            if (!bridgeheads.count(n)) mesoAtoms.push_back(n);
                        }
                        if (mesoAtoms.size() == 2) {
                            int mesoA = mesoAtoms[0];

                            int bh1A = -1, bh2A = -1;
                            for (int nei : g.nodes[mesoA].neighbors) {
                                if (nei == sharedCenterEnd1[0] || nei == sharedCenterEnd1[1]) bh1A = nei;
                                if (nei == sharedCenterEnd2[0] || nei == sharedCenterEnd2[1]) bh2A = nei;
                            }
                            int bh1B = (bh1A == sharedCenterEnd1[0]) ? sharedCenterEnd1[1] : sharedCenterEnd1[0];
                            int bh2B = (bh2A == sharedCenterEnd2[0]) ? sharedCenterEnd2[1] : sharedCenterEnd2[0];
                            if (bh1A != -1 && bh2A != -1 && bh1B != -1 && bh2B != -1) {

                            auto traceEndPath = [&](const std::set<int> &endRing, int bhStart, int bhEnd) -> std::vector<int> {
                                int first = -1;
                                for (int nei : g.nodes[bhStart].neighbors) {
                                    if (endRing.count(nei) && !bridgeheads.count(nei)) { first = nei; break; }
                                }
                                if (first == -1) return {};
                                std::vector<int> path = {first};
                                int prev = bhStart;
                                int curr = first;
                                while (path.size() < 4) {
                                    int next = -1;
                                    for (int nei : g.nodes[curr].neighbors) {
                                        if (endRing.count(nei) && !bridgeheads.count(nei) && nei != prev) {
                                            next = nei;
                                            break;
                                        }
                                    }
                                    if (next == -1) return {};
                                    path.push_back(next);
                                    prev = curr;
                                    curr = next;
                                }
                                bool connectedToBhEnd = false;
                                for (int nei : g.nodes[curr].neighbors) {
                                    if (nei == bhEnd) { connectedToBhEnd = true; break; }
                                }
                                if (!connectedToBhEnd) return {};
                                return path;
                            };

                            std::vector<int> path1 = traceEndPath(*end1Ring, bh1A, bh1B);
                            std::vector<int> path2 = traceEndPath(*end2Ring, bh2A, bh2B);

                            if (path1.size() == 4 && path2.size() == 4) {
                                int e1_1 = path1[0], e1_2 = path1[1], e1_3 = path1[2], e1_4 = path1[3];
                                int e2_1 = path2[0], e2_2 = path2[1], e2_3 = path2[2], e2_4 = path2[3];
                                const int mesoB = mesoAtoms[1];

                                auto addCandidate = [&](int a1, int a2, int a3, int a4, int a4a,
                                                        int a10, int a10a,
                                                        int a5, int a6, int a7, int a8, int a8a,
                                                        int a9, int a9a) {
                                    std::map<int, QString> locMap;
                                    locMap[a1] = "1"; locMap[a2] = "2"; locMap[a3] = "3"; locMap[a4] = "4";
                                    locMap[a4a] = "4a"; locMap[a10] = "10"; locMap[a10a] = "10a";
                                    locMap[a5] = "5"; locMap[a6] = "6"; locMap[a7] = "7"; locMap[a8] = "8";
                                    locMap[a8a] = "8a"; locMap[a9] = "9"; locMap[a9a] = "9a";
                                    candidates.push_back(RingSystemNameResult{true, "", "anthracene", locMap});
                                };

                                // 4 symmetry mappings of anthracene:
                                // 1. End1 forward, MesoA=9, MesoB=10
                                addCandidate(e1_1, e1_2, e1_3, e1_4, bh1B, mesoB, bh2B, e2_4, e2_3, e2_2, e2_1, bh2A, mesoA, bh1A);
                                // 2. End1 reversed, MesoA=10, MesoB=9
                                addCandidate(e1_4, e1_3, e1_2, e1_1, bh1A, mesoA, bh2A, e2_1, e2_2, e2_3, e2_4, bh2B, mesoB, bh1B);
                                // 3. End2 forward (swapped), MesoA=9, MesoB=10
                                addCandidate(e2_1, e2_2, e2_3, e2_4, bh2B, mesoB, bh1B, e1_4, e1_3, e1_2, e1_1, bh1A, mesoA, bh2A);
                                // 4. End2 reversed (swapped), MesoA=10, MesoB=9
                                addCandidate(e2_4, e2_3, e2_2, e2_1, bh2A, mesoA, bh1A, e1_1, e1_2, e1_3, e1_4, bh1B, mesoB, bh2B);
                            }
                            }
                        }
                    }
                }
            }
        }
    }
    return true;
}

} // namespace iupac_core
