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

bool iupacClassifyRingAsSub(const RingAsSubQuery &q, RingSubWorkState &state) {
    const Graph &g = q.g;
    const std::set<int> &ringNodes = q.ringNodes;
    int attachmentNode = q.attachmentNode;
    const std::vector<std::set<int>> &allIndependentRings = q.allIndependentRings;
    const std::set<int> &forbiddenNodes = q.forbiddenNodes;
    const std::map<int, int> &carbonSulfonamide = q.carbonSulfonamide;
    const std::map<int, int> &carbonSulfinamide = q.carbonSulfinamide;
    if (ringNodes.empty() || !ringNodes.count(attachmentNode)) return false;
    std::set<int> &combinedForbidden = state.combinedForbidden;
    combinedForbidden = forbiddenNodes;
    for (int n : ringNodes) combinedForbidden.insert(n);
    int &ringSize = state.ringSize;
    ringSize = static_cast<int>(ringNodes.size());
    // Originally hardcoded to exactly 5 or 6 -- a leftover from when only
    // PIPERIDINE/PYRROLIDINE/THF/THT/BENZENE/CYCLOALKANE were supported as
    // substituents. Every mechanism downstream of this point (ringCycle
    // construction, the GENERAL_HETEROCYCLE candidate search, the generic
    // CYCLOALKANE/CYCLOALKENE stem fallback) is already ring-size-agnostic,
    // so this one check alone was silently rejecting EVERY substituent ring
    // outside 5/6 -- plain cyclopropyl/cycloheptyl carbocycles included,
    // not just the new heterocycle sizes this session added. Widen to this
    // file's own Hantzsch-Widman range (tryGeneralHeterocycle, P-22.2.2.1.1)
    // rather than removing the check entirely, since ring sizes 11+ use a
    // different naming convention (LARGE_HETEROCYCLE) not addressed here.
    if (ringSize < 3 || ringSize > 40 || (ringSize > 10 && chainRoot(ringSize).isEmpty())) return false;

    ChalcogenOxidationSets &chalc = state.chalc;
    chalc = classifyChalcogenOxidationStates(g);
    std::map<int, int> &localCarbonSulfonamide = state.localCarbonSulfonamide;
    std::map<int, int> &localCarbonSulfinamide = state.localCarbonSulfinamide;
    localCarbonSulfonamide = carbonSulfonamide;
    localCarbonSulfinamide = carbonSulfinamide;
    if (localCarbonSulfonamide.empty() && localCarbonSulfinamide.empty()) {
        populateCarbonSulfonamides(g, localCarbonSulfonamide, localCarbonSulfinamide, allIndependentRings);
    }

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
        if (nextNode == -1) break;
        previous = current;
        current = nextNode;
    }

    if (static_cast<int>(ringCycle.size()) != ringSize) return false;

    // The greedy walk above only confirms a simple cycle of the RIGHT
    // LENGTH exists among ringNodes -- it does not confirm ringNodes IS
    // one. A fused/bridged union (e.g. naphthalene's 10-atom perimeter,
    // whose two bridgehead atoms each have 3 ring-internal neighbors: the
    // other bridgehead plus one perimeter neighbor each) can still trace
    // out a spurious 10-atom "cycle" if the walk simply never happens to
    // take the extra fusion bond, silently misnaming a genuinely bicyclic
    // ring set as if it were a plain monocyclic one (confirmed live: this
    // widened to ringSize 10 once sizes 7-10 were opened up to
    // substituents here, exposing a naphthalenyl-acetic-acid molecule as
    // "6-methylcyclodec-1-yl", a structurally wrong 10-membered monocycle).
    // Reject anything that isn't a genuine simple monocycle: every atom
    // must have EXACTLY 2 ring-internal neighbors (the same
    // "ringInternalDegree != 2" check already used by this file's own
    // LARGE_HETEROCYCLE 11-20 classification for the identical reason).
    for (int n : ringNodes) {
        int ringInternalDegree = 0;
        for (int nei : g.nodes[n].neighbors) {
            if (ringNodes.count(nei)) ringInternalDegree++;
        }
        if (ringInternalDegree != 2) return false;
    }

    std::vector<int> &ringHeteroNodes = state.ringHeteroNodes;
    for (int idx : ringNodes) {
        if (g.nodes[idx].atomicNumber != 6) ringHeteroNodes.push_back(idx);
    }

    RingType &rType = state.rType;
    QString &parentNameRoot = state.parentNameRoot;
    QString classErr;
    std::vector<int> &subHydroNodes = state.subHydroNodes;

    if (!ringHeteroNodes.empty()) {
        MonocyclicHeteroOptions mhOpts;
        mhOpts.allowSaturated = true;
        mhOpts.outHydroNodes = &subHydroNodes;
        if (!classifyMonocyclicHeteroRing(g, ringHeteroNodes, ringSize, ringCycle, rType, parentNameRoot, classErr, mhOpts)) {
            return false;
        }
    } else {
        bool allAromatic = true;
        bool allSingle = true;
        bool hasDouble = false;
        bool hasTriple = false;

        for (const auto &gb : g.bonds) {
            if (ringNodes.count(gb.u) && ringNodes.count(gb.v)) {
                if (gb.order != 4) allAromatic = false;
                if (gb.order != 1) allSingle = false;
                if (gb.order == 2) hasDouble = true;
                if (gb.order == 3) hasTriple = true;
            }
        }

        if (hasTriple) return false;

        if (ringSize == 6 && (allAromatic || (!allSingle && !hasDouble))) {
            rType = RingType::BENZENE; parentNameRoot = "benzene";
        } else if (allSingle) {
            rType = RingType::CYCLOALKANE; parentNameRoot = "cyclo" + chainRoot(ringSize) + "ane";
        } else {
            rType = RingType::CYCLOALKENE; parentNameRoot = "cyclo" + chainRoot(ringSize);
        }
    }

    std::vector<std::vector<int>> &ringCandidates = state.ringCandidates;
    if (rType == RingType::FURAN || rType == RingType::THIOPHENE || rType == RingType::SELENOPHENE || rType == RingType::TELLUROPHENE || rType == RingType::PHOSPHININE || rType == RingType::PYRROLE || rType == RingType::PYRIDINE ||
        rType == RingType::PYRAN || rType == RingType::THIOPYRAN ||
        rType == RingType::PIPERIDINE || rType == RingType::PYRROLIDINE || rType == RingType::TETRAHYDROFURAN || rType == RingType::TETRAHYDROTHIOPHENE ||
        rType == RingType::AZEPINE || rType == RingType::OXEPINE ||
        rType == RingType::THIEPINE || rType == RingType::SELENEPINE ||
        rType == RingType::TELLUREPINE) {
        int hNode = ringHeteroNodes[0];
        int hIdx = -1;
        for (int i = 0; i < ringSize; ++i) {
            if (ringCycle[i] == hNode) { hIdx = i; break; }
        }
        std::vector<int> fwd(ringSize), bwd(ringSize);
        for (int i = 0; i < ringSize; ++i) {
            fwd[i] = ringCycle[(hIdx + i) % ringSize];
            bwd[i] = ringCycle[(hIdx - i + ringSize) % ringSize];
        }
        ringCandidates.push_back(fwd);
        ringCandidates.push_back(bwd);
    } else if (rType == RingType::IMIDAZOLE || rType == RingType::PYRAZOLE) {
        int hNH = pickAzolePyrrolicNitrogen(g, ringCycle, ringHeteroNodes[0], ringHeteroNodes[1]);
        int hN = (hNH == ringHeteroNodes[0]) ? ringHeteroNodes[1] : ringHeteroNodes[0];
        int hIdx = -1;
        for (int i = 0; i < ringSize; ++i) {
            if (ringCycle[i] == hNH) { hIdx = i; break; }
        }
        std::vector<int> fwd(ringSize), bwd(ringSize);
        for (int i = 0; i < ringSize; ++i) {
            fwd[i] = ringCycle[(hIdx + i) % ringSize];
            bwd[i] = ringCycle[(hIdx - i + ringSize) % ringSize];
        }
        int reqOtherIdx = (rType == RingType::IMIDAZOLE) ? 2 : 1;
        if (fwd[reqOtherIdx] == hN) ringCandidates.push_back(fwd);
        if (bwd[reqOtherIdx] == hN) ringCandidates.push_back(bwd);
    } else if (rType == RingType::PYRIMIDINE || rType == RingType::PYRIDAZINE || rType == RingType::PYRAZINE ||
               rType == RingType::PIPERAZINE || rType == RingType::MORPHOLINE || rType == RingType::THIOMORPHOLINE ||
               rType == RingType::IMIDAZOLIDINE || rType == RingType::OXAZOLIDINE || rType == RingType::THIAZOLIDINE ||
               rType == RingType::PYRAZOLIDINE || rType == RingType::ISOXAZOLIDINE || rType == RingType::ISOTHIAZOLIDINE) {
        int n1 = ringHeteroNodes[0], n2 = ringHeteroNodes[1];
        int reqOtherIdx = (rType == RingType::PYRIDAZINE || rType == RingType::PYRAZOLIDINE ||
                           rType == RingType::ISOXAZOLIDINE || rType == RingType::ISOTHIAZOLIDINE) ? 1 :
                          (rType == RingType::PYRIMIDINE || rType == RingType::IMIDAZOLIDINE ||
                           rType == RingType::OXAZOLIDINE || rType == RingType::THIAZOLIDINE) ? 2 : 3;

        // A mixed-element pair (O/N or S/N, e.g. morpholine/oxazolidine) must
        // seed numbering ONLY from the more senior heteroatom (O > S > N,
        // the same seniority already used for the "oxa" before "aza"
        // heteroatom-replacement citation order elsewhere in this file) --
        // seeding from the junior one too would let the downstream
        // lowest-substituent-locant tie-break below silently override
        // heteroatom seniority. A same-element pair (N/N) has no such
        // ordering to violate, so both heteroatoms may seed, matching this
        // branch's own original PYRIMIDINE/PYRIDAZINE/PYRAZINE behavior.
        std::vector<int> seeds;
        if (g.nodes[n1].atomicNumber == g.nodes[n2].atomicNumber) {
            seeds = {n1, n2};
        } else {
            seeds = {(hwSeniorityRank(g.nodes[n1].atomicNumber) < hwSeniorityRank(g.nodes[n2].atomicNumber)) ? n1 : n2};
        }

        for (int seed : seeds) {
            int otherNode = (seed == n1) ? n2 : n1;
            int idx = -1;
            for (int i = 0; i < ringSize; ++i) {
                if (ringCycle[i] == seed) { idx = i; break; }
            }
            std::vector<int> fwd(ringSize), bwd(ringSize);
            for (int i = 0; i < ringSize; ++i) {
                fwd[i] = ringCycle[(idx + i) % ringSize];
                bwd[i] = ringCycle[(idx - i + ringSize) % ringSize];
            }
            if (fwd[reqOtherIdx] == otherNode) ringCandidates.push_back(fwd);
            if (bwd[reqOtherIdx] == otherNode) ringCandidates.push_back(bwd);
        }
    } else if (rType == RingType::DIOXOLANE || rType == RingType::DITHIOLANE || rType == RingType::DIOXANE || rType == RingType::DITHIANE) {
        // Same-element pair (O/O, S/S): unlike every branch above, there is
        // no fixed required relationship to filter candidates against --
        // the ring's own observed separation (already reduced to its
        // lowest-locants-compliant form in classifyMonocyclicHeteroRing,
        // and baked into outNameRoot/parentNameRoot there) is itself the
        // requirement. Re-derive it here identically and seed from both
        // heteroatoms (symmetric, like every other same-element branch).
        int n1 = ringHeteroNodes[0], n2 = ringHeteroNodes[1];
        int idx1 = -1, idx2 = -1;
        for (int i = 0; i < ringSize; ++i) {
            if (ringCycle[i] == n1) idx1 = i;
            if (ringCycle[i] == n2) idx2 = i;
        }
        int dist = std::abs(idx1 - idx2);
        int sep = std::min(dist, ringSize - dist);
        for (int seed : {n1, n2}) {
            int otherNode = (seed == n1) ? n2 : n1;
            int idx = (seed == n1) ? idx1 : idx2;
            std::vector<int> fwd(ringSize), bwd(ringSize);
            for (int i = 0; i < ringSize; ++i) {
                fwd[i] = ringCycle[(idx + i) % ringSize];
                bwd[i] = ringCycle[(idx - i + ringSize) % ringSize];
            }
            if (fwd[sep] == otherNode) ringCandidates.push_back(fwd);
            if (bwd[sep] == otherNode) ringCandidates.push_back(bwd);
        }
    } else if (rType == RingType::OXAZOLE || rType == RingType::ISOXAZOLE ||
               rType == RingType::THIAZOLE || rType == RingType::ISOTHIAZOLE ||
               rType == RingType::SELENAZOLE || rType == RingType::ISOSELENAZOLE) {
        int hOS = -1, hN = -1;
        int z0 = g.nodes[ringHeteroNodes[0]].atomicNumber;
        if (z0 == 8 || z0 == 16 || z0 == 34) {
            hOS = ringHeteroNodes[0]; hN = ringHeteroNodes[1];
        } else {
            hOS = ringHeteroNodes[1]; hN = ringHeteroNodes[0];
        }
        int hIdx = -1;
        for (int i = 0; i < ringSize; ++i) {
            if (ringCycle[i] == hOS) { hIdx = i; break; }
        }
        std::vector<int> fwd(ringSize), bwd(ringSize);
        for (int i = 0; i < ringSize; ++i) {
            fwd[i] = ringCycle[(hIdx + i) % ringSize];
            bwd[i] = ringCycle[(hIdx - i + ringSize) % ringSize];
        }
        int reqNIdx = (rType == RingType::ISOXAZOLE || rType == RingType::ISOTHIAZOLE || rType == RingType::ISOSELENAZOLE) ? 1 : 2;
        if (fwd[reqNIdx] == hN) ringCandidates.push_back(fwd);
        if (bwd[reqNIdx] == hN) ringCandidates.push_back(bwd);
    } else if (rType == RingType::GENERAL_HETEROCYCLE || rType == RingType::LARGE_HETEROCYCLE) {
        // P-22.2.2.1.3: seed from positions of the most-senior heteroatom
        int minRank = 99;
        for (int nodeIdx : ringHeteroNodes) {
            int r = hwSeniorityRank(g.nodes[nodeIdx].atomicNumber);
            if (r < minRank) minRank = r;
        }
        for (int st = 0; st < ringSize; ++st) {
            int z = g.nodes[ringCycle[st]].atomicNumber;
            if (hwSeniorityRank(z) == minRank) {
                std::vector<int> fwd2(ringSize), bwd2(ringSize);
                for (int i = 0; i < ringSize; ++i) {
                    fwd2[i] = ringCycle[(st + i) % ringSize];
                    bwd2[i] = ringCycle[(st - i + ringSize) % ringSize];
                }
                ringCandidates.push_back(fwd2);
                ringCandidates.push_back(bwd2);
            }
        }
    } else {
        for (int st = 0; st < ringSize; ++st) {
            std::vector<int> fwd(ringSize), bwd(ringSize);
            for (int i = 0; i < ringSize; ++i) {
                fwd[i] = ringCycle[(st + i) % ringSize];
                bwd[i] = ringCycle[(st - i + ringSize) % ringSize];
            }
            ringCandidates.push_back(fwd);
            ringCandidates.push_back(bwd);
        }
    }
    return true;
}

} // namespace iupac_core
