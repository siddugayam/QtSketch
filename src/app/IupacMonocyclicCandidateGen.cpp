#include "IupacCoreInternal.h"
#include "NameAssembly.h"
#include "IupacSpecialtyFunctionalNamer.h"
#include "IupacSpiroPeripheralNamer.h"
#include "indigo.h"
#include <QRegularExpression>
#include <QStringList>
#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <set>
#include <tuple>
#include <vector>

namespace iupac_core {

bool iupacGenerateMonocyclicCandidates(const FusedRuntimeEnv &env, MonocyclicWorkState &st) {
    const int mol = env.mol;
    const Graph &g = env.g;
    auto &stereoByGraphId = env.stereoByGraphId;
    const auto &allSSSRNodes = env.allSSSRNodes;
    auto &ringNodeSet = st.ringNodeSet;
    auto &ringSize = st.ringSize;
    auto &ringCycle = st.ringCycle;
    auto &ringHeteroNodes = st.ringHeteroNodes;
    auto &rType = st.rType;
    auto &ringCandidates = st.ringCandidates;
    auto &branchBondStereo = st.branchBondStereo;
    if (rType == RingType::FURAN || rType == RingType::THIOPHENE || rType == RingType::SELENOPHENE || rType == RingType::TELLUROPHENE || rType == RingType::PHOSPHININE || rType == RingType::PYRROLE || rType == RingType::PYRIDINE ||
        rType == RingType::PYRAN || rType == RingType::THIOPYRAN ||
        rType == RingType::PYRROLIDINE || rType == RingType::PIPERIDINE || rType == RingType::TETRAHYDROFURAN || rType == RingType::TETRAHYDROTHIOPHENE ||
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
        int n1 = ringHeteroNodes[0];
        int n2 = ringHeteroNodes[1];
        int reqOtherIdx = (rType == RingType::PYRIDAZINE || rType == RingType::PYRAZOLIDINE ||
                           rType == RingType::ISOXAZOLIDINE || rType == RingType::ISOTHIAZOLIDINE) ? 1 :
                          (rType == RingType::PYRIMIDINE || rType == RingType::IMIDAZOLIDINE ||
                           rType == RingType::OXAZOLIDINE || rType == RingType::THIAZOLIDINE) ? 2 : 3;

        // Same seniority-seeding rationale as the identical branch in
        // nameRingAsSubstituent (search for "must seed numbering ONLY from
        // the more senior heteroatom" for the full explanation).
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
    } else if (rType == RingType::OXAZOLE || rType == RingType::ISOXAZOLE || rType == RingType::THIAZOLE || rType == RingType::ISOTHIAZOLE) {
        int hOS = -1, hN = -1;
        int z0 = g.nodes[ringHeteroNodes[0]].atomicNumber;
        if (z0 == 8 || z0 == 16) {
            hOS = ringHeteroNodes[0];
            hN = ringHeteroNodes[1];
        } else {
            hOS = ringHeteroNodes[1];
            hN = ringHeteroNodes[0];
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
        int reqNIdx = (rType == RingType::ISOXAZOLE || rType == RingType::ISOTHIAZOLE) ? 1 : 2;
        if (fwd[reqNIdx] == hN) ringCandidates.push_back(fwd);
        if (bwd[reqNIdx] == hN) ringCandidates.push_back(bwd);
    } else if (rType == RingType::GENERAL_HETEROCYCLE || rType == RingType::LARGE_HETEROCYCLE) {
        // P-22.2.2.1.3: seed candidates from positions of the most-senior heteroatom
        // (lowest hwSeniorityRank value). All such positions as both fwd and bwd.
        int minRank = 99;
        for (int nodeIdx : ringHeteroNodes) {
            int z = g.nodes[nodeIdx].atomicNumber;
            int r = hwSeniorityRank(z);
            if (r < minRank) minRank = r;
        }

        for (int stIdx = 0; stIdx < ringSize; ++stIdx) {
            int nodeIdx = ringCycle[stIdx];
            int z = g.nodes[nodeIdx].atomicNumber;
            int r = hwSeniorityRank(z);
            if (r == minRank) {
                std::vector<int> fwd(ringSize), bwd(ringSize);
                for (int i = 0; i < ringSize; ++i) {
                    fwd[i] = ringCycle[(stIdx + i) % ringSize];
                    bwd[i] = ringCycle[(stIdx - i + ringSize) % ringSize];
                }
                ringCandidates.push_back(fwd);
                ringCandidates.push_back(bwd);
            }
        }
    } else {
        for (int stIdx = 0; stIdx < ringSize; ++stIdx) {
            std::vector<int> fwd(ringSize), bwd(ringSize);
            for (int i = 0; i < ringSize; ++i) {
                fwd[i] = ringCycle[(stIdx + i) % ringSize];
                bwd[i] = ringCycle[(stIdx - i + ringSize) % ringSize];
            }
            ringCandidates.push_back(fwd);
            ringCandidates.push_back(bwd);
        }
    }

    std::map<int, int> initialRingLocantMap;
    for (int node : ringNodeSet) initialRingLocantMap[node] = 1;
        StereoResult preEzRes = iupacProcessDoubleBondStereoImpl(DoubleBondStereoQuery{mol, g, ringNodeSet, initialRingLocantMap, stereoByGraphId, branchBondStereo, false, allSSSRNodes});
    if (!preEzRes.ok) {
        { st.earlyResult = IupacResult{false, "", preEzRes.error}; return false; }
    }
    return true;
}

} // namespace iupac_core
