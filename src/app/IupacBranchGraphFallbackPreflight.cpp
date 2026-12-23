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

QString iupacNameSideBranchNeighbor(const BranchGraphQuery &q,
                                      BranchSideMapCache &cache,
                                      const SideBranchNeighborQuery &sq) {
    const Graph &g = q.g;
    int parentIdx = q.parentIdx;
    const std::vector<std::set<int>> &allIndependentRings = q.allIndependentRings;
    const std::set<int> &forbiddenNodes = q.forbiddenNodes;
    const std::map<int, QChar> &stereoByGraphId = q.stereoByGraphId;
    int mol = q.mol;
    const std::map<std::pair<int, int>, QChar> &branchBondStereo = q.branchBondStereo;
    int nei = sq.nei;
    int cNode = sq.cNode;
    const std::set<int> &pathSet = sq.pathSet;
    std::set<int> *candStereoOut = sq.candStereoOut;
    std::set<std::pair<int, int>> *candBondsOut = sq.candBondsOut;
    bool &sideMapsReady = cache.ready;
    ChalcogenOxidationSets &sideChalc = cache.chalc;
    std::map<int, int> &sideCarbonSulfonamide = cache.carbonSulfonamide;
    std::map<int, int> &sideCarbonSulfinamide = cache.carbonSulfinamide;
    std::function<void()> &noEnsureStereo = cache.noEnsureStereo;
        int z = g.nodes[nei].atomicNumber;
        if (z == 9 || z == 17 || z == 35 || z == 53) {
            if (g.nodes[nei].neighbors.size() != 1 || g.nodes[nei].bondOrders[0] != 1) {
                return QString();
            }
            return halogenPrefix(z);
        }
        // Preserve existing Phase 16/44 acyclic side-branch azide rejection pins (Tests 606/golden Row 546).
        if (z == 7 && isAzideNitrogen(nei, cNode, g)) {
            return QString();
        }
        std::set<int> sideForbidden = forbiddenNodes;
        sideForbidden.insert(pathSet.begin(), pathSet.end());
        if (parentIdx >= 0) sideForbidden.insert(parentIdx);
        if (!sideMapsReady) {
            sideChalc = classifyChalcogenOxidationStates(g);
            // Preserve golden Row 707 / Test 767 ring-attached sulfoxide exclusion while allowing
            // purely acyclic sulfoxide substituents in branch side chains (e.g. fulvestrant).
            std::set<int> allSideRingNodes;
            for (const auto &r : allIndependentRings) {
                allSideRingNodes.insert(r.begin(), r.end());
            }
            for (auto itS = sideChalc.sulfoxideSulfurs.begin(); itS != sideChalc.sulfoxideSulfurs.end(); ) {
                bool touchesRing = false;
                for (int sNei : g.nodes[*itS].neighbors) {
                    if (allSideRingNodes.count(sNei)) { touchesRing = true; break; }
                }
                if (touchesRing) itS = sideChalc.sulfoxideSulfurs.erase(itS);
                else ++itS;
            }
            populateCarbonSulfonamides(g, sideCarbonSulfonamide, sideCarbonSulfinamide);
            sideMapsReady = true;
        }
        SubstituentContext sideCtx{
            g, mol, allIndependentRings, sideChalc,
            sideCarbonSulfonamide, sideCarbonSulfinamide,
            stereoByGraphId, noEnsureStereo, candStereoOut,
            &branchBondStereo, candBondsOut, &pathSet, nullptr, false
        };
        return nameSubstituentSubtree(nei, cNode, sideForbidden, sideCtx);
}

bool iupacPreflightBranchGraphFallback(const BranchGraphQuery &query,
                                       const std::vector<std::vector<int>> &allPaths,
                                       std::set<int> &outFragmentNodeSet,
                                       std::set<std::vector<int>> &outCandPathSet) {
    const Graph &g = query.g;
    int rootIdx = query.rootIdx;
    int parentIdx = query.parentIdx;
    const std::set<int> &forbiddenNodes = query.forbiddenNodes;
    const std::map<int, QChar> &stereoByGraphId = query.stereoByGraphId;
    std::set<int> *handledBranchStereoIds = query.handledBranchStereoIds;
    int mol = query.mol;
    const std::map<std::pair<int, int>, QChar> &branchBondStereo = query.branchBondStereo;
    std::set<std::pair<int, int>> *handledBranchBonds = query.handledBranchBonds;
    // Fallback: two-armed and generalized chain enumeration for branch-at-unsaturation substituents
    // (e.g. isopropenyl, 2-methylprop-2-en-1-yl) where Point 4 rejected the attachment-at-0 candidates.
    // Deliberate feature limits:
    // 1. Acyl rejection: if parentIdx is a carbonyl carbon (C=O neighbor), reject to protect acyl callers.
    // 2. Molecule-based fragment-wide stereo rejection: reject if the substituent fragment contains
    //    any atom with nonzero stereocenter type, any double bond with specified bond stereo, or
    //    supplementary stereo map entries. Unspecified internal double bonds remain eligible.
    // 3. Composition reuse: reuse existing substituent citation/grouping machinery as-is.

    if (parentIdx >= 0 && parentIdx < static_cast<int>(g.nodes.size()) && g.nodes[parentIdx].atomicNumber == 6) {
        for (size_t k = 0; k < g.nodes[parentIdx].neighbors.size(); ++k) {
            int pNei = g.nodes[parentIdx].neighbors[k];
            if (g.nodes[pNei].atomicNumber == 8 && g.nodes[parentIdx].bondOrders[k] == 2) {
                return false;
            }
        }
    }

    // Molecule-based fragment-wide stereo rejection:
    // Collect substituent fragment by traversing from rootIdx, excluding parentIdx and inherited forbidden atoms.
    // Include off-path and heteroatom-connected branches; use a visited set to terminate cycles.
    std::set<int> &fragmentNodeSet = outFragmentNodeSet;
    fragmentNodeSet.clear();
    if (rootIdx >= 0 && rootIdx < static_cast<int>(g.nodes.size()) && !forbiddenNodes.count(rootIdx) && rootIdx != parentIdx) {
        std::vector<int> q;
        fragmentNodeSet.insert(rootIdx);
        q.push_back(rootIdx);
        size_t head = 0;
        while (head < q.size()) {
            int u = q[head++];
            if (u < 0 || u >= static_cast<int>(g.nodes.size())) continue;
            for (size_t k = 0; k < g.nodes[u].neighbors.size(); ++k) {
                int nei = g.nodes[u].neighbors[k];
                if (nei == parentIdx) continue;
                if (forbiddenNodes.count(nei)) continue;
                if (fragmentNodeSet.insert(nei).second) {
                    q.push_back(nei);
                }
            }
        }
    }
    if (fragmentNodeSet.empty()) {
        return false;
    }

    // 1. Reject if mol is unavailable.
    if (mol <= 0) {
        return false;
    }

    struct IndigoHandleGuard {
        int handle = 0;
        explicit IndigoHandleGuard(int h = 0) : handle(h) {}
        ~IndigoHandleGuard() { reset(); }
        void reset(int h = 0) {
            if (handle > 0) {
                indigoFree(handle);
            }
            handle = h;
        }
        int get() const { return handle; }
        IndigoHandleGuard(const IndigoHandleGuard &) = delete;
        IndigoHandleGuard &operator=(const IndigoHandleGuard &) = delete;
    };

    // 2. Iterate actual molecule atoms, recording Indigo indices, atomic numbers, and stereocenter type.
    int rawAtomIter = indigoIterateAtoms(mol);
    if (rawAtomIter < 0) {
        return false;
    }
    IndigoHandleGuard atomIter(rawAtomIter);

    struct MolAtomInfo {
        int atomicNumber = 0;
        int stereoType = 0;
    };
    std::map<int, MolAtomInfo> molAtoms;

    while (true) {
        int rawAtom = indigoNext(atomIter.get());
        if (rawAtom < 0) {
            return false;
        }
        if (rawAtom == 0) {
            break;
        }
        IndigoHandleGuard atomHandle(rawAtom);

        int aIdx = indigoIndex(atomHandle.get());
        if (aIdx < 0) return false;

        int z = indigoAtomicNumber(atomHandle.get());
        if (z < 0) return false;

        int sType = indigoStereocenterType(atomHandle.get());
        if (sType < 0) return false;

        molAtoms[aIdx] = {z, sType};
    }
    atomIter.reset();

    // 3. Resolve fragment nodes through g.nodes[node].indigoIdx.
    // Require existing indices, matching elements, and unique mappings.
    // 4. Reject if any fragment atom has a nonzero stereocenter type.
    std::set<int> fragmentIndigoIndices;
    for (int node : fragmentNodeSet) {
        if (node < 0 || node >= static_cast<int>(g.nodes.size())) {
            return false;
        }
        int indIdx = g.nodes[node].indigoIdx;
        auto it = molAtoms.find(indIdx);
        if (it == molAtoms.end()) {
            return false;
        }
        if (g.nodes[node].atomicNumber != it->second.atomicNumber) {
            return false;
        }
        if (!fragmentIndigoIndices.insert(indIdx).second) {
            return false;
        }
        if (it->second.stereoType != 0 &&
            !(it->second.stereoType == INDIGO_ABS && handledBranchStereoIds && stereoByGraphId.count(node))) {
            return false;
        }
    }

    // 5. Iterate actual molecule bonds. Reject if any double bond wholly inside the fragment has nonzero indigoBondStereo.
    int rawBondIter = indigoIterateBonds(mol);
    if (rawBondIter < 0) {
        return false;
    }
    IndigoHandleGuard bondIter(rawBondIter);

    while (true) {
        int rawBond = indigoNext(bondIter.get());
        if (rawBond < 0) {
            return false;
        }
        if (rawBond == 0) {
            break;
        }
        IndigoHandleGuard bondHandle(rawBond);

        int rawSrc = indigoSource(bondHandle.get());
        if (rawSrc < 0) return false;
        IndigoHandleGuard srcHandle(rawSrc);

        int rawDst = indigoDestination(bondHandle.get());
        if (rawDst < 0) return false;
        IndigoHandleGuard dstHandle(rawDst);

        int srcIdx = indigoIndex(srcHandle.get());
        int dstIdx = indigoIndex(dstHandle.get());
        if (srcIdx < 0 || dstIdx < 0) return false;

        int bOrder = indigoBondOrder(bondHandle.get());
        if (bOrder < 0) return false;

        int bStereo = indigoBondStereo(bondHandle.get());
        if (bStereo < 0) return false;

        if (bOrder == 2 && fragmentIndigoIndices.count(srcIdx) && fragmentIndigoIndices.count(dstIdx)) {
            if (bStereo != 0) {
                auto gKey = std::make_pair(std::min(srcIdx, dstIdx), std::max(srcIdx, dstIdx));
                int gu = -1, gv = -1;
                for (int fn : fragmentNodeSet) {
                    if (g.nodes[fn].indigoIdx == srcIdx) gu = fn;
                    else if (g.nodes[fn].indigoIdx == dstIdx) gv = fn;
                }
                bool coveredByMap = (gu >= 0 && gv >= 0 &&
                    branchBondStereo.count(std::make_pair(std::min(gu, gv), std::max(gu, gv))) > 0);
                Q_UNUSED(gKey);
                if (!coveredByMap) {
                    return false;
                }
            }
        }
    }
    bondIter.reset();

    // Reject only unhandled fragment stereo/bond CIP entries if caller did not pass tracking sets.
    for (int node : fragmentNodeSet) {
        if (stereoByGraphId.count(node) && !handledBranchStereoIds) {
            return false;
        }
        for (int nei : g.nodes[node].neighbors) {
            if (fragmentNodeSet.count(nei)) {
                if (branchBondStereo.count(std::make_pair(std::min(node, nei), std::max(node, nei))) && !handledBranchBonds) {
                    return false;
                }
            }
        }
    }

    std::set<std::vector<int>> &candidatePathSet = outCandPathSet;
    candidatePathSet.clear();

    // Single arms: both directions
    for (const auto &arm : allPaths) {
        candidatePathSet.insert(arm);
        std::vector<int> revArm(arm.rbegin(), arm.rend());
        candidatePathSet.insert(revArm);
    }

    // Pairs of arms sharing only rootIdx: both directions
    for (size_t i = 0; i < allPaths.size(); ++i) {
        if (allPaths[i].size() < 2) continue;
        std::set<int> armISet(allPaths[i].begin() + 1, allPaths[i].end());
        for (size_t j = i + 1; j < allPaths.size(); ++j) {
            if (allPaths[j].size() < 2) continue;
            bool onlyRootShared = true;
            for (size_t k = 1; k < allPaths[j].size(); ++k) {
                if (armISet.count(allPaths[j][k])) {
                    onlyRootShared = false;
                    break;
                }
            }
            if (onlyRootShared) {
                std::vector<int> combined;
                for (int k = static_cast<int>(allPaths[i].size()) - 1; k >= 1; --k) {
                    combined.push_back(allPaths[i][k]);
                }
                combined.push_back(rootIdx);
                for (size_t k = 1; k < allPaths[j].size(); ++k) {
                    combined.push_back(allPaths[j][k]);
                }
                candidatePathSet.insert(combined);
                std::vector<int> revCombined(combined.rbegin(), combined.rend());
                candidatePathSet.insert(revCombined);
            }
        }
    }
    return true;
}

} // namespace iupac_core
