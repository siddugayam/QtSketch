#include "FusionConstructionInternal.h"
#include "RetainedRingMatcher.h"

#include <bit>
#include <queue>

namespace fusion_construction_internal {

static int graphNodeToIndigoIdx(const Graph &g, int u) {
    if (u >= 0 && u < static_cast<int>(g.nodes.size()) && g.nodes[u].indigoIdx >= 0) {
        return g.nodes[u].indigoIdx;
    }
    return u;
}

ComponentTree fcDecomposeComponentTree(
    const Graph &g,
    const RingSetList &rings,
    const FusedRingSystemInput &input,
    int mol,
    bool allowFr32)
{
    (void)input;
    ComponentTree tree;
    int numRings = static_cast<int>(rings.size());
    if (numRings == 0) {
        tree.error = "No rings to decompose";
        return tree;
    }

    IntGrid ringAdj(numRings);
    for (int i = 0; i < numRings; ++i) {
        for (int j = i + 1; j < numRings; ++j) {
            std::vector<int> common;
            for (int a : rings[i]) {
                if (rings[j].count(a)) common.push_back(a);
            }
            if (common.size() < 2) continue;
            bool hasBond = false;
            for (size_t u = 0; u < common.size() && !hasBond; ++u) {
                for (size_t v = u + 1; v < common.size() && !hasBond; ++v) {
                    for (int nei : g.nodes[common[u]].neighbors) {
                        if (nei == common[v]) { hasBond = true; break; }
                    }
                }
            }
            if (hasBond) {
                ringAdj[i].push_back(j);
                ringAdj[j].push_back(i);
            }
        }
    }

    std::vector<FusionComponent> polyCandidates;
    if (mol >= 0) {
        const auto &registry = fullRegistry();
        auto findConnectedSubsets = [&](int targetK) {
            RingSetList result;
            if (targetK <= 0 || targetK > numRings || numRings > 20) return result;
            for (int mask = 1; mask < (1 << numRings); ++mask) {
                if (std::popcount(static_cast<unsigned int>(mask)) != targetK) continue;
                std::set<int> subset;
                int start = -1;
                for (int i = 0; i < numRings; ++i) {
                    if (mask & (1 << i)) { subset.insert(i); start = i; }
                }
                if (start == -1) continue;
                std::queue<int> q;
                std::set<int> vis;
                q.push(start);
                vis.insert(start);
                while (!q.empty()) {
                    int curr = q.front();
                    q.pop();
                    for (int nei : ringAdj[curr]) {
                        if (subset.count(nei) && !vis.count(nei)) {
                            vis.insert(nei);
                            q.push(nei);
                        }
                    }
                }
                if (vis.size() == subset.size()) result.push_back(subset);
            }
            return result;
        };

        for (int k = numRings; k >= 2; --k) {
            auto connectedK = findConnectedSubsets(k);
            for (const auto &subset : connectedK) {
                std::set<int> atomSet;
                std::set<int> indigoAtomSet;
                for (int r : subset) {
                    for (int u : rings[r]) {
                        atomSet.insert(u);
                        indigoAtomSet.insert(graphNodeToIndigoIdx(g, u));
                    }
                }
                for (const auto &sys : registry) {
                    if (static_cast<int>(atomSet.size()) != static_cast<int>(sys.peripheralLocants.size())) continue;
                    std::map<int, int> atomMap;
                    bool matched = matchesRetainedSystem(mol, indigoAtomSet, sys, atomMap);
                    if (!matched) {
                        SkeletonMatchResult skel;
                        matched = skeletonMatchRetainedSystem(mol, indigoAtomSet, sys, skel);
                    }
                    if (!matched) continue;
                    FusionComponent comp;
                    comp.name = sys.name;
                    comp.prefix = sys.fusionPrefix.isEmpty() ? (sys.name + "o") : sys.fusionPrefix;
                    comp.seniorityRank = sys.seniorityRank;
                    comp.ringCount = k;
                    comp.ringIndices = subset;
                    comp.atomIndices = atomSet;
                    polyCandidates.push_back(comp);
                }
            }
        }
    }

    std::vector<FusionComponent> monoComps;
    monoComps.reserve(static_cast<size_t>(numRings));
    for (int r = 0; r < numRings; ++r) {
        monoComps.push_back(fcClassifyMonocycle(r, rings[r], g));
    }

    std::vector<ComponentTree> candidateTrees;

    // Case A: All rings as monocycles
    {
        int bestP = 0;
        for (size_t i = 1; i < monoComps.size(); ++i) {
            if (monoComps[i].seniorityRank < monoComps[bestP].seniorityRank) {
                bestP = static_cast<int>(i);
            }
        }
        candidateTrees.push_back(fcBuildTreeFromComponents(monoComps, bestP, g));
    }

    // Case B: Each polyCandidate as parent, with remaining rings partitioned
    for (const auto &parentCand : polyCandidates) {
        std::set<int> parentRings = parentCand.ringIndices;
        std::vector<int> remainingRings;
        for (int r = 0; r < numRings; ++r) {
            if (!parentRings.count(r)) remainingRings.push_back(r);
        }
        {
            std::vector<FusionComponent> comps;
            comps.push_back(parentCand);
            for (int r : remainingRings) comps.push_back(monoComps[r]);
            candidateTrees.push_back(fcBuildTreeFromComponents(comps, 0, g));
        }
        {
            std::vector<FusionComponent> comps;
            comps.push_back(parentCand);
            std::set<int> assigned = parentRings;
            for (const auto &otherPoly : polyCandidates) {
                bool overlaps = false;
                for (int r : otherPoly.ringIndices) {
                    if (assigned.count(r)) { overlaps = true; break; }
                }
                if (!overlaps) {
                    comps.push_back(otherPoly);
                    for (int r : otherPoly.ringIndices) assigned.insert(r);
                }
            }
            for (int r : remainingRings) {
                if (!assigned.count(r)) {
                    comps.push_back(monoComps[r]);
                    assigned.insert(r);
                }
            }
            candidateTrees.push_back(fcBuildTreeFromComponents(comps, 0, g));
        }
    }

    // Case C: Heteromonocycle parent with greedy polycycles in remaining rings
    for (size_t m = 0; m < monoComps.size(); ++m) {
        if (monoComps[m].seniorityRank >= 100) continue;
        std::set<int> assigned = {static_cast<int>(m)};
        std::vector<FusionComponent> comps;
        comps.push_back(monoComps[m]);
        for (const auto &poly : polyCandidates) {
            bool overlaps = false;
            for (int r : poly.ringIndices) {
                if (assigned.count(r)) { overlaps = true; break; }
            }
            if (!overlaps) {
                comps.push_back(poly);
                for (int r : poly.ringIndices) assigned.insert(r);
            }
        }
        for (size_t r = 0; r < monoComps.size(); ++r) {
            if (!assigned.count(static_cast<int>(r))) comps.push_back(monoComps[r]);
        }
        candidateTrees.push_back(fcBuildTreeFromComponents(comps, 0, g));
    }

    if (candidateTrees.empty()) {
        tree.error = "No valid decomposition found";
        return tree;
    }

    ComponentTree bestTree;
    ParentScore bestScore;
    bool found = false;
    bool bestAllNamed = false;
    for (size_t i = 0; i < candidateTrees.size(); ++i) {
        if (!allowFr32 && fcHitsFr32Limitation(candidateTrees[i])) continue;
        bool allNamed = true;
        for (const auto &c : candidateTrees[i].components) {
            if (c.name.isEmpty()) { allNamed = false; break; }
        }
        ParentScore s = fcScoreTree(candidateTrees[i], g);
        if (!found || (allNamed && !bestAllNamed) || (allNamed == bestAllNamed && bestScore < s)) {
            bestScore = s;
            bestTree = candidateTrees[i];
            bestAllNamed = allNamed;
            found = true;
        }
    }

    if (!found) {
        tree.error = "No valid decomposition found";
        return tree;
    }
    if (mol >= 0) fcApplyBenzoheterocycleMerging(bestTree, g, mol);
    return bestTree;
}

void fcApplyBenzoheterocycleMerging(ComponentTree &tree, const Graph &g, int mol) {
    if (!tree.valid || tree.components.size() < 2 || mol < 0) return;

    std::map<QString, int> prefixCounts;
    for (const auto &c : tree.components) prefixCounts[c.prefix]++;
    for (const auto &pair : prefixCounts) {
        if (pair.second >= 2) return;
    }

    const auto &registry = fullRegistry();
    for (size_t ji = 0; ji < tree.junctions.size(); ++ji) {
        int i1 = tree.junctions[ji].comp1;
        int i2 = tree.junctions[ji].comp2;
        if (i1 < 0 || i2 < 0 || i1 >= static_cast<int>(tree.components.size()) || i2 >= static_cast<int>(tree.components.size())) continue;

        int bIdx = -1;
        int hIdx = -1;
        if (tree.components[i1].ringCount == 1 && tree.components[i1].seniorityRank >= 100 &&
            tree.components[i2].ringCount == 1 && tree.components[i2].seniorityRank < 100) {
            bIdx = i1;
            hIdx = i2;
        } else if (tree.components[i2].ringCount == 1 && tree.components[i2].seniorityRank >= 100 &&
                   tree.components[i1].ringCount == 1 && tree.components[i1].seniorityRank < 100) {
            bIdx = i2;
            hIdx = i1;
        }
        if (bIdx == -1 || hIdx == -1) continue;

        std::set<int> combAtoms = tree.components[bIdx].atomIndices;
        combAtoms.insert(tree.components[hIdx].atomIndices.begin(), tree.components[hIdx].atomIndices.end());
        std::set<int> indigoCombAtoms;
        for (int u : combAtoms) indigoCombAtoms.insert(graphNodeToIndigoIdx(g, u));

        for (const auto &sys : registry) {
            if (static_cast<int>(combAtoms.size()) != static_cast<int>(sys.peripheralLocants.size())) continue;
            std::map<int, int> atomMap;
            bool matched = matchesRetainedSystem(mol, indigoCombAtoms, sys, atomMap);
            if (!matched) {
                SkeletonMatchResult skel;
                matched = skeletonMatchRetainedSystem(mol, indigoCombAtoms, sys, skel);
            }
            if (!matched) continue;
            FusionComponent merged;
            merged.name = sys.name;
            merged.prefix = sys.fusionPrefix.isEmpty() ? (sys.name + "o") : sys.fusionPrefix;
            merged.seniorityRank = sys.seniorityRank;
            merged.ringCount = 2;
            merged.isMergedBenzoheterocycle = true;
            merged.ringIndices = tree.components[bIdx].ringIndices;
            merged.ringIndices.insert(tree.components[hIdx].ringIndices.begin(), tree.components[hIdx].ringIndices.end());
            merged.atomIndices = combAtoms;

            std::vector<FusionComponent> newComps;
            for (size_t c = 0; c < tree.components.size(); ++c) {
                if (static_cast<int>(c) != bIdx && static_cast<int>(c) != hIdx) {
                    newComps.push_back(tree.components[c]);
                }
            }
            newComps.push_back(merged);

            int bestP = 0;
            for (size_t c = 1; c < newComps.size(); ++c) {
                bool cHetero = (newComps[c].seniorityRank < 100);
                bool bestHetero = (newComps[bestP].seniorityRank < 100);
                if (cHetero != bestHetero) {
                    if (cHetero) bestP = static_cast<int>(c);
                } else if (newComps[c].ringCount != newComps[bestP].ringCount) {
                    if (newComps[c].ringCount > newComps[bestP].ringCount) bestP = static_cast<int>(c);
                } else if (newComps[c].seniorityRank < newComps[bestP].seniorityRank) {
                    bestP = static_cast<int>(c);
                }
            }
            tree = fcBuildTreeFromComponents(newComps, bestP, g);
            return;
        }
    }
}

} // namespace fusion_construction_internal
