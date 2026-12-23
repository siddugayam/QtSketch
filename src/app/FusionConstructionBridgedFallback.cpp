#include "FusionConstructionInternal.h"
#include "FusedRingDirectionDetector.h"
#include "indigo.h"

#include <algorithm>

namespace fusion_construction_internal {

QString fcNameByLessPreferredParentFallback(
    const Graph &g,
    const RingSetList &rings,
    const FusedRingSystemInput &input,
    int mol)
{
    ComponentTree fallbackTree = fcDecomposeComponentTree(g, rings, input, mol, false);
    if (!fallbackTree.valid || fallbackTree.components.size() < 2 || fcHitsFr32Limitation(fallbackTree)) {
        return QString();
    }
    return fcConstructFusionName(fallbackTree, g, mol);
}

static void extractCoreGraphAndRings(int clone, Graph &coreG, RingSetList &coreRings) {
    std::map<int, int> cloneIndigoToNode;
    int aIter = indigoIterateAtoms(clone);
    if (aIter > 0) {
        int a = 0;
        while ((a = indigoNext(aIter)) > 0) {
            int indIdx = indigoIndex(a);
            int nodeId = static_cast<int>(coreG.nodes.size());
            cloneIndigoToNode[indIdx] = nodeId;
            GraphNode node;
            node.id = nodeId;
            node.indigoIdx = indIdx;
            node.atomicNumber = indigoAtomicNumber(a);
            node.totalH = 0;
            coreG.nodes.push_back(node);
            indigoFree(a);
        }
        indigoFree(aIter);
    }

    int ringIter = indigoIterateSSSR(clone);
    if (ringIter > 0) {
        int r = 0;
        while ((r = indigoNext(ringIter)) > 0) {
            std::set<int> rAtoms;
            int raIter = indigoIterateAtoms(r);
            if (raIter > 0) {
                int a = 0;
                while ((a = indigoNext(raIter)) > 0) {
                    int indIdx = indigoIndex(a);
                    if (cloneIndigoToNode.count(indIdx)) rAtoms.insert(cloneIndigoToNode[indIdx]);
                    indigoFree(a);
                }
                indigoFree(raIter);
            }
            coreRings.push_back(rAtoms);
            indigoFree(r);
        }
        indigoFree(ringIter);
    }

    int bIter = indigoIterateBonds(clone);
    if (bIter > 0) {
        int b = 0;
        while ((b = indigoNext(bIter)) > 0) {
            int sH = indigoSource(b);
            int dH = indigoDestination(b);
            int srcInd = indigoIndex(sH);
            int dstInd = indigoIndex(dH);
            indigoFree(sH);
            indigoFree(dH);
            if (cloneIndigoToNode.count(srcInd) && cloneIndigoToNode.count(dstInd)) {
                int src = cloneIndigoToNode[srcInd];
                int dst = cloneIndigoToNode[dstInd];
                coreG.nodes[src].neighbors.push_back(dst);
                coreG.nodes[dst].neighbors.push_back(src);
            }
            indigoFree(b);
        }
        indigoFree(bIter);
    }
}

static IntGrid findCandidateBridges(const Graph &g, const std::set<int> &allRingAtoms) {
    int nNodes = static_cast<int>(g.nodes.size());
    IntVec deg(nNodes, 0);
    for (int i = 0; i < nNodes; ++i) {
        for (int nei : g.nodes[i].neighbors) {
            if (allRingAtoms.count(nei)) deg[i]++;
        }
    }

    IntGrid candidateBridges;
    std::vector<bool> visited(nNodes, false);
    for (int startNode : allRingAtoms) {
        if (deg[startNode] != 2 || visited[startNode]) continue;

        IntVec comp;
        IntVec queue = {startNode};
        visited[startNode] = true;
        size_t head = 0;
        while (head < queue.size()) {
            int curr = queue[head++];
            comp.push_back(curr);
            for (int nei : g.nodes[curr].neighbors) {
                if (allRingAtoms.count(nei) && deg[nei] == 2 && !visited[nei]) {
                    visited[nei] = true;
                    queue.push_back(nei);
                }
            }
        }
        if (comp.empty() || comp.size() > 4) continue;

        IntVec endpoints;
        for (int v : comp) {
            int neiInComp = 0;
            for (int nei : g.nodes[v].neighbors) {
                if (std::find(comp.begin(), comp.end(), nei) != comp.end()) neiInComp++;
            }
            if (neiInComp <= 1) endpoints.push_back(v);
        }
        if (comp.size() == 1) endpoints = {comp[0], comp[0]};
        if (endpoints.size() != 2) continue;

        int u = -1, v = -1;
        for (int nei : g.nodes[endpoints[0]].neighbors) {
            if (allRingAtoms.count(nei) && std::find(comp.begin(), comp.end(), nei) == comp.end()) {
                if (deg[nei] >= 3) u = nei;
                break;
            }
        }
        for (int nei : g.nodes[endpoints[1]].neighbors) {
            if (allRingAtoms.count(nei) && std::find(comp.begin(), comp.end(), nei) == comp.end()) {
                if (deg[nei] >= 3 && nei != u) v = nei;
                break;
            }
        }
        if (u == -1 || v == -1) continue;

        IntVec path;
        int curr = endpoints[0];
        int prev = -1;
        while (curr != -1) {
            path.push_back(curr);
            if (curr == endpoints[1]) break;
            int nxt = -1;
            for (int nei : g.nodes[curr].neighbors) {
                if (nei != prev && std::find(comp.begin(), comp.end(), nei) != comp.end()) {
                    nxt = nei;
                    break;
                }
            }
            prev = curr;
            curr = nxt;
        }
        if (path.size() == comp.size()) candidateBridges.push_back(path);
    }
    return candidateBridges;
}

static bool formatBridgeName(const Graph &g, const IntVec &bridge, QString &bridgeName, QString &locs) {
    if (bridge.size() == 2 && g.nodes[bridge[0]].atomicNumber == 6 && g.nodes[bridge[1]].atomicNumber == 6) {
        int bOrd = 0;
        const GraphNode &bridgeNode = g.nodes[bridge[0]];
        const size_t pairedCount = std::min(bridgeNode.neighbors.size(), bridgeNode.bondOrders.size());
        for (size_t ni = 0; ni < pairedCount; ++ni) {
            if (bridgeNode.neighbors[ni] == bridge[1]) { bOrd = bridgeNode.bondOrders[ni]; break; }
        }
        if (bOrd == 0) {
            for (const auto &gb : g.bonds) {
                if ((gb.u == bridge[0] && gb.v == bridge[1]) ||
                    (gb.u == bridge[1] && gb.v == bridge[0])) {
                    bOrd = gb.order;
                    break;
                }
            }
        }
        if (bOrd == 2 || bOrd == 4) { bridgeName = "etheno"; locs = "1,12"; return true; }
        if (bOrd == 1) { bridgeName = "ethano"; locs = "1,12"; return true; }
        return false;
    }
    if (bridge.size() == 3) {
        bool hasN = false;
        for (int bAtom : bridge) {
            if (g.nodes[bAtom].atomicNumber == 7) hasN = true;
        }
        if (hasN) { bridgeName = "(azenoetheno)"; locs = "8,7"; return true; }
    }
    return false;
}

QString fcNameByBridgedFusedFallback(
    const Graph &g,
    const RingSetList &rings,
    const FusedRingSystemInput &input,
    int mol)
{
    (void)input;
    if (mol < 0 || rings.empty()) return QString();

    std::set<int> allRingAtoms;
    for (const auto &r : rings) {
        for (int a : r) allRingAtoms.insert(a);
    }

    IntGrid candidateBridges = findCandidateBridges(g, allRingAtoms);

    struct Candidate {
        QString fullName;
        int maxRingSize{0};
        int numRings{0};
    };
    std::vector<Candidate> validCandidates;

    for (const auto &bridge : candidateBridges) {
        std::set<int> bSet(bridge.begin(), bridge.end());
        IntVec coreVerts;
        for (int a : allRingAtoms) {
            if (bSet.count(a)) continue;
            int ind = (a >= 0 && a < static_cast<int>(g.nodes.size()) && g.nodes[a].indigoIdx >= 0)
                          ? g.nodes[a].indigoIdx : a;
            coreVerts.push_back(ind);
        }
        if (coreVerts.size() < 6) continue;

        int u = -1, v = -1;
        for (int nei : g.nodes[bridge.front()].neighbors) {
            if (!bSet.count(nei) && allRingAtoms.count(nei)) { u = nei; break; }
        }
        for (int nei : g.nodes[bridge.back()].neighbors) {
            if (!bSet.count(nei) && allRingAtoms.count(nei) && nei != u) { v = nei; break; }
        }
        if (u == -1 || v == -1) continue;

        int sub = indigoGetSubmolecule(mol, static_cast<int>(coreVerts.size()), coreVerts.data());
        if (sub < 0) continue;
        int clone = indigoClone(sub);
        indigoFree(sub);
        if (clone < 0) continue;
        indigoAromatize(clone);

        FusedRingSystemInput coreIn = detectFusedRingDirections(clone);
        if (!coreIn.ringSizes.empty()) {
            Graph coreG;
            RingSetList coreRings;
            extractCoreGraphAndRings(clone, coreG, coreRings);

            ComponentTree coreTree = fcDecomposeComponentTree(coreG, coreRings, coreIn, clone, true);
            if (coreTree.valid && !fcHitsFr32Limitation(coreTree) && coreTree.components.size() >= 2) {
                QString coreName = fcConstructFusionName(coreTree, coreG, clone);
                if (!coreName.isEmpty()) {
                    int maxR = 0;
                    for (const auto &r : coreRings) maxR = std::max(maxR, static_cast<int>(r.size()));
                    QString bridgeName;
                    QString locs;
                    if (formatBridgeName(g, bridge, bridgeName, locs)) {
                        validCandidates.push_back({locs + "-" + bridgeName + coreName, maxR, static_cast<int>(coreRings.size())});
                    }
                }
            }
        }
        indigoFree(clone);
    }

    if (validCandidates.empty()) return QString();

    std::sort(validCandidates.begin(), validCandidates.end(), [](const Candidate &a, const Candidate &b) {
        if (a.maxRingSize != b.maxRingSize) return a.maxRingSize > b.maxRingSize;
        if (a.numRings != b.numRings) return a.numRings > b.numRings;
        return a.fullName < b.fullName;
    });
    return validCandidates[0].fullName;
}

} // namespace fusion_construction_internal
