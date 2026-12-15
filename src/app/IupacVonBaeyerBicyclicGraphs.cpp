#include "IupacVonBaeyerNamer.h"
#include "NameAssembly.h"
#include "indigo.h"
#include <QStringList>
#include <algorithm>
#include <bit>
#include <climits>
#include <functional>
#include <map>
#include <set>
#include <tuple>
#include <utility>
#include <vector>
#include "IupacVonBaeyerInternal.h"

using namespace von_baeyer_internal;

std::vector<Graph> buildBicyclicCandidateGraphs(
    const Graph &g,
    int mol,
    const std::map<int, int> *indigoToGraphIdx,
    const std::set<int> &ringUnionNodes,
    bool allowAromaticRing)
{
    int V_ring = static_cast<int>(ringUnionNodes.size());
    if (V_ring < 3 || V_ring > 40) return {};
    for (int n : ringUnionNodes) {
        if (g.nodes[n].atomicNumber != 6 && hwSeniorityRank(g.nodes[n].atomicNumber) == 99) {
            return {};
        }
    }
    int ringEdges = 0;
    std::set<int> aromAtoms;
    int aromBondCount = 0;
    for (const auto &gb : g.bonds) {
        if (ringUnionNodes.count(gb.u) && ringUnionNodes.count(gb.v)) {
            if (gb.order == 4) {
                aromAtoms.insert(gb.u);
                aromAtoms.insert(gb.v);
                aromBondCount++;
            } else if (gb.order != 1 && gb.order != 2 && gb.order != 3) {
                return {};
            }
            ringEdges++;
        }
    }
    if (ringEdges - V_ring + 1 != 2) return {};

    std::set<int> vis{*ringUnionNodes.begin()};
    std::vector<int> q{*ringUnionNodes.begin()};
    for (size_t head = 0; head < q.size(); ++head) {
        for (int nei : g.nodes[q[head]].neighbors) {
            if (ringUnionNodes.count(nei) && vis.insert(nei).second) q.push_back(nei);
        }
    }
    if (vis.size() != ringUnionNodes.size()) return {};

    std::vector<Graph> out;
    if (aromBondCount == 0) {
        out.push_back(g);
        return out;
    }
    if (!allowAromaticRing) return {};

    int nonAromRingEdges = ringEdges - aromBondCount;
    if (aromAtoms.size() == 6 && aromBondCount == 6 && nonAromRingEdges >= 2) {
        bool allC = true;
        for (int a : aromAtoms) {
            if (g.nodes[a].atomicNumber != 6) { allC = false; break; }
        }
        if (allC) {
            std::vector<int> cyc;
            int prevA = -1, curA = *aromAtoms.begin();
            for (int step = 0; step < 6; ++step) {
                cyc.push_back(curA);
                int nxtA = -1;
                for (size_t k = 0; k < g.nodes[curA].neighbors.size(); ++k) {
                    int nb = g.nodes[curA].neighbors[k];
                    if (aromAtoms.count(nb) && nb != prevA && g.nodes[curA].bondOrders[k] == 4) {
                        nxtA = nb;
                        break;
                    }
                }
                if (nxtA == -1) break;
                prevA = curA;
                curA = nxtA;
            }
            if (cyc.size() == 6 && curA == cyc[0]) {
                for (int phase = 0; phase < 2; ++phase) {
                    Graph gk = g;
                    auto setEdge = [&](int u, int v, int ord) {
                        for (auto &gb : gk.bonds) {
                            if ((gb.u == u && gb.v == v) || (gb.u == v && gb.v == u)) gb.order = ord;
                        }
                        for (size_t k = 0; k < gk.nodes[u].neighbors.size(); ++k) {
                            if (gk.nodes[u].neighbors[k] == v) gk.nodes[u].bondOrders[k] = ord;
                        }
                        for (size_t k = 0; k < gk.nodes[v].neighbors.size(); ++k) {
                            if (gk.nodes[v].neighbors[k] == u) gk.nodes[v].bondOrders[k] = ord;
                        }
                    };
                    for (int k = 0; k < 6; ++k) {
                        setEdge(cyc[k], cyc[(k + 1) % 6], ((k + phase) % 2 == 0) ? 1 : 2);
                    }
                    out.push_back(std::move(gk));
                }
                return out;
            }
        }
    }

    if (mol >= 0 && indigoToGraphIdx != nullptr && nonAromRingEdges >= 1) {
        int kekMol = indigoClone(mol);
        if (kekMol >= 0) {
            indigoDearomatize(kekMol);
            std::map<std::pair<int, int>, int> kekBondOrders;
            int bIter = indigoIterateBonds(kekMol);
            if (bIter >= 0) {
                int bHandle = 0;
                while ((bHandle = indigoNext(bIter)) != 0) {
                    int bs = indigoSource(bHandle), be = indigoDestination(bHandle);
                    int is = indigoIndex(bs), ie = indigoIndex(be);
                    int ord = indigoBondOrder(bHandle);
                    indigoFree(bs); indigoFree(be); indigoFree(bHandle);
                    auto itU = indigoToGraphIdx->find(is);
                    auto itV = indigoToGraphIdx->find(ie);
                    if (itU != indigoToGraphIdx->end() && itV != indigoToGraphIdx->end()) {
                        int gu = itU->second, gv = itV->second;
                        if (ringUnionNodes.count(gu) && ringUnionNodes.count(gv) && ord >= 1 && ord <= 3) {
                            kekBondOrders[{std::min(gu, gv), std::max(gu, gv)}] = ord;
                        }
                    }
                }
                indigoFree(bIter);
            }
            indigoFree(kekMol);
            Graph gk = g;
            bool allResolved = !kekBondOrders.empty();
            for (auto &gb : gk.bonds) {
                if (ringUnionNodes.count(gb.u) && ringUnionNodes.count(gb.v) && gb.order == 4) {
                    auto key = std::make_pair(std::min(gb.u, gb.v), std::max(gb.u, gb.v));
                    auto it = kekBondOrders.find(key);
                    if (it == kekBondOrders.end()) { allResolved = false; break; }
                    gb.order = it->second;
                }
            }
            if (allResolved) {
                for (size_t u = 0; u < gk.nodes.size(); ++u) {
                    if (!ringUnionNodes.count(static_cast<int>(u))) continue;
                    for (size_t k = 0; k < gk.nodes[u].neighbors.size(); ++k) {
                        int v = gk.nodes[u].neighbors[k];
                        if (!ringUnionNodes.count(v)) continue;
                        if (gk.nodes[u].bondOrders[k] == 4) {
                            auto key = std::make_pair(std::min(static_cast<int>(u), v), std::max(static_cast<int>(u), v));
                            auto it = kekBondOrders.find(key);
                            if (it == kekBondOrders.end()) { allResolved = false; break; }
                            gk.nodes[u].bondOrders[k] = it->second;
                        }
                    }
                    if (!allResolved) break;
                }
            }
            if (allResolved) {
                return enumerateCanonicalKekuleCandidates(g, ringUnionNodes, kekBondOrders, std::move(gk));
            }
        }
    }
    if (countRingHeteroatoms(g, ringUnionNodes) >= 2) {
        std::vector<Graph> localKek = resolveLocalAromaticKekule(g, ringUnionNodes);
        if (!localKek.empty()) return localKek;
    }
    return {};
}


RetainedCageResult evaluateRetainedCageSystem(
    const Graph &g,
    const std::set<int> &cageNodes,
    int ringCount)
{
    RetainedCageResult res;
    if (cageNodes.size() != 10 && cageNodes.size() != 8) return res;

    bool validSkeleton = true;
    res.ringNodesVec.assign(cageNodes.begin(), cageNodes.end());
    std::map<int, int> graphToRingIdx;
    for (size_t i = 0; i < res.ringNodesVec.size(); ++i) {
        graphToRingIdx[res.ringNodesVec[i]] = static_cast<int>(i);
        if (g.nodes[res.ringNodesVec[i]].atomicNumber != 6) validSkeleton = false;
    }
    if (!validSkeleton) return res;

    res.ringAdj.assign(res.ringNodesVec.size(), {});
    for (const auto &gb : g.bonds) {
        if (cageNodes.count(gb.u) && cageNodes.count(gb.v)) {
            if (gb.order != 1) { validSkeleton = false; break; }
            res.ringAdj[graphToRingIdx[gb.u]].push_back(graphToRingIdx[gb.v]);
            res.ringAdj[graphToRingIdx[gb.v]].push_back(graphToRingIdx[gb.u]);
        }
    }
    if (!validSkeleton) return res;

    // Connectivity
    std::set<int> visited;
    std::vector<int> q = {0};
    visited.insert(0);
    size_t head = 0;
    while (head < q.size()) {
        int curr = q[head++];
        for (int nei : res.ringAdj[curr]) {
            if (!visited.count(nei)) {
                visited.insert(nei);
                q.push_back(nei);
            }
        }
    }
    if (visited.size() != res.ringNodesVec.size()) return res;

    std::vector<std::vector<int>> refGraph;
    if (cageNodes.size() == 10 && (ringCount == -1 || ringCount == 3)) {
        int deg3 = 0, deg2 = 0;
        for (const auto &adj : res.ringAdj) {
            if (adj.size() == 3) deg3++;
            else if (adj.size() == 2) deg2++;
            else { validSkeleton = false; break; }
        }
        if (validSkeleton && deg3 == 4 && deg2 == 6) {
            refGraph = {{1,7,8}, {0,2}, {1,3,9}, {2,4}, {3,5,8}, {4,6}, {5,7,9}, {6,0}, {0,4}, {2,6}};
            res.baseName = "adamantane";
        } else {
            return res;
        }
    } else if (cageNodes.size() == 8 && (ringCount == -1 || ringCount == 5)) {
        int deg3 = 0;
        for (const auto &adj : res.ringAdj) {
            if (adj.size() == 3) deg3++;
            else { validSkeleton = false; break; }
        }
        if (validSkeleton && deg3 == 8) {
            refGraph = {
                {1, 5, 7}, {0, 2, 4}, {1, 3, 7}, {2, 4, 6},
                {1, 3, 5}, {0, 4, 6}, {3, 5, 7}, {0, 2, 6}
            };
            res.baseName = "cubane";
        } else {
            return res;
        }
    } else {
        return res;
    }

    std::vector<int> currentMapping(res.ringNodesVec.size(), -1);
    std::vector<bool> mappedRef(refGraph.size(), false);

    auto findIsos = [&](auto &self, int u) -> void {
        if (u == static_cast<int>(res.ringNodesVec.size())) {
            res.allMappings.push_back(currentMapping);
            return;
        }
        for (int i = 0; i < static_cast<int>(refGraph.size()); ++i) {
            if (!mappedRef[i]) {
                if (res.ringAdj[u].size() != refGraph[i].size()) continue;
                bool edgeMatch = true;
                for (int v = 0; v < u; ++v) {
                    bool edgeG = false;
                    for (int nei : res.ringAdj[u]) if (nei == v) edgeG = true;
                    bool edgeRef = false;
                    for (int nei : refGraph[i]) if (nei == currentMapping[v]) edgeRef = true;
                    if (edgeG != edgeRef) { edgeMatch = false; break; }
                }
                if (edgeMatch) {
                    currentMapping[u] = i;
                    mappedRef[i] = true;
                    self(self, u + 1);
                    mappedRef[i] = false;
                }
            }
        }
    };
    findIsos(findIsos, 0);

    if (!res.allMappings.empty()) {
        res.valid = true;
    }
    return res;
}

