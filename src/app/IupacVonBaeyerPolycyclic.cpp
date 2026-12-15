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

PolycyclicEvalResult evaluatePolycyclicVonBaeyerSystem(
    const Graph& g,
    const std::set<int>& ringUnionNodes,
    const std::vector<std::pair<int, QString>>& ringSubstituents,
    const std::set<int>& principalRingAtoms)
{
    PolycyclicEvalResult res;
    int V_ring = static_cast<int>(ringUnionNodes.size());
    if (V_ring < 3 || V_ring > 56) {
        res.error = "Ring size out of bounds.";
        return res;
    }

    for (int n : ringUnionNodes) {
        if (g.nodes[n].atomicNumber != 6 && hwSeniorityRank(g.nodes[n].atomicNumber) == 99) {
            res.error = "Heteroatoms in polycyclic systems are not supported.";
            return res;
        }
        int ringDeg = 0;
        for (int nei : g.nodes[n].neighbors) {
            if (ringUnionNodes.count(nei)) ringDeg++;
        }
        if (ringDeg < 2) {
            res.error = "Every ring atom must have ring-degree >= 2.";
            return res;
        }
    }

    int ringBondCount = 0;
    for (const auto &gb : g.bonds) {
        if (ringUnionNodes.count(gb.u) && ringUnionNodes.count(gb.v)) {
            if (gb.order == 4) {
                res.error = "Aromatic bonds are not supported in von Baeyer systems.";
                return res;
            }
            ringBondCount++;
        }
    }

    int R = ringBondCount - V_ring + 1;
    if (R < 3) {
        res.error = "Cyclomatic number R < 3.";
        return res;
    }
    if (R > 9) {
        res.error = "Polycyclic von Baeyer systems above nonacyclic (R > 9) are not supported.";
        return res;
    }
    res.ringCount = R;
    res.totalCarbons = V_ring;

    std::vector<int> nodeList(ringUnionNodes.begin(), ringUnionNodes.end());
    std::map<int, int> nodeToIdx;
    for (int i = 0; i < V_ring; ++i) nodeToIdx[nodeList[i]] = i;

    std::vector<std::vector<int>> adj(V_ring);
    std::set<std::pair<int, int>> edgeSet;
    for (const auto &gb : g.bonds) {
        if (ringUnionNodes.count(gb.u) && ringUnionNodes.count(gb.v)) {
            int u = nodeToIdx[gb.u];
            int v = nodeToIdx[gb.v];
            adj[u].push_back(v);
            adj[v].push_back(u);
            edgeSet.insert({std::min(u, v), std::max(u, v)});
        }
    }

    const uint64_t allNodesMask = (V_ring >= 64) ? ~0ULL : ((1ULL << V_ring) - 1ULL);
    std::vector<uint64_t> adjMask(V_ring, 0);
    for (int u = 0; u < V_ring; ++u) {
        for (int v : adj[u]) adjMask[u] |= (1ULL << v);
    }

    // Enumerate simple cycles with lossless bitmask reachability + length pruning
    std::vector<std::vector<int>> allCycles;
    std::vector<int> path;
    uint64_t visitedMask = 0;
    int bestCycleLenFound = 3;
    std::function<void(int, int)> dfsCycle = [&](int start, int curr) {
        if (allCycles.size() >= 5000) return;
        for (int nxt : adj[curr]) {
            if (nxt == start && path.size() >= 3) {
                if (path[1] < path.back()) {
                    const int curLen = static_cast<int>(path.size());
                    if (curLen > bestCycleLenFound) {
                        bestCycleLenFound = curLen;
                        allCycles.clear();
                        allCycles.push_back(path);
                    } else if (curLen == bestCycleLenFound) {
                        allCycles.push_back(path);
                    }
                }
            } else if (nxt > start && !(visitedMask & (1ULL << nxt))) {
                uint64_t allowed = (~visitedMask) & (~((1ULL << (start + 1)) - 1ULL)) & allNodesMask;
                if (static_cast<int>(path.size()) + std::popcount(allowed) < bestCycleLenFound) continue;
                if (adj[curr].size() >= 3) {
                    uint64_t reach = (1ULL << nxt);
                    uint64_t frontier = reach;
                    while (frontier) {
                        int b = std::countr_zero(frontier);
                        frontier &= frontier - 1ULL;
                        uint64_t nb = adjMask[b] & allowed & ~reach;
                        reach |= nb;
                        frontier |= nb;
                    }
                    if ((reach & adjMask[start]) == 0) continue;
                    if (static_cast<int>(path.size()) + std::popcount(reach) < bestCycleLenFound) continue;
                }

                visitedMask |= (1ULL << nxt);
                path.push_back(nxt);
                dfsCycle(start, nxt);
                path.pop_back();
                visitedMask &= ~(1ULL << nxt);
            }
        }
    };
    for (int s = 0; s < V_ring; ++s) {
        if (V_ring - s < bestCycleLenFound) break;
        visitedMask |= (1ULL << s);
        path.push_back(s);
        dfsCycle(s, s);
        path.pop_back();
        visitedMask &= ~(1ULL << s);
    }
    if (allCycles.empty()) {
        res.error = "No simple cycles found.";
        return res;
    }
    int maxCycleLen = 0;
    for (const auto &c : allCycles) {
        if ((int)c.size() > maxCycleLen) maxCycleLen = (int)c.size();
    }

    struct DecompCand {
        int cycleLen;
        int cLen;
        int bLen;
        int indepCount = 0;
        std::vector<int> indepLengthsDesc;
        std::vector<int> depLengthsDesc;
        std::vector<int> sortedSecondaryLengths;
        std::vector<int> cycleNodes;
        int b1, b2;
        std::vector<int> arm1;
        std::vector<int> arm2;
        std::vector<int> mainBridgeInternal;
        std::vector<SecBridgeExtracted> secondaryBridges;
    };
    std::vector<DecompCand> decompositions;

    for (const auto &c : allCycles) {
        if ((int)c.size() != maxCycleLen) continue;
        std::set<int> cSet(c.begin(), c.end());
        uint64_t cMask = 0;
        for (int u : c) cMask |= (1ULL << u);
        uint64_t mustCoverOutsideC = 0;
        if (R == 3) {
            for (int v = 0; v < V_ring; ++v) {
                if (!(cMask & (1ULL << v)) && adj[v].size() != 2) {
                    mustCoverOutsideC |= (1ULL << v);
                }
            }
        }
        std::set<std::pair<int, int>> cEdges;
        for (size_t i = 0; i < c.size(); ++i) {
            int u = c[i], v = c[(i + 1) % c.size()];
            cEdges.insert({std::min(u, v), std::max(u, v)});
        }

        for (size_t i = 0; i < c.size(); ++i) {
            if (adj[c[i]].size() < 3) continue;
            for (size_t j = i + 1; j < c.size(); ++j) {
                if (adj[c[j]].size() < 3) continue;
                int b1 = c[i], b2 = c[j];
                std::vector<int> arm1;
                size_t k = (i + 1) % c.size();
                while (k != j) {
                    arm1.push_back(c[k]);
                    k = (k + 1) % c.size();
                }
                std::vector<int> arm2;
                k = (j + 1) % c.size();
                while (k != i) {
                    arm2.push_back(c[k]);
                    k = (k + 1) % c.size();
                }

                int armB_len = std::min(arm1.size(), arm2.size());

                std::vector<std::vector<int>> mainBridges;
                if (mustCoverOutsideC == 0 &&
                    edgeSet.count({std::min(b1, b2), std::max(b1, b2)}) &&
                    !cEdges.count({std::min(b1, b2), std::max(b1, b2)})) {
                    mainBridges.push_back({});
                }
                std::vector<int> bPath;
                uint64_t bVisitedMask = 0;
                std::function<void(int)> dfsBridge = [&](int curr) {
                    for (int nxt : adj[curr]) {
                        if (nxt == b2) {
                            if (!bPath.empty() && (bVisitedMask & mustCoverOutsideC) == mustCoverOutsideC) {
                                mainBridges.push_back(bPath);
                            }
                        } else if (!(cMask & (1ULL << nxt)) && !(bVisitedMask & (1ULL << nxt))) {
                            uint64_t allowedOut = (~cMask) & (~bVisitedMask) & allNodesMask;
                            uint64_t reachOut = (1ULL << nxt);
                            uint64_t frontier = reachOut;
                            while (frontier) {
                                int b = std::countr_zero(frontier);
                                frontier &= frontier - 1ULL;
                                uint64_t nb = adjMask[b] & allowedOut & ~reachOut;
                                reachOut |= nb;
                                frontier |= nb;
                            }
                            if ((reachOut & adjMask[b2]) == 0) continue;
                            if (((bVisitedMask | reachOut) & mustCoverOutsideC) != mustCoverOutsideC) continue;

                            bVisitedMask |= (1ULL << nxt);
                            bPath.push_back(nxt);
                            dfsBridge(nxt);
                            bPath.pop_back();
                            bVisitedMask &= ~(1ULL << nxt);
                        }
                    }
                };
                dfsBridge(b1);

                for (const auto &mbr : mainBridges) {
                    int cLen = static_cast<int>(mbr.size());
                    std::set<std::pair<int, int>> coreEdges = cEdges;
                    int prev = b1;
                    for (int node : mbr) {
                        coreEdges.insert({std::min(prev, node), std::max(prev, node)});
                        prev = node;
                    }
                    coreEdges.insert({std::min(prev, b2), std::max(prev, b2)});

                    std::set<int> coreNodes = cSet;
                    for (int node : mbr) coreNodes.insert(node);

                    std::set<std::pair<int, int>> remEdges;
                    for (const auto &e : edgeSet) {
                        if (!coreEdges.count(e)) remEdges.insert(e);
                    }
                    std::set<int> remNodes;
                    for (int idx = 0; idx < V_ring; ++idx) {
                        if (!coreNodes.count(idx)) remNodes.insert(idx);
                    }

                    std::vector<std::vector<SecBridgeExtracted>> allSecDecomps;
                    if (!extractAllSecondaryBridgeDecompositions(remEdges, coreNodes, remNodes, R - 2, allSecDecomps)) {
                        continue;
                    }

                    for (const auto &secBridges : allSecDecomps) {
                        std::vector<int> secLengths;
                        std::vector<int> indepLengths;
                        std::vector<int> depLengths;
                        for (const auto &sb : secBridges) {
                            secLengths.push_back(sb.length);
                            if (sb.dependencyTier == 0) indepLengths.push_back(sb.length);
                            else depLengths.push_back(sb.length);
                        }
                        std::sort(secLengths.rbegin(), secLengths.rend());
                        std::sort(indepLengths.rbegin(), indepLengths.rend());
                        std::sort(depLengths.rbegin(), depLengths.rend());

                        DecompCand dc;
                        dc.cycleLen = maxCycleLen;
                        dc.cLen = cLen;
                        dc.bLen = armB_len;
                        dc.indepCount = static_cast<int>(indepLengths.size());
                        dc.indepLengthsDesc = std::move(indepLengths);
                        dc.depLengthsDesc = std::move(depLengths);
                        dc.sortedSecondaryLengths = std::move(secLengths);
                        dc.cycleNodes = c;
                        dc.b1 = b1;
                        dc.b2 = b2;
                        dc.arm1 = arm1;
                        dc.arm2 = arm2;
                        dc.mainBridgeInternal = mbr;
                        dc.secondaryBridges = secBridges;
                        decompositions.push_back(std::move(dc));
                    }
                }
            }
        }
    }

    if (decompositions.empty()) {
        res.error = "No valid polycyclic decomposition found.";
        return res;
    }

    auto decompRankLess = [](const DecompCand &a, const DecompCand &b) {
        if (a.cLen != b.cLen) return a.cLen < b.cLen;
        if (a.bLen != b.bLen) return a.bLen < b.bLen;
        if (a.indepCount != b.indepCount) return a.indepCount < b.indepCount;
        if (a.indepLengthsDesc != b.indepLengthsDesc) return a.indepLengthsDesc < b.indepLengthsDesc;
        if (a.depLengthsDesc != b.depLengthsDesc) return a.depLengthsDesc < b.depLengthsDesc;
        return a.sortedSecondaryLengths < b.sortedSecondaryLengths;
    };
    auto bestDecompIt = std::max_element(decompositions.begin(), decompositions.end(), decompRankLess);

    std::vector<DecompCand> winningDecomps;
    for (const auto &dc : decompositions) {
        if (!decompRankLess(*bestDecompIt, dc) && !decompRankLess(dc, *bestDecompIt)) {
            winningDecomps.push_back(dc);
        }
    }

    auto orientPath = [](const std::vector<int> &p, int startNode, int origU, int origV) -> std::vector<int> {
        if (startNode == origU) return p;
        std::vector<int> r = p;
        std::reverse(r.begin(), r.end());
        return r;
    };

    std::vector<NumberingCand> cands;

    for (const auto &dc : winningDecomps) {
        int b1 = dc.b1, b2 = dc.b2;
        int aLen = dc.cycleLen - 2 - dc.bLen;
        int bLen = dc.bLen;
        int cLen = dc.cLen;

        for (int S : {b1, b2}) {
            int Other = (S == b1) ? b2 : b1;

            std::vector<std::pair<int, int>> armOrderings;
            if (dc.arm1.size() == dc.arm2.size()) {
                armOrderings.push_back({0, 1});
                armOrderings.push_back({1, 0});
            } else if (dc.arm1.size() > dc.arm2.size()) {
                armOrderings.push_back({0, 1});
            } else {
                armOrderings.push_back({1, 0});
            }

            for (const auto &ao : armOrderings) {
                std::vector<int> pathA = (ao.first == 0) ?
                    orientPath(dc.arm1, S, b1, b2) :
                    orientPath(dc.arm2, S, b2, b1);

                std::vector<int> pathB = (ao.second == 1) ?
                    orientPath(dc.arm2, Other, b2, b1) :
                    orientPath(dc.arm1, Other, b1, b2);

                std::vector<int> pathC = orientPath(dc.mainBridgeInternal, S, b1, b2);

                std::map<int, int> baseLocantOf;
                int loc = 1;
                baseLocantOf[nodeList[S]] = loc;
                for (int n : pathA) { loc++; baseLocantOf[nodeList[n]] = loc; }
                loc++; baseLocantOf[nodeList[Other]] = loc;
                for (int n : pathB) { loc++; baseLocantOf[nodeList[n]] = loc; }
                for (int n : pathC) { loc++; baseLocantOf[nodeList[n]] = loc; }

                std::vector<int> nonZeroIdx, zeroIdx;
                for (int si = 0; si < static_cast<int>(dc.secondaryBridges.size()); ++si) {
                    if (dc.secondaryBridges[si].length > 0) nonZeroIdx.push_back(si);
                    else zeroIdx.push_back(si);
                }

                // IUPAC P-23.2.4 / P-23.2.3: secondary bridges are numbered sequentially
                // choosing next the bridge whose attachments have the highest locant pairs
                // (decreasing higher locant, then decreasing lower locant), and cited in the
                // descriptor in decreasing bridge length then increasing (loc1, loc2).
                bool budgetExceeded = false;
                auto assignSecondaryBridges = [&](auto &self,
                                                  const std::map<int, int> &currentLocantOf,
                                                  int maxLoc,
                                                  const std::vector<int> &remaining,
                                                  const std::vector<SecondaryBridgeDesc> &assignedDescs) -> void {
                    if (budgetExceeded) return;
                    if (cands.size() >= 50000) {
                        res.error = "Polycyclic von Baeyer candidate budget exceeded.";
                        budgetExceeded = true;
                        return;
                    }
                    if (remaining.empty()) {
                        std::vector<SecondaryBridgeDesc> allDescs = assignedDescs;
                        for (int idx : zeroIdx) {
                            const auto &sb = dc.secondaryBridges[idx];
                            auto itU = currentLocantOf.find(nodeList[sb.u]);
                            auto itV = currentLocantOf.find(nodeList[sb.v]);
                            if (itU == currentLocantOf.end() || itV == currentLocantOf.end() || itU->second == itV->second) {
                                return;
                            }
                            SecondaryBridgeDesc desc;
                            desc.length = 0;
                            desc.locant1 = std::min(itU->second, itV->second);
                            desc.locant2 = std::max(itU->second, itV->second);
                            desc.dependencyTier = sb.dependencyTier;
                            allDescs.push_back(desc);
                        }
                        std::sort(allDescs.begin(), allDescs.end(), [](const SecondaryBridgeDesc &a, const SecondaryBridgeDesc &b) {
                            if (a.dependencyTier != b.dependencyTier) return a.dependencyTier < b.dependencyTier;
                            if (a.length != b.length) return a.length > b.length;
                            if (a.locant1 != b.locant1) return a.locant1 < b.locant1;
                            return a.locant2 < b.locant2;
                        });
                        std::vector<int> sortedSuperscriptLocs;
                        std::vector<std::pair<int, int>> citedSuperscriptLocs;
                        for (const auto &d : allDescs) {
                            sortedSuperscriptLocs.push_back(d.locant1);
                            sortedSuperscriptLocs.push_back(d.locant2);
                            citedSuperscriptLocs.push_back({d.locant1, d.locant2});
                        }
                        std::sort(sortedSuperscriptLocs.begin(), sortedSuperscriptLocs.end());

                        NumberingCand cand;
                        cand.locantOf = currentLocantOf;
                        cand.secondaryBridgeLocantsSorted = sortedSuperscriptLocs;
                        cand.secondaryBridgeLocantsCited = citedSuperscriptLocs;
                        cand.secondaryBridges = allDescs;

                        std::map<int, std::vector<int>> hetLocsByRank;
                        for (int n : ringUnionNodes) {
                            if (g.nodes[n].atomicNumber != 6) {
                                auto it = cand.locantOf.find(n);
                                if (it != cand.locantOf.end()) {
                                    cand.heteroatomLocants.push_back(it->second);
                                    hetLocsByRank[hwSeniorityRank(g.nodes[n].atomicNumber)].push_back(it->second);
                                }
                            }
                        }
                        std::sort(cand.heteroatomLocants.begin(), cand.heteroatomLocants.end());
                        for (auto &kv : hetLocsByRank) {
                            std::sort(kv.second.begin(), kv.second.end());
                            for (int l : kv.second) cand.heteroatomSeniorityLocants.push_back(l);
                        }

                        for (const auto &rs : ringSubstituents) {
                            auto it = cand.locantOf.find(rs.first);
                            if (it == cand.locantOf.end()) { cand.subLocants.clear(); break; }
                            cand.subLocants.push_back(it->second);
                            cand.namedSubs.push_back({rs.second, it->second});
                        }
                        std::sort(cand.subLocants.begin(), cand.subLocants.end());

                        for (int pNode : principalRingAtoms) {
                            auto it = cand.locantOf.find(pNode);
                            if (it != cand.locantOf.end()) {
                                cand.principalLocants.push_back(it->second);
                            }
                        }
                        std::sort(cand.principalLocants.begin(), cand.principalLocants.end());

                        for (const auto &gb : g.bonds) {
                            if (ringUnionNodes.count(gb.u) && ringUnionNodes.count(gb.v)) {
                                if (gb.order == 2 || gb.order == 3) {
                                    auto itU = cand.locantOf.find(gb.u);
                                    auto itV = cand.locantOf.find(gb.v);
                                    if (itU != cand.locantOf.end() && itV != cand.locantOf.end()) {
                                        int loc1 = std::min(itU->second, itV->second);
                                        int loc2 = std::max(itU->second, itV->second);
                                        if (gb.order == 2) cand.doubleBondLocants.push_back({loc1, loc2});
                                        if (gb.order == 3) cand.tripleBondLocants.push_back({loc1, loc2});
                                    }
                                }
                            }
                        }
                        std::sort(cand.doubleBondLocants.begin(), cand.doubleBondLocants.end());
                        std::sort(cand.tripleBondLocants.begin(), cand.tripleBondLocants.end());

                        cands.push_back(cand);
                        return;
                    }

                    struct ReadyBridge {
                        int idx;
                        int locU;
                        int locV;
                        std::tuple<int, int, int> key;
                    };
                    int minReadyTier = INT_MAX;
                    for (int idx : remaining) {
                        const auto &sb = dc.secondaryBridges[idx];
                        auto itU = currentLocantOf.find(nodeList[sb.u]);
                        auto itV = currentLocantOf.find(nodeList[sb.v]);
                        if (itU == currentLocantOf.end() || itV == currentLocantOf.end() || itU->second == itV->second) {
                            continue;
                        }
                        minReadyTier = std::min(minReadyTier, sb.dependencyTier);
                    }
                    std::vector<ReadyBridge> ready;
                    for (int idx : remaining) {
                        const auto &sb = dc.secondaryBridges[idx];
                        if (sb.dependencyTier != minReadyTier) continue;
                        auto itU = currentLocantOf.find(nodeList[sb.u]);
                        auto itV = currentLocantOf.find(nodeList[sb.v]);
                        if (itU == currentLocantOf.end() || itV == currentLocantOf.end() || itU->second == itV->second) {
                            continue;
                        }
                        int lu = itU->second;
                        int lv = itV->second;
                        ready.push_back({idx, lu, lv, std::make_tuple(std::max(lu, lv), std::min(lu, lv), sb.length)});
                    }
                    if (ready.empty()) return;

                    std::tuple<int, int, int> maxKey = ready[0].key;
                    for (const auto &rb : ready) {
                        if (rb.key > maxKey) maxKey = rb.key;
                    }
                    for (const auto &rb : ready) {
                        if (rb.key != maxKey) continue;
                        const auto &sb = dc.secondaryBridges[rb.idx];
                        std::map<int, int> nextLocantOf = currentLocantOf;
                        int nextMaxLoc = maxLoc;
                        int startAttach = (rb.locU > rb.locV) ? sb.u : sb.v;
                        std::vector<int> internalOriented = orientPath(sb.internalNodes, startAttach, sb.u, sb.v);
                        for (int atom : internalOriented) {
                            nextMaxLoc++;
                            nextLocantOf[nodeList[atom]] = nextMaxLoc;
                        }
                        std::vector<SecondaryBridgeDesc> nextDescs = assignedDescs;
                        SecondaryBridgeDesc desc;
                        desc.length = sb.length;
                        desc.locant1 = std::min(rb.locU, rb.locV);
                        desc.locant2 = std::max(rb.locU, rb.locV);
                        desc.dependencyTier = sb.dependencyTier;
                        nextDescs.push_back(desc);

                        std::vector<int> nextRemaining;
                        nextRemaining.reserve(remaining.size() - 1);
                        for (int rIdx : remaining) {
                            if (rIdx != rb.idx) nextRemaining.push_back(rIdx);
                        }
                        self(self, nextLocantOf, nextMaxLoc, nextRemaining, nextDescs);
                        if (budgetExceeded) return;
                    }
                };

                assignSecondaryBridges(assignSecondaryBridges, baseLocantOf, aLen + bLen + cLen + 2, nonZeroIdx, {});
                if (budgetExceeded) return res;
            }
        }
    }

    if (cands.empty()) {
        res.error = "No valid candidate numbering generated.";
        return res;
    }

    auto isLess = [](const NumberingCand &a, const NumberingCand &b) {
        if (a.secondaryBridgeLocantsSorted != b.secondaryBridgeLocantsSorted)
            return a.secondaryBridgeLocantsSorted < b.secondaryBridgeLocantsSorted;
        if (a.secondaryBridgeLocantsCited != b.secondaryBridgeLocantsCited)
            return a.secondaryBridgeLocantsCited < b.secondaryBridgeLocantsCited;
        if (a.heteroatomLocants != b.heteroatomLocants) return a.heteroatomLocants < b.heteroatomLocants;
        if (a.heteroatomSeniorityLocants != b.heteroatomSeniorityLocants) return a.heteroatomSeniorityLocants < b.heteroatomSeniorityLocants;
        if (a.principalLocants != b.principalLocants) return a.principalLocants < b.principalLocants;
        bool unsatDecided = false;
        bool unsatLess = compareVonBaeyerUnsaturation(a, b, unsatDecided);
        if (unsatDecided) return unsatLess;
        if (a.subLocants != b.subLocants) return a.subLocants < b.subLocants;

        auto firstAlpha = [](const std::vector<std::pair<QString,int>> &nm) {
            return std::min_element(nm.begin(), nm.end(),
                [](const auto &x, const auto &y){ return alphabetizationKey(x.first).toLower() < alphabetizationKey(y.first).toLower(); });
        };
        if (!a.namedSubs.empty()) {
            QString alphaName = firstAlpha(a.namedSubs)->first;
            auto findLoc = [&](const std::vector<std::pair<QString,int>> &nm) {
                int best = INT_MAX;
                for (const auto &ns : nm) if (ns.first == alphaName) best = std::min(best, ns.second);
                return best;
            };
            int aLoc = findLoc(a.namedSubs), bLoc = findLoc(b.namedSubs);
            if (aLoc != bLoc) return aLoc < bLoc;
        }
        return false;
    };

    auto bestIt = std::min_element(cands.begin(), cands.end(), isLess);
    for (const auto &c : cands) {
        if (!isLess(*bestIt, c) && !isLess(c, *bestIt)) {
            res.bestCands.push_back(c);
        }
    }
    res.allCands = cands;
    res.valid = true;
    res.mainRingAndBridgeLengths = {
        bestDecompIt->cycleLen - 2 - bestDecompIt->bLen,
        bestDecompIt->bLen,
        bestDecompIt->cLen
    };
    res.secondaryBridges = bestIt->secondaryBridges;

    return res;
}




