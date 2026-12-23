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

static std::vector<Graph> enumerateOneFactorGraphs(
    const Graph &g,
    const std::set<int> &ringUnionNodes,
    const std::vector<std::pair<int, int>> &aromEdges,
    const std::vector<int> &needDouble)
{
    std::vector<Graph> out;
    if (aromEdges.empty() || needDouble.empty() || (needDouble.size() % 2) != 0) return out;
    std::set<int> needSet(needDouble.begin(), needDouble.end());
    std::map<int, int> needIdx;
    for (size_t i = 0; i < needDouble.size(); ++i) needIdx[needDouble[i]] = static_cast<int>(i);
    int M = static_cast<int>(needDouble.size());
    std::vector<std::vector<int>> hAdj(M);
    for (const auto &ek : aromEdges) {
        if (needSet.count(ek.first) && needSet.count(ek.second)) {
            int iu = needIdx[ek.first], iv = needIdx[ek.second];
            hAdj[iu].push_back(iv);
            hAdj[iv].push_back(iu);
        }
    }
    std::vector<bool> compVis(M, false);
    std::vector<std::vector<std::vector<std::pair<int, int>>>> allCompMatchings;
    int totalCombos = 1;
    bool enumOk = true;
    for (int s = 0; s < M && enumOk; ++s) {
        if (compVis[s]) continue;
        std::vector<int> comp;
        compVis[s] = true;
        comp.push_back(s);
        for (size_t qi = 0; qi < comp.size(); ++qi) {
            for (int nxt : hAdj[comp[qi]]) {
                if (!compVis[nxt]) {
                    compVis[nxt] = true;
                    comp.push_back(nxt);
                }
            }
        }
        if (comp.size() % 2 != 0) { enumOk = false; break; }
        std::sort(comp.begin(), comp.end());
        int K = static_cast<int>(comp.size());
        std::map<int, int> localIdx;
        for (int ci = 0; ci < K; ++ci) localIdx[comp[ci]] = ci;
        std::vector<std::vector<int>> localAdj(K);
        for (int ci = 0; ci < K; ++ci) {
            for (int nxt : hAdj[comp[ci]]) {
                localAdj[ci].push_back(localIdx[nxt]);
            }
            std::sort(localAdj[ci].begin(), localAdj[ci].end());
        }
        std::vector<std::vector<std::pair<int, int>>> compMatchings;
        std::vector<bool> matched(K, false);
        std::vector<std::pair<int, int>> curMatch;
        std::function<void()> backtrackMatch = [&]() {
            if (compMatchings.size() > 16) return;
            int firstFree = -1;
            for (int ci = 0; ci < K; ++ci) {
                if (!matched[ci]) { firstFree = ci; break; }
            }
            if (firstFree == -1) {
                compMatchings.push_back(curMatch);
                return;
            }
            matched[firstFree] = true;
            int origU = needDouble[comp[firstFree]];
            for (int nb : localAdj[firstFree]) {
                if (matched[nb]) continue;
                matched[nb] = true;
                int origV = needDouble[comp[nb]];
                curMatch.push_back({std::min(origU, origV), std::max(origU, origV)});
                backtrackMatch();
                curMatch.pop_back();
                matched[nb] = false;
                if (compMatchings.size() > 16) break;
            }
            matched[firstFree] = false;
        };
        backtrackMatch();
        if (compMatchings.empty() || compMatchings.size() > 16) { enumOk = false; break; }
        if (totalCombos > 32 / static_cast<int>(compMatchings.size())) { enumOk = false; break; }
        totalCombos *= static_cast<int>(compMatchings.size());
        allCompMatchings.push_back(std::move(compMatchings));
    }
    if (!enumOk || allCompMatchings.empty() || totalCombos > 32) return out;
    std::vector<std::set<std::pair<int, int>>> combinedSets(1);
    for (const auto &cmList : allCompMatchings) {
        std::vector<std::set<std::pair<int, int>>> nextSets;
        nextSets.reserve(combinedSets.size() * cmList.size());
        for (const auto &baseSet : combinedSets) {
            for (const auto &cm : cmList) {
                auto ns = baseSet;
                ns.insert(cm.begin(), cm.end());
                nextSets.push_back(std::move(ns));
            }
        }
        combinedSets = std::move(nextSets);
    }
    for (const auto &dblEdgeSet : combinedSets) {
        Graph gm = g;
        for (auto &gb : gm.bonds) {
            if (ringUnionNodes.count(gb.u) && ringUnionNodes.count(gb.v) && gb.order == 4) {
                auto ek = std::make_pair(std::min(gb.u, gb.v), std::max(gb.u, gb.v));
                gb.order = dblEdgeSet.count(ek) ? 2 : 1;
            }
        }
        for (int u : ringUnionNodes) {
            for (size_t k = 0; k < gm.nodes[u].neighbors.size(); ++k) {
                int v = gm.nodes[u].neighbors[k];
                if (!ringUnionNodes.count(v)) continue;
                if (gm.nodes[u].bondOrders[k] == 4) {
                    auto ek = std::make_pair(std::min(u, v), std::max(u, v));
                    gm.nodes[u].bondOrders[k] = dblEdgeSet.count(ek) ? 2 : 1;
                }
            }
        }
        out.push_back(std::move(gm));
    }
    return out;
}

namespace von_baeyer_internal {
std::vector<Graph> resolveLocalAromaticKekule(
    const Graph &g,
    const std::set<int> &ringUnionNodes)
{
    std::vector<std::pair<int, int>> aromEdges;
    std::set<int> aromNodes;
    for (const auto &gb : g.bonds) {
        if (ringUnionNodes.count(gb.u) && ringUnionNodes.count(gb.v) && gb.order == 4) {
            aromEdges.push_back({std::min(gb.u, gb.v), std::max(gb.u, gb.v)});
            aromNodes.insert(gb.u);
            aromNodes.insert(gb.v);
        }
    }
    if (aromEdges.empty()) return {};
    std::vector<int> needDouble;
    for (int rn : aromNodes) {
        bool hasExplicitMult = false;
        for (int bo : g.nodes[rn].bondOrders) {
            if (bo == 2 || bo == 3) { hasExplicitMult = true; break; }
        }
        if (hasExplicitMult) continue;
        int z = g.nodes[rn].atomicNumber;
        if (z == 6) {
            needDouble.push_back(rn);
        } else if ((z == 7 || z == 15 || z == 33) &&
                   g.nodes[rn].neighbors.size() == 2 && g.nodes[rn].totalH == 0) {
            needDouble.push_back(rn);
        }
    }
    return enumerateOneFactorGraphs(g, ringUnionNodes, aromEdges, needDouble);
}

} // namespace von_baeyer_internal

int countRingHeteroatoms(const Graph &g, const std::set<int> &nodeSet)
{
    int cnt = 0;
    for (int n : nodeSet) {
        if (n >= 0 && n < static_cast<int>(g.nodes.size()) && g.nodes[n].atomicNumber != 6) {
            ++cnt;
        }
    }
    return cnt;
}

namespace von_baeyer_internal {
std::vector<Graph> enumerateCanonicalKekuleCandidates(
    const Graph &g,
    const std::set<int> &ringUnionNodes,
    const std::map<std::pair<int, int>, int> &kekBondOrders,
    Graph &&fallbackGraph)
{
    std::vector<std::pair<int, int>> aromEdges;
    std::map<int, int> dblDeg;
    for (const auto &gb : g.bonds) {
        if (ringUnionNodes.count(gb.u) && ringUnionNodes.count(gb.v) && gb.order == 4) {
            auto ek = std::make_pair(std::min(gb.u, gb.v), std::max(gb.u, gb.v));
            aromEdges.push_back(ek);
            auto itK = kekBondOrders.find(ek);
            if (itK != kekBondOrders.end() && itK->second == 2) {
                dblDeg[ek.first]++;
                dblDeg[ek.second]++;
            }
        }
    }
    bool canEnum = !aromEdges.empty();
    std::vector<int> needDouble;
    for (int rn : ringUnionNodes) {
        int dd = dblDeg.count(rn) ? dblDeg[rn] : 0;
        if (dd > 1) { canEnum = false; break; }
        if (dd == 1) needDouble.push_back(rn);
    }
    if (canEnum) {
        std::vector<Graph> out = enumerateOneFactorGraphs(g, ringUnionNodes, aromEdges, needDouble);
        if (!out.empty()) return out;
    }
    std::vector<Graph> fallbackOut;
    fallbackOut.push_back(std::move(fallbackGraph));
    return fallbackOut;
}

} // namespace von_baeyer_internal

std::vector<Graph> buildVonBaeyerCandidateGraphs(
    const Graph &g,
    const std::set<int> &ringUnionNodes,
    bool allowHeteroatoms,
    bool allowSingle6Aromatic,
    int mol,
    const std::map<int, int> *indigoToGraphIdx,
    bool allowGeneralDearomatize)
{
    int V_ring = static_cast<int>(ringUnionNodes.size());
    if (V_ring < 3 || V_ring > 56) return {};
    for (int n : ringUnionNodes) {
        if (g.nodes[n].atomicNumber != 6 && (!allowHeteroatoms || hwSeniorityRank(g.nodes[n].atomicNumber) == 99)) {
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
    if (ringEdges - V_ring + 1 < 3) return {};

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
    int nonAromRingEdges = ringEdges - aromBondCount;
    if (allowSingle6Aromatic && nonAromRingEdges >= 4) {
        bool allAromCarbon = true;
        for (int a : aromAtoms) {
            if (g.nodes[a].atomicNumber != 6) { allAromCarbon = false; break; }
        }
        if (allAromCarbon) {
            std::set<int> seenArom;
            std::vector<std::vector<int>> cycles6;
            std::vector<std::vector<int>> troponeCycles7;
            bool cyclesOk = true;
            for (int seed : aromAtoms) {
                if (!seenArom.insert(seed).second) continue;
                std::vector<int> comp;
                std::vector<int> bfs{seed};
                for (size_t bi = 0; bi < bfs.size(); ++bi) {
                    int u = bfs[bi];
                    comp.push_back(u);
                    for (size_t k = 0; k < g.nodes[u].neighbors.size(); ++k) {
                        int v = g.nodes[u].neighbors[k];
                        if (g.nodes[u].bondOrders[k] == 4 && aromAtoms.count(v) && seenArom.insert(v).second) {
                            bfs.push_back(v);
                        }
                    }
                }
                    if (comp.size() == 6) {
                        std::set<int> compSet(comp.begin(), comp.end());
                        int compEdges = 0;
                        for (int u : comp) {
                            int deg = 0;
                            for (size_t k = 0; k < g.nodes[u].neighbors.size(); ++k) {
                                int v = g.nodes[u].neighbors[k];
                                if (g.nodes[u].bondOrders[k] == 4 && compSet.count(v)) deg++;
                            }
                            if (deg != 2) { cyclesOk = false; break; }
                            compEdges += deg;
                        }
                        if (!cyclesOk || compEdges != 12) { cyclesOk = false; break; }
                        std::vector<int> cyc;
                        int prevA = -1, curA = comp[0];
                        for (int step = 0; step < 6; ++step) {
                            cyc.push_back(curA);
                            int nxtA = -1;
                            for (size_t k = 0; k < g.nodes[curA].neighbors.size(); ++k) {
                                int nb = g.nodes[curA].neighbors[k];
                                if (compSet.count(nb) && nb != prevA && g.nodes[curA].bondOrders[k] == 4) {
                                    nxtA = nb;
                                    break;
                                }
                            }
                            if (nxtA == -1) break;
                            prevA = curA;
                            curA = nxtA;
                        }
                        if (cyc.size() != 6 || curA != comp[0]) { cyclesOk = false; break; }
                        cycles6.push_back(std::move(cyc));
                    } else if (comp.size() == 7) {
                        std::set<int> compSet(comp.begin(), comp.end());
                        int compEdges = 0;
                        int oxoSeed = -1;
                        int oxoCount = 0;
                        for (int u : comp) {
                            int deg = 0;
                            int exoDbl = 0;
                            for (size_t k = 0; k < g.nodes[u].neighbors.size(); ++k) {
                                int v = g.nodes[u].neighbors[k];
                                if (g.nodes[u].bondOrders[k] == 4 && compSet.count(v)) deg++;
                                else if (!ringUnionNodes.count(v) && g.nodes[u].bondOrders[k] == 2) exoDbl++;
                            }
                            if (deg != 2) { cyclesOk = false; break; }
                            if (exoDbl == 1) { oxoSeed = u; oxoCount++; }
                            else if (exoDbl > 1) { cyclesOk = false; break; }
                            compEdges += deg;
                        }
                        if (!cyclesOk || compEdges != 14 || oxoCount != 1 || oxoSeed == -1) { cyclesOk = false; break; }
                        std::vector<int> tCyc;
                        int prevA = -1, curA = oxoSeed;
                        for (int step = 0; step < 7; ++step) {
                            tCyc.push_back(curA);
                            int nxtA = -1;
                            for (size_t k = 0; k < g.nodes[curA].neighbors.size(); ++k) {
                                int nb = g.nodes[curA].neighbors[k];
                                if (compSet.count(nb) && nb != prevA && g.nodes[curA].bondOrders[k] == 4) {
                                    nxtA = nb;
                                    break;
                                }
                            }
                            if (nxtA == -1) break;
                            prevA = curA;
                            curA = nxtA;
                        }
                        if (tCyc.size() != 7 || curA != oxoSeed) { cyclesOk = false; break; }
                        troponeCycles7.push_back(std::move(tCyc));
                    } else {
                        cyclesOk = false;
                        break;
                    }
                    if (cycles6.size() + troponeCycles7.size() > 5) { cyclesOk = false; break; }
                }
                if (cyclesOk && (!cycles6.empty() || !troponeCycles7.empty())) {
                    int combos = 1 << static_cast<int>(cycles6.size());
                    for (int mask = 0; mask < combos; ++mask) {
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
                        for (size_t ci = 0; ci < cycles6.size(); ++ci) {
                            int phaseOffset = (mask >> ci) & 1;
                            for (int k = 0; k < 6; ++k) {
                                setEdge(cycles6[ci][k], cycles6[ci][(k + 1) % 6], ((k + phaseOffset) % 2 == 0) ? 1 : 2);
                            }
                        }
                        for (const auto &tCyc : troponeCycles7) {
                            for (int k = 0; k < 7; ++k) {
                                setEdge(tCyc[k], tCyc[(k + 1) % 7], (k % 2 == 0) ? 1 : 2);
                            }
                        }
                        out.push_back(std::move(gk));
                    }
                    return out;
                }
        }
    }

    bool hasExoCarbonylOnRing = false;
    for (int rn : ringUnionNodes) {
        for (size_t k = 0; k < g.nodes[rn].neighbors.size(); ++k) {
            int nei = g.nodes[rn].neighbors[k];
            if (!ringUnionNodes.count(nei) && g.nodes[rn].bondOrders[k] == 2 &&
                (g.nodes[nei].atomicNumber == 8 || g.nodes[nei].atomicNumber == 16)) {
                hasExoCarbonylOnRing = true;
                break;
            }
        }
        if (hasExoCarbonylOnRing) break;
    }

    int heteroInUnion = allowHeteroatoms ? countRingHeteroatoms(g, ringUnionNodes) : 0;
    if (allowGeneralDearomatize && mol >= 0 && indigoToGraphIdx != nullptr &&
        (nonAromRingEdges >= 2 || hasExoCarbonylOnRing || heteroInUnion >= 2)) {
        int kekMol = indigoClone(mol);
        if (kekMol >= 0) {
            indigoDearomatize(kekMol);
            std::map<std::pair<int, int>, int> kekBondOrders;
            int bIter = indigoIterateBonds(kekMol);
            bool scanOk = (bIter >= 0);
            if (bIter >= 0) {
                int bHandle = 0;
                while ((bHandle = indigoNext(bIter)) > 0) {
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
                if (bHandle < 0) { scanOk = false; kekBondOrders.clear(); }
                indigoFree(bIter);
            }
            indigoFree(kekMol);
            Graph gk = g;
            bool allResolved = scanOk && !kekBondOrders.empty();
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
        std::vector<Graph> localKek = resolveLocalAromaticKekule(g, ringUnionNodes);
        if (!localKek.empty()) return localKek;
    }
    return {};
}

