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

namespace von_baeyer_internal {
bool extractAllSecondaryBridgeDecompositions(
    const std::set<std::pair<int, int>> &remEdges,
    const std::set<int> &coreNodes,
    const std::set<int> &remNodes,
    int expectedCount,
    std::vector<std::vector<SecBridgeExtracted>> &outDecomps)
{
    outDecomps.clear();
    if (remEdges.empty()) {
        if (expectedCount == 0 && remNodes.empty()) {
            outDecomps.push_back({});
            return true;
        }
        return false;
    }

    std::map<int, std::vector<int>> remAdj;
    for (const auto &e : remEdges) {
        remAdj[e.first].push_back(e.second);
        remAdj[e.second].push_back(e.first);
    }

    bool allDeg2 = true;
    for (int rn : remNodes) {
        auto it = remAdj.find(rn);
        if (it == remAdj.end() || it->second.size() < 2) return false;
        if (it->second.size() != 2) allDeg2 = false;
    }

    if (allDeg2) {
        std::vector<SecBridgeExtracted> bridges;
        std::set<std::pair<int, int>> visitedEdges;
        int internalNodesAccountedFor = 0;

        for (const auto &e : remEdges) {
            if (visitedEdges.count(e)) continue;

            if (coreNodes.count(e.first) && coreNodes.count(e.second)) {
                visitedEdges.insert(e);
                SecBridgeExtracted sb;
                sb.u = e.first;
                sb.v = e.second;
                sb.length = 0;
                sb.dependencyTier = 0;
                bridges.push_back(sb);
                continue;
            }

            int startCore = -1;
            int curr = -1;
            int prev = -1;

            if (coreNodes.count(e.first)) {
                startCore = e.first;
                curr = e.second;
                prev = e.first;
            } else if (coreNodes.count(e.second)) {
                startCore = e.second;
                curr = e.first;
                prev = e.second;
            } else {
                int walker = e.first;
                int walkerPrev = e.second;
                bool foundCore = false;
                std::set<int> seen;
                while (!foundCore) {
                    seen.insert(walker);
                    int nextWalker = -1;
                    auto itW = remAdj.find(walker);
                    if (itW != remAdj.end()) {
                        for (int nei : itW->second) {
                            if (nei != walkerPrev) { nextWalker = nei; break; }
                        }
                    }
                    if (nextWalker == -1) break;
                    if (coreNodes.count(nextWalker)) {
                        startCore = nextWalker;
                        curr = walker;
                        prev = nextWalker;
                        foundCore = true;
                        break;
                    }
                    if (seen.count(nextWalker)) return false;
                    walkerPrev = walker;
                    walker = nextWalker;
                }
                if (!foundCore) return false;
            }

            SecBridgeExtracted sb;
            sb.u = startCore;
            visitedEdges.insert({std::min(prev, curr), std::max(prev, curr)});
            sb.internalNodes.push_back(curr);

            std::set<int> visitedInternal;
            visitedInternal.insert(curr);

            while (true) {
                int nextNode = -1;
                auto itC = remAdj.find(curr);
                if (itC != remAdj.end()) {
                    for (int nei : itC->second) {
                        if (nei != prev) {
                            nextNode = nei;
                            break;
                        }
                    }
                }
                if (nextNode == -1) return false;
                visitedEdges.insert({std::min(curr, nextNode), std::max(curr, nextNode)});
                if (coreNodes.count(nextNode)) {
                    sb.v = nextNode;
                    break;
                }
                if (visitedInternal.count(nextNode)) return false;
                visitedInternal.insert(nextNode);
                sb.internalNodes.push_back(nextNode);
                prev = curr;
                curr = nextNode;
            }

            if (sb.u == sb.v) return false;
            sb.length = static_cast<int>(sb.internalNodes.size());
            sb.dependencyTier = 0;
            internalNodesAccountedFor += sb.length;
            bridges.push_back(sb);
        }

        if (visitedEdges.size() != remEdges.size()) return false;
        if (internalNodesAccountedFor != static_cast<int>(remNodes.size())) return false;
        if (static_cast<int>(bridges.size()) != expectedCount) return false;

        outDecomps.push_back(std::move(bridges));
        return true;
    }

    // General case: allow secondary bridges whose internal atoms (deg >= 3 in remAdj)
    // serve as attachment endpoints for dependent secondary bridges (P-23.2.6.1.3).
    std::set<int> junctions;
    for (int cn : coreNodes) {
        if (remAdj.count(cn) && !remAdj.at(cn).empty()) junctions.insert(cn);
    }
    for (int rn : remNodes) {
        if (remAdj.at(rn).size() >= 3) junctions.insert(rn);
    }

    struct Seg {
        int u = -1;
        int v = -1;
        std::vector<int> internalNodes; // from u to v
    };
    std::vector<Seg> segs;
    std::set<std::pair<int, int>> visitedEdges;
    for (int j : junctions) {
        for (int nei : remAdj[j]) {
            const auto eKey = std::make_pair(std::min(j, nei), std::max(j, nei));
            if (visitedEdges.count(eKey)) continue;
            visitedEdges.insert(eKey);
            Seg seg;
            seg.u = j;
            int prev = j;
            int curr = nei;
            while (!junctions.count(curr)) {
                seg.internalNodes.push_back(curr);
                int nxt = -1;
                for (int cNei : remAdj[curr]) {
                    if (cNei != prev) { nxt = cNei; break; }
                }
                if (nxt == -1) return false;
                const auto nxtKey = std::make_pair(std::min(curr, nxt), std::max(curr, nxt));
                if (!visitedEdges.insert(nxtKey).second) return false;
                prev = curr;
                curr = nxt;
            }
            if (seg.u == curr) return false;
            seg.v = curr;
            segs.push_back(std::move(seg));
        }
    }
    if (visitedEdges.size() != remEdges.size()) return false;
    if (static_cast<int>(segs.size()) < expectedCount) return false;

    std::map<int, std::vector<int>> segAdj;
    for (int si = 0; si < static_cast<int>(segs.size()); ++si) {
        segAdj[segs[si].u].push_back(si);
        segAdj[segs[si].v].push_back(si);
    }

    std::map<int, int> initNodeTier;
    for (int cn : coreNodes) initNodeTier[cn] = 0;

    static constexpr size_t kMaxDecomps = 64;
    static constexpr size_t kMaxPaths = 64;
    using BridgeSig = std::tuple<int, int, int, std::vector<int>>;
    std::set<std::vector<BridgeSig>> seenSigs;

    auto makeBridgeSig = [](const SecBridgeExtracted &sb) -> BridgeSig {
        std::vector<int> nodes = sb.internalNodes;
        if (sb.u > sb.v) {
            std::reverse(nodes.begin(), nodes.end());
        }
        return {std::min(sb.u, sb.v), std::max(sb.u, sb.v), sb.dependencyTier, std::move(nodes)};
    };

    auto solve = [&](auto &self,
                     std::vector<bool> usedSeg,
                     std::map<int, int> nodeTier,
                     std::vector<SecBridgeExtracted> curBridges) -> void {
        if (outDecomps.size() >= kMaxDecomps) return;

        bool progress = true;
        while (progress) {
            progress = false;
            for (int si = 0; si < static_cast<int>(segs.size()); ++si) {
                if (usedSeg[si]) continue;
                auto itU = nodeTier.find(segs[si].u);
                auto itV = nodeTier.find(segs[si].v);
                if (itU == nodeTier.end() || itV == nodeTier.end()) continue;
                if (segs[si].u == segs[si].v) return;
                usedSeg[si] = true;
                const int bTier = std::max(itU->second, itV->second);
                SecBridgeExtracted sb;
                sb.u = segs[si].u;
                sb.v = segs[si].v;
                sb.internalNodes = segs[si].internalNodes;
                sb.length = static_cast<int>(sb.internalNodes.size());
                sb.dependencyTier = bTier;
                for (int atom : sb.internalNodes) {
                    if (nodeTier.count(atom)) return;
                    nodeTier[atom] = bTier + 1;
                }
                curBridges.push_back(std::move(sb));
                if (static_cast<int>(curBridges.size()) > expectedCount) return;
                progress = true;
            }
        }

        int unusedCount = 0;
        for (bool u : usedSeg) {
            if (!u) ++unusedCount;
        }
        if (unusedCount == 0) {
            if (static_cast<int>(curBridges.size()) != expectedCount) return;
            for (int rn : remNodes) {
                if (!nodeTier.count(rn)) return;
            }
            std::vector<BridgeSig> sig;
            sig.reserve(curBridges.size());
            for (const auto &sb : curBridges) sig.push_back(makeBridgeSig(sb));
            std::sort(sig.begin(), sig.end());
            if (seenSigs.insert(sig).second) {
                outDecomps.push_back(curBridges);
            }
            return;
        }

        struct CandPath {
            int u = -1;
            int v = -1;
            int tier = 0;
            std::vector<int> segIds;
            std::vector<int> internalNodes;
            std::vector<int> internalJunctions;
        };
        std::vector<CandPath> candPaths;

        std::vector<int> curSegIds;
        std::vector<int> curIntNodes;
        std::vector<int> curIntJunctions;
        std::set<int> visJ;
        auto dfsPath = [&](auto &pSelf, int startJ, int currJ) -> void {
            if (candPaths.size() >= kMaxPaths) return;
            for (int si : segAdj[currJ]) {
                if (usedSeg[si]) continue;
                const Seg &seg = segs[si];
                const bool forward = (seg.u == currJ);
                const int nxtJ = forward ? seg.v : seg.u;
                if (visJ.count(nxtJ)) continue;
                const auto &sNodes = seg.internalNodes;

                curSegIds.push_back(si);
                const size_t prevNodeSz = curIntNodes.size();
                if (forward) {
                    curIntNodes.insert(curIntNodes.end(), sNodes.begin(), sNodes.end());
                } else {
                    curIntNodes.insert(curIntNodes.end(), sNodes.rbegin(), sNodes.rend());
                }

                if (nodeTier.count(nxtJ)) {
                    if (!curIntJunctions.empty() && startJ < nxtJ) {
                        CandPath cp;
                        cp.u = startJ;
                        cp.v = nxtJ;
                        cp.tier = std::max(nodeTier[startJ], nodeTier[nxtJ]);
                        cp.segIds = curSegIds;
                        cp.internalNodes = curIntNodes;
                        cp.internalJunctions = curIntJunctions;
                        candPaths.push_back(std::move(cp));
                    }
                } else {
                    visJ.insert(nxtJ);
                    curIntNodes.push_back(nxtJ);
                    curIntJunctions.push_back(nxtJ);
                    pSelf(pSelf, startJ, nxtJ);
                    curIntJunctions.pop_back();
                    curIntNodes.pop_back();
                    visJ.erase(nxtJ);
                }

                curIntNodes.resize(prevNodeSz);
                curSegIds.pop_back();
                if (candPaths.size() >= kMaxPaths) return;
            }
        };

        for (int sj : junctions) {
            if (!nodeTier.count(sj)) continue;
            visJ.clear();
            visJ.insert(sj);
            dfsPath(dfsPath, sj, sj);
            if (candPaths.size() >= kMaxPaths) break;
        }
        if (candPaths.empty()) return;

        int minPathTier = INT_MAX;
        for (const auto &cp : candPaths) {
            minPathTier = std::min(minPathTier, cp.tier);
        }
        for (const auto &cp : candPaths) {
            if (cp.tier != minPathTier) continue;
            std::vector<bool> nextUsed = usedSeg;
            for (int si : cp.segIds) nextUsed[si] = true;
            std::map<int, int> nextTier = nodeTier;
            for (int j : cp.internalJunctions) nextTier[j] = cp.tier + 1;
            for (int atom : cp.internalNodes) nextTier[atom] = cp.tier + 1;

            SecBridgeExtracted sb;
            sb.u = cp.u;
            sb.v = cp.v;
            sb.internalNodes = cp.internalNodes;
            sb.length = static_cast<int>(sb.internalNodes.size());
            sb.dependencyTier = cp.tier;

            std::vector<SecBridgeExtracted> nextBridges = curBridges;
            nextBridges.push_back(std::move(sb));
            if (static_cast<int>(nextBridges.size()) <= expectedCount) {
                self(self, std::move(nextUsed), std::move(nextTier), std::move(nextBridges));
            }
            if (outDecomps.size() >= kMaxDecomps) return;
        }
    };

    std::vector<bool> initUsed(segs.size(), false);
    solve(solve, std::move(initUsed), std::move(initNodeTier), {});
    return !outDecomps.empty();
}

} // namespace von_baeyer_internal

QString buildPolycyclicBaseName(
    const Graph &g,
    const std::set<int> &ringUnionNodes,
    const PolycyclicEvalResult &evalRes,
    const NumberingCand &cand,
    bool &outRejectedAsMancudeFusion) {
    outRejectedAsMancudeFusion = false;
    if (!evalRes.valid || evalRes.mainRingAndBridgeLengths.size() != 3) return "";

    std::vector<int> lengths = evalRes.mainRingAndBridgeLengths;
    std::vector<std::pair<int, int>> dbLocs = cand.doubleBondLocants;
    std::vector<std::pair<int, int>> tbLocs = cand.tripleBondLocants;

    for (const auto &gb : g.bonds) {
        if (ringUnionNodes.count(gb.u) && ringUnionNodes.count(gb.v)) {
            if (gb.order == 4) {
                outRejectedAsMancudeFusion = true;
                return "";
            }
        }
    }

    int totalCarbons = evalRes.totalCarbons;
    QString root = chainRoot(totalCarbons);
    if (root.isEmpty()) return "";

    auto formatBondLoc = [](const std::pair<int, int> &p) -> QString {
        if (p.second - p.first == 1) return QString::number(p.first);
        return QString("%1(%2)").arg(p.first).arg(p.second);
    };

    QString infix;
    if (dbLocs.empty() && tbLocs.empty()) {
        infix = "ane";
    } else if (!dbLocs.empty() && tbLocs.empty()) {
        if (dbLocs.size() == 1) {
            infix = QString("-%1-ene").arg(formatBondLoc(dbLocs[0]));
        } else {
            root += "a";
            QStringList lStrs;
            for (const auto &p : dbLocs) lStrs.append(formatBondLoc(p));
            infix = QString("-%1-%2ene").arg(lStrs.join(","), multiPrefix(static_cast<int>(dbLocs.size())));
        }
    } else if (dbLocs.empty() && !tbLocs.empty()) {
        if (tbLocs.size() == 1) {
            infix = QString("-%1-yne").arg(formatBondLoc(tbLocs[0]));
        } else {
            root += "a";
            QStringList lStrs;
            for (const auto &p : tbLocs) lStrs.append(formatBondLoc(p));
            infix = QString("-%1-%2yne").arg(lStrs.join(","), multiPrefix(static_cast<int>(tbLocs.size())));
        }
    } else {
        if (dbLocs.size() > 1) root += "a";
        QStringList dStrs, tStrs;
        for (const auto &p : dbLocs) dStrs.append(formatBondLoc(p));
        for (const auto &p : tbLocs) tStrs.append(formatBondLoc(p));
        QString dPart = (dbLocs.size() > 1) ? QString("%1-%2en").arg(dStrs.join(","), multiPrefix(static_cast<int>(dbLocs.size()))) : QString("%1-en").arg(dStrs[0]);
        QString tPart = (tbLocs.size() > 1) ? QString("%1-%2yne").arg(tStrs.join(","), multiPrefix(static_cast<int>(tbLocs.size()))) : QString("%1-yne").arg(tStrs[0]);
        infix = QString("-%1-%2").arg(dPart, tPart);
    }

    QString bracket = QString("[%1.%2.%3").arg(lengths[0]).arg(lengths[1]).arg(lengths[2]);
    for (const auto &sb : cand.secondaryBridges) {
        bracket += QString(".%1^{%2,%3}").arg(sb.length).arg(sb.locant1).arg(sb.locant2);
    }
    bracket += "]";

    QString ringPrefix = multiPrefix(evalRes.ringCount) + "cyclo";
    std::map<int, std::vector<int>> locantsByZ;
    for (int n : ringUnionNodes) {
        if (g.nodes[n].atomicNumber != 6) {
            auto it = cand.locantOf.find(n);
            if (it != cand.locantOf.end()) locantsByZ[g.nodes[n].atomicNumber].push_back(it->second);
        }
    }
    QString heteroPrefix = buildSkeletalReplacementPrefix(locantsByZ, false);
    return heteroPrefix + ringPrefix + bracket + root + infix;
}

bool lessDoubleBondLocants(
    const std::vector<std::pair<int, int>> &a,
    const std::vector<std::pair<int, int>> &b)
{
    auto countComp = [](const std::vector<std::pair<int, int>> &bs) {
        int c = 0;
        for (const auto &p : bs) {
            if (p.second - p.first != 1) c++;
        }
        return c;
    };
    int ac = countComp(a), bc = countComp(b);
    if (ac != bc) return ac < bc;
    std::vector<int> ap, bp;
    for (const auto &p : a) ap.push_back(p.first);
    for (const auto &p : b) bp.push_back(p.first);
    if (ap != bp) return ap < bp;
    return a < b;
}

