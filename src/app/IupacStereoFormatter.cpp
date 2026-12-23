#include "IupacCoreInternal.h"
#include "BondStereoPerception.h"
#include <algorithm>

namespace iupac_core {

StereoResult formatStereoPrefix(
    const std::map<int, QChar> &stereoByGraphId,
    const std::map<int, int> &graphIdToLocant,
    const std::set<int> &handledBranchStereoIds)
{
    if (stereoByGraphId.empty()) {
        return {true, "", ""};
    }

    std::vector<std::pair<int, QChar>> locantStereo;
    for (const auto &pair : stereoByGraphId) {
        int graphId = pair.first;
        QChar letter = pair.second;
        if (handledBranchStereoIds.count(graphId)) {
            continue;
        }
        auto it = graphIdToLocant.find(graphId);
        if (it == graphIdToLocant.end()) {
            return {false, "", "Stereocenters on substituent branches are not supported in this phase."};
        }
        locantStereo.push_back({it->second, letter});
    }

    if (locantStereo.empty()) {
        return {true, "", ""};
    }

    std::sort(locantStereo.begin(), locantStereo.end(),
              [](const std::pair<int, QChar> &a, const std::pair<int, QChar> &b) {
                  return a.first < b.first;
              });

    QStringList parts;
    for (const auto &p : locantStereo) {
        parts.append(QString("%1%2").arg(p.first).arg(p.second));
    }

    QString prefix = QString("(%1)-").arg(parts.join(","));
    return {true, prefix, ""};
}

QString iupacFormatBranchStereoPrefixImpl(const BranchStereoQuery &q)
{
    const auto &g = q.g;
    int rootIdx = q.rootIdx;
    int parentIdx = q.parentIdx;
    const auto &stereoByGraphId = q.stereoByGraphId;
    std::set<int> &handledBranchStereoIds = q.handledBranchStereoIds;
    const auto &allRings = q.allRings;
    const auto &branchBondStereo = q.branchBondStereo;
    std::set<std::pair<int, int>> *handledBranchBonds = q.handledBranchBonds;
    // Same ring-exclusion fix as nameBranchGraph's identical chain-walk (see the
    // comment there): a ring atom must never be treated as a continuing chain
    // carbon here, or this walk can wander into a ring and loop forever, since
    // only the single immediately-previous node is excluded from re-visiting.
    // Confirmed hang on a branched keto-coumarin chain reaching this exact path.
    std::set<int> allRingAtoms;
    for (const auto &rNodes : allRings) {
        allRingAtoms.insert(rNodes.begin(), rNodes.end());
    }

    std::vector<int> path = iupacLookupCachedBranchPath(&g, rootIdx, parentIdx);
    if (path.empty()) {
        int curr = rootIdx;
        int prev = parentIdx;
        path.push_back(curr);
        std::set<int> visitedPath = {curr};

        while (true) {
            int nextC = -1;
            int maxDist = -1;

            for (size_t i = 0; i < g.nodes[curr].neighbors.size(); ++i) {
                int nei = g.nodes[curr].neighbors[i];
                if (nei == prev) continue;
                if (visitedPath.count(nei)) continue;
                if (g.nodes[nei].atomicNumber == 6 && !allRingAtoms.count(nei)) {
                    std::vector<int> stack = {nei};
                    std::map<int, int> dist;
                    dist[nei] = 1;
                    dist[curr] = 0;
                    int localMax = 1;
                    while (!stack.empty()) {
                        int u = stack.back();
                        stack.pop_back();
                        int d = dist[u];
                        if (d > localMax) localMax = d;
                        for (int nxt : g.nodes[u].neighbors) {
                            if (g.nodes[nxt].atomicNumber == 6 && dist.find(nxt) == dist.end() && nxt != prev &&
                                !allRingAtoms.count(nxt)) {
                                dist[nxt] = d + 1;
                                stack.push_back(nxt);
                            }
                        }
                    }
                    if (localMax > maxDist) {
                        maxDist = localMax;
                        nextC = nei;
                    }
                }
            }
            if (nextC == -1) break;
            prev = curr;
            curr = nextC;
            path.push_back(curr);
            visitedPath.insert(curr);
        }
    }

    std::vector<std::pair<int, QChar>> locantStereo;
    for (size_t i = 0; i < path.size(); ++i) {
        int cNode = path[i];
        if (handledBranchStereoIds.count(cNode)) continue;
        int locant = static_cast<int>(i + 1);
        auto it = stereoByGraphId.find(cNode);
        if (it != stereoByGraphId.end()) {
            locantStereo.push_back({locant, it->second});
            handledBranchStereoIds.insert(cNode);
        }
    }

    for (size_t i = 0; i + 1 < path.size(); ++i) {
        int u = path[i];
        int v = path[i + 1];
        auto key = std::make_pair(std::min(u, v), std::max(u, v));
        if (handledBranchBonds && handledBranchBonds->count(key)) continue;
        auto it = branchBondStereo.find(key);
        if (it != branchBondStereo.end()) {
            int locant = static_cast<int>(i + 1);
            locantStereo.push_back({locant, it->second});
            if (handledBranchBonds) {
                handledBranchBonds->insert(key);
            }
        }
    }

    if (locantStereo.empty()) {
        return "";
    }

    std::sort(locantStereo.begin(), locantStereo.end(),
              [](const std::pair<int, QChar> &a, const std::pair<int, QChar> &b) {
                  return a.first < b.first;
              });

    QStringList parts;
    for (const auto &p : locantStereo) {
        parts.append(QString("%1%2").arg(p.first).arg(p.second));
    }

    return QString("(%1)-").arg(parts.join(","));
}

QString iupacSpliceAcyclicBranchStereoImpl(const SpliceBranchStereoQuery &q)
{
    QString subName = q.subName;
    const auto &g = q.g;
    int rootIdx = q.rootIdx;
    int parentIdx = q.parentIdx;
    const auto &allRings = q.allIndependentRings;
    const auto &stereoByGraphId = q.stereoByGraphId;
    std::set<int> *handledBranchStereoIds = q.handledBranchStereoIds;
    const auto &branchBondStereo = q.branchBondStereo;
    std::set<std::pair<int, int>> *handledBranchBonds = q.handledBranchBonds;
    if (subName.isEmpty() || (stereoByGraphId.empty() && branchBondStereo.empty())) return subName;
    if (rootIdx < 0 || rootIdx >= static_cast<int>(g.nodes.size()) || g.nodes[rootIdx].atomicNumber != 6) {
        return subName;
    }
    for (const auto &r : allRings) {
        if (r.count(rootIdx)) return subName;
    }
    std::set<int> dummyHandledStereo;
    std::set<int> &handledStereoRef = handledBranchStereoIds ? *handledBranchStereoIds : dummyHandledStereo;
    QString bStereo = iupacFormatBranchStereoPrefixImpl(BranchStereoQuery{g, rootIdx, parentIdx, stereoByGraphId, handledStereoRef, allRings, branchBondStereo, handledBranchBonds});
    if (bStereo.isEmpty()) return subName;
    bool hadParens = subName.startsWith("(") && subName.endsWith(")");
    bool hadBrackets = subName.startsWith("[") && subName.endsWith("]");
    QString inner = (hadParens || hadBrackets) ? subName.mid(1, subName.length() - 2) : subName;
    return QString("[%1%2]").arg(bStereo, inner);
}

StereoResult iupacProcessDoubleBondStereoImpl(const DoubleBondStereoQuery &q)
{
    int mol = q.mol;
    const auto &g = q.g;
    const auto &ringNodeSet = q.ringNodeSet;
    const auto &graphIdToLocant = q.graphIdToLocant;
    std::map<int, QChar> &stereoByGraphId = q.stereoByGraphId;
    std::map<std::pair<int, int>, QChar> &branchBondStereo = q.branchBondStereo;
    bool diagnosticOnly = q.diagnosticOnly;
    const auto &allSSSRNodes = q.allSSSRNodes;
    const std::map<std::pair<int,int>, QChar> bondCIP = computeIndigoBondCIP(mol);
    const std::set<int> &ringSet = allSSSRNodes.empty() ? ringNodeSet : allSSSRNodes;

    for (const auto &bond : g.bonds) {
        if (bond.order != 2) continue;

        int u = bond.u;
        int v = bond.v;

        if (g.nodes[u].atomicNumber != 6 || g.nodes[v].atomicNumber != 6) {
            continue;
        }

        // 1. Ring double bonds: skip small rings (<= 7 atoms), preserve E/Z on macrocycles (>= 8)
        bool uInRing = ringSet.count(u) > 0;
        bool vInRing = ringSet.count(v) > 0;
        if (uInRing && vInRing) {
            bool inSmallRing = false;
            std::vector<std::pair<int, int>> bfsQ{{u, 0}};
            std::set<int> bfsVis{u};
            for (size_t qi = 0; qi < bfsQ.size() && !inSmallRing; ++qi) {
                int cur = bfsQ[qi].first;
                int dist = bfsQ[qi].second;
                if (dist >= 6) continue;
                for (int nxt : g.nodes[cur].neighbors) {
                    if (cur == u && nxt == v) continue;
                    if (nxt == v) {
                        inSmallRing = true;
                        break;
                    }
                    if (g.nodes[nxt].atomicNumber > 1 && bfsVis.insert(nxt).second) {
                        bfsQ.push_back({nxt, dist + 1});
                    }
                }
            }
            if (inSmallRing) {
                continue;
            }
            auto key = std::make_pair(std::min(g.nodes[u].indigoIdx, g.nodes[v].indigoIdx),
                                       std::max(g.nodes[u].indigoIdx, g.nodes[v].indigoIdx));
            auto cipIt = bondCIP.find(key);
            if (cipIt != bondCIP.end()) {
                auto it_u = graphIdToLocant.find(u);
                auto it_v = graphIdToLocant.find(v);
                if (it_u != graphIdToLocant.end() && it_v != graphIdToLocant.end()) {
                    if (it_u->second != it_v->second) {
                        int targetGraphId = (it_u->second < it_v->second) ? u : v;
                        if (!stereoByGraphId.count(targetGraphId)) {
                            stereoByGraphId[targetGraphId] = cipIt->second;
                        }
                    }
                } else {
                    if (diagnosticOnly) {
                        return {false, "", "E/Z descriptors on substituent branches are not supported in this phase."};
                    }
                    branchBondStereo[std::make_pair(std::min(u, v), std::max(u, v))] = cipIt->second;
                }
            }
            continue;
        }

        // 2. Count non-H heavy atom neighbors excluding the double-bond partner
        int deg_u = 0;
        for (int nei : g.nodes[u].neighbors) {
            if (nei != v) deg_u++;
        }
        int deg_v = 0;
        for (int nei : g.nodes[v].neighbors) {
            if (nei != u) deg_v++;
        }

        // Terminal alkene (=CH2): skip silently (not stereogenic)
        if (deg_u == 0 || deg_v == 0) {
            continue;
        }

        // Exocyclic double bond on a ring (one carbon in ring, one outside):
        // Non-stereogenic exocyclic bonds (not present in bondCIP) need no E/Z descriptor;
        // diagnostic callers reject stereogenic exocyclic bonds, while full-path callers
        // record them in branchBondStereo so nameDoubleBondedCarbonYlidene / chain-parent
        // dispatchers consume and verify them via handledBranchBonds.
        if (uInRing != vInRing) {
            auto key = std::make_pair(std::min(g.nodes[u].indigoIdx, g.nodes[v].indigoIdx),
                                       std::max(g.nodes[u].indigoIdx, g.nodes[v].indigoIdx));
            auto cipIt = bondCIP.find(key);
            if (cipIt == bondCIP.end()) {
                continue;
            }
            if (diagnosticOnly) {
                return {false, "", "E/Z descriptors on substituent branches are not supported in this phase."};
            }
            branchBondStereo[std::make_pair(std::min(u, v), std::max(u, v))] = cipIt->second;
            continue;
        }

        // 3. Both carbons are acyclic. Check if double bond carbons are on main chain/ring vs branch
        auto it_u = graphIdToLocant.find(u);
        auto it_v = graphIdToLocant.find(v);
        if (it_u != graphIdToLocant.end() && it_v != graphIdToLocant.end()) {
            int loc_u = it_u->second;
            int loc_v = it_v->second;
            int targetGraphId = (loc_u < loc_v) ? u : v;

            auto key = std::make_pair(std::min(g.nodes[u].indigoIdx, g.nodes[v].indigoIdx),
                                       std::max(g.nodes[u].indigoIdx, g.nodes[v].indigoIdx));
            auto cipIt = bondCIP.find(key);
            if (cipIt == bondCIP.end()) {
                continue;
            }

            stereoByGraphId[targetGraphId] = cipIt->second;
        } else if (it_u == graphIdToLocant.end() && it_v == graphIdToLocant.end()) {
            if (diagnosticOnly) {
                return {false, "", "E/Z descriptors on substituent branches are not supported in this phase."};
            }

            auto key = std::make_pair(std::min(g.nodes[u].indigoIdx, g.nodes[v].indigoIdx),
                                       std::max(g.nodes[u].indigoIdx, g.nodes[v].indigoIdx));
            auto cipIt = bondCIP.find(key);
            if (cipIt == bondCIP.end()) {
                continue;
            }

            branchBondStereo[std::make_pair(std::min(u, v), std::max(u, v))] = cipIt->second;
        } else if (!diagnosticOnly && !ringSet.count(u) && !ringSet.count(v)) {
            auto key = std::make_pair(std::min(g.nodes[u].indigoIdx, g.nodes[v].indigoIdx),
                                       std::max(g.nodes[u].indigoIdx, g.nodes[v].indigoIdx));
            auto cipIt = bondCIP.find(key);
            if (cipIt == bondCIP.end()) {
                continue;
            }
            branchBondStereo[std::make_pair(std::min(u, v), std::max(u, v))] = cipIt->second;
        } else {
            return {false, "", "Double bond spanning parent and substituent branch is not supported in this phase."};
        }
    }

    return {true, "", ""};
}

} // namespace iupac_core
