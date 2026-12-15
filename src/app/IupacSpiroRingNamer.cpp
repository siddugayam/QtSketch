#include "IupacSpiroPeripheralNamer.h"
#include "IupacVonBaeyerNamer.h"
#include "NameAssembly.h"
#include "indigo.h"
#include <QStringList>
#include <algorithm>
#include <map>
#include <set>
#include <tuple>
#include <utility>
#include <vector>


// Spiro ring system numbering (Blue Book P-24.2.1)
// ============================================================================
SpiroNumberingResult computeSpiroNumbering(
    const Graph &g,
    const std::set<int> &ring1Nodes,
    const std::set<int> &ring2Nodes,
    const std::set<int> &substituentBearingNodes,
    const std::set<int> &principalBearingNodes) {
    SpiroNumberingResult result;
    result.success = false;
    result.error = "";
    result.spiroAtom = -1;

    // Find the spiro atom (intersection of the two rings)
    std::set<int> intersection;
    std::set_intersection(ring1Nodes.begin(), ring1Nodes.end(),
                          ring2Nodes.begin(), ring2Nodes.end(),
                          std::inserter(intersection, intersection.begin()));

    if (intersection.size() != 1) {
        result.error = "Spiro ring size or sharing not supported.";
        return result;
    }

    int spiroAtom = *intersection.begin();
    result.spiroAtom = spiroAtom;

    // Check ring sizes (3 to 12 atoms each, inclusive)
    int ring1Size = static_cast<int>(ring1Nodes.size());
    int ring2Size = static_cast<int>(ring2Nodes.size());

    if (ring1Size < 3 || ring1Size > 30 || ring2Size < 3 || ring2Size > 30 ||
        chainRoot(ring1Size + ring2Size - 1).isEmpty()) {
        result.error = "Spiro ring size or sharing not supported.";
        return result;
    }

    // Reject aromatic rings or unsupported bond orders (non-aromatic double/triple bonds are supported)
    auto hasBadBondInRing = [&](const std::set<int> &ring) -> bool {
        for (int u : ring) {
            const GraphNode &node = g.nodes[u];
            for (size_t i = 0; i < node.neighbors.size(); ++i) {
                int v = node.neighbors[i];
                int order = node.bondOrders[i];
                if (ring.count(v) && (order == 4 || (order != 1 && order != 2 && order != 3))) {
                    return true;
                }
            }
        }
        return false;
    };

    if (hasBadBondInRing(ring1Nodes) || hasBadBondInRing(ring2Nodes)) {
        result.error = "Spiro ring system contains unsaturation.";
        return result;
    }

    // Check for supported skeletal heteroatoms via hwSeniorityRank
    auto hasInvalidHeteroatom = [&](const std::set<int> &ring) -> bool {
        for (int u : ring) {
            int z = g.nodes[u].atomicNumber;
            if (z != 6 && hwSeniorityRank(z) == 99) {
                return true;
            }
        }
        return false;
    };

    if (hasInvalidHeteroatom(ring1Nodes) || hasInvalidHeteroatom(ring2Nodes)) {
        result.error = "Spiro ring system contains unsupported heteroatoms.";
        return result;
    }

    // Calculate non-spiro atom counts: a = ring size - 1
    int a = ring1Size - 1;  // non-spiro atoms in ring1
    int b = ring2Size - 1;  // non-spiro atoms in ring2

    // Order so a <= b (smaller ring first)
    const std::set<int> *smallerRing = &ring1Nodes;
    const std::set<int> *largerRing = &ring2Nodes;
    if (a > b) {
        std::swap(a, b);
        smallerRing = &ring2Nodes;
        largerRing = &ring1Nodes;
    }

    // Get the two neighbors of the spiro atom in the smaller ring
    std::vector<int> smallerRingNeighbors;
    for (int nei : g.nodes[spiroAtom].neighbors) {
        if (smallerRing->count(nei)) {
            smallerRingNeighbors.push_back(nei);
        }
    }

    if (smallerRingNeighbors.size() != 2) {
        result.error = "Spiro atom does not have exactly 2 neighbors in smaller ring.";
        return result;
    }

    // Get the two neighbors of the spiro atom in the larger ring
    std::vector<int> largerRingNeighbors;
    for (int nei : g.nodes[spiroAtom].neighbors) {
        if (largerRing->count(nei)) {
            largerRingNeighbors.push_back(nei);
        }
    }

    if (largerRingNeighbors.size() != 2) {
        result.error = "Spiro atom does not have exactly 2 neighbors in larger ring.";
        return result;
    }

    // Build a cycle for the smaller ring (excluding spiro atom)
    // We need to be able to traverse the ring in both directions
    auto buildRingCycle = [&](const std::set<int> &ring, int start, int exclude) -> std::vector<int> {
        std::vector<int> cycle;
        cycle.push_back(start);
        int prev = exclude;
        int curr = start;
        while (cycle.size() < ring.size() - 1) {  // -1 because we exclude the spiro atom
            int next = -1;
            for (int nei : g.nodes[curr].neighbors) {
                if (ring.count(nei) && nei != prev && nei != exclude) {
                    next = nei;
                    break;
                }
            }
            if (next == -1) break;
            cycle.push_back(next);
            prev = curr;
            curr = next;
        }
        return cycle;
    };

    // Build a cycle for the larger ring (excluding spiro atom)
    auto buildFullRingCycle = [&](const std::set<int> &ring) -> std::vector<int> {
        std::vector<int> cycle;
        // Start from any non-spiro atom
        int start = -1;
        for (int atom : ring) {
            if (atom != spiroAtom) {
                start = atom;
                break;
            }
        }
        if (start == -1) return cycle;

        cycle.push_back(start);
        int prev = spiroAtom;  // We came from the spiro atom
        int curr = start;
        while (cycle.size() < ring.size() - 1) {  // Build the path excluding spiro atom
            int next = -1;
            for (int nei : g.nodes[curr].neighbors) {
                if (ring.count(nei) && nei != prev && nei != spiroAtom) {
                    next = nei;
                    break;
                }
            }
            if (next == -1) break;
            cycle.push_back(next);
            prev = curr;
            curr = next;
        }
        return cycle;
    };

    // Try both starting directions in the smaller ring and both directions in the larger ring
    struct Candidate {
        std::map<int, QString> locantMap;
        std::vector<int> heteroatomLocants;
        std::vector<std::pair<int, int>> heteroatomSeniorityAtLocants;  // (locant, rank)
        std::vector<std::pair<int, int>> doubleBondLocants;
        std::vector<std::pair<int, int>> tripleBondLocants;
        std::vector<int> principalLocants;
        std::vector<int> substituentLocants;
        int candidateIndex;
    };

    std::vector<Candidate> candidates;
    int candIdx = 0;

    for (int swapAttempt = 0; swapAttempt < (a == b ? 2 : 1); ++swapAttempt) {
        if (swapAttempt == 1) {
            std::swap(smallerRing, largerRing);
            std::swap(smallerRingNeighbors, largerRingNeighbors);
        }

    // Try both starting atoms in the smaller ring
    for (int startSmall : smallerRingNeighbors) {
        // Build smaller ring cycle from startSmall, going both directions
        // Direction 1: from startSmall, next is the other neighbor of spiro
        // Direction 2: from startSmall, next is NOT the other neighbor

        // Get the two neighbors of startSmall in the smaller ring (excluding spiro)
        std::vector<int> startSmallNeighbors;
        for (int nei : g.nodes[startSmall].neighbors) {
            if (smallerRing->count(nei) && nei != spiroAtom) {
                startSmallNeighbors.push_back(nei);
            }
        }

        if (startSmallNeighbors.size() != 1) {
            // In a ring, each non-spiro atom should have exactly 2 neighbors in the ring
            // But we're excluding spiro, so we should have 1 neighbor
            // If the ring has only 3 atoms (2 non-spiro), each non-spiro has only 1 non-spiro neighbor
            // This is correct
        }

        // For each direction, build the cycle
        for (int dir = 0; dir < 2; ++dir) {
            if (startSmallNeighbors.empty()) {
                // Only 2 atoms in ring (spiro + startSmall) - shouldn't happen for ring size >= 3
                continue;
            }

            // Build smaller ring cycle in this direction
            std::vector<int> smallCycle;
            smallCycle.push_back(startSmall);
            int prev = spiroAtom;
            int curr = startSmall;
            while (smallCycle.size() < a) {  // a = non-spiro atoms in smaller ring
                int next = -1;
                for (int nei : g.nodes[curr].neighbors) {
                    if (smallerRing->count(nei) && nei != prev && nei != spiroAtom) {
                        next = nei;
                        break;
                    }
                }
                if (next == -1) break;
                smallCycle.push_back(next);
                prev = curr;
                curr = next;
            }

            if (smallCycle.size() != static_cast<size_t>(a)) {
                continue;  // Failed to build full cycle
            }

            // Now build the larger ring cycle starting from each of its two neighbors
            for (int startLarge : largerRingNeighbors) {
                // Build larger ring cycle
                std::vector<int> largeCycle;
                largeCycle.push_back(startLarge);
                prev = spiroAtom;
                curr = startLarge;
                while (largeCycle.size() < static_cast<size_t>(b)) {
                    int next = -1;
                    for (int nei : g.nodes[curr].neighbors) {
                        if (largerRing->count(nei) && nei != prev && nei != spiroAtom) {
                            next = nei;
                            break;
                        }
                    }
                    if (next == -1) break;
                    largeCycle.push_back(next);
                    prev = curr;
                    curr = next;
                }

                if (largeCycle.size() != static_cast<size_t>(b)) {
                    continue;  // Failed to build full cycle
                }

                // Build the candidate numbering
                Candidate cand;
                cand.candidateIndex = candIdx++;

                // Number the smaller ring: 1, 2, ..., a
                for (size_t i = 0; i < smallCycle.size(); ++i) {
                    cand.locantMap[smallCycle[i]] = QString::number(static_cast<int>(i) + 1);
                }

                // Spiro atom gets locant a+1
                cand.locantMap[spiroAtom] = QString::number(a + 1);

                // Number the larger ring: a+2, a+3, ..., a+b+1
                for (size_t i = 0; i < largeCycle.size(); ++i) {
                    cand.locantMap[largeCycle[i]] = QString::number(a + 2 + static_cast<int>(i));
                }

                // Collect heteroatom information for tie-breaking
                for (int node : *smallerRing) {
                    int z = g.nodes[node].atomicNumber;
                    if (z != 6) {  // Not carbon
                        auto it = cand.locantMap.find(node);
                        if (it != cand.locantMap.end()) {
                            bool ok;
                            int loc = it->second.toInt(&ok);
                            if (ok) {
                                cand.heteroatomLocants.push_back(loc);
                                cand.heteroatomSeniorityAtLocants.push_back({loc, hwSeniorityRank(z)});
                            }
                        }
                    }
                }
                for (int node : *largerRing) {
                    int z = g.nodes[node].atomicNumber;
                    if (z != 6) {  // Not carbon
                        auto it = cand.locantMap.find(node);
                        if (it != cand.locantMap.end()) {
                            bool ok;
                            int loc = it->second.toInt(&ok);
                            if (ok) {
                                cand.heteroatomLocants.push_back(loc);
                                cand.heteroatomSeniorityAtLocants.push_back({loc, hwSeniorityRank(z)});
                            }
                        }
                    }
                }
                for (const auto &gb : g.bonds) {
                    if ((smallerRing->count(gb.u) && smallerRing->count(gb.v)) ||
                        (largerRing->count(gb.u) && largerRing->count(gb.v))) {
                        if (gb.order == 2 || gb.order == 3) {
                            int lu = cand.locantMap[gb.u].toInt();
                            int lv = cand.locantMap[gb.v].toInt();
                            std::pair<int, int> bPair{std::min(lu, lv), std::max(lu, lv)};
                            if (gb.order == 2) cand.doubleBondLocants.push_back(bPair);
                            else cand.tripleBondLocants.push_back(bPair);
                        }
                    }
                }
                std::sort(cand.doubleBondLocants.begin(), cand.doubleBondLocants.end());
                std::sort(cand.tripleBondLocants.begin(), cand.tripleBondLocants.end());

                // Collect principal/attachment-bearing and substituent-bearing node locants
                for (int node : principalBearingNodes) {
                    auto it = cand.locantMap.find(node);
                    if (it != cand.locantMap.end()) {
                        bool ok;
                        int loc = it->second.toInt(&ok);
                        if (ok) cand.principalLocants.push_back(loc);
                    }
                }
                for (int node : substituentBearingNodes) {
                    auto it = cand.locantMap.find(node);
                    if (it != cand.locantMap.end()) {
                        bool ok;
                        int loc = it->second.toInt(&ok);
                        if (ok) {
                            cand.substituentLocants.push_back(loc);
                        }
                    }
                }

                // Sort for comparison
                std::sort(cand.heteroatomLocants.begin(), cand.heteroatomLocants.end());
                std::sort(cand.heteroatomSeniorityAtLocants.begin(), cand.heteroatomSeniorityAtLocants.end());
                std::sort(cand.principalLocants.begin(), cand.principalLocants.end());
                std::sort(cand.substituentLocants.begin(), cand.substituentLocants.end());

                candidates.push_back(cand);
            }
        }
    }
    }

    if (candidates.empty()) {
        result.error = "Failed to generate valid spiro numbering candidates.";
        return result;
    }

    // Pick the best candidate using tie-breaking rules
    auto bestIt = std::min_element(candidates.begin(), candidates.end(),
        [](const Candidate &a, const Candidate &b) {
            if (a.heteroatomLocants != b.heteroatomLocants)
                return a.heteroatomLocants < b.heteroatomLocants;
            if (a.heteroatomSeniorityAtLocants != b.heteroatomSeniorityAtLocants)
                return a.heteroatomSeniorityAtLocants < b.heteroatomSeniorityAtLocants;
            if (a.principalLocants != b.principalLocants)
                return a.principalLocants < b.principalLocants;
            auto combinedLower = [](const Candidate &c) {
                std::vector<int> locs;
                locs.reserve(c.doubleBondLocants.size() + c.tripleBondLocants.size());
                for (const auto &p : c.doubleBondLocants) locs.push_back(p.first);
                for (const auto &p : c.tripleBondLocants) locs.push_back(p.first);
                std::sort(locs.begin(), locs.end());
                return locs;
            };
            auto combinedPairs = [](const Candidate &c) {
                std::vector<std::pair<int, int>> pairs = c.doubleBondLocants;
                pairs.insert(pairs.end(), c.tripleBondLocants.begin(), c.tripleBondLocants.end());
                std::sort(pairs.begin(), pairs.end());
                return pairs;
            };
            const std::vector<int> aCombLow = combinedLower(a);
            const std::vector<int> bCombLow = combinedLower(b);
            if (aCombLow != bCombLow) return aCombLow < bCombLow;
            const std::vector<std::pair<int, int>> aCombPairs = combinedPairs(a);
            const std::vector<std::pair<int, int>> bCombPairs = combinedPairs(b);
            if (aCombPairs != bCombPairs) return aCombPairs < bCombPairs;
            if (a.doubleBondLocants != b.doubleBondLocants)
                return a.doubleBondLocants < b.doubleBondLocants;
            if (a.tripleBondLocants != b.tripleBondLocants)
                return a.tripleBondLocants < b.tripleBondLocants;
            if (a.substituentLocants != b.substituentLocants)
                return a.substituentLocants < b.substituentLocants;
            return a.candidateIndex < b.candidateIndex;
        });

    result.locantMap = bestIt->locantMap;

    std::map<int, std::vector<int>> locantsByZ;
    for (const auto &entry : result.locantMap) {
        int node = entry.first;
        int z = g.nodes[node].atomicNumber;
        if (z != 6) {
            bool ok = false;
            int loc = entry.second.toInt(&ok);
            if (ok) locantsByZ[z].push_back(loc);
        }
    }
    QString namePrefix = buildSkeletalReplacementPrefix(locantsByZ, false);

    // Base name: spiro[a.b] + chainRoot(totalAtoms) + infix
    int totalAtoms = a + b + 1;
    QString rootStr = chainRoot(totalAtoms);
    if (rootStr.isEmpty()) {
        result.error = "Unsupported spiro ring size.";
        return result;
    }
    auto formatBondLoc = [](const std::pair<int, int> &p) -> QString {
        if (p.second - p.first == 1) return QString::number(p.first);
        return QString("%1(%2)").arg(p.first).arg(p.second);
    };
    const auto &dbLocs = bestIt->doubleBondLocants;
    const auto &tbLocs = bestIt->tripleBondLocants;
    QString infix;
    if (dbLocs.empty() && tbLocs.empty()) {
        infix = "ane";
    } else if (!dbLocs.empty() && tbLocs.empty()) {
        if (dbLocs.size() == 1) {
            infix = QString("-%1-ene").arg(formatBondLoc(dbLocs[0]));
        } else {
            rootStr += "a";
            QStringList ls;
            for (const auto &p : dbLocs) ls.append(formatBondLoc(p));
            infix = QString("-%1-%2ene").arg(ls.join(","), multiPrefix(static_cast<int>(dbLocs.size())));
        }
    } else if (dbLocs.empty() && !tbLocs.empty()) {
        if (tbLocs.size() == 1) {
            infix = QString("-%1-yne").arg(formatBondLoc(tbLocs[0]));
        } else {
            rootStr += "a";
            QStringList ls;
            for (const auto &p : tbLocs) ls.append(formatBondLoc(p));
            infix = QString("-%1-%2yne").arg(ls.join(","), multiPrefix(static_cast<int>(tbLocs.size())));
        }
    } else {
        QStringList ds, ts;
        for (const auto &p : dbLocs) ds.append(formatBondLoc(p));
        for (const auto &p : tbLocs) ts.append(formatBondLoc(p));
        QString dp = (dbLocs.size() > 1) ? QString("%1-%2en").arg(ds.join(","), multiPrefix(static_cast<int>(dbLocs.size()))) : QString("%1-en").arg(ds[0]);
        QString tp = (tbLocs.size() > 1) ? QString("%1-%2yne").arg(ts.join(","), multiPrefix(static_cast<int>(tbLocs.size()))) : QString("%1-yne").arg(ts[0]);
        infix = QString("-%1-%2").arg(dp, tp);
    }

    result.baseStemName = namePrefix + "spiro[" + QString::number(a) + "." +
                         QString::number(b) + "]" + rootStr + infix;

    result.success = true;
    return result;
}

std::map<int, QString> computePeripheralNumberingForMol(int mol) {
    std::map<int, QString> result;
    if (mol <= 0) return result;

    Graph g;
    std::map<int, int> indigoToGraphIdx;
    std::vector<int> heavyAtomIndices;

    int atomIter = indigoIterateAtoms(mol);
    if (atomIter < 0) return result;
    int atomHandle = 0;
    while ((atomHandle = indigoNext(atomIter)) != 0) {
        int idx = indigoIndex(atomHandle);
        int z = indigoAtomicNumber(atomHandle);
        if (z > 1) {
            heavyAtomIndices.push_back(idx);
        }
        indigoFree(atomHandle);
    }
    indigoFree(atomIter);

    if (heavyAtomIndices.empty()) return result;

    for (size_t i = 0; i < heavyAtomIndices.size(); ++i) {
        int idx = heavyAtomIndices[i];
        indigoToGraphIdx[idx] = static_cast<int>(i);

        int aObj = indigoGetAtom(mol, idx);
        int z = indigoAtomicNumber(aObj);
        int implicitH = indigoCountImplicitHydrogens(aObj);
        if (implicitH < 0) {
            indigoCanonicalSmiles(mol);
            implicitH = indigoCountImplicitHydrogens(aObj);
            if (implicitH < 0) implicitH = 0;
        }

        GraphNode node;
        node.id = static_cast<int>(i);
        node.indigoIdx = idx;
        node.atomicNumber = z;
        node.totalH = implicitH;
        g.nodes.push_back(node);
        indigoFree(aObj);
    }

    int bondIter = indigoIterateBonds(mol);
    if (bondIter >= 0) {
        int bondHandle = 0;
        while ((bondHandle = indigoNext(bondIter)) != 0) {
            int srcHandle = indigoSource(bondHandle);
            int dstHandle = indigoDestination(bondHandle);
            int src = indigoIndex(srcHandle);
            int dst = indigoIndex(dstHandle);
            int order = indigoBondOrder(bondHandle);

            if (indigoToGraphIdx.count(src) && indigoToGraphIdx.count(dst)) {
                int u = indigoToGraphIdx[src];
                int v = indigoToGraphIdx[dst];

                g.nodes[u].neighbors.push_back(v);
                g.nodes[u].bondOrders.push_back(order);
                g.nodes[v].neighbors.push_back(u);
                g.nodes[v].bondOrders.push_back(order);

                GraphBond gb;
                gb.u = u;
                gb.v = v;
                gb.order = order;
                g.bonds.push_back(gb);
            }
            indigoFree(srcHandle);
            indigoFree(dstHandle);
            indigoFree(bondHandle);
        }
        indigoFree(bondIter);
    }

    int sssrIter = indigoIterateSSSR(mol);
    if (sssrIter < 0) return result;

    std::vector<std::set<int>> sssrRings;
    int subMol = 0;
    while ((subMol = indigoNext(sssrIter)) != 0) {
        std::set<int> rAtoms;
        int ringAtomIter = indigoIterateAtoms(subMol);
        if (ringAtomIter >= 0) {
            int rAtomHandle = 0;
            while ((rAtomHandle = indigoNext(ringAtomIter)) != 0) {
                int idx = indigoIndex(rAtomHandle);
                rAtoms.insert(idx);
                indigoFree(rAtomHandle);
            }
            indigoFree(ringAtomIter);
        }
        sssrRings.push_back(rAtoms);
        indigoFree(subMol);
    }
    indigoFree(sssrIter);

    if (sssrRings.size() != 2) return result;

    std::set<int> ring1Nodes, ring2Nodes;
    for (int idx : sssrRings[0]) {
        if (indigoToGraphIdx.count(idx)) ring1Nodes.insert(indigoToGraphIdx[idx]);
    }
    for (int idx : sssrRings[1]) {
        if (indigoToGraphIdx.count(idx)) ring2Nodes.insert(indigoToGraphIdx[idx]);
    }

    std::vector<int> sharedNodes;
    for (int n : ring1Nodes) {
        if (ring2Nodes.count(n)) sharedNodes.push_back(n);
    }

    if (sharedNodes.size() != 2) return result;

    int bhA = sharedNodes[0];
    int bhB = sharedNodes[1];

    return computePeripheralNumbering(g, ring1Nodes, ring2Nodes, bhA, bhB);
}
