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


std::map<int, QString> computePeripheralNumbering3Ring(
    const Graph &g,
    const std::set<int> &ring1,
    const std::set<int> &ring2,
    const std::set<int> &ring3,
    const std::set<int> &bridgeheads,
    const PeripheralNumberingOptions &opts)
{
    const auto &substituentBearingNodes = opts.substituentBearingNodes;
    const bool preferIndicatedHydrogenLocant = opts.preferIndicatedHydrogenLocant;
    const auto &hydroLocantBearingNodes = opts.hydroLocantBearingNodes;
    const auto &principalGroupBearingNodes = opts.principalGroupBearingNodes;
    const bool requireEndRingStart = opts.requireEndRingStart;
    std::map<int, QString> emptyMap;

    std::set<int> endRingOnlyNodes;
    if (requireEndRingStart) {
        const std::set<int>* ringsPtr[3] = {&ring1, &ring2, &ring3};
        int adjDeg[3] = {0, 0, 0};
        for (int a = 0; a < 3; ++a) {
            for (int b = a + 1; b < 3; ++b) {
                int sharedCnt = 0;
                for (int u : *ringsPtr[a]) if (ringsPtr[b]->count(u)) sharedCnt++;
                if (sharedCnt >= 2) {
                    adjDeg[a]++;
                    adjDeg[b]++;
                }
            }
        }
        for (int a = 0; a < 3; ++a) {
            if (adjDeg[a] == 1) {
                for (int u : *ringsPtr[a]) {
                    if (!bridgeheads.count(u)) endRingOnlyNodes.insert(u);
                }
            }
        }
    }

    std::set<int> allNodes = ring1;
    allNodes.insert(ring2.begin(), ring2.end());
    allNodes.insert(ring3.begin(), ring3.end());

    std::map<std::pair<int, int>, int> edgeRingCount;
    auto addRingEdges = [&](const std::set<int> &r) {
        for (int u : r) {
            for (int v : g.nodes[u].neighbors) {
                if (r.count(v) && u < v) {
                    edgeRingCount[{u, v}]++;
                }
            }
        }
    };
    addRingEdges(ring1);
    addRingEdges(ring2);
    addRingEdges(ring3);

    std::map<int, std::vector<int>> periphGraph;
    for (const auto &kv : edgeRingCount) {
        if (kv.second == 1) {
            int u = kv.first.first;
            int v = kv.first.second;
            periphGraph[u].push_back(v);
            periphGraph[v].push_back(u);
        }
    }

    if (periphGraph.empty()) return emptyMap;
    int startNode = periphGraph.begin()->first;
    std::vector<int> cycle;
    int curr = startNode;
    int prev = -1;
    while (true) {
        cycle.push_back(curr);
        if (periphGraph[curr].size() != 2) return emptyMap;
        int next = (periphGraph[curr][0] == prev) ? periphGraph[curr][1] : periphGraph[curr][0];
        prev = curr;
        curr = next;
        if (curr == startNode) break;
    }

    struct Candidate {
        std::map<int, QString> locantMap;
        std::vector<int> heteroatomLocants;
        std::vector<std::pair<int, int>> heteroatomSeniorityAtLocants;
        std::vector<std::pair<int, int>> fusionCarbonLocants;
        std::vector<int> substituentLocants;
        // Hydro-prefix fused-ring plan, Task 3: P-31 hydro-prefix locants,
        // folded into this SAME candidate search/comparator (not a separate
        // call) per the forward guidance this function's own comment
        // documents below, at its return site (search "This candidate
        // search") -- a separate independent call could pick a different
        // winning numbering direction than the substituent/indicated-H call
        // on a tie, producing a name whose locants come from two different
        // numberings of the same ring system.
        std::vector<int> hydroLocants;
        // Wave 3 Part 2: principal characteristic group locants (P-14.4(c)),
        // ranked above hydroLocants (P-14.4(d)) and below the heteroatom
        // criteria above -- same shape as hydroLocants just above.
        std::vector<int> principalGroupLocants;
        int candidateIndex;
    };

    std::vector<Candidate> candidates;
    int candIdx = 0;
    int N = cycle.size();

    for (int dir = -1; dir <= 1; dir += 2) {
        for (int i = 0; i < N; ++i) {
            int firstNode = cycle[i];
            int lastNode = cycle[(i - dir + N) % N];
            
            if (!bridgeheads.count(firstNode) && bridgeheads.count(lastNode) &&
                (!requireEndRingStart || endRingOnlyNodes.empty() || endRingOnlyNodes.count(firstNode))) {
                Candidate cand;
                cand.candidateIndex = candIdx++;
                
                int loc = 1;
                int lastNonBhLoc = 0;
                int numBhSince = 0;
                
                for (int step = 0; step < N; ++step) {
                    int currIdx = (i + step * dir + N * N) % N;
                    int u = cycle[currIdx];
                    
                    if (!bridgeheads.count(u) || g.nodes[u].atomicNumber != 6) {
                        numBhSince = 0;
                        cand.locantMap[u] = QString::number(loc);
                        lastNonBhLoc = loc;
                        loc++;
                    } else {
                        numBhSince++;
                        char suffix = 'a' + numBhSince - 1;
                        cand.locantMap[u] = QString::number(lastNonBhLoc) + suffix;
                    }
                }
                
                for (int node : allNodes) {
                    int z = g.nodes[node].atomicNumber;
                    if (z != 6) {
                        QString locStr = cand.locantMap[node];
                        int numLoc = 0;
                        std::string s = locStr.toStdString();
                        for (char c : s) {
                            if (std::isdigit(static_cast<unsigned char>(c))) {
                                numLoc = numLoc * 10 + (c - '0');
                            } else {
                                break;
                            }
                        }
                        int rank = 99;
                        if (z == 8) rank = 0;
                        else if (z == 16) rank = 1;
                        else if (z == 7) {
                            // Wave 3 Part 2: an N-substituted pyrrole/imidazole/pyrazole
                            // nitrogen (e.g. Imiquimod's N1: 2 ring bonds + 1 exocyclic
                            // substituent bond) has totalH == 0 but still carries the
                            // ring's indicated hydrogen position -- neighbors.size() == 3
                            // catches it the same way getCandidates' own hNH check does.
                            if (preferIndicatedHydrogenLocant && (g.nodes[node].totalH >= 1 || g.nodes[node].neighbors.size() == 3)) rank = 2;
                            else if (preferIndicatedHydrogenLocant) rank = 3;
                            else rank = 2;
                        }
                        else rank = z + 10;
        
                        cand.heteroatomLocants.push_back(numLoc);
                        cand.heteroatomSeniorityAtLocants.push_back({numLoc, rank});
                    }
                }
        
                for (int node : substituentBearingNodes) {
                    auto it = cand.locantMap.find(node);
                    if (it != cand.locantMap.end()) {
                        QString locStr = it->second;
                        int numLoc = 0;
                        std::string s = locStr.toStdString();
                        for (char c : s) {
                            if (std::isdigit(static_cast<unsigned char>(c))) {
                                numLoc = numLoc * 10 + (c - '0');
                            } else {
                                break;
                            }
                        }
                        cand.substituentLocants.push_back(numLoc);
                    }
                }

                // Hydro-prefix fused-ring plan, Task 3: same locant-extraction shape
                // as substituentBearingNodes just above, for the hydro-prefix
                // positions -- folded into this same per-candidate pass so the
                // comparator below can weigh it alongside heteroatom/substituent
                // locants, not as a separate search that could diverge.
                for (int node : hydroLocantBearingNodes) {
                    auto it = cand.locantMap.find(node);
                    if (it != cand.locantMap.end()) {
                        QString locStr = it->second;
                        int numLoc = 0;
                        std::string s = locStr.toStdString();
                        for (char c : s) {
                            if (std::isdigit(static_cast<unsigned char>(c))) {
                                numLoc = numLoc * 10 + (c - '0');
                            } else {
                                break;
                            }
                        }
                        cand.hydroLocants.push_back(numLoc);
                    }
                }

                for (int node : principalGroupBearingNodes) {
                    auto it = cand.locantMap.find(node);
                    if (it != cand.locantMap.end()) {
                        QString locStr = it->second;
                        int numLoc = 0;
                        std::string s = locStr.toStdString();
                        for (char c : s) {
                            if (std::isdigit(static_cast<unsigned char>(c))) {
                                numLoc = numLoc * 10 + (c - '0');
                            } else {
                                break;
                            }
                        }
                        cand.principalGroupLocants.push_back(numLoc);
                    }
                }

                for (int bh : bridgeheads) {
                    if (g.nodes[bh].atomicNumber != 6) continue;
                    auto it = cand.locantMap.find(bh);
                    if (it == cand.locantMap.end()) continue;
                    int numLoc = 0;
                    int suffixRank = 0;
                    std::string s = it->second.toStdString();
                    for (char c : s) {
                        if (std::isdigit(static_cast<unsigned char>(c))) {
                            numLoc = numLoc * 10 + (c - '0');
                        } else {
                            suffixRank = 1 + (c - 'a');
                            break;
                        }
                    }
                    cand.fusionCarbonLocants.push_back({numLoc, suffixRank});
                }

                std::sort(cand.heteroatomLocants.begin(), cand.heteroatomLocants.end());
                std::sort(cand.heteroatomSeniorityAtLocants.begin(), cand.heteroatomSeniorityAtLocants.end());
                std::sort(cand.fusionCarbonLocants.begin(), cand.fusionCarbonLocants.end());
                std::sort(cand.substituentLocants.begin(), cand.substituentLocants.end());
                std::sort(cand.hydroLocants.begin(), cand.hydroLocants.end());
                std::sort(cand.principalGroupLocants.begin(), cand.principalGroupLocants.end());

                candidates.push_back(cand);
            }
        }
    }

    if (candidates.empty()) return emptyMap;

    auto bestIt = std::min_element(candidates.begin(), candidates.end(),
        [requireEndRingStart](const Candidate &a, const Candidate &b) {
            if (a.heteroatomLocants != b.heteroatomLocants)
                return a.heteroatomLocants < b.heteroatomLocants;
            if (a.heteroatomSeniorityAtLocants != b.heteroatomSeniorityAtLocants)
                return a.heteroatomSeniorityAtLocants < b.heteroatomSeniorityAtLocants;
            if (requireEndRingStart && a.fusionCarbonLocants != b.fusionCarbonLocants)
                return a.fusionCarbonLocants < b.fusionCarbonLocants;
            // Wave 3 Part 2: principal characteristic group locants (P-14.4(c))
            // rank above the hydro-prefix criterion below (P-14.4(d)).
            if (a.principalGroupLocants != b.principalGroupLocants)
                return a.principalGroupLocants < b.principalGroupLocants;
            // Fix round 1 (review finding I3): hydro/indicated-H-class locants
            // rank ABOVE detachable substituent locants per P-31.1.4.2.4 (hydro
            // prefixes are numbered before detachable substituent prefixes are
            // considered), not below as the original comment claimed with no
            // cited rule.
            if (a.hydroLocants != b.hydroLocants)
                return a.hydroLocants < b.hydroLocants;
            if (a.substituentLocants != b.substituentLocants)
                return a.substituentLocants < b.substituentLocants;
            return a.candidateIndex < b.candidateIndex;
        });

    // This candidate search (every numbering direction x every valid starting
    // point relative to the bridgeheads, scored by lowest heteroatomLocants
    // first) is independent of whatever fusion-letter numbering the caller's
    // own NameScore comparator already settled on -- confirmed by direct
    // investigation (hydro-prefix fused-ring plan, Task 2) not to share state
    // with it, and confirmed via a temporary debug trace that the search is
    // genuinely non-trivial on real molecules (e.g. 8 distinct candidates
    // considered, winning index varying by molecule, not a degenerate
    // always-first-candidate pattern). Do NOT "fix" this independence by
    // folding the search into NameScore's own comparator -- P-25.3
    // fusion-letter assignment and P-25.3.1/P-31 peripheral numbering are
    // legitimately separate IUPAC locant systems, and conflating them here
    // would buy no correctness benefit.
    //
    // This independence from NameScore does NOT mean this one call always
    // produces a fully correct molecule-wide locant set on its own -- as of
    // Task 2 two real gaps were open; gap (1) is CLOSED as of Task 3 fix
    // round 1 (the N==3 caller now makes exactly ONE call passing
    // substituentBearingNodes, hydroLocantBearingNodes, and
    // preferIndicatedHydrogenLocant=true together; search "ONE shared call"
    // in nameLinearChainFusion). Gap (2) remains open:
    // (2) Carbocyclic indicated-H (CYCLOPENTADIENE/CYCLOHEPTATRIENE's sp3
    //     position) is never a candidate-comparator criterion here -- the
    //     z!=6 filter on heteroatomLocants excludes carbon entirely, so when
    //     heteroatom locants tie, a carbocyclic indicated-H position's final
    //     locant falls to raw candidateIndex, not a true lowest-locant rule.
    //     This search only correctly minimizes for NH-type (nitrogen)
    //     indicated H today. Task 3's hydroLocants criterion (above) is a
    //     real carbon-position criterion but only for SATURATED carbon
    //     positions, not indicated-H's own sp3 position on an otherwise
    //     mancude carbocycle (CYCLOPENTADIENE/CYCLOHEPTATRIENE) -- that
    //     specific carbocyclic-indicated-H gap is still open.
    return bestIt->locantMap;
}

std::map<int, QString> computePeripheralNumbering(
    const Graph &g,
    const std::set<int> &ring1Nodes,
    const std::set<int> &ring2Nodes,
    int bhA,
    int bhB,
    const PeripheralNumberingOptions &opts)
{
    const auto &substituentBearingNodes = opts.substituentBearingNodes;
    const bool preferIndicatedHydrogenLocant = opts.preferIndicatedHydrogenLocant;
    const auto &principalGroupBearingNodes = opts.principalGroupBearingNodes;
    const auto &hydroLocantBearingNodes = opts.hydroLocantBearingNodes;
    std::map<int, QString> emptyMap;

    if (ring1Nodes.empty() || ring2Nodes.empty()) return emptyMap;
    if (!ring1Nodes.count(bhA) || !ring1Nodes.count(bhB)) return emptyMap;
    if (!ring2Nodes.count(bhA) || !ring2Nodes.count(bhB)) return emptyMap;
    if (bhA == bhB) return emptyMap;

    bool bhBonded = false;
    for (int nei : g.nodes[bhA].neighbors) {
        if (nei == bhB) { bhBonded = true; break; }
    }
    if (!bhBonded) return emptyMap;

    auto extractOuterPath = [&](const std::set<int> &rNodes, int startBh, int endBh) -> std::vector<int> {
        std::vector<int> path;
        int curr = startBh;
        int prev = endBh;
        while (true) {
            int nextNode = -1;
            for (int nei : g.nodes[curr].neighbors) {
                if (rNodes.count(nei) && nei != prev) {
                    nextNode = nei;
                    break;
                }
            }
            if (nextNode == -1 || nextNode == endBh) break;
            path.push_back(nextNode);
            prev = curr;
            curr = nextNode;
        }
        return path;
    };

    std::vector<int> P1 = extractOuterPath(ring1Nodes, bhA, bhB);
    std::vector<int> P2 = extractOuterPath(ring2Nodes, bhA, bhB);

    if (P1.empty() || P2.empty()) return emptyMap;

    std::vector<int> P1_rev = P1;
    std::reverse(P1_rev.begin(), P1_rev.end());
    std::vector<int> P2_rev = P2;
    std::reverse(P2_rev.begin(), P2_rev.end());

    struct Candidate {
        std::map<int, QString> locantMap;
        std::vector<int> heteroatomLocants;
        std::vector<std::pair<int, int>> heteroatomSeniorityAtLocants;
        std::vector<int> fusionCarbonLocants;
        std::vector<int> principalGroupLocants;
        std::vector<int> hydroLocants;
        std::vector<int> substituentLocants;
        std::vector<std::tuple<int, int, int, std::vector<std::tuple<int, int, int, int>>>> subTopoKey;
        int candidateIndex;
    };

    std::vector<Candidate> candidates;

    auto buildCandidate = [&](int candIdx, const std::vector<int> &firstPath, int midBh, const std::vector<int> &secondPath, int endBh) {
        Candidate cand;
        cand.candidateIndex = candIdx;
        int loc = 1;
        for (int node : firstPath) {
            cand.locantMap[node] = QString::number(loc++);
        }
        if (g.nodes[midBh].atomicNumber != 6) {
            cand.locantMap[midBh] = QString::number(loc++);
        } else {
            cand.locantMap[midBh] = QString::number(loc - 1) + "a";
        }

        for (int node : secondPath) {
            cand.locantMap[node] = QString::number(loc++);
        }
        if (g.nodes[endBh].atomicNumber != 6) {
            cand.locantMap[endBh] = QString::number(loc++);
        } else {
            cand.locantMap[endBh] = QString::number(loc - 1) + "a";
        }
        for (int bh : {midBh, endBh}) {
            if (g.nodes[bh].atomicNumber == 6) {
                const QString &ls = cand.locantMap[bh];
                int nLoc = 0;
                for (QChar ch : ls) {
                    if (ch.isDigit()) nLoc = nLoc * 10 + ch.digitValue();
                    else break;
                }
                cand.fusionCarbonLocants.push_back(nLoc);
            }
        }
        std::sort(cand.fusionCarbonLocants.begin(), cand.fusionCarbonLocants.end());

        std::set<int> allNodes = ring1Nodes;
        allNodes.insert(ring2Nodes.begin(), ring2Nodes.end());

        for (int node : allNodes) {
            int z = g.nodes[node].atomicNumber;
            if (z != 6) {
                QString locStr = cand.locantMap[node];
                int numLoc = 0;
                std::string s = locStr.toStdString();
                for (char c : s) {
                    if (std::isdigit(static_cast<unsigned char>(c))) {
                        numLoc = numLoc * 10 + (c - '0');
                    } else {
                        break;
                    }
                }
                int rank = 99;
                if (z == 8) rank = 0;       // O
                else if (z == 16) rank = 1; // S
                else if (z == 7) {
                    if (preferIndicatedHydrogenLocant && (g.nodes[node].totalH >= 1 || g.nodes[node].neighbors.size() == 3)) rank = 2; // NH or N-substituted pyrrolic heteroatom
                    else if (preferIndicatedHydrogenLocant) rank = 3;                           // =N- (unsaturated heteroatom)
                    else rank = 2;
                }
                else rank = z + 10;

                cand.heteroatomLocants.push_back(numLoc);
                cand.heteroatomSeniorityAtLocants.push_back({numLoc, rank});
            }
        }

        auto collectNumericLocants = [&](const std::set<int> &nodes, std::vector<int> &out) {
            for (int node : nodes) {
                auto it = cand.locantMap.find(node);
                if (it != cand.locantMap.end()) {
                    QString locStr = it->second;
                    int numLoc = 0;
                    std::string s = locStr.toStdString();
                    for (char c : s) {
                        if (std::isdigit(static_cast<unsigned char>(c))) {
                            numLoc = numLoc * 10 + (c - '0');
                        } else {
                            break;
                        }
                    }
                    out.push_back(numLoc);
                }
            }
            std::sort(out.begin(), out.end());
        };
        collectNumericLocants(principalGroupBearingNodes, cand.principalGroupLocants);
        collectNumericLocants(hydroLocantBearingNodes, cand.hydroLocants);
        collectNumericLocants(substituentBearingNodes, cand.substituentLocants);

        if (!substituentBearingNodes.empty()) {
            std::set<int> sysNodesCand = ring1Nodes;
            sysNodesCand.insert(ring2Nodes.begin(), ring2Nodes.end());
            for (const auto &kv : cand.locantMap) {
                int u = kv.first;
                if (!substituentBearingNodes.count(u)) continue;
                const QString &ls = kv.second;
                int locNum = 0;
                QChar tailCh;
                for (QChar ch : ls) {
                    if (ch.isDigit()) locNum = locNum * 10 + ch.digitValue();
                    else { tailCh = ch; break; }
                }
                if (!tailCh.isNull()) locNum = 1000 + locNum * 10 + (tailCh.toLatin1() - 'a');
                for (size_t k = 0; k < g.nodes[u].neighbors.size(); ++k) {
                    int nei = g.nodes[u].neighbors[k];
                    if (sysNodesCand.count(nei) || g.nodes[nei].atomicNumber <= 1) continue;
                    int neiHeavyDeg = 0;
                    for (int nb : g.nodes[nei].neighbors) {
                        if (g.nodes[nb].atomicNumber > 1) ++neiHeavyDeg;
                    }
                    using SubTopo = std::tuple<int, int, int, int>;
                    std::vector<SubTopo> sig;
                    std::set<int> vis = sysNodesCand;
                    vis.insert(nei);
                    std::vector<std::tuple<int, int, int>> q{{nei, 0, g.nodes[u].bondOrders[k]}};
                    for (size_t qi = 0; qi < q.size(); ++qi) {
                        int cu = std::get<0>(q[qi]);
                        int dist = std::get<1>(q[qi]);
                        int pOrd = std::get<2>(q[qi]);
                        int hDeg = 0;
                        for (int nb : g.nodes[cu].neighbors) if (g.nodes[nb].atomicNumber > 1) ++hDeg;
                        sig.push_back({dist, g.nodes[cu].atomicNumber, hDeg, pOrd});
                        if (dist >= 6 || sig.size() >= 64) continue;
                        for (size_t ck = 0; ck < g.nodes[cu].neighbors.size(); ++ck) {
                            int cv = g.nodes[cu].neighbors[ck];
                            if (g.nodes[cv].atomicNumber > 1 && vis.insert(cv).second) {
                                q.push_back({cv, dist + 1, g.nodes[cu].bondOrders[ck]});
                            }
                        }
                    }
                    std::sort(sig.begin(), sig.end());
                    cand.subTopoKey.push_back({locNum, neiHeavyDeg, -g.nodes[nei].atomicNumber, std::move(sig)});
                }
            }
            std::sort(cand.subTopoKey.begin(), cand.subTopoKey.end());
        }

        std::sort(cand.heteroatomLocants.begin(), cand.heteroatomLocants.end());
        std::sort(cand.heteroatomSeniorityAtLocants.begin(), cand.heteroatomSeniorityAtLocants.end());

        candidates.push_back(cand);
    };

    buildCandidate(1, P1, bhB, P2_rev, bhA);
    buildCandidate(2, P2, bhB, P1_rev, bhA);
    buildCandidate(3, P1_rev, bhA, P2, bhB);
    buildCandidate(4, P2_rev, bhA, P1, bhB);

    if (candidates.empty()) return emptyMap;

    auto bestIt = std::min_element(candidates.begin(), candidates.end(),
        [](const Candidate &a, const Candidate &b) {
            if (a.heteroatomLocants != b.heteroatomLocants)
                return a.heteroatomLocants < b.heteroatomLocants;
            if (a.heteroatomSeniorityAtLocants != b.heteroatomSeniorityAtLocants)
                return a.heteroatomSeniorityAtLocants < b.heteroatomSeniorityAtLocants;
            if (a.fusionCarbonLocants != b.fusionCarbonLocants)
                return a.fusionCarbonLocants < b.fusionCarbonLocants;
            if (a.principalGroupLocants != b.principalGroupLocants)
                return a.principalGroupLocants < b.principalGroupLocants;
            if (a.hydroLocants != b.hydroLocants)
                return a.hydroLocants < b.hydroLocants;
            if (a.substituentLocants != b.substituentLocants)
                return a.substituentLocants < b.substituentLocants;
            if (a.subTopoKey != b.subTopoKey)
                return a.subTopoKey < b.subTopoKey;
            return a.candidateIndex < b.candidateIndex;
        });

    return bestIt->locantMap;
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










