#include "IupacCoreInternal.h"
#include "NameAssembly.h"
#include <algorithm>
#include <tuple>

namespace iupac_core {

std::optional<IupacResult> iupacTryNamePhase28_3LinearRingAssembly(const FusedRuntimeEnv &env,
                                                                   const FusionTopologyState &topo) {
    int mol = env.mol;
    const Graph &g = env.g;
    const std::vector<std::set<int>> &allSSSRRings = env.allSSSRRings;
    const std::map<int, int> &carbonSulfonamide = env.fg.carbonSulfonamide;
    const std::map<int, int> &carbonSulfinamide = env.fg.carbonSulfinamide;
    const int N_rings = topo.nRings;
    const int numRingComponents = topo.numRingComponents;
    bool matched = true;
    IupacResult outRes = [&](bool &didMatch) -> IupacResult {
        if (numRingComponents >= 3 && numRingComponents <= 6 && N_rings == numRingComponents && !hasSeniorPrincipalGroup(g)) {
            bool allSimpleDisjoint = true;
            for (int i = 0; i < N_rings && allSimpleDisjoint; ++i) {
                if (allSSSRRings[i].size() != 5 && allSSSRRings[i].size() != 6) allSimpleDisjoint = false;
                for (int j = i + 1; j < N_rings && allSimpleDisjoint; ++j) {
                    for (int a : allSSSRRings[i]) if (allSSSRRings[j].count(a)) { allSimpleDisjoint = false; break; }
                }
            }
            if (allSimpleDisjoint) {
                struct RingEdge { int otherRing; int myAtom; int otherAtom; };
                std::vector<std::vector<RingEdge>> adj(N_rings);
                bool singleLinksOk = true;
                for (int i = 0; i < N_rings && singleLinksOk; ++i) {
                    for (int j = i + 1; j < N_rings && singleLinksOk; ++j) {
                        int bondsBetween = 0;
                        int aI = -1, aJ = -1, bo = 0;
                        for (int u : allSSSRRings[i]) {
                            for (size_t k = 0; k < g.nodes[u].neighbors.size(); ++k) {
                                int v = g.nodes[u].neighbors[k];
                                if (allSSSRRings[j].count(v)) {
                                    bondsBetween++;
                                    aI = u; aJ = v; bo = g.nodes[u].bondOrders[k];
                                }
                            }
                        }
                        if (bondsBetween > 1 || (bondsBetween == 1 && bo != 1)) {
                            singleLinksOk = false;
                        } else if (bondsBetween == 1) {
                            adj[i].push_back({j, aI, aJ});
                            adj[j].push_back({i, aJ, aI});
                        }
                    }
                }
                std::vector<int> chainOrder;
                if (singleLinksOk) {
                    int startEnd = -1, deg1Cnt = 0, deg2Cnt = 0;
                    for (int i = 0; i < N_rings; ++i) {
                        if (adj[i].size() == 1) { deg1Cnt++; if (startEnd == -1) startEnd = i; }
                        else if (adj[i].size() == 2) deg2Cnt++;
                        else { deg1Cnt = -1; break; }
                    }
                    if (deg1Cnt == 2 && deg2Cnt == N_rings - 2 && startEnd != -1) {
                        int cur = startEnd, prev = -1;
                        while (cur != -1) {
                            chainOrder.push_back(cur);
                            int nxt = -1;
                            for (const auto &e : adj[cur]) if (e.otherRing != prev) { nxt = e.otherRing; break; }
                            prev = cur; cur = nxt;
                        }
                    }
                }
                if (static_cast<int>(chainOrder.size()) == N_rings) {
                    struct ChainScore {
                        std::vector<int> junctionLocs;
                        std::vector<std::pair<int, int>> subLocs;
                        QString name;
                        AtomLocantStrMap indLocMap;
                    };
                    auto betterSC = [](const ChainScore &a, const ChainScore &b) {
                        if (a.junctionLocs != b.junctionLocs) return a.junctionLocs < b.junctionLocs;
                        if (a.subLocs != b.subLocs) return a.subLocs < b.subLocs;
                        return a.name < b.name;
                    };
                    auto analyzeInDir = [&](const std::vector<int> &order) -> std::optional<ChainScore> {
                        std::vector<RingAssemblyAnalysis> analyses(N_rings);
                        for (int idx = 0; idx < N_rings; ++idx) {
                            int rIdx = order[idx];
                            int att1 = -1, lnk1 = -1, att2 = -1, lnk2 = -1;
                            if (idx > 0) {
                                int prevR = order[idx - 1];
                                for (const auto &e : adj[rIdx]) if (e.otherRing == prevR) { att1 = e.myAtom; lnk1 = e.otherAtom; }
                            }
                            if (idx + 1 < N_rings) {
                                int nextR = order[idx + 1];
                                for (const auto &e : adj[rIdx]) if (e.otherRing == nextR) {
                                    if (att1 == -1) { att1 = e.myAtom; lnk1 = e.otherAtom; }
                                    else { att2 = e.myAtom; lnk2 = e.otherAtom; }
                                }
                            }
                            analyses[idx] = computeRingAssemblyCandidates({g, allSSSRRings[rIdx], att1, lnk1, allSSSRRings,
                                                                          carbonSulfonamide, carbonSulfinamide, mol, att2, lnk2});
                            if (!analyses[idx].ok || analyses[idx].outErr) return std::nullopt;
                            if (analyses[idx].rType != analyses[0].rType) return std::nullopt;
                        }

                        std::vector<std::vector<RingAssemblyCandidate>> dedupCands(N_rings);
                        for (int idx = 0; idx < N_rings; ++idx) {
                            int rIdx = order[idx];
                            int leftAtt = -1, rightAtt = -1;
                            for (const auto &e : adj[rIdx]) {
                                if (idx > 0 && e.otherRing == order[idx - 1]) leftAtt = e.myAtom;
                                if (idx + 1 < N_rings && e.otherRing == order[idx + 1]) rightAtt = e.myAtom;
                            }
                            std::set<std::tuple<QString, int, int, std::vector<std::pair<QString, int>>>> seenSig;
                            for (const auto &c : analyses[idx].candidates) {
                                int lLoc = (leftAtt != -1 && c.locantOf.count(leftAtt)) ? c.locantOf.at(leftAtt) : 0;
                                int rLoc = (rightAtt != -1 && c.locantOf.count(rightAtt)) ? c.locantOf.at(rightAtt) : 0;
                                std::vector<std::pair<QString, int>> svec;
                                for (const auto &sub : c.substituents) svec.push_back({sub.name, sub.locant});
                                std::sort(svec.begin(), svec.end());
                                if (seenSig.insert({c.bareParentName, lLoc, rLoc, svec}).second) dedupCands[idx].push_back(c);
                            }
                        }

                        std::optional<ChainScore> bestChain;
                        std::vector<const RingAssemblyCandidate *> chosen(N_rings, nullptr);
                        std::function<void(int)> dfs = [&](int depth) {
                            if (depth == N_rings) {
                                std::vector<int> jLocs;
                                QStringList jPairs;
                                auto primesStr = [](int cnt) { return QString(cnt, '\''); };
                                for (int idx = 0; idx + 1 < N_rings; ++idx) {
                                    int rA = order[idx], rB = order[idx + 1];
                                    int atA = -1, atB = -1;
                                    for (const auto &e : adj[rA]) if (e.otherRing == rB) { atA = e.myAtom; atB = e.otherAtom; break; }
                                    int lA = chosen[idx]->locantOf.at(atA);
                                    int lB = chosen[idx + 1]->locantOf.at(atB);
                                    jLocs.push_back(lA);
                                    jLocs.push_back(lB);
                                    jPairs.append(QString("%1%2,%3%4").arg(lA).arg(primesStr(idx)).arg(lB).arg(primesStr(idx + 1)));
                                }
                                std::vector<std::pair<int, int>> sLocs;
                                std::map<QString, std::vector<std::pair<int, int>>> grouped;
                                for (int idx = 0; idx < N_rings; ++idx) {
                                    for (const auto &sub : chosen[idx]->substituents) {
                                        sLocs.push_back({sub.locant, idx});
                                        grouped[sub.name].push_back({sub.locant, idx});
                                    }
                                }
                                std::sort(sLocs.begin(), sLocs.end());
                                struct MPfx { QString k, txt; };
                                std::vector<MPfx> pgs;
                                for (auto &kv : grouped) {
                                    std::sort(kv.second.begin(), kv.second.end());
                                    QStringList ls;
                                    for (const auto &lp : kv.second) ls.append(QString::number(lp.first) + primesStr(lp.second));
                                    pgs.push_back({alphabetizationKey(kv.first).toLower(), joinLocantsAndSubstituent(ls, kv.first)});
                                }
                                std::sort(pgs.begin(), pgs.end(), [](const MPfx &x, const MPfx &y) { return x.k < y.k; });
                                QStringList pp; for (const auto &pg : pgs) pp.append(pg.txt);
                                QString subPfx = pp.join("-");

                                static const char *asmMults[] = {"", "", "bi", "ter", "quater", "quinque", "sexi"};
                                QString stemWord = (analyses[0].rType == RingType::BENZENE) ? "phenyl" : chosen[0]->bareParentName;
                                QString baseAsm = jPairs.join(":") + "-" + QString::fromLatin1(asmMults[N_rings]) + stemWord;
                                QString fullName = subPfx.isEmpty() ? baseAsm : (subPfx + "-" + baseAsm);

                                AtomLocantStrMap indLocMap;
                                for (int idx = 0; idx < N_rings; ++idx) {
                                    for (const auto &kv : chosen[idx]->locantOf) {
                                        if (kv.first >= 0 && kv.first < static_cast<int>(g.nodes.size()) && g.nodes[kv.first].indigoIdx >= 0) {
                                            indLocMap[g.nodes[kv.first].indigoIdx] = QString::number(kv.second) + primesStr(idx);
                                        }
                                    }
                                }
                                ChainScore sc{std::move(jLocs), std::move(sLocs), fullName, std::move(indLocMap)};
                                if (!bestChain || betterSC(sc, *bestChain)) bestChain = std::move(sc);
                                return;
                            }
                            for (const auto &cand : dedupCands[depth]) {
                                if (cand.bareParentName.isEmpty() || (depth > 0 && cand.bareParentName != chosen[0]->bareParentName)) continue;
                                chosen[depth] = &cand;
                                dfs(depth + 1);
                            }
                        };
                        dfs(0);
                        return bestChain;
                    };

                    std::vector<int> revOrder = chainOrder;
                    std::reverse(revOrder.begin(), revOrder.end());
                    auto fwdRes = analyzeInDir(chainOrder);
                    auto revRes = analyzeInDir(revOrder);
                    const ChainScore *win = nullptr;
                    if (fwdRes && revRes) {
                        win = betterSC(*fwdRes, *revRes) ? &(*fwdRes) : &(*revRes);
                    } else if (fwdRes) {
                        win = &(*fwdRes);
                    } else if (revRes) {
                        win = &(*revRes);
                    }
                    if (win) {
                        iupacCommitCapturedAtomLocants(mol, win->indLocMap);
                        return {true, win->name, "", NamingStatus::SystematicIupacName};
                    }
                }
            }
        }
        didMatch = false;
        return {};
    }(matched);
    if (matched) return outRes;
    return std::nullopt;
}

} // namespace iupac_core
