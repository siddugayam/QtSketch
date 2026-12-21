#include "IupacCoreInternal.h"
#include "NameAssembly.h"
#include <algorithm>

namespace iupac_core {

QString iupacNameDivalentLinkerImpl(const DivalentLinkerQuery &q)
{
    const auto &g = q.g;
    int mol = q.mol;
    const auto &linkerNodes = q.linkerNodes;
    int e0 = q.e0;
    int e1 = q.e1;
    const auto &outsideForbidden = q.outsideForbidden;
    const auto &allSSSRRings = q.allSSSRRings;
    const auto &carbonSulfonamide = q.carbonSulfonamide;
    const auto &carbonSulfinamide = q.carbonSulfinamide;
    const auto &stereoByGraphId = q.stereoByGraphId;
    const auto &ensureStereoFn = q.ensureStereoFn;
    const auto &graphBondCIP = q.graphBondCIP;
    if (linkerNodes.empty() || !linkerNodes.count(e0) || !linkerNodes.count(e1)) return "";

    // Case A: Single bridging atom (with optional =O oxygens on S)
    if (e0 == e1) {
        int z = g.nodes[e0].atomicNumber;
        if (z == 8 && linkerNodes.size() == 1) return "oxy";
        if (z == 7 && linkerNodes.size() == 1) return "azanediyl";
        if (z == 16) {
            int dblO = 0;
            bool ok = true;
            for (size_t i = 0; i < g.nodes[e0].neighbors.size(); ++i) {
                int nn = g.nodes[e0].neighbors[i];
                if (!linkerNodes.count(nn)) continue;
                if (g.nodes[nn].atomicNumber == 8 && g.nodes[e0].bondOrders[i] == 2 && g.nodes[nn].neighbors.size() == 1) {
                    dblO++;
                } else {
                    ok = false; break;
                }
            }
            if (ok && static_cast<int>(linkerNodes.size()) == 1 + dblO) {
                if (dblO == 0) return "sulfanediyl";
                if (dblO == 1) return "sulfinyl";
                if (dblO == 2) return "sulfonyl";
            }
        }
        if (z == 6 && linkerNodes.size() == 1) return "methylene";
    }

    // Case B: Direct 2-atom heteroatom bridge (-N=N-, -S-S-)
    if (e0 != e1 && linkerNodes.size() == 2) {
        int z0 = g.nodes[e0].atomicNumber;
        int z1 = g.nodes[e1].atomicNumber;
        int bo = 0;
        for (size_t i = 0; i < g.nodes[e0].neighbors.size(); ++i) {
            if (g.nodes[e0].neighbors[i] == e1) { bo = g.nodes[e0].bondOrders[i]; break; }
        }
        if (z0 == 7 && z1 == 7 && bo == 2) {
            auto key = std::make_pair(std::min(e0, e1), std::max(e0, e1));
            auto it = graphBondCIP.find(key);
            if (it != graphBondCIP.end()) {
                return QString("(%1)-diazene-1,2-diyl").arg(it->second);
            }
            return "diazene-1,2-diyl";
        }
        if (z0 == 16 && z1 == 16 && bo == 1) {
            return "disulfanediyl";
        }
    }

    // Case C: Peel symmetric terminal single-bonded O / S / NH heteroatoms (or -CH2- directly attached to heteroatoms)
    if (e0 != e1 && g.nodes[e0].atomicNumber == g.nodes[e1].atomicNumber) {
        int z = g.nodes[e0].atomicNumber;
        if (z == 8 || z == 16 || z == 7 || z == 6) {
            auto singleInnerNeighbor = [&](int eNode) -> int {
                std::vector<int> ins;
                for (size_t i = 0; i < g.nodes[eNode].neighbors.size(); ++i) {
                    int nn = g.nodes[eNode].neighbors[i];
                    if (linkerNodes.count(nn) && g.nodes[eNode].bondOrders[i] == 1) ins.push_back(nn);
                }
                int nonLinkHeavy = 0;
                for (size_t i = 0; i < g.nodes[eNode].neighbors.size(); ++i) {
                    int nn = g.nodes[eNode].neighbors[i];
                    if (!linkerNodes.count(nn) && !outsideForbidden.count(nn) && g.nodes[nn].atomicNumber > 1) nonLinkHeavy++;
                }
                int outsideAttachments = 0;
                for (int nn : g.nodes[eNode].neighbors) {
                    if (outsideForbidden.count(nn)) outsideAttachments++;
                }
                if (nonLinkHeavy == 0 && outsideAttachments == 1 && ins.size() == 1 &&
                    static_cast<int>(g.nodes[eNode].neighbors.size()) <= 2) {
                    // Confirm total linkerNeighbors == 1 (no =O on S/N/C)
                    int allLink = 0;
                    for (int nn : g.nodes[eNode].neighbors) if (linkerNodes.count(nn)) allLink++;
                    if (allLink == 1) return ins[0];
                }
                return -1;
            };
            int in0 = singleInnerNeighbor(e0);
            int in1 = singleInnerNeighbor(e1);
            bool ch2ToHeteroOk = (z != 6) ||
                (in0 != -1 && in1 != -1 && g.nodes[in0].atomicNumber != 6 && g.nodes[in1].atomicNumber != 6);
            if (in0 != -1 && in1 != -1 && ch2ToHeteroOk) {
                std::set<int> innerNodes = linkerNodes;
                innerNodes.erase(e0);
                innerNodes.erase(e1);
                if (innerNodes.count(in0) && innerNodes.count(in1)) {
                    std::set<int> innerForbidden = outsideForbidden;
                    innerForbidden.insert(e0);
                    innerForbidden.insert(e1);
                    QString inner = iupacNameDivalentLinkerImpl(DivalentLinkerQuery{g, mol, innerNodes, in0, in1, innerForbidden, allSSSRRings, carbonSulfonamide, carbonSulfinamide, stereoByGraphId, ensureStereoFn, graphBondCIP});
                    if (!inner.isEmpty()) {
                        QString term = (z == 8) ? "oxy" : (z == 16 ? "sulfanediyl" : (z == 7 ? "azanediyl" : "methylene"));
                        if (inner.contains('(') || inner.contains('[') ||
                            inner.contains("oxa") || inner.contains("thia") || inner.contains("aza")) {
                            QString wrapped = (inner.contains('(') && !inner.contains('[')) ? QString("[%1]").arg(inner)
                                            : (inner.contains('[')) ? QString("{%1}").arg(inner)
                                            : QString("(%1)").arg(inner);
                            return QString("%1bis(%2)").arg(wrapped, term);
                        }
                        return QString("%1bis(%2)").arg(inner, term);
                    }
                }
            }
        }
    }

    // Case C2: Peel symmetric terminal diazene (-N=N-) bridges flanking an inner divalent linker.
    if (e0 != e1 && g.nodes[e0].atomicNumber == 7 && g.nodes[e1].atomicNumber == 7) {
        auto peelDiazene = [&](int eNode, int &outFarN, int &outInner, QString &outEZ) -> bool {
            int outCnt = 0, dblN = -1, heavyDeg = 0;
            for (size_t i = 0; i < g.nodes[eNode].neighbors.size(); ++i) {
                int nn = g.nodes[eNode].neighbors[i];
                if (g.nodes[nn].atomicNumber <= 1) continue;
                ++heavyDeg;
                if (outsideForbidden.count(nn)) {
                    if (g.nodes[eNode].bondOrders[i] != 1) return false;
                    ++outCnt;
                } else if (linkerNodes.count(nn) && g.nodes[nn].atomicNumber == 7 && g.nodes[eNode].bondOrders[i] == 2) {
                    dblN = nn;
                } else {
                    return false;
                }
            }
            if (heavyDeg != 2 || outCnt != 1 || dblN == -1) return false;
            int innerNb = -1, dblHeavyDeg = 0;
            for (size_t i = 0; i < g.nodes[dblN].neighbors.size(); ++i) {
                int nn = g.nodes[dblN].neighbors[i];
                if (g.nodes[nn].atomicNumber <= 1) continue;
                ++dblHeavyDeg;
                if (nn == eNode) continue;
                if (linkerNodes.count(nn) && g.nodes[dblN].bondOrders[i] == 1) innerNb = nn;
                else return false;
            }
            if (dblHeavyDeg != 2 || innerNb == -1) return false;
            auto gKey = std::make_pair(std::min(eNode, dblN), std::max(eNode, dblN));
            auto bit = graphBondCIP.find(gKey);
            outEZ = (bit != graphBondCIP.end()) ? QString(bit->second) : QString();
            outFarN = dblN;
            outInner = innerNb;
            return true;
        };
        int n0 = -1, in0 = -1, n1 = -1, in1 = -1;
        QString ez0, ez1;
        if (peelDiazene(e0, n0, in0, ez0) && peelDiazene(e1, n1, in1, ez1) &&
            n0 != n1 && n0 != e1 && n1 != e0 && ez0 == ez1) {
            std::set<int> innerNodes = linkerNodes;
            innerNodes.erase(e0); innerNodes.erase(n0);
            innerNodes.erase(e1); innerNodes.erase(n1);
            if (innerNodes.count(in0) && innerNodes.count(in1)) {
                std::set<int> innerForbidden = outsideForbidden;
                innerForbidden.insert(e0); innerForbidden.insert(n0);
                innerForbidden.insert(e1); innerForbidden.insert(n1);
                QString inner = iupacNameDivalentLinkerImpl(DivalentLinkerQuery{g, mol, innerNodes, in0, in1, innerForbidden, allSSSRRings, carbonSulfonamide, carbonSulfinamide, stereoByGraphId, ensureStereoFn, graphBondCIP});
                if (!inner.isEmpty()) {
                    QString diazToken = ez0.isEmpty() ? QStringLiteral("diazene-2,1-diyl")
                                                      : QString("(%1)-diazene-2,1-diyl").arg(ez0);
                    QString wrappedInner = inner;
                    if (!((inner.startsWith("(") && inner.endsWith(")")) ||
                          (inner.startsWith("[") && inner.endsWith("]")) ||
                          (inner.startsWith("{") && inner.endsWith("}")))) {
                        if (inner.contains('[')) wrappedInner = "{" + inner + "}";
                        else if (inner.contains('(')) wrappedInner = "[" + inner + "]";
                        else wrappedInner = "(" + inner + ")";
                    } else if (inner.contains('[') && !inner.startsWith('{')) {
                        wrappedInner = "{" + inner + "}";
                    }
                    QString diazWrap = diazToken.contains('(') ? ("[" + diazToken + "]") : ("(" + diazToken + ")");
                    return wrappedInner + "bis" + diazWrap;
                }
            }
        }
    }

    // Case C3: Symmetric biphenyl divalent linker ([1,1'-biphenyl]-4,4'-diyl or substituted).
    if (e0 != e1 && g.nodes[e0].atomicNumber == 6 && g.nodes[e1].atomicNumber == 6) {
        std::set<int> rA, rB;
        int rAIdx = -1, rBIdx = -1;
        for (int ri = 0; ri < static_cast<int>(allSSSRRings.size()); ++ri) {
            if (allSSSRRings[ri].count(e0)) { rA = allSSSRRings[ri]; rAIdx = ri; }
            if (allSSSRRings[ri].count(e1)) { rB = allSSSRRings[ri]; rBIdx = ri; }
        }
        auto isPlainAromBenzeneInLinker = [&](const std::set<int> &r) -> bool {
            if (r.size() != 6) return false;
            for (int n : r) {
                if (!linkerNodes.count(n) || g.nodes[n].atomicNumber != 6) return false;
            }
            for (const auto &gb : g.bonds) {
                if (r.count(gb.u) && r.count(gb.v) && gb.order != 4) return false;
            }
            return true;
        };
        if (rAIdx != -1 && rBIdx != -1 && rAIdx != rBIdx &&
            isPlainAromBenzeneInLinker(rA) && isPlainAromBenzeneInLinker(rB)) {
            bool disjointRings = true;
            for (int n : rA) if (rB.count(n)) { disjointRings = false; break; }
            bool noOtherRingsInLinker = true;
            for (int ri = 0; ri < static_cast<int>(allSSSRRings.size()); ++ri) {
                if (ri == rAIdx || ri == rBIdx) continue;
                for (int n : allSSSRRings[ri]) {
                    if (linkerNodes.count(n)) { noOtherRingsInLinker = false; break; }
                }
                if (!noOtherRingsInLinker) break;
            }
            if (disjointRings && noOtherRingsInLinker) {
                int cA = -1, cB = -1, interBonds = 0;
                for (int a : rA) {
                    for (size_t k = 0; k < g.nodes[a].neighbors.size(); ++k) {
                        int b = g.nodes[a].neighbors[k];
                        if (rB.count(b)) {
                            ++interBonds;
                            if (g.nodes[a].bondOrders[k] == 1) { cA = a; cB = b; }
                        }
                    }
                }
                if (interBonds == 1 && cA != -1 && cB != -1 && cA != e0 && cB != e1) {
                    auto bfsHalf = [&](int seed, int cutNode) -> std::set<int> {
                        std::set<int> vis{seed};
                        std::vector<int> q{seed};
                        for (size_t qi = 0; qi < q.size(); ++qi) {
                            for (int nb : g.nodes[q[qi]].neighbors) {
                                if (nb == cutNode || !linkerNodes.count(nb)) continue;
                                if (vis.insert(nb).second) q.push_back(nb);
                            }
                        }
                        return vis;
                    };
                    std::set<int> sideA = bfsHalf(cA, cB);
                    std::set<int> sideB = bfsHalf(cB, cA);
                    bool halvesOk = (sideA.size() == sideB.size() && sideA.size() + sideB.size() == linkerNodes.size());
                    if (halvesOk) {
                        for (int n : sideA) if (sideB.count(n)) { halvesOk = false; break; }
                    }
                    if (halvesOk) {
                        ChalcogenOxidationSets localChalc = classifyChalcogenOxidationStates(g);
                        auto evalBiphenylRing = [&](const std::set<int> &r, int cJoin, int cExit, int otherJoin,
                                                    int &outExitLoc, std::vector<std::pair<int, QString>> &outSubs) -> bool {
                            std::vector<int> cyc;
                            int cur = cJoin, prev = -1;
                            for (int step = 0; step < 6; ++step) {
                                cyc.push_back(cur);
                                int nxt = -1;
                                for (int nb : g.nodes[cur].neighbors) {
                                    if (r.count(nb) && nb != prev) { nxt = nb; break; }
                                }
                                if (nxt == -1) break;
                                prev = cur;
                                cur = nxt;
                            }
                            if (cyc.size() != 6) return false;
                            struct RCand {
                                int exitLoc;
                                std::vector<int> subLocs;
                                std::vector<std::pair<int, QString>> subs;
                            };
                            std::vector<RCand> cands;
                            for (int dir = 0; dir < 2; ++dir) {
                                RCand rc{0, {}, {}};
                                bool ok = true;
                                for (int step = 0; step < 6 && ok; ++step) {
                                    int idx = (dir == 0) ? step : ((6 - step) % 6);
                                    int v = cyc[idx];
                                    int loc = step + 1;
                                    if (v == cExit) rc.exitLoc = loc;
                                    for (int nb : g.nodes[v].neighbors) {
                                        if (r.count(nb) || nb == otherJoin || outsideForbidden.count(nb) || g.nodes[nb].atomicNumber <= 1) continue;
                                        std::set<int> forb = outsideForbidden;
                                        forb.insert(r.begin(), r.end());
                                        forb.insert(otherJoin);
                                        bool subErr = false;
                                        std::set<int> hS;
                                        std::set<std::pair<int, int>> hB;
                                        SubstituentContext rCtx{
                                            g, mol, allSSSRRings, localChalc, carbonSulfonamide, carbonSulfinamide,
                                            stereoByGraphId, ensureStereoFn, &hS, &graphBondCIP, &hB, nullptr, &subErr, false
                                        };
                                        QString sNm = nameSubstituentSubtree(nb, v, forb, rCtx);
                                        if (subErr || sNm.isEmpty()) { ok = false; break; }
                                        rc.subLocs.push_back(loc);
                                        rc.subs.push_back({loc, sNm});
                                    }
                                }
                                if (!ok || rc.exitLoc <= 0) continue;
                                std::sort(rc.subLocs.begin(), rc.subLocs.end());
                                std::sort(rc.subs.begin(), rc.subs.end());
                                cands.push_back(std::move(rc));
                            }
                            if (cands.empty()) return false;
                            auto citKey = [](const std::vector<std::pair<int, QString>> &subs) {
                                std::map<QString, std::vector<int>> byKey;
                                for (const auto &p : subs) byKey[alphabetizationKey(p.second).toLower()].push_back(p.first);
                                return byKey;
                            };
                            auto bestC = std::min_element(cands.begin(), cands.end(), [&](const RCand &a, const RCand &b) {
                                if (a.exitLoc != b.exitLoc) return a.exitLoc < b.exitLoc;
                                if (a.subLocs != b.subLocs) return a.subLocs < b.subLocs;
                                const auto ka = citKey(a.subs), kb = citKey(b.subs);
                                if (ka != kb) return ka < kb;
                                return a.subs < b.subs;
                            });
                            outExitLoc = bestC->exitLoc;
                            outSubs = bestC->subs;
                            return true;
                        };
                        int exitA = 0, exitB = 0;
                        std::vector<std::pair<int, QString>> subsA, subsB;
                        if (evalBiphenylRing(rA, cA, e0, cB, exitA, subsA) &&
                            evalBiphenylRing(rB, cB, e1, cA, exitB, subsB) &&
                            exitA == exitB && subsA == subsB) {
                            QString core = QString("[1,1'-biphenyl]-%1,%1'-diyl").arg(exitA);
                            if (subsA.empty()) return core;
                            std::map<QString, std::vector<int>> subLocs;
                            for (const auto &pr : subsA) subLocs[pr.second].push_back(pr.first);
                            struct BPG { QString key, str; };
                            std::vector<BPG> bpgs;
                            for (auto &kv : subLocs) {
                                std::sort(kv.second.begin(), kv.second.end());
                                QStringList ls;
                                for (int l : kv.second) {
                                    ls << QString::number(l) << (QString::number(l) + "'");
                                }
                                QString p = ls.join(",") + "-" + formatMultipliedComplexOrSimpleSubstituent(ls.size(), kv.first);
                                bpgs.push_back({alphabetizationKey(kv.first).toLower(), p});
                            }
                            std::sort(bpgs.begin(), bpgs.end(), [](const BPG &a, const BPG &b) { return a.key < b.key; });
                            QStringList ps;
                            for (const auto &bp : bpgs) ps << bp.str;
                            return ps.join("-") + "-" + core;
                        }
                    }
                }
            }
        }
    }


    return iupacNameDivalentLinkerCaseD(q);
}

} // namespace iupac_core
