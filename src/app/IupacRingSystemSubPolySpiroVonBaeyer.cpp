#include "IupacCoreInternal.h"
#include "BondStereoPerception.h"
#include "FusedRingOrientation.h"
#include "FusedRingDirectionDetector.h"
#include "BareFusedHydrocarbonNamer.h"
#include "PeripheralNumbering.h"
#include "NameAssembly.h"
#include "IupacIsotopeNamer.h"
#include "IupacVonBaeyerNamer.h"
#include "IupacSpiroPeripheralNamer.h"
#include "IupacRingClassifier.h"
#include "IupacFusionNamer.h"
#include "IupacSpecialtyFunctionalNamer.h"
#include "RetainedRingMatcher.h"
#include "indigo.h"
#include <QRegularExpression>
#include <QStringList>
#include <algorithm>
#include <cctype>
#include <map>
#include <set>
#include <tuple>
#include <vector>

namespace iupac_core {

void iupacTryBuildPolyRingSub(const RingSystemAsSubQuery &q,
                              RingSystemSubWorkState &st,
                              bool allowHeteroatoms,
                              bool allowSingle6Aromatic) {
    const Graph &g = q.g;
    int mol = q.mol;
    const std::vector<std::set<int>> &allIndependentRings = q.allIndependentRings;
    const std::map<int, int> &indigoToGraphIdx = st.indigoToGraphIdx;
    int startRingIdx = st.startRingIdx;
    bool isRetainedCage = st.isRetainedCage;
    const std::set<int> &fullSystemNodes = st.fullSystemNodes;
    std::vector<RingSystemNameResult> &candidates = st.candidates;
        if (!candidates.empty() || isRetainedCage || startRingIdx == -1) return;
        std::set<int> polyRingIdx;
        std::vector<int> pQueue{startRingIdx};
        polyRingIdx.insert(startRingIdx);
        size_t pHead = 0;
        while (pHead < pQueue.size()) {
            int cur = pQueue[pHead++];
            const auto &curRing = allIndependentRings[cur];
            for (size_t j = 0; j < allIndependentRings.size(); ++j) {
                if (polyRingIdx.count(static_cast<int>(j))) continue;
                int shared = 0;
                for (int n : curRing) if (allIndependentRings[j].count(n)) shared++;
                if (shared >= 1) {
                    polyRingIdx.insert(static_cast<int>(j));
                    pQueue.push_back(static_cast<int>(j));
                }
            }
        }
        std::set<int> pUnion;
        for (int idx : polyRingIdx) {
            pUnion.insert(allIndependentRings[idx].begin(), allIndependentRings[idx].end());
        }
        if (pUnion != fullSystemNodes) return;

        std::vector<Graph> candGraphs = buildVonBaeyerCandidateGraphs(
            g, pUnion, allowHeteroatoms, allowSingle6Aromatic, mol, &indigoToGraphIdx, allowSingle6Aromatic || allowHeteroatoms);
        if (candGraphs.empty()) return;

        std::optional<std::vector<std::pair<int, int>>> bestDbLocs;
        std::vector<RingSystemNameResult> bestPhaseResults;
        for (const Graph &candG : candGraphs) {
            PolycyclicEvalResult evalRes = evaluatePolycyclicVonBaeyerSystem(candG, pUnion, {});
            if (!evalRes.valid || evalRes.bestCands.empty()) continue;

            std::vector<RingSystemNameResult> phaseResults;
            for (const auto &cand : evalRes.bestCands) {
                bool outRejected = false;
                QString baseStemName = buildPolycyclicBaseName(candG, pUnion, evalRes, cand, outRejected);
                if (!outRejected && !baseStemName.isEmpty()) {
                    std::map<int, QString> locMap;
                    for (const auto &kv : cand.locantOf) {
                        locMap[kv.first] = QString::number(kv.second);
                    }
                    phaseResults.push_back(RingSystemNameResult{true, "", baseStemName, locMap});
                }
            }
            if (phaseResults.empty()) continue;
            const auto &dbLocs = evalRes.bestCands[0].doubleBondLocants;
            if (!bestDbLocs || lessDoubleBondLocants(dbLocs, *bestDbLocs)) {
                bestDbLocs = dbLocs;
                bestPhaseResults = std::move(phaseResults);
            }
        }
        for (auto &r : bestPhaseResults) {
            candidates.push_back(std::move(r));
        }
}

void iupacPopulateSpiroAndVonBaeyerSubCands(const RingSystemAsSubQuery &q, RingSystemSubWorkState &st) {
    const Graph &g = q.g;
    int rootAtom = q.rootAtom;
    const std::vector<std::set<int>> &allIndependentRings = q.allIndependentRings;
    const std::set<int> &spiroSystemRingIdx = st.spiroSystemRingIdx;
    const std::set<int> &bicycloSystemRingIdx = st.bicycloSystemRingIdx;
    const std::set<int> &cageSystemRingIdx = st.cageSystemRingIdx;
    bool isRetainedCage = st.isRetainedCage;
    const std::set<int> &fullSystemNodes = st.fullSystemNodes;
    const std::vector<std::pair<int, QString>> &extraBranches = st.extraBranches;
    std::vector<RingSystemNameResult> &candidates = st.candidates;
    if (candidates.empty() && spiroSystemRingIdx.size() == 2) {
        // Try both ring orderings computeSpiroNumbering itself doesn't pick
        // between (it numbers starting in whichever ring is passed first) --
        // Step 2's own lowest-locant candidate selection below picks the
        // winner, same pattern every other mechanism here already relies on.
        // Only try the swapped order when the rings are the same size: for
        // unequal ring sizes Blue Book P-24.2.1 already fixes which ring
        // gets numbered first (the smaller one), so computeSpiroNumbering
        // itself -- not a second candidate here -- is the right place for
        // that rule; confirm this is actually true before relying on it if
        // a real unequal-ring-size substituent case ever needs it.
        auto sIt = spiroSystemRingIdx.begin();
        const std::set<int> &sRing1 = allIndependentRings[*sIt];
        const std::set<int> &sRing2 = allIndependentRings[*std::next(sIt)];
        std::set<int> spiroSubstituentBearing = {rootAtom};
        for (const auto &eb : extraBranches) spiroSubstituentBearing.insert(eb.first);

        auto trySpiroOrder = [&](const std::set<int> &rA, const std::set<int> &rB) {
            SpiroNumberingResult sr = computeSpiroNumbering(g, rA, rB, spiroSubstituentBearing, {rootAtom});
            if (sr.success) {
                candidates.push_back(RingSystemNameResult{true, "", sr.baseStemName, sr.locantMap});
            }
        };
        trySpiroOrder(sRing1, sRing2);
        if (sRing1.size() == sRing2.size()) {
            trySpiroOrder(sRing2, sRing1);
        }
    }
    if (candidates.empty() && spiroSystemRingIdx.size() >= 3 && spiroSystemRingIdx.size() <= 10) {
        const int K = static_cast<int>(spiroSystemRingIdx.size());
        std::vector<int> spRings(spiroSystemRingIdx.begin(), spiroSystemRingIdx.end());
        std::vector<std::vector<int>> spAdj(K);
        std::map<std::pair<int, int>, int> pairSpiroAtom;
        for (int i = 0; i < K; ++i) {
            for (int j = i + 1; j < K; ++j) {
                for (int n : allIndependentRings[spRings[i]]) {
                    if (allIndependentRings[spRings[j]].count(n)) {
                        spAdj[i].push_back(j);
                        spAdj[j].push_back(i);
                        pairSpiroAtom[{i, j}] = n;
                        pairSpiroAtom[{j, i}] = n;
                        break;
                    }
                }
            }
        }
        int startLocal = -1;
        for (int i = 0; i < K; ++i) {
            if (spAdj[i].size() == 1) { startLocal = i; break; }
        }
        std::vector<int> chainRingOrder, chainSpiroAtoms;
        if (startLocal != -1) {
            int prev = -1, curr = startLocal;
            while (curr != -1) {
                chainRingOrder.push_back(spRings[curr]);
                int next = -1;
                for (int nb : spAdj[curr]) if (nb != prev) { next = nb; break; }
                if (next != -1) chainSpiroAtoms.push_back(pairSpiroAtom[{curr, next}]);
                prev = curr;
                curr = next;
            }
        }
        bool validLinearSub = (static_cast<int>(chainRingOrder.size()) == K &&
                               static_cast<int>(chainSpiroAtoms.size()) == K - 1);
        if (validLinearSub) {
            for (int n : fullSystemNodes) {
                if (g.nodes[n].atomicNumber != 6 && hwSeniorityRank(g.nodes[n].atomicNumber) == 99) {
                    validLinearSub = false;
                    break;
                }
            }
        }
        if (validLinearSub) {
            for (const auto &gb : g.bonds) {
                if (fullSystemNodes.count(gb.u) && fullSystemNodes.count(gb.v) &&
                    gb.order != 1 && gb.order != 2 && gb.order != 3) {
                    validLinearSub = false;
                    break;
                }
            }
        }
        const int totalAtoms = static_cast<int>(fullSystemNodes.size());
        QString root = validLinearSub ? chainRoot(totalAtoms) : QString();
        if (validLinearSub && !root.isEmpty()) {
            auto buildBetweenSub = [&](const std::set<int> &ringSet, int startPivot, int endPivot) {
                std::vector<std::vector<int>> paths;
                for (int nei : g.nodes[startPivot].neighbors) {
                    if (!ringSet.count(nei)) continue;
                    std::vector<int> seg;
                    int prev = startPivot, cur = nei;
                    while (cur != endPivot && static_cast<int>(seg.size()) <= static_cast<int>(ringSet.size())) {
                        seg.push_back(cur);
                        int nxt = -1;
                        for (int nn : g.nodes[cur].neighbors) {
                            if (ringSet.count(nn) && nn != prev) { nxt = nn; break; }
                        }
                        if (nxt == -1) break;
                        prev = cur;
                        cur = nxt;
                    }
                    if (cur == endPivot) paths.push_back(std::move(seg));
                }
                return paths;
            };
            struct SubMonoSpiroCand {
                std::vector<int> descriptor;
                std::vector<int> heteroatomLocants;
                std::vector<int> heteroatomSeniorityLocants;
                std::vector<std::pair<int, int>> doubleBondLocants;
                std::vector<std::pair<int, int>> tripleBondLocants;
                std::map<int, int> locantOf;
            };
            std::vector<SubMonoSpiroCand> spCands;
            for (int rev = 0; rev < 2; ++rev) {
                std::vector<int> rOrd = chainRingOrder;
                std::vector<int> sAtoms = chainSpiroAtoms;
                if (rev == 1) {
                    std::reverse(rOrd.begin(), rOrd.end());
                    std::reverse(sAtoms.begin(), sAtoms.end());
                }
                auto term0Paths = buildBetweenSub(allIndependentRings[rOrd[0]], sAtoms[0], sAtoms[0]);
                auto termEndPaths = buildBetweenSub(allIndependentRings[rOrd[K - 1]], sAtoms[K - 2], sAtoms[K - 2]);
                if (term0Paths.size() != 2 || termEndPaths.size() != 2) continue;
                std::vector<std::vector<std::vector<int>>> midPaths(K - 2);
                bool midOk = true;
                for (int i = 1; i <= K - 2; ++i) {
                    midPaths[i - 1] = buildBetweenSub(allIndependentRings[rOrd[i]], sAtoms[i - 1], sAtoms[i]);
                    if (midPaths[i - 1].size() != 2) { midOk = false; break; }
                }
                if (!midOk) continue;
                const int totalMasks = 1 << K;
                for (int mask = 0; mask < totalMasks; ++mask) {
                    std::vector<int> walk;
                    std::vector<int> desc;
                    const int d0 = mask & 1;
                    for (int a : term0Paths[d0]) walk.push_back(a);
                    desc.push_back(static_cast<int>(term0Paths[d0].size()));
                    walk.push_back(sAtoms[0]);
                    for (int i = 1; i <= K - 2; ++i) {
                        const int ch = (mask >> i) & 1;
                        for (int a : midPaths[i - 1][ch]) walk.push_back(a);
                        desc.push_back(static_cast<int>(midPaths[i - 1][ch].size()));
                        walk.push_back(sAtoms[i]);
                    }
                    const int dEnd = (mask >> (K - 1)) & 1;
                    for (int a : termEndPaths[dEnd]) walk.push_back(a);
                    desc.push_back(static_cast<int>(termEndPaths[dEnd].size()));
                    for (int i = K - 2; i >= 1; --i) {
                        const int ch = 1 - ((mask >> i) & 1);
                        const auto &ret = midPaths[i - 1][ch];
                        for (int ri = static_cast<int>(ret.size()) - 1; ri >= 0; --ri) walk.push_back(ret[ri]);
                        desc.push_back(static_cast<int>(ret.size()));
                    }
                    if (static_cast<int>(walk.size()) != totalAtoms) continue;
                    SubMonoSpiroCand sc;
                    sc.descriptor = std::move(desc);
                    for (int i = 0; i < totalAtoms; ++i) sc.locantOf[walk[i]] = i + 1;
                    if (static_cast<int>(sc.locantOf.size()) != totalAtoms) continue;
                    std::map<int, std::vector<int>> locsByRank;
                    for (int n : fullSystemNodes) {
                        if (g.nodes[n].atomicNumber != 6) {
                            const int lv = sc.locantOf.at(n);
                            sc.heteroatomLocants.push_back(lv);
                            locsByRank[hwSeniorityRank(g.nodes[n].atomicNumber)].push_back(lv);
                        }
                    }
                    std::sort(sc.heteroatomLocants.begin(), sc.heteroatomLocants.end());
                    for (auto &kv : locsByRank) {
                        std::sort(kv.second.begin(), kv.second.end());
                        for (int l : kv.second) sc.heteroatomSeniorityLocants.push_back(l);
                    }
                    for (const auto &gb : g.bonds) {
                        if (fullSystemNodes.count(gb.u) && fullSystemNodes.count(gb.v) &&
                            (gb.order == 2 || gb.order == 3)) {
                            const int lu = sc.locantOf.at(gb.u);
                            const int lv = sc.locantOf.at(gb.v);
                            const auto edgePair = std::make_pair(std::min(lu, lv), std::max(lu, lv));
                            if (gb.order == 2) sc.doubleBondLocants.push_back(edgePair);
                            else sc.tripleBondLocants.push_back(edgePair);
                        }
                    }
                    std::sort(sc.doubleBondLocants.begin(), sc.doubleBondLocants.end());
                    std::sort(sc.tripleBondLocants.begin(), sc.tripleBondLocants.end());
                    spCands.push_back(std::move(sc));
                }
            }
            if (!spCands.empty()) {
                auto candLess = [rootAtom](const SubMonoSpiroCand &a, const SubMonoSpiroCand &b) {
                    if (a.descriptor != b.descriptor) return a.descriptor < b.descriptor;
                    if (a.heteroatomLocants != b.heteroatomLocants) return a.heteroatomLocants < b.heteroatomLocants;
                    if (a.heteroatomSeniorityLocants != b.heteroatomSeniorityLocants) {
                        return a.heteroatomSeniorityLocants < b.heteroatomSeniorityLocants;
                    }
                    const auto itRa = a.locantOf.find(rootAtom);
                    const auto itRb = b.locantOf.find(rootAtom);
                    if (itRa != a.locantOf.end() && itRb != b.locantOf.end() && itRa->second != itRb->second) {
                        return itRa->second < itRb->second;
                    }
                    auto aMult = a.doubleBondLocants;
                    aMult.insert(aMult.end(), a.tripleBondLocants.begin(), a.tripleBondLocants.end());
                    std::sort(aMult.begin(), aMult.end());
                    auto bMult = b.doubleBondLocants;
                    bMult.insert(bMult.end(), b.tripleBondLocants.begin(), b.tripleBondLocants.end());
                    std::sort(bMult.begin(), bMult.end());
                    if (aMult != bMult) {
                        return lessDoubleBondLocants(aMult, bMult);
                    }
                    if (a.doubleBondLocants != b.doubleBondLocants) {
                        return lessDoubleBondLocants(a.doubleBondLocants, b.doubleBondLocants);
                    }
                    if (a.tripleBondLocants != b.tripleBondLocants) {
                        return lessDoubleBondLocants(a.tripleBondLocants, b.tripleBondLocants);
                    }
                    return false;
                };
                auto bestIt = std::min_element(spCands.begin(), spCands.end(), candLess);
                for (const auto &sc : spCands) {
                    if (candLess(*bestIt, sc) || candLess(sc, *bestIt)) continue;
                    QStringList descParts;
                    for (int d : sc.descriptor) descParts.append(QString::number(d));
                    std::map<int, std::vector<int>> locantsByZ;
                    for (int n : fullSystemNodes) {
                        if (g.nodes[n].atomicNumber != 6) locantsByZ[g.nodes[n].atomicNumber].push_back(sc.locantOf.at(n));
                    }
                    QString heteroPrefix = buildSkeletalReplacementPrefix(locantsByZ, false);
                    auto fmtBond = [](const std::pair<int, int> &p) -> QString {
                        return (p.second - p.first == 1) ? QString::number(p.first)
                                                         : QString("%1(%2)").arg(p.first).arg(p.second);
                    };
                    QString rUse = root;
                    QString infix;
                    const auto &dbs = sc.doubleBondLocants;
                    const auto &tbs = sc.tripleBondLocants;
                    if (dbs.empty() && tbs.empty()) {
                        infix = QStringLiteral("ane");
                    } else if (!dbs.empty() && tbs.empty()) {
                        if (dbs.size() == 1) {
                            infix = QString("-%1-ene").arg(fmtBond(dbs[0]));
                        } else {
                            rUse += 'a';
                            QStringList ls;
                            for (const auto &p : dbs) ls.append(fmtBond(p));
                            infix = QString("-%1-%2ene").arg(ls.join(","), multiPrefix(static_cast<int>(dbs.size())));
                        }
                    } else if (dbs.empty()) {
                        if (tbs.size() == 1) {
                            infix = QString("-%1-yne").arg(fmtBond(tbs[0]));
                        } else {
                            rUse += 'a';
                            QStringList ls;
                            for (const auto &p : tbs) ls.append(fmtBond(p));
                            infix = QString("-%1-%2yne").arg(ls.join(","), multiPrefix(static_cast<int>(tbs.size())));
                        }
                    } else {
                        if (dbs.size() > 1) rUse += QLatin1Char('a');
                        QStringList ds, ts;
                        for (const auto &p : dbs) ds.append(fmtBond(p));
                        for (const auto &p : tbs) ts.append(fmtBond(p));
                        QString dPart = (dbs.size() > 1)
                            ? QString("%1-%2en").arg(ds.join(","), multiPrefix(static_cast<int>(dbs.size())))
                            : QString("%1-en").arg(ds[0]);
                        QString tPart = (tbs.size() > 1)
                            ? QString("%1-%2yne").arg(ts.join(","), multiPrefix(static_cast<int>(tbs.size())))
                            : QString("%1-yne").arg(ts[0]);
                        infix = QString("-%1-%2").arg(dPart, tPart);
                    }
                    QString baseStemName = heteroPrefix + multiPrefix(K - 1) + QString("spiro[%1]").arg(descParts.join(".")) + rUse + infix;
                    std::map<int, QString> locMap;
                    for (const auto &kv : sc.locantOf) locMap[kv.first] = QString::number(kv.second);
                    candidates.push_back(RingSystemNameResult{true, "", baseStemName, std::move(locMap)});
                }
            }
        }
    }
    if (candidates.empty() && bicycloSystemRingIdx.size() == 2) {
        auto bIt = bicycloSystemRingIdx.begin();
        const std::set<int> &bRing1 = allIndependentRings[*bIt];
        const std::set<int> &bRing2 = allIndependentRings[*std::next(bIt)];
        int sharedCount = 0;
        for (int n : bRing1) if (bRing2.count(n)) sharedCount++;

        std::set<int> bUnion = bRing1;
        bUnion.insert(bRing2.begin(), bRing2.end());

        bool validBicyclo = true;
        for (int n : bUnion) {
            if (g.nodes[n].atomicNumber != 6 && hwSeniorityRank(g.nodes[n].atomicNumber) == 99) {
                validBicyclo = false;
                break;
            }
        }
        if (validBicyclo) {
            for (const auto &gb : g.bonds) {
                if (bUnion.count(gb.u) && bUnion.count(gb.v)) {
                    if (gb.order == 4) { validBicyclo = false; break; }
                    if (sharedCount == 2 && gb.order != 1) { validBicyclo = false; break; }
                    if (gb.order != 1 && gb.order != 2 && gb.order != 3) { validBicyclo = false; break; }
                }
            }
        }

        if (validBicyclo && sharedCount >= 2) {
            BicyclicEvalResult evalRes = evaluateBicyclicSystem(g, bUnion, {});
            if (evalRes.valid) {
                for (const auto &cand : evalRes.bestCands) {
                    bool outRejected = false;
                    QString baseStemName = buildBicyclicBaseName(g, bUnion, evalRes, cand, outRejected);
                    if (!outRejected && !baseStemName.isEmpty()) {
                        std::map<int, QString> locMap;
                        for (const auto &kv : cand.locantOf) {
                            locMap[kv.first] = QString::number(kv.second);
                        }
                        candidates.push_back(RingSystemNameResult{true, "", baseStemName, locMap});
                    }
                }
            }
        }
    }

    if (isRetainedCage) {
        RetainedCageResult cageRes = evaluateRetainedCageSystem(g, fullSystemNodes, static_cast<int>(cageSystemRingIdx.size()));
        if (cageRes.valid) {
            for (const auto &mapping : cageRes.allMappings) {
                std::map<int, QString> locMap;
                for (size_t i = 0; i < cageRes.ringNodesVec.size(); ++i) {
                    locMap[cageRes.ringNodesVec[i]] = QString::number(mapping[i] + 1);
                }
                candidates.push_back(RingSystemNameResult{true, "", cageRes.baseName, locMap});
            }
        }
    }
    iupacTryBuildPolyRingSub(q, st, false, false);
}

} // namespace iupac_core
