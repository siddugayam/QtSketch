#include "IupacCoreInternal.h"
#include "IupacRingClassifier.h"
#include "IupacVonBaeyerNamer.h"
#include "NameAssembly.h"
#include <algorithm>

namespace iupac_core {

QString formatOxySubstituentPrefix(QString alkylName) {
    if (alkylName.isEmpty()) return "";
    if (alkylName.startsWith("(") && alkylName.endsWith(")")) {
        QString inner = alkylName.mid(1, alkylName.length() - 2);
        if (inner.endsWith("phenyl")) {
            inner.chop(2);
            return "(" + inner + "oxy)";
        }
        return alkylName + "oxy";
    }
    if (alkylName == "methyl" || alkylName == "ethyl" || alkylName == "propyl" || alkylName == "butyl" || alkylName == "phenyl") {
        alkylName.chop(2);
        return alkylName + "oxy";
    }
    if (alkylName.endsWith("yl") && !alkylName.contains('(') && !alkylName.contains('[') &&
        !std::any_of(alkylName.begin(), alkylName.end(), [](QChar c) { return c.isDigit(); })) {
        return alkylName + "oxy";
    }
    return "(" + alkylName + ")oxy";
}

int graphBondOrder(const Graph &g, int u, int v) {
    for (size_t k = 0; k < g.nodes[u].neighbors.size(); ++k) {
        if (g.nodes[u].neighbors[k] == v) return g.nodes[u].bondOrders[k];
    }
    return 0;
}

bool convertAttachPrefixByBondOrder(QString &nameStr, int bondOrder) {
    if (bondOrder == 1) return true;
    if (bondOrder == 2) {
        if (nameStr.endsWith("yl)") || nameStr.endsWith("yl]") || nameStr.endsWith("yl}")) {
            QChar closeCh = nameStr.back();
            nameStr.chop(3);
            nameStr += "ylidene";
            nameStr += closeCh;
            return true;
        }
        if (nameStr.endsWith("yl")) {
            nameStr.chop(2);
            nameStr += "ylidene";
            return true;
        }
    }
    return false;
}

QString iupacNameEsterOAlkylGroupImpl(const EsterOAlkylQuery &q)
{
    const auto &g = q.g;
    int ar = q.ar;
    int sO = q.sO;
    const auto &allSSSRRings = q.allSSSRRings;
    const auto &forbiddenNodes = q.forbiddenNodes;
    const auto &indigoToGraphIdx = q.indigoToGraphIdx;
    int mol = q.mol;
    const auto &stereoByGraphId = q.stereoByGraphId;
    std::set<int> *handledBranchStereoIds = q.handledBranchStereoIds;
    const auto &branchBondStereo = q.branchBondStereo;
    std::set<std::pair<int, int>> *handledBranchBonds = q.handledBranchBonds;
    if (isPlainBenzeneRing(mol, g, indigoToGraphIdx, ar, sO)) {
        return QStringLiteral("phenyl");
    }
    ScopedSubordinateAmineTiebreak tiebreakGuard(true);
    QString an = iupacNameBranchGraph(BranchGraphQuery{g, ar, sO, allSSSRRings, forbiddenNodes, stereoByGraphId, handledBranchStereoIds, mol, branchBondStereo, handledBranchBonds});
    if (!an.isEmpty()) {
        return iupacSpliceAcyclicBranchStereoImpl(SpliceBranchStereoQuery{an, g, ar, sO, allSSSRRings, stereoByGraphId, handledBranchStereoIds, branchBondStereo, handledBranchBonds});
    }
    ChalcogenOxidationSets chalc = classifyChalcogenOxidationStates(g);
    std::map<int, int> cSulf, cSulfin;
    populateCarbonSulfonamides(g, cSulf, cSulfin, allSSSRRings);
    std::set<int> subForbid = forbiddenNodes;
    subForbid.insert(sO);
    std::function<void()> noEnsure;
    SubstituentContext ctx{
        g, mol, allSSSRRings, chalc, cSulf, cSulfin,
        stereoByGraphId, noEnsure, handledBranchStereoIds,
        branchBondStereo.empty() ? nullptr : &branchBondStereo, handledBranchBonds,
        nullptr, nullptr, false
    };
    return nameSubstituentSubtree(ar, sO, subForbid, ctx);
}

QString iupacNameMonocyclicRingAsDivalentSubstituentImpl(const DivalentRingSubQuery &q) {
    const auto &g = q.g;
    const auto &ringNodes = q.ringNodes;
    int attach1 = q.attach1;
    int link1 = q.link1;
    int attach2 = q.attach2;
    int link2 = q.link2;
    const auto &allIndependentRings = q.allIndependentRings;
    const auto &stereoByGraphId = q.stereoByGraphId;
    std::set<int> *handledBranchStereoIds = q.handledBranchStereoIds;
    const auto &carbonSulfonamide = q.carbonSulfonamide;
    const auto &carbonSulfinamide = q.carbonSulfinamide;
    int mol = q.mol;
    const auto &branchBondStereo = q.branchBondStereo;
    std::set<std::pair<int, int>> *handledBranchBonds = q.handledBranchBonds;
    if (ringNodes.empty() || !ringNodes.count(attach1) || !ringNodes.count(attach2) ||
        (attach1 == attach2 && link1 == link2)) return "";
    int ringSize = static_cast<int>(ringNodes.size());
    if (ringSize < 3 || ringSize > 10) return "";

    std::vector<int> ringCycle;
    int cur = *ringNodes.begin(), prev = -1;
    for (int step = 0; step < ringSize; ++step) {
        ringCycle.push_back(cur);
        int nxt = -1;
        for (int nei : g.nodes[cur].neighbors) {
            if (ringNodes.count(nei) && nei != prev) { nxt = nei; break; }
        }
        if (nxt == -1) break;
        prev = cur;
        cur = nxt;
    }
    if (static_cast<int>(ringCycle.size()) != ringSize) return "";
    for (int n : ringNodes) {
        int deg = 0;
        for (int nei : g.nodes[n].neighbors) if (ringNodes.count(nei)) ++deg;
        if (deg != 2) return "";
    }

    std::vector<int> ringHeteroNodes;
    for (int n : ringNodes) if (g.nodes[n].atomicNumber != 6) ringHeteroNodes.push_back(n);
    RingType rType;
    QString parentNameRoot, classErr;
    std::vector<int> subHydroNodes;
    if (!ringHeteroNodes.empty()) {
        MonocyclicHeteroOptions mhOpts;
        mhOpts.allowSaturated = true;
        mhOpts.outHydroNodes = &subHydroNodes;
        if (!classifyMonocyclicHeteroRing(g, ringHeteroNodes, ringSize, ringCycle, rType, parentNameRoot, classErr, mhOpts)) {
            return "";
        }
    } else {
        bool allArom = true, allSingle = true, hasDouble = false, hasTriple = false;
        for (const auto &gb : g.bonds) {
            if (ringNodes.count(gb.u) && ringNodes.count(gb.v)) {
                if (gb.order != 4) allArom = false;
                if (gb.order != 1) allSingle = false;
                if (gb.order == 2) hasDouble = true;
                if (gb.order == 3) hasTriple = true;
            }
        }
        if (hasTriple) return "";
        if (ringSize == 6 && (allArom || (!allSingle && !hasDouble))) {
            rType = RingType::BENZENE; parentNameRoot = "benzene";
        } else if (allSingle) {
            rType = RingType::CYCLOALKANE; parentNameRoot = "cyclo" + chainRoot(ringSize) + "ane";
        } else {
            return "";
        }
    }

    std::vector<std::vector<int>> ringCandidates;
    if (ringHeteroNodes.size() == 1) {
        int hIdx = -1;
        for (int i = 0; i < ringSize; ++i) if (ringCycle[i] == ringHeteroNodes[0]) { hIdx = i; break; }
        std::vector<int> fwd(ringSize), bwd(ringSize);
        for (int i = 0; i < ringSize; ++i) {
            fwd[i] = ringCycle[(hIdx + i) % ringSize];
            bwd[i] = ringCycle[(hIdx - i + ringSize) % ringSize];
        }
        ringCandidates.push_back(fwd);
        ringCandidates.push_back(bwd);
    } else if (ringHeteroNodes.size() == 2) {
        int n1 = ringHeteroNodes[0], n2 = ringHeteroNodes[1];
        int i1 = -1, i2 = -1;
        for (int i = 0; i < ringSize; ++i) {
            if (ringCycle[i] == n1) i1 = i;
            if (ringCycle[i] == n2) i2 = i;
        }
        int dist = std::abs(i1 - i2);
        int sep = std::min(dist, ringSize - dist);
        std::vector<int> seeds = (g.nodes[n1].atomicNumber == g.nodes[n2].atomicNumber)
            ? std::vector<int>{n1, n2}
            : std::vector<int>{(hwSeniorityRank(g.nodes[n1].atomicNumber) < hwSeniorityRank(g.nodes[n2].atomicNumber)) ? n1 : n2};
        for (int s : seeds) {
            int other = (s == n1) ? n2 : n1;
            int idx = (s == n1) ? i1 : i2;
            std::vector<int> fwd(ringSize), bwd(ringSize);
            for (int i = 0; i < ringSize; ++i) {
                fwd[i] = ringCycle[(idx + i) % ringSize];
                bwd[i] = ringCycle[(idx - i + ringSize) % ringSize];
            }
            if (fwd[sep] == other) ringCandidates.push_back(fwd);
            if (bwd[sep] == other) ringCandidates.push_back(bwd);
        }
    } else if (rType == RingType::GENERAL_HETEROCYCLE) {
        int minRank = 99;
        for (int n : ringHeteroNodes) minRank = std::min(minRank, hwSeniorityRank(g.nodes[n].atomicNumber));
        for (int st = 0; st < ringSize; ++st) {
            if (hwSeniorityRank(g.nodes[ringCycle[st]].atomicNumber) != minRank) continue;
            std::vector<int> fwd(ringSize), bwd(ringSize);
            for (int i = 0; i < ringSize; ++i) {
                fwd[i] = ringCycle[(st + i) % ringSize];
                bwd[i] = ringCycle[(st - i + ringSize) % ringSize];
            }
            ringCandidates.push_back(fwd);
            ringCandidates.push_back(bwd);
        }
    } else {
        for (int st = 0; st < ringSize; ++st) {
            std::vector<int> fwd(ringSize), bwd(ringSize);
            for (int i = 0; i < ringSize; ++i) {
                fwd[i] = ringCycle[(st + i) % ringSize];
                bwd[i] = ringCycle[(st - i + ringSize) % ringSize];
            }
            ringCandidates.push_back(fwd);
            ringCandidates.push_back(bwd);
        }
    }
    if (ringCandidates.empty()) return "";

    bool ringFullySaturated = true;
    for (const auto &gb : g.bonds) {
        if (ringNodes.count(gb.u) && ringNodes.count(gb.v) && gb.order != 1) { ringFullySaturated = false; break; }
    }
    ChalcogenOxidationSets chalc = classifyChalcogenOxidationStates(g);
    std::map<int, int> localSulf = carbonSulfonamide, localSulfin = carbonSulfinamide;
    if (localSulf.empty() && localSulfin.empty()) populateCarbonSulfonamides(g, localSulf, localSulfin, allIndependentRings);

    struct DivScore {
        std::vector<int> heteroLocs;
        std::vector<std::vector<int>> heteroLocsByRank;
        std::pair<int, int> attachLocs;
        int indicatedH = 0;
        std::vector<int> hydroLocants;
        std::vector<int> sortedSubLocants;
        std::vector<std::pair<QString, int>> namedSubstituents;
        std::set<int> handledStereo;
        std::set<std::pair<int, int>> handledBonds;
        QString hwNameRoot;
        std::vector<int> ringChain;
    };
    struct CachedDivSub {
        QString name;
        std::set<int> stereoIds;
        std::set<std::pair<int, int>> bondIds;
        bool err = false;
    };
    std::map<std::pair<int, int>, CachedDivSub> subCache;
    std::vector<DivScore> validScores;

    for (const auto &cand : ringCandidates) {
        std::map<int, int> locMap;
        for (int i = 0; i < ringSize; ++i) locMap[cand[i]] = i + 1;
        DivScore ds;
        std::map<int, std::vector<int>> byRank;
        for (int i = 0; i < ringSize; ++i) {
            int z = g.nodes[cand[i]].atomicNumber;
            if (z != 6) {
                ds.heteroLocs.push_back(i + 1);
                byRank[hwSeniorityRank(z)].push_back(i + 1);
            }
        }
        for (auto &rk : byRank) ds.heteroLocsByRank.push_back(std::move(rk.second));
        int l1 = locMap[attach1], l2 = locMap[attach2];
        ds.attachLocs = {std::min(l1, l2), std::max(l1, l2)};
        for (int hn : subHydroNodes) {
            if (locMap.count(hn)) ds.hydroLocants.push_back(locMap[hn]);
        }
        std::sort(ds.hydroLocants.begin(), ds.hydroLocants.end());
        if ((rType == RingType::PYRAN || rType == RingType::THIOPYRAN) &&
            (ds.hydroLocants.size() == 1 || ds.hydroLocants.size() == 3)) {
            for (int l : ds.hydroLocants) if (l == 2 || l == 4 || l == 6) { ds.indicatedH = l; break; }
        }
        if (rType == RingType::GENERAL_HETEROCYCLE) {
            QString bareName = buildGeneralHeterocycleName(g, cand, ringSize, ringFullySaturated);
            if (ringFullySaturated && ringHeteroNodes.size() == 1 && bareName.startsWith("1-")) bareName = bareName.mid(2);
            if (!ringFullySaturated) {
                std::vector<int> ihLocs = findIndicatedHydrogenLocants(g, cand);
                if (!ihLocs.empty()) {
                    QStringList hp;
                    for (int l : ihLocs) hp.append(QString("%1H").arg(l));
                    bareName = hp.join(",") + "-" + bareName;
                }
            }
            ds.hwNameRoot = bareName;
        }
        bool okCand = true;
        for (int i = 0; i < ringSize; ++i) {
            int rNode = cand[i], loc = i + 1;
            for (int nei : g.nodes[rNode].neighbors) {
                if (ringNodes.count(nei) || g.nodes[nei].atomicNumber == 1) continue;
                if ((rNode == attach1 && nei == link1) || (rNode == attach2 && nei == link2)) continue;
                std::pair<int, int> ek{rNode, nei};
                auto cit = subCache.find(ek);
                if (cit == subCache.end()) {
                    CachedDivSub entry;
                    std::set<int> forb = ringNodes;
                    forb.insert(link1);
                    forb.insert(link2);
                    std::function<void()> noEnsure;
                    SubstituentContext rCtx{
                        g, mol, allIndependentRings, chalc, localSulf, localSulfin,
                        stereoByGraphId, noEnsure, &entry.stereoIds,
                        &branchBondStereo, &entry.bondIds, &ringNodes, &entry.err, false
                    };
                    entry.name = nameSubstituentSubtree(nei, rNode, forb, rCtx);
                    cit = subCache.emplace(ek, std::move(entry)).first;
                }
                if (cit->second.err || cit->second.name.isEmpty()) { okCand = false; break; }
                ds.sortedSubLocants.push_back(loc);
                ds.namedSubstituents.push_back({cit->second.name, loc});
                ds.handledStereo.insert(cit->second.stereoIds.begin(), cit->second.stereoIds.end());
                ds.handledBonds.insert(cit->second.bondIds.begin(), cit->second.bondIds.end());
            }
            if (!okCand) break;
        }
        if (okCand) {
            std::sort(ds.sortedSubLocants.begin(), ds.sortedSubLocants.end());
            ds.ringChain = cand;
            validScores.push_back(std::move(ds));
        }
    }
    if (validScores.empty()) return "";

    auto bestIt = std::min_element(validScores.begin(), validScores.end(),
        [&stereoByGraphId](const DivScore &a, const DivScore &b) {
            if (a.heteroLocs != b.heteroLocs) return a.heteroLocs < b.heteroLocs;
            if (a.heteroLocsByRank != b.heteroLocsByRank) return a.heteroLocsByRank < b.heteroLocsByRank;
            if (a.attachLocs != b.attachLocs) return a.attachLocs < b.attachLocs;
            if (a.indicatedH != b.indicatedH) return a.indicatedH < b.indicatedH;
            if (a.hydroLocants != b.hydroLocants) return a.hydroLocants < b.hydroLocants;
            if (a.sortedSubLocants != b.sortedSubLocants) return a.sortedSubLocants < b.sortedSubLocants;
            if (!a.namedSubstituents.empty() && !b.namedSubstituents.empty()) {
                auto firstAlpha = [](const std::vector<std::pair<QString, int>> &ns) {
                    return std::min_element(ns.begin(), ns.end(), [](const auto &x, const auto &y) {
                        return alphabetizationKey(x.first).toLower() < alphabetizationKey(y.first).toLower();
                    })->first;
                };
                QString ak = firstAlpha(a.namedSubstituents);
                auto minFor = [&](const std::vector<std::pair<QString, int>> &ns) {
                    int m = INT_MAX;
                    for (const auto &p : ns) if (p.first == ak) m = std::min(m, p.second);
                    return m;
                };
                int al = minFor(a.namedSubstituents), bl = minFor(b.namedSubstituents);
                if (al != bl) return al < bl;
            }
            if (!stereoByGraphId.empty()) {
                const auto aSt = buildAtomListStereoKey(a.ringChain, stereoByGraphId);
                const auto bSt = buildAtomListStereoKey(b.ringChain, stereoByGraphId);
                if (aSt != bSt) return aSt < bSt;
            }
            return false;
        });
    const DivScore &best = *bestIt;
    if (handledBranchStereoIds) handledBranchStereoIds->insert(best.handledStereo.begin(), best.handledStereo.end());
    if (handledBranchBonds) handledBranchBonds->insert(best.handledBonds.begin(), best.handledBonds.end());

    std::map<QString, std::vector<int>> prefixLocs;
    for (const auto &ns : best.namedSubstituents) prefixLocs[ns.first].push_back(ns.second);
    struct PG { QString key, str; };
    std::vector<PG> pGroups;
    for (auto &kv : prefixLocs) {
        std::sort(kv.second.begin(), kv.second.end());
        QStringList ls;
        for (int l : kv.second) ls.append(QString::number(l));
        const QString &raw = kv.first;
        const bool startsMulti = raw.startsWith("bis(") || raw.startsWith("tris(") ||
                                 raw.startsWith("di") || raw.startsWith("tri") ||
                                 raw.startsWith("tetra") || raw.startsWith("penta") ||
                                 raw.startsWith("hexa") || raw.startsWith("hepta") ||
                                 raw.startsWith("octa") || raw.startsWith("nona") ||
                                 raw.startsWith("deca");
        QString pStr;
        if (kv.second.size() > 1) {
            const int cnt = static_cast<int>(kv.second.size());
            const bool hasComplexSyntax = raw.contains('-') || raw.contains('(') ||
                                          raw.contains('[') || raw.contains('{') ||
                                          std::any_of(raw.begin(), raw.end(), [](QChar c) { return c.isDigit(); });
            if (startsMulti || hasComplexSyntax) {
                QString mult = multiPrefix(cnt);
                if (cnt == 2) mult = "bis";
                else if (cnt == 3) mult = "tris";
                else if (!mult.isEmpty()) mult += "kis";
                QString enc = raw;
                if (!isEntirelyBracketEnclosed(raw)) {
                    if (raw.contains('[')) enc = "{" + raw + "}";
                    else if (raw.contains('(')) enc = "[" + raw + "]";
                    else enc = "(" + raw + ")";
                }
                pStr = ls.join(",") + "-" + mult + enc;
            } else {
                pStr = ls.join(",") + "-" + multiPrefix(cnt) + raw;
            }
        } else {
            QString wrapped = raw;
            if (!startsMulti && !isEntirelyBracketEnclosed(wrapped)) {
                if (wrapped.contains('{')) wrapped = "{" + wrapped + "}";
                else if (wrapped.contains('[') || wrapped.contains('(')) wrapped = "[" + wrapped + "]";
            }
            pStr = ls.join(",") + "-" + wrapped;
        }
        pGroups.push_back({alphabetizationKey(raw).toLower(), pStr});
    }
    std::sort(pGroups.begin(), pGroups.end(), [](const PG &a, const PG &b) { return a.key < b.key; });
    QStringList pList;
    for (const auto &pg : pGroups) pList.append(pg.str);
    QString prefixPart = pList.join("-");

    if (!stereoByGraphId.empty()) {
        std::vector<std::pair<int, QChar>> locStereo;
        for (size_t i = 0; i < best.ringChain.size(); ++i) {
            auto it = stereoByGraphId.find(best.ringChain[i]);
            if (it != stereoByGraphId.end()) {
                locStereo.push_back({static_cast<int>(i + 1), it->second});
                if (handledBranchStereoIds) handledBranchStereoIds->insert(best.ringChain[i]);
            }
        }
        if (!locStereo.empty()) {
            std::sort(locStereo.begin(), locStereo.end(), [](const auto &a, const auto &b) { return a.first < b.first; });
            QStringList sp;
            for (const auto &p : locStereo) sp.append(QString("%1%2").arg(p.first).arg(p.second));
            prefixPart = QString("(%1)-").arg(sp.join(",")) + prefixPart;
        }
    }

    QString stem = (rType == RingType::GENERAL_HETEROCYCLE) ? best.hwNameRoot : parentNameRoot;
    if (!subHydroNodes.empty()) {
        std::map<int, int> bLocMap;
        for (size_t i = 0; i < best.ringChain.size(); ++i) bLocMap[best.ringChain[i]] = static_cast<int>(i + 1);
        QString hErr;
        if ((rType == RingType::PYRAN || rType == RingType::THIOPYRAN) &&
            (subHydroNodes.size() == 1 || subHydroNodes.size() == 3)) {
            QString dhp = formatDihydroPyranIndicatedStem(subHydroNodes, bLocMap, stem, hErr);
            if (dhp.isEmpty()) return "";
            stem = dhp;
        } else {
            QString hp = formatMonocyclicHydroPrefix(subHydroNodes, bLocMap, ringSize, stem, hErr);
            if (hp.isEmpty()) return "";
            stem = hp + stem;
        }
    }
    if (!prefixPart.isEmpty() && !prefixPart.endsWith('-') && !stem.isEmpty() && stem[0].isDigit()) prefixPart += "-";
    return prefixPart + stem + QString("-%1,%2-diyl").arg(best.attachLocs.first).arg(best.attachLocs.second);
}

} // namespace iupac_core
