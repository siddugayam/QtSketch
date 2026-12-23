#include "IupacSection4Namer.h"
#include "NameAssembly.h"
#include <QStringList>
#include <algorithm>
#include <map>
#include <set>
#include <vector>

namespace {

bool tryNameSimpleAcyclicThiourea(const Section4Env &env, IupacResult &outRes) {
    const Graph &g = env.g;
    int thioureaC = -1, n1 = -1, n2 = -1, candCnt = 0;
    for (size_t i = 0; i < g.nodes.size(); ++i) {
        if (g.nodes[i].atomicNumber != 6) continue;
        int dblS = -1;
        std::vector<int> sglN;
        bool otherJunk = false;
        for (size_t j = 0; j < g.nodes[i].neighbors.size(); ++j) {
            const int nei = g.nodes[i].neighbors[j];
            const int bo = g.nodes[i].bondOrders[j];
            const int nz = g.nodes[nei].atomicNumber;
            if (nz == 16 && bo == 2) dblS = nei;
            else if (nz == 7 && bo == 1) sglN.push_back(nei);
            else otherJunk = true;
        }
        if (!otherJunk && dblS != -1 && sglN.size() == 2) {
            candCnt++;
            if (thioureaC == -1) {
                thioureaC = static_cast<int>(i);
                n1 = sglN[0];
                n2 = sglN[1];
            }
        }
    }
    if (candCnt != 1 || thioureaC == -1) return false;

    for (size_t i = 0; i < g.nodes.size(); ++i) {
        if (static_cast<int>(i) == thioureaC || g.nodes[i].atomicNumber != 6) continue;
        for (size_t j = 0; j < g.nodes[i].neighbors.size(); ++j) {
            const int nz = g.nodes[g.nodes[i].neighbors[j]].atomicNumber;
            const int bo = g.nodes[i].bondOrders[j];
            if ((nz == 8 || nz == 16) && bo == 2) return false;
            if (nz == 7 && bo == 3) return false;
        }
    }

    const std::vector<std::set<int>> emptyRings;
    env.ensureStereo();
    const std::map<std::pair<int, int>, QChar> &tuBondCIP = env.getBondCIP();
    std::set<int> tuHandledStereo;
    std::set<std::pair<int, int>> tuHandledBonds;
    bool tuSubErr = false;
    const std::set<int> tuForbid{thioureaC, n1, n2};
    Section4StereoState stereoState{env.stereoByGraphId, tuBondCIP, &tuHandledStereo, &tuHandledBonds};
    Section4SubtreeContext tuCtx{
        g, env.mol, emptyRings, env.ensureStereo, stereoState, tuForbid, &tuSubErr
    };

    auto collectTuSubs = [&](int nNode, std::vector<QString> &outSubs) -> bool {
        int extraCount = 0;
        for (size_t j = 0; j < g.nodes[nNode].neighbors.size(); ++j) {
            const int nei = g.nodes[nNode].neighbors[j];
            if (nei == thioureaC || g.nodes[nei].atomicNumber == 1) continue;
            if (g.nodes[nNode].bondOrders[j] != 1) return false;
            extraCount++;
            const QString sn = iupacNameSection4Subtree(nei, nNode, tuCtx);
            if (sn.isEmpty()) return false;
            outSubs.push_back(sn);
        }
        return extraCount <= 1;
    };

    std::vector<QString> s1, s2;
    if (!collectTuSubs(n1, s1) || !collectTuSubs(n2, s2)) return false;

    QString tuName;
    const size_t totalSubs = s1.size() + s2.size();
    if (totalSubs == 0) {
        tuName = QStringLiteral("thiourea");
    } else if (totalSubs == 1) {
        tuName = (s1.empty() ? s2[0] : s1[0]) + QStringLiteral("thiourea");
    } else if (s1[0] == s2[0]) {
        tuName = QStringLiteral("N,N'-") + iupacFormatMultipliedComplexOrSimpleSub(2, s1[0]) +
                 QStringLiteral("thiourea");
    } else {
        const bool s1First = alphabetizationKey(s1[0]).toLower() <= alphabetizationKey(s2[0]).toLower();
        const QString &a = s1First ? s1[0] : s2[0];
        const QString &b = s1First ? s2[0] : s1[0];
        tuName = QStringLiteral("N-") + iupacFormatMultipliedComplexOrSimpleSub(1, a) +
                 QStringLiteral("-N'-") + iupacFormatMultipliedComplexOrSimpleSub(1, b) +
                 QStringLiteral("thiourea");
    }

    if (tuName.isEmpty() || tuSubErr || tuHandledStereo.size() != env.stereoByGraphId.size()) return false;
    outRes = {true, tuName, QString()};
    return true;
}

QString formatGeneralThioureaName(const std::vector<QString> &s1, const std::vector<QString> &s2) {
    if (s1.size() + s2.size() == 1) {
        const QString &only = s1.empty() ? s2[0] : s1[0];
        const bool cplx = only.contains('-') || only.contains('(') || only.contains('[') || only.contains('{');
        return (cplx ? iupacEncloseForParenNesting(only) : only) + QStringLiteral("thiourea");
    }

    struct TuCand {
        int negNCount = 0;
        std::vector<std::vector<int>> locRanksByAlpha;
        QString formattedName;
    };
    auto buildOrientation = [](const std::vector<QString> &nSubs, const std::vector<QString> &npSubs) {
        std::map<QString, std::vector<int>> grpLocs;
        for (const QString &s : nSubs) grpLocs[s].push_back(0);
        for (const QString &s : npSubs) grpLocs[s].push_back(1);
        std::vector<std::pair<QString, std::vector<int>>> sortedGrps(grpLocs.begin(), grpLocs.end());
        std::sort(sortedGrps.begin(), sortedGrps.end(), [](const auto &a, const auto &b) {
            const QString ka = alphabetizationKey(a.first).toLower();
            const QString kb = alphabetizationKey(b.first).toLower();
            return ka != kb ? ka < kb : a.first < b.first;
        });
        TuCand cand;
        cand.negNCount = -static_cast<int>(nSubs.size());
        QStringList chunks;
        for (const auto &kv : sortedGrps) {
            std::vector<int> locs = kv.second;
            std::sort(locs.begin(), locs.end());
            cand.locRanksByAlpha.push_back(locs);
            QStringList lStrs;
            for (int l : locs) lStrs.append(l == 0 ? QStringLiteral("N") : QStringLiteral("N'"));
            const QString &sub = kv.first;
            QString baseTok;
            if (locs.size() == 1) {
                const bool cplx = sub.contains('-') || sub.contains('(') || sub.contains('[') || sub.contains('{');
                baseTok = cplx ? iupacEncloseForParenNesting(sub) : sub;
            } else {
                baseTok = iupacFormatMultipliedComplexOrSimpleSub(static_cast<int>(locs.size()), sub);
            }
            chunks.append(lStrs.join(QLatin1Char(',')) + QLatin1Char('-') + baseTok);
        }
        cand.formattedName = chunks.join(QLatin1Char('-')) + QStringLiteral("thiourea");
        return cand;
    };

    const TuCand c1 = buildOrientation(s1, s2);
    const TuCand c2 = buildOrientation(s2, s1);
    auto candLess = [](const TuCand &a, const TuCand &b) {
        if (a.negNCount != b.negNCount) return a.negNCount < b.negNCount;
        if (a.locRanksByAlpha != b.locRanksByAlpha) return a.locRanksByAlpha < b.locRanksByAlpha;
        return a.formattedName < b.formattedName;
    };
    return candLess(c2, c1) ? c2.formattedName : c1.formattedName;
}

bool tryNameGeneralHaloRingThiourea(const Section4Env &env, IupacResult &outRes) {
    const Graph &g = env.g;
    int thioureaC = -1, dblS = -1, n1 = -1, n2 = -1;
    for (size_t i = 0; i < g.nodes.size(); ++i) {
        const GraphNode &cn = g.nodes[i];
        if (cn.atomicNumber != 6 || cn.totalH != 0 || cn.neighbors.size() != 3) continue;
        int sCand = -1;
        std::vector<int> nCands;
        bool ok = true;
        for (size_t k = 0; k < cn.neighbors.size(); ++k) {
            const int nb = cn.neighbors[k];
            const int ord = cn.bondOrders[k];
            const int nz = g.nodes[nb].atomicNumber;
            if (nz == 16 && ord == 2 && g.nodes[nb].neighbors.size() == 1 && g.nodes[nb].totalH == 0 && sCand == -1) {
                sCand = nb;
            } else if (nz == 7 && ord == 1 &&
                       static_cast<int>(g.nodes[nb].neighbors.size()) + g.nodes[nb].totalH == 3) {
                nCands.push_back(nb);
            } else {
                ok = false;
                break;
            }
        }
        if (ok && sCand >= 0 && nCands.size() == 2) {
            thioureaC = static_cast<int>(i);
            dblS = sCand;
            n1 = nCands[0];
            n2 = nCands[1];
            break;
        }
    }
    if (thioureaC < 0 || dblS < 0 || n1 < 0 || n2 < 0) return false;

    const std::vector<std::set<int>> localRingsTu =
        (env.ringCount > 0) ? iupacCollectGraphSSSRRings(env.mol, env.indigoToGraphIdx)
                            : std::vector<std::set<int>>{};
    for (const auto &r : localRingsTu) {
        if (r.count(thioureaC) || r.count(n1) || r.count(n2)) return false;
    }

    auto collectArmsOnN = [&](int nNode, std::vector<int> &outArms) -> bool {
        for (size_t k = 0; k < g.nodes[nNode].neighbors.size(); ++k) {
            const int nb = g.nodes[nNode].neighbors[k];
            if (nb == thioureaC || g.nodes[nb].atomicNumber <= 1) continue;
            if (g.nodes[nb].atomicNumber == 6 && g.nodes[nNode].bondOrders[k] == 1) outArms.push_back(nb);
            else return false;
        }
        return outArms.size() <= 2;
    };

    std::vector<int> arms1, arms2;
    if (!collectArmsOnN(n1, arms1) || !collectArmsOnN(n2, arms2) || arms1.size() + arms2.size() < 1) {
        return false;
    }

    std::set<int> allBranchVisited;
    auto nameArmsOnN = [&](int nNode, const std::vector<int> &arms, std::vector<QString> &outNames) -> bool {
        for (int cAttach : arms) {
            if (allBranchVisited.count(cAttach)) return false;
            std::set<int> bSet = {cAttach};
            std::vector<int> q = {cAttach};
            for (size_t qi = 0; qi < q.size(); ++qi) {
                const int u = q[qi];
                const int uz = g.nodes[u].atomicNumber;
                if (uz != 6 && uz != 9 && uz != 17 && uz != 35 && uz != 53) return false;
                for (int v : g.nodes[u].neighbors) {
                    if (v == nNode || g.nodes[v].atomicNumber <= 1 || bSet.count(v)) continue;
                    if (v == thioureaC || v == dblS || v == n1 || v == n2 || allBranchVisited.count(v)) return false;
                    bSet.insert(v);
                    q.push_back(v);
                }
            }
            allBranchVisited.insert(bSet.begin(), bSet.end());
            const Section4BranchQuery bq{g, env.mol, cAttach, nNode, &localRingsTu, {nNode, thioureaC}, nullptr};
            const QString sn = iupacNameSection4Branch(bq);
            if (sn.isEmpty()) return false;
            outNames.push_back(sn);
        }
        return true;
    };

    std::vector<QString> s1, s2;
    if (!nameArmsOnN(n1, arms1, s1) || !nameArmsOnN(n2, arms2, s2) ||
        allBranchVisited.size() + 4 != g.nodes.size()) {
        return false;
    }

    const QString fullName = formatGeneralThioureaName(s1, s2);
    if (fullName.isEmpty() || !hasBalancedDelimiters(fullName)) return false;
    outRes = {true, fullName, QString()};
    return true;
}

bool tryNameSymmetricCarbamothioylDisulfide(const Section4Env &env, IupacResult &outRes) {
    const Graph &g = env.g;
    int sBr1 = -1, sBr2 = -1;
    for (size_t i = 0; i < g.nodes.size(); ++i) {
        if (g.nodes[i].atomicNumber != 16 || g.nodes[i].neighbors.size() != 2) continue;
        int sNei = -1, cNei = -1;
        for (size_t j = 0; j < g.nodes[i].neighbors.size(); ++j) {
            const int nb = g.nodes[i].neighbors[j];
            if (g.nodes[i].bondOrders[j] != 1) continue;
            if (g.nodes[nb].atomicNumber == 16) sNei = nb;
            else if (g.nodes[nb].atomicNumber == 6) cNei = nb;
        }
        if (sNei != -1 && cNei != -1 && static_cast<int>(i) < sNei) {
            sBr1 = static_cast<int>(i);
            sBr2 = sNei;
            break;
        }
    }
    if (sBr1 == -1 || sBr2 == -1 || g.nodes[sBr2].neighbors.size() != 2 ||
        g.nodes[sBr1].totalH != 0 || g.nodes[sBr2].totalH != 0) {
        return false;
    }

    auto extractCarbamothioylUnit = [&](int sBr, int otherSBr, int &outC, int &outN) -> bool {
        outC = -1;
        outN = -1;
        for (size_t k = 0; k < g.nodes[sBr].neighbors.size(); ++k) {
            const int nb = g.nodes[sBr].neighbors[k];
            if (nb != otherSBr && g.nodes[sBr].bondOrders[k] == 1 && g.nodes[nb].atomicNumber == 6) outC = nb;
        }
        if (outC == -1 || g.nodes[outC].neighbors.size() != 3) return false;
        int dblS = -1;
        for (size_t j = 0; j < g.nodes[outC].neighbors.size(); ++j) {
            const int nb = g.nodes[outC].neighbors[j];
            const int bo = g.nodes[outC].bondOrders[j];
            if (nb == sBr) continue;
            if (g.nodes[nb].atomicNumber == 16 && bo == 2 && g.nodes[nb].neighbors.size() == 1) dblS = nb;
            else if (g.nodes[nb].atomicNumber == 7 && bo == 1) outN = nb;
        }
        return (dblS != -1 && outN != -1);
    };

    int c1 = -1, n1 = -1, c2 = -1, n2 = -1;
    if (!extractCarbamothioylUnit(sBr1, sBr2, c1, n1) || !extractCarbamothioylUnit(sBr2, sBr1, c2, n2) ||
        c1 == c2 || n1 == n2) {
        return false;
    }

    const std::vector<std::set<int>> emptyRings;
    env.ensureStereo();
    const std::map<std::pair<int, int>, QChar> &disBondCIP = env.getBondCIP();
    std::set<int> disHandledStereo;
    std::set<std::pair<int, int>> disHandledBonds;
    bool disSubErr = false;
    const std::set<int> disForbid{sBr1, sBr2, c1, c2};
    Section4StereoState stereoState{env.stereoByGraphId, disBondCIP, &disHandledStereo, &disHandledBonds};
    Section4SubtreeContext disCtx{
        g, env.mol, emptyRings, env.ensureStereo, stereoState, disForbid, &disSubErr
    };

    QString u1 = iupacFormatSection4AmideGroup(QStringLiteral("carbamothioyl"), n1, c1, disCtx);
    QString u2 = iupacFormatSection4AmideGroup(QStringLiteral("carbamothioyl"), n2, c2, disCtx);
    if (iupacIsSingleEnclosed(u1)) u1 = u1.mid(1, u1.length() - 2);
    if (iupacIsSingleEnclosed(u2)) u2 = u2.mid(1, u2.length() - 2);
    if (u1.isEmpty() || u1 != u2 || disSubErr ||
        disHandledStereo.size() != env.stereoByGraphId.size() ||
        disHandledBonds.size() != disBondCIP.size()) {
        return false;
    }

    outRes = {true, QString("bis(%1) disulfide").arg(u1), QString()};
    return true;
}

} // namespace

bool tryNameSection4ThioureaOrDisulfide(const Section4Env &env, IupacResult &outRes) {
    const Graph &g = env.g;
    int countC = 0, countN = 0, countS = 0, countO = 0, countP = 0, countHal = 0, numEdges = 0;
    for (const auto &n : g.nodes) {
        numEdges += static_cast<int>(n.neighbors.size());
        if (n.atomicNumber == 6) countC++;
        else if (n.atomicNumber == 7) countN++;
        else if (n.atomicNumber == 16) countS++;
        else if (n.atomicNumber == 8) countO++;
        else if (n.atomicNumber == 15) countP++;
        else if (n.atomicNumber == 9 || n.atomicNumber == 17 || n.atomicNumber == 35 || n.atomicNumber == 53) countHal++;
    }
    numEdges /= 2;
    const bool isAcyclic = (numEdges == static_cast<int>(g.nodes.size()) - 1);

    if (isAcyclic && countP == 0 && countHal == 0 && countS == 1 && countN >= 2 &&
        tryNameSimpleAcyclicThiourea(env, outRes)) {
        return true;
    }
    if (!iupacMolHasStereoOrCisTrans(env.mol) && countO == 0 && countP == 0 && countS == 1 && countN == 2 &&
        countC + countN + countS + countHal == static_cast<int>(g.nodes.size()) &&
        tryNameGeneralHaloRingThiourea(env, outRes)) {
        return true;
    }
    if (isAcyclic && countO == 0 && countP == 0 && countHal == 0 && countS == 4 && countN == 2 &&
        tryNameSymmetricCarbamothioylDisulfide(env, outRes)) {
        return true;
    }
    return false;
}
