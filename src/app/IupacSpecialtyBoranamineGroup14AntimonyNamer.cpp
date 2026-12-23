#include "IupacSpecialtyInternal.h"
#include "IupacOniumSaltNamer.h"
#include <QStringList>
#include <algorithm>
#include <map>
#include <set>
#include <vector>

namespace specialty_internal {

namespace {

bool collectArmNodes(const SpecialtyNamerContext &ctx, int startC, int attachParent,
                     const std::set<int> &forbiddenTargets, std::set<int> &outVisited) {
    const Graph &g = ctx.g;
    if (!isValidIdx(g, startC) || g.nodes[startC].atomicNumber != 6 ||
        forbiddenTargets.count(startC) || outVisited.count(startC)) return false;
    std::set<int> local = {startC};
    std::vector<int> q = {startC}, oxos;
    for (size_t qi = 0; qi < q.size(); ++qi) {
        const int u = q[qi];
        for (size_t k = 0; k < g.nodes[u].neighbors.size(); ++k) {
            const int v = g.nodes[u].neighbors[k], ord = g.nodes[u].bondOrders[k];
            if (!isValidIdx(g, v) || g.nodes[v].atomicNumber <= 1 || (u == startC && v == attachParent)) continue;
            if (forbiddenTargets.count(v) || outVisited.count(v)) return false;
            const GraphNode &vn = g.nodes[v];
            if (vn.atomicNumber == 7 && !nodeInRings(v, ctx.localRings)) {
                if (ord != 1 || !specIsGraphNitroTriad(g, ctx.mol, v, oxos) || !local.insert(v).second) return false;
                for (int oi : oxos) if (forbiddenTargets.count(oi) || outVisited.count(oi) || !local.insert(oi).second) return false;
            } else if (vn.atomicNumber == 6) {
                if (local.insert(v).second) q.push_back(v);
            } else if (ord == 1 && isHalogenZ(vn.atomicNumber) && vn.neighbors.size() == 1 && vn.totalH == 0) {
                if (!local.insert(v).second) return false;
            } else return false;
        }
    }
    outVisited.insert(local.begin(), local.end());
    return true;
}

bool collectNArms(const SpecialtyNamerContext &ctx, int nNode, int centerNode,
                  const std::set<int> &fixed, std::set<int> &visited, std::vector<QString> &outSubs) {
    outSubs.clear();
    const Graph &g = ctx.g;
    if (!isValidIdx(g, nNode) || nodeInRings(nNode, ctx.localRings)) return false;
    const GraphNode &nn = g.nodes[nNode];
    if (nn.atomicNumber != 7 || static_cast<int>(nn.neighbors.size()) + nn.totalH != 3) return false;
    for (size_t k = 0; k < nn.neighbors.size(); ++k) {
        const int nb = nn.neighbors[k];
        if (nb == centerNode || g.nodes[nb].atomicNumber <= 1) continue;
        if (nn.bondOrders[k] != 1 || g.nodes[nb].atomicNumber != 6 ||
            !collectArmNodes(ctx, nb, nNode, fixed, visited)) return false;
        const QString nm = specNameLeadWord(ctx, nb, nNode, {centerNode});
        if (nm.isEmpty()) return false;
        outSubs.push_back(nm);
    }
    if (outSubs.size() > 2) return false;
    std::sort(outSubs.begin(), outSubs.end(), alphaSubLess);
    return true;
}

QString formatEsterGroupList(const std::vector<QString> &words) {
    std::map<QString, int> counts;
    for (const QString &w : words) { if (w.isEmpty()) return QString(); counts[w]++; }
    std::vector<std::pair<QString, int>> items(counts.begin(), counts.end());
    std::sort(items.begin(), items.end(), [](const auto &a, const auto &b) { return alphaSubLess(a.first, b.first); });
    QStringList out;
    for (const auto &kv : items) {
        const QString tok = (kv.second > 1) ? formatMultipliedSub(kv.second, kv.first) : wrapIfComplex(kv.first);
        if (tok.isEmpty()) return QString();
        out.append(tok);
    }
    return out.join(QLatin1Char(' '));
}

QString formatLocMap(const std::map<QString, QStringList> &locMap, QChar sep, bool sortLocs) {
    std::vector<std::pair<QString, QStringList>> groups(locMap.begin(), locMap.end());
    std::sort(groups.begin(), groups.end(), [](const auto &a, const auto &b) { return alphaSubLess(a.first, b.first); });
    QStringList out;
    for (auto &grp : groups) {
        if (sortLocs) grp.second.sort();
        const int cnt = static_cast<int>(grp.second.size());
        const QString tok = (cnt > 1) ? formatMultipliedSub(cnt, grp.first) : wrapIfComplex(grp.first);
        if (tok.isEmpty()) return QString();
        out.append(grp.second.join(QLatin1Char(',')) + QLatin1Char('-') + tok);
    }
    return out.join(sep);
}

QString formatLocantPrefixedEsterWords(const std::vector<std::pair<QString, QString>> &locWords) {
    if (locWords.empty()) return QString();
    std::map<QString, QStringList> locMap;
    for (const auto &lw : locWords) { if (lw.first.isEmpty() || lw.second.isEmpty()) return QString(); locMap[lw.second].append(lw.first); }
    return formatLocMap(locMap, QLatin1Char(' '), true);
}

QString formatLocMapHyphenStem(const std::map<QString, QStringList> &locMap, const QString &stem) {
    return locMap.empty() ? stem : (formatLocMap(locMap, QLatin1Char('-'), false) + stem);
}

void sortNArmLists(std::vector<std::vector<QString>> &nArms) {
    std::sort(nArms.begin(), nArms.end(), [](const auto &a, const auto &b) {
        if (a.size() != b.size()) return a.size() > b.size();
        for (size_t k = 0; k < a.size(); ++k) if (a[k] != b[k]) return alphaSubLess(a[k], b[k]);
        return false;
    });
}

QString formatPrimeNLocantTriamide(std::vector<std::vector<QString>> nArms, const QString &tail) {
    if (nArms.size() != 3) return QString();
    if (nArms[0].empty() && nArms[1].empty() && nArms[2].empty()) return tail;
    sortNArmLists(nArms);
    const char *locs[3] = {"N", "N'", "N''"};
    std::map<QString, QStringList> locMap;
    for (size_t m = 0; m < 3; ++m) for (const QString &s : nArms[m]) locMap[s].append(QLatin1String(locs[m]));
    return formatLocMapHyphenStem(locMap, tail);
}

struct OrientedCandidate { std::vector<std::vector<int>> groupLocs; QString fullName; };

OrientedCandidate buildOriented13(const std::vector<QString> &armsA, const std::vector<QString> &armsB,
                                  int locA, int locB, const QString &stem) {
    std::map<QString, std::vector<int>> subToLocs;
    for (const QString &nm : armsA) subToLocs[nm].push_back(locA);
    for (const QString &nm : armsB) subToLocs[nm].push_back(locB);
    std::vector<std::pair<QString, std::vector<int>>> entries(subToLocs.begin(), subToLocs.end());
    std::sort(entries.begin(), entries.end(), [](const auto &a, const auto &b) { return alphaSubLess(a.first, b.first); });
    OrientedCandidate cand;
    QStringList parts;
    for (auto &kv : entries) {
        std::sort(kv.second.begin(), kv.second.end());
        cand.groupLocs.push_back(kv.second);
        QStringList locStrs;
        for (int loc : kv.second) locStrs.append(QString::number(loc));
        const QString multSub = formatMultipliedSub(static_cast<int>(kv.second.size()), kv.first);
        if (multSub.isEmpty()) return {};
        parts.append(locStrs.join(QLatin1Char(',')) + QLatin1Char('-') + multSub);
    }
    cand.fullName = parts.join(QLatin1Char('-')) + stem;
    return cand;
}

QString formatDinuclear13Name(const std::vector<QString> &armsA, const std::vector<QString> &armsB, const QString &stem) {
    const OrientedCandidate c1 = buildOriented13(armsA, armsB, 1, 3, stem);
    const OrientedCandidate c2 = buildOriented13(armsA, armsB, 3, 1, stem);
    if (c1.fullName.isEmpty() || c2.fullName.isEmpty()) return QString();
    if (c1.groupLocs != c2.groupLocs) return (c1.groupLocs < c2.groupLocs) ? c1.fullName : c2.fullName;
    return (c1.fullName <= c2.fullName) ? c1.fullName : c2.fullName;
}

using ArmPair = std::pair<int, int>;

bool collectAndNameArms(const SpecialtyNamerContext &ctx, const std::vector<ArmPair> &arms,
                        int center, const std::set<int> &fixed, std::set<int> &visited, std::vector<QString> &outWords) {
    for (const auto &a : arms) if (!collectArmNodes(ctx, a.second, a.first, fixed, visited)) return false;
    for (const auto &a : arms) {
        const QString w = specNameLeadWord(ctx, a.second, a.first, {center});
        if (w.isEmpty()) return false;
        outWords.push_back(w);
    }
    return true;
}

bool tryNameAcyclicBoranamine(const SpecialtyNamerContext &ctx, IupacResult &outResult) {
    const Graph &g = ctx.g;
    int bNode = -1;
    std::vector<int> nNodes, cArms;
    for (size_t i = 0; i < g.nodes.size(); ++i) {
        const int idx = static_cast<int>(i);
        const GraphNode &bn = g.nodes[i];
        if (bn.atomicNumber != 5 || bn.totalH != 0 || bn.neighbors.size() != 3 || nodeInRings(idx, ctx.localRings)) continue;
        std::vector<int> nCand, cCand;
        bool bad = false;
        for (size_t k = 0; k < bn.neighbors.size(); ++k) {
            if (bn.bondOrders[k] != 1) { bad = true; break; }
            const int nb = bn.neighbors[k];
            const GraphNode &nn = g.nodes[nb];
            if (nn.atomicNumber == 7 && !nodeInRings(nb, ctx.localRings) &&
                static_cast<int>(nn.neighbors.size()) + nn.totalH == 3) nCand.push_back(nb);
            else if (nn.atomicNumber == 6) cCand.push_back(nb);
            else { bad = true; break; }
        }
        if (!bad && !nCand.empty() && nCand.size() + cCand.size() == 3) {
            if (bNode >= 0) return false;
            bNode = idx; nNodes = std::move(nCand); cArms = std::move(cCand);
        }
    }
    if (bNode < 0) return false;
    std::set<int> fixed = {bNode}, visited;
    for (int nn : nNodes) fixed.insert(nn);
    for (int ca : cArms) if (!collectArmNodes(ctx, ca, bNode, fixed, visited)) return false;
    std::vector<std::vector<QString>> nArms(nNodes.size());
    for (size_t m = 0; m < nNodes.size(); ++m) {
        if (!collectNArms(ctx, nNodes[m], bNode, fixed, visited, nArms[m])) return false;
    }
    if (1 + nNodes.size() + visited.size() != g.nodes.size()) return false;
    std::map<QString, QStringList> locMap;
    for (int ca : cArms) {
        const QString w = specNameLeadWord(ctx, ca, bNode, {});
        if (w.isEmpty()) return false;
        locMap[w].append(QStringLiteral("1"));
    }
    sortNArmLists(nArms);
    const char *nLocs[3] = {"N", "N'", "N''"};
    for (size_t m = 0; m < nArms.size(); ++m) {
        for (const QString &s : nArms[m]) locMap[s].append(QLatin1String(nLocs[m]));
    }
    const QString stem = (nNodes.size() == 1) ? QStringLiteral("boranamine")
                       : (nNodes.size() == 2) ? QStringLiteral("boranediamine")
                                              : QStringLiteral("boranetriamine");
    const QString full = formatLocMapHyphenStem(locMap, stem);
    return !full.isEmpty() && specEmitBalancedName(full, outResult);
}

bool isTetravalentGroup14(const Graph &g, int node, const std::vector<std::set<int>> &rings) {
    if (!isValidIdx(g, node) || nodeInRings(node, rings)) return false;
    const GraphNode &mn = g.nodes[node];
    if ((mn.atomicNumber != 32 && mn.atomicNumber != 50) ||
        mn.totalH != 0 || mn.neighbors.size() != 4) return false;
    for (int ord : mn.bondOrders) if (ord != 1) return false;
    return true;
}

bool tryNameDinuclearGroup14Chalcogenoxane(const SpecialtyNamerContext &ctx, IupacResult &outResult) {
    const Graph &g = ctx.g;
    int brNode = -1, m0 = -1, m1 = -1;
    for (size_t i = 0; i < g.nodes.size(); ++i) {
        const int idx = static_cast<int>(i);
        const GraphNode &bn = g.nodes[i];
        if ((bn.atomicNumber != 8 && bn.atomicNumber != 16) || bn.totalH != 0 ||
            bn.neighbors.size() != 2 || nodeInRings(idx, ctx.localRings) ||
            bn.bondOrders[0] != 1 || bn.bondOrders[1] != 1) continue;
        const int a = bn.neighbors[0], b = bn.neighbors[1];
        if (a == b || !isTetravalentGroup14(g, a, ctx.localRings) || !isTetravalentGroup14(g, b, ctx.localRings)) continue;
        if (g.nodes[a].atomicNumber != g.nodes[b].atomicNumber) continue;
        if (brNode >= 0) return false;
        brNode = idx; m0 = a; m1 = b;
    }
    if (brNode < 0 || specAtomHasStereocenter(ctx.mol, g.nodes[m0].indigoIdx) ||
        specAtomHasStereocenter(ctx.mol, g.nodes[m1].indigoIdx)) return false;
    const std::set<int> fixed = {brNode, m0, m1};
    std::set<int> visited;
    std::vector<QString> arms0, arms1;
    const int ends[2] = {m0, m1};
    std::vector<QString> *outArr[2] = {&arms0, &arms1};
    for (int side = 0; side < 2; ++side) {
        const int mNode = ends[side];
        for (int nb : g.nodes[mNode].neighbors) {
            if (nb == brNode) continue;
            if (g.nodes[nb].atomicNumber != 6 || !collectArmNodes(ctx, nb, mNode, fixed, visited)) return false;
            const QString w = specNameLeadWord(ctx, nb, mNode, {brNode});
            if (w.isEmpty()) return false;
            outArr[side]->push_back(w);
        }
        const auto &sa = *outArr[side];
        if (sa.size() != 3 || (sa[0] != sa[1] && sa[0] != sa[2] && sa[1] != sa[2])) return false;
    }
    if (3 + visited.size() != g.nodes.size()) return false;
    const int brZ = g.nodes[brNode].atomicNumber, mZ = g.nodes[m0].atomicNumber;
    const QString stem = (brZ == 8)
        ? ((mZ == 32) ? QStringLiteral("digermoxane") : QStringLiteral("distannoxane"))
        : ((mZ == 32) ? QStringLiteral("digermathiane") : QStringLiteral("distannathiane"));
    const QString full = formatDinuclear13Name(arms0, arms1, stem);
    return !full.isEmpty() && specEmitBalancedName(full, outResult);
}

bool tryNameAchiralPhosphoroselenoateOrTriamide(const SpecialtyNamerContext &ctx, IupacResult &outResult) {
    const Graph &g = ctx.g;
    int pNode = -1, dblNode = -1, dblZ = 0;
    std::vector<std::pair<int, int>> oArms, seArms;
    std::vector<int> nNodes;
    for (size_t i = 0; i < g.nodes.size(); ++i) {
        const int idx = static_cast<int>(i);
        const GraphNode &pn = g.nodes[i];
        if (pn.atomicNumber != 15 || pn.totalH != 0 || pn.neighbors.size() != 4 || nodeInRings(idx, ctx.localRings)) continue;
        int dCand = -1, dzCand = 0;
        std::vector<std::pair<int, int>> oCand, seCand;
        std::vector<int> nCand;
        bool bad = false;
        for (size_t k = 0; k < pn.neighbors.size(); ++k) {
            const int nb = pn.neighbors[k], ord = pn.bondOrders[k];
            const GraphNode &nn = g.nodes[nb];
            int cOther = -1;
            if (dCand < 0 && (specIsTermChalc(nn, ord, 8) || specIsTermChalc(nn, ord, 34))) { dCand = nb; dzCand = nn.atomicNumber; }
            else if (ord == 1 && specMatchDivalentArm(g, nb, idx, 8, ctx.localRings, cOther)) oCand.push_back({nb, cOther});
            else if (ord == 1 && specMatchDivalentArm(g, nb, idx, 34, ctx.localRings, cOther)) seCand.push_back({nb, cOther});
            else if (ord == 1 && nn.atomicNumber == 7 && !nodeInRings(nb, ctx.localRings) &&
                     static_cast<int>(nn.neighbors.size()) + nn.totalH == 3) nCand.push_back(nb);
            else { bad = true; break; }
        }
        const bool isOOO = !bad && dzCand == 34 && oCand.size() == 3 && seCand.empty() && nCand.empty();
        const bool isOOSe = !bad && dzCand == 8 && oCand.size() == 2 && seCand.size() == 1 && nCand.empty();
        const bool isTriAm = !bad && dzCand == 34 && nCand.size() == 3 && oCand.empty() && seCand.empty();
        if (isOOO || isOOSe || isTriAm) {
            if (pNode >= 0) return false;
            pNode = idx; dblNode = dCand; dblZ = dzCand;
            oArms = std::move(oCand); seArms = std::move(seCand); nNodes = std::move(nCand);
        }
    }
    if (pNode < 0 || specAtomHasStereocenter(ctx.mol, g.nodes[pNode].indigoIdx)) return false;
    std::set<int> fixed = {pNode, dblNode}, visited;
    if (!nNodes.empty()) {
        for (int nn : nNodes) fixed.insert(nn);
        std::vector<std::vector<QString>> nArms(3);
        for (size_t m = 0; m < 3; ++m) if (!collectNArms(ctx, nNodes[m], pNode, fixed, visited, nArms[m])) return false;
        if (fixed.size() + visited.size() != g.nodes.size()) return false;
        if (nArms[0] != nArms[1] && nArms[0] != nArms[2] && nArms[1] != nArms[2]) return false;
        const QString full = formatPrimeNLocantTriamide(std::move(nArms), QStringLiteral("phosphoroselenoic triamide"));
        return !full.isEmpty() && specEmitBalancedName(full, outResult);
    }
    for (const auto &oa : oArms) fixed.insert(oa.first);
    for (const auto &sa : seArms) fixed.insert(sa.first);
    std::vector<QString> oWords, seWords;
    if (!collectAndNameArms(ctx, oArms, pNode, fixed, visited, oWords) ||
        !collectAndNameArms(ctx, seArms, pNode, fixed, visited, seWords) ||
        fixed.size() + visited.size() != g.nodes.size()) return false;
    std::vector<std::pair<QString, QString>> locWords;
    for (const QString &w : oWords) locWords.push_back({QStringLiteral("O"), w});
    if (dblZ == 34) {
        if (std::set<QString>(oWords.begin(), oWords.end()).size() > 2) return false;
    } else {
        if (oWords[0] != oWords[1]) return false;
        locWords.push_back({QStringLiteral("Se"), seWords[0]});
    }
    const QString lead = formatLocantPrefixedEsterWords(locWords);
    return !lead.isEmpty() && specEmitBalancedName(lead + QStringLiteral(" phosphoroselenoate"), outResult);
}

bool tryNameAchiralPhosphorodithioateOrPolythioate(const SpecialtyNamerContext &ctx, IupacResult &outResult) {
    const Graph &g = ctx.g;
    int pNode = -1, dblNode = -1, dblZ = 0;
    std::vector<std::pair<int, int>> oArms, sArms;
    for (size_t i = 0; i < g.nodes.size(); ++i) {
        const int idx = static_cast<int>(i);
        const GraphNode &pn = g.nodes[i];
        if (pn.atomicNumber != 15 || pn.totalH != 0 || pn.neighbors.size() != 4 || nodeInRings(idx, ctx.localRings)) continue;
        int dCand = -1, dzCand = 0;
        std::vector<std::pair<int, int>> oCand, sCand;
        bool bad = false;
        for (size_t k = 0; k < pn.neighbors.size(); ++k) {
            const int nb = pn.neighbors[k], ord = pn.bondOrders[k];
            const GraphNode &nn = g.nodes[nb];
            int cOther = -1;
            if (dCand < 0 && (specIsTermChalc(nn, ord, 8) || specIsTermChalc(nn, ord, 16))) { dCand = nb; dzCand = nn.atomicNumber; }
            else if (ord == 1 && specMatchDivalentArm(g, nb, idx, 8, ctx.localRings, cOther)) oCand.push_back({nb, cOther});
            else if (ord == 1 && specMatchDivalentArm(g, nb, idx, 16, ctx.localRings, cOther)) sCand.push_back({nb, cOther});
            else { bad = true; break; }
        }
        const bool isOSS = !bad && dzCand == 8 && oCand.size() == 1 && sCand.size() == 2;
        const bool isSSS = !bad && dzCand == 8 && oCand.empty() && sCand.size() == 3;
        const bool isTetra = !bad && dzCand == 16 && oCand.empty() && sCand.size() == 3;
        if (isOSS || isSSS || isTetra) {
            if (pNode >= 0) return false;
            pNode = idx; dblNode = dCand; dblZ = dzCand; oArms = std::move(oCand); sArms = std::move(sCand);
        }
    }
    if (pNode < 0 || specAtomHasStereocenter(ctx.mol, g.nodes[pNode].indigoIdx)) return false;
    std::set<int> fixed = {pNode, dblNode}, visited;
    for (const auto &oa : oArms) fixed.insert(oa.first);
    for (const auto &sa : sArms) fixed.insert(sa.first);
    std::vector<QString> oWords, sWords;
    if (!collectAndNameArms(ctx, oArms, pNode, fixed, visited, oWords) ||
        !collectAndNameArms(ctx, sArms, pNode, fixed, visited, sWords) ||
        fixed.size() + visited.size() != g.nodes.size()) return false;
    std::vector<std::pair<QString, QString>> locWords;
    for (const QString &w : sWords) locWords.push_back({QStringLiteral("S"), w});
    if (dblZ == 16) {
        if (std::set<QString>(sWords.begin(), sWords.end()).size() > 2) return false;
        const QString lead = formatEsterGroupList(sWords);
        return !lead.isEmpty() && specEmitBalancedName(lead + QStringLiteral(" phosphorotetrathioate"), outResult);
    }
    if (oArms.empty()) {
        if (std::set<QString>(sWords.begin(), sWords.end()).size() > 2) return false;
        const QString lead = formatLocantPrefixedEsterWords(locWords);
        return !lead.isEmpty() && specEmitBalancedName(lead + QStringLiteral(" phosphorotrithioate"), outResult);
    }
    if (sWords[0] != sWords[1]) return false;
    locWords.push_back({QStringLiteral("O"), oWords[0]});
    const QString lead = formatLocantPrefixedEsterWords(locWords);
    return !lead.isEmpty() && specEmitBalancedName(lead + QStringLiteral(" phosphorodithioate"), outResult);
}

bool tryNameAchiralOrganoantimonyParent(const SpecialtyNamerContext &ctx, IupacResult &outResult) {
    const Graph &g = ctx.g;
    int sbNode = -1, oxoNode = -1;
    std::vector<int> halNodes, cArms;
    std::vector<std::pair<int, int>> oArms;
    for (size_t i = 0; i < g.nodes.size(); ++i) {
        const int idx = static_cast<int>(i);
        const GraphNode &sn = g.nodes[i];
        if (sn.atomicNumber != 51 || sn.totalH != 0 || nodeInRings(idx, ctx.localRings) ||
            (sn.neighbors.size() != 3 && sn.neighbors.size() != 4)) continue;
        int oxCand = -1;
        std::vector<int> hCand, cCand;
        std::vector<std::pair<int, int>> oCand;
        bool bad = false;
        for (size_t k = 0; k < sn.neighbors.size(); ++k) {
            const int nb = sn.neighbors[k], ord = sn.bondOrders[k];
            const GraphNode &nn = g.nodes[nb];
            int cOther = -1;
            if (specIsTermChalc(nn, ord, 8) && oxCand < 0) oxCand = nb;
            else if (ord == 1 && isHalogenZ(nn.atomicNumber) && nn.neighbors.size() == 1 && nn.totalH == 0) hCand.push_back(nb);
            else if (ord == 1 && nn.atomicNumber == 6) cCand.push_back(nb);
            else if (ord == 1 && specMatchDivalentArm(g, nb, idx, 8, ctx.localRings, cOther)) oCand.push_back({nb, cOther});
            else { bad = true; break; }
        }
        const bool isHalo = sn.neighbors.size() == 3 && oxCand < 0 && oCand.empty() && !hCand.empty() && !cCand.empty();
        const bool isOxide = sn.neighbors.size() == 4 && oxCand >= 0 && cCand.size() == 3 && hCand.empty() && oCand.empty();
        const bool isEster = (sn.neighbors.size() == 3 && oxCand < 0 && oCand.size() == 3) ||
                             (sn.neighbors.size() == 4 && oxCand >= 0 && !oCand.empty() && hCand.empty() && oCand.size() + cCand.size() == 3);
        if (!bad && (isHalo || isOxide || isEster)) {
            if (sbNode >= 0) return false;
            sbNode = idx; oxoNode = oxCand; halNodes = std::move(hCand); cArms = std::move(cCand); oArms = std::move(oCand);
        }
    }
    if (sbNode < 0 || specAtomHasStereocenter(ctx.mol, g.nodes[sbNode].indigoIdx)) return false;
    std::set<int> fixed = {sbNode}, visited;
    if (oxoNode >= 0) fixed.insert(oxoNode);
    for (int hn : halNodes) fixed.insert(hn);
    for (const auto &oa : oArms) fixed.insert(oa.first);
    for (int ca : cArms) if (!collectArmNodes(ctx, ca, sbNode, fixed, visited)) return false;
    std::vector<QString> cWords, oWords;
    if (!collectAndNameArms(ctx, oArms, sbNode, fixed, visited, oWords) ||
        fixed.size() + visited.size() != g.nodes.size()) return false;
    for (int ca : cArms) {
        const QString w = specNameLeadWord(ctx, ca, sbNode, {});
        if (w.isEmpty()) return false;
        cWords.push_back(w);
    }
    if (oArms.empty()) {
        std::map<QString, int> subCounts;
        for (int hn : halNodes) subCounts[iupacHalogenPrefix(g.nodes[hn].atomicNumber)]++;
        for (const QString &cw : cWords) subCounts[cw]++;
        if (subCounts.size() > 2) return false;
        const QString prefix = iupacFormatMononuclearPrefix(subCounts);
        const QString tail = (oxoNode >= 0) ? QStringLiteral("stibane oxide") : QStringLiteral("stibane");
        return !prefix.isEmpty() && specEmitBalancedName(prefix + tail, outResult);
    }
    if (oArms.size() == 3) {
        if (std::set<QString>(oWords.begin(), oWords.end()).size() > 2) return false;
        const QString lead = formatEsterGroupList(oWords);
        return !lead.isEmpty() && specEmitBalancedName(lead + (oxoNode >= 0 ? QStringLiteral(" antimonate") : QStringLiteral(" antimonite")), outResult);
    }
    if (oArms.size() == 2) {
        return oWords[0] == oWords[1] &&
               specEmitBalancedName(formatMultipliedSub(2, oWords[0]) + QLatin1Char(' ') +
                                    wrapIfComplex(cWords[0]) + QStringLiteral("stibonate"), outResult);
    }
    return cWords[0] == cWords[1] &&
           specEmitBalancedName(wrapIfComplex(oWords[0]) + QLatin1Char(' ') +
                                formatMultipliedSub(2, cWords[0]) + QStringLiteral("stibinate"), outResult);
}

} // namespace

bool tryNameBoranamineGroup14Antimony(const SpecialtyNamerContext &ctx, IupacResult &outResult) {
    if (ctx.mol < 0 || !specHasCleanNeutralOrNitroState(ctx.mol, ctx.g)) return false;
    return tryNameAcyclicBoranamine(ctx, outResult) ||
           tryNameDinuclearGroup14Chalcogenoxane(ctx, outResult) ||
           tryNameAchiralPhosphoroselenoateOrTriamide(ctx, outResult) ||
           tryNameAchiralPhosphorodithioateOrPolythioate(ctx, outResult) ||
           tryNameAchiralOrganoantimonyParent(ctx, outResult);
}

} // namespace specialty_internal
