#include "IupacSpecialtyInternal.h"
#include "IupacOniumSaltNamer.h"
#include <QStringList>
#include <algorithm>
#include <map>
#include <set>
#include <vector>

namespace specialty_internal {

namespace {

using ArmPair = std::pair<int, int>;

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
                for (int oi : oxos) {
                    if (forbiddenTargets.count(oi) || outVisited.count(oi) || !local.insert(oi).second) return false;
                }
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
    for (const auto &lw : locWords) {
        if (lw.first.isEmpty() || lw.second.isEmpty()) return QString();
        locMap[lw.second].append(lw.first);
    }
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

bool triListAchiral(const std::vector<QString> &w) {
    return w.size() == 3 && !(w[0] != w[1] && w[0] != w[2] && w[1] != w[2]);
}

bool tryNameAchiralPnictogenAmine(const SpecialtyNamerContext &ctx, IupacResult &outResult) {
    const Graph &g = ctx.g;
    int mNode = -1, mZ = 0;
    std::vector<int> nNodes, cArms;
    for (size_t i = 0; i < g.nodes.size(); ++i) {
        const int idx = static_cast<int>(i);
        const GraphNode &mn = g.nodes[i];
        if ((mn.atomicNumber != 15 && mn.atomicNumber != 33) ||
            mn.totalH != 0 || mn.neighbors.size() != 3 || nodeInRings(idx, ctx.localRings)) continue;
        std::vector<int> nCand, cCand;
        bool bad = false;
        for (size_t k = 0; k < mn.neighbors.size(); ++k) {
            if (mn.bondOrders[k] != 1) { bad = true; break; }
            const int nb = mn.neighbors[k];
            const GraphNode &nn = g.nodes[nb];
            if (nn.atomicNumber == 7 && !nodeInRings(nb, ctx.localRings) &&
                static_cast<int>(nn.neighbors.size()) + nn.totalH == 3) nCand.push_back(nb);
            else if (nn.atomicNumber == 6) cCand.push_back(nb);
            else { bad = true; break; }
        }
        const bool okCount = (mn.atomicNumber == 15) ? (nCand.size() == 1 || nCand.size() == 2)
                                                     : (nCand.size() >= 1 && nCand.size() <= 3);
        if (!bad && okCount && nCand.size() + cCand.size() == 3) {
            if (mNode >= 0) return false;
            mNode = idx; mZ = mn.atomicNumber; nNodes = std::move(nCand); cArms = std::move(cCand);
        }
    }
    if (mNode < 0 || specAtomHasStereocenter(ctx.mol, g.nodes[mNode].indigoIdx)) return false;
    std::set<int> fixed = {mNode}, visited;
    for (int nn : nNodes) fixed.insert(nn);
    for (int ca : cArms) if (!collectArmNodes(ctx, ca, mNode, fixed, visited)) return false;
    std::vector<std::vector<QString>> nArms(nNodes.size());
    for (size_t m = 0; m < nNodes.size(); ++m) {
        if (!collectNArms(ctx, nNodes[m], mNode, fixed, visited, nArms[m])) return false;
    }
    if (1 + nNodes.size() + visited.size() != g.nodes.size()) return false;
    std::vector<QString> cWords;
    for (int ca : cArms) {
        const QString w = specNameLeadWord(ctx, ca, mNode, {});
        if (w.isEmpty()) return false;
        cWords.push_back(w);
    }
    if (nNodes.size() == 1 && cWords[0] != cWords[1]) return false;
    if (nNodes.size() == 2 && nArms[0] != nArms[1]) return false;
    if (nNodes.size() == 3 && nArms[0] != nArms[1] && nArms[0] != nArms[2] && nArms[1] != nArms[2]) return false;
    sortNArmLists(nArms);
    const char *nLocs[3] = {"N", "N'", "N''"};
    std::map<QString, QStringList> locMap;
    for (size_t m = 0; m < nArms.size(); ++m) {
        for (const QString &s : nArms[m]) locMap[s].append(QLatin1String(nLocs[m]));
    }
    for (const QString &w : cWords) locMap[w].append(QStringLiteral("1"));
    const QString root = (mZ == 15) ? QStringLiteral("phosphan") : QStringLiteral("arsan");
    const QString tail = (nNodes.size() == 1) ? QStringLiteral("amine")
                       : (nNodes.size() == 2) ? QStringLiteral("ediamine")
                                              : QStringLiteral("etriamine");
    const QString full = formatLocMapHyphenStem(locMap, root + tail);
    return !full.isEmpty() && specEmitBalancedName(full, outResult);
}

bool tryNameChalcogenoboraneOrTriselenoborate(const SpecialtyNamerContext &ctx, IupacResult &outResult) {
    const Graph &g = ctx.g;
    int bNode = -1;
    std::vector<int> cArms;
    std::vector<ArmPair> sArms, seArms;
    for (size_t i = 0; i < g.nodes.size(); ++i) {
        const int idx = static_cast<int>(i);
        const GraphNode &bn = g.nodes[i];
        if (bn.atomicNumber != 5 || bn.totalH != 0 || bn.neighbors.size() != 3 || nodeInRings(idx, ctx.localRings)) continue;
        std::vector<int> cCand;
        std::vector<ArmPair> sCand, seCand;
        bool bad = false;
        for (size_t k = 0; k < bn.neighbors.size(); ++k) {
            if (bn.bondOrders[k] != 1) { bad = true; break; }
            const int nb = bn.neighbors[k];
            int cOther = -1;
            if (g.nodes[nb].atomicNumber == 6) cCand.push_back(nb);
            else if (specMatchDivalentArm(g, nb, idx, 16, ctx.localRings, cOther)) sCand.push_back({nb, cOther});
            else if (specMatchDivalentArm(g, nb, idx, 34, ctx.localRings, cOther)) seCand.push_back({nb, cOther});
            else { bad = true; break; }
        }
        const bool isTriselenoborate = !bad && cCand.empty() && sCand.empty() && seCand.size() == 3;
        const bool isOrgChalc = !bad && !cCand.empty() && (sCand.size() + seCand.size() >= 1) &&
                                (cCand.size() + sCand.size() + seCand.size() == 3);
        if (isTriselenoborate || isOrgChalc) {
            if (bNode >= 0) return false;
            bNode = idx; cArms = std::move(cCand); sArms = std::move(sCand); seArms = std::move(seCand);
        }
    }
    if (bNode < 0) return false;
    std::set<int> fixed = {bNode}, visited;
    for (const auto &sa : sArms) fixed.insert(sa.first);
    for (const auto &sa : seArms) fixed.insert(sa.first);
    for (int ca : cArms) if (!collectArmNodes(ctx, ca, bNode, fixed, visited)) return false;
    std::vector<QString> cWords, sWords, seWords;
    if (!collectAndNameArms(ctx, sArms, bNode, fixed, visited, sWords) ||
        !collectAndNameArms(ctx, seArms, bNode, fixed, visited, seWords) ||
        fixed.size() + visited.size() != g.nodes.size()) return false;
    if (cArms.empty()) {
        const QString lead = formatEsterGroupList(seWords);
        return !lead.isEmpty() && specEmitBalancedName(lead + QStringLiteral(" triselenoborate"), outResult);
    }
    for (int ca : cArms) {
        const QString w = specNameLeadWord(ctx, ca, bNode, {});
        if (w.isEmpty()) return false;
        cWords.push_back(w);
    }
    struct BorItem { QString subName; bool isChalc; int count; };
    std::map<std::pair<QString, bool>, int> counts;
    for (const QString &cw : cWords) counts[{cw, false}]++;
    for (const QString &sw : sWords) counts[{wrapIfComplex(sw) + QStringLiteral("sulfanyl"), true}]++;
    for (const QString &sew : seWords) counts[{wrapIfComplex(sew) + QStringLiteral("selanyl"), true}]++;
    std::vector<BorItem> items;
    for (const auto &kv : counts) items.push_back({kv.first.first, kv.first.second, kv.second});
    std::sort(items.begin(), items.end(), [](const BorItem &a, const BorItem &b) {
        return alphaSubLess(a.subName, b.subName);
    });
    QString prefix;
    for (size_t i = 0; i < items.size(); ++i) {
        const BorItem &it = items[i];
        QString tok;
        if (it.isChalc) {
            tok = (it.count == 1) ? encloseForNesting(it.subName)
                                  : (QStringLiteral("bis") + encloseForNesting(it.subName));
        } else if (it.count == 1) {
            tok = (i == 0) ? wrapIfComplex(it.subName) : encloseForNesting(it.subName);
        } else {
            const QString mTok = formatMultipliedSub(it.count, it.subName);
            if (mTok.isEmpty()) return false;
            const bool endsClose = !prefix.isEmpty() &&
                (prefix.back() == ')' || prefix.back() == ']' || prefix.back() == '}');
            tok = (i == 0 || endsClose) ? mTok : encloseForNesting(mTok);
        }
        if (tok.isEmpty()) return false;
        prefix += tok;
    }
    return !prefix.isEmpty() && specEmitBalancedName(prefix + QStringLiteral("borane"), outResult);
}

bool tryNameAchiralPnictogenTrithioiteOrTriselenoite(const SpecialtyNamerContext &ctx, IupacResult &outResult) {
    const Graph &g = ctx.g;
    int mNode = -1, mZ = 0;
    std::vector<ArmPair> arms;
    for (size_t i = 0; i < g.nodes.size(); ++i) {
        const int idx = static_cast<int>(i);
        const GraphNode &mn = g.nodes[i];
        if ((mn.atomicNumber != 15 && mn.atomicNumber != 33 && mn.atomicNumber != 51) ||
            mn.totalH != 0 || mn.neighbors.size() != 3 || nodeInRings(idx, ctx.localRings)) continue;
        const int zTarget = (mn.atomicNumber == 15) ? 34 : 16;
        std::vector<ArmPair> cand;
        bool bad = false;
        for (size_t k = 0; k < mn.neighbors.size(); ++k) {
            int cOther = -1;
            if (mn.bondOrders[k] != 1 || !specMatchDivalentArm(g, mn.neighbors[k], idx, zTarget, ctx.localRings, cOther)) {
                bad = true; break;
            }
            cand.push_back({mn.neighbors[k], cOther});
        }
        if (!bad && cand.size() == 3) {
            if (mNode >= 0) return false;
            mNode = idx; mZ = mn.atomicNumber; arms = std::move(cand);
        }
    }
    if (mNode < 0 || specAtomHasStereocenter(ctx.mol, g.nodes[mNode].indigoIdx)) return false;
    std::set<int> fixed = {mNode}, visited;
    for (const auto &a : arms) fixed.insert(a.first);
    std::vector<QString> words;
    if (!collectAndNameArms(ctx, arms, mNode, fixed, visited, words) ||
        fixed.size() + visited.size() != g.nodes.size() || !triListAchiral(words)) return false;
    const QString lead = formatEsterGroupList(words);
    const QString tail = (mZ == 15) ? QStringLiteral(" phosphorotriselenoite")
                       : (mZ == 33) ? QStringLiteral(" arsenotrithioite")
                                    : QStringLiteral(" antimonotrithioite");
    return !lead.isEmpty() && specEmitBalancedName(lead + tail, outResult);
}

bool tryNameAchiralPhosphoroselenothioateOrStibaneChalcogenide(const SpecialtyNamerContext &ctx, IupacResult &outResult) {
    const Graph &g = ctx.g;
    int pNode = -1, pDbl = -1, pDblZ = 0;
    std::vector<ArmPair> oArms, sArms, seArms;
    int sbNode = -1, sbDbl = -1, sbDblZ = 0;
    std::vector<int> sbCArms;
    for (size_t i = 0; i < g.nodes.size(); ++i) {
        const int idx = static_cast<int>(i);
        const GraphNode &nd = g.nodes[i];
        if (nd.totalH != 0 || nd.neighbors.size() != 4 || nodeInRings(idx, ctx.localRings)) continue;
        if (nd.atomicNumber == 15) {
            int dCand = -1, dzCand = 0;
            std::vector<ArmPair> oCand, sCand, seCand;
            bool bad = false;
            for (size_t k = 0; k < nd.neighbors.size(); ++k) {
                const int nb = nd.neighbors[k], ord = nd.bondOrders[k];
                const GraphNode &nn = g.nodes[nb];
                int cOther = -1;
                if (dCand < 0 && (specIsTermChalc(nn, ord, 16) || specIsTermChalc(nn, ord, 34))) { dCand = nb; dzCand = nn.atomicNumber; }
                else if (ord == 1 && specMatchDivalentArm(g, nb, idx, 8, ctx.localRings, cOther)) oCand.push_back({nb, cOther});
                else if (ord == 1 && specMatchDivalentArm(g, nb, idx, 16, ctx.localRings, cOther)) sCand.push_back({nb, cOther});
                else if (ord == 1 && specMatchDivalentArm(g, nb, idx, 34, ctx.localRings, cOther)) seCand.push_back({nb, cOther});
                else { bad = true; break; }
            }
            const bool isOOSeS = !bad && dzCand == 16 && oCand.size() == 2 && seCand.size() == 1 && sCand.empty();
            const bool isOOSSe = !bad && dzCand == 34 && oCand.size() == 2 && sCand.size() == 1 && seCand.empty();
            const bool isTetraSe = !bad && dzCand == 34 && oCand.empty() && sCand.empty() && seCand.size() == 3;
            if (isOOSeS || isOOSSe || isTetraSe) {
                if (pNode >= 0) return false;
                pNode = idx; pDbl = dCand; pDblZ = dzCand;
                oArms = std::move(oCand); sArms = std::move(sCand); seArms = std::move(seCand);
            }
        } else if (nd.atomicNumber == 51) {
            int dCand = -1, dzCand = 0;
            std::vector<int> cCand;
            bool bad = false;
            for (size_t k = 0; k < nd.neighbors.size(); ++k) {
                const int nb = nd.neighbors[k], ord = nd.bondOrders[k];
                const GraphNode &nn = g.nodes[nb];
                if (dCand < 0 && (specIsTermChalc(nn, ord, 16) || specIsTermChalc(nn, ord, 34))) { dCand = nb; dzCand = nn.atomicNumber; }
                else if (ord == 1 && nn.atomicNumber == 6) cCand.push_back(nb);
                else { bad = true; break; }
            }
            if (!bad && dCand >= 0 && cCand.size() == 3) {
                if (sbNode >= 0) return false;
                sbNode = idx; sbDbl = dCand; sbDblZ = dzCand; sbCArms = std::move(cCand);
            }
        }
    }
    if (pNode >= 0) {
        if (specAtomHasStereocenter(ctx.mol, g.nodes[pNode].indigoIdx)) return false;
        std::set<int> fixed = {pNode, pDbl}, visited;
        for (const auto &a : oArms) fixed.insert(a.first);
        for (const auto &a : sArms) fixed.insert(a.first);
        for (const auto &a : seArms) fixed.insert(a.first);
        std::vector<QString> oWords, sWords, seWords;
        if (!collectAndNameArms(ctx, oArms, pNode, fixed, visited, oWords) ||
            !collectAndNameArms(ctx, sArms, pNode, fixed, visited, sWords) ||
            !collectAndNameArms(ctx, seArms, pNode, fixed, visited, seWords) ||
            fixed.size() + visited.size() != g.nodes.size()) return false;
        if (oArms.empty()) {
            if (!triListAchiral(seWords)) return false;
            const QString lead = formatEsterGroupList(seWords);
            return !lead.isEmpty() && specEmitBalancedName(lead + QStringLiteral(" phosphorotetraselenoate"), outResult);
        }
        if (oWords[0] != oWords[1]) return false;
        const QString thirdLoc = (pDblZ == 16) ? QStringLiteral("Se") : QStringLiteral("S");
        const QString thirdWord = (pDblZ == 16) ? seWords[0] : sWords[0];
        const QString lead = formatLocantPrefixedEsterWords({
            {QStringLiteral("O"), oWords[0]}, {QStringLiteral("O"), oWords[1]}, {thirdLoc, thirdWord}
        });
        return !lead.isEmpty() && specEmitBalancedName(lead + QStringLiteral(" phosphoroselenothioate"), outResult);
    }
    if (sbNode < 0 || specAtomHasStereocenter(ctx.mol, g.nodes[sbNode].indigoIdx)) return false;
    const std::set<int> fixed = {sbNode, sbDbl};
    std::set<int> visited;
    std::map<QString, int> subCounts;
    for (int ca : sbCArms) {
        if (!collectArmNodes(ctx, ca, sbNode, fixed, visited)) return false;
        const QString w = specNameLeadWord(ctx, ca, sbNode, {});
        if (w.isEmpty()) return false;
        subCounts[w]++;
    }
    if (2 + visited.size() != g.nodes.size() || subCounts.size() > 2) return false;
    const QString prefix = iupacFormatMononuclearPrefix(subCounts);
    const QString tail = (sbDblZ == 16) ? QStringLiteral("stibane sulfide") : QStringLiteral("stibane selenide");
    return !prefix.isEmpty() && specEmitBalancedName(prefix + tail, outResult);
}

} // namespace

bool tryNamePnictogenAmineChalcogenoborane(const SpecialtyNamerContext &ctx, IupacResult &outResult) {
    if (ctx.mol < 0 || !specHasCleanNeutralOrNitroState(ctx.mol, ctx.g)) return false;
    return tryNameAchiralPnictogenAmine(ctx, outResult) ||
           tryNameChalcogenoboraneOrTriselenoborate(ctx, outResult) ||
           tryNameAchiralPnictogenTrithioiteOrTriselenoite(ctx, outResult) ||
           tryNameAchiralPhosphoroselenothioateOrStibaneChalcogenide(ctx, outResult);
}

} // namespace specialty_internal
