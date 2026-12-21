#include "IupacSpecialtyInternal.h"
#include "IupacOniumSaltNamer.h"
#include "indigo.h"
#include <QStringList>
#include <algorithm>
#include <map>
#include <set>
#include <vector>

namespace specialty_internal {

namespace {

bool collectArmNodes(const SpecialtyNamerContext &ctx, int startC, int attachParent,
                     const std::set<int> &forbiddenTargets, bool allowEtherAndRings, std::set<int> &outVisited) {
    const Graph &g = ctx.g;
    if (!isValidIdx(g, startC) || g.nodes[startC].atomicNumber != 6 ||
        forbiddenTargets.count(startC) || outVisited.count(startC)) return false;
    std::set<int> local = {startC};
    std::vector<int> q = {startC}, oxos;
    for (size_t qi = 0; qi < q.size(); ++qi) {
        const int u = q[qi], uz = g.nodes[u].atomicNumber;
        if (allowEtherAndRings) {
            if (uz == 14 || uz == 32 || uz == 50) return false;
            if ((uz == 16 || uz == 15 || uz == 34 || uz == 33 || uz == 52 || uz == 51 || uz == 5) && g.nodes[u].neighbors.size() >= 3) return false;
            if ((uz == 8 || uz == 16 || uz == 34 || uz == 52) && g.nodes[u].totalH >= 1) return false;
        }
        for (size_t k = 0; k < g.nodes[u].neighbors.size(); ++k) {
            const int v = g.nodes[u].neighbors[k], ord = g.nodes[u].bondOrders[k];
            if (!isValidIdx(g, v) || g.nodes[v].atomicNumber <= 1 || (u == startC && v == attachParent)) continue;
            if (forbiddenTargets.count(v) || outVisited.count(v)) return false;
            const GraphNode &vn = g.nodes[v];
            if (vn.atomicNumber == 7 && !nodeInRings(v, ctx.localRings)) {
                if (ord != 1 || !specIsGraphNitroTriad(g, ctx.mol, v, oxos) || !local.insert(v).second) return false;
                for (int oi : oxos) if (forbiddenTargets.count(oi) || outVisited.count(oi) || !local.insert(oi).second) return false;
                continue;
            }
            if (allowEtherAndRings) {
                if (uz == 6 && ((ord == 2 && (vn.atomicNumber == 8 || vn.atomicNumber == 16 || vn.atomicNumber == 34)) || (ord == 3 && vn.atomicNumber == 7))) return false;
                if (local.insert(v).second) q.push_back(v);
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
            !collectArmNodes(ctx, nb, nNode, fixed, false, visited)) return false;
        const QString nm = specNameLeadWord(ctx, nb, nNode, {centerNode});
        if (nm.isEmpty()) return false;
        outSubs.push_back(nm);
    }
    if (outSubs.size() > 2) return false;
    std::sort(outSubs.begin(), outSubs.end(), alphaSubLess);
    return true;
}

QString formatEsterGroupList(const std::vector<QString> &words) {
    if (words.empty()) return QString();
    std::map<QString, int> counts;
    for (const QString &w : words) {
        if (w.isEmpty()) return QString();
        counts[w]++;
    }
    std::vector<std::pair<QString, QString>> items;
    items.reserve(counts.size());
    for (const auto &kv : counts) {
        const QString tok = (kv.second > 1) ? formatMultipliedSub(kv.second, kv.first) : wrapIfComplex(kv.first);
        if (tok.isEmpty()) return QString();
        items.push_back({kv.first, tok});
    }
    std::sort(items.begin(), items.end(), [](const auto &a, const auto &b) { return alphaSubLess(a.first, b.first); });
    QStringList out;
    for (const auto &it : items) out.append(it.second);
    return out.join(QLatin1Char(' '));
}

QString buildSulfurOxoacidProxy(int mol, const Graph &g, int anchorNode, const std::set<int> &keepSet) {
    std::vector<int> remIndigo;
    for (size_t i = 0; i < g.nodes.size(); ++i) {
        if (!keepSet.count(static_cast<int>(i))) remIndigo.push_back(g.nodes[i].indigoIdx);
    }
    const int probe = indigoClone(mol);
    if (probe < 0) return QString();
    const int aHandle = indigoGetAtom(probe, g.nodes[anchorNode].indigoIdx);
    if (aHandle < 0) { indigoFree(probe); return QString(); }
    std::sort(remIndigo.begin(), remIndigo.end());
    if (!remIndigo.empty() && indigoRemoveAtoms(probe, static_cast<int>(remIndigo.size()), remIndigo.data()) < 0) {
        indigoFree(aHandle); indigoFree(probe); return QString();
    }
    const int oHandle = indigoAddAtom(probe, "O");
    const int bh = (oHandle >= 0) ? indigoAddBond(aHandle, oHandle, 1) : -1;
    if (bh >= 0) indigoFree(bh);
    if (oHandle >= 0) indigoFree(oHandle);
    indigoFree(aHandle);
    if (bh < 0) { indigoFree(probe); return QString(); }
    indigoAromatize(probe);
    const IupacResult res = IupacNamer::generateName(probe);
    indigoFree(probe);
    return res.success ? res.name : QString();
}

bool matchSingleTermChalcEnd(const Graph &g, int node, int midNode, int zTarget,
                             const std::vector<std::set<int>> &rings, int &outC) {
    if (!isValidIdx(g, node) || nodeInRings(node, rings)) return false;
    const GraphNode &nn = g.nodes[node];
    if (nn.atomicNumber != zTarget || nn.totalH != 0 || nn.neighbors.size() != 2 ||
        nn.bondOrders[0] != 1 || nn.bondOrders[1] != 1) return false;
    outC = (nn.neighbors[0] == midNode) ? nn.neighbors[1] : nn.neighbors[0];
    return isValidIdx(g, outC) && g.nodes[outC].atomicNumber == 6;
}

bool tryNameOrganohaloboraneOrTrithioborate(const SpecialtyNamerContext &ctx, IupacResult &outResult) {
    const Graph &g = ctx.g;
    int bNode = -1;
    std::vector<int> halNodes, cArms;
    std::vector<std::pair<int, int>> sArms;
    for (size_t i = 0; i < g.nodes.size(); ++i) {
        const int idx = static_cast<int>(i);
        const GraphNode &bn = g.nodes[i];
        if (bn.atomicNumber != 5 || bn.totalH != 0 || bn.neighbors.size() != 3 || nodeInRings(idx, ctx.localRings)) continue;
        std::vector<int> hCand, cCand;
        std::vector<std::pair<int, int>> sCand;
        bool bad = false;
        for (size_t k = 0; k < bn.neighbors.size(); ++k) {
            if (bn.bondOrders[k] != 1) { bad = true; break; }
            const int nb = bn.neighbors[k];
            const GraphNode &nn = g.nodes[nb];
            int cOther = -1;
            if (isHalogenZ(nn.atomicNumber) && nn.neighbors.size() == 1 && nn.totalH == 0) hCand.push_back(nb);
            else if (nn.atomicNumber == 6) cCand.push_back(nb);
            else if (specMatchDivalentArm(g, nb, idx, 16, ctx.localRings, cOther)) sCand.push_back({nb, cOther});
            else { bad = true; break; }
        }
        const bool isHalo = !bad && !hCand.empty() && !cCand.empty() && sCand.empty() && hCand.size() + cCand.size() == 3;
        const bool isThio = !bad && sCand.size() == 3 && hCand.empty() && cCand.empty();
        if (isHalo || isThio) {
            if (bNode >= 0) return false;
            bNode = idx; halNodes = std::move(hCand); cArms = std::move(cCand); sArms = std::move(sCand);
        }
    }
    if (bNode < 0) return false;
    std::set<int> fixed = {bNode}, visited;
    for (int hn : halNodes) fixed.insert(hn);
    for (const auto &sa : sArms) fixed.insert(sa.first);
    for (int ca : cArms) if (!collectArmNodes(ctx, ca, bNode, fixed, false, visited)) return false;
    for (const auto &sa : sArms) if (!collectArmNodes(ctx, sa.second, sa.first, fixed, false, visited)) return false;
    if (fixed.size() + visited.size() != g.nodes.size()) return false;
    if (!sArms.empty()) {
        std::vector<QString> words;
        for (const auto &sa : sArms) {
            const QString w = specNameLeadWord(ctx, sa.second, sa.first, {bNode});
            if (w.isEmpty()) return false;
            words.push_back(w);
        }
        const QString list = formatEsterGroupList(words);
        return !list.isEmpty() && specEmitBalancedName(list + QStringLiteral(" trithioborate"), outResult);
    }
    std::map<QString, int> subCounts;
    for (int hn : halNodes) subCounts[iupacHalogenPrefix(g.nodes[hn].atomicNumber)]++;
    for (int ca : cArms) {
        const QString w = specNameLeadWord(ctx, ca, bNode, {});
        if (w.isEmpty()) return false;
        subCounts[w]++;
    }
    const QString prefix = iupacFormatMononuclearPrefix(subCounts);
    return !prefix.isEmpty() && specEmitBalancedName(prefix + QStringLiteral("borane"), outResult);
}

bool tryNameAchiralHalophosphaneOrHaloarsane(const SpecialtyNamerContext &ctx, IupacResult &outResult) {
    const Graph &g = ctx.g;
    int mNode = -1;
    std::vector<int> halNodes, cArms;
    for (size_t i = 0; i < g.nodes.size(); ++i) {
        const int idx = static_cast<int>(i);
        const GraphNode &mn = g.nodes[i];
        if ((mn.atomicNumber != 15 && mn.atomicNumber != 33) || mn.totalH != 0 ||
            mn.neighbors.size() != 3 || nodeInRings(idx, ctx.localRings)) continue;
        std::vector<int> hCand, cCand;
        bool bad = false;
        for (size_t k = 0; k < mn.neighbors.size(); ++k) {
            if (mn.bondOrders[k] != 1) { bad = true; break; }
            const int nb = mn.neighbors[k];
            const GraphNode &nn = g.nodes[nb];
            if (isHalogenZ(nn.atomicNumber) && nn.neighbors.size() == 1 && nn.totalH == 0) hCand.push_back(nb);
            else if (nn.atomicNumber == 6) cCand.push_back(nb);
            else { bad = true; break; }
        }
        if (!bad && !hCand.empty() && !cCand.empty() && hCand.size() + cCand.size() == 3) {
            if (mNode >= 0) return false;
            mNode = idx; halNodes = std::move(hCand); cArms = std::move(cCand);
        }
    }
    if (mNode < 0 || specAtomHasStereocenter(ctx.mol, g.nodes[mNode].indigoIdx)) return false;
    std::set<int> fixed = {mNode}, visited;
    for (int hn : halNodes) fixed.insert(hn);
    for (int ca : cArms) if (!collectArmNodes(ctx, ca, mNode, fixed, false, visited)) return false;
    if (fixed.size() + visited.size() != g.nodes.size()) return false;
    std::map<QString, int> subCounts;
    for (int hn : halNodes) subCounts[iupacHalogenPrefix(g.nodes[hn].atomicNumber)]++;
    for (int ca : cArms) {
        const QString w = specNameLeadWord(ctx, ca, mNode, {});
        if (w.isEmpty()) return false;
        subCounts[w]++;
    }
    if (subCounts.size() > 2) return false;
    const QString prefix = iupacFormatMononuclearPrefix(subCounts);
    const QString stem = (g.nodes[mNode].atomicNumber == 15) ? QStringLiteral("phosphane") : QStringLiteral("arsane");
    return !prefix.isEmpty() && specEmitBalancedName(prefix + stem, outResult);
}

bool tryNameAchiralPhosphorousTriamideOrTrithioite(const SpecialtyNamerContext &ctx, IupacResult &outResult) {
    const Graph &g = ctx.g;
    int pNode = -1;
    std::vector<int> nNodes;
    std::vector<std::pair<int, int>> sArms;
    for (size_t i = 0; i < g.nodes.size(); ++i) {
        const int idx = static_cast<int>(i);
        const GraphNode &pn = g.nodes[i];
        if (pn.atomicNumber != 15 || pn.totalH != 0 || pn.neighbors.size() != 3 || nodeInRings(idx, ctx.localRings)) continue;
        std::vector<int> nCand;
        std::vector<std::pair<int, int>> sCand;
        bool bad = false;
        for (size_t k = 0; k < pn.neighbors.size(); ++k) {
            if (pn.bondOrders[k] != 1) { bad = true; break; }
            const int nb = pn.neighbors[k];
            const GraphNode &nn = g.nodes[nb];
            int cOther = -1;
            if (nn.atomicNumber == 7 && !nodeInRings(nb, ctx.localRings) &&
                static_cast<int>(nn.neighbors.size()) + nn.totalH == 3) nCand.push_back(nb);
            else if (specMatchDivalentArm(g, nb, idx, 16, ctx.localRings, cOther)) sCand.push_back({nb, cOther});
            else { bad = true; break; }
        }
        const bool isAm = !bad && nCand.size() == 3 && sCand.empty();
        const bool isTh = !bad && sCand.size() == 3 && nCand.empty();
        if (isAm || isTh) {
            if (pNode >= 0) return false;
            pNode = idx; nNodes = std::move(nCand); sArms = std::move(sCand);
        }
    }
    if (pNode < 0 || specAtomHasStereocenter(ctx.mol, g.nodes[pNode].indigoIdx)) return false;
    if (!sArms.empty()) {
        std::set<int> fixed = {pNode}, visited;
        for (const auto &sa : sArms) fixed.insert(sa.first);
        for (const auto &sa : sArms) if (!collectArmNodes(ctx, sa.second, sa.first, fixed, false, visited)) return false;
        if (fixed.size() + visited.size() != g.nodes.size()) return false;
        std::vector<QString> words;
        for (const auto &sa : sArms) {
            const QString w = specNameLeadWord(ctx, sa.second, sa.first, {pNode});
            if (w.isEmpty()) return false;
            words.push_back(w);
        }
        if (std::set<QString>(words.begin(), words.end()).size() > 2) return false;
        const QString list = formatEsterGroupList(words);
        return !list.isEmpty() && specEmitBalancedName(list + QStringLiteral(" phosphorotrithioite"), outResult);
    }
    const std::set<int> fixed = {pNode, nNodes[0], nNodes[1], nNodes[2]};
    std::set<int> visited;
    std::vector<std::vector<QString>> nArms(3);
    for (size_t m = 0; m < 3; ++m) {
        if (!collectNArms(ctx, nNodes[m], pNode, fixed, visited, nArms[m])) return false;
    }
    if (4 + visited.size() != g.nodes.size()) return false;
    if (nArms[0] != nArms[1] && nArms[0] != nArms[2] && nArms[1] != nArms[2]) return false;
    const QString tail = QStringLiteral("phosphorous triamide");
    if (nArms[0].empty() && nArms[1].empty() && nArms[2].empty()) return specEmitBalancedName(tail, outResult);
    std::sort(nArms.begin(), nArms.end(), [](const auto &a, const auto &b) {
        if (a.size() != b.size()) return a.size() > b.size();
        for (size_t k = 0; k < a.size(); ++k) if (a[k] != b[k]) return alphaSubLess(a[k], b[k]);
        return false;
    });
    const char *locs[3] = {"N", "N'", "N''"};
    std::map<QString, QStringList> locMap;
    for (size_t m = 0; m < 3; ++m) for (const QString &s : nArms[m]) locMap[s].append(QLatin1String(locs[m]));
    std::vector<std::pair<QString, QStringList>> groups(locMap.begin(), locMap.end());
    std::sort(groups.begin(), groups.end(), [](const auto &a, const auto &b) { return alphaSubLess(a.first, b.first); });
    QStringList parts;
    for (const auto &grp : groups) {
        const QString mul = formatMultipliedSub(static_cast<int>(grp.second.size()), grp.first);
        if (mul.isEmpty()) return false;
        parts.append(grp.second.join(QLatin1Char(',')) + QLatin1Char('-') + mul);
    }
    return specEmitBalancedName(parts.join(QLatin1Char('-')) + tail, outResult);
}

bool tryNameSeOrganylSulfonoOrSulfinoselenoate(const SpecialtyNamerContext &ctx, IupacResult &outResult) {
    const Graph &g = ctx.g;
    int sNode = -1, cCore = -1, seNode = -1, seC = -1;
    std::vector<int> oxoNodes;
    for (size_t i = 0; i < g.nodes.size(); ++i) {
        const int idx = static_cast<int>(i);
        const GraphNode &sn = g.nodes[i];
        if (sn.atomicNumber != 16 || sn.totalH != 0 || nodeInRings(idx, ctx.localRings) ||
            (sn.neighbors.size() != 3 && sn.neighbors.size() != 4)) continue;
        std::vector<int> oCand;
        int cCand = -1, seCand = -1, seCCand = -1;
        bool bad = false;
        for (size_t k = 0; k < sn.neighbors.size(); ++k) {
            const int nb = sn.neighbors[k], ord = sn.bondOrders[k];
            const GraphNode &nn = g.nodes[nb];
            int cOther = -1;
            if (specIsTermChalc(nn, ord, 8)) oCand.push_back(nb);
            else if (ord == 1 && nn.atomicNumber == 6 && cCand < 0) cCand = nb;
            else if (ord == 1 && seCand < 0 && specMatchDivalentArm(g, nb, idx, 34, ctx.localRings, cOther)) {
                seCand = nb; seCCand = cOther;
            } else { bad = true; break; }
        }
        if (!bad && (oCand.size() == 1 || oCand.size() == 2) && oCand.size() + 2 == sn.neighbors.size() &&
            cCand >= 0 && seCand >= 0) {
            if (sNode >= 0) return false;
            sNode = idx; oxoNodes = std::move(oCand); cCore = cCand; seNode = seCand; seC = seCCand;
        }
    }
    if (sNode < 0) return false;
    const bool isSulfinyl = (oxoNodes.size() == 1);
    if (isSulfinyl && specAtomHasStereocenter(ctx.mol, g.nodes[sNode].indigoIdx)) return false;
    std::set<int> fixed = {sNode, seNode};
    for (int ox : oxoNodes) fixed.insert(ox);
    std::set<int> seVis, coreVis;
    if (!collectArmNodes(ctx, seC, seNode, fixed, false, seVis)) return false;
    std::set<int> forbidCore = fixed; forbidCore.insert(seVis.begin(), seVis.end());
    if (!collectArmNodes(ctx, cCore, sNode, forbidCore, true, coreVis) ||
        fixed.size() + seVis.size() + coreVis.size() != g.nodes.size()) return false;
    std::set<int> keepCore = coreVis; keepCore.insert(sNode);
    for (int ox : oxoNodes) keepCore.insert(ox);
    const QString acid = buildSulfurOxoacidProxy(ctx.mol, g, sNode, keepCore);
    const QString suf = isSulfinyl ? QStringLiteral("sulfinic acid") : QStringLiteral("sulfonic acid");
    const QString disuf = isSulfinyl ? QStringLiteral("disulfinic acid") : QStringLiteral("disulfonic acid");
    const QString trisuf = isSulfinyl ? QStringLiteral("trisulfinic acid") : QStringLiteral("trisulfonic acid");
    if (!acid.endsWith(suf) || acid.endsWith(disuf) || acid.endsWith(trisuf)) return false;
    const QString rep = isSulfinyl ? QStringLiteral("sulfinoselenoate") : QStringLiteral("sulfonoselenoate");
    const QString tail = acid.left(acid.length() - suf.length()) + rep;
    const QString seWord = specNameLeadWord(ctx, seC, seNode, {sNode});
    return !seWord.isEmpty() && specEmitBalancedName(QStringLiteral("Se-") + wrapIfComplex(seWord) + QLatin1Char(' ') + tail, outResult);
}

bool tryNameDiorganylTrisulfaneOrTriselane(const SpecialtyNamerContext &ctx, IupacResult &outResult) {
    const Graph &g = ctx.g;
    int midNode = -1, e1 = -1, e2 = -1, c1 = -1, c2 = -1, zChalc = 0;
    for (size_t i = 0; i < g.nodes.size(); ++i) {
        const int idx = static_cast<int>(i);
        const GraphNode &mn = g.nodes[i];
        if ((mn.atomicNumber != 16 && mn.atomicNumber != 34) || mn.totalH != 0 ||
            mn.neighbors.size() != 2 || nodeInRings(idx, ctx.localRings) ||
            mn.bondOrders[0] != 1 || mn.bondOrders[1] != 1) continue;
        const int nA = mn.neighbors[0], nB = mn.neighbors[1];
        int cA = -1, cB = -1;
        if (nA != nB && matchSingleTermChalcEnd(g, nA, idx, mn.atomicNumber, ctx.localRings, cA) &&
            matchSingleTermChalcEnd(g, nB, idx, mn.atomicNumber, ctx.localRings, cB) && cA != cB) {
            if (midNode >= 0) return false;
            midNode = idx; e1 = nA; e2 = nB; c1 = cA; c2 = cB; zChalc = mn.atomicNumber;
        }
    }
    if (midNode < 0) return false;
    const std::set<int> fixed = {midNode, e1, e2};
    std::set<int> vis1, vis2;
    if (!collectArmNodes(ctx, c1, e1, fixed, false, vis1)) return false;
    std::set<int> forbid2 = fixed; forbid2.insert(vis1.begin(), vis1.end());
    if (!collectArmNodes(ctx, c2, e2, forbid2, false, vis2) ||
        3 + vis1.size() + vis2.size() != g.nodes.size()) return false;
    QString w1 = specNameLeadWord(ctx, c1, e1, {midNode});
    QString w2 = specNameLeadWord(ctx, c2, e2, {midNode});
    if (w1.isEmpty() || w2.isEmpty()) return false;
    const QString stem = (zChalc == 16) ? QStringLiteral("trisulfane") : QStringLiteral("triselane");
    if (w1 == w2) {
        const QString mul = formatMultipliedSub(2, w1);
        return !mul.isEmpty() && specEmitBalancedName(QStringLiteral("1,3-") + mul + stem, outResult);
    }
    if (alphaSubLess(w2, w1)) std::swap(w1, w2);
    return specEmitBalancedName(QStringLiteral("1-") + wrapIfComplex(w1) + QStringLiteral("-3-") +
                                wrapIfComplex(w2) + stem, outResult);
}

} // namespace

bool tryNameHaloboranePhosphaneTrisulfane(const SpecialtyNamerContext &ctx, IupacResult &outResult) {
    if (ctx.mol < 0 || !specHasCleanNeutralOrNitroState(ctx.mol, ctx.g)) return false;
    return tryNameOrganohaloboraneOrTrithioborate(ctx, outResult) ||
           tryNameAchiralHalophosphaneOrHaloarsane(ctx, outResult) ||
           tryNameAchiralPhosphorousTriamideOrTrithioite(ctx, outResult) ||
           tryNameSeOrganylSulfonoOrSulfinoselenoate(ctx, outResult) ||
           tryNameDiorganylTrisulfaneOrTriselane(ctx, outResult);
}

} // namespace specialty_internal
