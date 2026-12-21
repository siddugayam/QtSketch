#include "IupacSpecialtyInternal.h"
#include "indigo.h"
#include <QStringList>
#include <algorithm>
#include <map>
#include <set>
#include <vector>

namespace specialty_internal {

namespace {

bool isAcylLikeCarbon(const Graph &g, int cIdx) {
    if (!isValidIdx(g, cIdx) || g.nodes[cIdx].atomicNumber != 6) return false;
    const GraphNode &cn = g.nodes[cIdx];
    for (size_t k = 0; k < cn.neighbors.size(); ++k) {
        if (cn.bondOrders[k] >= 2 && g.nodes[cn.neighbors[k]].atomicNumber != 6) return true;
    }
    return false;
}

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
            if (uz == 14) return false;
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

QString buildProxyParent(int mol, const Graph &g, int anchorNode, const std::set<int> &keepSet, int mode) {
    std::vector<int> remIndigo;
    for (size_t i = 0; i < g.nodes.size(); ++i) if (!keepSet.count(static_cast<int>(i))) remIndigo.push_back(g.nodes[i].indigoIdx);
    const int probe = indigoClone(mol);
    if (probe < 0) return QString();
    const int aHandle = indigoGetAtom(probe, g.nodes[anchorNode].indigoIdx);
    if (aHandle < 0) { indigoFree(probe); return QString(); }
    std::sort(remIndigo.begin(), remIndigo.end());
    if (!remIndigo.empty() && indigoRemoveAtoms(probe, static_cast<int>(remIndigo.size()), remIndigo.data()) < 0) {
        indigoFree(aHandle); indigoFree(probe); return QString();
    }
    bool ok = true;
    if (mode == 1) {
        const int h = indigoAddAtom(probe, "O");
        const int bh = (h >= 0) ? indigoAddBond(aHandle, h, 1) : -1;
        if (bh >= 0) indigoFree(bh);
        if (h >= 0) indigoFree(h);
        ok = (bh >= 0);
    } else if (mode == 2) {
        indigoResetAtom(aHandle, "O"); indigoSetCharge(aHandle, 0);
    }
    indigoFree(aHandle);
    if (!ok) { indigoFree(probe); return QString(); }
    indigoAromatize(probe);
    const IupacResult res = IupacNamer::generateName(probe);
    indigoFree(probe);
    return res.success ? res.name : QString();
}

bool tryNamePeroxyCarboxylateEster(const SpecialtyNamerContext &ctx, IupacResult &outResult) {
    const Graph &g = ctx.g;
    int cAcyl = -1, oOxo = -1, o1 = -1, o2 = -1, cPerox = -1, cCore = -1;
    for (size_t i = 0; i < g.nodes.size(); ++i) {
        const int idx = static_cast<int>(i);
        const GraphNode &cn = g.nodes[i];
        if (cn.atomicNumber != 6 || nodeInRings(idx, ctx.localRings) || static_cast<int>(cn.neighbors.size()) + cn.totalH != 3) continue;
        int oxCand = -1, o1Cand = -1, o2Cand = -1, pCand = -1, coreCand = -1;
        bool bad = false;
        for (size_t k = 0; k < cn.neighbors.size(); ++k) {
            const int nb = cn.neighbors[k], ord = cn.bondOrders[k];
            const GraphNode &nn = g.nodes[nb];
            if (specIsTermChalc(nn, ord, 8) && oxCand < 0) oxCand = nb;
            else if (ord == 1 && o1Cand < 0 && nn.atomicNumber == 8 && !nodeInRings(nb, ctx.localRings) &&
                     nn.totalH == 0 && nn.neighbors.size() == 2 && nn.bondOrders[0] == 1 && nn.bondOrders[1] == 1) {
                const int nxt = (nn.neighbors[0] == idx) ? nn.neighbors[1] : nn.neighbors[0];
                const GraphNode &on2 = g.nodes[nxt];
                if (isValidIdx(g, nxt) && on2.atomicNumber == 8 && !nodeInRings(nxt, ctx.localRings) &&
                    on2.totalH == 0 && on2.neighbors.size() == 2 && on2.bondOrders[0] == 1 && on2.bondOrders[1] == 1) {
                    const int cArm = (on2.neighbors[0] == nb) ? on2.neighbors[1] : on2.neighbors[0];
                    if (isValidIdx(g, cArm) && g.nodes[cArm].atomicNumber == 6 && !isAcylLikeCarbon(g, cArm)) {
                        o1Cand = nb; o2Cand = nxt; pCand = cArm;
                        continue;
                    }
                }
                bad = true; break;
            } else if (ord == 1 && nn.atomicNumber == 6 && coreCand < 0) coreCand = nb;
            else { bad = true; break; }
        }
        if (!bad && oxCand >= 0 && o1Cand >= 0 && (coreCand >= 0 || cn.totalH == 1)) {
            if (cAcyl >= 0) return false;
            cAcyl = idx; oOxo = oxCand; o1 = o1Cand; o2 = o2Cand; cPerox = pCand; cCore = coreCand;
        }
    }
    if (cAcyl < 0) return false;
    const std::set<int> fixed = {cAcyl, oOxo, o1, o2};
    std::set<int> peroxVisited, coreVisited;
    if (!collectArmNodes(ctx, cPerox, o2, fixed, false, peroxVisited)) return false;
    std::set<int> forbidCore = fixed; forbidCore.insert(peroxVisited.begin(), peroxVisited.end());
    if (cCore >= 0 && !collectArmNodes(ctx, cCore, cAcyl, forbidCore, true, coreVisited)) return false;
    if (4 + peroxVisited.size() + coreVisited.size() != g.nodes.size()) return false;
    std::set<int> keepCore = coreVisited; keepCore.insert(cAcyl); keepCore.insert(oOxo);
    const QString acidName = buildProxyParent(ctx.mol, g, cAcyl, keepCore, 1);
    QString tail;
    if (acidName.endsWith(QStringLiteral("carboxylic acid")) && !acidName.endsWith(QStringLiteral("dicarboxylic acid")) &&
        !acidName.endsWith(QStringLiteral("tricarboxylic acid"))) {
        tail = acidName.left(acidName.length() - 15) + QStringLiteral("carboperoxoate");
    } else if (acidName.endsWith(QStringLiteral("oic acid")) && !acidName.endsWith(QStringLiteral("dioic acid")) &&
               !acidName.endsWith(QStringLiteral("trioic acid"))) {
        tail = acidName.left(acidName.length() - 8) + QStringLiteral("operoxoate");
    } else return false;
    const QString pWord = specNameLeadWord(ctx, cPerox, o2, {o1, cAcyl});
    return !pWord.isEmpty() && specEmitBalancedName(wrapIfComplex(pWord) + QLatin1Char(' ') + tail, outResult);
}

bool tryNameSelenoamideOrSelenourea(const SpecialtyNamerContext &ctx, IupacResult &outResult) {
    const Graph &g = ctx.g;
    int cAcyl = -1, seOxo = -1, cCore = -1;
    std::vector<int> nNodes;
    for (size_t i = 0; i < g.nodes.size(); ++i) {
        const int idx = static_cast<int>(i);
        const GraphNode &cn = g.nodes[i];
        if (cn.atomicNumber != 6 || nodeInRings(idx, ctx.localRings) || static_cast<int>(cn.neighbors.size()) + cn.totalH != 3) continue;
        int seCand = -1, coreCand = -1;
        std::vector<int> nCand;
        bool bad = false;
        for (size_t k = 0; k < cn.neighbors.size(); ++k) {
            const int nb = cn.neighbors[k], ord = cn.bondOrders[k];
            const GraphNode &nn = g.nodes[nb];
            if (specIsTermChalc(nn, ord, 34) && seCand < 0) seCand = nb;
            else if (ord == 1 && nn.atomicNumber == 7 && !nodeInRings(nb, ctx.localRings)) nCand.push_back(nb);
            else if (ord == 1 && nn.atomicNumber == 6 && coreCand < 0) coreCand = nb;
            else { bad = true; break; }
        }
        const bool isAm = !bad && seCand >= 0 && nCand.size() == 1 && (coreCand >= 0 || cn.totalH == 1);
        const bool isUr = !bad && seCand >= 0 && nCand.size() == 2 && coreCand < 0 && cn.totalH == 0;
        if (isAm || isUr) {
            if (cAcyl >= 0) return false;
            cAcyl = idx; seOxo = seCand; cCore = coreCand; nNodes = std::move(nCand);
        }
    }
    if (cAcyl < 0) return false;
    if (nNodes.size() == 1) {
        const std::set<int> fixed = {cAcyl, seOxo, nNodes[0]};
        std::set<int> nVisited, coreVisited, allNodes;
        std::vector<QString> nSubs;
        if (!collectNArms(ctx, nNodes[0], cAcyl, fixed, nVisited, nSubs)) return false;
        std::set<int> forbidCore = fixed; forbidCore.insert(nVisited.begin(), nVisited.end());
        if (cCore >= 0 && !collectArmNodes(ctx, cCore, cAcyl, forbidCore, true, coreVisited)) return false;
        if (3 + nVisited.size() + coreVisited.size() != g.nodes.size()) return false;
        for (size_t i = 0; i < g.nodes.size(); ++i) allNodes.insert(static_cast<int>(i));
        const QString amide = buildProxyParent(ctx.mol, g, seOxo, allNodes, 2);
        if (amide.endsWith(QStringLiteral("carboxamide")) && !amide.endsWith(QStringLiteral("dicarboxamide")) &&
            !amide.endsWith(QStringLiteral("tricarboxamide"))) {
            return specEmitBalancedName(amide.left(amide.length() - 11) + QStringLiteral("carboselenoamide"), outResult);
        }
        if ((amide.endsWith(QStringLiteral("anamide")) || amide.endsWith(QStringLiteral("enamide")) || amide.endsWith(QStringLiteral("ynamide"))) &&
            !amide.endsWith(QStringLiteral("diamide")) && !amide.endsWith(QStringLiteral("triamide"))) {
            return specEmitBalancedName(amide.left(amide.length() - 5) + QStringLiteral("eselenoamide"), outResult);
        }
        return false;
    }
    const std::set<int> fixed = {cAcyl, seOxo, nNodes[0], nNodes[1]};
    std::set<int> visited;
    std::vector<QString> subsA, subsB;
    if (!collectNArms(ctx, nNodes[0], cAcyl, fixed, visited, subsA) ||
        !collectNArms(ctx, nNodes[1], cAcyl, fixed, visited, subsB) ||
        4 + visited.size() != g.nodes.size()) return false;
    if (subsA.empty() && subsB.empty()) return specEmitBalancedName(QStringLiteral("selenourea"), outResult);
    bool swapEnds = (subsB.size() > subsA.size());
    if (!swapEnds && subsA.size() == subsB.size()) {
        for (size_t k = 0; k < subsA.size(); ++k) {
            if (subsA[k] != subsB[k]) { swapEnds = alphaSubLess(subsB[k], subsA[k]); break; }
        }
    }
    if (swapEnds) std::swap(subsA, subsB);
    std::map<QString, QStringList> locMap;
    for (const QString &s : subsA) locMap[s].append(QStringLiteral("1"));
    for (const QString &s : subsB) locMap[s].append(QStringLiteral("3"));
    std::vector<std::pair<QString, QStringList>> groups(locMap.begin(), locMap.end());
    std::sort(groups.begin(), groups.end(), [](const auto &a, const auto &b) { return alphaSubLess(a.first, b.first); });
    QStringList parts;
    for (const auto &grp : groups) {
        const QString mul = formatMultipliedSub(grp.second.size(), grp.first);
        if (mul.isEmpty()) return false;
        parts.append(grp.second.join(QLatin1Char(',')) + QLatin1Char('-') + mul);
    }
    return specEmitBalancedName(parts.join(QLatin1Char('-')) + QStringLiteral("selenourea"), outResult);
}

bool tryNameTriorganylBorate(const SpecialtyNamerContext &ctx, IupacResult &outResult) {
    const Graph &g = ctx.g;
    int bNode = -1;
    std::vector<std::pair<int, int>> oxyArms;
    for (size_t i = 0; i < g.nodes.size(); ++i) {
        const int idx = static_cast<int>(i);
        const GraphNode &bn = g.nodes[i];
        if (bn.atomicNumber != 5 || bn.totalH != 0 || bn.neighbors.size() != 3 || nodeInRings(idx, ctx.localRings) ||
            bn.bondOrders[0] != 1 || bn.bondOrders[1] != 1 || bn.bondOrders[2] != 1) continue;
        std::vector<std::pair<int, int>> oCand;
        bool bad = false;
        for (int nb : bn.neighbors) {
            int cOther = -1;
            if (specMatchDivalentArm(g, nb, idx, 8, ctx.localRings, cOther)) oCand.push_back({nb, cOther});
            else { bad = true; break; }
        }
        if (!bad && oCand.size() == 3) {
            if (bNode >= 0) return false;
            bNode = idx; oxyArms = std::move(oCand);
        }
    }
    if (bNode < 0) return false;
    std::set<int> fixed = {bNode}, visited;
    for (const auto &oa : oxyArms) fixed.insert(oa.first);
    for (const auto &oa : oxyArms) if (!collectArmNodes(ctx, oa.second, oa.first, fixed, false, visited)) return false;
    if (4 + visited.size() != g.nodes.size()) return false;
    std::vector<QString> oWords;
    for (const auto &oa : oxyArms) {
        const QString s = specNameLeadWord(ctx, oa.second, oa.first, {bNode});
        if (s.isEmpty()) return false;
        oWords.push_back(s);
    }
    const QString lead = formatEsterGroupList(oWords);
    return !lead.isEmpty() && specEmitBalancedName(lead + QStringLiteral(" borate"), outResult);
}

bool tryNameOrganoarsenicOxyester(const SpecialtyNamerContext &ctx, IupacResult &outResult) {
    const Graph &g = ctx.g;
    int asNode = -1, oxoNode = -1;
    std::vector<std::pair<int, int>> oxyArms;
    std::vector<int> cArms;
    for (size_t i = 0; i < g.nodes.size(); ++i) {
        const int idx = static_cast<int>(i);
        const GraphNode &an = g.nodes[i];
        if (an.atomicNumber != 33 || an.totalH != 0 || nodeInRings(idx, ctx.localRings) ||
            (an.neighbors.size() != 3 && an.neighbors.size() != 4)) continue;
        int oxCand = -1;
        std::vector<std::pair<int, int>> oCand;
        std::vector<int> cCand;
        bool bad = false;
        for (size_t k = 0; k < an.neighbors.size(); ++k) {
            const int nb = an.neighbors[k], ord = an.bondOrders[k];
            int cOther = -1;
            if (specIsTermChalc(g.nodes[nb], ord, 8) && oxCand < 0) oxCand = nb;
            else if (ord == 1 && specMatchDivalentArm(g, nb, idx, 8, ctx.localRings, cOther)) oCand.push_back({nb, cOther});
            else if (ord == 1 && g.nodes[nb].atomicNumber == 6) cCand.push_back(nb);
            else { bad = true; break; }
        }
        const bool isAsIII = (an.neighbors.size() == 3 && oxCand < 0 && oCand.size() == 3 && cCand.empty());
        const bool isAsV = (an.neighbors.size() == 4 && oxCand >= 0 && !oCand.empty() && oCand.size() + cCand.size() == 3);
        if (!bad && (isAsIII || isAsV)) {
            if (asNode >= 0) return false;
            asNode = idx; oxoNode = oxCand; oxyArms = std::move(oCand); cArms = std::move(cCand);
        }
    }
    if (asNode < 0 || specAtomHasStereocenter(ctx.mol, g.nodes[asNode].indigoIdx)) return false;
    std::set<int> fixed = {asNode}, visited;
    if (oxoNode >= 0) fixed.insert(oxoNode);
    for (const auto &oa : oxyArms) fixed.insert(oa.first);
    for (const auto &oa : oxyArms) if (!collectArmNodes(ctx, oa.second, oa.first, fixed, false, visited)) return false;
    for (int ca : cArms) if (!collectArmNodes(ctx, ca, asNode, fixed, false, visited)) return false;
    if (fixed.size() + visited.size() != g.nodes.size()) return false;
    std::vector<QString> oWords, cWords;
    for (const auto &oa : oxyArms) {
        const QString s = specNameLeadWord(ctx, oa.second, oa.first, {asNode});
        if (s.isEmpty()) return false;
        oWords.push_back(s);
    }
    for (int ca : cArms) {
        const QString s = specNameLeadWord(ctx, ca, asNode, {});
        if (s.isEmpty()) return false;
        cWords.push_back(s);
    }
    if (oxyArms.size() == 3) {
        const std::set<QString> uniq(oWords.begin(), oWords.end());
        if (uniq.size() > 2) return false;
        const QString lead = formatEsterGroupList(oWords);
        return !lead.isEmpty() && specEmitBalancedName(lead + (oxoNode >= 0 ? QStringLiteral(" arsenate") : QStringLiteral(" arsenite")), outResult);
    }
    if (oxyArms.size() == 2) {
        return oWords[0] == oWords[1] &&
               specEmitBalancedName(formatMultipliedSub(2, oWords[0]) + QLatin1Char(' ') +
                                wrapIfComplex(cWords[0]) + QStringLiteral("arsonate"), outResult);
    }
    return cWords[0] == cWords[1] &&
           specEmitBalancedName(wrapIfComplex(oWords[0]) + QLatin1Char(' ') +
                            formatMultipliedSub(2, cWords[0]) + QStringLiteral("arsinate"), outResult);
}

bool tryNameNSubCarbonimidate(const SpecialtyNamerContext &ctx, IupacResult &outResult) {
    const Graph &g = ctx.g;
    int cNode = -1, nNode = -1, cIm = -1;
    std::vector<std::pair<int, int>> chArms;
    for (size_t i = 0; i < g.nodes.size(); ++i) {
        const int idx = static_cast<int>(i);
        const GraphNode &cn = g.nodes[i];
        if (cn.atomicNumber != 6 || cn.totalH != 0 || cn.neighbors.size() != 3 || nodeInRings(idx, ctx.localRings)) continue;
        int nCand = -1, imCand = -1;
        std::vector<std::pair<int, int>> chCand;
        bool bad = false;
        for (size_t k = 0; k < cn.neighbors.size(); ++k) {
            const int nb = cn.neighbors[k], ord = cn.bondOrders[k];
            const GraphNode &nn = g.nodes[nb];
            int cOther = -1;
            if (ord == 2 && nCand < 0 && nn.atomicNumber == 7 && !nodeInRings(nb, ctx.localRings) &&
                nn.totalH == 0 && nn.neighbors.size() == 2) {
                const int other = (nn.neighbors[0] == idx) ? nn.neighbors[1] : nn.neighbors[0];
                const int oOrd = (nn.neighbors[0] == idx) ? nn.bondOrders[1] : nn.bondOrders[0];
                if (isValidIdx(g, other) && oOrd == 1 && g.nodes[other].atomicNumber == 6) {
                    nCand = nb; imCand = other;
                } else { bad = true; break; }
            } else if (ord == 1 && (specMatchDivalentArm(g, nb, idx, 8, ctx.localRings, cOther) ||
                                    specMatchDivalentArm(g, nb, idx, 16, ctx.localRings, cOther))) {
                chCand.push_back({nb, cOther});
            } else { bad = true; break; }
        }
        if (!bad && nCand >= 0 && chCand.size() == 2) {
            if (cNode >= 0) return false;
            cNode = idx; nNode = nCand; cIm = imCand; chArms = std::move(chCand);
        }
    }
    if (cNode < 0) return false;
    const std::set<int> fixed = {cNode, nNode, chArms[0].first, chArms[1].first};
    std::set<int> visited;
    if (!collectArmNodes(ctx, cIm, nNode, fixed, false, visited) ||
        !collectArmNodes(ctx, chArms[0].second, chArms[0].first, fixed, false, visited) ||
        !collectArmNodes(ctx, chArms[1].second, chArms[1].first, fixed, false, visited) ||
        4 + visited.size() != g.nodes.size()) return false;
    const QString nWord = specNameLeadWord(ctx, cIm, nNode, {cNode});
    const QString w0 = specNameLeadWord(ctx, chArms[0].second, chArms[0].first, {cNode});
    const QString w1 = specNameLeadWord(ctx, chArms[1].second, chArms[1].first, {cNode});
    if (nWord.isEmpty() || w0.isEmpty() || w1.isEmpty()) return false;
    const QString nPart = QStringLiteral("N-") + wrapIfComplex(nWord);
    const int z0 = g.nodes[chArms[0].first].atomicNumber, z1 = g.nodes[chArms[1].first].atomicNumber;
    if (z0 == z1) {
        const QString lead = formatEsterGroupList({w0, w1});
        const QString tail = (z0 == 8) ? QStringLiteral("carbonimidate") : QStringLiteral("carbonimidodithioate");
        return !lead.isEmpty() && specEmitBalancedName(lead + QLatin1Char(' ') + nPart + tail, outResult);
    }
    const QString oWord = (z0 == 8) ? w0 : w1;
    const QString sWord = (z0 == 16) ? w0 : w1;
    return specEmitBalancedName(QStringLiteral("O-") + wrapIfComplex(oWord) + QStringLiteral(" S-") + wrapIfComplex(sWord) +
                            QLatin1Char(' ') + nPart + QStringLiteral("carbonimidothioate"), outResult);
}

} // namespace

bool tryNamePeroxySelenoamideBorateArsenicCarbonimidate(const SpecialtyNamerContext &ctx, IupacResult &outResult) {
    if (ctx.mol < 0 || !specHasCleanNeutralOrNitroState(ctx.mol, ctx.g)) return false;
    return tryNamePeroxyCarboxylateEster(ctx, outResult) ||
           tryNameSelenoamideOrSelenourea(ctx, outResult) ||
           tryNameTriorganylBorate(ctx, outResult) ||
           tryNameOrganoarsenicOxyester(ctx, outResult) ||
           tryNameNSubCarbonimidate(ctx, outResult);
}

} // namespace specialty_internal
