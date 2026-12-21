#include "IupacSpecialtyInternal.h"
#include "IupacOniumSaltNamer.h"
#include "NameAssembly.h"
#include "indigo.h"
#include <QRegularExpression>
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

QString buildProxyAcidOrSulfonamide(int mol, const Graph &g, int anchorNode,
                                    const std::set<int> &keepSet, bool sulfonamideMode) {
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
    auto addB = [&](const char *sym, int ord) {
        const int h = indigoAddAtom(probe, sym);
        const int bh = (h >= 0) ? indigoAddBond(aHandle, h, ord) : -1;
        if (bh >= 0) indigoFree(bh);
        if (h >= 0) indigoFree(h);
        return bh >= 0;
    };
    const bool ok = sulfonamideMode ? (addB("O", 2) && addB("O", 2) && addB("N", 1)) : addB("O", 1);
    indigoFree(aHandle);
    if (!ok) { indigoFree(probe); return QString(); }
    indigoAromatize(probe);
    const IupacResult res = IupacNamer::generateName(probe);
    indigoFree(probe);
    return res.success ? res.name : QString();
}

QString phosphoroHalInfix(int z) {
    return (z == 9) ? QStringLiteral("fluorid") : (z == 17) ? QStringLiteral("chlorid")
         : (z == 35) ? QStringLiteral("bromid") : (z == 53) ? QStringLiteral("iodid") : QString();
}

QString extractMonoCarboxylicStem(const QString &acid) {
    const bool isCarb = acid.endsWith(QStringLiteral("carboxylic acid")) &&
                        !acid.endsWith(QStringLiteral("dicarboxylic acid")) &&
                        !acid.endsWith(QStringLiteral("tricarboxylic acid"));
    const bool isOic = acid.endsWith(QStringLiteral("oic acid")) &&
                       !acid.endsWith(QStringLiteral("dioic acid")) &&
                       !acid.endsWith(QStringLiteral("trioic acid"));
    return (isCarb || isOic) ? acid.left(acid.length() - 5) : QString();
}

QString tokAlphaKey(const QString &tok) {
    QString s = tok;
    static const QRegularExpression reLeadLoc(QStringLiteral("^((?:\\d+[a-z]?|N'?)(?:,(?:\\d+[a-z]?|N'?))*)-"));
    const auto lm = reLeadLoc.match(s);
    const bool multiLoc = lm.hasMatch() && lm.captured(1).contains(',');
    if (lm.hasMatch()) s = s.mid(lm.capturedLength());
    if (multiLoc) {
        static const QRegularExpression reMult(QStringLiteral("^(?:bis|tris|tetrakis|di|tri|tetra|penta|hexa)"));
        const auto mm = reMult.match(s);
        if (mm.hasMatch() && mm.capturedLength() < s.length()) s = s.mid(mm.capturedLength());
    }
    return cleanAlphaKey(s);
}

QStringList tokenizeLeadPrefixes(const QString &prefixSpan) {
    QString span = prefixSpan;
    while (span.endsWith('-')) span.chop(1);
    QStringList tokens;
    int start = 0, depth = 0;
    for (int i = 0; i < span.length(); ++i) {
        const QChar c = span[i];
        if (c == '(' || c == '[' || c == '{') depth++;
        else if (c == ')' || c == ']' || c == '}') depth = std::max(0, depth - 1);
        else if (c == '-' && depth == 0 && i > start &&
                 (span[i - 1].isLetter() || span[i - 1] == ')' || span[i - 1] == ']' || span[i - 1] == '}')) {
            tokens.append(span.mid(start, i - start));
            start = i + 1;
        }
    }
    if (start < span.length()) tokens.append(span.mid(start));
    return tokens;
}

bool tryNamePhosphorodihalidateOrHalidothioate(const SpecialtyNamerContext &ctx, IupacResult &outResult) {
    const Graph &g = ctx.g;
    int pNode = -1, dblNode = -1, dblZ = 0;
    std::vector<int> halNodes;
    std::vector<std::pair<int, int>> oxyArms;
    for (size_t i = 0; i < g.nodes.size(); ++i) {
        const int idx = static_cast<int>(i);
        const GraphNode &pn = g.nodes[i];
        if (pn.atomicNumber != 15 || pn.totalH != 0 || pn.neighbors.size() != 4 || nodeInRings(idx, ctx.localRings)) continue;
        int dCand = -1, dzCand = 0;
        std::vector<int> hCand;
        std::vector<std::pair<int, int>> oCand;
        bool bad = false;
        for (size_t k = 0; k < pn.neighbors.size(); ++k) {
            const int nb = pn.neighbors[k], ord = pn.bondOrders[k];
            const GraphNode &nn = g.nodes[nb];
            int cOther = -1;
            if (dCand < 0 && (specIsTermChalc(nn, ord, 8) || specIsTermChalc(nn, ord, 16))) {
                dCand = nb; dzCand = nn.atomicNumber;
            } else if (ord == 1 && isHalogenZ(nn.atomicNumber) && nn.neighbors.size() == 1 && nn.totalH == 0) {
                hCand.push_back(nb);
            } else if (ord == 1 && specMatchDivalentArm(g, nb, idx, 8, ctx.localRings, cOther)) {
                oCand.push_back({nb, cOther});
            } else { bad = true; break; }
        }
        if (!bad && dCand >= 0 && !hCand.empty() && !oCand.empty() && hCand.size() + oCand.size() == 3) {
            if (pNode >= 0) return false;
            pNode = idx; dblNode = dCand; dblZ = dzCand; halNodes = std::move(hCand); oxyArms = std::move(oCand);
        }
    }
    if (pNode < 0 || specAtomHasStereocenter(ctx.mol, g.nodes[pNode].indigoIdx)) return false;
    if (dblZ == 8 && oxyArms.size() == 2 && halNodes.size() == 1) return false;
    if (halNodes.size() == 2 && g.nodes[halNodes[0]].atomicNumber != g.nodes[halNodes[1]].atomicNumber) return false;
    const QString infix = phosphoroHalInfix(g.nodes[halNodes[0]].atomicNumber);
    if (infix.isEmpty()) return false;
    std::set<int> fixed = {pNode, dblNode}, visited;
    for (int hn : halNodes) fixed.insert(hn);
    for (const auto &oa : oxyArms) fixed.insert(oa.first);
    for (const auto &oa : oxyArms) if (!collectArmNodes(ctx, oa.second, oa.first, fixed, false, visited)) return false;
    if (fixed.size() + visited.size() != g.nodes.size()) return false;
    std::vector<QString> oWords;
    for (const auto &oa : oxyArms) {
        const QString w = specNameLeadWord(ctx, oa.second, oa.first, {pNode});
        if (w.isEmpty()) return false;
        oWords.push_back(w);
    }
    if (dblZ == 8) return specEmitBalancedName(wrapIfComplex(oWords[0]) + QStringLiteral(" phosphorodi") + infix + QStringLiteral("ate"), outResult);
    if (oxyArms.size() == 2) {
        return oWords[0] == oWords[1] &&
               specEmitBalancedName(QStringLiteral("O,O-") + formatMultipliedSub(2, oWords[0]) +
                                    QStringLiteral(" phosphoro") + infix + QStringLiteral("othioate"), outResult);
    }
    return specEmitBalancedName(QStringLiteral("O-") + wrapIfComplex(oWords[0]) +
                                QStringLiteral(" phosphorodi") + infix + QStringLiteral("othioate"), outResult);
}

bool matchThioanhydrideCarbonyl(const Graph &g, int cIdx, int sBridge,
                                const std::vector<std::set<int>> &rings, int &outOxo, int &outCore) {
    if (!isValidIdx(g, cIdx) || nodeInRings(cIdx, rings)) return false;
    const GraphNode &cn = g.nodes[cIdx];
    if (cn.atomicNumber != 6 || static_cast<int>(cn.neighbors.size()) + cn.totalH != 3) return false;
    bool seenS = false; outOxo = -1; outCore = -1;
    for (size_t k = 0; k < cn.neighbors.size(); ++k) {
        const int nb = cn.neighbors[k], ord = cn.bondOrders[k];
        if (nb == sBridge && ord == 1 && !seenS) seenS = true;
        else if (specIsTermChalc(g.nodes[nb], ord, 8) && outOxo < 0) outOxo = nb;
        else if (ord == 1 && g.nodes[nb].atomicNumber == 6 && outCore < 0) outCore = nb;
        else return false;
    }
    return seenS && outOxo >= 0 && (outCore >= 0 || cn.totalH == 1);
}

bool tryNameCarboxylicThioanhydride(const SpecialtyNamerContext &ctx, IupacResult &outResult) {
    const Graph &g = ctx.g;
    int sBridge = -1, c1 = -1, ox1 = -1, core1 = -1, c2 = -1, ox2 = -1, core2 = -1;
    for (size_t i = 0; i < g.nodes.size(); ++i) {
        const int idx = static_cast<int>(i);
        const GraphNode &sn = g.nodes[i];
        if (sn.atomicNumber != 16 || sn.totalH != 0 || sn.neighbors.size() != 2 ||
            nodeInRings(idx, ctx.localRings) || sn.bondOrders[0] != 1 || sn.bondOrders[1] != 1) continue;
        int oA = -1, rA = -1, oB = -1, rB = -1;
        const int nA = sn.neighbors[0], nB = sn.neighbors[1];
        if (nA != nB && matchThioanhydrideCarbonyl(g, nA, idx, ctx.localRings, oA, rA) &&
            matchThioanhydrideCarbonyl(g, nB, idx, ctx.localRings, oB, rB)) {
            if (sBridge >= 0) return false;
            sBridge = idx; c1 = nA; ox1 = oA; core1 = rA; c2 = nB; ox2 = oB; core2 = rB;
        }
    }
    if (sBridge < 0) return false;
    const std::set<int> fixed = {sBridge, c1, ox1, c2, ox2};
    std::set<int> vis1, vis2;
    if (core1 >= 0 && !collectArmNodes(ctx, core1, c1, fixed, true, vis1)) return false;
    std::set<int> forbid2 = fixed; forbid2.insert(vis1.begin(), vis1.end());
    if (core2 >= 0 && !collectArmNodes(ctx, core2, c2, forbid2, true, vis2)) return false;
    if (5 + vis1.size() + vis2.size() != g.nodes.size()) return false;
    std::set<int> keep1 = vis1, keep2 = vis2;
    keep1.insert({c1, ox1}); keep2.insert({c2, ox2});
    const QString stem1 = extractMonoCarboxylicStem(buildProxyAcidOrSulfonamide(ctx.mol, g, c1, keep1, false));
    const QString stem2 = extractMonoCarboxylicStem(buildProxyAcidOrSulfonamide(ctx.mol, g, c2, keep2, false));
    if (stem1.isEmpty() || stem2.isEmpty()) return false;
    if (stem1 == stem2) return specEmitBalancedName(stem1 + QStringLiteral(" thioanhydride"), outResult);
    const bool first1 = alphaSubLess(stem1, stem2);
    return specEmitBalancedName((first1 ? stem1 : stem2) + QLatin1Char(' ') + (first1 ? stem2 : stem1) + QStringLiteral(" thioanhydride"), outResult);
}

bool tryNameAchiralSulfinimidamide(const SpecialtyNamerContext &ctx, IupacResult &outResult) {
    const Graph &g = ctx.g;
    int sNode = -1, nIm = -1, nAm = -1, cCore = -1;
    for (size_t i = 0; i < g.nodes.size(); ++i) {
        const int idx = static_cast<int>(i);
        const GraphNode &sn = g.nodes[i];
        if (sn.atomicNumber != 16 || sn.totalH != 0 || sn.neighbors.size() != 3 || nodeInRings(idx, ctx.localRings)) continue;
        int imC = -1, amC = -1, cc = -1;
        bool bad = false;
        for (size_t k = 0; k < sn.neighbors.size(); ++k) {
            const int nb = sn.neighbors[k], ord = sn.bondOrders[k];
            const GraphNode &nn = g.nodes[nb];
            if (ord == 2 && nn.atomicNumber == 7 && !nodeInRings(nb, ctx.localRings) &&
                static_cast<int>(nn.neighbors.size()) + nn.totalH == 2 && imC < 0) imC = nb;
            else if (ord == 1 && nn.atomicNumber == 7 && !nodeInRings(nb, ctx.localRings) &&
                     static_cast<int>(nn.neighbors.size()) + nn.totalH == 3 && amC < 0) amC = nb;
            else if (ord == 1 && nn.atomicNumber == 6 && cc < 0) cc = nb;
            else { bad = true; break; }
        }
        if (!bad && imC >= 0 && amC >= 0 && cc >= 0) {
            if (sNode >= 0) return false;
            sNode = idx; nIm = imC; nAm = amC; cCore = cc;
        }
    }
    if (sNode < 0 || specAtomHasStereocenter(ctx.mol, g.nodes[sNode].indigoIdx)) return false;
    const GraphNode &gi = g.nodes[nIm], &ga = g.nodes[nAm];
    const bool isUnsub = (gi.neighbors.size() == 1 && gi.totalH == 1 && ga.neighbors.size() == 1 && ga.totalH == 2);
    const bool isSymSub = (gi.neighbors.size() == 2 && gi.totalH == 0 && ga.neighbors.size() == 2 && ga.totalH == 1);
    if (!isUnsub && !isSymSub) return false;
    const std::set<int> fixed = {sNode, nIm, nAm};
    std::set<int> nVis, coreVis;
    QString sIm;
    if (isSymSub) {
        const int cIm = (gi.neighbors[0] == sNode) ? gi.neighbors[1] : gi.neighbors[0];
        const int oIm = (gi.neighbors[0] == sNode) ? gi.bondOrders[1] : gi.bondOrders[0];
        const int cAm = (ga.neighbors[0] == sNode) ? ga.neighbors[1] : ga.neighbors[0];
        const int oAm = (ga.neighbors[0] == sNode) ? ga.bondOrders[1] : ga.bondOrders[0];
        if (oIm != 1 || oAm != 1 || g.nodes[cIm].atomicNumber != 6 || g.nodes[cAm].atomicNumber != 6 ||
            !collectArmNodes(ctx, cIm, nIm, fixed, false, nVis) ||
            !collectArmNodes(ctx, cAm, nAm, fixed, false, nVis)) return false;
        sIm = specNameLeadWord(ctx, cIm, nIm, {sNode});
        const QString sAm = specNameLeadWord(ctx, cAm, nAm, {sNode});
        if (sIm.isEmpty() || sIm != sAm) return false;
    }
    std::set<int> forbidCore = fixed; forbidCore.insert(nVis.begin(), nVis.end());
    if (!collectArmNodes(ctx, cCore, sNode, forbidCore, true, coreVis) ||
        3 + nVis.size() + coreVis.size() != g.nodes.size()) return false;
    coreVis.insert(sNode);
    const QString sulf = buildProxyAcidOrSulfonamide(ctx.mol, g, sNode, coreVis, true);
    if (!sulf.endsWith(QStringLiteral("sulfonamide")) || sulf.endsWith(QStringLiteral("disulfonamide")) ||
        sulf.endsWith(QStringLiteral("trisulfonamide"))) return false;
    const QString baseStem = sulf.left(sulf.length() - 11) + QStringLiteral("sulfinimidamide");
    if (isUnsub) return specEmitBalancedName(baseStem, outResult);
    static const QRegularExpression reTail(QStringLiteral(
        "((?:bicyclo\\[[^\\]]+\\]|spiro\\[[^\\]]+\\]|"
        "cyclo(?:prop|but|pent|hex|hept|oct|non|dec|undec|dodec)(?:an|a-\\d[\\d,]*-(?:di|tri|tetra)?(?:en|yn)|-\\d+-(?:en|yn)|en|yn)e?|"
        "benzene|naphthalene|anthracene|phenanthrene|indene|fluorene|pyrene|azulene|"
        "pyridine|pyrimidine|pyrazine|pyridazine|thiophene|furan|"
        "(?:meth|eth|prop|but|pent|hex|hept|oct|non|dec|undec|dodec|tridec|tetradec|pentadec|hexadec|heptadec|octadec|nonadec|icos)"
        "(?:an|a-\\d[\\d,]*-(?:di|tri|tetra)?(?:en|yn)|-\\d+-(?:en|yn)|en|yn)e?)"
        "(?:-\\d+-)?sulfinimidamide)$"));
    const auto m = reTail.match(baseStem);
    if (!m.hasMatch()) return false;
    const int splitPos = m.capturedStart(1);
    QStringList tokens = tokenizeLeadPrefixes(baseStem.left(splitPos));
    const QString mul = formatMultipliedSub(2, sIm);
    if (mul.isEmpty()) return false;
    tokens.append(QStringLiteral("N,N'-") + mul);
    std::sort(tokens.begin(), tokens.end(), [](const QString &a, const QString &b) {
        const QString ka = tokAlphaKey(a), kb = tokAlphaKey(b);
        return (ka != kb) ? (ka < kb) : (a < b);
    });
    const QString tail = baseStem.mid(splitPos);
    const QString sep = (!tail.isEmpty() && tail[0].isDigit()) ? QStringLiteral("-") : QString();
    return specEmitBalancedName(tokens.join('-') + sep + tail, outResult);
}

bool tryNameAchiralPhosphoricTriamide(const SpecialtyNamerContext &ctx, IupacResult &outResult) {
    const Graph &g = ctx.g;
    int pNode = -1, dblNode = -1, dblZ = 0;
    std::vector<int> nNodes;
    for (size_t i = 0; i < g.nodes.size(); ++i) {
        const int idx = static_cast<int>(i);
        const GraphNode &pn = g.nodes[i];
        if (pn.atomicNumber != 15 || pn.totalH != 0 || pn.neighbors.size() != 4 || nodeInRings(idx, ctx.localRings)) continue;
        int dCand = -1, dzCand = 0;
        std::vector<int> nCand;
        bool bad = false;
        for (size_t k = 0; k < pn.neighbors.size(); ++k) {
            const int nb = pn.neighbors[k], ord = pn.bondOrders[k];
            const GraphNode &nn = g.nodes[nb];
            if (dCand < 0 && (specIsTermChalc(nn, ord, 8) || specIsTermChalc(nn, ord, 16))) { dCand = nb; dzCand = nn.atomicNumber; }
            else if (ord == 1 && nn.atomicNumber == 7 && !nodeInRings(nb, ctx.localRings) &&
                     static_cast<int>(nn.neighbors.size()) + nn.totalH == 3) nCand.push_back(nb);
            else { bad = true; break; }
        }
        if (!bad && dCand >= 0 && nCand.size() == 3) {
            if (pNode >= 0) return false;
            pNode = idx; dblNode = dCand; dblZ = dzCand; nNodes = std::move(nCand);
        }
    }
    if (pNode < 0 || specAtomHasStereocenter(ctx.mol, g.nodes[pNode].indigoIdx)) return false;
    const std::set<int> fixed = {pNode, dblNode, nNodes[0], nNodes[1], nNodes[2]};
    std::set<int> visited;
    std::vector<std::vector<QString>> nArms(3);
    for (size_t m = 0; m < 3; ++m) {
        if (!collectNArms(ctx, nNodes[m], pNode, fixed, visited, nArms[m])) return false;
    }
    if (5 + visited.size() != g.nodes.size()) return false;
    if (nArms[0] != nArms[1] && nArms[0] != nArms[2] && nArms[1] != nArms[2]) return false;
    const QString tail = (dblZ == 8) ? QStringLiteral("phosphoric triamide") : QStringLiteral("phosphorothioic triamide");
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

bool tryNameMononuclearGermaneOrStannane(const SpecialtyNamerContext &ctx, IupacResult &outResult) {
    const Graph &g = ctx.g;
    int mCount = 0, mNode = -1, cCount = 0;
    for (size_t i = 0; i < g.nodes.size(); ++i) {
        const int z = g.nodes[i].atomicNumber;
        if (z == 32 || z == 50) { mCount++; mNode = static_cast<int>(i); }
        else if (z == 6) cCount++;
    }
    if (mCount != 1 || cCount < 1 || nodeInRings(mNode, ctx.localRings) ||
        specAtomHasStereocenter(ctx.mol, g.nodes[mNode].indigoIdx)) return false;
    const GraphNode &mn = g.nodes[mNode];
    if (static_cast<int>(mn.neighbors.size()) + mn.totalH != 4) return false;
    std::vector<int> halNodes, cArms;
    std::vector<std::pair<int, int>> oArms;
    for (size_t k = 0; k < mn.neighbors.size(); ++k) {
        const int nb = mn.neighbors[k], ord = mn.bondOrders[k];
        if (ord != 1) return false;
        const GraphNode &nn = g.nodes[nb];
        int cOther = -1;
        if (isHalogenZ(nn.atomicNumber) && nn.neighbors.size() == 1 && nn.totalH == 0) halNodes.push_back(nb);
        else if (nn.atomicNumber == 6) cArms.push_back(nb);
        else if (specMatchDivalentArm(g, nb, mNode, 8, ctx.localRings, cOther)) oArms.push_back({nb, cOther});
        else return false;
    }
    if (cArms.empty()) return false;
    std::set<int> fixed = {mNode}, visited;
    for (int hn : halNodes) fixed.insert(hn);
    for (const auto &oa : oArms) fixed.insert(oa.first);
    for (int ca : cArms) if (!collectArmNodes(ctx, ca, mNode, fixed, false, visited)) return false;
    for (const auto &oa : oArms) if (!collectArmNodes(ctx, oa.second, oa.first, fixed, false, visited)) return false;
    if (fixed.size() + visited.size() != g.nodes.size()) return false;
    std::map<QString, int> subCounts;
    for (int hn : halNodes) subCounts[iupacHalogenPrefix(g.nodes[hn].atomicNumber)]++;
    for (int ca : cArms) {
        const QString s = specNameLeadWord(ctx, ca, mNode, {});
        if (s.isEmpty()) return false;
        subCounts[s]++;
    }
    for (const auto &oa : oArms) {
        const QString s = normalizeSubstituentEnclosure(ctx.nameBranch(oa.first, mNode, {mNode}));
        if (s.isEmpty()) return false;
        subCounts[s]++;
    }
    if (subCounts.size() + (mn.totalH > 0 ? 1U : 0U) >= 4) return false;
    const QString prefix = iupacFormatMononuclearPrefix(subCounts);
    const QString stem = (mn.atomicNumber == 32) ? QStringLiteral("germane") : QStringLiteral("stannane");
    return !prefix.isEmpty() && specEmitBalancedName(prefix + stem, outResult);
}

} // namespace

bool tryNamePhosphorohalidateThioanhydrideSulfinimidamideGermane(const SpecialtyNamerContext &ctx, IupacResult &outResult) {
    if (ctx.mol < 0 || !specHasCleanNeutralOrNitroState(ctx.mol, ctx.g)) return false;
    return tryNamePhosphorodihalidateOrHalidothioate(ctx, outResult) ||
           tryNameCarboxylicThioanhydride(ctx, outResult) ||
           tryNameAchiralSulfinimidamide(ctx, outResult) ||
           tryNameAchiralPhosphoricTriamide(ctx, outResult) ||
           tryNameMononuclearGermaneOrStannane(ctx, outResult);
}

} // namespace specialty_internal
