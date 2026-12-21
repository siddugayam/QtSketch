#include "IupacSpecialtyInternal.h"
#include "IupacChargedNamer.h"
#include "IupacOniumSaltNamer.h"
#include "NameAssembly.h"
#include "indigo.h"
#include <QStringList>
#include <algorithm>
#include <iterator>
#include <map>
#include <set>
#include <vector>

namespace specialty_internal {

namespace {

using ArmPair = std::pair<int, int>;

struct ArmScanSpec { const Graph &g; int mol = -1; const std::vector<std::set<int>> &rings; bool allowCoreHetero = false; };

bool collectArmNodes(const ArmScanSpec &spec, int startC, int attachParent,
                     const std::set<int> &forbiddenTargets, std::set<int> &outVisited) {
    const Graph &g = spec.g;
    if (!isValidIdx(g, startC) || g.nodes[startC].atomicNumber != 6 ||
        forbiddenTargets.count(startC) || outVisited.count(startC)) return false;
    std::set<int> local = {startC};
    std::vector<int> q = {startC}, oxos;
    for (size_t qi = 0; qi < q.size(); ++qi) {
        const int u = q[qi], uz = g.nodes[u].atomicNumber;
        if (spec.allowCoreHetero) {
            if (uz == 14 || uz == 32 || uz == 50) return false;
            if ((uz == 5 || uz == 15 || uz == 16 || uz == 33 || uz == 34 || uz == 51 || uz == 52) &&
                g.nodes[u].neighbors.size() >= 3) return false;
            if ((uz == 8 || uz == 16 || uz == 34 || uz == 52) && g.nodes[u].totalH >= 1) return false;
        }
        for (size_t k = 0; k < g.nodes[u].neighbors.size(); ++k) {
            const int v = g.nodes[u].neighbors[k], ord = g.nodes[u].bondOrders[k];
            if (!isValidIdx(g, v) || g.nodes[v].atomicNumber <= 1 || (u == startC && v == attachParent)) continue;
            if (forbiddenTargets.count(v) || outVisited.count(v)) return false;
            const GraphNode &vn = g.nodes[v];
            if (vn.atomicNumber == 7 && !nodeInRings(v, spec.rings)) {
                if (ord != 1 || !specIsGraphNitroTriad(g, spec.mol, v, oxos) || !local.insert(v).second) return false;
                for (int oi : oxos) {
                    if (forbiddenTargets.count(oi) || outVisited.count(oi) || !local.insert(oi).second) return false;
                }
                continue;
            }
            if (spec.allowCoreHetero) {
                if (uz == 6 && ((ord == 2 && (vn.atomicNumber == 8 || vn.atomicNumber == 16 ||
                                              vn.atomicNumber == 34 || vn.atomicNumber == 52)) ||
                                (ord == 3 && vn.atomicNumber == 7))) return false;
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
    const ArmScanSpec spec{g, ctx.mol, ctx.localRings, false};
    for (size_t k = 0; k < nn.neighbors.size(); ++k) {
        const int nb = nn.neighbors[k];
        if (nb == centerNode || g.nodes[nb].atomicNumber <= 1) continue;
        if (nn.bondOrders[k] != 1 || g.nodes[nb].atomicNumber != 6 ||
            !collectArmNodes(spec, nb, nNode, fixed, visited)) return false;
        const QString nm = specNameLeadWord(ctx, nb, nNode, {centerNode});
        if (nm.isEmpty()) return false;
        outSubs.push_back(nm);
    }
    if (outSubs.size() > 2) return false;
    std::sort(outSubs.begin(), outSubs.end(), alphaSubLess);
    return true;
}

bool collectAndNameArms(const SpecialtyNamerContext &ctx, const std::vector<ArmPair> &arms,
                        int center, const std::set<int> &fixed, std::set<int> &visited,
                        std::vector<QString> &outWords) {
    const ArmScanSpec spec{ctx.g, ctx.mol, ctx.localRings, false};
    for (const auto &a : arms) if (!collectArmNodes(spec, a.second, a.first, fixed, visited)) return false;
    for (const auto &a : arms) {
        const QString w = specNameLeadWord(ctx, a.second, a.first, {center});
        if (w.isEmpty()) return false;
        outWords.push_back(w);
    }
    return true;
}

QString formatNSubPrefix(const std::vector<QString> &nSubs) {
    if (nSubs.empty()) return QString();
    if (nSubs.size() == 1) return QStringLiteral("N-") + wrapIfComplex(nSubs[0]);
    if (nSubs[0] == nSubs[1]) return QStringLiteral("N,N-") + formatMultipliedSub(2, nSubs[0]);
    return QStringLiteral("N-") + wrapIfComplex(nSubs[0]) + QStringLiteral("-N-") + wrapIfComplex(nSubs[1]);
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

bool triListAchiral(const std::vector<QString> &w) {
    return w.size() == 3 && !(w[0] != w[1] && w[0] != w[2] && w[1] != w[2]);
}

QString buildSulfurOxoacidProxy(int mol, const Graph &g, int centerNode,
                                int bridgeNode, const std::set<int> &armVisited) {
    int probe = indigoClone(mol);
    if (probe < 0) return QString();
    const int aHandle = indigoGetAtom(probe, g.nodes[centerNode].indigoIdx);
    if (aHandle < 0) { indigoFree(probe); return QString(); }
    std::vector<int> rmIdx = {g.nodes[bridgeNode].indigoIdx};
    std::transform(armVisited.begin(), armVisited.end(), std::back_inserter(rmIdx),
                   [&g](int u) { return g.nodes[u].indigoIdx; });
    std::sort(rmIdx.begin(), rmIdx.end());
    if (indigoRemoveAtoms(probe, static_cast<int>(rmIdx.size()), rmIdx.data()) < 0) {
        indigoFree(aHandle); indigoFree(probe); return QString();
    }
    if (g.nodes[centerNode].atomicNumber != 16) indigoResetAtom(aHandle, "S");
    const int ohHandle = indigoAddAtom(probe, "O");
    const int bh = (ohHandle >= 0) ? indigoAddBond(aHandle, ohHandle, 1) : -1;
    if (bh >= 0) indigoFree(bh);
    if (ohHandle >= 0) indigoFree(ohHandle);
    indigoFree(aHandle);
    if (bh < 0) { indigoFree(probe); return QString(); }
    compactIndigoMol(probe);
    indigoAromatize(probe);
    const IupacResult baseRes = IupacNamer::generateName(probe);
    indigoFree(probe);
    return baseRes.success ? baseRes.name : QString();
}

QString extractMonoSulfurAcidStem(const QString &acid, bool isSulfonic) {
    const QString suf = isSulfonic ? QStringLiteral("sulfonic acid") : QStringLiteral("sulfinic acid");
    if (!acid.endsWith(suf) || acid.endsWith(QStringLiteral("di") + suf) ||
        acid.endsWith(QStringLiteral("tri") + suf)) return QString();
    return acid.left(acid.length() - suf.length());
}

bool tryNameAchiralPhosphoselenoAmideOrOrganoester(const SpecialtyNamerContext &ctx, IupacResult &outResult) {
    const Graph &g = ctx.g;
    int pNode = -1, seDbl = -1;
    std::vector<ArmPair> oArms;
    std::vector<int> cArms, nNodes;
    for (size_t i = 0; i < g.nodes.size(); ++i) {
        const int idx = static_cast<int>(i);
        const GraphNode &pn = g.nodes[i];
        if (pn.atomicNumber != 15 || pn.totalH != 0 || pn.neighbors.size() != 4 ||
            nodeInRings(idx, ctx.localRings)) continue;
        int dCand = -1;
        std::vector<ArmPair> oCand;
        std::vector<int> cCand, nCand;
        bool bad = false;
        for (size_t k = 0; k < pn.neighbors.size(); ++k) {
            const int nb = pn.neighbors[k], ord = pn.bondOrders[k];
            const GraphNode &nn = g.nodes[nb];
            int cOther = -1;
            if (dCand < 0 && specIsTermChalc(nn, ord, 34)) dCand = nb;
            else if (ord == 1 && specMatchDivalentArm(g, nb, idx, 8, ctx.localRings, cOther)) oCand.push_back({nb, cOther});
            else if (ord == 1 && nn.atomicNumber == 6) cCand.push_back(nb);
            else if (ord == 1 && nn.atomicNumber == 7 && !nodeInRings(nb, ctx.localRings) &&
                     static_cast<int>(nn.neighbors.size()) + nn.totalH == 3) nCand.push_back(nb);
            else { bad = true; break; }
        }
        if (!bad && dCand >= 0 && ((oCand.size() == 2 && nCand.size() == 1 && cCand.empty()) ||
            (oCand.size() == 2 && cCand.size() == 1 && nCand.empty()) ||
            (oCand.size() == 1 && cCand.size() == 2 && nCand.empty()))) {
            if (pNode >= 0) return false;
            pNode = idx; seDbl = dCand; oArms = std::move(oCand); cArms = std::move(cCand); nNodes = std::move(nCand);
        }
    }
    if (pNode < 0 || specAtomHasStereocenter(ctx.mol, g.nodes[pNode].indigoIdx)) return false;

    std::set<int> fixed = {pNode, seDbl}, visited;
    for (const auto &oa : oArms) fixed.insert(oa.first);
    for (int nn : nNodes) fixed.insert(nn);
    const ArmScanSpec spec{g, ctx.mol, ctx.localRings, false};
    std::vector<QString> oWords, cWords, nSubs;
    if (!collectAndNameArms(ctx, oArms, pNode, fixed, visited, oWords)) return false;
    for (int ca : cArms) {
        if (!collectArmNodes(spec, ca, pNode, fixed, visited)) return false;
        const QString w = specNameLeadWord(ctx, ca, pNode, {});
        if (w.isEmpty()) return false;
        cWords.push_back(w);
    }
    if (!nNodes.empty() && !collectNArms(ctx, nNodes[0], pNode, fixed, visited, nSubs)) return false;
    if (fixed.size() + visited.size() != g.nodes.size()) return false;

    if (!nNodes.empty()) {
        if (oWords[0] != oWords[1]) return false;
        const QString mul = formatMultipliedSub(2, oWords[0]);
        return !mul.isEmpty() && specEmitBalancedName(QStringLiteral("O,O-") + mul + QLatin1Char(' ') +
            formatNSubPrefix(nSubs) + QStringLiteral("phosphoramidoselenoate"), outResult);
    }
    if (oArms.size() == 2) {
        if (oWords[0] != oWords[1]) return false;
        const QString mul = formatMultipliedSub(2, oWords[0]);
        return !mul.isEmpty() && specEmitBalancedName(QStringLiteral("O,O-") + mul + QLatin1Char(' ') +
            wrapIfComplex(cWords[0]) + QStringLiteral("phosphonoselenoate"), outResult);
    }
    if (cWords[0] != cWords[1]) return false;
    const QString mul = formatMultipliedSub(2, cWords[0]);
    return !mul.isEmpty() && specEmitBalancedName(QStringLiteral("O-") + wrapIfComplex(oWords[0]) +
        QLatin1Char(' ') + mul + QStringLiteral("phosphinoselenoate"), outResult);
}

bool tryNameSelenoCarbonateOrCarbamodiselenoate(const SpecialtyNamerContext &ctx, IupacResult &outResult) {
    const Graph &g = ctx.g;
    int cAcyl = -1, dblNode = -1, dblZ = 0, h1 = -1, h2 = -1;
    for (size_t i = 0; i < g.nodes.size(); ++i) {
        const int idx = static_cast<int>(i);
        const GraphNode &cn = g.nodes[i];
        if (cn.atomicNumber != 6 || cn.totalH != 0 || cn.neighbors.size() != 3 ||
            nodeInRings(idx, ctx.localRings)) continue;
        int dCand = -1, dzCand = 0;
        std::vector<int> arms;
        bool bad = false;
        for (size_t k = 0; k < cn.neighbors.size(); ++k) {
            const int nb = cn.neighbors[k], ord = cn.bondOrders[k];
            const GraphNode &nn = g.nodes[nb];
            if (dCand < 0 && (specIsTermChalc(nn, ord, 34) || specIsTermChalc(nn, ord, 16))) {
                dCand = nb; dzCand = nn.atomicNumber;
            } else if (ord == 1 && !nodeInRings(nb, ctx.localRings) &&
                       (nn.atomicNumber == 7 || nn.atomicNumber == 8 || nn.atomicNumber == 16 || nn.atomicNumber == 34)) {
                arms.push_back(nb);
            } else { bad = true; break; }
        }
        if (bad || dCand < 0 || arms.size() != 2) continue;
        const int z1 = g.nodes[arms[0]].atomicNumber, z2 = g.nodes[arms[1]].atomicNumber;
        const bool okSe = (dzCand == 34) && ((z1 == 8 && z2 == 34) || (z1 == 34 && z2 == 8) ||
                          (z1 == 34 && z2 == 34) || (z1 == 8 && z2 == 16) || (z1 == 16 && z2 == 8) ||
                          (z1 == 7 && z2 == 34) || (z1 == 34 && z2 == 7));
        const bool okS = (dzCand == 16) && ((z1 == 8 && z2 == 34) || (z1 == 34 && z2 == 8));
        if (!okSe && !okS) continue;
        if (cAcyl >= 0) return false;
        cAcyl = idx; dblNode = dCand; dblZ = dzCand; h1 = arms[0]; h2 = arms[1];
    }
    if (cAcyl < 0) return false;

    const std::set<int> fixed = {cAcyl, dblNode, h1, h2};
    std::set<int> visited;
    QString oWord, sWord;
    std::vector<QString> seWords, nSubs;
    const ArmScanSpec spec{g, ctx.mol, ctx.localRings, false};
    auto parseArm = [&](int hNode) {
        const int z = g.nodes[hNode].atomicNumber;
        if (z == 7) return collectNArms(ctx, hNode, cAcyl, fixed, visited, nSubs);
        int cArm = -1;
        if (!specMatchDivalentArm(g, hNode, cAcyl, z, ctx.localRings, cArm) ||
            !collectArmNodes(spec, cArm, hNode, fixed, visited)) return false;
        const QString w = specNameLeadWord(ctx, cArm, hNode, {cAcyl});
        if (w.isEmpty()) return false;
        if (z == 8) oWord = w; else if (z == 16) sWord = w; else seWords.push_back(w);
        return true;
    };
    if (!parseArm(h1) || !parseArm(h2) || 4 + visited.size() != g.nodes.size()) return false;

    if (!nSubs.empty() || g.nodes[h1].atomicNumber == 7 || g.nodes[h2].atomicNumber == 7) {
        return specEmitBalancedName(wrapIfComplex(seWords[0]) + QLatin1Char(' ') +
            formatNSubPrefix(nSubs) + QStringLiteral("carbamodiselenoate"), outResult);
    }
    if (seWords.size() == 2) {
        const QString lead = formatEsterGroupList(seWords);
        return !lead.isEmpty() && specEmitBalancedName(lead + QStringLiteral(" carbonotriselenoate"), outResult);
    }
    if (!sWord.isEmpty()) {
        return specEmitBalancedName(QStringLiteral("O-") + wrapIfComplex(oWord) +
            QStringLiteral(" S-") + wrapIfComplex(sWord) + QStringLiteral(" carbonoselenothioate"), outResult);
    }
    const QString tail = (dblZ == 34) ? QStringLiteral(" carbonodiselenoate") : QStringLiteral(" carbonoselenothioate");
    return specEmitBalancedName(QStringLiteral("O-") + wrapIfComplex(oWord) +
        QStringLiteral(" Se-") + wrapIfComplex(seWords[0]) + tail, outResult);
}

bool tryNameChalcogenoOxoEster(const SpecialtyNamerContext &ctx, bool telluronMode, IupacResult &outResult) {
    const Graph &g = ctx.g;
    int centerNode = -1, brNode = -1, alkNode = -1, cCore = -1;
    std::vector<int> oxoNodes;
    const int brZ = telluronMode ? 8 : 52;
    for (size_t i = 0; i < g.nodes.size(); ++i) {
        const int idx = static_cast<int>(i);
        const GraphNode &cn = g.nodes[i];
        const int cz = cn.atomicNumber;
        const bool zOk = telluronMode ? (cz == 52) : (cz == 16 || cz == 34);
        if (!zOk || cn.totalH != 0 || nodeInRings(idx, ctx.localRings) ||
            (cn.neighbors.size() != 3 && cn.neighbors.size() != 4) ||
            (cz == 34 && cn.neighbors.size() != 4)) continue;
        std::vector<int> oxCand;
        int bCand = -1, aCand = -1, ccCand = -1;
        bool bad = false;
        for (size_t k = 0; k < cn.neighbors.size(); ++k) {
            const int nb = cn.neighbors[k], ord = cn.bondOrders[k];
            int cOther = -1;
            if (specIsTermChalc(g.nodes[nb], ord, 8)) oxCand.push_back(nb);
            else if (ord == 1 && bCand < 0 && specMatchDivalentArm(g, nb, idx, brZ, ctx.localRings, cOther)) {
                bCand = nb; aCand = cOther;
            } else if (ord == 1 && g.nodes[nb].atomicNumber == 6 && ccCand < 0) ccCand = nb;
            else { bad = true; break; }
        }
        const size_t minOx = (cz == 34) ? 2U : 1U;
        if (!bad && oxCand.size() >= minOx && oxCand.size() <= 2 &&
            oxCand.size() + 2 == cn.neighbors.size() && bCand >= 0 && ccCand >= 0) {
            if (centerNode >= 0) return false;
            centerNode = idx; oxoNodes = std::move(oxCand); brNode = bCand; alkNode = aCand; cCore = ccCand;
        }
    }
    if (centerNode < 0 || specAtomHasStereocenter(ctx.mol, g.nodes[centerNode].indigoIdx)) return false;

    std::set<int> fixed = {centerNode, brNode}, armVis, coreVis;
    fixed.insert(oxoNodes.begin(), oxoNodes.end());
    if (!collectArmNodes({g, ctx.mol, ctx.localRings, false}, alkNode, brNode, fixed, armVis)) return false;
    std::set<int> forbidCore = fixed;
    forbidCore.insert(armVis.begin(), armVis.end());
    if (!collectArmNodes({g, ctx.mol, ctx.localRings, true}, cCore, centerNode, forbidCore, coreVis) ||
        fixed.size() + armVis.size() + coreVis.size() != g.nodes.size()) return false;

    const QString alkWord = specNameLeadWord(ctx, alkNode, brNode, {centerNode});
    const bool isSulfonic = (oxoNodes.size() == 2);
    const QString stem = extractMonoSulfurAcidStem(
        buildSulfurOxoacidProxy(ctx.mol, g, centerNode, brNode, armVis), isSulfonic);
    if (alkWord.isEmpty() || stem.isEmpty()) return false;
    if (telluronMode) {
        return specEmitBalancedName(wrapIfComplex(alkWord) + QLatin1Char(' ') + stem +
            (isSulfonic ? QStringLiteral("telluronate") : QStringLiteral("tellurinate")), outResult);
    }
    const QString suffix = (g.nodes[centerNode].atomicNumber == 34) ? QStringLiteral("selenonotelluroate")
        : (isSulfonic ? QStringLiteral("sulfonotelluroate") : QStringLiteral("sulfinotelluroate"));
    return specEmitBalancedName(QStringLiteral("Te-") + wrapIfComplex(alkWord) +
        QLatin1Char(' ') + stem + suffix, outResult);
}

bool matchTeEnd(const Graph &g, int node, int midNode,
                const std::vector<std::set<int>> &rings, int &outCarbon) {
    if (!isValidIdx(g, node) || nodeInRings(node, rings)) return false;
    const GraphNode &en = g.nodes[node];
    if (en.atomicNumber != 52 || en.totalH != 0 || en.neighbors.size() != 2 ||
        en.bondOrders[0] != 1 || en.bondOrders[1] != 1) return false;
    const int other = (en.neighbors[0] == midNode) ? en.neighbors[1] : en.neighbors[0];
    if (!isValidIdx(g, other) || g.nodes[other].atomicNumber != 6) return false;
    outCarbon = other;
    return true;
}

bool tryNameDiorganylTritellane(const SpecialtyNamerContext &ctx, IupacResult &outResult) {
    const Graph &g = ctx.g;
    int midNode = -1, e1 = -1, e2 = -1, c1 = -1, c2 = -1;
    for (size_t i = 0; i < g.nodes.size(); ++i) {
        const int idx = static_cast<int>(i);
        const GraphNode &mn = g.nodes[i];
        if (mn.atomicNumber != 52 || mn.totalH != 0 || mn.neighbors.size() != 2 ||
            nodeInRings(idx, ctx.localRings) || mn.bondOrders[0] != 1 || mn.bondOrders[1] != 1) continue;
        const int nA = mn.neighbors[0], nB = mn.neighbors[1];
        int cA = -1, cB = -1;
        if (nA != nB && matchTeEnd(g, nA, idx, ctx.localRings, cA) &&
            matchTeEnd(g, nB, idx, ctx.localRings, cB) && cA != cB) {
            if (midNode >= 0) return false;
            midNode = idx; e1 = nA; e2 = nB; c1 = cA; c2 = cB;
        }
    }
    if (midNode < 0) return false;
    const std::set<int> fixed = {midNode, e1, e2};
    std::set<int> vis1, vis2;
    const ArmScanSpec spec{g, ctx.mol, ctx.localRings, false};
    if (!collectArmNodes(spec, c1, e1, fixed, vis1)) return false;
    std::set<int> forbid2 = fixed; forbid2.insert(vis1.begin(), vis1.end());
    if (!collectArmNodes(spec, c2, e2, forbid2, vis2) || 3 + vis1.size() + vis2.size() != g.nodes.size()) return false;
    QString w1 = specNameLeadWord(ctx, c1, e1, {midNode}), w2 = specNameLeadWord(ctx, c2, e2, {midNode});
    if (w1.isEmpty() || w2.isEmpty()) return false;
    if (w1 == w2) {
        const QString mul = formatMultipliedSub(2, w1);
        return !mul.isEmpty() && specEmitBalancedName(QStringLiteral("1,3-") + mul + QStringLiteral("tritellane"), outResult);
    }
    if (alphaSubLess(w2, w1)) std::swap(w1, w2);
    return specEmitBalancedName(QStringLiteral("1-") + wrapIfComplex(w1) +
        QStringLiteral("-3-") + wrapIfComplex(w2) + QStringLiteral("tritellane"), outResult);
}

QString formatTrisilaneMultiSub(int cnt, const QString &tok) {
    const QString base = formatMultipliedSub(cnt, tok);
    if (!base.isEmpty()) return base;
    if (cnt == 7) return QStringLiteral("heptakis") + encloseForNesting(tok);
    if (cnt == 8) return QStringLiteral("octakis") + encloseForNesting(tok);
    return QString();
}

struct OrientedTrisilane {
    std::vector<std::vector<int>> groupLocs;
    QString fullName;
};

OrientedTrisilane buildOrientedTrisilane(const std::vector<QString> &arms1,
                                         const std::vector<QString> &arms2,
                                         const std::vector<QString> &arms3) {
    std::map<QString, std::vector<int>> subToLocs;
    for (const QString &nm : arms1) subToLocs[nm].push_back(1);
    for (const QString &nm : arms2) subToLocs[nm].push_back(2);
    for (const QString &nm : arms3) subToLocs[nm].push_back(3);
    std::vector<std::pair<QString, std::vector<int>>> entries(subToLocs.begin(), subToLocs.end());
    std::sort(entries.begin(), entries.end(), [](const auto &a, const auto &b) { return alphaSubLess(a.first, b.first); });
    OrientedTrisilane cand;
    QStringList parts;
    for (auto &kv : entries) {
        std::sort(kv.second.begin(), kv.second.end());
        cand.groupLocs.push_back(kv.second);
        QStringList locStrs;
        for (int loc : kv.second) locStrs.append(QString::number(loc));
        const QString multSub = formatTrisilaneMultiSub(static_cast<int>(kv.second.size()), kv.first);
        if (multSub.isEmpty()) return {};
        parts.append(locStrs.join(QLatin1Char(',')) + QLatin1Char('-') + multSub);
    }
    cand.fullName = parts.join(QLatin1Char('-')) + QStringLiteral("trisilane");
    return cand;
}

} // namespace

bool tryNameOctasubstitutedTrisilane(const HeteroParentInput &in,
                                     const std::vector<int> &siNodes,
                                     IupacResult &outResult) {
    if (in.mol < 0 || in.hasStereo || siNodes.size() != 3 ||
        !specHasCleanNeutralOrNitroState(in.mol, in.g)) return false;
    const Graph &g = in.g;
    if (std::any_of(siNodes.begin(), siNodes.end(), [&](int s) {
            return specAtomHasStereocenter(in.mol, g.nodes[s].indigoIdx);
        })) return false;
    const std::set<int> siSet(siNodes.begin(), siNodes.end());
    int siMid = -1;
    std::vector<int> ends;
    for (int s : siNodes) {
        int siDeg = 0;
        for (int nb : g.nodes[s].neighbors) if (siSet.count(nb)) siDeg++;
        if (siDeg == 2) { if (siMid >= 0) return false; siMid = s; }
        else if (siDeg == 1) ends.push_back(s);
        else return false;
    }
    if (siMid < 0 || ends.size() != 2) return false;

    const std::set<int> fixed = {ends[0], siMid, ends[1]};
    std::set<int> visited;
    const ArmScanSpec spec{g, in.mol, in.localRings, false};
    const int chain[3] = {ends[0], siMid, ends[1]};
    const size_t expectedCnt[3] = {3, 2, 3};
    std::vector<QString> arms[3];
    for (int pos = 0; pos < 3; ++pos) {
        for (int nb : g.nodes[chain[pos]].neighbors) {
            if (fixed.count(nb)) continue;
            if (g.nodes[nb].atomicNumber != 6 || !collectArmNodes(spec, nb, chain[pos], fixed, visited)) return false;
            const QString nm = unwrapEsterLeadWord(normalizeSubstituentEnclosure(
                iupacNameSimpleBranch(g, nb, chain[pos], in.localRings, fixed, in.mol)));
            if (nm.isEmpty()) return false;
            arms[pos].push_back(nm);
        }
        if (arms[pos].size() != expectedCnt[pos]) return false;
    }
    if (3 + visited.size() != g.nodes.size() || !triListAchiral(arms[0]) || !triListAchiral(arms[2])) return false;
    std::vector<QString> sA = arms[0], sB = arms[2];
    std::sort(sA.begin(), sA.end()); std::sort(sB.begin(), sB.end());
    if (arms[1][0] != arms[1][1] && sA != sB) return false;

    const OrientedTrisilane c1 = buildOrientedTrisilane(arms[0], arms[1], arms[2]);
    const OrientedTrisilane c2 = buildOrientedTrisilane(arms[2], arms[1], arms[0]);
    if (c1.fullName.isEmpty() || c2.fullName.isEmpty()) return false;
    const QString best = (c1.groupLocs != c2.groupLocs)
        ? ((c1.groupLocs < c2.groupLocs) ? c1.fullName : c2.fullName)
        : ((c1.fullName <= c2.fullName) ? c1.fullName : c2.fullName);
    return specEmitBalancedName(best, outResult);
}

bool tryNamePhosphoselenoTelluro(const SpecialtyNamerContext &ctx, IupacResult &outResult) {
    if (ctx.mol < 0 || !specHasCleanNeutralOrNitroState(ctx.mol, ctx.g)) return false;
    return tryNameAchiralPhosphoselenoAmideOrOrganoester(ctx, outResult) ||
           tryNameSelenoCarbonateOrCarbamodiselenoate(ctx, outResult) ||
           tryNameChalcogenoOxoEster(ctx, true, outResult) ||
           tryNameChalcogenoOxoEster(ctx, false, outResult) ||
           tryNameDiorganylTritellane(ctx, outResult);
}

} // namespace specialty_internal
