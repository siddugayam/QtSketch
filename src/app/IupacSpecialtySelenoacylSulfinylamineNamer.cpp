#include "IupacSpecialtyInternal.h"
#include "IupacIsotopeNamer.h"
#include "NameAssembly.h"
#include "indigo.h"
#include <QStringList>
#include <algorithm>
#include <set>
#include <vector>

namespace specialty_internal {

namespace {

int getIndigoAtomCharge(int mol, int indigoIdx) {
    const int ah = indigoGetAtom(mol, indigoIdx);
    if (ah < 0) return 0;
    int chg = 0; indigoGetCharge(ah, &chg); indigoFree(ah);
    return chg;
}

bool atomHasStereocenter(int mol, int indigoIdx) {
    const int ah = indigoGetAtom(mol, indigoIdx);
    if (ah < 0) return false;
    const int st = indigoStereocenterType(ah); indigoFree(ah);
    return st != 0;
}

bool emitBalancedName(const QString &name, IupacResult &outResult) {
    if (name.isEmpty() || !hasBalancedDelimiters(name)) return false;
    outResult = {true, name, QString()};
    return true;
}

QString nameLeadWord(const SpecialtyNamerContext &ctx, int node, int parent, const std::set<int> &extraForbid) {
    std::set<int> forb = {parent};
    forb.insert(extraForbid.begin(), extraForbid.end());
    const QString raw = ctx.nameBranch(node, parent, forb);
    return raw.isEmpty() ? QString() : unwrapEsterLeadWord(normalizeSubstituentEnclosure(raw));
}

bool matchDivalentArm(const Graph &g, int nb, int anchor, int zTarget, const std::vector<std::set<int>> &rings, int &outCarbon) {
    const GraphNode &nn = g.nodes[nb];
    if (nn.atomicNumber != zTarget || nodeInRings(nb, rings) || nn.totalH != 0 ||
        nn.neighbors.size() != 2 || nn.bondOrders[0] != 1 || nn.bondOrders[1] != 1) return false;
    const int other = (nn.neighbors[0] == anchor) ? nn.neighbors[1] : nn.neighbors[0];
    if (!isValidIdx(g, other) || g.nodes[other].atomicNumber != 6) return false;
    outCarbon = other;
    return true;
}

bool isGraphNitroTriad(const Graph &g, int mol, int nIdx, std::vector<int> &outOxos) {
    outOxos.clear();
    if (!isValidIdx(g, nIdx)) return false;
    const GraphNode &nn = g.nodes[nIdx];
    if (nn.atomicNumber != 7 || nn.totalH != 0 || nn.neighbors.size() != 3) return false;
    int cCount = 0;
    std::vector<int> oNodes, oOrders;
    for (size_t k = 0; k < nn.neighbors.size(); ++k) {
        const int nb = nn.neighbors[k], ord = nn.bondOrders[k];
        if (!isValidIdx(g, nb)) return false;
        const GraphNode &on = g.nodes[nb];
        if (on.atomicNumber == 6 && ord == 1 && getIndigoAtomCharge(mol, on.indigoIdx) == 0) cCount++;
        else if (on.atomicNumber == 8 && on.totalH == 0 && on.neighbors.size() == 1) { oNodes.push_back(nb); oOrders.push_back(ord); }
        else return false;
    }
    if (cCount != 1 || oNodes.size() != 2) return false;
    const int cN = getIndigoAtomCharge(mol, nn.indigoIdx);
    const int c0 = getIndigoAtomCharge(mol, g.nodes[oNodes[0]].indigoIdx), c1 = getIndigoAtomCharge(mol, g.nodes[oNodes[1]].indigoIdx);
    const bool ok = (cN == 0 && c0 == 0 && c1 == 0 && oOrders[0] == 2 && oOrders[1] == 2) ||
                    (cN == 1 && ((oOrders[0] == 2 && c0 == 0 && oOrders[1] == 1 && c1 == -1) ||
                                 (oOrders[1] == 2 && c1 == 0 && oOrders[0] == 1 && c0 == -1)));
    if (!ok) return false;
    outOxos = std::move(oNodes);
    return true;
}

bool hasCleanNeutralOrNitroState(int mol, const Graph &g) {
    std::set<int> allowedNitro;
    std::vector<int> oxos;
    for (size_t i = 0; i < g.nodes.size(); ++i) {
        if (g.nodes[i].atomicNumber == 7 && isGraphNitroTriad(g, mol, static_cast<int>(i), oxos)) {
            if (getIndigoAtomCharge(mol, g.nodes[i].indigoIdx) != 0) allowedNitro.insert(g.nodes[i].indigoIdx);
            for (int oi : oxos) if (getIndigoAtomCharge(mol, g.nodes[oi].indigoIdx) != 0) allowedNitro.insert(g.nodes[oi].indigoIdx);
        }
    }
    const int aIt = indigoIterateAtoms(mol);
    if (aIt < 0) return false;
    bool ok = true;
    int ah = 0;
    while ((ah = indigoNext(aIt)) != 0) {
        int rad = 0, chg = 0;
        if ((indigoGetRadicalElectrons(ah, &rad) == 1 && rad > 0) || indigoIsotope(ah) > 0 ||
            (indigoGetCharge(ah, &chg) == 1 && chg != 0 && !allowedNitro.count(indigoIndex(ah)))) ok = false;
        indigoFree(ah);
        if (!ok) break;
    }
    indigoFree(aIt);
    return ok;
}

QString halideWordForZ(int z) {
    return (z == 9) ? QStringLiteral("fluoride") : (z == 17) ? QStringLiteral("chloride")
         : (z == 35) ? QStringLiteral("bromide") : (z == 53) ? QStringLiteral("iodide") : QString();
}

bool isTermChalc(const GraphNode &nn, int ord, int zTarget) {
    return ord == 2 && nn.atomicNumber == zTarget && nn.neighbors.size() == 1 && nn.totalH == 0;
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
                if (ord != 1 || !isGraphNitroTriad(g, ctx.mol, v, oxos) || !local.insert(v).second) return false;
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
        const QString nm = nameLeadWord(ctx, nb, nNode, {centerNode});
        if (nm.isEmpty()) return false;
        outSubs.push_back(nm);
    }
    if (outSubs.size() > 2) return false;
    std::sort(outSubs.begin(), outSubs.end(), alphaSubLess);
    return true;
}

QString formatNSubPrefix(const std::vector<QString> &nSubs) {
    if (nSubs.empty()) return QString();
    if (nSubs.size() == 1) return QStringLiteral("N-") + wrapIfComplex(nSubs[0]);
    if (nSubs[0] == nSubs[1]) return QStringLiteral("N,N-") + formatMultipliedSub(2, nSubs[0]);
    return QStringLiteral("N-") + wrapIfComplex(nSubs[0]) + QStringLiteral("-N-") + wrapIfComplex(nSubs[1]);
}

QString buildProxyParent(int mol, const Graph &g, int anchorNode, const std::set<int> &keepSet, int mode) {
    std::vector<int> remIndigo;
    for (size_t i = 0; i < g.nodes.size(); ++i) if (!keepSet.count(static_cast<int>(i))) remIndigo.push_back(g.nodes[i].indigoIdx);
    const int probe = indigoClone(mol);
    if (probe < 0) return QString();
    const int aHandle = (anchorNode >= 0) ? indigoGetAtom(probe, g.nodes[anchorNode].indigoIdx) : -1;
    if (anchorNode >= 0 && aHandle < 0) { indigoFree(probe); return QString(); }
    std::sort(remIndigo.begin(), remIndigo.end());
    if (!remIndigo.empty() && indigoRemoveAtoms(probe, static_cast<int>(remIndigo.size()), remIndigo.data()) < 0) {
        if (aHandle >= 0) indigoFree(aHandle);
        indigoFree(probe);
        return QString();
    }
    if ((mode == 1 || mode == 4) && aHandle >= 0) { indigoResetAtom(aHandle, "S"); indigoSetCharge(aHandle, 0); }
    auto addB = [&](const char *sym, int ord) {
        const int h = indigoAddAtom(probe, sym);
        const int bh = (h >= 0) ? indigoAddBond(aHandle, h, ord) : -1;
        if (bh >= 0) indigoFree(bh);
        if (h >= 0) indigoFree(h);
        return bh >= 0;
    };
    const bool ok = (mode == 1) ? (addB("O", 2) && addB("O", 2) && addB("O", 1)) : (mode == 2) ? (addB("O", 2) && addB("O", 1)) : true;
    if (aHandle >= 0) indigoFree(aHandle);
    if (!ok) { indigoFree(probe); return QString(); }
    indigoAromatize(probe);
    const IupacResult res = IupacNamer::generateName(probe);
    indigoFree(probe);
    return res.success ? res.name : QString();
}

bool tryNameSelenocarbamateOrCarbonoselenoate(const SpecialtyNamerContext &ctx, IupacResult &outResult) {
    const Graph &g = ctx.g;
    int cAcyl = -1, chOxo = -1, h1 = -1, h2 = -1, zOxo = 0;
    for (size_t i = 0; i < g.nodes.size(); ++i) {
        const int idx = static_cast<int>(i);
        const GraphNode &cn = g.nodes[i];
        if (cn.atomicNumber != 6 || cn.totalH != 0 || cn.neighbors.size() != 3 || nodeInRings(idx, ctx.localRings)) continue;
        int oCand = -1, zOCand = 0;
        std::vector<int> arms;
        for (size_t k = 0; k < cn.neighbors.size(); ++k) {
            const int nb = cn.neighbors[k], ord = cn.bondOrders[k];
            const GraphNode &nn = g.nodes[nb];
            if (isTermChalc(nn, ord, 8) || isTermChalc(nn, ord, 34)) { oCand = nb; zOCand = nn.atomicNumber; }
            else if (ord == 1 && !nodeInRings(nb, ctx.localRings) && (nn.atomicNumber == 7 || nn.atomicNumber == 8 || nn.atomicNumber == 34)) arms.push_back(nb);
        }
        if (oCand < 0 || arms.size() != 2) continue;
        const int z1 = g.nodes[arms[0]].atomicNumber, z2 = g.nodes[arms[1]].atomicNumber;
        if (((zOCand == 34) + (z1 == 34) + (z2 == 34)) != 1) continue;
        const bool okPat = (zOCand == 8 && ((z1 == 7 && z2 == 34) || (z1 == 34 && z2 == 7))) ||
                           (zOCand == 34 && ((z1 == 7 && z2 == 8) || (z1 == 8 && z2 == 7))) ||
                           (zOCand == 8 && ((z1 == 8 && z2 == 34) || (z1 == 34 && z2 == 8))) ||
                           (zOCand == 34 && z1 == 8 && z2 == 8);
        if (!okPat) continue;
        if (cAcyl >= 0) return false;
        cAcyl = idx; chOxo = oCand; zOxo = zOCand; h1 = arms[0]; h2 = arms[1];
    }
    if (cAcyl < 0) return false;
    const std::set<int> fixed = {cAcyl, chOxo, h1, h2};
    std::set<int> visited;
    QString seName;
    std::vector<QString> oNames, nSubs;
    bool hasN = false;
    auto parseArm = [&](int hNode) {
        const int z = g.nodes[hNode].atomicNumber;
        if (z == 7) { hasN = true; return collectNArms(ctx, hNode, cAcyl, fixed, visited, nSubs); }
        int cArm = -1;
        if (!matchDivalentArm(g, hNode, cAcyl, z, ctx.localRings, cArm) || !collectArmNodes(ctx, cArm, hNode, fixed, false, visited)) return false;
        const QString nm = nameLeadWord(ctx, cArm, hNode, {cAcyl});
        if (nm.isEmpty()) return false;
        if (z == 34) seName = nm; else oNames.push_back(nm);
        return true;
    };
    if (!parseArm(h1) || !parseArm(h2) || 4 + visited.size() != g.nodes.size()) return false;
    if (hasN) {
        const QString loc = !seName.isEmpty() ? (QStringLiteral("Se-") + wrapIfComplex(seName)) : (QStringLiteral("O-") + wrapIfComplex(oNames[0]));
        return emitBalancedName(loc + QLatin1Char(' ') + formatNSubPrefix(nSubs) + QStringLiteral("carbamoselenoate"), outResult);
    }
    if (zOxo == 8) return emitBalancedName(QStringLiteral("O-") + wrapIfComplex(oNames[0]) + QStringLiteral(" Se-") + wrapIfComplex(seName) + QStringLiteral(" carbonoselenoate"), outResult);
    if (oNames[0] == oNames[1]) return emitBalancedName(QStringLiteral("O,O-") + formatMultipliedSub(2, oNames[0]) + QStringLiteral(" carbonoselenoate"), outResult);
    if (alphaSubLess(oNames[1], oNames[0])) std::swap(oNames[0], oNames[1]);
    return emitBalancedName(QStringLiteral("O-") + wrapIfComplex(oNames[0]) + QStringLiteral(" O-") + wrapIfComplex(oNames[1]) + QStringLiteral(" carbonoselenoate"), outResult);
}

bool tryNameSelenoCarboxylateEster(const SpecialtyNamerContext &ctx, IupacResult &outResult) {
    const Graph &g = ctx.g;
    int cAcyl = -1, seOxo = -1, chEster = -1, cEster = -1, cCore = -1;
    for (size_t i = 0; i < g.nodes.size(); ++i) {
        const int idx = static_cast<int>(i);
        const GraphNode &cn = g.nodes[i];
        if (cn.atomicNumber != 6 || nodeInRings(idx, ctx.localRings) || static_cast<int>(cn.neighbors.size()) + cn.totalH != 3) continue;
        int oxCand = -1, estChCand = -1, estCCand = -1, coreCand = -1;
        bool bad = false;
        for (size_t k = 0; k < cn.neighbors.size(); ++k) {
            const int nb = cn.neighbors[k], ord = cn.bondOrders[k];
            if (isTermChalc(g.nodes[nb], ord, 34) && oxCand < 0) oxCand = nb;
            else if (ord == 1 && estChCand < 0 && (matchDivalentArm(g, nb, idx, 8, ctx.localRings, estCCand) ||
                                                   matchDivalentArm(g, nb, idx, 34, ctx.localRings, estCCand))) estChCand = nb;
            else if (ord == 1 && g.nodes[nb].atomicNumber == 6 && coreCand < 0) coreCand = nb;
            else { bad = true; break; }
        }
        if (!bad && oxCand >= 0 && estChCand >= 0 && (coreCand >= 0 || cn.totalH == 1)) {
            if (cAcyl >= 0) return false;
            cAcyl = idx; seOxo = oxCand; chEster = estChCand; cEster = estCCand; cCore = coreCand;
        }
    }
    if (cAcyl < 0) return false;
    const std::set<int> fixed = {cAcyl, seOxo, chEster};
    std::set<int> estVisited, coreVisited;
    if (!collectArmNodes(ctx, cEster, chEster, fixed, false, estVisited)) return false;
    std::set<int> forbidCore = fixed; forbidCore.insert(estVisited.begin(), estVisited.end());
    if (cCore >= 0 && !collectArmNodes(ctx, cCore, cAcyl, forbidCore, true, coreVisited)) return false;
    if (3 + estVisited.size() + coreVisited.size() != g.nodes.size()) return false;
    coreVisited.insert(cAcyl);
    const QString acidName = buildProxyParent(ctx.mol, g, cAcyl, coreVisited, 2);
    const bool isDiseleno = (g.nodes[chEster].atomicNumber == 34);
    QString tail;
    if (acidName.endsWith(QStringLiteral("carboxylic acid")) && !acidName.endsWith(QStringLiteral("dicarboxylic acid")) && !acidName.endsWith(QStringLiteral("tricarboxylic acid"))) {
        tail = acidName.left(acidName.length() - 15) + (isDiseleno ? QStringLiteral("carbodiselenoate") : QStringLiteral("carboselenoate"));
    } else if (acidName.endsWith(QStringLiteral("oic acid")) && !acidName.endsWith(QStringLiteral("dioic acid")) && !acidName.endsWith(QStringLiteral("trioic acid"))) {
        tail = acidName.left(acidName.length() - 8) + (isDiseleno ? QStringLiteral("ediselenoate") : QStringLiteral("eselenoate"));
    } else return false;
    const QString estWord = nameLeadWord(ctx, cEster, chEster, {cAcyl});
    return !estWord.isEmpty() && emitBalancedName((isDiseleno ? QStringLiteral("Se-") : QStringLiteral("O-")) + wrapIfComplex(estWord) + QLatin1Char(' ') + tail, outResult);
}

bool tryNameSelenonylHalideOrAmide(const SpecialtyNamerContext &ctx, IupacResult &outResult) {
    const Graph &g = ctx.g;
    int seNode = -1, oxo0 = -1, oxo1 = -1, xNode = -1, nNode = -1, cCore = -1;
    for (size_t i = 0; i < g.nodes.size(); ++i) {
        const int idx = static_cast<int>(i);
        const GraphNode &sn = g.nodes[i];
        if (sn.atomicNumber != 34 || sn.totalH != 0 || sn.neighbors.size() != 4 || nodeInRings(idx, ctx.localRings)) continue;
        std::vector<int> oxos;
        int xCand = -1, nCand = -1, coreCand = -1;
        bool bad = false;
        for (size_t k = 0; k < sn.neighbors.size(); ++k) {
            const int nb = sn.neighbors[k], ord = sn.bondOrders[k];
            const GraphNode &nn = g.nodes[nb];
            if (isTermChalc(nn, ord, 8)) oxos.push_back(nb);
            else if (ord == 1 && nn.atomicNumber == 6 && coreCand < 0) coreCand = nb;
            else if (ord == 1 && isHalogenZ(nn.atomicNumber) && nn.neighbors.size() == 1 && nn.totalH == 0 && xCand < 0 && nCand < 0) xCand = nb;
            else if (ord == 1 && nn.atomicNumber == 7 && !nodeInRings(nb, ctx.localRings) && nCand < 0 && xCand < 0) nCand = nb;
            else { bad = true; break; }
        }
        if (!bad && oxos.size() == 2 && coreCand >= 0 && (xCand >= 0 || nCand >= 0)) {
            if (seNode >= 0) return false;
            seNode = idx; oxo0 = oxos[0]; oxo1 = oxos[1]; xNode = xCand; nNode = nCand; cCore = coreCand;
        }
    }
    if (seNode < 0) return false;
    const std::set<int> fixed = {seNode, oxo0, oxo1, (xNode >= 0) ? xNode : nNode};
    std::set<int> nVisited, coreVisited;
    std::vector<QString> nSubs;
    if (nNode >= 0 && !collectNArms(ctx, nNode, seNode, fixed, nVisited, nSubs)) return false;
    std::set<int> forbidCore = fixed; forbidCore.insert(nVisited.begin(), nVisited.end());
    if (!collectArmNodes(ctx, cCore, seNode, forbidCore, false, coreVisited) ||
        4 + nVisited.size() + coreVisited.size() != g.nodes.size()) return false;
    if (xNode >= 0) {
        coreVisited.insert(seNode);
        const QString acid = buildProxyParent(ctx.mol, g, seNode, coreVisited, 1), hal = halideWordForZ(g.nodes[xNode].atomicNumber);
        if (!acid.endsWith(QStringLiteral("sulfonic acid")) || acid.endsWith(QStringLiteral("disulfonic acid")) ||
            acid.endsWith(QStringLiteral("trisulfonic acid")) || hal.isEmpty()) return false;
        return emitBalancedName(acid.left(acid.length() - 13) + QStringLiteral("selenonyl ") + hal, outResult);
    }
    std::set<int> allNodes;
    for (size_t i = 0; i < g.nodes.size(); ++i) allNodes.insert(static_cast<int>(i));
    const QString sulf = buildProxyParent(ctx.mol, g, seNode, allNodes, 4);
    if (!sulf.endsWith(QStringLiteral("sulfonamide")) || sulf.endsWith(QStringLiteral("disulfonamide")) ||
        sulf.endsWith(QStringLiteral("trisulfonamide"))) return false;
    return emitBalancedName(sulf.left(sulf.length() - 11) + QStringLiteral("selenonamide"), outResult);
}

bool tryNameNSulfinylamine(const SpecialtyNamerContext &ctx, IupacResult &outResult) {
    const Graph &g = ctx.g;
    int sNode = -1, oNode = -1, nNode = -1, cCore = -1;
    for (size_t i = 0; i < g.nodes.size(); ++i) {
        const int idx = static_cast<int>(i);
        const GraphNode &sn = g.nodes[i];
        if (sn.atomicNumber != 16 || sn.totalH != 0 || sn.neighbors.size() != 2 ||
            nodeInRings(idx, ctx.localRings) || sn.bondOrders[0] != 2 || sn.bondOrders[1] != 2) continue;
        int oCand = -1, nCand = -1, cCand = -1;
        for (int nb : sn.neighbors) {
            const GraphNode &nn = g.nodes[nb];
            if (isTermChalc(nn, 2, 8) && oCand < 0) oCand = nb;
            else if (nn.atomicNumber == 7 && nn.totalH == 0 && nn.neighbors.size() == 2 && !nodeInRings(nb, ctx.localRings) && nCand < 0) {
                const int other = (nn.neighbors[0] == idx) ? nn.neighbors[1] : nn.neighbors[0];
                const int otherOrd = (nn.neighbors[0] == idx) ? nn.bondOrders[1] : nn.bondOrders[0];
                if (isValidIdx(g, other) && otherOrd == 1 && g.nodes[other].atomicNumber == 6) { nCand = nb; cCand = other; }
            }
        }
        if (oCand >= 0 && nCand >= 0 && cCand >= 0) { if (sNode >= 0) return false; sNode = idx; oNode = oCand; nNode = nCand; cCore = cCand; }
    }
    if (sNode < 0) return false;
    std::set<int> coreVisited;
    if (!collectArmNodes(ctx, cCore, nNode, {nNode, sNode, oNode}, false, coreVisited) ||
        3 + coreVisited.size() != g.nodes.size()) return false;
    coreVisited.insert(nNode);
    const QString amineName = buildProxyParent(ctx.mol, g, -1, coreVisited, 3);
    if ((!amineName.endsWith(QStringLiteral("amine")) && !amineName.endsWith(QStringLiteral("aniline"))) ||
        amineName.endsWith(QStringLiteral("diamine")) || amineName.endsWith(QStringLiteral("triamine"))) return false;
    static const QString kSulfinylamineTailRegex = QStringLiteral(
        "((?:bicyclo\\[[^\\]]+\\]|spiro\\[[^\\]]+\\]|cyclo(?:prop|but|pent|hex|hept|oct|non|dec|undec|dodec)(?:an|a-\\d[\\d,]*-(?:di|tri|tetra)?(?:en|yn)|-\\d+-(?:en|yn)|en|yn)?e?|"
        "naphthalene?|anthracene?|phenanthrene?|indene?|fluorene?|pyrene?|azulene?|"
        "(?:meth|eth|prop|but|pent|hex|hept|oct|non|dec|undec|dodec|tridec|tetradec|pentadec|hexadec|heptadec|octadec|nonadec|icos)(?:an|a-\\d[\\d,]*-(?:di|tri|tetra)?(?:en|yn)|-\\d+-(?:en|yn)|en|yn)?e?)"
        "(?:-\\d+-)?amine|aniline)$");
    return emitBalancedName(mergeImidicNSubBeforeTail(amineName, QStringLiteral("sulfinyl"), kSulfinylamineTailRegex), outResult);
}

bool tryNameAchiralSulfondiimine(const SpecialtyNamerContext &ctx, IupacResult &outResult) {
    const Graph &g = ctx.g;
    int sNode = -1;
    std::vector<int> cArms, nArms, cNArms;
    for (size_t i = 0; i < g.nodes.size(); ++i) {
        const int idx = static_cast<int>(i);
        const GraphNode &sn = g.nodes[i];
        if (sn.atomicNumber != 16 || sn.totalH != 0 || sn.neighbors.size() != 4 || nodeInRings(idx, ctx.localRings)) continue;
        std::vector<int> cCand, nCand, cnCand;
        bool bad = false;
        for (size_t k = 0; k < sn.neighbors.size(); ++k) {
            const int nb = sn.neighbors[k], ord = sn.bondOrders[k];
            const GraphNode &nn = g.nodes[nb];
            if (ord == 1 && nn.atomicNumber == 6) cCand.push_back(nb);
            else if (ord == 2 && nn.atomicNumber == 7 && !nodeInRings(nb, ctx.localRings)) {
                if (nn.totalH == 1 && nn.neighbors.size() == 1) { nCand.push_back(nb); cnCand.push_back(-1); }
                else if (nn.totalH == 0 && nn.neighbors.size() == 2) {
                    const int other = (nn.neighbors[0] == idx) ? nn.neighbors[1] : nn.neighbors[0];
                    const int otherOrd = (nn.neighbors[0] == idx) ? nn.bondOrders[1] : nn.bondOrders[0];
                    if (!isValidIdx(g, other) || otherOrd != 1 || g.nodes[other].atomicNumber != 6) { bad = true; break; }
                    nCand.push_back(nb); cnCand.push_back(other);
                } else { bad = true; break; }
            } else { bad = true; break; }
        }
        if (!bad && cCand.size() == 2 && nCand.size() == 2) { if (sNode >= 0) return false; sNode = idx; cArms = std::move(cCand); nArms = std::move(nCand); cNArms = std::move(cnCand); }
    }
    if (sNode < 0 || atomHasStereocenter(ctx.mol, g.nodes[sNode].indigoIdx)) return false;
    const std::set<int> fixed = {sNode, nArms[0], nArms[1]};
    std::set<int> visited;
    for (int ca : cArms) if (!collectArmNodes(ctx, ca, sNode, fixed, false, visited)) return false;
    for (size_t m = 0; m < 2; ++m) if (cNArms[m] >= 0 && !collectArmNodes(ctx, cNArms[m], nArms[m], fixed, false, visited)) return false;
    if (3 + visited.size() != g.nodes.size()) return false;
    const QString s1 = nameLeadWord(ctx, cArms[0], sNode, {}), s2 = nameLeadWord(ctx, cArms[1], sNode, {});
    if (s1.isEmpty() || s2.isEmpty()) return false;
    std::vector<QString> ims(2);
    std::vector<bool> imEnclose(2, false);
    for (size_t m = 0; m < 2; ++m) {
        if (cNArms[m] < 0) ims[m] = QStringLiteral("imino");
        else {
            const QString nSub = nameLeadWord(ctx, cNArms[m], nArms[m], {sNode});
            if (nSub.isEmpty()) return false;
            ims[m] = wrapIfComplex(nSub) + QStringLiteral("imino");
            imEnclose[m] = true;
        }
    }
    if (s1 != s2 && ims[0] != ims[1]) return false;
    struct PfxGroup { QString base; int count; bool forceEnclose; };
    std::vector<PfxGroup> groups;
    if (s1 == s2) groups.push_back({s1, 2, false}); else { groups.push_back({s1, 1, false}); groups.push_back({s2, 1, false}); }
    if (ims[0] == ims[1]) groups.push_back({ims[0], 2, imEnclose[0]}); else { groups.push_back({ims[0], 1, imEnclose[0]}); groups.push_back({ims[1], 1, imEnclose[1]}); }
    std::sort(groups.begin(), groups.end(), [](const PfxGroup &a, const PfxGroup &b) { return alphaSubLess(a.base, b.base); });
    QString prefix;
    for (size_t i = 0; i < groups.size(); ++i) {
        const auto &grp = groups[i];
        const QString tok = (grp.count > 1) ? (grp.forceEnclose ? (isoMultiPrefix(static_cast<size_t>(grp.count)) + encloseForNesting(grp.base)) : formatMultipliedSub(grp.count, grp.base))
                                            : ((i == 0 && !grp.forceEnclose) ? wrapIfComplex(grp.base) : encloseForNesting(grp.base));
        if (tok.isEmpty()) return false;
        prefix += tok;
    }
    return emitBalancedName(prefix + QStringLiteral("-lambda6-sulfane"), outResult);
}

} // namespace

bool tryNameSelenoacylSelenonylSulfinylamineSulfondiimine(const SpecialtyNamerContext &ctx, IupacResult &outResult) {
    if (ctx.mol < 0 || !hasCleanNeutralOrNitroState(ctx.mol, ctx.g)) return false;
    return tryNameSelenocarbamateOrCarbonoselenoate(ctx, outResult) ||
           tryNameSelenoCarboxylateEster(ctx, outResult) ||
           tryNameSelenonylHalideOrAmide(ctx, outResult) ||
           tryNameNSulfinylamine(ctx, outResult) ||
           tryNameAchiralSulfondiimine(ctx, outResult);
}

} // namespace specialty_internal
