#include "IupacSpecialtyInternal.h"
#include "NameAssembly.h"
#include "indigo.h"
#include <QStringList>
#include <algorithm>
#include <map>
#include <set>
#include <vector>

namespace specialty_internal {

namespace {

int getIndigoAtomCharge(int mol, int indigoIdx) {
    const int ah = indigoGetAtom(mol, indigoIdx);
    if (ah < 0) return 0;
    int chg = 0;
    indigoGetCharge(ah, &chg);
    indigoFree(ah);
    return chg;
}

bool atomHasStereocenter(int mol, int indigoIdx) {
    const int ah = indigoGetAtom(mol, indigoIdx);
    if (ah < 0) return false;
    const int st = indigoStereocenterType(ah);
    indigoFree(ah);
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
        nn.neighbors.size() != 2 || nn.bondOrders[0] != 1 || nn.bondOrders[1] != 1) {
        return false;
    }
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
        else if (on.atomicNumber == 8 && on.totalH == 0 && on.neighbors.size() == 1) {
            oNodes.push_back(nb); oOrders.push_back(ord);
        } else return false;
    }
    if (cCount != 1 || oNodes.size() != 2) return false;
    const int cN = getIndigoAtomCharge(mol, nn.indigoIdx);
    const int c0 = getIndigoAtomCharge(mol, g.nodes[oNodes[0]].indigoIdx);
    const int c1 = getIndigoAtomCharge(mol, g.nodes[oNodes[1]].indigoIdx);
    const bool neutral = (cN == 0 && c0 == 0 && c1 == 0 && oOrders[0] == 2 && oOrders[1] == 2);
    const bool dipolar = (cN == 1 && ((oOrders[0] == 2 && c0 == 0 && oOrders[1] == 1 && c1 == -1) ||
                                      (oOrders[1] == 2 && c1 == 0 && oOrders[0] == 1 && c0 == -1)));
    if (!neutral && !dipolar) return false;
    outOxos = std::move(oNodes);
    return true;
}

bool hasCleanNeutralOrNitroState(int mol, const Graph &g) {
    std::set<int> allowedNitroIndigo;
    std::vector<int> oxos;
    for (size_t i = 0; i < g.nodes.size(); ++i) {
        if (g.nodes[i].atomicNumber == 7 && isGraphNitroTriad(g, mol, static_cast<int>(i), oxos)) {
            if (getIndigoAtomCharge(mol, g.nodes[i].indigoIdx) != 0) allowedNitroIndigo.insert(g.nodes[i].indigoIdx);
            for (int oi : oxos) {
                if (getIndigoAtomCharge(mol, g.nodes[oi].indigoIdx) != 0) allowedNitroIndigo.insert(g.nodes[oi].indigoIdx);
            }
        }
    }
    const int aIt = indigoIterateAtoms(mol);
    if (aIt < 0) return false;
    bool ok = true;
    int ah = 0;
    while ((ah = indigoNext(aIt)) != 0) {
        int rad = 0, chg = 0;
        if ((indigoGetRadicalElectrons(ah, &rad) == 1 && rad > 0) || indigoIsotope(ah) > 0 ||
            (indigoGetCharge(ah, &chg) == 1 && chg != 0 && !allowedNitroIndigo.count(indigoIndex(ah)))) {
            ok = false;
        }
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

bool isTermOxo(const GraphNode &nn, int ord) {
    return ord == 2 && nn.atomicNumber == 8 && nn.neighbors.size() == 1 && nn.totalH == 0;
}

bool isMonoSulfurOxoacid(const QString &name, bool sulfonic) {
    const QString stem = sulfonic ? QStringLiteral("sulfonic acid") : QStringLiteral("sulfinic acid");
    return name.endsWith(stem) && !name.endsWith(QStringLiteral("di") + stem) &&
           !name.endsWith(QStringLiteral("tri") + stem);
}

bool collectArmNodes(const SpecialtyNamerContext &ctx,
                     int startC,
                     int attachParent,
                     const std::set<int> &forbiddenTargets,
                     bool allowEtherAndRings,
                     std::set<int> &outVisited) {
    const Graph &g = ctx.g;
    if (!isValidIdx(g, startC) || g.nodes[startC].atomicNumber != 6 ||
        forbiddenTargets.count(startC) || outVisited.count(startC)) {
        return false;
    }
    std::set<int> local = {startC};
    std::vector<int> q = {startC}, oxos;
    for (size_t qi = 0; qi < q.size(); ++qi) {
        const int u = q[qi], uz = g.nodes[u].atomicNumber;
        if (allowEtherAndRings) {
            if (uz == 14) return false;
            if ((uz == 16 || uz == 15 || uz == 34 || uz == 33 || uz == 52 || uz == 51 || uz == 5) &&
                g.nodes[u].neighbors.size() >= 3) {
                return false;
            }
            if ((uz == 8 || uz == 16 || uz == 34 || uz == 52) && g.nodes[u].totalH >= 1) return false;
        }
        for (size_t k = 0; k < g.nodes[u].neighbors.size(); ++k) {
            const int v = g.nodes[u].neighbors[k], ord = g.nodes[u].bondOrders[k];
            if (!isValidIdx(g, v) || g.nodes[v].atomicNumber <= 1 || (u == startC && v == attachParent)) continue;
            if (forbiddenTargets.count(v) || outVisited.count(v)) return false;
            const GraphNode &vn = g.nodes[v];
            if (vn.atomicNumber == 7 && !nodeInRings(v, ctx.localRings)) {
                if (ord != 1 || !isGraphNitroTriad(g, ctx.mol, v, oxos) || !local.insert(v).second) return false;
                for (int oi : oxos) {
                    if (forbiddenTargets.count(oi) || outVisited.count(oi) || !local.insert(oi).second) return false;
                }
                continue;
            }
            if (allowEtherAndRings) {
                if (uz == 6 && ((ord == 2 && (vn.atomicNumber == 8 || vn.atomicNumber == 16 || vn.atomicNumber == 34)) ||
                                (ord == 3 && vn.atomicNumber == 7))) {
                    return false;
                }
                if (local.insert(v).second) q.push_back(v);
            } else if (vn.atomicNumber == 6) {
                if (local.insert(v).second) q.push_back(v);
            } else if (ord == 1 && isHalogenZ(vn.atomicNumber) && vn.neighbors.size() == 1 && vn.totalH == 0) {
                if (!local.insert(v).second) return false;
            } else {
                return false;
            }
        }
    }
    outVisited.insert(local.begin(), local.end());
    return true;
}

QString buildProxyOxoParent(int mol, const Graph &g, int anchorNode, const std::set<int> &keepSet, int mode) {
    std::vector<int> remIndigo;
    remIndigo.reserve(g.nodes.size());
    for (size_t i = 0; i < g.nodes.size(); ++i) {
        if (!keepSet.count(static_cast<int>(i))) remIndigo.push_back(g.nodes[i].indigoIdx);
    }
    const int probe = indigoClone(mol);
    if (probe < 0) return QString();
    const int aHandle = indigoGetAtom(probe, g.nodes[anchorNode].indigoIdx);
    if (aHandle < 0) { indigoFree(probe); return QString(); }
    if (!specRemoveAtomsWithExplicitH(probe, remIndigo)) { indigoFree(aHandle); indigoFree(probe); return QString(); }
    if (mode == 1) { indigoResetAtom(aHandle, "S"); indigoSetCharge(aHandle, 0); }
    auto addBonded = [&](const char *sym, int ord) {
        const int h = indigoAddAtom(probe, sym);
        const int bh = (h >= 0) ? indigoAddBond(aHandle, h, ord) : -1;
        if (bh >= 0) indigoFree(bh);
        if (h >= 0) indigoFree(h);
        return bh >= 0;
    };
    const bool ok = (mode == 0) ? addBonded("O", 1)
                  : (mode == 1) ? (addBonded("O", 2) && addBonded("O", 2) && addBonded("O", 1))
                                : (addBonded("O", 2) && addBonded("N", 1));
    indigoFree(aHandle);
    if (!ok) { indigoFree(probe); return QString(); }
    indigoAromatize(probe);
    const IupacResult res = IupacNamer::generateName(probe);
    indigoFree(probe);
    return res.success ? res.name : QString();
}

bool tryNameDiorganylSulfateOrSulfite(const SpecialtyNamerContext &ctx, IupacResult &outResult) {
    const Graph &g = ctx.g;
    int sNode = -1;
    bool isSulfate = false;
    std::vector<int> oxoNodes, oBridges, cArms;
    for (size_t i = 0; i < g.nodes.size(); ++i) {
        const int idx = static_cast<int>(i);
        const GraphNode &sn = g.nodes[i];
        if (sn.atomicNumber != 16 || sn.totalH != 0 || nodeInRings(idx, ctx.localRings) ||
            (sn.neighbors.size() != 3 && sn.neighbors.size() != 4)) continue;
        const bool candSulf = (sn.neighbors.size() == 4);
        std::vector<int> oCand, brCand, cCand;
        bool bad = false;
        for (size_t k = 0; k < sn.neighbors.size(); ++k) {
            const int nb = sn.neighbors[k], ord = sn.bondOrders[k];
            int cOther = -1;
            if (isTermOxo(g.nodes[nb], ord)) oCand.push_back(nb);
            else if (ord == 1 && matchDivalentArm(g, nb, idx, 8, ctx.localRings, cOther)) {
                brCand.push_back(nb); cCand.push_back(cOther);
            } else { bad = true; break; }
        }
        if (!bad && oCand.size() == (candSulf ? 2U : 1U) && brCand.size() == 2 && cCand[0] != cCand[1]) {
            if (sNode >= 0) return false;
            sNode = idx; isSulfate = candSulf; oxoNodes = std::move(oCand); oBridges = std::move(brCand); cArms = std::move(cCand);
        }
    }
    if (sNode < 0 || (!isSulfate && atomHasStereocenter(ctx.mol, g.nodes[sNode].indigoIdx))) return false;
    std::set<int> fixed = {sNode, oBridges[0], oBridges[1]}, visited;
    fixed.insert(oxoNodes.begin(), oxoNodes.end());
    if (!collectArmNodes(ctx, cArms[0], oBridges[0], fixed, false, visited) ||
        !collectArmNodes(ctx, cArms[1], oBridges[1], fixed, false, visited) ||
        fixed.size() + visited.size() != g.nodes.size()) return false;
    QString s1 = nameLeadWord(ctx, cArms[0], oBridges[0], {sNode});
    QString s2 = nameLeadWord(ctx, cArms[1], oBridges[1], {sNode});
    if (s1.isEmpty() || s2.isEmpty() || (!isSulfate && s1 != s2)) return false;
    const QString suffix = isSulfate ? QStringLiteral(" sulfate") : QStringLiteral(" sulfite");
    if (s1 == s2) return emitBalancedName(formatMultipliedSub(2, s1) + suffix, outResult);
    if (alphaSubLess(s2, s1)) std::swap(s1, s2);
    return emitBalancedName(s1 + QLatin1Char(' ') + s2 + suffix, outResult);
}

bool tryNameSulfenylOrSelenenylHalide(const SpecialtyNamerContext &ctx, IupacResult &outResult) {
    const Graph &g = ctx.g;
    int chNode = -1, xNode = -1, cCore = -1;
    for (size_t i = 0; i < g.nodes.size(); ++i) {
        const int idx = static_cast<int>(i);
        const GraphNode &cn = g.nodes[i];
        if ((cn.atomicNumber != 16 && cn.atomicNumber != 34) || cn.totalH != 0 || cn.neighbors.size() != 2 ||
            nodeInRings(idx, ctx.localRings) || cn.bondOrders[0] != 1 || cn.bondOrders[1] != 1) continue;
        int xCand = -1, cCand = -1;
        for (int nb : cn.neighbors) {
            const GraphNode &nn = g.nodes[nb];
            if (isHalogenZ(nn.atomicNumber) && nn.neighbors.size() == 1 && nn.totalH == 0 && xCand < 0) xCand = nb;
            else if (nn.atomicNumber == 6 && cCand < 0) cCand = nb;
        }
        if (xCand >= 0 && cCand >= 0) {
            if (chNode >= 0) return false;
            chNode = idx; xNode = xCand; cCore = cCand;
        }
    }
    if (chNode < 0) return false;
    std::set<int> coreVisited;
    if (!collectArmNodes(ctx, cCore, chNode, {chNode, xNode}, false, coreVisited) ||
        2 + coreVisited.size() != g.nodes.size()) return false;
    coreVisited.insert(chNode);
    const QString acidName = buildProxyOxoParent(ctx.mol, g, chNode, coreVisited, 1);
    const QString halWord = halideWordForZ(g.nodes[xNode].atomicNumber);
    if (!isMonoSulfurOxoacid(acidName, true) || halWord.isEmpty()) return false;
    const QString mid = (g.nodes[chNode].atomicNumber == 16) ? QStringLiteral("sulfenyl ") : QStringLiteral("selenenyl ");
    return emitBalancedName(acidName.left(acidName.length() - 13) + mid + halWord, outResult);
}

bool tryNameThiosulfinateEster(const SpecialtyNamerContext &ctx, IupacResult &outResult) {
    const Graph &g = ctx.g;
    int sOxo = -1, oOxo = -1, sThio = -1, cAlk = -1, cCore = -1;
    for (size_t i = 0; i < g.nodes.size(); ++i) {
        const int idx = static_cast<int>(i);
        const GraphNode &sn = g.nodes[i];
        if (sn.atomicNumber != 16 || sn.totalH != 0 || sn.neighbors.size() != 3 || nodeInRings(idx, ctx.localRings)) continue;
        int oCand = -1, sCand = -1, alkCand = -1, coreCand = -1;
        bool bad = false;
        for (size_t k = 0; k < sn.neighbors.size(); ++k) {
            const int nb = sn.neighbors[k], ord = sn.bondOrders[k];
            if (isTermOxo(g.nodes[nb], ord) && oCand < 0) oCand = nb;
            else if (ord == 1 && sCand < 0 && matchDivalentArm(g, nb, idx, 16, ctx.localRings, alkCand)) sCand = nb;
            else if (ord == 1 && g.nodes[nb].atomicNumber == 6 && coreCand < 0) coreCand = nb;
            else { bad = true; break; }
        }
        if (!bad && oCand >= 0 && sCand >= 0 && coreCand >= 0) {
            if (sOxo >= 0) return false;
            sOxo = idx; oOxo = oCand; sThio = sCand; cAlk = alkCand; cCore = coreCand;
        }
    }
    if (sOxo < 0 || atomHasStereocenter(ctx.mol, g.nodes[sOxo].indigoIdx)) return false;
    const std::set<int> fixed = {sOxo, oOxo, sThio};
    std::set<int> alkVisited, coreVisited;
    if (!collectArmNodes(ctx, cAlk, sThio, fixed, false, alkVisited)) return false;
    std::set<int> forbidCore = fixed;
    forbidCore.insert(alkVisited.begin(), alkVisited.end());
    if (!collectArmNodes(ctx, cCore, sOxo, forbidCore, true, coreVisited) ||
        fixed.size() + alkVisited.size() + coreVisited.size() != g.nodes.size()) return false;
    coreVisited.insert({sOxo, oOxo});
    const QString acidName = buildProxyOxoParent(ctx.mol, g, sOxo, coreVisited, 0);
    const QString sWord = nameLeadWord(ctx, cAlk, sThio, {sOxo});
    if (sWord.isEmpty() || !isMonoSulfurOxoacid(acidName, false)) return false;
    return emitBalancedName(QStringLiteral("S-") + wrapIfComplex(sWord) + QLatin1Char(' ') +
                            acidName.left(acidName.length() - 13) + QStringLiteral("sulfinothioate"), outResult);
}

bool tryNameTrivalentPhosphorusOxyester(const SpecialtyNamerContext &ctx, IupacResult &outResult) {
    const Graph &g = ctx.g;
    int pNode = -1;
    std::vector<std::pair<int, int>> oxyArms;
    std::vector<int> cArms;
    for (size_t i = 0; i < g.nodes.size(); ++i) {
        const int idx = static_cast<int>(i);
        const GraphNode &pn = g.nodes[i];
        if (pn.atomicNumber != 15 || pn.totalH != 0 || pn.neighbors.size() != 3 || nodeInRings(idx, ctx.localRings) ||
            pn.bondOrders[0] != 1 || pn.bondOrders[1] != 1 || pn.bondOrders[2] != 1) continue;
        std::vector<std::pair<int, int>> oCand;
        std::vector<int> cCand;
        bool bad = false;
        for (int nb : pn.neighbors) {
            int cOther = -1;
            if (matchDivalentArm(g, nb, idx, 8, ctx.localRings, cOther)) oCand.push_back({nb, cOther});
            else if (g.nodes[nb].atomicNumber == 6) cCand.push_back(nb);
            else { bad = true; break; }
        }
        if (!bad && !oCand.empty() && oCand.size() + cCand.size() == 3) {
            if (pNode >= 0) return false;
            pNode = idx; oxyArms = std::move(oCand); cArms = std::move(cCand);
        }
    }
    if (pNode < 0 || atomHasStereocenter(ctx.mol, g.nodes[pNode].indigoIdx)) return false;
    std::set<int> fixed = {pNode}, visited;
    for (const auto &oa : oxyArms) fixed.insert(oa.first);
    for (const auto &oa : oxyArms) if (!collectArmNodes(ctx, oa.second, oa.first, fixed, false, visited)) return false;
    for (int ca : cArms) if (!collectArmNodes(ctx, ca, pNode, fixed, false, visited)) return false;
    if (fixed.size() + visited.size() != g.nodes.size()) return false;
    std::vector<QString> oNames, cNames;
    for (const auto &oa : oxyArms) {
        const QString s = nameLeadWord(ctx, oa.second, oa.first, {pNode});
        if (s.isEmpty()) return false;
        oNames.push_back(s);
    }
    for (int ca : cArms) {
        const QString s = nameLeadWord(ctx, ca, pNode, {});
        if (s.isEmpty()) return false;
        cNames.push_back(s);
    }
    if (oxyArms.size() == 2) {
        return (oNames[0] == oNames[1]) &&
               emitBalancedName(formatMultipliedSub(2, oNames[0]) + QLatin1Char(' ') +
                                wrapIfComplex(cNames[0]) + QStringLiteral("phosphonite"), outResult);
    }
    if (oxyArms.size() == 1) {
        return (cNames[0] == cNames[1]) &&
               emitBalancedName(oNames[0] + QLatin1Char(' ') + formatMultipliedSub(2, cNames[0]) + QStringLiteral("phosphinite"), outResult);
    }
    std::map<QString, int> oCounts;
    for (const QString &on : oNames) oCounts[on]++;
    if (oCounts.size() > 2) return false;
    if (oCounts.size() == 1) return emitBalancedName(formatMultipliedSub(3, oNames[0]) + QStringLiteral(" phosphite"), outResult);
    std::vector<std::pair<QString, QString>> items;
    for (const auto &kv : oCounts) items.push_back({kv.first, kv.second == 2 ? formatMultipliedSub(2, kv.first) : kv.first});
    std::sort(items.begin(), items.end(), [](const auto &a, const auto &b) { return alphaSubLess(a.first, b.first); });
    return emitBalancedName(items[0].second + QLatin1Char(' ') + items[1].second + QStringLiteral(" phosphite"), outResult);
}

bool tryNameNSubThioimidateEster(const SpecialtyNamerContext &ctx, IupacResult &outResult) {
    const Graph &g = ctx.g;
    int cImid = -1, nImino = -1, iminoC = -1, sEster = -1, cEster = -1, cCore = -1;
    for (size_t i = 0; i < g.nodes.size(); ++i) {
        const int idx = static_cast<int>(i);
        const GraphNode &cn = g.nodes[i];
        if (cn.atomicNumber != 6 || nodeInRings(idx, ctx.localRings) || static_cast<int>(cn.neighbors.size()) + cn.totalH != 3) continue;
        int nCand = -1, imCCand = -1, sCand = -1, estCCand = -1, coreCand = -1;
        bool bad = false;
        for (size_t k = 0; k < cn.neighbors.size(); ++k) {
            const int nb = cn.neighbors[k], ord = cn.bondOrders[k];
            const GraphNode &nn = g.nodes[nb];
            if (ord == 2 && nn.atomicNumber == 7 && !nodeInRings(nb, ctx.localRings) && nn.totalH == 0 && nn.neighbors.size() == 2 && nCand < 0) {
                const int other = (nn.neighbors[0] == idx) ? nn.neighbors[1] : nn.neighbors[0];
                const int otherOrd = (nn.neighbors[0] == idx) ? nn.bondOrders[1] : nn.bondOrders[0];
                if (!isValidIdx(g, other) || otherOrd != 1 || g.nodes[other].atomicNumber != 6) { bad = true; break; }
                nCand = nb; imCCand = other;
            } else if (ord == 1 && sCand < 0 && matchDivalentArm(g, nb, idx, 16, ctx.localRings, estCCand)) sCand = nb;
            else if (ord == 1 && nn.atomicNumber == 6 && coreCand < 0) coreCand = nb;
            else { bad = true; break; }
        }
        if (!bad && nCand >= 0 && sCand >= 0 && (coreCand >= 0 || cn.totalH == 1)) {
            if (cImid >= 0) return false;
            cImid = idx; nImino = nCand; iminoC = imCCand; sEster = sCand; cEster = estCCand; cCore = coreCand;
        }
    }
    if (cImid < 0) return false;
    const std::set<int> fixed = {cImid, nImino, sEster};
    std::set<int> nVisited, sVisited, coreVisited;
    if (!collectArmNodes(ctx, iminoC, nImino, fixed, false, nVisited)) return false;
    std::set<int> forbidS = fixed;
    forbidS.insert(nVisited.begin(), nVisited.end());
    if (!collectArmNodes(ctx, cEster, sEster, forbidS, false, sVisited)) return false;
    std::set<int> forbidCore = forbidS;
    forbidCore.insert(sVisited.begin(), sVisited.end());
    if (cCore >= 0 && !collectArmNodes(ctx, cCore, cImid, forbidCore, true, coreVisited)) return false;
    if (fixed.size() + nVisited.size() + sVisited.size() + coreVisited.size() != g.nodes.size()) return false;
    const QString nSub = nameLeadWord(ctx, iminoC, nImino, {cImid});
    const QString estSub = nameLeadWord(ctx, cEster, sEster, {cImid});
    if (nSub.isEmpty() || estSub.isEmpty()) return false;
    coreVisited.insert(cImid);
    const QString amide = buildProxyOxoParent(ctx.mol, g, cImid, coreVisited, 2);
    QString baseStem;
    if (amide.endsWith(QStringLiteral("carboxamide")) && !amide.endsWith(QStringLiteral("dicarboxamide"))) {
        baseStem = amide.left(amide.length() - 11) + QStringLiteral("carboximidothioate");
    } else if (amide.endsWith(QStringLiteral("amide")) && !amide.endsWith(QStringLiteral("diamide")) &&
               !amide.endsWith(QStringLiteral("sulfonamide")) && !amide.endsWith(QStringLiteral("sulfinamide")) &&
               !amide.endsWith(QStringLiteral("thioamide")) && !amide.endsWith(QStringLiteral("cyanamide"))) {
        baseStem = amide.left(amide.length() - 5) + QStringLiteral("imidothioate");
    } else return false;
    static const QString kThioimidateTailRegex = QStringLiteral(
        "((?:bicyclo\\[[^\\]]+\\]|spiro\\[[^\\]]+\\]|cyclo(?:prop|but|pent|hex|hept|oct|non|dec|undec|dodec)(?:an|a-\\d[\\d,]*-(?:di|tri|tetra)?(?:en|yn)|-\\d+-(?:en|yn)|en|yn)e?|"
        "benzene|naphthalene|anthracene|phenanthrene|indene|fluorene|pyrene|azulene|pyridine|pyrimidine|pyrazine|pyridazine|thiophene|furan|1H-pyrrole|pyrrole|1H-pyrazole|1H-imidazole|"
        "1,3-thiazole|1,3-oxazole|1,2-oxazole|1,2-thiazole|quinoline|isoquinoline|1H-indole|indole|1-benzothiophene|1-benzofuran|"
        "(?:meth|eth|prop|but|pent|hex|hept|oct|non|dec|undec|dodec|tridec|tetradec|pentadec|hexadec|heptadec|octadec|nonadec|icos)(?:an|a-\\d[\\d,]*-(?:di|tri|tetra)?(?:en|yn)|-\\d+-(?:en|yn)|en|yn)e?)(?:-\\d+-)?(?:carbox)?imidothioate)$");
    const QString stem = mergeImidicNSubBeforeTail(baseStem, nSub, kThioimidateTailRegex);
    return !stem.isEmpty() && emitBalancedName(estSub + QLatin1Char(' ') + stem, outResult);
}

} // namespace

bool tryNameSulfatePhosphiteSulfenylThioimidate(const SpecialtyNamerContext &ctx, IupacResult &outResult) {
    if (ctx.mol < 0 || !hasCleanNeutralOrNitroState(ctx.mol, ctx.g)) return false;
    return tryNameDiorganylSulfateOrSulfite(ctx, outResult) ||
           tryNameSulfenylOrSelenenylHalide(ctx, outResult) ||
           tryNameThiosulfinateEster(ctx, outResult) ||
           tryNameTrivalentPhosphorusOxyester(ctx, outResult) ||
           tryNameNSubThioimidateEster(ctx, outResult);
}

} // namespace specialty_internal
