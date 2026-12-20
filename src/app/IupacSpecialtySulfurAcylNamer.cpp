#include "IupacSpecialtyInternal.h"
#include "NameAssembly.h"
#include "indigo.h"
#include <QRegularExpression>
#include <QStringList>
#include <algorithm>
#include <array>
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

bool isTermOxo(const GraphNode &nn, int ord) {
    return ord == 2 && nn.atomicNumber == 8 && nn.neighbors.size() == 1 && nn.totalH == 0;
}

bool isMonoSulfurOxoacid(const QString &name, bool sulfonic) {
    const QString stem = sulfonic ? QStringLiteral("sulfonic acid") : QStringLiteral("sulfinic acid");
    return name.endsWith(stem) && !name.endsWith(QStringLiteral("di") + stem) &&
           !name.endsWith(QStringLiteral("tri") + stem);
}

bool hasCleanMolState(int mol, const std::set<int> &allowedChargedIndigo) {
    const int aIt = indigoIterateAtoms(mol);
    if (aIt < 0) return false;
    bool ok = true;
    int ah = 0;
    while ((ah = indigoNext(aIt)) > 0) {
        int rad = 0, chg = 0;
        if (indigoGetRadicalElectrons(ah, &rad) == 1 && rad > 0) ok = false;
        if (indigoIsotope(ah) > 0) ok = false;
        if (indigoGetCharge(ah, &chg) == 1 && chg != 0 && !allowedChargedIndigo.count(indigoIndex(ah))) ok = false;
        indigoFree(ah);
        if (!ok) break;
    }
    if (ah < 0) ok = false;
    indigoFree(aIt);
    return ok;
}

bool collectAcylCore(const SpecialtyNamerContext &ctx,
                     int startNode,
                     int attachNode,
                     const std::set<int> &forbiddenSet,
                     std::set<int> &outVisited) {
    const Graph &g = ctx.g;
    if (!isValidIdx(g, startNode) || g.nodes[startNode].atomicNumber != 6) return false;
    if (forbiddenSet.count(startNode) || outVisited.count(startNode)) return false;
    std::set<int> local = {startNode};
    std::vector<int> q = {startNode};
    for (size_t qi = 0; qi < q.size(); ++qi) {
        const int u = q[qi];
        const int uz = g.nodes[u].atomicNumber;
        if ((uz == 16 || uz == 15 || uz == 34 || uz == 33) && g.nodes[u].neighbors.size() >= 3) return false;
        for (size_t k = 0; k < g.nodes[u].neighbors.size(); ++k) {
            const int v = g.nodes[u].neighbors[k], ord = g.nodes[u].bondOrders[k];
            if (!isValidIdx(g, v) || g.nodes[v].atomicNumber <= 1 || (u == startNode && v == attachNode)) continue;
            if (forbiddenSet.count(v) || outVisited.count(v)) return false;
            const int vz = g.nodes[v].atomicNumber;
            if (uz == 6 && ((ord == 2 && (vz == 8 || vz == 16 || (vz == 7 && !nodeInRings(v, ctx.localRings)))) ||
                            (ord == 3 && vz == 7))) {
                return false;
            }
            if (local.insert(v).second) q.push_back(v);
        }
    }
    outVisited.insert(local.begin(), local.end());
    return true;
}

QString buildProxyParentName(int mol,
                             const Graph &g,
                             int anchorNode,
                             const std::set<int> &keepSet,
                             bool asAmide) {
    std::vector<int> remIndigo;
    remIndigo.reserve(g.nodes.size());
    for (size_t i = 0; i < g.nodes.size(); ++i) {
        if (!keepSet.count(static_cast<int>(i))) remIndigo.push_back(g.nodes[i].indigoIdx);
    }
    const int probe = indigoClone(mol);
    if (probe < 0) return QString();
    const int aHandle = indigoGetAtom(probe, g.nodes[anchorNode].indigoIdx);
    if (aHandle < 0) { indigoFree(probe); return QString(); }
    std::sort(remIndigo.begin(), remIndigo.end());
    if (!remIndigo.empty() &&
        indigoRemoveAtoms(probe, static_cast<int>(remIndigo.size()), remIndigo.data()) < 0) {
        indigoFree(aHandle);
        indigoFree(probe);
        return QString();
    }
    const int newO = indigoAddAtom(probe, "O");
    const int newN = asAmide ? indigoAddAtom(probe, "N") : -1;
    const int bO = (newO >= 0) ? indigoAddBond(aHandle, newO, asAmide ? 2 : 1) : -1;
    const int bN = (asAmide && newN >= 0 && bO >= 0) ? indigoAddBond(aHandle, newN, 1) : -1;
    if (bO >= 0) indigoFree(bO);
    if (bN >= 0) indigoFree(bN);
    if (newO >= 0) indigoFree(newO);
    if (newN >= 0) indigoFree(newN);
    indigoFree(aHandle);
    if (bO < 0 || (asAmide && bN < 0)) {
        indigoFree(probe);
        return QString();
    }
    indigoAromatize(probe);
    const IupacResult res = IupacNamer::generateName(probe);
    indigoFree(probe);
    return res.success ? res.name : QString();
}

bool matchAzideTriad(const SpecialtyNamerContext &ctx, int n1, int sNode, std::array<int, 3> &outTriad) {
    const Graph &g = ctx.g;
    if (!isValidIdx(g, n1) || nodeInRings(n1, ctx.localRings)) return false;
    const GraphNode &gn1 = g.nodes[n1];
    if (gn1.atomicNumber != 7 || gn1.totalH != 0 || gn1.neighbors.size() != 2) return false;
    const int sSide = (gn1.neighbors[0] == sNode) ? 0 : 1;
    if (gn1.neighbors[sSide] != sNode || gn1.bondOrders[sSide] != 1) return false;
    const int n2 = gn1.neighbors[1 - sSide], ord12 = gn1.bondOrders[1 - sSide];
    if (!isValidIdx(g, n2) || nodeInRings(n2, ctx.localRings)) return false;
    const GraphNode &gn2 = g.nodes[n2];
    if (gn2.atomicNumber != 7 || gn2.totalH != 0 || gn2.neighbors.size() != 2) return false;
    const int n1Side = (gn2.neighbors[0] == n1) ? 0 : 1;
    if (gn2.neighbors[n1Side] != n1) return false;
    const int n3 = gn2.neighbors[1 - n1Side], ord23 = gn2.bondOrders[1 - n1Side];
    if (!isValidIdx(g, n3) || nodeInRings(n3, ctx.localRings)) return false;
    const GraphNode &gn3 = g.nodes[n3];
    if (gn3.atomicNumber != 7 || gn3.totalH != 0 || gn3.neighbors.size() != 1) return false;

    const int q1 = getIndigoAtomCharge(ctx.mol, gn1.indigoIdx);
    const int q2 = getIndigoAtomCharge(ctx.mol, gn2.indigoIdx);
    const int q3 = getIndigoAtomCharge(ctx.mol, gn3.indigoIdx);
    const bool formA = (ord12 == 2 && ord23 == 2 && q1 == 0 && q2 == 1 && q3 == -1);
    const bool formB = (ord12 == 1 && ord23 == 3 && q1 == -1 && q2 == 1 && q3 == 0);
    if (!formA && !formB) return false;
    outTriad = {n1, n2, n3};
    return true;
}

bool matchSulfurCenterForAnhydride(const Graph &g,
                                  int sNode,
                                  int oBridge,
                                  const std::vector<std::set<int>> &rings,
                                  std::array<int, 3> &outCAndOs) {
    if (!isValidIdx(g, sNode) || nodeInRings(sNode, rings)) return false;
    const GraphNode &sn = g.nodes[sNode];
    if (sn.atomicNumber != 16 || sn.totalH != 0 || sn.neighbors.size() != 4) return false;
    int cCore = -1, o1 = -1, o2 = -1;
    bool seenBridge = false;
    for (size_t k = 0; k < sn.neighbors.size(); ++k) {
        const int nb = sn.neighbors[k], ord = sn.bondOrders[k];
        if (nb == oBridge && ord == 1 && !seenBridge) seenBridge = true;
        else if (isTermOxo(g.nodes[nb], ord)) { if (o1 < 0) o1 = nb; else if (o2 < 0) o2 = nb; else return false; }
        else if (ord == 1 && g.nodes[nb].atomicNumber == 6 && cCore < 0) cCore = nb;
        else return false;
    }
    if (!seenBridge || cCore < 0 || o1 < 0 || o2 < 0) return false;
    outCAndOs = {cCore, o1, o2};
    return true;
}

bool tryNameSulfonylOrSulfinylAzide(const SpecialtyNamerContext &ctx, IupacResult &outResult) {
    const Graph &g = ctx.g;
    int sNode = -1, cCore = -1;
    std::vector<int> oNodes;
    std::array<int, 3> azide = {-1, -1, -1};
    for (size_t i = 0; i < g.nodes.size(); ++i) {
        const int idx = static_cast<int>(i);
        const GraphNode &sn = g.nodes[i];
        if (sn.atomicNumber != 16 || sn.totalH != 0 || nodeInRings(idx, ctx.localRings)) continue;
        if (sn.neighbors.size() != 3 && sn.neighbors.size() != 4) continue;
        int cCand = -1;
        std::vector<int> oCand;
        std::array<int, 3> azCand = {-1, -1, -1};
        bool bad = false;
        for (size_t k = 0; k < sn.neighbors.size(); ++k) {
            const int nb = sn.neighbors[k], ord = sn.bondOrders[k];
            if (isTermOxo(g.nodes[nb], ord)) oCand.push_back(nb);
            else if (ord == 1 && g.nodes[nb].atomicNumber == 6 && cCand < 0) cCand = nb;
            else if (azCand[0] >= 0 || !matchAzideTriad(ctx, nb, idx, azCand)) { bad = true; break; }
        }
        const bool okCount = (sn.neighbors.size() == 4 && oCand.size() == 2) || (sn.neighbors.size() == 3 && oCand.size() == 1);
        if (!bad && okCount && cCand >= 0 && azCand[0] >= 0) {
            if (sNode >= 0) return false;
            sNode = idx; cCore = cCand; oNodes = std::move(oCand); azide = azCand;
        }
    }
    if (sNode < 0) return false;
    if (oNodes.size() == 1 && atomHasStereocenter(ctx.mol, g.nodes[sNode].indigoIdx)) return false;

    std::set<int> allowedCharged;
    for (int az : azide) {
        if (getIndigoAtomCharge(ctx.mol, g.nodes[az].indigoIdx) != 0) allowedCharged.insert(g.nodes[az].indigoIdx);
    }
    if (!hasCleanMolState(ctx.mol, allowedCharged)) return false;

    std::set<int> fixed = {sNode, azide[0], azide[1], azide[2]};
    fixed.insert(oNodes.begin(), oNodes.end());
    std::set<int> coreVisited;
    if (!collectAcylCore(ctx, cCore, sNode, fixed, coreVisited)) return false;
    if (fixed.size() + coreVisited.size() != g.nodes.size()) return false;

    std::set<int> keepSet = coreVisited;
    keepSet.insert(sNode);
    keepSet.insert(oNodes.begin(), oNodes.end());
    const QString acidName = buildProxyParentName(ctx.mol, g, sNode, keepSet, false);
    const bool isSulfonyl = (oNodes.size() == 2);
    if (!isMonoSulfurOxoacid(acidName, isSulfonyl)) return false;
    const QString fullName = acidName.left(acidName.length() - 13) +
                             (isSulfonyl ? QStringLiteral("sulfonyl azide") : QStringLiteral("sulfinyl azide"));
    if (!hasBalancedDelimiters(fullName)) return false;
    outResult = {true, fullName, QString()};
    return true;
}

bool tryNameSulfonicAnhydride(const SpecialtyNamerContext &ctx, IupacResult &outResult) {
    if (!hasCleanMolState(ctx.mol, {})) return false;
    const Graph &g = ctx.g;
    int oBridge = -1, s1 = -1, s2 = -1;
    std::array<int, 3> half1 = {-1, -1, -1}, half2 = {-1, -1, -1};
    for (size_t i = 0; i < g.nodes.size(); ++i) {
        const int idx = static_cast<int>(i);
        const GraphNode &on = g.nodes[i];
        if (on.atomicNumber != 8 || on.totalH != 0 || on.neighbors.size() != 2 ||
            nodeInRings(idx, ctx.localRings) || on.bondOrders[0] != 1 || on.bondOrders[1] != 1) {
            continue;
        }
        const int ns1 = on.neighbors[0], ns2 = on.neighbors[1];
        std::array<int, 3> h1 = {-1, -1, -1}, h2 = {-1, -1, -1};
        if (ns1 != ns2 && matchSulfurCenterForAnhydride(g, ns1, idx, ctx.localRings, h1) &&
            matchSulfurCenterForAnhydride(g, ns2, idx, ctx.localRings, h2)) {
            if (oBridge >= 0) return false;
            oBridge = idx; s1 = ns1; s2 = ns2; half1 = h1; half2 = h2;
        }
    }
    if (oBridge < 0) return false;

    const std::set<int> fixed = {oBridge, s1, half1[1], half1[2], s2, half2[1], half2[2]};
    std::set<int> core1, core2;
    if (!collectAcylCore(ctx, half1[0], s1, fixed, core1)) return false;
    std::set<int> forbid2 = fixed;
    forbid2.insert(core1.begin(), core1.end());
    if (!collectAcylCore(ctx, half2[0], s2, forbid2, core2)) return false;
    if (fixed.size() + core1.size() + core2.size() != g.nodes.size()) return false;

    std::set<int> keep1 = core1, keep2 = core2;
    keep1.insert({s1, half1[1], half1[2]});
    keep2.insert({s2, half2[1], half2[2]});
    const QString acid1 = buildProxyParentName(ctx.mol, g, s1, keep1, false);
    const QString acid2 = buildProxyParentName(ctx.mol, g, s2, keep2, false);
    if (!isMonoSulfurOxoacid(acid1, true) || !isMonoSulfurOxoacid(acid2, true)) return false;

    const QString stem1 = acid1.left(acid1.length() - 5), stem2 = acid2.left(acid2.length() - 5);
    const QString fullName = (stem1 == stem2)
        ? (stem1 + QStringLiteral(" anhydride"))
        : (alphaSubLess(stem1, stem2) ? (stem1 + QLatin1Char(' ') + stem2 + QStringLiteral(" anhydride"))
                                      : (stem2 + QLatin1Char(' ') + stem1 + QStringLiteral(" anhydride")));
    if (!hasBalancedDelimiters(fullName)) return false;
    outResult = {true, fullName, QString()};
    return true;
}

bool tryNameSulfinateOrThiosulfonateEster(const SpecialtyNamerContext &ctx, IupacResult &outResult) {
    if (!hasCleanMolState(ctx.mol, {})) return false;
    const Graph &g = ctx.g;
    int sNode = -1, bridgeNode = -1, cAlk = -1, cCore = -1;
    bool isThio = false;
    std::vector<int> oNodes;
    for (size_t i = 0; i < g.nodes.size(); ++i) {
        const int idx = static_cast<int>(i);
        const GraphNode &sn = g.nodes[i];
        if (sn.atomicNumber != 16 || sn.totalH != 0 || nodeInRings(idx, ctx.localRings)) continue;
        if (sn.neighbors.size() != 3 && sn.neighbors.size() != 4) continue;
        const bool candThio = (sn.neighbors.size() == 4);
        int brCand = -1, alkCand = -1, coreCand = -1;
        std::vector<int> oCand;
        bool bad = false;
        for (size_t k = 0; k < sn.neighbors.size(); ++k) {
            const int nb = sn.neighbors[k], ord = sn.bondOrders[k];
            const GraphNode &nn = g.nodes[nb];
            if (isTermOxo(nn, ord)) oCand.push_back(nb);
            else if (ord == 1 && nn.atomicNumber == (candThio ? 16 : 8) && !nodeInRings(nb, ctx.localRings) &&
                     nn.totalH == 0 && nn.neighbors.size() == 2 && nn.bondOrders[0] == 1 && nn.bondOrders[1] == 1 &&
                     brCand < 0) {
                const int other = (nn.neighbors[0] == idx) ? nn.neighbors[1] : nn.neighbors[0];
                if (!isValidIdx(g, other) || g.nodes[other].atomicNumber != 6) { bad = true; break; }
                brCand = nb; alkCand = other;
            } else if (ord == 1 && nn.atomicNumber == 6 && coreCand < 0) coreCand = nb;
            else { bad = true; break; }
        }
        const bool okO = candThio ? (oCand.size() == 2) : (oCand.size() == 1);
        if (!bad && okO && brCand >= 0 && coreCand >= 0) {
            if (sNode >= 0) return false;
            sNode = idx; bridgeNode = brCand; cAlk = alkCand; cCore = coreCand;
            isThio = candThio; oNodes = std::move(oCand);
        }
    }
    if (sNode < 0 || (!isThio && atomHasStereocenter(ctx.mol, g.nodes[sNode].indigoIdx))) return false;

    std::set<int> fixed = {sNode, bridgeNode};
    fixed.insert(oNodes.begin(), oNodes.end());
    std::set<int> alkVisited, coreVisited;
    if (!collectCHalogenBranch(g, cAlk, bridgeNode, fixed, alkVisited)) return false;
    std::set<int> forbidCore = fixed;
    forbidCore.insert(alkVisited.begin(), alkVisited.end());
    if (!collectAcylCore(ctx, cCore, sNode, forbidCore, coreVisited)) return false;
    if (fixed.size() + alkVisited.size() + coreVisited.size() != g.nodes.size()) return false;

    std::set<int> keepSet = coreVisited;
    keepSet.insert(sNode);
    keepSet.insert(oNodes.begin(), oNodes.end());
    const QString acidName = buildProxyParentName(ctx.mol, g, sNode, keepSet, false);
    const QString rawSub = normalizeSubstituentEnclosure(ctx.nameBranch(cAlk, bridgeNode, {bridgeNode, sNode}));
    if (rawSub.isEmpty() || !isMonoSulfurOxoacid(acidName, isThio)) return false;
    const QString leadAlk = unwrapEsterLeadWord(rawSub);
    const QString stem = acidName.left(acidName.length() - 13);
    const QString fullName = isThio
        ? (QStringLiteral("S-") + wrapIfComplex(leadAlk) + QLatin1Char(' ') + stem + QStringLiteral("sulfonothioate"))
        : (leadAlk + QLatin1Char(' ') + stem + QStringLiteral("sulfinate"));
    if (!hasBalancedDelimiters(fullName)) return false;
    outResult = {true, fullName, QString()};
    return true;
}

QString halideWordForZ(int z) {
    if (z == 9) return QStringLiteral("fluoride");
    if (z == 17) return QStringLiteral("chloride");
    if (z == 35) return QStringLiteral("bromide");
    if (z == 53) return QStringLiteral("iodide");
    return QString();
}

bool tryNameCarboximidoylHalide(const SpecialtyNamerContext &ctx, IupacResult &outResult) {
    if (!hasCleanMolState(ctx.mol, {})) return false;
    const Graph &g = ctx.g;
    int cImid = -1, xHal = -1, nImino = -1, cCore = -1;
    for (size_t i = 0; i < g.nodes.size(); ++i) {
        const int idx = static_cast<int>(i);
        const GraphNode &cn = g.nodes[i];
        if (cn.atomicNumber != 6 || nodeInRings(idx, ctx.localRings) ||
            static_cast<int>(cn.neighbors.size()) + cn.totalH != 3) {
            continue;
        }
        int xCand = -1, nCand = -1, coreCand = -1;
        bool bad = false;
        for (size_t k = 0; k < cn.neighbors.size(); ++k) {
            const int nb = cn.neighbors[k], ord = cn.bondOrders[k];
            const GraphNode &nn = g.nodes[nb];
            if (ord == 1 && isHalogenZ(nn.atomicNumber) && nn.neighbors.size() == 1 && nn.totalH == 0 && xCand < 0) xCand = nb;
            else if (ord == 2 && nn.atomicNumber == 7 && !nodeInRings(nb, ctx.localRings) &&
                     static_cast<int>(nn.neighbors.size()) + nn.totalH == 2 && nCand < 0) nCand = nb;
            else if (ord == 1 && nn.atomicNumber == 6 && coreCand < 0) coreCand = nb;
            else { bad = true; break; }
        }
        if (!bad && xCand >= 0 && nCand >= 0 && (coreCand >= 0 || cn.totalH == 1)) {
            if (cImid >= 0) return false;
            cImid = idx; xHal = xCand; nImino = nCand; cCore = coreCand;
        }
    }
    if (cImid < 0) return false;

    int iminoC = -1;
    for (size_t k = 0; k < g.nodes[nImino].neighbors.size(); ++k) {
        const int nb = g.nodes[nImino].neighbors[k];
        if (nb == cImid || g.nodes[nb].atomicNumber <= 1) continue;
        if (g.nodes[nb].atomicNumber != 6 || g.nodes[nImino].bondOrders[k] != 1 || iminoC >= 0) return false;
        iminoC = nb;
    }

    const std::set<int> fixed = {cImid, xHal, nImino};
    std::set<int> armVisited, coreVisited;
    if (iminoC >= 0 && !collectCHalogenBranch(g, iminoC, nImino, fixed, armVisited)) return false;
    std::set<int> forbidCore = fixed;
    forbidCore.insert(armVisited.begin(), armVisited.end());
    if (cCore >= 0 && !collectAcylCore(ctx, cCore, cImid, forbidCore, coreVisited)) return false;
    if (fixed.size() + armVisited.size() + coreVisited.size() != g.nodes.size()) return false;

    QString nSubName;
    if (iminoC >= 0) {
        nSubName = unwrapEsterLeadWord(
            normalizeSubstituentEnclosure(ctx.nameBranch(iminoC, nImino, {nImino, cImid})));
        if (nSubName.isEmpty()) return false;
    }
    std::set<int> keepSet = coreVisited;
    keepSet.insert(cImid);
    const QString amide = buildProxyParentName(ctx.mol, g, cImid, keepSet, true);
    QString baseStem;
    if (amide.endsWith(QStringLiteral("carboxamide")) && !amide.endsWith(QStringLiteral("dicarboxamide"))) {
        baseStem = amide.left(amide.length() - 11) + QStringLiteral("carboximidoyl");
    } else if (amide.endsWith(QStringLiteral("amide")) && !amide.endsWith(QStringLiteral("diamide")) &&
               !amide.endsWith(QStringLiteral("sulfonamide")) && !amide.endsWith(QStringLiteral("sulfinamide")) &&
               !amide.endsWith(QStringLiteral("thioamide")) && !amide.endsWith(QStringLiteral("cyanamide"))) {
        baseStem = amide.left(amide.length() - 5) + QStringLiteral("imidoyl");
    } else {
        return false;
    }
    static const QString kImidoylTailRegex = QStringLiteral(
        "((?:cyclo(?:prop|but|pent|hex|hept|oct|non|dec|undec|dodec)(?:an|a-\\d[\\d,]*-(?:di|tri|tetra)?(?:en|yn)|-\\d+-(?:en|yn)|en|yn)e?|"
        "benzene|naphthalene|anthracene|phenanthrene|indene|fluorene|pyrene|azulene|adamantane|"
        "pyridine|pyrimidine|pyrazine|pyridazine|thiophene|furan|1H-pyrrole|pyrrole|1H-pyrazole|1H-imidazole|"
        "1,3-thiazole|1,3-oxazole|1,2-oxazole|1,2-thiazole|quinoline|isoquinoline|1H-indole|indole|1-benzothiophene|1-benzofuran|"
        "(?:(?:\\d+(?:,\\d+)*-(?:di|tri|tetra)?(?:oxa|thia|aza|arsa|phospha|sila)-?)*(?:(?:bi|tri|tetra)?cyclo\\[[^\\]]+\\]|(?:di|tri)?spiro\\[[^\\]]+\\]))?"
        "(?:meth|eth|prop|but|pent|hex|hept|oct|non|dec|undec|dodec|tridec|tetradec|pentadec|hexadec|heptadec|octadec|nonadec|icos)"
        "(?:an|a-\\d[\\d,]*-(?:di|tri|tetra)?(?:en|yn)|-\\d+-(?:en|yn)|en|yn)e?)"
        "(?:-\\d+-)?(?:carbox)?imidoyl)$");
    const QString stem = mergeImidicNSubBeforeTail(baseStem, nSubName, kImidoylTailRegex);
    const QString halWord = halideWordForZ(g.nodes[xHal].atomicNumber);
    if (stem.isEmpty() || halWord.isEmpty()) return false;
    const QString fullName = stem + QLatin1Char(' ') + halWord;
    if (!hasBalancedDelimiters(fullName)) return false;
    outResult = {true, fullName, QString()};
    return true;
}

} // namespace

bool tryNameSulfurAzideAnhydrideEsterOrImidoyl(const SpecialtyNamerContext &ctx, IupacResult &outResult) {
    if (ctx.mol < 0) return false;
    if (tryNameSulfonylOrSulfinylAzide(ctx, outResult)) return true;
    if (tryNameSulfonicAnhydride(ctx, outResult)) return true;
    if (tryNameSulfinateOrThiosulfonateEster(ctx, outResult)) return true;
    if (tryNameCarboximidoylHalide(ctx, outResult)) return true;
    return false;
}

} // namespace specialty_internal
