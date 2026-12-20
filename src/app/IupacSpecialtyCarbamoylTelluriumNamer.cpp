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

bool isCleanNeutralMolNoAtomStereo(int mol, int centerIndigoIdx = -1) {
    if (mol < 0) return false;
    if (centerIndigoIdx >= 0) {
        const int ch = indigoGetAtom(mol, centerIndigoIdx);
        if (ch < 0) return false;
        const int st = indigoStereocenterType(ch);
        indigoFree(ch);
        if (st != 0) return false;
    }
    const int aIt = indigoIterateAtoms(mol);
    if (aIt < 0) return false;
    bool ok = true;
    int ah = 0;
    while ((ah = indigoNext(aIt)) != 0) {
        int rad = 0, chg = 0;
        if ((indigoGetRadicalElectrons(ah, &rad) == 1 && rad > 0) ||
            indigoIsotope(ah) > 0 ||
            (indigoGetCharge(ah, &chg) == 1 && chg != 0)) {
            ok = false;
        }
        indigoFree(ah);
        if (!ok) break;
    }
    indigoFree(aIt);
    return ok;
}

QString halogenWordForZ(int z) {
    if (z == 9) return QStringLiteral("fluoride");
    if (z == 17) return QStringLiteral("chloride");
    if (z == 35) return QStringLiteral("bromide");
    if (z == 53) return QStringLiteral("iodide");
    return QString();
}

bool isTermOxo(const GraphNode &nn, int ord) {
    return ord == 2 && nn.atomicNumber == 8 && nn.neighbors.size() == 1 && nn.totalH == 0;
}

bool isMonoSulfurOxoacid(const QString &name, bool sulfonic) {
    const QString stem = sulfonic ? QStringLiteral("sulfonic acid") : QStringLiteral("sulfinic acid");
    return name.endsWith(stem) && !name.endsWith(QStringLiteral("di") + stem) &&
           !name.endsWith(QStringLiteral("tri") + stem);
}

bool collectAndNameNArms(const SpecialtyNamerContext &ctx,
                         int nNode,
                         int centerNode,
                         const std::set<int> &fixed,
                         std::set<int> &visited,
                         std::vector<QString> &outSubs) {
    outSubs.clear();
    const Graph &g = ctx.g;
    if (!isValidIdx(g, nNode) || nodeInRings(nNode, ctx.localRings)) return false;
    const GraphNode &nn = g.nodes[nNode];
    if (nn.atomicNumber != 7 || static_cast<int>(nn.neighbors.size()) + nn.totalH != 3) return false;
    std::vector<int> cArms;
    for (size_t k = 0; k < nn.neighbors.size(); ++k) {
        const int nb = nn.neighbors[k];
        if (nb == centerNode || g.nodes[nb].atomicNumber <= 1) continue;
        if (nn.bondOrders[k] != 1 || g.nodes[nb].atomicNumber != 6) return false;
        cArms.push_back(nb);
    }
    if (cArms.size() > 2) return false;
    for (int ca : cArms) {
        if (!collectCHalogenBranch(g, ca, nNode, fixed, visited)) return false;
        const QString nm = unwrapEsterLeadWord(normalizeSubstituentEnclosure(ctx.nameBranch(ca, nNode, {nNode, centerNode})));
        if (nm.isEmpty()) return false;
        outSubs.push_back(nm);
    }
    std::sort(outSubs.begin(), outSubs.end(), alphaSubLess);
    return true;
}

QString formatLocantSubPrefix(const std::map<QString, QStringList> &subToLocs) {
    if (subToLocs.empty()) return QString();
    std::vector<std::pair<QString, QStringList>> entries(subToLocs.begin(), subToLocs.end());
    std::sort(entries.begin(), entries.end(), [](const auto &a, const auto &b) {
        return alphaSubLess(a.first, b.first);
    });
    QStringList parts;
    for (const auto &kv : entries) {
        const QString multSub = formatMultipliedSub(static_cast<int>(kv.second.size()), kv.first);
        if (multSub.isEmpty()) return QString();
        parts.append(kv.second.join(',') + QLatin1Char('-') + multSub);
    }
    return parts.join('-');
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
        const int u = q[qi], uz = g.nodes[u].atomicNumber;
        if (uz == 14) return false;
        if ((uz == 16 || uz == 15 || uz == 34 || uz == 33 || uz == 52 || uz == 51 || uz == 5) &&
            g.nodes[u].neighbors.size() >= 3) {
            return false;
        }
        if ((uz == 16 || uz == 34 || uz == 52) && g.nodes[u].totalH >= 1) return false;
        for (size_t k = 0; k < g.nodes[u].neighbors.size(); ++k) {
            const int v = g.nodes[u].neighbors[k], ord = g.nodes[u].bondOrders[k];
            if (!isValidIdx(g, v) || g.nodes[v].atomicNumber <= 1 || (u == startNode && v == attachNode)) continue;
            if (forbiddenSet.count(v) || outVisited.count(v)) return false;
            const int vz = g.nodes[v].atomicNumber;
            if (uz == 6 && ((ord == 2 && (vz == 8 || vz == 16 || vz == 34 || vz == 52 ||
                                          (vz == 7 && !nodeInRings(v, ctx.localRings)))) ||
                            (ord == 3 && vz == 7))) {
                return false;
            }
            if (local.insert(v).second) q.push_back(v);
        }
    }
    outVisited.insert(local.begin(), local.end());
    return true;
}

QString buildSulfurAcidProxyFromSe(int mol,
                                     const Graph &g,
                                     int seNode,
                                     const std::set<int> &keepSet) {
    std::vector<int> remIndigo;
    remIndigo.reserve(g.nodes.size());
    for (size_t i = 0; i < g.nodes.size(); ++i) {
        if (!keepSet.count(static_cast<int>(i))) {
            if (g.nodes[i].indigoIdx < 0) return QString();
            remIndigo.push_back(g.nodes[i].indigoIdx);
        }
    }
    const int probe = indigoClone(mol);
    if (probe < 0) return QString();
    const int seHandle = indigoGetAtom(probe, g.nodes[seNode].indigoIdx);
    if (seHandle < 0) { indigoFree(probe); return QString(); }
    std::sort(remIndigo.begin(), remIndigo.end());
    if (!remIndigo.empty()) indigoRemoveAtoms(probe, static_cast<int>(remIndigo.size()), remIndigo.data());
    indigoResetAtom(seHandle, "S");
    const int newO = indigoAddAtom(probe, "O");
    const int bO = (newO >= 0) ? indigoAddBond(seHandle, newO, 1) : -1;
    if (bO >= 0) indigoFree(bO);
    if (newO >= 0) indigoFree(newO);
    indigoFree(seHandle);
    if (bO < 0) { indigoFree(probe); return QString(); }
    indigoAromatize(probe);
    const IupacResult res = IupacNamer::generateName(probe);
    indigoFree(probe);
    return res.success ? res.name : QString();
}

bool tryNameNSubCarbamoylOrThiocarbamoylHalide(const SpecialtyNamerContext &ctx, IupacResult &outResult) {
    if (!isCleanNeutralMolNoAtomStereo(ctx.mol)) return false;
    const Graph &g = ctx.g;
    int cAcyl = -1, chalcNode = -1, xHal = -1, nNode = -1;
    for (size_t i = 0; i < g.nodes.size(); ++i) {
        const GraphNode &cn = g.nodes[i];
        if (cn.atomicNumber != 6 || cn.totalH != 0 || cn.neighbors.size() != 3 ||
            nodeInRings(static_cast<int>(i), ctx.localRings)) {
            continue;
        }
        int cCand = -1, xCand = -1, nCand = -1;
        for (size_t k = 0; k < cn.neighbors.size(); ++k) {
            const int nb = cn.neighbors[k], ord = cn.bondOrders[k];
            const GraphNode &nn = g.nodes[nb];
            if (ord == 2 && (nn.atomicNumber == 8 || nn.atomicNumber == 16) && nn.neighbors.size() == 1 &&
                nn.totalH == 0 && cCand < 0) {
                cCand = nb;
            } else if (ord == 1 && isHalogenZ(nn.atomicNumber) && nn.neighbors.size() == 1 &&
                       nn.totalH == 0 && xCand < 0) {
                xCand = nb;
            } else if (ord == 1 && nn.atomicNumber == 7 && !nodeInRings(nb, ctx.localRings) &&
                       static_cast<int>(nn.neighbors.size()) + nn.totalH == 3 && nCand < 0) {
                nCand = nb;
            }
        }
        if (cCand >= 0 && xCand >= 0 && nCand >= 0) {
            if (cAcyl >= 0) return false;
            cAcyl = static_cast<int>(i);
            chalcNode = cCand;
            xHal = xCand;
            nNode = nCand;
        }
    }
    if (cAcyl < 0) return false;

    const std::set<int> fixed = {cAcyl, chalcNode, xHal, nNode};
    std::set<int> visited;
    std::vector<QString> nSubs;
    if (!collectAndNameNArms(ctx, nNode, cAcyl, fixed, visited, nSubs)) return false;
    if (nSubs.empty() || visited.size() + 4 != g.nodes.size()) return false;

    std::map<QString, QStringList> subToLocs;
    for (const QString &s : nSubs) subToLocs[s].append(QStringLiteral("N"));
    const QString prefix = formatLocantSubPrefix(subToLocs);
    const QString halWord = halogenWordForZ(g.nodes[xHal].atomicNumber);
    const QString stem = (g.nodes[chalcNode].atomicNumber == 8) ? QStringLiteral("carbamoyl ")
                                                                : QStringLiteral("carbamothioyl ");
    const QString fullName = prefix + stem + halWord;
    if (prefix.isEmpty() || halWord.isEmpty() || !hasBalancedDelimiters(fullName)) return false;
    outResult = {true, fullName, QString()};
    return true;
}

bool buildPhosphonicOrientation(const std::vector<QString> &n0Subs,
                              const std::vector<QString> &n1Subs,
                              const QString &pSub,
                              bool swapN,
                              std::vector<std::vector<int>> &outRanks,
                              QString &outName) {
    outRanks.clear();
    outName.clear();
    const std::vector<QString> &firstSubs = swapN ? n1Subs : n0Subs;
    const std::vector<QString> &secondSubs = swapN ? n0Subs : n1Subs;
    std::map<QString, QStringList> subToLocs;
    std::map<QString, std::vector<int>> subToRank;
    std::vector<int> combinedLocs;
    for (const QString &s : firstSubs) { subToLocs[s].append(QStringLiteral("N")); subToRank[s].push_back(0); combinedLocs.push_back(0); }
    for (const QString &s : secondSubs) { subToLocs[s].append(QStringLiteral("N'")); subToRank[s].push_back(1); combinedLocs.push_back(1); }
    subToLocs[pSub].append(QStringLiteral("P"));
    subToRank[pSub].push_back(2);
    combinedLocs.push_back(2);
    outRanks.push_back(std::move(combinedLocs));

    const QString prefix = formatLocantSubPrefix(subToLocs);
    if (prefix.isEmpty()) return false;
    std::vector<std::pair<QString, std::vector<int>>> entries(subToRank.begin(), subToRank.end());
    std::sort(entries.begin(), entries.end(), [](const auto &a, const auto &b) {
        return alphaSubLess(a.first, b.first);
    });
    for (const auto &kv : entries) outRanks.push_back(kv.second);
    outName = prefix + QStringLiteral("phosphonic diamide");
    return hasBalancedDelimiters(outName);
}

bool tryNamePhosphinicOrPhosphonicAmide(const SpecialtyNamerContext &ctx, IupacResult &outResult) {
    const Graph &g = ctx.g;
    int pNode = -1;
    for (size_t i = 0; i < g.nodes.size(); ++i) {
        const GraphNode &pn = g.nodes[i];
        if (pn.atomicNumber == 15 && pn.totalH == 0 && pn.neighbors.size() == 4 &&
            !nodeInRings(static_cast<int>(i), ctx.localRings)) {
            if (pNode >= 0) return false;
            pNode = static_cast<int>(i);
        }
    }
    if (pNode < 0 || !isCleanNeutralMolNoAtomStereo(ctx.mol, g.nodes[pNode].indigoIdx)) return false;

    int oOxo = -1;
    std::vector<int> cArms, nNodes;
    for (size_t k = 0; k < g.nodes[pNode].neighbors.size(); ++k) {
        const int nb = g.nodes[pNode].neighbors[k], ord = g.nodes[pNode].bondOrders[k];
        const GraphNode &nn = g.nodes[nb];
        if (isTermOxo(nn, ord) && oOxo < 0) {
            oOxo = nb;
        } else if (ord == 1 && nn.atomicNumber == 6) {
            cArms.push_back(nb);
        } else if (ord == 1 && nn.atomicNumber == 7 && !nodeInRings(nb, ctx.localRings) &&
                   static_cast<int>(nn.neighbors.size()) + nn.totalH == 3) {
            nNodes.push_back(nb);
        } else {
            return false;
        }
    }
    const bool isPhosAmide = (oOxo >= 0 && cArms.size() == 2 && nNodes.size() == 1);
    const bool isPhosDiamide = (oOxo >= 0 && cArms.size() == 1 && nNodes.size() == 2);
    if (!isPhosAmide && !isPhosDiamide) return false;

    std::set<int> fixed = {pNode, oOxo};
    for (int nn : nNodes) fixed.insert(nn);
    std::set<int> visited;
    std::vector<QString> pSubs;
    for (int ca : cArms) {
        if (!collectCHalogenBranch(g, ca, pNode, fixed, visited)) return false;
        const QString nm = unwrapEsterLeadWord(normalizeSubstituentEnclosure(ctx.nameBranch(ca, pNode, {pNode})));
        if (nm.isEmpty()) return false;
        pSubs.push_back(nm);
    }
    std::vector<std::vector<QString>> nSubGroups(nNodes.size());
    for (size_t ni = 0; ni < nNodes.size(); ++ni) {
        if (!collectAndNameNArms(ctx, nNodes[ni], pNode, fixed, visited, nSubGroups[ni])) return false;
    }
    if (visited.size() + fixed.size() != g.nodes.size()) return false;

    QString fullName;
    if (isPhosAmide) {
        std::map<QString, QStringList> subToLocs;
        for (const QString &s : nSubGroups[0]) subToLocs[s].append(QStringLiteral("N"));
        for (const QString &s : pSubs) subToLocs[s].append(QStringLiteral("P"));
        const QString prefix = formatLocantSubPrefix(subToLocs);
        fullName = prefix + QStringLiteral("phosphinic amide");
        if (prefix.isEmpty() || !hasBalancedDelimiters(fullName)) return false;
    } else {
        std::vector<std::vector<int>> r1, r2;
        QString n1, n2;
        if (!buildPhosphonicOrientation(nSubGroups[0], nSubGroups[1], pSubs[0], false, r1, n1) ||
            !buildPhosphonicOrientation(nSubGroups[0], nSubGroups[1], pSubs[0], true, r2, n2)) {
            return false;
        }
        fullName = (r1 != r2) ? ((r1 < r2) ? n1 : n2) : ((n1 <= n2) ? n1 : n2);
    }
    outResult = {true, fullName, QString()};
    return true;
}

bool tryNameOrganotelluriumOxoacid(const SpecialtyNamerContext &ctx, IupacResult &outResult) {
    if (ctx.mol < 0) return false;
    const Graph &g = ctx.g;
    int teCount = 0, teNode = -1;
    for (size_t i = 0; i < g.nodes.size(); ++i) {
        if (g.nodes[i].atomicNumber == 52) { teCount++; teNode = static_cast<int>(i); }
    }
    if (teCount != 1 || teNode < 0 || nodeInRings(teNode, ctx.localRings) || g.nodes[teNode].totalH != 0) {
        return false;
    }
    const GraphNode &te = g.nodes[teNode];
    if ((te.neighbors.size() != 3 && te.neighbors.size() != 4) ||
        !isCleanNeutralMolNoAtomStereo(ctx.mol, te.indigoIdx)) {
        return false;
    }

    int ohNode = -1, cCore = -1;
    std::vector<int> oxoNodes;
    for (size_t k = 0; k < te.neighbors.size(); ++k) {
        const int nb = te.neighbors[k], ord = te.bondOrders[k];
        const GraphNode &nn = g.nodes[nb];
        if (nn.atomicNumber == 8 && ord == 1 && nn.neighbors.size() == 1 && nn.totalH == 1 && ohNode < 0) ohNode = nb;
        else if (isTermOxo(nn, ord)) oxoNodes.push_back(nb);
        else if (nn.atomicNumber == 6 && ord == 1 && cCore < 0) cCore = nb;
        else return false;
    }
    if (ohNode < 0 || (oxoNodes.size() != 1 && oxoNodes.size() != 2) || cCore < 0) return false;

    std::set<int> fixed = {teNode, ohNode};
    fixed.insert(oxoNodes.begin(), oxoNodes.end());
    std::set<int> coreVisited;
    if (!collectAcylCore(ctx, cCore, teNode, fixed, coreVisited) ||
        fixed.size() + coreVisited.size() != g.nodes.size()) {
        return false;
    }

    const int probe = indigoClone(ctx.mol);
    if (probe < 0) return false;
    const int teHandle = indigoGetAtom(probe, te.indigoIdx);
    if (teHandle < 0) { indigoFree(probe); return false; }
    indigoResetAtom(teHandle, "S");
    indigoFree(teHandle);
    indigoAromatize(probe);
    const IupacResult baseRes = IupacNamer::generateName(probe);
    indigoFree(probe);
    const bool isTelronic = (oxoNodes.size() == 2);
    if (!baseRes.success || !isMonoSulfurOxoacid(baseRes.name, isTelronic)) return false;

    const QString fullName = baseRes.name.left(baseRes.name.length() - 13) +
                             (isTelronic ? QStringLiteral("telluronic acid") : QStringLiteral("tellurinic acid"));
    if (!hasBalancedDelimiters(fullName)) return false;
    outResult = {true, fullName, QString()};
    return true;
}

bool tryNameSeleninateOrSelenonateEster(const SpecialtyNamerContext &ctx, IupacResult &outResult) {
    if (ctx.mol < 0) return false;
    const Graph &g = ctx.g;
    int seCount = 0, seNode = -1;
    for (size_t i = 0; i < g.nodes.size(); ++i) {
        if (g.nodes[i].atomicNumber == 34) { seCount++; seNode = static_cast<int>(i); }
    }
    if (seCount != 1 || seNode < 0 || nodeInRings(seNode, ctx.localRings) || g.nodes[seNode].totalH != 0) {
        return false;
    }
    const GraphNode &se = g.nodes[seNode];
    if ((se.neighbors.size() != 3 && se.neighbors.size() != 4) ||
        !isCleanNeutralMolNoAtomStereo(ctx.mol, se.indigoIdx)) {
        return false;
    }

    int oBridge = -1, cAlk = -1, cCore = -1;
    std::vector<int> oxoNodes;
    for (size_t k = 0; k < se.neighbors.size(); ++k) {
        const int nb = se.neighbors[k], ord = se.bondOrders[k];
        const GraphNode &nn = g.nodes[nb];
        if (isTermOxo(nn, ord)) {
            oxoNodes.push_back(nb);
        } else if (ord == 1 && nn.atomicNumber == 8 && !nodeInRings(nb, ctx.localRings) && nn.totalH == 0 &&
                   nn.neighbors.size() == 2 && nn.bondOrders[0] == 1 && nn.bondOrders[1] == 1 && oBridge < 0) {
            const int other = (nn.neighbors[0] == seNode) ? nn.neighbors[1] : nn.neighbors[0];
            if (!isValidIdx(g, other) || g.nodes[other].atomicNumber != 6) return false;
            oBridge = nb;
            cAlk = other;
        } else if (ord == 1 && nn.atomicNumber == 6 && cCore < 0) {
            cCore = nb;
        } else {
            return false;
        }
    }
    if ((oxoNodes.size() != 1 && oxoNodes.size() != 2) || oBridge < 0 || cAlk < 0 || cCore < 0) return false;

    std::set<int> fixed = {seNode, oBridge};
    fixed.insert(oxoNodes.begin(), oxoNodes.end());
    std::set<int> alkVisited, coreVisited;
    if (!collectCHalogenBranch(g, cAlk, oBridge, fixed, alkVisited)) return false;
    std::set<int> forbidCore = fixed;
    forbidCore.insert(alkVisited.begin(), alkVisited.end());
    if (!collectAcylCore(ctx, cCore, seNode, forbidCore, coreVisited)) return false;
    if (fixed.size() + alkVisited.size() + coreVisited.size() != g.nodes.size()) return false;

    std::set<int> keepSet = coreVisited;
    keepSet.insert(seNode);
    keepSet.insert(oxoNodes.begin(), oxoNodes.end());
    const bool isSelenonate = (oxoNodes.size() == 2);
    const QString acidName = buildSulfurAcidProxyFromSe(ctx.mol, g, seNode, keepSet);
    const QString leadAlk = unwrapEsterLeadWord(normalizeSubstituentEnclosure(
        ctx.nameBranch(cAlk, oBridge, {oBridge, seNode})));
    if (leadAlk.isEmpty() || !isMonoSulfurOxoacid(acidName, isSelenonate)) return false;

    const QString stem = acidName.left(acidName.length() - 13);
    const QString fullName = leadAlk + QLatin1Char(' ') + stem +
                             (isSelenonate ? QStringLiteral("selenonate") : QStringLiteral("seleninate"));
    if (!hasBalancedDelimiters(fullName)) return false;
    outResult = {true, fullName, QString()};
    return true;
}

bool tryNameSymmetricalSulfamide(const SpecialtyNamerContext &ctx, IupacResult &outResult) {
    if (!isCleanNeutralMolNoAtomStereo(ctx.mol)) return false;
    const Graph &g = ctx.g;
    int sNode = -1;
    for (size_t i = 0; i < g.nodes.size(); ++i) {
        const GraphNode &sn = g.nodes[i];
        if (sn.atomicNumber == 16 && sn.totalH == 0 && sn.neighbors.size() == 4 &&
            !nodeInRings(static_cast<int>(i), ctx.localRings)) {
            if (sNode >= 0) return false;
            sNode = static_cast<int>(i);
        }
    }
    if (sNode < 0) return false;

    std::vector<int> oxoNodes, nNodes;
    for (size_t k = 0; k < g.nodes[sNode].neighbors.size(); ++k) {
        const int nb = g.nodes[sNode].neighbors[k], ord = g.nodes[sNode].bondOrders[k];
        const GraphNode &nn = g.nodes[nb];
        if (isTermOxo(nn, ord)) oxoNodes.push_back(nb);
        else if (ord == 1 && nn.atomicNumber == 7 && !nodeInRings(nb, ctx.localRings) &&
                 static_cast<int>(nn.neighbors.size()) + nn.totalH == 3) {
            nNodes.push_back(nb);
        } else {
            return false;
        }
    }
    if (oxoNodes.size() != 2 || nNodes.size() != 2) return false;

    const std::set<int> fixed = {sNode, oxoNodes[0], oxoNodes[1], nNodes[0], nNodes[1]};
    std::set<int> visited;
    std::vector<QString> subs0, subs1;
    if (!collectAndNameNArms(ctx, nNodes[0], sNode, fixed, visited, subs0) ||
        !collectAndNameNArms(ctx, nNodes[1], sNode, fixed, visited, subs1)) {
        return false;
    }
    if (subs0.empty() || subs0 != subs1 || visited.size() + 5 != g.nodes.size()) return false;

    std::map<QString, QStringList> subToLocs;
    for (const QString &s : subs0) subToLocs[s].append(QStringLiteral("N"));
    for (const QString &s : subs1) subToLocs[s].append(QStringLiteral("N'"));
    const QString prefix = formatLocantSubPrefix(subToLocs);
    const QString fullName = prefix + QStringLiteral("sulfuric diamide");
    if (prefix.isEmpty() || !hasBalancedDelimiters(fullName)) return false;
    outResult = {true, fullName, QString()};
    return true;
}

} // namespace

bool tryNameCarbamoylPhosphamideTelluriumSeleninateSulfamide(const SpecialtyNamerContext &ctx,
                                                            IupacResult &outResult) {
    if (tryNameNSubCarbamoylOrThiocarbamoylHalide(ctx, outResult)) return true;
    if (tryNamePhosphinicOrPhosphonicAmide(ctx, outResult)) return true;
    if (tryNameOrganotelluriumOxoacid(ctx, outResult)) return true;
    if (tryNameSeleninateOrSelenonateEster(ctx, outResult)) return true;
    if (tryNameSymmetricalSulfamide(ctx, outResult)) return true;
    return false;
}

} // namespace specialty_internal
