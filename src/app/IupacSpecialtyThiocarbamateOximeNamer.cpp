#include "IupacSpecialtyInternal.h"
#include "IupacChargedNamer.h"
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
    while ((ah = indigoNext(aIt)) > 0) {
        int rad = 0, chg = 0;
        if ((indigoGetRadicalElectrons(ah, &rad) == 1 && rad > 0) ||
            indigoIsotope(ah) > 0 ||
            (indigoGetCharge(ah, &chg) == 1 && chg != 0)) {
            ok = false;
        }
        indigoFree(ah);
        if (!ok) break;
    }
    if (ah < 0) ok = false;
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

struct PrefixGroup {
    QString base;
    int count = 1;
    bool forceEnclose = false;
};

QString formatSortedCenterPrefix(std::vector<PrefixGroup> groups) {
    std::sort(groups.begin(), groups.end(), [](const PrefixGroup &a, const PrefixGroup &b) {
        return alphaSubLess(a.base, b.base);
    });
    QString prefix;
    for (size_t i = 0; i < groups.size(); ++i) {
        const PrefixGroup &grp = groups[i];
        const QString tok = (grp.count > 1)
                                ? formatMultipliedSub(grp.count, grp.base)
                                : ((i == 0 && !grp.forceEnclose) ? wrapIfComplex(grp.base) : encloseForNesting(grp.base));
        if (tok.isEmpty()) return QString();
        prefix += tok;
    }
    return prefix;
}

bool tryNameSThiocarbamateOrOSCarbonothioate(const SpecialtyNamerContext &ctx, IupacResult &outResult) {
    if (!isCleanNeutralMolNoAtomStereo(ctx.mol)) return false;
    const Graph &g = ctx.g;
    int cAcyl = -1, oOxo = -1, h1 = -1, h2 = -1;
    for (size_t i = 0; i < g.nodes.size(); ++i) {
        const GraphNode &cn = g.nodes[i];
        if (cn.atomicNumber != 6 || cn.totalH != 0 || cn.neighbors.size() != 3 ||
            nodeInRings(static_cast<int>(i), ctx.localRings)) {
            continue;
        }
        int oCand = -1;
        std::vector<int> arms;
        for (size_t k = 0; k < cn.neighbors.size(); ++k) {
            const int nb = cn.neighbors[k], ord = cn.bondOrders[k];
            const GraphNode &nn = g.nodes[nb];
            if (ord == 2 && nn.atomicNumber == 8 && nn.neighbors.size() == 1 && nn.totalH == 0 && oCand < 0) {
                oCand = nb;
            } else if (ord == 1 && !nodeInRings(nb, ctx.localRings) &&
                       (nn.atomicNumber == 7 || nn.atomicNumber == 8 || nn.atomicNumber == 16)) {
                arms.push_back(nb);
            }
        }
        if (oCand >= 0 && arms.size() == 2) {
            const int z1 = g.nodes[arms[0]].atomicNumber, z2 = g.nodes[arms[1]].atomicNumber;
            const bool isSTc = ((z1 == 16 && z2 == 7) || (z1 == 7 && z2 == 16));
            const bool isOSCt = ((z1 == 8 && z2 == 16) || (z1 == 16 && z2 == 8));
            if (!isSTc && !isOSCt) continue;
            cAcyl = static_cast<int>(i);
            oOxo = oCand;
            h1 = arms[0];
            h2 = arms[1];
            break;
        }
    }
    if (cAcyl < 0) return false;

    const std::set<int> forbidden = {cAcyl, oOxo, h1, h2};
    std::set<int> visited;
    QString oName, sName;
    std::vector<QString> nSubs;
    auto parseArm = [&](int hNode) -> bool {
        const GraphNode &hn = g.nodes[hNode];
        if (hn.atomicNumber == 8 || hn.atomicNumber == 16) {
            if (hn.totalH != 0 || hn.neighbors.size() != 2 || hn.bondOrders[0] != 1 || hn.bondOrders[1] != 1) return false;
            const int cArm = (hn.neighbors[0] == cAcyl) ? hn.neighbors[1] : hn.neighbors[0];
            if (!collectCHalogenBranch(g, cArm, hNode, forbidden, visited)) return false;
            const QString nm = unwrapEsterLeadWord(normalizeSubstituentEnclosure(ctx.nameBranch(cArm, hNode, {hNode, cAcyl})));
            if (nm.isEmpty()) return false;
            if (hn.atomicNumber == 8) oName = nm;
            else sName = nm;
            return true;
        }
        if (static_cast<int>(hn.neighbors.size()) + hn.totalH != 3) return false;
        std::vector<int> cArms;
        for (size_t k = 0; k < hn.neighbors.size(); ++k) {
            const int nb = hn.neighbors[k];
            if (nb == cAcyl || g.nodes[nb].atomicNumber <= 1) continue;
            if (hn.bondOrders[k] != 1 || !collectCHalogenBranch(g, nb, hNode, forbidden, visited)) return false;
            cArms.push_back(nb);
        }
        if (cArms.size() > 2) return false;
        for (int ca : cArms) {
            const QString nm = unwrapEsterLeadWord(normalizeSubstituentEnclosure(ctx.nameBranch(ca, hNode, {hNode, cAcyl})));
            if (nm.isEmpty()) return false;
            nSubs.push_back(nm);
        }
        return true;
    };
    if (!parseArm(h1) || !parseArm(h2) || visited.size() + 4 != g.nodes.size()) return false;

    QString fullName;
    if (!oName.isEmpty()) {
        fullName = QStringLiteral("O-") + wrapIfComplex(oName) +
                   QStringLiteral(" S-") + wrapIfComplex(sName) + QStringLiteral(" carbonothioate");
    } else {
        QString nPrefix;
        if (nSubs.size() == 1) {
            nPrefix = QStringLiteral("N-") + wrapIfComplex(nSubs[0]);
        } else if (nSubs.size() == 2) {
            if (nSubs[0] == nSubs[1]) {
                nPrefix = QStringLiteral("N,N-") + formatMultipliedSub(2, nSubs[0]);
            } else {
                if (alphaSubLess(nSubs[1], nSubs[0])) std::swap(nSubs[0], nSubs[1]);
                nPrefix = QStringLiteral("N-") + wrapIfComplex(nSubs[0]) + QStringLiteral("-N-") + wrapIfComplex(nSubs[1]);
            }
        }
        fullName = QStringLiteral("S-") + wrapIfComplex(sName) + QLatin1Char(' ') + nPrefix + QStringLiteral("carbamothioate");
    }
    if (fullName.isEmpty() || !hasBalancedDelimiters(fullName)) return false;
    outResult = {true, fullName, QString()};
    return true;
}

bool tryNameNSubSulfoximine(const SpecialtyNamerContext &ctx, IupacResult &outResult) {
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
    if (sNode < 0 || !isCleanNeutralMolNoAtomStereo(ctx.mol, g.nodes[sNode].indigoIdx)) return false;

    int oNode = -1, nImino = -1;
    std::vector<int> cArms;
    for (size_t k = 0; k < g.nodes[sNode].neighbors.size(); ++k) {
        const int nb = g.nodes[sNode].neighbors[k], ord = g.nodes[sNode].bondOrders[k];
        const GraphNode &nn = g.nodes[nb];
        if (ord == 2 && nn.atomicNumber == 8 && nn.neighbors.size() == 1 && nn.totalH == 0 && oNode < 0) {
            oNode = nb;
        } else if (ord == 2 && nn.atomicNumber == 7 && nn.totalH == 0 && nn.neighbors.size() == 2 &&
                   !nodeInRings(nb, ctx.localRings) && nImino < 0) {
            nImino = nb;
        } else if (ord == 1 && nn.atomicNumber == 6) {
            cArms.push_back(nb);
        } else {
            return false;
        }
    }
    if (oNode < 0 || nImino < 0 || cArms.size() != 2) return false;

    int cN = -1;
    for (size_t k = 0; k < g.nodes[nImino].neighbors.size(); ++k) {
        const int nb = g.nodes[nImino].neighbors[k];
        if (nb == sNode) continue;
        if (g.nodes[nImino].bondOrders[k] != 1 || g.nodes[nb].atomicNumber != 6 || cN >= 0) return false;
        cN = nb;
    }
    if (cN < 0) return false;

    const std::set<int> coreFixed = {sNode, oNode, nImino};
    std::set<int> visited;
    if (!collectCHalogenBranch(g, cArms[0], sNode, coreFixed, visited) ||
        !collectCHalogenBranch(g, cArms[1], sNode, coreFixed, visited)) {
        return false;
    }
    const QString s1 = unwrapEsterLeadWord(normalizeSubstituentEnclosure(ctx.nameBranch(cArms[0], sNode, {sNode})));
    const QString s2 = unwrapEsterLeadWord(normalizeSubstituentEnclosure(ctx.nameBranch(cArms[1], sNode, {sNode})));
    if (s1.isEmpty() || s2.isEmpty()) return false;

    int cyanoNTerm = -1;
    if (g.nodes[cN].totalH == 0 && g.nodes[cN].neighbors.size() == 2) {
        for (size_t k = 0; k < g.nodes[cN].neighbors.size(); ++k) {
            const int nb = g.nodes[cN].neighbors[k];
            if (nb != nImino && g.nodes[cN].bondOrders[k] == 3 && g.nodes[nb].atomicNumber == 7 &&
                g.nodes[nb].neighbors.size() == 1 && g.nodes[nb].totalH == 0) {
                cyanoNTerm = nb;
            }
        }
    }

    std::vector<PrefixGroup> groups;
    if (s1 == s2) groups.push_back({s1, 2, false});
    else {
        groups.push_back({s1, 1, false});
        groups.push_back({s2, 1, false});
    }

    QString fullName;
    if (cyanoNTerm >= 0) {
        if (visited.size() + 5 != g.nodes.size()) return false;
        groups.push_back({QStringLiteral("oxo"), 1, false});
        const QString inner = formatSortedCenterPrefix(groups) + QStringLiteral("-lambda6-sulfanylidene");
        if (inner.startsWith(QLatin1Char('-'))) return false;
        fullName = encloseForNesting(inner) + QStringLiteral("cyanamide");
    } else {
        if (!collectCHalogenBranch(g, cN, nImino, coreFixed, visited) || visited.size() + 3 != g.nodes.size()) return false;
        const QString nArm = unwrapEsterLeadWord(normalizeSubstituentEnclosure(ctx.nameBranch(cN, nImino, {nImino, sNode})));
        if (nArm.isEmpty()) return false;
        groups.push_back({wrapIfComplex(nArm) + QStringLiteral("imino"), 1, true});
        const QString pfx = formatSortedCenterPrefix(groups);
        if (pfx.isEmpty()) return false;
        fullName = pfx + QStringLiteral("-lambda6-sulfanone");
    }
    if (!hasBalancedDelimiters(fullName)) return false;
    outResult = {true, fullName, QString()};
    return true;
}

bool tryNamePhosphinicHalideOrThioacid(const SpecialtyNamerContext &ctx, IupacResult &outResult) {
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

    int dblChalc = -1, dblZ = 0, xHal = -1;
    std::vector<int> ohNodes, cArms;
    for (size_t k = 0; k < g.nodes[pNode].neighbors.size(); ++k) {
        const int nb = g.nodes[pNode].neighbors[k], ord = g.nodes[pNode].bondOrders[k];
        const GraphNode &nn = g.nodes[nb];
        if (ord == 2 && (nn.atomicNumber == 8 || nn.atomicNumber == 16) && nn.neighbors.size() == 1 &&
            nn.totalH == 0 && dblChalc < 0) {
            dblChalc = nb;
            dblZ = nn.atomicNumber;
        } else if (ord == 1 && isHalogenZ(nn.atomicNumber) && nn.neighbors.size() == 1 && nn.totalH == 0 && xHal < 0) {
            xHal = nb;
        } else if (ord == 1 && nn.atomicNumber == 8 && nn.neighbors.size() == 1 && nn.totalH == 1) {
            ohNodes.push_back(nb);
        } else if (ord == 1 && nn.atomicNumber == 6) {
            cArms.push_back(nb);
        } else {
            return false;
        }
    }
    const bool isPhosHalide = (dblZ == 8 && xHal >= 0 && ohNodes.empty() && cArms.size() == 2);
    const bool isThioAcid = (dblZ == 16 && xHal < 0 &&
                             ((cArms.size() == 1 && ohNodes.size() == 2) || (cArms.size() == 2 && ohNodes.size() == 1)));
    if (!isPhosHalide && !isThioAcid) return false;

    std::set<int> fixed = {pNode, dblChalc};
    if (xHal >= 0) fixed.insert(xHal);
    for (int on : ohNodes) fixed.insert(on);
    std::set<int> visited;
    std::vector<QString> armNames;
    for (int ca : cArms) {
        if (!collectCHalogenBranch(g, ca, pNode, fixed, visited)) return false;
        const QString nm = unwrapEsterLeadWord(normalizeSubstituentEnclosure(ctx.nameBranch(ca, pNode, {pNode})));
        if (nm.isEmpty()) return false;
        armNames.push_back(nm);
    }
    const size_t coreCount = isPhosHalide ? 3 : (2 + ohNodes.size());
    if (visited.size() + coreCount != g.nodes.size()) return false;

    std::vector<PrefixGroup> groups;
    if (armNames.size() == 2 && armNames[0] == armNames[1]) {
        groups.push_back({armNames[0], 2, false});
    } else {
        for (const QString &an : armNames) groups.push_back({an, 1, false});
    }
    const QString prefix = formatSortedCenterPrefix(groups);
    const QString tail = isPhosHalide
                             ? (QStringLiteral("phosphinic ") + halogenWordForZ(g.nodes[xHal].atomicNumber))
                             : (cArms.size() == 1 ? QStringLiteral("phosphonothioic acid")
                                                  : QStringLiteral("phosphinothioic acid"));
    const QString fullName = prefix + tail;
    if (prefix.isEmpty() || !hasBalancedDelimiters(fullName)) return false;
    outResult = {true, fullName, QString()};
    return true;
}

bool tryNameOximeEther(const SpecialtyNamerContext &ctx, IupacResult &outResult) {
    if (ctx.mol < 0 || iupacMolHasStereoOrCisTrans(ctx.mol) || !isCleanNeutralMolNoAtomStereo(ctx.mol)) return false;
    const Graph &g = ctx.g;
    int nImine = -1, oEther = -1, cImine = -1, cAlk = -1;
    for (size_t i = 0; i < g.nodes.size(); ++i) {
        const GraphNode &nn = g.nodes[i];
        if (nn.atomicNumber != 7 || nn.totalH != 0 || nn.neighbors.size() != 2 ||
            nodeInRings(static_cast<int>(i), ctx.localRings)) {
            continue;
        }
        int cCand = -1, oCand = -1;
        for (size_t k = 0; k < nn.neighbors.size(); ++k) {
            const int nb = nn.neighbors[k], ord = nn.bondOrders[k];
            if (ord == 2 && g.nodes[nb].atomicNumber == 6 && cCand < 0) cCand = nb;
            else if (ord == 1 && g.nodes[nb].atomicNumber == 8 && g.nodes[nb].totalH == 0 &&
                     g.nodes[nb].neighbors.size() == 2 && !nodeInRings(nb, ctx.localRings) && oCand < 0) {
                oCand = nb;
            }
        }
        if (cCand >= 0 && oCand >= 0) {
            if (nImine >= 0) return false;
            nImine = static_cast<int>(i);
            cImine = cCand;
            oEther = oCand;
            const GraphNode &on = g.nodes[oEther];
            if (on.bondOrders[0] != 1 || on.bondOrders[1] != 1) return false;
            cAlk = (on.neighbors[0] == nImine) ? on.neighbors[1] : on.neighbors[0];
        }
    }
    if (nImine < 0 || !isValidIdx(g, cAlk) || g.nodes[cAlk].atomicNumber != 6) return false;

    const GraphNode &cn = g.nodes[cImine];
    std::vector<int> cArms;
    for (size_t k = 0; k < cn.neighbors.size(); ++k) {
        const int nb = cn.neighbors[k];
        if (nb == nImine) continue;
        if (cn.bondOrders[k] != 1 || g.nodes[nb].atomicNumber != 6) return false;
        cArms.push_back(nb);
    }
    if (1 + static_cast<int>(cArms.size()) + cn.totalH != 3) return false;

    const std::set<int> fixed = {nImine, oEther, cImine};
    std::set<int> oVisited;
    if (!collectCHalogenBranch(g, cAlk, oEther, fixed, oVisited)) return false;
    const QString alkoxyName = unwrapEsterLeadWord(normalizeSubstituentEnclosure(
        ctx.nameBranch(oEther, nImine, {nImine, cImine})));
    if (alkoxyName.isEmpty()) return false;

    bool allArmsInRings = !cArms.empty() && !nodeInRings(cImine, ctx.localRings);
    for (int ca : cArms) {
        if (!nodeInRings(ca, ctx.localRings)) allArmsInRings = false;
    }

    QString fullName;
    if (allArmsInRings) {
        std::set<int> coreVisited = oVisited;
        std::map<QString, QStringList> locMap;
        for (int ca : cArms) {
            if (!collectCHalogenBranch(g, ca, cImine, fixed, coreVisited)) return false;
            const QString cnName = unwrapEsterLeadWord(normalizeSubstituentEnclosure(
                ctx.nameBranch(ca, cImine, {cImine, nImine})));
            if (cnName.isEmpty()) return false;
            locMap[cnName].append(QStringLiteral("1"));
        }
        if (3 + coreVisited.size() != g.nodes.size()) return false;
        locMap[alkoxyName].append(QStringLiteral("N"));
        std::vector<std::pair<QString, QStringList>> entries(locMap.begin(), locMap.end());
        std::sort(entries.begin(), entries.end(), [](const auto &a, const auto &b) {
            return alphaSubLess(a.first, b.first);
        });
        QStringList parts;
        for (const auto &kv : entries) {
            const QString tok = formatMultipliedSub(static_cast<int>(kv.second.size()), kv.first);
            if (tok.isEmpty()) return false;
            parts.append(kv.second.join(',') + QLatin1Char('-') + tok);
        }
        fullName = parts.join('-') + QStringLiteral("methanimine");
    } else {
        std::set<int> forbid = oVisited;
        forbid.insert(nImine);
        forbid.insert(oEther);
        std::set<int> coreVisited;
        if (!collectCHalogenBranch(g, cImine, nImine, forbid, coreVisited) ||
            2 + oVisited.size() + coreVisited.size() != g.nodes.size()) {
            return false;
        }
        std::vector<int> remIndigo = {g.nodes[oEther].indigoIdx};
        for (int vi : oVisited) remIndigo.push_back(g.nodes[vi].indigoIdx);
        for (int ri : remIndigo) if (ri < 0) return false;
        std::sort(remIndigo.begin(), remIndigo.end());
        const int probe = indigoClone(ctx.mol);
        if (probe < 0) return false;
        if (indigoRemoveAtoms(probe, static_cast<int>(remIndigo.size()), remIndigo.data()) < 0) {
            indigoFree(probe);
            return false;
        }
        indigoAromatize(probe);
        const IupacResult baseRes = IupacNamer::generateName(probe);
        indigoFree(probe);
        if (!baseRes.success || !baseRes.name.endsWith(QStringLiteral("imine")) ||
            baseRes.name.endsWith(QStringLiteral("diimine"))) {
            return false;
        }
        static const QString kImineTailRegex = QStringLiteral(
            "((?:cyclo(?:prop|but|pent|hex|hept|oct|non|dec|undec|dodec)(?:an|a-\\d[\\d,]*-(?:di|tri|tetra)?(?:en|yn)|-\\d+-(?:en|yn)|en|yn)e?|"
            "benzene|naphthalene|anthracene|phenanthrene|indene|fluorene|pyrene|azulene|adamantane|"
            "(?:(?:bi|tri|tetra)?cyclo\\[[^\\]]+\\]|(?:di|tri)?spiro\\[[^\\]]+\\])?"
            "(?:meth|eth|prop|but|pent|hex|hept|oct|non|dec|undec|dodec|tridec|tetradec|pentadec|hexadec|heptadec|octadec|nonadec|icos)"
            "(?:an|a-\\d[\\d,]*-(?:di|tri|tetra)?(?:en|yn)|-\\d+-(?:en|yn)|en|yn)e?)"
            "(?:-\\d+-)?imine)$");
        fullName = mergeImidicNSubBeforeTail(baseRes.name, alkoxyName, kImineTailRegex);
    }
    if (fullName.isEmpty() || !hasBalancedDelimiters(fullName)) return false;
    outResult = {true, fullName, QString()};
    return true;
}

} // namespace

bool tryNameThiocarbamateSulfoximinePhosphothioOxime(const SpecialtyNamerContext &ctx, IupacResult &outResult) {
    if (tryNameSThiocarbamateOrOSCarbonothioate(ctx, outResult)) return true;
    if (tryNameNSubSulfoximine(ctx, outResult)) return true;
    if (tryNamePhosphinicHalideOrThioacid(ctx, outResult)) return true;
    if (tryNameOximeEther(ctx, outResult)) return true;
    return false;
}

} // namespace specialty_internal
