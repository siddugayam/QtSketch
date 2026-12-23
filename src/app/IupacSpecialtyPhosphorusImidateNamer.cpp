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

bool collectGeneralCore(const Graph &g,
                        int startNode,
                        int attachNode,
                        const std::set<int> &forbiddenSet,
                        std::set<int> &outVisited) {
    if (!isValidIdx(g, startNode) || g.nodes[startNode].atomicNumber != 6) return false;
    if (forbiddenSet.count(startNode) || outVisited.count(startNode)) return false;
    std::set<int> local = {startNode};
    std::vector<int> q = {startNode};
    for (size_t qi = 0; qi < q.size(); ++qi) {
        const int u = q[qi];
        for (int v : g.nodes[u].neighbors) {
            if (!isValidIdx(g, v) || g.nodes[v].atomicNumber <= 1) continue;
            if (u == startNode && v == attachNode) continue;
            if (forbiddenSet.count(v) || outVisited.count(v)) return false;
            if (local.insert(v).second) q.push_back(v);
        }
    }
    outVisited.insert(local.begin(), local.end());
    return true;
}

bool isCleanNeutralPnictogenMol(int mol, int eIndigoIdx) {
    const int eH = indigoGetAtom(mol, eIndigoIdx);
    if (eH < 0) return false;
    const int st = indigoStereocenterType(eH);
    indigoFree(eH);
    if (st != 0) return false;
    const int aIt = indigoIterateAtoms(mol);
    if (aIt < 0) return false;
    bool ok = true;
    int ah = 0;
    while ((ah = indigoNext(aIt)) > 0) {
        int rad = 0, chg = 0;
        if ((indigoGetRadicalElectrons(ah, &rad) == 1 && rad > 0) ||
            indigoIsotope(ah) > 0 || (indigoGetCharge(ah, &chg) == 1 && chg != 0)) {
            ok = false;
        }
        indigoFree(ah);
        if (!ok) break;
    }
    if (ah < 0) ok = false;
    indigoFree(aIt);
    return ok;
}

bool tryNamePnictogenChalcogenide(const SpecialtyNamerContext &ctx, int eNode, IupacResult &outResult) {
    const Graph &g = ctx.g;
    if (ctx.mol < 0 || !isCleanNeutralPnictogenMol(ctx.mol, g.nodes[eNode].indigoIdx)) return false;
    int chalcNode = -1;
    std::vector<int> cArms;
    for (size_t k = 0; k < g.nodes[eNode].neighbors.size(); ++k) {
        const int nb = g.nodes[eNode].neighbors[k], ord = g.nodes[eNode].bondOrders[k];
        const GraphNode &nn = g.nodes[nb];
        const int nz = nn.atomicNumber;
        if (ord == 2 && (nz == 8 || nz == 16 || nz == 34) && nn.neighbors.size() == 1 && nn.totalH == 0 && chalcNode < 0) {
            chalcNode = nb;
        } else if (ord == 1 && nz == 6) {
            cArms.push_back(nb);
        } else {
            return false;
        }
    }
    if (chalcNode < 0 || cArms.size() != 3) return false;

    const std::set<int> fixed = {eNode, chalcNode};
    std::set<int> visited;
    std::map<QString, int> subCounts;
    for (int ca : cArms) {
        if (!collectCHalogenBranch(g, ca, eNode, fixed, visited)) return false;
        const QString nm = unwrapEsterLeadWord(normalizeSubstituentEnclosure(ctx.nameBranch(ca, eNode, {eNode})));
        if (nm.isEmpty()) return false;
        subCounts[nm]++;
    }
    if (visited.size() + 2 != g.nodes.size()) return false;

    std::vector<std::pair<QString, int>> sorted(subCounts.begin(), subCounts.end());
    std::sort(sorted.begin(), sorted.end(), [](const auto &a, const auto &b) {
        return alphaSubLess(a.first, b.first);
    });
    QString prefix;
    for (size_t i = 0; i < sorted.size(); ++i) {
        const QString &nm = sorted[i].first;
        const int cnt = sorted[i].second;
        const QString tok = (cnt > 1) ? formatMultipliedSub(cnt, nm)
                                      : ((i == 0) ? wrapIfComplex(nm) : encloseForNesting(nm));
        if (tok.isEmpty()) return false;
        prefix += tok;
    }
    const int xz = g.nodes[chalcNode].atomicNumber;
    const QString pRoot = (g.nodes[eNode].atomicNumber == 15) ? QStringLiteral("phosphane ") : QStringLiteral("arsane ");
    const QString cWord = (xz == 8) ? QStringLiteral("oxide")
                                    : (xz == 16 ? QStringLiteral("sulfide") : QStringLiteral("selenide"));
    const QString fullName = prefix + pRoot + cWord;
    if (prefix.isEmpty() || !hasBalancedDelimiters(fullName)) return false;
    outResult = {true, fullName, QString()};
    return true;
}

bool tryNamePhosphinateOrPhosphorothioate(const SpecialtyNamerContext &ctx, int pNode, IupacResult &outResult) {
    const Graph &g = ctx.g;
    if (ctx.mol < 0 || !isCleanNeutralPnictogenMol(ctx.mol, g.nodes[pNode].indigoIdx)) return false;
    int chalcNode = -1, chalcZ = 0;
    std::vector<int> cArms;
    std::vector<std::pair<int, int>> oArms;
    for (size_t k = 0; k < g.nodes[pNode].neighbors.size(); ++k) {
        const int nb = g.nodes[pNode].neighbors[k];
        const int ord = g.nodes[pNode].bondOrders[k];
        const GraphNode &nn = g.nodes[nb];
        if (ord == 2 && (nn.atomicNumber == 8 || nn.atomicNumber == 16) &&
            nn.neighbors.size() == 1 && nn.totalH == 0 && chalcNode < 0) {
            chalcNode = nb;
            chalcZ = nn.atomicNumber;
        } else if (ord == 1 && nn.atomicNumber == 6) {
            cArms.push_back(nb);
        } else if (ord == 1 && nn.atomicNumber == 8 && !nodeInRings(nb, ctx.localRings) && nn.totalH == 0 &&
                   nn.neighbors.size() == 2 && nn.bondOrders[0] == 1 && nn.bondOrders[1] == 1) {
            const int other = (nn.neighbors[0] == pNode) ? nn.neighbors[1] : nn.neighbors[0];
            if (g.nodes[other].atomicNumber != 6) return false;
            oArms.push_back({nb, other});
        } else {
            return false;
        }
    }
    const bool isPhosphinate = (chalcZ == 8 && cArms.size() == 2 && oArms.size() == 1);
    const bool isPhosphorothioate = (chalcZ == 16 && cArms.empty() && oArms.size() == 3);
    if (!isPhosphinate && !isPhosphorothioate) return false;

    std::set<int> fixed = {pNode, chalcNode};
    for (const auto &oa : oArms) fixed.insert(oa.first);
    std::set<int> visited;
    for (int ca : cArms) {
        if (!collectCHalogenBranch(g, ca, pNode, fixed, visited)) return false;
    }
    for (const auto &oa : oArms) {
        if (!collectCHalogenBranch(g, oa.second, oa.first, fixed, visited)) return false;
    }
    if (visited.size() + 2 + oArms.size() != g.nodes.size()) return false;

    QString fullName;
    if (isPhosphinate) {
        const QString p1 = normalizeSubstituentEnclosure(ctx.nameBranch(cArms[0], pNode, {pNode}));
        const QString p2 = normalizeSubstituentEnclosure(ctx.nameBranch(cArms[1], pNode, {pNode}));
        const QString eWord = unwrapEsterLeadWord(ctx.nameBranch(oArms[0].second, oArms[0].first, {oArms[0].first, pNode}));
        if (p1.isEmpty() || p2.isEmpty() || eWord.isEmpty()) return false;
        QString pPrefix;
        if (p1 == p2) {
            pPrefix = formatMultipliedSub(2, p1);
        } else {
            QString a = p1, b = p2;
            if (alphaSubLess(b, a)) std::swap(a, b);
            pPrefix = wrapIfComplex(a) + encloseForNesting(b);
        }
        fullName = eWord + QLatin1Char(' ') + pPrefix + QStringLiteral("phosphinate");
    } else {
        std::map<QString, int> oCounts;
        for (const auto &oa : oArms) {
            const QString w = unwrapEsterLeadWord(ctx.nameBranch(oa.second, oa.first, {oa.first, pNode}));
            if (w.isEmpty()) return false;
            oCounts[w]++;
        }
        std::vector<std::pair<QString, int>> sorted(oCounts.begin(), oCounts.end());
        std::sort(sorted.begin(), sorted.end(), [](const auto &a, const auto &b) {
            return alphaSubLess(a.first, b.first);
        });
        QStringList oWords;
        for (const auto &kv : sorted) {
            const QString locs = (kv.second == 1) ? QStringLiteral("O")
                                                  : ((kv.second == 2) ? QStringLiteral("O,O") : QStringLiteral("O,O,O"));
            const QString subTok = formatMultipliedSub(kv.second, kv.first);
            if (subTok.isEmpty()) return false;
            oWords.append(locs + QLatin1Char('-') + subTok);
        }
        fullName = oWords.join(' ') + QStringLiteral(" phosphorothioate");
    }
    if (!hasBalancedDelimiters(fullName)) return false;
    outResult = {true, fullName, QString()};
    return true;
}

QString formatImidateParentStem(const SpecialtyNamerContext &ctx,
                                int cImid,
                                const std::vector<int> &removeNodes,
                                const QString &nSubName) {
    if (ctx.mol < 0) return QString();
    std::vector<int> remIndigo;
    for (int gi : removeNodes) {
        const int ind = ctx.g.nodes[gi].indigoIdx;
        if (ind < 0) return QString();
        remIndigo.push_back(ind);
    }
    const int probe = indigoClone(ctx.mol);
    if (probe < 0) return QString();
    const int cHandle = indigoGetAtom(probe, ctx.g.nodes[cImid].indigoIdx);
    if (cHandle < 0) { indigoFree(probe); return QString(); }
    if (!remIndigo.empty() && !specRemoveAtomsWithExplicitH(probe, remIndigo)) {
        indigoFree(cHandle);
        indigoFree(probe);
        return QString();
    }
    const int newO = indigoAddAtom(probe, "O");
    const int newN = (newO >= 0) ? indigoAddAtom(probe, "N") : -1;
    int bO = -1, bN = -1;
    if (newO >= 0 && newN >= 0) {
        bO = indigoAddBond(cHandle, newO, 2);
        if (bO >= 0) {
            indigoFree(bO);
            bN = indigoAddBond(cHandle, newN, 1);
            if (bN >= 0) indigoFree(bN);
        }
    }
    if (newO >= 0) indigoFree(newO);
    if (newN >= 0) indigoFree(newN);
    indigoFree(cHandle);
    if (bO < 0 || bN < 0) { indigoFree(probe); return QString(); }
    indigoAromatize(probe);
    const IupacResult baseRes = IupacNamer::generateName(probe);
    indigoFree(probe);
    if (!baseRes.success) return QString();

    QString baseStem;
    if (baseRes.name.endsWith(QStringLiteral("carboxamide")) &&
        !baseRes.name.endsWith(QStringLiteral("dicarboxamide"))) {
        baseStem = baseRes.name.left(baseRes.name.length() - 11) + QStringLiteral("carboximidate");
    } else if (baseRes.name.endsWith(QStringLiteral("amide")) &&
               !baseRes.name.endsWith(QStringLiteral("diamide")) &&
               !baseRes.name.endsWith(QStringLiteral("sulfonamide")) &&
               !baseRes.name.endsWith(QStringLiteral("sulfinamide")) &&
               !baseRes.name.endsWith(QStringLiteral("thioamide")) &&
               !baseRes.name.endsWith(QStringLiteral("cyanamide"))) {
        baseStem = baseRes.name.left(baseRes.name.length() - 5) + QStringLiteral("imidate");
    } else {
        return QString();
    }
    static const QString kImidateTailRegex = QStringLiteral(
        "((?:cyclo(?:prop|but|pent|hex|hept|oct|non|dec|undec|dodec)(?:an|a-\\d[\\d,]*-(?:di|tri|tetra)?(?:en|yn)|-\\d+-(?:en|yn)|en|yn)e?|"
        "benzene|naphthalene|anthracene|phenanthrene|indene|fluorene|pyrene|azulene|adamantane|"
        "pyridine|pyrimidine|pyrazine|pyridazine|thiophene|furan|1H-pyrrole|pyrrole|1H-pyrazole|1H-imidazole|"
        "1,3-thiazole|1,3-oxazole|1,2-oxazole|1,2-thiazole|quinoline|isoquinoline|1H-indole|indole|1-benzothiophene|1-benzofuran|"
        "(?:(?:\\d+(?:,\\d+)*-(?:di|tri|tetra)?(?:oxa|thia|aza|arsa|phospha|sila)-?)*(?:(?:bi|tri|tetra)?cyclo\\[[^\\]]+\\]|(?:di|tri)?spiro\\[[^\\]]+\\]))?"
        "(?:meth|eth|prop|but|pent|hex|hept|oct|non|dec|undec|dodec|tridec|tetradec|pentadec|hexadec|heptadec|octadec|nonadec|icos)"
        "(?:an|a-\\d[\\d,]*-(?:di|tri|tetra)?(?:en|yn)|-\\d+-(?:en|yn)|en|yn)e?)"
        "(?:-\\d+-)?(?:carbox)?imidate)$");
    return mergeImidicNSubBeforeTail(baseStem, nSubName, kImidateTailRegex);
}

bool tryNameCarboximidateEster(const SpecialtyNamerContext &ctx, IupacResult &outResult) {
    const Graph &g = ctx.g;
    int cImid = -1, nImino = -1, oEster = -1, cEster = -1, cCore = -1;
    for (size_t i = 0; i < g.nodes.size(); ++i) {
        const GraphNode &cn = g.nodes[i];
        if (cn.atomicNumber != 6 || nodeInRings(static_cast<int>(i), ctx.localRings) ||
            static_cast<int>(cn.neighbors.size()) + cn.totalH != 3) {
            continue;
        }
        int nCand = -1, oCand = -1, oeC = -1, coreCand = -1;
        bool bad = false;
        for (size_t k = 0; k < cn.neighbors.size(); ++k) {
            const int nb = cn.neighbors[k];
            const int ord = cn.bondOrders[k];
            const GraphNode &nn = g.nodes[nb];
            if (ord == 2 && nn.atomicNumber == 7 && !nodeInRings(nb, ctx.localRings) &&
                static_cast<int>(nn.neighbors.size()) + nn.totalH == 2 && nCand < 0) {
                nCand = nb;
            } else if (ord == 1 && nn.atomicNumber == 8 && !nodeInRings(nb, ctx.localRings) && nn.totalH == 0 &&
                       nn.neighbors.size() == 2 && nn.bondOrders[0] == 1 && nn.bondOrders[1] == 1 && oCand < 0) {
                const int other = (nn.neighbors[0] == static_cast<int>(i)) ? nn.neighbors[1] : nn.neighbors[0];
                if (g.nodes[other].atomicNumber != 6) { bad = true; break; }
                oCand = nb;
                oeC = other;
            } else if (ord == 1 && nn.atomicNumber == 6 && coreCand < 0) {
                coreCand = nb;
            } else {
                bad = true;
                break;
            }
        }
        if (!bad && nCand >= 0 && oCand >= 0) {
            if (cImid >= 0) return false;
            cImid = static_cast<int>(i);
            nImino = nCand;
            oEster = oCand;
            cEster = oeC;
            cCore = coreCand;
        }
    }
    if (cImid < 0 || (cCore < 0 && g.nodes[cImid].totalH != 1)) return false;

    int iminoC = -1;
    for (size_t k = 0; k < g.nodes[nImino].neighbors.size(); ++k) {
        const int nb = g.nodes[nImino].neighbors[k];
        if (nb == cImid || g.nodes[nb].atomicNumber <= 1) continue;
        if (g.nodes[nb].atomicNumber != 6 || g.nodes[nImino].bondOrders[k] != 1 || iminoC >= 0) return false;
        iminoC = nb;
    }

    const std::set<int> fixed = {cImid, nImino, oEster};
    std::set<int> armVisited, coreVisited;
    if (iminoC >= 0 && !collectCHalogenBranch(g, iminoC, nImino, fixed, armVisited)) return false;
    if (!collectCHalogenBranch(g, cEster, oEster, fixed, armVisited)) return false;
    if (cCore >= 0 && !collectGeneralCore(g, cCore, cImid, fixed, coreVisited)) return false;
    for (int v : coreVisited) if (armVisited.count(v)) return false;
    if (coreVisited.size() + armVisited.size() + 3 != g.nodes.size()) return false;

    QString nSubName;
    if (iminoC >= 0) {
        nSubName = normalizeSubstituentEnclosure(ctx.nameBranch(iminoC, nImino, {nImino, cImid}));
        if (nSubName.isEmpty()) return false;
    }
    const QString esterWord = unwrapEsterLeadWord(ctx.nameBranch(cEster, oEster, {oEster, cImid}));
    if (esterWord.isEmpty()) return false;

    std::vector<int> remNodes = {nImino, oEster};
    remNodes.insert(remNodes.end(), armVisited.begin(), armVisited.end());
    const QString stem = formatImidateParentStem(ctx, cImid, remNodes, nSubName);
    if (stem.isEmpty()) return false;

    const QString fullName = esterWord + QLatin1Char(' ') + stem;
    if (!hasBalancedDelimiters(fullName)) return false;
    outResult = {true, fullName, QString()};
    return true;
}

} // namespace

bool tryNamePhosphorusOrImidateParent(const SpecialtyNamerContext &ctx, IupacResult &outResult) {
    const Graph &g = ctx.g;
    int eCount = 0, eNode = -1;
    for (size_t i = 0; i < g.nodes.size(); ++i) {
        if (g.nodes[i].atomicNumber == 15 || g.nodes[i].atomicNumber == 33) {
            eCount++;
            eNode = static_cast<int>(i);
        }
    }
    if (eCount == 1 && eNode >= 0 && !nodeInRings(eNode, ctx.localRings) &&
        g.nodes[eNode].totalH == 0 && g.nodes[eNode].neighbors.size() == 4) {
        if (tryNamePnictogenChalcogenide(ctx, eNode, outResult)) return true;
        if (g.nodes[eNode].atomicNumber == 15 && tryNamePhosphinateOrPhosphorothioate(ctx, eNode, outResult)) {
            return true;
        }
    }
    return tryNameCarboximidateEster(ctx, outResult);
}

} // namespace specialty_internal
