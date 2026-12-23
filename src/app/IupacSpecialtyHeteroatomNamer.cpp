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

namespace {

using namespace specialty_internal;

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

bool hasCleanNeutralState(int mol) {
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

QString formatTriOrganylPrefix(const std::map<QString, int> &subCounts) {
    if (subCounts.empty()) return QString();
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
        if (tok.isEmpty()) return QString();
        prefix += tok;
    }
    return prefix;
}

bool collectAcylCoreNoSilicon(const HeteroParentInput &in,
                              int startNode,
                              int attachNode,
                              const std::set<int> &forbiddenSet,
                              std::set<int> &outVisited) {
    const Graph &g = in.g;
    if (!isValidIdx(g, startNode) || g.nodes[startNode].atomicNumber != 6) return false;
    if (forbiddenSet.count(startNode) || outVisited.count(startNode)) return false;
    std::set<int> local = {startNode};
    std::vector<int> q = {startNode};
    for (size_t qi = 0; qi < q.size(); ++qi) {
        const int u = q[qi], uz = g.nodes[u].atomicNumber;
        if (uz == 14) return false;
        if ((uz == 16 || uz == 15 || uz == 34 || uz == 33) && g.nodes[u].neighbors.size() >= 3) return false;
        for (size_t k = 0; k < g.nodes[u].neighbors.size(); ++k) {
            const int v = g.nodes[u].neighbors[k], ord = g.nodes[u].bondOrders[k];
            if (!isValidIdx(g, v) || g.nodes[v].atomicNumber <= 1 || (u == startNode && v == attachNode)) continue;
            if (forbiddenSet.count(v) || outVisited.count(v)) return false;
            const int vz = g.nodes[v].atomicNumber;
            if (uz == 6 && ((ord == 2 && (vz == 8 || vz == 16 || (vz == 7 && !nodeInRings(v, in.localRings)))) ||
                            (ord == 3 && vz == 7))) {
                return false;
            }
            if (local.insert(v).second) q.push_back(v);
        }
    }
    outVisited.insert(local.begin(), local.end());
    return true;
}

QString buildProxyOxoOrAcidName(int mol,
                                const Graph &g,
                                int anchorNode,
                                const std::set<int> &keepSet,
                                int addOxoBondOrder) {
    std::vector<int> remIndigo;
    remIndigo.reserve(g.nodes.size());
    for (size_t i = 0; i < g.nodes.size(); ++i) {
        if (!keepSet.count(static_cast<int>(i))) remIndigo.push_back(g.nodes[i].indigoIdx);
    }
    const int probe = indigoClone(mol);
    if (probe < 0) return QString();
    const int aHandle = indigoGetAtom(probe, g.nodes[anchorNode].indigoIdx);
    if (aHandle < 0) { indigoFree(probe); return QString(); }
    if (!remIndigo.empty() && !specRemoveAtomsWithExplicitH(probe, remIndigo)) {
        indigoFree(aHandle);
        indigoFree(probe);
        return QString();
    }
    const int newO = indigoAddAtom(probe, "O");
    const int bO = (newO >= 0) ? indigoAddBond(aHandle, newO, addOxoBondOrder) : -1;
    if (bO >= 0) indigoFree(bO);
    if (newO >= 0) indigoFree(newO);
    indigoFree(aHandle);
    if (bO < 0) { indigoFree(probe); return QString(); }
    indigoAromatize(probe);
    const IupacResult res = IupacNamer::generateName(probe);
    indigoFree(probe);
    return res.success ? res.name : QString();
}

bool matchAcylHalfForSilyl(const Graph &g,
                           int acylNode,
                           int oEster,
                           std::vector<int> &outOxos,
                           int &outCore) {
    outOxos.clear();
    outCore = -1;
    const GraphNode &an = g.nodes[acylNode];
    const bool isSulf = (an.atomicNumber == 16);
    if (isSulf) {
        if (an.totalH != 0 || an.neighbors.size() != 4) return false;
    } else if (an.atomicNumber != 6 || static_cast<int>(an.neighbors.size()) + an.totalH != 3) {
        return false;
    }
    bool seenBridge = false;
    for (size_t k = 0; k < an.neighbors.size(); ++k) {
        const int nb = an.neighbors[k], ord = an.bondOrders[k];
        if (nb == oEster && ord == 1 && !seenBridge) seenBridge = true;
        else if (isTermOxo(g.nodes[nb], ord)) outOxos.push_back(nb);
        else if (ord == 1 && g.nodes[nb].atomicNumber == 6 && outCore < 0) outCore = nb;
        else return false;
    }
    return seenBridge && (isSulf ? (outOxos.size() == 2 && outCore >= 0)
                                 : (outOxos.size() == 1 && (outCore >= 0 || an.totalH == 1)));
}

QString silylAnionWordFromAcid(const QString &acidName, bool isSulf) {
    if (isSulf) {
        if (!acidName.endsWith(QStringLiteral("sulfonic acid")) ||
            acidName.endsWith(QStringLiteral("disulfonic acid")) ||
            acidName.endsWith(QStringLiteral("trisulfonic acid"))) {
            return QString();
        }
        return acidName.left(acidName.length() - 13) + QStringLiteral("sulfonate");
    }
    if (acidName.contains(QStringLiteral("dioic acid")) || acidName.contains(QStringLiteral("trioic acid")) ||
        acidName.contains(QStringLiteral("dicarboxylic acid")) || acidName.contains(QStringLiteral("tricarboxylic acid"))) {
        return QString();
    }
    if (acidName.endsWith(QStringLiteral("carboxylic acid"))) {
        return acidName.left(acidName.length() - 15) + QStringLiteral("carboxylate");
    }
    if (acidName.endsWith(QStringLiteral("oic acid"))) {
        return acidName.left(acidName.length() - 8) + QStringLiteral("oate");
    }
    return QString();
}

bool matchSingleIsoselenocyanate(const Graph &g,
                                 int seIdx,
                                 const std::vector<std::set<int>> &rings,
                                 int &outSeIndigo) {
    const GraphNode &sn = g.nodes[seIdx];
    if (sn.totalH != 0 || sn.neighbors.size() != 1 || sn.bondOrders[0] != 2 || nodeInRings(seIdx, rings)) return false;
    const int cIso = sn.neighbors[0];
    if (!isValidIdx(g, cIso) || nodeInRings(cIso, rings)) return false;
    const GraphNode &cn = g.nodes[cIso];
    if (cn.atomicNumber != 6 || cn.totalH != 0 || cn.neighbors.size() != 2) return false;
    const int nSide = (cn.neighbors[0] == seIdx) ? 1 : 0;
    if (cn.bondOrders[nSide] != 2) return false;
    const int nIso = cn.neighbors[nSide];
    if (!isValidIdx(g, nIso) || nodeInRings(nIso, rings)) return false;
    const GraphNode &nn = g.nodes[nIso];
    if (nn.atomicNumber != 7 || nn.totalH != 0 || nn.neighbors.size() != 2) return false;
    const int attSide = (nn.neighbors[0] == cIso) ? 1 : 0;
    const int cAtt = nn.neighbors[attSide];
    if (nn.bondOrders[attSide] != 1 || !isValidIdx(g, cAtt) || g.nodes[cAtt].atomicNumber != 6) return false;
    outSeIndigo = sn.indigoIdx;
    return true;
}

bool tryNameIsoselenocyanate(int mol, IupacResult &outResult) {
    if (!hasCleanNeutralState(mol)) return false;
    Graph locG;
    std::map<int, int> locI2G;
    std::vector<std::set<int>> locRings;
    if (!buildLocalGraphForChargeHandler(mol, locG, locI2G, locRings)) return false;

    std::vector<int> seOrigList;
    for (size_t i = 0; i < locG.nodes.size(); ++i) {
        const int idx = static_cast<int>(i);
        const GraphNode &sn = locG.nodes[i];
        if (sn.atomicNumber == 16 && sn.neighbors.size() == 1 && sn.bondOrders[0] == 2) {
            const int cNb = sn.neighbors[0];
            if (isValidIdx(locG, cNb) && locG.nodes[cNb].atomicNumber == 6 && locG.nodes[cNb].neighbors.size() == 2) {
                for (size_t k = 0; k < locG.nodes[cNb].neighbors.size(); ++k) {
                    if (locG.nodes[cNb].bondOrders[k] == 2 && locG.nodes[locG.nodes[cNb].neighbors[k]].atomicNumber == 7) {
                        return false;
                    }
                }
            }
        }
        if (sn.atomicNumber != 34) continue;
        int seIndigo = -1;
        if (!matchSingleIsoselenocyanate(locG, idx, locRings, seIndigo)) return false;
        seOrigList.push_back(seIndigo);
    }
    if (seOrigList.empty()) return false;

    const int work = indigoClone(mol);
    if (work < 0) return false;
    for (int seOrig : seOrigList) {
        const int sh = indigoGetAtom(work, seOrig);
        if (sh < 0) { indigoFree(work); return false; }
        indigoResetAtom(sh, "S");
        indigoFree(sh);
    }
    indigoAromatize(work);
    const IupacResult baseRes = IupacNamer::generateName(work);
    indigoFree(work);
    if (!baseRes.success) return false;
    const QString low = baseRes.name.toLower();
    if (!low.contains(QStringLiteral("isothiocyanat")) ||
        low.contains(QStringLiteral("isothiazol")) || low.contains(QStringLiteral("isothiochrom"))) {
        return false;
    }
    QString fullName = baseRes.name;
    fullName.replace(QStringLiteral("isothiocyanato"), QStringLiteral("isoselenocyanato"));
    fullName.replace(QStringLiteral("isothiocyanate"), QStringLiteral("isoselenocyanate"));
    if (!hasBalancedDelimiters(fullName)) return false;
    outResult = {true, fullName, QString()};
    return true;
}

bool collectKetoneCore(const Graph &g,
                       int cImine,
                       int nG,
                       const std::set<int> &forbidden,
                       std::set<int> &outKetCore) {
    outKetCore = {cImine};
    std::vector<int> q = {cImine};
    for (size_t qi = 0; qi < q.size(); ++qi) {
        const int u = q[qi], uz = g.nodes[u].atomicNumber;
        if (uz != 6 && !isHalogenZ(uz)) return false;
        for (int v : g.nodes[u].neighbors) {
            if (!isValidIdx(g, v) || g.nodes[v].atomicNumber <= 1 || (u == cImine && v == nG)) continue;
            if (forbidden.count(v)) return false;
            if (outKetCore.insert(v).second) q.push_back(v);
        }
    }
    return true;
}

bool tryNameNitrone(int mol, IupacResult &outResult) {
    if (iupacMolHasStereoOrCisTrans(mol)) return false;
    int nPosOrig = -1, oNegOrig = -1;
    const int aIt = indigoIterateAtoms(mol);
    if (aIt < 0) return false;
    bool okScan = true;
    int ah = 0;
    while ((ah = indigoNext(aIt)) != 0) {
        int rad = 0, chg = 0;
        if ((indigoGetRadicalElectrons(ah, &rad) == 1 && rad > 0) || indigoIsotope(ah) > 0) okScan = false;
        if (indigoGetCharge(ah, &chg) == 1 && chg != 0) {
            const int z = indigoAtomicNumber(ah);
            if (z == 7 && chg == 1 && nPosOrig < 0) nPosOrig = indigoIndex(ah);
            else if (z == 8 && chg == -1 && oNegOrig < 0) oNegOrig = indigoIndex(ah);
            else okScan = false;
        }
        indigoFree(ah);
        if (!okScan) break;
    }
    indigoFree(aIt);
    if (!okScan || nPosOrig < 0 || oNegOrig < 0) return false;

    Graph locG;
    std::map<int, int> locI2G;
    std::vector<std::set<int>> locRings;
    if (!buildLocalGraphForChargeHandler(mol, locG, locI2G, locRings) ||
        !locI2G.count(nPosOrig) || !locI2G.count(oNegOrig)) {
        return false;
    }

    const int nG = locI2G.at(nPosOrig), oG = locI2G.at(oNegOrig);
    const GraphNode &on = locG.nodes[oG], &nn = locG.nodes[nG];
    if (on.atomicNumber != 8 || on.totalH != 0 || on.neighbors.size() != 1 ||
        on.neighbors[0] != nG || on.bondOrders[0] != 1) {
        return false;
    }
    if (nn.atomicNumber != 7 || nn.totalH != 0 || nn.neighbors.size() != 3 || nodeInRings(nG, locRings)) return false;

    int cImine = -1, cNSub = -1;
    bool seenO = false;
    for (size_t k = 0; k < nn.neighbors.size(); ++k) {
        const int nb = nn.neighbors[k], ord = nn.bondOrders[k];
        if (nb == oG && ord == 1 && !seenO) seenO = true;
        else if (ord == 2 && locG.nodes[nb].atomicNumber == 6 && cImine < 0) cImine = nb;
        else if (ord == 1 && locG.nodes[nb].atomicNumber == 6 && cNSub < 0) cNSub = nb;
        else return false;
    }
    if (!seenO || cImine < 0 || cNSub < 0) return false;

    const std::set<int> fixed = {nG, oG, cImine};
    std::set<int> nArmVisited;
    if (!collectCHalogenBranch(locG, cNSub, nG, fixed, nArmVisited)) return false;
    const QString nSubName = unwrapEsterLeadWord(normalizeSubstituentEnclosure(
        iupacNameSimpleBranch(locG, cNSub, nG, locRings, {nG, cImine}, mol)));
    if (nSubName.isEmpty()) return false;

    const GraphNode &cn = locG.nodes[cImine];
    std::vector<int> cArms;
    for (size_t k = 0; k < cn.neighbors.size(); ++k) {
        const int nb = cn.neighbors[k];
        if (nb == nG) continue;
        if (cn.bondOrders[k] != 1 || locG.nodes[nb].atomicNumber != 6) return false;
        cArms.push_back(nb);
    }
    if (1 + static_cast<int>(cArms.size()) + cn.totalH != 3 || cArms.empty()) return false;

    bool allArmsInRings = !nodeInRings(cImine, locRings);
    for (int ca : cArms) {
        if (!nodeInRings(ca, locRings)) allArmsInRings = false;
    }

    QString fullName;
    if (allArmsInRings) {
        std::set<int> coreVisited = nArmVisited;
        std::map<QString, QStringList> locMap;
        for (int ca : cArms) {
            if (!collectCHalogenBranch(locG, ca, cImine, fixed, coreVisited)) return false;
            const QString cnName = unwrapEsterLeadWord(normalizeSubstituentEnclosure(
                iupacNameSimpleBranch(locG, ca, cImine, locRings, {cImine, nG}, mol)));
            if (cnName.isEmpty()) return false;
            locMap[cnName].append(QStringLiteral("1"));
        }
        if (3 + coreVisited.size() != locG.nodes.size()) return false;
        locMap[nSubName].append(QStringLiteral("N"));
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
        fullName = parts.join('-') + QStringLiteral("methanimine N-oxide");
    } else if (cn.totalH == 0 && cArms.size() == 2) {
        std::set<int> forbid = nArmVisited;
        forbid.insert({nG, oG});
        std::set<int> ketCore;
        if (!collectKetoneCore(locG, cImine, nG, forbid, ketCore) ||
            2 + nArmVisited.size() + ketCore.size() != locG.nodes.size()) {
            return false;
        }
        const QString ketName = buildProxyOxoOrAcidName(mol, locG, cImine, ketCore, 2);
        if (!ketName.endsWith(QStringLiteral("one")) || ketName.endsWith(QStringLiteral("dione")) ||
            ketName.endsWith(QStringLiteral("trione"))) {
            return false;
        }
        const QString baseImine = ketName.left(ketName.length() - 3) + QStringLiteral("imine");
        static const QString kImineTailRegex = QStringLiteral(
            "((?:cyclo(?:prop|but|pent|hex|hept|oct|non|dec|undec|dodec)(?:an|a-\\d[\\d,]*-(?:di|tri|tetra)?(?:en|yn)|-\\d+-(?:en|yn)|en|yn)e?|"
            "benzene|naphthalene|anthracene|phenanthrene|indene|fluorene|pyrene|azulene|"
            "(?:(?:bi|tri|tetra)?cyclo\\[[^\\]]+\\]|(?:di|tri)?spiro\\[[^\\]]+\\])?"
            "(?:meth|eth|prop|but|pent|hex|hept|oct|non|dec|undec|dodec|tridec|tetradec|pentadec|hexadec|heptadec|octadec|nonadec|icos)"
            "(?:an|a-\\d[\\d,]*-(?:di|tri|tetra)?(?:en|yn)|-\\d+-(?:en|yn)|en|yn)e?)"
            "(?:-\\d+-)?imine)$");
        const QString merged = mergeImidicNSubBeforeTail(baseImine, nSubName, kImineTailRegex);
        if (merged.isEmpty()) return false;
        fullName = merged + QStringLiteral(" N-oxide");
    } else {
        return false;
    }
    if (!hasBalancedDelimiters(fullName)) return false;
    outResult = {true, fullName, QString()};
    return true;
}

} // namespace

bool tryNameSilylEsterFromHetero(const HeteroParentInput &in, IupacResult &outResult) {
    if (in.mol < 0 || !hasCleanNeutralState(in.mol)) return false;
    const Graph &g = in.g;
    int siNode = -1, oEster = -1, acylNode = -1;
    std::vector<int> siArms;
    for (size_t i = 0; i < g.nodes.size(); ++i) {
        const int idx = static_cast<int>(i);
        const GraphNode &sn = g.nodes[i];
        if (sn.atomicNumber != 14 || sn.totalH != 0 || sn.neighbors.size() != 4 || nodeInRings(idx, in.localRings)) {
            continue;
        }
        int oCand = -1, aCand = -1;
        std::vector<int> arms;
        bool bad = false;
        for (size_t k = 0; k < sn.neighbors.size(); ++k) {
            const int nb = sn.neighbors[k];
            const GraphNode &nn = g.nodes[nb];
            if (sn.bondOrders[k] != 1) { bad = true; break; }
            if (nn.atomicNumber == 6) arms.push_back(nb);
            else if (nn.atomicNumber == 8 && nn.totalH == 0 && !nodeInRings(nb, in.localRings) &&
                     nn.neighbors.size() == 2 && nn.bondOrders[0] == 1 && nn.bondOrders[1] == 1 && oCand < 0) {
                oCand = nb;
                aCand = (nn.neighbors[0] == idx) ? nn.neighbors[1] : nn.neighbors[0];
            } else { bad = true; break; }
        }
        if (!bad && oCand >= 0 && arms.size() == 3) {
            if (siNode >= 0) return false;
            siNode = idx; oEster = oCand; acylNode = aCand; siArms = std::move(arms);
        }
    }
    if (siNode < 0 || !isValidIdx(g, acylNode) || nodeInRings(acylNode, in.localRings) ||
        atomHasStereocenter(in.mol, g.nodes[siNode].indigoIdx)) {
        return false;
    }

    std::vector<int> acylOxos;
    int cCore = -1;
    if (!matchAcylHalfForSilyl(g, acylNode, oEster, acylOxos, cCore)) return false;

    std::set<int> fixed = {siNode, oEster, acylNode};
    fixed.insert(acylOxos.begin(), acylOxos.end());
    std::set<int> siVisited, coreVisited;
    std::map<QString, int> subCounts;
    for (int ca : siArms) {
        if (!collectCHalogenBranch(g, ca, siNode, fixed, siVisited)) return false;
        const QString nm = unwrapEsterLeadWord(normalizeSubstituentEnclosure(
            iupacNameSimpleBranch(g, ca, siNode, in.localRings, {siNode, oEster}, in.mol)));
        if (nm.isEmpty()) return false;
        subCounts[nm]++;
    }
    std::set<int> forbidCore = fixed;
    forbidCore.insert(siVisited.begin(), siVisited.end());
    if (cCore >= 0 && !collectAcylCoreNoSilicon(in, cCore, acylNode, forbidCore, coreVisited)) return false;
    if (fixed.size() + siVisited.size() + coreVisited.size() != g.nodes.size()) return false;

    std::set<int> keepSet = coreVisited;
    keepSet.insert(acylNode);
    keepSet.insert(acylOxos.begin(), acylOxos.end());
    const QString anionWord = silylAnionWordFromAcid(
        buildProxyOxoOrAcidName(in.mol, g, acylNode, keepSet, 1), g.nodes[acylNode].atomicNumber == 16);
    const QString triPrefix = formatTriOrganylPrefix(subCounts);
    const QString fullName = triPrefix + QStringLiteral("silyl ") + anionWord;
    if (anionWord.isEmpty() || triPrefix.isEmpty() || !hasBalancedDelimiters(fullName)) return false;
    outResult = {true, fullName, QString()};
    return true;
}

bool tryNameIsoselenocyanateOrNitrone(int mol, IupacResult &outResult) {
    if (mol < 0) return false;
    if (tryNameIsoselenocyanate(mol, outResult)) return true;
    if (tryNameNitrone(mol, outResult)) return true;
    return false;
}
