#include "IupacOniumSaltNamer.h"
#include "IupacChargedNamer.h"
#include "IupacIsotopeNamer.h"
#include "NameAssembly.h"
#include "indigo.h"
#include <QRegularExpression>
#include <algorithm>
#include <map>
#include <set>
#include <vector>

bool tryNameSpiroQuaternaryCation(int mol,
                                  int nIdxSR,
                                  int nGIdx,
                                  const Graph &locG,
                                  const std::vector<std::set<int>> &locRings,
                                  IupacResult &outRes) {
    std::vector<std::set<int>> candidateSmallRings;
    for (const auto &r : locRings) {
        if (r.count(nGIdx)) candidateSmallRings.push_back(r);
    }
    for (const auto &sr : candidateSmallRings) {
        if (sr.size() < 4 || sr.size() > 6) continue;
        bool smallOk = true;
        std::vector<int> smallNonN;
        for (int rn : sr) {
            if (rn == nGIdx) continue;
            if (locG.nodes[rn].atomicNumber != 6 || locG.nodes[rn].neighbors.size() != 2 || locG.nodes[rn].totalH != 2) {
                smallOk = false;
                break;
            }
            for (const auto &otherR : locRings) {
                if (otherR != sr && otherR.count(rn)) { smallOk = false; break; }
            }
            if (!smallOk) break;
            smallNonN.push_back(rn);
        }
        if (!smallOk || smallNonN.size() != sr.size() - 1) continue;

        int otherRingCount = 0;
        for (const auto &otherR : locRings) {
            if (otherR.count(nGIdx) && otherR != sr) otherRingCount++;
        }
        if (otherRingCount < 1) continue;

        int keptNbrG = -1;
        for (int rn : smallNonN) {
            if (std::find(locG.nodes[nGIdx].neighbors.begin(), locG.nodes[nGIdx].neighbors.end(), rn) !=
                locG.nodes[nGIdx].neighbors.end()) {
                keptNbrG = rn;
                break;
            }
        }
        if (keptNbrG == -1) continue;

        std::set<int> rmSmallSrc;
        for (int rn : smallNonN) {
            if (rn != keptNbrG) rmSmallSrc.insert(locG.nodes[rn].indigoIdx);
        }
        int clSp = indigoClone(mol);
        if (clSp < 0) continue;
        std::map<int, int> srcToCl;
        std::vector<int> rmSmallClone;
        if (!iupacBuildCloneRemovalList(mol, clSp, rmSmallSrc, srcToCl, rmSmallClone) ||
            !srcToCl.count(nIdxSR)) {
            indigoFree(clSp);
            continue;
        }
        const int nCl = indigoGetAtom(clSp, srcToCl.at(nIdxSR));
        if (nCl < 0) { indigoFree(clSp); continue; }
        indigoSetCharge(nCl, 0);
        indigoFree(nCl);
        if (!rmSmallClone.empty() &&
            indigoRemoveAtoms(clSp, static_cast<int>(rmSmallClone.size()), rmSmallClone.data()) < 0) {
            indigoFree(clSp);
            continue;
        }
        compactIndigoMol(clSp);
        IupacResult neutSp;
        if (indigoCountComponents(clSp) == 1) {
            indigoAromatize(clSp);
            neutSp = IupacNamer::generateName(clSp);
        }
        indigoFree(clSp);
        if (!neutSp.success) continue;

        QString smallStem;
        if (sr.size() == 4) smallStem = QStringLiteral("azetidin");
        else if (sr.size() == 5) smallStem = QStringLiteral("pyrrolidin");
        else if (sr.size() == 6) smallStem = QStringLiteral("piperidin");

        static const QRegularExpression reSpAza(QStringLiteral(
            "(?<![0-9,])(\\d+)-methyl-\\1-aza((?:bi|tri)cyclo\\[[^\\]]+\\][a-z]+?an)(-\\d+-yl\\b|e\\b)"));
        auto smIt = reSpAza.globalMatch(neutSp.name);
        if (!smIt.hasNext()) continue;
        const auto sm = smIt.next();
        if (smIt.hasNext()) continue;

        const QString loc = sm.captured(1);
        const QString core = sm.captured(2);
        const QString tail = sm.captured(3);
        const QString comp2 = (tail == QLatin1String("e")) ? (smallStem + QLatin1Char('e')) : smallStem;
        const QString rep = QString("spiro[%1-aza%2e-%1,1'-%3]-%1-ium%4")
                                .arg(loc, core, comp2, (tail == QLatin1String("e")) ? QString() : tail);
        QString res = neutSp.name;
        res.replace(sm.capturedStart(), sm.capturedLength(), rep);
        if (hasBalancedDelimiters(res)) {
            outRes = {true, res, QString()};
            return true;
        }
    }
    return false;
}

namespace {

bool isTerminalCarboxyCarbon(const Graph &g, const std::set<int> &ringAtomSet, int u) {
    if (g.nodes[u].atomicNumber != 6 || ringAtomSet.count(u) ||
        g.nodes[u].totalH != 0 || g.nodes[u].neighbors.size() != 3) {
        return false;
    }
    int dblO = 0, sglOH = 0, sglC = 0;
    for (size_t k = 0; k < g.nodes[u].neighbors.size(); ++k) {
        const int nb = g.nodes[u].neighbors[k];
        const int ord = g.nodes[u].bondOrders[k];
        const GraphNode &nn = g.nodes[nb];
        if (nn.atomicNumber == 8 && ord == 2 && nn.neighbors.size() == 1 && nn.totalH == 0) dblO++;
        else if (nn.atomicNumber == 8 && ord == 1 && nn.neighbors.size() == 1 && nn.totalH >= 1) sglOH++;
        else if (nn.atomicNumber == 6 && ord == 1) sglC++;
        else return false;
    }
    return dblO == 1 && sglOH == 1 && sglC == 1;
}

QString nameCarboxyAlkylBranch(const Graph &locG,
                               const std::set<int> &ringAtomSet,
                               const std::set<int> &bSet,
                               int cAttach,
                               int centerG,
                               int cAcid) {
    if (cAttach == cAcid) return QString();
    int dblO = -1, sglOH = -1, cParent = -1;
    for (size_t k = 0; k < locG.nodes[cAcid].neighbors.size(); ++k) {
        const int nb = locG.nodes[cAcid].neighbors[k];
        const int ord = locG.nodes[cAcid].bondOrders[k];
        const int nz = locG.nodes[nb].atomicNumber;
        if (nz == 8 && ord == 2) dblO = nb;
        else if (nz == 8 && ord == 1) sglOH = nb;
        else if (nz == 6 && ord == 1) cParent = nb;
    }
    if (dblO == -1 || sglOH == -1 || cParent == -1 || !bSet.count(cParent)) return QString();

    std::vector<int> chain;
    int prev = centerG, curr = cAttach;
    while (curr != -1) {
        if (!bSet.count(curr) || locG.nodes[curr].atomicNumber != 6 || ringAtomSet.count(curr)) return QString();
        chain.push_back(curr);
        if (chain.size() > 10) return QString();
        int nextC = -1;
        for (size_t k = 0; k < locG.nodes[curr].neighbors.size(); ++k) {
            const int nb = locG.nodes[curr].neighbors[k];
            if (nb == prev) continue;
            if (curr == cParent && nb == cAcid && locG.nodes[curr].bondOrders[k] == 1) continue;
            if (locG.nodes[nb].atomicNumber == 6 && locG.nodes[curr].bondOrders[k] == 1 && nb != cAcid && nextC == -1) {
                nextC = nb;
            } else {
                return QString();
            }
        }
        if (curr == cParent && nextC != -1) return QString();
        prev = curr;
        curr = nextC;
    }
    if (chain.empty() || prev != cParent || bSet.size() != chain.size() + 3) return QString();
    const int chainLen = static_cast<int>(chain.size());
    if (chainLen == 1) return QStringLiteral("(carboxymethyl)");
    const QString root = chainRoot(chainLen);
    return root.isEmpty() ? QString() : QString("(%1-carboxy%2yl)").arg(chainLen).arg(root);
}

QString formatOniumSubPrefix(const std::map<QString, int> &subCounts) {
    std::vector<std::pair<QString, int>> sortedSubs(subCounts.begin(), subCounts.end());
    std::sort(sortedSubs.begin(), sortedSubs.end(), [](const auto &a, const auto &b) {
        const QString ka = alphabetizationKey(a.first).toLower();
        const QString kb = alphabetizationKey(b.first).toLower();
        return (ka != kb) ? (ka < kb) : (a.first < b.first);
    });
    QString prefix;
    for (size_t i = 0; i < sortedSubs.size(); ++i) {
        const QString &nm = sortedSubs[i].first;
        const int cnt = sortedSubs[i].second;
        const bool isComplex = nm.contains('-') || nm.contains('(') || nm.contains('[') || nm.contains('{') ||
                               nm.startsWith(QLatin1String("carboxy"));
        const QString wrapped = isComplex ? iupacEncloseForParenNesting(nm) : nm;
        if (cnt == 1) {
            prefix += (i == 0) ? wrapped : iupacEncloseForParenNesting(nm);
        } else {
            const QString mult = isComplex ? isoMultiPrefix(static_cast<size_t>(cnt)) : multiPrefix(cnt);
            if (mult.isEmpty()) return QString();
            const QString tok = mult + wrapped;
            if (i == 0) {
                prefix += tok;
            } else {
                const bool endsClose = !prefix.isEmpty() && (prefix.back() == ')' || prefix.back() == ']' || prefix.back() == '}');
                prefix += endsClose ? tok : iupacEncloseForParenNesting(tok);
            }
        }
    }
    return prefix;
}

} // namespace

bool tryNameAcyclicPhosphoniumOrSulfonium(int mol, IupacResult &outRes) {
    if (iupacMolHasStereoOrCisTrans(mol)) return false;

    int chgCount = 0, centerH = -1, centerIdx = -1, centerZ = 0;
    bool hasRad = false, hasIso = false;
    const int aIt = indigoIterateAtoms(mol);
    if (aIt >= 0) {
        int ah = 0;
        while ((ah = indigoNext(aIt)) != 0) {
            int rad = 0;
            if (indigoGetRadicalElectrons(ah, &rad) == 1 && rad > 0) hasRad = true;
            if (indigoIsotope(ah) > 0) hasIso = true;
            int chg = 0;
            indigoGetCharge(ah, &chg);
            if (chg != 0 && !isExemptDipolarChargeAtom(ah)) {
                chgCount++;
                const int z = indigoAtomicNumber(ah);
                if (chgCount == 1 && chg == 1 && (z == 15 || z == 16)) {
                    centerH = ah;
                    centerIdx = indigoIndex(ah);
                    centerZ = z;
                    continue;
                }
            }
            indigoFree(ah);
        }
        indigoFree(aIt);
    }
    if (hasRad || hasIso || chgCount != 1 || centerH < 0) {
        if (centerH >= 0) indigoFree(centerH);
        return false;
    }

    const int expectedDeg = (centerZ == 15) ? 4 : 3;
    const QString stem = (centerZ == 15) ? QStringLiteral("phosphanium") : QStringLiteral("sulfanium");
    if (indigoCountImplicitHydrogens(centerH) != 0) { indigoFree(centerH); return false; }

    std::vector<int> cNeighIndigo;
    bool allSingleC = true;
    const int nIt = indigoIterateNeighbors(centerH);
    if (nIt >= 0) {
        int nei = 0;
        while ((nei = indigoNext(nIt)) != 0) {
            const int z = indigoAtomicNumber(nei);
            const int bh = indigoBond(nei);
            const int ord = (bh >= 0) ? indigoBondOrder(bh) : 0;
            if (bh >= 0) indigoFree(bh);
            if (z == 6 && ord == 1) cNeighIndigo.push_back(indigoIndex(nei));
            else allSingleC = false;
            indigoFree(nei);
        }
        indigoFree(nIt);
    }
    indigoFree(centerH);
    if (!allSingleC || static_cast<int>(cNeighIndigo.size()) != expectedDeg) return false;

    Graph locG;
    std::map<int, int> locI2G;
    std::vector<std::set<int>> locRings;
    if (!buildLocalGraphForChargeHandler(mol, locG, locI2G, locRings) || !locI2G.count(centerIdx)) return false;

    const int centerG = locI2G.at(centerIdx);
    std::set<int> ringAtomSet;
    for (const auto &r : locRings) {
        if (r.count(centerG)) return false;
        ringAtomSet.insert(r.begin(), r.end());
    }

    std::vector<std::set<int>> branchComps(static_cast<size_t>(expectedDeg));
    std::set<int> allBranchVisited;
    std::vector<int> cAttachG;
    for (int bi = 0; bi < expectedDeg; ++bi) {
        if (!locI2G.count(cNeighIndigo[static_cast<size_t>(bi)])) return false;
        const int cG = locI2G.at(cNeighIndigo[static_cast<size_t>(bi)]);
        if (allBranchVisited.count(cG)) return false;
        cAttachG.push_back(cG);
        std::vector<int> q = {cG};
        branchComps[static_cast<size_t>(bi)].insert(cG);
        allBranchVisited.insert(cG);
        for (size_t qi = 0; qi < q.size(); ++qi) {
            for (int v : locG.nodes[q[qi]].neighbors) {
                if (v == centerG || locG.nodes[v].atomicNumber <= 1 || branchComps[static_cast<size_t>(bi)].count(v)) continue;
                if (allBranchVisited.count(v)) return false;
                if (branchComps[static_cast<size_t>(bi)].insert(v).second) {
                    allBranchVisited.insert(v);
                    q.push_back(v);
                }
            }
        }
    }
    if (allBranchVisited.size() + 1 != locG.nodes.size()) return false;

    std::map<QString, int> subCounts;
    for (int bi = 0; bi < expectedDeg; ++bi) {
        const std::set<int> &bSet = branchComps[static_cast<size_t>(bi)];
        const int cAttach = cAttachG[static_cast<size_t>(bi)];
        std::vector<int> carboxyCarbons;
        for (int u : bSet) {
            const int uz = locG.nodes[u].atomicNumber;
            if (isTerminalCarboxyCarbon(locG, ringAtomSet, u)) carboxyCarbons.push_back(u);
            else if (uz != 6 && uz != 8 && uz != 9 && uz != 17 && uz != 35 && uz != 53) return false;
        }
        QString branchName;
        if (carboxyCarbons.empty()) {
            for (int u : bSet) {
                const int uz = locG.nodes[u].atomicNumber;
                if (uz != 6 && uz != 9 && uz != 17 && uz != 35 && uz != 53) return false;
            }
            branchName = iupacNameSimpleBranch(locG, cAttach, centerG, locRings, {centerG}, mol);
        } else if (carboxyCarbons.size() == 1) {
            branchName = nameCarboxyAlkylBranch(locG, ringAtomSet, bSet, cAttach, centerG, carboxyCarbons[0]);
        } else {
            return false;
        }
        if (branchName.isEmpty()) return false;
        subCounts[branchName]++;
    }

    const QString prefix = formatOniumSubPrefix(subCounts);
    const QString fullName = prefix + stem;
    if (prefix.isEmpty() || !hasBalancedDelimiters(fullName)) return false;
    outRes = {true, fullName, QString()};
    return true;
}
