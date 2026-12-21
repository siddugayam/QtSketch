#include "IupacSpecialtyInternal.h"
#include "BondStereoPerception.h"
#include "IupacChargedNamer.h"
#include "IupacIsotopeNamer.h"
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

bool isQuadSingleSi(const Graph &g, int siIdx, const std::vector<std::set<int>> &rings) {
    if (!isValidIdx(g, siIdx) || nodeInRings(siIdx, rings)) return false;
    const GraphNode &si = g.nodes[siIdx];
    if (si.atomicNumber != 14 || si.totalH != 0 || si.neighbors.size() != 4) return false;
    return std::all_of(si.bondOrders.begin(), si.bondOrders.end(), [](int ord) { return ord == 1; });
}

bool collectSiCarbonArms(const Graph &g,
                         int siIdx,
                         const std::set<int> &fixed,
                         std::set<int> &visited,
                         std::vector<int> &outCarbonRoots) {
    outCarbonRoots.clear();
    for (int nb : g.nodes[siIdx].neighbors) {
        if (fixed.count(nb)) continue;
        if (g.nodes[nb].atomicNumber != 6) return false;
        if (!collectCHalogenBranch(g, nb, siIdx, fixed, visited)) return false;
        outCarbonRoots.push_back(nb);
    }
    return outCarbonRoots.size() == 3;
}

bool nameArmList(const HeteroParentInput &in,
                 const std::vector<int> &armRoots,
                 int parentNode,
                 const std::set<int> &forbidden,
                 std::vector<QString> &outNames) {
    outNames.clear();
    for (int root : armRoots) {
        const QString nm = normalizeSubstituentEnclosure(
            iupacNameSimpleBranch(in.g, root, parentNode, in.localRings, forbidden, in.mol));
        if (nm.isEmpty()) return false;
        outNames.push_back(nm);
    }
    return true;
}

struct OrientedCandidate {
    std::vector<std::vector<int>> groupLocs;
    QString fullName;
};

OrientedCandidate buildOrientedCandidate(const std::vector<QString> &armsA,
                                         const std::vector<QString> &armsB,
                                         int locA,
                                         int locB,
                                         const QString &stem) {
    std::map<QString, std::vector<int>> subToLocs;
    for (const QString &nm : armsA) subToLocs[nm].push_back(locA);
    for (const QString &nm : armsB) subToLocs[nm].push_back(locB);

    std::vector<std::pair<QString, std::vector<int>>> entries(subToLocs.begin(), subToLocs.end());
    std::sort(entries.begin(), entries.end(), [](const auto &a, const auto &b) {
        return alphaSubLess(a.first, b.first);
    });

    OrientedCandidate cand;
    QStringList parts;
    for (auto &kv : entries) {
        std::sort(kv.second.begin(), kv.second.end());
        cand.groupLocs.push_back(kv.second);
        QStringList locStrs;
        for (int loc : kv.second) locStrs.append(QString::number(loc));
        const QString multSub = formatMultipliedSub(static_cast<int>(kv.second.size()), kv.first);
        if (multSub.isEmpty()) return {};
        parts.append(locStrs.join(',') + QLatin1Char('-') + multSub);
    }
    cand.fullName = parts.join('-') + stem;
    return cand;
}

QString formatOrientedDinuclearSilicon(const std::vector<QString> &armsA,
                                       const std::vector<QString> &armsB,
                                       int secondLoc,
                                       const QString &stem) {
    const OrientedCandidate c1 = buildOrientedCandidate(armsA, armsB, 1, secondLoc, stem);
    const OrientedCandidate c2 = buildOrientedCandidate(armsA, armsB, secondLoc, 1, stem);
    if (c1.fullName.isEmpty() || c2.fullName.isEmpty()) return QString();
    if (c1.groupLocs != c2.groupLocs) {
        return (c1.groupLocs < c2.groupLocs) ? c1.fullName : c2.fullName;
    }
    return (c1.fullName <= c2.fullName) ? c1.fullName : c2.fullName;
}

QString formatSilanamine(const std::vector<QString> &siArms, const std::vector<QString> &nArms) {
    std::map<QString, QStringList> subToLocs;
    for (const QString &nm : nArms) subToLocs[nm].append(QStringLiteral("N"));
    for (const QString &nm : siArms) subToLocs[nm].append(QStringLiteral("1"));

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
    return parts.join('-') + QStringLiteral("silanamine");
}

QString formatSilylSubstituent(const std::vector<QString> &arms) {
    std::map<QString, int> subCounts;
    for (const QString &nm : arms) subCounts[nm]++;
    std::vector<std::pair<QString, int>> sorted(subCounts.begin(), subCounts.end());
    std::sort(sorted.begin(), sorted.end(), [](const auto &a, const auto &b) {
        return alphaSubLess(a.first, b.first);
    });
    QString prefix;
    for (size_t i = 0; i < sorted.size(); ++i) {
        const QString tok = formatMultipliedSub(sorted[i].second, sorted[i].first);
        if (tok.isEmpty()) return QString();
        prefix += tok;
    }
    return prefix.isEmpty() ? QString() : encloseForNesting(prefix + QStringLiteral("silyl"));
}

bool tryNameMonoSilanamine(const HeteroParentInput &in, int siNode, IupacResult &outResult) {
    const Graph &g = in.g;
    int nNode = -1;
    for (int nb : g.nodes[siNode].neighbors) {
        const GraphNode &nn = g.nodes[nb];
        if (nn.atomicNumber == 7 && !nodeInRings(nb, in.localRings) &&
            static_cast<int>(nn.neighbors.size()) + nn.totalH == 3 && nNode < 0) {
            nNode = nb;
        }
    }
    if (nNode < 0) return false;

    std::vector<int> siRoots, nRoots;
    const std::set<int> fixed = {siNode, nNode};
    std::set<int> visited;
    if (!collectSiCarbonArms(g, siNode, fixed, visited, siRoots)) return false;

    for (size_t k = 0; k < g.nodes[nNode].neighbors.size(); ++k) {
        const int nb = g.nodes[nNode].neighbors[k];
        if (nb == siNode || g.nodes[nb].atomicNumber <= 1) continue;
        if (g.nodes[nNode].bondOrders[k] != 1 || !collectCHalogenBranch(g, nb, nNode, fixed, visited)) return false;
        nRoots.push_back(nb);
    }
    if (nRoots.size() > 2 || visited.size() + 2 != g.nodes.size()) return false;

    std::vector<QString> siNames, nNames;
    if (!nameArmList(in, siRoots, siNode, {siNode, nNode}, siNames)) return false;
    if (!nameArmList(in, nRoots, nNode, {nNode, siNode}, nNames)) return false;

    const QString fullName = formatSilanamine(siNames, nNames);
    if (fullName.isEmpty() || !hasBalancedDelimiters(fullName)) return false;
    outResult = {true, fullName, QString()};
    return true;
}

bool tryNameMonoSilaneChalcogenol(const HeteroParentInput &in, int siNode, IupacResult &outResult) {
    const Graph &g = in.g;
    int chNode = -1;
    for (int nb : g.nodes[siNode].neighbors) {
        const GraphNode &nn = g.nodes[nb];
        if ((nn.atomicNumber == 16 || nn.atomicNumber == 34 || nn.atomicNumber == 52) && !nodeInRings(nb, in.localRings) &&
            nn.totalH == 1 && nn.neighbors.size() == 1) {
            if (chNode >= 0) return false;
            chNode = nb;
        }
    }
    if (chNode < 0) return false;
    std::vector<int> siRoots;
    std::set<int> visited;
    if (!collectSiCarbonArms(g, siNode, {siNode, chNode}, visited, siRoots)) return false;
    if (visited.size() + 2 != g.nodes.size()) return false;
    std::vector<QString> siNames;
    if (!nameArmList(in, siRoots, siNode, {siNode, chNode}, siNames)) return false;
    if (siNames.size() != 3 || (siNames[0] != siNames[1] && siNames[0] != siNames[2] && siNames[1] != siNames[2])) return false;
    std::map<QString, int> subCounts;
    for (const QString &nm : siNames) subCounts[nm]++;
    const int chZ = g.nodes[chNode].atomicNumber;
    const QString stem = (chZ == 16) ? QStringLiteral("silanethiol")
                       : (chZ == 34) ? QStringLiteral("silaneselenol") : QStringLiteral("silanetellurol");
    const QString prefix = iupacFormatMononuclearPrefix(subCounts);
    if (prefix.isEmpty() || !hasBalancedDelimiters(prefix + stem)) return false;
    outResult = {true, prefix + stem, QString()};
    return true;
}

bool tryNameDinuclearSilicon(const HeteroParentInput &in, int si0, int si1, IupacResult &outResult) {
    const Graph &g = in.g;
    int bridgeNode = -1;
    bool directSiSi = false;
    for (int nb : g.nodes[si0].neighbors) {
        if (nb == si1) directSiSi = true;
        else if (!nodeInRings(nb, in.localRings)) {
            const GraphNode &bn = g.nodes[nb];
            const bool isBridgeO = (bn.atomicNumber == 8 && bn.totalH == 0 && bn.neighbors.size() == 2);
            const bool isBridgeS = ((bn.atomicNumber == 16 || bn.atomicNumber == 34 || bn.atomicNumber == 52) &&
                                    bn.totalH == 0 && bn.neighbors.size() == 2 &&
                                    bn.bondOrders[0] == 1 && bn.bondOrders[1] == 1);
            const bool isBridgeN = (bn.atomicNumber == 7 && static_cast<int>(bn.neighbors.size()) + bn.totalH == 3);
            if ((isBridgeO || isBridgeS || isBridgeN) && std::find(bn.neighbors.begin(), bn.neighbors.end(), si1) != bn.neighbors.end()) {
                bridgeNode = nb;
            }
        }
    }
    if (!directSiSi && bridgeNode < 0) return false;

    std::set<int> fixed = {si0, si1};
    if (bridgeNode >= 0) fixed.insert(bridgeNode);
    std::set<int> visited;
    std::vector<int> roots0, roots1;
    if (!collectSiCarbonArms(g, si0, fixed, visited, roots0) ||
        !collectSiCarbonArms(g, si1, fixed, visited, roots1)) {
        return false;
    }

    int nArmRoot = -1;
    if (bridgeNode >= 0 && g.nodes[bridgeNode].atomicNumber == 7) {
        for (size_t k = 0; k < g.nodes[bridgeNode].neighbors.size(); ++k) {
            const int nb = g.nodes[bridgeNode].neighbors[k];
            if (nb == si0 || nb == si1 || g.nodes[nb].atomicNumber <= 1) continue;
            if (g.nodes[bridgeNode].bondOrders[k] != 1 || nArmRoot >= 0) return false;
            if (!collectCHalogenBranch(g, nb, bridgeNode, fixed, visited)) return false;
            nArmRoot = nb;
        }
    }
    if (visited.size() + fixed.size() != g.nodes.size()) return false;

    std::vector<QString> arms0, arms1;
    if (!nameArmList(in, roots0, si0, fixed, arms0) ||
        !nameArmList(in, roots1, si1, fixed, arms1)) {
        return false;
    }

    QString fullName;
    if (bridgeNode >= 0 && g.nodes[bridgeNode].atomicNumber == 7) {
        std::vector<QString> s0 = arms0, s1 = arms1;
        std::sort(s0.begin(), s0.end());
        std::sort(s1.begin(), s1.end());
        if (s0 != s1) return false;
        const QString silylSub = formatSilylSubstituent(arms1);
        if (silylSub.isEmpty()) return false;
        std::vector<QString> nSubs;
        if (nArmRoot >= 0) {
            const QString nArm = normalizeSubstituentEnclosure(
                iupacNameSimpleBranch(g, nArmRoot, bridgeNode, in.localRings, fixed, in.mol));
            if (nArm.isEmpty()) return false;
            nSubs.push_back(nArm);
        }
        nSubs.push_back(silylSub);
        fullName = formatSilanamine(arms0, nSubs);
    } else if (bridgeNode >= 0 && (g.nodes[bridgeNode].atomicNumber == 16 || g.nodes[bridgeNode].atomicNumber == 34 || g.nodes[bridgeNode].atomicNumber == 52)) {
        if (arms0.size() != 3 || (arms0[0] != arms0[1] && arms0[0] != arms0[2] && arms0[1] != arms0[2]) ||
            arms1.size() != 3 || (arms1[0] != arms1[1] && arms1[0] != arms1[2] && arms1[1] != arms1[2])) return false;
        const int bZ = g.nodes[bridgeNode].atomicNumber;
        const QString stem = (bZ == 16) ? QStringLiteral("disilathiane")
                           : (bZ == 34) ? QStringLiteral("disilaselenane") : QStringLiteral("disilatellurane");
        fullName = formatOrientedDinuclearSilicon(arms0, arms1, 3, stem);
    } else if (bridgeNode >= 0) {
        fullName = formatOrientedDinuclearSilicon(arms0, arms1, 3, QStringLiteral("disiloxane"));
    } else {
        fullName = formatOrientedDinuclearSilicon(arms0, arms1, 2, QStringLiteral("disilane"));
    }
    if (fullName.isEmpty() || !hasBalancedDelimiters(fullName)) return false;
    outResult = {true, fullName, QString()};
    return true;
}

} // namespace

bool tryNameExtendedOrganosilicon(const HeteroParentInput &in, IupacResult &outResult) {
    if (in.hasStereo) return false;
    const Graph &g = in.g;
    std::vector<int> siNodes;
    for (size_t i = 0; i < g.nodes.size(); ++i) {
        if (g.nodes[i].atomicNumber == 14) {
            if (!isQuadSingleSi(g, static_cast<int>(i), in.localRings)) return false;
            siNodes.push_back(static_cast<int>(i));
        }
    }
    if (siNodes.size() == 1) {
        return tryNameMonoSilanamine(in, siNodes[0], outResult) ||
               tryNameMonoSilaneChalcogenol(in, siNodes[0], outResult) ||
               specialty_internal::tryNameMonoOrganotellanylSilane(in, siNodes[0], outResult);
    }
    if (siNodes.size() == 2) return tryNameDinuclearSilicon(in, siNodes[0], siNodes[1], outResult);
    if (siNodes.size() == 3) return specialty_internal::tryNameOctasubstitutedTrisilane(in, siNodes, outResult);
    return false;
}

namespace specialty_internal {

bool tryNameOrganoseleniumOxoacid(const SpecialtyNamerContext &ctx, IupacResult &outResult) {
    if (ctx.mol < 0) return false;
    const Graph &g = ctx.g;
    int seCount = 0, seNode = -1;
    for (size_t i = 0; i < g.nodes.size(); ++i) {
        const GraphNode &nd = g.nodes[i];
        if (nd.atomicNumber == 34) {
            seCount++;
            seNode = static_cast<int>(i);
        } else if (nd.atomicNumber == 16) {
            for (size_t k = 0; k < nd.neighbors.size(); ++k) {
                const GraphNode &nb = g.nodes[nd.neighbors[k]];
                if (nd.bondOrders[k] == 1 && nb.neighbors.size() == 1 && nb.totalH == 1 &&
                    (nb.atomicNumber == 8 || (nb.atomicNumber == 16 && nd.neighbors.size() >= 3))) {
                    return false;
                }
            }
        }
    }
    if (seCount != 1 || seNode < 0 || nodeInRings(seNode, ctx.localRings) || g.nodes[seNode].totalH != 0) return false;
    const GraphNode &se = g.nodes[seNode];
    if (se.neighbors.size() != 3 && se.neighbors.size() != 4) return false;

    int ohCount = 0, oxoCount = 0, cCore = -1;
    for (size_t k = 0; k < se.neighbors.size(); ++k) {
        const int nb = se.neighbors[k];
        const int ord = se.bondOrders[k];
        const GraphNode &nn = g.nodes[nb];
        if (nn.atomicNumber == 8 && ord == 1 && nn.neighbors.size() == 1 && nn.totalH == 1) ohCount++;
        else if (nn.atomicNumber == 8 && ord == 2 && nn.neighbors.size() == 1 && nn.totalH == 0) oxoCount++;
        else if (nn.atomicNumber == 6 && ord == 1 && cCore < 0) cCore = nb;
        else return false;
    }
    if (ohCount != 1 || (oxoCount != 1 && oxoCount != 2) || cCore < 0) return false;

    const int probe = indigoClone(ctx.mol);
    if (probe < 0) return false;
    const int seHandle = indigoGetAtom(probe, se.indigoIdx);
    if (seHandle < 0) { indigoFree(probe); return false; }
    indigoResetAtom(seHandle, "S");
    indigoFree(seHandle);
    indigoAromatize(probe);
    const IupacResult baseRes = IupacNamer::generateName(probe);
    indigoFree(probe);
    if (!baseRes.success) return false;

    const QString oldTail = (oxoCount == 1) ? QStringLiteral("sulfinic acid") : QStringLiteral("sulfonic acid");
    const QString disOld = QStringLiteral("di") + oldTail;
    if (!baseRes.name.endsWith(oldTail) || baseRes.name.endsWith(disOld)) return false;
    const QString newTail = (oxoCount == 1) ? QStringLiteral("seleninic acid") : QStringLiteral("selenonic acid");
    const QString fullName = baseRes.name.left(baseRes.name.length() - oldTail.length()) + newTail;
    if (!hasBalancedDelimiters(fullName)) return false;
    outResult = {true, fullName, QString()};
    return true;
}

} // namespace specialty_internal

bool tryNameIsocyanideViaProxy(int mol, IupacResult &outResult) {
    std::vector<int> nPosOrig, cNegOrig;
    const int aIt = indigoIterateAtoms(mol);
    if (aIt < 0) return false;
    bool abortScan = false;
    int ah = 0;
    while ((ah = indigoNext(aIt)) != 0) {
        int rad = 0;
        if (indigoGetRadicalElectrons(ah, &rad) == 1 && rad > 0) abortScan = true;
        if (indigoIsotope(ah) > 0) abortScan = true;
        const int z = indigoAtomicNumber(ah);
        if (z == 53) abortScan = true;
        int chg = 0;
        indigoGetCharge(ah, &chg);
        if (chg != 0 && !isExemptDipolarChargeAtom(ah)) {
            if (z == 7 && chg == 1) nPosOrig.push_back(indigoIndex(ah));
            else if (z == 6 && chg == -1) cNegOrig.push_back(indigoIndex(ah));
            else abortScan = true;
        }
        indigoFree(ah);
        if (abortScan) break;
    }
    indigoFree(aIt);
    if (abortScan || nPosOrig.empty() || nPosOrig.size() != cNegOrig.size()) return false;

    Graph locG;
    std::map<int, int> locI2G;
    std::vector<std::set<int>> locRings;
    if (!buildLocalGraphForChargeHandler(mol, locG, locI2G, locRings)) return false;

    const std::set<int> cNegSet(cNegOrig.begin(), cNegOrig.end());
    std::set<int> matchedCNeg;
    for (int nOrig : nPosOrig) {
        if (!locI2G.count(nOrig)) return false;
        const int nG = locI2G.at(nOrig);
        const GraphNode &nn = locG.nodes[nG];
        if (nn.totalH != 0 || nn.neighbors.size() != 2) return false;

        int cTermG = -1, cAttG = -1;
        for (size_t k = 0; k < nn.neighbors.size(); ++k) {
            const int nb = nn.neighbors[k];
            const int ord = nn.bondOrders[k];
            const GraphNode &nbNode = locG.nodes[nb];
            if (ord == 3 && nbNode.atomicNumber == 6 && nbNode.totalH == 0 && nbNode.neighbors.size() == 1 &&
                cNegSet.count(nbNode.indigoIdx) && cTermG < 0) {
                cTermG = nb;
            } else if (ord == 1 && nbNode.atomicNumber == 6 && !cNegSet.count(nbNode.indigoIdx) && cAttG < 0) {
                cAttG = nb;
            } else {
                return false;
            }
        }
        if (cTermG < 0 || cAttG < 0 || !matchedCNeg.insert(locG.nodes[cTermG].indigoIdx).second) return false;

        const GraphNode &attNode = locG.nodes[cAttG];
        int attStereo = 0;
        const int realAtt = indigoGetAtom(mol, attNode.indigoIdx);
        if (realAtt >= 0) { attStereo = indigoStereocenterType(realAtt); indigoFree(realAtt); }
        for (size_t k = 0; k < attNode.neighbors.size(); ++k) {
            const int nb = attNode.neighbors[k];
            const int ord = attNode.bondOrders[k];
            const int nz = locG.nodes[nb].atomicNumber;
            if (ord == 2 && (nz == 8 || nz == 16 || nz == 34)) return false;
            if (nb != nG && nz >= 7 && attStereo != 0) return false;
        }
    }
    if (matchedCNeg.size() != cNegOrig.size()) return false;

    int work = indigoClone(mol);
    if (work < 0) return false;
    std::map<int, int> srcToWorkPre;
    std::vector<int> workRem;
    if (!iupacBuildCloneRemovalList(mol, work, cNegSet, srcToWorkPre, workRem)) { indigoFree(work); return false; }
    std::vector<int> nHandles;
    for (int nOrig : nPosOrig) {
        const int pAt = indigoGetAtom(work, srcToWorkPre.at(nOrig));
        if (pAt < 0) { for (int h : nHandles) indigoFree(h); indigoFree(work); return false; }
        nHandles.push_back(pAt);
    }
    const bool hasStereo = iupacMolHasStereoOrCisTrans(mol);
    std::vector<std::pair<int, int>> survHandles;
    auto failWork = [&]() { for (auto &sp : survHandles) indigoFree(sp.second); for (int nh : nHandles) indigoFree(nh); indigoFree(work); return false; };
    if (hasStereo) {
        std::set<int> workRemSet(workRem.begin(), workRem.end());
        for (const auto &kv : srcToWorkPre) {
            if (cNegSet.count(kv.first) || workRemSet.count(kv.second)) continue;
            const int h = indigoGetAtom(work, kv.second);
            if (h < 0) return failWork();
            survHandles.emplace_back(kv.first, h);
        }
    }
    if (indigoRemoveAtoms(work, static_cast<int>(workRem.size()), workRem.data()) < 0) return failWork();
    for (int pAt : nHandles) { indigoResetAtom(pAt, "I"); indigoSetCharge(pAt, 0); indigoFree(pAt); }
    nHandles.clear();
    if (hasStereo) {
        std::map<int, int> srcToWorkPost;
        for (auto &sp : survHandles) { srcToWorkPost[sp.first] = indigoIndex(sp.second); indigoFree(sp.second); }
        survHandles.clear();
        bool origRef = false, workRef = false;
        const auto origAtomCip = computeAtomCIP(mol, &origRef), workAtomCip = computeAtomCIP(work, &workRef);
        if ((origRef && hasUnresolvedAbsStereocenter(mol, origAtomCip)) ||
            (workRef && hasUnresolvedAbsStereocenter(work, workAtomCip))) return failWork();
        std::map<int, QChar> mappedWorkAtom;
        for (const auto &kv : srcToWorkPost) {
            const auto wit = workAtomCip.find(kv.second);
            if (wit != workAtomCip.end()) mappedWorkAtom[kv.first] = wit->second;
        }
        if (origAtomCip != mappedWorkAtom) return failWork();
        const auto origBondCip = computeIndigoBondCIP(mol), workBondCip = computeIndigoBondCIP(work);
        std::map<std::pair<int, int>, QChar> mappedWorkBond;
        for (const auto &kv : origBondCip) {
            const auto it1 = srcToWorkPost.find(kv.first.first), it2 = srcToWorkPost.find(kv.first.second);
            if (it1 == srcToWorkPost.end() || it2 == srcToWorkPost.end()) return failWork();
            const auto wit = workBondCip.find({std::min(it1->second, it2->second), std::max(it1->second, it2->second)});
            if (wit != workBondCip.end()) mappedWorkBond[kv.first] = wit->second;
        }
        if (origBondCip != mappedWorkBond || workBondCip.size() != origBondCip.size()) return failWork();
    }
    compactIndigoMol(work);
    indigoAromatize(work);
    const IupacResult res = IupacNamer::generateName(work);
    indigoFree(work);
    if (!res.success) return false;

    const QString low = res.name.toLower();
    static constexpr QLatin1String banned[] = {
        QLatin1String("imin"), QLatin1String("ind"), QLatin1String("isoc"), QLatin1String("isot"), QLatin1String("isoq")
    };
    if (std::any_of(std::begin(banned), std::end(banned), [&](const QLatin1String &ban) { return low.contains(ban); })) return false;
    static const QRegularExpression reIodo(QStringLiteral("(?<![a-z])(di|tri|tetra|penta|hexa)?iodo"));
    int matchedIodoCount = 0;
    auto it = reIodo.globalMatch(res.name);
    while (it.hasNext()) {
        const QString p = it.next().captured(1);
        matchedIodoCount += (p == "di") ? 2 : (p == "tri") ? 3 : (p == "tetra") ? 4 : (p == "penta") ? 5 : (p == "hexa") ? 6 : 1;
    }
    if (matchedIodoCount != static_cast<int>(nPosOrig.size())) return false;
    QString outName = res.name;
    outName.replace(QStringLiteral("iodo"), QStringLiteral("isocyano"));
    if (!hasBalancedDelimiters(outName)) return false;
    outResult = {true, outName, QString()};
    return true;
}
