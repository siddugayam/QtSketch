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

bool specAddBondedAtom(int probe, int anchorHandle, const char *sym, int ord) {
    if (probe < 0 || anchorHandle < 0 || !sym) return false;
    const int h = indigoAddAtom(probe, sym);
    const int bh = (h >= 0) ? indigoAddBond(anchorHandle, h, ord) : -1;
    if (bh >= 0) indigoFree(bh);
    if (h >= 0) indigoFree(h);
    return bh >= 0;
}

namespace {

bool collectArmNodes(const SpecialtyNamerContext &ctx, int startC, int attachParent,
                     const std::set<int> &forbiddenTargets, std::set<int> &outVisited) {
    const Graph &g = ctx.g;
    if (!isValidIdx(g, startC) || g.nodes[startC].atomicNumber != 6 ||
        forbiddenTargets.count(startC) || outVisited.count(startC)) return false;
    std::set<int> local = {startC};
    std::vector<int> q = {startC}, oxos;
    for (size_t qi = 0; qi < q.size(); ++qi) {
        const int u = q[qi];
        for (size_t k = 0; k < g.nodes[u].neighbors.size(); ++k) {
            const int v = g.nodes[u].neighbors[k], ord = g.nodes[u].bondOrders[k];
            if (!isValidIdx(g, v) || g.nodes[v].atomicNumber <= 1 || (u == startC && v == attachParent)) continue;
            if (forbiddenTargets.count(v) || outVisited.count(v)) return false;
            const GraphNode &vn = g.nodes[v];
            if (vn.atomicNumber == 7 && !nodeInRings(v, ctx.localRings)) {
                if (ord != 1 || !specIsGraphNitroTriad(g, ctx.mol, v, oxos) || !local.insert(v).second) return false;
                for (int oi : oxos) {
                    if (forbiddenTargets.count(oi) || outVisited.count(oi) || !local.insert(oi).second) return false;
                }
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
            !collectArmNodes(ctx, nb, nNode, fixed, visited)) return false;
        const QString nm = specNameLeadWord(ctx, nb, nNode, {centerNode});
        if (nm.isEmpty()) return false;
        outSubs.push_back(nm);
    }
    if (outSubs.size() > 2) return false;
    std::sort(outSubs.begin(), outSubs.end(), alphaSubLess);
    return true;
}

QString formatLocMap(const std::map<QString, QStringList> &locMap, QChar sep, bool sortLocs) {
    std::vector<std::pair<QString, QStringList>> groups(locMap.begin(), locMap.end());
    std::sort(groups.begin(), groups.end(), [](const auto &a, const auto &b) { return alphaSubLess(a.first, b.first); });
    QStringList out;
    for (auto &grp : groups) {
        if (sortLocs) grp.second.sort();
        const int cnt = static_cast<int>(grp.second.size());
        const QString tok = (cnt > 1) ? formatMultipliedSub(cnt, grp.first) : wrapIfComplex(grp.first);
        if (tok.isEmpty()) return QString();
        out.append(grp.second.join(QLatin1Char(',')) + QLatin1Char('-') + tok);
    }
    return out.join(sep);
}

QString formatLocMapHyphenStem(const std::map<QString, QStringList> &locMap, const QString &stem) {
    return locMap.empty() ? stem : (formatLocMap(locMap, QLatin1Char('-'), false) + stem);
}

bool triListAchiral(const std::vector<QString> &w) {
    return w.size() == 3 && !(w[0] != w[1] && w[0] != w[2] && w[1] != w[2]);
}

bool isTetravalentGroup14(const Graph &g, int node, const std::vector<std::set<int>> &rings) {
    if (!isValidIdx(g, node) || nodeInRings(node, rings)) return false;
    const GraphNode &mn = g.nodes[node];
    if ((mn.atomicNumber != 32 && mn.atomicNumber != 50) ||
        mn.totalH != 0 || mn.neighbors.size() != 4) return false;
    return std::all_of(mn.bondOrders.begin(), mn.bondOrders.end(), [](int ord) { return ord == 1; });
}

struct OrientedCandidate {
    std::vector<std::vector<int>> groupLocs;
    QString fullName;
};

OrientedCandidate buildOriented13(const std::vector<QString> &armsA, const std::vector<QString> &armsB,
                                  const QString &midSub, int locA, int locB, const QString &stem) {
    std::map<QString, std::vector<int>> subToLocs;
    for (const QString &nm : armsA) subToLocs[nm].push_back(locA);
    if (!midSub.isEmpty()) subToLocs[midSub].push_back(2);
    for (const QString &nm : armsB) subToLocs[nm].push_back(locB);
    std::vector<std::pair<QString, std::vector<int>>> entries(subToLocs.begin(), subToLocs.end());
    std::sort(entries.begin(), entries.end(), [](const auto &a, const auto &b) { return alphaSubLess(a.first, b.first); });
    OrientedCandidate cand;
    QStringList parts;
    for (auto &kv : entries) {
        std::sort(kv.second.begin(), kv.second.end());
        cand.groupLocs.push_back(kv.second);
        QStringList locStrs;
        for (int loc : kv.second) locStrs.append(QString::number(loc));
        const QString multSub = formatMultipliedSub(static_cast<int>(kv.second.size()), kv.first);
        if (multSub.isEmpty()) return {};
        parts.append(locStrs.join(QLatin1Char(',')) + QLatin1Char('-') + multSub);
    }
    cand.fullName = parts.join(QLatin1Char('-')) + stem;
    return cand;
}

QString formatDinuclear13Name(const std::vector<QString> &armsA, const std::vector<QString> &armsB,
                              const QString &midSub, const QString &stem) {
    const OrientedCandidate c1 = buildOriented13(armsA, armsB, midSub, 1, 3, stem);
    const OrientedCandidate c2 = buildOriented13(armsA, armsB, midSub, 3, 1, stem);
    if (c1.fullName.isEmpty() || c2.fullName.isEmpty()) return QString();
    if (c1.groupLocs != c2.groupLocs) return (c1.groupLocs < c2.groupLocs) ? c1.fullName : c2.fullName;
    return (c1.fullName <= c2.fullName) ? c1.fullName : c2.fullName;
}

QString formatGroup14ChalcogenylPrefix(const std::vector<QString> &cWords, const QString &chalcTok) {
    std::map<QString, int> counts;
    for (const QString &w : cWords) counts[w]++;
    counts[chalcTok]++;
    std::vector<std::pair<QString, int>> items(counts.begin(), counts.end());
    std::sort(items.begin(), items.end(), [](const auto &a, const auto &b) {
        return alphaSubLess(a.first, b.first);
    });
    QString out;
    for (const auto &kv : items) {
        const QString tok = (kv.second > 1) ? formatMultipliedSub(kv.second, kv.first) : wrapIfComplex(kv.first);
        if (tok.isEmpty()) return QString();
        out += tok;
    }
    return out;
}

bool tryNameAchiralGroup14MonoAmineOrChalcogen(const SpecialtyNamerContext &ctx, IupacResult &outResult) {
    const Graph &g = ctx.g;
    int mNode = -1, hNode = -1, hKind = 0; // 1=amine, 2=chalcogenol, 3=organylchalcogenyl
    std::vector<int> cArms;
    for (size_t i = 0; i < g.nodes.size(); ++i) {
        const int idx = static_cast<int>(i);
        if (!isTetravalentGroup14(g, idx, ctx.localRings)) continue;
        std::vector<int> cCand;
        int hc = -1, kind = 0;
        bool bad = false;
        for (int nb : g.nodes[i].neighbors) {
            const GraphNode &nn = g.nodes[nb];
            if (nn.atomicNumber == 6) {
                cCand.push_back(nb);
            } else if (hc < 0 && !nodeInRings(nb, ctx.localRings)) {
                if (nn.atomicNumber == 7 && static_cast<int>(nn.neighbors.size()) + nn.totalH == 3) {
                    hc = nb; kind = 1;
                } else if ((nn.atomicNumber == 16 || nn.atomicNumber == 34 || nn.atomicNumber == 52) &&
                           nn.totalH == 1 && nn.neighbors.size() == 1) {
                    hc = nb; kind = 2;
                } else if ((nn.atomicNumber == 16 || nn.atomicNumber == 34 || nn.atomicNumber == 52) &&
                           nn.totalH == 0 && nn.neighbors.size() == 2 &&
                           nn.bondOrders[0] == 1 && nn.bondOrders[1] == 1) {
                    const int other = (nn.neighbors[0] == idx) ? nn.neighbors[1] : nn.neighbors[0];
                    if (g.nodes[other].atomicNumber != 6) { bad = true; break; }
                    hc = nb; kind = 3;
                } else {
                    bad = true; break;
                }
            } else {
                bad = true; break;
            }
        }
        if (!bad && hc >= 0 && cCand.size() == 3) {
            if (mNode >= 0) return false;
            mNode = idx; hNode = hc; hKind = kind; cArms = std::move(cCand);
        }
    }
    if (mNode < 0 || specAtomHasStereocenter(ctx.mol, g.nodes[mNode].indigoIdx)) return false;

    const std::set<int> fixed = {mNode, hNode};
    std::set<int> visited;
    if (std::any_of(cArms.begin(), cArms.end(), [&](int ca) {
            return !collectArmNodes(ctx, ca, mNode, fixed, visited);
        })) return false;
    std::vector<QString> cWords;
    for (int ca : cArms) {
        const QString w = specNameLeadWord(ctx, ca, mNode, {hNode});
        if (w.isEmpty()) return false;
        cWords.push_back(w);
    }
    if (!triListAchiral(cWords)) return false;

    const bool isGe = (g.nodes[mNode].atomicNumber == 32);
    const int hZ = g.nodes[hNode].atomicNumber;
    if (hKind == 1) {
        std::vector<QString> nSubs;
        if (!collectNArms(ctx, hNode, mNode, fixed, visited, nSubs)) return false;
        if (fixed.size() + visited.size() != g.nodes.size()) return false;
        std::map<QString, QStringList> locMap;
        for (const QString &ns : nSubs) locMap[ns].append(QStringLiteral("N"));
        for (const QString &cw : cWords) locMap[cw].append(QStringLiteral("1"));
        const QString stem = isGe ? QStringLiteral("germanamine") : QStringLiteral("stannanamine");
        const QString full = formatLocMapHyphenStem(locMap, stem);
        return !full.isEmpty() && specEmitBalancedName(full, outResult);
    }
    if (hKind == 2) {
        if (fixed.size() + visited.size() != g.nodes.size()) return false;
        std::map<QString, int> subCounts;
        for (const QString &cw : cWords) subCounts[cw]++;
        const QString prefix = iupacFormatMononuclearPrefix(subCounts);
        const QString chStem = (hZ == 16) ? QStringLiteral("thiol") : (hZ == 34) ? QStringLiteral("selenol") : QStringLiteral("tellurol");
        const QString stem = (isGe ? QStringLiteral("germane") : QStringLiteral("stannane")) + chStem;
        return !prefix.isEmpty() && specEmitBalancedName(prefix + stem, outResult);
    }
    const GraphNode &hn = g.nodes[hNode];
    const int cAlk = (hn.neighbors[0] == mNode) ? hn.neighbors[1] : hn.neighbors[0];
    if (!collectArmNodes(ctx, cAlk, hNode, fixed, visited) ||
        fixed.size() + visited.size() != g.nodes.size()) return false;
    const QString sWord = specNameLeadWord(ctx, cAlk, hNode, {mNode});
    if (sWord.isEmpty()) return false;
    const QString chalcSuffix = (hZ == 16) ? QStringLiteral("sulfanyl") : (hZ == 34) ? QStringLiteral("selanyl") : QStringLiteral("tellanyl");
    const QString chalcTok = encloseForNesting(wrapIfComplex(sWord) + chalcSuffix);
    const QString prefix = formatGroup14ChalcogenylPrefix(cWords, chalcTok);
    const QString stem = isGe ? QStringLiteral("germane") : QStringLiteral("stannane");
    return !prefix.isEmpty() && specEmitBalancedName(prefix + stem, outResult);
}

bool tryNameAchiralDinuclearGroup14AzaneOrSelenane(const SpecialtyNamerContext &ctx, IupacResult &outResult) {
    const Graph &g = ctx.g;
    int brNode = -1, m0 = -1, m1 = -1, nArmRoot = -1;
    for (size_t i = 0; i < g.nodes.size(); ++i) {
        const int idx = static_cast<int>(i);
        const GraphNode &bn = g.nodes[i];
        if (nodeInRings(idx, ctx.localRings)) continue;
        const bool isN = (bn.atomicNumber == 7 && static_cast<int>(bn.neighbors.size()) + bn.totalH == 3);
        const bool isSe = ((bn.atomicNumber == 34 || bn.atomicNumber == 52) && bn.totalH == 0 && bn.neighbors.size() == 2);
        if (!isN && !isSe) continue;
        std::vector<int> mCand;
        int armCand = -1;
        bool bad = false;
        for (size_t k = 0; k < bn.neighbors.size(); ++k) {
            if (bn.bondOrders[k] != 1) { bad = true; break; }
            const int nb = bn.neighbors[k];
            if (isTetravalentGroup14(g, nb, ctx.localRings)) {
                mCand.push_back(nb);
            } else if (isN && g.nodes[nb].atomicNumber == 6 && armCand < 0) {
                armCand = nb;
            } else {
                bad = true; break;
            }
        }
        if (!bad && mCand.size() == 2 && mCand[0] != mCand[1] &&
            g.nodes[mCand[0]].atomicNumber == g.nodes[mCand[1]].atomicNumber) {
            if (brNode >= 0) return false;
            brNode = idx; m0 = mCand[0]; m1 = mCand[1]; nArmRoot = armCand;
        }
    }
    if (brNode < 0 || specAtomHasStereocenter(ctx.mol, g.nodes[m0].indigoIdx) ||
        specAtomHasStereocenter(ctx.mol, g.nodes[m1].indigoIdx)) return false;

    const std::set<int> fixed = {brNode, m0, m1};
    std::set<int> visited;
    std::vector<QString> arms0, arms1;
    const int ends[2] = {m0, m1};
    std::vector<QString> *outArr[2] = {&arms0, &arms1};
    for (int side = 0; side < 2; ++side) {
        const int mNode = ends[side];
        for (int nb : g.nodes[mNode].neighbors) {
            if (nb == brNode) continue;
            if (g.nodes[nb].atomicNumber != 6 || !collectArmNodes(ctx, nb, mNode, fixed, visited)) return false;
            const QString w = specNameLeadWord(ctx, nb, mNode, {brNode});
            if (w.isEmpty()) return false;
            outArr[side]->push_back(w);
        }
        if (!triListAchiral(*outArr[side])) return false;
    }
    QString midSub;
    if (nArmRoot >= 0) {
        if (!collectArmNodes(ctx, nArmRoot, brNode, fixed, visited)) return false;
        midSub = specNameLeadWord(ctx, nArmRoot, brNode, {m0, m1});
        if (midSub.isEmpty()) return false;
    }
    if (fixed.size() + visited.size() != g.nodes.size()) return false;
    const int bZ = g.nodes[brNode].atomicNumber;
    const bool isGe = (g.nodes[m0].atomicNumber == 32);
    const QString stem = (bZ == 7) ? (isGe ? QStringLiteral("digermazane") : QStringLiteral("distannazane"))
                       : (bZ == 34) ? (isGe ? QStringLiteral("digermaselenane") : QStringLiteral("distannaselenane"))
                       : (isGe ? QStringLiteral("digermatellurane") : QStringLiteral("distannatellurane"));
    const QString full = formatDinuclear13Name(arms0, arms1, midSub, stem);
    return !full.isEmpty() && specEmitBalancedName(full, outResult);
}

bool tryNameSOrganylSelenonothioate(const SpecialtyNamerContext &ctx, IupacResult &outResult) {
    const Graph &g = ctx.g;
    int seNode = -1, sNode = -1, sAlk = -1, cCore = -1;
    for (size_t i = 0; i < g.nodes.size(); ++i) {
        const int idx = static_cast<int>(i);
        const GraphNode &sn = g.nodes[i];
        if (sn.atomicNumber != 34 || sn.totalH != 0 || sn.neighbors.size() != 4 ||
            nodeInRings(idx, ctx.localRings)) continue;
        int oxoCnt = 0, sCand = -1, sAlkCand = -1, cCand = -1;
        bool bad = false;
        for (size_t k = 0; k < sn.neighbors.size(); ++k) {
            const int nb = sn.neighbors[k], ord = sn.bondOrders[k];
            const GraphNode &nn = g.nodes[nb];
            int otherC = -1;
            if (specIsTermChalc(nn, ord, 8)) {
                oxoCnt++;
            } else if (ord == 1 && sCand < 0 && specMatchDivalentArm(g, nb, idx, 16, ctx.localRings, otherC)) {
                sCand = nb; sAlkCand = otherC;
            } else if (ord == 1 && nn.atomicNumber == 6 && cCand < 0) {
                cCand = nb;
            } else {
                bad = true; break;
            }
        }
        if (!bad && oxoCnt == 2 && sCand >= 0 && cCand >= 0) {
            if (seNode >= 0) return false;
            seNode = idx; sNode = sCand; sAlk = sAlkCand; cCore = cCand;
        }
    }
    if (seNode < 0 || specAtomHasStereocenter(ctx.mol, g.nodes[seNode].indigoIdx)) return false;

    const std::set<int> forbid = {seNode, sNode, cCore};
    std::set<int> sVisited;
    if (!collectArmNodes(ctx, sAlk, sNode, forbid, sVisited)) return false;
    const QString sWord = specNameLeadWord(ctx, sAlk, sNode, {seNode});
    if (sWord.isEmpty()) return false;

    int probe = indigoClone(ctx.mol);
    if (probe < 0) return false;
    const int aHandle = indigoGetAtom(probe, g.nodes[seNode].indigoIdx);
    if (aHandle < 0) { indigoFree(probe); return false; }

    std::vector<int> rmIdx = {g.nodes[sNode].indigoIdx};
    std::transform(sVisited.begin(), sVisited.end(), std::back_inserter(rmIdx),
                   [&g](int u) { return g.nodes[u].indigoIdx; });
    if (!specRemoveAtomsWithExplicitH(probe, rmIdx)) {
        indigoFree(aHandle); indigoFree(probe); return false;
    }
    indigoResetAtom(aHandle, "S");
    const bool ok = specAddBondedAtom(probe, aHandle, "O", 1);
    indigoFree(aHandle);
    if (!ok) { indigoFree(probe); return false; }
    compactIndigoMol(probe);
    indigoAromatize(probe);
    const IupacResult baseRes = IupacNamer::generateName(probe);
    indigoFree(probe);
    if (!baseRes.success) return false;

    const QString oldTail = QStringLiteral("sulfonic acid");
    if (!baseRes.name.endsWith(oldTail) ||
        baseRes.name.endsWith(QStringLiteral("disulfonic acid")) ||
        baseRes.name.endsWith(QStringLiteral("trisulfonic acid"))) {
        return false;
    }
    const QString stem = baseRes.name.left(baseRes.name.length() - oldTail.length()) +
                         QStringLiteral("selenonothioate");
    const QString full = QStringLiteral("S-") + wrapIfComplex(sWord) + QLatin1Char(' ') + stem;
    return specEmitBalancedName(full, outResult);
}

} // namespace

bool tryNameGroup14AmineChalcogen(const SpecialtyNamerContext &ctx, IupacResult &outResult) {
    if (ctx.mol < 0 || !specHasCleanNeutralOrNitroState(ctx.mol, ctx.g)) return false;
    return tryNameAchiralGroup14MonoAmineOrChalcogen(ctx, outResult) ||
           tryNameAchiralDinuclearGroup14AzaneOrSelenane(ctx, outResult) ||
           tryNameSOrganylSelenonothioate(ctx, outResult);
}

} // namespace specialty_internal
