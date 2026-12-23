#include "IupacSpecialtyInternal.h"
#include "IupacOniumSaltNamer.h"
#include "NameAssembly.h"
#include "indigo.h"
#include <QStringList>
#include <algorithm>
#include <map>
#include <set>
#include <vector>

namespace specialty_internal {

namespace {

using ArmPair = std::pair<int, int>;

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

bool collectAndNameArms(const SpecialtyNamerContext &ctx, const std::vector<ArmPair> &arms,
                        int center, const std::set<int> &fixed, std::set<int> &visited, std::vector<QString> &outWords) {
    for (const auto &a : arms) {
        if (!collectArmNodes(ctx, a.second, a.first, fixed, visited)) return false;
    }
    for (const auto &a : arms) {
        const QString w = specNameLeadWord(ctx, a.second, a.first, {center});
        if (w.isEmpty()) return false;
        outWords.push_back(w);
    }
    return true;
}

QString formatEsterGroupList(const std::vector<QString> &words) {
    std::map<QString, int> counts;
    for (const QString &w : words) {
        if (w.isEmpty()) return QString();
        counts[w]++;
    }
    std::vector<std::pair<QString, int>> items(counts.begin(), counts.end());
    std::sort(items.begin(), items.end(), [](const auto &a, const auto &b) {
        return alphaSubLess(a.first, b.first);
    });
    QStringList out;
    for (const auto &kv : items) {
        const QString tok = (kv.second > 1) ? formatMultipliedSub(kv.second, kv.first) : wrapIfComplex(kv.first);
        if (tok.isEmpty()) return QString();
        out.append(tok);
    }
    return out.join(QLatin1Char(' '));
}

QString formatLocMap(const std::map<QString, QStringList> &locMap, QChar sep, bool sortLocs) {
    std::vector<std::pair<QString, QStringList>> groups(locMap.begin(), locMap.end());
    std::sort(groups.begin(), groups.end(), [](const auto &a, const auto &b) {
        return alphaSubLess(a.first, b.first);
    });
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

void sortNArmLists(std::vector<std::vector<QString>> &nArms) {
    std::sort(nArms.begin(), nArms.end(), [](const auto &a, const auto &b) {
        if (a.size() != b.size()) return a.size() > b.size();
        for (size_t k = 0; k < a.size(); ++k) {
            if (a[k] != b[k]) return alphaSubLess(a[k], b[k]);
        }
        return false;
    });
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

struct OrientedCandidate {
    std::vector<std::vector<int>> groupLocs;
    QString fullName;
};

OrientedCandidate buildOriented12(const std::vector<QString> &armsA, const std::vector<QString> &armsB,
                                  int locA, int locB, const QString &stem) {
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
        parts.append(locStrs.join(QLatin1Char(',')) + QLatin1Char('-') + multSub);
    }
    cand.fullName = parts.join(QLatin1Char('-')) + stem;
    return cand;
}

QString formatDinuclear12Name(const std::vector<QString> &armsA, const std::vector<QString> &armsB,
                              const QString &stem) {
    const OrientedCandidate c1 = buildOriented12(armsA, armsB, 1, 2, stem);
    const OrientedCandidate c2 = buildOriented12(armsA, armsB, 2, 1, stem);
    if (c1.fullName.isEmpty() || c2.fullName.isEmpty()) return QString();
    if (c1.groupLocs != c2.groupLocs) return (c1.groupLocs < c2.groupLocs) ? c1.fullName : c2.fullName;
    return (c1.fullName <= c2.fullName) ? c1.fullName : c2.fullName;
}

bool tryNameAchiralStibanamine(const SpecialtyNamerContext &ctx, IupacResult &outResult) {
    const Graph &g = ctx.g;
    int sbNode = -1;
    std::vector<int> nNodes, cArms;
    for (size_t i = 0; i < g.nodes.size(); ++i) {
        const int idx = static_cast<int>(i);
        const GraphNode &sn = g.nodes[i];
        if (sn.atomicNumber != 51 || sn.totalH != 0 || sn.neighbors.size() != 3 ||
            nodeInRings(idx, ctx.localRings)) continue;
        std::vector<int> nCand, cCand;
        bool bad = false;
        for (size_t k = 0; k < sn.neighbors.size(); ++k) {
            if (sn.bondOrders[k] != 1) { bad = true; break; }
            const int nb = sn.neighbors[k];
            const GraphNode &nn = g.nodes[nb];
            if (nn.atomicNumber == 7 && !nodeInRings(nb, ctx.localRings) &&
                static_cast<int>(nn.neighbors.size()) + nn.totalH == 3) {
                nCand.push_back(nb);
            } else if (nn.atomicNumber == 6) {
                cCand.push_back(nb);
            } else {
                bad = true; break;
            }
        }
        if (!bad && !nCand.empty() && nCand.size() + cCand.size() == 3) {
            if (sbNode >= 0) return false;
            sbNode = idx; nNodes = std::move(nCand); cArms = std::move(cCand);
        }
    }
    if (sbNode < 0 || specAtomHasStereocenter(ctx.mol, g.nodes[sbNode].indigoIdx)) return false;

    std::set<int> fixed = {sbNode}, visited;
    for (int nn : nNodes) fixed.insert(nn);
    if (std::any_of(cArms.begin(), cArms.end(), [&](int ca) {
            return !collectArmNodes(ctx, ca, sbNode, fixed, visited);
        })) return false;
    std::vector<std::vector<QString>> nArms(nNodes.size());
    for (size_t m = 0; m < nNodes.size(); ++m) {
        if (!collectNArms(ctx, nNodes[m], sbNode, fixed, visited, nArms[m])) return false;
    }
    if (1 + nNodes.size() + visited.size() != g.nodes.size()) return false;

    std::vector<QString> cWords;
    for (int ca : cArms) {
        const QString w = specNameLeadWord(ctx, ca, sbNode, {});
        if (w.isEmpty()) return false;
        cWords.push_back(w);
    }

    std::map<QString, QStringList> locMap;
    if (nNodes.size() == 1) {
        if (cWords.size() != 2 || cWords[0] != cWords[1]) return false;
        for (const QString &s : nArms[0]) locMap[s].append(QStringLiteral("N"));
        for (const QString &cw : cWords) locMap[cw].append(QStringLiteral("1"));
        const QString full = formatLocMapHyphenStem(locMap, QStringLiteral("stibanamine"));
        return !full.isEmpty() && specEmitBalancedName(full, outResult);
    }
    if (nNodes.size() == 2) {
        if (nArms[0] != nArms[1] || cWords.size() != 1) return false;
        for (const QString &s : nArms[0]) locMap[s].append(QStringLiteral("N"));
        for (const QString &s : nArms[1]) locMap[s].append(QStringLiteral("N'"));
        locMap[cWords[0]].append(QStringLiteral("1"));
        const QString full = formatLocMapHyphenStem(locMap, QStringLiteral("stibanediamine"));
        return !full.isEmpty() && specEmitBalancedName(full, outResult);
    }
    if (nArms[0] != nArms[1] && nArms[0] != nArms[2] && nArms[1] != nArms[2]) return false;
    if (nArms[0].empty() && nArms[1].empty() && nArms[2].empty()) {
        return specEmitBalancedName(QStringLiteral("stibanetriamine"), outResult);
    }
    sortNArmLists(nArms);
    const char *nLocs[3] = {"N", "N'", "N''"};
    for (size_t m = 0; m < 3; ++m) {
        for (const QString &s : nArms[m]) locMap[s].append(QLatin1String(nLocs[m]));
    }
    const QString full = formatLocMapHyphenStem(locMap, QStringLiteral("stibanetriamine"));
    return !full.isEmpty() && specEmitBalancedName(full, outResult);
}

bool tryNameAchiralGermanolOrStannanol(const SpecialtyNamerContext &ctx, IupacResult &outResult) {
    const Graph &g = ctx.g;
    int mNode = -1, ohNode = -1;
    std::vector<int> cArms;
    for (size_t i = 0; i < g.nodes.size(); ++i) {
        const int idx = static_cast<int>(i);
        if (!isTetravalentGroup14(g, idx, ctx.localRings)) continue;
        std::vector<int> cCand;
        int ohCand = -1;
        bool bad = false;
        for (int nb : g.nodes[i].neighbors) {
            const GraphNode &nn = g.nodes[nb];
            if (nn.atomicNumber == 6) {
                cCand.push_back(nb);
            } else if (nn.atomicNumber == 8 && !nodeInRings(nb, ctx.localRings) &&
                       nn.totalH == 1 && nn.neighbors.size() == 1 && ohCand < 0) {
                ohCand = nb;
            } else {
                bad = true; break;
            }
        }
        if (!bad && ohCand >= 0 && cCand.size() == 3) {
            if (mNode >= 0) return false;
            mNode = idx; ohNode = ohCand; cArms = std::move(cCand);
        }
    }
    if (mNode < 0 || specAtomHasStereocenter(ctx.mol, g.nodes[mNode].indigoIdx)) return false;

    const std::set<int> fixed = {mNode, ohNode};
    std::set<int> visited;
    if (std::any_of(cArms.begin(), cArms.end(), [&](int ca) {
            return !collectArmNodes(ctx, ca, mNode, fixed, visited);
        })) return false;
    if (2 + visited.size() != g.nodes.size()) return false;

    std::vector<QString> cWords;
    for (int ca : cArms) {
        const QString w = specNameLeadWord(ctx, ca, mNode, {ohNode});
        if (w.isEmpty()) return false;
        cWords.push_back(w);
    }
    if (!triListAchiral(cWords)) return false;

    std::map<QString, int> subCounts;
    for (const QString &cw : cWords) subCounts[cw]++;
    const QString prefix = iupacFormatMononuclearPrefix(subCounts);
    const QString stem = (g.nodes[mNode].atomicNumber == 32)
        ? QStringLiteral("germanol") : QStringLiteral("stannanol");
    return !prefix.isEmpty() && specEmitBalancedName(prefix + stem, outResult);
}

bool tryNameAchiralDigermaneOrDistannane(const SpecialtyNamerContext &ctx, IupacResult &outResult) {
    const Graph &g = ctx.g;
    std::vector<int> mNodes;
    for (size_t i = 0; i < g.nodes.size(); ++i) {
        if (g.nodes[i].atomicNumber == 32 || g.nodes[i].atomicNumber == 50) {
            if (!isTetravalentGroup14(g, static_cast<int>(i), ctx.localRings)) return false;
            mNodes.push_back(static_cast<int>(i));
        }
    }
    if (mNodes.size() != 2) return false;
    const int m0 = mNodes[0], m1 = mNodes[1];
    if (g.nodes[m0].atomicNumber != g.nodes[m1].atomicNumber) return false;
    if (std::find(g.nodes[m0].neighbors.begin(), g.nodes[m0].neighbors.end(), m1) ==
        g.nodes[m0].neighbors.end()) return false;
    if (specAtomHasStereocenter(ctx.mol, g.nodes[m0].indigoIdx) ||
        specAtomHasStereocenter(ctx.mol, g.nodes[m1].indigoIdx)) return false;

    const std::set<int> fixed = {m0, m1};
    std::set<int> visited;
    std::vector<QString> arms0, arms1;
    const int ends[2] = {m0, m1};
    std::vector<QString> *outArr[2] = {&arms0, &arms1};
    for (int side = 0; side < 2; ++side) {
        const int mNode = ends[side];
        for (int nb : g.nodes[mNode].neighbors) {
            if (nb == ends[1 - side]) continue;
            if (g.nodes[nb].atomicNumber != 6 || !collectArmNodes(ctx, nb, mNode, fixed, visited)) return false;
            const QString w = specNameLeadWord(ctx, nb, mNode, fixed);
            if (w.isEmpty()) return false;
            outArr[side]->push_back(w);
        }
        if (!triListAchiral(*outArr[side])) return false;
    }
    if (2 + visited.size() != g.nodes.size()) return false;
    const QString stem = (g.nodes[m0].atomicNumber == 32)
        ? QStringLiteral("digermane") : QStringLiteral("distannane");
    const QString full = formatDinuclear12Name(arms0, arms1, stem);
    return !full.isEmpty() && specEmitBalancedName(full, outResult);
}

bool tryNameAchiralGermylOrStannylEster(const SpecialtyNamerContext &ctx, IupacResult &outResult) {
    const Graph &g = ctx.g;
    int mNode = -1, geSnCount = 0;
    for (size_t i = 0; i < g.nodes.size(); ++i) {
        const int z = g.nodes[i].atomicNumber;
        if (z == 14) return false;
        if (z == 32 || z == 50) {
            geSnCount++;
            mNode = static_cast<int>(i);
        }
    }
    if (geSnCount != 1 || !isTetravalentGroup14(g, mNode, ctx.localRings) ||
        specAtomHasStereocenter(ctx.mol, g.nodes[mNode].indigoIdx)) return false;

    int oEster = -1, acylNode = -1;
    std::vector<int> cArms;
    for (int nb : g.nodes[mNode].neighbors) {
        const GraphNode &nn = g.nodes[nb];
        if (nn.atomicNumber == 6) {
            cArms.push_back(nb);
        } else if (nn.atomicNumber == 8 && nn.totalH == 0 && !nodeInRings(nb, ctx.localRings) &&
                   nn.neighbors.size() == 2 && nn.bondOrders[0] == 1 && nn.bondOrders[1] == 1 && oEster < 0) {
            oEster = nb;
            acylNode = (nn.neighbors[0] == mNode) ? nn.neighbors[1] : nn.neighbors[0];
        } else {
            return false;
        }
    }
    if (oEster < 0 || cArms.size() != 3 || !isValidIdx(g, acylNode) || nodeInRings(acylNode, ctx.localRings)) {
        return false;
    }
    const int acylZ = g.nodes[acylNode].atomicNumber;
    if (acylZ != 6 && acylZ != 16) return false;

    const std::set<int> fixed = {mNode, oEster, acylNode};
    std::set<int> visited;
    if (std::any_of(cArms.begin(), cArms.end(), [&](int ca) {
            return !collectArmNodes(ctx, ca, mNode, fixed, visited);
        })) return false;
    std::vector<QString> cWords;
    for (int ca : cArms) {
        const QString w = specNameLeadWord(ctx, ca, mNode, {oEster});
        if (w.isEmpty()) return false;
        cWords.push_back(w);
    }
    if (!triListAchiral(cWords)) return false;

    std::map<QString, int> subCounts;
    for (const QString &cw : cWords) subCounts[cw]++;
    const QString triPrefix = formatTriOrganylPrefix(subCounts);
    if (triPrefix.isEmpty()) return false;

    const int probe = indigoClone(ctx.mol);
    if (probe < 0) return false;
    const int mHandle = indigoGetAtom(probe, g.nodes[mNode].indigoIdx);
    if (mHandle < 0) { indigoFree(probe); return false; }
    indigoResetAtom(mHandle, "Si");
    indigoFree(mHandle);
    indigoAromatize(probe);
    const IupacResult baseRes = IupacNamer::generateName(probe);
    indigoFree(probe);
    const QString oldLead = triPrefix + QStringLiteral("silyl ");
    if (!baseRes.success || !baseRes.name.startsWith(oldLead)) return false;
    const QString newLead = triPrefix + ((g.nodes[mNode].atomicNumber == 32)
        ? QStringLiteral("germyl ") : QStringLiteral("stannyl "));
    return specEmitBalancedName(newLead + baseRes.name.mid(oldLead.length()), outResult);
}

bool tryNameAchiralArsenoOrAntimonotriselenoite(const SpecialtyNamerContext &ctx, IupacResult &outResult) {
    const Graph &g = ctx.g;
    int pNode = -1;
    std::vector<ArmPair> seArms;
    for (size_t i = 0; i < g.nodes.size(); ++i) {
        const int idx = static_cast<int>(i);
        const GraphNode &pn = g.nodes[i];
        if ((pn.atomicNumber != 33 && pn.atomicNumber != 51) ||
            pn.totalH != 0 || pn.neighbors.size() != 3 || nodeInRings(idx, ctx.localRings)) continue;
        std::vector<ArmPair> cand;
        bool bad = false;
        for (size_t k = 0; k < pn.neighbors.size(); ++k) {
            int cOther = -1;
            if (pn.bondOrders[k] == 1 && specMatchDivalentArm(g, pn.neighbors[k], idx, 34, ctx.localRings, cOther)) {
                cand.push_back({pn.neighbors[k], cOther});
            } else {
                bad = true; break;
            }
        }
        if (!bad && cand.size() == 3) {
            if (pNode >= 0) return false;
            pNode = idx; seArms = std::move(cand);
        }
    }
    if (pNode < 0 || specAtomHasStereocenter(ctx.mol, g.nodes[pNode].indigoIdx)) return false;

    std::set<int> fixed = {pNode}, visited;
    for (const auto &sa : seArms) fixed.insert(sa.first);
    std::vector<QString> seWords;
    if (!collectAndNameArms(ctx, seArms, pNode, fixed, visited, seWords) ||
        fixed.size() + visited.size() != g.nodes.size() || !triListAchiral(seWords)) return false;

    const QString lead = formatEsterGroupList(seWords);
    const QString tail = (g.nodes[pNode].atomicNumber == 33)
        ? QStringLiteral(" arsenotriselenoite") : QStringLiteral(" antimonotriselenoite");
    return !lead.isEmpty() && specEmitBalancedName(lead + tail, outResult);
}

} // namespace

bool tryNameStibanamineGroup14Ester(const SpecialtyNamerContext &ctx, IupacResult &outResult) {
    if (ctx.mol < 0 || !specHasCleanNeutralOrNitroState(ctx.mol, ctx.g)) return false;
    return tryNameAchiralStibanamine(ctx, outResult) ||
           tryNameAchiralGermanolOrStannanol(ctx, outResult) ||
           tryNameAchiralDigermaneOrDistannane(ctx, outResult) ||
           tryNameAchiralGermylOrStannylEster(ctx, outResult) ||
           tryNameAchiralArsenoOrAntimonotriselenoite(ctx, outResult);
}

} // namespace specialty_internal
