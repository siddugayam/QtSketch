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

namespace {

using ArmPair = std::pair<int, int>;
using StrCountPair = std::pair<QString, int>;
using LocWordPair = std::pair<QString, QString>;
using LocMapEntry = std::pair<QString, QStringList>;
using LocListEntry = std::pair<QString, std::vector<int>>;

struct ArmScanSpec { const Graph &g; int mol = -1; const std::vector<std::set<int>> &rings; };
struct OrientedTri { std::vector<std::vector<int>> groupLocs; QString fullName; };

bool collectArmNodes(const ArmScanSpec &spec, int startC, int attachParent,
                     const std::set<int> &forbiddenTargets, std::set<int> &outVisited) {
    const Graph &g = spec.g;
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
            if (vn.atomicNumber == 7 && !nodeInRings(v, spec.rings)) {
                if (ord != 1 || !specIsGraphNitroTriad(g, spec.mol, v, oxos) || !local.insert(v).second) return false;
                for (int oi : oxos) if (forbiddenTargets.count(oi) || outVisited.count(oi) || !local.insert(oi).second) return false;
            } else if (vn.atomicNumber == 6) {
                if (local.insert(v).second) q.push_back(v);
            } else if (ord == 1 && isHalogenZ(vn.atomicNumber) && vn.neighbors.size() == 1 && vn.totalH == 0) {
                if (!local.insert(v).second) return false;
            } else return false;
        }
    }
    outVisited.insert(local.begin(), local.end());
    return true;
}

bool collectAndNameArms(const SpecialtyNamerContext &ctx, const std::vector<ArmPair> &arms,
                        int center, const std::set<int> &fixed, std::set<int> &visited,
                        std::vector<QString> &outWords) {
    const ArmScanSpec spec{ctx.g, ctx.mol, ctx.localRings};
    for (const auto &a : arms) if (!collectArmNodes(spec, a.second, a.first, fixed, visited)) return false;
    for (const auto &a : arms) {
        const QString w = specNameLeadWord(ctx, a.second, a.first, {center});
        if (w.isEmpty()) return false;
        outWords.push_back(w);
    }
    return true;
}

bool triListAchiral(const std::vector<QString> &w) {
    return w.size() == 3 && !(w[0] != w[1] && w[0] != w[2] && w[1] != w[2]);
}

QString formatEsterGroupList(const std::vector<QString> &words) {
    std::map<QString, int> counts;
    for (const QString &w : words) { if (w.isEmpty()) return QString(); counts[w]++; }
    std::vector<StrCountPair> items(counts.begin(), counts.end());
    std::sort(items.begin(), items.end(), [](const StrCountPair &a, const StrCountPair &b) { return alphaSubLess(a.first, b.first); });
    QStringList out;
    for (const auto &kv : items) {
        const QString tok = (kv.second > 1) ? formatMultipliedSub(kv.second, kv.first) : wrapIfComplex(kv.first);
        if (tok.isEmpty()) return QString();
        out.append(tok);
    }
    return out.join(QLatin1Char(' '));
}

QString formatLocantPrefixedEsterWords(const std::vector<LocWordPair> &locWords) {
    std::map<QString, QStringList> locMap;
    for (const auto &lw : locWords) {
        if (lw.first.isEmpty() || lw.second.isEmpty()) return QString();
        locMap[lw.second].append(lw.first);
    }
    std::vector<LocMapEntry> groups(locMap.begin(), locMap.end());
    std::sort(groups.begin(), groups.end(), [](const LocMapEntry &a, const LocMapEntry &b) { return alphaSubLess(a.first, b.first); });
    QStringList out;
    for (auto &grp : groups) {
        grp.second.sort();
        const int cnt = static_cast<int>(grp.second.size());
        const QString tok = (cnt > 1) ? formatMultipliedSub(cnt, grp.first) : wrapIfComplex(grp.first);
        if (tok.isEmpty()) return QString();
        out.append(grp.second.join(QLatin1Char(',')) + QLatin1Char('-') + tok);
    }
    return out.join(QLatin1Char(' '));
}

QString formatTriMultiSub(int cnt, const QString &tok) {
    const QString base = formatMultipliedSub(cnt, tok);
    if (!base.isEmpty()) return base;
    if (cnt == 7) return QStringLiteral("heptakis") + encloseForNesting(tok);
    if (cnt == 8) return QStringLiteral("octakis") + encloseForNesting(tok);
    return QString();
}

OrientedTri buildOrientedTri(const std::vector<QString> &arms1, const std::vector<QString> &arms2,
                             const std::vector<QString> &arms3, const QString &stem) {
    std::map<QString, std::vector<int>> subToLocs;
    for (const QString &nm : arms1) subToLocs[nm].push_back(1);
    for (const QString &nm : arms2) subToLocs[nm].push_back(2);
    for (const QString &nm : arms3) subToLocs[nm].push_back(3);
    std::vector<LocListEntry> entries(subToLocs.begin(), subToLocs.end());
    std::sort(entries.begin(), entries.end(), [](const LocListEntry &a, const LocListEntry &b) { return alphaSubLess(a.first, b.first); });
    OrientedTri cand;
    QStringList parts;
    for (auto &kv : entries) {
        std::sort(kv.second.begin(), kv.second.end());
        cand.groupLocs.push_back(kv.second);
        QStringList locStrs;
        for (int loc : kv.second) locStrs.append(QString::number(loc));
        const QString multSub = formatTriMultiSub(static_cast<int>(kv.second.size()), kv.first);
        if (multSub.isEmpty()) return {};
        parts.append(locStrs.join(QLatin1Char(',')) + QLatin1Char('-') + multSub);
    }
    cand.fullName = parts.join(QLatin1Char('-')) + stem;
    return cand;
}

QString extractMonoSulfonicStem(const QString &acid) {
    const QString suf = QStringLiteral("sulfonic acid");
    if (!acid.endsWith(suf) || acid.endsWith(QStringLiteral("disulfonic acid")) ||
        acid.endsWith(QStringLiteral("trisulfonic acid"))) return QString();
    return acid.left(acid.length() - suf.length());
}

QString buildHalfSulfonicProxy(int mol, const Graph &g, int centerNode, const std::set<int> &rmSet) {
    int probe = indigoClone(mol);
    if (probe < 0) return QString();
    const int aHandle = indigoGetAtom(probe, g.nodes[centerNode].indigoIdx);
    if (aHandle < 0) { indigoFree(probe); return QString(); }
    std::vector<int> rmIdx;
    std::transform(rmSet.begin(), rmSet.end(), std::back_inserter(rmIdx), [&g](int u) { return g.nodes[u].indigoIdx; });
    if (!specRemoveAtomsWithExplicitH(probe, rmIdx)) { indigoFree(aHandle); indigoFree(probe); return QString(); }
    indigoResetAtom(aHandle, "S");
    indigoSetCharge(aHandle, 0);
    const int oh = indigoAddAtom(probe, "O");
    const int bh = (oh >= 0) ? indigoAddBond(aHandle, oh, 1) : -1;
    if (bh >= 0) indigoFree(bh);
    if (oh >= 0) indigoFree(oh);
    indigoFree(aHandle);
    if (bh < 0) { indigoFree(probe); return QString(); }
    compactIndigoMol(probe);
    indigoAromatize(probe);
    const IupacResult res = IupacNamer::generateName(probe);
    indigoFree(probe);
    return res.success ? res.name : QString();
}

bool tryNameOctasubstitutedTrigermaneOrTristannane(const SpecialtyNamerContext &ctx, IupacResult &outResult) {
    const Graph &g = ctx.g;
    std::vector<int> mNodes;
    int mZ = 0;
    for (size_t i = 0; i < g.nodes.size(); ++i) {
        const int idx = static_cast<int>(i);
        const GraphNode &mn = g.nodes[i];
        if (mn.atomicNumber != 32 && mn.atomicNumber != 50) continue;
        if (nodeInRings(idx, ctx.localRings) || mn.totalH != 0 || mn.neighbors.size() != 4 ||
            !std::all_of(mn.bondOrders.begin(), mn.bondOrders.end(), [](int ord) { return ord == 1; }) ||
            specAtomHasStereocenter(ctx.mol, mn.indigoIdx)) return false;
        if (mZ == 0) mZ = mn.atomicNumber;
        else if (mn.atomicNumber != mZ) return false;
        mNodes.push_back(idx);
    }
    if (mNodes.size() != 3) return false;
    const std::set<int> mSet(mNodes.begin(), mNodes.end());
    int mMid = -1;
    std::vector<int> ends;
    for (int m : mNodes) {
        int mDeg = 0;
        for (int nb : g.nodes[m].neighbors) if (mSet.count(nb)) mDeg++;
        if (mDeg == 2) { if (mMid >= 0) return false; mMid = m; }
        else if (mDeg == 1) ends.push_back(m);
        else return false;
    }
    if (mMid < 0 || ends.size() != 2) return false;

    const std::set<int> fixed = {ends[0], mMid, ends[1]};
    std::set<int> visited;
    const ArmScanSpec spec{g, ctx.mol, ctx.localRings};
    const int chain[3] = {ends[0], mMid, ends[1]};
    const size_t expectedCnt[3] = {3, 2, 3};
    std::vector<QString> arms[3];
    for (int pos = 0; pos < 3; ++pos) {
        for (int nb : g.nodes[chain[pos]].neighbors) {
            if (fixed.count(nb)) continue;
            if (g.nodes[nb].atomicNumber != 6 || !collectArmNodes(spec, nb, chain[pos], fixed, visited)) return false;
            const QString nm = specNameLeadWord(ctx, nb, chain[pos], fixed);
            if (nm.isEmpty()) return false;
            arms[pos].push_back(nm);
        }
        if (arms[pos].size() != expectedCnt[pos]) return false;
    }
    if (3 + visited.size() != g.nodes.size() || !triListAchiral(arms[0]) || !triListAchiral(arms[2])) return false;
    std::vector<QString> sA = arms[0], sB = arms[2];
    std::sort(sA.begin(), sA.end()); std::sort(sB.begin(), sB.end());
    if (arms[1][0] != arms[1][1] && sA != sB) return false;

    const QString stem = (mZ == 32) ? QStringLiteral("trigermane") : QStringLiteral("tristannane");
    const OrientedTri c1 = buildOrientedTri(arms[0], arms[1], arms[2], stem);
    const OrientedTri c2 = buildOrientedTri(arms[2], arms[1], arms[0], stem);
    if (c1.fullName.isEmpty() || c2.fullName.isEmpty()) return false;
    const QString best = (c1.groupLocs != c2.groupLocs) ? ((c1.groupLocs < c2.groupLocs) ? c1.fullName : c2.fullName)
                                                        : ((c1.fullName <= c2.fullName) ? c1.fullName : c2.fullName);
    return specEmitBalancedName(best, outResult);
}

bool tryNameAchiralTellurophosphorusEster(const SpecialtyNamerContext &ctx, IupacResult &outResult) {
    const Graph &g = ctx.g;
    int pNode = -1, dblNode = -1, dblZ = 0;
    std::vector<ArmPair> oArms, teArms;
    for (size_t i = 0; i < g.nodes.size(); ++i) {
        const int idx = static_cast<int>(i);
        const GraphNode &pn = g.nodes[i];
        if (pn.atomicNumber != 15 || pn.totalH != 0 || pn.neighbors.size() != 4 || nodeInRings(idx, ctx.localRings)) continue;
        int dCand = -1, dzCand = 0;
        std::vector<ArmPair> oCand, teCand;
        bool bad = false;
        for (size_t k = 0; k < pn.neighbors.size(); ++k) {
            const int nb = pn.neighbors[k], ord = pn.bondOrders[k];
            const GraphNode &nn = g.nodes[nb];
            int cOther = -1;
            if (dCand < 0 && (specIsTermChalc(nn, ord, 8) || specIsTermChalc(nn, ord, 16) ||
                              specIsTermChalc(nn, ord, 34) || specIsTermChalc(nn, ord, 52))) { dCand = nb; dzCand = nn.atomicNumber; }
            else if (ord == 1 && specMatchDivalentArm(g, nb, idx, 8, ctx.localRings, cOther)) oCand.push_back({nb, cOther});
            else if (ord == 1 && specMatchDivalentArm(g, nb, idx, 52, ctx.localRings, cOther)) teCand.push_back({nb, cOther});
            else { bad = true; break; }
        }
        const bool isOOTe = !bad && (dzCand == 8 || dzCand == 16 || dzCand == 34) && oCand.size() == 2 && teCand.size() == 1;
        const bool isTetraTe = !bad && dzCand == 52 && oCand.empty() && teCand.size() == 3;
        if (isOOTe || isTetraTe) {
            if (pNode >= 0) return false;
            pNode = idx; dblNode = dCand; dblZ = dzCand; oArms = std::move(oCand); teArms = std::move(teCand);
        }
    }
    if (pNode < 0 || specAtomHasStereocenter(ctx.mol, g.nodes[pNode].indigoIdx)) return false;

    std::set<int> fixed = {pNode, dblNode}, visited;
    for (const auto &a : oArms) fixed.insert(a.first);
    for (const auto &a : teArms) fixed.insert(a.first);
    std::vector<QString> oWords, teWords;
    if (!collectAndNameArms(ctx, oArms, pNode, fixed, visited, oWords) ||
        !collectAndNameArms(ctx, teArms, pNode, fixed, visited, teWords) ||
        fixed.size() + visited.size() != g.nodes.size()) return false;
    if (oArms.empty()) {
        if (!triListAchiral(teWords)) return false;
        const QString lead = formatEsterGroupList(teWords);
        return !lead.isEmpty() && specEmitBalancedName(lead + QStringLiteral(" phosphorotetratelluroate"), outResult);
    }
    if (oWords[0] != oWords[1]) return false;
    const QString lead = formatLocantPrefixedEsterWords({
        {QStringLiteral("O"), oWords[0]}, {QStringLiteral("O"), oWords[1]}, {QStringLiteral("Te"), teWords[0]}
    });
    const QString tail = (dblZ == 8) ? QStringLiteral(" phosphorotelluroate")
                       : (dblZ == 16) ? QStringLiteral(" phosphorotellurothioate")
                                      : QStringLiteral(" phosphoroselenotelluroate");
    return !lead.isEmpty() && specEmitBalancedName(lead + tail, outResult);
}

bool tryNameAchiralGroup15Telluride(const SpecialtyNamerContext &ctx, IupacResult &outResult) {
    const Graph &g = ctx.g;
    int mNode = -1, mZ = 0, dblTe = -1;
    std::vector<int> cArms;
    for (size_t i = 0; i < g.nodes.size(); ++i) {
        const int idx = static_cast<int>(i);
        const GraphNode &mn = g.nodes[i];
        if ((mn.atomicNumber != 15 && mn.atomicNumber != 33 && mn.atomicNumber != 51) ||
            mn.totalH != 0 || mn.neighbors.size() != 4 || nodeInRings(idx, ctx.localRings)) continue;
        int dCand = -1;
        std::vector<int> cCand;
        bool bad = false;
        for (size_t k = 0; k < mn.neighbors.size(); ++k) {
            const int nb = mn.neighbors[k], ord = mn.bondOrders[k];
            if (dCand < 0 && specIsTermChalc(g.nodes[nb], ord, 52)) dCand = nb;
            else if (ord == 1 && g.nodes[nb].atomicNumber == 6) cCand.push_back(nb);
            else { bad = true; break; }
        }
        if (!bad && dCand >= 0 && cCand.size() == 3) {
            if (mNode >= 0) return false;
            mNode = idx; mZ = mn.atomicNumber; dblTe = dCand; cArms = std::move(cCand);
        }
    }
    if (mNode < 0 || specAtomHasStereocenter(ctx.mol, g.nodes[mNode].indigoIdx)) return false;

    const std::set<int> fixed = {mNode, dblTe};
    std::set<int> visited;
    const ArmScanSpec spec{g, ctx.mol, ctx.localRings};
    std::map<QString, int> subCounts;
    for (int ca : cArms) {
        if (!collectArmNodes(spec, ca, mNode, fixed, visited)) return false;
        const QString w = specNameLeadWord(ctx, ca, mNode, {});
        if (w.isEmpty()) return false;
        subCounts[w]++;
    }
    if (2 + visited.size() != g.nodes.size() || subCounts.size() > 2) return false;
    const QString prefix = iupacFormatMononuclearPrefix(subCounts);
    const QString tail = (mZ == 15) ? QStringLiteral("phosphane telluride")
                       : (mZ == 33) ? QStringLiteral("arsane telluride") : QStringLiteral("stibane telluride");
    return !prefix.isEmpty() && specEmitBalancedName(prefix + tail, outResult);
}

bool matchChalcogenonicHalf(const Graph &g, int idx, int oBridge,
                            const std::vector<std::set<int>> &rings, int &outC, std::vector<int> &outOxos) {
    outC = -1; outOxos.clear();
    if (!isValidIdx(g, idx) || nodeInRings(idx, rings)) return false;
    const GraphNode &mn = g.nodes[idx];
    if ((mn.atomicNumber != 34 && mn.atomicNumber != 52) || mn.totalH != 0 || mn.neighbors.size() != 4) return false;
    bool seenBr = false;
    for (size_t k = 0; k < mn.neighbors.size(); ++k) {
        const int nb = mn.neighbors[k], ord = mn.bondOrders[k];
        if (nb == oBridge && ord == 1 && !seenBr) seenBr = true;
        else if (specIsTermChalc(g.nodes[nb], ord, 8)) outOxos.push_back(nb);
        else if (ord == 1 && g.nodes[nb].atomicNumber == 6 && outC < 0) outC = nb;
        else return false;
    }
    return seenBr && outOxos.size() == 2 && outC >= 0;
}

bool tryNameHeavyChalcogenonicAnhydride(const SpecialtyNamerContext &ctx, IupacResult &outResult) {
    const Graph &g = ctx.g;
    int oBridge = -1, m1 = -1, m2 = -1, c1 = -1, c2 = -1;
    std::vector<int> ox1, ox2;
    for (size_t i = 0; i < g.nodes.size(); ++i) {
        const int idx = static_cast<int>(i);
        const GraphNode &on = g.nodes[i];
        if (on.atomicNumber != 8 || on.totalH != 0 || on.neighbors.size() != 2 ||
            nodeInRings(idx, ctx.localRings) || on.bondOrders[0] != 1 || on.bondOrders[1] != 1) continue;
        const int n1 = on.neighbors[0], n2 = on.neighbors[1];
        int tc1 = -1, tc2 = -1;
        std::vector<int> to1, to2;
        if (n1 != n2 && g.nodes[n1].atomicNumber == g.nodes[n2].atomicNumber &&
            matchChalcogenonicHalf(g, n1, idx, ctx.localRings, tc1, to1) &&
            matchChalcogenonicHalf(g, n2, idx, ctx.localRings, tc2, to2)) {
            if (oBridge >= 0) return false;
            oBridge = idx; m1 = n1; m2 = n2; c1 = tc1; c2 = tc2; ox1 = std::move(to1); ox2 = std::move(to2);
        }
    }
    if (oBridge < 0) return false;

    const std::set<int> fixed = {oBridge, m1, ox1[0], ox1[1], m2, ox2[0], ox2[1]};
    std::set<int> core1, core2;
    const ArmScanSpec spec{g, ctx.mol, ctx.localRings};
    if (!collectArmNodes(spec, c1, m1, fixed, core1)) return false;
    std::set<int> forbid2 = fixed; forbid2.insert(core1.begin(), core1.end());
    if (!collectArmNodes(spec, c2, m2, forbid2, core2) || 7 + core1.size() + core2.size() != g.nodes.size()) return false;

    std::set<int> rm1 = {oBridge, m2, ox2[0], ox2[1]}, rm2 = {oBridge, m1, ox1[0], ox1[1]};
    rm1.insert(core2.begin(), core2.end()); rm2.insert(core1.begin(), core1.end());
    const QString b1 = extractMonoSulfonicStem(buildHalfSulfonicProxy(ctx.mol, g, m1, rm1));
    const QString b2 = extractMonoSulfonicStem(buildHalfSulfonicProxy(ctx.mol, g, m2, rm2));
    if (b1.isEmpty() || b2.isEmpty()) return false;
    const QString tail = (g.nodes[m1].atomicNumber == 34) ? QStringLiteral("selenonic") : QStringLiteral("telluronic");
    const QString s1 = b1 + tail, s2 = b2 + tail;
    const QString full = (s1 == s2) ? (s1 + QStringLiteral(" anhydride"))
        : (alphaSubLess(s1, s2) ? (s1 + QLatin1Char(' ') + s2 + QStringLiteral(" anhydride"))
                                : (s2 + QLatin1Char(' ') + s1 + QStringLiteral(" anhydride")));
    return specEmitBalancedName(full, outResult);
}

} // namespace

bool tryNameMonoOrganotellanylSilane(const HeteroParentInput &in, int siNode, IupacResult &outResult) {
    if (in.mol < 0 || in.hasStereo || !specHasCleanNeutralOrNitroState(in.mol, in.g)) return false;
    const Graph &g = in.g;
    if (!isValidIdx(g, siNode) || nodeInRings(siNode, in.localRings) ||
        specAtomHasStereocenter(in.mol, g.nodes[siNode].indigoIdx)) return false;
    const GraphNode &si = g.nodes[siNode];
    if (si.atomicNumber != 14 || si.totalH != 0 || si.neighbors.size() != 4 ||
        !std::all_of(si.bondOrders.begin(), si.bondOrders.end(), [](int ord) { return ord == 1; })) return false;
    int teNode = -1, cAlk = -1;
    std::vector<int> cArms;
    for (int nb : si.neighbors) {
        if (g.nodes[nb].atomicNumber == 6) cArms.push_back(nb);
        else if (teNode < 0 && specMatchDivalentArm(g, nb, siNode, 52, in.localRings, cAlk)) teNode = nb;
        else return false;
    }
    if (teNode < 0 || cArms.size() != 3) return false;
    const std::set<int> fixed = {siNode, teNode};
    std::set<int> visited;
    const ArmScanSpec spec{g, in.mol, in.localRings};
    if (!collectArmNodes(spec, cAlk, teNode, fixed, visited)) return false;
    for (int ca : cArms) if (!collectArmNodes(spec, ca, siNode, fixed, visited)) return false;
    if (2 + visited.size() != g.nodes.size()) return false;

    std::vector<QString> cWords;
    for (int ca : cArms) {
        const QString nm = unwrapEsterLeadWord(normalizeSubstituentEnclosure(
            iupacNameSimpleBranch(g, ca, siNode, in.localRings, fixed, in.mol)));
        if (nm.isEmpty()) return false;
        cWords.push_back(nm);
    }
    if (!triListAchiral(cWords)) return false;
    const QString teWord = unwrapEsterLeadWord(normalizeSubstituentEnclosure(
        iupacNameSimpleBranch(g, cAlk, teNode, in.localRings, fixed, in.mol)));
    if (teWord.isEmpty()) return false;
    std::map<QString, int> counts;
    for (const QString &w : cWords) counts[w]++;
    counts[encloseForNesting(wrapIfComplex(teWord) + QStringLiteral("tellanyl"))]++;
    std::vector<StrCountPair> items(counts.begin(), counts.end());
    std::sort(items.begin(), items.end(), [](const StrCountPair &a, const StrCountPair &b) { return alphaSubLess(a.first, b.first); });
    QString prefix;
    for (const auto &kv : items) {
        const QString tok = (kv.second > 1) ? formatMultipliedSub(kv.second, kv.first) : wrapIfComplex(kv.first);
        if (tok.isEmpty()) return false;
        prefix += tok;
    }
    return !prefix.isEmpty() && specEmitBalancedName(prefix + QStringLiteral("silane"), outResult);
}

bool tryNameTelluroPhosphorusPolynuclear(const SpecialtyNamerContext &ctx, IupacResult &outResult) {
    if (ctx.mol < 0 || !specHasCleanNeutralOrNitroState(ctx.mol, ctx.g)) return false;
    return tryNameOctasubstitutedTrigermaneOrTristannane(ctx, outResult) ||
           tryNameAchiralTellurophosphorusEster(ctx, outResult) ||
           tryNameAchiralGroup15Telluride(ctx, outResult) ||
           tryNameHeavyChalcogenonicAnhydride(ctx, outResult);
}

} // namespace specialty_internal
