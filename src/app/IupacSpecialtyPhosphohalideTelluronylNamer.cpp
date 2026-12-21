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
using BorKey = std::pair<QString, bool>;

struct ArmScanSpec { const Graph &g; int mol = -1; const std::vector<std::set<int>> &rings; bool allowCoreHetero = false; };
struct BorItem { QString subName; bool isChalc = false; int count = 0; };

QString phosphoroHalInfix(int z) {
    return (z == 9) ? QStringLiteral("fluorid") : (z == 17) ? QStringLiteral("chlorid")
         : (z == 35) ? QStringLiteral("bromid") : (z == 53) ? QStringLiteral("iodid") : QString();
}

QString halideWordForZ(int z) {
    const QString inf = phosphoroHalInfix(z);
    return inf.isEmpty() ? QString() : (inf + QLatin1Char('e'));
}

bool collectArmNodes(const ArmScanSpec &spec, int startC, int attachParent,
                     const std::set<int> &forbiddenTargets, std::set<int> &outVisited) {
    const Graph &g = spec.g;
    if (!isValidIdx(g, startC) || g.nodes[startC].atomicNumber != 6 ||
        forbiddenTargets.count(startC) || outVisited.count(startC)) return false;
    std::set<int> local = {startC};
    std::vector<int> q = {startC}, oxos;
    for (size_t qi = 0; qi < q.size(); ++qi) {
        const int u = q[qi], uz = g.nodes[u].atomicNumber;
        if (spec.allowCoreHetero) {
            if (uz == 14 || uz == 32 || uz == 50) return false;
            if ((uz == 5 || uz == 15 || uz == 16 || uz == 33 || uz == 34 || uz == 51 || uz == 52) && g.nodes[u].neighbors.size() >= 3) return false;
            if ((uz == 8 || uz == 16 || uz == 34 || uz == 52) && g.nodes[u].totalH >= 1) return false;
        }
        for (size_t k = 0; k < g.nodes[u].neighbors.size(); ++k) {
            const int v = g.nodes[u].neighbors[k], ord = g.nodes[u].bondOrders[k];
            if (!isValidIdx(g, v) || g.nodes[v].atomicNumber <= 1 || (u == startC && v == attachParent)) continue;
            if (forbiddenTargets.count(v) || outVisited.count(v)) return false;
            const GraphNode &vn = g.nodes[v];
            if (vn.atomicNumber == 7 && !nodeInRings(v, spec.rings)) {
                if (ord != 1 || !specIsGraphNitroTriad(g, spec.mol, v, oxos) || !local.insert(v).second) return false;
                for (int oi : oxos) if (forbiddenTargets.count(oi) || outVisited.count(oi) || !local.insert(oi).second) return false;
                continue;
            }
            if (spec.allowCoreHetero) {
                if (uz == 6 && ((ord == 2 && (vn.atomicNumber == 8 || vn.atomicNumber == 16 || vn.atomicNumber == 34 || vn.atomicNumber == 52)) ||
                                (ord == 3 && vn.atomicNumber == 7))) return false;
                if (local.insert(v).second) q.push_back(v);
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

bool validateNArms(const SpecialtyNamerContext &ctx, int nNode, int centerNode,
                   const std::set<int> &fixed, std::set<int> &visited) {
    const Graph &g = ctx.g;
    if (!isValidIdx(g, nNode) || nodeInRings(nNode, ctx.localRings)) return false;
    const GraphNode &nn = g.nodes[nNode];
    if (nn.atomicNumber != 7 || static_cast<int>(nn.neighbors.size()) + nn.totalH != 3) return false;
    int armCnt = 0;
    const ArmScanSpec spec{g, ctx.mol, ctx.localRings, false};
    for (size_t k = 0; k < nn.neighbors.size(); ++k) {
        const int nb = nn.neighbors[k];
        if (nb == centerNode || g.nodes[nb].atomicNumber <= 1) continue;
        if (nn.bondOrders[k] != 1 || g.nodes[nb].atomicNumber != 6 ||
            !collectArmNodes(spec, nb, nNode, fixed, visited) ||
            specNameLeadWord(ctx, nb, nNode, {centerNode}).isEmpty()) return false;
        armCnt++;
    }
    return armCnt <= 2;
}

bool collectAndNameArms(const SpecialtyNamerContext &ctx, const std::vector<ArmPair> &arms,
                        int center, const std::set<int> &fixed, std::set<int> &visited,
                        std::vector<QString> &outWords) {
    const ArmScanSpec spec{ctx.g, ctx.mol, ctx.localRings, false};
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

QString extractMonoSulfonicStem(const QString &acid) {
    const QString suf = QStringLiteral("sulfonic acid");
    if (!acid.endsWith(suf) || acid.endsWith(QStringLiteral("disulfonic acid")) ||
        acid.endsWith(QStringLiteral("trisulfonic acid"))) return QString();
    return acid.left(acid.length() - suf.length());
}

QString buildSulfurProxyName(int mol, const Graph &g, int centerNode,
                             const std::vector<int> &rmIndigo, int extraOxoMode) {
    int probe = indigoClone(mol);
    if (probe < 0) return QString();
    const int aHandle = indigoGetAtom(probe, g.nodes[centerNode].indigoIdx);
    if (aHandle < 0) { indigoFree(probe); return QString(); }
    if (!rmIndigo.empty()) {
        std::vector<int> sortedRm = rmIndigo;
        std::sort(sortedRm.begin(), sortedRm.end());
        if (indigoRemoveAtoms(probe, static_cast<int>(sortedRm.size()), sortedRm.data()) < 0) {
            indigoFree(aHandle); indigoFree(probe); return QString();
        }
    }
    indigoResetAtom(aHandle, "S");
    indigoSetCharge(aHandle, 0);
    auto addBondedO = [&](int ord) {
        const int oh = indigoAddAtom(probe, "O");
        const int bh = (oh >= 0) ? indigoAddBond(aHandle, oh, ord) : -1;
        if (bh >= 0) indigoFree(bh);
        if (oh >= 0) indigoFree(oh);
        return bh >= 0;
    };
    const bool ok = (extraOxoMode == 0) || (extraOxoMode == 1 ? addBondedO(1) : (addBondedO(2) && addBondedO(2) && addBondedO(1)));
    indigoFree(aHandle);
    if (!ok) { indigoFree(probe); return QString(); }
    compactIndigoMol(probe);
    indigoAromatize(probe);
    const IupacResult res = IupacNamer::generateName(probe);
    indigoFree(probe);
    return res.success ? res.name : QString();
}

bool tryNameAchiralChalcogenophosphorusHalide(const SpecialtyNamerContext &ctx, IupacResult &outResult) {
    const Graph &g = ctx.g;
    int pNode = -1, dblNode = -1, dblZ = 0;
    std::vector<int> halNodes, cArms;
    std::vector<ArmPair> oArms;
    for (size_t i = 0; i < g.nodes.size(); ++i) {
        const int idx = static_cast<int>(i);
        const GraphNode &pn = g.nodes[i];
        if (pn.atomicNumber != 15 || pn.totalH != 0 || pn.neighbors.size() != 4 ||
            nodeInRings(idx, ctx.localRings)) continue;
        int dCand = -1, dzCand = 0;
        std::vector<int> hCand, cCand;
        std::vector<ArmPair> oCand;
        bool bad = false;
        for (size_t k = 0; k < pn.neighbors.size(); ++k) {
            const int nb = pn.neighbors[k], ord = pn.bondOrders[k];
            const GraphNode &nn = g.nodes[nb];
            int cOther = -1;
            if (dCand < 0 && (specIsTermChalc(nn, ord, 16) || specIsTermChalc(nn, ord, 34))) { dCand = nb; dzCand = nn.atomicNumber; }
            else if (ord == 1 && isHalogenZ(nn.atomicNumber) && nn.neighbors.size() == 1 && nn.totalH == 0) hCand.push_back(nb);
            else if (ord == 1 && specMatchDivalentArm(g, nb, idx, 8, ctx.localRings, cOther)) oCand.push_back({nb, cOther});
            else if (ord == 1 && nn.atomicNumber == 6) cCand.push_back(nb);
            else { bad = true; break; }
        }
        const bool isPhosphoroSe = !bad && dzCand == 34 && cCand.empty() && !oCand.empty() && !hCand.empty() && oCand.size() + hCand.size() == 3;
        const bool isPhosphonoOrIno = !bad && (dzCand == 16 || dzCand == 34) && oCand.empty() && !cCand.empty() && !hCand.empty() && cCand.size() + hCand.size() == 3;
        if (isPhosphoroSe || isPhosphonoOrIno) {
            if (pNode >= 0) return false;
            pNode = idx; dblNode = dCand; dblZ = dzCand;
            halNodes = std::move(hCand); oArms = std::move(oCand); cArms = std::move(cCand);
        }
    }
    if (pNode < 0 || specAtomHasStereocenter(ctx.mol, g.nodes[pNode].indigoIdx)) return false;
    const int halZ = g.nodes[halNodes[0]].atomicNumber;
    if (halNodes.size() == 2 && g.nodes[halNodes[1]].atomicNumber != halZ) return false;

    std::set<int> fixed = {pNode, dblNode}, visited;
    for (int hn : halNodes) fixed.insert(hn);
    for (const auto &oa : oArms) fixed.insert(oa.first);
    const ArmScanSpec spec{g, ctx.mol, ctx.localRings, false};
    std::vector<QString> oWords, cWords;
    if (!collectAndNameArms(ctx, oArms, pNode, fixed, visited, oWords)) return false;
    for (int ca : cArms) {
        if (!collectArmNodes(spec, ca, pNode, fixed, visited)) return false;
        const QString w = specNameLeadWord(ctx, ca, pNode, {});
        if (w.isEmpty()) return false;
        cWords.push_back(w);
    }
    if (fixed.size() + visited.size() != g.nodes.size()) return false;

    if (!oArms.empty()) {
        const QString infix = phosphoroHalInfix(halZ);
        if (infix.isEmpty()) return false;
        if (oArms.size() == 2) {
            if (oWords[0] != oWords[1]) return false;
            return specEmitBalancedName(QStringLiteral("O,O-") + formatMultipliedSub(2, oWords[0]) +
                QStringLiteral(" phosphoro") + infix + QStringLiteral("oselenoate"), outResult);
        }
        return specEmitBalancedName(QStringLiteral("O-") + wrapIfComplex(oWords[0]) +
            QStringLiteral(" phosphorodi") + infix + QStringLiteral("oselenoate"), outResult);
    }
    const QString halWord = halideWordForZ(halZ);
    if (halWord.isEmpty()) return false;
    if (cArms.size() == 1) {
        const QString stem = (dblZ == 34) ? QStringLiteral("phosphonoselenoic di") : QStringLiteral("phosphonothioic di");
        return specEmitBalancedName(wrapIfComplex(cWords[0]) + stem + halWord, outResult);
    }
    if (cWords[0] != cWords[1]) return false;
    const QString stem = (dblZ == 34) ? QStringLiteral("phosphinoselenoic ") : QStringLiteral("phosphinothioic ");
    return specEmitBalancedName(formatMultipliedSub(2, cWords[0]) + stem + halWord, outResult);
}

bool tryNameTelluronylHalideOrAmide(const SpecialtyNamerContext &ctx, IupacResult &outResult) {
    const Graph &g = ctx.g;
    int teNode = -1, oxo0 = -1, oxo1 = -1, xNode = -1, nNode = -1, cCore = -1;
    for (size_t i = 0; i < g.nodes.size(); ++i) {
        const int idx = static_cast<int>(i);
        const GraphNode &tn = g.nodes[i];
        if (tn.atomicNumber != 52 || tn.totalH != 0 || tn.neighbors.size() != 4 ||
            nodeInRings(idx, ctx.localRings)) continue;
        std::vector<int> oxos;
        int xCand = -1, nCand = -1, coreCand = -1;
        bool bad = false;
        for (size_t k = 0; k < tn.neighbors.size(); ++k) {
            const int nb = tn.neighbors[k], ord = tn.bondOrders[k];
            const GraphNode &nn = g.nodes[nb];
            if (specIsTermChalc(nn, ord, 8)) oxos.push_back(nb);
            else if (ord == 1 && nn.atomicNumber == 6 && coreCand < 0) coreCand = nb;
            else if (ord == 1 && isHalogenZ(nn.atomicNumber) && nn.neighbors.size() == 1 &&
                     nn.totalH == 0 && xCand < 0 && nCand < 0) xCand = nb;
            else if (ord == 1 && nn.atomicNumber == 7 && !nodeInRings(nb, ctx.localRings) &&
                     static_cast<int>(nn.neighbors.size()) + nn.totalH == 3 && nCand < 0 && xCand < 0) nCand = nb;
            else { bad = true; break; }
        }
        if (!bad && oxos.size() == 2 && coreCand >= 0 && (xCand >= 0 || nCand >= 0)) {
            if (teNode >= 0) return false;
            teNode = idx; oxo0 = oxos[0]; oxo1 = oxos[1]; xNode = xCand; nNode = nCand; cCore = coreCand;
        }
    }
    if (teNode < 0) return false;

    const std::set<int> fixed = {teNode, oxo0, oxo1, (xNode >= 0) ? xNode : nNode};
    std::set<int> nVisited, coreVisited;
    if (nNode >= 0 && !validateNArms(ctx, nNode, teNode, fixed, nVisited)) return false;
    std::set<int> forbidCore = fixed;
    forbidCore.insert(nVisited.begin(), nVisited.end());
    if (!collectArmNodes({g, ctx.mol, ctx.localRings, false}, cCore, teNode, forbidCore, coreVisited) ||
        4 + nVisited.size() + coreVisited.size() != g.nodes.size()) return false;

    if (xNode >= 0) {
        const QString stem = extractMonoSulfonicStem(buildSulfurProxyName(ctx.mol, g, teNode, {g.nodes[xNode].indigoIdx}, 1));
        const QString hal = halideWordForZ(g.nodes[xNode].atomicNumber);
        return !stem.isEmpty() && !hal.isEmpty() && specEmitBalancedName(stem + QStringLiteral("telluronyl ") + hal, outResult);
    }
    const QString sulf = buildSulfurProxyName(ctx.mol, g, teNode, {}, 0);
    if (!sulf.endsWith(QStringLiteral("sulfonamide")) || sulf.endsWith(QStringLiteral("disulfonamide")) ||
        sulf.endsWith(QStringLiteral("trisulfonamide"))) return false;
    return specEmitBalancedName(sulf.left(sulf.length() - 11) + QStringLiteral("telluronamide"), outResult);
}

bool tryNameTellurenylHalideOrHeavyChalcogenoOxoEster(const SpecialtyNamerContext &ctx, IupacResult &outResult) {
    const Graph &g = ctx.g;
    int teHalNode = -1, xNode = -1, cHalCore = -1;
    int centerNode = -1, brNode = -1, alkNode = -1, cCore = -1;
    std::vector<int> oxoNodes;
    for (size_t i = 0; i < g.nodes.size(); ++i) {
        const int idx = static_cast<int>(i);
        const GraphNode &cn = g.nodes[i];
        const int cz = cn.atomicNumber;
        if (cn.totalH != 0 || nodeInRings(idx, ctx.localRings)) continue;
        if (cz == 52 && cn.neighbors.size() == 2 && cn.bondOrders[0] == 1 && cn.bondOrders[1] == 1) {
            int xCand = -1, cCand = -1;
            for (int nb : cn.neighbors) {
                const GraphNode &nn = g.nodes[nb];
                if (isHalogenZ(nn.atomicNumber) && nn.neighbors.size() == 1 && nn.totalH == 0 && xCand < 0) xCand = nb;
                else if (nn.atomicNumber == 6 && cCand < 0) cCand = nb;
            }
            if (xCand >= 0 && cCand >= 0) {
                if (teHalNode >= 0) return false;
                teHalNode = idx; xNode = xCand; cHalCore = cCand;
            }
        } else if ((cz == 52 || cz == 34) && cn.neighbors.size() == 4) {
            std::vector<int> oxCand;
            int bCand = -1, aCand = -1, ccCand = -1;
            bool bad = false;
            for (size_t k = 0; k < cn.neighbors.size(); ++k) {
                const int nb = cn.neighbors[k], ord = cn.bondOrders[k];
                int cOther = -1;
                if (specIsTermChalc(g.nodes[nb], ord, 8)) oxCand.push_back(nb);
                else if (ord == 1 && bCand < 0 &&
                         ((cz == 52 && (specMatchDivalentArm(g, nb, idx, 16, ctx.localRings, cOther) ||
                                        specMatchDivalentArm(g, nb, idx, 34, ctx.localRings, cOther) ||
                                        specMatchDivalentArm(g, nb, idx, 52, ctx.localRings, cOther))) ||
                          (cz == 34 && specMatchDivalentArm(g, nb, idx, 34, ctx.localRings, cOther)))) {
                    bCand = nb; aCand = cOther;
                } else if (ord == 1 && g.nodes[nb].atomicNumber == 6 && ccCand < 0) {
                    ccCand = nb;
                } else { bad = true; break; }
            }
            if (!bad && oxCand.size() == 2 && bCand >= 0 && ccCand >= 0) {
                if (centerNode >= 0) return false;
                centerNode = idx; oxoNodes = std::move(oxCand); brNode = bCand; alkNode = aCand; cCore = ccCand;
            }
        }
    }

    if (teHalNode >= 0 && centerNode >= 0) return false;
    if (teHalNode >= 0) {
        std::set<int> coreVisited;
        if (!collectArmNodes({g, ctx.mol, ctx.localRings, false}, cHalCore, teHalNode, {teHalNode, xNode}, coreVisited) ||
            2 + coreVisited.size() != g.nodes.size()) return false;
        const QString stem = extractMonoSulfonicStem(
            buildSulfurProxyName(ctx.mol, g, teHalNode, {g.nodes[xNode].indigoIdx}, 2));
        const QString hal = halideWordForZ(g.nodes[xNode].atomicNumber);
        return !stem.isEmpty() && !hal.isEmpty() &&
               specEmitBalancedName(stem + QStringLiteral("tellurenyl ") + hal, outResult);
    }
    if (centerNode < 0 || specAtomHasStereocenter(ctx.mol, g.nodes[centerNode].indigoIdx)) return false;

    std::set<int> fixed = {centerNode, brNode}, armVis, coreVis;
    fixed.insert(oxoNodes.begin(), oxoNodes.end());
    if (!collectArmNodes({g, ctx.mol, ctx.localRings, false}, alkNode, brNode, fixed, armVis)) return false;
    std::set<int> forbidCore = fixed;
    forbidCore.insert(armVis.begin(), armVis.end());
    if (!collectArmNodes({g, ctx.mol, ctx.localRings, true}, cCore, centerNode, forbidCore, coreVis) ||
        4 + armVis.size() + coreVis.size() != g.nodes.size()) return false;

    std::vector<int> rmIdx = {g.nodes[brNode].indigoIdx};
    std::transform(armVis.begin(), armVis.end(), std::back_inserter(rmIdx),
                   [&g](int u) { return g.nodes[u].indigoIdx; });
    const QString alkWord = specNameLeadWord(ctx, alkNode, brNode, {centerNode});
    const QString stem = extractMonoSulfonicStem(buildSulfurProxyName(ctx.mol, g, centerNode, rmIdx, 1));
    if (alkWord.isEmpty() || stem.isEmpty()) return false;
    const int brZ = g.nodes[brNode].atomicNumber;
    const QString loc = (brZ == 16) ? QStringLiteral("S-") : (brZ == 34) ? QStringLiteral("Se-") : QStringLiteral("Te-");
    const QString tail = (g.nodes[centerNode].atomicNumber == 34) ? QStringLiteral("selenonoselenoate")
                       : (brZ == 16) ? QStringLiteral("telluronothioate")
                       : (brZ == 34) ? QStringLiteral("telluronoselenoate")
                                     : QStringLiteral("telluronotelluroate");
    return specEmitBalancedName(loc + wrapIfComplex(alkWord) + QLatin1Char(' ') + stem + tail, outResult);
}

bool tryNameAchiralPnictogenTritelluroite(const SpecialtyNamerContext &ctx, IupacResult &outResult) {
    const Graph &g = ctx.g;
    int mNode = -1, mZ = 0;
    std::vector<ArmPair> arms;
    for (size_t i = 0; i < g.nodes.size(); ++i) {
        const int idx = static_cast<int>(i);
        const GraphNode &mn = g.nodes[i];
        if ((mn.atomicNumber != 15 && mn.atomicNumber != 33 && mn.atomicNumber != 51) ||
            mn.totalH != 0 || mn.neighbors.size() != 3 || nodeInRings(idx, ctx.localRings)) continue;
        std::vector<ArmPair> cand;
        bool bad = false;
        for (size_t k = 0; k < mn.neighbors.size(); ++k) {
            int cOther = -1;
            if (mn.bondOrders[k] != 1 || !specMatchDivalentArm(g, mn.neighbors[k], idx, 52, ctx.localRings, cOther)) {
                bad = true; break;
            }
            cand.push_back({mn.neighbors[k], cOther});
        }
        if (!bad && cand.size() == 3) {
            if (mNode >= 0) return false;
            mNode = idx; mZ = mn.atomicNumber; arms = std::move(cand);
        }
    }
    if (mNode < 0 || specAtomHasStereocenter(ctx.mol, g.nodes[mNode].indigoIdx)) return false;
    std::set<int> fixed = {mNode}, visited;
    for (const auto &a : arms) fixed.insert(a.first);
    std::vector<QString> words;
    if (!collectAndNameArms(ctx, arms, mNode, fixed, visited, words) ||
        fixed.size() + visited.size() != g.nodes.size() || !triListAchiral(words)) return false;
    const QString lead = formatEsterGroupList(words);
    const QString tail = (mZ == 15) ? QStringLiteral(" phosphorotritelluroite")
                       : (mZ == 33) ? QStringLiteral(" arsenotritelluroite")
                                    : QStringLiteral(" antimonotritelluroite");
    return !lead.isEmpty() && specEmitBalancedName(lead + tail, outResult);
}

bool tryNameTellanylboraneOrTritelluroborate(const SpecialtyNamerContext &ctx, IupacResult &outResult) {
    const Graph &g = ctx.g;
    int bNode = -1;
    std::vector<int> cArms;
    std::vector<ArmPair> teArms;
    for (size_t i = 0; i < g.nodes.size(); ++i) {
        const int idx = static_cast<int>(i);
        const GraphNode &bn = g.nodes[i];
        if (bn.atomicNumber != 5 || bn.totalH != 0 || bn.neighbors.size() != 3 ||
            nodeInRings(idx, ctx.localRings)) continue;
        std::vector<int> cCand;
        std::vector<ArmPair> teCand;
        bool bad = false;
        for (size_t k = 0; k < bn.neighbors.size(); ++k) {
            const int nb = bn.neighbors[k];
            int cOther = -1;
            if (bn.bondOrders[k] != 1) { bad = true; break; }
            if (specMatchDivalentArm(g, nb, idx, 52, ctx.localRings, cOther)) teCand.push_back({nb, cOther});
            else if (g.nodes[nb].atomicNumber == 6) cCand.push_back(nb);
            else { bad = true; break; }
        }
        if (!bad && !teCand.empty() && cCand.size() + teCand.size() == 3) {
            if (bNode >= 0) return false;
            bNode = idx; cArms = std::move(cCand); teArms = std::move(teCand);
        }
    }
    if (bNode < 0) return false;
    std::set<int> fixed = {bNode}, visited;
    for (const auto &ta : teArms) fixed.insert(ta.first);
    std::vector<QString> teWords, cWords;
    if (!collectAndNameArms(ctx, teArms, bNode, fixed, visited, teWords)) return false;
    const ArmScanSpec spec{g, ctx.mol, ctx.localRings, false};
    for (int ca : cArms) {
        if (!collectArmNodes(spec, ca, bNode, fixed, visited)) return false;
        const QString w = specNameLeadWord(ctx, ca, bNode, {});
        if (w.isEmpty()) return false;
        cWords.push_back(w);
    }
    if (fixed.size() + visited.size() != g.nodes.size()) return false;

    if (teArms.size() == 3) {
        if (!triListAchiral(teWords)) return false;
        const QString lead = formatEsterGroupList(teWords);
        return !lead.isEmpty() && specEmitBalancedName(lead + QStringLiteral(" tritelluroborate"), outResult);
    }
    std::map<BorKey, int> counts;
    for (const QString &cw : cWords) counts[{cw, false}]++;
    for (const QString &tew : teWords) counts[{wrapIfComplex(tew) + QStringLiteral("tellanyl"), true}]++;
    std::vector<BorItem> items;
    for (const auto &kv : counts) items.push_back({kv.first.first, kv.first.second, kv.second});
    std::sort(items.begin(), items.end(), [](const BorItem &a, const BorItem &b) { return alphaSubLess(a.subName, b.subName); });
    QString prefix;
    for (size_t i = 0; i < items.size(); ++i) {
        const BorItem &it = items[i];
        QString tok;
        if (it.isChalc) tok = (it.count == 1) ? encloseForNesting(it.subName) : (QStringLiteral("bis") + encloseForNesting(it.subName));
        else if (it.count == 1) tok = (i == 0) ? wrapIfComplex(it.subName) : encloseForNesting(it.subName);
        else {
            const QString mTok = formatMultipliedSub(it.count, it.subName);
            if (mTok.isEmpty()) return false;
            const bool endsClose = !prefix.isEmpty() && (prefix.back() == ')' || prefix.back() == ']' || prefix.back() == '}');
            tok = (i == 0 || endsClose) ? mTok : encloseForNesting(mTok);
        }
        if (tok.isEmpty()) return false;
        prefix += tok;
    }
    return !prefix.isEmpty() && specEmitBalancedName(prefix + QStringLiteral("borane"), outResult);
}

} // namespace

bool tryNamePhosphohalideTelluronyl(const SpecialtyNamerContext &ctx, IupacResult &outResult) {
    if (ctx.mol < 0 || !specHasCleanNeutralOrNitroState(ctx.mol, ctx.g)) return false;
    return tryNameAchiralChalcogenophosphorusHalide(ctx, outResult) ||
           tryNameTelluronylHalideOrAmide(ctx, outResult) ||
           tryNameTellurenylHalideOrHeavyChalcogenoOxoEster(ctx, outResult) ||
           tryNameAchiralPnictogenTritelluroite(ctx, outResult) ||
           tryNameTellanylboraneOrTritelluroborate(ctx, outResult);
}

} // namespace specialty_internal
