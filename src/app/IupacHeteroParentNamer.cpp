#include "IupacSpecialtyFunctionalNamer.h"
#include "IupacOniumSaltNamer.h"
#include "IupacIsotopeNamer.h"
#include "NameAssembly.h"
#include <algorithm>
#include <map>
#include <set>
#include <vector>

namespace {

bool isHalOrC(int z) {
    return z == 6 || z == 9 || z == 17 || z == 35 || z == 53;
}

bool nodeInAnyRing(int idx, const std::vector<std::set<int>> &rings) {
    for (const auto &r : rings) {
        if (r.count(idx)) return true;
    }
    return false;
}

bool tryNameRingPhosphane(const HeteroParentInput &in, IupacResult &outResult) {
    if (in.ringCount < 1 || in.hasStereo) return false;
    const Graph &g = in.g;
    int pCount = 0, pNode = -1;
    for (size_t i = 0; i < g.nodes.size(); ++i) {
        if (g.nodes[i].atomicNumber == 15) { pCount++; pNode = static_cast<int>(i); }
    }
    if (pCount != 1 || pNode < 0 || g.nodes[pNode].totalH != 0 || nodeInAnyRing(pNode, in.localRings)) {
        return false;
    }
    std::vector<int> cBranches;
    int oxoNode = -1;
    for (size_t k = 0; k < g.nodes[pNode].neighbors.size(); ++k) {
        const int nb = g.nodes[pNode].neighbors[k];
        const int ord = g.nodes[pNode].bondOrders[k];
        const int nz = g.nodes[nb].atomicNumber;
        if (nz == 6 && ord == 1) cBranches.push_back(nb);
        else if (nz == 8 && ord == 2 && g.nodes[nb].neighbors.size() == 1 &&
                 g.nodes[nb].totalH == 0 && oxoNode == -1) oxoNode = nb;
        else return false;
    }
    if (cBranches.size() != 3) return false;

    std::set<int> allBranchVisited;
    for (int bi = 0; bi < 3; ++bi) {
        std::set<int> comp = {cBranches[bi]};
        std::vector<int> q = {cBranches[bi]};
        for (size_t qi = 0; qi < q.size(); ++qi) {
            const int u = q[qi];
            if (!isHalOrC(g.nodes[u].atomicNumber)) return false;
            for (int v : g.nodes[u].neighbors) {
                if (v == pNode || v == oxoNode || g.nodes[v].atomicNumber == 1) continue;
                if (allBranchVisited.count(v)) return false;
                if (comp.insert(v).second) q.push_back(v);
            }
        }
        allBranchVisited.insert(comp.begin(), comp.end());
    }
    if (allBranchVisited.size() + (oxoNode != -1 ? 2 : 1) != g.nodes.size()) return false;

    std::map<QString, int> subCounts;
    for (int cAttach : cBranches) {
        const QString sName = iupacNameSimpleBranch(g, cAttach, pNode, in.localRings, {pNode}, in.mol);
        if (sName.isEmpty()) return false;
        subCounts[sName]++;
    }
    std::vector<std::pair<QString, int>> sortedSubs(subCounts.begin(), subCounts.end());
    std::sort(sortedSubs.begin(), sortedSubs.end(), [](const auto &a, const auto &b) {
        const QString ka = alphabetizationKey(a.first).toLower();
        const QString kb = alphabetizationKey(b.first).toLower();
        return (ka != kb) ? (ka < kb) : (a.first < b.first);
    });
    QString prefix;
    for (const auto &kv : sortedSubs) {
        const QString &nm = kv.first;
        const int cnt = kv.second;
        const bool isComplex = nm.contains('-') || nm.contains('(') || nm.contains('[') || nm.contains('{');
        const QString wrapped = isComplex ? wrapComplexTokenForInsertion(nm) : nm;
        if (cnt == 1) {
            prefix += wrapped;
        } else {
            const QString mult = isComplex ? isoMultiPrefix(static_cast<size_t>(cnt)) : multiPrefix(cnt);
            if (mult.isEmpty()) return false;
            prefix += mult + wrapped;
        }
    }
    const QString fullName = prefix + QStringLiteral("phosphane") +
                             ((oxoNode != -1) ? QStringLiteral(" oxide") : QString());
    if (prefix.isEmpty() || !hasBalancedDelimiters(fullName)) return false;
    outResult = {true, fullName, QString()};
    return true;
}

bool tryNameDiarylDichalcogenide(const HeteroParentInput &in, IupacResult &outResult) {
    if (in.ringCount < 2 || in.hasStereo) return false;
    const Graph &g = in.g;
    std::vector<int> nonCHalNodes;
    for (size_t i = 0; i < g.nodes.size(); ++i) {
        if (!isHalOrC(g.nodes[i].atomicNumber)) nonCHalNodes.push_back(static_cast<int>(i));
    }
    if (nonCHalNodes.size() != 2) return false;
    const int x1 = nonCHalNodes[0], x2 = nonCHalNodes[1];
    const int xz = g.nodes[x1].atomicNumber;
    if ((xz != 16 && xz != 34 && xz != 52) || g.nodes[x2].atomicNumber != xz ||
        g.nodes[x1].totalH != 0 || g.nodes[x2].totalH != 0 ||
        g.nodes[x1].neighbors.size() != 2 || g.nodes[x2].neighbors.size() != 2 ||
        nodeInAnyRing(x1, in.localRings) || nodeInAnyRing(x2, in.localRings)) {
        return false;
    }
    int x1OtherC = -1, x2OtherC = -1;
    bool x1HasX2 = false, x2HasX1 = false;
    for (size_t k = 0; k < g.nodes[x1].neighbors.size(); ++k) {
        if (g.nodes[x1].bondOrders[k] != 1) continue;
        const int nb = g.nodes[x1].neighbors[k];
        if (nb == x2) x1HasX2 = true;
        else if (g.nodes[nb].atomicNumber == 6) x1OtherC = nb;
    }
    for (size_t k = 0; k < g.nodes[x2].neighbors.size(); ++k) {
        if (g.nodes[x2].bondOrders[k] != 1) continue;
        const int nb = g.nodes[x2].neighbors[k];
        if (nb == x1) x2HasX1 = true;
        else if (g.nodes[nb].atomicNumber == 6) x2OtherC = nb;
    }
    if (!x1HasX2 || !x2HasX1 || x1OtherC < 0 || x2OtherC < 0 || x1OtherC == x2OtherC) return false;

    std::vector<std::set<int>> comps(2);
    const int starts[2] = {x1OtherC, x2OtherC};
    const int blocks[2] = {x1, x2};
    for (int bi = 0; bi < 2; ++bi) {
        std::vector<int> q = {starts[bi]};
        comps[bi].insert(starts[bi]);
        for (size_t qi = 0; qi < q.size(); ++qi) {
            const int u = q[qi];
            if (!isHalOrC(g.nodes[u].atomicNumber)) return false;
            for (int v : g.nodes[u].neighbors) {
                if (v == blocks[bi] || g.nodes[v].atomicNumber <= 1) continue;
                if (v == x1 || v == x2 || comps[1 - bi].count(v)) return false;
                if (comps[bi].insert(v).second) q.push_back(v);
            }
        }
    }
    bool b0HasRing = false, b1HasRing = false;
    for (const auto &r : in.localRings) {
        for (int rn : r) {
            if (comps[0].count(rn)) b0HasRing = true;
            if (comps[1].count(rn)) b1HasRing = true;
        }
    }
    if (!b0HasRing || !b1HasRing || comps[0].size() + comps[1].size() + 2 != g.nodes.size()) return false;

    const QString n0 = iupacNameSimpleBranch(g, x1OtherC, x1, in.localRings, {x1, x2}, in.mol);
    const QString n1 = iupacNameSimpleBranch(g, x2OtherC, x2, in.localRings, {x1, x2}, in.mol);
    if (n0.isEmpty() || n1.isEmpty()) return false;
    const QString stem = (xz == 16) ? QStringLiteral("disulfane")
                                    : ((xz == 34) ? QStringLiteral("diselane") : QStringLiteral("ditellane"));
    QString fullName;
    if (n0 == n1) {
        const bool isComplex = n0.contains('-') || n0.contains('(') || n0.contains('[') || n0.contains('{');
        fullName = QStringLiteral("1,2-") +
                   (isComplex ? (QStringLiteral("bis") + iupacEncloseForParenNesting(n0)) : (QStringLiteral("di") + n0)) +
                   stem;
    } else {
        std::vector<QString> subs = {n0, n1};
        std::sort(subs.begin(), subs.end(), [](const QString &a, const QString &b) {
            const QString ka = alphabetizationKey(a).toLower();
            const QString kb = alphabetizationKey(b).toLower();
            return (ka != kb) ? (ka < kb) : (a < b);
        });
        auto fmtSub = [](const QString &s) {
            const bool cplx = s.contains('-') || s.contains('(') || s.contains('[') || s.contains('{');
            return cplx ? iupacEncloseForParenNesting(s) : s;
        };
        fullName = QString("1-%1-2-%2%3").arg(fmtSub(subs[0]), fmtSub(subs[1]), stem);
    }
    if (!hasBalancedDelimiters(fullName)) return false;
    outResult = {true, fullName, QString()};
    return true;
}

bool tryNameAchiralSulfoximine(const HeteroParentInput &in, IupacResult &outResult) {
    if (in.hasStereo) return false;
    const Graph &g = in.g;
    int sNode = -1, oNode = -1, nNode = -1;
    for (size_t i = 0; i < g.nodes.size(); ++i) {
        const int z = g.nodes[i].atomicNumber;
        if (isHalOrC(z)) continue;
        if (z == 16 && sNode == -1) sNode = static_cast<int>(i);
        else if (z == 8 && oNode == -1) oNode = static_cast<int>(i);
        else if (z == 7 && nNode == -1) nNode = static_cast<int>(i);
        else return false;
    }
    if (sNode < 0 || oNode < 0 || nNode < 0 || g.nodes[sNode].totalH != 0 ||
        g.nodes[sNode].neighbors.size() != 4 || nodeInAnyRing(sNode, in.localRings)) {
        return false;
    }
    bool hasDblO = false, hasDblNH = false;
    std::vector<int> cArms;
    for (size_t k = 0; k < g.nodes[sNode].neighbors.size(); ++k) {
        const int nb = g.nodes[sNode].neighbors[k];
        const int ord = g.nodes[sNode].bondOrders[k];
        if (nb == oNode && ord == 2 && g.nodes[oNode].neighbors.size() == 1 && g.nodes[oNode].totalH == 0) {
            hasDblO = true;
        } else if (nb == nNode && ord == 2 && g.nodes[nNode].neighbors.size() == 1 && g.nodes[nNode].totalH == 1) {
            hasDblNH = true;
        } else if (g.nodes[nb].atomicNumber == 6 && ord == 1) {
            cArms.push_back(nb);
        } else {
            return false;
        }
    }
    if (!hasDblO || !hasDblNH || cArms.size() != 2) return false;

    std::vector<std::set<int>> comps(2);
    for (int bi = 0; bi < 2; ++bi) {
        if (comps[1 - bi].count(cArms[bi])) return false;
        std::vector<int> q = {cArms[bi]};
        comps[bi].insert(cArms[bi]);
        for (size_t qi = 0; qi < q.size(); ++qi) {
            const int u = q[qi];
            if (!isHalOrC(g.nodes[u].atomicNumber)) return false;
            for (int v : g.nodes[u].neighbors) {
                if (v == sNode || g.nodes[v].atomicNumber <= 1) continue;
                if (v == oNode || v == nNode || comps[1 - bi].count(v)) return false;
                if (comps[bi].insert(v).second) q.push_back(v);
            }
        }
    }
    if (comps[0].size() + comps[1].size() + 3 != g.nodes.size()) return false;

    const QString n0 = iupacNameSimpleBranch(g, cArms[0], sNode, in.localRings, {sNode}, in.mol);
    const QString n1 = iupacNameSimpleBranch(g, cArms[1], sNode, in.localRings, {sNode}, in.mol);
    if (n0.isEmpty() || n1.isEmpty()) return false;
    QString fullName;
    if (n0 == n1) {
        const bool isComplex = n0.contains('-') || n0.contains('(') || n0.contains('[') || n0.contains('{');
        fullName = QStringLiteral("imino") +
                   (isComplex ? (QStringLiteral("bis") + iupacEncloseForParenNesting(n0)) : (QStringLiteral("di") + n0)) +
                   QStringLiteral("-lambda6-sulfanone");
    } else {
        std::vector<QString> subs = {n0, n1};
        std::sort(subs.begin(), subs.end(), [](const QString &a, const QString &b) {
            const QString ka = alphabetizationKey(a).toLower();
            const QString kb = alphabetizationKey(b).toLower();
            return (ka != kb) ? (ka < kb) : (a < b);
        });
        fullName = QStringLiteral("imino") + iupacEncloseForParenNesting(subs[0]) +
                   iupacEncloseForParenNesting(subs[1]) + QStringLiteral("-lambda6-sulfanone");
    }
    if (!hasBalancedDelimiters(fullName)) return false;
    outResult = {true, fullName, QString()};
    return true;
}

bool collectOrganosiliconBranch(const Graph &g,
                                int startNode,
                                int siNode,
                                std::set<int> &allVisited,
                                bool isAlkoxy) {
    if (isAlkoxy) allVisited.insert(startNode);
    int seed = startNode;
    if (isAlkoxy) {
        const GraphNode &nn = g.nodes[startNode];
        seed = -1;
        for (size_t m = 0; m < nn.neighbors.size(); ++m) {
            const int on = nn.neighbors[m];
            if (on != siNode && g.nodes[on].atomicNumber == 6 && nn.bondOrders[m] == 1) seed = on;
        }
        if (seed < 0 || allVisited.count(seed)) return false;
    }
    std::set<int> bSet = {seed};
    std::vector<int> q = {seed};
    for (size_t qi = 0; qi < q.size(); ++qi) {
        const int u = q[qi];
        if (!isHalOrC(g.nodes[u].atomicNumber)) return false;
        for (int v : g.nodes[u].neighbors) {
            if ((isAlkoxy && v == startNode) || (!isAlkoxy && v == siNode) || g.nodes[v].atomicNumber <= 1) continue;
            if (bSet.count(v)) continue;
            if (v == siNode || allVisited.count(v)) return false;
            bSet.insert(v);
            q.push_back(v);
        }
    }
    allVisited.insert(bSet.begin(), bSet.end());
    return true;
}

bool tryNameOrganosilicon(const HeteroParentInput &in, IupacResult &outResult) {
    const Graph &g = in.g;
    int siCount = 0, siNode = -1, cCount = 0;
    for (size_t i = 0; i < g.nodes.size(); ++i) {
        const int z = g.nodes[i].atomicNumber;
        if (z == 14) { siCount++; siNode = static_cast<int>(i); }
        else if (z == 6) cCount++;
    }
    if (siCount == 0) return false;

    outResult = {false, QString(), QStringLiteral("Unsupported element (Z=14) for Phase 1.")};
    if (cCount >= 1 && !in.hasStereo &&
        (tryNameExtendedOrganosilicon(in, outResult) || tryNameSilylEsterFromHetero(in, outResult))) {
        return true;
    }
    if (siCount != 1 || siNode < 0 || cCount < 1 || in.hasStereo || nodeInAnyRing(siNode, in.localRings)) {
        return true;
    }
    const GraphNode &si = g.nodes[siNode];
    if (si.neighbors.empty() || static_cast<int>(si.neighbors.size()) + si.totalH != 4) return true;
    for (int ord : si.bondOrders) { if (ord != 1) return true; }

    int ohCount = 0;
    std::map<QString, int> subCounts;
    std::set<int> allBranchVisited;
    for (int nb : si.neighbors) {
        const GraphNode &nn = g.nodes[nb];
        if (allBranchVisited.count(nb)) return true;
        if (nn.atomicNumber == 8 && nn.neighbors.size() == 1 && nn.totalH >= 1) {
            ohCount++;
            allBranchVisited.insert(nb);
        } else if (isHalOrC(nn.atomicNumber) && nn.atomicNumber != 6 &&
                   nn.neighbors.size() == 1 && nn.totalH == 0) {
            subCounts[iupacHalogenPrefix(nn.atomicNumber)]++;
            allBranchVisited.insert(nb);
        } else if ((nn.atomicNumber == 8 && nn.neighbors.size() == 2 && nn.totalH == 0) ||
                   nn.atomicNumber == 6) {
            const bool isAlk = (nn.atomicNumber == 8);
            if (!collectOrganosiliconBranch(g, nb, siNode, allBranchVisited, isAlk)) return true;
            const QString sName = iupacNameSimpleBranch(g, nb, siNode, in.localRings, {siNode}, in.mol);
            if (sName.isEmpty()) return true;
            subCounts[sName]++;
        } else {
            return true;
        }
    }
    if (ohCount <= 3 && allBranchVisited.size() + 1 == g.nodes.size()) {
        QString stem;
        switch (ohCount) {
            case 0: stem = QStringLiteral("silane"); break;
            case 1: stem = QStringLiteral("silanol"); break;
            case 2: stem = QStringLiteral("silanediol"); break;
            case 3: stem = QStringLiteral("silanetriol"); break;
            default: break;
        }
        if (!stem.isEmpty()) {
            const QString prefix = iupacFormatMononuclearPrefix(subCounts);
            const QString fullName = prefix + stem;
            if (!prefix.isEmpty() && hasBalancedDelimiters(fullName)) {
                outResult = {true, fullName, QString()};
            }
        }
    }
    return true;
}

bool tryNameCyanamide(const HeteroParentInput &in, IupacResult &outResult) {
    if (in.hasStereo) return false;
    const Graph &g = in.g;
    int countN = 0;
    for (const auto &n : g.nodes) {
        if (n.atomicNumber == 7) countN++;
        else if (!isHalOrC(n.atomicNumber)) return false;
    }
    if (countN != 2) return false;

    int cNit = -1, nTerm = -1, nCore = -1;
    for (size_t i = 0; i < g.nodes.size(); ++i) {
        const GraphNode &cn = g.nodes[i];
        if (cn.atomicNumber != 6 || cn.totalH != 0 || cn.neighbors.size() != 2) continue;
        int tCand = -1, cCand = -1;
        for (size_t k = 0; k < cn.neighbors.size(); ++k) {
            const int nb = cn.neighbors[k];
            const int ord = cn.bondOrders[k];
            if (g.nodes[nb].atomicNumber == 7 && ord == 3 && g.nodes[nb].neighbors.size() == 1 && g.nodes[nb].totalH == 0) {
                tCand = nb;
            } else if (g.nodes[nb].atomicNumber == 7 && ord == 1 &&
                       static_cast<int>(g.nodes[nb].neighbors.size()) + g.nodes[nb].totalH == 3) {
                cCand = nb;
            }
        }
        if (tCand >= 0 && cCand >= 0) { cNit = static_cast<int>(i); nTerm = tCand; nCore = cCand; break; }
    }
    if (cNit < 0 || nodeInAnyRing(cNit, in.localRings) || nodeInAnyRing(nCore, in.localRings)) return false;

    std::vector<int> cArms;
    for (size_t k = 0; k < g.nodes[nCore].neighbors.size(); ++k) {
        const int nb = g.nodes[nCore].neighbors[k];
        if (nb == cNit || g.nodes[nb].atomicNumber <= 1) continue;
        if (g.nodes[nb].atomicNumber != 6 || g.nodes[nCore].bondOrders[k] != 1) return false;
        cArms.push_back(nb);
    }
    if (cArms.size() > 2) return false;
    if (cArms.empty() && g.nodes.size() == 3) {
        outResult = {true, QStringLiteral("cyanamide"), QString()};
        return true;
    }
    if (cArms.empty()) return false;

    std::set<int> allBranchVisited;
    std::map<QString, int> subCounts;
    for (int cAttach : cArms) {
        if (allBranchVisited.count(cAttach)) return false;
        std::set<int> bSet = {cAttach};
        std::vector<int> q = {cAttach};
        for (size_t qi = 0; qi < q.size(); ++qi) {
            const int u = q[qi];
            if (!isHalOrC(g.nodes[u].atomicNumber)) return false;
            for (int v : g.nodes[u].neighbors) {
                if (v == nCore || g.nodes[v].atomicNumber <= 1 || bSet.count(v)) continue;
                if (v == cNit || v == nTerm || allBranchVisited.count(v)) return false;
                bSet.insert(v);
                q.push_back(v);
            }
        }
        allBranchVisited.insert(bSet.begin(), bSet.end());
        const QString sName = iupacNameSimpleBranch(g, cAttach, nCore, in.localRings, {nCore, cNit}, in.mol);
        if (sName.isEmpty()) return false;
        subCounts[sName]++;
    }
    if (allBranchVisited.size() + 3 != g.nodes.size()) return false;
    const QString prefix = iupacFormatMononuclearPrefix(subCounts);
    const QString fullName = prefix + QStringLiteral("cyanamide");
    if (prefix.isEmpty() || !hasBalancedDelimiters(fullName)) return false;
    outResult = {true, fullName, QString()};
    return true;
}

} // namespace

bool tryNameEarlyHeteroFunctionalParent(const HeteroParentInput &in, IupacResult &outResult) {
    if (tryNameRingPhosphane(in, outResult)) return true;
    if (tryNameDiarylDichalcogenide(in, outResult)) return true;
    if (tryNameAchiralSulfoximine(in, outResult)) return true;
    if (tryNameOrganosilicon(in, outResult)) return true;
    if (tryNameCyanamide(in, outResult)) return true;
    return false;
}
