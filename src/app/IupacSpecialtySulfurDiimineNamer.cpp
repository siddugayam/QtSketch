#include "IupacSpecialtyInternal.h"
#include "NameAssembly.h"
#include "indigo.h"
#include <QRegularExpression>
#include <QStringList>
#include <algorithm>
#include <map>

namespace specialty_internal {

static QString tokAlphaKey(const QString &tok) {
    QString s = tok;
    static const QRegularExpression reLeadLoc(QStringLiteral("^((?:\\d+[a-z]?|N'?)(?:,(?:\\d+[a-z]?|N'?))*)-"));
    const auto lm = reLeadLoc.match(s);
    bool multiLoc = false;
    if (lm.hasMatch()) {
        multiLoc = lm.captured(1).contains(',');
        s = s.mid(lm.capturedLength());
    }
    if (multiLoc) {
        static const QRegularExpression reMult(QStringLiteral(
            "^(?:tetrakis|pentakis|hexakis|heptakis|octakis|nonakis|decakis|bis|tris|"
            "heptadeca|hexadeca|pentadeca|tetradeca|trideca|dodeca|undeca|octadeca|nonadeca|icosa|"
            "hepta|hexa|penta|tetra|nona|octa|deca|tri|di)"));
        const auto mm = reMult.match(s);
        if (mm.hasMatch() && mm.capturedLength() < s.length()) s = s.mid(mm.capturedLength());
    }
    return cleanAlphaKey(s);
}

static QStringList tokenizeLeadPrefixes(const QString &prefixSpan) {
    QString span = prefixSpan;
    while (span.endsWith('-')) span.chop(1);
    QStringList tokens;
    int start = 0, depth = 0;
    for (int i = 0; i < span.length(); ++i) {
        const QChar c = span[i];
        if (c == '(' || c == '[' || c == '{') depth++;
        else if (c == ')' || c == ']' || c == '}') depth = std::max(0, depth - 1);
        else if (c == '-' && depth == 0 && i > start &&
                 (span[i - 1].isLetter() || span[i - 1] == ')' || span[i - 1] == ']' || span[i - 1] == '}')) {
            tokens.append(span.mid(start, i - start));
            start = i + 1;
        }
    }
    if (start < span.length()) tokens.append(span.mid(start));
    return tokens;
}

QString specMergeLeadAndNSubsBeforeTail(const QString &leadSpan,
                                        const QStringList &addedSubTokens,
                                        const QString &parentTail) {
    static const QRegularExpression reHydroTok(QStringLiteral(
        "^\\d+[a-z]?(?:,\\d+[a-z]?)*-(?:di|tri|tetra|penta|hexa|hepta|octa|nona|deca|undeca|dodeca|tetradeca)?hydro$"));
    static const QRegularExpression reIndHTok(QStringLiteral(
        "^\\d+[a-z]?H(?:,\\d+[a-z]?H)*$"));
    QStringList subTokens, nonDetachTokens;
    for (const QString &tok : tokenizeLeadPrefixes(leadSpan)) {
        if (reHydroTok.match(tok).hasMatch() || reIndHTok.match(tok).hasMatch()) {
            nonDetachTokens.append(tok);
        } else {
            subTokens.append(tok);
        }
    }
    subTokens.append(addedSubTokens);
    std::sort(subTokens.begin(), subTokens.end(), [](const QString &a, const QString &b) {
        const QString ka = tokAlphaKey(a);
        const QString kb = tokAlphaKey(b);
        return (ka != kb) ? (ka < kb) : (a < b);
    });
    QStringList finalTokens = subTokens;
    finalTokens.append(nonDetachTokens);
    if (finalTokens.isEmpty()) return parentTail;
    const bool needSep = !parentTail.isEmpty() &&
                         (parentTail[0].isDigit() || reIndHTok.match(finalTokens.back()).hasMatch());
    return finalTokens.join('-') + (needSep ? QStringLiteral("-") : QString()) + parentTail;
}

bool tryNameSulfonimidamide(const SpecialtyNamerContext &ctx, IupacResult &outResult) {
    const Graph &g = ctx.g;
    if (ctx.mol < 0) return false;
    int sNode = -1;
    for (size_t i = 0; i < g.nodes.size(); ++i) {
        const GraphNode &sn = g.nodes[i];
        if (sn.atomicNumber == 16 && sn.totalH == 0 && sn.neighbors.size() == 4 &&
            !nodeInRings(static_cast<int>(i), ctx.localRings)) {
            if (sNode >= 0) return false;
            sNode = static_cast<int>(i);
        }
    }
    if (sNode < 0) return false;

    int oNode = -1, nImino = -1, nAmino = -1, cCore = -1;
    for (size_t k = 0; k < g.nodes[sNode].neighbors.size(); ++k) {
        const int nb = g.nodes[sNode].neighbors[k];
        const int ord = g.nodes[sNode].bondOrders[k];
        const GraphNode &nn = g.nodes[nb];
        if (nn.atomicNumber == 8 && ord == 2 && nn.neighbors.size() == 1 && nn.totalH == 0 && oNode < 0) {
            oNode = nb;
        } else if (nn.atomicNumber == 7 && ord == 2 && !nodeInRings(nb, ctx.localRings) &&
                   static_cast<int>(nn.neighbors.size()) + nn.totalH == 2 && nImino < 0) {
            nImino = nb;
        } else if (nn.atomicNumber == 7 && ord == 1 && !nodeInRings(nb, ctx.localRings) &&
                   static_cast<int>(nn.neighbors.size()) + nn.totalH == 3 && nAmino < 0) {
            nAmino = nb;
        } else if (nn.atomicNumber == 6 && ord == 1 && cCore < 0) {
            cCore = nb;
        } else {
            return false;
        }
    }
    if (oNode < 0 || nImino < 0 || nAmino < 0 || cCore < 0) return false;

    auto collectNCarbonArms = [&](int nNode, size_t maxArms, std::vector<int> &arms) -> bool {
        for (size_t k = 0; k < g.nodes[nNode].neighbors.size(); ++k) {
            const int nb = g.nodes[nNode].neighbors[k];
            if (nb == sNode || g.nodes[nb].atomicNumber <= 1) continue;
            if (g.nodes[nb].atomicNumber != 6 || g.nodes[nNode].bondOrders[k] != 1) return false;
            arms.push_back(nb);
        }
        return arms.size() <= maxArms;
    };
    std::vector<int> iminoArms, aminoArms;
    if (!collectNCarbonArms(nImino, 1, iminoArms) || !collectNCarbonArms(nAmino, 2, aminoArms)) return false;

    const std::set<int> coreSet = {sNode, oNode, nImino, nAmino};
    std::set<int> coreVisited, nVisited;
    if (!collectCHalogenBranch(g, cCore, sNode, coreSet, coreVisited)) return false;
    for (int a : iminoArms) {
        if (!collectCHalogenBranch(g, a, nImino, coreSet, nVisited)) return false;
        for (int v : nVisited) { if (coreVisited.count(v)) return false; }
    }
    for (int a : aminoArms) {
        if (!collectCHalogenBranch(g, a, nAmino, coreSet, nVisited)) return false;
        for (int v : nVisited) { if (coreVisited.count(v)) return false; }
    }
    if (coreVisited.size() + nVisited.size() + 4 != g.nodes.size()) return false;

    // Build an unsubstituted -S(=O)2-NH2 proxy so existing parent naming handles rings and branched chains.
    std::vector<int> remIndigo = {g.nodes[nImino].indigoIdx, g.nodes[nAmino].indigoIdx};
    for (int ni : nVisited) remIndigo.push_back(g.nodes[ni].indigoIdx);
    const int probe = indigoClone(ctx.mol);
    if (probe < 0) return false;
    const int sHandle = indigoGetAtom(probe, g.nodes[sNode].indigoIdx);
    if (sHandle < 0 || !specRemoveAtomsWithExplicitH(probe, remIndigo)) {
        if (sHandle >= 0) indigoFree(sHandle);
        indigoFree(probe);
        return false;
    }
    const int newO = indigoAddAtom(probe, "O");
    const int newN = indigoAddAtom(probe, "N");
    const int bO = (newO >= 0 && newN >= 0) ? indigoAddBond(sHandle, newO, 2) : -1;
    const int bN = (bO >= 0) ? indigoAddBond(sHandle, newN, 1) : -1;
    if (bO >= 0) indigoFree(bO);
    if (bN >= 0) indigoFree(bN);
    if (newO >= 0) indigoFree(newO);
    if (newN >= 0) indigoFree(newN);
    indigoFree(sHandle);
    if (bO < 0 || bN < 0) {
        indigoFree(probe);
        return false;
    }
    const IupacResult baseRes = IupacNamer::generateName(probe);
    indigoFree(probe);
    if (!baseRes.success || !baseRes.name.endsWith(QStringLiteral("sulfonamide")) ||
        baseRes.name.endsWith(QStringLiteral("disulfonamide"))) {
        return false;
    }
    const QString baseStem = baseRes.name.left(baseRes.name.length() - 11) + QStringLiteral("sulfonimidamide");
    if (iminoArms.empty() && aminoArms.empty()) {
        outResult = {true, baseStem, QString()};
        return hasBalancedDelimiters(baseStem);
    }

    std::map<QString, std::vector<QString>> subToNLocs;
    for (int ca : aminoArms) {
        const QString s = normalizeSubstituentEnclosure(ctx.nameBranch(ca, nAmino, {nAmino, sNode}));
        if (s.isEmpty()) return false;
        subToNLocs[s].push_back(QStringLiteral("N"));
    }
    const QString iminoLoc = aminoArms.empty() ? QStringLiteral("N") : QStringLiteral("N'");
    for (int ca : iminoArms) {
        const QString s = normalizeSubstituentEnclosure(ctx.nameBranch(ca, nImino, {nImino, sNode}));
        if (s.isEmpty()) return false;
        subToNLocs[s].push_back(iminoLoc);
    }

    static const QRegularExpression reParentTail(QStringLiteral(
        "((?:cyclo(?:prop|but|pent|hex|hept|oct|non|dec|undec|dodec)(?:an|a-\\d[\\d,]*-(?:di|tri|tetra)?(?:en|yn)|-\\d+-(?:en|yn)|en|yn)e?|"
        "benzene|naphthalene|anthracene|phenanthrene|indene|fluorene|pyrene|azulene|adamantane|"
        "(?:(?:bi|tri|tetra)?cyclo\\[[^\\]]+\\]|(?:di|tri)?spiro\\[[^\\]]+\\])?"
        "(?:meth|eth|prop|but|pent|hex|hept|oct|non|dec|undec|dodec|tridec|tetradec|pentadec|hexadec|heptadec|octadec|nonadec|icos)"
        "(?:an|a-\\d[\\d,]*-(?:di|tri|tetra)?(?:en|yn)|-\\d+-(?:en|yn)|en|yn)e?)"
        "(?:-\\d+-)?sulfonimidamide)$"));
    const auto tailMatch = reParentTail.match(baseStem);
    if (!tailMatch.hasMatch()) return false;
    const int splitPos = tailMatch.capturedStart(1);
    const QString parentTail = baseStem.mid(splitPos);
    QStringList nSubTokens;
    for (const auto &kv : subToNLocs) {
        QStringList locs;
        for (const QString &l : kv.second) locs.append(l);
        const QString subTok = formatMultipliedSub(static_cast<int>(locs.size()), kv.first);
        if (subTok.isEmpty()) return false;
        nSubTokens.append(locs.join(',') + QLatin1Char('-') + subTok);
    }
    const QString fullName = specMergeLeadAndNSubsBeforeTail(baseStem.left(splitPos), nSubTokens, parentTail);
    if (!hasBalancedDelimiters(fullName)) return false;
    outResult = {true, fullName, QString()};
    return true;
}

bool tryNameThiocarbonateOrThiocarbamate(const SpecialtyNamerContext &ctx, IupacResult &outResult) {
    const Graph &g = ctx.g;
    int cThio = -1, sOxo = -1, h1 = -1, h2 = -1;
    for (size_t i = 0; i < g.nodes.size(); ++i) {
        const GraphNode &cn = g.nodes[i];
        if (cn.atomicNumber != 6 || cn.totalH != 0 || cn.neighbors.size() != 3 ||
            nodeInRings(static_cast<int>(i), ctx.localRings)) {
            continue;
        }
        int sCand = -1;
        std::vector<int> arms;
        for (size_t k = 0; k < cn.neighbors.size(); ++k) {
            const int nb = cn.neighbors[k];
            const int ord = cn.bondOrders[k];
            const GraphNode &nn = g.nodes[nb];
            if (ord == 2 && nn.atomicNumber == 16 && nn.neighbors.size() == 1 && nn.totalH == 0 && sCand < 0) {
                sCand = nb;
            } else if (ord == 1 && !nodeInRings(nb, ctx.localRings) &&
                       (nn.atomicNumber == 7 || nn.atomicNumber == 8 || nn.atomicNumber == 16)) {
                arms.push_back(nb);
            }
        }
        if (sCand >= 0 && arms.size() == 2) {
            const int z1 = g.nodes[arms[0]].atomicNumber;
            const int z2 = g.nodes[arms[1]].atomicNumber;
            if ((z1 == 7 && z2 == 7) || (z1 == 8 && z2 == 8)) continue;
            cThio = static_cast<int>(i);
            sOxo = sCand;
            h1 = arms[0];
            h2 = arms[1];
            break;
        }
    }
    if (cThio < 0) return false;

    const std::set<int> forbidden = {cThio, sOxo, h1, h2};
    std::set<int> visited;
    std::vector<QString> oNames, sNames, nSubs;
    auto parseArm = [&](int hNode) -> bool {
        const GraphNode &hn = g.nodes[hNode];
        if (hn.atomicNumber == 8 || hn.atomicNumber == 16) {
            if (hn.totalH != 0 || hn.neighbors.size() != 2 || hn.bondOrders[0] != 1 || hn.bondOrders[1] != 1) return false;
            const int cArm = (hn.neighbors[0] == cThio) ? hn.neighbors[1] : hn.neighbors[0];
            if (!collectCHalogenBranch(g, cArm, hNode, forbidden, visited)) return false;
            const QString nm = normalizeSubstituentEnclosure(ctx.nameBranch(cArm, hNode, {hNode, cThio}));
            if (nm.isEmpty()) return false;
            if (hn.atomicNumber == 8) oNames.push_back(nm);
            else sNames.push_back(nm);
            return true;
        }
        if (static_cast<int>(hn.neighbors.size()) + hn.totalH != 3) return false;
        std::vector<int> cArms;
        for (size_t k = 0; k < hn.neighbors.size(); ++k) {
            const int nb = hn.neighbors[k];
            if (nb == cThio || g.nodes[nb].atomicNumber <= 1) continue;
            if (hn.bondOrders[k] != 1 || !collectCHalogenBranch(g, nb, hNode, forbidden, visited)) return false;
            cArms.push_back(nb);
        }
        if (cArms.size() > 2) return false;
        for (int ca : cArms) {
            const QString nm = normalizeSubstituentEnclosure(ctx.nameBranch(ca, hNode, {hNode, cThio}));
            if (nm.isEmpty()) return false;
            nSubs.push_back(nm);
        }
        return true;
    };
    if (!parseArm(h1) || !parseArm(h2) || visited.size() + 4 != g.nodes.size()) return false;

    const int z1 = g.nodes[h1].atomicNumber;
    const int z2 = g.nodes[h2].atomicNumber;
    QString fullName;
    if ((z1 == 8 && z2 == 16) || (z1 == 16 && z2 == 8)) {
        fullName = QStringLiteral("O-") + wrapIfComplex(oNames[0]) +
                   QStringLiteral(" S-") + wrapIfComplex(sNames[0]) + QStringLiteral(" carbonodithioate");
    } else if (z1 == 16 && z2 == 16) {
        if (sNames[0] == sNames[1]) {
            fullName = formatMultipliedSub(2, sNames[0]) + QStringLiteral(" carbonotrithioate");
        } else {
            if (alphaSubLess(sNames[1], sNames[0])) std::swap(sNames[0], sNames[1]);
            fullName = wrapIfComplex(sNames[0]) + QLatin1Char(' ') + wrapIfComplex(sNames[1]) +
                       QStringLiteral(" carbonotrithioate");
        }
    } else {
        QString nPrefix;
        if (nSubs.size() == 1) {
            nPrefix = QStringLiteral("N-") + wrapIfComplex(nSubs[0]);
        } else if (nSubs.size() == 2) {
            if (nSubs[0] == nSubs[1]) {
                nPrefix = QStringLiteral("N,N-") + formatMultipliedSub(2, nSubs[0]);
            } else {
                if (alphaSubLess(nSubs[1], nSubs[0])) std::swap(nSubs[0], nSubs[1]);
                nPrefix = QStringLiteral("N-") + wrapIfComplex(nSubs[0]) +
                          QStringLiteral("-N-") + wrapIfComplex(nSubs[1]);
            }
        }
        if (!oNames.empty()) {
            fullName = QStringLiteral("O-") + wrapIfComplex(oNames[0]) + QLatin1Char(' ') +
                       nPrefix + QStringLiteral("carbamothioate");
        } else {
            fullName = wrapIfComplex(sNames[0]) + QLatin1Char(' ') +
                       nPrefix + QStringLiteral("carbamodithioate");
        }
    }
    if (fullName.isEmpty() || !hasBalancedDelimiters(fullName)) return false;
    outResult = {true, fullName, QString()};
    return true;
}

static bool collectCarbodiimideBranch(const SpecialtyNamerContext &ctx,
                                      int startC,
                                      int attachN,
                                      const std::set<int> &forbidden,
                                      std::set<int> &outVisited) {
    const Graph &g = ctx.g;
    if (!isValidIdx(g, startC) || g.nodes[startC].atomicNumber != 6) return false;
    if (forbidden.count(startC) || outVisited.count(startC)) return false;
    std::set<int> local = {startC};
    std::vector<int> q = {startC};
    for (size_t qi = 0; qi < q.size(); ++qi) {
        const int u = q[qi];
        const GraphNode &un = g.nodes[u];
        const int uz = un.atomicNumber;
        if (uz == 8) {
            if (un.totalH != 0 || un.neighbors.size() != 2 || un.bondOrders[0] != 1 || un.bondOrders[1] != 1 ||
                g.nodes[un.neighbors[0]].atomicNumber != 6 || g.nodes[un.neighbors[1]].atomicNumber != 6) {
                return false;
            }
        } else if (uz == 7) {
            if (!nodeInRings(u, ctx.localRings)) {
                if (static_cast<int>(un.neighbors.size()) + un.totalH != 3) return false;
                for (size_t k = 0; k < un.neighbors.size(); ++k) {
                    if (un.bondOrders[k] != 1 || g.nodes[un.neighbors[k]].atomicNumber != 6) return false;
                }
            }
        } else if (uz == 6) {
            int dbl = 0;
            for (size_t k = 0; k < un.neighbors.size(); ++k) {
                const int nb = un.neighbors[k];
                const int ord = un.bondOrders[k];
                const int nz = g.nodes[nb].atomicNumber;
                if (ord == 2) dbl++;
                if ((ord == 2 && (nz == 8 || nz == 16)) || (ord == 3 && nz == 7)) return false;
            }
            if (dbl >= 2) return false;
        } else if (!isHalogenZ(uz)) {
            return false;
        }
        for (int v : un.neighbors) {
            if (!isValidIdx(g, v) || g.nodes[v].atomicNumber <= 1) continue;
            if (u == startC && v == attachN) continue;
            if (forbidden.count(v) || outVisited.count(v)) return false;
            if (local.insert(v).second) q.push_back(v);
        }
    }
    outVisited.insert(local.begin(), local.end());
    return true;
}

bool tryNameCarbodiimide(const SpecialtyNamerContext &ctx, IupacResult &outResult) {
    const Graph &g = ctx.g;
    int cCenter = -1, n1 = -1, n2 = -1;
    for (size_t i = 0; i < g.nodes.size(); ++i) {
        const GraphNode &cn = g.nodes[i];
        if (cn.atomicNumber != 6 || cn.totalH != 0 || cn.neighbors.size() != 2 ||
            cn.bondOrders[0] != 2 || cn.bondOrders[1] != 2 || nodeInRings(static_cast<int>(i), ctx.localRings)) {
            continue;
        }
        const int a = cn.neighbors[0], b = cn.neighbors[1];
        if (g.nodes[a].atomicNumber == 7 && g.nodes[a].totalH == 0 && g.nodes[a].neighbors.size() == 2 &&
            !nodeInRings(a, ctx.localRings) &&
            g.nodes[b].atomicNumber == 7 && g.nodes[b].totalH == 0 && g.nodes[b].neighbors.size() == 2 &&
            !nodeInRings(b, ctx.localRings)) {
            if (cCenter >= 0) return false;
            cCenter = static_cast<int>(i);
            n1 = a;
            n2 = b;
        }
    }
    if (cCenter < 0) return false;

    auto otherCarbonArm = [&](int nNode) -> int {
        for (size_t k = 0; k < g.nodes[nNode].neighbors.size(); ++k) {
            const int nb = g.nodes[nNode].neighbors[k];
            if (nb != cCenter && g.nodes[nNode].bondOrders[k] == 1 && g.nodes[nb].atomicNumber == 6) return nb;
        }
        return -1;
    };
    const int c1 = otherCarbonArm(n1);
    const int c2 = otherCarbonArm(n2);
    if (c1 < 0 || c2 < 0 || c1 == c2) return false;

    const std::set<int> forbidden = {cCenter, n1, n2};
    std::set<int> visited;
    if (!collectCarbodiimideBranch(ctx, c1, n1, forbidden, visited) ||
        !collectCarbodiimideBranch(ctx, c2, n2, forbidden, visited) ||
        visited.size() + 3 != g.nodes.size()) {
        return false;
    }

    QString s1 = normalizeSubstituentEnclosure(ctx.nameBranch(c1, n1, {n1, cCenter}));
    QString s2 = normalizeSubstituentEnclosure(ctx.nameBranch(c2, n2, {n2, cCenter}));
    if (s1.isEmpty() || s2.isEmpty()) return false;

    QString fullName;
    if (s1 == s2) {
        fullName = QStringLiteral("N,N'-") + formatMultipliedSub(2, s1) + QStringLiteral("methanediimine");
    } else {
        if (alphaSubLess(s2, s1)) std::swap(s1, s2);
        fullName = QStringLiteral("N-") + wrapIfComplex(s1) +
                   QStringLiteral("-N'-") + wrapIfComplex(s2) + QStringLiteral("methanediimine");
    }
    if (!hasBalancedDelimiters(fullName)) return false;
    outResult = {true, fullName, QString()};
    return true;
}

} // namespace specialty_internal
