#include "IupacSpecialtyInternal.h"
#include "NameAssembly.h"
#include "indigo.h"
#include <QRegularExpression>
#include <QStringList>
#include <algorithm>
#include <map>

namespace specialty_internal {

namespace {

QString halogenWord(int z) {
    if (z == 9) return QStringLiteral("fluoride");
    if (z == 17) return QStringLiteral("chloride");
    if (z == 35) return QStringLiteral("bromide");
    if (z == 53) return QStringLiteral("iodide");
    return QString();
}

bool hasFullOuterBracket(const QString &tok) {
    if (tok.length() < 2) return false;
    const QChar f = tok.front();
    const QChar b = tok.back();
    if (!((f == '(' && b == ')') || (f == '[' && b == ']') || (f == '{' && b == '}'))) return false;
    int depth = 0;
    for (int i = 0; i < tok.length(); ++i) {
        if (tok[i] == '(' || tok[i] == '[' || tok[i] == '{') depth++;
        else if (tok[i] == ')' || tok[i] == ']' || tok[i] == '}') {
            depth--;
            if (depth == 0 && i < tok.length() - 1) return false;
        }
    }
    return depth == 0;
}

QString unwrapEsterLeadWord(const QString &rawTok) {
    QString tok = rawTok;
    if (hasFullOuterBracket(tok)) tok = tok.mid(1, tok.length() - 2);
    return normalizeSubstituentEnclosure(tok);
}

QString tokAlphaKey(const QString &tok) {
    QString s = tok;
    static const QRegularExpression reLeadLoc(QStringLiteral("^((?:\\d+[a-z]?|N'?)(?:,(?:\\d+[a-z]?|N'?))*)-"));
    const auto lm = reLeadLoc.match(s);
    bool multiLoc = false;
    if (lm.hasMatch()) {
        multiLoc = lm.captured(1).contains(',');
        s = s.mid(lm.capturedLength());
    }
    if (multiLoc) {
        static const QRegularExpression reMult(QStringLiteral("^(?:bis|tris|tetrakis|di|tri|tetra|penta|hexa)"));
        const auto mm = reMult.match(s);
        if (mm.hasMatch() && mm.capturedLength() < s.length()) s = s.mid(mm.capturedLength());
    }
    return cleanAlphaKey(s);
}

QStringList tokenizeLeadPrefixes(const QString &prefixSpan) {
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

bool collectGeneralDisjointCore(const Graph &g,
                                int startNode,
                                int attachS,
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
            if (u == startNode && v == attachS) continue;
            if (forbiddenSet.count(v) || outVisited.count(v)) return false;
            if (local.insert(v).second) q.push_back(v);
        }
    }
    outVisited.insert(local.begin(), local.end());
    return true;
}

QString buildSulfonimidicParentStem(const SpecialtyNamerContext &ctx,
                                    int sNode,
                                    const std::vector<int> &removeGraphNodes,
                                    const QString &nSubName,
                                    const QString &targetSuffix) {
    if (ctx.mol < 0) return QString();
    std::vector<int> remIndigo;
    for (int gIdx : removeGraphNodes) {
        const int ind = ctx.g.nodes[gIdx].indigoIdx;
        if (ind < 0) return QString();
        remIndigo.push_back(ind);
    }
    const int probe = indigoClone(ctx.mol);
    if (probe < 0) return QString();
    const int sHandle = indigoGetAtom(probe, ctx.g.nodes[sNode].indigoIdx);
    if (sHandle < 0) { indigoFree(probe); return QString(); }
    std::sort(remIndigo.begin(), remIndigo.end());
    if (!remIndigo.empty() &&
        indigoRemoveAtoms(probe, static_cast<int>(remIndigo.size()), remIndigo.data()) < 0) {
        indigoFree(sHandle);
        indigoFree(probe);
        return QString();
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
        return QString();
    }
    indigoAromatize(probe);
    const IupacResult baseRes = IupacNamer::generateName(probe);
    indigoFree(probe);
    if (!baseRes.success || !baseRes.name.endsWith(QStringLiteral("sulfonamide")) ||
        baseRes.name.endsWith(QStringLiteral("disulfonamide"))) {
        return QString();
    }
    const QString baseStem = baseRes.name.left(baseRes.name.length() - 11) + targetSuffix;
    if (nSubName.isEmpty()) return baseStem;

    static const QRegularExpression reParentTail(QStringLiteral(
        "((?:cyclo(?:prop|but|pent|hex|hept|oct|non|dec|undec|dodec)(?:an|a-\\d[\\d,]*-(?:di|tri|tetra)?(?:en|yn)|-\\d+-(?:en|yn)|en|yn)e?|"
        "benzene|naphthalene|anthracene|phenanthrene|indene|fluorene|pyrene|azulene|adamantane|"
        "pyridine|pyrimidine|pyrazine|pyridazine|thiophene|furan|1H-pyrrole|pyrrole|1H-pyrazole|1H-imidazole|"
        "1,3-thiazole|1,3-oxazole|1,2-oxazole|1,2-thiazole|quinoline|isoquinoline|1H-indole|indole|1-benzothiophene|1-benzofuran|"
        "(?:(?:\\d+(?:,\\d+)*-(?:di|tri|tetra)?(?:oxa|thia|aza|arsa|phospha|sila)-?)*(?:(?:bi|tri|tetra)?cyclo\\[[^\\]]+\\]|(?:di|tri)?spiro\\[[^\\]]+\\]))?"
        "(?:meth|eth|prop|but|pent|hex|hept|oct|non|dec|undec|dodec|tridec|tetradec|pentadec|hexadec|heptadec|octadec|nonadec|icos)"
        "(?:an|a-\\d[\\d,]*-(?:di|tri|tetra)?(?:en|yn)|-\\d+-(?:en|yn)|en|yn)e?)"
        "(?:-\\d+-)?(?:sulfonimidoyl|sulfonimidate))$"));
    const auto tailMatch = reParentTail.match(baseStem);
    if (!tailMatch.hasMatch()) return QString();
    const int splitPos = tailMatch.capturedStart(1);
    QStringList allTokens = tokenizeLeadPrefixes(baseStem.left(splitPos));
    const QString parentTail = baseStem.mid(splitPos);
    allTokens.append(QStringLiteral("N-") + wrapIfComplex(nSubName));
    std::sort(allTokens.begin(), allTokens.end(), [](const QString &a, const QString &b) {
        const QString ka = tokAlphaKey(a);
        const QString kb = tokAlphaKey(b);
        return (ka != kb) ? (ka < kb) : (a < b);
    });
    const QString sep = (!parentTail.isEmpty() && parentTail[0].isDigit()) ? QStringLiteral("-") : QString();
    return allTokens.join('-') + sep + parentTail;
}

QString formatSulfamoylNPrefix(const std::vector<QString> &nSubs) {
    if (nSubs.empty()) return QString();
    if (nSubs.size() == 1) return wrapIfComplex(nSubs[0]);
    if (nSubs[0] == nSubs[1]) return formatMultipliedSub(2, nSubs[0]);
    QString a = nSubs[0], b = nSubs[1];
    if (alphaSubLess(b, a)) std::swap(a, b);
    return wrapIfComplex(a) + encloseForNesting(b);
}

bool tryNameSulfonimidoylHalideOrEster(const SpecialtyNamerContext &ctx, IupacResult &outResult) {
    const Graph &g = ctx.g;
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

    int oOxo = -1, nImino = -1, cCore = -1, xHal = -1, oEster = -1, cEster = -1;
    for (size_t k = 0; k < g.nodes[sNode].neighbors.size(); ++k) {
        const int nb = g.nodes[sNode].neighbors[k];
        const int ord = g.nodes[sNode].bondOrders[k];
        const GraphNode &nn = g.nodes[nb];
        if (nn.atomicNumber == 8 && ord == 2 && nn.neighbors.size() == 1 && nn.totalH == 0 && oOxo < 0) {
            oOxo = nb;
        } else if (nn.atomicNumber == 7 && ord == 2 && !nodeInRings(nb, ctx.localRings) &&
                   static_cast<int>(nn.neighbors.size()) + nn.totalH == 2 && nImino < 0) {
            nImino = nb;
        } else if (nn.atomicNumber == 6 && ord == 1 && cCore < 0) {
            cCore = nb;
        } else if (ord == 1 && isHalogenZ(nn.atomicNumber) && nn.neighbors.size() == 1 && nn.totalH == 0 &&
                   xHal < 0 && oEster < 0) {
            xHal = nb;
        } else if (ord == 1 && nn.atomicNumber == 8 && !nodeInRings(nb, ctx.localRings) && nn.totalH == 0 &&
                   nn.neighbors.size() == 2 && nn.bondOrders[0] == 1 && nn.bondOrders[1] == 1 &&
                   xHal < 0 && oEster < 0) {
            const int other = (nn.neighbors[0] == sNode) ? nn.neighbors[1] : nn.neighbors[0];
            if (g.nodes[other].atomicNumber != 6) return false;
            oEster = nb;
            cEster = other;
        } else {
            return false;
        }
    }
    if (oOxo < 0 || nImino < 0 || cCore < 0 || (xHal < 0 && oEster < 0)) return false;

    int iminoC = -1;
    for (size_t k = 0; k < g.nodes[nImino].neighbors.size(); ++k) {
        const int nb = g.nodes[nImino].neighbors[k];
        if (nb == sNode || g.nodes[nb].atomicNumber <= 1) continue;
        if (g.nodes[nb].atomicNumber != 6 || g.nodes[nImino].bondOrders[k] != 1 || iminoC >= 0) return false;
        iminoC = nb;
    }

    const int thirdAtom = (xHal >= 0) ? xHal : oEster;
    const std::set<int> fixed = {sNode, oOxo, nImino, thirdAtom};
    std::set<int> armVisited, coreVisited;
    if (iminoC >= 0 && !collectCHalogenBranch(g, iminoC, nImino, fixed, armVisited)) return false;
    if (oEster >= 0 && !collectCHalogenBranch(g, cEster, oEster, fixed, armVisited)) return false;
    if (!collectGeneralDisjointCore(g, cCore, sNode, fixed, coreVisited)) return false;
    for (int v : coreVisited) if (armVisited.count(v)) return false;
    if (coreVisited.size() + armVisited.size() + 4 != g.nodes.size()) return false;

    QString nSubName;
    if (iminoC >= 0) {
        nSubName = normalizeSubstituentEnclosure(ctx.nameBranch(iminoC, nImino, {nImino, sNode}));
        if (nSubName.isEmpty()) return false;
    }
    std::vector<int> remNodes = {nImino, thirdAtom};
    remNodes.insert(remNodes.end(), armVisited.begin(), armVisited.end());

    const QString targetSuffix = (xHal >= 0) ? QStringLiteral("sulfonimidoyl") : QStringLiteral("sulfonimidate");
    const QString stem = buildSulfonimidicParentStem(ctx, sNode, remNodes, nSubName, targetSuffix);
    if (stem.isEmpty()) return false;

    QString fullName;
    if (xHal >= 0) {
        fullName = stem + QLatin1Char(' ') + halogenWord(g.nodes[xHal].atomicNumber);
    } else {
        const QString esterWord = unwrapEsterLeadWord(ctx.nameBranch(cEster, oEster, {oEster, sNode}));
        if (esterWord.isEmpty()) return false;
        fullName = esterWord + QLatin1Char(' ') + stem;
    }
    if (!hasBalancedDelimiters(fullName)) return false;
    outResult = {true, fullName, QString()};
    return true;
}

bool tryNameSulfamoylHalideOrSulfamate(const SpecialtyNamerContext &ctx, IupacResult &outResult) {
    const Graph &g = ctx.g;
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

    std::vector<int> oxoNodes;
    int nAmino = -1, xHal = -1, oEster = -1, cEster = -1;
    for (size_t k = 0; k < g.nodes[sNode].neighbors.size(); ++k) {
        const int nb = g.nodes[sNode].neighbors[k];
        const int ord = g.nodes[sNode].bondOrders[k];
        const GraphNode &nn = g.nodes[nb];
        if (ord == 2 && nn.atomicNumber == 8 && nn.neighbors.size() == 1 && nn.totalH == 0) {
            oxoNodes.push_back(nb);
        } else if (ord == 1 && nn.atomicNumber == 7 && !nodeInRings(nb, ctx.localRings) &&
                   static_cast<int>(nn.neighbors.size()) + nn.totalH == 3 && nAmino < 0) {
            nAmino = nb;
        } else if (ord == 1 && isHalogenZ(nn.atomicNumber) && nn.neighbors.size() == 1 && nn.totalH == 0 &&
                   xHal < 0 && oEster < 0) {
            xHal = nb;
        } else if (ord == 1 && nn.atomicNumber == 8 && !nodeInRings(nb, ctx.localRings) && nn.totalH == 0 &&
                   nn.neighbors.size() == 2 && nn.bondOrders[0] == 1 && nn.bondOrders[1] == 1 &&
                   xHal < 0 && oEster < 0) {
            const int other = (nn.neighbors[0] == sNode) ? nn.neighbors[1] : nn.neighbors[0];
            if (g.nodes[other].atomicNumber != 6) return false;
            oEster = nb;
            cEster = other;
        } else {
            return false;
        }
    }
    if (oxoNodes.size() != 2 || nAmino < 0 || (xHal < 0 && oEster < 0)) return false;

    std::vector<int> aminoArms;
    for (size_t k = 0; k < g.nodes[nAmino].neighbors.size(); ++k) {
        const int nb = g.nodes[nAmino].neighbors[k];
        if (nb == sNode || g.nodes[nb].atomicNumber <= 1) continue;
        if (g.nodes[nb].atomicNumber != 6 || g.nodes[nAmino].bondOrders[k] != 1) return false;
        aminoArms.push_back(nb);
    }
    if ((xHal >= 0 && aminoArms.empty()) || aminoArms.size() > 2) return false;

    const int thirdAtom = (xHal >= 0) ? xHal : oEster;
    const std::set<int> fixed = {sNode, oxoNodes[0], oxoNodes[1], nAmino, thirdAtom};
    std::set<int> visited;
    for (int ca : aminoArms) {
        if (!collectCHalogenBranch(g, ca, nAmino, fixed, visited)) return false;
    }
    if (oEster >= 0 && !collectCHalogenBranch(g, cEster, oEster, fixed, visited)) return false;
    if (visited.size() + 5 != g.nodes.size()) return false;

    std::vector<QString> nSubs;
    for (int ca : aminoArms) {
        const QString nm = normalizeSubstituentEnclosure(ctx.nameBranch(ca, nAmino, {nAmino, sNode}));
        if (nm.isEmpty()) return false;
        nSubs.push_back(nm);
    }
    const QString nPrefix = formatSulfamoylNPrefix(nSubs);
    QString fullName;
    if (xHal >= 0) {
        fullName = nPrefix + QStringLiteral("sulfamoyl ") + halogenWord(g.nodes[xHal].atomicNumber);
    } else {
        const QString esterWord = unwrapEsterLeadWord(ctx.nameBranch(cEster, oEster, {oEster, sNode}));
        if (esterWord.isEmpty()) return false;
        fullName = esterWord + QLatin1Char(' ') + nPrefix + QStringLiteral("sulfamate");
    }
    if (!hasBalancedDelimiters(fullName)) return false;
    outResult = {true, fullName, QString()};
    return true;
}

bool tryNameSulfilimine(const SpecialtyNamerContext &ctx, IupacResult &outResult) {
    const Graph &g = ctx.g;
    int sNode = -1;
    for (size_t i = 0; i < g.nodes.size(); ++i) {
        const GraphNode &sn = g.nodes[i];
        if (sn.atomicNumber == 16 && sn.totalH == 0 && sn.neighbors.size() == 3 &&
            !nodeInRings(static_cast<int>(i), ctx.localRings)) {
            if (sNode >= 0) return false;
            sNode = static_cast<int>(i);
        }
    }
    if (sNode < 0) return false;

    int nImino = -1;
    std::vector<int> cArms;
    for (size_t k = 0; k < g.nodes[sNode].neighbors.size(); ++k) {
        const int nb = g.nodes[sNode].neighbors[k];
        const int ord = g.nodes[sNode].bondOrders[k];
        const GraphNode &nn = g.nodes[nb];
        if (ord == 2 && nn.atomicNumber == 7 && !nodeInRings(nb, ctx.localRings) &&
            static_cast<int>(nn.neighbors.size()) + nn.totalH == 2 && nImino < 0) {
            nImino = nb;
        } else if (ord == 1 && nn.atomicNumber == 6) {
            cArms.push_back(nb);
        } else {
            return false;
        }
    }
    if (nImino < 0 || cArms.size() != 2) return false;

    int cN = -1;
    for (size_t k = 0; k < g.nodes[nImino].neighbors.size(); ++k) {
        const int nb = g.nodes[nImino].neighbors[k];
        if (nb == sNode || g.nodes[nb].atomicNumber <= 1) continue;
        if (g.nodes[nb].atomicNumber != 6 || g.nodes[nImino].bondOrders[k] != 1 || cN >= 0) return false;
        cN = nb;
    }

    const std::set<int> coreFixed = {sNode, nImino};
    std::set<int> visited;
    if (!collectCHalogenBranch(g, cArms[0], sNode, coreFixed, visited) ||
        !collectCHalogenBranch(g, cArms[1], sNode, coreFixed, visited)) {
        return false;
    }

    const QString s1 = normalizeSubstituentEnclosure(ctx.nameBranch(cArms[0], sNode, {sNode}));
    const QString s2 = normalizeSubstituentEnclosure(ctx.nameBranch(cArms[1], sNode, {sNode}));
    if (s1.isEmpty() || s2.isEmpty()) return false;

    int cyanoNTerm = -1;
    if (cN >= 0 && g.nodes[cN].totalH == 0 && g.nodes[cN].neighbors.size() == 2) {
        for (size_t k = 0; k < g.nodes[cN].neighbors.size(); ++k) {
            const int nb = g.nodes[cN].neighbors[k];
            if (nb == nImino) continue;
            if (g.nodes[cN].bondOrders[k] == 3 && g.nodes[nb].atomicNumber == 7 &&
                g.nodes[nb].neighbors.size() == 1 && g.nodes[nb].totalH == 0) {
                cyanoNTerm = nb;
            }
        }
    }

    QString fullName;
    if (cyanoNTerm >= 0) {
        if (visited.size() + 4 != g.nodes.size()) return false;
        QString a = s1, b = s2;
        QString inner;
        if (a == b) {
            inner = formatMultipliedSub(2, a) + QStringLiteral("-lambda4-sulfanylidene");
        } else {
            if (alphaSubLess(b, a)) std::swap(a, b);
            inner = wrapIfComplex(a) + encloseForNesting(b) + QStringLiteral("-lambda4-sulfanylidene");
        }
        fullName = encloseForNesting(inner) + QStringLiteral("cyanamide");
    } else {
        QString nArmName;
        if (cN >= 0) {
            if (!collectCHalogenBranch(g, cN, nImino, coreFixed, visited)) return false;
            nArmName = normalizeSubstituentEnclosure(ctx.nameBranch(cN, nImino, {nImino, sNode}));
            if (nArmName.isEmpty()) return false;
        }
        if (visited.size() + 2 != g.nodes.size()) return false;

        std::map<QString, QStringList> subToLocs;
        subToLocs[s1].append(QStringLiteral("1"));
        subToLocs[s2].append(QStringLiteral("1"));
        if (!nArmName.isEmpty()) subToLocs[nArmName].append(QStringLiteral("N"));

        std::vector<std::pair<QString, QStringList>> entries(subToLocs.begin(), subToLocs.end());
        std::sort(entries.begin(), entries.end(), [](const auto &a, const auto &b) {
            return alphaSubLess(a.first, b.first);
        });
        QStringList parts;
        for (const auto &kv : entries) {
            const QString multSub = formatMultipliedSub(static_cast<int>(kv.second.size()), kv.first);
            if (multSub.isEmpty()) return false;
            parts.append(kv.second.join(',') + QLatin1Char('-') + multSub);
        }
        fullName = parts.join('-') + QStringLiteral("-lambda4-sulfanimine");
    }
    if (!hasBalancedDelimiters(fullName)) return false;
    outResult = {true, fullName, QString()};
    return true;
}

} // namespace

bool tryNameSufexOrSulfamoylParent(const SpecialtyNamerContext &ctx, IupacResult &outResult) {
    if (tryNameSulfonimidoylHalideOrEster(ctx, outResult)) return true;
    if (tryNameSulfamoylHalideOrSulfamate(ctx, outResult)) return true;
    if (tryNameSulfilimine(ctx, outResult)) return true;
    return false;
}

} // namespace specialty_internal
