#include "IupacSpecialtyInternal.h"
#include "IupacIsotopeNamer.h"
#include "NameAssembly.h"
#include "indigo.h"
#include <QRegularExpression>
#include <QStringList>
#include <algorithm>
#include <map>

namespace specialty_internal {

static bool hasFullOuterPair(const QString &tok, QChar openCh, QChar closeCh) {
    if (tok.length() < 2 || tok.front() != openCh || tok.back() != closeCh) return false;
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

bool isValidIdx(const Graph &g, int idx) {
    return idx >= 0 && idx < static_cast<int>(g.nodes.size());
}

bool isHalogenZ(int z) {
    return z == 9 || z == 17 || z == 35 || z == 53;
}

QString normalizeSubstituentEnclosure(const QString &tok) {
    if (hasFullOuterPair(tok, '(', ')')) {
        const QString inner = tok.mid(1, tok.length() - 2);
        if (inner.contains('[') || inner.contains('{')) return QStringLiteral("{") + inner + QStringLiteral("}");
        if (inner.contains('(')) return QStringLiteral("[") + inner + QStringLiteral("]");
    }
    return tok;
}

QString encloseForNesting(const QString &rawTok) {
    const QString tok = normalizeSubstituentEnclosure(rawTok);
    if (hasFullOuterPair(tok, '(', ')') || hasFullOuterPair(tok, '[', ']') || hasFullOuterPair(tok, '{', '}')) {
        return tok;
    }
    if (tok.contains('[')) return QStringLiteral("{") + tok + QStringLiteral("}");
    if (tok.contains('(')) return QStringLiteral("[") + tok + QStringLiteral("]");
    return QStringLiteral("(") + tok + QStringLiteral(")");
}

static bool isComplexSub(const QString &s) {
    return s.contains('-') || s.contains('(') || s.contains('[') || s.contains('{') || s.contains(',');
}

QString wrapIfComplex(const QString &rawTok) {
    const QString tok = normalizeSubstituentEnclosure(rawTok);
    return isComplexSub(tok) ? encloseForNesting(tok) : tok;
}

QString formatMultipliedSub(int count, const QString &rawTok) {
    const QString tok = normalizeSubstituentEnclosure(rawTok);
    if (count == 1) return wrapIfComplex(tok);
    if (isComplexSub(tok)) {
        const QString mult = isoMultiPrefix(static_cast<size_t>(count));
        return mult.isEmpty() ? QString() : (mult + encloseForNesting(tok));
    }
    const QString mult = multiPrefix(count);
    return mult.isEmpty() ? QString() : (mult + tok);
}

QString cleanAlphaKey(const QString &tok) {
    QString s = tok;
    for (int pass = 0; pass < 3; ++pass) {
        s = alphabetizationKey(s);
        while (!s.isEmpty() && (s[0] == '(' || s[0] == '[' || s[0] == '{')) s.remove(0, 1);
    }
    return s.toLower();
}

bool alphaSubLess(const QString &a, const QString &b) {
    const QString ka = cleanAlphaKey(a);
    const QString kb = cleanAlphaKey(b);
    return (ka != kb) ? (ka < kb) : (a < b);
}

QString unwrapEsterLeadWord(const QString &rawTok) {
    if (rawTok.length() >= 2 &&
        (hasFullOuterPair(rawTok, '(', ')') || hasFullOuterPair(rawTok, '[', ']') ||
         hasFullOuterPair(rawTok, '{', '}'))) {
        return normalizeSubstituentEnclosure(rawTok.mid(1, rawTok.length() - 2));
    }
    return normalizeSubstituentEnclosure(rawTok);
}

static QString imidateTokAlphaKey(const QString &tok) {
    QString s = tok;
    static const QRegularExpression reLeadLoc(QStringLiteral("^((?:\\d+[a-z]?|N'?)(?:,(?:\\d+[a-z]?|N'?))*)-"));
    const auto lm = reLeadLoc.match(s);
    const bool multiLoc = lm.hasMatch() && lm.captured(1).contains(',');
    if (lm.hasMatch()) s = s.mid(lm.capturedLength());
    if (multiLoc) {
        static const QRegularExpression reMult(QStringLiteral("^(?:bis|tris|tetrakis|di|tri|tetra|penta|hexa)"));
        const auto mm = reMult.match(s);
        if (mm.hasMatch() && mm.capturedLength() < s.length()) s = s.mid(mm.capturedLength());
    }
    return cleanAlphaKey(s);
}

QString mergeImidicNSubBeforeTail(const QString &baseStem,
                                  const QString &nSubName,
                                  const QString &tailRegex) {
    if (nSubName.isEmpty()) return baseStem;
    const QRegularExpression reTail(tailRegex);
    const auto tailMatch = reTail.match(baseStem);
    if (!tailMatch.hasMatch()) return QString();
    const int splitPos = tailMatch.capturedStart(1);
    QString span = baseStem.left(splitPos);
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
    tokens.append(QStringLiteral("N-") + wrapIfComplex(nSubName));
    std::sort(tokens.begin(), tokens.end(), [](const QString &a, const QString &b) {
        const QString ka = imidateTokAlphaKey(a);
        const QString kb = imidateTokAlphaKey(b);
        return (ka != kb) ? (ka < kb) : (a < b);
    });
    const QString parentTail = baseStem.mid(splitPos);
    const QString sep = (!parentTail.isEmpty() && parentTail[0].isDigit()) ? QStringLiteral("-") : QString();
    return tokens.join('-') + sep + parentTail;
}

bool nodeInRings(int idx, const std::vector<std::set<int>> &rings) {
    for (const auto &r : rings) if (r.count(idx)) return true;
    return false;
}

bool collectCHalogenBranch(const Graph &g,
                           int startC,
                           int attachParent,
                           const std::set<int> &forbiddenTargets,
                           std::set<int> &outVisited) {
    if (!isValidIdx(g, startC) || g.nodes[startC].atomicNumber != 6) return false;
    if (forbiddenTargets.count(startC) || outVisited.count(startC)) return false;
    std::set<int> local = {startC};
    std::vector<int> q = {startC};
    for (size_t qi = 0; qi < q.size(); ++qi) {
        const int u = q[qi];
        const int uz = g.nodes[u].atomicNumber;
        if (uz != 6 && !isHalogenZ(uz)) return false;
        for (int v : g.nodes[u].neighbors) {
            if (!isValidIdx(g, v) || g.nodes[v].atomicNumber <= 1) continue;
            if (u == startC && v == attachParent) continue;
            if (forbiddenTargets.count(v) || outVisited.count(v)) return false;
            if (local.insert(v).second) q.push_back(v);
        }
    }
    outVisited.insert(local.begin(), local.end());
    return true;
}

static int specGetIndigoAtomCharge(int mol, int indigoIdx) {
    const int ah = indigoGetAtom(mol, indigoIdx);
    if (ah < 0) return 0;
    int chg = 0; indigoGetCharge(ah, &chg); indigoFree(ah);
    return chg;
}

bool specAtomHasStereocenter(int mol, int indigoIdx) {
    const int ah = indigoGetAtom(mol, indigoIdx);
    if (ah < 0) return false;
    const int st = indigoStereocenterType(ah); indigoFree(ah);
    return st != 0;
}

bool specEmitBalancedName(const QString &name, IupacResult &outResult) {
    if (name.isEmpty() || !hasBalancedDelimiters(name)) return false;
    outResult = {true, name, QString()};
    return true;
}

QString specNameLeadWord(const SpecialtyNamerContext &ctx,
                         int node,
                         int parent,
                         const std::set<int> &extraForbid) {
    std::set<int> forb = {parent};
    forb.insert(extraForbid.begin(), extraForbid.end());
    const QString raw = ctx.nameBranch(node, parent, forb);
    return raw.isEmpty() ? QString() : unwrapEsterLeadWord(normalizeSubstituentEnclosure(raw));
}

bool specMatchDivalentArm(const Graph &g,
                          int nb,
                          int anchor,
                          int zTarget,
                          const std::vector<std::set<int>> &rings,
                          int &outCarbon) {
    const GraphNode &nn = g.nodes[nb];
    if (nn.atomicNumber != zTarget || nodeInRings(nb, rings) || nn.totalH != 0 ||
        nn.neighbors.size() != 2 || nn.bondOrders[0] != 1 || nn.bondOrders[1] != 1) return false;
    const int other = (nn.neighbors[0] == anchor) ? nn.neighbors[1] : nn.neighbors[0];
    if (!isValidIdx(g, other) || g.nodes[other].atomicNumber != 6) return false;
    outCarbon = other;
    return true;
}

bool specIsTermChalc(const GraphNode &nn, int ord, int zTarget) {
    return ord == 2 && nn.atomicNumber == zTarget && nn.neighbors.size() == 1 && nn.totalH == 0;
}

bool specIsGraphNitroTriad(const Graph &g, int mol, int nIdx, std::vector<int> &outOxos) {
    outOxos.clear();
    if (!isValidIdx(g, nIdx)) return false;
    const GraphNode &nn = g.nodes[nIdx];
    if (nn.atomicNumber != 7 || nn.totalH != 0 || nn.neighbors.size() != 3) return false;
    int cCount = 0;
    std::vector<int> oNodes, oOrders;
    for (size_t k = 0; k < nn.neighbors.size(); ++k) {
        const int nb = nn.neighbors[k], ord = nn.bondOrders[k];
        if (!isValidIdx(g, nb)) return false;
        const GraphNode &on = g.nodes[nb];
        if (on.atomicNumber == 6 && ord == 1 && specGetIndigoAtomCharge(mol, on.indigoIdx) == 0) cCount++;
        else if (on.atomicNumber == 8 && on.totalH == 0 && on.neighbors.size() == 1) { oNodes.push_back(nb); oOrders.push_back(ord); }
        else return false;
    }
    if (cCount != 1 || oNodes.size() != 2) return false;
    const int cN = specGetIndigoAtomCharge(mol, nn.indigoIdx);
    const int c0 = specGetIndigoAtomCharge(mol, g.nodes[oNodes[0]].indigoIdx), c1 = specGetIndigoAtomCharge(mol, g.nodes[oNodes[1]].indigoIdx);
    const bool ok = (cN == 0 && c0 == 0 && c1 == 0 && oOrders[0] == 2 && oOrders[1] == 2) ||
                    (cN == 1 && ((oOrders[0] == 2 && c0 == 0 && oOrders[1] == 1 && c1 == -1) ||
                                 (oOrders[1] == 2 && c1 == 0 && oOrders[0] == 1 && c0 == -1)));
    if (!ok) return false;
    outOxos = std::move(oNodes);
    return true;
}

bool specHasCleanNeutralOrNitroState(int mol, const Graph &g) {
    std::set<int> allowedNitro;
    std::vector<int> oxos;
    for (size_t i = 0; i < g.nodes.size(); ++i) {
        if (g.nodes[i].atomicNumber == 7 && specIsGraphNitroTriad(g, mol, static_cast<int>(i), oxos)) {
            if (specGetIndigoAtomCharge(mol, g.nodes[i].indigoIdx) != 0) allowedNitro.insert(g.nodes[i].indigoIdx);
            for (int oi : oxos) if (specGetIndigoAtomCharge(mol, g.nodes[oi].indigoIdx) != 0) allowedNitro.insert(g.nodes[oi].indigoIdx);
        }
    }
    const int aIt = indigoIterateAtoms(mol);
    if (aIt < 0) return false;
    bool ok = true;
    int ah = 0;
    while ((ah = indigoNext(aIt)) != 0) {
        int rad = 0, chg = 0;
        if ((indigoGetRadicalElectrons(ah, &rad) == 1 && rad > 0) || indigoIsotope(ah) > 0 ||
            (indigoGetCharge(ah, &chg) == 1 && chg != 0 && !allowedNitro.count(indigoIndex(ah)))) ok = false;
        indigoFree(ah);
        if (!ok) break;
    }
    indigoFree(aIt);
    return ok;
}

bool specRemoveAtomsWithExplicitH(int probe, const std::vector<int> &heavyRemIndigo) {
    if (heavyRemIndigo.empty()) return true;
    for (int ri : heavyRemIndigo) if (ri < 0) return false;
    std::set<int> remSet(heavyRemIndigo.begin(), heavyRemIndigo.end());
    const int aIt = indigoIterateAtoms(probe);
    if (aIt < 0) return false;
    int ah = 0;
    while ((ah = indigoNext(aIt)) > 0) {
        if (indigoAtomicNumber(ah) == 1) {
            bool touchesRem = false, touchesKeep = false;
            const int nIt = indigoIterateNeighbors(ah);
            int nei = -1;
            while (nIt >= 0 && (nei = indigoNext(nIt)) > 0) {
                if (remSet.count(indigoIndex(nei))) touchesRem = true; else touchesKeep = true;
                indigoFree(nei);
            }
            if (nIt >= 0) indigoFree(nIt);
            if (nei < 0) { indigoFree(ah); indigoFree(aIt); return false; }
            if (touchesRem && !touchesKeep) remSet.insert(indigoIndex(ah));
        }
        indigoFree(ah);
    }
    indigoFree(aIt);
    if (ah < 0) return false;
    std::vector<int> fullRem(remSet.begin(), remSet.end());
    return indigoRemoveAtoms(probe, static_cast<int>(fullRem.size()), fullRem.data()) >= 0;
}

} // namespace specialty_internal

using namespace specialty_internal;

namespace {

QString formatMononuclearPrefix(const std::map<QString, int> &subCounts) {
    if (subCounts.empty()) return QString();
    std::vector<std::pair<QString, int>> sorted(subCounts.begin(), subCounts.end());
    std::sort(sorted.begin(), sorted.end(), [](const auto &a, const auto &b) {
        return alphaSubLess(a.first, b.first);
    });
    QString prefix;
    for (size_t i = 0; i < sorted.size(); ++i) {
        const QString &nm = sorted[i].first;
        const int cnt = sorted[i].second;
        const QString tok = (cnt == 1) ? (i == 0 ? wrapIfComplex(nm) : encloseForNesting(nm))
                                       : formatMultipliedSub(cnt, nm);
        if (tok.isEmpty()) return QString();
        if (i == 0 || cnt == 1) {
            prefix += tok;
        } else {
            const bool endsClose = !prefix.isEmpty() && (prefix.back() == ')' || prefix.back() == ']' || prefix.back() == '}');
            prefix += endsClose ? tok : encloseForNesting(tok);
        }
    }
    return prefix;
}

bool tryNameOrganoboronEster(const SpecialtyNamerContext &ctx, IupacResult &outResult) {
    if (ctx.mol < 0 || !specHasCleanNeutralOrNitroState(ctx.mol, ctx.g)) return false;
    const Graph &g = ctx.g;
    int bCount = 0, bNode = -1, cCount = 0;
    for (size_t i = 0; i < g.nodes.size(); ++i) {
        if (g.nodes[i].atomicNumber == 5) { bCount++; bNode = static_cast<int>(i); }
        else if (g.nodes[i].atomicNumber == 6) cCount++;
    }
    if (bCount != 1 || cCount < 1 || nodeInRings(bNode, ctx.localRings)) return false;
    const GraphNode &bn = g.nodes[bNode];
    if (bn.totalH != 0 || bn.neighbors.size() != 3) return false;

    std::vector<std::pair<int, int>> alkoxyArms;
    std::vector<int> cArms;
    for (size_t k = 0; k < bn.neighbors.size(); ++k) {
        if (bn.bondOrders[k] != 1) return false;
        const int nb = bn.neighbors[k];
        const GraphNode &nn = g.nodes[nb];
        if (nn.atomicNumber == 8 && nn.totalH == 0 && nn.neighbors.size() == 2 &&
            nn.bondOrders[0] == 1 && nn.bondOrders[1] == 1) {
            const int cAlk = (nn.neighbors[0] == bNode) ? nn.neighbors[1] : nn.neighbors[0];
            if (g.nodes[cAlk].atomicNumber != 6) return false;
            alkoxyArms.push_back({nb, cAlk});
        } else if (nn.atomicNumber == 6) {
            cArms.push_back(nb);
        } else {
            return false;
        }
    }
    // Require at least one alkoxy group and one B-C organyl bond so R3B (e.g. trimethylborane) stays rejected.
    if (alkoxyArms.empty() || alkoxyArms.size() > 2 || cArms.size() + alkoxyArms.size() != 3) return false;

    std::set<int> forbidden = {bNode};
    for (const auto &oa : alkoxyArms) forbidden.insert(oa.first);
    std::set<int> visited;
    for (const auto &oa : alkoxyArms) {
        if (!collectCHalogenBranch(g, oa.second, oa.first, forbidden, visited)) return false;
    }
    for (int ca : cArms) {
        if (!collectCHalogenBranch(g, ca, bNode, forbidden, visited)) return false;
    }
    if (1 + alkoxyArms.size() + visited.size() != g.nodes.size()) return false;

    std::map<QString, int> subCounts;
    for (const auto &oa : alkoxyArms) {
        const QString s = normalizeSubstituentEnclosure(ctx.nameBranch(oa.first, bNode, {bNode}));
        if (s.isEmpty()) return false;
        subCounts[s]++;
    }
    for (int ca : cArms) {
        const QString s = normalizeSubstituentEnclosure(ctx.nameBranch(ca, bNode, {bNode}));
        if (s.isEmpty()) return false;
        subCounts[s]++;
    }
    const QString prefix = formatMononuclearPrefix(subCounts);
    const QString fullName = prefix + QStringLiteral("borane");
    if (prefix.isEmpty() || !hasBalancedDelimiters(fullName)) return false;
    outResult = {true, fullName, QString()};
    return true;
}

} // namespace

bool isChalcogenocyanateCarbon(const Graph &g, int cIdx) {
    if (!isValidIdx(g, cIdx)) return false;
    const GraphNode &cn = g.nodes[cIdx];
    if (cn.atomicNumber != 6 || cn.totalH != 0 || cn.neighbors.size() != 2) return false;
    int chalcIdx = -1, nTerm = -1;
    for (size_t k = 0; k < cn.neighbors.size(); ++k) {
        const int nb = cn.neighbors[k];
        const int ord = cn.bondOrders[k];
        const GraphNode &nn = g.nodes[nb];
        if (nn.atomicNumber == 7 && ord == 3 && nn.neighbors.size() == 1 && nn.totalH == 0) {
            nTerm = nb;
        } else if ((nn.atomicNumber == 8 || nn.atomicNumber == 16 || nn.atomicNumber == 34 || nn.atomicNumber == 52) &&
                   ord == 1 && nn.neighbors.size() == 2 && nn.totalH == 0 &&
                   nn.bondOrders[0] == 1 && nn.bondOrders[1] == 1) {
            chalcIdx = nb;
        }
    }
    if (nTerm < 0 || chalcIdx < 0) return false;
    const int pC = (g.nodes[chalcIdx].neighbors[0] == cIdx) ? g.nodes[chalcIdx].neighbors[1] : g.nodes[chalcIdx].neighbors[0];
    if (!isValidIdx(g, pC) || g.nodes[pC].atomicNumber != 6) return false;
    for (size_t k = 0; k < g.nodes[pC].neighbors.size(); ++k) {
        if (g.nodes[pC].bondOrders[k] == 3 && g.nodes[g.nodes[pC].neighbors[k]].atomicNumber == 7) return false;
    }
    return true;
}

bool isChalcogenocyanateChalcogen(const Graph &g, int chalcIdx, int parentCarbonIdx) {
    if (!isValidIdx(g, chalcIdx)) return false;
    const GraphNode &hn = g.nodes[chalcIdx];
    const int z = hn.atomicNumber;
    if ((z != 8 && z != 16 && z != 34 && z != 52) || hn.totalH != 0 || hn.neighbors.size() != 2 ||
        hn.bondOrders[0] != 1 || hn.bondOrders[1] != 1) {
        return false;
    }
    const int a = hn.neighbors[0], b = hn.neighbors[1];
    const bool aNit = isChalcogenocyanateCarbon(g, a);
    const bool bNit = isChalcogenocyanateCarbon(g, b);
    if (aNit == bNit) return false;
    const int pC = aNit ? b : a;
    if (!isValidIdx(g, pC) || g.nodes[pC].atomicNumber != 6) return false;
    return parentCarbonIdx < 0 || pC == parentCarbonIdx;
}

QString chalcogenocyanatePrefixForZ(int chalcZ) {
    return (chalcZ == 8) ? QStringLiteral("cyanato") : (chalcZ == 16) ? QStringLiteral("thiocyanato")
         : (chalcZ == 34) ? QStringLiteral("selenocyanato") : (chalcZ == 52) ? QStringLiteral("tellurocyanato") : QString();
}

bool isDialkoxyboranylBoron(const Graph &g, int bIdx, int parentCarbonIdx, const std::vector<std::set<int>> &rings) {
    if (!isValidIdx(g, bIdx) || nodeInRings(bIdx, rings)) return false;
    const GraphNode &bn = g.nodes[bIdx];
    if (bn.atomicNumber != 5 || bn.totalH != 0 || bn.neighbors.size() != 3) return false;
    int pC = -1;
    std::vector<std::pair<int, int>> oxArms;
    for (size_t k = 0; k < bn.neighbors.size(); ++k) {
        if (bn.bondOrders[k] != 1) return false;
        const int nb = bn.neighbors[k];
        const GraphNode &nn = g.nodes[nb];
        if (nn.atomicNumber == 6 && pC < 0) pC = nb;
        else if (nn.atomicNumber == 8 && nn.totalH == 0 && nn.neighbors.size() == 2 &&
                 nn.bondOrders[0] == 1 && nn.bondOrders[1] == 1) {
            const int cAlk = (nn.neighbors[0] == bIdx) ? nn.neighbors[1] : nn.neighbors[0];
            if (g.nodes[cAlk].atomicNumber != 6) return false;
            oxArms.push_back({nb, cAlk});
        } else return false;
    }
    if (pC < 0 || oxArms.size() != 2 || (parentCarbonIdx >= 0 && pC != parentCarbonIdx)) return false;
    const std::set<int> forbidden = {bIdx, pC, oxArms[0].first, oxArms[1].first};
    std::set<int> visited;
    return collectCHalogenBranch(g, oxArms[0].second, oxArms[0].first, forbidden, visited) &&
           collectCHalogenBranch(g, oxArms[1].second, oxArms[1].first, forbidden, visited);
}

QString formatDialkoxyboranylPrefix(const SpecialtyNamerContext &ctx, int bIdx, int parentCarbonIdx) {
    if (!isDialkoxyboranylBoron(ctx.g, bIdx, parentCarbonIdx, ctx.localRings)) return QString();
    int pC = parentCarbonIdx;
    std::vector<int> oNodes;
    for (int nb : ctx.g.nodes[bIdx].neighbors) {
        if (ctx.g.nodes[nb].atomicNumber == 8) oNodes.push_back(nb);
        else if (pC < 0) pC = nb;
    }
    if (pC < 0 || oNodes.size() != 2) return QString();
    QString n1 = normalizeSubstituentEnclosure(ctx.nameBranch(oNodes[0], bIdx, {bIdx, pC}));
    QString n2 = normalizeSubstituentEnclosure(ctx.nameBranch(oNodes[1], bIdx, {bIdx, pC}));
    if (n1.isEmpty() || n2.isEmpty()) return QString();
    QString inner;
    if (n1 == n2) {
        inner = formatMultipliedSub(2, n1) + QStringLiteral("boranyl");
    } else {
        if (alphaSubLess(n2, n1)) std::swap(n1, n2);
        inner = wrapIfComplex(n1) + encloseForNesting(n2) + QStringLiteral("boranyl");
    }
    return encloseForNesting(inner);
}

bool tryNameSpecialtyFunctionalParent(const SpecialtyNamerContext &ctx, IupacResult &outResult) {
    return tryNameOrganoboronEster(ctx, outResult) ||
           tryNameSulfonimidamide(ctx, outResult) ||
           tryNameThiocarbonateOrThiocarbamate(ctx, outResult) ||
           tryNameCarbodiimide(ctx, outResult) ||
           tryNameSufexOrSulfamoylParent(ctx, outResult) ||
           tryNameOrganoseleniumOxoacid(ctx, outResult) ||
           tryNamePhosphorusOrImidateParent(ctx, outResult) ||
           tryNameSulfurAzideAnhydrideEsterOrImidoyl(ctx, outResult) ||
           tryNameThiocarbamateSulfoximinePhosphothioOxime(ctx, outResult) ||
           tryNameCarbamoylPhosphamideTelluriumSeleninateSulfamide(ctx, outResult) ||
           tryNameSulfatePhosphiteSulfenylThioimidate(ctx, outResult) ||
           tryNameSelenoacylSelenonylSulfinylamineSulfondiimine(ctx, outResult) ||
           tryNamePeroxySelenoamideBorateArsenicCarbonimidate(ctx, outResult) ||
           tryNamePhosphorohalidateThioanhydrideSulfinimidamideGermane(ctx, outResult) ||
           tryNameHaloboranePhosphaneTrisulfane(ctx, outResult) ||
           tryNameBoranamineGroup14Antimony(ctx, outResult) ||
           tryNamePnictogenAmineChalcogenoborane(ctx, outResult) ||
           tryNameGroup14AmineChalcogen(ctx, outResult) ||
           tryNameStibanamineGroup14Ester(ctx, outResult) ||
           tryNamePhosphoselenoTelluro(ctx, outResult) ||
           tryNamePhosphohalideTelluronyl(ctx, outResult) ||
           tryNameTelluroPhosphorusPolynuclear(ctx, outResult);
}
