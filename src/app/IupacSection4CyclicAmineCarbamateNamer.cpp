#include "IupacSection4Namer.h"
#include "NameAssembly.h"
#include "indigo.h"
#include <QRegularExpression>
#include <QStringList>
#include <algorithm>
#include <set>
#include <vector>

namespace {

QString peelLeadingAmineStereo(QString &name) {
    static const QRegularExpression reLeadAmineStereo(
        R"(^(\((?:[EZ]|(?:\d+[a-z]?'*)?(?:RS|SR|Ra|Sa|R|S|E|Z|r|s|M|P)\*?)(?:,(?:[EZ]|(?:\d+[a-z]?'*)?(?:RS|SR|Ra|Sa|R|S|E|Z|r|s|M|P)\*?))*\)-))");
    const QRegularExpressionMatch sm = reLeadAmineStereo.match(name);
    if (!sm.hasMatch()) return QString();
    const QString pfx = sm.captured(1);
    name = name.mid(pfx.length());
    return pfx;
}

struct RingAmineSubGroup {
    QStringList locs;
    QString name;
};

bool parsePrefixedRingSubs(const QString &cleanName,
                           std::vector<RingAmineSubGroup> &ringSubs,
                           QString &ringRoot) {
    if (cleanName.isEmpty() || !cleanName[0].isDigit()) return false;
    int pos = 0;
    const int len = cleanName.length();
    bool ok = true;
    while (pos < len) {
        if (!cleanName[pos].isDigit()) {
            if (!ringSubs.empty() && cleanName.mid(pos).endsWith(QLatin1String("yl"))) {
                ringRoot = cleanName.mid(pos);
                return true;
            }
            return false;
        }
        const int locStart = pos;
        while (pos < len && (cleanName[pos].isDigit() || cleanName[pos] == ',')) pos++;
        if (pos >= len || cleanName[pos] != '-') return false;
        const QString locStr = cleanName.mid(locStart, pos - locStart);
        const QStringList locs = locStr.split(',', Qt::SkipEmptyParts);
        if (locs.isEmpty()) return false;
        pos++;

        const int locCount = static_cast<int>(locs.size());
        if (locCount > 1) {
            const QString simplePfx = multiPrefix(locCount);
            const QString complexPfx = (locCount == 2) ? QStringLiteral("bis")
                                     : (locCount == 3) ? QStringLiteral("tris")
                                     : (locCount == 4) ? QStringLiteral("tetrakis")
                                     : (locCount == 5) ? QStringLiteral("pentakis")
                                     : (locCount == 6) ? QStringLiteral("hexakis")
                                                       : QString();
            if (!complexPfx.isEmpty() && cleanName.mid(pos).startsWith(complexPfx)) {
                pos += complexPfx.length();
            } else if (!simplePfx.isEmpty() && cleanName.mid(pos).startsWith(simplePfx)) {
                pos += simplePfx.length();
            } else {
                return false;
            }
        }

        QString subName;
        if (pos < len && (cleanName[pos] == '(' || cleanName[pos] == '[')) {
            const QChar openChar = cleanName[pos];
            const QChar closeChar = (openChar == '(') ? ')' : ']';
            int depth = 0;
            const int subStart = pos;
            while (pos < len) {
                if (cleanName[pos] == openChar) depth++;
                else if (cleanName[pos] == closeChar) {
                    depth--;
                    if (depth == 0) { pos++; break; }
                }
                pos++;
            }
            if (depth != 0) return false;
            subName = cleanName.mid(subStart, pos - subStart);
        } else {
            QString matched;
            for (int n = 20; n >= 1; --n) {
                const QString alkyl = chainRoot(n) + QLatin1String("yl");
                if (cleanName.mid(pos).startsWith(alkyl)) {
                    matched = alkyl;
                    break;
                }
            }
            if (matched.isEmpty()) {
                for (const QString &hal : {QStringLiteral("fluoro"), QStringLiteral("chloro"),
                                           QStringLiteral("bromo"), QStringLiteral("iodo")}) {
                    if (cleanName.mid(pos).startsWith(hal)) {
                        matched = hal;
                        break;
                    }
                }
            }
            if (matched.isEmpty()) {
                for (const QString &oth : {QStringLiteral("amino"), QStringLiteral("hydroxy"),
                                           QStringLiteral("cyano"), QStringLiteral("nitro"),
                                           QStringLiteral("nitroso"), QStringLiteral("oxo")}) {
                    if (cleanName.mid(pos).startsWith(oth)) {
                        matched = oth;
                        break;
                    }
                }
            }
            if (matched.isEmpty()) return false;
            subName = matched;
            pos += matched.length();
        }

        ringSubs.push_back({locs, subName});
        if (pos < len) {
            if (cleanName[pos] == '-') {
                if (pos + 1 < len && cleanName[pos + 1].isDigit()) {
                    pos++;
                } else {
                    return false;
                }
            } else {
                ringRoot = cleanName.mid(pos);
                return ok && ringRoot.endsWith(QLatin1String("yl"));
            }
        }
    }
    return false;
}

QString normalizeExoAmineBranch(QString s) {
    if (s == QLatin1String("(1-phenylmethyl)") || s == QLatin1String("1-phenylmethyl") ||
        s == QLatin1String("(phenylmethyl)") || s == QLatin1String("phenylmethyl")) {
        return QStringLiteral("benzyl");
    }
    if (s.startsWith(QLatin1String("(1-")) && s.endsWith(QLatin1String("methyl)"))) {
        QString inner = s.mid(3, s.length() - 10);
        if (inner.startsWith('(') && inner.endsWith(')')) {
            inner = inner.mid(1, inner.length() - 2);
            return QLatin1Char('(') + inner + QStringLiteral("methyl)");
        }
    } else if (s.startsWith(QLatin1String("1-")) && s.endsWith(QLatin1String("methyl"))) {
        QString inner = s.mid(2, s.length() - 8);
        if (inner.startsWith('(') && inner.endsWith(')')) {
            inner = inner.mid(1, inner.length() - 2);
            return QLatin1Char('(') + inner + QStringLiteral("methyl)");
        }
    }
    return s;
}

} // namespace

bool iupacTryResolveRingAmineParent(const Section4RingAmineParentInput &in,
                                    QString &outParentName,
                                    QString &outRingStereoPfx,
                                    std::vector<Section4AmineSub> &outSubs) {
    const Section4BranchQuery bq{in.env.g, in.env.mol, in.ringNei, in.nNode, &in.sssrRings, {}, &in.stereo};
    const QString rName = iupacNameSection4Branch(bq);
    if (rName.isEmpty()) return false;

    QString cleanName = rName;
    if (iupacIsEntirelyBracketEnclosed(cleanName)) {
        cleanName = cleanName.mid(1, cleanName.length() - 2);
    }

    outRingStereoPfx = peelLeadingAmineStereo(cleanName);

    if (cleanName == QLatin1String("phenyl")) {
        outParentName = QStringLiteral("aniline");
        return true;
    }
    if (cleanName.endsWith(QLatin1String("phenyl"))) {
        const QString prefix = cleanName.left(cleanName.length() - 6);
        if (prefix.count('-') != 1) return false;
        const QString subName = prefix.split('-').last();
        if (subName == QLatin1String("fluoro") || subName == QLatin1String("chloro") ||
            subName == QLatin1String("bromo") || subName == QLatin1String("iodo") ||
            subName == QLatin1String("methyl") || subName == QLatin1String("ethyl") ||
            subName == QLatin1String("propyl") || subName == QLatin1String("butyl") ||
            subName == QLatin1String("pentyl") || subName == QLatin1String("hexyl") ||
            subName == QLatin1String("heptyl") || subName == QLatin1String("octyl")) {
            outParentName = QStringLiteral("aniline");
            outSubs.push_back({prefix, subName});
            return true;
        }
        return false;
    }
    if (!cleanName.endsWith(QLatin1String("yl"))) return false;

    std::vector<RingAmineSubGroup> ringSubs;
    QString ringRoot;
    const bool parseOk = parsePrefixedRingSubs(cleanName, ringSubs, ringRoot);
    if (parseOk && !ringRoot.isEmpty() && !ringSubs.empty()) {
        outParentName = ringRoot.left(ringRoot.length() - 2) +
            (!ringRoot.contains(QLatin1String("-yl")) ? QStringLiteral("anamine") : QStringLiteral("amine"));
        for (const auto &rg : ringSubs) {
            for (const auto &loc : rg.locs) {
                outSubs.push_back({loc + QLatin1Char('-') + rg.name, rg.name});
            }
        }
    } else {
        outParentName = cleanName.left(cleanName.length() - 2) +
            (!cleanName.contains(QLatin1String("-yl")) ? QStringLiteral("anamine") : QStringLiteral("amine"));
    }
    return true;
}

bool tryNameSection4ExocyclicRingAmine(const Section4Env &env, IupacResult &outRes) {
    const Graph &g = env.g;
    int countN = 0, countOtherHeavy = 0, countHalogen = 0;
    for (const auto &n : g.nodes) {
        if (n.atomicNumber == 7) countN++;
        else if (n.atomicNumber == 9 || n.atomicNumber == 17 || n.atomicNumber == 35 || n.atomicNumber == 53) countHalogen++;
        else if (n.atomicNumber > 1 && n.atomicNumber != 6 && n.atomicNumber != 16) countOtherHeavy++;
    }
    if (countN != 2 || countOtherHeavy != 0 || countHalogen != 0) return false;

    int nNode1 = -1, nNode2 = -1;
    for (size_t i = 0; i < g.nodes.size(); ++i) {
        if (g.nodes[i].atomicNumber == 7) {
            if (nNode1 == -1) nNode1 = static_cast<int>(i);
            else nNode2 = static_cast<int>(i);
        }
    }
    if (nNode1 == -1 || nNode2 == -1) return false;

    const std::vector<std::set<int>> sssrRings = iupacCollectGraphSSSRRings(env.mol, env.indigoToGraphIdx);
    std::set<int> allRingAtoms;
    for (const auto &r : sssrRings) allRingAtoms.insert(r.begin(), r.end());

    const bool n1InAnyRing = allRingAtoms.count(nNode1);
    const bool n2InAnyRing = allRingAtoms.count(nNode2);
    if (n1InAnyRing == n2InAnyRing) return false;

    const int ringN = n1InAnyRing ? nNode1 : nNode2;
    const int exoN = n1InAnyRing ? nNode2 : nNode1;
    std::set<int> parentRing;
    for (const auto &r : sssrRings) {
        if (r.count(ringN)) {
            parentRing = r;
            break;
        }
    }

    bool bondedToSameRing = false;
    for (int nei : g.nodes[exoN].neighbors) {
        if (parentRing.count(nei)) {
            bondedToSameRing = true;
            break;
        }
    }
    if (!bondedToSameRing) return false;

    std::vector<int> alkylNeighbors;
    for (size_t j = 0; j < g.nodes[exoN].neighbors.size(); ++j) {
        const int nei = g.nodes[exoN].neighbors[j];
        if (!parentRing.count(nei) && g.nodes[nei].atomicNumber == 6 && g.nodes[exoN].bondOrders[j] == 1) {
            alkylNeighbors.push_back(nei);
        }
    }
    if (alkylNeighbors.empty() || alkylNeighbors.size() > 2) return false;

    std::vector<int> atomsToRemove;
    for (int cNode : alkylNeighbors) {
        std::vector<int> q = {cNode};
        std::set<int> visited = {cNode};
        while (!q.empty()) {
            const int front = q.front();
            q.erase(q.begin());
            atomsToRemove.push_back(front);
            for (int nei : g.nodes[front].neighbors) {
                if (nei != exoN && !visited.count(nei) && g.nodes[nei].atomicNumber > 1) {
                    visited.insert(nei);
                    q.push_back(nei);
                }
            }
        }
    }

    env.ensureStereo();
    const std::map<std::pair<int, int>, QChar> &amineBondCIP = env.getBondCIP();
    std::set<int> exoHandledStereo;
    std::set<std::pair<int, int>> exoHandledBonds;
    Section4StereoState stereoState{env.stereoByGraphId, amineBondCIP, &exoHandledStereo, &exoHandledBonds};
    const std::set<int> branchAtomSet(atomsToRemove.begin(), atomsToRemove.end());

    std::vector<QString> exoSubsts;
    for (int cNode : alkylNeighbors) {
        const Section4BranchQuery bq{g, env.mol, cNode, exoN, &sssrRings, {exoN}, &stereoState};
        const QString s = iupacNameSection4Branch(bq);
        if (s.isEmpty()) {
            outRes = {false, QString(), QStringLiteral("Branched, ring, or unsaturated chains on N-substituted exocyclic amines are not supported")};
            return true;
        }
        exoSubsts.push_back(normalizeExoAmineBranch(s));
    }
    for (const auto &kv : env.stereoByGraphId) {
        if (branchAtomSet.count(kv.first) && !exoHandledStereo.count(kv.first)) {
            outRes = {false, QString(), QStringLiteral("Stereochemistry in this structure is not supported for naming yet.")};
            return true;
        }
    }
    for (const auto &kv : amineBondCIP) {
        if ((branchAtomSet.count(kv.first.first) || branchAtomSet.count(kv.first.second)) &&
            !exoHandledBonds.count(kv.first)) {
            outRes = {false, QString(), QStringLiteral("Stereochemistry in this structure is not supported for naming yet.")};
            return true;
        }
    }

    const int bareMol = indigoClone(env.mol);
    bool removeOk = (bareMol >= 0);
    std::vector<int> remIndigoIdx;
    if (removeOk) {
        for (int graphIdx : atomsToRemove) {
            int indIdx = -1;
            for (const auto &kv : env.indigoToGraphIdx) {
                if (kv.second == graphIdx) { indIdx = kv.first; break; }
            }
            if (indIdx != -1) {
                remIndigoIdx.push_back(indIdx);
                const int aHandle = indigoGetAtom(bareMol, indIdx);
                if (aHandle > 0) {
                    const int nIt = indigoIterateNeighbors(aHandle);
                    if (nIt >= 0) {
                        int nb = 0;
                        while ((nb = indigoNext(nIt)) > 0) {
                            if (indigoAtomicNumber(nb) == 1) remIndigoIdx.push_back(indigoIndex(nb));
                            indigoFree(nb);
                        }
                        if (nb < 0) removeOk = false;
                        indigoFree(nIt);
                    }
                    indigoFree(aHandle);
                } else {
                    removeOk = false;
                }
            } else {
                removeOk = false;
            }
        }
    }
    if (!removeOk) {
        if (bareMol >= 0) indigoFree(bareMol);
        return false;
    }

    std::sort(remIndigoIdx.begin(), remIndigoIdx.end());
    remIndigoIdx.erase(std::unique(remIndigoIdx.begin(), remIndigoIdx.end()), remIndigoIdx.end());
    if (!remIndigoIdx.empty()) {
        indigoRemoveAtoms(bareMol, static_cast<int>(remIndigoIdx.size()), remIndigoIdx.data());
    }
    const IupacResult bareRes = IupacNamer::generateName(bareMol);
    indigoFree(bareMol);
    if (!bareRes.success || !bareRes.name.endsWith(QLatin1String("amine"))) return false;

    QString bareParent = bareRes.name;
    const QString parentStereoPfx = peelLeadingAmineStereo(bareParent);
    if (parentStereoPfx.isEmpty()) {
        for (const auto &kv : env.stereoByGraphId) {
            if (!branchAtomSet.count(kv.first)) {
                outRes = {false, QString(), QStringLiteral("Stereochemistry in this structure is not supported for naming yet.")};
                return true;
            }
        }
    }
    std::vector<Section4AmineSub> substituents;
    const int dashPos = bareParent.indexOf('-');
    if (dashPos > 0) {
        const QString locantStr = bareParent.left(dashPos);
        bool isDigit = true;
        for (int i = 0; i < locantStr.length(); ++i) {
            if (!locantStr.at(i).isDigit()) { isDigit = false; break; }
        }
        if (isDigit) {
            const QString remainder = bareParent.mid(dashPos + 1);
            for (int n = 20; n >= 1; --n) {
                const QString alkyl = chainRoot(n) + QLatin1String("yl");
                if (remainder.startsWith(alkyl)) {
                    substituents.push_back({locantStr + QLatin1Char('-') + alkyl, alkyl});
                    bareParent = remainder.mid(alkyl.length());
                    break;
                }
            }
        }
    }
    for (const auto &exoSub : exoSubsts) {
        substituents.push_back({QStringLiteral("N-") + exoSub, exoSub});
    }

    outRes = {true, parentStereoPfx + iupacAssembleGroupedAmineName(std::move(substituents), bareParent), QString()};
    return true;
}

bool tryNameSection4CarbamateEster(const Section4Env &env, IupacResult &outRes) {
    const Graph &g = env.g;
    int countC = 0, countN = 0, countO = 0, countOtherHeavy = 0, numEdges = 0;
    for (const auto &n : g.nodes) {
        numEdges += static_cast<int>(n.neighbors.size());
        if (n.atomicNumber == 6) countC++;
        else if (n.atomicNumber == 7) countN++;
        else if (n.atomicNumber == 8) countO++;
        else if (n.atomicNumber > 1) countOtherHeavy++;
    }
    numEdges /= 2;
    const bool isAcyclic = (numEdges == static_cast<int>(g.nodes.size()) - 1);
    if (!isAcyclic || countN != 1 || countO != 2 || countOtherHeavy != 0) return false;

    int carbamateCarbon = -1, nNode = -1, esterO = -1;
    for (size_t i = 0; i < g.nodes.size(); ++i) {
        if (g.nodes[i].atomicNumber != 6) continue;
        int dblO = -1, sglO = -1, sglN = -1;
        bool otherJunk = false;
        for (size_t j = 0; j < g.nodes[i].neighbors.size(); ++j) {
            const int nei = g.nodes[i].neighbors[j];
            const int order = g.nodes[i].bondOrders[j];
            const int nz = g.nodes[nei].atomicNumber;
            if (nz == 8 && order == 2) dblO = nei;
            else if (nz == 8 && order == 1) sglO = nei;
            else if (nz == 7 && order == 1) sglN = nei;
            else otherJunk = true;
        }
        if (!otherJunk && dblO != -1 && sglO != -1 && sglN != -1) {
            carbamateCarbon = static_cast<int>(i);
            nNode = sglN;
            esterO = sglO;
            break;
        }
    }
    if (carbamateCarbon == -1) return false;

    int esterAlkylRoot = -1, esterOOtherCount = 0;
    for (int nei : g.nodes[esterO].neighbors) {
        if (nei == carbamateCarbon) continue;
        if (g.nodes[nei].atomicNumber != 6) { esterOOtherCount = -1; break; }
        esterOOtherCount++;
        esterAlkylRoot = nei;
    }
    if (esterOOtherCount != 1) return false;

    int nSubCarbon = -1, nExtraCount = 0;
    bool nOk = true;
    for (int nei : g.nodes[nNode].neighbors) {
        if (nei == carbamateCarbon) continue;
        if (g.nodes[nei].atomicNumber != 6) { nOk = false; break; }
        nExtraCount++;
        nSubCarbon = nei;
    }
    if (!nOk || nExtraCount > 1) return false;

    env.ensureStereo();
    const std::map<std::pair<int, int>, QChar> &carbBondCIP = env.getBondCIP();
    std::set<int> carbHandledStereo;
    std::set<std::pair<int, int>> carbHandledBonds;
    Section4StereoState carbStereo{env.stereoByGraphId, carbBondCIP, &carbHandledStereo, &carbHandledBonds};
    const Section4BranchQuery ebq{g, env.mol, esterAlkylRoot, esterO, nullptr, {esterO}, &carbStereo};
    const QString esterName = iupacNameSection4Branch(ebq);
    QString nSubName;
    if (nSubCarbon != -1) {
        const Section4BranchQuery nbq{g, env.mol, nSubCarbon, nNode, nullptr, {nNode}, &carbStereo};
        nSubName = iupacNameSection4Branch(nbq);
    }
    if (esterName.isEmpty() || (nSubCarbon != -1 && nSubName.isEmpty())) {
        outRes = {false, QString(), QStringLiteral("Branched or ring substituents on carbamate esters are not supported")};
        return true;
    }
    for (const auto &kv : env.stereoByGraphId) {
        if (!carbHandledStereo.count(kv.first)) {
            outRes = {false, QString(), QStringLiteral("Stereochemistry in this structure is not supported for naming yet.")};
            return true;
        }
    }
    for (const auto &kv : carbBondCIP) {
        if (!carbHandledBonds.count(kv.first)) {
            outRes = {false, QString(), QStringLiteral("Stereochemistry in this structure is not supported for naming yet.")};
            return true;
        }
    }
    const int expectedC = 1 + iupacCountCarbonSubtree(esterAlkylRoot, esterO, g) +
        (nSubCarbon != -1 ? iupacCountCarbonSubtree(nSubCarbon, nNode, g) : 0);
    if (expectedC != countC) {
        outRes = {false, QString(), QStringLiteral("Carbamate esters with additional substituents or functional groups are not supported in this phase")};
        return true;
    }

    QString name = esterName + QLatin1Char(' ');
    if (nSubCarbon != -1) name += nSubName;
    name += QStringLiteral("carbamate");
    outRes = {true, name, QString()};
    return true;
}
