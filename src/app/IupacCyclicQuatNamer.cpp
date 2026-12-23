#include "IupacOniumSaltNamer.h"
#include "IupacChargedNamer.h"
#include "NameAssembly.h"
#include "indigo.h"
#include <QRegularExpression>
#include <QStringList>
#include <algorithm>
#include <queue>

namespace {

int skipLeadingStereoParen(const QString &name, int spanStart, int limit) {
    if (spanStart < limit && name[spanStart] == '(') {
        int d = 0;
        for (int k = spanStart; k < limit; ++k) {
            if (name[k] == '(') d++;
            else if (name[k] == ')' && --d == 0) {
                if (k + 1 < limit && name[k + 1] == '-') return k + 2;
                break;
            }
        }
    }
    return spanStart;
}

QString deriveExpectedRingStem(const Graph &locG,
                               const std::vector<std::set<int>> &locRings,
                               int nGIdx,
                               std::set<int> &targetRing) {
    int nRingsContainingN = 0;
    for (const auto &r : locRings) {
        if (r.count(nGIdx)) { nRingsContainingN++; targetRing = r; }
    }
    if (nRingsContainingN != 1) return QString();
    int nCnt = 0, oCnt = 0;
    for (int rn : targetRing) {
        if (locG.nodes[rn].atomicNumber == 7) nCnt++;
        else if (locG.nodes[rn].atomicNumber == 8) oCnt++;
    }
    if (targetRing.size() == 5 && nCnt == 1 && oCnt == 0) return QStringLiteral("pyrrolidin");
    if (targetRing.size() == 6 && nCnt == 1 && oCnt == 0) return QStringLiteral("piperidin");
    if (targetRing.size() == 6 && nCnt == 2 && oCnt == 0) return QStringLiteral("piperazin");
    if (targetRing.size() == 6 && nCnt == 1 && oCnt == 1) return QStringLiteral("morpholin");
    if (targetRing.size() == 7 && nCnt == 1 && oCnt == 0) return QStringLiteral("azepan");
    return QString();
}

struct DupRingProbeInput {
    int mol = -1;
    int nIdxSR = -1;
    int nGIdx = -1;
    const Graph &locG;
    const std::set<int> &targetRing;
    const std::vector<int> &remClone;
};

QString disambiguateDupRingQuat(const DupRingProbeInput &in,
                                const QString &baseNameSR,
                                const QString &remSubName,
                                const QString &expectedStem) {
    QRegularExpression reDup(QStringLiteral("(?<![0-9,])(\\d+),(\\d+)-di\\((%1)-1-yl\\)")
                                 .arg(QRegularExpression::escape(expectedStem)));
    const auto dm = reDup.match(baseNameSR);
    if (!dm.hasMatch()) return QString();
    const QString loc1 = dm.captured(1);
    const QString loc2 = dm.captured(2);

    int bestRingC = -1, bestDist = -1;
    std::map<int, int> distMap;
    std::queue<int> bfs;
    bfs.push(in.nGIdx);
    distMap[in.nGIdx] = 0;
    while (!bfs.empty()) {
        const int cur = bfs.front();
        bfs.pop();
        for (int nb : in.locG.nodes[cur].neighbors) {
            if (in.targetRing.count(nb) && !distMap.count(nb)) {
                distMap[nb] = distMap[cur] + 1;
                bfs.push(nb);
                if (in.locG.nodes[nb].atomicNumber == 6 && in.locG.nodes[nb].neighbors.size() == 2 &&
                    distMap[nb] > bestDist) {
                    bestDist = distMap[nb];
                    bestRingC = nb;
                }
            }
        }
    }
    if (bestRingC == -1) return QString();

    const int probeF = indigoClone(in.mol);
    if (probeF < 0) return QString();
    const int nPf = indigoGetAtom(probeF, in.nIdxSR);
    const int targetC = indigoGetAtom(probeF, in.locG.nodes[bestRingC].indigoIdx);
    if (nPf < 0 || targetC < 0) {
        if (nPf >= 0) indigoFree(nPf);
        if (targetC >= 0) indigoFree(targetC);
        indigoFree(probeF);
        return QString();
    }
    indigoSetCharge(nPf, 0);
    indigoFree(nPf);
    const int fAtom = indigoAddAtom(probeF, "F");
    const int bF = (fAtom >= 0) ? indigoAddBond(targetC, fAtom, 1) : -1;
    if (bF >= 0) indigoFree(bF);
    if (fAtom >= 0) indigoFree(fAtom);
    indigoFree(targetC);
    if (bF < 0) { indigoFree(probeF); return QString(); }

    std::vector<int> rmF;
    for (int origIdx : in.remClone) {
        const int h = indigoGetAtom(probeF, origIdx);
        if (h >= 0) { rmF.push_back(indigoIndex(h)); indigoFree(h); }
    }
    indigoRemoveAtoms(probeF, static_cast<int>(rmF.size()), rmF.data());
    IupacResult pRes;
    if (indigoCountComponents(probeF) == 1) {
        indigoAromatize(probeF);
        pRes = IupacNamer::generateName(probeF);
    }
    indigoFree(probeF);
    if (!pRes.success) return QString();

    QRegularExpression reProbeLoc(QStringLiteral("(?<![0-9,])(\\d+)-\\(\\d+-fluoro%1-1-yl\\)")
                                      .arg(QRegularExpression::escape(expectedStem)));
    const auto pm = reProbeLoc.match(pRes.name);
    if (!pm.hasMatch()) return QString();
    const QString qLoc = pm.captured(1);
    const QString uLoc = (qLoc == loc1) ? loc2 : ((qLoc == loc2) ? loc1 : QString());
    if (uLoc.isEmpty()) return QString();

    int spanStart = 0, dParen = 0;
    const int dmStart = dm.capturedStart();
    for (int k = dmStart - 1; k >= 0; --k) {
        const QChar ch = baseNameSR[k];
        if (ch == ')' || ch == ']' || ch == '}') dParen++;
        else if (ch == '(' || ch == '[' || ch == '{') {
            if (dParen == 0) { spanStart = k + 1; break; }
            dParen--;
        }
    }
    spanStart = skipLeadingStereoParen(baseNameSR, spanStart, dmStart);
    static const QRegularExpression rePolyEnd(QStringLiteral("(?:bi|tri|tetra|penta|hexa)cyclo\\["));
    const auto stm = rePolyEnd.match(baseNameSR, dm.capturedEnd());
    const int stemPos = stm.hasMatch() ? stm.capturedStart() : dm.capturedEnd();
    const QString remTok = wrapComplexTokenForInsertion(remSubName);
    const QString qInner = QString("1-%1%2-1-ium-1-yl").arg(remTok, expectedStem);
    const QString qTok = QString("%1-%2").arg(qLoc, qInner.contains('(') ? ("[" + qInner + "]") : ("(" + qInner + ")"));
    const QString uTok = QString("%1-(%2-1-yl)").arg(uLoc, expectedStem);
    const QString cand = insertSubstituentSortedInSpan(baseNameSR, spanStart, stemPos, qTok, dm.captured(0), uTok);
    return (!cand.isEmpty() && hasBalancedDelimiters(cand)) ? cand : QString();
}

QString disambiguateMultiAzaPolyQuat(const DupRingProbeInput &in,
                                     const std::vector<int> &exoGIndices,
                                     const QString &baseNameSR) {
    static const QRegularExpression reMultiAzaPoly(QStringLiteral(
        "(?<![0-9,a-z])(\\d+(?:,\\d+)+)-(di|tri|tetra)aza(?=(?:[a-z0-9,-]+)?(?:bi|tri|tetra|penta|hexa|hepta|octa|nona)cyclo(\\[[^\\]]+\\]))"));
    auto amIt = reMultiAzaPoly.globalMatch(baseNameSR);
    if (!amIt.hasNext()) return QString();
    const auto am = amIt.next();
    if (amIt.hasNext()) return QString();
    const QStringList azaLocs = am.captured(1).split(',');
    const QString origBracket = am.captured(3);

    int otherMeOrigIdx = -1;
    for (int exoG : exoGIndices) {
        if (in.locG.nodes[exoG].neighbors.size() == 1 && in.locG.nodes[exoG].atomicNumber == 6) {
            const int exIdx = in.locG.nodes[exoG].indigoIdx;
            if (std::find(in.remClone.begin(), in.remClone.end(), exIdx) == in.remClone.end()) {
                otherMeOrigIdx = exIdx;
                break;
            }
        }
    }
    if (otherMeOrigIdx < 0) return QString();

    int probeEth = indigoClone(in.mol);
    if (probeEth < 0) return QString();
    std::vector<int> rmEth;
    for (int origIdx : in.remClone) {
        const int h = indigoGetAtom(probeEth, origIdx);
        if (h >= 0) { rmEth.push_back(indigoIndex(h)); indigoFree(h); }
    }
    const int nPe = indigoGetAtom(probeEth, in.nIdxSR);
    const int mePe = indigoGetAtom(probeEth, otherMeOrigIdx);
    const int cAdd = indigoAddAtom(probeEth, "C");
    IupacResult pRes;
    if (rmEth.size() == in.remClone.size() && nPe >= 0 && mePe >= 0 && cAdd >= 0) {
        indigoSetCharge(nPe, 0);
        const int bh = indigoAddBond(mePe, cAdd, 1);
        if (bh >= 0) indigoFree(bh);
        indigoFree(nPe); indigoFree(mePe); indigoFree(cAdd);
        indigoRemoveAtoms(probeEth, static_cast<int>(rmEth.size()), rmEth.data());
        compactIndigoMol(probeEth);
        if (indigoCountComponents(probeEth) == 1) {
            indigoAromatize(probeEth);
            pRes = IupacNamer::generateName(probeEth);
        }
    } else {
        if (nPe >= 0) indigoFree(nPe);
        if (mePe >= 0) indigoFree(mePe);
        if (cAdd >= 0) indigoFree(cAdd);
    }
    indigoFree(probeEth);

    static const QRegularExpression reAnyPolyBr(QStringLiteral("(?:bi|tri|tetra|penta|hexa|hepta|octa|nona)cyclo(\\[[^\\]]+\\])"));
    const auto pmBr = pRes.success ? reAnyPolyBr.match(pRes.name) : QRegularExpressionMatch();
    if (!pRes.success || !pmBr.hasMatch() || pmBr.captured(1) != origBracket) return QString();

    const int spS = skipLeadingStereoParen(pRes.name, 0, pmBr.capturedStart());
    const QString subSeg = pRes.name.mid(spS, pmBr.capturedStart() - spS);
    static const QRegularExpression reEthSub(QStringLiteral("(?:^|(?<=\\)-)|(?<=-))(\\d+)-ethyl(?=-)"));
    QStringList foundQLocs;
    auto eIt = reEthSub.globalMatch(subSeg);
    while (eIt.hasNext()) {
        const auto em = eIt.next();
        int d = 0;
        for (int k = 0; k < em.capturedStart(); ++k) {
            if (subSeg[k] == '(' || subSeg[k] == '[' || subSeg[k] == '{') ++d;
            else if (subSeg[k] == ')' || subSeg[k] == ']' || subSeg[k] == '}') d = std::max(0, d - 1);
        }
        if (d == 0 && azaLocs.contains(em.captured(1))) foundQLocs.append(em.captured(1));
    }
    if (foundQLocs.size() != 1) return QString();

    const QString locQ = foundQLocs[0];
    QStringList remAzaLocs;
    for (const QString &l : azaLocs) {
        if (l != locQ) remAzaLocs.append(l);
    }
    const QString remPref = remAzaLocs.size() == 1 ? QString() : multiPrefix(static_cast<int>(remAzaLocs.size()));
    if (remAzaLocs.isEmpty() || (remAzaLocs.size() > 1 && remPref.isEmpty())) return QString();

    const QString repAza = QString("%1-%2aza-%3-azonia").arg(remAzaLocs.join(','), remPref, locQ);
    QString candNm = baseNameSR;
    candNm.replace(am.capturedStart(), am.capturedLength(), repAza);
    const int spOrig = skipLeadingStereoParen(candNm, 0, am.capturedStart());
    int skelStart = am.capturedStart();
    static const QRegularExpression reOxaPref(QStringLiteral("(?:\\d+(?:,\\d+)*-(?:di|tri|tetra|penta|hexa)?(?:oxa|thia)-)+$"));
    const auto oxm = reOxaPref.match(candNm.left(skelStart));
    if (oxm.hasMatch() && oxm.capturedStart() >= spOrig) skelStart = oxm.capturedStart();
    const QString finalNm = duplicateMethylLocantsInTopLevelSpan(candNm, spOrig, skelStart, {locQ});
    return (!finalNm.isEmpty() && hasBalancedDelimiters(finalNm)) ? finalNm : QString();
}

bool isValidCyclicQuatUpgrade(const QString &baseName,
                              const QString &upgraded,
                              const QString &expectedStem,
                              bool nHasOtherMethyl) {
    if (upgraded.isEmpty()) return false;
    static const QRegularExpression reGemDiMe(QStringLiteral("(?<![0-9,])(\\d+),\\1-dimethyl"));
    auto countGem = [](const QString &s) {
        int c = 0;
        auto it = reGemDiMe.globalMatch(s);
        while (it.hasNext()) { it.next(); ++c; }
        return c;
    };
    if (!nHasOtherMethyl && countGem(upgraded) > countGem(baseName)) return false;
    if (!expectedStem.isEmpty()) {
        const QRegularExpression reStemIum(
            QStringLiteral("(%1)-(\\d+)-ium").arg(QRegularExpression::escape(expectedStem)));
        auto it = reStemIum.globalMatch(upgraded);
        while (it.hasNext()) {
            const QString loc = it.next().captured(2);
            if ((expectedStem == QLatin1String("piperidin") ||
                 expectedStem == QLatin1String("pyrrolidin") ||
                 expectedStem == QLatin1String("azepan")) && loc != QLatin1String("1")) {
                return false;
            }
            if (expectedStem == QLatin1String("morpholin") && loc != QLatin1String("4")) return false;
            if (expectedStem == QLatin1String("piperazin") &&
                loc != QLatin1String("1") && loc != QLatin1String("4")) {
                return false;
            }
        }
    }
    static const QRegularExpression rePolyIum(QStringLiteral(
        "(?<![0-9,])(\\d+(?:,\\d+)*)-(?:di|tri|tetra)?aza(?:bi|tri|tetra|penta|hexa|hepta|octa|nona)cyclo\\[[^\\]]+\\][a-z0-9,-]*?-(\\d+)-ium"));
    auto pIt = rePolyIum.globalMatch(upgraded);
    while (pIt.hasNext()) {
        const auto pm = pIt.next();
        if (!pm.captured(1).split(',').contains(pm.captured(2))) return false;
    }
    return true;
}

} // namespace

bool tryNameCyclicOrZwitterionQuat(int mol, IupacResult &outRes) {
    int chgCountSR = 0, nPosSR = -1, nIdxSR = -1, oNegSR = -1, oIdxSR = -1;
    bool hasRadSR = false, hasIsoSR = false;
    const int itSR = indigoIterateAtoms(mol);
    if (itSR >= 0) {
        int ah = 0;
        while ((ah = indigoNext(itSR)) != 0) {
            int rad = 0;
            if (indigoGetRadicalElectrons(ah, &rad) == 1 && rad > 0) hasRadSR = true;
            if (indigoIsotope(ah) > 0) hasIsoSR = true;
            int chg = 0;
            indigoGetCharge(ah, &chg);
            if (chg != 0 && !isExemptDipolarChargeAtom(ah)) {
                chgCountSR++;
                const int z = indigoAtomicNumber(ah);
                if (z == 7 && chg == 1 && nPosSR == -1) { nPosSR = ah; nIdxSR = indigoIndex(ah); continue; }
                if (z == 8 && chg == -1 && oNegSR == -1) { oNegSR = ah; oIdxSR = indigoIndex(ah); continue; }
            }
            indigoFree(ah);
        }
        indigoFree(itSR);
    }

    const bool singleCycCat = (chgCountSR == 1 && nPosSR != -1);
    const bool cycZwit = (chgCountSR == 2 && nPosSR != -1 && oNegSR != -1 && isOxyAcidAnionOxygen(oNegSR));
    if ((!singleCycCat && !cycZwit) || hasRadSR || hasIsoSR || indigoCountSSSR(mol) < 1) {
        if (nPosSR != -1) indigoFree(nPosSR);
        if (oNegSR != -1) indigoFree(oNegSR);
        return false;
    }

    std::vector<int> cNeighborsIdx;
    int totalValSR = indigoCountImplicitHydrogens(nPosSR);
    bool allC1 = (totalValSR == 0);
    const int nItSR = indigoIterateNeighbors(nPosSR);
    if (nItSR >= 0) {
        int nei = 0;
        while ((nei = indigoNext(nItSR)) != 0) {
            const int bh = indigoBond(nei);
            const int ord = bh >= 0 ? indigoBondOrder(bh) : 0;
            if (bh >= 0) indigoFree(bh);
            totalValSR += ord;
            if (indigoAtomicNumber(nei) == 6 && ord == 1) cNeighborsIdx.push_back(indigoIndex(nei));
            else allC1 = false;
            indigoFree(nei);
        }
        indigoFree(nItSR);
    }
    indigoFree(nPosSR);
    if (oNegSR != -1) indigoFree(oNegSR);
    if (!allC1 || totalValSR != 4 || cNeighborsIdx.size() != 4) return false;

    Graph locG;
    std::map<int, int> locI2G;
    std::vector<std::set<int>> locRings;
    if (!buildLocalGraphForChargeHandler(mol, locG, locI2G, locRings) || !locI2G.count(nIdxSR)) return false;

    const int nGIdx = locI2G.at(nIdxSR);
    std::set<int> ringNeighborsOnN;
    bool nInAromRing = false;
    for (const auto &r : locRings) {
        if (!r.count(nGIdx)) continue;
        for (size_t k = 0; k < locG.nodes[nGIdx].neighbors.size(); ++k) {
            if (r.count(locG.nodes[nGIdx].neighbors[k])) {
                ringNeighborsOnN.insert(locG.nodes[nGIdx].neighbors[k]);
                if (locG.nodes[nGIdx].bondOrders[k] == 4) nInAromRing = true;
            }
        }
    }
    const int ringBondCount = static_cast<int>(ringNeighborsOnN.size());
    if (nInAromRing) return false;
    if (singleCycCat && ringBondCount == 4) {
        return tryNameSpiroQuaternaryCation(mol, nIdxSR, nGIdx, locG, locRings, outRes);
    }
    if (ringBondCount != 2 && ringBondCount != 3) return false;

    std::vector<int> exoGIndices;
    for (int cnIdx : cNeighborsIdx) {
        if (locI2G.count(cnIdx) && !ringNeighborsOnN.count(locI2G.at(cnIdx))) {
            exoGIndices.push_back(locI2G.at(cnIdx));
        }
    }
    if (exoGIndices.empty()) return false;

    struct ExoCandidate { int cGIdx; int ringAtoms; int atomCount; std::vector<int> indigoToRemove; };
    std::vector<ExoCandidate> candidates;
    std::set<int> forbiddenOrig;
    if (oIdxSR >= 0) forbiddenOrig.insert(oIdxSR);
    for (int cg : exoGIndices) {
        std::vector<int> remList;
        int rAtoms = 0;
        bool hitsForb = false;
        if (collectBranchForQuatRemoval(locG, cg, nGIdx, locRings, forbiddenOrig, remList, rAtoms, hitsForb) && !hitsForb) {
            candidates.push_back({cg, rAtoms, static_cast<int>(remList.size()), remList});
        }
    }
    std::sort(candidates.begin(), candidates.end(), [](const ExoCandidate &a, const ExoCandidate &b) {
        return (a.ringAtoms != b.ringAtoms) ? (a.ringAtoms < b.ringAtoms) : (a.atomCount < b.atomCount);
    });

    for (const auto &cand : candidates) {
        if (cand.ringAtoms > 6) continue;
        int clonedSR = indigoClone(mol);
        if (clonedSR < 0) continue;
        std::vector<int> remClone;
        for (int origIdx : cand.indigoToRemove) {
            const int h = indigoGetAtom(clonedSR, origIdx);
            if (h >= 0) { remClone.push_back(indigoIndex(h)); indigoFree(h); }
        }
        const int nClone = indigoGetAtom(clonedSR, nIdxSR);
        const int oClone = cycZwit ? indigoGetAtom(clonedSR, oIdxSR) : -1;
        if (remClone.size() != cand.indigoToRemove.size() || nClone < 0 || (cycZwit && oClone < 0)) {
            if (nClone >= 0) indigoFree(nClone);
            if (oClone >= 0) indigoFree(oClone);
            indigoFree(clonedSR);
            continue;
        }
        indigoSetCharge(nClone, 0);
        indigoFree(nClone);
        if (oClone >= 0) { indigoSetCharge(oClone, 0); indigoFree(oClone); }
        indigoRemoveAtoms(clonedSR, static_cast<int>(remClone.size()), remClone.data());
        compactIndigoMol(clonedSR);
        if (indigoCountComponents(clonedSR) != 1) { indigoFree(clonedSR); continue; }
        indigoAromatize(clonedSR);
        const QString remSubName = iupacNameSimpleBranch(locG, cand.cGIdx, nGIdx, locRings, {nGIdx}, mol);
        const IupacResult parentResSR = !remSubName.isEmpty() ? IupacNamer::generateName(clonedSR) : IupacResult{};
        indigoFree(clonedSR);
        if (remSubName.isEmpty() || !parentResSR.success) continue;

        const QString baseNameSR = cycZwit ? neutralAcidOrAlcoholToAnionName(parentResSR.name, 1) : parentResSR.name;
        if (baseNameSR.isEmpty()) continue;

        std::set<int> targetRing;
        const QString expectedStem = deriveExpectedRingStem(locG, locRings, nGIdx, targetRing);
        bool nHasOtherMethyl = false;
        for (int exoG : exoGIndices) {
            if (exoG != cand.cGIdx && locG.nodes[exoG].atomicNumber == 6 &&
                locG.nodes[exoG].neighbors.size() == 1 && locG.nodes[exoG].totalH == 3) {
                nHasOtherMethyl = true;
            }
        }
        const bool nIsAttach = (ringBondCount == 2 && exoGIndices.size() == 2);
        QString upgraded = upgradeNeutralRingToQuatToken(baseNameSR, remSubName, ringBondCount, nIsAttach, expectedStem);
        if (!isValidCyclicQuatUpgrade(baseNameSR, upgraded, expectedStem, nHasOtherMethyl)) upgraded.clear();
        const DupRingProbeInput probeIn{mol, nIdxSR, nGIdx, locG, targetRing, cand.indigoToRemove};
        if (upgraded.isEmpty() && !expectedStem.isEmpty() && ringBondCount == 2 && !targetRing.empty() && !cycZwit) {
            upgraded = disambiguateDupRingQuat(probeIn, baseNameSR, remSubName, expectedStem);
        }
        if (upgraded.isEmpty() && !cycZwit && ringBondCount == 2 && remSubName == QLatin1String("methyl")) {
            upgraded = disambiguateMultiAzaPolyQuat(probeIn, exoGIndices, baseNameSR);
        }
        if (!upgraded.isEmpty()) {
            outRes = {true, upgraded, QString()};
            return true;
        }
    }
    return false;
}
