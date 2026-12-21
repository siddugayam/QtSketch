#include "IupacOniumSaltNamer.h"
#include "IupacChargedNamer.h"
#include "NameAssembly.h"
#include "indigo.h"
#include <QRegularExpression>
#include <algorithm>
#include <vector>

namespace {

bool tryExocyclicIminium(int mol,
                         int nH,
                         int nIdx,
                         const std::vector<int> &oNegIdx,
                         IupacResult &outRes) {
    if (indigoCountImplicitHydrogens(nH) != 0) return false;
    int dblC = -1;
    std::vector<int> sglC;
    bool ok = true;
    const int nIt = indigoIterateNeighbors(nH);
    if (nIt >= 0) {
        int nei = 0;
        while ((nei = indigoNext(nIt)) != 0) {
            const int z = indigoAtomicNumber(nei);
            const int bh = indigoBond(nei);
            const int ord = bh >= 0 ? indigoBondOrder(bh) : 0;
            if (bh >= 0) indigoFree(bh);
            if (z == 6 && ord == 2 && dblC == -1) dblC = indigoIndex(nei);
            else if (z == 6 && ord == 1) sglC.push_back(indigoIndex(nei));
            else ok = false;
            indigoFree(nei);
        }
        indigoFree(nIt);
    }
    if (!ok || dblC == -1 || sglC.size() != 2) return false;

    Graph locG;
    std::map<int, int> locI2G;
    std::vector<std::set<int>> locRings;
    if (!buildLocalGraphForChargeHandler(mol, locG, locI2G, locRings) || !locI2G.count(nIdx)) return false;

    const int nG = locI2G.at(nIdx);
    const std::set<int> forb(oNegIdx.begin(), oNegIdx.end());
    struct AlkCand { int len; std::vector<int> origIdx; QString name; };
    std::vector<AlkCand> cands;
    for (int ci : sglC) {
        if (!locI2G.count(ci)) continue;
        std::vector<int> rem;
        int rA = 0;
        bool hitsF = false;
        if (collectBranchForQuatRemoval(locG, locI2G.at(ci), nG, locRings, forb, rem, rA, hitsF) &&
            !hitsF && rA == 0 && (rem.size() == 1 || rem.size() == 2)) {
            bool straight = true;
            for (int oi : rem) {
                const GraphNode &gn = locG.nodes[locI2G.at(oi)];
                if (gn.atomicNumber != 6) straight = false;
                for (int bo : gn.bondOrders) {
                    if (bo != 1) straight = false;
                }
            }
            if (straight) cands.push_back({static_cast<int>(rem.size()), rem, rem.size() == 1 ? QStringLiteral("methyl") : QStringLiteral("ethyl")});
        }
    }
    std::sort(cands.begin(), cands.end(), [](const AlkCand &a, const AlkCand &b) { return a.len < b.len; });

    for (const auto &c : cands) {
        int cl = indigoClone(mol);
        if (cl < 0) continue;
        const int nCl = indigoGetAtom(cl, nIdx);
        if (nCl >= 0) { indigoSetCharge(nCl, 0); indigoFree(nCl); }
        std::vector<int> rmOrig = c.origIdx;
        indigoRemoveAtoms(cl, static_cast<int>(rmOrig.size()), rmOrig.data());
        if (indigoCountComponents(cl) != 1) { indigoFree(cl); continue; }
        const std::vector<int> postONeg = collectPostRemovalONegAndNeutralize(cl);
        if (postONeg.size() != oNegIdx.size()) { indigoFree(cl); continue; }
        indigoAromatize(cl);
        const IupacResult nRes = IupacNamer::generateName(cl);
        const QString nm = nRes.success ? applyOxyAcidAnionList(cl, nRes.name, postONeg) : QString();
        indigoFree(cl);
        if (nm.isEmpty()) continue;

        static const QRegularExpression reIm(QStringLiteral(
            "((?:\\([EZ]\\)-)?)(\\[(?:[^\\[\\]]|\\[[^\\[\\]]*\\])*\\]|\\((?:[^()]|\\([^()]*\\))*\\)|methyl|ethyl|propyl|butyl)imino"));
        auto it = reIm.globalMatch(nm);
        if (!it.hasNext()) continue;
        const auto m = it.next();
        if (it.hasNext()) continue;

        const QString stPref = m.captured(1);
        QString exRaw = m.captured(2);
        if ((exRaw.startsWith('(') && exRaw.endsWith(')')) || (exRaw.startsWith('[') && exRaw.endsWith(']'))) {
            int d = 0;
            bool full = true;
            for (int pi = 0; pi < exRaw.length() - 1; ++pi) {
                if (exRaw[pi] == '(' || exRaw[pi] == '[') d++;
                else if (exRaw[pi] == ')' || exRaw[pi] == ']') d--;
                if (d == 0) { full = false; break; }
            }
            if (full) exRaw = exRaw.mid(1, exRaw.length() - 2);
        }
        QString azTok;
        if (exRaw == c.name) {
            azTok = stPref + QStringLiteral("(di") + c.name + QStringLiteral("azaniumylidene)");
        } else {
            const bool cFirst = alphabetizationKey(c.name).toLower() < alphabetizationKey(exRaw).toLower();
            const QString inner = wrapComplexTokenForInsertion(cFirst ? c.name : exRaw) +
                                  wrapComplexTokenForInsertion(cFirst ? exRaw : c.name) +
                                  QStringLiteral("azaniumylidene");
            azTok = stPref + (inner.contains('[') ? ("{" + inner + "}")
                                                  : (inner.contains('(') ? ("[" + inner + "]") : ("(" + inner + ")")));
        }
        int repStart = m.capturedStart(), repLen = m.capturedLength();
        if (stPref.isEmpty() && repStart > 0 && repStart + repLen < nm.length() &&
            ((nm[repStart - 1] == '[' && nm[repStart + repLen] == ']') ||
             (nm[repStart - 1] == '(' && nm[repStart + repLen] == ')')) &&
            (azTok.startsWith('(') || azTok.startsWith('[') || azTok.startsWith('{'))) {
            repStart--;
            repLen += 2;
        }
        QString out = replaceAndUpgradeEnclosingBrackets(nm, repStart, repLen, azTok);
        if (!out.isEmpty()) {
            const int netChg = 1 - static_cast<int>(oNegIdx.size());
            if (netChg < 0) out += QString("(%1-)").arg(-netChg);
            outRes = {true, out, QString()};
            return true;
        }
    }
    return false;
}

bool tryEndocyclicIminium(int mol,
                          int nH,
                          int nIdx,
                          const std::vector<int> &oNegIdx,
                          IupacResult &outRes) {
    if (indigoCountImplicitHydrogens(nH) != 0) return false;
    int dblC = -1, dblBondIdx = -1;
    std::vector<int> sglC;
    bool ok = true;
    const int nIt = indigoIterateNeighbors(nH);
    if (nIt >= 0) {
        int nei = 0;
        while ((nei = indigoNext(nIt)) != 0) {
            const int z = indigoAtomicNumber(nei);
            const int bh = indigoBond(nei);
            const int ord = bh >= 0 ? indigoBondOrder(bh) : 0;
            const int bIdx = bh >= 0 ? indigoIndex(bh) : -1;
            if (bh >= 0) indigoFree(bh);
            if (z == 6 && ord == 2 && dblC == -1) { dblC = indigoIndex(nei); dblBondIdx = bIdx; }
            else if (z == 6 && ord == 1) sglC.push_back(indigoIndex(nei));
            else ok = false;
            indigoFree(nei);
        }
        indigoFree(nIt);
    }
    if (!ok || dblC == -1 || dblBondIdx < 0 || sglC.size() != 2) return false;

    Graph locG;
    std::map<int, int> locI2G;
    std::vector<std::set<int>> locRings;
    if (!buildLocalGraphForChargeHandler(mol, locG, locI2G, locRings) ||
        !locI2G.count(nIdx) || !locI2G.count(dblC)) {
        return false;
    }
    const int nG = locI2G.at(nIdx), cG = locI2G.at(dblC);
    bool same56Ring = false;
    bool ring5SatUnsub = false;
    for (const auto &r : locRings) {
        if ((r.size() == 5 || r.size() == 6) && r.count(nG) && r.count(cG)) {
            same56Ring = true;
            if (r.size() == 5) {
                ring5SatUnsub = true;
                for (int rn : r) {
                    if (rn != nG && rn != cG &&
                        (locG.nodes[rn].atomicNumber != 6 || locG.nodes[rn].neighbors.size() != 2)) {
                        ring5SatUnsub = false;
                    }
                }
            }
            break;
        }
    }
    if (!same56Ring) return false;

    const int cl = indigoClone(mol);
    if (cl < 0) return false;
    const int nCl = indigoGetAtom(cl, nIdx);
    if (nCl >= 0) { indigoSetCharge(nCl, 0); indigoFree(nCl); }
    for (int oi : oNegIdx) {
        const int oCl = indigoGetAtom(cl, oi);
        if (oCl >= 0) { indigoSetCharge(oCl, 0); indigoFree(oCl); }
    }
    const int bCl = indigoGetBond(cl, dblBondIdx);
    if (bCl >= 0) { indigoSetBondOrder(bCl, 1); indigoFree(bCl); }
    indigoAromatize(cl);
    const IupacResult nRes = iupacGenerateNameDemotingRingAtom(cl, nIdx);
    const QString nm = nRes.success ? applyOxyAcidAnionList(cl, nRes.name, oNegIdx) : QString();
    indigoFree(cl);
    if (!nRes.success || nm.isEmpty()) return false;

    struct EndoImRule { const char *pat; const char *rep; };
    static const EndoImRule kEndoRules[] = {
        {"2,3-dihydro-1H-benzo\\[e\\]indol-2-yl(?!idene)", "1H-benzo[e]indol-3-ium-2-yl"},
        {"2,3-dihydro-1H-benzo\\[g\\]indol-2-yl(?!idene)", "1H-benzo[g]indol-1-ium-2-yl"},
        {"2,3-dihydroindol-2-yl(?!idene)", "3H-indol-1-ium-2-yl"},
        {"pyrrolidin-2-yl(?!idene)", "3,4-dihydro-2H-pyrrol-1-ium-5-yl"},
        {"piperidin-2-yl(?!idene)", "3,4,5,6-tetrahydropyridin-1-ium-2-yl"},
    };
    for (const auto &er : kEndoRules) {
        if (!ring5SatUnsub && QLatin1String(er.rep) == QLatin1String("3,4-dihydro-2H-pyrrol-1-ium-5-yl")) {
            continue;
        }
        const QRegularExpression reRing(QString::fromLatin1(er.pat));
        auto it = reRing.globalMatch(nm);
        if (!it.hasNext()) continue;
        const auto m = it.next();
        if (!it.hasNext()) {
            QString out = nm;
            out.replace(m.capturedStart(), m.capturedLength(), QString::fromLatin1(er.rep));
            const int netChg = 1 - static_cast<int>(oNegIdx.size());
            if (netChg < 0) out += QString("(%1-)").arg(-netChg);
            if (hasBalancedDelimiters(out)) {
                outRes = {true, out, QString()};
                return true;
            }
        }
        break;
    }
    return false;
}

bool tryCyclicOrBridgeheadSulfonium(int mol, int sH, int sIdx, IupacResult &outRes) {
    if (indigoCountImplicitHydrogens(sH) != 0) return false;
    int aromBonds = 0, singleCBonds = 0;
    bool otherBond = false;
    const int sIt = indigoIterateNeighbors(sH);
    if (sIt >= 0) {
        int nei = 0;
        while ((nei = indigoNext(sIt)) != 0) {
            const int bh = indigoBond(nei);
            const int ord = bh >= 0 ? indigoBondOrder(bh) : 0;
            if (bh >= 0) indigoFree(bh);
            const int z = indigoAtomicNumber(nei);
            if (z == 6 && ord == 4) aromBonds++;
            else if (z == 6 && ord == 1) singleCBonds++;
            else otherBond = true;
            indigoFree(nei);
        }
        indigoFree(sIt);
    }
    if (otherBond) return false;

    if (aromBonds == 2 && singleCBonds == 0) {
        int cl = indigoClone(mol);
        if (cl < 0) return false;
        const int sc = indigoGetAtom(cl, sIdx);
        if (sc >= 0) { indigoSetCharge(sc, 0); indigoFree(sc); }
        indigoAromatize(cl);
        const IupacResult sRes = IupacNamer::generateName(cl);
        indigoFree(cl);
        if (!sRes.success) return false;
        QString nm = sRes.name;
        if (nm.endsWith(QLatin1String("phenothiazine"))) {
            nm.chop(1); outRes = {true, nm + QStringLiteral("-5-ium"), QString()}; return true;
        }
        if (nm.endsWith(QLatin1String("thioxanthene")) || nm.endsWith(QLatin1String("phenoxathiin"))) {
            nm.chop(1); outRes = {true, nm + QStringLiteral("-10-ium"), QString()}; return true;
        }
        if (nm.endsWith(QLatin1String("thiopyran"))) {
            nm.chop(1); outRes = {true, nm + QStringLiteral("-1-ium"), QString()}; return true;
        }
        return false;
    }

    if (aromBonds != 0 || singleCBonds != 3) return false;
    const int cl = indigoClone(mol);
    if (cl < 0) return false;
    const int sc = indigoGetAtom(cl, sIdx);
    bool probeFReady = false;
    if (sc >= 0) {
        indigoResetAtom(sc, "C");
        indigoSetCharge(sc, 0);
        const int fAt = indigoAddAtom(cl, "F");
        if (fAt >= 0) {
            const int bF = indigoAddBond(sc, fAt, 1);
            if (bF >= 0) { indigoFree(bF); probeFReady = true; }
            indigoFree(fAt);
        }
        indigoFree(sc);
    }
    IupacResult sRes;
    if (probeFReady) { indigoAromatize(cl); sRes = IupacNamer::generateName(cl); }
    indigoFree(cl);
    if (!sRes.success) return false;

    static const QRegularExpression reFlPoly(QStringLiteral("(?:^|(?<=[-\\(\\[\\{\\s]))(\\d+)-fluoro-"));
    auto fIt = reFlPoly.globalMatch(sRes.name);
    if (!fIt.hasNext()) return false;
    const auto fm = fIt.next();
    if (fIt.hasNext()) return false;
    const QString loc = fm.captured(1);
    QString nm = sRes.name;
    nm.remove(fm.capturedStart(1), fm.capturedEnd() - fm.capturedStart(1));
    static const QRegularExpression reAzaOrPoly(QStringLiteral("(?:\\d+(?:,\\d+)*-(?:di|tri|tetra)?aza|(?:bi|tri|tetra|penta|hexa)cyclo\\[)"));
    const auto pm = reAzaOrPoly.match(nm);
    if (!pm.hasMatch()) return false;
    const int ins = pm.capturedStart();
    const QString leadDash = (ins > 0 && nm[ins - 1] != '-' && nm[ins - 1] != '(' && nm[ins - 1] != '[')
                                 ? QStringLiteral("-") : QString();
    nm.insert(ins, QString("%1%2-thionia-").arg(leadDash, loc));
    if (!hasBalancedDelimiters(nm)) return false;
    outRes = {true, nm, QString()};
    return true;
}

} // namespace

bool tryNameExocyclicIminiumOrSulfonium(int mol, IupacResult &outRes) {
    int chgCount = 0;
    std::vector<int> nPosH, nPosIdx, sPosH, sPosIdx, oNegH, oNegIdx;
    bool hasRad = false, hasIso = false;
    const int aIt = indigoIterateAtoms(mol);
    if (aIt >= 0) {
        int ah = 0;
        while ((ah = indigoNext(aIt)) != 0) {
            int rad = 0;
            if (indigoGetRadicalElectrons(ah, &rad) == 1 && rad > 0) hasRad = true;
            if (indigoIsotope(ah) > 0) hasIso = true;
            int chg = 0;
            indigoGetCharge(ah, &chg);
            if (chg != 0 && !isExemptDipolarChargeAtom(ah)) {
                chgCount++;
                const int z = indigoAtomicNumber(ah);
                if (z == 7 && chg == 1) { nPosH.push_back(ah); nPosIdx.push_back(indigoIndex(ah)); continue; }
                if (z == 16 && chg == 1) { sPosH.push_back(ah); sPosIdx.push_back(indigoIndex(ah)); continue; }
                if (z == 8 && chg == -1) { oNegH.push_back(ah); oNegIdx.push_back(indigoIndex(ah)); continue; }
            }
            indigoFree(ah);
        }
        indigoFree(aIt);
    }
    auto freeAll = [&]() {
        for (int h : nPosH) indigoFree(h);
        for (int h : sPosH) indigoFree(h);
        for (int h : oNegH) indigoFree(h);
    };
    if (hasRad || hasIso) { freeAll(); return false; }

    bool allOxyO = true;
    for (int oh : oNegH) if (!isOxyAcidAnionOxygen(oh)) { allOxyO = false; break; }
    if (nPosH.size() == 1 && sPosH.empty() && oNegH.size() <= 2 && allOxyO &&
        chgCount == 1 + static_cast<int>(oNegH.size()) &&
        tryExocyclicIminium(mol, nPosH[0], nPosIdx[0], oNegIdx, outRes)) {
        freeAll();
        return true;
    }
    if (nPosH.size() == 1 && sPosH.empty() && oNegH.size() <= 6 && allOxyO &&
        chgCount == 1 + static_cast<int>(oNegH.size()) &&
        tryEndocyclicIminium(mol, nPosH[0], nPosIdx[0], oNegIdx, outRes)) {
        freeAll();
        return true;
    }
    if (chgCount == 1 && sPosH.size() == 1 &&
        tryCyclicOrBridgeheadSulfonium(mol, sPosH[0], sPosIdx[0], outRes)) {
        freeAll();
        return true;
    }
    freeAll();
    return false;
}
