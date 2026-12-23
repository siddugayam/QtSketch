#include "IupacSection4Namer.h"
#include "BondStereoPerception.h"
#include "IupacChargedNamer.h"
#include "IupacIsotopeNamer.h"
#include "NameAssembly.h"
#include "indigo.h"
#include <QRegularExpression>
#include <QStringList>
#include <algorithm>
#include <map>
#include <set>
#include <tuple>
#include <vector>

namespace {

using IsoEntry = std::tuple<int, int, int>;

bool tryNameUniqueElementChargedIsotope(int mol,
                                        const IsoEntry &entry,
                                        const std::map<int, int> &zCountsIso,
                                        IupacResult &outRes) {
    const int lIdx = std::get<0>(entry);
    const int lIso = std::get<1>(entry);
    const int lZ = std::get<2>(entry);
    auto cntIt = zCountsIso.find(lZ);
    if (lZ == 1 || cntIt == zCountsIso.end() || cntIt->second != 1) return false;

    const int clIso = indigoClone(mol);
    if (clIso < 0) return false;
    const int aH = indigoGetAtom(clIso, lIdx);
    if (aH < 0) {
        indigoFree(clIso);
        return false;
    }
    indigoSetIsotope(aH, 0);
    indigoFree(aH);
    indigoAromatize(clIso);
    if (!iupacIsotopeStrippingPreservesStereo(mol, clIso)) {
        indigoFree(clIso);
        return false;
    }
    const IupacResult baseIso = IupacNamer::generateName(clIso);
    indigoFree(clIso);
    if (!baseIso.success) return false;

    const QString sym = isotopeElementSymbol(lZ);
    if (sym.isEmpty()) return false;
    const QString isoDesc = QString("[%1%2]").arg(lIso).arg(sym);
    const QString inlined = insertUniqueHeteroatomIsotopeDescriptor(baseIso.name, lZ, isoDesc);
    if (!inlined.isEmpty()) {
        outRes = {true, inlined, QString()};
        return true;
    }
    if (!baseIso.name.contains(' ')) {
        outRes = {true, isoDesc + baseIso.name, QString()};
        return true;
    }
    return false;
}

bool tryNameQuatMethylCarbonIsotope(int mol, const IsoEntry &entry, IupacResult &outRes) {
    if (std::get<2>(entry) != 6) return false;
    const int lIdx = std::get<0>(entry);
    const int lIso = std::get<1>(entry);
    const int lH = indigoGetAtom(mol, lIdx);
    if (lH < 0) return false;

    int quatNIdx = -1;
    if (indigoDegree(lH) == 1 && indigoCountImplicitHydrogens(lH) == 3) {
        const int lIt = indigoIterateNeighbors(lH);
        if (lIt >= 0) {
            const int ln = indigoNext(lIt);
            if (ln > 0) {
                int chgN = 0;
                indigoGetCharge(ln, &chgN);
                const int bh = indigoBond(ln);
                const int ord = bh >= 0 ? indigoBondOrder(bh) : 0;
                if (bh >= 0) indigoFree(bh);
                if (indigoAtomicNumber(ln) == 7 && chgN == 1 && ord == 1 &&
                    indigoDegree(ln) == 4 && indigoCountImplicitHydrogens(ln) == 0) {
                    quatNIdx = indigoIndex(ln);
                }
                indigoFree(ln);
            }
            indigoFree(lIt);
        }
    }
    indigoFree(lH);
    if (quatNIdx < 0) return false;

    int meCnt = 0;
    const int qH = indigoGetAtom(mol, quatNIdx);
    if (qH >= 0) {
        const int qIt = indigoIterateNeighbors(qH);
        if (qIt >= 0) {
            int qn = 0;
            while ((qn = indigoNext(qIt)) != 0) {
                const int bh = indigoBond(qn);
                const int ord = bh >= 0 ? indigoBondOrder(bh) : 0;
                if (bh >= 0) indigoFree(bh);
                if (indigoAtomicNumber(qn) == 6 && ord == 1 &&
                    indigoDegree(qn) == 1 && indigoCountImplicitHydrogens(qn) == 3) {
                    ++meCnt;
                }
                indigoFree(qn);
            }
            indigoFree(qIt);
        }
        indigoFree(qH);
    }
    if (meCnt < 1 || meCnt > 3) return false;

    const int clIso = indigoClone(mol);
    if (clIso < 0) return false;
    const int aH = indigoGetAtom(clIso, lIdx);
    if (aH < 0) {
        indigoFree(clIso);
        return false;
    }
    indigoSetIsotope(aH, 0);
    indigoFree(aH);
    indigoAromatize(clIso);
    if (!iupacIsotopeStrippingPreservesStereo(mol, clIso)) {
        indigoFree(clIso);
        return false;
    }
    const IupacResult baseIso = IupacNamer::generateName(clIso);
    indigoFree(clIso);
    if (!baseIso.success) return false;

    const QString isoDesc = QString("[%1C]").arg(lIso);
    QString nm = baseIso.name;
    QString outNm;
    if (meCnt == 3 && nm.count(QStringLiteral("N,N,N-trimethyl")) == 1) {
        outNm = nm.replace(QStringLiteral("N,N,N-trimethyl"),
                           QString("N,N-dimethyl-N-(%1methyl)").arg(isoDesc));
    } else if (meCnt == 2 && nm.count(QStringLiteral("N,N-dimethyl")) == 1) {
        outNm = nm.replace(QStringLiteral("N,N-dimethyl"),
                           QString("N-methyl-N-(%1methyl)").arg(isoDesc));
    } else if (meCnt == 1 && nm.count(QStringLiteral("N-methyl")) == 1) {
        outNm = nm.replace(QStringLiteral("N-methyl"),
                           QString("N-(%1methyl)").arg(isoDesc));
    }
    if (!outNm.isEmpty() && hasBalancedDelimiters(outNm)) {
        outRes = {true, outNm, QString()};
        return true;
    }
    return false;
}

std::multiset<int> extractHalogenWordLocants(const QString &nm, const QString &word) {
    std::multiset<int> locs;
    const QRegularExpression reW(QString("((?:\\d+,)*\\d+)-(?:di|tri|tetra|penta|hexa)?%1").arg(word));
    auto it = reW.globalMatch(nm);
    while (it.hasNext()) {
        const auto m = it.next();
        for (const QString &ls : m.captured(1).split(',')) locs.insert(ls.toInt());
    }
    return locs;
}

bool tryNameUniformHalogenProbeIsotope(int mol,
                                        const std::vector<IsoEntry> &isoAtoms,
                                        const std::map<int, int> &zCountsIso,
                                        IupacResult &outRes) {
    const int targetIso = std::get<1>(isoAtoms[0]);
    const int targetZ = std::get<2>(isoAtoms[0]);
    const QString halWord = iupacHalogenPrefix(targetZ);
    auto cntIt = zCountsIso.find(targetZ);
    auto sIt = zCountsIso.find(16);
    const bool hasMultipleTarget = (cntIt != zCountsIso.end() && cntIt->second > 1);
    const bool hasNoSulfur = (sIt == zCountsIso.end() || sIt->second == 0);
    if (halWord.isEmpty() || !hasMultipleTarget || !hasNoSulfur) return false;

    for (const auto &entry : isoAtoms) {
        if (std::get<1>(entry) != targetIso || std::get<2>(entry) != targetZ) return false;
        const int h = indigoGetAtom(mol, std::get<0>(entry));
        if (h < 0) return false;
        bool onCarbon = false;
        if (indigoDegree(h) == 1) {
            const int nIt = indigoIterateNeighbors(h);
            if (nIt >= 0) {
                const int nei = indigoNext(nIt);
                if (nei > 0) {
                    const int bh = indigoBond(nei);
                    const int ord = bh >= 0 ? indigoBondOrder(bh) : 0;
                    if (bh >= 0) indigoFree(bh);
                    if (indigoAtomicNumber(nei) == 6 && ord == 1) onCarbon = true;
                    indigoFree(nei);
                }
                indigoFree(nIt);
            }
        }
        indigoFree(h);
        if (!onCarbon) return false;
    }

    const int clBase = indigoClone(mol);
    if (clBase < 0) return false;
    for (const auto &entry : isoAtoms) {
        const int aH = indigoGetAtom(clBase, std::get<0>(entry));
        if (aH >= 0) {
            indigoSetIsotope(aH, 0);
            indigoFree(aH);
        }
    }
    indigoAromatize(clBase);
    if (!iupacIsotopeStrippingPreservesStereo(mol, clBase)) {
        indigoFree(clBase);
        return false;
    }
    const IupacResult baseIso = IupacNamer::generateName(clBase);
    if (!baseIso.success || baseIso.name.contains(' ')) {
        indigoFree(clBase);
        return false;
    }
    const int clProbe = indigoClone(clBase);
    indigoFree(clBase);
    if (clProbe < 0) return false;
    for (const auto &entry : isoAtoms) {
        const int aH = indigoGetAtom(clProbe, std::get<0>(entry));
        if (aH >= 0) {
            indigoResetAtom(aH, "S");
            indigoSetCharge(aH, 0);
            indigoFree(aH);
        }
    }
    indigoAromatize(clProbe);
    const IupacResult probeRes = IupacNamer::generateName(clProbe);
    indigoFree(clProbe);
    if (!probeRes.success) return false;

    static const QRegularExpression reSulf(
        QStringLiteral("((?:\\d+,)*\\d+)-(?:di|tri|tetra|penta|hexa)?sulfanyl"));
    auto smIt = reSulf.globalMatch(probeRes.name);
    if (!smIt.hasNext()) return false;
    const auto sm = smIt.next();
    if (smIt.hasNext()) return false;

    std::vector<int> sulfLocs;
    for (const QString &ls : sm.captured(1).split(',')) {
        sulfLocs.push_back(ls.toInt());
    }
    if (sulfLocs.size() != isoAtoms.size()) return false;

    const std::multiset<int> baseHalLocs = extractHalogenWordLocants(baseIso.name, halWord);
    const std::multiset<int> probeHalLocs = extractHalogenWordLocants(probeRes.name, halWord);
    if (baseHalLocs.empty()) return false;
    std::multiset<int> unionLocs = probeHalLocs;
    unionLocs.insert(sulfLocs.begin(), sulfLocs.end());
    if (unionLocs != baseHalLocs) {
        return false;
    }

    std::sort(sulfLocs.begin(), sulfLocs.end());
    QStringList lStrs;
    for (int l : sulfLocs) lStrs.append(QString::number(l));
    const QString sym = isotopeElementSymbol(targetZ);
    if (sym.isEmpty()) return false;

    QString labeledTok;
    if (sulfLocs.size() == 1) {
        labeledTok = QString("%1-[%2%3]%4").arg(lStrs[0], QString::number(targetIso), sym, halWord);
    } else {
        const QString mPfx = isoMultiPrefix(sulfLocs.size());
        if (!mPfx.isEmpty()) {
            labeledTok = QString("%1-%2([%3%4]%5)").arg(
                lStrs.join(','), mPfx, QString::number(targetIso), sym, halWord);
        }
    }

    std::vector<int> remLocs(probeHalLocs.begin(), probeHalLocs.end());
    std::sort(remLocs.begin(), remLocs.end());
    QString unlabeledTok;
    if (remLocs.size() == 1) {
        unlabeledTok = QString("%1-%2").arg(QString::number(remLocs[0]), halWord);
    } else if (remLocs.size() >= 2) {
        const QString rMult = multPrefixForCount(static_cast<int>(remLocs.size()));
        if (!rMult.isEmpty()) {
            QStringList remStrs;
            for (int l : remLocs) remStrs.append(QString::number(l));
            unlabeledTok = QString("%1-%2%3").arg(remStrs.join(','), rMult, halWord);
        }
    }

    if (!labeledTok.isEmpty() && (remLocs.empty() || !unlabeledTok.isEmpty())) {
        const QRegularExpression reW(QString("((?:\\d+,)*\\d+)-(?:di|tri|tetra|penta|hexa)?%1").arg(halWord));
        int hitStart = -1, hitLen = -1, matchCnt = 0;
        auto bIt = reW.globalMatch(baseIso.name);
        while (bIt.hasNext()) {
            const auto bm = bIt.next();
            std::multiset<int> bmLocs;
            for (const QString &ls : bm.captured(1).split(',')) bmLocs.insert(ls.toInt());
            if (bmLocs == baseHalLocs) {
                hitStart = static_cast<int>(bm.capturedStart());
                hitLen = static_cast<int>(bm.capturedLength());
                matchCnt++;
            }
        }
        if (matchCnt == 1 && hitStart >= 0) {
            const QString rep = unlabeledTok.isEmpty()
                ? labeledTok
                : (labeledTok + QStringLiteral("-") + unlabeledTok);
            QString work = baseIso.name;
            work.replace(hitStart, hitLen, rep);
            if (hasBalancedDelimiters(work)) {
                outRes = {true, work, QString()};
                return true;
            }
        }
    }

    const QString isoPrefix = (isoAtoms.size() == 1)
        ? QString("[%1-%2%3]").arg(lStrs.join(','), QString::number(targetIso), sym)
        : QString("[%1-%2%3%4]").arg(lStrs.join(','), QString::number(targetIso), sym, QString::number(isoAtoms.size()));
    outRes = {true, isoPrefix + baseIso.name, QString()};
    return true;
}

} // namespace

bool iupacIsotopeStrippingPreservesStereo(int origMol, int strippedSameIdxMol) {
    if (origMol < 0 || strippedSameIdxMol < 0) return false;
    const int scCnt = indigoCountStereocenters(origMol);
    if (scCnt < 0) return false;
    bool hasStereo = (scCnt > 0);
    if (!hasStereo) {
        const int bIt = indigoIterateBonds(origMol);
        if (bIt < 0) return false;
        int bh = 0;
        while ((bh = indigoNext(bIt)) > 0) {
            const int bs = indigoBondStereo(bh);
            indigoFree(bh);
            if (bs == INDIGO_CIS || bs == INDIGO_TRANS) {
                hasStereo = true;
                break;
            }
        }
        indigoFree(bIt);
        if (bh < 0) return false;
    }
    if (!hasStereo) return true;

    const int origCl = indigoClone(origMol);
    const int stripCl = indigoClone(strippedSameIdxMol);
    if (origCl < 0 || stripCl < 0) {
        if (origCl >= 0) indigoFree(origCl);
        if (stripCl >= 0) indigoFree(stripCl);
        return false;
    }
    indigoLayout(origCl);
    indigoLayout(stripCl);
    indigoAromatize(origCl);
    indigoAromatize(stripCl);
    bool origRef = false, stripRef = false;
    const auto origAtoms = computeAtomCIP(origCl, &origRef);
    const auto stripAtoms = computeAtomCIP(stripCl, &stripRef);
    const bool ok = !origRef && !stripRef && (origAtoms == stripAtoms) &&
                    (computeIndigoBondCIP(origCl) == computeIndigoBondCIP(stripCl));
    indigoFree(origCl);
    indigoFree(stripCl);
    return ok;
}

bool iupacRemoveAtomsAndVerifySurvivingStereo(int origMol,
                                              int cloneMol,
                                              const std::map<int, int> &srcToClonePre,
                                              const std::set<int> &remHeavySrc,
                                              const std::vector<int> &atomsToRemove) {
    const bool checkStereo = iupacMolHasStereoOrCisTrans(origMol) || iupacMolHasStereoOrCisTrans(cloneMol);
    std::vector<std::pair<int, int>> survHandles;
    if (checkStereo) {
        const std::set<int> remClSet(atomsToRemove.begin(), atomsToRemove.end());
        for (const auto &kv : srcToClonePre) {
            if (remHeavySrc.count(kv.first) || remClSet.count(kv.second)) continue;
            const int h = indigoGetAtom(cloneMol, kv.second);
            if (h < 0) {
                for (const auto &sp : survHandles) indigoFree(sp.second);
                return false;
            }
            survHandles.emplace_back(kv.first, h);
        }
    }
    if (!atomsToRemove.empty() &&
        indigoRemoveAtoms(cloneMol, static_cast<int>(atomsToRemove.size()),
                          const_cast<int *>(atomsToRemove.data())) < 0) {
        for (const auto &sp : survHandles) indigoFree(sp.second);
        return false;
    }
    if (!checkStereo) return true;

    std::map<int, int> srcToCloneSparse;
    for (const auto &sp : survHandles) {
        srcToCloneSparse[sp.first] = indigoIndex(sp.second);
        indigoFree(sp.second);
    }
    const int origCl = indigoClone(origMol), workCl = indigoClone(cloneMol);
    if (origCl < 0 || workCl < 0) {
        if (origCl >= 0) indigoFree(origCl);
        if (workCl >= 0) indigoFree(workCl);
        return false;
    }
    // Map sparse indices in origMol/cloneMol to compacted indices in origCl/workCl before layout/CIP.
    auto mapCloneIndices = [](int srcM, int clM, std::map<int, int> &outMap) -> bool {
        const int itS = indigoIterateAtoms(srcM), itK = indigoIterateAtoms(clM);
        bool okMap = (itS >= 0 && itK >= 0);
        while (okMap) {
            const int aS = indigoNext(itS), aK = indigoNext(itK);
            if (aS <= 0 || aK <= 0) {
                if (aS > 0) indigoFree(aS);
                if (aK > 0) indigoFree(aK);
                okMap = (aS == 0 && aK == 0);
                break;
            }
            outMap[indigoIndex(aS)] = indigoIndex(aK);
            indigoFree(aS);
            indigoFree(aK);
        }
        if (itS >= 0) indigoFree(itS);
        if (itK >= 0) indigoFree(itK);
        return okMap;
    };
    std::map<int, int> srcToOrigCl, sparseToWork, origClToWork;
    bool idxMapOk = mapCloneIndices(origMol, origCl, srcToOrigCl) &&
                    mapCloneIndices(cloneMol, workCl, sparseToWork);
    for (const auto &kv : srcToCloneSparse) {
        const auto oIt = srcToOrigCl.find(kv.first), wIt = sparseToWork.find(kv.second);
        if (oIt == srcToOrigCl.end() || wIt == sparseToWork.end()) { idxMapOk = false; break; }
        origClToWork[oIt->second] = wIt->second;
    }
    if (!idxMapOk) { indigoFree(origCl); indigoFree(workCl); return false; }
    indigoLayout(origCl); indigoLayout(workCl);
    indigoAromatize(origCl); indigoAromatize(workCl);
    bool origRef = false, workRef = false;
    const auto origAtoms = computeAtomCIP(origCl, &origRef), workAtoms = computeAtomCIP(workCl, &workRef);
    bool ok = !origRef && !workRef;
    for (const auto &kv : origClToWork) {
        if (!ok) break;
        const QChar oCip = origAtoms.count(kv.first) ? origAtoms.at(kv.first) : QChar();
        const QChar wCip = workAtoms.count(kv.second) ? workAtoms.at(kv.second) : QChar();
        if (oCip != wCip) ok = false;
    }
    if (ok) {
        const auto origBonds = computeIndigoBondCIP(origCl), workBonds = computeIndigoBondCIP(workCl);
        std::map<std::pair<int, int>, QChar> expectedWorkBonds;
        for (const auto &kv : origBonds) {
            const auto it1 = origClToWork.find(kv.first.first), it2 = origClToWork.find(kv.first.second);
            if (it1 != origClToWork.end() && it2 != origClToWork.end()) {
                expectedWorkBonds[{std::min(it1->second, it2->second), std::max(it1->second, it2->second)}] = kv.second;
            }
        }
        if (expectedWorkBonds != workBonds) ok = false;
    }
    indigoFree(origCl); indigoFree(workCl);
    return ok;
}

bool tryNameChargedSingleElementIsotope(int mol, IupacResult &outRes) {
    int chgCountIso = 0;
    bool hasRadIso = false;
    std::vector<IsoEntry> isoAtoms;
    std::map<int, int> zCountsIso;

    const int itIso = indigoIterateAtoms(mol);
    if (itIso >= 0) {
        int ah = 0;
        while ((ah = indigoNext(itIso)) != 0) {
            int rad = 0;
            if (indigoGetRadicalElectrons(ah, &rad) == 1 && rad > 0) hasRadIso = true;
            const int z = indigoAtomicNumber(ah);
            zCountsIso[z]++;
            const int iso = indigoIsotope(ah);
            if (iso > 0) isoAtoms.emplace_back(indigoIndex(ah), iso, z);
            int chg = 0;
            indigoGetCharge(ah, &chg);
            if (chg != 0 && !isExemptDipolarChargeAtom(ah)) chgCountIso++;
            indigoFree(ah);
        }
        indigoFree(itIso);
    }

    if (hasRadIso || chgCountIso < 1 || isoAtoms.empty()) return false;
    if (isoAtoms.size() == 1 && tryNameUniqueElementChargedIsotope(mol, isoAtoms[0], zCountsIso, outRes)) {
        return true;
    }
    if (isoAtoms.size() == 1 && tryNameQuatMethylCarbonIsotope(mol, isoAtoms[0], outRes)) {
        return true;
    }
    return tryNameUniformHalogenProbeIsotope(mol, isoAtoms, zCountsIso, outRes);
}
