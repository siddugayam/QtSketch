#include "IupacSection4Namer.h"
#include "IupacChargedNamer.h"
#include "indigo.h"
#include <QRegularExpression>

namespace {

bool isStabilizedNitrogenAnionCenter(int chargedNAtom) {
    bool isStabilizedNMinus = false;
    int nAromBonds = 0;
    const int neiIt = indigoIterateNeighbors(chargedNAtom);
    if (neiIt >= 0) {
        int nei = 0;
        while ((nei = indigoNext(neiIt)) != 0) {
            const int nZ = indigoAtomicNumber(nei);
            const int bH = indigoBond(nei);
            const int ord = bH >= 0 ? indigoBondOrder(bH) : 0;
            if (bH >= 0) indigoFree(bH);
            if (ord == 4) nAromBonds++;
            if (ord == 1 && (nZ == 6 || nZ == 16 || nZ == 15)) {
                const int sIt = indigoIterateNeighbors(nei);
                if (sIt >= 0) {
                    int sN = 0;
                    while ((sN = indigoNext(sIt)) != 0) {
                        const int sZ = indigoAtomicNumber(sN);
                        const int sBH = indigoBond(sN);
                        const int sOrd = sBH >= 0 ? indigoBondOrder(sBH) : 0;
                        if (sBH >= 0) indigoFree(sBH);
                        if ((sZ == 8 || sZ == 16 || sZ == 7) && sOrd == 2) isStabilizedNMinus = true;
                        indigoFree(sN);
                    }
                    indigoFree(sIt);
                }
            }
            indigoFree(nei);
        }
        indigoFree(neiIt);
    }
    return isStabilizedNMinus || (nAromBonds >= 2);
}

bool isAtomInAnySSSRRing(int mol, int atomOrigIdx) {
    bool nInRing = false;
    const int sItRing = indigoIterateSSSR(mol);
    if (sItRing >= 0) {
        int rM = 0;
        while ((rM = indigoNext(sItRing)) != 0) {
            const int rAIt = indigoIterateAtoms(rM);
            if (rAIt >= 0) {
                int ra = 0;
                while ((ra = indigoNext(rAIt)) != 0) {
                    if (indigoIndex(ra) == atomOrigIdx) nInRing = true;
                    indigoFree(ra);
                }
                indigoFree(rAIt);
            }
            indigoFree(rM);
            if (nInRing) break;
        }
        indigoFree(sItRing);
    }
    return nInRing;
}

} // namespace

bool tryNameStandaloneStabilizedNitrogenAnion(int mol, IupacResult &outRes) {
    int chargedAtomCountN = 0;
    int chargedNAtom = -1;
    bool hasRadN = false;
    bool hasIsoN = false;
    const int itN = indigoIterateAtoms(mol);
    if (itN >= 0) {
        int ah = 0;
        while ((ah = indigoNext(itN)) != 0) {
            int rad = 0;
            if (indigoGetRadicalElectrons(ah, &rad) == 1 && rad > 0) hasRadN = true;
            if (indigoIsotope(ah) > 0) hasIsoN = true;
            int chg = 0;
            indigoGetCharge(ah, &chg);
            if (chg != 0 && !isExemptDipolarChargeAtom(ah)) {
                chargedAtomCountN++;
                if (indigoAtomicNumber(ah) == 7 && chg == -1 && chargedNAtom == -1) {
                    chargedNAtom = ah;
                    continue;
                }
            }
            indigoFree(ah);
        }
        indigoFree(itN);
    }

    if (chargedAtomCountN != 1 || chargedNAtom == -1 || hasRadN || hasIsoN) {
        if (chargedNAtom != -1) indigoFree(chargedNAtom);
        return false;
    }

    const int nIdxOrig = indigoIndex(chargedNAtom);
    const bool isStabilizedNMinus = isStabilizedNitrogenAnionCenter(chargedNAtom);
    indigoFree(chargedNAtom);
    if (!isStabilizedNMinus) return false;

    if (isAtomInAnySSSRRing(mol, nIdxOrig)) {
        if (tryNameRingNitrogenAnion(mol, nIdxOrig, outRes)) return true;
    } else {
        if (tryNameAcyclicNitrogenAnion(mol, nIdxOrig, outRes)) return true;
    }

    const int clonedN = indigoClone(mol);
    if (clonedN >= 0) {
        const int cN = indigoGetAtom(clonedN, nIdxOrig);
        if (cN >= 0) {
            indigoSetCharge(cN, 0);
            indigoFree(cN);
            indigoAromatize(clonedN);
            const IupacResult nRes = IupacNamer::generateName(clonedN);
            indigoFree(clonedN);
            if (nRes.success) {
                outRes = {true, nRes.name + QStringLiteral("(1-)"), QString()};
                return true;
            }
        } else {
            indigoFree(clonedN);
        }
    }
    return false;
}

bool tryNameQuaternaryOxyacidZwitterion(int mol, IupacResult &outRes) {
    int chgCountZ = 0, nPosZ = -1, oNegZ = -1;
    bool hasRadZ = false, hasIsoZ = false;
    const int itZ = indigoIterateAtoms(mol);
    if (itZ >= 0) {
        int ah = 0;
        while ((ah = indigoNext(itZ)) != 0) {
            int rad = 0;
            if (indigoGetRadicalElectrons(ah, &rad) == 1 && rad > 0) hasRadZ = true;
            if (indigoIsotope(ah) > 0) hasIsoZ = true;
            int chg = 0;
            indigoGetCharge(ah, &chg);
            if (chg != 0 && !isExemptDipolarChargeAtom(ah)) {
                chgCountZ++;
                const int z = indigoAtomicNumber(ah);
                if (z == 7 && chg == 1 && nPosZ == -1) {
                    nPosZ = ah;
                    continue;
                }
                if (z == 8 && chg == -1 && oNegZ == -1) {
                    oNegZ = ah;
                    continue;
                }
            }
            indigoFree(ah);
        }
        indigoFree(itZ);
    }

    if (chgCountZ != 2 || nPosZ == -1 || oNegZ == -1 || hasRadZ || hasIsoZ || !isOxyAcidAnionOxygen(oNegZ)) {
        if (nPosZ != -1) indigoFree(nPosZ);
        if (oNegZ != -1) indigoFree(oNegZ);
        return false;
    }

    const int nIdxZ = indigoIndex(nPosZ);
    const int oIdxZ = indigoIndex(oNegZ);
    int cNeiCount = 0;
    std::vector<int> methylIndicesZ;
    int nValZ = indigoCountImplicitHydrogens(nPosZ);
    const int nIt = indigoIterateNeighbors(nPosZ);
    if (nIt >= 0) {
        int nei = 0;
        while ((nei = indigoNext(nIt)) > 0) {
            const int bH = indigoBond(nei);
            const int ord = bH >= 0 ? indigoBondOrder(bH) : 0;
            if (bH >= 0) indigoFree(bH);
            nValZ += ord;
            if (indigoAtomicNumber(nei) == 6 && ord == 1) {
                cNeiCount++;
                int deg = 0;
                const int dIt = indigoIterateNeighbors(nei);
                if (dIt >= 0) {
                    int dn = 0;
                    while ((dn = indigoNext(dIt)) > 0) {
                        deg++;
                        indigoFree(dn);
                    }
                    indigoFree(dIt);
                }
                if (deg == 1 && indigoCountImplicitHydrogens(nei) == 3) {
                    methylIndicesZ.push_back(indigoIndex(nei));
                }
            }
            indigoFree(nei);
        }
        indigoFree(nIt);
    }
    indigoFree(nPosZ);
    indigoFree(oNegZ);

    if (cNeiCount != 4 || nValZ != 4 || methylIndicesZ.size() < 3) return false;
    const int methylIdxZ = methylIndicesZ[0];
    const int probeExtendIdxZ = methylIndicesZ[1];

    int clonedZ = indigoClone(mol);
    if (clonedZ < 0) return false;
    const int mH = indigoGetAtom(clonedZ, methylIdxZ);
    const int nH = indigoGetAtom(clonedZ, nIdxZ);
    const int oH = indigoGetAtom(clonedZ, oIdxZ);
    if (mH < 0 || nH < 0 || oH < 0) {
        if (mH >= 0) indigoFree(mH);
        if (nH >= 0) indigoFree(nH);
        if (oH >= 0) indigoFree(oH);
        indigoFree(clonedZ);
        return false;
    }

    int mRm = indigoIndex(mH);
    indigoFree(mH);
    indigoSetCharge(nH, 0);
    indigoFree(nH);
    indigoSetCharge(oH, 0);
    indigoFree(oH);
    indigoRemoveAtoms(clonedZ, 1, &mRm);
    if (indigoCountComponents(clonedZ) != 1) {
        indigoFree(clonedZ);
        return false;
    }
    compactIndigoMol(clonedZ);
    indigoAromatize(clonedZ);
    const IupacResult zRes = IupacNamer::generateName(clonedZ);
    indigoFree(clonedZ);
    if (!zRes.success) return false;

    QString anBase = neutralAcidOrAlcoholToAnionName(zRes.name, 1);
    if (anBase.isEmpty()) return false;
    static const QRegularExpression reStandaloneDma(
        QStringLiteral("(?<!bis\\()(?<!tris\\()(?<!tetrakis\\()(?<![a-z])dimethylamino"));
    int dmaCount = 0;
    auto dmaIt = reStandaloneDma.globalMatch(anBase);
    while (dmaIt.hasNext()) { dmaIt.next(); dmaCount++; }
    const bool isMonoAmine = anBase.startsWith(QStringLiteral("N,N-dimethyl")) && anBase.endsWith(QStringLiteral("amine"));
    if (dmaCount != 1 && !isMonoAmine) return false;

    int probeZ = indigoClone(mol);
    if (probeZ < 0) return false;
    const int pmH = indigoGetAtom(probeZ, methylIdxZ);
    const int pnH = indigoGetAtom(probeZ, nIdxZ);
    const int poH = indigoGetAtom(probeZ, oIdxZ);
    const int pExtAt = indigoGetAtom(probeZ, probeExtendIdxZ);
    if (pmH < 0 || pnH < 0 || poH < 0 || pExtAt < 0) {
        if (pmH >= 0) indigoFree(pmH);
        if (pnH >= 0) indigoFree(pnH);
        if (poH >= 0) indigoFree(poH);
        if (pExtAt >= 0) indigoFree(pExtAt);
        indigoFree(probeZ);
        return false;
    }
    int pmRm = indigoIndex(pmH);
    indigoFree(pmH);
    indigoSetCharge(pnH, 0);
    indigoFree(pnH);
    indigoSetCharge(poH, 0);
    indigoFree(poH);
    const int cNew = indigoAddAtom(probeZ, "C");
    const int bNew = (cNew >= 0) ? indigoAddBond(pExtAt, cNew, 1) : -1;
    if (bNew >= 0) indigoFree(bNew);
    if (cNew >= 0) indigoFree(cNew);
    indigoFree(pExtAt);
    if (bNew < 0 || indigoRemoveAtoms(probeZ, 1, &pmRm) < 0 || indigoCountComponents(probeZ) != 1) {
        indigoFree(probeZ);
        return false;
    }
    compactIndigoMol(probeZ);
    indigoAromatize(probeZ);
    const IupacResult pRes = IupacNamer::generateName(probeZ);
    indigoFree(probeZ);
    if (!pRes.success) return false;

    if (dmaCount == 1) {
        if (reStandaloneDma.match(pRes.name).hasMatch()) return false;
        const auto m = reStandaloneDma.match(anBase);
        anBase.replace(m.capturedStart(), m.capturedLength(), QStringLiteral("(trimethylazaniumyl)"));
        outRes = {true, anBase, QString()};
        return true;
    }
    if (pRes.name.startsWith(QStringLiteral("N,N-dimethyl"))) return false;
    anBase.replace(0, 12, QStringLiteral("N,N,N-trimethyl"));
    anBase.chop(1);
    anBase += QStringLiteral("ium");
    outRes = {true, anBase, QString()};
    return true;
}
