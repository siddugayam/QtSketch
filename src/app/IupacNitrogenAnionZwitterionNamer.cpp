#include "IupacSection4Namer.h"
#include "IupacChargedNamer.h"
#include "indigo.h"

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
    int cNeiCount = 0, methylIdxZ = -1;
    int nValZ = indigoCountImplicitHydrogens(nPosZ);
    const int nIt = indigoIterateNeighbors(nPosZ);
    if (nIt >= 0) {
        int nei = 0;
        while ((nei = indigoNext(nIt)) != 0) {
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
                    while ((dn = indigoNext(dIt)) != 0) {
                        deg++;
                        indigoFree(dn);
                    }
                    indigoFree(dIt);
                }
                if (deg == 1 && indigoCountImplicitHydrogens(nei) == 3 && methylIdxZ == -1) {
                    methylIdxZ = indigoIndex(nei);
                }
            }
            indigoFree(nei);
        }
        indigoFree(nIt);
    }
    indigoFree(nPosZ);
    indigoFree(oNegZ);

    if (cNeiCount != 4 || nValZ != 4 || methylIdxZ == -1) return false;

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
    if (anBase.count(QStringLiteral("dimethylamino")) == 1) {
        anBase.replace(QStringLiteral("dimethylamino"), QStringLiteral("(trimethylazaniumyl)"));
        outRes = {true, anBase, QString()};
        return true;
    }
    if (anBase.startsWith(QStringLiteral("N,N-dimethyl")) && anBase.endsWith(QStringLiteral("amine"))) {
        anBase.replace(0, 12, QStringLiteral("N,N,N-trimethyl"));
        anBase.chop(1);
        anBase += QStringLiteral("ium");
        outRes = {true, anBase, QString()};
        return true;
    }
    return false;
}
