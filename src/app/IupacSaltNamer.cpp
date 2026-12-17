#include "IupacOniumSaltNamer.h"
#include "IupacChargedNamer.h"
#include "indigo.h"

namespace {

enum class SaltCompKind { MAIN, HALIDE, METAL, AMMONIUM, UNKNOWN };

struct SaltCompInfo {
    SaltCompKind type = SaltCompKind::UNKNOWN;
    int halogenZ = 0;
    int metalZ = 0;
};

SaltCompInfo classifySaltComponent(int compMol, bool allowGroup1AndAmmonium) {
    SaltCompInfo info{SaltCompKind::UNKNOWN, 0, 0};
    int atomIter = indigoIterateAtoms(compMol);
    if (atomIter < 0) {
        info.type = SaltCompKind::MAIN;
        return info;
    }
    int atomHandle = 0, heavyAtomCount = 0, hCount = 0;
    while ((atomHandle = indigoNext(atomIter)) != 0) {
        const int z = indigoAtomicNumber(atomHandle);
        if (z != 1) heavyAtomCount++;
        else hCount++;
        indigoFree(atomHandle);
    }
    indigoFree(atomIter);

    if (heavyAtomCount != 1 || (hCount != 0 && hCount != 1)) {
        info.type = SaltCompKind::MAIN;
        return info;
    }
    int singleIt = indigoIterateAtoms(compMol);
    if (singleIt < 0) {
        info.type = SaltCompKind::MAIN;
        return info;
    }
    int theAtom = indigoNext(singleIt);
    if (theAtom != 0) {
        const int z = indigoAtomicNumber(theAtom);
        int charge = 0;
        indigoGetCharge(theAtom, &charge);
        int totalH = indigoCountImplicitHydrogens(theAtom);
        int neiIter = indigoIterateNeighbors(theAtom);
        if (neiIter >= 0) {
            int nei = 0;
            while ((nei = indigoNext(neiIter)) != 0) {
                if (indigoAtomicNumber(nei) == 1) totalH++;
                indigoFree(nei);
            }
            indigoFree(neiIter);
        }
        if (z == 9 || z == 17 || z == 35 || z == 53) {
            if ((charge == -1 && totalH == 0) || (charge == 0 && totalH == 1)) {
                info.type = SaltCompKind::HALIDE;
                info.halogenZ = z;
            }
        } else if (allowGroup1AndAmmonium && (z == 3 || z == 11 || z == 19)) {
            info.type = SaltCompKind::METAL;
            info.metalZ = z;
        } else if (allowGroup1AndAmmonium && z == 7 && charge == 1 && totalH == 4) {
            info.type = SaltCompKind::AMMONIUM;
        } else if (!allowGroup1AndAmmonium && (z == 12 || z == 20)) {
            info.type = SaltCompKind::METAL;
            info.metalZ = z;
        }
        if (info.type == SaltCompKind::UNKNOWN) {
            info.type = SaltCompKind::MAIN;
        }
        indigoFree(theAtom);
    }
    indigoFree(singleIt);
    return info;
}

int netChargeOfMol(int m) {
    int total = 0;
    const int it = indigoIterateAtoms(m);
    if (it < 0) return 0;
    int a = 0;
    while ((a = indigoNext(it)) > 0) {
        int c = 0;
        indigoGetCharge(a, &c);
        total += c;
        indigoFree(a);
    }
    indigoFree(it);
    return total;
}

QString halideWordFor(int z, bool ionPair) {
    QString stem;
    if (z == 9) stem = QStringLiteral("fluoride");
    else if (z == 17) stem = QStringLiteral("chloride");
    else if (z == 35) stem = QStringLiteral("bromide");
    else if (z == 53) stem = QStringLiteral("iodide");
    if (stem.isEmpty()) return stem;
    return ionPair ? stem : (QStringLiteral("hydro") + stem);
}

QString metalNameForZ(int z, bool group1) {
    if (group1) {
        if (z == 3) return QStringLiteral("lithium");
        if (z == 11) return QStringLiteral("sodium");
        if (z == 19) return QStringLiteral("potassium");
    } else {
        if (z == 12) return QStringLiteral("magnesium");
        if (z == 20) return QStringLiteral("calcium");
    }
    return QString();
}

void freeClones(int c0, int c1, int c2 = -1) {
    if (c0 >= 0) indigoFree(c0);
    if (c1 >= 0) indigoFree(c1);
    if (c2 >= 0) indigoFree(c2);
}

bool handleTwoComponentSalt(int mol, IupacResult &outRes) {
    const int comp0 = indigoComponent(mol, 0);
    const int comp1 = indigoComponent(mol, 1);
    if (comp0 < 0 || comp1 < 0) {
        freeClones(comp0, comp1);
        outRes = {false, QString(), QStringLiteral("Failed to extract components for salt detection.")};
        return true;
    }
    const int cloned0 = indigoClone(comp0);
    const int cloned1 = indigoClone(comp1);
    freeClones(comp0, comp1);
    if (cloned0 < 0 || cloned1 < 0) {
        freeClones(cloned0, cloned1);
        outRes = {false, QString(), QStringLiteral("Failed to clone components for salt detection.")};
        return true;
    }
    const SaltCompInfo info0 = classifySaltComponent(cloned0, true);
    const SaltCompInfo info1 = classifySaltComponent(cloned1, true);

    if ((info0.type == SaltCompKind::MAIN && info1.type == SaltCompKind::HALIDE) ||
        (info0.type == SaltCompKind::HALIDE && info1.type == SaltCompKind::MAIN)) {
        const bool mainFirst = (info0.type == SaltCompKind::MAIN);
        const int mainMol = mainFirst ? cloned0 : cloned1;
        const int halMol = mainFirst ? cloned1 : cloned0;
        const int halZ = mainFirst ? info1.halogenZ : info0.halogenZ;
        const bool ionPair = (netChargeOfMol(mainMol) == 1 && netChargeOfMol(halMol) == -1);
        const IupacResult mainRes = IupacNamer::generateName(mainMol);
        freeClones(cloned0, cloned1);
        if (!mainRes.success) {
            outRes = {false, QString(), QStringLiteral("Cannot name the base component of this salt: ") + mainRes.error};
            return true;
        }
        const QString halideWord = halideWordFor(halZ, ionPair);
        if (halideWord.isEmpty()) {
            outRes = {false, QString(), QStringLiteral("Unrecognized halide in salt.")};
            return true;
        }
        outRes = {true, mainRes.name + QLatin1Char(' ') + halideWord, QString()};
        return true;
    }

    if ((info0.type == SaltCompKind::MAIN && info1.type == SaltCompKind::METAL) ||
        (info0.type == SaltCompKind::METAL && info1.type == SaltCompKind::MAIN)) {
        const bool mainFirst = (info0.type == SaltCompKind::MAIN);
        const int metalZ = mainFirst ? info1.metalZ : info0.metalZ;
        const IupacResult mainRes = IupacNamer::generateName(mainFirst ? cloned0 : cloned1);
        freeClones(cloned0, cloned1);
        if (!mainRes.success) {
            outRes = {false, QString(), QStringLiteral("Cannot name the acid/alcohol component of this salt: ") + mainRes.error};
            return true;
        }
        const QString anionName = neutralAcidOrAlcoholToAnionName(mainRes.name, 1);
        if (anionName.isEmpty()) {
            if (tryNameGeneralOrganicSalt(mol, outRes)) return true;
            outRes = {false, QString(), QStringLiteral("Multi-component structures are not supported in Phase 1.")};
            return true;
        }
        const QString metalName = metalNameForZ(metalZ, true);
        if (metalName.isEmpty()) {
            outRes = {false, QString(), QStringLiteral("Unrecognized metal in salt.")};
            return true;
        }
        outRes = {true, metalName + QLatin1Char(' ') + anionName, QString()};
        return true;
    }

    if ((info0.type == SaltCompKind::MAIN && info1.type == SaltCompKind::AMMONIUM) ||
        (info0.type == SaltCompKind::AMMONIUM && info1.type == SaltCompKind::MAIN)) {
        const IupacResult mainRes = IupacNamer::generateName(info0.type == SaltCompKind::MAIN ? cloned0 : cloned1);
        freeClones(cloned0, cloned1);
        if (!mainRes.success) {
            outRes = {false, QString(), QStringLiteral("Cannot name the acid/alcohol component of this salt: ") + mainRes.error};
            return true;
        }
        const QString anionName = neutralAcidOrAlcoholToAnionName(mainRes.name, 1);
        if (anionName.isEmpty()) {
            if (tryNameGeneralOrganicSalt(mol, outRes)) return true;
            outRes = {false, QString(), QStringLiteral("Multi-component structures are not supported in Phase 1.")};
            return true;
        }
        outRes = {true, QStringLiteral("ammonium ") + anionName, QString()};
        return true;
    }

    if ((info0.type == SaltCompKind::AMMONIUM && info1.type == SaltCompKind::HALIDE) ||
        (info0.type == SaltCompKind::HALIDE && info1.type == SaltCompKind::AMMONIUM)) {
        const int halZ = (info0.type == SaltCompKind::HALIDE) ? info0.halogenZ : info1.halogenZ;
        freeClones(cloned0, cloned1);
        const QString halideWord = iupacHalogenSuffixWord(halZ);
        if (halideWord.isEmpty()) {
            outRes = {false, QString(), QStringLiteral("Unrecognized halide in salt.")};
            return true;
        }
        outRes = {true, QStringLiteral("ammonium ") + halideWord, QString()};
        return true;
    }

    freeClones(cloned0, cloned1);
    return false;
}

bool handleThreeComponentSalt(int mol, IupacResult &outRes) {
    const int comp0 = indigoComponent(mol, 0);
    const int comp1 = indigoComponent(mol, 1);
    const int comp2 = indigoComponent(mol, 2);
    if (comp0 < 0 || comp1 < 0 || comp2 < 0) {
        freeClones(comp0, comp1, comp2);
        outRes = {false, QString(), QStringLiteral("Failed to extract components for salt detection.")};
        return true;
    }
    const int cloned[3] = {indigoClone(comp0), indigoClone(comp1), indigoClone(comp2)};
    freeClones(comp0, comp1, comp2);
    if (cloned[0] < 0 || cloned[1] < 0 || cloned[2] < 0) {
        freeClones(cloned[0], cloned[1], cloned[2]);
        outRes = {false, QString(), QStringLiteral("Failed to clone components for salt detection.")};
        return true;
    }

    int metalIdx = -1, metalCount = 0;
    int halIdx[3] = {-1, -1, -1}, halCount = 0;
    int mainIdx[3] = {-1, -1, -1}, mainCount = 0;
    SaltCompInfo infos[3];
    for (int i = 0; i < 3; ++i) {
        infos[i] = classifySaltComponent(cloned[i], false);
        if (infos[i].type == SaltCompKind::METAL) { metalIdx = i; metalCount++; }
        else if (infos[i].type == SaltCompKind::HALIDE && halCount < 3) { halIdx[halCount++] = i; }
        else if (infos[i].type == SaltCompKind::MAIN && mainCount < 3) { mainIdx[mainCount++] = i; }
    }

    if (metalCount == 1 && halCount == 2) {
        const int hZ0 = infos[halIdx[0]].halogenZ;
        const int hZ1 = infos[halIdx[1]].halogenZ;
        if (hZ0 == hZ1 && hZ0 != 0) {
            const QString metalName = metalNameForZ(infos[metalIdx].metalZ, false);
            const QString halideWord = iupacHalogenSuffixWord(hZ0);
            if (!metalName.isEmpty() && !halideWord.isEmpty()) {
                freeClones(cloned[0], cloned[1], cloned[2]);
                outRes = {true, metalName + QLatin1Char(' ') + halideWord, QString()};
                return true;
            }
        }
    }

    if (metalCount != 1 || mainCount != 2) {
        freeClones(cloned[0], cloned[1], cloned[2]);
        return false;
    }
    const IupacResult mainRes0 = IupacNamer::generateName(cloned[mainIdx[0]]);
    const IupacResult mainRes1 = IupacNamer::generateName(cloned[mainIdx[1]]);
    const int metalZ = infos[metalIdx].metalZ;
    freeClones(cloned[0], cloned[1], cloned[2]);

    if (!mainRes0.success || !mainRes1.success) {
        outRes = {false, QString(), QStringLiteral("Cannot name the acid/alcohol components of this salt.")};
        return true;
    }
    if (mainRes0.name != mainRes1.name) {
        outRes = {false, QString(), QStringLiteral("Multi-component structures are not supported in Phase 1.")};
        return true;
    }
    const QString anionName = neutralAcidOrAlcoholToAnionName(mainRes0.name, 1);
    if (anionName.isEmpty()) {
        outRes = {false, QString(), QStringLiteral("Multi-component structures are not supported in Phase 1.")};
        return true;
    }
    const QString metalName = metalNameForZ(metalZ, false);
    if (metalName.isEmpty()) {
        outRes = {false, QString(), QStringLiteral("Unrecognized metal in salt.")};
        return true;
    }
    outRes = {true, metalName + QStringLiteral(" di") + anionName, QString()};
    return true;
}

} // namespace

bool tryNameP77MultiComponentSalt(int mol, int numComponents, IupacResult &outRes) {
    if (numComponents == 2) return handleTwoComponentSalt(mol, outRes);
    if (numComponents == 3) return handleThreeComponentSalt(mol, outRes);
    return false;
}
