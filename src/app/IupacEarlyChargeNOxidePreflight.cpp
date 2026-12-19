#include "IupacCoreInternal.h"
#include "IupacChargedNamer.h"
#include "IupacOniumSaltNamer.h"
#include "IupacSection4Namer.h"
#include "IupacSpecialtyFunctionalNamer.h"
#include "indigo.h"
#include <vector>

namespace iupac_core {

namespace {

// Normalize charge-separated sulfoxide resonance forms into the equivalent
// neutral double-bond sulfoxide form directly on mol.
void normalizeChargeSeparatedSulfoxides(int mol) {
    std::vector<int> sulfoxideSulfurAtomsToFix;
    int sNormIter = indigoIterateAtoms(mol);
    if (sNormIter >= 0) {
        int sNormAtom = 0;
        while ((sNormAtom = indigoNext(sNormIter)) != 0) {
            int z = indigoAtomicNumber(sNormAtom);
            int charge = 0;
            indigoGetCharge(sNormAtom, &charge);
            if (z == 16 && charge == 1) {
                int oNegSglNeighbor = -1;
                int otherNeighborCount = 0;
                bool otherNeighborsOk = true;
                int sNeiIter = indigoIterateNeighbors(sNormAtom);
                if (sNeiIter >= 0) {
                    int sNei = 0;
                    while ((sNei = indigoNext(sNeiIter)) != 0) {
                        int nZ = indigoAtomicNumber(sNei);
                        int nCharge = 0;
                        indigoGetCharge(sNei, &nCharge);
                        int bondHandle = indigoBond(sNei);
                        int order = indigoBondOrder(bondHandle);
                        indigoFree(bondHandle);
                        if (nZ == 8 && nCharge == -1 && order == 1 && oNegSglNeighbor == -1) {
                            int oOwnNeiCount = 0;
                            int oNeiIter = indigoIterateNeighbors(sNei);
                            if (oNeiIter >= 0) {
                                int oNei = 0;
                                while ((oNei = indigoNext(oNeiIter)) != 0) {
                                    oOwnNeiCount++;
                                    indigoFree(oNei);
                                }
                                indigoFree(oNeiIter);
                            }
                            if (oOwnNeiCount == 1) oNegSglNeighbor = indigoIndex(sNei);
                            else otherNeighborsOk = false;
                        } else if (nCharge != 0) {
                            otherNeighborsOk = false;
                        } else {
                            otherNeighborCount++;
                        }
                        indigoFree(sNei);
                    }
                    indigoFree(sNeiIter);
                }
                if (oNegSglNeighbor != -1 && otherNeighborsOk && otherNeighborCount == 2) {
                    sulfoxideSulfurAtomsToFix.push_back(indigoIndex(sNormAtom));
                }
            }
            indigoFree(sNormAtom);
        }
        indigoFree(sNormIter);
    }

    for (int sIdx : sulfoxideSulfurAtomsToFix) {
        int sAtom = indigoGetAtom(mol, sIdx);
        if (sAtom < 0) continue;
        int targetO = -1;
        int fixNeiIter = indigoIterateNeighbors(sAtom);
        if (fixNeiIter >= 0) {
            int fixNei = 0;
            while ((fixNei = indigoNext(fixNeiIter)) != 0) {
                int nZ = indigoAtomicNumber(fixNei);
                int nCharge = 0;
                indigoGetCharge(fixNei, &nCharge);
                if (nZ == 8 && nCharge == -1 && targetO == -1) {
                    targetO = fixNei;
                    continue;
                }
                indigoFree(fixNei);
            }
            indigoFree(fixNeiIter);
        }
        if (targetO != -1) {
            int bondHandle = indigoBond(targetO);
            if (bondHandle >= 0) {
                indigoSetBondOrder(bondHandle, 2);
                indigoFree(bondHandle);
            }
            indigoSetCharge(targetO, 0);
            indigoFree(targetO);
        }
        indigoSetCharge(sAtom, 0);
        indigoFree(sAtom);
    }
}

bool isValidTerminalThiolate(int sAtom, int &outIdx) {
    int sDeg = 0;
    bool sBondC1 = false;
    int sIt = indigoIterateNeighbors(sAtom);
    if (sIt >= 0) {
        int sn = 0;
        while ((sn = indigoNext(sIt)) != 0) {
            sDeg++;
            if (indigoAtomicNumber(sn) == 6) {
                int bh = indigoBond(sn);
                if (bh >= 0) {
                    if (indigoBondOrder(bh) == 1) sBondC1 = true;
                    indigoFree(bh);
                }
            }
            indigoFree(sn);
        }
        indigoFree(sIt);
    }
    if (sDeg == 1 && sBondC1 && indigoCountImplicitHydrogens(sAtom) == 0) {
        outIdx = indigoIndex(sAtom);
        return true;
    }
    return false;
}

bool isTerminalSingleBondedOxide(int nAtom, int oAtom) {
    bool ok = false;
    int oxygenNeighborCount = 0;
    int bondOrderNO = 0;
    int neiIterNO = indigoIterateNeighbors(oAtom);
    if (neiIterNO >= 0) {
        int neiNO = 0;
        while ((neiNO = indigoNext(neiIterNO)) != 0) {
            oxygenNeighborCount++;
            int neiZ = indigoAtomicNumber(neiNO);
            int neiCharge = 0;
            indigoGetCharge(neiNO, &neiCharge);
            if (neiZ == 7 && neiCharge == 1) {
                int bHandle = indigoBond(neiNO);
                if (bHandle >= 0) {
                    bondOrderNO = indigoBondOrder(bHandle);
                    indigoFree(bHandle);
                }
            }
            indigoFree(neiNO);
        }
        indigoFree(neiIterNO);
    }
    if (oxygenNeighborCount == 1 && bondOrderNO == 1) ok = true;

    // Exclude nitro groups where the charged nitrogen also has a double-bonded neutral O.
    if (ok) {
        int nNeiIterNO = indigoIterateNeighbors(nAtom);
        if (nNeiIterNO >= 0) {
            int nNeiNO = 0;
            while ((nNeiNO = indigoNext(nNeiIterNO)) != 0) {
                int nNeiZ = indigoAtomicNumber(nNeiNO);
                int nNeiCharge = 0;
                indigoGetCharge(nNeiNO, &nNeiCharge);
                if (nNeiZ == 8 && nNeiCharge == 0) {
                    int nBondHandle = indigoBond(nNeiNO);
                    if (nBondHandle >= 0) {
                        int nOrder = indigoBondOrder(nBondHandle);
                        indigoFree(nBondHandle);
                        if (nOrder == 2) ok = false;
                    }
                }
                indigoFree(nNeiNO);
            }
            indigoFree(nNeiIterNO);
        }
    }
    return ok;
}

int countTotalNitrogens(int mol) {
    int totalN = 0;
    int it = indigoIterateAtoms(mol);
    if (it >= 0) {
        int a = 0;
        while ((a = indigoNext(it)) != 0) {
            if (indigoAtomicNumber(a) == 7) totalN++;
            indigoFree(a);
        }
        indigoFree(it);
    }
    return totalN;
}

std::optional<IupacResult> tryNameStandaloneNOxide(int mol) {
    int chargedCount = 0;
    int nAtom = -1;
    int oAtom = -1;
    int sAtom = -1;
    bool hasRadical = false;
    bool hasIsotope = false;

    int atomIterNO = indigoIterateAtoms(mol);
    if (atomIterNO >= 0) {
        int ah = 0;
        while ((ah = indigoNext(atomIterNO)) != 0) {
            int rad = 0;
            if (indigoGetRadicalElectrons(ah, &rad) == 1 && rad > 0) hasRadical = true;
            if (indigoIsotope(ah) > 0) hasIsotope = true;
            int charge = 0;
            indigoGetCharge(ah, &charge);
            if (charge != 0 && !isExemptDipolarChargeAtom(ah)) {
                chargedCount++;
                int z = indigoAtomicNumber(ah);
                if (z == 7 && charge == 1 && nAtom == -1) {
                    nAtom = ah;
                    continue;
                }
                if (z == 8 && charge == -1 && oAtom == -1) {
                    oAtom = ah;
                    continue;
                }
                if (z == 16 && charge == -1 && sAtom == -1) {
                    sAtom = ah;
                    continue;
                }
            }
            indigoFree(ah);
        }
        indigoFree(atomIterNO);
    }

    auto freeCaptured = [&]() {
        if (nAtom != -1) indigoFree(nAtom);
        if (oAtom != -1) indigoFree(oAtom);
        if (sAtom != -1) indigoFree(sAtom);
    };

    int sOrigIdxNO = -1;
    bool validThiolateNO = false;
    if (chargedCount == 3 && sAtom != -1) {
        validThiolateNO = isValidTerminalThiolate(sAtom, sOrigIdxNO);
    }

    const bool countsOk = ((chargedCount == 2 && sAtom == -1) || (chargedCount == 3 && validThiolateNO));
    if (!countsOk || nAtom == -1 || oAtom == -1 || hasRadical || hasIsotope ||
        !isTerminalSingleBondedOxide(nAtom, oAtom)) {
        freeCaptured();
        return std::nullopt;
    }

    const int nOrigIdxNO = indigoIndex(nAtom);
    const int oOrigIdxNO = indigoIndex(oAtom);
    freeCaptured();

    int clonedNO = indigoClone(mol);
    if (clonedNO < 0) return std::nullopt;

    int targetN = indigoGetAtom(clonedNO, nOrigIdxNO);
    int targetO = indigoGetAtom(clonedNO, oOrigIdxNO);
    int targetS = (sOrigIdxNO >= 0) ? indigoGetAtom(clonedNO, sOrigIdxNO) : -1;
    if (targetN < 0 || targetO < 0 || (sOrigIdxNO >= 0 && targetS < 0)) {
        if (targetN >= 0) indigoFree(targetN);
        if (targetO >= 0) indigoFree(targetO);
        if (targetS >= 0) indigoFree(targetS);
        indigoFree(clonedNO);
        return std::nullopt;
    }

    int oxygenIndexNO = indigoIndex(targetO);
    indigoFree(targetO);
    indigoRemoveAtoms(clonedNO, 1, &oxygenIndexNO);
    int nClonedIdxNO = indigoIndex(targetN);
    indigoSetCharge(targetN, 0);
    indigoFree(targetN);
    if (targetS >= 0) {
        indigoSetCharge(targetS, 0);
        indigoFree(targetS);
    }

    const int totalNInCloned = countTotalNitrogens(clonedNO);
    indigoAromatize(clonedNO);

    IupacResult parentResNO;
    QString monoLocNO;
    bool subEmittedNO = false;
    iupacRunWithActiveNOxide(clonedNO, nClonedIdxNO, parentResNO, monoLocNO, subEmittedNO);
    indigoFree(clonedNO);

    if (!parentResNO.success) return std::nullopt;
    if (sOrigIdxNO >= 0) {
        if (parentResNO.name.endsWith("thiol")) {
            if (totalNInCloned == 1) {
                return IupacResult{true, parentResNO.name + QStringLiteral("ate N-oxide(1-)"), ""};
            }
            if (!monoLocNO.isEmpty()) {
                return IupacResult{true, parentResNO.name + QStringLiteral("ate ") + monoLocNO + QStringLiteral("-oxide(1-)"), ""};
            }
            return IupacResult{false, "", "Cannot determine N-oxide locant on multi-nitrogen thiolate."};
        }
        return std::nullopt;
    }
    if (subEmittedNO) return IupacResult{true, parentResNO.name, ""};
    if (!monoLocNO.isEmpty() && totalNInCloned >= 2) {
        return IupacResult{true, parentResNO.name + " " + monoLocNO + "-oxide", ""};
    }
    return IupacResult{true, parentResNO.name + " N-oxide", ""};
}

} // namespace

std::optional<IupacResult> iupacRunEarlyChargedAndSaltPreflight(int mol, int &outRingCount) {
    normalizeChargeSeparatedSulfoxides(mol);

    IupacResult ionRes;
    if (tryNameBareInorganicIonOrZeroCarbon(mol, ionRes)) return ionRes;

    indigoAromatize(mol);
    outRingCount = indigoCountSSSR(mol);

    int numComponents = indigoCountComponents(mol);
    if (numComponents == 2 || numComponents == 3) {
        IupacResult p77SaltRes;
        if (tryNameP77MultiComponentSalt(mol, numComponents, p77SaltRes)) return p77SaltRes;
    }

    if (numComponents == 1) {
        IupacResult res;
        if (tryNameChargedSingleElementIsotope(mol, res)) return res;
        if (tryNameStandaloneCarboxylateOrMixedAnion(mol, res)) return res;
        if (tryNameAlkoxideOrBisPhenolateAnion(mol, res)) return res;
        if (tryNameStandaloneStabilizedNitrogenAnion(mol, res)) return res;
        if (tryNameQuaternaryOxyacidZwitterion(mol, res)) return res;
        if (tryNameProtonatedAmineCation(mol, res)) return res;
        if (auto noRes = tryNameStandaloneNOxide(mol)) return *noRes;
        if (tryNameHeteroAromaticAzinium(mol, res)) return res;
        if (tryNameCyclicOrZwitterionQuat(mol, res)) return res;
        if (tryNameProtonatedAmineZwitterion(mol, res)) return res;
        if (tryNameMonoQuaternaryAmmonium(mol, res)) return res;
        if (tryNameBisQuaternaryAmmonium(mol, res)) return res;
        if (tryNameQuaternaryOrAziniumSubstituentViaProxy(mol, res)) return res;
        if (tryNameMesoionicCarbamateZwitterion(mol, res)) return res;
        if (tryNameExocyclicIminiumOrSulfonium(mol, res)) return res;
        if (tryNameAcyclicPhosphoniumOrSulfonium(mol, res)) return res;
        if (tryNameIsocyanideViaProxy(mol, res)) return res;
        if (tryNameIsoselenocyanateOrNitrone(mol, res)) return res;
    }

    if (indigoCountComponents(mol) > 1) {
        IupacResult saltRes;
        if (tryNameGeneralOrganicSalt(mol, saltRes)) return saltRes;
        return IupacResult{false, "", "Multi-component structures are not supported in Phase 1."};
    }

    return std::nullopt;
}

} // namespace iupac_core
