#include "IupacSection4Namer.h"
#include "IupacChargedNamer.h"
#include "NameAssembly.h"
#include "indigo.h"
#include <QRegularExpression>
#include <vector>

namespace {

bool tryNamePhosphonoformateSpecial(int mol, IupacResult &outRes) {
    int cDeprot = 0, pDeprot = 0;
    const int pIt = indigoIterateAtoms(mol);
    if (pIt >= 0) {
        int ah = 0;
        while ((ah = indigoNext(pIt)) > 0) {
            int chg = 0;
            indigoGetCharge(ah, &chg);
            if (chg == -1 && indigoAtomicNumber(ah) == 8 && !isExemptDipolarChargeAtom(ah)) {
                const int nIt = indigoIterateNeighbors(ah);
                if (nIt >= 0) {
                    const int nb = indigoNext(nIt);
                    if (nb > 0) {
                        const int nz = indigoAtomicNumber(nb);
                        if (nz == 6) ++cDeprot;
                        else if (nz == 15) ++pDeprot;
                        indigoFree(nb);
                    }
                    indigoFree(nIt);
                }
            }
            indigoFree(ah);
        }
        indigoFree(pIt);
    }
    if (cDeprot == 1 && pDeprot == 2) {
        outRes = {true, QStringLiteral("phosphonatoformate(3-)"), QString()};
        return true;
    }
    if (cDeprot == 1 && pDeprot == 0) {
        outRes = {true, QStringLiteral("phosphonoformate(1-)"), QString()};
        return true;
    }
    if (cDeprot == 0 && pDeprot == 2) {
        outRes = {true, QStringLiteral("carboxyphosphonate(2-)"), QString()};
        return true;
    }
    if (cDeprot == 1 && pDeprot == 1) {
        outRes = {true, QStringLiteral("hydrogen phosphonatoformate(2-)"), QString()};
        return true;
    }
    if (cDeprot == 0 && pDeprot == 1) {
        outRes = {true, QStringLiteral("hydrogen carboxyphosphonate(1-)"), QString()};
        return true;
    }
    return false;
}

void upgradeFullyDeprotonatedAcidPrefixes(int mol, QString &anionName) {
    int cDeprot = 0, sDeprot = 0, pDeprot = 0;
    int cNeutralOH = 0, sNeutralOH = 0, pNeutralOH = 0;
    const int aIt = indigoIterateAtoms(mol);
    if (aIt >= 0) {
        int ah = 0;
        while ((ah = indigoNext(aIt)) > 0) {
            if (indigoAtomicNumber(ah) == 8 && !isExemptDipolarChargeAtom(ah)) {
                int chg = 0;
                indigoGetCharge(ah, &chg);
                const int nIt = indigoIterateNeighbors(ah);
                int nb = 0, extra = 0, ord1 = 0, expH = 0;
                if (nIt >= 0) {
                    int t = 0;
                    while ((t = indigoNext(nIt)) > 0) {
                        if (indigoAtomicNumber(t) == 1) {
                            expH++;
                            indigoFree(t);
                        } else if (nb == 0) {
                            nb = t;
                            const int bH = indigoBond(t);
                            ord1 = bH >= 0 ? indigoBondOrder(bH) : 0;
                            if (bH >= 0) indigoFree(bH);
                        } else {
                            extra = t;
                            indigoFree(t);
                        }
                    }
                    indigoFree(nIt);
                }
                const int impH = indigoCountImplicitHydrogens(ah);
                const bool isDeprot = (chg == -1 && nb != 0 && extra == 0 && ord1 == 1);
                const bool isNeutOH = (chg == 0 && (impH + expH >= 1) && nb != 0 && extra == 0 && ord1 == 1);
                if (isDeprot || isNeutOH) {
                    const int nbZ = indigoAtomicNumber(nb);
                    if (nbZ == 6 || nbZ == 16 || nbZ == 15) {
                        bool hasDblO = false;
                        const int cIt = indigoIterateNeighbors(nb);
                        if (cIt >= 0) {
                            int cn = 0;
                            while ((cn = indigoNext(cIt)) > 0) {
                                if (indigoAtomicNumber(cn) == 8) {
                                    const int bH2 = indigoBond(cn);
                                    if (bH2 >= 0) {
                                        if (indigoBondOrder(bH2) == 2) hasDblO = true;
                                        indigoFree(bH2);
                                    }
                                }
                                indigoFree(cn);
                            }
                            indigoFree(cIt);
                        }
                        if (hasDblO) {
                            if (nbZ == 6) (isDeprot ? cDeprot : cNeutralOH)++;
                            else if (nbZ == 16) (isDeprot ? sDeprot : sNeutralOH)++;
                            else if (nbZ == 15) (isDeprot ? pDeprot : pNeutralOH)++;
                        }
                    }
                }
                if (nb != 0) indigoFree(nb);
            }
            indigoFree(ah);
        }
        indigoFree(aIt);
    }
    if (cDeprot > 0 && cNeutralOH == 0) {
        static const QRegularExpression reSubCarboxyAll(
            QStringLiteral("(?<![a-z])(di|tri|tetra|penta|hexa)?carboxy(?!l|lat)"));
        anionName.replace(reSubCarboxyAll, QStringLiteral("\\1carboxylato"));
        anionName = replaceDeprotonatedAcidHydroxyOxo(anionName);
    }
    if (sDeprot > 0 && sNeutralOH == 0) {
        static const QRegularExpression reSubSulfoAll(
            QStringLiteral("(?<![a-z])(di|tri|tetra|penta|hexa)?sulfo(?!n|l)"));
        anionName.replace(reSubSulfoAll, QStringLiteral("\\1sulfonato"));
    }
    if (pDeprot > 0 && pNeutralOH == 0) {
        anionName.replace(QStringLiteral("(hydroxy)phosphoryl"), QStringLiteral("(oxido)phosphoryl"));
    }
}

bool tryNameMixedOxyAcidAlkoxideAnion(int mol, int chargedAtomCount, IupacResult &outRes) {
    std::vector<int> mixedAllOIndices;
    std::vector<int> mixedOxyAcidOIndices;
    std::vector<int> mixedAlkoxideOIndices;
    bool mixedOk = true;
    bool hasDeprotMixedCarbonyl = false;
    const int itMix = indigoIterateAtoms(mol);
    if (itMix >= 0) {
        int ah = 0;
        while ((ah = indigoNext(itMix)) > 0) {
            int chg = 0;
            indigoGetCharge(ah, &chg);
            if (chg == -1 && indigoAtomicNumber(ah) == 8 && !isExemptDipolarChargeAtom(ah)) {
                const int oIdx = indigoIndex(ah);
                mixedAllOIndices.push_back(oIdx);
                if (isOxyAcidAnionOxygen(ah)) {
                    mixedOxyAcidOIndices.push_back(oIdx);
                    const int oxNeiIt = indigoIterateNeighbors(ah);
                    if (oxNeiIt >= 0) {
                        const int oxNb = indigoNext(oxNeiIt);
                        if (oxNb > 0) {
                            if (indigoAtomicNumber(oxNb) == 6) hasDeprotMixedCarbonyl = true;
                            indigoFree(oxNb);
                        }
                        indigoFree(oxNeiIt);
                    }
                } else {
                    const int neiIt = indigoIterateNeighbors(ah);
                    bool singleC = false;
                    if (neiIt >= 0) {
                        const int n1 = indigoNext(neiIt);
                        const int n2 = n1 ? indigoNext(neiIt) : 0;
                        if (n2) indigoFree(n2);
                        if (n1 && !n2 && indigoAtomicNumber(n1) == 6) {
                            const int bH = indigoBond(n1);
                            if (bH >= 0) {
                                if (indigoBondOrder(bH) == 1) singleC = true;
                                indigoFree(bH);
                            }
                        }
                        if (n1) indigoFree(n1);
                        indigoFree(neiIt);
                    }
                    if (singleC) mixedAlkoxideOIndices.push_back(oIdx);
                    else mixedOk = false;
                }
            }
            indigoFree(ah);
        }
        indigoFree(itMix);
    }

    if (!mixedOk || mixedAlkoxideOIndices.empty() ||
        static_cast<int>(mixedAllOIndices.size()) != chargedAtomCount) {
        return false;
    }

    const int clMix = indigoClone(mol);
    if (clMix < 0) return false;
    for (int oIdx : mixedAllOIndices) {
        const int oh = indigoGetAtom(clMix, oIdx);
        if (oh >= 0) {
            indigoSetCharge(oh, 0);
            indigoFree(oh);
        }
    }
    indigoAromatize(clMix);
    const IupacResult neutMix = IupacNamer::generateName(clMix);
    if (mixedOxyAcidOIndices.empty()) {
        if (!neutMix.success) {
            indigoFree(clMix);
            return false;
        }
        const QString probeAnion = neutralAcidOrAlcoholToAnionName(
            neutMix.name, static_cast<int>(mixedAlkoxideOIndices.size()));
        const bool isAlcoholOrBisPhenol =
            neutMix.name.endsWith(QLatin1String("ol")) ||
            neutMix.name.endsWith(QLatin1String("ol)")) ||
            neutMix.name.endsWith(QLatin1String("ol]")) ||
            neutMix.name.endsWith(QLatin1String("ol}"));
        if (isAlcoholOrBisPhenol || probeAnion.isEmpty()) {
            indigoFree(clMix);
            return false;
        }
        QString workNm = neutMix.name;
        bool convOk = true;
        for (int alkIdx : mixedAlkoxideOIndices) {
            QString oLoc;
            int oDepth = 0;
            if (!findDeprotonatedHydroxyLocant(clMix, alkIdx, neutMix.name, oLoc, oDepth)) {
                convOk = false;
                break;
            }
            const QString nextNm = replaceHydroxyLocantWithOxido(workNm, oLoc, oDepth);
            if (nextNm.isEmpty()) {
                convOk = false;
                break;
            }
            workNm = nextNm;
        }
        indigoFree(clMix);
        if (convOk && !workNm.isEmpty() && hasBalancedDelimiters(workNm)) {
            outRes = {true, workNm + QString("(%1-)").arg(chargedAtomCount), QString()};
        } else {
            outRes = {false, QString(), QStringLiteral("Charged atoms are not supported")};
        }
        return true;
    }
    if (neutMix.success) {
        QString workNm = neutMix.name;
        bool convOk = true;
        for (int alkIdx : mixedAlkoxideOIndices) {
            QString oLoc;
            int oDepth = 0;
            if (!findDeprotonatedHydroxyLocant(clMix, alkIdx, neutMix.name, oLoc, oDepth)) {
                convOk = false;
                break;
            }
            const QString nextNm = replaceHydroxyLocantWithOxido(workNm, oLoc, oDepth);
            if (nextNm.isEmpty()) {
                convOk = false;
                break;
            }
            workNm = nextNm;
        }
        if (convOk) {
            QString finalAnion = applyOxyAcidAnionList(clMix, workNm, mixedOxyAcidOIndices);
            if (finalAnion.isEmpty() &&
                (hasDeprotMixedCarbonyl || (!workNm.endsWith(QLatin1String("oic acid")) &&
                                            !workNm.endsWith(QLatin1String("carboxylic acid"))))) {
                finalAnion = neutralAcidOrAlcoholToAnionName(
                    workNm, static_cast<int>(mixedOxyAcidOIndices.size()));
            }
            if (!finalAnion.isEmpty() && hasBalancedDelimiters(finalAnion)) {
                indigoFree(clMix);
                outRes = {true, finalAnion + QString("(%1-)").arg(chargedAtomCount), QString()};
                return true;
            }
        }
    }
    indigoFree(clMix);
    return false;
}

} // namespace

bool tryNameStandaloneCarboxylateOrMixedAnion(int mol, IupacResult &outRes) {
    int chargedAtomCount = 0;
    std::vector<int> chargedOxygenAtoms;
    bool hasRadical = false;
    bool hasIsotope = false;

    const int atomIterCheck = indigoIterateAtoms(mol);
    if (atomIterCheck >= 0) {
        int atomHandleCheck = 0;
        while ((atomHandleCheck = indigoNext(atomIterCheck)) > 0) {
            int rad = 0;
            if (indigoGetRadicalElectrons(atomHandleCheck, &rad) == 1 && rad > 0) {
                hasRadical = true;
            }
            if (indigoIsotope(atomHandleCheck) > 0) {
                hasIsotope = true;
            }
            int charge = 0;
            indigoGetCharge(atomHandleCheck, &charge);
            if (charge != 0 && !isExemptDipolarChargeAtom(atomHandleCheck)) {
                chargedAtomCount++;
                const int z = indigoAtomicNumber(atomHandleCheck);
                if (z == 8 && charge == -1) {
                    chargedOxygenAtoms.push_back(atomHandleCheck);
                    continue;
                }
            }
            indigoFree(atomHandleCheck);
        }
        indigoFree(atomIterCheck);
    }

    if (chargedOxygenAtoms.empty() ||
        chargedAtomCount != static_cast<int>(chargedOxygenAtoms.size()) ||
        hasRadical || hasIsotope) {
        for (int chargedOxygenAtom : chargedOxygenAtoms) indigoFree(chargedOxygenAtom);
        return false;
    }

    bool allCarboxylate = true;
    bool hasDeprotCarbonyl = false;
    std::vector<int> oxyAcidOIndices;
    for (int chargedOxygenAtom : chargedOxygenAtoms) {
        if (!isOxyAcidAnionOxygen(chargedOxygenAtom)) allCarboxylate = false;
        oxyAcidOIndices.push_back(indigoIndex(chargedOxygenAtom));
        const int nIt = indigoIterateNeighbors(chargedOxygenAtom);
        if (nIt >= 0) {
            const int nb = indigoNext(nIt);
            if (nb > 0) {
                if (indigoAtomicNumber(nb) == 6) hasDeprotCarbonyl = true;
                indigoFree(nb);
            }
            indigoFree(nIt);
        }
        indigoFree(chargedOxygenAtom);
    }

    if (!allCarboxylate) {
        return tryNameMixedOxyAcidAlkoxideAnion(mol, chargedAtomCount, outRes);
    }

    const int anionCount = static_cast<int>(chargedOxygenAtoms.size());
    const int cloned = indigoClone(mol);
    if (cloned < 0) {
        outRes = {false, QString(), QStringLiteral("Failed to clone molecule for anion naming.")};
        return true;
    }
    const int clonedAtomIter = indigoIterateAtoms(cloned);
    if (clonedAtomIter < 0) {
        indigoFree(cloned);
        outRes = {false, QString(), QStringLiteral("Failed to iterate atoms in cloned molecule.")};
        return true;
    }

    int neutralizedCount = 0;
    int clonedAtomHandle = 0;
    while ((clonedAtomHandle = indigoNext(clonedAtomIter)) > 0) {
        int cCharge = 0;
        indigoGetCharge(clonedAtomHandle, &cCharge);
        if (cCharge == -1 && indigoAtomicNumber(clonedAtomHandle) == 8 &&
            !isExemptDipolarChargeAtom(clonedAtomHandle)) {
            indigoSetCharge(clonedAtomHandle, 0);
            neutralizedCount++;
        }
        indigoFree(clonedAtomHandle);
    }
    indigoFree(clonedAtomIter);

    if (neutralizedCount != anionCount) {
        indigoFree(cloned);
        outRes = {false, QString(), QStringLiteral("Failed to find all charged oxygens in cloned molecule.")};
        return true;
    }

    indigoAromatize(cloned);
    const IupacResult neutralRes = IupacNamer::generateName(cloned);
    if (!neutralRes.success) {
        indigoFree(cloned);
        outRes = {false, QString(), QStringLiteral("Cannot name the neutral acid for anion: ") + neutralRes.error};
        return true;
    }

    if (neutralRes.name == QLatin1String("phosphonoformic acid") &&
        tryNamePhosphonoformateSpecial(mol, outRes)) {
        indigoFree(cloned);
        return true;
    }

    QString anionName;
    if (!hasDeprotCarbonyl &&
        (neutralRes.name.endsWith(QLatin1String("oic acid")) ||
         neutralRes.name.endsWith(QLatin1String("carboxylic acid")))) {
        anionName = applyOxyAcidAnionList(cloned, neutralRes.name, oxyAcidOIndices);
    } else {
        anionName = neutralAcidOrAlcoholToAnionName(neutralRes.name, anionCount);
    }
    indigoFree(cloned);
    if (anionName.isEmpty()) {
        outRes = {false, QString(), QStringLiteral("Failed to generate anion name for carboxylate.")};
        return true;
    }

    upgradeFullyDeprotonatedAcidPrefixes(mol, anionName);
    outRes = {true, anionName + QLatin1Char('(') + QString::number(anionCount) + QStringLiteral("-)"), QString()};
    return true;
}
