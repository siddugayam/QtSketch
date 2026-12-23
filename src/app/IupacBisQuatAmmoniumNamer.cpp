#include "IupacOniumSaltNamer.h"
#include "IupacChargedNamer.h"
#include "NameAssembly.h"
#include "indigo.h"
#include <QRegularExpression>
#include <algorithm>
#include <map>
#include <set>
#include <vector>

namespace {

bool collectBisQuatRemovalIndices(const std::vector<int> &chargedNitrogens,
                                  std::vector<int> &outChosen,
                                  int &outAlkylLen) {
    std::vector<int> methylIndices, ethylIndices;
    bool bothHaveMethyl = true, bothHaveEthyl = true;
    for (int nHandle : chargedNitrogens) {
        int cNeighbors = 0, methylIdx = -1, ethC1Idx = -1, ethC2Idx = -1;
        int nValence = indigoCountImplicitHydrogens(nHandle);
        const int impH = nValence;
        const int neiIter = indigoIterateNeighbors(nHandle);
        if (neiIter >= 0) {
            int nei = 0;
            while ((nei = indigoNext(neiIter)) > 0) {
                const int nZ = indigoAtomicNumber(nei);
                const int bHandle = indigoBond(nei);
                const int order = (bHandle >= 0) ? indigoBondOrder(bHandle) : 0;
                if (bHandle >= 0) indigoFree(bHandle);
                nValence += order;
                if (nZ == 6 && order == 1) {
                    cNeighbors++;
                    int cNeiCount = 0, nextCarbIdx = -1;
                    const int cNeiIter = indigoIterateNeighbors(nei);
                    if (cNeiIter >= 0) {
                        int cNei = 0;
                        while ((cNei = indigoNext(cNeiIter)) > 0) {
                            cNeiCount++;
                            if (indigoIndex(cNei) != indigoIndex(nHandle) && indigoAtomicNumber(cNei) == 6) {
                                const int cbH = indigoBond(cNei);
                                const int cbOrd = cbH >= 0 ? indigoBondOrder(cbH) : 0;
                                if (cbH >= 0) indigoFree(cbH);
                                if (cbOrd == 1) {
                                    int tcDeg = 0;
                                    const int tcIt = indigoIterateNeighbors(cNei);
                                    if (tcIt >= 0) {
                                        int tcn = 0;
                                        while ((tcn = indigoNext(tcIt)) > 0) { tcDeg++; indigoFree(tcn); }
                                        indigoFree(tcIt);
                                        if (tcn < 0) { indigoFree(cNei); indigoFree(cNeiIter); indigoFree(nei); indigoFree(neiIter); return false; }
                                    }
                                    if (tcDeg == 1) nextCarbIdx = indigoIndex(cNei);
                                }
                            }
                            indigoFree(cNei);
                        }
                        indigoFree(cNeiIter);
                        if (cNei < 0) { indigoFree(nei); indigoFree(neiIter); return false; }
                    }
                    if (cNeiCount == 1 && methylIdx == -1) methylIdx = indigoIndex(nei);
                    else if (cNeiCount == 2 && nextCarbIdx != -1 && ethC1Idx == -1) {
                        ethC1Idx = indigoIndex(nei);
                        ethC2Idx = nextCarbIdx;
                    }
                }
                indigoFree(nei);
            }
            indigoFree(neiIter);
            if (nei < 0) return false;
        }
        if (cNeighbors != 4 || impH != 0 || nValence != 4) return false;
        if (methylIdx != -1) methylIndices.push_back(methylIdx);
        else bothHaveMethyl = false;
        if (ethC1Idx != -1 && ethC2Idx != -1) {
            ethylIndices.push_back(ethC1Idx);
            ethylIndices.push_back(ethC2Idx);
        } else {
            bothHaveEthyl = false;
        }
    }
    if (!bothHaveMethyl && !bothHaveEthyl) return false;
    outAlkylLen = bothHaveMethyl ? 1 : 2;
    outChosen = bothHaveMethyl ? std::move(methylIndices) : std::move(ethylIndices);
    return true;
}

QString rewriteBisQuatDiazaPoly(int mol,
                                const std::vector<int> &chargedNitrogens,
                                const QString &bisName) {
    if (indigoCountSSSR(mol) < 2) return QString();
    Graph bisG;
    std::map<int, int> bisI2G;
    std::vector<std::set<int>> bisRings;
    if (!buildLocalGraphForChargeHandler(mol, bisG, bisI2G, bisRings)) return QString();
    for (int nH : chargedNitrogens) {
        const int nIdxB = indigoIndex(nH);
        if (!bisI2G.count(nIdxB)) return QString();
        const int nGB = bisI2G.at(nIdxB);
        bool inR = false;
        for (const auto &r : bisRings) if (r.count(nGB)) { inR = true; break; }
        if (!inR) return QString();
    }
    static const QRegularExpression reBisDiaza(QStringLiteral(
        "(?<![0-9,a-z])(\\d+),(\\d+)-diaza(?=(?:[a-z0-9,-]+)?(?:bi|tri|tetra|penta|hexa|hepta|octa|nona)cyclo\\[)"));
    auto dIt = reBisDiaza.globalMatch(bisName);
    if (!dIt.hasNext()) return QString();
    const auto dm = dIt.next();
    if (dIt.hasNext()) return QString();
    const QString loc1 = dm.captured(1), loc2 = dm.captured(2);
    QString cationName = bisName;
    cationName.replace(dm.capturedStart(), dm.capturedLength(), loc1 + QLatin1Char(',') + loc2 + QStringLiteral("-diazonia"));
    int spStart = 0;
    if (cationName.startsWith('(')) {
        int d = 0;
        for (int k = 0; k < cationName.length(); ++k) {
            if (cationName[k] == '(') ++d;
            else if (cationName[k] == ')' && --d == 0) {
                if (k + 1 < cationName.length() && cationName[k + 1] == '-') spStart = k + 2;
                break;
            }
        }
    }
    int skelStart = dm.capturedStart();
    static const QRegularExpression reOxaPref(QStringLiteral("(?:\\d+(?:,\\d+)*-(?:di|tri|tetra|penta|hexa)?(?:oxa|thia)-)+$"));
    const auto oxm = reOxaPref.match(cationName.left(skelStart));
    if (oxm.hasMatch() && oxm.capturedStart() >= spStart) skelStart = oxm.capturedStart();
    const QString updated = duplicateMethylLocantsInTopLevelSpan(cationName, spStart, skelStart, {loc1, loc2});
    return (!updated.isEmpty() && hasBalancedDelimiters(updated)) ? updated : QString();
}

int countTerminalMethylsOnChargedN(int nHandle) {
    int termMe = 0;
    const int nIt = indigoIterateNeighbors(nHandle);
    if (nIt < 0) return 0;
    int nei = 0;
    while ((nei = indigoNext(nIt)) > 0) {
        const int bh = indigoBond(nei);
        const int ord = (bh >= 0) ? indigoBondOrder(bh) : 0;
        if (bh >= 0) indigoFree(bh);
        if (indigoAtomicNumber(nei) == 6 && ord == 1) {
            int heavyDeg = 0;
            const int cIt = indigoIterateNeighbors(nei);
            if (cIt >= 0) {
                int cn = 0;
                while ((cn = indigoNext(cIt)) > 0) {
                    if (indigoAtomicNumber(cn) > 1) heavyDeg++;
                    indigoFree(cn);
                }
                indigoFree(cIt);
            }
            if (heavyDeg == 1) termMe++;
        }
        indigoFree(nei);
    }
    indigoFree(nIt);
    return termMe;
}

bool isInsideBisEnclosure(const QString &s, int pos) {
    if (pos < 0 || pos >= s.length()) return false;
    std::vector<bool> bisStack;
    for (int i = 0; i < pos; ++i) {
        const QChar c = s[i];
        if (c == '(' || c == '[' || c == '{') {
            const bool isBis = (i >= 3 && s.mid(i - 3, 3) == QLatin1String("bis") &&
                                (i == 3 || !s[i - 4].isLetter()));
            bisStack.push_back(isBis);
        } else if ((c == ')' || c == ']' || c == '}') && !bisStack.empty()) {
            bisStack.pop_back();
        }
    }
    return std::any_of(bisStack.begin(), bisStack.end(), [](bool v) { return v; });
}

QString rewriteBisMethylName(int mol, const std::vector<int> &chargedNitrogens, const QString &bisName) {
    if (bisName.endsWith(QLatin1String("diamine"))) {
        QString cationName = bisName;
        cationName.chop(1);
        cationName += QStringLiteral("ium");
        static const QRegularExpression reNumbered(QStringLiteral("N(\\d+),N\\1,N(\\d+),N\\2-tetramethyl"));
        static const QRegularExpression reSinglePair(QStringLiteral("N(\\d+),N(\\d+)-dimethyl"));
        static const QRegularExpression rePrimed(QStringLiteral("N,N,N',N'-tetramethyl"));
        if (reNumbered.match(cationName).hasMatch()) {
            return cationName.replace(reNumbered, QStringLiteral("N\\1,N\\1,N\\1,N\\2,N\\2,N\\2-hexamethyl"));
        }
        auto spIt = reSinglePair.globalMatch(cationName);
        if (spIt.hasNext()) {
            const auto spm = spIt.next();
            if (!spIt.hasNext()) {
                const QString d1 = spm.captured(1), d2 = spm.captured(2);
                if (d1 != d2) {
                    cationName.replace(spm.capturedStart(), spm.capturedLength(),
                                       QStringLiteral("N%1,N%1,N%2,N%2-tetramethyl").arg(d1, d2));
                    return cationName;
                }
                static const QRegularExpression reDiamTail(QStringLiteral("-(\\d+),(\\d+)-diaminium$"));
                QString rest = cationName;
                rest.remove(spm.capturedStart(), spm.capturedLength());
                const auto dm = reDiamTail.match(cationName);
                if (dm.hasMatch() && !rest.contains(QLatin1String("methyl"))) {
                    const QString l1 = dm.captured(1), l2 = dm.captured(2);
                    if (l1 != l2 && (d1 == l1 || d1 == l2)) {
                        const QString rep = (d1 == l1)
                            ? QStringLiteral("N%1,N%1,N%1,N%2-tetramethyl").arg(l1, l2)
                            : QStringLiteral("N%1,N%2,N%2,N%2-tetramethyl").arg(l1, l2);
                        cationName.replace(spm.capturedStart(), spm.capturedLength(), rep);
                        return cationName;
                    }
                }
            }
            return QString();
        }
        if (rePrimed.match(cationName).hasMatch()) {
            return cationName.replace(rePrimed, QStringLiteral("N,N,N,N',N',N'-hexamethyl"));
        }
    }
    if (bisName.contains(QLatin1String("di(pyrrolidin-1-yl)"))) {
        return QString(bisName).replace(QStringLiteral("di(pyrrolidin-1-yl)"), QStringLiteral("bis(1-methylpyrrolidin-1-ium-1-yl)"));
    }
    if (bisName.contains(QLatin1String("di(piperidin-1-yl)"))) {
        return QString(bisName).replace(QStringLiteral("di(piperidin-1-yl)"), QStringLiteral("bis(1-methylpiperidin-1-ium-1-yl)"));
    }
    if (bisName.contains(QLatin1String("di(4-methylpiperazin-1-yl)")) && chargedNitrogens.size() == 2) {
        const int m0 = countTerminalMethylsOnChargedN(chargedNitrogens[0]);
        const int m1 = countTerminalMethylsOnChargedN(chargedNitrogens[1]);
        if (m0 == 1 && m1 == 1) {
            return QString(bisName).replace(QStringLiteral("di(4-methylpiperazin-1-yl)"),
                                            QStringLiteral("bis(1,4-dimethylpiperazin-1-ium-1-yl)"));
        }
        if (m0 == 2 && m1 == 2) {
            return QString(bisName).replace(QStringLiteral("di(4-methylpiperazin-1-yl)"),
                                            QStringLiteral("bis(4,4-dimethylpiperazin-4-ium-1-yl)"));
        }
        return QString();
    }
    const bool twoTrimethylQuatN = (chargedNitrogens.size() == 2 &&
                                    countTerminalMethylsOnChargedN(chargedNitrogens[0]) == 3 &&
                                    countTerminalMethylsOnChargedN(chargedNitrogens[1]) == 3);
    if (twoTrimethylQuatN && bisName.startsWith(QLatin1String("bis(2-dimethylaminoethyl) "))) {
        return QString(bisName).replace(QStringLiteral("bis(2-dimethylaminoethyl) "), QStringLiteral("bis[2-(trimethylazaniumyl)ethyl] "));
    }
    if (twoTrimethylQuatN && bisName.count(QLatin1String("dimethylamino")) == 1) {
        const int at = bisName.indexOf(QLatin1String("dimethylamino"));
        if (isInsideBisEnclosure(bisName, at)) {
            const QString cat = replaceAndUpgradeEnclosingBrackets(bisName, at, 13, QStringLiteral("(trimethylazaniumyl)"));
            if (!cat.isEmpty()) return cat;
        }
    }
    if (bisName.contains(QLatin1String("1,2,3,4-tetrahydroisoquinolin-2-yl"))) {
        const int thqCnt = bisName.count(QLatin1String("1,2,3,4-tetrahydroisoquinolin-2-yl"));
        const int thqAt = bisName.indexOf(QLatin1String("1,2,3,4-tetrahydroisoquinolin-2-yl"));
        if (thqCnt == 2 || (thqCnt == 1 && isInsideBisEnclosure(bisName, thqAt))) {
            return QString(bisName).replace(QStringLiteral("1,2,3,4-tetrahydroisoquinolin-2-yl"),
                                            QStringLiteral("2-methyl-1,2,3,4-tetrahydroisoquinolin-2-ium-2-yl"));
        }
    }
    return rewriteBisQuatDiazaPoly(mol, chargedNitrogens, bisName);
}

} // namespace

bool tryNameBisQuaternaryAmmonium(int mol, IupacResult &outRes) {
    int chargedAtomCountQ = 0;
    std::vector<int> chargedNitrogenAtomsQ;
    bool hasRadicalQ = false, hasIsotopeQ = false;
    bool iterErrQ = false;
    const int atomIterQ = indigoIterateAtoms(mol);
    if (atomIterQ >= 0) {
        int ah = 0;
        while ((ah = indigoNext(atomIterQ)) > 0) {
            int rad = 0;
            if (indigoGetRadicalElectrons(ah, &rad) == 1 && rad > 0) hasRadicalQ = true;
            if (indigoIsotope(ah) > 0) hasIsotopeQ = true;
            int chg = 0;
            indigoGetCharge(ah, &chg);
            if (chg != 0 && !isExemptDipolarChargeAtom(ah)) {
                chargedAtomCountQ++;
                if (indigoAtomicNumber(ah) == 7 && chg == 1) {
                    chargedNitrogenAtomsQ.push_back(ah);
                    continue;
                }
            }
            indigoFree(ah);
        }
        if (ah < 0) iterErrQ = true;
        indigoFree(atomIterQ);
    }
    auto freeAll = [&]() { for (int nH : chargedNitrogenAtomsQ) indigoFree(nH); };
    if (iterErrQ || chargedAtomCountQ != 2 || chargedNitrogenAtomsQ.size() != 2 || hasRadicalQ || hasIsotopeQ) {
        freeAll();
        return false;
    }

    std::vector<int> chosenIndices;
    int remAlkylLen = 0;
    if (!collectBisQuatRemovalIndices(chargedNitrogenAtomsQ, chosenIndices, remAlkylLen)) {
        freeAll();
        return false;
    }
    const int clonedMolBis = indigoClone(mol);
    if (clonedMolBis < 0) { freeAll(); return false; }
    std::vector<int> removeInClone;
    for (int mIdx : chosenIndices) {
        const int h = indigoGetAtom(clonedMolBis, mIdx);
        if (h >= 0) { removeInClone.push_back(indigoIndex(h)); indigoFree(h); }
    }
    if (removeInClone.size() != chosenIndices.size()) { indigoFree(clonedMolBis); freeAll(); return false; }
    indigoRemoveAtoms(clonedMolBis, static_cast<int>(removeInClone.size()), removeInClone.data());
    if (indigoCountComponents(clonedMolBis) != 1) { indigoFree(clonedMolBis); freeAll(); return false; }

    const int iterBis = indigoIterateAtoms(clonedMolBis);
    if (iterBis >= 0) {
        int ah = 0;
        while ((ah = indigoNext(iterBis)) > 0) {
            int chg = 0;
            indigoGetCharge(ah, &chg);
            if (chg == 1 && indigoAtomicNumber(ah) == 7 && !isExemptDipolarChargeAtom(ah)) indigoSetCharge(ah, 0);
            indigoFree(ah);
        }
        indigoFree(iterBis);
        if (ah < 0) { indigoFree(clonedMolBis); freeAll(); return false; }
    }
    indigoAromatize(clonedMolBis);
    const IupacResult bisRes = IupacNamer::generateName(clonedMolBis);
    indigoFree(clonedMolBis);
    if (!bisRes.success) { freeAll(); return false; }

    if (remAlkylLen == 1) {
        const QString out = rewriteBisMethylName(mol, chargedNitrogenAtomsQ, bisRes.name);
        if (!out.isEmpty()) { freeAll(); outRes = {true, out, QString()}; return true; }
    } else if (remAlkylLen == 2) {
        const int etCnt = bisRes.name.count(QLatin1String("(ethyl)amino"));
        const bool isBisGrouped = (etCnt == 1 && isInsideBisEnclosure(bisRes.name, bisRes.name.indexOf(QLatin1String("(ethyl)amino"))));
        if (etCnt == 2 || isBisGrouped) {
            static const QRegularExpression reBisEtAm(QStringLiteral(
                "\\{?(\\[(?:[^\\[\\]]|\\[[^\\]]*\\])*\\]|\\((?:[^()]|\\([^()]*\\))*\\)|[a-z0-9,-]+)\\(ethyl\\)amino\\}?"));
            auto etIt = reBisEtAm.globalMatch(bisRes.name);
            int matchCnt = 0;
            while (etIt.hasNext()) { etIt.next(); matchCnt++; }
            if (matchCnt == etCnt) {
                QString cationName = bisRes.name;
                cationName.replace(reBisEtAm, QStringLiteral("{\\1(diethyl)azaniumyl}"));
                freeAll();
                outRes = {true, cationName, QString()};
                return true;
            }
        }
    }
    freeAll();
    return false;
}

bool tryNameMesoionicCarbamateZwitterion(int mol, IupacResult &outRes) {
    int chgM = 0, nPosM = -1, nPosIdxM = -1, nNegM = -1, nNegIdxM = -1;
    bool radOrIsoM = false;
    bool iterErrM = false;
    const int itM = indigoIterateAtoms(mol);
    if (itM >= 0) {
        int ah = 0;
        while ((ah = indigoNext(itM)) > 0) {
            int rad = 0;
            if (indigoGetRadicalElectrons(ah, &rad) == 1 && rad > 0) radOrIsoM = true;
            if (indigoIsotope(ah) > 0) radOrIsoM = true;
            int chg = 0;
            indigoGetCharge(ah, &chg);
            if (chg != 0 && !isExemptDipolarChargeAtom(ah)) {
                ++chgM;
                const int z = indigoAtomicNumber(ah);
                if (z == 7 && chg == 1 && nPosM == -1) { nPosM = ah; nPosIdxM = indigoIndex(ah); continue; }
                if (z == 7 && chg == -1 && nNegM == -1) { nNegM = ah; nNegIdxM = indigoIndex(ah); continue; }
            }
            indigoFree(ah);
        }
        if (ah < 0) iterErrM = true;
        indigoFree(itM);
    }
    auto releaseM = [&]() {
        if (nPosM >= 0) indigoFree(nPosM);
        if (nNegM >= 0) indigoFree(nNegM);
    };
    if (iterErrM || radOrIsoM || chgM != 2 || nPosM < 0 || nNegM < 0 ||
        indigoCountImplicitHydrogens(nPosM) != 0 || indigoCountImplicitHydrogens(nNegM) != 0 ||
        indigoDegree(nPosM) != 3 || indigoDegree(nNegM) != 2) {
        releaseM();
        return false;
    }

    Graph locG;
    std::map<int, int> locI2G;
    std::vector<std::set<int>> locRings;
    if (!buildLocalGraphForChargeHandler(mol, locG, locI2G, locRings) ||
        !locI2G.count(nPosIdxM) || !locI2G.count(nNegIdxM)) {
        releaseM();
        return false;
    }
    const int nPosG = locI2G.at(nPosIdxM), nNegG = locI2G.at(nNegIdxM);
    bool validMeso = false;
    for (const auto &r : locRings) {
        if (r.size() != 5 || !r.count(nPosG)) continue;
        bool adjRingC = false, hasCarbonyl = false;
        for (size_t ni = 0; ni < locG.nodes[nNegG].neighbors.size(); ++ni) {
            if (locG.nodes[nNegG].bondOrders[ni] != 1) continue;
            const int nn = locG.nodes[nNegG].neighbors[ni];
            if (r.count(nn) && locG.nodes[nn].atomicNumber == 6) adjRingC = true;
            else if (locG.nodes[nn].atomicNumber == 6) {
                for (size_t ci = 0; ci < locG.nodes[nn].neighbors.size(); ++ci) {
                    if (locG.nodes[nn].bondOrders[ci] == 2 &&
                        locG.nodes[locG.nodes[nn].neighbors[ci]].atomicNumber == 8) {
                        hasCarbonyl = true;
                    }
                }
            }
        }
        int exoBonds = 0;
        for (int rn : r) for (int rnn : locG.nodes[rn].neighbors) if (!r.count(rnn)) ++exoBonds;
        if (adjRingC && hasCarbonyl && exoBonds == 2) { validMeso = true; break; }
    }
    releaseM();
    if (!validMeso) return false;

    const int clM = indigoClone(mol);
    if (clM < 0) return false;
    const int pCl = indigoGetAtom(clM, nPosIdxM);
    const int negCl = indigoGetAtom(clM, nNegIdxM);
    if (pCl < 0 || negCl < 0) {
        if (pCl >= 0) indigoFree(pCl);
        if (negCl >= 0) indigoFree(negCl);
        indigoFree(clM);
        return false;
    }
    indigoSetCharge(pCl, 0);
    indigoSetCharge(negCl, 0);
    indigoFree(pCl);
    indigoFree(negCl);
    indigoAromatize(clM);
    const IupacResult nRes = IupacNamer::generateName(clM);
    indigoFree(clM);
    if (!nRes.success) return false;

    static const QRegularExpression reMesoCarb(QStringLiteral("^(methyl|ethyl|propyl|butyl) \\((.+)-(\\d+)-yl\\)carbamate$"));
    const auto mm = reMesoCarb.match(nRes.name);
    if (!mm.hasMatch()) return false;
    const QString alk = mm.captured(1);
    const QString acylTok = QString("(%1oxycarbonyl)").arg(alk.left(alk.length() - 2));
    const QString ringBody = mm.captured(2);
    static const QRegularExpression reLeadLoc(QStringLiteral("^(\\d+)-"));
    const auto lm = reLeadLoc.match(ringBody);
    if (!lm.hasMatch()) return false;
    const QString ringIum = ringBody + QString("-%1-ium-%2-yl").arg(lm.captured(1), mm.captured(3));
    const QString wrapRing = ringIum.contains('[') ? QString("{%1}").arg(ringIum)
                           : (ringIum.contains('(') ? QString("[%1]").arg(ringIum) : QString("(%1)").arg(ringIum));
    const bool acylFirst = alphabetizationKey(acylTok).toLower() < alphabetizationKey(wrapRing).toLower();
    const QString out = (acylFirst ? (acylTok + wrapRing) : (wrapRing + acylTok)) + QStringLiteral("azanide");
    if (!hasBalancedDelimiters(out)) return false;
    outRes = {true, out, QString()};
    return true;
}
