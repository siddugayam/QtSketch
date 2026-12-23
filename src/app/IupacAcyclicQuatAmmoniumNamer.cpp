#include "IupacOniumSaltNamer.h"
#include "IupacChargedNamer.h"
#include "NameAssembly.h"
#include "indigo.h"
#include <QRegularExpression>
#include <QStringList>
#include <algorithm>
#include <map>
#include <set>
#include <vector>

namespace {

int traceAlkylLength(int carbonNbr, int chargedNitrogenIdx) {
    int length = 1, current = carbonNbr, prevIdx = chargedNitrogenIdx;
    bool thisBranchValid = true;
    while (true) {
        int nextCount = 0, nextAtom = 0;
        bool validChain = true;
        const int neiIter = indigoIterateNeighbors(current);
        if (neiIter >= 0) {
            int traceNei = 0;
            while ((traceNei = indigoNext(neiIter)) != 0) {
                const int traceIdx = indigoIndex(traceNei);
                if (traceIdx == prevIdx) { indigoFree(traceNei); continue; }
                const int nZ = indigoAtomicNumber(traceNei);
                if (nZ == 1) { indigoFree(traceNei); continue; }
                const int tBond = indigoBond(traceNei);
                const int tOrd = (tBond >= 0) ? indigoBondOrder(tBond) : 0;
                if (tBond >= 0) indigoFree(tBond);
                int nCharge = 0;
                indigoGetCharge(traceNei, &nCharge);
                if (nZ != 6 || nCharge != 0 || tOrd != 1) {
                    validChain = false;
                    indigoFree(traceNei);
                } else {
                    nextCount++;
                    if (nextAtom == 0) nextAtom = traceNei;
                    else indigoFree(traceNei);
                }
            }
            indigoFree(neiIter);
        }
        if (!validChain || nextCount > 1) {
            if (nextAtom != 0) indigoFree(nextAtom);
            thisBranchValid = false;
            break;
        }
        if (nextCount == 0) {
            if (nextAtom != 0) indigoFree(nextAtom);
            break;
        }
        length++;
        prevIdx = indigoIndex(current);
        if (current != carbonNbr) indigoFree(current);
        current = nextAtom;
        if (length > 4) { thisBranchValid = false; break; }
    }
    if (current != carbonNbr) indigoFree(current);
    return thisBranchValid ? length : -1;
}

std::vector<int> collectSimpleBranchIndigoIndices(int rCarbon, int chargedNitrogenIdx, int len) {
    std::vector<int> out;
    int rCurrent = rCarbon, rPrevIdx = chargedNitrogenIdx;
    out.push_back(indigoIndex(rCurrent));
    for (int step = 1; step < len; ++step) {
        const int rNeiIter = indigoIterateNeighbors(rCurrent);
        int rNext = -1;
        if (rNeiIter >= 0) {
            int rNei = 0;
            while ((rNei = indigoNext(rNeiIter)) != 0) {
                if (rNext == -1 && indigoIndex(rNei) != rPrevIdx && indigoAtomicNumber(rNei) == 6) {
                    rNext = rNei;
                    continue;
                }
                indigoFree(rNei);
            }
            indigoFree(rNeiIter);
        }
        if (rNext == -1) break;
        out.push_back(indigoIndex(rNext));
        rPrevIdx = indigoIndex(rCurrent);
        if (rCurrent != rCarbon) indigoFree(rCurrent);
        rCurrent = rNext;
    }
    if (rCurrent != rCarbon) indigoFree(rCurrent);
    return out;
}

std::map<int, int> mapSourceToCloneIndices(int srcMol, int clonedMol) {
    std::map<int, int> out;
    const int itS = indigoIterateAtoms(srcMol), itC = indigoIterateAtoms(clonedMol);
    if (itS >= 0 && itC >= 0) {
        while (true) {
            const int aS = indigoNext(itS), aC = indigoNext(itC);
            if (aS <= 0 || aC <= 0) {
                if (aS > 0) indigoFree(aS);
                if (aC > 0) indigoFree(aC);
                if (aS != 0 || aC != 0) out.clear();
                break;
            }
            out[indigoIndex(aS)] = indigoIndex(aC);
            indigoFree(aS);
            indigoFree(aC);
        }
    }
    if (itS >= 0) indigoFree(itS);
    if (itC >= 0) indigoFree(itC);
    return out;
}

IupacResult nameTertiaryCloneRemovingBranch(int mol, int rCarbon, int chargedNitrogenIdx, int len) {
    const std::vector<int> remOrig = collectSimpleBranchIndigoIndices(rCarbon, chargedNitrogenIdx, len);
    const int clonedMol = indigoClone(mol);
    if (clonedMol < 0) return {};
    const std::map<int, int> srcToCl = mapSourceToCloneIndices(mol, clonedMol);
    std::vector<int> remInClone;
    for (int origIdx : remOrig) {
        const auto mIt = srcToCl.find(origIdx);
        const int h = (mIt != srcToCl.end()) ? indigoGetAtom(clonedMol, mIt->second) : -1;
        if (h >= 0) { remInClone.push_back(indigoIndex(h)); indigoFree(h); }
    }
    if (remInClone.size() != remOrig.size() || remInClone.empty()) { indigoFree(clonedMol); return {}; }
    indigoRemoveAtoms(clonedMol, static_cast<int>(remInClone.size()), remInClone.data());
    if (indigoCountComponents(clonedMol) != 1) { indigoFree(clonedMol); return {}; }

    int nInClone = -1;
    const int atomIt = indigoIterateAtoms(clonedMol);
    if (atomIt >= 0) {
        int ah = 0;
        while ((ah = indigoNext(atomIt)) != 0) {
            int chg = 0;
            indigoGetCharge(ah, &chg);
            if (chg == 1 && indigoAtomicNumber(ah) == 7 && !isExemptDipolarChargeAtom(ah) && nInClone == -1) {
                nInClone = ah;
                continue;
            }
            indigoFree(ah);
        }
        indigoFree(atomIt);
    }
    if (nInClone == -1) { indigoFree(clonedMol); return {}; }
    indigoSetCharge(nInClone, 0);
    indigoFree(nInClone);
    indigoAromatize(clonedMol);
    const IupacResult res = IupacNamer::generateName(clonedMol);
    indigoFree(clonedMol);
    return res;
}

QString alkylPrefixForLen(int len) {
    switch (len) {
        case 1: return QStringLiteral("methyl");
        case 2: return QStringLiteral("ethyl");
        case 3: return QStringLiteral("propyl");
        case 4: return QStringLiteral("butyl");
        default: return QString();
    }
}

QString tryRewriteTrioQuatName(const QString &baseName, const QString &alkylPrefix) {
    QString finalName = baseName;
    const QString diToken = QStringLiteral("N,N-di") + alkylPrefix;
    const QString monoToken = QStringLiteral("N-") + alkylPrefix;
    bool bumped = false;
    const int diPos = finalName.indexOf(diToken);
    if (diPos != -1) {
        finalName.replace(diPos, diToken.length(), QStringLiteral("N,N,N-tri") + alkylPrefix);
        bumped = true;
    } else {
        const int monoPos = finalName.indexOf(monoToken);
        if (monoPos != -1) {
            finalName.replace(monoPos, monoToken.length(), diToken);
            bumped = true;
        }
    }
    const QString target = QStringLiteral("di") + alkylPrefix + QStringLiteral("amino");
    if (bumped && !baseName.contains(target) &&
        (finalName.endsWith(QLatin1String("amine")) || finalName.endsWith(QLatin1String("aniline"))) &&
        !finalName.endsWith(QLatin1String("diamine")) && !finalName.endsWith(QLatin1String("triamine"))) {
        finalName.chop(1);
        return finalName + QStringLiteral("ium");
    }
    if (!baseName.contains(target)) return QString();

    const QString lead = QStringLiteral("2-") + target;
    const QString triAlkyl = QStringLiteral("N,N,N-tri") + alkylPrefix;
    auto ethaniumName = [&](const QString &prefix, const QString &key) {
        return key < alkylPrefix ? (prefix + QLatin1Char('-') + triAlkyl + QStringLiteral("ethan-1-aminium"))
                                 : (triAlkyl + QLatin1Char('-') + prefix + QStringLiteral("ethan-1-aminium"));
    };
    if (baseName == lead + QLatin1String("ethanol")) return ethaniumName(QStringLiteral("2-hydroxy"), QStringLiteral("hydroxy"));
    if (baseName == lead + QLatin1String("ethyl carbamate")) return ethaniumName(QStringLiteral("2-(carbamoyloxy)"), QStringLiteral("carbamoyloxy"));
    if (baseName == QLatin1Char('(') + lead + QLatin1String("ethyl) ethanoate")) return ethaniumName(QStringLiteral("2-(acetyloxy)"), QStringLiteral("acetyloxy"));
    if (baseName == lead + QLatin1String("ethanoic acid") || baseName == lead + QLatin1String("acetic acid")) {
        return QStringLiteral("2-(tri") + alkylPrefix + QStringLiteral("azaniumyl)ethanoic acid");
    }
    static const QRegularExpression reLead(QStringLiteral("(?:^|[-(\\[])\\d+-$|^$|[(\\[]$"));
    static const QRegularExpression reMultOpen(QStringLiteral("(?:di|tri|tetra|penta|hexa|hepta|octa|nona|deca|bis|tris|kis)$"));
    const int at = baseName.indexOf(target);
    std::vector<bool> multStack;
    for (int i = 0; i < at; ++i) {
        if (baseName[i] == '(' || baseName[i] == '[' || baseName[i] == '{') multStack.push_back(reMultOpen.match(baseName.left(i)).hasMatch());
        else if ((baseName[i] == ')' || baseName[i] == ']' || baseName[i] == '}') && !multStack.empty()) multStack.pop_back();
    }
    if (std::none_of(multStack.begin(), multStack.end(), [](bool v) { return v; }) &&
        baseName.count(target) == 1 && reLead.match(baseName.left(at)).hasMatch()) {
        QString cationName = baseName;
        const bool alreadyParen = (at > 0 && baseName[at - 1] == '(' &&
                                   at + target.length() < baseName.length() &&
                                   baseName[at + target.length()] == ')');
        const QString rep = alreadyParen ? (QStringLiteral("tri") + alkylPrefix + QStringLiteral("azaniumyl"))
                                         : (QStringLiteral("(tri") + alkylPrefix + QStringLiteral("azaniumyl)"));
        cationName.replace(at, target.length(), rep);
        return cationName;
    }
    return QString();
}

QString tryGeneralAcyclicQuat(int mol, int chargedNitrogenIdx) {
    Graph locG;
    std::map<int, int> locI2G;
    std::vector<std::set<int>> locRings;
    if (!buildLocalGraphForChargeHandler(mol, locG, locI2G, locRings) || !locI2G.count(chargedNitrogenIdx)) return QString();
    const int nG = locI2G.at(chargedNitrogenIdx);
    for (const auto &r : locRings) if (r.count(nG)) return QString();
    if (locG.nodes[nG].neighbors.size() != 4) return QString();

    for (int u = 0; u < static_cast<int>(locG.nodes.size()); ++u) {
        if (u == nG) continue;
        const int az = locG.nodes[u].atomicNumber;
        if (az == 6) {
            for (size_t k = 0; k < locG.nodes[u].neighbors.size(); ++k) {
                const int bo = locG.nodes[u].bondOrders[k];
                const int nz = locG.nodes[locG.nodes[u].neighbors[k]].atomicNumber;
                if ((nz == 8 && bo == 2) || (nz == 7 && bo == 3)) return QString();
            }
        } else if (az == 8 && locG.nodes[u].totalH >= 1) {
            return QString();
        } else if (az == 15 || az == 16) {
            for (size_t k = 0; k < locG.nodes[u].neighbors.size(); ++k) {
                if (locG.nodes[locG.nodes[u].neighbors[k]].atomicNumber == 8 && locG.nodes[u].bondOrders[k] == 2) {
                    return QString();
                }
            }
        }
    }

    int bestParentNb = -1, bestSimpleLen = -1;
    for (int nb : locG.nodes[nG].neighbors) {
        int cur = nb, prev = nG, len = 1;
        bool okChain = (locG.nodes[cur].atomicNumber == 6);
        while (okChain) {
            int nextC = -1, nextCnt = 0;
            for (size_t k = 0; k < locG.nodes[cur].neighbors.size(); ++k) {
                const int v = locG.nodes[cur].neighbors[k];
                if (v == prev) continue;
                nextCnt++;
                if (locG.nodes[v].atomicNumber == 6 && locG.nodes[cur].bondOrders[k] == 1) nextC = v;
                else okChain = false;
            }
            if (!okChain || nextCnt > 1) { okChain = false; break; }
            if (nextCnt == 0) break;
            len++; prev = cur; cur = nextC;
        }
        if (okChain && len > bestSimpleLen && len <= 20) { bestSimpleLen = len; bestParentNb = nb; }
    }
    if (bestParentNb == -1 || bestSimpleLen < 1) return QString();

    std::vector<QString> remNames;
    for (int nb : locG.nodes[nG].neighbors) {
        if (nb == bestParentNb) continue;
        const QString rn = iupacNameSimpleBranch(locG, nb, nG, locRings, {nG}, mol);
        if (rn.isEmpty()) return QString();
        remNames.push_back(rn);
    }
    std::map<QString, int> cnts;
    for (const QString &rn : remNames) cnts[rn]++;
    std::vector<std::pair<QString, int>> items(cnts.begin(), cnts.end());
    std::sort(items.begin(), items.end(), [](const auto &a, const auto &b) {
        return alphabetizationKey(a.first).toLower() < alphabetizationKey(b.first).toLower();
    });
    QStringList nParts;
    for (const auto &it : items) {
        const QString w = wrapComplexTokenForInsertion(it.first);
        const int c = it.second;
        const QString locP = (c == 3) ? QStringLiteral("N,N,N-") : (c == 2 ? QStringLiteral("N,N-") : QStringLiteral("N-"));
        QString multP;
        const bool br = w.startsWith('(') || w.startsWith('[') || w.startsWith('{');
        if (c == 2) multP = br ? QStringLiteral("bis") : QStringLiteral("di");
        else if (c == 3) multP = br ? QStringLiteral("tris") : QStringLiteral("tri");
        nParts << (locP + multP + w);
    }
    const QString pStem = (bestSimpleLen == 1) ? QStringLiteral("methanaminium")
                        : (bestSimpleLen == 2 ? QStringLiteral("ethanaminium")
                                              : (chainRoot(bestSimpleLen) + QStringLiteral("an-1-aminium")));
    const QString outNm = nParts.join('-') + pStem;
    return hasBalancedDelimiters(outNm) ? outNm : QString();
}

} // namespace

bool tryNameProtonatedAmineCation(int mol, IupacResult &outRes) {
    int chargedAtomCount = 0, chargedNitrogenAtom = -1;
    bool hasRadical = false, hasIsotope = false;
    const int it = indigoIterateAtoms(mol);
    if (it >= 0) {
        int ah = 0;
        while ((ah = indigoNext(it)) != 0) {
            int rad = 0;
            if (indigoGetRadicalElectrons(ah, &rad) == 1 && rad > 0) hasRadical = true;
            if (indigoIsotope(ah) > 0) hasIsotope = true;
            int chg = 0;
            indigoGetCharge(ah, &chg);
            if (chg != 0 && !isExemptDipolarChargeAtom(ah)) {
                chargedAtomCount++;
                if (indigoAtomicNumber(ah) == 7 && chg == 1 && chargedNitrogenAtom == -1) {
                    chargedNitrogenAtom = ah;
                    continue;
                }
            }
            indigoFree(ah);
        }
        indigoFree(it);
    }
    if (chargedAtomCount != 1 || chargedNitrogenAtom == -1 || hasRadical || hasIsotope) {
        if (chargedNitrogenAtom != -1) indigoFree(chargedNitrogenAtom);
        return false;
    }

    int totalValence = indigoCountImplicitHydrogens(chargedNitrogenAtom);
    int hCount = totalValence;
    const int neiIt = indigoIterateNeighbors(chargedNitrogenAtom);
    bool isProtAmine = false;
    if (neiIt >= 0) {
        int nei = 0;
        while ((nei = indigoNext(neiIt)) != 0) {
            if (indigoAtomicNumber(nei) == 1) hCount++;
            const int bh = indigoBond(nei);
            if (bh >= 0) { totalValence += indigoBondOrder(bh); indigoFree(bh); }
            indigoFree(nei);
        }
        indigoFree(neiIt);
        isProtAmine = (totalValence == 4 && hCount >= 1);
    }
    if (!isProtAmine) { indigoFree(chargedNitrogenAtom); return false; }

    const int nOrigIdxAm = indigoIndex(chargedNitrogenAtom);
    indigoFree(chargedNitrogenAtom);
    const int cloned = indigoClone(mol);
    if (cloned < 0) {
        outRes = {false, QString(), QStringLiteral("Failed to clone molecule for ammonium cation naming.")};
        return true;
    }
    const std::map<int, int> srcToClAm = mapSourceToCloneIndices(mol, cloned);
    const auto nMapIt = srcToClAm.find(nOrigIdxAm);
    const int targetNitrogen = (nMapIt != srcToClAm.end()) ? indigoGetAtom(cloned, nMapIt->second) : -1;
    if (targetNitrogen < 0) {
        indigoFree(cloned);
        outRes = {false, QString(), QStringLiteral("Failed to find charged nitrogen in cloned molecule for ammonium cation.")};
        return true;
    }
    indigoSetCharge(targetNitrogen, 0);
    indigoFree(targetNitrogen);
    indigoAromatize(cloned);
    const IupacResult neutralRes = IupacNamer::generateName(cloned);
    indigoFree(cloned);
    if (!neutralRes.success) {
        outRes = {false, QString(), QStringLiteral("Cannot name the neutral amine for ammonium cation: ") + neutralRes.error};
        return true;
    }
    QString mainNm = neutralRes.name;
    if ((mainNm.endsWith(QLatin1String("amine")) || mainNm.endsWith(QLatin1String("aniline"))) &&
        !mainNm.contains(QLatin1String("diamine")) && !mainNm.contains(QLatin1String("triamine")) &&
        !mainNm.contains(QLatin1String("tetramine"))) {
        mainNm.chop(1);
        outRes = {true, mainNm + QStringLiteral("ium"), QString()};
    } else {
        outRes = {false, QString(), QStringLiteral("Charged atoms are not supported")};
    }
    return true;
}

bool tryNameMonoQuaternaryAmmonium(int mol, IupacResult &outRes) {
    int chargedAtomCountQ = 0, chargedNitrogenAtomQ = -1;
    bool hasRadicalQ = false, hasIsotopeQ = false;
    const int atomIterQ = indigoIterateAtoms(mol);
    if (atomIterQ >= 0) {
        int ah = 0;
        while ((ah = indigoNext(atomIterQ)) != 0) {
            int rad = 0;
            if (indigoGetRadicalElectrons(ah, &rad) == 1 && rad > 0) hasRadicalQ = true;
            if (indigoIsotope(ah) > 0) hasIsotopeQ = true;
            int chg = 0;
            indigoGetCharge(ah, &chg);
            if (chg != 0 && !isExemptDipolarChargeAtom(ah)) {
                chargedAtomCountQ++;
                if (indigoAtomicNumber(ah) == 7 && chg == 1 && chargedNitrogenAtomQ == -1) {
                    chargedNitrogenAtomQ = ah;
                    continue;
                }
            }
            indigoFree(ah);
        }
        indigoFree(atomIterQ);
    }
    if (chargedAtomCountQ != 1 || chargedNitrogenAtomQ == -1 || hasRadicalQ || hasIsotopeQ) {
        if (chargedNitrogenAtomQ != -1) indigoFree(chargedNitrogenAtomQ);
        return false;
    }

    std::vector<int> carbonNeighbors;
    int totalValence = indigoCountImplicitHydrogens(chargedNitrogenAtomQ);
    const int hCount = totalValence;
    const int neiIter = indigoIterateNeighbors(chargedNitrogenAtomQ);
    if (neiIter >= 0) {
        int nei = 0;
        while ((nei = indigoNext(neiIter)) != 0) {
            const int nZ = indigoAtomicNumber(nei);
            const int bh = indigoBond(nei);
            const int ord = bh >= 0 ? indigoBondOrder(bh) : 0;
            if (bh >= 0) indigoFree(bh);
            totalValence += ord;
            if (nZ == 1) indigoFree(nei);
            else if (nZ == 6 && ord == 1) carbonNeighbors.push_back(nei);
            else {
                for (int cn : carbonNeighbors) indigoFree(cn);
                carbonNeighbors.clear();
                indigoFree(nei);
            }
        }
        indigoFree(neiIter);
    }
    auto releaseAll = [&]() {
        for (int cn : carbonNeighbors) indigoFree(cn);
        indigoFree(chargedNitrogenAtomQ);
    };
    if (carbonNeighbors.size() != 4 || hCount != 0 || totalValence != 4) { releaseAll(); return false; }

    const int chargedNitrogenIdx = indigoIndex(chargedNitrogenAtomQ);
    std::vector<int> chainLengths;
    for (int cn : carbonNeighbors) chainLengths.push_back(traceAlkylLength(cn, chargedNitrogenIdx));

    bool allSame = (chainLengths[0] != -1);
    for (size_t i = 1; i < chainLengths.size() && allSame; ++i) {
        if (chainLengths[i] != chainLengths[0]) allSame = false;
    }
    if (!allSame) {
        std::map<int, int> lengthCounts;
        for (int len : chainLengths) if (len != -1) lengthCounts[len]++;
        int commonLen3 = -1;
        for (const auto &lc : lengthCounts) if (lc.second == 3) commonLen3 = lc.first;
        if (commonLen3 >= 1 && commonLen3 <= 4) {
            int remIdx = -1, diffCnt = 0;
            for (size_t i = 0; i < chainLengths.size(); ++i) {
                if (chainLengths[i] != commonLen3) diffCnt++;
                else if (remIdx < 0) remIdx = static_cast<int>(i);
            }
            if (diffCnt == 1 && remIdx >= 0) {
                const IupacResult tRes = nameTertiaryCloneRemovingBranch(mol, carbonNeighbors[remIdx], chargedNitrogenIdx, commonLen3);
                if (tRes.success) {
                    const QString cat = tryRewriteTrioQuatName(tRes.name, alkylPrefixForLen(commonLen3));
                    if (!cat.isEmpty()) { releaseAll(); outRes = {true, cat, QString()}; return true; }
                }
            }
        }
        int commonLen2 = -1;
        for (const auto &lc : lengthCounts) if (lc.second == 2) commonLen2 = lc.first;
        if (commonLen2 >= 1 && commonLen2 <= 4) {
            int remIdx2 = -1, cnt2 = 0;
            for (size_t i = 0; i < chainLengths.size(); ++i) {
                if (chainLengths[i] == commonLen2) { if (remIdx2 < 0) remIdx2 = static_cast<int>(i); cnt2++; }
            }
            if (cnt2 == 2 && remIdx2 >= 0) {
                const IupacResult tRes2 = nameTertiaryCloneRemovingBranch(mol, carbonNeighbors[remIdx2], chargedNitrogenIdx, commonLen2);
                if (tRes2.success) {
                    const QString cat2 = rewriteQuaternaryLength2Result(tRes2.name, alkylPrefixForLen(commonLen2));
                    if (!cat2.isEmpty()) { releaseAll(); outRes = {true, cat2, QString()}; return true; }
                }
            }
        }
        const int commonLen1 = (lengthCounts.count(1) && lengthCounts[1] == 1) ? 1
                             : ((lengthCounts.count(2) && lengthCounts[2] == 1) ? 2 : -1);
        if (commonLen1 >= 1 && commonLen1 <= 2) {
            int remIdx1 = -1;
            for (size_t i = 0; i < chainLengths.size(); ++i) {
                if (chainLengths[i] == commonLen1) { remIdx1 = static_cast<int>(i); break; }
            }
            if (remIdx1 >= 0) {
                const IupacResult tRes1 = nameTertiaryCloneRemovingBranch(mol, carbonNeighbors[remIdx1], chargedNitrogenIdx, commonLen1);
                if (tRes1.success) {
                    const QString cat1 = rewriteQuaternaryLength1Result(tRes1.name, alkylPrefixForLen(commonLen1));
                    if (!cat1.isEmpty()) { releaseAll(); outRes = {true, cat1, QString()}; return true; }
                }
            }
        }
        const QString genOut = tryGeneralAcyclicQuat(mol, chargedNitrogenIdx);
        if (!genOut.isEmpty()) { releaseAll(); outRes = {true, genOut, QString()}; return true; }
        releaseAll();
        return false;
    }

    const int commonLen = chainLengths[0];
    releaseAll();
    const QString subPref = alkylPrefixForLen(commonLen);
    if (subPref.isEmpty()) {
        outRes = {false, QString(), QStringLiteral("Charged atoms are not supported")};
        return true;
    }
    const QString pAminium = (commonLen == 1) ? QStringLiteral("methanaminium")
                           : (commonLen == 2 ? QStringLiteral("ethanaminium")
                                             : (subPref.left(subPref.length() - 2) + QStringLiteral("an-1-aminium")));
    outRes = {true, QStringLiteral("N,N,N-tri") + subPref + pAminium, QString()};
    return true;
}
