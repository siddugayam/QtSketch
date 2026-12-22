#include "IupacChargedNamer.h"
#include "NameAssembly.h"
#include "indigo.h"
#include <QRegularExpression>
#include <QStringList>
#include <algorithm>
#include <cctype>
#include <climits>
#include <cmath>
#include <cstring>
#include <functional>
#include <map>
#include <queue>
#include <set>
#include <string>
#include <utility>
#include <vector>

static std::vector<LocantDepthOccurrence> extractHalogenTokensWithDepth(const QString &nm, const QString &word) {
    std::vector<LocantDepthOccurrence> out;
    std::vector<int> depthAt(nm.length() + 1, 0);
    int d = 0;
    for (int i = 0; i < nm.length(); ++i) {
        depthAt[i] = d;
        if (nm[i] == '(' || nm[i] == '[' || nm[i] == '{') d++;
        else if (nm[i] == ')' || nm[i] == ']' || nm[i] == '}') d = std::max(0, d - 1);
    }
    const QRegularExpression reTok(
        QStringLiteral("(?:^|(?<=[-\\(\\[\\{\\s]))(\\d+[a-z]?(?:,\\d+[a-z]?)*)-(?:(?:di|tri|tetra|penta|hexa|hepta|octa))?") +
        QRegularExpression::escape(word) +
        QStringLiteral("(?!carbonyl|sulfonyl|phosphoryl)"));
    auto it = reTok.globalMatch(nm);
    while (it.hasNext()) {
        auto m = it.next();
        const int sp = m.capturedStart(1);
        const int dp = (sp >= 0 && sp < static_cast<int>(depthAt.size())) ? depthAt[sp] : 0;
        const QStringList locs = m.captured(1).split(',');
        for (const QString &l : locs) {
            out.push_back({l, dp, static_cast<int>(m.capturedStart()), static_cast<int>(m.capturedEnd())});
        }
    }
    return out;
}

static bool stripSingleSubstituentAtLocantDepth(const QString &nm,
                                               const QString &locant,
                                               int targetDepth,
                                               const QString &word,
                                               QString &outStripped,
                                               int *outGroupSize = nullptr) {
    std::vector<int> depthAt(nm.length() + 1, 0);
    int d = 0;
    for (int i = 0; i < nm.length(); ++i) {
        depthAt[i] = d;
        if (nm[i] == '(' || nm[i] == '[' || nm[i] == '{') d++;
        else if (nm[i] == ')' || nm[i] == ']' || nm[i] == '}') d = std::max(0, d - 1);
    }
    const QRegularExpression reTok(
        QStringLiteral("(?:^|(?<=[-\\(\\[\\{\\s]))(\\d+[a-z]?(?:,\\d+[a-z]?)*)-((?:di|tri|tetra|penta|hexa|hepta|octa)?)") +
        QRegularExpression::escape(word) +
        QStringLiteral("(?!carbonyl|sulfonyl|phosphoryl)"));
    struct Hit { int start; int end; QStringList locs; QString mult; };
    std::vector<Hit> hits;
    auto it = reTok.globalMatch(nm);
    while (it.hasNext()) {
        auto m = it.next();
        const int ls = m.capturedStart(1);
        const int dp = (ls >= 0 && ls < static_cast<int>(depthAt.size())) ? depthAt[ls] : 0;
        if (dp != targetDepth) continue;
        const QStringList locs = m.captured(1).split(',');
        if (locs.contains(locant)) {
            hits.push_back({ls, static_cast<int>(m.capturedEnd()), locs, m.captured(2)});
        }
    }
    if (hits.size() != 1) return false;
    const Hit &h = hits[0];
    if (outGroupSize) *outGroupSize = h.locs.size();
    QString work = nm;
    if (h.locs.size() == 1 && h.mult.isEmpty()) {
        if (h.end < work.length() && work[h.end] == '-') {
            work.remove(h.start, h.end - h.start + 1);
        } else {
            work.remove(h.start, h.end - h.start);
            if (h.start > 0 && work[h.start - 1] == '-' &&
                (h.start >= work.length() || !work[h.start].isDigit())) {
                work.remove(h.start - 1, 1);
            }
        }
    } else {
        QStringList remLocs;
        bool removedOne = false;
        for (const QString &l : h.locs) {
            if (!removedOne && l == locant) { removedOne = true; continue; }
            remLocs.append(l);
        }
        if (!removedOne || remLocs.isEmpty()) return false;
        const QString newMult = multPrefixForCount(remLocs.size());
        if (remLocs.size() > 1 && newMult.isEmpty()) return false;
        const QString kept = remLocs.join(',') + "-" + newMult + word;
        work.replace(h.start, h.end - h.start, kept);
    }
    outStripped = work;
    return true;
}

static QString normalizeCipTokensForSkeletonCompare(QString s) {
    static const QRegularExpression reCip(QStringLiteral(
        "\\((?:\\d+[a-z]?'?(?:R|S|E|Z|r|s))(?:,\\d+[a-z]?'?(?:R|S|E|Z|r|s))*\\)"));
    s.replace(reCip, QStringLiteral("(<cip>)"));
    return s;
}

std::vector<LocantDepthOccurrence> extractFluoroTokensWithDepth(const QString &nm) {
    return extractHalogenTokensWithDepth(nm, QStringLiteral("fluoro"));
}

bool findDeprotonatedHydroxyLocant(int neutMol,
                                          int oIdxInMol,
                                          const QString &neutName,
                                          QString &outLocant,
                                          int &outDepth,
                                          QString *outProbeName) {
    auto tryHalogenProbe = [&](const char *elemSym,
                               const QString &word,
                               QString &candLoc,
                               int &candDepth,
                               int &hyGroupSize,
                               QString *saveProbeName) -> bool {
        int probe = indigoClone(neutMol);
        if (probe < 0) return false;
        int oH = indigoGetAtom(probe, oIdxInMol);
        if (oH < 0) { indigoFree(probe); return false; }
        indigoResetAtom(oH, elemSym);
        indigoSetCharge(oH, 0);
        indigoFree(oH);
        indigoAromatize(probe);
        IupacResult probeRes = IupacNamer::generateName(probe);
        indigoFree(probe);
        if (!probeRes.success) return false;
        if (saveProbeName) *saveProbeName = probeRes.name;

        auto baseTok = extractHalogenTokensWithDepth(neutName, word);
        auto probeTok = extractHalogenTokensWithDepth(probeRes.name, word);
        std::map<std::pair<QString, int>, int> baseCounts;
        for (const auto &occ : baseTok) baseCounts[{occ.locant, occ.depth}]++;
        std::vector<std::pair<QString, int>> added;
        for (const auto &occ : probeTok) {
            auto key = std::make_pair(occ.locant, occ.depth);
            if (baseCounts[key] > 0) baseCounts[key]--;
            else added.push_back(key);
        }
        if (added.size() != 1) return false;

        QString sNeut, sProbe;
        if (!stripSingleSubstituentAtLocantDepth(neutName, added[0].first, added[0].second, QStringLiteral("hydroxy"), sNeut, &hyGroupSize)) {
            return false;
        }
        if (!stripSingleSubstituentAtLocantDepth(probeRes.name, added[0].first, added[0].second, word, sProbe)) {
            return false;
        }
        if (normalizeCipTokensForSkeletonCompare(sNeut) != normalizeCipTokensForSkeletonCompare(sProbe)) {
            return false;
        }
        candLoc = added[0].first;
        candDepth = added[0].second;
        return true;
    };

    QString fLoc, iLoc;
    int fDepth = 0, iDepth = 0;
    int fHyGroupSize = 0, iHyGroupSize = 0;
    const bool fOk = tryHalogenProbe("F", QStringLiteral("fluoro"), fLoc, fDepth, fHyGroupSize, outProbeName);
    if (fOk && fHyGroupSize == 1) {
        outLocant = fLoc;
        outDepth = fDepth;
        return true;
    }
    if (tryHalogenProbe("I", QStringLiteral("iodo"), iLoc, iDepth, iHyGroupSize, outProbeName && !fOk ? outProbeName : nullptr)) {
        outLocant = iLoc;
        outDepth = iDepth;
        return true;
    }
    return false;
}


QString replaceHydroxyLocantWithOxido(const QString &neutName,
                                            const QString &locant,
                                            int targetDepth) {
    std::vector<int> depthAt(neutName.length() + 1, 0);
    int d = 0;
    for (int i = 0; i < neutName.length(); ++i) {
        depthAt[i] = d;
        if (neutName[i] == '(' || neutName[i] == '[' || neutName[i] == '{') d++;
        else if (neutName[i] == ')' || neutName[i] == ']' || neutName[i] == '}') d = std::max(0, d - 1);
    }

    static const QRegularExpression reHy(QStringLiteral(
        "(?:^|(?<=[-\\(\\[\\{\\s]))(\\d+[a-z]?(?:,\\d+[a-z]?)*)-((?:di|tri|tetra|penta|hexa|hepta|octa)?)hydroxy"));
    struct Hit { int start; int end; int locStart; QStringList locs; QString mult; };
    std::vector<Hit> hits;
    auto it = reHy.globalMatch(neutName);
    while (it.hasNext()) {
        auto m = it.next();
        const int ls = m.capturedStart(1);
        const int dp = (ls >= 0 && ls < static_cast<int>(depthAt.size())) ? depthAt[ls] : 0;
        if (dp != targetDepth) continue;
        const QStringList locs = m.captured(1).split(',');
        if (locs.contains(locant)) {
            hits.push_back({ls, static_cast<int>(m.capturedEnd()), ls, locs, m.captured(2)});
        }
    }
    if (hits.size() != 1) return QString();

    const Hit &h = hits[0];
    QString work = neutName;
    const bool followedByHyphen = (h.end < work.length() && work[h.end] == '-');
    int insertCursor = -1;

    if (h.locs.size() == 1 && h.mult.isEmpty()) {
        if (!followedByHyphen) {
            // Directly attached to parent stem (e.g. 6-hydroxyxanthen-3-one -> 6-oxidoxanthen-3-one)
            const QString rep = locant + QStringLiteral("-oxido");
            work.replace(h.start, h.end - h.start, rep);
            return hasBalancedDelimiters(work) ? work : QString();
        }
        // Remove "<locant>-hydroxy-" and bubble "<locant>-oxido" rightward among sibling prefixes
        work.remove(h.start, h.end - h.start + 1);
        insertCursor = h.start;
    } else {
        // Multi-hydroxy: remove `locant` from locant list and decrement multiplier
        QStringList remLocs;
        bool removedOne = false;
        for (const QString &l : h.locs) {
            if (!removedOne && l == locant) { removedOne = true; continue; }
            remLocs.append(l);
        }
        if (!removedOne || remLocs.isEmpty()) return QString();
        const QString newMult = multPrefixForCount(remLocs.size());
        if (remLocs.size() > 1 && newMult.isEmpty()) return QString();
        const QString keptHy = remLocs.join(',') + "-" + newMult + "hydroxy";
        work.replace(h.start, h.end - h.start, keptHy);
        insertCursor = h.start + keptHy.length();
        // If `keptHy` is immediately followed by '-' at `insertCursor`, bubble starts after '-'
        if (insertCursor < work.length() && work[insertCursor] == '-') {
            insertCursor++;
        }
    }

    // Bubble rightward at the same bracket depth past detachable substituent prefixes with key < "oxido"
    static const QRegularExpression reNonDetachableStem(QStringLiteral(
        "^(?:(?:mono|di|tri|tetra|penta|hexa|hepta|octa|nona|deca)?(?:hydro|oxa|aza|thia|selena|tellura|phospha|arsa|sila|bora|bi|tri|tetra|penta|hexa))"));
    static const QRegularExpression reSuffixAfterDash(QStringLiteral(
        "^\\d+[a-z]?(?:,\\d+[a-z]?)*-(?:one|dione|trione|tetraone|thione|dithione|ol|diol|triol|thiol|amine|diamine|imine|carboxylic|carbaldehyde|carboxamide|carbonitrile|sulfonic|sulfonamide|oic|oate|ate|ide|ium)(?:\\b|\\(|$)"));
    static const QRegularExpression reLocantStart(QStringLiteral("^(\\d+[a-z]?(?:,\\d+[a-z]?)*|N\\d*(?:,N\\d*)*|[OS])-"));
    while (insertCursor < work.length()) {
        const QString tail = work.mid(insertCursor);
        auto lm = reLocantStart.match(tail);
        if (!lm.hasMatch()) break;
        int pos = insertCursor + lm.capturedLength();
        if (pos >= work.length()) break;

        int tokEnd = -1;
        QString tokBody;
        if (work[pos] == '(' || work[pos] == '[' || work[pos] == '{') {
            int brDepth = 0;
            int j = pos;
            for (; j < work.length(); ++j) {
                QChar c = work[j];
                if (c == '(' || c == '[' || c == '{') brDepth++;
                else if (c == ')' || c == ']' || c == '}') {
                    brDepth--;
                    if (brDepth == 0) { j++; break; }
                }
            }
            if (brDepth != 0 || j >= work.length() || work[j] != '-') break;
            tokBody = work.mid(pos, j - pos);
            tokEnd = j + 1; // include trailing '-'
        } else {
            int dashPos = work.indexOf('-', pos);
            int closePos = -1;
            for (int j = pos; j < work.length(); ++j) {
                QChar c = work[j];
                if (c == ')' || c == ']' || c == '}' || c == ' ') { closePos = j; break; }
                if (c == '-') { dashPos = j; break; }
            }
            if (dashPos < 0 || (closePos >= 0 && closePos < dashPos)) break;
            tokBody = work.mid(pos, dashPos - pos);
            if (reNonDetachableStem.match(tokBody).hasMatch() ||
                reSuffixAfterDash.match(work.mid(dashPos + 1)).hasMatch()) break;
            tokEnd = dashPos + 1; // include trailing '-'
        }

        const QString tokFull = work.mid(insertCursor, tokEnd - 1 - insertCursor);
        const QString tokKey = alphabetizationKey(tokFull).toLower();
        if (tokKey.isEmpty() || tokKey >= QStringLiteral("oxido")) break;
        insertCursor = tokEnd;
    }

    QString oxTok = locant + QStringLiteral("-oxido");
    const bool needLeadDash = (insertCursor > 0 &&
                               work[insertCursor - 1] != '-' &&
                               work[insertCursor - 1] != '(' &&
                               work[insertCursor - 1] != '[' &&
                               work[insertCursor - 1] != '{' &&
                               work[insertCursor - 1] != ' ');
    const bool nextIsPlainAlphaStem = (insertCursor < work.length() && work[insertCursor].isLetter());
    const bool needTrailDash = (!nextIsPlainAlphaStem &&
                                insertCursor < work.length() &&
                                work[insertCursor] != '-' &&
                                work[insertCursor] != ')' &&
                                work[insertCursor] != ']' &&
                                work[insertCursor] != '}' &&
                                work[insertCursor] != ' ');
    if (needLeadDash) oxTok.prepend('-');
    if (needTrailDash) oxTok.append('-');
    work.insert(insertCursor, oxTok);
    return hasBalancedDelimiters(work) ? work : QString();
}


void compactIndigoMol(int &m) {
    int c = indigoClone(m);
    if (c >= 0) {
        indigoFree(m);
        m = c;
    }
}


std::vector<int> collectPostRemovalONegAndNeutralize(int &cl) {
    compactIndigoMol(cl);
    std::vector<int> postONeg;
    int it = indigoIterateAtoms(cl);
    if (it >= 0) {
        int ah = 0;
        while ((ah = indigoNext(it)) != 0) {
            int chg = 0;
            indigoGetCharge(ah, &chg);
            if (chg == -1 && indigoAtomicNumber(ah) == 8 && !isExemptDipolarChargeAtom(ah)) {
                postONeg.push_back(indigoIndex(ah));
                indigoSetCharge(ah, 0);
            }
            indigoFree(ah);
        }
        indigoFree(it);
    }
    return postONeg;
}

QString applyOxyAcidAnionList(int neutMol,
                                       const QString &neutName,
                                       const std::vector<int> &oxyAcidOIndices) {
    if (oxyAcidOIndices.empty()) return neutName;

    static const QRegularExpression reParentAcidSuffix(QStringLiteral(
        "(dioic acid|dicarboxylic acid|disulfonic acid|diphosphonic acid|oic acid|carboxylic acid|sulfonic acid|sulfinic acid|phosphonic acid|dihydrogen phosphate|hydrogen phosphate|phosphoric acid)$"));
    auto extractAcidSuffix = [&](const QString &s) -> QString {
        auto m = reParentAcidSuffix.match(s);
        return m.hasMatch() ? m.captured(1) : QString();
    };
    const QString neutAcidSuffix = extractAcidSuffix(neutName);

    int parentAcidDeprotCount = 0;
    int subSulfoCount = 0;
    int subCarboxyCount = 0;
    std::vector<std::pair<QString, int>> sideHydroxyTargets;

    auto countWord = [](const QString &nm, const QRegularExpression &re) -> int {
        int c = 0;
        auto it = re.globalMatch(nm);
        while (it.hasNext()) { it.next(); c++; }
        return c;
    };
    static const QRegularExpression reSubSulfoTok(QStringLiteral("(?<![a-z])sulfo(?!n|xy|l)"));
    static const QRegularExpression reSubCarboxyTok(QStringLiteral("(?<![a-z])carboxy(?!l|lat)"));
    const int baseSulfoCnt = countWord(neutName, reSubSulfoTok);
    const int baseCarboxyCnt = countWord(neutName, reSubCarboxyTok);

    QString workNm = neutName;
    for (int oIdx : oxyAcidOIndices) {
        QString probeName;
        QString oLoc;
        int oDepth = 0;
        int probe = indigoClone(neutMol);
        if (probe < 0) return QString();
        int oh = indigoGetAtom(probe, oIdx);
        if (oh < 0) { indigoFree(probe); return QString(); }
        indigoResetAtom(oh, "F");
        indigoSetCharge(oh, 0);
        indigoFree(oh);
        indigoAromatize(probe);
        IupacResult pRes = IupacNamer::generateName(probe);
        indigoFree(probe);
        if (!pRes.success) return QString();
        probeName = pRes.name;

        const QString probeSuffix = extractAcidSuffix(probeName);
        if (!neutAcidSuffix.isEmpty() && probeSuffix != neutAcidSuffix) {
            parentAcidDeprotCount++;
            continue;
        }
        if (findDeprotonatedHydroxyLocant(neutMol, oIdx, neutName, oLoc, oDepth)) {
            QString testRep = replaceHydroxyLocantWithOxido(neutName, oLoc, oDepth);
            if (!testRep.isEmpty()) {
                sideHydroxyTargets.emplace_back(oLoc, oDepth);
                continue;
            }
        }
        if (countWord(probeName, reSubSulfoTok) < baseSulfoCnt) {
            subSulfoCount++;
            continue;
        }
        if (countWord(probeName, reSubCarboxyTok) < baseCarboxyCnt) {
            subCarboxyCount++;
            continue;
        }
        return QString();
    }

    if (parentAcidDeprotCount == 0 && subSulfoCount == baseSulfoCnt + 1 &&
        neutAcidSuffix == QLatin1String("sulfonic acid")) {
        parentAcidDeprotCount = 1;
        subSulfoCount--;
    }
    if (parentAcidDeprotCount == 0 && subCarboxyCount == baseCarboxyCnt + 1 &&
        (neutAcidSuffix == QLatin1String("carboxylic acid") || neutAcidSuffix == QLatin1String("oic acid"))) {
        parentAcidDeprotCount = 1;
        subCarboxyCount--;
    }

    for (const auto &ht : sideHydroxyTargets) {
        workNm = replaceHydroxyLocantWithOxido(workNm, ht.first, ht.second);
        if (workNm.isEmpty()) return QString();
    }
    if (subSulfoCount > 0) {
        if (subSulfoCount != countWord(workNm, reSubSulfoTok)) return QString();
        workNm.replace(reSubSulfoTok, QStringLiteral("sulfonato"));
    }
    if (subCarboxyCount > 0) {
        if (subCarboxyCount != countWord(workNm, reSubCarboxyTok)) return QString();
        workNm.replace(reSubCarboxyTok, QStringLiteral("carboxylato"));
    }
    if (parentAcidDeprotCount > 0) {
        if (parentAcidDeprotCount == 1 && workNm.endsWith(QStringLiteral("disulfonic acid"))) {
            static const QRegularExpression reDisulfEnd(QStringLiteral("([a-z0-9,-]+)-(\\d+),(\\d+)-disulfonic acid$"));
            auto dm = reDisulfEnd.match(workNm);
            if (dm.hasMatch()) {
                workNm = QStringLiteral("hydrogen ") + workNm.left(workNm.length() - 15) + QStringLiteral("disulfonate");
            } else {
                workNm = neutralAcidOrAlcoholToAnionName(workNm, parentAcidDeprotCount);
            }
        } else {
            workNm = neutralAcidOrAlcoholToAnionName(workNm, parentAcidDeprotCount);
        }
        if (workNm.isEmpty()) return QString();
    }
    return hasBalancedDelimiters(workNm) ? workNm : QString();
}

QString replaceDeprotonatedAcidHydroxyOxo(const QString &name) {
    QString work = name;
    static const QRegularExpression reHyOxo(QStringLiteral("(?<![a-z0-9])(\\d+)-hydroxy-"));
    std::vector<std::tuple<int, int, QString>> matches;
    auto it = reHyOxo.globalMatch(work);
    while (it.hasNext()) {
        auto m = it.next();
        matches.emplace_back(static_cast<int>(m.capturedStart()),
                             static_cast<int>(m.capturedEnd()),
                             m.captured(1));
    }
    for (int idx = static_cast<int>(matches.size()) - 1; idx >= 0; --idx) {
        const int startPos = std::get<0>(matches[idx]);
        const int endPos = std::get<1>(matches[idx]);
        const QString &loc = std::get<2>(matches[idx]);
        const QString targetOxo = loc + QStringLiteral("-oxo");
        int rel = 0;
        bool foundOxo = false;
        for (int p = endPos; p < work.length(); ++p) {
            const QChar ch = work[p];
            if (ch == '(' || ch == '[' || ch == '{') {
                rel++;
                continue;
            }
            if (ch == ')' || ch == ']' || ch == '}') {
                rel--;
                if (rel < 0) break;
                continue;
            }
            if (ch.isSpace()) break;
            if (rel == 0 && (p == endPos || work[p - 1] == '-') &&
                work.mid(p, targetOxo.length()) == targetOxo) {
                foundOxo = true;
                break;
            }
        }
        if (foundOxo) {
            const int hyOff = endPos - 8; // length of "hydroxy-"
            if (hyOff >= startPos && work.mid(hyOff, 7) == QLatin1String("hydroxy")) {
                work.replace(hyOff, 7, QStringLiteral("oxido"));
            }
        }
    }
    return hasBalancedDelimiters(work) ? work : name;
}


QString neutralAcidOrAlcoholToAnionName(QString mainNm, int anionCount) {
    if (mainNm.endsWith("dioic acid")) {
        mainNm.chop(10);
        QString res = mainNm + "dioate";
        if (anionCount == 1 && !res.startsWith("hydrogen ")) res = "hydrogen " + res;
        return res;
    } else if (mainNm.endsWith("oic acid")) {
        mainNm.chop(8);
        return mainNm + "oate";
    } else if (mainNm.endsWith("dicarboxylic acid")) {
        mainNm.chop(17);
        QString res = mainNm + "dicarboxylate";
        if (anionCount == 1 && !res.startsWith("hydrogen ")) res = "hydrogen " + res;
        return res;
    } else if (mainNm.endsWith("carboxylic acid")) {
        mainNm.chop(15);
        return mainNm + "carboxylate";
    } else if (mainNm.endsWith("disulfonic acid")) {
        mainNm.chop(15);
        QString res = mainNm + "disulfonate";
        if (anionCount == 1 && !res.startsWith("hydrogen ")) res = "hydrogen " + res;
        return res;
    } else if (mainNm.endsWith("sulfonic acid")) {
        mainNm.chop(13);
        return mainNm + "sulfonate";
    } else if (anionCount == 2 && mainNm.endsWith("sulfinic acid") && mainNm.count("sulfino") == 1) {
        mainNm.replace(QStringLiteral("sulfino"), QStringLiteral("sulfinato"));
        mainNm.chop(13);
        return mainNm + "sulfinate";
    } else if (mainNm.endsWith("sulfinic acid")) {
        mainNm.chop(13);
        return mainNm + "sulfinate";
    } else if (mainNm.endsWith("dihydrogen phosphate")) {
        mainNm.chop(20);
        return mainNm + ((anionCount >= 2) ? QStringLiteral("phosphate") : QStringLiteral("hydrogen phosphate"));
    } else if (mainNm.endsWith("hydrogen phosphate")) {
        mainNm.chop(18);
        return mainNm + QStringLiteral("phosphate");
    } else if (mainNm.endsWith("hydrogen sulfate")) {
        mainNm.chop(16);
        return mainNm + QStringLiteral("sulfate");
    } else if (mainNm == "carbonic acid") {
        return (anionCount >= 2) ? QStringLiteral("carbonate") : QStringLiteral("hydrogen carbonate");
    } else if (mainNm == "phosphonoformic acid" && anionCount == 3) {
        return QStringLiteral("phosphonatoformate");
    } else if (mainNm.endsWith("diphosphonic acid")) {
        mainNm.chop(17);
        if (anionCount == 1) return QStringLiteral("trihydrogen ") + mainNm + QStringLiteral("diphosphonate");
        if (anionCount == 2) return QStringLiteral("dihydrogen ") + mainNm + QStringLiteral("diphosphonate");
        if (anionCount == 3) return QStringLiteral("hydrogen ") + mainNm + QStringLiteral("diphosphonate");
        return mainNm + QStringLiteral("diphosphonate");
    } else if (mainNm.endsWith("phosphonic acid")) {
        mainNm.chop(15);
        return mainNm + ((anionCount >= 2) ? QStringLiteral("phosphonate") : QStringLiteral("hydrogen phosphonate"));
    } else if (mainNm == "methanol") {
        return QStringLiteral("methoxide");
    } else if (mainNm == "ethanol") {
        return QStringLiteral("ethoxide");
    } else if (mainNm == "propan-1-ol") {
        return QStringLiteral("propoxide");
    } else if (mainNm == "butan-1-ol") {
        return QStringLiteral("butoxide");
    } else if (mainNm == "phenol") {
        return QStringLiteral("phenoxide");
    } else if (mainNm.endsWith("ol") && !mainNm.contains("diol") && !mainNm.contains("triol") && !mainNm.contains("tetraol")) {
        mainNm.chop(2);
        return mainNm + "olate";
    } else if (anionCount == 2 && mainNm.count("phosphonooxy") == 1 && !mainNm.contains("phosphonooxyphenyl")) {
        mainNm.replace("phosphonooxy", "phosphonatooxy");
        return mainNm;
    } else if (anionCount == 1 && mainNm.count("phosphonooxy") == 1 && !mainNm.contains("phosphonooxyphenyl")) {
        mainNm.replace("phosphonooxy", "[hydroxy(oxido)phosphoryl]oxy");
        return mainNm;
    }
    if (mainNm.contains("phosphoryl")) {
        std::vector<int> hyStartPositions;
        for (int i = 0; i < mainNm.length(); ++i) {
            if (mainNm[i] == '(' && mainNm.mid(i + 1, 7) == QLatin1String("hydroxy")) {
                if (i + 8 < mainNm.length()) {
                    if (mainNm[i + 8] == ')' && mainNm.mid(i + 9, 10) == QLatin1String("phosphoryl")) {
                        hyStartPositions.push_back(i + 1);
                    } else if (mainNm[i + 8] == '(') {
                        int depth = 0;
                        int j = i + 8;
                        for (; j < mainNm.length(); ++j) {
                            if (mainNm[j] == '(') depth++;
                            else if (mainNm[j] == ')') {
                                depth--;
                                if (depth == 0) { j++; break; }
                            }
                        }
                        if (depth == 0 && mainNm.mid(j, 10) == QLatin1String("phosphoryl")) {
                            hyStartPositions.push_back(i + 1);
                        }
                    }
                }
            }
        }
        if (static_cast<int>(hyStartPositions.size()) == anionCount && anionCount >= 1) {
            for (int k = static_cast<int>(hyStartPositions.size()) - 1; k >= 0; --k) {
                mainNm.replace(hyStartPositions[k], 7, QStringLiteral("oxido"));
            }
            return mainNm;
        }
    }
    if (anionCount == 4 && mainNm.count("diphosphonooxy") == 1) {
        mainNm.replace("diphosphonooxy", "bis(phosphonatooxy)");
        return mainNm;
    }
    if (anionCount == 1 && !mainNm.endsWith("acid")) {
        static const QRegularExpression reSubSulfo(QStringLiteral("(?<![a-z])sulfo(?!n|xy|l)"));
        auto sIt = reSubSulfo.globalMatch(mainNm);
        if (sIt.hasNext()) {
            auto sm = sIt.next();
            if (!sIt.hasNext()) {
                mainNm.replace(sm.capturedStart(), sm.capturedLength(), QStringLiteral("sulfonato"));
                return mainNm;
            }
        }
        static const QRegularExpression reSubCarboxy(QStringLiteral("(?<![a-z])carboxy(?!l|lat)"));
        auto cIt = reSubCarboxy.globalMatch(mainNm);
        if (cIt.hasNext()) {
            auto cm = cIt.next();
            if (!cIt.hasNext() && !mainNm.contains("acid")) {
                mainNm.replace(cm.capturedStart(), cm.capturedLength(), QStringLiteral("carboxylato"));
                return mainNm;
            }
        }
    }
    if ((anionCount == 1 || (anionCount == 2 && (mainNm.contains("di(") || mainNm.contains("bis("))))
               && mainNm.count("sulfooxy") == 1 && !mainNm.contains("disulfooxy") && !mainNm.contains("trisulfooxy")) {
        mainNm.replace("sulfooxy", "sulfonatooxy");
        return mainNm;
    } else if (anionCount == 4 && (mainNm.contains("bis(") || mainNm.contains("bis[") || mainNm.contains("bis{"))) {
        for (const QChar closeCh : {QChar(')'), QChar(']'), QChar('}')}) {
            const QString target = QString("disulfonic acid") + closeCh;
            if (mainNm.endsWith(target)) {
                mainNm.chop(target.length());
                return mainNm + "disulfonate" + closeCh;
            }
        }
    } else if (anionCount == 2 && (mainNm.contains("bis(") || mainNm.contains("bis[") || mainNm.contains("bis{") || mainNm.contains("di("))) {
        if (mainNm.endsWith("carboxylic acid)")) {
            mainNm.chop(16);
            return mainNm + "carboxylate)";
        } else if (mainNm.endsWith("sulfonic acid)")) {
            mainNm.chop(14);
            return mainNm + "sulfonate)";
        } else if (mainNm.endsWith("sulfinic acid)") || mainNm.endsWith("sulfinic acid]") || mainNm.endsWith("sulfinic acid}")) {
            QChar closeCh = mainNm.back();
            mainNm.chop(14);
            return mainNm + "sulfinate" + closeCh;
        } else if (mainNm.endsWith("oic acid)") && !mainNm.endsWith("dioic acid)")) {
            mainNm.chop(9);
            return mainNm + "oate)";
        } else if (mainNm.endsWith("phenol)")) {
            mainNm.chop(7);
            return mainNm + "phenolate)";
        }
    }
    return QString();
}




bool isOxyAcidAnionOxygen(int oNegHandle) {
    int neiIter = indigoIterateNeighbors(oNegHandle);
    if (neiIter < 0) return false;
    int nei = 0;
    int neiCount = 0;
    int centralAtom = -1;
    int centralZ = 0;
    while ((nei = indigoNext(neiIter)) != 0) {
        neiCount++;
        int nZ = indigoAtomicNumber(nei);
        int bondHandle = indigoBond(nei);
        int order = bondHandle >= 0 ? indigoBondOrder(bondHandle) : 0;
        if (bondHandle >= 0) indigoFree(bondHandle);
        if ((nZ == 6 || nZ == 15 || nZ == 16) && order == 1 && centralAtom == -1) {
            centralAtom = nei;
            centralZ = nZ;
            continue;
        }
        indigoFree(nei);
    }
    indigoFree(neiIter);
    bool valid = false;
    if (neiCount == 1 && centralAtom != -1) {
        bool hasDoubleO = false;
        bool hasOrganicLink = (centralZ == 6);
        int cNeiIter = indigoIterateNeighbors(centralAtom);
        if (cNeiIter >= 0) {
            int cNei = 0;
            while ((cNei = indigoNext(cNeiIter)) != 0) {
                int cZ = indigoAtomicNumber(cNei);
                int bH = indigoBond(cNei);
                int cOrder = bH >= 0 ? indigoBondOrder(bH) : 0;
                if (bH >= 0) indigoFree(bH);
                if (cZ == 8 && cOrder == 2) {
                    hasDoubleO = true;
                } else if (centralZ != 6 && cOrder == 1) {
                    if (cZ == 6) {
                        hasOrganicLink = true;
                    } else if (cZ == 8) {
                        int oSubIter = indigoIterateNeighbors(cNei);
                        if (oSubIter >= 0) {
                            int oSub = 0;
                            while ((oSub = indigoNext(oSubIter)) != 0) {
                                int oSubZ = indigoAtomicNumber(oSub);
                                if (oSubZ != 1 && oSubZ != 8) hasOrganicLink = true;
                                indigoFree(oSub);
                            }
                            indigoFree(oSubIter);
                        }
                    }
                }
                indigoFree(cNei);
            }
            indigoFree(cNeiIter);
        }
        valid = hasDoubleO && hasOrganicLink;
    }
    if (centralAtom != -1) indigoFree(centralAtom);
    return valid;
}

static QString replaceSingleQuatSubstituent(const QString &baseName,
                                            const QString &target,
                                            const QString &rawRep,
                                            const QString &wrappedRep = QString())
{
    if (baseName.count(target) != 1) return QString();
    const int at = baseName.indexOf(target);
    const QString before = baseName.left(at);
    static const QRegularExpression reMultiBefore(R"((?:di|tri|tetra|bis|tris|tetrakis)[(\[]?$)");
    static const QRegularExpression reLead(R"((?:^|[-(\[\s])(?:\d+-|\([0-9,a-zA-Z']+\)-)$|^$|[(\[\s]$)");
    if (reMultiBefore.match(before).hasMatch() || !reLead.match(before).hasMatch()) {
        return QString();
    }
    QString out = baseName;
    if (!wrappedRep.isEmpty()) {
        const bool alreadyParen = (at > 0 && baseName[at - 1] == '(' &&
                                   at + target.length() < baseName.length() &&
                                   baseName[at + target.length()] == ')');
        if (alreadyParen) {
            out.replace(at - 1, target.length() + 2, wrappedRep);
        } else {
            out.replace(at, target.length(), wrappedRep);
        }
    } else {
        out.replace(at, target.length(), rawRep);
    }
    return out;
}

static bool hasKnownSubstituentQuatToken(const QString &baseName)
{
    static const char *const kTokens[] = {
        "1-methylpiperidin-", "1-methylpyrrolidin-", "4-methylpiperazin-",
        "8-methyl8-azabicyclo[3.2.1]octan-", "8-methyl-8-azabicyclo[3.2.1]octan-",
        "diethylamino", "ethyl(methyl)amino", "bis(1-methylethyl)amino", "dimethylamino"
    };
    for (const char *tok : kTokens) {
        if (baseName.contains(QLatin1String(tok))) return true;
    }
    return false;
}

bool buildLocalGraphForChargeHandler(int mol,
                                            Graph &outG,
                                            std::map<int, int> &outIndigoToGraph,
                                            std::vector<std::set<int>> &outRings) {
    outG = Graph{};
    outIndigoToGraph.clear();
    outRings.clear();

    std::vector<int> heavyIndices;
    std::map<int, int> expHCounts;
    int aIter = indigoIterateAtoms(mol);
    if (aIter < 0) return false;
    int ah = 0;
    while ((ah = indigoNext(aIter)) != 0) {
        int z = indigoAtomicNumber(ah);
        int idx = indigoIndex(ah);
        if (z == 1) {
            int nIt = indigoIterateNeighbors(ah);
            if (nIt >= 0) {
                int nei = 0;
                while ((nei = indigoNext(nIt)) != 0) {
                    expHCounts[indigoIndex(nei)]++;
                    indigoFree(nei);
                }
                indigoFree(nIt);
            }
        } else {
            heavyIndices.push_back(idx);
        }
        indigoFree(ah);
    }
    indigoFree(aIter);

    for (size_t i = 0; i < heavyIndices.size(); ++i) {
        int idx = heavyIndices[i];
        outIndigoToGraph[idx] = static_cast<int>(i);
        int atomObj = indigoGetAtom(mol, idx);
        int impH = indigoCountImplicitHydrogens(atomObj);
        if (impH < 0) impH = 0;
        GraphNode node;
        node.id = static_cast<int>(i);
        node.indigoIdx = idx;
        node.atomicNumber = indigoAtomicNumber(atomObj);
        node.totalH = impH + expHCounts[idx];
        outG.nodes.push_back(node);
        indigoFree(atomObj);
    }

    int bIter = indigoIterateBonds(mol);
    if (bIter >= 0) {
        int bh = 0;
        while ((bh = indigoNext(bIter)) != 0) {
            int sH = indigoSource(bh);
            int dH = indigoDestination(bh);
            int sIdx = indigoIndex(sH);
            int dIdx = indigoIndex(dH);
            int ord = indigoBondOrder(bh);
            indigoFree(sH);
            indigoFree(dH);
            indigoFree(bh);
            if (outIndigoToGraph.count(sIdx) && outIndigoToGraph.count(dIdx)) {
                int u = outIndigoToGraph[sIdx];
                int v = outIndigoToGraph[dIdx];
                outG.nodes[u].neighbors.push_back(v);
                outG.nodes[u].bondOrders.push_back(ord);
                outG.nodes[v].neighbors.push_back(u);
                outG.nodes[v].bondOrders.push_back(ord);
                outG.bonds.push_back({u, v, ord});
            }
        }
        indigoFree(bIter);
    }

    if (indigoCountSSSR(mol) > 0) {
        int sssrIt = indigoIterateSSSR(mol);
        if (sssrIt >= 0) {
            int subM = 0;
            while ((subM = indigoNext(sssrIt)) != 0) {
                std::set<int> rNodes;
                int rIt = indigoIterateAtoms(subM);
                if (rIt >= 0) {
                    int ra = 0;
                    while ((ra = indigoNext(rIt)) != 0) {
                        int idx = indigoIndex(ra);
                        if (outIndigoToGraph.count(idx)) rNodes.insert(outIndigoToGraph[idx]);
                        indigoFree(ra);
                    }
                    indigoFree(rIt);
                }
                outRings.push_back(rNodes);
                indigoFree(subM);
            }
            indigoFree(sssrIt);
        }
    }
    return !outG.nodes.empty();
}

bool collectBranchForQuatRemoval(const Graph &g,
                                        int startG,
                                        int blockG,
                                        const std::vector<std::set<int>> &rings,
                                        const std::set<int> &forbiddenIndigoIdx,
                                        std::vector<int> &outIndigoIndices,
                                        int &outRingAtoms,
                                        bool &outHitsForbidden) {
    outIndigoIndices.clear();
    outRingAtoms = 0;
    outHitsForbidden = false;
    std::set<int> ringAtomSet;
    for (const auto &r : rings) ringAtomSet.insert(r.begin(), r.end());

    std::set<int> visited;
    std::vector<int> q = {startG};
    visited.insert(startG);
    std::map<int, int> parent;
    parent[startG] = blockG;

    for (size_t qi = 0; qi < q.size(); ++qi) {
        int u = q[qi];
        int origIdx = g.nodes[u].indigoIdx;
        outIndigoIndices.push_back(origIdx);
        if (ringAtomSet.count(u)) outRingAtoms++;
        if (forbiddenIndigoIdx.count(origIdx)) outHitsForbidden = true;
        for (int v : g.nodes[u].neighbors) {
            if (v == blockG) {
                if (u != startG) return false; // Cycles back to N -> not an exocyclic branch
                continue;
            }
            if (!visited.count(v)) {
                visited.insert(v);
                parent[v] = u;
                q.push_back(v);
            }
        }
    }
    return !outIndigoIndices.empty();
}

QString duplicateMethylLocantsInTopLevelSpan(const QString &baseName,
                                                      int spanStart,
                                                      int spanEnd,
                                                      const std::vector<QString> &addLocs) {
    if (spanStart < 0 || spanEnd <= spanStart || spanEnd > baseName.length() || addLocs.empty()) {
        return QString();
    }
    const QString span = baseName.mid(spanStart, spanEnd - spanStart);
    static const QRegularExpression reMeTok(QStringLiteral("^(\\d+(?:,\\d+)*)-(?:di|tri|tetra|penta|hexa|hepta|octa)?methyl$"));
    int i = 0;
    while (i < span.length()) {
        int j = i;
        int depth = 0;
        while (j < span.length() && span[j] != '-' && depth == 0) {
            ++j;
        }
        if (j < span.length() && span[j] == '-') ++j;
        while (j < span.length()) {
            QChar c = span[j];
            if (c == '(' || c == '[' || c == '{') ++depth;
            else if (c == ')' || c == ']' || c == '}') depth = std::max(0, depth - 1);
            else if (c == '-' && depth == 0) break;
            ++j;
        }
        const QString tok = span.mid(i, j - i);
        auto m = reMeTok.match(tok);
        if (m.hasMatch()) {
            QStringList locs = m.captured(1).split(',');
            for (const QString &al : addLocs) {
                if (!locs.contains(al)) return QString();
                locs.append(al);
            }
            std::sort(locs.begin(), locs.end(), [](const QString &a, const QString &b) {
                return a.toInt() < b.toInt();
            });
            const QString mp = (locs.size() > 1) ? multiPrefix(static_cast<int>(locs.size())) : QString();
            if (locs.size() > 1 && mp.isEmpty()) return QString();
            const QString repl = QString("%1-%2methyl").arg(locs.join(','), mp);
            QString out = baseName;
            out.replace(spanStart + i, j - i, repl);
            return out;
        }
        i = (j < span.length() && span[j] == '-') ? (j + 1) : j;
    }
    return QString();
}

QString upgradeNeutralRingToQuatToken(const QString &baseName,
                                             const QString &remName,
                                             int ringBondCount,
                                             bool nIsAttach,
                                             const QString &expectedStem) {
    auto hasOuterWrap = [](const QString &s, QChar openCh, QChar closeCh) -> bool {
        if (s.length() < 2 || s.front() != openCh || s.back() != closeCh) return false;
        int depth = 0;
        for (int i = 0; i < s.length(); ++i) {
            if (s[i] == '(' || s[i] == '[' || s[i] == '{') depth++;
            else if (s[i] == ')' || s[i] == ']' || s[i] == '}') {
                depth--;
                if (depth == 0 && i < s.length() - 1) return false;
            }
        }
        return depth == 0;
    };
    auto wrapForLocant = [&](const QString &s) -> QString {
        if (!s.contains('-') && !s.contains('(') && !s.contains('[') && !s.contains('{') && !s.contains(',')) {
            return s;
        }
        if (hasOuterWrap(s, '(', ')') || hasOuterWrap(s, '[', ']') || hasOuterWrap(s, '{', '}')) return s;
        if (s.contains('[')) return "{" + s + "}";
        if (s.contains('(')) return "[" + s + "]";
        return "(" + s + ")";
    };
    auto precededByMultiplicative = [&](int matchStart) -> bool {
        QString before = baseName.left(matchStart);
        static const QRegularExpression reMult(QStringLiteral("(?:^|[^a-z])(?:di|bis|tri|tris|tetra|tetrakis)[(\\[]?$"));
        return reMult.match(before).hasMatch();
    };
    const QString remToken = wrapForLocant(remName);
    const QString stemPat = expectedStem.isEmpty()
                                ? QStringLiteral("piperidin|pyrrolidin|piperazin|morpholin|azepan")
                                : QRegularExpression::escape(expectedStem);
    const QString fullStemPat = expectedStem.isEmpty()
                                    ? QStringLiteral("piperidine|pyrrolidine|piperazine|morpholine|azepane|piperidin|pyrrolidin|piperazin|morpholin|azepan")
                                    : (QRegularExpression::escape(expectedStem) + "e|" + QRegularExpression::escape(expectedStem));

    // Case 1: Bridged / bicyclic / polycyclic bridgehead aza(bi|tri|tetra|penta|hexa)cyclo[...]<ane|ene...>
    // (ACLIDINIUM, UMECLIDINIUM, DABCO, PRAJMALIUM).
    if (ringBondCount == 3) {
        QRegularExpression re(QStringLiteral(
            "(?<![0-9,])(\\d+(?:,\\d+)*)-((?:di)?aza(?:bi|tri|tetra|penta|hexa)cyclo\\[[^\\]]+\\][^\\s\\)\\]]+?)(e\\b|-\\d+-yl\\b|\\b(?=\\s|$|-\\d))"));
        auto it = re.globalMatch(baseName);
        if (it.hasNext()) {
            auto m = it.next();
            if (!it.hasNext() && !precededByMultiplicative(m.capturedStart())) {
                const QString locList = m.captured(1);
                const QString stem = m.captured(2);
                const QString tail = m.captured(3);
                if (!locList.contains(',') && (tail == "e" || tail.startsWith("-")) && stem.endsWith("an")) {
                    const QString loc = locList;
                    const QString iumTail = (tail == "e") ? QString("-%1-ium").arg(loc)
                                                          : QString("-%1-ium%2").arg(loc, tail);
                    QString repl = QString("%1-%2-%3-%4%5").arg(loc, remToken, locList, stem, iumTail);
                    QString res = baseName;
                    res.replace(m.capturedStart(), m.capturedLength(), repl);
                    return res;
                }
                if (locList == "1,4" && stem.contains("[2.2.2]") && stem.endsWith("an") && (tail == "e" || tail.startsWith("-"))) {
                    const QString loc = QStringLiteral("1");
                    const QString iumTail = (tail == "e") ? QString("-%1-ium").arg(loc)
                                                          : QString("-%1-ium%2").arg(loc, tail);
                    QString repl = QString("%1-%2-%3-%4%5").arg(loc, remToken, locList, stem, iumTail);
                    QString res = baseName;
                    res.replace(m.capturedStart(), m.capturedLength(), repl);
                    return res;
                }
                if (locList.contains(',') && stem.startsWith(QStringLiteral("diaza"))) {
                    const QStringList locs = locList.split(',');
                    if (locs.size() == 2) {
                        // Find span start for top-level parent prefixes (skip any leading stereo descriptor (...)-)
                        int spanStart = 0;
                        int stereoDepth = 0;
                        if (baseName.startsWith('(')) {
                            for (int i = 0; i < baseName.length(); ++i) {
                                if (baseName[i] == '(') stereoDepth++;
                                else if (baseName[i] == ')') {
                                    stereoDepth--;
                                    if (stereoDepth == 0) {
                                        if (i + 1 < baseName.length() && baseName[i + 1] == '-') {
                                            spanStart = i + 2;
                                        }
                                        break;
                                    }
                                }
                            }
                        }
                        int stemPos = m.capturedStart();
                        QString prefRun = baseName.mid(spanStart, stemPos - spanStart);
                        auto hasLocPrefix = [&](const QString &l) {
                            QRegularExpression reL(QString("(?:^|-)%1-(?![a-z]*(?:aza|oxa|thia))").arg(QRegularExpression::escape(l)));
                            return reL.match(prefRun).hasMatch();
                        };
                        const bool h0 = hasLocPrefix(locs[0]);
                        const bool h1 = hasLocPrefix(locs[1]);
                        if (h0 != h1) {
                            const QString azaLoc = h0 ? locs[0] : locs[1];
                            const QString nLoc = h0 ? locs[1] : locs[0];
                            QString work = baseName;
                            QString newStem = stem;
                            newStem.replace(0, 5, QStringLiteral("azonia"));
                            QString rep = QString("%1-aza-%2-%3%4").arg(azaLoc, nLoc, newStem, tail);
                            work.replace(m.capturedStart(), m.capturedLength(), rep);
                            QString out = insertSubstituentSortedInSpan(work, spanStart, stemPos, nLoc + "-" + remToken);
                            if (!out.isEmpty() && hasBalancedDelimiters(out)) return out;
                        }
                    }
                }
            }
        }
        return QString();
    }

    // Case 2: Removed N-methyl left another N-methyl on the same saturated N-ring
    // (METHSCOPOLAMINE, TIOTROPIUM, 1,1-dimethylpiperidin-1-ium).
    if (remName == "methyl") {
        QRegularExpression reMe(QString(
            "(?<![0-9,a-z]-)(?<![0-9,])(\\d+)-methyl(-?)((?:(?:[0-9]+-(?:oxa|aza|thia)-?)+[a-z]+\\[[^\\]]+\\][a-z]+|%1))(?=-?\\d+-yl\\b|$|\\s|\\))").arg(fullStemPat));
        auto it = reMe.globalMatch(baseName);
        if (it.hasNext()) {
            auto m = it.next();
            if (!it.hasNext() && !precededByMultiplicative(m.capturedStart())) {
                const QString loc = m.captured(1);
                QString stem = m.captured(3);
                if (stem.endsWith('e')) stem.chop(1);
                const QString midDash = stem.front().isDigit() ? QStringLiteral("-") : QString();
                QString repl = QString("%1,%1-dimethyl%2%3-%1-ium").arg(loc, midDash, stem);
                QString res = baseName;
                res.replace(m.capturedStart(), m.capturedLength(), repl);
                return res;
            }
        }
    }

    // Case 4 (run before bare -yl Case 3): Non-attachment ring N carried another substituent `otherSub`,
    // add `remName` in alphabetical order (SOFPIRONIUM, FOSNETUPITANT, 1-ethyl-1-methylpiperidin-1-ium).
    {
        QRegularExpression reOther(QString(
            "(?<![0-9,a-z]-)(?<![0-9,])(\\d+)-(\\{(?:[^{}]|\\{[^{}]*\\})*\\}[a-z]*|\\[(?:[^\\[\\]]|\\[[^\\]]*\\])*\\][a-z]*|\\((?:[^()]|\\((?:[^()]|\\([^()]*\\))*\\))*\\)[a-z]*|[a-z]+(?:-[0-9]+-[a-z]+)*-[0-9]+-yl|[a-z]+)(-?)(%1)(e\\b|-\\d+-yl\\b|\\b)").arg(fullStemPat));
        auto it = reOther.globalMatch(baseName);
        auto isValidMonocyclicNLoc = [](const QString &s, const QString &l) {
            if (s == "piperidin" || s == "pyrrolidin" || s == "azepan") return l == "1";
            if (s == "morpholin") return l == "4";
            if (s == "piperazin") return l == "1" || l == "4";
            return true;
        };
        if (it.hasNext()) {
            auto m = it.next();
            if (!it.hasNext() && !precededByMultiplicative(m.capturedStart())) {
                const QString loc = m.captured(1);
                const QString existingSub = m.captured(2);
                QString stem = m.captured(4);
                const QString tail = m.captured(5);
                if (isValidMonocyclicNLoc(stem, loc)) {
                    if (stem.endsWith('e') && tail.isEmpty()) stem.chop(1);
                    const QString existingRaw = (hasOuterWrap(existingSub, '(', ')') || hasOuterWrap(existingSub, '[', ']'))
                                                    ? existingSub.mid(1, existingSub.length() - 2)
                                                    : existingSub;
                    const QString existingTok = wrapForLocant(existingRaw);
                    if (existingRaw == remName) {
                        QString repl = QString("%1,%1-di%2%3-%1-ium%4")
                                           .arg(loc, existingTok, stem, (tail == "e") ? QString() : tail);
                        QString res = baseName;
                        res.replace(m.capturedStart(), m.capturedLength(), repl);
                        return res;
                    }
                    bool remFirst = alphabetizationKey(remName).toLower() < alphabetizationKey(existingRaw).toLower();
                    QString firstSub = remFirst ? remToken : existingTok;
                    QString secondSub = remFirst ? existingTok : remToken;
                    QString repl = QString("%1-%2-%1-%3%4-%1-ium%5")
                                       .arg(loc, firstSub, secondSub, stem, (tail == "e") ? QString() : tail);
                    QString res = baseName;
                    res.replace(m.capturedStart(), m.capturedLength(), repl);
                    return res;
                }
            }
        }
        if (expectedStem.isEmpty() || !baseName.contains(expectedStem)) {
            // Polycyclic skeletal replacement name where <loc>-<existingSub> is cited earlier before
            // intervening substituents / oxa-thia prefixes (e.g. METHYLNALTREXONE: 4-cyclopropylmethyl-...-12-oxa-4-azapentacyclo[...]).
            static const QRegularExpression rePolyAza(QStringLiteral(
                "(?<![0-9,a-z])(\\d+)-aza(?=(?:[a-z0-9,-]+)?(?:bi|tri|tetra|penta|hexa|hepta|octa|nona)cyclo\\[)"));
            auto pIt = rePolyAza.globalMatch(baseName);
            if (pIt.hasNext()) {
                auto pm = pIt.next();
                if (!pIt.hasNext() && !precededByMultiplicative(pm.capturedStart())) {
                    const QString loc = pm.captured(1);
                    int spanStart = 0;
                    if (baseName.startsWith('(')) {
                        int d = 0;
                        for (int i = 0; i < baseName.length(); ++i) {
                            if (baseName[i] == '(') d++;
                            else if (baseName[i] == ')') {
                                d--;
                                if (d == 0) {
                                    if (i + 1 < baseName.length() && baseName[i + 1] == '-') spanStart = i + 2;
                                    break;
                                }
                            }
                        }
                    }
                    // Find start of any skeletal replacement prefix run (e.g. 12-oxa- before 4-aza)
                    int stemPrefStart = pm.capturedStart();
                    static const QRegularExpression reSkelTail(QStringLiteral("(?:\\d+(?:,\\d+)*-(?:oxa|thia|aza|sila)-)+$"));
                    auto skm = reSkelTail.match(baseName.left(stemPrefStart));
                    if (skm.hasMatch() && skm.capturedStart() >= spanStart) {
                        stemPrefStart = skm.capturedStart();
                    }
                    const QString subRun = baseName.mid(spanStart, stemPrefStart - spanStart);
                    QString existingRaw;
                    QRegularExpression reLocSub(QString("(?:^|-)%1-([^\\(\\[\\{\\s-]+)").arg(QRegularExpression::escape(loc)));
                    auto lIt = reLocSub.globalMatch(subRun);
                    while (lIt.hasNext()) {
                        auto lsm = lIt.next();
                        int d = 0;
                        for (int k = 0; k < lsm.capturedStart(); ++k) {
                            if (subRun[k] == '(' || subRun[k] == '[' || subRun[k] == '{') d++;
                            else if (subRun[k] == ')' || subRun[k] == ']' || subRun[k] == '}') d = std::max(0, d - 1);
                        }
                        if (d == 0) {
                            existingRaw = lsm.captured(1);
                            break;
                        }
                    }
                    if (!existingRaw.isEmpty()) {
                        QString work = baseName;
                        work.replace(pm.capturedStart(), pm.capturedLength(), loc + QStringLiteral("-azonia"));
                        if (existingRaw == remName) {
                            const QString oldTok = loc + "-" + existingRaw;
                            const QString newTok = QString("%1,%1-di%2").arg(loc, existingRaw);
                            QString out = insertSubstituentSortedInSpan(work, spanStart, stemPrefStart, newTok, oldTok);
                            if (!out.isEmpty() && hasBalancedDelimiters(out)) return out;
                        } else {
                            QString out = insertSubstituentSortedInSpan(work, spanStart, stemPrefStart, loc + "-" + remToken);
                            if (!out.isEmpty() && hasBalancedDelimiters(out)) return out;
                        }
                    }
                }
            }
        }
    }

    // Case 3: Quaternized ring N carries NO remaining substituent on N because the surviving bond IS
    // the ring's attachment to a parent scaffold (ROCURONIUM, PINAVERIUM, CEFEPIME).
    if (nIsAttach) {
        QRegularExpression reAtt(QString("(?:^|(?<=[\\(\\s\\[\\{\\-\\)]))(%1)-(\\d+)-yl(?=methyl|ethyl|propyl|butyl|pentyl|hexyl|\\)|\\]|\\}|[^a-z0-9]|$)").arg(stemPat));
        auto it = reAtt.globalMatch(baseName);
        if (it.hasNext()) {
            auto m = it.next();
            if (!it.hasNext() && !precededByMultiplicative(m.capturedStart())) {
                const QString stem = m.captured(1);
                const QString loc = m.captured(2);
                const int mStart = m.capturedStart();
                const int mEnd = m.capturedEnd();
                QString inner = QString("%1-%2%3-%1-ium-%1-yl").arg(loc, remToken, stem);
                const bool tightParen = (mStart > 0 && baseName[mStart - 1] == '(' &&
                                         mEnd < baseName.length() && baseName[mEnd] == ')');
                const bool tightBracket = (mStart > 0 && baseName[mStart - 1] == '[' &&
                                           mEnd < baseName.length() && baseName[mEnd] == ']');
                QString res = baseName;
                if (tightParen || tightBracket) {
                    const QString outerL = inner.contains('(') ? QStringLiteral("[") : QString(baseName[mStart - 1]);
                    const QString outerR = inner.contains('(') ? QStringLiteral("]") : QString(baseName[mEnd]);
                    res.replace(mStart - 1, (mEnd - mStart) + 2, outerL + inner + outerR);
                } else if (mStart > 0 && baseName[mStart - 1] == ')') {
                    res.replace(mStart, mEnd - mStart, QStringLiteral("-") + inner);
                } else {
                    const QString wrapL = inner.contains('(') ? QStringLiteral("[") : QStringLiteral("(");
                    const QString wrapR = inner.contains('(') ? QStringLiteral("]") : QStringLiteral(")");
                    res.replace(mStart, mEnd - mStart, wrapL + inner + wrapR);
                    // If the match started right after an opening '(' of a larger substituent like (pyrrolidin-1-ylmethyl),
                    // upgrade that enclosing '(...)' to '[...]' when we introduced '(...)' inside it.
                    if (mStart > 0 && res[mStart - 1] == '(') {
                        int d = 1;
                        int closeAt = -1;
                        for (int k = mStart; k < res.length(); ++k) {
                            if (res[k] == '(') d++;
                            else if (res[k] == ')') {
                                d--;
                                if (d == 0) { closeAt = k; break; }
                            }
                        }
                        if (closeAt != -1) {
                            res[mStart - 1] = '[';
                            res[closeAt] = ']';
                        }
                    }
                }
                if (hasBalancedDelimiters(res)) return res;
            }
        }
    }

    return QString();
}

bool isExemptNitroOrNitrateNitrogen(int atomHandle) {
    int z = indigoAtomicNumber(atomHandle);
    int chg = 0;
    if (indigoGetCharge(atomHandle, &chg) != 1 || z != 7 || chg != 1) return false;
    int neiCount = 0, cCount = 0, oZeroDblCount = 0, oNegSglCount = 0, oSingleBridgedCount = 0;
    int neiIter = indigoIterateNeighbors(atomHandle);
    if (neiIter < 0) return false;
    int nei = 0;
    while ((nei = indigoNext(neiIter)) != 0) {
        neiCount++;
        int nZ = indigoAtomicNumber(nei);
        int nCharge = 0;
        indigoGetCharge(nei, &nCharge);
        int bondHandle = indigoBond(nei);
        int order = bondHandle >= 0 ? indigoBondOrder(bondHandle) : 0;
        if (bondHandle >= 0) indigoFree(bondHandle);

        if (nZ == 6 && nCharge == 0 && order == 1) cCount++;
        else if (nZ == 8 && nCharge == 0 && order == 2) oZeroDblCount++;
        else if (nZ == 8 && nCharge == -1 && order == 1) oNegSglCount++;
        else if (nZ == 8 && nCharge == 0 && order == 1) {
            int oDeg = 0;
            int oIter = indigoIterateNeighbors(nei);
            if (oIter >= 0) {
                int oN = 0;
                while ((oN = indigoNext(oIter)) != 0) {
                    oDeg++;
                    indigoFree(oN);
                }
                indigoFree(oIter);
            }
            if (oDeg >= 2) oSingleBridgedCount++;
        }
        indigoFree(nei);
    }
    indigoFree(neiIter);
    return (neiCount == 3 && (cCount == 1 || oSingleBridgedCount == 1) && oZeroDblCount == 1 && oNegSglCount == 1);
}

bool isExemptAzideNitrogenPos(int atomHandle) {
    int z = indigoAtomicNumber(atomHandle);
    int chg = 0;
    if (indigoGetCharge(atomHandle, &chg) != 1 || z != 7 || chg != 1) return false;
    int aNeiCount = 0, nZeroDblCount = 0, nNegDblCount = 0;
    int aNeiIter = indigoIterateNeighbors(atomHandle);
    if (aNeiIter < 0) return false;
    int aNei = 0;
    while ((aNei = indigoNext(aNeiIter)) != 0) {
        aNeiCount++;
        int nZ = indigoAtomicNumber(aNei);
        int nCharge = 0;
        indigoGetCharge(aNei, &nCharge);
        int bondHandle = indigoBond(aNei);
        int order = bondHandle >= 0 ? indigoBondOrder(bondHandle) : 0;
        if (bondHandle >= 0) indigoFree(bondHandle);

        if (nZ == 7 && nCharge == 0 && order == 2) nZeroDblCount++;
        else if (nZ == 7 && nCharge == -1 && order == 2) nNegDblCount++;
        indigoFree(aNei);
    }
    indigoFree(aNeiIter);
    return (aNeiCount == 2 && nZeroDblCount == 1 && nNegDblCount == 1);
}

bool isExemptDipolarChargeAtom(int atomHandle) {
    int chg = 0;
    if (indigoGetCharge(atomHandle, &chg) != 1 || chg == 0) return false;
    int z = indigoAtomicNumber(atomHandle);
    if (z == 7 && chg == 1) {
        return isExemptNitroOrNitrateNitrogen(atomHandle) || isExemptAzideNitrogenPos(atomHandle);
    }
    if (z == 8 && chg == -1) {
        int neiCount = 0;
        bool validNitroONeg = false;
        int neiIter = indigoIterateNeighbors(atomHandle);
        if (neiIter >= 0) {
            int nei = 0;
            while ((nei = indigoNext(neiIter)) != 0) {
                neiCount++;
                int bondHandle = indigoBond(nei);
                int order = bondHandle >= 0 ? indigoBondOrder(bondHandle) : 0;
                if (bondHandle >= 0) indigoFree(bondHandle);
                validNitroONeg = (neiCount == 1 && order == 1 && isExemptNitroOrNitrateNitrogen(nei));
                indigoFree(nei);
            }
            indigoFree(neiIter);
        }
        return (neiCount == 1 && validNitroONeg);
    }
    if (z == 7 && chg == -1) {
        int neiCount = 0;
        bool validAzideNNeg = false;
        int neiIter = indigoIterateNeighbors(atomHandle);
        if (neiIter >= 0) {
            int nei = 0;
            while ((nei = indigoNext(neiIter)) != 0) {
                neiCount++;
                int bondHandle = indigoBond(nei);
                int order = bondHandle >= 0 ? indigoBondOrder(bondHandle) : 0;
                if (bondHandle >= 0) indigoFree(bondHandle);
                validAzideNNeg = (neiCount == 1 && order == 2 && isExemptAzideNitrogenPos(nei));
                indigoFree(nei);
            }
            indigoFree(neiIter);
        }
        return (neiCount == 1 && validAzideNNeg);
    }
    return false;
}

static bool isMonoAmineOrAnilineSuffix(const QString &baseName)
{
    if (baseName.endsWith(QLatin1String("diamine")) || baseName.endsWith(QLatin1String("triamine"))) {
        return false;
    }
    return baseName.endsWith(QLatin1String("amine")) || baseName.endsWith(QLatin1String("aniline"));
}

QString rewriteQuaternaryLength2Result(const QString &baseName2, const QString &alkylPrefix2)
{
    const QString monoToken2 = QStringLiteral("N-") + alkylPrefix2;
    const QString diToken2 = QStringLiteral("N,N-di") + alkylPrefix2;
    const int monoPos2 = baseName2.indexOf(monoToken2);
    if (monoPos2 != -1 && baseName2.indexOf(diToken2) == -1 && !hasKnownSubstituentQuatToken(baseName2) &&
        isMonoAmineOrAnilineSuffix(baseName2)) {
        QString bumped = baseName2;
        bumped.replace(monoPos2, monoToken2.length(), diToken2);
        bumped.chop(1);
        return bumped + QStringLiteral("ium");
    }
    if (alkylPrefix2 == QLatin1String("methyl")) {
        static const QRegularExpression reExactAminophenol(
            QStringLiteral("^([234])-(?:\\[?ethyl\\(methyl\\)amino\\]?)phenol$"));
        const auto am = reExactAminophenol.match(baseName2);
        if (am.hasMatch()) {
            return QStringLiteral("N-ethyl-%1-hydroxy-N,N-dimethylanilinium").arg(am.captured(1));
        }
    }
    if (alkylPrefix2 == QLatin1String("methyl")) {
        struct Rule { const char *src; const char *raw; const char *wrap; };
        static const Rule kMethylRules[] = {
            {"1-methylpiperidin-", "1,1-dimethylpiperidin-1-ium-", ""},
            {"1-methylpyrrolidin-", "1,1-dimethylpyrrolidin-1-ium-", ""},
            {"8-methyl8-azabicyclo[3.2.1]octan-", "8,8-dimethyl-8-azabicyclo[3.2.1]octan-8-ium-", ""},
            {"8-methyl-8-azabicyclo[3.2.1]octan-", "8,8-dimethyl-8-azabicyclo[3.2.1]octan-8-ium-", ""},
            {"4-methylpiperazin-", "4,4-dimethylpiperazin-4-ium-", ""},
            {"diethylamino", "diethyl(methyl)azaniumyl", "[diethyl(methyl)azaniumyl]"},
            {"ethyl(methyl)amino", "ethyl(dimethyl)azaniumyl", "[ethyl(dimethyl)azaniumyl]"},
            {"bis(1-methylethyl)amino", "bis(1-methylethyl)(methyl)azaniumyl", "[bis(1-methylethyl)(methyl)azaniumyl]"}
        };
        for (const Rule &r : kMethylRules) {
            const QString cand = replaceSingleQuatSubstituent(
                baseName2, QString::fromLatin1(r.src), QString::fromLatin1(r.raw), QString::fromLatin1(r.wrap));
            if (!cand.isEmpty()) return cand;
        }
    } else if (alkylPrefix2 == QLatin1String("ethyl")) {
        QString cand = replaceSingleQuatSubstituent(
            baseName2, QStringLiteral("ethyl(methyl)amino"),
            QStringLiteral("diethyl(methyl)azaniumyl"), QStringLiteral("[diethyl(methyl)azaniumyl]"));
        if (!cand.isEmpty()) return cand;
        cand = replaceSingleQuatSubstituent(
            baseName2, QStringLiteral("diethylamino"),
            QStringLiteral("triethylazaniumyl"), QStringLiteral("(triethylazaniumyl)"));
        if (!cand.isEmpty()) return cand;
    }
    return QString();
}

QString rewriteQuaternaryLength1Result(const QString &baseName1, const QString &alkylPrefix1)
{
    if (alkylPrefix1 != QLatin1String("methyl")) return QString();
    struct Rule { const char *src; const char *raw; const char *wrap; };
    static const Rule kRules[] = {
        {"1-azabicyclo[2.2.2]octan-", "1-methyl-1-azabicyclo[2.2.2]octan-1-ium-", ""},
        {"bis(1-methylethyl)amino", "bis(1-methylethyl)(methyl)azaniumyl", "[bis(1-methylethyl)(methyl)azaniumyl]"},
        {"8-(1-methylethyl)8-azabicyclo[3.2.1]octan-", "8-methyl-8-(1-methylethyl)-8-azabicyclo[3.2.1]octan-8-ium-", ""},
        {"8-(1-methylethyl)-8-azabicyclo[3.2.1]octan-", "8-methyl-8-(1-methylethyl)-8-azabicyclo[3.2.1]octan-8-ium-", ""}
    };
    for (const Rule &r : kRules) {
        const QString cand = replaceSingleQuatSubstituent(
            baseName1, QString::fromLatin1(r.src), QString::fromLatin1(r.raw), QString::fromLatin1(r.wrap));
        if (!cand.isEmpty()) return cand;
    }
    return QString();
}

static QString removeAddedFluoroToken(const QString &probeName,
                                      const QString &fLoc,
                                      int fDepth,
                                      int &outRemovedPos) {
    outRemovedPos = -1;
    std::vector<int> depthAt(probeName.length() + 1, 0);
    int d = 0;
    for (int i = 0; i < probeName.length(); ++i) {
        depthAt[i] = d;
        if (probeName[i] == '(' || probeName[i] == '[' || probeName[i] == '{') d++;
        else if (probeName[i] == ')' || probeName[i] == ']' || probeName[i] == '}') d = std::max(0, d - 1);
    }
    static const QRegularExpression reFlTok(QStringLiteral(
        "(?:^|(?<=[-\\(\\[\\{\\s]))(\\d+[a-z]?(?:,\\d+[a-z]?)*)-((?:di|tri|tetra|penta|hexa|hepta|octa)?)fluoro(?!carbonyl|sulfonyl|phosphoryl)"));
    std::vector<std::tuple<int, int, QStringList>> hits;
    auto it = reFlTok.globalMatch(probeName);
    while (it.hasNext()) {
        auto m = it.next();
        const int ls = m.capturedStart(1);
        const int dp = (ls >= 0 && ls < static_cast<int>(depthAt.size())) ? depthAt[ls] : 0;
        if (dp != fDepth) continue;
        const QStringList locs = m.captured(1).split(',');
        if (locs.contains(fLoc)) {
            hits.emplace_back(ls, static_cast<int>(m.capturedEnd()), locs);
        }
    }
    if (hits.empty()) return QString();

    const int startPos = std::get<0>(hits[0]);
    const int endPos = std::get<1>(hits[0]);
    const QStringList &locs = std::get<2>(hits[0]);
    QString work = probeName;

    if (locs.size() == 1) {
        if (endPos < work.length() && work[endPos] == '-') {
            work.remove(startPos, endPos - startPos + 1);
            outRemovedPos = startPos;
        } else if (startPos > 0 && work[startPos - 1] == '-') {
            work.remove(startPos - 1, endPos - startPos + 1);
            outRemovedPos = startPos - 1;
        } else {
            work.remove(startPos, endPos - startPos);
            outRemovedPos = startPos;
        }
    } else {
        QStringList remLocs;
        bool removedOne = false;
        for (const QString &l : locs) {
            if (!removedOne && l == fLoc) { removedOne = true; continue; }
            remLocs.append(l);
        }
        if (!removedOne || remLocs.isEmpty()) return QString();
        const QString newMult = multPrefixForCount(remLocs.size());
        if (remLocs.size() > 1 && newMult.isEmpty()) return QString();
        const QString keptFl = remLocs.join(',') + "-" + newMult + "fluoro";
        work.replace(startPos, endPos - startPos, keptFl);
        outRemovedPos = startPos;
    }
    return hasBalancedDelimiters(work) ? work : QString();
}

bool tryNameRingNitrogenAnion(int mol, int nIdxOrig, IupacResult &outRes) {
    int clonedN = indigoClone(mol);
    if (clonedN < 0) return false;
    int cN = indigoGetAtom(clonedN, nIdxOrig);
    if (cN < 0) { indigoFree(clonedN); return false; }
    indigoSetCharge(cN, 0);
    indigoFree(cN);
    indigoAromatize(clonedN);
    IupacResult neutRes = IupacNamer::generateName(clonedN);
    if (!neutRes.success) {
        indigoFree(clonedN);
        return false;
    }

    int probe = indigoClone(clonedN);
    indigoFree(clonedN);
    if (probe < 0) return false;
    int pN = indigoGetAtom(probe, nIdxOrig);
    int fAtom = (pN >= 0) ? indigoAddAtom(probe, "F") : -1;
    if (pN < 0 || fAtom < 0) {
        if (pN >= 0) indigoFree(pN);
        indigoFree(probe);
        return false;
    }
    indigoAddBond(pN, fAtom, 1);
    indigoFree(fAtom);
    indigoFree(pN);
    indigoAromatize(probe);
    IupacResult probeRes = IupacNamer::generateName(probe);
    indigoFree(probe);
    if (!probeRes.success) return false;

    auto baseFl = extractFluoroTokensWithDepth(neutRes.name);
    auto probeFl = extractFluoroTokensWithDepth(probeRes.name);
    std::map<std::pair<QString, int>, int> baseCounts;
    for (const auto &occ : baseFl) baseCounts[{occ.locant, occ.depth}]++;
    std::vector<std::pair<QString, int>> added;
    for (const auto &occ : probeFl) {
        auto key = std::make_pair(occ.locant, occ.depth);
        if (baseCounts[key] > 0) baseCounts[key]--;
        else added.push_back(key);
    }
    if (added.size() != 1) return false;

    const QString fLoc = added[0].first;
    const int fDepth = added[0].second;
    int removedPos = -1;
    QString baseNm = removeAddedFluoroToken(probeRes.name, fLoc, fDepth, removedPos);
    if (baseNm.isEmpty() || removedPos < 0) return false;

    if (fDepth == 0) {
        static const QRegularExpression reKetoneEnd(QStringLiteral("-(\\d+(?:,\\d+)*)-(one|dione|trione)$"));
        auto km = reKetoneEnd.match(baseNm);
        if (km.hasMatch()) {
            const QString locs = km.captured(1);
            const QString kind = km.captured(2);
            const QString oxoTok = locs + "-" + (kind == QLatin1String("one") ? QStringLiteral("oxo")
                                                : (kind == QLatin1String("dione") ? QStringLiteral("dioxo")
                                                                                  : QStringLiteral("trioxo")));
            const QString body = baseNm.left(km.capturedStart());
            int stemStart = -1;
            QString prefix, stem;
            if (body.endsWith(QStringLiteral("hexahydropyrimidine"))) {
                stemStart = body.length() - 19;
                prefix = body.left(stemStart);
                stem = QStringLiteral("1,3-diazinan-") + fLoc + QStringLiteral("-ide");
            } else {
                static const QRegularExpression reIndicatedFusedStem(
                    QStringLiteral("(?:^|(?<=[-\\(\\[\\{\\s]))(\\d+[a-z]?H-[a-z0-9\\[\\],':-]+)$"));
                auto im = reIndicatedFusedStem.match(body);
                if (im.hasMatch()) {
                    stemStart = im.capturedStart(1);
                    prefix = body.left(stemStart);
                    stem = body.mid(stemStart);
                } else {
                    static const char *const kHeteroStems[] = {
                        "1,3-benzodiazole", "benzimidazole", "imidazolidine",
                        "isothiazole", "isoquinoline", "triazine", "pyrazine", "pyridazine",
                        "pyrimidine", "pyrimidin", "pyrrolidine", "piperidine", "piperazine",
                        "isoxazole", "imidazole", "pyrazole", "triazole", "tetrazole",
                        "quinoline", "pteridine", "thiazole", "oxazole", "pyridine",
                        "indazole", "pyrrole", "purine", "indole"
                    };
                    for (const char *st : kHeteroStems) {
                        const QString qs = QString::fromLatin1(st);
                        if (body.endsWith(qs)) {
                            stemStart = body.length() - qs.length();
                            prefix = body.left(stemStart);
                            stem = qs;
                            break;
                        }
                    }
                }
                if (stemStart < 0 || stem.isEmpty()) return false;
                if (stem.endsWith('e')) stem.chop(1);
                stem += QStringLiteral("-") + fLoc + QStringLiteral("-ide");
            }
            QString rebuilt = prefix;
            if (!rebuilt.isEmpty() && !rebuilt.endsWith('-')) rebuilt += '-';
            rebuilt += oxoTok;
            if (!stem.isEmpty() && stem[0].isDigit()) rebuilt += '-';
            rebuilt += stem;
            baseNm = rebuilt;
        } else {
            if (baseNm.endsWith('e')) baseNm.chop(1);
            baseNm += QStringLiteral("-") + fLoc + QStringLiteral("-ide");
        }
        if (!hasBalancedDelimiters(baseNm)) return false;
        outRes = {true, baseNm + QStringLiteral("(1-)"), ""};
        return true;
    }

    int rel = 0;
    int groupEnd = -1;
    for (int p = removedPos; p < baseNm.length(); ++p) {
        const QChar ch = baseNm[p];
        if (ch == '(' || ch == '[' || ch == '{') rel++;
        else if (ch == ')' || ch == ']' || ch == '}') {
            rel--;
            if (rel < 0) {
                groupEnd = p;
                break;
            }
        }
    }
    if (groupEnd <= removedPos) return false;
    static const QRegularExpression reYlEnd(QStringLiteral("-(\\d+[a-z]?)-yl$"));
    const QString groupPrefix = baseNm.left(groupEnd);
    auto ym = reYlEnd.match(groupPrefix);
    if (!ym.hasMatch()) return false;
    const QString insertTok = QStringLiteral("-") + fLoc + QStringLiteral("-id");
    baseNm.insert(ym.capturedStart(), insertTok);
    if (!hasBalancedDelimiters(baseNm)) return false;
    outRes = {true, baseNm + QStringLiteral("(1-)"), ""};
    return true;
}

static QString convertAmineNameToRadical(const QString &amineName) {
    if (amineName == QLatin1String("methanamine")) return QStringLiteral("methyl");
    if (amineName == QLatin1String("ethanamine")) return QStringLiteral("ethyl");
    if (amineName == QLatin1String("propan-1-amine")) return QStringLiteral("propyl");
    if (amineName == QLatin1String("butan-1-amine")) return QStringLiteral("butyl");
    if (amineName == QLatin1String("pentan-1-amine")) return QStringLiteral("pentyl");
    if (amineName == QLatin1String("hexan-1-amine")) return QStringLiteral("hexyl");
    if (amineName.endsWith(QLatin1String("aniline"))) {
        QString prefix = amineName.left(amineName.length() - 7);
        return prefix + QStringLiteral("phenyl");
    }
    if (amineName.endsWith(QLatin1String("benzenamine"))) {
        QString prefix = amineName.left(amineName.length() - 11);
        return prefix + QStringLiteral("phenyl");
    }
    static const QRegularExpression reLocAmine(QStringLiteral("-(\\d+[a-z]?)-amine$"));
    auto lm = reLocAmine.match(amineName);
    if (lm.hasMatch()) {
        return amineName.left(lm.capturedStart()) + QStringLiteral("-") + lm.captured(1) + QStringLiteral("-yl");
    }
    if (amineName.endsWith(QLatin1String("amine")) &&
        !amineName.endsWith(QLatin1String("diamine")) &&
        !amineName.endsWith(QLatin1String("triamine"))) {
        QString res = amineName;
        res.chop(5);
        return res + QStringLiteral("yl");
    }
    return QString();
}

bool tryNameAcyclicNitrogenAnion(int mol, int nIdxOrig, IupacResult &outRes) {
    int maxAtomIdx = -1;
    {
        int cIt = indigoIterateAtoms(mol);
        if (cIt >= 0) {
            int ah = 0;
            while ((ah = indigoNext(cIt)) > 0) {
                maxAtomIdx = std::max(maxAtomIdx, indigoIndex(ah));
                indigoFree(ah);
            }
            indigoFree(cIt);
            if (ah < 0) return false;
        }
    }
    if (maxAtomIdx < 0) return false;
    const int tableSize = maxAtomIdx + 1;

    std::vector<std::vector<int>> adj(tableSize);
    std::vector<int> zOf(tableSize, 0);
    {
        int aIt = indigoIterateAtoms(mol);
        if (aIt >= 0) {
            int ah = 0;
            while ((ah = indigoNext(aIt)) > 0) {
                const int idx = indigoIndex(ah);
                if (idx >= 0 && idx < tableSize) zOf[idx] = indigoAtomicNumber(ah);
                int nIt = indigoIterateNeighbors(ah);
                int nb = 0;
                if (nIt >= 0) {
                    while ((nb = indigoNext(nIt)) > 0) {
                        const int nIdx = indigoIndex(nb);
                        if (idx >= 0 && idx < tableSize && nIdx >= 0 && nIdx < tableSize &&
                            indigoAtomicNumber(nb) != 1) {
                            adj[idx].push_back(nIdx);
                        }
                        indigoFree(nb);
                    }
                    indigoFree(nIt);
                }
                indigoFree(ah);
                if (nb < 0) {
                    indigoFree(aIt);
                    return false;
                }
            }
            indigoFree(aIt);
            if (ah < 0) return false;
        }
    }

    if (nIdxOrig < 0 || nIdxOrig >= tableSize) return false;
    const std::vector<int> &nbs = adj[nIdxOrig];
    if (nbs.empty() || nbs.size() > 2) return false;

    auto collectComponent = [&](int startIdx, int blockedIdx) {
        std::vector<int> comp;
        if (startIdx < 0 || startIdx >= tableSize || blockedIdx < 0 || blockedIdx >= tableSize) {
            return comp;
        }
        std::vector<bool> vis(tableSize, false);
        vis[blockedIdx] = true;
        std::queue<int> q;
        vis[startIdx] = true;
        q.push(startIdx);
        while (!q.empty()) {
            const int cur = q.front();
            q.pop();
            comp.push_back(cur);
            for (int nxt : adj[cur]) {
                if (nxt >= 0 && nxt < tableSize && !vis[nxt]) {
                    vis[nxt] = true;
                    q.push(nxt);
                }
            }
        }
        return comp;
    };

    std::vector<std::vector<int>> comps;
    for (int nb : nbs) {
        comps.push_back(collectComponent(nb, nIdxOrig));
    }
    bool sameComponent = false;
    if (comps.size() == 2) {
        if (std::find(comps[0].begin(), comps[0].end(), nbs[1]) != comps[0].end()) {
            sameComponent = true;
        }
    }

    auto hasDoubleBondedOxygen = [&](int centerIdx, int &outDoubleOIdx) -> int {
        outDoubleOIdx = -1;
        int cnt = 0;
        int ch = indigoGetAtom(mol, centerIdx);
        if (ch >= 0) {
            int it = indigoIterateNeighbors(ch);
            if (it >= 0) {
                int nb = 0;
                while ((nb = indigoNext(it)) != 0) {
                    if (indigoAtomicNumber(nb) == 8) {
                        int bH = indigoBond(nb);
                        int ord = bH >= 0 ? indigoBondOrder(bH) : 0;
                        if (bH >= 0) indigoFree(bH);
                        if (ord == 2) {
                            cnt++;
                            outDoubleOIdx = indigoIndex(nb);
                        }
                    }
                    indigoFree(nb);
                }
                indigoFree(it);
            }
            indigoFree(ch);
        }
        return cnt;
    };

    if (!sameComponent) {
        std::vector<QString> radicals;
        bool armsOk = true;
        for (size_t k = 0; k < nbs.size(); ++k) {
            const int nbIdx = nbs[k];
            const int nbZ = zOf[nbIdx];
            const auto &comp = comps[k];
            std::vector<bool> keep(tableSize, false);
            for (int cIdx : comp) {
                if (cIdx >= 0 && cIdx < tableSize) keep[cIdx] = true;
            }

            int doubleOIdx = -1;
            const int doubleOCount = hasDoubleBondedOxygen(nbIdx, doubleOIdx);
            QString rad;

            if (nbZ == 16 && doubleOCount >= 2) {
                int sub = indigoClone(mol);
                if (sub >= 0) {
                    int nH = indigoGetAtom(sub, nIdxOrig);
                    if (nH >= 0) { indigoSetCharge(nH, 0); indigoFree(nH); }
                    int nbH = indigoGetAtom(sub, nbIdx);
                    int capO = (nbH >= 0) ? indigoAddAtom(sub, "O") : -1;
                    if (nbH >= 0 && capO >= 0) {
                        indigoAddBond(nbH, capO, 1);
                        indigoFree(capO);
                        indigoFree(nbH);
                        std::vector<int> rm;
                        for (int a = 0; a < tableSize; ++a) {
                            if (zOf[a] > 0 && !keep[a]) rm.push_back(a);
                        }
                        if (!rm.empty()) indigoRemoveAtoms(sub, static_cast<int>(rm.size()), rm.data());
                        compactIndigoMol(sub);
                        indigoAromatize(sub);
                        IupacResult subRes = IupacNamer::generateName(sub);
                        if (subRes.success && subRes.name.endsWith(QLatin1String("sulfonic acid"))) {
                            rad = subRes.name.left(subRes.name.length() - 13) + QStringLiteral("sulfonyl");
                        }
                    } else {
                        if (nbH >= 0) indigoFree(nbH);
                    }
                    indigoFree(sub);
                }
            } else if (nbZ == 6 && doubleOCount == 1) {
                // Check carbamoyl: only non-=O heavy neighbor in `comp` is N bonded to 1 heavy arm with >= 1 H
                int otherHeavy = -1, otherHeavyCnt = 0;
                for (int cNb : adj[nbIdx]) {
                    if (cNb == nIdxOrig || cNb == doubleOIdx) continue;
                    otherHeavy = cNb;
                    otherHeavyCnt++;
                }
                bool isCarbamoyl = false;
                if (otherHeavyCnt == 1 && otherHeavy >= 0 && zOf[otherHeavy] == 7) {
                    int hUrea = indigoGetAtom(mol, otherHeavy);
                    int nImpH = hUrea >= 0 ? indigoCountImplicitHydrogens(hUrea) : 0;
                    if (hUrea >= 0) indigoFree(hUrea);
                    int uArmCnt = 0;
                    for (int uNb : adj[otherHeavy]) {
                        if (uNb != nbIdx) uArmCnt++;
                    }
                    if (nImpH >= 1 && uArmCnt == 1) isCarbamoyl = true;
                }
                if (isCarbamoyl) {
                    int sub = indigoClone(mol);
                    if (sub >= 0) {
                        int nH = indigoGetAtom(sub, nIdxOrig);
                        if (nH >= 0) { indigoSetCharge(nH, 0); indigoFree(nH); }
                        std::vector<int> rm;
                        for (int a = 0; a < tableSize; ++a) {
                            if (zOf[a] > 0 && (!keep[a] || a == nbIdx || a == doubleOIdx)) rm.push_back(a);
                        }
                        if (!rm.empty()) indigoRemoveAtoms(sub, static_cast<int>(rm.size()), rm.data());
                        compactIndigoMol(sub);
                        indigoAromatize(sub);
                        IupacResult subRes = IupacNamer::generateName(sub);
                        indigoFree(sub);
                        if (subRes.success) {
                            const QString rRad = convertAmineNameToRadical(subRes.name);
                            if (!rRad.isEmpty()) rad = rRad + QStringLiteral("carbamoyl");
                        }
                    }
                } else {
                    int sub = indigoClone(mol);
                    if (sub >= 0) {
                        int nH = indigoGetAtom(sub, nIdxOrig);
                        if (nH >= 0) { indigoSetCharge(nH, 0); indigoFree(nH); }
                        int nbH = indigoGetAtom(sub, nbIdx);
                        int capO = (nbH >= 0) ? indigoAddAtom(sub, "O") : -1;
                        if (nbH >= 0 && capO >= 0) {
                            indigoAddBond(nbH, capO, 1);
                            indigoFree(capO);
                            indigoFree(nbH);
                            std::vector<int> rm;
                            for (int a = 0; a < tableSize; ++a) {
                                if (zOf[a] > 0 && !keep[a]) rm.push_back(a);
                            }
                            if (!rm.empty()) indigoRemoveAtoms(sub, static_cast<int>(rm.size()), rm.data());
                            compactIndigoMol(sub);
                            indigoAromatize(sub);
                            IupacResult subRes = IupacNamer::generateName(sub);
                            if (subRes.success) {
                                if (subRes.name.endsWith(QLatin1String("carboxylic acid"))) {
                                    rad = subRes.name.left(subRes.name.length() - 15) + QStringLiteral("carbonyl");
                                } else if (subRes.name.endsWith(QLatin1String("oic acid")) &&
                                           !subRes.name.endsWith(QLatin1String("dioic acid"))) {
                                    rad = subRes.name.left(subRes.name.length() - 8) + QStringLiteral("oyl");
                                }
                            }
                        } else {
                            if (nbH >= 0) indigoFree(nbH);
                        }
                        indigoFree(sub);
                    }
                }
            } else if (nbZ == 6 && doubleOCount == 0) {
                int sub = indigoClone(mol);
                if (sub >= 0) {
                    int nH = indigoGetAtom(sub, nIdxOrig);
                    if (nH >= 0) { indigoSetCharge(nH, 0); indigoFree(nH); }
                    int nbH = indigoGetAtom(sub, nbIdx);
                    int capN = (nbH >= 0) ? indigoAddAtom(sub, "N") : -1;
                    if (nbH >= 0 && capN >= 0) {
                        indigoAddBond(nbH, capN, 1);
                        indigoFree(capN);
                        indigoFree(nbH);
                        std::vector<int> rm;
                        for (int a = 0; a < tableSize; ++a) {
                            if (zOf[a] > 0 && !keep[a]) rm.push_back(a);
                        }
                        if (!rm.empty()) indigoRemoveAtoms(sub, static_cast<int>(rm.size()), rm.data());
                        compactIndigoMol(sub);
                        indigoAromatize(sub);
                        IupacResult subRes = IupacNamer::generateName(sub);
                        if (subRes.success) {
                            rad = convertAmineNameToRadical(subRes.name);
                        }
                    } else {
                        if (nbH >= 0) indigoFree(nbH);
                    }
                    indigoFree(sub);
                }
            }
            if (rad.isEmpty()) {
                armsOk = false;
                break;
            }
            radicals.push_back(rad);
        }
        if (armsOk && !radicals.empty()) {
            std::sort(radicals.begin(), radicals.end(), [](const QString &a, const QString &b) {
                const QString ka = alphabetizationKey(a).toLower();
                const QString kb = alphabetizationKey(b).toLower();
                if (ka != kb) return ka < kb;
                return a < b;
            });
            QString assembled;
            for (const QString &r : radicals) {
                if (r.contains('(') || r.contains(')')) assembled += QStringLiteral("[") + r + QStringLiteral("]");
                else assembled += QStringLiteral("(") + r + QStringLiteral(")");
            }
            assembled += QStringLiteral("azanide(1-)");
            if (hasBalancedDelimiters(assembled)) {
                outRes = {true, assembled, ""};
                return true;
            }
        }
    }

    // Step B: Substituent azanidyl fallback when an external group takes seniority.
    int clonedN = indigoClone(mol);
    if (clonedN < 0) return false;
    int cN = indigoGetAtom(clonedN, nIdxOrig);
    if (cN < 0) { indigoFree(clonedN); return false; }
    indigoSetCharge(cN, 0);
    indigoFree(cN);
    indigoAromatize(clonedN);
    IupacResult neutRes = IupacNamer::generateName(clonedN);
    indigoFree(clonedN);
    if (!neutRes.success) return false;

    int probeO = indigoClone(mol);
    if (probeO < 0) return false;
    int oH = indigoGetAtom(probeO, nIdxOrig);
    if (oH < 0) { indigoFree(probeO); return false; }
    indigoResetAtom(oH, "O");
    indigoSetCharge(oH, 0);
    indigoFree(oH);
    indigoAromatize(probeO);
    IupacResult probeRes = IupacNamer::generateName(probeO);
    indigoFree(probeO);
    if (!probeRes.success && !sameComponent && nbs.size() == 2) {
        int sulfArmIdx = -1;
        for (int k = 0; k < 2; ++k) {
            int tmpO = -1;
            if (zOf[nbs[k]] == 16 && hasDoubleBondedOxygen(nbs[k], tmpO) >= 2) {
                sulfArmIdx = k;
                break;
            }
        }
        if (sulfArmIdx >= 0) {
            const int otherArmIdx = 1 - sulfArmIdx;
            int probeSO3H = indigoClone(mol);
            if (probeSO3H >= 0) {
                int oH2 = indigoGetAtom(probeSO3H, nIdxOrig);
                if (oH2 >= 0) {
                    indigoResetAtom(oH2, "O");
                    indigoSetCharge(oH2, 0);
                    indigoFree(oH2);
                    std::vector<int> rm = comps[otherArmIdx];
                    indigoRemoveAtoms(probeSO3H, static_cast<int>(rm.size()), rm.data());
                    compactIndigoMol(probeSO3H);
                    indigoAromatize(probeSO3H);
                    probeRes = IupacNamer::generateName(probeSO3H);
                }
                indigoFree(probeSO3H);
            }
        }
    }
    if (!probeRes.success) return false;

    const QString &neutNm = neutRes.name;
    const QString &probeNm = probeRes.name;

    // Pattern B1: <stem>sulfonamido -> [(<stem>sulfonyl)azanidyl]
    {
        static const QRegularExpression reSulfonamido(QStringLiteral("([a-z]+sulfon)amido"));
        struct MatchInfo { int start; int end; QString full; QString stem; };
        std::vector<MatchInfo> found;
        auto it = reSulfonamido.globalMatch(neutNm);
        while (it.hasNext()) {
            auto m = it.next();
            found.push_back({static_cast<int>(m.capturedStart()), static_cast<int>(m.capturedEnd()),
                             m.captured(0), m.captured(1)});
        }
        std::vector<MatchInfo> changed;
        for (const auto &mi : found) {
            const int nCnt = neutNm.count(mi.full);
            const int pCnt = probeNm.count(mi.full);
            if (nCnt == 1 && pCnt < nCnt) changed.push_back(mi);
        }
        if (changed.size() == 1) {
            QString work = neutNm;
            const auto &mi = changed[0];
            work.replace(mi.start, mi.end - mi.start,
                         QStringLiteral("[(") + mi.stem + QStringLiteral("yl)azanidyl]"));
            if (hasBalancedDelimiters(work)) {
                outRes = {true, work + QStringLiteral("(1-)"), ""};
                return true;
            }
        }
    }

    // Pattern B2: (<R>)sulfamoyl -> ([<R>azanidyl]sulfonyl) or bare sulfamoyl -> (azanidylsulfonyl)
    {
        static const QRegularExpression reSulfamoyl(QStringLiteral("(?<![a-z])sulfamoyl"));
        int nCnt = 0, pCnt = 0;
        int sulfPos = -1;
        auto nIt = reSulfamoyl.globalMatch(neutNm);
        while (nIt.hasNext()) {
            auto m = nIt.next();
            sulfPos = static_cast<int>(m.capturedStart());
            nCnt++;
        }
        auto pIt = reSulfamoyl.globalMatch(probeNm);
        while (pIt.hasNext()) { pIt.next(); pCnt++; }
        if (nCnt == 1 && pCnt == 0 && sulfPos >= 0) {
            QString work = neutNm;
            if (sulfPos > 0 && work[sulfPos - 1] == ')') {
                int rel = 0;
                int openPos = -1;
                for (int p = sulfPos - 1; p >= 0; --p) {
                    if (work[p] == ')') rel++;
                    else if (work[p] == '(') {
                        rel--;
                        if (rel == 0) { openPos = p; break; }
                    }
                }
                if (openPos >= 0) {
                    const QString inner = work.mid(openPos + 1, sulfPos - 1 - (openPos + 1));
                    const bool alreadyWrapped = (openPos > 0 && work[openPos - 1] == '(' &&
                                                 sulfPos + 9 < work.length() && work[sulfPos + 9] == ')');
                    const QString innerWrapped = (inner.startsWith('(') && inner.endsWith(')'))
                                                     ? inner
                                                     : (QStringLiteral("(") + inner + QStringLiteral(")"));
                    const QString core = QStringLiteral("[") + innerWrapped + QStringLiteral("azanidyl]sulfonyl");
                    const QString rep = alreadyWrapped ? core : (QStringLiteral("(") + core + QStringLiteral(")"));
                    work.replace(openPos, (sulfPos + 9) - openPos, rep);
                    if (hasBalancedDelimiters(work)) {
                        outRes = {true, work + QStringLiteral("(1-)"), ""};
                        return true;
                    }
                }
            } else {
                work.replace(sulfPos, 9, QStringLiteral("(azanidylsulfonyl)"));
                if (hasBalancedDelimiters(work)) {
                    outRes = {true, work + QStringLiteral("(1-)"), ""};
                    return true;
                }
            }
        }
    }

    return false;
}

bool tryNameAlkoxideOrBisPhenolateAnion(int mol, IupacResult &outRes) {
    int chargedAtomCount = 0;
    std::vector<int> chargedOxygenAtoms;
    bool hasRadical = false;
    bool hasIsotope = false;

    int atomIterCheck = indigoIterateAtoms(mol);
    if (atomIterCheck >= 0) {
        int atomHandleCheck = 0;
        while ((atomHandleCheck = indigoNext(atomIterCheck)) != 0) {
            int rad = 0;
            if (indigoGetRadicalElectrons(atomHandleCheck, &rad) == 1 && rad > 0) hasRadical = true;
            if (indigoIsotope(atomHandleCheck) > 0) hasIsotope = true;
            int charge = 0;
            indigoGetCharge(atomHandleCheck, &charge);
            if (charge != 0 && !isExemptDipolarChargeAtom(atomHandleCheck)) {
                chargedAtomCount++;
                if (indigoAtomicNumber(atomHandleCheck) == 8 && charge == -1) {
                    chargedOxygenAtoms.push_back(atomHandleCheck);
                    continue;
                }
            }
            indigoFree(atomHandleCheck);
        }
        indigoFree(atomIterCheck);
    }

    auto isSingleAlkoxideO = [](int oAtom) -> bool {
        int neiIter = indigoIterateNeighbors(oAtom);
        if (neiIter < 0) return false;
        int nei = 0, neiCount = 0, carbonAtom = -1;
        while ((nei = indigoNext(neiIter)) != 0) {
            neiCount++;
            int nZ = indigoAtomicNumber(nei);
            int bondHandle = indigoBond(nei);
            int order = bondHandle >= 0 ? indigoBondOrder(bondHandle) : 0;
            if (bondHandle >= 0) indigoFree(bondHandle);
            if (nZ == 6 && order == 1 && carbonAtom == -1) {
                carbonAtom = nei;
                continue;
            }
            indigoFree(nei);
        }
        indigoFree(neiIter);
        bool ok = false;
        if (neiCount == 1 && carbonAtom != -1) {
            bool hasDoubleBondOxygen = false;
            int carbonNeiIter = indigoIterateNeighbors(carbonAtom);
            if (carbonNeiIter >= 0) {
                int carbonNei = 0;
                while ((carbonNei = indigoNext(carbonNeiIter)) != 0) {
                    int cNeiZ = indigoAtomicNumber(carbonNei);
                    int cBondHandle = indigoBond(carbonNei);
                    int cOrder = cBondHandle >= 0 ? indigoBondOrder(cBondHandle) : 0;
                    if (cBondHandle >= 0) indigoFree(cBondHandle);
                    if (cNeiZ == 8 && cOrder == 2) hasDoubleBondOxygen = true;
                    indigoFree(carbonNei);
                }
                indigoFree(carbonNeiIter);
                ok = !hasDoubleBondOxygen;
            }
        }
        if (carbonAtom != -1) indigoFree(carbonAtom);
        return ok;
    };

    if (!chargedOxygenAtoms.empty() &&
        chargedAtomCount == static_cast<int>(chargedOxygenAtoms.size()) &&
        (chargedAtomCount == 1 || chargedAtomCount == 2) &&
        !hasRadical && !hasIsotope) {
        bool isAlkoxide = true;
        std::vector<int> oIndices;
        for (int ah : chargedOxygenAtoms) {
            oIndices.push_back(indigoIndex(ah));
            if (!isSingleAlkoxideO(ah)) isAlkoxide = false;
            indigoFree(ah);
        }
        if (isAlkoxide) {
            // Resonance lactim / imidate O(-)-C=N in a heterocycle -> keto O=C-NH tautomer
            // (e.g. barbiturate / hydantoin salts encoded in lactim form).
            if (oIndices.size() == 1) {
                int oOrigIdx = oIndices[0];
                int oOrig = indigoGetAtom(mol, oOrigIdx);
                int cOrigIdx = -1, nOrigIdx = -1;
                if (oOrig >= 0) {
                    int neiIt = indigoIterateNeighbors(oOrig);
                    if (neiIt >= 0) {
                        int cNei = indigoNext(neiIt);
                        int extra = cNei ? indigoNext(neiIt) : 0;
                        if (extra) indigoFree(extra);
                        if (cNei && !extra && indigoAtomicNumber(cNei) == 6) {
                            int bOC = indigoBond(cNei);
                            int ordOC = bOC >= 0 ? indigoBondOrder(bOC) : 0;
                            if (bOC >= 0) indigoFree(bOC);
                            if (ordOC == 1) {
                                int tmpCIdx = indigoIndex(cNei);
                                int cIt = indigoIterateNeighbors(cNei);
                                if (cIt >= 0) {
                                    int cn = 0;
                                    while ((cn = indigoNext(cIt)) != 0) {
                                        if (indigoAtomicNumber(cn) == 7 && indigoCountImplicitHydrogens(cn) == 0) {
                                            int bCN = indigoBond(cn);
                                            int ordCN = bCN >= 0 ? indigoBondOrder(bCN) : 0;
                                            if (bCN >= 0) indigoFree(bCN);
                                            if (ordCN == 2) {
                                                cOrigIdx = tmpCIdx;
                                                nOrigIdx = indigoIndex(cn);
                                            }
                                        }
                                        indigoFree(cn);
                                    }
                                    indigoFree(cIt);
                                }
                            }
                        }
                        if (cNei) indigoFree(cNei);
                        indigoFree(neiIt);
                    }
                    indigoFree(oOrig);
                }
                if (cOrigIdx >= 0 && nOrigIdx >= 0) {
                    bool shareRing = false;
                    int sIt = indigoIterateSSSR(mol);
                    if (sIt >= 0) {
                        int rm = 0;
                        while ((rm = indigoNext(sIt)) != 0) {
                            bool hasC = false, hasN = false;
                            int rAIt = indigoIterateAtoms(rm);
                            if (rAIt >= 0) {
                                int ra = 0;
                                while ((ra = indigoNext(rAIt)) != 0) {
                                    int rIdx = indigoIndex(ra);
                                    if (rIdx == cOrigIdx) hasC = true;
                                    if (rIdx == nOrigIdx) hasN = true;
                                    indigoFree(ra);
                                }
                                indigoFree(rAIt);
                            }
                            indigoFree(rm);
                            if (hasC && hasN) { shareRing = true; break; }
                        }
                        indigoFree(sIt);
                    }
                    if (shareRing) {
                        int clonedTaut = indigoClone(mol);
                        if (clonedTaut >= 0) {
                            int cCl = indigoGetAtom(clonedTaut, cOrigIdx);
                            int bOCCl = -1, bCNCl = -1, oCl = -1;
                            int nCl = indigoGetAtom(clonedTaut, nOrigIdx);
                            if (cCl >= 0) {
                                int cNeiIt = indigoIterateNeighbors(cCl);
                                if (cNeiIt >= 0) {
                                    int cn = 0;
                                    while ((cn = indigoNext(cNeiIt)) != 0) {
                                        int cnIdx = indigoIndex(cn);
                                        if (cnIdx == oOrigIdx) {
                                            bOCCl = indigoBond(cn);
                                            oCl = cn;
                                            continue;
                                        }
                                        if (cnIdx == nOrigIdx) {
                                            bCNCl = indigoBond(cn);
                                        }
                                        indigoFree(cn);
                                    }
                                    indigoFree(cNeiIt);
                                }
                                indigoFree(cCl);
                            }
                            if (oCl >= 0 && bOCCl >= 0 && bCNCl >= 0) {
                                indigoSetCharge(oCl, 0);
                                indigoSetBondOrder(bOCCl, 2);
                                indigoSetBondOrder(bCNCl, 1);
                                indigoFree(oCl);
                                indigoFree(bOCCl);
                                indigoFree(bCNCl);
                                if (nCl >= 0) {
                                    indigoSetCharge(nCl, -1);
                                    indigoAromatize(clonedTaut);
                                    IupacResult ringRes;
                                    if (tryNameRingNitrogenAnion(clonedTaut, nOrigIdx, ringRes)) {
                                        indigoFree(nCl);
                                        indigoFree(clonedTaut);
                                        outRes = ringRes;
                                        return true;
                                    }
                                    indigoSetCharge(nCl, 0);
                                    indigoFree(nCl);
                                }
                                indigoAromatize(clonedTaut);
                                IupacResult ketoRes = IupacNamer::generateName(clonedTaut);
                                indigoFree(clonedTaut);
                                if (ketoRes.success) {
                                    outRes = {true, ketoRes.name + "(1-)", ""};
                                    return true;
                                }
                            } else {
                                if (nCl >= 0) indigoFree(nCl);
                                if (oCl >= 0) indigoFree(oCl);
                                if (bOCCl >= 0) indigoFree(bOCCl);
                                if (bCNCl >= 0) indigoFree(bCNCl);
                                indigoFree(clonedTaut);
                            }
                        }
                    }
                }
            }

            int cloned = indigoClone(mol);
            if (cloned < 0) {
                outRes = {false, "", "Failed to clone molecule for alkoxide anion naming."};
                return true;
            }
            for (int oIdx : oIndices) {
                int targetO = indigoGetAtom(cloned, oIdx);
                if (targetO < 0) {
                    indigoFree(cloned);
                    outRes = {false, "", "Failed to find charged oxygen in cloned molecule for alkoxide."};
                    return true;
                }
                indigoSetCharge(targetO, 0);
                indigoFree(targetO);
            }
            indigoAromatize(cloned);
            int neutralOhCount = 0;
            {
                int aIt = indigoIterateAtoms(cloned);
                if (aIt >= 0) {
                    int ah = 0;
                    while ((ah = indigoNext(aIt)) != 0) {
                        if (indigoAtomicNumber(ah) == 8) {
                            int impH = indigoCountImplicitHydrogens(ah);
                            int expH = 0;
                            int nIt = indigoIterateNeighbors(ah);
                            if (nIt >= 0) {
                                int n = 0;
                                while ((n = indigoNext(nIt)) != 0) {
                                    if (indigoAtomicNumber(n) == 1) expH++;
                                    indigoFree(n);
                                }
                                indigoFree(nIt);
                            }
                            if (impH + expH >= 1) neutralOhCount++;
                        }
                        indigoFree(ah);
                    }
                    indigoFree(aIt);
                }
            }
            IupacResult neutralRes = IupacNamer::generateName(cloned);
            if (!neutralRes.success) {
                indigoFree(cloned);
                outRes = {false, "", "Cannot name the neutral alcohol for alkoxide anion: " + neutralRes.error};
                return true;
            }
            QString mainNm = neutralRes.name;
            int anionCount = static_cast<int>(oIndices.size());
            if (mainNm.endsWith("diol") || mainNm.endsWith("triol") || mainNm.endsWith("tetraol")) {
                indigoFree(cloned);
                outRes = {false, "", "Charged atoms are not supported"};
                return true;
            }
            QString anionName = neutralAcidOrAlcoholToAnionName(mainNm, anionCount);
            if (anionName.isEmpty() && anionCount == 1 && !mainNm.endsWith("ol")) {
                QString oLoc;
                int oDepth = 0;
                if (findDeprotonatedHydroxyLocant(cloned, oIndices[0], mainNm, oLoc, oDepth)) {
                    anionName = replaceHydroxyLocantWithOxido(mainNm, oLoc, oDepth);
                }
                if (anionName.isEmpty() && neutralOhCount == 1 && mainNm.endsWith(QLatin1String("one"))) {
                    std::vector<int> depthAt(mainNm.length() + 1, 0);
                    int d = 0;
                    for (int i = 0; i < mainNm.length(); ++i) {
                        depthAt[i] = d;
                        if (mainNm[i] == '(' || mainNm[i] == '[' || mainNm[i] == '{') d++;
                        else if (mainNm[i] == ')' || mainNm[i] == ']' || mainNm[i] == '}') d = std::max(0, d - 1);
                    }
                    static const QRegularExpression reSoleHy(QStringLiteral(
                        "(?:^|(?<=[-\\(\\[\\{\\s]))(\\d+[a-z]?(?:,\\d+[a-z]?)*)-((?:di|tri|tetra|penta|hexa|hepta|octa)?)hydroxy"));
                    QString soleLoc;
                    int soleDepth = 0;
                    int hitCount = 0;
                    bool soleValid = false;
                    auto mIt = reSoleHy.globalMatch(mainNm);
                    while (mIt.hasNext()) {
                        auto m = mIt.next();
                        hitCount++;
                        const QStringList locs = m.captured(1).split(',');
                        if (m.captured(2).isEmpty() && locs.size() == 1) {
                            soleValid = true;
                            soleLoc = locs[0];
                            const int sp = m.capturedStart(1);
                            soleDepth = (sp >= 0 && sp < static_cast<int>(depthAt.size())) ? depthAt[sp] : 0;
                        }
                    }
                    if (hitCount == 1 && soleValid) {
                        anionName = replaceHydroxyLocantWithOxido(mainNm, soleLoc, soleDepth);
                    }
                }
            }
            indigoFree(cloned);
            if (anionName.isEmpty()) {
                outRes = {false, "", "Failed to generate anion name for alkoxide."};
                return true;
            }
            outRes = {true, anionName + QString("(%1-)").arg(anionCount), ""};
            return true;
        }
    } else {
        for (int ah : chargedOxygenAtoms) indigoFree(ah);
    }
    return false;
}

bool tryNameHeteroAromaticAzinium(int mol, IupacResult &outRes) {
    int chgCountPY = 0;
    int nPosPY = -1, nIdxPY = -1;
    std::vector<int> nPosListPY, nIdxListPY;
    std::vector<int> oNegListPY, oIdxListPY;
    bool hasRadPY = false, hasIsoPY = false;
    int itPY = indigoIterateAtoms(mol);
    if (itPY >= 0) {
        int ah = 0;
        while ((ah = indigoNext(itPY)) != 0) {
            int rad = 0;
            if (indigoGetRadicalElectrons(ah, &rad) == 1 && rad > 0) hasRadPY = true;
            if (indigoIsotope(ah) > 0) hasIsoPY = true;
            int chg = 0;
            indigoGetCharge(ah, &chg);
            if (chg != 0 && !isExemptDipolarChargeAtom(ah)) {
                chgCountPY++;
                int z = indigoAtomicNumber(ah);
                if (z == 7 && chg == 1) {
                    nPosListPY.push_back(ah);
                    nIdxListPY.push_back(indigoIndex(ah));
                    if (nPosPY == -1) {
                        nPosPY = ah;
                        nIdxPY = nIdxListPY.back();
                    }
                    continue;
                }
                if (z == 8 && chg == -1) {
                    oNegListPY.push_back(ah);
                    oIdxListPY.push_back(indigoIndex(ah));
                    continue;
                }
            }
            indigoFree(ah);
        }
        indigoFree(itPY);
    }

    auto freeAzHandles = [&]() {
        for (int nh : nPosListPY) indigoFree(nh);
        for (int oh : oNegListPY) indigoFree(oh);
    };

    bool allOxyAcidO = true;
    for (int oh : oNegListPY) {
        if (!isOxyAcidAnionOxygen(oh)) { allOxyAcidO = false; break; }
    }

    const bool singleAromCat = (chgCountPY == 1 && nPosPY != -1 && oNegListPY.empty());
    const bool bisAromCat = (chgCountPY == 2 && nPosListPY.size() == 2 && oNegListPY.empty());
    const bool aromZwitterion = (chgCountPY >= 2 && nPosListPY.size() == 1 &&
                                 !oNegListPY.empty() && oNegListPY.size() <= 2 &&
                                 chgCountPY == 1 + static_cast<int>(oNegListPY.size()) &&
                                 allOxyAcidO);
    if ((!singleAromCat && !bisAromCat && !aromZwitterion) || hasRadPY || hasIsoPY) {
        freeAzHandles();
        return false;
    }

    auto traceSimpleAlkylBranchFrom = [&](int nOrigIdx, const std::set<int> &excludeIndices, std::vector<int> &outOrigIndices, QString &outAlkylName, size_t maxLen = 2) -> bool {
        outOrigIndices.clear();
        outAlkylName.clear();
        int nH = indigoGetAtom(mol, nOrigIdx);
        if (nH < 0) return false;
        int startIdx = -1;
        int nIt = indigoIterateNeighbors(nH);
        if (nIt >= 0) {
            int nei = 0;
            while ((nei = indigoNext(nIt)) != 0) {
                int ni = indigoIndex(nei);
                int bh = indigoBond(nei);
                int ord = bh >= 0 ? indigoBondOrder(bh) : 0;
                if (bh >= 0) indigoFree(bh);
                if (!excludeIndices.count(ni) && ord == 1 && indigoAtomicNumber(nei) == 6 && startIdx == -1) {
                    startIdx = ni;
                }
                indigoFree(nei);
            }
            indigoFree(nIt);
        }
        indigoFree(nH);
        if (startIdx < 0) return false;

        int curIdx = startIdx;
        int prevIdx = nOrigIdx;
        while (outOrigIndices.size() < maxLen) {
            outOrigIndices.push_back(curIdx);
            int curH = indigoGetAtom(mol, curIdx);
            if (curH < 0) return false;
            int nextIdx = -1;
            int nonPrevCount = 0;
            bool okC = true;
            int cIt = indigoIterateNeighbors(curH);
            if (cIt >= 0) {
                int cn = 0;
                while ((cn = indigoNext(cIt)) != 0) {
                    int ci = indigoIndex(cn);
                    if (ci != prevIdx) {
                        int cz = indigoAtomicNumber(cn);
                        if (cz != 1) {
                            nonPrevCount++;
                            int bh = indigoBond(cn);
                            int ord = bh >= 0 ? indigoBondOrder(bh) : 0;
                            if (bh >= 0) indigoFree(bh);
                            int cChg = 0; indigoGetCharge(cn, &cChg);
                            if (cz == 6 && ord == 1 && cChg == 0 && nextIdx == -1) nextIdx = ci;
                            else okC = false;
                        }
                    }
                    indigoFree(cn);
                }
                indigoFree(cIt);
            }
            indigoFree(curH);
            if (!okC || nonPrevCount > 1) return false;
            if (nonPrevCount == 0) break;
            prevIdx = curIdx;
            curIdx = nextIdx;
        }
        if (outOrigIndices.size() >= 1 && outOrigIndices.size() <= 8) {
            QString root = chainRoot(static_cast<int>(outOrigIndices.size()));
            if (!root.isEmpty()) outAlkylName = root + QStringLiteral("yl");
        }
        return !outAlkylName.isEmpty();
    };

    if (bisAromCat) {
        // Two 6-membered heteroaromatic mono-aza [n+] centers (e.g. bis-quinolinium / bis-pyridinium).
        bool both6MonoAza = true;
        int itCheck = indigoIterateSSSR(mol);
        std::vector<std::set<int>> arom6Rings;
        if (itCheck >= 0) {
            int rM = 0;
            while ((rM = indigoNext(itCheck)) != 0) {
                std::set<int> rIdxSet;
                int rAIt = indigoIterateAtoms(rM);
                if (rAIt >= 0) {
                    int ra = 0;
                    while ((ra = indigoNext(rAIt)) != 0) {
                        rIdxSet.insert(indigoIndex(ra));
                        indigoFree(ra);
                    }
                    indigoFree(rAIt);
                }
                if (rIdxSet.size() == 6) {
                    bool allArom = true;
                    int rNCnt = 0, rOSCnt = 0;
                    for (int idx : rIdxSet) {
                        int a = indigoGetAtom(mol, idx);
                        if (a >= 0) {
                            int z = indigoAtomicNumber(a);
                            if (z == 7) rNCnt++;
                            else if (z == 8 || z == 16) rOSCnt++;
                            int nIt = indigoIterateNeighbors(a);
                            if (nIt >= 0) {
                                int nei = 0;
                                while ((nei = indigoNext(nIt)) != 0) {
                                    if (rIdxSet.count(indigoIndex(nei))) {
                                        int bh = indigoBond(nei);
                                        if (bh >= 0) {
                                            if (indigoBondOrder(bh) != 4) allArom = false;
                                            indigoFree(bh);
                                        }
                                    }
                                    indigoFree(nei);
                                }
                                indigoFree(nIt);
                            }
                            indigoFree(a);
                        }
                    }
                    if (allArom && rNCnt == 1 && rOSCnt == 0) arom6Rings.push_back(rIdxSet);
                }
                indigoFree(rM);
            }
            indigoFree(itCheck);
        }
        int matchedRings = 0;
        std::vector<std::set<int>> matchedRingSets(2);
        for (size_t k = 0; k < 2; ++k) {
            if (indigoCountImplicitHydrogens(nPosListPY[k]) != 0) { both6MonoAza = false; break; }
            for (const auto &rs : arom6Rings) {
                if (rs.count(nIdxListPY[k])) {
                    matchedRingSets[k] = rs;
                    matchedRings++;
                    break;
                }
            }
        }
        if (both6MonoAza && matchedRings == 2) {
            int clonedBisAz = indigoClone(mol);
            if (clonedBisAz >= 0) {
                int cN1 = indigoGetAtom(clonedBisAz, nIdxListPY[0]);
                int cN2 = indigoGetAtom(clonedBisAz, nIdxListPY[1]);
                if (cN1 >= 0 && cN2 >= 0) {
                    indigoSetCharge(cN1, 0); indigoFree(cN1);
                    indigoSetCharge(cN2, 0); indigoFree(cN2);
                    IupacResult neutBis = IupacNamer::generateName(clonedBisAz);
                    indigoFree(clonedBisAz);
                    if (neutBis.success) {
                        QString nm = neutBis.name;
                        static const QRegularExpression reSub1(QStringLiteral("(?<!iso)(quinolin|pyridin)-1-yl(?=methyl|ethyl|propyl|butyl|[^a-z0-9]|$)"));
                        auto sIt = reSub1.globalMatch(nm);
                        if (sIt.hasNext()) {
                            auto sm = sIt.next();
                            if (!sIt.hasNext()) {
                                const QString subStem = sm.captured(1);
                                QString nmUp = nm;
                                nmUp.replace(sm.capturedStart(), sm.capturedLength(), subStem + "-1-ium-1-yl");
                                if (nmUp.endsWith("quinoline") && !nmUp.endsWith("isoquinoline")) {
                                    nmUp.chop(1);
                                    freeAzHandles();
                                    outRes = {true, nmUp + "-1-ium", ""};
                                    return true;
                                } else if (nmUp.endsWith("pyridine")) {
                                    nmUp.chop(1);
                                    freeAzHandles();
                                    outRes = {true, nmUp + "-1-ium", ""};
                                    return true;
                                } else {
                                    static const QRegularExpression reTermAmBare(QStringLiteral("(?<!iso)(quinolin|pyridin)-(\\d+)-amine$"));
                                    auto amM = reTermAmBare.match(nmUp);
                                    if (amM.hasMatch()) {
                                        const QString pStem = amM.captured(1);
                                        const QString amLoc = amM.captured(2);
                                        QString outNm = nmUp;
                                        outNm.replace(amM.capturedStart(), amM.capturedLength(), pStem + "-1-ium");
                                        QString amPref = amLoc + "-amino-";
                                        QString firstSub = outNm;
                                        static const QRegularExpression reLeadNonAlpha(QStringLiteral("^(?:[\\(\\[\\{]|\\d+(?:,\\d+)*-)+"));
                                        firstSub.remove(reLeadNonAlpha);
                                        QString leadKey = firstSub.toLower();
                                        if (!leadKey.isEmpty() && QStringLiteral("amino") <= leadKey) {
                                            freeAzHandles();
                                            outRes = {true, amPref + outNm, ""};
                                            return true;
                                        }
                                    }
                                }
                            }
                        }
                    }
                } else {
                    if (cN1 >= 0) indigoFree(cN1);
                    if (cN2 >= 0) indigoFree(cN2);
                    indigoFree(clonedBisAz);
                }
            }

            // Fallback: both aromatic [n+] carry simple N-methyl/N-ethyl substituents while substituted elsewhere (e.g. DISTIGMINE).
            std::vector<int> rm1, rm2;
            QString alk1, alk2;
            if (traceSimpleAlkylBranchFrom(nIdxListPY[0], matchedRingSets[0], rm1, alk1) &&
                traceSimpleAlkylBranchFrom(nIdxListPY[1], matchedRingSets[1], rm2, alk2) &&
                alk1 == alk2) {
                int clBisRm = indigoClone(mol);
                if (clBisRm >= 0) {
                    std::vector<int> allRm;
                    allRm.insert(allRm.end(), rm1.begin(), rm1.end());
                    allRm.insert(allRm.end(), rm2.begin(), rm2.end());
                    int cN1 = indigoGetAtom(clBisRm, nIdxListPY[0]);
                    int cN2 = indigoGetAtom(clBisRm, nIdxListPY[1]);
                    if (cN1 >= 0 && cN2 >= 0) {
                        indigoSetCharge(cN1, 0); indigoFree(cN1);
                        indigoSetCharge(cN2, 0); indigoFree(cN2);
                        indigoRemoveAtoms(clBisRm, static_cast<int>(allRm.size()), allRm.data());
                        if (indigoCountComponents(clBisRm) == 1) {
                            compactIndigoMol(clBisRm);
                            indigoAromatize(clBisRm);
                            IupacResult neutBisRm = IupacNamer::generateName(clBisRm);
                            indigoFree(clBisRm);
                            if (neutBisRm.success) {
                                QString nm = neutBisRm.name;
                                static const QRegularExpression rePyrSub(QStringLiteral("(?<!iso)(quinolin|pyridin)-(\\d+)-yl(?=\\)|\\]|\\}|[^a-z0-9]|$)"));
                                int cnt = 0;
                                auto mIt = rePyrSub.globalMatch(nm);
                                while (mIt.hasNext()) { mIt.next(); cnt++; }
                                const bool hasBis = nm.contains("bis(") || nm.contains("bis[") || nm.contains("bis{");
                                if (cnt == 2 || (cnt == 1 && hasBis)) {
                                    nm.replace(rePyrSub, QString("1-%1\\1-1-ium-\\2-yl").arg(alk1));
                                    if (hasBalancedDelimiters(nm)) {
                                        freeAzHandles();
                                        outRes = {true, nm, ""};
                                        return true;
                                    }
                                }
                            }
                        } else {
                            indigoFree(clBisRm);
                        }
                    } else {
                        if (cN1 >= 0) indigoFree(cN1);
                        if (cN2 >= 0) indigoFree(cN2);
                        indigoFree(clBisRm);
                    }
                }
            }
        }
        freeAzHandles();
        return false;
    }

    std::set<int> aromRingIndices;
    int aromRingBonds = 0, exoAtomIdx = -1, exoAtomCount = 0;
    bool nInAromRing = false;
    int sssrItPY = indigoIterateSSSR(mol);
    if (sssrItPY >= 0) {
        int rM = 0;
        while ((rM = indigoNext(sssrItPY)) != 0) {
            std::set<int> rIdxSet;
            int rAIt = indigoIterateAtoms(rM);
            if (rAIt >= 0) {
                int ra = 0;
                while ((ra = indigoNext(rAIt)) != 0) {
                    rIdxSet.insert(indigoIndex(ra));
                    indigoFree(ra);
                }
                indigoFree(rAIt);
            }
            if ((rIdxSet.size() == 5 || rIdxSet.size() == 6) && rIdxSet.count(nIdxPY)) {
                bool allArom = true;
                for (int idx : rIdxSet) {
                    int a = indigoGetAtom(mol, idx);
                    if (a >= 0) {
                        int nIt = indigoIterateNeighbors(a);
                        if (nIt >= 0) {
                            int nei = 0;
                            while ((nei = indigoNext(nIt)) != 0) {
                                if (rIdxSet.count(indigoIndex(nei))) {
                                    int bh = indigoBond(nei);
                                    if (bh >= 0) {
                                        if (indigoBondOrder(bh) != 4) allArom = false;
                                        indigoFree(bh);
                                    }
                                }
                                indigoFree(nei);
                            }
                            indigoFree(nIt);
                        }
                        indigoFree(a);
                    }
                }
                if (allArom) {
                    nInAromRing = true;
                    aromRingIndices = rIdxSet;
                }
            }
            indigoFree(rM);
        }
        indigoFree(sssrItPY);
    }

    if (nInAromRing && indigoCountImplicitHydrogens(nPosPY) == 0) {
        int ringNCount = 0, ringOCount = 0, ringSCount = 0;
        bool nBondedToOS = false;
        bool nBondedToN = false;
        for (int idx : aromRingIndices) {
            int a = indigoGetAtom(mol, idx);
            if (a >= 0) {
                int z = indigoAtomicNumber(a);
                if (z == 7) ringNCount++;
                else if (z == 8) ringOCount++;
                else if (z == 16) ringSCount++;
                indigoFree(a);
            }
        }
        const int ringOSCount = ringOCount + ringSCount;
        int nIt = indigoIterateNeighbors(nPosPY);
        if (nIt >= 0) {
            int nei = 0;
            while ((nei = indigoNext(nIt)) != 0) {
                int ni = indigoIndex(nei);
                int nz = indigoAtomicNumber(nei);
                int bh = indigoBond(nei);
                int ord = bh >= 0 ? indigoBondOrder(bh) : 0;
                if (bh >= 0) indigoFree(bh);
                if (aromRingIndices.count(ni) && ord == 4) {
                    aromRingBonds++;
                    if (nz == 8 || nz == 16) nBondedToOS = true;
                    if (nz == 7) nBondedToN = true;
                } else if (!aromRingIndices.count(ni) && ord == 1 && nz != 1) {
                    exoAtomCount++;
                    if (exoAtomIdx == -1) exoAtomIdx = ni;
                } else {
                    exoAtomCount += 99;
                }
                indigoFree(nei);
            }
            indigoFree(nIt);
        }

        if (aromRingBonds == 2 && exoAtomCount == 1 && exoAtomIdx != -1) {
            int exoDeg = 0;
            int eA = indigoGetAtom(mol, exoAtomIdx);
            if (eA >= 0) {
                int eIt = indigoIterateNeighbors(eA);
                if (eIt >= 0) {
                    int en = 0;
                    while ((en = indigoNext(eIt)) != 0) {
                        if (indigoAtomicNumber(en) != 1) exoDeg++;
                        indigoFree(en);
                    }
                    indigoFree(eIt);
                }
                indigoFree(eA);
            }
            const bool nIsAttachToScaffold = (exoDeg >= 2);
            const int netChg = 1 - static_cast<int>(oIdxListPY.size());
            const QString netSuffix = (netChg < 0) ? QString("(%1-)").arg(-netChg) : QString();

            QString ringSubAlt;
            if (aromRingIndices.size() == 6 && ringNCount == 1 && ringOSCount == 0) {
                ringSubAlt = QStringLiteral("pyridin|quinolin|isoquinolin");
            } else if (aromRingIndices.size() == 5 && ringNCount == 2 && ringOSCount == 0) {
                ringSubAlt = nBondedToN ? QStringLiteral("pyrazol|1,2-diazol") : QStringLiteral("imidazol|1,3-diazol");
            } else if (aromRingIndices.size() == 5 && ringNCount == 3 && ringOSCount == 0) {
                ringSubAlt = QStringLiteral("1,2,3-triazol|1,2,4-triazol|1,3,4-triazol");
            } else if (aromRingIndices.size() == 5 && ringNCount == 1 && ringSCount == 1 && ringOCount == 0) {
                ringSubAlt = QStringLiteral("thiazol");
            } else if (aromRingIndices.size() == 5 && ringNCount == 1 && ringOCount == 1 && ringSCount == 0) {
                ringSubAlt = QStringLiteral("oxazol");
            }

            int clonedPY = indigoClone(mol);
            if (clonedPY >= 0) {
                int nClone = indigoGetAtom(clonedPY, nIdxPY);
                bool oOk = true;
                for (int oi : oIdxListPY) {
                    int oCl = indigoGetAtom(clonedPY, oi);
                    if (oCl < 0) { oOk = false; break; }
                    indigoSetCharge(oCl, 0);
                    indigoFree(oCl);
                }
                if (nClone >= 0 && oOk) {
                    indigoSetCharge(nClone, 0);
                    indigoFree(nClone);
                    indigoAromatize(clonedPY);
                    IupacResult neutPY = IupacNamer::generateName(clonedPY);
                    if (neutPY.success) {
                        QString nm = aromZwitterion ? applyOxyAcidAnionList(clonedPY, neutPY.name, oIdxListPY)
                                                    : neutPY.name;
                        if (!nm.isEmpty()) {
                            if (!aromZwitterion && ringNCount == 1) {
                                if (aromRingIndices.size() == 6 && ringOSCount == 0) {
                                    if (nm.endsWith("pyridine")) {
                                        nm.chop(1);
                                        indigoFree(clonedPY); freeAzHandles();
                                        outRes = {true, nm + "-1-ium", ""};
                                        return true;
                                    }
                                    if (nm.endsWith("quinoline") && !nm.endsWith("isoquinoline")) {
                                        nm.chop(1);
                                        indigoFree(clonedPY); freeAzHandles();
                                        outRes = {true, nm + "-1-ium", ""};
                                        return true;
                                    }
                                    if (nm.endsWith("isoquinoline")) {
                                        nm.chop(1);
                                        indigoFree(clonedPY); freeAzHandles();
                                        outRes = {true, nm + "-2-ium", ""};
                                        return true;
                                    }
                                    if (nm.endsWith("phenanthridine")) {
                                        nm.chop(1);
                                        indigoFree(clonedPY); freeAzHandles();
                                        outRes = {true, nm + "-5-ium", ""};
                                        return true;
                                    }
                                    if (nm.endsWith("acridine")) {
                                        nm.chop(1);
                                        indigoFree(clonedPY); freeAzHandles();
                                        outRes = {true, nm + "-10-ium", ""};
                                        return true;
                                    }
                                }
                                if (aromRingIndices.size() == 5 && ringOSCount == 1 &&
                                    (nm.endsWith("thiazole") || nm.endsWith("oxazole"))) {
                                    nm.chop(1);
                                    const int nLoc = nBondedToOS ? 2 : 3;
                                    indigoFree(clonedPY); freeAzHandles();
                                    outRes = {true, nm + QString("-%1-ium").arg(nLoc), ""};
                                    return true;
                                }
                            }
                            if (nIsAttachToScaffold && !ringSubAlt.isEmpty() &&
                                (aromZwitterion || (!nm.endsWith("amine") && !nm.endsWith("aniline")))) {
                                QRegularExpression reSub(QString(
                                    "(%1)-(\\d+)-yl(?=methyl|ethyl|propyl|butyl|\\)|\\]|\\}|[^a-z0-9]|$)").arg(ringSubAlt));
                                auto it = reSub.globalMatch(nm);
                                if (it.hasNext()) {
                                    auto m = it.next();
                                    if (!it.hasNext()) {
                                        const QString stem = m.captured(1);
                                        const QString ylLoc = m.captured(2);
                                        QString nLoc = ylLoc;
                                        if (stem == "thiazol" || stem == "oxazol") {
                                            nLoc = nBondedToOS ? QStringLiteral("2") : QStringLiteral("3");
                                        } else if (stem == "isoquinolin") {
                                            nLoc = QStringLiteral("2");
                                        } else if (stem == "quinolin" || stem == "pyridin") {
                                            nLoc = QStringLiteral("1");
                                        }
                                        const bool locSafe = (!nm.endsWith("ol") || (ringNCount == 1 && (stem == "thiazol" || stem == "oxazol" || stem == "pyridin" || stem == "quinolin" || stem == "isoquinolin")));
                                        if (locSafe) {
                                            QString rep = QString("%1-%2-ium-%3-yl").arg(stem, nLoc, ylLoc);
                                            nm.replace(m.capturedStart(), m.capturedLength(), rep);
                                            indigoFree(clonedPY); freeAzHandles();
                                            outRes = {true, nm + netSuffix, ""};
                                            return true;
                                        }
                                    }
                                }
                            }
                        }
                    }
                    indigoFree(clonedPY);
                } else {
                    if (nClone >= 0) indigoFree(nClone);
                    indigoFree(clonedPY);
                }
            }

            // Fallback A: N-methyl/ethyl substituted 6-membered mono-aza ring attached at another ring atom (e.g. CEFTAROLINE).
            if (exoDeg == 1 && aromRingIndices.size() == 6 && ringNCount == 1 && ringOSCount == 0) {
                std::vector<int> rmAlk;
                QString alkNm;
                if (traceSimpleAlkylBranchFrom(nIdxPY, aromRingIndices, rmAlk, alkNm)) {
                    int clRm = indigoClone(mol);
                    if (clRm >= 0) {
                        int nCl = indigoGetAtom(clRm, nIdxPY);
                        if (nCl >= 0) {
                            indigoSetCharge(nCl, 0);
                            indigoFree(nCl);
                            indigoRemoveAtoms(clRm, static_cast<int>(rmAlk.size()), rmAlk.data());
                            if (indigoCountComponents(clRm) == 1) {
                                std::vector<int> postOIdx = collectPostRemovalONegAndNeutralize(clRm);
                                if (postOIdx.size() == oIdxListPY.size()) {
                                    indigoAromatize(clRm);
                                    IupacResult nRm = IupacNamer::generateName(clRm);
                                    if (nRm.success) {
                                        QString nm = aromZwitterion ? applyOxyAcidAnionList(clRm, nRm.name, postOIdx)
                                                                    : nRm.name;
                                    if (!nm.isEmpty()) {
                                        static const QRegularExpression rePyr(QStringLiteral(
                                            "(pyridin|quinolin|isoquinolin)-(\\d+)-yl(?=\\)|\\]|\\}|[^a-z0-9]|$)"));
                                        auto it = rePyr.globalMatch(nm);
                                        if (it.hasNext()) {
                                            auto m = it.next();
                                            if (!it.hasNext()) {
                                                const QString stem = m.captured(1);
                                                const QString ylLoc = m.captured(2);
                                                const QString nLoc = (stem == "isoquinolin") ? QStringLiteral("2") : QStringLiteral("1");
                                                const QString rep = QString("%1-%2%3-%1-ium-%4-yl").arg(nLoc, alkNm, stem, ylLoc);
                                                nm.replace(m.capturedStart(), m.capturedLength(), rep);
                                                if (hasBalancedDelimiters(nm)) {
                                                    indigoFree(clRm); freeAzHandles();
                                                    outRes = {true, nm + netSuffix, ""};
                                                    return true;
                                                }
                                            }
                                        }
                                    }
                                }
                                }
                            }
                        } else if (nCl >= 0) {
                            indigoFree(nCl);
                        }
                        indigoFree(clRm);
                    }
                }
            }

            // Fallback A2: Standalone 5-membered N-alkylated heteroaromatic azolium (e.g. 1,3-dialkylimidazolium, N-alkylthiazolium).
            if (singleAromCat && aromRingIndices.size() == 5 &&
                ((ringNCount == 2 && ringOSCount == 0 && !nBondedToN) || (ringNCount == 1 && ringOSCount == 1))) {
                std::vector<int> rmAlk5;
                QString alkNm5;
                if (traceSimpleAlkylBranchFrom(nIdxPY, aromRingIndices, rmAlk5, alkNm5, 8)) {
                    int clRm5 = indigoClone(mol);
                    if (clRm5 >= 0) {
                        indigoDearomatize(clRm5);
                        int nCl5 = indigoGetAtom(clRm5, nIdxPY);
                        if (nCl5 >= 0) {
                            indigoSetCharge(nCl5, 0);
                            indigoFree(nCl5);
                            indigoRemoveAtoms(clRm5, static_cast<int>(rmAlk5.size()), rmAlk5.data());
                            compactIndigoMol(clRm5);
                            indigoFoldHydrogens(clRm5);
                            if (indigoCountComponents(clRm5) == 1) {
                                indigoAromatize(clRm5);
                                IupacResult nRm5 = IupacNamer::generateName(clRm5);
                                if (nRm5.success) {
                                    if (ringNCount == 2 && ringOSCount == 0) {
                                        static const QRegularExpression reIm(QStringLiteral("^1-(.+?)imidazole$"));
                                        auto imM = reIm.match(nRm5.name);
                                        if (imM.hasMatch()) {
                                            QString r1 = imM.captured(1);
                                            if (r1.startsWith('(') && r1.endsWith(')')) r1 = r1.mid(1, r1.length() - 2);
                                            QString r2 = alkNm5;
                                            auto wrapR = [](const QString &s) -> QString {
                                                return (s.contains('-') || s.contains('(') || s.contains('['))
                                                    ? wrapComplexTokenForInsertion(s) : s;
                                            };
                                            QString outNm;
                                            if (r1 == r2) {
                                                const bool isCplx = r1.contains('-') || r1.contains('(') || r1.contains('[');
                                                outNm = isCplx
                                                    ? QString("1,3-bis%1-1H-imidazol-3-ium").arg(wrapR(r1))
                                                    : QString("1,3-di%1-1H-imidazol-3-ium").arg(r1);
                                            } else {
                                                const QString k1 = alphabetizationKey(r1).toLower();
                                                const QString k2 = alphabetizationKey(r2).toLower();
                                                QString a = r1, b = r2;
                                                if (k2 < k1 || (k2 == k1 && r2 < r1)) std::swap(a, b);
                                                outNm = QString("1-%1-3-%2-1H-imidazol-3-ium").arg(wrapR(a), wrapR(b));
                                            }
                                            if (hasBalancedDelimiters(outNm)) {
                                                indigoFree(clRm5); freeAzHandles();
                                                outRes = {true, outNm, ""};
                                                return true;
                                            }
                                        }
                                    } else if (ringNCount == 1 && ringOSCount == 1 &&
                                               (nRm5.name.endsWith("thiazole") || nRm5.name.endsWith("oxazole"))) {
                                        const QString stem = nRm5.name.endsWith("thiazole")
                                            ? QStringLiteral("thiazole") : QStringLiteral("oxazole");
                                        const int nLoc = nBondedToOS ? 2 : 3;
                                        const int stemStart = nRm5.name.length() - stem.length();
                                        QString ins = insertSubstituentSortedInSpan(
                                            nRm5.name, 0, stemStart, QString("%1-%2").arg(nLoc).arg(alkNm5));
                                        if (!ins.isEmpty() && ins.endsWith('e')) {
                                            ins.chop(1);
                                            ins += QString("-%1-ium").arg(nLoc);
                                            if (hasBalancedDelimiters(ins)) {
                                                indigoFree(clRm5); freeAzHandles();
                                                outRes = {true, ins, ""};
                                                return true;
                                            }
                                        }
                                    }
                                }
                            }
                        } else {
                            if (nCl5 >= 0) indigoFree(nCl5);
                        }
                        indigoFree(clRm5);
                    }
                }
            }

            // Fallback B: Bridgehead aromatic [n+] in polycyclic fused/bridged system (e.g. BERBERINE).
            if (singleAromCat && nIsAttachToScaffold && indigoCountSSSR(mol) >= 3) {
                int clC = indigoClone(mol);
                int clN = indigoClone(mol);
                if (clC >= 0 && clN >= 0) {
                    int nC = indigoGetAtom(clC, nIdxPY);
                    if (nC >= 0) {
                        indigoResetAtom(nC, "C");
                        indigoSetCharge(nC, 0);
                        indigoFree(nC);
                    }
                    indigoAromatize(clC);
                    IupacResult resC = IupacNamer::generateName(clC);
                    indigoFree(clC);

                    indigoDearomatize(clN);
                    int nN = indigoGetAtom(clN, nIdxPY);
                    if (nN >= 0) {
                        int bIt = indigoIterateNeighbors(nN);
                        if (bIt >= 0) {
                            int bn = 0;
                            while ((bn = indigoNext(bIt)) != 0) {
                                int bh = indigoBond(bn);
                                if (bh >= 0) {
                                    if (indigoBondOrder(bh) == 2) {
                                        indigoSetBondOrder(bh, 1);
                                        indigoFree(bh);
                                        indigoFree(bn);
                                        break;
                                    }
                                    indigoFree(bh);
                                }
                                indigoFree(bn);
                            }
                            indigoFree(bIt);
                        }
                        indigoSetCharge(nN, 0);
                        indigoFree(nN);
                    }
                    IupacResult resN = IupacNamer::generateName(clN);
                    indigoFree(clN);

                    if (resC.success && resN.success) {
                        static const QRegularExpression reBracket(QStringLiteral("(?:bi|tri|tetra|penta|hexa|hepta|octa|nona)cyclo(\\[[^\\]]+\\])"));
                        auto bmC = reBracket.match(resC.name);
                        auto bmN = reBracket.match(resN.name);
                        static const QRegularExpression reAzaPoly(QStringLiteral(
                            "(?:^|(?<=[-\\(\\[\\{]))(\\d+)-aza(?=(?:[a-z]+)?(?:bi|tri|tetra|penta|hexa|hepta|octa|nona)cyclo\\[)"));
                        auto amIt = reAzaPoly.globalMatch(resN.name);
                        if (bmC.hasMatch() && bmN.hasMatch() && bmC.captured(1) == bmN.captured(1) && amIt.hasNext()) {
                            auto am = amIt.next();
                            if (!amIt.hasNext()) {
                                const QString nLoc = am.captured(1);
                                QString nmOut = resC.name;
                                static const QRegularExpression rePolyStem(QStringLiteral("(?:bi|tri|tetra|penta|hexa|hepta|octa|nona)cyclo\\["));
                                auto pm = rePolyStem.match(nmOut);
                                if (pm.hasMatch()) {
                                    const int ins = pm.capturedStart();
                                    const QString leadDash = (ins > 0 && nmOut[ins - 1] != '-' && nmOut[ins - 1] != '(' && nmOut[ins - 1] != '[')
                                                                 ? QStringLiteral("-") : QString();
                                    nmOut.insert(ins, QString("%1%2-azonia").arg(leadDash, nLoc));
                                    if (hasBalancedDelimiters(nmOut)) {
                                        freeAzHandles();
                                        outRes = {true, nmOut, ""};
                                        return true;
                                    }
                                }
                            }
                        }
                    }
                } else {
                    if (clC >= 0) indigoFree(clC);
                    if (clN >= 0) indigoFree(clN);
                }
            }
        }
    }

    freeAzHandles();
    return false;
}

bool tryNameProtonatedAmineZwitterion(int mol, IupacResult &outRes) {
    if (indigoCountComponents(mol) != 1) return false;

    int netCharge = 0;
    int posIdx = -1, negIdx = -1;
    int posCount = 0, negCount = 0;
    bool hasBad = false;
    int posHeavyDeg = 0, posTotalH = 0;
    bool posAromatic = false;

    int it = indigoIterateAtoms(mol);
    if (it < 0) return false;
    int ah = 0;
    while ((ah = indigoNext(it)) != 0) {
        int rad = 0;
        if (indigoGetRadicalElectrons(ah, &rad) == 1 && rad > 0) hasBad = true;
        if (indigoIsotope(ah) > 0) hasBad = true;
        int chg = 0;
        indigoGetCharge(ah, &chg);
        netCharge += chg;
        if (chg != 0 && !isExemptDipolarChargeAtom(ah)) {
            int z = indigoAtomicNumber(ah);
            if (chg == 1 && z == 7) {
                posCount++;
                posIdx = indigoIndex(ah);
                int impH = indigoCountImplicitHydrogens(ah);
                int expH = 0;
                int nIt = indigoIterateNeighbors(ah);
                if (nIt >= 0) {
                    int nb = 0;
                    while ((nb = indigoNext(nIt)) != 0) {
                        if (indigoAtomicNumber(nb) == 1) {
                            expH++;
                        } else {
                            posHeavyDeg++;
                            int bh = indigoBond(nb);
                            if (bh >= 0) {
                                if (indigoBondOrder(bh) == 4) posAromatic = true;
                                indigoFree(bh);
                            }
                        }
                        indigoFree(nb);
                    }
                    indigoFree(nIt);
                }
                posTotalH = impH + expH;
            } else if (chg == -1 && z == 8 && isOxyAcidAnionOxygen(ah)) {
                negCount++;
                negIdx = indigoIndex(ah);
            } else {
                hasBad = true;
            }
        }
        indigoFree(ah);
    }
    indigoFree(it);

    if (hasBad || netCharge != 0 || posCount != 1 || negCount != 1 ||
        posIdx < 0 || negIdx < 0 || posAromatic || posTotalH < 1) {
        return false;
    }

    int posRingSize = 0;
    if (posHeavyDeg == 2 && posTotalH == 2) {
        int sssrIt = indigoIterateSSSR(mol);
        if (sssrIt >= 0) {
            int rObj = 0;
            while ((rObj = indigoNext(sssrIt)) != 0) {
                std::vector<int> rAtoms;
                int rIt = indigoIterateAtoms(rObj);
                bool hasPos = false;
                if (rIt >= 0) {
                    int ra = 0;
                    while ((ra = indigoNext(rIt)) != 0) {
                        int rIdx = indigoIndex(ra);
                        rAtoms.push_back(rIdx);
                        if (rIdx == posIdx) hasPos = true;
                        indigoFree(ra);
                    }
                    indigoFree(rIt);
                }
                if (hasPos) posRingSize = static_cast<int>(rAtoms.size());
                indigoFree(rObj);
            }
            indigoFree(sssrIt);
        }
    }

    int cl = indigoClone(mol);
    if (cl < 0) return false;
    int pCl = indigoGetAtom(cl, posIdx);
    int nCl = indigoGetAtom(cl, negIdx);
    if (pCl < 0 || nCl < 0) {
        if (pCl >= 0) indigoFree(pCl);
        if (nCl >= 0) indigoFree(nCl);
        indigoFree(cl);
        return false;
    }
    indigoSetCharge(pCl, 0);
    indigoSetCharge(nCl, 0);
    indigoFree(pCl);
    indigoFree(nCl);
    compactIndigoMol(cl);
    indigoFoldHydrogens(cl);
    indigoAromatize(cl);
    IupacResult neutRes = IupacNamer::generateName(cl);
    indigoFree(cl);
    if (!neutRes.success) return false;

    QString an = neutralAcidOrAlcoholToAnionName(neutRes.name, 1);
    if (an.isEmpty() || an == neutRes.name) return false;

    if (posHeavyDeg == 1 && posTotalH == 3) {
        static const QRegularExpression reAm(QStringLiteral("(?<![a-z])amino(?!oxy|carbonyl|sulfonyl)"));
        auto mIt = reAm.globalMatch(an);
        if (!mIt.hasNext()) return false;
        auto m = mIt.next();
        if (mIt.hasNext()) return false;
        an.replace(m.capturedStart(), m.capturedLength(), QStringLiteral("azaniumyl"));
        if (!hasBalancedDelimiters(an)) return false;
        outRes = {true, an, ""};
        return true;
    }

    if (posHeavyDeg == 2 && posTotalH == 2 && posRingSize >= 4 && posRingSize <= 6) {
        static const QRegularExpression reCycAm(QStringLiteral(
            "(azetidin|pyrrolidin|piperidin)e-(\\d+)-(carboxylate|sulfonate|phosphonate)$"));
        auto cm = reCycAm.match(an);
        if (cm.hasMatch()) {
            const QString rep = QString("%1-1-ium-%2-%3").arg(cm.captured(1), cm.captured(2), cm.captured(3));
            an.replace(cm.capturedStart(), cm.capturedLength(), rep);
            if (!hasBalancedDelimiters(an)) return false;
            outRes = {true, an, ""};
            return true;
        }
    }

    return false;
}

bool tryNameGeneralOrganicSalt(int mol, IupacResult &outRes) {
    const int nComp = indigoCountComponents(mol);
    if (nComp < 2) return false;

    int totalCharge = 0;
    bool anyCarbon = false;
    std::map<QString, int> cationCounts;
    std::map<QString, int> anionCounts;

    static const QRegularExpression reTailCharge(QStringLiteral("\\(\\d+[+-]\\)$"));

    for (int ci = 0; ci < nComp; ++ci) {
        int comp = indigoComponent(mol, ci);
        if (comp < 0) return false;
        int cloned = indigoClone(comp);
        indigoFree(comp);
        if (cloned < 0) return false;

        int compCharge = 0;
        int heavyCount = 0;
        int soleHeavyZ = 0;
        int soleTotalH = 0;
        bool compHasCarbon = false;
        bool compBad = false;

        int it = indigoIterateAtoms(cloned);
        if (it >= 0) {
            int ah = 0;
            while ((ah = indigoNext(it)) != 0) {
                int rad = 0;
                if (indigoGetRadicalElectrons(ah, &rad) == 1 && rad > 0) compBad = true;
                if (indigoIsotope(ah) > 0) compBad = true;
                int z = indigoAtomicNumber(ah);
                if (z != 1) {
                    heavyCount++;
                    soleHeavyZ = z;
                    if (z == 6) { compHasCarbon = true; anyCarbon = true; }
                    int impH = indigoCountImplicitHydrogens(ah);
                    int expH = 0;
                    int nIt = indigoIterateNeighbors(ah);
                    if (nIt >= 0) {
                        int nb = 0;
                        while ((nb = indigoNext(nIt)) != 0) {
                            if (indigoAtomicNumber(nb) == 1) expH++;
                            indigoFree(nb);
                        }
                        indigoFree(nIt);
                    }
                    soleTotalH = impH + expH;
                }
                int chg = 0;
                indigoGetCharge(ah, &chg);
                compCharge += chg;
                indigoFree(ah);
            }
            indigoFree(it);
        } else {
            compBad = true;
        }

        if (compBad || compCharge == 0) {
            indigoFree(cloned);
            return false;
        }
        Q_UNUSED(compHasCarbon);
        totalCharge += compCharge;

        QString compName;
        if (heavyCount == 1 && soleHeavyZ == 7 && compCharge == 1 && soleTotalH == 4) {
            compName = QStringLiteral("ammonium");
            indigoFree(cloned);
        } else {
            indigoAromatize(cloned);
            IupacResult res = IupacNamer::generateName(cloned);
            indigoFree(cloned);
            if (!res.success || res.name.isEmpty()) return false;
            compName = res.name;
            compName.remove(reTailCharge);
        }

        if (compCharge > 0) cationCounts[compName]++;
        else anionCounts[compName]++;
    }

    if (totalCharge != 0 || !anyCarbon || cationCounts.empty() || anionCounts.empty()) {
        return false;
    }

    auto complexSaltMultiPrefix = [](int k) -> QString {
        switch (k) {
            case 2: return QStringLiteral("bis");
            case 3: return QStringLiteral("tris");
            case 4: return QStringLiteral("tetrakis");
            case 5: return QStringLiteral("pentakis");
            case 6: return QStringLiteral("hexakis");
            default: return QString();
        }
    };

    auto formatIonGroup = [&](const std::map<QString, int> &counts) -> QStringList {
        std::vector<std::pair<QString, int>> items(counts.begin(), counts.end());
        std::sort(items.begin(), items.end(), [](const auto &a, const auto &b) {
            QString ka = alphabetizationKey(a.first).toLower();
            QString kb = alphabetizationKey(b.first).toLower();
            if (ka != kb) return ka < kb;
            return a.first < b.first;
        });
        QStringList words;
        for (const auto &kv : items) {
            const QString &nm = kv.first;
            const int cnt = kv.second;
            if (cnt == 1) {
                words << nm;
            } else {
                bool isSimpleWord = true;
                for (QChar ch : nm) {
                    if (!ch.isLetter() || !ch.isLower()) { isSimpleWord = false; break; }
                }
                if (isSimpleWord) {
                    QString mp = multPrefixForCount(cnt);
                    if (mp.isEmpty()) return QStringList();
                    words << (mp + nm);
                } else {
                    QString cp = complexSaltMultiPrefix(cnt);
                    if (cp.isEmpty()) return QStringList();
                    words << (cp + wrapComplexTokenForInsertion(nm));
                }
            }
        }
        return words;
    };

    QStringList catWords = formatIonGroup(cationCounts);
    QStringList anWords = formatIonGroup(anionCounts);
    if (catWords.isEmpty() || anWords.isEmpty()) return false;

    const QString fullName = catWords.join(' ') + QStringLiteral(" ") + anWords.join(' ');
    if (!hasBalancedDelimiters(fullName)) return false;
    outRes = {true, fullName, ""};
    return true;
}

