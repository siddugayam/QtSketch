#include "IupacFusionInternal.h"
#include "NameAssembly.h"
#include <QStringList>
#include <algorithm>
#include <map>
#include <vector>

namespace iupac_fusion {

std::vector<RingSystemNameResult> nameBranchingFusionImpl(const FusionChainQuery &q) {
    BranchingFusionState st;
    std::vector<RingSystemNameResult> earlyOut;

    if (!setupAndClassifyBranchingRings(q, st, earlyOut)) return earlyOut;
    if (!prepareBranchingParentAndTree(q, st, earlyOut)) return earlyOut;
    if (!buildBranchingAttachedDescriptors(q, st, earlyOut)) return earlyOut;

    QStringList nameParts;
    for (int level = st.maxLevel; level >= 1; --level) {
        if (st.levelComponents[level].empty()) continue;

        std::map<QString, std::vector<AttachedComponent>> groupedComponents;
        for (const auto &comp : st.levelComponents[level]) {
            groupedComponents[comp.sortKey].push_back(comp);
        }

        QStringList levelParts;
        for (const auto &group : groupedComponents) {
            const QString &prefix = group.second.front().prefix;
            const auto &comps = group.second;
            if (comps.size() == 1) {
                levelParts.append(prefix + comps[0].locant);
            } else {
                QStringList contents;
                for (const auto &c : comps) {
                    QString locant = c.locant;
                    if (locant.startsWith('[') && locant.endsWith(']')) {
                        contents.append(locant.mid(1, locant.size() - 2));
                    } else {
                        contents.append(locant);
                    }
                }
                QString combinedLocant;
                const bool hasCompleteFirstOrderLocs = (level == 1) &&
                    std::all_of(contents.begin(), contents.end(), [](const QString &s) { return s.indexOf('-') > 0; });
                if (hasCompleteFirstOrderLocs) {
                    std::sort(contents.begin(), contents.end(), [](const QString &a, const QString &b) {
                        const QString la = a.mid(a.indexOf('-') + 1);
                        const QString lb = b.mid(b.indexOf('-') + 1);
                        return (la != lb) ? (la < lb) : (a < b);
                    });
                    for (int ci = 1; ci < contents.size(); ++ci) {
                        const int dashIdx = contents[ci].indexOf('-');
                        const QString primes(ci, QLatin1Char('\''));
                        QStringList parts = contents[ci].left(dashIdx).split(',');
                        for (QString &pt : parts) pt += primes;
                        contents[ci] = parts.join(',') + contents[ci].mid(dashIdx);
                    }
                    combinedLocant = "[" + contents.join(":") + "]";
                } else {
                    std::sort(contents.begin(), contents.end());
                    combinedLocant = (level == 1)
                        ? ("[" + contents.join(",") + "]")
                        : ("[" + contents.join(":") + "]");
                }
                levelParts.append(multiPrefix(static_cast<int>(comps.size())) + prefix + combinedLocant);
            }
        }
        for (const QString &part : levelParts) nameParts.append(part);
    }

    nameParts.append(st.parentBaseName);
    QString resultName = nameParts.join("");

    if (!st.collectedSubstituents.empty() || !st.principalRingAtomsSet.empty() ||
        !st.satModel.hydroNodes.empty() || (q.parentCtx && !q.parentCtx->nSubFragments.empty())) {
        std::map<QString, std::vector<QString>> prefixLocantsMap;
        for (const auto &sub : st.collectedSubstituents) {
            if (!st.periphNum.count(sub.first)) {
                return {RingSystemNameResult{false, "Failed to compute peripheral locant for substituent.", "", {}}};
            }
            prefixLocantsMap[sub.second].push_back(st.periphNum[sub.first]);
        }

        struct PrefixGroup { QString baseName; QString formattedStr; };
        std::vector<PrefixGroup> pGroups;
        for (auto it = prefixLocantsMap.begin(); it != prefixLocantsMap.end(); ++it) {
            std::vector<QString> locs = it->second;
            std::sort(locs.begin(), locs.end(), fusionLocantLess);
            QStringList locStrs;
            for (const QString &l : locs) locStrs.append(l);
            pGroups.push_back({alphabetizationKey(it->first), joinLocantsAndSubstituent(locStrs, it->first)});
        }
        if (q.parentCtx) {
            for (const auto &frag : q.parentCtx->nSubFragments) {
                pGroups.push_back({alphabetizationKey(frag.first), frag.second});
            }
        }
        std::sort(pGroups.begin(), pGroups.end(), [](const PrefixGroup &a, const PrefixGroup &b) {
            return a.baseName.toLower() < b.baseName.toLower();
        });

        QString prefixPart;
        if (!pGroups.empty()) {
            QStringList pStrs;
            for (const auto &pg : pGroups) pStrs.append(pg.formattedStr);
            prefixPart = pStrs.join("-");
        }

        QString hydroPrefix, ihPrefix;
        if (!st.satModel.hydroNodes.empty()) {
            std::vector<QString> hydroLocStrs;
            for (int node : st.satModel.hydroNodes) {
                if (!st.periphNum.count(node)) {
                    return {RingSystemNameResult{false, "Failed to compute peripheral locant for hydro-prefix.", "", {}}};
                }
                hydroLocStrs.push_back(st.periphNum[node]);
            }
            std::sort(hydroLocStrs.begin(), hydroLocStrs.end(), fusionLocantLess);

            if (hydroLocStrs.size() % 2 == 1) {
                QString bestIhLoc;
                for (int ihCand : st.satModel.indicatedHCandidates) {
                    if (!st.periphNum.count(ihCand)) continue;
                    QString l = st.periphNum.at(ihCand);
                    bool okInt = false;
                    l.toInt(&okInt);
                    if (okInt && std::find(hydroLocStrs.begin(), hydroLocStrs.end(), l) != hydroLocStrs.end()) {
                        if (bestIhLoc.isEmpty() || fusionLocantLess(l, bestIhLoc)) bestIhLoc = l;
                    }
                }
                if (bestIhLoc.isEmpty()) {
                    for (const QString &l : hydroLocStrs) {
                        bool okInt = false;
                        l.toInt(&okInt);
                        if (okInt && (bestIhLoc.isEmpty() || fusionLocantLess(l, bestIhLoc))) bestIhLoc = l;
                    }
                }
                if (!bestIhLoc.isEmpty()) {
                    auto itRm = std::find(hydroLocStrs.begin(), hydroLocStrs.end(), bestIhLoc);
                    if (itRm != hydroLocStrs.end()) hydroLocStrs.erase(itRm);
                    ihPrefix = bestIhLoc + "H-";
                }
            }

            if (!hydroLocStrs.empty()) {
                QString countWord = multiPrefix(static_cast<int>(hydroLocStrs.size()));
                if (countWord.isEmpty()) {
                    return {RingSystemNameResult{false, "Unsupported hydro-prefix position count.", "", {}}};
                }
                QStringList hydroLocQList;
                for (const QString &s : hydroLocStrs) hydroLocQList.append(s);
                hydroPrefix = hydroLocQList.join(",") + "-" + countWord + "hydro";
            }
        }

        if (!ihPrefix.isEmpty()) resultName = ihPrefix + resultName;
        if (!hydroPrefix.isEmpty()) {
            const QString hydroJoiner = (!resultName.isEmpty() && resultName[0].isDigit()) ? "-" : "";
            resultName = hydroPrefix + hydroJoiner + resultName;
        }
        if (!q.omitPrefixInBaseName && !prefixPart.isEmpty()) {
            QString sep = (!resultName.isEmpty() && resultName[0].isDigit()) ? "-" : "";
            resultName = prefixPart + sep + resultName;
        }

        if (q.parentCtx && !q.parentCtx->principalRingAtoms.empty() && !q.parentCtx->suffixWord.isEmpty()) {
            std::vector<QString> pLocStrs;
            for (int pNode : q.parentCtx->principalRingAtoms) {
                if (!st.periphNum.count(pNode)) {
                    return {RingSystemNameResult{false, "Failed to compute peripheral locant for principal group.", "", {}}};
                }
                QString locStr = st.periphNum[pNode];
                bool okInt = false;
                locStr.toInt(&okInt);
                if (!okInt) {
                    return {RingSystemNameResult{false, "Principal group on bridgehead atom of fused ring system is not supported.", "", {}}};
                }
                pLocStrs.push_back(locStr);
            }
            std::sort(pLocStrs.begin(), pLocStrs.end(), fusionLocantLess);
            QStringList pLocQList;
            for (const QString &s : pLocStrs) pLocQList.append(s);
            if (q.parentCtx->elideTerminalE && resultName.endsWith('e')) resultName.chop(1);
            resultName += "-" + pLocQList.join(",") + "-" + q.parentCtx->suffixWord;
        }
        if (q.parentCtx) {
            const QString estPfx = iupacResolveFusedEsterPrefix(*q.parentCtx, st.periphNum);
            if (!estPfx.isEmpty()) resultName = estPfx + " " + resultName;
        }
    }

    if (q.outHandledStereo) q.outHandledStereo->insert(st.branchingHandledStereo.begin(), st.branchingHandledStereo.end());
    if (q.outHandledBonds) q.outHandledBonds->insert(st.branchingHandledBonds.begin(), st.branchingHandledBonds.end());
    return {RingSystemNameResult{true, "", resultName, st.periphNum}};
}

} // namespace iupac_fusion
