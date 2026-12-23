#include "IupacCoreInternal.h"
#include "NameAssembly.h"
#include <algorithm>

namespace iupac_core {

std::optional<IupacResult> iupacTryNamePhase27BicyclicVonBaeyer(const FusedRuntimeEnv &env, int ringCount) {
    int mol = env.mol;
    const Graph &g = env.g;
    const std::map<int, QChar> &stereoByGraphId = env.stereoByGraphId;
    const std::function<void()> &ensureStereo = env.ensureStereo;
    const std::vector<std::set<int>> &allSSSRRings = env.allSSSRRings;
    auto tryChainParentWithRingAndNSub = [&](const std::set<int> &sysNodes, const FunctionalGroupClassification &fgcIn, QString *outHardError = nullptr) -> QString { return iupacTryChainParentWithRingAndNSub(env, sysNodes, fgcIn, outHardError); };
    AtomLocantTrialGuard locTrial(mol);
    BicyclicPhase27State st;
    iupacPrepareBicyclicPhase27(env, ringCount, st);
    if (!st.active) return std::nullopt;
    if (st.earlyResult) {
        if (st.earlyResult->success) locTrial.commit();
        return *st.earlyResult;
    }
    const bool validPreconditions = st.validPreconditions;
    const bool bicyclicSkeletonValid = st.bicyclicSkeletonValid;
    const bool useBenzoSmallKekule = st.useBenzoSmallKekule;
    const bool allowSmall4RingAlkene = st.allowSmall4RingAlkene;
    const std::set<int> &ringUnionNodes = st.ringUnionNodes;
    const Graph &bg = useBenzoSmallKekule ? st.gBicycKek : env.g;
    const GroupType winningType = st.winningType;
    const std::set<int> &principalRingAtoms = st.principalRingAtoms;
    const std::set<int> &principalGroupCarbons = st.principalGroupCarbons;
    const std::vector<std::pair<int, QString>> &ringSubstituents = st.ringSubstituents;
    const std::set<int> &handledBicycBranchStereo = st.handledBicycBranchStereo;
    const std::set<std::pair<int, int>> &handledBicycBranchBonds = st.handledBicycBranchBonds;
    const std::map<std::pair<int, int>, QChar> &bicycBondCIP = st.bicycBondCIP;
    bool matched = true;
    IupacResult outRes = [&](bool &didMatch) -> IupacResult {
                if (bicyclicSkeletonValid && !validPreconditions) {
                    FunctionalGroupClassification fgc = iupacClassifyFunctionalGroupsImpl(ClassifyFGQuery{env.g, env.mol, ringUnionNodes, env.allSSSRRings, env.fg});
                    if (fgc.hasEarlyResult) return fgc.earlyResult;
                    

                    ParentChoice pChoice = selectSeniorParent(g, ringUnionNodes, allSSSRRings, fgc, true);
                    if (pChoice.kind == SeniorParentKind::CHAIN_PARENT) {
                        if (isChainParentWithRingSubstituentSupported(fgc.combinedWinner)) {
                            QString hardErr;
                            QString chainName = tryChainParentWithRingAndNSub(ringUnionNodes, fgc, &hardErr);
                            if (!chainName.isEmpty()) {
                                return {true, chainName, ""};
                            }
                            if (!hardErr.isEmpty()) {
                                return {false, "", hardErr};
                            }
                        }
                    }
                }

                if (validPreconditions) {
                    if (winningType != GroupType::NONE) {
                        auto hRes = checkPrincipalHeteroatomsUnsubstituted(g, principalGroupCarbons, winningType);
                        if (hRes.hasError) return {false, "", hRes.msg};
                    }
                    
                    BicyclicEvalResult evalRes = evaluateBicyclicSystem(bg, ringUnionNodes, ringSubstituents, principalRingAtoms);
                    if (evalRes.valid) {
                    if (true) {
                    if (true) {
                    if (true) {
                        int totalCarbons = evalRes.totalCarbons;
                        std::vector<int> lengths = evalRes.lengths;
                        QString root = chainRoot(totalCarbons);
                        if (root.isEmpty()) {
                            return {false, "", "Unsupported bicyclic ring size."};
                        }
                        
                        if (evalRes.bestCands.size() > 1 && molHasStereoOrCisTrans(mol)) ensureStereo();
                        NumberingCand best = pickCanonicalVonBaeyerCand(evalRes.bestCands, stereoByGraphId);


                                    std::map<QString, std::vector<int>> prefixLocantsMap;
                                    for (const auto &ns : best.namedSubs)
                                        prefixLocantsMap[ns.first].push_back(ns.second);

                                    struct PrefixGroup { QString baseName; QString formattedStr; };
                                    std::vector<PrefixGroup> pGroups;
                                    for (auto it = prefixLocantsMap.begin(); it != prefixLocantsMap.end(); ++it) {
                                        QString pName = it->first;
                                        std::vector<int> locs = it->second;
                                        std::sort(locs.begin(), locs.end());
                                        QStringList locStrs;
                                        for (int l : locs) locStrs.append(QString::number(l));
                                        QString pStr = locStrs.join(",");
                                        if (locs.size() > 1) pStr += "-" + multiPrefix((int)locs.size()) + pName;
                                        else pStr += "-" + pName;
                                        PrefixGroup pg; pg.baseName = pName; pg.formattedStr = pStr;
                                        pGroups.push_back(pg);
                                    }
                                    std::sort(pGroups.begin(), pGroups.end(),
                                        [](const PrefixGroup &a, const PrefixGroup &b){ return a.baseName.toLower() < b.baseName.toLower(); });

                                    QString prefixPart;
                                    if (!pGroups.empty()) {
                                        QStringList pStrs;
                                        for (const auto &pg : pGroups) pStrs.append(pg.formattedStr);
                                        prefixPart = pStrs.join("-");
                                    }

                                    std::map<int, std::vector<int>> locantsByZ;
                                    for (int n : ringUnionNodes) {
                                        if (g.nodes[n].atomicNumber != 6) {
                                            locantsByZ[g.nodes[n].atomicNumber].push_back(best.locantOf[n]);
                                        }
                                    }
                                    QString heteroPrefix = buildSkeletalReplacementPrefix(locantsByZ, false);
                                    if (!heteroPrefix.isEmpty()) {
                                        if (prefixPart.isEmpty()) prefixPart = heteroPrefix;
                                        else prefixPart = prefixPart + "-" + heteroPrefix;
                                    }

                                    std::vector<std::pair<int, int>> dbLocs = best.doubleBondLocants;
                                    std::vector<std::pair<int, int>> tbLocs = best.tripleBondLocants;

                                    if (lengths[2] == 0 && (!dbLocs.empty() || !tbLocs.empty()) && !useBenzoSmallKekule &&
                                        (!allowSmall4RingAlkene || !tbLocs.empty())) {
                                    } else {
                                        auto formatBondLoc = [](const std::pair<int, int> &p) -> QString {
                                            if (p.second - p.first == 1) return QString::number(p.first);
                                            return QString("%1(%2)").arg(p.first).arg(p.second);
                                        };

                                        QString infix;
                                        if (dbLocs.empty() && tbLocs.empty()) {
                                            infix = "ane";
                                        } else if (!dbLocs.empty() && tbLocs.empty()) {
                                            if (dbLocs.size() == 1) {
                                                infix = QString("-%1-ene").arg(formatBondLoc(dbLocs[0]));
                                            } else {
                                                root += "a";
                                                QStringList lStrs;
                                                for (const auto &p : dbLocs) lStrs.append(formatBondLoc(p));
                                                infix = QString("-%1-%2ene").arg(lStrs.join(","), multiPrefix(static_cast<int>(dbLocs.size())));
                                            }
                                        } else if (dbLocs.empty() && !tbLocs.empty()) {
                                            if (tbLocs.size() == 1) {
                                                infix = QString("-%1-yne").arg(formatBondLoc(tbLocs[0]));
                                            } else {
                                                root += "a";
                                                QStringList lStrs;
                                                for (const auto &p : tbLocs) lStrs.append(formatBondLoc(p));
                                                infix = QString("-%1-%2yne").arg(lStrs.join(","), multiPrefix(static_cast<int>(tbLocs.size())));
                                            }
                                        } else {
                                            if (dbLocs.size() > 1) root += "a";
                                            QStringList dStrs, tStrs;
                                            for (const auto &p : dbLocs) dStrs.append(formatBondLoc(p));
                                            for (const auto &p : tbLocs) tStrs.append(formatBondLoc(p));
                                            QString dPart = (dbLocs.size() > 1) ? QString("%1-%2en").arg(dStrs.join(","), multiPrefix(static_cast<int>(dbLocs.size()))) : QString("%1-en").arg(dStrs[0]);
                                            QString tPart = (tbLocs.size() > 1) ? QString("%1-%2yne").arg(tStrs.join(","), multiPrefix(static_cast<int>(tbLocs.size()))) : QString("%1-yne").arg(tStrs[0]);
                                            infix = QString("-%1-%2").arg(dPart, tPart);
                                        }

                                        QString sfxWithLocants;
                                        if (winningType != GroupType::NONE) {
                                            bool isExocyclic = (winningType == GroupType::ACID ||
                                                                winningType == GroupType::AMIDE ||
                                                                winningType == GroupType::THIOAMIDE ||
                                                                winningType == GroupType::HYDRAZIDE ||
                                                                winningType == GroupType::AMIDINE ||
                                                                winningType == GroupType::NITRILE ||
                                                                winningType == GroupType::ALDEHYDE ||
                                                                winningType == GroupType::ESTER);
                                            int pCount = static_cast<int>(best.principalLocants.size());
                                            if (isExocyclic) {
                                                QString sfx;
                                                if (winningType == GroupType::ACID) sfx = (pCount == 1) ? "carboxylic acid" : (multiPrefix(pCount) + "carboxylic acid");
                                                else if (winningType == GroupType::AMIDE) sfx = (pCount == 1) ? "carboxamide" : (multiPrefix(pCount) + "carboxamide");
                                                else if (winningType == GroupType::THIOAMIDE) sfx = (pCount == 1) ? "carbothioamide" : (multiPrefix(pCount) + "carbothioamide");
                                                else if (winningType == GroupType::HYDRAZIDE) sfx = (pCount == 1) ? "carbohydrazide" : (multiPrefix(pCount) + "carbohydrazide");
                                                else if (winningType == GroupType::AMIDINE) sfx = (pCount == 1) ? "carboximidamide" : (multiPrefix(pCount) + "carboximidamide");
                                                else if (winningType == GroupType::NITRILE) sfx = (pCount == 1) ? "carbonitrile" : (multiPrefix(pCount) + "carbonitrile");
                                                else if (winningType == GroupType::ALDEHYDE) sfx = (pCount == 1) ? "carbaldehyde" : (multiPrefix(pCount) + "carbaldehyde");
                                                else if (winningType == GroupType::ESTER) sfx = (pCount == 1) ? "carboxylate" : (multiPrefix(pCount) + "carboxylate");
                                                QStringList lStrs;
                                                for (int l : best.principalLocants) lStrs.append(QString::number(l));
                                                sfxWithLocants = QString("-%1-%2").arg(lStrs.join(","), sfx);
                                            } else {
                                                sfxWithLocants = principalGroupSuffix(winningType, totalCarbons, pCount, best.principalLocants, 0);
                                            }

                                            QChar checkC;
                                            for (QChar ch : sfxWithLocants) {
                                                if (ch.isLetter()) { checkC = ch; break; }
                                            }
                                            if (isVowel(checkC) && infix.endsWith('e')) {
                                                infix.chop(1);
                                            }
                                        }

                                        ensureStereo();
                                        std::map<int, QChar> mergedBicycStereo = stereoByGraphId;
                                        bool endoStereoOk = true;
                                        for (const auto &kv : bicycBondCIP) {
                                            if (handledBicycBranchBonds.count(kv.first)) continue;
                                            if (!ringUnionNodes.count(kv.first.first) ||
                                                !ringUnionNodes.count(kv.first.second)) {
                                                endoStereoOk = false;
                                                break;
                                            }
                                            bool inSmallRing = false;
                                            for (const auto &r : allSSSRRings) {
                                                if (r.size() < 8 && r.count(kv.first.first) && r.count(kv.first.second)) {
                                                    inSmallRing = true;
                                                    break;
                                                }
                                            }
                                            if (inSmallRing) continue;
                                            auto itU = best.locantOf.find(kv.first.first);
                                            auto itV = best.locantOf.find(kv.first.second);
                                            if (itU == best.locantOf.end() || itV == best.locantOf.end()) {
                                                endoStereoOk = false;
                                                break;
                                            }
                                            int targetNode = (itU->second < itV->second) ? kv.first.first : kv.first.second;
                                            if (mergedBicycStereo.count(targetNode)) {
                                                endoStereoOk = false;
                                                break;
                                            }
                                            mergedBicycStereo[targetNode] = kv.second;
                                        }
                                        if (endoStereoOk) {
                                            StereoResult stereoRes = formatStereoPrefix(
                                                mergedBicycStereo, best.locantOf, handledBicycBranchStereo);
                                            if (!stereoRes.ok) return {false, "", stereoRes.error};

                                            QString fullName = stereoRes.prefix + prefixPart + QString("bicyclo[%1.%2.%3]%4%5%6")
                                                .arg(lengths[0]).arg(lengths[1]).arg(lengths[2]).arg(root).arg(infix).arg(sfxWithLocants);

                                            iupacMergeCapturedParentLocants(mol, g, best.locantOf);
                                            return {true, fullName, ""};
                                        }
                                    }
                                }
                            }
                        }
                    }
                }
        didMatch = false;
        return {};
    }(matched);
    if (matched) {
        if (outRes.success) locTrial.commit();
        return outRes;
    }
    return std::nullopt;
}

} // namespace iupac_core
