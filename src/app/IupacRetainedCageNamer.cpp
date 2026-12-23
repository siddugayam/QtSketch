#include "IupacCoreInternal.h"
#include "NameAssembly.h"
#include <algorithm>

namespace iupac_core {

std::pair<bool, int> iupacRingSeniorityRank(const FusedRuntimeEnv &env, const std::set<int> &candRing) {
    const Graph &g = env.g;
    const std::map<int, GroupType> &carbonGroup = env.fgcSubScan->carbonGroup;
    const std::map<int, int> &carbonSulfonicAcid = env.fg.carbonSulfonicAcid;
    const std::map<int, int> &carbonSulfonamide = env.fg.carbonSulfonamide;
    const std::map<int, int> &carbonSulfonylHalide = env.fg.carbonSulfonylHalide;
    const std::map<int, int> &carbonSulfinylHalide = env.fg.carbonSulfinylHalide;
    const std::map<int, int> &carbonSulfinicAcid = env.fg.carbonSulfinicAcid;
    const std::map<int, int> &carbonSulfinamide = env.fg.carbonSulfinamide;
    const std::map<int, int> &carbonThiol = env.fg.carbonThiol;
    const std::map<int, int> &carbonSelenol = env.fg.carbonSelenol;
    const std::map<int, int> &carbonTellurol = env.fg.carbonTellurol;
    const std::map<int, int> &carbonBoronicAcid = env.fg.carbonBoronicAcid;
    const std::map<int, int> &carbonBorinicAcid = env.fg.carbonBorinicAcid;
    const std::map<int, int> &carbonPhosphonicAcid = env.fg.carbonPhosphonicAcid;
    const std::map<int, int> &carbonPhosphinicAcid = env.fg.carbonPhosphinicAcid;
    const std::map<int, int> &carbonPhosphonicDihalide = env.fg.carbonPhosphonicDihalide;
    const std::map<int, int> &carbonArsonicAcid = env.fg.carbonArsonicAcid;
    const std::map<int, int> &carbonArsinicAcid = env.fg.carbonArsinicAcid;
    const std::map<int, int> &carbonArsonicDihalide = env.fg.carbonArsonicDihalide;
    const std::map<int, int> &carbonStibonicAcid = env.fg.carbonStibonicAcid;
    const std::map<int, int> &carbonStibinicAcid = env.fg.carbonStibinicAcid;
    const std::map<int, int> &carbonPhosphine = env.fg.carbonPhosphine;
        bool hasHeteroOrExoDbl = false;
        int bestRank = 99;
        auto considerGroup = [&](GroupType gt) {
            if (gt == GroupType::NONE) return;
            int rk = groupSeniorityRank(gt);
            if (rk < bestRank) bestRank = rk;
        };
        for (int node : candRing) {
            if (g.nodes[node].atomicNumber != 6) hasHeteroOrExoDbl = true;
            if (carbonSulfonicAcid.count(node)) considerGroup(GroupType::SULFONIC_ACID);
            if (carbonSulfinicAcid.count(node)) considerGroup(GroupType::SULFINIC_ACID);
            if (carbonPhosphonicAcid.count(node)) considerGroup(GroupType::PHOSPHONIC_ACID);
            if (carbonPhosphinicAcid.count(node)) considerGroup(GroupType::PHOSPHINIC_ACID);
            if (carbonArsonicAcid.count(node)) considerGroup(GroupType::ARSONIC_ACID);
            if (carbonArsinicAcid.count(node)) considerGroup(GroupType::ARSINIC_ACID);
            if (carbonStibonicAcid.count(node)) considerGroup(GroupType::STIBONIC_ACID);
            if (carbonStibinicAcid.count(node)) considerGroup(GroupType::STIBINIC_ACID);
            if (carbonBoronicAcid.count(node)) considerGroup(GroupType::BORONIC_ACID);
            if (carbonBorinicAcid.count(node)) considerGroup(GroupType::BORINIC_ACID);
            if (carbonSulfonamide.count(node)) considerGroup(GroupType::SULFONAMIDE);
            if (carbonSulfinamide.count(node)) considerGroup(GroupType::SULFINAMIDE);
            if (carbonSulfonylHalide.count(node)) considerGroup(GroupType::SULFONYL_HALIDE);
            if (carbonSulfinylHalide.count(node)) considerGroup(GroupType::SULFINYL_HALIDE);
            if (carbonPhosphonicDihalide.count(node)) considerGroup(GroupType::PHOSPHONIC_DIHALIDE);
            if (carbonArsonicDihalide.count(node)) considerGroup(GroupType::ARSONIC_DIHALIDE);
            if (carbonThiol.count(node)) considerGroup(GroupType::THIOL);
            if (carbonSelenol.count(node)) considerGroup(GroupType::SELENOL);
            if (carbonTellurol.count(node)) considerGroup(GroupType::TELLUROL);
            if (carbonPhosphine.count(node)) considerGroup(GroupType::PHOSPHINE);
            auto it = carbonGroup.find(node);
            if (it != carbonGroup.end()) considerGroup(it->second);
            for (size_t j = 0; j < g.nodes[node].neighbors.size(); ++j) {
                int nei = g.nodes[node].neighbors[j];
                int order = g.nodes[node].bondOrders[j];
                int nz = g.nodes[nei].atomicNumber;
                if (!candRing.count(nei) && order >= 2 && (nz == 7 || nz == 8 || nz == 16)) {
                    hasHeteroOrExoDbl = true;
                }
                if (!candRing.count(nei)) {
                    auto itN = carbonGroup.find(nei);
                    if (itN != carbonGroup.end() && isExocyclicPrincipalCarbonOnRing(g, nei, itN->second, candRing)) {
                        considerGroup(itN->second);
                    }
                }
            }
        }
        return {hasHeteroOrExoDbl || (bestRank < 99), bestRank};
}

int iupacCountPrincipalGroupSites(const FusedRuntimeEnv &env, const std::set<int> &candRing, int targetRank) {
    const Graph &g = env.g;
    const std::map<int, GroupType> &carbonGroup = env.fgcSubScan->carbonGroup;
    const std::map<int, int> &carbonSulfonicAcid = env.fg.carbonSulfonicAcid;
    const std::map<int, int> &carbonSulfonamide = env.fg.carbonSulfonamide;
    const std::map<int, int> &carbonSulfonylHalide = env.fg.carbonSulfonylHalide;
    const std::map<int, int> &carbonSulfinylHalide = env.fg.carbonSulfinylHalide;
    const std::map<int, int> &carbonSulfinicAcid = env.fg.carbonSulfinicAcid;
    const std::map<int, int> &carbonSulfinamide = env.fg.carbonSulfinamide;
    const std::map<int, int> &carbonThiol = env.fg.carbonThiol;
    const std::map<int, int> &carbonSelenol = env.fg.carbonSelenol;
    const std::map<int, int> &carbonTellurol = env.fg.carbonTellurol;
    const std::map<int, int> &carbonBoronicAcid = env.fg.carbonBoronicAcid;
    const std::map<int, int> &carbonBorinicAcid = env.fg.carbonBorinicAcid;
    const std::map<int, int> &carbonPhosphonicAcid = env.fg.carbonPhosphonicAcid;
    const std::map<int, int> &carbonPhosphinicAcid = env.fg.carbonPhosphinicAcid;
    const std::map<int, int> &carbonPhosphonicDihalide = env.fg.carbonPhosphonicDihalide;
    const std::map<int, int> &carbonArsonicAcid = env.fg.carbonArsonicAcid;
    const std::map<int, int> &carbonArsinicAcid = env.fg.carbonArsinicAcid;
    const std::map<int, int> &carbonArsonicDihalide = env.fg.carbonArsonicDihalide;
    const std::map<int, int> &carbonStibonicAcid = env.fg.carbonStibonicAcid;
    const std::map<int, int> &carbonStibinicAcid = env.fg.carbonStibinicAcid;
    const std::map<int, int> &carbonPhosphine = env.fg.carbonPhosphine;
        if (targetRank >= 99) return 0;
        std::set<int> matchedAnchors;
        auto checkAndInsert = [&](int anchor, GroupType gt) {
            if (gt != GroupType::NONE && groupSeniorityRank(gt) == targetRank) {
                matchedAnchors.insert(anchor);
            }
        };
        for (int node : candRing) {
            if (carbonSulfonicAcid.count(node)) checkAndInsert(node, GroupType::SULFONIC_ACID);
            if (carbonSulfinicAcid.count(node)) checkAndInsert(node, GroupType::SULFINIC_ACID);
            if (carbonPhosphonicAcid.count(node)) checkAndInsert(node, GroupType::PHOSPHONIC_ACID);
            if (carbonPhosphinicAcid.count(node)) checkAndInsert(node, GroupType::PHOSPHINIC_ACID);
            if (carbonArsonicAcid.count(node)) checkAndInsert(node, GroupType::ARSONIC_ACID);
            if (carbonArsinicAcid.count(node)) checkAndInsert(node, GroupType::ARSINIC_ACID);
            if (carbonStibonicAcid.count(node)) checkAndInsert(node, GroupType::STIBONIC_ACID);
            if (carbonStibinicAcid.count(node)) checkAndInsert(node, GroupType::STIBINIC_ACID);
            if (carbonBoronicAcid.count(node)) checkAndInsert(node, GroupType::BORONIC_ACID);
            if (carbonBorinicAcid.count(node)) checkAndInsert(node, GroupType::BORINIC_ACID);
            if (carbonSulfonamide.count(node)) checkAndInsert(node, GroupType::SULFONAMIDE);
            if (carbonSulfinamide.count(node)) checkAndInsert(node, GroupType::SULFINAMIDE);
            if (carbonSulfonylHalide.count(node)) checkAndInsert(node, GroupType::SULFONYL_HALIDE);
            if (carbonSulfinylHalide.count(node)) checkAndInsert(node, GroupType::SULFINYL_HALIDE);
            if (carbonPhosphonicDihalide.count(node)) checkAndInsert(node, GroupType::PHOSPHONIC_DIHALIDE);
            if (carbonArsonicDihalide.count(node)) checkAndInsert(node, GroupType::ARSONIC_DIHALIDE);
            if (carbonThiol.count(node)) checkAndInsert(node, GroupType::THIOL);
            if (carbonSelenol.count(node)) checkAndInsert(node, GroupType::SELENOL);
            if (carbonTellurol.count(node)) checkAndInsert(node, GroupType::TELLUROL);
            if (carbonPhosphine.count(node)) checkAndInsert(node, GroupType::PHOSPHINE);
            auto it = carbonGroup.find(node);
            if (it != carbonGroup.end()) checkAndInsert(node, it->second);
            for (int nei : g.nodes[node].neighbors) {
                if (!candRing.count(nei)) {
                    auto itN = carbonGroup.find(nei);
                    if (itN != carbonGroup.end() && isExocyclicPrincipalCarbonOnRing(g, nei, itN->second, candRing)) {
                        checkAndInsert(nei, itN->second);
                    }
                }
            }
        }
        return static_cast<int>(matchedAnchors.size());
}

bool iupacTranslateDirectionOutputToGraph(const FusedRuntimeEnv &env, const FusedRingSystemInput &in,
                                          FusedRingSystemInput &out) {
    const std::map<int, int> &indigoToGraphIdx = env.indigoToGraphIdx;
        out = in;
        for (auto &ring : out.ringAtoms) {
            std::set<int> converted;
            for (int idx : ring) {
                auto it = indigoToGraphIdx.find(idx);
                if (it == indigoToGraphIdx.end()) return false;
                converted.insert(it->second);
            }
            ring = std::move(converted);
        }
        for (auto &cyc : out.ringDirectedCycles) {
            for (int &idx : cyc) {
                auto it = indigoToGraphIdx.find(idx);
                if (it == indigoToGraphIdx.end()) return false;
                idx = it->second;
            }
        }
        std::set<int> convInterior;
        for (int idx : out.interiorAtoms) {
            auto it = indigoToGraphIdx.find(idx);
            if (it != indigoToGraphIdx.end()) convInterior.insert(it->second);
        }
        out.interiorAtoms = std::move(convInterior);
        return true;
}

std::optional<IupacResult> iupacTryNamePhase26RetainedCage(const FusedRuntimeEnv &env, int ringCount) {
    int mol = env.mol;
    const Graph &g = env.g;
    const std::map<int, QChar> &stereoByGraphId = env.stereoByGraphId;
    const std::function<void()> &ensureStereo = env.ensureStereo;
    const std::set<int> &allSSSRNodes = env.allSSSRNodes;
    const std::vector<std::set<int>> &allSSSRRings = env.allSSSRRings;
    const std::map<int, std::vector<int>> &carbonAzide = env.fg.carbonAzide;
    auto tryChainParentWithRingAndNSub = [&](const std::set<int> &sysNodes, const FunctionalGroupClassification &fgcIn, QString *outHardError = nullptr) -> QString { return iupacTryChainParentWithRingAndNSub(env, sysNodes, fgcIn, outHardError); };
    bool matched = true;
    AtomLocantTrialGuard locGuard(mol);
    IupacResult outRes = [&](bool &didMatch) -> IupacResult {
    if ((ringCount == 3 && allSSSRNodes.size() == 10) || (ringCount == 5 && allSSSRNodes.size() == 8)) {
        RetainedCageResult cageRes = evaluateRetainedCageSystem(g, allSSSRNodes, ringCount);
        bool validSkeleton = cageRes.valid;
        const std::vector<int> &ringNodesVec = cageRes.ringNodesVec;
        const QString &baseName = cageRes.baseName;

        if (validSkeleton) {
            auto myGroupRank = [](GroupType gt) -> int {
                if (gt == GroupType::ACID) return 1;
                if (gt == GroupType::AMIDE) return 2;
                if (gt == GroupType::THIOAMIDE) return 3;
                if (gt == GroupType::HYDRAZIDE) return 4;
                if (gt == GroupType::KETONE) return 5;
                if (gt == GroupType::THIONE) return 6;
                if (gt == GroupType::ALCOHOL) return 7;
                if (gt == GroupType::AMINE) return 8;
                return 99;
            };

            GroupType winningType = GroupType::NONE;
            std::map<int, GroupType> myCarbonGroup;
            for (int rIdx : allSSSRNodes) {
                bool hasDblO = false, hasSglO_OH = false, hasSglN = false, hasDblS = false;
                for (size_t j = 0; j < g.nodes[rIdx].neighbors.size(); ++j) {
                    int nei = g.nodes[rIdx].neighbors[j];
                    int order = g.nodes[rIdx].bondOrders[j];
                    int z = g.nodes[nei].atomicNumber;
                    if (z == 8 && order == 2) hasDblO = true;
                    if (z == 16 && order == 2) hasDblS = true;
                    if (z == 8 && order == 1 && (g.nodes[nei].totalH >= 1 || g.nodes[nei].neighbors.size() == 1)) hasSglO_OH = true;
                    if (z == 7 && order == 1) {
                        bool isNitroIsoOrAzide = false;
                        if (carbonAzide.count(rIdx) && std::find(carbonAzide.at(rIdx).begin(), carbonAzide.at(rIdx).end(), nei) != carbonAzide.at(rIdx).end()) isNitroIsoOrAzide = true;
                        if (isIsocyanateNitrogen(nei, rIdx, g)) isNitroIsoOrAzide = true;
                        if (isNitroNitrogen(nei, rIdx, g)) isNitroIsoOrAzide = true;
                        if (isNitrosoNitrogen(nei, rIdx, g)) isNitroIsoOrAzide = true;
                        auto azoName = tryNameAzoCompound(rIdx, nei, g, allSSSRRings, mol);
                        if (azoName.has_value()) {
                            if (!azoName->isEmpty()) return {true, *azoName, ""};
                            else return {false, "", "Could not generate names for both sides of the azo group, or a competing principal group elsewhere in the molecule is not supported alongside azo naming."};
                        }
                        auto nitrosoName = tryNameNitrosamine(rIdx, nei, g, allSSSRRings, mol);
                        if (nitrosoName.has_value()) {
                            if (!nitrosoName->isEmpty()) return {true, *nitrosoName, ""};
                            else return {false, "", "Could not generate names for all sides of the nitrosamine, or a competing principal group elsewhere in the molecule is not supported alongside nitrosamine naming."};
                        }
                        if (!isNitroIsoOrAzide && !isAzoNitrogen(nei, rIdx, g) && !isTriazenylNitrogen(nei, rIdx, g)) hasSglN = true;
                    }
                }
                if (hasDblO && hasSglO_OH) myCarbonGroup[rIdx] = GroupType::ACID;
                else if (hasDblO && hasSglN) {
                    bool isHydrazide = false;
                    for (size_t j = 0; j < g.nodes[rIdx].neighbors.size(); ++j) {
                        int nei = g.nodes[rIdx].neighbors[j];
                        if (g.nodes[nei].atomicNumber == 7 && g.nodes[rIdx].bondOrders[j] == 1) {
                            for (size_t k = 0; k < g.nodes[nei].neighbors.size(); ++k) {
                                int n2 = g.nodes[nei].neighbors[k];
                                if (n2 != rIdx && g.nodes[n2].atomicNumber == 7 && g.nodes[nei].bondOrders[k] == 1 && !allSSSRNodes.count(n2)) {
                                    isHydrazide = true;
                                    break;
                                }
                            }
                        }
                    }
                    myCarbonGroup[rIdx] = isHydrazide ? GroupType::HYDRAZIDE : GroupType::AMIDE;
                }
                else if (hasDblS && hasSglN) myCarbonGroup[rIdx] = GroupType::THIOAMIDE;
                else if (hasDblO) myCarbonGroup[rIdx] = GroupType::KETONE;
                else if (hasDblS) myCarbonGroup[rIdx] = GroupType::THIONE;
                else if (hasSglO_OH) myCarbonGroup[rIdx] = GroupType::ALCOHOL;
                else if (hasSglN) myCarbonGroup[rIdx] = GroupType::AMINE;
                
                if (myCarbonGroup.count(rIdx)) {
                    GroupType t = myCarbonGroup[rIdx];
                    if (winningType == GroupType::NONE || myGroupRank(t) < myGroupRank(winningType)) {
                        winningType = t;
                    }
                }
            }

            std::set<int> principalCarbons;
            if (winningType != GroupType::NONE) {
                for (auto p : myCarbonGroup) {
                    if (p.second == winningType) principalCarbons.insert(p.first);
                }
            }

            bool subsOk = true;
            std::vector<std::pair<int, QString>> ringSubstituents;
            for (int rIdx : allSSSRNodes) {
                for (size_t j = 0; j < g.nodes[rIdx].neighbors.size(); ++j) {
                    int nei = g.nodes[rIdx].neighbors[j];
                    if (allSSSRNodes.count(nei)) continue;
                    
                    if (principalCarbons.count(rIdx)) {
                        int order = g.nodes[rIdx].bondOrders[j];
                        int z = g.nodes[nei].atomicNumber;
                        bool isPrincipalAtom = false;
                        if (winningType == GroupType::ACID && z == 8) isPrincipalAtom = true;
                        if (winningType == GroupType::AMIDE && (z == 8 || z == 7)) isPrincipalAtom = true;
                        if (winningType == GroupType::THIOAMIDE && (z == 16 || z == 7)) isPrincipalAtom = true;
                        if (winningType == GroupType::HYDRAZIDE && (z == 8 || z == 7)) isPrincipalAtom = true;
                        if (winningType == GroupType::KETONE && z == 8 && order == 2) isPrincipalAtom = true;
                        if (winningType == GroupType::THIONE && z == 16 && order == 2) isPrincipalAtom = true;
                        if (winningType == GroupType::ALCOHOL && z == 8 && order == 1) isPrincipalAtom = true;
                        if (winningType == GroupType::AMINE && z == 7 && order == 1) isPrincipalAtom = true;
                        if (isPrincipalAtom) continue;
                    }

                    QString subName = simpleRingSubstituentName(g, rIdx, nei, allSSSRNodes, mol);
                    if (subName.isEmpty()) { subsOk = false; break; }
                    if (subName.startsWith("(") && subName.endsWith(")"))
                        subName = subName.mid(1, subName.length() - 2);
                    ringSubstituents.push_back({rIdx, subName});
                }
                if (!subsOk) break;
            }

            if (subsOk) {
                const auto &allMappings = cageRes.allMappings;
                if (!allMappings.empty()) {
                    using AlphaKey = std::vector<std::pair<std::pair<QString, QString>, std::vector<int>>>;
                    std::vector<int> bestLocants;
                    AlphaKey bestAlphaKey;
                    std::vector<std::pair<QString, int>> bestNamedSubs;
                    std::vector<int> bestPrincipalLocants;
                    std::map<int, int> bestLocantOf;
                    bool first = true;

                    for (const auto& mapping : allMappings) {
                        std::vector<int> candLocants;
                        std::vector<std::pair<QString, int>> candNamedSubs;
                        std::vector<int> candPrincipalLocants;
                        std::map<int, int> candLocantOf;
                        
                        for (size_t i = 0; i < ringNodesVec.size(); ++i) {
                            candLocantOf[ringNodesVec[i]] = mapping[i] + 1;
                            if (principalCarbons.count(ringNodesVec[i])) {
                                candPrincipalLocants.push_back(mapping[i] + 1);
                            }
                        }
                        for (const auto& sub : ringSubstituents) {
                            int locant = candLocantOf[sub.first];
                            candLocants.push_back(locant);
                            candNamedSubs.push_back({sub.second, locant});
                        }
                        std::sort(candLocants.begin(), candLocants.end());
                        std::sort(candPrincipalLocants.begin(), candPrincipalLocants.end());

                        std::vector<int> combinedScore = candPrincipalLocants;
                        combinedScore.insert(combinedScore.end(), candLocants.begin(), candLocants.end());

                        AlphaKey candAlphaKey = buildAlphabeticalLocantKey(candNamedSubs);
                        if (first || combinedScore < bestLocants ||
                            (combinedScore == bestLocants && candAlphaKey < bestAlphaKey)) {
                            bestLocants = std::move(combinedScore);
                            bestAlphaKey = std::move(candAlphaKey);
                            bestNamedSubs = std::move(candNamedSubs);
                            bestPrincipalLocants = std::move(candPrincipalLocants);
                            bestLocantOf = std::move(candLocantOf);
                            first = false;
                        }
                    }

                    QString fullName = baseName;
                    
                    if (winningType != GroupType::NONE) {
                        QString sfx = principalGroupSuffix(winningType, 10, bestPrincipalLocants.size(), bestPrincipalLocants, 0);
                        QChar checkC;
                        for (QChar ch : sfx) {
                            if (ch.isLetter()) { checkC = ch; break; }
                        }
                        if (isVowel(checkC)) {
                            fullName.chop(1);
                        }
                        
                        fullName += sfx;
                    }

                    if (!bestNamedSubs.empty()) {
                        std::map<QString, std::vector<int>> subsByName;
                        for (const auto& ns : bestNamedSubs) {
                            subsByName[ns.first].push_back(ns.second);
                        }
                        std::vector<QString> subNames;
                        for (const auto &kv : subsByName) subNames.push_back(kv.first);
                        std::sort(subNames.begin(), subNames.end(), [](const QString &a, const QString &b) {
                            const QString ka = alphabetizationKey(a).toLower();
                            const QString kb = alphabetizationKey(b).toLower();
                            return ka != kb ? ka < kb : a < b;
                        });
                        QString prefix;
                        for (const QString &sName : subNames) {
                            auto &locs = subsByName[sName];
                            std::sort(locs.begin(), locs.end());
                            QStringList locStrs;
                            for (int loc : locs) locStrs.push_back(QString::number(loc));
                            if (!prefix.isEmpty()) prefix += "-";
                            const QString fmtSub = (locs.size() == 1) ? wrapComplexTokenForInsertion(sName)
                                                                      : formatMultipliedComplexOrSimpleSubstituent(static_cast<int>(locs.size()), sName);
                            prefix += locStrs.join(",") + "-" + fmtSub;
                        }
                        fullName = prefix + fullName;
                    }

                    ensureStereo();
                    StereoResult stereoRes = formatStereoPrefix(stereoByGraphId, bestLocantOf, std::set<int>());
                    if (!stereoRes.ok) return {false, "", stereoRes.error};
                    
                    fullName = stereoRes.prefix + fullName;
                    iupacMergeCapturedParentLocants(mol, g, bestLocantOf);
                    return {true, fullName, ""};
                }
            }

            if (validSkeleton && !subsOk) {
                FunctionalGroupClassification fgc = iupacClassifyFunctionalGroupsImpl(ClassifyFGQuery{env.g, env.mol, allSSSRNodes, env.allSSSRRings, env.fg});
                if (fgc.hasEarlyResult) return fgc.earlyResult;

                ParentChoice pChoice = selectSeniorParent(g, allSSSRNodes, allSSSRRings, fgc, true);
                if (pChoice.kind == SeniorParentKind::CHAIN_PARENT) {
                    if (isChainParentWithRingSubstituentSupported(fgc.combinedWinner)) {
                        QString hardErr;
                        QString chainName = tryChainParentWithRingAndNSub(allSSSRNodes, fgc, &hardErr);
                        if (!chainName.isEmpty()) {
                            return {true, chainName, ""};
                        }
                        if (!hardErr.isEmpty()) {
                            return {false, "", hardErr};
                        }
                    }
                }
            }
        }
    }
        didMatch = false;
        return {};
    }(matched);
    if (matched && outRes.success) locGuard.commit();
    if (matched) return outRes;
    return std::nullopt;
}

} // namespace iupac_core
