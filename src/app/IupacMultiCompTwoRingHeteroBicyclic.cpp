#include "IupacCoreInternal.h"
#include "NameAssembly.h"
#include "IupacSpecialtyFunctionalNamer.h"
#include "IupacSpiroPeripheralNamer.h"
#include "indigo.h"
#include <QRegularExpression>
#include <QStringList>
#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <set>
#include <tuple>
#include <vector>

namespace iupac_core {

void iupacTryMultiCompTwoRingHeteroBicyclic(const FusedRuntimeEnv &env, MultiCompComponentCtx &cc) {
    const int mol = env.mol;
    const Graph &g = env.g;
    auto &stereoByGraphId = env.stereoByGraphId;
    const auto &ensureStereo = env.ensureStereo;
    const auto &computeGraphBondCIP = env.computeGraphBondCIP;
    const auto &allSSSRRings = env.allSSSRRings;
    auto &isoHandledStereo = cc.isoHandledStereo;
    auto &isoHandledBonds = cc.isoHandledBonds;
    auto &mcSuccess = cc.mcSuccess;
    if (!mcSuccess) {
        auto &realComponentGraphUnion = cc.realComponentGraphUnion;
        auto &isoOutranksReal = cc.isoOutranksReal;
        auto &isolatedGraphRings = cc.isolatedGraphRings;
        auto &ring1G = cc.ring1G;
        auto &ring2G = cc.ring2G;
        auto &extraSubs = cc.extraSubs;
        auto &mcName = cc.mcName;
                                                                                realComponentGraphUnion.insert(ring1G.begin(), ring1G.end());
                                        realComponentGraphUnion.insert(ring2G.begin(), ring2G.end());

                                        bool validBicyclo = true;
                                        bool bicycloHasHet = false;
                                        for (int n : realComponentGraphUnion) {
                                            if (g.nodes[n].atomicNumber != 6) {
                                                bicycloHasHet = true;
                                                if (hwSeniorityRank(g.nodes[n].atomicNumber) == 99) {
                                                    validBicyclo = false; break;
                                                }
                                            }
                                        }
                                        int sharedCount = 0;
                                        for (int n : ring1G) if (ring2G.count(n)) sharedCount++;
                                        bool allow4RingAlkene = bicycloHasHet && (ring1G.size() == 4 || ring2G.size() == 4);
                                        if (validBicyclo && sharedCount >= 2) {
                                            for (const auto &gb : g.bonds) {
                                                if (realComponentGraphUnion.count(gb.u) && realComponentGraphUnion.count(gb.v)) {
                                                    if (gb.order == 4) { validBicyclo = false; break; }
                                                    if (sharedCount == 2 && gb.order != 1 && (!allow4RingAlkene || gb.order != 2)) {
                                                        validBicyclo = false; break;
                                                    }
                                                    if (gb.order != 1 && gb.order != 2 && gb.order != 3) { validBicyclo = false; break; }
                                                }
                                            }
                                        } else {
                                            validBicyclo = false;
                                        }

                                        if (validBicyclo) {
                                            auto stripOuterSimpleParen = [](QString subName) {
                                                if (subName.startsWith("(") && subName.endsWith(")")) {
                                                    QString inner = subName.mid(1, subName.length() - 2);
                                                    if (!inner.isEmpty() && !inner[0].isDigit() && !inner.contains("oxo") &&
                                                        !inner.contains('(') && !inner.contains('[') && !inner.contains('{')) {
                                                        return inner;
                                                    }
                                                }
                                                return subName;
                                            };
                                            std::vector<std::pair<int, QString>> bicycloSubs;
                                            for (const auto &es : extraSubs) {
                                                bicycloSubs.push_back({es.first, stripOuterSimpleParen(es.second)});
                                            }

                                            FunctionalGroupClassification fgcBicyclo = iupacClassifyFunctionalGroupsImpl(ClassifyFGQuery{g, mol, realComponentGraphUnion, allSSSRRings, env.fg});

                                            if (!fgcBicyclo.hasEarlyResult) {
                                                GroupType winningType = fgcBicyclo.winningRingGroup;
                                                bool suffixTypeSupported = (winningType == GroupType::NONE || winningType == GroupType::KETONE ||
                                                                            winningType == GroupType::THIONE ||
                                                                            winningType == GroupType::ALCOHOL || winningType == GroupType::AMINE ||
                                                                            winningType == GroupType::ACID);
                                                if (winningType == GroupType::AMINE &&
                                                    groupSeniorityRank(fgcBicyclo.combinedWinner) < groupSeniorityRank(winningType)) {
                                                    suffixTypeSupported = false;
                                                }

                                                if (suffixTypeSupported) {
                                                    std::set<int> principalCarbons;
                                                    std::set<int> principalExocyclicAtomsBicyclo;
                                                    std::set<int> principalGroupCarbonsBicyclo;
                                                    if (winningType != GroupType::NONE) {
                                                        for (const auto &pair : fgcBicyclo.carbonGroup) {
                                                            if (pair.second != winningType) continue;
                                                            if (realComponentGraphUnion.count(pair.first)) {
                                                                principalCarbons.insert(pair.first);
                                                                principalGroupCarbonsBicyclo.insert(pair.first);
                                                                if (winningType == GroupType::ALCOHOL || winningType == GroupType::AMINE ||
                                                                    winningType == GroupType::KETONE || winningType == GroupType::THIONE) {
                                                                    int targetZ = (winningType == GroupType::ALCOHOL || winningType == GroupType::KETONE) ? 8
                                                                                : (winningType == GroupType::THIONE) ? 16 : 7;
                                                                    int targetOrder = (winningType == GroupType::KETONE || winningType == GroupType::THIONE) ? 2 : 1;
                                                                    for (size_t k = 0; k < g.nodes[pair.first].neighbors.size(); ++k) {
                                                                        int nei = g.nodes[pair.first].neighbors[k];
                                                                        int ord = g.nodes[pair.first].bondOrders[k];
                                                                        if (realComponentGraphUnion.count(nei) || g.nodes[nei].atomicNumber != targetZ || ord != targetOrder) continue;
                                                                        bool hasOtherHeavy = false;
                                                                        for (int nn : g.nodes[nei].neighbors) {
                                                                            if (nn != pair.first && g.nodes[nn].atomicNumber > 1) { hasOtherHeavy = true; break; }
                                                                        }
                                                                        if (!hasOtherHeavy) principalExocyclicAtomsBicyclo.insert(nei);
                                                                    }
                                                                }
                                                            } else if (winningType == GroupType::ACID) {
                                                                for (int nei : g.nodes[pair.first].neighbors) {
                                                                    if (realComponentGraphUnion.count(nei)) {
                                                                        principalCarbons.insert(nei);
                                                                        principalExocyclicAtomsBicyclo.insert(pair.first);
                                                                        principalGroupCarbonsBicyclo.insert(pair.first);
                                                                        break;
                                                                    }
                                                                }
                                                            }
                                                        }
                                                    }

                                                    bool heteroOk = true;
                                                    if (winningType != GroupType::NONE) {
                                                        if (checkPrincipalHeteroatomsUnsubstituted(g, principalGroupCarbonsBicyclo, winningType, realComponentGraphUnion).hasError) {
                                                            heteroOk = false;
                                                        }
                                                    }

                                                    BicyclicEvalResult evalRes;
                                                    if (heteroOk) {
                                                        std::set<int> preIsoNodes;
                                                        for (const auto &ir : isolatedGraphRings) preIsoNodes.insert(ir.begin(), ir.end());
                                                        auto branchHitsOtherRing = [&](int startNei, int rootAtom) {
                                                            std::set<int> seen = {rootAtom, startNei};
                                                            std::vector<int> q = {startNei};
                                                            for (size_t qi = 0; qi < q.size(); ++qi) {
                                                                int u = q[qi];
                                                                if (preIsoNodes.count(u)) return true;
                                                                for (int nb : g.nodes[u].neighbors) {
                                                                    if (!realComponentGraphUnion.count(nb) && !seen.count(nb) && g.nodes[nb].atomicNumber != 1) {
                                                                        seen.insert(nb);
                                                                        q.push_back(nb);
                                                                    }
                                                                }
                                                            }
                                                            return false;
                                                        };
                                                        for (int n : realComponentGraphUnion) {
                                                            for (size_t j = 0; j < g.nodes[n].neighbors.size(); ++j) {
                                                                int nei = g.nodes[n].neighbors[j];
                                                                int ord = g.nodes[n].bondOrders[j];
                                                                if (realComponentGraphUnion.count(nei) || g.nodes[nei].atomicNumber == 1) continue;
                                                                if (preIsoNodes.count(nei) || principalExocyclicAtomsBicyclo.count(nei)) continue;
                                                                if (winningType != GroupType::ACID && principalCarbons.count(n) && ord >= 2) continue;
                                                                if (branchHitsOtherRing(nei, n)) continue;
                                                                QString sName;
                                                                if (ord == 2 && g.nodes[nei].atomicNumber == 8 && g.nodes[nei].neighbors.size() == 1) sName = "oxo";
                                                                else if (ord == 2 && g.nodes[nei].atomicNumber == 16 && g.nodes[nei].neighbors.size() == 1) sName = "sulfanylidene";
                                                                else {
                                                                    sName = simpleRingSubstituentName(g, n, nei, realComponentGraphUnion, mol);
                                                                    if (sName.isEmpty()) sName = nameBranchGraph({g, nei, n, allSSSRRings, realComponentGraphUnion, {}, nullptr, mol});
                                                                }
                                                                if (!sName.isEmpty()) bicycloSubs.push_back({n, stripOuterSimpleParen(sName)});
                                                            }
                                                        }
                                                        evalRes = evaluateBicyclicSystem(g, realComponentGraphUnion, bicycloSubs, principalCarbons);
                                                    }
                                                    if (heteroOk && evalRes.valid && !evalRes.bestCands.empty()) {
                                                        if (evalRes.bestCands.size() > 1 && molHasStereoOrCisTrans(mol)) ensureStereo();
                                                        const NumberingCand bestCand = pickCanonicalVonBaeyerCand(evalRes.bestCands, stereoByGraphId);
                                                        std::vector<int> pLocants;
                                                        bool suffixOk = true;
                                                        for (int pc : principalCarbons) {
                                                            auto it = bestCand.locantOf.find(pc);
                                                            if (it == bestCand.locantOf.end()) { suffixOk = false; break; }
                                                            pLocants.push_back(it->second);
                                                        }
                                                        std::sort(pLocants.begin(), pLocants.end());

                                                        QString suffixBicyclo;
                                                        bool elideBaseE = (winningType != GroupType::ACID);
                                                        if (suffixOk && winningType != GroupType::NONE && !pLocants.empty()) {
                                                            int pCount = static_cast<int>(pLocants.size());
                                                            QString bareSuffix;
                                                            if (winningType == GroupType::KETONE) bareSuffix = ((pCount == 1) ? "" : multiPrefix(pCount)) + "one";
                                                            else if (winningType == GroupType::THIONE) bareSuffix = ((pCount == 1) ? "" : multiPrefix(pCount)) + "thione";
                                                            else if (winningType == GroupType::ALCOHOL) bareSuffix = ((pCount == 1) ? "" : multiPrefix(pCount)) + "ol";
                                                            else if (winningType == GroupType::AMINE) bareSuffix = ((pCount == 1) ? "" : multiPrefix(pCount)) + "amine";
                                                            else if (winningType == GroupType::ACID) bareSuffix = ((pCount == 1) ? "" : multiPrefix(pCount)) + "carboxylic acid";
                                                            QStringList locStrs;
                                                            for (int l : pLocants) locStrs.append(QString::number(l));
                                                            suffixBicyclo = "-" + locStrs.join(",") + "-" + bareSuffix;
                                                        }

                                                        if (suffixOk) {
                                                            ensureStereo();
                                                            const std::map<std::pair<int, int>, QChar> bondCIPBicyclo = computeGraphBondCIP();
                                                            std::set<int> handledBranchStereoBicyclo = isoHandledStereo;
                                                            std::set<std::pair<int, int>> handledBranchBondsBicyclo = isoHandledBonds;
                                                            std::set<int> extraIsoNodesBicyclo;
                                                            for (const auto &ir : isolatedGraphRings) {
                                                                extraIsoNodesBicyclo.insert(ir.begin(), ir.end());
                                                            }
                                                            std::vector<std::pair<QString, int>> allNamedSubsBicyclo;
                                                            bool scanOk = true;
                                                            for (int n : realComponentGraphUnion) {
                                                                auto locIt = bestCand.locantOf.find(n);
                                                                if (locIt == bestCand.locantOf.end()) continue;
                                                                int locN = locIt->second;
                                                                for (size_t j = 0; j < g.nodes[n].neighbors.size(); ++j) {
                                                                    int nei = g.nodes[n].neighbors[j];
                                                                    int order = g.nodes[n].bondOrders[j];
                                                                    if (realComponentGraphUnion.count(nei)) continue;
                                                                    if (g.nodes[nei].atomicNumber == 1) continue;
                                                                    if (extraIsoNodesBicyclo.count(nei)) continue;
                                                                    if (principalExocyclicAtomsBicyclo.count(nei)) continue;
                                                                    if (winningType != GroupType::ACID && principalCarbons.count(n) && order >= 2) continue;

                                                                    QString subName;
                                                                    if (order == 2 && g.nodes[nei].atomicNumber == 8 && g.nodes[nei].neighbors.size() == 1) {
                                                                        subName = "oxo";
                                                                    } else if (order == 2 && g.nodes[nei].atomicNumber == 16 && g.nodes[nei].neighbors.size() == 1) {
                                                                        subName = "sulfanylidene";
                                                                    } else {
                                                                        if (!iupacBranchHasStereoOrCIP(BranchStereoCheckQuery{g, nei, n, realComponentGraphUnion, stereoByGraphId, bondCIPBicyclo})) {
                                                                            subName = simpleRingSubstituentName(g, n, nei, realComponentGraphUnion, mol);
                                                                        }
                                                                        if (subName.isEmpty()) {
                                                                            bool allowSubGroup = (winningType != GroupType::NONE &&
                                                                                                  groupSeniorityRank(winningType) < groupSeniorityRank(GroupType::KETONE));
                                                                            subName = iupacNameFusedRingSubstituentImpl(FusedRingSubQuery{g, n, nei, realComponentGraphUnion, allSSSRRings, mol, allowSubGroup,
                                                                                                               stereoByGraphId, &handledBranchStereoBicyclo,
                                                                                                               bondCIPBicyclo, &handledBranchBondsBicyclo});
                                                                        }
                                                                        if (subName.isEmpty()) {
                                                                            subName = nameBranchGraph({g, nei, n, allSSSRRings, realComponentGraphUnion,
                                                                                                      stereoByGraphId, &handledBranchStereoBicyclo,
                                                                                                      mol, bondCIPBicyclo, &handledBranchBondsBicyclo});
                                                                            if (!subName.isEmpty() && iupacBranchHasStereoOrCIP(BranchStereoCheckQuery{g, nei, n, realComponentGraphUnion, stereoByGraphId, bondCIPBicyclo,
                                                                                                                            &handledBranchStereoBicyclo, &handledBranchBondsBicyclo})) {
                                                                                subName = spliceAcyclicBranchStereo({subName, g, nei, n, allSSSRRings, stereoByGraphId,
                                                                                                                    &handledBranchStereoBicyclo, bondCIPBicyclo, &handledBranchBondsBicyclo});
                                                                            }
                                                                        }
                                                                    }
                                                                    if (subName.isEmpty()) { scanOk = false; break; }
                                                                    allNamedSubsBicyclo.push_back({subName, locN});
                                                                }
                                                                if (!scanOk) break;
                                                            }

                                                            if (scanOk) {
                                                                for (const auto &kv : bondCIPBicyclo) {
                                                                    if ((!realComponentGraphUnion.count(kv.first.first) || !realComponentGraphUnion.count(kv.first.second)) &&
                                                                        !handledBranchBondsBicyclo.count(kv.first)) {
                                                                        scanOk = false;
                                                                        break;
                                                                    }
                                                                }
                                                            }

                                                            if (scanOk) {
                                                                for (const auto &es : extraSubs) {
                                                                    auto it = bestCand.locantOf.find(es.first);
                                                                    if (it == bestCand.locantOf.end()) { scanOk = false; break; }
                                                                    int locVal = it->second;
                                                                    allNamedSubsBicyclo.push_back({es.second, locVal});
                                                                }
                                                            }

                                                            if (scanOk) {
                                                                std::map<QString, std::vector<int>> prefixLocantsMapBicyclo;
                                                                for (const auto &ns : allNamedSubsBicyclo) prefixLocantsMapBicyclo[ns.first].push_back(ns.second);

                                                                struct PrefixGroupBicyclo {
                                                                    QString baseName;
                                                                    QString formattedStr;
                                                                };
                                                                std::vector<PrefixGroupBicyclo> pGroupsBicyclo;
                                                                for (auto it = prefixLocantsMapBicyclo.begin(); it != prefixLocantsMapBicyclo.end(); ++it) {
                                                                    QString pName = it->first;
                                                                    std::vector<int> locs = it->second;
                                                                    std::sort(locs.begin(), locs.end());

                                                                    QStringList locStrs;
                                                                    for (int l : locs) locStrs.append(QString::number(l));

                                                                    QString pStr = locStrs.join(",");
                                                                    if (locs.size() > 1) {
                                                                        pStr += "-" + multiPrefix(static_cast<int>(locs.size())) + pName;
                                                                    } else {
                                                                        pStr += "-" + pName;
                                                                    }

                                                                    PrefixGroupBicyclo pg;
                                                                    pg.baseName = alphabetizationKey(pName);
                                                                    pg.formattedStr = pStr;
                                                                    pGroupsBicyclo.push_back(pg);
                                                                }

                                                                std::sort(pGroupsBicyclo.begin(), pGroupsBicyclo.end(), [](const PrefixGroupBicyclo &a, const PrefixGroupBicyclo &b) {
                                                                    return a.baseName.toLower() < b.baseName.toLower();
                                                                });

                                                                QString prefixPartBicyclo;
                                                                if (!pGroupsBicyclo.empty()) {
                                                                    QStringList pStrs;
                                                                    for (const auto &pg : pGroupsBicyclo) pStrs.append(pg.formattedStr);
                                                                    prefixPartBicyclo = pStrs.join("-");
                                                                }

                                                                bool outRejected = false;
                                                                QString baseStemName = buildBicyclicBaseName(g, realComponentGraphUnion, evalRes, bestCand, outRejected);
                                                                if (!outRejected && !baseStemName.isEmpty()) {
                                                                    StereoResult stereoRes{true, QString(), QString()};
                                                                    if (iupacFormatVonBaeyerStereo(VonBaeyerStereoQuery{stereoByGraphId, bestCand.locantOf, handledBranchStereoBicyclo,
                                                                                              iupacCollectMacroEndoBonds(env, realComponentGraphUnion, bondCIPBicyclo), stereoRes})) {
                                                                        if (!suffixBicyclo.isEmpty() && elideBaseE && baseStemName.endsWith('e')) {
                                                                            baseStemName.chop(1);
                                                                        }
                                                                        mcSuccess = true;
                                                                        QString sepBicyclo = (!prefixPartBicyclo.isEmpty() && !baseStemName.isEmpty() && baseStemName[0].isDigit()) ? "-" : "";
                                                                        mcName = stereoRes.prefix + prefixPartBicyclo + sepBicyclo + baseStemName + suffixBicyclo;
                                                                    }
                                                                }
                                                            }
                                                        }
                                                    }
                                                }
                                            }
                                        }
                                        if (!mcSuccess && bicycloHasHet && !isoOutranksReal) {
                                            std::set<int> extraIsoNodes;
                                            for (const auto &ir : isolatedGraphRings) {
                                                extraIsoNodes.insert(ir.begin(), ir.end());
                                            }
                                            IupacResult vbBicycRes;
                                            if (iupacTryAssembleBicyclicVonBaeyerParent(env, VonBaeyerAssembleQuery{realComponentGraphUnion, extraSubs, extraIsoNodes, vbBicycRes, true, true,
                                                                                   isoHandledStereo, isoHandledBonds})) {
                                                mcSuccess = true;
                                                mcName = vbBicycRes.name;
                                            }
                                        }
                                    }
}

} // namespace iupac_core
