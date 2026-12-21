#include "IupacCoreInternal.h"
#include "NameAssembly.h"
#include "IupacSpecialtyFunctionalNamer.h"
#include "RetainedRingMatcher.h"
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

void iupacTryMultiCompTwoRingFusedAndSpiro(const FusedRuntimeEnv &env, MultiCompComponentCtx &cc) {
    const int mol = env.mol;
    const auto &indigoToGraphIdx = env.indigoToGraphIdx;
    const Graph &g = env.g;
    const auto &allSSSRRings = env.allSSSRRings;
    auto &realComponentIndigo = cc.realComponentIndigo;
    auto &isoOutranksReal = cc.isoOutranksReal;
    auto &isolatedGraphRings = cc.isolatedGraphRings;
    auto &ring1G = cc.ring1G;
    auto &ring2G = cc.ring2G;
    auto &isoHandledStereo = cc.isoHandledStereo;
    auto &isoHandledBonds = cc.isoHandledBonds;
    auto &extraSubs = cc.extraSubs;
    auto &mcSuccess = cc.mcSuccess;
    auto &mcName = cc.mcName;
                                    ring1G.clear(); ring2G.clear();
                                    for (int a : realComponentIndigo[0]) if (indigoToGraphIdx.count(a)) ring1G.insert(indigoToGraphIdx.at(a));
                                    for (int a : realComponentIndigo[1]) if (indigoToGraphIdx.count(a)) ring2G.insert(indigoToGraphIdx.at(a));
                                    IupacResult r = iupacNameNaphthaleneFusion(env, NaphthaleneFusionQuery{ring1G, ring2G, extraSubs});
                                    if (r.success) {
                                        mcSuccess = true;
                                        mcName = r.name;
                                    } else {
                                        RingSystemNameResult p31 = namePhase31BenzoFusion(g, mol, indigoToGraphIdx, 2, &realComponentIndigo);
                                        std::vector<RingSystemNameResult> retSymCands;
                                        bool retRequireSenior = false;
                                        bool retIsIndene = false;
                                        if (!p31.success && p31.error == "Phase 31: no match") {
                                            bool realCompHasHeteroatom = false;
                                            for (const auto &rInd : realComponentIndigo) {
                                                for (int aIdx : rInd) {
                                                    if (indigoToGraphIdx.count(aIdx) && g.nodes[indigoToGraphIdx.at(aIdx)].atomicNumber != 6) {
                                                        realCompHasHeteroatom = true;
                                                        break;
                                                    }
                                                }
                                                if (realCompHasHeteroatom) break;
                                            }
                                            if (auto retMC = tryRetainedBaseDecomposition(mol, &realComponentIndigo, &retSymCands)) {
                                                if (realCompHasHeteroatom || retMC->baseName.endsWith("indene") ||
                                                    (retMC->baseName.endsWith("naphthalene") && retMC->baseName.contains("hydro"))) {
                                                    retRequireSenior = (!realCompHasHeteroatom && retMC->baseName.endsWith("naphthalene"));
                                                    retIsIndene = true;
                                                    p31.success = retMC->success;
                                                    p31.baseName = (retMC->baseName == "indene") ? QStringLiteral("1H-indene") : retMC->baseName;
                                                    for (const auto &kv : retMC->locantMap) {
                                                        if (indigoToGraphIdx.count(kv.first)) {
                                                            p31.locantMap[indigoToGraphIdx.at(kv.first)] = kv.second;
                                                        }
                                                    }
                                                }
                                            }
                                        }
                                        if (p31.success) {
                                            std::set<int> allSystemNodesP31;
                                            for (const auto &kv : p31.locantMap) allSystemNodesP31.insert(kv.first);
                                            iupacTryFusedOrChainForMultiCompSystem(env, MultiCompFusedOrChainQuery{allSystemNodesP31, nullptr, p31.baseName, p31.locantMap, mcSuccess, mcName,
                                                                     retRequireSenior, isoHandledStereo, isoHandledBonds,
                                                                     retSymCands.empty() ? nullptr : &retSymCands, retIsIndene});
                                        } else {
                                            TwoRingHeteroResult t2 = detectTwoRingHeteroFusion(g, mol, indigoToGraphIdx, &realComponentIndigo, true);
                                            if (t2.matched) {
                                                std::set<int> allSystemNodesT2 = t2.ring1Nodes;
                                                allSystemNodesT2.insert(t2.ring2Nodes.begin(), t2.ring2Nodes.end());
                                                iupacTryFusedOrChainForMultiCompSystem(env, MultiCompFusedOrChainQuery{allSystemNodesT2, &t2, QString(), {}, mcSuccess, mcName,
                                                                         false, isoHandledStereo, isoHandledBonds});
                                            }
                                        }
                                    }
                                    if (!mcSuccess) {
                                        // Neither nameNaphthaleneFusion (all-carbon, 2 shared atoms)
                                        // nor namePhase31BenzoFusion (heterobicyclic, 2 shared atoms)
                                        // matched -- try spiro (exactly 1 shared atom) instead,
                                        // confirmed via the FDA corpus sweep's own topology
                                        // classification as a distinct, real shape within this gap
                                        // (sub-project 4, true bridged/spiro ring systems).
                                        SpiroNumberingResult spiroResult = computeSpiroNumbering(g, ring1G, ring2G, cc.attachNodesSeen);
                                        if (spiroResult.success) {
                                            std::set<int> spiroSystemNodes;
                                            for (const auto &kv : spiroResult.locantMap) spiroSystemNodes.insert(kv.first);

                                            // Classify functional groups scoped to the spiro ring
                                            // system's own atoms (classifyFunctionalGroups itself
                                            // still scans the whole molecule internally, but its own
                                            // winningRingGroup field only reflects groups that are
                                            // on-or-exocyclic to ringNodeSet -- passed here as
                                            // spiroSystemNodes -- mirroring the exact pattern already
                                            // used by nameNaphthaleneFusion/namePhase31BenzoFusion).
                                            FunctionalGroupClassification fgcSpiro = iupacClassifyFunctionalGroupsImpl(ClassifyFGQuery{g, mol, spiroSystemNodes, allSSSRRings, env.fg});

                                            if (!fgcSpiro.hasEarlyResult) {
                                                GroupType winningType = fgcSpiro.winningRingGroup;
                                                // MVP scope: only these principal-group suffix types are
                                                // supported (confirmed live: a ring-embedded imide's own
                                                // two carbonyls, with the nitrogen already accounted for
                                                // by the aza-replacement prefix, classify as KETONE here,
                                                // not AMIDE -- classifyFunctionalGroups' own amide
                                                // detection looks for an EXOCYCLIC nitrogen relationship,
                                                // which a ring-internal nitrogen doesn't satisfy; Blue
                                                // Book itself names such rings with a plain "-one"/"-dione"
                                                // suffix, matching this classification exactly). Any
                                                // other winning type (ACID, ESTER, etc.) is a documented,
                                                // deferred follow-on -- fall through unchanged rather than
                                                // risk a wrong suffix.
                                                bool suffixTypeSupported = (winningType == GroupType::NONE || winningType == GroupType::KETONE ||
                                                                             winningType == GroupType::THIONE ||
                                                                             winningType == GroupType::ALCOHOL || winningType == GroupType::AMINE);
                                                if (fgcSpiro.combinedWinner != GroupType::NONE &&
                                                    groupSeniorityRank(fgcSpiro.combinedWinner) < groupSeniorityRank(winningType)) {
                                                    suffixTypeSupported = false;
                                                }

                                                if (suffixTypeSupported) {
                                                    std::set<int> principalCarbons;
                                                    std::set<int> principalExocyclicAtomsSpiro;
                                                    if (winningType != GroupType::NONE) {
                                                        const int targetZ = (winningType == GroupType::ALCOHOL || winningType == GroupType::KETONE) ? 8
                                                                          : (winningType == GroupType::THIONE) ? 16 : 7;
                                                        const int targetOrd = (winningType == GroupType::KETONE || winningType == GroupType::THIONE) ? 2 : 1;
                                                        for (const auto &pair : fgcSpiro.carbonGroup) {
                                                            if (pair.second != winningType || !spiroSystemNodes.count(pair.first)) continue;
                                                            principalCarbons.insert(pair.first);
                                                            for (size_t k = 0; k < g.nodes[pair.first].neighbors.size(); ++k) {
                                                                const int nei = g.nodes[pair.first].neighbors[k];
                                                                const int ord = g.nodes[pair.first].bondOrders[k];
                                                                if (spiroSystemNodes.count(nei) || g.nodes[nei].atomicNumber != targetZ || ord != targetOrd) continue;
                                                                const bool hasOtherHeavy = std::any_of(
                                                                    g.nodes[nei].neighbors.begin(), g.nodes[nei].neighbors.end(),
                                                                    [&](int nn) { return nn != pair.first && g.nodes[nn].atomicNumber > 1; });
                                                                if (!hasOtherHeavy) principalExocyclicAtomsSpiro.insert(nei);
                                                            }
                                                        }
                                                    }

                                                    std::vector<int> pLocants;
                                                    bool suffixOk = (winningType == GroupType::NONE) ||
                                                                    !checkPrincipalHeteroatomsUnsubstituted(g, principalCarbons, winningType, spiroSystemNodes).hasError;
                                                    for (int pc : principalCarbons) {
                                                        if (!suffixOk) break;
                                                        auto it = spiroResult.locantMap.find(pc);
                                                        if (it == spiroResult.locantMap.end()) { suffixOk = false; break; }
                                                        bool okIntP = false;
                                                        int lv = it->second.toInt(&okIntP);
                                                        if (!okIntP) { suffixOk = false; break; }
                                                        pLocants.push_back(lv);
                                                    }
                                                    std::sort(pLocants.begin(), pLocants.end());

                                                    QString suffixSpiro;
                                                    bool elideSpiroE = false;
                                                    if (suffixOk && winningType != GroupType::NONE && !pLocants.empty()) {
                                                        int pCount = static_cast<int>(pLocants.size());
                                                        QString bareSuffix;
                                                        if (winningType == GroupType::KETONE) bareSuffix = ((pCount == 1) ? "" : multiPrefix(pCount)) + "one";
                                                        else if (winningType == GroupType::THIONE) bareSuffix = ((pCount == 1) ? "" : multiPrefix(pCount)) + "thione";
                                                        else if (winningType == GroupType::ALCOHOL) bareSuffix = ((pCount == 1) ? "" : multiPrefix(pCount)) + "ol";
                                                        else if (winningType == GroupType::AMINE) bareSuffix = ((pCount == 1) ? "" : multiPrefix(pCount)) + "amine";
                                                        elideSpiroE = !bareSuffix.isEmpty() && isVowel(bareSuffix[0]);
                                                        QStringList locStrs;
                                                        for (int l : pLocants) locStrs.append(QString::number(l));
                                                        suffixSpiro = "-" + locStrs.join(",") + "-" + bareSuffix;
                                                    }

                                                    if (suffixOk) {
                                                        // Generic substituent scan: every exocyclic bond from
                                                        // the spiro ring system that is NOT one of the known
                                                        // isolated-ring attachments (already in extraSubs) and
                                                        // NOT the winning group's own defining double bond
                                                        // (e.g. a ketone's own C=O) gets named via
                                                        // nameBranchGraph directly -- the same generic fallback
                                                        // already used by the nameNaphthaleneFusion/
                                                        // namePhase31BenzoFusion paths above. This naturally
                                                        // handles a chain-plus-ring composite substituent
                                                        // (confirmed live: a ring nitrogen's own bond to a
                                                        // butyl-piperazinyl-pyrimidinyl chain) without this
                                                        // dispatcher needing to understand that chain's own
                                                        // structure at all. allSSSRRings (the whole molecule's
                                                        // own ring list, not {}) is passed as
                                                        // nameBranchGraph's own allIndependentRings parameter so
                                                        // it can correctly detect any ring further down the
                                                        // chain (confirmed necessary this session: passing {}
                                                        // here caused a real ring-detection failure elsewhere).
                                                        std::set<int> extraIsoNodes;
                                                        for (const auto &ir : isolatedGraphRings) {
                                                            extraIsoNodes.insert(ir.begin(), ir.end());
                                                        }
                                                        std::vector<std::pair<QString, int>> allNamedSubsSpiro;
                                                        bool scanOk = !molHasStereoOrCisTrans(mol);
                                                        for (int n : spiroSystemNodes) {
                                                            if (!scanOk) break;
                                                            auto locIt = spiroResult.locantMap.find(n);
                                                            if (locIt == spiroResult.locantMap.end()) continue;
                                                            bool okIntN = false;
                                                            int locN = locIt->second.toInt(&okIntN);
                                                            if (!okIntN) { scanOk = false; break; }
                                                            for (size_t j = 0; j < g.nodes[n].neighbors.size(); ++j) {
                                                                int nei = g.nodes[n].neighbors[j];
                                                                int order = g.nodes[n].bondOrders[j];
                                                                if (spiroSystemNodes.count(nei)) continue;
                                                                if (g.nodes[nei].atomicNumber == 1) continue;
                                                                if (extraIsoNodes.count(nei) || principalExocyclicAtomsSpiro.count(nei)) continue;
                                                                if (principalCarbons.count(n) && order >= 2) continue;

                                                                QString subName = nameBranchGraph({g, nei, n, allSSSRRings, spiroSystemNodes, {}, nullptr, mol});
                                                                if (subName.isEmpty()) { scanOk = false; break; }
                                                                allNamedSubsSpiro.push_back({subName, locN});
                                                            }
                                                            if (!scanOk) break;
                                                        }

                                                        if (scanOk) {
                                                            for (const auto &es : extraSubs) {
                                                                auto it = spiroResult.locantMap.find(es.first);
                                                                if (it == spiroResult.locantMap.end()) { scanOk = false; break; }
                                                                bool okInt = false;
                                                                int locVal = it->second.toInt(&okInt);
                                                                if (!okInt) { scanOk = false; break; }
                                                                allNamedSubsSpiro.push_back({es.second, locVal});
                                                            }
                                                        }

                                                        if (scanOk) {
                                                            // Build the substituent prefix string, reusing the
                                                            // exact alphabetize-and-join pattern already used
                                                            // twice above in this same function.
                                                            std::map<QString, std::vector<int>> prefixLocantsMapSpiro;
                                                            for (const auto &ns : allNamedSubsSpiro) prefixLocantsMapSpiro[ns.first].push_back(ns.second);

                                                            struct PrefixGroupSpiro {
                                                                QString baseName;
                                                                QString formattedStr;
                                                            };
                                                            std::vector<PrefixGroupSpiro> pGroupsSpiro;
                                                            for (auto it = prefixLocantsMapSpiro.begin(); it != prefixLocantsMapSpiro.end(); ++it) {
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

                                                                PrefixGroupSpiro pg;
                                                                pg.baseName = alphabetizationKey(pName);
                                                                pg.formattedStr = pStr;
                                                                pGroupsSpiro.push_back(pg);
                                                            }

                                                            std::sort(pGroupsSpiro.begin(), pGroupsSpiro.end(), [](const PrefixGroupSpiro &a, const PrefixGroupSpiro &b) {
                                                                return a.baseName.toLower() < b.baseName.toLower();
                                                            });

                                                            QString prefixPartSpiro;
                                                            if (!pGroupsSpiro.empty()) {
                                                                QStringList pStrs;
                                                                for (const auto &pg : pGroupsSpiro) pStrs.append(pg.formattedStr);
                                                                prefixPartSpiro = pStrs.join("-");
                                                            }

                                                            QString baseStemSpiro = spiroResult.baseStemName;
                                                            if (elideSpiroE && baseStemSpiro.endsWith(QLatin1Char('e'))) baseStemSpiro.chop(1);
                                                            mcSuccess = true;
                                                            QString sepSpiro = (!prefixPartSpiro.isEmpty() && !baseStemSpiro.isEmpty() && baseStemSpiro[0].isDigit()) ? "-" : "";
                                                            mcName = prefixPartSpiro + sepSpiro + baseStemSpiro + suffixSpiro;
                                                        }
                                                    }
                                                }
                                            }
                                        }
                                    }
                                    if (!mcSuccess && !isoOutranksReal) {
                                        std::set<int> extraIsoNodes;
                                        for (const auto &ir : isolatedGraphRings) {
                                            extraIsoNodes.insert(ir.begin(), ir.end());
                                        }
                                        IupacResult sp2Res;
                                        if (iupacTryAssembleTwoRingSpiroParent(env, TwoRingSpiroQuery{ring1G, ring2G, extraSubs, extraIsoNodes, sp2Res,
                                                                          isoHandledStereo, isoHandledBonds})) {
                                            mcSuccess = true;
                                            mcName = sp2Res.name;
                                        }
                                    }
}

} // namespace iupac_core
