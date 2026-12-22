#include "IupacCoreInternal.h"
#include "NameAssembly.h"
#include "IupacSpecialtyFunctionalNamer.h"
#include "FusionConstruction.h"
#include "PeripheralNumbering.h"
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

void iupacTryMultiCompThreePlusRetainedAndFusion(const FusedRuntimeEnv &env, MultiCompComponentCtx &cc) {
    const int mol = env.mol;
    const auto &indigoToGraphIdx = env.indigoToGraphIdx;
    const Graph &g = env.g;
    const auto &allSSSRRings = env.allSSSRRings;
    auto &realComponentIndigo = cc.realComponentIndigo;
    auto &realComponentGraphUnion = cc.realComponentGraphUnion;
    auto &realComponentSize = cc.realComponentSize;
    auto &attachNodesSeen = cc.attachNodesSeen;
    auto &freeValAtom = cc.freeValAtom;
    auto &NC = cc.NC;
    auto &validFusionC = cc.validFusionC;
    auto &endsC = cc.endsC;
    auto &centersC = cc.centersC;
    auto &hasBranchingC = cc.hasBranchingC;
    auto &isoHandledStereo = cc.isoHandledStereo;
    auto &isoHandledBonds = cc.isoHandledBonds;
    auto &extraSubs = cc.extraSubs;
    auto &mcSuccess = cc.mcSuccess;
    auto &mcName = cc.mcName;
                                    if (auto resRetMC = iupacTryNameSubstitutedRetainedSystem(env, RetainedSubSystemQuery{true, false, &realComponentIndigo})) {
                                        if (resRetMC->success) {
                                            mcSuccess = true;
                                            mcName = resRetMC->name;
                                        }
                                    }
                                    // Mirror the existing ringCount>=3 dispatch's own
                                    // validFusion/ends/centers/hasBranching computation
                                    // (confirmed around the Phase 44/48 block elsewhere in
                                    // this function), scoped to just this component's own
                                    // rings instead of the whole molecule's ring list.
                                    NC = realComponentSize;
                                    std::vector<std::vector<int>> sharedC(NC, std::vector<int>(NC, 0));
                                    for (int i = 0; i < NC; ++i) {
                                        for (int j = i + 1; j < NC; ++j) {
                                            int cnt = 0;
                                            for (int a : realComponentIndigo[i]) {
                                                if (realComponentIndigo[j].count(a)) cnt++;
                                            }
                                            sharedC[i][j] = sharedC[j][i] = cnt;
                                        }
                                    }
                                    std::vector<int> degreeC(NC, 0);
                                    validFusionC = true;
                                    for (int i = 0; i < NC; ++i) {
                                        for (int j = 0; j < NC; ++j) {
                                            if (sharedC[i][j] == 2) degreeC[i]++;
                                            else if (sharedC[i][j] != 0) validFusionC = false;
                                        }
                                    }
                                    endsC = 0; centersC = 0;
                                    hasBranchingC = false;
                                    for (int i = 0; i < NC; ++i) {
                                        if (degreeC[i] == 1) endsC++;
                                        else if (degreeC[i] == 2) centersC++;
                                        else if (degreeC[i] > 2) hasBranchingC = true;
                                    }

                                    freeValAtom = attachNodesSeen.empty() ? -1 : *attachNodesSeen.begin();

                                    if (!mcSuccess && validFusionC && endsC == 2 && centersC == NC - 2 && (NC == 3 || extraSubs.empty())) {
                                        // nameLinearChainFusion's own substituent-locant
                                        // support (computePeripheralNumbering3Ring) is
                                        // N==3-only; only call it with extraSubs for that case.
                                        std::set<int> linHS;
                                        std::set<std::pair<int, int>> linHB;
                                        auto chainRes = nameLinearChainFusion({g, mol, indigoToGraphIdx, NC, freeValAtom, &realComponentIndigo, extraSubs, nullptr, false, &linHS, &linHB});
                                        if (!chainRes.empty() && chainRes[0].success) {
                                            linHS.insert(isoHandledStereo.begin(), isoHandledStereo.end());
                                            linHB.insert(isoHandledBonds.begin(), isoHandledBonds.end());
                                            QString stereoNm, stereoErr;
                                            if (iupacApplyFusedRingResultStereo(env, FusedResultStereoQuery{chainRes[0], linHS, linHB, QString(), stereoNm, stereoErr})) {
                                                mcSuccess = true;
                                                mcName = stereoNm;
                                            }
                                        } else if (!chainRes.empty() && chainRes[0].error == "Substituents on fused ring systems named via this mechanism are not yet supported.") {
                                            FunctionalGroupClassification fgcMC = iupacClassifyFunctionalGroupsImpl(ClassifyFGQuery{g, mol, realComponentGraphUnion, allSSSRRings, env.fg});
                                            if (!fgcMC.hasEarlyResult) {
                                                ParentChoice pChoice = selectSeniorParent(g, realComponentGraphUnion, allSSSRRings, fgcMC);
                                                if (pChoice.kind == SeniorParentKind::CHAIN_PARENT) {
                                                    QString chainName = iupacTryChainParentWithRingAndNSub(env, realComponentGraphUnion, fgcMC);
                                                    if (!chainName.isEmpty()) {
                                                        mcSuccess = true;
                                                        mcName = chainName;
                                                    }
                                                } else {
                                                    PreparedFusedContext prep = iupacPrepareFusedParentContext(env, realComponentGraphUnion, fgcMC);
                                                    if (prep.supported && (!prep.ctx.suffixWord.isEmpty() || !prep.ctx.nSubFragments.empty() || !prep.extraSubs.empty())) {
                                                        for (const auto &es : extraSubs) {
                                                            int unhandledNei = -1;
                                                            for (int nei : g.nodes[es.first].neighbors) {
                                                                if (!realComponentGraphUnion.count(nei) && g.nodes[nei].atomicNumber != 1 &&
                                                                    !prep.ctx.handledExocyclicNeighbors.count(nei)) {
                                                                    unhandledNei = nei; break;
                                                                }
                                                            }
                                                            if (unhandledNei != -1) {
                                                                prep.extraSubs.push_back(es);
                                                                prep.ctx.handledExocyclicNeighbors.insert(unhandledNei);
                                                            }
                                                        }
                                                        std::set<int> rHS;
                                                        std::set<std::pair<int, int>> rHB;
                                                        auto retryResults = nameLinearChainFusion({g, mol, indigoToGraphIdx, NC, freeValAtom, &realComponentIndigo, prep.extraSubs, &prep.ctx, false, &rHS, &rHB});
                                                        if (!retryResults.empty() && retryResults[0].success) {
                                                            rHS.insert(prep.handledStereoIds.begin(), prep.handledStereoIds.end());
                                                            rHS.insert(isoHandledStereo.begin(), isoHandledStereo.end());
                                                            rHB.insert(prep.handledBonds.begin(), prep.handledBonds.end());
                                                            rHB.insert(isoHandledBonds.begin(), isoHandledBonds.end());
                                                            QString stereoNm, stereoErr;
                                                            if (iupacApplyFusedRingResultStereo(env, FusedResultStereoQuery{retryResults[0], rHS, rHB, iupacResolveFusedEsterPrefix(prep.ctx, retryResults[0].locantMap), stereoNm, stereoErr})) {
                                                                mcSuccess = true;
                                                                mcName = stereoNm;
                                                            }
                                                        }
                                                    }
                                                }
                                            }
                                        }
                                    } else if (!mcSuccess && validFusionC && hasBranchingC && extraSubs.size() <= 1) {
                                        std::set<int> brHS;
                                        std::set<std::pair<int, int>> brHB;
                                        auto branchRes = nameBranchingFusion({g, mol, indigoToGraphIdx, NC, freeValAtom, &realComponentIndigo, extraSubs, nullptr, false, &brHS, &brHB});
                                        if (!branchRes.empty() && branchRes[0].success) {
                                            brHS.insert(isoHandledStereo.begin(), isoHandledStereo.end());
                                            brHB.insert(isoHandledBonds.begin(), isoHandledBonds.end());
                                            QString stereoNm, stereoErr;
                                            if (iupacApplyFusedRingResultStereo(env, FusedResultStereoQuery{branchRes[0], brHS, brHB, QString(), stereoNm, stereoErr})) {
                                                mcSuccess = true;
                                                mcName = stereoNm;
                                            }
                                        } else if (!branchRes.empty() && branchRes[0].error == "Substituents on branching fused ring systems are not yet supported.") {
                                            FunctionalGroupClassification fgcMC = iupacClassifyFunctionalGroupsImpl(ClassifyFGQuery{g, mol, realComponentGraphUnion, allSSSRRings, env.fg});
                                            if (!fgcMC.hasEarlyResult) {
                                                ParentChoice pChoice = selectSeniorParent(g, realComponentGraphUnion, allSSSRRings, fgcMC);
                                                if (pChoice.kind == SeniorParentKind::CHAIN_PARENT) {
                                                    QString chainName = iupacTryChainParentWithRingAndNSub(env, realComponentGraphUnion, fgcMC);
                                                    if (!chainName.isEmpty()) {
                                                        mcSuccess = true;
                                                        mcName = chainName;
                                                    }
                                                } else {
                                                    PreparedFusedContext prep = iupacPrepareFusedParentContext(env, realComponentGraphUnion, fgcMC);
                                                    if (prep.supported && (!prep.ctx.suffixWord.isEmpty() || !prep.ctx.nSubFragments.empty() || !prep.extraSubs.empty())) {
                                                        for (const auto &es : extraSubs) {
                                                            int unhandledNei = -1;
                                                            for (int nei : g.nodes[es.first].neighbors) {
                                                                if (!realComponentGraphUnion.count(nei) && g.nodes[nei].atomicNumber != 1 &&
                                                                    !prep.ctx.handledExocyclicNeighbors.count(nei)) {
                                                                    unhandledNei = nei; break;
                                                                }
                                                            }
                                                            if (unhandledNei != -1) {
                                                                prep.extraSubs.push_back(es);
                                                                prep.ctx.handledExocyclicNeighbors.insert(unhandledNei);
                                                            }
                                                        }
                                                        std::set<int> rHS;
                                                        std::set<std::pair<int, int>> rHB;
                                                        auto retryResults = nameBranchingFusion({g, mol, indigoToGraphIdx, NC, freeValAtom, &realComponentIndigo, prep.extraSubs, &prep.ctx, false, &rHS, &rHB});
                                                        if (!retryResults.empty() && retryResults[0].success) {
                                                            rHS.insert(prep.handledStereoIds.begin(), prep.handledStereoIds.end());
                                                            rHS.insert(isoHandledStereo.begin(), isoHandledStereo.end());
                                                            rHB.insert(prep.handledBonds.begin(), prep.handledBonds.end());
                                                            rHB.insert(isoHandledBonds.begin(), isoHandledBonds.end());
                                                            QString stereoNm, stereoErr;
                                                            if (iupacApplyFusedRingResultStereo(env, FusedResultStereoQuery{retryResults[0], rHS, rHB, iupacResolveFusedEsterPrefix(prep.ctx, retryResults[0].locantMap), stereoNm, stereoErr})) {
                                                                mcSuccess = true;
                                                                mcName = stereoNm;
                                                            }
                                                        }
                                                    }
                                                }
                                            }
                                        }
                                    } else if (!mcSuccess && NC == 3) {
                                        std::vector<std::set<int>> rcGraphRings;
                                        for (const auto &rInd : realComponentIndigo) {
                                            std::set<int> rg;
                                            for (int a : rInd) if (indigoToGraphIdx.count(a)) rg.insert(indigoToGraphIdx.at(a));
                                            rcGraphRings.push_back(std::move(rg));
                                        }
                                        if (detectPeriFusion(g, rcGraphRings)) {
                                            FusedRingSystemInput rcInput = detectFusedRingDirections(mol, &realComponentIndigo);
                                            if (!rcInput.ringSizes.empty()) {
                                                ComponentTree rcTree = decomposeComponentTree(g, rcGraphRings, rcInput, mol);
                                                if (!hitsFr32Limitation(rcTree) && rcTree.valid) {
                                                    QString rcBase = constructFusionName(rcTree, g, mol);
                                                    if (!rcBase.isEmpty()) {
                                                        FunctionalGroupClassification fgcPeriMC = iupacClassifyFunctionalGroupsImpl(ClassifyFGQuery{g, mol, realComponentGraphUnion, allSSSRRings, env.fg});
                                                        if (!fgcPeriMC.hasEarlyResult && !iupacHasAcyclicChainSeniorGroup(env, realComponentGraphUnion, fgcPeriMC)) {
                                                            PreparedFusedContext prep = iupacPrepareFusedParentContext(env, realComponentGraphUnion, fgcPeriMC);
                                                            if (prep.supported) {
                                                                for (const auto &es : extraSubs) {
                                                                    int unhandledNei = -1;
                                                                    for (int nei : g.nodes[es.first].neighbors) {
                                                                        if (!realComponentGraphUnion.count(nei) && g.nodes[nei].atomicNumber != 1 &&
                                                                            !prep.ctx.handledExocyclicNeighbors.count(nei)) {
                                                                            unhandledNei = nei; break;
                                                                        }
                                                                    }
                                                                    if (unhandledNei != -1) {
                                                                        prep.extraSubs.push_back(es);
                                                                        prep.ctx.handledExocyclicNeighbors.insert(unhandledNei);
                                                                    }
                                                                }
                                                                std::set<int> pNodes(prep.ctx.principalRingAtoms.begin(), prep.ctx.principalRingAtoms.end());
                                                                std::set<int> subNodes;
                                                                for (const auto &es : prep.extraSubs) subNodes.insert(es.first);
                                                                for (int n : realComponentGraphUnion) {
                                                                    for (int nei : g.nodes[n].neighbors) {
                                                                        if (!realComponentGraphUnion.count(nei) && g.nodes[nei].atomicNumber != 1 && !prep.ctx.handledExocyclicNeighbors.count(nei)) {
                                                                            subNodes.insert(n);
                                                                        }
                                                                    }
                                                                }
                                                                std::set<int> hydroNodesMC;
                                                                std::vector<int> nhHydroCandidates;
                                                                for (int n : realComponentGraphUnion) {
                                                                    int z = g.nodes[n].atomicNumber;
                                                                    if (z != 6 && z != 7) continue;
                                                                    int ringDeg = 0;
                                                                    bool allSingleRing = true;
                                                                    bool adjRingCarbonyl = false;
                                                                    for (size_t j = 0; j < g.nodes[n].neighbors.size(); ++j) {
                                                                        int rNei = g.nodes[n].neighbors[j];
                                                                        if (realComponentGraphUnion.count(rNei)) {
                                                                            ringDeg++;
                                                                            if (g.nodes[n].bondOrders[j] != 1) allSingleRing = false;
                                                                            if (z == 7 && g.nodes[rNei].atomicNumber == 6) {
                                                                                for (size_t k = 0; k < g.nodes[rNei].neighbors.size(); ++k) {
                                                                                    int exo = g.nodes[rNei].neighbors[k];
                                                                                    if (!realComponentGraphUnion.count(exo) && g.nodes[rNei].bondOrders[k] == 2 &&
                                                                                        (g.nodes[exo].atomicNumber == 8 || g.nodes[exo].atomicNumber == 16)) {
                                                                                        adjRingCarbonyl = true;
                                                                                    }
                                                                                }
                                                                            }
                                                                        }
                                                                    }
                                                                    if (z == 7) {
                                                                        if (ringDeg == 2 && g.nodes[n].totalH >= 1 && (allSingleRing || adjRingCarbonyl)) {
                                                                            nhHydroCandidates.push_back(n);
                                                                        }
                                                                        continue;
                                                                    }
                                                                    bool hasExoDbl = false;
                                                                    for (size_t j = 0; j < g.nodes[n].neighbors.size(); ++j) {
                                                                        if (!realComponentGraphUnion.count(g.nodes[n].neighbors[j]) && g.nodes[n].bondOrders[j] >= 2) hasExoDbl = true;
                                                                    }
                                                                    if (ringDeg == 2 && allSingleRing && !hasExoDbl) hydroNodesMC.insert(n);
                                                                }
                                                                if (!nhHydroCandidates.empty() &&
                                                                    (hydroNodesMC.size() + nhHydroCandidates.size()) % 2 == 0) {
                                                                    hydroNodesMC.insert(nhHydroCandidates.begin(), nhHydroCandidates.end());
                                                                }
                                                                FusedRingSystemInput rcInputGraph = rcInput;
                                                                bool rcGraphOk = true;
                                                                for (auto &ring : rcInputGraph.ringAtoms) {
                                                                    std::set<int> converted;
                                                                    for (int idx : ring) {
                                                                        auto it = indigoToGraphIdx.find(idx);
                                                                        if (it == indigoToGraphIdx.end()) { rcGraphOk = false; break; }
                                                                        converted.insert(it->second);
                                                                    }
                                                                    if (!rcGraphOk) break;
                                                                    ring = std::move(converted);
                                                                }
                                                                for (auto &cyc : rcInputGraph.ringDirectedCycles) {
                                                                    for (int &idx : cyc) {
                                                                        auto it = indigoToGraphIdx.find(idx);
                                                                        if (it == indigoToGraphIdx.end()) { rcGraphOk = false; break; }
                                                                        idx = it->second;
                                                                    }
                                                                    if (!rcGraphOk) break;
                                                                }
                                                                std::set<int> convInterior;
                                                                for (int idx : rcInputGraph.interiorAtoms) {
                                                                    auto it = indigoToGraphIdx.find(idx);
                                                                    if (it != indigoToGraphIdx.end()) convInterior.insert(it->second);
                                                                }
                                                                rcInputGraph.interiorAtoms = std::move(convInterior);
                                                                std::map<int, QString> periphMap = rcGraphOk
                                                                    ? computePeripheralNumberingGeneral(
                                                                          g, rcInputGraph, subNodes, hydroNodesMC, nullptr, false, pNodes)
                                                                    : std::map<int, QString>{};
                                                                QString baseForHydro = rcBase;
                                                                if (!periphMap.empty() && !rcBase.contains("H-")) {
                                                                    int mancudeSlotCount = 0;
                                                                    std::vector<int> exoOxoIH;
                                                                    for (int rn : realComponentGraphUnion) {
                                                                        if (hydroNodesMC.count(rn)) continue;
                                                                        int rz = g.nodes[rn].atomicNumber;
                                                                        if (rz == 8 || rz == 16 || rz == 34 || rz == 52) continue;
                                                                        int rDeg = 0;
                                                                        bool hasExoChalc = false;
                                                                        for (size_t ki = 0; ki < g.nodes[rn].neighbors.size(); ++ki) {
                                                                            int nb = g.nodes[rn].neighbors[ki];
                                                                            if (realComponentGraphUnion.count(nb)) {
                                                                                rDeg++;
                                                                            } else if (g.nodes[rn].bondOrders[ki] == 2 &&
                                                                                       (g.nodes[nb].atomicNumber == 8 || g.nodes[nb].atomicNumber == 16) &&
                                                                                       g.nodes[nb].neighbors.size() == 1) {
                                                                                hasExoChalc = true;
                                                                            }
                                                                        }
                                                                        if (rz == 7 && rDeg >= 3) continue;
                                                                        mancudeSlotCount++;
                                                                        if (rz == 6 && rDeg == 2 && hasExoChalc) exoOxoIH.push_back(rn);
                                                                    }
                                                                    if ((mancudeSlotCount % 2 == 1) && exoOxoIH.size() == 1 && periphMap.count(exoOxoIH[0])) {
                                                                        const QString &ihLoc = periphMap.at(exoOxoIH[0]);
                                                                        if (!ihLoc.isEmpty() && ihLoc.back().isDigit()) {
                                                                            baseForHydro = ihLoc + "H-" + rcBase;
                                                                        }
                                                                    }
                                                                }
                                                                QString effBase = baseForHydro;
                                                                if (!periphMap.empty() && !hydroNodesMC.empty() && hydroNodesMC.size() % 2 == 0) {
                                                                    std::vector<QString> hLocs;
                                                                    bool okH = true;
                                                                    for (int hn : hydroNodesMC) {
                                                                        if (!periphMap.count(hn) || periphMap[hn].endsWith("a") || periphMap[hn].endsWith("b")) { okH = false; break; }
                                                                        hLocs.push_back(periphMap[hn]);
                                                                    }
                                                                    if (okH) {
                                                                        std::sort(hLocs.begin(), hLocs.end(), locantLess);
                                                                        QString mpH = multiPrefix(static_cast<int>(hLocs.size()));
                                                                        if (!mpH.isEmpty()) {
                                                                            QStringList hl; for (const auto &s : hLocs) hl.append(s);
                                                                            QString hPfx = hl.join(",") + "-" + mpH + "hydro";
                                                                            effBase = hPfx + ((!baseForHydro.isEmpty() && baseForHydro[0].isDigit()) ? "-" : "") + baseForHydro;
                                                                        }
                                                                    }
                                                                }
                                                                QString fullNameMC, errMC;
                                                                if (!periphMap.empty() &&
                                                                    iupacAssembleFusedParentNameWithStereo(env, FusedAssembleQuery{effBase, periphMap, prep, realComponentGraphUnion,
                                                                                                      fullNameMC, errMC, {}, isoHandledStereo, isoHandledBonds})) {
                                                                    mcSuccess = true;
                                                                    mcName = fullNameMC;
                                                                }
                                                            }
                                                        }
                                                    }
                                                }
                                            }
                                        }
                                    }
}

} // namespace iupac_core
