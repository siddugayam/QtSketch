#include "IupacCoreInternal.h"
#include "BareFusedHydrocarbonNamer.h"
#include "FusionConstruction.h"
#include "PeripheralNumbering.h"
#include "NameAssembly.h"
#include <algorithm>

namespace iupac_core {

std::optional<IupacResult> iupacTryNamePeriAndP25_5Fused(const FusedRuntimeEnv &env,
                                                         const FusionTopologyState &topo) {
    int mol = env.mol;
    const Graph &g = env.g;
    const std::set<int> &allSSSRNodes = env.allSSSRNodes;
    const std::vector<std::set<int>> &allSSSRRings = env.allSSSRRings;
    auto prepareFusedParentContext = [&](const std::set<int> &ringNodeSet, const FunctionalGroupClassification &fgcIn, const std::set<int> &extraSkipNodes = {}) -> PreparedFusedContext { return iupacPrepareFusedParentContext(env, ringNodeSet, fgcIn, extraSkipNodes); };
    auto hasAcyclicChainSeniorGroup = [&](const std::set<int> &systemNodes, const FunctionalGroupClassification &fgcIn) -> bool { return iupacHasAcyclicChainSeniorGroup(env, systemNodes, fgcIn); };
    auto assembleFusedParentNameWithStereo = [&](const QString &baseStem, const std::map<int, QString> &locantMap, const PreparedFusedContext &prep, const std::set<int> &allSys, QString &outFullName, QString &outError, const std::set<int> &extraS = {}, const std::set<std::pair<int, int>> &extraB = {}, const std::function<void(QString &)> &postFn = {}) -> bool { return iupacAssembleFusedParentNameWithStereo(env, FusedAssembleQuery{baseStem, locantMap, prep, allSys, outFullName, outError, {}, extraS, extraB, postFn}); };
    auto tryNameSubstitutedRetainedSystem = [&](bool allowAllC, bool checkPref, const std::vector<std::set<int>> *overrideR = nullptr) -> std::optional<IupacResult> { return iupacTryNameSubstitutedRetainedSystem(env, RetainedSubSystemQuery{allowAllC, checkPref, overrideR}); };
    auto tryAssemblePolycyclicVonBaeyerParent = [&](const std::set<int> &rUnion, const std::vector<std::pair<int, QString>> &extraSubs, const std::set<int> &extraSkip, IupacResult &outRes, bool allowGen = false, const std::set<int> &extraS = {}, const std::set<std::pair<int, int>> &extraB = {}) -> bool { return iupacTryAssemblePolycyclicVonBaeyerParent(env, VonBaeyerAssembleQuery{rUnion, extraSubs, extraSkip, outRes, allowGen, false, extraS, extraB}); };
    auto translateDirectionOutputToGraph = [&](const FusedRingSystemInput &in, FusedRingSystemInput &out) -> bool { return iupacTranslateDirectionOutputToGraph(env, in, out); };
    const int N_rings = topo.nRings;
    const bool hasPeri = topo.hasPeri;
    const bool hasP25_5 = topo.hasP25_5;
    const int numRingComponents = topo.numRingComponents;
    bool matched = true;
    IupacResult outRes = [&](bool &didMatch) -> IupacResult {
        if (hasP25_5 && numRingComponents <= 1) {
            bool hasExoSub = (allSSSRNodes.size() != g.nodes.size());
            bool hasSaturatedCarbon = false;
            for (int n : allSSSRNodes) {
                if (g.nodes[n].atomicNumber == 6) {
                    int doubleOrAromCount = 0;
                    for (int order : g.nodes[n].bondOrders) {
                        if (order >= 2) doubleOrAromCount++;
                    }
                    if (doubleOrAromCount == 0) { hasSaturatedCarbon = true; break; }
                }
            }
            FusedRingSystemInput detectedInput = detectFusedRingDirections(mol);
            if (!detectedInput.ringSizes.empty()) {
                auto c2 = tryNameBareFusedHydrocarbon(mol, g, detectedInput);
                if (c2.disposition == BareFusedDisposition::Named) return c2.result;
                if (c2.disposition == BareFusedDisposition::Rejected) return {false, "", c2.message};
                if (auto resRetained = tryNameSubstitutedRetainedSystem(true, false)) {
                    return *resRetained;
                }
                ComponentTree tree = decomposeComponentTree(g, allSSSRRings, detectedInput, mol);
                if (hitsFr32Limitation(tree)) {
                    if (!hasExoSub && !hasSaturatedCarbon) {
                        QString alt1 = nameBySkeletalReplacementFallback(tree, g, allSSSRRings, mol);
                        if (!alt1.isEmpty()) return {true, alt1, "", NamingStatus::SystematicIupacName};
                        QString alt2 = nameByLessPreferredParentFallback(g, allSSSRRings, detectedInput, mol);
                        if (!alt2.isEmpty()) return {true, alt2, "", NamingStatus::SystematicIupacName};
                        QString alt3 = nameByBridgedFusedFallback(g, allSSSRRings, detectedInput, mol);
                        if (!alt3.isEmpty()) return {true, alt3, "", NamingStatus::SystematicIupacName};
                    }

                    IupacResult polyP25Res1;
                    if (tryAssemblePolycyclicVonBaeyerParent(allSSSRNodes, {}, {}, polyP25Res1, true)) {
                        return polyP25Res1;
                    }
                    return {false, "", "three-component ortho- and peri-fused systems (P-25.5) are not yet supported."};
                }
                if (!hasSaturatedCarbon && tree.valid && (tree.components.size() >= 2 || (tree.components.size() == 1 && N_rings >= 4))) {
                    QString name = constructFusionName(tree, g, mol);
                    if (!name.isEmpty()) {
                        if (!hasExoSub) {
                            return {true, name, "", NamingStatus::SystematicIupacName};
                        }
                        FunctionalGroupClassification fgcPeri = iupacClassifyFunctionalGroupsImpl(ClassifyFGQuery{env.g, env.mol, allSSSRNodes, env.allSSSRRings, env.fg});
                        if (!fgcPeri.hasEarlyResult && !hasAcyclicChainSeniorGroup(allSSSRNodes, fgcPeri)) {
                            PreparedFusedContext prep = prepareFusedParentContext(allSSSRNodes, fgcPeri);
                            if (prep.supported) {
                                std::set<int> principalNodes(prep.ctx.principalRingAtoms.begin(), prep.ctx.principalRingAtoms.end());
                                std::set<int> subNodes;
                                for (const auto &es : prep.extraSubs) subNodes.insert(es.first);
                                for (int n : allSSSRNodes) {
                                    for (int nei : g.nodes[n].neighbors) {
                                        if (!allSSSRNodes.count(nei) && g.nodes[nei].atomicNumber != 1 && !prep.ctx.handledExocyclicNeighbors.count(nei)) {
                                            subNodes.insert(n);
                                        }
                                    }
                                }
                                FusedRingSystemInput detectedInputGraph;
                                std::map<int, QString> periphMap = translateDirectionOutputToGraph(detectedInput, detectedInputGraph)
                                    ? computePeripheralNumberingGeneral(
                                          g, detectedInputGraph, subNodes, {}, nullptr, false, principalNodes)
                                    : std::map<int, QString>{};
                                QString fullName, errMsg;
                                if (!periphMap.empty() && assembleFusedParentNameWithStereo(name, periphMap, prep, allSSSRNodes, fullName, errMsg)) {
                                    return {true, fullName, "", NamingStatus::SystematicIupacName};
                                }
                            }
                        }
                    }
                }
                IupacResult polyP25Res2;
                if (tryAssemblePolycyclicVonBaeyerParent(allSSSRNodes, {}, {}, polyP25Res2, true)) {
                    return polyP25Res2;
                }
                int nInterior = static_cast<int>(detectedInput.interiorAtoms.size());
                return {false, "", (nInterior >= 2)
                    ? "ring systems with multiple interior atoms (interior-atom ordering) are not yet supported."
                    : "peri-fused hydrocarbon system not yet supported (Stage C2 scope: bare acenaphthylene, phenalene)."};
            }
            {
                ComponentTree fallbackTree = decomposeComponentTree(g, allSSSRRings, detectedInput, mol);
                if (!hasExoSub && !hasSaturatedCarbon) {
                    if (fallbackTree.valid && fallbackTree.components.size() == 1 && N_rings >= 4) {
                        QString name = constructFusionName(fallbackTree, g, mol);
                        if (!name.isEmpty()) return {true, name, "", NamingStatus::SystematicIupacName};
                    }
                    if (hitsFr32Limitation(fallbackTree) || fallbackTree.components.size() >= 2) {
                        QString alt1 = nameBySkeletalReplacementFallback(fallbackTree, g, allSSSRRings, mol);
                        if (!alt1.isEmpty()) return {true, alt1, "", NamingStatus::SystematicIupacName};
                        QString alt2 = nameByLessPreferredParentFallback(g, allSSSRRings, detectedInput, mol);
                        if (!alt2.isEmpty()) return {true, alt2, "", NamingStatus::SystematicIupacName};
                        QString alt3 = nameByBridgedFusedFallback(g, allSSSRRings, detectedInput, mol);
                        if (!alt3.isEmpty()) return {true, alt3, "", NamingStatus::SystematicIupacName};
                    }
                }
            }
            IupacResult polyP25Res3;
            if (tryAssemblePolycyclicVonBaeyerParent(allSSSRNodes, {}, {}, polyP25Res3, true)) {
                return polyP25Res3;
            }
            if (!detectedInput.error.empty()) {
                return {false, "", detectedInput.error.c_str()};
            }
            return {false, "", "three-component ortho- and peri-fused systems (P-25.5) are not yet supported."};
        }
        if (hasPeri && numRingComponents <= 1) {
            bool hasExoSub = (allSSSRNodes.size() != g.nodes.size());
            bool hasSaturatedCarbon = false;
            for (int n : allSSSRNodes) {
                if (g.nodes[n].atomicNumber == 6) {
                    int doubleOrAromCount = 0;
                    for (int order : g.nodes[n].bondOrders) {
                        if (order >= 2) doubleOrAromCount++;
                    }
                    if (doubleOrAromCount == 0) { hasSaturatedCarbon = true; break; }
                }
            }
            if (auto resRetained = tryNameSubstitutedRetainedSystem(false, false)) {
                return *resRetained;
            }
            FusedRingSystemInput detectedInput = detectFusedRingDirections(mol);
            if (!detectedInput.ringSizes.empty()) {
                auto c2 = tryNameBareFusedHydrocarbon(mol, g, detectedInput);
                if (c2.disposition == BareFusedDisposition::Named) return c2.result;
                if (c2.disposition == BareFusedDisposition::Rejected) return {false, "", c2.message};
                if (auto resRetained = tryNameSubstitutedRetainedSystem(true, false)) {
                    return *resRetained;
                }
                ComponentTree tree = decomposeComponentTree(g, allSSSRRings, detectedInput, mol);
                if (hitsFr32Limitation(tree)) {
                    if (!hasExoSub && !hasSaturatedCarbon) {
                        QString alt1 = nameBySkeletalReplacementFallback(tree, g, allSSSRRings, mol);
                        if (!alt1.isEmpty()) return {true, alt1, "", NamingStatus::SystematicIupacName};
                        QString alt2 = nameByLessPreferredParentFallback(g, allSSSRRings, detectedInput, mol);
                        if (!alt2.isEmpty()) return {true, alt2, "", NamingStatus::SystematicIupacName};
                        QString alt3 = nameByBridgedFusedFallback(g, allSSSRRings, detectedInput, mol);
                        if (!alt3.isEmpty()) return {true, alt3, "", NamingStatus::SystematicIupacName};
                    }

                    IupacResult polyPeriRes1;
                    if (tryAssemblePolycyclicVonBaeyerParent(allSSSRNodes, {}, {}, polyPeriRes1, true)) {
                        return polyPeriRes1;
                    }
                    return {false, "", "ortho- and peri-fused ring systems (P-25.3.1.1.2) are not yet supported."};
                }
                if (!hasSaturatedCarbon && tree.valid && (tree.components.size() >= 2 || (tree.components.size() == 1 && N_rings >= 4))) {
                    QString name = constructFusionName(tree, g, mol);
                    if (!name.isEmpty()) {
                        if (!hasExoSub && !molHasStereoOrCisTrans(mol)) {
                            return {true, name, "", NamingStatus::SystematicIupacName};
                        }
                        FunctionalGroupClassification fgcPeri = iupacClassifyFunctionalGroupsImpl(ClassifyFGQuery{env.g, env.mol, allSSSRNodes, env.allSSSRRings, env.fg});
                        if (!fgcPeri.hasEarlyResult && !hasAcyclicChainSeniorGroup(allSSSRNodes, fgcPeri)) {
                            PreparedFusedContext prep = prepareFusedParentContext(allSSSRNodes, fgcPeri);
                            if (prep.supported) {
                                std::set<int> principalNodes(prep.ctx.principalRingAtoms.begin(), prep.ctx.principalRingAtoms.end());
                                std::set<int> subNodes;
                                for (const auto &es : prep.extraSubs) subNodes.insert(es.first);
                                for (int n : allSSSRNodes) {
                                    for (int nei : g.nodes[n].neighbors) {
                                        if (!allSSSRNodes.count(nei) && g.nodes[nei].atomicNumber != 1 && !prep.ctx.handledExocyclicNeighbors.count(nei)) {
                                            subNodes.insert(n);
                                        }
                                    }
                                }
                                FusedRingSystemInput detectedInputGraph;
                                std::map<int, QString> periphMap = translateDirectionOutputToGraph(detectedInput, detectedInputGraph)
                                    ? computePeripheralNumberingGeneral(
                                          g, detectedInputGraph, subNodes, {}, nullptr, false, principalNodes)
                                    : std::map<int, QString>{};
                                QString fullName, errMsg;
                                if (!periphMap.empty() && assembleFusedParentNameWithStereo(name, periphMap, prep, allSSSRNodes, fullName, errMsg)) {
                                    return {true, fullName, "", NamingStatus::SystematicIupacName};
                                }
                            }
                        }
                    }
                }
                IupacResult polyPeriRes2;
                if (tryAssemblePolycyclicVonBaeyerParent(allSSSRNodes, {}, {}, polyPeriRes2, true)) {
                    return polyPeriRes2;
                }
                int nInterior = static_cast<int>(detectedInput.interiorAtoms.size());
                return {false, "", (nInterior >= 2)
                    ? "ring systems with multiple interior atoms (interior-atom ordering) are not yet supported."
                    : "peri-fused hydrocarbon system not yet supported (Stage C2 scope: bare acenaphthylene, phenalene)."};
            }
            {
                if (!hasExoSub && !hasSaturatedCarbon) {
                    ComponentTree fallbackTree = decomposeComponentTree(g, allSSSRRings, detectedInput, mol);
                    if (hitsFr32Limitation(fallbackTree) || fallbackTree.components.size() >= 2) {
                        QString alt1 = nameBySkeletalReplacementFallback(fallbackTree, g, allSSSRRings, mol);
                        if (!alt1.isEmpty()) return {true, alt1, "", NamingStatus::SystematicIupacName};
                        QString alt2 = nameByLessPreferredParentFallback(g, allSSSRRings, detectedInput, mol);
                        if (!alt2.isEmpty()) return {true, alt2, "", NamingStatus::SystematicIupacName};
                        QString alt3 = nameByBridgedFusedFallback(g, allSSSRRings, detectedInput, mol);
                        if (!alt3.isEmpty()) return {true, alt3, "", NamingStatus::SystematicIupacName};
                    }
                }
            }
            IupacResult polyPeriRes3;
            if (tryAssemblePolycyclicVonBaeyerParent(allSSSRNodes, {}, {}, polyPeriRes3, true)) {
                return polyPeriRes3;
            }
            if (!detectedInput.error.empty()) {
                return {false, "", detectedInput.error.c_str()};
            }
            return {false, "", "ortho- and peri-fused ring systems (P-25.3.1.1.2) are not yet supported."};
        }
        didMatch = false;
        return {};
    }(matched);
    if (matched) return outRes;
    return std::nullopt;
}

std::optional<IupacResult> iupacTryNameFusionTopologyAndAssemblies(const FusedRuntimeEnv &env) {
    FusionTopologyState topo;
    iupacAnalyzeFusionTopology(env, topo);
    if (auto res = iupacTryNamePhase28_2PolycyclicRingAssembly(env, topo)) return res;
    if (auto res = iupacTryNamePhase28_3LinearRingAssembly(env, topo)) return res;
    if (auto res = iupacTryNamePhase30_5bBridgedFused(env, topo)) return res;
    return iupacTryNamePeriAndP25_5Fused(env, topo);
}

} // namespace iupac_core
