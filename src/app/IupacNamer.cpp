#include "IupacNamer.h"
#include "IupacCoreInternal.h"
#include "IupacFusionNamer.h"
#include "RetainedRingMatcher.h"

namespace iupac_core {

QString tryNameAcyloxySubstituent(
    int oNode, int fromNode, const Graph &g, const std::vector<std::set<int>> &allIndependentRings,
    int mol, const std::map<int, QChar> &stereoByGraphId, std::set<int> *handledBranchStereoIds,
    const std::map<std::pair<int, int>, QChar> &branchBondStereo,
    std::set<std::pair<int, int>> *handledBranchBonds) {
    return iupacTryNameAcyloxySubstituentImpl(AcyloxySubQuery{
        oNode, fromNode, g, allIndependentRings, mol, stereoByGraphId,
        handledBranchStereoIds, branchBondStereo, handledBranchBonds});
}

QString tryNameAmidoSubstituent(
    int nNode, int fromNode, const Graph &g, const std::vector<std::set<int>> &allIndependentRings,
    int mol, const std::map<int, QChar> &stereoByGraphId, std::set<int> *handledBranchStereoIds,
    const std::map<std::pair<int, int>, QChar> &branchBondStereo,
    std::set<std::pair<int, int>> *handledBranchBonds, const std::set<int> &callerForbidden) {
    return iupacTryNameAmidoSubstituentImpl(AmidoSubQuery{
        nNode, fromNode, g, allIndependentRings, mol, stereoByGraphId,
        handledBranchStereoIds, branchBondStereo, handledBranchBonds, callerForbidden});
}

QString nameRingAsSubstituent(
    const Graph &g, const std::set<int> &ringNodes, int attachmentNode, int parentLinkNode,
    const std::vector<std::set<int>> &allIndependentRings,
    const std::set<int> &forbiddenNodes,
    const std::map<int, QChar> &stereoByGraphId,
    std::set<int> *handledBranchStereoIds,
    const std::map<int, int> &carbonSulfonamide,
    const std::map<int, int> &carbonSulfinamide,
    bool *outErr,
    int mol,
    const std::map<std::pair<int, int>, QChar> &branchBondStereo,
    std::set<std::pair<int, int>> *handledBranchBonds) {
    return iupacNameRingAsSubstituent(RingAsSubQuery{
        g, ringNodes, attachmentNode, parentLinkNode, allIndependentRings, forbiddenNodes,
        stereoByGraphId, handledBranchStereoIds, carbonSulfonamide, carbonSulfinamide,
        outErr, mol, branchBondStereo, handledBranchBonds});
}

RingAssemblyAnalysis computeRingAssemblyCandidates(
    const Graph &g, const std::set<int> &ringNodes, int attachmentNode, int parentLinkNode,
    const std::vector<std::set<int>> &allIndependentRings,
    const std::map<int, int> &carbonSulfonamide,
    const std::map<int, int> &carbonSulfinamide,
    int mol,
    int otherAttachNode,
    int otherLinkNode) {
    return iupacComputeRingAssemblyCandidatesImpl(RingAssemblyQuery{
        g, ringNodes, attachmentNode, parentLinkNode, allIndependentRings,
        carbonSulfonamide, carbonSulfinamide, mol, otherAttachNode, otherLinkNode});
}

std::vector<RingSystemNameResult> resolveSpiroComponentCandidates(
    const Graph &g,
    int mol,
    const std::map<int, int> &indigoToGraphIdx,
    const std::vector<std::set<int>> &allSSSRRings,
    int spiroAtom,
    const std::vector<int> &compRings,
    const std::set<int> &compNodes) {
    return iupacResolveSpiroComponentCandidatesImpl(SpiroCompResolveQuery{
        g, mol, indigoToGraphIdx, allSSSRRings, spiroAtom, compRings, compNodes});
}

QString nameRingSystemAsSubstituent(
    const Graph &g,
    int mol,
    int rootAtom,
    const std::set<int> &ringSystemNodes,
    const std::vector<std::set<int>> &allIndependentRings,
    const std::set<int> &forbiddenNodes,
    const std::map<int, QChar> &stereoByGraphId,
    int parentIdx,
    const std::map<int, int> &carbonSulfonamide,
    const std::map<int, int> &carbonSulfinamide,
    const std::function<void()> &ensureStereoFn,
    std::set<int> *handledBranchStereoIds,
    const std::map<std::pair<int, int>, QChar> &branchBondStereo,
    std::set<std::pair<int, int>> *handledBranchBonds) {
    return iupacNameRingSystemAsSubstituent(RingSystemAsSubQuery{
        g, mol, rootAtom, ringSystemNodes, allIndependentRings, forbiddenNodes,
        stereoByGraphId, parentIdx, carbonSulfonamide, carbonSulfinamide, ensureStereoFn,
        handledBranchStereoIds, branchBondStereo, handledBranchBonds});
}

QString nameBranchGraph(
    const Graph &g, int rootIdx, int parentIdx,
    const std::vector<std::set<int>> &allIndependentRings,
    const std::set<int> &forbiddenNodes,
    const std::map<int, QChar> &stereoByGraphId,
    std::set<int> *handledBranchStereoIds,
    int mol,
    const std::map<std::pair<int, int>, QChar> &branchBondStereo,
    std::set<std::pair<int, int>> *handledBranchBonds) {
    return iupacNameBranchGraph(BranchGraphQuery{
        g, rootIdx, parentIdx, allIndependentRings, forbiddenNodes,
        stereoByGraphId, handledBranchStereoIds, mol, branchBondStereo, handledBranchBonds});
}

QString nameAcyclicChainParentWithSubstituents(
    const Graph &g, const std::set<int> &seedCarbons, const std::set<int> &principalCarbons,
    const std::set<int> &excludeNodes, const std::vector<std::pair<int, QString>> &extraSubstituents,
    GroupType winningType, int acylHalideHalogenZ, int mol,
    const std::vector<std::set<int>> &allIndependentRings,
    const std::map<int, QChar> &stereoByGraphId, std::set<int> *handledBranchStereoIds,
    const std::map<std::pair<int, int>, QChar> &branchBondStereo,
    std::set<std::pair<int, int>> *handledBranchBonds, std::map<int, int> *outNodeLocants) {
    return iupacNameAcyclicChainParentImpl(AcyclicChainParentQuery{
        g, seedCarbons, principalCarbons, excludeNodes, extraSubstituents, winningType,
        acylHalideHalogenZ, mol, allIndependentRings, stereoByGraphId, handledBranchStereoIds,
        branchBondStereo, handledBranchBonds, outNodeLocants});
}

QString formatBranchStereoPrefix(
    const Graph &g, int rootIdx, int parentIdx, const std::map<int, QChar> &stereoByGraphId,
    std::set<int> &handledBranchStereoIds, const std::vector<std::set<int>> &allRings,
    const std::map<std::pair<int, int>, QChar> &branchBondStereo,
    std::set<std::pair<int, int>> *handledBranchBonds) {
    return iupacFormatBranchStereoPrefixImpl(BranchStereoQuery{
        g, rootIdx, parentIdx, stereoByGraphId, handledBranchStereoIds,
        allRings, branchBondStereo, handledBranchBonds});
}

QString spliceAcyclicBranchStereo(
    QString subName, const Graph &g, int rootIdx, int parentIdx,
    const std::vector<std::set<int>> &allIndependentRings,
    const std::map<int, QChar> &stereoByGraphId, std::set<int> *handledBranchStereoIds,
    const std::map<std::pair<int, int>, QChar> &branchBondStereo,
    std::set<std::pair<int, int>> *handledBranchBonds) {
    return iupacSpliceAcyclicBranchStereoImpl(SpliceBranchStereoQuery{
        std::move(subName), g, rootIdx, parentIdx, allIndependentRings, stereoByGraphId,
        handledBranchStereoIds, branchBondStereo, handledBranchBonds});
}

QString nameAmineSubstituentPrefix(
    int nNode, int fromNode, const Graph &g, const std::vector<std::set<int>> &allIndependentRings,
    const std::set<int> &forbiddenNodes, int mol, const std::map<int, QChar> &stereoByGraphId,
    std::set<int> *handledBranchStereoIds, const std::map<std::pair<int, int>, QChar> &branchBondStereo,
    std::set<std::pair<int, int>> *handledBranchBonds) {
    return iupacNameAmineSubstituentPrefixImpl(AmineSubPrefixQuery{
        nNode, fromNode, g, allIndependentRings, forbiddenNodes, mol,
        stereoByGraphId, handledBranchStereoIds, branchBondStereo, handledBranchBonds});
}

QString tryNameDiazenylSubstituent(
    int nNode, int fromNode, const Graph &g, const std::vector<std::set<int>> &allIndependentRings,
    const std::set<int> &forbiddenNodes, int mol, const std::map<int, QChar> &stereoByGraphId,
    std::set<int> *handledBranchStereoIds, const std::map<std::pair<int, int>, QChar> &branchBondStereo,
    std::set<std::pair<int, int>> *handledBranchBonds) {
    return iupacTryNameDiazenylSubstituentImpl(DiazenylSubQuery{
        nNode, fromNode, g, allIndependentRings, forbiddenNodes, mol,
        stereoByGraphId, handledBranchStereoIds, branchBondStereo, handledBranchBonds});
}

QString tryNameTriazenylSubstituent(
    int nNode, int fromNode, const Graph &g, const std::vector<std::set<int>> &allIndependentRings,
    const std::set<int> &forbiddenNodes, int mol, const std::map<int, QChar> &stereoByGraphId,
    std::set<int> *handledBranchStereoIds, const std::map<std::pair<int, int>, QChar> &branchBondStereo,
    std::set<std::pair<int, int>> *handledBranchBonds) {
    return iupacTryNameTriazenylSubstituentImpl(DiazenylSubQuery{
        nNode, fromNode, g, allIndependentRings, forbiddenNodes, mol,
        stereoByGraphId, handledBranchStereoIds, branchBondStereo, handledBranchBonds});
}

} // namespace iupac_core

using namespace iupac_core;

StereoResult iupacProcessDoubleBondStereo(
    int mol,
    const Graph &g,
    const std::set<int> &ringNodeSet,
    const std::map<int, int> &graphIdToLocant,
    std::map<int, QChar> &stereoByGraphId,
    std::map<std::pair<int, int>, QChar> &branchBondStereo,
    bool diagnosticOnly,
    const std::set<int> &allSSSRNodes) {
    return iupacProcessDoubleBondStereoImpl(DoubleBondStereoQuery{
        mol, g, ringNodeSet, graphIdToLocant, stereoByGraphId,
        branchBondStereo, diagnosticOnly, allSSSRNodes});
}

QString iupacNameFusedRingSubstituent(
    const Graph &g,
    int ringAtom,
    int exoNei,
    const std::set<int> &ringUnionNodes,
    const std::vector<std::set<int>> &allIndependentRings,
    int mol,
    bool allowPrincipalGroups,
    const std::map<int, QChar> &stereoByGraphId,
    std::set<int> *handledBranchStereoIds,
    const std::map<std::pair<int, int>, QChar> &branchBondStereo,
    std::set<std::pair<int, int>> *handledBranchBonds) {
    return iupacNameFusedRingSubstituentImpl(FusedRingSubQuery{
        g, ringAtom, exoNei, ringUnionNodes, allIndependentRings, mol,
        allowPrincipalGroups, stereoByGraphId, handledBranchStereoIds,
        branchBondStereo, handledBranchBonds});
}

IupacResult IupacNamer::generateName(int mol) {
    static thread_local int s_depth = 0;
    struct DepthGuard {
        DepthGuard() { ++s_depth; }
        ~DepthGuard() { --s_depth; }
    };
    const bool hadStereo = (s_depth == 0) && molHasStereoOrCisTrans(mol);
    IupacResult result;
    {
        DepthGuard guard;
        result = generateNameImpl(mol);
    }
    if (hadStereo && result.success && !nameHasStereoDescriptor(result.name) &&
        molHasEffectiveCipStereo(mol)) {
        return {false, "", "Stereochemistry in this structure is not supported for naming yet."};
    }
    if (result.success && result.status == NamingStatus::Failed) {
        result.status = NamingStatus::SystematicIupacName;
    }
    return result;
}

IupacResult IupacNamer::generateNameWithAtomLocants(int mol, std::map<int, QString> &outAtomLocants) {
    outAtomLocants.clear();
    ScopedAtomLocantCapture guard(&outAtomLocants, mol);
    return generateName(mol);
}

IupacResult IupacNamer::generateNameImpl(int mol) {
    ScopedNOxideMask nOxideMask(mol);
    int localMultAttachIndigoIdx = -1;
    int *localOutMultAttachLocant = nullptr;
    iupacConsumeMultAttachCapture(localMultAttachIndigoIdx, localOutMultAttachLocant);
    if (mol < 0) {
        return {false, "", "Invalid molecule handle."};
    }

    int ringCount = 0;
    if (auto preRes = iupacRunEarlyChargedAndSaltPreflight(mol, ringCount)) {
        return *preRes;
    }

    Graph g;
    IntIntMap indigoToGraphIdx;
    if (auto graphRes = iupacBuildGraphAndIsotopePreflight(mol, ringCount, g, indigoToGraphIdx)) {
        return *graphRes;
    }

    StereoLazyCache stereoCache(mol, indigoToGraphIdx);
    if (auto earlyRes = iupacTryEarlyAndSection4Parents(mol, ringCount, g, stereoCache)) {
        return *earlyRes;
    }

    HeteroClassificationState het;
    if (auto hetRes = iupacClassifyHeteroatomsAndRings(mol, ringCount, g, indigoToGraphIdx, het)) {
        return *hetRes;
    }

    if (auto symRes = iupacTryNameSymmetricTwoRingAssembly(mol, ringCount, g, het)) {
        return *symRes;
    }

    const ClassifyFGMapsRef fgInputMaps{
        het.carbonAzide, het.carbonSulfonicAcid, het.carbonSulfonamide, het.carbonSulfonylHalide,
        het.carbonSulfinylHalide, het.carbonSulfinicAcid, het.carbonSulfinamide, het.carbonThiol,
        het.carbonSelenol, het.carbonTellurol, het.carbonBoronicAcid, het.carbonBorinicAcid,
        het.carbonPhosphonicAcid, het.carbonPhosphinicAcid, het.carbonPhosphonicDihalide,
        het.carbonArsonicAcid, het.carbonArsinicAcid, het.carbonArsonicDihalide,
        het.carbonStibonicAcid, het.carbonStibinicAcid, het.carbonPhosphine};
    FunctionalGroupClassification fgcSubScan;
    if (!het.allSSSRRings.empty()) {
        fgcSubScan = iupacClassifyFunctionalGroupsImpl(
            ClassifyFGQuery{g, mol, het.allSSSRNodes, het.allSSSRRings, fgInputMaps});
    }

    const FusedRuntimeEnv fusedEnv{
        mol, indigoToGraphIdx, g, stereoCache.stereoByGraphId,
        stereoCache.ensureStereoFn, stereoCache.computeGraphBondCIPFn,
        het.allSSSRNodes, het.allSSSRRings, localMultAttachIndigoIdx, localOutMultAttachLocant,
        fgInputMaps, &fgcSubScan, het.phosphonicDihalideZ, het.arsonicDihalideZ,
        het.sulfonylHalideZ, het.sulfinylHalideZ,
        het.thioetherSulfurs, het.sulfoxideSulfurs, het.sulfoneSulfurs, het.disulfideSulfurs,
        het.selenoetherSeleniums, het.selenoxideSeleniums, het.selenoneSeleniums,
        het.telluroetherTelluriums, het.telluroxideTelluriums, het.telluroneTelluriums,
        het.allBorinicAcids, het.diselenideSeleniums, het.ditellurideTelluriums};

    PreDispatchRingSubState preSub;
    if (auto subRes = iupacCollectPreDispatchRingSubstituents(fusedEnv, ringCount, het.twoRingsAreDisjoint, preSub)) {
        return *subRes;
    }

    std::set<int> phase2ForcedRingNodeSet;
    std::map<std::pair<int, int>, QString> phase2ForcedRingSubstituentNames;
    std::set<int> phase2ForcedHandledStereoIds;
    std::set<std::pair<int, int>> phase2ForcedHandledBranchBonds;
    std::function<IupacResult()> namePhase2MonocyclicFn;
    Phase2CallbackEnv phase2Env{
        preSub.deferredSection5Error, phase2ForcedRingNodeSet, phase2ForcedRingSubstituentNames,
        phase2ForcedHandledStereoIds, phase2ForcedHandledBranchBonds, namePhase2MonocyclicFn};
    namePhase2MonocyclicFn = [&]() -> IupacResult {
        return iupacNamePhase2Monocyclic(fusedEnv, phase2Env);
    };

    bool multiRingHeteroLinkedChainParent = false;
    AcyclicDispatchInput acycIn{
        ringCount, preSub.deferredSection5Error, preSub.ringSubstituentInfos,
        preSub.allRingSubstituentNodes, multiRingHeteroLinkedChainParent};
    if (auto acycRes = iupacTryNamePhase1AcyclicOrRingSubChain(fusedEnv, acycIn)) return *acycRes;
    if (auto p26Res = iupacTryNamePhase26RetainedCage(fusedEnv, ringCount)) return *p26Res;
    if (auto p27Res = iupacTryNamePhase27BicyclicVonBaeyer(fusedEnv, ringCount)) return *p27Res;
    if (auto p275Res = iupacTryNamePhase27_5PolyVonBaeyer(fusedEnv, ringCount)) return *p275Res;
    if (auto dsRes = iupacTryNamePhase29DispiroAndSpirobiBicyclic(fusedEnv, ringCount)) return *dsRes;
    if (auto ps29Res = iupacTryNamePhase29_3UnbranchedPolyspiro(fusedEnv, ringCount)) return *ps29Res;
    if (auto sp28Res = iupacTryNamePhase28SpiroAndEpoxyNaphthalene(fusedEnv, ringCount)) return *sp28Res;
    if (auto p29_4Res = iupacTryNamePhase29_4PolycyclicSpiro(fusedEnv, ringCount)) return *p29_4Res;
    if (auto topoRes = iupacTryNameFusionTopologyAndAssemblies(fusedEnv)) return *topoRes;

    RingSystemNameResult p31 = namePhase31BenzoFusion(g, mol, indigoToGraphIdx, ringCount);
    if (!p31.success && p31.error != "Phase 31: no match") {
        return {false, "", p31.error};
    }
    if (auto p31Res = iupacTryFinishPhase31AndPhase32Purine(fusedEnv, ringCount, p31)) return *p31Res;
    if (auto p33Res = iupacTryNamePhase33PentaleneAnd34Pyrrolizine(fusedEnv, ringCount)) return *p33Res;
    if (auto qzRes = iupacTryNamePhase34_5QuinolizineAnd35TwoHetero(fusedEnv, ringCount)) return *qzRes;
    if (auto mcRes = iupacTryNameMultiComponentRingSystem(fusedEnv, phase2Env)) return *mcRes;
    if (auto p44Res = iupacTryNamePhase44MultiRingSystem(fusedEnv, ringCount, phase2Env)) return *p44Res;
    if (auto p3Res = iupacTryNamePhase3TwoRingSystem(fusedEnv, ringCount, phase2Env)) return *p3Res;

    return namePhase2MonocyclicFn();
}
