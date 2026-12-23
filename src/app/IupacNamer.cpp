#include "IupacNamer.h"
#include "IupacCoreInternal.h"
#include "IupacFusionNamer.h"
#include "RetainedRingMatcher.h"
#include "indigo.h"

namespace iupac_core {

QString tryNameAcyloxySubstituent(const AcyloxySubQuery &q) {
    return iupacTryNameAcyloxySubstituentImpl(q);
}

QString tryNameAmidoSubstituent(const AmidoSubQuery &q) {
    return iupacTryNameAmidoSubstituentImpl(q);
}

QString nameRingAsSubstituent(const RingAsSubQuery &q) {
    return iupacNameRingAsSubstituent(q);
}

RingAssemblyAnalysis computeRingAssemblyCandidates(const RingAssemblyQuery &q) {
    return iupacComputeRingAssemblyCandidatesImpl(q);
}

std::vector<RingSystemNameResult> resolveSpiroComponentCandidates(const SpiroCompResolveQuery &q) {
    return iupacResolveSpiroComponentCandidatesImpl(q);
}

QString nameRingSystemAsSubstituent(const RingSystemAsSubQuery &q) {
    return iupacNameRingSystemAsSubstituent(q);
}

QString nameBranchGraph(const BranchGraphQuery &q) {
    return iupacNameBranchGraph(q);
}

QString nameAcyclicChainParentWithSubstituents(const AcyclicChainParentQuery &q) {
    return iupacNameAcyclicChainParentImpl(q);
}

QString formatBranchStereoPrefix(const BranchStereoQuery &q) {
    return iupacFormatBranchStereoPrefixImpl(q);
}

QString spliceAcyclicBranchStereo(const SpliceBranchStereoQuery &q) {
    return iupacSpliceAcyclicBranchStereoImpl(q);
}

QString nameAmineSubstituentPrefix(const AmineSubPrefixQuery &q) {
    return iupacNameAmineSubstituentPrefixImpl(q);
}

QString tryNameDiazenylSubstituent(const DiazenylSubQuery &q) {
    return iupacTryNameDiazenylSubstituentImpl(q);
}

QString tryNameTriazenylSubstituent(const DiazenylSubQuery &q) {
    return iupacTryNameTriazenylSubstituentImpl(q);
}

} // namespace iupac_core

using namespace iupac_core;

StereoResult iupacProcessDoubleBondStereo(const FusionDoubleBondStereoQuery &q) {
    return iupacProcessDoubleBondStereoImpl(DoubleBondStereoQuery{
        q.mol, q.g, q.ringNodeSet, q.graphIdToLocant, q.stereoByGraphId,
        q.branchBondStereo, q.diagnosticOnly, q.allSSSRNodes});
}

QString iupacNameFusedRingSubstituent(const FusedRingSubArgs &q) {
    return iupacNameFusedRingSubstituentImpl(FusedRingSubQuery{
        q.g, q.ringAtom, q.exoNei, q.ringUnionNodes, q.allIndependentRings, q.mol,
        q.allowPrincipalGroups, q.stereoByGraphId, q.handledBranchStereoIds,
        q.branchBondStereo, q.handledBranchBonds});
}

namespace {

bool molHasSparseAtomIndices(int mol) {
    if (mol < 0) return false;
    const int it = indigoIterateAtoms(mol);
    if (it < 0) return false;
    int expected = 0;
    bool sparse = false;
    int ah = 0;
    while ((ah = indigoNext(it)) > 0) {
        if (indigoIndex(ah) != expected) sparse = true;
        ++expected;
        indigoFree(ah);
        if (sparse) break;
    }
    indigoFree(it);
    return sparse;
}

bool mapCompactToOriginalIndices(int origMol, int compactMol, std::map<int, int> &outCompactToOrig) {
    outCompactToOrig.clear();
    const int itO = indigoIterateAtoms(origMol), itC = indigoIterateAtoms(compactMol);
    bool ok = (itO >= 0 && itC >= 0);
    while (ok) {
        const int aO = indigoNext(itO), aC = indigoNext(itC);
        if (aO <= 0 || aC <= 0) {
            if (aO > 0) indigoFree(aO);
            if (aC > 0) indigoFree(aC);
            if (aO != 0 || aC != 0) ok = false;
            break;
        }
        outCompactToOrig[indigoIndex(aC)] = indigoIndex(aO);
        indigoFree(aO);
        indigoFree(aC);
    }
    if (itO >= 0) indigoFree(itO);
    if (itC >= 0) indigoFree(itC);
    return ok;
}

} // namespace

IupacResult IupacNamer::generateName(int mol) {
    static thread_local int s_depth = 0;
    struct DepthGuard {
        DepthGuard() { ++s_depth; }
        ~DepthGuard() { --s_depth; }
    };
    if (s_depth == 0 && molHasSparseAtomIndices(mol)) {
        const int compact = indigoClone(mol);
        if (compact < 0) return {false, "", "Invalid molecule handle."};
        IupacResult res = generateName(compact);
        indigoFree(compact);
        return res;
    }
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
    if (molHasSparseAtomIndices(mol)) {
        const int compact = indigoClone(mol);
        if (compact < 0) return {false, "", "Invalid molecule handle."};
        std::map<int, int> compactToOrig;
        if (!mapCompactToOriginalIndices(mol, compact, compactToOrig)) {
            indigoFree(compact);
            return {false, "", "Invalid molecule handle."};
        }
        std::map<int, QString> compactLocs;
        ScopedAtomLocantCapture guard(&compactLocs, compact);
        IupacResult res = generateName(compact);
        indigoFree(compact);
        if (res.success) {
            for (const auto &kv : compactLocs) {
                const auto mIt = compactToOrig.find(kv.first);
                if (mIt != compactToOrig.end()) outAtomLocants[mIt->second] = kv.second;
            }
        }
        return res;
    }
    ScopedAtomLocantCapture guard(&outAtomLocants, mol);
    IupacResult res = generateName(mol);
    if (!res.success) outAtomLocants.clear();
    return res;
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
    IupacResult finalRes = [&]() -> IupacResult {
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
    }();
    if (finalRes.success && stereoCache.hasUnresolvedAbsStereo) {
        return {false, "", "Stereochemistry in this structure is not supported for naming yet."};
    }
    return finalRes;
}
