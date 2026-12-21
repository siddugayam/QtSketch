#pragma once

#include "IupacCoreRingInternal.h"

namespace iupac_core {

// 1. IupacRetainedCageNamer.cpp
std::pair<bool, int> iupacRingSeniorityRank(const FusedRuntimeEnv &env, const std::set<int> &candRing);
int iupacCountPrincipalGroupSites(const FusedRuntimeEnv &env, const std::set<int> &candRing, int targetRank);
bool iupacTranslateDirectionOutputToGraph(const FusedRuntimeEnv &env, const FusedRingSystemInput &in,
                                          FusedRingSystemInput &out);
std::optional<IupacResult> iupacTryNamePhase26RetainedCage(const FusedRuntimeEnv &env, int ringCount);

// 2-3. IupacBicyclicPhase27Prep.cpp & IupacBicyclicPhase27Assemble.cpp
void iupacPrepareBicyclicPhase27(const FusedRuntimeEnv &env, int ringCount, BicyclicPhase27State &st);
std::optional<IupacResult> iupacTryNamePhase27BicyclicVonBaeyer(const FusedRuntimeEnv &env, int ringCount);

// 4. IupacPolyVonBaeyerPolyspiroNamer.cpp
std::optional<IupacResult> iupacTryNamePhase27_5PolyVonBaeyer(const FusedRuntimeEnv &env, int ringCount);
std::optional<IupacResult> iupacTryNamePhase29_3UnbranchedPolyspiro(const FusedRuntimeEnv &env, int ringCount);

// 5. IupacDispiroSpirobiBicyclicNamer.cpp
std::optional<IupacResult> iupacTryNamePhase29DispiroAndSpirobiBicyclic(const FusedRuntimeEnv &env, int ringCount);

// 6. IupacTwoRingSpiroEpoxyPolySpiroNamer.cpp
std::optional<IupacResult> iupacTryNamePhase28SpiroAndEpoxyNaphthalene(const FusedRuntimeEnv &env, int ringCount);
std::optional<IupacResult> iupacTryNamePhase29_4PolycyclicSpiro(const FusedRuntimeEnv &env, int ringCount);

// 7-10. IupacFusionTopologyPolyAssemblyNamer.cpp, IupacLinearRingAssemblyNamer.cpp,
//       IupacBridgedFusedPolycyclicNamer.cpp & IupacPeriFusedPolycyclicNamer.cpp
void iupacAnalyzeFusionTopology(const FusedRuntimeEnv &env, FusionTopologyState &topo);
std::optional<IupacResult> iupacTryNamePhase28_2PolycyclicRingAssembly(const FusedRuntimeEnv &env,
                                                                       const FusionTopologyState &topo);
std::optional<IupacResult> iupacTryNamePhase28_3LinearRingAssembly(const FusedRuntimeEnv &env,
                                                                   const FusionTopologyState &topo);
std::optional<IupacResult> iupacTryNamePhase30_5bBridgedFused(const FusedRuntimeEnv &env,
                                                              const FusionTopologyState &topo);
std::optional<IupacResult> iupacTryNamePeriAndP25_5Fused(const FusedRuntimeEnv &env,
                                                         const FusionTopologyState &topo);
std::optional<IupacResult> iupacTryNameFusionTopologyAndAssemblies(const FusedRuntimeEnv &env);

// 11. IupacBenzoHeteroPurineNamer.cpp
std::optional<IupacResult> iupacTryFinishPhase31AndPhase32Purine(const FusedRuntimeEnv &env, int ringCount,
                                                                 const RingSystemNameResult &p31);

// 12. IupacPentalenePyrrolizineNamer.cpp
std::optional<IupacResult> iupacTryNamePhase33PentaleneAnd34Pyrrolizine(const FusedRuntimeEnv &env, int ringCount);

// 13. IupacQuinolizineHeteroBicyclicNamer.cpp
std::optional<IupacResult> iupacTryNamePhase34_5QuinolizineAnd35TwoHetero(const FusedRuntimeEnv &env, int ringCount);

// 14. IupacSymmetricMultiplicativePairNamer.cpp
IupacResult iupacTryNameSymmetricMultiplicativePair(const FusedRuntimeEnv &env, const std::set<int> &ringA,
                                                    const std::set<int> &ringB);

// 15-16. IupacPhase44FusedChainNamer.cpp & IupacPhase44DisjointMultiRingNamer.cpp
std::optional<IupacResult> iupacTryNamePhase44ConnectedFusion(const FusedRuntimeEnv &env, int ringCount,
                                                              Phase44WorkState &ws);
std::optional<IupacResult> iupacTryNamePhase44MultiRingSystem(const FusedRuntimeEnv &env, int ringCount,
                                                              Phase2CallbackEnv &p2);

// 17-18. IupacPhase3DirectRingPairNamer.cpp & IupacPhase3BiphenylAndNaphthaleneNamer.cpp
std::optional<IupacResult> iupacTryNamePhase3DirectEligiblePair(const FusedRuntimeEnv &env, int ringCount,
                                                                Phase2CallbackEnv &p2, Phase3WorkState &ws);
std::optional<IupacResult> iupacTryNamePhase3TwoRingSystem(const FusedRuntimeEnv &env, int ringCount,
                                                           Phase2CallbackEnv &p2);


// ===========================================================================
// WS3 Phase 21 (v173) modular structs and exported bridge entry points
// ===========================================================================

void iupacRecordMonoNOxideParentLocant(int mol, int indigoIdx, int locant);

struct RingSubstituentInfo {
    std::set<int> ringNodes;
    QString prefixName;
    int attachmentChainCarbon = -1;
    std::set<int> handledStereoIds;
    std::set<std::pair<int, int>> handledBondIds;
};

struct MonocyclicRingBond {
    int u = -1;
    int v = -1;
    int order = 0;
};

struct MonocyclicRingSignature {
    std::vector<int> ringChain;
    std::vector<int> heteroatomLocants;
    std::vector<int> heteroatomSeniorityAtLocants;
    std::vector<int> principalLocants;
    std::vector<int> doubleBondLocants;
    std::vector<int> tripleBondLocants;
    std::vector<int> substituentLocants;
    std::vector<std::pair<QString, int>> namedSubstituents;
    std::set<int> handledBranchStereoIds;
    std::set<std::pair<int, int>> handledBranchBonds;
    std::vector<int> hydroLocants;
    int indicatedH = 0;
    int multAttachLocant = -1;
    int nOxideLocant = 999999;
};

struct MonocyclicWorkState {
    std::set<int> ringNodeSet;
    int ringSize = 0;
    std::vector<int> ringCycle;
    std::vector<MonocyclicRingBond> ringBonds;
    std::vector<int> ringHeteroNodes;
    RingType rType = RingType::CYCLOALKANE;
    QString parentNameRoot;
    std::vector<int> monocyclicHydroNodes;
    FunctionalGroupClassification fgc;
    GroupType combinedWinner = GroupType::NONE;
    GroupType winningRingGroup = GroupType::NONE;
    GroupType winningType = GroupType::NONE;
    std::set<int> principalCarbons;
    std::vector<std::vector<int>> ringCandidates;
    std::map<std::pair<int, int>, QChar> branchBondStereo;
    std::vector<MonocyclicRingSignature> ringSignatures;
    MonocyclicRingSignature bestSig;
    std::map<int, int> graphIdToLocant;
    int monocyclicAddedHLocant = -1;
    bool usedNSubstituentPrefix = false;
    NSubstituentPrefixResult preMonoNSub;
    QString preMonoEsterPrefix;
    StereoResult stereoRes;
    std::optional<IupacResult> earlyResult;
};

struct AcyclicDispatchInput {
    int ringCount = 0;
    QString &deferredSection5Error;
    const std::vector<RingSubstituentInfo> &ringSubstituentInfos;
    const std::set<int> &allRingSubstituentNodes;
    bool &multiRingHeteroLinkedChainParent;
};

struct AcyclicCarbonStep {
    size_t i = 0;
    std::vector<int> doubleO;
    std::vector<int> singleO;
    std::vector<int> singleN;
    std::vector<int> tripleN;
    std::vector<int> halogens;
    std::vector<int> doubleS;
    std::vector<int> doubleN;
    std::vector<int> pseudohalides;
    bool consumed = false;
};

struct AcyclicPathSignature {
    std::vector<int> parentChain;
    std::vector<int> principalLocants;
    std::vector<int> doubleBondLocants;
    std::vector<int> tripleBondLocants;
    std::vector<int> substituentLocants;
    std::vector<std::pair<QString, int>> namedSubstituents;
    bool touchesDemotedRing = false;
};

struct AcyclicWorkState {
    std::map<int, std::vector<int>> carbonNitro;
    std::map<int, std::vector<int>> carbonNitroso;
    std::map<int, std::vector<int>> carbonIsocyanate;
    std::set<int> isocyanateCarbons;
    std::map<int, GroupType> carbonGroup;
    std::map<int, int> acylHalideHalogen;
    std::map<int, int> esterAlkylRoot;
    std::map<int, int> esterOxygen;
    std::set<int> etherOxygens;
    std::map<int, int> carbonHydroperoxide;
    std::map<int, int> carbonImine;
    std::vector<IupacResult> rootlessCarbResults;
    IupacResult firstRootlessCarbError;
    bool hasRootlessCarbError = false;
    int acylHalideZ = -1;
    std::vector<int> esterCarbons;
    GroupType winningType = GroupType::NONE;
    std::set<int> principalCarbons;
    std::vector<std::vector<int>> topPaths;
    std::vector<AcyclicPathSignature> directedSignatures;
    std::set<int> demotedRingCompNodes;
    AcyclicPathSignature bestSig;
    std::map<int, int> graphIdToLocant;
    std::map<std::pair<int, int>, QChar> branchBondStereo;
    std::set<int> handledBranchStereoIds;
    std::set<std::pair<int, int>> handledBranchBonds;
    StereoResult stereoRes;
    std::vector<int> parentChain;
    std::set<int> chainSet;
    std::map<int, QStringList> locantSubstituents;
    QString preEsterPrefix;
    bool usedNSubSection5 = false;
    NSubstituentPrefixResult preNSubSection5;
    bool fallThroughToMonocyclic = false;
    std::optional<IupacResult> earlyResult;
};

struct MultiCompWorkState {
    std::vector<std::set<int>> allRingsIndigo;
    std::map<int, std::vector<int>> componentsMC;
    std::vector<int> realComponentRoots;
    std::vector<int> isolatedRingIndices;
    std::optional<IupacResult> earlyResult;
};

struct MultiCompFusedOrChainQuery {
    const std::set<int> &sysNodes;
    const TwoRingHeteroResult *t2Opt = nullptr;
    const QString &baseNameIn;
    const std::map<int, QString> &locantMapIn;
    bool &outOk;
    QString &outName;
    bool requireSeniorGroup = false;
    const std::set<int> &extraHandledStereo = {};
    const std::set<std::pair<int, int>> &extraHandledBonds = {};
    const std::vector<RingSystemNameResult> *symCandsOpt = nullptr;
    bool isIndeneNormalize = false;
};

struct MultiCompComponentCtx {
    const MultiCompWorkState &mc;
    int realComponentRoot = -1;
    std::vector<std::set<int>> realComponentIndigo;
    std::set<int> realComponentGraphUnion;
    int realComponentSize = 0;
    bool isoOutranksReal = false;
    std::vector<std::pair<int, int>> isolatedAttachPairs;
    std::vector<std::set<int>> isolatedGraphRings;
    std::set<int> attachNodesSeen;
    std::set<int> extraIsoNodes;
    std::set<int> ring1G;
    std::set<int> ring2G;
    int freeValAtom = -1;
    int NC = 0;
    bool validFusionC = true;
    int endsC = 0;
    int centersC = 0;
    bool hasBranchingC = false;
    std::map<std::pair<int, int>, QChar> mcBondCIP;
    std::set<int> isoHandledStereo;
    std::set<std::pair<int, int>> isoHandledBonds;
    std::vector<std::pair<int, QString>> extraSubs;
    std::set<int> extraSubNeighborRingsNodes;
    std::set<int> extraHandledStereo;
    std::set<std::pair<int, int>> extraHandledBonds;
    bool mcSuccess = false;
    QString mcName;
};

// Subsystem B: Phase 2 Monocyclic Ring Path (5 modules)
bool iupacPrepareMonocyclicAndHeteroAcids(const FusedRuntimeEnv &env, const Phase2CallbackEnv &p2,
                                          MonocyclicWorkState &st);
bool iupacGenerateMonocyclicCandidates(const FusedRuntimeEnv &env, MonocyclicWorkState &st);
bool iupacScoreAndSelectMonocyclicCandidate(const FusedRuntimeEnv &env, const Phase2CallbackEnv &p2,
                                            MonocyclicWorkState &st);
bool iupacBuildMonocyclicStemAndCollectSubs(const FusedRuntimeEnv &env, MonocyclicWorkState &st);
IupacResult iupacAssembleMonocyclicName(const FusedRuntimeEnv &env, MonocyclicWorkState &st);
IupacResult iupacNamePhase2Monocyclic(const FusedRuntimeEnv &env, const Phase2CallbackEnv &p2);

// Subsystem C: Phase 1 Acyclic & Ring-Substituted Chain Parent (6 modules)
bool iupacAcyclicPreDispatchAndInit(const FusedRuntimeEnv &env, AcyclicDispatchInput &in, AcyclicWorkState &st);
bool iupacAcyclicScanCarbonStepA(const FusedRuntimeEnv &env, AcyclicCarbonStep &cs, AcyclicWorkState &st);
bool iupacRunAcyclicFunctionalScan(const FusedRuntimeEnv &env, AcyclicWorkState &st);
bool iupacSelectAcyclicCandidatePaths(const FusedRuntimeEnv &env, AcyclicDispatchInput &in, AcyclicWorkState &st);
bool iupacScoreAndSelectAcyclicPath(const FusedRuntimeEnv &env, const AcyclicDispatchInput &in, AcyclicWorkState &st);
bool iupacCollectAcyclicChainSubstituents(const FusedRuntimeEnv &env, const AcyclicDispatchInput &in,
                                          AcyclicWorkState &st);
IupacResult iupacAssembleAcyclicChainName(const FusedRuntimeEnv &env, AcyclicWorkState &st);
std::optional<IupacResult> iupacTryNamePhase1AcyclicOrRingSubChain(const FusedRuntimeEnv &env,
                                                                   AcyclicDispatchInput &in);

// Subsystem A: Multi-Component Ring Dispatch (5 modules)
bool iupacBuildMultiCompTopology(const FusedRuntimeEnv &env, MultiCompWorkState &mc);
void iupacTryFusedOrChainForMultiCompSystem(const FusedRuntimeEnv &env, const MultiCompFusedOrChainQuery &q);
void iupacTryMultiCompTwoRingFusedAndSpiro(const FusedRuntimeEnv &env, MultiCompComponentCtx &cc);
void iupacTryMultiCompTwoRingHeteroBicyclic(const FusedRuntimeEnv &env, MultiCompComponentCtx &cc);
void iupacTryMultiCompThreePlusRetainedAndFusion(const FusedRuntimeEnv &env, MultiCompComponentCtx &cc);
void iupacTryMultiCompThreePlusFallbackVBAndSpiro(const FusedRuntimeEnv &env, MultiCompComponentCtx &cc);
std::optional<IupacResult> iupacTryNameMultiComponentRingSystem(const FusedRuntimeEnv &env, Phase2CallbackEnv &p2);

// ===========================================================================
// WS3 Phase 22 (v176) final sub-1,500-line extraction structs & entry points
// ===========================================================================

using AtomLocantStrMap = std::map<int, QString>;

struct ScopedAtomLocantCapture {
    AtomLocantStrMap *prevMap;
    int prevMol;
    ScopedAtomLocantCapture(AtomLocantStrMap *m, int molH);
    ~ScopedAtomLocantCapture();
    ScopedAtomLocantCapture(const ScopedAtomLocantCapture &) = delete;
    ScopedAtomLocantCapture &operator=(const ScopedAtomLocantCapture &) = delete;
};

struct AtomLocantTrialGuard {
    AtomLocantStrMap trialMap;
    AtomLocantStrMap *outerMap = nullptr;
    explicit AtomLocantTrialGuard(int molH);
    ~AtomLocantTrialGuard();
    void commit();
    AtomLocantTrialGuard(const AtomLocantTrialGuard &) = delete;
    AtomLocantTrialGuard &operator=(const AtomLocantTrialGuard &) = delete;
};
void iupacCommitCapturedAtomLocants(int mol, const AtomLocantStrMap &locs);
void iupacMergeCapturedParentLocants(int mol, const Graph &g, const std::map<int, int> &locantOf);

struct ScopedNOxideMask {
    int prevIdx;
    int prevMol;
    bool active = false;
    explicit ScopedNOxideMask(int currentMol);
    ~ScopedNOxideMask();
    ScopedNOxideMask(const ScopedNOxideMask &) = delete;
    ScopedNOxideMask &operator=(const ScopedNOxideMask &) = delete;
};

void iupacConsumeMultAttachCapture(int &outIndigoIdx, int *&outLocantPtr);
void iupacRunWithActiveNOxide(int clonedMol, int nClonedIdx, IupacResult &outParentRes,
                              QString &outMonoLoc, bool &outSubEmitted);

struct StereoLazyCache {
    int mol = -1;
    const IntIntMap &indigoToGraphIdx;
    std::map<int, QChar> stereoByGraphId;
    bool stereoComputed = false;
    bool hasUnresolvedAbsStereo = false;
    bool bondCipComputed = false;
    std::map<std::pair<int, int>, QChar> cachedBondCIP;
    std::function<void()> ensureStereoFn;
    std::function<const std::map<std::pair<int, int>, QChar> &()> computeGraphBondCIPFn;

    StereoLazyCache(int m, const IntIntMap &i2g);
    StereoLazyCache(const StereoLazyCache &) = delete;
    StereoLazyCache &operator=(const StereoLazyCache &) = delete;
    StereoLazyCache(StereoLazyCache &&) = delete;
    StereoLazyCache &operator=(StereoLazyCache &&) = delete;
};

struct HeteroClassificationState {
    std::map<int, int> carbonSulfonicAcid;
    std::map<int, int> carbonSulfonamide;
    std::map<int, int> carbonSulfinicAcid;
    std::map<int, int> carbonSulfinamide;
    std::map<int, int> carbonThiol;
    std::map<int, int> carbonSelenol;
    std::map<int, int> carbonTellurol;
    std::set<int> thioetherSulfurs;
    std::set<int> sulfoxideSulfurs;
    std::set<int> sulfoneSulfurs;
    std::set<int> disulfideSulfurs;
    std::set<int> selenoetherSeleniums;
    std::set<int> selenoxideSeleniums;
    std::set<int> selenoneSeleniums;
    std::set<int> diselenideSeleniums;
    std::set<int> telluroetherTelluriums;
    std::set<int> telluroxideTelluriums;
    std::set<int> telluroneTelluriums;
    std::set<int> ditellurideTelluriums;
    std::map<int, std::vector<int>> carbonAzide;
    std::map<int, int> carbonPhosphine;
    std::map<int, int> carbonPhosphonicAcid;
    std::map<int, int> carbonPhosphinicAcid;
    std::map<int, int> carbonPhosphonicDihalide;
    std::map<int, int> phosphonicDihalideZ;
    std::map<int, int> carbonArsonicAcid;
    std::map<int, int> carbonArsinicAcid;
    std::map<int, int> carbonArsonicDihalide;
    std::map<int, int> arsonicDihalideZ;
    std::map<int, int> carbonStibonicAcid;
    std::map<int, int> carbonStibinicAcid;
    std::map<int, int> carbonBoronicAcid;
    std::map<int, int> carbonBorinicAcid;
    std::set<int> allBorinicAcids;
    std::map<int, int> carbonSulfonylHalide;
    std::map<int, int> sulfonylHalideZ;
    std::map<int, int> carbonSulfinylHalide;
    std::map<int, int> sulfinylHalideZ;
    std::set<int> allSSSRNodes;
    std::vector<std::set<int>> allSSSRRings;
    bool twoRingsAreDisjoint = false;
};

struct MonoRingExoAttachScan {
    int foundAttachChainNode = -1;
    int attachRingNode = -1;
    bool hasDirectExoGroup = false;
    int mainChainExoCount = 0;
    bool validSubstituent = true;
    std::vector<std::pair<int, int>> chainCCandidates;
    std::vector<std::pair<int, int>> esterOCandidates;
};

struct PreDispatchRingSubState {
    QString deferredSection5Error;
    std::vector<RingSubstituentInfo> ringSubstituentInfos;
    std::set<int> allRingSubstituentNodes;
};

std::optional<IupacResult> iupacRunEarlyChargedAndSaltPreflight(int mol, int &outRingCount);
std::optional<IupacResult> iupacBuildGraphAndIsotopePreflight(int mol, int ringCount, Graph &outGraph,
                                                              IntIntMap &outIndigoToGraphIdx);
std::vector<std::set<int>> iupacCollectLocalSSSRRings(int mol, const IntIntMap &indigoToGraphIdx);
std::optional<IupacResult> iupacTryEarlyAndSection4Parents(int mol, int ringCount, const Graph &g,
                                                           StereoLazyCache &stereoCache);
std::optional<IupacResult> iupacClassifyHeteroatomsAndRings(int mol, int ringCount, const Graph &g,
                                                            const IntIntMap &indigoToGraphIdx,
                                                            HeteroClassificationState &het);
std::optional<IupacResult> iupacTryNameSymmetricTwoRingAssembly(int mol, int ringCount, const Graph &g,
                                                                const HeteroClassificationState &het);
bool iupacCarbonHasPrincipalGroup(const FusedRuntimeEnv &env, int cNode, bool ignoreRingNeighbors = false);
bool iupacChainReachesPrincipalGroup(const FusedRuntimeEnv &env, int rAttachNode, int chainStartNode,
                                     bool ignoreRingNeighbors = false);
int iupacMonoRingSubGroupRank(GroupType gt);
GroupType iupacFindRingBestPrincipalGroup(const FusedRuntimeEnv &env, const std::set<int> &rNodes);
void iupacScanMonoRingExoCandidates(const FusedRuntimeEnv &env, const std::set<int> &rNodes,
                                    MonoRingExoAttachScan &outScan);
std::optional<IupacResult> iupacCollectPreDispatchRingSubstituents(const FusedRuntimeEnv &env, int ringCount,
                                                                   bool twoRingsAreDisjoint,
                                                                   PreDispatchRingSubState &outSt);

} // namespace iupac_core
