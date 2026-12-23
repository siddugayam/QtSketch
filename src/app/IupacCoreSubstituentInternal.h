#pragma once

#include "IupacCoreTypesAndState.h"

namespace iupac_core {

struct HeteroAcidMapsRef {
    const std::map<int, int> &carbonSulfonicAcid;
    const std::map<int, int> &carbonSulfonamide;
    const std::map<int, int> &carbonSulfonylHalide;
    const std::map<int, int> &carbonSulfinylHalide;
    const std::map<int, int> &carbonSulfinicAcid;
    const std::map<int, int> &carbonSulfinamide;
    const std::map<int, int> &carbonPhosphonicAcid;
    const std::map<int, int> &carbonPhosphinicAcid;
    const std::map<int, int> &carbonPhosphonicDihalide;
    const std::map<int, int> &carbonArsonicAcid;
    const std::map<int, int> &carbonArsinicAcid;
    const std::map<int, int> &carbonArsonicDihalide;
    const std::map<int, int> &carbonStibonicAcid;
    const std::map<int, int> &carbonStibinicAcid;
};

struct RootlessOutsideQuery {
    int excludeC;
    const Graph &g;
    const std::vector<std::set<int>> &allSSSRRings;
    const std::set<int> &allSSSRNodes;
    bool countRings;
    bool countAmineOrThiol;
};

struct RootlessClassifyQuery {
    int cIdx;
    const Graph &g;
    int mol;
    const std::vector<std::set<int>> &allSSSRRings;
    const std::set<int> &allSSSRNodes;
    const std::vector<int> &doubleO;
    const std::vector<int> &singleO;
    const std::vector<int> &singleN;
    bool hasSeniorOutside;
    bool hasOtherFuncNoRingCount;
};

struct DivalentLinkerQuery {
    const Graph &g;
    int mol;
    const std::set<int> &linkerNodes;
    int e0;
    int e1;
    const std::set<int> &outsideForbidden;
    const std::vector<std::set<int>> &allSSSRRings;
    const std::map<int, int> &carbonSulfonamide;
    const std::map<int, int> &carbonSulfinamide;
    const std::map<int, QChar> &stereoByGraphId;
    const std::function<void()> &ensureStereoFn;
    const std::map<std::pair<int, int>, QChar> &graphBondCIP;
};

struct MultiEsterPrefixQuery {
    const std::vector<int> &pEsters;
    const std::map<int, int> &esterAlkylRoot;
    const std::map<int, int> &esterOxygen;
    const Graph &g;
    const std::vector<std::set<int>> &allSSSRRings;
    const std::map<int, int> &indigoToGraphIdx;
    int mol;
    const std::map<int, QChar> &stereoByGraphId;
    std::set<int> *handledBranchStereoIds;
    const std::map<std::pair<int, int>, QChar> &branchBondStereo;
    std::set<std::pair<int, int>> *handledBranchBonds;
};

// Bridge functions and state structs for WS3 (v164) extracted modules
struct SubtreeStepEnv {
    int rootIdx;
    int parentIdx;
    int order;
    int nZ;
    const std::set<int> &forbiddenNodes;
    const std::set<int> &nextForbidden;
    SubstituentContext &ctx;
    const std::map<std::pair<int, int>, QChar> &bondStereo;
    bool &usedBranchGraphFallback;
};

struct RingSubCandidateScore {
    int attachLocant;
    int indicatedH = 0;
    std::vector<int> hydroLocants;
    std::vector<int> heteroatomLocants;
    std::vector<int> heteroatomSeniorityAtLocants;
    std::vector<int> doubleBondLocants;
    std::vector<int> tripleBondLocants;
    std::vector<int> sortedSubLocants;
    std::vector<std::pair<QString, int>> namedSubstituents;
    QString hwNameRoot;
    std::vector<int> ringChain;
};

struct RingSubWorkState {
    std::set<int> combinedForbidden;
    int ringSize = 0;
    ChalcogenOxidationSets chalc;
    std::map<int, int> localCarbonSulfonamide;
    std::map<int, int> localCarbonSulfinamide;
    std::vector<int> ringHeteroNodes;
    RingType rType = RingType::BENZENE;
    QString parentNameRoot;
    std::vector<int> subHydroNodes;
    std::vector<std::vector<int>> ringCandidates;
    bool ringFullySaturatedSub = false;
    std::vector<RingSubCandidateScore> validScores;
};

struct RingAssemblySub {
    QString name;
    int locant;
};
struct RingAssemblyCandidate {
    int attachLocant;
    QString bareParentName;
    std::vector<RingAssemblySub> substituents;
    std::map<int, int> locantOf;
};
struct RingAssemblyAnalysis {
    bool ok = false;
    bool outErr = false;
    RingType rType = RingType::BENZENE;
    QString bareParentName;
    std::vector<RingAssemblyCandidate> candidates;
};

struct RingAssemblyQuery {
    const Graph &g;
    const std::set<int> &ringNodes;
    int attachmentNode;
    int parentLinkNode;
    const std::vector<std::set<int>> &allIndependentRings;
    const std::map<int, int> &carbonSulfonamide;
    const std::map<int, int> &carbonSulfinamide;
    int mol;
    int otherAttachNode = -1;
    int otherLinkNode = -1;
};

struct SpiroCompResolveQuery {
    const Graph &g;
    int mol;
    const std::map<int, int> &indigoToGraphIdx;
    const std::vector<std::set<int>> &allSSSRRings;
    int spiroAtom;
    const std::vector<int> &compRings;
    const std::set<int> &compNodes;
};

struct RingSystemSubWorkState {
    std::map<int, int> indigoToGraphIdx;
    int startRingIdx = -1;
    std::set<int> fusedSystemRingIdx;
    int ringCount = 1;
    std::set<int> spiroSystemRingIdx;
    std::set<int> bicycloSystemRingIdx;
    std::set<int> cageSystemRingIdx;
    std::set<int> cageSystemNodes;
    bool isRetainedCage = false;
    bool isBridgedPolyCage = false;
    int polySpiroAtom = -1;
    std::vector<int> polySpiroRingsA, polySpiroRingsB;
    std::set<int> polySpiroNodesA, polySpiroNodesB;
    std::set<int> fullSystemNodes;
    std::vector<std::pair<int, QString>> extraBranches;
    std::vector<std::set<int>> systemRingsIndigo;
    std::vector<RingSystemNameResult> candidates;
};

struct BranchSideMapCache {
    bool ready = false;
    ChalcogenOxidationSets chalc;
    std::map<int, int> carbonSulfonamide;
    std::map<int, int> carbonSulfinamide;
    std::function<void()> noEnsureStereo;
    std::set<int> allRingAtoms;
};

struct SideBranchNeighborQuery {
    int nei;
    int cNode;
    const std::set<int> &pathSet;
    std::set<int> *candStereoOut;
    std::set<std::pair<int, int>> *candBondsOut;
};

// Bridge functions implemented in IupacNamer.cpp & extracted Phase 18 WS3 modules
bool iupacBranchHasStereoOrCIP(const BranchStereoCheckQuery &q);
void iupacRecordCapturedAtomLocant(int mol, int indigoIdx, int locant);
void iupacRecordCapturedAtomLocant(int mol, int indigoIdx, const QString &locant);
std::vector<int> iupacLookupCachedBranchPath(const Graph *gPtr, int rootIdx, int parentIdx);
int iupacGetActiveNOxideIndigoIdx();
int iupacGetActiveNOxideIndigoIdxForMol(int mol);
void iupacMarkNOxideEmittedInSubRing();
bool iupacAllowSubordinateAmineTiebreak();
void iupacClearLastBranchPath();
void iupacSetLastBranchPath(const Graph *gPtr, int rootIdx, int parentIdx, const std::vector<int> &path);

QString formatAlkoxycarbonylSubstituent(const QString &alkylName);
bool isSingleEnclosed(const QString &s);
QString tryNameSulfonamidoSubstituent(int nNode, int fromNode,
                                      const std::set<int> &nextForbidden, SubstituentContext &ctx);
QString lookupSubtreeBondStereo(int u, int v, const SubstituentContext &ctx);
QString prependDescriptorWithEnclosure(const QString &descriptor, const QString &name);
bool iupacTrySubtreeOxygenOrNitrogen(SubtreeStepEnv &env, QString &outSubName);
bool iupacTrySubtreeChalcogenEarly(SubtreeStepEnv &env, QString &outSubName);
bool iupacTrySubtreeSulfurOxoFallback(SubtreeStepEnv &env, QString &outSubName);

bool iupacClassifyRingAsSub(const RingAsSubQuery &q, RingSubWorkState &st);
bool iupacScoreRingAsSubCandidates(const RingAsSubQuery &q, RingSubWorkState &st);
QString iupacNameRingAsSubstituent(const RingAsSubQuery &q);

RingAssemblyAnalysis iupacComputeRingAssemblyCandidatesImpl(const RingAssemblyQuery &q);
RingAssemblyAnalysis computeRingAssemblyCandidates(const RingAssemblyQuery &q);

bool isValidPeripheralLocantToken(const QString &s);
std::vector<RingSystemNameResult> iupacResolveSpiroComponentCandidatesImpl(const SpiroCompResolveQuery &q);
std::vector<RingSystemNameResult> resolveSpiroComponentCandidates(const SpiroCompResolveQuery &q);

bool iupacDiscoverRingSystemSub(const RingSystemAsSubQuery &q, RingSystemSubWorkState &st);
void iupacTryBuildPolyRingSub(const RingSystemAsSubQuery &q, RingSystemSubWorkState &st,
                              bool allowHeteroatoms, bool allowSingle6Aromatic);
void iupacPopulateSpiroAndVonBaeyerSubCands(const RingSystemAsSubQuery &q, RingSystemSubWorkState &st);
bool iupacPopulateFusedAndRetainedSubCands(const RingSystemAsSubQuery &q, RingSystemSubWorkState &st);
QString iupacNameRingSystemAsSubstituent(const RingSystemAsSubQuery &q);

QString iupacNameSideBranchNeighbor(const BranchGraphQuery &q, BranchSideMapCache &cache,
                                      const SideBranchNeighborQuery &sq);
bool iupacTryBranchGraphPrimaryPaths(const BranchGraphQuery &q, const std::vector<std::vector<int>> &maxPaths,
                                     BranchSideMapCache &sideCache, bool &outHandled, QString &outName);
bool iupacPreflightBranchGraphFallback(const BranchGraphQuery &q, const std::vector<std::vector<int>> &allPaths,
                                       std::set<int> &outFragmentNodeSet,
                                       std::set<std::vector<int>> &outCandPathSet);
QString iupacBranchGraphUnsatFallback(const BranchGraphQuery &q, const std::vector<std::vector<int>> &allPaths,
                                      BranchSideMapCache &sideCache);
QString iupacNameBranchGraph(const BranchGraphQuery &q);

// Early helpers exported from IupacNamer.cpp (with defaults concentrated here)
QString isocyanateSubstituentPrefix(int nNode, int fromCarbon, const Graph &g);
bool isHydrazinylNitrogen(int nNode, int fromNode, const Graph &g);
QString wrapBorinicSubstituent(QString otherName);
int countPlainAlkylChain(int startNode, int fromNode, const Graph &g);
bool isPentafluorosulfanylSulfur(const Graph &g, int sIdx);
QString spliceAcyclicBranchStereo(const SpliceBranchStereoQuery &q);
QString tryNameAcyloxySubstituent(const AcyloxySubQuery &q);
QString tryNameAmidoSubstituent(const AmidoSubQuery &q);
QString nameBranchGraph(const BranchGraphQuery &q);
QString nameRingAsSubstituent(const RingAsSubQuery &q);
QString nameRingSystemAsSubstituent(const RingSystemAsSubQuery &q);
QString nameAcyclicChainParentWithSubstituents(const AcyclicChainParentQuery &q);
QString formatBranchStereoPrefix(const BranchStereoQuery &q);
QString nameAmineSubstituentPrefix(const AmineSubPrefixQuery &q);
QString tryNameDiazenylSubstituent(const DiazenylSubQuery &q);
QString tryNameTriazenylSubstituent(const DiazenylSubQuery &q);
QString halogenPrefix(int z);
QString halogenSuffixWord(int z);
bool isIsocyanateNitrogen(int nNode, int fromCarbon, const Graph &g);
bool isNitrosoNitrogen(int nNode, int fromCarbon, const Graph &g);
bool isAzideNitrogen(int nNode, int fromNode, const Graph &g);
bool isNitroNitrogen(int nNode, int fromCarbon, const Graph &g);
bool isAzoNitrogen(int nNode, int fromCarbon, const Graph &g);
bool branchContainsEmbeddedAcylOxy(const Graph &g, int startNode, int fromNode);
bool isPlainBenzeneRing(int mol, const Graph &g, const std::map<int, int> &indigoToGraphIdx, int alkylRoot, int sO);
QString wrapCompoundSuffix(QString name, const QString &suffix);
bool molHasStereoOrCisTrans(int mol);
QString formatMultipliedComplexOrSimpleSubstituent(int count, const QString &name);
ChalcogenOxidationSets classifyChalcogenOxidationStates(const Graph &g);
void populateCarbonSulfonamides(const Graph &g, std::map<int, int> &carbonSulfonamide,
                                std::map<int, int> &carbonSulfinamide,
                                const std::vector<std::set<int>> &allRings = {});
QString formatNSubstitutedAmideGroup(const QString &suffix, int nNode, int attachFromN,
                                     const std::set<int> &nextForbidden, SubstituentContext &ctx);
bool isTerminalSulfonylAlkylCarbon(const Graph &g, int cRoot, int attachNode);
QString nameDoubleBondedCarbonYlidene(int cImine, int fromAtom,
                                      const std::set<int> &forbiddenNodes, SubstituentContext &ctx);
QString nameSubstituentSubtree(int rootIdx, int parentIdx,
                               const std::set<int> &forbiddenNodes, SubstituentContext &ctx);

// 1. IupacPrincipalSuffixHelpers.cpp
bool iupacIsPrincipalHalideGroup(GroupType gt);
QString iupacAcylHalideSuffixWord(int z);
bool iupacResolveUniformHalideMapZ(const std::set<int> &principalCarbons,
                                   const std::map<int, int> &halMap,
                                   int &outZ);
int iupacResolvePrincipalHalideGroupZ(const Graph &g,
                                      GroupType winningType,
                                      const std::set<int> &principalCarbons,
                                      const std::map<int, int> *acylHalideHalogen);
QString principalGroupSuffix(GroupType winningType, int k, int pCount,
                             const std::vector<int> &principalLocants, int acylHalideHalogenZ);
bool isNonAminePrincipalNitrogen(int nNode, int fromC, const Graph &g);
bool isPrincipalGroupHeteroNeighbor(GroupType winningType, const Graph &g, int principalC, int nei, int order);
int countPrincipalGroupsOnCarbon(GroupType winningType, const Graph &g, int c, const std::set<int> &excludeSet);

// 2. IupacAcyclicChainParentNamer.cpp
QString iupacNameAcyclicChainParentImpl(const AcyclicChainParentQuery &q);

// 3. IupacPrincipalNSubHelpers.cpp
bool isExocyclicCarbonConsumingGroup(GroupType gt);
bool isExocyclicPrincipalCarbonOnRing(const Graph &g, int cNode, GroupType gt, const std::set<int> &ringNodeSet);
bool isChainParentWithRingSubstituentSupported(GroupType gt);
HeteroCompletenessError checkPrincipalHeteroatomsUnsubstituted(
    const Graph &g, const std::set<int> &principalCarbons, GroupType wType, const std::set<int> &ringNodeSet = {});
QString formatSortedNFragments(const std::vector<std::pair<QString, QString>> &nFragments);
QString joinNPrefixWithChainName(const QString &nPrefix, QString chainName);
int countSulfonamidePrincipalNitrogens(const Graph &g, int sNode, const std::set<int> &excludeRingNodes);
int countHydrazidePrincipalNitrogens(const Graph &g, int apc, int n1, const std::set<int> &excludeRingNodes);
int countSubstitutedPrincipalNitrogens(const Graph &g, const std::set<int> &pCarbons,
                                       const std::set<int> &excludeRingNodes,
                                       GroupType winningType = GroupType::NONE);
struct PrincipalSiteEquivQuery {
    const Graph &g;
    int mol;
    const std::set<int> &principalCarbons;
    const std::set<int> &ringNodeSet;
    GroupType winningType;
    const std::vector<std::set<int>> &allSSSRRings;
    const std::map<int, std::vector<std::vector<QString>>> &siteSubsByPc;
};
bool parentPrincipalSitesAreEquivalent(const PrincipalSiteEquivQuery &q);

// 4. IupacPrincipalNSubBuilder.cpp
NSubstituentPrefixResult iupacTryBuildPrincipalNSubPrefixImpl(const PrincipalNSubQuery &q);
QString nameAcidChainFrom(const Graph &g, int startCarbon, const std::set<int> &excludeNodes,
                          const std::vector<std::pair<int, QString>> &extraSubstituents, int mol = -1);

// 5. IupacDivalentRingSubNamer.cpp
QString formatOxySubstituentPrefix(QString alkylName);
int graphBondOrder(const Graph &g, int u, int v);
bool convertAttachPrefixByBondOrder(QString &nameStr, int bondOrder);
QString iupacNameEsterOAlkylGroupImpl(const EsterOAlkylQuery &q);
QString iupacNameMonocyclicRingAsDivalentSubstituentImpl(const DivalentRingSubQuery &q);

// 6. IupacChainWithRingSubSelect.cpp
void selectWinningChainComponentForRingSub(const ChainWithRingSubQuery &q, ChainWithRingSubSelection &outSel);

// 7. IupacChainWithRingSubAssemble.cpp
QString iupacNameChainParentWithRingSubImpl(const ChainWithRingSubQuery &q);

// 8. IupacStereoFormatter.cpp
StereoResult formatStereoPrefix(const std::map<int, QChar> &stereoByGraphId, const std::map<int, int> &graphIdToLocant,
                                const std::set<int> &handledBranchStereoIds = {});
QString iupacFormatBranchStereoPrefixImpl(const BranchStereoQuery &q);
QString iupacSpliceAcyclicBranchStereoImpl(const SpliceBranchStereoQuery &q);
StereoResult iupacProcessDoubleBondStereoImpl(const DoubleBondStereoQuery &q);

// 9. IupacAminoHydrazinylSubNamer.cpp
QString iupacTryNameHydrazinylSubstituentImpl(const HydrazinylSubQuery &q);
QString iupacNameAmineSubstituentPrefixImpl(const AmineSubPrefixQuery &q);

// 10. IupacAzoTriazenylNamer.cpp
QString iupacTryNameDiazenylSubstituentImpl(const DiazenylSubQuery &q);
bool isTriazenylNitrogen(int nNode, int fromNode, const Graph &g);
QString iupacTryNameTriazenylSubstituentImpl(const DiazenylSubQuery &q);
bool hasSeniorPrincipalGroup(const Graph &g);
int countHeteroatoms(const Graph &g);
std::optional<QString> tryNameAzoCompound(int cNode, int nNode, const Graph &g,
                                          const std::vector<std::set<int>> &allSSSRRings, int mol = -1);
std::optional<QString> tryNameNitrosamine(int cNode, int nNode, const Graph &g,
                                          const std::vector<std::set<int>> &allSSSRRings, int mol = -1);

// 11. IupacRootlessGroupClassifier.cpp
int groupSeniorityRank(GroupType gt);
bool carbonIsSeniorNonRootless(int cIdx, const Graph &g, const std::set<int> &allSSSRNodes,
                               const HeteroAcidMapsRef &hm);
bool iupacHasOtherFunctionalOutsideImpl(const RootlessOutsideQuery &q, const HeteroAcidMapsRef &hm);
bool hasMoreSeniorNonRootlessOutside(int excludeC, const Graph &g, const std::set<int> &allSSSRNodes,
                                     const HeteroAcidMapsRef &hm);
RootlessOutcome iupacClassifyRootlessImpl(const RootlessClassifyQuery &q, IupacResult &outRes);

// 12. IupacDivalentLinkerBridgeNamer.cpp
QString iupacNameDivalentLinkerImpl(const DivalentLinkerQuery &q);

// 13. IupacDivalentLinkerChainNamer.cpp
QString iupacNameDivalentLinkerCaseD(const DivalentLinkerQuery &q);

// 14. IupacSeniorParentSelector.cpp
QString iupacFormatMultiEsterAlkylPrefixImpl(const MultiEsterPrefixQuery &q);
ParentChoice selectSeniorParent(const Graph &g, const std::set<int> &ringNodeSet,
                                const std::vector<std::set<int>> &allSSSRRings,
                                const FunctionalGroupClassification &fgc,
                                bool alwaysCheckHeteroatom = false);
bool shouldDemoteRingToSubstituent(const FunctionalGroupClassification &fgcSubScan, GroupType ringBestGroup);
bool detectPeriFusion(const Graph &g, const std::vector<std::set<int>> &allSSSRRings,
                      std::set<int> *outPeriCenters = nullptr);


} // namespace iupac_core
