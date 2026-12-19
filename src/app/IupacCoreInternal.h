#pragma once

#include "IupacNamer.h"
#include "GraphTypes.h"
#include "NamingTypes.h"
#include "IupacRingClassifier.h"
#include "NamingValidation.h"
#include "IupacFusionNamer.h"
#include "FusedRingDirectionDetector.h"
#include "IupacVonBaeyerNamer.h"
#include "IupacOniumSaltNamer.h"

#include <QChar>
#include <QString>
#include <QStringList>
#include <functional>
#include <map>
#include <optional>
#include <set>
#include <utility>
#include <vector>

namespace iupac_core {

enum class GroupType {
    NONE = 0,
    SULFONIC_ACID,
    SULFONAMIDE,
    SULFONYL_HALIDE,
    SULFINIC_ACID,
    SULFINAMIDE,
    SULFINYL_HALIDE,
    BORONIC_ACID,
    BORINIC_ACID,
    ACID,
    ESTER,
    ACYL_HALIDE,
    AMIDE,
    THIOAMIDE,
    HYDRAZIDE,
    AMIDINE,
    NITRILE,
    ALDEHYDE,
    THIAL,
    KETONE,
    THIONE,
    ALCOHOL,
    THIOL,
    SELENOL,
    TELLUROL,
    HYDROPEROXIDE,
    AMINE,
    IMINE,
    PHOSPHONIC_ACID,
    PHOSPHINIC_ACID,
    PHOSPHONIC_DIHALIDE,
    ARSONIC_ACID,
    ARSINIC_ACID,
    STIBONIC_ACID,
    STIBINIC_ACID,
    ARSONIC_DIHALIDE,
    PHOSPHINE
};

using IntIntMap = std::map<int, int>;

struct ChalcogenOxidationSets {
    std::set<int> thioetherSulfurs, sulfoxideSulfurs, sulfoneSulfurs;
    std::set<int> selenoetherSeleniums, selenoxideSeleniums, selenoneSeleniums;
    std::set<int> telluroetherTelluriums, telluroxideTelluriums, telluroneTelluriums;
    std::set<int> disulfideSulfurs;
};

struct SubstituentContext {
    const Graph &g;
    int mol;
    const std::vector<std::set<int>> &allIndependentRings;
    const ChalcogenOxidationSets &chalc;
    const std::map<int, int> &carbonSulfonamide;
    const std::map<int, int> &carbonSulfinamide;
    const std::map<int, QChar> &stereoByGraphId;
    const std::function<void()> &ensureStereoFn;
    std::set<int> *handledBranchStereoIds = nullptr;
    const std::map<std::pair<int, int>, QChar> *branchBondStereo = nullptr;
    std::set<std::pair<int, int>> *handledBranchBonds = nullptr;
    const std::set<int> *parentSystemNodes = nullptr;
    bool *outErr = nullptr;
    bool stripSimpleChainBranchParens = false;
};

struct ScopedSubordinateAmineTiebreak {
    bool prev;
    explicit ScopedSubordinateAmineTiebreak(bool enable = true);
    ~ScopedSubordinateAmineTiebreak();
    ScopedSubordinateAmineTiebreak(const ScopedSubordinateAmineTiebreak &) = delete;
    ScopedSubordinateAmineTiebreak &operator=(const ScopedSubordinateAmineTiebreak &) = delete;
};

struct HeteroCompletenessError {
    bool hasError = false;
    QString msg;
};

struct NSubstituentPrefixResult {
    bool handled = false;
    int coveredSubstitutedNitrogens = 0;
    std::vector<std::pair<QString, QString>> fragments;
};

enum class RootlessOutcome { NotHandled, EarlyResult, SubordinateSkip };

struct FunctionalGroupClassification {
    bool hasEarlyResult = false;
    IupacResult earlyResult;
    std::map<int, GroupType> carbonGroup;
    std::map<int, int> acylHalideHalogen;
    std::map<int, int> esterAlkylRoot;
    std::map<int, int> esterOxygen;
    std::set<int> etherOxygens;
    std::map<int, int> carbonHydroperoxide;
    std::map<int, int> carbonImine;
    GroupType combinedWinner = GroupType::NONE;
    GroupType winningRingGroup = GroupType::NONE;
    GroupType winningChainGroup = GroupType::NONE;
};

enum class SeniorParentKind { RING_PARENT, CHAIN_PARENT };

struct ParentChoice {
    SeniorParentKind kind = SeniorParentKind::RING_PARENT;
    GroupType winningClass = GroupType::NONE;
    int ringCount = 0;
    int chainCount = 0;
    int chainDeepCount = 0;
    bool ringHasHeteroatom = false;
};

// Bridge query structs for multi-arg functions retained in IupacNamer.cpp
struct BranchGraphQuery {
    const Graph &g;
    int rootIdx;
    int parentIdx;
    const std::vector<std::set<int>> &allIndependentRings;
    const std::set<int> &forbiddenNodes;
    const std::map<int, QChar> &stereoByGraphId;
    std::set<int> *handledBranchStereoIds;
    int mol;
    const std::map<std::pair<int, int>, QChar> &branchBondStereo;
    std::set<std::pair<int, int>> *handledBranchBonds;
};

struct RingAsSubQuery {
    const Graph &g;
    const std::set<int> &ringNodes;
    int attachmentNode;
    int parentLinkNode;
    const std::vector<std::set<int>> &allIndependentRings;
    const std::set<int> &forbiddenNodes;
    const std::map<int, QChar> &stereoByGraphId;
    std::set<int> *handledBranchStereoIds;
    const std::map<int, int> &carbonSulfonamide;
    const std::map<int, int> &carbonSulfinamide;
    bool *outErr;
    int mol;
    const std::map<std::pair<int, int>, QChar> &branchBondStereo;
    std::set<std::pair<int, int>> *handledBranchBonds;
};

struct RingSystemAsSubQuery {
    const Graph &g;
    int mol;
    int rootAtom;
    const std::set<int> &ringSystemNodes;
    const std::vector<std::set<int>> &allIndependentRings;
    const std::set<int> &forbiddenNodes;
    const std::map<int, QChar> &stereoByGraphId;
    int parentIdx;
    const std::map<int, int> &carbonSulfonamide;
    const std::map<int, int> &carbonSulfinamide;
    const std::function<void()> &ensureStereoFn;
    std::set<int> *handledBranchStereoIds;
    const std::map<std::pair<int, int>, QChar> &branchBondStereo;
    std::set<std::pair<int, int>> *handledBranchBonds;
};

struct BranchStereoCheckQuery {
    const Graph &g;
    int rootIdx;
    int parentIdx;
    const std::set<int> &excludedNodes;
    const std::map<int, QChar> &stereoByGraphId;
    const std::map<std::pair<int, int>, QChar> &bondCIP;
    const std::set<int> *alreadyHandledStereo;
    const std::set<std::pair<int, int>> *alreadyHandledBonds;
};

// Query structs for WS3 extracted modules
struct AcyclicChainParentQuery {
    const Graph &g;
    const std::set<int> &seedCarbons;
    const std::set<int> &principalCarbons;
    const std::set<int> &excludeNodes;
    const std::vector<std::pair<int, QString>> &extraSubstituents;
    GroupType winningType;
    int acylHalideHalogenZ;
    int mol;
    const std::vector<std::set<int>> &allIndependentRings;
    const std::map<int, QChar> &stereoByGraphId;
    std::set<int> *handledBranchStereoIds;
    const std::map<std::pair<int, int>, QChar> &branchBondStereo;
    std::set<std::pair<int, int>> *handledBranchBonds;
    std::map<int, int> *outNodeLocants;
};

struct PrincipalNSubQuery {
    const Graph &g;
    const std::set<int> &principalCarbons;
    GroupType winningType;
    const std::vector<std::set<int>> &allSSSRRings;
    const std::set<int> &ringNodeSet;
    int mol;
    const std::map<int, QChar> &stereoByGraphId;
    std::set<int> *handledBranchStereoIds;
    const std::map<std::pair<int, int>, QChar> &branchBondStereo;
    std::set<std::pair<int, int>> *handledBranchBonds;
    const std::function<void()> &ensureStereoFn;
    const std::map<int, int> *parentLocantMap;
};

struct EsterOAlkylQuery {
    const Graph &g;
    int ar;
    int sO;
    const std::vector<std::set<int>> &allSSSRRings;
    const std::set<int> &forbiddenNodes;
    const std::map<int, int> &indigoToGraphIdx;
    int mol;
    const std::map<int, QChar> &stereoByGraphId;
    std::set<int> *handledBranchStereoIds;
    const std::map<std::pair<int, int>, QChar> &branchBondStereo;
    std::set<std::pair<int, int>> *handledBranchBonds;
};

struct DivalentRingSubQuery {
    const Graph &g;
    const std::set<int> &ringNodes;
    int attach1;
    int link1;
    int attach2;
    int link2;
    const std::vector<std::set<int>> &allIndependentRings;
    const std::map<int, QChar> &stereoByGraphId;
    std::set<int> *handledBranchStereoIds;
    const std::map<int, int> &carbonSulfonamide;
    const std::map<int, int> &carbonSulfinamide;
    int mol;
    const std::map<std::pair<int, int>, QChar> &branchBondStereo;
    std::set<std::pair<int, int>> *handledBranchBonds;
};

struct ChainWithRingSubQuery {
    int mol;
    const std::map<int, int> &indigoToGraphIdx;
    const Graph &g;
    const std::set<int> &ringNodeSet;
    const std::vector<std::set<int>> &allSSSRRings;
    const std::map<int, GroupType> &carbonGroup;
    GroupType winningType;
    const std::map<int, QChar> &stereoByGraphId;
    std::set<int> *handledBranchStereoIds;
    const std::map<int, int> &carbonSulfonamide;
    const std::map<int, int> &carbonSulfinamide;
    const std::function<void()> &ensureStereoFn;
    const std::map<std::pair<int, int>, QChar> &branchBondStereo;
    std::set<std::pair<int, int>> *handledBranchBonds;
    std::set<int> *outSelectedPrincipalCarbons;
};

struct ChainWithRingSubSelection {
    bool rejected = false;
    QString earlyName;
    std::set<int> principalCarbons;
    std::set<int> chainSet;
};

struct BranchStereoQuery {
    const Graph &g;
    int rootIdx;
    int parentIdx;
    const std::map<int, QChar> &stereoByGraphId;
    std::set<int> &handledBranchStereoIds;
    const std::vector<std::set<int>> &allRings;
    const std::map<std::pair<int, int>, QChar> &branchBondStereo;
    std::set<std::pair<int, int>> *handledBranchBonds;
};

struct SpliceBranchStereoQuery {
    QString subName;
    const Graph &g;
    int rootIdx;
    int parentIdx;
    const std::vector<std::set<int>> &allIndependentRings;
    const std::map<int, QChar> &stereoByGraphId;
    std::set<int> *handledBranchStereoIds;
    const std::map<std::pair<int, int>, QChar> &branchBondStereo;
    std::set<std::pair<int, int>> *handledBranchBonds;
};

struct DoubleBondStereoQuery {
    int mol;
    const Graph &g;
    const std::set<int> &ringNodeSet;
    const std::map<int, int> &graphIdToLocant;
    std::map<int, QChar> &stereoByGraphId;
    std::map<std::pair<int, int>, QChar> &branchBondStereo;
    bool diagnosticOnly;
    const std::set<int> &allSSSRNodes;
};

struct HydrazinylSubQuery {
    int nNode;
    int fromNode;
    int farN;
    const Graph &g;
    const std::vector<std::set<int>> &allIndependentRings;
    const std::set<int> &forbiddenNodes;
    int mol;
    const std::map<int, QChar> &stereoByGraphId;
    std::set<int> *handledBranchStereoIds;
    const std::map<std::pair<int, int>, QChar> &branchBondStereo;
    std::set<std::pair<int, int>> *handledBranchBonds;
};

struct AmineSubPrefixQuery {
    int nNode;
    int fromNode;
    const Graph &g;
    const std::vector<std::set<int>> &allIndependentRings;
    const std::set<int> &forbiddenNodes;
    int mol;
    const std::map<int, QChar> &stereoByGraphId;
    std::set<int> *handledBranchStereoIds;
    const std::map<std::pair<int, int>, QChar> &branchBondStereo;
    std::set<std::pair<int, int>> *handledBranchBonds;
};

struct DiazenylSubQuery {
    int nNode;
    int fromNode;
    const Graph &g;
    const std::vector<std::set<int>> &allIndependentRings;
    const std::set<int> &forbiddenNodes;
    int mol;
    const std::map<int, QChar> &stereoByGraphId;
    std::set<int> *handledBranchStereoIds;
    const std::map<std::pair<int, int>, QChar> &branchBondStereo;
    std::set<std::pair<int, int>> *handledBranchBonds;
};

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
RingAssemblyAnalysis computeRingAssemblyCandidates(
    const Graph &g, const std::set<int> &ringNodes, int attachmentNode, int parentLinkNode,
    const std::vector<std::set<int>> &allIndependentRings, const std::map<int, int> &carbonSulfonamide,
    const std::map<int, int> &carbonSulfinamide, int mol, int otherAttachNode = -1, int otherLinkNode = -1);

bool isValidPeripheralLocantToken(const QString &s);
std::vector<RingSystemNameResult> iupacResolveSpiroComponentCandidatesImpl(const SpiroCompResolveQuery &q);
std::vector<RingSystemNameResult> resolveSpiroComponentCandidates(
    const Graph &g, int mol, const std::map<int, int> &indigoToGraphIdx,
    const std::vector<std::set<int>> &allSSSRRings, int spiroAtom,
    const std::vector<int> &compRings, const std::set<int> &compNodes);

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
QString spliceAcyclicBranchStereo(
    QString subName, const Graph &g, int rootIdx, int parentIdx,
    const std::vector<std::set<int>> &allIndependentRings,
    const std::map<int, QChar> &stereoByGraphId, std::set<int> *handledBranchStereoIds,
    const std::map<std::pair<int, int>, QChar> &branchBondStereo = {},
    std::set<std::pair<int, int>> *handledBranchBonds = nullptr);
QString tryNameAcyloxySubstituent(
    int oNode, int fromNode, const Graph &g, const std::vector<std::set<int>> &allIndependentRings,
    int mol = -1, const std::map<int, QChar> &stereoByGraphId = {},
    std::set<int> *handledBranchStereoIds = nullptr,
    const std::map<std::pair<int, int>, QChar> &branchBondStereo = {},
    std::set<std::pair<int, int>> *handledBranchBonds = nullptr);
QString tryNameAmidoSubstituent(
    int nNode, int fromNode, const Graph &g, const std::vector<std::set<int>> &allIndependentRings,
    int mol = -1, const std::map<int, QChar> &stereoByGraphId = {},
    std::set<int> *handledBranchStereoIds = nullptr,
    const std::map<std::pair<int, int>, QChar> &branchBondStereo = {},
    std::set<std::pair<int, int>> *handledBranchBonds = nullptr,
    const std::set<int> &callerForbidden = {});
QString nameBranchGraph(
    const Graph &g, int rootIdx, int parentIdx,
    const std::vector<std::set<int>> &allIndependentRings = {},
    const std::set<int> &forbiddenNodes = {},
    const std::map<int, QChar> &stereoByGraphId = {},
    std::set<int> *handledBranchStereoIds = nullptr, int mol = -1,
    const std::map<std::pair<int, int>, QChar> &branchBondStereo = {},
    std::set<std::pair<int, int>> *handledBranchBonds = nullptr);
QString nameRingAsSubstituent(
    const Graph &g, const std::set<int> &ringNodes, int attachmentNode, int parentLinkNode,
    const std::vector<std::set<int>> &allIndependentRings = {},
    const std::set<int> &forbiddenNodes = {},
    const std::map<int, QChar> &stereoByGraphId = {},
    std::set<int> *handledBranchStereoIds = nullptr,
    const std::map<int, int> &carbonSulfonamide = {},
    const std::map<int, int> &carbonSulfinamide = {},
    bool *outErr = nullptr, int mol = -1,
    const std::map<std::pair<int, int>, QChar> &branchBondStereo = {},
    std::set<std::pair<int, int>> *handledBranchBonds = nullptr);
QString nameRingSystemAsSubstituent(
    const Graph &g, int mol, int rootAtom, const std::set<int> &ringSystemNodes,
    const std::vector<std::set<int>> &allIndependentRings,
    const std::set<int> &forbiddenNodes = {},
    const std::map<int, QChar> &stereoByGraphId = {}, int parentIdx = -1,
    const std::map<int, int> &carbonSulfonamide = {},
    const std::map<int, int> &carbonSulfinamide = {},
    const std::function<void()> &ensureStereoFn = {},
    std::set<int> *handledBranchStereoIds = nullptr,
    const std::map<std::pair<int, int>, QChar> &branchBondStereo = {},
    std::set<std::pair<int, int>> *handledBranchBonds = nullptr);
QString nameAcyclicChainParentWithSubstituents(
    const Graph &g, const std::set<int> &seedCarbons, const std::set<int> &principalCarbons,
    const std::set<int> &excludeNodes, const std::vector<std::pair<int, QString>> &extraSubstituents,
    GroupType winningType, int acylHalideHalogenZ = -1, int mol = -1,
    const std::vector<std::set<int>> &allIndependentRings = {},
    const std::map<int, QChar> &stereoByGraphId = {},
    std::set<int> *handledBranchStereoIds = nullptr,
    const std::map<std::pair<int, int>, QChar> &branchBondStereo = {},
    std::set<std::pair<int, int>> *handledBranchBonds = nullptr,
    std::map<int, int> *outNodeLocants = nullptr);
QString formatBranchStereoPrefix(
    const Graph &g, int rootIdx, int parentIdx, const std::map<int, QChar> &stereoByGraphId,
    std::set<int> &handledBranchStereoIds, const std::vector<std::set<int>> &allRings = {},
    const std::map<std::pair<int, int>, QChar> &branchBondStereo = {},
    std::set<std::pair<int, int>> *handledBranchBonds = nullptr);
QString nameAmineSubstituentPrefix(
    int nNode, int fromNode, const Graph &g, const std::vector<std::set<int>> &allIndependentRings,
    const std::set<int> &forbiddenNodes = {}, int mol = -1,
    const std::map<int, QChar> &stereoByGraphId = {},
    std::set<int> *handledBranchStereoIds = nullptr,
    const std::map<std::pair<int, int>, QChar> &branchBondStereo = {},
    std::set<std::pair<int, int>> *handledBranchBonds = nullptr);
QString tryNameDiazenylSubstituent(
    int nNode, int fromNode, const Graph &g, const std::vector<std::set<int>> &allIndependentRings,
    const std::set<int> &forbiddenNodes = {}, int mol = -1,
    const std::map<int, QChar> &stereoByGraphId = {},
    std::set<int> *handledBranchStereoIds = nullptr,
    const std::map<std::pair<int, int>, QChar> &branchBondStereo = {},
    std::set<std::pair<int, int>> *handledBranchBonds = nullptr);
QString tryNameTriazenylSubstituent(
    int nNode, int fromNode, const Graph &g, const std::vector<std::set<int>> &allIndependentRings,
    const std::set<int> &forbiddenNodes = {}, int mol = -1,
    const std::map<int, QChar> &stereoByGraphId = {},
    std::set<int> *handledBranchStereoIds = nullptr,
    const std::map<std::pair<int, int>, QChar> &branchBondStereo = {},
    std::set<std::pair<int, int>> *handledBranchBonds = nullptr);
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
bool parentPrincipalSitesAreEquivalent(const Graph &g, int mol, const std::set<int> &principalCarbons,
                                       const std::set<int> &ringNodeSet, GroupType winningType,
                                       const std::vector<std::set<int>> &allSSSRRings);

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


// ===========================================================================
// WS3 Phase 19 (v167) modular structs and exported bridge entry points
// ===========================================================================

struct AcyloxySubQuery {
    int oNode;
    int fromNode;
    const Graph &g;
    const std::vector<std::set<int>> &allIndependentRings;
    int mol = -1;
    const std::map<int, QChar> &stereoByGraphId = {};
    std::set<int> *handledBranchStereoIds = nullptr;
    const std::map<std::pair<int, int>, QChar> &branchBondStereo = {};
    std::set<std::pair<int, int>> *handledBranchBonds = nullptr;
};

struct AmidoSubQuery {
    int nNode;
    int fromNode;
    const Graph &g;
    const std::vector<std::set<int>> &allIndependentRings;
    int mol = -1;
    const std::map<int, QChar> &stereoByGraphId = {};
    std::set<int> *handledBranchStereoIds = nullptr;
    const std::map<std::pair<int, int>, QChar> &branchBondStereo = {};
    std::set<std::pair<int, int>> *handledBranchBonds = nullptr;
    const std::set<int> &callerForbidden = {};
};

struct FusedRingSubQuery {
    const Graph &g;
    int ringAtom;
    int exoNei;
    const std::set<int> &ringUnionNodes;
    const std::vector<std::set<int>> &allSSSRRings;
    int mol;
    bool allowPrincipalGroups;
    const std::map<int, QChar> &stereoByGraphId = {};
    std::set<int> *handledStereoIds = nullptr;
    const std::map<std::pair<int, int>, QChar> &bondCIP = {};
    std::set<std::pair<int, int>> *handledBonds = nullptr;
};

struct ClassifyFGMapsRef {
    const std::map<int, std::vector<int>> &carbonAzide;
    const std::map<int, int> &carbonSulfonicAcid;
    const std::map<int, int> &carbonSulfonamide;
    const std::map<int, int> &carbonSulfonylHalide;
    const std::map<int, int> &carbonSulfinylHalide;
    const std::map<int, int> &carbonSulfinicAcid;
    const std::map<int, int> &carbonSulfinamide;
    const std::map<int, int> &carbonThiol;
    const std::map<int, int> &carbonSelenol;
    const std::map<int, int> &carbonTellurol;
    const std::map<int, int> &carbonBoronicAcid;
    const std::map<int, int> &carbonBorinicAcid;
    const std::map<int, int> &carbonPhosphonicAcid;
    const std::map<int, int> &carbonPhosphinicAcid;
    const std::map<int, int> &carbonPhosphonicDihalide;
    const std::map<int, int> &carbonArsonicAcid;
    const std::map<int, int> &carbonArsinicAcid;
    const std::map<int, int> &carbonArsonicDihalide;
    const std::map<int, int> &carbonStibonicAcid;
    const std::map<int, int> &carbonStibinicAcid;
    const std::map<int, int> &carbonPhosphine;
};

struct ClassifyFGQuery {
    const Graph &g;
    int mol;
    const std::set<int> &ringNodeSet;
    const std::vector<std::set<int>> &allSSSRRings;
    const ClassifyFGMapsRef &maps;
};

struct ClassifyFGCarbonWork {
    size_t i;
    const std::set<int> &allSSSRNodesScan;
    const std::vector<int> &doubleO;
    const std::vector<int> &singleO;
    const std::vector<int> &singleN;
    const std::vector<int> &halogens;
    const std::vector<int> &doubleS;
    const std::vector<int> &doubleN;
    const std::vector<int> &pseudohalides;
    bool &hasDeferredOximeEarlyExit;
};

struct FusedRuntimeEnv {
    int mol;
    const std::map<int, int> &indigoToGraphIdx;
    const Graph &g;
    std::map<int, QChar> &stereoByGraphId;
    const std::function<void()> &ensureStereo;
    const std::function<const std::map<std::pair<int, int>, QChar> &()> &computeGraphBondCIP;
    const std::set<int> &allSSSRNodes;
    const std::vector<std::set<int>> &allSSSRRings;
    int localMultAttachIndigoIdx;
    int *localOutMultAttachLocant;
    const ClassifyFGMapsRef &fg;
    const FunctionalGroupClassification *fgcSubScan;
    const std::map<int, int> &phosphonicDihalideZ;
    const std::map<int, int> &arsonicDihalideZ;
    const std::map<int, int> &sulfonylHalideZ;
    const std::map<int, int> &sulfinylHalideZ;
    const std::set<int> &thioetherSulfurs;
    const std::set<int> &sulfoxideSulfurs;
    const std::set<int> &sulfoneSulfurs;
    const std::set<int> &disulfideSulfurs;
    const std::set<int> &selenoetherSeleniums;
    const std::set<int> &selenoxideSeleniums;
    const std::set<int> &selenoneSeleniums;
    const std::set<int> &telluroetherTelluriums;
    const std::set<int> &telluroxideTelluriums;
    const std::set<int> &telluroneTelluriums;
    const std::set<int> &allBorinicAcids;
    const std::set<int> &diselenideSeleniums;
    const std::set<int> &ditellurideTelluriums;
};

struct NaphthaleneSignature {
    std::map<int, int> locantMap;
    std::vector<int> principalLocants;
    std::vector<int> substituentLocants;
    std::vector<std::pair<QString, int>> namedSubstituents;
    std::set<int> handledBranchStereoIds;
    std::set<std::pair<int, int>> handledBranchBonds;
};

struct NaphthaleneWorkState {
    bool hasEarlyExit = false;
    IupacResult earlyResult;
    FunctionalGroupClassification fgc;
    std::set<int> ringNodeSet;
    GroupType winningType = GroupType::NONE;
    std::set<int> principalCarbons;
    std::set<int> naphthRingNodes;
    std::map<std::pair<int, int>, QChar> branchBondStereo;
    NaphthaleneSignature bestSig;
    std::map<int, int> graphIdToLocant;
};

struct NaphthaleneFusionQuery {
    const std::set<int> &ring1Nodes;
    const std::set<int> &ring2Nodes;
    const std::vector<std::pair<int, QString>> &extraSubstituents = {};
};

struct PreparedFusedContext {
    bool supported = true;
    QString unsupportedError;
    FusedParentContext ctx;
    std::vector<std::pair<int, QString>> extraSubs;
    std::set<int> handledStereoIds;
    std::set<std::pair<int, int>> handledBonds;
};

struct MonoSpiroCand {
    std::vector<int> descriptor;
    std::map<int, int> locantOf;
    std::vector<int> heteroatomLocants;
    std::vector<int> heteroatomSeniorityLocants;
    std::vector<int> principalGroupLocants;
    std::vector<std::pair<int, int>> doubleBondLocants;
    std::vector<std::pair<int, int>> tripleBondLocants;
    std::vector<int> subLocants;
    std::vector<std::pair<QString, int>> namedSubs;
};

struct SpiroSubsQuery {
    const std::set<int> &unionNodes;
    std::vector<std::pair<int, QString>> &ringSubstituents;
    PreparedFusedContext &outPrep;
    const std::vector<std::pair<int, QString>> &extraSubs = {};
    const std::set<int> &extraSkipNodes = {};
    IupacResult *outChainRes = nullptr;
};

struct MonoSpiroAssembleQuery {
    std::vector<MonoSpiroCand> &cands;
    const std::set<int> &unionNodes;
    QString root;
    const QString &spiroStemPrefix;
    const QString &bracketText;
    const PreparedFusedContext *prep = nullptr;
};

struct TwoRingSpiroQuery {
    const std::set<int> &ring1Nodes;
    const std::set<int> &ring2Nodes;
    const std::vector<std::pair<int, QString>> &extraSubs;
    const std::set<int> &extraSkipNodes;
    IupacResult &outRes;
    const std::set<int> &extraHandledStereo = {};
    const std::set<std::pair<int, int>> &extraHandledBonds = {};
};

struct FusedAssembleTracking {
    std::vector<int> *principalLocs = nullptr;
    std::vector<int> *allSubLocs = nullptr;
    std::vector<int> *alphaSubLocs = nullptr;
    std::set<int> *handledStereo = nullptr;
    std::set<std::pair<int, int>> *handledBonds = nullptr;
    const std::map<std::pair<int, int>, QChar> *subBondCIP = nullptr;
    std::vector<QString> *principalLocStrs = nullptr;
    std::vector<QString> *allSubLocStrs = nullptr;
    std::vector<QString> *alphaSubLocStrs = nullptr;
};

struct FusedAssembleQuery {
    const QString &baseStem;
    const std::map<int, QString> &locantMap;
    const PreparedFusedContext &prep;
    const std::set<int> &allSystemNodes;
    QString &outFullName;
    QString &outError;
    FusedAssembleTracking track = {};
    const std::set<int> &extraHandledStereo = {};
    const std::set<std::pair<int, int>> &extraHandledBonds = {};
    const std::function<void(QString &)> &postBaseSuffixFn = {};
};

struct FusedStereoLocantQuery {
    const QString &baseFullName;
    const std::map<int, QString> &locantMap;
    const std::set<int> &handledStereo;
    const std::set<std::pair<int, int>> &handledBonds;
    const std::map<std::pair<int, int>, QChar> &bondCIP;
    const QString &esterPrefix;
    QString &outFullName;
    QString &outError;
};

struct FusedResultStereoQuery {
    const RingSystemNameResult &res;
    const std::set<int> &handledStereo;
    const std::set<std::pair<int, int>> &handledBonds;
    const QString &esterPrefix;
    QString &outName;
    QString &outError;
};

struct RetainedSubSystemQuery {
    bool allowAllCarbonWhenSubstituted;
    bool checkPreferredInChIKeys;
    const std::vector<std::set<int>> *ringSubsetOverride = nullptr;
};

struct VonBaeyerStereoQuery {
    const std::map<int, QChar> &baseStereo;
    const std::map<int, int> &locantOf;
    const std::set<int> &handledBranchStereo;
    const std::vector<std::pair<std::pair<int, int>, QChar>> &macroEndoBonds;
    StereoResult &outStereoRes;
};

struct VonBaeyerAssembleQuery {
    const std::set<int> &ringUnionNodes;
    const std::vector<std::pair<int, QString>> &extraSubs;
    const std::set<int> &extraSubNeighborRingsNodes;
    IupacResult &outRes;
    bool allowAromaticOrGeneral = false;
    bool allowUnsaturatedOrtho = false;
    const std::set<int> &extraHandledStereo = {};
    const std::set<std::pair<int, int>> &extraHandledBonds = {};
};

struct FusedSpiroAssembleQuery {
    const std::vector<int> &compRingsA;
    const std::vector<int> &compRingsB;
    const std::vector<std::set<int>> &ringList;
    const std::vector<std::pair<int, QString>> &extraSubs;
    const std::set<int> &extraSkipNodes;
    IupacResult &outRes;
    const std::set<int> &extraHandledStereo = {};
    const std::set<std::pair<int, int>> &extraHandledBonds = {};
};

// 1. IupacEarlyAtomGroupHelpers.cpp
QString getInchiKeyForMol(int mol);
int isocyanateTerminalChalcogenZ(int nNode, int fromCarbon, const Graph &g);
bool isAcylCyanide(int i, const Graph &g);
bool isPeroxyCarboxylicAcid(int i, const Graph &g);

// 2. IupacAcyloxyStereoHelpers.cpp
int countCarbonSubtree(int startNode, int fromNode, const Graph &g);
QString joinPrefixAndParent(const QString &prefix, const QString &parentName);
QString iupacTryNameAcyloxySubstituentImpl(const AcyloxySubQuery &q);
std::vector<std::set<int>> collectSmallRingIndigoSets(int mol);
std::vector<std::pair<int, int>> collectMarkedCisTransBonds(int mol);
bool nameHasStereoDescriptor(const QString &name);
bool cloneHasEffectiveCipCenter(int clone);
bool molHasEffectiveCipStereo(int mol);

// 3. IupacAmidoChalcogenHelpers.cpp
QString iupacTryNameAmidoSubstituentImpl(const AmidoSubQuery &q);
QString encloseTokenForParenthesisNesting(const QString &tok);
QString formatMononuclearSubstituentPrefix(const std::map<QString, int> &subCounts);

// 4. IupacFusedSubstituentHelpers.cpp
QString simpleRingSubstituentName(const Graph &g, int ringAtom, int exoNei,
                                  const std::set<int> &ringUnionNodes, int mol = -1);
bool isPotentialPrincipalGroup(const Graph &g, int ringAtom, int exoNei, int order);
QString iupacNameFusedRingSubstituentImpl(const FusedRingSubQuery &q);

// 5-6. IupacFunctionalGroupAcylScan.cpp & IupacFunctionalGroupFinalize.cpp
bool iupacClassifyCarbonDoubleO(const ClassifyFGQuery &q, ClassifyFGCarbonWork &w,
                                FunctionalGroupClassification &result, bool &outConsumedNode);
FunctionalGroupClassification iupacClassifyFunctionalGroupsImpl(const ClassifyFGQuery &q);

// 7. IupacChainParentSeniorDispatch.cpp
IupacResult iupacTryNameRingNAcylMethanone(const FusedRuntimeEnv &env);
bool iupacRunChainParentSeniorDispatch(const FusedRuntimeEnv &env, const std::set<int> &ringNodeSet,
                                       const FunctionalGroupClassification &fgc, IupacResult &outRes);
QString iupacTryChainParentWithRingAndNSub(const FusedRuntimeEnv &env, const std::set<int> &sysNodes,
                                           const FunctionalGroupClassification &fgcIn,
                                           QString *outHardError = nullptr);

// 8-9. IupacNaphthaleneScorer.cpp & IupacNaphthaleneAssembler.cpp
void iupacScoreNaphthaleneFusion(const FusedRuntimeEnv &env, const NaphthaleneFusionQuery &q,
                                 NaphthaleneWorkState &ws);
IupacResult iupacAssembleNaphthaleneFusion(const FusedRuntimeEnv &env, const NaphthaleneFusionQuery &q,
                                           NaphthaleneWorkState &ws);
IupacResult iupacNameNaphthaleneFusion(const FusedRuntimeEnv &env, const NaphthaleneFusionQuery &q);

// 10. IupacFusedParentContextPrep.cpp
PreparedFusedContext iupacPrepareFusedParentContext(const FusedRuntimeEnv &env,
                                                   const std::set<int> &ringNodeSet,
                                                   const FunctionalGroupClassification &fgc,
                                                   const std::set<int> &extraSkipNodes = {});
bool iupacHasAcyclicChainSeniorGroup(const FusedRuntimeEnv &env, const std::set<int> &systemNodes,
                                      const FunctionalGroupClassification &fgc);

// 11. IupacMonoSpiroCandidateBuilder.cpp
bool iupacCollectSpiroSubsAndContext(const FusedRuntimeEnv &env, const SpiroSubsQuery &q);
void iupacPopulateMonoSpiroCand(const FusedRuntimeEnv &env, const std::set<int> &unionNodes,
                                const std::vector<std::pair<int, QString>> &subs, MonoSpiroCand &cand,
                                const PreparedFusedContext *prep = nullptr);

// 12. IupacMonoSpiroParentAssembler.cpp
std::optional<IupacResult> iupacSelectAndAssembleMonoSpiro(const FusedRuntimeEnv &env,
                                                           const MonoSpiroAssembleQuery &q);
bool iupacTryAssembleTwoRingSpiroParent(const FusedRuntimeEnv &env, const TwoRingSpiroQuery &q);

// 13. IupacFusedParentAssembler.cpp
QString iupacPrependFusedRingStereo(const QString &stereoPrefix, const QString &esterPrefix,
                                    const QString &fullName);
bool iupacIsValidPeripheralLocant(const QString &s);
bool iupacAssembleFusedParentName(const FusedRuntimeEnv &env, const FusedAssembleQuery &q);
bool iupacApplyStereoToFusedLocants(const FusedRuntimeEnv &env, const FusedStereoLocantQuery &q);
void iupacRecordFusedMultAttachLocant(const FusedRuntimeEnv &env, const std::map<int, QString> &locantMap);
bool iupacAssembleFusedParentNameWithStereo(const FusedRuntimeEnv &env, const FusedAssembleQuery &q);
bool iupacApplyFusedRingResultStereo(const FusedRuntimeEnv &env, const FusedResultStereoQuery &q);
int iupacComputeRingCompStats(const FusedRuntimeEnv &env, std::map<int, int> *outCompRingCount = nullptr,
                              std::vector<int> *outRingCompId = nullptr);

// 14. IupacSubstitutedRetainedParentNamer.cpp
std::optional<IupacResult> iupacTryNameSubstitutedRetainedSystem(const FusedRuntimeEnv &env,
                                                                 const RetainedSubSystemQuery &q);

// 15. IupacVonBaeyerParentAssembler.cpp
std::vector<std::pair<std::pair<int, int>, QChar>> iupacCollectMacroEndoBonds(
    const FusedRuntimeEnv &env, const std::set<int> &ringUnionNodes,
    const std::map<std::pair<int, int>, QChar> &bondCIP);
bool iupacFormatVonBaeyerStereo(const VonBaeyerStereoQuery &q);
bool iupacTryAssemblePolycyclicVonBaeyerParent(const FusedRuntimeEnv &env, const VonBaeyerAssembleQuery &q);
bool iupacTryAssembleBicyclicVonBaeyerParent(const FusedRuntimeEnv &env, const VonBaeyerAssembleQuery &q);

// 16. IupacFusedSpiroParentAssembler.cpp
bool iupacTryAssembleFusedSpiroParent(const FusedRuntimeEnv &env, const FusedSpiroAssembleQuery &q);


// ===========================================================================
// WS3 Phase 20 (v170) modular structs and exported bridge entry points
// ===========================================================================

struct Phase2CallbackEnv {
    const QString &deferredSection5Error;
    std::set<int> &phase2ForcedRingNodeSet;
    std::map<std::pair<int, int>, QString> &phase2ForcedRingSubstituentNames;
    std::set<int> &phase2ForcedHandledStereoIds;
    std::set<std::pair<int, int>> &phase2ForcedHandledBranchBonds;
    const std::function<IupacResult()> &namePhase2Monocyclic;
};

struct BicyclicPhase27State {
    bool active = false;
    bool validPreconditions = true;
    bool bicyclicSkeletonValid = false;
    bool useBenzoSmallKekule = false;
    bool allowSmall4RingAlkene = false;
    std::set<int> ringUnionNodes;
    Graph gBicycKek;
    GroupType winningType = GroupType::NONE;
    std::set<int> principalRingAtoms;
    std::set<int> principalExocyclicAtoms;
    std::set<int> principalGroupCarbons;
    std::vector<std::pair<int, QString>> ringSubstituents;
    std::set<int> handledBicycBranchStereo;
    std::set<std::pair<int, int>> handledBicycBranchBonds;
    std::map<std::pair<int, int>, QChar> bicycBondCIP;
    std::optional<IupacResult> earlyResult;
};

struct FusionTopologyState {
    int nRings = 0;
    bool hasBridged = false;
    bool hasPeri = false;
    bool hasP25_5 = false;
    int numRingComponents = 0;
    std::map<int, int> compRingCount;
    std::vector<int> ringCompId;
};

struct Phase44WorkState {
    bool allDisjoint = true;
    std::vector<std::set<int>> sssrRings;
};

struct Phase3WorkState {
    std::set<int> ring1Nodes;
    std::set<int> ring2Nodes;
    bool disjoint = false;
    int attach1 = -1;
    int attach2 = -1;
    std::pair<bool, int> sr1{false, 99};
    std::pair<bool, int> sr2{false, 99};
};

int iupacGetDemoteParentRingIndigoIdx();
void iupacSetMultAttachCapture(int indigoIdx, int *outLocant);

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
