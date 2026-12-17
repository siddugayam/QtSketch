#pragma once

#include "IupacNamer.h"
#include "GraphTypes.h"
#include "NamingTypes.h"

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

// Bridge functions implemented in IupacNamer.cpp
QString iupacNameBranchGraph(const BranchGraphQuery &q);
QString iupacNameRingAsSubstituent(const RingAsSubQuery &q);
QString iupacNameRingSystemAsSubstituent(const RingSystemAsSubQuery &q);
bool iupacBranchHasStereoOrCIP(const BranchStereoCheckQuery &q);
void iupacRecordCapturedAtomLocant(int mol, int indigoIdx, int locant);
std::vector<int> iupacLookupCachedBranchPath(const Graph *gPtr, int rootIdx, int parentIdx);

// Early helpers exported from IupacNamer.cpp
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

} // namespace iupac_core
