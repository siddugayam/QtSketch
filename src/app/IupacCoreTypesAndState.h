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

// Lifetime-safe static-empty defaults for const-reference query struct fields
inline const std::set<int> &emptyIntSet() { static const std::set<int> s; return s; }
inline const std::vector<std::set<int>> &emptyRingSetVec() { static const std::vector<std::set<int>> v; return v; }
inline const std::map<int, int> &emptyIntMap() { static const std::map<int, int> m; return m; }
inline const std::map<int, QChar> &emptyStereoMap() { static const std::map<int, QChar> m; return m; }
inline const std::map<std::pair<int, int>, QChar> &emptyBondStereoMap() { static const std::map<std::pair<int, int>, QChar> m; return m; }
inline const std::function<void()> &emptyVoidFn() { static const std::function<void()> fn; return fn; }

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
    const std::vector<std::set<int>> &allIndependentRings = emptyRingSetVec();
    const std::set<int> &forbiddenNodes = emptyIntSet();
    const std::map<int, QChar> &stereoByGraphId = emptyStereoMap();
    std::set<int> *handledBranchStereoIds = nullptr;
    int mol = -1;
    const std::map<std::pair<int, int>, QChar> &branchBondStereo = emptyBondStereoMap();
    std::set<std::pair<int, int>> *handledBranchBonds = nullptr;
};

struct RingAsSubQuery {
    const Graph &g;
    const std::set<int> &ringNodes;
    int attachmentNode;
    int parentLinkNode;
    const std::vector<std::set<int>> &allIndependentRings = emptyRingSetVec();
    const std::set<int> &forbiddenNodes = emptyIntSet();
    const std::map<int, QChar> &stereoByGraphId = emptyStereoMap();
    std::set<int> *handledBranchStereoIds = nullptr;
    const std::map<int, int> &carbonSulfonamide = emptyIntMap();
    const std::map<int, int> &carbonSulfinamide = emptyIntMap();
    bool *outErr = nullptr;
    int mol = -1;
    const std::map<std::pair<int, int>, QChar> &branchBondStereo = emptyBondStereoMap();
    std::set<std::pair<int, int>> *handledBranchBonds = nullptr;
};

struct RingSystemAsSubQuery {
    const Graph &g;
    int mol;
    int rootAtom;
    const std::set<int> &ringSystemNodes;
    const std::vector<std::set<int>> &allIndependentRings;
    const std::set<int> &forbiddenNodes = emptyIntSet();
    const std::map<int, QChar> &stereoByGraphId = emptyStereoMap();
    int parentIdx = -1;
    const std::map<int, int> &carbonSulfonamide = emptyIntMap();
    const std::map<int, int> &carbonSulfinamide = emptyIntMap();
    const std::function<void()> &ensureStereoFn = emptyVoidFn();
    std::set<int> *handledBranchStereoIds = nullptr;
    const std::map<std::pair<int, int>, QChar> &branchBondStereo = emptyBondStereoMap();
    std::set<std::pair<int, int>> *handledBranchBonds = nullptr;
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
    int acylHalideHalogenZ = -1;
    int mol = -1;
    const std::vector<std::set<int>> &allIndependentRings = emptyRingSetVec();
    const std::map<int, QChar> &stereoByGraphId = emptyStereoMap();
    std::set<int> *handledBranchStereoIds = nullptr;
    const std::map<std::pair<int, int>, QChar> &branchBondStereo = emptyBondStereoMap();
    std::set<std::pair<int, int>> *handledBranchBonds = nullptr;
    std::map<int, int> *outNodeLocants = nullptr;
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
    bool *outFirstAttachHasLowerLocant = nullptr;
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
    const std::map<int, int> *acylHalideHalogen = nullptr;
    std::map<int, int> *outNodeLocants = nullptr;
    bool *outIsMultiplicative = nullptr;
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
    const std::vector<std::set<int>> &allRings = emptyRingSetVec();
    const std::map<std::pair<int, int>, QChar> &branchBondStereo = emptyBondStereoMap();
    std::set<std::pair<int, int>> *handledBranchBonds = nullptr;
};

struct SpliceBranchStereoQuery {
    QString subName;
    const Graph &g;
    int rootIdx;
    int parentIdx;
    const std::vector<std::set<int>> &allIndependentRings;
    const std::map<int, QChar> &stereoByGraphId;
    std::set<int> *handledBranchStereoIds;
    const std::map<std::pair<int, int>, QChar> &branchBondStereo = emptyBondStereoMap();
    std::set<std::pair<int, int>> *handledBranchBonds = nullptr;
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
    const std::set<int> &forbiddenNodes = emptyIntSet();
    int mol = -1;
    const std::map<int, QChar> &stereoByGraphId = emptyStereoMap();
    std::set<int> *handledBranchStereoIds = nullptr;
    const std::map<std::pair<int, int>, QChar> &branchBondStereo = emptyBondStereoMap();
    std::set<std::pair<int, int>> *handledBranchBonds = nullptr;
};

struct DiazenylSubQuery {
    int nNode;
    int fromNode;
    const Graph &g;
    const std::vector<std::set<int>> &allIndependentRings;
    const std::set<int> &forbiddenNodes = emptyIntSet();
    int mol = -1;
    const std::map<int, QChar> &stereoByGraphId = emptyStereoMap();
    std::set<int> *handledBranchStereoIds = nullptr;
    const std::map<std::pair<int, int>, QChar> &branchBondStereo = emptyBondStereoMap();
    std::set<std::pair<int, int>> *handledBranchBonds = nullptr;
};


struct AcyloxySubQuery {
    int oNode;
    int fromNode;
    const Graph &g;
    const std::vector<std::set<int>> &allIndependentRings;
    int mol = -1;
    const std::map<int, QChar> &stereoByGraphId = emptyStereoMap();
    std::set<int> *handledBranchStereoIds = nullptr;
    const std::map<std::pair<int, int>, QChar> &branchBondStereo = emptyBondStereoMap();
    std::set<std::pair<int, int>> *handledBranchBonds = nullptr;
};

struct AmidoSubQuery {
    int nNode;
    int fromNode;
    const Graph &g;
    const std::vector<std::set<int>> &allIndependentRings;
    int mol = -1;
    const std::map<int, QChar> &stereoByGraphId = emptyStereoMap();
    std::set<int> *handledBranchStereoIds = nullptr;
    const std::map<std::pair<int, int>, QChar> &branchBondStereo = emptyBondStereoMap();
    std::set<std::pair<int, int>> *handledBranchBonds = nullptr;
    const std::set<int> &callerForbidden = emptyIntSet();
};

} // namespace iupac_core
