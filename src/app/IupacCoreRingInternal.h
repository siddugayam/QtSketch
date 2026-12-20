#pragma once

#include "IupacCoreSubstituentInternal.h"

namespace iupac_core {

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


} // namespace iupac_core
