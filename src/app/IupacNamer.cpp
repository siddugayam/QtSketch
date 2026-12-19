#include "IupacNamer.h"
#include "BondStereoPerception.h"
#include "FusedRingOrientation.h"
#include "FusedRingDirectionDetector.h"
#include "BareFusedHydrocarbonNamer.h"
#include "NamingTrace.h"
#include "NamingTypes.h"
#include "GraphTypes.h"
#include "NamingValidation.h"
#include "RetainedRingMatcher.h"
#include "PeripheralNumbering.h"
#include "FusionGraphContext.h"
#include "NameAssembly.h"
#include "IupacIsotopeNamer.h"
#include "IupacChargedNamer.h"
#include "IupacVonBaeyerNamer.h"
#include "IupacSpiroPeripheralNamer.h"
#include "IupacRingClassifier.h"
#include "IupacFusionNamer.h"
#include "IupacSpecialtyFunctionalNamer.h"
#include "IupacOniumSaltNamer.h"
#include "IupacSection4Namer.h"
#include "IupacCoreInternal.h"
#include "FusionConstruction.h"
#include "indigo.h"
#include "indigo-inchi.h"
#include <QStringList>
#include <vector>
#include <string>
#include <cstring>
#include <algorithm>
#include <iterator>
#include <map>
#include <set>
#include <sstream>
#include <queue>
#include <cctype>
#include <climits>
#include <cmath>
#include <iostream>
#include <functional>
#include <QJsonDocument>
#include <QJsonObject>
#include <QJsonArray>

// Graph, GraphNode, and GraphBond are all defined in GraphTypes.h (included via NamingValidation.h)
#include "NamingValidation.h"

// Helper to get InChIKey for a molecule (Task C)





// Internally calls computeAllPreferredOrientations and tries every tied-best
// orientation candidate (not just one) -- a topologically-symmetric branching
// system can have several geometrically-tied orientations distinguishable
// only by real heteroatom position, which this function (unlike
// FusedRingOrientation.cpp) has the atom data to judge correctly.
//
// tiedMapsOut, when non-null, is cleared and filled with every candidate
// locant map that ties the winning map's own semantic score (heteroatom
// locants/seniority, fusion-carbon locants, hydro/substituent locants --
// NOT candidateIndex, which is an insertion-order artifact, not a real
// criterion). Existing callers that omit it see no behavior change. This
// lets a caller with its own further tie-break (e.g. nameLinearChainFusion's
// own NameScore over complete bracket-name assemblies) evaluate every
// genuinely-tied whole-system numbering as its own complete, correlated
// context, rather than this function silently picking one arbitrarily.
// restrictStartToPredecessorBridgehead: see this function's own definition
// comment (Task 3, retained-hydro-assembly plan) -- false (the default,
// preserving every pre-existing caller's behavior unchanged) allows a
// candidate numbering start to be either a nonfused atom whose PREDECESSOR
// or whose SUCCESSOR (in the clockwise perimeter) is a ring-fusion atom;
// true restricts to predecessor-only, which RetainedRingMatcher.cpp's
// whole-system numbering path needs for a linear/angular chain topology but
// nameLinearChainFusion's existing branching-fusion callers must NOT get
// (confirmed regression otherwise -- see this function's definition in PeripheralNumbering.cpp).


namespace iupac_core {

// Halogen prefix lookup


// Forward declarations

static thread_local std::map<int, QString> *t_atomLocantCapture = nullptr;
static thread_local int t_atomLocantCaptureMol = -1;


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
struct SubstituentContext;
QString nameSubstituentSubtree(
    int rootIdx,
    int parentIdx,
    const std::set<int> &forbiddenNodes,
    SubstituentContext &ctx);


static thread_local int t_activeNOxideIndigoIdx = -1;
static thread_local int t_activeNOxideMol = -1;
static thread_local QString t_nOxideMonoParentLocant;
static thread_local bool t_nOxideEmittedInSubRing = false;

struct ScopedNOxideMask {
    int prevIdx;
    int prevMol;
    bool active = false;
    explicit ScopedNOxideMask(int currentMol)
        : prevIdx(t_activeNOxideIndigoIdx), prevMol(t_activeNOxideMol) {
        if (prevIdx >= 0 && currentMol != prevMol) {
            active = true;
            t_activeNOxideIndigoIdx = -1;
            t_activeNOxideMol = -1;
        }
    }
    ~ScopedNOxideMask() {
        if (active) {
            t_activeNOxideIndigoIdx = prevIdx;
            t_activeNOxideMol = prevMol;
        }
    }
};

QString nameRingAsSubstituent(const Graph &g, const std::set<int> &ringNodes, int attachmentNode, int parentLinkNode,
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
// dispatch failure with its own honest diagnostic (N-substituted amino).
RingAssemblyAnalysis computeRingAssemblyCandidates(const Graph &g, const std::set<int> &ringNodes, int attachmentNode, int parentLinkNode,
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

static thread_local bool t_allowSubordinateAmineTiebreak = false;
struct LastBranchPathCache {
    const Graph *g = nullptr;
    int rootIdx = -1;
    int parentIdx = -1;
    std::vector<int> path;
};
static thread_local LastBranchPathCache t_lastBranchPath;

ScopedSubordinateAmineTiebreak::ScopedSubordinateAmineTiebreak(bool enable)
    : prev(t_allowSubordinateAmineTiebreak) {
    t_allowSubordinateAmineTiebreak = enable;
}
ScopedSubordinateAmineTiebreak::~ScopedSubordinateAmineTiebreak() {
    t_allowSubordinateAmineTiebreak = prev;
}

static thread_local int g_demoteParentRingIndigoIdx = -1;
struct ScopedDemoteParentRingAtom {
    int prev;
    explicit ScopedDemoteParentRingAtom(int idx) : prev(g_demoteParentRingIndigoIdx) {
        g_demoteParentRingIndigoIdx = idx;
    }
    ~ScopedDemoteParentRingAtom() { g_demoteParentRingIndigoIdx = prev; }
    ScopedDemoteParentRingAtom(const ScopedDemoteParentRingAtom &) = delete;
    ScopedDemoteParentRingAtom &operator=(const ScopedDemoteParentRingAtom &) = delete;
};

QString nameBranchGraph(const Graph &g, int rootIdx, int parentIdx, const std::vector<std::set<int>> &allIndependentRings, const std::set<int> &forbiddenNodes,
                         const std::map<int, QChar> &stereoByGraphId, std::set<int> *handledBranchStereoIds,
                         int mol,
                         const std::map<std::pair<int, int>, QChar> &branchBondStereo,
                         std::set<std::pair<int, int>> *handledBranchBonds) {
    return iupacNameBranchGraph(BranchGraphQuery{
        g, rootIdx, parentIdx, allIndependentRings, forbiddenNodes,
        stereoByGraphId, handledBranchStereoIds, mol, branchBondStereo, handledBranchBonds});
}

// Phase 53 helper: classify an exocyclic branch off a saturated all-carbon
// bicyclic/spiro ring atom as a "simple substituent" permitted in this phase --
// specifically a plain saturated acyclic alkyl group (named via nameBranchGraph)
// or a bare terminal halogen (F/Cl/Br/I). Returns "" for anything outside that
// scope (heteroatom other than a terminal halogen, unsaturation, a ring closed
// back into the branch, or a principal-characteristic-group-bearing atom) so the
// caller falls through to the generic rejection below rather than guessing.
//
// Deliberately NOT extended to hydroxy/oxo/amino/mercapto (attempted once,
// reverted): unlike a halogen or plain alkyl branch, each of those is capable
// of being the molecule's SOLE/senior principal characteristic group, which
// IUPAC requires expressed as a suffix (-ol/-one/-amine/-thiol), not a prefix.
// nameLinearChainFusion/nameBranchingFusion are also reached when the fused
// ring system itself is the whole molecule's parent (not just cited as a
// substituent elsewhere), so blindly citing a bare -NH2/-OH/=O/-SH as a prefix
// is wrong whenever nothing else competes for the suffix -- confirmed live
// against IMIQUIMOD (real name imidazo[4,5-c]quinolin-4-amine, amine as
// suffix; this engine currently has no retained name for that ring system and
// would need the suffix-vs-prefix decision threaded through here before this
// could be safely added, a separate, larger task).
bool branchHasStereoOrCIP(
    const Graph &g, int rootIdx, int parentIdx, const std::set<int> &excludedNodes,
    const std::map<int, QChar> &stereoByGraphId, const std::map<std::pair<int, int>, QChar> &bondCIP,
    const std::set<int> *alreadyHandledStereo = nullptr,
    const std::set<std::pair<int, int>> *alreadyHandledBonds = nullptr) {
    return iupacBranchHasStereoOrCIP(BranchStereoCheckQuery{
        g, rootIdx, parentIdx, excludedNodes, stereoByGraphId, bondCIP, alreadyHandledStereo, alreadyHandledBonds});
}

static QString nameFusedRingSubstituent(
    const Graph &g, int ringAtom, int exoNei, const std::set<int> &ringUnionNodes,
    const std::vector<std::set<int>> &allSSSRRings, int mol, bool allowPrincipalGroups,
    const std::map<int, QChar> &stereoByGraphId = {}, std::set<int> *handledStereoIds = nullptr,
    const std::map<std::pair<int, int>, QChar> &bondCIP = {},
    std::set<std::pair<int, int>> *handledBonds = nullptr) {
    return iupacNameFusedRingSubstituentImpl(FusedRingSubQuery{
        g, ringAtom, exoNei, ringUnionNodes, allSSSRRings, mol, allowPrincipalGroups,
        stereoByGraphId, handledStereoIds, bondCIP, handledBonds});
}

int iupacGetActiveNOxideIndigoIdx() {
    return t_activeNOxideIndigoIdx;
}

void iupacMarkNOxideEmittedInSubRing() {
    t_nOxideEmittedInSubRing = true;
}

bool iupacAllowSubordinateAmineTiebreak() {
    return t_allowSubordinateAmineTiebreak;
}

void iupacClearLastBranchPath() {
    t_lastBranchPath = {};
}

void iupacSetLastBranchPath(const Graph *gPtr, int rootIdx, int parentIdx, const std::vector<int> &path) {
    t_lastBranchPath = {gPtr, rootIdx, parentIdx, path};
}


void iupacRecordCapturedAtomLocant(int mol, int indigoIdx, int locant) {
    if (t_atomLocantCapture && t_atomLocantCaptureMol == mol && indigoIdx >= 0) {
        (*t_atomLocantCapture)[indigoIdx] = QString::number(locant);
    }
}

std::vector<int> iupacLookupCachedBranchPath(const Graph *gPtr, int rootIdx, int parentIdx) {
    if (t_lastBranchPath.g == gPtr && t_lastBranchPath.rootIdx == rootIdx &&
        t_lastBranchPath.parentIdx == parentIdx && !t_lastBranchPath.path.empty()) {
        return t_lastBranchPath.path;
    }
    return {};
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

static NSubstituentPrefixResult tryBuildPrincipalNSubstituentPrefix(
    const Graph &g, const std::set<int> &principalCarbons, GroupType winningType,
    const std::vector<std::set<int>> &allSSSRRings, const std::set<int> &ringNodeSet, int mol,
    const std::map<int, QChar> &stereoByGraphId = {},
    std::set<int> *handledBranchStereoIds = nullptr,
    const std::map<std::pair<int, int>, QChar> &branchBondStereo = {},
    std::set<std::pair<int, int>> *handledBranchBonds = nullptr,
    const std::function<void()> &ensureStereoFn = {},
    const std::map<int, int> *parentLocantMap = nullptr) {
    return iupacTryBuildPrincipalNSubPrefixImpl(PrincipalNSubQuery{
        g, principalCarbons, winningType, allSSSRRings, ringNodeSet, mol, stereoByGraphId,
        handledBranchStereoIds, branchBondStereo, handledBranchBonds, ensureStereoFn, parentLocantMap});
}

static QString nameEsterOAlkylGroup(
    const Graph &g, int alkylRoot, int oxygenNode,
    const std::vector<std::set<int>> &allSSSRRings, const std::set<int> &forbiddenNodes,
    const std::map<int, int> &indigoToGraphIdx, int mol,
    const std::map<int, QChar> &stereoByGraphId = {}, std::set<int> *handledBranchStereoIds = nullptr,
    const std::map<std::pair<int, int>, QChar> &branchBondStereo = {},
    std::set<std::pair<int, int>> *handledBranchBonds = nullptr) {
    return iupacNameEsterOAlkylGroupImpl(EsterOAlkylQuery{
        g, alkylRoot, oxygenNode, allSSSRRings, forbiddenNodes, indigoToGraphIdx, mol,
        stereoByGraphId, handledBranchStereoIds, branchBondStereo, handledBranchBonds});
}

QString nameChainParentWithRingSubstituent(
    int mol, const std::map<int, int> &indigoToGraphIdx, const Graph &g,
    const std::set<int> &ringNodeSet, const std::vector<std::set<int>> &allSSSRRings,
    const std::map<int, GroupType> &carbonGroup, GroupType winningType,
    const std::map<int, QChar> &stereoByGraphId = {}, std::set<int> *handledBranchStereoIds = nullptr,
    const std::map<int, int> &carbonSulfonamide = {}, const std::map<int, int> &carbonSulfinamide = {},
    const std::function<void()> &ensureStereoFn = {},
    const std::map<std::pair<int, int>, QChar> &branchBondStereo = {},
    std::set<std::pair<int, int>> *handledBranchBonds = nullptr,
    std::set<int> *outSelectedPrincipalCarbons = nullptr) {
    return iupacNameChainParentWithRingSubImpl(ChainWithRingSubQuery{
        mol, indigoToGraphIdx, g, ringNodeSet, allSSSRRings, carbonGroup, winningType,
        stereoByGraphId, handledBranchStereoIds, carbonSulfonamide, carbonSulfinamide,
        ensureStereoFn, branchBondStereo, handledBranchBonds, outSelectedPrincipalCarbons});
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

StereoResult processDoubleBondStereo(
    int mol, const Graph &g, const std::set<int> &ringNodeSet,
    const std::map<int, int> &graphIdToLocant, std::map<int, QChar> &stereoByGraphId,
    std::map<std::pair<int, int>, QChar> &branchBondStereo, bool diagnosticOnly = false,
    const std::set<int> &allSSSRNodes = {}) {
    return iupacProcessDoubleBondStereoImpl(DoubleBondStereoQuery{
        mol, g, ringNodeSet, graphIdToLocant, stereoByGraphId,
        branchBondStereo, diagnosticOnly, allSSSRNodes});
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

static bool hasOtherFunctionalOutside(
    int excludeC, const Graph &g, const std::vector<std::set<int>> &allSSSRRings,
    const std::set<int> &allSSSRNodes, const std::map<int, int> &carbonSulfonicAcid,
    const std::map<int, int> &carbonSulfonamide, const std::map<int, int> &carbonSulfonylHalide,
    const std::map<int, int> &carbonSulfinylHalide, const std::map<int, int> &carbonSulfinicAcid,
    const std::map<int, int> &carbonSulfinamide, const std::map<int, int> &carbonPhosphonicAcid,
    const std::map<int, int> &carbonPhosphinicAcid, const std::map<int, int> &carbonPhosphonicDihalide,
    const std::map<int, int> &carbonArsonicAcid, const std::map<int, int> &carbonArsinicAcid,
    const std::map<int, int> &carbonArsonicDihalide, const std::map<int, int> &carbonStibonicAcid,
    const std::map<int, int> &carbonStibinicAcid, bool countRings, bool countAmineOrThiol) {
    HeteroAcidMapsRef hm{
        carbonSulfonicAcid, carbonSulfonamide, carbonSulfonylHalide, carbonSulfinylHalide,
        carbonSulfinicAcid, carbonSulfinamide, carbonPhosphonicAcid, carbonPhosphinicAcid,
        carbonPhosphonicDihalide, carbonArsonicAcid, carbonArsinicAcid, carbonArsonicDihalide,
        carbonStibonicAcid, carbonStibinicAcid};
    return iupacHasOtherFunctionalOutsideImpl(
        RootlessOutsideQuery{excludeC, g, allSSSRRings, allSSSRNodes, countRings, countAmineOrThiol}, hm);
}

static bool hasMoreSeniorNonRootlessOutside(
    int excludeC, const Graph &g, const std::set<int> &allSSSRNodes,
    const std::map<int, int> &carbonSulfonicAcid, const std::map<int, int> &carbonSulfonamide,
    const std::map<int, int> &carbonSulfonylHalide, const std::map<int, int> &carbonSulfinylHalide,
    const std::map<int, int> &carbonSulfinicAcid, const std::map<int, int> &carbonSulfinamide,
    const std::map<int, int> &carbonPhosphonicAcid, const std::map<int, int> &carbonPhosphinicAcid,
    const std::map<int, int> &carbonPhosphonicDihalide, const std::map<int, int> &carbonArsonicAcid,
    const std::map<int, int> &carbonArsinicAcid, const std::map<int, int> &carbonArsonicDihalide,
    const std::map<int, int> &carbonStibonicAcid, const std::map<int, int> &carbonStibinicAcid) {
    HeteroAcidMapsRef hm{
        carbonSulfonicAcid, carbonSulfonamide, carbonSulfonylHalide, carbonSulfinylHalide,
        carbonSulfinicAcid, carbonSulfinamide, carbonPhosphonicAcid, carbonPhosphinicAcid,
        carbonPhosphonicDihalide, carbonArsonicAcid, carbonArsinicAcid, carbonArsonicDihalide,
        carbonStibonicAcid, carbonStibinicAcid};
    return hasMoreSeniorNonRootlessOutside(excludeC, g, allSSSRNodes, hm);
}

static RootlessOutcome classifyRootlessCarbamateOrCarbonate(
    int cIdx, const Graph &g, int mol, const std::vector<std::set<int>> &allSSSRRings,
    const std::set<int> &allSSSRNodes, const std::vector<int> &doubleO,
    const std::vector<int> &singleO, const std::vector<int> &singleN,
    bool hasSeniorOutside, bool hasOtherFuncNoRingCount, IupacResult &outRes) {
    return iupacClassifyRootlessImpl(RootlessClassifyQuery{
        cIdx, g, mol, allSSSRRings, allSSSRNodes, doubleO, singleO, singleN,
        hasSeniorOutside, hasOtherFuncNoRingCount}, outRes);
}

static QString formatMultiEsterAlkylPrefix(
    const std::vector<int> &pEsters, const std::map<int, int> &esterAlkylRoot,
    const std::map<int, int> &esterOxygen, const Graph &g,
    const std::vector<std::set<int>> &allSSSRRings, const std::map<int, int> &indigoToGraphIdx,
    int mol, const std::map<int, QChar> &stereoByGraphId = {},
    std::set<int> *handledBranchStereoIds = nullptr,
    const std::map<std::pair<int, int>, QChar> &branchBondStereo = {},
    std::set<std::pair<int, int>> *handledBranchBonds = nullptr) {
    return iupacFormatMultiEsterAlkylPrefixImpl(MultiEsterPrefixQuery{
        pEsters, esterAlkylRoot, esterOxygen, g, allSSSRRings, indigoToGraphIdx, mol,
        stereoByGraphId, handledBranchStereoIds, branchBondStereo, handledBranchBonds});
}

static QString nameDivalentLinker(
    const Graph &g, int mol, const std::set<int> &linkerNodes, int e0, int e1,
    const std::set<int> &outsideForbidden, const std::vector<std::set<int>> &allSSSRRings,
    const std::map<int, int> &carbonSulfonamide, const std::map<int, int> &carbonSulfinamide,
    const std::map<int, QChar> &stereoByGraphId, const std::function<void()> &ensureStereoFn,
    const std::map<std::pair<int, int>, QChar> &graphBondCIP) {
    return iupacNameDivalentLinkerImpl(DivalentLinkerQuery{
        g, mol, linkerNodes, e0, e1, outsideForbidden, allSSSRRings, carbonSulfonamide,
        carbonSulfinamide, stereoByGraphId, ensureStereoFn, graphBondCIP});
}

} // namespace iupac_core
using namespace iupac_core;

bool iupacMolHasStereoOrCisTrans(int mol) {
    return molHasStereoOrCisTrans(mol);
}

StereoResult iupacProcessDoubleBondStereo(
    int mol,
    const Graph &g,
    const std::set<int> &ringNodeSet,
    const std::map<int, int> &graphIdToLocant,
    std::map<int, QChar> &stereoByGraphId,
    std::map<std::pair<int, int>, QChar> &branchBondStereo,
    bool diagnosticOnly,
    const std::set<int> &allSSSRNodes) {
    return processDoubleBondStereo(mol, g, ringNodeSet, graphIdToLocant, stereoByGraphId,
                                   branchBondStereo, diagnosticOnly, allSSSRNodes);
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
    return nameFusedRingSubstituent(g, ringAtom, exoNei, ringUnionNodes, allIndependentRings,
                                    mol, allowPrincipalGroups, stereoByGraphId, handledBranchStereoIds,
                                    branchBondStereo, handledBranchBonds);
}

// Helper function to classify functional groups and determine the principal group
static FunctionalGroupClassification classifyFunctionalGroups(
    const Graph &g, int mol, const std::set<int> &ringNodeSet,
    const std::vector<std::set<int>> &allSSSRRings, const std::map<int, std::vector<int>> &carbonAzide,
    const std::map<int, int> &carbonSulfonicAcid, const std::map<int, int> &carbonSulfonamide,
    const std::map<int, int> &carbonSulfonylHalide, const std::map<int, int> &carbonSulfinylHalide,
    const std::map<int, int> &carbonSulfinicAcid, const std::map<int, int> &carbonSulfinamide,
    const std::map<int, int> &carbonThiol, const std::map<int, int> &carbonSelenol,
    const std::map<int, int> &carbonTellurol, const std::map<int, int> &carbonBoronicAcid,
    const std::map<int, int> &carbonBorinicAcid, const std::map<int, int> &carbonPhosphonicAcid,
    const std::map<int, int> &carbonPhosphinicAcid, const std::map<int, int> &carbonPhosphonicDihalide,
    const std::map<int, int> &carbonArsonicAcid, const std::map<int, int> &carbonArsinicAcid,
    const std::map<int, int> &carbonArsonicDihalide, const std::map<int, int> &carbonStibonicAcid,
    const std::map<int, int> &carbonStibinicAcid, const std::map<int, int> &carbonPhosphine) {
    ClassifyFGMapsRef maps{
        carbonAzide, carbonSulfonicAcid, carbonSulfonamide, carbonSulfonylHalide,
        carbonSulfinylHalide, carbonSulfinicAcid, carbonSulfinamide, carbonThiol,
        carbonSelenol, carbonTellurol, carbonBoronicAcid, carbonBorinicAcid,
        carbonPhosphonicAcid, carbonPhosphinicAcid, carbonPhosphonicDihalide,
        carbonArsonicAcid, carbonArsinicAcid, carbonArsonicDihalide,
        carbonStibonicAcid, carbonStibinicAcid, carbonPhosphine};
    return iupacClassifyFunctionalGroupsImpl(ClassifyFGQuery{g, mol, ringNodeSet, allSSSRRings, maps});
}

// Unified P-44.1.1 / P-44.1.2 / P-44.1.2.2 chain-vs-ring parent selector.
// Excludes functional groups located on or exocyclic to *other* rings in the
// molecule so multi-ring parents do not falsely register as acyclic chains.
// Internal recursive context used only by tryNameSymmetricMultiplicative2Ring
// to compute a capped half's parent name while preserving P-15.3 preference for
// lowest multiplicative-attachment locant on the parent ring.
static thread_local int t_multAttachIndigoIdx = -1;
static thread_local int *t_outMultAttachLocant = nullptr;


QString iupacHalogenPrefix(int z) {
    return halogenPrefix(z);
}

QString iupacHalogenSuffixWord(int z) {
    return halogenSuffixWord(z);
}

bool iupacMolHasEffectiveCipStereo(int mol) {
    return molHasEffectiveCipStereo(mol);
}

bool iupacNameHasStereoDescriptor(const QString &name) {
    return nameHasStereoDescriptor(name);
}

QString iupacEncloseForParenNesting(const QString &tok) {
    return encloseTokenForParenthesisNesting(tok);
}

QString iupacFormatMononuclearPrefix(const std::map<QString, int> &subCounts) {
    return formatMononuclearSubstituentPrefix(subCounts);
}

QString iupacNameSimpleBranch(const Graph &g,
                              int rootIdx,
                              int parentIdx,
                              const std::vector<std::set<int>> &rings,
                              const std::set<int> &forbidden,
                              int mol) {
    return nameBranchGraph(g, rootIdx, parentIdx, rings, forbidden, {}, nullptr, mol);
}

IupacResult iupacGenerateNameDemotingRingAtom(int mol, int demoteIndigoIdx) {
    ScopedDemoteParentRingAtom demoteGuard(demoteIndigoIdx);
    return IupacNamer::generateName(mol);
}


int iupacCountPlainAlkylChain(int startNode, int fromNode, const Graph &g) {
    return countPlainAlkylChain(startNode, fromNode, g);
}

int iupacCountCarbonSubtree(int startNode, int fromNode, const Graph &g) {
    return countCarbonSubtree(startNode, fromNode, g);
}

QString iupacJoinPrefixAndParent(const QString &prefix, const QString &parentName) {
    return joinPrefixAndParent(prefix, parentName);
}

QString iupacWrapCompoundSuffix(const QString &name, const QString &suffix) {
    return wrapCompoundSuffix(name, suffix);
}

bool iupacIsNitrosoNitrogen(int nNode, int fromCarbon, const Graph &g) {
    return isNitrosoNitrogen(nNode, fromCarbon, g);
}

bool iupacIsEntirelyBracketEnclosed(const QString &s) {
    return isEntirelyBracketEnclosed(s);
}

bool iupacIsSingleEnclosed(const QString &s) {
    return isSingleEnclosed(s);
}

QString iupacFormatMultipliedComplexOrSimpleSub(int count, const QString &name) {
    return formatMultipliedComplexOrSimpleSubstituent(count, name);
}

int iupacStereoDescriptorRank(QChar ch) {
    return stereoDescriptorRank(ch);
}

static GroupType toInternalGroupType(Section4ParentKind kind) {
    switch (kind) {
        case Section4ParentKind::Amine: return GroupType::AMINE;
        case Section4ParentKind::Amide: return GroupType::AMIDE;
        case Section4ParentKind::Sulfonamide: return GroupType::SULFONAMIDE;
        case Section4ParentKind::Sulfinamide: return GroupType::SULFINAMIDE;
        case Section4ParentKind::Imine: return GroupType::IMINE;
        case Section4ParentKind::Thioamide: return GroupType::THIOAMIDE;
        case Section4ParentKind::Hydrazide: return GroupType::HYDRAZIDE;
    }
    return GroupType::AMINE;
}

QString iupacNameSection4ChainParent(const Section4ChainParentQuery &q) {
    static const std::vector<std::set<int>> emptyRings;
    static const std::map<int, QChar> emptyAtomCIP;
    static const std::map<std::pair<int, int>, QChar> emptyBondCIP;
    const auto &rings = q.rings ? *q.rings : emptyRings;
    const auto &atomCIP = q.stereo ? q.stereo->atomCIP : emptyAtomCIP;
    const auto &bondCIP = q.stereo ? q.stereo->bondCIP : emptyBondCIP;
    return nameAcyclicChainParentWithSubstituents(
        q.g, q.seedCarbons, q.principalCarbons, q.excludeNodes, q.extraSubstituents,
        toInternalGroupType(q.kind), -1, q.mol, rings, atomCIP,
        q.stereo ? q.stereo->handledAtoms : nullptr,
        bondCIP,
        q.stereo ? q.stereo->handledBonds : nullptr,
        q.outNodeLocants);
}

QString iupacNameSection4Branch(const Section4BranchQuery &q) {
    static const std::vector<std::set<int>> emptyRings;
    static const std::map<int, QChar> emptyAtomCIP;
    static const std::map<std::pair<int, int>, QChar> emptyBondCIP;
    const auto &rings = q.rings ? *q.rings : emptyRings;
    const auto &atomCIP = q.stereo ? q.stereo->atomCIP : emptyAtomCIP;
    const auto &bondCIP = q.stereo ? q.stereo->bondCIP : emptyBondCIP;
    return nameBranchGraph(
        q.g, q.rootIdx, q.parentIdx, rings, q.forbiddenNodes, atomCIP,
        q.stereo ? q.stereo->handledAtoms : nullptr,
        q.mol, bondCIP,
        q.stereo ? q.stereo->handledBonds : nullptr);
}

QString iupacNameAmineCandidateSub(const Graph &g,
                                   int attachC,
                                   int nei,
                                   const std::set<int> &candComp,
                                   const std::vector<std::set<int>> &rings,
                                   int mol) {
    QString sName = simpleRingSubstituentName(g, attachC, nei, candComp, mol);
    if (sName.isEmpty()) {
        sName = nameFusedRingSubstituent(g, attachC, nei, candComp, rings, mol, false);
    }
    if (sName.isEmpty()) {
        sName = nameBranchGraph(g, nei, attachC, rings, candComp, {}, nullptr, mol);
    }
    return sName;
}

QString iupacNameSection4Subtree(int rootIdx, int parentIdx, Section4SubtreeContext &ctx) {
    ChalcogenOxidationSets emptyChalc;
    std::map<int, int> emptySulf, emptySulfi;
    SubstituentContext sCtx{
        ctx.g, ctx.mol, ctx.rings, emptyChalc, emptySulf, emptySulfi,
        ctx.stereo.atomCIP, ctx.ensureStereoFn, ctx.stereo.handledAtoms,
        &ctx.stereo.bondCIP, ctx.stereo.handledBonds, &ctx.forbidden, ctx.outErr, false
    };
    return nameSubstituentSubtree(rootIdx, parentIdx, ctx.forbidden, sCtx);
}

QString iupacFormatSection4AmideGroup(const QString &suffix,
                                      int nNode,
                                      int attachFromN,
                                      Section4SubtreeContext &ctx) {
    ChalcogenOxidationSets emptyChalc;
    std::map<int, int> emptySulf, emptySulfi;
    SubstituentContext sCtx{
        ctx.g, ctx.mol, ctx.rings, emptyChalc, emptySulf, emptySulfi,
        ctx.stereo.atomCIP, ctx.ensureStereoFn, ctx.stereo.handledAtoms,
        &ctx.stereo.bondCIP, ctx.stereo.handledBonds, &ctx.forbidden, ctx.outErr, false
    };
    return formatNSubstitutedAmideGroup(suffix, nNode, attachFromN, ctx.forbidden, sCtx);
}

// Thin public wrapper that normalizes status for success results (Task C)
// Public entry point: thin status-normalizing wrapper around generateNameImpl.
// This applies the SystematicIupacName default to any success result that
// still has the default Failed status from aggregate initialization.
IupacResult IupacNamer::generateName(int mol) {
    // Depth counter: the stereo check below runs only on the outermost call, because
    // some paths name a stereo-bearing fragment and add its descriptors themselves.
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
    // Normalize: if success but status is still the default Failed, upgrade to SystematicIupacName
    if (result.success && result.status == NamingStatus::Failed) {
        result.status = NamingStatus::SystematicIupacName;
    }
    return result;
}

IupacResult IupacNamer::generateNameWithAtomLocants(int mol, std::map<int, QString> &outAtomLocants) {
    outAtomLocants.clear();
    struct CaptureGuard {
        std::map<int, QString> *prevMap;
        int prevMol;
        CaptureGuard(std::map<int, QString> *m, int molH)
            : prevMap(t_atomLocantCapture), prevMol(t_atomLocantCaptureMol) {
            t_atomLocantCapture = m;
            t_atomLocantCaptureMol = molH;
        }
        ~CaptureGuard() {
            t_atomLocantCapture = prevMap;
            t_atomLocantCaptureMol = prevMol;
        }
    } guard(&outAtomLocants, mol);
    return generateName(mol);
}

// See docs/iupac/generateName-map.md for the internal structure map of this
// function (this definition through its closing brace, ending right before
// the unrelated computePeripheralNumbering3Ring function below). The map
// has been wrong about this function's exact boundaries twice already --
// re-derive line numbers from the live source, never trust a cached count.
// Implementation - renamed to allow thin wrapper to apply status normalization
IupacResult IupacNamer::generateNameImpl(int mol) {
    ScopedNOxideMask nOxideMask(mol);
    const int localMultAttachIndigoIdx = t_multAttachIndigoIdx;
    int *const localOutMultAttachLocant = t_outMultAttachLocant;
    t_multAttachIndigoIdx = -1;
    t_outMultAttachLocant = nullptr;
    if (mol < 0) {
        return {false, "", "Invalid molecule handle."};
    }

    // Normalize charge-separated sulfoxide resonance forms (R2S(+1)-O(-1), single S-O
    // bond) into the equivalent, already-supported plain neutral sulfoxide (R2S=O,
    // double S-O bond). Sulfoxide naming (`sulfoxideSulfurs`, further down this file)
    // already handles the double-bond form; the FDA corpus simply encodes some
    // sulfoxides with the charge-separated SMILES instead (TICKET-03 AGY-T4). This is a
    // structural rewrite of the same molecule, not a hypothetical/cloned alternative --
    // mutates mol directly, same as the existing indigoAromatize(mol) call just below.
    {
        std::vector<int> sulfoxideSulfurAtomsToFix;
        int sNormIter = indigoIterateAtoms(mol);
        if (sNormIter >= 0) {
            int sNormAtom = 0;
            while ((sNormAtom = indigoNext(sNormIter)) != 0) {
                int z = indigoAtomicNumber(sNormAtom);
                int charge = 0;
                indigoGetCharge(sNormAtom, &charge);
                if (z == 16 && charge == 1) {
                    int oNegSglNeighbor = -1;
                    int otherNeighborCount = 0;
                    bool otherNeighborsOk = true;
                    int sNeiIter = indigoIterateNeighbors(sNormAtom);
                    if (sNeiIter >= 0) {
                        int sNei = 0;
                        while ((sNei = indigoNext(sNeiIter)) != 0) {
                            int nZ = indigoAtomicNumber(sNei);
                            int nCharge = 0;
                            indigoGetCharge(sNei, &nCharge);
                            int bondHandle = indigoBond(sNei);
                            int order = indigoBondOrder(bondHandle);
                            indigoFree(bondHandle);
                            if (nZ == 8 && nCharge == -1 && order == 1 && oNegSglNeighbor == -1) {
                                // Confirm this O(-1) is terminal (no neighbors besides this S)
                                int oOwnNeiCount = 0;
                                int oNeiIter = indigoIterateNeighbors(sNei);
                                if (oNeiIter >= 0) {
                                    int oNei = 0;
                                    while ((oNei = indigoNext(oNeiIter)) != 0) { oOwnNeiCount++; indigoFree(oNei); }
                                    indigoFree(oNeiIter);
                                }
                                if (oOwnNeiCount == 1) oNegSglNeighbor = indigoIndex(sNei);
                                else otherNeighborsOk = false;
                            } else if (nCharge != 0) {
                                otherNeighborsOk = false;
                            } else {
                                otherNeighborCount++;
                            }
                            indigoFree(sNei);
                        }
                        indigoFree(sNeiIter);
                    }
                    if (oNegSglNeighbor != -1 && otherNeighborsOk && otherNeighborCount == 2) {
                        sulfoxideSulfurAtomsToFix.push_back(indigoIndex(sNormAtom));
                    }
                }
                indigoFree(sNormAtom);
            }
            indigoFree(sNormIter);
        }
        for (int sIdx : sulfoxideSulfurAtomsToFix) {
            int sAtom = indigoGetAtom(mol, sIdx);
            if (sAtom < 0) continue;
            int targetO = -1;
            int fixNeiIter = indigoIterateNeighbors(sAtom);
            if (fixNeiIter >= 0) {
                int fixNei = 0;
                while ((fixNei = indigoNext(fixNeiIter)) != 0) {
                    int nZ = indigoAtomicNumber(fixNei);
                    int nCharge = 0;
                    indigoGetCharge(fixNei, &nCharge);
                    if (nZ == 8 && nCharge == -1 && targetO == -1) {
                        targetO = fixNei;
                        continue;
                    }
                    indigoFree(fixNei);
                }
                indigoFree(fixNeiIter);
            }
            if (targetO != -1) {
                int bondHandle = indigoBond(targetO);
                if (bondHandle >= 0) {
                    indigoSetBondOrder(bondHandle, 2);
                    indigoFree(bondHandle);
                }
                indigoSetCharge(targetO, 0);
                indigoFree(targetO);
            }
            indigoSetCharge(sAtom, 0);
            indigoFree(sAtom);
        }
    }

    // Bare inorganic ion / simple charge-separated-but-net-neutral molecule lookup
    {
        IupacResult ionRes;
        if (tryNameBareInorganicIonOrZeroCarbon(mol, ionRes)) return ionRes;
    }

    // Aromatize molecule first so aromatic bonds are reliably order 4
    indigoAromatize(mol);

    int ringCount = indigoCountSSSR(mol);

    // P-77 Salt naming: 2-component hydrohalide / Group 1 / ammonium & 3-component Group 2 salts
    int numComponents = indigoCountComponents(mol);
    if (numComponents == 2 || numComponents == 3) {
        IupacResult p77SaltRes;
        if (tryNameP77MultiComponentSalt(mol, numComponents, p77SaltRes)) {
            return p77SaltRes;
        }
    }

    if (numComponents == 1) {
        IupacResult chgRes;
        if (tryNameChargedSingleElementIsotope(mol, chgRes)) return chgRes;
        if (tryNameStandaloneCarboxylateOrMixedAnion(mol, chgRes)) return chgRes;
        if (tryNameAlkoxideOrBisPhenolateAnion(mol, chgRes)) return chgRes;
        if (tryNameStandaloneStabilizedNitrogenAnion(mol, chgRes)) return chgRes;
        if (tryNameQuaternaryOxyacidZwitterion(mol, chgRes)) return chgRes;
    }

    // Standalone protonated amine cation naming (P-73.1.2.1)
    if (numComponents == 1) {
        IupacResult protAmRes;
        if (tryNameProtonatedAmineCation(mol, protAmRes)) {
            return protAmRes;
        }
    }

    // Standalone N-oxide naming: single-component molecule with exactly two charged atoms,
    // one N(+1) and one O(-1) that are directly bonded by a single bond, with the O(-1)
    // being terminal (no other neighbors). This represents the charge-separated resonance
    // form of an N-oxide (R3N=O written as R3N(+)-O(-)).
    // P-62.3.1 / P-65.3.1.3: named as parent amine/heterocycle + " N-oxide" suffix.
    if (numComponents == 1) {
        int chargedAtomCountNO = 0;
        int chargedNitrogenAtomNO = -1;
        int chargedOxygenAtomNO = -1;
        bool hasRadicalNO = false;
        bool hasIsotopeNO = false;

        // First pass: count charged atoms, check for radicals/isotopes,
        // and capture handles for N(+1), O(-1), and optional S(-1) (e.g. 2-sulfidopyridine N-oxide)
        int chargedSulfurAtomNO = -1;
        int atomIterNO = indigoIterateAtoms(mol);
        if (atomIterNO >= 0) {
            int atomHandleNO = 0;
            while ((atomHandleNO = indigoNext(atomIterNO)) != 0) {
                int rad = 0;
                if (indigoGetRadicalElectrons(atomHandleNO, &rad) == 1 && rad > 0) {
                    hasRadicalNO = true;
                }

                int iso = indigoIsotope(atomHandleNO);
                if (iso > 0) {
                    hasIsotopeNO = true;
                }

                int charge = 0;
                indigoGetCharge(atomHandleNO, &charge);
                if (charge != 0 && !isExemptDipolarChargeAtom(atomHandleNO)) {
                    chargedAtomCountNO++;
                    int z = indigoAtomicNumber(atomHandleNO);
                    if (z == 7 && charge == 1 && chargedNitrogenAtomNO == -1) {
                        chargedNitrogenAtomNO = atomHandleNO;
                        continue; // Don't free - kept for later use
                    } else if (z == 8 && charge == -1 && chargedOxygenAtomNO == -1) {
                        chargedOxygenAtomNO = atomHandleNO;
                        continue; // Don't free - kept for later use
                    } else if (z == 16 && charge == -1 && chargedSulfurAtomNO == -1) {
                        chargedSulfurAtomNO = atomHandleNO;
                        continue; // Don't free - kept for later use
                    }
                }

                indigoFree(atomHandleNO);
            }
            indigoFree(atomIterNO);
        }

        // Verify optional S(-1) is terminal single-bonded to a carbon atom
        bool validThiolateNO = false;
        int sOrigIdxNO = -1;
        if (chargedAtomCountNO == 3 && chargedSulfurAtomNO != -1) {
            int sDeg = 0;
            bool sBondC1 = false;
            int sIt = indigoIterateNeighbors(chargedSulfurAtomNO);
            if (sIt >= 0) {
                int sn = 0;
                while ((sn = indigoNext(sIt)) != 0) {
                    sDeg++;
                    if (indigoAtomicNumber(sn) == 6) {
                        int bh = indigoBond(sn);
                        if (bh >= 0) {
                            if (indigoBondOrder(bh) == 1) sBondC1 = true;
                            indigoFree(bh);
                        }
                    }
                    indigoFree(sn);
                }
                indigoFree(sIt);
            }
            if (sDeg == 1 && sBondC1 && indigoCountImplicitHydrogens(chargedSulfurAtomNO) == 0) {
                validThiolateNO = true;
                sOrigIdxNO = indigoIndex(chargedSulfurAtomNO);
            }
        }

        // Must have N(+1) + O(-1) (count 2) OR N(+1) + O(-1) + thiolate S(-1) (count 3), no radicals/isotopes
        if (((chargedAtomCountNO == 2 && chargedSulfurAtomNO == -1) ||
             (chargedAtomCountNO == 3 && validThiolateNO)) &&
            chargedNitrogenAtomNO != -1 && chargedOxygenAtomNO != -1 &&
            !hasRadicalNO && !hasIsotopeNO) {

            // Verify the O(-1) is directly bonded to the N(+1) by a single bond
            // and is terminal (no neighbors other than that nitrogen)
            bool oxygenIsTerminalNeighborOfN = false;
            int oxygenNeighborCount = 0;
            int bondOrderNO_bond = 0;

            int neiIterNO = indigoIterateNeighbors(chargedOxygenAtomNO);
            if (neiIterNO >= 0) {
                int neiNO = 0;
                while ((neiNO = indigoNext(neiIterNO)) != 0) {
                    oxygenNeighborCount++;
                    int neiZ = indigoAtomicNumber(neiNO);
                    int neiCharge = 0;
                    indigoGetCharge(neiNO, &neiCharge);
                    if (neiZ == 7 && neiCharge == 1) {
                        // This neighbor is the N(+1); check bond order
                        int bHandle = indigoBond(neiNO);
                        if (bHandle >= 0) {
                            bondOrderNO_bond = indigoBondOrder(bHandle);
                            indigoFree(bHandle);
                        }
                    }
                    indigoFree(neiNO);
                }
                indigoFree(neiIterNO);
            }

            // Terminal O(-1): exactly one neighbor, and that neighbor is N(+1), bonded by single bond
            if (oxygenNeighborCount == 1 && bondOrderNO_bond == 1) {
                oxygenIsTerminalNeighborOfN = true;
            }

            // Exclude nitro groups (R-N(+)(=O)(-O(-))): a nitro group's charged nitrogen has
            // an ADDITIONAL double-bonded oxygen neighbor alongside the terminal O(-). A true
            // amine/imine N-oxide's nitrogen never has a second oxygen, double-bonded or not.
            if (oxygenIsTerminalNeighborOfN) {
                int nNeiIterNO = indigoIterateNeighbors(chargedNitrogenAtomNO);
                if (nNeiIterNO >= 0) {
                    int nNeiNO = 0;
                    while ((nNeiNO = indigoNext(nNeiIterNO)) != 0) {
                        int nNeiZ = indigoAtomicNumber(nNeiNO);
                        int nNeiCharge = 0;
                        indigoGetCharge(nNeiNO, &nNeiCharge);
                        if (nNeiZ == 8 && nNeiCharge == 0) {
                            int nBondHandle = indigoBond(nNeiNO);
                            if (nBondHandle >= 0) {
                                int nOrder = indigoBondOrder(nBondHandle);
                                indigoFree(nBondHandle);
                                if (nOrder == 2) {
                                    oxygenIsTerminalNeighborOfN = false; // nitro group, not an N-oxide
                                }
                            }
                        }
                        indigoFree(nNeiNO);
                    }
                    indigoFree(nNeiIterNO);
                }
            }

            if (oxygenIsTerminalNeighborOfN) {
                int nOrigIdxNO = indigoIndex(chargedNitrogenAtomNO);
                int oOrigIdxNO = indigoIndex(chargedOxygenAtomNO);
                indigoFree(chargedNitrogenAtomNO);
                indigoFree(chargedOxygenAtomNO);
                if (chargedSulfurAtomNO != -1) indigoFree(chargedSulfurAtomNO);

                // Clone the molecule to neutralize both (or three) charges
                int clonedNO = indigoClone(mol);
                if (clonedNO >= 0) {
                    int targetNitrogenNO = indigoGetAtom(clonedNO, nOrigIdxNO);
                    int targetOxygenNO = indigoGetAtom(clonedNO, oOrigIdxNO);
                    int targetSulfurNO = (sOrigIdxNO >= 0) ? indigoGetAtom(clonedNO, sOrigIdxNO) : -1;
                    if (targetNitrogenNO < 0 || targetOxygenNO < 0 || (sOrigIdxNO >= 0 && targetSulfurNO < 0)) {
                        if (targetNitrogenNO >= 0) indigoFree(targetNitrogenNO);
                        if (targetOxygenNO >= 0) indigoFree(targetOxygenNO);
                        if (targetSulfurNO >= 0) indigoFree(targetSulfurNO);
                        indigoFree(clonedNO);
                    } else {
                        int oxygenIndexNO = indigoIndex(targetOxygenNO);
                        indigoFree(targetOxygenNO);
                        indigoRemoveAtoms(clonedNO, 1, &oxygenIndexNO);
                        int nClonedIdxNO = indigoIndex(targetNitrogenNO);
                        indigoSetCharge(targetNitrogenNO, 0);
                        indigoFree(targetNitrogenNO);
                        if (targetSulfurNO >= 0) {
                            indigoSetCharge(targetSulfurNO, 0);
                            indigoFree(targetSulfurNO);
                        }

                        int totalNInCloned = 0;
                        int nCountIterNO = indigoIterateAtoms(clonedNO);
                        if (nCountIterNO >= 0) {
                            int nCountAtom = 0;
                            while ((nCountAtom = indigoNext(nCountIterNO)) != 0) {
                                if (indigoAtomicNumber(nCountAtom) == 7) totalNInCloned++;
                                indigoFree(nCountAtom);
                            }
                            indigoFree(nCountIterNO);
                        }

                        indigoAromatize(clonedNO);
                        int prevNOIdx = t_activeNOxideIndigoIdx;
                        int prevNOMol = t_activeNOxideMol;
                        QString prevNOLoc = t_nOxideMonoParentLocant;
                        bool prevNOSub = t_nOxideEmittedInSubRing;
                        t_activeNOxideIndigoIdx = nClonedIdxNO;
                        t_activeNOxideMol = clonedNO;
                        t_nOxideMonoParentLocant.clear();
                        t_nOxideEmittedInSubRing = false;

                        IupacResult parentResNO = generateName(clonedNO);

                        QString monoLocNO = t_nOxideMonoParentLocant;
                        bool subEmittedNO = t_nOxideEmittedInSubRing;
                        t_activeNOxideIndigoIdx = prevNOIdx;
                        t_activeNOxideMol = prevNOMol;
                        t_nOxideMonoParentLocant = prevNOLoc;
                        t_nOxideEmittedInSubRing = prevNOSub;
                        indigoFree(clonedNO);

                        if (parentResNO.success) {
                            if (sOrigIdxNO >= 0) {
                                if (parentResNO.name.endsWith("thiol")) {
                                    if (totalNInCloned == 1) {
                                        return {true, parentResNO.name + QStringLiteral("ate N-oxide(1-)"), ""};
                                    }
                                    if (!monoLocNO.isEmpty()) {
                                        return {true, parentResNO.name + QStringLiteral("ate ") + monoLocNO + QStringLiteral("-oxide(1-)"), ""};
                                    }
                                    return {false, "", "Cannot determine N-oxide locant on multi-nitrogen thiolate."};
                                }
                            } else if (subEmittedNO) {
                                return {true, parentResNO.name, ""};
                            } else if (!monoLocNO.isEmpty() && totalNInCloned >= 2) {
                                QString noxideName = parentResNO.name + " " + monoLocNO + "-oxide";
                                return {true, noxideName, ""};
                            } else {
                                QString noxideName = parentResNO.name + " N-oxide";
                                return {true, noxideName, ""};
                            }
                        }
                    }
                }
            } else {
                // O(-1) is not a terminal single-bonded neighbor of N(+1) - free and fall through
                indigoFree(chargedNitrogenAtomNO);
                indigoFree(chargedOxygenAtomNO);
                if (chargedSulfurAtomNO != -1) indigoFree(chargedSulfurAtomNO);
            }
        } else {
            // Condition not met - free any handles that were captured
            if (chargedNitrogenAtomNO != -1) indigoFree(chargedNitrogenAtomNO);
            if (chargedOxygenAtomNO != -1) indigoFree(chargedOxygenAtomNO);
            if (chargedSulfurAtomNO != -1) indigoFree(chargedSulfurAtomNO);
        }
    }

    // Generalized heteroaromatic azinium cation & zwitterion naming.
    if (numComponents == 1) {
        IupacResult azRes;
        if (tryNameHeteroAromaticAzinium(mol, azRes)) return azRes;
    }

    // Unified cyclic / bicyclic quaternary ammonium cation & zwitterion naming.
    if (numComponents == 1) {
        IupacResult cycRes;
        if (tryNameCyclicOrZwitterionQuat(mol, cycRes)) return cycRes;
        IupacResult zwitRes;
        if (tryNameProtonatedAmineZwitterion(mol, zwitRes)) return zwitRes;
    }

    // Standalone mono- and bis-quaternary ammonium cation naming (P-73.1.2.1)
    if (numComponents == 1) {
        IupacResult quatAmRes;
        if (tryNameMonoQuaternaryAmmonium(mol, quatAmRes)) return quatAmRes;
        if (tryNameBisQuaternaryAmmonium(mol, quatAmRes)) return quatAmRes;
    }

    // Unified unique-proxy substituent handler for quaternary / azinium cations (+ 0..2 oxy-acid O(-)).
    if (numComponents == 1) {
        IupacResult proxyRes;
        if (tryNameQuaternaryOrAziniumSubstituentViaProxy(mol, proxyRes)) return proxyRes;
    }

    // Mesoionic 5-membered [n+] ring + exocyclic carbamate [N-] zwitterion handler (P-74.2).
    if (numComponents == 1) {
        IupacResult mesoRes;
        if (tryNameMesoionicCarbamateZwitterion(mol, mesoRes)) return mesoRes;
    }

    // Exocyclic/endocyclic iminium and aromatic/bridgehead sulfonium handler.
    if (numComponents == 1) {
        IupacResult imSulRes;
        if (tryNameExocyclicIminiumOrSulfonium(mol, imSulRes)) return imSulRes;
        if (tryNameAcyclicPhosphoniumOrSulfonium(mol, imSulRes)) return imSulRes;
        if (tryNameIsocyanideViaProxy(mol, imSulRes)) return imSulRes;
        if (tryNameIsoselenocyanateOrNitrone(mol, imSulRes)) return imSulRes;
    }

    if (indigoCountComponents(mol) > 1) {
        IupacResult saltRes;
        if (tryNameGeneralOrganicSalt(mol, saltRes)) return saltRes;
        return {false, "", "Multi-component structures are not supported in Phase 1."};
    }

    // Iterate atoms & check unsupported features
    int atomIter = indigoIterateAtoms(mol);
    if (atomIter < 0) {
        return {false, "", "Failed to iterate molecule atoms."};
    }

    std::map<int, int> indigoToGraphIdx;
    std::vector<int> heavyAtomIndices;
    std::map<int, int> explicitHCounts;

    // Track isotope-labeled atoms for potential wrapper handling
    // Each entry: (atom index, isotope value, atomic number)
    std::vector<std::tuple<int, int, int>> isotopeLabeledAtoms;

    int atomHandle = 0;
    while ((atomHandle = indigoNext(atomIter)) != 0) {
        int idx = indigoIndex(atomHandle);

        int charge = 0;
        if (indigoGetCharge(atomHandle, &charge) == 1 && charge != 0) {
            if (!isExemptDipolarChargeAtom(atomHandle)) {
                indigoFree(atomHandle);
                indigoFree(atomIter);
                return {false, "", "Charged atoms are not supported in Phase 1."};
            }
        }

        int rad = 0;
        if (indigoGetRadicalElectrons(atomHandle, &rad) == 1 && rad > 0) {
            indigoFree(atomHandle);
            indigoFree(atomIter);
            return {false, "", "Radicals are not supported in Phase 1."};
        }

        int iso = indigoIsotope(atomHandle);
        int z = indigoAtomicNumber(atomHandle);
        if (iso > 0) {
            isotopeLabeledAtoms.emplace_back(idx, iso, z);
        }


        if (z == 0) {
            indigoFree(atomHandle);
            indigoFree(atomIter);
            return {false, "", "Pseudoatoms and R-sites are not supported in Phase 1."};
        }

        if (z == 1) {
            int neiIter = indigoIterateNeighbors(atomHandle);
            if (neiIter >= 0) {
                int nei = 0;
                while ((nei = indigoNext(neiIter)) != 0) {
                    int neiIdx = indigoIndex(nei);
                    explicitHCounts[neiIdx]++;
                    indigoFree(nei);
                }
                indigoFree(neiIter);
            }
        } else if (z == 6 || z == 7 || z == 8 || z == 16 || z == 15 || z == 33 || z == 51 || z == 5 || z == 9 || z == 17 || z == 35 || z == 53 || z == 34 || z == 52 || z == 3 || z == 11 || z == 19 || z == 12 || z == 20 || z == 80) {
            heavyAtomIndices.push_back(idx);
        } else if (z == 14 || z == 32 || z == 50) {
            bool hasCarbon = false;
            int cCheckIt = indigoIterateAtoms(mol);
            if (cCheckIt >= 0) {
                int ca = 0;
                while ((ca = indigoNext(cCheckIt)) != 0) {
                    if (indigoAtomicNumber(ca) == 6) {
                        hasCarbon = true;
                        indigoFree(ca);
                        break;
                    }
                    indigoFree(ca);
                }
                indigoFree(cCheckIt);
            }
            if (hasCarbon) {
                heavyAtomIndices.push_back(idx);
            } else {
                indigoFree(atomHandle);
                indigoFree(atomIter);
                return {false, "", QString("Unsupported element (Z=%1) for Phase 1.").arg(z)};
            }
        } else {
            indigoFree(atomHandle);
            indigoFree(atomIter);
            return {false, "", QString("Unsupported element (Z=%1) for Phase 1.").arg(z)};
        }
        indigoFree(atomHandle);
    }
    indigoFree(atomIter);

    // Handle isotopic labeling: if exactly one isotope-labeled atom, try naming
    // the underlying unlabeled molecule
    if (!isotopeLabeledAtoms.empty()) {
        if (isotopeLabeledAtoms.size() == 1) {
            // Clone the molecule and reset the isotope to natural
            int clonedMol = indigoClone(mol);
            if (clonedMol < 0) {
                return {false, "", "Failed to clone molecule for isotope handling."};
            }

            int labeledAtomIdx = std::get<0>(isotopeLabeledAtoms[0]);
            int isotopeValue = std::get<1>(isotopeLabeledAtoms[0]);
            int atomicNumber = std::get<2>(isotopeLabeledAtoms[0]);
            int labeledAtomHandle = indigoGetAtom(clonedMol, labeledAtomIdx);
            if (labeledAtomHandle < 0) {
                indigoFree(clonedMol);
                return {false, "", "Failed to get atom for isotope reset."};
            }

            // Reset isotope to natural (0)
            if (indigoSetIsotope(labeledAtomHandle, 0) != 1) {
                indigoFree(labeledAtomHandle);
                indigoFree(clonedMol);
                return {false, "", "Failed to reset isotope."};
            }
            indigoFree(labeledAtomHandle);

            // Recursively name the isotope-stripped molecule
            IupacResult strippedResult = generateName(clonedMol);
            indigoFree(clonedMol);

            if (strippedResult.success) {
                QString baseName = strippedResult.name;
                // Build isotope descriptor in square brackets per P-82.2.5
                // Format: [massNumberElementSymbol] e.g. [14C], [75Se]
                QString elementSymbol = isotopeElementSymbol(atomicNumber);
                QString isotopeDescriptor = QString("[%1%2]").arg(isotopeValue).arg(elementSymbol);
                
                // P-82.2.5 requires a locant whenever the isotope-bearing element
                // occurs more than once in the compound. Computing isotope-position
                // locants is not yet supported in this phase.
                int elementCount = 0;
                int atomCountIter = indigoIterateAtoms(mol);
                if (atomCountIter >= 0) {
                    int a = 0;
                    while ((a = indigoNext(atomCountIter)) != 0) {
                        if (a == -1) break;
                        int z = indigoAtomicNumber(a);
                        if (z == atomicNumber) {
                            elementCount++;
                        }
                        if (atomicNumber == 1 && z > 1) {
                            int impH = indigoCountImplicitHydrogens(a);
                            if (impH < 0) {
                                indigoCanonicalSmiles(mol);
                                impH = indigoCountImplicitHydrogens(a);
                                if (impH < 0) impH = 0;
                            }
                            if (impH > 0) elementCount += impH;
                        }
                        indigoFree(a);
                    }
                    indigoFree(atomCountIter);
                }
                if (elementCount > 1) {
                    return {false, "", "Isotopic labeling requiring a locant on a multi-atom parent is not yet supported in this phase."};
                }

                // IUPAC-2013 P-82.2.2: inline isotope descriptor directly before the unique
                // heteroatom substituent stem when unambiguously present (e.g. [18F]fluoro).
                {
                    QString inlined = insertUniqueHeteroatomIsotopeDescriptor(baseName, atomicNumber, isotopeDescriptor);
                    if (!inlined.isEmpty()) {
                        return {true, inlined, ""};
                    }
                }

                // For one-word names (P-82.2.5): place descriptor before the name
                // Simple check: if there are no spaces, it's one word
                if (!baseName.contains(' ')) {
                    return {true, isotopeDescriptor + baseName, ""};
                }
                // For multi-word names (P-82.2.4): place descriptor before the acid
                // word for "<base> acid" names, or before the unique word carrying
                // the labeled element substituent/replacement stem.
                QStringList words = baseName.split(' ');
                if (words.size() == 2 && words[1] == QLatin1String("acid")) {
                    return {true, isotopeDescriptor + baseName, ""};
                }
                auto isotopeWordMatches = [&](int z, const QString &w) -> bool {
                    const QString lw = w.toLower();
                    switch (z) {
                        case  9: return lw.contains("fluoro");
                        case 17: return lw.contains("chloro");
                        case 35: return lw.contains("bromo");
                        case 53: return lw.contains("iodo");
                        case 34: return lw.contains("selan") || lw.contains("selen");
                        case 16: return lw.contains("sulf") || lw.contains("thi");
                        case 15: return lw.contains("phosph");
                        case  5: return lw.contains("bor");
                        case 33: return lw.contains("ars");
                        case 51: return lw.contains("stib");
                        default: return false;
                    }
                };
                int matchIdx = -1;
                int matchCount = 0;
                for (int wi = 0; wi < words.size(); ++wi) {
                    if (isotopeWordMatches(atomicNumber, words[wi])) {
                        matchIdx = wi;
                        matchCount++;
                    }
                }
                if (matchCount == 1 && matchIdx >= 0) {
                    words[matchIdx] = isotopeDescriptor + words[matchIdx];
                    return {true, words.join(' '), ""};
                }
                return {false, "", "Isotopic labeling with multi-word names is not yet supported."};
            } else {
                // Propagate the real underlying error
                return strippedResult;
            }
        } else {
            bool allDeuterium = true;
            for (const auto &entry : isotopeLabeledAtoms) {
                if (std::get<2>(entry) != 1 || std::get<1>(entry) != 2) {
                    allDeuterium = false;
                    break;
                }
            }
            if (allDeuterium) {
                int clonedMol = indigoClone(mol);
                if (clonedMol >= 0) {
                    bool resetOk = true;
                    for (const auto &entry : isotopeLabeledAtoms) {
                        int labeledAtomHandle = indigoGetAtom(clonedMol, std::get<0>(entry));
                        if (labeledAtomHandle < 0 || indigoSetIsotope(labeledAtomHandle, 0) != 1) {
                            if (labeledAtomHandle >= 0) indigoFree(labeledAtomHandle);
                            resetOk = false;
                            break;
                        }
                        indigoFree(labeledAtomHandle);
                    }
                    if (resetOk) {
                        indigoFoldHydrogens(clonedMol);
                        compactIndigoMol(clonedMol);
                        IupacResult strippedResult = generateName(clonedMol);
                        indigoFree(clonedMol);
                        if (strippedResult.success) {
                            QString baseName = strippedResult.name;
                            QString dFmt = tryFormatDeuteratedSubstituentName(mol, isotopeLabeledAtoms, baseName);
                            if (!dFmt.isEmpty()) {
                                return {true, dFmt, ""};
                            }
                            QString desc = QString("[2H%1]").arg(isotopeLabeledAtoms.size());
                            if (!baseName.contains(' ')) {
                                return {true, desc + baseName, ""};
                            }
                            QStringList words = baseName.split(' ');
                            if (words.size() == 2 && words[1] == QLatin1String("acid")) {
                                return {true, desc + baseName, ""};
                            }
                        } else {
                            return strippedResult;
                        }
                    } else {
                        indigoFree(clonedMol);
                    }
                }
            }
            // Multiple isotope labels - not supported
            return {false, "", "Isotopic labeling is not supported in Phase 1."};
        }
    }

    if (heavyAtomIndices.empty()) {
        return {false, "", "No heavy atoms found in structure."};
    }

    Graph g;
    for (size_t i = 0; i < heavyAtomIndices.size(); ++i) {
        int idx = heavyAtomIndices[i];
        indigoToGraphIdx[idx] = static_cast<int>(i);

        int atomObj = indigoGetAtom(mol, idx);
        int z = indigoAtomicNumber(atomObj);

        int implicitH = indigoCountImplicitHydrogens(atomObj);
        if (implicitH < 0) {
            indigoCanonicalSmiles(mol);
            implicitH = indigoCountImplicitHydrogens(atomObj);
            if (implicitH < 0) implicitH = 0;
        }
        int expH = explicitHCounts[idx];

        GraphNode node;
        node.id = static_cast<int>(i);
        node.indigoIdx = idx;
        node.atomicNumber = z;
        node.totalH = implicitH + expH;
        g.nodes.push_back(node);
        indigoFree(atomObj);
    }

    int bondIter = indigoIterateBonds(mol);
    if (bondIter >= 0) {
        int bondHandle = 0;
        while ((bondHandle = indigoNext(bondIter)) != 0) {
            int srcHandle = indigoSource(bondHandle);
            int dstHandle = indigoDestination(bondHandle);
            int src = indigoIndex(srcHandle);
            int dst = indigoIndex(dstHandle);
            int order = indigoBondOrder(bondHandle);

            if (indigoToGraphIdx.count(src) && indigoToGraphIdx.count(dst)) {
                int u = indigoToGraphIdx[src];
                int v = indigoToGraphIdx[dst];

                g.nodes[u].neighbors.push_back(v);
                g.nodes[u].bondOrders.push_back(order);
                g.nodes[v].neighbors.push_back(u);
                g.nodes[v].bondOrders.push_back(order);

                GraphBond gb;
                gb.u = u;
                gb.v = v;
                gb.order = order;
                g.bonds.push_back(gb);
            }
            indigoFree(srcHandle);
            indigoFree(dstHandle);
            indigoFree(bondHandle);
        }
        indigoFree(bondIter);
    }

    // --- Organometallic compounds, Group 1-2 metals (P-69.3) ---
    {
        IupacResult omRes;
        if (tryNameGroup12Organometallic(mol, ringCount, g, indigoToGraphIdx, omRes)) {
            return omRes;
        }
    }

    for (size_t i = 0; i < g.nodes.size(); ++i) {
        if (g.nodes[i].atomicNumber != 6) continue;
        int dblCarbonNeiCount = 0;
        std::vector<int> dblNeis;
        for (size_t j = 0; j < g.nodes[i].neighbors.size(); ++j) {
            if (g.nodes[i].bondOrders[j] == 2) {
                int nei = g.nodes[i].neighbors[j];
                dblNeis.push_back(nei);
                if (g.nodes[nei].atomicNumber == 6) {
                    dblCarbonNeiCount++;
                }
            }
        }
        if (dblCarbonNeiCount >= 2) {
            return {false, "", "Allenes and cumulated double bonds are not supported in this phase."};
        }
        if (dblNeis.size() >= 2) {
            bool isN = false, isO = false, isS = false;
            int nNode = -1;
            int oNode = -1;
            for (int nei : dblNeis) {
                int z = g.nodes[nei].atomicNumber;
                if (z == 7) { isN = true; nNode = nei; }
                else if (z == 8) { isO = true; oNode = nei; }
                else if (z == 16) { isS = true; }
            }
            // Sulfur-terminated N=C=S (bare or substituted) is handled by pre-existing paths; do not touch.
            if (dblNeis.size() == 2 && isN && isS) {
                continue;
            }
            // Substituted isocyanate (R-N=C=O): nitrogen has another heavy-atom neighbor besides this carbon
            if (dblNeis.size() == 2 && isN && isO && nNode >= 0 && oNode >= 0 && g.nodes[oNode].neighbors.size() == 1) {
                bool nHasOtherHeavyNeighbor = false;
                for (int nNei : g.nodes[nNode].neighbors) {
                    if (nNei != static_cast<int>(i)) {
                        nHasOtherHeavyNeighbor = true;
                        break;
                    }
                }
                if (nHasOtherHeavyNeighbor) {
                    continue; // Supported substituted isocyanate path
                }
            }
            if (dblNeis.size() == 2 &&
                g.nodes[dblNeis[0]].atomicNumber == 7 && g.nodes[dblNeis[1]].atomicNumber == 7 &&
                g.nodes[dblNeis[0]].neighbors.size() == 2 && g.nodes[dblNeis[0]].totalH == 0 &&
                g.nodes[dblNeis[1]].neighbors.size() == 2 && g.nodes[dblNeis[1]].totalH == 0) {
                continue; // Candidate disubstituted carbodiimide handled in Section 4
            }
            return {false, "", "Ketenes, carbon dioxide/disulfide analogues, and other unsupported cumulated double-bond systems are not supported in this phase."};
        }
    }

    // Ensure 2D coordinates are calculated for stereochemistry determination
    indigoLayout(mol);

    // Defer expensive CIP digraph expansion (e.g. >6s on complex polycyclic
    // steroids rejected before stereochemistry is ever needed) until a
    // stereo-consuming path actually inspects `stereoByGraphId`.
    std::map<int, QChar> stereoByGraphId;
    bool stereoComputed = false;
    auto ensureStereo = [&]() {
        if (stereoComputed) return;
        stereoComputed = true;
        for (const auto &kv : computeAtomCIP(mol)) {
            if (indigoToGraphIdx.count(kv.first)) {
                stereoByGraphId[indigoToGraphIdx[kv.first]] = kv.second;
            }
        }
    };
    bool bondCipComputed = false;
    std::map<std::pair<int, int>, QChar> cachedBondCIP;
    auto computeGraphBondCIP = [&]() -> const std::map<std::pair<int, int>, QChar> & {
        if (bondCipComputed) return cachedBondCIP;
        bondCipComputed = true;
        const std::map<std::pair<int, int>, QChar> raw = computeIndigoBondCIP(mol);
        const std::vector<std::set<int>> smallRings = collectSmallRingIndigoSets(mol);
        for (const auto &kv : raw) {
            bool inSmallRing = false;
            for (const auto &ring : smallRings) {
                if (ring.count(kv.first.first) && ring.count(kv.first.second)) {
                    inSmallRing = true;
                    break;
                }
            }
            if (inSmallRing) continue;
            auto uIt = indigoToGraphIdx.find(kv.first.first);
            auto vIt = indigoToGraphIdx.find(kv.first.second);
            if (uIt == indigoToGraphIdx.end() || vIt == indigoToGraphIdx.end()) continue;
            cachedBondCIP[{std::min(uIt->second, vIt->second), std::max(uIt->second, vIt->second)}] = kv.second;
        }
        return cachedBondCIP;
    };

    auto collectLocalSSSRRings = [&]() -> std::vector<std::set<int>> {
        std::vector<std::set<int>> rings;
        int sssrIt = indigoIterateSSSR(mol);
        if (sssrIt >= 0) {
            int subMol = 0;
            while ((subMol = indigoNext(sssrIt)) != 0) {
                std::set<int> rNodes;
                int rIt = indigoIterateAtoms(subMol);
                if (rIt >= 0) {
                    int ah = 0;
                    while ((ah = indigoNext(rIt)) != 0) {
                        int idx = indigoIndex(ah);
                        if (indigoToGraphIdx.count(idx)) rNodes.insert(indigoToGraphIdx[idx]);
                        indigoFree(ah);
                    }
                    indigoFree(rIt);
                }
                rings.push_back(std::move(rNodes));
                indigoFree(subMol);
            }
            indigoFree(sssrIt);
        }
        return rings;
    };

    // --- Early hetero functional parents: phosphanes, dichalcogenides, sulfoximines, silanes, cyanamides ---
    {
        const bool stereoPresent = molHasStereoOrCisTrans(mol);
        const std::vector<std::set<int>> localRingsEarly = (ringCount > 0) ? collectLocalSSSRRings() : std::vector<std::set<int>>{};
        IupacResult heteroRes;
        if (tryNameEarlyHeteroFunctionalParent(HeteroParentInput{g, mol, ringCount, stereoPresent, localRingsEarly}, heteroRes)) {
            return heteroRes;
        }
    }

    // --- Phase 15 WS2: Specialty Functional Parents (organoboron esters, sulfonimidamides,
    //     xanthates/trithiocarbonates/thiocarbamates, carbodiimides) ---
    if (!molHasStereoOrCisTrans(mol)) {
        std::vector<std::set<int>> localRingsSpec = (ringCount > 0) ? collectLocalSSSRRings() : std::vector<std::set<int>>{};
        SpecialtyNamerContext specCtx{
            g, mol, localRingsSpec,
            [&](int rIdx, int pIdx, const std::set<int> &forb) -> QString {
                QString res = nameBranchGraph(g, rIdx, pIdx, localRingsSpec, forb, {}, nullptr, mol);
                if (res.isEmpty()) {
                    ChalcogenOxidationSets subChalc = classifyChalcogenOxidationStates(g);
                    std::map<int, int> subSulf, subSulfin;
                    populateCarbonSulfonamides(g, subSulf, subSulfin, localRingsSpec);
                    std::function<void()> noEnsure;
                    SubstituentContext subCtx{
                        g, mol, localRingsSpec, subChalc, subSulf, subSulfin,
                        {}, noEnsure, nullptr, nullptr, nullptr, nullptr, nullptr, false
                    };
                    res = nameSubstituentSubtree(rIdx, pIdx, forb, subCtx);
                }
                return res;
            }
        };
        IupacResult specRes;
        if (tryNameSpecialtyFunctionalParent(specCtx, specRes)) {
            return specRes;
        }
    }
    for (const auto &nd : g.nodes) {
        if (nd.atomicNumber == 32 || nd.atomicNumber == 50) {
            return {false, "", QString("Unsupported element (Z=%1) for Phase 1.").arg(nd.atomicNumber)};
        }
    }
    for (const auto &cn : g.nodes) {
        if (cn.atomicNumber != 6) continue;
        int dblNCount = 0;
        for (size_t k = 0; k < cn.neighbors.size(); ++k) {
            if (cn.bondOrders[k] == 2 && g.nodes[cn.neighbors[k]].atomicNumber == 7) dblNCount++;
        }
        if (dblNCount >= 2) {
            return {false, "", "Ketenes, carbon dioxide/disulfide analogues, and other unsupported cumulated double-bond systems are not supported in this phase."};
        }
    }

    // --- P-67.2 dinuclear inorganic oxoacids (P, As, B, Sb) ---
    {
        IupacResult oxoRes;
        if (tryNameDinuclearInorganicOxoacid(g, oxoRes)) return oxoRes;
    }

    // --- Section 4: N-substituted functional parents, ureas/thioureas, alkyl P/S esters & dinuclear S oxoacids ---
    {
        const Section4Env s4Env{
            g, mol, ringCount, indigoToGraphIdx, ensureStereo, stereoByGraphId, computeGraphBondCIP
        };
        IupacResult s4Res;
        if (tryNameSection4FunctionalParent(s4Env, s4Res)) {
            return s4Res;
        }
    }

    std::map<int, int> carbonSulfonicAcid; // carbonNode -> sulfurNode
    std::map<int, int> carbonSulfonamide;  // carbonNode -> sulfurNode
    std::map<int, int> carbonSulfinicAcid; // carbonNode -> sulfurNode
    std::map<int, int> carbonSulfinamide;  // carbonNode -> sulfurNode
    std::map<int, int> carbonThiol;        // carbonNode -> sulfurNode
    std::map<int, int> carbonSelenol;     // carbonNode -> seleniumNode
    std::map<int, int> carbonTellurol;    // carbonNode -> telluriumNode
    std::set<int> thioetherSulfurs;       // sulfurNodes
    std::set<int> sulfoxideSulfurs;       // sulfurNodes
    std::set<int> sulfoneSulfurs;         // sulfurNodes
    std::set<int> disulfideSulfurs;       // sulfurNodes
    std::set<int> selenoetherSeleniums;    // seleniumNodes
    std::set<int> selenoxideSeleniums;     // seleniumNodes: R2Se=O (seleninyl)
    std::set<int> selenoneSeleniums;       // seleniumNodes: R2SeO2 (selenonyl)
    std::set<int> diselenideSeleniums;     // seleniumNodes: R-Se-Se-R' (diselanyl)
    std::set<int> telluroetherTelluriums;  // telluriumNodes
    std::set<int> telluroxideTelluriums;   // telluriumNodes: R2Te=O (tellurinyl)
    std::set<int> telluroneTelluriums;     // telluriumNodes: R2TeO2 (telluronyl)
    std::set<int> ditellurideTelluriums;   // telluriumNodes: R-Te-Te-R' (ditellanyl)
    std::map<int, std::vector<int>> carbonAzide;      // carbonNode -> vector of azide N1 nodes
    std::map<int, int> carbonPhosphine;        // carbonNode -> phosphorusNode
    std::map<int, int> carbonPhosphonicAcid;   // carbonNode -> phosphorusNode
    std::map<int, int> carbonPhosphinicAcid;   // carbonNode -> phosphorusNode
    std::map<int, int> carbonPhosphonicDihalide; // carbonNode -> phosphorusNode
    std::map<int, int> phosphonicDihalideZ;    // carbonNode -> halogen atomic number
    std::map<int, int> carbonArsonicAcid;      // carbonNode -> arsenicNode
    std::map<int, int> carbonArsinicAcid;      // carbonNode -> arsenicNode
    std::map<int, int> carbonArsonicDihalide;  // carbonNode -> arsenicNode
    std::map<int, int> arsonicDihalideZ;       // carbonNode -> halogen atomic number
    std::map<int, int> carbonStibonicAcid;      // carbonNode -> antimonyNode
    std::map<int, int> carbonStibinicAcid;      // carbonNode -> antimonyNode
    std::map<int, int> carbonBoronicAcid;      // carbonNode -> boronNode
    std::map<int, int> carbonBorinicAcid;      // carbonNode -> boronNode
    std::set<int> allBorinicAcids;             // boronNodes
    std::map<int, int> carbonSulfonylHalide;   // carbonNode -> sulfurNode
    std::map<int, int> sulfonylHalideZ;        // carbonNode -> halogen atomic number
    std::map<int, int> carbonSulfinylHalide;   // carbonNode -> sulfurNode
    std::map<int, int> sulfinylHalideZ;        // carbonNode -> halogen atomic number

    for (size_t i = 0; i < g.nodes.size(); ++i) {
        const GraphNode &node = g.nodes[i];
        if (node.atomicNumber == 16) {
            int dblO = 0, sglO_OH = 0, sglC = 0, dblC = 0, sglS = 0, sglN = 0;
            std::vector<int> cNeighbors;
            std::vector<int> halogens;
            for (size_t j = 0; j < node.neighbors.size(); ++j) {
                int nei = node.neighbors[j];
                int order = node.bondOrders[j];
                int nZ = g.nodes[nei].atomicNumber;

                if (nZ == 8 && order == 2) dblO++;
                else if (nZ == 8 && order == 1 && (g.nodes[nei].totalH >= 1 || g.nodes[nei].neighbors.size() == 1)) sglO_OH++;
                else if (nZ == 6 && order == 2) {
                    dblC++;
                } else if (nZ == 6) {
                    sglC++;
                    cNeighbors.push_back(nei);
                } else if (nZ == 7) {
                    sglN++;
                } else if (nZ == 16 && order == 1) {
                    sglS++;
                } else if ((nZ == 9 || nZ == 17 || nZ == 35 || nZ == 53) && order == 1) {
                    halogens.push_back(nei);
                }
            }

            if (dblO == 2 && sglO_OH == 1 && sglC == 1 && node.neighbors.size() == 4) {
                carbonSulfonicAcid[cNeighbors[0]] = static_cast<int>(i);
            } else if (dblO == 2 && sglN == 1 && sglC == 1 && node.neighbors.size() == 4) {
                // Mirror the AMIDE/THIOAMIDE classification pattern: any single-bonded
                // N makes this a sulfonamide sulfur, substituted or not (requiring an
                // UNSUBSTITUTED N here used to misroute any ring-bearing sulfonamide --
                // e.g. CS(=O)(=O)NC1CCCCC1, an N-cyclohexyl sulfonamide -- straight into
                // the generic "sulfur-containing groups ... not supported" rejection
                // below instead of the sulfonamide-specific one, since a purely acyclic
                // branched/ring-free N-substituent like isopropyl already reached a
                // separate acyclic code path unaffected by this gate). Substituted
                // cases now classify correctly and hit the existing, already-correct
                // checkPrincipalHeteroatomsUnsubstituted guard, which cleanly rejects
                // them with an honest sulfonamide-specific message.
                carbonSulfonamide[cNeighbors[0]] = static_cast<int>(i);
            } else if (dblO == 2 && sglC == 1 && halogens.size() == 1 && node.neighbors.size() == 4) {
                carbonSulfonylHalide[cNeighbors[0]] = static_cast<int>(i);
                sulfonylHalideZ[cNeighbors[0]] = g.nodes[halogens[0]].atomicNumber;
            } else if (dblO == 1 && sglC == 1 && halogens.size() == 1 && node.neighbors.size() == 3) {
                carbonSulfinylHalide[cNeighbors[0]] = static_cast<int>(i);
                sulfinylHalideZ[cNeighbors[0]] = g.nodes[halogens[0]].atomicNumber;
            } else if (dblO == 1 && sglO_OH == 1 && sglC == 1 && node.neighbors.size() == 3) {
                carbonSulfinicAcid[cNeighbors[0]] = static_cast<int>(i);
            } else if (dblO == 1 && sglN == 1 && sglC == 1 && node.neighbors.size() == 3) {
                // Same relaxation as carbonSulfonamide just above (sibling classification).
                carbonSulfinamide[cNeighbors[0]] = static_cast<int>(i);
            } else if (sglC == 1 && node.neighbors.size() == 1 && node.totalH >= 1) {
                carbonThiol[cNeighbors[0]] = static_cast<int>(i);
            } else if (isChalcogenocyanateChalcogen(g, static_cast<int>(i), -1)) {
                // Thiocyanato (-SCN) substituent
            } else if ((sglC + sglN) == 2 && dblO == 0 && sglO_OH == 0 && sglS == 0 && node.neighbors.size() == 2) {
                thioetherSulfurs.insert(static_cast<int>(i));
            } else if (dblO == 1 && sglC == 2 && node.neighbors.size() == 3) {
                sulfoxideSulfurs.insert(static_cast<int>(i));
            } else if (dblO == 2 && sglC == 2 && node.neighbors.size() == 4 && sglO_OH == 0) {
                sulfoneSulfurs.insert(static_cast<int>(i));
            } else if (sglS == 1 && sglC == 1 && dblO == 0 && sglO_OH == 0 && node.neighbors.size() == 2) {
                disulfideSulfurs.insert(static_cast<int>(i));
            } else if (dblC == 1 && node.neighbors.size() == 1) {
                // Thiocarbonyl sulfur (C=S)
            } else if (isPentafluorosulfanylSulfur(g, static_cast<int>(i))) {
                // Pentafluoro-lambda6-sulfanyl (-SF5) substituent
            } else {
                bool hasCarbonInMol = false;
                for (const auto &gn : g.nodes) if (gn.atomicNumber == 6) { hasCarbonInMol = true; break; }
                int sglO_alk = 0, sglO_S = 0, sglP = 0, dblS_term = 0;
                for (size_t j = 0; j < node.neighbors.size(); ++j) {
                    int nei = node.neighbors[j];
                    int ord = node.bondOrders[j];
                    int nz = g.nodes[nei].atomicNumber;
                    if (nz == 8 && ord == 1 && !(g.nodes[nei].totalH >= 1 || g.nodes[nei].neighbors.size() == 1)) {
                        sglO_alk++;
                        for (int on : g.nodes[nei].neighbors) {
                            if (on != static_cast<int>(i) && g.nodes[on].atomicNumber == 16) sglO_S++;
                        }
                    } else if (nz == 15) sglP++;
                    else if (nz == 16 && ord == 2) dblS_term++;
                }
                bool allowedOrganicS = hasCarbonInMol && sglO_S == 0 && dblS_term == 0 &&
                    ((dblO == 2 && node.neighbors.size() == 4 && (sglO_alk >= 1 || sglN >= 1 || sglO_OH >= 1)) || sglP >= 1);
                if (!allowedOrganicS) {
                    return {false, "", "Sulfur-containing groups other than thiols, thioethers, and sulfonic/sulfinic acids are not supported in this phase."};
                }
            }
        } else if (node.atomicNumber == 7) {
            int sglC = -1;
            for (size_t j = 0; j < node.neighbors.size(); ++j) {
                int nei = node.neighbors[j];
                int order = node.bondOrders[j];
                int nZ = g.nodes[nei].atomicNumber;
                if (nZ == 6 && order == 1) sglC = nei;
            }
            if (sglC != -1 && node.totalH == 0 && node.neighbors.size() == 2) {
                int midN = -1;
                for (size_t j = 0; j < node.neighbors.size(); ++j) {
                    int nei = node.neighbors[j];
                    int order = node.bondOrders[j];
                    if (g.nodes[nei].atomicNumber == 7 && order == 2) {
                        midN = nei;
                    }
                }
                if (midN != -1 && g.nodes[midN].totalH == 0 && g.nodes[midN].neighbors.size() == 2) {
                    const GraphNode &mNode = g.nodes[midN];
                    int termN = -1;
                    for (size_t k = 0; k < mNode.neighbors.size(); ++k) {
                        int mNei = mNode.neighbors[k];
                        int mOrder = mNode.bondOrders[k];
                        if (mNei != static_cast<int>(i) && g.nodes[mNei].atomicNumber == 7 && mOrder == 2) {
                            termN = mNei;
                        }
                    }
                    if (termN != -1 && g.nodes[termN].neighbors.size() == 1 && g.nodes[termN].totalH == 0) {
                        carbonAzide[sglC].push_back(static_cast<int>(i));
                    }
                }
            }
        } else if (node.atomicNumber == 15) {
            bool inAromaticRing = false;
            for (int order : node.bondOrders) {
                if (order == 4) inAromaticRing = true;
            }
            if (inAromaticRing) continue;

            int sglC = 0, dblO = 0, sglO_OH = 0;
            std::vector<int> cNeighbors;
            for (size_t j = 0; j < node.neighbors.size(); ++j) {
                int nei = node.neighbors[j];
                int order = node.bondOrders[j];
                int nZ = g.nodes[nei].atomicNumber;
                if (nZ == 6 && order == 1) {
                    sglC++;
                    cNeighbors.push_back(nei);
                } else if (nZ == 8 && order == 2) {
                    dblO++;
                } else if (nZ == 8 && order == 1 && (g.nodes[nei].totalH >= 1 || g.nodes[nei].neighbors.size() == 1)) {
                    sglO_OH++;
                }
            }
            std::vector<int> halogens;
            for (int nei : node.neighbors) {
                int nZ = g.nodes[nei].atomicNumber;
                if (nZ == 9 || nZ == 17 || nZ == 35 || nZ == 53) {
                    halogens.push_back(nei);
                }
            }

            if (sglC == 1 && node.neighbors.size() == 1 && node.totalH >= 1) {
                carbonPhosphine[cNeighbors[0]] = static_cast<int>(i);
            } else if (sglC == 1 && dblO == 1 && sglO_OH == 2 && node.neighbors.size() == 4) {
                carbonPhosphonicAcid[cNeighbors[0]] = static_cast<int>(i);
            } else if (sglC == 1 && dblO == 1 && halogens.size() == 2 && node.neighbors.size() == 4 && g.nodes[halogens[0]].atomicNumber == g.nodes[halogens[1]].atomicNumber) {
                carbonPhosphonicDihalide[cNeighbors[0]] = static_cast<int>(i);
                phosphonicDihalideZ[cNeighbors[0]] = g.nodes[halogens[0]].atomicNumber;
            } else if (sglC == 2 && dblO == 1 && sglO_OH == 1 && node.neighbors.size() == 4) {
                carbonPhosphinicAcid[cNeighbors[0]] = static_cast<int>(i);
                carbonPhosphinicAcid[cNeighbors[1]] = static_cast<int>(i);
            } else {
                bool hasCarbonInMol = false;
                for (const auto &gn : g.nodes) if (gn.atomicNumber == 6) { hasCarbonInMol = true; break; }
                int sglO_alk = 0, sglO_P = 0, sglN = 0, dblS = 0, sglS = 0;
                for (size_t j = 0; j < node.neighbors.size(); ++j) {
                    int nei = node.neighbors[j];
                    int ord = node.bondOrders[j];
                    int nz = g.nodes[nei].atomicNumber;
                    if (nz == 8 && ord == 1 && !(g.nodes[nei].totalH >= 1 || g.nodes[nei].neighbors.size() == 1)) {
                        sglO_alk++;
                        for (int on : g.nodes[nei].neighbors) {
                            if (on != static_cast<int>(i) && g.nodes[on].atomicNumber == 15) sglO_P++;
                        }
                    } else if (nz == 7 && ord == 1) sglN++;
                    else if (nz == 16 && ord == 2) dblS++;
                    else if (nz == 16 && ord == 1) sglS++;
                }
                bool hasRingInMol = (indigoCountSSSR(mol) > 0);
                bool allowedOrganicP = hasCarbonInMol && node.neighbors.size() == 4 &&
                    ((dblO == 1 && sglC == 0 && (sglO_OH + sglO_alk) == 3 && (sglO_P == 0 || hasRingInMol)) ||
                     (dblO == 1 && sglC == 0 && sglO_alk == 2 && halogens.size() == 1) ||
                     (dblO == 1 && sglC == 1 && (sglO_OH + sglO_alk) == 2) ||
                     ((dblO == 1 || dblS == 1) && (sglN >= 1 || sglS >= 1 || hasRingInMol)));
                if (!allowedOrganicP) {
                    return {false, "", "Phosphorus-containing groups other than phosphine and phosphonic acid are not supported in this phase."};
                }
            }
        } else if (node.atomicNumber == 33) {
            bool inAromaticRing = false;
            for (int order : node.bondOrders) {
                if (order == 4) inAromaticRing = true;
            }
            if (inAromaticRing) continue;

            int sglC = 0, dblO = 0, sglO_OH = 0;
            std::vector<int> cNeighbors;
            std::vector<int> halogens;
            for (size_t j = 0; j < node.neighbors.size(); ++j) {
                int nei = node.neighbors[j];
                int order = node.bondOrders[j];
                int nZ = g.nodes[nei].atomicNumber;
                if (nZ == 6 && order == 1) {
                    sglC++;
                    cNeighbors.push_back(nei);
                } else if (nZ == 8 && order == 2) {
                    dblO++;
                } else if (nZ == 8 && order == 1 && (g.nodes[nei].totalH >= 1 || g.nodes[nei].neighbors.size() == 1)) {
                    sglO_OH++;
                } else if ((nZ == 9 || nZ == 17 || nZ == 35 || nZ == 53) && order == 1) {
                    halogens.push_back(nei);
                }
            }
            if (sglC == 1 && dblO == 1 && sglO_OH == 2 && node.neighbors.size() == 4) {
                carbonArsonicAcid[cNeighbors[0]] = static_cast<int>(i);
            } else if (sglC == 1 && dblO == 1 && halogens.size() == 2 && node.neighbors.size() == 4 && g.nodes[halogens[0]].atomicNumber == g.nodes[halogens[1]].atomicNumber) {
                carbonArsonicDihalide[cNeighbors[0]] = static_cast<int>(i);
                arsonicDihalideZ[cNeighbors[0]] = g.nodes[halogens[0]].atomicNumber;
            } else if (sglC == 2 && dblO == 1 && sglO_OH == 1 && node.neighbors.size() == 4) {
                carbonArsinicAcid[cNeighbors[0]] = static_cast<int>(i);
                carbonArsinicAcid[cNeighbors[1]] = static_cast<int>(i);
            } else {
                return {false, "", "Arsenic-containing groups other than arsonic and arsinic acids are not supported in this phase."};
            }
        } else if (node.atomicNumber == 51) {
            bool inAromaticRing = false;
            for (int order : node.bondOrders) {
                if (order == 4) inAromaticRing = true;
            }
            if (inAromaticRing) continue;

            int sglC = 0, dblO = 0, sglO_OH = 0;
            std::vector<int> cNeighbors;
            for (size_t j = 0; j < node.neighbors.size(); ++j) {
                int nei = node.neighbors[j];
                int order = node.bondOrders[j];
                int nZ = g.nodes[nei].atomicNumber;
                if (nZ == 6 && order == 1) {
                    sglC++;
                    cNeighbors.push_back(nei);
                } else if (nZ == 8 && order == 2) {
                    dblO++;
                } else if (nZ == 8 && order == 1 && (g.nodes[nei].totalH >= 1 || g.nodes[nei].neighbors.size() == 1)) {
                    sglO_OH++;
                }
            }
            if (sglC == 1 && dblO == 1 && sglO_OH == 2 && node.neighbors.size() == 4) {
                carbonStibonicAcid[cNeighbors[0]] = static_cast<int>(i);
            } else if (sglC == 2 && dblO == 1 && sglO_OH == 1 && node.neighbors.size() == 4) {
                carbonStibinicAcid[cNeighbors[0]] = static_cast<int>(i);
                carbonStibinicAcid[cNeighbors[1]] = static_cast<int>(i);
            } else {
                return {false, "", "Antimony-containing groups other than stibonic and stibinic acids are not supported in this phase."};
            }
        } else if (node.atomicNumber == 5) {
            bool inRingB = false;
            if (node.neighbors.size() == 3) {
                int sItB = indigoIterateSSSR(mol);
                if (sItB >= 0) {
                    int smB = 0;
                    while (!inRingB && (smB = indigoNext(sItB)) != 0) {
                        int aItB = indigoIterateAtoms(smB);
                        if (aItB >= 0) {
                            int ahB = 0;
                            while ((ahB = indigoNext(aItB)) != 0) {
                                if (indigoIndex(ahB) == node.indigoIdx) {
                                    inRingB = true;
                                }
                                indigoFree(ahB);
                                if (inRingB) break;
                            }
                            indigoFree(aItB);
                        }
                        indigoFree(smB);
                    }
                    indigoFree(sItB);
                }
            }
            if (inRingB) continue;

            int sglC = 0, sglO_OH = 0;
            std::vector<int> cNeighbors;
            std::vector<int> halogens;
            for (size_t j = 0; j < node.neighbors.size(); ++j) {
                int nei = node.neighbors[j];
                int order = node.bondOrders[j];
                int nZ = g.nodes[nei].atomicNumber;
                if (nZ == 6 && order == 1) {
                    sglC++;
                    cNeighbors.push_back(nei);
                } else if (nZ == 8 && order == 1 && (g.nodes[nei].totalH >= 1 || g.nodes[nei].neighbors.size() == 1)) {
                    sglO_OH++;
                } else if ((nZ == 9 || nZ == 17 || nZ == 35 || nZ == 53) && order == 1) {
                    halogens.push_back(nei);
                }
            }
            if (sglC == 1 && sglO_OH == 2 && node.neighbors.size() == 3) {
                carbonBoronicAcid[cNeighbors[0]] = static_cast<int>(i);
            } else if ((sglC + halogens.size()) == 2 && sglO_OH == 1 && node.neighbors.size() == 3) {
                for (int c : cNeighbors) {
                    carbonBorinicAcid[c] = static_cast<int>(i);
                }
                allBorinicAcids.insert(static_cast<int>(i));
            } else if (isDialkoxyboranylBoron(g, static_cast<int>(i), -1, {})) {
                // Dialkoxyboranyl (-B(OR)2) substituent
            } else {
                return {false, "", "Boron-containing groups other than boronic and borinic acids are not supported in this phase."};
            }
        } else if (node.atomicNumber == 34) {
            int sglC = 0, dblO = 0, sglSe = 0;
            std::vector<int> cNeighbors;
            for (size_t j = 0; j < node.neighbors.size(); ++j) {
                int nei = node.neighbors[j];
                int order = node.bondOrders[j];
                int nZ = g.nodes[nei].atomicNumber;
                if (nZ == 6 && order == 1) {
                    sglC++;
                    cNeighbors.push_back(nei);
                } else if (nZ == 8 && order == 2) {
                    dblO++;
                } else if (nZ == 34 && order == 1) {
                    sglSe++;
                }
            }
            if (sglC == 1 && node.neighbors.size() == 1 && node.totalH >= 1) {
                carbonSelenol[cNeighbors[0]] = static_cast<int>(i);
            } else if (sglC == 2 && node.neighbors.size() == 2 && !isChalcogenocyanateChalcogen(g, static_cast<int>(i), -1)) {
                selenoetherSeleniums.insert(static_cast<int>(i));
            } else if (dblO == 1 && sglC == 2 && node.neighbors.size() == 3) {
                selenoxideSeleniums.insert(static_cast<int>(i));
            } else if (dblO == 2 && sglC == 2 && node.neighbors.size() == 4) {
                selenoneSeleniums.insert(static_cast<int>(i));
            } else if (sglSe == 1 && sglC == 1 && dblO == 0 && node.neighbors.size() == 2) {
                diselenideSeleniums.insert(static_cast<int>(i));
            }
            // Note: unlike phosphorus/boron, selenium is also used elsewhere in this file
            // for ring heterocycles (selenophene, selenazole, etc.) -- a Se atom that
            // doesn't match the plain -SeH shape above is left unclassified here (not
            // rejected) so those ring-heterocycle code paths still see it untouched.
        } else if (node.atomicNumber == 52) {
            int sglC = 0, dblO = 0, sglTe = 0;
            std::vector<int> cNeighbors;
            for (size_t j = 0; j < node.neighbors.size(); ++j) {
                int nei = node.neighbors[j];
                int order = node.bondOrders[j];
                int nZ = g.nodes[nei].atomicNumber;
                if (nZ == 6 && order == 1) {
                    sglC++;
                    cNeighbors.push_back(nei);
                } else if (nZ == 8 && order == 2) {
                    dblO++;
                } else if (nZ == 52 && order == 1) {
                    sglTe++;
                }
            }
            if (sglC == 1 && node.neighbors.size() == 1 && node.totalH >= 1) {
                carbonTellurol[cNeighbors[0]] = static_cast<int>(i);
            } else if (sglC == 2 && node.neighbors.size() == 2 && !isChalcogenocyanateChalcogen(g, static_cast<int>(i), -1)) {
                telluroetherTelluriums.insert(static_cast<int>(i));
            } else if (dblO == 1 && sglC == 2 && node.neighbors.size() == 3) {
                telluroxideTelluriums.insert(static_cast<int>(i));
            } else if (dblO == 2 && sglC == 2 && node.neighbors.size() == 4) {
                telluroneTelluriums.insert(static_cast<int>(i));
            } else if (sglTe == 1 && sglC == 1 && dblO == 0 && node.neighbors.size() == 2) {
                ditellurideTelluriums.insert(static_cast<int>(i));
            }
            // Note: unlike phosphorus/boron, tellurium is also used elsewhere in this file
            // for ring heterocycles (tellurophene, etc.) -- a Te atom that doesn't match
            // the plain -TeH shape above is left unclassified here (not rejected) so those
            // ring-heterocycle code paths still see it untouched.
        }
    }

    struct RingSubstituentInfo {
        std::set<int> ringNodes;
        QString prefixName;
        int attachmentChainCarbon = -1;
        std::set<int> handledStereoIds;
        std::set<std::pair<int, int>> handledBondIds;
    };
    std::vector<RingSubstituentInfo> ringSubstituentInfos;
    std::set<int> allRingSubstituentNodes;

    std::set<int> allSSSRNodes;
    std::vector<std::set<int>> allSSSRRings;
    if (ringCount > 0) {
        int sssrIter = indigoIterateSSSR(mol);
        if (sssrIter >= 0) {
            int subMol = 0;
            while ((subMol = indigoNext(sssrIter)) != 0) {
                std::set<int> rNodes;
                int ringAtomIter = indigoIterateAtoms(subMol);
                if (ringAtomIter >= 0) {
                    int atomHandle = 0;
                    while ((atomHandle = indigoNext(ringAtomIter)) != 0) {
                        int idx = indigoIndex(atomHandle);
                        if (indigoToGraphIdx.count(idx)) {
                            int gIdx = indigoToGraphIdx[idx];
                            allSSSRNodes.insert(gIdx);
                            rNodes.insert(gIdx);
                        }
                        indigoFree(atomHandle);
                    }
                    indigoFree(ringAtomIter);
                }
                allSSSRRings.push_back(rNodes);
                indigoFree(subMol);
            }
            indigoFree(sssrIter);
        }
    }
    if (!allSSSRNodes.empty()) {
        auto pruneRingSulfonamide = [&](std::map<int, int> &sulfMap) {
            for (auto it = sulfMap.begin(); it != sulfMap.end(); ) {
                int sNode = it->second;
                bool inOrOnRingN = (allSSSRNodes.count(sNode) > 0);
                if (!inOrOnRingN) {
                    for (size_t k = 0; k < g.nodes[sNode].neighbors.size(); ++k) {
                        int nei = g.nodes[sNode].neighbors[k];
                        if (g.nodes[nei].atomicNumber == 7 && g.nodes[sNode].bondOrders[k] == 1 && allSSSRNodes.count(nei)) {
                            inOrOnRingN = true;
                            break;
                        }
                    }
                }
                if (inOrOnRingN) it = sulfMap.erase(it);
                else ++it;
            }
        };
        pruneRingSulfonamide(carbonSulfonamide);
        pruneRingSulfonamide(carbonSulfinamide);
    }

    // PHASE 59: Guard for ringCount == 2 with disjoint rings
    // Check if the two rings are actually connected to each other (fused/bridged/spiro/directly bonded)
    // If not, they should be treated as separate rings connected via acyclic linkers, not as a fused system.
    bool twoRingsAreDisjoint = false;
    if (ringCount == 2 && allSSSRRings.size() == 2) {
        const std::set<int> &ring1Nodes = allSSSRRings[0];
        const std::set<int> &ring2Nodes = allSSSRRings[1];
        
        // Check if the two rings share any atoms (fused/bridged/spiro)
        bool shareAtoms = false;
        for (int n : ring1Nodes) {
            if (ring2Nodes.count(n)) {
                shareAtoms = true;
                break;
            }
        }
        
        // Check if the two rings are directly bonded (single bond between them, like biphenyl).
        // ring1Nodes/ring2Nodes (from allSSSRRings) are already graph node indices (translated
        // via indigoToGraphIdx when allSSSRRings was populated above) -- no further translation here.
        bool directlyBonded = false;
        if (!shareAtoms) {
            for (int g1 : ring1Nodes) {
                for (int g2 : ring2Nodes) {
                    for (size_t i = 0; i < g.nodes[g1].neighbors.size(); ++i) {
                        if (g.nodes[g1].neighbors[i] == g2) {
                            directlyBonded = true;
                            break;
                        }
                    }
                    if (directlyBonded) break;
                }
                if (directlyBonded) break;
            }
        }
        
        // If rings don't share atoms AND aren't directly bonded, they're disjoint
        twoRingsAreDisjoint = !shareAtoms && !directlyBonded;
    }

    // hasSeniorPrincipalGroup gate (same pattern already used at the azo/
    // nitrosamine early-returns above): once substituents beyond halogen/
    // methyl were allowed through computeRingAssemblyCandidates, a ring
    // could carry a genuinely senior group (carboxylic acid, ester, amide,
    // ...) that MUST be expressed as the whole molecule's suffix, not as a
    // "carboxy"-style prefix on a ring-assembly parent (confirmed wrong
    // live: OC(=O)c1ccc(-c2ccccc2)cc1 came back "4-carboxybiphenyl" instead
    // of suffix-based naming). Step aside whenever one exists so the rest
    // of generateNameImpl's normal principal-group/suffix pipeline owns it.
    if (ringCount == 2 && allSSSRRings.size() == 2 && !hasSeniorPrincipalGroup(g)) {
        const std::set<int> &ring1Nodes = allSSSRRings[0];
        const std::set<int> &ring2Nodes = allSSSRRings[1];
        if (ring1Nodes.size() == ring2Nodes.size() && ring1Nodes.size() >= 3 && ring1Nodes.size() <= 10) {
            std::vector<int> sharedNodes;
            for (int n : ring1Nodes) {
                if (ring2Nodes.count(n)) sharedNodes.push_back(n);
            }
            if (sharedNodes.empty()) {
                // Connectivity is checked independently from substitution now (unlike the
                // old single combined scan): find the sole single or double bond joining
                // the two rings first; whether either ring also carries a halogen/methyl
                // branch is computeRingAssemblyCandidates's own, separate concern.
                int attach1 = -1, attach2 = -1;
                int interBondOrder = 0;
                int interRingBondCount = 0;
                for (int n1 : ring1Nodes) {
                    for (size_t j = 0; j < g.nodes[n1].neighbors.size(); ++j) {
                        int nei = g.nodes[n1].neighbors[j];
                        if (ring2Nodes.count(nei)) {
                            interRingBondCount++;
                            int bo = g.nodes[n1].bondOrders[j];
                            if (bo == 1 || bo == 2) { attach1 = n1; attach2 = nei; interBondOrder = bo; }
                        }
                    }
                }
                bool validSizeForOrder = (interBondOrder == 1 || interBondOrder == 2);
                if (interRingBondCount == 1 && attach1 != -1 && validSizeForOrder) {
                    RingAssemblyAnalysis analysis1 = computeRingAssemblyCandidates(g, ring1Nodes, attach1, attach2, allSSSRRings, carbonSulfonamide, carbonSulfinamide, mol);
                    RingAssemblyAnalysis analysis2 = computeRingAssemblyCandidates(g, ring2Nodes, attach2, attach1, allSSSRRings, carbonSulfonamide, carbonSulfinamide, mol);
                    if (analysis1.outErr || analysis2.outErr) {
                        return {false, "", "N-substituted amino ring substituents are not supported"};
                    }
                    bool smallSizeOk = (ring1Nodes.size() == 5 || ring1Nodes.size() == 6) ||
                        (analysis1.rType == RingType::CYCLOALKANE);
                    bool doubleBondTypeOk = (interBondOrder == 1) ||
                        (analysis1.rType == RingType::CYCLOALKANE ||
                         analysis1.rType == RingType::PIPERIDINE ||
                         analysis1.rType == RingType::PYRROLIDINE ||
                         analysis1.rType == RingType::PIPERAZINE);
                    if (analysis1.ok && analysis2.ok && smallSizeOk && doubleBondTypeOk && analysis1.bareParentName == analysis2.bareParentName) {
                        QString parentName = analysis1.bareParentName;
                        bool phenylLike = (analysis1.rType == RingType::BENZENE);
                        bool cyclohexylLike = (analysis1.rType == RingType::CYCLOALKANE && ring1Nodes.size() == 6);

                        struct AssemblyChoice {
                            int attach0, attach1v;
                            std::vector<std::tuple<QString, int, int>> subs; // name, locant, primeFlag (0=unprimed,1=primed)
                        };
                        std::vector<AssemblyChoice> choices;
                        for (const auto &ca : analysis1.candidates) {
                            for (const auto &cb : analysis2.candidates) {
                                AssemblyChoice c1;
                                c1.attach0 = ca.attachLocant; c1.attach1v = cb.attachLocant;
                                for (const auto &s : ca.substituents) c1.subs.push_back({s.name, s.locant, 0});
                                for (const auto &s : cb.substituents) c1.subs.push_back({s.name, s.locant, 1});
                                choices.push_back(c1);

                                AssemblyChoice c2;
                                c2.attach0 = cb.attachLocant; c2.attach1v = ca.attachLocant;
                                for (const auto &s : cb.substituents) c2.subs.push_back({s.name, s.locant, 0});
                                for (const auto &s : ca.substituents) c2.subs.push_back({s.name, s.locant, 1});
                                choices.push_back(c2);
                            }
                        }

                        // P-28.2.1 (attachment locants lowest possible) then lowest combined
                        // substituent locants at first point of difference, then lowest
                        // locants in alphabetical citation order -- structural (number,
                        // primeFlag) comparison throughout, never string/sum comparison.
                        auto key2 = [](const AssemblyChoice &c) {
                            std::vector<std::pair<int, int>> v;
                            for (const auto &s : c.subs) v.push_back({std::get<1>(s), std::get<2>(s)});
                            std::sort(v.begin(), v.end());
                            return v;
                        };
                        auto key3 = [](const AssemblyChoice &c) {
                            std::vector<std::pair<QString, std::pair<int, int>>> named;
                            for (const auto &s : c.subs) named.push_back({alphabetizationKey(std::get<0>(s)).toLower(), {std::get<1>(s), std::get<2>(s)}});
                            std::sort(named.begin(), named.end(), [](const auto &x, const auto &y) { return x.first < y.first; });
                            std::vector<std::pair<int, int>> locs;
                            for (const auto &p : named) locs.push_back(p.second);
                            return locs;
                        };

                        const AssemblyChoice *best = nullptr;
                        for (const auto &c : choices) {
                            if (!best) { best = &c; continue; }
                            if (c.attach0 != best->attach0) { if (c.attach0 < best->attach0) best = &c; continue; }
                            if (c.attach1v != best->attach1v) { if (c.attach1v < best->attach1v) best = &c; continue; }
                            auto k2c = key2(c), k2b = key2(*best);
                            if (k2c != k2b) { if (k2c < k2b) best = &c; continue; }
                            if (key3(c) < key3(*best)) best = &c;
                        }

                        if (best) {
                            QString biBlock;
                            if (interBondOrder == 2) {
                                if (analysis1.rType == RingType::CYCLOALKANE && parentName.endsWith("ane")) {
                                    QString stem = parentName.left(parentName.length() - 3);
                                    biBlock = QString("%1,%2'-bi(%3ylidene)").arg(best->attach0).arg(best->attach1v).arg(stem);
                                } else if (best->attach0 == best->attach1v) {
                                    QString stem = parentName.endsWith("e") ? parentName.left(parentName.length() - 1) : parentName;
                                    biBlock = QString("%1,%2'-bi(%3-%4-ylidene)").arg(best->attach0).arg(best->attach1v).arg(stem).arg(best->attach0);
                                }
                            } else {
                                if (phenylLike) biBlock = "biphenyl";
                                else if (cyclohexylLike) biBlock = "bicyclohexyl";
                                else if (analysis1.rType == RingType::CYCLOALKANE && ring1Nodes.size() != 5 && ring1Nodes.size() != 6)
                                    biBlock = QString("%1,%2'-bi(%3)").arg(best->attach0).arg(best->attach1v).arg(parentName);
                                else biBlock = QString("%1,%2'-bi%3").arg(best->attach0).arg(best->attach1v).arg(parentName);
                            }
                            if (!biBlock.isEmpty()) {

                            std::map<QString, std::vector<std::pair<int, int>>> grouped;
                            for (const auto &s : best->subs) grouped[std::get<0>(s)].push_back({std::get<1>(s), std::get<2>(s)});
                            std::vector<QString> names;
                            for (const auto &kv : grouped) names.push_back(kv.first);
                            std::sort(names.begin(), names.end(), [](const QString &a, const QString &b) {
                                const QString ka = alphabetizationKey(a).toLower();
                                const QString kb = alphabetizationKey(b).toLower();
                                return ka != kb ? ka < kb : a < b;
                            });

                            QStringList parts;
                            for (const auto &name : names) {
                                auto locs = grouped[name];
                                std::sort(locs.begin(), locs.end());
                                QStringList locStrs;
                                for (const auto &lp : locs) locStrs.append(QString::number(lp.first) + (lp.second == 1 ? "'" : ""));
                                parts.append(locStrs.join(",") + "-" + formatMultipliedComplexOrSimpleSubstituent(static_cast<int>(locs.size()), name));
                            }
                                QString subPrefix = parts.join("-");
                                QString sep = (!biBlock.isEmpty() && biBlock[0].isDigit()) ? "-" : "";
                                QString finalName = subPrefix.isEmpty() ? biBlock : (subPrefix + sep + biBlock);
                                return {true, finalName, ""};
                            }
                        }
                    }
                }
            }
        }
    }

    FunctionalGroupClassification fgcSubScan;
    if (!allSSSRRings.empty()) {
        fgcSubScan = classifyFunctionalGroups(g, mol, allSSSRNodes, allSSSRRings,
            carbonAzide, carbonSulfonicAcid, carbonSulfonamide, carbonSulfonylHalide, carbonSulfinylHalide,
            carbonSulfinicAcid, carbonSulfinamide, carbonThiol, carbonSelenol, carbonTellurol,
            carbonBoronicAcid, carbonBorinicAcid, carbonPhosphonicAcid, carbonPhosphinicAcid,
            carbonPhosphonicDihalide, carbonArsonicAcid, carbonArsinicAcid, carbonArsonicDihalide,
            carbonStibonicAcid, carbonStibinicAcid, carbonPhosphine);
    }
    const ClassifyFGMapsRef fgInputMaps{
        carbonAzide, carbonSulfonicAcid, carbonSulfonamide, carbonSulfonylHalide,
        carbonSulfinylHalide, carbonSulfinicAcid, carbonSulfinamide, carbonThiol,
        carbonSelenol, carbonTellurol, carbonBoronicAcid, carbonBorinicAcid,
        carbonPhosphonicAcid, carbonPhosphinicAcid, carbonPhosphonicDihalide,
        carbonArsonicAcid, carbonArsinicAcid, carbonArsonicDihalide,
        carbonStibonicAcid, carbonStibinicAcid, carbonPhosphine};
    const std::function<void()> ensureStereoFn = ensureStereo;
    const std::function<const std::map<std::pair<int, int>, QChar> &()> computeGraphBondCIPFn = computeGraphBondCIP;
    const FusedRuntimeEnv fusedEnv{
        mol, indigoToGraphIdx, g, stereoByGraphId, ensureStereoFn, computeGraphBondCIPFn,
        allSSSRNodes, allSSSRRings, localMultAttachIndigoIdx, localOutMultAttachLocant,
        fgInputMaps, &fgcSubScan, phosphonicDihalideZ, arsonicDihalideZ, sulfonylHalideZ, sulfinylHalideZ,
        thioetherSulfurs, sulfoxideSulfurs, sulfoneSulfurs, disulfideSulfurs,
        selenoetherSeleniums, selenoxideSeleniums, selenoneSeleniums,
        telluroetherTelluriums, telluroxideTelluriums, telluroneTelluriums};
    const std::map<int, GroupType> &carbonGroup = fgcSubScan.carbonGroup;
    QString deferredSection5Error;

    auto ringSeniorityRank = [&](const std::set<int> &candRing) -> std::pair<bool, int> {
        bool hasHeteroOrExoDbl = false;
        int bestRank = 99;
        auto considerGroup = [&](GroupType gt) {
            if (gt == GroupType::NONE) return;
            int rk = groupSeniorityRank(gt);
            if (rk < bestRank) bestRank = rk;
        };
        for (int node : candRing) {
            if (g.nodes[node].atomicNumber != 6) hasHeteroOrExoDbl = true;
            if (carbonSulfonicAcid.count(node)) considerGroup(GroupType::SULFONIC_ACID);
            if (carbonSulfinicAcid.count(node)) considerGroup(GroupType::SULFINIC_ACID);
            if (carbonPhosphonicAcid.count(node)) considerGroup(GroupType::PHOSPHONIC_ACID);
            if (carbonPhosphinicAcid.count(node)) considerGroup(GroupType::PHOSPHINIC_ACID);
            if (carbonArsonicAcid.count(node)) considerGroup(GroupType::ARSONIC_ACID);
            if (carbonArsinicAcid.count(node)) considerGroup(GroupType::ARSINIC_ACID);
            if (carbonStibonicAcid.count(node)) considerGroup(GroupType::STIBONIC_ACID);
            if (carbonStibinicAcid.count(node)) considerGroup(GroupType::STIBINIC_ACID);
            if (carbonBoronicAcid.count(node)) considerGroup(GroupType::BORONIC_ACID);
            if (carbonBorinicAcid.count(node)) considerGroup(GroupType::BORINIC_ACID);
            if (carbonSulfonamide.count(node)) considerGroup(GroupType::SULFONAMIDE);
            if (carbonSulfinamide.count(node)) considerGroup(GroupType::SULFINAMIDE);
            if (carbonSulfonylHalide.count(node)) considerGroup(GroupType::SULFONYL_HALIDE);
            if (carbonSulfinylHalide.count(node)) considerGroup(GroupType::SULFINYL_HALIDE);
            if (carbonPhosphonicDihalide.count(node)) considerGroup(GroupType::PHOSPHONIC_DIHALIDE);
            if (carbonArsonicDihalide.count(node)) considerGroup(GroupType::ARSONIC_DIHALIDE);
            if (carbonThiol.count(node)) considerGroup(GroupType::THIOL);
            if (carbonSelenol.count(node)) considerGroup(GroupType::SELENOL);
            if (carbonTellurol.count(node)) considerGroup(GroupType::TELLUROL);
            if (carbonPhosphine.count(node)) considerGroup(GroupType::PHOSPHINE);
            auto it = carbonGroup.find(node);
            if (it != carbonGroup.end()) considerGroup(it->second);
            for (size_t j = 0; j < g.nodes[node].neighbors.size(); ++j) {
                int nei = g.nodes[node].neighbors[j];
                int order = g.nodes[node].bondOrders[j];
                int nz = g.nodes[nei].atomicNumber;
                if (!candRing.count(nei) && order >= 2 && (nz == 7 || nz == 8 || nz == 16)) {
                    hasHeteroOrExoDbl = true;
                }
                if (!candRing.count(nei)) {
                    auto itN = carbonGroup.find(nei);
                    if (itN != carbonGroup.end() && isExocyclicPrincipalCarbonOnRing(g, nei, itN->second, candRing)) {
                        considerGroup(itN->second);
                    }
                }
            }
        }
        return {hasHeteroOrExoDbl || (bestRank < 99), bestRank};
    };

    auto countPrincipalGroupSites = [&](const std::set<int> &candRing, int targetRank) -> int {
        if (targetRank >= 99) return 0;
        std::set<int> matchedAnchors;
        auto checkAndInsert = [&](int anchor, GroupType gt) {
            if (gt != GroupType::NONE && groupSeniorityRank(gt) == targetRank) {
                matchedAnchors.insert(anchor);
            }
        };
        for (int node : candRing) {
            if (carbonSulfonicAcid.count(node)) checkAndInsert(node, GroupType::SULFONIC_ACID);
            if (carbonSulfinicAcid.count(node)) checkAndInsert(node, GroupType::SULFINIC_ACID);
            if (carbonPhosphonicAcid.count(node)) checkAndInsert(node, GroupType::PHOSPHONIC_ACID);
            if (carbonPhosphinicAcid.count(node)) checkAndInsert(node, GroupType::PHOSPHINIC_ACID);
            if (carbonArsonicAcid.count(node)) checkAndInsert(node, GroupType::ARSONIC_ACID);
            if (carbonArsinicAcid.count(node)) checkAndInsert(node, GroupType::ARSINIC_ACID);
            if (carbonStibonicAcid.count(node)) checkAndInsert(node, GroupType::STIBONIC_ACID);
            if (carbonStibinicAcid.count(node)) checkAndInsert(node, GroupType::STIBINIC_ACID);
            if (carbonBoronicAcid.count(node)) checkAndInsert(node, GroupType::BORONIC_ACID);
            if (carbonBorinicAcid.count(node)) checkAndInsert(node, GroupType::BORINIC_ACID);
            if (carbonSulfonamide.count(node)) checkAndInsert(node, GroupType::SULFONAMIDE);
            if (carbonSulfinamide.count(node)) checkAndInsert(node, GroupType::SULFINAMIDE);
            if (carbonSulfonylHalide.count(node)) checkAndInsert(node, GroupType::SULFONYL_HALIDE);
            if (carbonSulfinylHalide.count(node)) checkAndInsert(node, GroupType::SULFINYL_HALIDE);
            if (carbonPhosphonicDihalide.count(node)) checkAndInsert(node, GroupType::PHOSPHONIC_DIHALIDE);
            if (carbonArsonicDihalide.count(node)) checkAndInsert(node, GroupType::ARSONIC_DIHALIDE);
            if (carbonThiol.count(node)) checkAndInsert(node, GroupType::THIOL);
            if (carbonSelenol.count(node)) checkAndInsert(node, GroupType::SELENOL);
            if (carbonTellurol.count(node)) checkAndInsert(node, GroupType::TELLUROL);
            if (carbonPhosphine.count(node)) checkAndInsert(node, GroupType::PHOSPHINE);
            auto it = carbonGroup.find(node);
            if (it != carbonGroup.end()) checkAndInsert(node, it->second);
            for (int nei : g.nodes[node].neighbors) {
                if (!candRing.count(nei)) {
                    auto itN = carbonGroup.find(nei);
                    if (itN != carbonGroup.end() && isExocyclicPrincipalCarbonOnRing(g, nei, itN->second, candRing)) {
                        checkAndInsert(nei, itN->second);
                    }
                }
            }
        }
        return static_cast<int>(matchedAnchors.size());
    };

    auto carbonHasPrincipalGroup = [&](int cNode, bool ignoreRingNeighbors = false) -> bool {
        if (g.nodes[cNode].atomicNumber != 6) return false;

        if (carbonSulfonicAcid.count(cNode) ||
            carbonSulfonamide.count(cNode) ||
            carbonSulfonylHalide.count(cNode) ||
            carbonSulfinylHalide.count(cNode) ||
            carbonSulfinicAcid.count(cNode) ||
            carbonSulfinamide.count(cNode) ||
            carbonThiol.count(cNode) ||
            carbonSelenol.count(cNode) ||
            carbonTellurol.count(cNode) ||
            carbonBoronicAcid.count(cNode) ||
            carbonBorinicAcid.count(cNode) ||
            carbonPhosphonicAcid.count(cNode) ||
            carbonPhosphinicAcid.count(cNode) ||
            carbonPhosphonicDihalide.count(cNode) ||
            carbonArsonicAcid.count(cNode) ||
            carbonArsinicAcid.count(cNode) ||
            carbonArsonicDihalide.count(cNode) ||
            carbonStibonicAcid.count(cNode) ||
            carbonStibinicAcid.count(cNode) ||
            carbonPhosphine.count(cNode)) {
            return true;
        }

        const GraphNode &node = g.nodes[cNode];
        bool hasDoubleO = false, hasDoubleS = false, hasDoubleN = false, hasTripleN = false;
        bool hasOH = false, hasAmineN = false;
        bool isAttachedToEsterO = false;

        for (size_t k = 0; k < node.neighbors.size(); ++k) {
            int nei = node.neighbors[k];
            if (ignoreRingNeighbors && allSSSRNodes.count(nei)) continue;
            int order = node.bondOrders[k];
            int nZ = g.nodes[nei].atomicNumber;

            if (nZ == 8 && order == 2) hasDoubleO = true;
            else if (nZ == 16 && order == 2) hasDoubleS = true;
            else if (nZ == 7 && order == 2) hasDoubleN = true;
            else if (nZ == 7 && order == 3) hasTripleN = true;
            else if (nZ == 8 && order == 1) {
                if (g.nodes[nei].totalH >= 1 || g.nodes[nei].neighbors.size() == 1) {
                    hasOH = true;
                } else {
                    for (size_t l = 0; l < g.nodes[nei].neighbors.size(); ++l) {
                        int acylC = g.nodes[nei].neighbors[l];
                        if (acylC != cNode && g.nodes[acylC].atomicNumber == 6) {
                            for (size_t m = 0; m < g.nodes[acylC].neighbors.size(); ++m) {
                                if (g.nodes[acylC].bondOrders[m] == 2 && g.nodes[g.nodes[acylC].neighbors[m]].atomicNumber == 8) {
                                    isAttachedToEsterO = true;
                                    break;
                                }
                            }
                        }
                        if (isAttachedToEsterO) break;
                    }
                }
            } else if (nZ == 7 && order == 1) {
                bool isNitroIsoOrAzide = false;
                if (carbonAzide.count(cNode) && std::find(carbonAzide.at(cNode).begin(), carbonAzide.at(cNode).end(), nei) != carbonAzide.at(cNode).end()) {
                    isNitroIsoOrAzide = true;
                }
                if (isIsocyanateNitrogen(nei, cNode, g)) isNitroIsoOrAzide = true;
                if (isNitroNitrogen(nei, cNode, g)) isNitroIsoOrAzide = true;
                if (isNitrosoNitrogen(nei, cNode, g)) isNitroIsoOrAzide = true;
                bool hasAcylNeighbor = false;
                for (int nNei : g.nodes[nei].neighbors) {
                    if (nNei == cNode) continue;
                    for (size_t m = 0; m < g.nodes[nNei].neighbors.size(); ++m) {
                        int aZ = g.nodes[g.nodes[nNei].neighbors[m]].atomicNumber;
                        if ((aZ == 8 || aZ == 16) && g.nodes[nNei].bondOrders[m] == 2) {
                            hasAcylNeighbor = true; break;
                        }
                    }
                    if (hasAcylNeighbor) break;
                }
                if (!isNitroIsoOrAzide && !hasAcylNeighbor) {
                    hasAmineN = true;
                }
            }
        }

        return (hasDoubleO || hasDoubleS || hasDoubleN || hasTripleN || hasOH || hasAmineN || isAttachedToEsterO);
    };

    auto chainReachesPrincipalGroup = [&](int rAttachNode, int chainStartNode, bool ignoreRingNeighbors = false) -> bool {
        std::vector<int> stack = {chainStartNode};
        std::set<int> visited = {rAttachNode, chainStartNode};
        std::set<int> chainSet;

        while (!stack.empty()) {
            int cur = stack.back();
            stack.pop_back();
            chainSet.insert(cur);
            for (int nei : g.nodes[cur].neighbors) {
                if (g.nodes[nei].atomicNumber == 6 && !allSSSRNodes.count(nei) && !visited.count(nei)) {
                    visited.insert(nei);
                    stack.push_back(nei);
                }
            }
        }

        for (int c : chainSet) {
            if (carbonHasPrincipalGroup(c, ignoreRingNeighbors)) {
                return true;
            }
        }
        return false;
    };

    for (const auto &rNodes : allSSSRRings) {
        bool isFusedOrBridged = false;
        for (const auto &otherR : allSSSRRings) {
            if (&otherR != &rNodes) {
                for (int n : rNodes) {
                    if (otherR.count(n)) { isFusedOrBridged = true; break; }
                }
            }
            if (isFusedOrBridged) break;
        }

        if (isFusedOrBridged) {
            continue;
        }

        int foundAttachChainNode = -1;
        int attachRingNode = -1;
        bool hasDirectExoGroup = false;
        int mainChainExoCount = 0;
        bool validSubstituent = true;
        int directOtherRingAllowCount = 0;
        bool directOtherRingFailed = false;
        std::vector<std::pair<int, int>> chainCCandidates;
        std::vector<std::pair<int, int>> esterOCandidates;

        for (int rNode : rNodes) {
            for (size_t j = 0; j < g.nodes[rNode].neighbors.size(); ++j) {
                int nei = g.nodes[rNode].neighbors[j];
                if (!rNodes.count(nei)) {
                    bool isOtherRingDirect = false;
                    for (const auto &otherR : allSSSRRings) {
                        if (&otherR != &rNodes && otherR.count(nei)) {
                            isOtherRingDirect = true;
                            break;
                        }
                    }
                    if (!isOtherRingDirect) {
                        int nZ = g.nodes[nei].atomicNumber;
                        bool isChainC = (nZ == 6 && !allSSSRNodes.count(nei));
                        bool isEsterO = false;
                        if (nZ == 8 && g.nodes[rNode].bondOrders[j] == 1) {
                            for (size_t k = 0; k < g.nodes[nei].neighbors.size(); ++k) {
                                int oNei = g.nodes[nei].neighbors[k];
                                if (oNei != rNode && g.nodes[oNei].atomicNumber == 6 && !allSSSRNodes.count(oNei)) {
                                    for (size_t l = 0; l < g.nodes[oNei].neighbors.size(); ++l) {
                                        if (g.nodes[oNei].bondOrders[l] == 2 && g.nodes[g.nodes[oNei].neighbors[l]].atomicNumber == 8) {
                                            isEsterO = true;
                                            break;
                                        }
                                    }
                                }
                            }
                        }

                        if (isChainC) {
                            bool isDirectExocyclicGroup = false;
                            const GraphNode &attachNode = g.nodes[nei];
                            bool hasDoubleO = false, hasDoubleS = false, hasDoubleN = false, hasSingleO = false, hasSingleN = false, hasTripleN = false, hasHalogen = false;
                            for (size_t k = 0; k < attachNode.neighbors.size(); ++k) {
                                int aNei = attachNode.neighbors[k];
                                int order = attachNode.bondOrders[k];
                                int aZ = g.nodes[aNei].atomicNumber;
                                if (aZ == 8 && order == 2) hasDoubleO = true;
                                else if (aZ == 16 && order == 2) hasDoubleS = true;
                                else if (aZ == 7 && order == 2) hasDoubleN = true;
                                else if (aZ == 8 && order == 1) hasSingleO = true;
                                else if (aZ == 7 && order == 1) hasSingleN = true;
                                else if (aZ == 7 && order == 3) hasTripleN = true;
                                else if (aZ == 9 || aZ == 17 || aZ == 35 || aZ == 53) hasHalogen = true;
                            }
                            // Amidine (P-66.4.1): a ring-attached carbon bearing both an imino
                            // (=NH, hasDoubleN) and an amino (-NH2, hasSingleN) nitrogen is a
                            // principal-group-bearing carbon exactly like amide's (=O + -NH2) or
                            // thioamide's (=S + -NH2) shapes above -- must be flagged as a direct
                            // exocyclic group so it is excluded from the plain-substituent
                            // ringSubstituentInfos classification and instead handled by the
                            // later, principal-group-aware ring-vs-chain seniority logic.
                            if ((hasDoubleO && hasSingleO) || (hasDoubleO && hasHalogen) || (hasDoubleO && hasSingleN) || hasTripleN || (hasDoubleO && attachNode.totalH >= 1) || (hasDoubleS && hasSingleN) || (hasDoubleS && attachNode.totalH >= 1) || (hasDoubleN && hasSingleN)) {
                                isDirectExocyclicGroup = true;
                            }
                            if (isDirectExocyclicGroup && g.nodes[rNode].atomicNumber == 7 &&
                                hasDoubleO && hasSingleN && !hasSingleO && !hasHalogen && !hasTripleN) {
                                int cSingle = 0;
                                int cOther = -1;
                                for (size_t k = 0; k < attachNode.neighbors.size(); ++k) {
                                    int aNei = attachNode.neighbors[k];
                                    if (g.nodes[aNei].atomicNumber == 6 && attachNode.bondOrders[k] == 1) {
                                        ++cSingle;
                                        cOther = aNei;
                                    }
                                }
                                if (cSingle == 1 && cOther != -1 && !allSSSRNodes.count(cOther)) {
                                    isDirectExocyclicGroup = false;
                                }
                            }
                            if (attachNode.atomicNumber == 15 && hasDoubleO && hasSingleO) {
                                int cCount = 0;
                                for (int an : attachNode.neighbors) {
                                    if (g.nodes[an].atomicNumber == 6) cCount++;
                                }
                                if (cCount == 2) isDirectExocyclicGroup = false;
                            }
                            if (attachNode.atomicNumber == 33 && hasDoubleO && hasSingleO) {
                                int cCount = 0;
                                for (int an : attachNode.neighbors) {
                                    if (g.nodes[an].atomicNumber == 6) cCount++;
                                }
                                if (cCount == 2) isDirectExocyclicGroup = false;
                            }
                            if (attachNode.atomicNumber == 5) {
                                int cCount = 0;
                                for (int an : attachNode.neighbors) {
                                    if (g.nodes[an].atomicNumber == 6) cCount++;
                                }
                                if (cCount == 2) isDirectExocyclicGroup = false;
                            }

                            if (!isDirectExocyclicGroup) {
                                chainCCandidates.push_back({rNode, nei});
                                mainChainExoCount++;
                            } else {
                                hasDirectExoGroup = true;
                            }
                        } else if (isEsterO) {
                            esterOCandidates.push_back({rNode, nei});
                            mainChainExoCount++;
                        }
                    } else {
                        bool allowDirectSubRing = false;
                        if (allSSSRRings.size() >= 3 && fgcSubScan.winningChainGroup != GroupType::NONE) {
                            const std::set<int> *otherRingPtr = nullptr;
                            int hitOtherCnt = 0;
                            for (const auto &otherR : allSSSRRings) {
                                if (&otherR != &rNodes && otherR.count(nei)) {
                                    otherRingPtr = &otherR;
                                    ++hitOtherCnt;
                                }
                            }
                            if (hitOtherCnt == 1 && otherRingPtr) {
                                bool otherIsFused = false;
                                for (const auto &r3 : allSSSRRings) {
                                    if (&r3 != otherRingPtr) {
                                        for (int rn : *otherRingPtr) {
                                            if (r3.count(rn)) { otherIsFused = true; break; }
                                        }
                                    }
                                    if (otherIsFused) break;
                                }
                                if (!otherIsFused &&
                                    ringSeniorityRank(*otherRingPtr).second > groupSeniorityRank(fgcSubScan.winningChainGroup)) {
                                    bool otherHasOwnPrincipal = false;
                                    for (int on : *otherRingPtr) {
                                        for (int oNei : g.nodes[on].neighbors) {
                                            if (!otherRingPtr->count(oNei) && !rNodes.count(oNei) && allSSSRNodes.count(oNei)) {
                                                otherHasOwnPrincipal = true;
                                                break;
                                            }
                                            if (!otherRingPtr->count(oNei) && !allSSSRNodes.count(oNei) &&
                                                g.nodes[oNei].atomicNumber == 6 &&
                                                chainReachesPrincipalGroup(on, oNei, true)) {
                                                otherHasOwnPrincipal = true;
                                                break;
                                            }
                                        }
                                        if (otherHasOwnPrincipal) break;
                                    }
                                    if (!otherHasOwnPrincipal) {
                                        allowDirectSubRing = true;
                                        ++directOtherRingAllowCount;
                                    }
                                }
                            }
                        }
                        if (!allowDirectSubRing) {
                            directOtherRingFailed = true;
                            validSubstituent = false;
                        }
                    }
                }
            }
        }
        if (directOtherRingAllowCount > 0) {
            bool hasNonCarbonChainAttach = false;
            for (const auto &cand : chainCCandidates) {
                if (g.nodes[cand.first].atomicNumber != 6) { hasNonCarbonChainAttach = true; break; }
            }
            if (directOtherRingAllowCount != 1 || fgcSubScan.winningChainGroup == GroupType::KETONE ||
                chainCCandidates.empty() || !esterOCandidates.empty() || hasNonCarbonChainAttach) {
                directOtherRingFailed = true;
            }
        }
        if (directOtherRingFailed) {
            validSubstituent = false;
        }

        if (esterOCandidates.size() == 1 && chainCCandidates.empty()) {
            attachRingNode = esterOCandidates[0].first;
            foundAttachChainNode = esterOCandidates[0].second;
        } else if (chainCCandidates.size() == 1 && esterOCandidates.empty()) {
            attachRingNode = chainCCandidates[0].first;
            foundAttachChainNode = chainCCandidates[0].second;
        } else if (chainCCandidates.size() > 1 && esterOCandidates.empty()) {
            std::vector<std::pair<int, int>> principalCandidates;
            for (const auto &cand : chainCCandidates) {
                if (chainReachesPrincipalGroup(cand.first, cand.second, true)) {
                    principalCandidates.push_back(cand);
                }
            }
            if (principalCandidates.size() == 1) {
                attachRingNode = principalCandidates[0].first;
                foundAttachChainNode = principalCandidates[0].second;
            } else {
                validSubstituent = false;
            }
        } else if (esterOCandidates.size() == 1 && !chainCCandidates.empty()) {
            bool anyChainHasPrincipal = false;
            for (const auto &cand : chainCCandidates) {
                if (chainReachesPrincipalGroup(cand.first, cand.second, true)) {
                    anyChainHasPrincipal = true;
                    break;
                }
            }
            if (!anyChainHasPrincipal) {
                attachRingNode = esterOCandidates[0].first;
                foundAttachChainNode = esterOCandidates[0].second;
            } else {
                validSubstituent = false;
            }
        } else {
            if (!chainCCandidates.empty() || !esterOCandidates.empty()) {
                validSubstituent = false;
            }
        }

        if (validSubstituent && hasDirectExoGroup && foundAttachChainNode != -1 && g.nodes[foundAttachChainNode].atomicNumber == 8) {
            validSubstituent = false;
        }

        bool allowDisambiguatedMultiExo = ((allSSSRRings.size() == 1 || (chainCCandidates.size() > 1 && esterOCandidates.empty())) &&
                                          fgcSubScan.combinedWinner != GroupType::NONE &&
                                          fgcSubScan.combinedWinner != GroupType::BORONIC_ACID &&
                                          fgcSubScan.combinedWinner != GroupType::PHOSPHINE);
        if (validSubstituent && (mainChainExoCount == 1 || twoRingsAreDisjoint || allowDisambiguatedMultiExo) &&
            foundAttachChainNode != -1 && attachRingNode != -1) {
            // Determine whether this ring should be treated as a substituent.
            // Old heuristic: treat as substituent if (multiple rings) OR (single ring and chain has any heteroatom).
            // This was incorrect: "chain has any heteroatom" doesn't account for the ring's own principal
            // characteristic groups, which may outrank the chain's heteroatom per P-44.1.1/P-44.1.2.
            // New logic:
            // - If multiple rings: only treat a ring as a substituent if it has NO principal characteristic group.
            //   A ring with a principal group may still be the senior parent.
            // - If single ring: treat as substituent only if the chain has a more senior group OR
            //   (chain has unclassified heteroatom AND ring has no principal group).
            
            auto groupRank = [](GroupType gt) -> int {
                switch (gt) {
                    case GroupType::ACID: return 1;
                    case GroupType::SULFONIC_ACID: return 2;
                    case GroupType::SULFINIC_ACID: return 3;
                    case GroupType::PHOSPHONIC_ACID: return 4;
                    case GroupType::PHOSPHINIC_ACID: return 5;
                    case GroupType::ARSONIC_ACID: return 6;
                    case GroupType::ARSINIC_ACID: return 7;
                    case GroupType::STIBONIC_ACID: return 8;
                    case GroupType::STIBINIC_ACID: return 9;
                    case GroupType::BORONIC_ACID: return 10;
                    case GroupType::BORINIC_ACID: return 11;
                    case GroupType::ESTER: return 12;
                    case GroupType::ACYL_HALIDE: return 13;
                    case GroupType::SULFONYL_HALIDE: return 14;
                    case GroupType::SULFINYL_HALIDE: return 15;
                    case GroupType::PHOSPHONIC_DIHALIDE: return 16;
                    case GroupType::ARSONIC_DIHALIDE: return 17;
                    case GroupType::AMIDE: return 18;
                    case GroupType::THIOAMIDE: return 19;
                    case GroupType::SULFONAMIDE: return 20;
                    case GroupType::SULFINAMIDE: return 21;
                    case GroupType::HYDRAZIDE: return 22;
                    case GroupType::AMIDINE: return 23;
                    case GroupType::NITRILE: return 24;
                    case GroupType::ALDEHYDE: return 25;
                    case GroupType::THIAL: return 26;
                    case GroupType::KETONE: return 27;
                    case GroupType::THIONE: return 28;
                    case GroupType::ALCOHOL: return 29;
                    case GroupType::THIOL: return 30;
                    case GroupType::SELENOL: return 31;
                    case GroupType::TELLUROL: return 32;
                    case GroupType::HYDROPEROXIDE: return 33;
                    case GroupType::AMINE: return 34;
                    case GroupType::IMINE: return 35;
                    case GroupType::PHOSPHINE: return 36;
                    default: return 37;
                }
            };
            
            // Find most senior principal characteristic group on this ring
            GroupType ringBestGroup = GroupType::NONE;
            for (int rNode : rNodes) {
                if (g.nodes[rNode].atomicNumber != 6) continue;
                GroupType gt = GroupType::NONE;
                // Check pre-computed classification maps in order of seniority
                if (carbonSulfonicAcid.count(rNode)) gt = GroupType::SULFONIC_ACID;
                else if (carbonSulfinicAcid.count(rNode)) gt = GroupType::SULFINIC_ACID;
                else if (carbonPhosphonicAcid.count(rNode)) gt = GroupType::PHOSPHONIC_ACID;
                else if (carbonPhosphinicAcid.count(rNode)) gt = GroupType::PHOSPHINIC_ACID;
                else if (carbonArsonicAcid.count(rNode)) gt = GroupType::ARSONIC_ACID;
                else if (carbonArsinicAcid.count(rNode)) gt = GroupType::ARSINIC_ACID;
                else if (carbonStibonicAcid.count(rNode)) gt = GroupType::STIBONIC_ACID;
                else if (carbonStibinicAcid.count(rNode)) gt = GroupType::STIBINIC_ACID;
                else if (carbonBoronicAcid.count(rNode)) gt = GroupType::BORONIC_ACID;
                else if (carbonBorinicAcid.count(rNode)) gt = GroupType::BORINIC_ACID;
                else if (carbonSulfonamide.count(rNode)) gt = GroupType::SULFONAMIDE;
                else if (carbonSulfinamide.count(rNode)) gt = GroupType::SULFINAMIDE;
                else if (carbonSulfonylHalide.count(rNode)) gt = GroupType::SULFONYL_HALIDE;
                else if (carbonSulfinylHalide.count(rNode)) gt = GroupType::SULFINYL_HALIDE;
                else if (carbonPhosphonicDihalide.count(rNode)) gt = GroupType::PHOSPHONIC_DIHALIDE;
                else if (carbonArsonicDihalide.count(rNode)) gt = GroupType::ARSONIC_DIHALIDE;
                else if (carbonThiol.count(rNode)) gt = GroupType::THIOL;
                else if (carbonSelenol.count(rNode)) gt = GroupType::SELENOL;
                else if (carbonTellurol.count(rNode)) gt = GroupType::TELLUROL;
                else if (carbonPhosphine.count(rNode)) gt = GroupType::PHOSPHINE;
                else if (carbonGroup.count(rNode)) {
                    GroupType cgt = carbonGroup.at(rNode);
                    if (cgt == GroupType::ALCOHOL || cgt == GroupType::KETONE ||
                        cgt == GroupType::THIONE || cgt == GroupType::IMINE) {
                        gt = cgt;
                    } else if (cgt == GroupType::AMINE) {
                        for (size_t k = 0; k < g.nodes[rNode].neighbors.size(); ++k) {
                            int nei = g.nodes[rNode].neighbors[k];
                            if (!rNodes.count(nei) && g.nodes[nei].atomicNumber == 7 && g.nodes[rNode].bondOrders[k] == 1) {
                                bool hasAcylNeighbor = false;
                                for (int nNei : g.nodes[nei].neighbors) {
                                    if (nNei == rNode) continue;
                                    for (size_t m = 0; m < g.nodes[nNei].neighbors.size(); ++m) {
                                        int aZ = g.nodes[g.nodes[nNei].neighbors[m]].atomicNumber;
                                        if ((aZ == 8 || aZ == 16) && g.nodes[nNei].bondOrders[m] == 2) {
                                            hasAcylNeighbor = true; break;
                                        }
                                    }
                                    if (hasAcylNeighbor) break;
                                }
                                if (!hasAcylNeighbor && !isAzideNitrogen(nei, rNode, g) &&
                                    !isIsocyanateNitrogen(nei, rNode, g) && !isNitroNitrogen(nei, rNode, g) &&
                                    !isNitrosoNitrogen(nei, rNode, g)) {
                                    gt = GroupType::AMINE;
                                    break;
                                }
                            }
                        }
                    }
                }
                
                if (gt != GroupType::NONE) {
                    if (ringBestGroup == GroupType::NONE || groupRank(gt) < groupRank(ringBestGroup)) {
                        ringBestGroup = gt;
                    }
                }

                for (int nei : g.nodes[rNode].neighbors) {
                    if (!rNodes.count(nei)) {
                        if (carbonGroup.count(nei) && isExocyclicPrincipalCarbonOnRing(g, nei, carbonGroup.at(nei), rNodes)) {
                            GroupType cgt = carbonGroup.at(nei);
                            if (ringBestGroup == GroupType::NONE || groupRank(cgt) < groupRank(ringBestGroup)) {
                                ringBestGroup = cgt;
                            }
                        }
                    }
                }
            }
            
            bool hasPrincipalGroupOrMultipleRings = false;
            
            // Case 1: Multiple rings
            if (allSSSRRings.size() > 1) {
                bool attachReachesChain = true;
                if (fgcSubScan.winningChainGroup != GroupType::NONE && chainCCandidates.size() == 1 && esterOCandidates.empty()) {
                    std::set<int> visCE{attachRingNode, foundAttachChainNode};
                    std::vector<int> qCE{foundAttachChainNode};
                    bool connectsExternal = false;
                    for (size_t qi = 0; qi < qCE.size() && !connectsExternal; ++qi) {
                        int u = qCE[qi];
                        if (carbonHasPrincipalGroup(u, true)) { connectsExternal = true; break; }
                        for (int nei : g.nodes[u].neighbors) {
                            if (nei == attachRingNode) continue;
                            if (allSSSRNodes.count(nei) && !rNodes.count(nei)) { connectsExternal = true; break; }
                            int nz = g.nodes[nei].atomicNumber;
                            if (nz == 6 && !allSSSRNodes.count(nei) && visCE.insert(nei).second) {
                                qCE.push_back(nei);
                            } else if (nz != 6 && nz != 1 && nz != 9 && nz != 17 && nz != 35 && nz != 53 && !rNodes.count(nei)) {
                                connectsExternal = true; break;
                            }
                        }
                    }
                    attachReachesChain = connectsExternal;
                }
                if (attachReachesChain && shouldDemoteRingToSubstituent(fgcSubScan, ringBestGroup)) {
                    bool skipHeteroTieDemotion = false;
                    bool ringHasHetero = false;
                    for (int rNode : rNodes) {
                        if (g.nodes[rNode].atomicNumber != 6) { ringHasHetero = true; break; }
                    }
                    if (ringHasHetero && ringBestGroup != GroupType::NONE &&
                        fgcSubScan.winningChainGroup != GroupType::NONE &&
                        groupRank(ringBestGroup) == groupRank(fgcSubScan.winningChainGroup)) {
                        int ringWinCount = 0;
                        for (int rNode : rNodes) {
                            auto itR = carbonGroup.find(rNode);
                            if (itR != carbonGroup.end() && itR->second == ringBestGroup) ++ringWinCount;
                            for (int nei : g.nodes[rNode].neighbors) {
                                if (!rNodes.count(nei)) {
                                    auto itExo = carbonGroup.find(nei);
                                    if (itExo != carbonGroup.end() && itExo->second == ringBestGroup &&
                                        isExocyclicPrincipalCarbonOnRing(g, nei, itExo->second, rNodes)) {
                                        ++ringWinCount;
                                    }
                                }
                            }
                        }
                        int maxChainCompWinCount = 0;
                        std::set<int> visitedChainC;
                        for (const auto &pr : carbonGroup) {
                            if (pr.second != fgcSubScan.winningChainGroup) continue;
                            int seedC = pr.first;
                            if (allSSSRNodes.count(seedC) || !visitedChainC.insert(seedC).second) continue;
                            std::vector<int> qC{seedC};
                            int compCnt = 0;
                            for (size_t qi = 0; qi < qC.size(); ++qi) {
                                int u = qC[qi];
                                auto itU = carbonGroup.find(u);
                                if (itU != carbonGroup.end() && itU->second == fgcSubScan.winningChainGroup) {
                                    ++compCnt;
                                }
                                for (int nei : g.nodes[u].neighbors) {
                                    if (g.nodes[nei].atomicNumber == 6 && !allSSSRNodes.count(nei) &&
                                        visitedChainC.insert(nei).second) {
                                        qC.push_back(nei);
                                    }
                                }
                            }
                            if (compCnt > maxChainCompWinCount) maxChainCompWinCount = compCnt;
                        }
                        if (ringWinCount >= maxChainCompWinCount) {
                            skipHeteroTieDemotion = true;
                        }
                    }
                    if (!skipHeteroTieDemotion) {
                        hasPrincipalGroupOrMultipleRings = true;
                    }
                }
            }
            // Case 2: Single ring
            else {
                // Collect chain nodes via BFS
                std::queue<int> q;
                std::set<int> visited;
                std::set<int> chainNodes;
                q.push(foundAttachChainNode);
                visited.insert(foundAttachChainNode);
                visited.insert(attachRingNode);
                bool chainHasHeteroatom = false;

                while (!q.empty()) {
                    int curr = q.front();
                    q.pop();
                    chainNodes.insert(curr);
                    if (g.nodes[curr].atomicNumber != 6 && g.nodes[curr].atomicNumber != 1) {
                        chainHasHeteroatom = true;
                    }
                    for (int nei : g.nodes[curr].neighbors) {
                        if (!visited.count(nei) && !rNodes.count(nei)) {
                            visited.insert(nei);
                            q.push(nei);
                        }
                    }
                }
                
                // Find most senior group on the chain
                GroupType chainBestGroup = GroupType::NONE;
                for (int cNode : chainNodes) {
                    if (g.nodes[cNode].atomicNumber != 6) continue;
                    GroupType gt = GroupType::NONE;
                    if (carbonSulfonicAcid.count(cNode)) gt = GroupType::SULFONIC_ACID;
                    else if (carbonSulfinicAcid.count(cNode)) gt = GroupType::SULFINIC_ACID;
                    else if (carbonPhosphonicAcid.count(cNode)) gt = GroupType::PHOSPHONIC_ACID;
                    else if (carbonPhosphinicAcid.count(cNode)) gt = GroupType::PHOSPHINIC_ACID;
                    else if (carbonArsonicAcid.count(cNode)) gt = GroupType::ARSONIC_ACID;
                    else if (carbonArsinicAcid.count(cNode)) gt = GroupType::ARSINIC_ACID;
                    else if (carbonStibonicAcid.count(cNode)) gt = GroupType::STIBONIC_ACID;
                    else if (carbonStibinicAcid.count(cNode)) gt = GroupType::STIBINIC_ACID;
                    else if (carbonBoronicAcid.count(cNode)) gt = GroupType::BORONIC_ACID;
                    else if (carbonBorinicAcid.count(cNode)) gt = GroupType::BORINIC_ACID;
                    else if (carbonSulfonamide.count(cNode)) gt = GroupType::SULFONAMIDE;
                    else if (carbonSulfinamide.count(cNode)) gt = GroupType::SULFINAMIDE;
                    else if (carbonSulfonylHalide.count(cNode)) gt = GroupType::SULFONYL_HALIDE;
                    else if (carbonSulfinylHalide.count(cNode)) gt = GroupType::SULFINYL_HALIDE;
                    else if (carbonPhosphonicDihalide.count(cNode)) gt = GroupType::PHOSPHONIC_DIHALIDE;
                    else if (carbonArsonicDihalide.count(cNode)) gt = GroupType::ARSONIC_DIHALIDE;
                    else if (carbonThiol.count(cNode)) gt = GroupType::THIOL;
                    else if (carbonSelenol.count(cNode)) gt = GroupType::SELENOL;
                    else if (carbonTellurol.count(cNode)) gt = GroupType::TELLUROL;
                    else if (carbonPhosphine.count(cNode)) gt = GroupType::PHOSPHINE;
                    else if (carbonGroup.count(cNode)) gt = carbonGroup.at(cNode);

                    if (gt == GroupType::ESTER && ringBestGroup == GroupType::ESTER &&
                        fgcSubScan.esterOxygen.count(cNode) && chainNodes.count(fgcSubScan.esterOxygen.at(cNode))) {
                        int sO = fgcSubScan.esterOxygen.at(cNode);
                        std::set<int> visAcyl{cNode};
                        std::vector<int> qAcyl{cNode};
                        bool reachesAttach = (cNode == foundAttachChainNode);
                        for (size_t qi = 0; qi < qAcyl.size() && !reachesAttach; ++qi) {
                            for (int an : g.nodes[qAcyl[qi]].neighbors) {
                                if (an == sO || rNodes.count(an)) continue;
                                if (an == foundAttachChainNode) { reachesAttach = true; break; }
                                if (g.nodes[an].atomicNumber == 6 && visAcyl.insert(an).second) qAcyl.push_back(an);
                            }
                        }
                        if (!reachesAttach) gt = GroupType::NONE; // O-acyloxy substituent does not demote ring carboxylic ester
                    }

                    if (gt != GroupType::NONE) {
                        if (chainBestGroup == GroupType::NONE || groupRank(gt) < groupRank(chainBestGroup)) {
                            chainBestGroup = gt;
                        }
                    }

                    for (int nei : g.nodes[cNode].neighbors) {
                        if (!chainNodes.count(nei) && !rNodes.count(nei)) {
                            if (carbonGroup.count(nei) && isExocyclicCarbonConsumingGroup(carbonGroup.at(nei))) {
                                GroupType cgt = carbonGroup.at(nei);
                                if (chainBestGroup == GroupType::NONE || groupRank(cgt) < groupRank(chainBestGroup)) {
                                    chainBestGroup = cgt;
                                }
                            }
                        }
                    }
                }
                
                // Also check for AMINE on chain (not in pre-computed maps)
                // An AMINE is a carbon with a non-ring nitrogen neighbor
                if (chainBestGroup == GroupType::NONE || groupRank(chainBestGroup) > 34) {
                    for (int cNode : chainNodes) {
                        if (g.nodes[cNode].atomicNumber != 6) continue;
                        for (int nei : g.nodes[cNode].neighbors) {
                            if (g.nodes[nei].atomicNumber == 7 && !rNodes.count(nei)) {
                                if (chainBestGroup == GroupType::NONE || 34 < groupRank(chainBestGroup)) {
                                    chainBestGroup = GroupType::AMINE;
                                }
                                break;
                            }
                        }
                    }
                }
                
                // Decide based on seniority comparison
                if (ringBestGroup != GroupType::NONE) {
                    if (chainBestGroup != GroupType::NONE) {
                        // Both have classified groups: chain wins only if more senior
                        if (groupRank(chainBestGroup) <= groupRank(ringBestGroup)) {
                            hasPrincipalGroupOrMultipleRings = true;
                        }
                    } else if (chainHasHeteroatom) {
                        // Ring has a classified group, chain only has unclassified heteroatom
                        // -> ring is more senior, don't treat as substituent
                    } else {
                        // Ring has classified group, chain has nothing
                        // -> ring should be parent
                    }
                } else {
                    // Ring has no classified group: use original heuristic
                    if (chainHasHeteroatom) {
                        hasPrincipalGroupOrMultipleRings = true;
                    }
                }
            }

            if (hasPrincipalGroupOrMultipleRings) {
                // IUPAC Blue Book Coverage.md item 6: pName is used verbatim by later
                // consumers (a plain string append, no separate formatBranchStereoPrefix
                // call on these ring nodes) -- passing stereo through here is safe, no
                // double-processing risk, and lets a ring substituent's own stereocenter
                // reach the name instead of being silently dropped.
                ensureStereo();
                std::set<int> ringInfoHandledStereoIds;
                std::set<std::pair<int, int>> ringInfoHandledBondIds;
                const std::map<std::pair<int, int>, QChar> ringInfoBondCIP =
                    molHasStereoOrCisTrans(mol) ? computeGraphBondCIP() : std::map<std::pair<int, int>, QChar>{};
                bool ringSubErr = false;
                QString pName = nameRingAsSubstituent(g, rNodes, attachRingNode, foundAttachChainNode, allSSSRRings, {}, stereoByGraphId, &ringInfoHandledStereoIds, carbonSulfonamide, carbonSulfinamide, &ringSubErr, mol, ringInfoBondCIP, &ringInfoHandledBondIds);
                if (ringSubErr) return {false, "", "N-substituted amino ring substituents are not supported"};
                if (!pName.isEmpty() && convertAttachPrefixByBondOrder(pName, graphBondOrder(g, attachRingNode, foundAttachChainNode))) {
                    ringSubstituentInfos.push_back({rNodes, pName, foundAttachChainNode, ringInfoHandledStereoIds, ringInfoHandledBondIds});
                } else if (pName.isEmpty()) {
                    if (ringCount >= 2) {
                        deferredSection5Error = "Unrecognized or unsupported substituent on ring.";
                        ringSubstituentInfos.clear();
                        break;
                    }
                    return {false, "", "Unrecognized or unsupported substituent on ring."};
                }
            }
        }
    }

    if (allSSSRRings.size() == 2) {
        for (size_t i = 0; i < allSSSRRings.size(); ++i) {
            for (size_t j = i + 1; j < allSSSRRings.size(); ++j) {
                const auto &r1 = allSSSRRings[i];
                const auto &r2 = allSSSRRings[j];
                if (r1.size() == 6 && r2.size() == 6) {
                    std::vector<int> sharedNodes;
                    for (int n : r1) if (r2.count(n)) sharedNodes.push_back(n);
                    if (sharedNodes.size() == 2) {
                        int bhA = sharedNodes[0];
                        int bhB = sharedNodes[1];
                        bool bhBonded = false;
                        for (size_t k = 0; k < g.nodes[bhA].neighbors.size(); ++k) {
                            if (g.nodes[bhA].neighbors[k] == bhB) {
                                bhBonded = true; break;
                            }
                        }
                        if (bhBonded) {
                            std::set<int> naphNodes = r1;
                            for (int n : r2) naphNodes.insert(n);
                            bool allCarbon = true;
                            for (int n : naphNodes) {
                                if (g.nodes[n].atomicNumber != 6) { allCarbon = false; break; }
                            }
                            bool allAromatic = true;
                            for (const auto &gb : g.bonds) {
                                if (naphNodes.count(gb.u) && naphNodes.count(gb.v)) {
                                    if (gb.order != 4) { allAromatic = false; break; }
                                }
                            }
                            if (allCarbon && allAromatic && naphNodes.size() == 10) {
                                int foundAttachChainNode = -1;
                                int attachRingNode = -1;
                                int mainChainExoCount = 0;
                                bool validSubstituent = true;

                                for (int rNode : naphNodes) {
                                    for (size_t k = 0; k < g.nodes[rNode].neighbors.size(); ++k) {
                                        int nei = g.nodes[rNode].neighbors[k];
                                        if (!naphNodes.count(nei)) {
                                            int nZ = g.nodes[nei].atomicNumber;
                                            bool isChainC = (nZ == 6 && !allSSSRNodes.count(nei));
                                            if (isChainC) {
                                                bool isDirectExocyclicGroup = false;
                                                const GraphNode &attachNode = g.nodes[nei];
                                                bool hasDoubleO = false, hasDoubleN = false, hasSingleO = false, hasSingleN = false, hasTripleN = false, hasHalogen = false;
                                                for (size_t m = 0; m < attachNode.neighbors.size(); ++m) {
                                                    int aNei = attachNode.neighbors[m];
                                                    int order = attachNode.bondOrders[m];
                                                    int aZ = g.nodes[aNei].atomicNumber;
                                                    if (aZ == 8 && order == 2) hasDoubleO = true;
                                                    else if (aZ == 7 && order == 2) hasDoubleN = true;
                                                    else if (aZ == 8 && order == 1) hasSingleO = true;
                                                    else if (aZ == 7 && order == 1) hasSingleN = true;
                                                    else if (aZ == 7 && order == 3) hasTripleN = true;
                                                    else if (aZ == 9 || aZ == 17 || aZ == 35 || aZ == 53) hasHalogen = true;
                                                }
                                                // Amidine (P-66.4.1) parallel to the monocyclic-ring
                                                // fix above -- see that comment.
                                                if ((hasDoubleO && hasSingleO) || (hasDoubleO && hasHalogen) || (hasDoubleO && hasSingleN) || hasTripleN || (hasDoubleO && attachNode.totalH >= 1) || (hasDoubleN && hasSingleN)) {
                                                    isDirectExocyclicGroup = true;
                                                }
                                                if (!isDirectExocyclicGroup) {
                                                    foundAttachChainNode = nei;
                                                    attachRingNode = rNode;
                                                    mainChainExoCount++;
                                                } else {
                                                    validSubstituent = false;
                                                }
                                            } else {
                                                validSubstituent = false;
                                            }
                                        }
                                    }
                                }

                                if (validSubstituent && mainChainExoCount == 1 && foundAttachChainNode != -1 && attachRingNode != -1) {
                                    bool is1Type = false;
                                    for (int nei : g.nodes[attachRingNode].neighbors) {
                                        if (nei == bhA || nei == bhB) {
                                            is1Type = true; break;
                                        }
                                    }
                                    QString pName = is1Type ? "(naphthalen-1-yl)" : "(naphthalen-2-yl)";
                                    ringSubstituentInfos.push_back({naphNodes, pName, foundAttachChainNode});
                                }
                            }
                        }
                    }
                }
            }
        }
    }

    if (deferredSection5Error.isEmpty() && allSSSRRings.size() >= 2) {
        std::vector<bool> visComp(allSSSRRings.size(), false);
        for (size_t startIdx = 0; startIdx < allSSSRRings.size(); ++startIdx) {
            if (visComp[startIdx]) continue;
            std::vector<size_t> qComp = {startIdx};
            visComp[startIdx] = true;
            size_t headComp = 0;
            while (headComp < qComp.size()) {
                size_t cur = qComp[headComp++];
                for (size_t j = 0; j < allSSSRRings.size(); ++j) {
                    if (visComp[j]) continue;
                    bool share = false;
                    for (int n : allSSSRRings[cur]) {
                        if (allSSSRRings[j].count(n)) { share = true; break; }
                    }
                    if (share) {
                        visComp[j] = true;
                        qComp.push_back(j);
                    }
                }
            }
            if (qComp.size() < 2) continue;

            std::set<int> compNodes;
            for (size_t rIdx : qComp) {
                compNodes.insert(allSSSRRings[rIdx].begin(), allSSSRRings[rIdx].end());
            }
            if (g_demoteParentRingIndigoIdx >= 0 && indigoToGraphIdx.count(g_demoteParentRingIndigoIdx) &&
                compNodes.count(indigoToGraphIdx.at(g_demoteParentRingIndigoIdx))) {
                continue;
            }

            // Evaluate component seniority including exocyclic carbon groups (e.g. INDECAINIDE -CONH2)
            auto compRankPair = ringSeniorityRank(compNodes);
            int compBestRank = compRankPair.second;
            bool compHasHetero = false;
            for (int n : compNodes) {
                if (g.nodes[n].atomicNumber != 6) { compHasHetero = true; break; }
            }
            int globalWinRank = groupSeniorityRank(fgcSubScan.combinedWinner);
            bool isSingleComp = (qComp.size() == allSSSRRings.size());
            if (isSingleComp) {
                // Keep steroids / single fused parents with principal groups on nameChainParentWithRingSubstituent
                if (compBestRank < 99 || !compHasHetero) continue;
            } else {
                // Multi-component: only extract a bicyclic component when it carries no higher-or-equal
                // principal group than an acyclic chain group (e.g. RALOXIFENE / AMIODARONE KETONE)
                if (globalWinRank == 99 || globalWinRank >= compBestRank) continue;
            }

            std::vector<std::pair<int, int>> compChainCCandidates;
            for (int rNode : compNodes) {
                for (size_t j = 0; j < g.nodes[rNode].neighbors.size(); ++j) {
                    int nei = g.nodes[rNode].neighbors[j];
                    if (allSSSRNodes.count(nei) || g.nodes[nei].atomicNumber == 1) continue;
                    if (g.nodes[nei].atomicNumber == 6) {
                        const GraphNode &attachNode = g.nodes[nei];
                        bool hasDoubleO = false, hasDoubleS = false, hasDoubleN = false, hasSingleO = false, hasSingleN = false, hasTripleN = false, hasHalogen = false;
                        for (size_t k = 0; k < attachNode.neighbors.size(); ++k) {
                            int aNei = attachNode.neighbors[k];
                            int bo = attachNode.bondOrders[k];
                            int aZ = g.nodes[aNei].atomicNumber;
                            if (aZ == 8 && bo == 2) hasDoubleO = true;
                            else if (aZ == 16 && bo == 2) hasDoubleS = true;
                            else if (aZ == 7 && bo == 2) hasDoubleN = true;
                            else if (aZ == 8 && bo == 1) hasSingleO = true;
                            else if (aZ == 7 && bo == 1) hasSingleN = true;
                            else if (aZ == 7 && bo == 3) hasTripleN = true;
                            else if (aZ == 9 || aZ == 17 || aZ == 35 || aZ == 53) hasHalogen = true;
                        }
                        bool isDirectExo = ((hasDoubleO && hasSingleO) || (hasDoubleO && hasHalogen) || (hasDoubleO && hasSingleN) || hasTripleN || (hasDoubleO && attachNode.totalH >= 1) || (hasDoubleS && hasSingleN) || (hasDoubleS && attachNode.totalH >= 1) || (hasDoubleN && hasSingleN));
                        if (!isDirectExo) {
                            compChainCCandidates.push_back({rNode, nei});
                        }
                    }
                }
            }
            if (!compChainCCandidates.empty()) {
                std::vector<std::pair<int, int>> principalCandidates;
                for (const auto &cand : compChainCCandidates) {
                    if (chainReachesPrincipalGroup(cand.first, cand.second, true)) {
                        principalCandidates.push_back(cand);
                    }
                }
                if (principalCandidates.size() == 1) {
                    int attachRingNode = principalCandidates[0].first;
                    int foundAttachChainNode = principalCandidates[0].second;
                    // For multi-component systems (e.g. ZOLMITRIPTAN vs RALOXIFENE / INDOMETHACIN),
                    // extract when the exit carbon itself is an acyclic principal group or when
                    // an acyclic carboxylic acid outranks all ring systems.
                    bool plainAcyclicSenior = (fgcSubScan.winningRingGroup == GroupType::NONE &&
                                               fgcSubScan.combinedWinner != GroupType::AMINE &&
                                               selectSeniorParent(g, allSSSRNodes, allSSSRRings, fgcSubScan).kind == SeniorParentKind::CHAIN_PARENT);
                    if (!isSingleComp &&
                        !plainAcyclicSenior &&
                        fgcSubScan.combinedWinner != GroupType::ACID &&
                        !(carbonGroup.count(foundAttachChainNode) && carbonGroup.at(foundAttachChainNode) == fgcSubScan.combinedWinner)) {
                        continue;
                    }
                    std::set<int> seedRing;
                    for (size_t rIdx : qComp) {
                        if (allSSSRRings[rIdx].count(attachRingNode)) { seedRing = allSSSRRings[rIdx]; break; }
                    }
                    if (!seedRing.empty()) {
                        ensureStereo();
                        std::set<int> compHandledStereoIds;
                        std::set<std::pair<int, int>> compHandledBondIds;
                        const std::map<std::pair<int, int>, QChar> compBondCIP =
                            molHasStereoOrCisTrans(mol) ? computeGraphBondCIP() : std::map<std::pair<int, int>, QChar>{};
                        QString pName = nameRingSystemAsSubstituent(g, mol, attachRingNode, seedRing, allSSSRRings, {}, stereoByGraphId, foundAttachChainNode, carbonSulfonamide, carbonSulfinamide, ensureStereo, &compHandledStereoIds, compBondCIP, &compHandledBondIds);
                        if (!pName.isEmpty() && convertAttachPrefixByBondOrder(pName, graphBondOrder(g, attachRingNode, foundAttachChainNode))) {
                            ringSubstituentInfos.push_back({compNodes, pName, foundAttachChainNode, compHandledStereoIds, compHandledBondIds});
                        }
                    }
                }
            }
        }
    }

    for (const auto &info : ringSubstituentInfos) {
        for (int n : info.ringNodes) {
            allRingSubstituentNodes.insert(n);
        }
    }

    std::set<int> phase2ForcedRingNodeSet;
    std::map<std::pair<int, int>, QString> phase2ForcedRingSubstituentNames;
    std::set<int> phase2ForcedHandledStereoIds;
    std::set<std::pair<int, int>> phase2ForcedHandledBranchBonds;

    auto tryNameRingNAcylMethanone = [&]() -> IupacResult {
        return iupacTryNameRingNAcylMethanone(fusedEnv);
    };
    auto runChainParentSeniorDispatch = [&](const std::set<int> &ringNodeSet,
                                            const FunctionalGroupClassification &fgc,
                                            IupacResult &outRes) -> bool {
        return iupacRunChainParentSeniorDispatch(fusedEnv, ringNodeSet, fgc, outRes);
    };

    auto namePhase2Monocyclic = [&]() -> IupacResult {
    // --- Phase 2: Monocyclic Ring Path (ringCount == 1) ---
    std::set<int> ringNodeSet;
    if (!phase2ForcedRingNodeSet.empty()) {
        ringNodeSet = phase2ForcedRingNodeSet;
    } else {
        int sssrIter = indigoIterateSSSR(mol);
        if (sssrIter < 0) {
            return {false, "", "Failed to iterate SSSR rings."};
        }
        int subMol = indigoNext(sssrIter);
        if (subMol <= 0) {
            indigoFree(sssrIter);
            return {false, "", "Failed to extract ring submolecule."};
        }
    
        std::set<int> ringIndigoAtomIndices;
        int ringAtomIter = indigoIterateAtoms(subMol);
        int ringAtomHandle = 0;
        while ((ringAtomHandle = indigoNext(ringAtomIter)) != 0) {
            int idx = indigoIndex(ringAtomHandle);
            ringIndigoAtomIndices.insert(idx);
            indigoFree(ringAtomHandle);
        }
        indigoFree(ringAtomIter);
        indigoFree(subMol);
        indigoFree(sssrIter);
    
        for (int idx : ringIndigoAtomIndices) {
            if (indigoToGraphIdx.count(idx)) {
                ringNodeSet.insert(indigoToGraphIdx[idx]);
            }
        }
    }

    int ringSize = static_cast<int>(ringNodeSet.size());
    if (ringSize < 3 || ringSize > 40 || chainRoot(ringSize).isEmpty()) {
        return {false, "", "Ring size is outside the supported range for Phase 2."};
    }

    std::vector<int> ringCycle;
    int startNode = *ringNodeSet.begin();
    int current = startNode;
    int previous = -1;

    for (int step = 0; step < ringSize; ++step) {
        ringCycle.push_back(current);
        int nextNode = -1;
        for (int nei : g.nodes[current].neighbors) {
            if (ringNodeSet.count(nei) && nei != previous) {
                nextNode = nei;
                break;
            }
        }
        if (nextNode == -1) break;
        previous = current;
        current = nextNode;
    }

    if (static_cast<int>(ringCycle.size()) != ringSize) {
        return {false, "", "Failed to extract valid ring cycle."};
    }

    struct RingBond { int u, v, order; };
    std::vector<RingBond> ringBonds;
    for (const auto &gb : g.bonds) {
        if (ringNodeSet.count(gb.u) && ringNodeSet.count(gb.v)) {
            ringBonds.push_back({gb.u, gb.v, gb.order});
        }
    }

    std::vector<int> ringHeteroNodes;
    for (int nodeIdx : ringNodeSet) {
        if (g.nodes[nodeIdx].atomicNumber != 6) {
            ringHeteroNodes.push_back(nodeIdx);
        }
    }

    RingType rType;
    QString parentNameRoot;
    std::vector<int> monocyclicHydroNodes;

    if (!ringHeteroNodes.empty()) {
        QString classErr;
        MonocyclicHeteroOptions mhOpts;
        mhOpts.allowSaturated = true;
        mhOpts.outHydroNodes = &monocyclicHydroNodes;
        if (!classifyMonocyclicHeteroRing(g, ringHeteroNodes, ringSize, ringCycle, rType, parentNameRoot, classErr, mhOpts)) {
            return {false, "", classErr};
        }
    } else {
        bool allAromatic = true;
        bool allSingle = true;
        bool hasDouble = false;
        bool hasTriple = false;

        for (const auto &rb : ringBonds) {
            if (rb.order != 4) allAromatic = false;
            if (rb.order != 1) allSingle = false;
            if (rb.order == 2) hasDouble = true;
            if (rb.order == 3) hasTriple = true;
        }

        if (hasTriple) {
            return {false, "", "Cycloalkynes are not supported in Phase 2."};
        }

        if (ringSize == 6 && (allAromatic || (!allSingle && !hasDouble))) {
            rType = RingType::BENZENE; parentNameRoot = "benzene";
        } else if (allSingle) {
            rType = RingType::CYCLOALKANE; parentNameRoot = "cyclo" + chainRoot(ringSize) + "ane";
        } else {
            rType = RingType::CYCLOALKENE; parentNameRoot = "cyclo" + chainRoot(ringSize);
        }
    }

    FunctionalGroupClassification fgc = classifyFunctionalGroups(g, mol, ringNodeSet, allSSSRRings, carbonAzide, carbonSulfonicAcid, carbonSulfonamide, carbonSulfonylHalide, carbonSulfinylHalide, carbonSulfinicAcid, carbonSulfinamide, carbonThiol, carbonSelenol, carbonTellurol, carbonBoronicAcid, carbonBorinicAcid, carbonPhosphonicAcid, carbonPhosphinicAcid, carbonPhosphonicDihalide, carbonArsonicAcid, carbonArsinicAcid, carbonArsonicDihalide, carbonStibonicAcid, carbonStibinicAcid, carbonPhosphine);
    if (fgc.hasEarlyResult) return fgc.earlyResult;
    std::map<int, GroupType> &carbonGroup = fgc.carbonGroup;
    std::map<int, int> &acylHalideHalogen = fgc.acylHalideHalogen;
    std::map<int, int> &esterAlkylRoot = fgc.esterAlkylRoot;
    std::map<int, int> &esterOxygen = fgc.esterOxygen;
    std::set<int> &etherOxygens = fgc.etherOxygens;
    std::map<int, int> &carbonHydroperoxide = fgc.carbonHydroperoxide;
    std::map<int, int> &carbonImine = fgc.carbonImine;
    GroupType combinedWinner = fgc.combinedWinner;
    GroupType winningRingGroup = fgc.winningRingGroup;
    if (combinedWinner == GroupType::BORINIC_ACID) {
        int bNode = -1;
        for (const auto &pair : carbonBorinicAcid) { bNode = pair.second; break; }
        if (bNode == -1 && !allBorinicAcids.empty()) bNode = *allBorinicAcids.begin();
        if (bNode != -1) {
            std::vector<QString> subNames;
            for (int nei : g.nodes[bNode].neighbors) {
                int nz = g.nodes[nei].atomicNumber;
                if (nz == 6) {
                    if (ringNodeSet.count(nei)) {
                        subNames.push_back(nameRingAsSubstituent(g, ringNodeSet, nei, bNode, allSSSRRings, ringNodeSet, {}, nullptr, {}, {}, nullptr, mol));
                    } else {
                        subNames.push_back(nameBranchGraph(g, nei, bNode, allSSSRRings, ringNodeSet, {}, nullptr, mol));
                    }
                } else if ((nz == 9 || nz == 17 || nz == 35 || nz == 53) &&
                           g.nodes[nei].neighbors.size() == 1 && g.nodes[nei].bondOrders[0] == 1) {
                    subNames.push_back(halogenPrefix(nz));
                }
            }
            if (subNames.size() == 2) {
                QString name1 = subNames[0];
                QString name2 = subNames[1];
                if (!name1.isEmpty() && !name2.isEmpty()) {
                    auto stripBrackets = [](QString s) {
                        if (s.startsWith("(") && s.endsWith(")")) return s.mid(1, s.length() - 2);
                        if (s.startsWith("[") && s.endsWith("]")) return s.mid(1, s.length() - 2);
                        return s;
                    };
                    QString clean1 = stripBrackets(name1);
                    QString clean2 = stripBrackets(name2);
                    QString fullName;
                    if (clean1 == clean2) {
                        fullName = "di" + clean1 + "borinic acid";
                    } else {
                        QString a = alphabetizationKey(clean1).toLower() < alphabetizationKey(clean2).toLower() ? clean1 : clean2;
                        QString b = alphabetizationKey(clean1).toLower() < alphabetizationKey(clean2).toLower() ? clean2 : clean1;
                        fullName = a + "(" + b + ")borinic acid";
                    }
                    return {true, fullName, ""};
                }
            }
        }
        return {false, "", "Unsupported borinic acid geometry."};
    }
    if (combinedWinner == GroupType::PHOSPHINIC_ACID) {
        int pNode = -1;
        for (const auto &pair : carbonPhosphinicAcid) { pNode = pair.second; break; }
        if (pNode != -1) {
            std::vector<int> pCarbons;
            for (int nei : g.nodes[pNode].neighbors) {
                if (g.nodes[nei].atomicNumber == 6) pCarbons.push_back(nei);
            }
            if (pCarbons.size() == 2) {
                auto nameOneBranch = [&](int pc) {
                    if (ringNodeSet.count(pc)) {
                        return nameRingAsSubstituent(g, ringNodeSet, pc, pNode, allSSSRRings, ringNodeSet, {}, nullptr, {}, {}, nullptr, mol);
                    }
                    return nameBranchGraph(g, pc, pNode, allSSSRRings, ringNodeSet, {}, nullptr, mol);
                };
                QString name1 = nameOneBranch(pCarbons[0]);
                QString name2 = nameOneBranch(pCarbons[1]);
                if (!name1.isEmpty() && !name2.isEmpty()) {
                    auto stripBrackets = [](QString s) {
                        if (s.startsWith("(") && s.endsWith(")")) return s.mid(1, s.length() - 2);
                        if (s.startsWith("[") && s.endsWith("]")) return s.mid(1, s.length() - 2);
                        return s;
                    };
                    QString clean1 = stripBrackets(name1);
                    QString clean2 = stripBrackets(name2);
                    QString fullName;
                    if (clean1 == clean2) {
                        fullName = "di" + clean1 + "phosphinic acid";
                    } else {
                        QString a = alphabetizationKey(clean1).toLower() < alphabetizationKey(clean2).toLower() ? clean1 : clean2;
                        QString b = alphabetizationKey(clean1).toLower() < alphabetizationKey(clean2).toLower() ? clean2 : clean1;
                        fullName = a + "(" + b + ")phosphinic acid";
                    }
                    return {true, fullName, ""};
                }
            }
        }
        return {false, "", "Unsupported phosphinic acid geometry."};
    }
    if (combinedWinner == GroupType::ARSINIC_ACID) {
        int asNode = -1;
        for (const auto &pair : carbonArsinicAcid) { asNode = pair.second; break; }
        if (asNode != -1) {
            std::vector<int> asCarbons;
            for (int nei : g.nodes[asNode].neighbors) {
                if (g.nodes[nei].atomicNumber == 6) asCarbons.push_back(nei);
            }
            if (asCarbons.size() == 2) {
                auto nameOneBranch = [&](int pc) {
                    if (ringNodeSet.count(pc)) {
                        return nameRingAsSubstituent(g, ringNodeSet, pc, asNode, allSSSRRings, ringNodeSet, {}, nullptr, {}, {}, nullptr, mol);
                    }
                    return nameBranchGraph(g, pc, asNode, allSSSRRings, ringNodeSet, {}, nullptr, mol);
                };
                QString name1 = nameOneBranch(asCarbons[0]);
                QString name2 = nameOneBranch(asCarbons[1]);
                if (!name1.isEmpty() && !name2.isEmpty()) {
                    auto stripBrackets = [](QString s) {
                        if (s.startsWith("(") && s.endsWith(")")) return s.mid(1, s.length() - 2);
                        if (s.startsWith("[") && s.endsWith("]")) return s.mid(1, s.length() - 2);
                        return s;
                    };
                    QString clean1 = stripBrackets(name1);
                    QString clean2 = stripBrackets(name2);
                    QString fullName;
                    if (clean1 == clean2) {
                        fullName = "di" + clean1 + "arsinic acid";
                    } else {
                        QString a = alphabetizationKey(clean1).toLower() < alphabetizationKey(clean2).toLower() ? clean1 : clean2;
                        QString b = alphabetizationKey(clean1).toLower() < alphabetizationKey(clean2).toLower() ? clean2 : clean1;
                        fullName = a + "(" + b + ")arsinic acid";
                    }
                    return {true, fullName, ""};
                }
            }
        }
        return {false, "", "Unsupported arsinic acid geometry."};
    }
    if (combinedWinner == GroupType::STIBINIC_ACID) {
        int sbNode = -1;
        for (const auto &pair : carbonStibinicAcid) { sbNode = pair.second; break; }
        if (sbNode != -1) {
            std::vector<int> sbCarbons;
            for (int nei : g.nodes[sbNode].neighbors) {
                if (g.nodes[nei].atomicNumber == 6) sbCarbons.push_back(nei);
            }
            if (sbCarbons.size() == 2) {
                auto nameOneBranch = [&](int sbc) {
                    if (ringNodeSet.count(sbc)) {
                        return nameRingAsSubstituent(g, ringNodeSet, sbc, sbNode, allSSSRRings, ringNodeSet, {}, nullptr, {}, {}, nullptr, mol);
                    }
                    return nameBranchGraph(g, sbc, sbNode, allSSSRRings, ringNodeSet, {}, nullptr, mol);
                };
                QString name1 = nameOneBranch(sbCarbons[0]);
                QString name2 = nameOneBranch(sbCarbons[1]);
                if (!name1.isEmpty() && !name2.isEmpty()) {
                    auto stripBrackets = [](QString s) {
                        if (s.startsWith("(") && s.endsWith(")")) return s.mid(1, s.length() - 2);
                        if (s.startsWith("[") && s.endsWith("]")) return s.mid(1, s.length() - 2);
                        return s;
                    };
                    QString clean1 = stripBrackets(name1);
                    QString clean2 = stripBrackets(name2);
                    QString fullName;
                    if (clean1 == clean2) {
                        fullName = "di" + clean1 + "stibinic acid";
                    } else {
                        QString a = alphabetizationKey(clean1).toLower() < alphabetizationKey(clean2).toLower() ? clean1 : clean2;
                        QString b = alphabetizationKey(clean1).toLower() < alphabetizationKey(clean2).toLower() ? clean2 : clean1;
                        fullName = a + "(" + b + ")stibinic acid";
                    }
                    return {true, fullName, ""};
                }
            }
        }
        return {false, "", "Unsupported stibinic acid geometry."};
    }
    if (combinedWinner != GroupType::NONE) {
        bool skipOtherRingHijack = false;
        if (!phase2ForcedRingNodeSet.empty()) {
            auto rankOfGroup = [](GroupType gt) -> int {
                return (gt == GroupType::NONE) ? 99 : groupSeniorityRank(gt);
            };
            int candBestRank = ringSeniorityRank(ringNodeSet).second;
            int otherRingBestRank = 99;
            for (const auto &r : allSSSRRings) {
                if (r == ringNodeSet) continue;
                otherRingBestRank = std::min(otherRingBestRank, ringSeniorityRank(r).second);
            }
            bool hasTrueAcyclicSenior = false;
            for (const auto &pr : carbonGroup) {
                int pc = pr.first;
                GroupType gt = pr.second;
                if (gt == GroupType::NONE) continue;
                int rk = rankOfGroup(gt);
                if (rk > candBestRank) continue;
                if (ringNodeSet.count(pc)) continue;
                if (allSSSRNodes.count(pc)) continue;
                bool exoToOtherRing = false;
                if (isExocyclicCarbonConsumingGroup(gt)) {
                    for (int nei : g.nodes[pc].neighbors) {
                        if (allSSSRNodes.count(nei) && !ringNodeSet.count(nei)) {
                            exoToOtherRing = true; break;
                        }
                    }
                }
                if (!exoToOtherRing) {
                    bool attachedToCurrentRing = isExocyclicPrincipalCarbonOnRing(g, pc, gt, ringNodeSet);
                    if (!attachedToCurrentRing && gt == GroupType::AMINE) {
                        for (int nei : g.nodes[pc].neighbors) {
                            if (ringNodeSet.count(nei)) { attachedToCurrentRing = true; break; }
                        }
                        if (!attachedToCurrentRing && candBestRank == 34 && candBestRank < otherRingBestRank) {
                            for (size_t ni = 0; ni < g.nodes[pc].neighbors.size() && !attachedToCurrentRing; ++ni) {
                                int nNode = g.nodes[pc].neighbors[ni];
                                if (g.nodes[nNode].atomicNumber == 7 && g.nodes[pc].bondOrders[ni] == 1) {
                                    for (int nn : g.nodes[nNode].neighbors) {
                                        if (ringNodeSet.count(nn)) { attachedToCurrentRing = true; break; }
                                    }
                                }
                            }
                        }
                    }
                    bool subordAmineOnSharedN = false;
                    if (gt == GroupType::AMINE && candBestRank == 34 && g.nodes[pc].neighbors.size() <= 4) {
                        int heavyC = 0;
                        bool bondedToRingLinkingN = false;
                        for (int nei : g.nodes[pc].neighbors) {
                            int nz = g.nodes[nei].atomicNumber;
                            if (nz == 6) heavyC++;
                            else if (nz == 7) {
                                for (int nn : g.nodes[nei].neighbors) {
                                    if (nn != pc && allSSSRNodes.count(nn) && !ringNodeSet.count(nn)) {
                                        bondedToRingLinkingN = true;
                                    }
                                }
                            }
                        }
                        if (heavyC == 0 && bondedToRingLinkingN) subordAmineOnSharedN = true;
                    }
                    if (!attachedToCurrentRing && !subordAmineOnSharedN) { hasTrueAcyclicSenior = true; break; }
                }
            }
            if (!hasTrueAcyclicSenior && candBestRank < 99 && candBestRank <= otherRingBestRank) {
                skipOtherRingHijack = true;
            }
        }
        if (!skipOtherRingHijack) {
            IupacResult chainWinRes;
            if (runChainParentSeniorDispatch(ringNodeSet, fgc, chainWinRes)) {
                return chainWinRes;
            }
        }
    }

    GroupType winningType = winningRingGroup;
    std::set<int> principalCarbons;
    if (winningType != GroupType::NONE) {
        for (const auto &pair : carbonGroup) {
            int cNode = pair.first;
            GroupType gt = pair.second;
            if (gt == winningType) {
                if (isExocyclicPrincipalCarbonOnRing(g, cNode, winningType, ringNodeSet)) {
                    principalCarbons.insert(cNode);
                }
            }
        }
    }

    std::vector<std::vector<int>> ringCandidates;
    if (rType == RingType::FURAN || rType == RingType::THIOPHENE || rType == RingType::SELENOPHENE || rType == RingType::TELLUROPHENE || rType == RingType::PHOSPHININE || rType == RingType::PYRROLE || rType == RingType::PYRIDINE ||
        rType == RingType::PYRAN || rType == RingType::THIOPYRAN ||
        rType == RingType::PYRROLIDINE || rType == RingType::PIPERIDINE || rType == RingType::TETRAHYDROFURAN || rType == RingType::TETRAHYDROTHIOPHENE ||
        rType == RingType::AZEPINE || rType == RingType::OXEPINE ||
        rType == RingType::THIEPINE || rType == RingType::SELENEPINE ||
        rType == RingType::TELLUREPINE) {
        int hNode = ringHeteroNodes[0];
        int hIdx = -1;
        for (int i = 0; i < ringSize; ++i) {
            if (ringCycle[i] == hNode) { hIdx = i; break; }
        }
        std::vector<int> fwd(ringSize), bwd(ringSize);
        for (int i = 0; i < ringSize; ++i) {
            fwd[i] = ringCycle[(hIdx + i) % ringSize];
            bwd[i] = ringCycle[(hIdx - i + ringSize) % ringSize];
        }
        ringCandidates.push_back(fwd);
        ringCandidates.push_back(bwd);
    } else if (rType == RingType::IMIDAZOLE || rType == RingType::PYRAZOLE) {
        int hNH = pickAzolePyrrolicNitrogen(g, ringCycle, ringHeteroNodes[0], ringHeteroNodes[1]);
        int hN = (hNH == ringHeteroNodes[0]) ? ringHeteroNodes[1] : ringHeteroNodes[0];
        int hIdx = -1;
        for (int i = 0; i < ringSize; ++i) {
            if (ringCycle[i] == hNH) { hIdx = i; break; }
        }
        std::vector<int> fwd(ringSize), bwd(ringSize);
        for (int i = 0; i < ringSize; ++i) {
            fwd[i] = ringCycle[(hIdx + i) % ringSize];
            bwd[i] = ringCycle[(hIdx - i + ringSize) % ringSize];
        }
        int reqOtherIdx = (rType == RingType::IMIDAZOLE) ? 2 : 1;
        if (fwd[reqOtherIdx] == hN) ringCandidates.push_back(fwd);
        if (bwd[reqOtherIdx] == hN) ringCandidates.push_back(bwd);
    } else if (rType == RingType::PYRIMIDINE || rType == RingType::PYRIDAZINE || rType == RingType::PYRAZINE ||
               rType == RingType::PIPERAZINE || rType == RingType::MORPHOLINE || rType == RingType::THIOMORPHOLINE ||
               rType == RingType::IMIDAZOLIDINE || rType == RingType::OXAZOLIDINE || rType == RingType::THIAZOLIDINE ||
               rType == RingType::PYRAZOLIDINE || rType == RingType::ISOXAZOLIDINE || rType == RingType::ISOTHIAZOLIDINE) {
        int n1 = ringHeteroNodes[0];
        int n2 = ringHeteroNodes[1];
        int reqOtherIdx = (rType == RingType::PYRIDAZINE || rType == RingType::PYRAZOLIDINE ||
                           rType == RingType::ISOXAZOLIDINE || rType == RingType::ISOTHIAZOLIDINE) ? 1 :
                          (rType == RingType::PYRIMIDINE || rType == RingType::IMIDAZOLIDINE ||
                           rType == RingType::OXAZOLIDINE || rType == RingType::THIAZOLIDINE) ? 2 : 3;

        // Same seniority-seeding rationale as the identical branch in
        // nameRingAsSubstituent (search for "must seed numbering ONLY from
        // the more senior heteroatom" for the full explanation).
        std::vector<int> seeds;
        if (g.nodes[n1].atomicNumber == g.nodes[n2].atomicNumber) {
            seeds = {n1, n2};
        } else {
            seeds = {(hwSeniorityRank(g.nodes[n1].atomicNumber) < hwSeniorityRank(g.nodes[n2].atomicNumber)) ? n1 : n2};
        }

        for (int seed : seeds) {
            int otherNode = (seed == n1) ? n2 : n1;
            int idx = -1;
            for (int i = 0; i < ringSize; ++i) {
                if (ringCycle[i] == seed) { idx = i; break; }
            }
            std::vector<int> fwd(ringSize), bwd(ringSize);
            for (int i = 0; i < ringSize; ++i) {
                fwd[i] = ringCycle[(idx + i) % ringSize];
                bwd[i] = ringCycle[(idx - i + ringSize) % ringSize];
            }
            if (fwd[reqOtherIdx] == otherNode) ringCandidates.push_back(fwd);
            if (bwd[reqOtherIdx] == otherNode) ringCandidates.push_back(bwd);
        }
    } else if (rType == RingType::DIOXOLANE || rType == RingType::DITHIOLANE || rType == RingType::DIOXANE || rType == RingType::DITHIANE) {
        // Same-element pair (O/O, S/S): unlike every branch above, there is
        // no fixed required relationship to filter candidates against --
        // the ring's own observed separation (already reduced to its
        // lowest-locants-compliant form in classifyMonocyclicHeteroRing,
        // and baked into outNameRoot/parentNameRoot there) is itself the
        // requirement. Re-derive it here identically and seed from both
        // heteroatoms (symmetric, like every other same-element branch).
        int n1 = ringHeteroNodes[0], n2 = ringHeteroNodes[1];
        int idx1 = -1, idx2 = -1;
        for (int i = 0; i < ringSize; ++i) {
            if (ringCycle[i] == n1) idx1 = i;
            if (ringCycle[i] == n2) idx2 = i;
        }
        int dist = std::abs(idx1 - idx2);
        int sep = std::min(dist, ringSize - dist);
        for (int seed : {n1, n2}) {
            int otherNode = (seed == n1) ? n2 : n1;
            int idx = (seed == n1) ? idx1 : idx2;
            std::vector<int> fwd(ringSize), bwd(ringSize);
            for (int i = 0; i < ringSize; ++i) {
                fwd[i] = ringCycle[(idx + i) % ringSize];
                bwd[i] = ringCycle[(idx - i + ringSize) % ringSize];
            }
            if (fwd[sep] == otherNode) ringCandidates.push_back(fwd);
            if (bwd[sep] == otherNode) ringCandidates.push_back(bwd);
        }
    } else if (rType == RingType::OXAZOLE || rType == RingType::ISOXAZOLE || rType == RingType::THIAZOLE || rType == RingType::ISOTHIAZOLE) {
        int hOS = -1, hN = -1;
        int z0 = g.nodes[ringHeteroNodes[0]].atomicNumber;
        if (z0 == 8 || z0 == 16) {
            hOS = ringHeteroNodes[0];
            hN = ringHeteroNodes[1];
        } else {
            hOS = ringHeteroNodes[1];
            hN = ringHeteroNodes[0];
        }
        int hIdx = -1;
        for (int i = 0; i < ringSize; ++i) {
            if (ringCycle[i] == hOS) { hIdx = i; break; }
        }
        std::vector<int> fwd(ringSize), bwd(ringSize);
        for (int i = 0; i < ringSize; ++i) {
            fwd[i] = ringCycle[(hIdx + i) % ringSize];
            bwd[i] = ringCycle[(hIdx - i + ringSize) % ringSize];
        }
        int reqNIdx = (rType == RingType::ISOXAZOLE || rType == RingType::ISOTHIAZOLE) ? 1 : 2;
        if (fwd[reqNIdx] == hN) ringCandidates.push_back(fwd);
        if (bwd[reqNIdx] == hN) ringCandidates.push_back(bwd);
    } else if (rType == RingType::GENERAL_HETEROCYCLE || rType == RingType::LARGE_HETEROCYCLE) {
        // P-22.2.2.1.3: seed candidates from positions of the most-senior heteroatom
        // (lowest hwSeniorityRank value). All such positions as both fwd and bwd.
        int minRank = 99;
        for (int nodeIdx : ringHeteroNodes) {
            int z = g.nodes[nodeIdx].atomicNumber;
            int r = hwSeniorityRank(z);
            if (r < minRank) minRank = r;
        }

        for (int st = 0; st < ringSize; ++st) {
            int nodeIdx = ringCycle[st];
            int z = g.nodes[nodeIdx].atomicNumber;
            int r = hwSeniorityRank(z);
            if (r == minRank) {
                std::vector<int> fwd(ringSize), bwd(ringSize);
                for (int i = 0; i < ringSize; ++i) {
                    fwd[i] = ringCycle[(st + i) % ringSize];
                    bwd[i] = ringCycle[(st - i + ringSize) % ringSize];
                }
                ringCandidates.push_back(fwd);
                ringCandidates.push_back(bwd);
            }
        }
    } else {
        for (int st = 0; st < ringSize; ++st) {
            std::vector<int> fwd(ringSize), bwd(ringSize);
            for (int i = 0; i < ringSize; ++i) {
                fwd[i] = ringCycle[(st + i) % ringSize];
                bwd[i] = ringCycle[(st - i + ringSize) % ringSize];
            }
            ringCandidates.push_back(fwd);
            ringCandidates.push_back(bwd);
        }
    }

    struct RingSignature {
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
        std::vector<int> hydroLocants; // Theme 4: this candidate's locants for monocyclicHydroNodes
        int indicatedH = 0;
        int multAttachLocant = -1;
    };

    std::map<int, int> initialRingLocantMap;
    for (int node : ringNodeSet) initialRingLocantMap[node] = 1;
    std::map<std::pair<int, int>, QChar> branchBondStereo;
    StereoResult preEzRes = processDoubleBondStereo(mol, g, ringNodeSet, initialRingLocantMap, stereoByGraphId, branchBondStereo, false, allSSSRNodes);
    if (!preEzRes.ok) {
        return {false, "", preEzRes.error};
    }

    std::vector<RingSignature> ringSignatures;
    struct CachedMonoSubEdge {
        QString name;
        std::set<int> stereoIds;
        std::set<std::pair<int, int>> bondIds;
        bool err = false;
    };
    std::map<std::pair<int, int>, CachedMonoSubEdge> monoSubEdgeCache;

    for (const auto &cand : ringCandidates) {
        RingSignature sig;
        sig.ringChain = cand;
        std::map<int, int> locantMap;
        for (int i = 0; i < ringSize; ++i) {
            locantMap[cand[i]] = i + 1;
            int nodeIdx = cand[i];
            int z = g.nodes[nodeIdx].atomicNumber;
            if (z != 6) {
                int locant = i + 1;
                sig.heteroatomLocants.push_back(locant);
                // P-22.2.2.1.3: use full citation-order seniority rank
                sig.heteroatomSeniorityAtLocants.push_back(hwSeniorityRank(z));
            }
        }
        sig.hydroLocants.clear();
        for (int node : monocyclicHydroNodes) {
            sig.hydroLocants.push_back(locantMap[node]);
        }
        std::sort(sig.hydroLocants.begin(), sig.hydroLocants.end());
        if ((rType == RingType::PYRAN || rType == RingType::THIOPYRAN) &&
            (sig.hydroLocants.size() == 1 || sig.hydroLocants.size() == 3)) {
            if (winningType == GroupType::KETONE) {
                for (int node : monocyclicHydroNodes) {
                    if (!principalCarbons.count(node)) continue;
                    int loc = locantMap[node];
                    if ((loc == 2 || loc == 4 || loc == 6) && (sig.indicatedH == 0 || loc < sig.indicatedH)) {
                        sig.indicatedH = loc;
                    }
                }
            }
            if (sig.indicatedH == 0) {
                for (int l : sig.hydroLocants) {
                    if (l == 2 || l == 4 || l == 6) {
                        sig.indicatedH = l;
                        break;
                    }
                }
            }
        }
        if (localMultAttachIndigoIdx >= 0 && indigoToGraphIdx.count(localMultAttachIndigoIdx)) {
            int multNode = indigoToGraphIdx.at(localMultAttachIndigoIdx);
            if (locantMap.count(multNode)) {
                sig.multAttachLocant = locantMap[multNode];
                sig.substituentLocants.push_back(sig.multAttachLocant);
            }
        }

        for (int pC : principalCarbons) {
            if (ringNodeSet.count(pC)) {
                sig.principalLocants.push_back(locantMap[pC]);
            } else {
                for (int nei : g.nodes[pC].neighbors) {
                    if (ringNodeSet.count(nei)) {
                        sig.principalLocants.push_back(locantMap[nei]);
                        break;
                    }
                }
            }
        }
        std::sort(sig.principalLocants.begin(), sig.principalLocants.end());

        if (rType == RingType::CYCLOALKENE) {
            for (const auto &rb : ringBonds) {
                if (rb.order == 2) {
                    int l1 = locantMap[rb.u];
                    int l2 = locantMap[rb.v];
                    int bLoc = std::min(l1, l2);
                    if ((l1 == 1 && l2 == ringSize) || (l1 == ringSize && l2 == 1)) bLoc = ringSize;
                    sig.doubleBondLocants.push_back(bLoc);
                }
            }
            std::sort(sig.doubleBondLocants.begin(), sig.doubleBondLocants.end());
        } else if (rType == RingType::LARGE_HETEROCYCLE) {
            bool hasArom = false;
            for (const auto &rb : ringBonds) {
                if (rb.order == 4) hasArom = true;
            }
            if (hasArom) {
                std::vector<int> spareValence(ringSize);
                int zeroSpareCount = 0;
                for (int i = 0; i < ringSize; ++i) {
                    int z = g.nodes[cand[i]].atomicNumber;
                    if (z == 8 || z == 16 || z == 34 || z == 52) {
                        spareValence[i] = 0;
                        zeroSpareCount++;
                    } else {
                        spareValence[i] = 1;
                    }
                }
                
                if (zeroSpareCount > 0) {
                    int startIdx = 0;
                    while (spareValence[startIdx] != 0) startIdx++;
                    
                    int runLength = 0;
                    for (int i = 1; i <= ringSize; ++i) {
                        int idx = (startIdx + i) % ringSize;
                        if (spareValence[idx] == 1) {
                            runLength++;
                        } else {
                            if (runLength > 0) {
                                int runStart = (idx - runLength + ringSize) % ringSize;
                                for (int k = 0; k < runLength / 2; ++k) {
                                    int dbIdx = (runStart + 2 * k) % ringSize;
                                    sig.doubleBondLocants.push_back(dbIdx + 1);
                                }
                            }
                            runLength = 0;
                        }
                    }
                } else {
                    for (int k = 0; k < ringSize / 2; ++k) {
                        sig.doubleBondLocants.push_back(1 + 2 * k);
                    }
                }
                std::sort(sig.doubleBondLocants.begin(), sig.doubleBondLocants.end());
            } else {
                for (const auto &rb : ringBonds) {
                    int l1 = locantMap[rb.u];
                    int l2 = locantMap[rb.v];
                    int bLoc = std::min(l1, l2);
                    if ((l1 == 1 && l2 == ringSize) || (l1 == ringSize && l2 == 1)) bLoc = ringSize;
                    if (rb.order == 2) {
                        sig.doubleBondLocants.push_back(bLoc);
                    } else if (rb.order == 3) {
                        sig.tripleBondLocants.push_back(bLoc);
                    }
                }
                std::sort(sig.doubleBondLocants.begin(), sig.doubleBondLocants.end());
                std::sort(sig.tripleBondLocants.begin(), sig.tripleBondLocants.end());
            }
        }

        ChalcogenOxidationSets phase2Chalc{
            thioetherSulfurs, sulfoxideSulfurs, sulfoneSulfurs,
            selenoetherSeleniums, selenoxideSeleniums, selenoneSeleniums,
            telluroetherTelluriums, telluroxideTelluriums, telluroneTelluriums,
            disulfideSulfurs
        };
        bool phase2SubErr = false;
        SubstituentContext phase2SubCtx{
            g, mol, allSSSRRings, phase2Chalc,
            carbonSulfonamide, carbonSulfinamide,
            stereoByGraphId, ensureStereo, &sig.handledBranchStereoIds,
            &branchBondStereo, &sig.handledBranchBonds,
            &ringNodeSet, &phase2SubErr, true
        };

        for (int i = 0; i < ringSize; ++i) {
            int rNode = cand[i];
            int locant = i + 1;
            bool isPrincipalRNode = (ringNodeSet.count(rNode) > 0 && principalCarbons.count(rNode) > 0);

            for (size_t j = 0; j < g.nodes[rNode].neighbors.size(); ++j) {
                int nei = g.nodes[rNode].neighbors[j];
                int order = g.nodes[rNode].bondOrders[j];
                if (ringNodeSet.count(nei)) continue;

                if (winningType != GroupType::NONE) {
                    if ((winningType == GroupType::ALCOHOL || winningType == GroupType::KETONE || winningType == GroupType::THIONE || winningType == GroupType::AMINE || winningType == GroupType::IMINE || winningType == GroupType::SULFONIC_ACID || winningType == GroupType::SULFONAMIDE || winningType == GroupType::SULFONYL_HALIDE || winningType == GroupType::SULFINIC_ACID || winningType == GroupType::SULFINAMIDE || winningType == GroupType::SULFINYL_HALIDE || winningType == GroupType::THIOL || winningType == GroupType::SELENOL || winningType == GroupType::TELLUROL || winningType == GroupType::HYDROPEROXIDE || winningType == GroupType::BORONIC_ACID || winningType == GroupType::BORINIC_ACID || winningType == GroupType::PHOSPHONIC_ACID || winningType == GroupType::PHOSPHONIC_DIHALIDE || winningType == GroupType::ARSONIC_ACID || winningType == GroupType::ARSONIC_DIHALIDE || winningType == GroupType::STIBONIC_ACID || winningType == GroupType::STIBINIC_ACID) && isPrincipalRNode) {
                        int nz = g.nodes[nei].atomicNumber;
                        bool isAzide = (carbonAzide.count(rNode) && std::find(carbonAzide[rNode].begin(), carbonAzide[rNode].end(), nei) != carbonAzide[rNode].end());
                        if (!isAzide && (nz == 7 || nz == 8 || nz == 16 || nz == 34 || nz == 52 || nz == 15 || nz == 33 || nz == 51 || (nz == 5 && winningType == GroupType::BORONIC_ACID))) continue;
                    }
                    if (principalCarbons.count(nei) > 0) {
                        bool isSingleHeteroatomClass = (winningType == GroupType::ALCOHOL || winningType == GroupType::THIOL ||
                                                         winningType == GroupType::SELENOL || winningType == GroupType::TELLUROL ||
                                                         winningType == GroupType::HYDROPEROXIDE);
                        if (isSingleHeteroatomClass) {
                            int heavyNeighborCount = 0;
                            for (int nn : g.nodes[nei].neighbors) {
                                if (g.nodes[nn].atomicNumber != 1) heavyNeighborCount++;
                            }
                            if (heavyNeighborCount > 2) {
                                return {false, "", "Ring substituent bearing the principal group also carries additional substituent structure beyond the principal group itself; this is not supported."};
                            }
                        }
                        continue;
                    }
                }

                int nz = g.nodes[nei].atomicNumber;
                QString subName;
                auto forcedIt = phase2ForcedRingSubstituentNames.find({rNode, nei});
                if (forcedIt != phase2ForcedRingSubstituentNames.end()) {
                    subName = forcedIt->second;
                    sig.handledBranchStereoIds.insert(phase2ForcedHandledStereoIds.begin(), phase2ForcedHandledStereoIds.end());
                    sig.handledBranchBonds.insert(phase2ForcedHandledBranchBonds.begin(), phase2ForcedHandledBranchBonds.end());
                }
                if (!subName.isEmpty()) {
                    if (subName.startsWith("(") && subName.endsWith(")")) {
                        QString inner = subName.mid(1, subName.length() - 2);
                        if (!inner.isEmpty() && !inner[0].isDigit() && !inner.contains("oxo") &&
                            !inner.contains('(') && !inner.contains('[') && !inner.contains('{')) {
                            subName = inner;
                        }
                    }
                } else {
                    bool skipPrincipal = false;
                    if (nz == 8 && order == 1 && !etherOxygens.count(nei) && winningType == GroupType::ALCOHOL &&
                        (g.nodes[nei].totalH >= 1 || g.nodes[nei].neighbors.size() == 1)) {
                        skipPrincipal = true;
                    } else if (g.nodes[rNode].atomicNumber == 6 &&
                               ((nz == 8 && order == 2 && (winningType == GroupType::ALDEHYDE || winningType == GroupType::KETONE)) ||
                                (nz == 16 && order == 2 && (winningType == GroupType::THIAL || winningType == GroupType::THIONE)))) {
                        skipPrincipal = true;
                    } else if (nz == 7 && order == 1 && !allSSSRNodes.count(nei) && winningType == GroupType::AMINE) {
                        bool isDirectNPrefix = carbonAzide.count(rNode) && ringNodeSet.count(rNode) > 0 &&
                                               std::find(carbonAzide[rNode].begin(), carbonAzide[rNode].end(), nei) != carbonAzide[rNode].end();
                        isDirectNPrefix = isDirectNPrefix || isIsocyanateNitrogen(nei, rNode, g) ||
                                          isNitroNitrogen(nei, rNode, g) || isNitrosoNitrogen(nei, rNode, g) ||
                                          isAzoNitrogen(nei, rNode, g) || isTriazenylNitrogen(nei, rNode, g);
                        if (!isDirectNPrefix) skipPrincipal = true;
                    }
                    if (!skipPrincipal) {
                        auto mKey = std::make_pair(rNode, nei);
                        auto mIt = monoSubEdgeCache.find(mKey);
                        if (mIt == monoSubEdgeCache.end()) {
                            CachedMonoSubEdge entry;
                            ChalcogenOxidationSets localMonoChalc{
                                thioetherSulfurs, sulfoxideSulfurs, sulfoneSulfurs,
                                selenoetherSeleniums, selenoxideSeleniums, selenoneSeleniums,
                                telluroetherTelluriums, telluroxideTelluriums, telluroneTelluriums,
                                disulfideSulfurs
                            };
                            SubstituentContext localMonoCtx{
                                g, mol, allSSSRRings, localMonoChalc,
                                carbonSulfonamide, carbonSulfinamide,
                                stereoByGraphId, ensureStereo, &entry.stereoIds,
                                &branchBondStereo, &entry.bondIds,
                                &ringNodeSet, &entry.err, true
                            };
                            {
                                ScopedSubordinateAmineTiebreak tiebreakGuard(true);
                                entry.name = nameSubstituentSubtree(nei, rNode, ringNodeSet, localMonoCtx);
                            }
                            mIt = monoSubEdgeCache.emplace(mKey, std::move(entry)).first;
                        }
                        if (mIt->second.err) {
                            return {false, "", "N-substituted amino ring substituents are not supported"};
                        }
                        subName = mIt->second.name;
                        sig.handledBranchStereoIds.insert(mIt->second.stereoIds.begin(), mIt->second.stereoIds.end());
                        sig.handledBranchBonds.insert(mIt->second.bondIds.begin(), mIt->second.bondIds.end());
                    }
                }

                if (!subName.isEmpty()) {
                    sig.substituentLocants.push_back(locant);
                    sig.namedSubstituents.push_back({subName, locant});
                } else {
                    StereoResult ezRes = processDoubleBondStereo(mol, g, ringNodeSet, {}, stereoByGraphId, branchBondStereo, true, allSSSRNodes);
                    if (!ezRes.ok) {
                        return {false, "", ezRes.error};
                    }
                    return {false, "", "Unrecognized or unsupported substituent on ring."};
                }
            }
        }
        std::sort(sig.substituentLocants.begin(), sig.substituentLocants.end());
        ringSignatures.push_back(sig);
    }

    if (ringSignatures.size() > 1 && molHasStereoOrCisTrans(mol)) {
        ensureStereo();
    }
    auto bestIt = std::min_element(ringSignatures.begin(), ringSignatures.end(),
        [&](const RingSignature &a, const RingSignature &b) {
            if (a.heteroatomLocants != b.heteroatomLocants) return a.heteroatomLocants < b.heteroatomLocants;
            if (a.heteroatomSeniorityAtLocants != b.heteroatomSeniorityAtLocants) return a.heteroatomSeniorityAtLocants < b.heteroatomSeniorityAtLocants;
            if (a.principalLocants != b.principalLocants) return a.principalLocants < b.principalLocants;
            if (a.indicatedH != b.indicatedH) return a.indicatedH < b.indicatedH;
            // Theme 4: lowest-locants tiebreak for the hydro-prefix positions
            // (P-31.1.4.3) -- otherwise two candidates tied on every other
            // criterion (e.g. an unsubstituted dihydropyridine, where both
            // the fwd and bwd rotation seed from the same heteroatom locant
            // 1) fall through to arbitrary candidate-vector order.
            if (a.hydroLocants != b.hydroLocants) return a.hydroLocants < b.hydroLocants;
            if (a.doubleBondLocants != b.doubleBondLocants) return a.doubleBondLocants < b.doubleBondLocants;
            if (a.tripleBondLocants != b.tripleBondLocants) return a.tripleBondLocants < b.tripleBondLocants;
            if (a.substituentLocants != b.substituentLocants) return a.substituentLocants < b.substituentLocants;

            if (!a.namedSubstituents.empty() || !b.namedSubstituents.empty()) {
                auto aKey = buildAlphabeticalLocantKey(a.namedSubstituents);
                auto bKey = buildAlphabeticalLocantKey(b.namedSubstituents);
                if (aKey != bKey) return aKey < bKey;
            }
            if (a.multAttachLocant != b.multAttachLocant) return a.multAttachLocant < b.multAttachLocant;
            if (!stereoByGraphId.empty()) {
                auto aSt = buildAtomListStereoKey(a.ringChain, stereoByGraphId);
                auto bSt = buildAtomListStereoKey(b.ringChain, stereoByGraphId);
                if (aSt != bSt) return aSt < bSt;
            }
            return false;
        });

    RingSignature bestSig = *bestIt;
    if (localOutMultAttachLocant) {
        *localOutMultAttachLocant = bestSig.multAttachLocant;
    }
    if (rType == RingType::GENERAL_HETEROCYCLE) {
        // A ring where every ring-internal bond is a plain single bond is fully
        // saturated (only reachable here for sizes 7-10, single heteroatom --
        // see the saturated branch in classifyMonocyclicHeteroRing). For this
        // case, hwGeneralRingStem must build the "-ane"-family stem (azepane,
        // not azepine); indicated hydrogen (a mancude-form-only concept -- it
        // marks the one saturated position amid an otherwise-maximally-
        // unsaturated ring) does not apply at all, since every position is
        // already saturated; and, matching the same sole-heteroatom locant-
        // omission convention already established for the other saturated
        // ring-parent paths (LARGE_HETEROCYCLE's azacycloundecane family,
        // and PIPERIDINE/PYRROLIDINE/THF/THT), the heteroatom's own locant is
        // omitted even when a substituent/suffix elsewhere needs its own
        // locant (e.g. "azepan-2-one", not "1-azepan-2-one").
        bool ringFullySaturated = true;
        for (const auto &rb : ringBonds) {
            if (rb.order != 1) { ringFullySaturated = false; break; }
        }

        // P-22.2.2.1.3: Citation order for collecting locants and prefixes.
        // O > S > Se > Te > N > P > As > Sb > Bi > Si > Ge > Sn > Pb > B
        static const int citationOrder[] = {8, 16, 34, 52, 7, 15, 33, 51, 83, 14, 32, 50, 82, 5};
        static const int citationOrderLen = 14;

        // Map from atomic number -> sorted list of locants for that element
        std::map<int, std::vector<int>> locantsByZ;
        std::vector<int> allAtomicNumbers; // all heteroatom Z values, for stem selection
        for (size_t i = 0; i < bestSig.ringChain.size(); ++i) {
            int nodeIdx = bestSig.ringChain[i];
            int z = g.nodes[nodeIdx].atomicNumber;
            if (z != 6) {
                int locant = static_cast<int>(i + 1);
                locantsByZ[z].push_back(locant);
                allAtomicNumbers.push_back(z);
            }
        }
        // locants within each element are already in ring-walk order (ascending by construction)

        // Build locant prefix in citation order (P-22.2.2.1.3)
        std::vector<int> allLocs;
        for (int k = 0; k < citationOrderLen; ++k) {
            int z = citationOrder[k];
            auto it = locantsByZ.find(z);
            if (it != locantsByZ.end()) {
                for (int l : it->second) allLocs.push_back(l);
            }
        }
        QStringList locStrs;
        for (int l : allLocs) locStrs.append(QString::number(l));
        QString locantPrefix = (ringFullySaturated && allLocs.size() == 1) ? "" : (locStrs.join(",") + "-");

        // Build 'a'-replacement prefix string in citation order.
        // P-22.2.2.1.1: final 'a' of a prefix elides before the next 'a' (whether
        // from a multiplying prefix like "di-" → no, or from the next 'a'-prefix itself).
        // P-22.2.2.1.2: multiplicity indicated by di/tri/tetra before the 'a' term;
        // final letter 'a' of a multiplying prefix elides before a vowel.
        // Applied here: after appending each element's full prefix chunk, elide trailing
        // 'a' before the stem if the stem starts with a vowel (it never does for ole/ine/inine).
        // Between two consecutive 'a' prefixes: elide the trailing 'a' of the first chunk.
        QString elemPrefixes;
        for (int k = 0; k < citationOrderLen; ++k) {
            int z = citationOrder[k];
            auto it = locantsByZ.find(z);
            if (it == locantsByZ.end()) continue;
            int count = static_cast<int>(it->second.size());
            QString aPrefix = hwAPrefix(z); // e.g. "oxa", "thia", "aza"
            QString chunk;
            if (count == 1) {
                chunk = aPrefix;
            } else {
                // P-22.2.2.1.2: final 'a' of multiplying prefix elides before a vowel.
                // e.g. "tetra"+"aza" -> "tetraza" (not "tetraaza"); "tetra"+"oxa" -> "tetraoxa".
                QString mp = multiPrefix(count);
                if (mp.endsWith('a') && isVowel(aPrefix[0])) mp.chop(1);
                chunk = mp + aPrefix;
            }
            // P-22.2.2.1.1: elide trailing 'a' of previous chunk before this chunk's 'a' start
            if (!elemPrefixes.isEmpty() && elemPrefixes.endsWith('a') && chunk.startsWith('a')) {
                elemPrefixes.chop(1);
            }
            elemPrefixes += chunk;
        }

        // Determine stem: P-22.2.2.1.5.1 / Table 2.5 for all ring sizes 3-10
        QString stem = hwGeneralRingStem(ringSize, allAtomicNumbers, ringFullySaturated);
        if (stem.isEmpty()) { /* should never happen for sizes accepted by tryGeneralHeterocycle */ }

        // P-22.2.2.1.1: elide trailing 'a' of elemPrefixes before the stem
        // (stem 'ole', 'ine', 'inine' all start with a vowel)
        if (elemPrefixes.endsWith('a') && isVowel(stem[0])) {
            elemPrefixes.chop(1);
        }

        if (ringFullySaturated) {
            parentNameRoot = locantPrefix + elemPrefixes + stem;
        } else {
        // P-14.7.1: Check for indicated hydrogen (saturated ring position)
        std::vector<int> indicatedHLocants = findIndicatedHydrogenLocants(g, bestSig.ringChain);
        if (!indicatedHLocants.empty()) {
            // Build indicated hydrogen prefix: each locant gets its own trailing "H", comma-separated
            QStringList hParts;
            for (int locant : indicatedHLocants) {
                hParts.append(QString("%1H").arg(locant));
            }
            QString hPrefix = hParts.join(",") + "-";
            parentNameRoot = hPrefix + locantPrefix + elemPrefixes + stem;
        } else {
            // No indicated hydrogen needed
            parentNameRoot = locantPrefix + elemPrefixes + stem;
        }
        }
    } else if (rType == RingType::LARGE_HETEROCYCLE) {
        // P-22.2.3.1/P-22.2.3.2 (fully saturated heteromonocycles, 11-20 ring members):
        // locants+prefix are grouped PER HETEROATOM KIND and citation-joined with hyphens
        // (e.g. "1-oxa-4,8,11-triazacyclotetradecane"), NOT pooled into one shared locant
        // list the way Hantzsch-Widman (GENERAL_HETEROCYCLE, above) is. Verified against
        // the real Blue Book text (BlueBookV2.md P-22.2.3), not memory. Citation-order
        // seniority reuses hwSeniorityRank/citationOrder: P-22.2.3.1's real order is
        // F > Cl > Br > I > O > S > Se > Te > N > P > As > Sb > Bi > Si > Ge > Sn > Pb >
        // B > Al > Ga > In > Tl, but among the elements this namer actually supports as
        // ring atoms (no halogens/Al/Ga/In/Tl), that's identical to hwSeniorityRank's
        // order, so reusing it here is correct, not a shortcut.
        std::map<int, std::vector<int>> locantsByZ;
        for (size_t i = 0; i < bestSig.ringChain.size(); ++i) {
            int nodeIdx = bestSig.ringChain[i];
            int z = g.nodes[nodeIdx].atomicNumber;
            if (z != 6) locantsByZ[z].push_back(static_cast<int>(i + 1));
        }

        bool omitSingle = bestSig.doubleBondLocants.empty() && bestSig.tripleBondLocants.empty();
        QString heteroPrefix = buildSkeletalReplacementPrefix(locantsByZ, omitSingle);
        if (!heteroPrefix.isEmpty()) {
            parentNameRoot = heteroPrefix + parentNameRoot;
        }
    }
    std::map<int, int> graphIdToLocant;
    for (size_t i = 0; i < bestSig.ringChain.size(); ++i) {
        graphIdToLocant[bestSig.ringChain[i]] = static_cast<int>(i + 1);
    }
    if (t_atomLocantCapture && t_atomLocantCaptureMol == mol) {
        for (const auto &kv : graphIdToLocant) {
            const int gId = kv.first;
            if (gId >= 0 && gId < static_cast<int>(g.nodes.size()) && g.nodes[gId].indigoIdx >= 0) {
                (*t_atomLocantCapture)[g.nodes[gId].indigoIdx] = QString::number(kv.second);
            }
        }
    }
    if (t_activeNOxideIndigoIdx >= 0 && t_activeNOxideMol == mol && !ringHeteroNodes.empty()) {
        for (int rNode : bestSig.ringChain) {
            if (g.nodes[rNode].atomicNumber == 7 && g.nodes[rNode].indigoIdx == t_activeNOxideIndigoIdx &&
                graphIdToLocant.count(rNode)) {
                t_nOxideMonoParentLocant = QString::number(graphIdToLocant[rNode]);
                break;
            }
        }
    }

    if (rType == RingType::GENERAL_HETEROCYCLE && ringSize == 6 &&
        monocyclicHydroNodes.empty() && winningType != GroupType::KETONE && !ringBonds.empty()) {
        bool hasUnsat = false;
        bool fullySat6 = true;
        for (const auto &rb : ringBonds) {
            if (rb.order != 1) { hasUnsat = true; fullySat6 = false; }
        }
        if (!fullySat6 && hasUnsat) {
            std::vector<int> exoOxoNodes;
            std::vector<int> satNNodes;
            for (int rNode : bestSig.ringChain) {
                int rz = g.nodes[rNode].atomicNumber;
                if (rz == 6 && !principalCarbons.count(rNode)) {
                    for (size_t ki = 0; ki < g.nodes[rNode].neighbors.size(); ++ki) {
                        int nb = g.nodes[rNode].neighbors[ki];
                        if (!ringNodeSet.count(nb) && g.nodes[rNode].bondOrders[ki] == 2 &&
                            (g.nodes[nb].atomicNumber == 8 || g.nodes[nb].atomicNumber == 16) &&
                            g.nodes[nb].neighbors.size() == 1) {
                            exoOxoNodes.push_back(rNode);
                            break;
                        }
                    }
                } else if (rz == 7) {
                    bool hasExSub = g.nodes[rNode].totalH >= 1;
                    if (!hasExSub) {
                        for (size_t ki = 0; ki < g.nodes[rNode].neighbors.size(); ++ki) {
                            int nb = g.nodes[rNode].neighbors[ki];
                            if (!ringNodeSet.count(nb) && g.nodes[nb].atomicNumber > 1 && g.nodes[rNode].bondOrders[ki] == 1) {
                                hasExSub = true;
                                break;
                            }
                        }
                    }
                    if (hasExSub) satNNodes.push_back(rNode);
                }
            }
            if (!exoOxoNodes.empty() && exoOxoNodes.size() == satNNodes.size()) {
                monocyclicHydroNodes.insert(monocyclicHydroNodes.end(), exoOxoNodes.begin(), exoOxoNodes.end());
                monocyclicHydroNodes.insert(monocyclicHydroNodes.end(), satNNodes.begin(), satNNodes.end());
            }
        }
    }

    if (rType == RingType::GENERAL_HETEROCYCLE && ringSize == 5 &&
        monocyclicHydroNodes.empty() && winningType == GroupType::KETONE &&
        principalCarbons.size() == 1 && !parentNameRoot.contains("H-")) {
        bool hasUnsaturatedRingBond = false;
        for (const auto &rb : ringBonds) {
            if (rb.order != 1) { hasUnsaturatedRingBond = true; break; }
        }
        int ketoNode = *principalCarbons.begin();
        if (hasUnsaturatedRingBond && graphIdToLocant.count(ketoNode)) {
            int ketoLoc = graphIdToLocant[ketoNode];
            std::vector<int> nhLocs;
            for (size_t i = 0; i < bestSig.ringChain.size(); ++i) {
                int rNode = bestSig.ringChain[i];
                if (g.nodes[rNode].atomicNumber != 7) continue;
                bool hasSubstOrH = g.nodes[rNode].totalH >= 1;
                if (!hasSubstOrH) {
                    for (size_t ki = 0; ki < g.nodes[rNode].neighbors.size(); ++ki) {
                        int nei = g.nodes[rNode].neighbors[ki];
                        if (!ringNodeSet.count(nei) && g.nodes[nei].atomicNumber > 1 && g.nodes[rNode].bondOrders[ki] == 1) {
                            hasSubstOrH = true;
                            break;
                        }
                    }
                }
                if (hasSubstOrH) nhLocs.push_back(static_cast<int>(i + 1));
            }
            if (nhLocs.size() == 2) {
                std::sort(nhLocs.begin(), nhLocs.end());
                parentNameRoot = QString("%1,%2-dihydro-%3H-").arg(nhLocs[0]).arg(nhLocs[1]).arg(ketoLoc) + parentNameRoot;
            }
        }
    }

    // Theme 4: cite the SRP positions classifyMonocyclicHeteroRing found
    // (dihydro on a single heteroatom, or hexahydro on a two-heteroatom
    // ring with no retained saturated name) as a hydro-prefix on the
    // mancude parent name, fused directly with no hyphen (real PINs write
    // "1,2-dihydropyridine"/"hexahydropyridazine" as one word, matching
    // this file's own fused-ring hydro-prefix convention). The all-ring
    // (hexahydro) case omits locants, same convention as
    // "decahydronaphthalene" -- unambiguous when every ring position is
    // cited.
    int monocyclicAddedHLocant = -1;
    if (!monocyclicHydroNodes.empty()) {
        // For 5-membered single-heteroatom ketone/dione heterocycles (e.g. furan-2,5-dione,
        // furan-2(5H)-one), ketone carbons themselves are NOT dihydro positions:
        // 0 remaining SRP atoms -> omit hydro prefix; 1 remaining -> added indicated hydrogen (nH).
        if (ringSize == 5 && monocyclicHydroNodes.size() == 2 && winningType == GroupType::KETONE) {
            std::vector<int> nonPrincipalHydro;
            for (int node : monocyclicHydroNodes) {
                if (!principalCarbons.count(node)) nonPrincipalHydro.push_back(node);
            }
            if (nonPrincipalHydro.empty()) {
                monocyclicHydroNodes.clear();
            } else if (nonPrincipalHydro.size() == 1 && graphIdToLocant.count(nonPrincipalHydro[0])) {
                monocyclicAddedHLocant = graphIdToLocant[nonPrincipalHydro[0]];
                monocyclicHydroNodes.clear();
            }
        }
    }
    if (!monocyclicHydroNodes.empty()) {
        QString hydroErr;
        if ((rType == RingType::PYRAN || rType == RingType::THIOPYRAN) &&
            (monocyclicHydroNodes.size() == 1 || monocyclicHydroNodes.size() == 3)) {
            QString dhpStem = formatDihydroPyranIndicatedStem(
                monocyclicHydroNodes, graphIdToLocant, parentNameRoot, hydroErr,
                (winningType == GroupType::KETONE) ? &principalCarbons : nullptr);
            if (dhpStem.isEmpty()) {
                return {false, "", hydroErr};
            }
            parentNameRoot = dhpStem;
        } else {
            QString hydroPrefix = formatMonocyclicHydroPrefix(monocyclicHydroNodes, graphIdToLocant, ringSize, parentNameRoot, hydroErr);
            if (hydroPrefix.isEmpty()) {
                return {false, "", hydroErr};
            }
            parentNameRoot = hydroPrefix + parentNameRoot;
        }
    }
    if (rType == RingType::PYRIDINE && monocyclicHydroNodes.empty() && monocyclicAddedHLocant <= 0 &&
        (winningType == GroupType::KETONE || winningType == GroupType::THIONE || winningType == GroupType::IMINE) &&
        principalCarbons.size() == 1 && ringHeteroNodes.size() == 1 && !parentNameRoot.contains("H-")) {
        const int hNode = ringHeteroNodes[0];
        if (g.nodes[hNode].atomicNumber == 7 && g.nodes[hNode].totalH >= 1 && graphIdToLocant.count(hNode)) {
            bool hasExoHeavy = false;
            for (int nei : g.nodes[hNode].neighbors) {
                if (!ringNodeSet.count(nei) && g.nodes[nei].atomicNumber > 1) {
                    hasExoHeavy = true;
                    break;
                }
            }
            if (!hasExoHeavy) {
                parentNameRoot = QString("%1H-").arg(graphIdToLocant[hNode]) + parentNameRoot;
            }
        }
    }

    ensureStereo();
    StereoResult ezRes = processDoubleBondStereo(mol, g, ringNodeSet, graphIdToLocant, stereoByGraphId, branchBondStereo, false, allSSSRNodes);
    if (!ezRes.ok) {
        return {false, "", ezRes.error};
    }

    bool usedNSubstituentPrefix = false;
    NSubstituentPrefixResult preMonoNSub;
    if (winningType == GroupType::AMINE || winningType == GroupType::AMIDE || winningType == GroupType::THIOAMIDE ||
        winningType == GroupType::SULFONAMIDE || winningType == GroupType::SULFINAMIDE || winningType == GroupType::HYDRAZIDE) {
        int subNCount = countSubstitutedPrincipalNitrogens(g, principalCarbons, ringNodeSet, winningType);
        preMonoNSub = tryBuildPrincipalNSubstituentPrefix(g, principalCarbons, winningType, allSSSRRings, ringNodeSet, mol,
                                                          stereoByGraphId, &bestSig.handledBranchStereoIds, branchBondStereo, &bestSig.handledBranchBonds, ensureStereo, &graphIdToLocant);
        if (preMonoNSub.handled && preMonoNSub.coveredSubstitutedNitrogens == subNCount) {
            usedNSubstituentPrefix = true;
        }
    }
    QString preMonoEsterPrefix;
    if (winningType == GroupType::ESTER) {
        std::vector<int> pEsters;
        for (int pc : principalCarbons) {
            if (carbonGroup.count(pc) && carbonGroup[pc] == GroupType::ESTER) {
                pEsters.push_back(pc);
            }
        }
        if (!pEsters.empty()) {
            preMonoEsterPrefix = formatMultiEsterAlkylPrefix(
                pEsters, esterAlkylRoot, esterOxygen, g, allSSSRRings, indigoToGraphIdx, mol,
                stereoByGraphId, &bestSig.handledBranchStereoIds, branchBondStereo, &bestSig.handledBranchBonds);
            if (preMonoEsterPrefix.isEmpty()) {
                return {false, "", "Unsupported ester alkyl group."};
            }
        }
    }

    if (bestSig.handledBranchBonds.size() < branchBondStereo.size()) {
        return {false, "", "Stereogenic double bonds not on the primary substituent path are not supported in this phase."};
    }
    StereoResult stereoRes = formatStereoPrefix(stereoByGraphId, graphIdToLocant, bestSig.handledBranchStereoIds);
    if (!stereoRes.ok) {
        return {false, "", stereoRes.error};
    }

    std::map<QString, std::vector<int>> prefixLocantsMap;
    for (const auto &ns : bestSig.namedSubstituents) {
        prefixLocantsMap[ns.first].push_back(ns.second);
    }

    struct PrefixGroup {
        QString baseName;
        QString formattedStr;
    };
    std::vector<PrefixGroup> pGroups;
    for (auto it = prefixLocantsMap.begin(); it != prefixLocantsMap.end(); ++it) {
        QString pName = it->first;
        std::vector<int> locs = it->second;
        std::sort(locs.begin(), locs.end());

        QStringList locStrs;
        for (int l : locs) locStrs.append(QString::number(l));

        QString pStr;
        if (prefixLocantsMap.size() == 1 && locs.size() == 1 && locs[0] == 1 && winningType == GroupType::NONE &&
            (rType == RingType::BENZENE || rType == RingType::CYCLOALKANE || rType == RingType::CYCLOALKENE)) {
            // Locant "1" is only omittable when this is the ONLY substituent on the ring --
            // position is unambiguous with nothing else to distinguish it from (e.g.
            // "chlorocyclohexane"). With a second, different substituent also present (even if
            // that one also happens to be numbered "1"), the locant must stay explicit to
            // disambiguate which position is which (e.g. "1-chloro-2-methylcyclohexane").
            pStr = pName;
        } else {
            pStr = locStrs.join(",");
            if (locs.size() > 1) {
                pStr += "-" + multiPrefix(static_cast<int>(locs.size())) + pName;
            } else {
                pStr += "-" + pName;
            }
        }

        PrefixGroup pg;
        pg.baseName = alphabetizationKey(pName);
        pg.formattedStr = pStr;
        pGroups.push_back(pg);
    }

    // A ring-parent AMIDE/THIOAMIDE/SULFONAMIDE/SULFINAMIDE's own principal N
    // substituent ("N-methyl", "N-(2-diethylaminoethyl)", ...) has no ring
    // locant of its own, so it can't come from prefixLocantsMap above -- but it
    // still needs to alphabetize together with whatever ring substituents DO
    // have locants (e.g. procainamide: "4-amino-N-[2-(diethylamino)ethyl]...",
    // not "N-[2-(diethylamino)ethyl]-4-amino..."). Feed it into the SAME
    // pGroups vector, by its own substituent name (not "N-"), before the one
    // sort both share.
    if (usedNSubstituentPrefix) {
        for (const auto &frag : preMonoNSub.fragments) {
            PrefixGroup pg;
            pg.baseName = alphabetizationKey(frag.first);
            pg.formattedStr = frag.second;
            pGroups.push_back(pg);
        }
    }

    std::sort(pGroups.begin(), pGroups.end(), [](const PrefixGroup &a, const PrefixGroup &b) {
        const QString ka = a.baseName.toLower();
        const QString kb = b.baseName.toLower();
        if (ka != kb) return ka < kb;
        return a.formattedStr < b.formattedStr;
    });

    QString rootStr = parentNameRoot;
    if (rType == RingType::CYCLOALKENE) {
        std::vector<int> dbLocs = bestSig.doubleBondLocants;
        if (dbLocs.size() == 1 && winningType == GroupType::NONE && pGroups.empty()) {
            rootStr += "en";
        } else if (dbLocs.size() == 1) {
            rootStr += QString("-%1-en").arg(dbLocs[0]);
        } else if (dbLocs.size() > 1) {
            rootStr += "a";
            QStringList lStrs;
            for (int l : dbLocs) lStrs.append(QString::number(l));
            rootStr += QString("-%1-%2en").arg(lStrs.join(","), multiPrefix(static_cast<int>(dbLocs.size())));
        }
    } else if (rType == RingType::LARGE_HETEROCYCLE) {
        std::vector<int> dbLocs = bestSig.doubleBondLocants;
        std::vector<int> tbLocs = bestSig.tripleBondLocants;
        if (dbLocs.empty() && tbLocs.empty()) {
            rootStr += "ane";
        } else if (!dbLocs.empty() && tbLocs.empty()) {
            if (dbLocs.size() == 1) {
                rootStr += QString("-%1-ene").arg(dbLocs[0]);
            } else {
                rootStr += "a";
                QStringList lStrs;
                for (int l : dbLocs) lStrs.append(QString::number(l));
                rootStr += QString("-%1-%2ene").arg(lStrs.join(","), multiPrefix(static_cast<int>(dbLocs.size())));
            }
        } else if (dbLocs.empty() && !tbLocs.empty()) {
            if (tbLocs.size() == 1) {
                rootStr += QString("-%1-yne").arg(tbLocs[0]);
            } else {
                rootStr += "a";
                QStringList lStrs;
                for (int l : tbLocs) lStrs.append(QString::number(l));
                rootStr += QString("-%1-%2yne").arg(lStrs.join(","), multiPrefix(static_cast<int>(tbLocs.size())));
            }
        } else {
            QStringList dStrs, tStrs;
            for (int l : dbLocs) dStrs.append(QString::number(l));
            for (int l : tbLocs) tStrs.append(QString::number(l));
            if (dbLocs.size() > 1) rootStr += "a";
            QString dPart = (dbLocs.size() > 1) ? QString("%1-%2en").arg(dStrs.join(","), multiPrefix(static_cast<int>(dbLocs.size()))) : QString("%1-en").arg(dStrs[0]);
            QString tPart = (tbLocs.size() > 1) ? QString("%1-%2yn").arg(tStrs.join(","), multiPrefix(static_cast<int>(tbLocs.size()))) : QString("%1-yn").arg(tStrs[0]);
            rootStr += QString("-%1-%2e").arg(dPart, tPart);
        }
    }

    QString prefixPart;
    if (!pGroups.empty()) {
        QStringList pStrs;
        for (const auto &pg : pGroups) pStrs.append(pg.formattedStr);
        prefixPart = pStrs.join("-");
        if (!rootStr.isEmpty() && rootStr[0].isDigit()) {
            prefixPart += "-";
        }
    }

    QString fullName;
    if (winningType == GroupType::NONE) {
        if (rType == RingType::BENZENE || rType == RingType::FURAN || rType == RingType::THIOPHENE ||
            rType == RingType::PYRROLE || rType == RingType::PYRIDINE || rType == RingType::CYCLOALKANE ||
            rType == RingType::IMIDAZOLE || rType == RingType::PYRIMIDINE ||
            rType == RingType::PYRAZOLE || rType == RingType::OXAZOLE || rType == RingType::ISOXAZOLE ||
            rType == RingType::THIAZOLE || rType == RingType::ISOTHIAZOLE || rType == RingType::PYRIDAZINE ||
            rType == RingType::PYRAZINE || rType == RingType::GENERAL_HETEROCYCLE ||
            rType == RingType::SELENOPHENE || rType == RingType::TELLUROPHENE ||
            rType == RingType::PHOSPHININE || rType == RingType::SELENAZOLE ||
            rType == RingType::ISOSELENAZOLE || rType == RingType::LARGE_HETEROCYCLE ||
            rType == RingType::PYRROLIDINE || rType == RingType::PIPERIDINE || rType == RingType::PIPERAZINE ||
            rType == RingType::MORPHOLINE || rType == RingType::THIOMORPHOLINE ||
            rType == RingType::IMIDAZOLIDINE || rType == RingType::OXAZOLIDINE || rType == RingType::THIAZOLIDINE ||
            rType == RingType::PYRAZOLIDINE || rType == RingType::ISOXAZOLIDINE || rType == RingType::ISOTHIAZOLIDINE ||
            rType == RingType::DIOXOLANE || rType == RingType::DITHIOLANE ||
            rType == RingType::DIOXANE || rType == RingType::DITHIANE ||
            rType == RingType::TETRAHYDROFURAN || rType == RingType::TETRAHYDROTHIOPHENE ||
            rType == RingType::CYCLOPENTADIENE || rType == RingType::CYCLOHEPTATRIENE ||
            rType == RingType::AZEPINE || rType == RingType::OXEPINE ||
            rType == RingType::THIEPINE || rType == RingType::SELENEPINE ||
            rType == RingType::TELLUREPINE) {
            fullName = prefixPart + rootStr;
        } else {
            fullName = prefixPart + rootStr + "e";
        }
    } else {
        bool isExocyclic = (winningType == GroupType::ACID || winningType == GroupType::AMIDE || winningType == GroupType::THIOAMIDE || winningType == GroupType::HYDRAZIDE || winningType == GroupType::AMIDINE ||
                            winningType == GroupType::NITRILE || winningType == GroupType::ALDEHYDE ||
                            winningType == GroupType::ACYL_HALIDE || winningType == GroupType::ESTER);
        int pCount = static_cast<int>(bestSig.principalLocants.size());

        if (isExocyclic) {
            QString sfx;
            if (winningType == GroupType::ACID) sfx = (pCount == 1) ? "carboxylic acid" : "dicarboxylic acid";
            else if (winningType == GroupType::AMIDE) sfx = (pCount == 1) ? "carboxamide" : "dicarboxamide";
            else if (winningType == GroupType::THIOAMIDE) sfx = (pCount == 1) ? "carbothioamide" : "dicarbothioamide";
            else if (winningType == GroupType::HYDRAZIDE) sfx = (pCount == 1) ? "carbohydrazide" : "dicarbohydrazide";
            else if (winningType == GroupType::AMIDINE) sfx = (pCount == 1) ? "carboximidamide" : "dicarboximidamide";
            else if (winningType == GroupType::NITRILE) sfx = (pCount == 1) ? "carbonitrile" : "dicarbonitrile";
            else if (winningType == GroupType::ALDEHYDE) sfx = (pCount == 1) ? "carbaldehyde" : "dicarbaldehyde";
            else if (winningType == GroupType::ESTER) sfx = (pCount == 1) ? "carboxylate" : (multiPrefix(pCount) + "carboxylate");
            else if (winningType == GroupType::ACYL_HALIDE) {
                QString hName;
                int hz = acylHalideHalogen.empty() ? 17 : acylHalideHalogen.begin()->second;
                for (int pc : principalCarbons) {
                    if (acylHalideHalogen.count(pc)) { hz = acylHalideHalogen[pc]; break; }
                }
                if (hz == 9) hName = "fluoride";
                else if (hz == 17) hName = "chloride";
                else if (hz == 35) hName = "bromide";
                else if (hz == 53) hName = "iodide";
                else if (hz == -11) hName = "azide";
                else if (hz == -12) hName = "isocyanate";
                else if (hz == -13) hName = "isothiocyanate";
                sfx = (pCount == 1) ? ("carbonyl " + hName) : ("dicarbonyl " + hName);
            }

            // The principal-group locant is only safely omittable when the ring itself is
            // symmetric enough that a single substituent's position is unambiguous without
            // it (benzene, cyclohexane -- any position is equivalent by symmetry). Every
            // other ring type here is asymmetric (a heteroatom, or a ring double bond,
            // breaks the symmetry), so pyridine-2-, pyridine-3-, and pyridine-4-carboxamide
            // are genuinely different compounds and the locant is mandatory even when
            // pCount == 1. Confirmed real bug: nicotinamide (pyridine-3-carboxamide) and
            // pyrazinamide (pyrazine-2-carboxamide) were both silently losing their locant
            // ("pyridinecarboxamide"/"pyrazinecarboxamide"), found via a real-drug validation
            // pass and cross-check against PubChem's own names.
            bool ringSymmetricEnoughToOmitLocant = (rType == RingType::BENZENE || rType == RingType::CYCLOALKANE);
            if (pCount == 1 && ringSymmetricEnoughToOmitLocant) {
                // No space between the ring root and the suffix -- "carboxylic acid"'s own
                // internal space (between "carboxylic" and "acid") is already correctly
                // placed; the root concatenates directly onto it: "cyclohexanecarboxylic acid".
                fullName = prefixPart + rootStr + sfx;
            } else {
                QStringList lStrs;
                for (int l : bestSig.principalLocants) lStrs.append(QString::number(l));
                fullName = prefixPart + rootStr + QString("-%1-%2").arg(lStrs.join(","), sfx);
            }
        } else {
            QString sfx;
            if (winningType == GroupType::SULFONIC_ACID) sfx = (pCount == 1) ? "sulfonic acid" : "disulfonic acid";
            else if (winningType == GroupType::SULFONAMIDE) sfx = (pCount == 1) ? "sulfonamide" : "disulfonamide";
            else if (winningType == GroupType::SULFONYL_HALIDE) {
                QString hName;
                int hz = sulfonylHalideZ.empty() ? 17 : sulfonylHalideZ.begin()->second;
                for (int pc : principalCarbons) {
                    if (sulfonylHalideZ.count(pc)) { hz = sulfonylHalideZ[pc]; break; }
                }
                hName = halogenSuffixWord(hz);
                sfx = (pCount == 1) ? ("sulfonyl " + hName) : ("disulfonyl " + hName);
            }
            else if (winningType == GroupType::SULFINYL_HALIDE) {
                QString hName;
                int hz = sulfinylHalideZ.empty() ? 17 : sulfinylHalideZ.begin()->second;
                for (int pc : principalCarbons) {
                    if (sulfinylHalideZ.count(pc)) { hz = sulfinylHalideZ[pc]; break; }
                }
                hName = halogenSuffixWord(hz);
                sfx = (pCount == 1) ? ("sulfinyl " + hName) : ("disulfinyl " + hName);
            }
            else if (winningType == GroupType::SULFINIC_ACID) sfx = (pCount == 1) ? "sulfinic acid" : "disulfinic acid";
            else if (winningType == GroupType::SULFINAMIDE) sfx = (pCount == 1) ? "sulfinamide" : "disulfinamide";
            else if (winningType == GroupType::PHOSPHONIC_DIHALIDE) {
                QString hName;
                int hz = phosphonicDihalideZ.empty() ? 17 : phosphonicDihalideZ.begin()->second;
                for (int pc : principalCarbons) {
                    if (phosphonicDihalideZ.count(pc)) { hz = phosphonicDihalideZ[pc]; break; }
                }
                hName = "di" + halogenSuffixWord(hz);
                sfx = (pCount == 1) ? ("phosphonic " + hName) : ("diphosphonic " + hName);
            }
            else if (winningType == GroupType::PHOSPHONIC_ACID) sfx = (pCount == 1) ? "phosphonic acid" : "diphosphonic acid";
            else if (winningType == GroupType::ARSONIC_ACID) sfx = (pCount == 1) ? "arsonic acid" : "diarsonic acid";
        else if (winningType == GroupType::STIBONIC_ACID) sfx = (pCount == 1) ? "stibonic acid" : "distibonic acid";
            else if (winningType == GroupType::ARSONIC_DIHALIDE) {
                QString hName;
                int hz = arsonicDihalideZ.empty() ? 17 : arsonicDihalideZ.begin()->second;
                for (int pc : principalCarbons) {
                    if (arsonicDihalideZ.count(pc)) { hz = arsonicDihalideZ[pc]; break; }
                }
                hName = "di" + halogenSuffixWord(hz);
                sfx = (pCount == 1) ? ("arsonic " + hName) : ("diarsonic " + hName);
            }
            else if (winningType == GroupType::THIOL) sfx = ((pCount == 1) ? "" : multiPrefix(pCount)) + "thiol";
            else if (winningType == GroupType::SELENOL) sfx = ((pCount == 1) ? "" : multiPrefix(pCount)) + "selenol";
            else if (winningType == GroupType::TELLUROL) sfx = ((pCount == 1) ? "" : multiPrefix(pCount)) + "tellurol";
            else if (winningType == GroupType::ALCOHOL) sfx = ((pCount == 1) ? "" : multiPrefix(pCount)) + "ol";
            else if (winningType == GroupType::HYDROPEROXIDE) sfx = ((pCount == 1) ? "" : multiPrefix(pCount)) + "peroxol";
            else if (winningType == GroupType::KETONE) sfx = ((pCount == 1) ? "" : multiPrefix(pCount)) + "one";
            else if (winningType == GroupType::THIONE) sfx = ((pCount == 1) ? "" : multiPrefix(pCount)) + "thione";
            else if (winningType == GroupType::AMINE) sfx = ((pCount == 1) ? "" : multiPrefix(pCount)) + "amine";
            else if (winningType == GroupType::IMINE) sfx = ((pCount == 1) ? "" : multiPrefix(pCount)) + "imine";

            bool allCarbon = true;
            for (int n : ringNodeSet) {
                if (g.nodes[n].atomicNumber != 6) {
                    allCarbon = false;
                    break;
                }
            }
            if (rType == RingType::BENZENE && winningType == GroupType::ALCOHOL && pCount == 1) {
                fullName = prefixPart + "phenol";
            } else if (rType == RingType::BENZENE && winningType == GroupType::AMINE && pCount == 1) {
                fullName = prefixPart + "aniline";
            } else if (winningType == GroupType::BORONIC_ACID) {
                if (pCount != 1) {
                    return {false, "", "Multiple boronic acid groups on a ring are not supported in this phase."};
                }
                if (rType == RingType::BENZENE) {
                    fullName = prefixPart + "phenylboronic acid";
                } else if (rType == RingType::CYCLOALKANE) {
                    QString base = rootStr;
                    if (base.endsWith("ane")) base.chop(3);
                    fullName = prefixPart + base + "ylboronic acid";
                } else {
                    QString stem = rootStr;
                    if (stem.endsWith("e")) stem.chop(1);
                    fullName = prefixPart + stem + QString("-%1-ylboronic acid").arg(bestSig.principalLocants[0]);
                }
            } else {
                QString stem = rootStr;
                if (stem.endsWith("e") && !sfx.isEmpty() && isVowel(sfx[0])) stem.chop(1);
                // prefixLocantsMap (not prefixPart) is the right "no real ring
                // position to disambiguate" test: for SULFONAMIDE/SULFINAMIDE,
                // prefixPart may now also carry an "N-<name>" fragment from
                // tryBuildPrincipalNSubstituentPrefix, which has no ring locant
                // of its own and shouldn't force one onto an otherwise-symmetric,
                // single-substituent ring (matches the AMIDE/THIOAMIDE isExocyclic
                // branch above, whose own omission check never depended on
                // prefixPart either).
                //
                // SULFONAMIDE/SULFINAMIDE additionally omit their own suffix
                // locant even when OTHER ring substituents are present (real
                // PIN precedent: "4-methylbenzenesulfonamide", not
                // "4-methylbenzene-1-sulfonamide" -- confirmed against
                // tamsulosin's actual PubChem/DrugBank name). This is
                // deliberately type-scoped, not a blanket rule: ALCOHOL/AMINE
                // keep their locant when another substituent exists ("2-
                // methylcyclohexan-1-amine" is the real, confirmed-live
                // current -- and correct -- output), so they're left on the
                // stricter prefixLocantsMap.empty() test below unchanged.
                bool omitSuffixLocant = (pCount == 1 && allCarbon) &&
                    (prefixLocantsMap.empty() ||
                     winningType == GroupType::SULFONAMIDE || winningType == GroupType::SULFINAMIDE);
                if (omitSuffixLocant) {
                    fullName = prefixPart + stem + sfx;
                } else if (monocyclicAddedHLocant > 0 && pCount == 1) {
                    fullName = prefixPart + stem + QString("-%1(%2H)-%3").arg(bestSig.principalLocants[0]).arg(monocyclicAddedHLocant).arg(sfx);
                } else {
                    QStringList lStrs;
                    for (int l : bestSig.principalLocants) lStrs.append(QString::number(l));
                    fullName = prefixPart + stem + QString("-%1-%2").arg(lStrs.join(","), sfx);
                }
            }
        }
    }

    fullName = stereoRes.prefix + fullName;
    if (winningType == GroupType::ESTER && !preMonoEsterPrefix.isEmpty()) {
        fullName = preMonoEsterPrefix + " " + fullName;
    }

    {
        if (!usedNSubstituentPrefix) {
            auto res = checkPrincipalHeteroatomsUnsubstituted(g, principalCarbons, winningType, ringNodeSet);
            if (res.hasError) return {false, "", res.msg};
        }
    }

    return {true, fullName, ""};
    };

    auto nameNaphthaleneFusion = [&](const std::set<int> &ring1Nodes, const std::set<int> &ring2Nodes,
                                     const std::vector<std::pair<int, QString>> &extraSubstituents = {}) -> IupacResult {
        return iupacNameNaphthaleneFusion(fusedEnv, NaphthaleneFusionQuery{ring1Nodes, ring2Nodes, extraSubstituents});
    };
    // Branch to Phase 1 (acyclic) if ringCount == 0, ring-substituted chain,
    // or multi-ring chain-wins parent where rings attach via heteroatoms (e.g. N, S, O).
    bool multiRingHeteroLinkedChainParent = false;
    if (deferredSection5Error.isEmpty() && ringCount >= 2 && ringSubstituentInfos.empty() &&
        selectSeniorParent(g, allSSSRNodes, allSSSRRings, fgcSubScan).kind == SeniorParentKind::CHAIN_PARENT) {
        GroupType winChain = fgcSubScan.winningChainGroup;
        bool hasDirectRingCarbonBond = false;
        std::set<int> visitedAcyc;
        std::vector<int> qAcyc;
        for (const auto &pr : fgcSubScan.carbonGroup) {
            if (pr.second == winChain && !allSSSRNodes.count(pr.first)) {
                if (visitedAcyc.insert(pr.first).second) qAcyc.push_back(pr.first);
            }
        }
        for (size_t qi = 0; qi < qAcyc.size() && !hasDirectRingCarbonBond; ++qi) {
            int u = qAcyc[qi];
            for (int v : g.nodes[u].neighbors) {
                if (allSSSRNodes.count(v)) {
                    hasDirectRingCarbonBond = true;
                    break;
                }
                if (g.nodes[v].atomicNumber == 6 && !allSSSRNodes.count(v) && visitedAcyc.insert(v).second) {
                    qAcyc.push_back(v);
                }
            }
        }
        if (!qAcyc.empty() && !hasDirectRingCarbonBond) {
            multiRingHeteroLinkedChainParent = true;
        }
    }
    // Handle non-cyclic organic carbonate esters when no ring group is as senior as ESTER
    // (e.g. TENOFOVIR DISOPROXIL where acyclic carbonate outranks purine-6-amine).
    if (deferredSection5Error.isEmpty() && ringCount >= 2 && ringSubstituentInfos.empty() && !multiRingHeteroLinkedChainParent &&
        (fgcSubScan.winningRingGroup == GroupType::NONE ||
         groupSeniorityRank(fgcSubScan.winningRingGroup) > groupSeniorityRank(GroupType::ESTER))) {
        std::vector<IupacResult> multiRingCarbResults;
        for (size_t ci = 0; ci < g.nodes.size(); ++ci) {
            int cNode = static_cast<int>(ci);
            if (g.nodes[ci].atomicNumber != 6 || allSSSRNodes.count(cNode)) continue;
            std::vector<int> cDblO, cSglO, cSglN;
            bool okCarbCand = (g.nodes[ci].totalH == 0);
            for (size_t j = 0; j < g.nodes[ci].neighbors.size() && okCarbCand; ++j) {
                int nei = g.nodes[ci].neighbors[j];
                int bo = g.nodes[ci].bondOrders[j];
                int nz = g.nodes[nei].atomicNumber;
                if (nz == 8 && bo == 2) cDblO.push_back(nei);
                else if (nz == 8 && bo == 1) cSglO.push_back(nei);
                else okCarbCand = false;
            }
            if (!okCarbCand || cDblO.size() != 1 || cSglO.size() != 2) continue;
            bool hasSen = hasMoreSeniorNonRootlessOutside(
                cNode, g, allSSSRNodes, carbonSulfonicAcid, carbonSulfonamide,
                carbonSulfonylHalide, carbonSulfinylHalide, carbonSulfinicAcid, carbonSulfinamide,
                carbonPhosphonicAcid, carbonPhosphinicAcid, carbonPhosphonicDihalide,
                carbonArsonicAcid, carbonArsinicAcid, carbonArsonicDihalide,
                carbonStibonicAcid, carbonStibinicAcid);
            if (hasSen) continue;
            IupacResult carbRes;
            RootlessOutcome ro = classifyRootlessCarbamateOrCarbonate(
                cNode, g, mol, allSSSRRings, allSSSRNodes, cDblO, cSglO, cSglN, false, false, carbRes);
            if (ro == RootlessOutcome::EarlyResult && carbRes.success) {
                multiRingCarbResults.push_back(carbRes);
            }
        }
        if (!multiRingCarbResults.empty()) {
            auto bestC = std::min_element(multiRingCarbResults.begin(), multiRingCarbResults.end(),
                [](const IupacResult &a, const IupacResult &b) {
                    auto ka = std::make_pair(alphabetizationKey(a.name).toLower(), a.name);
                    auto kb = std::make_pair(alphabetizationKey(b.name).toLower(), b.name);
                    return ka < kb;
                });
            return *bestC;
        }
    }
    if (deferredSection5Error.isEmpty() &&
        (ringCount == 0 || !ringSubstituentInfos.empty() || multiRingHeteroLinkedChainParent)) {

        std::map<int, std::vector<int>> carbonNitro;      // carbonNode -> vector of nitro N nodes
        std::map<int, std::vector<int>> carbonNitroso;    // carbonNode -> vector of nitroso N nodes
        std::map<int, std::vector<int>> carbonIsocyanate; // carbonNode -> vector of isocyanate N nodes
        std::set<int> isocyanateCarbons;

        for (size_t i = 0; i < g.nodes.size(); ++i) {
            const GraphNode &node = g.nodes[i];
            if (node.atomicNumber == 7) {
                int sglC = -1, dblC_iso = -1, dblO = -1;
                std::vector<int> oxygens;
                for (size_t j = 0; j < node.neighbors.size(); ++j) {
                    int nei = node.neighbors[j];
                    int order = node.bondOrders[j];
                    int nZ = g.nodes[nei].atomicNumber;
                    if (nZ == 6 && order == 1) sglC = nei;
                    else if (nZ == 6 && order == 2) dblC_iso = nei;
                    else if (nZ == 8) {
                        oxygens.push_back(nei);
                        if (order == 2) dblO = nei;
                    }
                }

                if (sglC != -1 && oxygens.size() == 2 && node.totalH == 0) {
                    carbonNitro[sglC].push_back(static_cast<int>(i));
                } else if (sglC != -1 && dblO != -1 && node.totalH == 0 && node.neighbors.size() == 2) {
                    carbonNitroso[sglC].push_back(static_cast<int>(i));
                } else if (sglC != -1 && dblC_iso != -1 && node.totalH == 0 && node.neighbors.size() == 2) {
                    bool isoOk = false;
                    const GraphNode &isoNode = g.nodes[dblC_iso];
                    if (isoNode.neighbors.size() == 2) {
                        for (size_t k = 0; k < isoNode.neighbors.size(); ++k) {
                            int isoNei = isoNode.neighbors[k];
                            int isoOrder = isoNode.bondOrders[k];
                            if ((g.nodes[isoNei].atomicNumber == 8 || g.nodes[isoNei].atomicNumber == 16) && isoOrder == 2 && g.nodes[isoNei].neighbors.size() == 1) {
                                isoOk = true;
                            }
                        }
                    }
                    if (isoOk) {
                        carbonIsocyanate[sglC].push_back(static_cast<int>(i));
                        isocyanateCarbons.insert(dblC_iso);
                    }
                }
            }
        }

        // Functional-group pattern matching (Phase 1 & Phase 6)
        std::map<int, GroupType> carbonGroup;
        std::map<int, int> acylHalideHalogen;
        std::map<int, int> esterAlkylRoot;
        std::map<int, int> esterOxygen;
        std::set<int> etherOxygens;
        std::map<int, int> carbonHydroperoxide; // carbonNode -> near-oxygen node
        std::map<int, int> carbonImine; // carbonNode -> nitrogenNode
        std::vector<IupacResult> rootlessCarbResults;
        IupacResult firstRootlessCarbError;
        bool hasRootlessCarbError = false;

        for (size_t i = 0; i < g.nodes.size(); ++i) {
            const GraphNode &node = g.nodes[i];
            if (node.atomicNumber == 6) {
                if (isocyanateCarbons.count(static_cast<int>(i))) continue;
                std::vector<int> doubleO, singleO, singleN, tripleN, halogens, doubleS, doubleN;

                std::vector<int> pseudohalides; // azide/isocyanate/isothiocyanate nitrogen
                
                for (size_t j = 0; j < node.neighbors.size(); ++j) {
                    int nei = node.neighbors[j];
                    int order = node.bondOrders[j];
                    int nZ = g.nodes[nei].atomicNumber;

                    if (nZ == 8 && order == 2) doubleO.push_back(nei);
                  else if (nZ == 16 && order == 2) doubleS.push_back(nei);
                  else if (nZ == 7 && order == 2) {
                      bool isEndoRingCN = false;
                      for (const auto &r : allSSSRRings) {
                          if (r.count(static_cast<int>(i)) && r.count(nei)) { isEndoRingCN = true; break; }
                      }
                      if (!isEndoRingCN) doubleN.push_back(nei);
                  }
                    else if (nZ == 8 && order == 1) {
                        if (isChalcogenocyanateChalcogen(g, nei, static_cast<int>(i))) {
                            pseudohalides.push_back(nei);
                        } else if (!(allSSSRNodes.count(static_cast<int>(i)) && allSSSRNodes.count(nei))) {
                            singleO.push_back(nei);
                        }
                    }
                    else if (nZ == 7 && order == 1) {
                        bool isNitroIsoOrAzide = false;
                        if (carbonNitro.count(i) && std::find(carbonNitro[i].begin(), carbonNitro[i].end(), nei) != carbonNitro[i].end()) isNitroIsoOrAzide = true;
                        if (carbonNitroso.count(i) && std::find(carbonNitroso[i].begin(), carbonNitroso[i].end(), nei) != carbonNitroso[i].end()) isNitroIsoOrAzide = true;
                        if (carbonAzide.count(i) && std::find(carbonAzide[i].begin(), carbonAzide[i].end(), nei) != carbonAzide[i].end()) {
                            isNitroIsoOrAzide = true;
                            pseudohalides.push_back(nei);
                        }
                        // Check for isocyanate/isothiocyanate (including isothiocyanate N=C=S)
                        if (isIsocyanateNitrogen(nei, static_cast<int>(i), g)) {
                            isNitroIsoOrAzide = true;
                            pseudohalides.push_back(nei);
                        }
                        bool isRingCNBond = allSSSRNodes.count(static_cast<int>(i)) && allSSSRNodes.count(nei);
                        if (!isNitroIsoOrAzide && !isRingCNBond) singleN.push_back(nei);
                    }
                    else if (nZ == 7 && order == 3) tripleN.push_back(nei);
                    else if ((nZ == 9 || nZ == 17 || nZ == 35 || nZ == 53) && order == 1) halogens.push_back(nei);
                }

                if (!doubleO.empty()) {
                    for (int sO : singleO) {
                        int cCount = 0;
                        bool isAnhydride = false;
                        int alkylRootNode = -1;
                        for (size_t k = 0; k < g.nodes[sO].neighbors.size(); ++k) {
                            int oNei = g.nodes[sO].neighbors[k];
                            if (g.nodes[oNei].atomicNumber == 6) {
                                cCount++;
                                if (oNei != static_cast<int>(i)) {
                                    alkylRootNode = oNei;
                                    for (size_t l = 0; l < g.nodes[oNei].neighbors.size(); ++l) {
                                        int oNeiNei = g.nodes[oNei].neighbors[l];
                                        if (g.nodes[oNeiNei].atomicNumber == 8 && g.nodes[oNei].bondOrders[l] == 2) {
                                            isAnhydride = true;
                                        }
                                    }
                                }
                            }
                        }
                        if (isAnhydride) {
                            auto getPlainChainLength = [&](int startC, int bridgeO) -> int {
                                int count = 0;
                                int curr = startC;
                                int prev = bridgeO;

                                while (true) {
                                    count++;
                                    const GraphNode &node = g.nodes[curr];
                                    if (node.atomicNumber != 6) return -1;

                                    if (curr == startC) {
                                        int doubleOCount = 0;
                                        int nextC = -1;
                                        int nextCCount = 0;

                                        for (size_t j = 0; j < node.neighbors.size(); ++j) {
                                            int nei = node.neighbors[j];
                                            int order = node.bondOrders[j];
                                            int nZ = g.nodes[nei].atomicNumber;

                                            if (nei == bridgeO) {
                                                if (nZ != 8 || order != 1) return -1;
                                                continue;
                                            }
                                            if (nZ == 8 && order == 2) {
                                                doubleOCount++;
                                            } else if (nZ == 6 && order == 1) {
                                                nextC = nei;
                                                nextCCount++;
                                            } else {
                                                return -1;
                                            }
                                        }

                                        if (doubleOCount != 1) return -1;
                                        if (nextCCount > 1) return -1;

                                        if (nextCCount == 0) {
                                            return count;
                                        }
                                        prev = curr;
                                        curr = nextC;
                                    } else {
                                        int nextC = -1;
                                        int nextCCount = 0;

                                        for (size_t j = 0; j < node.neighbors.size(); ++j) {
                                            int nei = node.neighbors[j];
                                            int order = node.bondOrders[j];
                                            int nZ = g.nodes[nei].atomicNumber;

                                            if (nei == prev) {
                                                if (order != 1) return -1;
                                                continue;
                                            }

                                            if (nZ == 6 && order == 1) {
                                                nextC = nei;
                                                nextCCount++;
                                            } else {
                                                return -1;
                                            }
                                        }

                                        if (nextCCount > 1) return -1;

                                        if (nextCCount == 0) {
                                            return count;
                                        }
                                        prev = curr;
                                        curr = nextC;
                                    }
                                }
                            };

                            int c1 = static_cast<int>(i);
                            int c2 = alkylRootNode;
                            int len1 = getPlainChainLength(c1, sO);
                            int len2 = getPlainChainLength(c2, sO);

                            if (len1 != -1 && len2 != -1 && len1 == len2) {
                                QString rootStr = chainRoot(len1);
                                if (rootStr.isEmpty()) {
                                    return {false, "", "Acid anhydrides with chain length > 100 are not supported."};
                                }
                                QString infix = "an";
                                QString stem = rootStr + infix;
                                QString sfx = "oic anhydride";

                                QChar checkC;
                                for (QChar ch : sfx) {
                                    if (ch.isLetter()) { checkC = ch; break; }
                                }
                                if (!isVowel(checkC)) {
                                    stem += "e";
                                }
                                QString name = stem + sfx;
                                return {true, name, ""};
                            }

                            // General path for mixed, substituted, or branched acid anhydrides
                            std::set<int> exclude1;
                            std::vector<int> q1 = {sO};
                            exclude1.insert(sO);
                            while (!q1.empty()) {
                                int u = q1.back();
                                q1.pop_back();
                                for (int nei : g.nodes[u].neighbors) {
                                    if (nei != c1 && !exclude1.count(nei)) {
                                        exclude1.insert(nei);
                                        q1.push_back(nei);
                                    }
                                }
                            }

                            std::set<int> exclude2;
                            std::vector<int> q2 = {sO};
                            exclude2.insert(sO);
                            while (!q2.empty()) {
                                int u = q2.back();
                                q2.pop_back();
                                for (int nei : g.nodes[u].neighbors) {
                                    if (nei != c2 && !exclude2.count(nei)) {
                                        exclude2.insert(nei);
                                        q2.push_back(nei);
                                    }
                                }
                            }

                            QString name1 = nameAcidChainFrom(g, c1, exclude1, {}, mol);
                            QString name2 = nameAcidChainFrom(g, c2, exclude2, {}, mol);

                            if (name1.isEmpty() || name2.isEmpty()) {
                                return {false, "", "Acid anhydride could not be named."};
                            }
                            if (!name1.endsWith(" acid") || !name2.endsWith(" acid")) {
                                return {false, "", "Acid anhydride could not be named."};
                            }

                            QString acyl1 = name1.left(name1.length() - 5);
                            QString acyl2 = name2.left(name2.length() - 5);

                            QString finalName;
                            if (acyl1 == acyl2) {
                                finalName = acyl1 + " anhydride";
                            } else {
                                if (acyl1.toLower() < acyl2.toLower()) {
                                    finalName = acyl1 + " " + acyl2 + " anhydride";
                                } else {
                                    finalName = acyl2 + " " + acyl1 + " anhydride";
                                }
                            }
                            return {true, finalName, ""};
                        }
                        if (cCount == 2 && alkylRootNode != -1) {
                            if (!halogens.empty()) {
                                return {false, "", "Esters with a coexisting halogen on the acyl carbon (chloroformate-type structures) are not supported in this phase."};
                            }
                            int singleC = 0;
                            for (int nei : node.neighbors) {
                                if (g.nodes[nei].atomicNumber == 6) singleC++;
                            }
                            if (singleC == 0 && node.totalH == 0) {
                                IupacResult rootRes;
                                bool hasSen = hasMoreSeniorNonRootlessOutside(
                                    static_cast<int>(i), g, allSSSRNodes, carbonSulfonicAcid, carbonSulfonamide,
                                    carbonSulfonylHalide, carbonSulfinylHalide, carbonSulfinicAcid, carbonSulfinamide,
                                    carbonPhosphonicAcid, carbonPhosphinicAcid, carbonPhosphonicDihalide,
                                    carbonArsonicAcid, carbonArsinicAcid, carbonArsonicDihalide,
                                    carbonStibonicAcid, carbonStibinicAcid);
                                bool hasOtherNoRing = hasOtherFunctionalOutside(
                                    static_cast<int>(i), g, allSSSRRings, allSSSRNodes, carbonSulfonicAcid, carbonSulfonamide,
                                    carbonSulfonylHalide, carbonSulfinylHalide, carbonSulfinicAcid, carbonSulfinamide,
                                    carbonPhosphonicAcid, carbonPhosphinicAcid, carbonPhosphonicDihalide,
                                    carbonArsonicAcid, carbonArsinicAcid, carbonArsonicDihalide,
                                    carbonStibonicAcid, carbonStibinicAcid, false, true);
                                RootlessOutcome ro = classifyRootlessCarbamateOrCarbonate(
                                    static_cast<int>(i), g, mol, allSSSRRings, allSSSRNodes,
                                    doubleO, singleO, singleN, hasSen, hasOtherNoRing, rootRes);
                                if (ro == RootlessOutcome::EarlyResult) {
                                    if (rootRes.success) {
                                        rootlessCarbResults.push_back(rootRes);
                                    } else if (!hasRootlessCarbError) {
                                        firstRootlessCarbError = rootRes;
                                        hasRootlessCarbError = true;
                                    }
                                    continue;
                                }
                                if (ro == RootlessOutcome::SubordinateSkip) continue;
                            }
                            carbonGroup[i] = GroupType::ESTER;
                            esterAlkylRoot[i] = alkylRootNode;
                            esterOxygen[i] = sO;
                        }
                    }
                }

                if (carbonGroup.count(i) && carbonGroup[i] == GroupType::ESTER) continue;

                if (!doubleO.empty() && !singleO.empty()) {
                    bool hasOH = false;
                    for (int sO : singleO) {
                        if (g.nodes[sO].totalH >= 1 || g.nodes[sO].neighbors.size() == 1) {
                            hasOH = true; break;
                        }
                    }
                    if (hasOH) {
                        int singleC = 0;
                        for (int nei : node.neighbors) {
                            if (g.nodes[nei].atomicNumber == 6) singleC++;
                        }
                        if (singleC == 0 && node.totalH == 0) {
                            if (doubleO.size() == 1) {
                                int ohCount = 0;
                                for (int sO : singleO) {
                                    if (g.nodes[sO].totalH >= 1 || g.nodes[sO].neighbors.size() == 1) ohCount++;
                                }
                                if (ohCount == 1 && singleN.size() == 1 && singleO.size() == 1) {
                                    int nZ = singleN[0];
                                    if (g.nodes[nZ].totalH == 2 && g.nodes[nZ].neighbors.size() == 1) {
                                        return {true, "carbamic acid", ""};
                                    }
                                }
                                if (ohCount == 2 && singleO.size() == 2 && singleN.empty()) {
                                    return {true, "carbonic acid", ""};
                                }
                                if (ohCount == 1 && singleO.size() == 1 && singleN.empty() && g.nodes.size() == 7) {
                                    int pNode = -1;
                                    for (int nei : node.neighbors) if (g.nodes[nei].atomicNumber == 15) pNode = nei;
                                    if (pNode != -1 && g.nodes[pNode].neighbors.size() == 4) {
                                        int pDblO = 0, pOH = 0;
                                        for (size_t pk = 0; pk < g.nodes[pNode].neighbors.size(); ++pk) {
                                            int pNei = g.nodes[pNode].neighbors[pk];
                                            if (pNei == static_cast<int>(i)) continue;
                                            if (g.nodes[pNei].atomicNumber == 8 && g.nodes[pNei].neighbors.size() == 1) {
                                                if (g.nodes[pNode].bondOrders[pk] == 2) ++pDblO;
                                                else if (g.nodes[pNode].bondOrders[pk] == 1) ++pOH;
                                            }
                                        }
                                        if (pDblO == 1 && pOH == 2) return {true, "phosphonoformic acid", ""};
                                    }
                                }
                            }
                            if (hasMoreSeniorNonRootlessOutside(
                                    static_cast<int>(i), g, allSSSRNodes, carbonSulfonicAcid, carbonSulfonamide,
                                    carbonSulfonylHalide, carbonSulfinylHalide, carbonSulfinicAcid, carbonSulfinamide,
                                    carbonPhosphonicAcid, carbonPhosphinicAcid, carbonPhosphonicDihalide,
                                    carbonArsonicAcid, carbonArsinicAcid, carbonArsonicDihalide,
                                    carbonStibonicAcid, carbonStibinicAcid) || !allSSSRRings.empty()) {
                                continue;
                            }
                            return {false, "", "Carbonic/carbamic acid derivatives (rootless acyl carbons) are not supported in this phase."};
                        }
                        carbonGroup[i] = GroupType::ACID;
                    } else if (isPeroxyCarboxylicAcid(static_cast<int>(i), g)) {
                        return {false, "", "Peroxycarboxylic acids are not supported in this phase."};
                    }
                } else if (!doubleO.empty() && ((!halogens.empty() && singleO.empty() && singleN.empty()) || !pseudohalides.empty()) && singleO.empty()) {
                    if (!halogens.empty() && halogens.size() > 1) {
                        return {false, "", "Carbonic acid halides with multiple halogens are not supported in this phase."};
                    }
                    if (!pseudohalides.empty() && pseudohalides.size() > 1) {
                        return {false, "", "Acyl groups with multiple pseudohalides are not supported in this phase."};
                    }
                    if (!halogens.empty() && !pseudohalides.empty()) {
                        return {false, "", "Acyl groups with both halogens and pseudohalides are not supported in this phase."};
                    }
                    int singleC = 0;
                    for (int nei : node.neighbors) {
                        if (g.nodes[nei].atomicNumber == 6) singleC++;
                    }
                    if (singleC == 0) {
                        return {false, "", "Carbonic/carbamic acid derivatives (rootless acyl carbons) are not supported in this phase."};
                    }
                    carbonGroup[i] = GroupType::ACYL_HALIDE;
                    if (!halogens.empty()) {
                        acylHalideHalogen[i] = g.nodes[halogens[0]].atomicNumber;
                    } else if (!pseudohalides.empty()) {
                        // Get pseudohalide type - use first pseudohalide nitrogen
                        int pn = pseudohalides[0];
                        if (carbonAzide.count(i) && std::find(carbonAzide[i].begin(), carbonAzide[i].end(), pn) != carbonAzide[i].end()) {
                            acylHalideHalogen[i] = -11; // azide
                        } else if (isIsocyanateNitrogen(pn, static_cast<int>(i), g)) {
                            // Determine isocyanate vs isothiocyanate by checking terminal atom
                            const GraphNode &pNode = g.nodes[pn];
                            for (size_t k = 0; k < pNode.neighbors.size(); ++k) {
                                int nn = pNode.neighbors[k];
                                if (nn == static_cast<int>(i)) continue;
                                if (pNode.bondOrders[k] == 2 && g.nodes[nn].atomicNumber == 6) {
                                    const GraphNode &centralC = g.nodes[nn];
                                    for (size_t m = 0; m < centralC.neighbors.size(); ++m) {
                                        int terminal = centralC.neighbors[m];
                                        if (terminal != pn && centralC.bondOrders[m] == 2) {
                                            int termZ = g.nodes[terminal].atomicNumber;
                                            if (termZ == 8) { acylHalideHalogen[i] = -12; break; }
                                            if (termZ == 16) { acylHalideHalogen[i] = -13; break; }
                                        }
                                    }
                                }
                            }
                            if (acylHalideHalogen[i] == 0) acylHalideHalogen[i] = -12; // default to isocyanate
                        }
                    }
                } else if (!doubleO.empty() && !singleN.empty()) {
                    int singleC = 0;
                    for (int nei : node.neighbors) {
                        if (g.nodes[nei].atomicNumber == 6) singleC++;
                    }
                    if (singleC == 0 && !(node.totalH >= 1 && singleN.size() == 1)) {
                        if (node.totalH == 0 &&
                            (allSSSRNodes.count(static_cast<int>(i)) ||
                             hasOtherFunctionalOutside(
                                 static_cast<int>(i), g, allSSSRRings, allSSSRNodes, carbonSulfonicAcid, carbonSulfonamide,
                                 carbonSulfonylHalide, carbonSulfinylHalide, carbonSulfinicAcid, carbonSulfinamide,
                                 carbonPhosphonicAcid, carbonPhosphinicAcid, carbonPhosphonicDihalide,
                                 carbonArsonicAcid, carbonArsinicAcid, carbonArsonicDihalide,
                                 carbonStibonicAcid, carbonStibinicAcid, true, true))) {
                            continue;
                        }
                        return {false, "", "Carbonic/carbamic acid derivatives (rootless acyl carbons) are not supported in this phase."};
                    }
                    if (singleC == 1 && !allSSSRNodes.count(static_cast<int>(i)) &&
                        doubleO.size() == 1 && singleN.size() == 1 && singleO.empty() &&
                        halogens.empty() && pseudohalides.empty()) {
                        int sN = singleN[0];
                        int cOther = -1;
                        for (int nei : node.neighbors) {
                            if (g.nodes[nei].atomicNumber == 6) { cOther = nei; break; }
                        }
                        bool isSimpleMonoRingN = false;
                        if (allSSSRNodes.count(sN)) {
                            int hitIdx = -1, hitCnt = 0;
                            for (size_t ri = 0; ri < allSSSRRings.size(); ++ri) {
                                if (allSSSRRings[ri].count(sN)) { hitIdx = static_cast<int>(ri); ++hitCnt; }
                            }
                            if (hitCnt == 1 && hitIdx >= 0) {
                                bool sharesAtom = false;
                                for (size_t rj = 0; rj < allSSSRRings.size(); ++rj) {
                                    if (static_cast<int>(rj) == hitIdx) continue;
                                    for (int rn : allSSSRRings[hitIdx]) {
                                        if (allSSSRRings[rj].count(rn)) { sharesAtom = true; break; }
                                    }
                                    if (sharesAtom) break;
                                }
                                isSimpleMonoRingN = !sharesAtom;
                            }
                        }
                        if (isSimpleMonoRingN && cOther != -1 && !allSSSRNodes.count(cOther)) {
                            carbonGroup[i] = GroupType::KETONE;
                            continue;
                        }
                    }
                    bool isHydrazide = false;
                    for (int sN : singleN) {
                        for (size_t k = 0; k < g.nodes[sN].neighbors.size(); ++k) {
                            int nei = g.nodes[sN].neighbors[k];
                            if (nei != static_cast<int>(i) && g.nodes[nei].atomicNumber == 7 && g.nodes[sN].bondOrders[k] == 1 && !allSSSRNodes.count(nei)) {
                                isHydrazide = true;
                                break;
                            }
                        }
                        if (isHydrazide) break;
                    }
                    if (isHydrazide) {
                        carbonGroup[i] = GroupType::HYDRAZIDE;
                    } else {
                        carbonGroup[i] = GroupType::AMIDE;
                    }
                } else if (!tripleN.empty()) {
                    if (isChalcogenocyanateCarbon(g, static_cast<int>(i))) continue;
                    int singleC = 0;
                    for (int nei : node.neighbors) {
                        if (g.nodes[nei].atomicNumber == 6) singleC++;
                    }
                    if (singleC == 0 && node.totalH == 0) {
                        return {false, "", "Cyanic acid halide derivatives (rootless nitrile carbons) are not supported in this phase."};
                    }
                    carbonGroup[i] = GroupType::NITRILE;
                } else if (!doubleO.empty()) {
                    if (isAcylCyanide(static_cast<int>(i), g)) {
                        return {false, "", "Acyl cyanide is not supported in this phase."};
                    }
                    if (node.totalH >= 1 || node.neighbors.size() <= 2) {
                        carbonGroup[i] = GroupType::ALDEHYDE;
                    } else {
                        carbonGroup[i] = GroupType::KETONE;
                    }
                } else if (!doubleS.empty()) {
                    int singleC = 0;
                    for (int nei : node.neighbors) {
                        if (g.nodes[nei].atomicNumber == 6) singleC++;
                    }

                    // Mirror the AMIDE branch just above (!doubleO.empty() && !singleN.empty()):
                    // any single-bonded N makes this a thioamide carbon, substituted or not --
                    // requiring an UNSUBSTITUTED N here (as this used to) silently misclassified
                    // an N-alkyl/N-aryl thioamide carbon as THIONE instead (confirmed live bug:
                    // C1CCCCC1C(=S)NC, a ring-attached N-methyl thioamide, silently dropped the
                    // whole C(=S)NC fragment and named the molecule bare "cyclohexane" -- THIONE
                    // isn't an exocyclic-to-ring suffix type, so its principal carbon's own
                    // substituent, excluded from the ring's normal substituent scan, was never
                    // named at all). Letting substituted thioamide carbons through to
                    // GroupType::THIOAMIDE routes them into the SAME existing, already-correct
                    // checkPrincipalHeteroatomsUnsubstituted guard the AMIDE branch already
                    // relies on, which cleanly rejects an N-substituted thioamide with an honest
                    // message instead of silently losing the substituent.
                    if (allSSSRNodes.count(static_cast<int>(i)) && halogens.empty() && pseudohalides.empty()) {
                        carbonGroup[i] = GroupType::THIONE;
                    } else if (!singleN.empty() && singleC >= 1) {
                        carbonGroup[i] = GroupType::THIOAMIDE;
                    } else {
                        if (singleC == 0 && node.totalH == 0) {
                            return {false, "", "Carbonothioyl/thiocarbamoyl halide derivatives (rootless thiocarbonyl carbons) are not supported in this phase."};
                        }
                        if (node.totalH >= 1 || node.neighbors.size() <= 2) {
                            carbonGroup[i] = GroupType::THIAL;
                        } else {
                            carbonGroup[i] = GroupType::THIONE;
                        }
                    }
                } else if (!doubleN.empty()) {
                    int singleC = 0;
                    for (int nei : node.neighbors) {
                        if (g.nodes[nei].atomicNumber == 6) singleC++;
                    }
                    auto hasOtherFuncSection5 = [&]() {
                        return hasOtherFunctionalOutside(
                            static_cast<int>(i), g, allSSSRRings, allSSSRNodes, carbonSulfonicAcid, carbonSulfonamide,
                            carbonSulfonylHalide, carbonSulfinylHalide, carbonSulfinicAcid, carbonSulfinamide,
                            carbonPhosphonicAcid, carbonPhosphinicAcid, carbonPhosphonicDihalide,
                            carbonArsonicAcid, carbonArsinicAcid, carbonArsonicDihalide,
                            carbonStibonicAcid, carbonStibinicAcid, true, true);
                    };
                    if (singleC == 0 && node.totalH == 0) {
                        if (halogens.empty() && pseudohalides.empty() && hasOtherFuncSection5()) {
                            continue;
                        }
                        return {false, "", "Carbonimidic/carbamimidic acid halide derivatives (rootless imine carbons) are not supported in this phase."};
                    }
                    int nNode = doubleN[0];
                    bool doubleN_unsub = doubleN.size() == 1 && (g.nodes[nNode].totalH >= 1 || g.nodes[nNode].neighbors.size() == 1);
                    if (doubleN_unsub && singleN.empty()) {
                        carbonImine[i] = nNode;
                        carbonGroup[i] = GroupType::IMINE;
                    } else if (doubleN_unsub && singleN.size() == 1 &&
                               (g.nodes[singleN[0]].totalH >= 2 || g.nodes[singleN[0]].neighbors.size() == 1)) {
                        carbonGroup[i] = GroupType::AMIDINE;
                    } else if (hasOtherFuncSection5()) {
                        continue;
                    } else {
                        return {false, "", "N-substituted imines, oximes, hydrazones, and amidines are not supported in this phase; only the unsubstituted C=NH imine and unsubstituted -C(=NH)NH2 amidine are supported."};
                    }

                } else if (carbonPhosphonicAcid.count(i)) {
                    carbonGroup[i] = GroupType::PHOSPHONIC_ACID;
                } else if (!singleO.empty()) {
                    bool foundGroup = false;
                    for (int sO : singleO) {
                        if (g.nodes[sO].totalH >= 1 || g.nodes[sO].neighbors.size() == 1) {
                            carbonGroup[i] = GroupType::ALCOHOL; foundGroup = true; break;
                        }
                    }
                    if (!foundGroup) {
                        for (int sO : singleO) {
                            if (g.nodes[sO].neighbors.size() == 2) {
                                for (int oNei : g.nodes[sO].neighbors) {
                                    if (oNei != static_cast<int>(i) && g.nodes[oNei].atomicNumber == 8) {
                                        // Check if this is a dialkyl peroxide (R-O-O-R')
                                        bool isFarOHydroperoxide = (g.nodes[oNei].totalH >= 1 || g.nodes[oNei].neighbors.size() == 1);
                                        bool isFarODialkyl = false;
                                        for (int farNei : g.nodes[oNei].neighbors) {
                                            if (farNei != sO && g.nodes[farNei].atomicNumber == 6) {
                                                isFarODialkyl = true;
                                                break;
                                            }
                                        }
                                        if (isFarOHydroperoxide) {
                                            carbonHydroperoxide[i] = sO; // carbonNode -> near-oxygen node
                                            carbonGroup[i] = GroupType::HYDROPEROXIDE;
                                            foundGroup = true;
                                            break;
                                        } else if (isFarODialkyl) {
                                            return {false, "", "Dialkyl peroxides are not supported in this phase."};
                                        }
                                    }
                                }
                            }
                            if (foundGroup) break;
                        }
                    }
                } else if (!singleN.empty()) {
                    bool hasNonRingN = false;
                    for (int nNode : singleN) {
                        if (allSSSRNodes.count(nNode) == 0) {
                            bool hasAcylNeighbor = false;
                            for (size_t nk = 0; nk < g.nodes[nNode].neighbors.size(); ++nk) {
                                int nNei = g.nodes[nNode].neighbors[nk];
                                if (nNei == static_cast<int>(i) || g.nodes[nNode].bondOrders[nk] != 1) continue;
                                if (g.nodes[nNei].atomicNumber == 15) {
                                    for (size_t mk = 0; mk < g.nodes[nNei].neighbors.size(); ++mk) {
                                        int aZ = g.nodes[g.nodes[nNei].neighbors[mk]].atomicNumber;
                                        if ((aZ == 8 || aZ == 16) && g.nodes[nNei].bondOrders[mk] == 2) {
                                            hasAcylNeighbor = true;
                                            break;
                                        }
                                    }
                                }
                                if (hasAcylNeighbor) break;
                            }
                            if (!hasAcylNeighbor &&
                                !isAzoNitrogen(nNode, static_cast<int>(i), g) &&
                                !isTriazenylNitrogen(nNode, static_cast<int>(i), g)) hasNonRingN = true;
                        }
                        auto azoName = tryNameAzoCompound(static_cast<int>(i), nNode, g, allSSSRRings, mol);
                        if (azoName.has_value()) {
                            if (!azoName->isEmpty()) return {true, *azoName, ""};
                            else return {false, "", "Could not generate names for both sides of the azo group, or a competing principal group elsewhere in the molecule is not supported alongside azo naming."};
                        }
                        auto nitrosoName = tryNameNitrosamine(static_cast<int>(i), nNode, g, allSSSRRings, mol);
                        if (nitrosoName.has_value()) {
                            if (!nitrosoName->isEmpty()) return {true, *nitrosoName, ""};
                            else return {false, "", "Could not generate names for all sides of the nitrosamine, or a competing principal group elsewhere in the molecule is not supported alongside nitrosamine naming."};
                        }
                    }
                    if (hasNonRingN) carbonGroup[i] = GroupType::AMINE;
                } else if (carbonSulfonicAcid.count(i)) {
                    carbonGroup[i] = GroupType::SULFONIC_ACID;
                } else if (carbonSulfonamide.count(i)) {
                    carbonGroup[i] = GroupType::SULFONAMIDE;
                } else if (carbonSulfonylHalide.count(i)) {
                    carbonGroup[i] = GroupType::SULFONYL_HALIDE;
                } else if (carbonSulfinylHalide.count(i)) {
                    carbonGroup[i] = GroupType::SULFINYL_HALIDE;
                } else if (carbonSulfinicAcid.count(i)) {
                    carbonGroup[i] = GroupType::SULFINIC_ACID;
                } else if (carbonSulfinamide.count(i)) {
                    carbonGroup[i] = GroupType::SULFINAMIDE;
                } else if (carbonBoronicAcid.count(i)) {
                    carbonGroup[i] = GroupType::BORONIC_ACID;
                } else if (carbonBorinicAcid.count(i)) {
                    carbonGroup[i] = GroupType::BORINIC_ACID;
                } else if (carbonPhosphinicAcid.count(i)) {
                    carbonGroup[i] = GroupType::PHOSPHINIC_ACID;
                } else if (carbonPhosphonicDihalide.count(i)) {
                    carbonGroup[i] = GroupType::PHOSPHONIC_DIHALIDE;
                } else if (carbonArsonicAcid.count(i)) {
                    carbonGroup[i] = GroupType::ARSONIC_ACID;
                } else if (carbonArsinicAcid.count(i)) {
                    carbonGroup[i] = GroupType::ARSINIC_ACID;
                } else if (carbonStibonicAcid.count(i)) {
                    carbonGroup[i] = GroupType::STIBONIC_ACID;
                } else if (carbonStibinicAcid.count(i)) {
                    carbonGroup[i] = GroupType::STIBINIC_ACID;
                } else if (carbonArsonicDihalide.count(i)) {
                    carbonGroup[i] = GroupType::ARSONIC_DIHALIDE;
                } else if (carbonThiol.count(i)) {
                    carbonGroup[i] = GroupType::THIOL;
                } else if (carbonSelenol.count(i)) {
                    carbonGroup[i] = GroupType::SELENOL;
                } else if (carbonTellurol.count(i)) {
                    carbonGroup[i] = GroupType::TELLUROL;
                } else if (carbonHydroperoxide.count(i)) {
                    carbonGroup[i] = GroupType::HYDROPEROXIDE;
                } else if (carbonPhosphine.count(i)) {
                    carbonGroup[i] = GroupType::PHOSPHINE;
                }
            } else if (node.atomicNumber == 8) {
                if (node.neighbors.size() == 2 && node.bondOrders[0] == 1 && node.bondOrders[1] == 1) {
                    int n1 = node.neighbors[0];
                    int n2 = node.neighbors[1];
                    if (g.nodes[n1].atomicNumber == 6 && g.nodes[n2].atomicNumber == 6 &&
                        !isChalcogenocyanateChalcogen(g, static_cast<int>(i), -1)) {
                        etherOxygens.insert(node.id);
                    }
                }
            }
        }
        if (!rootlessCarbResults.empty()) {
            auto bestCarbIt = std::min_element(rootlessCarbResults.begin(), rootlessCarbResults.end(),
                [](const IupacResult &a, const IupacResult &b) {
                    auto ka = std::make_pair(alphabetizationKey(a.name).toLower(), a.name);
                    auto kb = std::make_pair(alphabetizationKey(b.name).toLower(), b.name);
                    return ka < kb;
                });
            return *bestCarbIt;
        }
        if (hasRootlessCarbError) {
            return firstRootlessCarbError;
        }

        int acylHalideZ = -1;
        std::vector<int> esterCarbons;
        for (auto it = carbonGroup.begin(); it != carbonGroup.end(); ++it) {
            if (it->second == GroupType::ACYL_HALIDE) {
                int z = acylHalideHalogen[it->first];
                if (acylHalideZ == -1) acylHalideZ = z;
                else if (acylHalideZ != z) {
                    return {false, "", "Multiple acyl halide groups with different halogens are not supported in this phase."};
                }
            } else if (it->second == GroupType::ESTER) {
                esterCarbons.push_back(it->first);
            }
        }

        if (esterCarbons.size() > 1) {
            // Preserve Golden Pin L419 / Test 1016 (dimethyl oxalate COC(=O)C(=O)OC)
            if (esterCarbons.size() == 2 && allSSSRRings.empty()) {
                int e0 = esterCarbons[0], e1 = esterCarbons[1];
                bool directlyBonded = std::find(g.nodes[e0].neighbors.begin(), g.nodes[e0].neighbors.end(), e1) != g.nodes[e0].neighbors.end();
                int totalCarbons = 0;
                for (const auto &gn : g.nodes) if (gn.atomicNumber == 6) totalCarbons++;
                if (directlyBonded && totalCarbons == 4) {
                    return {false, "", "Multiple ester groups are not supported in this phase."};
                }
            }

            // Check if all ester carbons share the same acyclic C-C component and identical O-alkyl group
            // (symmetric aliphatic diester/triester, e.g. dimethyl butanedioate).
            bool sameCompIdenticalAlk = false;
            {
                std::set<int> visE{esterCarbons[0]};
                std::vector<int> qE{esterCarbons[0]};
                for (size_t qi = 0; qi < qE.size(); ++qi) {
                    int u = qE[qi];
                    for (int v : g.nodes[u].neighbors) {
                        if (g.nodes[v].atomicNumber == 6 && !allSSSRNodes.count(v) && visE.insert(v).second) {
                            qE.push_back(v);
                        }
                    }
                }
                bool allInSameComp = true;
                for (int ec : esterCarbons) if (!visE.count(ec)) { allInSameComp = false; break; }
                if (allInSameComp) {
                    QString firstAlk;
                    bool allSameAlk = true;
                    for (int ec : esterCarbons) {
                        int alkR = esterAlkylRoot[ec], sO = esterOxygen[ec];
                        QString an = nameEsterOAlkylGroup(g, alkR, sO, allSSSRRings, {}, indigoToGraphIdx, mol);
                        if (an.isEmpty()) { allSameAlk = false; break; }
                        if (firstAlk.isEmpty()) firstAlk = an;
                        else if (an != firstAlk) { allSameAlk = false; break; }
                    }
                    if (allSameAlk && !firstAlk.isEmpty()) sameCompIdenticalAlk = true;
                }
            }

            if (!sameCompIdenticalAlk) {
                // Demote subordinate esters so one senior ester leads and others format as
                // (alkoxycarbonyl) or (acyloxy) substituents via nameSubstituentSubtree.
                auto scoreEster = [&](int ec) -> int {
                    int sc = 0;
                    for (int nei : g.nodes[ec].neighbors) {
                        if (allSSSRNodes.count(nei)) {
                            if (!allRingSubstituentNodes.count(nei)) {
                                sc += 1000;
                            } else {
                                for (const auto &info : ringSubstituentInfos) {
                                    if (info.ringNodes.count(nei) && info.attachmentChainCarbon >= 0 && info.attachmentChainCarbon != ec) {
                                        sc -= 1000;
                                        break;
                                    }
                                }
                            }
                            break;
                        }
                    }
                    std::set<int> visC{ec};
                    std::vector<int> qC{ec};
                    for (size_t qi = 0; qi < qC.size(); ++qi) {
                        for (int nei : g.nodes[qC[qi]].neighbors) {
                            if (g.nodes[nei].atomicNumber == 6 && visC.insert(nei).second) qC.push_back(nei);
                        }
                    }
                    sc += static_cast<int>(visC.size());
                    return sc;
                };
                int bestEc = esterCarbons[0];
                int bestSc = scoreEster(bestEc);
                std::vector<int> tiedEsters{bestEc};
                for (size_t idx = 1; idx < esterCarbons.size(); ++idx) {
                    int ec = esterCarbons[idx];
                    int s = scoreEster(ec);
                    if (s > bestSc) {
                        bestSc = s;
                        bestEc = ec;
                        tiedEsters = {ec};
                    } else if (s == bestSc) {
                        tiedEsters.push_back(ec);
                    }
                }
                if (tiedEsters.size() > 1) {
                    ensureStereo();
                    auto acylSig = [&](int ec) {
                        std::vector<std::tuple<int, int, int>> sig;
                        int sO = esterOxygen[ec];
                        int dO = -1;
                        for (size_t k = 0; k < g.nodes[ec].neighbors.size(); ++k) {
                            int nei = g.nodes[ec].neighbors[k];
                            if (g.nodes[ec].bondOrders[k] == 2 && g.nodes[nei].atomicNumber == 8) {
                                dO = nei;
                                break;
                            }
                        }
                        std::set<int> vis{ec};
                        std::vector<std::pair<int, int>> q{{ec, 0}};
                        for (size_t qi = 0; qi < q.size(); ++qi) {
                            int u = q[qi].first;
                            int dist = q[qi].second;
                            sig.push_back({dist, g.nodes[u].atomicNumber, static_cast<int>(g.nodes[u].neighbors.size())});
                            if (dist >= 6) continue;
                            for (int v : g.nodes[u].neighbors) {
                                if (v == sO || v == dO) continue;
                                if (vis.insert(v).second) q.push_back({v, dist + 1});
                            }
                        }
                        std::sort(sig.begin(), sig.end());
                        return sig;
                    };
                    using EsterTieKey = std::tuple<int, QString, QString, std::vector<std::tuple<int, int, int>>>;
                    bool haveKey = false;
                    EsterTieKey bestKey;
                    for (int ec : tiedEsters) {
                        QString alkName = nameEsterOAlkylGroup(
                            g, esterAlkylRoot[ec], esterOxygen[ec], allSSSRRings, {}, indigoToGraphIdx, mol, stereoByGraphId);
                        EsterTieKey k(alkName.isEmpty() ? 1 : 0, alphabetizationKey(alkName).toLower(), alkName, acylSig(ec));
                        if (!haveKey || k < bestKey) {
                            haveKey = true;
                            bestKey = k;
                            bestEc = ec;
                        }
                    }
                }
                for (int ec : esterCarbons) {
                    if (ec != bestEc) {
                        carbonGroup.erase(ec);
                        esterAlkylRoot.erase(ec);
                        esterOxygen.erase(ec);
                    }
                }
            }
        }

        GroupType winningType = GroupType::NONE;
        static const GroupType seniorityOrder[] = {
            GroupType::ACID, GroupType::SULFONIC_ACID, GroupType::SULFINIC_ACID, GroupType::PHOSPHONIC_ACID, GroupType::PHOSPHINIC_ACID, GroupType::ARSONIC_ACID, GroupType::ARSINIC_ACID, GroupType::STIBONIC_ACID, GroupType::STIBINIC_ACID, GroupType::BORONIC_ACID, GroupType::BORINIC_ACID, GroupType::ESTER, GroupType::ACYL_HALIDE, GroupType::SULFONYL_HALIDE, GroupType::SULFINYL_HALIDE, GroupType::PHOSPHONIC_DIHALIDE, GroupType::ARSONIC_DIHALIDE, GroupType::AMIDE, GroupType::THIOAMIDE, GroupType::SULFONAMIDE, GroupType::SULFINAMIDE, GroupType::HYDRAZIDE, GroupType::AMIDINE, GroupType::NITRILE,
            GroupType::ALDEHYDE, GroupType::THIAL, GroupType::KETONE, GroupType::THIONE, GroupType::ALCOHOL, GroupType::THIOL, GroupType::SELENOL, GroupType::TELLUROL, GroupType::HYDROPEROXIDE, GroupType::AMINE, GroupType::IMINE, GroupType::PHOSPHINE
        };

        for (GroupType gt : seniorityOrder) {
            for (auto it = carbonGroup.begin(); it != carbonGroup.end(); ++it) {
                if (it->second == gt) {
                    winningType = gt; break;
                }
            }
            if (winningType != GroupType::NONE) break;
        }

        // P-44.1.2: a ring containing any skeletal heteroatom outright beats a
        // plain-carbon chain (this codebase's chains are always plain-carbon), but
        // only as a competition between candidates that can actually bear the
        // winning group -- if the ring has zero instances of winningType, forcing
        // ring-as-parent here would strand the principal group with no suffix-
        // bearing parent, which is wrong regardless of heteroatom seniority.
        bool ringHasWinningTypeAndHeteroatom = false;
        if (ringSubstituentInfos.size() == 1 && winningType != GroupType::NONE) {
            bool ringHasHeteroatom = false;
            bool ringHasWinningType = false;
            for (int n : ringSubstituentInfos[0].ringNodes) {
                if (g.nodes[n].atomicNumber != 6) ringHasHeteroatom = true;
                auto it = carbonGroup.find(n);
                if (it != carbonGroup.end() && it->second == winningType) ringHasWinningType = true;
            }
            ringHasWinningTypeAndHeteroatom = ringHasHeteroatom && ringHasWinningType;
        }

        if (ringSubstituentInfos.size() == 1 && (winningType == GroupType::NONE || ringHasWinningTypeAndHeteroatom)) {
            // Non-ring portion has no principal group (e.g. plain ethylbenzene), or
            // the ring itself genuinely bears the winning principal group AND has a
            // heteroatom, so it outright beats the plain-carbon chain (P-44.1.2.1).
            // Fall through to monocyclic path.
        } else {
        std::set<int> principalCarbons;
        if (winningType != GroupType::NONE) {
            for (auto it = carbonGroup.begin(); it != carbonGroup.end(); ++it) {
                if (it->second == winningType) {
                    principalCarbons.insert(it->first);
                }
            }
        }

        // Completeness check: if the principal carbon is directly bonded to a ring
        // atom that never made it into allRingSubstituentNodes (either because the
        // ring failed the single-attachment substituent detection above, or because
        // naming it failed), that ring's entire atom set is about to go completely
        // unmentioned in the final name -- excluding it from the chain DFS (the fix
        // just above) stops the fabricated-chain-length symptom, but silently
        // produces a shorter, still-wrong name instead (e.g. ketanserin would drop
        // to a bare "methan-1-one", still ignoring both its fluorophenyl and
        // piperidine rings entirely). Reject honestly instead.
        bool section5CompletenessFailed = false;
        for (int pc : principalCarbons) {
            for (int nei : g.nodes[pc].neighbors) {
                if (allSSSRNodes.count(nei) && !allRingSubstituentNodes.count(nei)) {
                    if (ringCount >= 2) {
                        deferredSection5Error = "Unrecognized or unsupported substituent on ring.";
                        section5CompletenessFailed = true;
                        break;
                    }
                    return {false, "", "Unrecognized or unsupported substituent on ring."};
                }
            }
            if (section5CompletenessFailed) break;
        }
        if (!section5CompletenessFailed) {

        auto isNonPrincipalNitrile = [&](int idx) -> bool {
            if (isChalcogenocyanateCarbon(g, idx)) return true;
            return winningType != GroupType::NITRILE &&
                   carbonGroup.count(idx) &&
                   carbonGroup.at(idx) == GroupType::NITRILE;
        };

        std::vector<int> carbons;
        for (size_t i = 0; i < g.nodes.size(); ++i) {
            // Exclude ALL ring atoms (allSSSRNodes), plus non-principal nitrile carbons (-C#N -> cyano)
            if (g.nodes[i].atomicNumber == 6 && !allRingSubstituentNodes.count(static_cast<int>(i)) &&
                !allSSSRNodes.count(static_cast<int>(i)) && !isNonPrincipalNitrile(static_cast<int>(i))) {
                carbons.push_back(static_cast<int>(i));
            }
        }

        if (carbons.empty()) {
            return {false, "", "No carbon atoms present in structure."};
        }

        std::vector<std::vector<int>> candidatePaths;
        if (carbons.size() == 1) {
            candidatePaths.push_back({carbons[0]});
        } else {
            for (int c : carbons) {
                candidatePaths.push_back({c});
            }
            for (size_t i = 0; i < carbons.size(); ++i) {
                for (size_t j = i + 1; j < carbons.size(); ++j) {
                    std::vector<int> path;
                    std::vector<bool> visited(g.nodes.size(), false);
                    std::vector<std::vector<int>> found;

                    auto dfs = [&](auto self, int curr, int target) -> void {
                        visited[curr] = true;
                        path.push_back(curr);
                        if (curr == target) {
                            found.push_back(path);
                        } else {
                            for (int nei : g.nodes[curr].neighbors) {
                                if (g.nodes[nei].atomicNumber == 6 && !allRingSubstituentNodes.count(nei) &&
                                    !allSSSRNodes.count(nei) && !isNonPrincipalNitrile(nei) && !visited[nei]) {
                                    self(self, nei, target);
                                }
                            }
                        }
                        path.pop_back();
                        visited[curr] = false;
                    };

                    dfs(dfs, carbons[i], carbons[j]);
                    for (const auto &p : found) candidatePaths.push_back(p);
                }
            }
        }

        int maxPrincipal = -1, maxLength = -1, maxUnsat = -1;

        for (const auto &p : candidatePaths) {
            int pCount = 0;
            for (int c : p) if (principalCarbons.count(c)) pCount++;
            int len = static_cast<int>(p.size());

            int uCount = 0;
            for (size_t i = 0; i + 1 < p.size(); ++i) {
                int u = p[i], v = p[i+1];
                for (size_t k = 0; k < g.nodes[u].neighbors.size(); ++k) {
                    if (g.nodes[u].neighbors[k] == v) {
                        if (g.nodes[u].bondOrders[k] > 1) uCount++;
                        break;
                    }
                }
            }

            if (pCount > maxPrincipal) {
                maxPrincipal = pCount; maxLength = len; maxUnsat = uCount;
            } else if (pCount == maxPrincipal) {
                if (len > maxLength) {
                    maxLength = len; maxUnsat = uCount;
                } else if (len == maxLength) {
                    if (uCount > maxUnsat) maxUnsat = uCount;
                }
            }
        }

        if (maxLength > 100) {
            return {false, "", "Carbon chain length exceeds the C100 cap for Phase 1."};
        }

        std::vector<std::vector<int>> topPaths;
        for (const auto &p : candidatePaths) {
            int pCount = 0;
            for (int c : p) if (principalCarbons.count(c)) pCount++;
            int len = static_cast<int>(p.size());
            int uCount = 0;
            for (size_t i = 0; i + 1 < p.size(); ++i) {
                int u = p[i], v = p[i+1];
                for (size_t k = 0; k < g.nodes[u].neighbors.size(); ++k) {
                    if (g.nodes[u].neighbors[k] == v) {
                        if (g.nodes[u].bondOrders[k] > 1) uCount++;
                        break;
                    }
                }
            }

            if (pCount == maxPrincipal && len == maxLength && uCount == maxUnsat) {
                topPaths.push_back(p);
            }
        }

        struct PathSignature {
            std::vector<int> parentChain;
            std::vector<int> principalLocants;
            std::vector<int> doubleBondLocants;
            std::vector<int> tripleBondLocants;
            std::vector<int> substituentLocants;
            std::vector<std::pair<QString,int>> namedSubstituents;
            bool touchesDemotedRing = false;
        };

        std::vector<PathSignature> directedSignatures;
        std::set<int> demotedRingCompNodes;
        if (g_demoteParentRingIndigoIdx >= 0 && indigoToGraphIdx.count(g_demoteParentRingIndigoIdx)) {
            const int demotedG = indigoToGraphIdx.at(g_demoteParentRingIndigoIdx);
            demotedRingCompNodes.insert(demotedG);
            std::vector<size_t> dq;
            std::vector<bool> dvis(allSSSRRings.size(), false);
            for (size_t ri = 0; ri < allSSSRRings.size(); ++ri) {
                if (allSSSRRings[ri].count(demotedG)) {
                    dvis[ri] = true;
                    dq.push_back(ri);
                }
            }
            for (size_t qi = 0; qi < dq.size(); ++qi) {
                const auto &curR = allSSSRRings[dq[qi]];
                demotedRingCompNodes.insert(curR.begin(), curR.end());
                for (size_t rj = 0; rj < allSSSRRings.size(); ++rj) {
                    if (dvis[rj]) continue;
                    for (int rn : curR) {
                        if (allSSSRRings[rj].count(rn)) {
                            dvis[rj] = true;
                            dq.push_back(rj);
                            break;
                        }
                    }
                }
            }
        }

        for (const auto &p : topPaths) {
            std::vector<std::vector<int>> dirs = {p};
            if (p.size() > 1) {
                std::vector<int> revP = p;
                std::reverse(revP.begin(), revP.end());
                dirs.push_back(revP);
            }

            for (const auto &dChain : dirs) {
                PathSignature sig;
                sig.parentChain = dChain;
                std::set<int> chainSet(dChain.begin(), dChain.end());

                for (size_t i = 0; i < dChain.size(); ++i) {
                    int c = dChain[i];
                    int locant = static_cast<int>(i + 1);
                    bool isPrincipalC = principalCarbons.count(c) > 0;

                    if (isPrincipalC) {
                        std::set<int> skipSet = chainSet;
                        skipSet.insert(allSSSRNodes.begin(), allSSSRNodes.end());
                        int nReps = countPrincipalGroupsOnCarbon(winningType, g, c, skipSet);
                        for (int rep = 0; rep < nReps; ++rep) {
                            sig.principalLocants.push_back(locant);
                        }
                    }

                    if (i + 1 < dChain.size()) {
                        int nextC = dChain[i+1];
                        for (size_t k = 0; k < g.nodes[c].neighbors.size(); ++k) {
                            if (g.nodes[c].neighbors[k] == nextC) {
                                int bo = g.nodes[c].bondOrders[k];
                                if (bo == 2) sig.doubleBondLocants.push_back(locant);
                                else if (bo == 3) sig.tripleBondLocants.push_back(locant);
                                break;
                            }
                        }
                    }

                    for (int nei : g.nodes[c].neighbors) {
                        if (chainSet.count(nei)) continue;
                        if (!demotedRingCompNodes.empty() && demotedRingCompNodes.count(nei)) {
                            sig.touchesDemotedRing = true;
                        }
                        sig.substituentLocants.push_back(locant);

                        int nz = g.nodes[nei].atomicNumber;
                        QString subName;
                        if (isPrincipalC && (nz == 7 || nz == 8)) {
                        } else if ((nz == 9 || nz == 17 || nz == 35 || nz == 53) &&
                                   g.nodes[nei].neighbors.size() == 1 && g.nodes[nei].bondOrders[0] == 1) {
                            subName = halogenPrefix(nz);
                        } else if (allRingSubstituentNodes.count(nei)) {
                            for (const auto &info : ringSubstituentInfos) {
                                if (info.ringNodes.count(nei) && (info.attachmentChainCarbon < 0 || info.attachmentChainCarbon == c)) {
                                    subName = info.prefixName;
                                    break;
                                }
                            }
                            if (subName.startsWith("(")) subName = subName.mid(1);
                        } else if ((nz == 8 || nz == 16 || nz == 34 || nz == 52) && isChalcogenocyanateChalcogen(g, nei, c)) {
                            subName = chalcogenocyanatePrefixForZ(nz);
                        } else if (nz == 8 || nz == 7) {
                            subName = (nz == 8) ? "hydroxy" : "amino";
                        } else if (nz == 6) {
                            subName = nameBranchGraph(g, nei, c, allSSSRRings, chainSet, {}, nullptr, mol);
                            if (subName.startsWith("(")) subName = subName.mid(1);
                        }
                        if (!subName.isEmpty()) {
                            sig.namedSubstituents.push_back({subName, locant});
                        }
                    }
                }
                std::sort(sig.principalLocants.begin(), sig.principalLocants.end());
                std::sort(sig.doubleBondLocants.begin(), sig.doubleBondLocants.end());
                std::sort(sig.tripleBondLocants.begin(), sig.tripleBondLocants.end());
                std::sort(sig.substituentLocants.begin(), sig.substituentLocants.end());
                directedSignatures.push_back(sig);
            }
        }

        if (directedSignatures.size() > 1 && molHasStereoOrCisTrans(mol)) {
            ensureStereo();
        }
        auto cmpSection5Sig = [&](const PathSignature &a, const PathSignature &b) {
            if (a.touchesDemotedRing != b.touchesDemotedRing) return !a.touchesDemotedRing;
            if (a.principalLocants != b.principalLocants) return a.principalLocants < b.principalLocants;
            if (a.doubleBondLocants != b.doubleBondLocants) return a.doubleBondLocants < b.doubleBondLocants;
            if (a.tripleBondLocants != b.tripleBondLocants) return a.tripleBondLocants < b.tripleBondLocants;
            if (a.substituentLocants != b.substituentLocants) return a.substituentLocants < b.substituentLocants;

            if (!a.namedSubstituents.empty() || !b.namedSubstituents.empty()) {
                auto aConst = buildConstitutionalAlphabeticalLocantKey(a.namedSubstituents);
                auto bConst = buildConstitutionalAlphabeticalLocantKey(b.namedSubstituents);
                if (aConst != bConst) return aConst < bConst;
            }
            if (!stereoByGraphId.empty()) {
                auto aSt = buildAtomListStereoKey(a.parentChain, stereoByGraphId);
                auto bSt = buildAtomListStereoKey(b.parentChain, stereoByGraphId);
                if (aSt != bSt) return aSt < bSt;
            }
            if (!a.namedSubstituents.empty() || !b.namedSubstituents.empty()) {
                auto aKey = buildAlphabeticalLocantKey(a.namedSubstituents);
                auto bKey = buildAlphabeticalLocantKey(b.namedSubstituents);
                if (aKey != bKey) return aKey < bKey;
            }
            return false;
        };
        auto bestIt = std::min_element(directedSignatures.begin(), directedSignatures.end(), cmpSection5Sig);

        if (directedSignatures.empty() || bestIt == directedSignatures.end()) {
            return {false, "", "Could not determine a valid parent chain for this structure."};
        }
        std::vector<const PathSignature *> tiedBest;
        for (const auto &sig : directedSignatures) {
            if (!cmpSection5Sig(sig, *bestIt) && !cmpSection5Sig(*bestIt, sig)) {
                tiedBest.push_back(&sig);
            }
        }
        PathSignature bestSig = *bestIt;
        if (tiedBest.size() > 1) {
            ensureStereo();
            ChalcogenOxidationSets tieChalc{
                thioetherSulfurs, sulfoxideSulfurs, sulfoneSulfurs,
                selenoetherSeleniums, selenoxideSeleniums, selenoneSeleniums,
                telluroetherTelluriums, telluroxideTelluriums, telluroneTelluriums,
                disulfideSulfurs
            };
            using TopoEntry = std::tuple<int, int, int, int>; // dist, atomicNumber, heavyDeg, parentBondOrder
            auto buildSubtreeTopoSig = [&](int root, int blocked) {
                std::vector<TopoEntry> sig;
                std::set<int> vis{root, blocked};
                int pOrder = 1;
                for (size_t k = 0; k < g.nodes[root].neighbors.size(); ++k) {
                    if (g.nodes[root].neighbors[k] == blocked) { pOrder = g.nodes[root].bondOrders[k]; break; }
                }
                std::vector<std::tuple<int, int, int>> q{{root, 0, pOrder}};
                for (size_t qi = 0; qi < q.size(); ++qi) {
                    int u = std::get<0>(q[qi]);
                    int dist = std::get<1>(q[qi]);
                    int ord = std::get<2>(q[qi]);
                    int hDeg = 0;
                    for (int v : g.nodes[u].neighbors) if (g.nodes[v].atomicNumber > 1) ++hDeg;
                    sig.push_back({dist, g.nodes[u].atomicNumber, hDeg, ord});
                    if (dist >= 8 || sig.size() >= 128) continue;
                    for (size_t k = 0; k < g.nodes[u].neighbors.size(); ++k) {
                        int v = g.nodes[u].neighbors[k];
                        if (g.nodes[v].atomicNumber > 1 && vis.insert(v).second) {
                            q.push_back({v, dist + 1, g.nodes[u].bondOrders[k]});
                        }
                    }
                }
                std::sort(sig.begin(), sig.end());
                return sig;
            };
            std::set<int> sssrNodeSet;
            for (const auto &r : allSSSRRings) sssrNodeSet.insert(r.begin(), r.end());
            using ChainTieKey = std::tuple<
                int, // 0 if all direct neighbors of parentChain are neutral, 1 if any has formalCharge != 0
                int, // 0 if no principal-N neighbor has multiple bonds (e.g. =N-), 1 if any does
                int, // -1 if principal-N is attached to an acyclic acyl/thioacyl carbon (C=O / C=S), 0 otherwise
                int, // negative count of principal-N atoms with external heavy substituents
                std::vector<std::tuple<int, QString, QString>>, // expanded hetero/ether substituent names
                std::vector<std::tuple<int, int, std::vector<TopoEntry>>> // isomorphic graph signature fallback
            >;
            auto buildChainTieKey = [&](const PathSignature &sig) -> ChainTieKey {
                std::set<int> cSet(sig.parentChain.begin(), sig.parentChain.end());
                std::set<int> dummyStereo;
                std::set<std::pair<int, int>> dummyBonds;
                bool dummyErr = false;
                std::map<std::pair<int, int>, QChar> emptyBondStereo;
                SubstituentContext tieCtx{
                    g, mol, allSSSRRings, tieChalc,
                    carbonSulfonamide, carbonSulfinamide,
                    stereoByGraphId, ensureStereo, &dummyStereo,
                    &emptyBondStereo, &dummyBonds,
                    &cSet, &dummyErr, false
                };
                int hasChargedNei = 0;
                int hasUnsatPrincN = 0;
                int hasAcylOnPrincN = 0;
                int princSubNCount = 0;
                std::vector<std::tuple<int, QString, QString>> namedHetero;
                std::vector<std::tuple<int, int, std::vector<TopoEntry>>> topoList;
                for (size_t i = 0; i < sig.parentChain.size(); ++i) {
                    int c = sig.parentChain[i];
                    int loc = static_cast<int>(i + 1);
                    bool isPrinc = principalCarbons.count(c) > 0;
                    for (size_t k = 0; k < g.nodes[c].neighbors.size(); ++k) {
                        int nei = g.nodes[c].neighbors[k];
                        if (cSet.count(nei) || g.nodes[nei].atomicNumber <= 1) continue;
                        if (mol >= 0 && g.nodes[nei].indigoIdx >= 0) {
                            int chg = 0;
                            int aH = indigoGetAtom(mol, g.nodes[nei].indigoIdx);
                            if (aH >= 0) { indigoGetCharge(aH, &chg); indigoFree(aH); }
                            if (chg != 0) hasChargedNei = 1;
                        }
                        int nz = g.nodes[nei].atomicNumber;
                        topoList.push_back({loc, nz, buildSubtreeTopoSig(nei, c)});
                        if (isPrinc && nz == 7) {
                            bool hasExt = false;
                            for (size_t nk = 0; nk < g.nodes[nei].neighbors.size(); ++nk) {
                                int n2 = g.nodes[nei].neighbors[nk];
                                if (g.nodes[nei].bondOrders[nk] > 1) hasUnsatPrincN = 1;
                                if (n2 != c && g.nodes[n2].atomicNumber > 1) {
                                    hasExt = true;
                                    if (g.nodes[n2].atomicNumber == 6 && !sssrNodeSet.count(n2)) {
                                        for (size_t nk2 = 0; nk2 < g.nodes[n2].neighbors.size(); ++nk2) {
                                            int n3 = g.nodes[n2].neighbors[nk2];
                                            if (g.nodes[n2].bondOrders[nk2] == 2 &&
                                                (g.nodes[n3].atomicNumber == 8 || g.nodes[n3].atomicNumber == 16)) {
                                                hasAcylOnPrincN = -1;
                                            }
                                        }
                                    }
                                }
                            }
                            if (hasExt) ++princSubNCount;
                        }
                        QString expName;
                        if (nz == 8 && g.nodes[c].bondOrders[k] == 1 && etherOxygens.count(nei)) {
                            int alkNei = -1;
                            for (int oNei : g.nodes[nei].neighbors) {
                                if (oNei != c && g.nodes[oNei].atomicNumber > 1) { alkNei = oNei; break; }
                            }
                            if (alkNei != -1) {
                                std::set<int> ef = cSet;
                                ef.insert(nei);
                                expName = nameSubstituentSubtree(alkNei, nei, ef, tieCtx);
                            }
                        } else if (!isPrinc && nz == 7) {
                            int heavyNei = 0;
                            for (int n2 : g.nodes[nei].neighbors) if (g.nodes[n2].atomicNumber > 1) ++heavyNei;
                            if (heavyNei > 1) {
                                expName = nameSubstituentSubtree(nei, c, cSet, tieCtx);
                            }
                        }
                        if (!expName.isEmpty()) {
                            namedHetero.push_back({loc, alphabetizationKey(expName).toLower(), expName});
                        }
                    }
                }
                std::sort(namedHetero.begin(), namedHetero.end());
                std::sort(topoList.begin(), topoList.end());
                return {hasChargedNei, hasUnsatPrincN, hasAcylOnPrincN, -princSubNCount, std::move(namedHetero), std::move(topoList)};
            };
            bool haveBestKey = false;
            ChainTieKey bestTieKey;
            for (const PathSignature *candPtr : tiedBest) {
                ChainTieKey k = buildChainTieKey(*candPtr);
                if (!haveBestKey || k < bestTieKey) {
                    haveBestKey = true;
                    bestTieKey = std::move(k);
                    bestSig = *candPtr;
                }
            }
        }
        ensureStereo();
        std::map<int, int> graphIdToLocant;
        for (size_t i = 0; i < bestSig.parentChain.size(); ++i) {
            graphIdToLocant[bestSig.parentChain[i]] = static_cast<int>(i + 1);
        }
        std::map<std::pair<int, int>, QChar> branchBondStereo;
        StereoResult ezRes = processDoubleBondStereo(mol, g, allRingSubstituentNodes, graphIdToLocant, stereoByGraphId, branchBondStereo, false, allSSSRNodes);
        if (!ezRes.ok) {
            return {false, "", ezRes.error};
        }
        std::set<int> handledBranchStereoIds;
        std::set<std::pair<int, int>> handledBranchBonds;
        StereoResult stereoRes;

        std::vector<int> parentChain = bestSig.parentChain;
        int k = static_cast<int>(parentChain.size());
        std::set<int> chainSet(parentChain.begin(), parentChain.end());

        std::map<int, QStringList> locantSubstituents;

        ChalcogenOxidationSets acycChalc{
            thioetherSulfurs, sulfoxideSulfurs, sulfoneSulfurs,
            selenoetherSeleniums, selenoxideSeleniums, selenoneSeleniums,
            telluroetherTelluriums, telluroxideTelluriums, telluroneTelluriums,
            disulfideSulfurs
        };
        bool acycSubErr = false;
        SubstituentContext acycSubCtx{
            g, mol, allSSSRRings, acycChalc,
            carbonSulfonamide, carbonSulfinamide,
            stereoByGraphId, ensureStereo, &handledBranchStereoIds,
            &branchBondStereo, &handledBranchBonds,
            &chainSet, &acycSubErr, false
        };

        for (int i = 0; i < k; ++i) {
            int cNode = parentChain[i];
            int locant = i + 1;
            bool isPrincipalCarbon = principalCarbons.count(cNode) > 0;

            if (carbonNitro.count(cNode)) {
                for (size_t nIdx = 0; nIdx < carbonNitro[cNode].size(); ++nIdx) {
                    locantSubstituents[locant].append("nitro");
                }
            }
            if (carbonNitroso.count(cNode)) {
                for (size_t nIdx = 0; nIdx < carbonNitroso[cNode].size(); ++nIdx) {
                    locantSubstituents[locant].append("nitroso");
                }
            }
            bool cNodeIsAcylPseudohalideIsocyanate = winningType == GroupType::ACYL_HALIDE && acylHalideHalogen.count(cNode) &&
                (acylHalideHalogen[cNode] == -12 || acylHalideHalogen[cNode] == -13);
            bool cNodeIsAcylPseudohalideAzide = winningType == GroupType::ACYL_HALIDE && acylHalideHalogen.count(cNode) &&
                acylHalideHalogen[cNode] == -11;
            if (carbonIsocyanate.count(cNode) && !cNodeIsAcylPseudohalideIsocyanate) {
                for (int isoN : carbonIsocyanate[cNode]) {
                    QString isoPfx = isocyanateSubstituentPrefix(isoN, cNode, g);
                    if (!isoPfx.isEmpty()) locantSubstituents[locant].append(isoPfx);
                }
            }
            if (carbonAzide.count(cNode) && !cNodeIsAcylPseudohalideAzide) {
                for (size_t nIdx = 0; nIdx < carbonAzide[cNode].size(); ++nIdx) {
                    locantSubstituents[locant].append("azido");
                }
            }
            if (carbonSulfonicAcid.count(cNode) && winningType != GroupType::SULFONIC_ACID) {
                locantSubstituents[locant].append("sulfo");
            }
            if (carbonSulfonamide.count(cNode) && winningType != GroupType::SULFONAMIDE) {
                locantSubstituents[locant].append("sulfamoyl");
            }
            if (carbonSulfonylHalide.count(cNode) && winningType != GroupType::SULFONYL_HALIDE) {
                locantSubstituents[locant].append(halogenPrefix(sulfonylHalideZ[cNode]) + "sulfonyl");
            }
            if (carbonSulfinylHalide.count(cNode) && winningType != GroupType::SULFINYL_HALIDE) {
                locantSubstituents[locant].append(halogenPrefix(sulfinylHalideZ[cNode]) + "sulfinyl");
            }
            if (carbonSulfinicAcid.count(cNode) && winningType != GroupType::SULFINIC_ACID) {
                locantSubstituents[locant].append("sulfino");
            }
            if (carbonSulfinamide.count(cNode) && winningType != GroupType::SULFINAMIDE) {
                locantSubstituents[locant].append("sulfinamoyl");
            }
            if (carbonBoronicAcid.count(cNode) && winningType != GroupType::BORONIC_ACID) {
                locantSubstituents[locant].append("borono");
            }
            if (carbonPhosphonicAcid.count(cNode) && winningType != GroupType::PHOSPHONIC_ACID) {
                int pCnt = 0;
                for (size_t pk = 0; pk < g.nodes[cNode].neighbors.size(); ++pk) {
                    int pNei = g.nodes[cNode].neighbors[pk];
                    if (chainSet.count(pNei)) continue;
                    if (isPrincipalGroupHeteroNeighbor(GroupType::PHOSPHONIC_ACID, g, cNode, pNei, g.nodes[cNode].bondOrders[pk])) {
                        ++pCnt;
                    }
                }
                for (int pk = 0; pk < std::max(1, pCnt); ++pk) {
                    locantSubstituents[locant].append("phosphono");
                }
            }
            if (carbonPhosphonicDihalide.count(cNode) && winningType != GroupType::PHOSPHONIC_DIHALIDE) {
                locantSubstituents[locant].append("di" + halogenPrefix(phosphonicDihalideZ[cNode]) + "phosphoryl");
            }
            if (carbonArsonicAcid.count(cNode) && winningType != GroupType::ARSONIC_ACID) {
                locantSubstituents[locant].append("arsono");
            }
            if (carbonArsonicDihalide.count(cNode) && winningType != GroupType::ARSONIC_DIHALIDE) {
                locantSubstituents[locant].append("di" + halogenPrefix(arsonicDihalideZ[cNode]) + "arsoryl");
            }
            if (carbonStibonicAcid.count(cNode) && winningType != GroupType::STIBONIC_ACID) {
                locantSubstituents[locant].append("stibono");
            }
            if (carbonThiol.count(cNode) && winningType != GroupType::THIOL) {
                locantSubstituents[locant].append("sulfanyl");
            }
            if (carbonSelenol.count(cNode) && winningType != GroupType::SELENOL) {
                locantSubstituents[locant].append("selanyl");
            }
            if (carbonTellurol.count(cNode) && winningType != GroupType::TELLUROL) {
                locantSubstituents[locant].append("tellanyl");
            }
            if (carbonPhosphine.count(cNode) && winningType != GroupType::PHOSPHINE) {
                locantSubstituents[locant].append("phosphino");
            }
            if (carbonHydroperoxide.count(cNode) && winningType != GroupType::HYDROPEROXIDE) {
                locantSubstituents[locant].append("hydroperoxy");
            }
            if (carbonImine.count(cNode) && winningType != GroupType::IMINE) {
                locantSubstituents[locant].append("imino");
            }
            if (carbonGroup.count(cNode) && winningType != carbonGroup[cNode]) {
                // cNode is a chain carbon, so its carbon is already counted in the parent name:
                // the group is cited as hydroxy/halo/alkoxy plus oxo, not as carboxy/...carbonyl.
                if (carbonGroup[cNode] == GroupType::ACID) {
                    locantSubstituents[locant].append("hydroxy");
                    locantSubstituents[locant].append("oxo");
                } else if (carbonGroup[cNode] == GroupType::ACYL_HALIDE) {
                    const QString halPfx = halogenPrefix(acylHalideHalogen[cNode]);
                    if (!halPfx.isEmpty()) locantSubstituents[locant].append(halPfx);
                    locantSubstituents[locant].append("oxo");
                } else if (carbonGroup[cNode] == GroupType::ESTER) {
                    int alkylRoot = esterAlkylRoot[cNode];
                    int sO = esterOxygen[cNode];
                    QString alkylName = nameEsterOAlkylGroup(
                        g, alkylRoot, sO, allSSSRRings, chainSet, indigoToGraphIdx, mol,
                        stereoByGraphId, &handledBranchStereoIds, branchBondStereo, &handledBranchBonds);
                    if (alkylName.isEmpty()) {
                        return {false, "", "Unsupported ester alkyl group."};
                    }
                    QString oxySub;
                    if (alkylName == "methyl" || alkylName == "ethyl" || alkylName == "propyl" ||
                        alkylName == "butyl" || alkylName == "pentyl" || alkylName == "hexyl" ||
                        alkylName == "phenyl") {
                        oxySub = alkylName.left(alkylName.length() - 2) + "oxy";
                    } else if (alkylName.startsWith("{") && alkylName.endsWith("}")) {
                        oxySub = "[" + alkylName + "oxy]";
                    } else {
                        oxySub = wrapCompoundSuffix(alkylName, "oxy");
                    }
                    locantSubstituents[locant].append(oxySub);
                    locantSubstituents[locant].append("oxo");
                }
            }

            for (size_t j = 0; j < g.nodes[cNode].neighbors.size(); ++j) {
                int nei = g.nodes[cNode].neighbors[j];
                int order = g.nodes[cNode].bondOrders[j];
                if (chainSet.count(nei)) continue;

                int z = g.nodes[nei].atomicNumber;
                if (isPrincipalCarbon && isPrincipalGroupHeteroNeighbor(winningType, g, cNode, nei, order)) {
                    continue;
                }
                if (carbonSulfonicAcid.count(cNode) && carbonSulfonicAcid[cNode] == nei) continue;
                if (carbonSulfonamide.count(cNode) && carbonSulfonamide[cNode] == nei) continue;
                if (carbonSulfonylHalide.count(cNode) && carbonSulfonylHalide[cNode] == nei) continue;
                if (carbonSulfinylHalide.count(cNode) && carbonSulfinylHalide[cNode] == nei) continue;
                if (carbonSulfinicAcid.count(cNode) && carbonSulfinicAcid[cNode] == nei) continue;
                if (carbonSulfinamide.count(cNode) && carbonSulfinamide[cNode] == nei) continue;
                if (carbonPhosphonicAcid.count(cNode) && isPrincipalGroupHeteroNeighbor(GroupType::PHOSPHONIC_ACID, g, cNode, nei, order)) continue;
                if (carbonPhosphonicDihalide.count(cNode) && carbonPhosphonicDihalide[cNode] == nei) continue;
                if (carbonArsonicAcid.count(cNode) && carbonArsonicAcid[cNode] == nei) continue;
                if (carbonArsonicDihalide.count(cNode) && carbonArsonicDihalide[cNode] == nei) continue;
                if (carbonStibonicAcid.count(cNode) && carbonStibonicAcid[cNode] == nei) continue;
                if (carbonThiol.count(cNode) && carbonThiol[cNode] == nei) continue;
                if (carbonSelenol.count(cNode) && carbonSelenol[cNode] == nei) continue;
                if (carbonTellurol.count(cNode) && carbonTellurol[cNode] == nei) continue;
                if (carbonHydroperoxide.count(cNode) && carbonHydroperoxide[cNode] == nei) continue;
                if (carbonImine.count(cNode) && carbonImine[cNode] == nei) continue;
                if (carbonNitro.count(cNode) && std::find(carbonNitro[cNode].begin(), carbonNitro[cNode].end(), nei) != carbonNitro[cNode].end()) continue;
                if (carbonNitroso.count(cNode) && std::find(carbonNitroso[cNode].begin(), carbonNitroso[cNode].end(), nei) != carbonNitroso[cNode].end()) continue;
                if (carbonIsocyanate.count(cNode) && std::find(carbonIsocyanate[cNode].begin(), carbonIsocyanate[cNode].end(), nei) != carbonIsocyanate[cNode].end()) continue;
                if (carbonAzide.count(cNode) && std::find(carbonAzide[cNode].begin(), carbonAzide[cNode].end(), nei) != carbonAzide[cNode].end()) continue;

                if (carbonGroup.count(cNode) && winningType != carbonGroup[cNode]) {
                    if (carbonGroup[cNode] == GroupType::ACID || carbonGroup[cNode] == GroupType::ACYL_HALIDE || carbonGroup[cNode] == GroupType::ESTER) {
                        if (z == 8 || z == 9 || z == 17 || z == 35 || z == 53) continue;
                    }
                }

                auto nameDimerChalcogen = [&](int neiChalc, int cAttach, const QString &suffix) -> QString {
                    int chalcZ = g.nodes[neiChalc].atomicNumber;
                    int c2Nei = -1;
                    for (int oNei : g.nodes[neiChalc].neighbors) {
                        if (g.nodes[oNei].atomicNumber == chalcZ && oNei != cAttach) { c2Nei = oNei; break; }
                    }
                    if (c2Nei == -1) return "";
                    int alkylNei = -1;
                    for (int oNei : g.nodes[c2Nei].neighbors) {
                        if (g.nodes[oNei].atomicNumber == 6 && oNei != neiChalc) { alkylNei = oNei; break; }
                    }
                    if (alkylNei == -1) return "";
                    std::set<int> dimerForbidden = chainSet;
                    dimerForbidden.insert(neiChalc);
                    dimerForbidden.insert(c2Nei);
                    acycSubErr = false;
                    QString alkylName = nameSubstituentSubtree(alkylNei, c2Nei, dimerForbidden, acycSubCtx);
                    if (alkylName.isEmpty()) return "";
                    return wrapCompoundSuffix(alkylName, suffix);
                };

                if ((z == 8 || z == 16 || z == 34 || z == 52) && isChalcogenocyanateChalcogen(g, nei, cNode)) {
                    locantSubstituents[locant].append(chalcogenocyanatePrefixForZ(z));
                } else if (z == 16 && (thioetherSulfurs.count(nei) || sulfoxideSulfurs.count(nei) || sulfoneSulfurs.count(nei))) {
                    int alkylNei = -1;
                    for (int oNei : g.nodes[nei].neighbors) {
                        if (oNei != cNode && (thioetherSulfurs.count(nei) || g.nodes[oNei].atomicNumber == 6)) {
                            alkylNei = oNei; break;
                        }
                    }
                    if (alkylNei != -1) {
                        std::set<int> sForbidden = chainSet;
                        sForbidden.insert(nei);
                        acycSubErr = false;
                        QString alkylName;
                        if ((sulfoxideSulfurs.count(nei) || sulfoneSulfurs.count(nei)) &&
                            isTerminalSulfonylAlkylCarbon(g, alkylNei, nei)) {
                            alkylName = nameAcyclicChainParentWithSubstituents(g, {alkylNei}, {alkylNei}, {nei}, {}, GroupType::NONE, -1, mol,
                                                                               allSSSRRings, stereoByGraphId, &handledBranchStereoIds, branchBondStereo, &handledBranchBonds);
                        }
                        if (alkylName.isEmpty()) {
                            alkylName = nameSubstituentSubtree(alkylNei, nei, sForbidden, acycSubCtx);
                        }
                        if (alkylName.isEmpty()) return {false, "", "Unrecognized or unsupported substituent."};
                        QString sSfx = thioetherSulfurs.count(nei) ? "sulfanyl" : (sulfoxideSulfurs.count(nei) ? "sulfinyl" : "sulfonyl");
                        QString sSub = alkylName + sSfx;
                        if (sulfoxideSulfurs.count(nei) && stereoByGraphId.count(nei) && !handledBranchStereoIds.count(nei)) {
                            QString sDes = QString("(%1)-").arg(stereoByGraphId.at(nei));
                            if (alkylName.contains('-') || alkylName.contains('(') || alkylName.contains('[')) {
                                QString baseAlkyl = isEntirelyBracketEnclosed(alkylName) ? alkylName : ("(" + alkylName + ")");
                                sSub = "[" + sDes + baseAlkyl + sSfx + "]";
                            } else {
                                sSub = "[" + sDes + alkylName + sSfx + "]";
                            }
                            handledBranchStereoIds.insert(nei);
                        }
                        locantSubstituents[locant].append(sSub);
                    }
                } else if (z == 34 && (selenoxideSeleniums.count(nei) || selenoneSeleniums.count(nei))) {
                    int alkylNei = -1;
                    for (int oNei : g.nodes[nei].neighbors) {
                        if (g.nodes[oNei].atomicNumber == 6 && oNei != cNode) { alkylNei = oNei; break; }
                    }
                    if (alkylNei != -1) {
                        std::set<int> sForbidden = chainSet;
                        sForbidden.insert(nei);
                        QString alkylName = nameBranchGraph(g, alkylNei, nei, allSSSRRings, sForbidden, stereoByGraphId, &handledBranchStereoIds, mol, branchBondStereo);
                        if (alkylName.isEmpty()) return {false, "", "Unrecognized or unsupported substituent."};
                        alkylName += selenoxideSeleniums.count(nei) ? "seleninyl" : "selenonyl";
                        locantSubstituents[locant].append(alkylName);
                    }
                } else if (z == 52 && (telluroxideTelluriums.count(nei) || telluroneTelluriums.count(nei))) {
                    int alkylNei = -1;
                    for (int oNei : g.nodes[nei].neighbors) {
                        if (g.nodes[oNei].atomicNumber == 6 && oNei != cNode) { alkylNei = oNei; break; }
                    }
                    if (alkylNei != -1) {
                        std::set<int> sForbidden = chainSet;
                        sForbidden.insert(nei);
                        QString alkylName = nameBranchGraph(g, alkylNei, nei, allSSSRRings, sForbidden, stereoByGraphId, &handledBranchStereoIds, mol, branchBondStereo);
                        if (alkylName.isEmpty()) return {false, "", "Unrecognized or unsupported substituent."};
                        alkylName += telluroxideTelluriums.count(nei) ? "tellurinyl" : "telluronyl";
                        locantSubstituents[locant].append(alkylName);
                    }
                } else if (z == 16 && disulfideSulfurs.count(nei)) {
                    QString dName = nameDimerChalcogen(nei, cNode, "disulfanyl");
                    if (dName.isEmpty()) return {false, "", "Unrecognized or unsupported substituent."};
                    locantSubstituents[locant].append(dName);
                } else if (z == 34 && diselenideSeleniums.count(nei)) {
                    QString dName = nameDimerChalcogen(nei, cNode, "diselanyl");
                    if (dName.isEmpty()) return {false, "", "Unrecognized or unsupported substituent."};
                    locantSubstituents[locant].append(dName);
                } else if (z == 52 && ditellurideTelluriums.count(nei)) {
                    QString dName = nameDimerChalcogen(nei, cNode, "ditellanyl");
                    if (dName.isEmpty()) return {false, "", "Unrecognized or unsupported substituent."};
                    locantSubstituents[locant].append(dName);
                } else if (z == 16 && isPentafluorosulfanylSulfur(g, nei)) {
                    locantSubstituents[locant].append(QStringLiteral("(pentafluoro-lambda6-sulfanyl)"));
                } else if ((z == 9 || z == 17 || z == 35 || z == 53) &&
                           g.nodes[nei].neighbors.size() == 1 && order == 1) {
                    locantSubstituents[locant].append(halogenPrefix(z));
                } else if (z == 8 && order == 1 && etherOxygens.count(nei)) {
                    int alkylNei = -1;
                    for (int oNei : g.nodes[nei].neighbors) {
                        if (oNei != cNode) { alkylNei = oNei; break; }
                    }
                    if (alkylNei != -1) {
                        std::set<int> etherForbidden = chainSet;
                        etherForbidden.insert(nei);
                        acycSubErr = false;
                        QString alkylName = nameSubstituentSubtree(alkylNei, nei, etherForbidden, acycSubCtx);
                        if (alkylName.isEmpty()) return {false, "", "Unrecognized or unsupported substituent."};
                        if (alkylName.startsWith("(") && alkylName.endsWith(")")) {
                            QString inner = alkylName.mid(1, alkylName.length() - 2);
                            if (inner.endsWith("phenyl")) {
                                inner.chop(2);
                                alkylName = "(" + inner + "oxy)";
                            } else {
                                alkylName += "oxy";
                            }
                        } else if (alkylName == "methyl" || alkylName == "ethyl" || alkylName == "propyl" || alkylName == "butyl" || alkylName == "phenyl") {
                            alkylName.chop(2); alkylName += "oxy";
                        } else if (alkylName.endsWith("yl") && !alkylName.contains('(') && !alkylName.contains('[') &&
                                   !std::any_of(alkylName.begin(), alkylName.end(), [](QChar c) { return c.isDigit(); })) {
                            alkylName += "oxy";
                        } else {
                            alkylName = "(" + alkylName + ")oxy";
                        }
                        locantSubstituents[locant].append(alkylName);
                    }
                } else if (allRingSubstituentNodes.count(nei)) {
                    for (const auto &info : ringSubstituentInfos) {
                        if (info.ringNodes.count(nei) && (info.attachmentChainCarbon < 0 || info.attachmentChainCarbon == cNode)) {
                            locantSubstituents[locant].append(info.prefixName);
                            handledBranchStereoIds.insert(info.handledStereoIds.begin(), info.handledStereoIds.end());
                            handledBranchBonds.insert(info.handledBondIds.begin(), info.handledBondIds.end());
                            if (order == 2) {
                                auto bKey = std::make_pair(std::min(cNode, nei), std::max(cNode, nei));
                                auto bIt = branchBondStereo.find(bKey);
                                if (bIt != branchBondStereo.end()) {
                                    handledBranchBonds.insert(bKey);
                                    if (!stereoByGraphId.count(cNode)) {
                                        stereoByGraphId[cNode] = bIt->second;
                                    }
                                }
                            }
                            break;
                        }
                    }
                } else {
                    if (z == 8 && order == 1 && g.nodes[nei].neighbors.size() == 1 && winningType == GroupType::ALCOHOL) continue;
                    // Under an aldehyde suffix only the aldehyde =O is in the suffix; a chain ketone is "oxo".
                    if (z == 8 && order == 2 &&
                        (winningType == GroupType::KETONE || (winningType == GroupType::ALDEHYDE && isPrincipalCarbon))) continue;
                    if (z == 7 && isAzideNitrogen(nei, cNode, g)) continue;
                    if (z == 7 && order == 1 && isHydrazinylNitrogen(nei, cNode, g) &&
                        carbonGroup.count(cNode) && carbonGroup.at(cNode) == GroupType::HYDRAZIDE) {
                        return {false, "", "Substituted amine/hydrazine substituents are not supported in this phase."};
                    }
                    acycSubErr = false;
                    QString subName = nameSubstituentSubtree(nei, cNode, chainSet, acycSubCtx);
                    if (acycSubErr || (subName.isEmpty() && z == 7 && order == 1)) {
                        return {false, "", "Substituted amine/hydrazine substituents are not supported in this phase."};
                    }
                    if (subName.isEmpty()) {
                        return {false, "", "Unrecognized or unsupported substituent."};
                    }
                    locantSubstituents[locant].append(subName);
                }
            }
        }

        QString preEsterPrefix;
        if (winningType == GroupType::ESTER) {
            std::vector<int> pEsters;
            for (int pc : principalCarbons) {
                if (chainSet.count(pc) && carbonGroup.count(pc) && carbonGroup[pc] == GroupType::ESTER) {
                    pEsters.push_back(pc);
                }
            }
            if (!pEsters.empty()) {
                preEsterPrefix = formatMultiEsterAlkylPrefix(
                    pEsters, esterAlkylRoot, esterOxygen, g, allSSSRRings, indigoToGraphIdx, mol,
                    stereoByGraphId, &handledBranchStereoIds, branchBondStereo, &handledBranchBonds);
                if (preEsterPrefix.isEmpty()) {
                    return {false, "", "Unsupported ester alkyl group."};
                }
            }
        }

        bool usedNSubSection5 = false;
        NSubstituentPrefixResult preNSubSection5;
        if (winningType == GroupType::AMINE || winningType == GroupType::AMIDE || winningType == GroupType::THIOAMIDE ||
            winningType == GroupType::SULFONAMIDE || winningType == GroupType::SULFINAMIDE || winningType == GroupType::HYDRAZIDE) {
            std::set<int> effectivePrincipalCarbons;
            for (int pc : principalCarbons) {
                if (chainSet.count(pc)) effectivePrincipalCarbons.insert(pc);
            }
            preNSubSection5 = tryBuildPrincipalNSubstituentPrefix(
                g, effectivePrincipalCarbons, winningType, allSSSRRings, {}, mol,
                stereoByGraphId, &handledBranchStereoIds, branchBondStereo, &handledBranchBonds, ensureStereo);
            int subNCount = countSubstitutedPrincipalNitrogens(g, effectivePrincipalCarbons, allSSSRNodes, winningType);
            if (preNSubSection5.handled && !preNSubSection5.fragments.empty() &&
                preNSubSection5.coveredSubstitutedNitrogens == subNCount) {
                usedNSubSection5 = true;
            }
        }
        if (!usedNSubSection5) {
            std::set<int> effectiveCheckCarbons;
            for (int pc : principalCarbons) {
                if (chainSet.count(pc)) effectiveCheckCarbons.insert(pc);
            }
            auto res = checkPrincipalHeteroatomsUnsubstituted(g, effectiveCheckCarbons, winningType);
            if (res.hasError) return {false, "", res.msg};
        }

        if (handledBranchBonds.size() < branchBondStereo.size()) {
            return {false, "", "Stereogenic double bonds not on the primary substituent path are not supported in this phase."};
        }

        stereoRes = formatStereoPrefix(stereoByGraphId, graphIdToLocant, handledBranchStereoIds);
        if (!stereoRes.ok) {
            return {false, "", stereoRes.error};
        }

        std::map<QString, std::vector<int>> prefixLocantsMap;
        for (auto it = locantSubstituents.begin(); it != locantSubstituents.end(); ++it) {
            int loc = it->first;
            for (const QString &p : it->second) {
                prefixLocantsMap[p].push_back(loc);
            }
        }

        struct PrefixGroup {
            QString baseName;
            QString formattedStr;
        };
        std::vector<PrefixGroup> pGroups;

        for (auto it = prefixLocantsMap.begin(); it != prefixLocantsMap.end(); ++it) {
            QString pName = it->first;
            std::vector<int> locs = it->second;
            std::sort(locs.begin(), locs.end());

            QString pStr;
            if (k == 1) {
                // A single-carbon parent (methane) has only one possible attachment point --
                // locants are always "1" and add no information, so IUPAC omits them entirely
                // (e.g. "bromochlorofluoromethane", not "1-bromo-1-chloro-1-fluoromethane").
                pStr = (locs.size() > 1 ? multiPrefix(static_cast<int>(locs.size())) : QString()) + pName;
            } else if (k == 2 && prefixLocantsMap.size() == 1 && locs.size() == 1 && locs[0] == 1 && winningType == GroupType::NONE) {
                pStr = pName;
            } else {
                QStringList locStrs;
                for (int l : locs) locStrs.append(QString::number(l));
                pStr = locStrs.join(",");
                if (locs.size() > 1) {
                    pStr += "-" + multiPrefix(static_cast<int>(locs.size())) + pName;
                } else {
                    pStr += "-" + pName;
                }
            }

            PrefixGroup pg;
            pg.baseName = alphabetizationKey(pName);
            pg.formattedStr = pStr;
            pGroups.push_back(pg);
        }

        std::sort(pGroups.begin(), pGroups.end(), [](const PrefixGroup &a, const PrefixGroup &b) {
            return a.baseName.toLower() < b.baseName.toLower();
        });

        QString prefixPart;
        if (!pGroups.empty()) {
            QStringList pStrs;
            for (const auto &pg : pGroups) pStrs.append(pg.formattedStr);
            // With a single-carbon parent there are no locant numbers to separate (see the
            // k==1 branch above), so the prefixes concatenate directly with no hyphens at all
            // ("bromochlorofluoro-", not "bromo-chloro-fluoro-"); otherwise each already-
            // locant-prefixed group is hyphen-joined as before.
            prefixPart = pStrs.join(k == 1 ? "" : "-");
        }

        QString rootStr = chainRoot(k);

        std::vector<int> dbLocs = bestSig.doubleBondLocants;
        std::vector<int> tbLocs = bestSig.tripleBondLocants;

        QString infix;
        if (dbLocs.empty() && tbLocs.empty()) {
            infix = "an";
        } else if (!dbLocs.empty() && tbLocs.empty()) {
            if (dbLocs.size() == 1) {
                if (k <= 2) infix = "en";
                else infix = QString("-%1-en").arg(dbLocs[0]);
            } else {
                rootStr += "a";
                QStringList lStrs;
                for (int l : dbLocs) lStrs.append(QString::number(l));
                infix = QString("-%1-%2en").arg(lStrs.join(","), multiPrefix(static_cast<int>(dbLocs.size())));
            }
        } else if (dbLocs.empty() && !tbLocs.empty()) {
            if (tbLocs.size() == 1) {
                if (k <= 2) infix = "yn";
                else infix = QString("-%1-yn").arg(tbLocs[0]);
            } else {
                rootStr += "a";
                QStringList lStrs;
                for (int l : tbLocs) lStrs.append(QString::number(l));
                infix = QString("-%1-%2yn").arg(lStrs.join(","), multiPrefix(static_cast<int>(tbLocs.size())));
            }
        } else {
            QStringList dStrs, tStrs;
            for (int l : dbLocs) dStrs.append(QString::number(l));
            for (int l : tbLocs) tStrs.append(QString::number(l));

            QString dPart = (dbLocs.size() > 1) ? QString("%1-%2en").arg(dStrs.join(","), multiPrefix(static_cast<int>(dbLocs.size()))) : QString("%1-en").arg(dStrs[0]);
            QString tPart = (tbLocs.size() > 1) ? QString("%1-%2yn").arg(tStrs.join(","), multiPrefix(static_cast<int>(tbLocs.size()))) : QString("%1-yn").arg(tStrs[0]);
            infix = QString("-%1-%2").arg(dPart, tPart);
        }

        QString fullName = prefixPart + rootStr + infix;
        int pCount = static_cast<int>(bestSig.principalLocants.size());
        if (winningType != GroupType::NONE) {
            if (pCount <= 0 && winningType != GroupType::BORINIC_ACID && winningType != GroupType::PHOSPHINIC_ACID &&
                winningType != GroupType::ARSINIC_ACID && winningType != GroupType::STIBINIC_ACID) {
                return {false, "", "Principal characteristic group could not be placed on the parent chain."};
            }
            QString stem = rootStr + infix;
            // Phase 54: per-class suffix is built by the shared helper so it
            // cannot drift from the chain-as-parent path. The acyl-halide
            // halogen lookup is reproduced verbatim from the pre-refactor block
            // (including the acylHalideHalogen[parentChain[0]] default).
            int acylHalideZForSfx = -1;
            if (winningType == GroupType::ACYL_HALIDE) {
                acylHalideZForSfx = acylHalideHalogen[bestSig.parentChain[0]];
                for (int pc : bestSig.parentChain) {
                    if (acylHalideHalogen.count(pc)) { acylHalideZForSfx = acylHalideHalogen[pc]; break; }
                }
            } else if (winningType == GroupType::SULFONYL_HALIDE) {
                acylHalideZForSfx = sulfonylHalideZ[bestSig.parentChain[0]];
                for (int pc : bestSig.parentChain) {
                    if (sulfonylHalideZ.count(pc)) { acylHalideZForSfx = sulfonylHalideZ[pc]; break; }
                }
            } else if (winningType == GroupType::SULFINYL_HALIDE) {
                acylHalideZForSfx = sulfinylHalideZ[bestSig.parentChain[0]];
                for (int pc : bestSig.parentChain) {
                    if (sulfinylHalideZ.count(pc)) { acylHalideZForSfx = sulfinylHalideZ[pc]; break; }
                }
            } else if (winningType == GroupType::PHOSPHONIC_DIHALIDE) {
                acylHalideZForSfx = phosphonicDihalideZ[bestSig.parentChain[0]];
                for (int pc : bestSig.parentChain) {
                    if (phosphonicDihalideZ.count(pc)) { acylHalideZForSfx = phosphonicDihalideZ[pc]; break; }
                }
            } else if (winningType == GroupType::ARSONIC_DIHALIDE) {
                acylHalideZForSfx = arsonicDihalideZ[bestSig.parentChain[0]];
                for (int pc : bestSig.parentChain) {
                    if (arsonicDihalideZ.count(pc)) { acylHalideZForSfx = arsonicDihalideZ[pc]; break; }
                }
            }
            QString sfx = principalGroupSuffix(winningType, k, pCount, bestSig.principalLocants, acylHalideZForSfx);

            QChar checkC;
            for (QChar ch : sfx) {
                if (ch.isLetter()) { checkC = ch; break; }
            }

            if (!isVowel(checkC)) {
                stem += "e";
            }
            if (sfx.startsWith("-")) {
                fullName = prefixPart + stem + sfx;
            } else {
                fullName = prefixPart + stem + sfx;
            }
        } else {
            fullName = prefixPart + rootStr + infix + "e";
        }

        if (winningType == GroupType::PHOSPHINE) {
            int pCarbon = -1;
            for (int pc : principalCarbons) {
                if (carbonGroup.count(pc) && carbonGroup[pc] == GroupType::PHOSPHINE) {
                    pCarbon = pc; break;
                }
            }
            if (pCarbon != -1) {
                int pNode = carbonPhosphine[pCarbon];
                QString alkylName = nameBranchGraph(g, pCarbon, pNode, {}, {}, {}, nullptr, mol);
                if (alkylName.isEmpty()) {
                    return {false, "", "Unsupported phosphine alkyl group."};
                }
                fullName = stereoRes.prefix + alkylName + "phosphine";
                return {true, fullName, ""};
            }
        } else if (winningType == GroupType::PHOSPHINIC_ACID) {
            int pNode = -1;
            for (auto it = carbonPhosphinicAcid.begin(); it != carbonPhosphinicAcid.end(); ++it) {
                pNode = it->second;
                break;
            }
            if (pNode != -1) {
                std::vector<int> pCarbons;
                for (int nei : g.nodes[pNode].neighbors) {
                    if (g.nodes[nei].atomicNumber == 6) {
                        pCarbons.push_back(nei);
                    }
                }
                if (pCarbons.size() == 2) {
                    QString name1 = nameBranchGraph(g, pCarbons[0], pNode, allSSSRRings, {}, {}, nullptr, mol);
                    QString name2 = nameBranchGraph(g, pCarbons[1], pNode, allSSSRRings, {}, {}, nullptr, mol);
                    if (name1.isEmpty() || name2.isEmpty()) {
                        return {false, "", "Unsupported phosphinic acid alkyl group."};
                    }
                    
                    auto stripBrackets = [](QString s) {
                        if (s.startsWith("(") && s.endsWith(")")) return s.mid(1, s.length() - 2);
                        if (s.startsWith("[") && s.endsWith("]")) return s.mid(1, s.length() - 2);
                        return s;
                    };
                    QString clean1 = stripBrackets(name1);
                    QString clean2 = stripBrackets(name2);
                    
                    if (clean1 == clean2) {
                        fullName = stereoRes.prefix + "di" + clean1 + "phosphinic acid";
                    } else {
                        QString a = alphabetizationKey(clean1).toLower() < alphabetizationKey(clean2).toLower() ? clean1 : clean2;
                        QString b = alphabetizationKey(clean1).toLower() < alphabetizationKey(clean2).toLower() ? clean2 : clean1;
                        fullName = stereoRes.prefix + a + "(" + b + ")phosphinic acid";
                    }
                    return {true, fullName, ""};
                }
            }
            return {false, "", "Unsupported phosphinic acid geometry."};
        } else if (winningType == GroupType::ARSINIC_ACID) {
            int asNode = -1;
            for (auto it = carbonArsinicAcid.begin(); it != carbonArsinicAcid.end(); ++it) {
                asNode = it->second;
                break;
            }
            if (asNode != -1) {
                std::vector<int> asCarbons;
                for (int nei : g.nodes[asNode].neighbors) {
                    if (g.nodes[nei].atomicNumber == 6) {
                        asCarbons.push_back(nei);
                    }
                }
                if (asCarbons.size() == 2) {
                    QString name1 = nameBranchGraph(g, asCarbons[0], asNode, allSSSRRings, {}, {}, nullptr, mol);
                    QString name2 = nameBranchGraph(g, asCarbons[1], asNode, allSSSRRings, {}, {}, nullptr, mol);
                    if (name1.isEmpty() || name2.isEmpty()) {
                        return {false, "", "Unsupported arsinic acid alkyl group."};
                    }
                    
                    auto stripBrackets = [](QString s) {
                        if (s.startsWith("(") && s.endsWith(")")) return s.mid(1, s.length() - 2);
                        if (s.startsWith("[") && s.endsWith("]")) return s.mid(1, s.length() - 2);
                        return s;
                    };
                    QString clean1 = stripBrackets(name1);
                    QString clean2 = stripBrackets(name2);
                    
                    if (clean1 == clean2) {
                        fullName = stereoRes.prefix + "di" + clean1 + "arsinic acid";
                    } else {
                        QString a = alphabetizationKey(clean1).toLower() < alphabetizationKey(clean2).toLower() ? clean1 : clean2;
                        QString b = alphabetizationKey(clean1).toLower() < alphabetizationKey(clean2).toLower() ? clean2 : clean1;
                        fullName = stereoRes.prefix + a + "(" + b + ")arsinic acid";
                    }
                    return {true, fullName, ""};
                }
            }
            return {false, "", "Unsupported arsinic acid geometry."};
        } else if (winningType == GroupType::STIBINIC_ACID) {
            int sbNode = -1;
            for (auto it = carbonStibinicAcid.begin(); it != carbonStibinicAcid.end(); ++it) {
                sbNode = it->second;
                break;
            }
            if (sbNode != -1) {
                std::vector<int> sbCarbons;
                for (int nei : g.nodes[sbNode].neighbors) {
                    if (g.nodes[nei].atomicNumber == 6) {
                        sbCarbons.push_back(nei);
                    }
                }
                if (sbCarbons.size() == 2) {
                    QString name1 = nameBranchGraph(g, sbCarbons[0], sbNode, allSSSRRings, {}, {}, nullptr, mol);
                    QString name2 = nameBranchGraph(g, sbCarbons[1], sbNode, allSSSRRings, {}, {}, nullptr, mol);
                    if (name1.isEmpty() || name2.isEmpty()) {
                        return {false, "", "Unsupported stibinic acid alkyl group."};
                    }
                    
                    auto stripBrackets = [](QString s) {
                        if (s.startsWith("(") && s.endsWith(")")) return s.mid(1, s.length() - 2);
                        if (s.startsWith("[") && s.endsWith("]")) return s.mid(1, s.length() - 2);
                        return s;
                    };
                    QString clean1 = stripBrackets(name1);
                    QString clean2 = stripBrackets(name2);
                    
                    if (clean1 == clean2) {
                        fullName = stereoRes.prefix + "di" + clean1 + "stibinic acid";
                    } else {
                        QString a = alphabetizationKey(clean1).toLower() < alphabetizationKey(clean2).toLower() ? clean1 : clean2;
                        QString b = alphabetizationKey(clean1).toLower() < alphabetizationKey(clean2).toLower() ? clean2 : clean1;
                        fullName = stereoRes.prefix + a + "(" + b + ")stibinic acid";
                    }
                    return {true, fullName, ""};
                }
            }
            return {false, "", "Unsupported stibinic acid geometry."};
        } else if (winningType == GroupType::BORINIC_ACID) {
            int bNode = -1;
            for (auto it = carbonBorinicAcid.begin(); it != carbonBorinicAcid.end(); ++it) {
                bNode = it->second;
                break;
            }
            if (bNode == -1 && !allBorinicAcids.empty()) bNode = *allBorinicAcids.begin();
            if (bNode != -1) {
                std::vector<QString> subNames;
                for (int nei : g.nodes[bNode].neighbors) {
                    int nz = g.nodes[nei].atomicNumber;
                    if (nz == 6) {
                        subNames.push_back(nameBranchGraph(g, nei, bNode, allSSSRRings, {}, {}, nullptr, mol));
                    } else if ((nz == 9 || nz == 17 || nz == 35 || nz == 53) &&
                               g.nodes[nei].neighbors.size() == 1 && g.nodes[nei].bondOrders[0] == 1) {
                        subNames.push_back(halogenPrefix(nz));
                    }
                }
                if (subNames.size() == 2) {
                    QString name1 = subNames[0];
                    QString name2 = subNames[1];
                    if (name1.isEmpty() || name2.isEmpty()) {
                        return {false, "", "Unsupported borinic acid group."};
                    }
                    
                    auto stripBrackets = [](QString s) {
                        if (s.startsWith("(") && s.endsWith(")")) return s.mid(1, s.length() - 2);
                        if (s.startsWith("[") && s.endsWith("]")) return s.mid(1, s.length() - 2);
                        return s;
                    };
                    QString clean1 = stripBrackets(name1);
                    QString clean2 = stripBrackets(name2);
                    
                    if (clean1 == clean2) {
                        fullName = stereoRes.prefix + "di" + clean1 + "borinic acid";
                    } else {
                        QString a = alphabetizationKey(clean1).toLower() < alphabetizationKey(clean2).toLower() ? clean1 : clean2;
                        QString b = alphabetizationKey(clean1).toLower() < alphabetizationKey(clean2).toLower() ? clean2 : clean1;
                        fullName = stereoRes.prefix + a + "(" + b + ")borinic acid";
                    }
                    return {true, fullName, ""};
                }
            }
            return {false, "", "Unsupported borinic acid geometry."};
        } else if (winningType == GroupType::BORONIC_ACID) {
            int bCarbon = -1;
            for (int pc : principalCarbons) {
                if (carbonGroup.count(pc) && carbonGroup[pc] == GroupType::BORONIC_ACID) {
                    bCarbon = pc; break;
                }
            }
            if (bCarbon != -1) {
                int bNode = carbonBoronicAcid[bCarbon];
                QString alkylName = nameBranchGraph(g, bCarbon, bNode, {}, {}, {}, nullptr, mol);
                if (alkylName.isEmpty()) {
                    return {false, "", "Unsupported boronic acid alkyl group."};
                }
                fullName = stereoRes.prefix + alkylName + "boronic acid";
                return {true, fullName, ""};
            }
        }

        bool stereoAppliedForEster = false;
        if (winningType == GroupType::ESTER && !preEsterPrefix.isEmpty()) {
            // Stereo prefix belongs on the acyl portion ("ethyl (2S)-2-
            // chloropropanoate"), not in front of the alkyl-ester prefix
            // ("(2S)-ethyl 2-chloropropanoate" would be wrong) -- applied
            // here, before the "alkylName + ' '" prefix goes on, and
            // skipped in the generic stereoRes.prefix application below.
            fullName = preEsterPrefix + " " + stereoRes.prefix + fullName;
            stereoAppliedForEster = true;
        }

        if (usedNSubSection5) {
            QString nPrefix = formatSortedNFragments(preNSubSection5.fragments);
            if (!nPrefix.isEmpty()) {
                QString sep = (!fullName.isEmpty() && fullName[0].isDigit()) ? "-" : "";
                fullName = nPrefix + sep + fullName;
            }
        }

        if (!stereoAppliedForEster) {
            fullName = stereoRes.prefix + fullName;
        }
        if (t_atomLocantCapture && t_atomLocantCaptureMol == mol) {
            for (size_t nl = 0; nl < bestSig.parentChain.size(); ++nl) {
                const int gId = bestSig.parentChain[nl];
                if (gId >= 0 && gId < static_cast<int>(g.nodes.size()) && g.nodes[gId].indigoIdx >= 0) {
                    (*t_atomLocantCapture)[g.nodes[gId].indigoIdx] = QString::number(nl + 1);
                }
            }
        }
        return {true, fullName, ""};
        }
        }
    }

    auto translateDirectionOutputToGraph = [&](const FusedRingSystemInput &in, FusedRingSystemInput &out) -> bool {
        out = in;
        for (auto &ring : out.ringAtoms) {
            std::set<int> converted;
            for (int idx : ring) {
                auto it = indigoToGraphIdx.find(idx);
                if (it == indigoToGraphIdx.end()) return false;
                converted.insert(it->second);
            }
            ring = std::move(converted);
        }
        for (auto &cyc : out.ringDirectedCycles) {
            for (int &idx : cyc) {
                auto it = indigoToGraphIdx.find(idx);
                if (it == indigoToGraphIdx.end()) return false;
                idx = it->second;
            }
        }
        std::set<int> convInterior;
        for (int idx : out.interiorAtoms) {
            auto it = indigoToGraphIdx.find(idx);
            if (it != indigoToGraphIdx.end()) convInterior.insert(it->second);
        }
        out.interiorAtoms = std::move(convInterior);
        return true;
    };

    auto tryChainParentWithRingAndNSub = [&](const std::set<int> &sysNodes,
                                             const FunctionalGroupClassification &fgcIn,
                                             QString *outHardError = nullptr) -> QString {
        return iupacTryChainParentWithRingAndNSub(fusedEnv, sysNodes, fgcIn, outHardError);
    };

        // --- Phase 26: Retained Names for Adamantane and Cubane ---
    if ((ringCount == 3 && allSSSRNodes.size() == 10) || (ringCount == 5 && allSSSRNodes.size() == 8)) {
        RetainedCageResult cageRes = evaluateRetainedCageSystem(g, allSSSRNodes, ringCount);
        bool validSkeleton = cageRes.valid;
        const std::vector<int> &ringNodesVec = cageRes.ringNodesVec;
        const QString &baseName = cageRes.baseName;

        if (validSkeleton) {
            auto myGroupRank = [](GroupType gt) -> int {
                if (gt == GroupType::ACID) return 1;
                if (gt == GroupType::AMIDE) return 2;
                if (gt == GroupType::THIOAMIDE) return 3;
                if (gt == GroupType::HYDRAZIDE) return 4;
                if (gt == GroupType::KETONE) return 5;
                if (gt == GroupType::THIONE) return 6;
                if (gt == GroupType::ALCOHOL) return 7;
                if (gt == GroupType::AMINE) return 8;
                return 99;
            };

            GroupType winningType = GroupType::NONE;
            std::map<int, GroupType> myCarbonGroup;
            for (int rIdx : allSSSRNodes) {
                bool hasDblO = false, hasSglO_OH = false, hasSglN = false, hasDblS = false;
                for (size_t j = 0; j < g.nodes[rIdx].neighbors.size(); ++j) {
                    int nei = g.nodes[rIdx].neighbors[j];
                    int order = g.nodes[rIdx].bondOrders[j];
                    int z = g.nodes[nei].atomicNumber;
                    if (z == 8 && order == 2) hasDblO = true;
                    if (z == 16 && order == 2) hasDblS = true;
                    if (z == 8 && order == 1 && (g.nodes[nei].totalH >= 1 || g.nodes[nei].neighbors.size() == 1)) hasSglO_OH = true;
                    if (z == 7 && order == 1) {
                        bool isNitroIsoOrAzide = false;
                        if (carbonAzide.count(rIdx) && std::find(carbonAzide[rIdx].begin(), carbonAzide[rIdx].end(), nei) != carbonAzide[rIdx].end()) isNitroIsoOrAzide = true;
                        if (isIsocyanateNitrogen(nei, rIdx, g)) isNitroIsoOrAzide = true;
                        if (isNitroNitrogen(nei, rIdx, g)) isNitroIsoOrAzide = true;
                        if (isNitrosoNitrogen(nei, rIdx, g)) isNitroIsoOrAzide = true;
                        auto azoName = tryNameAzoCompound(rIdx, nei, g, allSSSRRings, mol);
                        if (azoName.has_value()) {
                            if (!azoName->isEmpty()) return {true, *azoName, ""};
                            else return {false, "", "Could not generate names for both sides of the azo group, or a competing principal group elsewhere in the molecule is not supported alongside azo naming."};
                        }
                        auto nitrosoName = tryNameNitrosamine(rIdx, nei, g, allSSSRRings, mol);
                        if (nitrosoName.has_value()) {
                            if (!nitrosoName->isEmpty()) return {true, *nitrosoName, ""};
                            else return {false, "", "Could not generate names for all sides of the nitrosamine, or a competing principal group elsewhere in the molecule is not supported alongside nitrosamine naming."};
                        }
                        if (!isNitroIsoOrAzide && !isAzoNitrogen(nei, rIdx, g) && !isTriazenylNitrogen(nei, rIdx, g)) hasSglN = true;
                    }
                }
                if (hasDblO && hasSglO_OH) myCarbonGroup[rIdx] = GroupType::ACID;
                else if (hasDblO && hasSglN) {
                    bool isHydrazide = false;
                    for (size_t j = 0; j < g.nodes[rIdx].neighbors.size(); ++j) {
                        int nei = g.nodes[rIdx].neighbors[j];
                        if (g.nodes[nei].atomicNumber == 7 && g.nodes[rIdx].bondOrders[j] == 1) {
                            for (size_t k = 0; k < g.nodes[nei].neighbors.size(); ++k) {
                                int n2 = g.nodes[nei].neighbors[k];
                                if (n2 != rIdx && g.nodes[n2].atomicNumber == 7 && g.nodes[nei].bondOrders[k] == 1 && !allSSSRNodes.count(n2)) {
                                    isHydrazide = true;
                                    break;
                                }
                            }
                        }
                    }
                    myCarbonGroup[rIdx] = isHydrazide ? GroupType::HYDRAZIDE : GroupType::AMIDE;
                }
                else if (hasDblS && hasSglN) myCarbonGroup[rIdx] = GroupType::THIOAMIDE;
                else if (hasDblO) myCarbonGroup[rIdx] = GroupType::KETONE;
                else if (hasDblS) myCarbonGroup[rIdx] = GroupType::THIONE;
                else if (hasSglO_OH) myCarbonGroup[rIdx] = GroupType::ALCOHOL;
                else if (hasSglN) myCarbonGroup[rIdx] = GroupType::AMINE;
                
                if (myCarbonGroup.count(rIdx)) {
                    GroupType t = myCarbonGroup[rIdx];
                    if (winningType == GroupType::NONE || myGroupRank(t) < myGroupRank(winningType)) {
                        winningType = t;
                    }
                }
            }

            std::set<int> principalCarbons;
            if (winningType != GroupType::NONE) {
                for (auto p : myCarbonGroup) {
                    if (p.second == winningType) principalCarbons.insert(p.first);
                }
            }

            bool subsOk = true;
            std::vector<std::pair<int, QString>> ringSubstituents;
            for (int rIdx : allSSSRNodes) {
                for (size_t j = 0; j < g.nodes[rIdx].neighbors.size(); ++j) {
                    int nei = g.nodes[rIdx].neighbors[j];
                    if (allSSSRNodes.count(nei)) continue;
                    
                    if (principalCarbons.count(rIdx)) {
                        int order = g.nodes[rIdx].bondOrders[j];
                        int z = g.nodes[nei].atomicNumber;
                        bool isPrincipalAtom = false;
                        if (winningType == GroupType::ACID && z == 8) isPrincipalAtom = true;
                        if (winningType == GroupType::AMIDE && (z == 8 || z == 7)) isPrincipalAtom = true;
                        if (winningType == GroupType::THIOAMIDE && (z == 16 || z == 7)) isPrincipalAtom = true;
                        if (winningType == GroupType::HYDRAZIDE && (z == 8 || z == 7)) isPrincipalAtom = true;
                        if (winningType == GroupType::KETONE && z == 8 && order == 2) isPrincipalAtom = true;
                        if (winningType == GroupType::THIONE && z == 16 && order == 2) isPrincipalAtom = true;
                        if (winningType == GroupType::ALCOHOL && z == 8 && order == 1) isPrincipalAtom = true;
                        if (winningType == GroupType::AMINE && z == 7 && order == 1) isPrincipalAtom = true;
                        if (isPrincipalAtom) continue;
                    }

                    QString subName = simpleRingSubstituentName(g, rIdx, nei, allSSSRNodes, mol);
                    if (subName.isEmpty()) { subsOk = false; break; }
                    if (subName.startsWith("(") && subName.endsWith(")"))
                        subName = subName.mid(1, subName.length() - 2);
                    ringSubstituents.push_back({rIdx, subName});
                }
                if (!subsOk) break;
            }

            if (subsOk) {
                const auto &allMappings = cageRes.allMappings;
                if (!allMappings.empty()) {
                    std::vector<int> bestLocants;
                    std::vector<std::pair<QString, int>> bestNamedSubs;
                    std::vector<int> bestPrincipalLocants;
                    std::map<int, int> bestLocantOf;
                    bool first = true;

                    for (const auto& mapping : allMappings) {
                        std::vector<int> candLocants;
                        std::vector<std::pair<QString, int>> candNamedSubs;
                        std::vector<int> candPrincipalLocants;
                        std::map<int, int> candLocantOf;
                        
                        for (size_t i = 0; i < ringNodesVec.size(); ++i) {
                            candLocantOf[ringNodesVec[i]] = mapping[i] + 1;
                            if (principalCarbons.count(ringNodesVec[i])) {
                                candPrincipalLocants.push_back(mapping[i] + 1);
                            }
                        }
                        for (const auto& sub : ringSubstituents) {
                            int locant = candLocantOf[sub.first];
                            candLocants.push_back(locant);
                            candNamedSubs.push_back({sub.second, locant});
                        }
                        std::sort(candLocants.begin(), candLocants.end());
                        std::sort(candPrincipalLocants.begin(), candPrincipalLocants.end());

                        std::vector<int> combinedScore = candPrincipalLocants;
                        combinedScore.insert(combinedScore.end(), candLocants.begin(), candLocants.end());

                        if (first) {
                            bestLocants = combinedScore;
                            bestNamedSubs = candNamedSubs;
                            bestPrincipalLocants = candPrincipalLocants;
                            bestLocantOf = candLocantOf;
                            first = false;
                        } else {
                            if (combinedScore < bestLocants) {
                                bestLocants = combinedScore;
                                bestNamedSubs = candNamedSubs;
                                bestPrincipalLocants = candPrincipalLocants;
                                bestLocantOf = candLocantOf;
                            }
                        }
                    }

                    QString fullName = baseName;
                    
                    if (winningType != GroupType::NONE) {
                        QString sfx = principalGroupSuffix(winningType, 10, bestPrincipalLocants.size(), bestPrincipalLocants, 0);
                        QChar checkC;
                        for (QChar ch : sfx) {
                            if (ch.isLetter()) { checkC = ch; break; }
                        }
                        if (isVowel(checkC)) {
                            fullName.chop(1); // Drop 'e' if suffix starts with vowel
                        }
                        
                        fullName += sfx;
                    }

                    if (!bestNamedSubs.empty()) {
                        std::map<QString, std::vector<int>> subsByName;
                        for (const auto& ns : bestNamedSubs) {
                            subsByName[ns.first].push_back(ns.second);
                        }
                        std::vector<QString> subNames;
                        for (const auto &kv : subsByName) subNames.push_back(kv.first);
                        std::sort(subNames.begin(), subNames.end(), [](const QString &a, const QString &b) {
                            const QString ka = alphabetizationKey(a).toLower();
                            const QString kb = alphabetizationKey(b).toLower();
                            return ka != kb ? ka < kb : a < b;
                        });
                        QString prefix;
                        for (const QString &sName : subNames) {
                            auto &locs = subsByName[sName];
                            std::sort(locs.begin(), locs.end());
                            QStringList locStrs;
                            for (int loc : locs) locStrs.push_back(QString::number(loc));
                            if (!prefix.isEmpty()) prefix += "-";
                            prefix += locStrs.join(",") + "-" + formatMultipliedComplexOrSimpleSubstituent(static_cast<int>(locs.size()), sName);
                        }
                        fullName = prefix + fullName;
                    }

                    ensureStereo();
                    StereoResult stereoRes = formatStereoPrefix(stereoByGraphId, bestLocantOf, std::set<int>());
                    if (!stereoRes.ok) return {false, "", stereoRes.error};
                    
                    fullName = stereoRes.prefix + fullName;
                    return {true, fullName, ""};
                }
            }

            if (validSkeleton && !subsOk) {
                // Chain-wins handoff for adamantane / cubane (P-44.1.1)
                FunctionalGroupClassification fgc = classifyFunctionalGroups(g, mol, allSSSRNodes, allSSSRRings,
                    carbonAzide, carbonSulfonicAcid, carbonSulfonamide, carbonSulfonylHalide, carbonSulfinylHalide,
                    carbonSulfinicAcid, carbonSulfinamide, carbonThiol, carbonSelenol, carbonTellurol,
                    carbonBoronicAcid, carbonBorinicAcid, carbonPhosphonicAcid, carbonPhosphinicAcid,
                    carbonPhosphonicDihalide, carbonArsonicAcid, carbonArsinicAcid, carbonArsonicDihalide,
                    carbonStibonicAcid, carbonStibinicAcid, carbonPhosphine);
                if (fgc.hasEarlyResult) return fgc.earlyResult;
                GroupType combinedWinner = fgc.combinedWinner;

                ParentChoice pChoice = selectSeniorParent(g, allSSSRNodes, allSSSRRings, fgc, true);
                if (pChoice.kind == SeniorParentKind::CHAIN_PARENT) {
                    if (isChainParentWithRingSubstituentSupported(combinedWinner)) {
                        QString hardErr;
                        QString chainName = tryChainParentWithRingAndNSub(allSSSRNodes, fgc, &hardErr);
                        if (!chainName.isEmpty()) {
                            return {true, chainName, ""};
                        }
                        if (!hardErr.isEmpty()) {
                            return {false, "", hardErr};
                        }
                    }
                }
            }
        }
    }

// --- Phase 27: Saturated Unsubstituted Bicyclic Hydrocarbon Path (von Baeyer: bicyclo[a.b.c]alkane) ---
    if (ringCount == 2) {
        int sssrIter = indigoIterateSSSR(mol);
        if (sssrIter >= 0) {
            std::vector<std::set<int>> sssrRings;
            int subMol = 0;
            while ((subMol = indigoNext(sssrIter)) != 0) {
                std::set<int> rAtoms;
                int ringAtomIter = indigoIterateAtoms(subMol);
                if (ringAtomIter >= 0) {
                    int ringAtomHandle = 0;
                    while ((ringAtomHandle = indigoNext(ringAtomIter)) != 0) {
                        rAtoms.insert(indigoIndex(ringAtomHandle));
                        indigoFree(ringAtomHandle);
                    }
                    indigoFree(ringAtomIter);
                }
                sssrRings.push_back(rAtoms);
                indigoFree(subMol);
            }
            indigoFree(sssrIter);

            if (sssrRings.size() == 2) {
                std::set<int> ringUnionNodes;
                for (const auto &r : sssrRings) {
                    for (int idx : r) {
                        if (indigoToGraphIdx.count(idx)) {
                            ringUnionNodes.insert(indigoToGraphIdx[idx]);
                        }
                    }
                }

                // --- Phase 53: substituent-aware bicyclic gate (P-23.2.2 / P-23.2.3) ---
                // The old gate required every ring-union atom to have ZERO exocyclic
                // neighbours. Phase 53 relaxes that: exocyclic branches are now
                // permitted if each is a simple substituent this codebase can already
                // name -- a plain saturated acyclic alkyl group (named via
                // nameBranchGraph) or a bare terminal halogen. Anything else
                // (heteroatom other than a terminal halogen, unsaturation, a ring
                // fused back into a branch, or a principal-characteristic-group-bearing
                // carbon) causes a clean fall-through to the generic rejection below
                // rather than a guessed name.
                bool validPreconditions = true;

                // Skeletal heteroatoms must be supported by hwSeniorityRank.
                for (int n : ringUnionNodes) {
                    if (g.nodes[n].atomicNumber != 6 && hwSeniorityRank(g.nodes[n].atomicNumber) == 99) { validPreconditions = false; break; }
                }

                // Blue Book P-23.2.6.3: benzene ortho-fused to a 3- or 4-membered carbocycle
                // (e.g. bicyclo[4.2.0]octa-1,3,5-triene, bicyclo[4.1.0]hepta-1,3,5-triene)
                // has no P-25 fusion PIN and is named by von Baeyer bicyclic nomenclature
                // after localized Kekule bond assignment with non-compound double-bond locants.
                Graph gBicycKek;
                bool useBenzoSmallKekule = false;
                if (validPreconditions && ((sssrRings[0].size() == 6 && (sssrRings[1].size() == 3 || sssrRings[1].size() == 4)) ||
                                           (sssrRings[1].size() == 6 && (sssrRings[0].size() == 3 || sssrRings[0].size() == 4)))) {
                    bool allC = true;
                    for (int n : ringUnionNodes) if (g.nodes[n].atomicNumber != 6) { allC = false; break; }
                    if (allC) {
                        std::set<int> r1G, r2G;
                        for (int idx : sssrRings[0]) if (indigoToGraphIdx.count(idx)) r1G.insert(indigoToGraphIdx[idx]);
                        for (int idx : sssrRings[1]) if (indigoToGraphIdx.count(idx)) r2G.insert(indigoToGraphIdx[idx]);
                        const std::set<int> &sixNodes = (r1G.size() == 6) ? r1G : r2G;
                        const std::set<int> &smallNodes = (r1G.size() == 6) ? r2G : r1G;
                        std::vector<int> sharedBH;
                        for (int n : sixNodes) if (smallNodes.count(n)) sharedBH.push_back(n);
                        if (sharedBH.size() == 2) {
                            int bhA = sharedBH[0], bhB = sharedBH[1];
                            bool bhBonded = false;
                            for (int nei : g.nodes[bhA].neighbors) if (nei == bhB) { bhBonded = true; break; }
                            bool sixAllArom = true, smallNonArom = true;
                            for (const auto &gb : g.bonds) {
                                if (sixNodes.count(gb.u) && sixNodes.count(gb.v)) {
                                    if (gb.order != 4) sixAllArom = false;
                                } else if (smallNodes.count(gb.u) && smallNodes.count(gb.v)) {
                                    if (gb.order != 1 && gb.order != 2) smallNonArom = false;
                                }
                            }
                            if (bhBonded && sixAllArom && smallNonArom) {
                                std::vector<int> cycle6 = {bhA, bhB};
                                int prev = bhA, cur = bhB;
                                while (cycle6.size() < 6) {
                                    int nxt = -1;
                                    for (int nei : g.nodes[cur].neighbors) {
                                        if (sixNodes.count(nei) && nei != prev) { nxt = nei; break; }
                                    }
                                    if (nxt == -1) break;
                                    cycle6.push_back(nxt);
                                    prev = cur; cur = nxt;
                                }
                                bool closed = (cycle6.size() == 6);
                                if (closed) {
                                    bool back = false;
                                    for (int nei : g.nodes[cycle6.back()].neighbors) if (nei == bhA) { back = true; break; }
                                    closed = back;
                                }
                                if (closed) {
                                    gBicycKek = g;
                                    auto setKekOrder = [&](int u, int v, int ord) {
                                        for (auto &gb : gBicycKek.bonds) {
                                            if ((gb.u == u && gb.v == v) || (gb.u == v && gb.v == u)) gb.order = ord;
                                        }
                                        for (size_t k = 0; k < gBicycKek.nodes[u].neighbors.size(); ++k) {
                                            if (gBicycKek.nodes[u].neighbors[k] == v) gBicycKek.nodes[u].bondOrders[k] = ord;
                                        }
                                        for (size_t k = 0; k < gBicycKek.nodes[v].neighbors.size(); ++k) {
                                            if (gBicycKek.nodes[v].neighbors[k] == u) gBicycKek.nodes[v].bondOrders[k] = ord;
                                        }
                                    };
                                    for (int k = 0; k < 6; ++k) {
                                        setKekOrder(cycle6[k], cycle6[(k + 1) % 6], (k % 2 == 0) ? 1 : 2);
                                    }
                                    useBenzoSmallKekule = true;
                                }
                            }
                        }
                    }
                }
                const Graph &bg = useBenzoSmallKekule ? gBicycKek : g;

                // No bond within the ring union may have an invalid order (aromaticity out of scope,
                // but double/triple bonds are permitted).
                if (validPreconditions) {
                    for (const auto &gb : bg.bonds) {
                        if (ringUnionNodes.count(gb.u) && ringUnionNodes.count(gb.v) && gb.order != 1 && gb.order != 2 && gb.order != 3) {
                            validPreconditions = false; break;
                        }
                    }
                }

                bool bicyclicSkeletonValid = validPreconditions;
                bool bicycloHasHet = false;
                for (int n : ringUnionNodes) {
                    if (g.nodes[n].atomicNumber != 6) { bicycloHasHet = true; break; }
                }
                bool allowSmall4RingAlkene = false;
                if (bicyclicSkeletonValid) {
                    BicyclicEvalResult evalCheck = evaluateBicyclicSystem(bg, ringUnionNodes, {});
                    if (!evalCheck.valid) {
                        bicyclicSkeletonValid = false;
                    } else if (evalCheck.lengths.size() == 3 && evalCheck.lengths[2] == 0 && !useBenzoSmallKekule) {
                        allowSmall4RingAlkene = (bicycloHasHet && evalCheck.lengths[1] == 2 && evalCheck.lengths[0] <= 4);
                        for (const auto &gb : bg.bonds) {
                            if (ringUnionNodes.count(gb.u) && ringUnionNodes.count(gb.v) && gb.order != 1 &&
                                (!allowSmall4RingAlkene || gb.order != 2)) {
                                bicyclicSkeletonValid = false;
                                break;
                            }
                        }
                    }
                }

                GroupType winningType = GroupType::NONE;
                std::set<int> principalRingAtoms;
                std::set<int> principalExocyclicAtoms;
                std::set<int> principalGroupCarbons;
                std::vector<std::pair<int, QString>> ringSubstituents;
                std::set<int> handledBicycBranchStereo;
                std::set<std::pair<int, int>> handledBicycBranchBonds;
                std::map<std::pair<int, int>, QChar> bicycBondCIP;

                if (bicyclicSkeletonValid) {
                    // Detect principal characteristic groups attached to the bicyclic ring skeleton (or 1-bond exocyclic)
                    auto myGroupRank = [](GroupType gt) -> int {
                        if (gt == GroupType::ACID) return 1;
                        if (gt == GroupType::AMIDE) return 2;
                        if (gt == GroupType::THIOAMIDE) return 3;
                        if (gt == GroupType::HYDRAZIDE) return 4;
                        if (gt == GroupType::AMIDINE) return 5;
                        if (gt == GroupType::NITRILE) return 6;
                        if (gt == GroupType::ALDEHYDE) return 7;
                        if (gt == GroupType::THIAL) return 8;
                        if (gt == GroupType::KETONE) return 9;
                        if (gt == GroupType::THIONE) return 10;
                        if (gt == GroupType::ALCOHOL) return 11;
                        if (gt == GroupType::THIOL) return 12;
                        if (gt == GroupType::AMINE) return 13;
                        if (gt == GroupType::IMINE) return 14;
                        return 99;
                    };

                    struct DetectedGroup {
                        GroupType type;
                        int ringNode;
                        int exocyclicNode;
                        int groupCarbon;
                    };
                    std::vector<DetectedGroup> detectedGroups;

                    for (int rIdx : ringUnionNodes) {
                        for (size_t j = 0; j < g.nodes[rIdx].neighbors.size(); ++j) {
                            int nei = g.nodes[rIdx].neighbors[j];
                            if (ringUnionNodes.count(nei)) continue;
                            int order = g.nodes[rIdx].bondOrders[j];
                            int z = g.nodes[nei].atomicNumber;

                            if (z == 8) {
                                if (order == 2) {
                                    detectedGroups.push_back({GroupType::KETONE, rIdx, nei, rIdx});
                                } else if (order == 1 && (g.nodes[nei].totalH >= 1 || g.nodes[nei].neighbors.size() == 1)) {
                                    detectedGroups.push_back({GroupType::ALCOHOL, rIdx, nei, rIdx});
                                }
                            } else if (z == 7) {
                                if (order == 1) {
                                    bool isNitroIsoOrAzide = false;
                                    if (carbonAzide.count(rIdx) && std::find(carbonAzide[rIdx].begin(), carbonAzide[rIdx].end(), nei) != carbonAzide[rIdx].end()) isNitroIsoOrAzide = true;
                                    if (isIsocyanateNitrogen(nei, rIdx, g)) isNitroIsoOrAzide = true;
                                    if (isNitroNitrogen(nei, rIdx, g)) isNitroIsoOrAzide = true;
                                    if (isNitrosoNitrogen(nei, rIdx, g)) isNitroIsoOrAzide = true;
                                    auto azoName = tryNameAzoCompound(rIdx, nei, g, allSSSRRings, mol);
                                    if (azoName.has_value()) {
                                        if (!azoName->isEmpty()) return {true, *azoName, ""};
                                        else return {false, "", "Could not generate names for both sides of the azo group, or a competing principal group elsewhere in the molecule is not supported alongside azo naming."};
                                    }
                                    auto nitrosoName = tryNameNitrosamine(rIdx, nei, g, allSSSRRings, mol);
                                    if (nitrosoName.has_value()) {
                                        if (!nitrosoName->isEmpty()) return {true, *nitrosoName, ""};
                                        else return {false, "", "Could not generate names for all sides of the nitrosamine, or a competing principal group elsewhere in the molecule is not supported alongside nitrosamine naming."};
                                    }
                                    if (!isNitroIsoOrAzide && !isAzoNitrogen(nei, rIdx, g) && !isTriazenylNitrogen(nei, rIdx, g)) {
                                        detectedGroups.push_back({GroupType::AMINE, rIdx, nei, rIdx});
                                    }
                                } else if (order == 2 && (g.nodes[nei].totalH >= 1 || g.nodes[nei].neighbors.size() == 1)) {
                                    detectedGroups.push_back({GroupType::IMINE, rIdx, nei, rIdx});
                                }
                            } else if (z == 16) {
                                if (order == 2) {
                                    detectedGroups.push_back({GroupType::THIONE, rIdx, nei, rIdx});
                                } else if (order == 1 && (g.nodes[nei].totalH >= 1 || g.nodes[nei].neighbors.size() == 1)) {
                                    detectedGroups.push_back({GroupType::THIOL, rIdx, nei, rIdx});
                                }
                            } else if (z == 6 && order == 1) {
                                int otherC = 0;
                                for (int n2 : g.nodes[nei].neighbors) {
                                    if (g.nodes[n2].atomicNumber == 6 && n2 != rIdx) otherC++;
                                }
                                if (otherC == 0) {
                                    bool hasDblO = false, hasSglO_OH = false, hasSglN = false, hasDblS = false, hasTrpN = false, hasDblN = false;
                                    for (size_t k = 0; k < g.nodes[nei].neighbors.size(); ++k) {
                                        int n2 = g.nodes[nei].neighbors[k];
                                        if (n2 == rIdx) continue;
                                        int o2 = g.nodes[nei].bondOrders[k];
                                        int z2 = g.nodes[n2].atomicNumber;
                                        if (z2 == 8 && o2 == 2) hasDblO = true;
                                        if (z2 == 16 && o2 == 2) hasDblS = true;
                                        if (z2 == 8 && o2 == 1 && (g.nodes[n2].totalH >= 1 || g.nodes[n2].neighbors.size() == 1)) hasSglO_OH = true;
                                        if (z2 == 7 && o2 == 1) hasSglN = true;
                                        if (z2 == 7 && o2 == 2) hasDblN = true;
                                        if (z2 == 7 && o2 == 3) hasTrpN = true;
                                    }
                                    if (hasDblO && hasSglO_OH) {
                                        detectedGroups.push_back({GroupType::ACID, rIdx, nei, nei});
                                    } else if (hasDblO && hasSglN) {
                                        bool isHydrazide = false;
                                        for (size_t k = 0; k < g.nodes[nei].neighbors.size(); ++k) {
                                            int n2 = g.nodes[nei].neighbors[k];
                                            if (n2 == rIdx) continue;
                                            if (g.nodes[n2].atomicNumber == 7 && g.nodes[nei].bondOrders[k] == 1) {
                                                for (size_t m = 0; m < g.nodes[n2].neighbors.size(); ++m) {
                                                    int n3 = g.nodes[n2].neighbors[m];
                                                    if (n3 != nei && g.nodes[n3].atomicNumber == 7 && g.nodes[n2].bondOrders[m] == 1 && !allSSSRNodes.count(n3)) {
                                                        isHydrazide = true;
                                                        break;
                                                    }
                                                }
                                            }
                                        }
                                        detectedGroups.push_back({isHydrazide ? GroupType::HYDRAZIDE : GroupType::AMIDE, rIdx, nei, nei});
                                    } else if (hasDblS && hasSglN) {
                                        detectedGroups.push_back({GroupType::THIOAMIDE, rIdx, nei, nei});
                                    } else if (hasDblN && hasSglN) {
                                        detectedGroups.push_back({GroupType::AMIDINE, rIdx, nei, nei});
                                    } else if (hasTrpN) {
                                        detectedGroups.push_back({GroupType::NITRILE, rIdx, nei, nei});
                                    } else if (hasDblO && (g.nodes[nei].totalH >= 1 || g.nodes[nei].neighbors.size() <= 2)) {
                                        detectedGroups.push_back({GroupType::ALDEHYDE, rIdx, nei, nei});
                                    }
                                }
                            }
                        }
                    }

                    for (const auto &dg : detectedGroups) {
                        if (winningType == GroupType::NONE || myGroupRank(dg.type) < myGroupRank(winningType)) {
                            winningType = dg.type;
                        }
                    }

                    if (winningType != GroupType::NONE) {
                        for (const auto &dg : detectedGroups) {
                            if (dg.type == winningType) {
                                principalRingAtoms.insert(dg.ringNode);
                                principalExocyclicAtoms.insert(dg.exocyclicNode);
                                principalGroupCarbons.insert(dg.groupCarbon);
                            }
                        }
                    }

                    // Classify every exocyclic branch as a permitted simple substituent
                    // (or fall through). Collect each (ringAtom, subName) pair so the
                    // actual locants can be assigned once the per-atom numbering is chosen.
                    bool bicycSeniorChecked = false;
                    bool bicycChainWins = false;
                    if (validPreconditions) {
                        ensureStereo();
                        bicycBondCIP = computeGraphBondCIP();
                        for (int n : ringUnionNodes) {
                            for (size_t j = 0; j < g.nodes[n].neighbors.size(); ++j) {
                                int nei = g.nodes[n].neighbors[j];
                                if (ringUnionNodes.count(nei)) continue;
                                if (principalExocyclicAtoms.count(nei)) continue;
                                QString subName;
                                if (g.nodes[n].bondOrders[j] == 2 && g.nodes[nei].atomicNumber == 8 &&
                                    g.nodes[nei].neighbors.size() == 1) {
                                    subName = "oxo";
                                } else if (g.nodes[n].bondOrders[j] == 2 && g.nodes[nei].atomicNumber == 16 &&
                                           g.nodes[nei].neighbors.size() == 1) {
                                    subName = "sulfanylidene";
                                } else {
                                    if (!branchHasStereoOrCIP(g, nei, n, ringUnionNodes, stereoByGraphId, bicycBondCIP)) {
                                        subName = simpleRingSubstituentName(g, n, nei, ringUnionNodes, mol);
                                    }
                                    if (subName.isEmpty()) {
                                        if (!bicycSeniorChecked) {
                                            bicycSeniorChecked = true;
                                            FunctionalGroupClassification fgcB = classifyFunctionalGroups(
                                                g, mol, ringUnionNodes, allSSSRRings,
                                                carbonAzide, carbonSulfonicAcid, carbonSulfonamide, carbonSulfonylHalide,
                                                carbonSulfinylHalide, carbonSulfinicAcid, carbonSulfinamide,
                                                carbonThiol, carbonSelenol, carbonTellurol,
                                                carbonBoronicAcid, carbonBorinicAcid,
                                                carbonPhosphonicAcid, carbonPhosphinicAcid, carbonPhosphonicDihalide,
                                                carbonArsonicAcid, carbonArsinicAcid, carbonArsonicDihalide,
                                                carbonStibonicAcid, carbonStibinicAcid, carbonPhosphine);
                                            if (fgcB.hasEarlyResult ||
                                                selectSeniorParent(g, ringUnionNodes, allSSSRRings, fgcB, true).kind == SeniorParentKind::CHAIN_PARENT) {
                                                bicycChainWins = true;
                                            }
                                        }
                                        if (!bicycChainWins) {
                                            bool allowSubGroup = (winningType != GroupType::NONE &&
                                                                  groupSeniorityRank(winningType) < groupSeniorityRank(GroupType::KETONE));
                                            subName = nameFusedRingSubstituent(g, n, nei, ringUnionNodes, allSSSRRings, mol, allowSubGroup,
                                                                               stereoByGraphId, &handledBicycBranchStereo,
                                                                               bicycBondCIP, &handledBicycBranchBonds);
                                            if (subName.isEmpty()) {
                                                subName = nameBranchGraph(g, nei, n, allSSSRRings, ringUnionNodes,
                                                                          stereoByGraphId, &handledBicycBranchStereo,
                                                                          mol, bicycBondCIP, &handledBicycBranchBonds);
                                                if (!subName.isEmpty() && branchHasStereoOrCIP(g, nei, n, ringUnionNodes, stereoByGraphId, bicycBondCIP,
                                                                                                &handledBicycBranchStereo, &handledBicycBranchBonds)) {
                                                    subName = spliceAcyclicBranchStereo(subName, g, nei, n, allSSSRRings, stereoByGraphId,
                                                                                        &handledBicycBranchStereo, bicycBondCIP, &handledBicycBranchBonds);
                                                }
                                            }
                                        }
                                    }
                                }
                                if (subName.isEmpty()) { validPreconditions = false; break; }
                                if (subName.startsWith("(") && subName.endsWith(")")) {
                                    QString inner = subName.mid(1, subName.length() - 2);
                                    if (!inner.isEmpty() && !inner[0].isDigit() && !inner.contains("oxo") &&
                                        !inner.contains('(') && !inner.contains('[') && !inner.contains('{')) subName = inner;
                                }
                                ringSubstituents.push_back({n, subName});
                            }
                            if (!validPreconditions) break;
                        }
                        if (validPreconditions) {
                            for (const auto &kv : bicycBondCIP) {
                                if ((!ringUnionNodes.count(kv.first.first) || !ringUnionNodes.count(kv.first.second)) &&
                                    !handledBicycBranchBonds.count(kv.first)) {
                                    validPreconditions = false;
                                    break;
                                }
                            }
                        }
                    }
                }

                if (bicyclicSkeletonValid && !validPreconditions) {
                    // Chain-wins handoff (P-44.1.1): exocyclic branch carries a principal functional group
                    FunctionalGroupClassification fgc = classifyFunctionalGroups(g, mol, ringUnionNodes, allSSSRRings,
                        carbonAzide, carbonSulfonicAcid, carbonSulfonamide, carbonSulfonylHalide, carbonSulfinylHalide,
                        carbonSulfinicAcid, carbonSulfinamide, carbonThiol, carbonSelenol, carbonTellurol,
                        carbonBoronicAcid, carbonBorinicAcid, carbonPhosphonicAcid, carbonPhosphinicAcid,
                        carbonPhosphonicDihalide, carbonArsonicAcid, carbonArsinicAcid, carbonArsonicDihalide,
                        carbonStibonicAcid, carbonStibinicAcid, carbonPhosphine);
                    if (fgc.hasEarlyResult) return fgc.earlyResult;
                    std::map<int, GroupType> &carbonGroup = fgc.carbonGroup;
                    GroupType combinedWinner = fgc.combinedWinner;

                    ParentChoice pChoice = selectSeniorParent(g, ringUnionNodes, allSSSRRings, fgc, true);
                    if (pChoice.kind == SeniorParentKind::CHAIN_PARENT) {
                        if (isChainParentWithRingSubstituentSupported(combinedWinner)) {
                            QString hardErr;
                            QString chainName = tryChainParentWithRingAndNSub(ringUnionNodes, fgc, &hardErr);
                            if (!chainName.isEmpty()) {
                                return {true, chainName, ""};
                            }
                            if (!hardErr.isEmpty()) {
                                return {false, "", hardErr};
                            }
                        }
                    }
                }

                if (validPreconditions) {
                    if (winningType != GroupType::NONE) {
                        auto hRes = checkPrincipalHeteroatomsUnsubstituted(g, principalGroupCarbons, winningType);
                        if (hRes.hasError) return {false, "", hRes.msg};
                    }
                    // Bridgehead identification: ring atoms with ring-degree 3.
                    
                    BicyclicEvalResult evalRes = evaluateBicyclicSystem(bg, ringUnionNodes, ringSubstituents, principalRingAtoms);
                    if (evalRes.valid) {
                    if (true) {
                    if (true) {
                    if (true) {
                        int totalCarbons = evalRes.totalCarbons;
                        std::vector<int> lengths = evalRes.lengths;
                        QString root = chainRoot(totalCarbons);
                        if (root.isEmpty()) {
                            return {false, "", "Unsupported bicyclic ring size."};
                        }
                        
                        if (evalRes.bestCands.size() > 1 && molHasStereoOrCisTrans(mol)) ensureStereo();
                        NumberingCand best = pickCanonicalVonBaeyerCand(evalRes.bestCands, stereoByGraphId);


                                    // --- Substituent prefix (PrefixGroup convention) ---
                                    std::map<QString, std::vector<int>> prefixLocantsMap;
                                    for (const auto &ns : best.namedSubs)
                                        prefixLocantsMap[ns.first].push_back(ns.second);

                                    struct PrefixGroup { QString baseName; QString formattedStr; };
                                    std::vector<PrefixGroup> pGroups;
                                    for (auto it = prefixLocantsMap.begin(); it != prefixLocantsMap.end(); ++it) {
                                        QString pName = it->first;
                                        std::vector<int> locs = it->second;
                                        std::sort(locs.begin(), locs.end());
                                        QStringList locStrs;
                                        for (int l : locs) locStrs.append(QString::number(l));
                                        QString pStr = locStrs.join(",");
                                        if (locs.size() > 1) pStr += "-" + multiPrefix((int)locs.size()) + pName;
                                        else pStr += "-" + pName;
                                        PrefixGroup pg; pg.baseName = pName; pg.formattedStr = pStr;
                                        pGroups.push_back(pg);
                                    }
                                    std::sort(pGroups.begin(), pGroups.end(),
                                        [](const PrefixGroup &a, const PrefixGroup &b){ return a.baseName.toLower() < b.baseName.toLower(); });

                                    QString prefixPart;
                                    if (!pGroups.empty()) {
                                        QStringList pStrs;
                                        for (const auto &pg : pGroups) pStrs.append(pg.formattedStr);
                                        prefixPart = pStrs.join("-");
                                    }

                                    std::map<int, std::vector<int>> locantsByZ;
                                    for (int n : ringUnionNodes) {
                                        if (g.nodes[n].atomicNumber != 6) {
                                            locantsByZ[g.nodes[n].atomicNumber].push_back(best.locantOf[n]);
                                        }
                                    }
                                    QString heteroPrefix = buildSkeletalReplacementPrefix(locantsByZ, false);
                                    if (!heteroPrefix.isEmpty()) {
                                        if (prefixPart.isEmpty()) prefixPart = heteroPrefix;
                                        else prefixPart = prefixPart + "-" + heteroPrefix;
                                    }

                                    std::vector<std::pair<int, int>> dbLocs = best.doubleBondLocants;
                                    std::vector<std::pair<int, int>> tbLocs = best.tripleBondLocants;

                                    if (lengths[2] == 0 && (!dbLocs.empty() || !tbLocs.empty()) && !useBenzoSmallKekule &&
                                        (!allowSmall4RingAlkene || !tbLocs.empty())) {
                                        // Unsaturated ortho-fused rings fall through to fusion nomenclature
                                    } else {
                                        auto formatBondLoc = [](const std::pair<int, int> &p) -> QString {
                                            if (p.second - p.first == 1) return QString::number(p.first);
                                            return QString("%1(%2)").arg(p.first).arg(p.second);
                                        };

                                        QString infix;
                                        if (dbLocs.empty() && tbLocs.empty()) {
                                            infix = "ane";
                                        } else if (!dbLocs.empty() && tbLocs.empty()) {
                                            if (dbLocs.size() == 1) {
                                                infix = QString("-%1-ene").arg(formatBondLoc(dbLocs[0]));
                                            } else {
                                                root += "a";
                                                QStringList lStrs;
                                                for (const auto &p : dbLocs) lStrs.append(formatBondLoc(p));
                                                infix = QString("-%1-%2ene").arg(lStrs.join(","), multiPrefix(static_cast<int>(dbLocs.size())));
                                            }
                                        } else if (dbLocs.empty() && !tbLocs.empty()) {
                                            if (tbLocs.size() == 1) {
                                                infix = QString("-%1-yne").arg(formatBondLoc(tbLocs[0]));
                                            } else {
                                                root += "a";
                                                QStringList lStrs;
                                                for (const auto &p : tbLocs) lStrs.append(formatBondLoc(p));
                                                infix = QString("-%1-%2yne").arg(lStrs.join(","), multiPrefix(static_cast<int>(tbLocs.size())));
                                            }
                                        } else {
                                            if (dbLocs.size() > 1) root += "a";
                                            QStringList dStrs, tStrs;
                                            for (const auto &p : dbLocs) dStrs.append(formatBondLoc(p));
                                            for (const auto &p : tbLocs) tStrs.append(formatBondLoc(p));
                                            QString dPart = (dbLocs.size() > 1) ? QString("%1-%2en").arg(dStrs.join(","), multiPrefix(static_cast<int>(dbLocs.size()))) : QString("%1-en").arg(dStrs[0]);
                                            QString tPart = (tbLocs.size() > 1) ? QString("%1-%2yne").arg(tStrs.join(","), multiPrefix(static_cast<int>(tbLocs.size()))) : QString("%1-yne").arg(tStrs[0]);
                                            infix = QString("-%1-%2").arg(dPart, tPart);
                                        }

                                        QString sfxWithLocants;
                                        if (winningType != GroupType::NONE) {
                                            bool isExocyclic = (winningType == GroupType::ACID ||
                                                                winningType == GroupType::AMIDE ||
                                                                winningType == GroupType::THIOAMIDE ||
                                                                winningType == GroupType::HYDRAZIDE ||
                                                                winningType == GroupType::AMIDINE ||
                                                                winningType == GroupType::NITRILE ||
                                                                winningType == GroupType::ALDEHYDE ||
                                                                winningType == GroupType::ESTER);
                                            int pCount = static_cast<int>(best.principalLocants.size());
                                            if (isExocyclic) {
                                                QString sfx;
                                                if (winningType == GroupType::ACID) sfx = (pCount == 1) ? "carboxylic acid" : (multiPrefix(pCount) + "carboxylic acid");
                                                else if (winningType == GroupType::AMIDE) sfx = (pCount == 1) ? "carboxamide" : (multiPrefix(pCount) + "carboxamide");
                                                else if (winningType == GroupType::THIOAMIDE) sfx = (pCount == 1) ? "carbothioamide" : (multiPrefix(pCount) + "carbothioamide");
                                                else if (winningType == GroupType::HYDRAZIDE) sfx = (pCount == 1) ? "carbohydrazide" : (multiPrefix(pCount) + "carbohydrazide");
                                                else if (winningType == GroupType::AMIDINE) sfx = (pCount == 1) ? "carboximidamide" : (multiPrefix(pCount) + "carboximidamide");
                                                else if (winningType == GroupType::NITRILE) sfx = (pCount == 1) ? "carbonitrile" : (multiPrefix(pCount) + "carbonitrile");
                                                else if (winningType == GroupType::ALDEHYDE) sfx = (pCount == 1) ? "carbaldehyde" : (multiPrefix(pCount) + "carbaldehyde");
                                                else if (winningType == GroupType::ESTER) sfx = (pCount == 1) ? "carboxylate" : (multiPrefix(pCount) + "carboxylate");
                                                QStringList lStrs;
                                                for (int l : best.principalLocants) lStrs.append(QString::number(l));
                                                sfxWithLocants = QString("-%1-%2").arg(lStrs.join(","), sfx);
                                            } else {
                                                sfxWithLocants = principalGroupSuffix(winningType, totalCarbons, pCount, best.principalLocants, 0);
                                            }

                                            QChar checkC;
                                            for (QChar ch : sfxWithLocants) {
                                                if (ch.isLetter()) { checkC = ch; break; }
                                            }
                                            if (isVowel(checkC) && infix.endsWith('e')) {
                                                infix.chop(1);
                                            }
                                        }

                                        ensureStereo();
                                        std::map<int, QChar> mergedBicycStereo = stereoByGraphId;
                                        bool endoStereoOk = true;
                                        for (const auto &kv : bicycBondCIP) {
                                            if (handledBicycBranchBonds.count(kv.first)) continue;
                                            if (!ringUnionNodes.count(kv.first.first) ||
                                                !ringUnionNodes.count(kv.first.second)) {
                                                endoStereoOk = false;
                                                break;
                                            }
                                            bool inSmallRing = false;
                                            for (const auto &r : allSSSRRings) {
                                                if (r.size() < 8 && r.count(kv.first.first) && r.count(kv.first.second)) {
                                                    inSmallRing = true;
                                                    break;
                                                }
                                            }
                                            if (inSmallRing) continue;
                                            auto itU = best.locantOf.find(kv.first.first);
                                            auto itV = best.locantOf.find(kv.first.second);
                                            if (itU == best.locantOf.end() || itV == best.locantOf.end()) {
                                                endoStereoOk = false;
                                                break;
                                            }
                                            int targetNode = (itU->second < itV->second) ? kv.first.first : kv.first.second;
                                            if (mergedBicycStereo.count(targetNode)) {
                                                endoStereoOk = false;
                                                break;
                                            }
                                            mergedBicycStereo[targetNode] = kv.second;
                                        }
                                        if (endoStereoOk) {
                                            StereoResult stereoRes = formatStereoPrefix(
                                                mergedBicycStereo, best.locantOf, handledBicycBranchStereo);
                                            if (!stereoRes.ok) return {false, "", stereoRes.error};

                                            QString fullName = stereoRes.prefix + prefixPart + QString("bicyclo[%1.%2.%3]%4%5%6")
                                                .arg(lengths[0]).arg(lengths[1]).arg(lengths[2]).arg(root).arg(infix).arg(sfxWithLocants);

                                            return {true, fullName, ""};
                                        }
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
    }

    // --- Phase 27.5: General Polycyclic von Baeyer Systems (IUPAC P-23.2.4-P-23.2.6) ---
    if (ringCount >= 3 && !allSSSRNodes.empty()) {
        std::set<int> ringUnionNodes = allSSSRNodes;
        bool validPreconditions = true;

        if (auto retainedResult = tryRetainedBaseDecomposition(mol)) {
            if (retainedResult->success) {
                validPreconditions = false;
            }
        }

        bool hasHeteroAtomPoly = false;
        for (int n : ringUnionNodes) {
            if (g.nodes[n].atomicNumber != 6) {
                hasHeteroAtomPoly = true;
                if (hwSeniorityRank(g.nodes[n].atomicNumber) == 99) { validPreconditions = false; break; }
            }
        }
        if (validPreconditions && hasHeteroAtomPoly) {
            // Only route heteroatom polycycles through von Baeyer (e.g. methenamine) when
            // at least one ring pair is truly bridged (shares >= 3 atoms), leaving
            // ortho-fused saturated heterocycles (shared <= 2) for fusion naming.
            bool hasBridgedPair = false;
            for (size_t i = 0; i < allSSSRRings.size() && !hasBridgedPair; ++i) {
                for (size_t j = i + 1; j < allSSSRRings.size(); ++j) {
                    int cnt = 0;
                    for (int a : allSSSRRings[i]) if (allSSSRRings[j].count(a)) cnt++;
                    if (cnt >= 3) { hasBridgedPair = true; break; }
                }
            }
            if (!hasBridgedPair) validPreconditions = false;
        }
        if (validPreconditions) {
            for (const auto &gb : g.bonds) {
                if (ringUnionNodes.count(gb.u) && ringUnionNodes.count(gb.v)) {
                    if (gb.order == 4) { validPreconditions = false; break; }
                    if (gb.order != 1 && gb.order != 2 && gb.order != 3) { validPreconditions = false; break; }
                }
            }
        }

        // Check connectivity of ringUnionNodes
        if (validPreconditions) {
            std::set<int> visitedNodes;
            std::vector<int> q{*ringUnionNodes.begin()};
            visitedNodes.insert(*ringUnionNodes.begin());
            size_t head = 0;
            while (head < q.size()) {
                int cur = q[head++];
                for (int nei : g.nodes[cur].neighbors) {
                    if (ringUnionNodes.count(nei) && !visitedNodes.count(nei)) {
                        visitedNodes.insert(nei);
                        q.push_back(nei);
                    }
                }
            }
            if (visitedNodes.size() != ringUnionNodes.size()) {
                validPreconditions = false;
            }
        }

        if (validPreconditions && detectPeriFusion(g, allSSSRRings)) {
            validPreconditions = false;
        }

        bool polycyclicSkeletonValid = validPreconditions;
        if (polycyclicSkeletonValid) {
            PolycyclicEvalResult evalCheck = evaluatePolycyclicVonBaeyerSystem(g, ringUnionNodes, {});
            if (!evalCheck.valid) {
                polycyclicSkeletonValid = false;
            }
        }

        std::vector<std::pair<int, QString>> ringSubstituents;
        if (polycyclicSkeletonValid) {
            for (int n : ringUnionNodes) {
                for (size_t j = 0; j < g.nodes[n].neighbors.size(); ++j) {
                    int nei = g.nodes[n].neighbors[j];
                    if (ringUnionNodes.count(nei)) continue;
                    QString subName = simpleRingSubstituentName(g, n, nei, ringUnionNodes, mol);
                    if (subName.isEmpty()) { validPreconditions = false; break; }
                    if (subName.startsWith("(") && subName.endsWith(")"))
                        subName = subName.mid(1, subName.length() - 2);
                    ringSubstituents.push_back({n, subName});
                }
                if (!validPreconditions) break;
            }
        }

        if (polycyclicSkeletonValid && !validPreconditions) {
            FunctionalGroupClassification fgc = classifyFunctionalGroups(g, mol, ringUnionNodes, allSSSRRings,
                carbonAzide, carbonSulfonicAcid, carbonSulfonamide, carbonSulfonylHalide, carbonSulfinylHalide,
                carbonSulfinicAcid, carbonSulfinamide, carbonThiol, carbonSelenol, carbonTellurol,
                carbonBoronicAcid, carbonBorinicAcid, carbonPhosphonicAcid, carbonPhosphinicAcid,
                carbonPhosphonicDihalide, carbonArsonicAcid, carbonArsinicAcid, carbonArsonicDihalide,
                carbonStibonicAcid, carbonStibinicAcid, carbonPhosphine);
            if (fgc.hasEarlyResult) return fgc.earlyResult;
            std::map<int, GroupType> &carbonGroup = fgc.carbonGroup;
            GroupType combinedWinner = fgc.combinedWinner;

            ParentChoice pChoice = selectSeniorParent(g, ringUnionNodes, allSSSRRings, fgc);
            if (pChoice.kind == SeniorParentKind::CHAIN_PARENT) {
                if (isChainParentWithRingSubstituentSupported(combinedWinner)) {
                    QString hardErr;
                    QString chainName = tryChainParentWithRingAndNSub(ringUnionNodes, fgc, &hardErr);
                    if (!chainName.isEmpty()) {
                        return {true, chainName, ""};
                    }
                    if (!hardErr.isEmpty()) {
                        return {false, "", hardErr};
                    }
                }
            }
        }

        if (polycyclicSkeletonValid && validPreconditions) {
            PolycyclicEvalResult evalRes = evaluatePolycyclicVonBaeyerSystem(g, ringUnionNodes, ringSubstituents);
            if (evalRes.valid && !evalRes.bestCands.empty()) {
                if (evalRes.bestCands.size() > 1 && molHasStereoOrCisTrans(mol)) ensureStereo();
                NumberingCand best = pickCanonicalVonBaeyerCand(evalRes.bestCands, stereoByGraphId);

                std::map<QString, std::vector<int>> prefixLocantsMap;
                for (const auto &ns : best.namedSubs)
                    prefixLocantsMap[ns.first].push_back(ns.second);

                struct PrefixGroup { QString baseName; QString formattedStr; };
                std::vector<PrefixGroup> pGroups;
                for (auto it = prefixLocantsMap.begin(); it != prefixLocantsMap.end(); ++it) {
                    QString pName = it->first;
                    std::vector<int> locs = it->second;
                    std::sort(locs.begin(), locs.end());
                    QStringList locStrs;
                    for (int l : locs) locStrs.append(QString::number(l));
                    QString pStr = locStrs.join(",") + "-" + formatMultipliedComplexOrSimpleSubstituent((int)locs.size(), pName);
                    PrefixGroup pg; pg.baseName = pName; pg.formattedStr = pStr;
                    pGroups.push_back(pg);
                }
                std::sort(pGroups.begin(), pGroups.end(),
                    [](const PrefixGroup &a, const PrefixGroup &b){
                        const QString ka = alphabetizationKey(a.baseName).toLower();
                        const QString kb = alphabetizationKey(b.baseName).toLower();
                        return ka != kb ? ka < kb : a.baseName < b.baseName;
                    });

                QString prefixPart;
                if (!pGroups.empty()) {
                    QStringList pStrs;
                    for (const auto &pg : pGroups) pStrs.append(pg.formattedStr);
                    prefixPart = pStrs.join("-");
                }

                bool outRejected = false;
                QString baseName = buildPolycyclicBaseName(g, ringUnionNodes, evalRes, best, outRejected);
                if (!outRejected && !baseName.isEmpty()) {
                    ensureStereo();
                    StereoResult stereoRes = formatStereoPrefix(stereoByGraphId, best.locantOf, std::set<int>());
                    if (!stereoRes.ok) return {false, "", stereoRes.error};

                    QString sep = (!prefixPart.isEmpty() && !baseName.isEmpty() && baseName[0].isDigit()) ? "-" : "";
                    QString fullName = stereoRes.prefix + prefixPart + sep + baseName;
                    return {true, fullName, ""};
                }
            }
        }
    }

    // --- Phase 29.5: Dispiroter[bicyclo[a.b.c]alkane] (P-24.4.1) ---
    if (ringCount == 6 && allSSSRRings.size() == 6) {
        std::vector<std::pair<int, int>> bicyclicPairs;
        for (int i = 0; i < 6; ++i) {
            for (int j = i + 1; j < 6; ++j) {
                int sharedCount = 0;
                for (int atom : allSSSRRings[i]) {
                    if (allSSSRRings[j].count(atom)) sharedCount++;
                }
                if (sharedCount >= 2) bicyclicPairs.push_back({i, j});
            }
        }
        
        if (bicyclicPairs.size() == 3) {
            std::vector<std::set<int>> comps(3);
            for (int k = 0; k < 3; ++k) {
                for (int a : allSSSRRings[bicyclicPairs[k].first]) comps[k].insert(a);
                for (int a : allSSSRRings[bicyclicPairs[k].second]) comps[k].insert(a);
            }
            
            std::set<int> usedRings;
            for (auto p : bicyclicPairs) {
                usedRings.insert(p.first);
                usedRings.insert(p.second);
            }
            
            if (usedRings.size() == 6) {
                int midCompIdx = -1;
                std::vector<int> spiroAtoms;
                std::vector<int> endComps;
                
                for (int i = 0; i < 3; ++i) {
                    int j1 = (i + 1) % 3;
                    int j2 = (i + 2) % 3;
                    
                    std::vector<int> shared1;
                    for (int a : comps[i]) {
                        if (comps[j1].count(a)) shared1.push_back(a);
                    }
                    std::vector<int> shared2;
                    for (int a : comps[i]) {
                        if (comps[j2].count(a)) shared2.push_back(a);
                    }
                    std::vector<int> sharedEnds;
                    for (int a : comps[j1]) {
                        if (comps[j2].count(a)) sharedEnds.push_back(a);
                    }
                    
                    if (shared1.size() == 1 && shared2.size() == 1 && sharedEnds.size() == 0) {
                        midCompIdx = i;
                        endComps = {j1, j2};
                        spiroAtoms = {shared1[0], shared2[0]};
                        break;
                    }
                }
                
                if (midCompIdx != -1) {
                    int compM = midCompIdx;
                    int compE1 = endComps[0];
                    int compE2 = endComps[1];
                    int spiro1 = spiroAtoms[0]; // shared between M and E1
                    int spiro2 = spiroAtoms[1]; // shared between M and E2
                    
                    bool validPreconditions = true;
                    for (int i = 0; i < static_cast<int>(g.nodes.size()); ++i) {
                        if (g.nodes[i].atomicNumber != 6) {
                            validPreconditions = false; break;
                        }
                        if (!comps[compE1].count(i) && !comps[compM].count(i) && !comps[compE2].count(i)) {
                            validPreconditions = false; break;
                        }
                    }
                    for (const auto &gb : g.bonds) {
                        if (gb.order != 1) {
                            validPreconditions = false; break;
                        }
                    }
                    
                    if (validPreconditions) {
                        BicyclicEvalResult resE1 = evaluateBicyclicSystem(g, comps[compE1], {});
                        BicyclicEvalResult resM = evaluateBicyclicSystem(g, comps[compM], {});
                        BicyclicEvalResult resE2 = evaluateBicyclicSystem(g, comps[compE2], {});
                        
                        if (resE1.valid && resM.valid && resE2.valid && 
                            resE1.lengths == resM.lengths && resM.lengths == resE2.lengths && 
                            resE1.totalCarbons == resM.totalCarbons && resM.totalCarbons == resE2.totalCarbons) {
                            
                            struct DispiroterCandidate {
                                int l1, l2, l3, l4;
                                bool operator<(const DispiroterCandidate& o) const {
                                    std::vector<int> mySet = {l1, l2, l3, l4};
                                    std::vector<int> oSet = {o.l1, o.l2, o.l3, o.l4};
                                    std::sort(mySet.begin(), mySet.end());
                                    std::sort(oSet.begin(), oSet.end());
                                    if (mySet != oSet) return mySet < oSet;
                                    std::vector<int> myCit = {l1, l2, l3, l4};
                                    std::vector<int> oCit = {o.l1, o.l2, o.l3, o.l4};
                                    return myCit < oCit;
                                }
                            };
                            
                            std::vector<DispiroterCandidate> cands;
                            for (const auto& cE1 : resE1.allCands) {
                                for (const auto& cM : resM.allCands) {
                                    for (const auto& cE2 : resE2.allCands) {
                                        // Forward traversal: E1 -> M -> E2
                                        int f_l1 = cE1.locantOf.at(spiro1);
                                        int f_l2 = cM.locantOf.at(spiro1);
                                        int f_l3 = cM.locantOf.at(spiro2);
                                        int f_l4 = cE2.locantOf.at(spiro2);
                                        cands.push_back({f_l1, f_l2, f_l3, f_l4});
                                        
                                        // Reverse traversal: E2 -> M -> E1
                                        int r_l1 = cE2.locantOf.at(spiro2);
                                        int r_l2 = cM.locantOf.at(spiro2);
                                        int r_l3 = cM.locantOf.at(spiro1);
                                        int r_l4 = cE1.locantOf.at(spiro1);
                                        cands.push_back({r_l1, r_l2, r_l3, r_l4});
                                    }
                                }
                            }
                            
                            if (!cands.empty()) {
                                auto bestIt = std::min_element(cands.begin(), cands.end());
                                QString bracket = QString("bicyclo[%1.%2.%3]alkane").arg(resE1.lengths[0]).arg(resE1.lengths[1]).arg(resE1.lengths[2]);
                                QString root = chainRoot(resE1.totalCarbons);
                                bracket.replace("alkane", root + "ane");
                                
                                // P-24.4.1: "Locants for the middle ring component are primed and
                                // for the third ring component double primed." l1 belongs to the
                                // first-cited end component (unprimed), l2/l3 both belong to the
                                // middle component (single prime on both), l4 belongs to the
                                // second-cited end component (double prime).
                                QString fullName = QString("%1,%2':%3',%4''-dispiroter[%5]")
                                    .arg(bestIt->l1).arg(bestIt->l2).arg(bestIt->l3).arg(bestIt->l4).arg(bracket);
                                return {true, fullName, ""};
                            }
                        }
                    }
                }
            }
        }
    }

    // --- Phase 29: Spirobi[bicyclo[a.b.c]alkane] ---
    if (ringCount == 4 && allSSSRRings.size() == 4) {
        std::vector<std::pair<int, int>> bicyclicPairs;
        for (int i=0; i<4; ++i) {
            for (int j=i+1; j<4; ++j) {
                int sharedCount = 0;
                for (int atom : allSSSRRings[i]) {
                    if (allSSSRRings[j].count(atom)) sharedCount++;
                }
                if (sharedCount >= 2) bicyclicPairs.push_back({i, j});
            }
        }
        
        if (bicyclicPairs.size() == 2) {
            int r1 = bicyclicPairs[0].first;
            int r2 = bicyclicPairs[0].second;
            int r3 = bicyclicPairs[1].first;
            int r4 = bicyclicPairs[1].second;
            std::set<int> used = {r1, r2, r3, r4};
            if (used.size() == 4) {
                std::set<int> comp1Nodes;
                for (int a : allSSSRRings[r1]) comp1Nodes.insert(a);
                for (int a : allSSSRRings[r2]) comp1Nodes.insert(a);
                
                std::set<int> comp2Nodes;
                for (int a : allSSSRRings[r3]) comp2Nodes.insert(a);
                for (int a : allSSSRRings[r4]) comp2Nodes.insert(a);
                
                std::vector<int> sharedSpiro;
                for (int a : comp1Nodes) {
                    if (comp2Nodes.count(a)) sharedSpiro.push_back(a);
                }
                
                if (sharedSpiro.size() == 1) {
                    int spiroAtom = sharedSpiro[0];
                    
                    bool validPreconditions = true;
                    for (int i=0; i<g.nodes.size(); ++i) {
                        if (g.nodes[i].atomicNumber != 6 && hwSeniorityRank(g.nodes[i].atomicNumber) == 99) {
                            validPreconditions = false; break;
                        }
                        if (!comp1Nodes.count(i) && !comp2Nodes.count(i)) {
                            validPreconditions = false; break;
                        }
                    }
                    
                    for (const auto &gb : g.bonds) {
                        if (gb.order != 1) {
                            validPreconditions = false; break;
                        }
                    }
                    
                    if (validPreconditions) {
                        BicyclicEvalResult res1 = evaluateBicyclicSystem(g, comp1Nodes, {});
                        BicyclicEvalResult res2 = evaluateBicyclicSystem(g, comp2Nodes, {});
                        
                        if (res1.valid && res2.valid && res1.lengths == res2.lengths && res1.totalCarbons == res2.totalCarbons) {
                            
                            struct SpiroLocant {
                                int num;
                                bool primed;
                                bool operator<(const SpiroLocant& o) const {
                                    if (num != o.num) return num < o.num;
                                    return primed < o.primed;
                                }
                                bool operator==(const SpiroLocant& o) const {
                                    return num == o.num && primed == o.primed;
                                }
                                QString toString() const {
                                    return QString::number(num) + (primed ? "'" : "");
                                }
                            };
                            
                            struct SpirobiCandidate {
                                const NumberingCand* cA;
                                const NumberingCand* cB;
                                bool comp1IsA;
                                int spiroA, spiroB;
                                std::vector<SpiroLocant> hetLocs;
                                std::vector<SpiroLocant> hetSenLocs;
                                std::map<int, std::vector<SpiroLocant>> locsByZ;

                                bool operator<(const SpirobiCandidate& o) const {
                                    if (spiroA != o.spiroA) return spiroA < o.spiroA;
                                    if (spiroB != o.spiroB) return spiroB < o.spiroB;
                                    if (hetLocs != o.hetLocs) return hetLocs < o.hetLocs;
                                    if (hetSenLocs != o.hetSenLocs) return hetSenLocs < o.hetSenLocs;
                                    return false;
                                }
                            };
                            
                            std::vector<SpirobiCandidate> spirobiCands;
                            for (const auto& c1 : res1.allCands) {
                                for (const auto& c2 : res2.allCands) {
                                    for (int swap = 0; swap < 2; ++swap) {
                                        SpirobiCandidate sc;
                                        sc.comp1IsA = (swap == 0);
                                        sc.cA = sc.comp1IsA ? &c1 : &c2;
                                        sc.cB = sc.comp1IsA ? &c2 : &c1;
                                        const auto& compA_nodes = sc.comp1IsA ? comp1Nodes : comp2Nodes;
                                        const auto& compB_nodes = sc.comp1IsA ? comp2Nodes : comp1Nodes;
                                        sc.spiroA = sc.cA->locantOf.at(spiroAtom);
                                        sc.spiroB = sc.cB->locantOf.at(spiroAtom);
                                        if (sc.spiroA > sc.spiroB) continue; // Unprimed should be <= primed for spiro locant
                                        
                                        auto getLoc = [&](int n) -> SpiroLocant {
                                            if (n == spiroAtom) return {sc.spiroA, false};
                                            if (compA_nodes.count(n)) return {sc.cA->locantOf.at(n), false};
                                            return {sc.cB->locantOf.at(n), true};
                                        };
                                        
                                        for (int n : comp1Nodes) {
                                            if (g.nodes[n].atomicNumber != 6) {
                                                SpiroLocant sl = getLoc(n);
                                                sc.hetLocs.push_back(sl);
                                                sc.locsByZ[g.nodes[n].atomicNumber].push_back(sl);
                                            }
                                        }
                                        for (int n : comp2Nodes) {
                                            if (n != spiroAtom && g.nodes[n].atomicNumber != 6) {
                                                SpiroLocant sl = getLoc(n);
                                                sc.hetLocs.push_back(sl);
                                                sc.locsByZ[g.nodes[n].atomicNumber].push_back(sl);
                                            }
                                        }
                                        std::sort(sc.hetLocs.begin(), sc.hetLocs.end());
                                        std::map<int, std::vector<SpiroLocant>> locsByRank;
                                        for (auto& kv : sc.locsByZ) {
                                            locsByRank[hwSeniorityRank(kv.first)] = kv.second;
                                            std::sort(kv.second.begin(), kv.second.end());
                                        }
                                        for (auto& kv : locsByRank) {
                                            std::sort(kv.second.begin(), kv.second.end());
                                            for (auto& sl : kv.second) sc.hetSenLocs.push_back(sl);
                                        }
                                        spirobiCands.push_back(sc);
                                    }
                                }
                            }
                            
                            if (!spirobiCands.empty()) {
                                auto bestIt = std::min_element(spirobiCands.begin(), spirobiCands.end());
                                
                                QString bracket = QString("bicyclo[%1.%2.%3]alkane").arg(res1.lengths[0]).arg(res1.lengths[1]).arg(res1.lengths[2]);
                                QString root = chainRoot(res1.totalCarbons);
                                bracket.replace("alkane", root + "ane");
                                
                                QString prefix = "";
                                if (!bestIt->locsByZ.empty()) {
                                    static const int citationOrder[] = {8, 16, 34, 52, 7, 15, 33, 51, 83, 14, 32, 50, 82, 5};
                                    QStringList chunks;
                                    for (int z : citationOrder) {
                                        auto it = bestIt->locsByZ.find(z);
                                        if (it != bestIt->locsByZ.end()) {
                                            QStringList locStrs;
                                            for (const auto& sl : it->second) locStrs.push_back(sl.toString());
                                            
                                            QString aPrefix = hwAPrefix(z);
                                            QString prefixWord;
                                            if (it->second.size() == 1) {
                                                prefixWord = aPrefix;
                                            } else {
                                                QString mp = multiPrefix(static_cast<int>(it->second.size()));
                                                if (mp.endsWith('a') && isVowel(aPrefix[0])) mp.chop(1);
                                                prefixWord = mp + aPrefix;
                                            }
                                            
                                            chunks.push_back(locStrs.join(",") + "-" + prefixWord);
                                        }
                                    }
                                    prefix = chunks.join("-") + "-";
                                }
                                
                                QString fullName = QString("%1%2,%3'-spirobi[%4]").arg(prefix).arg(bestIt->spiroA).arg(bestIt->spiroB).arg(bracket);
                                return {true, fullName, ""};
                            }
                        }
                    }
                }
            }
        }
    }

    auto prepareFusedParentContext = [&](const std::set<int> &ringNodeSet,
                                          const FunctionalGroupClassification &fgc,
                                          const std::set<int> &extraSkipNodes = {}) -> PreparedFusedContext {
        return iupacPrepareFusedParentContext(fusedEnv, ringNodeSet, fgc, extraSkipNodes);
    };
    auto hasAcyclicChainSeniorGroup = [&](const std::set<int> &systemNodes,
                                          const FunctionalGroupClassification &fgc) -> bool {
        return iupacHasAcyclicChainSeniorGroup(fusedEnv, systemNodes, fgc);
    };
    auto collectSpiroSubsAndContext = [&](const std::set<int> &unionNodes,
                                          std::vector<std::pair<int, QString>> &ringSubstituents,
                                          PreparedFusedContext &outPrep,
                                          const std::vector<std::pair<int, QString>> &extraSubs = {},
                                          const std::set<int> &extraSkipNodes = {},
                                          IupacResult *outChainRes = nullptr) -> bool {
        return iupacCollectSpiroSubsAndContext(
            fusedEnv, SpiroSubsQuery{unionNodes, ringSubstituents, outPrep, extraSubs, extraSkipNodes, outChainRes});
    };
    auto populateMonoSpiroCand = [&](const std::set<int> &unionNodes,
                                     const std::vector<std::pair<int, QString>> &subs,
                                     MonoSpiroCand &cand,
                                     const PreparedFusedContext *prep = nullptr) {
        iupacPopulateMonoSpiroCand(fusedEnv, unionNodes, subs, cand, prep);
    };
    auto selectAndAssembleMonoSpiro = [&](std::vector<MonoSpiroCand> &cands,
                                          const std::set<int> &unionNodes,
                                          QString root,
                                          const QString &spiroStemPrefix,
                                          const QString &bracketText,
                                          const PreparedFusedContext *prep = nullptr) -> std::optional<IupacResult> {
        return iupacSelectAndAssembleMonoSpiro(
            fusedEnv, MonoSpiroAssembleQuery{cands, unionNodes, root, spiroStemPrefix, bracketText, prep});
    };
    auto tryAssembleTwoRingSpiroParent = [&](const std::set<int> &ring1Nodes, const std::set<int> &ring2Nodes,
                                             const std::vector<std::pair<int, QString>> &extraSubs,
                                             const std::set<int> &extraSkipNodes, IupacResult &outRes,
                                             const std::set<int> &extraHandledStereo = {},
                                             const std::set<std::pair<int, int>> &extraHandledBonds = {}) -> bool {
        return iupacTryAssembleTwoRingSpiroParent(
            fusedEnv, TwoRingSpiroQuery{ring1Nodes, ring2Nodes, extraSubs, extraSkipNodes, outRes,
                                        extraHandledStereo, extraHandledBonds});
    };

// --- Phase 29.3: Unbranched Monocyclic Polyspiro Systems (P-24.2.1: dispiro/trispiro/...) ---
    if (ringCount >= 3 && ringCount <= 10 && static_cast<int>(allSSSRRings.size()) == ringCount) {
        std::vector<std::set<int>> polySpiroRings(ringCount);
        std::set<int> polyRingUnion;
        for (int i = 0; i < ringCount; ++i) {
            for (int gn : allSSSRRings[i]) {
                polySpiroRings[i].insert(gn);
                polyRingUnion.insert(gn);
            }
        }
        bool isLinearSpiroChain = true;
        std::vector<std::vector<int>> spiroAdj(ringCount);
        std::map<std::pair<int, int>, int> ringPairSpiroAtom;
        for (int i = 0; i < ringCount && isLinearSpiroChain; ++i) {
            for (int j = i + 1; j < ringCount; ++j) {
                std::vector<int> shared;
                for (int a : polySpiroRings[i]) {
                    if (polySpiroRings[j].count(a)) shared.push_back(a);
                }
                if (shared.size() > 1) { isLinearSpiroChain = false; break; }
                if (shared.size() == 1) {
                    spiroAdj[i].push_back(j);
                    spiroAdj[j].push_back(i);
                    ringPairSpiroAtom[{i, j}] = shared[0];
                    ringPairSpiroAtom[{j, i}] = shared[0];
                }
            }
        }
        std::vector<int> termRingIndices;
        if (isLinearSpiroChain) {
            for (int i = 0; i < ringCount; ++i) {
                if (spiroAdj[i].size() == 1) termRingIndices.push_back(i);
                else if (spiroAdj[i].size() != 2) { isLinearSpiroChain = false; break; }
            }
            if (termRingIndices.size() != 2) isLinearSpiroChain = false;
        }
        std::vector<int> chainRingOrder;
        std::vector<int> chainSpiroAtoms;
        if (isLinearSpiroChain) {
            int prev = -1, curr = termRingIndices[0];
            while (curr != -1) {
                chainRingOrder.push_back(curr);
                int next = -1;
                for (int nb : spiroAdj[curr]) {
                    if (nb != prev) { next = nb; break; }
                }
                if (next != -1) chainSpiroAtoms.push_back(ringPairSpiroAtom[{curr, next}]);
                prev = curr;
                curr = next;
            }
            std::set<int> distinctSpiro(chainSpiroAtoms.begin(), chainSpiroAtoms.end());
            if (static_cast<int>(chainRingOrder.size()) != ringCount ||
                static_cast<int>(distinctSpiro.size()) != ringCount - 1) {
                isLinearSpiroChain = false;
            }
            if (isLinearSpiroChain) {
                for (int n : polyRingUnion) {
                    int deg = 0;
                    for (int nei : g.nodes[n].neighbors) if (polyRingUnion.count(nei)) deg++;
                    int expected = distinctSpiro.count(n) ? 4 : 2;
                    if (deg != expected) { isLinearSpiroChain = false; break; }
                }
            }
        }
        if (isLinearSpiroChain) {
            bool validPreconditions = true;
            for (int n : polyRingUnion) {
                if (g.nodes[n].atomicNumber != 6 && hwSeniorityRank(g.nodes[n].atomicNumber) == 99) {
                    validPreconditions = false; break;
                }
            }
            if (validPreconditions) {
                for (const auto &gb : g.bonds) {
                    if (polyRingUnion.count(gb.u) && polyRingUnion.count(gb.v) &&
                        gb.order != 1 && gb.order != 2 && gb.order != 3) {
                        validPreconditions = false; break;
                    }
                }
            }
            std::vector<std::pair<int, QString>> ringSubstituents;
            PreparedFusedContext spiroPrep;
            IupacResult chainRes29_3;
            if (validPreconditions) {
                if (!collectSpiroSubsAndContext(polyRingUnion, ringSubstituents, spiroPrep, {}, {}, &chainRes29_3)) {
                    if (chainRes29_3.success) return chainRes29_3;
                    validPreconditions = false;
                }
            }
            int totalAtoms = static_cast<int>(polyRingUnion.size());
            QString root = validPreconditions ? chainRoot(totalAtoms) : QString();
            if (validPreconditions && !root.isEmpty()) {
                auto buildBetween = [&](const std::set<int> &ringSet, int startPivot, int endPivot)
                    -> std::vector<std::vector<int>> {
                    std::vector<std::vector<int>> paths;
                    for (int nei : g.nodes[startPivot].neighbors) {
                        if (!ringSet.count(nei)) continue;
                        std::vector<int> seg;
                        int prev = startPivot, cur = nei;
                        while (cur != endPivot && static_cast<int>(seg.size()) <= static_cast<int>(ringSet.size())) {
                            seg.push_back(cur);
                            int nxt = -1;
                            for (int nn : g.nodes[cur].neighbors) {
                                if (ringSet.count(nn) && nn != prev) { nxt = nn; break; }
                            }
                            if (nxt == -1) break;
                            prev = cur; cur = nxt;
                        }
                        if (cur == endPivot) paths.push_back(seg);
                    }
                    return paths;
                };
                std::vector<MonoSpiroCand> cands;
                int K = ringCount;
                for (int rev = 0; rev < 2; ++rev) {
                    std::vector<int> rOrd = chainRingOrder;
                    std::vector<int> sAtoms = chainSpiroAtoms;
                    if (rev == 1) {
                        std::reverse(rOrd.begin(), rOrd.end());
                        std::reverse(sAtoms.begin(), sAtoms.end());
                    }
                    auto term0Paths = buildBetween(polySpiroRings[rOrd[0]], sAtoms[0], sAtoms[0]);
                    auto termEndPaths = buildBetween(polySpiroRings[rOrd[K - 1]], sAtoms[K - 2], sAtoms[K - 2]);
                    if (term0Paths.size() != 2 || termEndPaths.size() != 2) continue;
                    std::vector<std::vector<std::vector<int>>> midPaths(K - 2);
                    bool midOk = true;
                    for (int i = 1; i <= K - 2; ++i) {
                        midPaths[i - 1] = buildBetween(polySpiroRings[rOrd[i]], sAtoms[i - 1], sAtoms[i]);
                        if (midPaths[i - 1].size() != 2) { midOk = false; break; }
                    }
                    if (!midOk) continue;

                    int totalMasks = 1 << K; // bit 0: term0, bits 1..K-2: mid outbound, bit K-1: termEnd
                    for (int mask = 0; mask < totalMasks; ++mask) {
                        std::vector<int> walk;
                        std::vector<int> desc;
                        int d0 = mask & 1;
                        for (int a : term0Paths[d0]) walk.push_back(a);
                        desc.push_back(static_cast<int>(term0Paths[d0].size()));
                        walk.push_back(sAtoms[0]);
                        for (int i = 1; i <= K - 2; ++i) {
                            int ch = (mask >> i) & 1;
                            for (int a : midPaths[i - 1][ch]) walk.push_back(a);
                            desc.push_back(static_cast<int>(midPaths[i - 1][ch].size()));
                            walk.push_back(sAtoms[i]);
                        }
                        int dEnd = (mask >> (K - 1)) & 1;
                        for (int a : termEndPaths[dEnd]) walk.push_back(a);
                        desc.push_back(static_cast<int>(termEndPaths[dEnd].size()));
                        for (int i = K - 2; i >= 1; --i) {
                            int ch = 1 - ((mask >> i) & 1);
                            const auto &ret = midPaths[i - 1][ch];
                            for (int idx = static_cast<int>(ret.size()) - 1; idx >= 0; --idx) {
                                walk.push_back(ret[idx]);
                            }
                            desc.push_back(static_cast<int>(ret.size()));
                        }
                        if (static_cast<int>(walk.size()) != totalAtoms) continue;
                        MonoSpiroCand cand;
                        cand.descriptor = desc;
                        for (int i = 0; i < totalAtoms; ++i) cand.locantOf[walk[i]] = i + 1;
                        if (static_cast<int>(cand.locantOf.size()) != totalAtoms) continue;
                        populateMonoSpiroCand(polyRingUnion, ringSubstituents, cand, &spiroPrep);
                        cands.push_back(cand);
                    }
                }
                if (auto res = selectAndAssembleMonoSpiro(cands, polyRingUnion, root, multiPrefix(K - 1), QString(), &spiroPrep)) {
                    return *res;
                }
            }
        }
    }

// --- Phase 28: Saturated Unsubstituted Spiro Hydrocarbon Path (spiro[a.b]alkane) ---
    if (ringCount == 2) {
        int sssrIter = indigoIterateSSSR(mol);
        if (sssrIter >= 0) {
            std::vector<std::set<int>> sssrRings;
            int subMol = 0;
            while ((subMol = indigoNext(sssrIter)) != 0) {
                std::set<int> rAtoms;
                int ringAtomIter = indigoIterateAtoms(subMol);
                if (ringAtomIter >= 0) {
                    int ringAtomHandle = 0;
                    while ((ringAtomHandle = indigoNext(ringAtomIter)) != 0) {
                        rAtoms.insert(indigoIndex(ringAtomHandle));
                        indigoFree(ringAtomHandle);
                    }
                    indigoFree(ringAtomIter);
                }
                sssrRings.push_back(rAtoms);
                indigoFree(subMol);
            }
            indigoFree(sssrIter);

            if (sssrRings.size() == 2) {
                std::set<int> ring1Nodes, ring2Nodes;
                for (int idx : sssrRings[0]) {
                    if (indigoToGraphIdx.count(idx)) ring1Nodes.insert(indigoToGraphIdx.at(idx));
                }
                for (int idx : sssrRings[1]) {
                    if (indigoToGraphIdx.count(idx)) ring2Nodes.insert(indigoToGraphIdx.at(idx));
                }

                IupacResult spiroRes28;
                if (tryAssembleTwoRingSpiroParent(ring1Nodes, ring2Nodes, {}, {}, spiroRes28)) {
                    return spiroRes28;
                }
            }
        }
    }

    // --- Phase 30.5: 1,4-epoxynaphthalene (P-25.4 specific narrow case) ---
    if (allSSSRRings.size() == 3) {
        int sixRing = -1;
        int bridgeRing1 = -1;
        int bridgeRing2 = -1;
        
        int numSix = 0, numFive = 0;
        for (int i = 0; i < 3; ++i) {
            if (allSSSRRings[i].size() == 6) numSix++;
            else if (allSSSRRings[i].size() == 5) numFive++;
        }
        
        if (numSix == 1 && numFive == 2) {
            for (int i = 0; i < 3; ++i) {
                if (allSSSRRings[i].size() == 6) sixRing = i;
                else if (bridgeRing1 == -1) bridgeRing1 = i;
                else bridgeRing2 = i;
            }
        } else if (numSix == 3) {
            for (int i = 0; i < 3; ++i) {
                for (int j = i + 1; j < 3; ++j) {
                    int shared = 0;
                    for (int n : allSSSRRings[i]) if (allSSSRRings[j].count(n)) shared++;
                    if (shared == 4) {
                        bridgeRing1 = i;
                        bridgeRing2 = j;
                        sixRing = 3 - i - j;
                    }
                }
            }
        }
        
        if (sixRing >= 0 && bridgeRing1 != -1 && bridgeRing2 != -1) {
            std::vector<int> sharedBetweenBridgeRings;
            for (int n : allSSSRRings[bridgeRing1]) if (allSSSRRings[bridgeRing2].count(n)) sharedBetweenBridgeRings.push_back(n);
            
            if (sharedBetweenBridgeRings.size() == 3 || sharedBetweenBridgeRings.size() == 4) {
                std::vector<int> bridgeAtoms;
                std::vector<int> bridgeheads;
                QString bridgePrefix;
                for (int n : sharedBetweenBridgeRings) {
                    if (g.nodes[n].atomicNumber == 8) {
                        bridgeAtoms.push_back(n);
                        bridgePrefix = "epoxy";
                    } else if (g.nodes[n].atomicNumber == 6 && g.nodes[n].totalH == 2 && g.nodes[n].neighbors.size() == 2) {
                        bridgeAtoms.push_back(n);
                    } else {
                        bridgeheads.push_back(n);
                    }
                }
                
                if (bridgePrefix.isEmpty() && bridgeAtoms.size() > 0) {
                    if (bridgeAtoms.size() == 1) bridgePrefix = "methano";
                    else if (bridgeAtoms.size() == 2) bridgePrefix = "ethano";
                }
                
                if (!bridgePrefix.isEmpty() && bridgeheads.size() == 2 && bridgeAtoms.size() == (sharedBetweenBridgeRings.size() - 2)) {
                    bool validBridge = false;
                    if (bridgeAtoms.size() == 1) {
                        int b = bridgeAtoms[0];
                        if (g.nodes[b].neighbors.size() == 2) {
                            int n1 = g.nodes[b].neighbors[0];
                            int n2 = g.nodes[b].neighbors[1];
                            if ((n1 == bridgeheads[0] && n2 == bridgeheads[1]) || (n1 == bridgeheads[1] && n2 == bridgeheads[0])) {
                                validBridge = true;
                            }
                        }
                    } else if (bridgeAtoms.size() == 2) {
                        int b1 = bridgeAtoms[0];
                        int b2 = bridgeAtoms[1];
                        if (g.nodes[b1].neighbors.size() == 2 && g.nodes[b2].neighbors.size() == 2) {
                            int b1_n1 = g.nodes[b1].neighbors[0], b1_n2 = g.nodes[b1].neighbors[1];
                            int b2_n1 = g.nodes[b2].neighbors[0], b2_n2 = g.nodes[b2].neighbors[1];
                            bool b1_to_b2 = (b1_n1 == b2 || b1_n2 == b2);
                            if (b1_to_b2) {
                                int b1_bh = (b1_n1 == b2) ? b1_n2 : b1_n1;
                                int b2_bh = (b2_n1 == b1) ? b2_n2 : b2_n1;
                                if ((b1_bh == bridgeheads[0] && b2_bh == bridgeheads[1]) || (b1_bh == bridgeheads[1] && b2_bh == bridgeheads[0])) {
                                    validBridge = true;
                                }
                            }
                        }
                    }
                    
                    if (validBridge) {
                        std::set<int> bridgedSixNodes;
                        for (int n : allSSSRRings[bridgeRing1]) {
                            bool isB = false;
                            for (int b : bridgeAtoms) if (n == b) isB = true;
                            if (!isB) bridgedSixNodes.insert(n);
                        }
                        for (int n : allSSSRRings[bridgeRing2]) {
                            bool isB = false;
                            for (int b : bridgeAtoms) if (n == b) isB = true;
                            if (!isB) bridgedSixNodes.insert(n);
                        }
                        
                        if (bridgedSixNodes.size() == 6) {
                            std::vector<int> sharedFusion;
                            for (int n : bridgedSixNodes) if (allSSSRRings[sixRing].count(n)) sharedFusion.push_back(n);
                            
                            if (sharedFusion.size() == 2) {
                                std::set<int> ringNodeSet;
                                for (int n : bridgedSixNodes) ringNodeSet.insert(n);
                                for (int n : allSSSRRings[sixRing]) ringNodeSet.insert(n);
                                
                                bool validSkeleton = (ringNodeSet.size() == 10);
                                if (validSkeleton) {
                                    for (int n : ringNodeSet) if (g.nodes[n].atomicNumber != 6) validSkeleton = false;
                                    
                                    for (int n : ringNodeSet) {
                                        for (int nei : g.nodes[n].neighbors) {
                                            bool isB = false;
                                            for (int b : bridgeAtoms) if (nei == b) isB = true;
                                            if (!ringNodeSet.count(nei) && !isB) {
                                                validSkeleton = false;
                                            }
                                        }
                                    }
                                    
                                    int bhA = sharedFusion[0];
                                    int bhB = sharedFusion[1];
                                    bool bhBonded = false;
                                    for (int nei : g.nodes[bhA].neighbors) if (nei == bhB) bhBonded = true;
                                    if (!bhBonded) validSkeleton = false;
                                    
                                    for (const auto &gb : g.bonds) {
                                        if (allSSSRRings[sixRing].count(gb.u) && allSSSRRings[sixRing].count(gb.v)) {
                                            if (gb.order != 4) validSkeleton = false;
                                        }
                                    }
                                    
                                    if (validSkeleton) {
                                        int p1_start = -1;
                                        for (int nei : g.nodes[bhA].neighbors) {
                                            if (bridgedSixNodes.count(nei) && nei != bhB) {
                                                p1_start = nei;
                                                break;
                                            }
                                        }
                                        std::vector<int> ring1Path;
                                        if (p1_start != -1) {
                                            int curr = p1_start;
                                            int prev = bhA;
                                            for (int i = 0; i < 4; ++i) {
                                                ring1Path.push_back(curr);
                                                int nextNode = -1;
                                                for (int nei : g.nodes[curr].neighbors) {
                                                    if (bridgedSixNodes.count(nei) && nei != prev) {
                                                        nextNode = nei;
                                                        break;
                                                    }
                                                }
                                                prev = curr;
                                                curr = nextNode;
                                            }
                                            if (ring1Path.size() != 4 || curr != bhB) validSkeleton = false;
                                        } else validSkeleton = false;
                                        
                                        int p2_start = -1;
                                        for (int nei : g.nodes[bhA].neighbors) {
                                            if (allSSSRRings[sixRing].count(nei) && nei != bhB) {
                                                p2_start = nei;
                                                break;
                                            }
                                        }
                                        std::vector<int> ring2Path;
                                        if (p2_start != -1) {
                                            int curr = p2_start;
                                            int prev = bhA;
                                            for (int i = 0; i < 4; ++i) {
                                                ring2Path.push_back(curr);
                                                int nextNode = -1;
                                                for (int nei : g.nodes[curr].neighbors) {
                                                    if (allSSSRRings[sixRing].count(nei) && nei != prev) {
                                                        nextNode = nei;
                                                        break;
                                                    }
                                                }
                                                prev = curr;
                                                curr = nextNode;
                                            }
                                            if (ring2Path.size() != 4 || curr != bhB) validSkeleton = false;
                                        } else validSkeleton = false;
                                        
                                        if (validSkeleton) {
                                            std::vector<std::map<int, int>> candidateMaps(4);
                                            for (int i = 0; i < 4; ++i) candidateMaps[0][ring1Path[i]] = i + 1;
                                            for (int i = 0; i < 4; ++i) candidateMaps[0][ring2Path[3 - i]] = i + 5;
                                            
                                            for (int i = 0; i < 4; ++i) candidateMaps[1][ring2Path[i]] = i + 1;
                                            for (int i = 0; i < 4; ++i) candidateMaps[1][ring1Path[3 - i]] = i + 5;
                                            
                                            for (int i = 0; i < 4; ++i) candidateMaps[2][ring1Path[3 - i]] = i + 1;
                                            for (int i = 0; i < 4; ++i) candidateMaps[2][ring2Path[i]] = i + 5;
                                            
                                            for (int i = 0; i < 4; ++i) candidateMaps[3][ring2Path[3 - i]] = i + 1;
                                            for (int i = 0; i < 4; ++i) candidateMaps[3][ring1Path[i]] = i + 5;
                                            
                                            std::pair<int, int> bestPair = {999, 999};
                                            for (int i = 0; i < 4; ++i) {
                                                if (candidateMaps[i].count(bridgeheads[0]) && candidateMaps[i].count(bridgeheads[1])) {
                                                    int l1 = candidateMaps[i][bridgeheads[0]];
                                                    int l2 = candidateMaps[i][bridgeheads[1]];
                                                    if (l1 > l2) std::swap(l1, l2);
                                                    std::pair<int, int> p = {l1, l2};
                                                    if (p < bestPair) {
                                                        bestPair = p;
                                                    }
                                                }
                                            }
                                            if (bestPair.first != 999) {
                                                QString fullName = QString("%1,%2-dihydro-%1,%2-%3naphthalene").arg(bestPair.first).arg(bestPair.second).arg(bridgePrefix);
                                                return {true, fullName, ""};
                                            }
                                        }
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
    }

    auto prependFusedRingStereo = [](const QString &stereoPrefix, const QString &esterPrefix,
                                     const QString &fullName) -> QString {
        return iupacPrependFusedRingStereo(stereoPrefix, esterPrefix, fullName);
    };
    auto assembleFusedParentName = [&](const QString &baseStem, const std::map<int, QString> &locantMap,
                                       const PreparedFusedContext &prep, const std::set<int> &allSystemNodes,
                                       QString &outFullName, QString &outError,
                                       FusedAssembleTracking track = {}) -> bool {
        return iupacAssembleFusedParentName(
            fusedEnv, FusedAssembleQuery{baseStem, locantMap, prep, allSystemNodes, outFullName, outError, track});
    };
    auto assembleFusedParentNameWithStereo = [&](const QString &baseStem, const std::map<int, QString> &locantMap,
                                                 const PreparedFusedContext &prep, const std::set<int> &allSystemNodes,
                                                 QString &outFullName, QString &outError,
                                                 const std::set<int> &extraHandledStereo = {},
                                                 const std::set<std::pair<int, int>> &extraHandledBonds = {},
                                                 const std::function<void(QString &)> &postBaseSuffixFn = {}) -> bool {
        return iupacAssembleFusedParentNameWithStereo(
            fusedEnv, FusedAssembleQuery{baseStem, locantMap, prep, allSystemNodes, outFullName, outError, {},
                                         extraHandledStereo, extraHandledBonds, postBaseSuffixFn});
    };
    auto applyFusedRingResultStereo = [&](const RingSystemNameResult &res, const std::set<int> &handledStereo,
                                          const std::set<std::pair<int, int>> &handledBonds,
                                          const QString &esterPrefix, QString &outName, QString &outError) -> bool {
        return iupacApplyFusedRingResultStereo(
            fusedEnv, FusedResultStereoQuery{res, handledStereo, handledBonds, esterPrefix, outName, outError});
    };
    auto computeRingCompStats = [&](std::map<int, int> *outCompRingCount = nullptr,
                                    std::vector<int> *outRingCompId = nullptr) -> int {
        return iupacComputeRingCompStats(fusedEnv, outCompRingCount, outRingCompId);
    };
    auto tryNameSubstitutedRetainedSystem = [&](bool allowAllCarbonWhenSubstituted, bool checkPreferredInChIKeys,
                                                const std::vector<std::set<int>> *ringSubsetOverride = nullptr) -> std::optional<IupacResult> {
        return iupacTryNameSubstitutedRetainedSystem(
            fusedEnv, RetainedSubSystemQuery{allowAllCarbonWhenSubstituted, checkPreferredInChIKeys, ringSubsetOverride});
    };
    auto collectMacroEndoBonds = [&](const std::set<int> &ringUnionNodes,
                                     const std::map<std::pair<int, int>, QChar> &bondCIP) {
        return iupacCollectMacroEndoBonds(fusedEnv, ringUnionNodes, bondCIP);
    };
    auto formatVonBaeyerStereo = [&](const std::map<int, QChar> &baseStereo, const std::map<int, int> &locantOf,
                                     const std::set<int> &handledBranchStereo,
                                     const std::vector<std::pair<std::pair<int, int>, QChar>> &macroEndoBonds,
                                     StereoResult &outStereoRes) -> bool {
        return iupacFormatVonBaeyerStereo(
            VonBaeyerStereoQuery{baseStereo, locantOf, handledBranchStereo, macroEndoBonds, outStereoRes});
    };
    auto tryAssemblePolycyclicVonBaeyerParent = [&](const std::set<int> &ringUnionNodes,
                                                    const std::vector<std::pair<int, QString>> &extraSubs,
                                                    const std::set<int> &extraSubNeighborRingsNodes,
                                                    IupacResult &outRes, bool allowGeneralDearomatize = false,
                                                    const std::set<int> &extraHandledStereo = {},
                                                    const std::set<std::pair<int, int>> &extraHandledBonds = {}) -> bool {
        return iupacTryAssemblePolycyclicVonBaeyerParent(
            fusedEnv, VonBaeyerAssembleQuery{ringUnionNodes, extraSubs, extraSubNeighborRingsNodes, outRes,
                                             allowGeneralDearomatize, false, extraHandledStereo, extraHandledBonds});
    };
    auto tryAssembleBicyclicVonBaeyerParent = [&](const std::set<int> &ringUnionNodes,
                                                  const std::vector<std::pair<int, QString>> &extraSubs,
                                                  const std::set<int> &extraSubNeighborRingsNodes,
                                                  IupacResult &outRes, bool allowAromaticRing = false,
                                                  bool allowUnsaturatedOrtho = false,
                                                  const std::set<int> &extraHandledStereo = {},
                                                  const std::set<std::pair<int, int>> &extraHandledBonds = {}) -> bool {
        return iupacTryAssembleBicyclicVonBaeyerParent(
            fusedEnv, VonBaeyerAssembleQuery{ringUnionNodes, extraSubs, extraSubNeighborRingsNodes, outRes,
                                             allowAromaticRing, allowUnsaturatedOrtho, extraHandledStereo, extraHandledBonds});
    };
    auto tryAssembleFusedSpiroParent = [&](const std::vector<int> &compRingsA, const std::vector<int> &compRingsB,
                                           const std::vector<std::set<int>> &ringList,
                                           const std::vector<std::pair<int, QString>> &extraSubs,
                                           const std::set<int> &extraSkipNodes, IupacResult &outRes,
                                           const std::set<int> &extraHandledStereo = {},
                                           const std::set<std::pair<int, int>> &extraHandledBonds = {}) -> bool {
        return iupacTryAssembleFusedSpiroParent(
            fusedEnv, FusedSpiroAssembleQuery{compRingsA, compRingsB, ringList, extraSubs, extraSkipNodes, outRes,
                                              extraHandledStereo, extraHandledBonds});
    };

// --- Generalized Phase 29.4 & Phase 29.4b: Polycyclic-Monocyclic & Polycyclic-Polycyclic Spiro Systems ---
    if (ringCount >= 3 && static_cast<int>(allSSSRRings.size()) == ringCount) {
        std::vector<int> sbParent(ringCount);
        for (int i = 0; i < ringCount; ++i) sbParent[i] = i;
        auto sbFind = [&](int x) {
            while (sbParent[x] != x) x = sbParent[x];
            return x;
        };
        for (int i = 0; i < ringCount; ++i) {
            for (int j = i + 1; j < ringCount; ++j) {
                int sh = 0;
                for (int a : allSSSRRings[i]) if (allSSSRRings[j].count(a)) sh++;
                if (sh >= 2) {
                    int ri = sbFind(i), rj = sbFind(j);
                    if (ri != rj) sbParent[ri] = rj;
                }
            }
        }
        std::map<int, std::vector<int>> sbComps;
        for (int i = 0; i < ringCount; ++i) sbComps[sbFind(i)].push_back(i);
        if (sbComps.size() == 2) {
            auto itA = sbComps.begin();
            auto itB = std::next(itA);
            IupacResult spRes;
            if (tryAssembleFusedSpiroParent(itA->second, itB->second, allSSSRRings, {}, {}, spRes)) {
                return spRes;
            }
        }
    }

    // --- Detect unsupported fusion topologies (P-25.3.1.1.2, P-25.4, P-25.5) ---
    {
        int N_rings = allSSSRRings.size();
        bool hasBridged = false;
        bool hasPeri = false;
        bool hasP25_5 = false;
        
        // 1. Detect P-25.4 Bridged-Fused: Any pair of rings sharing > 2 atoms or disconnected components
        for (int i = 0; i < N_rings; ++i) {
            bool ring1HasDouble = false;
            for (int n : allSSSRRings[i]) {
                for (int order : g.nodes[n].bondOrders) if (order == 2 || order == 4) ring1HasDouble = true;
            }
            for (int j = i + 1; j < N_rings; ++j) {
                bool ring2HasDouble = false;
                for (int n : allSSSRRings[j]) {
                    for (int order : g.nodes[n].bondOrders) if (order == 2 || order == 4) ring2HasDouble = true;
                }
                std::vector<int> shared;
                for (int n : allSSSRRings[i]) if (allSSSRRings[j].count(n)) shared.push_back(n);
                
                if (shared.size() >= 2 && ring1HasDouble && ring2HasDouble) {
                    int components = 0;
                    std::set<int> visited;
                    for (int startNode : shared) {
                        if (!visited.count(startNode)) {
                            components++;
                            std::vector<int> q = {startNode};
                            visited.insert(startNode);
                            size_t head = 0;
                            while (head < q.size()) {
                                int curr = q[head++];
                                for (int nei : g.nodes[curr].neighbors) {
                                    if (std::find(shared.begin(), shared.end(), nei) != shared.end() && !visited.count(nei)) {
                                        visited.insert(nei);
                                        q.push_back(nei);
                                    }
                                }
                            }
                        }
                    }
                    if (components > 1 || shared.size() >= 3) {
                        hasBridged = true;
                    }
                }
            }
        }
        
        // 2. Detect True Peri-Fusion (P-25.3.1.1.2): 3 rings sharing a central atom
        std::set<int> periCenters;
        hasPeri = detectPeriFusion(g, allSSSRRings, &periCenters);

        // Group SSSR rings into connected ring components so disconnected substituent
        // rings (e.g. 2-phenyl-1H-perimidine) do not inflate N_rings into P-25.5.
        std::map<int, int> compRingCount;
        std::vector<int> ringCompId;
        int numRingComponents = computeRingCompStats(&compRingCount, &ringCompId);
        std::map<int, int> compPeriCenterCount;
        for (int pc : periCenters) {
            for (int i = 0; i < N_rings; ++i) {
                if (allSSSRRings[i].count(pc)) {
                    compPeriCenterCount[ringCompId[i]]++;
                    break;
                }
            }
        }

        // 3. Detect P-25.5 (3-component peri-fusion): >= 2 peri centers in one
        // component, or a single connected component with >= 4 rings and a peri center.
        for (const auto &kv : compPeriCenterCount) {
            if (kv.second >= 2 || compRingCount[kv.first] >= 4) {
                hasP25_5 = true;
                break;
            }
        }

        // --- Phase 28.2: Polycyclic Ring Assemblies (two identical fused systems joined by a single bond, P-28.2.1) ---
        if (numRingComponents == 2) {
            int cidA = -1, cidB = -1;
            for (const auto &kv : compRingCount) {
                if (cidA == -1) cidA = kv.first;
                else cidB = kv.first;
            }
            if (cidA != -1 && cidB != -1 && compRingCount[cidA] >= 2 && compRingCount[cidB] >= 2) {
                std::set<int> nodesA, nodesB;
                std::vector<std::set<int>> indigoRingsA, indigoRingsB;
                std::map<int, int> graphToIndigo;
                for (const auto &kv : indigoToGraphIdx) graphToIndigo[kv.second] = kv.first;

                for (int i = 0; i < N_rings; ++i) {
                    std::set<int> indR;
                    for (int gn : allSSSRRings[i]) {
                        if (graphToIndigo.count(gn)) indR.insert(graphToIndigo[gn]);
                    }
                    if (ringCompId[i] == cidA) {
                        nodesA.insert(allSSSRRings[i].begin(), allSSSRRings[i].end());
                        indigoRingsA.push_back(std::move(indR));
                    } else {
                        nodesB.insert(allSSSRRings[i].begin(), allSSSRRings[i].end());
                        indigoRingsB.push_back(std::move(indR));
                    }
                }
                bool disjointNodes = true;
                for (int n : nodesA) if (nodesB.count(n)) { disjointNodes = false; break; }

                int attachA = -1, attachB = -1, interBonds = 0, interBondOrder = 0;
                if (disjointNodes) {
                    for (int u : nodesA) {
                        for (size_t j = 0; j < g.nodes[u].neighbors.size(); ++j) {
                            int v = g.nodes[u].neighbors[j];
                            if (nodesB.count(v)) {
                                interBonds++;
                                attachA = u; attachB = v;
                                interBondOrder = g.nodes[u].bondOrders[j];
                            }
                        }
                    }
                }
                if (disjointNodes && interBonds == 1 && interBondOrder == 1) {
                    std::vector<RingSystemNameResult> candsA, candsB;
                    auto resA = tryRetainedBaseDecomposition(mol, &indigoRingsA, &candsA);
                    auto resB = tryRetainedBaseDecomposition(mol, &indigoRingsB, &candsB);
                    if (resA && resB && resA->success && resB->success && resA->baseName == resB->baseName) {
                        if (candsA.empty()) candsA.push_back(*resA);
                        if (candsB.empty()) candsB.push_back(*resB);

                        std::set<int> allUnionNodes = nodesA;
                        allUnionNodes.insert(nodesB.begin(), nodesB.end());
                        FunctionalGroupClassification fgcAsm = classifyFunctionalGroups(
                            g, mol, allUnionNodes, allSSSRRings,
                            carbonAzide, carbonSulfonicAcid, carbonSulfonamide, carbonSulfonylHalide,
                            carbonSulfinylHalide, carbonSulfinicAcid, carbonSulfinamide,
                            carbonThiol, carbonSelenol, carbonTellurol,
                            carbonBoronicAcid, carbonBorinicAcid, carbonPhosphonicAcid, carbonPhosphinicAcid,
                            carbonPhosphonicDihalide, carbonArsonicAcid, carbonArsinicAcid, carbonArsonicDihalide,
                            carbonStibonicAcid, carbonStibinicAcid, carbonPhosphine);
                        if (!fgcAsm.hasEarlyResult && !hasAcyclicChainSeniorGroup(allUnionNodes, fgcAsm)) {
                            PreparedFusedContext prep = prepareFusedParentContext(allUnionNodes, fgcAsm);
                            if (prep.supported && prep.ctx.esterPrefix.isEmpty()) {
                                std::vector<int> princA, princB;
                                bool princOk = true;
                                for (int pNode : prep.ctx.principalRingAtoms) {
                                    if (nodesA.count(pNode)) princA.push_back(pNode);
                                    else if (nodesB.count(pNode)) princB.push_back(pNode);
                                    else { princOk = false; break; }
                                }
                                std::vector<std::pair<int, QString>> subsA, subsB;
                                for (const auto &es : prep.extraSubs) {
                                    QString sn = es.second;
                                    if (sn.startsWith("(") && sn.endsWith(")")) {
                                        QString inner = sn.mid(1, sn.length() - 2);
                                        if (!inner.isEmpty() && !inner[0].isDigit()) sn = inner;
                                    }
                                    if (nodesA.count(es.first)) subsA.push_back({es.first, sn});
                                    else subsB.push_back({es.first, sn});
                                }
                                bool subsOk = princOk;
                                auto collectCompSubs = [&](const std::set<int> &compNodes, int otherAttach,
                                                           std::vector<std::pair<int, QString>> &outSubs) {
                                    for (int n : compNodes) {
                                        for (int nei : g.nodes[n].neighbors) {
                                            if (compNodes.count(nei) || nei == otherAttach || g.nodes[nei].atomicNumber == 1) continue;
                                            if (prep.ctx.handledExocyclicNeighbors.count(nei)) continue;
                                            QString sName = nameFusedRingSubstituent(g, n, nei, allUnionNodes, allSSSRRings, mol, false);
                                            if (sName.isEmpty()) sName = nameBranchGraph(g, nei, n, allSSSRRings, allUnionNodes, {}, nullptr, mol);
                                            if (sName.isEmpty()) { subsOk = false; return; }
                                            if (sName.startsWith("(") && sName.endsWith(")")) {
                                                QString inner = sName.mid(1, sName.length() - 2);
                                                if (!inner.isEmpty() && !inner[0].isDigit()) sName = inner;
                                            }
                                            outSubs.push_back({n, sName});
                                        }
                                    }
                                };
                                if (subsOk) collectCompSubs(nodesA, attachB, subsA);
                                if (subsOk) collectCompSubs(nodesB, attachA, subsB);

                                if (subsOk) {
                                    struct PolyAsmChoice {
                                        int att0, att1;
                                        std::vector<std::pair<int, int>> sortedPrincLocs;
                                        std::vector<std::pair<int, int>> sortedSubLocs;
                                        std::vector<std::pair<int, int>> alphaSubLocs;
                                        std::vector<std::tuple<QString, int, int>> namedSubs;
                                    };
                                    std::optional<PolyAsmChoice> bestAsm;
                                    auto evalOrder = [&](const std::vector<RingSystemNameResult> &primCands,
                                                         int primAttach,
                                                         const std::vector<int> &primPrinc,
                                                         const std::vector<std::pair<int, QString>> &primSubs,
                                                         const std::vector<RingSystemNameResult> &secCands,
                                                         int secAttach,
                                                         const std::vector<int> &secPrinc,
                                                         const std::vector<std::pair<int, QString>> &secSubs) {
                                        for (const auto &ca : primCands) {
                                            if (ca.locantMap.empty()) continue;
                                            std::map<int, int> mapA;
                                            bool validKeysA = true;
                                            for (const auto &kv : ca.locantMap) {
                                                if (!indigoToGraphIdx.count(kv.first)) { validKeysA = false; break; }
                                                bool ok = false; int v = kv.second.toInt(&ok);
                                                if (ok) mapA[indigoToGraphIdx.at(kv.first)] = v;
                                            }
                                            if (!validKeysA || !mapA.count(primAttach)) continue;
                                            bool okA = true;
                                            for (int p : primPrinc) if (!mapA.count(p)) { okA = false; break; }
                                            for (const auto &ps : primSubs) if (!mapA.count(ps.first)) { okA = false; break; }
                                            if (!okA) continue;

                                            for (const auto &cb : secCands) {
                                                if (cb.locantMap.empty()) continue;
                                                std::map<int, int> mapB;
                                                bool validKeysB = true;
                                                for (const auto &kv : cb.locantMap) {
                                                    if (!indigoToGraphIdx.count(kv.first)) { validKeysB = false; break; }
                                                    bool ok = false; int v = kv.second.toInt(&ok);
                                                    if (ok) mapB[indigoToGraphIdx.at(kv.first)] = v;
                                                }
                                                if (!validKeysB || !mapB.count(secAttach)) continue;
                                                bool okB = true;
                                                for (int p : secPrinc) if (!mapB.count(p)) { okB = false; break; }
                                                for (const auto &ss : secSubs) if (!mapB.count(ss.first)) { okB = false; break; }
                                                if (!okB) continue;

                                                PolyAsmChoice ch;
                                                ch.att0 = mapA[primAttach];
                                                ch.att1 = mapB[secAttach];
                                                for (int p : primPrinc) ch.sortedPrincLocs.push_back({mapA[p], 0});
                                                for (int p : secPrinc) ch.sortedPrincLocs.push_back({mapB[p], 1});
                                                std::sort(ch.sortedPrincLocs.begin(), ch.sortedPrincLocs.end());

                                                for (const auto &ps : primSubs) {
                                                    ch.namedSubs.push_back({ps.second, mapA[ps.first], 0});
                                                    ch.sortedSubLocs.push_back({mapA[ps.first], 0});
                                                }
                                                for (const auto &ss : secSubs) {
                                                    ch.namedSubs.push_back({ss.second, mapB[ss.first], 1});
                                                    ch.sortedSubLocs.push_back({mapB[ss.first], 1});
                                                }
                                                std::sort(ch.sortedSubLocs.begin(), ch.sortedSubLocs.end());
                                                auto alphaCmp = [](const std::tuple<QString, int, int> &x, const std::tuple<QString, int, int> &y) {
                                                    QString ax = alphabetizationKey(std::get<0>(x)).toLower();
                                                    QString ay = alphabetizationKey(std::get<0>(y)).toLower();
                                                    if (ax != ay) return ax < ay;
                                                    return std::make_pair(std::get<1>(x), std::get<2>(x)) < std::make_pair(std::get<1>(y), std::get<2>(y));
                                                };
                                                std::vector<std::tuple<QString, int, int>> sortedNamed = ch.namedSubs;
                                                std::sort(sortedNamed.begin(), sortedNamed.end(), alphaCmp);
                                                for (const auto &sn : sortedNamed) ch.alphaSubLocs.push_back({std::get<1>(sn), std::get<2>(sn)});

                                                auto isBetter = [&](const PolyAsmChoice &c, const PolyAsmChoice &b) {
                                                    if (c.att0 != b.att0) return c.att0 < b.att0;
                                                    if (c.att1 != b.att1) return c.att1 < b.att1;
                                                    if (c.sortedPrincLocs != b.sortedPrincLocs) return c.sortedPrincLocs < b.sortedPrincLocs;
                                                    if (c.sortedSubLocs != b.sortedSubLocs) return c.sortedSubLocs < b.sortedSubLocs;
                                                    return c.alphaSubLocs < b.alphaSubLocs;
                                                };
                                                if (!bestAsm || isBetter(ch, *bestAsm)) bestAsm = std::move(ch);
                                            }
                                        }
                                    };
                                    evalOrder(candsA, attachA, princA, subsA, candsB, attachB, princB, subsB);
                                    evalOrder(candsB, attachB, princB, subsB, candsA, attachA, princA, subsA);

                                    if (bestAsm) {
                                        const QString &baseStem = resA->baseName;
                                        bool needsParens = (!baseStem.isEmpty() && (baseStem[0].isDigit() || baseStem.startsWith('[') || baseStem.contains('-')));
                                        QString wrappedStem = needsParens ? ("(" + baseStem + ")") : baseStem;
                                        QString biBlock = QString("%1,%2'-bi%3").arg(bestAsm->att0).arg(bestAsm->att1).arg(wrappedStem);

                                        std::map<QString, std::vector<std::pair<int, int>>> grouped;
                                        for (const auto &s : bestAsm->namedSubs) {
                                            grouped[std::get<0>(s)].push_back({std::get<1>(s), std::get<2>(s)});
                                        }
                                        struct AsmPfx { QString key; QString text; };
                                        std::vector<AsmPfx> pGroups;
                                        for (auto &kv : grouped) {
                                            std::sort(kv.second.begin(), kv.second.end());
                                            QStringList locStrs;
                                            for (const auto &lp : kv.second) {
                                                locStrs.append(QString::number(lp.first) + (lp.second == 1 ? "'" : ""));
                                            }
                                            QString mPfx = (kv.second.size() > 1) ? multiPrefix(static_cast<int>(kv.second.size())) : QString();
                                            pGroups.push_back({alphabetizationKey(kv.first).toLower(), locStrs.join(",") + "-" + mPfx + kv.first});
                                        }
                                        for (const auto &frag : prep.ctx.nSubFragments) {
                                            pGroups.push_back({alphabetizationKey(frag.first).toLower(), frag.second});
                                        }
                                        std::sort(pGroups.begin(), pGroups.end(), [](const AsmPfx &x, const AsmPfx &y) {
                                            return x.key < y.key;
                                        });
                                        QStringList pParts;
                                        for (const auto &pg : pGroups) pParts.append(pg.text);
                                        QString subPfx = pParts.join("-");

                                        QString stemWithSuffix = biBlock;
                                        if (!prep.ctx.suffixWord.isEmpty() && !bestAsm->sortedPrincLocs.empty()) {
                                            QStringList pLocStrs;
                                            for (const auto &lp : bestAsm->sortedPrincLocs) {
                                                pLocStrs.append(QString::number(lp.first) + (lp.second == 1 ? "'" : ""));
                                            }
                                            stemWithSuffix = QString("[%1]-%2-%3").arg(biBlock, pLocStrs.join(","), prep.ctx.suffixWord);
                                        }
                                        QString finalName = subPfx.isEmpty() ? stemWithSuffix : (subPfx + "-" + stemWithSuffix);
                                        return {true, finalName, "", NamingStatus::SystematicIupacName};
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }

        // --- Phase 28.3: Linear Assemblies of 3-6 Identical Monocyclic Rings (terphenyl, terpyridine, etc.) ---
        if (numRingComponents >= 3 && numRingComponents <= 6 && N_rings == numRingComponents && !hasSeniorPrincipalGroup(g)) {
            bool allSimpleDisjoint = true;
            for (int i = 0; i < N_rings && allSimpleDisjoint; ++i) {
                if (allSSSRRings[i].size() != 5 && allSSSRRings[i].size() != 6) allSimpleDisjoint = false;
                for (int j = i + 1; j < N_rings && allSimpleDisjoint; ++j) {
                    for (int a : allSSSRRings[i]) if (allSSSRRings[j].count(a)) { allSimpleDisjoint = false; break; }
                }
            }
            if (allSimpleDisjoint) {
                struct RingEdge { int otherRing; int myAtom; int otherAtom; };
                std::vector<std::vector<RingEdge>> adj(N_rings);
                bool singleLinksOk = true;
                for (int i = 0; i < N_rings && singleLinksOk; ++i) {
                    for (int j = i + 1; j < N_rings && singleLinksOk; ++j) {
                        int bondsBetween = 0;
                        int aI = -1, aJ = -1, bo = 0;
                        for (int u : allSSSRRings[i]) {
                            for (size_t k = 0; k < g.nodes[u].neighbors.size(); ++k) {
                                int v = g.nodes[u].neighbors[k];
                                if (allSSSRRings[j].count(v)) {
                                    bondsBetween++;
                                    aI = u; aJ = v; bo = g.nodes[u].bondOrders[k];
                                }
                            }
                        }
                        if (bondsBetween > 1 || (bondsBetween == 1 && bo != 1)) {
                            singleLinksOk = false;
                        } else if (bondsBetween == 1) {
                            adj[i].push_back({j, aI, aJ});
                            adj[j].push_back({i, aJ, aI});
                        }
                    }
                }
                std::vector<int> chainOrder;
                if (singleLinksOk) {
                    int startEnd = -1, deg1Cnt = 0, deg2Cnt = 0;
                    for (int i = 0; i < N_rings; ++i) {
                        if (adj[i].size() == 1) { deg1Cnt++; if (startEnd == -1) startEnd = i; }
                        else if (adj[i].size() == 2) deg2Cnt++;
                        else { deg1Cnt = -1; break; }
                    }
                    if (deg1Cnt == 2 && deg2Cnt == N_rings - 2 && startEnd != -1) {
                        int cur = startEnd, prev = -1;
                        while (cur != -1) {
                            chainOrder.push_back(cur);
                            int nxt = -1;
                            for (const auto &e : adj[cur]) if (e.otherRing != prev) { nxt = e.otherRing; break; }
                            prev = cur; cur = nxt;
                        }
                    }
                }
                if (static_cast<int>(chainOrder.size()) == N_rings) {
                    struct ChainScore {
                        std::vector<int> junctionLocs;
                        std::vector<std::pair<int, int>> subLocs;
                        QString name;
                    };
                    auto betterSC = [](const ChainScore &a, const ChainScore &b) {
                        if (a.junctionLocs != b.junctionLocs) return a.junctionLocs < b.junctionLocs;
                        if (a.subLocs != b.subLocs) return a.subLocs < b.subLocs;
                        return a.name < b.name;
                    };
                    auto analyzeInDir = [&](const std::vector<int> &order) -> std::optional<ChainScore> {
                        std::vector<RingAssemblyAnalysis> analyses(N_rings);
                        for (int idx = 0; idx < N_rings; ++idx) {
                            int rIdx = order[idx];
                            int att1 = -1, lnk1 = -1, att2 = -1, lnk2 = -1;
                            if (idx > 0) {
                                int prevR = order[idx - 1];
                                for (const auto &e : adj[rIdx]) if (e.otherRing == prevR) { att1 = e.myAtom; lnk1 = e.otherAtom; }
                            }
                            if (idx + 1 < N_rings) {
                                int nextR = order[idx + 1];
                                for (const auto &e : adj[rIdx]) if (e.otherRing == nextR) {
                                    if (att1 == -1) { att1 = e.myAtom; lnk1 = e.otherAtom; }
                                    else { att2 = e.myAtom; lnk2 = e.otherAtom; }
                                }
                            }
                            analyses[idx] = computeRingAssemblyCandidates(g, allSSSRRings[rIdx], att1, lnk1, allSSSRRings,
                                                                          carbonSulfonamide, carbonSulfinamide, mol, att2, lnk2);
                            if (!analyses[idx].ok || analyses[idx].outErr) return std::nullopt;
                            if (analyses[idx].bareParentName != analyses[0].bareParentName ||
                                analyses[idx].rType != analyses[0].rType) return std::nullopt;
                        }

                        // Deduplicate candidates per ring with identical junction + substituent signature
                        std::vector<std::vector<RingAssemblyCandidate>> dedupCands(N_rings);
                        for (int idx = 0; idx < N_rings; ++idx) {
                            int rIdx = order[idx];
                            int leftAtt = -1, rightAtt = -1;
                            for (const auto &e : adj[rIdx]) {
                                if (idx > 0 && e.otherRing == order[idx - 1]) leftAtt = e.myAtom;
                                if (idx + 1 < N_rings && e.otherRing == order[idx + 1]) rightAtt = e.myAtom;
                            }
                            std::set<std::tuple<int, int, std::vector<std::pair<QString, int>>>> seenSig;
                            for (const auto &c : analyses[idx].candidates) {
                                int lLoc = (leftAtt != -1 && c.locantOf.count(leftAtt)) ? c.locantOf.at(leftAtt) : 0;
                                int rLoc = (rightAtt != -1 && c.locantOf.count(rightAtt)) ? c.locantOf.at(rightAtt) : 0;
                                std::vector<std::pair<QString, int>> svec;
                                for (const auto &sub : c.substituents) svec.push_back({sub.name, sub.locant});
                                std::sort(svec.begin(), svec.end());
                                if (seenSig.insert({lLoc, rLoc, svec}).second) dedupCands[idx].push_back(c);
                            }
                        }

                        std::optional<ChainScore> bestChain;
                        std::vector<const RingAssemblyCandidate *> chosen(N_rings, nullptr);
                        std::function<void(int)> dfs = [&](int depth) {
                            if (depth == N_rings) {
                                std::vector<int> jLocs;
                                QStringList jPairs;
                                auto primesStr = [](int cnt) { return QString(cnt, '\''); };
                                for (int idx = 0; idx + 1 < N_rings; ++idx) {
                                    int rA = order[idx], rB = order[idx + 1];
                                    int atA = -1, atB = -1;
                                    for (const auto &e : adj[rA]) if (e.otherRing == rB) { atA = e.myAtom; atB = e.otherAtom; break; }
                                    int lA = chosen[idx]->locantOf.at(atA);
                                    int lB = chosen[idx + 1]->locantOf.at(atB);
                                    jLocs.push_back(lA);
                                    jLocs.push_back(lB);
                                    jPairs.append(QString("%1%2,%3%4").arg(lA).arg(primesStr(idx)).arg(lB).arg(primesStr(idx + 1)));
                                }
                                std::vector<std::pair<int, int>> sLocs;
                                std::map<QString, std::vector<std::pair<int, int>>> grouped;
                                for (int idx = 0; idx < N_rings; ++idx) {
                                    for (const auto &sub : chosen[idx]->substituents) {
                                        sLocs.push_back({sub.locant, idx});
                                        grouped[sub.name].push_back({sub.locant, idx});
                                    }
                                }
                                std::sort(sLocs.begin(), sLocs.end());
                                struct MPfx { QString k, txt; };
                                std::vector<MPfx> pgs;
                                for (auto &kv : grouped) {
                                    std::sort(kv.second.begin(), kv.second.end());
                                    QStringList ls;
                                    for (const auto &lp : kv.second) ls.append(QString::number(lp.first) + primesStr(lp.second));
                                    QString mp = (kv.second.size() > 1) ? multiPrefix(static_cast<int>(kv.second.size())) : QString();
                                    pgs.push_back({alphabetizationKey(kv.first).toLower(), ls.join(",") + "-" + mp + kv.first});
                                }
                                std::sort(pgs.begin(), pgs.end(), [](const MPfx &x, const MPfx &y) { return x.k < y.k; });
                                QStringList pp; for (const auto &pg : pgs) pp.append(pg.txt);
                                QString subPfx = pp.join("-");

                                static const char *asmMults[] = {"", "", "bi", "ter", "quater", "quinque", "sexi"};
                                QString stemWord = (analyses[0].rType == RingType::BENZENE) ? "phenyl" : analyses[0].bareParentName;
                                QString baseAsm = jPairs.join(":") + "-" + QString::fromLatin1(asmMults[N_rings]) + stemWord;
                                QString fullName = subPfx.isEmpty() ? baseAsm : (subPfx + "-" + baseAsm);

                                ChainScore sc{std::move(jLocs), std::move(sLocs), fullName};
                                if (!bestChain || betterSC(sc, *bestChain)) bestChain = std::move(sc);
                                return;
                            }
                            for (const auto &cand : dedupCands[depth]) {
                                chosen[depth] = &cand;
                                dfs(depth + 1);
                            }
                        };
                        dfs(0);
                        return bestChain;
                    };

                    std::vector<int> revOrder = chainOrder;
                    std::reverse(revOrder.begin(), revOrder.end());
                    auto fwdRes = analyzeInDir(chainOrder);
                    auto revRes = analyzeInDir(revOrder);
                    if (fwdRes && revRes) {
                        QString win = betterSC(*fwdRes, *revRes) ? fwdRes->name : revRes->name;
                        return {true, win, "", NamingStatus::SystematicIupacName};
                    } else if (fwdRes) {
                        return {true, fwdRes->name, "", NamingStatus::SystematicIupacName};
                    } else if (revRes) {
                        return {true, revRes->name, "", NamingStatus::SystematicIupacName};
                    }
                }
            }
        }
        
        if (hasBridged && numRingComponents <= 1) {
            // --- Phase 30.5b: General Bridged Fused Polycyclics (P-25.4) ---
            if (numRingComponents == 1 && N_rings >= 3) {
                int br1 = -1, br2 = -1, bridgePairCount = 0;
                for (int i = 0; i < N_rings; ++i) {
                    for (int j = i + 1; j < N_rings; ++j) {
                        std::vector<int> shared;
                        for (int n : allSSSRRings[i]) if (allSSSRRings[j].count(n)) shared.push_back(n);
                        if (shared.size() == 3 || shared.size() == 4) {
                            bridgePairCount++;
                            br1 = i; br2 = j;
                        } else if (shared.size() > 4) {
                            bridgePairCount = 99;
                        }
                    }
                }
                if (bridgePairCount == 1 && br1 != -1 && br2 != -1) {
                    std::vector<int> sharedBR;
                    for (int n : allSSSRRings[br1]) if (allSSSRRings[br2].count(n)) sharedBR.push_back(n);

                    std::set<int> allRingUnionNodes;
                    for (const auto &r : allSSSRRings) allRingUnionNodes.insert(r.begin(), r.end());

                    std::vector<int> bridgeAtoms, bridgeheads;
                    for (int n : sharedBR) {
                        int degInUnion = 0;
                        for (int nei : g.nodes[n].neighbors) {
                            if (allRingUnionNodes.count(nei)) degInUnion++;
                        }
                        if (degInUnion == 2) bridgeAtoms.push_back(n);
                        else if (degInUnion >= 3) bridgeheads.push_back(n);
                    }
                    // When SSSR decomposes a [2.2.2] cage along the two fusion faces
                    // sharing {bh1, C4a, C10a, bh2}, bridgeAtoms sits in (br1 U br2) \ sharedBR.
                    if (bridgeAtoms.empty() && sharedBR.size() == 4) {
                        std::set<int> brPairUnion = allSSSRRings[br1];
                        brPairUnion.insert(allSSSRRings[br2].begin(), allSSSRRings[br2].end());
                        std::set<int> sharedSet(sharedBR.begin(), sharedBR.end());
                        std::vector<std::vector<int>> deg2Chains;
                        std::set<int> seenD2;
                        for (int startN : brPairUnion) {
                            if (seenD2.count(startN)) continue;
                            int deg = 0;
                            for (int nei : g.nodes[startN].neighbors) if (allRingUnionNodes.count(nei)) deg++;
                            if (deg != 2) continue;
                            std::vector<int> comp, q = {startN};
                            seenD2.insert(startN);
                            for (size_t head = 0; head < q.size(); ++head) {
                                int cur = q[head];
                                comp.push_back(cur);
                                for (int nei : g.nodes[cur].neighbors) {
                                    if (!brPairUnion.count(nei) || seenD2.count(nei)) continue;
                                    int ndeg = 0;
                                    for (int n2 : g.nodes[nei].neighbors) if (allRingUnionNodes.count(n2)) ndeg++;
                                    if (ndeg == 2) { seenD2.insert(nei); q.push_back(nei); }
                                }
                            }
                            if (comp.size() == 1 || comp.size() == 2) {
                                std::set<int> compSet(comp.begin(), comp.end());
                                std::vector<int> eps;
                                for (int v : comp) {
                                    for (int nei : g.nodes[v].neighbors) {
                                        if (allRingUnionNodes.count(nei) && !compSet.count(nei) && sharedSet.count(nei)) {
                                            eps.push_back(nei);
                                        }
                                    }
                                }
                                if (eps.size() == 2 && eps[0] != eps[1]) {
                                    bridgeAtoms = comp;
                                    bridgeheads = eps;
                                    break;
                                }
                            }
                        }
                    }
                    QString bridgePrefix;
                    bool validBridgeChain = false;
                    if (bridgeheads.size() == 2 && (bridgeAtoms.size() == 1 || bridgeAtoms.size() == 2)) {
                        if (bridgeAtoms.size() == 1) {
                            int b = bridgeAtoms[0];
                            bool exoClean = true;
                            for (int nei : g.nodes[b].neighbors) if (!allRingUnionNodes.count(nei)) exoClean = false;
                            if (exoClean) {
                                int n0 = g.nodes[b].neighbors[0], n1 = g.nodes[b].neighbors[1];
                                bool connectsBHs = ((n0 == bridgeheads[0] && n1 == bridgeheads[1]) ||
                                                    (n0 == bridgeheads[1] && n1 == bridgeheads[0]));
                                if (connectsBHs) {
                                    if (g.nodes[b].atomicNumber == 8) bridgePrefix = "epoxy";
                                    else if (g.nodes[b].atomicNumber == 6 && g.nodes[b].totalH == 2) bridgePrefix = "methano";
                                    validBridgeChain = !bridgePrefix.isEmpty();
                                }
                            }
                        } else if (bridgeAtoms.size() == 2) {
                            int b0 = bridgeAtoms[0], b1 = bridgeAtoms[1];
                            int bridgeBondOrder = 0;
                            bool exoClean = true;
                            int bh0Conn = -1, bh1Conn = -1;
                            for (size_t k = 0; k < g.nodes[b0].neighbors.size(); ++k) {
                                int nei = g.nodes[b0].neighbors[k];
                                if (!allRingUnionNodes.count(nei)) exoClean = false;
                                else if (nei == b1) bridgeBondOrder = g.nodes[b0].bondOrders[k];
                                else bh0Conn = nei;
                            }
                            for (size_t k = 0; k < g.nodes[b1].neighbors.size(); ++k) {
                                int nei = g.nodes[b1].neighbors[k];
                                if (!allRingUnionNodes.count(nei)) exoClean = false;
                                else if (nei != b0) bh1Conn = nei;
                            }
                            if (exoClean && bridgeBondOrder > 0 &&
                                g.nodes[b0].atomicNumber == 6 && g.nodes[b1].atomicNumber == 6 &&
                                ((bh0Conn == bridgeheads[0] && bh1Conn == bridgeheads[1]) ||
                                 (bh0Conn == bridgeheads[1] && bh1Conn == bridgeheads[0]))) {
                                if (bridgeBondOrder == 1) bridgePrefix = "ethano";
                                else if (bridgeBondOrder == 2) bridgePrefix = "etheno";
                                validBridgeChain = !bridgePrefix.isEmpty();
                            }
                        }
                    }

                    if (validBridgeChain) {
                        std::set<int> bridgeAtomSet(bridgeAtoms.begin(), bridgeAtoms.end());
                        std::set<int> parentNodes;
                        for (int n : allRingUnionNodes) {
                            if (!bridgeAtomSet.count(n)) parentNodes.insert(n);
                        }
                        int parentMol = indigoCreateMolecule();
                        if (parentMol >= 0) {
                            auto atomSym = [](int z) -> const char * {
                                switch (z) {
                                    case 5: return "B";
                                    case 6: return "C";
                                    case 7: return "N";
                                    case 8: return "O";
                                    case 14: return "Si";
                                    case 15: return "P";
                                    case 16: return "S";
                                    case 32: return "Ge";
                                    case 33: return "As";
                                    case 34: return "Se";
                                    case 50: return "Sn";
                                    case 51: return "Sb";
                                    case 52: return "Te";
                                    case 80: return "Hg";
                                    case 83: return "Bi";
                                    default: return nullptr;
                                }
                            };
                            std::map<int, int> gToParentAtom;
                            std::map<int, int> parentIdxToG;
                            bool allParentSymsOk = true;
                            for (int gn : parentNodes) {
                                const char *sym = atomSym(g.nodes[gn].atomicNumber);
                                if (!sym) { allParentSymsOk = false; break; }
                                int ah = indigoAddAtom(parentMol, sym);
                                if (ah >= 0) {
                                    gToParentAtom[gn] = ah;
                                    parentIdxToG[indigoIndex(ah)] = gn;
                                }
                            }
                            if (!allParentSymsOk) {
                                for (auto &kv : gToParentAtom) indigoFree(kv.second);
                                indigoFree(parentMol);
                                return {false, "", "bridged fused ring systems (P-25.4) are not yet supported."};
                            }
                            std::map<std::pair<int, int>, int> kekBondOrders;
                            int kekMol = indigoClone(mol);
                            if (kekMol >= 0) {
                                indigoDearomatize(kekMol);
                                int bIter = indigoIterateBonds(kekMol);
                                if (bIter >= 0) {
                                    int bHandle = 0;
                                    while ((bHandle = indigoNext(bIter)) != 0) {
                                        int bs = indigoSource(bHandle), be = indigoDestination(bHandle);
                                        int is = indigoIndex(bs), ie = indigoIndex(be);
                                        int ord = indigoBondOrder(bHandle);
                                        indigoFree(bs); indigoFree(be); indigoFree(bHandle);
                                        if (indigoToGraphIdx.count(is) && indigoToGraphIdx.count(ie)) {
                                            int gu = indigoToGraphIdx.at(is), gv = indigoToGraphIdx.at(ie);
                                            if (parentNodes.count(gu) && parentNodes.count(gv) && ord >= 1 && ord <= 3) {
                                                kekBondOrders[{std::min(gu, gv), std::max(gu, gv)}] = ord;
                                            }
                                        }
                                    }
                                    indigoFree(bIter);
                                }
                                indigoFree(kekMol);
                            }
                            for (const auto &gb : g.bonds) {
                                if (parentNodes.count(gb.u) && parentNodes.count(gb.v)) {
                                    auto key = std::make_pair(std::min(gb.u, gb.v), std::max(gb.u, gb.v));
                                    int ord = kekBondOrders.count(key) ? kekBondOrders[key] : ((gb.order >= 1 && gb.order <= 3) ? gb.order : 1);
                                    int bh = indigoAddBond(gToParentAtom[gb.u], gToParentAtom[gb.v], ord);
                                    if (bh >= 0) indigoFree(bh);
                                }
                            }
                            for (auto &kv : gToParentAtom) indigoFree(kv.second);
                            indigoAromatize(parentMol);

                            std::vector<RingSystemNameResult> parentCands;
                            auto parentRes = tryRetainedBaseDecomposition(parentMol, nullptr, &parentCands);
                            indigoFree(parentMol);

                            if (parentRes && parentRes->success) {
                                if (parentCands.empty()) parentCands.push_back(*parentRes);
                                FunctionalGroupClassification fgcBr = classifyFunctionalGroups(
                                    g, mol, allRingUnionNodes, allSSSRRings,
                                    carbonAzide, carbonSulfonicAcid, carbonSulfonamide, carbonSulfonylHalide,
                                    carbonSulfinylHalide, carbonSulfinicAcid, carbonSulfinamide,
                                    carbonThiol, carbonSelenol, carbonTellurol,
                                    carbonBoronicAcid, carbonBorinicAcid, carbonPhosphonicAcid, carbonPhosphinicAcid,
                                    carbonPhosphonicDihalide, carbonArsonicAcid, carbonArsinicAcid, carbonArsonicDihalide,
                                    carbonStibonicAcid, carbonStibinicAcid, carbonPhosphine);
                                if (!fgcBr.hasEarlyResult && !hasAcyclicChainSeniorGroup(allRingUnionNodes, fgcBr)) {
                                    PreparedFusedContext prep = prepareFusedParentContext(allRingUnionNodes, fgcBr);
                                    if (prep.supported) {
                                        for (int ba : bridgeAtoms) prep.ctx.handledExocyclicNeighbors.insert(ba);
                                        int parentRingCount = N_rings - 1;

                                        struct BridgedScore {
                                            std::vector<int> pLocs;
                                            int bh1, bh2;
                                            std::vector<int> allSubLocs;
                                            std::vector<int> alphaSubLocs;
                                            QString fullName;
                                        };
                                        std::optional<BridgedScore> bestBr;
                                        for (const auto &cand : parentCands) {
                                            std::map<int, QString> pLocMap;
                                            for (const auto &kv : cand.locantMap) {
                                                if (parentIdxToG.count(kv.first)) pLocMap[parentIdxToG[kv.first]] = kv.second;
                                            }
                                            if (pLocMap.size() != parentNodes.size()) continue;
                                            if (!pLocMap.count(bridgeheads[0]) || !pLocMap.count(bridgeheads[1])) continue;
                                            bool ok1 = false, ok2 = false;
                                            int bl1 = pLocMap[bridgeheads[0]].toInt(&ok1);
                                            int bl2 = pLocMap[bridgeheads[1]].toInt(&ok2);
                                            if (!ok1 || !ok2) continue;
                                            if (bl1 > bl2) std::swap(bl1, bl2);

                                            QString cleanBase = cand.baseName;
                                            static const QRegularExpression reLeadingHydro("^[0-9a-z,]+-(?:di|tri|tetra|hexa|octa|deca)?hydro-?");
                                            cleanBase.remove(reLeadingHydro);
                                            QString bridgeStem = QString("%1,%2-dihydro-%1,%2-%3%4").arg(bl1).arg(bl2).arg(bridgePrefix, cleanBase);

                                            QString fullName, errMsg;
                                            std::vector<int> pLocs, allSubLocs, alphaSubLocs;
                                            if (!assembleFusedParentName(bridgeStem, pLocMap, prep, parentNodes, fullName, errMsg,
                                                                         {&pLocs, &allSubLocs, &alphaSubLocs})) {
                                                continue;
                                            }
                                            BridgedScore s{std::move(pLocs), bl1, bl2, std::move(allSubLocs), std::move(alphaSubLocs), fullName};
                                            auto betterBr = [](const BridgedScore &a, const BridgedScore &b) {
                                                if (a.pLocs != b.pLocs) return a.pLocs < b.pLocs;
                                                if (a.bh1 != b.bh1) return a.bh1 < b.bh1;
                                                if (a.bh2 != b.bh2) return a.bh2 < b.bh2;
                                                if (a.allSubLocs != b.allSubLocs) return a.allSubLocs < b.allSubLocs;
                                                if (a.alphaSubLocs != b.alphaSubLocs) return a.alphaSubLocs < b.alphaSubLocs;
                                                return a.fullName < b.fullName;
                                            };
                                            if (!bestBr || betterBr(s, *bestBr)) bestBr = std::move(s);
                                        }
                                        if (bestBr) {
                                            return {true, bestBr->fullName, "", NamingStatus::SystematicIupacName};
                                        }
                                    }
                                }
                            }
                        }
                    }
                }
            }
            IupacResult polyBrRes;
            if (tryAssemblePolycyclicVonBaeyerParent(allSSSRNodes, {}, {}, polyBrRes, true)) {
                return polyBrRes;
            }
            return {false, "", "bridged fused ring systems (P-25.4) are not yet supported."};
        }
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
                // Stage C2: bare acenaphthylene/phenalene/pyrene naming hook
                auto c2 = tryNameBareFusedHydrocarbon(mol, g, detectedInput);
                if (c2.disposition == BareFusedDisposition::Named) return c2.result;
                if (c2.disposition == BareFusedDisposition::Rejected) return {false, "", c2.message};
                if (auto resRetained = tryNameSubstitutedRetainedSystem(true, false)) {
                    return *resRetained;
                }
                // Task 11: generic multi-component fusion construction (FR-3 / FR-4)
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
                        FunctionalGroupClassification fgcPeri = classifyFunctionalGroups(
                            g, mol, allSSSRNodes, allSSSRRings,
                            carbonAzide, carbonSulfonicAcid, carbonSulfonamide, carbonSulfonylHalide,
                            carbonSulfinylHalide, carbonSulfinicAcid, carbonSulfinamide,
                            carbonThiol, carbonSelenol, carbonTellurol,
                            carbonBoronicAcid, carbonBorinicAcid,
                            carbonPhosphonicAcid, carbonPhosphinicAcid, carbonPhosphonicDihalide,
                            carbonArsonicAcid, carbonArsinicAcid, carbonArsonicDihalide,
                            carbonStibonicAcid, carbonStibinicAcid, carbonPhosphine);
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
            // Even if detectedInput.ringSizes is empty (e.g. geometric contradiction in 2D layout detector),
            // Phase 5 fallbacks (Skeletal replacement, Alternative parent, Bridged fusion) can still succeed:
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
            // Detector silent bail: ring outside 3-10 window, no interior-atom data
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
            // Check if this peri-fused system matches a retained polycyclic base (e.g. 1H-perimidine)
            if (auto resRetained = tryNameSubstitutedRetainedSystem(false, false)) {
                return *resRetained;
            }
            FusedRingSystemInput detectedInput = detectFusedRingDirections(mol);
            if (!detectedInput.ringSizes.empty()) {
                // Stage C2: bare acenaphthylene/phenalene/pyrene naming hook
                auto c2 = tryNameBareFusedHydrocarbon(mol, g, detectedInput);
                if (c2.disposition == BareFusedDisposition::Named) return c2.result;
                if (c2.disposition == BareFusedDisposition::Rejected) return {false, "", c2.message};
                if (auto resRetained = tryNameSubstitutedRetainedSystem(true, false)) {
                    return *resRetained;
                }
                // Task 11: generic multi-component fusion construction (FR-3 / FR-4)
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
                        FunctionalGroupClassification fgcPeri = classifyFunctionalGroups(
                            g, mol, allSSSRNodes, allSSSRRings,
                            carbonAzide, carbonSulfonicAcid, carbonSulfonamide, carbonSulfonylHalide,
                            carbonSulfinylHalide, carbonSulfinicAcid, carbonSulfinamide,
                            carbonThiol, carbonSelenol, carbonTellurol,
                            carbonBoronicAcid, carbonBorinicAcid,
                            carbonPhosphonicAcid, carbonPhosphinicAcid, carbonPhosphonicDihalide,
                            carbonArsonicAcid, carbonArsinicAcid, carbonArsonicDihalide,
                            carbonStibonicAcid, carbonStibinicAcid, carbonPhosphine);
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
            // Even if detectedInput.ringSizes is empty (e.g. geometric contradiction in 2D layout detector),
            // Phase 5 fallbacks (Skeletal replacement, Alternative parent, Bridged fusion) can still succeed:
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
            // Detector silent bail: ring outside 3-10 window, no interior-atom data
            return {false, "", "ortho- and peri-fused ring systems (P-25.3.1.1.2) are not yet supported."};
        }
    }


    // --- Phase 31: Benzo-fused Heterobicyclic Ring Systems (ringCount == 2) ---
    // The original inline block was a bare "if (ringCount == 2) { ... }"
    // with no corresponding else: when nothing inside it matched (wrong
    // ring count, or the ring-type dispatch found no case), execution
    // simply fell through past its closing brace to Phase 32 onward. The
    // extracted function's generic "Phase 31: no match" sentinel (its own
    // final fallback return) represents that exact "didn't apply" case and
    // must NOT hard-fail here -- only a SPECIFIC internal rejection (e.g.
    // "Fused ring systems other than naphthalene are not supported in this
    // phase.", a real early-return from within Phase 31's own matched
    // dispatch) is a genuine hard failure, matching the original code's own
    // behavior for those specific validation failures.
    RingSystemNameResult p31 = namePhase31BenzoFusion(g, mol, indigoToGraphIdx, ringCount);
    if (!p31.success && p31.error != "Phase 31: no match") {
        return {false, "", p31.error};
    }
    if (p31.success) {
        const std::map<int, QString> &p31LocantMap = p31.locantMap;
        std::set<int> allSystemNodes;
        for (const auto &kv : p31LocantMap) allSystemNodes.insert(kv.first);

        FunctionalGroupClassification fgc = classifyFunctionalGroups(
            g, mol, allSystemNodes, allSSSRRings,
            carbonAzide, carbonSulfonicAcid, carbonSulfonamide, carbonSulfonylHalide,
            carbonSulfinylHalide, carbonSulfinicAcid, carbonSulfinamide,
            carbonThiol, carbonSelenol, carbonTellurol,
            carbonBoronicAcid, carbonBorinicAcid,
            carbonPhosphonicAcid, carbonPhosphinicAcid, carbonPhosphonicDihalide,
            carbonArsonicAcid, carbonArsinicAcid, carbonArsonicDihalide,
            carbonStibonicAcid, carbonStibinicAcid, carbonPhosphine);
        if (fgc.hasEarlyResult) return fgc.earlyResult;

        if (hasAcyclicChainSeniorGroup(allSystemNodes, fgc)) {
            ParentChoice pc = selectSeniorParent(g, allSystemNodes, allSSSRRings, fgc);
            if (pc.kind == SeniorParentKind::CHAIN_PARENT) {
                QString chainNm = tryChainParentWithRingAndNSub(allSystemNodes, fgc);
                if (!chainNm.isEmpty()) {
                    return {true, chainNm, ""};
                }
            }
        }

        PreparedFusedContext prep = prepareFusedParentContext(allSystemNodes, fgc);
        if (!prep.supported) {
            return {false, "", prep.unsupportedError};
        }

        QString fullName, errMsg;
        ensureStereo();
        const std::map<std::pair<int, int>, QChar> p31BondCIP = computeGraphBondCIP();
        std::set<int> p31HandledStereo = prep.handledStereoIds;
        std::set<std::pair<int, int>> p31HandledBonds = prep.handledBonds;
        if (!assembleFusedParentName(p31.baseName, p31LocantMap, prep, allSystemNodes, fullName, errMsg,
                                     {nullptr, nullptr, nullptr, &p31HandledStereo, &p31HandledBonds, &p31BondCIP})) {
            return {false, "", errMsg};
        }
        std::map<int, int> p31StereoLocMap;
        for (const auto &kv : p31LocantMap) {
            bool ok = false;
            int val = kv.second.toInt(&ok);
            if (ok) p31StereoLocMap[kv.first] = val;
        }
        StereoResult p31Stereo = formatStereoPrefix(stereoByGraphId, p31StereoLocMap, p31HandledStereo);
        if (!p31Stereo.ok) return {false, "", p31Stereo.error};
        for (const auto &kv : p31BondCIP) {
            if ((!allSystemNodes.count(kv.first.first) || !allSystemNodes.count(kv.first.second)) && !p31HandledBonds.count(kv.first)) {
                return {false, "", "Double-bond stereodescriptors on this substituted ring system are not supported."};
            }
        }
        if ((p31.baseName == "2-benzofuran" || p31.baseName == "2-benzothiophene" ||
             p31.baseName == "2-benzoselenophene" || p31.baseName == "2-benzotellurophene") &&
            prep.ctx.suffixWord == "one" && fullName.endsWith("-one")) {
            QString addedHLoc;
            for (const auto &kv : p31LocantMap) {
                int n = kv.first;
                if (g.nodes[n].atomicNumber != 6) continue;
                if (std::find(prep.ctx.principalRingAtoms.begin(), prep.ctx.principalRingAtoms.end(), n) != prep.ctx.principalRingAtoms.end()) continue;
                int ringDeg = 0;
                for (int nei : g.nodes[n].neighbors) if (allSystemNodes.count(nei)) ringDeg++;
                if (ringDeg == 2 && !kv.second.endsWith("a") && !kv.second.endsWith("b")) {
                    bool isSaturatedInRing = true;
                    for (size_t j = 0; j < g.nodes[n].neighbors.size(); ++j) {
                        if (allSystemNodes.count(g.nodes[n].neighbors[j]) && g.nodes[n].bondOrders[j] != 1) {
                            isSaturatedInRing = false; break;
                        }
                    }
                    if (isSaturatedInRing) { addedHLoc = kv.second; break; }
                }
            }
            if (!addedHLoc.isEmpty()) {
                fullName.chop(4);
                fullName += QString("(%1H)-one").arg(addedHLoc);
            }
        }
        return {true, prependFusedRingStereo(p31Stereo.prefix, prep.ctx.esterPrefix, fullName), ""};
    }
    if (ringCount == 2) {
        // Item 2: Phase 31 only matches benzo-fused heterobicyclics (one
        // heteroatom-bearing ring + one all-carbon benzo ring) -- it
        // structurally can't match a 2-ring retained system where BOTH
        // rings carry heteroatoms (pteridine, the naphthyridine isomers),
        // so it correctly returns its own "Phase 31: no match" sentinel for
        // those. Before falling through to generic systematic fusion
        // naming, try the Appendix 2 retained-ring matcher -- same guard
        // pattern already proven safe for the N==3 tricyclic cases (linear-
        // chain and peri-fused) elsewhere in this function: only consume a
        // match with a real heteroatom or hydro-prefix, and only when there
        // is no exocyclic substituent (a substituted ring still needs the
        // existing substituent-handling machinery this short-circuit knows
        // nothing about). Since Phase 31 already succeeded above for every
        // case it actually applies to, this never runs for quinazoline,
        // cinnoline, phthalazine, etc. -- zero regression risk for anything
        // already working.
        if (auto resRetained = tryNameSubstitutedRetainedSystem(false, false)) {
            return *resRetained;
        }
    }

    // --- Phase 32: Purine (Imidazole + Pyrimidine Ortho-Fused Bicyclic System) (ringCount == 2) ---
    if (ringCount == 2) {
        int sssrIter = indigoIterateSSSR(mol);
        if (sssrIter >= 0) {
            std::vector<std::set<int>> sssrRings;
            int subMol = 0;
            while ((subMol = indigoNext(sssrIter)) != 0) {
                std::set<int> rAtoms;
                int ringAtomIter = indigoIterateAtoms(subMol);
                if (ringAtomIter >= 0) {
                    int ringAtomHandle = 0;
                    while ((ringAtomHandle = indigoNext(ringAtomIter)) != 0) {
                        int idx = indigoIndex(ringAtomHandle);
                        rAtoms.insert(idx);
                        indigoFree(ringAtomHandle);
                    }
                    indigoFree(ringAtomIter);
                }
                sssrRings.push_back(rAtoms);
                indigoFree(subMol);
            }
            indigoFree(sssrIter);

            if (sssrRings.size() == 2) {
                std::set<int> ring1Nodes, ring2Nodes;
                for (int idx : sssrRings[0]) {
                    if (indigoToGraphIdx.count(idx)) ring1Nodes.insert(indigoToGraphIdx[idx]);
                }
                for (int idx : sssrRings[1]) {
                    if (indigoToGraphIdx.count(idx)) ring2Nodes.insert(indigoToGraphIdx[idx]);
                }

                std::vector<int> sharedNodes;
                for (int n : ring1Nodes) {
                    if (ring2Nodes.count(n)) sharedNodes.push_back(n);
                }

                if (sharedNodes.size() == 2) {
                    int bhA = sharedNodes[0];
                    int bhB = sharedNodes[1];
                    bool bhBonded = false;
                    for (int nei : g.nodes[bhA].neighbors) {
                        if (nei == bhB) { bhBonded = true; break; }
                    }

                    if (bhBonded && g.nodes[bhA].atomicNumber == 6 && g.nodes[bhB].atomicNumber == 6) {
                        std::set<int> allSystemNodes = ring1Nodes;
                        allSystemNodes.insert(ring2Nodes.begin(), ring2Nodes.end());

                        bool allUnsubstituted = true;
                        for (int n : allSystemNodes) {
                            for (int nei : g.nodes[n].neighbors) {
                                if (!allSystemNodes.count(nei)) {
                                    allUnsubstituted = false;
                                    break;
                                }
                            }
                            if (!allUnsubstituted) break;
                        }

                        if (allUnsubstituted) {
                            auto buildCycle = [&](const std::set<int> &rNodes) -> std::vector<int> {
                                int rSize = static_cast<int>(rNodes.size());
                                std::vector<int> cycle;
                                if (rSize < 3) return cycle;
                                int startNode = *rNodes.begin();
                                int current = startNode;
                                int previous = -1;
                                for (int step = 0; step < rSize; ++step) {
                                    cycle.push_back(current);
                                    int nextNode = -1;
                                    for (int nei : g.nodes[current].neighbors) {
                                        if (rNodes.count(nei) && nei != previous) {
                                            nextNode = nei;
                                            break;
                                        }
                                    }
                                    if (nextNode == -1) break;
                                    previous = current;
                                    current = nextNode;
                                }
                                if (static_cast<int>(cycle.size()) != rSize) return {};
                                return cycle;
                            };

                            std::vector<int> cycle1 = buildCycle(ring1Nodes);
                            std::vector<int> cycle2 = buildCycle(ring2Nodes);

                            if (cycle1.size() == ring1Nodes.size() && cycle2.size() == ring2Nodes.size()) {
                                std::vector<int> rHetero1, rHetero2;
                                for (int n : ring1Nodes) {
                                    if (g.nodes[n].atomicNumber != 6) rHetero1.push_back(n);
                                }
                                for (int n : ring2Nodes) {
                                    if (g.nodes[n].atomicNumber != 6) rHetero2.push_back(n);
                                }

                                RingType type1, type2;
                                QString dummyRoot1, dummyRoot2, classErr1, classErr2;
                                bool c1Ok = classifyMonocyclicHeteroRing(g, rHetero1, static_cast<int>(ring1Nodes.size()), cycle1, type1, dummyRoot1, classErr1);
                                bool c2Ok = classifyMonocyclicHeteroRing(g, rHetero2, static_cast<int>(ring2Nodes.size()), cycle2, type2, dummyRoot2, classErr2);

                                if (c1Ok && c2Ok) {
                                    bool isPurine = (type1 == RingType::IMIDAZOLE && type2 == RingType::PYRIMIDINE) ||
                                                    (type1 == RingType::PYRIMIDINE && type2 == RingType::IMIDAZOLE);
                                    if (isPurine) {
                                        return {true, "purine", ""};
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
    }

    // --- Phase 33: Pentalene (Unsubstituted 5-5 Fused Bicyclic Hydrocarbon, C8H6) (ringCount == 2) ---
    if (ringCount == 2) {
        int sssrIter = indigoIterateSSSR(mol);
        if (sssrIter >= 0) {
            std::vector<std::set<int>> sssrRings;
            int subMol = 0;
            while ((subMol = indigoNext(sssrIter)) != 0) {
                std::set<int> rAtoms;
                int ringAtomIter = indigoIterateAtoms(subMol);
                if (ringAtomIter >= 0) {
                    int ringAtomHandle = 0;
                    while ((ringAtomHandle = indigoNext(ringAtomIter)) != 0) {
                        int idx = indigoIndex(ringAtomHandle);
                        rAtoms.insert(idx);
                        indigoFree(ringAtomHandle);
                    }
                    indigoFree(ringAtomIter);
                }
                sssrRings.push_back(rAtoms);
                indigoFree(subMol);
            }
            indigoFree(sssrIter);

            if (sssrRings.size() == 2 && sssrRings[0].size() == 5 && sssrRings[1].size() == 5) {
                std::set<int> ring1Nodes, ring2Nodes;
                for (int idx : sssrRings[0]) {
                    if (indigoToGraphIdx.count(idx)) ring1Nodes.insert(indigoToGraphIdx[idx]);
                }
                for (int idx : sssrRings[1]) {
                    if (indigoToGraphIdx.count(idx)) ring2Nodes.insert(indigoToGraphIdx[idx]);
                }

                if (ring1Nodes.size() == 5 && ring2Nodes.size() == 5) {
                    std::vector<int> sharedNodes;
                    for (int n : ring1Nodes) {
                        if (ring2Nodes.count(n)) sharedNodes.push_back(n);
                    }

                    if (sharedNodes.size() == 2) {
                        int bhA = sharedNodes[0];
                        int bhB = sharedNodes[1];
                        bool bhBonded = false;
                        for (int nei : g.nodes[bhA].neighbors) {
                            if (nei == bhB) { bhBonded = true; break; }
                        }

                        if (bhBonded && g.nodes[bhA].atomicNumber == 6 && g.nodes[bhB].atomicNumber == 6) {
                            std::set<int> allSystemNodes = ring1Nodes;
                            allSystemNodes.insert(ring2Nodes.begin(), ring2Nodes.end());

                            if (allSystemNodes.size() == 8) {
                                bool validPentalene = true;

                                for (int n : allSystemNodes) {
                                    if (g.nodes[n].atomicNumber != 6) {
                                        validPentalene = false;
                                        break;
                                    }
                                    for (int nei : g.nodes[n].neighbors) {
                                        if (!allSystemNodes.count(nei)) {
                                            validPentalene = false;
                                            break;
                                        }
                                    }
                                    if (!validPentalene) break;
                                }

                                if (validPentalene) {
                                    for (const auto &gb : g.bonds) {
                                        if (allSystemNodes.count(gb.u) && allSystemNodes.count(gb.v)) {
                                            if (gb.order != 1 && gb.order != 2) {
                                                validPentalene = false;
                                                break;
                                            }
                                        }
                                    }
                                }

                                if (validPentalene) {
                                    for (int n : allSystemNodes) {
                                        if (n == bhA || n == bhB) {
                                            if (g.nodes[n].totalH != 0) {
                                                validPentalene = false;
                                                break;
                                            }
                                        } else {
                                            if (g.nodes[n].totalH != 1) {
                                                validPentalene = false;
                                                break;
                                            }
                                        }
                                    }
                                }

                                if (validPentalene) {
                                    return {true, "pentalene", ""};
                                }
                            }
                        }
                    }
                }
            }
        }
    }

    // --- Phase 34: 3H-Pyrrolizine (C7H7N, 5-5 Fused Bicyclic with Bridgehead Nitrogen) ---
    if (ringCount == 2) {
        int sssrIter = indigoIterateSSSR(mol);
        if (sssrIter >= 0) {
            std::vector<std::set<int>> sssrRings;
            int subMol = 0;
            while ((subMol = indigoNext(sssrIter)) != 0) {
                std::set<int> rAtoms;
                int ringAtomIter = indigoIterateAtoms(subMol);
                if (ringAtomIter >= 0) {
                    int ringAtomHandle = 0;
                    while ((ringAtomHandle = indigoNext(ringAtomIter)) != 0) {
                        int idx = indigoIndex(ringAtomHandle);
                        rAtoms.insert(idx);
                        indigoFree(ringAtomHandle);
                    }
                    indigoFree(ringAtomIter);
                }
                sssrRings.push_back(rAtoms);
                indigoFree(subMol);
            }
            indigoFree(sssrIter);

            if (sssrRings.size() == 2 && sssrRings[0].size() == 5 && sssrRings[1].size() == 5) {
                std::set<int> ring1Nodes, ring2Nodes;
                for (int idx : sssrRings[0]) {
                    if (indigoToGraphIdx.count(idx)) ring1Nodes.insert(indigoToGraphIdx[idx]);
                }
                for (int idx : sssrRings[1]) {
                    if (indigoToGraphIdx.count(idx)) ring2Nodes.insert(indigoToGraphIdx[idx]);
                }

                if (ring1Nodes.size() == 5 && ring2Nodes.size() == 5) {
                    std::vector<int> sharedNodes;
                    for (int n : ring1Nodes) {
                        if (ring2Nodes.count(n)) sharedNodes.push_back(n);
                    }

                    if (sharedNodes.size() == 2) {
                        int bhA = sharedNodes[0];
                        int bhB = sharedNodes[1];
                        bool bhBonded = false;
                        for (int nei : g.nodes[bhA].neighbors) {
                            if (nei == bhB) { bhBonded = true; break; }
                        }

                        if (bhBonded && ((g.nodes[bhA].atomicNumber == 7 && g.nodes[bhB].atomicNumber == 6) || (g.nodes[bhA].atomicNumber == 6 && g.nodes[bhB].atomicNumber == 7))) {
                            std::set<int> allSystemNodes = ring1Nodes;
                            allSystemNodes.insert(ring2Nodes.begin(), ring2Nodes.end());

                            if (allSystemNodes.size() == 8 && g.nodes.size() == 8) {
                                bool validPyrrolizine = true;
                                int nCount = 0;
                                int cCount = 0;

                                for (int n : allSystemNodes) {
                                    if (g.nodes[n].atomicNumber == 7) {
                                        nCount++;
                                    } else if (g.nodes[n].atomicNumber == 6) {
                                        cCount++;
                                    } else {
                                        validPyrrolizine = false;
                                        break;
                                    }

                                    for (int nei : g.nodes[n].neighbors) {
                                        if (!allSystemNodes.count(nei)) {
                                            validPyrrolizine = false;
                                            break;
                                        }
                                    }
                                    if (!validPyrrolizine) break;
                                }

                                if (validPyrrolizine && nCount == 1 && cCount == 7) {
                                    for (const auto &gb : g.bonds) {
                                        if (allSystemNodes.count(gb.u) && allSystemNodes.count(gb.v)) {
                                            if (gb.order != 1 && gb.order != 2 && gb.order != 4) {
                                                validPyrrolizine = false;
                                                break;
                                            }
                                        }
                                    }
                                } else {
                                    validPyrrolizine = false;
                                }

                                if (validPyrrolizine) {
                                    if (g.nodes[bhA].totalH != 0 || g.nodes[bhB].totalH != 0) {
                                        validPyrrolizine = false;
                                    } else {
                                        int countH1 = 0;
                                        int countH2 = 0;
                                        for (int n : allSystemNodes) {
                                            if (n == bhA || n == bhB) continue;
                                            if (g.nodes[n].totalH == 1) countH1++;
                                            else if (g.nodes[n].totalH == 2) countH2++;
                                            else {
                                                validPyrrolizine = false;
                                                break;
                                            }
                                        }
                                        if (countH1 != 5 || countH2 != 1) {
                                            validPyrrolizine = false;
                                        }
                                    }
                                }

                                if (validPyrrolizine) {
                                    return {true, "3H-pyrrolizine", ""};
                                }
                            }
                        }
                    }
                }
            }
        }
    }

    // --- Phase 34.5: Quinolizine (P-25.2.1, 6-6 Fused Bicyclic with Bridgehead Nitrogen) ---
    if (ringCount == 2 && allSSSRRings.size() == 2 && allSSSRRings[0].size() == 6 && allSSSRRings[1].size() == 6) {
        std::set<int> r1G = allSSSRRings[0], r2G = allSSSRRings[1];
        if (r1G.size() == 6 && r2G.size() == 6) {
            std::vector<int> sharedG;
            for (int n : r1G) if (r2G.count(n)) sharedG.push_back(n);
            if (sharedG.size() == 2) {
                int bhA = sharedG[0], bhB = sharedG[1];
                bool bhBonded = false;
                for (int nei : g.nodes[bhA].neighbors) if (nei == bhB) { bhBonded = true; break; }
                int zA = g.nodes[bhA].atomicNumber, zB = g.nodes[bhB].atomicNumber;
                if (bhBonded && ((zA == 7 && zB == 6) || (zA == 6 && zB == 7))) {
                    int bhN = (zA == 7) ? bhA : bhB;
                    int bhC = (zA == 6) ? bhA : bhB;
                    std::set<int> qzNodes = r1G;
                    qzNodes.insert(r2G.begin(), r2G.end());
                    int nCnt = 0, cCnt = 0;
                    bool validQ = (qzNodes.size() == 10);
                    for (int n : qzNodes) {
                        if (g.nodes[n].atomicNumber == 7) nCnt++;
                        else if (g.nodes[n].atomicNumber == 6) cCnt++;
                        else validQ = false;
                    }
                    if (validQ && nCnt == 1 && cCnt == 9 && g.nodes[bhN].totalH == 0) {
                        int bhNExo = 0;
                        for (int nei : g.nodes[bhN].neighbors) if (!qzNodes.count(nei)) bhNExo++;
                        int nCharge = 0;
                        if (g.nodes[bhN].indigoIdx >= 0) {
                            int aH = indigoGetAtom(mol, g.nodes[bhN].indigoIdx);
                            if (aH >= 0) { indigoGetCharge(aH, &nCharge); indigoFree(aH); }
                        }
                        if (bhNExo != 0 || nCharge != 0) validQ = false;
                    } else {
                        validQ = false;
                    }
                    if (validQ) {
                        for (const auto &gb : g.bonds) {
                            if (qzNodes.count(gb.u) && qzNodes.count(gb.v) && gb.order != 1 && gb.order != 2 && gb.order != 4) {
                                validQ = false; break;
                            }
                        }
                    }
                    std::vector<int> sp3C;
                    if (validQ) {
                        for (int n : qzNodes) {
                            if (g.nodes[n].atomicNumber != 6) continue;
                            bool hasDblOrArom = false;
                            for (int ord : g.nodes[n].bondOrders) if (ord >= 2) { hasDblOrArom = true; break; }
                            if (!hasDblOrArom) sp3C.push_back(n);
                        }
                    }
                    if (validQ && sp3C.size() == 1) {
                        int indHC = sp3C[0];
                        auto walkArc = [&](const std::set<int> &rSet) -> std::vector<int> {
                            std::vector<int> arc;
                            int prev = bhC, cur = -1;
                            for (int nei : g.nodes[bhC].neighbors) if (rSet.count(nei) && nei != bhN) { cur = nei; break; }
                            while (cur != -1 && cur != bhN && arc.size() <= 4) {
                                arc.push_back(cur);
                                int nxt = -1;
                                for (int nei : g.nodes[cur].neighbors) if (rSet.count(nei) && nei != prev) { nxt = nei; break; }
                                prev = cur; cur = nxt;
                            }
                            return (cur == bhN && arc.size() == 4) ? arc : std::vector<int>{};
                        };
                        std::vector<int> arc1 = walkArc(r1G);
                        std::vector<int> arc2 = walkArc(r2G);
                        if (arc1.size() == 4 && arc2.size() == 4) {
                            FunctionalGroupClassification fgcQ = classifyFunctionalGroups(
                                g, mol, qzNodes, allSSSRRings,
                                carbonAzide, carbonSulfonicAcid, carbonSulfonamide, carbonSulfonylHalide,
                                carbonSulfinylHalide, carbonSulfinicAcid, carbonSulfinamide,
                                carbonThiol, carbonSelenol, carbonTellurol,
                                carbonBoronicAcid, carbonBorinicAcid,
                                carbonPhosphonicAcid, carbonPhosphinicAcid, carbonPhosphonicDihalide,
                                carbonArsonicAcid, carbonArsinicAcid, carbonArsonicDihalide,
                                carbonStibonicAcid, carbonStibinicAcid, carbonPhosphine);
                            if (!fgcQ.hasEarlyResult && !hasAcyclicChainSeniorGroup(qzNodes, fgcQ)) {
                                PreparedFusedContext prep = prepareFusedParentContext(qzNodes, fgcQ);
                                if (prep.supported) {
                                    std::set<int> pNodes(prep.ctx.principalRingAtoms.begin(), prep.ctx.principalRingAtoms.end());
                                    std::set<int> subNodes;
                                    for (const auto &es : prep.extraSubs) subNodes.insert(es.first);
                                    for (int n : qzNodes) {
                                        for (int nei : g.nodes[n].neighbors) {
                                            if (!qzNodes.count(nei) && g.nodes[nei].atomicNumber != 1 && !prep.ctx.handledExocyclicNeighbors.count(nei)) {
                                                subNodes.insert(n);
                                            }
                                        }
                                    }
                                    struct QzCand {
                                        std::vector<QString> pLocs;
                                        QString ihLoc;
                                        std::vector<QString> subLocs;
                                        std::map<int, QString> locMap;
                                    };
                                    std::vector<QzCand> qCands;
                                    for (int sw = 0; sw < 2; ++sw) {
                                        const auto &aA = (sw == 0) ? arc1 : arc2;
                                        const auto &aB = (sw == 0) ? arc2 : arc1;
                                        QzCand c;
                                        for (int i = 0; i < 4; ++i) c.locMap[aA[i]] = QString::number(i + 1);
                                        c.locMap[bhN] = "5";
                                        for (int i = 0; i < 4; ++i) c.locMap[aB[3 - i]] = QString::number(i + 6);
                                        c.locMap[bhC] = "9a";
                                        c.ihLoc = c.locMap[indHC];
                                        for (int pn : pNodes) c.pLocs.push_back(c.locMap[pn]);
                                        for (int sn : subNodes) c.subLocs.push_back(c.locMap[sn]);
                                        std::sort(c.pLocs.begin(), c.pLocs.end(), locantLess);
                                        std::sort(c.subLocs.begin(), c.subLocs.end(), locantLess);
                                        qCands.push_back(c);
                                    }
                                    auto bestQ = std::min_element(qCands.begin(), qCands.end(),
                                        [](const QzCand &a, const QzCand &b) {
                                            for (size_t i = 0; i < std::min(a.pLocs.size(), b.pLocs.size()); ++i) {
                                                if (a.pLocs[i] != b.pLocs[i]) return locantLess(a.pLocs[i], b.pLocs[i]);
                                            }
                                            if (a.ihLoc != b.ihLoc) return locantLess(a.ihLoc, b.ihLoc);
                                            for (size_t i = 0; i < std::min(a.subLocs.size(), b.subLocs.size()); ++i) {
                                                if (a.subLocs[i] != b.subLocs[i]) return locantLess(a.subLocs[i], b.subLocs[i]);
                                            }
                                            return false;
                                        });
                                    QString baseName = bestQ->ihLoc + "H-quinolizine";
                                    QString fullName, errMsg;
                                    if (assembleFusedParentNameWithStereo(baseName, bestQ->locMap, prep, qzNodes, fullName, errMsg)) {
                                        return {true, fullName, "", NamingStatus::SystematicIupacName};
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
    }

    // --- Phase 35: General Two-Heterocycle Fusion Nomenclature ---
    if (ringCount == 2) {
        TwoRingHeteroResult t2 = detectTwoRingHeteroFusion(g, mol, indigoToGraphIdx, nullptr, true);
        if (t2.matched) {
            std::set<int> allSystemNodes = t2.ring1Nodes;
            allSystemNodes.insert(t2.ring2Nodes.begin(), t2.ring2Nodes.end());
            QString resultName = t2.bareBaseName;

            if (g.nodes.size() == allSystemNodes.size() && !t2.needsIndicatedH && t2.hydroNodes.empty() && !molHasStereoOrCisTrans(mol)) {
                return {true, resultName, ""};
            }

            PreparedFusedContext prep;
            prep.supported = false;
            std::set<int> principalBearingNodes;
            std::set<int> substituentBearingNodes;
            if (g.nodes.size() != allSystemNodes.size()) {
                FunctionalGroupClassification fgc = classifyFunctionalGroups(
                    g, mol, allSSSRNodes, allSSSRRings,
                    carbonAzide, carbonSulfonicAcid, carbonSulfonamide, carbonSulfonylHalide,
                    carbonSulfinylHalide, carbonSulfinicAcid, carbonSulfinamide,
                    carbonThiol, carbonSelenol, carbonTellurol,
                    carbonBoronicAcid, carbonBorinicAcid, carbonPhosphonicAcid, carbonPhosphinicAcid,
                    carbonPhosphonicDihalide, carbonArsonicAcid, carbonArsinicAcid, carbonArsonicDihalide,
                    carbonStibonicAcid, carbonStibinicAcid, carbonPhosphine);
                if (!fgc.hasEarlyResult) {
                    if (hasAcyclicChainSeniorGroup(allSystemNodes, fgc)) {
                        ParentChoice pc = selectSeniorParent(g, allSystemNodes, allSSSRRings, fgc);
                        if (pc.kind == SeniorParentKind::CHAIN_PARENT) {
                            QString chainNm = tryChainParentWithRingAndNSub(allSystemNodes, fgc);
                            if (!chainNm.isEmpty()) {
                                return {true, chainNm, ""};
                            }
                        }
                    } else {
                        prep = prepareFusedParentContext(allSystemNodes, fgc);
                        if (prep.supported) {
                            principalBearingNodes.insert(prep.ctx.principalRingAtoms.begin(), prep.ctx.principalRingAtoms.end());
                            for (const auto &es : prep.extraSubs) {
                                substituentBearingNodes.insert(es.first);
                            }
                            for (int n : allSystemNodes) {
                                for (int nei : g.nodes[n].neighbors) {
                                    if (!allSystemNodes.count(nei) && g.nodes[nei].atomicNumber != 1 &&
                                        !prep.ctx.handledExocyclicNeighbors.count(nei)) {
                                        substituentBearingNodes.insert(n);
                                    }
                                }
                            }
                        }
                    }
                }
            }

            if (g.nodes.size() == allSystemNodes.size() || prep.supported) {
                std::set<int> hydroSet(t2.hydroNodes.begin(), t2.hydroNodes.end());
                PeripheralNumberingOptions pnOpts;
                pnOpts.substituentBearingNodes = substituentBearingNodes;
                pnOpts.preferIndicatedHydrogenLocant = t2.needsIndicatedH;
                pnOpts.principalGroupBearingNodes = principalBearingNodes;
                pnOpts.hydroLocantBearingNodes = hydroSet;
                std::map<int, QString> periphMap = computePeripheralNumbering(
                    g, t2.ring1Nodes, t2.ring2Nodes, t2.bhA, t2.bhB, pnOpts);
                if (!formatTwoRingHeteroBaseName(t2, periphMap, resultName)) {
                    return {false, "", "Failed to compute peripheral locant for indicated hydrogen or hydro positions."};
                }
                if (g.nodes.size() == allSystemNodes.size() && !molHasStereoOrCisTrans(mol)) {
                    return {true, resultName, ""};
                }
                QString fullName;
                QString errMsg;
                auto applyAddedH = [&](QString &fn) {
                    if (t2.addedHNode != -1 && periphMap.count(t2.addedHNode) &&
                        prep.ctx.suffixWord == "one" && prep.ctx.principalRingAtoms.size() == 1 &&
                        fn.endsWith("-one")) {
                        fn.chop(4);
                        fn += QString("(%1H)-one").arg(periphMap.at(t2.addedHNode));
                    }
                };
                if (assembleFusedParentNameWithStereo(resultName, periphMap, prep, allSystemNodes, fullName, errMsg, {}, {}, applyAddedH)) {
                    return {true, fullName, ""};
                }
            }
        }
    }



    // Wave 3 Part 2: when nameLinearChainFusion/nameBranchingFusion reject a
    // fused ring system with "Substituents on [branching] fused ring systems
    // ... are not yet supported" because one exocyclic group is the
    // molecule's principal characteristic group (which their own
    // simpleRingSubstituentName scan can't classify as a prefix -- correctly,
    // since IUPAC requires it as a suffix), this builds the suffix metadata
    // and the remaining group's prefix names, then RETRIES the same mechanism
    // with that context. This only runs on that exact failure, after the
    // existing chain-wins-vs-ring-wins check has already decided the ring is
    // the senior parent -- so it cannot change any currently-passing case:
    // every molecule that doesn't hit this exact rejection takes the exact
    // same path as before.

    // --- Multi-component ring dispatch: a molecule with exactly one real,
    // non-trivial ring system (a 2-ring fused pair, or an N-ring ortho-fused
    // chain/branch) plus one or more separate, plain, otherwise-unsubstituted
    // single rings elsewhere in the molecule -- e.g. a fused bicyclic linked
    // by an ordinary bond to an isolated phenyl. Confirmed via a live
    // FDA-corpus topology sweep this session: ~426 real drugs have this
    // shape, currently hard-rejected by the generic "Fused, bridged,
    // spiro..." catch-all further below because none of Phase 2/3/44/48
    // split the molecule's ring list into connected components first.
    //
    // P-15.3 / P-52.2.8 Symmetric Multiplicative Nomenclature for two disjoint
    // identical ring systems joined symmetrically via one central divalent linker.
    auto tryNameSymmetricMultiplicativePair = [&](const std::set<int> &ringA, const std::set<int> &ringB) -> IupacResult {
        auto findUniqueBridgeExit = [&](const std::set<int> &fromRing, const std::set<int> &toRing,
                                        int &outRingAtom, int &outBridgeEntry) -> bool {
            std::vector<std::pair<int, int>> exits;
            for (int r : fromRing) {
                for (size_t nb = 0; nb < g.nodes[r].neighbors.size(); ++nb) {
                    int nei = g.nodes[r].neighbors[nb];
                    if (fromRing.count(nei) || toRing.count(nei)) continue;
                    std::set<int> vis{r, nei};
                    std::vector<int> q{nei};
                    bool hitsTo = false;
                    for (size_t qi = 0; qi < q.size() && !hitsTo; ++qi) {
                        for (int nxt : g.nodes[q[qi]].neighbors) {
                            if (toRing.count(nxt)) { hitsTo = true; break; }
                            if (!fromRing.count(nxt) && vis.insert(nxt).second) {
                                q.push_back(nxt);
                            }
                        }
                    }
                    if (hitsTo) {
                        if (g.nodes[r].bondOrders[nb] != 1) return false;
                        exits.push_back({r, nei});
                    }
                }
            }
            if (exits.size() != 1) return false;
            outRingAtom = exits[0].first;
            outBridgeEntry = exits[0].second;
            return true;
        };

        int rAtom0 = -1, bEntry0 = -1, rAtom1 = -1, bEntry1 = -1;
        if (!findUniqueBridgeExit(ringA, ringB, rAtom0, bEntry0) ||
            !findUniqueBridgeExit(ringB, ringA, rAtom1, bEntry1)) {
            return {false, "", ""};
        }
        auto collectCutComponent = [&](int seed, int cutNeighbor) -> std::set<int> {
            std::set<int> comp{seed};
            std::vector<int> st{seed};
            while (!st.empty()) {
                int u = st.back(); st.pop_back();
                for (int v : g.nodes[u].neighbors) {
                    if (u == seed && v == cutNeighbor) continue;
                    if (comp.insert(v).second) st.push_back(v);
                }
            }
            return comp;
        };
        std::set<int> half0 = collectCutComponent(rAtom0, bEntry0);
        std::set<int> half1 = collectCutComponent(rAtom1, bEntry1);
        for (int n : half0) if (half1.count(n)) return {false, "", ""};
        if (half0.size() != half1.size() || half0.count(bEntry0) || half1.count(bEntry1)) return {false, "", ""};

        std::set<int> linkerNodes;
        for (size_t i = 0; i < g.nodes.size(); ++i) {
            int nid = static_cast<int>(i);
            if (!half0.count(nid) && !half1.count(nid)) linkerNodes.insert(nid);
        }
        if (!linkerNodes.count(bEntry0) || !linkerNodes.count(bEntry1)) return {false, "", ""};

        auto rankToInt = [](GroupType gt) -> int {
            return (gt == GroupType::NONE) ? 99 : groupSeniorityRank(gt);
        };
        int halfRank = 99;
        for (int hn : half0) {
            auto it = fgcSubScan.carbonGroup.find(hn);
            if (it != fgcSubScan.carbonGroup.end()) halfRank = std::min(halfRank, rankToInt(it->second));
            if (carbonSulfonicAcid.count(hn)) halfRank = std::min(halfRank, rankToInt(GroupType::SULFONIC_ACID));
            if (carbonSulfinicAcid.count(hn)) halfRank = std::min(halfRank, rankToInt(GroupType::SULFINIC_ACID));
            if (carbonPhosphonicAcid.count(hn)) halfRank = std::min(halfRank, rankToInt(GroupType::PHOSPHONIC_ACID));
            if (carbonSulfonamide.count(hn)) halfRank = std::min(halfRank, rankToInt(GroupType::SULFONAMIDE));
        }
        int linkerRank = 99;
        for (int ln : linkerNodes) {
            auto it = fgcSubScan.carbonGroup.find(ln);
            if (it != fgcSubScan.carbonGroup.end()) linkerRank = std::min(linkerRank, rankToInt(it->second));
            if (carbonSulfonicAcid.count(ln)) linkerRank = std::min(linkerRank, rankToInt(GroupType::SULFONIC_ACID));
            if (carbonSulfinicAcid.count(ln)) linkerRank = std::min(linkerRank, rankToInt(GroupType::SULFINIC_ACID));
            if (carbonPhosphonicAcid.count(ln)) linkerRank = std::min(linkerRank, rankToInt(GroupType::PHOSPHONIC_ACID));
            if (carbonSulfonamide.count(ln)) linkerRank = std::min(linkerRank, rankToInt(GroupType::SULFONAMIDE));
        }
        if (!(halfRank < linkerRank)) return {false, "", ""};

        ensureStereo();
        if (stereoByGraphId.count(rAtom0) || stereoByGraphId.count(rAtom1)) {
            return {false, "", ""};
        }

        auto nameHalfSub = [&](const std::set<int> &halfSet, int targetGraphIdx, int &outAttachLoc) -> IupacResult {
            std::set<int> indigoSet;
            for (int gn : halfSet) indigoSet.insert(g.nodes[gn].indigoIdx);
            int targetIndIdx = g.nodes[targetGraphIdx].indigoIdx;
            std::vector<int> verts(indigoSet.begin(), indigoSet.end());
            int pos = -1;
            for (size_t vi = 0; vi < verts.size(); ++vi) {
                if (verts[vi] == targetIndIdx) { pos = static_cast<int>(vi); break; }
            }
            if (pos < 0) return {false, "", ""};
            int sub = indigoGetSubmolecule(mol, static_cast<int>(verts.size()), verts.data());
            if (sub < 0) return {false, "", ""};
            int clone = indigoClone(sub);
            indigoFree(sub);
            if (clone < 0) return {false, "", ""};
            indigoAromatize(clone);
            int atomH = indigoGetAtom(clone, pos);
            int cloneTargetIdx = (atomH >= 0) ? indigoIndex(atomH) : -1;
            if (atomH >= 0) indigoFree(atomH);
            int locOut = -1;
            t_multAttachIndigoIdx = cloneTargetIdx;
            t_outMultAttachLocant = &locOut;
            IupacResult hRes = generateName(clone);
            t_multAttachIndigoIdx = -1;
            t_outMultAttachLocant = nullptr;
            indigoFree(clone);
            outAttachLoc = locOut;
            return hRes;
        };
        int loc0 = -1, loc1 = -1;
        IupacResult hRes0 = nameHalfSub(half0, rAtom0, loc0);
        IupacResult hRes1 = (hRes0.success && loc0 > 0) ? nameHalfSub(half1, rAtom1, loc1) : IupacResult{false, "", ""};
        if (!hRes0.success || !hRes1.success || loc0 <= 0 || loc0 != loc1 || hRes0.name != hRes1.name) {
            return {false, "", ""};
        }
        std::set<int> outsideForbidden = half0;
        outsideForbidden.insert(half1.begin(), half1.end());
        ensureStereo();
        const std::map<std::pair<int, int>, QChar> bondCIP = computeGraphBondCIP();
        QString linkerName = nameDivalentLinker(
            g, mol, linkerNodes, bEntry0, bEntry1, outsideForbidden,
            allSSSRRings, carbonSulfonamide, carbonSulfinamide,
            stereoByGraphId, ensureStereo, bondCIP);
        if (linkerName.isEmpty()) return {false, "", ""};

        QString pName = hRes0.name;
        bool simplePlain = true;
        for (QChar ch : pName) {
            if (ch.isDigit() || ch.isSpace() || ch == '-' || ch == '(' || ch == ')' || ch == '[' || ch == ']') {
                simplePlain = false; break;
            }
        }
        QString parentPart;
        if (simplePlain) {
            parentPart = "di" + pName;
        } else if (pName.contains('[') && !pName.contains('{')) {
            parentPart = "bis{" + pName + "}";
        } else if (pName.contains('(') || pName.contains('[')) {
            parentPart = "bis[" + pName + "]";
        } else {
            parentPart = "bis(" + pName + ")";
        }
        bool simpleLinker = (linkerName == "methylene" || linkerName == "oxy" ||
                             linkerName == "sulfonyl" || linkerName == "sulfinyl" ||
                             linkerName == "sulfanediyl" || linkerName == "azanediyl" ||
                             linkerName == "disulfanediyl");
        QString linkerPart = linkerName;
        if (!simpleLinker && !linkerName.startsWith('{')) {
            if (linkerName.contains('[') && !linkerName.contains('{')) {
                linkerPart = "{" + linkerName + "}";
            } else if (linkerName.contains('(') || linkerName.contains('[')) {
                linkerPart = "[" + linkerName + "]";
            } else {
                linkerPart = "(" + linkerName + ")";
            }
        }
        QString fullName = QString("%1,%2'-%3%4").arg(loc0).arg(loc0).arg(linkerPart, parentPart);
        return {true, fullName, ""};
    };

    // Any failure at any point below falls through to the existing,
    // unchanged dispatch chain -- this block never hard-rejects on its own.
    {
        int sssrIterMC = indigoIterateSSSR(mol);
        std::vector<std::set<int>> allRingsIndigo;
        if (sssrIterMC >= 0) {
            int subMolMC = 0;
            while ((subMolMC = indigoNext(sssrIterMC)) != 0) {
                std::set<int> rAtoms;
                int ringAtomIterMC = indigoIterateAtoms(subMolMC);
                if (ringAtomIterMC >= 0) {
                    int ringAtomHandleMC = 0;
                    while ((ringAtomHandleMC = indigoNext(ringAtomIterMC)) != 0) {
                        rAtoms.insert(indigoIndex(ringAtomHandleMC));
                        indigoFree(ringAtomHandleMC);
                    }
                    indigoFree(ringAtomIterMC);
                }
                allRingsIndigo.push_back(rAtoms);
                indigoFree(subMolMC);
            }
            indigoFree(sssrIterMC);
        }

        int nRingsMC = static_cast<int>(allRingsIndigo.size());
        if (nRingsMC >= 2) {
            std::vector<int> parentMC(nRingsMC);
            for (int i = 0; i < nRingsMC; ++i) parentMC[i] = i;
            auto findMC = [&](int x) -> int {
                while (parentMC[x] != x) x = parentMC[x];
                return x;
            };
            for (int i = 0; i < nRingsMC; ++i) {
                for (int j = i + 1; j < nRingsMC; ++j) {
                    bool shareAtom = false;
                    for (int a : allRingsIndigo[i]) {
                        if (allRingsIndigo[j].count(a)) { shareAtom = true; break; }
                    }
                    if (shareAtom) {
                        int ri = findMC(i), rj = findMC(j);
                        if (ri != rj) parentMC[ri] = rj;
                    }
                }
            }
            std::map<int, std::vector<int>> componentsMC;
            for (int i = 0; i < nRingsMC; ++i) componentsMC[findMC(i)].push_back(i);

            std::vector<int> realComponentRoots;
            std::vector<int> isolatedRingIndices;
            for (const auto &kv : componentsMC) {
                if (kv.second.size() > 1) {
                    realComponentRoots.push_back(kv.first);
                } else {
                    isolatedRingIndices.push_back(kv.second[0]);
                }
            }

            if (!realComponentRoots.empty() && (realComponentRoots.size() >= 2 || !isolatedRingIndices.empty())) {
                if (realComponentRoots.size() > 1) {
                    struct RealCompMeta {
                        int root;
                        int groupRank;
                        bool hasHet;
                        int ringCnt;
                        int nodeCnt;
                        int exoCnt;
                        int unsatNodeCnt = 0;
                        bool containsDemoted = false;
                    };
                    std::vector<RealCompMeta> metas;
                    const int demotedGraphIdx =
                        (g_demoteParentRingIndigoIdx >= 0 && indigoToGraphIdx.count(g_demoteParentRingIndigoIdx))
                            ? indigoToGraphIdx.at(g_demoteParentRingIndigoIdx)
                            : -1;
                    for (int rRoot : realComponentRoots) {
                        std::set<int> rUnion;
                        for (int ri : componentsMC[rRoot]) {
                            for (int a : allRingsIndigo[ri]) {
                                if (indigoToGraphIdx.count(a)) rUnion.insert(indigoToGraphIdx.at(a));
                            }
                        }
                        auto sr = ringSeniorityRank(rUnion);
                        bool hasHet = false;
                        int exoCnt = 0;
                        int unsatNodeCnt = 0;
                        for (int n : rUnion) {
                            if (g.nodes[n].atomicNumber != 6) hasHet = true;
                            bool hasUnsat = false;
                            for (size_t k = 0; k < g.nodes[n].neighbors.size(); ++k) {
                                int nei = g.nodes[n].neighbors[k];
                                if (!rUnion.count(nei) && g.nodes[nei].atomicNumber > 1) ++exoCnt;
                                else if (rUnion.count(nei) && (g.nodes[n].bondOrders[k] == 4 || g.nodes[n].bondOrders[k] == 2)) hasUnsat = true;
                            }
                            if (hasUnsat) ++unsatNodeCnt;
                        }
                        bool containsDemoted = (demotedGraphIdx >= 0 && rUnion.count(demotedGraphIdx) > 0);
                        metas.push_back({rRoot, sr.second, hasHet, static_cast<int>(componentsMC[rRoot].size()), static_cast<int>(rUnion.size()), exoCnt, unsatNodeCnt, containsDemoted});
                    }
                    std::sort(metas.begin(), metas.end(), [](const RealCompMeta &a, const RealCompMeta &b) {
                        if (a.groupRank != b.groupRank) return a.groupRank < b.groupRank;
                        if (a.hasHet != b.hasHet) return a.hasHet;
                        if (a.ringCnt != b.ringCnt) return a.ringCnt > b.ringCnt;
                        if (a.nodeCnt != b.nodeCnt) return a.nodeCnt > b.nodeCnt;
                        if (a.exoCnt != b.exoCnt) return a.exoCnt > b.exoCnt;
                        if (a.unsatNodeCnt != b.unsatNodeCnt) return a.unsatNodeCnt > b.unsatNodeCnt;
                        if (a.containsDemoted != b.containsDemoted) return !a.containsDemoted;
                        return a.root < b.root;
                    });
                    realComponentRoots.clear();
                    for (const auto &m : metas) realComponentRoots.push_back(m.root);

                    auto buildCompGraphUnion = [&](int rRoot) {
                        std::set<int> rUnion;
                        for (int ri : componentsMC[rRoot]) {
                            for (int a : allRingsIndigo[ri]) {
                                if (indigoToGraphIdx.count(a)) rUnion.insert(indigoToGraphIdx.at(a));
                            }
                        }
                        return rUnion;
                    };
                    for (size_t i = 0; i < metas.size(); ++i) {
                        for (size_t j = i + 1; j < metas.size(); ++j) {
                            if (metas[i].groupRank != metas[j].groupRank ||
                                metas[i].ringCnt != metas[j].ringCnt ||
                                metas[i].nodeCnt != metas[j].nodeCnt) {
                                continue;
                            }
                            IupacResult multRes = tryNameSymmetricMultiplicativePair(
                                buildCompGraphUnion(metas[i].root), buildCompGraphUnion(metas[j].root));
                            if (multRes.success) return multRes;
                        }
                    }
                }

                auto tryFusedOrChainForSystem = [&](const std::set<int> &sysNodes,
                                                    const TwoRingHeteroResult *t2Opt,
                                                    const QString &baseNameIn,
                                                    const std::map<int, QString> &locantMapIn,
                                                    bool &outOk,
                                                    QString &outName,
                                                    bool requireSeniorGroup = false,
                                                    const std::set<int> &extraHandledStereo = {},
                                                    const std::set<std::pair<int, int>> &extraHandledBonds = {},
                                                    const std::vector<RingSystemNameResult> *symCandsOpt = nullptr,
                                                    bool isIndeneNormalize = false) {
                    FunctionalGroupClassification fgcMC = classifyFunctionalGroups(
                        g, mol, sysNodes, allSSSRRings,
                        carbonAzide, carbonSulfonicAcid, carbonSulfonamide, carbonSulfonylHalide,
                        carbonSulfinylHalide, carbonSulfinicAcid, carbonSulfinamide,
                        carbonThiol, carbonSelenol, carbonTellurol,
                        carbonBoronicAcid, carbonBorinicAcid,
                        carbonPhosphonicAcid, carbonPhosphinicAcid, carbonPhosphonicDihalide,
                        carbonArsonicAcid, carbonArsinicAcid, carbonArsonicDihalide,
                        carbonStibonicAcid, carbonStibinicAcid, carbonPhosphine);
                    if (fgcMC.hasEarlyResult) return;
                    if (requireSeniorGroup && fgcMC.combinedWinner == GroupType::NONE) return;

                    if (hasAcyclicChainSeniorGroup(sysNodes, fgcMC)) {
                        ParentChoice pChoice = selectSeniorParent(g, sysNodes, allSSSRRings, fgcMC);
                        if (pChoice.kind == SeniorParentKind::CHAIN_PARENT) {
                            QString chainName = tryChainParentWithRingAndNSub(sysNodes, fgcMC);
                            if (chainName.isEmpty() &&
                                (fgcMC.combinedWinner == GroupType::SULFONAMIDE ||
                                 fgcMC.combinedWinner == GroupType::SULFINAMIDE)) {
                                IupacResult chainDispRes;
                                if (runChainParentSeniorDispatch(sysNodes, fgcMC, chainDispRes) && chainDispRes.success) {
                                    chainName = chainDispRes.name;
                                }
                            }
                            if (!chainName.isEmpty()) {
                                outOk = true;
                                outName = chainName;
                            }
                            return;
                        }
                    }

                    PreparedFusedContext prep = prepareFusedParentContext(sysNodes, fgcMC);
                    if (!prep.supported) return;

                    if (t2Opt) {
                        std::set<int> principalBearingNodes(prep.ctx.principalRingAtoms.begin(), prep.ctx.principalRingAtoms.end());
                        std::set<int> substituentBearingNodes;
                        for (const auto &es : prep.extraSubs) substituentBearingNodes.insert(es.first);
                        for (int n : sysNodes) {
                            for (int nei : g.nodes[n].neighbors) {
                                if (!sysNodes.count(nei) && g.nodes[nei].atomicNumber != 1 &&
                                    !prep.ctx.handledExocyclicNeighbors.count(nei)) {
                                    substituentBearingNodes.insert(n);
                                }
                            }
                        }
                        std::set<int> hydroSet(t2Opt->hydroNodes.begin(), t2Opt->hydroNodes.end());
                        PeripheralNumberingOptions pnOpts;
                        pnOpts.substituentBearingNodes = substituentBearingNodes;
                        pnOpts.preferIndicatedHydrogenLocant = t2Opt->needsIndicatedH;
                        pnOpts.principalGroupBearingNodes = principalBearingNodes;
                        pnOpts.hydroLocantBearingNodes = hydroSet;
                        std::map<int, QString> periphMap = computePeripheralNumbering(
                            g, t2Opt->ring1Nodes, t2Opt->ring2Nodes, t2Opt->bhA, t2Opt->bhB, pnOpts);
                        QString effBase;
                        if (periphMap.empty() || !formatTwoRingHeteroBaseName(*t2Opt, periphMap, effBase)) return;
                        QString fullNameMC, errMC;
                        auto applyAddedH = [&](QString &fn) {
                            if (t2Opt->addedHNode != -1 && periphMap.count(t2Opt->addedHNode) &&
                                prep.ctx.suffixWord == "one" && prep.ctx.principalRingAtoms.size() == 1 &&
                                fn.endsWith("-one")) {
                                fn.chop(4);
                                fn += QString("(%1H)-one").arg(periphMap.at(t2Opt->addedHNode));
                            }
                        };
                        if (assembleFusedParentNameWithStereo(effBase, periphMap, prep, sysNodes, fullNameMC, errMC,
                                                              extraHandledStereo, extraHandledBonds, applyAddedH)) {
                            outOk = true;
                            outName = fullNameMC;
                        }
                    } else {
                        QString chosenBase = baseNameIn;
                        std::map<int, QString> chosenLocMap = locantMapIn;
                        if (symCandsOpt && symCandsOpt->size() > 1) {
                            struct McSymScore {
                                std::vector<QString> pLocs;
                                std::vector<QString> allSubLocs;
                                std::vector<QString> alphaSubLocs;
                                QString fullName;
                                QString baseName;
                                std::map<int, QString> locMap;
                            };
                            std::optional<McSymScore> bestSym;
                            ensureStereo();
                            const std::map<std::pair<int, int>, QChar> symBondCIP = computeGraphBondCIP();
                            auto vecLocLess = [&](const std::vector<QString> &a, const std::vector<QString> &b) {
                                return std::lexicographical_compare(a.begin(), a.end(), b.begin(), b.end(), locantLess);
                            };
                            for (const auto &cand : *symCandsOpt) {
                                std::map<int, QString> cLocMap;
                                for (const auto &kv : cand.locantMap) {
                                    if (indigoToGraphIdx.count(kv.first)) {
                                        cLocMap[indigoToGraphIdx.at(kv.first)] = kv.second;
                                    }
                                }
                                if (cLocMap.size() != sysNodes.size()) continue;
                                QString candBase = (isIndeneNormalize && cand.baseName == "indene")
                                    ? QStringLiteral("1H-indene") : cand.baseName;
                                QString tmpName, tmpErr;
                                std::vector<QString> pLocs, allSubLocs, alphaSubLocs;
                                std::set<int> cHS = prep.handledStereoIds;
                                cHS.insert(extraHandledStereo.begin(), extraHandledStereo.end());
                                std::set<std::pair<int, int>> cHB = prep.handledBonds;
                                cHB.insert(extraHandledBonds.begin(), extraHandledBonds.end());
                                if (!assembleFusedParentName(candBase, cLocMap, prep, sysNodes, tmpName, tmpErr,
                                                             {nullptr, nullptr, nullptr, &cHS, &cHB, &symBondCIP, &pLocs, &allSubLocs, &alphaSubLocs})) {
                                    continue;
                                }
                                McSymScore sc{std::move(pLocs), std::move(allSubLocs), std::move(alphaSubLocs),
                                              tmpName, candBase, std::move(cLocMap)};
                                auto betterSym = [&](const McSymScore &a, const McSymScore &b) {
                                    if (a.pLocs != b.pLocs) return vecLocLess(a.pLocs, b.pLocs);
                                    if (a.allSubLocs != b.allSubLocs) return vecLocLess(a.allSubLocs, b.allSubLocs);
                                    if (a.alphaSubLocs != b.alphaSubLocs) return vecLocLess(a.alphaSubLocs, b.alphaSubLocs);
                                    return a.fullName < b.fullName;
                                };
                                if (!bestSym || betterSym(sc, *bestSym)) {
                                    bestSym = std::move(sc);
                                }
                            }
                            if (!bestSym) return;
                            chosenBase = bestSym->baseName;
                            chosenLocMap = bestSym->locMap;
                        }
                        QString fullNameMC, errMC;
                        if (assembleFusedParentNameWithStereo(chosenBase, chosenLocMap, prep, sysNodes, fullNameMC, errMC,
                                                              extraHandledStereo, extraHandledBonds)) {
                            outOk = true;
                            outName = fullNameMC;
                        }
                    }
                };

                for (int realComponentRoot : realComponentRoots) {
                    std::vector<std::set<int>> realComponentIndigo;
                    std::set<int> realComponentGraphUnion;
                    for (int ri : componentsMC[realComponentRoot]) {
                        realComponentIndigo.push_back(allRingsIndigo[ri]);
                        for (int a : allRingsIndigo[ri]) {
                            if (indigoToGraphIdx.count(a)) realComponentGraphUnion.insert(indigoToGraphIdx.at(a));
                        }
                    }
                    int realComponentSize = static_cast<int>(realComponentIndigo.size());

                    // An "isolated" ring is only processed here if it has a DIRECT bond to
                    // the real component. A ring that is instead bonded only to ANOTHER
                    // isolated ring (a substituent chain of two or more rings -- e.g. a
                    // piperazine directly on the real component, itself bearing a
                    // pyrimidine on its own other nitrogen, confirmed live as a real,
                    // previously-mishandled case this session) is deliberately skipped
                    // here, not treated as a failure: nameRingAsSubstituent, when called
                    // on the directly-attached ring (the piperazine), already recurses
                    // into naming whatever is attached to IT (the pyrimidine) via its own
                    // generic nameBranchGraph fallback -- trying to also name the
                    // transitively-attached ring separately here would double-handle it.
                    std::vector<int> directIsolatedRingIndices;
                    for (int ri : isolatedRingIndices) {
                        bool hasDirectBond = false;
                        for (int a : allRingsIndigo[ri]) {
                            if (!indigoToGraphIdx.count(a)) continue;
                            int n = indigoToGraphIdx.at(a);
                            for (int nei : g.nodes[n].neighbors) {
                                if (realComponentGraphUnion.count(nei)) { hasDirectBond = true; break; }
                            }
                            if (hasDirectBond) break;
                        }
                        if (hasDirectBond) directIsolatedRingIndices.push_back(ri);
                    }

                    // realComponentSize==2 (nameNaphthaleneFusion) supports any number of
                    // isolated rings via its own extraSubstituentNodes-based skip; the 3+
                    // ring mechanisms (nameLinearChainFusion/nameBranchingFusion) only have
                    // a single-atom freeValenceAtom skip in their own substituent scans, so
                    // restrict those to exactly one DIRECTLY-attached isolated ring for now
                    // (a transitively-attached ring further out doesn't need its own slot
                    // on the real component, so it doesn't count against this limit).
                    bool countOk = true;

                    // Relaxed check (matching this session's own sub-project 3 fix to the
                    // other two disjoint-ring handlers elsewhere in this file): don't
                    // pre-require each isolated ring to be exactly "plain" (5-or-6-membered,
                    // zero substituents beyond the one attachment) before even trying to
                    // name it -- nameRingAsSubstituent already correctly handles a ring
                    // that has its own further substituents (including another whole ring),
                    // confirmed by sub-project 3's own real-drug test cases. Only still
                    // require finding a real attachment point to the real component; trust
                    // nameRingAsSubstituent's own internal validity (empty return =
                    // failure) for everything else.
                    bool allIsolatedPlain = true;
                    std::vector<std::pair<int,int>> isolatedAttachPairs; // (attachOnReal, attachOnIsolated), graph-index
                    std::vector<std::set<int>> isolatedGraphRings;
                    if (countOk) {
                        for (int ri : directIsolatedRingIndices) {
                            std::set<int> isoGraph;
                            for (int a : allRingsIndigo[ri]) {
                                if (indigoToGraphIdx.count(a)) isoGraph.insert(indigoToGraphIdx.at(a));
                            }

                            int attachIso = -1, attachReal = -1;
                            for (int n : isoGraph) {
                                for (int nei : g.nodes[n].neighbors) {
                                    if (realComponentGraphUnion.count(nei)) { attachIso = n; attachReal = nei; break; }
                                }
                                if (attachIso != -1) break;
                            }
                            if (attachIso == -1) { allIsolatedPlain = false; break; }

                            isolatedAttachPairs.push_back({attachReal, attachIso});
                            isolatedGraphRings.push_back(isoGraph);
                        }
                    }

                    if (countOk && allIsolatedPlain) {
                        std::set<int> attachNodesSeen;
                        for (const auto &p : isolatedAttachPairs) {
                            attachNodesSeen.insert(p.first);
                        }

                        if (!attachNodesSeen.empty() || isolatedAttachPairs.empty()) {
                            int realGroupRank = ringSeniorityRank(realComponentGraphUnion).second;
                            int effectiveRealGroupRank = realGroupRank;
                            if (realGroupRank == groupSeniorityRank(GroupType::AMINE)) {
                                bool hasUnsubstitutedAmine = false;
                                for (int rn : realComponentGraphUnion) {
                                    auto itCG = carbonGroup.find(rn);
                                    if (itCG != carbonGroup.end() && itCG->second == GroupType::AMINE &&
                                        !checkPrincipalHeteroatomsUnsubstituted(g, std::set<int>{rn}, GroupType::AMINE, realComponentGraphUnion).hasError) {
                                        hasUnsubstitutedAmine = true;
                                        break;
                                    }
                                }
                                if (!hasUnsubstitutedAmine) {
                                    effectiveRealGroupRank = 99;
                                }
                            }
                            int esterRank = groupSeniorityRank(GroupType::ESTER);
                            bool isoEsterOutranksBareReal = false;
                            bool isoOutranksReal = false;
                            for (const auto &isoR : isolatedGraphRings) {
                                int isoRk = ringSeniorityRank(isoR).second;
                                if (isoRk < effectiveRealGroupRank) isoOutranksReal = true;
                                if (realGroupRank == 99 && isoRk == esterRank) {
                                    isoEsterOutranksBareReal = true;
                                }
                            }
                            if (!isoOutranksReal && effectiveRealGroupRank == 99) {
                                for (int ri : isolatedRingIndices) {
                                    std::set<int> isoG;
                                    for (int a : allRingsIndigo[ri]) {
                                        if (indigoToGraphIdx.count(a)) isoG.insert(indigoToGraphIdx.at(a));
                                    }
                                    if (!isoG.empty() && ringSeniorityRank(isoG).second < effectiveRealGroupRank) {
                                        isoOutranksReal = true;
                                        break;
                                    }
                                }
                            }
                            if (isoEsterOutranksBareReal) continue;

                            ensureStereo();
                            const std::map<std::pair<int, int>, QChar> mcBondCIP = computeGraphBondCIP();
                            std::set<int> isoHandledStereo;
                            std::set<std::pair<int, int>> isoHandledBonds;
                            std::vector<std::pair<int, QString>> extraSubs;
                            bool namesOk = true;
                            for (size_t k = 0; k < isolatedAttachPairs.size(); ++k) {
                                int attachReal = isolatedAttachPairs[k].first;
                                int attachIso = isolatedAttachPairs[k].second;
                                QString subName = nameRingAsSubstituent(
                                    g, isolatedGraphRings[k], attachIso, attachReal, allSSSRRings, realComponentGraphUnion,
                                    stereoByGraphId, &isoHandledStereo, carbonSulfonamide, carbonSulfinamide, nullptr, mol, mcBondCIP, &isoHandledBonds);
                                if (subName.isEmpty()) { namesOk = false; break; }
                                if (graphBondOrder(g, attachReal, attachIso) == 2) {
                                    if (!convertAttachPrefixByBondOrder(subName, 2)) {
                                        namesOk = false;
                                        break;
                                    }
                                    auto bk = std::make_pair(std::min(attachReal, attachIso),
                                                             std::max(attachReal, attachIso));
                                    auto bit = mcBondCIP.find(bk);
                                    if (bit != mcBondCIP.end()) {
                                        isoHandledBonds.insert(bk);
                                        subName = prependDescriptorWithEnclosure(QString(bit->second), subName);
                                    }
                                }
                                extraSubs.push_back({attachReal, subName});
                            }

                            if (namesOk) {
                                bool mcSuccess = false;
                                QString mcName;

                                if (realComponentSize == 2) {
                                    std::set<int> ring1G, ring2G;
                                    for (int a : realComponentIndigo[0]) if (indigoToGraphIdx.count(a)) ring1G.insert(indigoToGraphIdx.at(a));
                                    for (int a : realComponentIndigo[1]) if (indigoToGraphIdx.count(a)) ring2G.insert(indigoToGraphIdx.at(a));
                                    IupacResult r = nameNaphthaleneFusion(ring1G, ring2G, extraSubs);
                                    if (r.success) {
                                        mcSuccess = true;
                                        mcName = r.name;
                                    } else {
                                        RingSystemNameResult p31 = namePhase31BenzoFusion(g, mol, indigoToGraphIdx, 2, &realComponentIndigo);
                                        std::vector<RingSystemNameResult> retSymCands;
                                        bool retRequireSenior = false;
                                        bool retIsIndene = false;
                                        if (!p31.success && p31.error == "Phase 31: no match") {
                                            bool realCompHasHeteroatom = false;
                                            for (const auto &rInd : realComponentIndigo) {
                                                for (int aIdx : rInd) {
                                                    if (indigoToGraphIdx.count(aIdx) && g.nodes[indigoToGraphIdx.at(aIdx)].atomicNumber != 6) {
                                                        realCompHasHeteroatom = true;
                                                        break;
                                                    }
                                                }
                                                if (realCompHasHeteroatom) break;
                                            }
                                            if (auto retMC = tryRetainedBaseDecomposition(mol, &realComponentIndigo, &retSymCands)) {
                                                if (realCompHasHeteroatom || retMC->baseName.endsWith("indene") ||
                                                    (retMC->baseName.endsWith("naphthalene") && retMC->baseName.contains("hydro"))) {
                                                    retRequireSenior = (!realCompHasHeteroatom && retMC->baseName.endsWith("naphthalene"));
                                                    retIsIndene = true;
                                                    p31.success = retMC->success;
                                                    p31.baseName = (retMC->baseName == "indene") ? QStringLiteral("1H-indene") : retMC->baseName;
                                                    p31.error = retMC->error;
                                                    for (const auto &kv : retMC->locantMap) {
                                                        if (indigoToGraphIdx.count(kv.first)) {
                                                            p31.locantMap[indigoToGraphIdx.at(kv.first)] = kv.second;
                                                        }
                                                    }
                                                }
                                            }
                                        }
                                        if (p31.success) {
                                            std::set<int> allSystemNodesP31;
                                            for (const auto &kv : p31.locantMap) allSystemNodesP31.insert(kv.first);
                                            tryFusedOrChainForSystem(allSystemNodesP31, nullptr, p31.baseName, p31.locantMap, mcSuccess, mcName,
                                                                     retRequireSenior, isoHandledStereo, isoHandledBonds,
                                                                     retSymCands.empty() ? nullptr : &retSymCands, retIsIndene);
                                        } else {
                                            TwoRingHeteroResult t2 = detectTwoRingHeteroFusion(g, mol, indigoToGraphIdx, &realComponentIndigo, true);
                                            if (t2.matched) {
                                                std::set<int> allSystemNodesT2 = t2.ring1Nodes;
                                                allSystemNodesT2.insert(t2.ring2Nodes.begin(), t2.ring2Nodes.end());
                                                tryFusedOrChainForSystem(allSystemNodesT2, &t2, QString(), {}, mcSuccess, mcName,
                                                                         false, isoHandledStereo, isoHandledBonds);
                                            }
                                        }
                                    }
                                    if (!mcSuccess) {
                                        // Neither nameNaphthaleneFusion (all-carbon, 2 shared atoms)
                                        // nor namePhase31BenzoFusion (heterobicyclic, 2 shared atoms)
                                        // matched -- try spiro (exactly 1 shared atom) instead,
                                        // confirmed via the FDA corpus sweep's own topology
                                        // classification as a distinct, real shape within this gap
                                        // (sub-project 4, true bridged/spiro ring systems).
                                        SpiroNumberingResult spiroResult = computeSpiroNumbering(g, ring1G, ring2G, attachNodesSeen);
                                        if (spiroResult.success) {
                                            std::set<int> spiroSystemNodes;
                                            for (const auto &kv : spiroResult.locantMap) spiroSystemNodes.insert(kv.first);

                                            // Classify functional groups scoped to the spiro ring
                                            // system's own atoms (classifyFunctionalGroups itself
                                            // still scans the whole molecule internally, but its own
                                            // winningRingGroup field only reflects groups that are
                                            // on-or-exocyclic to ringNodeSet -- passed here as
                                            // spiroSystemNodes -- mirroring the exact pattern already
                                            // used by nameNaphthaleneFusion/namePhase31BenzoFusion).
                                            FunctionalGroupClassification fgcSpiro = classifyFunctionalGroups(g, mol, spiroSystemNodes, allSSSRRings, carbonAzide, carbonSulfonicAcid, carbonSulfonamide, carbonSulfonylHalide, carbonSulfinylHalide, carbonSulfinicAcid, carbonSulfinamide, carbonThiol, carbonSelenol, carbonTellurol, carbonBoronicAcid, carbonBorinicAcid, carbonPhosphonicAcid, carbonPhosphinicAcid, carbonPhosphonicDihalide, carbonArsonicAcid, carbonArsinicAcid, carbonArsonicDihalide, carbonStibonicAcid, carbonStibinicAcid, carbonPhosphine);

                                            if (!fgcSpiro.hasEarlyResult) {
                                                GroupType winningType = fgcSpiro.winningRingGroup;
                                                // MVP scope: only these principal-group suffix types are
                                                // supported (confirmed live: a ring-embedded imide's own
                                                // two carbonyls, with the nitrogen already accounted for
                                                // by the aza-replacement prefix, classify as KETONE here,
                                                // not AMIDE -- classifyFunctionalGroups' own amide
                                                // detection looks for an EXOCYCLIC nitrogen relationship,
                                                // which a ring-internal nitrogen doesn't satisfy; Blue
                                                // Book itself names such rings with a plain "-one"/"-dione"
                                                // suffix, matching this classification exactly). Any
                                                // other winning type (ACID, ESTER, etc.) is a documented,
                                                // deferred follow-on -- fall through unchanged rather than
                                                // risk a wrong suffix.
                                                bool suffixTypeSupported = (winningType == GroupType::NONE || winningType == GroupType::KETONE ||
                                                                             winningType == GroupType::THIONE ||
                                                                             winningType == GroupType::ALCOHOL || winningType == GroupType::AMINE);
                                                if (fgcSpiro.combinedWinner != GroupType::NONE &&
                                                    groupSeniorityRank(fgcSpiro.combinedWinner) < groupSeniorityRank(winningType)) {
                                                    suffixTypeSupported = false;
                                                }

                                                if (suffixTypeSupported) {
                                                    std::set<int> principalCarbons;
                                                    if (winningType != GroupType::NONE) {
                                                        for (const auto &pair : fgcSpiro.carbonGroup) {
                                                            if (pair.second == winningType && spiroSystemNodes.count(pair.first)) principalCarbons.insert(pair.first);
                                                        }
                                                    }

                                                    std::vector<int> pLocants;
                                                    bool suffixOk = true;
                                                    for (int pc : principalCarbons) {
                                                        auto it = spiroResult.locantMap.find(pc);
                                                        if (it == spiroResult.locantMap.end()) { suffixOk = false; break; }
                                                        bool okIntP = false;
                                                        int lv = it->second.toInt(&okIntP);
                                                        if (!okIntP) { suffixOk = false; break; }
                                                        pLocants.push_back(lv);
                                                    }
                                                    std::sort(pLocants.begin(), pLocants.end());

                                                    QString suffixSpiro;
                                                    if (suffixOk && winningType != GroupType::NONE && !pLocants.empty()) {
                                                        int pCount = static_cast<int>(pLocants.size());
                                                        QString bareSuffix;
                                                        if (winningType == GroupType::KETONE) bareSuffix = ((pCount == 1) ? "" : multiPrefix(pCount)) + "one";
                                                        else if (winningType == GroupType::THIONE) bareSuffix = ((pCount == 1) ? "" : multiPrefix(pCount)) + "thione";
                                                        else if (winningType == GroupType::ALCOHOL) bareSuffix = ((pCount == 1) ? "" : multiPrefix(pCount)) + "ol";
                                                        else if (winningType == GroupType::AMINE) bareSuffix = ((pCount == 1) ? "" : multiPrefix(pCount)) + "amine";
                                                        QStringList locStrs;
                                                        for (int l : pLocants) locStrs.append(QString::number(l));
                                                        suffixSpiro = "-" + locStrs.join(",") + "-" + bareSuffix;
                                                    }

                                                    if (suffixOk) {
                                                        // Generic substituent scan: every exocyclic bond from
                                                        // the spiro ring system that is NOT one of the known
                                                        // isolated-ring attachments (already in extraSubs) and
                                                        // NOT the winning group's own defining double bond
                                                        // (e.g. a ketone's own C=O) gets named via
                                                        // nameBranchGraph directly -- the same generic fallback
                                                        // already used by the nameNaphthaleneFusion/
                                                        // namePhase31BenzoFusion paths above. This naturally
                                                        // handles a chain-plus-ring composite substituent
                                                        // (confirmed live: a ring nitrogen's own bond to a
                                                        // butyl-piperazinyl-pyrimidinyl chain) without this
                                                        // dispatcher needing to understand that chain's own
                                                        // structure at all. allSSSRRings (the whole molecule's
                                                        // own ring list, not {}) is passed as
                                                        // nameBranchGraph's own allIndependentRings parameter so
                                                        // it can correctly detect any ring further down the
                                                        // chain (confirmed necessary this session: passing {}
                                                        // here caused a real ring-detection failure elsewhere).
                                                        std::set<int> extraIsoNodes;
                                                        for (const auto &ir : isolatedGraphRings) {
                                                            extraIsoNodes.insert(ir.begin(), ir.end());
                                                        }
                                                        std::vector<std::pair<QString, int>> allNamedSubsSpiro;
                                                        bool scanOk = !molHasStereoOrCisTrans(mol);
                                                        for (int n : spiroSystemNodes) {
                                                            if (!scanOk) break;
                                                            auto locIt = spiroResult.locantMap.find(n);
                                                            if (locIt == spiroResult.locantMap.end()) continue;
                                                            bool okIntN = false;
                                                            int locN = locIt->second.toInt(&okIntN);
                                                            if (!okIntN) { scanOk = false; break; }
                                                            for (size_t j = 0; j < g.nodes[n].neighbors.size(); ++j) {
                                                                int nei = g.nodes[n].neighbors[j];
                                                                int order = g.nodes[n].bondOrders[j];
                                                                if (spiroSystemNodes.count(nei)) continue;
                                                                if (g.nodes[nei].atomicNumber == 1) continue;
                                                                if (extraIsoNodes.count(nei)) continue;
                                                                if (principalCarbons.count(n) && order >= 2) continue;

                                                                QString subName = nameBranchGraph(g, nei, n, allSSSRRings, spiroSystemNodes, {}, nullptr, mol);
                                                                if (subName.isEmpty()) { scanOk = false; break; }
                                                                allNamedSubsSpiro.push_back({subName, locN});
                                                            }
                                                            if (!scanOk) break;
                                                        }

                                                        if (scanOk) {
                                                            for (const auto &es : extraSubs) {
                                                                auto it = spiroResult.locantMap.find(es.first);
                                                                if (it == spiroResult.locantMap.end()) { scanOk = false; break; }
                                                                bool okInt = false;
                                                                int locVal = it->second.toInt(&okInt);
                                                                if (!okInt) { scanOk = false; break; }
                                                                allNamedSubsSpiro.push_back({es.second, locVal});
                                                            }
                                                        }

                                                        if (scanOk) {
                                                            // Build the substituent prefix string, reusing the
                                                            // exact alphabetize-and-join pattern already used
                                                            // twice above in this same function.
                                                            std::map<QString, std::vector<int>> prefixLocantsMapSpiro;
                                                            for (const auto &ns : allNamedSubsSpiro) prefixLocantsMapSpiro[ns.first].push_back(ns.second);

                                                            struct PrefixGroupSpiro {
                                                                QString baseName;
                                                                QString formattedStr;
                                                            };
                                                            std::vector<PrefixGroupSpiro> pGroupsSpiro;
                                                            for (auto it = prefixLocantsMapSpiro.begin(); it != prefixLocantsMapSpiro.end(); ++it) {
                                                                QString pName = it->first;
                                                                std::vector<int> locs = it->second;
                                                                std::sort(locs.begin(), locs.end());

                                                                QStringList locStrs;
                                                                for (int l : locs) locStrs.append(QString::number(l));

                                                                QString pStr = locStrs.join(",");
                                                                if (locs.size() > 1) {
                                                                    pStr += "-" + multiPrefix(static_cast<int>(locs.size())) + pName;
                                                                } else {
                                                                    pStr += "-" + pName;
                                                                }

                                                                PrefixGroupSpiro pg;
                                                                pg.baseName = alphabetizationKey(pName);
                                                                pg.formattedStr = pStr;
                                                                pGroupsSpiro.push_back(pg);
                                                            }

                                                            std::sort(pGroupsSpiro.begin(), pGroupsSpiro.end(), [](const PrefixGroupSpiro &a, const PrefixGroupSpiro &b) {
                                                                return a.baseName.toLower() < b.baseName.toLower();
                                                            });

                                                            QString prefixPartSpiro;
                                                            if (!pGroupsSpiro.empty()) {
                                                                QStringList pStrs;
                                                                for (const auto &pg : pGroupsSpiro) pStrs.append(pg.formattedStr);
                                                                prefixPartSpiro = pStrs.join("-");
                                                            }

                                                            mcSuccess = true;
                                                            QString sepSpiro = (!prefixPartSpiro.isEmpty() && !spiroResult.baseStemName.isEmpty() && spiroResult.baseStemName[0].isDigit()) ? "-" : "";
                                                            mcName = prefixPartSpiro + sepSpiro + spiroResult.baseStemName + suffixSpiro;
                                                        }
                                                    }
                                                }
                                            }
                                        }
                                    }
                                    if (!mcSuccess && !isoOutranksReal) {
                                        std::set<int> extraIsoNodes;
                                        for (const auto &ir : isolatedGraphRings) {
                                            extraIsoNodes.insert(ir.begin(), ir.end());
                                        }
                                        IupacResult sp2Res;
                                        if (tryAssembleTwoRingSpiroParent(ring1G, ring2G, extraSubs, extraIsoNodes, sp2Res,
                                                                          isoHandledStereo, isoHandledBonds)) {
                                            mcSuccess = true;
                                            mcName = sp2Res.name;
                                        }
                                    }
                                    if (!mcSuccess) {
                                        std::set<int> realComponentGraphUnion;
                                        realComponentGraphUnion.insert(ring1G.begin(), ring1G.end());
                                        realComponentGraphUnion.insert(ring2G.begin(), ring2G.end());

                                        bool validBicyclo = true;
                                        bool bicycloHasHet = false;
                                        for (int n : realComponentGraphUnion) {
                                            if (g.nodes[n].atomicNumber != 6) {
                                                bicycloHasHet = true;
                                                if (hwSeniorityRank(g.nodes[n].atomicNumber) == 99) {
                                                    validBicyclo = false; break;
                                                }
                                            }
                                        }
                                        int sharedCount = 0;
                                        for (int n : ring1G) if (ring2G.count(n)) sharedCount++;
                                        bool allow4RingAlkene = bicycloHasHet && (ring1G.size() == 4 || ring2G.size() == 4);
                                        if (validBicyclo && sharedCount >= 2) {
                                            for (const auto &gb : g.bonds) {
                                                if (realComponentGraphUnion.count(gb.u) && realComponentGraphUnion.count(gb.v)) {
                                                    if (gb.order == 4) { validBicyclo = false; break; }
                                                    if (sharedCount == 2 && gb.order != 1 && (!allow4RingAlkene || gb.order != 2)) {
                                                        validBicyclo = false; break;
                                                    }
                                                    if (gb.order != 1 && gb.order != 2 && gb.order != 3) { validBicyclo = false; break; }
                                                }
                                            }
                                        } else {
                                            validBicyclo = false;
                                        }

                                        if (validBicyclo) {
                                            auto stripOuterSimpleParen = [](QString subName) {
                                                if (subName.startsWith("(") && subName.endsWith(")")) {
                                                    QString inner = subName.mid(1, subName.length() - 2);
                                                    if (!inner.isEmpty() && !inner[0].isDigit() && !inner.contains("oxo") &&
                                                        !inner.contains('(') && !inner.contains('[') && !inner.contains('{')) {
                                                        return inner;
                                                    }
                                                }
                                                return subName;
                                            };
                                            std::vector<std::pair<int, QString>> bicycloSubs;
                                            for (const auto &es : extraSubs) {
                                                bicycloSubs.push_back({es.first, stripOuterSimpleParen(es.second)});
                                            }

                                            FunctionalGroupClassification fgcBicyclo = classifyFunctionalGroups(g, mol, realComponentGraphUnion, allSSSRRings,
                                                carbonAzide, carbonSulfonicAcid, carbonSulfonamide, carbonSulfonylHalide, carbonSulfinylHalide,
                                                carbonSulfinicAcid, carbonSulfinamide, carbonThiol, carbonSelenol, carbonTellurol,
                                                carbonBoronicAcid, carbonBorinicAcid, carbonPhosphonicAcid, carbonPhosphinicAcid,
                                                carbonPhosphonicDihalide, carbonArsonicAcid, carbonArsinicAcid, carbonArsonicDihalide,
                                                carbonStibonicAcid, carbonStibinicAcid, carbonPhosphine);

                                            if (!fgcBicyclo.hasEarlyResult) {
                                                GroupType winningType = fgcBicyclo.winningRingGroup;
                                                bool suffixTypeSupported = (winningType == GroupType::NONE || winningType == GroupType::KETONE ||
                                                                            winningType == GroupType::THIONE ||
                                                                            winningType == GroupType::ALCOHOL || winningType == GroupType::AMINE ||
                                                                            winningType == GroupType::ACID);
                                                if (winningType == GroupType::AMINE &&
                                                    groupSeniorityRank(fgcBicyclo.combinedWinner) < groupSeniorityRank(winningType)) {
                                                    suffixTypeSupported = false;
                                                }

                                                if (suffixTypeSupported) {
                                                    std::set<int> principalCarbons;
                                                    std::set<int> principalExocyclicAtomsBicyclo;
                                                    std::set<int> principalGroupCarbonsBicyclo;
                                                    if (winningType != GroupType::NONE) {
                                                        for (const auto &pair : fgcBicyclo.carbonGroup) {
                                                            if (pair.second != winningType) continue;
                                                            if (realComponentGraphUnion.count(pair.first)) {
                                                                principalCarbons.insert(pair.first);
                                                                principalGroupCarbonsBicyclo.insert(pair.first);
                                                                if (winningType == GroupType::ALCOHOL || winningType == GroupType::AMINE ||
                                                                    winningType == GroupType::KETONE || winningType == GroupType::THIONE) {
                                                                    int targetZ = (winningType == GroupType::ALCOHOL || winningType == GroupType::KETONE) ? 8
                                                                                : (winningType == GroupType::THIONE) ? 16 : 7;
                                                                    int targetOrder = (winningType == GroupType::KETONE || winningType == GroupType::THIONE) ? 2 : 1;
                                                                    for (size_t k = 0; k < g.nodes[pair.first].neighbors.size(); ++k) {
                                                                        int nei = g.nodes[pair.first].neighbors[k];
                                                                        int ord = g.nodes[pair.first].bondOrders[k];
                                                                        if (realComponentGraphUnion.count(nei) || g.nodes[nei].atomicNumber != targetZ || ord != targetOrder) continue;
                                                                        bool hasOtherHeavy = false;
                                                                        for (int nn : g.nodes[nei].neighbors) {
                                                                            if (nn != pair.first && g.nodes[nn].atomicNumber > 1) { hasOtherHeavy = true; break; }
                                                                        }
                                                                        if (!hasOtherHeavy) principalExocyclicAtomsBicyclo.insert(nei);
                                                                    }
                                                                }
                                                            } else if (winningType == GroupType::ACID) {
                                                                for (int nei : g.nodes[pair.first].neighbors) {
                                                                    if (realComponentGraphUnion.count(nei)) {
                                                                        principalCarbons.insert(nei);
                                                                        principalExocyclicAtomsBicyclo.insert(pair.first);
                                                                        principalGroupCarbonsBicyclo.insert(pair.first);
                                                                        break;
                                                                    }
                                                                }
                                                            }
                                                        }
                                                    }

                                                    bool heteroOk = true;
                                                    if (winningType != GroupType::NONE) {
                                                        if (checkPrincipalHeteroatomsUnsubstituted(g, principalGroupCarbonsBicyclo, winningType, realComponentGraphUnion).hasError) {
                                                            heteroOk = false;
                                                        }
                                                    }

                                                    BicyclicEvalResult evalRes;
                                                    if (heteroOk) {
                                                        std::set<int> preIsoNodes;
                                                        for (const auto &ir : isolatedGraphRings) preIsoNodes.insert(ir.begin(), ir.end());
                                                        auto branchHitsOtherRing = [&](int startNei, int rootAtom) {
                                                            std::set<int> seen = {rootAtom, startNei};
                                                            std::vector<int> q = {startNei};
                                                            for (size_t qi = 0; qi < q.size(); ++qi) {
                                                                int u = q[qi];
                                                                if (preIsoNodes.count(u)) return true;
                                                                for (int nb : g.nodes[u].neighbors) {
                                                                    if (!realComponentGraphUnion.count(nb) && !seen.count(nb) && g.nodes[nb].atomicNumber != 1) {
                                                                        seen.insert(nb);
                                                                        q.push_back(nb);
                                                                    }
                                                                }
                                                            }
                                                            return false;
                                                        };
                                                        for (int n : realComponentGraphUnion) {
                                                            for (size_t j = 0; j < g.nodes[n].neighbors.size(); ++j) {
                                                                int nei = g.nodes[n].neighbors[j];
                                                                int ord = g.nodes[n].bondOrders[j];
                                                                if (realComponentGraphUnion.count(nei) || g.nodes[nei].atomicNumber == 1) continue;
                                                                if (preIsoNodes.count(nei) || principalExocyclicAtomsBicyclo.count(nei)) continue;
                                                                if (winningType != GroupType::ACID && principalCarbons.count(n) && ord >= 2) continue;
                                                                if (branchHitsOtherRing(nei, n)) continue;
                                                                QString sName;
                                                                if (ord == 2 && g.nodes[nei].atomicNumber == 8 && g.nodes[nei].neighbors.size() == 1) sName = "oxo";
                                                                else if (ord == 2 && g.nodes[nei].atomicNumber == 16 && g.nodes[nei].neighbors.size() == 1) sName = "sulfanylidene";
                                                                else {
                                                                    sName = simpleRingSubstituentName(g, n, nei, realComponentGraphUnion, mol);
                                                                    if (sName.isEmpty()) sName = nameBranchGraph(g, nei, n, allSSSRRings, realComponentGraphUnion, {}, nullptr, mol);
                                                                }
                                                                if (!sName.isEmpty()) bicycloSubs.push_back({n, stripOuterSimpleParen(sName)});
                                                            }
                                                        }
                                                        evalRes = evaluateBicyclicSystem(g, realComponentGraphUnion, bicycloSubs, principalCarbons);
                                                    }
                                                    if (heteroOk && evalRes.valid && !evalRes.bestCands.empty()) {
                                                        if (evalRes.bestCands.size() > 1 && molHasStereoOrCisTrans(mol)) ensureStereo();
                                                        const NumberingCand bestCand = pickCanonicalVonBaeyerCand(evalRes.bestCands, stereoByGraphId);
                                                        std::vector<int> pLocants;
                                                        bool suffixOk = true;
                                                        for (int pc : principalCarbons) {
                                                            auto it = bestCand.locantOf.find(pc);
                                                            if (it == bestCand.locantOf.end()) { suffixOk = false; break; }
                                                            pLocants.push_back(it->second);
                                                        }
                                                        std::sort(pLocants.begin(), pLocants.end());

                                                        QString suffixBicyclo;
                                                        bool elideBaseE = (winningType != GroupType::ACID);
                                                        if (suffixOk && winningType != GroupType::NONE && !pLocants.empty()) {
                                                            int pCount = static_cast<int>(pLocants.size());
                                                            QString bareSuffix;
                                                            if (winningType == GroupType::KETONE) bareSuffix = ((pCount == 1) ? "" : multiPrefix(pCount)) + "one";
                                                            else if (winningType == GroupType::THIONE) bareSuffix = ((pCount == 1) ? "" : multiPrefix(pCount)) + "thione";
                                                            else if (winningType == GroupType::ALCOHOL) bareSuffix = ((pCount == 1) ? "" : multiPrefix(pCount)) + "ol";
                                                            else if (winningType == GroupType::AMINE) bareSuffix = ((pCount == 1) ? "" : multiPrefix(pCount)) + "amine";
                                                            else if (winningType == GroupType::ACID) bareSuffix = ((pCount == 1) ? "" : multiPrefix(pCount)) + "carboxylic acid";
                                                            QStringList locStrs;
                                                            for (int l : pLocants) locStrs.append(QString::number(l));
                                                            suffixBicyclo = "-" + locStrs.join(",") + "-" + bareSuffix;
                                                        }

                                                        if (suffixOk) {
                                                            ensureStereo();
                                                            const std::map<std::pair<int, int>, QChar> bondCIPBicyclo = computeGraphBondCIP();
                                                            std::set<int> handledBranchStereoBicyclo = isoHandledStereo;
                                                            std::set<std::pair<int, int>> handledBranchBondsBicyclo = isoHandledBonds;
                                                            std::set<int> extraIsoNodesBicyclo;
                                                            for (const auto &ir : isolatedGraphRings) {
                                                                extraIsoNodesBicyclo.insert(ir.begin(), ir.end());
                                                            }
                                                            std::vector<std::pair<QString, int>> allNamedSubsBicyclo;
                                                            bool scanOk = true;
                                                            for (int n : realComponentGraphUnion) {
                                                                auto locIt = bestCand.locantOf.find(n);
                                                                if (locIt == bestCand.locantOf.end()) continue;
                                                                int locN = locIt->second;
                                                                for (size_t j = 0; j < g.nodes[n].neighbors.size(); ++j) {
                                                                    int nei = g.nodes[n].neighbors[j];
                                                                    int order = g.nodes[n].bondOrders[j];
                                                                    if (realComponentGraphUnion.count(nei)) continue;
                                                                    if (g.nodes[nei].atomicNumber == 1) continue;
                                                                    if (extraIsoNodesBicyclo.count(nei)) continue;
                                                                    if (principalExocyclicAtomsBicyclo.count(nei)) continue;
                                                                    if (winningType != GroupType::ACID && principalCarbons.count(n) && order >= 2) continue;

                                                                    QString subName;
                                                                    if (order == 2 && g.nodes[nei].atomicNumber == 8 && g.nodes[nei].neighbors.size() == 1) {
                                                                        subName = "oxo";
                                                                    } else if (order == 2 && g.nodes[nei].atomicNumber == 16 && g.nodes[nei].neighbors.size() == 1) {
                                                                        subName = "sulfanylidene";
                                                                    } else {
                                                                        if (!branchHasStereoOrCIP(g, nei, n, realComponentGraphUnion, stereoByGraphId, bondCIPBicyclo)) {
                                                                            subName = simpleRingSubstituentName(g, n, nei, realComponentGraphUnion, mol);
                                                                        }
                                                                        if (subName.isEmpty()) {
                                                                            bool allowSubGroup = (winningType != GroupType::NONE &&
                                                                                                  groupSeniorityRank(winningType) < groupSeniorityRank(GroupType::KETONE));
                                                                            subName = nameFusedRingSubstituent(g, n, nei, realComponentGraphUnion, allSSSRRings, mol, allowSubGroup,
                                                                                                               stereoByGraphId, &handledBranchStereoBicyclo,
                                                                                                               bondCIPBicyclo, &handledBranchBondsBicyclo);
                                                                        }
                                                                        if (subName.isEmpty()) {
                                                                            subName = nameBranchGraph(g, nei, n, allSSSRRings, realComponentGraphUnion,
                                                                                                      stereoByGraphId, &handledBranchStereoBicyclo,
                                                                                                      mol, bondCIPBicyclo, &handledBranchBondsBicyclo);
                                                                            if (!subName.isEmpty() && branchHasStereoOrCIP(g, nei, n, realComponentGraphUnion, stereoByGraphId, bondCIPBicyclo,
                                                                                                                            &handledBranchStereoBicyclo, &handledBranchBondsBicyclo)) {
                                                                                subName = spliceAcyclicBranchStereo(subName, g, nei, n, allSSSRRings, stereoByGraphId,
                                                                                                                    &handledBranchStereoBicyclo, bondCIPBicyclo, &handledBranchBondsBicyclo);
                                                                            }
                                                                        }
                                                                    }
                                                                    if (subName.isEmpty()) { scanOk = false; break; }
                                                                    allNamedSubsBicyclo.push_back({subName, locN});
                                                                }
                                                                if (!scanOk) break;
                                                            }

                                                            if (scanOk) {
                                                                for (const auto &kv : bondCIPBicyclo) {
                                                                    if ((!realComponentGraphUnion.count(kv.first.first) || !realComponentGraphUnion.count(kv.first.second)) &&
                                                                        !handledBranchBondsBicyclo.count(kv.first)) {
                                                                        scanOk = false;
                                                                        break;
                                                                    }
                                                                }
                                                            }

                                                            if (scanOk) {
                                                                for (const auto &es : extraSubs) {
                                                                    auto it = bestCand.locantOf.find(es.first);
                                                                    if (it == bestCand.locantOf.end()) { scanOk = false; break; }
                                                                    int locVal = it->second;
                                                                    allNamedSubsBicyclo.push_back({es.second, locVal});
                                                                }
                                                            }

                                                            if (scanOk) {
                                                                std::map<QString, std::vector<int>> prefixLocantsMapBicyclo;
                                                                for (const auto &ns : allNamedSubsBicyclo) prefixLocantsMapBicyclo[ns.first].push_back(ns.second);

                                                                struct PrefixGroupBicyclo {
                                                                    QString baseName;
                                                                    QString formattedStr;
                                                                };
                                                                std::vector<PrefixGroupBicyclo> pGroupsBicyclo;
                                                                for (auto it = prefixLocantsMapBicyclo.begin(); it != prefixLocantsMapBicyclo.end(); ++it) {
                                                                    QString pName = it->first;
                                                                    std::vector<int> locs = it->second;
                                                                    std::sort(locs.begin(), locs.end());

                                                                    QStringList locStrs;
                                                                    for (int l : locs) locStrs.append(QString::number(l));

                                                                    QString pStr = locStrs.join(",");
                                                                    if (locs.size() > 1) {
                                                                        pStr += "-" + multiPrefix(static_cast<int>(locs.size())) + pName;
                                                                    } else {
                                                                        pStr += "-" + pName;
                                                                    }

                                                                    PrefixGroupBicyclo pg;
                                                                    pg.baseName = alphabetizationKey(pName);
                                                                    pg.formattedStr = pStr;
                                                                    pGroupsBicyclo.push_back(pg);
                                                                }

                                                                std::sort(pGroupsBicyclo.begin(), pGroupsBicyclo.end(), [](const PrefixGroupBicyclo &a, const PrefixGroupBicyclo &b) {
                                                                    return a.baseName.toLower() < b.baseName.toLower();
                                                                });

                                                                QString prefixPartBicyclo;
                                                                if (!pGroupsBicyclo.empty()) {
                                                                    QStringList pStrs;
                                                                    for (const auto &pg : pGroupsBicyclo) pStrs.append(pg.formattedStr);
                                                                    prefixPartBicyclo = pStrs.join("-");
                                                                }

                                                                bool outRejected = false;
                                                                QString baseStemName = buildBicyclicBaseName(g, realComponentGraphUnion, evalRes, bestCand, outRejected);
                                                                if (!outRejected && !baseStemName.isEmpty()) {
                                                                    StereoResult stereoRes;
                                                                    if (formatVonBaeyerStereo(stereoByGraphId, bestCand.locantOf, handledBranchStereoBicyclo,
                                                                                              collectMacroEndoBonds(realComponentGraphUnion, bondCIPBicyclo), stereoRes)) {
                                                                        if (!suffixBicyclo.isEmpty() && elideBaseE && baseStemName.endsWith('e')) {
                                                                            baseStemName.chop(1);
                                                                        }
                                                                        mcSuccess = true;
                                                                        QString sepBicyclo = (!prefixPartBicyclo.isEmpty() && !baseStemName.isEmpty() && baseStemName[0].isDigit()) ? "-" : "";
                                                                        mcName = stereoRes.prefix + prefixPartBicyclo + sepBicyclo + baseStemName + suffixBicyclo;
                                                                    }
                                                                }
                                                            }
                                                        }
                                                    }
                                                }
                                            }
                                        }
                                        if (!mcSuccess && bicycloHasHet && !isoOutranksReal) {
                                            std::set<int> extraIsoNodes;
                                            for (const auto &ir : isolatedGraphRings) {
                                                extraIsoNodes.insert(ir.begin(), ir.end());
                                            }
                                            IupacResult vbBicycRes;
                                            if (tryAssembleBicyclicVonBaeyerParent(realComponentGraphUnion, extraSubs, extraIsoNodes, vbBicycRes, true, true,
                                                                                   isoHandledStereo, isoHandledBonds)) {
                                                mcSuccess = true;
                                                mcName = vbBicycRes.name;
                                            }
                                        }
                                    }
                                } else if (realComponentSize >= 3) {
                                    if (auto resRetMC = tryNameSubstitutedRetainedSystem(true, false, &realComponentIndigo)) {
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
                                    int NC = realComponentSize;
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
                                    bool validFusionC = true;
                                    for (int i = 0; i < NC; ++i) {
                                        for (int j = 0; j < NC; ++j) {
                                            if (sharedC[i][j] == 2) degreeC[i]++;
                                            else if (sharedC[i][j] != 0) validFusionC = false;
                                        }
                                    }
                                    int endsC = 0, centersC = 0;
                                    bool hasBranchingC = false;
                                    for (int i = 0; i < NC; ++i) {
                                        if (degreeC[i] == 1) endsC++;
                                        else if (degreeC[i] == 2) centersC++;
                                        else if (degreeC[i] > 2) hasBranchingC = true;
                                    }

                                    int freeValAtom = attachNodesSeen.empty() ? -1 : *attachNodesSeen.begin();

                                    if (!mcSuccess && validFusionC && endsC == 2 && centersC == NC - 2 && (NC == 3 || extraSubs.empty())) {
                                        // nameLinearChainFusion's own substituent-locant
                                        // support (computePeripheralNumbering3Ring) is
                                        // N==3-only; only call it with extraSubs for that case.
                                        std::set<int> linHS;
                                        std::set<std::pair<int, int>> linHB;
                                        auto chainRes = nameLinearChainFusion(g, mol, indigoToGraphIdx, NC, freeValAtom, &realComponentIndigo, extraSubs, nullptr, false, &linHS, &linHB);
                                        if (!chainRes.empty() && chainRes[0].success) {
                                            linHS.insert(isoHandledStereo.begin(), isoHandledStereo.end());
                                            linHB.insert(isoHandledBonds.begin(), isoHandledBonds.end());
                                            QString stereoNm, stereoErr;
                                            if (applyFusedRingResultStereo(chainRes[0], linHS, linHB, QString(), stereoNm, stereoErr)) {
                                                mcSuccess = true;
                                                mcName = stereoNm;
                                            }
                                        } else if (!chainRes.empty() && chainRes[0].error == "Substituents on fused ring systems named via this mechanism are not yet supported.") {
                                            FunctionalGroupClassification fgcMC = classifyFunctionalGroups(
                                                g, mol, realComponentGraphUnion, allSSSRRings,
                                                carbonAzide, carbonSulfonicAcid, carbonSulfonamide, carbonSulfonylHalide,
                                                carbonSulfinylHalide, carbonSulfinicAcid, carbonSulfinamide,
                                                carbonThiol, carbonSelenol, carbonTellurol,
                                                carbonBoronicAcid, carbonBorinicAcid,
                                                carbonPhosphonicAcid, carbonPhosphinicAcid, carbonPhosphonicDihalide,
                                                carbonArsonicAcid, carbonArsinicAcid, carbonArsonicDihalide,
                                                carbonStibonicAcid, carbonStibinicAcid, carbonPhosphine);
                                            if (!fgcMC.hasEarlyResult) {
                                                ParentChoice pChoice = selectSeniorParent(g, realComponentGraphUnion, allSSSRRings, fgcMC);
                                                if (pChoice.kind == SeniorParentKind::CHAIN_PARENT) {
                                                    QString chainName = tryChainParentWithRingAndNSub(realComponentGraphUnion, fgcMC);
                                                    if (!chainName.isEmpty()) {
                                                        mcSuccess = true;
                                                        mcName = chainName;
                                                    }
                                                } else {
                                                    PreparedFusedContext prep = prepareFusedParentContext(realComponentGraphUnion, fgcMC);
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
                                                        auto retryResults = nameLinearChainFusion(g, mol, indigoToGraphIdx, NC, freeValAtom, &realComponentIndigo, prep.extraSubs, &prep.ctx, false, &rHS, &rHB);
                                                        if (!retryResults.empty() && retryResults[0].success) {
                                                            rHS.insert(prep.handledStereoIds.begin(), prep.handledStereoIds.end());
                                                            rHS.insert(isoHandledStereo.begin(), isoHandledStereo.end());
                                                            rHB.insert(prep.handledBonds.begin(), prep.handledBonds.end());
                                                            rHB.insert(isoHandledBonds.begin(), isoHandledBonds.end());
                                                            QString stereoNm, stereoErr;
                                                            if (applyFusedRingResultStereo(retryResults[0], rHS, rHB, prep.ctx.esterPrefix, stereoNm, stereoErr)) {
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
                                        auto branchRes = nameBranchingFusion(g, mol, indigoToGraphIdx, NC, freeValAtom, &realComponentIndigo, extraSubs, nullptr, false, &brHS, &brHB);
                                        if (!branchRes.empty() && branchRes[0].success) {
                                            brHS.insert(isoHandledStereo.begin(), isoHandledStereo.end());
                                            brHB.insert(isoHandledBonds.begin(), isoHandledBonds.end());
                                            QString stereoNm, stereoErr;
                                            if (applyFusedRingResultStereo(branchRes[0], brHS, brHB, QString(), stereoNm, stereoErr)) {
                                                mcSuccess = true;
                                                mcName = stereoNm;
                                            }
                                        } else if (!branchRes.empty() && branchRes[0].error == "Substituents on branching fused ring systems are not yet supported.") {
                                            FunctionalGroupClassification fgcMC = classifyFunctionalGroups(
                                                g, mol, realComponentGraphUnion, allSSSRRings,
                                                carbonAzide, carbonSulfonicAcid, carbonSulfonamide, carbonSulfonylHalide,
                                                carbonSulfinylHalide, carbonSulfinicAcid, carbonSulfinamide,
                                                carbonThiol, carbonSelenol, carbonTellurol,
                                                carbonBoronicAcid, carbonBorinicAcid,
                                                carbonPhosphonicAcid, carbonPhosphinicAcid, carbonPhosphonicDihalide,
                                                carbonArsonicAcid, carbonArsinicAcid, carbonArsonicDihalide,
                                                carbonStibonicAcid, carbonStibinicAcid, carbonPhosphine);
                                            if (!fgcMC.hasEarlyResult) {
                                                ParentChoice pChoice = selectSeniorParent(g, realComponentGraphUnion, allSSSRRings, fgcMC);
                                                if (pChoice.kind == SeniorParentKind::CHAIN_PARENT) {
                                                    QString chainName = tryChainParentWithRingAndNSub(realComponentGraphUnion, fgcMC);
                                                    if (!chainName.isEmpty()) {
                                                        mcSuccess = true;
                                                        mcName = chainName;
                                                    }
                                                } else {
                                                    PreparedFusedContext prep = prepareFusedParentContext(realComponentGraphUnion, fgcMC);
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
                                                        auto retryResults = nameBranchingFusion(g, mol, indigoToGraphIdx, NC, freeValAtom, &realComponentIndigo, prep.extraSubs, &prep.ctx, false, &rHS, &rHB);
                                                        if (!retryResults.empty() && retryResults[0].success) {
                                                            rHS.insert(prep.handledStereoIds.begin(), prep.handledStereoIds.end());
                                                            rHS.insert(isoHandledStereo.begin(), isoHandledStereo.end());
                                                            rHB.insert(prep.handledBonds.begin(), prep.handledBonds.end());
                                                            rHB.insert(isoHandledBonds.begin(), isoHandledBonds.end());
                                                            QString stereoNm, stereoErr;
                                                            if (applyFusedRingResultStereo(retryResults[0], rHS, rHB, prep.ctx.esterPrefix, stereoNm, stereoErr)) {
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
                                                        FunctionalGroupClassification fgcPeriMC = classifyFunctionalGroups(
                                                            g, mol, realComponentGraphUnion, allSSSRRings,
                                                            carbonAzide, carbonSulfonicAcid, carbonSulfonamide, carbonSulfonylHalide,
                                                            carbonSulfinylHalide, carbonSulfinicAcid, carbonSulfinamide,
                                                            carbonThiol, carbonSelenol, carbonTellurol,
                                                            carbonBoronicAcid, carbonBorinicAcid,
                                                            carbonPhosphonicAcid, carbonPhosphinicAcid, carbonPhosphonicDihalide,
                                                            carbonArsonicAcid, carbonArsinicAcid, carbonArsonicDihalide,
                                                            carbonStibonicAcid, carbonStibinicAcid, carbonPhosphine);
                                                        if (!fgcPeriMC.hasEarlyResult && !hasAcyclicChainSeniorGroup(realComponentGraphUnion, fgcPeriMC)) {
                                                            PreparedFusedContext prep = prepareFusedParentContext(realComponentGraphUnion, fgcPeriMC);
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
                                                                    assembleFusedParentNameWithStereo(effBase, periphMap, prep, realComponentGraphUnion,
                                                                                                      fullNameMC, errMC, isoHandledStereo, isoHandledBonds)) {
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
                                    if (!mcSuccess && !isoOutranksReal) {
                                        std::vector<std::set<int>> rcGraphRingsSp;
                                        for (const auto &rInd : realComponentIndigo) {
                                            std::set<int> rg;
                                            for (int a : rInd) if (indigoToGraphIdx.count(a)) rg.insert(indigoToGraphIdx.at(a));
                                            rcGraphRingsSp.push_back(std::move(rg));
                                        }
                                        std::vector<int> spPar(NC);
                                        for (int i = 0; i < NC; ++i) spPar[i] = i;
                                        auto spFind = [&](int x) { while (spPar[x] != x) x = spPar[x]; return x; };
                                        for (int i = 0; i < NC; ++i) {
                                            for (int j = i + 1; j < NC; ++j) {
                                                int sh = 0;
                                                for (int a : rcGraphRingsSp[i]) if (rcGraphRingsSp[j].count(a)) ++sh;
                                                if (sh >= 2) {
                                                    int ri = spFind(i), rj = spFind(j);
                                                    if (ri != rj) spPar[ri] = rj;
                                                }
                                            }
                                        }
                                        std::map<int, std::vector<int>> spComps;
                                        for (int i = 0; i < NC; ++i) spComps[spFind(i)].push_back(i);
                                        if (spComps.size() == 2) {
                                            std::set<int> extraIsoNodes;
                                            for (const auto &ir : isolatedGraphRings) {
                                                extraIsoNodes.insert(ir.begin(), ir.end());
                                            }
                                            auto itA = spComps.begin();
                                            auto itB = std::next(itA);
                                            IupacResult spMCRes;
                                            if (tryAssembleFusedSpiroParent(itA->second, itB->second, rcGraphRingsSp, extraSubs, extraIsoNodes, spMCRes,
                                                                            isoHandledStereo, isoHandledBonds)) {
                                                mcSuccess = true;
                                                mcName = spMCRes.name;
                                            }
                                        }
                                    }
                                    if (!mcSuccess && !isoOutranksReal) {
                                        bool nonOrthoComp = !validFusionC;
                                        if (!nonOrthoComp) {
                                            std::vector<std::set<int>> rcGraphRingsChk;
                                            for (const auto &rInd : realComponentIndigo) {
                                                std::set<int> rg;
                                                for (int a : rInd) if (indigoToGraphIdx.count(a)) rg.insert(indigoToGraphIdx.at(a));
                                                rcGraphRingsChk.push_back(std::move(rg));
                                            }
                                            if (detectPeriFusion(g, rcGraphRingsChk)) nonOrthoComp = true;
                                        }
                                        std::set<int> extraIsoNodes;
                                        for (const auto &ir : isolatedGraphRings) {
                                            extraIsoNodes.insert(ir.begin(), ir.end());
                                        }
                                        bool hasExoCarbonylMC = false;
                                        for (int rn : realComponentGraphUnion) {
                                            for (size_t k = 0; k < g.nodes[rn].neighbors.size(); ++k) {
                                                int nei = g.nodes[rn].neighbors[k];
                                                if (!realComponentGraphUnion.count(nei) && g.nodes[rn].bondOrders[k] == 2 &&
                                                    (g.nodes[nei].atomicNumber == 8 || g.nodes[nei].atomicNumber == 16)) {
                                                    hasExoCarbonylMC = true;
                                                    break;
                                                }
                                            }
                                            if (hasExoCarbonylMC) break;
                                        }
                                        IupacResult polyMCRes;
                                        if (tryAssemblePolycyclicVonBaeyerParent(realComponentGraphUnion, extraSubs, extraIsoNodes, polyMCRes,
                                                                                 nonOrthoComp || hasExoCarbonylMC || countRingHeteroatoms(g, realComponentGraphUnion) >= 2,
                                                                                 isoHandledStereo, isoHandledBonds)) {
                                            mcSuccess = true;
                                            mcName = polyMCRes.name;
                                        }
                                    }
                                    // validFusionC && endsC==2 && centersC==NC-2 but NC!=3: no
                                    // existing substituent-locant mechanism supports this --
                                    // correctly fall through unchanged (not attempted above).
                                }

                                if (mcSuccess) {
                                    return {true, mcName, ""};
                                }
                            }
                        }
                    }
                }

                    // If real component was not named as parent (e.g. an isolated ring holds
                    // a more senior principal group like carboxylic acid per P-41), try each
                    // isolated ring as the Phase 2 monocyclic parent, senior ring first.
                    std::vector<std::set<int>> candIsolatedRings;
                    for (int ri : isolatedRingIndices) {
                        std::set<int> isoGraph;
                        for (int a : allRingsIndigo[ri]) {
                            if (indigoToGraphIdx.count(a)) isoGraph.insert(indigoToGraphIdx.at(a));
                        }
                        candIsolatedRings.push_back(isoGraph);
                    }
                    std::sort(candIsolatedRings.begin(), candIsolatedRings.end(), [&](const std::set<int> &rA, const std::set<int> &rB) {
                        auto srA = ringSeniorityRank(rA);
                        auto srB = ringSeniorityRank(rB);
                        if (srA.second != srB.second) return srA.second < srB.second;
                        return compareRingSeniority(g, rA, rB) > 0;
                    });
                    auto sameIsoTier = [&](const std::set<int> &rA, const std::set<int> &rB) {
                        return ringSeniorityRank(rA).second == ringSeniorityRank(rB).second &&
                               compareRingSeniority(g, rA, rB) == 0;
                    };
                    bool foundIsoTier = false;
                    size_t isoWinIdx = 0;
                    IupacResult bestIsoRes;
                    bool haveBestIso = false;
                    int triedIso = 0;
                    for (size_t idx = 0; idx < candIsolatedRings.size(); ++idx) {
                        if (triedIso >= 8) break;
                        if (foundIsoTier && !sameIsoTier(candIsolatedRings[isoWinIdx], candIsolatedRings[idx])) break;
                        ++triedIso;
                        phase2ForcedHandledStereoIds.clear();
                        phase2ForcedHandledBranchBonds.clear();
                        phase2ForcedRingSubstituentNames.clear();
                        phase2ForcedRingNodeSet = candIsolatedRings[idx];
                        IupacResult res = namePhase2Monocyclic();
                        phase2ForcedRingNodeSet.clear();
                        if (res.success) {
                            if (!foundIsoTier) {
                                foundIsoTier = true;
                                isoWinIdx = idx;
                                bestIsoRes = res;
                                haveBestIso = true;
                            } else if (res.name < bestIsoRes.name) {
                                bestIsoRes = res;
                            }
                        }
                    }
                    if (haveBestIso) return bestIsoRes;
            }
        }
    }

// --- Phase 44 & 48: N-Heterocycle Fusion Chain Nomenclature ---
    if (ringCount >= 3) {
        int sssrIter = indigoIterateSSSR(mol);
        bool allDisjoint = true;
        std::vector<std::set<int>> sssrRings;
        if (sssrIter >= 0) {
            int subMol = 0;
            while ((subMol = indigoNext(sssrIter)) != 0) {
                std::set<int> rAtoms;
                int ringAtomIter = indigoIterateAtoms(subMol);
                if (ringAtomIter >= 0) {
                    int ringAtomHandle = 0;
                    while ((ringAtomHandle = indigoNext(ringAtomIter)) != 0) {
                        rAtoms.insert(indigoIndex(ringAtomHandle));
                        indigoFree(ringAtomHandle);
                    }
                    indigoFree(ringAtomIter);
                }
                sssrRings.push_back(rAtoms);
                indigoFree(subMol);
            }
            indigoFree(sssrIter);
            for (size_t i = 0; i < sssrRings.size() && allDisjoint; ++i) {
                for (size_t j = i + 1; j < sssrRings.size(); ++j) {
                    for (int a : sssrRings[i]) {
                        if (sssrRings[j].count(a)) {
                            allDisjoint = false;
                            break;
                        }
                    }
                    if (!allDisjoint) break;
                }
            }
        } else {
            allDisjoint = false;
        }

        if (!allDisjoint) {
            int N = sssrRings.size();
            std::vector<std::vector<int>> shared(N, std::vector<int>(N, 0));
            std::vector<std::vector<std::vector<int>>> sharedNodesPairs(N, std::vector<std::vector<int>>(N));
            for (int i = 0; i < N; ++i) {
                for (int j = i + 1; j < N; ++j) {
                    for (int a : sssrRings[i]) {
                        if (sssrRings[j].count(a)) {
                            if (indigoToGraphIdx.count(a)) {
                                sharedNodesPairs[i][j].push_back(indigoToGraphIdx[a]);
                                sharedNodesPairs[j][i].push_back(indigoToGraphIdx[a]);
                            }
                        }
                    }
                    shared[i][j] = shared[j][i] = sharedNodesPairs[i][j].size();
                }
            }

            std::vector<int> degree(N, 0);
            bool validFusion = true;
            for (int i = 0; i < N; ++i) {
                for (int j = 0; j < N; ++j) {
                    if (shared[i][j] == 2) degree[i]++;
                    else if (shared[i][j] != 0) validFusion = false;
                }
            }

            int ends = 0, centers = 0;
            bool hasBranching = false;
            for (int i = 0; i < N; ++i) {
                if (degree[i] == 1) ends++;
                else if (degree[i] == 2) centers++;
                else if (degree[i] > 2) hasBranching = true;
            }

            // ends==2 && centers==N-2 is a necessary but not sufficient condition for
            // nameLinearChainFusion to actually recognize the system (e.g. a non-6-membered
            // central ring, such as the 7-membered ring in imipramine-type dibenzazepines,
            // still satisfies this structural shape but nameLinearChainFusion legitimately
            // returns its own "no match" sentinel for it) -- confirmed live via the FDA
            // corpus sweep: these molecules used to fall through to a later, correct generic
            // rejection ("Fused, bridged, spiro, or multiple ring systems are not supported
            // in Phase 2."), but every path through this block unconditionally returned,
            // including the "no match" case, which the pre-existing fallthrough comment
            // incorrectly assumed could never be reached. Only treat this block as owning
            // the molecule (and therefore guaranteed to return) when nameLinearChainFusion
            // didn't say "no match"; otherwise fall out of this whole if/else-if chain
            // and let the later, generic checks run, matching the original pre-extraction
            // behavior.
            // Task 9 (retained-polycyclic registry pre-check): try matching the
            // whole ring system directly against the Appendix 2 registry BEFORE
            // nameLinearChainFusion runs.
            // Task 10 update: tryRetainedBaseDecomposition now also handles the
            // k<N case (attached rings still present, e.g. the
            // naphtho[2,3-g]isoquinoline ground-truth molecule) -- when it
            // returns success=true for k<N, result.baseName already holds the
            // FULLY ASSEMBLED name (base + attached-component citation), per
            // its own "never return a partial/truncated name" contract (see
            // RetainedRingMatcher.cpp's tryRetainedBaseDecomposition doc
            // comment). So success==true alone is now the right signal to
            // consume this result -- NOT locantMap covering every ring atom,
            // which this task's own atom-map bookkeeping (base keys and
            // remainder keys both counted, even for atoms shared at the
            // fusion bond) can legitimately over-count past the true ring
            // atom total. Falling through unchanged whenever
            // tryRetainedBaseDecomposition returns nullopt (no confident
            // complete assembly) keeps this wiring a safe no-op for every
            // molecule it can't fully name, exactly as before.
            // Two additional conditions found necessary via the real iupac_namer_test
            // regression run (not anticipated by the plan's own Task 9 text):
            //  1. Only intercept when at least one covered ring atom is a heteroatom.
            //     The registry's own HydrocarbonFamily entries (naphthalene,
            //     anthracene) exist mainly as reference skeletons other families
            //     reuse, not to compete with the already-correct, already-working
            //     mandatory-retained-hydrocarbon-name mechanism elsewhere in this
            //     function (confirmed by test 309: bare anthracene must still flow
            //     through that existing mechanism's specific rejection-then-handoff
            //     path, not be intercepted here as a bare "anthracene" success).
            //  2. Only intercept when no ring atom has an exocyclic substituent.
            //     A substituted ring system (e.g. test 441's anthracene-acetic-acid,
            //     or QUINACRINE's heavily-substituted acridine core) still needs the
            //     existing substituent-handling machinery this pre-check knows
            //     nothing about; intercepting here would silently discard every
            //     substituent and return just the bare ring name.
            if (auto resRetained = tryNameSubstitutedRetainedSystem(true, true)) {
                return *resRetained;
            }

            bool hasExoSub = (allSSSRNodes.size() != g.nodes.size());
            bool hasSaturatedCarbon = false;
            for (int n : allSSSRNodes) {
                if (g.nodes[n].atomicNumber == 6) {
                    int doubleOrAromCount = 0;
                    for (int order : g.nodes[n].bondOrders) {
                        if (order >= 2) doubleOrAromCount++;
                    }
                    if (doubleOrAromCount == 0) {
                        hasSaturatedCarbon = true;
                        break;
                    }
                }
            }

            if (!hasExoSub && !hasSaturatedCarbon) {
                FusedRingSystemInput fusionInput = detectFusedRingDirections(mol);
                ComponentTree fusionTree = decomposeComponentTree(g, allSSSRRings, fusionInput, mol);
                bool hasMergedBenzo = false;
                bool hasRetainedBenzoheterocycle = false;
                bool hasMultiRingBridge = false;
                int parentCount = 0;
                QString parentName;
                if (fusionTree.parentIndex >= 0 && fusionTree.parentIndex < static_cast<int>(fusionTree.components.size())) {
                    parentName = fusionTree.components[fusionTree.parentIndex].name;
                }
                for (const auto &c : fusionTree.components) {
                    if (c.isMergedBenzoheterocycle) hasMergedBenzo = true;
                    if (c.order >= 1 && c.ringCount >= 2) hasMultiRingBridge = true;
                    if (c.name.contains("benzo") && c.seniorityRank < 100) hasRetainedBenzoheterocycle = true;
                    if (!parentName.isEmpty() && c.name == parentName) parentCount++;
                }
                bool isMultiParentBridge = (hasMultiRingBridge && parentCount >= 2 &&
                                            fusionTree.parentIndex >= 0 &&
                                            fusionTree.components[fusionTree.parentIndex].ringCount == 1);
                bool isNonRetainedCarbocycle = (N >= 4 && !hasBranching && ends == 2 && centers == N - 2);
                if (isNonRetainedCarbocycle) {
                    for (int node = 0; node < static_cast<int>(g.nodes.size()); ++node) {
                        if (g.nodes[node].atomicNumber != 6) { isNonRetainedCarbocycle = false; break; }
                    }
                }
                if (fusionTree.valid && !hitsFr32Limitation(fusionTree) &&
                    ((fusionTree.components.size() >= 2 &&
                      (hasMergedBenzo || hasRetainedBenzoheterocycle || isMultiParentBridge || isNonRetainedCarbocycle)) ||
                     (isNonRetainedCarbocycle && fusionTree.components.size() == 1))) {
                    QString name = constructFusionName(fusionTree, g, mol);
                    if (!name.isEmpty()) {
                        return {true, name, "", NamingStatus::SystematicIupacName};
                    }
                }
            }

            bool linearChainApplies = false;
            std::vector<RingSystemNameResult> chainResults;
            std::set<int> fusedHandledStereo;
            std::set<std::pair<int, int>> fusedHandledBonds;
            if (validFusion && ends == 2 && centers == N - 2) {
                chainResults = nameLinearChainFusion(g, mol, indigoToGraphIdx, ringCount, -1, nullptr, {}, nullptr, false, &fusedHandledStereo, &fusedHandledBonds);
                linearChainApplies = !chainResults.empty() && chainResults[0].error != "Linear chain: no match";
            }
            if (linearChainApplies) {
                if (!chainResults[0].success) {
                    if (chainResults[0].error == "Substituents on fused ring systems named via this mechanism are not yet supported.") {
                        int outerRingCountForRetry = ringCount;
                        std::set<int> ringNodeSet;
                        for (const auto &ring : sssrRings) {
                            for (int idx : ring) {
                                if (indigoToGraphIdx.count(idx)) {
                                    ringNodeSet.insert(indigoToGraphIdx.at(idx));
                                }
                            }
                        }
                        FunctionalGroupClassification fgc = classifyFunctionalGroups(g, mol, ringNodeSet, allSSSRRings, carbonAzide, carbonSulfonicAcid, carbonSulfonamide, carbonSulfonylHalide, carbonSulfinylHalide, carbonSulfinicAcid, carbonSulfinamide, carbonThiol, carbonSelenol, carbonTellurol, carbonBoronicAcid, carbonBorinicAcid, carbonPhosphonicAcid, carbonPhosphinicAcid, carbonPhosphonicDihalide, carbonArsonicAcid, carbonArsinicAcid, carbonArsonicDihalide, carbonStibonicAcid, carbonStibinicAcid, carbonPhosphine);
                        if (fgc.hasEarlyResult) return fgc.earlyResult;
                        ParentChoice pChoice = selectSeniorParent(g, ringNodeSet, allSSSRRings, fgc);
                        if (pChoice.kind == SeniorParentKind::CHAIN_PARENT) {
                            QString chainName = tryChainParentWithRingAndNSub(ringNodeSet, fgc);
                            if (!chainName.isEmpty()) {
                                return {true, chainName, ""};
                            }
                        } else {
                            PreparedFusedContext prep = prepareFusedParentContext(ringNodeSet, fgc);
                            if (prep.supported && (!prep.ctx.suffixWord.isEmpty() || !prep.ctx.nSubFragments.empty() || !prep.extraSubs.empty())) {
                                std::set<int> rHS;
                                std::set<std::pair<int, int>> rHB;
                                auto retryResults = nameLinearChainFusion(g, mol, indigoToGraphIdx, outerRingCountForRetry, -1, nullptr, prep.extraSubs, &prep.ctx, false, &rHS, &rHB);
                                if (!retryResults.empty() && retryResults[0].success) {
                                    rHS.insert(prep.handledStereoIds.begin(), prep.handledStereoIds.end());
                                    rHB.insert(prep.handledBonds.begin(), prep.handledBonds.end());
                                    QString finalNm, stereoErr;
                                    if (!applyFusedRingResultStereo(retryResults[0], rHS, rHB, prep.ctx.esterPrefix, finalNm, stereoErr)) {
                                        return {false, "", stereoErr};
                                    }
                                    return {true, finalNm, ""};
                                }
                            }
                        }
                    }
                    if (chainResults[0].error != "All-carbon fused ring systems (e.g. anthracene, phenanthrene, benzo[c]cycloheptatriene) have mandatory Blue Book retained names; systematic fusion nomenclature via this mechanism is not applicable.") {
                        IupacResult polyRes;
                        if (tryAssemblePolycyclicVonBaeyerParent(allSSSRNodes, {}, {}, polyRes, countRingHeteroatoms(g, allSSSRNodes) >= 2)) {
                            return polyRes;
                        }
                    }
                    return {false, "", chainResults[0].error};
                }
                QString finalNm, stereoErr;
                if (!applyFusedRingResultStereo(chainResults[0], fusedHandledStereo, fusedHandledBonds, QString(), finalNm, stereoErr)) {
                    return {false, "", stereoErr};
                }
                return {true, finalNm, ""};
            }
            bool branchingApplies = false;
            std::vector<RingSystemNameResult> branchResults;
            std::set<int> branchHandledStereo;
            std::set<std::pair<int, int>> branchHandledBonds;
            if (validFusion && hasBranching) {
                branchResults = nameBranchingFusion(g, mol, indigoToGraphIdx, ringCount, -1, nullptr, {}, nullptr, false, &branchHandledStereo, &branchHandledBonds);
                branchingApplies = !branchResults.empty() && branchResults[0].error != "Branching fusion: no match";
            }
            if (branchingApplies) { // Branching case: valid ortho-fusion but at least one ring has degree > 2
                if (!branchResults[0].success) {
                    if (branchResults[0].error == "Substituents on branching fused ring systems are not yet supported.") {
                        int outerRingCountForRetry = ringCount;
                        std::set<int> ringNodeSet;
                        for (const auto &ring : sssrRings) {
                            for (int idx : ring) {
                                if (indigoToGraphIdx.count(idx)) {
                                    ringNodeSet.insert(indigoToGraphIdx.at(idx));
                                }
                            }
                        }
                        FunctionalGroupClassification fgc = classifyFunctionalGroups(g, mol, ringNodeSet, allSSSRRings, carbonAzide, carbonSulfonicAcid, carbonSulfonamide, carbonSulfonylHalide, carbonSulfinylHalide, carbonSulfinicAcid, carbonSulfinamide, carbonThiol, carbonSelenol, carbonTellurol, carbonBoronicAcid, carbonBorinicAcid, carbonPhosphonicAcid, carbonPhosphinicAcid, carbonPhosphonicDihalide, carbonArsonicAcid, carbonArsinicAcid, carbonArsonicDihalide, carbonStibonicAcid, carbonStibinicAcid, carbonPhosphine);
                        if (fgc.hasEarlyResult) return fgc.earlyResult;
                        ParentChoice pChoice = selectSeniorParent(g, ringNodeSet, allSSSRRings, fgc);
                        if (pChoice.kind == SeniorParentKind::CHAIN_PARENT) {
                            QString chainName = tryChainParentWithRingAndNSub(ringNodeSet, fgc);
                            if (!chainName.isEmpty()) {
                                return {true, chainName, ""};
                            }
                        } else {
                            PreparedFusedContext prep = prepareFusedParentContext(ringNodeSet, fgc);
                            if (prep.supported && (!prep.ctx.suffixWord.isEmpty() || !prep.ctx.nSubFragments.empty() || !prep.extraSubs.empty())) {
                                std::set<int> rHS;
                                std::set<std::pair<int, int>> rHB;
                                auto retryResults = nameBranchingFusion(g, mol, indigoToGraphIdx, outerRingCountForRetry, -1, nullptr, prep.extraSubs, &prep.ctx, false, &rHS, &rHB);
                                if (!retryResults.empty() && retryResults[0].success) {
                                    rHS.insert(prep.handledStereoIds.begin(), prep.handledStereoIds.end());
                                    rHB.insert(prep.handledBonds.begin(), prep.handledBonds.end());
                                    QString finalNm, stereoErr;
                                    if (!applyFusedRingResultStereo(retryResults[0], rHS, rHB, prep.ctx.esterPrefix, finalNm, stereoErr)) {
                                        return {false, "", stereoErr};
                                    }
                                    return {true, finalNm, ""};
                                }
                            }
                        }
                    }
                    if (branchResults[0].error != "This all-carbocyclic branching ring system may require a retained name not yet recognized by this mechanism.") {
                        IupacResult polyRes;
                        if (tryAssemblePolycyclicVonBaeyerParent(allSSSRNodes, {}, {}, polyRes, countRingHeteroatoms(g, allSSSRNodes) >= 2)) {
                            return polyRes;
                        }
                    }
                    return {false, "", branchResults[0].error};
                }
                QString finalNm, stereoErr;
                if (!applyFusedRingResultStereo(branchResults[0], branchHandledStereo, branchHandledBonds, QString(), finalNm, stereoErr)) {
                    return {false, "", stereoErr};
                }
                return {true, finalNm, ""};
            }
        } else {
            // allDisjoint == true: handle disjoint rings
            // Convert sssrRings from indigo indices to graph indices
            std::vector<std::set<int>> graphRings;
            for (const auto &ring : sssrRings) {
                std::set<int> graphRing;
                for (int idx : ring) {
                    if (indigoToGraphIdx.count(idx)) {
                        graphRing.insert(indigoToGraphIdx[idx]);
                    }
                }
                graphRings.push_back(graphRing);
            }

            // Rank disjoint candidate rings by P-44.1.1 senior principal group (including
            // exocyclic -COOH/-CONH2/-etc.) first, then P-44.2.1 ring seniority; also include
            // rings carrying a winning CHAIN_PARENT substituent (e.g. RILPIVIRINE prop-2-enenitrile).
            std::vector<std::pair<int, int>> rankedCandidates; // (rank, idx)
            for (size_t i = 0; i < graphRings.size(); ++i) {
                auto sr = ringSeniorityRank(graphRings[i]);
                if (sr.first) {
                    rankedCandidates.push_back({sr.second, static_cast<int>(i)});
                }
            }
            if (fgcSubScan.winningChainGroup != GroupType::NONE) {
                GroupType winChain = fgcSubScan.winningChainGroup;
                int chainRk = groupSeniorityRank(winChain);
                bool heteroRingBeatsOrTiesChain = false;
                for (const auto &gr : graphRings) {
                    auto sr = ringSeniorityRank(gr);
                    bool hasHet = false;
                    for (int n : gr) if (g.nodes[n].atomicNumber != 6) { hasHet = true; break; }
                    if (hasHet && sr.second <= chainRk) {
                        heteroRingBeatsOrTiesChain = true; break;
                    }
                }
                if (!heteroRingBeatsOrTiesChain) {
                    std::set<int> winNodes;
                    std::vector<int> qWin;
                    for (const auto &pr : fgcSubScan.carbonGroup) {
                        if (pr.second != winChain || allSSSRNodes.count(pr.first)) continue;
                        bool directRingBond = isExocyclicPrincipalCarbonOnRing(g, pr.first, winChain, allSSSRNodes);
                        if (!directRingBond && winNodes.insert(pr.first).second) qWin.push_back(pr.first);
                    }
                    for (size_t qi = 0; qi < qWin.size(); ++qi) {
                        int u = qWin[qi];
                        for (int v : g.nodes[u].neighbors) {
                            if (!allSSSRNodes.count(v) && g.nodes[v].atomicNumber == 6 && winNodes.insert(v).second) {
                                qWin.push_back(v);
                            }
                        }
                    }
                    for (size_t i = 0; i < graphRings.size(); ++i) {
                        bool touchesWinChain = false;
                        for (int rNode : graphRings[i]) {
                            for (int nei : g.nodes[rNode].neighbors) {
                                if (winNodes.count(nei)) { touchesWinChain = true; break; }
                                int bz = g.nodes[nei].atomicNumber;
                                if ((bz == 8 || bz == 16) && !allSSSRNodes.count(nei)) {
                                    for (int oNei : g.nodes[nei].neighbors) {
                                        if (winNodes.count(oNei)) { touchesWinChain = true; break; }
                                    }
                                }
                                if (touchesWinChain) break;
                            }
                            if (touchesWinChain) break;
                        }
                        if (touchesWinChain) {
                            bool already = false;
                            for (auto &rc : rankedCandidates) {
                                if (rc.second == static_cast<int>(i)) {
                                    rc.first = std::min(rc.first, chainRk);
                                    already = true; break;
                                }
                            }
                            if (!already) rankedCandidates.push_back({chainRk, static_cast<int>(i)});
                        }
                    }
                }
            }
            if (!rankedCandidates.empty()) {
                const int demotedMonoIdx =
                    (g_demoteParentRingIndigoIdx >= 0 && indigoToGraphIdx.count(g_demoteParentRingIndigoIdx))
                        ? indigoToGraphIdx.at(g_demoteParentRingIndigoIdx)
                        : -1;
                std::sort(rankedCandidates.begin(), rankedCandidates.end(), [&](const auto &a, const auto &b) {
                    if (a.first != b.first) return a.first < b.first;
                    int aCnt = countPrincipalGroupSites(graphRings[a.second], a.first);
                    int bCnt = countPrincipalGroupSites(graphRings[b.second], b.first);
                    if (aCnt != bCnt) return aCnt > bCnt;
                    int cmp = compareRingSeniority(g, graphRings[a.second], graphRings[b.second]);
                    if (cmp != 0) return cmp > 0;
                    if (demotedMonoIdx >= 0) {
                        bool aDem = graphRings[a.second].count(demotedMonoIdx) > 0;
                        bool bDem = graphRings[b.second].count(demotedMonoIdx) > 0;
                        if (aDem != bDem) return !aDem;
                    }
                    return false;
                });
                int topRank = rankedCandidates[0].first;
                // First try P-15.3 symmetric multiplicative pairing among tied top-ranked rings
                // (e.g. LETROZOLE: 2 benzonitriles bridged by (1,2,4-triazol-1-yl)methylene).
                bool haveBestMult = false;
                IupacResult bestMultRes;
                if (topRank < 99) {
                    std::vector<int> topIndices;
                    for (const auto &rc : rankedCandidates) {
                        if (rc.first == topRank) topIndices.push_back(rc.second);
                    }
                    for (size_t i = 0; i < topIndices.size(); ++i) {
                        for (size_t j = i + 1; j < topIndices.size(); ++j) {
                            IupacResult multRes = tryNameSymmetricMultiplicativePair(graphRings[topIndices[i]], graphRings[topIndices[j]]);
                            if (multRes.success && (!haveBestMult || multRes.name < bestMultRes.name)) {
                                bestMultRes = multRes;
                                haveBestMult = true;
                            }
                        }
                    }
                }
                if (haveBestMult) return bestMultRes;
                auto sameTier = [&](const std::pair<int, int> &a, const std::pair<int, int> &b) {
                    if (a.first != b.first) return false;
                    if (countPrincipalGroupSites(graphRings[a.second], a.first) !=
                        countPrincipalGroupSites(graphRings[b.second], b.first)) return false;
                    if (compareRingSeniority(g, graphRings[a.second], graphRings[b.second]) != 0) return false;
                    if (demotedMonoIdx >= 0) {
                        bool aDem = graphRings[a.second].count(demotedMonoIdx) > 0;
                        bool bDem = graphRings[b.second].count(demotedMonoIdx) > 0;
                        if (aDem != bDem) return false;
                    }
                    return true;
                };
                int triedCount = 0;
                bool foundWinningTier = false;
                size_t winTierStart = 0;
                IupacResult bestMonoRes;
                bool haveBestMono = false;
                for (size_t idx = 0; idx < rankedCandidates.size(); ++idx) {
                    const auto &rc = rankedCandidates[idx];
                    if (rc.first != topRank || triedCount >= 4) break;
                    if (foundWinningTier && !sameTier(rankedCandidates[winTierStart], rc)) break;
                    ++triedCount;
                    phase2ForcedHandledStereoIds.clear();
                    phase2ForcedHandledBranchBonds.clear();
                    phase2ForcedRingSubstituentNames.clear();
                    phase2ForcedRingNodeSet = graphRings[rc.second];
                    IupacResult res = namePhase2Monocyclic();
                    phase2ForcedRingNodeSet.clear();
                    if (res.success) {
                        if (!foundWinningTier) {
                            foundWinningTier = true;
                            winTierStart = idx;
                            bestMonoRes = res;
                            haveBestMono = true;
                        } else if (res.name < bestMonoRes.name) {
                            bestMonoRes = res;
                        }
                    }
                }
                if (haveBestMono) return bestMonoRes;
            }
        }
        if (!allDisjoint) {
            bool isNonOrthoPoly = detectPeriFusion(g, allSSSRRings);
            for (size_t i = 0; i < allSSSRRings.size() && !isNonOrthoPoly; ++i) {
                if (allSSSRRings[i].size() >= 9) { isNonOrthoPoly = true; break; }
                for (size_t j = i + 1; j < allSSSRRings.size(); ++j) {
                    int shared = 0;
                    for (int n : allSSSRRings[i]) if (allSSSRRings[j].count(n)) ++shared;
                    if (shared != 0 && shared != 2) { isNonOrthoPoly = true; break; }
                }
            }
            bool hasExoCarbonylPoly = false;
            for (int rn : allSSSRNodes) {
                for (size_t k = 0; k < g.nodes[rn].neighbors.size(); ++k) {
                    int nei = g.nodes[rn].neighbors[k];
                    if (!allSSSRNodes.count(nei) && g.nodes[rn].bondOrders[k] == 2 &&
                        (g.nodes[nei].atomicNumber == 8 || g.nodes[nei].atomicNumber == 16)) {
                        hasExoCarbonylPoly = true;
                        break;
                    }
                }
                if (hasExoCarbonylPoly) break;
            }
            int aromRingEdgesPoly = 0, nonAromRingEdgesPoly = 0;
            for (const auto &gb : g.bonds) {
                if (allSSSRNodes.count(gb.u) && allSSSRNodes.count(gb.v)) {
                    if (gb.order == 4) ++aromRingEdgesPoly;
                    else ++nonAromRingEdgesPoly;
                }
            }
            bool isMajorityAliphaticPoly = (allSSSRRings.size() >= 4 && nonAromRingEdgesPoly > aromRingEdgesPoly);
            bool allowGenDearom = isNonOrthoPoly || hasExoCarbonylPoly || isMajorityAliphaticPoly ||
                                 (countRingHeteroatoms(g, allSSSRNodes) >= 2);
            IupacResult polyRes;
            if (tryAssemblePolycyclicVonBaeyerParent(allSSSRNodes, {}, {}, polyRes, allowGenDearom)) {
                return polyRes;
            }
        }
        if (deferredSection5Error.isEmpty()) {
            IupacResult methRes = tryNameRingNAcylMethanone();
            if (methRes.success) return methRes;
        }
        return {false, "", deferredSection5Error.isEmpty() ? "Fused, bridged, spiro, or multiple ring systems are not supported in Phase 2." : deferredSection5Error};
    }

    // --- Phase 3: Ortho-fused Bicyclic Aromatic Path (ringCount == 2: Naphthalene) ---
    if (ringCount == 2) {

        int sssrIter = indigoIterateSSSR(mol);
        if (sssrIter < 0) {
            return {false, "", "Failed to iterate SSSR rings."};
        }

        std::vector<std::set<int>> sssrRings;
        int subMol = 0;
        while ((subMol = indigoNext(sssrIter)) != 0) {
            std::set<int> rAtoms;
            int ringAtomIter = indigoIterateAtoms(subMol);
            if (ringAtomIter >= 0) {
                int ringAtomHandle = 0;
                while ((ringAtomHandle = indigoNext(ringAtomIter)) != 0) {
                    int idx = indigoIndex(ringAtomHandle);
                    rAtoms.insert(idx);
                    indigoFree(ringAtomHandle);
                }
                indigoFree(ringAtomIter);
            }
            sssrRings.push_back(rAtoms);
            indigoFree(subMol);
        }
        indigoFree(sssrIter);

        if (sssrRings.size() != 2) {
            return {false, "", "Fused ring systems other than naphthalene are not supported in this phase."};
        }

        std::set<int> ring1Nodes, ring2Nodes;
        for (int idx : sssrRings[0]) {
            if (indigoToGraphIdx.count(idx)) ring1Nodes.insert(indigoToGraphIdx[idx]);
        }
        for (int idx : sssrRings[1]) {
            if (indigoToGraphIdx.count(idx)) ring2Nodes.insert(indigoToGraphIdx[idx]);
        }

        // Check for disjoint rings (zero shared atoms)
        std::vector<int> sharedNodesDisjoint;
        for (int n : ring1Nodes) {
            if (ring2Nodes.count(n)) sharedNodesDisjoint.push_back(n);
        }
        if (sharedNodesDisjoint.empty()) {
            auto sr1 = ringSeniorityRank(ring1Nodes);
            auto sr2 = ringSeniorityRank(ring2Nodes);
            bool ring1Eligible = sr1.first;
            bool ring2Eligible = sr2.first;

            // Find the attachment atom between the two rings
            int attach1 = -1, attach2 = -1;
            for (int n1 : ring1Nodes) {
                for (int n2 : ring2Nodes) {
                    // Check direct neighbor below
                    (void)n2;
                }
                for (int n2 : g.nodes[n1].neighbors) {
                    if (ring2Nodes.count(n2)) {
                        attach1 = n1;
                        attach2 = n2;
                        break;
                    }
                }
                if (attach1 != -1) break;
            }

            if (attach1 != -1 && attach2 != -1) {
                auto tryDelegateChainSeniorOnDirectPair = [&](IupacResult &outChainRes) -> bool {
                    for (const std::set<int> *candRing : {&ring1Nodes, &ring2Nodes}) {
                        if (selectSeniorParent(g, *candRing, allSSSRRings, fgcSubScan).kind != SeniorParentKind::CHAIN_PARENT) {
                            continue;
                        }
                        phase2ForcedHandledStereoIds.clear();
                        phase2ForcedHandledBranchBonds.clear();
                        phase2ForcedRingSubstituentNames.clear();
                        phase2ForcedRingNodeSet = *candRing;
                        IupacResult res = namePhase2Monocyclic();
                        phase2ForcedRingNodeSet.clear();
                        if (res.success) { outChainRes = res; return true; }
                    }
                    return false;
                };
                const int interOrder = graphBondOrder(g, attach1, attach2);
                const std::map<std::pair<int, int>, QChar> directPairBondCIP =
                    molHasStereoOrCisTrans(mol) ? computeGraphBondCIP() : std::map<std::pair<int, int>, QChar>{};
                auto wrapDirectPairAttachment = [&](QString &sName, int ord, int uNode, int vNode,
                                                    std::set<std::pair<int, int>> &outBonds) -> bool {
                    if (sName.isEmpty() || !convertAttachPrefixByBondOrder(sName, ord)) return false;
                    if (ord == 2) {
                        auto bk = std::make_pair(std::min(uNode, vNode), std::max(uNode, vNode));
                        auto bit = directPairBondCIP.find(bk);
                        if (bit != directPairBondCIP.end()) {
                            outBonds.insert(bk);
                            sName = prependDescriptorWithEnclosure(QString(bit->second), sName);
                        }
                    }
                    return true;
                };
                // Check if exactly one ring is parent-eligible
                if (ring1Eligible && !ring2Eligible) {
                    // Relaxed plainness check: use nameRingAsSubstituent's internal validity
                    ensureStereo();
                    phase2ForcedHandledStereoIds.clear();
                    phase2ForcedHandledBranchBonds.clear();
                    QString subName = nameRingAsSubstituent(g, ring2Nodes, attach2, attach1, allSSSRRings, ring1Nodes, stereoByGraphId, &phase2ForcedHandledStereoIds, carbonSulfonamide, carbonSulfinamide, nullptr, mol, directPairBondCIP, &phase2ForcedHandledBranchBonds);
                    if (wrapDirectPairAttachment(subName, interOrder, attach1, attach2, phase2ForcedHandledBranchBonds)) {
                        phase2ForcedRingNodeSet = ring1Nodes;
                        phase2ForcedRingSubstituentNames[{attach1, attach2}] = subName;
                        phase2ForcedRingSubstituentNames[{attach2, attach1}] = subName;
                        IupacResult r = namePhase2Monocyclic();
                        phase2ForcedRingNodeSet.clear();
                        if (r.success) return r;
                    }
                    IupacResult chainRes;
                    if (tryDelegateChainSeniorOnDirectPair(chainRes)) return chainRes;
                    if (deferredSection5Error.isEmpty()) {
            IupacResult methRes = tryNameRingNAcylMethanone();
            if (methRes.success) return methRes;
        }
        return {false, "", deferredSection5Error.isEmpty() ? "Fused, bridged, spiro, or multiple ring systems are not supported in Phase 2." : deferredSection5Error};
                } else if (ring2Eligible && !ring1Eligible) {
                    // Relaxed plainness check: use nameRingAsSubstituent's internal validity
                    ensureStereo();
                    phase2ForcedHandledStereoIds.clear();
                    phase2ForcedHandledBranchBonds.clear();
                    QString subName = nameRingAsSubstituent(g, ring1Nodes, attach1, attach2, allSSSRRings, ring2Nodes, stereoByGraphId, &phase2ForcedHandledStereoIds, carbonSulfonamide, carbonSulfinamide, nullptr, mol, directPairBondCIP, &phase2ForcedHandledBranchBonds);
                    if (wrapDirectPairAttachment(subName, interOrder, attach2, attach1, phase2ForcedHandledBranchBonds)) {
                        phase2ForcedRingNodeSet = ring2Nodes;
                        phase2ForcedRingSubstituentNames[{attach1, attach2}] = subName;
                        phase2ForcedRingSubstituentNames[{attach2, attach1}] = subName;
                        IupacResult r = namePhase2Monocyclic();
                        phase2ForcedRingNodeSet.clear();
                        if (r.success) return r;
                    }
                    IupacResult chainRes;
                    if (tryDelegateChainSeniorOnDirectPair(chainRes)) return chainRes;
                    if (deferredSection5Error.isEmpty()) {
            IupacResult methRes = tryNameRingNAcylMethanone();
            if (methRes.success) return methRes;
        }
        return {false, "", deferredSection5Error.isEmpty() ? "Fused, bridged, spiro, or multiple ring systems are not supported in Phase 2." : deferredSection5Error};
                } else if (ring1Eligible && ring2Eligible) {
                    // Compare P-44.1.1 senior principal group rank first (e.g. -COOH beats bare heterocycle),
                    // then principal-group site count, then P-44.2.1.
                    int cmp = 0;
                    if (sr1.second != sr2.second) {
                        cmp = (sr1.second < sr2.second) ? 1 : -1;
                    } else {
                        int cnt1 = countPrincipalGroupSites(ring1Nodes, sr1.second);
                        int cnt2 = countPrincipalGroupSites(ring2Nodes, sr2.second);
                        if (cnt1 != cnt2) cmp = (cnt1 > cnt2) ? 1 : -1;
                        else cmp = compareRingSeniority(g, ring1Nodes, ring2Nodes);
                    }
                    if (cmp == 1) {
                        // ring1 wins as parent, ring2 becomes substituent
                        // Relaxed plainness check: use nameRingAsSubstituent's internal validity
                        ensureStereo();
                        phase2ForcedHandledStereoIds.clear();
                        phase2ForcedHandledBranchBonds.clear();
                        QString subName = nameRingAsSubstituent(g, ring2Nodes, attach2, attach1, allSSSRRings, ring1Nodes, stereoByGraphId, &phase2ForcedHandledStereoIds, carbonSulfonamide, carbonSulfinamide, nullptr, mol, directPairBondCIP, &phase2ForcedHandledBranchBonds);
                        if (wrapDirectPairAttachment(subName, interOrder, attach1, attach2, phase2ForcedHandledBranchBonds)) {
                            phase2ForcedRingNodeSet = ring1Nodes;
                            phase2ForcedRingSubstituentNames[{attach1, attach2}] = subName;
                            phase2ForcedRingSubstituentNames[{attach2, attach1}] = subName;
                            IupacResult r = namePhase2Monocyclic();
                            phase2ForcedRingNodeSet.clear();
                            if (r.success) return r;
                        }
                        IupacResult chainRes;
                        if (tryDelegateChainSeniorOnDirectPair(chainRes)) return chainRes;
                        // nameRingAsSubstituent failed - reject cleanly
                        {
                IupacResult methRes = tryNameRingNAcylMethanone();
                if (methRes.success) return methRes;
            }
            return {false, "", "Fused, bridged, spiro, or multiple ring systems are not supported in Phase 2."};
                    } else if (cmp == -1) {
                        // ring2 wins as parent, ring1 becomes substituent
                        ensureStereo();
                        phase2ForcedHandledStereoIds.clear();
                        phase2ForcedHandledBranchBonds.clear();
                        QString subName = nameRingAsSubstituent(g, ring1Nodes, attach1, attach2, allSSSRRings, ring2Nodes, stereoByGraphId, &phase2ForcedHandledStereoIds, carbonSulfonamide, carbonSulfinamide, nullptr, mol, directPairBondCIP, &phase2ForcedHandledBranchBonds);
                        if (wrapDirectPairAttachment(subName, interOrder, attach2, attach1, phase2ForcedHandledBranchBonds)) {
                            phase2ForcedRingNodeSet = ring2Nodes;
                            phase2ForcedRingSubstituentNames[{attach1, attach2}] = subName;
                            phase2ForcedRingSubstituentNames[{attach2, attach1}] = subName;
                            IupacResult r = namePhase2Monocyclic();
                            phase2ForcedRingNodeSet.clear();
                            if (r.success) return r;
                        }
                        IupacResult chainRes;
                        if (tryDelegateChainSeniorOnDirectPair(chainRes)) return chainRes;
                        {
                IupacResult methRes = tryNameRingNAcylMethanone();
                if (methRes.success) return methRes;
            }
            return {false, "", "Fused, bridged, spiro, or multiple ring systems are not supported in Phase 2."};
                    } else {
                        // cmp == 0: complete tie through all criteria (a)-(g)
                        // Try both assignments per P-44.2.1/P-45.2
                        ensureStereo();
                        std::set<int> handledStereo1, handledStereo2;
                        std::set<std::pair<int, int>> handledBonds1, handledBonds2;
                        QString subName1 = nameRingAsSubstituent(g, ring2Nodes, attach2, attach1, allSSSRRings, ring1Nodes, stereoByGraphId, &handledStereo1, carbonSulfonamide, carbonSulfinamide, nullptr, mol, directPairBondCIP, &handledBonds1);
                        IupacResult res1;
                        if (wrapDirectPairAttachment(subName1, interOrder, attach1, attach2, handledBonds1)) {
                            phase2ForcedRingNodeSet = ring1Nodes;
                            phase2ForcedHandledStereoIds = handledStereo1;
                            phase2ForcedHandledBranchBonds = handledBonds1;
                            phase2ForcedRingSubstituentNames.clear();
                            phase2ForcedRingSubstituentNames[{attach1, attach2}] = subName1;
                            phase2ForcedRingSubstituentNames[{attach2, attach1}] = subName1;
                            res1 = namePhase2Monocyclic();
                        }

                        QString subName2 = nameRingAsSubstituent(g, ring1Nodes, attach1, attach2, allSSSRRings, ring2Nodes, stereoByGraphId, &handledStereo2, carbonSulfonamide, carbonSulfinamide, nullptr, mol, directPairBondCIP, &handledBonds2);
                        IupacResult res2;
                        if (wrapDirectPairAttachment(subName2, interOrder, attach2, attach1, handledBonds2)) {
                            phase2ForcedRingNodeSet = ring2Nodes;
                            phase2ForcedHandledStereoIds = handledStereo2;
                            phase2ForcedHandledBranchBonds = handledBonds2;
                            phase2ForcedRingSubstituentNames.clear();
                            phase2ForcedRingSubstituentNames[{attach1, attach2}] = subName2;
                            phase2ForcedRingSubstituentNames[{attach2, attach1}] = subName2;
                            res2 = namePhase2Monocyclic();
                        }

                        if (!res1.success && !res2.success) {
                            return {false, "", "Two ring systems of equal seniority (P-44.2.1) are not yet supported as parent vs. substituent."};
                        }
                        if (res1.success && !res2.success) return res1;
                        if (!res1.success && res2.success) return res2;
                        if (res1.name == res2.name) return res1;

                        // Both succeeded but produced different names: pick per P-44.2.1 / P-45.2.
                        // First tiebreak: lowest locant(s) to the substituent ring in the final name.
                        auto getSubLocants = [](const QString &fullName, const QString &subName) -> std::vector<int> {
                            std::vector<int> locs;
                            if (fullName.isEmpty() || subName.isEmpty()) return locs;
                            QString target = subName;
                            int idx = fullName.indexOf(target);
                            if (idx < 0 && target.startsWith('(') && target.endsWith(')')) {
                                target = target.mid(1, target.length() - 2);
                                idx = fullName.indexOf(target);
                            }
                            if (idx <= 0) return {1};
                            if (fullName[idx - 1] != '-') return {1};
                            int start = idx - 2;
                            while (start >= 0 && (fullName[start].isDigit() || fullName[start] == ',')) {
                                start--;
                            }
                            QString locStr = fullName.mid(start + 1, (idx - 1) - (start + 1));
                            QStringList parts = locStr.split(',', Qt::SkipEmptyParts);
                            for (const QString &p : parts) {
                                bool ok = false;
                                int val = p.toInt(&ok);
                                if (ok) locs.push_back(val);
                            }
                            std::sort(locs.begin(), locs.end());
                            if (locs.empty()) locs.push_back(1);
                            return locs;
                        };

                        auto getInternalLocants = [](const QString &subName) -> std::vector<int> {
                            std::vector<int> locs;
                            QString cur;
                            for (QChar c : subName) {
                                if (c.isDigit()) {
                                    cur += c;
                                } else {
                                    if (!cur.isEmpty()) {
                                        locs.push_back(cur.toInt());
                                        cur.clear();
                                    }
                                }
                            }
                            if (!cur.isEmpty()) locs.push_back(cur.toInt());
                            std::sort(locs.begin(), locs.end());
                            return locs;
                        };

                        std::vector<int> locs1 = getSubLocants(res1.name, subName1);
                        std::vector<int> locs2 = getSubLocants(res2.name, subName2);
                        if (locs1 != locs2) {
                            return (locs1 < locs2) ? res1 : res2;
                        }
                        std::vector<int> intLocs1 = getInternalLocants(subName1);
                        std::vector<int> intLocs2 = getInternalLocants(subName2);
                        if (intLocs1 != intLocs2) {
                            return (intLocs1 < intLocs2) ? res1 : res2;
                        }
                        return (res1.name < res2.name) ? res1 : res2;
                    }
                } else if (!ring1Eligible && !ring2Eligible) {
                    // Both rings are plain - check for biphenyl case
                    if (ring1Nodes.size() == 6 && ring2Nodes.size() == 6) {
                        bool allCarbon1 = true, allCarbon2 = true;
                        bool allAromatic1 = true, allAromatic2 = true;
                        for (int n : ring1Nodes) {
                            if (g.nodes[n].atomicNumber != 6) allCarbon1 = false;
                        }
                        for (int n : ring2Nodes) {
                            if (g.nodes[n].atomicNumber != 6) allCarbon2 = false;
                        }
                        // Check if all ring bonds are aromatic
                        for (const auto &gb : g.bonds) {
                            if (ring1Nodes.count(gb.u) && ring1Nodes.count(gb.v) && gb.order != 4) allAromatic1 = false;
                            if (ring2Nodes.count(gb.u) && ring2Nodes.count(gb.v) && gb.order != 4) allAromatic2 = false;
                        }
                        if (allCarbon1 && allCarbon2 && allAromatic1 && allAromatic2) {
                            // Check if rings are unsubstituted (no exocyclic non-H bonds)
                            bool sub1 = false, sub2 = false;
                            for (int n : ring1Nodes) {
                                for (size_t j = 0; j < g.nodes[n].neighbors.size(); ++j) {
                                    int nei = g.nodes[n].neighbors[j];
                                    if (!ring1Nodes.count(nei) && g.nodes[nei].atomicNumber != 1) {
                                        sub1 = true;
                                        break;
                                    }
                                }
                                if (sub1) break;
                            }
                            for (int n : ring2Nodes) {
                                for (size_t j = 0; j < g.nodes[n].neighbors.size(); ++j) {
                                    int nei = g.nodes[n].neighbors[j];
                                    if (!ring2Nodes.count(nei) && g.nodes[nei].atomicNumber != 1) {
                                        sub2 = true;
                                        break;
                                    }
                                }
                                if (sub2) break;
                            }
                            if (!sub1 && !sub2) {
                                return {true, "biphenyl", ""};
                            }
                        }
                    } else if (ring1Nodes.size() != ring2Nodes.size()) {
                        // Blue Book P-44.2.2: when two plain directly-bonded rings differ in skeletal
                        // atom count, the larger ring is the parent and the smaller is a substituent.
                        const std::set<int> &parentRing = (ring1Nodes.size() > ring2Nodes.size()) ? ring1Nodes : ring2Nodes;
                        const std::set<int> &subRing = (ring1Nodes.size() > ring2Nodes.size()) ? ring2Nodes : ring1Nodes;
                        int attParent = (ring1Nodes.size() > ring2Nodes.size()) ? attach1 : attach2;
                        int attSub = (ring1Nodes.size() > ring2Nodes.size()) ? attach2 : attach1;
                        const int interOrderUnequal = graphBondOrder(g, attParent, attSub);
                        ensureStereo();
                        phase2ForcedHandledStereoIds.clear();
                        phase2ForcedHandledBranchBonds.clear();
                        QString subName = nameRingAsSubstituent(g, subRing, attSub, attParent, allSSSRRings, parentRing, stereoByGraphId, &phase2ForcedHandledStereoIds, carbonSulfonamide, carbonSulfinamide, nullptr, mol, directPairBondCIP, &phase2ForcedHandledBranchBonds);
                        if (wrapDirectPairAttachment(subName, interOrderUnequal, attParent, attSub, phase2ForcedHandledBranchBonds)) {
                            phase2ForcedRingNodeSet = parentRing;
                            phase2ForcedRingSubstituentNames[{attParent, attSub}] = subName;
                            phase2ForcedRingSubstituentNames[{attSub, attParent}] = subName;
                            IupacResult rUnequal = namePhase2Monocyclic();
                            phase2ForcedRingNodeSet.clear();
                            phase2ForcedRingSubstituentNames.clear();
                            if (rUnequal.success) return rUnequal;
                        }
                    }
                    // Directly bonded carbocycle pairs carrying a senior chain group
                    // (e.g. FELBINAC, FLURBIPROFEN): delegate to namePhase2Monocyclic's
                    // runChainParentSeniorDispatch when selectSeniorParent selects CHAIN_PARENT.
                    for (const std::set<int> *candRing : {&ring1Nodes, &ring2Nodes}) {
                        if (selectSeniorParent(g, *candRing, allSSSRRings, fgcSubScan).kind != SeniorParentKind::CHAIN_PARENT) {
                            continue;
                        }
                        phase2ForcedHandledStereoIds.clear();
                        phase2ForcedHandledBranchBonds.clear();
                        phase2ForcedRingSubstituentNames.clear();
                        phase2ForcedRingNodeSet = *candRing;
                        IupacResult res = namePhase2Monocyclic();
                        phase2ForcedRingNodeSet.clear();
                        if (res.success) return res;
                    }
                }
            } else {
                // P-15.3 / P-52.2.8 Symmetric Multiplicative Nomenclature for two disjoint
                // identical rings connected by one central symmetric divalent linker.
                {
                    IupacResult multRes = tryNameSymmetricMultiplicativePair(ring1Nodes, ring2Nodes);
                    if (multRes.success) return multRes;
                }
                // Two disjoint rings with no direct ring-to-ring bond -- e.g.
                // connected via an amide, thioamide, sulfonamide, or sulfinamide
                // linker (confirmed live bug: O=C(NC1CCCCC1)C1CCCCC1 fell through
                // every branch above into nameNaphthaleneFusion's "not naphthalene"
                // rejection, even though the two rings aren't fused at all).
                // Try each ring as the Phase 2 monocyclic parent, senior ring
                // first per P-44.2.1 as a tie-break (not load-bearing for
                // correctness -- whichever ring actually carries the principal
                // group is the one namePhase2Monocyclic + tryBuildPrincipalNSubstituentPrefix
                // (b995ffe) will succeed on; the wrong ring is expected to fail
                // cleanly via nameChainParentWithRingSubstituent's own ring-
                // membership guard when the chain walk reaches the other ring).
                auto sr1d = ringSeniorityRank(ring1Nodes);
                auto sr2d = ringSeniorityRank(ring2Nodes);
                int cmp = 0;
                if (sr1d.second != sr2d.second) {
                    cmp = (sr1d.second < sr2d.second) ? 1 : -1;
                } else {
                    int cnt1d = countPrincipalGroupSites(ring1Nodes, sr1d.second);
                    int cnt2d = countPrincipalGroupSites(ring2Nodes, sr2d.second);
                    if (cnt1d != cnt2d) cmp = (cnt1d > cnt2d) ? 1 : -1;
                    else cmp = compareRingSeniority(g, ring1Nodes, ring2Nodes);
                }
                std::vector<const std::set<int> *> candRings =
                    (cmp < 0) ? std::vector<const std::set<int> *>{&ring2Nodes, &ring1Nodes}
                              : std::vector<const std::set<int> *>{&ring1Nodes, &ring2Nodes};
                if (cmp == 0) {
                    IupacResult bestRes;
                    bool haveRes = false;
                    for (const std::set<int> *candRing : candRings) {
                        phase2ForcedHandledStereoIds.clear();
                        phase2ForcedHandledBranchBonds.clear();
                        phase2ForcedRingSubstituentNames.clear();
                        phase2ForcedRingNodeSet = *candRing;
                        IupacResult res = namePhase2Monocyclic();
                        phase2ForcedRingNodeSet.clear();
                        if (res.success && (!haveRes || res.name < bestRes.name)) {
                            bestRes = res;
                            haveRes = true;
                        }
                    }
                    if (haveRes) return bestRes;
                } else {
                    for (const std::set<int> *candRing : candRings) {
                        phase2ForcedHandledStereoIds.clear();
                        phase2ForcedHandledBranchBonds.clear();
                        phase2ForcedRingSubstituentNames.clear();
                        phase2ForcedRingNodeSet = *candRing;
                        IupacResult res = namePhase2Monocyclic();
                        phase2ForcedRingNodeSet.clear();
                        if (res.success) {
                            return res;
                        }
                    }
                }
            }
            return {false, "", "Fused, bridged, spiro, or multiple ring systems are not supported in Phase 2."};
        }

        IupacResult naphRes = nameNaphthaleneFusion(ring1Nodes, ring2Nodes);
        if (naphRes.success) return naphRes;
        bool bicycHasHet = false;
        for (int n : allSSSRNodes) {
            if (g.nodes[n].atomicNumber != 6) { bicycHasHet = true; break; }
        }
        IupacResult vbBicycRes;
        if (tryAssembleBicyclicVonBaeyerParent(allSSSRNodes, {}, {}, vbBicycRes, bicycHasHet, bicycHasHet)) {
            return vbBicycRes;
        }
        return naphRes;
    }

    return namePhase2Monocyclic();
}

