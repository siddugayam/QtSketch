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
int iupacGetDemoteParentRingIndigoIdx() { return g_demoteParentRingIndigoIdx; }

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

void iupacRecordMonoNOxideParentLocant(int mol, int indigoIdx, int locant) {
    if (t_activeNOxideIndigoIdx >= 0 && t_activeNOxideMol == mol && indigoIdx == t_activeNOxideIndigoIdx) {
        t_nOxideMonoParentLocant = QString::number(locant);
    }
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
namespace iupac_core {
void iupacSetMultAttachCapture(int indigoIdx, int *outLocant) {
    t_multAttachIndigoIdx = indigoIdx;
    t_outMultAttachLocant = outLocant;
}
} // namespace iupac_core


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
        telluroetherTelluriums, telluroxideTelluriums, telluroneTelluriums,
        allBorinicAcids, diselenideSeleniums, ditellurideTelluriums};
    const std::map<int, GroupType> &carbonGroup = fgcSubScan.carbonGroup;
    QString deferredSection5Error;

    auto ringSeniorityRank = [&](const std::set<int> &candRing) -> std::pair<bool, int> {
        return iupacRingSeniorityRank(fusedEnv, candRing);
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

    std::function<IupacResult()> namePhase2MonocyclicFn;
    Phase2CallbackEnv phase2Env{
        deferredSection5Error, phase2ForcedRingNodeSet, phase2ForcedRingSubstituentNames,
        phase2ForcedHandledStereoIds, phase2ForcedHandledBranchBonds, namePhase2MonocyclicFn};
    namePhase2MonocyclicFn = [&]() -> IupacResult {
        return iupacNamePhase2Monocyclic(fusedEnv, phase2Env);
    };
    auto namePhase2Monocyclic = namePhase2MonocyclicFn;

    auto nameNaphthaleneFusion = [&](const std::set<int> &ring1Nodes, const std::set<int> &ring2Nodes,
                                     const std::vector<std::pair<int, QString>> &extraSubstituents = {}) -> IupacResult {
        return iupacNameNaphthaleneFusion(fusedEnv, NaphthaleneFusionQuery{ring1Nodes, ring2Nodes, extraSubstituents});
    };
    // Branch to Phase 1 (acyclic) if ringCount == 0, ring-substituted chain,
    // or multi-ring chain-wins parent where rings attach via heteroatoms (e.g. N, S, O).
    bool multiRingHeteroLinkedChainParent = false;
    AcyclicDispatchInput acycIn{
        ringCount, deferredSection5Error, ringSubstituentInfos,
        allRingSubstituentNodes, multiRingHeteroLinkedChainParent};
    if (auto acycRes = iupacTryNamePhase1AcyclicOrRingSubChain(fusedEnv, acycIn)) {
        return *acycRes;
    }



    if (auto p26Res = iupacTryNamePhase26RetainedCage(fusedEnv, ringCount)) {
        return *p26Res;
    }

    if (auto p27Res = iupacTryNamePhase27BicyclicVonBaeyer(fusedEnv, ringCount)) {
        return *p27Res;
    }

    if (auto p275Res = iupacTryNamePhase27_5PolyVonBaeyer(fusedEnv, ringCount)) {
        return *p275Res;
    }

    if (auto dsRes = iupacTryNamePhase29DispiroAndSpirobiBicyclic(fusedEnv, ringCount)) {
        return *dsRes;
    }


    if (auto ps29Res = iupacTryNamePhase29_3UnbranchedPolyspiro(fusedEnv, ringCount)) {
        return *ps29Res;
    }

    if (auto sp28Res = iupacTryNamePhase28SpiroAndEpoxyNaphthalene(fusedEnv, ringCount)) {
        return *sp28Res;
    }

    if (auto p29_4Res = iupacTryNamePhase29_4PolycyclicSpiro(fusedEnv, ringCount)) {
        return *p29_4Res;
    }
    if (auto topoRes = iupacTryNameFusionTopologyAndAssemblies(fusedEnv)) {
        return *topoRes;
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
    if (auto p31Res = iupacTryFinishPhase31AndPhase32Purine(fusedEnv, ringCount, p31)) {
        return *p31Res;
    }

    if (auto p33Res = iupacTryNamePhase33PentaleneAnd34Pyrrolizine(fusedEnv, ringCount)) {
        return *p33Res;
    }

    if (auto qzRes = iupacTryNamePhase34_5QuinolizineAnd35TwoHetero(fusedEnv, ringCount)) {
        return *qzRes;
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
    if (auto mcRes = iupacTryNameMultiComponentRingSystem(fusedEnv, phase2Env)) {
        return *mcRes;
    }

    if (auto p44Res = iupacTryNamePhase44MultiRingSystem(fusedEnv, ringCount, phase2Env)) {
        return *p44Res;
    }

    if (auto p3Res = iupacTryNamePhase3TwoRingSystem(fusedEnv, ringCount, phase2Env)) {
        return *p3Res;
    }

    return namePhase2Monocyclic();
}

