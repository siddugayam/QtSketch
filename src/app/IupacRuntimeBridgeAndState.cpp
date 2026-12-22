#include "IupacCoreInternal.h"
#include "IupacFusionNamer.h"
#include "IupacNamer.h"
#include "IupacOniumSaltNamer.h"
#include "IupacSection4Namer.h"
#include "NameAssembly.h"

namespace iupac_core {

namespace {

thread_local AtomLocantStrMap *t_atomLocantCapture = nullptr;
thread_local int t_atomLocantCaptureMol = -1;

thread_local int t_activeNOxideIndigoIdx = -1;
thread_local int t_activeNOxideMol = -1;
thread_local QString t_nOxideMonoParentLocant;
thread_local bool t_nOxideEmittedInSubRing = false;

thread_local bool t_allowSubordinateAmineTiebreak = false;

struct LastBranchPathCache {
    const Graph *g = nullptr;
    int rootIdx = -1;
    int parentIdx = -1;
    std::vector<int> path;
};
thread_local LastBranchPathCache t_lastBranchPath;

thread_local int g_demoteParentRingIndigoIdx = -1;

struct ScopedDemoteParentRingAtom {
    int prev;
    explicit ScopedDemoteParentRingAtom(int idx) : prev(g_demoteParentRingIndigoIdx) {
        g_demoteParentRingIndigoIdx = idx;
    }
    ~ScopedDemoteParentRingAtom() { g_demoteParentRingIndigoIdx = prev; }
    ScopedDemoteParentRingAtom(const ScopedDemoteParentRingAtom &) = delete;
    ScopedDemoteParentRingAtom &operator=(const ScopedDemoteParentRingAtom &) = delete;
};

thread_local int t_multAttachIndigoIdx = -1;
thread_local int *t_outMultAttachLocant = nullptr;

GroupType toInternalGroupType(Section4ParentKind kind) {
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

} // namespace

ScopedAtomLocantCapture::ScopedAtomLocantCapture(AtomLocantStrMap *m, int molH)
    : prevMap(t_atomLocantCapture), prevMol(t_atomLocantCaptureMol) {
    t_atomLocantCapture = m;
    t_atomLocantCaptureMol = molH;
}

ScopedAtomLocantCapture::~ScopedAtomLocantCapture() {
    t_atomLocantCapture = prevMap;
    t_atomLocantCaptureMol = prevMol;
}

AtomLocantTrialGuard::AtomLocantTrialGuard(int molH) {
    if (t_atomLocantCapture && t_atomLocantCaptureMol == molH) {
        outerMap = t_atomLocantCapture;
        trialMap = *outerMap;
        t_atomLocantCapture = &trialMap;
    }
}

AtomLocantTrialGuard::~AtomLocantTrialGuard() {
    if (outerMap) {
        t_atomLocantCapture = outerMap;
    }
}

void AtomLocantTrialGuard::commit() {
    if (outerMap) {
        *outerMap = trialMap;
    }
}

void iupacCommitCapturedAtomLocants(int mol, const AtomLocantStrMap &locs) {
    if (t_atomLocantCapture && t_atomLocantCaptureMol == mol) {
        *t_atomLocantCapture = locs;
    }
}

void iupacMergeCapturedParentLocants(int mol, const Graph &g, const std::map<int, int> &locantOf) {
    if (!t_atomLocantCapture || t_atomLocantCaptureMol != mol) return;
    AtomLocantStrMap merged = *t_atomLocantCapture;
    for (const auto &kv : locantOf) {
        if (kv.second <= 0 || kv.first < 0 || kv.first >= static_cast<int>(g.nodes.size())) continue;
        const int ind = g.nodes[kv.first].indigoIdx;
        if (ind >= 0) merged[ind] = QString::number(kv.second);
    }
    iupacCommitCapturedAtomLocants(mol, merged);
}

ScopedNOxideMask::ScopedNOxideMask(int currentMol)
    : prevIdx(t_activeNOxideIndigoIdx), prevMol(t_activeNOxideMol) {
    if (prevIdx >= 0 && currentMol != prevMol) {
        active = true;
        t_activeNOxideIndigoIdx = -1;
        t_activeNOxideMol = -1;
    }
}

ScopedNOxideMask::~ScopedNOxideMask() {
    if (active) {
        t_activeNOxideIndigoIdx = prevIdx;
        t_activeNOxideMol = prevMol;
    }
}

ScopedSubordinateAmineTiebreak::ScopedSubordinateAmineTiebreak(bool enable)
    : prev(t_allowSubordinateAmineTiebreak) {
    t_allowSubordinateAmineTiebreak = enable;
}

ScopedSubordinateAmineTiebreak::~ScopedSubordinateAmineTiebreak() {
    t_allowSubordinateAmineTiebreak = prev;
}

int iupacGetDemoteParentRingIndigoIdx() {
    return g_demoteParentRingIndigoIdx;
}

int iupacGetActiveNOxideIndigoIdx() {
    return t_activeNOxideIndigoIdx;
}

int iupacGetActiveNOxideIndigoIdxForMol(int mol) {
    return (t_activeNOxideIndigoIdx >= 0 && t_activeNOxideMol == mol) ? t_activeNOxideIndigoIdx : -1;
}

void iupacMarkNOxideEmittedInSubRing() {
    t_nOxideEmittedInSubRing = true;
}

void iupacRecordMonoNOxideParentLocant(int mol, int indigoIdx, int locant) {
    if (t_activeNOxideIndigoIdx >= 0 && t_activeNOxideMol == mol && indigoIdx == t_activeNOxideIndigoIdx) {
        t_nOxideMonoParentLocant = QString::number(locant);
    }
}

void iupacRunWithActiveNOxide(int clonedMol, int nClonedIdx, IupacResult &outParentRes,
                              QString &outMonoLoc, bool &outSubEmitted) {
    const int prevNOIdx = t_activeNOxideIndigoIdx;
    const int prevNOMol = t_activeNOxideMol;
    const QString prevNOLoc = t_nOxideMonoParentLocant;
    const bool prevNOSub = t_nOxideEmittedInSubRing;
    t_activeNOxideIndigoIdx = nClonedIdx;
    t_activeNOxideMol = clonedMol;
    t_nOxideMonoParentLocant.clear();
    t_nOxideEmittedInSubRing = false;

    outParentRes = IupacNamer::generateName(clonedMol);

    outMonoLoc = t_nOxideMonoParentLocant;
    outSubEmitted = t_nOxideEmittedInSubRing;
    t_activeNOxideIndigoIdx = prevNOIdx;
    t_activeNOxideMol = prevNOMol;
    t_nOxideMonoParentLocant = prevNOLoc;
    t_nOxideEmittedInSubRing = prevNOSub;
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

void iupacRecordCapturedAtomLocant(int mol, int indigoIdx, const QString &locant) {
    if (t_atomLocantCapture && t_atomLocantCaptureMol == mol && indigoIdx >= 0 && !locant.isEmpty()) {
        (*t_atomLocantCapture)[indigoIdx] = locant;
    }
}

std::vector<int> iupacLookupCachedBranchPath(const Graph *gPtr, int rootIdx, int parentIdx) {
    if (t_lastBranchPath.g == gPtr && t_lastBranchPath.rootIdx == rootIdx &&
        t_lastBranchPath.parentIdx == parentIdx && !t_lastBranchPath.path.empty()) {
        return t_lastBranchPath.path;
    }
    return {};
}

void iupacSetMultAttachCapture(int indigoIdx, int *outLocant) {
    t_multAttachIndigoIdx = indigoIdx;
    t_outMultAttachLocant = outLocant;
}

void iupacConsumeMultAttachCapture(int &outIndigoIdx, int *&outLocantPtr) {
    outIndigoIdx = t_multAttachIndigoIdx;
    outLocantPtr = t_outMultAttachLocant;
    t_multAttachIndigoIdx = -1;
    t_outMultAttachLocant = nullptr;
}

} // namespace iupac_core

using namespace iupac_core;

bool iupacMolHasStereoOrCisTrans(int mol) {
    return molHasStereoOrCisTrans(mol);
}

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

QString iupacNameSimpleBranch(const Graph &g, int rootIdx, int parentIdx,
                              const std::vector<std::set<int>> &rings,
                              const std::set<int> &forbidden, int mol) {
    return nameBranchGraph({g, rootIdx, parentIdx, rings, forbidden, {}, nullptr, mol});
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

QString iupacNameSection4ChainParent(const Section4ChainParentQuery &q) {
    static const std::vector<std::set<int>> emptyRings;
    static const std::map<int, QChar> emptyAtomCIP;
    static const std::map<std::pair<int, int>, QChar> emptyBondCIP;
    const auto &rings = q.rings ? *q.rings : emptyRings;
    const auto &atomCIP = q.stereo ? q.stereo->atomCIP : emptyAtomCIP;
    const auto &bondCIP = q.stereo ? q.stereo->bondCIP : emptyBondCIP;
    return nameAcyclicChainParentWithSubstituents({
        q.g, q.seedCarbons, q.principalCarbons, q.excludeNodes, q.extraSubstituents,
        toInternalGroupType(q.kind), -1, q.mol, rings, atomCIP,
        q.stereo ? q.stereo->handledAtoms : nullptr,
        bondCIP,
        q.stereo ? q.stereo->handledBonds : nullptr,
        q.outNodeLocants});
}

QString iupacNameSection4Branch(const Section4BranchQuery &q) {
    static const std::vector<std::set<int>> emptyRings;
    static const std::map<int, QChar> emptyAtomCIP;
    static const std::map<std::pair<int, int>, QChar> emptyBondCIP;
    const auto &rings = q.rings ? *q.rings : emptyRings;
    const auto &atomCIP = q.stereo ? q.stereo->atomCIP : emptyAtomCIP;
    const auto &bondCIP = q.stereo ? q.stereo->bondCIP : emptyBondCIP;
    std::set<int> *handledAtoms = q.stereo ? q.stereo->handledAtoms : nullptr;
    std::set<std::pair<int, int>> *handledBonds = q.stereo ? q.stereo->handledBonds : nullptr;
    QString subName = nameBranchGraph({
        q.g, q.rootIdx, q.parentIdx, rings, q.forbiddenNodes, atomCIP,
        handledAtoms, q.mol, bondCIP, handledBonds});
    if (!subName.isEmpty() && handledAtoms &&
        iupacBranchHasStereoOrCIP(BranchStereoCheckQuery{
            q.g, q.rootIdx, q.parentIdx, q.forbiddenNodes, atomCIP, bondCIP,
            handledAtoms, handledBonds})) {
        subName = spliceAcyclicBranchStereo({
            subName, q.g, q.rootIdx, q.parentIdx, rings, atomCIP,
            handledAtoms, bondCIP, handledBonds});
    }
    return subName;
}

QString iupacNameAmineCandidateSub(const Graph &g, int attachC, int nei,
                                   const std::set<int> &candComp,
                                   const std::vector<std::set<int>> &rings, int mol) {
    QString sName = simpleRingSubstituentName(g, attachC, nei, candComp, mol);
    if (sName.isEmpty()) {
        sName = iupacNameFusedRingSubstituentImpl(
            FusedRingSubQuery{g, attachC, nei, candComp, rings, mol, false});
    }
    if (sName.isEmpty()) {
        sName = nameBranchGraph({g, nei, attachC, rings, candComp, {}, nullptr, mol});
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

QString iupacFormatSection4AmideGroup(const QString &suffix, int nNode,
                                      int attachFromN, Section4SubtreeContext &ctx) {
    ChalcogenOxidationSets emptyChalc;
    std::map<int, int> emptySulf, emptySulfi;
    SubstituentContext sCtx{
        ctx.g, ctx.mol, ctx.rings, emptyChalc, emptySulf, emptySulfi,
        ctx.stereo.atomCIP, ctx.ensureStereoFn, ctx.stereo.handledAtoms,
        &ctx.stereo.bondCIP, ctx.stereo.handledBonds, &ctx.forbidden, ctx.outErr, false
    };
    return formatNSubstitutedAmideGroup(suffix, nNode, attachFromN, ctx.forbidden, sCtx);
}
