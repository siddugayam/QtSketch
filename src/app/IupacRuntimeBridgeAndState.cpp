#include "IupacCoreInternal.h"
#include "BondStereoPerception.h"
#include "IupacFusionNamer.h"
#include "IupacNamer.h"
#include "IupacOniumSaltNamer.h"
#include "IupacSection4Namer.h"
#include "NameAssembly.h"
#include "indigo.h"
#include <QRegularExpression>
#include <algorithm>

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

bool iupacResolveExoRingAmineBareParent(const Section4Env &env,
                                        const std::vector<int> &atomsToRemove,
                                        const std::set<int> &branchAtomSet,
                                        QString &outBareParent,
                                        QString &outStereoPfx,
                                        bool &outStereoRejected) {
    outBareParent.clear();
    outStereoPfx.clear();
    outStereoRejected = false;

    const int bareMol = indigoClone(env.mol);
    if (bareMol < 0) return false;
    bool removeOk = true;
    std::vector<int> remIndigoIdx;
    for (int graphIdx : atomsToRemove) {
        if (graphIdx < 0 || graphIdx >= static_cast<int>(env.g.nodes.size())) { removeOk = false; break; }
        const int indIdx = env.g.nodes[graphIdx].indigoIdx;
        if (indIdx < 0) { removeOk = false; break; }
        remIndigoIdx.push_back(indIdx);
        const int aHandle = indigoGetAtom(bareMol, indIdx);
        if (aHandle <= 0) { removeOk = false; break; }
        const int nIt = indigoIterateNeighbors(aHandle);
        if (nIt >= 0) {
            int nb = 0;
            while ((nb = indigoNext(nIt)) > 0) {
                if (indigoAtomicNumber(nb) == 1) remIndigoIdx.push_back(indigoIndex(nb));
                indigoFree(nb);
            }
            if (nb < 0) removeOk = false;
            indigoFree(nIt);
        }
        indigoFree(aHandle);
        if (!removeOk) break;
    }
    std::sort(remIndigoIdx.begin(), remIndigoIdx.end());
    remIndigoIdx.erase(std::unique(remIndigoIdx.begin(), remIndigoIdx.end()), remIndigoIdx.end());
    const std::set<int> remSet(remIndigoIdx.begin(), remIndigoIdx.end());
    std::vector<std::pair<int, int>> survHandles;
    if (removeOk) {
        for (size_t gi = 0; gi < env.g.nodes.size(); ++gi) {
            if (branchAtomSet.count(static_cast<int>(gi))) continue;
            const int indIdx = env.g.nodes[gi].indigoIdx;
            if (indIdx < 0 || remSet.count(indIdx)) continue;
            const int h = indigoGetAtom(bareMol, indIdx);
            if (h <= 0) { removeOk = false; break; }
            survHandles.emplace_back(indIdx, h);
        }
    }
    if (!removeOk || (!remIndigoIdx.empty() &&
                      indigoRemoveAtoms(bareMol, static_cast<int>(remIndigoIdx.size()), remIndigoIdx.data()) < 0)) {
        for (const auto &sp : survHandles) indigoFree(sp.second);
        indigoFree(bareMol);
        return false;
    }
    std::map<int, int> srcToSparse;
    for (const auto &sp : survHandles) {
        srcToSparse[sp.first] = indigoIndex(sp.second);
        indigoFree(sp.second);
    }
    const int workCl = indigoClone(bareMol);
    if (workCl < 0) { indigoFree(bareMol); return false; }
    std::map<int, int> sparseToWork;
    const int itC = indigoIterateAtoms(bareMol), itW = indigoIterateAtoms(workCl);
    bool idxMapOk = (itC >= 0 && itW >= 0);
    while (idxMapOk) {
        const int aC = indigoNext(itC), aW = indigoNext(itW);
        if (aC <= 0 || aW <= 0) {
            if (aC > 0) indigoFree(aC);
            if (aW > 0) indigoFree(aW);
            if (aC != 0 || aW != 0) idxMapOk = false;
            break;
        }
        sparseToWork[indigoIndex(aC)] = indigoIndex(aW);
        indigoFree(aC);
        indigoFree(aW);
    }
    if (itC >= 0) indigoFree(itC);
    if (itW >= 0) indigoFree(itW);
    std::map<int, int> srcToWork;
    for (const auto &kv : srcToSparse) {
        const auto mIt = sparseToWork.find(kv.second);
        if (mIt == sparseToWork.end()) { idxMapOk = false; break; }
        srcToWork[kv.first] = mIt->second;
    }
    const IupacResult bareRes = idxMapOk ? IupacNamer::generateName(bareMol) : IupacResult{};
    indigoFree(bareMol);
    if (!idxMapOk || !bareRes.success || !bareRes.name.endsWith(QLatin1String("amine"))) {
        indigoFree(workCl);
        return false;
    }
    QString bareParent = bareRes.name;
    static const QRegularExpression reLeadAmineStereo(
        R"(^(\((?:[EZ]|(?:\d+[a-z]?'*)?(?:RS|SR|Ra|Sa|R|S|E|Z|r|s|M|P)\*?)(?:,(?:[EZ]|(?:\d+[a-z]?'*)?(?:RS|SR|Ra|Sa|R|S|E|Z|r|s|M|P)\*?))*\)-))");
    const QRegularExpressionMatch sm = reLeadAmineStereo.match(bareParent);
    const QString bareStereoPfx = sm.hasMatch() ? sm.captured(1) : QString();
    if (!bareStereoPfx.isEmpty()) bareParent = bareParent.mid(bareStereoPfx.length());

    std::vector<std::pair<int, QChar>> retCenters;
    std::map<int, QChar> expectedWorkAtoms;
    for (const auto &kv : env.stereoByGraphId) {
        if (branchAtomSet.count(kv.first)) continue;
        retCenters.push_back(kv);
        const int indIdx = (kv.first >= 0 && kv.first < static_cast<int>(env.g.nodes.size())) ? env.g.nodes[kv.first].indigoIdx : -1;
        const auto wIt = srcToWork.find(indIdx);
        if (wIt == srcToWork.end()) { indigoFree(workCl); outStereoRejected = true; return false; }
        expectedWorkAtoms[wIt->second] = kv.second;
    }
    std::map<std::pair<int, int>, QChar> expectedWorkBonds;
    for (const auto &kv : env.getBondCIP()) {
        if (branchAtomSet.count(kv.first.first) || branchAtomSet.count(kv.first.second)) continue;
        const int i1 = env.g.nodes[kv.first.first].indigoIdx;
        const int i2 = env.g.nodes[kv.first.second].indigoIdx;
        const auto w1 = srcToWork.find(i1), w2 = srcToWork.find(i2);
        if (w1 == srcToWork.end() || w2 == srcToWork.end()) { indigoFree(workCl); outStereoRejected = true; return false; }
        expectedWorkBonds[{std::min(w1->second, w2->second), std::max(w1->second, w2->second)}] = kv.second;
    }
    indigoLayout(workCl); indigoAromatize(workCl);
    bool workRef = false;
    const auto workAtoms = computeAtomCIP(workCl, &workRef);
    const auto rawWorkBonds = computeIndigoBondCIP(workCl);
    const auto workSmallRings = collectSmallRingIndigoSets(workCl);
    indigoFree(workCl);
    if (workRef) { outStereoRejected = true; return false; }
    std::map<std::pair<int, int>, QChar> workBonds;
    for (const auto &kv : rawWorkBonds) {
        bool inSmall = false;
        for (const auto &r : workSmallRings) if (r.count(kv.first.first) && r.count(kv.first.second)) { inSmall = true; break; }
        if (!inSmall) workBonds.insert(kv);
    }

    if (expectedWorkAtoms == workAtoms && expectedWorkBonds == workBonds) {
        if (retCenters.empty() && expectedWorkBonds.empty()) {
            if (!bareStereoPfx.isEmpty()) { outStereoRejected = true; return false; }
        } else if (bareStereoPfx.isEmpty()) {
            outStereoRejected = true;
            return false;
        }
        outBareParent = bareParent;
        outStereoPfx = bareStereoPfx;
        return true;
    }
    if (retCenters.size() == 1 && expectedWorkBonds.empty() && workBonds.empty() && workAtoms.size() == 1) {
        const auto wIt = expectedWorkAtoms.begin();
        if (workAtoms.count(wIt->first) == 1) {
            static const QRegularExpression reSingleAtomStereo(QStringLiteral(R"(^\((\d+[a-z]?'*)?[RSrs]\)-$)"));
            const auto m = reSingleAtomStereo.match(bareStereoPfx);
            if (m.hasMatch()) {
                outBareParent = bareParent;
                outStereoPfx = QLatin1Char('(') + m.captured(1) + wIt->second + QStringLiteral(")-");
                return true;
            }
        }
    }
    outStereoRejected = true;
    return false;
}
