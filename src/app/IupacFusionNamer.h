#pragma once

#include "GraphTypes.h"
#include "NamingTypes.h"
#include <QString>
#include <map>
#include <set>
#include <utility>
#include <vector>

// Fused ring system naming helpers extracted verbatim from IupacNamer.cpp (Phase 14 WS3).

namespace iupac_fusion_detail {
inline const std::set<int> &emptyIntSet() { static const std::set<int> s; return s; }
inline const std::map<int, QChar> &emptyStereoMap() { static const std::map<int, QChar> m; return m; }
inline const std::map<std::pair<int, int>, QChar> &emptyBondStereoMap() { static const std::map<std::pair<int, int>, QChar> m; return m; }
inline const std::vector<std::pair<int, QString>> &emptySubPairVec() { static const std::vector<std::pair<int, QString>> v; return v; }
} // namespace iupac_fusion_detail

RingSystemNameResult namePhase31BenzoFusion(
    const Graph &g,
    int mol,
    const std::map<int, int> &indigoToGraphIdx,
    int ringCount,
    const std::vector<std::set<int>> *ringSubsetOverride = nullptr);

struct TwoRingHeteroResult {
    bool matched = false;
    QString bareBaseName;
    std::set<int> ring1Nodes;
    std::set<int> ring2Nodes;
    int bhA = -1;
    int bhB = -1;
    int nhNode = -1;
    bool needsIndicatedH = false;
    std::vector<int> hydroNodes;
    int addedHNode = -1;
};

bool formatTwoRingHeteroBaseName(
    const TwoRingHeteroResult &t2,
    const std::map<int, QString> &periphMap,
    QString &outBaseName);

void computeStereoMapsForFused(
    int mol,
    const Graph &g,
    const std::map<int, int> &indigoToGraphIdx,
    const std::set<int> &ringUnionNodes,
    std::map<int, QChar> &outStereoByGraphId,
    std::map<std::pair<int, int>, QChar> &outBondStereo,
    bool *outHasUnresolvedAbs = nullptr);

TwoRingHeteroResult detectTwoRingHeteroFusion(
    const Graph &g,
    int mol,
    const std::map<int, int> &indigoToGraphIdx,
    const std::vector<std::set<int>> *ringSubsetOverride = nullptr,
    bool allowOxoLactam = false);

// Indices in FusedParentContext and fusion parameters:
// - `handledExocyclicNeighbors`, `principalRingAtoms`, `freeValenceAtom`,
//   `extraSubstituents`, `outHandledStereo`, and `outHandledBonds` use
//   graph node indices (`g.nodes` index space).
// - `ringSubsetOverride` uses Indigo atom indices (translated via
//   `indigoToGraphIdx` internally).
struct FusedEsterTerm {
    int ringAtom = -1; // graph node index of ring atom bearing the ester carbon
    QString alkylName;
    bool isSimple = false;
};

struct FusedParentContext {
    std::set<int> handledExocyclicNeighbors; // graph node indices
    std::vector<int> principalRingAtoms;     // graph node indices
    QString suffixWord;
    bool elideTerminalE = false;
    QString esterPrefix;
    std::vector<FusedEsterTerm> esterTerms;
    std::vector<std::pair<QString, QString>> nSubFragments;
};

QString iupacFormatLocantPairedEsterPrefix(
    const std::vector<std::pair<QString, FusedEsterTerm>> &locTerms);
QString iupacResolveFusedEsterPrefix(
    const FusedParentContext &ctx,
    const std::map<int, QString> &locantMap);
QString iupacResolveFusedEsterPrefixInt(
    const FusedParentContext &ctx,
    const std::map<int, int> &locantOf);
std::vector<QString> iupacBuildFusedEsterAlphaLocs(
    const FusedParentContext &ctx,
    const std::map<int, QString> &locantMap);

struct FusionChainQuery {
    const Graph &g;
    int mol = -1;
    const std::map<int, int> &indigoToGraphIdx;
    int ringCount = 0;
    int freeValenceAtom = -1;
    const std::vector<std::set<int>> *ringSubsetOverride = nullptr;
    const std::vector<std::pair<int, QString>> &extraSubstituents = iupac_fusion_detail::emptySubPairVec();
    const FusedParentContext *parentCtx = nullptr;
    bool omitPrefixInBaseName = false;
    std::set<int> *outHandledStereo = nullptr;
    std::set<std::pair<int, int>> *outHandledBonds = nullptr;
};

struct FusionDoubleBondStereoQuery {
    int mol;
    const Graph &g;
    const std::set<int> &ringNodeSet;
    const std::map<int, int> &graphIdToLocant;
    std::map<int, QChar> &stereoByGraphId;
    std::map<std::pair<int, int>, QChar> &branchBondStereo;
    bool diagnosticOnly = false;
    const std::set<int> &allSSSRNodes = iupac_fusion_detail::emptyIntSet();
};

struct FusedRingSubArgs {
    const Graph &g;
    int ringAtom;
    int exoNei;
    const std::set<int> &ringUnionNodes;
    const std::vector<std::set<int>> &allIndependentRings;
    int mol = -1;
    bool allowPrincipalGroups = true;
    const std::map<int, QChar> &stereoByGraphId = iupac_fusion_detail::emptyStereoMap();
    std::set<int> *handledBranchStereoIds = nullptr;
    const std::map<std::pair<int, int>, QChar> &branchBondStereo = iupac_fusion_detail::emptyBondStereoMap();
    std::set<std::pair<int, int>> *handledBranchBonds = nullptr;
};

// `freeValenceAtom`, `extraSubstituents`, `outHandledStereo`, `outHandledBonds`
// take graph node indices; `ringSubsetOverride` takes Indigo atom indices.
std::vector<RingSystemNameResult> nameLinearChainFusion(const FusionChainQuery &q);

// `freeValenceAtom`, `extraSubstituents`, `outHandledStereo`, `outHandledBonds`
// take graph node indices; `ringSubsetOverride` takes Indigo atom indices.
std::vector<RingSystemNameResult> nameBranchingFusion(const FusionChainQuery &q);

// Cross-TU forwarding bridges implemented in IupacNamer.cpp for fusion substituent & stereo perception.
bool iupacMolHasStereoOrCisTrans(int mol);
StereoResult iupacProcessDoubleBondStereo(const FusionDoubleBondStereoQuery &q);
QString iupacNameFusedRingSubstituent(const FusedRingSubArgs &q);
