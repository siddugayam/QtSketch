#pragma once

#include "GraphTypes.h"
#include "NamingTypes.h"
#include <QString>
#include <map>
#include <set>
#include <utility>
#include <vector>

// Fused ring system naming helpers extracted verbatim from IupacNamer.cpp (Phase 14 WS3).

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
    std::map<std::pair<int, int>, QChar> &outBondStereo);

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
struct FusedParentContext {
    std::set<int> handledExocyclicNeighbors; // graph node indices
    std::vector<int> principalRingAtoms;     // graph node indices
    QString suffixWord;
    bool elideTerminalE = false;
    QString esterPrefix;
    std::vector<std::pair<QString, QString>> nSubFragments;
};

// `freeValenceAtom`, `extraSubstituents`, `outHandledStereo`, `outHandledBonds`
// take graph node indices; `ringSubsetOverride` takes Indigo atom indices.
std::vector<RingSystemNameResult> nameLinearChainFusion(
    const Graph &g,
    int mol,
    const std::map<int, int> &indigoToGraphIdx,
    int ringCount,
    int freeValenceAtom = -1,
    const std::vector<std::set<int>> *ringSubsetOverride = nullptr,
    const std::vector<std::pair<int, QString>> &extraSubstituents = {},
    const FusedParentContext *parentCtx = nullptr,
    bool omitPrefixInBaseName = false,
    std::set<int> *outHandledStereo = nullptr,
    std::set<std::pair<int, int>> *outHandledBonds = nullptr);

// `freeValenceAtom`, `extraSubstituents`, `outHandledStereo`, `outHandledBonds`
// take graph node indices; `ringSubsetOverride` takes Indigo atom indices.
std::vector<RingSystemNameResult> nameBranchingFusion(
    const Graph &g,
    int mol,
    const std::map<int, int> &indigoToGraphIdx,
    int ringCount,
    int freeValenceAtom = -1,
    const std::vector<std::set<int>> *ringSubsetOverride = nullptr,
    const std::vector<std::pair<int, QString>> &extraSubstituents = {},
    const FusedParentContext *parentCtx = nullptr,
    bool omitPrefixInBaseName = false,
    std::set<int> *outHandledStereo = nullptr,
    std::set<std::pair<int, int>> *outHandledBonds = nullptr);

// Cross-TU forwarding bridges implemented in IupacNamer.cpp for fusion substituent & stereo perception.
bool iupacMolHasStereoOrCisTrans(int mol);

StereoResult iupacProcessDoubleBondStereo(
    int mol,
    const Graph &g,
    const std::set<int> &ringNodeSet,
    const std::map<int, int> &graphIdToLocant,
    std::map<int, QChar> &stereoByGraphId,
    std::map<std::pair<int, int>, QChar> &branchBondStereo,
    bool diagnosticOnly = false,
    const std::set<int> &allSSSRNodes = {});

QString iupacNameFusedRingSubstituent(
    const Graph &g,
    int ringAtom,
    int exoNei,
    const std::set<int> &ringUnionNodes,
    const std::vector<std::set<int>> &allIndependentRings,
    int mol = -1,
    bool allowPrincipalGroups = true,
    const std::map<int, QChar> &stereoByGraphId = {},
    std::set<int> *handledBranchStereoIds = nullptr,
    const std::map<std::pair<int, int>, QChar> &branchBondStereo = {},
    std::set<std::pair<int, int>> *handledBranchBonds = nullptr);
