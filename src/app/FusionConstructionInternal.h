#pragma once

#include "FusionConstruction.h"

#include <cstdint>
#include <map>
#include <set>
#include <utility>
#include <vector>

namespace fusion_construction_internal {

using RingSetList = std::vector<std::set<int>>;
using IntVec = std::vector<int>;
using IntGrid = std::vector<std::vector<int>>;
using EdgePair = std::pair<int, int>;
using EdgePairList = std::vector<EdgePair>;
using AtomLocMap = std::map<int, QString>;
using BondLetterMap = std::map<EdgePair, QString>;
using ForwardEdgeMap = std::map<EdgePair, EdgePair>;

struct ComponentNumbering {
    AtomLocMap atomLocants;
    BondLetterMap bondLetters;
    ForwardEdgeMap forwardEdge;
};

using CompNumList = std::vector<ComponentNumbering>;
using CompNumGrid = std::vector<CompNumList>;

struct Fr45Score {
    std::vector<QString> parentLettersSet;
    std::vector<QString> parentLettersCitation;
    std::vector<QString> firstOrderLocantsSet;
    std::vector<QString> firstOrderLocantsCitation;
    std::vector<QString> higherOrderLocantsSet;
    std::vector<QString> higherOrderLocantsCitation;

    bool operator<(const Fr45Score &other) const;
};

struct JunctionDetail {
    int host{-1};
    int att{-1};
    QString piece;
    bool isAbbreviated{false};
    bool isHigherOrder{false};
};

using JunctionDetailMap = std::map<EdgePair, JunctionDetail>;

struct FusionNamePlan {
    CompNumGrid allCompNumberings;
    std::vector<size_t> junctionOrder;
    IntVec bestConfig;
    bool valid{false};
};

// FusionConstructionClassifyAndTree.cpp
bool fcHitsFr32Limitation(const ComponentTree &tree);
FusionComponent fcClassifyMonocycle(int ringIdx, const std::set<int> &ringAtoms, const Graph &g);
ComponentTree fcBuildTreeFromComponents(
    const std::vector<FusionComponent> &comps,
    int parentIdx,
    const Graph &g);
ParentScore fcScoreTree(const ComponentTree &tree, const Graph &g);
QString fcAlphabetizationKey(const QString &pName);
QStringList fcOrderCitation(const ComponentTree &tree);

// FusionConstructionDecomposeAndMerge.cpp
ComponentTree fcDecomposeComponentTree(
    const Graph &g,
    const RingSetList &rings,
    const FusedRingSystemInput &input,
    int mol,
    bool allowFr32);
void fcApplyBenzoheterocycleMerging(ComponentTree &tree, const Graph &g, int mol);

// FusionConstructionNumberingAndScore.cpp
QString fcSideLetter(int idx);
QString fcAddPrimesToLocant(const QString &loc, int numPrimes);
bool fcLocantLess(const QString &a, const QString &b);
QString fcStripPrimes(const QString &s);
QString fcSimpleMultPrefix(int k);
QString fcComplexMultPrefix(int k);
CompNumList fcGenerateMonocycleNumberings(const FusionComponent &comp, const Graph &g);
CompNumList fcGeneratePolycycleNumberings(const FusionComponent &comp, const Graph &g, int mol);
void fcBuildAllCompNumberings(const ComponentTree &tree, const Graph &g, int mol, CompNumGrid &outNums);
std::vector<size_t> fcBuildJunctionOrder(const ComponentTree &tree);
bool fcComputeCombinationCount(const CompNumGrid &allNums, IntVec &numOptions, uint64_t &totalCombinations);
IntVec fcDecodeConfig(uint64_t comb, const IntVec &numOptions);
bool fcIsCoParent(const ComponentTree &tree, int idx);
bool fcIsTreeParent(const ComponentTree &tree, int idx);
EdgePair fcSelectHostAndAtt(const ComponentTree &tree, int c1, int c2, bool useTreeParent);
EdgePair fcFindJunctionEndpoints(const FusionJunction &j);
IntVec fcBuildOrientedPeriPath(
    const FusionJunction &fj,
    const ComponentNumbering &hostN,
    const ComponentNumbering &attN);
bool fcIsFusionCarbonLocant(const QString &loc, int atomicNumber);
bool fcHasHigherOrderChildren(const ComponentTree &tree, int att);

// FusionConstructionDescriptor.cpp
QString fcEncodeFusionDescriptor(const ComponentTree &tree, const Graph &g, int mol);

// FusionConstructionNameSearch.cpp
FusionNamePlan fcSearchBestFusionConfig(const ComponentTree &tree, const Graph &g, int mol);

// FusionConstructionNameAssemble.cpp
QString fcAssembleFusionName(const ComponentTree &tree, const Graph &g, const FusionNamePlan &plan);
QString fcConstructFusionName(const ComponentTree &tree, const Graph &g, int mol);

// FusionConstructionSkeletalFallback.cpp
QString fcNameBySkeletalReplacementFallback(
    const ComponentTree &tree,
    const Graph &g,
    const RingSetList &rings,
    int mol);

// FusionConstructionBridgedFallback.cpp
QString fcNameByLessPreferredParentFallback(
    const Graph &g,
    const RingSetList &rings,
    const FusedRingSystemInput &input,
    int mol);
QString fcNameByBridgedFusedFallback(
    const Graph &g,
    const RingSetList &rings,
    const FusedRingSystemInput &input,
    int mol);

} // namespace fusion_construction_internal
