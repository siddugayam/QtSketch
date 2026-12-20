#pragma once

#include "IupacFusionNamer.h"
#include "FusedRingDirectionDetector.h"
#include "FusedRingOrientation.h"
#include "IupacRingClassifier.h"
#include "IupacSpiroPeripheralNamer.h"
#include "IupacVonBaeyerNamer.h"
#include <QString>
#include <algorithm>
#include <map>
#include <set>
#include <utility>
#include <vector>

namespace iupac_fusion {

using IndigoToGraphMap = std::map<int, int>;
using LocantMap = std::map<int, QString>;
using StereoByGraphMap = std::map<int, QChar>;
using BondStereoMap = std::map<std::pair<int, int>, QChar>;
using BondPairSet = std::set<std::pair<int, int>>;
using BondPairVec = std::vector<std::pair<int, int>>;
using SubPairVec = std::vector<std::pair<int, QString>>;
using RingNodeSetVec = std::vector<std::set<int>>;
using IntVecVec = std::vector<std::vector<int>>;
using IntVec3D = std::vector<std::vector<std::vector<int>>>;
using IntPair = std::pair<int, int>;
using FusionPairMap = std::map<std::pair<int, int>, std::vector<int>>;
using BuiltFusedInput = std::pair<bool, FusedRingSystemInput>;

inline bool fusionLocantLess(const QString &a, const QString &b) {
    int numA = 0, numB = 0;
    int i = 0, j = 0;
    while (i < a.size() && a[i].isDigit()) { numA = numA * 10 + a[i].digitValue(); i++; }
    while (j < b.size() && b[j].isDigit()) { numB = numB * 10 + b[j].digitValue(); j++; }
    if (numA != numB) return numA < numB;
    return a.mid(i) < b.mid(j);
}

inline std::vector<int> buildGraphRingCycleSimple(const Graph &g, const std::set<int> &rNodes) {
    int rSize = static_cast<int>(rNodes.size());
    std::vector<int> cycle;
    if (rNodes.empty()) return cycle;
    int startNode = *rNodes.begin();
    cycle.push_back(startNode);
    int current = startNode;
    int previous = -1;
    for (int step = 1; step < rSize; ++step) {
        int nextNode = -1;
        for (int nei : g.nodes[current].neighbors) {
            if (rNodes.count(nei) && nei != previous) {
                if (step == rSize - 1) {
                    const auto &endNeis = g.nodes[nei].neighbors;
                    bool connectedToStart = std::any_of(endNeis.begin(), endNeis.end(),
                        [startNode](int startNei) { return startNei == startNode; });
                    if (!connectedToStart) continue;
                }
                nextNode = nei;
                break;
            }
        }
        if (nextNode == -1) break;
        previous = current;
        current = nextNode;
        cycle.push_back(current);
    }
    if (static_cast<int>(cycle.size()) != rSize) return {};
    return cycle;
}

struct BenzoFusionQuery {
    const Graph &g;
    int mol = -1;
    const IndigoToGraphMap &indigoToGraphIdx;
    int ringCount = 0;
    const RingNodeSetVec *ringSubsetOverride = nullptr;
};

struct TwoRingHeteroQuery {
    const Graph &g;
    int mol = -1;
    const IndigoToGraphMap &indigoToGraphIdx;
    const RingNodeSetVec *ringSubsetOverride = nullptr;
    bool allowOxoLactam = false;
};

struct FusionStereoQuery {
    int mol = -1;
    const Graph &g;
    const IndigoToGraphMap &indigoToGraphIdx;
    const std::set<int> &ringUnionNodes;
};

struct FusionChainQuery {
    const Graph &g;
    int mol = -1;
    const IndigoToGraphMap &indigoToGraphIdx;
    int ringCount = 0;
    int freeValenceAtom = -1;
    const RingNodeSetVec *ringSubsetOverride = nullptr;
    const SubPairVec &extraSubstituents;
    const FusedParentContext *parentCtx = nullptr;
    bool omitPrefixInBaseName = false;
    std::set<int> *outHandledStereo = nullptr;
    BondPairSet *outHandledBonds = nullptr;
};

struct BenzoFusionState {
    std::set<int> ring1Nodes;
    std::set<int> ring2Nodes;
    std::set<int> allSystemNodes;
    std::set<int> heteroNodes;
    int bhA = -1;
    int bhB = -1;
    int hSize = 0;
    int idxA = -1;
    int idxB = -1;
    int p31IndicatedHNode = -1;
    bool r1Benzo = false;
    bool cOk = false;
    bool matchedKetoAnhydride = false;
    bool matchedPartialDiazepinone = false;
    std::vector<int> heteroCycle;
    std::vector<int> ringHeteroNodes;
    std::vector<int> p31HydroNodes;
    RingType hType = RingType::BENZENE;
    QString resultName;
};

bool classifyPhase31BenzoPartner(const BenzoFusionQuery &q, BenzoFusionState &st, RingSystemNameResult &earlyOut);
RingSystemNameResult namePhase31BenzoFusionImpl(const BenzoFusionQuery &q);

struct TwoRingHeteroState {
    std::set<int> ring1Nodes;
    std::set<int> ring2Nodes;
    std::set<int> allSystemNodes;
    int bhA = -1;
    int bhB = -1;
    int bhN = -1;
    int nhNode = -1;
    int addedHNode = -1;
    std::vector<int> cycle1;
    std::vector<int> cycle2;
    std::vector<int> rHetero1;
    std::vector<int> rHetero2;
    std::vector<int> hydroNodes;
    RingType type1 = RingType::BENZENE;
    RingType type2 = RingType::BENZENE;
    QString dummyRoot1;
    QString dummyRoot2;
    bool bhBothC = false;
    bool bhOneN = false;
    bool c1Sat = false;
    bool c2Sat = false;
    bool usedLactamPartner = false;
    bool type1IsNH = false;
    bool type2IsNH = false;
    bool needsIndicatedH = false;
};

bool setupAndClassifyTwoRingHetero(const TwoRingHeteroQuery &q, TwoRingHeteroState &st);
bool validateTwoRingHeteroHydrogenState(const TwoRingHeteroQuery &q, TwoRingHeteroState &st);
IntVecVec buildTwoRingCandidates(const Graph &g, RingType t, const std::vector<int> &hNodes, int rSize, const std::vector<int> &rCycle);
IntPair computeTwoRingFusionLocants(const Graph &g, RingType t, const std::vector<int> &hNodes, const std::vector<int> &rCycle, IntPair bhPair);
TwoRingHeteroResult detectTwoRingHeteroFusionImpl(const TwoRingHeteroQuery &q);
bool formatTwoRingHeteroBaseNameImpl(const TwoRingHeteroResult &t2, const LocantMap &periphMap, QString &outBaseName);
void computeStereoMapsForFusedImpl(const FusionStereoQuery &q, StereoByGraphMap &outStereoByGraphId, BondStereoMap &outBondStereo);

struct LinearFusionState {
    int N = 0;
    int ends = 0;
    int centers = 0;
    RingNodeSetVec nodesN;
    RingNodeSetVec allMoleculeRings;
    std::set<int> allSystemNodesUnion;
    IntVecVec shared;
    IntVec3D sharedNodesPairs;
    std::vector<int> degree;
    IntVecVec cyclesN;
    IntVecVec rHeteroN;
    std::vector<RingType> typesN;
    std::vector<bool> classOkN;
    std::vector<bool> heteroRingHasSaturatedAtom;
    std::set<int> hydroPositionNodes;
    std::vector<int> mancudeIndicatedHCandidates;
    bool hadCarbocycleHydroBeforeHetero = false;
    bool allClassified = true;
    bool isAngularBenzoIndoleSys = false;
    bool isBenzoGIndole = false;
    int abiEndP = -1;
    int abiMidB = -1;
    int abiEndB = -1;
    int abiBayP = -1;
    int abiOuterP = -1;
    int abiBayB = -1;
    int abiOuterB = -1;
    std::vector<int> bestRoots;
    SubPairVec collectedSubstituents;
    std::set<int> substituentBearingNodes;
    std::set<int> principalRingAtomsSet;
    bool hasUnsupportedSubstituentPre = false;
    std::set<int> fusedHandledStereoPre;
    BondPairSet fusedHandledBondsPre;
    LocantMap periphMapN4Precomp;
    bool periphMapN4PrecompValid = false;
    std::vector<LocantMap> tiedPeriphMaps;
    LocantMap winningPeriphMap;
    bool scoreInit = false;
    QString bestFinalName;
};

struct LinearCandArgs {
    RingType t = RingType::BENZENE;
    const std::vector<int> &hNodes;
    int rSize = 0;
    const std::vector<int> &rCycle;
    const LocantMap &periphMap;
    int totalRings = 0;
    bool periphMapValid = false;
};

bool setupLinearChainAndCarbocycles(const FusionChainQuery &q, LinearFusionState &st, std::vector<RingSystemNameResult> &earlyOut);
bool reclassifyLinearHeterocycles(const FusionChainQuery &q, LinearFusionState &st, std::vector<RingSystemNameResult> &earlyOut);
IntVecVec buildLinearRingCandidates(const Graph &g, const LinearCandArgs &args);
bool selectLinearFusionRoots(const FusionChainQuery &q, LinearFusionState &st);
BuiltFusedInput buildLinearFusedSystemInput(const Graph &g, const LinearFusionState &st);
bool precompLinearAndCheckRetained(const FusionChainQuery &q, LinearFusionState &st, std::vector<RingSystemNameResult> &earlyOut);
bool runLinearFusionBlockSearch(const FusionChainQuery &q, LinearFusionState &st);
std::vector<RingSystemNameResult> nameLinearChainFusionImpl(const FusionChainQuery &q);

struct BranchingSaturationResult {
    bool success = false;
    std::set<int> hydroNodes;
    std::vector<int> indicatedHCandidates;
};

struct AttachedComponent {
    QString prefix;
    QString sortKey;
    QString locant;
    bool locantOmittable = false;
    RingType ringType = RingType::BENZENE;
};

struct BranchingFusionState {
    int N = 0;
    int N_d = 0;
    int parentRing = 0;
    int maxLevel = 0;
    FusedRingSystemInput detectedInputGraph;
    IntVecVec shared;
    IntVec3D sharedNodesPairs;
    RingNodeSetVec nodesN_d;
    RingNodeSetVec allMoleculeRings;
    std::set<int> allSystemNodesUnion;
    IntVecVec cyclesN_d;
    IntVecVec rHeteroN_d;
    std::vector<RingType> typesN_d;
    BranchingSaturationResult satModel;
    SubPairVec collectedSubstituents;
    std::set<int> substituentBearingNodes;
    std::set<int> principalRingAtomsSet;
    std::set<int> branchingHandledStereo;
    BondPairSet branchingHandledBonds;
    bool hasSaturatedNonSixBranch = false;
    LocantMap periphNum;
    IntVecVec fusionAdj;
    FusionPairMap fusionAtomsMap;
    QString parentBaseName;
    IntVecVec levels;
    std::vector<int> ringLevel;
    IntVecVec children;
    std::vector<std::vector<AttachedComponent>> levelComponents;
};

BranchingSaturationResult modelBranchingSystemSaturation(
    const Graph &g,
    const RingNodeSetVec &nodesN_d,
    const std::set<int> &allSystemNodes,
    int freeValenceAtom,
    const FusedParentContext *parentCtx);

bool setupAndClassifyBranchingRings(const FusionChainQuery &q, BranchingFusionState &st, std::vector<RingSystemNameResult> &earlyOut);
bool prepareBranchingParentAndTree(const FusionChainQuery &q, BranchingFusionState &st, std::vector<RingSystemNameResult> &earlyOut);
bool buildBranchingAttachedDescriptors(const FusionChainQuery &q, BranchingFusionState &st, std::vector<RingSystemNameResult> &earlyOut);
std::vector<RingSystemNameResult> nameBranchingFusionImpl(const FusionChainQuery &q);

} // namespace iupac_fusion
