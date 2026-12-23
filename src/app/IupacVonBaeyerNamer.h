#pragma once

#include "GraphTypes.h"
#include "NamingTypes.h"
#include <QChar>
#include <QString>
#include <map>
#include <set>
#include <utility>
#include <vector>

// Hantzsch-Widman / skeletal replacement tables and Von Baeyer / retained-cage
// naming engine extracted verbatim from IupacNamer.cpp (Phase 13 WS2).

int hwSeniorityRank(int z);
QString hwAPrefix(int z);
QString buildSkeletalReplacementPrefix(const std::map<int, std::vector<int>> &locantsByZ, bool omitSingleLocant);

struct SecondaryBridgeDesc {
    int length = 0;
    int locant1 = 0; // lower superscript locant
    int locant2 = 0; // higher superscript locant
    int dependencyTier = 0; // 0 = independent, >= 1 = dependent
};

struct NumberingCand {
    std::map<int, int> locantOf;
    std::vector<int> secondaryBridgeLocantsSorted;
    std::vector<std::pair<int, int>> secondaryBridgeLocantsCited;
    std::vector<SecondaryBridgeDesc> secondaryBridges;
    std::vector<int> heteroatomLocants;
    std::vector<int> heteroatomSeniorityLocants;
    std::vector<int> principalLocants;
    std::vector<std::pair<int, int>> doubleBondLocants;
    std::vector<std::pair<int, int>> tripleBondLocants;
    std::vector<int> subLocants;
    std::vector<std::pair<QString, int>> namedSubs;
};

struct BicyclicEvalResult {
    bool valid = false;
    QString error;
    std::vector<int> lengths;
    int totalCarbons = 0;
    std::vector<NumberingCand> bestCands;
    std::vector<NumberingCand> allCands;
};

struct PolycyclicEvalResult {
    bool valid = false;
    QString error;
    int ringCount = 0;
    std::vector<int> mainRingAndBridgeLengths;
    std::vector<SecondaryBridgeDesc> secondaryBridges;
    int totalCarbons = 0;
    std::vector<NumberingCand> bestCands;
    std::vector<NumberingCand> allCands;
};

struct RetainedCageResult {
    bool valid = false;
    QString baseName; // "adamantane" or "cubane"
    std::vector<int> ringNodesVec;
    std::vector<std::vector<int>> ringAdj;
    std::vector<std::vector<int>> allMappings; // each mapping has mapping[u] = refNodeIdx (0-based)
};

NumberingCand pickCanonicalVonBaeyerCand(
    const std::vector<NumberingCand> &cands,
    const std::map<int, QChar> &stereoByGraphId);

BicyclicEvalResult evaluateBicyclicSystem(
    const Graph &g,
    const std::set<int> &ringUnionNodes,
    const std::vector<std::pair<int, QString>> &ringSubstituents,
    const std::set<int> &principalRingAtoms = {});

QString buildBicyclicBaseName(
    const Graph &g,
    const std::set<int> &ringUnionNodes,
    const BicyclicEvalResult &evalRes,
    const NumberingCand &cand,
    bool &outRejectedAsMancudeFusion,
    bool allowUnsaturatedOrtho = false);

QString buildPolycyclicBaseName(
    const Graph &g,
    const std::set<int> &ringUnionNodes,
    const PolycyclicEvalResult &evalRes,
    const NumberingCand &cand,
    bool &outRejectedAsMancudeFusion);

bool lessDoubleBondLocants(
    const std::vector<std::pair<int, int>> &a,
    const std::vector<std::pair<int, int>> &b);

int countRingHeteroatoms(const Graph &g, const std::set<int> &nodeSet);

std::vector<Graph> buildVonBaeyerCandidateGraphs(
    const Graph &g,
    const std::set<int> &ringUnionNodes,
    bool allowHeteroatoms,
    bool allowSingle6Aromatic,
    int mol = -1,
    const std::map<int, int> *indigoToGraphIdx = nullptr,
    bool allowGeneralDearomatize = false);

std::vector<Graph> buildBicyclicCandidateGraphs(
    const Graph &g,
    int mol,
    const std::map<int, int> *indigoToGraphIdx,
    const std::set<int> &ringUnionNodes,
    bool allowAromaticRing);

PolycyclicEvalResult evaluatePolycyclicVonBaeyerSystem(
    const Graph &g,
    const std::set<int> &ringUnionNodes,
    const std::vector<std::pair<int, QString>> &ringSubstituents,
    const std::set<int> &principalRingAtoms = {});

RetainedCageResult evaluateRetainedCageSystem(
    const Graph &g,
    const std::set<int> &cageNodes,
    int ringCount = -1);
