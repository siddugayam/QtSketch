#pragma once

#include "GraphTypes.h"
#include <QString>
#include <map>
#include <set>
#include <vector>

// Fused-ring peripheral numbering and spiro[a.b]alkane numbering helpers
// extracted verbatim from IupacNamer.cpp (Phase 13 WS2).

struct SpiroNumberingResult {
    bool success;
    QString error;
    std::map<int, QString> locantMap;
    QString baseStemName;
    int spiroAtom;
};

struct PeripheralNumberingOptions {
    std::set<int> substituentBearingNodes;
    std::set<int> indicatedHBearingNodes;
    bool preferIndicatedHydrogenLocant = false;
    std::set<int> hydroLocantBearingNodes;
    std::set<int> principalGroupBearingNodes;
    bool requireEndRingStart = false;
    bool autoNameUnhandledNeighbors = true;
    int mol = -1;
    const std::vector<std::set<int>> *allSSSRRings = nullptr;
    std::set<int> ignoredExocyclicNeighbors;
    std::map<int, std::vector<QString>> substituentCitationKeys;
};

std::map<int, QString> computePeripheralNumbering(
    const Graph &g,
    const std::set<int> &ring1Nodes,
    const std::set<int> &ring2Nodes,
    int bhA,
    int bhB,
    const PeripheralNumberingOptions &opts = {});

std::map<int, QString> computePeripheralNumbering3Ring(
    const Graph &g,
    const std::set<int> &ring1,
    const std::set<int> &ring2,
    const std::set<int> &ring3,
    const std::set<int> &bridgeheads,
    const PeripheralNumberingOptions &opts = {});

std::map<int, QString> computePeripheralNumberingForMol(int mol);

SpiroNumberingResult computeSpiroNumbering(
    const Graph &g,
    const std::set<int> &ring1Nodes,
    const std::set<int> &ring2Nodes,
    const std::set<int> &substituentBearingNodes = {},
    const std::set<int> &principalBearingNodes = {});
