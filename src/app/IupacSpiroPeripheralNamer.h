#pragma once

#include "GraphTypes.h"
#include <QString>
#include <map>
#include <set>

// Fused-ring peripheral numbering and spiro[a.b]alkane numbering helpers
// extracted verbatim from IupacNamer.cpp (Phase 13 WS2).

struct SpiroNumberingResult {
    bool success;
    QString error;
    std::map<int, QString> locantMap;
    QString baseStemName;
    int spiroAtom;
};

std::map<int, QString> computePeripheralNumbering(
    const Graph &g,
    const std::set<int> &ring1Nodes,
    const std::set<int> &ring2Nodes,
    int bhA,
    int bhB,
    const std::set<int> &substituentBearingNodes = {},
    bool preferIndicatedHydrogenLocant = false,
    const std::set<int> &principalGroupBearingNodes = {},
    const std::set<int> &hydroLocantBearingNodes = {});

std::map<int, QString> computePeripheralNumbering3Ring(
    const Graph &g,
    const std::set<int> &ring1,
    const std::set<int> &ring2,
    const std::set<int> &ring3,
    const std::set<int> &bridgeheads,
    const std::set<int> &substituentBearingNodes = {},
    bool preferIndicatedHydrogenLocant = false,
    const std::set<int> &hydroLocantBearingNodes = {},
    const std::set<int> &principalGroupBearingNodes = {},
    bool requireEndRingStart = false);

std::map<int, QString> computePeripheralNumberingForMol(int mol);

SpiroNumberingResult computeSpiroNumbering(
    const Graph &g,
    const std::set<int> &ring1Nodes,
    const std::set<int> &ring2Nodes,
    const std::set<int> &substituentBearingNodes = {},
    const std::set<int> &principalBearingNodes = {});
