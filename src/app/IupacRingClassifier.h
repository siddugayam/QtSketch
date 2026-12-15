#pragma once

#include "GraphTypes.h"
#include <QString>
#include <map>
#include <set>
#include <utility>
#include <vector>

// Monocyclic heterocycle & fusion-component classification, seniority ranking,
// Hantzsch-Widman stem assembly, and hydrogenation candidate enumeration
// extracted verbatim from IupacNamer.cpp (Phase 14 WS3).

enum class RingType {
    BENZENE, FURAN, THIOPHENE, SELENOPHENE, TELLUROPHENE, PYRROLE, PYRIDINE, PHOSPHININE,
    CYCLOALKANE, CYCLOALKENE, IMIDAZOLE, PYRIMIDINE, PYRAZOLE, OXAZOLE, ISOXAZOLE,
    THIAZOLE, ISOTHIAZOLE, SELENAZOLE, ISOSELENAZOLE, PYRIDAZINE, PYRAZINE,
    PIPERIDINE, PYRROLIDINE, PIPERAZINE, MORPHOLINE, THIOMORPHOLINE,
    IMIDAZOLIDINE, OXAZOLIDINE, ISOXAZOLIDINE, THIAZOLIDINE, ISOTHIAZOLIDINE, PYRAZOLIDINE,
    DIOXOLANE, DITHIOLANE, DIOXANE, DITHIANE, TETRAHYDROFURAN, TETRAHYDROTHIOPHENE,
    CYCLOPENTADIENE, CYCLOHEPTATRIENE, AZEPINE, OXEPINE, THIEPINE, SELENEPINE, TELLUREPINE,
    PYRAN, THIOPYRAN, GENERAL_HETEROCYCLE, LARGE_HETEROCYCLE
};

struct RingCHydrogenationCandidates {
    bool success = false;
    std::vector<int> hydroNodes;
    std::vector<std::vector<int>> oddRuns;
    std::vector<std::vector<int>> indicatedHCandidates;
};

int compareRingSeniority(const Graph &g, const std::set<int> &ring1, const std::set<int> &ring2);

QString hwGeneralRingStem(int ringSize, const std::vector<int> &heteroAtomicNumbers, bool saturated = false);
QString buildGeneralHeterocycleName(const Graph &g, const std::vector<int> &cand, int ringSize, bool saturated = false);
QString toFusionPrefix(const QString &name);
QString toFusionPrefixBracketed(const QString &name);
bool isOxineAzineExcluded(const Graph &g, const std::vector<int> &hNodes, int ringSize);
QString buildCanonicalGeneralHeterocycleName(const Graph &g, const std::vector<int> &ringCycle, const std::vector<int> &hNodes, bool saturated = false);

std::vector<int> findIndicatedHydrogenLocants(const Graph &g, const std::vector<int> &ringChain);
int findIndicatedHydrogenLocant(const Graph &g, const std::vector<int> &ringChain);
bool heteroatomAtSaturatedPosition(const Graph &g, const std::vector<int> &ringChain, int heteroNode);
bool tryGeneralHeterocycle(const Graph &g, const std::vector<int> &ringHeteroNodes, int ringSize, QString &outNameFragment);

QString getFusionPrefixShared(RingType t);
QString getBaseNameShared(RingType t);
bool classifyMancudeFusionComponent(const Graph &g, const std::vector<int> &ringHeteroNodes,
                                    int ringSize, const std::vector<int> &ringCycle,
                                    RingType &outType, QString &outNameRoot,
                                    bool allowPyrazine = false);

int pickAzolePyrrolicNitrogen(const Graph &g, const std::vector<int> &ringCycle, int h0, int h1);
QString formatMonocyclicHydroPrefix(const std::vector<int> &hydroNodes,
                                    const std::map<int, int> &graphIdToLocant,
                                    int ringSize,
                                    const QString &baseNameRoot,
                                    QString &outErrorMsg);
QString formatDihydroPyranIndicatedStem(const std::vector<int> &hydroNodes,
                                        const std::map<int, int> &graphIdToLocant,
                                        const QString &baseNameRoot,
                                        QString &outErrorMsg,
                                        const std::set<int> *preferredIndicatedHNodes = nullptr);

RingCHydrogenationCandidates computeRingCHydrogenationCandidates(
    const Graph &g, const std::vector<int> &ringCycle, int bridgehead1, int bridgehead2);
RingCHydrogenationCandidates computeRingCHydrogenationCandidatesMulti(
    const Graph &g, const std::vector<int> &ringCycle, const std::set<int> &allBridgeheads);

struct MonocyclicHeteroOptions {
    bool allowSaturated = false;
    std::vector<std::pair<int, int>> fusionBonds;
    std::vector<int> *outHydroNodes = nullptr;
};

bool classifyMonocyclicHeteroRing(const Graph &g,
                                  const std::vector<int> &ringHeteroNodes,
                                  int ringSize,
                                  const std::vector<int> &ringCycle,
                                  RingType &outType,
                                  QString &outNameRoot,
                                  QString &outErrorMsg,
                                  const MonocyclicHeteroOptions &opts = {});
