#pragma once

#include "GraphTypes.h"
#include "IupacNamer.h"
#include "IupacOniumSaltNamer.h"
#include <QChar>
#include <QString>
#include <functional>
#include <map>
#include <set>
#include <utility>
#include <vector>

enum class Section4ParentKind {
    Amine,
    Amide,
    Sulfonamide,
    Sulfinamide,
    Imine,
    Thioamide,
    Hydrazide
};

struct Section4StereoState {
    const std::map<int, QChar> &atomCIP;
    const std::map<std::pair<int, int>, QChar> &bondCIP;
    std::set<int> *handledAtoms = nullptr;
    std::set<std::pair<int, int>> *handledBonds = nullptr;
};

struct Section4ChainParentQuery {
    const Graph &g;
    int mol = -1;
    std::set<int> seedCarbons;
    std::set<int> principalCarbons;
    std::set<int> excludeNodes;
    std::vector<std::pair<int, QString>> extraSubstituents;
    Section4ParentKind kind = Section4ParentKind::Amine;
    const std::vector<std::set<int>> *rings = nullptr;
    const Section4StereoState *stereo = nullptr;
    std::map<int, int> *outNodeLocants = nullptr;
};

struct Section4BranchQuery {
    const Graph &g;
    int mol = -1;
    int rootIdx = -1;
    int parentIdx = -1;
    const std::vector<std::set<int>> *rings = nullptr;
    std::set<int> forbiddenNodes;
    const Section4StereoState *stereo = nullptr;
};

struct Section4SubtreeContext {
    const Graph &g;
    int mol = -1;
    const std::vector<std::set<int>> &rings;
    const std::function<void()> &ensureStereoFn;
    Section4StereoState stereo;
    const std::set<int> &forbidden;
    bool *outErr = nullptr;
};

struct Section4Env {
    const Graph &g;
    int mol = -1;
    int ringCount = 0;
    const std::map<int, int> &indigoToGraphIdx;
    const std::function<void()> &ensureStereo;
    const std::map<int, QChar> &stereoByGraphId;
    std::function<const std::map<std::pair<int, int>, QChar> &()> getBondCIP;
};

struct Section4AmineSub {
    QString formatted;
    QString sortKey;
};

struct Section4RingAmineParentInput {
    const Section4Env &env;
    int nNode = -1;
    int ringNei = -1;
    const std::vector<std::set<int>> &sssrRings;
    Section4StereoState &stereo;
};

// Thin internal bridge helpers defined in IupacNamer.cpp
int iupacCountPlainAlkylChain(int startNode, int fromNode, const Graph &g);
int iupacCountCarbonSubtree(int startNode, int fromNode, const Graph &g);
QString iupacJoinPrefixAndParent(const QString &prefix, const QString &parentName);
QString iupacWrapCompoundSuffix(const QString &name, const QString &suffix);
bool iupacIsNitrosoNitrogen(int nNode, int fromCarbon, const Graph &g);
bool iupacIsEntirelyBracketEnclosed(const QString &s);
bool iupacIsSingleEnclosed(const QString &s);
bool iupacIsSimpleEsterHydrocarbylGroup(const Graph &g,
                                        int ar,
                                        int sO,
                                        const std::vector<std::set<int>> &allSSSRRings,
                                        const QString &groupName);
QString iupacFormatMultipliedEsterGroup(const QString &base, int cnt, bool isSimple);
QString iupacFormatMultipliedComplexOrSimpleSub(int count, const QString &name);
int iupacStereoDescriptorRank(QChar ch);
QString iupacNameSection4ChainParent(const Section4ChainParentQuery &q);
QString iupacNameSection4Branch(const Section4BranchQuery &q);
QString iupacNameAmineCandidateSub(const Graph &g,
                                   int attachC,
                                   int nei,
                                   const std::set<int> &candComp,
                                   const std::vector<std::set<int>> &rings,
                                   int mol);
QString iupacNameSection4Subtree(int rootIdx, int parentIdx, Section4SubtreeContext &ctx);
QString iupacFormatSection4AmideGroup(const QString &suffix,
                                      int nNode,
                                      int attachFromN,
                                      Section4SubtreeContext &ctx);

// Shared Section 4 amine utilities
std::vector<std::set<int>> iupacCollectGraphSSSRRings(int mol,
                                                      const std::map<int, int> &indigoToGraphIdx);
QString iupacFormatMultipliedAmineSubstituent(int count, const QString &name);
QString iupacAssembleGroupedAmineName(std::vector<Section4AmineSub> substituents,
                                      const QString &parentName);
bool iupacTryResolveRingAmineParent(const Section4RingAmineParentInput &in,
                                    QString &outParentName,
                                    QString &outRingStereoPfx,
                                    std::vector<Section4AmineSub> &outSubs);
bool iupacResolveExoRingAmineBareParent(const Section4Env &env,
                                        const std::vector<int> &atomsToRemove,
                                        const std::set<int> &branchAtomSet,
                                        QString &outBareParent,
                                        QString &outStereoPfx,
                                        bool &outStereoRejected);

// Extracted early-ion, organometallic, and Section 4 functional-class handlers
bool tryNameBareInorganicIonOrZeroCarbon(int mol, IupacResult &outRes);
bool tryNameChargedSingleElementIsotope(int mol, IupacResult &outRes);
bool tryNameStandaloneCarboxylateOrMixedAnion(int mol, IupacResult &outRes);
bool tryNameStandaloneStabilizedNitrogenAnion(int mol, IupacResult &outRes);
bool tryNameQuaternaryOxyacidZwitterion(int mol, IupacResult &outRes);
bool tryNameGroup12Organometallic(int mol,
                                  int ringCount,
                                  const Graph &g,
                                  const std::map<int, int> &indigoToGraphIdx,
                                  IupacResult &outRes);
// Section 4 functional-parent dispatch contract:
// Returning false means "decline and continue searching later handlers/fallbacks."
// Returning true stops the search immediately and returns outRes to the caller,
// including when outRes.success is false (explicit domain rejection). Partial
// structural matches that belong to later naming paths must return false.
bool tryNameSection4FunctionalParent(const Section4Env &env, IupacResult &outRes);

bool tryNameSection4Amidoxime(const Graph &g, IupacResult &outRes);
bool tryNameSection4NSubstitutedDiamine(const Section4Env &env, IupacResult &outRes);
bool tryNameSection4NSubstitutedAmine(const Section4Env &env, IupacResult &outRes);
bool tryNameSection4ExocyclicRingAmine(const Section4Env &env, IupacResult &outRes);
bool tryNameSection4CarbamateEster(const Section4Env &env, IupacResult &outRes);
bool tryNameSection4NSubstitutedAmide(const Section4Env &env, IupacResult &outRes);
bool tryNameSection4NSubstitutedSulfonamide(const Section4Env &env, IupacResult &outRes);
bool tryNameSection4NSubstitutedImine(const Section4Env &env, IupacResult &outRes);
bool tryNameSection4NSubstitutedAmidine(const Section4Env &env, IupacResult &outRes);
bool tryNameSection4SubstitutedGuanidine(const Section4Env &env, IupacResult &outRes);
bool tryNameSection4Urea(const Section4Env &env, IupacResult &outRes);
bool tryNameSection4ThioureaOrDisulfide(const Section4Env &env, IupacResult &outRes);
bool tryNameSection4AlkylPhosphateOrSulfate(const Section4Env &env, IupacResult &outRes);
bool tryNameSection4NSubstitutedThioamide(const Section4Env &env, IupacResult &outRes);
bool tryNameSection4NSubstitutedHydrazide(const Section4Env &env, IupacResult &outRes);
bool tryNameDinuclearSulfurOxoacid(const Graph &g, IupacResult &outRes);
