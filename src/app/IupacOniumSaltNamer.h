#pragma once

#include "GraphTypes.h"
#include "IupacNamer.h"
#include <QString>
#include <map>
#include <set>
#include <vector>

struct PyridiniumCutQuery {
    const Graph &locG;
    int mol = -1;
    const std::vector<std::set<int>> &locRings;
    int nG = -1;
    const std::set<int> &pRing;
    const std::set<int> &qSubGSet;
};

// Thin internal bridge helpers defined in IupacNamer.cpp
QString iupacHalogenPrefix(int z);
QString iupacHalogenSuffixWord(int z);
bool iupacMolHasStereoOrCisTrans(int mol);
bool iupacMolHasEffectiveCipStereo(int mol);
bool iupacNameHasStereoDescriptor(const QString &name);
QString iupacEncloseForParenNesting(const QString &tok);
QString iupacFormatMononuclearPrefix(const std::map<QString, int> &subCounts);
QString iupacNameSimpleBranch(const Graph &g,
                              int rootIdx,
                              int parentIdx,
                              const std::vector<std::set<int>> &rings,
                              const std::set<int> &forbidden,
                              int mol);
IupacResult iupacGenerateNameDemotingRingAtom(int mol, int demoteIndigoIdx);
QString iupacNameSubstitutedPyridiniumCut(const PyridiniumCutQuery &q);
bool iupacBuildCloneRemovalList(int srcMol,
                                int cloneMol,
                                const std::set<int> &removeHeavySrc,
                                std::map<int, int> &outSrcToClone,
                                std::vector<int> &outCloneRemove);

// Extracted P-77 salt, onium, quaternary ammonium, and mesoionic namers
bool tryNameP77MultiComponentSalt(int mol, int numComponents, IupacResult &outRes);
bool tryNameCyclicOrZwitterionQuat(int mol, IupacResult &outRes);
bool tryNameSpiroQuaternaryCation(int mol,
                                  int nIdxSR,
                                  int nGIdx,
                                  const Graph &locG,
                                  const std::vector<std::set<int>> &locRings,
                                  IupacResult &outRes);
bool tryNameQuaternaryOrAziniumSubstituentViaProxy(int mol, IupacResult &outRes);
bool tryNameExocyclicIminiumOrSulfonium(int mol, IupacResult &outRes);
bool tryNameAcyclicPhosphoniumOrSulfonium(int mol, IupacResult &outRes);
bool tryNameProtonatedAmineCation(int mol, IupacResult &outRes);
bool tryNameMonoQuaternaryAmmonium(int mol, IupacResult &outRes);
bool tryNameBisQuaternaryAmmonium(int mol, IupacResult &outRes);
bool tryNameMesoionicCarbamateZwitterion(int mol, IupacResult &outRes);
