#include "IupacCoreInternal.h"
#include "NameAssembly.h"
#include "IupacSpecialtyFunctionalNamer.h"
#include "IupacSpiroPeripheralNamer.h"
#include "indigo.h"
#include <QRegularExpression>
#include <QStringList>
#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <set>
#include <tuple>
#include <vector>

namespace iupac_core {

bool iupacPrepareMonocyclicAndHeteroAcids(const FusedRuntimeEnv &env, const Phase2CallbackEnv &p2,
                                          MonocyclicWorkState &st) {
    const int mol = env.mol;
    const auto &indigoToGraphIdx = env.indigoToGraphIdx;
    const Graph &g = env.g;
    const auto &allSSSRNodes = env.allSSSRNodes;
    const auto &allSSSRRings = env.allSSSRRings;
    const auto &carbonBorinicAcid = env.fg.carbonBorinicAcid;
    const auto &allBorinicAcids = env.allBorinicAcids;
    const auto &carbonPhosphinicAcid = env.fg.carbonPhosphinicAcid;
    const auto &carbonArsinicAcid = env.fg.carbonArsinicAcid;
    const auto &carbonStibinicAcid = env.fg.carbonStibinicAcid;
    auto &phase2ForcedRingNodeSet = p2.phase2ForcedRingNodeSet;
    auto &ringNodeSet = st.ringNodeSet;
    auto &ringSize = st.ringSize;
    auto &ringCycle = st.ringCycle;
    auto &ringBonds = st.ringBonds;
    auto &ringHeteroNodes = st.ringHeteroNodes;
    auto &rType = st.rType;
    auto &parentNameRoot = st.parentNameRoot;
    auto &monocyclicHydroNodes = st.monocyclicHydroNodes;
    auto &fgc = st.fgc;
    auto &combinedWinner = st.combinedWinner;
    auto &winningRingGroup = st.winningRingGroup;
    auto &winningType = st.winningType;
    auto &carbonGroup = st.fgc.carbonGroup;
    // --- Phase 2: Monocyclic Ring Path (ringCount == 1) ---
    if (!phase2ForcedRingNodeSet.empty()) {
        ringNodeSet = phase2ForcedRingNodeSet;
    } else {
        int sssrIter = indigoIterateSSSR(mol);
        if (sssrIter < 0) {
            { st.earlyResult = IupacResult{false, "", "Failed to iterate SSSR rings."}; return false; }
        }
        int subMol = indigoNext(sssrIter);
        if (subMol <= 0) {
            indigoFree(sssrIter);
            { st.earlyResult = IupacResult{false, "", "Failed to extract ring submolecule."}; return false; }
        }
    
        std::set<int> ringIndigoAtomIndices;
        int ringAtomIter = indigoIterateAtoms(subMol);
        int ringAtomHandle = 0;
        while ((ringAtomHandle = indigoNext(ringAtomIter)) != 0) {
            int idx = indigoIndex(ringAtomHandle);
            ringIndigoAtomIndices.insert(idx);
            indigoFree(ringAtomHandle);
        }
        indigoFree(ringAtomIter);
        indigoFree(subMol);
        indigoFree(sssrIter);
    
        for (int idx : ringIndigoAtomIndices) {
            if (indigoToGraphIdx.count(idx)) {
                ringNodeSet.insert(indigoToGraphIdx.at(idx));
            }
        }
    }

    ringSize = static_cast<int>(ringNodeSet.size());
    if (ringSize < 3 || ringSize > 40 || chainRoot(ringSize).isEmpty()) {
        { st.earlyResult = IupacResult{false, "", "Ring size is outside the supported range for Phase 2."}; return false; }
    }

    int startNode = *ringNodeSet.begin();
    int current = startNode;
    int previous = -1;

    for (int step = 0; step < ringSize; ++step) {
        ringCycle.push_back(current);
        int nextNode = -1;
        for (int nei : g.nodes[current].neighbors) {
            if (ringNodeSet.count(nei) && nei != previous) {
                nextNode = nei;
                break;
            }
        }
        if (nextNode == -1) break;
        previous = current;
        current = nextNode;
    }

    if (static_cast<int>(ringCycle.size()) != ringSize) {
        { st.earlyResult = IupacResult{false, "", "Failed to extract valid ring cycle."}; return false; }
    }

    using RingBond = MonocyclicRingBond;
    for (const auto &gb : g.bonds) {
        if (ringNodeSet.count(gb.u) && ringNodeSet.count(gb.v)) {
            ringBonds.push_back({gb.u, gb.v, gb.order});
        }
    }

    for (int nodeIdx : ringNodeSet) {
        if (g.nodes[nodeIdx].atomicNumber != 6) {
            ringHeteroNodes.push_back(nodeIdx);
        }
    }


    if (!ringHeteroNodes.empty()) {
        QString classErr;
        MonocyclicHeteroOptions mhOpts;
        mhOpts.allowSaturated = true;
        mhOpts.outHydroNodes = &monocyclicHydroNodes;
        if (!classifyMonocyclicHeteroRing(g, ringHeteroNodes, ringSize, ringCycle, rType, parentNameRoot, classErr, mhOpts)) {
            { st.earlyResult = IupacResult{false, "", classErr}; return false; }
        }
    } else {
        bool allAromatic = true;
        bool allSingle = true;
        bool hasDouble = false;
        bool hasTriple = false;

        for (const auto &rb : ringBonds) {
            if (rb.order != 4) allAromatic = false;
            if (rb.order != 1) allSingle = false;
            if (rb.order == 2) hasDouble = true;
            if (rb.order == 3) hasTriple = true;
        }

        if (hasTriple) {
            { st.earlyResult = IupacResult{false, "", "Cycloalkynes are not supported in Phase 2."}; return false; }
        }

        if (ringSize == 6 && (allAromatic || (!allSingle && !hasDouble))) {
            rType = RingType::BENZENE; parentNameRoot = "benzene";
        } else if (allSingle) {
            rType = RingType::CYCLOALKANE; parentNameRoot = "cyclo" + chainRoot(ringSize) + "ane";
        } else {
            rType = RingType::CYCLOALKENE; parentNameRoot = "cyclo" + chainRoot(ringSize);
        }
    }

    fgc = iupacClassifyFunctionalGroupsImpl(ClassifyFGQuery{g, mol, ringNodeSet, allSSSRRings, env.fg});
    if (fgc.hasEarlyResult) { st.earlyResult = fgc.earlyResult; return false; }
    combinedWinner = fgc.combinedWinner;
    winningRingGroup = fgc.winningRingGroup;
    if (combinedWinner == GroupType::BORINIC_ACID) {
        int bNode = -1;
        for (const auto &pair : carbonBorinicAcid) { bNode = pair.second; break; }
        if (bNode == -1 && !allBorinicAcids.empty()) bNode = *allBorinicAcids.begin();
        if (bNode != -1) {
            std::vector<QString> subNames;
            for (int nei : g.nodes[bNode].neighbors) {
                int nz = g.nodes[nei].atomicNumber;
                if (nz == 6) {
                    if (ringNodeSet.count(nei)) {
                        subNames.push_back(nameRingAsSubstituent({g, ringNodeSet, nei, bNode, allSSSRRings, ringNodeSet, {}, nullptr, {}, {}, nullptr, mol}));
                    } else {
                        subNames.push_back(nameBranchGraph({g, nei, bNode, allSSSRRings, ringNodeSet, {}, nullptr, mol}));
                    }
                } else if ((nz == 9 || nz == 17 || nz == 35 || nz == 53) &&
                           g.nodes[nei].neighbors.size() == 1 && g.nodes[nei].bondOrders[0] == 1) {
                    subNames.push_back(halogenPrefix(nz));
                }
            }
            if (subNames.size() == 2) {
                QString name1 = subNames[0];
                QString name2 = subNames[1];
                if (!name1.isEmpty() && !name2.isEmpty()) {
                    auto stripBrackets = [](QString s) {
                        if (s.startsWith("(") && s.endsWith(")")) return s.mid(1, s.length() - 2);
                        if (s.startsWith("[") && s.endsWith("]")) return s.mid(1, s.length() - 2);
                        return s;
                    };
                    QString clean1 = stripBrackets(name1);
                    QString clean2 = stripBrackets(name2);
                    QString fullName;
                    if (clean1 == clean2) {
                        fullName = "di" + clean1 + "borinic acid";
                    } else {
                        QString a = alphabetizationKey(clean1).toLower() < alphabetizationKey(clean2).toLower() ? clean1 : clean2;
                        QString b = alphabetizationKey(clean1).toLower() < alphabetizationKey(clean2).toLower() ? clean2 : clean1;
                        fullName = a + "(" + b + ")borinic acid";
                    }
                    { st.earlyResult = IupacResult{true, fullName, ""}; return false; }
                }
            }
        }
        { st.earlyResult = IupacResult{false, "", "Unsupported borinic acid geometry."}; return false; }
    }
    if (combinedWinner == GroupType::PHOSPHINIC_ACID) {
        int pNode = -1;
        for (const auto &pair : carbonPhosphinicAcid) { pNode = pair.second; break; }
        if (pNode != -1) {
            std::vector<int> pCarbons;
            for (int nei : g.nodes[pNode].neighbors) {
                if (g.nodes[nei].atomicNumber == 6) pCarbons.push_back(nei);
            }
            if (pCarbons.size() == 2) {
                auto nameOneBranch = [&](int pc) {
                    if (ringNodeSet.count(pc)) {
                        return nameRingAsSubstituent({g, ringNodeSet, pc, pNode, allSSSRRings, ringNodeSet, {}, nullptr, {}, {}, nullptr, mol});
                    }
                    return nameBranchGraph({g, pc, pNode, allSSSRRings, ringNodeSet, {}, nullptr, mol});
                };
                QString name1 = nameOneBranch(pCarbons[0]);
                QString name2 = nameOneBranch(pCarbons[1]);
                if (!name1.isEmpty() && !name2.isEmpty()) {
                    auto stripBrackets = [](QString s) {
                        if (s.startsWith("(") && s.endsWith(")")) return s.mid(1, s.length() - 2);
                        if (s.startsWith("[") && s.endsWith("]")) return s.mid(1, s.length() - 2);
                        return s;
                    };
                    QString clean1 = stripBrackets(name1);
                    QString clean2 = stripBrackets(name2);
                    QString fullName;
                    if (clean1 == clean2) {
                        fullName = "di" + clean1 + "phosphinic acid";
                    } else {
                        QString a = alphabetizationKey(clean1).toLower() < alphabetizationKey(clean2).toLower() ? clean1 : clean2;
                        QString b = alphabetizationKey(clean1).toLower() < alphabetizationKey(clean2).toLower() ? clean2 : clean1;
                        fullName = a + "(" + b + ")phosphinic acid";
                    }
                    { st.earlyResult = IupacResult{true, fullName, ""}; return false; }
                }
            }
        }
        { st.earlyResult = IupacResult{false, "", "Unsupported phosphinic acid geometry."}; return false; }
    }
    if (combinedWinner == GroupType::ARSINIC_ACID) {
        int asNode = -1;
        for (const auto &pair : carbonArsinicAcid) { asNode = pair.second; break; }
        if (asNode != -1) {
            std::vector<int> asCarbons;
            for (int nei : g.nodes[asNode].neighbors) {
                if (g.nodes[nei].atomicNumber == 6) asCarbons.push_back(nei);
            }
            if (asCarbons.size() == 2) {
                auto nameOneBranch = [&](int pc) {
                    if (ringNodeSet.count(pc)) {
                        return nameRingAsSubstituent({g, ringNodeSet, pc, asNode, allSSSRRings, ringNodeSet, {}, nullptr, {}, {}, nullptr, mol});
                    }
                    return nameBranchGraph({g, pc, asNode, allSSSRRings, ringNodeSet, {}, nullptr, mol});
                };
                QString name1 = nameOneBranch(asCarbons[0]);
                QString name2 = nameOneBranch(asCarbons[1]);
                if (!name1.isEmpty() && !name2.isEmpty()) {
                    auto stripBrackets = [](QString s) {
                        if (s.startsWith("(") && s.endsWith(")")) return s.mid(1, s.length() - 2);
                        if (s.startsWith("[") && s.endsWith("]")) return s.mid(1, s.length() - 2);
                        return s;
                    };
                    QString clean1 = stripBrackets(name1);
                    QString clean2 = stripBrackets(name2);
                    QString fullName;
                    if (clean1 == clean2) {
                        fullName = "di" + clean1 + "arsinic acid";
                    } else {
                        QString a = alphabetizationKey(clean1).toLower() < alphabetizationKey(clean2).toLower() ? clean1 : clean2;
                        QString b = alphabetizationKey(clean1).toLower() < alphabetizationKey(clean2).toLower() ? clean2 : clean1;
                        fullName = a + "(" + b + ")arsinic acid";
                    }
                    { st.earlyResult = IupacResult{true, fullName, ""}; return false; }
                }
            }
        }
        { st.earlyResult = IupacResult{false, "", "Unsupported arsinic acid geometry."}; return false; }
    }
    if (combinedWinner == GroupType::STIBINIC_ACID) {
        int sbNode = -1;
        for (const auto &pair : carbonStibinicAcid) { sbNode = pair.second; break; }
        if (sbNode != -1) {
            std::vector<int> sbCarbons;
            for (int nei : g.nodes[sbNode].neighbors) {
                if (g.nodes[nei].atomicNumber == 6) sbCarbons.push_back(nei);
            }
            if (sbCarbons.size() == 2) {
                auto nameOneBranch = [&](int sbc) {
                    if (ringNodeSet.count(sbc)) {
                        return nameRingAsSubstituent({g, ringNodeSet, sbc, sbNode, allSSSRRings, ringNodeSet, {}, nullptr, {}, {}, nullptr, mol});
                    }
                    return nameBranchGraph({g, sbc, sbNode, allSSSRRings, ringNodeSet, {}, nullptr, mol});
                };
                QString name1 = nameOneBranch(sbCarbons[0]);
                QString name2 = nameOneBranch(sbCarbons[1]);
                if (!name1.isEmpty() && !name2.isEmpty()) {
                    auto stripBrackets = [](QString s) {
                        if (s.startsWith("(") && s.endsWith(")")) return s.mid(1, s.length() - 2);
                        if (s.startsWith("[") && s.endsWith("]")) return s.mid(1, s.length() - 2);
                        return s;
                    };
                    QString clean1 = stripBrackets(name1);
                    QString clean2 = stripBrackets(name2);
                    QString fullName;
                    if (clean1 == clean2) {
                        fullName = "di" + clean1 + "stibinic acid";
                    } else {
                        QString a = alphabetizationKey(clean1).toLower() < alphabetizationKey(clean2).toLower() ? clean1 : clean2;
                        QString b = alphabetizationKey(clean1).toLower() < alphabetizationKey(clean2).toLower() ? clean2 : clean1;
                        fullName = a + "(" + b + ")stibinic acid";
                    }
                    { st.earlyResult = IupacResult{true, fullName, ""}; return false; }
                }
            }
        }
        { st.earlyResult = IupacResult{false, "", "Unsupported stibinic acid geometry."}; return false; }
    }
    if (combinedWinner != GroupType::NONE) {
        bool skipOtherRingHijack = false;
        if (!phase2ForcedRingNodeSet.empty()) {
            auto rankOfGroup = [](GroupType gt) -> int {
                return (gt == GroupType::NONE) ? 99 : groupSeniorityRank(gt);
            };
            int candBestRank = iupacRingSeniorityRank(env, ringNodeSet).second;
            int otherRingBestRank = 99;
            for (const auto &r : allSSSRRings) {
                if (r == ringNodeSet) continue;
                otherRingBestRank = std::min(otherRingBestRank, iupacRingSeniorityRank(env, r).second);
            }
            bool hasTrueAcyclicSenior = false;
            for (const auto &pr : carbonGroup) {
                int pc = pr.first;
                GroupType gt = pr.second;
                if (gt == GroupType::NONE) continue;
                int rk = rankOfGroup(gt);
                if (rk > candBestRank) continue;
                if (ringNodeSet.count(pc)) continue;
                if (allSSSRNodes.count(pc)) continue;
                bool exoToOtherRing = false;
                if (isExocyclicCarbonConsumingGroup(gt)) {
                    for (int nei : g.nodes[pc].neighbors) {
                        if (allSSSRNodes.count(nei) && !ringNodeSet.count(nei)) {
                            exoToOtherRing = true; break;
                        }
                    }
                }
                if (!exoToOtherRing) {
                    bool attachedToCurrentRing = isExocyclicPrincipalCarbonOnRing(g, pc, gt, ringNodeSet);
                    if (!attachedToCurrentRing && gt == GroupType::AMINE) {
                        for (int nei : g.nodes[pc].neighbors) {
                            if (ringNodeSet.count(nei)) { attachedToCurrentRing = true; break; }
                        }
                        if (!attachedToCurrentRing && candBestRank == 34 && candBestRank < otherRingBestRank) {
                            for (size_t ni = 0; ni < g.nodes[pc].neighbors.size() && !attachedToCurrentRing; ++ni) {
                                int nNode = g.nodes[pc].neighbors[ni];
                                if (g.nodes[nNode].atomicNumber == 7 && g.nodes[pc].bondOrders[ni] == 1) {
                                    for (int nn : g.nodes[nNode].neighbors) {
                                        if (ringNodeSet.count(nn)) { attachedToCurrentRing = true; break; }
                                    }
                                }
                            }
                        }
                    }
                    bool subordAmineOnSharedN = false;
                    if (gt == GroupType::AMINE && candBestRank == 34 && g.nodes[pc].neighbors.size() <= 4) {
                        int heavyC = 0;
                        bool bondedToRingLinkingN = false;
                        for (int nei : g.nodes[pc].neighbors) {
                            int nz = g.nodes[nei].atomicNumber;
                            if (nz == 6) heavyC++;
                            else if (nz == 7) {
                                for (int nn : g.nodes[nei].neighbors) {
                                    if (nn != pc && allSSSRNodes.count(nn) && !ringNodeSet.count(nn)) {
                                        bondedToRingLinkingN = true;
                                    }
                                }
                            }
                        }
                        if (heavyC == 0 && bondedToRingLinkingN) subordAmineOnSharedN = true;
                    }
                    if (!attachedToCurrentRing && !subordAmineOnSharedN) { hasTrueAcyclicSenior = true; break; }
                }
            }
            if (!hasTrueAcyclicSenior && candBestRank < 99 && candBestRank <= otherRingBestRank) {
                skipOtherRingHijack = true;
            }
        }
        if (!skipOtherRingHijack) {
            IupacResult chainWinRes;
            if (iupacRunChainParentSeniorDispatch(env, ringNodeSet, fgc, chainWinRes)) {
                st.earlyResult = chainWinRes;
                return false;
            }
        }
    }

    winningType = winningRingGroup;
    if (winningType != GroupType::NONE) {
        for (const auto &pair : carbonGroup) {
            if (pair.second == winningType &&
                isExocyclicPrincipalCarbonOnRing(g, pair.first, winningType, ringNodeSet)) {
                st.principalCarbons.insert(pair.first);
            }
        }
    }

    return true;
}

} // namespace iupac_core
