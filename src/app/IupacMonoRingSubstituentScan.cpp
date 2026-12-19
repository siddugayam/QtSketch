#include "IupacCoreInternal.h"
#include <algorithm>
#include <vector>

namespace iupac_core {

namespace {

bool nodeHasMappedHeteroGroup(const ClassifyFGMapsRef &fg, int cNode) {
    return fg.carbonSulfonicAcid.count(cNode) ||
           fg.carbonSulfonamide.count(cNode) ||
           fg.carbonSulfonylHalide.count(cNode) ||
           fg.carbonSulfinylHalide.count(cNode) ||
           fg.carbonSulfinicAcid.count(cNode) ||
           fg.carbonSulfinamide.count(cNode) ||
           fg.carbonThiol.count(cNode) ||
           fg.carbonSelenol.count(cNode) ||
           fg.carbonTellurol.count(cNode) ||
           fg.carbonBoronicAcid.count(cNode) ||
           fg.carbonBorinicAcid.count(cNode) ||
           fg.carbonPhosphonicAcid.count(cNode) ||
           fg.carbonPhosphinicAcid.count(cNode) ||
           fg.carbonPhosphonicDihalide.count(cNode) ||
           fg.carbonArsonicAcid.count(cNode) ||
           fg.carbonArsinicAcid.count(cNode) ||
           fg.carbonArsonicDihalide.count(cNode) ||
           fg.carbonStibonicAcid.count(cNode) ||
           fg.carbonStibinicAcid.count(cNode) ||
           fg.carbonPhosphine.count(cNode);
}

GroupType mappedHeteroGroupForNode(const ClassifyFGMapsRef &fg, int cNode) {
    if (fg.carbonSulfonicAcid.count(cNode)) return GroupType::SULFONIC_ACID;
    if (fg.carbonSulfinicAcid.count(cNode)) return GroupType::SULFINIC_ACID;
    if (fg.carbonPhosphonicAcid.count(cNode)) return GroupType::PHOSPHONIC_ACID;
    if (fg.carbonPhosphinicAcid.count(cNode)) return GroupType::PHOSPHINIC_ACID;
    if (fg.carbonArsonicAcid.count(cNode)) return GroupType::ARSONIC_ACID;
    if (fg.carbonArsinicAcid.count(cNode)) return GroupType::ARSINIC_ACID;
    if (fg.carbonStibonicAcid.count(cNode)) return GroupType::STIBONIC_ACID;
    if (fg.carbonStibinicAcid.count(cNode)) return GroupType::STIBINIC_ACID;
    if (fg.carbonBoronicAcid.count(cNode)) return GroupType::BORONIC_ACID;
    if (fg.carbonBorinicAcid.count(cNode)) return GroupType::BORINIC_ACID;
    if (fg.carbonSulfonamide.count(cNode)) return GroupType::SULFONAMIDE;
    if (fg.carbonSulfinamide.count(cNode)) return GroupType::SULFINAMIDE;
    if (fg.carbonSulfonylHalide.count(cNode)) return GroupType::SULFONYL_HALIDE;
    if (fg.carbonSulfinylHalide.count(cNode)) return GroupType::SULFINYL_HALIDE;
    if (fg.carbonPhosphonicDihalide.count(cNode)) return GroupType::PHOSPHONIC_DIHALIDE;
    if (fg.carbonArsonicDihalide.count(cNode)) return GroupType::ARSONIC_DIHALIDE;
    if (fg.carbonThiol.count(cNode)) return GroupType::THIOL;
    if (fg.carbonSelenol.count(cNode)) return GroupType::SELENOL;
    if (fg.carbonTellurol.count(cNode)) return GroupType::TELLUROL;
    if (fg.carbonPhosphine.count(cNode)) return GroupType::PHOSPHINE;
    return GroupType::NONE;
}

bool neighborHasAcylDoubleBond(const Graph &g, int nNode, int excludeNode) {
    for (int nNei : g.nodes[nNode].neighbors) {
        if (nNei == excludeNode) continue;
        for (size_t m = 0; m < g.nodes[nNei].neighbors.size(); ++m) {
            int aZ = g.nodes[g.nodes[nNei].neighbors[m]].atomicNumber;
            if ((aZ == 8 || aZ == 16) && g.nodes[nNei].bondOrders[m] == 2) {
                return true;
            }
        }
    }
    return false;
}

bool isDirectExoChainCarbonGroup(const Graph &g, const std::set<int> &allSSSRNodes,
                                 int rNode, int nei) {
    const GraphNode &attachNode = g.nodes[nei];
    bool hasDoubleO = false, hasDoubleS = false, hasDoubleN = false;
    bool hasSingleO = false, hasSingleN = false, hasTripleN = false, hasHalogen = false;
    for (size_t k = 0; k < attachNode.neighbors.size(); ++k) {
        int aNei = attachNode.neighbors[k];
        int order = attachNode.bondOrders[k];
        int aZ = g.nodes[aNei].atomicNumber;
        if (aZ == 8 && order == 2) hasDoubleO = true;
        else if (aZ == 16 && order == 2) hasDoubleS = true;
        else if (aZ == 7 && order == 2) hasDoubleN = true;
        else if (aZ == 8 && order == 1) hasSingleO = true;
        else if (aZ == 7 && order == 1) hasSingleN = true;
        else if (aZ == 7 && order == 3) hasTripleN = true;
        else if (aZ == 9 || aZ == 17 || aZ == 35 || aZ == 53) hasHalogen = true;
    }

    bool isDirect = (hasDoubleO && hasSingleO) || (hasDoubleO && hasHalogen) ||
                    (hasDoubleO && hasSingleN) || hasTripleN ||
                    (hasDoubleO && attachNode.totalH >= 1) ||
                    (hasDoubleS && hasSingleN) || (hasDoubleS && attachNode.totalH >= 1) ||
                    (hasDoubleN && hasSingleN);
    if (isDirect && g.nodes[rNode].atomicNumber == 7 &&
        hasDoubleO && hasSingleN && !hasSingleO && !hasHalogen && !hasTripleN) {
        int cSingle = 0;
        int cOther = -1;
        for (size_t k = 0; k < attachNode.neighbors.size(); ++k) {
            int aNei = attachNode.neighbors[k];
            if (g.nodes[aNei].atomicNumber == 6 && attachNode.bondOrders[k] == 1) {
                ++cSingle;
                cOther = aNei;
            }
        }
        if (cSingle == 1 && cOther != -1 && !allSSSRNodes.count(cOther)) {
            isDirect = false;
        }
    }
    if ((attachNode.atomicNumber == 15 || attachNode.atomicNumber == 33) && hasDoubleO && hasSingleO) {
        int cCount = 0;
        for (int an : attachNode.neighbors) {
            if (g.nodes[an].atomicNumber == 6) cCount++;
        }
        if (cCount == 2) isDirect = false;
    }
    if (attachNode.atomicNumber == 5) {
        int cCount = 0;
        for (int an : attachNode.neighbors) {
            if (g.nodes[an].atomicNumber == 6) cCount++;
        }
        if (cCount == 2) isDirect = false;
    }
    return isDirect;
}

bool allowDirectOtherSubRing(const FusedRuntimeEnv &env, const std::set<int> &rNodes, int nei) {
    const Graph &g = env.g;
    if (env.allSSSRRings.size() < 3 || env.fgcSubScan->winningChainGroup == GroupType::NONE) {
        return false;
    }
    const std::set<int> *otherRingPtr = nullptr;
    int hitOtherCnt = 0;
    for (const auto &otherR : env.allSSSRRings) {
        if (&otherR != &rNodes && otherR.count(nei)) {
            otherRingPtr = &otherR;
            ++hitOtherCnt;
        }
    }
    if (hitOtherCnt != 1 || !otherRingPtr) return false;
    for (const auto &r3 : env.allSSSRRings) {
        if (&r3 == otherRingPtr) continue;
        for (int rn : *otherRingPtr) {
            if (r3.count(rn)) return false;
        }
    }
    if (iupacRingSeniorityRank(env, *otherRingPtr).second <= groupSeniorityRank(env.fgcSubScan->winningChainGroup)) {
        return false;
    }
    for (int on : *otherRingPtr) {
        for (int oNei : g.nodes[on].neighbors) {
            if (!otherRingPtr->count(oNei) && !rNodes.count(oNei) && env.allSSSRNodes.count(oNei)) {
                return false;
            }
            if (!otherRingPtr->count(oNei) && !env.allSSSRNodes.count(oNei) &&
                g.nodes[oNei].atomicNumber == 6 &&
                iupacChainReachesPrincipalGroup(env, on, oNei, true)) {
                return false;
            }
        }
    }
    return true;
}

} // namespace

bool iupacCarbonHasPrincipalGroup(const FusedRuntimeEnv &env, int cNode, bool ignoreRingNeighbors) {
    const Graph &g = env.g;
    if (g.nodes[cNode].atomicNumber != 6) return false;
    if (nodeHasMappedHeteroGroup(env.fg, cNode)) return true;

    const GraphNode &node = g.nodes[cNode];
    bool hasDoubleO = false, hasDoubleS = false, hasDoubleN = false, hasTripleN = false;
    bool hasOH = false, hasAmineN = false, isAttachedToEsterO = false;

    for (size_t k = 0; k < node.neighbors.size(); ++k) {
        int nei = node.neighbors[k];
        if (ignoreRingNeighbors && env.allSSSRNodes.count(nei)) continue;
        int order = node.bondOrders[k];
        int nZ = g.nodes[nei].atomicNumber;

        if (nZ == 8 && order == 2) hasDoubleO = true;
        else if (nZ == 16 && order == 2) hasDoubleS = true;
        else if (nZ == 7 && order == 2) hasDoubleN = true;
        else if (nZ == 7 && order == 3) hasTripleN = true;
        else if (nZ == 8 && order == 1) {
            if (g.nodes[nei].totalH >= 1 || g.nodes[nei].neighbors.size() == 1) {
                hasOH = true;
            } else {
                for (int acylC : g.nodes[nei].neighbors) {
                    if (acylC != cNode && g.nodes[acylC].atomicNumber == 6) {
                        for (size_t m = 0; m < g.nodes[acylC].neighbors.size(); ++m) {
                            if (g.nodes[acylC].bondOrders[m] == 2 &&
                                g.nodes[g.nodes[acylC].neighbors[m]].atomicNumber == 8) {
                                isAttachedToEsterO = true;
                                break;
                            }
                        }
                    }
                    if (isAttachedToEsterO) break;
                }
            }
        } else if (nZ == 7 && order == 1) {
            bool isNitroIsoOrAzide = false;
            auto azIt = env.fg.carbonAzide.find(cNode);
            if (azIt != env.fg.carbonAzide.end() &&
                std::find(azIt->second.begin(), azIt->second.end(), nei) != azIt->second.end()) {
                isNitroIsoOrAzide = true;
            }
            if (isIsocyanateNitrogen(nei, cNode, g) ||
                isNitroNitrogen(nei, cNode, g) ||
                isNitrosoNitrogen(nei, cNode, g)) {
                isNitroIsoOrAzide = true;
            }
            if (!isNitroIsoOrAzide && !neighborHasAcylDoubleBond(g, nei, cNode)) {
                hasAmineN = true;
            }
        }
    }

    return hasDoubleO || hasDoubleS || hasDoubleN || hasTripleN || hasOH || hasAmineN || isAttachedToEsterO;
}

bool iupacChainReachesPrincipalGroup(const FusedRuntimeEnv &env, int rAttachNode,
                                     int chainStartNode, bool ignoreRingNeighbors) {
    const Graph &g = env.g;
    std::vector<int> stack = {chainStartNode};
    std::set<int> visited = {rAttachNode, chainStartNode};
    std::set<int> chainSet;

    while (!stack.empty()) {
        int cur = stack.back();
        stack.pop_back();
        chainSet.insert(cur);
        for (int nei : g.nodes[cur].neighbors) {
            if (g.nodes[nei].atomicNumber == 6 && !env.allSSSRNodes.count(nei) && !visited.count(nei)) {
                visited.insert(nei);
                stack.push_back(nei);
            }
        }
    }

    return std::any_of(chainSet.begin(), chainSet.end(), [&](int c) {
        return iupacCarbonHasPrincipalGroup(env, c, ignoreRingNeighbors);
    });
}

int iupacMonoRingSubGroupRank(GroupType gt) {
    switch (gt) {
        case GroupType::ACID: return 1;
        case GroupType::SULFONIC_ACID: return 2;
        case GroupType::SULFINIC_ACID: return 3;
        case GroupType::PHOSPHONIC_ACID: return 4;
        case GroupType::PHOSPHINIC_ACID: return 5;
        case GroupType::ARSONIC_ACID: return 6;
        case GroupType::ARSINIC_ACID: return 7;
        case GroupType::STIBONIC_ACID: return 8;
        case GroupType::STIBINIC_ACID: return 9;
        case GroupType::BORONIC_ACID: return 10;
        case GroupType::BORINIC_ACID: return 11;
        case GroupType::ESTER: return 12;
        case GroupType::ACYL_HALIDE: return 13;
        case GroupType::SULFONYL_HALIDE: return 14;
        case GroupType::SULFINYL_HALIDE: return 15;
        case GroupType::PHOSPHONIC_DIHALIDE: return 16;
        case GroupType::ARSONIC_DIHALIDE: return 17;
        case GroupType::AMIDE: return 18;
        case GroupType::THIOAMIDE: return 19;
        case GroupType::SULFONAMIDE: return 20;
        case GroupType::SULFINAMIDE: return 21;
        case GroupType::HYDRAZIDE: return 22;
        case GroupType::AMIDINE: return 23;
        case GroupType::NITRILE: return 24;
        case GroupType::ALDEHYDE: return 25;
        case GroupType::THIAL: return 26;
        case GroupType::KETONE: return 27;
        case GroupType::THIONE: return 28;
        case GroupType::ALCOHOL: return 29;
        case GroupType::THIOL: return 30;
        case GroupType::SELENOL: return 31;
        case GroupType::TELLUROL: return 32;
        case GroupType::HYDROPEROXIDE: return 33;
        case GroupType::AMINE: return 34;
        case GroupType::IMINE: return 35;
        case GroupType::PHOSPHINE: return 36;
        default: return 37;
    }
}

GroupType iupacFindRingBestPrincipalGroup(const FusedRuntimeEnv &env, const std::set<int> &rNodes) {
    const Graph &g = env.g;
    const auto &carbonGroup = env.fgcSubScan->carbonGroup;
    GroupType ringBestGroup = GroupType::NONE;

    for (int rNode : rNodes) {
        if (g.nodes[rNode].atomicNumber != 6) continue;
        GroupType gt = mappedHeteroGroupForNode(env.fg, rNode);
        if (gt == GroupType::NONE && carbonGroup.count(rNode)) {
            GroupType cgt = carbonGroup.at(rNode);
            if (cgt == GroupType::ALCOHOL || cgt == GroupType::KETONE ||
                cgt == GroupType::THIONE || cgt == GroupType::IMINE) {
                gt = cgt;
            } else if (cgt == GroupType::AMINE) {
                for (size_t k = 0; k < g.nodes[rNode].neighbors.size(); ++k) {
                    int nei = g.nodes[rNode].neighbors[k];
                    if (!rNodes.count(nei) && g.nodes[nei].atomicNumber == 7 && g.nodes[rNode].bondOrders[k] == 1) {
                        if (!neighborHasAcylDoubleBond(g, nei, rNode) &&
                            !isAzideNitrogen(nei, rNode, g) &&
                            !isIsocyanateNitrogen(nei, rNode, g) &&
                            !isNitroNitrogen(nei, rNode, g) &&
                            !isNitrosoNitrogen(nei, rNode, g)) {
                            gt = GroupType::AMINE;
                            break;
                        }
                    }
                }
            }
        }
        if (gt != GroupType::NONE &&
            (ringBestGroup == GroupType::NONE || iupacMonoRingSubGroupRank(gt) < iupacMonoRingSubGroupRank(ringBestGroup))) {
            ringBestGroup = gt;
        }
        for (int nei : g.nodes[rNode].neighbors) {
            if (!rNodes.count(nei) && carbonGroup.count(nei) &&
                isExocyclicPrincipalCarbonOnRing(g, nei, carbonGroup.at(nei), rNodes)) {
                GroupType cgt = carbonGroup.at(nei);
                if (ringBestGroup == GroupType::NONE ||
                    iupacMonoRingSubGroupRank(cgt) < iupacMonoRingSubGroupRank(ringBestGroup)) {
                    ringBestGroup = cgt;
                }
            }
        }
    }
    return ringBestGroup;
}

void iupacScanMonoRingExoCandidates(const FusedRuntimeEnv &env, const std::set<int> &rNodes,
                                    MonoRingExoAttachScan &outScan) {
    outScan = {};
    const Graph &g = env.g;
    int directOtherRingAllowCount = 0;
    bool directOtherRingFailed = false;

    for (int rNode : rNodes) {
        for (size_t j = 0; j < g.nodes[rNode].neighbors.size(); ++j) {
            int nei = g.nodes[rNode].neighbors[j];
            if (rNodes.count(nei)) continue;

            bool isOtherRingDirect = false;
            for (const auto &otherR : env.allSSSRRings) {
                if (&otherR != &rNodes && otherR.count(nei)) {
                    isOtherRingDirect = true;
                    break;
                }
            }
            if (!isOtherRingDirect) {
                int nZ = g.nodes[nei].atomicNumber;
                bool isChainC = (nZ == 6 && !env.allSSSRNodes.count(nei));
                bool isEsterO = false;
                if (nZ == 8 && g.nodes[rNode].bondOrders[j] == 1) {
                    for (int oNei : g.nodes[nei].neighbors) {
                        if (oNei != rNode && g.nodes[oNei].atomicNumber == 6 && !env.allSSSRNodes.count(oNei)) {
                            for (size_t l = 0; l < g.nodes[oNei].neighbors.size(); ++l) {
                                if (g.nodes[oNei].bondOrders[l] == 2 &&
                                    g.nodes[g.nodes[oNei].neighbors[l]].atomicNumber == 8) {
                                    isEsterO = true;
                                    break;
                                }
                            }
                        }
                    }
                }
                if (isChainC) {
                    if (!isDirectExoChainCarbonGroup(g, env.allSSSRNodes, rNode, nei)) {
                        outScan.chainCCandidates.push_back({rNode, nei});
                        outScan.mainChainExoCount++;
                    } else {
                        outScan.hasDirectExoGroup = true;
                    }
                } else if (isEsterO) {
                    outScan.esterOCandidates.push_back({rNode, nei});
                    outScan.mainChainExoCount++;
                }
            } else if (allowDirectOtherSubRing(env, rNodes, nei)) {
                ++directOtherRingAllowCount;
            } else {
                directOtherRingFailed = true;
                outScan.validSubstituent = false;
            }
        }
    }

    if (directOtherRingAllowCount > 0) {
        const bool hasNonCarbonChainAttach = std::any_of(
            outScan.chainCCandidates.begin(), outScan.chainCCandidates.end(),
            [&g](const auto &cand) { return g.nodes[cand.first].atomicNumber != 6; });
        if (directOtherRingAllowCount != 1 ||
            env.fgcSubScan->winningChainGroup == GroupType::KETONE ||
            outScan.chainCCandidates.empty() ||
            !outScan.esterOCandidates.empty() ||
            hasNonCarbonChainAttach) {
            directOtherRingFailed = true;
        }
    }
    if (directOtherRingFailed) outScan.validSubstituent = false;

    if (outScan.esterOCandidates.size() == 1 && outScan.chainCCandidates.empty()) {
        outScan.attachRingNode = outScan.esterOCandidates[0].first;
        outScan.foundAttachChainNode = outScan.esterOCandidates[0].second;
    } else if (outScan.chainCCandidates.size() == 1 && outScan.esterOCandidates.empty()) {
        outScan.attachRingNode = outScan.chainCCandidates[0].first;
        outScan.foundAttachChainNode = outScan.chainCCandidates[0].second;
    } else if (outScan.chainCCandidates.size() > 1 && outScan.esterOCandidates.empty()) {
        std::vector<std::pair<int, int>> principalCandidates;
        for (const auto &cand : outScan.chainCCandidates) {
            if (iupacChainReachesPrincipalGroup(env, cand.first, cand.second, true)) {
                principalCandidates.push_back(cand);
            }
        }
        if (principalCandidates.size() == 1) {
            outScan.attachRingNode = principalCandidates[0].first;
            outScan.foundAttachChainNode = principalCandidates[0].second;
        } else {
            outScan.validSubstituent = false;
        }
    } else if (outScan.esterOCandidates.size() == 1 && !outScan.chainCCandidates.empty()) {
        const bool anyChainHasPrincipal = std::any_of(
            outScan.chainCCandidates.begin(), outScan.chainCCandidates.end(),
            [&](const auto &cand) { return iupacChainReachesPrincipalGroup(env, cand.first, cand.second, true); });
        if (!anyChainHasPrincipal) {
            outScan.attachRingNode = outScan.esterOCandidates[0].first;
            outScan.foundAttachChainNode = outScan.esterOCandidates[0].second;
        } else {
            outScan.validSubstituent = false;
        }
    } else if (!outScan.chainCCandidates.empty() || !outScan.esterOCandidates.empty()) {
        outScan.validSubstituent = false;
    }

    if (outScan.validSubstituent && outScan.hasDirectExoGroup &&
        outScan.foundAttachChainNode != -1 && g.nodes[outScan.foundAttachChainNode].atomicNumber == 8) {
        outScan.validSubstituent = false;
    }
}

} // namespace iupac_core
