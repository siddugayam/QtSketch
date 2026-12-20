#include "IupacCoreInternal.h"
#include <algorithm>
#include <queue>
#include <vector>

namespace iupac_core {

namespace {

GroupType mappedChainHeteroGroup(const ClassifyFGMapsRef &fg, int cNode) {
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

bool evaluateMultiRingDemotion(const FusedRuntimeEnv &env, const std::set<int> &rNodes,
                               const MonoRingExoAttachScan &scan, GroupType ringBestGroup) {
    const Graph &g = env.g;
    const auto &fgcSubScan = *env.fgcSubScan;
    const auto &carbonGroup = fgcSubScan.carbonGroup;

    bool attachReachesChain = true;
    if (fgcSubScan.winningChainGroup != GroupType::NONE &&
        scan.chainCCandidates.size() == 1 && scan.esterOCandidates.empty()) {
        std::set<int> visCE{scan.attachRingNode, scan.foundAttachChainNode};
        std::vector<int> qCE{scan.foundAttachChainNode};
        bool connectsExternal = false;
        for (size_t qi = 0; qi < qCE.size() && !connectsExternal; ++qi) {
            int u = qCE[qi];
            if (iupacCarbonHasPrincipalGroup(env, u, true)) { connectsExternal = true; break; }
            for (int nei : g.nodes[u].neighbors) {
                if (nei == scan.attachRingNode) continue;
                if (env.allSSSRNodes.count(nei) && !rNodes.count(nei)) { connectsExternal = true; break; }
                int nz = g.nodes[nei].atomicNumber;
                if (nz == 6 && !env.allSSSRNodes.count(nei) && visCE.insert(nei).second) {
                    qCE.push_back(nei);
                } else if (nz != 6 && nz != 1 && nz != 9 && nz != 17 && nz != 35 && nz != 53 && !rNodes.count(nei)) {
                    connectsExternal = true;
                    break;
                }
            }
        }
        attachReachesChain = connectsExternal;
    }

    if (!attachReachesChain || !shouldDemoteRingToSubstituent(fgcSubScan, ringBestGroup)) {
        return false;
    }

    bool ringHasHetero = std::any_of(rNodes.begin(), rNodes.end(),
                                     [&g](int rn) { return g.nodes[rn].atomicNumber != 6; });
    if (ringHasHetero && ringBestGroup != GroupType::NONE &&
        fgcSubScan.winningChainGroup != GroupType::NONE &&
        iupacMonoRingSubGroupRank(ringBestGroup) == iupacMonoRingSubGroupRank(fgcSubScan.winningChainGroup)) {
        int ringWinCount = 0;
        for (int rNode : rNodes) {
            auto itR = carbonGroup.find(rNode);
            if (itR != carbonGroup.end() && itR->second == ringBestGroup) ++ringWinCount;
            for (int nei : g.nodes[rNode].neighbors) {
                if (!rNodes.count(nei)) {
                    auto itExo = carbonGroup.find(nei);
                    if (itExo != carbonGroup.end() && itExo->second == ringBestGroup &&
                        isExocyclicPrincipalCarbonOnRing(g, nei, itExo->second, rNodes)) {
                        ++ringWinCount;
                    }
                }
            }
        }
        int maxChainCompWinCount = 0;
        std::set<int> visitedChainC;
        for (const auto &pr : carbonGroup) {
            if (pr.second != fgcSubScan.winningChainGroup) continue;
            int seedC = pr.first;
            if (env.allSSSRNodes.count(seedC) || !visitedChainC.insert(seedC).second) continue;
            std::vector<int> qC{seedC};
            int compCnt = 0;
            for (size_t qi = 0; qi < qC.size(); ++qi) {
                int u = qC[qi];
                auto itU = carbonGroup.find(u);
                if (itU != carbonGroup.end() && itU->second == fgcSubScan.winningChainGroup) ++compCnt;
                for (int nei : g.nodes[u].neighbors) {
                    if (g.nodes[nei].atomicNumber == 6 && !env.allSSSRNodes.count(nei) &&
                        visitedChainC.insert(nei).second) {
                        qC.push_back(nei);
                    }
                }
            }
            if (compCnt > maxChainCompWinCount) maxChainCompWinCount = compCnt;
        }
        if (ringWinCount >= maxChainCompWinCount) return false;
    }
    return true;
}

bool evaluateSingleRingDemotion(const FusedRuntimeEnv &env, const std::set<int> &rNodes,
                                const MonoRingExoAttachScan &scan, GroupType ringBestGroup) {
    const Graph &g = env.g;
    const auto &fgcSubScan = *env.fgcSubScan;
    const auto &carbonGroup = fgcSubScan.carbonGroup;

    std::queue<int> q;
    std::set<int> visited{scan.foundAttachChainNode, scan.attachRingNode};
    std::set<int> chainNodes;
    q.push(scan.foundAttachChainNode);
    bool chainHasHeteroatom = false;

    while (!q.empty()) {
        int curr = q.front();
        q.pop();
        chainNodes.insert(curr);
        if (g.nodes[curr].atomicNumber != 6 && g.nodes[curr].atomicNumber != 1) {
            chainHasHeteroatom = true;
        }
        for (int nei : g.nodes[curr].neighbors) {
            if (!visited.count(nei) && !rNodes.count(nei)) {
                visited.insert(nei);
                q.push(nei);
            }
        }
    }

    GroupType chainBestGroup = GroupType::NONE;
    for (int cNode : chainNodes) {
        if (g.nodes[cNode].atomicNumber != 6) continue;
        GroupType gt = mappedChainHeteroGroup(env.fg, cNode);
        if (gt == GroupType::NONE && carbonGroup.count(cNode)) gt = carbonGroup.at(cNode);

        if (gt == GroupType::ESTER && ringBestGroup == GroupType::ESTER &&
            fgcSubScan.esterOxygen.count(cNode) && chainNodes.count(fgcSubScan.esterOxygen.at(cNode))) {
            int sO = fgcSubScan.esterOxygen.at(cNode);
            std::set<int> visAcyl{cNode};
            std::vector<int> qAcyl{cNode};
            bool reachesAttach = (cNode == scan.foundAttachChainNode);
            for (size_t qi = 0; qi < qAcyl.size() && !reachesAttach; ++qi) {
                for (int an : g.nodes[qAcyl[qi]].neighbors) {
                    if (an == sO || rNodes.count(an)) continue;
                    if (an == scan.foundAttachChainNode) { reachesAttach = true; break; }
                    if (g.nodes[an].atomicNumber == 6 && visAcyl.insert(an).second) qAcyl.push_back(an);
                }
            }
            if (!reachesAttach) gt = GroupType::NONE;
        }

        if (gt != GroupType::NONE &&
            (chainBestGroup == GroupType::NONE || iupacMonoRingSubGroupRank(gt) < iupacMonoRingSubGroupRank(chainBestGroup))) {
            chainBestGroup = gt;
        }
        for (int nei : g.nodes[cNode].neighbors) {
            if (!chainNodes.count(nei) && !rNodes.count(nei) && carbonGroup.count(nei) &&
                isExocyclicCarbonConsumingGroup(carbonGroup.at(nei))) {
                GroupType cgt = carbonGroup.at(nei);
                if (chainBestGroup == GroupType::NONE ||
                    iupacMonoRingSubGroupRank(cgt) < iupacMonoRingSubGroupRank(chainBestGroup)) {
                    chainBestGroup = cgt;
                }
            }
        }
    }

    if (chainBestGroup == GroupType::NONE || iupacMonoRingSubGroupRank(chainBestGroup) > 34) {
        for (int cNode : chainNodes) {
            if (g.nodes[cNode].atomicNumber != 6) continue;
            for (int nei : g.nodes[cNode].neighbors) {
                if (g.nodes[nei].atomicNumber == 7 && !rNodes.count(nei)) {
                    if (chainBestGroup == GroupType::NONE || 34 < iupacMonoRingSubGroupRank(chainBestGroup)) {
                        chainBestGroup = GroupType::AMINE;
                    }
                    break;
                }
            }
        }
    }

    if (ringBestGroup != GroupType::NONE) {
        if (chainBestGroup != GroupType::NONE) {
            return iupacMonoRingSubGroupRank(chainBestGroup) <= iupacMonoRingSubGroupRank(ringBestGroup);
        }
        return false;
    }
    return chainHasHeteroatom;
}

std::optional<IupacResult> scanMonocyclicRingSubstituents(const FusedRuntimeEnv &env, int ringCount,
                                                          bool twoRingsAreDisjoint,
                                                          PreDispatchRingSubState &outSt) {
    const Graph &g = env.g;
    const auto &fgcSubScan = *env.fgcSubScan;
    for (const auto &rNodes : env.allSSSRRings) {
        bool isFusedOrBridged = false;
        for (const auto &otherR : env.allSSSRRings) {
            if (&otherR == &rNodes) continue;
            for (int n : rNodes) {
                if (otherR.count(n)) { isFusedOrBridged = true; break; }
            }
            if (isFusedOrBridged) break;
        }
        if (isFusedOrBridged) continue;

        MonoRingExoAttachScan scan;
        iupacScanMonoRingExoCandidates(env, rNodes, scan);

        bool allowDisambiguatedMultiExo =
            ((env.allSSSRRings.size() == 1 || (scan.chainCCandidates.size() > 1 && scan.esterOCandidates.empty())) &&
             fgcSubScan.combinedWinner != GroupType::NONE &&
             fgcSubScan.combinedWinner != GroupType::BORONIC_ACID &&
             fgcSubScan.combinedWinner != GroupType::PHOSPHINE);
        if (!scan.validSubstituent ||
            !(scan.mainChainExoCount == 1 || twoRingsAreDisjoint || allowDisambiguatedMultiExo) ||
            scan.foundAttachChainNode == -1 || scan.attachRingNode == -1) {
            continue;
        }

        const GroupType ringBestGroup = iupacFindRingBestPrincipalGroup(env, rNodes);
        const bool demote = (env.allSSSRRings.size() > 1)
            ? evaluateMultiRingDemotion(env, rNodes, scan, ringBestGroup)
            : evaluateSingleRingDemotion(env, rNodes, scan, ringBestGroup);
        if (!demote) continue;

        env.ensureStereo();
        std::set<int> ringInfoHandledStereoIds;
        std::set<std::pair<int, int>> ringInfoHandledBondIds;
        const std::map<std::pair<int, int>, QChar> ringInfoBondCIP =
            molHasStereoOrCisTrans(env.mol) ? env.computeGraphBondCIP() : std::map<std::pair<int, int>, QChar>{};
        bool ringSubErr = false;
        QString pName = nameRingAsSubstituent({
            g, rNodes, scan.attachRingNode, scan.foundAttachChainNode, env.allSSSRRings, {},
            env.stereoByGraphId, &ringInfoHandledStereoIds, env.fg.carbonSulfonamide,
            env.fg.carbonSulfinamide, &ringSubErr, env.mol, ringInfoBondCIP, &ringInfoHandledBondIds});
        if (ringSubErr) return IupacResult{false, "", "N-substituted amino ring substituents are not supported"};
        if (!pName.isEmpty() && convertAttachPrefixByBondOrder(pName, graphBondOrder(g, scan.attachRingNode, scan.foundAttachChainNode))) {
            outSt.ringSubstituentInfos.push_back(
                {rNodes, pName, scan.foundAttachChainNode, ringInfoHandledStereoIds, ringInfoHandledBondIds});
        } else if (pName.isEmpty()) {
            if (ringCount >= 2) {
                outSt.deferredSection5Error = "Unrecognized or unsupported substituent on ring.";
                outSt.ringSubstituentInfos.clear();
                break;
            }
            return IupacResult{false, "", "Unrecognized or unsupported substituent on ring."};
        }
    }
    return std::nullopt;
}

void scanNaphthaleneRingSubstituents(const FusedRuntimeEnv &env, PreDispatchRingSubState &outSt) {
    if (env.allSSSRRings.size() != 2) return;
    const Graph &g = env.g;
    const auto &r1 = env.allSSSRRings[0];
    const auto &r2 = env.allSSSRRings[1];
    if (r1.size() != 6 || r2.size() != 6) return;

    std::vector<int> sharedNodes;
    for (int n : r1) if (r2.count(n)) sharedNodes.push_back(n);
    if (sharedNodes.size() != 2) return;
    const int bhA = sharedNodes[0], bhB = sharedNodes[1];
    if (std::find(g.nodes[bhA].neighbors.begin(), g.nodes[bhA].neighbors.end(), bhB) ==
        g.nodes[bhA].neighbors.end()) {
        return;
    }

    std::set<int> naphNodes = r1;
    naphNodes.insert(r2.begin(), r2.end());
    if (naphNodes.size() != 10) return;
    for (int n : naphNodes) if (g.nodes[n].atomicNumber != 6) return;
    for (const auto &gb : g.bonds) {
        if (naphNodes.count(gb.u) && naphNodes.count(gb.v) && gb.order != 4) return;
    }

    int foundAttachChainNode = -1, attachRingNode = -1, mainChainExoCount = 0;
    bool validSubstituent = true;
    for (int rNode : naphNodes) {
        for (int nei : g.nodes[rNode].neighbors) {
            if (naphNodes.count(nei)) continue;
            if (g.nodes[nei].atomicNumber == 6 && !env.allSSSRNodes.count(nei)) {
                const GraphNode &attachNode = g.nodes[nei];
                bool hasDoubleO = false, hasDoubleN = false, hasSingleO = false;
                bool hasSingleN = false, hasTripleN = false, hasHalogen = false;
                for (size_t m = 0; m < attachNode.neighbors.size(); ++m) {
                    int order = attachNode.bondOrders[m];
                    int aZ = g.nodes[attachNode.neighbors[m]].atomicNumber;
                    if (aZ == 8 && order == 2) hasDoubleO = true;
                    else if (aZ == 7 && order == 2) hasDoubleN = true;
                    else if (aZ == 8 && order == 1) hasSingleO = true;
                    else if (aZ == 7 && order == 1) hasSingleN = true;
                    else if (aZ == 7 && order == 3) hasTripleN = true;
                    else if (aZ == 9 || aZ == 17 || aZ == 35 || aZ == 53) hasHalogen = true;
                }
                const bool isDirect = (hasDoubleO && hasSingleO) || (hasDoubleO && hasHalogen) ||
                                      (hasDoubleO && hasSingleN) || hasTripleN ||
                                      (hasDoubleO && attachNode.totalH >= 1) || (hasDoubleN && hasSingleN);
                if (!isDirect) {
                    foundAttachChainNode = nei;
                    attachRingNode = rNode;
                    mainChainExoCount++;
                } else {
                    validSubstituent = false;
                }
            } else {
                validSubstituent = false;
            }
        }
    }
    if (!validSubstituent || mainChainExoCount != 1 || foundAttachChainNode == -1 || attachRingNode == -1) {
        return;
    }
    bool is1Type = false;
    for (int nei : g.nodes[attachRingNode].neighbors) {
        if (nei == bhA || nei == bhB) { is1Type = true; break; }
    }
    QString pName = is1Type ? "(naphthalen-1-yl)" : "(naphthalen-2-yl)";
    outSt.ringSubstituentInfos.push_back({naphNodes, pName, foundAttachChainNode});
}

void scanPolycyclicComponentSubstituents(const FusedRuntimeEnv &env, PreDispatchRingSubState &outSt) {
    if (!outSt.deferredSection5Error.isEmpty() || env.allSSSRRings.size() < 2) return;
    const Graph &g = env.g;
    const auto &fgcSubScan = *env.fgcSubScan;
    const auto &carbonGroup = fgcSubScan.carbonGroup;
    const int demoteIdx = iupacGetDemoteParentRingIndigoIdx();

    std::vector<bool> visComp(env.allSSSRRings.size(), false);
    for (size_t startIdx = 0; startIdx < env.allSSSRRings.size(); ++startIdx) {
        if (visComp[startIdx]) continue;
        std::vector<size_t> qComp = {startIdx};
        visComp[startIdx] = true;
        for (size_t headComp = 0; headComp < qComp.size(); ++headComp) {
            size_t cur = qComp[headComp];
            for (size_t j = 0; j < env.allSSSRRings.size(); ++j) {
                if (visComp[j]) continue;
                bool share = false;
                for (int n : env.allSSSRRings[cur]) {
                    if (env.allSSSRRings[j].count(n)) { share = true; break; }
                }
                if (share) { visComp[j] = true; qComp.push_back(j); }
            }
        }
        if (qComp.size() < 2) continue;

        std::set<int> compNodes;
        for (size_t rIdx : qComp) {
            compNodes.insert(env.allSSSRRings[rIdx].begin(), env.allSSSRRings[rIdx].end());
        }
        if (demoteIdx >= 0 && env.indigoToGraphIdx.count(demoteIdx) &&
            compNodes.count(env.indigoToGraphIdx.at(demoteIdx))) {
            continue;
        }

        // Evaluate component seniority including exocyclic carbon groups.
        const int compBestRank = iupacRingSeniorityRank(env, compNodes).second;
        const bool compHasHetero = std::any_of(
            compNodes.begin(), compNodes.end(),
            [&g](int n) { return g.nodes[n].atomicNumber != 6; });
        const int globalWinRank = groupSeniorityRank(fgcSubScan.combinedWinner);
        const bool isSingleComp = (qComp.size() == env.allSSSRRings.size());
        if (isSingleComp) {
            if (compBestRank < 99 || !compHasHetero) continue;
        } else {
            if (globalWinRank == 99 || globalWinRank >= compBestRank) continue;
        }

        std::vector<std::pair<int, int>> compChainCCandidates;
        for (int rNode : compNodes) {
            for (int nei : g.nodes[rNode].neighbors) {
                if (env.allSSSRNodes.count(nei) || g.nodes[nei].atomicNumber != 6) continue;
                const GraphNode &attachNode = g.nodes[nei];
                bool hasDoubleO = false, hasDoubleS = false, hasDoubleN = false;
                bool hasSingleO = false, hasSingleN = false, hasTripleN = false, hasHalogen = false;
                for (size_t k = 0; k < attachNode.neighbors.size(); ++k) {
                    int bo = attachNode.bondOrders[k];
                    int aZ = g.nodes[attachNode.neighbors[k]].atomicNumber;
                    if (aZ == 8 && bo == 2) hasDoubleO = true;
                    else if (aZ == 16 && bo == 2) hasDoubleS = true;
                    else if (aZ == 7 && bo == 2) hasDoubleN = true;
                    else if (aZ == 8 && bo == 1) hasSingleO = true;
                    else if (aZ == 7 && bo == 1) hasSingleN = true;
                    else if (aZ == 7 && bo == 3) hasTripleN = true;
                    else if (aZ == 9 || aZ == 17 || aZ == 35 || aZ == 53) hasHalogen = true;
                }
                const bool isDirectExo = (hasDoubleO && hasSingleO) || (hasDoubleO && hasHalogen) ||
                                         (hasDoubleO && hasSingleN) || hasTripleN ||
                                         (hasDoubleO && attachNode.totalH >= 1) ||
                                         (hasDoubleS && hasSingleN) || (hasDoubleS && attachNode.totalH >= 1) ||
                                         (hasDoubleN && hasSingleN);
                if (!isDirectExo) compChainCCandidates.push_back({rNode, nei});
            }
        }
        if (compChainCCandidates.empty()) continue;

        std::vector<std::pair<int, int>> principalCandidates;
        for (const auto &cand : compChainCCandidates) {
            if (iupacChainReachesPrincipalGroup(env, cand.first, cand.second, true)) {
                principalCandidates.push_back(cand);
            }
        }
        if (principalCandidates.size() != 1) continue;

        const int attachRingNode = principalCandidates[0].first;
        const int foundAttachChainNode = principalCandidates[0].second;
        const bool plainAcyclicSenior =
            (fgcSubScan.winningRingGroup == GroupType::NONE &&
             fgcSubScan.combinedWinner != GroupType::AMINE &&
             selectSeniorParent(g, env.allSSSRNodes, env.allSSSRRings, fgcSubScan).kind == SeniorParentKind::CHAIN_PARENT);
        if (!isSingleComp && !plainAcyclicSenior && fgcSubScan.combinedWinner != GroupType::ACID &&
            !(carbonGroup.count(foundAttachChainNode) && carbonGroup.at(foundAttachChainNode) == fgcSubScan.combinedWinner)) {
            continue;
        }
        std::set<int> seedRing;
        for (size_t rIdx : qComp) {
            if (env.allSSSRRings[rIdx].count(attachRingNode)) { seedRing = env.allSSSRRings[rIdx]; break; }
        }
        if (seedRing.empty()) continue;

        env.ensureStereo();
        std::set<int> compHandledStereoIds;
        std::set<std::pair<int, int>> compHandledBondIds;
        const std::map<std::pair<int, int>, QChar> compBondCIP =
            molHasStereoOrCisTrans(env.mol) ? env.computeGraphBondCIP() : std::map<std::pair<int, int>, QChar>{};
        QString pName = nameRingSystemAsSubstituent({
            g, env.mol, attachRingNode, seedRing, env.allSSSRRings, {}, env.stereoByGraphId,
            foundAttachChainNode, env.fg.carbonSulfonamide, env.fg.carbonSulfinamide,
            env.ensureStereo, &compHandledStereoIds, compBondCIP, &compHandledBondIds});
        if (!pName.isEmpty() && convertAttachPrefixByBondOrder(pName, graphBondOrder(g, attachRingNode, foundAttachChainNode))) {
            outSt.ringSubstituentInfos.push_back(
                {compNodes, pName, foundAttachChainNode, compHandledStereoIds, compHandledBondIds});
        }
    }
}

} // namespace

std::optional<IupacResult> iupacCollectPreDispatchRingSubstituents(const FusedRuntimeEnv &env, int ringCount,
                                                                   bool twoRingsAreDisjoint,
                                                                   PreDispatchRingSubState &outSt) {
    outSt = {};
    if (auto err = scanMonocyclicRingSubstituents(env, ringCount, twoRingsAreDisjoint, outSt)) {
        return err;
    }
    scanNaphthaleneRingSubstituents(env, outSt);
    scanPolycyclicComponentSubstituents(env, outSt);
    for (const auto &info : outSt.ringSubstituentInfos) {
        outSt.allRingSubstituentNodes.insert(info.ringNodes.begin(), info.ringNodes.end());
    }
    return std::nullopt;
}

} // namespace iupac_core
