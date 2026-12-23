#include "IupacCoreInternal.h"
#include "NameAssembly.h"
#include "PeripheralNumbering.h"
#include "FusedRingOrientation.h"
#include "IupacSpecialtyFunctionalNamer.h"
#include <algorithm>

namespace iupac_core {

void iupacScoreNaphthaleneFusion(const FusedRuntimeEnv &env, const NaphthaleneFusionQuery &q,
                                 NaphthaleneWorkState &ws) {
    const std::set<int> &ring1Nodes = q.ring1Nodes;
    const std::set<int> &ring2Nodes = q.ring2Nodes;
    const std::vector<std::pair<int, QString>> &extraSubstituents = q.extraSubstituents;
    int mol = env.mol;
    const std::map<int, int> &indigoToGraphIdx = env.indigoToGraphIdx;
    const Graph &g = env.g;
    std::map<int, QChar> &stereoByGraphId = env.stereoByGraphId;
    const std::function<void()> &ensureStereo = env.ensureStereo;
    const std::set<int> &allSSSRNodes = env.allSSSRNodes;
    const std::vector<std::set<int>> &allSSSRRings = env.allSSSRRings;
    const int localMultAttachIndigoIdx = env.localMultAttachIndigoIdx;
    int *const localOutMultAttachLocant = env.localOutMultAttachLocant;
    const std::map<int, std::vector<int>> &carbonAzide = env.fg.carbonAzide;
    const std::map<int, int> &carbonSulfonamide = env.fg.carbonSulfonamide;
    const std::map<int, int> &carbonSulfinamide = env.fg.carbonSulfinamide;
    const std::set<int> &thioetherSulfurs = env.thioetherSulfurs;
    const std::set<int> &sulfoxideSulfurs = env.sulfoxideSulfurs;
    const std::set<int> &sulfoneSulfurs = env.sulfoneSulfurs;
    const std::set<int> &disulfideSulfurs = env.disulfideSulfurs;
    const std::set<int> &selenoetherSeleniums = env.selenoetherSeleniums;
    const std::set<int> &selenoxideSeleniums = env.selenoxideSeleniums;
    const std::set<int> &selenoneSeleniums = env.selenoneSeleniums;
    const std::set<int> &telluroetherTelluriums = env.telluroetherTelluriums;
    const std::set<int> &telluroxideTelluriums = env.telluroxideTelluriums;
    const std::set<int> &telluroneTelluriums = env.telluroneTelluriums;
    // 1. Both rings must be size 6
    if (ring1Nodes.size() != 6 || ring2Nodes.size() != 6) {
        { ws.hasEarlyExit = true; ws.earlyResult = {false, "", "Fused ring systems other than naphthalene are not supported in this phase."}; return; }
    }

    // 2. Intersection must be exactly 2 shared nodes
    std::vector<int> sharedNodes;
    for (int n : ring1Nodes) {
        if (ring2Nodes.count(n)) sharedNodes.push_back(n);
    }
    if (sharedNodes.size() != 2) {
        { ws.hasEarlyExit = true; ws.earlyResult = {false, "", "Fused ring systems other than naphthalene are not supported in this phase."}; return; }
    }

    // 3. Shared nodes must be directly bonded to each other
    int bhA = sharedNodes[0];
    int bhB = sharedNodes[1];
    bool bhBonded = false;
    for (size_t i = 0; i < g.nodes[bhA].neighbors.size(); ++i) {
        if (g.nodes[bhA].neighbors[i] == bhB) {
            bhBonded = true;
            break;
        }
    }
    if (!bhBonded) {
        { ws.hasEarlyExit = true; ws.earlyResult = {false, "", "Fused ring systems other than naphthalene are not supported in this phase."}; return; }
    }

    // 4. Union of ring nodes must be 10 atoms, all carbon (Z == 6)
    std::set<int> &ringNodeSet = ws.ringNodeSet;
    for (int n : ring1Nodes) ringNodeSet.insert(n);
    for (int n : ring2Nodes) ringNodeSet.insert(n);
    if (ringNodeSet.size() != 10) {
        { ws.hasEarlyExit = true; ws.earlyResult = {false, "", "Fused ring systems other than naphthalene are not supported in this phase."}; return; }
    }
    for (int n : ringNodeSet) {
        if (g.nodes[n].atomicNumber != 6) {
            { ws.hasEarlyExit = true; ws.earlyResult = {false, "", "Fused ring systems other than naphthalene are not supported in this phase."}; return; }
        }
    }

    // 5. All bonds within the ring system must be aromatic (order == 4)
    for (const auto &gb : g.bonds) {
        if (ringNodeSet.count(gb.u) && ringNodeSet.count(gb.v)) {
            if (gb.order != 4) {
                { ws.hasEarlyExit = true; ws.earlyResult = {false, "", "Fused ring systems other than naphthalene are not supported in this phase."}; return; }
            }
        }
    }

    // 6. Bridgehead carbons (bhA, bhB) cannot have external neighbors outside ringNodeSet
    for (int nei : g.nodes[bhA].neighbors) {
        if (!ringNodeSet.count(nei)) {
            { ws.hasEarlyExit = true; ws.earlyResult = {false, "", "Fused ring systems other than naphthalene are not supported in this phase."}; return; }
        }
    }
    for (int nei : g.nodes[bhB].neighbors) {
        if (!ringNodeSet.count(nei)) {
            { ws.hasEarlyExit = true; ws.earlyResult = {false, "", "Fused ring systems other than naphthalene are not supported in this phase."}; return; }
        }
    }

    // Walk 4 peripheral nodes in Ring 1 from bhA to bhB
    int p1_start = -1;
    for (int nei : g.nodes[bhA].neighbors) {
        if (ring1Nodes.count(nei) && nei != bhB) {
            p1_start = nei;
            break;
        }
    }
    if (p1_start == -1) {
        { ws.hasEarlyExit = true; ws.earlyResult = {false, "", "Fused ring systems other than naphthalene are not supported in this phase."}; return; }
    }

    std::vector<int> ring1Path;
    int curr = p1_start;
    int prev = bhA;
    for (int i = 0; i < 4; ++i) {
        ring1Path.push_back(curr);
        int nextNode = -1;
        for (int nei : g.nodes[curr].neighbors) {
            if (ring1Nodes.count(nei) && nei != prev) {
                nextNode = nei;
                break;
            }
        }
        prev = curr;
        curr = nextNode;
    }
    if (ring1Path.size() != 4 || curr != bhB) {
        { ws.hasEarlyExit = true; ws.earlyResult = {false, "", "Fused ring systems other than naphthalene are not supported in this phase."}; return; }
    }

    // Walk 4 peripheral nodes in Ring 2 from bhA to bhB
    int p2_start = -1;
    for (int nei : g.nodes[bhA].neighbors) {
        if (ring2Nodes.count(nei) && nei != bhB) {
            p2_start = nei;
            break;
        }
    }
    if (p2_start == -1) {
        { ws.hasEarlyExit = true; ws.earlyResult = {false, "", "Fused ring systems other than naphthalene are not supported in this phase."}; return; }
    }

    std::vector<int> ring2Path;
    curr = p2_start;
    prev = bhA;
    for (int i = 0; i < 4; ++i) {
        ring2Path.push_back(curr);
        int nextNode = -1;
        for (int nei : g.nodes[curr].neighbors) {
            if (ring2Nodes.count(nei) && nei != prev) {
                nextNode = nei;
                break;
            }
        }
        prev = curr;
        curr = nextNode;
    }
    if (ring2Path.size() != 4 || curr != bhB) {
        { ws.hasEarlyExit = true; ws.earlyResult = {false, "", "Fused ring systems other than naphthalene are not supported in this phase."}; return; }
    }

    // Generate the 4 canonical locant candidate maps
    // Candidate 1: bhA -> R1 -> bhB -> rev(R2) -> bhA
    // Candidate 2: bhA -> R2 -> bhB -> rev(R1) -> bhA
    // Candidate 3: bhB -> rev(R1) -> bhA -> R2 -> bhB
    // Candidate 4: bhB -> rev(R2) -> bhA -> R1 -> bhB
    std::vector<std::map<int, int>> candidateMaps(4);

    for (int i = 0; i < 4; ++i) candidateMaps[0][ring1Path[i]] = i + 1;
    for (int i = 0; i < 4; ++i) candidateMaps[0][ring2Path[3 - i]] = i + 5;

    for (int i = 0; i < 4; ++i) candidateMaps[1][ring2Path[i]] = i + 1;
    for (int i = 0; i < 4; ++i) candidateMaps[1][ring1Path[3 - i]] = i + 5;

    for (int i = 0; i < 4; ++i) candidateMaps[2][ring1Path[3 - i]] = i + 1;
    for (int i = 0; i < 4; ++i) candidateMaps[2][ring2Path[i]] = i + 5;

    for (int i = 0; i < 4; ++i) candidateMaps[3][ring2Path[3 - i]] = i + 1;
    for (int i = 0; i < 4; ++i) candidateMaps[3][ring1Path[i]] = i + 5;

    ws.fgc = iupacClassifyFunctionalGroupsImpl(ClassifyFGQuery{env.g, env.mol, ringNodeSet, env.allSSSRRings, env.fg});
    const FunctionalGroupClassification &fgc = ws.fgc;
    if (fgc.hasEarlyResult) { ws.hasEarlyExit = true; ws.earlyResult = fgc.earlyResult; return; }
    const std::set<int> &etherOxygens = fgc.etherOxygens;
    GroupType combinedWinner = fgc.combinedWinner;
    GroupType winningRingGroup = fgc.winningRingGroup;
    if (combinedWinner != GroupType::NONE) {
        IupacResult chainWinRes;
        if (iupacRunChainParentSeniorDispatch(env, ringNodeSet, fgc, chainWinRes)) {
            { ws.hasEarlyExit = true; ws.earlyResult = chainWinRes; return; }
        }
    }

    ws.winningType = winningRingGroup; GroupType winningType = ws.winningType;
    const std::map<int, GroupType> &carbonGroup = fgc.carbonGroup;
    std::set<int> &principalCarbons = ws.principalCarbons;
    if (winningType != GroupType::NONE) {
        for (const auto &pair : carbonGroup) {
            if (pair.second == winningType) {
                const int cNode = pair.first;
                if (isExocyclicPrincipalCarbonOnRing(g, cNode, winningType, ringNodeSet)) {
                    principalCarbons.insert(cNode);
                }
            }
        }
    }

    ensureStereo();
    ws.naphthRingNodes = std::set<int>(ring1Nodes.begin(), ring1Nodes.end()); std::set<int> &naphthRingNodes = ws.naphthRingNodes;
    naphthRingNodes.insert(ring2Nodes.begin(), ring2Nodes.end());
    std::map<int, int> initialNaphthLocantMap;
    for (int node : naphthRingNodes) initialNaphthLocantMap[node] = 1;
    std::map<std::pair<int, int>, QChar> &branchBondStereo = ws.branchBondStereo;
    StereoResult preEzRes = iupacProcessDoubleBondStereoImpl(DoubleBondStereoQuery{mol, g, naphthRingNodes, initialNaphthLocantMap, stereoByGraphId, branchBondStereo, false, allSSSRNodes});
    if (!preEzRes.ok) {
        { ws.hasEarlyExit = true; ws.earlyResult = {false, "", preEzRes.error}; return; }
    }

    std::vector<NaphthaleneSignature> signatures;

    std::set<int> extraSubstituentNodes;
    for (const auto &es : extraSubstituents) extraSubstituentNodes.insert(es.first);

    for (const auto &lMap : candidateMaps) {
        NaphthaleneSignature sig;
        sig.locantMap = lMap;

        ChalcogenOxidationSets naphthChalc{
            thioetherSulfurs, sulfoxideSulfurs, sulfoneSulfurs,
            selenoetherSeleniums, selenoxideSeleniums, selenoneSeleniums,
            telluroetherTelluriums, telluroxideTelluriums, telluroneTelluriums,
            disulfideSulfurs
        };
        bool naphthSubErr = false;
        SubstituentContext naphthSubCtx{
            g, mol, allSSSRRings, naphthChalc,
            carbonSulfonamide, carbonSulfinamide,
            stereoByGraphId, ensureStereo, &sig.handledBranchStereoIds,
            &branchBondStereo, &sig.handledBranchBonds,
            &ringNodeSet, &naphthSubErr, true
        };

        for (int pC : principalCarbons) {
            if (lMap.count(pC)) {
                sig.principalLocants.push_back(lMap.at(pC));
            } else {
                for (int nei : g.nodes[pC].neighbors) {
                    if (lMap.count(nei)) {
                        sig.principalLocants.push_back(lMap.at(nei));
                        break;
                    }
                }
            }
        }
        std::sort(sig.principalLocants.begin(), sig.principalLocants.end());

        for (auto const &pair : lMap) {
            int rNode = pair.first;
            int locant = pair.second;
            bool isPrincipalRNode = (principalCarbons.count(rNode) > 0);

            if (extraSubstituentNodes.count(rNode)) continue;
            for (size_t j = 0; j < g.nodes[rNode].neighbors.size(); ++j) {
                int nei = g.nodes[rNode].neighbors[j];
                int order = g.nodes[rNode].bondOrders[j];
                if (ringNodeSet.count(nei)) continue;

                if (winningType != GroupType::NONE) {
                    if ((winningType == GroupType::ALCOHOL || winningType == GroupType::KETONE || winningType == GroupType::THIONE || winningType == GroupType::AMINE || winningType == GroupType::IMINE || winningType == GroupType::SULFONIC_ACID || winningType == GroupType::SULFONAMIDE || winningType == GroupType::SULFONYL_HALIDE || winningType == GroupType::SULFINIC_ACID || winningType == GroupType::SULFINAMIDE || winningType == GroupType::SULFINYL_HALIDE || winningType == GroupType::THIOL || winningType == GroupType::SELENOL || winningType == GroupType::TELLUROL || winningType == GroupType::HYDROPEROXIDE || winningType == GroupType::PHOSPHONIC_ACID || winningType == GroupType::PHOSPHONIC_DIHALIDE || winningType == GroupType::ARSONIC_ACID || winningType == GroupType::ARSONIC_DIHALIDE || winningType == GroupType::STIBONIC_ACID || winningType == GroupType::STIBINIC_ACID) && isPrincipalRNode) {
                        int nz = g.nodes[nei].atomicNumber;
                        bool isAzide = (carbonAzide.count(rNode) && std::find(carbonAzide.at(rNode).begin(), carbonAzide.at(rNode).end(), nei) != carbonAzide.at(rNode).end());
                        if (!isAzide && (nz == 7 || nz == 8 || nz == 16 || nz == 34 || nz == 52 || nz == 15 || nz == 33 || nz == 51)) continue;
                    }
                    if (principalCarbons.count(nei) > 0) continue;
                }

                int nz = g.nodes[nei].atomicNumber;
                QString subName;
                bool skipPrincipal = (nz == 8 && order == 1 && !etherOxygens.count(nei) && winningType == GroupType::ALCOHOL &&
                                      (g.nodes[nei].totalH >= 1 || g.nodes[nei].neighbors.size() == 1)) ||
                                     (nz == 8 && order == 2 && (winningType == GroupType::ALDEHYDE || winningType == GroupType::KETONE)) ||
                                     (nz == 16 && order == 2 && (winningType == GroupType::THIAL || winningType == GroupType::THIONE)) ||
                                     (nz == 7 && order == 1 && winningType == GroupType::AMINE &&
                                      !(carbonAzide.count(rNode) && ringNodeSet.count(rNode) > 0 &&
                                        std::find(carbonAzide.at(rNode).begin(), carbonAzide.at(rNode).end(), nei) != carbonAzide.at(rNode).end()) &&
                                      !isIsocyanateNitrogen(nei, rNode, g) && !isNitroNitrogen(nei, rNode, g) &&
                                      !isNitrosoNitrogen(nei, rNode, g));
                if (!skipPrincipal) {
                        subName = nameSubstituentSubtree(nei, rNode, ringNodeSet, naphthSubCtx);
                    if (naphthSubErr) {
                        { ws.hasEarlyExit = true; ws.earlyResult = {false, "", "N-substituted amino ring substituents are not supported"}; return; }
                    }
                    if (subName.isEmpty()) {
                        subName = iupacNameFusedRingSubstituentImpl(FusedRingSubQuery{g, rNode, nei, ringNodeSet, allSSSRRings, mol, true,
                                                           stereoByGraphId, &sig.handledBranchStereoIds, branchBondStereo, &sig.handledBranchBonds});
                    }
                    if (subName.isEmpty()) {
                        subName = nameBranchGraph({g, nei, rNode, allSSSRRings, ringNodeSet, stereoByGraphId, &sig.handledBranchStereoIds, mol, branchBondStereo, &sig.handledBranchBonds});
                        if (!subName.isEmpty() && iupacBranchHasStereoOrCIP(BranchStereoCheckQuery{g, nei, rNode, ringNodeSet, stereoByGraphId, branchBondStereo, &sig.handledBranchStereoIds, &sig.handledBranchBonds})) {
                            subName = spliceAcyclicBranchStereo({subName, g, nei, rNode, allSSSRRings, stereoByGraphId, &sig.handledBranchStereoIds, branchBondStereo, &sig.handledBranchBonds});
                        }
                    }
                }

                if (!subName.isEmpty()) {
                    sig.substituentLocants.push_back(locant);
                    sig.namedSubstituents.push_back({subName, locant});
                } else {
                    StereoResult ezRes = iupacProcessDoubleBondStereoImpl(DoubleBondStereoQuery{mol, g, naphthRingNodes, {}, stereoByGraphId, branchBondStereo, true, allSSSRNodes});
                    if (!ezRes.ok) {
                        { ws.hasEarlyExit = true; ws.earlyResult = {false, "", ezRes.error}; return; }
                    }
                    { ws.hasEarlyExit = true; ws.earlyResult = {false, "", "Unrecognized or unsupported substituent on ring."}; return; }
                }
            }
        }
        // Inject the extra (ring) substituents the same way nameAcidChainFrom
        // does: bypass the paren-stripping above; the locant is this candidate
        // map's own locant for the atom the extra substituent attaches to.
        for (const auto &es : extraSubstituents) {
            auto esIt = lMap.find(es.first);
            if (esIt != lMap.end()) {
                sig.substituentLocants.push_back(esIt->second);
                sig.namedSubstituents.push_back({es.second, esIt->second});
            }
        }
        std::sort(sig.substituentLocants.begin(), sig.substituentLocants.end());
        signatures.push_back(sig);
    }

    const int multNode = (localOutMultAttachLocant && localMultAttachIndigoIdx >= 0 &&
                          indigoToGraphIdx.count(localMultAttachIndigoIdx))
                             ? indigoToGraphIdx.at(localMultAttachIndigoIdx)
                             : -1;
    std::vector<std::pair<int, QString>> esterTieTerms;
    if (winningType == GroupType::ESTER && principalCarbons.size() > 1) {
        for (int pc : principalCarbons) {
            if (!carbonGroup.count(pc) || carbonGroup.at(pc) != GroupType::ESTER) continue;
            if (!fgc.esterAlkylRoot.count(pc) || !fgc.esterOxygen.count(pc)) continue;
            int ringNei = -1;
            for (int nei : g.nodes[pc].neighbors) {
                if (ringNodeSet.count(nei)) { ringNei = nei; break; }
            }
            if (ringNei == -1) continue;
            const QString an = iupacNameEsterOAlkylGroupImpl(EsterOAlkylQuery{
                g, fgc.esterAlkylRoot.at(pc), fgc.esterOxygen.at(pc), allSSSRRings, ringNodeSet,
                indigoToGraphIdx, mol, stereoByGraphId, nullptr, branchBondStereo, nullptr});
            if (!an.isEmpty()) esterTieTerms.push_back({ringNei, an});
        }
    }
    auto bestIt = std::min_element(signatures.begin(), signatures.end(),
        [multNode, &esterTieTerms](const NaphthaleneSignature &a, const NaphthaleneSignature &b) {
            if (a.principalLocants != b.principalLocants) return a.principalLocants < b.principalLocants;
            if (a.substituentLocants != b.substituentLocants) return a.substituentLocants < b.substituentLocants;

            if (!a.namedSubstituents.empty() || !b.namedSubstituents.empty()) {
                auto aKey = buildAlphabeticalLocantKey(a.namedSubstituents);
                auto bKey = buildAlphabeticalLocantKey(b.namedSubstituents);
                if (aKey != bKey) return aKey < bKey;
            }
            if (!esterTieTerms.empty()) {
                std::vector<std::pair<QString, int>> aEst, bEst;
                for (const auto &et : esterTieTerms) {
                    if (a.locantMap.count(et.first)) aEst.push_back({et.second, a.locantMap.at(et.first)});
                    if (b.locantMap.count(et.first)) bEst.push_back({et.second, b.locantMap.at(et.first)});
                }
                auto aKey = buildAlphabeticalLocantKey(aEst);
                auto bKey = buildAlphabeticalLocantKey(bEst);
                if (aKey != bKey) return aKey < bKey;
            }
            if (multNode >= 0) {
                const auto itA = a.locantMap.find(multNode);
                const auto itB = b.locantMap.find(multNode);
                const int mA = (itA != a.locantMap.end()) ? itA->second : 9999;
                const int mB = (itB != b.locantMap.end()) ? itB->second : 9999;
                if (mA != mB) return mA < mB;
            }
            return false;
        });

    ws.bestSig = *bestIt; NaphthaleneSignature &bestSig = ws.bestSig;
    ws.graphIdToLocant = bestSig.locantMap; std::map<int, int> &graphIdToLocant = ws.graphIdToLocant;
    if (multNode >= 0) {
        auto itM = graphIdToLocant.find(multNode);
        if (itM != graphIdToLocant.end()) {
            *localOutMultAttachLocant = itM->second;
        }
    }
}

} // namespace iupac_core
