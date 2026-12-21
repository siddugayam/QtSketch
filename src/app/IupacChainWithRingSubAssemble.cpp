#include "IupacCoreInternal.h"
#include "NameAssembly.h"
#include <algorithm>

namespace iupac_core {

QString iupacNameChainParentWithRingSubImpl(const ChainWithRingSubQuery &q) {
    ChainWithRingSubSelection sel;
    selectWinningChainComponentForRingSub(q, sel);
    if (sel.rejected) return "";
    if (!sel.earlyName.isEmpty()) return sel.earlyName;

    int mol = q.mol;
    const auto &indigoToGraphIdx = q.indigoToGraphIdx;
    const auto &g = q.g;
    const auto &ringNodeSet = q.ringNodeSet;
    const auto &allSSSRRings = q.allSSSRRings;
    GroupType winningType = q.winningType;
    const auto &stereoByGraphId = q.stereoByGraphId;
    std::set<int> *handledBranchStereoIds = q.handledBranchStereoIds;
    const auto &carbonSulfonamide = q.carbonSulfonamide;
    const auto &carbonSulfinamide = q.carbonSulfinamide;
    const auto &ensureStereoFn = q.ensureStereoFn;
    const auto &branchBondStereo = q.branchBondStereo;
    std::set<std::pair<int, int>> *handledBranchBonds = q.handledBranchBonds;
    std::set<int> principalCarbons = std::move(sel.principalCarbons);
    std::set<int> chainSet = std::move(sel.chainSet);

    // 3. Find the single ring<->chain attachment: either a direct C-C bond (single or exocyclic
    //    =ylidene double bond) or a single divalent ether/thioether bridge (ring - O/S - chainCarbon).
    int ipsoRingNode = -1, chainAttachCarbon = -1, attachCount = 0;
    int attachBondOrder = 1;
    int bridgeAtom = -1, bridgeZ = 0;
    for (int rNode : ringNodeSet) {
        for (size_t ni = 0; ni < g.nodes[rNode].neighbors.size(); ++ni) {
            int nei = g.nodes[rNode].neighbors[ni];
            if (g.nodes[nei].atomicNumber != 6) continue;
            if (chainSet.count(nei)) {
                ++attachCount;
                if (attachCount == 1) {
                    ipsoRingNode = rNode;
                    chainAttachCarbon = nei;
                    attachBondOrder = g.nodes[rNode].bondOrders[ni];
                } else if (rNode != ipsoRingNode) {
                    return "";
                }
            }
        }
    }
    if (attachBondOrder != 1 && attachBondOrder != 2) return "";
    if (attachCount > 1 && attachBondOrder == 2) return "";
    if (attachCount == 0) {
        int bridgeAttachCount = 0;
        std::set<int> allRingNodesSet;
        for (const auto &ring : allSSSRRings) {
            allRingNodesSet.insert(ring.begin(), ring.end());
        }
        for (int rNode : ringNodeSet) {
            for (size_t bi = 0; bi < g.nodes[rNode].neighbors.size(); ++bi) {
                int bNei = g.nodes[rNode].neighbors[bi];
                if (ringNodeSet.count(bNei) || allRingNodesSet.count(bNei)) continue;
                int bz = g.nodes[bNei].atomicNumber;
                if ((bz == 8 || bz == 16) && g.nodes[rNode].bondOrders[bi] == 1 &&
                    g.nodes[bNei].neighbors.size() == 2 &&
                    g.nodes[bNei].bondOrders.size() == 2 &&
                    g.nodes[bNei].bondOrders[0] == 1 && g.nodes[bNei].bondOrders[1] == 1) {
                    int other = (g.nodes[bNei].neighbors[0] == rNode)
                                    ? g.nodes[bNei].neighbors[1]
                                    : g.nodes[bNei].neighbors[0];
                    if (chainSet.count(other) &&
                        !(principalCarbons.count(other) &&
                          isPrincipalGroupHeteroNeighbor(winningType, g, other, bNei, 1))) {
                        ++bridgeAttachCount;
                        if (bridgeAttachCount == 1) {
                            ipsoRingNode = rNode;
                            bridgeAtom = bNei;
                            bridgeZ = bz;
                            chainAttachCarbon = other;
                        } else {
                            return "";
                        }
                    }
                }
            }
        }
    }
    if (ipsoRingNode < 0 || chainAttachCarbon < 0) {
        // Fallback for AMIDE: ring attached directly to amide nitrogen (anilide case)
        if (winningType == GroupType::AMIDE) {
            int amideNitrogen = -1;
            int ringAttachToN = -1;
            for (int pc : principalCarbons) {
                for (size_t i = 0; i < g.nodes[pc].neighbors.size(); ++i) {
                    int nei = g.nodes[pc].neighbors[i];
                    if (g.nodes[nei].atomicNumber == 7 && g.nodes[pc].bondOrders[i] == 1) {
                        // Found a nitrogen bonded to principal carbon with single bond (amide N)
                        for (int nNei : g.nodes[nei].neighbors) {
                            if (ringNodeSet.count(nNei)) {
                                amideNitrogen = nei;
                                ringAttachToN = nNei;
                                break;
                            }
                        }
                        if (amideNitrogen != -1) break;
                    }
                }
                if (amideNitrogen != -1) break;
            }
            if (amideNitrogen != -1 && ringAttachToN != -1) {
                if (ensureStereoFn) ensureStereoFn();
                int nRingOrder = graphBondOrder(g, amideNitrogen, ringAttachToN);
                // Name the ring as a substituent with the amide nitrogen as attachment point
                QString ringPrefix = iupacNameRingAsSubstituent(RingAsSubQuery{g, ringNodeSet, ringAttachToN, amideNitrogen, allSSSRRings, ringNodeSet, stereoByGraphId, handledBranchStereoIds, carbonSulfonamide, carbonSulfinamide, nullptr, mol, branchBondStereo, handledBranchBonds});
                if (ringPrefix.isEmpty()) return "";
                if (nRingOrder == 2 && !convertAttachPrefixByBondOrder(ringPrefix, 2)) return "";
                // Build base name without ring substituent (empty extraSubstituents)
                QString baseName = iupacNameAcyclicChainParentImpl(AcyclicChainParentQuery{g, principalCarbons, principalCarbons, ringNodeSet, {}, winningType, -1, mol, allSSSRRings, stereoByGraphId, handledBranchStereoIds, branchBondStereo, handledBranchBonds, q.outNodeLocants});
                if (baseName.isEmpty()) return "";
                // For 2-carbon AMIDE (acetamide), use "acetamide" instead of "ethanamide"
                // to match Blue Book P-66.1.1.4.2 convention for anilides
                if (baseName == "ethanamide") {
                    baseName = "acetamide";
                }
                int totalNSubs = 0;
                for (int pc : principalCarbons) {
                    for (size_t i = 0; i < g.nodes[pc].neighbors.size(); ++i) {
                        int nei = g.nodes[pc].neighbors[i];
                        if (g.nodes[nei].atomicNumber == 7 && g.nodes[pc].bondOrders[i] == 1) {
                            for (int nNei : g.nodes[nei].neighbors) {
                                if (nNei != pc && g.nodes[nNei].atomicNumber > 1) totalNSubs++;
                            }
                        }
                    }
                }
                if (totalNSubs > 1) {
                    return baseName;
                }
                // A locant-led base name (e.g. "2-chloroacetamide") needs a hyphen
                // after the N-substituent prefix; a bare word (e.g. "acetamide")
                // joins directly, matching this file's existing "N-phenylacetamide"
                // style joins elsewhere.
                return joinNPrefixWithChainName("N-" + ringPrefix, baseName);
            }
        }
        // Fallback: single-ring structure whose chain-parent component reaches ringNodeSet
        // uniquely through a non-carbon functional/heteroatom linker (e.g. -NH-C(=O)-ring,
        // -S(=O)2-NH-ring, -(OCH2CH2)n-ring, -NH-C(=N)-NH-C(=N)-NH-ring).
        if ((allSSSRRings.size() == 1 || winningType == GroupType::ACID ||
             winningType == GroupType::SULFINIC_ACID ||
             (winningType == GroupType::AMINE && principalCarbons.size() >= 2)) &&
            winningType != GroupType::ESTER) {
            std::vector<std::pair<int, int>> linkerEdges;
            std::vector<int> linkerBondOrders;
            for (int cNode : chainSet) {
                for (size_t i = 0; i < g.nodes[cNode].neighbors.size(); ++i) {
                    int nei = g.nodes[cNode].neighbors[i];
                    if (chainSet.count(nei) || ringNodeSet.count(nei) || g.nodes[nei].atomicNumber <= 1) continue;
                    std::set<int> visLink{cNode, nei};
                    std::vector<int> qLink{nei};
                    bool hitsRing = false;
                    for (size_t qi = 0; qi < qLink.size() && !hitsRing; ++qi) {
                        for (int nxt : g.nodes[qLink[qi]].neighbors) {
                            if (ringNodeSet.count(nxt)) { hitsRing = true; break; }
                            if (!chainSet.count(nxt) && g.nodes[nxt].atomicNumber > 1 && visLink.insert(nxt).second) {
                                qLink.push_back(nxt);
                            }
                        }
                    }
                    if (hitsRing) {
                        linkerEdges.push_back({cNode, nei});
                        linkerBondOrders.push_back(g.nodes[cNode].bondOrders[i]);
                    }
                }
            }
            if (linkerEdges.size() == 1) {
                int linkAtom = linkerEdges[0].second;
                bool isDirectAmineAniline = false;
                if (winningType == GroupType::AMINE && g.nodes[linkAtom].atomicNumber == 7) {
                    for (int nNei : g.nodes[linkAtom].neighbors) {
                        if (ringNodeSet.count(nNei)) { isDirectAmineAniline = true; break; }
                    }
                }
                bool isSulfonylLink = (winningType == GroupType::SULFONAMIDE || winningType == GroupType::SULFINAMIDE);
                if (!isDirectAmineAniline && !isSulfonylLink) {
                    if (ensureStereoFn) ensureStereoFn();
                    std::set<int> localHandledStereo = handledBranchStereoIds ? *handledBranchStereoIds : std::set<int>();
                    std::set<std::pair<int, int>> localHandledBonds = handledBranchBonds ? *handledBranchBonds : std::set<std::pair<int, int>>();
                    // Pass empty excludeNodes so substituent traversal inside nameAcyclicChainParentWithSubstituents
                    // can cross the heteroatom linker into ringNodeSet (chain DFS is already ring-isolated by
                    // attachCount == 0).
                    QString linkedBase = iupacNameAcyclicChainParentImpl(AcyclicChainParentQuery{g, principalCarbons, principalCarbons, {}, {}, winningType, -1, mol, allSSSRRings, stereoByGraphId, &localHandledStereo, branchBondStereo, &localHandledBonds, q.outNodeLocants});
                    if (!linkedBase.isEmpty()) {
                        if (handledBranchStereoIds) {
                            handledBranchStereoIds->insert(localHandledStereo.begin(), localHandledStereo.end());
                        }
                        if (handledBranchBonds) {
                            handledBranchBonds->insert(localHandledBonds.begin(), localHandledBonds.end());
                        }
                        return linkedBase;
                    }
                }
            }
        }
        return "";
    }

    // 4. Name the ring as a substituent prefix (handles ring-borne substituents
    //    such as a methyl via its own locant). This is class-agnostic.
    if (ensureStereoFn) ensureStereoFn();
    int ringAttachParent = (bridgeAtom != -1) ? bridgeAtom : chainAttachCarbon;
    std::set<int> ringForbid = chainSet;
    if (bridgeAtom != -1) ringForbid.insert(bridgeAtom);
    std::set<int> localChainHandledStereo = handledBranchStereoIds ? *handledBranchStereoIds : std::set<int>();
    std::set<std::pair<int, int>> localChainHandledBonds = handledBranchBonds ? *handledBranchBonds : std::set<std::pair<int, int>>();
    QString ringPrefix = iupacNameRingAsSubstituent(RingAsSubQuery{g, ringNodeSet, ipsoRingNode, ringAttachParent, allSSSRRings, ringNodeSet, stereoByGraphId, &localChainHandledStereo, carbonSulfonamide, carbonSulfinamide, nullptr, mol, branchBondStereo, &localChainHandledBonds});
    if (ringPrefix.isEmpty()) {
        if (attachBondOrder == 2) {
            std::set<int> ipsoSeedRing;
            for (const auto &r : allSSSRRings) {
                if (r.count(ipsoRingNode)) { ipsoSeedRing = r; break; }
            }
            if (!ipsoSeedRing.empty()) {
                ringPrefix = iupacNameRingSystemAsSubstituent(RingSystemAsSubQuery{g, mol, ipsoRingNode, ipsoSeedRing, allSSSRRings, ringForbid, stereoByGraphId, ringAttachParent, carbonSulfonamide, carbonSulfinamide, nullptr, &localChainHandledStereo, branchBondStereo, &localChainHandledBonds});
                if (!ringPrefix.isEmpty()) {
                    localChainHandledStereo.insert(ringNodeSet.begin(), ringNodeSet.end());
                }
            }
        } else {
            // nameRingAsSubstituent only handles a simple, single ring -- ringNodeSet
            // here may be a fused/branching multi-ring system (e.g. anthracene), which
            // it was never designed to detect. Fall back to nameBranchGraph, which
            // correctly detects a fused system via allSSSRRings and dispatches to
            // nameRingSystemAsSubstituent. Passing chainSet as forbiddenNodes prevents
            // ring-substituent branch discovery from wandering back into the chain parent.
            ringPrefix = iupacNameBranchGraph(BranchGraphQuery{g, ipsoRingNode, ringAttachParent, allSSSRRings, ringForbid, stereoByGraphId, &localChainHandledStereo, mol, branchBondStereo, &localChainHandledBonds});
            if (!ringPrefix.isEmpty()) {
                // Polycyclic fused/von Baeyer skeletons handled via nameRingSystemAsSubstituent
                // do not emit ring-junction stereo prefixes; mark polycyclic ring nodes so
                // acyclic parent chain stereocenters (e.g. NAPROXEN, CHOLIC ACID) still format.
                localChainHandledStereo.insert(ringNodeSet.begin(), ringNodeSet.end());
            }
        }
    }
    if (!ringPrefix.isEmpty() && handledBranchStereoIds) {
        handledBranchStereoIds->insert(localChainHandledStereo.begin(), localChainHandledStereo.end());
    }
    if (!ringPrefix.isEmpty() && handledBranchBonds) {
        handledBranchBonds->insert(localChainHandledBonds.begin(), localChainHandledBonds.end());
    }
    if (ringPrefix.isEmpty()) return "";
    if (bridgeAtom != -1) {
        ringPrefix = (bridgeZ == 8) ? formatOxySubstituentPrefix(ringPrefix)
                                    : wrapCompoundSuffix(ringPrefix, "sulfanyl");
        if (ringPrefix.isEmpty()) return "";
    } else if (!convertAttachPrefixByBondOrder(ringPrefix, attachBondOrder)) {
        return "";
    }

    // 5. Build the chain-parent name with the ring injected as an extra
    //    substituent attached at the chain carbon that bonds to the ring. Ring
    //    atoms are excluded so the chain walk stays acyclic. Phase 54: delegate
    //    to the generalized chain-namer for every supported winning class; the
    //    ACID case reduces exactly to the former nameAcidChainFrom call.
    std::vector<std::pair<int, QString>> extraSubstituents = {{chainAttachCarbon, ringPrefix}};

    int acylHalideHalogenZ = -1;
    QString esterAlkylPrefix = "";

    if (winningType == GroupType::ACYL_HALIDE) {
        if (q.acylHalideHalogen != nullptr) {
            for (int pc : principalCarbons) {
                const auto hIt = q.acylHalideHalogen->find(pc);
                if (hIt != q.acylHalideHalogen->end()) {
                    acylHalideHalogenZ = hIt->second;
                    break;
                }
            }
        }
        if (acylHalideHalogenZ == -1) {
            for (int pc : principalCarbons) {
                for (size_t i = 0; i < g.nodes[pc].neighbors.size(); ++i) {
                    const int nei = g.nodes[pc].neighbors[i];
                    const int nz = g.nodes[nei].atomicNumber;
                    if ((nz == 9 || nz == 17 || nz == 35 || nz == 53) && g.nodes[pc].bondOrders[i] == 1) {
                        acylHalideHalogenZ = nz;
                        break;
                    }
                }
                if (acylHalideHalogenZ != -1) break;
            }
        }
        if (acylHalideHalogenZ == -1) return "";
    } else if (winningType == GroupType::SULFONYL_HALIDE || winningType == GroupType::SULFINYL_HALIDE) {
        for (int pc : principalCarbons) {
            for (size_t i = 0; i < g.nodes[pc].neighbors.size(); ++i) {
                int nei = g.nodes[pc].neighbors[i];
                if (g.nodes[nei].atomicNumber == 16) { // Find the sulfur
                    for (size_t j = 0; j < g.nodes[nei].neighbors.size(); ++j) {
                        int sNei = g.nodes[nei].neighbors[j];
                        int sNz = g.nodes[sNei].atomicNumber;
                        if ((sNz == 9 || sNz == 17 || sNz == 35 || sNz == 53) && g.nodes[nei].bondOrders[j] == 1) {
                            acylHalideHalogenZ = sNz;
                            break;
                        }
                    }
                }
                if (acylHalideHalogenZ != -1) break;
            }
            if (acylHalideHalogenZ != -1) break;
        }
    } else if (winningType == GroupType::PHOSPHONIC_DIHALIDE || winningType == GroupType::ARSONIC_DIHALIDE) {
        const int targetCenterZ = (winningType == GroupType::PHOSPHONIC_DIHALIDE) ? 15 : 33;
        for (int pc : principalCarbons) {
            int pcHalZ = -1;
            for (size_t i = 0; i < g.nodes[pc].neighbors.size(); ++i) {
                int nei = g.nodes[pc].neighbors[i];
                if (g.nodes[nei].atomicNumber != targetCenterZ || g.nodes[pc].bondOrders[i] != 1) continue;
                int dblO = 0, halCnt = 0, hZ = -1;
                bool centerOk = true;
                for (size_t j = 0; j < g.nodes[nei].neighbors.size(); ++j) {
                    int cNei = g.nodes[nei].neighbors[j];
                    if (cNei == pc) continue;
                    int cZ = g.nodes[cNei].atomicNumber;
                    int cBo = g.nodes[nei].bondOrders[j];
                    if (cZ == 8 && cBo == 2 && g.nodes[cNei].neighbors.size() == 1) {
                        ++dblO;
                    } else if ((cZ == 9 || cZ == 17 || cZ == 35 || cZ == 53) &&
                               cBo == 1 && g.nodes[cNei].neighbors.size() == 1 &&
                               (hZ == -1 || hZ == cZ)) {
                        hZ = cZ;
                        ++halCnt;
                    } else {
                        centerOk = false;
                        break;
                    }
                }
                if (centerOk && dblO == 1 && halCnt == 2 && hZ != -1) {
                    if (pcHalZ != -1 && pcHalZ != hZ) return "";
                    pcHalZ = hZ;
                }
            }
            if (pcHalZ == -1 || (acylHalideHalogenZ != -1 && acylHalideHalogenZ != pcHalZ)) return "";
            acylHalideHalogenZ = pcHalZ;
        }
    } else if (winningType == GroupType::ESTER) {
        int esterAlkylRoot = -1;
        int esterOxygen = -1;
        for (int pc : principalCarbons) {
            std::vector<int> singleO;
            for (size_t i = 0; i < g.nodes[pc].neighbors.size(); ++i) {
                int nei = g.nodes[pc].neighbors[i];
                if (g.nodes[nei].atomicNumber == 8 && g.nodes[pc].bondOrders[i] == 1) {
                    singleO.push_back(nei);
                }
            }
            for (int sO : singleO) {
                int cCount = 0;
                int alkylRootNode = -1;
                for (int oNei : g.nodes[sO].neighbors) {
                    if (g.nodes[oNei].atomicNumber == 6) {
                        cCount++;
                        if (oNei != pc) alkylRootNode = oNei;
                    }
                }
                if (cCount == 2 && alkylRootNode != -1) {
                    esterAlkylRoot = alkylRootNode;
                    esterOxygen = sO;
                    break;
                }
            }
            if (esterAlkylRoot != -1) break;
        }

        if (esterAlkylRoot != -1) {
            QString alkylName = iupacNameEsterOAlkylGroupImpl(EsterOAlkylQuery{g, esterAlkylRoot, esterOxygen, allSSSRRings, chainSet, indigoToGraphIdx, mol, stereoByGraphId, &localChainHandledStereo, branchBondStereo, &localChainHandledBonds});
            if (alkylName.isEmpty()) return "";
            esterAlkylPrefix = alkylName + " ";
        } else {
            return "";
        }
    }

    std::set<int> chainExcludeNodes = ringNodeSet;
    if (bridgeAtom != -1) chainExcludeNodes.insert(bridgeAtom);

    QString baseName = iupacNameAcyclicChainParentImpl(AcyclicChainParentQuery{g, principalCarbons, principalCarbons, chainExcludeNodes, extraSubstituents, winningType, acylHalideHalogenZ, mol, allSSSRRings, stereoByGraphId, &localChainHandledStereo, branchBondStereo, &localChainHandledBonds, q.outNodeLocants});
    if (!baseName.isEmpty() && attachBondOrder == 2) {
        auto ylidKey = std::make_pair(std::min(ipsoRingNode, chainAttachCarbon), std::max(ipsoRingNode, chainAttachCarbon));
        auto bit = branchBondStereo.find(ylidKey);
        if (bit != branchBondStereo.end() && !localChainHandledBonds.count(ylidKey)) {
            localChainHandledBonds.insert(ylidKey);
            if (!baseName.startsWith("(")) {
                baseName = QString("(%1)-").arg(bit->second) + baseName;
            }
        }
    }
    if (!baseName.isEmpty() && handledBranchStereoIds) {
        handledBranchStereoIds->insert(localChainHandledStereo.begin(), localChainHandledStereo.end());
    }
    if (!baseName.isEmpty() && handledBranchBonds) {
        handledBranchBonds->insert(localChainHandledBonds.begin(), localChainHandledBonds.end());
    }
    if (baseName.isEmpty()) return "";
    return esterAlkylPrefix + baseName;
}

} // namespace iupac_core
