#include "IupacCoreInternal.h"
#include "IupacSection4Namer.h"
#include "NameAssembly.h"
#include "IupacSpecialtyFunctionalNamer.h"
#include <algorithm>

namespace iupac_core {

PreparedFusedContext iupacPrepareFusedParentContext(const FusedRuntimeEnv &env,
                                                   const std::set<int> &ringNodeSet,
                                                   const FunctionalGroupClassification &fgc,
                                                   const std::set<int> &extraSkipNodes) {
    int mol = env.mol;
    const std::map<int, int> &indigoToGraphIdx = env.indigoToGraphIdx;
    const Graph &g = env.g;
    std::map<int, QChar> &stereoByGraphId = env.stereoByGraphId;
    const std::function<void()> &ensureStereo = env.ensureStereo;
    const std::set<int> &allSSSRNodes = env.allSSSRNodes;
    const std::vector<std::set<int>> &allSSSRRings = env.allSSSRRings;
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
PreparedFusedContext out;
GroupType winningType = fgc.winningRingGroup;
const std::map<int, GroupType> &carbonGroup = fgc.carbonGroup;
std::set<int> principalCarbons;
if (winningType != GroupType::NONE) {
    for (const auto &pair : carbonGroup) {
        int cNode = pair.first;
        if (pair.second != winningType) continue;
        if (isExocyclicPrincipalCarbonOnRing(g, cNode, winningType, ringNodeSet)) {
            principalCarbons.insert(cNode);
        }
    }
}

std::map<std::pair<int, int>, QChar> prepBondStereo;
if (molHasStereoOrCisTrans(mol)) {
    ensureStereo();
    std::map<int, int> dummyLocs;
    for (int rn : ringNodeSet) dummyLocs[rn] = 1;
    iupacProcessDoubleBondStereoImpl(DoubleBondStereoQuery{mol, g, ringNodeSet, dummyLocs, stereoByGraphId, prepBondStereo, false, allSSSRNodes});
}
std::map<int, QChar> emptyPrepStereo;
const std::map<int, QChar> &activePrepStereo = molHasStereoOrCisTrans(mol) ? stereoByGraphId : emptyPrepStereo;

if (winningType == GroupType::SULFONAMIDE) {
    // Sulfonamide on benzo-heterocycles is cited as prefix (sulfamoyl) for Phase 31 compatibility
    winningType = GroupType::NONE;
    principalCarbons.clear();
} else {
    bool usedPrepNSub = false;
    if (winningType == GroupType::AMIDE || winningType == GroupType::THIOAMIDE ||
        winningType == GroupType::SULFINAMIDE || winningType == GroupType::HYDRAZIDE) {
        int subNCount = countSubstitutedPrincipalNitrogens(g, principalCarbons, ringNodeSet, winningType);
        if (subNCount > 0) {
            auto nsub = iupacTryBuildPrincipalNSubPrefixImpl(PrincipalNSubQuery{g, principalCarbons, winningType, allSSSRRings, ringNodeSet, mol,
                                                             stereoByGraphId, &out.handledStereoIds, prepBondStereo, &out.handledBonds, ensureStereo});
            if (nsub.handled && nsub.coveredSubstitutedNitrogens == subNCount) {
                out.ctx.nSubFragments = std::move(nsub.fragments);
                usedPrepNSub = true;
            }
        }
    }
    if (!usedPrepNSub) {
        auto unsubRes = checkPrincipalHeteroatomsUnsubstituted(g, principalCarbons, winningType, ringNodeSet);
        if (unsubRes.hasError) {
            if (winningType == GroupType::AMINE) {
                // Substituted secondary/tertiary amines fall back to prefix citation
                winningType = GroupType::NONE;
                principalCarbons.clear();
            } else {
                out.supported = false;
                out.unsupportedError = unsubRes.msg;
                return out;
            }
        }
    }
}

// Narrowed first-release suffix scope (Wave 3 Part 2): the ring-carbon
// heteroatom suffixes and the exocyclic-carbon suffixes nameNaphthaleneFusion
// already supports. Anything else (ESTER, ACYL_HALIDE, halide-class
// suffixes, P/As/Sb acids) is correctly left unsupported here -- those
// molecules keep today's existing rejection message, zero regression.
int pCount = static_cast<int>(principalCarbons.size());
QString bareWord;
bool exocyclicCarbonSuffix = false;
if (winningType == GroupType::ALCOHOL) bareWord = "ol";
else if (winningType == GroupType::KETONE) bareWord = "one";
else if (winningType == GroupType::THIONE) bareWord = "thione";
else if (winningType == GroupType::AMINE) bareWord = "amine";
else if (winningType == GroupType::THIOL) bareWord = "thiol";
else if (winningType == GroupType::SELENOL) bareWord = "selenol";
else if (winningType == GroupType::TELLUROL) bareWord = "tellurol";
else if (winningType == GroupType::IMINE) bareWord = "imine";
else if (winningType == GroupType::HYDROPEROXIDE) bareWord = "peroxol";
else if (winningType == GroupType::SULFONIC_ACID) bareWord = "sulfonic acid";
else if (winningType == GroupType::SULFONAMIDE) bareWord = "sulfonamide";
else if (winningType == GroupType::SULFINIC_ACID) bareWord = "sulfinic acid";
else if (winningType == GroupType::SULFINAMIDE) bareWord = "sulfinamide";
else if (winningType == GroupType::ACID) { bareWord = "carboxylic acid"; exocyclicCarbonSuffix = true; }
else if (winningType == GroupType::AMIDE) { bareWord = "carboxamide"; exocyclicCarbonSuffix = true; }
else if (winningType == GroupType::THIOAMIDE) { bareWord = "carbothioamide"; exocyclicCarbonSuffix = true; }
else if (winningType == GroupType::HYDRAZIDE) { bareWord = "carbohydrazide"; exocyclicCarbonSuffix = true; }
else if (winningType == GroupType::AMIDINE) { bareWord = "carboximidamide"; exocyclicCarbonSuffix = true; }
else if (winningType == GroupType::NITRILE) { bareWord = "carbonitrile"; exocyclicCarbonSuffix = true; }
else if (winningType == GroupType::ALDEHYDE) { bareWord = "carbaldehyde"; exocyclicCarbonSuffix = true; }
else if (winningType == GroupType::ESTER) {
    bareWord = "carboxylate";
    exocyclicCarbonSuffix = true;
    for (int pc : principalCarbons) {
        if (!carbonGroup.count(pc) || carbonGroup.at(pc) != GroupType::ESTER) continue;
        int ringNei = -1;
        for (int nei : g.nodes[pc].neighbors) {
            if (ringNodeSet.count(nei)) { ringNei = nei; break; }
        }
        if (ringNei == -1 || !fgc.esterAlkylRoot.count(pc) || !fgc.esterOxygen.count(pc)) {
            out.supported = false;
            out.unsupportedError = "Substituents on fused ring systems named via this mechanism are not yet supported.";
            return out;
        }
        int alkylRoot = fgc.esterAlkylRoot.at(pc);
        int sO = fgc.esterOxygen.at(pc);
        QString alkylName = iupacNameEsterOAlkylGroupImpl(EsterOAlkylQuery{
            g, alkylRoot, sO, allSSSRRings, ringNodeSet, indigoToGraphIdx, mol,
            activePrepStereo, &out.handledStereoIds,
            prepBondStereo, &out.handledBonds});
        if (alkylName.isEmpty()) {
            out.supported = false;
            out.unsupportedError = "Substituents on fused ring systems named via this mechanism are not yet supported.";
            return out;
        }
        const bool isSimple = iupacIsSimpleEsterHydrocarbylGroup(g, alkylRoot, sO, allSSSRRings, alkylName);
        out.ctx.esterTerms.push_back(FusedEsterTerm{ringNei, alkylName, isSimple});
    }
    out.ctx.esterPrefix = iupacResolveFusedEsterPrefix(out.ctx, {});
}
else if (winningType == GroupType::ACYL_HALIDE) {
    int hz = -1;
    if (!iupacResolveUniformHalideMapZ(principalCarbons, fgc.acylHalideHalogen, hz)) {
        out.supported = false;
        out.unsupportedError = "Multiple principal halide groups with different halogens are not supported in this phase.";
        return out;
    }
    const QString hName = iupacAcylHalideSuffixWord(hz);
    if (hName.isEmpty()) {
        out.supported = false;
        out.unsupportedError = "Substituents on fused ring systems named via this mechanism are not yet supported.";
        return out;
    }
    bareWord = "carbonyl " + hName;
    exocyclicCarbonSuffix = true;
}

if (winningType != GroupType::NONE && bareWord.isEmpty()) {
    out.supported = false;
    out.unsupportedError = "Substituents on fused ring systems named via this mechanism are not yet supported.";
    return out;
}

if (!bareWord.isEmpty()) {
    out.ctx.suffixWord = (pCount == 1) ? bareWord : (multiPrefix(pCount) + bareWord);
    out.ctx.elideTerminalE = isVowel(out.ctx.suffixWord.at(0));
    for (int pc : principalCarbons) {
        if (exocyclicCarbonSuffix) {
            // pc is the exocyclic defining carbon (e.g. the -COOH carbon);
            // the suffix locant belongs to its RING neighbor.
            int ringNei = -1;
            for (int nei : g.nodes[pc].neighbors) {
                if (ringNodeSet.count(nei)) { ringNei = nei; break; }
            }
            if (ringNei == -1) {
                out.supported = false;
                out.unsupportedError = "Substituents on fused ring systems named via this mechanism are not yet supported.";
                return out;
            }
            out.ctx.principalRingAtoms.push_back(ringNei);
            out.ctx.handledExocyclicNeighbors.insert(pc);
        } else {
            // pc is the ring atom itself; the defining heteroatom neighbor
            // (and nothing else) is what the generic prefix scan must skip.
            out.ctx.principalRingAtoms.push_back(pc);
            for (int nei : g.nodes[pc].neighbors) {
                if (ringNodeSet.count(nei)) continue;
                int nz = g.nodes[nei].atomicNumber;
                bool isAzide = (carbonAzide.count(pc) && std::find(carbonAzide.at(pc).begin(), carbonAzide.at(pc).end(), nei) != carbonAzide.at(pc).end());
                if (!isAzide && (nz == 7 || nz == 8 || nz == 16 || nz == 34 || nz == 52)) {
                    out.ctx.handledExocyclicNeighbors.insert(nei);
                }
            }
        }
    }
}

// Partition every remaining exocyclic bond: let the caller's own
// simpleRingSubstituentName handle plain alkyl/halogen (by leaving it
// alone here), and classify everything else (the same per-neighbor
// switch nameNaphthaleneFusion uses) into out.extraSubs.
// Preserve Row 707/Test 767 sulfoxide exclusion in fused Phase 31 context.
ChalcogenOxidationSets prepChalc{
    thioetherSulfurs, sulfoxideSulfurs, sulfoneSulfurs,
    selenoetherSeleniums, selenoxideSeleniums, selenoneSeleniums,
    telluroetherTelluriums, telluroxideTelluriums, telluroneTelluriums,
    disulfideSulfurs
};
std::function<void()> prepEnsureStereo = ensureStereo;
bool prepSubErr = false;
SubstituentContext prepSubCtx{
    g, mol, allSSSRRings, prepChalc,
    carbonSulfonamide, carbonSulfinamide,
    activePrepStereo, prepEnsureStereo, &out.handledStereoIds,
    &prepBondStereo, &out.handledBonds, &ringNodeSet, &prepSubErr, true
};
for (int rNode : ringNodeSet) {
    for (size_t j = 0; j < g.nodes[rNode].neighbors.size(); ++j) {
        int nei = g.nodes[rNode].neighbors[j];
        int order = g.nodes[rNode].bondOrders[j];
        if (ringNodeSet.count(nei)) continue;
        if (g.nodes[nei].atomicNumber == 1) continue;
        if (out.ctx.handledExocyclicNeighbors.count(nei)) continue;
        if (extraSkipNodes.count(nei)) continue;

        if (!iupacBranchHasStereoOrCIP(BranchStereoCheckQuery{g, nei, rNode, ringNodeSet, activePrepStereo, prepBondStereo})) {
            QString existingName = iupacNameFusedRingSubstituentImpl(FusedRingSubQuery{g, rNode, nei, ringNodeSet, allSSSRRings, mol, false});
            if (!existingName.isEmpty()) continue; // native path handles it
        }

        int nz = g.nodes[nei].atomicNumber;
        QString subName;
        bool skipPrincipal = (nz == 8 && order == 1 && !fgc.etherOxygens.count(nei) && winningType == GroupType::ALCOHOL &&
                              (g.nodes[nei].totalH >= 1 || g.nodes[nei].neighbors.size() == 1)) ||
                             (nz == 8 && order == 2 && (winningType == GroupType::ALDEHYDE || winningType == GroupType::KETONE)) ||
                             (nz == 16 && order == 2 && (winningType == GroupType::THIAL || winningType == GroupType::THIONE)) ||
                             (nz == 7 && order == 1 && winningType == GroupType::AMINE &&
                              !(carbonAzide.count(rNode) && std::find(carbonAzide.at(rNode).begin(), carbonAzide.at(rNode).end(), nei) != carbonAzide.at(rNode).end()) &&
                              !isIsocyanateNitrogen(nei, rNode, g) && !isNitroNitrogen(nei, rNode, g) &&
                              !isNitrosoNitrogen(nei, rNode, g));
        if (!skipPrincipal) {
            prepSubErr = false;
            subName = nameSubstituentSubtree(nei, rNode, ringNodeSet, prepSubCtx);
        }
        if (subName.isEmpty()) {
            subName = iupacNameFusedRingSubstituentImpl(FusedRingSubQuery{g, rNode, nei, ringNodeSet, allSSSRRings, mol, true,
                                               activePrepStereo, &out.handledStereoIds, prepBondStereo, &out.handledBonds});
        }
        if (subName.isEmpty()) {
            subName = nameBranchGraph({g, nei, rNode, allSSSRRings, ringNodeSet, activePrepStereo, &out.handledStereoIds, mol, prepBondStereo, &out.handledBonds});
            if (!subName.isEmpty() && iupacBranchHasStereoOrCIP(BranchStereoCheckQuery{g, nei, rNode, ringNodeSet, activePrepStereo, prepBondStereo, &out.handledStereoIds, &out.handledBonds})) {
                subName = spliceAcyclicBranchStereo({subName, g, nei, rNode, allSSSRRings, activePrepStereo, &out.handledStereoIds, prepBondStereo, &out.handledBonds});
            }
        }
        if (subName.isEmpty()) {
            out.supported = false;
            out.unsupportedError = "Substituents on fused ring systems named via this mechanism are not yet supported.";
            return out;
        }
        out.ctx.handledExocyclicNeighbors.insert(nei);
        out.extraSubs.push_back({rNode, subName});
    }
}

return out;
    
}

bool iupacHasAcyclicChainSeniorGroup(const FusedRuntimeEnv &env, const std::set<int> &systemNodes,
                                      const FunctionalGroupClassification &fgc) {
    const Graph &g = env.g;
    const std::set<int> &allSSSRNodes = env.allSSSRNodes;
for (const auto &pair : fgc.carbonGroup) {
    if (pair.second != fgc.combinedWinner) continue;
    int cNode = pair.first;
    bool isOnRing = systemNodes.count(cNode) > 0;
    if (!isOnRing) {
        for (size_t k = 0; k < g.nodes[cNode].neighbors.size(); ++k) {
            int nei = g.nodes[cNode].neighbors[k];
            if (systemNodes.count(nei) > 0) { isOnRing = true; break; }
            // N-acylamino substituent directly attached to the ring (ring-NH-C(=O)-R, e.g. afatinib):
            // fused ring dispatchers already format this as '<loc>-(...amido)<ring>'.
            if ((pair.second == GroupType::AMIDE || pair.second == GroupType::THIOAMIDE) &&
                g.nodes[nei].atomicNumber == 7 && g.nodes[cNode].bondOrders[k] == 1) {
                for (int nNei : g.nodes[nei].neighbors) {
                    if (nNei != cNode && systemNodes.count(nNei) > 0) {
                        isOnRing = true;
                        break;
                    }
                }
                if (isOnRing) break;
            }
            // Subordinate thioester on ring (-S-C(=O)-R, e.g. SPIRONOLACTONE):
            // when the ring carries its own ketone or senior group, keep the ring as parent.
            if (pair.second == GroupType::KETONE &&
                g.nodes[nei].atomicNumber == 16 && g.nodes[cNode].bondOrders[k] == 1 &&
                fgc.winningRingGroup != GroupType::NONE &&
                groupSeniorityRank(fgc.winningRingGroup) <= groupSeniorityRank(GroupType::KETONE)) {
                for (int sNei : g.nodes[nei].neighbors) {
                    if (sNei != cNode && systemNodes.count(sNei) > 0) {
                        isOnRing = true;
                        break;
                    }
                }
                if (isOnRing) break;
            }
        }
    }
    if (isOnRing) continue;
    if (allSSSRNodes.count(cNode) == 0) {
        bool exoToAnyRing = false;
        for (int nei : g.nodes[cNode].neighbors) {
            if (allSSSRNodes.count(nei) > 0) { exoToAnyRing = true; break; }
        }
        if (!exoToAnyRing) return true;
    }
}
return false;
    
}

} // namespace iupac_core
