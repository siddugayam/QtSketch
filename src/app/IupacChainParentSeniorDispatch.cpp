#include "IupacCoreInternal.h"
#include "NameAssembly.h"
#include <algorithm>

namespace iupac_core {

IupacResult iupacTryNameRingNAcylMethanone(const FusedRuntimeEnv &env) {
    const FunctionalGroupClassification &fgcSubScan = *env.fgcSubScan;
    int mol = env.mol;
    const Graph &g = env.g;
    std::map<int, QChar> &stereoByGraphId = env.stereoByGraphId;
    const std::function<void()> &ensureStereo = env.ensureStereo;
    const std::function<const std::map<std::pair<int, int>, QChar> &()> &computeGraphBondCIP = env.computeGraphBondCIP;
    const std::set<int> &allSSSRNodes = env.allSSSRNodes;
    const std::vector<std::set<int>> &allSSSRRings = env.allSSSRRings;
    const std::map<int, int> &carbonSulfonamide = env.fg.carbonSulfonamide;
    const std::map<int, int> &carbonSulfinamide = env.fg.carbonSulfinamide;
struct AcylBridge { int cAcyl; int sN; int cOther; };
std::vector<AcylBridge> candAcyl;
for (int i = 0; i < static_cast<int>(g.nodes.size()); ++i) {
    if (allSSSRNodes.count(i) || g.nodes[i].atomicNumber != 6 || g.nodes[i].neighbors.size() != 3) continue;
    int dblO = -1, sN = -1, cOther = -1;
    for (size_t k = 0; k < g.nodes[i].neighbors.size(); ++k) {
        int nb = g.nodes[i].neighbors[k];
        int bo = g.nodes[i].bondOrders[k];
        int nz = g.nodes[nb].atomicNumber;
        if (nz == 8 && bo == 2 && dblO == -1) dblO = nb;
        else if (nz == 7 && bo == 1 && allSSSRNodes.count(nb) && sN == -1) sN = nb;
        else if (nz == 6 && bo == 1 && cOther == -1) cOther = nb;
    }
    if (dblO != -1 && sN != -1 && cOther != -1) {
        candAcyl.push_back({i, sN, cOther});
    }
}
if (candAcyl.size() != 1) return {false, "", ""};
const int cAcyl = candAcyl[0].cAcyl;
const int ketRank = groupSeniorityRank(GroupType::KETONE);
for (const auto &kv : fgcSubScan.carbonGroup) {
    if (kv.first != cAcyl && groupSeniorityRank(kv.second) < ketRank) {
        return {false, "", ""};
    }
}
ensureStereo();
const std::map<std::pair<int, int>, QChar> methBondCIP =
    molHasStereoOrCisTrans(mol) ? computeGraphBondCIP() : std::map<std::pair<int, int>, QChar>{};
std::set<int> handledS;
std::set<std::pair<int, int>> handledB;
ChalcogenOxidationSets methChalc = classifyChalcogenOxidationStates(g);
SubstituentContext methCtx{
    g, mol, allSSSRRings, methChalc,
    carbonSulfonamide, carbonSulfinamide,
    stereoByGraphId, ensureStereo, &handledS,
    &methBondCIP, &handledB,
    nullptr, nullptr, false
};
std::set<int> forb{cAcyl};
QString s1 = nameSubstituentSubtree(candAcyl[0].sN, cAcyl, forb, methCtx);
QString s2 = nameSubstituentSubtree(candAcyl[0].cOther, cAcyl, forb, methCtx);
if (s1.isEmpty() || s2.isEmpty()) return {false, "", ""};
for (const auto &kv : stereoByGraphId) if (!handledS.count(kv.first)) return {false, "", ""};
for (const auto &kv : methBondCIP) if (!handledB.count(kv.first)) return {false, "", ""};
auto wrapKetoneGroup = [&](const QString &tok) -> QString {
    QString w = wrapComplexTokenForInsertion(tok);
    if (!w.startsWith('(') && !w.startsWith('[') && !w.startsWith('{')) return "(" + w + ")";
    return w;
};
QString nm;
if (s1 == s2) {
    bool plain = !s1.contains('(') && !s1.contains('[') && !s1.contains('-') &&
                 !std::any_of(s1.begin(), s1.end(), [](QChar c) { return c.isDigit(); });
    nm = (plain ? ("di" + s1) : ("bis" + wrapKetoneGroup(s1))) + QStringLiteral("methanone");
} else {
    const bool aFirst = alphabetizationKey(s1).toLower() < alphabetizationKey(s2).toLower();
    nm = wrapKetoneGroup(aFirst ? s1 : s2) + wrapKetoneGroup(aFirst ? s2 : s1) + QStringLiteral("methanone");
}
if (!hasBalancedDelimiters(nm)) return {false, "", ""};
return {true, nm, ""};
    
}

bool iupacRunChainParentSeniorDispatch(const FusedRuntimeEnv &env, const std::set<int> &ringNodeSet,
                                       const FunctionalGroupClassification &fgc, IupacResult &outRes) {
    int mol = env.mol;
    const std::map<int, int> &indigoToGraphIdx = env.indigoToGraphIdx;
    const Graph &g = env.g;
    const std::function<void()> &ensureStereo = env.ensureStereo;
    const std::set<int> &allSSSRNodes = env.allSSSRNodes;
    const std::vector<std::set<int>> &allSSSRRings = env.allSSSRRings;
    const std::map<int, int> &carbonSulfonamide = env.fg.carbonSulfonamide;
    const std::map<int, int> &carbonSulfinamide = env.fg.carbonSulfinamide;
    const std::map<int, int> &carbonBoronicAcid = env.fg.carbonBoronicAcid;
    const std::map<int, int> &carbonPhosphine = env.fg.carbonPhosphine;
    auto tryNameRingNAcylMethanone = [&]() { return iupacTryNameRingNAcylMethanone(env); };
ParentChoice choice = selectSeniorParent(g, ringNodeSet, allSSSRRings, fgc);
if (choice.kind != SeniorParentKind::CHAIN_PARENT) return false;
GroupType combinedWinner = choice.winningClass;
const std::map<int, GroupType> &carbonGroup = fgc.carbonGroup;
if (combinedWinner == GroupType::BORONIC_ACID || combinedWinner == GroupType::PHOSPHINE) {
    int pOrBCarbon = -1;
    for (const auto &pair : carbonGroup) {
        if (pair.second == combinedWinner) {
            bool isOnOrExocyclic = ringNodeSet.count(pair.first) > 0;
            if (!isOnOrExocyclic) {
                for (int nei : g.nodes[pair.first].neighbors) {
                    if (ringNodeSet.count(nei) > 0) { isOnOrExocyclic = true; break; }
                }
            }
            if (!isOnOrExocyclic) {
                pOrBCarbon = pair.first;
                break;
            }
        }
    }
    if (pOrBCarbon != -1) {
        int pOrBNode = (combinedWinner == GroupType::PHOSPHINE) ? carbonPhosphine.at(pOrBCarbon) : carbonBoronicAcid.at(pOrBCarbon);
        QString alkylName = nameBranchGraph({g, pOrBCarbon, pOrBNode, allSSSRRings, {}, {}, nullptr, mol});
        if (alkylName.isEmpty()) {
            outRes = {false, "", "Unsupported boronic acid/phosphine alkyl group."};
            return true;
        }
        if (alkylName.startsWith("(") && alkylName.endsWith(")")) {
            alkylName = alkylName.mid(1, alkylName.length() - 2);
        }
        QString fullName = alkylName + ((combinedWinner == GroupType::PHOSPHINE) ? "phosphine" : "boronic acid");
        outRes = {true, fullName, ""};
        return true;
    }
} else if (isChainParentWithRingSubstituentSupported(combinedWinner) ||
           combinedWinner == GroupType::AMINE || combinedWinner == GroupType::SULFONAMIDE ||
           combinedWinner == GroupType::SULFINAMIDE || combinedWinner == GroupType::THIOAMIDE) {
    // Defer atom+bond CIP expansion until nameChainParentWithRingSubstituent
    // passes its fast structural gates (avoiding >8s Indigo CIP hangs on
    // polycyclic fused/bridged cages that immediately fall through).
    std::map<int, QChar> &stereoByGraphId = env.stereoByGraphId;
    std::map<std::pair<int, int>, QChar> chainBondStereo;
    StereoResult chainEzRes{true, "", ""};
    bool chainStereoPrepared = false;
    auto ensureChainStereo = [&]() {
        if (chainStereoPrepared) return;
        chainStereoPrepared = true;
        ensureStereo();
        chainEzRes = iupacProcessDoubleBondStereoImpl(DoubleBondStereoQuery{mol, g, ringNodeSet, {}, stereoByGraphId, chainBondStereo, false, allSSSRNodes});
    };
    std::set<int> handledBranchStereoIds;
    std::set<std::pair<int, int>> handledChainBonds;
    std::set<int> selectedPC;
    std::map<int, int> chainNodeLocants;
    bool isMultChain = false;
    QString chainName = isChainParentWithRingSubstituentSupported(combinedWinner)
        ? iupacNameChainParentWithRingSubImpl(ChainWithRingSubQuery{mol, indigoToGraphIdx, g, ringNodeSet, allSSSRRings, carbonGroup, combinedWinner, stereoByGraphId, &handledBranchStereoIds, carbonSulfonamide, carbonSulfinamide, ensureChainStereo, chainBondStereo, &handledChainBonds, &selectedPC, &fgc.acylHalideHalogen, &chainNodeLocants, &isMultChain})
        : QString();
    if (!chainEzRes.ok) chainName.clear();
    std::set<int> pCarbons;
    for (const auto &pair : carbonGroup) { if (pair.second == combinedWinner) pCarbons.insert(pair.first); }
    if (!chainName.isEmpty()) {
        if (isMultChain) {
            outRes = {true, chainName, ""};
            return true;
        }
        const std::set<int> &activePCarbons = !selectedPC.empty() ? selectedPC : pCarbons;
        bool handledN = chainName.startsWith("N-") || chainName.contains("-N-");
        if (!handledN && (combinedWinner == GroupType::AMINE || combinedWinner == GroupType::AMIDE ||
            combinedWinner == GroupType::THIOAMIDE || combinedWinner == GroupType::SULFONAMIDE ||
            combinedWinner == GroupType::SULFINAMIDE || combinedWinner == GroupType::HYDRAZIDE)) {
            ensureChainStereo();
            int subNCount = countSubstitutedPrincipalNitrogens(g, activePCarbons, ringNodeSet, combinedWinner);
            auto nsub = iupacTryBuildPrincipalNSubPrefixImpl(PrincipalNSubQuery{g, activePCarbons, combinedWinner, allSSSRRings, {}, mol,
                                                             stereoByGraphId, &handledBranchStereoIds, chainBondStereo, &handledChainBonds, ensureStereo, &chainNodeLocants});
            if (nsub.handled && !nsub.fragments.empty() && nsub.coveredSubstitutedNitrogens == subNCount) {
                chainName = joinNPrefixWithChainName(formatSortedNFragments(nsub.fragments), chainName);
                handledN = true;
            }
        }
        if (!handledN) {
            auto res = checkPrincipalHeteroatomsUnsubstituted(g, activePCarbons, combinedWinner, ringNodeSet);
            if (res.hasError) { outRes = {false, "", res.msg}; return true; }
        } else {
            if (handledChainBonds.size() < chainBondStereo.size()) {
                outRes = {false, "", "Stereogenic double bonds not on the primary substituent path are not supported in this phase."};
                return true;
            }
            if (handledBranchStereoIds.size() < stereoByGraphId.size()) {
                outRes = {false, "", "Stereocenters on ring N-substituents are not supported in this phase."};
                return true;
            }
        }
        outRes = {true, chainName, ""};
        return true;
    }
    // Ring attached on principal N-substituent side (e.g. AGOMELATINE, SELEGILINE, LACOSAMIDE,
    // CHLORAMPHENICOL, N-phenylmethanesulfonamide): name the acyclic C-chain parent at seedPCs
    // (preserving cSidePureLinear fast-path when unbranched linear alkane) + N-prefix.
    {
        const std::set<int> &seedPCs = !selectedPC.empty() ? selectedPC : pCarbons;
        bool arylAmineOnRing = false;
        if (combinedWinner == GroupType::AMINE) {
            for (int rpc : pCarbons) {
                if (ringNodeSet.count(rpc)) { arylAmineOnRing = true; break; }
            }
        }
        const bool onlyOnePrincipalCarbon = (pCarbons.size() == 1);
        bool seedsOutsideRings = !arylAmineOnRing && !seedPCs.empty();
        for (int spc : seedPCs) {
            if (ringNodeSet.count(spc) || allSSSRNodes.count(spc)) { seedsOutsideRings = false; break; }
        }
        if (seedsOutsideRings) {
            const int pc = (seedPCs.size() == 1) ? *seedPCs.begin() : -1;
            int pcSulfur = -1;
            if (pc >= 0) {
                if (combinedWinner == GroupType::SULFONAMIDE && carbonSulfonamide.count(pc)) pcSulfur = carbonSulfonamide.at(pc);
                else if (combinedWinner == GroupType::SULFINAMIDE && carbonSulfinamide.count(pc)) pcSulfur = carbonSulfinamide.at(pc);
            }
            std::set<int> cSideNodes(seedPCs.begin(), seedPCs.end());
            std::vector<int> cQueue(seedPCs.begin(), seedPCs.end());
            bool cSidePureLinear = onlyOnePrincipalCarbon && (pc >= 0);
            bool cSideTouchesRing = false;
            int pcPrincipalNSeen = 0;
            for (size_t qi = 0; qi < cQueue.size() && !cSideTouchesRing; ++qi) {
                int u = cQueue[qi];
                int cDeg = 0;
                for (size_t j = 0; j < g.nodes[u].neighbors.size(); ++j) {
                    int v = g.nodes[u].neighbors[j];
                    int z = g.nodes[v].atomicNumber;
                    int bo = g.nodes[u].bondOrders[j];
                    if (z == 1) continue;
                    if (ringNodeSet.count(v) || allSSSRNodes.count(v)) { cSideTouchesRing = true; break; }
                    if (z == 6) {
                        if (bo != 1) cSidePureLinear = false;
                        if (!cSideNodes.count(v)) {
                            cSideNodes.insert(v);
                            cQueue.push_back(v);
                        }
                        cDeg++;
                    } else if (u != pc) {
                        cSidePureLinear = false;
                    } else {
                        bool isPrincipalHetero = false;
                        if ((combinedWinner == GroupType::SULFONAMIDE || combinedWinner == GroupType::SULFINAMIDE) && v == pcSulfur) {
                            isPrincipalHetero = true;
                        } else if (combinedWinner == GroupType::AMIDE && ((z == 8 && bo == 2) || (z == 7 && bo == 1 && ++pcPrincipalNSeen == 1))) {
                            isPrincipalHetero = true;
                        } else if (combinedWinner == GroupType::THIOAMIDE && ((z == 16 && bo == 2) || (z == 7 && bo == 1 && ++pcPrincipalNSeen == 1))) {
                            isPrincipalHetero = true;
                        } else if (combinedWinner == GroupType::AMINE && z == 7 && bo == 1 &&
                                   !isNitroNitrogen(v, pc, g) && !isNitrosoNitrogen(v, pc, g) &&
                                   !isAzideNitrogen(v, pc, g) && !isIsocyanateNitrogen(v, pc, g) &&
                                   !isAzoNitrogen(v, pc, g) && ++pcPrincipalNSeen == 1) {
                            isPrincipalHetero = true;
                        }
                        if (!isPrincipalHetero) cSidePureLinear = false;
                    }
                }
                if (cDeg > 2 || (u == pc && cDeg > 1)) cSidePureLinear = false;
            }
            if (!cSideTouchesRing && cSidePureLinear) {
                int k = static_cast<int>(cSideNodes.size());
                QString cRoot = chainRoot(k);
                if (!cRoot.isEmpty()) {
                    QString suffix;
                    if (combinedWinner == GroupType::AMIDE) suffix = cRoot + "anamide";
                    else if (combinedWinner == GroupType::THIOAMIDE) suffix = cRoot + "anethioamide";
                    else if (combinedWinner == GroupType::SULFONAMIDE) suffix = cRoot + "anesulfonamide";
                    else if (combinedWinner == GroupType::SULFINAMIDE) suffix = cRoot + "anesulfinamide";
                    else if (combinedWinner == GroupType::AMINE) suffix = cRoot + ((k <= 2) ? "anamine" : "an-1-amine");
                    if (!suffix.isEmpty()) {
                        ensureChainStereo();
                        if (!chainEzRes.ok) {
                            outRes = {false, "", chainEzRes.error};
                            return true;
                        }
                        std::set<int> linearNHandledStereo;
                        std::set<std::pair<int, int>> linearNHandledBonds;
                        int subNCount = countSubstitutedPrincipalNitrogens(g, pCarbons, allSSSRNodes, combinedWinner);
                        const std::map<int, int> linearLocMap{{pc, 1}};
                        auto nsub = iupacTryBuildPrincipalNSubPrefixImpl(PrincipalNSubQuery{
                            g, pCarbons, combinedWinner, allSSSRRings, {}, mol,
                            stereoByGraphId, &linearNHandledStereo, chainBondStereo, &linearNHandledBonds,
                            ensureChainStereo, &linearLocMap});
                        if (nsub.handled && !nsub.fragments.empty() && nsub.coveredSubstitutedNitrogens == subNCount) {
                            if (linearNHandledBonds.size() < chainBondStereo.size()) {
                                outRes = {false, "", "Stereogenic double bonds not on the primary substituent path are not supported in this phase."};
                                return true;
                            }
                            if (linearNHandledStereo.size() < stereoByGraphId.size()) {
                                outRes = {false, "", "Stereocenters on ring N-substituents are not supported in this phase."};
                                return true;
                            }
                            outRes = {true, formatSortedNFragments(nsub.fragments) + suffix, ""};
                            return true;
                        }
                    }
                }
            } else if (!cSideTouchesRing &&
                       (combinedWinner == GroupType::AMIDE || combinedWinner == GroupType::THIOAMIDE ||
                        combinedWinner == GroupType::SULFONAMIDE || combinedWinner == GroupType::SULFINAMIDE ||
                        combinedWinner == GroupType::AMINE || combinedWinner == GroupType::HYDRAZIDE)) {
                ensureChainStereo();
                if (!chainEzRes.ok) {
                    outRes = {false, "", chainEzRes.error};
                    return true;
                }
                std::set<int> nSideNodes;
                std::vector<int> nQueue;
                for (int spc : seedPCs) {
                    if (combinedWinner == GroupType::SULFONAMIDE || combinedWinner == GroupType::SULFINAMIDE) {
                        for (int sNode : g.nodes[spc].neighbors) {
                            if (g.nodes[sNode].atomicNumber != 16) continue;
                            for (size_t sj = 0; sj < g.nodes[sNode].neighbors.size(); ++sj) {
                                int nNode = g.nodes[sNode].neighbors[sj];
                                if (g.nodes[nNode].atomicNumber == 7 && g.nodes[sNode].bondOrders[sj] == 1 &&
                                    !cSideNodes.count(nNode) && nSideNodes.insert(nNode).second) {
                                    nQueue.push_back(nNode);
                                }
                            }
                        }
                    } else {
                        for (size_t nj = 0; nj < g.nodes[spc].neighbors.size(); ++nj) {
                            int nNode = g.nodes[spc].neighbors[nj];
                            if (g.nodes[nNode].atomicNumber != 7 || g.nodes[spc].bondOrders[nj] != 1) continue;
                            if (combinedWinner == GroupType::AMINE &&
                                (isNitroNitrogen(nNode, spc, g) || isNitrosoNitrogen(nNode, spc, g) ||
                                 isAzideNitrogen(nNode, spc, g) || isIsocyanateNitrogen(nNode, spc, g) ||
                                 isAzoNitrogen(nNode, spc, g))) continue;
                            if (!cSideNodes.count(nNode) && nSideNodes.insert(nNode).second) {
                                nQueue.push_back(nNode);
                            }
                        }
                    }
                }
                for (size_t qi = 0; qi < nQueue.size(); ++qi) {
                    int u = nQueue[qi];
                    for (int v : g.nodes[u].neighbors) {
                        if (g.nodes[v].atomicNumber <= 1 || cSideNodes.count(v)) continue;
                        if ((combinedWinner == GroupType::SULFONAMIDE || combinedWinner == GroupType::SULFINAMIDE) &&
                            g.nodes[v].atomicNumber == 16) {
                            bool touchesSeed = false;
                            for (int sn : g.nodes[v].neighbors) if (seedPCs.count(sn)) { touchesSeed = true; break; }
                            if (touchesSeed) continue;
                        }
                        if (nSideNodes.insert(v).second) nQueue.push_back(v);
                    }
                }
                std::set<int> nSideStereoMask;
                for (const auto &kv : stereoByGraphId) {
                    if (nSideNodes.count(kv.first)) nSideStereoMask.insert(kv.first);
                }
                AtomLocantTrialGuard locGuard(mol);
                std::set<int> tempHandledStereo = nSideStereoMask;
                std::set<std::pair<int, int>> genNHandledBonds;
                std::map<int, int> genChainLocants;
                QString genChainName = nameAcyclicChainParentWithSubstituents({
                    g, seedPCs, seedPCs, allSSSRNodes, {}, combinedWinner, -1, mol,
                    allSSSRRings, stereoByGraphId, &tempHandledStereo, chainBondStereo, &genNHandledBonds, &genChainLocants});
                if (!genChainName.isEmpty() && !genChainLocants.empty()) {
                    std::set<int> genNHandledStereo;
                    for (int sid : tempHandledStereo) {
                        if (!nSideStereoMask.count(sid)) genNHandledStereo.insert(sid);
                    }
                    int subNCount = countSubstitutedPrincipalNitrogens(g, seedPCs, allSSSRNodes, combinedWinner);
                    auto nsub = iupacTryBuildPrincipalNSubPrefixImpl(PrincipalNSubQuery{
                        g, seedPCs, combinedWinner, allSSSRRings, {}, mol,
                        stereoByGraphId, &genNHandledStereo, chainBondStereo, &genNHandledBonds,
                        ensureChainStereo, &genChainLocants});
                    if (nsub.handled && !nsub.fragments.empty() &&
                        nsub.coveredSubstitutedNitrogens == subNCount) {
                        if (genNHandledBonds.size() < chainBondStereo.size()) {
                            outRes = {false, "", "Stereogenic double bonds not on the primary substituent path are not supported in this phase."};
                            return true;
                        }
                        if (genNHandledStereo.size() < stereoByGraphId.size()) {
                            outRes = {false, "", "Stereocenters on ring N-substituents are not supported in this phase."};
                            return true;
                        }
                        locGuard.commit();
                        outRes = {true, joinNPrefixWithChainName(formatSortedNFragments(nsub.fragments), genChainName), ""};
                        return true;
                    }
                }
            }
        }
    }
}
if (combinedWinner == GroupType::AMIDE && choice.ringCount >= 1 && choice.chainCount >= 2) {
    return false;
}
outRes = {false, "", "A chain-based principal group outranks the ring in this structure; chain-as-parent seniority (P-44.1.1) for this ring/class combination is not yet supported."};
return true;
    
}

QString iupacTryChainParentWithRingAndNSub(const FusedRuntimeEnv &env, const std::set<int> &sysNodes,
                                           const FunctionalGroupClassification &fgcIn, QString *outHardError) {
    int mol = env.mol;
    const std::map<int, int> &indigoToGraphIdx = env.indigoToGraphIdx;
    const Graph &g = env.g;
    std::map<int, QChar> &stereoByGraphId = env.stereoByGraphId;
    const std::function<void()> &ensureStereo = env.ensureStereo;
    const std::function<const std::map<std::pair<int, int>, QChar> &()> &computeGraphBondCIP = env.computeGraphBondCIP;
    const std::vector<std::set<int>> &allSSSRRings = env.allSSSRRings;
    const std::map<int, int> &carbonSulfonamide = env.fg.carbonSulfonamide;
    const std::map<int, int> &carbonSulfinamide = env.fg.carbonSulfinamide;
if (!isChainParentWithRingSubstituentSupported(fgcIn.combinedWinner)) return "";
ensureStereo();
const std::map<std::pair<int, int>, QChar> bondCIP = computeGraphBondCIP();
std::set<int> handledStereoIds;
std::set<std::pair<int, int>> handledBonds;
std::set<int> selectedPC;
std::map<int, int> chainNodeLocants;
bool isMultChain = false;
QString chainName = iupacNameChainParentWithRingSubImpl(ChainWithRingSubQuery{
    mol, indigoToGraphIdx, g, sysNodes, allSSSRRings,
    fgcIn.carbonGroup, fgcIn.combinedWinner, stereoByGraphId, &handledStereoIds,
    carbonSulfonamide, carbonSulfinamide, ensureStereo, bondCIP, &handledBonds, &selectedPC,
    &fgcIn.acylHalideHalogen, &chainNodeLocants, &isMultChain});
if (chainName.isEmpty()) {
    return "";
}

bool usedNSub = isMultChain;
if (!isMultChain) {
    if (selectedPC.empty()) return "";
    if (fgcIn.combinedWinner == GroupType::AMINE || fgcIn.combinedWinner == GroupType::AMIDE ||
        fgcIn.combinedWinner == GroupType::THIOAMIDE || fgcIn.combinedWinner == GroupType::SULFONAMIDE ||
        fgcIn.combinedWinner == GroupType::SULFINAMIDE || fgcIn.combinedWinner == GroupType::HYDRAZIDE) {
        int subNCount = countSubstitutedPrincipalNitrogens(g, selectedPC, sysNodes, fgcIn.combinedWinner);
        auto nsub = iupacTryBuildPrincipalNSubPrefixImpl(PrincipalNSubQuery{
            g, selectedPC, fgcIn.combinedWinner, allSSSRRings, {}, mol,
            stereoByGraphId, &handledStereoIds, bondCIP, &handledBonds, ensureStereo, &chainNodeLocants});
        if (!nsub.handled || nsub.coveredSubstitutedNitrogens != subNCount) return "";
        if (!nsub.fragments.empty()) {
            usedNSub = true;
            chainName = joinNPrefixWithChainName(formatSortedNFragments(nsub.fragments), chainName);
        }
    }
}
if (!usedNSub) {
    auto hRes = checkPrincipalHeteroatomsUnsubstituted(g, selectedPC, fgcIn.combinedWinner);
    if (hRes.hasError) {
        if (outHardError) *outHardError = hRes.msg;
        return "";
    }
}
for (const auto &kv : bondCIP) {
    if ((!sysNodes.count(kv.first.first) || !sysNodes.count(kv.first.second)) &&
        !handledBonds.count(kv.first)) {
        return "";
    }
}
return chainName;
    
}

} // namespace iupac_core
