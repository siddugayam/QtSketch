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

bool iupacRunAcyclicFunctionalScan(const FusedRuntimeEnv &env, AcyclicWorkState &st) {
    const int mol = env.mol;
    const Graph &g = env.g;
    const auto &allSSSRNodes = env.allSSSRNodes;
    const auto &allSSSRRings = env.allSSSRRings;
    const auto &carbonAzide = env.fg.carbonAzide;
    const auto &carbonSulfonicAcid = env.fg.carbonSulfonicAcid;
    const auto &carbonSulfonamide = env.fg.carbonSulfonamide;
    const auto &carbonSulfonylHalide = env.fg.carbonSulfonylHalide;
    const auto &carbonSulfinylHalide = env.fg.carbonSulfinylHalide;
    const auto &carbonSulfinicAcid = env.fg.carbonSulfinicAcid;
    const auto &carbonSulfinamide = env.fg.carbonSulfinamide;
    const auto &carbonThiol = env.fg.carbonThiol;
    const auto &carbonSelenol = env.fg.carbonSelenol;
    const auto &carbonTellurol = env.fg.carbonTellurol;
    const auto &carbonBoronicAcid = env.fg.carbonBoronicAcid;
    const auto &carbonBorinicAcid = env.fg.carbonBorinicAcid;
    const auto &carbonPhosphonicAcid = env.fg.carbonPhosphonicAcid;
    const auto &carbonPhosphinicAcid = env.fg.carbonPhosphinicAcid;
    const auto &carbonPhosphonicDihalide = env.fg.carbonPhosphonicDihalide;
    const auto &carbonArsonicAcid = env.fg.carbonArsonicAcid;
    const auto &carbonArsinicAcid = env.fg.carbonArsinicAcid;
    const auto &carbonArsonicDihalide = env.fg.carbonArsonicDihalide;
    const auto &carbonStibonicAcid = env.fg.carbonStibonicAcid;
    const auto &carbonStibinicAcid = env.fg.carbonStibinicAcid;
    const auto &carbonPhosphine = env.fg.carbonPhosphine;
    auto &carbonGroup = st.carbonGroup;
    auto &acylHalideHalogen = st.acylHalideHalogen;
    auto &etherOxygens = st.etherOxygens;
    auto &carbonHydroperoxide = st.carbonHydroperoxide;
    auto &carbonImine = st.carbonImine;
    auto &rootlessCarbResults = st.rootlessCarbResults;
    auto &hasRootlessCarbError = st.hasRootlessCarbError;
    auto &acylHalideZ = st.acylHalideZ;
    auto &esterCarbons = st.esterCarbons;
    const HeteroAcidMapsRef heteroMaps{
        carbonSulfonicAcid, carbonSulfonamide, carbonSulfonylHalide, carbonSulfinylHalide,
        carbonSulfinicAcid, carbonSulfinamide, carbonPhosphonicAcid, carbonPhosphinicAcid,
        carbonPhosphonicDihalide, carbonArsonicAcid, carbonArsinicAcid, carbonArsonicDihalide,
        carbonStibonicAcid, carbonStibinicAcid};
    for (size_t i = 0; i < g.nodes.size(); ++i) {
        const GraphNode &node = g.nodes[i];
        if (node.atomicNumber == 8) {
            if (node.neighbors.size() == 2 && node.bondOrders[0] == 1 && node.bondOrders[1] == 1) {
                int n1 = node.neighbors[0];
                int n2 = node.neighbors[1];
                if (g.nodes[n1].atomicNumber == 6 && g.nodes[n2].atomicNumber == 6 &&
                    !isChalcogenocyanateChalcogen(g, static_cast<int>(i), -1)) {
                    etherOxygens.insert(node.id);
                }
            }
            continue;
        }
        if (node.atomicNumber != 6) continue;
        AcyclicCarbonStep cs;
        cs.i = i;
        if (iupacAcyclicScanCarbonStepA(env, cs, st)) {
            if (st.earlyResult.has_value()) return false;
            continue;
        }
        if (st.earlyResult.has_value()) return false;
        auto &doubleO = cs.doubleO; auto &singleO = cs.singleO; auto &singleN = cs.singleN;
        auto &tripleN = cs.tripleN; auto &halogens = cs.halogens; auto &doubleS = cs.doubleS;
        auto &doubleN = cs.doubleN; auto &pseudohalides = cs.pseudohalides;
        (void)doubleO; (void)singleO; (void)singleN; (void)tripleN;
        (void)halogens; (void)doubleS; (void)doubleN; (void)pseudohalides;
        if (carbonGroup.count(i) && carbonGroup[i] == GroupType::ESTER) continue;

        if (!doubleO.empty() && !singleO.empty()) {
            bool hasOH = false;
            for (int sO : singleO) {
                if (g.nodes[sO].totalH >= 1 || g.nodes[sO].neighbors.size() == 1) {
                    hasOH = true; break;
                }
            }
            if (hasOH) {
                int singleC = 0;
                for (int nei : node.neighbors) {
                    if (g.nodes[nei].atomicNumber == 6) singleC++;
                }
                if (singleC == 0 && node.totalH == 0) {
                    if (doubleO.size() == 1) {
                        int ohCount = 0;
                        for (int sO : singleO) {
                            if (g.nodes[sO].totalH >= 1 || g.nodes[sO].neighbors.size() == 1) ohCount++;
                        }
                        if (ohCount == 1 && singleN.size() == 1 && singleO.size() == 1) {
                            int nZ = singleN[0];
                            if (g.nodes[nZ].totalH == 2 && g.nodes[nZ].neighbors.size() == 1) {
                                { st.earlyResult = IupacResult{true, "carbamic acid", ""}; return false; }
                            }
                        }
                        if (ohCount == 2 && singleO.size() == 2 && singleN.empty()) {
                            { st.earlyResult = IupacResult{true, "carbonic acid", ""}; return false; }
                        }
                        if (ohCount == 1 && singleO.size() == 1 && singleN.empty() && g.nodes.size() == 7) {
                            int pNode = -1;
                            for (int nei : node.neighbors) if (g.nodes[nei].atomicNumber == 15) pNode = nei;
                            if (pNode != -1 && g.nodes[pNode].neighbors.size() == 4) {
                                int pDblO = 0, pOH = 0;
                                for (size_t pk = 0; pk < g.nodes[pNode].neighbors.size(); ++pk) {
                                    int pNei = g.nodes[pNode].neighbors[pk];
                                    if (pNei == static_cast<int>(i)) continue;
                                    if (g.nodes[pNei].atomicNumber == 8 && g.nodes[pNei].neighbors.size() == 1) {
                                        if (g.nodes[pNode].bondOrders[pk] == 2) ++pDblO;
                                        else if (g.nodes[pNode].bondOrders[pk] == 1) ++pOH;
                                    }
                                }
                                if (pDblO == 1 && pOH == 2) { st.earlyResult = IupacResult{true, "phosphonoformic acid", ""}; return false; }
                            }
                        }
                    }
                    if (hasMoreSeniorNonRootlessOutside(static_cast<int>(i), g, allSSSRNodes, heteroMaps) || !allSSSRRings.empty()) {
                        continue;
                    }
                    { st.earlyResult = IupacResult{false, "", "Carbonic/carbamic acid derivatives (rootless acyl carbons) are not supported in this phase."}; return false; }
                }
                carbonGroup[i] = GroupType::ACID;
            } else if (isPeroxyCarboxylicAcid(static_cast<int>(i), g)) {
                { st.earlyResult = IupacResult{false, "", "Peroxycarboxylic acids are not supported in this phase."}; return false; }
            }
        } else if (!doubleO.empty() && ((!halogens.empty() && singleO.empty() && singleN.empty()) || !pseudohalides.empty()) && singleO.empty()) {
            if (!halogens.empty() && halogens.size() > 1) {
                { st.earlyResult = IupacResult{false, "", "Carbonic acid halides with multiple halogens are not supported in this phase."}; return false; }
            }
            if (!pseudohalides.empty() && pseudohalides.size() > 1) {
                { st.earlyResult = IupacResult{false, "", "Acyl groups with multiple pseudohalides are not supported in this phase."}; return false; }
            }
            if (!halogens.empty() && !pseudohalides.empty()) {
                { st.earlyResult = IupacResult{false, "", "Acyl groups with both halogens and pseudohalides are not supported in this phase."}; return false; }
            }
            int singleC = 0;
            for (int nei : node.neighbors) {
                if (g.nodes[nei].atomicNumber == 6) singleC++;
            }
            if (singleC == 0) {
                { st.earlyResult = IupacResult{false, "", "Carbonic/carbamic acid derivatives (rootless acyl carbons) are not supported in this phase."}; return false; }
            }
            if (!pseudohalides.empty() &&
                isChalcogenocyanateChalcogen(g, pseudohalides[0], static_cast<int>(i))) {
                st.earlyResult = IupacResult{false, "", "Acyl cyanates are not supported in this phase."};
                return false;
            }
            carbonGroup[i] = GroupType::ACYL_HALIDE;
            if (!halogens.empty()) {
                acylHalideHalogen[i] = g.nodes[halogens[0]].atomicNumber;
            } else if (!pseudohalides.empty()) {
                // Get pseudohalide type - use first pseudohalide nitrogen
                int pn = pseudohalides[0];
                if (carbonAzide.count(static_cast<int>(i)) && std::find(carbonAzide.at(static_cast<int>(i)).begin(), carbonAzide.at(static_cast<int>(i)).end(), pn) != carbonAzide.at(static_cast<int>(i)).end()) {
                    acylHalideHalogen[i] = -11; // azide
                } else if (isIsocyanateNitrogen(pn, static_cast<int>(i), g)) {
                    // Determine isocyanate vs isothiocyanate by checking terminal atom
                    const GraphNode &pNode = g.nodes[pn];
                    for (size_t k = 0; k < pNode.neighbors.size(); ++k) {
                        int nn = pNode.neighbors[k];
                        if (nn == static_cast<int>(i)) continue;
                        if (pNode.bondOrders[k] == 2 && g.nodes[nn].atomicNumber == 6) {
                            const GraphNode &centralC = g.nodes[nn];
                            for (size_t m = 0; m < centralC.neighbors.size(); ++m) {
                                int terminal = centralC.neighbors[m];
                                if (terminal != pn && centralC.bondOrders[m] == 2) {
                                    int termZ = g.nodes[terminal].atomicNumber;
                                    if (termZ == 8) { acylHalideHalogen[i] = -12; break; }
                                    if (termZ == 16) { acylHalideHalogen[i] = -13; break; }
                                }
                            }
                        }
                    }
                    if (acylHalideHalogen[i] == 0) acylHalideHalogen[i] = -12; // default to isocyanate
                }
            }
        } else if (!doubleO.empty() && !singleN.empty()) {
            int singleC = 0;
            for (int nei : node.neighbors) {
                if (g.nodes[nei].atomicNumber == 6) singleC++;
            }
            if (singleC == 0 && !(node.totalH >= 1 && singleN.size() == 1)) {
                if (node.totalH == 0 &&
                    (allSSSRNodes.count(static_cast<int>(i)) ||
                     iupacHasOtherFunctionalOutsideImpl(RootlessOutsideQuery{static_cast<int>(i), g, allSSSRRings, allSSSRNodes, true, true}, heteroMaps))) {
                    continue;
                }
                { st.earlyResult = IupacResult{false, "", "Carbonic/carbamic acid derivatives (rootless acyl carbons) are not supported in this phase."}; return false; }
            }
            if (singleC == 1 && !allSSSRNodes.count(static_cast<int>(i)) &&
                doubleO.size() == 1 && singleN.size() == 1 && singleO.empty() &&
                halogens.empty() && pseudohalides.empty()) {
                int sN = singleN[0];
                int cOther = -1;
                for (int nei : node.neighbors) {
                    if (g.nodes[nei].atomicNumber == 6) { cOther = nei; break; }
                }
                bool isSimpleMonoRingN = false;
                if (allSSSRNodes.count(sN)) {
                    int hitIdx = -1, hitCnt = 0;
                    for (size_t ri = 0; ri < allSSSRRings.size(); ++ri) {
                        if (allSSSRRings[ri].count(sN)) { hitIdx = static_cast<int>(ri); ++hitCnt; }
                    }
                    if (hitCnt == 1 && hitIdx >= 0) {
                        bool sharesAtom = false;
                        for (size_t rj = 0; rj < allSSSRRings.size(); ++rj) {
                            if (static_cast<int>(rj) == hitIdx) continue;
                            for (int rn : allSSSRRings[hitIdx]) {
                                if (allSSSRRings[rj].count(rn)) { sharesAtom = true; break; }
                            }
                            if (sharesAtom) break;
                        }
                        isSimpleMonoRingN = !sharesAtom;
                    }
                }
                if (isSimpleMonoRingN && cOther != -1 && !allSSSRNodes.count(cOther)) {
                    carbonGroup[i] = GroupType::KETONE;
                    continue;
                }
            }
            bool isHydrazide = false;
            for (int sN : singleN) {
                for (size_t k = 0; k < g.nodes[sN].neighbors.size(); ++k) {
                    int nei = g.nodes[sN].neighbors[k];
                    if (nei != static_cast<int>(i) && g.nodes[nei].atomicNumber == 7 && g.nodes[sN].bondOrders[k] == 1 && !allSSSRNodes.count(nei)) {
                        isHydrazide = true;
                        break;
                    }
                }
                if (isHydrazide) break;
            }
            if (isHydrazide) {
                carbonGroup[i] = GroupType::HYDRAZIDE;
            } else {
                carbonGroup[i] = GroupType::AMIDE;
            }
        } else if (!tripleN.empty()) {
            if (isChalcogenocyanateCarbon(g, static_cast<int>(i))) continue;
            int singleC = 0;
            for (int nei : node.neighbors) {
                if (g.nodes[nei].atomicNumber == 6) singleC++;
            }
            if (singleC == 0 && node.totalH == 0) {
                { st.earlyResult = IupacResult{false, "", "Cyanic acid halide derivatives (rootless nitrile carbons) are not supported in this phase."}; return false; }
            }
            carbonGroup[i] = GroupType::NITRILE;
        } else if (!doubleO.empty()) {
            if (isAcylCyanide(static_cast<int>(i), g)) {
                { st.earlyResult = IupacResult{false, "", "Acyl cyanide is not supported in this phase."}; return false; }
            }
            if (node.totalH >= 1 || node.neighbors.size() <= 2) {
                carbonGroup[i] = GroupType::ALDEHYDE;
            } else {
                carbonGroup[i] = GroupType::KETONE;
            }
        } else if (!doubleS.empty()) {
            int singleC = 0;
            for (int nei : node.neighbors) {
                if (g.nodes[nei].atomicNumber == 6) singleC++;
            }

            // Mirror the AMIDE branch just above (!doubleO.empty() && !singleN.empty()):
            // any single-bonded N makes this a thioamide carbon, substituted or not --
            // requiring an UNSUBSTITUTED N here (as this used to) silently misclassified
            // an N-alkyl/N-aryl thioamide carbon as THIONE instead (confirmed live bug:
            // a saturated-ring-attached N-methyl thioamide, a ring-attached N-methyl thioamide, silently dropped the
            // whole C(=S)NC fragment and named the molecule bare "cyclohexane" -- THIONE
            // isn't an exocyclic-to-ring suffix type, so its principal carbon's own
            // substituent, excluded from the ring's normal substituent scan, was never
            // named at all). Letting substituted thioamide carbons through to
            // GroupType::THIOAMIDE routes them into the SAME existing, already-correct
            // checkPrincipalHeteroatomsUnsubstituted guard the AMIDE branch already
            // relies on, which cleanly rejects an N-substituted thioamide with an honest
            // message instead of silently losing the substituent.
            if (allSSSRNodes.count(static_cast<int>(i)) && halogens.empty() && pseudohalides.empty()) {
                carbonGroup[i] = GroupType::THIONE;
            } else if (!singleN.empty() && singleC >= 1) {
                carbonGroup[i] = GroupType::THIOAMIDE;
            } else {
                if (singleC == 0 && node.totalH == 0) {
                    { st.earlyResult = IupacResult{false, "", "Carbonothioyl/thiocarbamoyl halide derivatives (rootless thiocarbonyl carbons) are not supported in this phase."}; return false; }
                }
                if (node.totalH >= 1 || node.neighbors.size() <= 2) {
                    carbonGroup[i] = GroupType::THIAL;
                } else {
                    carbonGroup[i] = GroupType::THIONE;
                }
            }
        } else if (!doubleN.empty()) {
            int singleC = 0;
            for (int nei : node.neighbors) {
                if (g.nodes[nei].atomicNumber == 6) singleC++;
            }
            auto hasOtherFuncSection5 = [&]() {
                return iupacHasOtherFunctionalOutsideImpl(RootlessOutsideQuery{static_cast<int>(i), g, allSSSRRings, allSSSRNodes, true, true}, heteroMaps);
            };
            if (singleC == 0 && node.totalH == 0) {
                if (halogens.empty() && pseudohalides.empty() && hasOtherFuncSection5()) {
                    continue;
                }
                { st.earlyResult = IupacResult{false, "", "Carbonimidic/carbamimidic acid halide derivatives (rootless imine carbons) are not supported in this phase."}; return false; }
            }
            int nNode = doubleN[0];
            bool doubleN_unsub = doubleN.size() == 1 && (g.nodes[nNode].totalH >= 1 || g.nodes[nNode].neighbors.size() == 1);
            if (doubleN_unsub && singleN.empty()) {
                carbonImine[i] = nNode;
                carbonGroup[i] = GroupType::IMINE;
            } else if (doubleN_unsub && singleN.size() == 1 &&
                       (g.nodes[singleN[0]].totalH >= 2 || g.nodes[singleN[0]].neighbors.size() == 1)) {
                carbonGroup[i] = GroupType::AMIDINE;
            } else if (hasOtherFuncSection5()) {
                continue;
            } else {
                { st.earlyResult = IupacResult{false, "", "N-substituted imines, oximes, hydrazones, and amidines are not supported in this phase; only the unsubstituted C=NH imine and unsubstituted -C(=NH)NH2 amidine are supported."}; return false; }
            }

        } else if (carbonPhosphonicAcid.count(i)) {
            carbonGroup[i] = GroupType::PHOSPHONIC_ACID;
        } else if (carbonSulfonicAcid.count(i)) {
            carbonGroup[i] = GroupType::SULFONIC_ACID;
        } else if (carbonSulfinicAcid.count(i)) {
            carbonGroup[i] = GroupType::SULFINIC_ACID;
        } else if (carbonPhosphinicAcid.count(i)) {
            carbonGroup[i] = GroupType::PHOSPHINIC_ACID;
        } else if (carbonArsonicAcid.count(i)) {
            carbonGroup[i] = GroupType::ARSONIC_ACID;
        } else if (carbonArsinicAcid.count(i)) {
            carbonGroup[i] = GroupType::ARSINIC_ACID;
        } else if (carbonStibonicAcid.count(i)) {
            carbonGroup[i] = GroupType::STIBONIC_ACID;
        } else if (carbonStibinicAcid.count(i)) {
            carbonGroup[i] = GroupType::STIBINIC_ACID;
        } else if (carbonBoronicAcid.count(i) && !std::any_of(singleN.begin(), singleN.end(), [&](int nNode) {
            for (size_t nk = 0; nk < g.nodes[nNode].neighbors.size(); ++nk) {
                int nNei = g.nodes[nNode].neighbors[nk];
                if (nNei != static_cast<int>(i) && g.nodes[nNode].bondOrders[nk] == 1 && g.nodes[nNei].atomicNumber == 6) {
                    for (size_t mk = 0; mk < g.nodes[nNei].neighbors.size(); ++mk) {
                        int aZ = g.nodes[g.nodes[nNei].neighbors[mk]].atomicNumber;
                        if ((aZ == 8 || aZ == 16) && g.nodes[nNei].bondOrders[mk] == 2) return true;
                    }
                }
            }
            return false;
        })) {
            carbonGroup[i] = GroupType::BORONIC_ACID;
        } else if (carbonBorinicAcid.count(i)) {
            carbonGroup[i] = GroupType::BORINIC_ACID;
        } else if (carbonSulfonylHalide.count(i)) {
            carbonGroup[i] = GroupType::SULFONYL_HALIDE;
        } else if (carbonSulfinylHalide.count(i)) {
            carbonGroup[i] = GroupType::SULFINYL_HALIDE;
        } else if (carbonPhosphonicDihalide.count(i)) {
            carbonGroup[i] = GroupType::PHOSPHONIC_DIHALIDE;
        } else if (carbonArsonicDihalide.count(i)) {
            carbonGroup[i] = GroupType::ARSONIC_DIHALIDE;
        } else if (carbonSulfonamide.count(i)) {
            carbonGroup[i] = GroupType::SULFONAMIDE;
        } else if (carbonSulfinamide.count(i)) {
            carbonGroup[i] = GroupType::SULFINAMIDE;
        } else if (!singleO.empty()) {
            bool foundGroup = false;
            for (int sO : singleO) {
                if (g.nodes[sO].totalH >= 1 || g.nodes[sO].neighbors.size() == 1) {
                    carbonGroup[i] = GroupType::ALCOHOL; foundGroup = true; break;
                }
            }
            if (!foundGroup) {
                for (int sO : singleO) {
                    if (g.nodes[sO].neighbors.size() == 2) {
                        for (int oNei : g.nodes[sO].neighbors) {
                            if (oNei != static_cast<int>(i) && g.nodes[oNei].atomicNumber == 8) {
                                // Check if this is a dialkyl peroxide (R-O-O-R')
                                bool isFarOHydroperoxide = (g.nodes[oNei].totalH >= 1 || g.nodes[oNei].neighbors.size() == 1);
                                bool isFarODialkyl = false;
                                for (int farNei : g.nodes[oNei].neighbors) {
                                    if (farNei != sO && g.nodes[farNei].atomicNumber == 6) {
                                        isFarODialkyl = true;
                                        break;
                                    }
                                }
                                if (isFarOHydroperoxide) {
                                    carbonHydroperoxide[i] = sO; // carbonNode -> near-oxygen node
                                    carbonGroup[i] = GroupType::HYDROPEROXIDE;
                                    foundGroup = true;
                                    break;
                                } else if (isFarODialkyl) {
                                    { st.earlyResult = IupacResult{false, "", "Dialkyl peroxides are not supported in this phase."}; return false; }
                                }
                            }
                        }
                    }
                    if (foundGroup) break;
                }
            }
        } else if (!singleN.empty()) {
            bool hasNonRingN = false;
            for (int nNode : singleN) {
                if (allSSSRNodes.count(nNode) == 0) {
                    bool hasAcylNeighbor = false;
                    for (size_t nk = 0; nk < g.nodes[nNode].neighbors.size(); ++nk) {
                        int nNei = g.nodes[nNode].neighbors[nk];
                        if (nNei == static_cast<int>(i) || g.nodes[nNode].bondOrders[nk] != 1) continue;
                        if (g.nodes[nNei].atomicNumber == 15) {
                            for (size_t mk = 0; mk < g.nodes[nNei].neighbors.size(); ++mk) {
                                int aZ = g.nodes[g.nodes[nNei].neighbors[mk]].atomicNumber;
                                if ((aZ == 8 || aZ == 16) && g.nodes[nNei].bondOrders[mk] == 2) {
                                    hasAcylNeighbor = true;
                                    break;
                                }
                            }
                        }
                        if (hasAcylNeighbor) break;
                    }
                    if (!hasAcylNeighbor &&
                        !isAzoNitrogen(nNode, static_cast<int>(i), g) &&
                        !isTriazenylNitrogen(nNode, static_cast<int>(i), g)) hasNonRingN = true;
                }
                auto azoName = tryNameAzoCompound(static_cast<int>(i), nNode, g, allSSSRRings, mol);
                if (azoName.has_value()) {
                    if (!azoName->isEmpty()) { st.earlyResult = IupacResult{true, *azoName, ""}; return false; }
                    else { st.earlyResult = IupacResult{false, "", "Could not generate names for both sides of the azo group, or a competing principal group elsewhere in the molecule is not supported alongside azo naming."}; return false; }
                }
                auto nitrosoName = tryNameNitrosamine(static_cast<int>(i), nNode, g, allSSSRRings, mol);
                if (nitrosoName.has_value()) {
                    if (!nitrosoName->isEmpty()) { st.earlyResult = IupacResult{true, *nitrosoName, ""}; return false; }
                    else { st.earlyResult = IupacResult{false, "", "Could not generate names for all sides of the nitrosamine, or a competing principal group elsewhere in the molecule is not supported alongside nitrosamine naming."}; return false; }
                }
            }
            if (hasNonRingN) carbonGroup[i] = GroupType::AMINE;
        } else if (carbonThiol.count(i)) {
            carbonGroup[i] = GroupType::THIOL;
        } else if (carbonSelenol.count(i)) {
            carbonGroup[i] = GroupType::SELENOL;
        } else if (carbonTellurol.count(i)) {
            carbonGroup[i] = GroupType::TELLUROL;
        } else if (carbonHydroperoxide.count(i)) {
            carbonGroup[i] = GroupType::HYDROPEROXIDE;
        } else if (carbonPhosphine.count(i)) {
            carbonGroup[i] = GroupType::PHOSPHINE;
        }
    }
    if (!rootlessCarbResults.empty()) {
        auto bestCarbIt = std::min_element(rootlessCarbResults.begin(), rootlessCarbResults.end(),
            [](const IupacResult &a, const IupacResult &b) {
                auto ka = std::make_pair(alphabetizationKey(a.name).toLower(), a.name);
                auto kb = std::make_pair(alphabetizationKey(b.name).toLower(), b.name);
                return ka < kb;
            });
        { st.earlyResult = *bestCarbIt; return false; }
    }
    if (hasRootlessCarbError) {
        { st.earlyResult = st.firstRootlessCarbError; return false; }
    }

    acylHalideZ = -1;
    esterCarbons.clear();
    for (auto it = carbonGroup.begin(); it != carbonGroup.end(); ++it) {
        if (it->second == GroupType::ACYL_HALIDE) {
            int z = acylHalideHalogen[it->first];
            if (acylHalideZ == -1) acylHalideZ = z;
            else if (acylHalideZ != z) {
                { st.earlyResult = IupacResult{false, "", "Multiple acyl halide groups with different halogens are not supported in this phase."}; return false; }
            }
        } else if (it->second == GroupType::ESTER) {
            esterCarbons.push_back(it->first);
        }
    }

    return true;
}

} // namespace iupac_core
