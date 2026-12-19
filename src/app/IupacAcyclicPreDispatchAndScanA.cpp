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

bool iupacAcyclicPreDispatchAndInit(const FusedRuntimeEnv &env, AcyclicDispatchInput &in, AcyclicWorkState &st) {
    const int mol = env.mol;
    const Graph &g = env.g;
    const auto &allSSSRNodes = env.allSSSRNodes;
    const auto &allSSSRRings = env.allSSSRRings;
    const int ringCount = in.ringCount;
    auto &deferredSection5Error = in.deferredSection5Error;
    const auto &ringSubstituentInfos = in.ringSubstituentInfos;
    auto &multiRingHeteroLinkedChainParent = in.multiRingHeteroLinkedChainParent;
    auto &carbonNitro = st.carbonNitro;
    auto &carbonNitroso = st.carbonNitroso;
    auto &carbonIsocyanate = st.carbonIsocyanate;
    auto &isocyanateCarbons = st.isocyanateCarbons;
    auto &carbonGroup = st.carbonGroup;
    const auto &fgcSubScan = *env.fgcSubScan;
    const HeteroAcidMapsRef heteroMaps{
        env.fg.carbonSulfonicAcid, env.fg.carbonSulfonamide, env.fg.carbonSulfonylHalide, env.fg.carbonSulfinylHalide,
        env.fg.carbonSulfinicAcid, env.fg.carbonSulfinamide, env.fg.carbonPhosphonicAcid, env.fg.carbonPhosphinicAcid,
        env.fg.carbonPhosphonicDihalide, env.fg.carbonArsonicAcid, env.fg.carbonArsinicAcid, env.fg.carbonArsonicDihalide,
        env.fg.carbonStibonicAcid, env.fg.carbonStibinicAcid};
    multiRingHeteroLinkedChainParent = false;
    if (deferredSection5Error.isEmpty() && ringCount >= 2 && ringSubstituentInfos.empty() &&
        selectSeniorParent(g, allSSSRNodes, allSSSRRings, fgcSubScan).kind == SeniorParentKind::CHAIN_PARENT) {
        GroupType winChain = fgcSubScan.winningChainGroup;
        bool hasDirectRingCarbonBond = false;
        std::set<int> visitedAcyc;
        std::vector<int> qAcyc;
        for (const auto &pr : fgcSubScan.carbonGroup) {
            if (pr.second == winChain && !allSSSRNodes.count(pr.first)) {
                if (visitedAcyc.insert(pr.first).second) qAcyc.push_back(pr.first);
            }
        }
        for (size_t qi = 0; qi < qAcyc.size() && !hasDirectRingCarbonBond; ++qi) {
            int u = qAcyc[qi];
            for (int v : g.nodes[u].neighbors) {
                if (allSSSRNodes.count(v)) {
                    hasDirectRingCarbonBond = true;
                    break;
                }
                if (g.nodes[v].atomicNumber == 6 && !allSSSRNodes.count(v) && visitedAcyc.insert(v).second) {
                    qAcyc.push_back(v);
                }
            }
        }
        if (!qAcyc.empty() && !hasDirectRingCarbonBond) {
            multiRingHeteroLinkedChainParent = true;
        }
    }
    // Handle non-cyclic organic carbonate esters when no ring group is as senior as ESTER
    // (e.g. TENOFOVIR DISOPROXIL where acyclic carbonate outranks purine-6-amine).
    if (deferredSection5Error.isEmpty() && ringCount >= 2 && ringSubstituentInfos.empty() && !multiRingHeteroLinkedChainParent &&
        (fgcSubScan.winningRingGroup == GroupType::NONE ||
         groupSeniorityRank(fgcSubScan.winningRingGroup) > groupSeniorityRank(GroupType::ESTER))) {
        std::vector<IupacResult> multiRingCarbResults;
        for (size_t ci = 0; ci < g.nodes.size(); ++ci) {
            int cNode = static_cast<int>(ci);
            if (g.nodes[ci].atomicNumber != 6 || allSSSRNodes.count(cNode)) continue;
            std::vector<int> cDblO, cSglO, cSglN;
            bool okCarbCand = (g.nodes[ci].totalH == 0);
            for (size_t j = 0; j < g.nodes[ci].neighbors.size() && okCarbCand; ++j) {
                int nei = g.nodes[ci].neighbors[j];
                int bo = g.nodes[ci].bondOrders[j];
                int nz = g.nodes[nei].atomicNumber;
                if (nz == 8 && bo == 2) cDblO.push_back(nei);
                else if (nz == 8 && bo == 1) cSglO.push_back(nei);
                else okCarbCand = false;
            }
            if (!okCarbCand || cDblO.size() != 1 || cSglO.size() != 2) continue;
            bool hasSen = hasMoreSeniorNonRootlessOutside(cNode, g, allSSSRNodes, heteroMaps);
            if (hasSen) continue;
            IupacResult carbRes;
            RootlessOutcome ro = iupacClassifyRootlessImpl(RootlessClassifyQuery{cNode, g, mol, allSSSRRings, allSSSRNodes, cDblO, cSglO, cSglN, false, false}, carbRes);
            if (ro == RootlessOutcome::EarlyResult && carbRes.success) {
                multiRingCarbResults.push_back(carbRes);
            }
        }
        if (!multiRingCarbResults.empty()) {
            auto bestC = std::min_element(multiRingCarbResults.begin(), multiRingCarbResults.end(),
                [](const IupacResult &a, const IupacResult &b) {
                    auto ka = std::make_pair(alphabetizationKey(a.name).toLower(), a.name);
                    auto kb = std::make_pair(alphabetizationKey(b.name).toLower(), b.name);
                    return ka < kb;
                });
            { st.earlyResult = *bestC; return false; }
        }
    }
    if (!deferredSection5Error.isEmpty() || !(ringCount == 0 || !ringSubstituentInfos.empty() || multiRingHeteroLinkedChainParent)) {
        st.fallThroughToMonocyclic = true;
        return false;
    }


        for (size_t i = 0; i < g.nodes.size(); ++i) {
            const GraphNode &node = g.nodes[i];
            if (node.atomicNumber == 7) {
                int sglC = -1, dblC_iso = -1, dblO = -1;
                std::vector<int> oxygens;
                for (size_t j = 0; j < node.neighbors.size(); ++j) {
                    int nei = node.neighbors[j];
                    int order = node.bondOrders[j];
                    int nZ = g.nodes[nei].atomicNumber;
                    if (nZ == 6 && order == 1) sglC = nei;
                    else if (nZ == 6 && order == 2) dblC_iso = nei;
                    else if (nZ == 8) {
                        oxygens.push_back(nei);
                        if (order == 2) dblO = nei;
                    }
                }

                if (sglC != -1 && oxygens.size() == 2 && node.totalH == 0) {
                    carbonNitro[sglC].push_back(static_cast<int>(i));
                } else if (sglC != -1 && dblO != -1 && node.totalH == 0 && node.neighbors.size() == 2) {
                    carbonNitroso[sglC].push_back(static_cast<int>(i));
                } else if (sglC != -1 && dblC_iso != -1 && node.totalH == 0 && node.neighbors.size() == 2) {
                    bool isoOk = false;
                    const GraphNode &isoNode = g.nodes[dblC_iso];
                    if (isoNode.neighbors.size() == 2) {
                        for (size_t k = 0; k < isoNode.neighbors.size(); ++k) {
                            int isoNei = isoNode.neighbors[k];
                            int isoOrder = isoNode.bondOrders[k];
                            if ((g.nodes[isoNei].atomicNumber == 8 || g.nodes[isoNei].atomicNumber == 16) && isoOrder == 2 && g.nodes[isoNei].neighbors.size() == 1) {
                                isoOk = true;
                            }
                        }
                    }
                    if (isoOk) {
                        carbonIsocyanate[sglC].push_back(static_cast<int>(i));
                        isocyanateCarbons.insert(dblC_iso);
                    }
                }
            }
        }

    return true;
}

bool iupacAcyclicScanCarbonStepA(const FusedRuntimeEnv &env, AcyclicCarbonStep &cs, AcyclicWorkState &st) {
    const int mol = env.mol;
    const Graph &g = env.g;
    const auto &allSSSRNodes = env.allSSSRNodes;
    const auto &allSSSRRings = env.allSSSRRings;
    const auto &carbonAzide = env.fg.carbonAzide;
    auto &carbonNitro = st.carbonNitro;
    auto &carbonNitroso = st.carbonNitroso;
    auto &isocyanateCarbons = st.isocyanateCarbons;
    const HeteroAcidMapsRef heteroMaps{
        env.fg.carbonSulfonicAcid, env.fg.carbonSulfonamide, env.fg.carbonSulfonylHalide, env.fg.carbonSulfinylHalide,
        env.fg.carbonSulfinicAcid, env.fg.carbonSulfinamide, env.fg.carbonPhosphonicAcid, env.fg.carbonPhosphinicAcid,
        env.fg.carbonPhosphonicDihalide, env.fg.carbonArsonicAcid, env.fg.carbonArsinicAcid, env.fg.carbonArsonicDihalide,
        env.fg.carbonStibonicAcid, env.fg.carbonStibinicAcid};
    const size_t i = cs.i;
    const GraphNode &node = g.nodes[i];
    (void)node;
    auto &doubleO = cs.doubleO; auto &singleO = cs.singleO; auto &singleN = cs.singleN;
    auto &tripleN = cs.tripleN; auto &halogens = cs.halogens; auto &doubleS = cs.doubleS;
    auto &doubleN = cs.doubleN; auto &pseudohalides = cs.pseudohalides;
    (void)doubleO; (void)singleO; (void)singleN; (void)tripleN;
    (void)halogens; (void)doubleS; (void)doubleN; (void)pseudohalides;
    if (isocyanateCarbons.count(static_cast<int>(i))) return true;
    
    
    for (size_t j = 0; j < node.neighbors.size(); ++j) {
        int nei = node.neighbors[j];
        int order = node.bondOrders[j];
        int nZ = g.nodes[nei].atomicNumber;

        if (nZ == 8 && order == 2) doubleO.push_back(nei);
      else if (nZ == 16 && order == 2) doubleS.push_back(nei);
      else if (nZ == 7 && order == 2) {
          bool isEndoRingCN = false;
          for (const auto &r : allSSSRRings) {
              if (r.count(static_cast<int>(i)) && r.count(nei)) { isEndoRingCN = true; break; }
          }
          if (!isEndoRingCN) doubleN.push_back(nei);
      }
        else if (nZ == 8 && order == 1) {
            if (isChalcogenocyanateChalcogen(g, nei, static_cast<int>(i))) {
                pseudohalides.push_back(nei);
            } else if (!(allSSSRNodes.count(static_cast<int>(i)) && allSSSRNodes.count(nei))) {
                singleO.push_back(nei);
            }
        }
        else if (nZ == 7 && order == 1) {
            bool isNitroIsoOrAzide = false;
            if (carbonNitro.count(i) && std::find(carbonNitro[i].begin(), carbonNitro[i].end(), nei) != carbonNitro[i].end()) isNitroIsoOrAzide = true;
            if (carbonNitroso.count(i) && std::find(carbonNitroso[i].begin(), carbonNitroso[i].end(), nei) != carbonNitroso[i].end()) isNitroIsoOrAzide = true;
            if (carbonAzide.count(static_cast<int>(i)) && std::find(carbonAzide.at(static_cast<int>(i)).begin(), carbonAzide.at(static_cast<int>(i)).end(), nei) != carbonAzide.at(static_cast<int>(i)).end()) {
                isNitroIsoOrAzide = true;
                pseudohalides.push_back(nei);
            }
            // Check for isocyanate/isothiocyanate (including isothiocyanate N=C=S)
            if (isIsocyanateNitrogen(nei, static_cast<int>(i), g)) {
                isNitroIsoOrAzide = true;
                pseudohalides.push_back(nei);
            }
            bool isRingCNBond = allSSSRNodes.count(static_cast<int>(i)) && allSSSRNodes.count(nei);
            if (!isNitroIsoOrAzide && !isRingCNBond) singleN.push_back(nei);
        }
        else if (nZ == 7 && order == 3) tripleN.push_back(nei);
        else if ((nZ == 9 || nZ == 17 || nZ == 35 || nZ == 53) && order == 1) halogens.push_back(nei);
    }

    if (!doubleO.empty()) {
        for (int sO : singleO) {
            int cCount = 0;
            bool isAnhydride = false;
            int alkylRootNode = -1;
            for (size_t k = 0; k < g.nodes[sO].neighbors.size(); ++k) {
                int oNei = g.nodes[sO].neighbors[k];
                if (g.nodes[oNei].atomicNumber == 6) {
                    cCount++;
                    if (oNei != static_cast<int>(i)) {
                        alkylRootNode = oNei;
                        for (size_t l = 0; l < g.nodes[oNei].neighbors.size(); ++l) {
                            int oNeiNei = g.nodes[oNei].neighbors[l];
                            if (g.nodes[oNeiNei].atomicNumber == 8 && g.nodes[oNei].bondOrders[l] == 2) {
                                isAnhydride = true;
                            }
                        }
                    }
                }
            }
            if (isAnhydride) {
                auto getPlainChainLength = [&](int startC, int bridgeO) -> int {
                    int count = 0;
                    int curr = startC;
                    int prev = bridgeO;

                    while (true) {
                        count++;
                        const GraphNode &node = g.nodes[curr];
                        if (node.atomicNumber != 6) return -1;

                        if (curr == startC) {
                            int doubleOCount = 0;
                            int nextC = -1;
                            int nextCCount = 0;

                            for (size_t j = 0; j < node.neighbors.size(); ++j) {
                                int nei = node.neighbors[j];
                                int order = node.bondOrders[j];
                                int nZ = g.nodes[nei].atomicNumber;

                                if (nei == bridgeO) {
                                    if (nZ != 8 || order != 1) return -1;
                                    continue;
                                }
                                if (nZ == 8 && order == 2) {
                                    doubleOCount++;
                                } else if (nZ == 6 && order == 1) {
                                    nextC = nei;
                                    nextCCount++;
                                } else {
                                    return -1;
                                }
                            }

                            if (doubleOCount != 1) return -1;
                            if (nextCCount > 1) return -1;

                            if (nextCCount == 0) {
                                return count;
                            }
                            prev = curr;
                            curr = nextC;
                        } else {
                            int nextC = -1;
                            int nextCCount = 0;

                            for (size_t j = 0; j < node.neighbors.size(); ++j) {
                                int nei = node.neighbors[j];
                                int order = node.bondOrders[j];
                                int nZ = g.nodes[nei].atomicNumber;

                                if (nei == prev) {
                                    if (order != 1) return -1;
                                    continue;
                                }

                                if (nZ == 6 && order == 1) {
                                    nextC = nei;
                                    nextCCount++;
                                } else {
                                    return -1;
                                }
                            }

                            if (nextCCount > 1) return -1;

                            if (nextCCount == 0) {
                                return count;
                            }
                            prev = curr;
                            curr = nextC;
                        }
                    }
                };

                int c1 = static_cast<int>(i);
                int c2 = alkylRootNode;
                int len1 = getPlainChainLength(c1, sO);
                int len2 = getPlainChainLength(c2, sO);

                if (len1 != -1 && len2 != -1 && len1 == len2) {
                    QString rootStr = chainRoot(len1);
                    if (rootStr.isEmpty()) {
                        { st.earlyResult = IupacResult{false, "", "Acid anhydrides with chain length > 100 are not supported."}; return false; }
                    }
                    QString infix = "an";
                    QString stem = rootStr + infix;
                    QString sfx = "oic anhydride";

                    QChar checkC;
                    for (QChar ch : sfx) {
                        if (ch.isLetter()) { checkC = ch; break; }
                    }
                    if (!isVowel(checkC)) {
                        stem += "e";
                    }
                    QString name = stem + sfx;
                    { st.earlyResult = IupacResult{true, name, ""}; return false; }
                }

                // General path for mixed, substituted, or branched acid anhydrides
                std::set<int> exclude1;
                std::vector<int> q1 = {sO};
                exclude1.insert(sO);
                while (!q1.empty()) {
                    int u = q1.back();
                    q1.pop_back();
                    for (int nei : g.nodes[u].neighbors) {
                        if (nei != c1 && !exclude1.count(nei)) {
                            exclude1.insert(nei);
                            q1.push_back(nei);
                        }
                    }
                }

                std::set<int> exclude2;
                std::vector<int> q2 = {sO};
                exclude2.insert(sO);
                while (!q2.empty()) {
                    int u = q2.back();
                    q2.pop_back();
                    for (int nei : g.nodes[u].neighbors) {
                        if (nei != c2 && !exclude2.count(nei)) {
                            exclude2.insert(nei);
                            q2.push_back(nei);
                        }
                    }
                }

                QString name1 = nameAcidChainFrom(g, c1, exclude1, {}, mol);
                QString name2 = nameAcidChainFrom(g, c2, exclude2, {}, mol);

                if (name1.isEmpty() || name2.isEmpty()) {
                    { st.earlyResult = IupacResult{false, "", "Acid anhydride could not be named."}; return false; }
                }
                if (!name1.endsWith(" acid") || !name2.endsWith(" acid")) {
                    { st.earlyResult = IupacResult{false, "", "Acid anhydride could not be named."}; return false; }
                }

                QString acyl1 = name1.left(name1.length() - 5);
                QString acyl2 = name2.left(name2.length() - 5);

                QString finalName;
                if (acyl1 == acyl2) {
                    finalName = acyl1 + " anhydride";
                } else {
                    if (acyl1.toLower() < acyl2.toLower()) {
                        finalName = acyl1 + " " + acyl2 + " anhydride";
                    } else {
                        finalName = acyl2 + " " + acyl1 + " anhydride";
                    }
                }
                { st.earlyResult = IupacResult{true, finalName, ""}; return false; }
            }
            if (cCount == 2 && alkylRootNode != -1) {
                if (!halogens.empty()) {
                    { st.earlyResult = IupacResult{false, "", "Esters with a coexisting halogen on the acyl carbon (chloroformate-type structures) are not supported in this phase."}; return false; }
                }
                int singleC = 0;
                for (int nei : node.neighbors) {
                    if (g.nodes[nei].atomicNumber == 6) singleC++;
                }
                if (singleC == 0 && node.totalH == 0) {
                    IupacResult rootRes;
                    bool hasSen = hasMoreSeniorNonRootlessOutside(static_cast<int>(i), g, allSSSRNodes, heteroMaps);
                    bool hasOtherNoRing = iupacHasOtherFunctionalOutsideImpl(RootlessOutsideQuery{static_cast<int>(i), g, allSSSRRings, allSSSRNodes, false, true}, heteroMaps);
                    RootlessOutcome ro = iupacClassifyRootlessImpl(RootlessClassifyQuery{static_cast<int>(i), g, mol, allSSSRRings, allSSSRNodes, doubleO, singleO, singleN, hasSen, hasOtherNoRing}, rootRes);
                    if (ro == RootlessOutcome::EarlyResult) {
                        if (rootRes.success) {
                            st.rootlessCarbResults.push_back(rootRes);
                        } else if (!st.hasRootlessCarbError) {
                            st.firstRootlessCarbError = rootRes;
                            st.hasRootlessCarbError = true;
                        }
                        return true;
                    }
                    if (ro == RootlessOutcome::SubordinateSkip) continue;
                }
                st.carbonGroup[i] = GroupType::ESTER;
                st.esterAlkylRoot[i] = alkylRootNode;
                st.esterOxygen[i] = sO;
            }
        }
    }
    return false;
}

} // namespace iupac_core
