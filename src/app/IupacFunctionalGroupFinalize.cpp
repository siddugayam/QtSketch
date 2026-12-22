#include "IupacCoreInternal.h"
#include "IupacSpecialtyFunctionalNamer.h"
#include <algorithm>
#include <set>
#include <map>

namespace iupac_core {

FunctionalGroupClassification iupacClassifyFunctionalGroupsImpl(const ClassifyFGQuery &q) {
    const Graph &g = q.g;
    int mol = q.mol;
    const std::set<int> &ringNodeSet = q.ringNodeSet;
    const std::vector<std::set<int>> &allSSSRRings = q.allSSSRRings;
    const ClassifyFGMapsRef &m = q.maps;
    const HeteroAcidMapsRef hm{
        m.carbonSulfonicAcid, m.carbonSulfonamide, m.carbonSulfonylHalide, m.carbonSulfinylHalide,
        m.carbonSulfinicAcid, m.carbonSulfinamide, m.carbonPhosphonicAcid, m.carbonPhosphinicAcid,
        m.carbonPhosphonicDihalide, m.carbonArsonicAcid, m.carbonArsinicAcid, m.carbonArsonicDihalide,
        m.carbonStibonicAcid, m.carbonStibinicAcid};
    const std::map<int, std::vector<int>> &carbonAzide = m.carbonAzide;
    const std::map<int, int> &carbonSulfonicAcid = m.carbonSulfonicAcid;
    const std::map<int, int> &carbonSulfonamide = m.carbonSulfonamide;
    const std::map<int, int> &carbonSulfonylHalide = m.carbonSulfonylHalide;
    const std::map<int, int> &carbonSulfinylHalide = m.carbonSulfinylHalide;
    const std::map<int, int> &carbonSulfinicAcid = m.carbonSulfinicAcid;
    const std::map<int, int> &carbonSulfinamide = m.carbonSulfinamide;
    const std::map<int, int> &carbonThiol = m.carbonThiol;
    const std::map<int, int> &carbonSelenol = m.carbonSelenol;
    const std::map<int, int> &carbonTellurol = m.carbonTellurol;
    const std::map<int, int> &carbonBoronicAcid = m.carbonBoronicAcid;
    const std::map<int, int> &carbonBorinicAcid = m.carbonBorinicAcid;
    const std::map<int, int> &carbonPhosphonicAcid = m.carbonPhosphonicAcid;
    const std::map<int, int> &carbonPhosphinicAcid = m.carbonPhosphinicAcid;
    const std::map<int, int> &carbonPhosphonicDihalide = m.carbonPhosphonicDihalide;
    const std::map<int, int> &carbonArsonicAcid = m.carbonArsonicAcid;
    const std::map<int, int> &carbonArsinicAcid = m.carbonArsinicAcid;
    const std::map<int, int> &carbonArsonicDihalide = m.carbonArsonicDihalide;
    const std::map<int, int> &carbonStibonicAcid = m.carbonStibonicAcid;
    const std::map<int, int> &carbonStibinicAcid = m.carbonStibinicAcid;
    const std::map<int, int> &carbonPhosphine = m.carbonPhosphine;

    FunctionalGroupClassification result;

    // Pattern matching functional groups across whole molecule
    std::map<int, GroupType> &carbonGroup = result.carbonGroup;
    std::map<int, int> &acylHalideHalogen = result.acylHalideHalogen;
    std::map<int, int> &esterAlkylRoot = result.esterAlkylRoot;
    std::map<int, int> &esterOxygen = result.esterOxygen;
    std::set<int> &etherOxygens = result.etherOxygens;
    std::map<int, int> &carbonHydroperoxide = result.carbonHydroperoxide;
    std::map<int, int> &carbonImine = result.carbonImine;
    bool hasDeferredOximeEarlyExit = false;

    std::set<int> allSSSRNodesScan;
    for (const auto &r : allSSSRRings) allSSSRNodesScan.insert(r.begin(), r.end());

    for (size_t i = 0; i < g.nodes.size(); ++i) {
        const GraphNode &node = g.nodes[i];
        if (node.atomicNumber == 6) {
            if (node.neighbors.size() == 2) {
                bool hcDoubleN = false, hcDoubleOorS = false;
                for (size_t j = 0; j < node.neighbors.size(); ++j) {
                    int nn = node.neighbors[j];
                    int nnZ = g.nodes[nn].atomicNumber;
                    if (nnZ == 7 && node.bondOrders[j] == 2) hcDoubleN = true;
                    if ((nnZ == 8 || nnZ == 16) && node.bondOrders[j] == 2 && g.nodes[nn].neighbors.size() == 1) hcDoubleOorS = true;
                }
                if (hcDoubleN && hcDoubleOorS) continue; // heterocumulene carbon of an isocyanate/isothiocyanate substituent, not a principal-group carbon itself
            }
            std::vector<int> doubleO, singleO, singleN, tripleN, halogens, doubleS, doubleN;
            std::vector<int> pseudohalides; // azide/isocyanate/isothiocyanate nitrogen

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
                    bool isRingBond = (ringNodeSet.count(static_cast<int>(i)) && ringNodeSet.count(nei)) ||
                                      (allSSSRNodesScan.count(static_cast<int>(i)) && allSSSRNodesScan.count(nei));
                    if (isChalcogenocyanateChalcogen(g, nei, static_cast<int>(i))) {
                        pseudohalides.push_back(nei);
                    } else if (!isRingBond) {
                        singleO.push_back(nei);
                    }
                }
                else if (nZ == 7 && order == 1) {
                    bool isNitroIsoOrAzide = false;
                    if (carbonAzide.count(i) && std::find(carbonAzide.at(i).begin(), carbonAzide.at(i).end(), nei) != carbonAzide.at(i).end()) {
                        isNitroIsoOrAzide = true;
                        pseudohalides.push_back(nei);
                    }
                    // Check for isocyanate/isothiocyanate (including isothiocyanate N=C=S)
                    if (isIsocyanateNitrogen(nei, static_cast<int>(i), g)) {
                        isNitroIsoOrAzide = true;
                        pseudohalides.push_back(nei);
                    }
                    if (isNitroNitrogen(nei, static_cast<int>(i), g)) isNitroIsoOrAzide = true;
                    if (isNitrosoNitrogen(nei, static_cast<int>(i), g)) isNitroIsoOrAzide = true;
                    // Phase 70: a ring-internal N-C bond (both atoms in ringNodeSet) is
                    // the ring itself, not an exocyclic amine substituent -- previously
                    // unreachable because every saturated-heterocycle-as-parent case was
                    // rejected before this scan could ever see one; LARGE_HETEROCYCLE's
                    // saturated large heteromonocycles are the first to reach it.
                    bool isRingBond = ringNodeSet.count(static_cast<int>(i)) && ringNodeSet.count(nei);
                    if (!isNitroIsoOrAzide && !isRingBond) singleN.push_back(nei);
                }
                else if (nZ == 7 && order == 3) tripleN.push_back(nei);
                else if ((nZ == 9 || nZ == 17 || nZ == 35 || nZ == 53) && order == 1) halogens.push_back(nei);
            }

            if (!doubleO.empty()) {
                bool consumedDoubleO = false;
                ClassifyFGCarbonWork work{i, allSSSRNodesScan, doubleO, singleO, singleN, halogens,
                                          doubleS, doubleN, pseudohalides, hasDeferredOximeEarlyExit};
                if (iupacClassifyCarbonDoubleO(q, work, result, consumedDoubleO)) return result;
                if (consumedDoubleO) continue;
            }
            if (!tripleN.empty()) {
                if (isChalcogenocyanateCarbon(g, static_cast<int>(i))) continue;
                int singleC = 0;
                for (int nei : node.neighbors) {
                    if (g.nodes[nei].atomicNumber == 6) singleC++;
                }
                if (singleC == 0 && node.totalH == 0) {
                    { result.hasEarlyResult = true; result.earlyResult = {false, "", "Cyanic acid halide derivatives (rootless nitrile carbons) are not supported in this phase."}; return result; }
                }
                carbonGroup[i] = GroupType::NITRILE;
            } else if (!doubleO.empty()) {
                if (isAcylCyanide(static_cast<int>(i), g)) {
                    { result.hasEarlyResult = true; result.earlyResult = {false, "", "Acyl cyanide is not supported in this phase."}; return result; }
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

                  // Mirror the AMIDE branch above: any single-bonded N makes this a
                  // thioamide carbon, substituted or not -- see the sibling copy of
                  // this classification (same fix, same bug) for the full explanation.
                  if (allSSSRNodesScan.count(static_cast<int>(i)) && halogens.empty() && pseudohalides.empty()) {
                      carbonGroup[i] = GroupType::THIONE;
                  } else if (!singleN.empty() && singleC >= 1) {
                      carbonGroup[i] = GroupType::THIOAMIDE;
                  } else {
                      if (singleC == 0 && node.totalH == 0) {
                          { result.hasEarlyResult = true; result.earlyResult = {false, "", "Carbonothioyl/thiocarbamoyl halide derivatives (rootless thiocarbonyl carbons) are not supported in this phase."}; return result; }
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
                  if (singleC == 0 && node.totalH == 0) {
                      if (halogens.empty() && pseudohalides.empty() && iupacHasOtherFunctionalOutsideImpl(RootlessOutsideQuery{static_cast<int>(i), g, allSSSRRings, allSSSRNodesScan, true, true}, hm)) {
                          continue;
                      }
                      { result.hasEarlyResult = true; result.earlyResult = {false, "", "Carbonimidic/carbamimidic acid halide derivatives (rootless imine carbons) are not supported in this phase."}; return result; }
                  }
                  int nNode = doubleN[0];
                  bool doubleN_unsub = doubleN.size() == 1 && (g.nodes[nNode].totalH >= 1 || g.nodes[nNode].neighbors.size() == 1);
                  if (doubleN_unsub && singleN.empty()) {
                      carbonImine[i] = nNode;
                      carbonGroup[i] = GroupType::IMINE;
                  } else if (doubleN_unsub && singleN.size() == 1 &&
                             (g.nodes[singleN[0]].totalH >= 2 || g.nodes[singleN[0]].neighbors.size() == 1)) {
                      carbonGroup[i] = GroupType::AMIDINE;
                  } else {
                      bool isOximeOnRing = false;
                      if (singleN.empty() && doubleN.size() == 1 && ringNodeSet.count(static_cast<int>(i)) &&
                          g.nodes[nNode].neighbors.size() == 2) {
                          for (int nn : g.nodes[nNode].neighbors) {
                              if (nn != static_cast<int>(i) && g.nodes[nn].atomicNumber == 8) {
                                  isOximeOnRing = true;
                                  break;
                              }
                          }
                      }
                      if (isOximeOnRing) {
                          hasDeferredOximeEarlyExit = true;
                      } else if (iupacHasOtherFunctionalOutsideImpl(RootlessOutsideQuery{static_cast<int>(i), g, allSSSRRings, allSSSRNodesScan, true, true}, hm)) {
                          continue;
                      } else {
                          result.hasEarlyResult = true;
                          result.earlyResult = {false, "", "N-substituted imines, oximes, hydrazones, and amidines are not supported in this phase; only the unsubstituted C=NH imine and unsubstituted -C(=NH)NH2 amidine are supported."};
                          return result;
                      }
                  }
            } else if (carbonSulfonicAcid.count(i) && [&]() {
                // Keep oxo/thioxo-heterocycle-attached -N(R)-CH2-SO3H (both endocyclic ring-N
                // and exocyclic ring-C-N, e.g. 4-amino-1,2-dihydro-3H-1,2-diazol-3-one and
                // 1H-pyridin-2-one where nameRingAsSubstituent omits added-H dihydro prefixes)
                // on the heterocycle parent; oxo-carbocycles remain on SULFONIC_ACID.
                for (int h : singleN) for (int nb : g.nodes[h].neighbors) {
                    if (nb == static_cast<int>(i) || !allSSSRNodesScan.count(nb)) continue;
                    for (const auto &r : allSSSRRings) {
                        if (!r.count(nb) || !std::any_of(r.begin(), r.end(), [&](int a) { return g.nodes[a].atomicNumber != 6; })) continue;
                        for (int rn : r) for (size_t rk = 0; rk < g.nodes[rn].neighbors.size(); ++rk) {
                            const int rz = g.nodes[g.nodes[rn].neighbors[rk]].atomicNumber;
                            if (g.nodes[rn].bondOrders[rk] == 2 && (rz == 8 || rz == 16)) return false;
                        }
                    }
                }
                return true;
            }()) {
                carbonGroup[i] = GroupType::SULFONIC_ACID;
            } else if (carbonSulfinicAcid.count(i)) {
                carbonGroup[i] = GroupType::SULFINIC_ACID;
            } else if (carbonPhosphonicAcid.count(i)) {
                carbonGroup[i] = GroupType::PHOSPHONIC_ACID;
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
                                        { result.hasEarlyResult = true; result.earlyResult = {false, "", "Dialkyl peroxides are not supported in this phase."}; return result; }
                                    }
                                }
                            }
                        }
                        if (foundGroup) break;
                    }
                }
            } else if (!singleN.empty() && !carbonSulfinicAcid.count(i)) {
                bool hasNonRingN = false;
                for (int nNode : singleN) {
                    if (ringNodeSet.count(nNode) == 0) {
                        bool isRingRingJunction = false;
                        if (ringNodeSet.count(i) > 0) {
                            for (const auto &r : allSSSRRings) {
                                if (r != ringNodeSet && r.count(nNode)) {
                                    isRingRingJunction = true;
                                    break;
                                }
                            }
                        }
                        bool hasAcylNeighbor = false;
                        for (size_t nk = 0; nk < g.nodes[nNode].neighbors.size(); ++nk) {
                            int nNei = g.nodes[nNode].neighbors[nk];
                            if (nNei == static_cast<int>(i) || g.nodes[nNode].bondOrders[nk] != 1) continue;
                            if (g.nodes[nNei].atomicNumber == 6 || g.nodes[nNei].atomicNumber == 15) {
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
                        if (!isRingRingJunction && !hasAcylNeighbor &&
                            !isAzoNitrogen(nNode, static_cast<int>(i), g) &&
                            !isTriazenylNitrogen(nNode, static_cast<int>(i), g)) {
                            hasNonRingN = true;
                        }
                    }
                    auto azoName = tryNameAzoCompound(static_cast<int>(i), nNode, g, allSSSRRings, mol);
                    if (azoName.has_value()) {
                        if (!azoName->isEmpty()) { result.hasEarlyResult = true; result.earlyResult = {true, *azoName, ""}; return result; }
                        else { result.hasEarlyResult = true; result.earlyResult = {false, "", "Could not generate names for both sides of the azo group, or a competing principal group elsewhere in the molecule is not supported alongside azo naming."}; return result; }
                    }
                    auto nitrosoName = tryNameNitrosamine(static_cast<int>(i), nNode, g, allSSSRRings, mol);
                    if (nitrosoName.has_value()) {
                        if (!nitrosoName->isEmpty()) { result.hasEarlyResult = true; result.earlyResult = {true, *nitrosoName, ""}; return result; }
                        else { result.hasEarlyResult = true; result.earlyResult = {false, "", "Could not generate names for all sides of the nitrosamine, or a competing principal group elsewhere in the molecule is not supported alongside nitrosamine naming."}; return result; }
                    }
                }
                if (hasNonRingN) carbonGroup[i] = GroupType::AMINE;
            } else if (carbonSulfonicAcid.count(i)) {
                carbonGroup[i] = GroupType::SULFONIC_ACID;
            } else if (carbonSulfonamide.count(i) ) {
                carbonGroup[i] = GroupType::SULFONAMIDE;
            } else if (carbonSulfonylHalide.count(i) ) {
                carbonGroup[i] = GroupType::SULFONYL_HALIDE;
            } else if (carbonSulfinylHalide.count(i) ) {
                carbonGroup[i] = GroupType::SULFINYL_HALIDE;
            } else if (carbonSulfinamide.count(i) ) {
                carbonGroup[i] = GroupType::SULFINAMIDE;
            } else if (carbonThiol.count(i)) {
                carbonGroup[i] = GroupType::THIOL;
            } else if (carbonSelenol.count(i)) {
                carbonGroup[i] = GroupType::SELENOL;
            } else if (carbonTellurol.count(i)) {
                carbonGroup[i] = GroupType::TELLUROL;
            } else if (carbonBoronicAcid.count(i)) {
                carbonGroup[i] = GroupType::BORONIC_ACID;
            } else if (carbonBorinicAcid.count(i)) {
                carbonGroup[i] = GroupType::BORINIC_ACID;
            } else if (carbonPhosphinicAcid.count(i)) {
                carbonGroup[i] = GroupType::PHOSPHINIC_ACID;
            } else if (carbonPhosphonicDihalide.count(i)) {
                carbonGroup[i] = GroupType::PHOSPHONIC_DIHALIDE;
            } else if (carbonArsonicAcid.count(i)) {
                carbonGroup[i] = GroupType::ARSONIC_ACID;
            } else if (carbonArsinicAcid.count(i)) {
                carbonGroup[i] = GroupType::ARSINIC_ACID;
            } else if (carbonArsonicDihalide.count(i)) {
                carbonGroup[i] = GroupType::ARSONIC_DIHALIDE;
            } else if (carbonStibonicAcid.count(i)) {
                carbonGroup[i] = GroupType::STIBONIC_ACID;
            } else if (carbonStibinicAcid.count(i)) {
                carbonGroup[i] = GroupType::STIBINIC_ACID;
            } else if (carbonHydroperoxide.count(i)) {
                carbonGroup[i] = GroupType::HYDROPEROXIDE;
            } else if (carbonPhosphine.count(i)) {
                carbonGroup[i] = GroupType::PHOSPHINE;
            }
        } else if (node.atomicNumber == 8) {
            if (node.neighbors.size() == 2 && node.bondOrders[0] == 1 && node.bondOrders[1] == 1) {
                int n1 = node.neighbors[0];
                int n2 = node.neighbors[1];
                if (g.nodes[n1].atomicNumber == 6 && g.nodes[n2].atomicNumber == 6 &&
                    !isChalcogenocyanateChalcogen(g, static_cast<int>(i), -1)) {
                    etherOxygens.insert(node.id);
                }
            }
        }
    }

    auto groupRank = [](GroupType gt) -> int {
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
    };

    if (hasDeferredOximeEarlyExit) {
        bool hasSeniorGroup = false;
        for (const auto &kv : carbonGroup) {
            if (groupRank(kv.second) < groupRank(GroupType::IMINE)) {
                hasSeniorGroup = true;
                break;
            }
        }
        if (!hasSeniorGroup) {
            result.hasEarlyResult = true;
            result.earlyResult = {false, "", "N-substituted imines, oximes, hydrazones, and amidines are not supported in this phase; only the unsubstituted C=NH imine and unsubstituted -C(=NH)NH2 amidine are supported."};
            return result;
        }
    }

    // When a competing principal group sits strictly between AMIDE (18) and KETONE (27)
    // (e.g. ring-attached methanesulfonamide vs ring-N-capped indole-2-carbonyl-piperazine),
    // treat an exocyclic C(=O)-N(monocyclic-ring) between two rings as KETONE rather than AMIDE.
    {
        bool hasIntermediateGroup = false;
        for (const auto &kv : carbonGroup) {
            int rk = groupRank(kv.second);
            if (rk > groupRank(GroupType::AMIDE) && rk < groupRank(GroupType::KETONE)) {
                hasIntermediateGroup = true;
                break;
            }
        }
        if (hasIntermediateGroup) {
            std::set<int> allRingNodesCheck;
            for (const auto &r : allSSSRRings) allRingNodesCheck.insert(r.begin(), r.end());
            for (auto &kv : carbonGroup) {
                if (kv.second != GroupType::AMIDE || allRingNodesCheck.count(kv.first)) continue;
                const auto &cn = g.nodes[kv.first];
                int dblO = 0, singleN = 0, singleC = 0, sN = -1;
                for (size_t k = 0; k < cn.neighbors.size(); ++k) {
                    int nb = cn.neighbors[k];
                    int bo = cn.bondOrders[k];
                    int nz = g.nodes[nb].atomicNumber;
                    if (nz == 8 && bo == 2) ++dblO;
                    else if (nz == 7 && bo == 1) { ++singleN; sN = nb; }
                    else if (nz == 6 && bo == 1) ++singleC;
                }
                if (cn.neighbors.size() == 3 && dblO == 1 && singleN == 1 && singleC == 1 &&
                    sN != -1 && allRingNodesCheck.count(sN)) {
                    int hitIdx = -1, hitCnt = 0;
                    for (size_t ri = 0; ri < allSSSRRings.size(); ++ri) {
                        if (allSSSRRings[ri].count(sN)) { hitIdx = static_cast<int>(ri); ++hitCnt; }
                    }
                    bool isSimpleMonoN = false;
                    if (hitCnt == 1 && hitIdx >= 0) {
                        bool sharesAtom = false;
                        for (size_t rj = 0; rj < allSSSRRings.size() && !sharesAtom; ++rj) {
                            if (static_cast<int>(rj) == hitIdx) continue;
                            for (int rn : allSSSRRings[hitIdx]) {
                                if (allSSSRRings[rj].count(rn)) { sharesAtom = true; break; }
                            }
                        }
                        isSimpleMonoN = !sharesAtom;
                    }
                    if (isSimpleMonoN) kv.second = GroupType::KETONE;
                }
            }
        }
    }

    GroupType winningRingGroup = GroupType::NONE;
    GroupType winningChainGroup = GroupType::NONE;

    for (const auto &pair : carbonGroup) {
        int cNode = pair.first;
        GroupType gt = pair.second;
        bool isOnOrExocyclic = isExocyclicPrincipalCarbonOnRing(g, cNode, gt, ringNodeSet);
        if (isOnOrExocyclic) {
            if (groupRank(gt) < groupRank(winningRingGroup)) winningRingGroup = gt;
        } else {
            if (groupRank(gt) < groupRank(winningChainGroup)) winningChainGroup = gt;
        }
    }

    // Phase 52 (P-44.1.1 + P-44.1.2.2) / P-44.1.2: the principal characteristic group is
    // the single most-senior class across ring-attached and chain-attached instances
    // combined; among structures that genuinely bear an instance of that winning class,
    // the senior parent is chosen first by skeletal-atom seniority (P-44.1.2: a ring
    // containing any heteroatom outright beats a plain-carbon chain -- this codebase's
    // chains are always plain-carbon, so any ring heteroatom decides it), falling back to
    // instance count (P-44.1.1) with the ring winning ties (P-44.1.2.2) only when the ring
    // and chain tie on skeletal-atom seniority (both plain carbon, today's only other case).
    // P-44.1.2 only applies as a competition between candidates that can actually bear the
    // winning group as a suffix -- if the ring has ZERO instances of combinedWinner, it is
    // not a real candidate regardless of heteroatom seniority, and instance count alone
    // (which will correctly favour the chain) must decide, or the principal group would be
    // stranded off the chosen parent with no way to cite it as the required suffix.
    GroupType combinedWinner = (groupRank(winningRingGroup) <= groupRank(winningChainGroup)) ? winningRingGroup : winningChainGroup;
    result.combinedWinner = combinedWinner;
    result.winningRingGroup = winningRingGroup;
    result.winningChainGroup = winningChainGroup;
    return result;
}

} // namespace iupac_core
