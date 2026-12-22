#include "IupacCoreInternal.h"
#include "IupacFusionNamer.h"
#include "IupacSection4Namer.h"
#include "NameAssembly.h"
#include <algorithm>

namespace iupac_core {

int groupSeniorityRank(GroupType gt) {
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
        default: return 99;
    }
}

bool carbonIsSeniorNonRootless(
    int cIdx, const Graph &g, const std::set<int> &allSSSRNodes, const HeteroAcidMapsRef &hm)
{
    if (hm.carbonSulfonicAcid.count(cIdx) || hm.carbonSulfonamide.count(cIdx) ||
        hm.carbonSulfonylHalide.count(cIdx) || hm.carbonSulfinylHalide.count(cIdx) ||
        hm.carbonSulfinicAcid.count(cIdx) || hm.carbonSulfinamide.count(cIdx) ||
        hm.carbonPhosphonicAcid.count(cIdx) || hm.carbonPhosphinicAcid.count(cIdx) ||
        hm.carbonPhosphonicDihalide.count(cIdx) || hm.carbonArsonicAcid.count(cIdx) ||
        hm.carbonArsinicAcid.count(cIdx) || hm.carbonArsonicDihalide.count(cIdx) ||
        hm.carbonStibonicAcid.count(cIdx) || hm.carbonStibinicAcid.count(cIdx)) {
        return true;
    }
    const GraphNode &node = g.nodes[cIdx];
    int dblO = 0, dblS = 0, dblN = 0, tripleN = 0, sglC = 0, sglOH = 0, sglO = 0, sglN = 0, hal = 0;
    for (size_t k = 0; k < node.neighbors.size(); ++k) {
        int nei = node.neighbors[k];
        int ord = node.bondOrders[k];
        int z = g.nodes[nei].atomicNumber;
        if (z == 6 && ord == 1) sglC++;
        else if (z == 8 && ord == 2) dblO++;
        else if (z == 16 && ord == 2) dblS++;
        else if (z == 7 && ord == 2) dblN++;
        else if (z == 7 && ord == 3) tripleN++;
        else if (z == 9 || z == 17 || z == 35 || z == 53) hal++;
        else if (z == 8 && ord == 1) {
            sglO++;
            if (g.nodes[nei].totalH >= 1 || g.nodes[nei].neighbors.size() == 1) sglOH++;
        } else if (z == 7 && ord == 1) {
            if (!isNitroNitrogen(nei, cIdx, g) && !isNitrosoNitrogen(nei, cIdx, g) &&
                !isAzideNitrogen(nei, cIdx, g) && !isIsocyanateNitrogen(nei, cIdx, g)) {
                sglN++;
            }
        }
    }
    if (dblO > 0) {
        if (sglC > 0 || node.totalH > 0) return true; // acid, ester, amide, aldehyde, ketone, acyl halide
        return false; // rootless carbamate/urea/carbonate
    }
    if (dblS > 0 && sglC > 0) return true;
    if (tripleN > 0 && (sglC > 0 || node.totalH > 0)) {
        // Ignore N-cyano on cyanoguanidine (-N=C-N -> C#N bonded to N) if only bonded via N
        return sglC > 0;
    }
    if (dblN > 0 && (sglC > 0 || node.totalH > 0)) {
        return !allSSSRNodes.count(cIdx);
    }
    if (hal == 0 && sglOH > 0) return true;
    return false;
}

bool iupacHasOtherFunctionalOutsideImpl(const RootlessOutsideQuery &q, const HeteroAcidMapsRef &hm)
{
    int excludeC = q.excludeC;
    const auto &g = q.g;
    const auto &allSSSRRings = q.allSSSRRings;
    const auto &allSSSRNodes = q.allSSSRNodes;
    bool countRings = q.countRings;
    bool countAmineOrThiol = q.countAmineOrThiol;
    if (countRings && !allSSSRRings.empty()) return true;
    std::set<int> excludeNs;
    for (int nei : g.nodes[excludeC].neighbors) {
        if (g.nodes[nei].atomicNumber == 7) excludeNs.insert(nei);
    }
    for (int j = 0; j < static_cast<int>(g.nodes.size()); ++j) {
        if (j == excludeC || g.nodes[j].atomicNumber != 6) continue;
        if (carbonIsSeniorNonRootless(j, g, allSSSRNodes, hm)) {
            return true;
        }
        const GraphNode &jn = g.nodes[j];
        for (size_t k = 0; k < jn.neighbors.size(); ++k) {
            int nei = jn.neighbors[k];
            int ord = jn.bondOrders[k];
            int z = g.nodes[nei].atomicNumber;
            if ((z == 8 || z == 7 || z == 16) && ord >= 2) return true;
            if (z == 7 && ord == 3) return true;
            if (countAmineOrThiol) {
                if (z == 7 && ord == 1 && !excludeNs.count(nei) && !allSSSRNodes.count(nei) &&
                    !isNitroNitrogen(nei, j, g) && !isNitrosoNitrogen(nei, j, g) &&
                    !isAzideNitrogen(nei, j, g) && !isIsocyanateNitrogen(nei, j, g)) {
                    return true;
                }
                if (z == 16 && ord == 1 && (g.nodes[nei].totalH >= 1 || g.nodes[nei].neighbors.size() == 1)) {
                    return true;
                }
            }
        }
    }
    return false;
}

bool hasMoreSeniorNonRootlessOutside(
    int excludeC, const Graph &g, const std::set<int> &allSSSRNodes, const HeteroAcidMapsRef &hm)
{
    for (int j = 0; j < static_cast<int>(g.nodes.size()); ++j) {
        if (j == excludeC || g.nodes[j].atomicNumber != 6) continue;
        if (carbonIsSeniorNonRootless(j, g, allSSSRNodes, hm)) {
            return true;
        }
    }
    return false;
}

RootlessOutcome iupacClassifyRootlessImpl(const RootlessClassifyQuery &q, IupacResult &outRes)
{
    int cIdx = q.cIdx;
    const auto &g = q.g;
    int mol = q.mol;
    const auto &allSSSRRings = q.allSSSRRings;
    const auto &allSSSRNodes = q.allSSSRNodes;
    const auto &doubleO = q.doubleO;
    const auto &singleO = q.singleO;
    const auto &singleN = q.singleN;
    bool hasSeniorOutside = q.hasSeniorOutside;
    bool hasOtherFuncNoRingCount = q.hasOtherFuncNoRingCount;
    if (allSSSRNodes.count(cIdx)) {
        return RootlessOutcome::SubordinateSkip; // cyclic carbonate/oxazolidinone/lactam
    }
    if (doubleO.size() == 1) {
        int esterOCount = 0;
        std::vector<std::pair<int, int>> esterO_alk;
        for (int oNode : singleO) {
            int cCountInner = 0;
            int alkNode = -1;
            for (int oNei : g.nodes[oNode].neighbors) {
                if (g.nodes[oNei].atomicNumber == 6) {
                    cCountInner++;
                    if (oNei != cIdx) alkNode = oNei;
                }
            }
            if (cCountInner == 2 && alkNode != -1) {
                esterOCount++;
                esterO_alk.push_back({oNode, alkNode});
            }
        }

        if (esterOCount == 1 && singleO.size() == 1 && singleN.size() == 1) {
            int nZ = singleN[0];
            if (allSSSRNodes.count(nZ)) {
                return RootlessOutcome::SubordinateSkip; // N-alkoxycarbonyl on a ring nitrogen (e.g. CARBIMAZOLE)
            }
            if (hasSeniorOutside) {
                if (g.nodes[nZ].neighbors.size() == 2) {
                    int nSubCarbon = -1;
                    for (int nNei : g.nodes[nZ].neighbors) {
                        if (nNei != cIdx && g.nodes[nNei].atomicNumber == 6) { nSubCarbon = nNei; break; }
                    }
                    if (nSubCarbon != -1 &&
                        branchContainsEmbeddedAcylOxy(g, esterO_alk[0].second, esterO_alk[0].first) &&
                        branchContainsEmbeddedAcylOxy(g, nSubCarbon, nZ)) {
                        outRes = {false, "", "Carbamate esters with an additional ester or acid group elsewhere in the molecule are not yet supported in this phase."};
                        return RootlessOutcome::EarlyResult;
                    }
                }
                return RootlessOutcome::SubordinateSkip;
            }
            std::map<int, QChar> carbStereo;
            std::map<std::pair<int, int>, QChar> carbBondCIP;
            std::set<int> handledCarbStereo;
            std::set<std::pair<int, int>> handledCarbBonds;
            const bool hasCarbStereo = (mol >= 0 && molHasStereoOrCisTrans(mol));
            bool carbStereoRefused = false;
            if (hasCarbStereo) {
                std::map<int, int> indToG;
                for (const auto &gn : g.nodes) indToG[gn.indigoIdx] = gn.id;
                computeStereoMapsForFused(mol, g, indToG, {}, carbStereo, carbBondCIP, &carbStereoRefused);
            }
            ScopedSubordinateAmineTiebreak tiebreakGuard(true);
            auto nameCarbBranch = [&](int rootNode, int parentNode) -> QString {
                QString bn = iupacNameBranchGraph(BranchGraphQuery{g, rootNode, parentNode, allSSSRRings, {}, carbStereo, hasCarbStereo ? &handledCarbStereo : nullptr, mol, carbBondCIP, hasCarbStereo ? &handledCarbBonds : nullptr});
                if (!bn.isEmpty() && hasCarbStereo &&
                    iupacBranchHasStereoOrCIP(BranchStereoCheckQuery{g, rootNode, parentNode, {}, carbStereo, carbBondCIP, &handledCarbStereo, &handledCarbBonds})) {
                    bn = iupacSpliceAcyclicBranchStereoImpl(SpliceBranchStereoQuery{bn, g, rootNode, parentNode, allSSSRRings, carbStereo, &handledCarbStereo, carbBondCIP, &handledCarbBonds});
                }
                if (isEntirelyBracketEnclosed(bn)) {
                    bn = bn.mid(1, bn.length() - 2);
                }
                return bn;
            };
            auto allCarbStereoHandled = [&]() -> bool {
                if (!hasCarbStereo) return true;
                if (carbStereoRefused) return false;
                for (const auto &kv : carbStereo) {
                    if (!handledCarbStereo.count(kv.first)) return false;
                }
                for (const auto &kv : carbBondCIP) {
                    bool inSmall = false;
                    for (const auto &r : allSSSRRings) {
                        if (r.size() < 8 && r.count(kv.first.first) && r.count(kv.first.second)) {
                            inSmall = true;
                            break;
                        }
                    }
                    if (!inSmall && !handledCarbBonds.count(kv.first)) return false;
                }
                return true;
            };
            if (g.nodes[nZ].totalH == 2 && g.nodes[nZ].neighbors.size() == 1) {
                QString alkName = nameCarbBranch(esterO_alk[0].second, esterO_alk[0].first);
                if (!alkName.isEmpty() && allCarbStereoHandled()) {
                    outRes = {true, alkName + " carbamate", ""};
                    return RootlessOutcome::EarlyResult;
                }
            } else if (g.nodes[nZ].neighbors.size() == 2) {
                int nSubCarbon = -1;
                for (int nNei : g.nodes[nZ].neighbors) {
                    if (nNei != cIdx && g.nodes[nNei].atomicNumber == 6) {
                        nSubCarbon = nNei;
                        break;
                    }
                }
                if (nSubCarbon != -1) {
                    if (branchContainsEmbeddedAcylOxy(g, esterO_alk[0].second, esterO_alk[0].first) &&
                        branchContainsEmbeddedAcylOxy(g, nSubCarbon, nZ)) {
                        outRes = {false, "", "Carbamate esters with an additional ester or acid group elsewhere in the molecule are not yet supported in this phase."};
                        return RootlessOutcome::EarlyResult;
                    }
                    QString oSideName = nameCarbBranch(esterO_alk[0].second, esterO_alk[0].first);
                    QString nSideName = nameCarbBranch(nSubCarbon, nZ);
                    if (!oSideName.isEmpty() && !nSideName.isEmpty() && allCarbStereoHandled()) {
                        outRes = {true, oSideName + " (" + nSideName + ")carbamate", ""};
                        return RootlessOutcome::EarlyResult;
                    }
                }
            } else if (g.nodes[nZ].neighbors.size() > 2) {
                if (allSSSRRings.size() <= 1 && !hasOtherFuncNoRingCount) {
                    outRes = {false, "", "Di-N-substituted carbamate esters are not yet supported in this phase."};
                    return RootlessOutcome::EarlyResult;
                }
                return RootlessOutcome::SubordinateSkip;
            }
        }

        if (esterOCount == 2 && singleO.size() == 2 && singleN.empty()) {
            if (hasSeniorOutside) {
                return RootlessOutcome::SubordinateSkip;
            }
            std::map<int, QChar> carbStereo;
            std::map<std::pair<int, int>, QChar> carbBondCIP;
            std::set<int> handledCarbStereo;
            std::set<std::pair<int, int>> handledCarbBonds;
            const bool hasCarbStereo = (mol >= 0 && molHasStereoOrCisTrans(mol));
            bool carbStereoRefused = false;
            if (hasCarbStereo) {
                std::map<int, int> indToG;
                for (const auto &gn : g.nodes) indToG[gn.indigoIdx] = gn.id;
                computeStereoMapsForFused(mol, g, indToG, {}, carbStereo, carbBondCIP, &carbStereoRefused);
            }
            auto nameDiCarbBranch = [&](int rootNode, int parentNode) -> QString {
                QString bn = iupacNameBranchGraph(BranchGraphQuery{g, rootNode, parentNode, allSSSRRings, {}, carbStereo, hasCarbStereo ? &handledCarbStereo : nullptr, mol, carbBondCIP, hasCarbStereo ? &handledCarbBonds : nullptr});
                if (!bn.isEmpty() && hasCarbStereo &&
                    iupacBranchHasStereoOrCIP(BranchStereoCheckQuery{g, rootNode, parentNode, {}, carbStereo, carbBondCIP, &handledCarbStereo, &handledCarbBonds})) {
                    bn = iupacSpliceAcyclicBranchStereoImpl(SpliceBranchStereoQuery{bn, g, rootNode, parentNode, allSSSRRings, carbStereo, &handledCarbStereo, carbBondCIP, &handledCarbBonds});
                }
                if (isEntirelyBracketEnclosed(bn)) {
                    bn = bn.mid(1, bn.length() - 2);
                }
                return bn;
            };
            QString alkName1 = nameDiCarbBranch(esterO_alk[0].second, esterO_alk[0].first);
            QString alkName2 = nameDiCarbBranch(esterO_alk[1].second, esterO_alk[1].first);
            bool allStereoOk = !carbStereoRefused;
            if (hasCarbStereo) {
                for (const auto &kv : carbStereo) {
                    if (!handledCarbStereo.count(kv.first)) { allStereoOk = false; break; }
                }
                for (const auto &kv : carbBondCIP) {
                    if (!handledCarbBonds.count(kv.first)) { allStereoOk = false; break; }
                }
            }

            if (!alkName1.isEmpty() && !alkName2.isEmpty() && allStereoOk) {

                if (alkName1 == alkName2) {
                    const bool isSimple =
                        iupacIsSimpleEsterHydrocarbylGroup(g, esterO_alk[0].second, esterO_alk[0].first, allSSSRRings, alkName1) &&
                        iupacIsSimpleEsterHydrocarbylGroup(g, esterO_alk[1].second, esterO_alk[1].first, allSSSRRings, alkName2);
                    const QString pfx = iupacFormatMultipliedEsterGroup(alkName1, 2, isSimple);
                    if (!pfx.isEmpty()) {
                        outRes = {true, pfx + " carbonate", ""};
                        return RootlessOutcome::EarlyResult;
                    }
                } else {
                    const bool firstWins =
                        std::make_pair(alphabetizationKey(alkName1).toLower(), alkName1) <
                        std::make_pair(alphabetizationKey(alkName2).toLower(), alkName2);
                    const QString &a = firstWins ? alkName1 : alkName2;
                    const QString &b = firstWins ? alkName2 : alkName1;
                    outRes = {true, a + " " + b + " carbonate", ""};
                    return RootlessOutcome::EarlyResult;
                }
            }
        }
    }
    outRes = {false, "", "Carbonic/carbamic acid derivatives (rootless acyl carbons) are not supported in this phase."};
    return RootlessOutcome::EarlyResult;
}

} // namespace iupac_core
