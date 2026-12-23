#include "IupacCoreInternal.h"
#include "IupacSpecialtyFunctionalNamer.h"
#include <algorithm>
#include <set>
#include <map>

namespace iupac_core {

bool iupacClassifyCarbonDoubleO(const ClassifyFGQuery &q, ClassifyFGCarbonWork &w,
                                FunctionalGroupClassification &result, bool &outConsumedNode) {
    outConsumedNode = false;
    const Graph &g = q.g;
    int mol = q.mol;
    const std::vector<std::set<int>> &allSSSRRings = q.allSSSRRings;
    const ClassifyFGMapsRef &fgMaps = q.maps;
    const HeteroAcidMapsRef hm{
        fgMaps.carbonSulfonicAcid, fgMaps.carbonSulfonamide, fgMaps.carbonSulfonylHalide, fgMaps.carbonSulfinylHalide,
        fgMaps.carbonSulfinicAcid, fgMaps.carbonSulfinamide, fgMaps.carbonPhosphonicAcid, fgMaps.carbonPhosphinicAcid,
        fgMaps.carbonPhosphonicDihalide, fgMaps.carbonArsonicAcid, fgMaps.carbonArsinicAcid, fgMaps.carbonArsonicDihalide,
        fgMaps.carbonStibonicAcid, fgMaps.carbonStibinicAcid};
    size_t i = w.i;
    const GraphNode &node = g.nodes[i];
    const std::set<int> &allSSSRNodesScan = w.allSSSRNodesScan;
    const std::vector<int> &doubleO = w.doubleO;
    const std::vector<int> &singleO = w.singleO;
    const std::vector<int> &singleN = w.singleN;
    const std::vector<int> &halogens = w.halogens;
    const std::vector<int> &pseudohalides = w.pseudohalides;
    const std::map<int, std::vector<int>> &carbonAzide = fgMaps.carbonAzide;
    std::map<int, GroupType> &carbonGroup = result.carbonGroup;

    if (!doubleO.empty()) {
        std::map<int, int> &esterAlkylRoot = result.esterAlkylRoot;
    std::map<int, int> &esterOxygen = result.esterOxygen;
    for (int sO : singleO) {
            int cCount = 0;
            int alkylRootNode = -1;
            for (size_t k = 0; k < g.nodes[sO].neighbors.size(); ++k) {
                int oNei = g.nodes[sO].neighbors[k];
                if (g.nodes[oNei].atomicNumber == 6) {
                    cCount++;
                    if (oNei != static_cast<int>(i)) {
                        alkylRootNode = oNei;
                    }
                }
            }
            if (cCount == 2 && alkylRootNode != -1) {
                if (!halogens.empty()) {
                    { result.hasEarlyResult = true; result.earlyResult = {false, "", "Esters with a coexisting halogen on the acyl carbon (chloroformate-type structures) are not supported in this phase."}; return true; }
                }
                int singleC = 0;
                for (int nei : node.neighbors) {
                    if (g.nodes[nei].atomicNumber == 6) singleC++;
                }
                if (singleC == 0 && node.totalH == 0) {
                    IupacResult rootRes;
                    RootlessOutcome ro = iupacClassifyRootlessImpl(RootlessClassifyQuery{
                        static_cast<int>(i), g, mol, allSSSRRings, allSSSRNodesScan,
                        doubleO, singleO, singleN,
                        hasMoreSeniorNonRootlessOutside(static_cast<int>(i), g, allSSSRNodesScan, hm),
                        iupacHasOtherFunctionalOutsideImpl(RootlessOutsideQuery{static_cast<int>(i), g, allSSSRRings, allSSSRNodesScan, false, true}, hm)}, rootRes);
                    if (ro == RootlessOutcome::EarlyResult) {
                        result.hasEarlyResult = true;
                        result.earlyResult = rootRes;
                        return true;
                    }
                    if (ro == RootlessOutcome::SubordinateSkip) { outConsumedNode = true; return false; }
                }
                carbonGroup[i] = GroupType::ESTER;
                esterAlkylRoot[i] = alkylRootNode;
                esterOxygen[i] = sO;
            }
        }
    }

    if (carbonGroup.count(i) && carbonGroup[i] == GroupType::ESTER) { outConsumedNode = true; return false; }

    if (!doubleO.empty() && !singleO.empty()) {
        outConsumedNode = true;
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
                            { result.hasEarlyResult = true; result.earlyResult = {true, "carbamic acid", ""}; return true; }
                        }
                    }
                    if (ohCount == 2 && singleO.size() == 2 && singleN.empty()) {
                        { result.hasEarlyResult = true; result.earlyResult = {true, "carbonic acid", ""}; return true; }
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
                            if (pDblO == 1 && pOH == 2) {
                                { result.hasEarlyResult = true; result.earlyResult = {true, "phosphonoformic acid", ""}; return true; }
                            }
                        }
                    }
                }
                if (hasMoreSeniorNonRootlessOutside(static_cast<int>(i), g, allSSSRNodesScan, hm) || !allSSSRRings.empty()) { outConsumedNode = true; return false; }
                { result.hasEarlyResult = true; result.earlyResult = {false, "", "Carbonic/carbamic acid derivatives (rootless acyl carbons) are not supported in this phase."}; return true; }
            }
            carbonGroup[i] = GroupType::ACID;
        } else if (isPeroxyCarboxylicAcid(static_cast<int>(i), g)) {
            { result.hasEarlyResult = true; result.earlyResult = {false, "", "Peroxycarboxylic acids are not supported in this phase."}; return true; }
        }
    } else if (!doubleO.empty() && ((!halogens.empty() && singleO.empty() && singleN.empty()) || !pseudohalides.empty()) && singleO.empty()) {
        outConsumedNode = true;
        if (!halogens.empty() && halogens.size() > 1) {
            { result.hasEarlyResult = true; result.earlyResult = {false, "", "Carbonic acid halides with multiple halogens are not supported in this phase."}; return true; }
        }
        if (!pseudohalides.empty() && pseudohalides.size() > 1) {
            { result.hasEarlyResult = true; result.earlyResult = {false, "", "Acyl groups with multiple pseudohalides are not supported in this phase."}; return true; }
        }
        if (!halogens.empty() && !pseudohalides.empty()) {
            { result.hasEarlyResult = true; result.earlyResult = {false, "", "Acyl groups with both halogens and pseudohalides are not supported in this phase."}; return true; }
        }
        int singleC = 0;
        for (int nei : node.neighbors) {
            if (g.nodes[nei].atomicNumber == 6) singleC++;
        }
        if (singleC == 0) {
            { result.hasEarlyResult = true; result.earlyResult = {false, "", "Carbonic/carbamic acid derivatives (rootless acyl carbons) are not supported in this phase."}; return true; }
        }
        if (!pseudohalides.empty() &&
            isChalcogenocyanateChalcogen(g, pseudohalides[0], static_cast<int>(i))) {
            result.hasEarlyResult = true;
            result.earlyResult = {false, "", "Acyl cyanates are not supported in this phase."};
            return true;
        }
        std::map<int, int> &acylHalideHalogen = result.acylHalideHalogen;
        carbonGroup[i] = GroupType::ACYL_HALIDE;
        if (!halogens.empty()) {
            acylHalideHalogen[i] = g.nodes[halogens[0]].atomicNumber;
        } else if (!pseudohalides.empty()) {
            int pn = pseudohalides[0];
            if (carbonAzide.count(i) && std::find(carbonAzide.at(i).begin(), carbonAzide.at(i).end(), pn) != carbonAzide.at(i).end()) {
                acylHalideHalogen[i] = -11; // azide
            } else if (isIsocyanateNitrogen(pn, static_cast<int>(i), g)) {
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
        outConsumedNode = true;
        int singleC = 0;
        for (int nei : node.neighbors) {
            if (g.nodes[nei].atomicNumber == 6) singleC++;
        }
        if (singleC == 0 && !(node.totalH >= 1 && singleN.size() == 1)) {
            if (node.totalH == 0 && !allSSSRNodesScan.count(static_cast<int>(i)) && singleN.size() == 2) {
                int inRingCount = 0;
                int exoN = -1;
                for (int sn : singleN) {
                    if (allSSSRNodesScan.count(sn)) inRingCount++;
                    else exoN = sn;
                }
                if (inRingCount == 1 && exoN != -1 &&
                    g.nodes[exoN].neighbors.size() == 1 && g.nodes[exoN].totalH >= 2) {
                    carbonGroup[i] = GroupType::AMIDE;
                    { outConsumedNode = true; return false; }
                }
            }
            if (node.totalH == 0 && !allSSSRNodesScan.count(static_cast<int>(i)) &&
                iupacHasOtherFunctionalOutsideImpl(RootlessOutsideQuery{static_cast<int>(i), g, allSSSRRings, allSSSRNodesScan, true, true}, hm)) {
                { outConsumedNode = true; return false; }
            }
            if (allSSSRNodesScan.count(static_cast<int>(i)) && node.totalH == 0) {
                { outConsumedNode = true; return false; }
            }
            { result.hasEarlyResult = true; result.earlyResult = {false, "", "Carbonic/carbamic acid derivatives (rootless acyl carbons) are not supported in this phase."}; return true; }
        }
        if (singleC == 1 && !allSSSRNodesScan.count(static_cast<int>(i)) &&
            doubleO.size() == 1 && singleN.size() == 1 && singleO.empty() &&
            halogens.empty() && pseudohalides.empty()) {
            int sN = singleN[0];
            int cOther = -1;
            for (int nei : node.neighbors) {
                if (g.nodes[nei].atomicNumber == 6) { cOther = nei; break; }
            }
            bool isSimpleMonoRingN = false;
            if (allSSSRNodesScan.count(sN)) {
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
            if (isSimpleMonoRingN && cOther != -1 && !allSSSRNodesScan.count(cOther)) {
                carbonGroup[i] = GroupType::KETONE;
                { outConsumedNode = true; return false; }
            }
        }
        bool isHydrazide = false;
        for (int sN : singleN) {
            for (size_t k = 0; k < g.nodes[sN].neighbors.size(); ++k) {
                int nei = g.nodes[sN].neighbors[k];
                if (nei != static_cast<int>(i) && g.nodes[nei].atomicNumber == 7 && g.nodes[sN].bondOrders[k] == 1 && !allSSSRNodesScan.count(nei)) {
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
    }
    return false;
}

} // namespace iupac_core
