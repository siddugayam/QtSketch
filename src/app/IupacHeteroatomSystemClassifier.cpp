#include "IupacCoreInternal.h"
#include "IupacSpecialtyFunctionalNamer.h"
#include "indigo.h"
#include <algorithm>
#include <vector>

namespace iupac_core {

namespace {

bool isHalogenZLocal(int z) {
    return z == 9 || z == 17 || z == 35 || z == 53;
}

bool hasCarbonAtom(const Graph &g) {
    return std::any_of(g.nodes.begin(), g.nodes.end(),
                       [](const GraphNode &gn) { return gn.atomicNumber == 6; });
}

bool hasAromaticBond(const GraphNode &node) {
    return std::any_of(node.bondOrders.begin(), node.bondOrders.end(),
                       [](int order) { return order == 4; });
}

bool hasDivalentCarbonChalcogenPartner(const Graph &g, int selfIdx, int targetZ) {
    for (size_t k = 0; k < g.nodes[selfIdx].neighbors.size(); ++k) {
        const int pIdx = g.nodes[selfIdx].neighbors[k];
        if (g.nodes[selfIdx].bondOrders[k] != 1 || g.nodes[pIdx].atomicNumber != targetZ) continue;
        const GraphNode &pn = g.nodes[pIdx];
        if (pn.neighbors.size() != 2 || pn.totalH != 0 ||
            pn.bondOrders[0] != 1 || pn.bondOrders[1] != 1) return false;
        const int other = (pn.neighbors[0] == selfIdx) ? pn.neighbors[1] : pn.neighbors[0];
        return g.nodes[other].atomicNumber == 6;
    }
    return false;
}

bool classifySulfurNode(const Graph &g, size_t i, HeteroClassificationState &het,
                        std::optional<IupacResult> &outErr) {
    const GraphNode &node = g.nodes[i];
    int dblO = 0, sglO_OH = 0, sglC = 0, dblC = 0, sglS = 0, sglN = 0;
    std::vector<int> cNeighbors;
    std::vector<int> halogens;
    for (size_t j = 0; j < node.neighbors.size(); ++j) {
        int nei = node.neighbors[j];
        int order = node.bondOrders[j];
        int nZ = g.nodes[nei].atomicNumber;
        if (nZ == 8 && order == 2) dblO++;
        else if (nZ == 8 && order == 1 && (g.nodes[nei].totalH >= 1 || g.nodes[nei].neighbors.size() == 1)) sglO_OH++;
        else if (nZ == 6 && order == 2) dblC++;
        else if (nZ == 6) { sglC++; cNeighbors.push_back(nei); }
        else if (nZ == 7) sglN++;
        else if (nZ == 16 && order == 1) sglS++;
        else if (isHalogenZLocal(nZ) && order == 1) halogens.push_back(nei);
    }

    const int idx = static_cast<int>(i);
    if (dblO == 2 && sglO_OH == 1 && sglC == 1 && node.neighbors.size() == 4) {
        het.carbonSulfonicAcid[cNeighbors[0]] = idx;
    } else if (dblO == 2 && sglN == 1 && sglC == 1 && node.neighbors.size() == 4) {
        // Any single-bonded N classifies as a sulfonamide sulfur so substituted
        // ring-bearing cases reach the principal-heteroatom guard rather than the
        // generic sulfur rejection.
        het.carbonSulfonamide[cNeighbors[0]] = idx;
    } else if (dblO == 2 && sglC == 1 && halogens.size() == 1 && node.neighbors.size() == 4) {
        het.carbonSulfonylHalide[cNeighbors[0]] = idx;
        het.sulfonylHalideZ[cNeighbors[0]] = g.nodes[halogens[0]].atomicNumber;
    } else if (dblO == 1 && sglC == 1 && halogens.size() == 1 && node.neighbors.size() == 3) {
        het.carbonSulfinylHalide[cNeighbors[0]] = idx;
        het.sulfinylHalideZ[cNeighbors[0]] = g.nodes[halogens[0]].atomicNumber;
    } else if (dblO == 1 && sglO_OH == 1 && sglC == 1 && node.neighbors.size() == 3) {
        het.carbonSulfinicAcid[cNeighbors[0]] = idx;
    } else if (dblO == 1 && sglN == 1 && sglC == 1 && node.neighbors.size() == 3) {
        het.carbonSulfinamide[cNeighbors[0]] = idx;
    } else if (sglC == 1 && node.neighbors.size() == 1 && node.totalH >= 1) {
        het.carbonThiol[cNeighbors[0]] = idx;
    } else if (isChalcogenocyanateChalcogen(g, idx, -1)) {
        // Thiocyanato substituent
    } else if ((sglC + sglN) == 2 && dblO == 0 && sglO_OH == 0 && sglS == 0 && node.neighbors.size() == 2) {
        het.thioetherSulfurs.insert(idx);
    } else if (dblO == 1 && sglC == 2 && node.neighbors.size() == 3) {
        het.sulfoxideSulfurs.insert(idx);
    } else if (dblO == 2 && sglC == 2 && node.neighbors.size() == 4 && sglO_OH == 0) {
        het.sulfoneSulfurs.insert(idx);
    } else if (sglS == 1 && sglC == 1 && dblO == 0 && sglO_OH == 0 && node.neighbors.size() == 2 &&
               hasDivalentCarbonChalcogenPartner(g, idx, 16)) {
        het.disulfideSulfurs.insert(idx);
    } else if (dblC == 1 && node.neighbors.size() == 1) {
        // Thiocarbonyl sulfur
    } else if (isPentafluorosulfanylSulfur(g, idx)) {
        // Pentafluoro-lambda6-sulfanyl substituent
    } else {
        const bool hasC = hasCarbonAtom(g);
        int sglO_alk = 0, sglO_S = 0, sglP = 0, dblS_term = 0;
        for (size_t j = 0; j < node.neighbors.size(); ++j) {
            int nei = node.neighbors[j];
            int ord = node.bondOrders[j];
            int nz = g.nodes[nei].atomicNumber;
            if (nz == 8 && ord == 1 && !(g.nodes[nei].totalH >= 1 || g.nodes[nei].neighbors.size() == 1)) {
                sglO_alk++;
                for (int on : g.nodes[nei].neighbors) {
                    if (on != idx && g.nodes[on].atomicNumber == 16) sglO_S++;
                }
            } else if (nz == 15) {
                sglP++;
            } else if (nz == 16 && ord == 2) {
                dblS_term++;
            }
        }
        bool allowedOrganicS = hasC && sglO_S == 0 && dblS_term == 0 &&
            ((dblO == 2 && node.neighbors.size() == 4 && (sglO_alk >= 1 || sglN >= 1 || sglO_OH >= 1)) || sglP >= 1);
        if (!allowedOrganicS) {
            outErr = IupacResult{false, "", "Sulfur-containing groups other than thiols, thioethers, and sulfonic/sulfinic acids are not supported in this phase."};
            return false;
        }
    }
    return true;
}

void classifyAzideNitrogenNode(const Graph &g, size_t i, HeteroClassificationState &het) {
    const GraphNode &node = g.nodes[i];
    int sglC = -1;
    for (size_t j = 0; j < node.neighbors.size(); ++j) {
        if (g.nodes[node.neighbors[j]].atomicNumber == 6 && node.bondOrders[j] == 1) {
            sglC = node.neighbors[j];
        }
    }
    if (sglC == -1 || node.totalH != 0 || node.neighbors.size() != 2) return;
    int midN = -1;
    for (size_t j = 0; j < node.neighbors.size(); ++j) {
        int nei = node.neighbors[j];
        if (g.nodes[nei].atomicNumber == 7 && node.bondOrders[j] == 2) midN = nei;
    }
    if (midN == -1 || g.nodes[midN].totalH != 0 || g.nodes[midN].neighbors.size() != 2) return;
    const GraphNode &mNode = g.nodes[midN];
    int termN = -1;
    for (size_t k = 0; k < mNode.neighbors.size(); ++k) {
        int mNei = mNode.neighbors[k];
        if (mNei != static_cast<int>(i) && g.nodes[mNei].atomicNumber == 7 && mNode.bondOrders[k] == 2) {
            termN = mNei;
        }
    }
    if (termN != -1 && g.nodes[termN].neighbors.size() == 1 && g.nodes[termN].totalH == 0) {
        het.carbonAzide[sglC].push_back(static_cast<int>(i));
    }
}

bool classifyPhosphorusNode(int mol, const Graph &g, size_t i, HeteroClassificationState &het,
                            std::optional<IupacResult> &outErr) {
    const GraphNode &node = g.nodes[i];
    if (hasAromaticBond(node)) return true;

    int sglC = 0, dblO = 0, sglO_OH = 0;
    std::vector<int> cNeighbors;
    std::vector<int> halogens;
    for (size_t j = 0; j < node.neighbors.size(); ++j) {
        int nei = node.neighbors[j];
        int order = node.bondOrders[j];
        int nZ = g.nodes[nei].atomicNumber;
        if (nZ == 6 && order == 1) { sglC++; cNeighbors.push_back(nei); }
        else if (nZ == 8 && order == 2) dblO++;
        else if (nZ == 8 && order == 1 && (g.nodes[nei].totalH >= 1 || g.nodes[nei].neighbors.size() == 1)) sglO_OH++;
        if (isHalogenZLocal(nZ)) halogens.push_back(nei);
    }

    const int idx = static_cast<int>(i);
    if (sglC == 1 && node.neighbors.size() == 1 && node.totalH >= 1) {
        het.carbonPhosphine[cNeighbors[0]] = idx;
    } else if (sglC == 1 && dblO == 1 && sglO_OH == 2 && node.neighbors.size() == 4) {
        het.carbonPhosphonicAcid[cNeighbors[0]] = idx;
    } else if (sglC == 1 && dblO == 1 && halogens.size() == 2 && node.neighbors.size() == 4 &&
               g.nodes[halogens[0]].atomicNumber == g.nodes[halogens[1]].atomicNumber) {
        het.carbonPhosphonicDihalide[cNeighbors[0]] = idx;
        het.phosphonicDihalideZ[cNeighbors[0]] = g.nodes[halogens[0]].atomicNumber;
    } else if (sglC == 2 && dblO == 1 && sglO_OH == 1 && node.neighbors.size() == 4) {
        het.carbonPhosphinicAcid[cNeighbors[0]] = idx;
        het.carbonPhosphinicAcid[cNeighbors[1]] = idx;
    } else {
        const bool hasC = hasCarbonAtom(g);
        int sglO_alk = 0, sglO_P = 0, sglN = 0, dblS = 0, sglS = 0;
        for (size_t j = 0; j < node.neighbors.size(); ++j) {
            int nei = node.neighbors[j];
            int ord = node.bondOrders[j];
            int nz = g.nodes[nei].atomicNumber;
            if (nz == 8 && ord == 1 && !(g.nodes[nei].totalH >= 1 || g.nodes[nei].neighbors.size() == 1)) {
                sglO_alk++;
                for (int on : g.nodes[nei].neighbors) {
                    if (on != idx && g.nodes[on].atomicNumber == 15) sglO_P++;
                }
            } else if (nz == 7 && ord == 1) sglN++;
            else if (nz == 16 && ord == 2) dblS++;
            else if (nz == 16 && ord == 1) sglS++;
        }
        bool hasRingInMol = (indigoCountSSSR(mol) > 0);
        bool allowedOrganicP = hasC && node.neighbors.size() == 4 &&
            ((dblO == 1 && sglC == 0 && (sglO_OH + sglO_alk) == 3 && (sglO_P == 0 || hasRingInMol)) ||
             (dblO == 1 && sglC == 0 && sglO_alk == 2 && halogens.size() == 1) ||
             (dblO == 1 && sglC == 1 && (sglO_OH + sglO_alk) == 2) ||
             ((dblO == 1 || dblS == 1) && (sglN >= 1 || sglS >= 1 || hasRingInMol)));
        if (!allowedOrganicP) {
            outErr = IupacResult{false, "", "Phosphorus-containing groups other than phosphine and phosphonic acid are not supported in this phase."};
            return false;
        }
    }
    return true;
}

bool atomInAnySSSRRing(int mol, int indigoIdx) {
    bool inRing = false;
    int sIt = indigoIterateSSSR(mol);
    if (sIt >= 0) {
        int sm = 0;
        while (!inRing && (sm = indigoNext(sIt)) != 0) {
            int aIt = indigoIterateAtoms(sm);
            if (aIt >= 0) {
                int ah = 0;
                while ((ah = indigoNext(aIt)) != 0) {
                    if (indigoIndex(ah) == indigoIdx) inRing = true;
                    indigoFree(ah);
                    if (inRing) break;
                }
                indigoFree(aIt);
            }
            indigoFree(sm);
        }
        indigoFree(sIt);
    }
    return inRing;
}

bool classifyArsenicAntimonyBoronNode(int mol, const Graph &g, size_t i,
                                      HeteroClassificationState &het,
                                      std::optional<IupacResult> &outErr) {
    const GraphNode &node = g.nodes[i];
    const int z = node.atomicNumber;
    const int idx = static_cast<int>(i);

    if (z == 33) {
        if (hasAromaticBond(node)) return true;
        int sglC = 0, dblO = 0, sglO_OH = 0;
        std::vector<int> cNeighbors, halogens;
        for (size_t j = 0; j < node.neighbors.size(); ++j) {
            int nei = node.neighbors[j], order = node.bondOrders[j], nZ = g.nodes[nei].atomicNumber;
            if (nZ == 6 && order == 1) { sglC++; cNeighbors.push_back(nei); }
            else if (nZ == 8 && order == 2) dblO++;
            else if (nZ == 8 && order == 1 && (g.nodes[nei].totalH >= 1 || g.nodes[nei].neighbors.size() == 1)) sglO_OH++;
            else if (isHalogenZLocal(nZ) && order == 1) halogens.push_back(nei);
        }
        if (sglC == 1 && dblO == 1 && sglO_OH == 2 && node.neighbors.size() == 4) {
            het.carbonArsonicAcid[cNeighbors[0]] = idx;
        } else if (sglC == 1 && dblO == 1 && halogens.size() == 2 && node.neighbors.size() == 4 &&
                   g.nodes[halogens[0]].atomicNumber == g.nodes[halogens[1]].atomicNumber) {
            het.carbonArsonicDihalide[cNeighbors[0]] = idx;
            het.arsonicDihalideZ[cNeighbors[0]] = g.nodes[halogens[0]].atomicNumber;
        } else if (sglC == 2 && dblO == 1 && sglO_OH == 1 && node.neighbors.size() == 4) {
            het.carbonArsinicAcid[cNeighbors[0]] = idx;
            het.carbonArsinicAcid[cNeighbors[1]] = idx;
        } else {
            outErr = IupacResult{false, "", "Arsenic-containing groups other than arsonic and arsinic acids are not supported in this phase."};
            return false;
        }
        return true;
    }

    if (z == 51) {
        if (hasAromaticBond(node)) return true;
        int sglC = 0, dblO = 0, sglO_OH = 0;
        std::vector<int> cNeighbors;
        for (size_t j = 0; j < node.neighbors.size(); ++j) {
            int nei = node.neighbors[j], order = node.bondOrders[j], nZ = g.nodes[nei].atomicNumber;
            if (nZ == 6 && order == 1) { sglC++; cNeighbors.push_back(nei); }
            else if (nZ == 8 && order == 2) dblO++;
            else if (nZ == 8 && order == 1 && (g.nodes[nei].totalH >= 1 || g.nodes[nei].neighbors.size() == 1)) sglO_OH++;
        }
        if (sglC == 1 && dblO == 1 && sglO_OH == 2 && node.neighbors.size() == 4) {
            het.carbonStibonicAcid[cNeighbors[0]] = idx;
        } else if (sglC == 2 && dblO == 1 && sglO_OH == 1 && node.neighbors.size() == 4) {
            het.carbonStibinicAcid[cNeighbors[0]] = idx;
            het.carbonStibinicAcid[cNeighbors[1]] = idx;
        } else {
            outErr = IupacResult{false, "", "Antimony-containing groups other than stibonic and stibinic acids are not supported in this phase."};
            return false;
        }
        return true;
    }

    if (node.neighbors.size() == 3 && atomInAnySSSRRing(mol, node.indigoIdx)) return true;
    int sglC = 0, sglO_OH = 0;
    std::vector<int> cNeighbors, halogens;
    for (size_t j = 0; j < node.neighbors.size(); ++j) {
        int nei = node.neighbors[j], order = node.bondOrders[j], nZ = g.nodes[nei].atomicNumber;
        if (nZ == 6 && order == 1) { sglC++; cNeighbors.push_back(nei); }
        else if (nZ == 8 && order == 1 && (g.nodes[nei].totalH >= 1 || g.nodes[nei].neighbors.size() == 1)) sglO_OH++;
        else if (isHalogenZLocal(nZ) && order == 1) halogens.push_back(nei);
    }
    if (sglC == 1 && sglO_OH == 2 && node.neighbors.size() == 3) {
        het.carbonBoronicAcid[cNeighbors[0]] = idx;
    } else if ((sglC + halogens.size()) == 2 && sglO_OH == 1 && node.neighbors.size() == 3) {
        for (int c : cNeighbors) het.carbonBorinicAcid[c] = idx;
        het.allBorinicAcids.insert(idx);
    } else if (isDialkoxyboranylBoron(g, idx, -1, {})) {
        // Dialkoxyboranyl substituent
    } else {
        outErr = IupacResult{false, "", "Boron-containing groups other than boronic and borinic acids are not supported in this phase."};
        return false;
    }
    return true;
}

void classifyHeavyChalcogenNode(const Graph &g, size_t i, HeteroClassificationState &het) {
    const GraphNode &node = g.nodes[i];
    const int targetZ = node.atomicNumber;
    const int idx = static_cast<int>(i);
    int sglC = 0, dblO = 0, sglSelf = 0;
    std::vector<int> cNeighbors;
    for (size_t j = 0; j < node.neighbors.size(); ++j) {
        int nei = node.neighbors[j], order = node.bondOrders[j], nZ = g.nodes[nei].atomicNumber;
        if (nZ == 6 && order == 1) { sglC++; cNeighbors.push_back(nei); }
        else if (nZ == 8 && order == 2) dblO++;
        else if (nZ == targetZ && order == 1) sglSelf++;
    }
    if (targetZ == 34) {
        if (sglC == 1 && node.neighbors.size() == 1 && node.totalH >= 1) het.carbonSelenol[cNeighbors[0]] = idx;
        else if (sglC == 2 && node.neighbors.size() == 2 && !isChalcogenocyanateChalcogen(g, idx, -1)) het.selenoetherSeleniums.insert(idx);
        else if (dblO == 1 && sglC == 2 && node.neighbors.size() == 3) het.selenoxideSeleniums.insert(idx);
        else if (dblO == 2 && sglC == 2 && node.neighbors.size() == 4) het.selenoneSeleniums.insert(idx);
        else if (sglSelf == 1 && sglC == 1 && dblO == 0 && node.neighbors.size() == 2 &&
                 hasDivalentCarbonChalcogenPartner(g, idx, 34)) het.diselenideSeleniums.insert(idx);
    } else {
        if (sglC == 1 && node.neighbors.size() == 1 && node.totalH >= 1) het.carbonTellurol[cNeighbors[0]] = idx;
        else if (sglC == 2 && node.neighbors.size() == 2 && !isChalcogenocyanateChalcogen(g, idx, -1)) het.telluroetherTelluriums.insert(idx);
        else if (dblO == 1 && sglC == 2 && node.neighbors.size() == 3) het.telluroxideTelluriums.insert(idx);
        else if (dblO == 2 && sglC == 2 && node.neighbors.size() == 4) het.telluroneTelluriums.insert(idx);
        else if (sglSelf == 1 && sglC == 1 && dblO == 0 && node.neighbors.size() == 2 &&
                 hasDivalentCarbonChalcogenPartner(g, idx, 52)) het.ditellurideTelluriums.insert(idx);
    }
}

void pruneRingSulfonamides(const Graph &g, const std::set<int> &allSSSRNodes, std::map<int, int> &sulfMap) {
    for (auto it = sulfMap.begin(); it != sulfMap.end(); ) {
        int sNode = it->second;
        bool inOrOnRingN = (allSSSRNodes.count(sNode) > 0);
        if (!inOrOnRingN) {
            for (size_t k = 0; k < g.nodes[sNode].neighbors.size(); ++k) {
                int nei = g.nodes[sNode].neighbors[k];
                if (g.nodes[nei].atomicNumber == 7 && g.nodes[sNode].bondOrders[k] == 1 && allSSSRNodes.count(nei)) {
                    inOrOnRingN = true;
                    break;
                }
            }
        }
        if (inOrOnRingN) it = sulfMap.erase(it);
        else ++it;
    }
}

} // namespace

std::optional<IupacResult> iupacClassifyHeteroatomsAndRings(int mol, int ringCount, const Graph &g,
                                                            const IntIntMap &indigoToGraphIdx,
                                                            HeteroClassificationState &het) {
    std::optional<IupacResult> err;
    for (size_t i = 0; i < g.nodes.size(); ++i) {
        const int z = g.nodes[i].atomicNumber;
        if (z == 16) {
            if (!classifySulfurNode(g, i, het, err)) return err;
        } else if (z == 7) {
            classifyAzideNitrogenNode(g, i, het);
        } else if (z == 15) {
            if (!classifyPhosphorusNode(mol, g, i, het, err)) return err;
        } else if (z == 33 || z == 51 || z == 5) {
            if (!classifyArsenicAntimonyBoronNode(mol, g, i, het, err)) return err;
        } else if (z == 34 || z == 52) {
            classifyHeavyChalcogenNode(g, i, het);
        }
    }

    if (ringCount > 0) {
        het.allSSSRRings = iupacCollectLocalSSSRRings(mol, indigoToGraphIdx);
        for (const auto &rNodes : het.allSSSRRings) {
            het.allSSSRNodes.insert(rNodes.begin(), rNodes.end());
        }
    }

    if (!het.allSSSRNodes.empty()) {
        pruneRingSulfonamides(g, het.allSSSRNodes, het.carbonSulfonamide);
        pruneRingSulfonamides(g, het.allSSSRNodes, het.carbonSulfinamide);
    }

    het.twoRingsAreDisjoint = false;
    if (ringCount == 2 && het.allSSSRRings.size() == 2) {
        const std::set<int> &ring1Nodes = het.allSSSRRings[0];
        const std::set<int> &ring2Nodes = het.allSSSRRings[1];
        bool shareAtoms = false;
        for (int n : ring1Nodes) {
            if (ring2Nodes.count(n)) { shareAtoms = true; break; }
        }
        bool directlyBonded = false;
        if (!shareAtoms) {
            for (int g1 : ring1Nodes) {
                for (int g2 : ring2Nodes) {
                    if (std::find(g.nodes[g1].neighbors.begin(), g.nodes[g1].neighbors.end(), g2) !=
                        g.nodes[g1].neighbors.end()) {
                        directlyBonded = true;
                        break;
                    }
                }
                if (directlyBonded) break;
            }
        }
        het.twoRingsAreDisjoint = !shareAtoms && !directlyBonded;
    }

    return std::nullopt;
}

} // namespace iupac_core
