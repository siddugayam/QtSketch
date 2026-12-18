#include "IupacCoreInternal.h"
#include "IupacSpecialtyFunctionalNamer.h"
#include "indigo.h"
#include "indigo-inchi.h"
#include <cstring>
#include <cctype>

namespace iupac_core {

QString getInchiKeyForMol(int mol) {
    const char* inchi = indigoInchiGetInchi(mol);
    if (inchi && strlen(inchi) > 0) {
        // Must copy InChI string to QString first, as the pointer from indigoInchiGetInchi
        // may point to a buffer that gets overwritten by subsequent Indigo calls
        QString inchiQt = QString::fromUtf8(inchi);
        QByteArray inchiBa = inchiQt.toUtf8();
        const char* inchikey = indigoInchiGetInchiKey(inchiBa.constData());
        if (inchikey && strlen(inchikey) > 0) {
            return QString(inchikey);
        }
    }
    return QString();
}

QString halogenPrefix(int z) {
    switch (z) {
        case 9:  return "fluoro";
        case 17: return "chloro";
        case 35: return "bromo";
        case 53: return "iodo";
        default: return "";
    }
}

// Halogen suffix lookup
QString halogenSuffixWord(int z) {
    switch (z) {
        case 9:  return "fluoride";
        case 17: return "chloride";
        case 35: return "bromide";
        case 53: return "iodide";
        default: return "";
    }
}

// Structural check for an isocyanate/isothiocyanate nitrogen (N=C=O or
// N=C=S) singly bonded to `fromCarbon`, independent of any precomputed map
// so it works the same in every duplicated classification region.

int isocyanateTerminalChalcogenZ(int nNode, int fromCarbon, const Graph &g) {
    const GraphNode &n = g.nodes[nNode];
    if (n.atomicNumber != 7 || n.totalH != 0 || n.neighbors.size() != 2) return 0;
    for (size_t k = 0; k < n.neighbors.size(); ++k) {
        int nn = n.neighbors[k];
        if (nn == fromCarbon || n.bondOrders[k] != 2 || g.nodes[nn].atomicNumber != 6) continue;
        const GraphNode &isoC = g.nodes[nn];
        if (isoC.neighbors.size() != 2) continue;
        for (size_t m = 0; m < isoC.neighbors.size(); ++m) {
            int isoNei = isoC.neighbors[m];
            int isoZ = g.nodes[isoNei].atomicNumber;
            if ((isoZ == 8 || isoZ == 16) && isoC.bondOrders[m] == 2 && g.nodes[isoNei].neighbors.size() == 1) {
                return isoZ;
            }
        }
    }
    return 0;
}

bool isIsocyanateNitrogen(int nNode, int fromCarbon, const Graph &g) {
    return isocyanateTerminalChalcogenZ(nNode, fromCarbon, g) != 0;
}

QString isocyanateSubstituentPrefix(int nNode, int fromCarbon, const Graph &g) {
    int tz = isocyanateTerminalChalcogenZ(nNode, fromCarbon, g);
    if (tz == 8) return QStringLiteral("isocyanato");
    if (tz == 16) return QStringLiteral("isothiocyanato");
    return QString();
}




// Structural check for a nitroso nitrogen (-N=O) singly bonded to `fromCarbon`
bool isNitrosoNitrogen(int nNode, int fromCarbon, const Graph &g) {
    const GraphNode &n = g.nodes[nNode];
    if (n.atomicNumber != 7 || n.totalH != 0 || n.neighbors.size() != 2) return false;
    for (size_t k = 0; k < n.neighbors.size(); ++k) {
        int nn = n.neighbors[k];
        if (nn == fromCarbon) continue;
        if (g.nodes[nn].atomicNumber == 8 && n.bondOrders[k] == 2 && g.nodes[nn].neighbors.size() == 1) {
            return true;
        }
    }
    return false;
}

// Structural check for an azide nitrogen (-N=N=N, terminal charges not checked)
// singly bonded to `fromNode`. Mirrors the carbonAzide pre-scan detection.
bool isAzideNitrogen(int nNode, int fromNode, const Graph &g) {
    const GraphNode &n = g.nodes[nNode];
    if (n.totalH != 0 || n.neighbors.size() != 2) return false;
    int midN = -1;
    for (size_t j = 0; j < n.neighbors.size(); ++j) {
        int nei = n.neighbors[j];
        if (nei != fromNode && g.nodes[nei].atomicNumber == 7 && n.bondOrders[j] == 2) {
            midN = nei;
        }
    }
    if (midN == -1 || g.nodes[midN].totalH != 0 || g.nodes[midN].neighbors.size() != 2) return false;
    const GraphNode &mNode = g.nodes[midN];
    int termN = -1;
    for (size_t k = 0; k < mNode.neighbors.size(); ++k) {
        int mNei = mNode.neighbors[k];
        if (mNei != nNode && g.nodes[mNei].atomicNumber == 7 && mNode.bondOrders[k] == 2) {
            termN = mNei;
        }
    }
    return termN != -1 && g.nodes[termN].neighbors.size() == 1 && g.nodes[termN].totalH == 0;
}

// Structural check for a nitro nitrogen (-NO2) singly bonded to `fromCarbon`
bool isNitroNitrogen(int nNode, int fromCarbon, const Graph &g) {
    const GraphNode &n = g.nodes[nNode];
    if (n.atomicNumber != 7 || n.totalH != 0 || n.neighbors.size() != 3) return false;
    int oxygenCount = 0;
    for (size_t k = 0; k < n.neighbors.size(); ++k) {
        int nn = n.neighbors[k];
        if (nn != fromCarbon && g.nodes[nn].atomicNumber == 8 && g.nodes[nn].neighbors.size() == 1) {
            oxygenCount++;
        }
    }
    return oxygenCount == 2;
}

// Structural check for an unsubstituted hydrazinyl nitrogen (-NH-NH2) singly bonded to `fromNode`
bool isHydrazinylNitrogen(int nNode, int fromNode, const Graph &g) {
    const GraphNode &n = g.nodes[nNode];
    if (n.atomicNumber != 7 || n.neighbors.size() != 2) return false;
    for (size_t k = 0; k < n.neighbors.size(); ++k) {
        int nn = n.neighbors[k];
        if (nn == fromNode) continue;
        const GraphNode &nNei = g.nodes[nn];
        if (nNei.atomicNumber == 7 && nNei.totalH == 2 && nNei.neighbors.size() == 1) {
            return true;
        }
    }
    return false;
}

// Structural check for an azo nitrogen (R-N=N-R') singly bonded to `fromCarbon`.
// Both R and R' must be attached via carbon atoms.
bool isAzoNitrogen(int nNode, int fromCarbon, const Graph &g) {
    const GraphNode &n = g.nodes[nNode];
    if (n.atomicNumber != 7 || n.totalH != 0 || n.neighbors.size() != 2) return false;
    for (size_t k = 0; k < n.neighbors.size(); ++k) {
        int nn = n.neighbors[k];
        if (nn == fromCarbon) continue;
        if (g.nodes[nn].atomicNumber == 7 && n.bondOrders[k] == 2) {
            const GraphNode &farN = g.nodes[nn];
            if (farN.totalH != 0 || farN.neighbors.size() != 2) return false;
            for (size_t m = 0; m < farN.neighbors.size(); ++m) {
                int farNei = farN.neighbors[m];
                if (farNei == nNode) continue;
                if (g.nodes[farNei].atomicNumber == 6 && farN.bondOrders[m] == 1) {
                    return true;
                }
            }
        }
    }
    return false;
}

// Returns true if this is an acyl cyanide (explicitly out of scope for pseudohalide naming)
bool isAcylCyanide(int i, const Graph &g) {
    const GraphNode &node = g.nodes[i];
    for (size_t j = 0; j < node.neighbors.size(); ++j) {
        int nei = node.neighbors[j];
        int nZ = g.nodes[nei].atomicNumber;
        int order = node.bondOrders[j];

        // Acyl cyanide: -C(=O)-C#N (nitrile carbon attached via a C-C bond,
        // with no other heavy-atom substituents on that nitrile carbon).
        if (nZ == 6 && order == 1) {
            const GraphNode &neiNode = g.nodes[nei];
            int tripleNCount = 0;
            int otherHeavyAtoms = 0;
            for (size_t k = 0; k < neiNode.neighbors.size(); ++k) {
                int nn = neiNode.neighbors[k];
                if (g.nodes[nn].atomicNumber == 7 && neiNode.bondOrders[k] == 3) {
                    tripleNCount++;
                } else if (nn != i && g.nodes[nn].atomicNumber > 1) {
                    otherHeavyAtoms++;
                }
            }
            if (tripleNCount == 1 && otherHeavyAtoms == 0) return true;
        }
    }
    return false;
}

// Safety guard for the carbamate-ester branch namer: nameBranchGraph has a
// real, pre-existing bug (confirmed live, unrelated to any carbamate-specific
// code -- reproduces on a plain, unrelated acid-substituted cyclohexyl branch
// with no carbamate involved at all) where a branch that itself contains
// another ester or carboxylic-acid-like C(=O)-O group gets silently
// misrendered as something chemically different (an ester rendered as a
// plain ether-alcohol; an acid rendered as a gem-diol) instead of being
// named correctly or failing cleanly. Reject rather than trust the branch
// name whenever this shape is present, so a real molecule (GABAPENTIN
// ENACARBIL, confirmed via the FDA-drug sweep) gets an honest rejection
// instead of a confidently wrong name.
bool branchContainsEmbeddedAcylOxy(const Graph &g, int startNode, int fromNode) {
    std::vector<int> stack = {startNode};
    std::vector<bool> visited(g.nodes.size(), false);
    visited[startNode] = true;
    if (fromNode >= 0 && fromNode < static_cast<int>(visited.size())) visited[fromNode] = true;
    while (!stack.empty()) {
        int cur = stack.back(); stack.pop_back();
        const GraphNode &node = g.nodes[cur];
        if (node.atomicNumber == 6) {
            bool hasDoubleO = false, hasSingleO = false;
            for (size_t j = 0; j < node.neighbors.size(); ++j) {
                int nei = node.neighbors[j];
                if (g.nodes[nei].atomicNumber == 8) {
                    if (node.bondOrders[j] == 2) hasDoubleO = true;
                    else if (node.bondOrders[j] == 1) hasSingleO = true;
                }
            }
            if (hasDoubleO && hasSingleO) return true;
        }
        for (int nei : node.neighbors) {
            if (nei >= 0 && nei < static_cast<int>(visited.size()) && !visited[nei] && g.nodes[nei].atomicNumber > 1) {
                visited[nei] = true;
                stack.push_back(nei);
            }
        }
    }
    return false;
}

bool isPeroxyCarboxylicAcid(int i, const Graph &g) {
    const GraphNode &node = g.nodes[i];
    for (size_t j = 0; j < node.neighbors.size(); ++j) {
        int nei = node.neighbors[j];
        if (g.nodes[nei].atomicNumber == 8 && node.bondOrders[j] == 1) {
            const GraphNode &oNode = g.nodes[nei];
            if (oNode.neighbors.size() == 2) {
                for (size_t k = 0; k < oNode.neighbors.size(); ++k) {
                    int oNei = oNode.neighbors[k];
                    if (oNei != i && g.nodes[oNei].atomicNumber == 8 && oNode.bondOrders[k] == 1) {
                        const GraphNode &peroxyONode = g.nodes[oNei];
                        if (peroxyONode.totalH >= 1 || peroxyONode.neighbors.size() == 1) {
                            return true;
                        }
                    }
                }
            }
        }
    }
    return false;
}

bool isPlainBenzeneRing(int mol, const Graph &g, const std::map<int, int> &indigoToGraphIdx, int alkylRoot, int sO) {
    if (alkylRoot < 0 || alkylRoot >= static_cast<int>(g.nodes.size())) return false;
    if (g.nodes[alkylRoot].atomicNumber != 6) return false;

    int sssrIter = indigoIterateSSSR(mol);
    if (sssrIter < 0) return false;

    bool found = false;
    int subMol = 0;
    while ((subMol = indigoNext(sssrIter)) != 0) {
        std::set<int> ringIndigoIndices;
        int ringAtomIter = indigoIterateAtoms(subMol);
        if (ringAtomIter >= 0) {
            int atomHandle = 0;
            while ((atomHandle = indigoNext(ringAtomIter)) != 0) {
                ringIndigoIndices.insert(indigoIndex(atomHandle));
                indigoFree(atomHandle);
            }
            indigoFree(ringAtomIter);
        }
        indigoFree(subMol);

        if (found) continue;

        if (ringIndigoIndices.size() == 6) {
            std::set<int> candidateRingNodes;
            std::vector<int> ringHeteroNodes;
            bool validNodes = true;
            for (int idx : ringIndigoIndices) {
                if (indigoToGraphIdx.count(idx)) {
                    int gIdx = indigoToGraphIdx.at(idx);
                    candidateRingNodes.insert(gIdx);
                    if (g.nodes[gIdx].atomicNumber != 6) {
                        ringHeteroNodes.push_back(gIdx);
                    }
                } else {
                    validNodes = false;
                }
            }

            if (validNodes && candidateRingNodes.size() == 6 && candidateRingNodes.count(alkylRoot) > 0) {
                if (ringHeteroNodes.empty()) {
                    bool allAromatic = true;
                    bool allSingle = true;
                    bool hasDouble = false;
                    bool hasTriple = false;

                    for (const auto &gb : g.bonds) {
                        if (candidateRingNodes.count(gb.u) && candidateRingNodes.count(gb.v)) {
                            if (gb.order != 4) allAromatic = false;
                            if (gb.order != 1) allSingle = false;
                            if (gb.order == 2) hasDouble = true;
                            if (gb.order == 3) hasTriple = true;
                        }
                    }

                    bool isBenzene = (!hasTriple) && (allAromatic || (!allSingle && !hasDouble));
                    if (isBenzene) {
                        int nodesWithExo = 0;
                        bool validSubstituent = true;

                        for (int rNode : candidateRingNodes) {
                            int exoCount = 0;
                            for (size_t j = 0; j < g.nodes[rNode].neighbors.size(); ++j) {
                                int nei = g.nodes[rNode].neighbors[j];
                                if (!candidateRingNodes.count(nei)) {
                                    exoCount++;
                                    if (rNode == alkylRoot && nei == sO && g.nodes[rNode].bondOrders[j] == 1) {
                                        // attached to oxygen of ester
                                    } else {
                                        validSubstituent = false;
                                    }
                                }
                            }
                            if (exoCount > 1) {
                                validSubstituent = false;
                            } else if (exoCount == 1) {
                                nodesWithExo++;
                            }
                        }

                        if (validSubstituent && nodesWithExo == 1) {
                            found = true;
                        }
                    }
                }
            }
        }
    }
    indigoFree(sssrIter);
    return found;
}

} // namespace iupac_core
