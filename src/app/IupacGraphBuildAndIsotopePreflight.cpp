#include "IupacCoreInternal.h"
#include "IupacChargedNamer.h"
#include "IupacIsotopeNamer.h"
#include "IupacNamer.h"
#include "IupacSection4Namer.h"
#include "indigo.h"
#include <QStringList>
#include <algorithm>
#include <tuple>
#include <vector>

namespace iupac_core {

namespace {

using IsotopeEntry = std::tuple<int, int, int>;

bool isSupportedMainElement(int z) {
    return z == 6 || z == 7 || z == 8 || z == 16 || z == 15 || z == 33 || z == 51 || z == 5 ||
           z == 9 || z == 17 || z == 35 || z == 53 || z == 34 || z == 52 ||
           z == 3 || z == 11 || z == 19 || z == 12 || z == 20 || z == 80;
}

bool molContainsCarbon(int mol) {
    bool hasCarbon = false;
    int cCheckIt = indigoIterateAtoms(mol);
    if (cCheckIt >= 0) {
        int ca = 0;
        while ((ca = indigoNext(cCheckIt)) != 0) {
            if (indigoAtomicNumber(ca) == 6) {
                hasCarbon = true;
                indigoFree(ca);
                break;
            }
            indigoFree(ca);
        }
        indigoFree(cCheckIt);
    }
    return hasCarbon;
}

struct AtomScanResult {
    std::vector<int> heavyAtomIndices;
    IntIntMap explicitHCounts;
    std::vector<IsotopeEntry> isotopeLabeledAtoms;
    std::optional<IupacResult> error;
};

void scanAtomsAndIsotopes(int mol, AtomScanResult &out) {
    int atomIter = indigoIterateAtoms(mol);
    if (atomIter < 0) {
        out.error = IupacResult{false, "", "Failed to iterate molecule atoms."};
        return;
    }

    int atomHandle = 0;
    while ((atomHandle = indigoNext(atomIter)) != 0) {
        int idx = indigoIndex(atomHandle);

        int charge = 0;
        if (indigoGetCharge(atomHandle, &charge) == 1 && charge != 0 && !isExemptDipolarChargeAtom(atomHandle)) {
            indigoFree(atomHandle);
            indigoFree(atomIter);
            out.error = IupacResult{false, "", "Charged atoms are not supported in Phase 1."};
            return;
        }

        int rad = 0;
        if (indigoGetRadicalElectrons(atomHandle, &rad) == 1 && rad > 0) {
            indigoFree(atomHandle);
            indigoFree(atomIter);
            out.error = IupacResult{false, "", "Radicals are not supported in Phase 1."};
            return;
        }

        int iso = indigoIsotope(atomHandle);
        int z = indigoAtomicNumber(atomHandle);
        if (iso > 0) out.isotopeLabeledAtoms.emplace_back(idx, iso, z);

        if (z == 0) {
            indigoFree(atomHandle);
            indigoFree(atomIter);
            out.error = IupacResult{false, "", "Pseudoatoms and R-sites are not supported in Phase 1."};
            return;
        }

        if (z == 1) {
            int neiIter = indigoIterateNeighbors(atomHandle);
            if (neiIter >= 0) {
                int nei = 0;
                while ((nei = indigoNext(neiIter)) != 0) {
                    out.explicitHCounts[indigoIndex(nei)]++;
                    indigoFree(nei);
                }
                indigoFree(neiIter);
            }
        } else if (isSupportedMainElement(z)) {
            out.heavyAtomIndices.push_back(idx);
        } else if ((z == 14 || z == 32 || z == 50) && molContainsCarbon(mol)) {
            out.heavyAtomIndices.push_back(idx);
        } else {
            indigoFree(atomHandle);
            indigoFree(atomIter);
            out.error = IupacResult{false, "", QString("Unsupported element (Z=%1) for Phase 1.").arg(z)};
            return;
        }
        indigoFree(atomHandle);
    }
    indigoFree(atomIter);
}

int countElementOccurrences(int mol, int targetZ) {
    int elementCount = 0;
    int atomCountIter = indigoIterateAtoms(mol);
    if (atomCountIter >= 0) {
        int a = 0;
        while ((a = indigoNext(atomCountIter)) != 0) {
            if (a == -1) break;
            int z = indigoAtomicNumber(a);
            if (z == targetZ) elementCount++;
            if (targetZ == 1 && z > 1) {
                int impH = indigoCountImplicitHydrogens(a);
                if (impH < 0) {
                    indigoCanonicalSmiles(mol);
                    impH = indigoCountImplicitHydrogens(a);
                    if (impH < 0) impH = 0;
                }
                if (impH > 0) elementCount += impH;
            }
            indigoFree(a);
        }
        indigoFree(atomCountIter);
    }
    return elementCount;
}

bool isotopeWordMatches(int z, const QString &w) {
    const QString lw = w.toLower();
    switch (z) {
        case  9: return lw.contains("fluoro");
        case 17: return lw.contains("chloro");
        case 35: return lw.contains("bromo");
        case 53: return lw.contains("iodo");
        case 34: return lw.contains("selan") || lw.contains("selen");
        case 16: return lw.contains("sulf") || lw.contains("thi");
        case 15: return lw.contains("phosph");
        case  5: return lw.contains("bor");
        case 33: return lw.contains("ars");
        case 51: return lw.contains("stib");
        default: return false;
    }
}

IupacResult handleSingleIsotope(int mol, const IsotopeEntry &entry) {
    int clonedMol = indigoClone(mol);
    if (clonedMol < 0) return {false, "", "Failed to clone molecule for isotope handling."};

    int labeledAtomIdx = std::get<0>(entry);
    int isotopeValue = std::get<1>(entry);
    int atomicNumber = std::get<2>(entry);
    int labeledAtomHandle = indigoGetAtom(clonedMol, labeledAtomIdx);
    if (labeledAtomHandle < 0) {
        indigoFree(clonedMol);
        return {false, "", "Failed to get atom for isotope reset."};
    }

    if (indigoSetIsotope(labeledAtomHandle, 0) != 1) {
        indigoFree(labeledAtomHandle);
        indigoFree(clonedMol);
        return {false, "", "Failed to reset isotope."};
    }
    indigoFree(labeledAtomHandle);

    if (!iupacIsotopeStrippingPreservesStereo(mol, clonedMol)) {
        indigoFree(clonedMol);
        return {false, "", "Isotope-dependent stereochemistry is not supported in this phase."};
    }

    IupacResult strippedResult = IupacNamer::generateName(clonedMol);
    indigoFree(clonedMol);
    if (!strippedResult.success) return strippedResult;

    QString baseName = strippedResult.name;
    QString elementSymbol = isotopeElementSymbol(atomicNumber);
    if (elementSymbol.isEmpty()) {
        return {false, "", QString("Unsupported element (Z=%1) for isotopic labeling.").arg(atomicNumber)};
    }
    QString isotopeDescriptor = QString("[%1%2]").arg(isotopeValue).arg(elementSymbol);

    if (countElementOccurrences(mol, atomicNumber) > 1) {
        return {false, "", "Isotopic labeling requiring a locant on a multi-atom parent is not yet supported in this phase."};
    }

    QString inlined = insertUniqueHeteroatomIsotopeDescriptor(baseName, atomicNumber, isotopeDescriptor);
    if (!inlined.isEmpty()) return {true, inlined, ""};
    if (!baseName.contains(' ')) return {true, isotopeDescriptor + baseName, ""};

    QStringList words = baseName.split(' ');
    if (words.size() == 2 && words[1] == QLatin1String("acid")) {
        return {true, isotopeDescriptor + baseName, ""};
    }

    int matchIdx = -1;
    int matchCount = 0;
    for (int wi = 0; wi < words.size(); ++wi) {
        if (isotopeWordMatches(atomicNumber, words[wi])) {
            matchIdx = wi;
            matchCount++;
        }
    }
    if (matchCount == 1 && matchIdx >= 0) {
        words[matchIdx] = isotopeDescriptor + words[matchIdx];
        return {true, words.join(' '), ""};
    }
    return {false, "", "Isotopic labeling with multi-word names is not yet supported."};
}

IupacResult handleMultipleIsotopes(int mol, const std::vector<IsotopeEntry> &entries) {
    const bool allDeuterium = std::all_of(entries.begin(), entries.end(), [](const IsotopeEntry &entry) {
        return std::get<2>(entry) == 1 && std::get<1>(entry) == 2;
    });
    if (allDeuterium) {
        int clonedMol = indigoClone(mol);
        if (clonedMol >= 0) {
            bool resetOk = true;
            for (const auto &entry : entries) {
                int labeledAtomHandle = indigoGetAtom(clonedMol, std::get<0>(entry));
                if (labeledAtomHandle < 0 || indigoSetIsotope(labeledAtomHandle, 0) != 1) {
                    if (labeledAtomHandle >= 0) indigoFree(labeledAtomHandle);
                    resetOk = false;
                    break;
                }
                indigoFree(labeledAtomHandle);
            }
            if (resetOk) {
                if (!iupacIsotopeStrippingPreservesStereo(mol, clonedMol)) {
                    indigoFree(clonedMol);
                    return {false, "", "Isotope-dependent stereochemistry is not supported in this phase."};
                }
                indigoFoldHydrogens(clonedMol);
                compactIndigoMol(clonedMol);
                IupacResult strippedResult = IupacNamer::generateName(clonedMol);
                indigoFree(clonedMol);
                if (!strippedResult.success) return strippedResult;

                QString baseName = strippedResult.name;
                QString dFmt = tryFormatDeuteratedSubstituentName(mol, entries, baseName);
                if (!dFmt.isEmpty()) return {true, dFmt, ""};
                const QStringList words = baseName.split(' ');
                const bool oneWord = (words.size() == 1);
                const bool twoWordAcid = (words.size() == 2 && words[1] == QLatin1String("acid"));
                if ((oneWord || twoWordAcid) && !baseName.isEmpty() && baseName[0].isLetter()) {
                    int hBearingCarbons = 0, carbonTotalH = 0;
                    bool hasNonCarbonD = false, scanOk = true;
                    const int it = indigoIterateAtoms(mol);
                    if (it < 0) { scanOk = false; }
                    else {
                        int ah = 0;
                        while ((ah = indigoNext(it)) > 0) {
                            const int z = indigoAtomicNumber(ah);
                            if (z != 1) {
                                int implicitH = indigoCountImplicitHydrogens(ah);
                                if (implicitH < 0) {
                                    indigoCanonicalSmiles(mol);
                                    implicitH = indigoCountImplicitHydrogens(ah);
                                }
                                if (implicitH < 0) scanOk = false;
                                int totH = std::max(0, implicitH);
                                const int nIt = indigoIterateNeighbors(ah);
                                if (nIt >= 0) {
                                    int nb = 0;
                                    while ((nb = indigoNext(nIt)) > 0) {
                                        if (indigoAtomicNumber(nb) == 1) {
                                            ++totH;
                                            if (z != 6 && indigoIsotope(nb) == 2) hasNonCarbonD = true;
                                        }
                                        indigoFree(nb);
                                    }
                                    if (nb < 0) scanOk = false;
                                    indigoFree(nIt);
                                } else {
                                    scanOk = false;
                                }
                                if (totH > 0 && z == 6) {
                                    ++hBearingCarbons;
                                    carbonTotalH += totH;
                                }
                            }
                            indigoFree(ah);
                        }
                        if (ah < 0) scanOk = false;
                        indigoFree(it);
                    }
                    const int dInt = static_cast<int>(entries.size());
                    const bool unambiguous = scanOk && !hasNonCarbonD && carbonTotalH > 0 &&
                        (hBearingCarbons == 1 || dInt == carbonTotalH);
                    if (unambiguous) return {true, QString("[2H%1]").arg(entries.size()) + baseName, ""};
                }
            } else {
                indigoFree(clonedMol);
            }
        }
    }
    return {false, "", "Isotopic labeling is not supported in Phase 1."};
}

std::optional<IupacResult> checkCumulatedDoubleBonds(const Graph &g) {
    for (size_t i = 0; i < g.nodes.size(); ++i) {
        if (g.nodes[i].atomicNumber != 6) continue;
        int dblCarbonNeiCount = 0;
        std::vector<int> dblNeis;
        for (size_t j = 0; j < g.nodes[i].neighbors.size(); ++j) {
            if (g.nodes[i].bondOrders[j] == 2) {
                int nei = g.nodes[i].neighbors[j];
                dblNeis.push_back(nei);
                if (g.nodes[nei].atomicNumber == 6) dblCarbonNeiCount++;
            }
        }
        if (dblCarbonNeiCount >= 2) {
            return IupacResult{false, "", "Allenes and cumulated double bonds are not supported in this phase."};
        }
        if (dblNeis.size() >= 2) {
            bool isN = false, isO = false, isS = false;
            int nNode = -1, oNode = -1;
            for (int nei : dblNeis) {
                int z = g.nodes[nei].atomicNumber;
                if (z == 7) { isN = true; nNode = nei; }
                else if (z == 8) { isO = true; oNode = nei; }
                else if (z == 16) { isS = true; }
            }
            if (dblNeis.size() == 2 && isN && isS) continue;
            if (dblNeis.size() == 2 && isN && isO && nNode >= 0 && oNode >= 0 && g.nodes[oNode].neighbors.size() == 1) {
                const bool nHasOther = std::any_of(
                    g.nodes[nNode].neighbors.begin(), g.nodes[nNode].neighbors.end(),
                    [i](int nNei) { return nNei != static_cast<int>(i); });
                if (nHasOther) continue;
            }
            if (dblNeis.size() == 2 &&
                g.nodes[dblNeis[0]].atomicNumber == 7 && g.nodes[dblNeis[1]].atomicNumber == 7 &&
                g.nodes[dblNeis[0]].neighbors.size() == 2 && g.nodes[dblNeis[0]].totalH == 0 &&
                g.nodes[dblNeis[1]].neighbors.size() == 2 && g.nodes[dblNeis[1]].totalH == 0) {
                continue;
            }
            return IupacResult{false, "", "Ketenes, carbon dioxide/disulfide analogues, and other unsupported cumulated double-bond systems are not supported in this phase."};
        }
    }
    return std::nullopt;
}

} // namespace

std::optional<IupacResult> iupacBuildGraphAndIsotopePreflight(int mol, int ringCount, Graph &outGraph,
                                                              IntIntMap &outIndigoToGraphIdx) {
    AtomScanResult scan;
    scanAtomsAndIsotopes(mol, scan);
    if (scan.error) return *scan.error;

    if (!scan.isotopeLabeledAtoms.empty()) {
        if (scan.isotopeLabeledAtoms.size() == 1) {
            return handleSingleIsotope(mol, scan.isotopeLabeledAtoms[0]);
        }
        return handleMultipleIsotopes(mol, scan.isotopeLabeledAtoms);
    }

    if (scan.heavyAtomIndices.empty()) {
        return IupacResult{false, "", "No heavy atoms found in structure."};
    }

    outGraph = {};
    outIndigoToGraphIdx.clear();
    for (size_t i = 0; i < scan.heavyAtomIndices.size(); ++i) {
        int idx = scan.heavyAtomIndices[i];
        outIndigoToGraphIdx[idx] = static_cast<int>(i);

        int atomObj = indigoGetAtom(mol, idx);
        int z = indigoAtomicNumber(atomObj);
        int implicitH = indigoCountImplicitHydrogens(atomObj);
        if (implicitH < 0) {
            indigoCanonicalSmiles(mol);
            implicitH = indigoCountImplicitHydrogens(atomObj);
            if (implicitH < 0) implicitH = 0;
        }
        GraphNode node;
        node.id = static_cast<int>(i);
        node.indigoIdx = idx;
        node.atomicNumber = z;
        node.totalH = implicitH + scan.explicitHCounts[idx];
        outGraph.nodes.push_back(node);
        indigoFree(atomObj);
    }

    int bondIter = indigoIterateBonds(mol);
    if (bondIter >= 0) {
        int bondHandle = 0;
        while ((bondHandle = indigoNext(bondIter)) != 0) {
            int srcHandle = indigoSource(bondHandle);
            int dstHandle = indigoDestination(bondHandle);
            int src = indigoIndex(srcHandle);
            int dst = indigoIndex(dstHandle);
            int order = indigoBondOrder(bondHandle);
            if (outIndigoToGraphIdx.count(src) && outIndigoToGraphIdx.count(dst)) {
                int u = outIndigoToGraphIdx[src];
                int v = outIndigoToGraphIdx[dst];
                outGraph.nodes[u].neighbors.push_back(v);
                outGraph.nodes[u].bondOrders.push_back(order);
                outGraph.nodes[v].neighbors.push_back(u);
                outGraph.nodes[v].bondOrders.push_back(order);
                outGraph.bonds.push_back({u, v, order});
            }
            indigoFree(srcHandle);
            indigoFree(dstHandle);
            indigoFree(bondHandle);
        }
        indigoFree(bondIter);
    }

    IupacResult omRes;
    if (tryNameGroup12Organometallic(mol, ringCount, outGraph, outIndigoToGraphIdx, omRes)) {
        return omRes;
    }

    return checkCumulatedDoubleBonds(outGraph);
}

} // namespace iupac_core
