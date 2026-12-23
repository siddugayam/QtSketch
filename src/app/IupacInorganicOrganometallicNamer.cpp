#include "IupacSection4Namer.h"
#include "IupacOniumSaltNamer.h"
#include "indigo.h"

namespace {

QString formatSingleInorganicIon(int isoNum, const char *sym, const char *baseName) {
    return (isoNum > 0) ? QString("[%1%2]%3").arg(isoNum).arg(sym, baseName)
                        : QString::fromLatin1(baseName);
}

QString lookupMonoatomicInorganicIon(const std::map<int, int> &elementCounts,
                                     const std::map<int, int> &elementIsotope,
                                     int totalCharge) {
    auto cnt = [&](int z) {
        auto it = elementCounts.find(z);
        return it == elementCounts.end() ? 0 : it->second;
    };
    auto iso = [&](int z) {
        auto it = elementIsotope.find(z);
        return it == elementIsotope.end() ? 0 : it->second;
    };

    if (cnt(53) == 1 && totalCharge == -1) {
        if (iso(53) == 0) return QStringLiteral("iodide");
        if (iso(53) == 123) return QStringLiteral("[123I]iodide");
        if (iso(53) == 131) return QStringLiteral("[131I]iodide");
    } else if (cnt(9) == 1 && totalCharge == -1) {
        if (iso(9) == 0) return QStringLiteral("fluoride");
        if (iso(9) == 18) return QStringLiteral("[18F]fluoride");
    } else if (cnt(17) == 1 && totalCharge == -1) {
        return formatSingleInorganicIon(iso(17), "Cl", "chloride");
    } else if (cnt(35) == 1 && totalCharge == -1) {
        return formatSingleInorganicIon(iso(35), "Br", "bromide");
    } else if (cnt(8) == 1 && totalCharge == -2) {
        return formatSingleInorganicIon(iso(8), "O", "oxide");
    } else if (cnt(3) == 1 && totalCharge == 1) {
        return formatSingleInorganicIon(iso(3), "Li", "lithium(1+)");
    } else if (cnt(11) == 1 && totalCharge == 1) {
        return formatSingleInorganicIon(iso(11), "Na", "sodium(1+)");
    } else if (cnt(19) == 1 && totalCharge == 1) {
        return formatSingleInorganicIon(iso(19), "K", "potassium(1+)");
    } else if (cnt(12) == 1 && totalCharge == 2) {
        return formatSingleInorganicIon(iso(12), "Mg", "magnesium(2+)");
    } else if (cnt(20) == 1 && totalCharge == 2) {
        return formatSingleInorganicIon(iso(20), "Ca", "calcium(2+)");
    } else if (cnt(56) == 1 && totalCharge == 2) {
        return formatSingleInorganicIon(iso(56), "Ba", "barium(2+)");
    } else if (cnt(37) == 1 && totalCharge == 1 && iso(37) == 82) {
        return QStringLiteral("[82Rb]rubidium(1+)");
    } else if (cnt(38) == 1 && totalCharge == 2 && iso(38) == 89) {
        return QStringLiteral("[89Sr]strontium(2+)");
    }
    return QString();
}

bool hasStarCenterConnectivity(int mol, int centerZ, int expectedLeaves, bool forbidCenterH = true) {
    int centerMatches = 0, leafMatches = 0;
    const int it = indigoIterateAtoms(mol);
    if (it < 0) return false;
    int a = 0;
    bool ok = true;
    while ((a = indigoNext(it)) > 0) {
        const int z = indigoAtomicNumber(a);
        if (z != 1) {
            int heavyDeg = 0, expH = 0;
            const int nIt = indigoIterateNeighbors(a);
            if (nIt >= 0) {
                int nb = 0;
                while ((nb = indigoNext(nIt)) > 0) {
                    if (indigoAtomicNumber(nb) == 1) expH++;
                    else heavyDeg++;
                    indigoFree(nb);
                }
                indigoFree(nIt);
            }
            const int totH = expH + std::max(0, indigoCountImplicitHydrogens(a));
            if (z == centerZ && heavyDeg == expectedLeaves && (!forbidCenterH || totH == 0)) {
                centerMatches++;
            } else if (heavyDeg == 1) {
                leafMatches++;
            } else {
                ok = false;
            }
        }
        indigoFree(a);
    }
    indigoFree(it);
    return ok && centerMatches == 1 && leafMatches == expectedLeaves;
}

bool hasArsenicTrioxideConnectivity(int mol) {
    int asOk = 0;
    bool noPeroxide = true;
    const int it = indigoIterateAtoms(mol);
    if (it < 0) return false;
    int a = 0;
    while ((a = indigoNext(it)) > 0) {
        const int z = indigoAtomicNumber(a);
        int heavyDeg = 0;
        const int nIt = indigoIterateNeighbors(a);
        if (nIt >= 0) {
            int nb = 0;
            while ((nb = indigoNext(nIt)) > 0) {
                const int nz = indigoAtomicNumber(nb);
                if (nz != 1) heavyDeg++;
                if (z == 8 && nz == 8) noPeroxide = false;
                indigoFree(nb);
            }
            indigoFree(nIt);
        }
        if (z == 33 && heavyDeg >= 2) asOk++;
        if (z == 8 && (heavyDeg < 1 || heavyDeg > 2)) noPeroxide = false;
        indigoFree(a);
    }
    indigoFree(it);
    return noPeroxide && asOk == 2;
}

} // namespace

bool tryNameBareInorganicIonOrZeroCarbon(int mol, IupacResult &outRes) {
    bool hasCarbon = false;
    int heavyAtomCount = 0;
    int totalAtomCount = 0;
    int totalCharge = 0;
    std::map<int, int> elementCounts;
    std::map<int, int> elementIsotope;

    const int ionAtomIter = indigoIterateAtoms(mol);
    int iterStatus = 0;
    if (ionAtomIter >= 0) {
        int a = 0;
        while ((a = indigoNext(ionAtomIter)) > 0) {
            totalAtomCount++;
            const int z = indigoAtomicNumber(a);
            if (z == 6) hasCarbon = true;
            if (z != 1) {
                heavyAtomCount++;
                elementCounts[z]++;
                elementIsotope[z] = indigoIsotope(a);
            }
            int charge = 0;
            indigoGetCharge(a, &charge);
            totalCharge += charge;
            indigoFree(a);
        }
        iterStatus = a;
        indigoFree(ionAtomIter);
    }

    int totalHydrogens = 0;
    const bool hydOk = (ionAtomIter >= 0 && iterStatus == 0) && (indigoCountHydrogens(mol, &totalHydrogens) > 0);
    const int compCount = indigoCountComponents(mol);
    if (hasCarbon || heavyAtomCount < 1 || compCount != 1 || !hydOk) return false;

    auto cnt = [&](int z) {
        auto it = elementCounts.find(z);
        return it == elementCounts.end() ? 0 : it->second;
    };
    auto iso = [&](int z) {
        auto it = elementIsotope.find(z);
        return it == elementIsotope.end() ? 0 : it->second;
    };

    const int F = 9, Cl = 17, O = 8, N = 7, P = 15, S = 16, As = 33;
    QString ionName;
    if (heavyAtomCount == 1 && totalAtomCount == 1 && totalHydrogens == 0) {
        ionName = lookupMonoatomicInorganicIon(elementCounts, elementIsotope, totalCharge);
    } else if (heavyAtomCount == 3 && cnt(N) == 1 && cnt(O) == 2 && totalCharge == -1 && totalHydrogens == 0 &&
               hasStarCenterConnectivity(mol, N, 2)) {
        ionName = QStringLiteral("nitrite");
    } else if (heavyAtomCount == 4 && cnt(N) == 1 && cnt(O) == 3 && totalCharge == -1 && totalHydrogens == 0 &&
               hasStarCenterConnectivity(mol, N, 3)) {
        ionName = QStringLiteral("nitrate");
    } else if (heavyAtomCount == 3 && cnt(N) == 2 && cnt(O) == 1 && totalCharge == 0 && totalHydrogens == 0 &&
               hasStarCenterConnectivity(mol, N, 2)) {
        ionName = QStringLiteral("nitrous oxide");
    } else if (heavyAtomCount == 2 && cnt(Cl) == 1 && cnt(O) == 1 && totalCharge == -1 && totalHydrogens == 0 &&
               hasStarCenterConnectivity(mol, Cl, 1)) {
        ionName = QStringLiteral("hypochlorite");
    } else if (heavyAtomCount == 5 && cnt(P) == 1 && cnt(O) == 4 && totalCharge == -2 && totalHydrogens == 1 &&
               hasStarCenterConnectivity(mol, P, 4)) {
        ionName = (iso(P) == 32) ? QStringLiteral("[32P]hydrogen phosphate")
                                 : QStringLiteral("hydrogen phosphate");
    } else if (heavyAtomCount == 5 && cnt(P) == 1 && cnt(O) == 4 && totalCharge == -1 && totalHydrogens == 2 &&
               hasStarCenterConnectivity(mol, P, 4)) {
        ionName = QStringLiteral("dihydrogen phosphate");
    } else if (heavyAtomCount == 5 && cnt(S) == 1 && cnt(O) == 4 && totalCharge == -2 && totalHydrogens == 0 &&
               hasStarCenterConnectivity(mol, S, 4)) {
        ionName = QStringLiteral("sulfate");
    } else if (heavyAtomCount == 5 && cnt(Cl) == 1 && cnt(O) == 4 && totalCharge == -1 && totalHydrogens == 0 &&
               hasStarCenterConnectivity(mol, Cl, 4)) {
        ionName = QStringLiteral("perchlorate");
    } else if (heavyAtomCount == 5 && cnt(S) == 2 && cnt(O) == 3 && totalCharge == -2 && totalHydrogens == 0 &&
               hasStarCenterConnectivity(mol, S, 4)) {
        ionName = QStringLiteral("thiosulfate");
    } else if (heavyAtomCount == 5 && cnt(P) == 1 && cnt(O) == 3 && cnt(F) == 1 && totalCharge == -2 && totalHydrogens == 0 &&
               hasStarCenterConnectivity(mol, P, 4)) {
        ionName = QStringLiteral("monofluorophosphate");
    } else if (heavyAtomCount == 5 && cnt(As) == 2 && cnt(O) == 3 && totalCharge == 0 && totalHydrogens == 0 &&
               hasArsenicTrioxideConnectivity(mol)) {
        ionName = QStringLiteral("arsenic trioxide");
    }

    if (ionName.isEmpty()) return false;
    outRes = {true, ionName, QString()};
    return true;
}

bool tryNameGroup12Organometallic(int mol,
                                  int ringCount,
                                  const Graph &g,
                                  const std::map<int, int> &indigoToGraphIdx,
                                  IupacResult &outRes) {
    std::vector<int> metalAtoms;
    for (size_t i = 0; i < g.nodes.size(); ++i) {
        const int z = g.nodes[i].atomicNumber;
        if (z == 3 || z == 11 || z == 19 || z == 12 || z == 20) {
            metalAtoms.push_back(static_cast<int>(i));
        }
    }
    if (metalAtoms.size() > 1) {
        outRes = {false, QString(), QStringLiteral("Molecules with more than one metal atom are not supported")};
        return true;
    }
    if (metalAtoms.size() != 1) return false;

    const int metalAtom = metalAtoms[0];
    const int metalZ = g.nodes[metalAtom].atomicNumber;
    const bool isGroup1 = (metalZ == 3 || metalZ == 11 || metalZ == 19);

    QString metalName;
    if (metalZ == 3) metalName = QStringLiteral("lithium");
    else if (metalZ == 11) metalName = QStringLiteral("sodium");
    else if (metalZ == 19) metalName = QStringLiteral("potassium");
    else if (metalZ == 12) metalName = QStringLiteral("magnesium");
    else if (metalZ == 20) metalName = QStringLiteral("calcium");

    const auto &neighbors = g.nodes[metalAtom].neighbors;
    const auto &bondOrders = g.nodes[metalAtom].bondOrders;

    if (isGroup1) {
        if (neighbors.size() != 1 || bondOrders[0] != 1 || g.nodes[neighbors[0]].atomicNumber != 6) {
            outRes = {false, QString(), QStringLiteral("Unsupported organometallic structure")};
            return true;
        }
        const std::vector<std::set<int>> localSSSRRings =
            (ringCount > 0) ? iupacCollectGraphSSSRRings(mol, indigoToGraphIdx) : std::vector<std::set<int>>{};
        const int alkylRoot = neighbors[0];
        const QString groupName = iupacNameSimpleBranch(g, alkylRoot, metalAtom, localSSSRRings, {}, mol);
        if (groupName.isEmpty()) {
            outRes = {false, QString(), QStringLiteral("Unsupported organometallic substituent group")};
            return true;
        }
        outRes = {true, groupName + metalName, QString()};
        return true;
    }

    if (neighbors.size() != 2) {
        outRes = {false, QString(), QStringLiteral("Unsupported organometallic structure")};
        return true;
    }
    int alkylRoot = -1, haloAtom = -1;
    for (size_t j = 0; j < neighbors.size(); ++j) {
        if (bondOrders[j] != 1) {
            outRes = {false, QString(), QStringLiteral("Unsupported organometallic structure")};
            return true;
        }
        const int nz = g.nodes[neighbors[j]].atomicNumber;
        if (nz == 6 && alkylRoot == -1) alkylRoot = neighbors[j];
        else if ((nz == 9 || nz == 17 || nz == 35 || nz == 53) && haloAtom == -1) haloAtom = neighbors[j];
        else {
            outRes = {false, QString(), QStringLiteral("Unsupported organometallic structure")};
            return true;
        }
    }
    if (alkylRoot == -1 || haloAtom == -1) {
        outRes = {false, QString(), QStringLiteral("Unsupported organometallic structure")};
        return true;
    }
    const std::vector<std::set<int>> localSSSRRings =
        (ringCount > 0) ? iupacCollectGraphSSSRRings(mol, indigoToGraphIdx) : std::vector<std::set<int>>{};
    const QString groupName = iupacNameSimpleBranch(g, alkylRoot, metalAtom, localSSSRRings, {}, mol);
    if (groupName.isEmpty()) {
        outRes = {false, QString(), QStringLiteral("Unsupported organometallic substituent group")};
        return true;
    }
    const QString halideWord = iupacHalogenSuffixWord(g.nodes[haloAtom].atomicNumber);
    outRes = {true, groupName + metalName + QLatin1Char(' ') + halideWord, QString()};
    return true;
}

bool tryNameDinuclearSulfurOxoacid(const Graph &g, IupacResult &outRes) {
    if (g.nodes.size() < 6 || g.nodes.size() > 9) return false;
    int countS = 0;
    for (const auto &n : g.nodes) {
        if (n.atomicNumber == 16) countS++;
    }
    if (countS != 2) return false;

    int bridgingO = -1;
    int bridgingCount = 0;
    bool hasDirectSS = false;
    int sIndices[2] = {-1, -1};
    int sCounter = 0;

    for (size_t i = 0; i < g.nodes.size(); ++i) {
        if (g.nodes[i].atomicNumber == 16) {
            sIndices[sCounter++] = static_cast<int>(i);
        }
        if (g.nodes[i].atomicNumber == 8 && g.nodes[i].neighbors.size() == 2) {
            const int nei1 = g.nodes[i].neighbors[0];
            const int nei2 = g.nodes[i].neighbors[1];
            if (g.nodes[nei1].atomicNumber == 16 && g.nodes[nei2].atomicNumber == 16 && g.nodes[i].totalH == 0) {
                bridgingO = static_cast<int>(i);
                bridgingCount++;
            }
        }
    }

    if (sIndices[0] != -1 && sIndices[1] != -1) {
        for (size_t j = 0; j < g.nodes[sIndices[0]].neighbors.size(); ++j) {
            if (g.nodes[sIndices[0]].neighbors[j] == sIndices[1]) {
                if (g.nodes[sIndices[0]].bondOrders[j] != 1) return false;
                hasDirectSS = true;
                break;
            }
        }
    }

    bool valid = true;
    int doubleO[2] = {0, 0};
    int terminalOH[2] = {0, 0};
    int bridgeO[2] = {0, 0};

    for (int sIdx = 0; sIdx < 2; ++sIdx) {
        const int si = sIndices[sIdx];
        if (si == -1 || g.nodes[si].totalH != 0) {
            valid = false;
            break;
        }
        for (size_t j = 0; j < g.nodes[si].neighbors.size(); ++j) {
            const int nei = g.nodes[si].neighbors[j];
            const int order = g.nodes[si].bondOrders[j];
            if (hasDirectSS && nei == sIndices[1 - sIdx] && order == 1) {
                continue;
            } else if (!hasDirectSS && g.nodes[nei].atomicNumber == 8 && nei == bridgingO && order == 1) {
                bridgeO[sIdx]++;
            } else if (g.nodes[nei].atomicNumber == 8 && order == 2 &&
                       g.nodes[nei].neighbors.size() == 1 && g.nodes[nei].totalH == 0) {
                doubleO[sIdx]++;
            } else if (g.nodes[nei].atomicNumber == 8 && order == 1 &&
                       g.nodes[nei].neighbors.size() == 1 && g.nodes[nei].totalH == 1) {
                terminalOH[sIdx]++;
            } else {
                valid = false;
                break;
            }
        }
    }

    if (!valid || terminalOH[0] != 1 || terminalOH[1] != 1) return false;

    if (hasDirectSS && bridgingCount == 0) {
        if (doubleO[0] == 2 && doubleO[1] == 2 && g.nodes.size() == 8) {
            outRes = {true, QStringLiteral("dithionic acid"), QString()};
            return true;
        }
        if (doubleO[0] == 1 && doubleO[1] == 1 && g.nodes.size() == 6) {
            outRes = {true, QStringLiteral("dithionous acid"), QString()};
            return true;
        }
    } else if (!hasDirectSS && bridgingCount == 1 && doubleO[0] == 2 && doubleO[1] == 2 &&
               bridgeO[0] == 1 && bridgeO[1] == 1 && g.nodes.size() == 9) {
        outRes = {true, QStringLiteral("disulfuric acid"), QString()};
        return true;
    }
    return false;
}

bool tryNameSection4FunctionalParent(const Section4Env &env, IupacResult &outRes) {
    return tryNameSection4Amidoxime(env.g, outRes) ||
           tryNameSection4NSubstitutedDiamine(env, outRes) ||
           tryNameSection4NSubstitutedAmine(env, outRes) ||
           tryNameSection4ExocyclicRingAmine(env, outRes) ||
           tryNameSection4CarbamateEster(env, outRes) ||
           tryNameSection4NSubstitutedAmide(env, outRes) ||
           tryNameSection4NSubstitutedSulfonamide(env, outRes) ||
           tryNameSection4NSubstitutedImine(env, outRes) ||
           tryNameSection4NSubstitutedAmidine(env, outRes) ||
           tryNameSection4SubstitutedGuanidine(env, outRes) ||
           tryNameSection4Urea(env, outRes) ||
           tryNameSection4ThioureaOrDisulfide(env, outRes) ||
           tryNameSection4AlkylPhosphateOrSulfate(env, outRes) ||
           tryNameSection4NSubstitutedThioamide(env, outRes) ||
           tryNameSection4NSubstitutedHydrazide(env, outRes) ||
           tryNameDinuclearSulfurOxoacid(env.g, outRes);
}
