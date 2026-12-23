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

bool iupacBuildMonocyclicStemAndCollectSubs(const FusedRuntimeEnv &env, MonocyclicWorkState &st) {
    const int mol = env.mol;
    const auto &indigoToGraphIdx = env.indigoToGraphIdx;
    const Graph &g = env.g;
    auto &stereoByGraphId = env.stereoByGraphId;
    const auto &ensureStereo = env.ensureStereo;
    const auto &allSSSRNodes = env.allSSSRNodes;
    const auto &allSSSRRings = env.allSSSRRings;
    auto &ringNodeSet = st.ringNodeSet;
    auto &ringSize = st.ringSize;
    auto &ringBonds = st.ringBonds;
    auto &ringHeteroNodes = st.ringHeteroNodes;
    auto &rType = st.rType;
    auto &parentNameRoot = st.parentNameRoot;
    auto &monocyclicHydroNodes = st.monocyclicHydroNodes;
    auto &winningType = st.winningType;
    auto &principalCarbons = st.principalCarbons;
    auto &branchBondStereo = st.branchBondStereo;
    auto &bestSig = st.bestSig;
    auto &graphIdToLocant = st.graphIdToLocant;
    auto &monocyclicAddedHLocant = st.monocyclicAddedHLocant;
    auto &usedNSubstituentPrefix = st.usedNSubstituentPrefix;
    auto &preMonoNSub = st.preMonoNSub;
    auto &preMonoEsterPrefix = st.preMonoEsterPrefix;
    auto &stereoRes = st.stereoRes;
    if (rType == RingType::GENERAL_HETEROCYCLE) {
        // A ring where every ring-internal bond is a plain single bond is fully
        // saturated (only reachable here for sizes 7-10, single heteroatom --
        // see the saturated branch in classifyMonocyclicHeteroRing). For this
        // case, hwGeneralRingStem must build the "-ane"-family stem (azepane,
        // not azepine); indicated hydrogen (a mancude-form-only concept -- it
        // marks the one saturated position amid an otherwise-maximally-
        // unsaturated ring) does not apply at all, since every position is
        // already saturated; and, matching the same sole-heteroatom locant-
        // omission convention already established for the other saturated
        // ring-parent paths (LARGE_HETEROCYCLE's azacycloundecane family,
        // and PIPERIDINE/PYRROLIDINE/THF/THT), the heteroatom's own locant is
        // omitted even when a substituent/suffix elsewhere needs its own
        // locant (e.g. "azepan-2-one", not "1-azepan-2-one").
        bool ringFullySaturated = true;
        for (const auto &rb : ringBonds) {
            if (rb.order != 1) { ringFullySaturated = false; break; }
        }

        // P-22.2.2.1.3: Citation order for collecting locants and prefixes.
        // O > S > Se > Te > N > P > As > Sb > Bi > Si > Ge > Sn > Pb > B
        static const int citationOrder[] = {8, 16, 34, 52, 7, 15, 33, 51, 83, 14, 32, 50, 82, 5};
        static const int citationOrderLen = 14;

        // Map from atomic number -> sorted list of locants for that element
        std::map<int, std::vector<int>> locantsByZ;
        std::vector<int> allAtomicNumbers; // all heteroatom Z values, for stem selection
        for (size_t i = 0; i < bestSig.ringChain.size(); ++i) {
            int nodeIdx = bestSig.ringChain[i];
            int z = g.nodes[nodeIdx].atomicNumber;
            if (z != 6) {
                int locant = static_cast<int>(i + 1);
                locantsByZ[z].push_back(locant);
                allAtomicNumbers.push_back(z);
            }
        }
        // locants within each element are already in ring-walk order (ascending by construction)

        // Build locant prefix in citation order (P-22.2.2.1.3)
        std::vector<int> allLocs;
        for (int k = 0; k < citationOrderLen; ++k) {
            int z = citationOrder[k];
            auto it = locantsByZ.find(z);
            if (it != locantsByZ.end()) {
                for (int l : it->second) allLocs.push_back(l);
            }
        }
        QStringList locStrs;
        for (int l : allLocs) locStrs.append(QString::number(l));
        QString locantPrefix = (ringFullySaturated && allLocs.size() == 1) ? "" : (locStrs.join(",") + "-");

        // Build 'a'-replacement prefix string in citation order.
        // P-22.2.2.1.1: final 'a' of a prefix elides before the next 'a' (whether
        // from a multiplying prefix like "di-" → no, or from the next 'a'-prefix itself).
        // P-22.2.2.1.2: multiplicity indicated by di/tri/tetra before the 'a' term;
        // final letter 'a' of a multiplying prefix elides before a vowel.
        // Applied here: after appending each element's full prefix chunk, elide trailing
        // 'a' before the stem if the stem starts with a vowel (it never does for ole/ine/inine).
        // Between two consecutive 'a' prefixes: elide the trailing 'a' of the first chunk.
        QString elemPrefixes;
        for (int k = 0; k < citationOrderLen; ++k) {
            int z = citationOrder[k];
            auto it = locantsByZ.find(z);
            if (it == locantsByZ.end()) continue;
            int count = static_cast<int>(it->second.size());
            QString aPrefix = hwAPrefix(z); // e.g. "oxa", "thia", "aza"
            QString chunk;
            if (count == 1) {
                chunk = aPrefix;
            } else {
                // P-22.2.2.1.2: final 'a' of multiplying prefix elides before a vowel.
                // e.g. "tetra"+"aza" -> "tetraza" (not "tetraaza"); "tetra"+"oxa" -> "tetraoxa".
                QString mp = multiPrefix(count);
                if (mp.endsWith('a') && isVowel(aPrefix[0])) mp.chop(1);
                chunk = mp + aPrefix;
            }
            // P-22.2.2.1.1: elide trailing 'a' of previous chunk before this chunk's 'a' start
            if (!elemPrefixes.isEmpty() && elemPrefixes.endsWith('a') && chunk.startsWith('a')) {
                elemPrefixes.chop(1);
            }
            elemPrefixes += chunk;
        }

        // Determine stem: P-22.2.2.1.5.1 / Table 2.5 for all ring sizes 3-10
        QString stem = hwGeneralRingStem(ringSize, allAtomicNumbers, ringFullySaturated);
        if (stem.isEmpty()) { /* should never happen for sizes accepted by tryGeneralHeterocycle */ }

        // P-22.2.2.1.1: elide trailing 'a' of elemPrefixes before the stem
        // (stem 'ole', 'ine', 'inine' all start with a vowel)
        if (elemPrefixes.endsWith('a') && isVowel(stem[0])) {
            elemPrefixes.chop(1);
        }

        if (ringFullySaturated) {
            parentNameRoot = locantPrefix + elemPrefixes + stem;
        } else {
        // P-14.7.1: Check for indicated hydrogen (saturated ring position)
        std::vector<int> indicatedHLocants = findIndicatedHydrogenLocants(g, bestSig.ringChain);
        if (!indicatedHLocants.empty()) {
            // Build indicated hydrogen prefix: each locant gets its own trailing "H", comma-separated
            QStringList hParts;
            for (int locant : indicatedHLocants) {
                hParts.append(QString("%1H").arg(locant));
            }
            QString hPrefix = hParts.join(",") + "-";
            parentNameRoot = hPrefix + locantPrefix + elemPrefixes + stem;
        } else {
            // No indicated hydrogen needed
            parentNameRoot = locantPrefix + elemPrefixes + stem;
        }
        }
    } else if (rType == RingType::LARGE_HETEROCYCLE) {
        // P-22.2.3.1/P-22.2.3.2 (fully saturated heteromonocycles, 11-20 ring members):
        // locants+prefix are grouped PER HETEROATOM KIND and citation-joined with hyphens
        // (e.g. "1-oxa-4,8,11-triazacyclotetradecane"), NOT pooled into one shared locant
        // list the way Hantzsch-Widman (GENERAL_HETEROCYCLE, above) is. Verified against
        // the real Blue Book text (BlueBookV2.md P-22.2.3), not memory. Citation-order
        // seniority reuses hwSeniorityRank/citationOrder: P-22.2.3.1's real order is
        // F > Cl > Br > I > O > S > Se > Te > N > P > As > Sb > Bi > Si > Ge > Sn > Pb >
        // B > Al > Ga > In > Tl, but among the elements this namer actually supports as
        // ring atoms (no halogens/Al/Ga/In/Tl), that's identical to hwSeniorityRank's
        // order, so reusing it here is correct, not a shortcut.
        std::map<int, std::vector<int>> locantsByZ;
        for (size_t i = 0; i < bestSig.ringChain.size(); ++i) {
            int nodeIdx = bestSig.ringChain[i];
            int z = g.nodes[nodeIdx].atomicNumber;
            if (z != 6) locantsByZ[z].push_back(static_cast<int>(i + 1));
        }

        bool omitSingle = bestSig.doubleBondLocants.empty() && bestSig.tripleBondLocants.empty();
        QString heteroPrefix = buildSkeletalReplacementPrefix(locantsByZ, omitSingle);
        if (!heteroPrefix.isEmpty()) {
            parentNameRoot = heteroPrefix + parentNameRoot;
        }
    }
    graphIdToLocant.clear();
    for (size_t i = 0; i < bestSig.ringChain.size(); ++i) {
        graphIdToLocant[bestSig.ringChain[i]] = static_cast<int>(i + 1);
    }
    for (const auto &kv : graphIdToLocant) {
        const int gId = kv.first;
        if (gId >= 0 && gId < static_cast<int>(g.nodes.size())) {
            iupacRecordCapturedAtomLocant(mol, g.nodes[gId].indigoIdx, kv.second);
        }
    }
    if (!ringHeteroNodes.empty()) {
        for (int rNode : bestSig.ringChain) {
            if (g.nodes[rNode].atomicNumber == 7 && graphIdToLocant.count(rNode)) {
                iupacRecordMonoNOxideParentLocant(mol, g.nodes[rNode].indigoIdx, graphIdToLocant[rNode]);
            }
        }
    }

    if (rType == RingType::GENERAL_HETEROCYCLE && ringSize == 6 &&
        monocyclicHydroNodes.empty() && winningType != GroupType::KETONE && !ringBonds.empty()) {
        bool hasUnsat = false;
        bool fullySat6 = true;
        for (const auto &rb : ringBonds) {
            if (rb.order != 1) { hasUnsat = true; fullySat6 = false; }
        }
        if (!fullySat6 && hasUnsat) {
            std::vector<int> exoOxoNodes;
            std::vector<int> satNNodes;
            for (int rNode : bestSig.ringChain) {
                int rz = g.nodes[rNode].atomicNumber;
                if (rz == 6 && !principalCarbons.count(rNode)) {
                    for (size_t ki = 0; ki < g.nodes[rNode].neighbors.size(); ++ki) {
                        int nb = g.nodes[rNode].neighbors[ki];
                        if (!ringNodeSet.count(nb) && g.nodes[rNode].bondOrders[ki] == 2 &&
                            (g.nodes[nb].atomicNumber == 8 || g.nodes[nb].atomicNumber == 16) &&
                            g.nodes[nb].neighbors.size() == 1) {
                            exoOxoNodes.push_back(rNode);
                            break;
                        }
                    }
                } else if (rz == 7) {
                    bool hasExSub = g.nodes[rNode].totalH >= 1;
                    if (!hasExSub) {
                        for (size_t ki = 0; ki < g.nodes[rNode].neighbors.size(); ++ki) {
                            int nb = g.nodes[rNode].neighbors[ki];
                            if (!ringNodeSet.count(nb) && g.nodes[nb].atomicNumber > 1 && g.nodes[rNode].bondOrders[ki] == 1) {
                                hasExSub = true;
                                break;
                            }
                        }
                    }
                    if (hasExSub) satNNodes.push_back(rNode);
                }
            }
            if (!exoOxoNodes.empty() && exoOxoNodes.size() == satNNodes.size()) {
                monocyclicHydroNodes.insert(monocyclicHydroNodes.end(), exoOxoNodes.begin(), exoOxoNodes.end());
                monocyclicHydroNodes.insert(monocyclicHydroNodes.end(), satNNodes.begin(), satNNodes.end());
            }
        }
    }

    if (rType == RingType::GENERAL_HETEROCYCLE && ringSize == 5 &&
        monocyclicHydroNodes.empty() && winningType == GroupType::KETONE &&
        principalCarbons.size() == 1 && !parentNameRoot.contains("H-")) {
        bool hasUnsaturatedRingBond = false;
        for (const auto &rb : ringBonds) {
            if (rb.order != 1) { hasUnsaturatedRingBond = true; break; }
        }
        int ketoNode = *principalCarbons.begin();
        if (hasUnsaturatedRingBond && graphIdToLocant.count(ketoNode)) {
            std::vector<int> nhLocs;
            for (size_t i = 0; i < bestSig.ringChain.size(); ++i) {
                int rNode = bestSig.ringChain[i];
                if (g.nodes[rNode].atomicNumber != 7) continue;
                bool hasSubstOrH = g.nodes[rNode].totalH >= 1;
                if (!hasSubstOrH) {
                    for (size_t ki = 0; ki < g.nodes[rNode].neighbors.size(); ++ki) {
                        int nei = g.nodes[rNode].neighbors[ki];
                        if (!ringNodeSet.count(nei) && g.nodes[nei].atomicNumber > 1 && g.nodes[rNode].bondOrders[ki] == 1) {
                            hasSubstOrH = true;
                            break;
                        }
                    }
                }
                if (hasSubstOrH) nhLocs.push_back(static_cast<int>(i + 1));
            }
            if (nhLocs.size() == 2) {
                std::sort(nhLocs.begin(), nhLocs.end());
                const int ketoLoc = graphIdToLocant[ketoNode];
                parentNameRoot = QString("%1,%2-dihydro-%3H-").arg(nhLocs[0]).arg(nhLocs[1]).arg(ketoLoc) + parentNameRoot;
            }
        }
    }

    // Theme 4: cite the SRP positions classifyMonocyclicHeteroRing found
    // (dihydro on a single heteroatom, or hexahydro on a two-heteroatom
    // ring with no retained saturated name) as a hydro-prefix on the
    // mancude parent name, fused directly with no hyphen (real PINs write
    // "1,2-dihydropyridine"/"hexahydropyridazine" as one word, matching
    // this file's own fused-ring hydro-prefix convention). The all-ring
    // (hexahydro) case omits locants, same convention as
    // "decahydronaphthalene" -- unambiguous when every ring position is
    // cited.
    monocyclicAddedHLocant = -1;
    if (!monocyclicHydroNodes.empty()) {
        // For 5-membered single-heteroatom ketone/dione heterocycles (e.g. furan-2,5-dione,
        // furan-2(5H)-one), ketone carbons themselves are NOT dihydro positions:
        // 0 remaining SRP atoms -> omit hydro prefix; 1 remaining -> added indicated hydrogen (nH).
        if (ringSize == 5 && monocyclicHydroNodes.size() == 2 && winningType == GroupType::KETONE) {
            std::vector<int> nonPrincipalHydro;
            for (int node : monocyclicHydroNodes) {
                if (!principalCarbons.count(node)) nonPrincipalHydro.push_back(node);
            }
            if (nonPrincipalHydro.empty()) {
                monocyclicHydroNodes.clear();
            } else if (nonPrincipalHydro.size() == 1 && graphIdToLocant.count(nonPrincipalHydro[0])) {
                monocyclicAddedHLocant = graphIdToLocant[nonPrincipalHydro[0]];
                monocyclicHydroNodes.clear();
            }
        }
    }
    if (!monocyclicHydroNodes.empty()) {
        QString hydroErr;
        if ((rType == RingType::PYRAN || rType == RingType::THIOPYRAN) &&
            (monocyclicHydroNodes.size() == 1 || monocyclicHydroNodes.size() == 3)) {
            QString dhpStem = formatDihydroPyranIndicatedStem(
                monocyclicHydroNodes, graphIdToLocant, parentNameRoot, hydroErr,
                (winningType == GroupType::KETONE) ? &principalCarbons : nullptr);
            if (dhpStem.isEmpty()) {
                { st.earlyResult = IupacResult{false, "", hydroErr}; return false; }
            }
            parentNameRoot = dhpStem;
        } else {
            QString hydroPrefix = formatMonocyclicHydroPrefix(monocyclicHydroNodes, graphIdToLocant, ringSize, parentNameRoot, hydroErr);
            if (hydroPrefix.isEmpty()) {
                { st.earlyResult = IupacResult{false, "", hydroErr}; return false; }
            }
            parentNameRoot = hydroPrefix + parentNameRoot;
        }
    }
    if (rType == RingType::PYRIDINE && monocyclicHydroNodes.empty() && monocyclicAddedHLocant <= 0 &&
        (winningType == GroupType::KETONE || winningType == GroupType::THIONE || winningType == GroupType::IMINE) &&
        principalCarbons.size() == 1 && ringHeteroNodes.size() == 1 && !parentNameRoot.contains("H-")) {
        const int hNode = ringHeteroNodes[0];
        if (g.nodes[hNode].atomicNumber == 7 && g.nodes[hNode].totalH >= 1 && graphIdToLocant.count(hNode)) {
            bool hasExoHeavy = false;
            for (int nei : g.nodes[hNode].neighbors) {
                if (!ringNodeSet.count(nei) && g.nodes[nei].atomicNumber > 1) {
                    hasExoHeavy = true;
                    break;
                }
            }
            if (!hasExoHeavy) {
                parentNameRoot = QString("%1H-").arg(graphIdToLocant[hNode]) + parentNameRoot;
            }
        }
    }

    ensureStereo();
    StereoResult ezRes = iupacProcessDoubleBondStereoImpl(DoubleBondStereoQuery{mol, g, ringNodeSet, graphIdToLocant, stereoByGraphId, branchBondStereo, false, allSSSRNodes});
    if (!ezRes.ok) {
        { st.earlyResult = IupacResult{false, "", ezRes.error}; return false; }
    }

    usedNSubstituentPrefix = false;
    preMonoNSub = {};
    if (winningType == GroupType::AMINE || winningType == GroupType::AMIDE || winningType == GroupType::THIOAMIDE ||
        winningType == GroupType::SULFONAMIDE || winningType == GroupType::SULFINAMIDE || winningType == GroupType::HYDRAZIDE) {
        int subNCount = countSubstitutedPrincipalNitrogens(g, principalCarbons, ringNodeSet, winningType);
        preMonoNSub = iupacTryBuildPrincipalNSubPrefixImpl(PrincipalNSubQuery{g, principalCarbons, winningType, allSSSRRings, ringNodeSet, mol,
                                                          stereoByGraphId, &bestSig.handledBranchStereoIds, branchBondStereo, &bestSig.handledBranchBonds, ensureStereo, &graphIdToLocant});
        if (preMonoNSub.handled && preMonoNSub.coveredSubstitutedNitrogens == subNCount) {
            usedNSubstituentPrefix = true;
        }
    }
    preMonoEsterPrefix.clear();
    if (winningType == GroupType::ESTER) {
        std::vector<int> pEsters;
        for (int pc : principalCarbons) {
            if (st.fgc.carbonGroup.count(pc) && st.fgc.carbonGroup[pc] == GroupType::ESTER) {
                pEsters.push_back(pc);
            }
        }
        if (!pEsters.empty()) {
            preMonoEsterPrefix = iupacFormatMultiEsterAlkylPrefixImpl(MultiEsterPrefixQuery{
                pEsters, st.fgc.esterAlkylRoot, st.fgc.esterOxygen, g, allSSSRRings, indigoToGraphIdx, mol,
                stereoByGraphId, &bestSig.handledBranchStereoIds, branchBondStereo, &bestSig.handledBranchBonds});
            if (preMonoEsterPrefix.isEmpty()) {
                { st.earlyResult = IupacResult{false, "", "Unsupported ester alkyl group."}; return false; }
            }
        }
    }

    if (bestSig.handledBranchBonds.size() < branchBondStereo.size()) {
        { st.earlyResult = IupacResult{false, "", "Stereogenic double bonds not on the primary substituent path are not supported in this phase."}; return false; }
    }
    stereoRes = formatStereoPrefix(stereoByGraphId, graphIdToLocant, bestSig.handledBranchStereoIds);
    if (!stereoRes.ok) {
        { st.earlyResult = IupacResult{false, "", stereoRes.error}; return false; }
    }

    return true;
}

} // namespace iupac_core
