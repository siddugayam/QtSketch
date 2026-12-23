#include "IupacCoreInternal.h"
#include "NameAssembly.h"
#include "indigo.h"
#include <algorithm>

namespace iupac_core {

bool isExocyclicCarbonConsumingGroup(GroupType gt) {
    switch (gt) {
        case GroupType::ACID:
        case GroupType::ESTER:
        case GroupType::ACYL_HALIDE:
        case GroupType::AMIDE:
        case GroupType::THIOAMIDE:
        case GroupType::HYDRAZIDE:
        case GroupType::AMIDINE:
        case GroupType::NITRILE:
        case GroupType::ALDEHYDE:
        case GroupType::THIAL:
            return true;
        default:
            return false;
    }
}

bool isExocyclicPrincipalCarbonOnRing(const Graph &g, int cNode, GroupType gt, const std::set<int> &ringNodeSet) {
    if (ringNodeSet.count(cNode) > 0) return true;
    if (!isExocyclicCarbonConsumingGroup(gt)) return false;
    bool hasRingNeighbor = false;
    bool hasNonNitrogenRingNeighbor = false;
    bool hasExternalCarbon = false;
    for (int nei : g.nodes[cNode].neighbors) {
        if (ringNodeSet.count(nei) > 0) {
            hasRingNeighbor = true;
            if (g.nodes[nei].atomicNumber != 7) hasNonNitrogenRingNeighbor = true;
        } else if (g.nodes[nei].atomicNumber == 6) {
            hasExternalCarbon = true;
        }
    }
    if (!hasRingNeighbor) return false;
    // N-acyl substituents on a ring nitrogen (R-C(=O)-N_ring) attach through N_ring
    // and carry an external acyl carbon R; they are never a ring carboxamide suffix
    // (while ring-N-C(=O)-NH2 ureas/carbamates with no external acyl carbon stay allowed).
    if ((gt == GroupType::AMIDE || gt == GroupType::THIOAMIDE ||
         gt == GroupType::HYDRAZIDE || gt == GroupType::AMIDINE) &&
        !hasNonNitrogenRingNeighbor && hasExternalCarbon) {
        return false;
    }
    return true;
}

// Phase 54: the principal GroupType classes for which the chain-as-parent
// (P-44.1.1 chain-wins) case is implemented via nameChainParentWithRingSubstituent.
// Shared by both generateName() call sites so the supported-class set cannot
// drift between the naphthalene block and the monocyclic block (this codebase
// once lost work to a delegate fixing only one of two duplicate sites).
bool isChainParentWithRingSubstituentSupported(GroupType gt) {
    return gt == GroupType::ACID || gt == GroupType::AMIDE || gt == GroupType::THIOAMIDE || gt == GroupType::HYDRAZIDE || gt == GroupType::AMIDINE || gt == GroupType::NITRILE ||
           gt == GroupType::ALDEHYDE || gt == GroupType::KETONE ||
           gt == GroupType::ALCOHOL || gt == GroupType::THIOL || gt == GroupType::SELENOL || gt == GroupType::TELLUROL || gt == GroupType::HYDROPEROXIDE || gt == GroupType::AMINE || gt == GroupType::IMINE || gt == GroupType::THIAL || gt == GroupType::THIONE || gt == GroupType::SULFONIC_ACID ||
           gt == GroupType::SULFINIC_ACID || gt == GroupType::SULFINYL_HALIDE || gt == GroupType::PHOSPHONIC_ACID || gt == GroupType::PHOSPHONIC_DIHALIDE || gt == GroupType::ARSONIC_ACID || gt == GroupType::ARSONIC_DIHALIDE || gt == GroupType::ESTER || gt == GroupType::ACYL_HALIDE || gt == GroupType::SULFONYL_HALIDE || gt == GroupType::SULFONAMIDE || gt == GroupType::SULFINAMIDE ||
           gt == GroupType::STIBONIC_ACID;
}

static const char *checkedPrincipalHeteroClassLabel(GroupType wType, int nz, int bo)
{
    struct Entry { GroupType gt; int nz; int bo; const char *label; };
    static constexpr Entry kTable[] = {
        {GroupType::ACID,     8, 1, "acids"},
        {GroupType::ACID,     8, 2, "acids"},
        {GroupType::ALCOHOL,  8, 1, "alcohols"},
        {GroupType::THIOL,   16, 1, "thiols"},
        {GroupType::ALDEHYDE, 8, 2, "aldehydes"},
        {GroupType::KETONE,   8, 2, "ketones"},
        {GroupType::NITRILE,  7, 3, "nitriles"},
    };
    for (const auto &e : kTable) {
        if (e.gt == wType && e.nz == nz && e.bo == bo) return e.label;
    }
    return nullptr;
}

HeteroCompletenessError checkPrincipalHeteroatomsUnsubstituted(const Graph &g, const std::set<int> &principalCarbons, GroupType wType, const std::set<int> &ringNodeSet) {
    auto rejectNode = [&](int hNode, const std::set<int>& allowedNeighbors, const QString &errMsg) -> HeteroCompletenessError {
        for (int nei : g.nodes[hNode].neighbors) {
            if (allowedNeighbors.find(nei) == allowedNeighbors.end() && g.nodes[nei].atomicNumber > 1) {
                return {true, errMsg};
            }
        }
        return {false, ""};
    };

    for (int pc : principalCarbons) {
        if (wType == GroupType::AMIDE || wType == GroupType::THIOAMIDE || wType == GroupType::AMINE) {
            for (size_t i = 0; i < g.nodes[pc].neighbors.size(); ++i) {
                int nei = g.nodes[pc].neighbors[i];
                if (g.nodes[nei].atomicNumber == 7 && g.nodes[pc].bondOrders[i] == 1) {
                    if (wType == GroupType::AMINE && isNonAminePrincipalNitrogen(nei, pc, g)) continue;
                    QString name = (wType == GroupType::AMIDE) ? "amides" : ((wType == GroupType::THIOAMIDE) ? "thioamides" : "amines");
                    // For AMIDE, allow ring atoms as N-substituents only for ring-N carbamates/ureas
                    // (ring-N-C(=O)-NH2) that lack an external acyl carbon; if pc carries a carbon
                    // outside ringNodeSet (R-C(=O)-N_ring), ring-N attachment must not pass silently.
                    bool pcHasExternalCarbon = false;
                    for (int pNei : g.nodes[pc].neighbors) {
                        if (g.nodes[pNei].atomicNumber == 6 && !ringNodeSet.count(pNei)) {
                            pcHasExternalCarbon = true;
                            break;
                        }
                    }
                    std::set<int> allowed = {pc};
                    if (wType == GroupType::AMIDE && !ringNodeSet.empty() && !pcHasExternalCarbon) {
                        allowed.insert(ringNodeSet.begin(), ringNodeSet.end());
                    }
                    auto res = rejectNode(nei, allowed, "Branched or ring N-substituents on " + name + " are not supported");
                    if (res.hasError) return res;
                }
            }
        } else if (wType == GroupType::HYDRAZIDE) {
            for (size_t i = 0; i < g.nodes[pc].neighbors.size(); ++i) {
                int nei = g.nodes[pc].neighbors[i];
                if (g.nodes[nei].atomicNumber == 7 && g.nodes[pc].bondOrders[i] == 1) {
                    int secondN = -1;
                    for (int n1Nei : g.nodes[nei].neighbors) {
                        if (n1Nei != pc && g.nodes[n1Nei].atomicNumber == 7) { secondN = n1Nei; break; }
                    }
                    auto res = rejectNode(nei, {pc, secondN}, "Branched or ring N-substituents on hydrazides are not supported");
                    if (res.hasError) return res;
                    if (secondN != -1) {
                        res = rejectNode(secondN, {nei}, "Branched or ring N-substituents on hydrazides are not supported");
                        if (res.hasError) return res;
                    }
                }
            }
        } else if (wType == GroupType::SULFONAMIDE || wType == GroupType::SULFINAMIDE) {
            for (size_t i = 0; i < g.nodes[pc].neighbors.size(); ++i) {
                int nei = g.nodes[pc].neighbors[i];
                if (g.nodes[nei].atomicNumber == 16) {
                    for (size_t j = 0; j < g.nodes[nei].neighbors.size(); ++j) {
                        int sNei = g.nodes[nei].neighbors[j];
                        if (g.nodes[sNei].atomicNumber == 7 && g.nodes[nei].bondOrders[j] == 1) {
                            QString name = (wType == GroupType::SULFONAMIDE) ? "sulfonamides" : "sulfinamides";
                            auto res = rejectNode(sNei, {nei}, "Branched or ring N-substituents on " + name + " are not supported");
                            if (res.hasError) return res;
                        }
                    }
                }
            }
        } else {
            for (size_t i = 0; i < g.nodes[pc].neighbors.size(); ++i) {
                int nei = g.nodes[pc].neighbors[i];
                if (wType == GroupType::ALCOHOL && ringNodeSet.count(nei)) continue;
                const char *label = checkedPrincipalHeteroClassLabel(wType, g.nodes[nei].atomicNumber, g.nodes[pc].bondOrders[i]);
                if (label != nullptr) {
                    auto res = rejectNode(nei, {pc}, QStringLiteral("Additional substituents on the principal characteristic group of ") + QString::fromUtf8(label) + QStringLiteral(" are not supported"));
                    if (res.hasError) return res;
                }
            }
        }
    }
    return {false, ""};
}

// A ring-parent AMIDE/THIOAMIDE/SULFONAMIDE/SULFINAMIDE's own principal N
// rejected ANY substituent at all -- checkPrincipalHeteroatomsUnsubstituted's
// only exception is the anilide shape (N fused directly into the SAME ring),
// so even a plain acyclic N-methyl on a ring-parent amide (e.g.
// C1CCCCC1C(=O)NC) was rejected outright. The acyclic narrow block for these
// same four classes (~line 17049 ff.) already builds an "N-<name>" prefix via
// nameBranchGraph for exactly this situation; the ring-parent path never did.
// Scoped to exactly one extra N-substituent (chain or ring, either is fine --
// nameBranchGraph already handles both, confirmed live via the working
// acyclic N-cyclohexylacetamide case) since that's what the acyclic path
// itself supports; N,N-disubstitution is a separate, larger addition left to
// the existing rejection path. Confirmed live bug this fixes: a ring acting
// as BOTH the acyl/sulfonyl parent AND carrying a (possibly also-ring) N-
// substituent fell through every ringCount==2 special case straight into the
// naphthalene-fusion-only handler, rejecting with an unrelated message.
//
// The two sibling copies of checkPrincipalHeteroatomsUnsubstituted's bare
// (principalCarbons, winningType) call -- the bicyclic/fused-ring contexts,
// not this monocyclic one -- were not audited for the same gap; a future
// pass could check whether they need the identical treatment.

QString formatSortedNFragments(const std::vector<std::pair<QString, QString>> &fragments)
{
    if (fragments.empty()) return "";
    std::vector<std::pair<QString, QString>> sorted = fragments;
    std::sort(sorted.begin(), sorted.end(), [](const auto &a, const auto &b) {
        return alphabetizationKey(a.first).toLower() < alphabetizationKey(b.first).toLower();
    });
    QStringList strs;
    for (const auto &f : sorted) strs.append(f.second);
    return strs.join("-");
}

// Prepends an N-substituent prefix right after any leading stereodescriptor "(1R,...)-"
// on a chain parent name, adding a hyphen before a digit-led parent (e.g. "2-ethanamido...").
QString joinNPrefixWithChainName(const QString &nPrefix, QString chainName)
{
    static const QString kStereoChars = QStringLiteral("0123456789,RSrsEZ");
    QString leadStereo;
    if (chainName.startsWith("(")) {
        int closeIdx = chainName.indexOf(")-");
        if (closeIdx > 1) {
            bool allStereoChars = true;
            for (int si = 1; si < closeIdx; ++si) {
                if (!kStereoChars.contains(chainName[si])) {
                    allStereoChars = false;
                    break;
                }
            }
            if (allStereoChars) {
                leadStereo = chainName.left(closeIdx + 2);
                chainName = chainName.mid(closeIdx + 2);
            }
        }
    }
    QString sep = (!chainName.isEmpty() && chainName[0].isDigit()) ? "-" : "";
    return leadStereo + nPrefix + sep + chainName;
}

static bool hasHeavyNeighborOtherThan(const Graph &g, int node, int skip1, int skip2 = -1)
{
    for (int nei : g.nodes[node].neighbors) {
        if (nei != skip1 && nei != skip2 && g.nodes[nei].atomicNumber > 1) return true;
    }
    return false;
}

int countSulfonamidePrincipalNitrogens(const Graph &g, int sNode, const std::set<int> &excludeRingNodes)
{
    int count = 0;
    for (size_t si = 0; si < g.nodes[sNode].neighbors.size(); ++si) {
        int sNei = g.nodes[sNode].neighbors[si];
        if (g.nodes[sNei].atomicNumber == 7 && g.nodes[sNode].bondOrders[si] == 1 && !excludeRingNodes.count(sNei)) {
            if (hasHeavyNeighborOtherThan(g, sNei, sNode)) ++count;
        }
    }
    return count;
}

int countHydrazidePrincipalNitrogens(const Graph &g, int apc, int n1, const std::set<int> &excludeRingNodes)
{
    int n2 = -1;
    for (size_t i = 0; i < g.nodes[n1].neighbors.size(); ++i) {
        int nei = g.nodes[n1].neighbors[i];
        if (nei != apc && g.nodes[nei].atomicNumber == 7 && g.nodes[n1].bondOrders[i] == 1) {
            n2 = nei;
            break;
        }
    }
    int count = 0;
    if (!excludeRingNodes.count(n1) && hasHeavyNeighborOtherThan(g, n1, apc, n2)) ++count;
    if (n2 != -1 && !excludeRingNodes.count(n2) && hasHeavyNeighborOtherThan(g, n2, n1)) ++count;
    return count;
}

// Counts principal nitrogens carrying at least one heavy-atom substituent
// so callers can confirm tryBuildPrincipalNSubstituentPrefix covered every
// substituted N atom (preventing partial truncation on gem-diamines/amidines).
int countSubstitutedPrincipalNitrogens(const Graph &g, const std::set<int> &pCarbons,
                                              const std::set<int> &excludeRingNodes,
                                              GroupType winningType)
{
    int count = 0;
    const bool isSulfAmide = (winningType == GroupType::SULFONAMIDE || winningType == GroupType::SULFINAMIDE);
    for (int apc : pCarbons) {
        for (size_t ni = 0; ni < g.nodes[apc].neighbors.size(); ++ni) {
            int nn = g.nodes[apc].neighbors[ni];
            if (isSulfAmide) {
                if (g.nodes[nn].atomicNumber == 16) {
                    count += countSulfonamidePrincipalNitrogens(g, nn, excludeRingNodes);
                }
                continue;
            }
            if (g.nodes[nn].atomicNumber != 7 || g.nodes[apc].bondOrders[ni] != 1) continue;
            if (winningType == GroupType::HYDRAZIDE) {
                count += countHydrazidePrincipalNitrogens(g, apc, nn, excludeRingNodes);
                continue;
            }
            if (excludeRingNodes.count(nn)) continue;
            if (winningType == GroupType::AMINE && isNonAminePrincipalNitrogen(nn, apc, g)) continue;
            if (hasHeavyNeighborOtherThan(g, nn, apc)) ++count;
        }
    }
    return count;
}

bool parentPrincipalSitesAreEquivalent(const PrincipalSiteEquivQuery &q)
{
    const Graph &g = q.g;
    const int mol = q.mol;
    const auto &principalCarbons = q.principalCarbons;
    const auto &ringNodeSet = q.ringNodeSet;
    const GroupType winningType = q.winningType;
    const auto &allSSSRRings = q.allSSSRRings;
    const auto &siteSubsByPc = q.siteSubsByPc;
    if (mol < 0 || principalCarbons.size() < 2) return true;
    if (principalCarbons.size() > 6) return false;
    auto inAnyRing = [&](int node) -> bool {
        for (const auto &r : allSSSRRings) {
            if (r.count(node)) return true;
        }
        return false;
    };
    std::set<int> removeIndigoSet;
    for (int pc : principalCarbons) {
        std::vector<std::pair<int, int>> nAtts;
        if (winningType == GroupType::AMIDE || winningType == GroupType::THIOAMIDE) {
            for (size_t i = 0; i < g.nodes[pc].neighbors.size(); ++i) {
                int nei = g.nodes[pc].neighbors[i];
                if (g.nodes[nei].atomicNumber == 7 && g.nodes[pc].bondOrders[i] == 1 && !inAnyRing(nei)) {
                    nAtts.push_back({nei, pc});
                }
            }
        } else if (winningType == GroupType::SULFONAMIDE || winningType == GroupType::SULFINAMIDE) {
            for (int nei : g.nodes[pc].neighbors) {
                if (g.nodes[nei].atomicNumber != 16) continue;
                for (size_t j = 0; j < g.nodes[nei].neighbors.size(); ++j) {
                    int sNei = g.nodes[nei].neighbors[j];
                    if (g.nodes[sNei].atomicNumber == 7 && g.nodes[nei].bondOrders[j] == 1 && !inAnyRing(sNei)) {
                        nAtts.push_back({sNei, nei});
                    }
                }
            }
        }
        for (const auto &att : nAtts) {
            int nNode = att.first;
            int attachFromN = att.second;
            for (int ep : g.nodes[nNode].neighbors) {
                if (ep == attachFromN || g.nodes[ep].atomicNumber <= 1) continue;
                std::vector<int> stack{ep};
                std::set<int> visited{nNode, ep};
                while (!stack.empty()) {
                    int cur = stack.back();
                    stack.pop_back();
                    if (ringNodeSet.count(cur) || principalCarbons.count(cur)) return false;
                    if (g.nodes[cur].indigoIdx >= 0) removeIndigoSet.insert(g.nodes[cur].indigoIdx);
                    for (int nb : g.nodes[cur].neighbors) {
                        if (g.nodes[nb].atomicNumber <= 1 || visited.count(nb)) continue;
                        visited.insert(nb);
                        stack.push_back(nb);
                    }
                }
            }
        }
    }
    std::vector<int> pcVec(principalCarbons.begin(), principalCarbons.end());
    for (int pc : pcVec) {
        if (pc < 0 || pc >= static_cast<int>(g.nodes.size()) || g.nodes[pc].indigoIdx < 0) return false;
    }
    std::map<std::vector<std::vector<QString>>, int> patternToTag;
    int nextTag = 200;
    std::vector<int> labels;
    labels.reserve(pcVec.size());
    for (int pc : pcVec) {
        auto it = siteSubsByPc.find(pc);
        if (it == siteSubsByPc.end() || it->second.empty()) {
            labels.push_back(0);
        } else {
            auto [pIt, ins] = patternToTag.try_emplace(it->second, 0);
            if (ins) pIt->second = nextTag++;
            labels.push_back(pIt->second);
        }
    }
    std::sort(labels.begin(), labels.end());
    int permCount = 0;
    std::vector<int> countCheck = labels;
    do {
        if (++permCount > 24) return false;
    } while (std::next_permutation(countCheck.begin(), countCheck.end()));

    std::vector<int> removeIndigo(removeIndigoSet.begin(), removeIndigoSet.end());
    QString firstSmiles;
    do {
        int probe = indigoClone(mol);
        if (probe < 0) return false;
        for (size_t idx = 0; idx < pcVec.size(); ++idx) {
            if (labels[idx] <= 0) continue;
            int a = indigoGetAtom(probe, g.nodes[pcVec[idx]].indigoIdx);
            if (a <= 0) { indigoFree(probe); return false; }
            indigoSetIsotope(a, labels[idx]);
            indigoFree(a);
        }
        if (!removeIndigo.empty()) {
            std::set<int> fullRemSet(removeIndigoSet.begin(), removeIndigoSet.end());
            for (int rIdx : removeIndigo) {
                int ah = indigoGetAtom(probe, rIdx);
                if (ah > 0) {
                    int nIt = indigoIterateNeighbors(ah);
                    if (nIt >= 0) {
                        int nb = 0;
                        while ((nb = indigoNext(nIt)) > 0) {
                            if (indigoAtomicNumber(nb) == 1) {
                                int nbIdx = indigoIndex(nb);
                                int hDeg = 0;
                                bool allInRem = true;
                                int hnIt = indigoIterateNeighbors(nb);
                                if (hnIt >= 0) {
                                    int hnb = 0;
                                    while ((hnb = indigoNext(hnIt)) > 0) {
                                        ++hDeg;
                                        if (!removeIndigoSet.count(indigoIndex(hnb))) allInRem = false;
                                        indigoFree(hnb);
                                    }
                                    indigoFree(hnIt);
                                    if (hnb < 0) allInRem = false;
                                } else {
                                    allInRem = false;
                                }
                                if (hDeg > 0 && allInRem) fullRemSet.insert(nbIdx);
                            }
                            indigoFree(nb);
                        }
                        indigoFree(nIt);
                    }
                    indigoFree(ah);
                }
            }
            std::vector<int> fullRem(fullRemSet.begin(), fullRemSet.end());
            indigoRemoveAtoms(probe, static_cast<int>(fullRem.size()), fullRem.data());
        }
        indigoAromatize(probe);
        const char *cs = indigoCanonicalSmiles(probe);
        if (!cs) { indigoFree(probe); return false; }
        const QString curSmiles = QString::fromUtf8(cs);
        indigoFree(probe);
        if (firstSmiles.isEmpty()) firstSmiles = curSmiles;
        else if (curSmiles != firstSmiles) return false;
    } while (std::next_permutation(labels.begin(), labels.end()));
    return true;
}

} // namespace iupac_core
