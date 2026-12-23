#include "IupacCoreInternal.h"
#include "NameAssembly.h"
#include <algorithm>
#include <climits>

namespace iupac_core {

NSubstituentPrefixResult iupacTryBuildPrincipalNSubPrefixImpl(
    const PrincipalNSubQuery &q)
{
    const auto &g = q.g;
    const auto &principalCarbons = q.principalCarbons;
    GroupType winningType = q.winningType;
    const auto &allSSSRRings = q.allSSSRRings;
    const auto &ringNodeSet = q.ringNodeSet;
    int mol = q.mol;
    const auto &stereoByGraphId = q.stereoByGraphId;
    std::set<int> *handledBranchStereoIds = q.handledBranchStereoIds;
    const auto &branchBondStereo = q.branchBondStereo;
    std::set<std::pair<int, int>> *handledBranchBonds = q.handledBranchBonds;
    const auto &ensureStereoFn = q.ensureStereoFn;
    const std::map<int, int> *parentLocantMap = q.parentLocantMap;
    NSubstituentPrefixResult out;
    if (winningType != GroupType::AMIDE && winningType != GroupType::THIOAMIDE &&
        winningType != GroupType::SULFONAMIDE && winningType != GroupType::SULFINAMIDE &&
        winningType != GroupType::AMINE && winningType != GroupType::HYDRAZIDE) {
        out.handled = true;
        return out;
    }

    ScopedSubordinateAmineTiebreak tiebreakGuard(true);

    auto inAnySSSRRing = [&](int node) -> bool {
        for (const auto &r : allSSSRRings) {
            if (r.count(node)) return true;
        }
        return false;
    };

    ChalcogenOxidationSets emptyChalc = classifyChalcogenOxidationStates(g);
    std::map<int, int> emptySulfonamide, emptySulfinamide;
    populateCarbonSulfonamides(g, emptySulfonamide, emptySulfinamide, allSSSRRings);
    std::set<int> localHandledStereo = handledBranchStereoIds ? *handledBranchStereoIds : std::set<int>();
    std::set<std::pair<int, int>> localHandledBonds = handledBranchBonds ? *handledBranchBonds : std::set<std::pair<int, int>>();

    auto nameNExtraNeighbor = [&](int ext, int nNode, int order) -> QString {
        if (order == 2) {
            bool allowExoImineYlidene = false;
            if (g.nodes[ext].atomicNumber == 6) {
                if (winningType == GroupType::SULFONAMIDE) {
                    allowExoImineYlidene = true;
                } else if (winningType == GroupType::AMINE && !ringNodeSet.empty()) {
                    int extRingCount = 0;
                    int extRingIdx = -1;
                    for (size_t ri = 0; ri < allSSSRRings.size(); ++ri) {
                        if (allSSSRRings[ri].count(ext)) {
                            ++extRingCount;
                            extRingIdx = static_cast<int>(ri);
                        }
                    }
                    if (extRingCount == 1 && extRingIdx >= 0) {
                        bool isNonFusedMono = true;
                        for (size_t rj = 0; rj < allSSSRRings.size(); ++rj) {
                            if (static_cast<int>(rj) == extRingIdx) continue;
                            for (int rn : allSSSRRings[extRingIdx]) {
                                if (allSSSRRings[rj].count(rn)) { isNonFusedMono = false; break; }
                            }
                            if (!isNonFusedMono) break;
                        }
                        allowExoImineYlidene = isNonFusedMono;
                    } else if (extRingCount == 0 && g.nodes[ext].neighbors.size() == 3) {
                        int termNCount = 0;
                        for (size_t ei = 0; ei < g.nodes[ext].neighbors.size(); ++ei) {
                            int en = g.nodes[ext].neighbors[ei];
                            if (en == nNode) continue;
                            if (g.nodes[ext].bondOrders[ei] == 1 && g.nodes[en].atomicNumber == 7 &&
                                g.nodes[en].neighbors.size() == 1 && g.nodes[en].totalH >= 2) {
                                ++termNCount;
                            }
                        }
                        allowExoImineYlidene = (termNCount == 2);
                    }
                }
            }
            if (allowExoImineYlidene) {
                if (ensureStereoFn && molHasStereoOrCisTrans(mol)) {
                    ensureStereoFn();
                }
                std::set<int> forbidden = ringNodeSet;
                forbidden.insert(nNode);
                SubstituentContext ctx{
                    g, mol, allSSSRRings, emptyChalc,
                    emptySulfonamide, emptySulfinamide,
                    stereoByGraphId, ensureStereoFn,
                    handledBranchStereoIds ? &localHandledStereo : nullptr,
                    &branchBondStereo,
                    handledBranchBonds ? &localHandledBonds : nullptr,
                    &forbidden, nullptr, false
                };
                return nameDoubleBondedCarbonYlidene(ext, nNode, forbidden, ctx);
            }
            return "";
        }
        if (order != 1) return "";
        if (g.nodes[ext].atomicNumber == 8 && g.nodes[ext].neighbors.size() == 1) {
            return "hydroxy";
        }
        if (ensureStereoFn && molHasStereoOrCisTrans(mol)) {
            ensureStereoFn();
        }
        QString subName = iupacNameBranchGraph(BranchGraphQuery{g, ext, nNode, allSSSRRings, ringNodeSet, stereoByGraphId, handledBranchStereoIds ? &localHandledStereo : nullptr, mol, branchBondStereo, handledBranchBonds ? &localHandledBonds : nullptr});
        if (!subName.isEmpty()) {
            return iupacSpliceAcyclicBranchStereoImpl(SpliceBranchStereoQuery{subName, g, ext, nNode, allSSSRRings, stereoByGraphId, handledBranchStereoIds ? &localHandledStereo : nullptr, branchBondStereo, handledBranchBonds ? &localHandledBonds : nullptr});
        }

        bool subErr = false;
        std::set<int> forbidden = ringNodeSet;
        forbidden.insert(nNode);
        SubstituentContext ctx{
            g, mol, allSSSRRings, emptyChalc,
            emptySulfonamide, emptySulfinamide,
            stereoByGraphId, ensureStereoFn,
            handledBranchStereoIds ? &localHandledStereo : nullptr,
            &branchBondStereo,
            handledBranchBonds ? &localHandledBonds : nullptr,
            &forbidden, &subErr, false
        };
        subName = nameSubstituentSubtree(ext, nNode, forbidden, ctx);
        if (subErr) return "";
        return subName;
    };

    if (winningType == GroupType::HYDRAZIDE) {
        for (int pc : principalCarbons) {
            int n1 = -1;
            for (size_t i = 0; i < g.nodes[pc].neighbors.size(); ++i) {
                int nei = g.nodes[pc].neighbors[i];
                if (g.nodes[nei].atomicNumber == 7 && g.nodes[pc].bondOrders[i] == 1) {
                    n1 = nei;
                    break;
                }
            }
            if (n1 == -1) continue;
            if (inAnySSSRRing(n1)) return out;
            int n2 = -1;
            for (size_t i = 0; i < g.nodes[n1].neighbors.size(); ++i) {
                int nei = g.nodes[n1].neighbors[i];
                if (nei != pc && g.nodes[nei].atomicNumber == 7 && g.nodes[n1].bondOrders[i] == 1) {
                    n2 = nei;
                    break;
                }
            }
            int pcCovered = 0;
            auto collectOnHydN = [&](int hn, int skip1, int skip2, const QString &loc) -> bool {
                std::vector<QString> subs;
                for (size_t i = 0; i < g.nodes[hn].neighbors.size(); ++i) {
                    int nei = g.nodes[hn].neighbors[i];
                    if (nei == skip1 || nei == skip2 || g.nodes[nei].atomicNumber <= 1) continue;
                    QString sn = nameNExtraNeighbor(nei, hn, g.nodes[hn].bondOrders[i]);
                    if (sn.isEmpty()) return false;
                    subs.push_back(sn);
                }
                if (subs.size() > 2) return false;
                if (!subs.empty()) {
                    ++out.coveredSubstitutedNitrogens;
                    ++pcCovered;
                }
                if (subs.size() == 2 && subs[0] == subs[1]) {
                    out.fragments.push_back({subs[0], loc + "," + loc + "-" + formatMultipliedComplexOrSimpleSubstituent(2, subs[0])});
                } else {
                    for (const QString &sn : subs) out.fragments.push_back({sn, loc + "-" + sn});
                }
                return true;
            };
            if (!collectOnHydN(n1, pc, n2, "N")) return out;
            if (n2 != -1) {
                if (inAnySSSRRing(n2)) return out;
                if (!collectOnHydN(n2, n1, -1, "N'")) return out;
            }
            if (pcCovered > 1) return out; // substituents on both nitrogens of one hydrazide unsupported
        }
        if (principalCarbons.size() > 1 && out.coveredSubstitutedNitrogens > 0) return out;
        if (handledBranchStereoIds) *handledBranchStereoIds = std::move(localHandledStereo);
        if (handledBranchBonds) *handledBranchBonds = std::move(localHandledBonds);
        out.handled = true;
        return out;
    }

    struct NSubGroup {
        std::vector<QString> subs;
        QString minAlphaKey;
        int parentLocant = -1;
    };
    std::vector<NSubGroup> substitutedGroups;
    size_t totalPrincipalNitrogens = 0;
    std::map<int, std::vector<std::vector<QString>>> siteSubsByPc;

    auto resolvePrincipalLocant = [&](int pc) -> int {
        if (!parentLocantMap) return -1;
        auto pIt = parentLocantMap->find(pc);
        if (pIt != parentLocantMap->end()) return pIt->second;
        if (!ringNodeSet.empty() && (winningType == GroupType::AMIDE || winningType == GroupType::THIOAMIDE)) {
            for (size_t k = 0; k < g.nodes[pc].neighbors.size(); ++k) {
                int rNei = g.nodes[pc].neighbors[k];
                if (ringNodeSet.count(rNei) && g.nodes[pc].bondOrders[k] == 1) {
                    auto rIt = parentLocantMap->find(rNei);
                    if (rIt != parentLocantMap->end()) return rIt->second;
                }
            }
        }
        return -1;
    };

    for (int pc : principalCarbons) {
        std::vector<std::pair<int, int>> nAttachments; // (nNode, attachFromN)
        bool sawExternalRingN = false;
        if (winningType == GroupType::AMIDE || winningType == GroupType::THIOAMIDE || winningType == GroupType::AMINE) {
            for (size_t i = 0; i < g.nodes[pc].neighbors.size(); ++i) {
                int nei = g.nodes[pc].neighbors[i];
                if (g.nodes[nei].atomicNumber == 7 && g.nodes[pc].bondOrders[i] == 1) {
                    if (winningType == GroupType::AMINE) {
                        if (ringNodeSet.count(nei) || inAnySSSRRing(nei)) continue;
                        if (isNitroNitrogen(nei, pc, g) || isNitrosoNitrogen(nei, pc, g) ||
                            isAzideNitrogen(nei, pc, g) || isIsocyanateNitrogen(nei, pc, g) ||
                            isAzoNitrogen(nei, pc, g)) continue;
                    } else if (!inAnySSSRRing(pc) && inAnySSSRRing(nei)) {
                        if (!ringNodeSet.count(nei)) sawExternalRingN = true;
                        continue;
                    }
                    nAttachments.push_back({nei, pc});
                }
            }
        } else {
            // SULFONAMIDE/SULFINAMIDE: the principal carbon bonds to S, and the
            // amide-style N hangs off that S, not off pc directly.
            for (int nei : g.nodes[pc].neighbors) {
                if (g.nodes[nei].atomicNumber != 16) continue;
                for (size_t j = 0; j < g.nodes[nei].neighbors.size(); ++j) {
                    int sNei = g.nodes[nei].neighbors[j];
                    if (g.nodes[sNei].atomicNumber == 7 && g.nodes[nei].bondOrders[j] == 1) {
                        nAttachments.push_back({sNei, nei});
                    }
                }
            }
        }
        if (nAttachments.empty()) {
            if (sawExternalRingN) return out;
            continue;
        }
        for (const auto &att : nAttachments) {
            int nNode = att.first;
            int attachFromN = att.second;
            if (inAnySSSRRing(nNode)) return out;
            ++totalPrincipalNitrogens;

            std::vector<std::pair<int, int>> extra; // (nodeIdx, bondOrder)
            for (size_t j = 0; j < g.nodes[nNode].neighbors.size(); ++j) {
                int nei = g.nodes[nNode].neighbors[j];
                if (nei == attachFromN) continue;
                if (g.nodes[nei].atomicNumber > 1) extra.push_back({nei, g.nodes[nNode].bondOrders[j]});
            }
            if (extra.empty()) continue; // plain NH2/NH- -- nothing to add
            if (extra.size() > 2) return out;

            NSubGroup grp;
            grp.parentLocant = resolvePrincipalLocant(pc);
            for (const auto &ep : extra) {
                QString subName = nameNExtraNeighbor(ep.first, nNode, ep.second);
                if (subName.isEmpty()) return out;
                grp.subs.push_back(subName);
            }
            std::sort(grp.subs.begin(), grp.subs.end(), [](const QString &a, const QString &b) {
                return alphabetizationKey(a).toLower() < alphabetizationKey(b).toLower();
            });
            grp.minAlphaKey = alphabetizationKey(grp.subs[0]).toLower();
            siteSubsByPc[pc].push_back(grp.subs);
            substitutedGroups.push_back(std::move(grp));
        }
    }

    const bool isPolyAmine = (winningType == GroupType::AMINE);
    const bool isPolyAmide = (winningType == GroupType::AMIDE || winningType == GroupType::THIOAMIDE ||
                              winningType == GroupType::SULFONAMIDE || winningType == GroupType::SULFINAMIDE);
    if ((isPolyAmine || isPolyAmide) && ringNodeSet.empty() && principalCarbons.size() >= 2 && !substitutedGroups.empty() &&
        parentLocantMap == nullptr) {
        return out;
    }
    bool useLocantSuperscript = false;
    if (parentLocantMap && (isPolyAmine || isPolyAmide) &&
        principalCarbons.size() >= 2 && !substitutedGroups.empty()) {
        bool allHaveLoc = true;
        int minPrincipalLocant = INT_MAX;
        for (int pc : principalCarbons) {
            const int pl = resolvePrincipalLocant(pc);
            if (pl > 0) minPrincipalLocant = std::min(minPrincipalLocant, pl);
            else allHaveLoc = false;
        }
        std::set<int> distinctLocs;
        for (const auto &grp : substitutedGroups) {
            if (grp.parentLocant <= 0) { allHaveLoc = false; break; }
            distinctLocs.insert(grp.parentLocant);
        }
        if ((isPolyAmine || isPolyAmide) && ringNodeSet.empty() && (!allHaveLoc || minPrincipalLocant == INT_MAX)) {
            return out;
        }
        if (allHaveLoc && minPrincipalLocant < INT_MAX) {
            bool allSameSubs = true;
            for (size_t gi = 1; gi < substitutedGroups.size(); ++gi) {
                if (substitutedGroups[gi].subs != substitutedGroups[0].subs) {
                    allSameSubs = false;
                    break;
                }
            }
            const bool everySiteIdenticallySubstituted =
                (substitutedGroups.size() == totalPrincipalNitrogens &&
                 substitutedGroups.size() == principalCarbons.size() &&
                 distinctLocs.size() == principalCarbons.size() &&
                 allSameSubs);
            if (isPolyAmine && ringNodeSet.empty()) {
                useLocantSuperscript = (principalCarbons.size() > 2) ||
                    (totalPrincipalNitrogens > 2) || !everySiteIdenticallySubstituted;
            } else if (isPolyAmide) {
                for (auto &skv : siteSubsByPc) std::sort(skv.second.begin(), skv.second.end());
                if (!everySiteIdenticallySubstituted &&
                    !parentPrincipalSitesAreEquivalent(PrincipalSiteEquivQuery{
                        g, mol, principalCarbons, ringNodeSet, winningType, allSSSRRings, siteSubsByPc})) {
                    useLocantSuperscript = true;
                }
            } else {
                for (auto &skv : siteSubsByPc) std::sort(skv.second.begin(), skv.second.end());
                if (substitutedGroups.size() >= 2) {
                    if (!everySiteIdenticallySubstituted &&
                        !parentPrincipalSitesAreEquivalent(PrincipalSiteEquivQuery{
                            g, mol, principalCarbons, ringNodeSet, winningType, allSSSRRings, siteSubsByPc})) {
                        useLocantSuperscript = true;
                    }
                } else if (substitutedGroups[0].parentLocant != minPrincipalLocant) {
                    useLocantSuperscript = true;
                }
            }
        }
    }

    if (substitutedGroups.size() > 1) {
        std::sort(substitutedGroups.begin(), substitutedGroups.end(), [&](const NSubGroup &a, const NSubGroup &b) {
            if (useLocantSuperscript && a.parentLocant != b.parentLocant) return a.parentLocant < b.parentLocant;
            if (a.subs.size() != b.subs.size()) return a.subs.size() > b.subs.size();
            if (a.minAlphaKey != b.minAlphaKey) return a.minAlphaKey < b.minAlphaKey;
            for (size_t k = 0; k < a.subs.size(); ++k) {
                const QString ka = alphabetizationKey(a.subs[k]).toLower();
                const QString kb = alphabetizationKey(b.subs[k]).toLower();
                if (ka != kb) return ka < kb;
                if (a.subs[k] != b.subs[k]) return a.subs[k] < b.subs[k];
            }
            return false;
        });
    }

    out.coveredSubstitutedNitrogens = static_cast<int>(substitutedGroups.size());
    std::map<QString, QStringList> locantsBySub;
    if (useLocantSuperscript) {
        std::map<int, int> seenAtLoc;
        for (size_t gi = 0; gi < substitutedGroups.size(); ++gi) {
            int pLoc = substitutedGroups[gi].parentLocant;
            int primes = seenAtLoc[pLoc]++;
            QString loc = QString("N^{%1}").arg(pLoc) + QString(primes, '\'');
            for (const QString &sn : substitutedGroups[gi].subs) {
                locantsBySub[sn].append(loc);
            }
        }
    } else {
        for (size_t gi = 0; gi < substitutedGroups.size(); ++gi) {
            QString loc = "N" + QString(static_cast<int>(gi), '\'');
            for (const QString &sn : substitutedGroups[gi].subs) {
                locantsBySub[sn].append(loc);
            }
        }
    }
    for (const auto &kv : locantsBySub) {
        const QString &sn = kv.first;
        const QStringList &locs = kv.second;
        if (locs.size() > 1) {
            out.fragments.push_back({sn, locs.join(",") + "-" + formatMultipliedComplexOrSimpleSubstituent(locs.size(), sn)});
        } else {
            out.fragments.push_back({sn, locs[0] + "-" + sn});
        }
    }

    if (handledBranchStereoIds) *handledBranchStereoIds = std::move(localHandledStereo);
    if (handledBranchBonds) *handledBranchBonds = std::move(localHandledBonds);
    out.handled = true;
    return out;
}

// Phase 52 / Phase 54 (P-44.1.1 chain-wins case): when a chain-attached
// principal group of the most-senior class outnumbers the ring-attached
// instances of that class, the chain is the senior parent structure and the
// ring is cited as a substituent prefix on it. As of Phase 54 this is no longer
// acid-only: `winningType` selects the winning class, and naming is delegated
// to the generalized nameAcyclicChainParentWithSubstituents, which handles the
// principal-locant list and the per-class suffix for ACID, AMIDE, NITRILE,
// ALDEHYDE, KETONE, ALCOHOL, THIOL and AMINE. Other classes (ESTER, ACYL_HALIDE,
// SULFONIC_ACID, BORONIC_ACID, THIAL, THIONE, PHOSPHINE) are deliberately out
// of scope and rejected by the caller (see the supported-class set at both
// call sites in generateName). Returns the full name on success, or "" on
// failure (e.g. multiple ring<->chain attachments, or an unsupported ring).

// Thin wrapper around nameAcyclicChainParentWithSubstituents for the legacy
// acid-anhydride halves (seed = single carboxyl carbon, principal = {start}).
// No default on extraSubstituents -- callers outside the anonymous namespace
// (generateName) must pass {} explicitly.
QString nameAcidChainFrom(const Graph &g, int startCarbon, const std::set<int> &excludeNodes,
                          const std::vector<std::pair<int, QString>> &extraSubstituents, int mol) {
    if (startCarbon < 0 || startCarbon >= static_cast<int>(g.nodes.size())) return "";
    if (g.nodes[startCarbon].atomicNumber != 6) return "";
    std::set<int> seed = {startCarbon};
    std::set<int> principal = {startCarbon};
    return iupacNameAcyclicChainParentImpl(AcyclicChainParentQuery{g, seed, principal, excludeNodes, extraSubstituents, GroupType::ACID, -1, mol, {}, {}, nullptr, {}, nullptr, nullptr});
}

} // namespace iupac_core
