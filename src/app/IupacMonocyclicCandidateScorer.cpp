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

bool iupacScoreAndSelectMonocyclicCandidate(const FusedRuntimeEnv &env, const Phase2CallbackEnv &p2,
                                            MonocyclicWorkState &st) {
    const int mol = env.mol;
    const auto &indigoToGraphIdx = env.indigoToGraphIdx;
    const Graph &g = env.g;
    auto &stereoByGraphId = env.stereoByGraphId;
    const auto &ensureStereo = env.ensureStereo;
    const auto &allSSSRNodes = env.allSSSRNodes;
    const auto &allSSSRRings = env.allSSSRRings;
    const int localMultAttachIndigoIdx = env.localMultAttachIndigoIdx;
    const int activeNOxideIndigoIdx = iupacGetActiveNOxideIndigoIdxForMol(mol);
    int *localOutMultAttachLocant = env.localOutMultAttachLocant;
    const auto &carbonAzide = env.fg.carbonAzide;
    const auto &carbonSulfonamide = env.fg.carbonSulfonamide;
    const auto &carbonSulfinamide = env.fg.carbonSulfinamide;
    const auto &thioetherSulfurs = env.thioetherSulfurs;
    const auto &sulfoxideSulfurs = env.sulfoxideSulfurs;
    const auto &sulfoneSulfurs = env.sulfoneSulfurs;
    const auto &disulfideSulfurs = env.disulfideSulfurs;
    const auto &selenoetherSeleniums = env.selenoetherSeleniums;
    const auto &selenoxideSeleniums = env.selenoxideSeleniums;
    const auto &selenoneSeleniums = env.selenoneSeleniums;
    const auto &telluroetherTelluriums = env.telluroetherTelluriums;
    const auto &telluroxideTelluriums = env.telluroxideTelluriums;
    const auto &telluroneTelluriums = env.telluroneTelluriums;
    auto &phase2ForcedRingSubstituentNames = p2.phase2ForcedRingSubstituentNames;
    auto &phase2ForcedHandledStereoIds = p2.phase2ForcedHandledStereoIds;
    auto &phase2ForcedHandledBranchBonds = p2.phase2ForcedHandledBranchBonds;
    auto &ringNodeSet = st.ringNodeSet;
    auto &ringSize = st.ringSize;
    auto &ringBonds = st.ringBonds;
    auto &rType = st.rType;
    auto &monocyclicHydroNodes = st.monocyclicHydroNodes;
    auto &winningType = st.winningType;
    auto &principalCarbons = st.principalCarbons;
    auto &ringCandidates = st.ringCandidates;
    auto &branchBondStereo = st.branchBondStereo;
    auto &ringSignatures = st.ringSignatures;
    auto &bestSig = st.bestSig;
    auto &etherOxygens = st.fgc.etherOxygens;
    using RingSignature = MonocyclicRingSignature;
    struct CachedMonoSubEdge {
        QString name;
        std::set<int> stereoIds;
        std::set<std::pair<int, int>> bondIds;
        bool err = false;
    };
    std::map<std::pair<int, int>, CachedMonoSubEdge> monoSubEdgeCache;

    for (const auto &cand : ringCandidates) {
        RingSignature sig;
        sig.ringChain = cand;
        std::map<int, int> locantMap;
        for (int i = 0; i < ringSize; ++i) {
            locantMap[cand[i]] = i + 1;
            int nodeIdx = cand[i];
            int z = g.nodes[nodeIdx].atomicNumber;
            if (z != 6) {
                int locant = i + 1;
                sig.heteroatomLocants.push_back(locant);
                // P-22.2.2.1.3: use full citation-order seniority rank
                sig.heteroatomSeniorityAtLocants.push_back(hwSeniorityRank(z));
            }
        }
        sig.hydroLocants.clear();
        for (int node : monocyclicHydroNodes) {
            sig.hydroLocants.push_back(locantMap[node]);
        }
        std::sort(sig.hydroLocants.begin(), sig.hydroLocants.end());
        if ((rType == RingType::PYRAN || rType == RingType::THIOPYRAN) &&
            (sig.hydroLocants.size() == 1 || sig.hydroLocants.size() == 3)) {
            if (winningType == GroupType::KETONE) {
                for (int node : monocyclicHydroNodes) {
                    if (!principalCarbons.count(node)) continue;
                    int loc = locantMap[node];
                    if ((loc == 2 || loc == 4 || loc == 6) && (sig.indicatedH == 0 || loc < sig.indicatedH)) {
                        sig.indicatedH = loc;
                    }
                }
            }
            if (sig.indicatedH == 0) {
                for (int l : sig.hydroLocants) {
                    if (l == 2 || l == 4 || l == 6) {
                        sig.indicatedH = l;
                        break;
                    }
                }
            }
        }
        if (localMultAttachIndigoIdx >= 0 && indigoToGraphIdx.count(localMultAttachIndigoIdx)) {
            int multNode = indigoToGraphIdx.at(localMultAttachIndigoIdx);
            if (locantMap.count(multNode)) {
                sig.multAttachLocant = locantMap[multNode];
                sig.substituentLocants.push_back(sig.multAttachLocant);
            }
        }
        if (activeNOxideIndigoIdx >= 0 && indigoToGraphIdx.count(activeNOxideIndigoIdx)) {
            int nOxNode = indigoToGraphIdx.at(activeNOxideIndigoIdx);
            if (locantMap.count(nOxNode)) {
                sig.nOxideLocant = locantMap[nOxNode];
            }
        }

        for (int pC : principalCarbons) {
            if (ringNodeSet.count(pC)) {
                sig.principalLocants.push_back(locantMap[pC]);
            } else {
                for (int nei : g.nodes[pC].neighbors) {
                    if (ringNodeSet.count(nei)) {
                        sig.principalLocants.push_back(locantMap[nei]);
                        break;
                    }
                }
            }
        }
        std::sort(sig.principalLocants.begin(), sig.principalLocants.end());

        if (rType == RingType::CYCLOALKENE) {
            for (const auto &rb : ringBonds) {
                if (rb.order == 2) {
                    int l1 = locantMap[rb.u];
                    int l2 = locantMap[rb.v];
                    int bLoc = std::min(l1, l2);
                    if ((l1 == 1 && l2 == ringSize) || (l1 == ringSize && l2 == 1)) bLoc = ringSize;
                    sig.doubleBondLocants.push_back(bLoc);
                }
            }
            std::sort(sig.doubleBondLocants.begin(), sig.doubleBondLocants.end());
        } else if (rType == RingType::LARGE_HETEROCYCLE) {
            bool hasArom = false;
            for (const auto &rb : ringBonds) {
                if (rb.order == 4) hasArom = true;
            }
            if (hasArom) {
                std::vector<int> spareValence(ringSize);
                int zeroSpareCount = 0;
                for (int i = 0; i < ringSize; ++i) {
                    int z = g.nodes[cand[i]].atomicNumber;
                    if (z == 8 || z == 16 || z == 34 || z == 52) {
                        spareValence[i] = 0;
                        zeroSpareCount++;
                    } else {
                        spareValence[i] = 1;
                    }
                }
                
                if (zeroSpareCount > 0) {
                    int startIdx = 0;
                    while (spareValence[startIdx] != 0) startIdx++;
                    
                    int runLength = 0;
                    for (int i = 1; i <= ringSize; ++i) {
                        int idx = (startIdx + i) % ringSize;
                        if (spareValence[idx] == 1) {
                            runLength++;
                        } else {
                            if (runLength > 0) {
                                int runStart = (idx - runLength + ringSize) % ringSize;
                                for (int k = 0; k < runLength / 2; ++k) {
                                    int dbIdx = (runStart + 2 * k) % ringSize;
                                    sig.doubleBondLocants.push_back(dbIdx + 1);
                                }
                            }
                            runLength = 0;
                        }
                    }
                } else {
                    for (int k = 0; k < ringSize / 2; ++k) {
                        sig.doubleBondLocants.push_back(1 + 2 * k);
                    }
                }
                std::sort(sig.doubleBondLocants.begin(), sig.doubleBondLocants.end());
            } else {
                for (const auto &rb : ringBonds) {
                    int l1 = locantMap[rb.u];
                    int l2 = locantMap[rb.v];
                    int bLoc = std::min(l1, l2);
                    if ((l1 == 1 && l2 == ringSize) || (l1 == ringSize && l2 == 1)) bLoc = ringSize;
                    if (rb.order == 2) {
                        sig.doubleBondLocants.push_back(bLoc);
                    } else if (rb.order == 3) {
                        sig.tripleBondLocants.push_back(bLoc);
                    }
                }
                std::sort(sig.doubleBondLocants.begin(), sig.doubleBondLocants.end());
                std::sort(sig.tripleBondLocants.begin(), sig.tripleBondLocants.end());
            }
        }

        ChalcogenOxidationSets phase2Chalc{
            thioetherSulfurs, sulfoxideSulfurs, sulfoneSulfurs,
            selenoetherSeleniums, selenoxideSeleniums, selenoneSeleniums,
            telluroetherTelluriums, telluroxideTelluriums, telluroneTelluriums,
            disulfideSulfurs
        };
        bool phase2SubErr = false;
        SubstituentContext phase2SubCtx{
            g, mol, allSSSRRings, phase2Chalc,
            carbonSulfonamide, carbonSulfinamide,
            stereoByGraphId, ensureStereo, &sig.handledBranchStereoIds,
            &branchBondStereo, &sig.handledBranchBonds,
            &ringNodeSet, &phase2SubErr, true
        };

        for (int i = 0; i < ringSize; ++i) {
            int rNode = cand[i];
            int locant = i + 1;
            bool isPrincipalRNode = (ringNodeSet.count(rNode) > 0 && principalCarbons.count(rNode) > 0);

            for (size_t j = 0; j < g.nodes[rNode].neighbors.size(); ++j) {
                int nei = g.nodes[rNode].neighbors[j];
                int order = g.nodes[rNode].bondOrders[j];
                if (ringNodeSet.count(nei)) continue;

                if (winningType != GroupType::NONE) {
                    if ((winningType == GroupType::ALCOHOL || winningType == GroupType::KETONE || winningType == GroupType::THIONE || winningType == GroupType::AMINE || winningType == GroupType::IMINE || winningType == GroupType::SULFONIC_ACID || winningType == GroupType::SULFONAMIDE || winningType == GroupType::SULFONYL_HALIDE || winningType == GroupType::SULFINIC_ACID || winningType == GroupType::SULFINAMIDE || winningType == GroupType::SULFINYL_HALIDE || winningType == GroupType::THIOL || winningType == GroupType::SELENOL || winningType == GroupType::TELLUROL || winningType == GroupType::HYDROPEROXIDE || winningType == GroupType::BORONIC_ACID || winningType == GroupType::BORINIC_ACID || winningType == GroupType::PHOSPHONIC_ACID || winningType == GroupType::PHOSPHONIC_DIHALIDE || winningType == GroupType::ARSONIC_ACID || winningType == GroupType::ARSONIC_DIHALIDE || winningType == GroupType::STIBONIC_ACID || winningType == GroupType::STIBINIC_ACID) && isPrincipalRNode) {
                        int nz = g.nodes[nei].atomicNumber;
                        bool isAzide = (carbonAzide.count(rNode) && std::find(carbonAzide.at(rNode).begin(), carbonAzide.at(rNode).end(), nei) != carbonAzide.at(rNode).end());
                        if (!isAzide && (nz == 7 || nz == 8 || nz == 16 || nz == 34 || nz == 52 || nz == 15 || nz == 33 || nz == 51 || (nz == 5 && winningType == GroupType::BORONIC_ACID))) continue;
                    }
                    if (principalCarbons.count(nei) > 0) {
                        bool isSingleHeteroatomClass = (winningType == GroupType::ALCOHOL || winningType == GroupType::THIOL ||
                                                         winningType == GroupType::SELENOL || winningType == GroupType::TELLUROL ||
                                                         winningType == GroupType::HYDROPEROXIDE);
                        if (isSingleHeteroatomClass) {
                            int heavyNeighborCount = 0;
                            for (int nn : g.nodes[nei].neighbors) {
                                if (g.nodes[nn].atomicNumber != 1) heavyNeighborCount++;
                            }
                            if (heavyNeighborCount > 2) {
                                { st.earlyResult = IupacResult{false, "", "Ring substituent bearing the principal group also carries additional substituent structure beyond the principal group itself; this is not supported."}; return false; }
                            }
                        }
                        continue;
                    }
                }

                int nz = g.nodes[nei].atomicNumber;
                QString subName;
                auto forcedIt = phase2ForcedRingSubstituentNames.find({rNode, nei});
                if (forcedIt != phase2ForcedRingSubstituentNames.end()) {
                    subName = forcedIt->second;
                    sig.handledBranchStereoIds.insert(phase2ForcedHandledStereoIds.begin(), phase2ForcedHandledStereoIds.end());
                    sig.handledBranchBonds.insert(phase2ForcedHandledBranchBonds.begin(), phase2ForcedHandledBranchBonds.end());
                }
                if (!subName.isEmpty()) {
                    if (subName.startsWith("(") && subName.endsWith(")")) {
                        QString inner = subName.mid(1, subName.length() - 2);
                        if (!inner.isEmpty() && !inner[0].isDigit() && !inner.contains("oxo") &&
                            !inner.contains('(') && !inner.contains('[') && !inner.contains('{')) {
                            subName = inner;
                        }
                    }
                } else {
                    bool skipPrincipal = false;
                    if (nz == 8 && order == 1 && !etherOxygens.count(nei) && winningType == GroupType::ALCOHOL &&
                        (g.nodes[nei].totalH >= 1 || g.nodes[nei].neighbors.size() == 1)) {
                        skipPrincipal = true;
                    } else if (g.nodes[rNode].atomicNumber == 6 &&
                               ((nz == 8 && order == 2 && (winningType == GroupType::ALDEHYDE || winningType == GroupType::KETONE)) ||
                                (nz == 16 && order == 2 && (winningType == GroupType::THIAL || winningType == GroupType::THIONE)))) {
                        skipPrincipal = true;
                    } else if (nz == 7 && order == 1 && !allSSSRNodes.count(nei) && winningType == GroupType::AMINE) {
                        bool isDirectNPrefix = carbonAzide.count(rNode) && ringNodeSet.count(rNode) > 0 &&
                                               std::find(carbonAzide.at(rNode).begin(), carbonAzide.at(rNode).end(), nei) != carbonAzide.at(rNode).end();
                        isDirectNPrefix = isDirectNPrefix || isIsocyanateNitrogen(nei, rNode, g) ||
                                          isNitroNitrogen(nei, rNode, g) || isNitrosoNitrogen(nei, rNode, g) ||
                                          isAzoNitrogen(nei, rNode, g) || isTriazenylNitrogen(nei, rNode, g);
                        if (!isDirectNPrefix) skipPrincipal = true;
                    }
                    if (!skipPrincipal) {
                        auto mKey = std::make_pair(rNode, nei);
                        auto mIt = monoSubEdgeCache.find(mKey);
                        if (mIt == monoSubEdgeCache.end()) {
                            CachedMonoSubEdge entry;
                            ChalcogenOxidationSets localMonoChalc{
                                thioetherSulfurs, sulfoxideSulfurs, sulfoneSulfurs,
                                selenoetherSeleniums, selenoxideSeleniums, selenoneSeleniums,
                                telluroetherTelluriums, telluroxideTelluriums, telluroneTelluriums,
                                disulfideSulfurs
                            };
                            SubstituentContext localMonoCtx{
                                g, mol, allSSSRRings, localMonoChalc,
                                carbonSulfonamide, carbonSulfinamide,
                                stereoByGraphId, ensureStereo, &entry.stereoIds,
                                &branchBondStereo, &entry.bondIds,
                                &ringNodeSet, &entry.err, true
                            };
                            {
                                ScopedSubordinateAmineTiebreak tiebreakGuard(true);
                                entry.name = nameSubstituentSubtree(nei, rNode, ringNodeSet, localMonoCtx);
                            }
                            mIt = monoSubEdgeCache.emplace(mKey, std::move(entry)).first;
                        }
                        if (mIt->second.err) {
                            { st.earlyResult = IupacResult{false, "", "N-substituted amino ring substituents are not supported"}; return false; }
                        }
                        subName = mIt->second.name;
                        sig.handledBranchStereoIds.insert(mIt->second.stereoIds.begin(), mIt->second.stereoIds.end());
                        sig.handledBranchBonds.insert(mIt->second.bondIds.begin(), mIt->second.bondIds.end());
                    }
                }

                if (!subName.isEmpty()) {
                    sig.substituentLocants.push_back(locant);
                    sig.namedSubstituents.push_back({subName, locant});
                } else {
                    StereoResult ezRes = iupacProcessDoubleBondStereoImpl(DoubleBondStereoQuery{mol, g, ringNodeSet, {}, stereoByGraphId, branchBondStereo, true, allSSSRNodes});
                    if (!ezRes.ok) {
                        { st.earlyResult = IupacResult{false, "", ezRes.error}; return false; }
                    }
                    { st.earlyResult = IupacResult{false, "", "Unrecognized or unsupported substituent on ring."}; return false; }
                }
            }
        }
        std::sort(sig.substituentLocants.begin(), sig.substituentLocants.end());
        ringSignatures.push_back(sig);
    }

    if (ringSignatures.size() > 1 && molHasStereoOrCisTrans(mol)) {
        ensureStereo();
    }
    auto bestIt = std::min_element(ringSignatures.begin(), ringSignatures.end(),
        [&](const RingSignature &a, const RingSignature &b) {
            if (a.heteroatomLocants != b.heteroatomLocants) return a.heteroatomLocants < b.heteroatomLocants;
            if (a.heteroatomSeniorityAtLocants != b.heteroatomSeniorityAtLocants) return a.heteroatomSeniorityAtLocants < b.heteroatomSeniorityAtLocants;
            if (a.principalLocants != b.principalLocants) return a.principalLocants < b.principalLocants;
            if (a.indicatedH != b.indicatedH) return a.indicatedH < b.indicatedH;
            // Theme 4: lowest-locants tiebreak for the hydro-prefix positions
            // (P-31.1.4.3) -- otherwise two candidates tied on every other
            // criterion (e.g. an unsubstituted dihydropyridine, where both
            // the fwd and bwd rotation seed from the same heteroatom locant
            // 1) fall through to arbitrary candidate-vector order.
            if (a.hydroLocants != b.hydroLocants) return a.hydroLocants < b.hydroLocants;
            if (a.doubleBondLocants != b.doubleBondLocants) return a.doubleBondLocants < b.doubleBondLocants;
            if (a.tripleBondLocants != b.tripleBondLocants) return a.tripleBondLocants < b.tripleBondLocants;
            if (a.substituentLocants != b.substituentLocants) return a.substituentLocants < b.substituentLocants;

            if (!a.namedSubstituents.empty() || !b.namedSubstituents.empty()) {
                auto aKey = buildAlphabeticalLocantKey(a.namedSubstituents);
                auto bKey = buildAlphabeticalLocantKey(b.namedSubstituents);
                if (aKey != bKey) return aKey < bKey;
            }
            if (principalCarbons.size() >= 2 &&
                (winningType == GroupType::AMIDE || winningType == GroupType::THIOAMIDE ||
                 winningType == GroupType::SULFONAMIDE || winningType == GroupType::SULFINAMIDE)) {
                auto buildNSupKey = [&](const std::vector<int> &rc) {
                    std::map<int, int> lm;
                    for (int idx = 0; idx < static_cast<int>(rc.size()); ++idx) lm[rc[idx]] = idx + 1;
                    NSubstituentPrefixResult nRes = iupacTryBuildPrincipalNSubPrefixImpl(PrincipalNSubQuery{
                        g, principalCarbons, winningType, allSSSRRings, ringNodeSet, mol,
                        stereoByGraphId, nullptr, branchBondStereo, nullptr, ensureStereo, &lm});
                    static const QRegularExpression reNSup(QStringLiteral("N\\^\\{(\\d+)\\}"));
                    std::vector<int> citSup;
                    QString joined;
                    for (const auto &fr : nRes.fragments) {
                        joined += fr.first + "=" + fr.second + ";";
                        auto it = reNSup.globalMatch(fr.first);
                        while (it.hasNext()) citSup.push_back(it.next().captured(1).toInt());
                    }
                    std::vector<int> sortedSup = citSup;
                    std::sort(sortedSup.begin(), sortedSup.end());
                    return std::make_tuple(std::move(sortedSup), std::move(citSup), std::move(joined));
                };
                const auto aNSup = buildNSupKey(a.ringChain);
                const auto bNSup = buildNSupKey(b.ringChain);
                if (aNSup != bNSup) return aNSup < bNSup;
            }
            if (a.nOxideLocant != b.nOxideLocant) return a.nOxideLocant < b.nOxideLocant;
            if (a.multAttachLocant != b.multAttachLocant) return a.multAttachLocant < b.multAttachLocant;
            if (!stereoByGraphId.empty()) {
                auto aSt = buildAtomListStereoKey(a.ringChain, stereoByGraphId);
                auto bSt = buildAtomListStereoKey(b.ringChain, stereoByGraphId);
                if (aSt != bSt) return aSt < bSt;
            }
            return false;
        });

    if (ringSignatures.empty() || bestIt == ringSignatures.end()) {
        st.earlyResult = IupacResult{false, "", "No valid ring numbering candidate."};
        return false;
    }
    st.bestSig = *bestIt;
    if (localOutMultAttachLocant) {
        *localOutMultAttachLocant = st.bestSig.multAttachLocant;
    }
    return true;
}

} // namespace iupac_core
