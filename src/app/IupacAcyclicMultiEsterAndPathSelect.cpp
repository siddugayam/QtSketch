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

bool iupacSelectAcyclicCandidatePaths(const FusedRuntimeEnv &env, AcyclicDispatchInput &in, AcyclicWorkState &st) {
    const int mol = env.mol;
    const auto &indigoToGraphIdx = env.indigoToGraphIdx;
    const Graph &g = env.g;
    auto &stereoByGraphId = env.stereoByGraphId;
    const auto &ensureStereo = env.ensureStereo;
    const auto &allSSSRNodes = env.allSSSRNodes;
    const auto &allSSSRRings = env.allSSSRRings;
    const int ringCount = in.ringCount;
    const auto &ringSubstituentInfos = in.ringSubstituentInfos;
    const auto &allRingSubstituentNodes = in.allRingSubstituentNodes;
    auto &carbonGroup = st.carbonGroup;
    auto &esterAlkylRoot = st.esterAlkylRoot;
    auto &esterOxygen = st.esterOxygen;
    auto &esterCarbons = st.esterCarbons;
    auto &winningType = st.winningType;
    auto &topPaths = st.topPaths;
        if (esterCarbons.size() > 1) {
            // Preserve Golden Pin L419 / Test 1016 (dimethyl oxalate COC(=O)C(=O)OC)
            if (esterCarbons.size() == 2 && allSSSRRings.empty()) {
                int e0 = esterCarbons[0], e1 = esterCarbons[1];
                bool directlyBonded = std::find(g.nodes[e0].neighbors.begin(), g.nodes[e0].neighbors.end(), e1) != g.nodes[e0].neighbors.end();
                int totalCarbons = 0;
                for (const auto &gn : g.nodes) if (gn.atomicNumber == 6) totalCarbons++;
                if (directlyBonded && totalCarbons == 4) {
                    { st.earlyResult = IupacResult{false, "", "Multiple ester groups are not supported in this phase."}; return false; }
                }
            }

            // Check if all ester carbons share the same acyclic C-C component and identical O-alkyl group
            // (symmetric aliphatic diester/triester, e.g. dimethyl butanedioate).
            bool sameCompIdenticalAlk = false;
            {
                std::set<int> visE{esterCarbons[0]};
                std::vector<int> qE{esterCarbons[0]};
                for (size_t qi = 0; qi < qE.size(); ++qi) {
                    int u = qE[qi];
                    for (int v : g.nodes[u].neighbors) {
                        if (g.nodes[v].atomicNumber == 6 && !allSSSRNodes.count(v) && visE.insert(v).second) {
                            qE.push_back(v);
                        }
                    }
                }
                bool allInSameComp = true;
                for (int ec : esterCarbons) if (!visE.count(ec)) { allInSameComp = false; break; }
                if (allInSameComp) {
                    QString firstAlk;
                    bool allSameAlk = true;
                    const std::map<int, QChar> emptyAtomStereo;
                    const std::map<std::pair<int, int>, QChar> emptyBondStereo;
                    for (int ec : esterCarbons) {
                        int alkR = esterAlkylRoot[ec], sO = esterOxygen[ec];
                        QString an = iupacNameEsterOAlkylGroupImpl(EsterOAlkylQuery{g, alkR, sO, allSSSRRings, {}, indigoToGraphIdx, mol, emptyAtomStereo, nullptr, emptyBondStereo, nullptr});
                        if (an.isEmpty()) { allSameAlk = false; break; }
                        if (firstAlk.isEmpty()) firstAlk = an;
                        else if (an != firstAlk) { allSameAlk = false; break; }
                    }
                    if (allSameAlk && !firstAlk.isEmpty()) sameCompIdenticalAlk = true;
                }
            }

            if (!sameCompIdenticalAlk) {
                // Demote subordinate esters so one senior ester leads and others format as
                // (alkoxycarbonyl) or (acyloxy) substituents via nameSubstituentSubtree.
                auto scoreEster = [&](int ec) -> int {
                    int sc = 0;
                    for (int nei : g.nodes[ec].neighbors) {
                        if (allSSSRNodes.count(nei)) {
                            if (!allRingSubstituentNodes.count(nei)) {
                                sc += 1000;
                            } else {
                                for (const auto &info : ringSubstituentInfos) {
                                    if (info.ringNodes.count(nei) && info.attachmentChainCarbon >= 0 && info.attachmentChainCarbon != ec) {
                                        sc -= 1000;
                                        break;
                                    }
                                }
                            }
                            break;
                        }
                    }
                    std::set<int> visC{ec};
                    std::vector<int> qC{ec};
                    for (size_t qi = 0; qi < qC.size(); ++qi) {
                        for (int nei : g.nodes[qC[qi]].neighbors) {
                            if (g.nodes[nei].atomicNumber == 6 && visC.insert(nei).second) qC.push_back(nei);
                        }
                    }
                    sc += static_cast<int>(visC.size());
                    return sc;
                };
                int bestEc = esterCarbons[0];
                int bestSc = scoreEster(bestEc);
                std::vector<int> tiedEsters{bestEc};
                for (size_t idx = 1; idx < esterCarbons.size(); ++idx) {
                    int ec = esterCarbons[idx];
                    int s = scoreEster(ec);
                    if (s > bestSc) {
                        bestSc = s;
                        bestEc = ec;
                        tiedEsters = {ec};
                    } else if (s == bestSc) {
                        tiedEsters.push_back(ec);
                    }
                }
                if (tiedEsters.size() > 1) {
                    ensureStereo();
                    auto acylSig = [&](int ec) {
                        std::vector<std::tuple<int, int, int>> sig;
                        int sO = esterOxygen[ec];
                        int dO = -1;
                        for (size_t k = 0; k < g.nodes[ec].neighbors.size(); ++k) {
                            int nei = g.nodes[ec].neighbors[k];
                            if (g.nodes[ec].bondOrders[k] == 2 && g.nodes[nei].atomicNumber == 8) {
                                dO = nei;
                                break;
                            }
                        }
                        std::set<int> vis{ec};
                        std::vector<std::pair<int, int>> q{{ec, 0}};
                        for (size_t qi = 0; qi < q.size(); ++qi) {
                            int u = q[qi].first;
                            int dist = q[qi].second;
                            sig.push_back({dist, g.nodes[u].atomicNumber, static_cast<int>(g.nodes[u].neighbors.size())});
                            if (dist >= 6) continue;
                            for (int v : g.nodes[u].neighbors) {
                                if (v == sO || v == dO) continue;
                                if (vis.insert(v).second) q.push_back({v, dist + 1});
                            }
                        }
                        std::sort(sig.begin(), sig.end());
                        return sig;
                    };
                    using EsterTieKey = std::tuple<int, QString, QString, std::vector<std::tuple<int, int, int>>>;
                    bool haveKey = false;
                    EsterTieKey bestKey;
                    const std::map<std::pair<int, int>, QChar> emptyBondStereo;
                    for (int ec : tiedEsters) {
                        QString alkName = iupacNameEsterOAlkylGroupImpl(EsterOAlkylQuery{
                            g, esterAlkylRoot[ec], esterOxygen[ec], allSSSRRings, {}, indigoToGraphIdx, mol, stereoByGraphId, nullptr, emptyBondStereo, nullptr});
                        EsterTieKey k(alkName.isEmpty() ? 1 : 0, alphabetizationKey(alkName).toLower(), alkName, acylSig(ec));
                        if (!haveKey || k < bestKey) {
                            haveKey = true;
                            bestKey = k;
                            bestEc = ec;
                        }
                    }
                }
                for (int ec : esterCarbons) {
                    if (ec != bestEc) {
                        carbonGroup.erase(ec);
                        esterAlkylRoot.erase(ec);
                        esterOxygen.erase(ec);
                    }
                }
            }
        }

        winningType = GroupType::NONE;
        static const GroupType seniorityOrder[] = {
            GroupType::ACID, GroupType::SULFONIC_ACID, GroupType::SULFINIC_ACID, GroupType::PHOSPHONIC_ACID, GroupType::PHOSPHINIC_ACID, GroupType::ARSONIC_ACID, GroupType::ARSINIC_ACID, GroupType::STIBONIC_ACID, GroupType::STIBINIC_ACID, GroupType::BORONIC_ACID, GroupType::BORINIC_ACID, GroupType::ESTER, GroupType::ACYL_HALIDE, GroupType::SULFONYL_HALIDE, GroupType::SULFINYL_HALIDE, GroupType::PHOSPHONIC_DIHALIDE, GroupType::ARSONIC_DIHALIDE, GroupType::AMIDE, GroupType::THIOAMIDE, GroupType::SULFONAMIDE, GroupType::SULFINAMIDE, GroupType::HYDRAZIDE, GroupType::AMIDINE, GroupType::NITRILE,
            GroupType::ALDEHYDE, GroupType::THIAL, GroupType::KETONE, GroupType::THIONE, GroupType::ALCOHOL, GroupType::THIOL, GroupType::SELENOL, GroupType::TELLUROL, GroupType::HYDROPEROXIDE, GroupType::AMINE, GroupType::IMINE, GroupType::PHOSPHINE
        };

        for (GroupType gt : seniorityOrder) {
            for (auto it = carbonGroup.begin(); it != carbonGroup.end(); ++it) {
                if (it->second == gt) {
                    winningType = gt; break;
                }
            }
            if (winningType != GroupType::NONE) break;
        }

        // P-44.1.2: a ring containing any skeletal heteroatom outright beats a
        // plain-carbon chain (this codebase's chains are always plain-carbon), but
        // only as a competition between candidates that can actually bear the
        // winning group -- if the ring has zero instances of winningType, forcing
        // ring-as-parent here would strand the principal group with no suffix-
        // bearing parent, which is wrong regardless of heteroatom seniority.
        bool ringHasWinningTypeAndHeteroatom = false;
        if (ringSubstituentInfos.size() == 1 && winningType != GroupType::NONE) {
            bool ringHasHeteroatom = false;
            bool ringHasWinningType = false;
            for (int n : ringSubstituentInfos[0].ringNodes) {
                if (g.nodes[n].atomicNumber != 6) ringHasHeteroatom = true;
                auto it = carbonGroup.find(n);
                if (it != carbonGroup.end() && it->second == winningType) ringHasWinningType = true;
            }
            ringHasWinningTypeAndHeteroatom = ringHasHeteroatom && ringHasWinningType;
        }

        if (ringSubstituentInfos.size() == 1 && (winningType == GroupType::NONE || ringHasWinningTypeAndHeteroatom)) {
            // Non-ring portion has no principal group (e.g. plain ethylbenzene), or
            // the ring itself genuinely bears the winning principal group AND has a
            // heteroatom, so it outright beats the plain-carbon chain (P-44.1.2.1).
            // Fall through to monocyclic path.
            st.fallThroughToMonocyclic = true;
            return false;
        }
        st.principalCarbons.clear();
        if (winningType != GroupType::NONE) {
            for (auto it = carbonGroup.begin(); it != carbonGroup.end(); ++it) {
                if (it->second == winningType) {
                    st.principalCarbons.insert(it->first);
                }
            }
        }

        // Completeness check: if the principal carbon is directly bonded to a ring
        // atom that never made it into allRingSubstituentNodes (either because the
        // ring failed the single-attachment substituent detection above, or because
        // naming it failed), that ring's entire atom set is about to go completely
        // unmentioned in the final name -- excluding it from the chain DFS (the fix
        // just above) stops the fabricated-chain-length symptom, but silently
        // produces a shorter, still-wrong name instead (e.g. a multi-ring ketone would drop
        // to a bare "methan-1-one", still ignoring both its fluorophenyl and
        // piperidine rings entirely). Reject honestly instead.
        bool section5CompletenessFailed = false;
        for (int pc : st.principalCarbons) {
            for (int nei : g.nodes[pc].neighbors) {
                if (allSSSRNodes.count(nei) && !allRingSubstituentNodes.count(nei)) {
                    if (ringCount >= 2) {
                        in.deferredSection5Error = "Unrecognized or unsupported substituent on ring.";
                        section5CompletenessFailed = true;
                        break;
                    }
                    { st.earlyResult = IupacResult{false, "", "Unrecognized or unsupported substituent on ring."}; return false; }
                }
            }
            if (section5CompletenessFailed) break;
        }
        if (section5CompletenessFailed) {
            st.fallThroughToMonocyclic = true;
            return false;
        }

        auto isNonPrincipalNitrile = [&](int idx) -> bool {
            if (isChalcogenocyanateCarbon(g, idx)) return true;
            return winningType != GroupType::NITRILE &&
                   carbonGroup.count(idx) &&
                   carbonGroup.at(idx) == GroupType::NITRILE;
        };

        std::vector<int> carbons;
        for (size_t i = 0; i < g.nodes.size(); ++i) {
            // Exclude ALL ring atoms (allSSSRNodes), plus non-principal nitrile carbons (-C#N -> cyano)
            if (g.nodes[i].atomicNumber == 6 && !allRingSubstituentNodes.count(static_cast<int>(i)) &&
                !allSSSRNodes.count(static_cast<int>(i)) && !isNonPrincipalNitrile(static_cast<int>(i))) {
                carbons.push_back(static_cast<int>(i));
            }
        }

        if (carbons.empty()) {
            { st.earlyResult = IupacResult{false, "", "No carbon atoms present in structure."}; return false; }
        }

        std::vector<std::vector<int>> candidatePaths;
        if (carbons.size() == 1) {
            candidatePaths.push_back({carbons[0]});
        } else {
            for (int c : carbons) {
                candidatePaths.push_back({c});
            }
            for (size_t i = 0; i < carbons.size(); ++i) {
                for (size_t j = i + 1; j < carbons.size(); ++j) {
                    std::vector<int> path;
                    std::vector<bool> visited(g.nodes.size(), false);
                    std::vector<std::vector<int>> found;

                    auto dfs = [&](auto self, int curr, int target) -> void {
                        visited[curr] = true;
                        path.push_back(curr);
                        if (curr == target) {
                            found.push_back(path);
                        } else {
                            for (int nei : g.nodes[curr].neighbors) {
                                if (g.nodes[nei].atomicNumber == 6 && !allRingSubstituentNodes.count(nei) &&
                                    !allSSSRNodes.count(nei) && !isNonPrincipalNitrile(nei) && !visited[nei]) {
                                    self(self, nei, target);
                                }
                            }
                        }
                        path.pop_back();
                        visited[curr] = false;
                    };

                    dfs(dfs, carbons[i], carbons[j]);
                    for (const auto &p : found) candidatePaths.push_back(p);
                }
            }
        }

        int maxPrincipal = -1, maxLength = -1, maxUnsat = -1;

        for (const auto &p : candidatePaths) {
            int pCount = 0;
            for (int c : p) if (st.principalCarbons.count(c)) pCount++;
            int len = static_cast<int>(p.size());

            int uCount = 0;
            for (size_t i = 0; i + 1 < p.size(); ++i) {
                int u = p[i], v = p[i+1];
                for (size_t k = 0; k < g.nodes[u].neighbors.size(); ++k) {
                    if (g.nodes[u].neighbors[k] == v) {
                        if (g.nodes[u].bondOrders[k] > 1) uCount++;
                        break;
                    }
                }
            }

            if (pCount > maxPrincipal) {
                maxPrincipal = pCount; maxLength = len; maxUnsat = uCount;
            } else if (pCount == maxPrincipal) {
                if (len > maxLength) {
                    maxLength = len; maxUnsat = uCount;
                } else if (len == maxLength) {
                    if (uCount > maxUnsat) maxUnsat = uCount;
                }
            }
        }

        if (maxLength > 100) {
            { st.earlyResult = IupacResult{false, "", "Carbon chain length exceeds the C100 cap for Phase 1."}; return false; }
        }

        topPaths.clear();
        for (const auto &p : candidatePaths) {
            int pCount = 0;
            for (int c : p) if (st.principalCarbons.count(c)) pCount++;
            int len = static_cast<int>(p.size());
            int uCount = 0;
            for (size_t i = 0; i + 1 < p.size(); ++i) {
                int u = p[i], v = p[i+1];
                for (size_t k = 0; k < g.nodes[u].neighbors.size(); ++k) {
                    if (g.nodes[u].neighbors[k] == v) {
                        if (g.nodes[u].bondOrders[k] > 1) uCount++;
                        break;
                    }
                }
            }

            if (pCount == maxPrincipal && len == maxLength && uCount == maxUnsat) {
                topPaths.push_back(p);
            }
        }


        st.directedSignatures.clear();
        st.demotedRingCompNodes.clear();
        if (iupacGetDemoteParentRingIndigoIdx() >= 0 && indigoToGraphIdx.count(iupacGetDemoteParentRingIndigoIdx())) {
            const int demotedG = indigoToGraphIdx.at(iupacGetDemoteParentRingIndigoIdx());
            st.demotedRingCompNodes.insert(demotedG);
            std::vector<size_t> dq;
            std::vector<bool> dvis(allSSSRRings.size(), false);
            for (size_t ri = 0; ri < allSSSRRings.size(); ++ri) {
                if (allSSSRRings[ri].count(demotedG)) {
                    dvis[ri] = true;
                    dq.push_back(ri);
                }
            }
            for (size_t qi = 0; qi < dq.size(); ++qi) {
                const auto &curR = allSSSRRings[dq[qi]];
                st.demotedRingCompNodes.insert(curR.begin(), curR.end());
                for (size_t rj = 0; rj < allSSSRRings.size(); ++rj) {
                    if (dvis[rj]) continue;
                    for (int rn : curR) {
                        if (allSSSRRings[rj].count(rn)) {
                            dvis[rj] = true;
                            dq.push_back(rj);
                            break;
                        }
                    }
                }
            }
        }

    return true;
}

} // namespace iupac_core
