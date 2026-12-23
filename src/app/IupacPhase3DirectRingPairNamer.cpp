#include "IupacCoreInternal.h"
#include "indigo.h"
#include "NameAssembly.h"
#include <algorithm>

namespace iupac_core {

std::optional<IupacResult> iupacTryNamePhase3DirectEligiblePair(const FusedRuntimeEnv &env, int ringCount,
                                                                Phase2CallbackEnv &p2, Phase3WorkState &ws) {
    if (ringCount != 2) return std::nullopt;
    int mol = env.mol;
    const std::map<int, int> &indigoToGraphIdx = env.indigoToGraphIdx;
    const Graph &g = env.g;
    const std::map<int, QChar> &stereoByGraphId = env.stereoByGraphId;
    const std::function<void()> &ensureStereo = env.ensureStereo;
    const std::function<const std::map<std::pair<int, int>, QChar> &()> &computeGraphBondCIP = env.computeGraphBondCIP;
    const std::vector<std::set<int>> &allSSSRRings = env.allSSSRRings;
    const FunctionalGroupClassification &fgcSubScan = *env.fgcSubScan;
    const std::map<int, int> &carbonSulfonamide = env.fg.carbonSulfonamide;
    const std::map<int, int> &carbonSulfinamide = env.fg.carbonSulfinamide;
    const QString &deferredSection5Error = p2.deferredSection5Error;
    const std::function<IupacResult()> &namePhase2Monocyclic = p2.namePhase2Monocyclic;
    auto ringSeniorityRank = [&](const std::set<int> &candRing) -> std::pair<bool, int> { return iupacRingSeniorityRank(env, candRing); };
    auto countPrincipalGroupSites = [&](const std::set<int> &candRing, int targetRank) -> int { return iupacCountPrincipalGroupSites(env, candRing, targetRank); };
    auto tryNameRingNAcylMethanone = [&]() -> IupacResult { return iupacTryNameRingNAcylMethanone(env); };
    bool matched = true;
    IupacResult outRes = [&](bool &didMatch) -> IupacResult {
        int sssrIter = indigoIterateSSSR(mol);
        if (sssrIter < 0) {
            return {false, "", "Failed to iterate SSSR rings."};
        }

        std::vector<std::set<int>> sssrRings;
        int subMol = 0;
        while ((subMol = indigoNext(sssrIter)) != 0) {
            std::set<int> rAtoms;
            int ringAtomIter = indigoIterateAtoms(subMol);
            if (ringAtomIter >= 0) {
                int ringAtomHandle = 0;
                while ((ringAtomHandle = indigoNext(ringAtomIter)) != 0) {
                    int idx = indigoIndex(ringAtomHandle);
                    rAtoms.insert(idx);
                    indigoFree(ringAtomHandle);
                }
                indigoFree(ringAtomIter);
            }
            sssrRings.push_back(rAtoms);
            indigoFree(subMol);
        }
        indigoFree(sssrIter);

        if (sssrRings.size() != 2) {
            return {false, "", "Fused ring systems other than naphthalene are not supported in this phase."};
        }

        std::set<int> &ring1Nodes = ws.ring1Nodes; std::set<int> &ring2Nodes = ws.ring2Nodes; ring1Nodes.clear(); ring2Nodes.clear();
        for (int idx : sssrRings[0]) {
            if (indigoToGraphIdx.count(idx)) ring1Nodes.insert(indigoToGraphIdx.at(idx));
        }
        for (int idx : sssrRings[1]) {
            if (indigoToGraphIdx.count(idx)) ring2Nodes.insert(indigoToGraphIdx.at(idx));
        }

        std::vector<int> sharedNodesDisjoint;
        for (int n : ring1Nodes) {
            if (ring2Nodes.count(n)) sharedNodesDisjoint.push_back(n);
        }
        if (sharedNodesDisjoint.empty()) {
            ws.disjoint = true;
            ws.sr1 = ringSeniorityRank(ring1Nodes);
            ws.sr2 = ringSeniorityRank(ring2Nodes);

            int &attach1 = ws.attach1; int &attach2 = ws.attach2; attach1 = -1; attach2 = -1;
            for (int n1 : ring1Nodes) {
                for (int n2 : ring2Nodes) {
                    (void)n2;
                }
                for (int n2 : g.nodes[n1].neighbors) {
                    if (ring2Nodes.count(n2)) {
                        attach1 = n1;
                        attach2 = n2;
                        break;
                    }
                }
                if (attach1 != -1) break;
            }

            if (attach1 != -1 && attach2 != -1) {
                auto tryDelegateChainSeniorOnDirectPair = [&](IupacResult &outChainRes) -> bool {
                    for (const std::set<int> *candRing : {&ring1Nodes, &ring2Nodes}) {
                        if (selectSeniorParent(g, *candRing, allSSSRRings, fgcSubScan).kind != SeniorParentKind::CHAIN_PARENT) {
                            continue;
                        }
                        AtomLocantTrialGuard locTrial(mol);
                        p2.phase2ForcedHandledStereoIds.clear();
                        p2.phase2ForcedHandledBranchBonds.clear();
                        p2.phase2ForcedRingSubstituentNames.clear();
                        p2.phase2ForcedRingNodeSet = *candRing;
                        IupacResult res = namePhase2Monocyclic();
                        p2.phase2ForcedRingNodeSet.clear();
                        if (res.success) { locTrial.commit(); outChainRes = res; return true; }
                    }
                    return false;
                };
                const int interOrder = graphBondOrder(g, attach1, attach2);
                const std::map<std::pair<int, int>, QChar> directPairBondCIP =
                    molHasStereoOrCisTrans(mol) ? computeGraphBondCIP() : std::map<std::pair<int, int>, QChar>{};
                auto wrapDirectPairAttachment = [&](QString &sName, int ord, int uNode, int vNode,
                                                    std::set<std::pair<int, int>> &outBonds) -> bool {
                    if (sName.isEmpty() || !convertAttachPrefixByBondOrder(sName, ord)) return false;
                    if (ord == 2) {
                        auto bk = std::make_pair(std::min(uNode, vNode), std::max(uNode, vNode));
                        auto bit = directPairBondCIP.find(bk);
                        if (bit != directPairBondCIP.end()) {
                            outBonds.insert(bk);
                            sName = prependDescriptorWithEnclosure(QString(bit->second), sName);
                        }
                    }
                    return true;
                };
                const bool ring1Eligible = ws.sr1.first;
                const bool ring2Eligible = ws.sr2.first;
                const auto &sr1 = ws.sr1;
                const auto &sr2 = ws.sr2;
                if (ring1Eligible && !ring2Eligible) {
                    ensureStereo();
                    {
                        AtomLocantTrialGuard locTrial(mol);
                        p2.phase2ForcedHandledStereoIds.clear();
                        p2.phase2ForcedHandledBranchBonds.clear();
                        QString subName = nameRingAsSubstituent({g, ring2Nodes, attach2, attach1, allSSSRRings, ring1Nodes, stereoByGraphId, &p2.phase2ForcedHandledStereoIds, carbonSulfonamide, carbonSulfinamide, nullptr, mol, directPairBondCIP, &p2.phase2ForcedHandledBranchBonds});
                        if (wrapDirectPairAttachment(subName, interOrder, attach1, attach2, p2.phase2ForcedHandledBranchBonds)) {
                            p2.phase2ForcedRingNodeSet = ring1Nodes;
                            p2.phase2ForcedRingSubstituentNames[{attach1, attach2}] = subName;
                            p2.phase2ForcedRingSubstituentNames[{attach2, attach1}] = subName;
                            IupacResult r = namePhase2Monocyclic();
                            p2.phase2ForcedRingNodeSet.clear();
                            if (r.success) { locTrial.commit(); return r; }
                        }
                    }
                    IupacResult chainRes;
                    if (tryDelegateChainSeniorOnDirectPair(chainRes)) return chainRes;
                    if (deferredSection5Error.isEmpty()) {
            IupacResult methRes = tryNameRingNAcylMethanone();
            if (methRes.success) return methRes;
        }
        return {false, "", deferredSection5Error.isEmpty() ? "Fused, bridged, spiro, or multiple ring systems are not supported in Phase 2." : deferredSection5Error};
                } else if (ring2Eligible && !ring1Eligible) {
                    ensureStereo();
                    {
                        AtomLocantTrialGuard locTrial(mol);
                        p2.phase2ForcedHandledStereoIds.clear();
                        p2.phase2ForcedHandledBranchBonds.clear();
                        QString subName = nameRingAsSubstituent({g, ring1Nodes, attach1, attach2, allSSSRRings, ring2Nodes, stereoByGraphId, &p2.phase2ForcedHandledStereoIds, carbonSulfonamide, carbonSulfinamide, nullptr, mol, directPairBondCIP, &p2.phase2ForcedHandledBranchBonds});
                        if (wrapDirectPairAttachment(subName, interOrder, attach2, attach1, p2.phase2ForcedHandledBranchBonds)) {
                            p2.phase2ForcedRingNodeSet = ring2Nodes;
                            p2.phase2ForcedRingSubstituentNames[{attach1, attach2}] = subName;
                            p2.phase2ForcedRingSubstituentNames[{attach2, attach1}] = subName;
                            IupacResult r = namePhase2Monocyclic();
                            p2.phase2ForcedRingNodeSet.clear();
                            if (r.success) { locTrial.commit(); return r; }
                        }
                    }
                    IupacResult chainRes;
                    if (tryDelegateChainSeniorOnDirectPair(chainRes)) return chainRes;
                    if (deferredSection5Error.isEmpty()) {
            IupacResult methRes = tryNameRingNAcylMethanone();
            if (methRes.success) return methRes;
        }
        return {false, "", deferredSection5Error.isEmpty() ? "Fused, bridged, spiro, or multiple ring systems are not supported in Phase 2." : deferredSection5Error};
                } else if (ring1Eligible && ring2Eligible) {
                    int cmp = 0;
                    if (sr1.second != sr2.second) {
                        cmp = (sr1.second < sr2.second) ? 1 : -1;
                    } else {
                        int cnt1 = countPrincipalGroupSites(ring1Nodes, sr1.second);
                        int cnt2 = countPrincipalGroupSites(ring2Nodes, sr2.second);
                        if (cnt1 != cnt2) cmp = (cnt1 > cnt2) ? 1 : -1;
                        else cmp = compareRingSeniority(g, ring1Nodes, ring2Nodes);
                    }
                    if (cmp == 1) {
                        ensureStereo();
                        {
                            AtomLocantTrialGuard locTrial(mol);
                            p2.phase2ForcedHandledStereoIds.clear();
                            p2.phase2ForcedHandledBranchBonds.clear();
                            QString subName = nameRingAsSubstituent({g, ring2Nodes, attach2, attach1, allSSSRRings, ring1Nodes, stereoByGraphId, &p2.phase2ForcedHandledStereoIds, carbonSulfonamide, carbonSulfinamide, nullptr, mol, directPairBondCIP, &p2.phase2ForcedHandledBranchBonds});
                            if (wrapDirectPairAttachment(subName, interOrder, attach1, attach2, p2.phase2ForcedHandledBranchBonds)) {
                                p2.phase2ForcedRingNodeSet = ring1Nodes;
                                p2.phase2ForcedRingSubstituentNames[{attach1, attach2}] = subName;
                                p2.phase2ForcedRingSubstituentNames[{attach2, attach1}] = subName;
                                IupacResult r = namePhase2Monocyclic();
                                p2.phase2ForcedRingNodeSet.clear();
                                if (r.success) { locTrial.commit(); return r; }
                            }
                        }
                        IupacResult chainRes;
                        if (tryDelegateChainSeniorOnDirectPair(chainRes)) return chainRes;
                        {
                IupacResult methRes = tryNameRingNAcylMethanone();
                if (methRes.success) return methRes;
            }
            return {false, "", "Fused, bridged, spiro, or multiple ring systems are not supported in Phase 2."};
                    } else if (cmp == -1) {
                        ensureStereo();
                        {
                            AtomLocantTrialGuard locTrial(mol);
                            p2.phase2ForcedHandledStereoIds.clear();
                            p2.phase2ForcedHandledBranchBonds.clear();
                            QString subName = nameRingAsSubstituent({g, ring1Nodes, attach1, attach2, allSSSRRings, ring2Nodes, stereoByGraphId, &p2.phase2ForcedHandledStereoIds, carbonSulfonamide, carbonSulfinamide, nullptr, mol, directPairBondCIP, &p2.phase2ForcedHandledBranchBonds});
                            if (wrapDirectPairAttachment(subName, interOrder, attach2, attach1, p2.phase2ForcedHandledBranchBonds)) {
                                p2.phase2ForcedRingNodeSet = ring2Nodes;
                                p2.phase2ForcedRingSubstituentNames[{attach1, attach2}] = subName;
                                p2.phase2ForcedRingSubstituentNames[{attach2, attach1}] = subName;
                                IupacResult r = namePhase2Monocyclic();
                                p2.phase2ForcedRingNodeSet.clear();
                                if (r.success) { locTrial.commit(); return r; }
                            }
                        }
                        IupacResult chainRes;
                        if (tryDelegateChainSeniorOnDirectPair(chainRes)) return chainRes;
                        {
                IupacResult methRes = tryNameRingNAcylMethanone();
                if (methRes.success) return methRes;
            }
            return {false, "", "Fused, bridged, spiro, or multiple ring systems are not supported in Phase 2."};
                    } else {
                        ensureStereo();
                        std::set<int> handledStereo1, handledStereo2;
                        std::set<std::pair<int, int>> handledBonds1, handledBonds2;
                        QString subName1;
                        IupacResult res1;
                        AtomLocantStrMap locsMap1;
                        {
                            AtomLocantTrialGuard locTrial1(mol);
                            subName1 = nameRingAsSubstituent({g, ring2Nodes, attach2, attach1, allSSSRRings, ring1Nodes, stereoByGraphId, &handledStereo1, carbonSulfonamide, carbonSulfinamide, nullptr, mol, directPairBondCIP, &handledBonds1});
                            if (wrapDirectPairAttachment(subName1, interOrder, attach1, attach2, handledBonds1)) {
                                p2.phase2ForcedRingNodeSet = ring1Nodes;
                                p2.phase2ForcedHandledStereoIds = handledStereo1;
                                p2.phase2ForcedHandledBranchBonds = handledBonds1;
                                p2.phase2ForcedRingSubstituentNames.clear();
                                p2.phase2ForcedRingSubstituentNames[{attach1, attach2}] = subName1;
                                p2.phase2ForcedRingSubstituentNames[{attach2, attach1}] = subName1;
                                res1 = namePhase2Monocyclic();
                                p2.phase2ForcedRingNodeSet.clear();
                            }
                            locsMap1 = std::move(locTrial1.trialMap);
                        }

                        QString subName2;
                        IupacResult res2;
                        AtomLocantStrMap locsMap2;
                        {
                            AtomLocantTrialGuard locTrial2(mol);
                            subName2 = nameRingAsSubstituent({g, ring1Nodes, attach1, attach2, allSSSRRings, ring2Nodes, stereoByGraphId, &handledStereo2, carbonSulfonamide, carbonSulfinamide, nullptr, mol, directPairBondCIP, &handledBonds2});
                            if (wrapDirectPairAttachment(subName2, interOrder, attach2, attach1, handledBonds2)) {
                                p2.phase2ForcedRingNodeSet = ring2Nodes;
                                p2.phase2ForcedHandledStereoIds = handledStereo2;
                                p2.phase2ForcedHandledBranchBonds = handledBonds2;
                                p2.phase2ForcedRingSubstituentNames.clear();
                                p2.phase2ForcedRingSubstituentNames[{attach1, attach2}] = subName2;
                                p2.phase2ForcedRingSubstituentNames[{attach2, attach1}] = subName2;
                                res2 = namePhase2Monocyclic();
                                p2.phase2ForcedRingNodeSet.clear();
                            }
                            locsMap2 = std::move(locTrial2.trialMap);
                        }
                        auto pickPairTrial = [&](bool first) -> IupacResult {
                            iupacCommitCapturedAtomLocants(mol, first ? locsMap1 : locsMap2);
                            return first ? res1 : res2;
                        };
                        if (!res1.success && !res2.success) {
                            return {false, "", "Two ring systems of equal seniority (P-44.2.1) are not yet supported as parent vs. substituent."};
                        }
                        if (res1.success && !res2.success) return pickPairTrial(true);
                        if (!res1.success && res2.success) return pickPairTrial(false);
                        if (res1.name == res2.name) return pickPairTrial(true);

                        auto getSubLocants = [](const QString &fullName, const QString &subName) -> std::vector<int> {
                            std::vector<int> locs;
                            if (fullName.isEmpty() || subName.isEmpty()) return locs;
                            QString target = subName;
                            int idx = fullName.indexOf(target);
                            if (idx < 0 && target.startsWith('(') && target.endsWith(')')) {
                                target = target.mid(1, target.length() - 2);
                                idx = fullName.indexOf(target);
                            }
                            if (idx <= 0) return {1};
                            if (fullName[idx - 1] != '-') return {1};
                            int start = idx - 2;
                            while (start >= 0 && (fullName[start].isDigit() || fullName[start] == ',')) {
                                start--;
                            }
                            QString locStr = fullName.mid(start + 1, (idx - 1) - (start + 1));
                            QStringList parts = locStr.split(',', Qt::SkipEmptyParts);
                            for (const QString &p : parts) {
                                bool ok = false;
                                int val = p.toInt(&ok);
                                if (ok) locs.push_back(val);
                            }
                            std::sort(locs.begin(), locs.end());
                            if (locs.empty()) locs.push_back(1);
                            return locs;
                        };

                        auto getInternalLocants = [](const QString &subName) -> std::vector<int> {
                            std::vector<int> locs;
                            QString cur;
                            for (QChar c : subName) {
                                if (c.isDigit()) {
                                    cur += c;
                                } else {
                                    if (!cur.isEmpty()) {
                                        locs.push_back(cur.toInt());
                                        cur.clear();
                                    }
                                }
                            }
                            if (!cur.isEmpty()) locs.push_back(cur.toInt());
                            std::sort(locs.begin(), locs.end());
                            return locs;
                        };

                        std::vector<int> locs1 = getSubLocants(res1.name, subName1);
                        std::vector<int> locs2 = getSubLocants(res2.name, subName2);
                        if (locs1 != locs2) {
                            return pickPairTrial(locs1 < locs2);
                        }
                        std::vector<int> intLocs1 = getInternalLocants(subName1);
                        std::vector<int> intLocs2 = getInternalLocants(subName2);
                        if (intLocs1 != intLocs2) {
                            return pickPairTrial(intLocs1 < intLocs2);
                        }
                        return pickPairTrial(res1.name < res2.name);
                    }
                }
            }
        }
        didMatch = false;
        return {};
    }(matched);
    if (matched) return outRes;
    return std::nullopt;
}

} // namespace iupac_core
