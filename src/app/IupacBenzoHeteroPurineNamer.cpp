#include "IupacCoreInternal.h"
#include "indigo.h"
#include "NameAssembly.h"
#include <algorithm>

namespace iupac_core {

std::optional<IupacResult> iupacTryFinishPhase31AndPhase32Purine(const FusedRuntimeEnv &env, int ringCount,
                                                                 const RingSystemNameResult &p31) {
    int mol = env.mol;
    const std::map<int, int> &indigoToGraphIdx = env.indigoToGraphIdx;
    const Graph &g = env.g;
    const std::map<int, QChar> &stereoByGraphId = env.stereoByGraphId;
    const std::function<void()> &ensureStereo = env.ensureStereo;
    const std::function<const std::map<std::pair<int, int>, QChar> &()> &computeGraphBondCIP = env.computeGraphBondCIP;
    const std::vector<std::set<int>> &allSSSRRings = env.allSSSRRings;
    auto tryChainParentWithRingAndNSub = [&](const std::set<int> &sysNodes, const FunctionalGroupClassification &fgcIn, QString *outHardError = nullptr) -> QString { return iupacTryChainParentWithRingAndNSub(env, sysNodes, fgcIn, outHardError); };
    auto prepareFusedParentContext = [&](const std::set<int> &ringNodeSet, const FunctionalGroupClassification &fgcIn, const std::set<int> &extraSkipNodes = {}) -> PreparedFusedContext { return iupacPrepareFusedParentContext(env, ringNodeSet, fgcIn, extraSkipNodes); };
    auto hasAcyclicChainSeniorGroup = [&](const std::set<int> &systemNodes, const FunctionalGroupClassification &fgcIn) -> bool { return iupacHasAcyclicChainSeniorGroup(env, systemNodes, fgcIn); };
    auto prependFusedRingStereo = [](const QString &stereoPrefix, const QString &esterPrefix, const QString &fullName) -> QString { return iupacPrependFusedRingStereo(stereoPrefix, esterPrefix, fullName); };
    auto assembleFusedParentName = [&](const QString &baseStem, const std::map<int, QString> &locantMap, const PreparedFusedContext &prep, const std::set<int> &allSys, QString &outFullName, QString &outError, FusedAssembleTracking track = {}) -> bool { return iupacAssembleFusedParentName(env, FusedAssembleQuery{baseStem, locantMap, prep, allSys, outFullName, outError, track}); };
    auto tryNameSubstitutedRetainedSystem = [&](bool allowAllC, bool checkPref, const std::vector<std::set<int>> *overrideR = nullptr) -> std::optional<IupacResult> { return iupacTryNameSubstitutedRetainedSystem(env, RetainedSubSystemQuery{allowAllC, checkPref, overrideR}); };
    bool matched = true;
    IupacResult outRes = [&](bool &didMatch) -> IupacResult {
    if (p31.success) {
        const std::map<int, QString> &p31LocantMap = p31.locantMap;
        std::set<int> allSystemNodes;
        for (const auto &kv : p31LocantMap) allSystemNodes.insert(kv.first);

        FunctionalGroupClassification fgc = iupacClassifyFunctionalGroupsImpl(ClassifyFGQuery{env.g, env.mol, allSystemNodes, env.allSSSRRings, env.fg});
        if (fgc.hasEarlyResult) return fgc.earlyResult;

        if (hasAcyclicChainSeniorGroup(allSystemNodes, fgc)) {
            ParentChoice pc = selectSeniorParent(g, allSystemNodes, allSSSRRings, fgc);
            if (pc.kind == SeniorParentKind::CHAIN_PARENT) {
                QString chainNm = tryChainParentWithRingAndNSub(allSystemNodes, fgc);
                if (!chainNm.isEmpty()) {
                    return {true, chainNm, ""};
                }
            }
        }

        AtomLocantStrMap p31Capture;
        std::optional<ScopedAtomLocantCapture> p31Scope;
        p31Scope.emplace(&p31Capture, mol);
        PreparedFusedContext prep = prepareFusedParentContext(allSystemNodes, fgc);
        if (!prep.supported) {
            return {false, "", prep.unsupportedError};
        }

        QString fullName, errMsg;
        ensureStereo();
        const std::map<std::pair<int, int>, QChar> p31BondCIP = computeGraphBondCIP();
        std::set<int> p31HandledStereo = prep.handledStereoIds;
        std::set<std::pair<int, int>> p31HandledBonds = prep.handledBonds;
        if (!assembleFusedParentName(p31.baseName, p31LocantMap, prep, allSystemNodes, fullName, errMsg,
                                     {nullptr, nullptr, nullptr, &p31HandledStereo, &p31HandledBonds, &p31BondCIP})) {
            return {false, "", errMsg};
        }
        std::map<int, int> p31StereoLocMap;
        for (const auto &kv : p31LocantMap) {
            bool ok = false;
            int val = kv.second.toInt(&ok);
            if (ok) p31StereoLocMap[kv.first] = val;
        }
        StereoResult p31Stereo = formatStereoPrefix(stereoByGraphId, p31StereoLocMap, p31HandledStereo);
        if (!p31Stereo.ok) return {false, "", p31Stereo.error};
        for (const auto &kv : p31BondCIP) {
            if ((!allSystemNodes.count(kv.first.first) || !allSystemNodes.count(kv.first.second)) && !p31HandledBonds.count(kv.first)) {
                return {false, "", "Double-bond stereodescriptors on this substituted ring system are not supported."};
            }
        }
        if ((p31.baseName == "2-benzofuran" || p31.baseName == "2-benzothiophene" ||
             p31.baseName == "2-benzoselenophene" || p31.baseName == "2-benzotellurophene") &&
            prep.ctx.suffixWord == "one" && fullName.endsWith("-one")) {
            QString addedHLoc;
            for (const auto &kv : p31LocantMap) {
                int n = kv.first;
                if (g.nodes[n].atomicNumber != 6) continue;
                if (std::find(prep.ctx.principalRingAtoms.begin(), prep.ctx.principalRingAtoms.end(), n) != prep.ctx.principalRingAtoms.end()) continue;
                int ringDeg = 0;
                for (int nei : g.nodes[n].neighbors) if (allSystemNodes.count(nei)) ringDeg++;
                if (ringDeg == 2 && !kv.second.endsWith("a") && !kv.second.endsWith("b")) {
                    bool isSaturatedInRing = true;
                    for (size_t j = 0; j < g.nodes[n].neighbors.size(); ++j) {
                        if (allSystemNodes.count(g.nodes[n].neighbors[j]) && g.nodes[n].bondOrders[j] != 1) {
                            isSaturatedInRing = false; break;
                        }
                    }
                    if (isSaturatedInRing) { addedHLoc = kv.second; break; }
                }
            }
            if (!addedHLoc.isEmpty()) {
                fullName.chop(4);
                fullName += QString("(%1H)-one").arg(addedHLoc);
            }
        }
        p31Scope.reset();
        for (const auto &kv : p31LocantMap) {
            if (kv.first >= 0 && kv.first < static_cast<int>(g.nodes.size()) && g.nodes[kv.first].indigoIdx >= 0) {
                p31Capture[g.nodes[kv.first].indigoIdx] = kv.second;
            }
        }
        iupacCommitCapturedAtomLocants(mol, p31Capture);
        return {true, prependFusedRingStereo(p31Stereo.prefix, iupacResolveFusedEsterPrefix(prep.ctx, p31.locantMap), fullName), ""};
    }

    if (ringCount == 2) {
        if (auto resRetained = tryNameSubstitutedRetainedSystem(false, false)) {
            return *resRetained;
        }
        int sssrIter = indigoIterateSSSR(mol);
        if (sssrIter >= 0) {
            std::vector<std::set<int>> sssrRings;
            int subMol = 0;
            while ((subMol = indigoNext(sssrIter)) > 0) {
                std::set<int> rAtoms;
                int ringAtomIter = indigoIterateAtoms(subMol);
                bool ringOk = (ringAtomIter >= 0);
                if (ringAtomIter >= 0) {
                    int ringAtomHandle = 0;
                    while ((ringAtomHandle = indigoNext(ringAtomIter)) > 0) {
                        rAtoms.insert(indigoIndex(ringAtomHandle));
                        indigoFree(ringAtomHandle);
                    }
                    if (ringAtomHandle < 0) ringOk = false;
                    indigoFree(ringAtomIter);
                }
                indigoFree(subMol);
                if (!ringOk) { sssrRings.clear(); break; }
                sssrRings.push_back(std::move(rAtoms));
            }
            if (subMol < 0) sssrRings.clear();
            indigoFree(sssrIter);

            if (sssrRings.size() == 2) {
                std::set<int> ring1Nodes, ring2Nodes;
                for (int idx : sssrRings[0]) {
                    if (indigoToGraphIdx.count(idx)) ring1Nodes.insert(indigoToGraphIdx.at(idx));
                }
                for (int idx : sssrRings[1]) {
                    if (indigoToGraphIdx.count(idx)) ring2Nodes.insert(indigoToGraphIdx.at(idx));
                }

                std::vector<int> sharedNodes;
                for (int n : ring1Nodes) {
                    if (ring2Nodes.count(n)) sharedNodes.push_back(n);
                }

                if (sharedNodes.size() == 2) {
                    int bhA = sharedNodes[0];
                    int bhB = sharedNodes[1];
                    bool bhBonded = false;
                    for (int nei : g.nodes[bhA].neighbors) {
                        if (nei == bhB) { bhBonded = true; break; }
                    }

                    if (bhBonded && g.nodes[bhA].atomicNumber == 6 && g.nodes[bhB].atomicNumber == 6) {
                        std::set<int> allSystemNodes = ring1Nodes;
                        allSystemNodes.insert(ring2Nodes.begin(), ring2Nodes.end());

                        bool allUnsubstituted = true;
                        for (int n : allSystemNodes) {
                            for (int nei : g.nodes[n].neighbors) {
                                if (!allSystemNodes.count(nei)) {
                                    allUnsubstituted = false;
                                    break;
                                }
                            }
                            if (!allUnsubstituted) break;
                        }

                        if (allUnsubstituted) {
                            auto buildCycle = [&](const std::set<int> &rNodes) -> std::vector<int> {
                                int rSize = static_cast<int>(rNodes.size());
                                std::vector<int> cycle;
                                if (rSize < 3) return cycle;
                                int startNode = *rNodes.begin();
                                int current = startNode;
                                int previous = -1;
                                for (int step = 0; step < rSize; ++step) {
                                    cycle.push_back(current);
                                    int nextNode = -1;
                                    for (int nei : g.nodes[current].neighbors) {
                                        if (rNodes.count(nei) && nei != previous) {
                                            nextNode = nei;
                                            break;
                                        }
                                    }
                                    if (nextNode == -1) break;
                                    previous = current;
                                    current = nextNode;
                                }
                                if (static_cast<int>(cycle.size()) != rSize) return {};
                                return cycle;
                            };

                            std::vector<int> cycle1 = buildCycle(ring1Nodes);
                            std::vector<int> cycle2 = buildCycle(ring2Nodes);

                            if (cycle1.size() == ring1Nodes.size() && cycle2.size() == ring2Nodes.size()) {
                                std::vector<int> rHetero1, rHetero2;
                                for (int n : ring1Nodes) {
                                    if (g.nodes[n].atomicNumber != 6) rHetero1.push_back(n);
                                }
                                for (int n : ring2Nodes) {
                                    if (g.nodes[n].atomicNumber != 6) rHetero2.push_back(n);
                                }

                                RingType type1, type2;
                                QString dummyRoot1, dummyRoot2, classErr1, classErr2;
                                bool c1Ok = classifyMonocyclicHeteroRing(g, rHetero1, static_cast<int>(ring1Nodes.size()), cycle1, type1, dummyRoot1, classErr1);
                                bool c2Ok = classifyMonocyclicHeteroRing(g, rHetero2, static_cast<int>(ring2Nodes.size()), cycle2, type2, dummyRoot2, classErr2);

                                if (c1Ok && c2Ok) {
                                    bool isPurine = (type1 == RingType::IMIDAZOLE && type2 == RingType::PYRIMIDINE) ||
                                                    (type1 == RingType::PYRIMIDINE && type2 == RingType::IMIDAZOLE);
                                    if (isPurine) {
                                        return {true, "purine", ""};
                                    }
                                }
                            }
                        }
                    }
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
