#include "IupacCoreInternal.h"
#include "RetainedRingMatcher.h"
#include "NameAssembly.h"
#include <algorithm>

namespace iupac_core {

std::optional<IupacResult> iupacTryNamePhase27_5PolyVonBaeyer(const FusedRuntimeEnv &env, int ringCount) {
    int mol = env.mol;
    const Graph &g = env.g;
    const std::map<int, QChar> &stereoByGraphId = env.stereoByGraphId;
    const std::function<void()> &ensureStereo = env.ensureStereo;
    const std::set<int> &allSSSRNodes = env.allSSSRNodes;
    const std::vector<std::set<int>> &allSSSRRings = env.allSSSRRings;
    auto tryChainParentWithRingAndNSub = [&](const std::set<int> &sysNodes, const FunctionalGroupClassification &fgcIn, QString *outHardError = nullptr) -> QString { return iupacTryChainParentWithRingAndNSub(env, sysNodes, fgcIn, outHardError); };
    AtomLocantTrialGuard locTrial(mol);
    bool matched = true;
    IupacResult outRes = [&](bool &didMatch) -> IupacResult {
    if (ringCount >= 3 && !allSSSRNodes.empty()) {
        std::set<int> ringUnionNodes = allSSSRNodes;
        bool validPreconditions = true;

        if (auto retainedResult = tryRetainedBaseDecomposition(mol)) {
            if (retainedResult->success) {
                validPreconditions = false;
            }
        }

        bool hasHeteroAtomPoly = false;
        for (int n : ringUnionNodes) {
            if (g.nodes[n].atomicNumber != 6) {
                hasHeteroAtomPoly = true;
                if (hwSeniorityRank(g.nodes[n].atomicNumber) == 99) { validPreconditions = false; break; }
            }
        }
        if (validPreconditions && hasHeteroAtomPoly) {
            bool hasBridgedPair = false;
            for (size_t i = 0; i < allSSSRRings.size() && !hasBridgedPair; ++i) {
                for (size_t j = i + 1; j < allSSSRRings.size(); ++j) {
                    int cnt = 0;
                    for (int a : allSSSRRings[i]) if (allSSSRRings[j].count(a)) cnt++;
                    if (cnt >= 3) { hasBridgedPair = true; break; }
                }
            }
            if (!hasBridgedPair) validPreconditions = false;
        }
        if (validPreconditions) {
            for (const auto &gb : g.bonds) {
                if (ringUnionNodes.count(gb.u) && ringUnionNodes.count(gb.v)) {
                    if (gb.order == 4) { validPreconditions = false; break; }
                    if (gb.order != 1 && gb.order != 2 && gb.order != 3) { validPreconditions = false; break; }
                }
            }
        }

        if (validPreconditions) {
            std::set<int> visitedNodes;
            std::vector<int> q{*ringUnionNodes.begin()};
            visitedNodes.insert(*ringUnionNodes.begin());
            size_t head = 0;
            while (head < q.size()) {
                int cur = q[head++];
                for (int nei : g.nodes[cur].neighbors) {
                    if (ringUnionNodes.count(nei) && !visitedNodes.count(nei)) {
                        visitedNodes.insert(nei);
                        q.push_back(nei);
                    }
                }
            }
            if (visitedNodes.size() != ringUnionNodes.size()) {
                validPreconditions = false;
            }
        }

        if (validPreconditions && detectPeriFusion(g, allSSSRRings)) {
            validPreconditions = false;
        }

        bool polycyclicSkeletonValid = validPreconditions;
        if (polycyclicSkeletonValid) {
            PolycyclicEvalResult evalCheck = evaluatePolycyclicVonBaeyerSystem(g, ringUnionNodes, {});
            if (!evalCheck.valid) {
                polycyclicSkeletonValid = false;
            }
        }

        std::vector<std::pair<int, QString>> ringSubstituents;
        if (polycyclicSkeletonValid) {
            for (int n : ringUnionNodes) {
                for (size_t j = 0; j < g.nodes[n].neighbors.size(); ++j) {
                    int nei = g.nodes[n].neighbors[j];
                    if (ringUnionNodes.count(nei)) continue;
                    QString subName = simpleRingSubstituentName(g, n, nei, ringUnionNodes, mol);
                    if (subName.isEmpty()) { validPreconditions = false; break; }
                    if (subName.startsWith("(") && subName.endsWith(")"))
                        subName = subName.mid(1, subName.length() - 2);
                    ringSubstituents.push_back({n, subName});
                }
                if (!validPreconditions) break;
            }
        }

        if (polycyclicSkeletonValid && !validPreconditions) {
            FunctionalGroupClassification fgc = iupacClassifyFunctionalGroupsImpl(ClassifyFGQuery{env.g, env.mol, ringUnionNodes, env.allSSSRRings, env.fg});
            if (fgc.hasEarlyResult) return fgc.earlyResult;
            

            ParentChoice pChoice = selectSeniorParent(g, ringUnionNodes, allSSSRRings, fgc);
            if (pChoice.kind == SeniorParentKind::CHAIN_PARENT) {
                if (isChainParentWithRingSubstituentSupported(fgc.combinedWinner)) {
                    QString hardErr;
                    QString chainName = tryChainParentWithRingAndNSub(ringUnionNodes, fgc, &hardErr);
                    if (!chainName.isEmpty()) {
                        return {true, chainName, ""};
                    }
                    if (!hardErr.isEmpty()) {
                        return {false, "", hardErr};
                    }
                }
            }
        }

        if (polycyclicSkeletonValid && validPreconditions) {
            PolycyclicEvalResult evalRes = evaluatePolycyclicVonBaeyerSystem(g, ringUnionNodes, ringSubstituents);
            if (evalRes.valid && !evalRes.bestCands.empty()) {
                if (evalRes.bestCands.size() > 1 && molHasStereoOrCisTrans(mol)) ensureStereo();
                NumberingCand best = pickCanonicalVonBaeyerCand(evalRes.bestCands, stereoByGraphId);

                std::map<QString, std::vector<int>> prefixLocantsMap;
                for (const auto &ns : best.namedSubs)
                    prefixLocantsMap[ns.first].push_back(ns.second);

                struct PrefixGroup { QString baseName; QString formattedStr; };
                std::vector<PrefixGroup> pGroups;
                for (auto it = prefixLocantsMap.begin(); it != prefixLocantsMap.end(); ++it) {
                    QString pName = it->first;
                    std::vector<int> locs = it->second;
                    std::sort(locs.begin(), locs.end());
                    QStringList locStrs;
                    for (int l : locs) locStrs.append(QString::number(l));
                    QString pStr = locStrs.join(",") + "-" + formatMultipliedComplexOrSimpleSubstituent((int)locs.size(), pName);
                    PrefixGroup pg; pg.baseName = pName; pg.formattedStr = pStr;
                    pGroups.push_back(pg);
                }
                std::sort(pGroups.begin(), pGroups.end(),
                    [](const PrefixGroup &a, const PrefixGroup &b){
                        const QString ka = alphabetizationKey(a.baseName).toLower();
                        const QString kb = alphabetizationKey(b.baseName).toLower();
                        return ka != kb ? ka < kb : a.baseName < b.baseName;
                    });

                QString prefixPart;
                if (!pGroups.empty()) {
                    QStringList pStrs;
                    for (const auto &pg : pGroups) pStrs.append(pg.formattedStr);
                    prefixPart = pStrs.join("-");
                }

                bool outRejected = false;
                QString baseName = buildPolycyclicBaseName(g, ringUnionNodes, evalRes, best, outRejected);
                if (!outRejected && !baseName.isEmpty()) {
                    ensureStereo();
                    StereoResult stereoRes = formatStereoPrefix(stereoByGraphId, best.locantOf, std::set<int>());
                    if (!stereoRes.ok) return {false, "", stereoRes.error};

                    QString sep = (!prefixPart.isEmpty() && !baseName.isEmpty() && baseName[0].isDigit()) ? "-" : "";
                    QString fullName = stereoRes.prefix + prefixPart + sep + baseName;
                    iupacMergeCapturedParentLocants(mol, g, best.locantOf);
                    return {true, fullName, ""};
                }
            }
        }
    }
        didMatch = false;
        return {};
    }(matched);
    if (matched) {
        if (outRes.success) locTrial.commit();
        return outRes;
    }
    return std::nullopt;
}

std::optional<IupacResult> iupacTryNamePhase29_3UnbranchedPolyspiro(const FusedRuntimeEnv &env, int ringCount) {
    const Graph &g = env.g;
    const std::vector<std::set<int>> &allSSSRRings = env.allSSSRRings;
    auto collectSpiroSubsAndContext = [&](const std::set<int> &unionNodes, std::vector<std::pair<int, QString>> &ringSubs, PreparedFusedContext &outPrep, const std::vector<std::pair<int, QString>> &extraSubs = {}, const std::set<int> &extraSkipNodes = {}, IupacResult *outChainRes = nullptr) -> bool { return iupacCollectSpiroSubsAndContext(env, SpiroSubsQuery{unionNodes, ringSubs, outPrep, extraSubs, extraSkipNodes, outChainRes}); };
    auto populateMonoSpiroCand = [&](const std::set<int> &unionNodes, const std::vector<std::pair<int, QString>> &subs, MonoSpiroCand &cand, const PreparedFusedContext *prep = nullptr) { iupacPopulateMonoSpiroCand(env, unionNodes, subs, cand, prep); };
    auto selectAndAssembleMonoSpiro = [&](std::vector<MonoSpiroCand> &cands, const std::set<int> &unionNodes, QString root, const QString &spiroStemPrefix, const QString &bracketText, const PreparedFusedContext *prep = nullptr) -> std::optional<IupacResult> { return iupacSelectAndAssembleMonoSpiro(env, MonoSpiroAssembleQuery{cands, unionNodes, root, spiroStemPrefix, bracketText, prep}); };
    bool matched = true;
    IupacResult outRes = [&](bool &didMatch) -> IupacResult {
    if (ringCount >= 3 && ringCount <= 10 && static_cast<int>(allSSSRRings.size()) == ringCount) {
        std::vector<std::set<int>> polySpiroRings(ringCount);
        std::set<int> polyRingUnion;
        for (int i = 0; i < ringCount; ++i) {
            for (int gn : allSSSRRings[i]) {
                polySpiroRings[i].insert(gn);
                polyRingUnion.insert(gn);
            }
        }
        bool isLinearSpiroChain = true;
        std::vector<std::vector<int>> spiroAdj(ringCount);
        std::map<std::pair<int, int>, int> ringPairSpiroAtom;
        for (int i = 0; i < ringCount && isLinearSpiroChain; ++i) {
            for (int j = i + 1; j < ringCount; ++j) {
                std::vector<int> shared;
                for (int a : polySpiroRings[i]) {
                    if (polySpiroRings[j].count(a)) shared.push_back(a);
                }
                if (shared.size() > 1) { isLinearSpiroChain = false; break; }
                if (shared.size() == 1) {
                    spiroAdj[i].push_back(j);
                    spiroAdj[j].push_back(i);
                    ringPairSpiroAtom[{i, j}] = shared[0];
                    ringPairSpiroAtom[{j, i}] = shared[0];
                }
            }
        }
        std::vector<int> termRingIndices;
        if (isLinearSpiroChain) {
            for (int i = 0; i < ringCount; ++i) {
                if (spiroAdj[i].size() == 1) termRingIndices.push_back(i);
                else if (spiroAdj[i].size() != 2) { isLinearSpiroChain = false; break; }
            }
            if (termRingIndices.size() != 2) isLinearSpiroChain = false;
        }
        std::vector<int> chainRingOrder;
        std::vector<int> chainSpiroAtoms;
        if (isLinearSpiroChain) {
            int prev = -1, curr = termRingIndices[0];
            while (curr != -1) {
                chainRingOrder.push_back(curr);
                int next = -1;
                for (int nb : spiroAdj[curr]) {
                    if (nb != prev) { next = nb; break; }
                }
                if (next != -1) chainSpiroAtoms.push_back(ringPairSpiroAtom[{curr, next}]);
                prev = curr;
                curr = next;
            }
            std::set<int> distinctSpiro(chainSpiroAtoms.begin(), chainSpiroAtoms.end());
            if (static_cast<int>(chainRingOrder.size()) != ringCount ||
                static_cast<int>(distinctSpiro.size()) != ringCount - 1) {
                isLinearSpiroChain = false;
            }
            if (isLinearSpiroChain) {
                for (int n : polyRingUnion) {
                    int deg = 0;
                    for (int nei : g.nodes[n].neighbors) if (polyRingUnion.count(nei)) deg++;
                    int expected = distinctSpiro.count(n) ? 4 : 2;
                    if (deg != expected) { isLinearSpiroChain = false; break; }
                }
            }
        }
        if (isLinearSpiroChain) {
            bool validPreconditions = true;
            for (int n : polyRingUnion) {
                if (g.nodes[n].atomicNumber != 6 && hwSeniorityRank(g.nodes[n].atomicNumber) == 99) {
                    validPreconditions = false; break;
                }
            }
            if (validPreconditions) {
                for (const auto &gb : g.bonds) {
                    if (polyRingUnion.count(gb.u) && polyRingUnion.count(gb.v) &&
                        gb.order != 1 && gb.order != 2 && gb.order != 3) {
                        validPreconditions = false; break;
                    }
                }
            }
            std::vector<std::pair<int, QString>> ringSubstituents;
            PreparedFusedContext spiroPrep;
            IupacResult chainRes29_3;
            if (validPreconditions) {
                if (!collectSpiroSubsAndContext(polyRingUnion, ringSubstituents, spiroPrep, {}, {}, &chainRes29_3)) {
                    if (chainRes29_3.success) return chainRes29_3;
                    validPreconditions = false;
                }
            }
            int totalAtoms = static_cast<int>(polyRingUnion.size());
            QString root = validPreconditions ? chainRoot(totalAtoms) : QString();
            if (validPreconditions && !root.isEmpty()) {
                auto buildBetween = [&](const std::set<int> &ringSet, int startPivot, int endPivot)
                    -> std::vector<std::vector<int>> {
                    std::vector<std::vector<int>> paths;
                    for (int nei : g.nodes[startPivot].neighbors) {
                        if (!ringSet.count(nei)) continue;
                        std::vector<int> seg;
                        int prev = startPivot, cur = nei;
                        while (cur != endPivot && static_cast<int>(seg.size()) <= static_cast<int>(ringSet.size())) {
                            seg.push_back(cur);
                            int nxt = -1;
                            for (int nn : g.nodes[cur].neighbors) {
                                if (ringSet.count(nn) && nn != prev) { nxt = nn; break; }
                            }
                            if (nxt == -1) break;
                            prev = cur; cur = nxt;
                        }
                        if (cur == endPivot) paths.push_back(seg);
                    }
                    return paths;
                };
                std::vector<MonoSpiroCand> cands;
                int K = ringCount;
                for (int rev = 0; rev < 2; ++rev) {
                    std::vector<int> rOrd = chainRingOrder;
                    std::vector<int> sAtoms = chainSpiroAtoms;
                    if (rev == 1) {
                        std::reverse(rOrd.begin(), rOrd.end());
                        std::reverse(sAtoms.begin(), sAtoms.end());
                    }
                    auto term0Paths = buildBetween(polySpiroRings[rOrd[0]], sAtoms[0], sAtoms[0]);
                    auto termEndPaths = buildBetween(polySpiroRings[rOrd[K - 1]], sAtoms[K - 2], sAtoms[K - 2]);
                    if (term0Paths.size() != 2 || termEndPaths.size() != 2) continue;
                    std::vector<std::vector<std::vector<int>>> midPaths(K - 2);
                    bool midOk = true;
                    for (int i = 1; i <= K - 2; ++i) {
                        midPaths[i - 1] = buildBetween(polySpiroRings[rOrd[i]], sAtoms[i - 1], sAtoms[i]);
                        if (midPaths[i - 1].size() != 2) { midOk = false; break; }
                    }
                    if (!midOk) continue;

                    int totalMasks = 1 << K;
                    for (int mask = 0; mask < totalMasks; ++mask) {
                        std::vector<int> walk;
                        std::vector<int> desc;
                        int d0 = mask & 1;
                        for (int a : term0Paths[d0]) walk.push_back(a);
                        desc.push_back(static_cast<int>(term0Paths[d0].size()));
                        walk.push_back(sAtoms[0]);
                        for (int i = 1; i <= K - 2; ++i) {
                            int ch = (mask >> i) & 1;
                            for (int a : midPaths[i - 1][ch]) walk.push_back(a);
                            desc.push_back(static_cast<int>(midPaths[i - 1][ch].size()));
                            walk.push_back(sAtoms[i]);
                        }
                        int dEnd = (mask >> (K - 1)) & 1;
                        for (int a : termEndPaths[dEnd]) walk.push_back(a);
                        desc.push_back(static_cast<int>(termEndPaths[dEnd].size()));
                        for (int i = K - 2; i >= 1; --i) {
                            int ch = 1 - ((mask >> i) & 1);
                            const auto &ret = midPaths[i - 1][ch];
                            for (int idx = static_cast<int>(ret.size()) - 1; idx >= 0; --idx) {
                                walk.push_back(ret[idx]);
                            }
                            desc.push_back(static_cast<int>(ret.size()));
                        }
                        if (static_cast<int>(walk.size()) != totalAtoms) continue;
                        MonoSpiroCand cand;
                        cand.descriptor = desc;
                        for (int i = 0; i < totalAtoms; ++i) cand.locantOf[walk[i]] = i + 1;
                        if (static_cast<int>(cand.locantOf.size()) != totalAtoms) continue;
                        populateMonoSpiroCand(polyRingUnion, ringSubstituents, cand, &spiroPrep);
                        cands.push_back(cand);
                    }
                }
                if (auto res = selectAndAssembleMonoSpiro(cands, polyRingUnion, root, multiPrefix(K - 1), QString(), &spiroPrep)) {
                    return *res;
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
