#include "IupacCoreInternal.h"
#include "indigo.h"
#include "IupacSpiroPeripheralNamer.h"
#include "NameAssembly.h"
#include <algorithm>

namespace iupac_core {

std::optional<IupacResult> iupacTryNamePhase34_5QuinolizineAnd35TwoHetero(const FusedRuntimeEnv &env, int ringCount) {
    int mol = env.mol;
    const std::map<int, int> &indigoToGraphIdx = env.indigoToGraphIdx;
    const Graph &g = env.g;
    const std::set<int> &allSSSRNodes = env.allSSSRNodes;
    const std::vector<std::set<int>> &allSSSRRings = env.allSSSRRings;
    auto tryChainParentWithRingAndNSub = [&](const std::set<int> &sysNodes, const FunctionalGroupClassification &fgcIn, QString *outHardError = nullptr) -> QString { return iupacTryChainParentWithRingAndNSub(env, sysNodes, fgcIn, outHardError); };
    auto prepareFusedParentContext = [&](const std::set<int> &ringNodeSet, const FunctionalGroupClassification &fgcIn, const std::set<int> &extraSkipNodes = {}) -> PreparedFusedContext { return iupacPrepareFusedParentContext(env, ringNodeSet, fgcIn, extraSkipNodes); };
    auto hasAcyclicChainSeniorGroup = [&](const std::set<int> &systemNodes, const FunctionalGroupClassification &fgcIn) -> bool { return iupacHasAcyclicChainSeniorGroup(env, systemNodes, fgcIn); };
    auto assembleFusedParentNameWithStereo = [&](const QString &baseStem, const std::map<int, QString> &locantMap, const PreparedFusedContext &prep, const std::set<int> &allSys, QString &outFullName, QString &outError, const std::set<int> &extraS = {}, const std::set<std::pair<int, int>> &extraB = {}, const std::function<void(QString &)> &postFn = {}) -> bool { return iupacAssembleFusedParentNameWithStereo(env, FusedAssembleQuery{baseStem, locantMap, prep, allSys, outFullName, outError, {}, extraS, extraB, postFn}); };
    bool matched = true;
    IupacResult outRes = [&](bool &didMatch) -> IupacResult {
    if (ringCount == 2 && allSSSRRings.size() == 2 && allSSSRRings[0].size() == 6 && allSSSRRings[1].size() == 6) {
        const std::set<int> &r1G = allSSSRRings[0], &r2G = allSSSRRings[1];
        {
            std::vector<int> sharedG;
            for (int n : r1G) if (r2G.count(n)) sharedG.push_back(n);
            if (sharedG.size() == 2) {
                int bhA = sharedG[0], bhB = sharedG[1];
                bool bhBonded = false;
                for (int nei : g.nodes[bhA].neighbors) if (nei == bhB) { bhBonded = true; break; }
                int zA = g.nodes[bhA].atomicNumber, zB = g.nodes[bhB].atomicNumber;
                if (bhBonded && ((zA == 7 && zB == 6) || (zA == 6 && zB == 7))) {
                    int bhN = (zA == 7) ? bhA : bhB;
                    int bhC = (zA == 6) ? bhA : bhB;
                    std::set<int> qzNodes = r1G;
                    qzNodes.insert(r2G.begin(), r2G.end());
                    int nCnt = 0, cCnt = 0;
                    bool validQ = (qzNodes.size() == 10);
                    for (int n : qzNodes) {
                        if (g.nodes[n].atomicNumber == 7) nCnt++;
                        else if (g.nodes[n].atomicNumber == 6) cCnt++;
                        else validQ = false;
                    }
                    if (validQ && nCnt == 1 && cCnt == 9 && g.nodes[bhN].totalH == 0) {
                        int bhNExo = 0;
                        for (int nei : g.nodes[bhN].neighbors) if (!qzNodes.count(nei)) bhNExo++;
                        int nCharge = 0;
                        if (g.nodes[bhN].indigoIdx >= 0) {
                            int aH = indigoGetAtom(mol, g.nodes[bhN].indigoIdx);
                            if (aH >= 0) { indigoGetCharge(aH, &nCharge); indigoFree(aH); }
                        }
                        if (bhNExo != 0 || nCharge != 0) validQ = false;
                    } else {
                        validQ = false;
                    }
                    if (validQ) {
                        for (const auto &gb : g.bonds) {
                            if (qzNodes.count(gb.u) && qzNodes.count(gb.v) && gb.order != 1 && gb.order != 2 && gb.order != 4) {
                                validQ = false; break;
                            }
                        }
                    }
                    std::vector<int> sp3C;
                    if (validQ) {
                        for (int n : qzNodes) {
                            if (g.nodes[n].atomicNumber != 6) continue;
                            bool hasDblOrArom = false;
                            for (int ord : g.nodes[n].bondOrders) if (ord >= 2) { hasDblOrArom = true; break; }
                            if (!hasDblOrArom) sp3C.push_back(n);
                        }
                    }
                    if (validQ && sp3C.size() == 1) {
                        auto walkArc = [&](const std::set<int> &rSet) -> std::vector<int> {
                            std::vector<int> arc;
                            int prev = bhC, cur = -1;
                            for (int nei : g.nodes[bhC].neighbors) if (rSet.count(nei) && nei != bhN) { cur = nei; break; }
                            while (cur != -1 && cur != bhN && arc.size() <= 4) {
                                arc.push_back(cur);
                                int nxt = -1;
                                for (int nei : g.nodes[cur].neighbors) if (rSet.count(nei) && nei != prev) { nxt = nei; break; }
                                prev = cur; cur = nxt;
                            }
                            return (cur == bhN && arc.size() == 4) ? arc : std::vector<int>{};
                        };
                        std::vector<int> arc1 = walkArc(r1G);
                        std::vector<int> arc2 = walkArc(r2G);
                        if (arc1.size() == 4 && arc2.size() == 4) {
                            FunctionalGroupClassification fgcQ = iupacClassifyFunctionalGroupsImpl(ClassifyFGQuery{env.g, env.mol, qzNodes, env.allSSSRRings, env.fg});
                            if (!fgcQ.hasEarlyResult && !hasAcyclicChainSeniorGroup(qzNodes, fgcQ)) {
                                PreparedFusedContext prep = prepareFusedParentContext(qzNodes, fgcQ);
                                if (prep.supported) {
                                    std::set<int> pNodes(prep.ctx.principalRingAtoms.begin(), prep.ctx.principalRingAtoms.end());
                                    std::set<int> subNodes;
                                    for (const auto &es : prep.extraSubs) subNodes.insert(es.first);
                                    for (int n : qzNodes) {
                                        for (int nei : g.nodes[n].neighbors) {
                                            if (!qzNodes.count(nei) && g.nodes[nei].atomicNumber != 1 && !prep.ctx.handledExocyclicNeighbors.count(nei)) {
                                                subNodes.insert(n);
                                            }
                                        }
                                    }
                                    struct QzCand {
                                        std::vector<QString> pLocs;
                                        QString ihLoc;
                                        std::vector<QString> subLocs;
                                        std::map<int, QString> locMap;
                                    };
                                    std::vector<QzCand> qCands;
                                    for (int sw = 0; sw < 2; ++sw) {
                                        const auto &aA = (sw == 0) ? arc1 : arc2;
                                        const auto &aB = (sw == 0) ? arc2 : arc1;
                                        QzCand c;
                                        for (int i = 0; i < 4; ++i) c.locMap[aA[i]] = QString::number(i + 1);
                                        c.locMap[bhN] = "5";
                                        for (int i = 0; i < 4; ++i) c.locMap[aB[3 - i]] = QString::number(i + 6);
                                        c.locMap[bhC] = "9a";
                                        c.ihLoc = c.locMap[sp3C[0]];
                                        for (int pn : pNodes) c.pLocs.push_back(c.locMap[pn]);
                                        for (int sn : subNodes) c.subLocs.push_back(c.locMap[sn]);
                                        std::sort(c.pLocs.begin(), c.pLocs.end(), locantLess);
                                        std::sort(c.subLocs.begin(), c.subLocs.end(), locantLess);
                                        qCands.push_back(c);
                                    }
                                    auto bestQ = std::min_element(qCands.begin(), qCands.end(),
                                        [](const QzCand &a, const QzCand &b) {
                                            for (size_t i = 0; i < std::min(a.pLocs.size(), b.pLocs.size()); ++i) {
                                                if (a.pLocs[i] != b.pLocs[i]) return locantLess(a.pLocs[i], b.pLocs[i]);
                                            }
                                            if (a.ihLoc != b.ihLoc) return locantLess(a.ihLoc, b.ihLoc);
                                            for (size_t i = 0; i < std::min(a.subLocs.size(), b.subLocs.size()); ++i) {
                                                if (a.subLocs[i] != b.subLocs[i]) return locantLess(a.subLocs[i], b.subLocs[i]);
                                            }
                                            return false;
                                        });
                                    QString baseName = bestQ->ihLoc + "H-quinolizine";
                                    QString fullName, errMsg;
                                    if (assembleFusedParentNameWithStereo(baseName, bestQ->locMap, prep, qzNodes, fullName, errMsg)) {
                                        return {true, fullName, "", NamingStatus::SystematicIupacName};
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
    }

    if (ringCount == 2) {
        TwoRingHeteroResult t2 = detectTwoRingHeteroFusion(g, mol, indigoToGraphIdx, nullptr, true);
        if (t2.matched) {
            std::set<int> allSystemNodes = t2.ring1Nodes;
            allSystemNodes.insert(t2.ring2Nodes.begin(), t2.ring2Nodes.end());
            QString resultName = t2.bareBaseName;

            if (g.nodes.size() == allSystemNodes.size() && !t2.needsIndicatedH && t2.hydroNodes.empty() && !molHasStereoOrCisTrans(mol)) {
                return {true, resultName, ""};
            }

            PreparedFusedContext prep;
            prep.supported = false;
            std::set<int> principalBearingNodes;
            std::set<int> substituentBearingNodes;
            if (g.nodes.size() != allSystemNodes.size()) {
                FunctionalGroupClassification fgc = iupacClassifyFunctionalGroupsImpl(ClassifyFGQuery{env.g, env.mol, allSSSRNodes, env.allSSSRRings, env.fg});
                if (!fgc.hasEarlyResult) {
                    if (hasAcyclicChainSeniorGroup(allSystemNodes, fgc)) {
                        ParentChoice pc = selectSeniorParent(g, allSystemNodes, allSSSRRings, fgc);
                        if (pc.kind == SeniorParentKind::CHAIN_PARENT) {
                            QString chainNm = tryChainParentWithRingAndNSub(allSystemNodes, fgc);
                            if (!chainNm.isEmpty()) {
                                return {true, chainNm, ""};
                            }
                        }
                    } else {
                        prep = prepareFusedParentContext(allSystemNodes, fgc);
                        if (prep.supported) {
                            principalBearingNodes.insert(prep.ctx.principalRingAtoms.begin(), prep.ctx.principalRingAtoms.end());
                            for (const auto &es : prep.extraSubs) {
                                substituentBearingNodes.insert(es.first);
                            }
                            for (int n : allSystemNodes) {
                                for (int nei : g.nodes[n].neighbors) {
                                    if (!allSystemNodes.count(nei) && g.nodes[nei].atomicNumber != 1 &&
                                        !prep.ctx.handledExocyclicNeighbors.count(nei)) {
                                        substituentBearingNodes.insert(n);
                                    }
                                }
                            }
                        }
                    }
                }
            }

            if (g.nodes.size() == allSystemNodes.size() || prep.supported) {
                std::set<int> hydroSet(t2.hydroNodes.begin(), t2.hydroNodes.end());
                PeripheralNumberingOptions pnOpts;
                pnOpts.substituentBearingNodes = substituentBearingNodes;
                pnOpts.preferIndicatedHydrogenLocant = t2.needsIndicatedH;
                pnOpts.principalGroupBearingNodes = principalBearingNodes;
                pnOpts.hydroLocantBearingNodes = hydroSet;
                pnOpts.mol = mol;
                pnOpts.allSSSRRings = &allSSSRRings;
                pnOpts.ignoredExocyclicNeighbors = prep.ctx.handledExocyclicNeighbors;
                for (const auto &es : prep.extraSubs) pnOpts.substituentCitationKeys[es.first].push_back(alphabetizationKey(es.second).toLower());
                std::map<int, QString> periphMap = computePeripheralNumbering(
                    g, t2.ring1Nodes, t2.ring2Nodes, t2.bhA, t2.bhB, pnOpts);
                if (!formatTwoRingHeteroBaseName(t2, periphMap, resultName)) {
                    return {false, "", "Failed to compute peripheral locant for indicated hydrogen or hydro positions."};
                }
                if (g.nodes.size() == allSystemNodes.size() && !molHasStereoOrCisTrans(mol)) {
                    return {true, resultName, ""};
                }
                QString fullName;
                QString errMsg;
                auto applyAddedH = [&](QString &fn) {
                    if (t2.addedHNode != -1 && periphMap.count(t2.addedHNode) &&
                        prep.ctx.suffixWord == "one" && prep.ctx.principalRingAtoms.size() == 1 &&
                        fn.endsWith("-one")) {
                        fn.chop(4);
                        fn += QString("(%1H)-one").arg(periphMap.at(t2.addedHNode));
                    }
                };
                if (assembleFusedParentNameWithStereo(resultName, periphMap, prep, allSystemNodes, fullName, errMsg, {}, {}, applyAddedH)) {
                    return {true, fullName, ""};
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
