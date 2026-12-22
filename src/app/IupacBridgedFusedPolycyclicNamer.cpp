#include "IupacCoreInternal.h"
#include "indigo.h"
#include "RetainedRingMatcher.h"
#include "NameAssembly.h"
#include <QRegularExpression>
#include <algorithm>

namespace iupac_core {

std::optional<IupacResult> iupacTryNamePhase30_5bBridgedFused(const FusedRuntimeEnv &env,
                                                              const FusionTopologyState &topo) {
    int mol = env.mol;
    const std::map<int, int> &indigoToGraphIdx = env.indigoToGraphIdx;
    const Graph &g = env.g;
    const std::set<int> &allSSSRNodes = env.allSSSRNodes;
    const std::vector<std::set<int>> &allSSSRRings = env.allSSSRRings;
    auto prepareFusedParentContext = [&](const std::set<int> &ringNodeSet, const FunctionalGroupClassification &fgcIn, const std::set<int> &extraSkipNodes = {}) -> PreparedFusedContext { return iupacPrepareFusedParentContext(env, ringNodeSet, fgcIn, extraSkipNodes); };
    auto hasAcyclicChainSeniorGroup = [&](const std::set<int> &systemNodes, const FunctionalGroupClassification &fgcIn) -> bool { return iupacHasAcyclicChainSeniorGroup(env, systemNodes, fgcIn); };
    auto assembleFusedParentName = [&](const QString &baseStem, const std::map<int, QString> &locantMap, const PreparedFusedContext &prep, const std::set<int> &allSys, QString &outFullName, QString &outError, FusedAssembleTracking track = {}) -> bool { return iupacAssembleFusedParentName(env, FusedAssembleQuery{baseStem, locantMap, prep, allSys, outFullName, outError, track}); };
    auto tryAssemblePolycyclicVonBaeyerParent = [&](const std::set<int> &rUnion, const std::vector<std::pair<int, QString>> &extraSubs, const std::set<int> &extraSkip, IupacResult &outRes, bool allowGen = false, const std::set<int> &extraS = {}, const std::set<std::pair<int, int>> &extraB = {}) -> bool { return iupacTryAssemblePolycyclicVonBaeyerParent(env, VonBaeyerAssembleQuery{rUnion, extraSubs, extraSkip, outRes, allowGen, false, extraS, extraB}); };
    const int N_rings = topo.nRings;
    const bool hasBridged = topo.hasBridged;
    const int numRingComponents = topo.numRingComponents;
    bool matched = true;
    IupacResult outRes = [&](bool &didMatch) -> IupacResult {
        if (hasBridged && numRingComponents <= 1) {
            if (numRingComponents == 1 && N_rings >= 3) {
                int br1 = -1, br2 = -1, bridgePairCount = 0;
                for (int i = 0; i < N_rings; ++i) {
                    for (int j = i + 1; j < N_rings; ++j) {
                        std::vector<int> shared;
                        for (int n : allSSSRRings[i]) if (allSSSRRings[j].count(n)) shared.push_back(n);
                        if (shared.size() == 3 || shared.size() == 4) {
                            bridgePairCount++;
                            br1 = i; br2 = j;
                        } else if (shared.size() > 4) {
                            bridgePairCount = 99;
                        }
                    }
                }
                if (bridgePairCount == 1 && br1 != -1 && br2 != -1) {
                    std::vector<int> sharedBR;
                    for (int n : allSSSRRings[br1]) if (allSSSRRings[br2].count(n)) sharedBR.push_back(n);

                    std::set<int> allRingUnionNodes;
                    for (const auto &r : allSSSRRings) allRingUnionNodes.insert(r.begin(), r.end());

                    std::vector<int> bridgeAtoms, bridgeheads;
                    for (int n : sharedBR) {
                        int degInUnion = 0;
                        for (int nei : g.nodes[n].neighbors) {
                            if (allRingUnionNodes.count(nei)) degInUnion++;
                        }
                        if (degInUnion == 2) bridgeAtoms.push_back(n);
                        else if (degInUnion >= 3) bridgeheads.push_back(n);
                    }
                    if (bridgeAtoms.empty() && sharedBR.size() == 4) {
                        std::set<int> brPairUnion = allSSSRRings[br1];
                        brPairUnion.insert(allSSSRRings[br2].begin(), allSSSRRings[br2].end());
                        std::set<int> sharedSet(sharedBR.begin(), sharedBR.end());
                        std::set<int> seenD2;
                        for (int startN : brPairUnion) {
                            if (seenD2.count(startN)) continue;
                            int deg = 0;
                            for (int nei : g.nodes[startN].neighbors) if (allRingUnionNodes.count(nei)) deg++;
                            if (deg != 2) continue;
                            std::vector<int> comp, q = {startN};
                            seenD2.insert(startN);
                            for (size_t head = 0; head < q.size(); ++head) {
                                int cur = q[head];
                                comp.push_back(cur);
                                for (int nei : g.nodes[cur].neighbors) {
                                    if (!brPairUnion.count(nei) || seenD2.count(nei)) continue;
                                    int ndeg = 0;
                                    for (int n2 : g.nodes[nei].neighbors) if (allRingUnionNodes.count(n2)) ndeg++;
                                    if (ndeg == 2) { seenD2.insert(nei); q.push_back(nei); }
                                }
                            }
                            if (comp.size() == 1 || comp.size() == 2) {
                                std::set<int> compSet(comp.begin(), comp.end());
                                std::vector<int> eps;
                                for (int v : comp) {
                                    for (int nei : g.nodes[v].neighbors) {
                                        if (allRingUnionNodes.count(nei) && !compSet.count(nei) && sharedSet.count(nei)) {
                                            eps.push_back(nei);
                                        }
                                    }
                                }
                                if (eps.size() == 2 && eps[0] != eps[1]) {
                                    bridgeAtoms = comp;
                                    bridgeheads = eps;
                                    break;
                                }
                            }
                        }
                    }
                    QString bridgePrefix;
                    bool validBridgeChain = false;
                    if (bridgeheads.size() == 2 && (bridgeAtoms.size() == 1 || bridgeAtoms.size() == 2)) {
                        if (bridgeAtoms.size() == 1) {
                            int b = bridgeAtoms[0];
                            bool exoClean = true;
                            for (int nei : g.nodes[b].neighbors) if (!allRingUnionNodes.count(nei)) exoClean = false;
                            if (exoClean) {
                                int n0 = g.nodes[b].neighbors[0], n1 = g.nodes[b].neighbors[1];
                                bool connectsBHs = ((n0 == bridgeheads[0] && n1 == bridgeheads[1]) ||
                                                    (n0 == bridgeheads[1] && n1 == bridgeheads[0]));
                                if (connectsBHs) {
                                    if (g.nodes[b].atomicNumber == 8) bridgePrefix = "epoxy";
                                    else if (g.nodes[b].atomicNumber == 6 && g.nodes[b].totalH == 2) bridgePrefix = "methano";
                                    validBridgeChain = !bridgePrefix.isEmpty();
                                }
                            }
                        } else if (bridgeAtoms.size() == 2) {
                            int b0 = bridgeAtoms[0], b1 = bridgeAtoms[1];
                            int bridgeBondOrder = 0;
                            bool exoClean = true;
                            int bh0Conn = -1, bh1Conn = -1;
                            for (size_t k = 0; k < g.nodes[b0].neighbors.size(); ++k) {
                                int nei = g.nodes[b0].neighbors[k];
                                if (!allRingUnionNodes.count(nei)) exoClean = false;
                                else if (nei == b1) bridgeBondOrder = g.nodes[b0].bondOrders[k];
                                else bh0Conn = nei;
                            }
                            for (size_t k = 0; k < g.nodes[b1].neighbors.size(); ++k) {
                                int nei = g.nodes[b1].neighbors[k];
                                if (!allRingUnionNodes.count(nei)) exoClean = false;
                                else if (nei != b0) bh1Conn = nei;
                            }
                            if (exoClean && bridgeBondOrder > 0 &&
                                g.nodes[b0].atomicNumber == 6 && g.nodes[b1].atomicNumber == 6 &&
                                ((bh0Conn == bridgeheads[0] && bh1Conn == bridgeheads[1]) ||
                                 (bh0Conn == bridgeheads[1] && bh1Conn == bridgeheads[0]))) {
                                if (bridgeBondOrder == 1) bridgePrefix = "ethano";
                                else if (bridgeBondOrder == 2) bridgePrefix = "etheno";
                                validBridgeChain = !bridgePrefix.isEmpty();
                            }
                        }
                    }

                    if (validBridgeChain) {
                        std::set<int> bridgeAtomSet(bridgeAtoms.begin(), bridgeAtoms.end());
                        std::set<int> parentNodes;
                        for (int n : allRingUnionNodes) {
                            if (!bridgeAtomSet.count(n)) parentNodes.insert(n);
                        }
                        int parentMol = indigoCreateMolecule();
                        if (parentMol >= 0) {
                            auto atomSym = [](int z) -> const char * {
                                switch (z) {
                                    case 5: return "B";
                                    case 6: return "C";
                                    case 7: return "N";
                                    case 8: return "O";
                                    case 14: return "Si";
                                    case 15: return "P";
                                    case 16: return "S";
                                    case 32: return "Ge";
                                    case 33: return "As";
                                    case 34: return "Se";
                                    case 50: return "Sn";
                                    case 51: return "Sb";
                                    case 52: return "Te";
                                    case 80: return "Hg";
                                    case 83: return "Bi";
                                    default: return nullptr;
                                }
                            };
                            std::map<int, int> gToParentAtom;
                            std::map<int, int> parentIdxToG;
                            bool allParentSymsOk = true;
                            for (int gn : parentNodes) {
                                const char *sym = atomSym(g.nodes[gn].atomicNumber);
                                if (!sym) { allParentSymsOk = false; break; }
                                int ah = indigoAddAtom(parentMol, sym);
                                if (ah >= 0) {
                                    gToParentAtom[gn] = ah;
                                    parentIdxToG[indigoIndex(ah)] = gn;
                                }
                            }
                            if (!allParentSymsOk) {
                                for (auto &kv : gToParentAtom) indigoFree(kv.second);
                                indigoFree(parentMol);
                                return {false, "", "bridged fused ring systems (P-25.4) are not yet supported."};
                            }
                            std::map<std::pair<int, int>, int> kekBondOrders;
                            int kekMol = indigoClone(mol);
                            if (kekMol >= 0) {
                                indigoDearomatize(kekMol);
                                int bIter = indigoIterateBonds(kekMol);
                                if (bIter >= 0) {
                                    int bHandle = 0;
                                    while ((bHandle = indigoNext(bIter)) != 0) {
                                        int bs = indigoSource(bHandle), be = indigoDestination(bHandle);
                                        int is = indigoIndex(bs), ie = indigoIndex(be);
                                        int ord = indigoBondOrder(bHandle);
                                        indigoFree(bs); indigoFree(be); indigoFree(bHandle);
                                        if (indigoToGraphIdx.count(is) && indigoToGraphIdx.count(ie)) {
                                            int gu = indigoToGraphIdx.at(is), gv = indigoToGraphIdx.at(ie);
                                            if (parentNodes.count(gu) && parentNodes.count(gv) && ord >= 1 && ord <= 3) {
                                                kekBondOrders[{std::min(gu, gv), std::max(gu, gv)}] = ord;
                                            }
                                        }
                                    }
                                    indigoFree(bIter);
                                }
                                indigoFree(kekMol);
                            }
                            for (const auto &gb : g.bonds) {
                                if (parentNodes.count(gb.u) && parentNodes.count(gb.v)) {
                                    auto key = std::make_pair(std::min(gb.u, gb.v), std::max(gb.u, gb.v));
                                    int ord = kekBondOrders.count(key) ? kekBondOrders[key] : ((gb.order >= 1 && gb.order <= 3) ? gb.order : 1);
                                    int bh = indigoAddBond(gToParentAtom[gb.u], gToParentAtom[gb.v], ord);
                                    if (bh >= 0) indigoFree(bh);
                                }
                            }
                            for (auto &kv : gToParentAtom) indigoFree(kv.second);
                            indigoAromatize(parentMol);

                            std::vector<RingSystemNameResult> parentCands;
                            auto parentRes = tryRetainedBaseDecomposition(parentMol, nullptr, &parentCands);
                            indigoFree(parentMol);

                            if (parentRes && parentRes->success) {
                                if (parentCands.empty()) parentCands.push_back(*parentRes);
                                FunctionalGroupClassification fgcBr = iupacClassifyFunctionalGroupsImpl(ClassifyFGQuery{env.g, env.mol, allRingUnionNodes, env.allSSSRRings, env.fg});
                                if (!fgcBr.hasEarlyResult && !hasAcyclicChainSeniorGroup(allRingUnionNodes, fgcBr)) {
                                    PreparedFusedContext prep = prepareFusedParentContext(allRingUnionNodes, fgcBr);
                                    if (prep.supported) {
                                        for (int ba : bridgeAtoms) prep.ctx.handledExocyclicNeighbors.insert(ba);
                                        

                                        env.ensureStereo();
                                        const std::map<std::pair<int, int>, QChar> subBondCIP = env.computeGraphBondCIP();
                                        struct BridgedScore {
                                            std::vector<int> pLocs;
                                            int bh1, bh2;
                                            std::vector<int> allSubLocs;
                                            std::vector<int> alphaSubLocs;
                                            std::vector<std::pair<QString, int>> stereoKey;
                                            QString fullName;
                                        };
                                        std::optional<BridgedScore> bestBr;
                                        QString lastStereoErr;
                                        for (const auto &cand : parentCands) {
                                            std::map<int, QString> pLocMap;
                                            for (const auto &kv : cand.locantMap) {
                                                if (parentIdxToG.count(kv.first)) pLocMap[parentIdxToG[kv.first]] = kv.second;
                                            }
                                            if (pLocMap.size() != parentNodes.size()) continue;
                                            if (!pLocMap.count(bridgeheads[0]) || !pLocMap.count(bridgeheads[1])) continue;
                                            bool ok1 = false, ok2 = false;
                                            int bl1 = pLocMap[bridgeheads[0]].toInt(&ok1);
                                            int bl2 = pLocMap[bridgeheads[1]].toInt(&ok2);
                                            if (!ok1 || !ok2) continue;
                                            if (bl1 > bl2) std::swap(bl1, bl2);

                                            QString cleanBase = cand.baseName;
                                            static const QRegularExpression reLeadingHydro(
                                                "^([0-9a-z,]+)-(?:di|tri|tetra|penta|hexa|hepta|octa|nona|deca|undeca|dodeca)?hydro-?");
                                            std::set<QString> hydroSet = {QString::number(bl1), QString::number(bl2)};
                                            const auto hm = reLeadingHydro.match(cleanBase);
                                            if (hm.hasMatch()) {
                                                for (const QString &hl : hm.captured(1).split(',')) {
                                                    if (!hl.isEmpty()) hydroSet.insert(hl);
                                                }
                                                cleanBase.remove(0, hm.capturedLength());
                                            }
                                            std::vector<QString> hydroVec(hydroSet.begin(), hydroSet.end());
                                            std::sort(hydroVec.begin(), hydroVec.end(), locantLess);
                                            QStringList hydroQList;
                                            for (const QString &hl : hydroVec) hydroQList.append(hl);
                                            const QString hydroMult = multiPrefix(static_cast<int>(hydroVec.size()));
                                            if (hydroMult.isEmpty() || cleanBase.isEmpty()) continue;
                                            const QString bridgeSep = cleanBase[0].isDigit() ? QStringLiteral("-") : QString();
                                            QString bridgeStem = QString("%1-%2hydro-%3,%4-%5%6%7")
                                                                     .arg(hydroQList.join(","), hydroMult)
                                                                     .arg(bl1).arg(bl2)
                                                                     .arg(bridgePrefix, bridgeSep, cleanBase);

                                            QString rawName, errMsg;
                                            std::vector<int> pLocs, allSubLocs, alphaSubLocs;
                                            std::set<int> candHandledStereo = prep.handledStereoIds;
                                            std::set<std::pair<int, int>> candHandledBonds = prep.handledBonds;
                                            if (!assembleFusedParentName(bridgeStem, pLocMap, prep, parentNodes, rawName, errMsg,
                                                                         {&pLocs, &allSubLocs, &alphaSubLocs, &candHandledStereo, &candHandledBonds, &subBondCIP})) {
                                                continue;
                                            }
                                            QString fullName, stErr;
                                            const QString resolvedEsterPfx = iupacResolveFusedEsterPrefix(prep.ctx, pLocMap);
                                            if (!iupacApplyStereoToFusedLocants(env, FusedStereoLocantQuery{
                                                    rawName, pLocMap, candHandledStereo, candHandledBonds, subBondCIP, resolvedEsterPfx, fullName, stErr})) {
                                                lastStereoErr = stErr;
                                                continue;
                                            }
                                            std::vector<std::pair<QString, int>> candStereoKey;
                                            for (const auto &kv : env.stereoByGraphId) {
                                                if (candHandledStereo.count(kv.first)) continue;
                                                auto itLoc = pLocMap.find(kv.first);
                                                if (itLoc != pLocMap.end() && !itLoc->second.isEmpty()) {
                                                    candStereoKey.push_back({itLoc->second, stereoDescriptorRank(kv.second)});
                                                }
                                            }
                                            std::sort(candStereoKey.begin(), candStereoKey.end(), [](const auto &x, const auto &y) {
                                                return x.first != y.first ? locantLess(x.first, y.first) : (x.second < y.second);
                                            });
                                            BridgedScore s{std::move(pLocs), bl1, bl2, std::move(allSubLocs), std::move(alphaSubLocs), std::move(candStereoKey), fullName};
                                            auto betterBr = [](const BridgedScore &a, const BridgedScore &b) {
                                                if (a.pLocs != b.pLocs) return a.pLocs < b.pLocs;
                                                if (a.bh1 != b.bh1) return a.bh1 < b.bh1;
                                                if (a.bh2 != b.bh2) return a.bh2 < b.bh2;
                                                if (a.allSubLocs != b.allSubLocs) return a.allSubLocs < b.allSubLocs;
                                                if (a.alphaSubLocs != b.alphaSubLocs) return a.alphaSubLocs < b.alphaSubLocs;
                                                if (a.stereoKey != b.stereoKey) {
                                                    const size_t n = std::min(a.stereoKey.size(), b.stereoKey.size());
                                                    for (size_t i = 0; i < n; ++i) {
                                                        if (a.stereoKey[i].first != b.stereoKey[i].first) return locantLess(a.stereoKey[i].first, b.stereoKey[i].first);
                                                        if (a.stereoKey[i].second != b.stereoKey[i].second) return a.stereoKey[i].second < b.stereoKey[i].second;
                                                    }
                                                    return a.stereoKey.size() < b.stereoKey.size();
                                                }
                                                return a.fullName < b.fullName;
                                            };
                                            if (!bestBr || betterBr(s, *bestBr)) bestBr = std::move(s);
                                        }
                                        if (bestBr) {
                                            return {true, bestBr->fullName, "", NamingStatus::SystematicIupacName};
                                        }
                                        if (!lastStereoErr.isEmpty()) {
                                            IupacResult polyStRes;
                                            if (tryAssemblePolycyclicVonBaeyerParent(allSSSRNodes, {}, {}, polyStRes, true)) {
                                                return polyStRes;
                                            }
                                            return {false, "", lastStereoErr};
                                        }
                                    }
                                }
                            }
                        }
                    }
                }
            }
            IupacResult polyBrRes;
            if (tryAssemblePolycyclicVonBaeyerParent(allSSSRNodes, {}, {}, polyBrRes, true)) {
                return polyBrRes;
            }
            return {false, "", "bridged fused ring systems (P-25.4) are not yet supported."};
        }
        didMatch = false;
        return {};
    }(matched);
    if (matched) return outRes;
    return std::nullopt;
}

} // namespace iupac_core
