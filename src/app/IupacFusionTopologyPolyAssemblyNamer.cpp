#include "IupacCoreInternal.h"
#include "RetainedRingMatcher.h"
#include "NameAssembly.h"
#include <algorithm>
#include <tuple>

namespace iupac_core {

void iupacAnalyzeFusionTopology(const FusedRuntimeEnv &env, FusionTopologyState &topo) {
    const Graph &g = env.g;
    const std::vector<std::set<int>> &allSSSRRings = env.allSSSRRings;
    auto computeRingCompStats = [&](std::map<int, int> *outCnt = nullptr, std::vector<int> *outId = nullptr) -> int { return iupacComputeRingCompStats(env, outCnt, outId); };
        int &N_rings = topo.nRings; N_rings = static_cast<int>(allSSSRRings.size());
        bool &hasBridged = topo.hasBridged; hasBridged = false;
        bool &hasPeri = topo.hasPeri; hasPeri = false;
        bool &hasP25_5 = topo.hasP25_5; hasP25_5 = false;
        
        for (int i = 0; i < N_rings; ++i) {
            bool ring1HasDouble = false;
            for (int n : allSSSRRings[i]) {
                for (int order : g.nodes[n].bondOrders) if (order == 2 || order == 4) ring1HasDouble = true;
            }
            for (int j = i + 1; j < N_rings; ++j) {
                bool ring2HasDouble = false;
                for (int n : allSSSRRings[j]) {
                    for (int order : g.nodes[n].bondOrders) if (order == 2 || order == 4) ring2HasDouble = true;
                }
                std::vector<int> shared;
                for (int n : allSSSRRings[i]) if (allSSSRRings[j].count(n)) shared.push_back(n);
                
                if (shared.size() >= 2 && ring1HasDouble && ring2HasDouble) {
                    int components = 0;
                    std::set<int> visited;
                    for (int startNode : shared) {
                        if (!visited.count(startNode)) {
                            components++;
                            std::vector<int> q = {startNode};
                            visited.insert(startNode);
                            size_t head = 0;
                            while (head < q.size()) {
                                int curr = q[head++];
                                for (int nei : g.nodes[curr].neighbors) {
                                    if (std::find(shared.begin(), shared.end(), nei) != shared.end() && !visited.count(nei)) {
                                        visited.insert(nei);
                                        q.push_back(nei);
                                    }
                                }
                            }
                        }
                    }
                    if (components > 1 || shared.size() >= 3) {
                        hasBridged = true;
                    }
                }
            }
        }
        
        std::set<int> periCenters;
        hasPeri = detectPeriFusion(g, allSSSRRings, &periCenters);

        std::map<int, int> &compRingCount = topo.compRingCount; compRingCount.clear();
        std::vector<int> &ringCompId = topo.ringCompId; ringCompId.clear();
        int &numRingComponents = topo.numRingComponents; numRingComponents = computeRingCompStats(&compRingCount, &ringCompId);
        std::map<int, int> compPeriCenterCount;
        for (int pc : periCenters) {
            for (int i = 0; i < N_rings; ++i) {
                if (allSSSRRings[i].count(pc)) {
                    compPeriCenterCount[ringCompId[i]]++;
                    break;
                }
            }
        }

        for (const auto &kv : compPeriCenterCount) {
            if (kv.second >= 2 || compRingCount[kv.first] >= 4) {
                hasP25_5 = true;
                break;
            }
        }
}

std::optional<IupacResult> iupacTryNamePhase28_2PolycyclicRingAssembly(const FusedRuntimeEnv &env,
                                                                       const FusionTopologyState &topo) {
    int mol = env.mol;
    const std::map<int, int> &indigoToGraphIdx = env.indigoToGraphIdx;
    const Graph &g = env.g;
    const std::vector<std::set<int>> &allSSSRRings = env.allSSSRRings;
    auto prepareFusedParentContext = [&](const std::set<int> &ringNodeSet, const FunctionalGroupClassification &fgcIn, const std::set<int> &extraSkipNodes = {}) -> PreparedFusedContext { return iupacPrepareFusedParentContext(env, ringNodeSet, fgcIn, extraSkipNodes); };
    auto hasAcyclicChainSeniorGroup = [&](const std::set<int> &systemNodes, const FunctionalGroupClassification &fgcIn) -> bool { return iupacHasAcyclicChainSeniorGroup(env, systemNodes, fgcIn); };
    const int N_rings = topo.nRings;
    const int numRingComponents = topo.numRingComponents;
    const std::map<int, int> &compRingCount = topo.compRingCount;
    const std::vector<int> &ringCompId = topo.ringCompId;
    bool matched = true;
    IupacResult outRes = [&](bool &didMatch) -> IupacResult {
        if (numRingComponents == 2) {
            int cidA = -1, cidB = -1;
            for (const auto &kv : compRingCount) {
                if (cidA == -1) cidA = kv.first;
                else cidB = kv.first;
            }
            if (cidA != -1 && cidB != -1 && compRingCount.at(cidA) >= 2 && compRingCount.at(cidB) >= 2) {
                std::set<int> nodesA, nodesB;
                std::vector<std::set<int>> indigoRingsA, indigoRingsB;
                std::map<int, int> graphToIndigo;
                for (const auto &kv : indigoToGraphIdx) graphToIndigo[kv.second] = kv.first;

                for (int i = 0; i < N_rings; ++i) {
                    std::set<int> indR;
                    for (int gn : allSSSRRings[i]) {
                        if (graphToIndigo.count(gn)) indR.insert(graphToIndigo[gn]);
                    }
                    if (ringCompId[i] == cidA) {
                        nodesA.insert(allSSSRRings[i].begin(), allSSSRRings[i].end());
                        indigoRingsA.push_back(std::move(indR));
                    } else {
                        nodesB.insert(allSSSRRings[i].begin(), allSSSRRings[i].end());
                        indigoRingsB.push_back(std::move(indR));
                    }
                }
                bool disjointNodes = true;
                for (int n : nodesA) if (nodesB.count(n)) { disjointNodes = false; break; }

                int attachA = -1, attachB = -1, interBonds = 0, interBondOrder = 0;
                if (disjointNodes) {
                    for (int u : nodesA) {
                        for (size_t j = 0; j < g.nodes[u].neighbors.size(); ++j) {
                            int v = g.nodes[u].neighbors[j];
                            if (nodesB.count(v)) {
                                interBonds++;
                                attachA = u; attachB = v;
                                interBondOrder = g.nodes[u].bondOrders[j];
                            }
                        }
                    }
                }
                if (disjointNodes && interBonds == 1 && interBondOrder == 1) {
                    std::vector<RingSystemNameResult> candsA, candsB;
                    auto resA = tryRetainedBaseDecomposition(mol, &indigoRingsA, &candsA);
                    auto resB = tryRetainedBaseDecomposition(mol, &indigoRingsB, &candsB);
                    if (resA && resB && resA->success && resB->success && resA->baseName == resB->baseName) {
                        if (candsA.empty()) candsA.push_back(*resA);
                        if (candsB.empty()) candsB.push_back(*resB);

                        std::set<int> allUnionNodes = nodesA;
                        allUnionNodes.insert(nodesB.begin(), nodesB.end());
                        FunctionalGroupClassification fgcAsm = iupacClassifyFunctionalGroupsImpl(ClassifyFGQuery{env.g, env.mol, allUnionNodes, env.allSSSRRings, env.fg});
                        if (!fgcAsm.hasEarlyResult && !hasAcyclicChainSeniorGroup(allUnionNodes, fgcAsm)) {
                            PreparedFusedContext prep = prepareFusedParentContext(allUnionNodes, fgcAsm);
                            if (prep.supported && prep.ctx.esterPrefix.isEmpty()) {
                                std::vector<int> princA, princB;
                                bool princOk = true;
                                for (int pNode : prep.ctx.principalRingAtoms) {
                                    if (nodesA.count(pNode)) princA.push_back(pNode);
                                    else if (nodesB.count(pNode)) princB.push_back(pNode);
                                    else { princOk = false; break; }
                                }
                                std::vector<std::pair<int, QString>> subsA, subsB;
                                for (const auto &es : prep.extraSubs) {
                                    QString sn = es.second;
                                    if (sn.startsWith("(") && sn.endsWith(")")) {
                                        QString inner = sn.mid(1, sn.length() - 2);
                                        if (!inner.isEmpty() && !inner[0].isDigit()) sn = inner;
                                    }
                                    if (nodesA.count(es.first)) subsA.push_back({es.first, sn});
                                    else subsB.push_back({es.first, sn});
                                }
                                bool subsOk = princOk;
                                auto collectCompSubs = [&](const std::set<int> &compNodes, int otherAttach,
                                                           std::vector<std::pair<int, QString>> &outSubs) {
                                    for (int n : compNodes) {
                                        for (int nei : g.nodes[n].neighbors) {
                                            if (compNodes.count(nei) || nei == otherAttach || g.nodes[nei].atomicNumber == 1) continue;
                                            if (prep.ctx.handledExocyclicNeighbors.count(nei)) continue;
                                            QString sName = iupacNameFusedRingSubstituentImpl(FusedRingSubQuery{g, n, nei, allUnionNodes, allSSSRRings, mol, false});
                                            if (sName.isEmpty()) sName = nameBranchGraph({g, nei, n, allSSSRRings, allUnionNodes, {}, nullptr, mol});
                                            if (sName.isEmpty()) { subsOk = false; return; }
                                            if (sName.startsWith("(") && sName.endsWith(")")) {
                                                QString inner = sName.mid(1, sName.length() - 2);
                                                if (!inner.isEmpty() && !inner[0].isDigit()) sName = inner;
                                            }
                                            outSubs.push_back({n, sName});
                                        }
                                    }
                                };
                                if (subsOk) collectCompSubs(nodesA, attachB, subsA);
                                if (subsOk) collectCompSubs(nodesB, attachA, subsB);

                                if (subsOk) {
                                    struct PolyAsmChoice {
                                        int att0, att1;
                                        std::vector<std::pair<int, int>> sortedPrincLocs;
                                        std::vector<std::pair<int, int>> sortedSubLocs;
                                        std::vector<std::pair<int, int>> alphaSubLocs;
                                        std::vector<std::tuple<QString, int, int>> namedSubs;
                                    };
                                    std::optional<PolyAsmChoice> bestAsm;
                                    auto evalOrder = [&](const std::vector<RingSystemNameResult> &primCands,
                                                         int primAttach,
                                                         const std::vector<int> &primPrinc,
                                                         const std::vector<std::pair<int, QString>> &primSubs,
                                                         const std::vector<RingSystemNameResult> &secCands,
                                                         int secAttach,
                                                         const std::vector<int> &secPrinc,
                                                         const std::vector<std::pair<int, QString>> &secSubs) {
                                        for (const auto &ca : primCands) {
                                            if (ca.locantMap.empty()) continue;
                                            std::map<int, int> mapA;
                                            bool validKeysA = true;
                                            for (const auto &kv : ca.locantMap) {
                                                if (!indigoToGraphIdx.count(kv.first)) { validKeysA = false; break; }
                                                bool ok = false; int v = kv.second.toInt(&ok);
                                                if (ok) mapA[indigoToGraphIdx.at(kv.first)] = v;
                                            }
                                            if (!validKeysA || !mapA.count(primAttach)) continue;
                                            bool okA = true;
                                            for (int p : primPrinc) if (!mapA.count(p)) { okA = false; break; }
                                            for (const auto &ps : primSubs) if (!mapA.count(ps.first)) { okA = false; break; }
                                            if (!okA) continue;

                                            for (const auto &cb : secCands) {
                                                if (cb.locantMap.empty()) continue;
                                                std::map<int, int> mapB;
                                                bool validKeysB = true;
                                                for (const auto &kv : cb.locantMap) {
                                                    if (!indigoToGraphIdx.count(kv.first)) { validKeysB = false; break; }
                                                    bool ok = false; int v = kv.second.toInt(&ok);
                                                    if (ok) mapB[indigoToGraphIdx.at(kv.first)] = v;
                                                }
                                                if (!validKeysB || !mapB.count(secAttach)) continue;
                                                bool okB = true;
                                                for (int p : secPrinc) if (!mapB.count(p)) { okB = false; break; }
                                                for (const auto &ss : secSubs) if (!mapB.count(ss.first)) { okB = false; break; }
                                                if (!okB) continue;

                                                PolyAsmChoice ch;
                                                ch.att0 = mapA[primAttach];
                                                ch.att1 = mapB[secAttach];
                                                for (int p : primPrinc) ch.sortedPrincLocs.push_back({mapA[p], 0});
                                                for (int p : secPrinc) ch.sortedPrincLocs.push_back({mapB[p], 1});
                                                std::sort(ch.sortedPrincLocs.begin(), ch.sortedPrincLocs.end());

                                                for (const auto &ps : primSubs) {
                                                    ch.namedSubs.push_back({ps.second, mapA[ps.first], 0});
                                                    ch.sortedSubLocs.push_back({mapA[ps.first], 0});
                                                }
                                                for (const auto &ss : secSubs) {
                                                    ch.namedSubs.push_back({ss.second, mapB[ss.first], 1});
                                                    ch.sortedSubLocs.push_back({mapB[ss.first], 1});
                                                }
                                                std::sort(ch.sortedSubLocs.begin(), ch.sortedSubLocs.end());
                                                auto alphaCmp = [](const std::tuple<QString, int, int> &x, const std::tuple<QString, int, int> &y) {
                                                    QString ax = alphabetizationKey(std::get<0>(x)).toLower();
                                                    QString ay = alphabetizationKey(std::get<0>(y)).toLower();
                                                    if (ax != ay) return ax < ay;
                                                    return std::make_pair(std::get<1>(x), std::get<2>(x)) < std::make_pair(std::get<1>(y), std::get<2>(y));
                                                };
                                                std::vector<std::tuple<QString, int, int>> sortedNamed = ch.namedSubs;
                                                std::sort(sortedNamed.begin(), sortedNamed.end(), alphaCmp);
                                                for (const auto &sn : sortedNamed) ch.alphaSubLocs.push_back({std::get<1>(sn), std::get<2>(sn)});

                                                auto isBetter = [&](const PolyAsmChoice &c, const PolyAsmChoice &b) {
                                                    if (c.att0 != b.att0) return c.att0 < b.att0;
                                                    if (c.att1 != b.att1) return c.att1 < b.att1;
                                                    if (c.sortedPrincLocs != b.sortedPrincLocs) return c.sortedPrincLocs < b.sortedPrincLocs;
                                                    if (c.sortedSubLocs != b.sortedSubLocs) return c.sortedSubLocs < b.sortedSubLocs;
                                                    return c.alphaSubLocs < b.alphaSubLocs;
                                                };
                                                if (!bestAsm || isBetter(ch, *bestAsm)) bestAsm = std::move(ch);
                                            }
                                        }
                                    };
                                    evalOrder(candsA, attachA, princA, subsA, candsB, attachB, princB, subsB);
                                    evalOrder(candsB, attachB, princB, subsB, candsA, attachA, princA, subsA);

                                    if (bestAsm) {
                                        const QString &baseStem = resA->baseName;
                                        bool needsParens = (!baseStem.isEmpty() && (baseStem[0].isDigit() || baseStem.startsWith('[') || baseStem.contains('-')));
                                        QString wrappedStem = needsParens ? ("(" + baseStem + ")") : baseStem;
                                        QString biBlock = QString("%1,%2'-bi%3").arg(bestAsm->att0).arg(bestAsm->att1).arg(wrappedStem);

                                        std::map<QString, std::vector<std::pair<int, int>>> grouped;
                                        for (const auto &s : bestAsm->namedSubs) {
                                            grouped[std::get<0>(s)].push_back({std::get<1>(s), std::get<2>(s)});
                                        }
                                        struct AsmPfx { QString key; QString text; };
                                        std::vector<AsmPfx> pGroups;
                                        for (auto &kv : grouped) {
                                            std::sort(kv.second.begin(), kv.second.end());
                                            QStringList locStrs;
                                            for (const auto &lp : kv.second) {
                                                locStrs.append(QString::number(lp.first) + (lp.second == 1 ? "'" : ""));
                                            }
                                            QString mPfx = (kv.second.size() > 1) ? multiPrefix(static_cast<int>(kv.second.size())) : QString();
                                            pGroups.push_back({alphabetizationKey(kv.first).toLower(), locStrs.join(",") + "-" + mPfx + kv.first});
                                        }
                                        for (const auto &frag : prep.ctx.nSubFragments) {
                                            pGroups.push_back({alphabetizationKey(frag.first).toLower(), frag.second});
                                        }
                                        std::sort(pGroups.begin(), pGroups.end(), [](const AsmPfx &x, const AsmPfx &y) {
                                            return x.key < y.key;
                                        });
                                        QStringList pParts;
                                        for (const auto &pg : pGroups) pParts.append(pg.text);
                                        QString subPfx = pParts.join("-");

                                        QString stemWithSuffix = biBlock;
                                        if (!prep.ctx.suffixWord.isEmpty() && !bestAsm->sortedPrincLocs.empty()) {
                                            QStringList pLocStrs;
                                            for (const auto &lp : bestAsm->sortedPrincLocs) {
                                                pLocStrs.append(QString::number(lp.first) + (lp.second == 1 ? "'" : ""));
                                            }
                                            stemWithSuffix = QString("[%1]-%2-%3").arg(biBlock, pLocStrs.join(","), prep.ctx.suffixWord);
                                        }
                                        QString finalName = subPfx.isEmpty() ? stemWithSuffix : (subPfx + "-" + stemWithSuffix);
                                        return {true, finalName, "", NamingStatus::SystematicIupacName};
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
