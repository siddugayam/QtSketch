#include "IupacFusionInternal.h"
#include "NameAssembly.h"
#include "PeripheralNumbering.h"
#include <QStringList>
#include <algorithm>
#include <map>
#include <set>
#include <vector>

namespace iupac_fusion {

std::vector<RingSystemNameResult> nameLinearChainFusionImpl(const FusionChainQuery &q) {
    const Graph &g = q.g;
    LinearFusionState st;
    std::vector<RingSystemNameResult> earlyOut;

    if (!setupLinearChainAndCarbocycles(q, st, earlyOut)) return earlyOut;
    if (!reclassifyLinearHeterocycles(q, st, earlyOut)) return earlyOut;
    if (!selectLinearFusionRoots(q, st) && st.fusedStereoRefused) {
        return {RingSystemNameResult{false, "Stereochemistry in this structure is not supported for naming yet.", "", {}}};
    }
    for (const auto &es : q.extraSubstituents) st.substituentBearingNodes.insert(es.first);
    if (!precompLinearAndCheckRetained(q, st, earlyOut)) return earlyOut;
    if (!runLinearFusionBlockSearch(q, st)) {
        return {RingSystemNameResult{false, "Linear chain: no match", "", {}}};
    }

    const int N = st.N;
    QString resultName = st.bestFinalName;
    if (st.isAngularBenzoIndoleSys) {
        resultName = st.isBenzoGIndole ? QStringLiteral("benzo[g]indole") : QStringLiteral("benzo[e]indole");
    }

    for (const auto &es : q.extraSubstituents) st.collectedSubstituents.push_back(es);

    LocantMap periphMap;
    if (N >= 2) {
        std::vector<int> ihNodes;
        std::set<int> substituentBearingNodes;
        for (const auto &sub : st.collectedSubstituents) {
            substituentBearingNodes.insert(sub.first);
        }

        if (N >= 4) {
            if (!st.periphMapN4PrecompValid) {
                return {RingSystemNameResult{false, "Failed to compute peripheral numbering for N>=4 system.", "", {}}};
            }
            periphMap = st.periphMapN4Precomp;
        }

        bool isDibenzoCenter = false;
        if (N == 3 && st.ends == 2 && st.centers == 1) {
            int bEnds = 0;
            for (int i = 0; i < 3; ++i) {
                if (st.degree[i] == 1 && st.typesN[i] == RingType::BENZENE) bEnds++;
            }
            isDibenzoCenter = (bEnds == 2);
        }

        std::set<int> bheadsAll;
        for (int i = 0; i < N; ++i) {
            for (int j = i + 1; j < N; ++j) {
                if (st.shared[i][j] == 2) {
                    bheadsAll.insert(st.sharedNodesPairs[i][j][0]);
                    bheadsAll.insert(st.sharedNodesPairs[i][j][1]);
                }
            }
        }

        auto isNHType = [&](RingType t) {
            return t == RingType::PYRROLE || t == RingType::IMIDAZOLE || t == RingType::PYRAZOLE ||
                   (t == RingType::AZEPINE && st.hydroPositionNodes.empty());
        };
        for (int i = 0; i < N; ++i) {
            if (isNHType(st.typesN[i])) {
                for (int n : st.nodesN[i]) {
                    if (!bheadsAll.count(n) && !st.hydroPositionNodes.count(n) &&
                        g.nodes[n].atomicNumber == 7 && (g.nodes[n].totalH >= 1 || g.nodes[n].neighbors.size() == 3)) {
                        ihNodes.push_back(n);
                        break;
                    }
                }
            } else if (N == 3 && st.ends == 2 && st.centers == 1 && st.degree[i] == 2 &&
                       st.typesN[i] == RingType::GENERAL_HETEROCYCLE &&
                       st.nodesN[i].size() == 7 && st.hydroPositionNodes.empty()) {
                int nCount = 0, nhCount = 0, nhNode = -1;
                for (int n : st.nodesN[i]) {
                    if (g.nodes[n].atomicNumber == 7) {
                        nCount++;
                        if (!bheadsAll.count(n) && (g.nodes[n].totalH >= 1 || g.nodes[n].neighbors.size() == 3)) {
                            nhNode = n;
                            nhCount++;
                        }
                    }
                }
                if (nCount == 2 && nhCount == 1 && nhNode != -1) {
                    ihNodes.push_back(nhNode);
                }
            }
        }

        for (int i = 0; i < N; ++i) {
            bool isCarbIH = (st.typesN[i] == RingType::CYCLOPENTADIENE || st.typesN[i] == RingType::CYCLOHEPTATRIENE);
            bool isPyranIH = ((st.typesN[i] == RingType::PYRAN || st.typesN[i] == RingType::THIOPYRAN) && st.hydroPositionNodes.empty());
            if (!isCarbIH && !isPyranIH) continue;
            for (int n : st.nodesN[i]) {
                if (g.nodes[n].atomicNumber != 6) continue;
                if (isPyranIH && bheadsAll.count(n)) continue;
                int prevIdx = -1, nextIdx = -1;
                for (size_t j = 0; j < st.cyclesN[i].size(); ++j) {
                    if (st.cyclesN[i][j] == n) {
                        prevIdx = st.cyclesN[i][(j - 1 + st.cyclesN[i].size()) % st.cyclesN[i].size()];
                        nextIdx = st.cyclesN[i][(j + 1) % st.cyclesN[i].size()];
                        break;
                    }
                }
                if (prevIdx == -1 || nextIdx == -1) continue;
                int orderToPrev = -1, orderToNext = -1;
                for (size_t k = 0; k < g.nodes[n].neighbors.size(); ++k) {
                    if (g.nodes[n].neighbors[k] == prevIdx) orderToPrev = g.nodes[n].bondOrders[k];
                    if (g.nodes[n].neighbors[k] == nextIdx) orderToNext = g.nodes[n].bondOrders[k];
                }
                bool eligiblePos = false;
                if (isCarbIH) {
                    eligiblePos = (g.nodes[n].totalH >= 1 || g.nodes[n].neighbors.size() > 2);
                } else {
                    for (size_t k = 0; k < g.nodes[n].neighbors.size(); ++k) {
                        int nei = g.nodes[n].neighbors[k];
                        if (!st.nodesN[i].count(nei) && g.nodes[n].bondOrders[k] == 2 &&
                            (g.nodes[nei].atomicNumber == 8 || g.nodes[nei].atomicNumber == 16) &&
                            g.nodes[nei].neighbors.size() == 1) {
                            eligiblePos = true;
                            break;
                        }
                    }
                }
                if (orderToPrev == 1 && orderToNext == 1 && !st.hydroPositionNodes.count(n) && eligiblePos) {
                    ihNodes.push_back(n);
                    break;
                }
            }
        }

        if (ihNodes.size() > 1) {
            return {RingSystemNameResult{false, "Multiple indicated hydrogen positions detected; this mechanism currently only supports single indicated-H cases.", "", {}}};
        }

        if (!ihNodes.empty() && !st.hydroPositionNodes.empty()) {
            if (!st.mancudeIndicatedHCandidates.empty() &&
                (!st.collectedSubstituents.empty() || q.freeValenceAtom != -1 || !st.principalRingAtomsSet.empty())) {
                st.hydroPositionNodes.insert(ihNodes[0]);
                ihNodes.clear();
                st.mancudeIndicatedHCandidates.clear();
            } else if ((st.hydroPositionNodes.size() % 2 == 0) &&
                       !st.hadCarbocycleHydroBeforeHetero &&
                       (!st.collectedSubstituents.empty() || q.freeValenceAtom != -1 || !st.principalRingAtomsSet.empty())) {
                // Single indicated-H alongside even heterocycle hydro positions.
            } else {
                bool carbocycleOnlyIH = true;
                for (int ihn : ihNodes) if (g.nodes[ihn].atomicNumber != 6) { carbocycleOnlyIH = false; break; }
                bool carbocycleOnlyHydro = true;
                for (int hn : st.hydroPositionNodes) if (g.nodes[hn].atomicNumber != 6) { carbocycleOnlyHydro = false; break; }
                if (!(carbocycleOnlyIH && carbocycleOnlyHydro)) {
                    return {RingSystemNameResult{false, "", "", {}}};
                }
            }
        }

        QString hydroPrefix, ihPrefix, prefixPart;
        if (N == 2 && (!st.collectedSubstituents.empty() || !ihNodes.empty() || !st.hydroPositionNodes.empty() || q.freeValenceAtom != -1 || !st.principalRingAtomsSet.empty())) {
            std::vector<int> sharedBH2;
            for (int rn : st.nodesN[0]) if (st.nodesN[1].count(rn)) sharedBH2.push_back(rn);
            if (sharedBH2.size() == 2) {
                PeripheralNumberingOptions pnOpts;
                pnOpts.substituentBearingNodes = substituentBearingNodes;
                pnOpts.preferIndicatedHydrogenLocant = true;
                pnOpts.principalGroupBearingNodes = st.principalRingAtomsSet;
                pnOpts.autoNameUnhandledNeighbors = false;
                pnOpts.mol = q.mol;
                for (const auto &sub : st.collectedSubstituents) pnOpts.substituentCitationKeys[sub.first].push_back(alphabetizationKey(sub.second).toLower());
                periphMap = computePeripheralNumbering(g, st.nodesN[0], st.nodesN[1], sharedBH2[0], sharedBH2[1], pnOpts);
            }
        }
        if (N == 3 && (!st.collectedSubstituents.empty() || !ihNodes.empty() || !st.hydroPositionNodes.empty() || q.freeValenceAtom != -1 || !st.principalRingAtomsSet.empty())) {
            std::set<int> bheads;
            for (int i = 0; i < 3; ++i) {
                for (int j = i + 1; j < 3; ++j) {
                    if (st.shared[i][j] == 2) {
                        bheads.insert(st.sharedNodesPairs[i][j][0]);
                        bheads.insert(st.sharedNodesPairs[i][j][1]);
                    }
                }
            }
            std::set<int> effectivePrincipalNodes = st.principalRingAtomsSet;
            if (isDibenzoCenter && q.freeValenceAtom != -1) {
                effectivePrincipalNodes.insert(q.freeValenceAtom);
            }
            bool hasFusionHeteroatom = false;
            for (int bh : bheads) {
                if (g.nodes[bh].atomicNumber != 6) { hasFusionHeteroatom = true; break; }
            }
            if (st.isAngularBenzoIndoleSys) {
                auto walkBetween = [&](const std::set<int> &rNodes, int startA, int avoidA, int stopA) {
                    std::vector<int> path;
                    int prev = avoidA, curr = startA;
                    while (true) {
                        int nxt = -1;
                        for (int nei : g.nodes[curr].neighbors) {
                            if (rNodes.count(nei) && nei != prev && nei != avoidA) { nxt = nei; break; }
                        }
                        if (nxt == -1 || nxt == stopA) break;
                        path.push_back(nxt);
                        prev = curr;
                        curr = nxt;
                    }
                    return path;
                };
                auto pAtoms = walkBetween(st.nodesN[st.abiEndP], st.abiBayP, st.abiOuterP, st.abiOuterP);
                auto mAtoms = walkBetween(st.nodesN[st.abiMidB], st.abiOuterP, st.abiBayP, st.abiOuterB);
                auto bAtoms = walkBetween(st.nodesN[st.abiEndB], st.abiOuterB, st.abiBayB, st.abiBayB);
                if (pAtoms.size() == 3 && mAtoms.size() == 2 && bAtoms.size() == 4) {
                    periphMap[pAtoms[0]] = QStringLiteral("1");
                    periphMap[pAtoms[1]] = QStringLiteral("2");
                    periphMap[pAtoms[2]] = QStringLiteral("3");
                    periphMap[st.abiOuterP] = QStringLiteral("3a");
                    periphMap[mAtoms[0]] = QStringLiteral("4");
                    periphMap[mAtoms[1]] = QStringLiteral("5");
                    periphMap[st.abiOuterB] = QStringLiteral("5a");
                    periphMap[bAtoms[0]] = QStringLiteral("6");
                    periphMap[bAtoms[1]] = QStringLiteral("7");
                    periphMap[bAtoms[2]] = QStringLiteral("8");
                    periphMap[bAtoms[3]] = QStringLiteral("9");
                    periphMap[st.abiBayB] = QStringLiteral("9a");
                    periphMap[st.abiBayP] = QStringLiteral("9b");
                }
            }
            if (periphMap.empty() && hasFusionHeteroatom) {
                BuiltFusedInput built3 = buildLinearFusedSystemInput(g, st);
                if (built3.first) {
                    periphMap = computePeripheralNumberingGeneral(g, built3.second, substituentBearingNodes, st.hydroPositionNodes, nullptr, true, effectivePrincipalNodes, true);
                }
            }
            if (periphMap.empty()) {
                PeripheralNumberingOptions pn3Opts;
                pn3Opts.substituentBearingNodes = substituentBearingNodes;
                pn3Opts.preferIndicatedHydrogenLocant = true;
                pn3Opts.hydroLocantBearingNodes = st.hydroPositionNodes;
                pn3Opts.principalGroupBearingNodes = effectivePrincipalNodes;
                pn3Opts.requireEndRingStart = true;
                periphMap = computePeripheralNumbering3Ring(g, st.nodesN[0], st.nodesN[1], st.nodesN[2], bheads, pn3Opts);
            }
        }

        if (!st.mancudeIndicatedHCandidates.empty()) {
            int bestNode = -1;
            QString bestLocant;
            for (int node : st.mancudeIndicatedHCandidates) {
                if (!periphMap.count(node)) continue;
                QString locStr = periphMap[node];
                if (bestNode == -1 || fusionLocantLess(locStr, bestLocant)) {
                    bestNode = node;
                    bestLocant = locStr;
                }
            }
            if (bestNode == -1) {
                return {RingSystemNameResult{false, "Failed to compute peripheral locant for indicated hydrogen.", "", {}}};
            }
            st.hydroPositionNodes.erase(bestNode);
            ihNodes.push_back(bestNode);
        }

        if (!st.collectedSubstituents.empty() || !ihNodes.empty() || !st.hydroPositionNodes.empty() || !st.principalRingAtomsSet.empty() || (q.parentCtx && !q.parentCtx->nSubFragments.empty())) {
            std::map<QString, std::vector<QString>> prefixLocantsMap;
            for (const auto &sub : st.collectedSubstituents) {
                if (!periphMap.count(sub.first)) {
                    return {RingSystemNameResult{false, "Failed to compute peripheral locant for substituent.", "", {}}};
                }
                prefixLocantsMap[sub.second].push_back(periphMap[sub.first]);
            }

            struct PrefixGroup { QString baseName; QString formattedStr; };
            std::vector<PrefixGroup> pGroups;
            for (auto it = prefixLocantsMap.begin(); it != prefixLocantsMap.end(); ++it) {
                std::vector<QString> locs = it->second;
                std::sort(locs.begin(), locs.end(), fusionLocantLess);
                QStringList locStrs;
                for (const QString &l : locs) locStrs.append(l);
                pGroups.push_back({alphabetizationKey(it->first), joinLocantsAndSubstituent(locStrs, it->first)});
            }
            if (q.parentCtx) {
                for (const auto &frag : q.parentCtx->nSubFragments) {
                    pGroups.push_back({alphabetizationKey(frag.first), frag.second});
                }
            }
            std::sort(pGroups.begin(), pGroups.end(), [](const PrefixGroup &a, const PrefixGroup &b) {
                return a.baseName.toLower() < b.baseName.toLower();
            });
            if (!pGroups.empty()) {
                QStringList pStrs;
                for (const auto &pg : pGroups) pStrs.append(pg.formattedStr);
                prefixPart = pStrs.join("-");
            }

            std::vector<QString> ihLocants;
            for (int node : ihNodes) {
                if (!periphMap.count(node)) {
                    return {RingSystemNameResult{false, "Failed to compute peripheral locant for indicated hydrogen.", "", {}}};
                }
                ihLocants.push_back(periphMap[node]);
            }
            std::sort(ihLocants.begin(), ihLocants.end(), fusionLocantLess);
            QStringList ihParts;
            for (const QString &loc : ihLocants) ihParts.append(loc + "H");
            ihPrefix = ihParts.isEmpty() ? QString() : (ihParts.join(",") + "-");

            std::vector<QString> hydroLocStrs;
            for (int node : st.hydroPositionNodes) {
                if (!periphMap.count(node)) {
                    return {RingSystemNameResult{false, "Failed to compute peripheral locant for hydro-prefix.", "", {}}};
                }
                hydroLocStrs.push_back(periphMap[node]);
            }
            std::sort(hydroLocStrs.begin(), hydroLocStrs.end(), fusionLocantLess);
            if (!hydroLocStrs.empty()) {
                QString countWord;
                switch (hydroLocStrs.size()) {
                    case 2: countWord = "di"; break;
                    case 4: countWord = "tetra"; break;
                    case 6: countWord = "hexa"; break;
                    case 8: countWord = "octa"; break;
                    case 10: countWord = "deca"; break;
                    default:
                        return {RingSystemNameResult{false, "Unsupported hydro-prefix position count.", "", {}}};
                }
                QStringList hydroLocQList;
                for (const QString &s : hydroLocStrs) hydroLocQList.append(s);
                hydroPrefix = hydroLocQList.join(",") + "-" + countWord + "hydro";
            }
        }

        if (q.parentCtx && !q.parentCtx->principalRingAtoms.empty() && !q.parentCtx->suffixWord.isEmpty()) {
            std::vector<QString> pLocStrs;
            for (int pNode : q.parentCtx->principalRingAtoms) {
                if (!periphMap.count(pNode)) {
                    return {RingSystemNameResult{false, "Failed to compute peripheral locant for principal group.", "", {}}};
                }
                QString locStr = periphMap[pNode];
                bool okInt = false;
                locStr.toInt(&okInt);
                if (!okInt) {
                    return {RingSystemNameResult{false, "Principal group on bridgehead atom of fused ring system is not supported.", "", {}}};
                }
                pLocStrs.push_back(locStr);
            }
            std::sort(pLocStrs.begin(), pLocStrs.end(), fusionLocantLess);
            QStringList pLocQList;
            for (const QString &s : pLocStrs) pLocQList.append(s);
            if (q.parentCtx->elideTerminalE && resultName.endsWith('e')) resultName.chop(1);
            resultName += "-" + pLocQList.join(",") + "-" + q.parentCtx->suffixWord;
        }

        QString satPart = hydroPrefix;
        if (!ihPrefix.isEmpty()) {
            if (!satPart.isEmpty()) satPart += "-";
            satPart += ihPrefix;
        }
        QString satJoiner = (!satPart.isEmpty() && !satPart.endsWith('-') && !resultName.isEmpty() && resultName[0].isDigit()) ? "-" : "";
        QString satPlusParent = satPart + satJoiner + resultName;
        if (!q.omitPrefixInBaseName && !prefixPart.isEmpty()) {
            QString sep = (!satPlusParent.isEmpty() && satPlusParent[0].isDigit()) ? "-" : "";
            resultName = prefixPart + sep + satPlusParent;
        } else {
            resultName = satPlusParent;
        }
        if (q.parentCtx) {
            const QString estPfx = iupacResolveFusedEsterPrefix(*q.parentCtx, periphMap);
            if (!estPfx.isEmpty()) resultName = estPfx + " " + resultName;
        }
    }

    if (resultName.isEmpty()) {
        return {RingSystemNameResult{false, "Failed to generate valid generic fusion nomenclature components (unsupported ring type).", "", {}}};
    }
    if (q.outHandledStereo) q.outHandledStereo->insert(st.fusedHandledStereoPre.begin(), st.fusedHandledStereoPre.end());
    if (q.outHandledBonds) q.outHandledBonds->insert(st.fusedHandledBondsPre.begin(), st.fusedHandledBondsPre.end());
    return {RingSystemNameResult{true, "", resultName, periphMap}};
}

} // namespace iupac_fusion
