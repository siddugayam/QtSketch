#include "IupacFusionInternal.h"
#include "NameAssembly.h"
#include "PeripheralNumbering.h"
#include <QStringList>
#include <algorithm>
#include <cmath>
#include <map>
#include <set>
#include <vector>

namespace iupac_fusion {

static QString buildChromeneName(const Graph &g, const BenzoFusionState &st, const QString &stemC, PeripheralNumberingOptions pnOpts, LocantMap &outLocMap) {
    int indH = findIndicatedHydrogenLocant(g, st.heteroCycle);
    if (indH > 0) pnOpts.indicatedHBearingNodes = {st.heteroCycle[indH - 1]};
    outLocMap = computePeripheralNumbering(g, st.ring1Nodes, st.ring2Nodes, st.bhA, st.bhB, pnOpts);
    QString ihPfx;
    if (indH > 0) {
        int ihNode = st.heteroCycle[indH - 1];
        if (outLocMap.count(ihNode) && !outLocMap[ihNode].endsWith("a") && !outLocMap[ihNode].endsWith("b")) {
            ihPfx = outLocMap[ihNode] + "H-";
        }
    }
    return ihPfx + stemC;
}

static QString formatPartialP31Prefix(const BenzoFusionState &st, const LocantMap &localLocMap, bool &okOut) {
    okOut = false;
    QString ihLocStr = (st.p31IndicatedHNode != -1 && localLocMap.count(st.p31IndicatedHNode))
        ? localLocMap.at(st.p31IndicatedHNode) : QString();
    bool hasIh = (st.p31IndicatedHNode != -1);
    QStringList hydroLocStrs;
    bool hydroValid = !hasIh || (!ihLocStr.isEmpty() && !ihLocStr.endsWith("a") && !ihLocStr.endsWith("b"));
    for (int hn : st.p31HydroNodes) {
        QString hLoc = localLocMap.count(hn) ? localLocMap.at(hn) : QString();
        if (hLoc.isEmpty() || hLoc.endsWith("a") || hLoc.endsWith("b")) { hydroValid = false; break; }
        hydroLocStrs.append(hLoc);
    }
    if (!hydroValid) return QString();
    std::sort(hydroLocStrs.begin(), hydroLocStrs.end(), fusionLocantLess);
    QString hydroPfx = hydroLocStrs.isEmpty()
        ? QString()
        : (hydroLocStrs.join(",") + "-" + multiPrefix(static_cast<int>(hydroLocStrs.size())) + "hydro-");
    QString ihPart = hasIh ? (ihLocStr + "H-") : QString();
    okOut = true;
    return hydroPfx + ihPart;
}

RingSystemNameResult namePhase31BenzoFusionImpl(const BenzoFusionQuery &q) {
    const Graph &g = q.g;
    BenzoFusionState st;
    RingSystemNameResult earlyOut{false, "Phase 31: no match", "", {}};
    if (!classifyPhase31BenzoPartner(q, st, earlyOut)) {
        return earlyOut;
    }

    auto directPrincipalTier = [&](int ringNode, int exoIdx) -> int {
        const int nei = g.nodes[ringNode].neighbors[exoIdx];
        const int ord = g.nodes[ringNode].bondOrders[exoIdx];
        const int z = g.nodes[nei].atomicNumber;
        if (g.nodes[ringNode].atomicNumber == 6 && ord == 2 &&
            (z == 8 || z == 16) && g.nodes[nei].neighbors.size() == 1) {
            return 5; // ring ketone / thione
        }
        if (ord != 1) return 100;
        if (z == 6) {
            bool hasDoubleO = false, hasSingleOH = false, hasSingleOR = false;
            bool hasHalide = false, hasAmideN = false, hasTripleN = false;
            int otherHeavy = 0;
            for (size_t m = 0; m < g.nodes[nei].neighbors.size(); ++m) {
                const int c2 = g.nodes[nei].neighbors[m];
                if (c2 == ringNode) continue;
                const int bo = g.nodes[nei].bondOrders[m];
                const int z2 = g.nodes[c2].atomicNumber;
                if (z2 <= 1) continue;
                ++otherHeavy;
                if (bo == 2 && (z2 == 8 || z2 == 16) && g.nodes[c2].neighbors.size() == 1) hasDoubleO = true;
                else if (bo == 1 && (z2 == 8 || z2 == 16) && g.nodes[c2].neighbors.size() == 1 && g.nodes[c2].totalH >= 1) hasSingleOH = true;
                else if (bo == 1 && (z2 == 8 || z2 == 16) && g.nodes[c2].neighbors.size() == 2) hasSingleOR = true;
                else if (bo == 1 && (z2 == 9 || z2 == 17 || z2 == 35 || z2 == 53) && g.nodes[c2].neighbors.size() == 1) hasHalide = true;
                else if (bo == 1 && z2 == 7) hasAmideN = true;
                else if (bo == 3 && z2 == 7 && g.nodes[c2].neighbors.size() == 1) hasTripleN = true;
            }
            if (hasDoubleO && otherHeavy == 2) {
                if (hasSingleOH) return 1; // carboxylic / thiocarboxylic acid
                if (hasSingleOR || hasHalide || hasAmideN) return 2; // ester / acyl halide / carboxamide
            }
            if (hasTripleN && otherHeavy == 1) return 3; // carbonitrile
            if (hasDoubleO && otherHeavy == 1 && g.nodes[nei].totalH >= 1) return 4; // carbaldehyde
        } else if (z == 16 || z == 15) {
            int oxoCnt = 0, ohCnt = 0, nhCnt = 0;
            for (size_t m = 0; m < g.nodes[nei].neighbors.size(); ++m) {
                const int s2 = g.nodes[nei].neighbors[m];
                if (s2 == ringNode) continue;
                const int bo = g.nodes[nei].bondOrders[m];
                const int z2 = g.nodes[s2].atomicNumber;
                if (bo == 2 && z2 == 8 && g.nodes[s2].neighbors.size() == 1) ++oxoCnt;
                else if (bo == 1 && z2 == 8 && g.nodes[s2].neighbors.size() == 1 && g.nodes[s2].totalH >= 1) ++ohCnt;
                else if (bo == 1 && z2 == 7) ++nhCnt;
            }
            if (oxoCnt >= 1 && ohCnt >= 1) return 1; // sulfonic / sulfinic / phosphonic acid
            if (oxoCnt >= 1 && nhCnt >= 1) return 2; // sulfonamide / sulfinamide
        } else if (z == 8 && g.nodes[nei].neighbors.size() == 1 && g.nodes[nei].totalH >= 1) {
            return 6; // hydroxy / thiol subordinate to ring ketone, senior when alone
        } else if (z == 7 && g.nodes[nei].neighbors.size() + g.nodes[nei].totalH <= 3) {
            return 7;
        }
        return 100;
    };

    std::set<int> substituentBearingNodes;
    std::map<int, int> nodeBestTier;
    int bestSystemTier = 100;
    bool hasRingKetone = false;
    for (int n : st.allSystemNodes) {
        for (size_t k = 0; k < g.nodes[n].neighbors.size(); ++k) {
            int nei = g.nodes[n].neighbors[k];
            if (st.allSystemNodes.count(nei) || g.nodes[nei].atomicNumber <= 1) continue;
            substituentBearingNodes.insert(n);
            const int tier = directPrincipalTier(n, static_cast<int>(k));
            if (tier == 5) hasRingKetone = true;
            if (tier <= 5) {
                auto it = nodeBestTier.find(n);
                if (it == nodeBestTier.end() || tier < it->second) nodeBestTier[n] = tier;
                if (tier < bestSystemTier) bestSystemTier = tier;
            }
        }
    }
    std::set<int> p31PrincipalNodes;
    if (hasRingKetone && bestSystemTier <= 5) {
        for (const auto &kv : nodeBestTier) {
            if (kv.second == bestSystemTier) p31PrincipalNodes.insert(kv.first);
        }
    }
    PeripheralNumberingOptions basePnOpts;
    basePnOpts.substituentBearingNodes = substituentBearingNodes;
    basePnOpts.principalGroupBearingNodes = p31PrincipalNodes;
    basePnOpts.mol = q.mol;
    LocantMap selectedLocantMap;

    auto getDistInCycle = [&](int uIdx, int vIdx) {
        int diff = std::abs(uIdx - vIdx);
        return std::min(diff, st.hSize - diff);
    };

    if (st.cOk && !st.matchedKetoAnhydride && st.idxA != -1 && st.idxB != -1) {
        const RingType hType = st.hType;
        if (hType == RingType::FURAN || hType == RingType::THIOPHENE ||
            hType == RingType::SELENOPHENE || hType == RingType::TELLUROPHENE ||
            hType == RingType::PHOSPHININE ||
            hType == RingType::PYRROLE || hType == RingType::PYRIDINE ||
            hType == RingType::PYRAN || hType == RingType::THIOPYRAN) {
            if (st.ringHeteroNodes.size() == 1) {
                int hNode = st.ringHeteroNodes[0];
                int idxH = -1;
                for (int i = 0; i < st.hSize; ++i) {
                    if (st.heteroCycle[i] == hNode) idxH = i;
                }
                if (idxH != -1) {
                    int minDist = std::min(getDistInCycle(idxH, st.idxA), getDistInCycle(idxH, st.idxB));
                    if (minDist == 1) {
                        if (hType == RingType::FURAN) st.resultName = "benzofuran";
                        else if (hType == RingType::THIOPHENE) st.resultName = "benzothiophene";
                        else if (hType == RingType::SELENOPHENE) st.resultName = "benzoselenophene";
                        else if (hType == RingType::TELLUROPHENE) st.resultName = "benzotellurophene";
                        else if (hType == RingType::PHOSPHININE) st.resultName = "benzophosphinine";
                        else if (hType == RingType::PYRROLE) st.resultName = "indole";
                        else if (hType == RingType::PYRIDINE) {
                            bool n1UnsubstitutedNH = (g.nodes[hNode].totalH >= 1);
                            if (n1UnsubstitutedNH) {
                                for (int nei : g.nodes[hNode].neighbors) {
                                    if (!st.allSystemNodes.count(nei) && g.nodes[nei].atomicNumber > 1) {
                                        n1UnsubstitutedNH = false;
                                        break;
                                    }
                                }
                            }
                            int c4 = (st.hSize == 6) ? st.heteroCycle[(idxH + 3) % st.hSize] : -1;
                            bool c4HasDblO = false;
                            if (c4 != -1 && g.nodes[c4].atomicNumber == 6) {
                                for (size_t j = 0; j < g.nodes[c4].neighbors.size(); ++j) {
                                    int nei = g.nodes[c4].neighbors[j];
                                    if (!st.allSystemNodes.count(nei) && g.nodes[c4].bondOrders[j] == 2 &&
                                        g.nodes[nei].atomicNumber == 8 && g.nodes[nei].neighbors.size() == 1) {
                                        c4HasDblO = true;
                                        break;
                                    }
                                }
                            }
                            int totalChalcC = 0;
                            bool hasOtherAcylC = false;
                            for (int rn : st.allSystemNodes) {
                                if (g.nodes[rn].atomicNumber != 6) continue;
                                for (size_t j = 0; j < g.nodes[rn].neighbors.size(); ++j) {
                                    int nei = g.nodes[rn].neighbors[j];
                                    if (st.allSystemNodes.count(nei)) continue;
                                    int bo = g.nodes[rn].bondOrders[j];
                                    int nz = g.nodes[nei].atomicNumber;
                                    if (bo == 2 && (nz == 8 || nz == 16) && g.nodes[nei].neighbors.size() == 1) {
                                        totalChalcC++;
                                    } else if (rn != c4 && bo == 1 && nz == 6 && !hasOtherAcylC) {
                                        for (size_t m = 0; m < g.nodes[nei].neighbors.size(); ++m) {
                                            int cNei = g.nodes[nei].neighbors[m];
                                            if (g.nodes[cNei].atomicNumber == 8 && g.nodes[nei].bondOrders[m] == 2) {
                                                hasOtherAcylC = true;
                                                break;
                                            }
                                        }
                                    }
                                }
                            }
                            st.resultName = (n1UnsubstitutedNH && c4HasDblO && totalChalcC == 1 && hasOtherAcylC)
                                ? QStringLiteral("1,4-dihydroquinoline")
                                : QStringLiteral("quinoline");
                        } else if (hType == RingType::PYRAN || hType == RingType::THIOPYRAN) {
                            st.resultName = buildChromeneName(g, st, (hType == RingType::PYRAN) ? "chromene" : "thiochromene", basePnOpts, selectedLocantMap);
                        }
                    } else if (minDist == 2) {
                        if (hType == RingType::FURAN) st.resultName = "isobenzofuran";
                        else if (hType == RingType::THIOPHENE) st.resultName = "isobenzothiophene";
                        else if (hType == RingType::SELENOPHENE) st.resultName = "isobenzoselenophene";
                        else if (hType == RingType::TELLUROPHENE) st.resultName = "isobenzotellurophene";
                        else if (hType == RingType::PHOSPHININE) st.resultName = "isobenzophosphinine";
                        else if (hType == RingType::PYRROLE) st.resultName = "isoindole";
                        else if (hType == RingType::PYRIDINE) st.resultName = "isoquinoline";
                        else if (hType == RingType::PYRAN || hType == RingType::THIOPYRAN) {
                            st.resultName = buildChromeneName(g, st, (hType == RingType::PYRAN) ? "isochromene" : "isothiochromene", basePnOpts, selectedLocantMap);
                        }
                    }
                }
            }
        } else if (hType == RingType::IMIDAZOLE) {
            st.resultName = "benzimidazole";
        } else if (hType == RingType::THIAZOLE) {
            st.resultName = "[1,3]benzothiazole";
        } else if (hType == RingType::OXAZOLE) {
            st.resultName = "[1,3]benzoxazole";
        } else if (hType == RingType::PYRIMIDINE) {
            st.resultName = "quinazoline";
        } else if (hType == RingType::PYRAZINE) {
            st.resultName = "quinoxaline";
        } else if (hType == RingType::PYRIDAZINE) {
            if (st.ringHeteroNodes.size() == 2) {
                int idxH1 = -1, idxH2 = -1;
                for (int i = 0; i < st.hSize; ++i) {
                    if (st.heteroCycle[i] == st.ringHeteroNodes[0]) idxH1 = i;
                    if (st.heteroCycle[i] == st.ringHeteroNodes[1]) idxH2 = i;
                }
                if (idxH1 != -1 && idxH2 != -1) {
                    int minDist = std::min({
                        getDistInCycle(idxH1, st.idxA),
                        getDistInCycle(idxH1, st.idxB),
                        getDistInCycle(idxH2, st.idxA),
                        getDistInCycle(idxH2, st.idxB)
                    });
                    if (minDist == 1) st.resultName = "cinnoline";
                    else if (minDist == 2) st.resultName = "phthalazine";
                }
            }
        } else if (hType == RingType::AZEPINE || hType == RingType::OXEPINE ||
                   hType == RingType::THIEPINE || hType == RingType::SELENEPINE ||
                   hType == RingType::TELLUREPINE) {
            if (st.ringHeteroNodes.size() == 1) {
                int hNode = st.ringHeteroNodes[0];
                int idxH = -1;
                for (int i = 0; i < st.hSize; ++i) {
                    if (st.heteroCycle[i] == hNode) idxH = i;
                }
                if (idxH != -1) {
                    int minDist = std::min(getDistInCycle(idxH, st.idxA), getDistInCycle(idxH, st.idxB));
                    if (minDist >= 1 && minDist <= 3) {
                        QString stem;
                        if (hType == RingType::AZEPINE) stem = "azepine";
                        else if (hType == RingType::OXEPINE) stem = "oxepine";
                        else if (hType == RingType::THIEPINE) stem = "thiepine";
                        else if (hType == RingType::SELENEPINE) stem = "selenepine";
                        else stem = "tellurepine";

                        QString benzoPfx = isVowel(stem[0]) ? "benz" : "benzo";
                        PeripheralNumberingOptions pnOpts = basePnOpts;
                        if (st.matchedPartialDiazepinone) {
                            if (st.p31IndicatedHNode != -1) pnOpts.indicatedHBearingNodes = {st.p31IndicatedHNode};
                            pnOpts.hydroLocantBearingNodes.insert(st.p31HydroNodes.begin(), st.p31HydroNodes.end());
                            selectedLocantMap = computePeripheralNumbering(g, st.ring1Nodes, st.ring2Nodes, st.bhA, st.bhB, pnOpts);
                            bool okPart = false;
                            QString partialPfx = formatPartialP31Prefix(st, selectedLocantMap, okPart);
                            if (okPart) {
                                st.resultName = partialPfx + QString::number(minDist) + "-" + benzoPfx + stem;
                            }
                        } else {
                            int ihNode = -1;
                            for (int hn : st.heteroNodes) {
                                if (hn == st.bhA || hn == st.bhB) continue;
                                bool allSingleInSys = true;
                                for (size_t j = 0; j < g.nodes[hn].neighbors.size(); ++j) {
                                    if (st.allSystemNodes.count(g.nodes[hn].neighbors[j]) && g.nodes[hn].bondOrders[j] != 1) {
                                        allSingleInSys = false;
                                        break;
                                    }
                                }
                                if (allSingleInSys && g.nodes[hn].totalH >= 1) { ihNode = hn; break; }
                            }
                            if (ihNode != -1) pnOpts.indicatedHBearingNodes = {ihNode};
                            selectedLocantMap = computePeripheralNumbering(g, st.ring1Nodes, st.ring2Nodes, st.bhA, st.bhB, pnOpts);
                            QString ihPfx;
                            if (ihNode != -1 && selectedLocantMap.count(ihNode)) {
                                const QString &ihLoc = selectedLocantMap[ihNode];
                                if (!ihLoc.isEmpty() && !ihLoc.endsWith("a") && !ihLoc.endsWith("b")) {
                                    ihPfx = ihLoc + "H-";
                                }
                            }
                            st.resultName = ihPfx + QString::number(minDist) + "-" + benzoPfx + stem;
                        }
                    }
                }
            }
        } else if (hType == RingType::ISOTHIAZOLE || hType == RingType::ISOXAZOLE) {
            if (st.ringHeteroNodes.size() == 2) {
                int het1 = st.ringHeteroNodes[0];
                int het2 = st.ringHeteroNodes[1];
                int idxHet1 = -1, idxHet2 = -1;
                for (int i = 0; i < st.hSize; ++i) {
                    if (st.heteroCycle[i] == het1) idxHet1 = i;
                    if (st.heteroCycle[i] == het2) idxHet2 = i;
                }
                if (idxHet1 != -1 && idxHet2 != -1) {
                    int hetChalcogen = -1, hetN = -1, idxChalcogen = -1, idxN = -1;
                    if (g.nodes[het1].atomicNumber == 7) {
                        hetN = het1; idxN = idxHet1; hetChalcogen = het2; idxChalcogen = idxHet2;
                    } else if (g.nodes[het2].atomicNumber == 7) {
                        hetN = het2; idxN = idxHet2; hetChalcogen = het1; idxChalcogen = idxHet1;
                    }
                    if (hetN != -1 && hetChalcogen != -1 && idxN != -1 && idxChalcogen != -1) {
                        int minDistN = std::min(getDistInCycle(idxN, st.idxA), getDistInCycle(idxN, st.idxB));
                        int minDistChalcogen = std::min(getDistInCycle(idxChalcogen, st.idxA), getDistInCycle(idxChalcogen, st.idxB));
                        if (minDistN < minDistChalcogen) {
                            st.resultName = (hType == RingType::ISOTHIAZOLE) ? "[2,1]benzothiazole" : "[2,1]benzoxazole";
                        } else {
                            st.resultName = (hType == RingType::ISOTHIAZOLE) ? "[1,2]benzothiazole" : "[1,2]benzoxazole";
                        }
                    }
                }
            }
        } else if (hType == RingType::GENERAL_HETEROCYCLE) {
            if (isOxineAzineExcluded(g, st.ringHeteroNodes, st.hSize)) {
                return {false, "Phase 31: no match", "", {}};
            }
            auto buildFromFusionAtom = [&](int fusionIdx, int otherFusionIdx) {
                int dir = ((fusionIdx + 1) % st.hSize == otherFusionIdx) ? -1 : 1;
                int startIdx = (fusionIdx + dir + st.hSize) % st.hSize;
                std::vector<int> cand(st.hSize);
                for (int i = 0; i < st.hSize; ++i) {
                    cand[i] = st.heteroCycle[((startIdx + dir * i) % st.hSize + st.hSize) % st.hSize];
                }
                return cand;
            };
            std::vector<int> candFromA = buildFromFusionAtom(st.idxA, st.idxB);
            std::vector<int> candFromB = buildFromFusionAtom(st.idxB, st.idxA);

            auto heteroLocants = [&](const std::vector<int> &cand) {
                std::vector<int> locs;
                for (int i = 0; i < st.hSize; ++i) {
                    if (g.nodes[cand[i]].atomicNumber != 6) locs.push_back(i + 1);
                }
                return locs;
            };
            const std::vector<int> &chosenCand = (heteroLocants(candFromA) <= heteroLocants(candFromB)) ? candFromA : candFromB;
            PeripheralNumberingOptions pnOpts = basePnOpts;
            int indicatedH = -1;
            if (st.matchedPartialDiazepinone) {
                if (st.p31IndicatedHNode != -1) pnOpts.indicatedHBearingNodes = {st.p31IndicatedHNode};
                pnOpts.hydroLocantBearingNodes.insert(st.p31HydroNodes.begin(), st.p31HydroNodes.end());
            } else {
                indicatedH = findIndicatedHydrogenLocant(g, chosenCand);
                if (indicatedH > 0) pnOpts.indicatedHBearingNodes = {chosenCand[indicatedH - 1]};
            }
            selectedLocantMap = computePeripheralNumbering(g, st.ring1Nodes, st.ring2Nodes, st.bhA, st.bhB, pnOpts);
            const LocantMap &localLocantMap = selectedLocantMap;

            if (st.ringHeteroNodes.size() == 2) {
                int zA0 = g.nodes[st.ringHeteroNodes[0]].atomicNumber;
                int zB0 = g.nodes[st.ringHeteroNodes[1]].atomicNumber;
                if ((zA0 == 7) != (zB0 == 7)) {
                    int nNode = (zA0 == 7) ? st.ringHeteroNodes[0] : st.ringHeteroNodes[1];
                    int xNode = (zA0 == 7) ? st.ringHeteroNodes[1] : st.ringHeteroNodes[0];
                    if (hwSeniorityRank(g.nodes[xNode].atomicNumber) < hwSeniorityRank(7)) {
                        auto numericLocantPart = [](const QString &s) -> int {
                            QString digits;
                            for (QChar c : s) { if (c.isDigit()) digits += c; else break; }
                            return digits.isEmpty() ? -1 : digits.toInt();
                        };
                        int nNum = numericLocantPart(localLocantMap.count(nNode) ? localLocantMap.at(nNode) : QString());
                        int xNum = numericLocantPart(localLocantMap.count(xNode) ? localLocantMap.at(xNode) : QString());
                        if (nNum >= 0 && xNum >= 0 && nNum < xNum) {
                            return {false, "Heteroatom seniority between nitrogen and a more senior chalcogen (O/S/Se/Te) in this fused ring could not be verified as correctly numbered; rejecting rather than risk an incorrectly ordered locant.", "", {}};
                        }
                    }
                }
            }

            static const int citOrd[] = {8, 16, 34, 52, 7, 15, 33, 51, 83, 14, 32, 50, 82, 5};
            static const int citOrdLen = 14;
            std::map<int, std::vector<QString>> locStrsByZ;
            std::vector<int> allZ;
            bool allLocantsNumeric = true;
            for (int i = 0; i < st.hSize; ++i) {
                int node = chosenCand[i];
                int zz = g.nodes[node].atomicNumber;
                if (zz != 6) {
                    QString locStr = localLocantMap.count(node) ? localLocantMap.at(node) : QString();
                    if (locStr.isEmpty() || locStr.endsWith("a") || locStr.endsWith("b")) allLocantsNumeric = false;
                    locStrsByZ[zz].push_back(locStr);
                    allZ.push_back(zz);
                }
            }

            if (allLocantsNumeric) {
                QStringList allLStrs;
                for (int k = 0; k < citOrdLen; ++k) {
                    auto it2 = locStrsByZ.find(citOrd[k]);
                    if (it2 != locStrsByZ.end()) {
                        std::sort(it2->second.begin(), it2->second.end(), fusionLocantLess);
                        for (const QString &l : it2->second) allLStrs.append(l);
                    }
                }
                QString locPfx = allLStrs.join(",") + "-";
                QString ePfxs;
                for (int k = 0; k < citOrdLen; ++k) {
                    int zz = citOrd[k];
                    auto it2 = locStrsByZ.find(zz);
                    if (it2 == locStrsByZ.end()) continue;
                    QString ap = hwAPrefix(zz);
                    QString mp = multiPrefix(static_cast<int>(it2->second.size()));
                    if (mp.endsWith('a') && isVowel(ap[0])) mp.chop(1);
                    QString chunk = mp + ap;
                    if (!ePfxs.isEmpty() && ePfxs.endsWith('a') && chunk.startsWith('a')) ePfxs.chop(1);
                    ePfxs += chunk;
                }
                QString stem = hwGeneralRingStem(st.hSize, allZ);
                if (!stem.isEmpty()) {
                    if (ePfxs.endsWith('a') && isVowel(stem[0])) ePfxs.chop(1);
                    QString bareStem = ePfxs + stem;
                    QString benzoPrefix = "benzo";
                    if (!bareStem.isEmpty() && isVowel(bareStem[0])) benzoPrefix.chop(1);

                    if (st.matchedPartialDiazepinone) {
                        bool okPart = false;
                        QString partialPfx = formatPartialP31Prefix(st, localLocantMap, okPart);
                        if (okPart) {
                            st.resultName = partialPfx + locPfx + benzoPrefix + bareStem;
                        }
                    } else {
                        QString ihPfx;
                        if (indicatedH > 0) {
                            int ihNode = chosenCand[indicatedH - 1];
                            QString ihLocStr = localLocantMap.count(ihNode) ? localLocantMap.at(ihNode) : QString();
                            if (!ihLocStr.isEmpty() && !ihLocStr.endsWith("a") && !ihLocStr.endsWith("b")) {
                                ihPfx = ihLocStr + "H-";
                            }
                        }
                        st.resultName = ihPfx + locPfx + benzoPrefix + bareStem;
                    }
                }
            }
        }
    }

    if (!st.resultName.isEmpty()) {
        if (selectedLocantMap.empty()) {
            selectedLocantMap = computePeripheralNumbering(g, st.ring1Nodes, st.ring2Nodes, st.bhA, st.bhB, basePnOpts);
        }
        if (selectedLocantMap.empty()) {
            return {false, "Fused ring systems other than naphthalene are not supported in this phase.", "", {}};
        }
        return {true, "", st.resultName, selectedLocantMap};
    }

    return {false, "Phase 31: no match", "", {}};
}

} // namespace iupac_fusion
