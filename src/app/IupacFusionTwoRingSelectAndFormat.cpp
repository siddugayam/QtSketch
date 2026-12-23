#include "IupacFusionInternal.h"
#include "BondStereoPerception.h"
#include "FusionConstruction.h"
#include "NameAssembly.h"
#include <QStringList>
#include <algorithm>
#include <map>
#include <set>
#include <utility>
#include <vector>

namespace iupac_fusion {

TwoRingHeteroResult detectTwoRingHeteroFusionImpl(const TwoRingHeteroQuery &q) {
    TwoRingHeteroResult out;
    TwoRingHeteroState st;
    if (!setupAndClassifyTwoRingHetero(q, st)) return out;
    if (!validateTwoRingHeteroHydrogenState(q, st)) return out;

    const Graph &g = q.g;
    auto getRankHetero = [&](RingType t, const std::vector<int> &hNodes) {
        if (t == RingType::GENERAL_HETEROCYCLE) {
            int best = 99;
            for (int n : hNodes) {
                int z = g.nodes[n].atomicNumber;
                if (z == 7) return 1;
                if (z == 8) best = std::min(best, 2);
                else if (z == 16) best = std::min(best, 3);
                else if (z == 34) best = std::min(best, 4);
                else if (z == 52) best = std::min(best, 5);
                else if (z == 15) best = std::min(best, 6);
            }
            return best;
        }
        if (t == RingType::PYRIDINE || t == RingType::PYRIMIDINE ||
            t == RingType::PYRIDAZINE || t == RingType::PYRAZINE ||
            t == RingType::OXAZOLE || t == RingType::ISOXAZOLE ||
            t == RingType::THIAZOLE || t == RingType::ISOTHIAZOLE ||
            t == RingType::SELENAZOLE || t == RingType::ISOSELENAZOLE ||
            t == RingType::PYRROLE || t == RingType::IMIDAZOLE ||
            t == RingType::PYRAZOLE || t == RingType::AZEPINE) return 1;
        if (t == RingType::FURAN || t == RingType::PYRAN || t == RingType::OXEPINE) return 2;
        if (t == RingType::THIOPHENE || t == RingType::THIOPYRAN || t == RingType::THIEPINE) return 3;
        if (t == RingType::SELENOPHENE || t == RingType::SELENEPINE) return 4;
        if (t == RingType::TELLUROPHENE || t == RingType::TELLUREPINE) return 5;
        if (t == RingType::PHOSPHININE) return 6;
        return 99;
    };

    auto getNumHetero = [](RingType t, const std::vector<int> &hNodes) {
        if (t == RingType::GENERAL_HETEROCYCLE) return static_cast<int>(hNodes.size());
        if (t == RingType::PYRIMIDINE || t == RingType::PYRIDAZINE ||
            t == RingType::PYRAZINE || t == RingType::OXAZOLE ||
            t == RingType::ISOXAZOLE || t == RingType::THIAZOLE ||
            t == RingType::ISOTHIAZOLE || t == RingType::SELENAZOLE ||
            t == RingType::ISOSELENAZOLE || t == RingType::IMIDAZOLE ||
            t == RingType::PYRAZOLE) return 2;
        return 1;
    };

    int rHetero1Rank = getRankHetero(st.type1, st.rHetero1);
    int rHetero2Rank = getRankHetero(st.type2, st.rHetero2);
    int size1 = static_cast<int>(st.ring1Nodes.size());
    int size2 = static_cast<int>(st.ring2Nodes.size());
    int nHet1 = getNumHetero(st.type1, st.rHetero1);
    int nHet2 = getNumHetero(st.type2, st.rHetero2);

    int baseChoice = 0;
    if (st.type1 == st.type2 && st.type1 != RingType::GENERAL_HETEROCYCLE) {
        baseChoice = 1;
    } else if (rHetero1Rank != rHetero2Rank) {
        baseChoice = (rHetero1Rank < rHetero2Rank) ? 1 : 2;
    } else if (size1 != size2) {
        baseChoice = (size1 > size2) ? 1 : 2;
    } else if (nHet1 != nHet2) {
        baseChoice = (nHet1 > nHet2) ? 1 : 2;
    } else {
        auto getVariety = [&](const std::vector<int> &hNodes) {
            std::set<int> elems;
            for (int n : hNodes) elems.insert(g.nodes[n].atomicNumber);
            return static_cast<int>(elems.size());
        };
        int variety1 = getVariety(st.rHetero1);
        int variety2 = getVariety(st.rHetero2);
        if (variety1 != variety2) {
            baseChoice = (variety1 > variety2) ? 1 : 2;
        } else {
            auto altRank = [](int z) {
                switch (z) {
                    case 9: return 1; case 17: return 2; case 35: return 3; case 53: return 4;
                    case 8: return 5; case 16: return 6; case 34: return 7; case 52: return 8;
                    case 7: return 9; case 15: return 10; default: return 99;
                }
            };
            auto getTopAltRank = [&](const std::vector<int> &hNodes) {
                int best = 99;
                for (int n : hNodes) best = std::min(best, altRank(g.nodes[n].atomicNumber));
                return best;
            };
            int alt1 = getTopAltRank(st.rHetero1);
            int alt2 = getTopAltRank(st.rHetero2);
            if (alt1 != alt2) {
                baseChoice = (alt1 < alt2) ? 1 : 2;
            } else {
                auto getOwnLocants = [&](RingType t, const std::vector<int> &hNodes, int rSize, const std::vector<int> &rCycle) -> std::vector<int> {
                    if (t == RingType::GENERAL_HETEROCYCLE) {
                        IntVecVec cands = buildTwoRingCandidates(g, t, hNodes, rSize, rCycle);
                        std::vector<int> locs;
                        if (!cands.empty()) {
                            for (int i = 0; i < rSize; ++i) {
                                if (g.nodes[cands[0][i]].atomicNumber != 6) locs.push_back(i + 1);
                            }
                        }
                        return locs;
                    }
                    switch (t) {
                        case RingType::BENZENE: case RingType::CYCLOPENTADIENE: case RingType::CYCLOHEPTATRIENE:
                        case RingType::PYRIDINE: case RingType::PYRAN: case RingType::THIOPYRAN:
                        case RingType::PYRROLE: case RingType::FURAN: case RingType::THIOPHENE:
                        case RingType::SELENOPHENE: case RingType::TELLUROPHENE: case RingType::PHOSPHININE:
                        case RingType::AZEPINE: case RingType::OXEPINE: case RingType::THIEPINE:
                        case RingType::SELENEPINE: case RingType::TELLUREPINE:
                            return {1};
                        case RingType::PYRIDAZINE: case RingType::ISOXAZOLE: case RingType::ISOTHIAZOLE:
                        case RingType::PYRAZOLE: case RingType::ISOSELENAZOLE:
                            return {1, 2};
                        case RingType::PYRIMIDINE: case RingType::OXAZOLE: case RingType::THIAZOLE:
                        case RingType::IMIDAZOLE: case RingType::SELENAZOLE:
                            return {1, 3};
                        case RingType::PYRAZINE:
                            return {1, 4};
                        default:
                            return {};
                    }
                };
                std::vector<int> ownLoc1 = getOwnLocants(st.type1, st.rHetero1, size1, st.cycle1);
                std::vector<int> ownLoc2 = getOwnLocants(st.type2, st.rHetero2, size2, st.cycle2);
                if (ownLoc1 != ownLoc2) {
                    baseChoice = (ownLoc1 < ownLoc2) ? 1 : 2;
                } else {
                    IntPair fusionLoc1 = computeTwoRingFusionLocants(g, st.type1, st.rHetero1, st.cycle1, {st.bhA, st.bhB});
                    IntPair fusionLoc2 = computeTwoRingFusionLocants(g, st.type2, st.rHetero2, st.cycle2, {st.bhA, st.bhB});
                    if (fusionLoc1 < fusionLoc2) baseChoice = 1;
                    else if (fusionLoc2 < fusionLoc1) baseChoice = 2;
                    else if (st.type1 == st.type2) {
                        IntVecVec c1 = buildTwoRingCandidates(g, st.type1, st.rHetero1, size1, st.cycle1);
                        IntVecVec c2 = buildTwoRingCandidates(g, st.type2, st.rHetero2, size2, st.cycle2);
                        if (!c1.empty() && !c2.empty()) {
                            QString n1 = (st.type1 == RingType::GENERAL_HETEROCYCLE) ? buildGeneralHeterocycleName(g, c1[0], size1) : st.dummyRoot1;
                            QString n2 = (st.type2 == RingType::GENERAL_HETEROCYCLE) ? buildGeneralHeterocycleName(g, c2[0], size2) : st.dummyRoot2;
                            baseChoice = (n2 < n1) ? 2 : 1;
                        }
                    }
                }
            }
        }
    }
    if (baseChoice == 0) return out;

    RingType baseType = (baseChoice == 1) ? st.type1 : st.type2;
    RingType attType  = (baseChoice == 1) ? st.type2 : st.type1;
    const QString &baseRoot = (baseChoice == 1) ? st.dummyRoot1 : st.dummyRoot2;
    const QString &attRoot  = (baseChoice == 1) ? st.dummyRoot2 : st.dummyRoot1;
    const std::vector<int> &baseCycle  = (baseChoice == 1) ? st.cycle1 : st.cycle2;
    const std::vector<int> &attCycle   = (baseChoice == 1) ? st.cycle2 : st.cycle1;
    const std::vector<int> &baseHetero = (baseChoice == 1) ? st.rHetero1 : st.rHetero2;
    const std::vector<int> &attHetero  = (baseChoice == 1) ? st.rHetero2 : st.rHetero1;
    int baseSize = static_cast<int>(baseCycle.size());
    int attSize  = static_cast<int>(attCycle.size());

    IntVecVec baseCands = buildTwoRingCandidates(g, baseType, baseHetero, baseSize, baseCycle);
    IntVecVec attCands  = buildTwoRingCandidates(g, attType, attHetero, attSize, attCycle);
    if (baseCands.empty() || attCands.empty()) return out;

    struct BaseInfo { int nodeStart; int nodeEnd; };
    std::vector<BaseInfo> validBaseInfos;
    int minLetterIdx = 999;

    for (const auto &bCand : baseCands) {
        int posA = -1, posB = -1;
        for (int i = 0; i < baseSize; ++i) {
            if (bCand[i] == st.bhA) posA = i;
            if (bCand[i] == st.bhB) posB = i;
        }
        if (posA != -1 && posB != -1) {
            int locA = posA + 1, locB = posB + 1;
            int minL = std::min(locA, locB), maxL = std::max(locA, locB);
            int letterIdx = -1, nStart = -1, nEnd = -1;
            if (maxL == minL + 1) {
                letterIdx = minL - 1;
                nStart = (locA == minL) ? st.bhA : st.bhB;
                nEnd = (locA == minL) ? st.bhB : st.bhA;
            } else if (minL == 1 && maxL == baseSize) {
                letterIdx = baseSize - 1;
                nStart = (locA == baseSize) ? st.bhA : st.bhB;
                nEnd = (locA == 1) ? st.bhA : st.bhB;
            }
            if (letterIdx != -1) {
                if (letterIdx < minLetterIdx) {
                    minLetterIdx = letterIdx;
                    validBaseInfos = {{nStart, nEnd}};
                } else if (letterIdx == minLetterIdx) {
                    validBaseInfos.push_back({nStart, nEnd});
                }
            }
        }
    }
    if (minLetterIdx >= 999 || validBaseInfos.empty()) return out;

    IntPair bestAttPair = {999, 999};
    for (const auto &bInfo : validBaseInfos) {
        for (const auto &aCand : attCands) {
            int posStart = -1, posEnd = -1;
            for (int i = 0; i < attSize; ++i) {
                if (aCand[i] == bInfo.nodeStart) posStart = i;
                if (aCand[i] == bInfo.nodeEnd) posEnd = i;
            }
            if (posStart != -1 && posEnd != -1) {
                IntPair pairVal = {posStart + 1, posEnd + 1};
                if (pairVal < bestAttPair) bestAttPair = pairVal;
            }
        }
    }
    if (bestAttPair.first >= 999) return out;

    QString effAttRoot = (attType == RingType::GENERAL_HETEROCYCLE)
        ? buildGeneralHeterocycleName(g, attCands[0], attSize) : attRoot;
    QString effBaseRoot = (baseType == RingType::GENERAL_HETEROCYCLE)
        ? buildGeneralHeterocycleName(g, baseCands[0], baseSize) : baseRoot;
    auto getFusionPrefix = [&](RingType t, const QString &root) -> QString {
        return (t == RingType::GENERAL_HETEROCYCLE) ? toFusionPrefixBracketed(root) : getFusionPrefixShared(t);
    };
    auto getBaseName = [&](RingType t, const QString &root) -> QString {
        return (t == RingType::GENERAL_HETEROCYCLE) ? root : getBaseNameShared(t);
    };

    char baseLetterChar = static_cast<char>('a' + minLetterIdx);
    out.matched = true;
    out.bareBaseName = QString("%1[%2,%3-%4]%5")
        .arg(getFusionPrefix(attType, effAttRoot))
        .arg(bestAttPair.first)
        .arg(bestAttPair.second)
        .arg(baseLetterChar)
        .arg(getBaseName(baseType, effBaseRoot));
    out.ring1Nodes = std::move(st.ring1Nodes);
    out.ring2Nodes = std::move(st.ring2Nodes);
    out.bhA = st.bhA;
    out.bhB = st.bhB;
    out.nhNode = st.nhNode;
    out.needsIndicatedH = st.needsIndicatedH;
    out.hydroNodes = std::move(st.hydroNodes);
    out.addedHNode = st.addedHNode;
    return out;
}

bool formatTwoRingHeteroBaseNameImpl(const TwoRingHeteroResult &t2, const LocantMap &periphMap, QString &outBaseName) {
    QString base = t2.bareBaseName;
    if (t2.needsIndicatedH) {
        auto itIh = periphMap.find(t2.nhNode);
        if (itIh == periphMap.end() || itIh->second.isEmpty() || !itIh->second.back().isDigit()) {
            return false;
        }
        base = itIh->second + "H-" + base;
    }
    if (!t2.hydroNodes.empty()) {
        std::vector<int> locs;
        for (int hn : t2.hydroNodes) {
            auto itH = periphMap.find(hn);
            if (itH == periphMap.end()) return false;
            bool ok = false;
            int v = itH->second.toInt(&ok);
            if (!ok) return false;
            locs.push_back(v);
        }
        std::sort(locs.begin(), locs.end());
        QStringList ls;
        for (int v : locs) ls.append(QString::number(v));
        QString hydroPfx = ls.join(",") + "-" + multiPrefix(static_cast<int>(locs.size())) + "hydro";
        base = t2.needsIndicatedH ? (hydroPfx + "-" + base) : (hydroPfx + base);
    }
    outBaseName = base;
    return true;
}

std::set<int> collectFusedTraversedNodes(const Graph &g,
                                         const std::set<int> &systemNodes,
                                         int freeValenceAtom,
                                         const FusedParentContext *parentCtx) {
    std::set<int> visited = systemNodes;
    std::vector<int> q;
    for (int node : systemNodes) {
        if (node == freeValenceAtom || node < 0 || node >= static_cast<int>(g.nodes.size())) continue;
        for (int nei : g.nodes[node].neighbors) {
            if (nei < 0 || nei >= static_cast<int>(g.nodes.size())) continue;
            if (systemNodes.count(nei) || g.nodes[nei].atomicNumber == 1) continue;
            if (parentCtx && parentCtx->handledExocyclicNeighbors.count(nei)) continue;
            if (visited.insert(nei).second) q.push_back(nei);
        }
    }
    for (size_t i = 0; i < q.size(); ++i) {
        const int u = q[i];
        for (int nei : g.nodes[u].neighbors) {
            if (nei < 0 || nei >= static_cast<int>(g.nodes.size())) continue;
            if (g.nodes[nei].atomicNumber == 1) continue;
            if (visited.insert(nei).second) q.push_back(nei);
        }
    }
    return visited;
}

void computeStereoMapsForFusedImpl(const FusionStereoQuery &q, StereoByGraphMap &outStereoByGraphId, BondStereoMap &outBondStereo) {
    if (q.outHasUnresolvedAbs) *q.outHasUnresolvedAbs = false;
    if (q.mol < 0 || !iupacMolHasStereoOrCisTrans(q.mol)) return;
    bool boundedRefused = false;
    for (const auto &kv : computeAtomCIP(q.mol, &boundedRefused)) {
        auto gIt = q.indigoToGraphIdx.find(kv.first);
        if (gIt != q.indigoToGraphIdx.end()) {
            outStereoByGraphId[gIt->second] = kv.second;
        }
    }
    if (boundedRefused && q.outHasUnresolvedAbs &&
        hasUnresolvedGraphAbsCenter(q.mol, q.indigoToGraphIdx, outStereoByGraphId, q.traversedNodes)) {
        *q.outHasUnresolvedAbs = true;
    }
    std::map<int, int> dummyLocs;
    for (int n : q.ringUnionNodes) dummyLocs[n] = 1;
    iupacProcessDoubleBondStereo({q.mol, q.g, q.ringUnionNodes, dummyLocs, outStereoByGraphId, outBondStereo, false, q.ringUnionNodes});
}

} // namespace iupac_fusion
