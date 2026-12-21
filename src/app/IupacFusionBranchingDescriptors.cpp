#include "IupacFusionInternal.h"
#include "FusionConstruction.h"
#include "NameAssembly.h"
#include <algorithm>
#include <tuple>
#include <utility>
#include <vector>

namespace iupac_fusion {

static char sideLetterForPair(int loc1, int loc2, int ringSize = 6) {
    if (loc1 > loc2) std::swap(loc1, loc2);
    if (ringSize >= 3 && ringSize <= 7) {
        if (loc1 >= 1 && loc2 <= ringSize && loc2 - loc1 == 1) return static_cast<char>('a' + loc1 - 1);
        if (loc1 == 1 && loc2 == ringSize) return static_cast<char>('a' + ringSize - 1);
        return '?';
    }
    if (loc1 >= 1 && loc2 <= 6 && loc2 - loc1 == 1) return static_cast<char>('a' + loc1 - 1);
    return '?';
}

static char sideLetterFromLocants(const QString &loc1, const QString &loc2, int ringSize = 6) {
    QString num1, num2;
    for (QChar c : loc1) { if (c.isDigit()) num1 += c; else break; }
    for (QChar c : loc2) { if (c.isDigit()) num2 += c; else break; }
    if (num1.isEmpty() || num2.isEmpty()) return '?';
    bool ok1 = false, ok2 = false;
    int n1 = num1.toInt(&ok1), n2 = num2.toInt(&ok2);
    if (!ok1 || !ok2) return '?';
    return sideLetterForPair(n1, n2, ringSize);
}

static IntVecVec buildBranchingRingNumberingCands(const Graph &g, const BranchingFusionState &st, int rIdx, bool includeGeneralHeterocycle = true) {
    IntVecVec cands;
    RingType rt = st.typesN_d[rIdx];
    const auto &rHet = st.rHeteroN_d[rIdx];
    const auto &rCyc = st.cyclesN_d[rIdx];
    int rSize = static_cast<int>(rCyc.size());
    if (rHet.size() == 1) {
        int hIdx = -1;
        for (int i = 0; i < rSize; ++i) {
            if (rCyc[i] == rHet[0]) { hIdx = i; break; }
        }
        if (hIdx != -1) {
            std::vector<int> fwd(rSize), bwd(rSize);
            for (int i = 0; i < rSize; ++i) {
                fwd[i] = rCyc[(hIdx + i) % rSize];
                bwd[i] = rCyc[(hIdx - i + rSize) % rSize];
            }
            cands.push_back(fwd);
            cands.push_back(bwd);
        }
    } else if (rHet.size() == 2 && (rt == RingType::PYRAZINE || rt == RingType::PYRIMIDINE || rt == RingType::PYRIDAZINE)) {
        int n1 = rHet[0], n2 = rHet[1];
        int idx1 = -1, idx2 = -1;
        for (int i = 0; i < rSize; ++i) {
            if (rCyc[i] == n1) idx1 = i;
            if (rCyc[i] == n2) idx2 = i;
        }
        if (idx1 != -1 && idx2 != -1) {
            int reqIdx = (rt == RingType::PYRIDAZINE) ? 1 : ((rt == RingType::PYRIMIDINE) ? 2 : 3);
            for (int startIdx : {idx1, idx2}) {
                int other = (startIdx == idx1) ? n2 : n1;
                std::vector<int> fwd(rSize), bwd(rSize);
                for (int i = 0; i < rSize; ++i) {
                    fwd[i] = rCyc[(startIdx + i) % rSize];
                    bwd[i] = rCyc[(startIdx - i + rSize) % rSize];
                }
                if (fwd[reqIdx] == other) cands.push_back(fwd);
                if (bwd[reqIdx] == other) cands.push_back(bwd);
            }
        }
    } else if (includeGeneralHeterocycle && !rHet.empty()) {
        int minRank = 99;
        for (int n : rHet) minRank = std::min(minRank, hwSeniorityRank(g.nodes[n].atomicNumber));
        std::vector<int> bestSet;
        for (int startIdx = 0; startIdx < rSize; ++startIdx) {
            if (hwSeniorityRank(g.nodes[rCyc[startIdx]].atomicNumber) != minRank) continue;
            for (int dir = 0; dir < 2; ++dir) {
                std::vector<int> cand(rSize), locs;
                for (int i = 0; i < rSize; ++i) {
                    int pos = (dir == 0) ? (startIdx + i) % rSize : (startIdx - i + rSize) % rSize;
                    cand[i] = rCyc[pos];
                    if (g.nodes[cand[i]].atomicNumber != 6) locs.push_back(i + 1);
                }
                if (bestSet.empty() || locs < bestSet) { bestSet = locs; cands = {cand}; }
                else if (locs == bestSet) cands.push_back(cand);
            }
        }
    } else if (rHet.empty() && rt == RingType::BENZENE) {
        for (int startIdx = 0; startIdx < rSize; ++startIdx) {
            std::vector<int> fwd(rSize), bwd(rSize);
            for (int i = 0; i < rSize; ++i) {
                fwd[i] = rCyc[(startIdx + i) % rSize];
                bwd[i] = rCyc[(startIdx - i + rSize) % rSize];
            }
            cands.push_back(std::move(fwd));
            cands.push_back(std::move(bwd));
        }
    } else {
        cands.push_back(rCyc);
        std::vector<int> rev = rCyc;
        std::reverse(rev.begin(), rev.end());
        cands.push_back(rev);
    }
    return cands;
}

bool buildBranchingAttachedDescriptors(const FusionChainQuery &q, BranchingFusionState &st, std::vector<RingSystemNameResult> &earlyOut) {
    const Graph &g = q.g;
    auto isPlainSymmetricHydrocarbon = [](RingType t) -> bool { return t == RingType::BENZENE; };
    auto getSharedAtomsBetween = [&](int rA, int rB) -> std::vector<int> {
        std::vector<int> sharedAtoms;
        for (int a : st.detectedInputGraph.ringAtoms[rA]) {
            if (st.detectedInputGraph.ringAtoms[rB].count(a)) sharedAtoms.push_back(a);
        }
        return sharedAtoms;
    };

    if (st.hasSaturatedNonSixBranch) {
        struct BranchCompScore {
            std::vector<char> parentLettersSet;
            std::vector<char> parentLettersCit;
            std::vector<int> lvl1LocsSet;
            std::vector<int> lvl2HostLocsSet;
            std::vector<int> lvl1LocsCit;
            std::vector<std::vector<AttachedComponent>> comps;
            bool operator<(const BranchCompScore &o) const {
                if (parentLettersSet != o.parentLettersSet) return parentLettersSet < o.parentLettersSet;
                if (parentLettersCit != o.parentLettersCit) return parentLettersCit < o.parentLettersCit;
                if (lvl1LocsSet != o.lvl1LocsSet) return lvl1LocsSet < o.lvl1LocsSet;
                if (lvl2HostLocsSet != o.lvl2HostLocsSet) return lvl2HostLocsSet < o.lvl2HostLocsSet;
                return lvl1LocsCit < o.lvl1LocsCit;
            }
        };

        bool haveBestScore = false;
        BranchCompScore bestBranchScore;
        for (const auto &pCyc : buildBranchingRingNumberingCands(g, st, st.parentRing)) {
            int pSize = static_cast<int>(pCyc.size());
            BranchCompScore curScore;
            curScore.comps.resize(st.maxLevel + 1);
            bool okCand = true;

            for (int r1 : st.levels[1]) {
                std::vector<int> fa = getSharedAtomsBetween(r1, st.parentRing);
                if (fa.size() != 2) { okCand = false; break; }
                int idx0 = -1, idx1 = -1;
                for (int i = 0; i < pSize; ++i) {
                    if (pCyc[i] == fa[0]) idx0 = i;
                    if (pCyc[i] == fa[1]) idx1 = i;
                }
                if (idx0 == -1 || idx1 == -1) { okCand = false; break; }
                int pStartAtom = -1, pEndAtom = -1;
                char sideLetter = '?';
                if ((idx0 + 1) % pSize == idx1) {
                    pStartAtom = fa[0]; pEndAtom = fa[1]; sideLetter = static_cast<char>('a' + idx0);
                } else if ((idx1 + 1) % pSize == idx0) {
                    pStartAtom = fa[1]; pEndAtom = fa[0]; sideLetter = static_cast<char>('a' + idx1);
                } else {
                    okCand = false; break;
                }

                RingType rt1 = st.typesN_d[r1];
                QString pfx1, sk1;
                if (rt1 == RingType::GENERAL_HETEROCYCLE) {
                    QString bareName = buildCanonicalGeneralHeterocycleName(g, st.cyclesN_d[r1], st.rHeteroN_d[r1]);
                    pfx1 = toFusionPrefixBracketed(bareName);
                    sk1 = alphabetizationKey(toFusionPrefix(bareName));
                } else {
                    pfx1 = getFusionPrefixShared(rt1);
                    sk1 = alphabetizationKey(pfx1);
                }
                if (pfx1.isEmpty()) { okCand = false; break; }
                bool omittable1 = isPlainSymmetricHydrocarbon(rt1);

                bool haveBestR1 = false;
                std::tuple<std::vector<int>, std::vector<int>, IntPair> bestR1Key;
                int bestUL1 = -1, bestUL2 = -1;
                std::vector<int> bestR1Cyc;
                for (const auto &r1Cyc : buildBranchingRingNumberingCands(g, st, r1)) {
                    int uL1 = -1, uL2 = -1;
                    for (int i = 0; i < static_cast<int>(r1Cyc.size()); ++i) {
                        if (r1Cyc[i] == pStartAtom) uL1 = i + 1;
                        if (r1Cyc[i] == pEndAtom) uL2 = i + 1;
                    }
                    if (uL1 == -1 || uL2 == -1) continue;
                    std::vector<int> lvl1Pair = {std::min(uL1, uL2), std::max(uL1, uL2)};
                    std::vector<int> lvl2HostLocs;
                    bool r2Ok = true;
                    for (int r2 : st.children[r1]) {
                        std::vector<int> fa2 = getSharedAtomsBetween(r2, r1);
                        if (fa2.size() != 2) { r2Ok = false; break; }
                        int h0 = -1, h1 = -1;
                        for (int i = 0; i < static_cast<int>(r1Cyc.size()); ++i) {
                            if (r1Cyc[i] == fa2[0]) h0 = i + 1;
                            if (r1Cyc[i] == fa2[1]) h1 = i + 1;
                        }
                        if (h0 == -1 || h1 == -1) { r2Ok = false; break; }
                        lvl2HostLocs.push_back(h0);
                        lvl2HostLocs.push_back(h1);
                    }
                    if (!r2Ok) continue;
                    std::sort(lvl2HostLocs.begin(), lvl2HostLocs.end());
                    auto key = omittable1
                        ? std::make_tuple(std::vector<int>{}, lvl2HostLocs, std::make_pair(0, 0))
                        : std::make_tuple(lvl1Pair, lvl2HostLocs, std::make_pair(uL1, uL2));
                    if (!haveBestR1 || key < bestR1Key) {
                        haveBestR1 = true;
                        bestR1Key = key;
                        bestUL1 = uL1;
                        bestUL2 = uL2;
                        bestR1Cyc = r1Cyc;
                    }
                }
                if (!haveBestR1) { okCand = false; break; }

                QString loc1Str = omittable1
                    ? QString("[%1]").arg(sideLetter)
                    : QString("[%1,%2-%3]").arg(bestUL1).arg(bestUL2).arg(sideLetter);
                curScore.parentLettersCit.push_back(sideLetter);
                if (!omittable1) {
                    curScore.lvl1LocsSet.push_back(bestUL1);
                    curScore.lvl1LocsSet.push_back(bestUL2);
                    curScore.lvl1LocsCit.push_back(bestUL1);
                    curScore.lvl1LocsCit.push_back(bestUL2);
                }
                curScore.comps[1].push_back({pfx1, sk1, loc1Str, omittable1, rt1});

                for (int r2 : st.children[r1]) {
                    std::vector<int> fa2 = getSharedAtomsBetween(r2, r1);
                    RingType rt2 = st.typesN_d[r2];
                    bool isSupportedLevel2 = (rt2 == RingType::BENZENE || rt2 == RingType::PYRIDINE ||
                                              rt2 == RingType::PYRAZINE || rt2 == RingType::PYRIMIDINE ||
                                              rt2 == RingType::PYRIDAZINE || rt2 == RingType::PYRAN ||
                                              rt2 == RingType::THIOPYRAN || rt2 == RingType::GENERAL_HETEROCYCLE);
                    if (!isSupportedLevel2 || !isPlainSymmetricHydrocarbon(rt2)) {
                        earlyOut = {RingSystemNameResult{false, "Fusion of a non-hydrocarbon component to another attached component (level 2) is not yet supported.", "", {}}};
                        return false;
                    }
                    int h0 = -1, h1 = -1;
                    for (int i = 0; i < static_cast<int>(bestR1Cyc.size()); ++i) {
                        if (bestR1Cyc[i] == fa2[0]) h0 = i + 1;
                        if (bestR1Cyc[i] == fa2[1]) h1 = i + 1;
                    }
                    if (h0 == -1 || h1 == -1) { okCand = false; break; }
                    if (h1 < h0) std::swap(h0, h1);
                    curScore.lvl2HostLocsSet.push_back(h0);
                    curScore.lvl2HostLocsSet.push_back(h1);
                    QString pfx2 = getFusionPrefixShared(rt2);
                    curScore.comps[2].push_back({pfx2, alphabetizationKey(pfx2), QString("[%1,%2]").arg(h0).arg(h1), true, rt2});
                }
                if (!okCand) break;
            }
            if (!okCand) continue;
            curScore.parentLettersSet = curScore.parentLettersCit;
            std::sort(curScore.parentLettersSet.begin(), curScore.parentLettersSet.end());
            std::sort(curScore.lvl1LocsSet.begin(), curScore.lvl1LocsSet.end());
            std::sort(curScore.lvl2HostLocsSet.begin(), curScore.lvl2HostLocsSet.end());
            if (!haveBestScore || curScore < bestBranchScore) {
                haveBestScore = true;
                bestBranchScore = curScore;
            }
        }
        if (haveBestScore) {
            st.levelComponents = std::move(bestBranchScore.comps);
            return true;
        }
        earlyOut = {RingSystemNameResult{false, "Failed to compute fusion descriptors for non-6-membered branching system.", "", {}}};
        return false;
    }

    auto letterForAtoms = [](const std::vector<int> &cyc, int a0, int a1) -> char {
        const int rSz = static_cast<int>(cyc.size());
        int pos0 = -1, pos1 = -1;
        for (int i = 0; i < rSz; ++i) {
            if (cyc[i] == a0) pos0 = i;
            if (cyc[i] == a1) pos1 = i;
        }
        if (pos0 == -1 || pos1 == -1) return '?';
        const int p0 = std::min(pos0, pos1), p1 = std::max(pos0, pos1);
        if (p1 - p0 == 1) return sideLetterForPair(p0 + 1, p1 + 1, rSz);
        if (p1 - p0 == rSz - 1) return sideLetterForPair(1, rSz, rSz);
        return '?';
    };

    std::map<int, char> bestLevel1Letters;
    if (st.maxLevel >= 1 && !st.levels[1].empty()) {
        struct Level1Entry {
            int ringIdx;
            QString prefixSortKey;
            int a0;
            int a1;
        };
        std::vector<Level1Entry> l1Entries;
        for (int rIdx : st.levels[1]) {
            std::vector<int> fAtoms;
            for (const auto &f : st.detectedInputGraph.fusions) {
                if ((f.ring1 == rIdx && f.ring2 == st.parentRing) ||
                    (f.ring1 == st.parentRing && f.ring2 == rIdx)) {
                    for (int a : st.detectedInputGraph.ringAtoms[rIdx]) {
                        if (st.detectedInputGraph.ringAtoms[st.parentRing].count(a)) fAtoms.push_back(a);
                    }
                    break;
                }
            }
            if (fAtoms.size() != 2) continue;
            RingType rtk = st.typesN_d[rIdx];
            QString psk = (rtk == RingType::GENERAL_HETEROCYCLE)
                ? alphabetizationKey(toFusionPrefix(buildCanonicalGeneralHeterocycleName(g, st.cyclesN_d[rIdx], st.rHeteroN_d[rIdx])))
                : alphabetizationKey(getFusionPrefixShared(rtk));
            l1Entries.push_back({rIdx, psk, fAtoms[0], fAtoms[1]});
        }
        std::sort(l1Entries.begin(), l1Entries.end(), [](const Level1Entry &a, const Level1Entry &b) {
            return a.prefixSortKey < b.prefixSortKey;
        });
        IntVecVec sharedParentCands = buildBranchingRingNumberingCands(g, st, st.parentRing, true);
        std::vector<char> bestSorted, bestCit;
        bool haveShared = false;
        for (const auto &cand : sharedParentCands) {
            std::map<int, char> curMap;
            std::set<char> used;
            bool ok = true;
            std::vector<char> sortedL, citL;
            for (const auto &e : l1Entries) {
                char lt = letterForAtoms(cand, e.a0, e.a1);
                if (lt == '?' || !used.insert(lt).second) { ok = false; break; }
                curMap[e.ringIdx] = lt;
                sortedL.push_back(lt);
                citL.push_back(lt);
            }
            if (!ok || curMap.empty()) continue;
            std::sort(sortedL.begin(), sortedL.end());
            for (size_t i = 0; i < l1Entries.size(); ) {
                size_t j = i + 1;
                while (j < l1Entries.size() && l1Entries[j].prefixSortKey == l1Entries[i].prefixSortKey) ++j;
                std::sort(citL.begin() + static_cast<ptrdiff_t>(i), citL.begin() + static_cast<ptrdiff_t>(j));
                i = j;
            }
            if (!haveShared || std::tie(sortedL, citL) < std::tie(bestSorted, bestCit)) {
                haveShared = true;
                bestSorted = std::move(sortedL);
                bestCit = std::move(citL);
                bestLevel1Letters = std::move(curMap);
            }
        }
    }

    for (int level = st.maxLevel; level >= 1; --level) {
        for (int ringIdx : st.levels[level]) {
            int treeParent = -1;
            for (int potentialParent : st.fusionAdj[ringIdx]) {
                if (st.ringLevel[potentialParent] == level - 1) { treeParent = potentialParent; break; }
            }
            if (treeParent == -1) continue;

            std::vector<int> fusionAtoms;
            for (const auto &f : st.detectedInputGraph.fusions) {
                if ((f.ring1 == ringIdx && f.ring2 == treeParent) ||
                    (f.ring1 == treeParent && f.ring2 == ringIdx)) {
                    for (int a : st.detectedInputGraph.ringAtoms[ringIdx]) {
                        if (st.detectedInputGraph.ringAtoms[treeParent].count(a)) fusionAtoms.push_back(a);
                    }
                    break;
                }
            }
            if (fusionAtoms.size() != 2) continue;

            QString loc1 = st.periphNum.count(fusionAtoms[0]) ? st.periphNum.at(fusionAtoms[0]) : QString();
            QString loc2 = st.periphNum.count(fusionAtoms[1]) ? st.periphNum.at(fusionAtoms[1]) : QString();
            bool fusedToTrueParent = (treeParent == st.parentRing);

            char sideLetter = '?';
            if (fusedToTrueParent) {
                auto blIt = bestLevel1Letters.find(ringIdx);
                if (blIt != bestLevel1Letters.end()) {
                    sideLetter = blIt->second;
                } else {
                    IntVecVec parentCands = buildBranchingRingNumberingCands(g, st, treeParent, false);
                    for (const auto &cand : parentCands) {
                        char letter = letterForAtoms(cand, fusionAtoms[0], fusionAtoms[1]);
                        if (letter != '?' && (sideLetter == '?' || letter < sideLetter)) sideLetter = letter;
                    }
                    if (sideLetter == '?') sideLetter = sideLetterFromLocants(loc1, loc2, static_cast<int>(st.cyclesN_d[treeParent].size()));
                }
            }

            RingType rt = st.typesN_d[ringIdx];
            QString prefix, prefixSortKey;
            if (rt == RingType::GENERAL_HETEROCYCLE) {
                QString bareName = buildCanonicalGeneralHeterocycleName(g, st.cyclesN_d[ringIdx], st.rHeteroN_d[ringIdx]);
                prefix = toFusionPrefixBracketed(bareName);
                prefixSortKey = alphabetizationKey(toFusionPrefix(bareName));
            } else {
                prefix = getFusionPrefixShared(rt);
                prefixSortKey = alphabetizationKey(prefix);
            }
            if (prefix.isEmpty()) {
                earlyOut = {RingSystemNameResult{false, QString("Ring type not supported for attached component at level %1.").arg(level).toStdString().c_str(), "", {}}};
                return false;
            }

            bool locantOmittable = isPlainSymmetricHydrocarbon(rt);
            QString locantStr;
            if (fusedToTrueParent) {
                locantStr = QString("[%1]").arg(sideLetter);
            } else {
                bool isSupportedLevel2 = (rt == RingType::BENZENE || rt == RingType::PYRIDINE ||
                                          rt == RingType::PYRAZINE || rt == RingType::PYRIMIDINE ||
                                          rt == RingType::PYRIDAZINE || rt == RingType::PYRAN ||
                                          rt == RingType::THIOPYRAN || rt == RingType::GENERAL_HETEROCYCLE);
                if (!isSupportedLevel2) {
                    earlyOut = {RingSystemNameResult{false, QString("Fusion of a non-hydrocarbon component to another attached component (level %1) is not yet supported.").arg(level).toStdString().c_str(), "", {}}};
                    return false;
                }
                auto locantKey = [](const QString &s) -> std::pair<int, QString> {
                    int i = 0;
                    QString num;
                    for (; i < s.size() && s[i].isDigit(); ++i) num += s[i];
                    return {num.isEmpty() ? -1 : num.toInt(), s.mid(i)};
                };
                QString a = loc1, b = loc2;
                if (locantKey(b) < locantKey(a)) std::swap(a, b);
                locantStr = QString("[%1,%2]").arg(a, b);
            }
            st.levelComponents[level].push_back({prefix, prefixSortKey, locantStr, locantOmittable, rt});
        }
    }
    return true;
}

} // namespace iupac_fusion
