#include "IupacFusionInternal.h"
#include "FusionConstruction.h"
#include "NameAssembly.h"
#include <QStringList>
#include <algorithm>
#include <functional>
#include <map>
#include <tuple>
#include <utility>
#include <vector>

namespace iupac_fusion {

namespace {

struct Block {
    QString text;
    QString sortKey;
    std::vector<char> letters;
    std::vector<int> firstOrder;
    std::map<int, std::vector<int>> lowerLocs;
    std::map<int, std::vector<int>> higherLocs;
    bool isFirstOrderSingle = false;
    RingType cType = RingType::BENZENE;
    QString cPrefix;
    QString cLocants;
    int parentFaceL1 = -1;
    int parentFaceL2 = -1;
    char ownLetter = 0;

    bool operator<(const Block &o) const {
        if (sortKey != o.sortKey) return sortKey < o.sortKey;
        if (letters != o.letters) return letters < o.letters;
        return text < o.text;
    }
};

struct NameScore {
    std::vector<char> parentLettersSet;
    std::vector<char> parentLettersCitation;
    std::vector<int> firstOrderLocantsSet;
    std::vector<int> firstOrderLocantsCitation;
    std::map<int, std::vector<int>> lowerLocsSet;
    std::map<int, std::vector<int>> lowerLocsCitation;
    std::map<int, std::vector<int>> higherLocsSet;
    std::map<int, std::vector<int>> higherLocsCitation;
    QString finalName;

    bool operator<(const NameScore &o) const {
        if (parentLettersSet != o.parentLettersSet) return parentLettersSet < o.parentLettersSet;
        if (parentLettersCitation != o.parentLettersCitation) return parentLettersCitation < o.parentLettersCitation;
        if (firstOrderLocantsSet != o.firstOrderLocantsSet) return firstOrderLocantsSet < o.firstOrderLocantsSet;
        if (firstOrderLocantsCitation != o.firstOrderLocantsCitation) return firstOrderLocantsCitation < o.firstOrderLocantsCitation;
        for (auto it = lowerLocsSet.begin(); it != lowerLocsSet.end(); ++it) {
            int d = it->first;
            auto itO = o.lowerLocsSet.find(d);
            if (itO == o.lowerLocsSet.end()) return true;
            if (it->second != itO->second) return it->second < itO->second;
            const auto &c1 = lowerLocsCitation.at(d);
            const auto &c2 = o.lowerLocsCitation.at(d);
            if (c1 != c2) return c1 < c2;
            const auto &h1 = higherLocsSet.at(d);
            const auto &h2 = o.higherLocsSet.at(d);
            if (h1 != h2) return h1 < h2;
            const auto &hc1 = higherLocsCitation.at(d);
            const auto &hc2 = o.higherLocsCitation.at(d);
            if (hc1 != hc2) return hc1 < hc2;
        }
        return false;
    }
};

} // namespace

bool runLinearFusionBlockSearch(const FusionChainQuery &q, LinearFusionState &st) {
    const Graph &g = q.g;
    const int N = st.N;

    auto formatLocants = [](IntPair locs, int level) -> QString {
        QString primes;
        for (int i = 1; i < level; ++i) primes += "'";
        return QString("%1%2,%3%4").arg(locs.first).arg(primes).arg(locs.second).arg(primes);
    };

    auto getFaceLocants = [](const std::vector<int> &num, int nA, int nB) -> std::tuple<int, int, int, int> {
        int S = static_cast<int>(num.size());
        int idxA = -1, idxB = -1;
        for (int i = 0; i < S; ++i) {
            if (num[i] == nA) idxA = i;
            if (num[i] == nB) idxB = i;
        }
        if ((idxA + 1) % S == idxB) return {idxA + 1, idxB + 1, nA, nB};
        if ((idxB + 1) % S == idxA) return {idxB + 1, idxA + 1, nB, nA};
        return {-1, -1, -1, -1};
    };

    std::vector<LocantMap> candidateContexts =
        (N >= 4 && !st.tiedPeriphMaps.empty()) ? st.tiedPeriphMaps
                                               : std::vector<LocantMap>{st.periphMapN4Precomp};

    NameScore bestScore;
    st.scoreInit = false;
    st.winningPeriphMap = st.periphMapN4Precomp;

    for (const auto &periphMapCtx : candidateContexts) {
        IntVec3D allCandsCtx(N);
        bool hasValidCandsCtx = true;
        for (int i = 0; i < N; ++i) {
            LinearCandArgs ca{st.typesN[i], st.rHeteroN[i], static_cast<int>(st.nodesN[i].size()),
                              st.cyclesN[i], periphMapCtx, N, st.periphMapN4PrecompValid};
            allCandsCtx[i] = buildLinearRingCandidates(g, ca);
            if (allCandsCtx[i].empty()) hasValidCandsCtx = false;
        }
        if (!hasValidCandsCtx) continue;

        for (int root : st.bestRoots) {
            std::vector<int> depths(N, -1), qVec = {root};
            depths[root] = 0;
            for (size_t head = 0; head < qVec.size(); ++head) {
                int u = qVec[head];
                for (int v = 0; v < N; ++v) {
                    if (st.shared[u][v] == 2 && depths[v] == -1) {
                        depths[v] = depths[u] + 1;
                        qVec.push_back(v);
                    }
                }
            }

            std::vector<int> assign(N, 0);
            bool done = false;
            while (!done) {
                IntVecVec currentNum(N);
                for (int i = 0; i < N; ++i) currentNum[i] = allCandsCtx[i][assign[i]];

                std::function<std::pair<bool, Block>(int, int)> buildBlock = [&](int u, int p) -> std::pair<bool, Block> {
                    std::vector<Block> cBlocks;
                    for (int v = 0; v < N; ++v) {
                        if (st.shared[u][v] == 2 && v != p) {
                            auto res = buildBlock(v, u);
                            if (!res.first) return {false, Block()};
                            cBlocks.push_back(res.second);
                        }
                    }
                    std::sort(cBlocks.begin(), cBlocks.end());

                    Block b;
                    b.cType = st.typesN[u];
                    QString myPrefix;
                    if (st.typesN[u] == RingType::GENERAL_HETEROCYCLE) {
                        QString bareName = buildGeneralHeterocycleName(g, currentNum[u], static_cast<int>(st.nodesN[u].size()));
                        if (u == root) {
                            myPrefix = bareName;
                            b.sortKey = alphabetizationKey(myPrefix);
                        } else {
                            b.sortKey = alphabetizationKey(toFusionPrefix(bareName));
                            myPrefix = toFusionPrefixBracketed(bareName);
                        }
                    } else if (u == root) {
                        myPrefix = getBaseNameShared(st.typesN[u]);
                        b.sortKey = alphabetizationKey(myPrefix);
                    } else {
                        myPrefix = getFusionPrefixShared(st.typesN[u]);
                        b.sortKey = alphabetizationKey(myPrefix);
                    }

                    if (u == root) {
                        auto bracketLeadingLocs = [&](QString &pfx) {
                            if (st.typesN[root] != RingType::GENERAL_HETEROCYCLE || cBlocks.size() != 2) return;
                            int dashPos = pfx.indexOf('-');
                            if (dashPos > 0) {
                                bool allLocChars = true;
                                for (int ci = 0; ci < dashPos; ++ci) {
                                    QChar ch = pfx[ci];
                                    if (!ch.isDigit() && ch != ',') { allLocChars = false; break; }
                                }
                                if (allLocChars) pfx = "[" + pfx.left(dashPos) + "]" + pfx.mid(dashPos + 1);
                            }
                        };
                        if (cBlocks.size() == 2 &&
                            cBlocks[0].isFirstOrderSingle && cBlocks[1].isFirstOrderSingle &&
                            cBlocks[0].cType != RingType::GENERAL_HETEROCYCLE &&
                            cBlocks[0].cType == cBlocks[1].cType &&
                            cBlocks[0].cPrefix == cBlocks[1].cPrefix) {
                            if (cBlocks[0].cType == st.typesN[root]) {
                                QString locStr1 = QString("%1,%2-%3").arg(cBlocks[0].parentFaceL1).arg(cBlocks[0].parentFaceL2).arg(cBlocks[0].ownLetter);
                                QString locStr2 = QString("%1,%2-%3").arg(cBlocks[1].parentFaceL1).arg(cBlocks[1].parentFaceL2).arg(cBlocks[1].ownLetter);
                                b.text = getFusionPrefixShared(st.typesN[root]) + "[" + locStr1 + ":" + locStr2 + "]" + "di" + getBaseNameShared(cBlocks[0].cType);
                                b.letters.push_back(cBlocks[0].ownLetter);
                                b.letters.push_back(cBlocks[1].ownLetter);
                                b.firstOrder.push_back(cBlocks[0].parentFaceL1);
                                b.firstOrder.push_back(cBlocks[0].parentFaceL2);
                                b.firstOrder.push_back(cBlocks[1].parentFaceL1);
                                b.firstOrder.push_back(cBlocks[1].parentFaceL2);
                                return {true, b};
                            }
                            if (cBlocks[0].cType == RingType::BENZENE && !cBlocks[0].letters.empty() && !cBlocks[1].letters.empty()) {
                                char l0 = cBlocks[0].letters[0], l1 = cBlocks[1].letters[0];
                                if (l1 < l0) std::swap(l0, l1);
                                b.text = QString("dibenzo[%1,%2]").arg(l0).arg(l1);
                                if (st.typesN[root] == RingType::CYCLOHEPTATRIENE) myPrefix = "[7]annulene";
                            } else {
                                QString c2Locs = cBlocks[1].cLocants;
                                if (st.typesN[root] == RingType::GENERAL_HETEROCYCLE) {
                                    int dashIdx = c2Locs.indexOf('-');
                                    if (dashIdx > 0) {
                                        QStringList parts = c2Locs.left(dashIdx).split(',');
                                        for (QString &pt : parts) pt += "'";
                                        c2Locs = parts.join(",") + c2Locs.mid(dashIdx);
                                    }
                                }
                                b.text = "di" + cBlocks[0].cPrefix + "[" + cBlocks[0].cLocants + ":" + c2Locs + "]";
                            }
                            b.letters.insert(b.letters.end(), cBlocks[0].letters.begin(), cBlocks[0].letters.end());
                            b.letters.insert(b.letters.end(), cBlocks[1].letters.begin(), cBlocks[1].letters.end());
                            b.firstOrder.insert(b.firstOrder.end(), cBlocks[0].firstOrder.begin(), cBlocks[0].firstOrder.end());
                            b.firstOrder.insert(b.firstOrder.end(), cBlocks[1].firstOrder.begin(), cBlocks[1].firstOrder.end());
                        } else {
                            for (const auto &cb : cBlocks) {
                                b.text += cb.text;
                                b.letters.insert(b.letters.end(), cb.letters.begin(), cb.letters.end());
                                b.firstOrder.insert(b.firstOrder.end(), cb.firstOrder.begin(), cb.firstOrder.end());
                                for (const auto &kv : cb.lowerLocs) b.lowerLocs[kv.first].insert(b.lowerLocs[kv.first].end(), kv.second.begin(), kv.second.end());
                                for (const auto &kv : cb.higherLocs) b.higherLocs[kv.first].insert(b.higherLocs[kv.first].end(), kv.second.begin(), kv.second.end());
                            }
                        }
                        bracketLeadingLocs(myPrefix);
                        b.text += myPrefix;
                        return {true, b};
                    }

                    for (const auto &cb : cBlocks) {
                        b.text += cb.text;
                        b.letters.insert(b.letters.end(), cb.letters.begin(), cb.letters.end());
                        b.firstOrder.insert(b.firstOrder.end(), cb.firstOrder.begin(), cb.firstOrder.end());
                        for (const auto &kv : cb.lowerLocs) b.lowerLocs[kv.first].insert(b.lowerLocs[kv.first].end(), kv.second.begin(), kv.second.end());
                        for (const auto &kv : cb.higherLocs) b.higherLocs[kv.first].insert(b.higherLocs[kv.first].end(), kv.second.begin(), kv.second.end());
                    }

                    int d = depths[u];
                    int bhA = st.sharedNodesPairs[u][p][0];
                    int bhB = st.sharedNodesPairs[u][p][1];
                    auto tP = getFaceLocants(currentNum[p], bhA, bhB);
                    int pL1 = std::get<0>(tP), pL2 = std::get<1>(tP), ns = std::get<2>(tP), ne = std::get<3>(tP);
                    if (pL1 == -1) return {false, Block()};

                    int S = static_cast<int>(currentNum[p].size());
                    int uL1 = -1, uL2 = -1;
                    for (int i = 0; i < static_cast<int>(currentNum[u].size()); ++i) {
                        if (currentNum[u][i] == ns) uL1 = i + 1;
                        if (currentNum[u][i] == ne) uL2 = i + 1;
                    }
                    if (uL1 == -1 || uL2 == -1) return {false, Block()};

                    if (d == 1) {
                        char faceLetter = (std::min(pL1, pL2) == 1 && std::max(pL1, pL2) == S)
                            ? static_cast<char>('a' + S - 1) : static_cast<char>('a' + std::min(pL1, pL2) - 1);
                        b.letters.push_back(faceLetter);
                        b.firstOrder.push_back(uL1);
                        b.firstOrder.push_back(uL2);

                        bool hasFusionHeteroatomN = false;
                        for (int ii = 0; ii < N && !hasFusionHeteroatomN; ++ii) {
                            for (int jj = ii + 1; jj < N; ++jj) {
                                if (st.shared[ii][jj] == 2) {
                                    for (int bh : st.sharedNodesPairs[ii][jj]) {
                                        if (g.nodes[bh].atomicNumber != 6) { hasFusionHeteroatomN = true; break; }
                                    }
                                }
                            }
                        }
                        bool omitBenzeneLocs = (st.typesN[u] == RingType::BENZENE) &&
                            ((cBlocks.empty() && (st.typesN[root] != RingType::PYRIDINE || hasFusionHeteroatomN)) ||
                             (cBlocks.size() == 1 && cBlocks[0].cType == RingType::FURAN && st.typesN[root] == RingType::PYRAN));
                        QString locsStr = omitBenzeneLocs
                            ? QString(faceLetter)
                            : QString("%1-%2").arg(formatLocants({uL1, uL2}, d)).arg(faceLetter);
                        b.text += myPrefix + "[" + locsStr + "]";
                        if (cBlocks.empty()) {
                            b.isFirstOrderSingle = true;
                            b.cType = st.typesN[u];
                            b.cPrefix = myPrefix;
                            b.cLocants = locsStr;
                            int Su = static_cast<int>(currentNum[u].size());
                            bool isStandard = (uL1 < uL2 && !(uL1 == 1 && uL2 == Su)) || (uL1 == Su && uL2 == 1);
                            b.parentFaceL1 = isStandard ? pL1 : pL2;
                            b.parentFaceL2 = isStandard ? pL2 : pL1;
                            b.ownLetter = (std::min(uL1, uL2) == 1 && std::max(uL1, uL2) == Su)
                                ? static_cast<char>('a' + Su - 1) : static_cast<char>('a' + std::min(uL1, uL2) - 1);
                        }
                    } else {
                        b.lowerLocs[d].push_back(pL1); b.lowerLocs[d].push_back(pL2);
                        b.higherLocs[d].push_back(uL1); b.higherLocs[d].push_back(uL2);
                        if (d >= 3 && st.typesN[u] == RingType::BENZENE && cBlocks.empty()) {
                            b.text += myPrefix + QString("[%1]").arg(formatLocants({pL1, pL2}, d - 1));
                        } else {
                            b.text += myPrefix + QString("[%1:%2]").arg(formatLocants({uL1, uL2}, d)).arg(formatLocants({pL1, pL2}, d - 1));
                        }
                    }
                    return {true, b};
                };

                auto res = buildBlock(root, -1);
                if (res.first) {
                    const Block &b = res.second;
                    NameScore score;
                    score.finalName = b.text;
                    score.parentLettersCitation = b.letters;
                    score.parentLettersSet = b.letters;
                    std::sort(score.parentLettersSet.begin(), score.parentLettersSet.end());
                    score.firstOrderLocantsCitation = b.firstOrder;
                    score.firstOrderLocantsSet = b.firstOrder;
                    std::sort(score.firstOrderLocantsSet.begin(), score.firstOrderLocantsSet.end());
                    for (const auto &kv : b.lowerLocs) {
                        score.lowerLocsCitation[kv.first] = kv.second;
                        score.lowerLocsSet[kv.first] = kv.second;
                        std::sort(score.lowerLocsSet[kv.first].begin(), score.lowerLocsSet[kv.first].end());
                    }
                    for (const auto &kv : b.higherLocs) {
                        score.higherLocsCitation[kv.first] = kv.second;
                        score.higherLocsSet[kv.first] = kv.second;
                        std::sort(score.higherLocsSet[kv.first].begin(), score.higherLocsSet[kv.first].end());
                    }
                    if (!st.scoreInit || score < bestScore) {
                        bestScore = score;
                        st.scoreInit = true;
                        st.winningPeriphMap = periphMapCtx;
                    }
                }

                for (int i = 0; i < N; ++i) {
                    assign[i]++;
                    if (assign[i] < static_cast<int>(allCandsCtx[i].size())) break;
                    assign[i] = 0;
                    if (i == N - 1) done = true;
                }
            }
        }
    }

    if (N >= 4 && st.scoreInit) {
        st.periphMapN4Precomp = st.winningPeriphMap;
    }
    if (st.scoreInit) {
        st.bestFinalName = bestScore.finalName;
    }
    return st.scoreInit;
}

} // namespace iupac_fusion
