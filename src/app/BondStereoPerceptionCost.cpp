#include "BondStereoPerception.h"
#include "BondStereoPerceptionInternal.h"
#include "indigo.h"
#include <algorithm>
#include <functional>
#include <map>
#include <set>
#include <utility>
#include <vector>

namespace bond_stereo_internal {

namespace {

struct Ring6Graph {
    int tableSize = 0;
    std::vector<std::set<int>> rings6;
    std::vector<int> atomZ;
    std::vector<int> heavyDeg;
    std::vector<std::vector<std::pair<int, int>>> adj;
};

static void collectRings6Graph(int mol, const std::set<int> &absIndices, Ring6Graph &out) {
    int sIter = indigoIterateSSSR(mol);
    if (sIter >= 0) {
        int rSub = 0;
        while ((rSub = indigoNext(sIter)) > 0) {
            if (indigoCountAtoms(rSub) == 6) {
                std::set<int> rSet;
                int aIt = indigoIterateAtoms(rSub);
                if (aIt >= 0) {
                    int ra = 0;
                    while ((ra = indigoNext(aIt)) > 0) {
                        rSet.insert(indigoIndex(ra));
                        indigoFree(ra);
                    }
                    indigoFree(aIt);
                }
                if (rSet.size() == 6) out.rings6.push_back(std::move(rSet));
            }
            indigoFree(rSub);
        }
        indigoFree(sIter);
    }
    if (out.rings6.empty()) return;

    int maxAtomId = indigoCountAtoms(mol) - 1;
    for (int idx : absIndices) maxAtomId = std::max(maxAtomId, idx);
    for (const auto &r : out.rings6) {
        for (int ra : r) maxAtomId = std::max(maxAtomId, ra);
    }
    {
        int aIt = indigoIterateAtoms(mol);
        if (aIt >= 0) {
            int a = 0;
            while ((a = indigoNext(aIt)) > 0) {
                maxAtomId = std::max(maxAtomId, indigoIndex(a));
                indigoFree(a);
            }
            indigoFree(aIt);
        }
    }

    out.tableSize = std::max(0, maxAtomId + 1);
    out.atomZ.assign(out.tableSize, 0);
    out.heavyDeg.assign(out.tableSize, 0);
    out.adj.assign(out.tableSize, {});

    int aIt = indigoIterateAtoms(mol);
    if (aIt >= 0) {
        int a = 0;
        while ((a = indigoNext(aIt)) > 0) {
            int ai = indigoIndex(a);
            if (ai >= 0 && ai < out.tableSize) {
                out.atomZ[ai] = indigoAtomicNumber(a);
                int nIt = indigoIterateNeighbors(a);
                if (nIt >= 0) {
                    int nb = 0;
                    while ((nb = indigoNext(nIt)) > 0) {
                        int ni = indigoIndex(nb);
                        if (ni >= 0 && ni < out.tableSize && indigoAtomicNumber(nb) > 1) {
                            int b = indigoBond(nb);
                            int ord = (b >= 0) ? indigoBondOrder(b) : 1;
                            if (b >= 0) indigoFree(b);
                            out.heavyDeg[ai]++;
                            out.adj[ai].push_back({ni, ord});
                        }
                        indigoFree(nb);
                    }
                    indigoFree(nIt);
                }
            }
            indigoFree(a);
        }
        indigoFree(aIt);
    }
}

static bool findOpposite14CyclohexanePartner(
    const Ring6Graph &rg,
    const std::set<int> &absIndices,
    const std::set<int> &r,
    int u,
    std::vector<int> &outRNeisU,
    int &outOpp,
    int &outOppN1,
    int &outOppN2)
{
    outRNeisU.clear();
    if (u < 0 || u >= rg.tableSize) return false;
    for (const auto &e : rg.adj[u]) {
        if (r.count(e.first)) outRNeisU.push_back(e.first);
    }
    if (outRNeisU.size() != 2) return false;
    auto stepCH2 = [&](int prev, int cur) -> int {
        if (cur < 0 || cur >= rg.tableSize || rg.heavyDeg[cur] != 2 || absIndices.count(cur)) return -1;
        for (const auto &e : rg.adj[cur]) {
            if (r.count(e.first) && e.first != prev) return e.first;
        }
        return -1;
    };
    int b1 = stepCH2(u, outRNeisU[0]);
    int b2 = stepCH2(u, outRNeisU[1]);
    if (b1 < 0 || b2 < 0) return false;
    int opp1 = stepCH2(outRNeisU[0], b1);
    int opp2 = stepCH2(outRNeisU[1], b2);
    if (opp1 < 0 || opp1 != opp2 || opp1 == u) return false;
    if (!absIndices.count(opp1)) return false;
    outOpp = opp1;
    outOppN1 = b1;
    outOppN2 = b2;
    return true;
}

static bool isAllSingleCarbonRing6(const Ring6Graph &rg, const std::set<int> &r) {
    for (int ra : r) {
        if (ra < 0 || ra >= rg.tableSize || rg.atomZ[ra] != 6) return false;
        for (const auto &e : rg.adj[ra]) {
            if (r.count(e.first) && e.second != 1) return false;
        }
    }
    return true;
}

} // namespace

void resolveSymmetric14CyclohexaneAtomCIP(
    int mol,
    const std::set<int> &absIndices,
    std::map<int, QChar> &result,
    bool postIndigoNormalize,
    const std::vector<int> &indigoFilled)
{
    Ring6Graph rg;
    collectRings6Graph(mol, absIndices, rg);
    if (rg.rings6.empty()) return;

    if (postIndigoNormalize) {
        for (int idx : indigoFilled) {
            if (idx < 0 || idx >= rg.tableSize || !result.count(idx)) continue;
            bool isSym14 = false;
            for (const auto &r : rg.rings6) {
                if (!r.count(idx) || !isAllSingleCarbonRing6(rg, r)) continue;
                std::vector<int> rNeisU;
                int opp = -1, b1 = -1, b2 = -1;
                if (findOpposite14CyclohexanePartner(rg, absIndices, r, idx, rNeisU, opp, b1, b2)) {
                    isSym14 = true;
                    break;
                }
            }
            if (isSym14) {
                result[idx] = (result[idx] == QLatin1Char('R')) ? QLatin1Char('r') : QLatin1Char('s');
            }
        }
        return;
    }

    // Deterministic geometric cis/trans -> r/s assignment for tertiary symmetric
    // 1,4-disubstituted cyclohexanes (IUPAC P-93.5.1.1.2): trans = (1r,4r), cis = (1s,4s).
    auto computePyrParity = [&](int atomIdx, int extAtom, int rNei1, int rNei2, int &outParity) -> bool {
        int aH = indigoGetAtom(mol, atomIdx);
        if (aH < 0) return false;
        const int *rawPyr = indigoStereocenterPyramid(aH);
        int pyr[4] = {-1, -1, -1, -1};
        if (rawPyr) {
            for (int k = 0; k < 4; ++k) pyr[k] = rawPyr[k];
        }
        indigoFree(aH);
        if (!rawPyr) return false;
        int targets[3] = {extAtom, rNei1, rNei2};
        int pos[4] = {-1, -1, -1, -1};
        for (int t = 0; t < 3; ++t) {
            for (int k = 0; k < 4; ++k) {
                if (pyr[k] == targets[t]) { pos[t] = k; break; }
            }
            if (pos[t] < 0) return false;
        }
        if (pos[0] == pos[1] || pos[0] == pos[2] || pos[1] == pos[2]) return false;
        pos[3] = 6 - pos[0] - pos[1] - pos[2];
        int inv = 0;
        for (int i = 0; i < 4; ++i) {
            for (int j = i + 1; j < 4; ++j) {
                if (pos[i] > pos[j]) inv++;
            }
        }
        outParity = inv % 2;
        return true;
    };

    for (const auto &r : rg.rings6) {
        if (!isAllSingleCarbonRing6(rg, r)) continue;
        for (int u : absIndices) {
            if (!r.count(u) || result.count(u) || u < 0 || u >= rg.tableSize || rg.heavyDeg[u] != 3) continue;
            std::vector<int> rNeisU;
            int v = -1, b1 = -1, b2 = -1;
            if (!findOpposite14CyclohexanePartner(rg, absIndices, r, u, rNeisU, v, b1, b2)) continue;
            if (result.count(v) || v < 0 || v >= rg.tableSize || rg.heavyDeg[v] != 3) continue;

            int extU = -1, extV = -1;
            for (const auto &e : rg.adj[u]) {
                if (!r.count(e.first)) { extU = e.first; break; }
            }
            for (const auto &e : rg.adj[v]) {
                if (!r.count(e.first)) { extV = e.first; break; }
            }
            if (extU < 0 || extV < 0) continue;

            int parU = 0, parV = 0;
            if (computePyrParity(u, extU, rNeisU[0], rNeisU[1], parU) &&
                computePyrParity(v, extV, b1, b2, parV)) {
                QChar desc = (parU == parV) ? QLatin1Char('r') : QLatin1Char('s');
                result[u] = desc;
                result[v] = desc;
            }
        }
    }
}

} // namespace bond_stereo_internal

long cipRankingCost(int mol, long cap) {
    if (indigoCountAtoms(mol) <= 0) return 0;
    struct Edge { int to; int order; };
    std::map<int, int> slotOf; // Indigo indices can have gaps
    std::vector<std::vector<int>> key;
    int iter = indigoIterateAtoms(mol);
    for (int a = iter >= 0 ? indigoNext(iter) : 0; a > 0; a = indigoNext(iter)) {
        int h = 0;
        indigoCountHydrogens(a, &h);
        slotOf[indigoIndex(a)] = static_cast<int>(key.size());
        key.push_back({indigoAtomicNumber(a), indigoIsotope(a), h});
        indigoFree(a);
    }
    if (iter >= 0) indigoFree(iter);
    const int n = static_cast<int>(key.size());

    std::vector<std::vector<Edge>> graph(n);
    std::vector<std::pair<int, int>> centers; // atom, neighbour left out of the ranking (or -1)
    std::vector<std::pair<int, int>> stereoDoubles;
    iter = indigoIterateBonds(mol);
    for (int b = iter >= 0 ? indigoNext(iter) : 0; b > 0; b = indigoNext(iter)) {
        const int s = indigoSource(b), d = indigoDestination(b);
        const auto si = slotOf.find(indigoIndex(s)), di = slotOf.find(indigoIndex(d));
        const int order = indigoBondOrder(b);
        if (si != slotOf.end() && di != slotOf.end()) {
            graph[si->second].push_back({di->second, order});
            graph[di->second].push_back({si->second, order});
            const int stereo = indigoBondStereo(b);
            if (stereo == INDIGO_CIS || stereo == INDIGO_TRANS) stereoDoubles.push_back({si->second, di->second});
        }
        indigoFree(s);
        indigoFree(d);
        indigoFree(b);
    }
    if (iter >= 0) indigoFree(iter);
    // Indigo does not rank double bonds inside rings: still connected without the bond means ring.
    for (const auto& [from, to] : stereoDoubles) {
        std::vector<char> seen(n, 0);
        std::vector<int> queue{from};
        seen[from] = 1;
        for (size_t i = 0; i < queue.size() && !seen[to]; ++i)
            for (const Edge& e : graph[queue[i]])
                if (!seen[e.to] && !(queue[i] == from && e.to == to)) { seen[e.to] = 1; queue.push_back(e.to); }
        if (seen[to]) continue;
        centers.push_back({from, to});
        centers.push_back({to, from});
    }
    iter = indigoIterateStereocenters(mol);
    for (int a = iter >= 0 ? indigoNext(iter) : 0; a > 0; a = indigoNext(iter)) {
        const auto it = slotOf.find(indigoIndex(a));
        if (it != slotOf.end()) centers.push_back({it->second, -1});
        indigoFree(a);
    }
    if (iter >= 0) indigoFree(iter);
    if (centers.empty()) return 0;

    // Walk the same tree of comparisons the ranking walks, counting steps. Comparing two branches
    // sorts the substituents of both (each sort comparing sub-branches again) and then compares
    // them pairwise, so the cost grows exponentially with the depth to which branches look alike.
    enum { Hydrogen = -1, Duplicate = -2 };
    struct Node { int number; int atom; }; // atom: index, Hydrogen or Duplicate
    long steps = 0;
    std::vector<char> onPath(n, 0);
    auto substituents = [&](const Node& node, int from) {
        std::vector<Node> out;
        if (node.atom < 0) return out;
        for (const Edge& e : graph[node.atom]) {
            for (int extra = 1; extra < e.order && e.order < 4; ++extra) out.push_back({key[e.to][0], Duplicate});
            if (e.to == from) continue;
            out.push_back({key[e.to][0], onPath[e.to] ? static_cast<int>(Duplicate) : e.to});
        }
        for (int h = 0; h < key[node.atom][2]; ++h) out.push_back({1, Hydrogen});
        return out;
    };
    std::function<int(const Node&, const Node&, int, int)> compare =
        [&](const Node& x, const Node& y, int fromX, int fromY) -> int {
        if (++steps >= cap) return 0;
        if (x.number != y.number) return x.number < y.number ? -1 : 1;
        if (x.atom < 0 && y.atom < 0) return 0;
        auto sortedSubstituents = [&](const Node& node, int from) {
            if (node.atom >= 0) onPath[node.atom] = 1;
            std::vector<Node> out = substituents(node, from);
            // Insertion sort: unlike std::sort it stays safe when the budget ends mid-way.
            for (size_t i = 1; i < out.size(); ++i)
                for (size_t j = i; j > 0 && compare(out[j - 1], out[j], node.atom, node.atom) < 0; --j)
                    std::swap(out[j - 1], out[j]);
            if (node.atom >= 0) onPath[node.atom] = 0;
            return out;
        };
        const std::vector<Node> sx = sortedSubstituents(x, fromX), sy = sortedSubstituents(y, fromY);
        for (size_t i = 0; i < std::min(sx.size(), sy.size()); ++i)
            if (sx[i].number != sy[i].number) return sx[i].number < sy[i].number ? -1 : 1;
        if (sx.size() != sy.size()) return sx.size() < sy.size() ? -1 : 1;
        int result = 0;
        const bool hadX = x.atom >= 0 && onPath[x.atom], hadY = y.atom >= 0 && onPath[y.atom];
        if (x.atom >= 0) onPath[x.atom] = 1;
        if (y.atom >= 0) onPath[y.atom] = 1;
        for (size_t i = 0; i < sx.size() && result == 0 && steps < cap; ++i)
            result = compare(sx[i], sy[i], x.atom, y.atom);
        if (x.atom >= 0) onPath[x.atom] = hadX;
        if (y.atom >= 0) onPath[y.atom] = hadY;
        return result;
    };
    for (const auto& [center, leftOut] : centers) {
        onPath[center] = 1;
        std::vector<int> ligands;
        for (const Edge& e : graph[center]) if (e.to != leftOut) ligands.push_back(e.to);
        for (size_t i = 0; i < ligands.size(); ++i)
            for (size_t j = i + 1; j < ligands.size() && steps < cap; ++j)
                compare({key[ligands[i]][0], ligands[i]}, {key[ligands[j]][0], ligands[j]}, center, center);
        onPath[center] = 0;
        if (steps >= cap) return cap;
    }
    return steps;
}

int addCipDescriptorsBounded(int mol) {
    // Measured on 1,500 random fusions of the library templates: at this limit 35 of the 37 that
    // ran for more than 5 s are refused, against 3 that would have finished within 0.2 s.
    constexpr long kMaxRankingSteps = 300000;
    if (cipRankingCost(mol, kMaxRankingSteps) >= kMaxRankingSteps) return -1;
    return indigoAddCIPStereoDescriptors(mol);
}
