#include "BondStereoPerception.h"
#include "BondStereoPerceptionInternal.h"
#include "indigo.h"
#include <QByteArray>
#include <QJsonArray>
#include <QJsonDocument>
#include <QJsonObject>
#include <QString>
#include <algorithm>
#include <cmath>
#include <map>
#include <set>
#include <tuple>
#include <utility>
#include <vector>

using namespace bond_stereo_internal;

namespace {
// Compute 'R'/'S' or 'r'/'s' for a pyramid [p0, p1, p2, p3] ordered highest-to-lowest priority:
// p0 > p1 > p2 > p3 => even permutation of pyramid yields 'R', odd yields 'S'.
static QChar descriptorFromPriorityOrder(
    const int pyr[4],
    const int orderIdx[4],
    bool isPseudoasymmetric)
{
    int p[4] = {orderIdx[0], orderIdx[1], orderIdx[2], orderIdx[3]};
    int swaps = 0;
    for (int i = 0; i < 4; ++i) {
        for (int j = i + 1; j < 4; ++j) {
            if (p[i] > p[j]) {
                std::swap(p[i], p[j]);
                swaps++;
            }
        }
    }
    Q_UNUSED(pyr);
    const bool even = (swaps % 2 == 0);
    if (isPseudoasymmetric) {
        return even ? QLatin1Char('r') : QLatin1Char('s');
    }
    return even ? QLatin1Char('R') : QLatin1Char('S');
}

static QChar resolveBondEZFromHighSubs(
    const CipMolGraph &cg,
    int u,
    int v,
    int uHi,
    int vHi)
{
    if (uHi < 0 || vHi < 0) return QChar();
    const double dx = cg.atoms[v].x - cg.atoms[u].x;
    const double dy = cg.atoms[v].y - cg.atoms[u].y;
    const double dz = cg.atoms[v].zCoord - cg.atoms[u].zCoord;
    const double d2 = dx * dx + dy * dy + dz * dz;
    if (d2 < 1e-12) return QChar();

    const double ax = cg.atoms[uHi].x - cg.atoms[u].x;
    const double ay = cg.atoms[uHi].y - cg.atoms[u].y;
    const double az = cg.atoms[uHi].zCoord - cg.atoms[u].zCoord;
    const double aProj = (ax * dx + ay * dy + az * dz) / d2;
    const double apx = ax - aProj * dx;
    const double apy = ay - aProj * dy;
    const double apz = az - aProj * dz;
    const double aPerp2 = apx * apx + apy * apy + apz * apz;
    if (aPerp2 < 1e-12) return QChar();

    const double bx = cg.atoms[vHi].x - cg.atoms[v].x;
    const double by = cg.atoms[vHi].y - cg.atoms[v].y;
    const double bz = cg.atoms[vHi].zCoord - cg.atoms[v].zCoord;
    const double bProj = (bx * dx + by * dy + bz * dz) / d2;
    const double bpx = bx - bProj * dx;
    const double bpy = by - bProj * dy;
    const double bpz = bz - bProj * dz;
    const double bPerp2 = bpx * bpx + bpy * bpy + bpz * bpz;
    if (bPerp2 < 1e-12) return QChar();

    const double cosTheta = (apx * bpx + apy * bpy + apz * bpz) / std::sqrt(aPerp2 * bPerp2);
    if (std::abs(cosTheta) < 1e-3) return QChar();
    return (cosTheta > 0.0) ? QLatin1Char('Z') : QLatin1Char('E');
}

static void runFallbackCipPerception(
    int mol,
    std::map<int, QChar> &outAtomCipByIndigoIdx,
    std::map<std::pair<int, int>, QChar> &outBondCipByIndigoIdx)
{
    outAtomCipByIndigoIdx.clear();
    outBondCipByIndigoIdx.clear();
    CipMolGraph cg;
    if (!extractCipMolGraph(mol, cg)) return;

    struct PendingCenter {
        int denseCenter = -1;
        int indigoIdx = -1;
        int pyr[4] = {-1, -1, -1, -1};
        int pyrOrders[4] = {1, 1, 1, 1};
    };
    std::vector<PendingCenter> centers;
    int stIter = indigoIterateStereocenters(mol);
    if (stIter >= 0) {
        for (int a = indigoNext(stIter); a > 0; a = indigoNext(stIter)) {
            if (indigoStereocenterType(a) == INDIGO_ABS) {
                const int indIdx = indigoIndex(a);
                const int *rawPyr = indigoStereocenterPyramid(a);
                auto cIt = cg.indigoToDense.find(indIdx);
                if (rawPyr && cIt != cg.indigoToDense.end()) {
                    PendingCenter pc;
                    pc.denseCenter = cIt->second;
                    pc.indigoIdx = indIdx;
                    for (int k = 0; k < 4; ++k) {
                        if (rawPyr[k] < 0) {
                            pc.pyr[k] = -1;
                            pc.pyrOrders[k] = 1;
                        } else if (cg.indigoToDense.count(rawPyr[k])) {
                            pc.pyr[k] = cg.indigoToDense[rawPyr[k]];
                            pc.pyrOrders[k] = std::max(1, bondOrderBetween(cg, pc.denseCenter, pc.pyr[k]));
                        }
                    }
                    centers.push_back(pc);
                }
            }
            indigoFree(a);
        }
        indigoFree(stIter);
    }

    struct PendingBond {
        int u = -1;
        int v = -1;
        int indU = -1;
        int indV = -1;
        std::vector<int> uNeis;
        std::vector<int> vNeis;
    };
    std::vector<PendingBond> dblBonds;
    for (const auto &b : cg.bonds) {
        if (b.order != 2) continue;
        if (b.stereo != INDIGO_CIS && b.stereo != INDIGO_TRANS) continue;
        bool inSmall = false;
        for (const auto &r : cg.smallRings) {
            if (r.count(b.u) && r.count(b.v)) { inSmall = true; break; }
        }
        if (inSmall) continue;
        PendingBond pb;
        pb.u = b.u;
        pb.v = b.v;
        pb.indU = cg.atoms[b.u].indigoIdx;
        pb.indV = cg.atoms[b.v].indigoIdx;
        for (int nb : cg.atoms[b.u].neighbors) {
            if (nb != b.v && (cg.atoms[nb].z > 1 || cg.atoms[nb].isotope > 0)) pb.uNeis.push_back(nb);
        }
        for (int nb : cg.atoms[b.v].neighbors) {
            if (nb != b.u && (cg.atoms[nb].z > 1 || cg.atoms[nb].isotope > 0)) pb.vNeis.push_back(nb);
        }
        if (!pb.uNeis.empty() && !pb.vNeis.empty() && pb.uNeis.size() <= 2 && pb.vNeis.size() <= 2) {
            dblBonds.push_back(std::move(pb));
        }
    }

    std::map<int, QChar> resolvedAtoms;
    std::map<std::pair<int, int>, QChar> resolvedBonds;

    auto findHighestAtEndpoint = [&](int ep, const std::vector<int> &neis, const StereoCompareOpts &opts, int &outHi) -> bool {
        if (neis.size() == 1) {
            outHi = neis[0];
            return true;
        }
        if (neis.size() == 2) {
            const int o0 = std::max(1, bondOrderBetween(cg, ep, neis[0]));
            const int o1 = std::max(1, bondOrderBetween(cg, ep, neis[1]));
            const int cmp = compareLigandsCIP(cg, ep, neis[0], o0, neis[1], o1, opts);
            if (cmp > 0) { outHi = neis[0]; return true; }
            if (cmp < 0) { outHi = neis[1]; return true; }
        }
        return false;
    };

    // Pass 1: Constitutional Rules 1a/1b/2 (converge bonds + strict centers)
    {
        StereoCompareOpts p1Opts{false, false, nullptr, nullptr};
        for (const auto &pb : dblBonds) {
            int uHi = -1, vHi = -1;
            if (findHighestAtEndpoint(pb.u, pb.uNeis, p1Opts, uHi) &&
                findHighestAtEndpoint(pb.v, pb.vNeis, p1Opts, vHi)) {
                const QChar ez = resolveBondEZFromHighSubs(cg, pb.u, pb.v, uHi, vHi);
                if (!ez.isNull()) {
                    resolvedBonds[{std::min(pb.u, pb.v), std::max(pb.u, pb.v)}] = ez;
                }
            }
        }
        for (const auto &pc : centers) {
            bool hasTie = false;
            for (int i = 0; i < 4 && !hasTie; ++i) {
                for (int j = i + 1; j < 4; ++j) {
                    if (compareLigandsCIP(cg, pc.denseCenter, pc.pyr[i], pc.pyrOrders[i],
                                          pc.pyr[j], pc.pyrOrders[j], p1Opts) == 0) {
                        hasTie = true;
                        break;
                    }
                }
            }
            if (!hasTie) {
                int ord[4] = {0, 1, 2, 3};
                std::sort(ord, ord + 4, [&](int a, int b) {
                    return compareLigandsCIP(cg, pc.denseCenter, pc.pyr[a], pc.pyrOrders[a],
                                             pc.pyr[b], pc.pyrOrders[b], p1Opts) > 0;
                });
                resolvedAtoms[pc.denseCenter] = descriptorFromPriorityOrder(pc.pyr, ord, false);
            }
        }
    }

    // Pass 2+: Rules 3/4/5 (handles pseudoasymmetric centers like tropane C3 and E/Z-linked centers)
    for (int iter = 0; iter < 3; ++iter) {
        bool progress = false;
        StereoCompareOpts p2Opts{true, false, &resolvedAtoms, &resolvedBonds};
        StereoCompareOpts p2FlipOpts{true, true, &resolvedAtoms, &resolvedBonds};

        for (const auto &pb : dblBonds) {
            const auto key = std::make_pair(std::min(pb.u, pb.v), std::max(pb.u, pb.v));
            if (resolvedBonds.count(key)) continue;
            int uHi = -1, vHi = -1;
            if (findHighestAtEndpoint(pb.u, pb.uNeis, p2Opts, uHi) &&
                findHighestAtEndpoint(pb.v, pb.vNeis, p2Opts, vHi)) {
                const QChar ez = resolveBondEZFromHighSubs(cg, pb.u, pb.v, uHi, vHi);
                if (!ez.isNull()) {
                    resolvedBonds[key] = ez;
                    progress = true;
                }
            }
        }

        for (const auto &pc : centers) {
            if (resolvedAtoms.count(pc.denseCenter)) continue;
            bool hasTie = false;
            bool decidedByFlippedRule = false;
            for (int i = 0; i < 4 && !hasTie; ++i) {
                for (int j = i + 1; j < 4; ++j) {
                    const int cmp = compareLigandsCIP(cg, pc.denseCenter, pc.pyr[i], pc.pyrOrders[i],
                                                      pc.pyr[j], pc.pyrOrders[j], p2Opts);
                    if (cmp == 0) {
                        hasTie = true;
                        break;
                    }
                    const StereoCompareOpts p1Only{false, false, nullptr, nullptr};
                    if (compareLigandsCIP(cg, pc.denseCenter, pc.pyr[i], pc.pyrOrders[i],
                                          pc.pyr[j], pc.pyrOrders[j], p1Only) == 0) {
                        const int cmpFlip = compareLigandsCIP(cg, pc.denseCenter, pc.pyr[i], pc.pyrOrders[i],
                                                              pc.pyr[j], pc.pyrOrders[j], p2FlipOpts);
                        if (cmpFlip == -cmp) {
                            decidedByFlippedRule = true;
                        }
                    }
                }
            }
            if (!hasTie) {
                int ord[4] = {0, 1, 2, 3};
                std::sort(ord, ord + 4, [&](int a, int b) {
                    return compareLigandsCIP(cg, pc.denseCenter, pc.pyr[a], pc.pyrOrders[a],
                                             pc.pyr[b], pc.pyrOrders[b], p2Opts) > 0;
                });
                resolvedAtoms[pc.denseCenter] = descriptorFromPriorityOrder(pc.pyr, ord, decidedByFlippedRule);
                progress = true;
            }
        }
        if (!progress) break;
    }

    for (const auto &kv : resolvedAtoms) {
        outAtomCipByIndigoIdx[cg.atoms[kv.first].indigoIdx] = kv.second;
    }
    for (const auto &kv : resolvedBonds) {
        const int ind1 = cg.atoms[kv.first.first].indigoIdx;
        const int ind2 = cg.atoms[kv.first.second].indigoIdx;
        outBondCipByIndigoIdx[{std::min(ind1, ind2), std::max(ind1, ind2)}] = kv.second;
    }
}

} // namespace

std::map<int, QChar> computeFallbackAtomCIP(int mol) {
    std::map<int, QChar> atoms;
    if (mol >= 0) {
        std::map<std::pair<int, int>, QChar> bonds;
        runFallbackCipPerception(mol, atoms, bonds);
    }
    return atoms;
}

std::map<std::pair<int,int>, QChar> computeFallbackBondCIP(int mol) {
    std::map<std::pair<int, int>, QChar> bonds;
    if (mol >= 0) {
        std::map<int, QChar> atoms;
        runFallbackCipPerception(mol, atoms, bonds);
    }
    return bonds;
}

std::map<int, QChar> computeAtomCIP(int mol) {
    std::map<int, QChar> result;
    if (mol < 0) return result;

    std::set<int> absIndices;
    {
        int stIter = indigoIterateStereocenters(mol);
        if (stIter >= 0) {
            for (int a = indigoNext(stIter); a > 0; a = indigoNext(stIter)) {
                if (indigoStereocenterType(a) == INDIGO_ABS) {
                    absIndices.insert(indigoIndex(a));
                }
                indigoFree(a);
            }
            indigoFree(stIter);
        }
    }
    if (absIndices.empty()) return result;

    result = computeFallbackAtomCIP(mol);
    bool allResolved = true;
    for (int idx : absIndices) {
        if (!result.count(idx)) {
            allResolved = false;
            break;
        }
    }
    if (allResolved) return result;

    // Extract 6-membered rings and heavy adjacency for symmetric 1,4-cyclohexane r/s perception.
    std::vector<std::set<int>> rings6;
    {
        int sIter = indigoIterateSSSR(mol);
        if (sIter >= 0) {
            int rSub = 0;
            while ((rSub = indigoNext(sIter)) > 0) {
                if (indigoCountAtoms(rSub) == 6) {
                    std::set<int> rSet;
                    int aIt = indigoIterateAtoms(rSub);
                    if (aIt >= 0) {
                        int ra = 0;
                        while ((ra = indigoNext(aIt)) > 0) { rSet.insert(indigoIndex(ra)); indigoFree(ra); }
                        indigoFree(aIt);
                    }
                    if (rSet.size() == 6) rings6.push_back(std::move(rSet));
                }
                indigoFree(rSub);
            }
            indigoFree(sIter);
        }
    }
    int nAtoms = indigoCountAtoms(mol);
    std::vector<int> atomZ(nAtoms, 0);
    std::vector<int> heavyDeg(nAtoms, 0);
    std::vector<std::vector<std::pair<int, int>>> adj(nAtoms);
    if (!rings6.empty()) {
        int aIt = indigoIterateAtoms(mol);
        if (aIt >= 0) {
            int a = 0;
            while ((a = indigoNext(aIt)) > 0) {
                int ai = indigoIndex(a);
                if (ai >= 0 && ai < nAtoms) {
                    atomZ[ai] = indigoAtomicNumber(a);
                    int nIt = indigoIterateNeighbors(a);
                    if (nIt >= 0) {
                        int nb = 0;
                        while ((nb = indigoNext(nIt)) > 0) {
                            int ni = indigoIndex(nb);
                            if (ni >= 0 && ni < nAtoms && indigoAtomicNumber(nb) > 1) {
                                int b = indigoBond(nb);
                                int ord = (b >= 0) ? indigoBondOrder(b) : 1;
                                if (b >= 0) indigoFree(b);
                                heavyDeg[ai]++;
                                adj[ai].push_back({ni, ord});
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

        for (const auto &r : rings6) {
            bool allSingleC = true;
            for (int ra : r) {
                if (ra < 0 || ra >= nAtoms || atomZ[ra] != 6) { allSingleC = false; break; }
                for (const auto &e : adj[ra]) {
                    if (r.count(e.first) && e.second != 1) { allSingleC = false; break; }
                }
                if (!allSingleC) break;
            }
            if (!allSingleC) continue;

            for (int u : absIndices) {
                if (!r.count(u) || result.count(u) || heavyDeg[u] != 3) continue;
                std::vector<int> rNeisU;
                int extU = -1;
                for (const auto &e : adj[u]) {
                    if (r.count(e.first)) rNeisU.push_back(e.first);
                    else extU = e.first;
                }
                if (rNeisU.size() != 2 || extU < 0) continue;

                auto stepCH2 = [&](int prev, int cur) -> int {
                    if (heavyDeg[cur] != 2 || absIndices.count(cur)) return -1;
                    for (const auto &e : adj[cur]) {
                        if (r.count(e.first) && e.first != prev) return e.first;
                    }
                    return -1;
                };
                int a1 = rNeisU[0], a2 = rNeisU[1];
                int b1 = stepCH2(u, a1), b2 = stepCH2(u, a2);
                if (b1 < 0 || b2 < 0) continue;
                int opp1 = stepCH2(a1, b1), opp2 = stepCH2(a2, b2);
                if (opp1 < 0 || opp1 != opp2 || opp1 == u) continue;
                int v = opp1;
                if (!absIndices.count(v) || result.count(v) || heavyDeg[v] != 3) continue;

                int extV = -1;
                for (const auto &e : adj[v]) {
                    if (!r.count(e.first)) { extV = e.first; break; }
                }
                if (extV < 0) continue;

                int parU = 0, parV = 0;
                if (computePyrParity(u, extU, a1, a2, parU) &&
                    computePyrParity(v, extV, b1, b2, parV)) {
                    QChar desc = (parU == parV) ? QLatin1Char('r') : QLatin1Char('s');
                    result[u] = desc;
                    result[v] = desc;
                }
            }
        }

        allResolved = true;
        for (int idx : absIndices) {
            if (!result.count(idx)) {
                allResolved = false;
                break;
            }
        }
        if (allResolved) return result;
    }

    if (indigoAddCIPStereoDescriptors(mol) >= 0) {
        std::vector<int> indigoFilled;
        int stIter = indigoIterateStereocenters(mol);
        if (stIter >= 0) {
            for (int a = indigoNext(stIter); a > 0; a = indigoNext(stIter)) {
                int idx = indigoIndex(a);
                if (!result.count(idx)) {
                    int cip = indigoStereocenterCIPDescriptor(a);
                    if (cip == 2) result[idx] = 's';
                    else if (cip == 3) result[idx] = 'r';
                    else if (cip == 4) { result[idx] = 'S'; indigoFilled.push_back(idx); }
                    else if (cip == 5) { result[idx] = 'R'; indigoFilled.push_back(idx); }
                }
                indigoFree(a);
            }
            indigoFree(stIter);
        }
        // Normalize order-dependent uppercase R/S on symmetric 1,4-disubstituted
        // cyclohexanes to pseudoasymmetric r/s (IUPAC P-93.5.1.1.2).
        if (!indigoFilled.empty() && !rings6.empty()) {
            for (int idx : indigoFilled) {
                bool isSym14Cyclohexane = false;
                for (const auto &r : rings6) {
                    if (!r.count(idx)) continue;
                    bool allSingleC = true;
                    std::vector<int> ringNeis;
                    for (int ra : r) {
                        if (ra < 0 || ra >= nAtoms || atomZ[ra] != 6) { allSingleC = false; break; }
                        for (const auto &e : adj[ra]) {
                            if (r.count(e.first) && e.second != 1) { allSingleC = false; break; }
                            if (ra == idx && r.count(e.first)) ringNeis.push_back(e.first);
                        }
                        if (!allSingleC) break;
                    }
                    if (!allSingleC || ringNeis.size() != 2) continue;
                    auto stepCH2 = [&](int prev, int cur) -> int {
                        if (heavyDeg[cur] != 2 || absIndices.count(cur)) return -1;
                        for (const auto &e : adj[cur]) {
                            if (r.count(e.first) && e.first != prev) return e.first;
                        }
                        return -1;
                    };
                    int v1 = stepCH2(idx, ringNeis[0]);
                    int v2 = stepCH2(idx, ringNeis[1]);
                    if (v1 < 0 || v2 < 0) continue;
                    int opp1 = stepCH2(ringNeis[0], v1);
                    int opp2 = stepCH2(ringNeis[1], v2);
                    if (opp1 >= 0 && opp1 == opp2 && opp1 != idx && absIndices.count(opp1)) {
                        isSym14Cyclohexane = true;
                        break;
                    }
                }
                if (isSym14Cyclohexane) {
                    result[idx] = (result[idx] == 'R') ? QLatin1Char('r') : QLatin1Char('s');
                }
            }
        }
    }
    return result;
}

