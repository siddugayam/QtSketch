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

struct CipPendingBond {
    int u = -1;
    int v = -1;
    int stereo = 0;
    int refU = -1;
    int refV = -1;
    std::vector<int> uNeis;
    std::vector<int> vNeis;
};

static QChar resolveBondEZFromStoredStereo(const CipPendingBond &pb, int uHi, int vHi) {
    if (uHi < 0 || vHi < 0 || pb.refU < 0 || pb.refV < 0) return QChar();
    bool highSameSide = (pb.stereo == INDIGO_CIS);
    if ((uHi != pb.refU) != (vHi != pb.refV)) {
        highSameSide = !highSameSide;
    }
    return highSameSide ? QLatin1Char('Z') : QLatin1Char('E');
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

    std::vector<CipPendingBond> dblBonds;
    for (const auto &b : cg.bonds) {
        if (b.order != 2) continue;
        if (b.stereo != INDIGO_CIS && b.stereo != INDIGO_TRANS) continue;
        bool inSmall = false;
        for (const auto &r : cg.smallRings) {
            if (r.count(b.u) && r.count(b.v)) { inSmall = true; break; }
        }
        if (inSmall) continue;
        CipPendingBond pb;
        pb.u = b.u;
        pb.v = b.v;
        pb.stereo = b.stereo;
        for (int nb : cg.atoms[b.u].neighbors) {
            if (nb != b.v) {
                pb.uNeis.push_back(nb);
                if (pb.refU < 0 || cg.atoms[nb].indigoIdx < cg.atoms[pb.refU].indigoIdx) pb.refU = nb;
            }
        }
        for (int nb : cg.atoms[b.v].neighbors) {
            if (nb != b.u) {
                pb.vNeis.push_back(nb);
                if (pb.refV < 0 || cg.atoms[nb].indigoIdx < cg.atoms[pb.refV].indigoIdx) pb.refV = nb;
            }
        }
        if (!pb.uNeis.empty() && !pb.vNeis.empty() && pb.uNeis.size() <= 2 && pb.vNeis.size() <= 2 &&
            pb.refU >= 0 && pb.refV >= 0) {
            dblBonds.push_back(std::move(pb));
        }
    }

    std::map<int, QChar> resolvedAtoms;
    std::map<std::pair<int, int>, QChar> resolvedBonds;

    auto findHighestAtEndpoint = [&](int ep, const std::vector<int> &neis, const StereoCompareOpts &opts, int &outHi) -> bool {
        if (neis.size() == 1) {
            const int o0 = std::max(1, bondOrderBetween(cg, ep, neis[0]));
            if (compareLigandsCIP(cg, ep, neis[0], o0, -1, 1, opts) > 0) {
                outHi = neis[0];
                return true;
            }
            return false;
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

    // Pass 1: Constitutional Rules 1a/1b and isotope Rule 2 (converge bonds + strict centers)
    {
        StereoCompareOpts p1Opts{false, false, nullptr, nullptr};
        for (const auto &pb : dblBonds) {
            int uHi = -1, vHi = -1;
            if (findHighestAtEndpoint(pb.u, pb.uNeis, p1Opts, uHi) &&
                findHighestAtEndpoint(pb.v, pb.vNeis, p1Opts, vHi)) {
                const QChar ez = resolveBondEZFromStoredStereo(pb, uHi, vHi);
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

    // Pass 2+: Rules 3/4/5 with synchronous recomputation so centers with enantiomorphic arms
    // re-evaluate to r/s (or re-tie) once additional arms/bonds resolve in later passes.
    const std::map<int, QChar> p1Atoms = resolvedAtoms;
    const std::map<std::pair<int, int>, QChar> p1Bonds = resolvedBonds;
    const int maxIter = std::min(12, static_cast<int>(centers.size() + dblBonds.size()) + 4);
    for (int iter = 0; iter < maxIter; ++iter) {
        std::map<int, QChar> nextAtoms = p1Atoms;
        std::map<std::pair<int, int>, QChar> nextBonds = p1Bonds;
        StereoCompareOpts p2Opts{true, false, &resolvedAtoms, &resolvedBonds};
        StereoCompareOpts p2FlipOpts{true, true, &resolvedAtoms, &resolvedBonds};

        for (const auto &pb : dblBonds) {
            const auto key = std::make_pair(std::min(pb.u, pb.v), std::max(pb.u, pb.v));
            if (p1Bonds.count(key)) continue;
            int uHi = -1, vHi = -1;
            if (findHighestAtEndpoint(pb.u, pb.uNeis, p2Opts, uHi) &&
                findHighestAtEndpoint(pb.v, pb.vNeis, p2Opts, vHi)) {
                const QChar ez = resolveBondEZFromStoredStereo(pb, uHi, vHi);
                if (!ez.isNull()) nextBonds[key] = ez;
            }
        }

        const StereoCompareOpts p1Only{false, false, nullptr, nullptr};
        for (const auto &pc : centers) {
            if (p1Atoms.count(pc.denseCenter)) continue;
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
                    if (compareLigandsCIP(cg, pc.denseCenter, pc.pyr[i], pc.pyrOrders[i],
                                          pc.pyr[j], pc.pyrOrders[j], p1Only) == 0) {
                        const int cmpFlip = compareLigandsCIP(cg, pc.denseCenter, pc.pyr[i], pc.pyrOrders[i],
                                                              pc.pyr[j], pc.pyrOrders[j], p2FlipOpts);
                        if (cmpFlip == -cmp) decidedByFlippedRule = true;
                    }
                }
            }
            if (!hasTie) {
                int ord[4] = {0, 1, 2, 3};
                std::sort(ord, ord + 4, [&](int a, int b) {
                    return compareLigandsCIP(cg, pc.denseCenter, pc.pyr[a], pc.pyrOrders[a],
                                             pc.pyr[b], pc.pyrOrders[b], p2Opts) > 0;
                });
                nextAtoms[pc.denseCenter] = descriptorFromPriorityOrder(pc.pyr, ord, decidedByFlippedRule);
            }
        }
        if (nextAtoms == resolvedAtoms && nextBonds == resolvedBonds) break;
        resolvedAtoms = std::move(nextAtoms);
        resolvedBonds = std::move(nextBonds);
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

std::map<int, QChar> computeAtomCIP(int mol, bool *outBoundedRefused) {
    if (outBoundedRefused) *outBoundedRefused = false;
    std::map<int, QChar> result;
    if (mol < 0) return result;

    std::set<int> absIndices;
    {
        int stIter = indigoIterateStereocenters(mol);
        if (stIter < 0) {
            if (outBoundedRefused) *outBoundedRefused = true;
            return result;
        }
        int a = 0;
        while ((a = indigoNext(stIter)) > 0) {
            if (indigoStereocenterType(a) == INDIGO_ABS) {
                absIndices.insert(indigoIndex(a));
            }
            indigoFree(a);
        }
        indigoFree(stIter);
        if (a < 0) {
            if (outBoundedRefused) *outBoundedRefused = true;
            return result;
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

    resolveSymmetric14CyclohexaneAtomCIP(mol, absIndices, result, false, {});
    allResolved = true;
    for (int idx : absIndices) {
        if (!result.count(idx)) {
            allResolved = false;
            break;
        }
    }
    if (allResolved) return result;

    if (addCipDescriptorsBounded(mol) >= 0) {
        std::vector<int> indigoFilled;
        int stIter = indigoIterateStereocenters(mol);
        if (stIter >= 0) {
            int a = 0;
            while ((a = indigoNext(stIter)) > 0) {
                int idx = indigoIndex(a);
                if (absIndices.count(idx) && !result.count(idx)) {
                    int cip = indigoStereocenterCIPDescriptor(a);
                    if (cip == 2) result[idx] = 's';
                    else if (cip == 3) result[idx] = 'r';
                    else if (cip == 4) { result[idx] = 'S'; indigoFilled.push_back(idx); }
                    else if (cip == 5) { result[idx] = 'R'; indigoFilled.push_back(idx); }
                }
                indigoFree(a);
            }
            indigoFree(stIter);
            if (a < 0 && outBoundedRefused) *outBoundedRefused = true;
        } else if (outBoundedRefused) {
            *outBoundedRefused = true;
        }
        // Normalize order-dependent uppercase R/S on symmetric 1,4-disubstituted
        // cyclohexanes to pseudoasymmetric r/s (IUPAC P-93.5.1.1.2).
        resolveSymmetric14CyclohexaneAtomCIP(mol, absIndices, result, true, indigoFilled);
    } else if (outBoundedRefused) {
        *outBoundedRefused = true;
    }
    if (outBoundedRefused && !*outBoundedRefused) {
        bool anyMissing = false;
        for (int idx : absIndices) {
            if (!result.count(idx)) { anyMissing = true; break; }
        }
        if (anyMissing) {
            const int symCl = indigoClone(mol);
            if (symCl < 0 || indigoResetSymmetricStereocenters(symCl) < 0) {
                if (symCl >= 0) indigoFree(symCl);
                *outBoundedRefused = true;
            } else {
                const int vIt = indigoIterateStereocenters(symCl);
                if (vIt < 0) {
                    *outBoundedRefused = true;
                } else {
                    int a = 0;
                    while ((a = indigoNext(vIt)) > 0) {
                        if (indigoStereocenterType(a) == INDIGO_ABS && !result.count(indigoIndex(a))) {
                            *outBoundedRefused = true;
                        }
                        indigoFree(a);
                    }
                    if (a < 0) *outBoundedRefused = true;
                    indigoFree(vIt);
                }
                indigoFree(symCl);
            }
        }
    }
    return result;
}

bool hasUnresolvedAbsStereocenter(int mol,
                                  const std::map<int, QChar> &resolvedIndigoCip) {
    if (mol < 0) return false;
    const int stIt = indigoIterateStereocenters(mol);
    if (stIt < 0) return true;
    bool missing = false;
    int a = 0;
    while ((a = indigoNext(stIt)) > 0) {
        if (indigoStereocenterType(a) == INDIGO_ABS && !resolvedIndigoCip.count(indigoIndex(a))) {
            missing = true;
        }
        indigoFree(a);
    }
    if (a < 0) missing = true;
    indigoFree(stIt);
    return missing;
}

bool hasUnresolvedGraphAbsCenter(int mol,
                                 const std::map<int, int> &indigoToGraphIdx,
                                 const std::map<int, QChar> &stereoByGraphId,
                                 const std::set<int> *subsetGraphIds) {
    if (mol < 0) return false;
    const int stIt = indigoIterateStereocenters(mol);
    if (stIt < 0) return true;
    bool missing = false;
    int a = 0;
    while ((a = indigoNext(stIt)) > 0) {
        if (indigoStereocenterType(a) == INDIGO_ABS) {
            const auto git = indigoToGraphIdx.find(indigoIndex(a));
            if (git != indigoToGraphIdx.end() &&
                (!subsetGraphIds || subsetGraphIds->count(git->second)) &&
                !stereoByGraphId.count(git->second)) {
                missing = true;
            }
        }
        indigoFree(a);
    }
    if (a < 0) missing = true;
    indigoFree(stIt);
    return missing;
}

