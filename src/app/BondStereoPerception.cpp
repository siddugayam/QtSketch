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
#include <functional>
#include <map>
#include <set>
#include <tuple>
#include <utility>
#include <vector>

namespace bond_stereo_internal {

bool extractCipMolGraph(int mol, CipMolGraph &out, bool needCoords) {
    if (mol < 0) return false;
    int aIter = indigoIterateAtoms(mol);
    if (aIter < 0) return false;
    bool hasAnyCoords = false;
    for (int a = indigoNext(aIter); a > 0; a = indigoNext(aIter)) {
        const int idx = indigoIndex(a);
        const int dense = static_cast<int>(out.atoms.size());
        out.indigoToDense[idx] = dense;
        CipAtomInfo info;
        info.indigoIdx = idx;
        info.z = indigoAtomicNumber(a);
        if (info.z < 0) info.z = 0;
        info.isotope = indigoIsotope(a);
        if (info.isotope < 0) info.isotope = 0;
        const int ih = indigoCountImplicitHydrogens(a);
        info.implicitH = (ih > 0) ? ih : 0;
        int chg = 0;
        if (indigoGetCharge(a, &chg) > 0) info.charge = chg;
        if (const float *xyz = indigoXYZ(a)) {
            info.x = xyz[0];
            info.y = xyz[1];
            info.zCoord = xyz[2];
            if (std::abs(info.x) > 1e-4 || std::abs(info.y) > 1e-4 || std::abs(info.zCoord) > 1e-4) {
                hasAnyCoords = true;
            }
        }
        out.atoms.push_back(std::move(info));
        indigoFree(a);
    }
    indigoFree(aIter);
    if (out.atoms.empty()) return false;

    int bIter = indigoIterateBonds(mol);
    if (bIter >= 0) {
        for (int b = indigoNext(bIter); b > 0; b = indigoNext(bIter)) {
            const int sH = indigoSource(b);
            const int dH = indigoDestination(b);
            const int u = out.indigoToDense.count(indigoIndex(sH)) ? out.indigoToDense[indigoIndex(sH)] : -1;
            const int v = out.indigoToDense.count(indigoIndex(dH)) ? out.indigoToDense[indigoIndex(dH)] : -1;
            indigoFree(sH);
            indigoFree(dH);
            const int order = indigoBondOrder(b);
            const int stereo = indigoBondStereo(b);
            indigoFree(b);
            if (u < 0 || v < 0 || u == v) continue;
            out.atoms[u].neighbors.push_back(v);
            out.atoms[u].bondOrders.push_back(order);
            out.atoms[v].neighbors.push_back(u);
            out.atoms[v].bondOrders.push_back(order);
            const auto key = std::make_pair(std::min(u, v), std::max(u, v));
            out.bonds.push_back({u, v, order, stereo});
            out.bondOrderMap[key] = order;
            if (stereo == INDIGO_CIS || stereo == INDIGO_TRANS) {
                out.bondStereoMap[key] = stereo;
            }
        }
        indigoFree(bIter);
    }

    for (auto &atom : out.atoms) {
        int aromCount = 0;
        int aromZSum = 0;
        bool hasExocyclicMultiple = false;
        for (size_t k = 0; k < atom.neighbors.size(); ++k) {
            if (atom.bondOrders[k] == 4) {
                aromCount++;
                aromZSum += out.atoms[atom.neighbors[k]].z;
            } else if (atom.bondOrders[k] >= 2) {
                hasExocyclicMultiple = true;
            }
        }
        if (aromCount >= 2 && !hasExocyclicMultiple &&
            (atom.z == 6 || atom.z == 15 ||
             (atom.z == 7 && ((atom.implicitH == 0 && atom.neighbors.size() == 2) ||
                              (atom.charge > 0 && atom.neighbors.size() == 3))))) {
            atom.aromAvgZScaled = static_cast<int>(std::llround((2.0 * aromZSum) / aromCount));
        }
    }

    int rIter = indigoIterateSSSR(mol);
    if (rIter >= 0) {
        for (int r = indigoNext(rIter); r > 0; r = indigoNext(rIter)) {
            std::set<int> rSet;
            int raIter = indigoIterateAtoms(r);
            if (raIter >= 0) {
                for (int a = indigoNext(raIter); a > 0; a = indigoNext(raIter)) {
                    const int idx = indigoIndex(a);
                    if (out.indigoToDense.count(idx)) {
                        rSet.insert(out.indigoToDense[idx]);
                    }
                    indigoFree(a);
                }
                indigoFree(raIter);
            }
            indigoFree(r);
            if (rSet.size() < 8) {
                out.smallRings.push_back(std::move(rSet));
            }
        }
        indigoFree(rIter);
    }

    if (needCoords && out.atoms.size() >= 2) {
        auto bondNeedsStereoCoords = [&](const CipBondInfo &b) {
            if (b.order != 2) return false;
            if (b.stereo != INDIGO_CIS && b.stereo != INDIGO_TRANS) return false;
            for (const auto &r : out.smallRings) {
                if (r.count(b.u) && r.count(b.v)) return false;
            }
            return true;
        };
        bool hasStereogenicDoubleBond = false;
        bool hasDegenerateStereoBondCoords = false;
        for (const auto &b : out.bonds) {
            if (!bondNeedsStereoCoords(b)) continue;
            hasStereogenicDoubleBond = true;
            if (!hasAnyCoords) break;
            const double dx = out.atoms[b.v].x - out.atoms[b.u].x;
            const double dy = out.atoms[b.v].y - out.atoms[b.u].y;
            const double dz = out.atoms[b.v].zCoord - out.atoms[b.u].zCoord;
            const double d2 = dx * dx + dy * dy + dz * dz;
            if (d2 < 1e-12) {
                hasDegenerateStereoBondCoords = true;
                break;
            }
            auto hasCollinearNei = [&](int ep, int oth) {
                for (int nb : out.atoms[ep].neighbors) {
                    if (nb == oth || (out.atoms[nb].z <= 1 && out.atoms[nb].isotope == 0)) continue;
                    const double ax = out.atoms[nb].x - out.atoms[ep].x;
                    const double ay = out.atoms[nb].y - out.atoms[ep].y;
                    const double az = out.atoms[nb].zCoord - out.atoms[ep].zCoord;
                    const double proj = (ax * dx + ay * dy + az * dz) / d2;
                    const double px = ax - proj * dx;
                    const double py = ay - proj * dy;
                    const double pz = az - proj * dz;
                    if (px * px + py * py + pz * pz < 1e-12) return true;
                }
                return false;
            };
            if (hasCollinearNei(b.u, b.v) || hasCollinearNei(b.v, b.u)) {
                hasDegenerateStereoBondCoords = true;
                break;
            }
        }
        if (hasStereogenicDoubleBond && (!hasAnyCoords || hasDegenerateStereoBondCoords)) {
            int layoutClone = indigoClone(mol);
            if (layoutClone >= 0) {
                if (hasAnyCoords) indigoClearXYZ(layoutClone);
                indigoLayout(layoutClone);
                int lIter = indigoIterateAtoms(layoutClone);
                if (lIter >= 0) {
                    for (int a = indigoNext(lIter); a > 0; a = indigoNext(lIter)) {
                        const int idx = indigoIndex(a);
                        auto it = out.indigoToDense.find(idx);
                        if (it != out.indigoToDense.end()) {
                            if (const float *xyz = indigoXYZ(a)) {
                                out.atoms[it->second].x = xyz[0];
                                out.atoms[it->second].y = xyz[1];
                                out.atoms[it->second].zCoord = xyz[2];
                            }
                        }
                        indigoFree(a);
                    }
                    indigoFree(lIter);
                }
                indigoFree(layoutClone);
            }
        }
    }
    return true;
}

} // namespace bond_stereo_internal

using namespace bond_stereo_internal;

static bool hasMarkedStereoBonds(int mol) {
    if (mol < 0) return false;
    const int bIter = indigoIterateBonds(mol);
    if (bIter < 0) return false;
    bool found = false;
    for (int b = indigoNext(bIter); b > 0; b = indigoNext(bIter)) {
        const int st = indigoBondStereo(b);
        indigoFree(b);
        if (st == INDIGO_CIS || st == INDIGO_TRANS) {
            found = true;
            break;
        }
    }
    indigoFree(bIter);
    return found;
}

static bool extractNativeComponentBondCIP(
    int sub,
    const QList<int> &compAtoms,
    int prevOpt,
    std::map<std::pair<int, int>, QChar> &result)
{
    indigoDearomatize(sub);
    const int cipRc = addCipDescriptorsBounded(sub);
    if (cipRc < 0) {
        indigoSetOptionBool("json-saving-add-stereo-desc", prevOpt);
        return false;
    }

    indigoSetOptionBool("json-saving-add-stereo-desc", 1);
    const char *ketStr = indigoJson(sub);
    const QByteArray ketBytes = ketStr ? QByteArray(ketStr) : QByteArray();
    indigoSetOptionBool("json-saving-add-stereo-desc", prevOpt);

    if (!ketBytes.isEmpty()) {
        const QJsonObject ketRoot = QJsonDocument::fromJson(ketBytes).object();
        const QJsonArray nodes = ketRoot.value("root").toObject().value("nodes").toArray();
        for (const QJsonValue &nodeVal : nodes) {
            const QString ref = nodeVal.toObject().value("$ref").toString();
            const QJsonObject molObj = ketRoot.value(ref).toObject();
            if (molObj.value("type").toString() != QLatin1String("molecule")) continue;
            if (molObj.value("atoms").toArray().size() != compAtoms.size()) continue;
            const QJsonArray bonds = molObj.value("bonds").toArray();
            for (const QJsonValue &bondVal : bonds) {
                const QJsonObject bondObj = bondVal.toObject();
                const QString label = bondObj.value("cip").toString();
                if (label != QLatin1String("E") && label != QLatin1String("Z")) continue;
                const QJsonArray bondAtoms = bondObj.value("atoms").toArray();
                if (bondAtoms.size() != 2) continue;
                const int l1 = bondAtoms.at(0).toInt(-1);
                const int l2 = bondAtoms.at(1).toInt(-1);
                if (l1 < 0 || l2 < 0 || l1 >= compAtoms.size() || l2 >= compAtoms.size()) continue;
                const int a1 = compAtoms.at(l1);
                const int a2 = compAtoms.at(l2);
                result[{std::min(a1, a2), std::max(a1, a2)}] = (label == QLatin1String("Z")) ? QChar('Z') : QChar('E');
            }
            break;
        }
    }
    return true;
}

bool computeNativeIndigoBondCIP(int mol, std::map<std::pair<int, int>, QChar> &outBonds) {
    outBonds.clear();
    if (!hasMarkedStereoBonds(mol)) return true;

    const int nComp = indigoCountComponents(mol);
    if (nComp <= 0) return false;

    int prevOpt = 0;
    if (indigoGetOptionBool("json-saving-add-stereo-desc", &prevOpt) < 0) prevOpt = 0;

    for (int ci = 0; ci < nComp; ++ci) {
        int comp = indigoComponent(mol, ci);
        if (comp < 0) return false;
        QList<int> compAtoms;
        int iter = indigoIterateAtoms(comp);
        if (iter >= 0) {
            for (int a = indigoNext(iter); a > 0; a = indigoNext(iter)) {
                compAtoms.append(indigoIndex(a));
                indigoFree(a);
            }
            indigoFree(iter);
        }
        if (compAtoms.size() < 2) {
            indigoFree(comp);
            continue;
        }
        int sub = indigoClone(comp);
        indigoFree(comp);
        if (sub < 0) return false;

        const bool ok = extractNativeComponentBondCIP(sub, compAtoms, prevOpt, outBonds);
        indigoFree(sub);
        if (!ok) {
            outBonds.clear();
            return false;
        }
    }
    return true;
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

// Compute E/Z CIP bond descriptors component-by-component so cross-component
// S-groups (which cause indigoJson(mol) to merge disconnected components into
// a single KET "molecule" node) never drop or shift bond atom indices.
std::map<std::pair<int,int>, QChar> computeIndigoBondCIP(int mol) {
    std::map<std::pair<int,int>, QChar> result;
    if (!hasMarkedStereoBonds(mol)) return result;

    const int nComp = indigoCountComponents(mol);
    if (nComp <= 0) return result;

    int prevOpt = 0;
    if (indigoGetOptionBool("json-saving-add-stereo-desc", &prevOpt) < 0) prevOpt = 0;

    for (int ci = 0; ci < nComp; ++ci) {
        int comp = indigoComponent(mol, ci);
        if (comp < 0) continue;
        QList<int> compAtoms;
        int iter = indigoIterateAtoms(comp);
        if (iter >= 0) {
            for (int a = indigoNext(iter); a > 0; a = indigoNext(iter)) {
                compAtoms.append(indigoIndex(a));
                indigoFree(a);
            }
            indigoFree(iter);
        }
        if (compAtoms.size() < 2) {
            indigoFree(comp);
            continue;
        }
        int sub = indigoClone(comp);
        indigoFree(comp);
        if (sub < 0) continue;

        std::map<int, int> subIdxToMolIdx;
        {
            int sIter = indigoIterateAtoms(sub);
            if (sIter >= 0) {
                int pos = 0;
                for (int a = indigoNext(sIter); a > 0; a = indigoNext(sIter)) {
                    if (pos < compAtoms.size()) {
                        subIdxToMolIdx[indigoIndex(a)] = compAtoms.at(pos);
                    }
                    indigoFree(a);
                    ++pos;
                }
                indigoFree(sIter);
            }
        }

        if (!extractNativeComponentBondCIP(sub, compAtoms, prevOpt, result)) {
            const std::map<std::pair<int, int>, QChar> fb = computeFallbackBondCIP(sub);
            for (const auto &entry : fb) {
                auto it1 = subIdxToMolIdx.find(entry.first.first);
                auto it2 = subIdxToMolIdx.find(entry.first.second);
                if (it1 != subIdxToMolIdx.end() && it2 != subIdxToMolIdx.end()) {
                    const int a1 = it1->second;
                    const int a2 = it2->second;
                    result[{std::min(a1, a2), std::max(a1, a2)}] = entry.second;
                }
            }
            indigoFree(sub);
            continue;
        }

        // Override Indigo's buggy aromatic duplicate-atom CIP assignment on:
        // (1) exocyclic C=C bonds bearing two aromatic neighbors at one terminus
        //     (e.g. thioxanthene / dibenzo[b,e]thiepin derivatives), and
        // (2) exocyclic C=N bonds (e.g. guanidines like pinacidil) where the carbon
        //     terminus has two equal-Z neighbors and at least one reaches an aromatic atom.
        CipMolGraph subGraph;
        std::set<std::pair<int, int>> indigoOverrideBonds;
        if (extractCipMolGraph(sub, subGraph, false)) {
            std::set<std::pair<int, int>> allRingEdges;
            const int rIt = indigoIterateSSSR(sub);
            if (rIt >= 0) {
                for (int r = indigoNext(rIt); r > 0; r = indigoNext(rIt)) {
                    std::set<int> rDense;
                    const int raIt = indigoIterateAtoms(r);
                    if (raIt >= 0) {
                        for (int a = indigoNext(raIt); a > 0; a = indigoNext(raIt)) {
                            const int idx = indigoIndex(a);
                            if (subGraph.indigoToDense.count(idx)) rDense.insert(subGraph.indigoToDense[idx]);
                            indigoFree(a);
                        }
                        indigoFree(raIt);
                    }
                    indigoFree(r);
                    for (int u : rDense) {
                        for (int v : subGraph.atoms[u].neighbors) {
                            if (u < v && rDense.count(v)) allRingEdges.insert({u, v});
                        }
                    }
                }
                indigoFree(rIt);
            }
            auto isAromAtom = [&](int d) {
                int aromCnt = 0;
                for (int ord : subGraph.atoms[d].bondOrders) {
                    if (ord == 4) ++aromCnt;
                }
                return aromCnt >= 2;
            };
            auto hasEqualZTiedAromImineCarbon = [&](int cEp, int nEp) {
                std::vector<int> nonNHeavy;
                for (int nb : subGraph.atoms[cEp].neighbors) {
                    if (nb != nEp && subGraph.atoms[nb].z > 1) nonNHeavy.push_back(nb);
                }
                if (nonNHeavy.size() != 2) return false;
                if (subGraph.atoms[nonNHeavy[0]].z != subGraph.atoms[nonNHeavy[1]].z) return false;
                for (int nb : nonNHeavy) {
                    if (isAromAtom(nb)) return true;
                    for (int nn : subGraph.atoms[nb].neighbors) {
                        if (nn != cEp && isAromAtom(nn)) return true;
                    }
                }
                return false;
            };
            for (const auto &b : subGraph.bonds) {
                if (b.order != 2 || (b.stereo != INDIGO_CIS && b.stereo != INDIGO_TRANS)) continue;
                const int zU = subGraph.atoms[b.u].z;
                const int zV = subGraph.atoms[b.v].z;
                if (allRingEdges.count({std::min(b.u, b.v), std::max(b.u, b.v)})) continue;
                bool needsOverride = false;
                if (zU == 6 && zV == 6) {
                    auto hasTwoAromNeis = [&](int ep, int oth) {
                        int cnt = 0;
                        for (int nb : subGraph.atoms[ep].neighbors) {
                            if (nb != oth && isAromAtom(nb)) ++cnt;
                        }
                        return cnt == 2;
                    };
                    needsOverride = hasTwoAromNeis(b.u, b.v) || hasTwoAromNeis(b.v, b.u);
                } else if ((zU == 6 && zV == 7) || (zU == 7 && zV == 6)) {
                    const int cEp = (zU == 6) ? b.u : b.v;
                    const int nEp = (zU == 7) ? b.u : b.v;
                    needsOverride = hasEqualZTiedAromImineCarbon(cEp, nEp);
                }
                if (needsOverride) {
                    const int iu = subGraph.atoms[b.u].indigoIdx;
                    const int iv = subGraph.atoms[b.v].indigoIdx;
                    indigoOverrideBonds.insert({std::min(iu, iv), std::max(iu, iv)});
                }
            }
        }
        if (!indigoOverrideBonds.empty()) {
            const std::map<std::pair<int, int>, QChar> fb = computeFallbackBondCIP(sub);
            for (const auto &entry : fb) {
                if (!indigoOverrideBonds.count(entry.first)) continue;
                auto it1 = subIdxToMolIdx.find(entry.first.first);
                auto it2 = subIdxToMolIdx.find(entry.first.second);
                if (it1 != subIdxToMolIdx.end() && it2 != subIdxToMolIdx.end()) {
                    const int a1 = it1->second;
                    const int a2 = it2->second;
                    result[{std::min(a1, a2), std::max(a1, a2)}] = entry.second;
                }
            }
        }
        indigoFree(sub);
    }
    return result;
}
