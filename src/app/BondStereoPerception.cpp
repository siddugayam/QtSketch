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

namespace bond_stereo_internal {

bool extractCipMolGraph(int mol, CipMolGraph &out) {
    if (mol < 0) return false;
    int aIter = indigoIterateAtoms(mol);
    if (aIter < 0) return false;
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

    return true;
}

} // namespace bond_stereo_internal

using namespace bond_stereo_internal;

static bool scanMarkedStereoBonds(int mol, bool &outHasMarked) {
    outHasMarked = false;
    if (mol < 0) return false;
    const int bIter = indigoIterateBonds(mol);
    if (bIter < 0) return false;
    int b = 0;
    while ((b = indigoNext(bIter)) > 0) {
        const int st = indigoBondStereo(b);
        indigoFree(b);
        if (st < 0) {
            indigoFree(bIter);
            return false;
        }
        if (st == INDIGO_CIS || st == INDIGO_TRANS) {
            outHasMarked = true;
        }
    }
    indigoFree(bIter);
    return b == 0;
}

static bool extractNativeComponentBondCIP(
    int sub,
    const QList<int> &compAtoms,
    int prevOpt,
    std::map<std::pair<int, int>, QChar> &result)
{
    const int work = indigoClone(sub);
    if (work < 0) return false;
    indigoDearomatize(work);
    const int cipRc = addCipDescriptorsBounded(work);
    if (cipRc < 0) {
        indigoFree(work);
        indigoSetOptionBool("json-saving-add-stereo-desc", prevOpt);
        return false;
    }

    indigoSetOptionBool("json-saving-add-stereo-desc", 1);
    const char *ketStr = indigoJson(work);
    if (!ketStr) {
        indigoFree(work);
        indigoSetOptionBool("json-saving-add-stereo-desc", prevOpt);
        return false;
    }
    const QByteArray ketBytes(ketStr);
    indigoFree(work);
    indigoSetOptionBool("json-saving-add-stereo-desc", prevOpt);
    if (ketBytes.isEmpty()) return false;

    QJsonParseError parseErr;
    const QJsonDocument doc = QJsonDocument::fromJson(ketBytes, &parseErr);
    if (parseErr.error != QJsonParseError::NoError || !doc.isObject()) return false;

    const QJsonObject ketRoot = doc.object();
    const QJsonArray nodes = ketRoot.value("root").toObject().value("nodes").toArray();
    bool foundMolNode = false;
    for (const QJsonValue &nodeVal : nodes) {
        const QString ref = nodeVal.toObject().value("$ref").toString();
        const QJsonObject molObj = ketRoot.value(ref).toObject();
        if (molObj.value("type").toString() != QLatin1String("molecule")) continue;
        if (molObj.value("atoms").toArray().size() != compAtoms.size()) continue;
        foundMolNode = true;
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
    return foundMolNode;
}

bool computeNativeIndigoBondCIP(int mol, std::map<std::pair<int, int>, QChar> &outBonds) {
    outBonds.clear();
    bool hasMarked = false;
    if (!scanMarkedStereoBonds(mol, hasMarked)) return false;
    if (!hasMarked) return true;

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
}

// Compute E/Z CIP bond descriptors component-by-component so cross-component
// S-groups (which cause indigoJson(mol) to merge disconnected components into
// a single KET "molecule" node) never drop or shift bond atom indices.
std::map<std::pair<int,int>, QChar> computeIndigoBondCIP(int mol) {
    std::map<std::pair<int,int>, QChar> result;
    bool hasMarked = false;
    if (!scanMarkedStereoBonds(mol, hasMarked) || !hasMarked) return result;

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
        if (extractCipMolGraph(sub, subGraph)) {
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
