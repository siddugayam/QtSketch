#include "BondStereoPerception.h"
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

namespace {

struct CipAtomInfo {
    int indigoIdx = -1;
    int z = 0;
    int isotope = 0;
    int implicitH = 0;
    int charge = 0;
    double x = 0.0;
    double y = 0.0;
    std::vector<int> neighbors;
    std::vector<int> bondOrders;
    int aromAvgZScaled = 0;
};

struct CipBondInfo {
    int u = -1;
    int v = -1;
    int order = 1;
    int stereo = 0;
};

struct CipMolGraph {
    std::vector<CipAtomInfo> atoms;
    std::vector<CipBondInfo> bonds;
    std::map<int, int> indigoToDense;
    std::vector<std::set<int>> smallRings;
    std::map<std::pair<int, int>, int> bondOrderMap;
    std::map<std::pair<int, int>, int> bondStereoMap;
};

static bool extractCipMolGraph(int mol, CipMolGraph &out, bool needCoords = true) {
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
            if (std::abs(info.x) > 1e-4 || std::abs(info.y) > 1e-4) {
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

    if (needCoords && !hasAnyCoords && out.atoms.size() >= 2) {
        bool hasStereogenicDoubleBond = false;
        for (const auto &b : out.bonds) {
            if (b.order != 2) continue;
            if (b.stereo != INDIGO_CIS && b.stereo != INDIGO_TRANS) continue;
            bool inSmall = false;
            for (const auto &r : out.smallRings) {
                if (r.count(b.u) && r.count(b.v)) { inSmall = true; break; }
            }
            if (!inSmall) {
                hasStereogenicDoubleBond = true;
                break;
            }
        }
        if (hasStereogenicDoubleBond) {
            int layoutClone = indigoClone(mol);
            if (layoutClone >= 0) {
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

struct SphereNode {
    int parentRank = 0;
    int zScaled = 0;
    int isotope = 0;
    int bondStereoRank = 0; // Rule 3: Z(2) > E(1) > none(0)
    int rule4bRank = 0;     // Rule 4b: like(2) > unlike(1) > achiral(0)
    int rule5Rank = 0;      // Rule 5: R/r(2) > S/s(1) > none(0)
    int isReal = 1;         // 1 for real expandable node, 0 for duplicate/virtual leaf
    int denseAtom = -1;
    int parentDense = -1;
    int assignedRank = 0;
    QChar inheritedRef = QChar();
    std::vector<int> path;  // Ancestor dense atoms along root-to-node path
};

struct StereoCompareOpts {
    bool useStereo = false;
    bool invertChirality = false;
    const std::map<int, QChar> *atomCip = nullptr;
    const std::map<std::pair<int, int>, QChar> *bondCip = nullptr;
};

using NodeKey = std::tuple<int, int, int, int, int, int>;

static NodeKey nodePriorityKey(
    const SphereNode &n, const StereoCompareOpts &opts)
{
    if (!opts.useStereo) {
        return {n.parentRank, -n.zScaled, -n.isotope, 0, 0, 0};
    }
    return {n.parentRank, -n.zScaled, -n.isotope,
            -n.bondStereoRank, -n.rule4bRank, -n.rule5Rank};
}

static SphereNode makeInitialSphereNode(
    const CipMolGraph &cg,
    int rootDense,
    int ligandDense, // -1 for implicit H
    int firstBondOrder,
    const StereoCompareOpts &opts)
{
    SphereNode node;
    node.parentRank = 0;
    if (ligandDense < 0) {
        node.zScaled = (cg.atoms[rootDense].implicitH > 0) ? 2 : 0; // implicit H: Z=1 (2), lone pair: Z=0 (0)
        node.isotope = 0;
        node.isReal = 0;
        return node;
    }
    const CipAtomInfo &info = cg.atoms[ligandDense];
    node.zScaled = 2 * info.z;
    node.isotope = info.isotope;
    node.isReal = 1;
    node.denseAtom = ligandDense;
    node.parentDense = rootDense;
    node.path = {rootDense, ligandDense};

    if (opts.useStereo) {
        if (firstBondOrder == 2 && opts.bondCip) {
            auto key = std::make_pair(std::min(rootDense, ligandDense), std::max(rootDense, ligandDense));
            auto bit = opts.bondCip->find(key);
            if (bit != opts.bondCip->end()) {
                node.bondStereoRank = (bit->second == QLatin1Char('Z')) ? 2 : 1;
            }
        }
        if (opts.atomCip) {
            auto ait = opts.atomCip->find(ligandDense);
            if (ait != opts.atomCip->end()) {
                QChar d = ait->second;
                if (opts.invertChirality) {
                    if (d == QLatin1Char('R')) d = QLatin1Char('S');
                    else if (d == QLatin1Char('S')) d = QLatin1Char('R');
                    else if (d == QLatin1Char('r')) d = QLatin1Char('s');
                    else if (d == QLatin1Char('s')) d = QLatin1Char('r');
                }
                const QChar upperD = d.toUpper();
                node.inheritedRef = upperD;
                node.rule4bRank = 2; // First stereocenter encountered is "like" itself
                node.rule5Rank = (upperD == QLatin1Char('R')) ? 2 : 1;
            }
        }
    }
    return node;
}

// IUPAC-2013 P-92.1.4.2.1: hypervalent P(=O), P(=S), S(=O), As(=O), Se(=O) double
// bonds represent semipolar/dative X+-O- / X+-S- bonds and are NOT expanded with
// duplicate atoms in the hierarchical CIP digraph.
static bool isDativeChalcogenDoubleBond(const CipMolGraph &cg, int a, int b, int order) {
    if (order != 2 || a < 0 || b < 0) return false;
    auto isHyperCenter = [&](int idx) {
        const auto &at = cg.atoms[idx];
        if (at.z != 15 && at.z != 16 && at.z != 33 && at.z != 34) return false;
        int boSum = at.implicitH;
        for (int bo : at.bondOrders) boSum += (bo == 4 ? 1 : bo);
        return (at.z == 15 || at.z == 33) ? (boSum >= 5) : (boSum >= 4);
    };
    auto isTerminalChalc = [&](int idx) {
        const auto &at = cg.atoms[idx];
        return (at.z == 8 || at.z == 16) && at.neighbors.size() == 1 && at.implicitH == 0;
    };
    return (isHyperCenter(a) && isTerminalChalc(b)) || (isHyperCenter(b) && isTerminalChalc(a));
}

static void expandSphereNode(
    const CipMolGraph &cg,
    const SphereNode &pNode,
    const StereoCompareOpts &opts,
    std::vector<SphereNode> &outChildren)
{
    if (!pNode.isReal || pNode.denseAtom < 0) return;
    const int u = pNode.denseAtom;
    const CipAtomInfo &uInfo = cg.atoms[u];

    auto makeDup = [&](int zSc, int iso) {
        SphereNode dup;
        dup.parentRank = pNode.assignedRank;
        dup.zScaled = zSc;
        dup.isotope = iso;
        dup.isReal = 0;
        dup.inheritedRef = pNode.inheritedRef;
        outChildren.push_back(std::move(dup));
    };

    for (size_t k = 0; k < uInfo.neighbors.size(); ++k) {
        const int v = uInfo.neighbors[k];
        const int order = uInfo.bondOrders[k];
        if (v == pNode.parentDense) {
            if ((order == 2 || order == 3) && !isDativeChalcogenDoubleBond(cg, u, v, order)) {
                for (int r = 0; r < order - 1; ++r) {
                    makeDup(2 * cg.atoms[v].z, cg.atoms[v].isotope);
                }
            }
            continue;
        }

        const bool inAncestors = std::find(pNode.path.begin(), pNode.path.end(), v) != pNode.path.end();
        if (order == 4) {
            if (inAncestors) {
                makeDup(2 * cg.atoms[v].z, cg.atoms[v].isotope);
            } else {
                SphereNode realChild;
                realChild.parentRank = pNode.assignedRank;
                realChild.zScaled = 2 * cg.atoms[v].z;
                realChild.isotope = cg.atoms[v].isotope;
                realChild.isReal = 1;
                realChild.denseAtom = v;
                realChild.parentDense = u;
                realChild.inheritedRef = pNode.inheritedRef;
                realChild.path = pNode.path;
                realChild.path.push_back(v);
                outChildren.push_back(std::move(realChild));
            }
        } else {
            const int effOrder = isDativeChalcogenDoubleBond(cg, u, v, order) ? 1 : order;
            const int dupCount = inAncestors ? effOrder : std::max(0, effOrder - 1);
            if (!inAncestors) {
                SphereNode realChild;
                realChild.parentRank = pNode.assignedRank;
                realChild.zScaled = 2 * cg.atoms[v].z;
                realChild.isotope = cg.atoms[v].isotope;
                realChild.isReal = 1;
                realChild.denseAtom = v;
                realChild.parentDense = u;
                realChild.inheritedRef = pNode.inheritedRef;
                realChild.path = pNode.path;
                realChild.path.push_back(v);
                outChildren.push_back(std::move(realChild));
            }
            for (int r = 0; r < dupCount; ++r) {
                makeDup(2 * cg.atoms[v].z, cg.atoms[v].isotope);
            }
        }
    }

    for (int hi = 0; hi < uInfo.implicitH; ++hi) {
        makeDup(2, 0);
    }

    if (uInfo.aromAvgZScaled > 0) {
        makeDup(uInfo.aromAvgZScaled, 0);
    }

    if (opts.useStereo) {
        for (size_t idx = outChildren.size(); idx > 0; --idx) {
            SphereNode &ch = outChildren[idx - 1];
            if (ch.parentRank != pNode.assignedRank || !ch.isReal || ch.denseAtom < 0) continue;
            const int v = ch.denseAtom;
            auto bKey = std::make_pair(std::min(u, v), std::max(u, v));
            if (opts.bondCip) {
                auto oIt = cg.bondOrderMap.find(bKey);
                if (oIt != cg.bondOrderMap.end() && oIt->second == 2) {
                    auto bIt = opts.bondCip->find(bKey);
                    if (bIt != opts.bondCip->end()) {
                        ch.bondStereoRank = (bIt->second == QLatin1Char('Z')) ? 2 : 1;
                    }
                }
            }
            if (opts.atomCip) {
                auto aIt = opts.atomCip->find(v);
                if (aIt != opts.atomCip->end()) {
                    QChar d = aIt->second;
                    if (opts.invertChirality) {
                        if (d == QLatin1Char('R')) d = QLatin1Char('S');
                        else if (d == QLatin1Char('S')) d = QLatin1Char('R');
                        else if (d == QLatin1Char('r')) d = QLatin1Char('s');
                        else if (d == QLatin1Char('s')) d = QLatin1Char('r');
                    }
                    const QChar upperD = d.toUpper();
                    if (ch.inheritedRef.isNull()) {
                        ch.inheritedRef = upperD;
                        ch.rule4bRank = 2;
                    } else {
                        ch.rule4bRank = (upperD == ch.inheritedRef) ? 2 : 1;
                    }
                    ch.rule5Rank = (upperD == QLatin1Char('R')) ? 2 : 1;
                }
            }
        }
    }
}

// Returns > 0 if ligandA has HIGHER CIP priority than ligandB,
// < 0 if ligandB has higher CIP priority, 0 if tied.
static int compareLigandsCIP(
    const CipMolGraph &cg,
    int rootDense,
    int ligandA,
    int firstOrderA,
    int ligandB,
    int firstOrderB,
    const StereoCompareOpts &opts)
{
    if (ligandA == ligandB) return 0;

    std::vector<SphereNode> curA{makeInitialSphereNode(cg, rootDense, ligandA, firstOrderA, opts)};
    std::vector<SphereNode> curB{makeInitialSphereNode(cg, rootDense, ligandB, firstOrderB, opts)};

    static constexpr int kMaxSpheres = 14;
    static constexpr size_t kMaxSphereNodes = 6144;

    auto childVecCompare = [](const std::vector<NodeKey> &va, const std::vector<NodeKey> &vb) -> int {
        const size_t n = std::min(va.size(), vb.size());
        for (size_t k = 0; k < n; ++k) {
            if (va[k] != vb[k]) return (va[k] < vb[k]) ? -1 : 1;
        }
        if (va.size() != vb.size()) return (va.size() > vb.size()) ? -1 : 1;
        return 0;
    };

    struct ParentPack {
        SphereNode node;
        NodeKey key;
        std::vector<SphereNode> children;
        std::vector<NodeKey> childKeys;
    };

    auto buildPacks = [&](std::vector<SphereNode> &cur, std::vector<ParentPack> &packs) -> bool {
        packs.clear();
        packs.reserve(cur.size());
        size_t totalChildren = 0;
        for (auto &n : cur) {
            ParentPack pack;
            pack.node = std::move(n);
            pack.key = nodePriorityKey(pack.node, opts);
            expandSphereNode(cg, pack.node, opts, pack.children);
            totalChildren += pack.children.size();
            if (totalChildren > kMaxSphereNodes) return false;
            std::sort(pack.children.begin(), pack.children.end(), [&](const SphereNode &a, const SphereNode &b) {
                return nodePriorityKey(a, opts) < nodePriorityKey(b, opts);
            });
            pack.childKeys.reserve(pack.children.size());
            for (const auto &ch : pack.children) {
                pack.childKeys.push_back(nodePriorityKey(ch, opts));
            }
            packs.push_back(std::move(pack));
        }
        std::sort(packs.begin(), packs.end(), [&](const ParentPack &a, const ParentPack &b) {
            if (a.key != b.key) return a.key < b.key;
            return childVecCompare(a.childKeys, b.childKeys) < 0;
        });
        return true;
    };

    for (int depth = 0; depth < kMaxSpheres; ++depth) {
        std::vector<ParentPack> packsA, packsB;
        if (!buildPacks(curA, packsA) || !buildPacks(curB, packsB)) {
            return 0;
        }

        const size_t minN = std::min(packsA.size(), packsB.size());
        for (size_t i = 0; i < minN; ++i) {
            if (packsA[i].key != packsB[i].key) {
                return (packsA[i].key < packsB[i].key) ? 1 : -1;
            }
        }
        if (packsA.size() != packsB.size()) {
            return (packsA.size() > packsB.size()) ? 1 : -1;
        }
        for (size_t i = 0; i < minN; ++i) {
            const int c = childVecCompare(packsA[i].childKeys, packsB[i].childKeys);
            if (c != 0) {
                return (c < 0) ? 1 : -1;
            }
        }

        int nextRank = 0;
        std::vector<SphereNode> nxtA, nxtB;
        for (size_t i = 0; i < packsA.size(); ++i) {
            if (i > 0 && (packsA[i].key != packsA[i - 1].key ||
                          packsA[i].childKeys != packsA[i - 1].childKeys)) {
                nextRank++;
            }
            for (auto &ch : packsA[i].children) {
                ch.parentRank = nextRank;
                nxtA.push_back(std::move(ch));
            }
            for (auto &ch : packsB[i].children) {
                ch.parentRank = nextRank;
                nxtB.push_back(std::move(ch));
            }
        }
        if (nxtA.empty() && nxtB.empty()) return 0;

        curA = std::move(nxtA);
        curB = std::move(nxtB);
    }
    return 0;
}

static int bondOrderBetween(const CipMolGraph &cg, int u, int v) {
    if (u < 0 || v < 0) return 0;
    auto it = cg.bondOrderMap.find({std::min(u, v), std::max(u, v)});
    return (it != cg.bondOrderMap.end()) ? it->second : 0;
}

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
    if (dx * dx + dy * dy < 1e-12) return QChar();
    const double sideU = dx * (cg.atoms[uHi].y - cg.atoms[u].y) - dy * (cg.atoms[uHi].x - cg.atoms[u].x);
    const double sideV = dx * (cg.atoms[vHi].y - cg.atoms[v].y) - dy * (cg.atoms[vHi].x - cg.atoms[v].x);
    if (std::abs(sideU) < 1e-6 || std::abs(sideV) < 1e-6) return QChar();
    return (sideU * sideV > 0.0) ? QLatin1Char('Z') : QLatin1Char('E');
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
            int ord[4] = {0, 1, 2, 3};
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
            int ord[4] = {0, 1, 2, 3};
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
    std::map<std::pair<int, int>, QChar> bonds;
    if (mol >= 0) {
        runFallbackCipPerception(mol, atoms, bonds);
    }
    return atoms;
}

std::map<std::pair<int,int>, QChar> computeFallbackBondCIP(int mol) {
    std::map<int, QChar> atoms;
    std::map<std::pair<int, int>, QChar> bonds;
    if (mol >= 0) {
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

// Compute E/Z CIP bond descriptors component-by-component so cross-component
// S-groups (which cause indigoJson(mol) to merge disconnected components into
// a single KET "molecule" node) never drop or shift bond atom indices.
std::map<std::pair<int,int>, QChar> computeIndigoBondCIP(int mol) {
    std::map<std::pair<int,int>, QChar> result;
    if (mol < 0) return result;
    bool hasMarkedBondStereo = false;
    {
        const int bIter = indigoIterateBonds(mol);
        if (bIter >= 0) {
            for (int b = indigoNext(bIter); b > 0; b = indigoNext(bIter)) {
                const int st = indigoBondStereo(b);
                indigoFree(b);
                if (st == INDIGO_CIS || st == INDIGO_TRANS) {
                    hasMarkedBondStereo = true;
                    break;
                }
            }
            indigoFree(bIter);
        }
    }
    if (!hasMarkedBondStereo) return result;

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

        const int cipRc = indigoAddCIPStereoDescriptors(sub);
        if (cipRc < 0) {
            const std::map<std::pair<int, int>, QChar> fb = computeFallbackBondCIP(sub);
            for (const auto &entry : fb) {
                const int l1 = entry.first.first;
                const int l2 = entry.first.second;
                if (l1 >= 0 && l2 >= 0 && l1 < compAtoms.size() && l2 < compAtoms.size()) {
                    const int a1 = compAtoms.at(l1);
                    const int a2 = compAtoms.at(l2);
                    result[{std::min(a1, a2), std::max(a1, a2)}] = entry.second;
                }
            }
            indigoSetOptionBool("json-saving-add-stereo-desc", prevOpt);
            indigoFree(sub);
            continue;
        }

        indigoSetOptionBool("json-saving-add-stereo-desc", 1);
        const char* ketStr = indigoJson(sub);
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

        // Override Indigo's buggy aromatic duplicate-atom CIP assignment on exocyclic C=C
        // bonds bearing two aromatic neighbors at one terminus (e.g. thioxanthene/dibenzo[b,e]thiepin derivatives).
        CipMolGraph subGraph;
        std::set<std::pair<int, int>> biAromExocyclicBonds;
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
            for (const auto &b : subGraph.bonds) {
                if (b.order != 2 || (b.stereo != INDIGO_CIS && b.stereo != INDIGO_TRANS)) continue;
                if (subGraph.atoms[b.u].z != 6 || subGraph.atoms[b.v].z != 6) continue;
                if (allRingEdges.count({std::min(b.u, b.v), std::max(b.u, b.v)})) continue;
                auto hasTwoAromNeis = [&](int ep, int oth) {
                    int cnt = 0;
                    for (int nb : subGraph.atoms[ep].neighbors) {
                        if (nb != oth && isAromAtom(nb)) ++cnt;
                    }
                    return cnt == 2;
                };
                if (hasTwoAromNeis(b.u, b.v) || hasTwoAromNeis(b.v, b.u)) {
                    const int iu = subGraph.atoms[b.u].indigoIdx;
                    const int iv = subGraph.atoms[b.v].indigoIdx;
                    biAromExocyclicBonds.insert({std::min(iu, iv), std::max(iu, iv)});
                }
            }
        }
        if (!biAromExocyclicBonds.empty()) {
            const std::map<std::pair<int, int>, QChar> fb = computeFallbackBondCIP(sub);
            for (const auto &entry : fb) {
                if (!biAromExocyclicBonds.count(entry.first)) continue;
                const int l1 = entry.first.first;
                const int l2 = entry.first.second;
                if (l1 >= 0 && l2 >= 0 && l1 < compAtoms.size() && l2 < compAtoms.size()) {
                    const int a1 = compAtoms.at(l1);
                    const int a2 = compAtoms.at(l2);
                    result[{std::min(a1, a2), std::max(a1, a2)}] = entry.second;
                }
            }
        }
        indigoFree(sub);
    }
    return result;
}
