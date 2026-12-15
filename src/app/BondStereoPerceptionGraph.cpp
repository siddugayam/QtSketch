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

namespace {

static int effectiveMassMilli(int z, int isotope) {
    if (z <= 0) return 0;
    if (isotope > 0) return isotope * 1000;
    switch (z) {
        case 1: return 1008;
        case 5: return 10810;
        case 6: return 12011;
        case 7: return 14007;
        case 8: return 15999;
        case 9: return 18998;
        case 14: return 28085;
        case 15: return 30974;
        case 16: return 32060;
        case 17: return 35450;
        case 33: return 74922;
        case 34: return 78971;
        case 35: return 79904;
        case 53: return 126904;
        default: return z * 2000;
    }
}

struct SphereNode {
    int parentRank = 0;
    int zScaled = 0;
    int massMilli = 0;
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



enum class CipRuleStage {
    Rule1_Constitutional,
    Rule2_Isotope,
    Rule3_EZ,
    Rule4_LikeUnlike,
    Rule5_RS
};

using NodeKey = std::tuple<int, int, int, int, int, int>;

static NodeKey nodePriorityKey(
    const SphereNode &n, CipRuleStage stage)
{
    switch (stage) {
        case CipRuleStage::Rule1_Constitutional:
            return {n.parentRank, -n.zScaled, 0, 0, 0, 0};
        case CipRuleStage::Rule2_Isotope:
            return {n.parentRank, -n.zScaled, -n.massMilli, 0, 0, 0};
        case CipRuleStage::Rule3_EZ:
            return {n.parentRank, -n.zScaled, -n.massMilli, -n.bondStereoRank, 0, 0};
        case CipRuleStage::Rule4_LikeUnlike:
            return {n.parentRank, -n.zScaled, -n.massMilli, -n.bondStereoRank, -n.rule4bRank, 0};
        case CipRuleStage::Rule5_RS:
            return {n.parentRank, -n.zScaled, -n.massMilli, -n.bondStereoRank, -n.rule4bRank, -n.rule5Rank};
    }
    return {n.parentRank, -n.zScaled, 0, 0, 0, 0};
}

static SphereNode makeInitialSphereNode(
    const CipMolGraph &cg,
    int rootDense,
    int ligandDense, // -1 for implicit H
    int firstBondOrder,
    const StereoCompareOpts &opts,
    bool applyStereo)
{
    SphereNode node;
    node.parentRank = 0;
    if (ligandDense < 0) {
        const int hZ = (cg.atoms[rootDense].implicitH > 0) ? 1 : 0;
        node.zScaled = 2 * hZ; // implicit H: Z=1 (2), lone pair: Z=0 (0)
        node.massMilli = effectiveMassMilli(hZ, 0);
        node.isReal = 0;
        return node;
    }
    const CipAtomInfo &info = cg.atoms[ligandDense];
    node.zScaled = 2 * info.z;
    node.massMilli = effectiveMassMilli(info.z, info.isotope);
    node.isReal = 1;
    node.denseAtom = ligandDense;
    node.parentDense = rootDense;
    node.path = {rootDense, ligandDense};

    if (applyStereo && opts.useStereo) {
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
                }
                const bool isChiralRS = (d == QLatin1Char('R') || d == QLatin1Char('S'));
                if (isChiralRS) {
                    node.inheritedRef = d;
                    node.rule4bRank = 2; // First stereocenter encountered is "like" itself
                }
                node.rule5Rank = (d == QLatin1Char('R') || d == QLatin1Char('r')) ? 2 : 1;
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
    bool applyStereo,
    std::vector<SphereNode> &outChildren)
{
    if (!pNode.isReal || pNode.denseAtom < 0) return;
    const int u = pNode.denseAtom;
    const CipAtomInfo &uInfo = cg.atoms[u];

    auto makeDup = [&](int zSc, int iso) {
        SphereNode dup;
        dup.parentRank = pNode.assignedRank;
        dup.zScaled = zSc;
        dup.massMilli = effectiveMassMilli(zSc / 2, iso);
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
                realChild.massMilli = effectiveMassMilli(cg.atoms[v].z, cg.atoms[v].isotope);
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
                realChild.massMilli = effectiveMassMilli(cg.atoms[v].z, cg.atoms[v].isotope);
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

    if (applyStereo && opts.useStereo) {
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
                    }
                    const bool isChiralRS = (d == QLatin1Char('R') || d == QLatin1Char('S'));
                    if (isChiralRS) {
                        if (ch.inheritedRef.isNull()) {
                            ch.inheritedRef = d;
                            ch.rule4bRank = 2;
                        } else {
                            ch.rule4bRank = (d == ch.inheritedRef) ? 2 : 1;
                        }
                    }
                    ch.rule5Rank = (d == QLatin1Char('R') || d == QLatin1Char('r')) ? 2 : 1;
                }
            }
        }
    }
}

// Returns > 0 if ligandA has HIGHER CIP priority than ligandB,
// < 0 if ligandB has higher CIP priority, 0 if tied, for a single CIP rule stage.
static int compareLigandsCIPStage(
    const CipMolGraph &cg,
    int rootDense,
    int ligandA,
    int firstOrderA,
    int ligandB,
    int firstOrderB,
    const StereoCompareOpts &opts,
    CipRuleStage stage)
{
    if (ligandA == ligandB) return 0;

    const bool applyStereo = (stage == CipRuleStage::Rule3_EZ ||
                              stage == CipRuleStage::Rule4_LikeUnlike ||
                              stage == CipRuleStage::Rule5_RS);

    std::vector<SphereNode> curA{makeInitialSphereNode(cg, rootDense, ligandA, firstOrderA, opts, applyStereo)};
    std::vector<SphereNode> curB{makeInitialSphereNode(cg, rootDense, ligandB, firstOrderB, opts, applyStereo)};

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
            pack.key = nodePriorityKey(pack.node, stage);
            expandSphereNode(cg, pack.node, opts, applyStereo, pack.children);
            totalChildren += pack.children.size();
            if (totalChildren > kMaxSphereNodes) return false;
            std::sort(pack.children.begin(), pack.children.end(), [&](const SphereNode &a, const SphereNode &b) {
                return nodePriorityKey(a, stage) < nodePriorityKey(b, stage);
            });
            pack.childKeys.reserve(pack.children.size());
            for (const auto &ch : pack.children) {
                pack.childKeys.push_back(nodePriorityKey(ch, stage));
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

} // namespace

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

int compareLigandsCIP(
    const CipMolGraph &cg,
    int rootDense,
    int ligandA,
    int firstOrderA,
    int ligandB,
    int firstOrderB,
    const StereoCompareOpts &opts)
{
    if (ligandA == ligandB) return 0;
    int cmp = compareLigandsCIPStage(cg, rootDense, ligandA, firstOrderA, ligandB, firstOrderB,
                                     opts, CipRuleStage::Rule1_Constitutional);
    if (cmp != 0) return cmp;
    cmp = compareLigandsCIPStage(cg, rootDense, ligandA, firstOrderA, ligandB, firstOrderB,
                                 opts, CipRuleStage::Rule2_Isotope);
    if (cmp != 0 || !opts.useStereo) return cmp;
    cmp = compareLigandsCIPStage(cg, rootDense, ligandA, firstOrderA, ligandB, firstOrderB,
                                 opts, CipRuleStage::Rule3_EZ);
    if (cmp != 0) return cmp;
    cmp = compareLigandsCIPStage(cg, rootDense, ligandA, firstOrderA, ligandB, firstOrderB,
                                 opts, CipRuleStage::Rule4_LikeUnlike);
    if (cmp != 0) return cmp;
    return compareLigandsCIPStage(cg, rootDense, ligandA, firstOrderA, ligandB, firstOrderB,
                                  opts, CipRuleStage::Rule5_RS);
}

int bondOrderBetween(const CipMolGraph &cg, int u, int v) {
    if (u < 0 || v < 0) return 0;
    auto it = cg.bondOrderMap.find({std::min(u, v), std::max(u, v)});
    return (it != cg.bondOrderMap.end()) ? it->second : 0;
}

} // namespace bond_stereo_internal
