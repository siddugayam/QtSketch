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
    static constexpr int kStandardMassMilli[119] = {
        0,
        1008,   4003,   6940,   9012,   10810,  12011,  14007,  15999,  18998,  20180,
        22990,  24305,  26982,  28085,  30974,  32060,  35450,  39948,  39098,  40078,
        44956,  47867,  50942,  51996,  54938,  55845,  58933,  58693,  63546,  65380,
        69723,  72630,  74922,  78971,  79904,  83798,  85468,  87620,  88906,  91224,
        92906,  95950,  98000,  101070, 102906, 106420, 107868, 112414, 114818, 118710,
        121760, 127600, 126904, 131293, 132905, 137327, 138905, 140116, 140908, 144242,
        145000, 150360, 151964, 157250, 158925, 162500, 164930, 167259, 168934, 173045,
        174967, 178490, 180948, 183840, 186207, 190230, 192217, 195084, 196967, 200592,
        204380, 207200, 208980, 209000, 210000, 222000, 223000, 226000, 227000, 232038,
        231036, 238029, 237000, 244000, 243000, 247000, 247000, 251000, 252000, 257000,
        258000, 259000, 266000, 267000, 268000, 269000, 270000, 277000, 278000, 281000,
        282000, 285000, 286000, 289000, 290000, 293000, 294000, 294000
    };
    return (z <= 118) ? kStandardMassMilli[z] : (z * 2500);
}

struct SphereNode {
    int parentRank = 0;
    int zScaled = 0;
    int massMilli = 0;
    int bondStereoRank = 0; // Rule 3: Z(2) > E(1) > none(0)
    int rule4bRank = 0;     // Rule 4b: like(2) > unlike(1) > achiral(0)
    int rule5Rank = 0;      // Rule 5: R/r(2) > S/s(1) > none(0)
    int isReal = 1;         // 1 for real expandable node, 0 for duplicate/virtual leaf
    int dupRootDist = 1000000; // Distance of duplicate's original atom from root (CIP Rule 1b)
    int denseAtom = -1;
    int parentDense = -1;
    int assignedRank = 0;
    QChar inheritedRef = QChar();
    std::vector<int> path;  // Ancestor dense atoms along root-to-node path
};

enum class CipRuleStage {
    Rule1_Constitutional,
    Rule1b_RootDistance,
    Rule2_Isotope,
    Rule3_EZ,
    Rule4_LikeUnlike,
    Rule5_RS
};

using NodeKey = std::tuple<int, int, int, int, int, int, int>;

static NodeKey nodePriorityKey(
    const SphereNode &n, CipRuleStage stage)
{
    switch (stage) {
        case CipRuleStage::Rule1_Constitutional:
            return {n.parentRank, -n.zScaled, 0, 0, 0, 0, 0};
        case CipRuleStage::Rule1b_RootDistance:
            return {n.parentRank, -n.zScaled, n.dupRootDist, 0, 0, 0, 0};
        case CipRuleStage::Rule2_Isotope:
            return {n.parentRank, -n.zScaled, n.dupRootDist, -n.massMilli, 0, 0, 0};
        case CipRuleStage::Rule3_EZ:
            return {n.parentRank, -n.zScaled, n.dupRootDist, -n.massMilli, -n.bondStereoRank, 0, 0};
        case CipRuleStage::Rule4_LikeUnlike:
            return {n.parentRank, -n.zScaled, n.dupRootDist, -n.massMilli, -n.bondStereoRank, -n.rule4bRank, 0};
        case CipRuleStage::Rule5_RS:
            return {n.parentRank, -n.zScaled, n.dupRootDist, -n.massMilli, -n.bondStereoRank, -n.rule4bRank, -n.rule5Rank};
    }
    return {n.parentRank, -n.zScaled, 0, 0, 0, 0, 0};
}

static QChar invertCipAtomDesc(QChar d) {
    if (d == QLatin1Char('R')) return QLatin1Char('S');
    if (d == QLatin1Char('S')) return QLatin1Char('R');
    return d;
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
        node.dupRootDist = 1;
        return node;
    }
    const CipAtomInfo &info = cg.atoms[ligandDense];
    node.zScaled = 2 * info.z;
    node.massMilli = effectiveMassMilli(info.z, info.isotope);
    node.isReal = 1;
    node.dupRootDist = 1;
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
                if (opts.invertChirality) d = invertCipAtomDesc(d);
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

    auto ancestorDist = [&](int v) -> int {
        auto it = std::find(pNode.path.begin(), pNode.path.end(), v);
        return (it != pNode.path.end())
            ? static_cast<int>(std::distance(pNode.path.begin(), it))
            : static_cast<int>(pNode.path.size());
    };
    auto makeDup = [&](int zSc, int iso, int rootDist = 1000000) {
        SphereNode dup;
        dup.parentRank = pNode.assignedRank;
        dup.zScaled = zSc;
        dup.massMilli = effectiveMassMilli(zSc / 2, iso);
        dup.isReal = 0;
        dup.dupRootDist = rootDist;
        dup.inheritedRef = pNode.inheritedRef;
        outChildren.push_back(std::move(dup));
    };

    const int childDist = static_cast<int>(pNode.path.size());
    for (size_t k = 0; k < uInfo.neighbors.size(); ++k) {
        const int v = uInfo.neighbors[k];
        const int order = uInfo.bondOrders[k];
        if (v == pNode.parentDense) {
            if ((order == 2 || order == 3) && !isDativeChalcogenDoubleBond(cg, u, v, order)) {
                const int d = ancestorDist(v);
                for (int r = 0; r < order - 1; ++r) {
                    makeDup(2 * cg.atoms[v].z, cg.atoms[v].isotope, d);
                }
            }
            continue;
        }

        const bool inAncestors = std::find(pNode.path.begin(), pNode.path.end(), v) != pNode.path.end();
        if (order == 4) {
            if (inAncestors) {
                makeDup(2 * cg.atoms[v].z, cg.atoms[v].isotope, ancestorDist(v));
            } else {
                SphereNode realChild;
                realChild.parentRank = pNode.assignedRank;
                realChild.zScaled = 2 * cg.atoms[v].z;
                realChild.massMilli = effectiveMassMilli(cg.atoms[v].z, cg.atoms[v].isotope);
                realChild.isReal = 1;
                realChild.dupRootDist = childDist;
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
                realChild.dupRootDist = childDist;
                realChild.denseAtom = v;
                realChild.parentDense = u;
                realChild.inheritedRef = pNode.inheritedRef;
                realChild.path = pNode.path;
                realChild.path.push_back(v);
                outChildren.push_back(std::move(realChild));
            }
            const int dupDist = inAncestors ? ancestorDist(v) : childDist;
            for (int r = 0; r < dupCount; ++r) {
                makeDup(2 * cg.atoms[v].z, cg.atoms[v].isotope, dupDist);
            }
        }
    }

    for (int hi = 0; hi < uInfo.implicitH; ++hi) {
        makeDup(2, 0, childDist);
    }

    if (uInfo.aromAvgZScaled > 0) {
        makeDup(uInfo.aromAvgZScaled, 0, childDist);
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
                    if (opts.invertChirality) d = invertCipAtomDesc(d);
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

struct LigandPairQuery {
    int rootDense = -1;
    int ligandA = -1;
    int firstOrderA = 1;
    int ligandB = -1;
    int firstOrderB = 1;
};

static int compareSphereRootsStage(
    const CipMolGraph &cg,
    SphereNode rootA,
    SphereNode rootB,
    const StereoCompareOpts &opts,
    CipRuleStage stage,
    bool &outTruncated)
{
    outTruncated = false;
    const bool applyStereo = (stage == CipRuleStage::Rule3_EZ ||
                              stage == CipRuleStage::Rule4_LikeUnlike ||
                              stage == CipRuleStage::Rule5_RS);

    std::vector<SphereNode> curA{std::move(rootA)};
    std::vector<SphereNode> curB{std::move(rootB)};

    static constexpr int kMaxSpheres = 24;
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

    auto packCompare = [&](const ParentPack &a, const ParentPack &b) -> int {
        if (stage != CipRuleStage::Rule1_Constitutional &&
            a.node.parentRank == b.node.parentRank &&
            a.node.zScaled == b.node.zScaled &&
            (a.node.isReal || b.node.isReal)) {
            SphereNode ra = a.node, rb = b.node;
            ra.parentRank = 0;
            rb.parentRank = 0;
            bool subTrunc = false;
            const int r1 = compareSphereRootsStage(
                cg, std::move(ra), std::move(rb), opts, CipRuleStage::Rule1_Constitutional, subTrunc);
            if (r1 != 0) return (r1 > 0) ? -1 : 1;
        }
        if (a.key != b.key) return (a.key < b.key) ? -1 : 1;
        return childVecCompare(a.childKeys, b.childKeys);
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
            return packCompare(a, b) < 0;
        });
        return true;
    };

    for (int depth = 0; depth < kMaxSpheres; ++depth) {
        std::vector<ParentPack> packsA, packsB;
        if (!buildPacks(curA, packsA) || !buildPacks(curB, packsB)) {
            outTruncated = true;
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
        if (stage != CipRuleStage::Rule1_Constitutional) {
            for (size_t i = 0; i < minN; ++i) {
                const int c1 = packCompare(packsA[i], packsB[i]);
                if (c1 != 0) return (c1 < 0) ? 1 : -1;
            }
        }

        int nextRank = 0;
        std::vector<SphereNode> nxtA, nxtB;
        for (size_t i = 0; i < packsA.size(); ++i) {
            if (i > 0 && packCompare(packsA[i - 1], packsA[i]) != 0) {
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
    outTruncated = true;
    return 0;
}

// Returns > 0 if ligandA has HIGHER CIP priority than ligandB,
// < 0 if ligandB has higher CIP priority, 0 if tied, for a single CIP rule stage.
static int compareLigandsCIPStage(
    const CipMolGraph &cg,
    const LigandPairQuery &q,
    const StereoCompareOpts &opts,
    CipRuleStage stage,
    bool &outTruncated)
{
    if (q.ligandA == q.ligandB) { outTruncated = false; return 0; }
    const bool applyStereo = (stage == CipRuleStage::Rule3_EZ ||
                              stage == CipRuleStage::Rule4_LikeUnlike ||
                              stage == CipRuleStage::Rule5_RS);
    return compareSphereRootsStage(
        cg,
        makeInitialSphereNode(cg, q.rootDense, q.ligandA, q.firstOrderA, opts, applyStereo),
        makeInitialSphereNode(cg, q.rootDense, q.ligandB, q.firstOrderB, opts, applyStereo),
        opts, stage, outTruncated);
}

} // namespace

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
    const LigandPairQuery q{rootDense, ligandA, firstOrderA, ligandB, firstOrderB};
    bool truncated = false;
    const CipRuleStage baseStages[] = {
        CipRuleStage::Rule1_Constitutional,
        CipRuleStage::Rule1b_RootDistance,
        CipRuleStage::Rule2_Isotope,
    };
    for (CipRuleStage st : baseStages) {
        int cmp = compareLigandsCIPStage(cg, q, opts, st, truncated);
        if (cmp != 0 || truncated) return cmp;
    }
    if (!opts.useStereo) return 0;
    const CipRuleStage stereoStages[] = {
        CipRuleStage::Rule3_EZ,
        CipRuleStage::Rule4_LikeUnlike,
        CipRuleStage::Rule5_RS,
    };
    for (CipRuleStage st : stereoStages) {
        int cmp = compareLigandsCIPStage(cg, q, opts, st, truncated);
        if (cmp != 0 || truncated) return cmp;
    }
    return 0;
}

int bondOrderBetween(const CipMolGraph &cg, int u, int v) {
    if (u < 0 || v < 0) return 0;
    auto it = cg.bondOrderMap.find({std::min(u, v), std::max(u, v)});
    return (it != cg.bondOrderMap.end()) ? it->second : 0;
}

} // namespace bond_stereo_internal
