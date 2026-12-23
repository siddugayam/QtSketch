#include "IupacCoreInternal.h"
#include "NameAssembly.h"

namespace iupac_core {

// === Phase 54 helpers (P-44.1.1 chain-as-parent, generalized) ===

// principalGroupSuffix: builds the principal-characteristic-group suffix for an
// acyclic chain parent, for any GroupType the pure-acyclic path already names.
// Extracted verbatim from the suffix-assembly block of the acyclic path (the
// `if (winningType != GroupType::NONE)` block) so the Phase 54 chain-as-parent
// case reuses the EXACT same per-class strings instead of a divergent copy.
// `acylHalideHalogenZ` is only consulted for ACYL_HALIDE (atomic numbers
// 9/17/35/53, plus pseudohalide codes -11 azide, -12 isocyanate, -13 isothiocyanate).
// Returns "" for PHOSPHINE / BORONIC_ACID (named by separate early-return logic
// in the acyclic path) and leaves ESTER's alkyl prefix to that caller.
bool iupacIsPrincipalHalideGroup(GroupType gt)
{
    return gt == GroupType::ACYL_HALIDE || gt == GroupType::SULFONYL_HALIDE ||
           gt == GroupType::SULFINYL_HALIDE || gt == GroupType::PHOSPHONIC_DIHALIDE ||
           gt == GroupType::ARSONIC_DIHALIDE;
}

QString iupacAcylHalideSuffixWord(int z)
{
    if (z == -11) return QStringLiteral("azide");
    if (z == -12) return QStringLiteral("isocyanate");
    if (z == -13) return QStringLiteral("isothiocyanate");
    return halogenSuffixWord(z);
}

bool iupacResolveUniformHalideMapZ(const std::set<int> &principalCarbons,
                                   const std::map<int, int> &halMap, int &outZ)
{
    outZ = -1;
    for (int pc : principalCarbons) {
        const auto it = halMap.find(pc);
        if (it == halMap.end() || (outZ != -1 && outZ != it->second)) { outZ = -1; return false; }
        outZ = it->second;
    }
    return outZ != -1;
}

static bool isHalogenAtomicNum(int z) { return z == 9 || z == 17 || z == 35 || z == 53; }

static int resolveSingleCenterHalideZ(const Graph &g, int pc, int targetCenterZ, int needDblO, int needHal)
{
    const size_t needDeg = static_cast<size_t>(1 + needDblO + needHal);
    int pcHalZ = -1;
    for (size_t i = 0; i < g.nodes[pc].neighbors.size(); ++i) {
        const int nei = g.nodes[pc].neighbors[i];
        const auto &cn = g.nodes[nei];
        if (cn.atomicNumber != targetCenterZ || g.nodes[pc].bondOrders[i] != 1 || cn.neighbors.size() != needDeg) continue;
        int dblO = 0, halCnt = 0, hZ = -1;
        bool centerOk = true;
        for (size_t j = 0; j < cn.neighbors.size(); ++j) {
            const int cNei = cn.neighbors[j];
            if (cNei == pc) continue;
            const int cZ = g.nodes[cNei].atomicNumber, cBo = cn.bondOrders[j];
            if (cZ == 8 && cBo == 2 && g.nodes[cNei].neighbors.size() == 1) ++dblO;
            else if (isHalogenAtomicNum(cZ) && cBo == 1 && g.nodes[cNei].neighbors.size() == 1 &&
                     (hZ == -1 || hZ == cZ)) { hZ = cZ; ++halCnt; }
            else { centerOk = false; break; }
        }
        if (centerOk && dblO == needDblO && halCnt == needHal && hZ != -1) {
            if (pcHalZ != -1 && pcHalZ != hZ) return -1;
            pcHalZ = hZ;
        }
    }
    return pcHalZ;
}

int iupacResolvePrincipalHalideGroupZ(const Graph &g, GroupType winningType,
                                      const std::set<int> &principalCarbons,
                                      const std::map<int, int> *acylHalideHalogen)
{
    if (!iupacIsPrincipalHalideGroup(winningType) || principalCarbons.empty()) return -1;
    int uniformZ = -1;
    for (int pc : principalCarbons) {
        if (pc < 0 || pc >= static_cast<int>(g.nodes.size())) return -1;
        int pcHalZ = -1;
        if (winningType == GroupType::ACYL_HALIDE) {
            if (acylHalideHalogen != nullptr) {
                const auto hIt = acylHalideHalogen->find(pc);
                if (hIt != acylHalideHalogen->end()) pcHalZ = hIt->second;
            }
            if (pcHalZ == -1) {
                for (size_t i = 0; i < g.nodes[pc].neighbors.size(); ++i) {
                    const int nei = g.nodes[pc].neighbors[i], nz = g.nodes[nei].atomicNumber;
                    if (isHalogenAtomicNum(nz) && g.nodes[pc].bondOrders[i] == 1 && g.nodes[nei].neighbors.size() == 1) {
                        if (pcHalZ != -1 && pcHalZ != nz) return -1;
                        pcHalZ = nz;
                    }
                }
            }
        } else if (winningType == GroupType::SULFONYL_HALIDE) {
            pcHalZ = resolveSingleCenterHalideZ(g, pc, 16, 2, 1);
        } else if (winningType == GroupType::SULFINYL_HALIDE) {
            pcHalZ = resolveSingleCenterHalideZ(g, pc, 16, 1, 1);
        } else {
            pcHalZ = resolveSingleCenterHalideZ(g, pc, winningType == GroupType::PHOSPHONIC_DIHALIDE ? 15 : 33, 1, 2);
        }
        if (pcHalZ == -1 || (uniformZ != -1 && uniformZ != pcHalZ)) return -1;
        uniformZ = pcHalZ;
    }
    return uniformZ;
}

QString principalGroupSuffix(GroupType winningType, int k, int pCount,
                                    const std::vector<int> &principalLocants,
                                    int acylHalideHalogenZ)
{
    if (pCount <= 0) return QString();
    QString sfx;
    if (winningType == GroupType::SULFONIC_ACID) {
        if (pCount == 1) sfx = (k <= 2) ? QStringLiteral("sulfonic acid")
                                        : QString("-%1-sulfonic acid").arg(principalLocants[0]);
        else {
            QStringList lStrs;
            for (int l : principalLocants) lStrs.append(QString::number(l));
            sfx = QString("-%1-%2sulfonic acid").arg(lStrs.join(","), multiPrefix(pCount));
        }
    } else if (winningType == GroupType::SULFONAMIDE) {
        if (pCount == 1) sfx = (k <= 2) ? QStringLiteral("sulfonamide")
                                        : QString("-%1-sulfonamide").arg(principalLocants[0]);
        else {
            QStringList lStrs;
            for (int l : principalLocants) lStrs.append(QString::number(l));
            sfx = QString("-%1-%2sulfonamide").arg(lStrs.join(","), multiPrefix(pCount));
        }
    } else if (winningType == GroupType::SULFONYL_HALIDE) {
        QString hName = halogenSuffixWord(acylHalideHalogenZ);
        if (hName.isEmpty()) return QString();
        if (pCount == 1) sfx = (k <= 2) ? QString("sulfonyl %1").arg(hName)
                                        : QString("-%1-sulfonyl %2").arg(principalLocants[0]).arg(hName);
        else {
            QStringList lStrs;
            for (int l : principalLocants) lStrs.append(QString::number(l));
            sfx = QString("-%1-%2sulfonyl %3").arg(lStrs.join(","), multiPrefix(pCount), hName);
        }
    } else if (winningType == GroupType::SULFINYL_HALIDE) {
        QString hName = halogenSuffixWord(acylHalideHalogenZ);
        if (hName.isEmpty()) return QString();
        if (pCount == 1) {
            sfx = (k <= 2) ? QString("sulfinyl %1").arg(hName)
                           : QString("-%1-sulfinyl %2").arg(principalLocants[0]).arg(hName);
        } else {
            QStringList lStrs;
            for (int l : principalLocants) lStrs.append(QString::number(l));
            sfx = QString("-%1-%2sulfinyl %3").arg(lStrs.join(","), multiPrefix(pCount), hName);
        }
    } else if (winningType == GroupType::SULFINIC_ACID) {
        if (pCount == 1) sfx = (k <= 2) ? QStringLiteral("sulfinic acid")
                                        : QString("-%1-sulfinic acid").arg(principalLocants[0]);
        else {
            QStringList lStrs;
            for (int l : principalLocants) lStrs.append(QString::number(l));
            sfx = QString("-%1-%2sulfinic acid").arg(lStrs.join(","), multiPrefix(pCount));
        }
    } else if (winningType == GroupType::SULFINAMIDE) {
        if (pCount == 1) sfx = (k <= 2) ? QStringLiteral("sulfinamide")
                                        : QString("-%1-sulfinamide").arg(principalLocants[0]);
        else {
            QStringList lStrs;
            for (int l : principalLocants) lStrs.append(QString::number(l));
            sfx = QString("-%1-%2sulfinamide").arg(lStrs.join(","), multiPrefix(pCount));
        }
    } else if (winningType == GroupType::PHOSPHONIC_DIHALIDE) {
        const QString hw = halogenSuffixWord(acylHalideHalogenZ);
        if (hw.isEmpty()) return QString();
        QString hName = "di" + hw;
        if (pCount == 1) sfx = (k <= 2) ? QString("phosphonic %1").arg(hName)
                                        : QString("-%1-phosphonic %2").arg(principalLocants[0]).arg(hName);
        else {
            QStringList lStrs;
            for (int l : principalLocants) lStrs.append(QString::number(l));
            sfx = QString("-%1-%2phosphonic %3").arg(lStrs.join(","), multiPrefix(pCount), hName);
        }
    } else if (winningType == GroupType::PHOSPHONIC_ACID) {
        if (pCount == 1) sfx = (k <= 2) ? QStringLiteral("phosphonic acid")
                                        : QString("-%1-phosphonic acid").arg(principalLocants[0]);
        else {
            QStringList lStrs;
            for (int l : principalLocants) lStrs.append(QString::number(l));
            sfx = QString("-%1-%2phosphonic acid").arg(lStrs.join(","), multiPrefix(pCount));
        }
    } else if (winningType == GroupType::ARSONIC_ACID) {
        if (pCount == 1) sfx = (k <= 2) ? QStringLiteral("arsonic acid")
                                        : QString("-%1-arsonic acid").arg(principalLocants[0]);
        else {
            QStringList lStrs;
            for (int l : principalLocants) lStrs.append(QString::number(l));
            sfx = QString("-%1-%2arsonic acid").arg(lStrs.join(","), multiPrefix(pCount));
        }
    } else if (winningType == GroupType::STIBONIC_ACID) {
        if (pCount == 1) sfx = (k <= 2) ? QStringLiteral("stibonic acid")
                                        : QString("-%1-stibonic acid").arg(principalLocants[0]);
        else {
            QStringList lStrs;
            for (int l : principalLocants) lStrs.append(QString::number(l));
            sfx = QString("-%1-%2stibonic acid").arg(lStrs.join(","), multiPrefix(pCount));
        }
    } else if (winningType == GroupType::ARSONIC_DIHALIDE) {
        const QString hw = halogenSuffixWord(acylHalideHalogenZ);
        if (hw.isEmpty()) return QString();
        QString hName = "di" + hw;
        if (pCount == 1) sfx = (k <= 2) ? QString("arsonic %1").arg(hName)
                                        : QString("-%1-arsonic %2").arg(principalLocants[0]).arg(hName);
        else {
            QStringList lStrs;
            for (int l : principalLocants) lStrs.append(QString::number(l));
            sfx = QString("-%1-%2arsonic %3").arg(lStrs.join(","), multiPrefix(pCount), hName);
        }
    } else if (winningType == GroupType::ACID) {
        sfx = (pCount == 2) ? QStringLiteral("dioic acid") : QStringLiteral("oic acid");
    } else if (winningType == GroupType::ESTER) {
        sfx = (pCount >= 2) ? (multiPrefix(pCount) + QStringLiteral("oate")) : QStringLiteral("oate");
    } else if (winningType == GroupType::ACYL_HALIDE) {
        QString hName = iupacAcylHalideSuffixWord(acylHalideHalogenZ);
        if (hName.isEmpty()) return QString();
        sfx = (pCount == 2) ? ("dioyl " + hName) : ("oyl " + hName);
    } else if (winningType == GroupType::AMIDE) {
        sfx = (pCount == 2) ? QStringLiteral("diamide") : QStringLiteral("amide");
    } else if (winningType == GroupType::THIOAMIDE) {
        sfx = (pCount == 2) ? QStringLiteral("dithioamide") : QStringLiteral("thioamide");
    } else if (winningType == GroupType::HYDRAZIDE) {
        sfx = (pCount == 2) ? QStringLiteral("dihydrazide") : QStringLiteral("hydrazide");
    } else if (winningType == GroupType::AMIDINE) {
        sfx = (pCount == 2) ? QStringLiteral("diimidamide") : QStringLiteral("imidamide");
    } else if (winningType == GroupType::NITRILE) {
        sfx = (pCount == 2) ? QStringLiteral("dinitrile") : QStringLiteral("nitrile");
    } else if (winningType == GroupType::ALDEHYDE) {
        sfx = (pCount == 2) ? QStringLiteral("dial") : QStringLiteral("al");
    } else if (winningType == GroupType::THIAL) {
        sfx = (pCount == 2) ? QStringLiteral("dithial") : QStringLiteral("thial");
    } else if (winningType == GroupType::KETONE) {
        if (pCount == 1) sfx = QString("-%1-one").arg(principalLocants[0]);
        else {
            QStringList lStrs;
            for (int l : principalLocants) lStrs.append(QString::number(l));
            sfx = QString("-%1-%2one").arg(lStrs.join(","), multiPrefix(pCount));
        }
    } else if (winningType == GroupType::THIONE) {
        if (pCount == 1) sfx = QString("-%1-thione").arg(principalLocants[0]);
        else {
            QStringList lStrs;
            for (int l : principalLocants) lStrs.append(QString::number(l));
            sfx = QString("-%1-%2thione").arg(lStrs.join(","), multiPrefix(pCount));
        }
    } else if (winningType == GroupType::ALCOHOL) {
        if (pCount == 1) sfx = (k <= 2) ? QStringLiteral("ol") : QString("-%1-ol").arg(principalLocants[0]);
        else {
            QStringList lStrs;
            for (int l : principalLocants) lStrs.append(QString::number(l));
            sfx = QString("-%1-%2ol").arg(lStrs.join(","), multiPrefix(pCount));
        }
    } else if (winningType == GroupType::THIOL) {
        if (pCount == 1) sfx = (k <= 2) ? QStringLiteral("thiol") : QString("-%1-thiol").arg(principalLocants[0]);
        else {
            QStringList lStrs;
            for (int l : principalLocants) lStrs.append(QString::number(l));
            sfx = QString("-%1-%2thiol").arg(lStrs.join(","), multiPrefix(pCount));
        }
    } else if (winningType == GroupType::SELENOL) {
        if (pCount == 1) sfx = (k <= 2) ? QStringLiteral("selenol") : QString("-%1-selenol").arg(principalLocants[0]);
        else {
            QStringList lStrs;
            for (int l : principalLocants) lStrs.append(QString::number(l));
            sfx = QString("-%1-%2selenol").arg(lStrs.join(","), multiPrefix(pCount));
        }
    } else if (winningType == GroupType::TELLUROL) {
        if (pCount == 1) sfx = (k <= 2) ? QStringLiteral("tellurol") : QString("-%1-tellurol").arg(principalLocants[0]);
        else {
            QStringList lStrs;
            for (int l : principalLocants) lStrs.append(QString::number(l));
            sfx = QString("-%1-%2tellurol").arg(lStrs.join(","), multiPrefix(pCount));
        }
    } else if (winningType == GroupType::AMINE) {
        if (pCount == 1) sfx = (k <= 2) ? QStringLiteral("amine") : QString("-%1-amine").arg(principalLocants[0]);
        else {
            QStringList lStrs;
            for (int l : principalLocants) lStrs.append(QString::number(l));
            sfx = QString("-%1-%2amine").arg(lStrs.join(","), multiPrefix(pCount));
        }
    } else if (winningType == GroupType::IMINE) {
        if (pCount == 1) sfx = (k <= 2) ? QStringLiteral("imine") : QString("-%1-imine").arg(principalLocants[0]);
        else {
            QStringList lStrs;
            for (int l : principalLocants) lStrs.append(QString::number(l));
            sfx = QString("-%1-%2imine").arg(lStrs.join(","), multiPrefix(pCount));
        }
    } else if (winningType == GroupType::HYDROPEROXIDE) {
        if (pCount == 1) sfx = (k <= 2) ? QStringLiteral("peroxol") : QString("-%1-peroxol").arg(principalLocants[0]);
        else {
            QStringList lStrs;
            for (int l : principalLocants) lStrs.append(QString::number(l));
            sfx = QString("-%1-%2peroxol").arg(lStrs.join(","), multiPrefix(pCount));
        }
    }
    return sfx;
}

// isPrincipalGroupHeteroNeighbor: true if `nei` (a non-chain neighbour of a
// principal carbon) is part of the principal characteristic group itself and so
// must NOT be cited as a substituent prefix -- e.g. the =O/-OH of an acid, the
// =O of a ketone/aldehyde, the -NH2 of an amine, the triple-bonded N of a
// nitrile, the -SH of a thiol. Generalizes nameAcidChainFrom's old i==0 acid-O
// skip to every principal carbon of every winning class. Only the in-scope
// chain-as-parent classes are actually exercised; the rest are listed for
// symmetry and default to "do not skip" (their group atoms are handled by the
// rich classification maps in the acyclic path, which this helper does not
// duplicate).
bool isNonAminePrincipalNitrogen(int nNode, int fromC, const Graph &g)
{
    return isNitroNitrogen(nNode, fromC, g) || isNitrosoNitrogen(nNode, fromC, g) ||
           isAzideNitrogen(nNode, fromC, g) || isIsocyanateNitrogen(nNode, fromC, g) ||
           isAzoNitrogen(nNode, fromC, g);
}

static bool isTerminalProticAtom(const GraphNode &node)
{
    return node.totalH >= 1 || node.neighbors.size() == 1;
}

static bool isSulfurOxoacidOrAmideNeighbor(GroupType winningType, const Graph &g, int nei)
{
    int doubleO = 0, singleOH = 0, singleN = 0, heavyDeg = 0;
    const auto &node = g.nodes[nei];
    for (size_t k = 0; k < node.neighbors.size(); ++k) {
        const int sn = node.neighbors[k];
        const int sz = g.nodes[sn].atomicNumber;
        if (sz == 1) continue;
        heavyDeg++;
        const int sbo = node.bondOrders[k];
        if (sz == 8 && sbo == 2) doubleO++;
        else if (sz == 8 && sbo == 1 && isTerminalProticAtom(g.nodes[sn])) singleOH++;
        else if (sz == 7 && sbo == 1) singleN++;
    }
    struct Spec { GroupType gt; int dO; int sOH; int sN; int deg; };
    static constexpr Spec kSpecs[] = {
        {GroupType::SULFONIC_ACID, 2, 1, 0, 4},
        {GroupType::SULFONAMIDE,   2, 0, 1, 4},
        {GroupType::SULFINIC_ACID, 1, 1, 0, 3},
        {GroupType::SULFINAMIDE,   1, 0, 1, 3},
    };
    for (const auto &s : kSpecs) {
        if (s.gt == winningType) {
            return std::tie(doubleO, singleOH, singleN, heavyDeg) ==
                   std::tie(s.dO, s.sOH, s.sN, s.deg);
        }
    }
    return false;
}

static bool matchesSimplePrincipalHeteroRule(GroupType winningType, int nz, int order, bool terminalChalcH)
{
    struct HeteroRule { GroupType gt; int nz; int order; bool reqTerminalH; };
    static constexpr HeteroRule kRules[] = {
        {GroupType::ACID,                8,  2, false},
        {GroupType::ACID,                8,  1, true},
        {GroupType::AMIDE,               8,  2, false},
        {GroupType::AMIDE,               7,  1, false},
        {GroupType::HYDRAZIDE,           8,  2, false},
        {GroupType::HYDRAZIDE,           7,  1, false},
        {GroupType::THIOAMIDE,          16,  2, false},
        {GroupType::THIOAMIDE,           7,  1, false},
        {GroupType::AMIDINE,             7,  1, false},
        {GroupType::AMIDINE,             7,  2, false},
        {GroupType::NITRILE,             7,  0, false},
        {GroupType::ALDEHYDE,            8,  2, false},
        {GroupType::KETONE,              8,  2, false},
        {GroupType::THIAL,              16,  2, false},
        {GroupType::THIONE,             16,  2, false},
        {GroupType::ALCOHOL,             8,  1, true},
        {GroupType::THIOL,              16,  1, true},
        {GroupType::SELENOL,            34,  1, true},
        {GroupType::TELLUROL,           52,  1, true},
        {GroupType::HYDROPEROXIDE,       8,  1, false},
        {GroupType::IMINE,               7,  2, false},
        {GroupType::SULFONYL_HALIDE,    16,  1, false},
        {GroupType::SULFINYL_HALIDE,    16,  1, false},
        {GroupType::PHOSPHONIC_DIHALIDE,15,  1, false},
        {GroupType::PHOSPHINIC_ACID,    15,  1, false},
        {GroupType::PHOSPHINE,          15,  1, false},
        {GroupType::ARSONIC_ACID,       33,  1, false},
        {GroupType::ARSONIC_DIHALIDE,   33,  1, false},
        {GroupType::ARSINIC_ACID,       33,  1, false},
        {GroupType::STIBONIC_ACID,      51,  1, false},
        {GroupType::STIBINIC_ACID,      51,  1, false},
        {GroupType::BORONIC_ACID,        5,  1, false},
        {GroupType::BORINIC_ACID,        5,  1, false},
        {GroupType::ESTER,               8,  1, false},
        {GroupType::ESTER,               8,  2, false},
        {GroupType::ACYL_HALIDE,         8,  2, false},
        {GroupType::ACYL_HALIDE,         9,  1, false},
        {GroupType::ACYL_HALIDE,        17,  1, false},
        {GroupType::ACYL_HALIDE,        35,  1, false},
        {GroupType::ACYL_HALIDE,        53,  1, false},
    };
    for (const auto &r : kRules) {
        if (r.gt != winningType || r.nz != nz) continue;
        if (r.order != 0 && r.order != order) continue;
        if (r.reqTerminalH && !terminalChalcH) continue;
        return true;
    }
    return false;
}

bool isPrincipalGroupHeteroNeighbor(GroupType winningType, const Graph &g,
                                           int principalC, int nei, int order)
{
    const int nz = g.nodes[nei].atomicNumber;
    if (matchesSimplePrincipalHeteroRule(winningType, nz, order, isTerminalProticAtom(g.nodes[nei]))) {
        return true;
    }
    if (winningType == GroupType::PHOSPHONIC_ACID) {
        if (nz != 15 || order != 1 || g.nodes[nei].neighbors.size() != 4) return false;
        int dblO = 0, sglOH = 0;
        for (size_t pk = 0; pk < g.nodes[nei].neighbors.size(); ++pk) {
            int pNei = g.nodes[nei].neighbors[pk];
            if (pNei == principalC) continue;
            int pOrd = g.nodes[nei].bondOrders[pk];
            int pZ = g.nodes[pNei].atomicNumber;
            if (pZ == 8 && pOrd == 2) ++dblO;
            else if (pZ == 8 && pOrd == 1 && isTerminalProticAtom(g.nodes[pNei])) ++sglOH;
            else return false;
        }
        return (dblO == 1 && sglOH == 2);
    }
    if (winningType == GroupType::AMINE) {
        return nz == 7 && order == 1 && !isNonAminePrincipalNitrogen(nei, principalC, g);
    }
    if (winningType == GroupType::ACYL_HALIDE && nz == 7 && order == 1) {
        return isAzideNitrogen(nei, principalC, g) || isIsocyanateNitrogen(nei, principalC, g);
    }
    const bool isSulfurClass = (winningType == GroupType::SULFONIC_ACID || winningType == GroupType::SULFONAMIDE ||
                                winningType == GroupType::SULFINIC_ACID || winningType == GroupType::SULFINAMIDE);
    return isSulfurClass && nz == 16 && order == 1 && isSulfurOxoacidOrAmideNeighbor(winningType, g, nei);
}

/// Counts principal primary/secondary/tertiary amine nitrogens on carbon `c` not in `excludeSet`.
static int countPrincipalAmineNitrogensOnCarbon(const Graph &g, int c, const std::set<int> &excludeSet)
{
    int amineNCount = 0;
    for (size_t j = 0; j < g.nodes[c].neighbors.size(); ++j) {
        int nei = g.nodes[c].neighbors[j];
        if (excludeSet.count(nei)) continue;
        if (g.nodes[nei].atomicNumber == 7 && g.nodes[c].bondOrders[j] == 1 &&
            !isNonAminePrincipalNitrogen(nei, c, g)) {
            bool hasAcyl = false;
            for (size_t nk = 0; nk < g.nodes[nei].neighbors.size(); ++nk) {
                int nNei = g.nodes[nei].neighbors[nk];
                if (nNei == c || g.nodes[nei].bondOrders[nk] != 1) continue;
                if (g.nodes[nNei].atomicNumber == 6) {
                    for (size_t mk = 0; mk < g.nodes[nNei].neighbors.size(); ++mk) {
                        int aZ = g.nodes[g.nodes[nNei].neighbors[mk]].atomicNumber;
                        if ((aZ == 8 || aZ == 16) && g.nodes[nNei].bondOrders[mk] == 2) {
                            hasAcyl = true;
                            break;
                        }
                    }
                }
                if (hasAcyl) break;
            }
            if (!hasAcyl) amineNCount++;
        }
    }
    return amineNCount;
}

/// Counts principal group occurrences borne directly by carbon `c` (handling gem-diols and bisphosphonates).
int countPrincipalGroupsOnCarbon(GroupType winningType, const Graph &g, int c, const std::set<int> &excludeSet)
{
    if (winningType == GroupType::AMINE) {
        return std::max(1, countPrincipalAmineNitrogensOnCarbon(g, c, excludeSet));
    }
    if (winningType == GroupType::ALCOHOL || winningType == GroupType::THIOL ||
        winningType == GroupType::SELENOL || winningType == GroupType::TELLUROL ||
        winningType == GroupType::PHOSPHONIC_ACID || winningType == GroupType::SULFONIC_ACID ||
        winningType == GroupType::SULFINIC_ACID || winningType == GroupType::BORONIC_ACID ||
        winningType == GroupType::ARSONIC_ACID || winningType == GroupType::STIBONIC_ACID) {
        int cnt = 0;
        for (size_t j = 0; j < g.nodes[c].neighbors.size(); ++j) {
            int nei = g.nodes[c].neighbors[j];
            if (excludeSet.count(nei)) continue;
            if (isPrincipalGroupHeteroNeighbor(winningType, g, c, nei, g.nodes[c].bondOrders[j])) {
                ++cnt;
            }
        }
        return std::max(1, cnt);
    }
    return 1;
}

} // namespace iupac_core
