#include "IupacCoreInternal.h"
#include "BondStereoPerception.h"
#include "IupacRingClassifier.h"
#include "IupacSpecialtyFunctionalNamer.h"
#include "NameAssembly.h"
#include "indigo.h"
#include <algorithm>

namespace iupac_core {

QString simpleRingSubstituentName(const Graph &g, int ringAtom, int exoNei,
                                  const std::set<int> &ringUnionNodes, int mol) {
    if (exoNei < 0 || exoNei >= static_cast<int>(g.nodes.size())) return "";
    if (ringUnionNodes.count(exoNei)) return "";

    int rZ = g.nodes[exoNei].atomicNumber;
    int order = -1;
    for (size_t k = 0; k < g.nodes[ringAtom].neighbors.size(); ++k) {
        if (g.nodes[ringAtom].neighbors[k] == exoNei) { order = g.nodes[ringAtom].bondOrders[k]; break; }
    }
    if (order != 1) return ""; // unsaturation on the attachment bond

    // Bare terminal halogen or simple nitrogen/oxygen class-8 group directly bonded to ring atom.
    if (rZ == 9 || rZ == 17 || rZ == 35 || rZ == 53) {
        if (g.nodes[exoNei].neighbors.size() != 1) return "";
        return halogenPrefix(rZ);
    }
    if (rZ == 7 && isNitroNitrogen(exoNei, ringAtom, g)) {
        return QStringLiteral("nitro");
    }
    if (rZ == 8 && g.nodes[exoNei].neighbors.size() == 2) {
        if (isChalcogenocyanateChalcogen(g, exoNei, ringAtom)) {
            return chalcogenocyanatePrefixForZ(8);
        }
        for (int nn : g.nodes[exoNei].neighbors) {
            if (nn != ringAtom && isNitroNitrogen(nn, exoNei, g)) {
                return QStringLiteral("nitrooxy");
            }
        }
    }
    if (rZ != 6) return ""; // heteroatom other than a terminal halogen / nitro / nitrooxy

    // Validate the exo carbon subtree: all-carbon, all single bonds, acyclic,
    // and the only connection into the ring union is exoNei's single bond to
    // ringAtom (no deeper branch re-attaches to the ring system).
    int ringConns = 0;
    for (int n : g.nodes[exoNei].neighbors) if (ringUnionNodes.count(n)) ringConns++;
    if (ringConns != 1) return "";

    std::set<int> visited;
    std::vector<std::pair<int,int>> stk; // (node, prev)
    stk.push_back({exoNei, ringAtom});
    visited.insert(exoNei);

    auto bondOrderBetween = [&](int a, int b) {
        for (size_t k = 0; k < g.nodes[a].neighbors.size(); ++k)
            if (g.nodes[a].neighbors[k] == b) return g.nodes[a].bondOrders[k];
        return -1;
    };

    while (!stk.empty()) {
        int u = stk.back().first;
        int prev = stk.back().second;
        stk.pop_back();
        for (int n : g.nodes[u].neighbors) {
            if (n == prev) continue;
            if (u == exoNei && n == ringAtom) continue;       // allowed single attachment
            if (ringUnionNodes.count(n)) return "";           // branch re-touches the ring
            int bo = bondOrderBetween(u, n);
            if (bo != 1) return "";                           // unsaturation / aromatic
            if (g.nodes[n].atomicNumber != 6) return "";      // heteroatom inside branch
            if (visited.count(n)) return "";                   // cycle within the branch
            visited.insert(n);
            stk.push_back({n, u});
        }
    }

    return nameBranchGraph({g, exoNei, ringAtom, {}, ringUnionNodes, {}, nullptr, mol});
}

bool isPotentialPrincipalGroup(const Graph &g, int ringAtom, int exoNei, int order) {
    if (exoNei < 0 || exoNei >= static_cast<int>(g.nodes.size())) return false;
    int z = g.nodes[exoNei].atomicNumber;
    if (order == 2) {
        if (z == 8 || z == 7 || z == 16) return true; // =O, =NH, =S
        if (z != 6) return false;
    }
    if (z == 8) {
        // -OH is alcohol (principal group); ether (-OR) or acyloxy (-OCOR) is not
        if (g.nodes[exoNei].neighbors.size() == 1 || g.nodes[exoNei].totalH >= 1) return true;
        return false;
    }
    if (z == 7) {
        // Nitro, nitroso, azido, isocyanato are Class 8 (never principal)
        if (isNitroNitrogen(exoNei, ringAtom, g)) return false;
        if (isNitrosoNitrogen(exoNei, ringAtom, g)) return false;
        if (isAzideNitrogen(exoNei, ringAtom, g)) return false;
        if (isIsocyanateNitrogen(exoNei, ringAtom, g)) return false;
        // Amine, amide, hydrazine are potential principal groups
        return true;
    }
    if (z == 16) {
        // -SH (thiol), -SO3H (sulfonic), -SO2NH2 (sulfonamide)
        if (g.nodes[exoNei].neighbors.size() == 1 || g.nodes[exoNei].totalH >= 1) return true;
        for (int nn : g.nodes[exoNei].neighbors) {
            if (nn != ringAtom && (g.nodes[nn].atomicNumber == 8 || g.nodes[nn].atomicNumber == 7)) return true;
        }
        return false;
    }
    if (z == 6) {
        // Check if the carbon branch carries a principal group (C=O, C#N, OH, NH2, etc.)
        std::set<int> visited;
        std::vector<int> stk;
        stk.push_back(exoNei);
        visited.insert(exoNei);
        visited.insert(ringAtom);
        while (!stk.empty()) {
            int u = stk.back();
            stk.pop_back();
            int uz = g.nodes[u].atomicNumber;
            if (uz == 7 || uz == 16 || uz == 15) return true; // N, S, P
            if (uz == 8) {
                // Any oxygen in the branch (OH, C=O, ester)
                return true;
            }
            for (size_t k = 0; k < g.nodes[u].neighbors.size(); ++k) {
                int nn = g.nodes[u].neighbors[k];
                if (visited.count(nn)) continue;
                visited.insert(nn);
                stk.push_back(nn);
            }
        }
        return false;
    }
    return false;
}

// Check if an exocyclic substituent branch contains stereocenters or CIP double bonds
// not yet recorded in handled sets, so callers do not drop stereo via achiral shortcuts.
bool iupacBranchHasStereoOrCIP(const BranchStereoCheckQuery &q) {
    const Graph &g = q.g;
    int rootIdx = q.rootIdx;
    int parentIdx = q.parentIdx;
    const std::set<int> &excludedNodes = q.excludedNodes;
    const std::map<int, QChar> &stereoByGraphId = q.stereoByGraphId;
    const std::map<std::pair<int, int>, QChar> &bondCIP = q.bondCIP;
    const std::set<int> *alreadyHandledStereo = q.alreadyHandledStereo;
    const std::set<std::pair<int, int>> *alreadyHandledBonds = q.alreadyHandledBonds;
    if (stereoByGraphId.empty() && bondCIP.empty()) return false;
    std::set<int> visited;
    visited.insert(parentIdx);
    std::vector<int> stack{rootIdx};
    visited.insert(rootIdx);
    while (!stack.empty()) {
        int u = stack.back();
        stack.pop_back();
        if (stereoByGraphId.count(u) && (!alreadyHandledStereo || !alreadyHandledStereo->count(u))) {
            return true;
        }
        for (int v : g.nodes[u].neighbors) {
            if (excludedNodes.count(v)) continue;
            auto bKey = std::make_pair(std::min(u, v), std::max(u, v));
            if (!bondCIP.empty() && (bondCIP.count({u, v}) || bondCIP.count({v, u})) &&
                (!alreadyHandledBonds || !alreadyHandledBonds->count(bKey))) {
                return true;
            }
            if (visited.insert(v).second) {
                stack.push_back(v);
            }
        }
    }
    return false;
}

QString iupacNameFusedRingSubstituentImpl(const FusedRingSubQuery &q) {
    const Graph &g = q.g;
    int ringAtom = q.ringAtom;
    int exoNei = q.exoNei;
    const std::set<int> &ringUnionNodes = q.ringUnionNodes;
    const std::vector<std::set<int>> &allIndependentRings = q.allSSSRRings;
    int mol = q.mol;
    bool allowPrincipalGroups = q.allowPrincipalGroups;
    const std::map<int, QChar> &stereoByGraphId = q.stereoByGraphId;
    std::set<int> *handledBranchStereoIds = q.handledStereoIds;
    const std::map<std::pair<int, int>, QChar> &branchBondStereo = q.bondCIP;
    std::set<std::pair<int, int>> *handledBranchBonds = q.handledBonds;
    if (exoNei < 0 || exoNei >= static_cast<int>(g.nodes.size())) return "";
    if (ringUnionNodes.count(exoNei)) return "";

    // Find bond order to exoNei
    int order = -1;
    for (size_t k = 0; k < g.nodes[ringAtom].neighbors.size(); ++k) {
        if (g.nodes[ringAtom].neighbors[k] == exoNei) {
            order = g.nodes[ringAtom].bondOrders[k];
            break;
        }
    }
    if (order <= 0) return "";

    // Terminal =O (e.g. S(=O)(=O) on heterocycles, or non-principal C=O when allowPrincipalGroups=true)
    if (order == 2 && g.nodes[exoNei].atomicNumber == 8 && g.nodes[exoNei].neighbors.size() == 1 &&
        (allowPrincipalGroups || g.nodes[ringAtom].atomicNumber != 6)) {
        return "oxo";
    }

    // If caller does not allow principal groups, check if this is one
    if (!allowPrincipalGroups && isPotentialPrincipalGroup(g, ringAtom, exoNei, order)) {
        return "";
    }

    // 1. Try simpleRingSubstituentName first (preserves exact behavior for simple terminal halogen & achiral acyclic alkyl)
    QString subName;
    if (!(handledBranchStereoIds && iupacBranchHasStereoOrCIP(BranchStereoCheckQuery{g, exoNei, ringAtom, ringUnionNodes, stereoByGraphId, branchBondStereo}))) {
        subName = simpleRingSubstituentName(g, ringAtom, exoNei, ringUnionNodes, mol);
    }
    if (!subName.isEmpty()) return subName;

    // 2. Try unified recursive substituent subtree namer
    // Keep local chalcogen/sulfonamide maps empty here (matching legacy
    // nameExocyclicRingSubstituent behavior for fused parent contexts like
    // Phase 31 / prepareFusedParentContext).
    bool outErr = false;
    std::function<void()> noEnsureStereo;
    ChalcogenOxidationSets localChalc;
    std::map<int, int> localCarbonSulfonamide, localCarbonSulfinamide;
    if (allowPrincipalGroups) {
        localChalc = classifyChalcogenOxidationStates(g);
        populateCarbonSulfonamides(g, localCarbonSulfonamide, localCarbonSulfinamide);
    }
    SubstituentContext fusedSubCtx{
        g, mol, allIndependentRings, localChalc,
        localCarbonSulfonamide, localCarbonSulfinamide,
        stereoByGraphId, noEnsureStereo, handledBranchStereoIds,
        branchBondStereo.empty() ? nullptr : &branchBondStereo, handledBranchBonds,
        &ringUnionNodes, &outErr, false
    };
    subName = nameSubstituentSubtree(exoNei, ringAtom, ringUnionNodes, fusedSubCtx);
    if (!subName.isEmpty()) return subName;

    // 3. Fallback: try nameBranchGraph directly
    subName = nameBranchGraph({g, exoNei, ringAtom, allIndependentRings, ringUnionNodes,
                              stereoByGraphId, handledBranchStereoIds, mol, branchBondStereo, handledBranchBonds});
    if (!subName.isEmpty() && handledBranchStereoIds &&
        iupacBranchHasStereoOrCIP(BranchStereoCheckQuery{g, exoNei, ringAtom, ringUnionNodes, stereoByGraphId, branchBondStereo,
                             handledBranchStereoIds, handledBranchBonds})) {
        subName = spliceAcyclicBranchStereo({subName, g, exoNei, ringAtom, allIndependentRings, stereoByGraphId,
                                            handledBranchStereoIds, branchBondStereo, handledBranchBonds});
    }
    return subName;
}

} // namespace iupac_core

using namespace iupac_core;

QString iupacNameSubstitutedPyridiniumCut(const PyridiniumCutQuery &q) {
    int pNCnt = 0, pCCnt = 0;
    for (int rn : q.pRing) {
        if (q.locG.nodes[rn].atomicNumber == 7) ++pNCnt;
        else if (q.locG.nodes[rn].atomicNumber == 6) ++pCCnt;
    }
    if (pNCnt != 1 || pCCnt != 5) return QString();
    std::vector<int> ringAdjs;
    for (int nb : q.locG.nodes[q.nG].neighbors) {
        if (q.pRing.count(nb)) ringAdjs.push_back(nb);
    }
    if (ringAdjs.size() != 2) return QString();
    std::map<int, QChar> qStereo;
    std::map<std::pair<int, int>, QChar> qBondCIP;
    if (molHasStereoOrCisTrans(q.mol)) {
        std::map<int, int> indToG;
        for (const auto &nd : q.locG.nodes) indToG[nd.indigoIdx] = nd.id;
        bool boundedRefused = false;
        for (const auto &kv : computeAtomCIP(q.mol, &boundedRefused)) {
            if (indToG.count(kv.first)) qStereo[indToG[kv.first]] = kv.second;
        }
        if (boundedRefused) {
            const int stIt = indigoIterateStereocenters(q.mol);
            if (stIt < 0) return QString();
            bool missingAbs = false;
            int a = 0;
            while ((a = indigoNext(stIt)) > 0) {
                if (indigoStereocenterType(a) == INDIGO_ABS) {
                    const auto git = indToG.find(indigoIndex(a));
                    if (git != indToG.end() && q.qSubGSet.count(git->second) && !qStereo.count(git->second)) {
                        missingAbs = true;
                    }
                }
                indigoFree(a);
            }
            if (a < 0) missingAbs = true;
            indigoFree(stIt);
            if (missingAbs) return QString();
        }
        for (const auto &kv : computeIndigoBondCIP(q.mol)) {
            auto itU = indToG.find(kv.first.first), itV = indToG.find(kv.first.second);
            if (itU != indToG.end() && itV != indToG.end() &&
                q.qSubGSet.count(itU->second) && q.qSubGSet.count(itV->second)) {
                qBondCIP[{std::min(itU->second, itV->second), std::max(itU->second, itV->second)}] = kv.second;
            }
        }
    }
    std::set<int> expectedQStereo;
    for (int qn : q.qSubGSet) if (qStereo.count(qn)) expectedQStereo.insert(qn);
    std::set<std::pair<int, int>> expectedQBonds;
    for (const auto &kv : qBondCIP) expectedQBonds.insert(kv.first);
    ChalcogenOxidationSets qChalc = classifyChalcogenOxidationStates(q.locG);
    std::map<int, int> qSulf, qSulfin;
    populateCarbonSulfonamides(q.locG, qSulf, qSulfin, q.locRings);
    std::function<void()> noEnsure;
    std::set<int> pForbid = q.pRing;
    for (int sc = 0; sc < static_cast<int>(q.locG.nodes.size()); ++sc) {
        if (!q.qSubGSet.count(sc)) pForbid.insert(sc);
    }
    struct PyrDir { std::vector<int> subLocs; std::vector<std::pair<QString, int>> named; QString full; };
    std::vector<PyrDir> dirsOut;
    for (int startAdj : ringAdjs) {
        std::vector<int> cyc = {q.nG, startAdj};
        while (cyc.size() < 6) {
            const int cur = cyc.back(), prev = cyc[cyc.size() - 2];
            int nxt = -1;
            for (int nb : q.locG.nodes[cur].neighbors) if (nb != prev && q.pRing.count(nb)) { nxt = nb; break; }
            if (nxt < 0) break;
            cyc.push_back(nxt);
        }
        if (cyc.size() != 6) continue;
        std::set<int> handledS;
        std::set<std::pair<int, int>> handledB;
        SubstituentContext pCtx{q.locG, q.mol, q.locRings, qChalc, qSulf, qSulfin,
                                qStereo, noEnsure, &handledS, &qBondCIP, &handledB, &q.pRing, nullptr, false};
        PyrDir pd;
        bool okDir = true;
        for (int k = 1; k < 6 && okDir; ++k) {
            for (int nb : q.locG.nodes[cyc[k]].neighbors) {
                if (q.pRing.count(nb) || q.locG.nodes[nb].atomicNumber <= 1 || !q.qSubGSet.count(nb)) continue;
                const QString sn = nameSubstituentSubtree(nb, cyc[k], pForbid, pCtx);
                if (sn.isEmpty()) { okDir = false; break; }
                pd.subLocs.push_back(k + 1);
                pd.named.push_back({sn, k + 1});
            }
        }
        if (!okDir || pd.named.empty()) continue;
        for (int qs : expectedQStereo) if (!handledS.count(qs)) { okDir = false; break; }
        for (const auto &qb : expectedQBonds) if (!handledB.count(qb)) { okDir = false; break; }
        if (!okDir) continue;
        std::sort(pd.subLocs.begin(), pd.subLocs.end());
        std::map<QString, std::vector<int>> grp;
        for (const auto &np : pd.named) grp[np.first].push_back(np.second);
        struct PItem { QString ak; QString text; };
        std::vector<PItem> items;
        auto isSimplePyrSub = [](const QString &s) {
            if (s.isEmpty()) return false;
            for (QChar ch : s) {
                if (ch == '(' || ch == ')' || ch == '[' || ch == ']' || ch == '{' || ch == '}' ||
                    ch == '-' || ch == ',' || ch == ' ' || ch.isDigit()) return false;
            }
            static const std::set<QString> kSimpleFixed = {
                "fluoro", "chloro", "bromo", "iodo", "hydroxy", "amino", "nitro", "nitroso", "azido",
                "cyano", "isocyano", "carboxy", "sulfo", "sulfino", "phosphono", "arsono", "stibono",
                "borono", "imino", "oxo", "sulfanyl", "selanyl", "tellanyl", "carbamoyl", "carbamothioyl",
                "carbamimidoyl", "sulfamoyl", "sulfinamoyl", "hydrazinyl", "hydrazinylidene",
                "sulfanylidene", "methylidene", "ethenyl", "ethynyl", "phenyl", "methoxy", "ethoxy",
                "propoxy", "butoxy", "phenoxy", "cyanato", "thiocyanato", "selenocyanato",
                "tellurocyanato", "isocyanato", "isothiocyanato", "isoselenocyanato", "isotellurocyanato"
            };
            if (kSimpleFixed.count(s)) return true;
            for (int len = 1; len <= 100; ++len) {
                const QString r = chainRoot(len);
                if (s == r + QLatin1String("yl") || s == r + QLatin1String("ylidene") ||
                    (len >= 3 && (s == QLatin1String("cyclo") + r + QLatin1String("yl") ||
                                  s == QLatin1String("cyclo") + r + QLatin1String("ylidene")))) return true;
            }
            return false;
        };
        for (auto &kv : grp) {
            std::sort(kv.second.begin(), kv.second.end());
            QStringList ls;
            for (int l : kv.second) ls.append(QString::number(l));
            QString mult = (kv.second.size() > 1) ? multiPrefix(static_cast<int>(kv.second.size())) : QString();
            QString tok = kv.first;
            const bool isCompound = !isSimplePyrSub(tok);
            if (kv.second.size() > 1 && isCompound) {
                mult = (kv.second.size() == 2) ? QStringLiteral("bis")
                                               : (kv.second.size() == 3 ? QStringLiteral("tris") : (mult + QStringLiteral("kis")));
                tok = wrapComplexTokenForInsertion(tok);
                if (!isEntirelyBracketEnclosed(tok)) tok = QLatin1Char('(') + tok + QLatin1Char(')');
            } else if (kv.second.size() == 1 && !tok.startsWith('(') && !tok.startsWith('[') &&
                       (tok.contains('-') || tok.contains(','))) {
                tok = wrapComplexTokenForInsertion(tok);
            }
            items.push_back({alphabetizationKey(kv.first).toLower(), ls.join(',') + QLatin1Char('-') + mult + tok});
        }
        std::sort(items.begin(), items.end(), [](const PItem &a, const PItem &b) { return a.ak < b.ak; });
        QStringList parts;
        for (const auto &it : items) parts.append(it.text);
        pd.full = parts.join('-') + QStringLiteral("pyridin-1-ium-1-yl");
        if (hasBalancedDelimiters(pd.full)) dirsOut.push_back(std::move(pd));
    }
    if (dirsOut.empty()) return QString();
    auto bestIt = std::min_element(dirsOut.begin(), dirsOut.end(), [](const PyrDir &a, const PyrDir &b) {
        return (a.subLocs != b.subLocs) ? (a.subLocs < b.subLocs) : (a.full < b.full);
    });
    return bestIt->full;
}
