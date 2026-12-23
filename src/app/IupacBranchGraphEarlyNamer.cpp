#include "IupacCoreInternal.h"
#include "BondStereoPerception.h"
#include "FusedRingOrientation.h"
#include "FusedRingDirectionDetector.h"
#include "BareFusedHydrocarbonNamer.h"
#include "PeripheralNumbering.h"
#include "NameAssembly.h"
#include "IupacIsotopeNamer.h"
#include "IupacVonBaeyerNamer.h"
#include "IupacSpiroPeripheralNamer.h"
#include "IupacRingClassifier.h"
#include "IupacFusionNamer.h"
#include "IupacSpecialtyFunctionalNamer.h"
#include "RetainedRingMatcher.h"
#include "indigo.h"
#include <QRegularExpression>
#include <QStringList>
#include <algorithm>
#include <cctype>
#include <map>
#include <set>
#include <tuple>
#include <vector>

namespace iupac_core {

QString iupacNameBranchGraph(const BranchGraphQuery &q) {
    const Graph &g = q.g;
    int rootIdx = q.rootIdx;
    int parentIdx = q.parentIdx;
    const std::vector<std::set<int>> &allIndependentRings = q.allIndependentRings;
    const std::set<int> &forbiddenNodes = q.forbiddenNodes;
    const std::map<int, QChar> &stereoByGraphId = q.stereoByGraphId;
    std::set<int> *handledBranchStereoIds = q.handledBranchStereoIds;
    int mol = q.mol;
    const std::map<std::pair<int, int>, QChar> &branchBondStereo = q.branchBondStereo;
    std::set<std::pair<int, int>> *handledBranchBonds = q.handledBranchBonds;
    iupacClearLastBranchPath();
    if (forbiddenNodes.count(rootIdx)) return "";

    // Point 6: Reject if attachment bond between rootIdx and parentIdx is not a single bond.
    // Carbonyl oxygen (=O) back to parent is retained as "oxo".
    if (parentIdx >= 0 && parentIdx < static_cast<int>(g.nodes.size())) {
        for (size_t k = 0; k < g.nodes[rootIdx].neighbors.size(); ++k) {
            if (g.nodes[rootIdx].neighbors[k] == parentIdx) {
                int bo = g.nodes[rootIdx].bondOrders[k];
                if (bo != 1) {
                    if (g.nodes[rootIdx].atomicNumber == 8 && bo == 2) {
                        return "oxo";
                    }
                    return "";
                }
                break;
            }
        }
    }

    if (!allIndependentRings.empty()) {
        // Naphthalene-as-substituent (along with every other fused/bridged
        // ring system reached this way) is now handled generally by
        // nameRingSystemAsSubstituent below, via the isFusedOrBridged check --
        // it has its own retained-name case for naphthalene specifically,
        // verified byte-identical against the hardcoded special case this
        // replaced for every existing naphthalen-1-yl/naphthalen-2-yl test.
        for (const auto &rNodes : allIndependentRings) {
            if (rNodes.count(rootIdx)) {
                bool isFusedOrBridged = false;
                for (const auto &otherR : allIndependentRings) {
                    if (&otherR != &rNodes) {
                        for (int n : rNodes) {
                            if (otherR.count(n)) { isFusedOrBridged = true; break; }
                        }
                    }
                    if (isFusedOrBridged) break;
                }
                if (isFusedOrBridged) {
                    std::set<int> combinedForbidden = forbiddenNodes;
                    combinedForbidden.insert(parentIdx);
                    return nameRingSystemAsSubstituent({g, mol, rootIdx, rNodes, allIndependentRings, combinedForbidden, stereoByGraphId, parentIdx, {}, {}, {}, handledBranchStereoIds, branchBondStereo, handledBranchBonds});
                }

                std::set<int> combinedForbidden = forbiddenNodes;
                for (int n : rNodes) combinedForbidden.insert(n);
                QString ringSub = nameRingAsSubstituent({g, rNodes, rootIdx, parentIdx, allIndependentRings, combinedForbidden, stereoByGraphId, handledBranchStereoIds, {}, {}, nullptr, mol, branchBondStereo, handledBranchBonds});
                if (!ringSub.isEmpty() && parentIdx >= 0) {
                    int attachOrd = 1;
                    for (size_t k = 0; k < g.nodes[rootIdx].neighbors.size(); ++k) {
                        if (g.nodes[rootIdx].neighbors[k] == parentIdx) {
                            attachOrd = g.nodes[rootIdx].bondOrders[k];
                            break;
                        }
                    }
                    if (attachOrd == 2) {
                        if (!convertAttachPrefixByBondOrder(ringSub, 2)) {
                            return QString();
                        }
                        auto bKey = std::make_pair(std::min(parentIdx, rootIdx), std::max(parentIdx, rootIdx));
                        auto bIt = branchBondStereo.find(bKey);
                        if (bIt != branchBondStereo.end()) {
                            if (handledBranchBonds) handledBranchBonds->insert(bKey);
                            ringSub = prependDescriptorWithEnclosure(QString(bIt->second), ringSub);
                        }
                    }
                }
                return ringSub;
            }
        }
    }

    int rZ = g.nodes[rootIdx].atomicNumber;
    if (rZ == 9 || rZ == 17 || rZ == 35 || rZ == 53) {
        if (g.nodes[rootIdx].neighbors.size() != 1 || g.nodes[rootIdx].bondOrders[0] != 1) {
            return QString();
        }
        return halogenPrefix(rZ);
    }

    if (rZ == 8) {
        if (isChalcogenocyanateChalcogen(g, rootIdx, parentIdx)) {
            return chalcogenocyanatePrefixForZ(8);
        }
        // A double bond back to parentIdx means this O is a carbonyl
        // oxygen (a ring/chain carbon's own exocyclic =O), not an ether or
        // hydroxyl -- the correct substituent name is "oxo", matching the
        // identical nZ==8/order==2 convention already used everywhere else
        // in this file (nameRingAsSubstituent's own substituent scan,
        // generateName's ring-substituent loop, ...). Without this check,
        // the alkylNei search below finds nothing (a double-bonded O's
        // only neighbor already IS parentIdx) and falls through to
        // "hydroxy", silently misnaming any ketone/aldehyde/acyl
        // substituent reached through this generic fallback (confirmed
        // live: PRAZOSIN's own 2-furoyl group on piperazine came back as
        // "furan-2-ylhydroxymethyl" instead of "furan-2-carbonyl").
        for (size_t k = 0; k < g.nodes[rootIdx].neighbors.size(); ++k) {
            if (g.nodes[rootIdx].neighbors[k] == parentIdx && g.nodes[rootIdx].bondOrders[k] == 2) {
                return "oxo";
            }
        }
        int alkylNei = -1;
        for (int nei : g.nodes[rootIdx].neighbors) {
            if (nei != parentIdx && !forbiddenNodes.count(nei)) { alkylNei = nei; break; }
        }
        if (alkylNei != -1) {
            std::set<int> newForbidden = forbiddenNodes;
            newForbidden.insert(rootIdx);
            QString alkylName = nameBranchGraph({g, alkylNei, rootIdx, allIndependentRings, newForbidden, stereoByGraphId, handledBranchStereoIds, mol, branchBondStereo, handledBranchBonds});
            alkylName = spliceAcyclicBranchStereo({alkylName, g, alkylNei, rootIdx, allIndependentRings, stereoByGraphId, handledBranchStereoIds, branchBondStereo, handledBranchBonds});
            if (alkylName.isEmpty()) {
                if (g.nodes[alkylNei].atomicNumber != 6) {
                    ChalcogenOxidationSets subChalc = classifyChalcogenOxidationStates(g);
                    std::map<int, int> subSulf, subSulfin;
                    populateCarbonSulfonamides(g, subSulf, subSulfin, allIndependentRings);
                    std::function<void()> noEnsureStereo;
                    SubstituentContext subCtx{
                        g, mol, allIndependentRings, subChalc,
                        subSulf, subSulfin,
                        stereoByGraphId, noEnsureStereo, handledBranchStereoIds,
                        &branchBondStereo, handledBranchBonds, nullptr, nullptr, false
                    };
                    return nameSubstituentSubtree(rootIdx, parentIdx, forbiddenNodes, subCtx);
                }
                return "";
            }
            if (alkylName.startsWith("(") && alkylName.endsWith(")")) {
                // Retained-prefix contraction: a SUBSTITUTED phenyl still
                // contracts to phenoxy, same as the bare "phenyl" case below
                // ("(2-ethoxyphenyl)" -> "(2-ethoxyphenoxy)", not the literal,
                // uncontracted "(2-ethoxyphenyl)oxy" -- confirmed live via
                // tamsulosin's own 2-ethoxyphenoxyethylamino substituent).
                // Deliberately phenyl-only: cyclohexyl/naphthyl/propan-2-yl +
                // oxy have no equivalent established contracted form here.
                QString inner = alkylName.mid(1, alkylName.length() - 2);
                if (inner.endsWith("phenyl")) {
                    inner.chop(2);
                    return "(" + inner + "oxy)";
                }
                return alkylName + "oxy";
            } else if (alkylName == "methyl" || alkylName == "ethyl" || alkylName == "propyl" || alkylName == "butyl" || alkylName == "phenyl") {
                alkylName.chop(2);
                return alkylName + "oxy";
            } else if (alkylName.endsWith("yl") && !alkylName.contains('(') && !alkylName.contains('[') &&
                       !std::any_of(alkylName.begin(), alkylName.end(), [](QChar c) { return c.isDigit(); })) {
                return alkylName + "oxy";
            } else {
                return "(" + alkylName + ")oxy";
            }
        }
        return "hydroxy";
    }

    if (rZ == 7) {
        // Check for azo nitrogen first (before azide) - try to name as diazenyl
        if (isAzoNitrogen(rootIdx, parentIdx, g)) {
            QString diazenylName = tryNameDiazenylSubstituent({rootIdx, parentIdx, g, allIndependentRings, forbiddenNodes, mol,
                                                              stereoByGraphId, handledBranchStereoIds, branchBondStereo, handledBranchBonds});
            if (!diazenylName.isEmpty()) {
                return diazenylName;
            }
            // If diazenyl naming failed, fall through to other checks
        }
        if (isTriazenylNitrogen(rootIdx, parentIdx, g)) {
            QString triazName = tryNameTriazenylSubstituent({rootIdx, parentIdx, g, allIndependentRings, forbiddenNodes, mol,
                                                            stereoByGraphId, handledBranchStereoIds, branchBondStereo, handledBranchBonds});
            if (!triazName.isEmpty()) {
                return triazName;
            }
        }
        
        bool isAzide = false;
        for (size_t k = 0; k < g.nodes[rootIdx].neighbors.size(); ++k) {
            int nNei = g.nodes[rootIdx].neighbors[k];
            if (g.nodes[rootIdx].bondOrders[k] >= 2 && isAzideNitrogen(nNei, rootIdx, g)) {
                isAzide = true;
                break;
            }
        }
        if (isAzide) {
            return "";
        }

        int cAcyl = -1;
        for (int nei : g.nodes[rootIdx].neighbors) {
            if (nei != parentIdx && g.nodes[nei].atomicNumber == 6) {
                for (size_t k = 0; k < g.nodes[nei].neighbors.size(); ++k) {
                    int cNei = g.nodes[nei].neighbors[k];
                    if (g.nodes[cNei].atomicNumber == 8 && g.nodes[nei].bondOrders[k] == 2) {
                        cAcyl = nei; break;
                    }
                }
            }
        }
        if (cAcyl != -1) {
            int rGroup = -1;
            for (int aNei : g.nodes[cAcyl].neighbors) {
                if (aNei != rootIdx && g.nodes[aNei].atomicNumber != 8) {
                    rGroup = aNei; break;
                }
            }
            if (rGroup != -1) {
                int chainLen = countPlainAlkylChain(rGroup, cAcyl, g);
                if (chainLen > 0) {
                    QString stem = chainRoot(chainLen + 1);
                    if (!stem.isEmpty()) return stem + "anamido";
                }
                QString rName = nameBranchGraph({g, rGroup, cAcyl, allIndependentRings, forbiddenNodes, stereoByGraphId, handledBranchStereoIds, mol, branchBondStereo, handledBranchBonds});
                rName = spliceAcyclicBranchStereo({rName, g, rGroup, cAcyl, allIndependentRings, stereoByGraphId, handledBranchStereoIds, branchBondStereo, handledBranchBonds});
                if (!rName.isEmpty()) {
                    QString cleanName = rName;
                    if (cleanName.startsWith("(") && cleanName.endsWith(")")) {
                        cleanName = cleanName.mid(1, cleanName.length() - 2);
                    }
                    if (cleanName.startsWith("[") && cleanName.endsWith("]")) {
                        cleanName = cleanName.mid(1, cleanName.length() - 2);
                    }
                    if (cleanName.startsWith("{") && cleanName.endsWith("}")) {
                        cleanName = cleanName.mid(1, cleanName.length() - 2);
                    }
                    if (cleanName.endsWith("phenyl")) {
                        cleanName.chop(6);
                        QString bName = cleanName + "benzamido";
                        return cleanName.isEmpty() ? bName : ("(" + bName + ")");
                    }
                    if (cleanName == "2-chloroethyl") {
                        return wrapCompoundSuffix(rName, "amido");
                    }
                    if (rName.startsWith("{") && rName.endsWith("}")) {
                        return "[" + rName + "carbonylamino]";
                    }
                    return wrapCompoundSuffix(rName, "carbonylamino");
                }
            }
        }
        // A plain, unsubstituted "-NH2" root is a genuine "amino" substituent.
        // Anything else -- a secondary/tertiary amine with a real alkyl/aryl
        // chain hanging off this nitrogen -- used to be an N-substituted amino
        // group this function had no way to name; returning the bare "amino"
        // here used to silently discard that entire chain (confirmed live:
        // chloroquine's N-(5-diethylaminopentan-2-yl) side chain vanished,
        // producing "4-amino-7-chloroquinoline"). Delegate to the shared
        // amine-substituent-prefix namer (handles plain/secondary/tertiary and
        // substituted-hydrazinyl "R" uniformly, and still correctly returns ""
        // for anything beyond that, e.g. a longer N-N-N chain or more than two
        // substituents).
        return nameAmineSubstituentPrefix({rootIdx, parentIdx, g, allIndependentRings, forbiddenNodes, mol,
                                           stereoByGraphId, handledBranchStereoIds, branchBondStereo, handledBranchBonds});
    }

    if (rZ == 15) {
        // Phosphorus - handle phosphonic acid case, return empty to let functional group logic handle it
        return "";
    }
    if (rZ == 16 && isPentafluorosulfanylSulfur(g, rootIdx)) {
        return QStringLiteral("(pentafluoro-lambda6-sulfanyl)");
    }
    if ((rZ == 16 || rZ == 34 || rZ == 52) && isChalcogenocyanateChalcogen(g, rootIdx, parentIdx)) {
        return chalcogenocyanatePrefixForZ(rZ);
    }
    if (rZ == 5 && isDialkoxyboranylBoron(g, rootIdx, parentIdx, allIndependentRings)) {
        SpecialtyNamerContext bSpecCtx{
            g, mol, allIndependentRings,
            [&](int rIdx, int pIdx, const std::set<int> &forb) -> QString {
                return nameBranchGraph({g, rIdx, pIdx, allIndependentRings, forb,
                                       stereoByGraphId, handledBranchStereoIds,
                                       mol, branchBondStereo, handledBranchBonds});
            }
        };
        return formatDialkoxyboranylPrefix(bSpecCtx, rootIdx, parentIdx);
    }

    // A ring atom must never be absorbed into this plain-chain walk as if it were a
    // continuing chain carbon -- it belongs to a separate ring system that needs its
    // own nameRingAsSubstituent naming (already handled correctly when this function
    // recurses onto it directly, see the substituent-collection loop below). Without
    // this exclusion, a root carbon bonded to a ring (e.g. the shared carbon of a
    // diaryl ether/methane) can wander into the ring here, and since only the single
    // immediately-previous node is excluded from re-visiting (not the whole walked
    // path), it loops around the ring's cycle forever -- a real, confirmed infinite
    // hang (e.g. "COC(c1ccccc1)c2ccccc2", benzhydryl methyl ether).
    if (g.nodes[rootIdx].atomicNumber != 6) {
        return "";
    }

    std::set<int> allRingAtoms;
    for (const auto &rNodes : allIndependentRings) {
        allRingAtoms.insert(rNodes.begin(), rNodes.end());
    }

    // IUPAC P-66.4 / biguanide: handle acyclic -C(=NH)NH2 ("carbamimidoyl"),
    // -C(=NH)NH-C(=NH)NH2 ("(N-carbamimidoylcarbamimidoyl)"), and monosubstituted
    // biguanide "-C(=NH)NH-C(=NH)NHR" before general alkyl-chain walking.
    {
        auto findUnsubstitutedAmidineNs = [&](int cNode, int exclNode, int &outDblN, int &outSglN) -> bool {
            outDblN = -1;
            outSglN = -1;
            if (cNode < 0 || cNode >= static_cast<int>(g.nodes.size())) return false;
            const GraphNode &cn = g.nodes[cNode];
            if (cn.atomicNumber != 6 || cn.neighbors.size() != 3 || allRingAtoms.count(cNode)) return false;
            for (size_t k = 0; k < cn.neighbors.size(); ++k) {
                int nn = cn.neighbors[k];
                if (nn == exclNode) continue;
                int ord = cn.bondOrders[k];
                if (g.nodes[nn].atomicNumber != 7) return false;
                if (ord == 2 && outDblN == -1) outDblN = nn;
                else if (ord == 1 && outSglN == -1) outSglN = nn;
                else return false;
            }
            if (outDblN == -1 || outSglN == -1) return false;
            int dblHeavy = 0;
            for (int dn : g.nodes[outDblN].neighbors) {
                if (dn != cNode && g.nodes[dn].atomicNumber > 1) dblHeavy++;
            }
            return dblHeavy == 0;
        };
        int dblN1 = -1, sglN1 = -1;
        if (findUnsubstitutedAmidineNs(rootIdx, parentIdx, dblN1, sglN1)) {
            std::vector<int> sglN1Subs;
            for (int nn : g.nodes[sglN1].neighbors) {
                if (nn != rootIdx && g.nodes[nn].atomicNumber > 1 && !forbiddenNodes.count(nn)) {
                    sglN1Subs.push_back(nn);
                }
            }
            if (sglN1Subs.empty()) {
                return QStringLiteral("carbamimidoyl");
            }
            if (sglN1Subs.size() == 1) {
                int c2 = sglN1Subs[0];
                int dblN2 = -1, sglN2 = -1;
                if (findUnsubstitutedAmidineNs(c2, sglN1, dblN2, sglN2)) {
                    std::vector<int> n2Subs;
                    for (int nn : g.nodes[sglN2].neighbors) {
                        if (nn != c2 && g.nodes[nn].atomicNumber > 1 && !forbiddenNodes.count(nn)) {
                            n2Subs.push_back(nn);
                        }
                    }
                    if (n2Subs.empty()) {
                        return QStringLiteral("(N-carbamimidoylcarbamimidoyl)");
                    }
                    if (n2Subs.size() == 1) {
                        std::set<int> bigForb = forbiddenNodes;
                        bigForb.insert(rootIdx);
                        bigForb.insert(dblN1);
                        bigForb.insert(sglN1);
                        bigForb.insert(c2);
                        bigForb.insert(dblN2);
                        bigForb.insert(sglN2);
                        QString rSub = nameBranchGraph({g, n2Subs[0], sglN2, allIndependentRings, bigForb,
                                                       stereoByGraphId, handledBranchStereoIds, mol, branchBondStereo, handledBranchBonds});
                        if (!rSub.isEmpty() && (!stereoByGraphId.empty() || !branchBondStereo.empty())) {
                            rSub = spliceAcyclicBranchStereo({rSub, g, n2Subs[0], sglN2, allIndependentRings,
                                stereoByGraphId, handledBranchStereoIds, branchBondStereo, handledBranchBonds});
                        }
                        if (!rSub.isEmpty()) {
                            const QString rWrap = isSingleEnclosed(rSub) ? rSub : ("(" + rSub + ")");
                            if (rWrap.contains('[')) {
                                return "(N-{" + rWrap + "carbamimidoyl}carbamimidoyl)";
                            }
                            return "{N-[" + rWrap + "carbamimidoyl]carbamimidoyl}";
                        }
                    }
                }
            }
        }
    }

    auto isTerminalNitrileCarbon = [&](int nodeIdx) -> bool {
        const GraphNode &cn = g.nodes[nodeIdx];
        if (cn.atomicNumber != 6 || cn.neighbors.size() != 2) return false;
        for (size_t k = 0; k < cn.neighbors.size(); ++k) {
            int nn = cn.neighbors[k];
            if (cn.bondOrders[k] == 3 && g.nodes[nn].atomicNumber == 7 && g.nodes[nn].neighbors.size() == 1) {
                return true;
            }
        }
        return false;
    };

    std::vector<std::vector<int>> allPaths;
    std::vector<int> currentPath = {rootIdx};
    std::set<int> visitedNodes = {rootIdx};

    std::function<void(int)> dfs = [&](int u) {
        bool extended = false;
        for (size_t i = 0; i < g.nodes[u].neighbors.size(); ++i) {
            int nei = g.nodes[u].neighbors[i];
            if (nei == parentIdx && u == rootIdx) continue;
            if (visitedNodes.count(nei)) continue;
            if (g.nodes[nei].atomicNumber == 6 && !forbiddenNodes.count(nei) && !allRingAtoms.count(nei) &&
                !isTerminalNitrileCarbon(nei)) {
                extended = true;
                visitedNodes.insert(nei);
                currentPath.push_back(nei);
                dfs(nei);
                currentPath.pop_back();
                visitedNodes.erase(nei);
            }
        }
        if (!extended) {
            allPaths.push_back(currentPath);
        }
    };
    dfs(rootIdx);

    if (allPaths.empty()) return "";

    size_t maxLen = 0;
    for (const auto &p : allPaths) {
        if (p.size() > maxLen) maxLen = p.size();
    }
    std::vector<std::vector<int>> maxPaths;
    for (const auto &p : allPaths) {
        if (p.size() == maxLen) maxPaths.push_back(p);
    }

    BranchSideMapCache sideCache;
    sideCache.allRingAtoms = std::move(allRingAtoms);
    bool primaryHandled = false;
    QString primaryName;
    if (!iupacTryBranchGraphPrimaryPaths(q, maxPaths, sideCache, primaryHandled, primaryName)) {
        return "";
    }
    if (primaryHandled) {
        return primaryName;
    }
    return iupacBranchGraphUnsatFallback(q, allPaths, sideCache);
}

} // namespace iupac_core
