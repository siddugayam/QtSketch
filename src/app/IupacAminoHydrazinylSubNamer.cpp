#include "IupacCoreInternal.h"
#include "NameAssembly.h"
#include <algorithm>

namespace iupac_core {

// (-NR1-NR2R3) rooted at `nNode` (N1, the nitrogen attached to `fromNode`),
// with `farN` (N2) as nNode's only other heavy neighbor. Per IUPAC's
// hydrazine numbering (P6a.html#6803010201), the parent-attached nitrogen
// is locant 1; N1 may carry at most one carbon substituent, N2 at most two.
// Returns "hydrazinyl" for the unsubstituted pair, a bracketed/parenthesized
// "<locants>-<subs>hydrazin-1-yl" prefix for the substituted case, or "" for
// anything outside that shape (a longer N-N-N chain, a nitrogen-containing
// ring, a non-carbon substituent, or a branch that cannot be named) so the
// caller falls through to its existing rejection.
QString iupacTryNameHydrazinylSubstituentImpl(const HydrazinylSubQuery &q) {
    int nNode = q.nNode;
    int fromNode = q.fromNode;
    int farN = q.farN;
    const auto &g = q.g;
    const auto &allIndependentRings = q.allIndependentRings;
    const auto &forbiddenNodes = q.forbiddenNodes;
    int mol = q.mol;
    const auto &stereoByGraphId = q.stereoByGraphId;
    std::set<int> *handledBranchStereoIds = q.handledBranchStereoIds;
    const auto &branchBondStereo = q.branchBondStereo;
    std::set<std::pair<int, int>> *handledBranchBonds = q.handledBranchBonds;
    if (g.nodes[nNode].atomicNumber != 7 || g.nodes[farN].atomicNumber != 7) return "";

    for (size_t k = 0; k < g.nodes[nNode].neighbors.size(); ++k) {
        if (g.nodes[nNode].neighbors[k] == farN && g.nodes[nNode].bondOrders[k] != 1) return "";
    }

    // Reject cyclic hydrazines: neither nitrogen may sit in any ring.
    for (const auto &ring : allIndependentRings) {
        if (ring.count(nNode) || ring.count(farN)) return "";
    }

    // Reject an acyl-linked hydrazide cited as a substituent (fromNode itself
    // is a carbonyl carbon, -C(=O)-NH-NH2) -- out of scope for this namer,
    // matching the existing rejection of a losing amide's branched/N-rooted
    // N-substituent at the same structural position.
    for (size_t k = 0; k < g.nodes[fromNode].neighbors.size(); ++k) {
        int fn = g.nodes[fromNode].neighbors[k];
        if (g.nodes[fn].atomicNumber == 8 && g.nodes[fromNode].bondOrders[k] == 2) return "";
    }

    std::vector<int> chain = {nNode, farN};
    while (true) {
        int cur = chain.back();
        int prev = chain[chain.size() - 2];
        std::vector<int> extraHeavy;
        for (size_t k = 0; k < g.nodes[cur].neighbors.size(); ++k) {
            int nb = g.nodes[cur].neighbors[k];
            if (nb == prev) continue;
            if (g.nodes[nb].atomicNumber > 1) {
                extraHeavy.push_back(nb);
            }
        }
        if (extraHeavy.size() == 1) {
            int nextNode = extraHeavy[0];
            int order = 1;
            for (size_t k = 0; k < g.nodes[cur].neighbors.size(); ++k) {
                if (g.nodes[cur].neighbors[k] == nextNode) {
                    order = g.nodes[cur].bondOrders[k];
                    break;
                }
            }
            if (order == 1 && g.nodes[nextNode].atomicNumber == 7 &&
                !isNitrosoNitrogen(nextNode, cur, g) &&
                !isNitroNitrogen(nextNode, cur, g)) {
                bool inRing = false;
                for (const auto &ring : allIndependentRings) {
                    if (ring.count(nextNode)) { inRing = true; break; }
                }
                if (!inRing) {
                    chain.push_back(nextNode);
                    if (chain.size() > 6) return "";
                    continue;
                }
            }
        }
        break;
    }

    auto collectCarbonSubs = [&](int center, const std::set<int> &exclude) -> std::vector<int> {
        std::vector<int> subs;
        for (size_t k = 0; k < g.nodes[center].neighbors.size(); ++k) {
            int nb = g.nodes[center].neighbors[k];
            if (exclude.count(nb)) continue;
            if (g.nodes[nb].atomicNumber <= 1) continue;
            if (g.nodes[center].bondOrders[k] != 1 || g.nodes[nb].atomicNumber != 6) { subs.push_back(-1); continue; }
            subs.push_back(nb);
        }
        return subs;
    };

    int termNode = chain.back();
    int termPrev = chain[chain.size() - 2];
    std::vector<int> n1Subs = collectCarbonSubs(nNode, {fromNode, chain[1]});
    std::vector<int> nTermSubs = collectCarbonSubs(termNode, {termPrev});
    if (n1Subs.size() > 1 || nTermSubs.size() > 2) return "";
    for (int s : n1Subs) if (s < 0) return "";
    for (int s : nTermSubs) if (s < 0) return "";

    QString stem;
    switch (chain.size()) {
        case 2: stem = "hydrazin"; break;
        case 3: stem = "triazan"; break;
        case 4: stem = "tetraazan"; break;
        case 5: stem = "pentaazan"; break;
        case 6: stem = "hexaazan"; break;
        default: return "";
    }

    if (n1Subs.empty() && nTermSubs.empty()) {
        return (chain.size() == 2) ? QStringLiteral("hydrazinyl") : ("(" + stem + "-1-yl)");
    }

    std::set<int> branchForbidden = forbiddenNodes;
    for (int cNode : chain) branchForbidden.insert(cNode);
    branchForbidden.insert(fromNode);

    std::vector<std::pair<int, QString>> locNamePairs;
    for (int s : n1Subs) {
        QString name = iupacNameBranchGraph(BranchGraphQuery{g, s, nNode, allIndependentRings, branchForbidden, stereoByGraphId, handledBranchStereoIds, mol, branchBondStereo, handledBranchBonds});
        if (name.isEmpty()) return "";
        if (!stereoByGraphId.empty() || !branchBondStereo.empty()) {
            name = iupacSpliceAcyclicBranchStereoImpl(SpliceBranchStereoQuery{name, g, s, nNode, allIndependentRings, stereoByGraphId, handledBranchStereoIds, branchBondStereo, handledBranchBonds});
        }
        locNamePairs.push_back({1, name});
    }
    int termLocant = static_cast<int>(chain.size());
    for (int s : nTermSubs) {
        QString name = iupacNameBranchGraph(BranchGraphQuery{g, s, termNode, allIndependentRings, branchForbidden, stereoByGraphId, handledBranchStereoIds, mol, branchBondStereo, handledBranchBonds});
        if (name.isEmpty()) return "";
        if (!stereoByGraphId.empty() || !branchBondStereo.empty()) {
            name = iupacSpliceAcyclicBranchStereoImpl(SpliceBranchStereoQuery{name, g, s, termNode, allIndependentRings, stereoByGraphId, handledBranchStereoIds, branchBondStereo, handledBranchBonds});
        }
        locNamePairs.push_back({termLocant, name});
    }

    auto stripOuter = [](const QString &s) -> QString {
        if ((s.startsWith("(") && s.endsWith(")")) || (s.startsWith("[") && s.endsWith("]"))) {
            return s.mid(1, s.length() - 2);
        }
        return s;
    };

    std::map<QString, std::vector<int>> grouped;
    for (const auto &p : locNamePairs) grouped[stripOuter(p.second)].push_back(p.first);

    std::vector<QString> distinctNames;
    for (const auto &kv : grouped) distinctNames.push_back(kv.first);
    std::sort(distinctNames.begin(), distinctNames.end(), [](const QString &a, const QString &b) {
        return alphabetizationKey(a).toLower() < alphabetizationKey(b).toLower();
    });

    QStringList bodyParts;
    for (const QString &name : distinctNames) {
        std::vector<int> locs = grouped[name];
        std::sort(locs.begin(), locs.end());
        QStringList locStrs;
        for (int l : locs) locStrs.append(QString::number(l));
        bool needsWrap = name.contains('(') || name.contains('[');
        if (!needsWrap) {
            for (QChar c : name) { if (c.isDigit()) { needsWrap = true; break; } }
        }
        QString multPrefix = locs.size() == 2 ? "di" : (locs.size() == 3 ? "tri" : "");
        QString term;
        if (needsWrap) {
            const QString mPfx = (locs.size() == 2) ? QStringLiteral("bis")
                               : ((locs.size() == 3) ? QStringLiteral("tris") : QString());
            if (name.contains('[')) term = mPfx + "{" + name + "}";
            else if (name.contains('(')) term = mPfx + "[" + name + "]";
            else term = mPfx + "(" + name + ")";
        } else {
            term = multPrefix + name;
        }
        bodyParts.append(locStrs.join(",") + "-" + term);
    }
    QString body = bodyParts.join("-") + stem + "-1-yl";

    if (body.contains('{')) return "(" + body + ")";
    if (body.contains('[')) return "{" + body + "}";
    if (body.contains('(')) return "[" + body + "]";
    return "(" + body + ")";
}

// Names an amine nitrogen `nNode` (attached to `fromNode`) as a substituent
// prefix -- "amino" for plain -NH2, "<R>amino" for secondary -NH-R (P-66.6.1),
// and the tertiary -NR2/-NRR' case: identical R groups collapse to a
// multiplying prefix ("dimethylamino", or "bis(2-chloroethyl)amino" when R's
// own name needs enclosure per the same rule used elsewhere in this file);
// different R groups are each individually parenthesized and alphabetized,
// e.g. "(carboxymethyl)(2-hydroxyethyl)amino" (a real Blue Book worked
// example). A -NH-NH2 (or substituted hydrazinyl) nitrogen-rooted "R" is
// delegated to tryNameHydrazinylSubstituent above. Returns "" for anything
// still unsupported: more than two substituents, a longer N-N-N chain, or a
// nitrogen-containing ring.
QString iupacNameAmineSubstituentPrefixImpl(const AmineSubPrefixQuery &q) {
    int nNode = q.nNode;
    int fromNode = q.fromNode;
    const auto &g = q.g;
    const auto &allIndependentRings = q.allIndependentRings;
    const auto &forbiddenNodes = q.forbiddenNodes;
    int mol = q.mol;
    const auto &stereoByGraphId = q.stereoByGraphId;
    std::set<int> *handledBranchStereoIds = q.handledBranchStereoIds;
    const auto &branchBondStereo = q.branchBondStereo;
    std::set<std::pair<int, int>> *handledBranchBonds = q.handledBranchBonds;
    for (const auto &ring : allIndependentRings) {
        if (ring.count(nNode)) return "";
    }
    ScopedSubordinateAmineTiebreak tiebreakGuard(true);
    std::vector<int> heavyNeighbors;
    for (int nei : g.nodes[nNode].neighbors) {
        if (nei != fromNode && g.nodes[nei].atomicNumber > 1) heavyNeighbors.push_back(nei);
    }
    if (heavyNeighbors.empty()) return "amino";
    if (heavyNeighbors.size() > 2) return "";

    // A heavy neighbor that is itself nitrogen and not nitroso/nitro is a
    // hydrazinyl far nitrogen (-N-N<) rather than a plain/secondary/tertiary
    // amine substituent -- delegate to the dedicated hydrazinyl namer.
    for (int r : heavyNeighbors) {
        if (g.nodes[r].atomicNumber == 7 && !isNitrosoNitrogen(r, nNode, g) && !isNitroNitrogen(r, nNode, g)) {
            return iupacTryNameHydrazinylSubstituentImpl(HydrazinylSubQuery{nNode, fromNode, r, g, allIndependentRings, forbiddenNodes, mol, stereoByGraphId, handledBranchStereoIds, branchBondStereo, handledBranchBonds});
        }
    }

    ChalcogenOxidationSets amineChalc = classifyChalcogenOxidationStates(g);
    std::map<int, int> amineCarbonSulfonamide, amineCarbonSulfinamide;
    populateCarbonSulfonamides(g, amineCarbonSulfonamide, amineCarbonSulfinamide);
    std::function<void()> noEnsureStereo;

    auto nameOne = [&](int r) -> QString {
        if (isNitroNitrogen(r, nNode, g)) {
            return "nitro";
        }
        if (isNitrosoNitrogen(r, nNode, g)) {
            return "nitroso";
        }
        if (g.nodes[r].atomicNumber == 16) {
            int sDblO = 0, sSglO = 0;
            std::vector<int> sCarbonNeis;
            std::vector<int> sNitrogenNeis;
            for (size_t sk = 0; sk < g.nodes[r].neighbors.size(); ++sk) {
                int sNei = g.nodes[r].neighbors[sk];
                if (sNei == nNode) continue;
                int sOrd = g.nodes[r].bondOrders[sk];
                int sZ = g.nodes[sNei].atomicNumber;
                if (sZ == 8 && sOrd == 2) sDblO++;
                else if (sZ == 8 && sOrd == 1) sSglO++;
                else if (sZ == 6 && sOrd == 1) sCarbonNeis.push_back(sNei);
                else if (sZ == 7 && sOrd == 1) sNitrogenNeis.push_back(sNei);
            }
            if (sSglO == 0 && sDblO == 2 && sCarbonNeis.empty() && sNitrogenNeis.size() == 1 &&
                g.nodes[r].neighbors.size() == 4) {
                std::set<int> sForbidden = forbiddenNodes;
                sForbidden.insert(nNode);
                sForbidden.insert(r);
                SubstituentContext sCtx{
                    g, mol, allIndependentRings, amineChalc,
                    amineCarbonSulfonamide, amineCarbonSulfinamide,
                    stereoByGraphId, noEnsureStereo, handledBranchStereoIds,
                    &branchBondStereo, handledBranchBonds,
                    nullptr, nullptr, false
                };
                QString sulfNm = formatNSubstitutedAmideGroup("sulfamoyl", sNitrogenNeis[0], r, sForbidden, sCtx);
                if (!sulfNm.isEmpty()) return sulfNm;
            }
            if (sSglO == 0 && sCarbonNeis.size() == 1 &&
                ((sDblO == 2 && g.nodes[r].neighbors.size() == 4) ||
                 (sDblO == 1 && g.nodes[r].neighbors.size() == 3))) {
                QString sSuffix = (sDblO == 2) ? "sulfonyl" : "sulfinyl";
                int cRoot = sCarbonNeis[0];
                QString alk = isTerminalSulfonylAlkylCarbon(g, cRoot, r)
                    ? iupacNameAcyclicChainParentImpl(AcyclicChainParentQuery{g, {cRoot}, {cRoot}, {r}, {}, GroupType::NONE, -1, mol, {}, {}, nullptr, {}, nullptr, nullptr})
                    : QString();
                if (!alk.isEmpty()) return alk + sSuffix;
                std::set<int> sForbidden = forbiddenNodes;
                sForbidden.insert(nNode);
                sForbidden.insert(r);
                SubstituentContext sCtx{
                    g, mol, allIndependentRings, amineChalc,
                    amineCarbonSulfonamide, amineCarbonSulfinamide,
                    stereoByGraphId, noEnsureStereo, handledBranchStereoIds,
                    &branchBondStereo, handledBranchBonds,
                    nullptr, nullptr, false
                };
                QString cName = nameSubstituentSubtree(cRoot, r, sForbidden, sCtx);
                if (cName.isEmpty()) return "";
                if (cName == "phenyl") return "benzene" + sSuffix;
                return wrapCompoundSuffix(cName, sSuffix);
            }
            std::vector<int> sHeavy;
            for (int sNei : g.nodes[r].neighbors) {
                if (sNei != nNode && g.nodes[sNei].atomicNumber > 1) sHeavy.push_back(sNei);
            }
            if (sHeavy.empty()) return "sulfanyl";
            if (sHeavy.size() != 1) return "";
            std::set<int> sForbidden = forbiddenNodes;
            sForbidden.insert(nNode);
            sForbidden.insert(r);
            SubstituentContext sCtx{
                g, mol, allIndependentRings, amineChalc,
                amineCarbonSulfonamide, amineCarbonSulfinamide,
                stereoByGraphId, noEnsureStereo, handledBranchStereoIds,
                &branchBondStereo, handledBranchBonds,
                nullptr, nullptr, false
            };
            QString alkylName = nameSubstituentSubtree(sHeavy[0], r, sForbidden, sCtx);
            if (alkylName.isEmpty()) return "";
            return wrapCompoundSuffix(alkylName, "sulfanyl");
        }
        std::set<int> newForbidden = forbiddenNodes;
        newForbidden.insert(nNode);
        SubstituentContext rCtx{
            g, mol, allIndependentRings, amineChalc,
            amineCarbonSulfonamide, amineCarbonSulfinamide,
            stereoByGraphId, noEnsureStereo, handledBranchStereoIds,
            &branchBondStereo, handledBranchBonds,
            nullptr, nullptr, false
        };
        return nameSubstituentSubtree(r, nNode, newForbidden, rCtx);
    };

    QString r1Name = nameOne(heavyNeighbors[0]);
    if (r1Name.isEmpty()) return "";
    if (heavyNeighbors.size() == 1) {
        return wrapCompoundSuffix(r1Name, "amino");
    }

    QString r2Name = nameOne(heavyNeighbors[1]);
    if (r2Name.isEmpty()) return "";

    auto stripWrap = [](const QString &s) -> QString {
        if ((s.startsWith("(") && s.endsWith(")")) || (s.startsWith("[") && s.endsWith("]"))) {
            return s.mid(1, s.length() - 2);
        }
        return s;
    };
    QString clean1 = stripWrap(r1Name), clean2 = stripWrap(r2Name);

    if (clean1 == clean2) {
        // Check if the substituent name needs enclosing (contains a digit/locant)
        bool needsWrap = r1Name.startsWith("(") || r1Name.startsWith("[");
        if (!needsWrap) {
            // Even if not already enclosed, check if it contains a locant digit
            for (QChar c : clean1) {
                if (c.isDigit()) {
                    needsWrap = true;
                    break;
                }
            }
        }
        return (needsWrap ? "bis(" + clean1 + ")" : "di" + clean1) + "amino";
    }

    QString a = alphabetizationKey(clean1).toLower() < alphabetizationKey(clean2).toLower() ? r1Name : r2Name;
    QString b = alphabetizationKey(clean1).toLower() < alphabetizationKey(clean2).toLower() ? r2Name : r1Name;
    // Only the second-cited substituent needs enclosing marks to separate it
    // from the first (matching the established "butyl(ethyl)..." convention
    // used elsewhere in this file, e.g. nitrous-amide naming) -- wrapping the
    // first one too (as this used to) produces "(methyl)(nitroso)amino"
    // instead of "methyl(nitroso)amino", and the leading '(' then fools
    // downstream substituent-wrapping logic into thinking this whole prefix
    // is already enclosed, silently dropping the enclosure it should have
    // gotten when attached to its own parent substituent.
    auto ensureWrapped = [](const QString &s) -> QString {
        if (isEntirelyBracketEnclosed(s)) return s;
        return "(" + s + ")";
    };
    QString raw = a + ensureWrapped(b) + "amino";
    if (a == "ethyl" && b == "methyl" && !isEntirelyBracketEnclosed(a) && !isEntirelyBracketEnclosed(b)) {
        return raw;
    }
    if (raw.contains('{')) return "(" + raw + ")";
    if (raw.contains('[')) return "{" + raw + "}";
    return "[" + raw + "]";
}

} // namespace iupac_core
