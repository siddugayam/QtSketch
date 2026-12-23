#include "IupacCoreInternal.h"
#include "BondStereoPerception.h"
#include "NameAssembly.h"
#include "indigo.h"
#include <QRegularExpression>
#include <algorithm>
#include <set>

namespace iupac_core {

QString wrapCompoundSuffix(QString name, const QString &suffix) {
    if (name.isEmpty()) return "";
    if ((name.startsWith("(") && name.endsWith(")")) || (name.startsWith("[") && name.endsWith("]"))) {
        return "[(" + name.mid(1, name.length() - 2) + ")" + suffix + "]";
    }
    return name + suffix;
}

// Builds the "hydroxy(R)boranyl" borinic-acid substituent prefix (P-68.1.4.1,
// preferred prefix e.g. "hydroxy(methyl)boranyl"), pre-wrapped in its own
// enclosure since the name always contains an internal paren pair around R.
QString wrapBorinicSubstituent(QString otherName) {
    if (otherName.isEmpty()) return "";
    if ((otherName.startsWith("(") && otherName.endsWith(")")) || (otherName.startsWith("[") && otherName.endsWith("]"))) {
        otherName = otherName.mid(1, otherName.length() - 2);
    }
    return "[hydroxy(" + otherName + ")boranyl]";
}

// Counts the length of a plain, unbranched, saturated, all-carbon chain
// starting at `startNode` and walking away from `fromNode`. Returns 0 if
// `startNode` itself is not carbon, or -1 if the chain branches, contains a
// heteroatom, or has a double/triple bond anywhere along it (i.e. it is not a
// simple substituent name like "methyl"/"ethyl"/"propyl").
int countPlainAlkylChain(int startNode, int fromNode, const Graph &g) {
    if (g.nodes[startNode].atomicNumber != 6) return 0;
    int count = 0;
    int prev = fromNode;
    int cur = startNode;
    while (true) {
        const GraphNode &node = g.nodes[cur];
        if (node.atomicNumber != 6) return -1;
        int nextNode = -1;
        for (size_t k = 0; k < node.neighbors.size(); ++k) {
            int nei = node.neighbors[k];
            if (nei == prev) continue;
            if (node.bondOrders[k] != 1) return -1;
            if (g.nodes[nei].atomicNumber == 1) continue;
            if (nextNode != -1) return -1; // branching
            nextNode = nei;
        }
        ++count;
        if (nextNode == -1) return count; // terminal carbon reached
        prev = cur;
        cur = nextNode;
    }
}

// Counts every carbon atom in the connected carbon-only subtree reachable
// from `startNode`, walking away from `fromNode` (the single back-edge is
// never re-crossed). Unlike countPlainAlkylChain, branching and unsaturation
// are both fine here -- this exists purely as an atom-accounting cross-check
// alongside nameBranchGraph / nameAcyclicChainParentWithSubstituents, which
// already reject (return "") anything they can't actually name, so a
// mismatch here can only mean a genuinely separate, unnamed functional
// group elsewhere in the molecule.
int countCarbonSubtree(int startNode, int fromNode, const Graph &g) {
    if (startNode < 0 || g.nodes[startNode].atomicNumber != 6) return 0;
    std::vector<bool> visited(g.nodes.size(), false);
    visited[startNode] = true;
    if (fromNode >= 0 && fromNode < static_cast<int>(g.nodes.size())) visited[fromNode] = true;
    std::vector<int> stack = {startNode};
    int count = 0;
    while (!stack.empty()) {
        int cur = stack.back();
        stack.pop_back();
        ++count;
        for (int nei : g.nodes[cur].neighbors) {
            if (visited[nei]) continue;
            if (g.nodes[nei].atomicNumber != 6) continue;
            visited[nei] = true;
            stack.push_back(nei);
        }
    }
    return count;
}

// Joins an N-/N'-substituent prefix directly against a chain-parent name
// built by nameAcyclicChainParentWithSubstituents. That parent name may
// itself start with a locant digit (e.g. "2-methylpropanamide", when the
// acyl/alkyl chain carries its own branch) -- IUPAC always separates a
// locant from an adjoining letter/substituent name with a hyphen, so a
// digit-led parent needs one inserted; a letter-led parent (the common
// unbranched case, e.g. "ethanamide") is fused directly, matching existing
// pinned output.
QString joinPrefixAndParent(const QString &prefix, const QString &parentName) {
    if (!parentName.isEmpty() && parentName.at(0).isDigit()) return prefix + "-" + parentName;
    return prefix + parentName;
}

// Structural check + construction for an acyloxy substituent (-O-CO-R)
// singly bonded to `fromNode`. Returns an empty string if `oNode` is not an
// unsubstituted acyloxy oxygen. Mirrors the equivalent logic already used
// inside nameRingAsSubstituent.

QString iupacTryNameAcyloxySubstituentImpl(const AcyloxySubQuery &q) {
    int oNode = q.oNode;
    int fromNode = q.fromNode;
    const Graph &g = q.g;
    const std::vector<std::set<int>> &allIndependentRings = q.allIndependentRings;
    int mol = q.mol;
    const std::map<int, QChar> &stereoByGraphId = q.stereoByGraphId;
    std::set<int> *handledBranchStereoIds = q.handledBranchStereoIds;
    const std::map<std::pair<int, int>, QChar> &branchBondStereo = q.branchBondStereo;
    std::set<std::pair<int, int>> *handledBranchBonds = q.handledBranchBonds;
    const GraphNode &n = g.nodes[oNode];
    if (n.atomicNumber != 8 || n.neighbors.size() != 2) return "";
    int cAcyl = -1;
    for (int nNei : n.neighbors) {
        if (nNei != fromNode && g.nodes[nNei].atomicNumber == 6) {
            for (size_t k = 0; k < g.nodes[nNei].neighbors.size(); ++k) {
                int cNei = g.nodes[nNei].neighbors[k];
                if (g.nodes[cNei].atomicNumber == 8 && g.nodes[nNei].bondOrders[k] == 2) {
                    cAcyl = nNei; break;
                }
            }
        }
    }
    if (cAcyl == -1) return "";
    int rGroup = -1;
    for (int aNei : g.nodes[cAcyl].neighbors) {
        if (aNei != oNode && g.nodes[aNei].atomicNumber != 8) {
            rGroup = aNei; break;
        }
    }
    if (rGroup == -1) return "";
    int chainLen = countPlainAlkylChain(rGroup, cAcyl, g);
    if (chainLen > 0) {
        QString stem = chainRoot(chainLen + 1);
        if (!stem.isEmpty()) return stem + "anoyloxy";
    }
    QString rName = nameBranchGraph({g, rGroup, cAcyl, allIndependentRings, {cAcyl},
                                    stereoByGraphId, handledBranchStereoIds, mol,
                                    branchBondStereo, handledBranchBonds});
    if (rName.isEmpty()) return "";
    rName = spliceAcyclicBranchStereo({rName, g, rGroup, cAcyl, allIndependentRings,
                                      stereoByGraphId, handledBranchStereoIds,
                                      branchBondStereo, handledBranchBonds});
    QChar openCh, closeCh;
    QString inner = rName;
    if ((inner.startsWith("(") && inner.endsWith(")")) ||
        (inner.startsWith("[") && inner.endsWith("]")) ||
        (inner.startsWith("{") && inner.endsWith("}"))) {
        openCh = inner.front();
        closeCh = inner.back();
        inner = inner.mid(1, inner.length() - 2);
    }
    if (inner.endsWith("phenyl")) {
        inner.chop(6);
        QString bName = inner + "benzoyloxy";
        return openCh.isNull() ? bName : (openCh + bName + closeCh);
    }
    return wrapCompoundSuffix(rName, "carbonyloxy");
}

std::vector<std::set<int>> collectSmallRingIndigoSets(int mol) {
    std::vector<std::set<int>> smallRings;
    int rIter = indigoIterateSSSR(mol);
    if (rIter < 0) return smallRings;
    int ring = 0;
    while ((ring = indigoNext(rIter)) > 0) {
        std::set<int> atoms;
        int aIter = indigoIterateAtoms(ring);
        if (aIter >= 0) {
            int a = 0;
            while ((a = indigoNext(aIter)) > 0) {
                atoms.insert(indigoIndex(a));
                indigoFree(a);
            }
            indigoFree(aIter);
        }
        indigoFree(ring);
        if (atoms.size() < 8) smallRings.push_back(std::move(atoms));
    }
    indigoFree(rIter);
    return smallRings;
}

std::vector<std::pair<int, int>> collectMarkedCisTransBonds(int mol) {
    std::vector<std::pair<int, int>> marked;
    int bIter = indigoIterateBonds(mol);
    if (bIter < 0) return marked;
    int b = 0;
    while ((b = indigoNext(bIter)) != 0) {
        if (b == -1) break;
        int st = indigoBondStereo(b);
        if (st == INDIGO_CIS || st == INDIGO_TRANS) {
            int s1 = indigoSource(b), s2 = indigoDestination(b);
            int i1 = indigoIndex(s1), i2 = indigoIndex(s2);
            indigoFree(s1);
            indigoFree(s2);
            marked.push_back({std::min(i1, i2), std::max(i1, i2)});
        }
        indigoFree(b);
    }
    indigoFree(bIter);
    return marked;
}

bool molHasStereoOrCisTrans(int mol) {
    if (mol <= 0) return true;
    if (indigoCountStereocenters(mol) > 0) return true;
    const std::vector<std::pair<int, int>> marked = collectMarkedCisTransBonds(mol);
    if (marked.empty()) return false;

    // A double bond in a ring of under 8 atoms can only be cis, so its slash
    // marks carry no E/Z information. Filter before computing CIP.
    const std::vector<std::set<int>> smallRings = collectSmallRingIndigoSets(mol);
    std::vector<std::pair<int, int>> candidates;
    for (const auto &bond : marked) {
        bool inSmallRing = false;
        for (const auto &r : smallRings) {
            if (r.count(bond.first) && r.count(bond.second)) { inSmallRing = true; break; }
        }
        if (!inSmallRing) candidates.push_back(bond);
    }
    if (candidates.empty()) return false;

    const auto cip = computeIndigoBondCIP(mol);
    for (const auto &bond : candidates) {
        if (cip.count(bond)) return true;
    }
    return false;
}

// True if a name carries any stereodescriptor: CIP or E/Z in parentheses such as (1R,2S),
// [(1S)-...] or (2E), or a word prefix such as cis-, rel-, D- or L-.
bool nameHasStereoDescriptor(const QString &name) {
    static const QRegularExpression reIsotope(R"(\[\d+[A-Z][a-z]?\])");
    static const QRegularExpression reCip(
        R"([\(,](?:\d+[a-z]?'*)?(?:RS|SR|Ra|Sa|R|S|E|Z|r|s|M|P)\*?(?=[,\)]))");
    static const QRegularExpression reWord(
        R"((?:^|[\s(\[-])(?:cis|trans|rel|rac|endo|exo|syn|anti|meso|D|L|DL)-)");
    QString withoutIsotopes = name;
    withoutIsotopes.remove(reIsotope);
    return reCip.match(withoutIsotopes).hasMatch() || reWord.match(withoutIsotopes).hasMatch() ||
           withoutIsotopes.contains(QChar(0x03B1)) || withoutIsotopes.contains(QChar(0x03B2));
}

bool cloneHasEffectiveCipCenter(int clone) {
    if (clone <= 0 || indigoCountStereocenters(clone) <= 0) return false;
    int work = indigoClone(clone);
    if (work < 0) return true;
    bool refused = false;
    const auto cip = computeAtomCIP(work, &refused);
    const bool has = !cip.empty() || (refused && hasUnresolvedAbsStereocenter(work, cip));
    indigoFree(work);
    return has;
}

bool molHasEffectiveCipStereo(int mol) {
    if (mol <= 0) return false;
    int clone = indigoClone(mol);
    if (clone < 0) return true;
    if (cloneHasEffectiveCipCenter(clone)) {
        indigoFree(clone);
        return true;
    }
    bool hasReal = false;
    const auto marked = collectMarkedCisTransBonds(clone);
    if (!marked.empty()) {
        const auto smallRings = collectSmallRingIndigoSets(clone);
        const auto cip = computeIndigoBondCIP(clone);
        for (const auto &bond : marked) {
            bool inSmall = false;
            for (const auto &r : smallRings) {
                if (r.count(bond.first) && r.count(bond.second)) { inSmall = true; break; }
            }
            if (!inSmall && cip.count(bond) > 0) { hasReal = true; break; }
        }
    }
    indigoFree(clone);
    return hasReal;
}


static bool isSimpleUnsubstitutedSubstituentPrefix(const QString &name) {
    if (name.isEmpty()) return false;
    for (QChar ch : name) {
        if (ch < QLatin1Char('a') || ch > QLatin1Char('z')) return false;
    }
    static const std::set<QString> kSimplePrefixes = []() {
        std::set<QString> s{
            QStringLiteral("fluoro"), QStringLiteral("chloro"), QStringLiteral("bromo"), QStringLiteral("iodo"),
            QStringLiteral("hydroxy"), QStringLiteral("amino"), QStringLiteral("imino"), QStringLiteral("nitro"),
            QStringLiteral("nitroso"), QStringLiteral("nitrooxy"), QStringLiteral("cyano"), QStringLiteral("isocyano"),
            QStringLiteral("cyanato"), QStringLiteral("isocyanato"), QStringLiteral("thiocyanato"), QStringLiteral("isothiocyanato"),
            QStringLiteral("selenocyanato"), QStringLiteral("isoselenocyanato"), QStringLiteral("tellurocyanato"), QStringLiteral("isotellurocyanato"),
            QStringLiteral("azido"), QStringLiteral("oxo"), QStringLiteral("thioxo"), QStringLiteral("seleno"), QStringLiteral("telluro"),
            QStringLiteral("sulfanyl"), QStringLiteral("sulfinyl"), QStringLiteral("sulfonyl"), QStringLiteral("sulfo"), QStringLiteral("sulfino"),
            QStringLiteral("phosphono"), QStringLiteral("arsono"), QStringLiteral("borono"), QStringLiteral("carboxy"),
            QStringLiteral("carbamoyl"), QStringLiteral("carbamothioyl"), QStringLiteral("carbamimidoyl"), QStringLiteral("sulfamoyl"),
            QStringLiteral("formyl"), QStringLiteral("acetyl"), QStringLiteral("benzoyl"), QStringLiteral("hydrazinyl"),
            QStringLiteral("hydrazono"), QStringLiteral("diazenyl"), QStringLiteral("hydroperoxy"), QStringLiteral("selenono"),
            QStringLiteral("selenino"), QStringLiteral("tellurono"), QStringLiteral("tellurino"), QStringLiteral("silanyl"),
            QStringLiteral("disilanyl"), QStringLiteral("germanyl"), QStringLiteral("stannanyl"), QStringLiteral("plumbanyl"),
            QStringLiteral("phosphanyl"), QStringLiteral("arsanyl"), QStringLiteral("stibanyl"), QStringLiteral("bismuthanyl"),
            QStringLiteral("boranyl"), QStringLiteral("mercapto"), QStringLiteral("ethenyl"), QStringLiteral("ethynyl"),
            QStringLiteral("vinyl"), QStringLiteral("allyl"), QStringLiteral("methoxy"), QStringLiteral("ethoxy"),
            QStringLiteral("propoxy"), QStringLiteral("butoxy"), QStringLiteral("phenyl"), QStringLiteral("phenoxy"),
            QStringLiteral("benzyl"), QStringLiteral("benzyloxy"), QStringLiteral("naphthyl"), QStringLiteral("anthryl"),
            QStringLiteral("phenanthryl"), QStringLiteral("furyl"), QStringLiteral("thienyl"), QStringLiteral("pyrrolyl"),
            QStringLiteral("pyridyl"), QStringLiteral("piperidyl"), QStringLiteral("piperidinyl"), QStringLiteral("piperazinyl"),
            QStringLiteral("morpholinyl"), QStringLiteral("indolyl"), QStringLiteral("quinolyl"), QStringLiteral("isoquinolyl"),
            QStringLiteral("imidazolyl"), QStringLiteral("pyrazolyl"), QStringLiteral("oxazolyl"), QStringLiteral("thiazolyl")
        };
        for (int len = 1; len <= 100; ++len) {
            const QString r = chainRoot(len);
            if (r.isEmpty()) continue;
            s.insert(r + QLatin1String("yl"));
            s.insert(r + QLatin1String("ylidene"));
            s.insert(r + QLatin1String("ylidyne"));
            s.insert(r + QLatin1String("yloxy"));
            s.insert(r + QLatin1String("anoyl"));
            s.insert(r + QLatin1String("anoyloxy"));
            if (len >= 3) {
                s.insert(QLatin1String("cyclo") + r + QLatin1String("yl"));
                s.insert(QLatin1String("cyclo") + r + QLatin1String("ylidene"));
                s.insert(QLatin1String("cyclo") + r + QLatin1String("yloxy"));
            }
        }
        return s;
    }();
    return kSimplePrefixes.count(name) > 0;
}

QString formatMultipliedComplexOrSimpleSubstituent(int count, const QString &name) {
    if (count <= 1) return name;
    if (isSimpleUnsubstitutedSubstituentPrefix(name)) {
        return multiPrefix(count) + name;
    }
    const QString prefix = (count == 2) ? QStringLiteral("bis")
                         : ((count == 3) ? QStringLiteral("tris")
                                         : (multiPrefix(count) + QStringLiteral("kis")));
    if (isEntirelyBracketEnclosed(name)) {
        return prefix + name;
    }
    const bool hasBrackets = name.contains(QLatin1Char('[')) || name.contains(QLatin1Char(']'));
    const bool hasParens = name.contains(QLatin1Char('(')) || name.contains(QLatin1Char(')'));
    const QChar open = hasBrackets ? QLatin1Char('{') : (hasParens ? QLatin1Char('[') : QLatin1Char('('));
    const QChar close = hasBrackets ? QLatin1Char('}') : (hasParens ? QLatin1Char(']') : QLatin1Char(')'));
    return prefix + open + name + close;
}

} // namespace iupac_core
