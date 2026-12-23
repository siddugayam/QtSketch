#include "IupacCoreInternal.h"
#include "BondStereoPerception.h"
#include "NameAssembly.h"
#include <algorithm>

namespace iupac_core {

namespace {
bool substituentPrecedes(const QString &lhs, const QString &rhs) {
    const QString kl = alphabetizationKey(lhs).toLower();
    const QString kr = alphabetizationKey(rhs).toLower();
    return (kl != kr) ? (kl < kr) : (lhs < rhs);
}
} // namespace

// Names a diazenyl substituent (-N=N-R) reached as a substituent at `nNode`
// (an azo nitrogen singly bonded to `fromNode`). Per IUPAC P-68.3.1.3.2,
// the -N=N-R group is named as "<R>diazenyl" (e.g., methyldiazenyl, phenyldiazenyl).
// Returns "" on failure.
QString iupacTryNameDiazenylSubstituentImpl(const DiazenylSubQuery &q) {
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
    if (!isAzoNitrogen(nNode, fromNode, g)) return "";
    
    // Find the far nitrogen (the double-bonded nitrogen neighbor of nNode)
    int farNNode = -1;
    for (size_t k = 0; k < g.nodes[nNode].neighbors.size(); ++k) {
        int nn = g.nodes[nNode].neighbors[k];
        if (nn != fromNode && g.nodes[nn].atomicNumber == 7 && g.nodes[nNode].bondOrders[k] == 2) {
            farNNode = nn;
            break;
        }
    }
    if (farNNode == -1) return "";
    
    // Find the far carbon (the single-bonded carbon neighbor of farNNode)
    int farCNode = -1;
    for (size_t k = 0; k < g.nodes[farNNode].neighbors.size(); ++k) {
        int nn = g.nodes[farNNode].neighbors[k];
        if (nn != nNode && g.nodes[nn].atomicNumber == 6 && g.nodes[farNNode].bondOrders[k] == 1) {
            farCNode = nn;
            break;
        }
    }
    if (farCNode == -1) return "";
    
    // Build forbidden set including fromNode, nNode, and farNNode
    std::set<int> combinedForbidden = forbiddenNodes;
    combinedForbidden.insert(fromNode);
    combinedForbidden.insert(nNode);
    combinedForbidden.insert(farNNode);
    
    // Name the far side (R in -N=N-R)
    QString farName = iupacNameBranchGraph(BranchGraphQuery{g, farCNode, farNNode, allIndependentRings, combinedForbidden, stereoByGraphId, handledBranchStereoIds, mol, branchBondStereo, handledBranchBonds});
    if (!farName.isEmpty() && iupacBranchHasStereoOrCIP(BranchStereoCheckQuery{g, farCNode, farNNode, combinedForbidden, stereoByGraphId, branchBondStereo, handledBranchStereoIds, handledBranchBonds})) {
        farName = iupacSpliceAcyclicBranchStereoImpl(SpliceBranchStereoQuery{farName, g, farCNode, farNNode, allIndependentRings, stereoByGraphId, handledBranchStereoIds, branchBondStereo, handledBranchBonds});
    }
    if (farName.isEmpty()) return "";

    QString azoEz;
    auto bKey = std::make_pair(std::min(nNode, farNNode), std::max(nNode, farNNode));
    auto bIt = branchBondStereo.find(bKey);
    if (bIt != branchBondStereo.end()) {
        azoEz = QString(bIt->second);
    } else if (mol >= 0 && molHasStereoOrCisTrans(mol)) {
        const auto rawCip = computeIndigoBondCIP(mol);
        auto iKey = std::make_pair(std::min(g.nodes[nNode].indigoIdx, g.nodes[farNNode].indigoIdx),
                                   std::max(g.nodes[nNode].indigoIdx, g.nodes[farNNode].indigoIdx));
        auto rIt = rawCip.find(iKey);
        if (rIt != rawCip.end()) {
            azoEz = QString(rIt->second);
        }
    }
    if (!azoEz.isEmpty() && handledBranchBonds) {
        handledBranchBonds->insert(bKey);
    }
    
    // Strip outer parentheses/brackets if present and simple
    auto stripOuter = [](QString s) -> QString {
        if (isEntirelyBracketEnclosed(s)) return s.mid(1, s.length() - 2);
        return s;
    };
    QString cleanFarName = stripOuter(farName);
    QString stemBody;
    if (isEntirelyBracketEnclosed(farName)) {
        stemBody = cleanFarName + "diazenyl";
    } else {
        stemBody = farName + "diazenyl";
    }
    if (!azoEz.isEmpty()) {
        QString inner = QString("(%1)-%2").arg(azoEz, stemBody);
        if (inner.contains('[') || inner.contains('{')) {
            return "{" + inner + "}";
        }
        if (inner.contains('(')) {
            return "[" + inner + "]";
        }
        return "(" + inner + ")";
    }
    if (farName.startsWith("[") && farName.endsWith("]")) {
        return "[" + stemBody + "]";
    }
    return "(" + stemBody + ")";
}

bool isTriazenylNitrogen(int nNode, int fromNode, const Graph &g) {
    if (nNode < 0 || fromNode < 0 ||
        nNode >= static_cast<int>(g.nodes.size()) || fromNode >= static_cast<int>(g.nodes.size())) return false;
    const GraphNode &n1 = g.nodes[nNode];
    if (n1.atomicNumber != 7 || n1.totalH != 0 || n1.neighbors.size() != 2) return false;
    int midN = -1;
    for (size_t k = 0; k < n1.neighbors.size(); ++k) {
        if (n1.neighbors[k] == fromNode) {
            if (n1.bondOrders[k] != 1) return false;
        } else if (g.nodes[n1.neighbors[k]].atomicNumber == 7 && n1.bondOrders[k] == 2) {
            midN = n1.neighbors[k];
        }
    }
    if (midN == -1) return false;
    const GraphNode &n2 = g.nodes[midN];
    if (n2.totalH != 0 || n2.neighbors.size() != 2) return false;
    int farN = -1;
    for (size_t k = 0; k < n2.neighbors.size(); ++k) {
        int nb = n2.neighbors[k];
        if (nb != nNode && g.nodes[nb].atomicNumber == 7 && n2.bondOrders[k] == 1) {
            farN = nb;
            break;
        }
    }
    if (farN == -1 || farN == nNode || farN == fromNode) return false;
    int cCnt = 0;
    for (size_t k = 0; k < g.nodes[farN].neighbors.size(); ++k) {
        int nb = g.nodes[farN].neighbors[k];
        if (nb == midN || g.nodes[nb].atomicNumber == 1) continue;
        if (g.nodes[nb].atomicNumber != 6 || g.nodes[farN].bondOrders[k] != 1) return false;
        cCnt++;
    }
    return (cCnt >= 1 && cCnt <= 2);
}

QString iupacTryNameTriazenylSubstituentImpl(const DiazenylSubQuery &q) {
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
    if (!isTriazenylNitrogen(nNode, fromNode, g)) return "";
    int midN = -1;
    for (size_t k = 0; k < g.nodes[nNode].neighbors.size(); ++k) {
        int nn = g.nodes[nNode].neighbors[k];
        if (nn != fromNode && g.nodes[nn].atomicNumber == 7 && g.nodes[nNode].bondOrders[k] == 2) {
            midN = nn; break;
        }
    }
    if (midN == -1) return "";
    int farN = -1;
    for (size_t k = 0; k < g.nodes[midN].neighbors.size(); ++k) {
        int nn = g.nodes[midN].neighbors[k];
        if (nn != nNode && g.nodes[nn].atomicNumber == 7 && g.nodes[midN].bondOrders[k] == 1) {
            farN = nn; break;
        }
    }
    if (farN == -1) return "";
    for (const auto &r : allIndependentRings) {
        if (r.count(nNode) || r.count(midN) || r.count(farN)) return "";
    }
    std::set<int> combinedForbidden = forbiddenNodes;
    combinedForbidden.insert(fromNode);
    combinedForbidden.insert(nNode);
    combinedForbidden.insert(midN);
    combinedForbidden.insert(farN);

    std::vector<QString> farSubNames;
    for (size_t k = 0; k < g.nodes[farN].neighbors.size(); ++k) {
        int cNode = g.nodes[farN].neighbors[k];
        if (cNode == midN || g.nodes[cNode].atomicNumber == 1) continue;
        QString subNm = iupacNameBranchGraph(BranchGraphQuery{g, cNode, farN, allIndependentRings, combinedForbidden, stereoByGraphId, handledBranchStereoIds, mol, branchBondStereo, handledBranchBonds});
        if (!subNm.isEmpty() && iupacBranchHasStereoOrCIP(BranchStereoCheckQuery{g, cNode, farN, combinedForbidden, stereoByGraphId, branchBondStereo, handledBranchStereoIds, handledBranchBonds})) {
            subNm = iupacSpliceAcyclicBranchStereoImpl(SpliceBranchStereoQuery{subNm, g, cNode, farN, allIndependentRings, stereoByGraphId, handledBranchStereoIds, branchBondStereo, handledBranchBonds});
        }
        if (subNm.isEmpty()) return "";
        farSubNames.push_back(subNm);
    }
    if (farSubNames.empty()) return "";
    QString prefixPart;
    if (farSubNames.size() == 1) {
        prefixPart = "3-" + farSubNames[0];
    } else if (farSubNames[0] == farSubNames[1]) {
        bool complex = farSubNames[0].startsWith('(') || farSubNames[0].startsWith('[') || farSubNames[0].startsWith('{');
        prefixPart = "3,3-" + (complex ? ("bis" + farSubNames[0]) : ("di" + farSubNames[0]));
    } else {
        QString a = farSubNames[0];
        QString b = farSubNames[1];
        if (substituentPrecedes(b, a)) std::swap(a, b);
        prefixPart = "3-" + a + "-3-" + b;
    }

    QString triazEz;
    auto bKey = std::make_pair(std::min(nNode, midN), std::max(nNode, midN));
    auto bIt = branchBondStereo.find(bKey);
    if (bIt != branchBondStereo.end()) {
        triazEz = QString(bIt->second);
    } else if (mol >= 0 && molHasStereoOrCisTrans(mol)) {
        const auto rawCip = computeIndigoBondCIP(mol);
        auto iKey = std::make_pair(std::min(g.nodes[nNode].indigoIdx, g.nodes[midN].indigoIdx),
                                   std::max(g.nodes[nNode].indigoIdx, g.nodes[midN].indigoIdx));
        auto rIt = rawCip.find(iKey);
        if (rIt != rawCip.end()) {
            triazEz = QString(rIt->second);
        }
    }
    if (!triazEz.isEmpty() && handledBranchBonds) {
        handledBranchBonds->insert(bKey);
    }

    QString stemBody = prefixPart + "triaz-1-en-1-yl";
    if (!triazEz.isEmpty()) {
        QString inner = QString("(%1)-%2").arg(triazEz, stemBody);
        if (inner.contains('[')) return "{" + inner + "}";
        if (inner.contains('(')) return "[" + inner + "]";
        return "(" + inner + ")";
    }
    if (stemBody.contains('(')) return "[" + stemBody + "]";
    return "(" + stemBody + ")";
}

// Azo (diazene) and N-nitrosamine construction (below) early-return the fully
// assembled name the moment the R-N=N-R'/R2N-N=O pattern is found, bypassing
// the GroupType/seniority machinery entirely -- so unlike every other
// principal-group class, they never check whether some OTHER, more senior
// competing group exists elsewhere in the molecule before hijacking the
// whole name. Every GroupType senior to AMINE (which is where azo/
// nitrosamine's own amine nitrogen would otherwise classify) requires at
// least one heteroatom of its own (acid/ester/amide's O or N, nitrile's
// triple-bonded N, halide's halogen, etc.), so a plain heteroatom-count
// check is a safe, conservative proxy: if the molecule has more heteroatoms
// than the azo/nitrosamine core itself accounts for, there is a real risk of
// an unaccounted competing principal group elsewhere -- reject cleanly
// rather than risk silently hijacking the name (see the disclosed bug this
// closes: `O=NN(C)C1CCCCC1CCC(=O)O` was wrongly forced through the
// nitrosamine construction, discarding the coexisting, more senior
// carboxylic acid chain). This is deliberately conservative -- an unrelated
// extra plain amine/alcohol elsewhere would also (over-)trigger it -- but
// never produces a wrong name, only an honest rejection.

// Helper to detect if the molecule has any senior principal characteristic group
// (acid, ester, amide, sulfonic acid, etc.) that would outrank azo/nitrosamine as parent.
// This is used to decide whether tryNameAzoCompound/tryNameNitrosamine should return nullopt
// (allowing a senior group to be named as parent) or "" (genuine naming failure).
bool hasSeniorPrincipalGroup(const Graph &g) {
    // Check C(=O)(OH|OR|N|halide), S(=O)2(OH|N), and P(=O)(OH) (nitrile excluded deliberately).
    auto isHalide = [](int z) { return z == 9 || z == 17 || z == 35 || z == 53; };
    auto isProticO = [](const GraphNode &oNode) { return oNode.totalH >= 1 || oNode.neighbors.size() == 1; };
    for (const GraphNode &node : g.nodes) {
        if (node.atomicNumber == 6 || node.atomicNumber == 15) {
            bool hasTermDoubleO = false, hasOH = false, hasOAlkyl = false, hasN = false, hasHal = false;
            for (size_t j = 0; j < node.neighbors.size(); ++j) {
                const GraphNode &nb = g.nodes[node.neighbors[j]];
                int ord = node.bondOrders[j];
                if (nb.atomicNumber == 8 && ord == 2 && nb.neighbors.size() == 1) hasTermDoubleO = true;
                else if (nb.atomicNumber == 8 && ord == 1) {
                    if (isProticO(nb)) hasOH = true;
                    if (node.atomicNumber == 6) {
                        for (int oNei : nb.neighbors) if (g.nodes[oNei].atomicNumber == 6) hasOAlkyl = true;
                    }
                } else if (node.atomicNumber == 6 && ord == 1) {
                    if (nb.atomicNumber == 7) hasN = true;
                    else if (isHalide(nb.atomicNumber)) hasHal = true;
                }
            }
            if (hasTermDoubleO && (hasOH || (node.atomicNumber == 6 && (hasOAlkyl || hasN || hasHal)))) return true;
        } else if (node.atomicNumber == 16) {
            int doubleO = 0;
            bool hasProticOH = false, hasN = false;
            for (size_t j = 0; j < node.neighbors.size(); ++j) {
                const GraphNode &nb = g.nodes[node.neighbors[j]];
                int ord = node.bondOrders[j];
                if (nb.atomicNumber == 8 && ord == 2) doubleO++;
                else if (nb.atomicNumber == 8 && ord == 1 && isProticO(nb)) hasProticOH = true;
                else if (nb.atomicNumber == 7 && ord == 1) hasN = true;
            }
            if (doubleO >= 2 && (hasProticOH || hasN)) return true;
        }
    }
    return false;
}

int countHeteroatoms(const Graph &g) {
    int count = 0;
    for (const auto &node : g.nodes) {
        if (node.atomicNumber != 1 && node.atomicNumber != 6) count++;
    }
    return count;
}

namespace {
struct LocalGraphStereo {
    std::map<int, QChar> atomCip;
    std::map<std::pair<int, int>, QChar> bondCip;
    bool hasUnresolvedAbs = false;
};

LocalGraphStereo buildAzoNitrosamineStereo(const Graph &g,
                                           const std::vector<std::set<int>> &allRings,
                                           int mol) {
    LocalGraphStereo st;
    if (mol < 0 || !molHasStereoOrCisTrans(mol)) return st;
    std::map<int, int> indToG;
    for (size_t i = 0; i < g.nodes.size(); ++i) {
        if (g.nodes[i].indigoIdx >= 0) indToG[g.nodes[i].indigoIdx] = static_cast<int>(i);
    }
    bool boundedRefused = false;
    for (const auto &kv : computeAtomCIP(mol, &boundedRefused)) {
        const auto it = indToG.find(kv.first);
        if (it != indToG.end()) st.atomCip[it->second] = kv.second;
    }
    if (boundedRefused && hasUnresolvedGraphAbsCenter(mol, indToG, st.atomCip)) {
        st.hasUnresolvedAbs = true;
    }
    for (const auto &kv : computeIndigoBondCIP(mol)) {
        const auto it1 = indToG.find(kv.first.first);
        const auto it2 = indToG.find(kv.first.second);
        if (it1 == indToG.end() || it2 == indToG.end()) continue;
        const int u = std::min(it1->second, it2->second);
        const int v = std::max(it1->second, it2->second);
        bool inSmallRing = false;
        for (const auto &r : allRings) {
            if (r.size() < 8 && r.count(u) && r.count(v)) { inSmallRing = true; break; }
        }
        if (!inSmallRing) st.bondCip[{u, v}] = kv.second;
    }
    return st;
}

QString stripAzoOuterBrackets(const QString &s) {
    if (isEntirelyBracketEnclosed(s)) return s.mid(1, s.length() - 2);
    return s;
}

bool needsSecondSubstituentEnclosure(const QString &s) {
    if (s.startsWith('[')) return !isEntirelyBracketEnclosed(s);
    if (s.startsWith('(')) return !isEntirelyBracketEnclosed(s);
    return true;
}

QString encloseStereoLed(const QString &s) {
    if (s.startsWith(QLatin1Char('(')) && !isEntirelyBracketEnclosed(s)) {
        return s.contains(QLatin1Char('[')) ? (QLatin1Char('{') + s + QLatin1Char('}'))
                                            : (QLatin1Char('[') + s + QLatin1Char(']'));
    }
    return s;
}
} // namespace

std::optional<QString> tryNameAzoCompound(int cNode, int nNode, const Graph &g, const std::vector<std::set<int>> &allSSSRRings, int mol) {
    if (!isAzoNitrogen(nNode, cNode, g)) return std::nullopt;
    int farNNode = -1;
    for (int nn : g.nodes[nNode].neighbors) {
        if (nn != cNode && g.nodes[nn].atomicNumber == 7) {
            farNNode = nn; break;
        }
    }
    if (farNNode == -1) return std::nullopt;
    int farCNode = -1;
    for (int nn : g.nodes[farNNode].neighbors) {
        if (nn != nNode && g.nodes[nn].atomicNumber == 6) {
            farCNode = nn; break;
        }
    }
    if (farCNode == -1) return std::nullopt;
    if (countHeteroatoms(g) != 2) {
        if (hasSeniorPrincipalGroup(g)) {
            return std::nullopt;
        }
        bool hasRingAndPrimaryAmine = false;
        if (!allSSSRRings.empty()) {
            for (size_t i = 0; i < g.nodes.size(); ++i) {
                int ni = static_cast<int>(i);
                if (ni == nNode || ni == farNNode) continue;
                const auto &nd = g.nodes[i];
                if (nd.atomicNumber == 7 && nd.totalH >= 2 && nd.neighbors.size() == 1 &&
                    g.nodes[nd.neighbors[0]].atomicNumber == 6) {
                    hasRingAndPrimaryAmine = true;
                    break;
                }
            }
        }
        if (hasRingAndPrimaryAmine) {
            return std::nullopt;
        }
        return "";
    }

    const LocalGraphStereo st = buildAzoNitrosamineStereo(g, allSSSRRings, mol);
    if (st.hasUnresolvedAbs) return "";
    std::set<int> handledAtoms;
    std::set<std::pair<int, int>> handledBonds;
    const auto azoKey = std::make_pair(std::min(nNode, farNNode), std::max(nNode, farNNode));
    QChar azoEz;
    const auto ezIt = st.bondCip.find(azoKey);
    if (ezIt != st.bondCip.end()) {
        azoEz = ezIt->second;
        handledBonds.insert(azoKey);
    }
    auto nameAzoSub = [&](int subC, int subN, int otherN) -> QString {
        QString sub = iupacNameBranchGraph(BranchGraphQuery{
            g, subC, subN, allSSSRRings, {subN, otherN}, st.atomCip, &handledAtoms, mol, st.bondCip, &handledBonds});
        if (!sub.isEmpty() && (!st.atomCip.empty() || !st.bondCip.empty())) {
            sub = iupacSpliceAcyclicBranchStereoImpl(SpliceBranchStereoQuery{
                sub, g, subC, subN, allSSSRRings, st.atomCip, &handledAtoms, st.bondCip, &handledBonds});
        }
        return sub;
    };
    const QString name1 = nameAzoSub(cNode, nNode, farNNode);
    const QString name2 = nameAzoSub(farCNode, farNNode, nNode);
    if (name1.isEmpty() || name2.isEmpty()) return "";
    if (handledAtoms.size() < st.atomCip.size() || handledBonds.size() < st.bondCip.size()) return "";

    const QString clean1 = stripAzoOuterBrackets(name1);
    const QString clean2 = stripAzoOuterBrackets(name2);
    const QString ezPfx = azoEz.isNull() ? QString() : QString("(%1)-").arg(azoEz);
    if (clean1 == clean2) {
        return ezPfx + formatMultipliedComplexOrSimpleSubstituent(2, clean1) + "diazene";
    }
    QString a = clean1;
    QString b = clean2;
    if (substituentPrecedes(b, a)) std::swap(a, b);
    if (!b.isEmpty() && (b[0].isDigit() || b.startsWith('(') || b.startsWith('['))) {
        if (needsSecondSubstituentEnclosure(b)) {
            b = b.contains('(') ? ("[" + b + "]") : ("(" + b + ")");
        }
        return ezPfx + encloseStereoLed(a) + "-" + b + "diazene";
    }
    return ezPfx + encloseStereoLed(a) + "(" + b + ")diazene";
}

std::optional<QString> tryNameNitrosamine(int cNode, int nNode, const Graph &g, const std::vector<std::set<int>> &allSSSRRings, int mol) {
    int nitrosoNNode = -1;
    for (int nn : g.nodes[nNode].neighbors) {
        if (nn != cNode && isNitrosoNitrogen(nn, nNode, g)) {
            nitrosoNNode = nn;
            break;
        }
    }
    if (nitrosoNNode == -1) return std::nullopt;

    std::vector<int> cNeighbors;
    for (int nn : g.nodes[nNode].neighbors) {
        if (nn != nitrosoNNode && g.nodes[nn].atomicNumber == 6) {
            cNeighbors.push_back(nn);
        }
    }

    if (cNeighbors.size() + 1 != g.nodes[nNode].neighbors.size()) {
        return std::nullopt;
    }
    if (countHeteroatoms(g) != 3) {
        if (hasSeniorPrincipalGroup(g)) {
            return std::nullopt;
        }
        return "";
    }
    if (cNeighbors.size() != 1 && cNeighbors.size() != 2) return std::nullopt;
    if (cNeighbors.size() == 1 && cNeighbors[0] != cNode) return std::nullopt;

    const LocalGraphStereo st = buildAzoNitrosamineStereo(g, allSSSRRings, mol);
    if (st.hasUnresolvedAbs) return "";
    std::set<int> handledAtoms;
    std::set<std::pair<int, int>> handledBonds;
    std::vector<QString> subs;
    for (int cn : cNeighbors) {
        QString s = iupacNameBranchGraph(BranchGraphQuery{
            g, cn, nNode, allSSSRRings, {nNode, nitrosoNNode}, st.atomCip, &handledAtoms, mol, st.bondCip, &handledBonds});
        if (!s.isEmpty() && (!st.atomCip.empty() || !st.bondCip.empty())) {
            s = iupacSpliceAcyclicBranchStereoImpl(SpliceBranchStereoQuery{
                s, g, cn, nNode, allSSSRRings, st.atomCip, &handledAtoms, st.bondCip, &handledBonds});
        }
        if (s.isEmpty()) return "";
        subs.push_back(stripAzoOuterBrackets(s));
    }
    if (handledAtoms.size() < st.atomCip.size() || handledBonds.size() < st.bondCip.size()) return "";
    if (subs.size() == 1) return encloseStereoLed(subs[0]) + "nitrous amide";
    if (subs[0] == subs[1]) {
        return formatMultipliedComplexOrSimpleSubstituent(2, subs[0]) + "nitrous amide";
    }
    if (substituentPrecedes(subs[1], subs[0])) {
        std::swap(subs[0], subs[1]);
    }
    QString second = subs[1];
    if (needsSecondSubstituentEnclosure(second)) {
        second = second.contains('(') ? ("[" + second + "]") : ("(" + second + ")");
    }
    return encloseStereoLed(subs[0]) + second + "nitrous amide";
}

} // namespace iupac_core
