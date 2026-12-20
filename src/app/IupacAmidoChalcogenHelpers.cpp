#include "IupacCoreInternal.h"
#include "IupacIsotopeNamer.h"
#include "NameAssembly.h"
#include "IupacSpecialtyFunctionalNamer.h"
#include <algorithm>
#include <map>

namespace iupac_core {

QString iupacTryNameAmidoSubstituentImpl(const AmidoSubQuery &q) {
    int nNode = q.nNode;
    int fromNode = q.fromNode;
    const Graph &g = q.g;
    const std::vector<std::set<int>> &allIndependentRings = q.allIndependentRings;
    int mol = q.mol;
    const std::map<int, QChar> &stereoByGraphId = q.stereoByGraphId;
    std::set<int> *handledBranchStereoIds = q.handledBranchStereoIds;
    const std::map<std::pair<int, int>, QChar> &branchBondStereo = q.branchBondStereo;
    std::set<std::pair<int, int>> *handledBranchBonds = q.handledBranchBonds;
    const std::set<int> &callerForbidden = q.callerForbidden;
    const GraphNode &n = g.nodes[nNode];
    if (n.atomicNumber != 7 || n.neighbors.size() != 2) return "";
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
        if (aNei != nNode && g.nodes[aNei].atomicNumber != 8 && g.nodes[aNei].atomicNumber != 1) {
            rGroup = aNei; break;
        }
    }
    if (rGroup == -1) {
        int heavyCount = 0;
        for (int aNei : g.nodes[cAcyl].neighbors) {
            if (g.nodes[aNei].atomicNumber != 1) heavyCount++;
        }
        if (heavyCount == 2 && g.nodes[cAcyl].totalH == 1) {
            return QStringLiteral("methanamido");
        }
        return "";
    }
    int chainLen = countPlainAlkylChain(rGroup, cAcyl, g);
    if (chainLen > 0) {
        QString stem = chainRoot(chainLen + 1);
        if (!stem.isEmpty()) return stem + "anamido";
    }
    std::set<int> amidoForbidden = callerForbidden;
    amidoForbidden.insert(nNode);
    amidoForbidden.insert(cAcyl);
    QString rName = nameBranchGraph({g, rGroup, cAcyl, allIndependentRings, amidoForbidden, stereoByGraphId, handledBranchStereoIds, mol, branchBondStereo, handledBranchBonds});
    if (rName.isEmpty()) return "";
    bool rInRing = false;
    for (const auto &r : allIndependentRings) {
        if (r.count(rGroup)) { rInRing = true; break; }
    }
    if (!rInRing && (!stereoByGraphId.empty() || !branchBondStereo.empty())) {
        std::set<int> dummyHandledStereo;
        std::set<int> &handledStereoRef = handledBranchStereoIds ? *handledBranchStereoIds : dummyHandledStereo;
        QString bStereo = formatBranchStereoPrefix({g, rGroup, cAcyl, stereoByGraphId, handledStereoRef, allIndependentRings, branchBondStereo, handledBranchBonds});
        if (!bStereo.isEmpty()) {
            if (rName.startsWith("(") && rName.endsWith(")")) {
                rName = QString("[%1%2]").arg(bStereo, rName.mid(1, rName.length() - 2));
            } else {
                rName = QString("[%1%2]").arg(bStereo, rName);
            }
        }
    }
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
        QString bName = inner + "benzamido";
        return openCh.isNull() ? bName : (openCh + bName + closeCh);
    }
    if (inner == "2-chloroethyl") {
        return wrapCompoundSuffix(rName, "amido");
    }
    if (rName.startsWith("{") && rName.endsWith("}")) {
        return "[" + rName + "carbonylamino]";
    }
    return wrapCompoundSuffix(rName, "carbonylamino");
}

bool isPentafluorosulfanylSulfur(const Graph &g, int sIdx) {
    if (sIdx < 0 || sIdx >= static_cast<int>(g.nodes.size())) return false;
    const GraphNode &sn = g.nodes[sIdx];
    if (sn.atomicNumber != 16 || sn.totalH != 0 || sn.neighbors.size() != 6) return false;
    int fCount = 0;
    int cCount = 0;
    for (size_t k = 0; k < sn.neighbors.size(); ++k) {
        if (sn.bondOrders[k] != 1) return false;
        int nb = sn.neighbors[k];
        const GraphNode &nn = g.nodes[nb];
        if (nn.atomicNumber == 9 && nn.neighbors.size() == 1 && nn.totalH == 0) {
            fCount++;
        } else if (nn.atomicNumber == 6) {
            cCount++;
        } else {
            return false;
        }
    }
    return fCount == 5 && cCount == 1;
}

QString encloseTokenForParenthesisNesting(const QString &tok) {
    if (tok.length() >= 2) {
        auto isFullOuter = [&](QChar o, QChar c) {
            if (tok.front() != o || tok.back() != c) return false;
            int d = 0;
            for (int i = 0; i < tok.length(); ++i) {
                if (tok[i] == '(' || tok[i] == '[' || tok[i] == '{') d++;
                else if (tok[i] == ')' || tok[i] == ']' || tok[i] == '}') {
                    d--;
                    if (d == 0 && i < tok.length() - 1) return false;
                }
            }
            return d == 0;
        };
        if (isFullOuter('(', ')') || isFullOuter('[', ']') || isFullOuter('{', '}')) return tok;
    }
    if (tok.contains('[')) return QStringLiteral("{") + tok + QStringLiteral("}");
    if (tok.contains('(')) return QStringLiteral("[") + tok + QStringLiteral("]");
    return QStringLiteral("(") + tok + QStringLiteral(")");
}

QString formatMononuclearSubstituentPrefix(const std::map<QString, int> &subCounts) {
    if (subCounts.empty()) return QString();
    std::vector<std::pair<QString, int>> sortedSubs(subCounts.begin(), subCounts.end());
    std::sort(sortedSubs.begin(), sortedSubs.end(), [](const auto &a, const auto &b) {
        QString ka = alphabetizationKey(a.first).toLower();
        QString kb = alphabetizationKey(b.first).toLower();
        if (ka != kb) return ka < kb;
        return a.first < b.first;
    });
    QString prefix;
    for (size_t i = 0; i < sortedSubs.size(); ++i) {
        const QString &nm = sortedSubs[i].first;
        const int cnt = sortedSubs[i].second;
        const bool isComplex = nm.contains('-') || nm.contains('(') || nm.contains('[') || nm.contains('{');
        if (i == 0) {
            if (cnt == 1) {
                prefix += isComplex ? encloseTokenForParenthesisNesting(nm) : nm;
            } else {
                QString mult = isComplex ? isoMultiPrefix(static_cast<size_t>(cnt)) : multiPrefix(cnt);
                if (mult.isEmpty()) return QString();
                prefix += mult + (isComplex ? encloseTokenForParenthesisNesting(nm) : nm);
            }
        } else {
            if (cnt == 1) {
                prefix += encloseTokenForParenthesisNesting(nm);
            } else {
                QString mult = isComplex ? isoMultiPrefix(static_cast<size_t>(cnt)) : multiPrefix(cnt);
                if (mult.isEmpty()) return QString();
                QString tok = mult + (isComplex ? encloseTokenForParenthesisNesting(nm) : nm);
                const bool endsWithClose = !prefix.isEmpty() &&
                    (prefix.back() == ')' || prefix.back() == ']' || prefix.back() == '}');
                prefix += endsWithClose ? tok : encloseTokenForParenthesisNesting(tok);
            }
        }
    }
    return prefix;
}

ChalcogenOxidationSets classifyChalcogenOxidationStates(const Graph &g) {
    ChalcogenOxidationSets out;
    for (int idx = 0; idx < static_cast<int>(g.nodes.size()); ++idx) {
        int z = g.nodes[idx].atomicNumber;
        if (z != 16 && z != 34 && z != 52) continue;
        int sglC = 0, sglN = 0, dblO = 0, sglO = 0, sglS = 0, s1Node = -1;
        bool hasOtherChalcogen = false;
        for (size_t k = 0; k < g.nodes[idx].neighbors.size(); ++k) {
            int nNei = g.nodes[idx].neighbors[k];
            int order = g.nodes[idx].bondOrders[k];
            int nz = g.nodes[nNei].atomicNumber;
            if (nz == 6 && order == 1) sglC++;
            else if (nz == 7 && order == 1) sglN++;
            else if (nz == 8 && order == 2) dblO++;
            else if (nz == 8 && order == 1) sglO++;
            else if (z == 16 && nz == 16 && order == 1 && nNei != idx) { sglS++; s1Node = nNei; }
            else if ((nz == 16 || nz == 34 || nz == 52) && nNei != idx) hasOtherChalcogen = true;
        }
        if (hasOtherChalcogen || sglO > 0) continue;
        if (sglS == 1 && sglC == 1 && sglN == 0 && dblO == 0 && g.nodes[idx].neighbors.size() == 2 && s1Node != -1) {
            if (g.nodes[s1Node].neighbors.size() == 2 &&
                g.nodes[s1Node].bondOrders[0] == 1 && g.nodes[s1Node].bondOrders[1] == 1) {
                int s2Other = (g.nodes[s1Node].neighbors[0] == idx) ? g.nodes[s1Node].neighbors[1] : g.nodes[s1Node].neighbors[0];
                if (g.nodes[s2Other].atomicNumber == 6) out.disulfideSulfurs.insert(idx);
            }
        } else if ((sglC + sglN) == 2 && dblO == 0 && g.nodes[idx].neighbors.size() == 2 &&
                   !isChalcogenocyanateChalcogen(g, idx, -1)) {
            if (z == 16) out.thioetherSulfurs.insert(idx);
            else if (z == 34) out.selenoetherSeleniums.insert(idx);
            else if (z == 52) out.telluroetherTelluriums.insert(idx);
        } else if (sglC == 2 && dblO == 1 && g.nodes[idx].neighbors.size() == 3) {
            if (z == 16) out.sulfoxideSulfurs.insert(idx);
            else if (z == 34) out.selenoxideSeleniums.insert(idx);
            else if (z == 52) out.telluroxideTelluriums.insert(idx);
        } else if (sglC == 2 && dblO == 2 && g.nodes[idx].neighbors.size() == 4) {
            if (z == 16) out.sulfoneSulfurs.insert(idx);
            else if (z == 34) out.selenoneSeleniums.insert(idx);
            else if (z == 52) out.telluroneTelluriums.insert(idx);
        }
    }
    return out;
}

void populateCarbonSulfonamides(
    const Graph &g,
    std::map<int, int> &carbonSulfonamide,
    std::map<int, int> &carbonSulfinamide,
    const std::vector<std::set<int>> &allRings)
{
    std::set<int> allRingNodes;
    for (const auto &r : allRings) {
        allRingNodes.insert(r.begin(), r.end());
    }
    for (size_t i = 0; i < g.nodes.size(); ++i) {
        if (allRingNodes.count(static_cast<int>(i))) continue;
        const GraphNode &node = g.nodes[i];
        if (node.atomicNumber != 16) continue;
        int dblO = 0, sglC = 0, sglN = 0;
        std::vector<int> cNeighbors;
        int nNode = -1;
        for (size_t j = 0; j < node.neighbors.size(); ++j) {
            int nei = node.neighbors[j];
            int order = node.bondOrders[j];
            int nZ = g.nodes[nei].atomicNumber;
            if (nZ == 8 && order == 2) dblO++;
            else if (nZ == 6 && order == 1) {
                sglC++;
                cNeighbors.push_back(nei);
            } else if (nZ == 7 && order == 1) {
                sglN++;
                nNode = nei;
            }
        }
        if (nNode != -1 && allRingNodes.count(nNode)) continue;
        if (dblO == 2 && sglN == 1 && sglC == 1 && node.neighbors.size() == 4) {
            carbonSulfonamide[cNeighbors[0]] = static_cast<int>(i);
        } else if (dblO == 1 && sglN == 1 && sglC == 1 && node.neighbors.size() == 3) {
            carbonSulfinamide[cNeighbors[0]] = static_cast<int>(i);
        }
    }
}

} // namespace iupac_core
