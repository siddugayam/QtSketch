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

QString nameSubstituentSubtree(
    int rootIdx,
    int parentIdx,
    const std::set<int> &forbiddenNodes,
    SubstituentContext &ctx)
{
    const Graph &g = ctx.g;
    if (rootIdx < 0 || rootIdx >= static_cast<int>(g.nodes.size())) return QString();
    if (forbiddenNodes.count(rootIdx)) return QString();

    // Multi-point / cycle back into forbidden or parent system guard
    {
        std::set<int> componentNodes;
        std::vector<int> q = {rootIdx};
        componentNodes.insert(rootIdx);
        size_t head = 0;
        while (head < q.size()) {
            int u = q[head++];
            for (int v : g.nodes[u].neighbors) {
                if (g.nodes[v].atomicNumber == 1) continue;
                bool inParentSys = (ctx.parentSystemNodes && ctx.parentSystemNodes->count(v));
                if (inParentSys || forbiddenNodes.count(v)) {
                    if (u != rootIdx || v != parentIdx) {
                        return QString();
                    }
                    continue;
                }
                if (componentNodes.insert(v).second) {
                    q.push_back(v);
                }
            }
        }
    }

    int order = 1;
    if (parentIdx >= 0 && parentIdx < static_cast<int>(g.nodes.size())) {
        const auto &pNode = g.nodes[parentIdx];
        for (size_t k = 0; k < pNode.neighbors.size(); ++k) {
            if (pNode.neighbors[k] == rootIdx) {
                order = pNode.bondOrders[k];
                break;
            }
        }
    }

    std::set<int> nextForbidden = forbiddenNodes;
    if (parentIdx >= 0) nextForbidden.insert(parentIdx);
    nextForbidden.insert(rootIdx);

    const std::map<std::pair<int, int>, QChar> emptyBondStereo;
    if (ctx.ensureStereoFn && molHasStereoOrCisTrans(ctx.mol)) {
        ctx.ensureStereoFn();
    }
    const auto &bondStereo = ctx.branchBondStereo ? *ctx.branchBondStereo : emptyBondStereo;

    int nZ = g.nodes[rootIdx].atomicNumber;
    QString subName;
    bool usedBranchGraphFallback = false;
    SubtreeStepEnv stepEnv{
        rootIdx, parentIdx, order, nZ, forbiddenNodes, nextForbidden, ctx, bondStereo, usedBranchGraphFallback
    };
    if (iupacTrySubtreeOxygenOrNitrogen(stepEnv, subName)) {
        if (subName.isEmpty()) return QString();
    } else if (iupacTrySubtreeChalcogenEarly(stepEnv, subName)) {
    } else if (nZ == 6 && order == 2) {
        if (g.nodes[rootIdx].neighbors.size() == 1) {
            // Preserve monocyclic C1CCCCC1=C rejection; allow =CH2 on polycycles.
            if (ctx.allIndependentRings.size() >= 2) {
                subName = QStringLiteral("methylidene");
            }
        } else {
            subName = nameDoubleBondedCarbonYlidene(rootIdx, parentIdx, forbiddenNodes, ctx);
        }
    } else if (nZ == 6) {
        int dblO = 0, dblS = 0, dblN = 0, sglO_OH = 0, tripleN = 0;
        int alkNode = -1, esterO = -1;
        std::vector<int> sglN_Nodes;
        std::vector<int> halogens;
        for (size_t k = 0; k < g.nodes[rootIdx].neighbors.size(); ++k) {
            int nn = g.nodes[rootIdx].neighbors[k];
            if (nn == parentIdx) continue;
            int z = g.nodes[nn].atomicNumber;
            int ord = g.nodes[rootIdx].bondOrders[k];
            if (z == 8 && ord == 2) dblO++;
            else if (z == 16 && ord == 2) dblS++;
            else if (z == 7 && ord == 2) dblN++;
            else if (z == 7 && ord == 3) tripleN++;
            else if (z == 7 && ord == 1) sglN_Nodes.push_back(nn);
            else if (z == 8 && ord == 1) {
                if (g.nodes[nn].totalH >= 1 || g.nodes[nn].neighbors.size() == 1) sglO_OH++;
                else {
                    for (int oNei : g.nodes[nn].neighbors) {
                        if (oNei != rootIdx && g.nodes[oNei].atomicNumber == 6) alkNode = oNei;
                    }
                    if (alkNode != -1) esterO = nn;
                }
            } else if (ord == 1 && (z == 9 || z == 17 || z == 35 || z == 53)) {
                halogens.push_back(nn);
            }
        }
        if (g.nodes[rootIdx].neighbors.size() == 2 && tripleN == 1) {
            subName = "cyano";
        } else if (g.nodes[rootIdx].neighbors.size() == 3 && dblO == 1 && sglO_OH == 1) {
            subName = "carboxy";
        } else if (g.nodes[rootIdx].neighbors.size() == 3 && dblO == 1 && halogens.size() == 1) {
            subName = halogenPrefix(g.nodes[halogens[0]].atomicNumber) + "carbonyl";
        } else if (g.nodes[rootIdx].neighbors.size() == 3 && dblO == 1 && alkNode != -1) {
            std::set<int> esterForbidden = nextForbidden;
            esterForbidden.insert(esterO);
            QString alkylName = nameSubstituentSubtree(alkNode, esterO, esterForbidden, ctx);
            subName = formatAlkoxycarbonylSubstituent(alkylName);
        } else if (g.nodes[rootIdx].neighbors.size() == 3 && dblO == 1 && sglN_Nodes.size() == 1) {
            subName = formatNSubstitutedAmideGroup("carbamoyl", sglN_Nodes[0], rootIdx, nextForbidden, ctx);
            if (subName.isEmpty()) {
                bool sglNInRing = false;
                for (const auto &r : ctx.allIndependentRings) {
                    if (r.count(sglN_Nodes[0])) { sglNInRing = true; break; }
                }
                if (sglNInRing) {
                    QString nRingSub = nameSubstituentSubtree(sglN_Nodes[0], rootIdx, nextForbidden, ctx);
                    if (!nRingSub.isEmpty()) {
                        subName = wrapCompoundSuffix(nRingSub, "carbonyl");
                    }
                }
            }
        } else if (g.nodes[rootIdx].neighbors.size() == 3 && dblS == 1 && sglN_Nodes.size() == 1) {
            subName = formatNSubstitutedAmideGroup("carbamothioyl", sglN_Nodes[0], rootIdx, nextForbidden, ctx);
        } else if (g.nodes[rootIdx].neighbors.size() == 3 && dblN == 1 && sglN_Nodes.size() == 1) {
            int dblNNode = -1;
            for (size_t k = 0; k < g.nodes[rootIdx].neighbors.size(); ++k) {
                int nn = g.nodes[rootIdx].neighbors[k];
                if (g.nodes[nn].atomicNumber == 7 && g.nodes[rootIdx].bondOrders[k] == 2) { dblNNode = nn; break; }
            }
            if (dblNNode != -1 && g.nodes[dblNNode].neighbors.size() == 1) {
                subName = formatNSubstitutedAmideGroup("carbamimidoyl", sglN_Nodes[0], rootIdx, nextForbidden, ctx);
            } else if (dblNNode != -1) {
                QString base = formatNSubstitutedAmideGroup("carbamimidoyl", sglN_Nodes[0], rootIdx, nextForbidden, ctx);
                int dblSub = -1;
                for (int dn : g.nodes[dblNNode].neighbors) {
                    if (dn != rootIdx && g.nodes[dn].atomicNumber > 1) { dblSub = dn; break; }
                }
                if (!base.isEmpty() && dblSub != -1) {
                    std::set<int> imForbid = nextForbidden;
                    imForbid.insert(dblNNode);
                    QString imSub = nameSubstituentSubtree(dblSub, dblNNode, imForbid, ctx);
                    if (!imSub.isEmpty()) subName = "(N'-" + imSub + base + ")";
                }
            }
        }

        if (subName.isEmpty()) {
            usedBranchGraphFallback = true;
            subName = nameBranchGraph({g, rootIdx, parentIdx, ctx.allIndependentRings, forbiddenNodes,
                                      ctx.stereoByGraphId, ctx.handledBranchStereoIds, ctx.mol, bondStereo, ctx.handledBranchBonds});
        }
    } else if (nZ == 5) {
        int sglO_OH = 0;
        int otherSub = -1;
        for (size_t k = 0; k < g.nodes[rootIdx].neighbors.size(); ++k) {
            int nn = g.nodes[rootIdx].neighbors[k];
            if (nn == parentIdx) continue;
            int z = g.nodes[nn].atomicNumber;
            int ord = g.nodes[rootIdx].bondOrders[k];
            if (z == 8 && ord == 1 && (g.nodes[nn].totalH >= 1 || g.nodes[nn].neighbors.size() == 1)) sglO_OH++;
            else if (ord == 1) otherSub = nn;
        }
        if (g.nodes[rootIdx].neighbors.size() == 3 && sglO_OH == 2) {
            subName = "borono";
        } else if (g.nodes[rootIdx].neighbors.size() == 3 && sglO_OH == 1 && otherSub != -1) {
            int oz = g.nodes[otherSub].atomicNumber;
            QString otherName = (oz == 9 || oz == 17 || oz == 35 || oz == 53)
                ? halogenPrefix(oz)
                : nameSubstituentSubtree(otherSub, rootIdx, nextForbidden, ctx);
            if (!otherName.isEmpty()) {
                subName = wrapBorinicSubstituent(otherName);
            }
        } else if (isDialkoxyboranylBoron(g, rootIdx, parentIdx, ctx.allIndependentRings)) {
            SpecialtyNamerContext bSpecCtx{
                g, ctx.mol, ctx.allIndependentRings,
                [&](int rIdx, int pIdx, const std::set<int> &forb) -> QString {
                    QString res = nameBranchGraph({g, rIdx, pIdx, ctx.allIndependentRings, forb,
                                                  ctx.stereoByGraphId, ctx.handledBranchStereoIds,
                                                  ctx.mol, bondStereo, ctx.handledBranchBonds});
                    if (res.isEmpty()) res = nameSubstituentSubtree(rIdx, pIdx, forb, ctx);
                    return res;
                }
            };
            subName = formatDialkoxyboranylPrefix(bSpecCtx, rootIdx, parentIdx);
        }
        if (subName.isEmpty()) {
            usedBranchGraphFallback = true;
            subName = nameBranchGraph({g, rootIdx, parentIdx, ctx.allIndependentRings, forbiddenNodes,
                                      ctx.stereoByGraphId, ctx.handledBranchStereoIds, ctx.mol, bondStereo, ctx.handledBranchBonds});
        }
    } else if (nZ == 15) {
        int dblO = 0, dblS = 0, sglO_OH = 0;
        bool unknownBond = false;
        std::vector<int> halogens, alkONodes, otherNodes;
        for (size_t k = 0; k < g.nodes[rootIdx].neighbors.size(); ++k) {
            int nn = g.nodes[rootIdx].neighbors[k];
            if (nn == parentIdx) continue;
            int z = g.nodes[nn].atomicNumber;
            int ord = g.nodes[rootIdx].bondOrders[k];
            if (z == 8 && ord == 2) dblO++;
            else if (z == 16 && ord == 2) dblS++;
            else if (z == 8 && ord == 1) {
                if (g.nodes[nn].totalH >= 1 || g.nodes[nn].neighbors.size() == 1) sglO_OH++;
                else alkONodes.push_back(nn);
            }
            else if (ord == 1 && (z == 9 || z == 17 || z == 35 || z == 53)) halogens.push_back(nn);
            else if (ord == 1 && (z == 6 || z == 7)) otherNodes.push_back(nn);
            else unknownBond = true;
        }
        bool hasSingleChalc = (dblO == 1 && dblS == 0) || (dblO == 0 && dblS == 1);
        if (!unknownBond && g.nodes[rootIdx].neighbors.size() == 4 && hasSingleChalc && sglO_OH == 2 &&
            alkONodes.empty() && halogens.empty() && otherNodes.empty()) {
            subName = (dblS == 1) ? "thiophosphono" : "phosphono";
        } else if (!unknownBond && g.nodes[rootIdx].neighbors.size() == 4 && hasSingleChalc && halogens.size() == 2 &&
                   sglO_OH == 0 && alkONodes.empty() && otherNodes.empty() &&
                   g.nodes[halogens[0]].atomicNumber == g.nodes[halogens[1]].atomicNumber) {
            subName = "di" + halogenPrefix(g.nodes[halogens[0]].atomicNumber) +
                      ((dblS == 1) ? "phosphorothioyl" : "phosphoryl");
        } else if (!unknownBond && g.nodes[rootIdx].neighbors.size() == 4 && hasSingleChalc &&
                   (sglO_OH + alkONodes.size() + halogens.size() + otherNodes.size() == 2)) {
            std::vector<QString> pSubs;
            for (int h = 0; h < sglO_OH; ++h) pSubs.push_back("hydroxy");
            for (int hn : halogens) pSubs.push_back(halogenPrefix(g.nodes[hn].atomicNumber));
            bool pOk = true;
            for (int on : alkONodes) {
                QString oxySub = nameSubstituentSubtree(on, rootIdx, nextForbidden, ctx);
                if (oxySub.isEmpty()) { pOk = false; break; }
                pSubs.push_back(oxySub);
            }
            if (pOk) {
                for (int cn : otherNodes) {
                    QString cSub = nameSubstituentSubtree(cn, rootIdx, nextForbidden, ctx);
                    if (cSub.isEmpty()) { pOk = false; break; }
                    pSubs.push_back(cSub);
                }
            }
            if (pOk && pSubs.size() == 2) {
                auto leadLocants = [](const QString &s) {
                    int idx = 0;
                    while (idx < s.size() && (s[idx] == '(' || s[idx] == '[' || s[idx] == '{')) ++idx;
                    static const QRegularExpression reSt(
                        QStringLiteral("^\\(\\d*[RSEZrsez](?:,\\d*[RSEZrsez])*\\)-?"));
                    const auto sm = reSt.match(s.mid(idx));
                    if (sm.hasMatch()) idx += sm.capturedLength();
                    while (idx < s.size() && (s[idx] == '(' || s[idx] == '[' || s[idx] == '{')) ++idx;
                    std::vector<int> locs;
                    static const QRegularExpression reLoc(QStringLiteral("^(\\d+(?:,\\d+)*)-"));
                    const auto lm = reLoc.match(s.mid(idx));
                    if (lm.hasMatch()) {
                        for (const QString &p : lm.captured(1).split(',')) locs.push_back(p.toInt());
                    }
                    return locs;
                };
                std::sort(pSubs.begin(), pSubs.end(), [&](const QString &a, const QString &b) {
                    const QString ka = alphabetizationKey(a).toLower();
                    const QString kb = alphabetizationKey(b).toLower();
                    if (ka != kb) return ka < kb;
                    const auto la = leadLocants(a), lb = leadLocants(b);
                    if (la != lb) {
                        if (la.empty() != lb.empty()) return la.empty();
                        return la < lb;
                    }
                    return a < b;
                });
                QString lig;
                if (pSubs[0] == pSubs[1]) {
                    bool hasComplex = pSubs[0].contains('(') || pSubs[0].contains('[') ||
                                      std::any_of(pSubs[0].begin(), pSubs[0].end(), [](QChar c) { return c.isDigit(); });
                    lig = hasComplex ? ("bis(" + pSubs[0] + ")") : ("di" + pSubs[0]);
                } else {
                    QString b = pSubs[1];
                    if (!isSingleEnclosed(b)) {
                        b = "(" + b + ")";
                    }
                    lig = pSubs[0] + b;
                }
                const QString pStem = (dblS == 1) ? QStringLiteral("phosphorothioyl") : QStringLiteral("phosphoryl");
                subName = "(" + lig + pStem + ")";
                auto sIt = ctx.stereoByGraphId.find(rootIdx);
                if (sIt != ctx.stereoByGraphId.end()) {
                    if (ctx.handledBranchStereoIds) ctx.handledBranchStereoIds->insert(rootIdx);
                    subName = prependDescriptorWithEnclosure(QString(sIt->second), subName);
                }
            }
        } else if (!unknownBond && g.nodes[rootIdx].neighbors.size() == 3 && dblO == 1 &&
                   g.nodes[rootIdx].totalH == 1 &&
                   (sglO_OH + alkONodes.size() + halogens.size() + otherNodes.size() == 1)) {
            QString singleLig;
            if (sglO_OH == 1) singleLig = "hydroxy";
            else if (halogens.size() == 1) singleLig = halogenPrefix(g.nodes[halogens[0]].atomicNumber);
            else if (alkONodes.size() == 1) singleLig = nameSubstituentSubtree(alkONodes[0], rootIdx, nextForbidden, ctx);
            else if (otherNodes.size() == 1) singleLig = nameSubstituentSubtree(otherNodes[0], rootIdx, nextForbidden, ctx);
            if (!singleLig.isEmpty()) {
                subName = wrapCompoundSuffix(singleLig, "phosphonoyl");
                if (!subName.startsWith('(') && !subName.startsWith('[')) subName = "(" + subName + ")";
                auto sIt = ctx.stereoByGraphId.find(rootIdx);
                if (sIt != ctx.stereoByGraphId.end()) {
                    if (ctx.handledBranchStereoIds) ctx.handledBranchStereoIds->insert(rootIdx);
                    subName = prependDescriptorWithEnclosure(QString(sIt->second), subName);
                }
            }
        }
        if (subName.isEmpty()) {
            usedBranchGraphFallback = true;
            subName = nameBranchGraph({g, rootIdx, parentIdx, ctx.allIndependentRings, forbiddenNodes,
                                      ctx.stereoByGraphId, ctx.handledBranchStereoIds, ctx.mol, bondStereo, ctx.handledBranchBonds});
        }
    } else if (nZ == 33) {
        int dblO = 0, sglO_OH = 0;
        std::vector<int> halogens;
        for (size_t k = 0; k < g.nodes[rootIdx].neighbors.size(); ++k) {
            int nn = g.nodes[rootIdx].neighbors[k];
            if (nn == parentIdx) continue;
            int z = g.nodes[nn].atomicNumber;
            int ord = g.nodes[rootIdx].bondOrders[k];
            if (z == 8 && ord == 2) dblO++;
            else if (z == 8 && ord == 1 && (g.nodes[nn].totalH >= 1 || g.nodes[nn].neighbors.size() == 1)) sglO_OH++;
            else if (ord == 1 && (z == 9 || z == 17 || z == 35 || z == 53)) halogens.push_back(nn);
        }
        if (g.nodes[rootIdx].neighbors.size() == 4 && dblO == 1 && sglO_OH == 2) {
            subName = "arsono";
        } else if (g.nodes[rootIdx].neighbors.size() == 4 && dblO == 1 && halogens.size() == 2 &&
                   g.nodes[halogens[0]].atomicNumber == g.nodes[halogens[1]].atomicNumber) {
            subName = "di" + halogenPrefix(g.nodes[halogens[0]].atomicNumber) + "arsoryl";
        }
        if (subName.isEmpty()) {
            usedBranchGraphFallback = true;
            subName = nameBranchGraph({g, rootIdx, parentIdx, ctx.allIndependentRings, forbiddenNodes,
                                      ctx.stereoByGraphId, ctx.handledBranchStereoIds, ctx.mol, bondStereo, ctx.handledBranchBonds});
        }
    } else if ((nZ == 9 || nZ == 17 || nZ == 35 || nZ == 53) &&
               g.nodes[rootIdx].neighbors.size() == 1 && order == 1) {
        subName = halogenPrefix(nZ);
    } else if (nZ == 51) {
        int dblO = 0, sglO_OH = 0;
        for (size_t k = 0; k < g.nodes[rootIdx].neighbors.size(); ++k) {
            int nn = g.nodes[rootIdx].neighbors[k];
            if (nn == parentIdx) continue;
            int z = g.nodes[nn].atomicNumber;
            int ord = g.nodes[rootIdx].bondOrders[k];
            if (z == 8 && ord == 2) dblO++;
            else if (z == 8 && ord == 1 && (g.nodes[nn].totalH >= 1 || g.nodes[nn].neighbors.size() == 1)) sglO_OH++;
        }
        if (g.nodes[rootIdx].neighbors.size() == 4 && dblO == 1 && sglO_OH == 2) {
            subName = "stibono";
        }
    } else if (iupacTrySubtreeSulfurOxoFallback(stepEnv, subName)) {
    } else {
        usedBranchGraphFallback = true;
        subName = nameBranchGraph({g, rootIdx, parentIdx, ctx.allIndependentRings, forbiddenNodes,
                                  ctx.stereoByGraphId, ctx.handledBranchStereoIds, ctx.mol, bondStereo, ctx.handledBranchBonds});
    }

    if (!subName.isEmpty() && usedBranchGraphFallback) {
        bool rootInRing = false;
        for (const auto &r : ctx.allIndependentRings) {
            if (r.count(rootIdx)) {
                rootInRing = true;
                break;
            }
        }
        if (!rootInRing) {
            if (ctx.ensureStereoFn && molHasStereoOrCisTrans(ctx.mol)) {
                ctx.ensureStereoFn();
            }
            bool hadParens = subName.startsWith("(") && subName.endsWith(")");
            std::set<int> localHandledStereo;
            std::set<int> &handledStereoTarget = ctx.handledBranchStereoIds ? *ctx.handledBranchStereoIds : localHandledStereo;
            QString branchStereo = formatBranchStereoPrefix({
                g, rootIdx, parentIdx, ctx.stereoByGraphId, handledStereoTarget,
                ctx.allIndependentRings, bondStereo, ctx.handledBranchBonds});
            if (!branchStereo.isEmpty()) {
                QString inner = hadParens ? subName.mid(1, subName.length() - 2) : subName;
                subName = QString("[%1%2]").arg(branchStereo, inner);
            } else if (ctx.stripSimpleChainBranchParens && hadParens) {
                QString inner = subName.mid(1, subName.length() - 2);
                if (!inner.isEmpty() && !inner[0].isDigit() && !inner.contains("oxo") &&
                    !inner.contains('(') && !inner.contains('[') && !inner.contains('{')) {
                    subName = inner;
                }
            }
        }
    }

    return subName;
}

} // namespace iupac_core
