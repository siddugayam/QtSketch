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

bool iupacTrySubtreeOxygenOrNitrogen(SubtreeStepEnv &env, QString &outSubName) {
    int rootIdx = env.rootIdx;
    int parentIdx = env.parentIdx;
    int order = env.order;
    int nZ = env.nZ;
    const std::set<int> &nextForbidden = env.nextForbidden;
    SubstituentContext &ctx = env.ctx;
    const Graph &g = ctx.g;
    const std::map<std::pair<int, int>, QChar> &bondStereo = env.bondStereo;
    QString &subName = outSubName;
    if (nZ == 8 && order == 2) {
        subName = "oxo";
    } else if (nZ == 16 && order == 2 && g.nodes[rootIdx].neighbors.size() == 1) {
        subName = "sulfanylidene";
    } else if (nZ == 7 && order == 2) {
        if (g.nodes[rootIdx].totalH >= 1 && g.nodes[rootIdx].neighbors.size() == 1) {
            subName = "imino";
        } else if (g.nodes[rootIdx].neighbors.size() == 2) {
            int oNei = -1;
            for (int nn : g.nodes[rootIdx].neighbors) {
                if (nn != parentIdx) { oNei = nn; break; }
            }
            if (oNei != -1 && g.nodes[oNei].atomicNumber == 8) {
                if (g.nodes[oNei].totalH >= 1 || g.nodes[oNei].neighbors.size() == 1) {
                    subName = "hydroxyimino";
                } else {
                    int alkNei = -1;
                    for (int oo : g.nodes[oNei].neighbors) {
                        if (oo != rootIdx && g.nodes[oo].atomicNumber > 1) { alkNei = oo; break; }
                    }
                    if (alkNei != -1) {
                        std::set<int> oxForbidden = nextForbidden;
                        oxForbidden.insert(oNei);
                        QString alk = nameSubstituentSubtree(alkNei, oNei, oxForbidden, ctx);
                        if (!alk.isEmpty()) {
                            QString oxy = (alk == "methyl" || alk == "ethyl" || alk == "propyl" || alk == "butyl" || alk == "phenyl")
                                ? (alk.left(alk.length() - 2) + "oxy")
                                : wrapCompoundSuffix(alk, "oxy");
                            subName = oxy + "imino";
                        }
                    }
                }
            } else if (oNei != -1 && g.nodes[oNei].atomicNumber == 7) {
                if (g.nodes[oNei].totalH >= 2 || g.nodes[oNei].neighbors.size() == 1) {
                    subName = "hydrazinylidene";
                } else {
                    subName = formatNSubstitutedAmideGroup("hydrazinylidene", oNei, rootIdx, nextForbidden, ctx);
                }
            } else if (oNei != -1 && (g.nodes[oNei].atomicNumber == 6 || g.nodes[oNei].atomicNumber == 16)) {
                QString sub = nameSubstituentSubtree(oNei, rootIdx, nextForbidden, ctx);
                if (!sub.isEmpty()) {
                    subName = wrapCompoundSuffix(sub, "imino");
                }
            }
        }
        if (!subName.isEmpty() && parentIdx >= 0) {
            QString ez = lookupSubtreeBondStereo(parentIdx, rootIdx, ctx);
            if (!ez.isEmpty()) {
                if (ctx.handledBranchBonds) {
                    ctx.handledBranchBonds->insert(std::make_pair(std::min(parentIdx, rootIdx), std::max(parentIdx, rootIdx)));
                }
                subName = prependDescriptorWithEnclosure(ez, subName);
            }
        }
    } else if (nZ == 8 && order == 1) {
        if (isChalcogenocyanateChalcogen(g, rootIdx, parentIdx)) {
            subName = chalcogenocyanatePrefixForZ(8);
        } else {
            subName = tryNameAcyloxySubstituent({rootIdx, parentIdx, g, ctx.allIndependentRings, ctx.mol,
                                                  ctx.stereoByGraphId, ctx.handledBranchStereoIds,
                                                  bondStereo, ctx.handledBranchBonds});
        }
        if (subName.isEmpty() && g.nodes[rootIdx].neighbors.size() == 2) {
            int cAcyl = -1;
            for (int oNei : g.nodes[rootIdx].neighbors) {
                if (oNei != parentIdx) { cAcyl = oNei; break; }
            }
            if (cAcyl != -1 && g.nodes[cAcyl].atomicNumber == 6 && g.nodes[cAcyl].neighbors.size() == 3) {
                int dblONode = -1, thirdNode = -1, thirdOrder = 0;
                for (size_t k = 0; k < g.nodes[cAcyl].neighbors.size(); ++k) {
                    int cn = g.nodes[cAcyl].neighbors[k];
                    int bo = g.nodes[cAcyl].bondOrders[k];
                    if (cn == rootIdx) continue;
                    if (g.nodes[cn].atomicNumber == 8 && bo == 2 && dblONode == -1) dblONode = cn;
                    else if (thirdNode == -1) { thirdNode = cn; thirdOrder = bo; }
                }
                if (dblONode != -1 && thirdNode != -1 && thirdOrder == 1) {
                    std::set<int> carbForbid = nextForbidden;
                    carbForbid.insert(cAcyl);
                    if (g.nodes[thirdNode].atomicNumber == 7) {
                        QString carb = formatNSubstitutedAmideGroup("carbamoyl", thirdNode, cAcyl, carbForbid, ctx);
                        if (!carb.isEmpty()) {
                            subName = (carb == "carbamoyl") ? "carbamoyloxy" : wrapCompoundSuffix(carb, "oxy");
                        }
                    } else if (g.nodes[thirdNode].atomicNumber == 8) {
                        int alkNode = -1;
                        for (int on : g.nodes[thirdNode].neighbors) {
                            if (on != cAcyl && g.nodes[on].atomicNumber == 6) { alkNode = on; break; }
                        }
                        if (alkNode != -1) {
                            carbForbid.insert(thirdNode);
                            QString alk = nameSubstituentSubtree(alkNode, thirdNode, carbForbid, ctx);
                            QString alkCarb = formatAlkoxycarbonylSubstituent(alk);
                            if (!alkCarb.isEmpty()) subName = wrapCompoundSuffix(alkCarb, "oxy");
                        }
                    }
                }
            } else if (cAcyl != -1 && g.nodes[cAcyl].atomicNumber == 7 && g.nodes[rootIdx].neighbors.size() == 2 && isNitroNitrogen(cAcyl, rootIdx, g)) {
                { outSubName = QStringLiteral("nitrooxy"); return true; }
            } else if (cAcyl != -1 && g.nodes[cAcyl].atomicNumber == 15 && g.nodes[cAcyl].neighbors.size() == 4) {
                int dblO = 0, sglO_OH = 0;
                std::vector<int> alkONodes, sglCNodes;
                for (size_t k = 0; k < g.nodes[cAcyl].neighbors.size(); ++k) {
                    int pn = g.nodes[cAcyl].neighbors[k];
                    int bo = g.nodes[cAcyl].bondOrders[k];
                    if (pn == rootIdx) continue;
                    if (g.nodes[pn].atomicNumber == 8 && bo == 2) dblO++;
                    else if (g.nodes[pn].atomicNumber == 8 && bo == 1) {
                        if (g.nodes[pn].totalH >= 1 || g.nodes[pn].neighbors.size() == 1) sglO_OH++;
                        else alkONodes.push_back(pn);
                    } else if (g.nodes[pn].atomicNumber == 6 && bo == 1) {
                        sglCNodes.push_back(pn);
                    }
                }
                if (dblO == 1 && sglO_OH == 2 && alkONodes.empty() && sglCNodes.empty()) {
                    subName = "phosphonooxy";
                } else if (dblO == 1 && (sglO_OH + alkONodes.size() + sglCNodes.size() == 2)) {
                    std::vector<QString> pSubs;
                    for (int h = 0; h < sglO_OH; ++h) pSubs.push_back("hydroxy");
                    bool pOk = true;
                    std::set<int> pf = nextForbidden; pf.insert(cAcyl);
                    for (int on : alkONodes) {
                        QString oxySub = nameSubstituentSubtree(on, cAcyl, pf, ctx);
                        if (oxySub.isEmpty()) { pOk = false; break; }
                        pSubs.push_back(oxySub);
                    }
                    for (int cn : sglCNodes) {
                        if (!pOk) break;
                        QString cSub = nameSubstituentSubtree(cn, cAcyl, pf, ctx);
                        if (cSub.isEmpty()) { pOk = false; break; }
                        pSubs.push_back(cSub);
                    }
                    if (pOk && pSubs.size() == 2) {
                        std::sort(pSubs.begin(), pSubs.end(), [](const QString &a, const QString &b) {
                            return alphabetizationKey(a).toLower() < alphabetizationKey(b).toLower();
                        });
                        QString lig = (pSubs[0] == pSubs[1])
                            ? ((pSubs[0].contains('(') || pSubs[0].contains('[')) ? "bis(" + pSubs[0] + ")" : "di" + pSubs[0])
                            : (pSubs[0] + "(" + pSubs[1] + ")");
                        subName = wrapCompoundSuffix("(" + lig + "phosphoryl)", "oxy");
                    }
                }
            } else if (cAcyl != -1 && g.nodes[cAcyl].atomicNumber == 16 && g.nodes[cAcyl].neighbors.size() == 4) {
                int dblO = 0, sglO_OH = 0, sglC = 0, sglN = 0, rNode = -1, nNode = -1;
                bool validS = true;
                for (size_t k = 0; k < g.nodes[cAcyl].neighbors.size(); ++k) {
                    int sn = g.nodes[cAcyl].neighbors[k];
                    int bo = g.nodes[cAcyl].bondOrders[k];
                    int sz = g.nodes[sn].atomicNumber;
                    if (sn == rootIdx) continue;
                    if (sz == 8 && bo == 2) dblO++;
                    else if (sz == 8 && bo == 1 && (g.nodes[sn].totalH >= 1 || g.nodes[sn].neighbors.size() == 1)) sglO_OH++;
                    else if (sz == 6 && bo == 1) { sglC++; rNode = sn; }
                    else if (sz == 7 && bo == 1) { sglN++; nNode = sn; }
                    else validS = false;
                }
                if (validS && dblO == 2) {
                    std::set<int> sf = nextForbidden; sf.insert(cAcyl);
                    if (sglO_OH == 1 && sglC == 0 && sglN == 0) {
                        subName = "sulfooxy";
                    } else if (sglN == 1 && sglC == 0 && sglO_OH == 0 && nNode != -1) {
                        QString sm = formatNSubstitutedAmideGroup("sulfamoyl", nNode, cAcyl, sf, ctx);
                        if (!sm.isEmpty()) subName = (sm == "sulfamoyl") ? "sulfamoyloxy" : wrapCompoundSuffix(sm, "oxy");
                    } else if (sglC == 1 && sglN == 0 && sglO_OH == 0 && rNode != -1) {
                        QString rName = nameSubstituentSubtree(rNode, cAcyl, sf, ctx);
                        if (!rName.isEmpty()) {
                            QString sulfonyl = wrapCompoundSuffix(rName, "sulfonyl");
                            subName = "(" + sulfonyl + ")oxy";
                        }
                    }
                }
            }
        }
        if (subName.isEmpty()) {
            int alkylNei = -1;
            for (int oNei : g.nodes[rootIdx].neighbors) {
                if (oNei != parentIdx) { alkylNei = oNei; break; }
            }
            if (alkylNei != -1 && g.nodes[alkylNei].atomicNumber == 8 &&
                g.nodes[alkylNei].totalH >= 1 && g.nodes[alkylNei].neighbors.size() == 1) {
                subName = "hydroperoxy";
            } else if (alkylNei != -1) {
                QString alkylName = nameSubstituentSubtree(alkylNei, rootIdx, nextForbidden, ctx);
                if (alkylName.isEmpty()) { outSubName = QString(); return true; }
                if (alkylName.startsWith("(") && alkylName.endsWith(")")) {
                    QString inner = alkylName.mid(1, alkylName.length() - 2);
                    if (inner.endsWith("phenyl")) {
                        inner.chop(2);
                        subName = "(" + inner + "oxy)";
                    } else if (ctx.stripSimpleChainBranchParens) {
                        subName = alkylName + "oxy";
                    } else {
                        subName = "[(" + inner + ")oxy]";
                    }
                } else if (alkylName.startsWith("[") && alkylName.endsWith("]")) {
                    QString inner = alkylName.mid(1, alkylName.length() - 2);
                    if (inner.endsWith("phenyl")) {
                        inner.chop(2);
                        subName = "[" + inner + "oxy]";
                    } else {
                        subName = "{[" + inner + "]oxy}";
                    }
                } else if (alkylName.startsWith("{") && alkylName.endsWith("}")) {
                    QString inner = alkylName.mid(1, alkylName.length() - 2);
                    if (inner.endsWith("phenyl")) {
                        inner.chop(2);
                        subName = "{" + inner + "oxy}";
                    } else {
                        subName = "[(" + alkylName + ")oxy]";
                    }
                } else if (alkylName == "methyl" || alkylName == "ethyl" || alkylName == "propyl" || alkylName == "butyl" || alkylName == "phenyl") {
                    alkylName.chop(2);
                    subName = alkylName + "oxy";
                } else if (alkylName.endsWith("yl") && !alkylName.contains('(') && !alkylName.contains('[') &&
                           !std::any_of(alkylName.begin(), alkylName.end(), [](QChar c) { return c.isDigit(); })) {
                    subName = alkylName + "oxy";
                } else if (ctx.stripSimpleChainBranchParens) {
                    subName = "(" + alkylName + ")oxy";
                } else {
                    subName = "[(" + alkylName + ")oxy]";
                }
            } else {
                subName = "hydroxy";
            }
        }
    } else if (nZ == 7 && order == 1 && isAzideNitrogen(rootIdx, parentIdx, g)) {
        subName = "azido";
    } else if (nZ == 7 && order == 1 && isAzoNitrogen(rootIdx, parentIdx, g)) {
        subName = tryNameDiazenylSubstituent({rootIdx, parentIdx, g, ctx.allIndependentRings, nextForbidden, ctx.mol,
                                               ctx.stereoByGraphId, ctx.handledBranchStereoIds, bondStereo, ctx.handledBranchBonds});
    } else if (nZ == 7 && order == 1 && isTriazenylNitrogen(rootIdx, parentIdx, g)) {
        subName = tryNameTriazenylSubstituent({rootIdx, parentIdx, g, ctx.allIndependentRings, nextForbidden, ctx.mol,
                                                 ctx.stereoByGraphId, ctx.handledBranchStereoIds, bondStereo, ctx.handledBranchBonds});
    } else if (nZ == 7 && order == 1 && isIsocyanateNitrogen(rootIdx, parentIdx, g)) {
        subName = isocyanateSubstituentPrefix(rootIdx, parentIdx, g);
    } else if (nZ == 7 && order == 1 && isNitroNitrogen(rootIdx, parentIdx, g)) {
        subName = "nitro";
    } else if (nZ == 7 && order == 1 && isNitrosoNitrogen(rootIdx, parentIdx, g)) {
        subName = "nitroso";
    } else if (nZ == 7 && order == 1) {
        bool rootInRing = false;
        for (const auto &r : ctx.allIndependentRings) {
            if (r.count(rootIdx)) {
                rootInRing = true;
                break;
            }
        }
        if (rootInRing) {
            env.usedBranchGraphFallback = true;
            subName = nameBranchGraph({g, rootIdx, parentIdx, ctx.allIndependentRings, env.forbiddenNodes,
                                      ctx.stereoByGraphId, ctx.handledBranchStereoIds, ctx.mol, bondStereo, ctx.handledBranchBonds});
        } else {
            subName = tryNameAmidoSubstituent({rootIdx, parentIdx, g, ctx.allIndependentRings, ctx.mol,
                                              ctx.stereoByGraphId, ctx.handledBranchStereoIds, bondStereo, ctx.handledBranchBonds, nextForbidden});
            if (subName.isEmpty()) {
                subName = tryNameSulfonamidoSubstituent(rootIdx, parentIdx, nextForbidden, ctx);
            }
            if (subName.isEmpty() && g.nodes[rootIdx].neighbors.size() == 2) {
                for (size_t k = 0; k < g.nodes[rootIdx].neighbors.size(); ++k) {
                    int otherC = g.nodes[rootIdx].neighbors[k];
                    if (otherC != parentIdx && g.nodes[rootIdx].bondOrders[k] == 2 &&
                        g.nodes[otherC].atomicNumber == 6) {
                        QString ylid = nameDoubleBondedCarbonYlidene(otherC, rootIdx, nextForbidden, ctx);
                        if (!ylid.isEmpty()) {
                            subName = wrapCompoundSuffix(ylid, "amino");
                        }
                        break;
                    }
                }
            }
            if (subName.isEmpty() && g.nodes[rootIdx].neighbors.size() == 2) {
                for (size_t k = 0; k < g.nodes[rootIdx].neighbors.size(); ++k) {
                    int sn = g.nodes[rootIdx].neighbors[k];
                    if (sn != parentIdx && g.nodes[rootIdx].bondOrders[k] == 1 && g.nodes[sn].atomicNumber == 16 &&
                        g.nodes[sn].neighbors.size() == 4) {
                        int dblO = 0, sglO_OH = 0, sglN = 0, farN = -1;
                        bool validSulf = true;
                        for (size_t m = 0; m < g.nodes[sn].neighbors.size(); ++m) {
                            int nn = g.nodes[sn].neighbors[m];
                            if (nn == rootIdx) continue;
                            int bo = g.nodes[sn].bondOrders[m];
                            int nz = g.nodes[nn].atomicNumber;
                            if (nz == 8 && bo == 2) dblO++;
                            else if (nz == 8 && bo == 1 && (g.nodes[nn].totalH >= 1 || g.nodes[nn].neighbors.size() == 1)) sglO_OH++;
                            else if (nz == 7 && bo == 1) { sglN++; farN = nn; }
                            else validSulf = false;
                        }
                        if (validSulf && dblO == 2 && sglO_OH == 1 && sglN == 0) {
                            subName = "sulfoamino";
                            break;
                        } else if (validSulf && dblO == 2 && sglO_OH == 0 && sglN == 1 && farN != -1) {
                            std::set<int> sForb = nextForbidden;
                            sForb.insert(sn);
                            QString sulfNm = formatNSubstitutedAmideGroup("sulfamoyl", farN, sn, sForb, ctx);
                            if (!sulfNm.isEmpty()) {
                                subName = (sulfNm == "sulfamoyl") ? QStringLiteral("sulfamoylamino")
                                                                  : wrapCompoundSuffix(sulfNm, "amino");
                                break;
                            }
                        }
                    }
                }
            }
            if (subName.isEmpty()) {
                // Handle subordinate carbamate (-NH-C(=O)OR), urea (-NH-C(=O)NR2),
                // guanidine (-NH-C(=N)NR2 -> carbamimidamido), thiourea, and
                // N,N-disubstituted N-acylamino (-NR'-C(=O)X) linkers.
                bool hasAcylLikeNeighbor = false;
                for (size_t k = 0; k < g.nodes[rootIdx].neighbors.size(); ++k) {
                    int nn = g.nodes[rootIdx].neighbors[k];
                    if (nn == parentIdx || g.nodes[rootIdx].bondOrders[k] != 1) continue;
                    if (g.nodes[nn].atomicNumber == 6) {
                        for (size_t m = 0; m < g.nodes[nn].neighbors.size(); ++m) {
                            int zn = g.nodes[g.nodes[nn].neighbors[m]].atomicNumber;
                            int bo = g.nodes[nn].bondOrders[m];
                            if ((zn == 8 || zn == 7 || zn == 16) && bo == 2) { hasAcylLikeNeighbor = true; break; }
                        }
                    }
                    if (hasAcylLikeNeighbor) break;
                }
                if (hasAcylLikeNeighbor) {
                    std::vector<int> heavyNeis;
                    for (int nn : g.nodes[rootIdx].neighbors) {
                        if (nn != parentIdx && g.nodes[nn].atomicNumber > 1) heavyNeis.push_back(nn);
                    }
                    if (heavyNeis.size() == 1) {
                        QString acylSub = nameSubstituentSubtree(heavyNeis[0], rootIdx, nextForbidden, ctx);
                        if (acylSub == "carbamimidoyl") {
                            subName = "carbamimidamido";
                        } else if (!acylSub.isEmpty()) {
                            subName = wrapCompoundSuffix(acylSub, "amino");
                        }
                    } else if (heavyNeis.size() == 2) {
                        subName = formatNSubstitutedAmideGroup("amino", rootIdx, parentIdx, nextForbidden, ctx);
                    }
                }
            }
            if (subName.isEmpty()) {
                int n2 = -1;
                if (g.nodes[rootIdx].neighbors.size() == 2) {
                    for (size_t k = 0; k < g.nodes[rootIdx].neighbors.size(); ++k) {
                        int nn = g.nodes[rootIdx].neighbors[k];
                        if (nn != parentIdx && g.nodes[rootIdx].bondOrders[k] == 1 &&
                            g.nodes[nn].atomicNumber == 7) {
                            n2 = nn;
                            break;
                        }
                    }
                }
                if (n2 != -1) {
                    if (g.nodes[n2].neighbors.size() == 1 && g.nodes[n2].totalH >= 2) {
                        subName = "hydrazinyl";
                    } else if (g.nodes[n2].neighbors.size() == 2) {
                        for (size_t k = 0; k < g.nodes[n2].neighbors.size(); ++k) {
                            int nn = g.nodes[n2].neighbors[k];
                            if (nn != rootIdx && g.nodes[n2].bondOrders[k] == 2 && g.nodes[nn].atomicNumber == 6) {
                                std::set<int> hydForb = nextForbidden;
                                hydForb.insert(rootIdx);
                                QString rIdene = nameDoubleBondedCarbonYlidene(nn, n2, hydForb, ctx);
                                if (!rIdene.isEmpty()) {
                                    QString rWrap = rIdene;
                                    if (!isSingleEnclosed(rWrap)) {
                                        if (rWrap.contains('[')) rWrap = "{" + rWrap + "}";
                                        else if (rWrap.contains('(')) rWrap = "[" + rWrap + "]";
                                        else if (rWrap.contains('-') ||
                                                 std::any_of(rWrap.begin(), rWrap.end(), [](QChar ch) { return ch.isDigit(); })) {
                                            rWrap = "(" + rWrap + ")";
                                        }
                                    }
                                    subName = "2-" + rWrap + "hydrazin-1-yl";
                                    if (rWrap.contains('{')) {
                                        subName = "(" + subName + ")";
                                    } else if (rWrap.contains('[')) {
                                        subName = "{" + subName + "}";
                                    }
                                }
                                break;
                            }
                        }
                    }
                    if (subName.isEmpty() && isHydrazinylNitrogen(rootIdx, parentIdx, g)) {
                        subName = formatNSubstitutedAmideGroup("hydrazinyl", n2, rootIdx, nextForbidden, ctx);
                    }
                }
                if (subName.isEmpty()) {
                    subName = nameAmineSubstituentPrefix({rootIdx, parentIdx, g, ctx.allIndependentRings, nextForbidden, ctx.mol,
                                                         ctx.stereoByGraphId, ctx.handledBranchStereoIds, bondStereo, ctx.handledBranchBonds});
                    if (subName.isEmpty()) {
                        if (ctx.outErr) *ctx.outErr = true;
                        outSubName = QString();
                        return true;
                    }
                }
            }
        }
    } else {
        return false;
    }
    return true;
}

} // namespace iupac_core
