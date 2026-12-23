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

bool iupacTrySubtreeChalcogenEarly(SubtreeStepEnv &env, QString &outSubName) {
    int rootIdx = env.rootIdx;
    int parentIdx = env.parentIdx;
    int nZ = env.nZ;
    const std::set<int> &nextForbidden = env.nextForbidden;
    SubstituentContext &ctx = env.ctx;
    const Graph &g = ctx.g;
    QString &subName = outSubName;
        if (nZ == 16 && isPentafluorosulfanylSulfur(g, rootIdx)) {
        subName = QStringLiteral("(pentafluoro-lambda6-sulfanyl)");
    } else if ((nZ == 16 || nZ == 34 || nZ == 52) && isChalcogenocyanateChalcogen(g, rootIdx, parentIdx)) {
        subName = chalcogenocyanatePrefixForZ(nZ);
    } else if (nZ == 16 && ctx.chalc.disulfideSulfurs.count(rootIdx) &&
               g.nodes[rootIdx].neighbors.size() == 2 && parentIdx >= 0 &&
               g.nodes[parentIdx].atomicNumber == 6) {
        int s2 = (g.nodes[rootIdx].neighbors[0] == parentIdx)
            ? g.nodes[rootIdx].neighbors[1]
            : g.nodes[rootIdx].neighbors[0];
        if (g.nodes[s2].atomicNumber == 16 && g.nodes[s2].neighbors.size() == 2) {
            int alkylNei = (g.nodes[s2].neighbors[0] == rootIdx)
                ? g.nodes[s2].neighbors[1]
                : g.nodes[s2].neighbors[0];
            if (alkylNei != rootIdx && !nextForbidden.count(s2) && !nextForbidden.count(alkylNei)) {
                std::set<int> disulfForbidden = nextForbidden;
                disulfForbidden.insert(s2);
                QString alkylName = nameSubstituentSubtree(alkylNei, s2, disulfForbidden, ctx);
                if (!alkylName.isEmpty()) subName = wrapCompoundSuffix(alkylName, "disulfanyl");
            }
        }
    } else if (nZ == 16 && ctx.chalc.thioetherSulfurs.count(rootIdx)) {
        int alkylNei = -1;
        for (int sNei : g.nodes[rootIdx].neighbors) {
            if (sNei != parentIdx) { alkylNei = sNei; break; }
        }
        if (alkylNei != -1) {
            QString alkylName = nameSubstituentSubtree(alkylNei, rootIdx, nextForbidden, ctx);
            if (!alkylName.isEmpty()) subName = wrapCompoundSuffix(alkylName, "sulfanyl");
        }
    } else if (nZ == 16 && ctx.chalc.sulfoxideSulfurs.count(rootIdx)) {
        int alkylNei = -1;
        for (int oNei : g.nodes[rootIdx].neighbors) {
            if (g.nodes[oNei].atomicNumber == 6 && oNei != parentIdx) { alkylNei = oNei; break; }
        }
        if (alkylNei != -1) {
            bool armHasStereo = false;
            if (!ctx.stereoByGraphId.empty() || (ctx.branchBondStereo && !ctx.branchBondStereo->empty())) {
                std::set<int> visArm{rootIdx, alkylNei};
                std::vector<int> qArm{alkylNei};
                for (size_t qi = 0; qi < qArm.size() && !armHasStereo; ++qi) {
                    int u = qArm[qi];
                    if (ctx.stereoByGraphId.count(u)) { armHasStereo = true; break; }
                    for (int v : g.nodes[u].neighbors) {
                        if (v == rootIdx) continue;
                        if (ctx.branchBondStereo &&
                            ctx.branchBondStereo->count(std::make_pair(std::min(u, v), std::max(u, v)))) {
                            armHasStereo = true; break;
                        }
                        if (g.nodes[v].atomicNumber > 1 && visArm.insert(v).second) qArm.push_back(v);
                    }
                }
            }
            QString alkylName;
            if (!armHasStereo && isTerminalSulfonylAlkylCarbon(g, alkylNei, rootIdx)) {
                alkylName = nameAcyclicChainParentWithSubstituents({g, {alkylNei}, {alkylNei}, {rootIdx}, {}, GroupType::NONE, -1, ctx.mol});
            }
            if (alkylName.isEmpty()) alkylName = nameSubstituentSubtree(alkylNei, rootIdx, nextForbidden, ctx);
            if (!alkylName.isEmpty()) {
                subName = wrapCompoundSuffix(alkylName, "sulfinyl");
                if (!subName.isEmpty() && !subName.startsWith('(') && !subName.startsWith('[') && !subName.startsWith('{') &&
                    (subName.contains('-') || std::any_of(subName.begin(), subName.end(), [](QChar c) { return c.isDigit(); }))) {
                    subName = "(" + subName + ")";
                }
                auto sIt = ctx.stereoByGraphId.find(rootIdx);
                if (sIt != ctx.stereoByGraphId.end() && !subName.isEmpty()) {
                    if (ctx.handledBranchStereoIds) ctx.handledBranchStereoIds->insert(rootIdx);
                    subName = prependDescriptorWithEnclosure(QString(sIt->second), subName);
                }
            }
        }
    } else if (nZ == 16 && ctx.chalc.sulfoneSulfurs.count(rootIdx)) {
        int alkylNei = -1;
        for (int oNei : g.nodes[rootIdx].neighbors) {
            if (g.nodes[oNei].atomicNumber == 6 && oNei != parentIdx) { alkylNei = oNei; break; }
        }
        if (alkylNei != -1) {
            QString alkylName = isTerminalSulfonylAlkylCarbon(g, alkylNei, rootIdx)
                ? nameAcyclicChainParentWithSubstituents({g, {alkylNei}, {alkylNei}, {rootIdx}, {}, GroupType::NONE, -1, ctx.mol})
                : QString();
            if (alkylName.isEmpty()) alkylName = nameSubstituentSubtree(alkylNei, rootIdx, nextForbidden, ctx);
            if (!alkylName.isEmpty()) {
                subName = wrapCompoundSuffix(alkylName, "sulfonyl");
                if (!subName.isEmpty() && !subName.startsWith('(') && !subName.startsWith('[') && !subName.startsWith('{') &&
                    (subName.contains('-') || std::any_of(subName.begin(), subName.end(), [](QChar c) { return c.isDigit(); }))) {
                    subName = "(" + subName + ")";
                }
            }
        }
    } else if (nZ == 16 && parentIdx >= 0 && g.nodes[parentIdx].atomicNumber == 7 &&
               (g.nodes[rootIdx].neighbors.size() == 3 || g.nodes[rootIdx].neighbors.size() == 4)) {
        int dblO = 0, sglC = 0, sglO_OH = 0, sglN = 0, cNei = -1, nNei = -1;
        bool validSulf = true;
        for (size_t k = 0; k < g.nodes[rootIdx].neighbors.size(); ++k) {
            int oNei = g.nodes[rootIdx].neighbors[k];
            if (oNei == parentIdx) continue;
            int ord = g.nodes[rootIdx].bondOrders[k];
            int oz = g.nodes[oNei].atomicNumber;
            if (oz == 8 && ord == 2) dblO++;
            else if (oz == 6 && ord == 1) { sglC++; cNei = oNei; }
            else if (oz == 8 && ord == 1 && (g.nodes[oNei].totalH >= 1 || g.nodes[oNei].neighbors.size() == 1)) sglO_OH++;
            else if (oz == 7 && ord == 1) { sglN++; nNei = oNei; }
            else validSulf = false;
        }
        if (validSulf && sglC == 1 && sglO_OH == 0 && sglN == 0 && (dblO == 2 || dblO == 1) && cNei != -1) {
            QString alkylName = nameSubstituentSubtree(cNei, rootIdx, nextForbidden, ctx);
            if (!alkylName.isEmpty()) {
                subName = wrapCompoundSuffix(alkylName, (dblO == 2) ? "sulfonyl" : "sulfinyl");
                if (dblO == 1) {
                    auto sIt = ctx.stereoByGraphId.find(rootIdx);
                    if (sIt != ctx.stereoByGraphId.end() && !subName.isEmpty()) {
                        if (ctx.handledBranchStereoIds) ctx.handledBranchStereoIds->insert(rootIdx);
                        subName = prependDescriptorWithEnclosure(QString(sIt->second), subName);
                    }
                }
            }
        } else if (validSulf && dblO == 2 && sglO_OH == 1 && sglC == 0 && sglN == 0) {
            subName = "sulfo";
        } else if (validSulf && dblO == 2 && sglN == 1 && sglC == 0 && sglO_OH == 0 && nNei != -1) {
            subName = formatNSubstitutedAmideGroup("sulfamoyl", nNei, rootIdx, nextForbidden, ctx);
        }
    } else if (nZ == 16 && g.nodes[rootIdx].neighbors.size() == 2 && parentIdx >= 0) {
        int pNode = (g.nodes[rootIdx].neighbors[0] == parentIdx)
            ? g.nodes[rootIdx].neighbors[1]
            : g.nodes[rootIdx].neighbors[0];
        if (g.nodes[pNode].atomicNumber == 15 && g.nodes[pNode].neighbors.size() == 4) {
            QString pSub = nameSubstituentSubtree(pNode, rootIdx, nextForbidden, ctx);
            if (!pSub.isEmpty()) {
                subName = wrapCompoundSuffix(pSub, "sulfanyl");
            }
        }
    } else if (nZ == 34 && g.nodes[rootIdx].neighbors.size() == 1 && g.nodes[rootIdx].totalH >= 1) {
        subName = "selanyl";
    } else if (nZ == 34 && ctx.chalc.selenoetherSeleniums.count(rootIdx)) {
        int alkylNei = -1;
        for (int sNei : g.nodes[rootIdx].neighbors) {
            if (sNei != parentIdx) { alkylNei = sNei; break; }
        }
        if (alkylNei != -1) {
            QString alkylName = nameSubstituentSubtree(alkylNei, rootIdx, nextForbidden, ctx);
            if (!alkylName.isEmpty()) subName = wrapCompoundSuffix(alkylName, "selanyl");
        }
    } else if (nZ == 34 && ctx.chalc.selenoxideSeleniums.count(rootIdx)) {
        int alkylNei = -1;
        for (int oNei : g.nodes[rootIdx].neighbors) {
            if (g.nodes[oNei].atomicNumber == 6 && oNei != parentIdx) { alkylNei = oNei; break; }
        }
        if (alkylNei != -1) {
            QString alkylName = isTerminalSulfonylAlkylCarbon(g, alkylNei, rootIdx)
                ? nameAcyclicChainParentWithSubstituents({g, {alkylNei}, {alkylNei}, {rootIdx}, {}, GroupType::NONE, -1, ctx.mol})
                : QString();
            if (alkylName.isEmpty()) alkylName = nameSubstituentSubtree(alkylNei, rootIdx, nextForbidden, ctx);
            if (!alkylName.isEmpty()) {
                subName = wrapCompoundSuffix(alkylName, "seleninyl");
                auto sIt = ctx.stereoByGraphId.find(rootIdx);
                if (sIt != ctx.stereoByGraphId.end() && !subName.isEmpty()) {
                    if (ctx.handledBranchStereoIds) ctx.handledBranchStereoIds->insert(rootIdx);
                    subName = prependDescriptorWithEnclosure(QString(sIt->second), subName);
                }
            }
        }
    } else if (nZ == 34 && ctx.chalc.selenoneSeleniums.count(rootIdx)) {
        int alkylNei = -1;
        for (int oNei : g.nodes[rootIdx].neighbors) {
            if (g.nodes[oNei].atomicNumber == 6 && oNei != parentIdx) { alkylNei = oNei; break; }
        }
        if (alkylNei != -1) {
            QString alkylName = isTerminalSulfonylAlkylCarbon(g, alkylNei, rootIdx)
                ? nameAcyclicChainParentWithSubstituents({g, {alkylNei}, {alkylNei}, {rootIdx}, {}, GroupType::NONE, -1, ctx.mol})
                : QString();
            if (alkylName.isEmpty()) alkylName = nameSubstituentSubtree(alkylNei, rootIdx, nextForbidden, ctx);
            if (!alkylName.isEmpty()) subName = wrapCompoundSuffix(alkylName, "selenonyl");
        }
    } else if (nZ == 52 && g.nodes[rootIdx].neighbors.size() == 1 && g.nodes[rootIdx].totalH >= 1) {
        subName = "tellanyl";
    } else if (nZ == 52 && ctx.chalc.telluroetherTelluriums.count(rootIdx)) {
        int alkylNei = -1;
        for (int sNei : g.nodes[rootIdx].neighbors) {
            if (sNei != parentIdx) { alkylNei = sNei; break; }
        }
        if (alkylNei != -1) {
            QString alkylName = nameSubstituentSubtree(alkylNei, rootIdx, nextForbidden, ctx);
            if (!alkylName.isEmpty()) subName = wrapCompoundSuffix(alkylName, "tellanyl");
        }
    } else if (nZ == 52 && ctx.chalc.telluroxideTelluriums.count(rootIdx)) {
        int alkylNei = -1;
        for (int oNei : g.nodes[rootIdx].neighbors) {
            if (g.nodes[oNei].atomicNumber == 6 && oNei != parentIdx) { alkylNei = oNei; break; }
        }
        if (alkylNei != -1) {
            QString alkylName = isTerminalSulfonylAlkylCarbon(g, alkylNei, rootIdx)
                ? nameAcyclicChainParentWithSubstituents({g, {alkylNei}, {alkylNei}, {rootIdx}, {}, GroupType::NONE, -1, ctx.mol})
                : QString();
            if (alkylName.isEmpty()) alkylName = nameSubstituentSubtree(alkylNei, rootIdx, nextForbidden, ctx);
            if (!alkylName.isEmpty()) {
                subName = wrapCompoundSuffix(alkylName, "tellurinyl");
                auto sIt = ctx.stereoByGraphId.find(rootIdx);
                if (sIt != ctx.stereoByGraphId.end() && !subName.isEmpty()) {
                    if (ctx.handledBranchStereoIds) ctx.handledBranchStereoIds->insert(rootIdx);
                    subName = prependDescriptorWithEnclosure(QString(sIt->second), subName);
                }
            }
        }
    } else if (nZ == 52 && ctx.chalc.telluroneTelluriums.count(rootIdx)) {
        int alkylNei = -1;
        for (int oNei : g.nodes[rootIdx].neighbors) {
            if (g.nodes[oNei].atomicNumber == 6 && oNei != parentIdx) { alkylNei = oNei; break; }
        }
        if (alkylNei != -1) {
            QString alkylName = isTerminalSulfonylAlkylCarbon(g, alkylNei, rootIdx)
                ? nameAcyclicChainParentWithSubstituents({g, {alkylNei}, {alkylNei}, {rootIdx}, {}, GroupType::NONE, -1, ctx.mol})
                : QString();
            if (alkylName.isEmpty()) alkylName = nameSubstituentSubtree(alkylNei, rootIdx, nextForbidden, ctx);
            if (!alkylName.isEmpty()) subName = wrapCompoundSuffix(alkylName, "telluronyl");
        }
    } else {
        return false;
    }
    return true;
}

bool iupacTrySubtreeSulfurOxoFallback(SubtreeStepEnv &env, QString &outSubName) {
    if (env.nZ != 16) return false;
    int rootIdx = env.rootIdx;
    int parentIdx = env.parentIdx;
    int order = env.order;
    const std::set<int> &forbiddenNodes = env.forbiddenNodes;
    const std::set<int> &nextForbidden = env.nextForbidden;
    SubstituentContext &ctx = env.ctx;
    const Graph &g = ctx.g;
    const std::map<std::pair<int, int>, QChar> &bondStereo = env.bondStereo;
    {
        int dblO = 0, sglO_OH = 0;
        std::vector<int> sglN_Nodes, halogens;
        for (size_t k = 0; k < g.nodes[rootIdx].neighbors.size(); ++k) {
            int nn = g.nodes[rootIdx].neighbors[k];
            if (nn == parentIdx) continue;
            int z = g.nodes[nn].atomicNumber;
            int ord = g.nodes[rootIdx].bondOrders[k];
            if (z == 8 && ord == 2) dblO++;
            else if (z == 8 && ord == 1 && (g.nodes[nn].totalH >= 1 || g.nodes[nn].neighbors.size() == 1)) sglO_OH++;
            else if (z == 7 && ord == 1) sglN_Nodes.push_back(nn);
            else if (ord == 1 && (z == 9 || z == 17 || z == 35 || z == 53)) halogens.push_back(nn);
        }
        if (order == 1 && g.nodes[rootIdx].neighbors.size() == 1 && g.nodes[rootIdx].totalH >= 1) {
            outSubName = "sulfanyl";
        } else if (g.nodes[rootIdx].neighbors.size() == 4 && dblO == 2 && sglN_Nodes.size() == 1 && halogens.empty() && sglO_OH == 0) {
            outSubName = formatNSubstitutedAmideGroup("sulfamoyl", sglN_Nodes[0], rootIdx, nextForbidden, ctx);
        } else if (g.nodes[rootIdx].neighbors.size() == 3 && dblO == 1 && sglN_Nodes.size() == 1 && halogens.empty() && sglO_OH == 0) {
            outSubName = formatNSubstitutedAmideGroup("sulfinamoyl", sglN_Nodes[0], rootIdx, nextForbidden, ctx);
            if (!outSubName.isEmpty()) {
                auto sIt = ctx.stereoByGraphId.find(rootIdx);
                if (sIt != ctx.stereoByGraphId.end()) {
                    if (ctx.handledBranchStereoIds) ctx.handledBranchStereoIds->insert(rootIdx);
                    outSubName = prependDescriptorWithEnclosure(QString(sIt->second), outSubName);
                }
            }
        } else if (g.nodes[rootIdx].neighbors.size() == 4 && dblO == 2 && halogens.size() == 1) {
            outSubName = halogenPrefix(g.nodes[halogens[0]].atomicNumber) + "sulfonyl";
        } else if (g.nodes[rootIdx].neighbors.size() == 3 && dblO == 1 && halogens.size() == 1) {
            outSubName = halogenPrefix(g.nodes[halogens[0]].atomicNumber) + "sulfinyl";
        } else if (g.nodes[rootIdx].neighbors.size() == 4 && dblO == 2 && sglO_OH == 1) {
            outSubName = "sulfo";
        } else if (g.nodes[rootIdx].neighbors.size() == 3 && dblO == 1 && sglO_OH == 1) {
            outSubName = "sulfino";
        } else if (ctx.carbonSulfonamide.count(parentIdx) && ctx.carbonSulfonamide.at(parentIdx) == rootIdx) {
            outSubName = "sulfamoyl";
        } else if (ctx.carbonSulfinamide.count(parentIdx) && ctx.carbonSulfinamide.at(parentIdx) == rootIdx) {
            outSubName = "sulfinamoyl";
        } else {
            env.usedBranchGraphFallback = true;
            outSubName = nameBranchGraph({g, rootIdx, parentIdx, ctx.allIndependentRings, forbiddenNodes,
                                         ctx.stereoByGraphId, ctx.handledBranchStereoIds, ctx.mol, bondStereo,
                                         ctx.handledBranchBonds});
        }
    }
    return true;
}

} // namespace iupac_core
