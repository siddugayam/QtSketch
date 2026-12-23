#include "IupacSection4Namer.h"
#include "NameAssembly.h"
#include <QStringList>
#include <algorithm>
#include <map>
#include <set>
#include <utility>
#include <vector>

namespace {

bool collectGuanidineSubsOnN(const Graph &g,
                             int guanidineCarbon,
                             int nNode,
                             Section4SubtreeContext &subCtx,
                             std::vector<QString> &outSubs) {
    int extraCount = 0;
    for (size_t j = 0; j < g.nodes[nNode].neighbors.size(); ++j) {
        const int nei = g.nodes[nNode].neighbors[j];
        if (nei == guanidineCarbon || g.nodes[nei].atomicNumber <= 1) continue;
        extraCount++;
        QString sn;
        if (g.nodes[nNode].bondOrders[j] == 2 && g.nodes[nei].atomicNumber == 6) {
            const QString rIdene = iupacNameSection4Subtree(nei, nNode, subCtx);
            if (rIdene.isEmpty()) return false;
            sn = iupacWrapCompoundSuffix(rIdene, QStringLiteral("methylidene"));
        } else if (g.nodes[nNode].bondOrders[j] == 1) {
            sn = iupacNameSection4Subtree(nei, nNode, subCtx);
        }
        if (sn.isEmpty()) return false;
        outSubs.push_back(sn);
    }
    return extraCount <= 1;
}

QString assembleGeneralGuanidineName(const std::vector<QString> &imSubs,
                                     const std::vector<QString> &n1Subs,
                                     const std::vector<QString> &n2Subs) {
    struct GPart {
        QString key;
        QString text;
    };
    std::vector<GPart> gParts;
    if (!imSubs.empty()) gParts.push_back({imSubs[0], QStringLiteral("N''-") + imSubs[0]});
    if (!n1Subs.empty() && !n2Subs.empty()) {
        if (n1Subs[0] == n2Subs[0]) {
            gParts.push_back({n1Subs[0], QStringLiteral("N,N'-") + multiPrefix(2) + n1Subs[0]});
        } else {
            const bool aFirst = alphabetizationKey(n1Subs[0]).toLower() <=
                                alphabetizationKey(n2Subs[0]).toLower();
            const QString &sA = aFirst ? n1Subs[0] : n2Subs[0];
            const QString &sB = aFirst ? n2Subs[0] : n1Subs[0];
            gParts.push_back({sA, QStringLiteral("N-") + sA});
            gParts.push_back({sB, QStringLiteral("N'-") + sB});
        }
    } else if (!n1Subs.empty() || !n2Subs.empty()) {
        const QString &s = n1Subs.empty() ? n2Subs[0] : n1Subs[0];
        gParts.push_back({s, (imSubs.empty() ? QStringLiteral("N'-") : QStringLiteral("N-")) + s});
    }
    std::sort(gParts.begin(), gParts.end(), [](const GPart &a, const GPart &b) {
        return alphabetizationKey(a.key).toLower() < alphabetizationKey(b.key).toLower();
    });
    QStringList pStrs;
    for (const auto &gp : gParts) pStrs.append(gp.text);
    return pStrs.join('-') + QStringLiteral("guanidine");
}

} // namespace

bool tryNameSection4NSubstitutedImine(const Section4Env &env, IupacResult &outRes) {
    const Graph &g = env.g;
    int countC = 0, countN = 0, countOtherHeavy = 0, numEdges = 0;
    for (const auto &n : g.nodes) {
        numEdges += static_cast<int>(n.neighbors.size());
        if (n.atomicNumber == 6) countC++;
        else if (n.atomicNumber == 7) countN++;
        else if (n.atomicNumber > 1) countOtherHeavy++;
    }
    numEdges /= 2;
    const bool isAcyclic = (numEdges == static_cast<int>(g.nodes.size()) - 1);
    if (!isAcyclic || countN != 1 || countOtherHeavy != 0) return false;

    int nNode = -1;
    for (size_t i = 0; i < g.nodes.size(); ++i) {
        if (g.nodes[i].atomicNumber == 7) { nNode = static_cast<int>(i); break; }
    }
    if (nNode == -1 || g.nodes[nNode].neighbors.size() != 2) return false;

    int imineCarbon = -1, nSubCarbon = -1;
    for (size_t j = 0; j < g.nodes[nNode].neighbors.size(); ++j) {
        const int nei = g.nodes[nNode].neighbors[j];
        const int order = g.nodes[nNode].bondOrders[j];
        if (g.nodes[nei].atomicNumber != 6) return false;
        if (order == 2) imineCarbon = nei;
        else if (order == 1) nSubCarbon = nei;
        else return false;
    }
    if (imineCarbon == -1 || nSubCarbon == -1) return false;

    int otherCarbonCount = 0;
    for (int nei : g.nodes[imineCarbon].neighbors) {
        if (nei != nNode && g.nodes[nei].atomicNumber == 6) otherCarbonCount++;
    }
    if (otherCarbonCount > 1) return false;

    const Section4ChainParentQuery pq{
        g, env.mol, {imineCarbon}, {imineCarbon}, {nNode}, {}, Section4ParentKind::Imine, nullptr, nullptr, nullptr
    };
    const QString parentName = iupacNameSection4ChainParent(pq);
    const Section4BranchQuery bq{g, env.mol, nSubCarbon, nNode, nullptr, {}, nullptr};
    const QString subName = iupacNameSection4Branch(bq);

    if (subName.isEmpty() || parentName.isEmpty()) {
        outRes = {false, QString(), QStringLiteral("Branched or ring substituents on imines are not supported")};
        return true;
    }
    if (iupacCountCarbonSubtree(imineCarbon, nNode, g) +
        iupacCountCarbonSubtree(nSubCarbon, nNode, g) != countC) {
        outRes = {false, QString(), QStringLiteral("Imines with additional substituents or functional groups are not supported in this phase")};
        return true;
    }

    outRes = {true, iupacJoinPrefixAndParent(QStringLiteral("N-") + subName, parentName), QString()};
    return true;
}

bool tryNameSection4NSubstitutedAmidine(const Section4Env &env, IupacResult &outRes) {
    const Graph &g = env.g;
    int countC = 0, countN = 0, countOtherHeavy = 0, numEdges = 0;
    for (const auto &n : g.nodes) {
        numEdges += static_cast<int>(n.neighbors.size());
        if (n.atomicNumber == 6) countC++;
        else if (n.atomicNumber == 7) countN++;
        else if (n.atomicNumber > 1) countOtherHeavy++;
    }
    numEdges /= 2;
    const bool isAcyclic = (numEdges == static_cast<int>(g.nodes.size()) - 1);
    if (!isAcyclic || countN != 2 || countOtherHeavy != 0) return false;

    std::vector<int> nNodes;
    for (size_t i = 0; i < g.nodes.size(); ++i) {
        if (g.nodes[i].atomicNumber == 7) nNodes.push_back(static_cast<int>(i));
    }
    if (nNodes.size() != 2) return false;

    int amidineCarbon = -1, imidoN = -1, aminoN = -1, aminoSubCarbon = -1, amidineCount = 0;
    bool structureOk = true;
    for (size_t i = 0; i < g.nodes.size() && structureOk; ++i) {
        if (g.nodes[i].atomicNumber != 6) continue;
        int dblN = -1, sglN = -1, otherC = 0;
        for (size_t j = 0; j < g.nodes[i].neighbors.size(); ++j) {
            const int nei = g.nodes[i].neighbors[j];
            const int order = g.nodes[i].bondOrders[j];
            const int nz = g.nodes[nei].atomicNumber;
            if (nz == 7 && order == 2 && dblN == -1) dblN = nei;
            else if (nz == 7 && order == 1 && sglN == -1) sglN = nei;
            else if (nz == 6 && order == 1) otherC++;
            else { structureOk = false; break; }
        }
        if (structureOk && dblN != -1 && sglN != -1 && otherC == 0) {
            amidineCarbon = static_cast<int>(i);
            imidoN = dblN;
            aminoN = sglN;
            amidineCount++;
        }
    }
    if (!structureOk || amidineCount != 1 || amidineCarbon == -1 ||
        g.nodes[imidoN].neighbors.size() != 1 || g.nodes[aminoN].neighbors.size() != 2) {
        return false;
    }

    for (int nei : g.nodes[aminoN].neighbors) {
        if (nei != amidineCarbon && g.nodes[nei].atomicNumber == 6) aminoSubCarbon = nei;
        else if (nei != amidineCarbon) structureOk = false;
    }
    if (!structureOk || aminoSubCarbon == -1) return false;

    const Section4BranchQuery bq{g, env.mol, aminoSubCarbon, aminoN, nullptr, {}, nullptr};
    const QString subName = iupacNameSection4Branch(bq);
    if (subName.isEmpty()) {
        outRes = {false, QString(), QStringLiteral("Branched or ring N'-substituents on amidines are not supported")};
        return true;
    }
    if (1 + iupacCountCarbonSubtree(aminoSubCarbon, aminoN, g) != countC) {
        outRes = {false, QString(), QStringLiteral("Amidines with additional substituents or functional groups are not supported in this phase")};
        return true;
    }
    outRes = {true, QStringLiteral("N-") + subName + chainRoot(1) + QStringLiteral("animidamide"), QString()};
    return true;
}

bool tryNameSection4SubstitutedGuanidine(const Section4Env &env, IupacResult &outRes) {
    const Graph &g = env.g;
    int countC = 0, countN = 0, countOtherHeavy = 0, numEdges = 0;
    for (const auto &n : g.nodes) {
        numEdges += static_cast<int>(n.neighbors.size());
        if (n.atomicNumber == 6) countC++;
        else if (n.atomicNumber == 7) countN++;
        else if (n.atomicNumber > 1) countOtherHeavy++;
    }
    numEdges /= 2;
    const bool isAcyclic = (numEdges == static_cast<int>(g.nodes.size()) - 1);
    if (countN < 3) return false;

    const std::vector<std::set<int>> guanSSSRRings = iupacCollectGraphSSSRRings(env.mol, env.indigoToGraphIdx);
    std::set<int> guanSSSRNodes;
    for (const auto &r : guanSSSRRings) guanSSSRNodes.insert(r.begin(), r.end());

    int guanidineCarbon = -1, imidoN = -1, aminoN1 = -1, aminoN2 = -1, candCount = 0;
    for (size_t i = 0; i < g.nodes.size(); ++i) {
        if (g.nodes[i].atomicNumber != 6 || guanSSSRNodes.count(static_cast<int>(i))) continue;
        int dblN = -1;
        std::vector<int> sglN;
        bool otherJunk = false;
        for (size_t j = 0; j < g.nodes[i].neighbors.size(); ++j) {
            const int nei = g.nodes[i].neighbors[j];
            const int order = g.nodes[i].bondOrders[j];
            const int nz = g.nodes[nei].atomicNumber;
            if (nz == 7 && order == 2) dblN = nei;
            else if (nz == 7 && order == 1 && !guanSSSRNodes.count(nei)) sglN.push_back(nei);
            else otherJunk = true;
        }
        if (!otherJunk && dblN != -1 && sglN.size() == 2 && !guanSSSRNodes.count(dblN)) {
            candCount++;
            if (guanidineCarbon == -1) {
                guanidineCarbon = static_cast<int>(i);
                imidoN = dblN;
                aminoN1 = sglN[0];
                aminoN2 = sglN[1];
            }
        }
    }
    if (candCount != 1 || guanidineCarbon == -1) return false;

    bool hasCompetingSenior = false;
    for (size_t i = 0; i < g.nodes.size() && !hasCompetingSenior; ++i) {
        const int ni = static_cast<int>(i);
        if (ni == guanidineCarbon) continue;
        const int z = g.nodes[i].atomicNumber;
        if (z == 15) {
            hasCompetingSenior = true;
        } else if (z == 16) {
            bool isDblO = false, attachedToGuanN = false, isFreeNH2 = false;
            for (size_t j = 0; j < g.nodes[i].neighbors.size(); ++j) {
                const int nn = g.nodes[i].neighbors[j];
                if (g.nodes[nn].atomicNumber == 8 && g.nodes[i].bondOrders[j] == 2) isDblO = true;
                if (nn == aminoN1 || nn == aminoN2 || nn == imidoN) attachedToGuanN = true;
                if (g.nodes[nn].atomicNumber == 7 && nn != aminoN1 && nn != aminoN2 && nn != imidoN) isFreeNH2 = true;
            }
            if (isDblO && (!attachedToGuanN || isFreeNH2)) hasCompetingSenior = true;
        } else if (z == 6) {
            for (size_t j = 0; j < g.nodes[i].neighbors.size(); ++j) {
                const int nn = g.nodes[i].neighbors[j];
                const int nz = g.nodes[nn].atomicNumber;
                const int bo = g.nodes[i].bondOrders[j];
                if ((nz == 8 || nz == 16) && bo == 2) { hasCompetingSenior = true; break; }
                if (nz == 7 && bo == 3) {
                    bool isOnGuanN = false;
                    for (int cn : g.nodes[i].neighbors) {
                        if (cn == imidoN || cn == aminoN1 || cn == aminoN2) isOnGuanN = true;
                    }
                    if (!isOnGuanN) { hasCompetingSenior = true; break; }
                }
            }
        }
    }
    if (hasCompetingSenior) return false;

    env.ensureStereo();
    const std::map<std::pair<int, int>, QChar> &guanBondCIP = env.getBondCIP();
    std::set<int> guanHandledStereo;
    std::set<std::pair<int, int>> guanHandledBonds;
    bool guanSubErr = false;
    const std::set<int> guanForbidden{guanidineCarbon, imidoN, aminoN1, aminoN2};
    Section4StereoState stereoState{env.stereoByGraphId, guanBondCIP, &guanHandledStereo, &guanHandledBonds};
    Section4SubtreeContext subCtx{
        g, env.mol, guanSSSRRings, env.ensureStereo, stereoState, guanForbidden, &guanSubErr
    };

    std::vector<QString> imSubs, n1Subs, n2Subs;
    if (!collectGuanidineSubsOnN(g, guanidineCarbon, imidoN, subCtx, imSubs) ||
        !collectGuanidineSubsOnN(g, guanidineCarbon, aminoN1, subCtx, n1Subs) ||
        !collectGuanidineSubsOnN(g, guanidineCarbon, aminoN2, subCtx, n2Subs)) {
        return false;
    }

    const bool isGoldenPin = (isAcyclic && countOtherHeavy == 0 && imSubs.empty() && !n1Subs.empty() && !n2Subs.empty());
    if (isGoldenPin) return false;

    QString guanName;
    if (imSubs.empty() && n1Subs.empty() && n2Subs.empty()) {
        if (isAcyclic && countC == 1) guanName = QStringLiteral("guanidine");
    } else if (isAcyclic && countOtherHeavy == 0 && imSubs.empty() &&
               ((n1Subs.size() == 1 && n2Subs.empty()) || (n2Subs.size() == 1 && n1Subs.empty()))) {
        const QString &s = n1Subs.empty() ? n2Subs[0] : n1Subs[0];
        if (s.contains('(') || s.contains('[') || s.contains('-')) {
            const int anchorN = n1Subs.empty() ? aminoN2 : aminoN1;
            int childNode = -1;
            for (int v : g.nodes[anchorN].neighbors) {
                if (v != guanidineCarbon) { childNode = v; break; }
            }
            const Section4BranchQuery bq{g, env.mol, childNode, anchorN, &guanSSSRRings, guanForbidden, &stereoState};
            const QString subNRaw = iupacNameSection4Branch(bq);
            if (!subNRaw.isEmpty()) guanName = QStringLiteral("N'-") + subNRaw + QStringLiteral("guanidine");
        } else {
            guanName = QStringLiteral("N'-") + s + QStringLiteral("guanidine");
        }
    } else {
        guanName = assembleGeneralGuanidineName(imSubs, n1Subs, n2Subs);
    }

    if (guanName.isEmpty() || guanSubErr) return false;

    const auto imKey = std::make_pair(std::min(guanidineCarbon, imidoN), std::max(guanidineCarbon, imidoN));
    const auto imIt = guanBondCIP.find(imKey);
    if (imIt != guanBondCIP.end() && !guanHandledBonds.count(imKey)) {
        guanHandledBonds.insert(imKey);
        guanName = QString("(%1)-%2").arg(imIt->second).arg(guanName);
    }
    for (const auto &kv : env.stereoByGraphId) {
        if (!guanHandledStereo.count(kv.first)) return false;
    }
    for (const auto &kv : guanBondCIP) {
        bool inSmall = false;
        for (const auto &r : guanSSSRRings) {
            if (r.size() < 8 && r.count(kv.first.first) && r.count(kv.first.second)) {
                inSmall = true;
                break;
            }
        }
        if (!inSmall && !guanHandledBonds.count(kv.first)) return false;
    }

    outRes = {true, guanName, QString()};
    return true;
}
