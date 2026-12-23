#include "IupacSection4Namer.h"
#include "NameAssembly.h"
#include <algorithm>
#include <set>
#include <vector>

namespace {

QString stripOuterSingleEnclosure(const QString &s) {
    return iupacIsSingleEnclosed(s) ? s.mid(1, s.length() - 2) : s;
}

struct HydrazideSubSpec {
    const Section4Env &env;
    int acylCarbon = -1;
    int nNodeNear = -1;
    int c1 = -1;
    int anchor1 = -1;
    int c2 = -1;
    int anchor2 = -1;
    int totalC = 0;
    bool isNear = false;
    bool bothFar = false;
};

bool nameOneHydrazideSub(const HydrazideSubSpec &sp, IupacResult &outRes) {
    const Graph &g = sp.env.g;
    const Section4ChainParentQuery pq{
        g, sp.env.mol, {sp.acylCarbon}, {sp.acylCarbon}, {sp.nNodeNear}, {},
        Section4ParentKind::Hydrazide, nullptr, nullptr, nullptr
    };
    const QString parentName = (sp.acylCarbon != -1) ? iupacNameSection4ChainParent(pq) : QString();
    const Section4BranchQuery bq{g, sp.env.mol, sp.c1, sp.anchor1, nullptr, {}, nullptr};
    const QString subName = iupacNameSection4Branch(bq);

    if (subName.isEmpty()) {
        outRes = {false, QString(), QStringLiteral("Branched or ring substituents on hydrazides are not supported")};
        return true;
    }
    if (parentName.isEmpty()) {
        outRes = {false, QString(), QStringLiteral("Ring or branched acyl parents on hydrazides are not supported")};
        return true;
    }
    if (iupacCountCarbonSubtree(sp.acylCarbon, sp.nNodeNear, g) +
        iupacCountCarbonSubtree(sp.c1, sp.anchor1, g) != sp.totalC) {
        outRes = {false, QString(), QStringLiteral("Hydrazides with additional substituents or functional groups are not supported in this phase")};
        return true;
    }
    const QString locant = sp.isNear ? QStringLiteral("N-") : QStringLiteral("N'-");
    outRes = {true, iupacJoinPrefixAndParent(locant + subName, parentName), QString()};
    return true;
}

bool nameTwoHydrazideSubs(const HydrazideSubSpec &sp, IupacResult &outRes) {
    const Graph &g = sp.env.g;
    const Section4ChainParentQuery pq{
        g, sp.env.mol, {sp.acylCarbon}, {sp.acylCarbon}, {sp.nNodeNear}, {},
        Section4ParentKind::Hydrazide, nullptr, nullptr, nullptr
    };
    const QString parentName = (sp.acylCarbon != -1) ? iupacNameSection4ChainParent(pq) : QString();
    const Section4BranchQuery bq1{g, sp.env.mol, sp.c1, sp.anchor1, nullptr, {}, nullptr};
    const Section4BranchQuery bq2{g, sp.env.mol, sp.c2, sp.anchor2, nullptr, {}, nullptr};
    const QString sub1 = iupacNameSection4Branch(bq1);
    const QString sub2 = iupacNameSection4Branch(bq2);

    if (sub1.isEmpty() || sub2.isEmpty()) {
        outRes = {false, QString(), QStringLiteral("Branched or ring substituents on hydrazides are not supported")};
        return true;
    }
    if (parentName.isEmpty()) {
        outRes = {false, QString(), QStringLiteral("Ring or branched acyl parents on hydrazides are not supported")};
        return true;
    }
    const int len1 = iupacCountCarbonSubtree(sp.c1, sp.anchor1, g);
    const int len2 = iupacCountCarbonSubtree(sp.c2, sp.anchor2, g);
    if (iupacCountCarbonSubtree(sp.acylCarbon, sp.nNodeNear, g) + len1 + len2 != sp.totalC) {
        outRes = {false, QString(), QStringLiteral("Hydrazides with additional substituents or functional groups are not supported in this phase")};
        return true;
    }

    QString prefix;
    if (len1 == len2 && sub1 == sub2) {
        prefix = (sp.bothFar ? QStringLiteral("N',N'-") : QStringLiteral("N,N'-")) + multiPrefix(2) + sub1;
    } else if (sp.bothFar) {
        QString first = sub1, second = sub2;
        if (alphabetizationKey(sub2) < alphabetizationKey(sub1)) { first = sub2; second = sub1; }
        prefix = QStringLiteral("N'-") + first + QStringLiteral("-N'-") + second;
    } else {
        QString first = sub1, second = sub2;
        QString locFirst = QStringLiteral("N-"), locSecond = QStringLiteral("N'-");
        if (alphabetizationKey(sub2) < alphabetizationKey(sub1)) {
            first = sub2;
            second = sub1;
            locFirst = QStringLiteral("N'-");
            locSecond = QStringLiteral("N-");
        }
        prefix = locFirst + first + QLatin1Char('-') + locSecond + second;
    }
    outRes = {true, iupacJoinPrefixAndParent(prefix, parentName), QString()};
    return true;
}

} // namespace

bool tryNameSection4AlkylPhosphateOrSulfate(const Section4Env &env, IupacResult &outRes) {
    const Graph &g = env.g;
    int countC = 0, countP = 0, countS = 0, countOtherFunctional = 0;
    for (size_t i = 0; i < g.nodes.size(); ++i) {
        const int z = g.nodes[i].atomicNumber;
        if (z == 6) {
            countC++;
            for (size_t j = 0; j < g.nodes[i].neighbors.size(); ++j) {
                const int nei = g.nodes[i].neighbors[j];
                const int nz = g.nodes[nei].atomicNumber;
                const int bo = g.nodes[i].bondOrders[j];
                if ((nz == 8 || nz == 16 || nz == 7) && bo >= 2) countOtherFunctional++;
                if (nz == 7 || (nz == 8 && bo == 1 && (g.nodes[nei].totalH >= 1 || g.nodes[nei].neighbors.size() == 1))) {
                    countOtherFunctional++;
                }
            }
        } else if (z == 15) {
            countP++;
        } else if (z == 16) {
            countS++;
        }
    }
    if (countC < 1 || countOtherFunctional != 0 || (countP + countS != 1)) return false;

    const bool isPhos = (countP == 1);
    int targetAtom = -1;
    for (size_t i = 0; i < g.nodes.size(); ++i) {
        if (g.nodes[i].atomicNumber == (isPhos ? 15 : 16)) { targetAtom = static_cast<int>(i); break; }
    }
    if (targetAtom == -1 || g.nodes[targetAtom].neighbors.size() != 4) return false;

    int dblO = 0, sglO_OH = 0, sglO_alk = 0, esterO = -1, alkRoot = -1;
    std::vector<int> halNodes, esterOs, alkRoots;
    for (size_t j = 0; j < g.nodes[targetAtom].neighbors.size(); ++j) {
        const int nei = g.nodes[targetAtom].neighbors[j];
        const int bo = g.nodes[targetAtom].bondOrders[j];
        const int nz = g.nodes[nei].atomicNumber;
        if (nz == 8 && bo == 2) {
            dblO++;
        } else if (nz == 8 && bo == 1) {
            if (g.nodes[nei].totalH >= 1 || g.nodes[nei].neighbors.size() == 1) {
                sglO_OH++;
            } else {
                int cn = -1;
                for (int on : g.nodes[nei].neighbors) {
                    if (on != targetAtom && g.nodes[on].atomicNumber == 6) cn = on;
                }
                if (cn == -1) return false;
                sglO_alk++;
                esterO = nei;
                alkRoot = cn;
                esterOs.push_back(nei);
                alkRoots.push_back(cn);
            }
        } else if (isPhos && bo == 1 && (nz == 9 || nz == 17 || nz == 35 || nz == 53)) {
            halNodes.push_back(nei);
        } else {
            return false;
        }
    }

    const bool monoEsterOk = halNodes.empty() &&
        ((isPhos && dblO == 1 && sglO_OH == 2 && sglO_alk == 1) ||
         (!isPhos && dblO == 2 && sglO_OH == 1 && sglO_alk == 1));
    const bool haloDiesterOk = isPhos && dblO == 1 && sglO_OH == 0 && sglO_alk == 2 && halNodes.size() == 1;
    if (!monoEsterOk && !haloDiesterOk) return false;

    const std::vector<std::set<int>> esterSSSRRings = iupacCollectGraphSSSRRings(env.mol, env.indigoToGraphIdx);
    if (halNodes.empty()) {
        const Section4BranchQuery bq{g, env.mol, alkRoot, esterO, &esterSSSRRings, {}, nullptr};
        QString alkName = stripOuterSingleEnclosure(iupacNameSection4Branch(bq));
        if (alkName.isEmpty()) return false;
        outRes = {true, alkName + (isPhos ? QStringLiteral(" dihydrogen phosphate")
                                          : QStringLiteral(" hydrogen sulfate")), QString()};
        return true;
    }

    const Section4BranchQuery bq1{g, env.mol, alkRoots[0], esterOs[0], &esterSSSRRings, {}, nullptr};
    const Section4BranchQuery bq2{g, env.mol, alkRoots[1], esterOs[1], &esterSSSRRings, {}, nullptr};
    const QString a1 = stripOuterSingleEnclosure(iupacNameSection4Branch(bq1));
    const QString a2 = stripOuterSingleEnclosure(iupacNameSection4Branch(bq2));
    if (a1.isEmpty() || a2.isEmpty()) return false;

    const int hz = g.nodes[halNodes[0]].atomicNumber;
    const QString halStem = (hz == 9) ? QStringLiteral("fluoridate")
                          : (hz == 17) ? QStringLiteral("chloridate")
                          : (hz == 35) ? QStringLiteral("bromidate")
                                       : QStringLiteral("iodidate");
    QString prefixPart;
    if (a1 == a2) {
        const bool isSimple = iupacIsSimpleEsterHydrocarbylGroup(g, alkRoots[0], esterOs[0], esterSSSRRings, a1) &&
                              iupacIsSimpleEsterHydrocarbylGroup(g, alkRoots[1], esterOs[1], esterSSSRRings, a2);
        prefixPart = iupacFormatMultipliedEsterGroup(a1, 2, isSimple);
        if (prefixPart.isEmpty()) return false;
    } else {
        const QString key1 = alphabetizationKey(a1).toLower();
        const QString key2 = alphabetizationKey(a2).toLower();
        const bool firstA = (key1 != key2) ? (key1 < key2) : !locantLess(a2.toLower(), a1.toLower());
        prefixPart = (firstA ? a1 : a2) + QLatin1Char(' ') + (firstA ? a2 : a1);
    }
    outRes = {true, prefixPart + QStringLiteral(" phosphoro") + halStem, QString()};
    return true;
}

bool tryNameSection4NSubstitutedThioamide(const Section4Env &env, IupacResult &outRes) {
    const Graph &g = env.g;
    int countC = 0, countN = 0, countS = 0, countOtherHeavy = 0, numEdges = 0;
    for (const auto &n : g.nodes) {
        numEdges += static_cast<int>(n.neighbors.size());
        if (n.atomicNumber == 6) countC++;
        else if (n.atomicNumber == 7) countN++;
        else if (n.atomicNumber == 16) countS++;
        else if (n.atomicNumber > 1) countOtherHeavy++;
    }
    numEdges /= 2;
    const bool isAcyclic = (numEdges == static_cast<int>(g.nodes.size()) - 1);
    if (!isAcyclic || countN != 1 || (countS != 1 && countS != 2) || countOtherHeavy != 0) return false;

    int nNode = -1;
    for (size_t i = 0; i < g.nodes.size(); ++i) {
        if (g.nodes[i].atomicNumber == 7) { nNode = static_cast<int>(i); break; }
    }
    if (nNode == -1) return false;

    std::vector<int> acylNeighbors;
    std::vector<int> alkylNeighbors;
    for (size_t j = 0; j < g.nodes[nNode].neighbors.size(); ++j) {
        const int nei = g.nodes[nNode].neighbors[j];
        if (g.nodes[nei].atomicNumber == 6 && g.nodes[nNode].bondOrders[j] == 1) {
            bool isAcyl = false;
            for (size_t k = 0; k < g.nodes[nei].neighbors.size(); ++k) {
                if (g.nodes[g.nodes[nei].neighbors[k]].atomicNumber == 16 && g.nodes[nei].bondOrders[k] == 2) {
                    isAcyl = true;
                    break;
                }
            }
            if (isAcyl) acylNeighbors.push_back(nei);
            else alkylNeighbors.push_back(nei);
        }
    }

    if (acylNeighbors.size() >= 2) {
        outRes = {false, QString(), QStringLiteral("Acyclic imides (N-acylamides) are not supported")};
        return true;
    }
    if (acylNeighbors.size() != 1) return false;

    if (countS == 1) {
        if (iupacMolHasStereoOrCisTrans(env.mol)) return false;
        const int c0 = acylNeighbors[0];
        if (alkylNeighbors.size() == 2) {
            const Section4ChainParentQuery pq{
                g, env.mol, {c0}, {c0}, {nNode}, {}, Section4ParentKind::Thioamide, nullptr, nullptr, nullptr
            };
            const QString parentName = iupacNameSection4ChainParent(pq);
            const Section4BranchQuery bq1{g, env.mol, alkylNeighbors[0], nNode, nullptr, {}, nullptr};
            const Section4BranchQuery bq2{g, env.mol, alkylNeighbors[1], nNode, nullptr, {}, nullptr};
            const QString sub1 = iupacNameSection4Branch(bq1);
            const QString sub2 = iupacNameSection4Branch(bq2);
            if (sub1.isEmpty() || sub2.isEmpty()) {
                outRes = {false, QString(), QStringLiteral("Branched or ring N-substituents on thioamides are not supported")};
                return true;
            }
            if (parentName.isEmpty()) {
                outRes = {false, QString(), QStringLiteral("Ring or branched acyl parents on thioamides are not supported")};
                return true;
            }
            const int r1 = iupacCountCarbonSubtree(alkylNeighbors[0], nNode, g);
            const int r2 = iupacCountCarbonSubtree(alkylNeighbors[1], nNode, g);
            if (iupacCountCarbonSubtree(c0, nNode, g) + r1 + r2 != countC) {
                outRes = {false, QString(), QStringLiteral("Thioamides with additional substituents or functional groups are not supported in this phase")};
                return true;
            }
            QString prefix;
            if (r1 == r2 && sub1 == sub2) {
                prefix = QStringLiteral("N,N-") + multiPrefix(2) + sub1;
            } else {
                QString first = sub1, second = sub2;
                if (alphabetizationKey(sub2) < alphabetizationKey(sub1)) { first = sub2; second = sub1; }
                prefix = QStringLiteral("N-") + first + QStringLiteral("-N-") + second;
            }
            outRes = {true, iupacJoinPrefixAndParent(prefix, parentName), QString()};
            return true;
        }
        if (alkylNeighbors.size() == 1) {
            const Section4ChainParentQuery pq{
                g, env.mol, {c0}, {c0}, {nNode}, {}, Section4ParentKind::Thioamide, nullptr, nullptr, nullptr
            };
            const QString parentName = iupacNameSection4ChainParent(pq);
            const Section4BranchQuery bq{g, env.mol, alkylNeighbors[0], nNode, nullptr, {}, nullptr};
            const QString subName = iupacNameSection4Branch(bq);
            if (subName.isEmpty()) {
                outRes = {false, QString(), QStringLiteral("Branched or ring N-substituents on thioamides are not supported")};
                return true;
            }
            if (parentName.isEmpty()) {
                outRes = {false, QString(), QStringLiteral("Ring or branched acyl parents on thioamides are not supported")};
                return true;
            }
            if (iupacCountCarbonSubtree(c0, nNode, g) + iupacCountCarbonSubtree(alkylNeighbors[0], nNode, g) != countC) {
                outRes = {false, QString(), QStringLiteral("Thioamides with additional substituents or functional groups are not supported in this phase")};
                return true;
            }
            outRes = {true, iupacJoinPrefixAndParent(QStringLiteral("N-") + subName, parentName), QString()};
            return true;
        }
    } else if (!alkylNeighbors.empty()) {
        outRes = {false, QString(), QStringLiteral("Thioamides with additional substituents or functional groups are not supported in this phase")};
        return true;
    }
    return false;
}

bool tryNameSection4NSubstitutedHydrazide(const Section4Env &env, IupacResult &outRes) {
    const Graph &g = env.g;
    int countC = 0, countN = 0, countO = 0, countOtherHeavy = 0, numEdges = 0;
    for (const auto &n : g.nodes) {
        numEdges += static_cast<int>(n.neighbors.size());
        if (n.atomicNumber == 6) countC++;
        else if (n.atomicNumber == 7) countN++;
        else if (n.atomicNumber == 8) countO++;
        else if (n.atomicNumber > 1) countOtherHeavy++;
    }
    numEdges /= 2;
    const bool isAcyclic = (numEdges == static_cast<int>(g.nodes.size()) - 1);
    if (!isAcyclic || countN != 2 || countO != 1 || countOtherHeavy != 0 ||
        iupacMolHasStereoOrCisTrans(env.mol)) {
        return false;
    }

    int nNodeNear = -1, nNodeFar = -1, acylCarbon = -1;
    for (size_t i = 0; i < g.nodes.size() && nNodeNear == -1; ++i) {
        if (g.nodes[i].atomicNumber != 7) continue;
        for (size_t j = 0; j < g.nodes[i].neighbors.size(); ++j) {
            const int nei = g.nodes[i].neighbors[j];
            if (g.nodes[nei].atomicNumber == 6 && g.nodes[i].bondOrders[j] == 1) {
                for (size_t k = 0; k < g.nodes[nei].neighbors.size(); ++k) {
                    if (g.nodes[g.nodes[nei].neighbors[k]].atomicNumber == 8 && g.nodes[nei].bondOrders[k] == 2) {
                        nNodeNear = static_cast<int>(i);
                        acylCarbon = nei;
                        break;
                    }
                }
            }
            if (nNodeNear != -1) break;
        }
    }
    if (nNodeNear == -1) return false;

    for (int nei : g.nodes[nNodeNear].neighbors) {
        if (g.nodes[nei].atomicNumber == 7) { nNodeFar = nei; break; }
    }
    if (nNodeFar == -1) return false;

    std::vector<int> alkylNeighborsNear, alkylNeighborsFar;
    for (int nei : g.nodes[nNodeNear].neighbors) {
        if (g.nodes[nei].atomicNumber != 6) continue;
        bool isAcyl = false;
        for (size_t k = 0; k < g.nodes[nei].neighbors.size(); ++k) {
            if (g.nodes[g.nodes[nei].neighbors[k]].atomicNumber == 8 && g.nodes[nei].bondOrders[k] == 2) {
                isAcyl = true;
                break;
            }
        }
        if (!isAcyl) alkylNeighborsNear.push_back(nei);
    }
    for (int nei : g.nodes[nNodeFar].neighbors) {
        if (g.nodes[nei].atomicNumber == 6) alkylNeighborsFar.push_back(nei);
    }

    if (!alkylNeighborsNear.empty() && !alkylNeighborsFar.empty()) {
        if (alkylNeighborsNear.size() == 1 && alkylNeighborsFar.size() == 1) {
            return nameTwoHydrazideSubs(
                HydrazideSubSpec{env, acylCarbon, nNodeNear, alkylNeighborsNear[0], nNodeNear,
                                alkylNeighborsFar[0], nNodeFar, countC, false, false},
                outRes);
        }
        outRes = {false, QString(), QStringLiteral("Hydrazides with substituents on both nitrogens are not supported")};
        return true;
    }
    if (alkylNeighborsNear.size() > 1) {
        outRes = {false, QString(), QStringLiteral("N,N-disubstituted hydrazides are not supported")};
        return true;
    }
    if (alkylNeighborsFar.size() > 1) {
        return nameTwoHydrazideSubs(
            HydrazideSubSpec{env, acylCarbon, nNodeNear, alkylNeighborsFar[0], nNodeFar,
                            alkylNeighborsFar[1], nNodeFar, countC, false, true},
            outRes);
    }
    if (alkylNeighborsNear.size() == 1 || alkylNeighborsFar.size() == 1) {
        const bool isNear = (alkylNeighborsNear.size() == 1);
        const int subNode = isNear ? alkylNeighborsNear[0] : alkylNeighborsFar[0];
        return nameOneHydrazideSub(
            HydrazideSubSpec{env, acylCarbon, nNodeNear, subNode, isNear ? nNodeNear : nNodeFar,
                            -1, -1, countC, isNear, false},
            outRes);
    }
    return false;
}
