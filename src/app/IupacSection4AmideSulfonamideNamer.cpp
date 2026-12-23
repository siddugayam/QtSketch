#include "IupacSection4Namer.h"
#include "NameAssembly.h"
#include <vector>

namespace {

struct ChalcogenAmideInput {
    const Section4Env &env;
    Section4ParentKind kind;
    int anchorNode = -1;
    int parentRootC = -1;
    int nNode = -1;
    std::vector<int> alkylNeighbors;
    int totalC = 0;
    const char *subErrMsg = "";
    const char *parentErrMsg = "";
    const char *extraErrMsg = "";
};

bool nameDisubstitutedChalcogenAmide(const ChalcogenAmideInput &in, IupacResult &outRes) {
    const Graph &g = in.env.g;
    const Section4ChainParentQuery pq{
        g, in.env.mol, {in.parentRootC}, {in.parentRootC}, {in.anchorNode},
        {}, in.kind, nullptr, nullptr, nullptr
    };
    const QString parentName = iupacNameSection4ChainParent(pq);
    const Section4BranchQuery bq1{g, in.env.mol, in.alkylNeighbors[0], in.nNode, nullptr, {}, nullptr};
    const Section4BranchQuery bq2{g, in.env.mol, in.alkylNeighbors[1], in.nNode, nullptr, {}, nullptr};
    const QString sub1 = iupacNameSection4Branch(bq1);
    const QString sub2 = iupacNameSection4Branch(bq2);

    if (sub1.isEmpty() || sub2.isEmpty()) {
        outRes = {false, QString(), QString::fromLatin1(in.subErrMsg)};
        return true;
    }
    if (parentName.isEmpty()) {
        outRes = {false, QString(), QString::fromLatin1(in.parentErrMsg)};
        return true;
    }
    const int rPrimeLen1 = iupacCountCarbonSubtree(in.alkylNeighbors[0], in.nNode, g);
    const int rPrimeLen2 = iupacCountCarbonSubtree(in.alkylNeighbors[1], in.nNode, g);
    if (iupacCountCarbonSubtree(in.parentRootC, in.anchorNode, g) + rPrimeLen1 + rPrimeLen2 != in.totalC) {
        outRes = {false, QString(), QString::fromLatin1(in.extraErrMsg)};
        return true;
    }

    QString prefix;
    if (rPrimeLen1 == rPrimeLen2 && sub1 == sub2) {
        prefix = QStringLiteral("N,N-") + multiPrefix(2) + sub1;
    } else {
        QString first = sub1;
        QString second = sub2;
        if (alphabetizationKey(sub2) < alphabetizationKey(sub1)) {
            first = sub2;
            second = sub1;
        }
        prefix = QStringLiteral("N-") + first + QStringLiteral("-N-") + second;
    }
    outRes = {true, iupacJoinPrefixAndParent(prefix, parentName), QString()};
    return true;
}

bool nameMonosubstitutedChalcogenAmide(const ChalcogenAmideInput &in, IupacResult &outRes) {
    const Graph &g = in.env.g;
    const Section4ChainParentQuery pq{
        g, in.env.mol, {in.parentRootC}, {in.parentRootC}, {in.anchorNode},
        {}, in.kind, nullptr, nullptr, nullptr
    };
    const QString parentName = iupacNameSection4ChainParent(pq);
    const Section4BranchQuery bq{g, in.env.mol, in.alkylNeighbors[0], in.nNode, nullptr, {}, nullptr};
    const QString subName = iupacNameSection4Branch(bq);

    if (subName.isEmpty()) {
        outRes = {false, QString(), QString::fromLatin1(in.subErrMsg)};
        return true;
    }
    if (parentName.isEmpty()) {
        outRes = {false, QString(), QString::fromLatin1(in.parentErrMsg)};
        return true;
    }
    if (iupacCountCarbonSubtree(in.parentRootC, in.anchorNode, g) +
        iupacCountCarbonSubtree(in.alkylNeighbors[0], in.nNode, g) != in.totalC) {
        outRes = {false, QString(), QString::fromLatin1(in.extraErrMsg)};
        return true;
    }

    outRes = {true, iupacJoinPrefixAndParent(QStringLiteral("N-") + subName, parentName), QString()};
    return true;
}

} // namespace

bool tryNameSection4NSubstitutedAmide(const Section4Env &env, IupacResult &outRes) {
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
    if (!isAcyclic || countN != 1 || (countO != 1 && countO != 2) || countOtherHeavy != 0) return false;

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
            bool hasDblO = false;
            bool hasSglO = false;
            for (size_t k = 0; k < g.nodes[nei].neighbors.size(); ++k) {
                if (g.nodes[g.nodes[nei].neighbors[k]].atomicNumber == 8) {
                    if (g.nodes[nei].bondOrders[k] == 2) hasDblO = true;
                    else if (g.nodes[nei].bondOrders[k] == 1) hasSglO = true;
                }
            }
            if (hasDblO && hasSglO) return false;
            if (hasDblO) acylNeighbors.push_back(nei);
            else alkylNeighbors.push_back(nei);
        }
    }

    if (acylNeighbors.size() >= 2) {
        outRes = {false, QString(), QStringLiteral("Acyclic imides (N-acylamides) are not supported")};
        return true;
    }
    if (acylNeighbors.size() != 1) return false;

    if (countO == 1) {
        if (iupacMolHasStereoOrCisTrans(env.mol)) return false;
        const ChalcogenAmideInput in{
            env, Section4ParentKind::Amide, nNode, acylNeighbors[0], nNode, alkylNeighbors, countC,
            "Branched or ring N-substituents on amides are not supported",
            "Ring or branched acyl parents on amides are not supported",
            "Amides with additional substituents or functional groups are not supported in this phase"
        };
        if (alkylNeighbors.size() == 2) return nameDisubstitutedChalcogenAmide(in, outRes);
        if (alkylNeighbors.size() == 1) return nameMonosubstitutedChalcogenAmide(in, outRes);
    } else if (!alkylNeighbors.empty()) {
        outRes = {false, QString(), QStringLiteral("Amides with additional substituents or functional groups are not supported in this phase")};
        return true;
    }
    return false;
}

bool tryNameSection4NSubstitutedSulfonamide(const Section4Env &env, IupacResult &outRes) {
    const Graph &g = env.g;
    int countC = 0, countN = 0, countO = 0, countS = 0, countOtherHeavy = 0, numEdges = 0;
    for (const auto &n : g.nodes) {
        numEdges += static_cast<int>(n.neighbors.size());
        if (n.atomicNumber == 6) countC++;
        else if (n.atomicNumber == 7) countN++;
        else if (n.atomicNumber == 8) countO++;
        else if (n.atomicNumber == 16) countS++;
        else if (n.atomicNumber > 1) countOtherHeavy++;
    }
    numEdges /= 2;
    const bool isAcyclic = (numEdges == static_cast<int>(g.nodes.size()) - 1);
    if (!isAcyclic || countN != 1 || countS != 1 || (countO != 2 && countO != 1) ||
        countOtherHeavy != 0 || iupacMolHasStereoOrCisTrans(env.mol)) {
        return false;
    }

    int nNode = -1, sNode = -1;
    for (size_t i = 0; i < g.nodes.size(); ++i) {
        if (g.nodes[i].atomicNumber == 7) nNode = static_cast<int>(i);
        else if (g.nodes[i].atomicNumber == 16) sNode = static_cast<int>(i);
    }
    if (nNode == -1 || sNode == -1) return false;

    bool nBondedToS = false;
    for (int nei : g.nodes[nNode].neighbors) {
        if (nei == sNode) { nBondedToS = true; break; }
    }
    if (!nBondedToS) return false;

    const GraphNode &n = g.nodes[nNode];
    if (n.totalH != 0 && n.totalH != 1) return false;

    const size_t expectedDeg = (n.totalH == 0) ? 3 : 2;
    if (n.neighbors.size() != expectedDeg) {
        outRes = {false, QString(),
            (n.totalH == 0)
                ? QStringLiteral("N,N-disubstituted sulfonamide/sulfinamide requires exactly two N-alkyl substituents")
                : QStringLiteral("N-substituted sulfonamide/sulfinamide requires exactly one N-alkyl substituent")};
        return true;
    }

    int sulfonylNeighbor = -1;
    std::vector<int> alkylNeighbors;
    for (size_t j = 0; j < n.neighbors.size(); ++j) {
        const int nei = n.neighbors[j];
        if (g.nodes[nei].atomicNumber == 16) sulfonylNeighbor = nei;
        else if (g.nodes[nei].atomicNumber == 6 && n.bondOrders[j] == 1) alkylNeighbors.push_back(nei);
    }
    const size_t expectedAlkyl = (n.totalH == 0) ? 2 : 1;
    if (sulfonylNeighbor != sNode || alkylNeighbors.size() != expectedAlkyl) {
        outRes = {false, QString(),
            (n.totalH == 0)
                ? QStringLiteral("N,N-disubstituted sulfonamide/sulfinamide requires N bonded to S and two alkyl groups")
                : QStringLiteral("N-substituted sulfonamide/sulfinamide requires N bonded to S and one alkyl group")};
        return true;
    }

    const GraphNode &s = g.nodes[sNode];
    int sDblO = 0, cR = -1;
    for (size_t j = 0; j < s.neighbors.size(); ++j) {
        const int nei = s.neighbors[j];
        if (g.nodes[nei].atomicNumber == 8 && s.bondOrders[j] == 2) sDblO++;
        else if (g.nodes[nei].atomicNumber == 6 && cR == -1) cR = nei;
    }
    if (sDblO != 2 && sDblO != 1) {
        outRes = {false, QString(), QStringLiteral("Sulfur must have exactly 1 or 2 double-bonded oxygens for sulfonamide/sulfinamide")};
        return true;
    }
    if (cR == -1) {
        outRes = {false, QString(), QStringLiteral("Sulfonyl/sulfinyl sulfur must have a carbon neighbor")};
        return true;
    }

    const Section4ParentKind kind = (sDblO == 2) ? Section4ParentKind::Sulfonamide : Section4ParentKind::Sulfinamide;
    const ChalcogenAmideInput in{
        env, kind, sNode, cR, nNode, alkylNeighbors, countC,
        "Branched or ring N-substituents on sulfonamides/sulfinamides are not supported",
        "Ring or branched alkyl parents on sulfonamides/sulfinamides are not supported",
        (n.totalH == 0)
            ? "N,N-disubstituted sulfonamides/sulfinamides with additional substituents or functional groups are not supported in this phase"
            : "N-substituted sulfonamides/sulfinamides with additional substituents or functional groups are not supported in this phase"
    };
    return (n.totalH == 0) ? nameDisubstitutedChalcogenAmide(in, outRes)
                           : nameMonosubstitutedChalcogenAmide(in, outRes);
}
