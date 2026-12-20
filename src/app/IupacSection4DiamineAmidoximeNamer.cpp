#include "IupacSection4Namer.h"
#include "NameAssembly.h"
#include <QRegularExpression>
#include <QStringList>
#include <algorithm>
#include <map>
#include <set>
#include <vector>

namespace {

QString normalizeDiamineBranchName(QString bName) {
    if (bName == QLatin1String("(1-phenylmethyl)") || bName == QLatin1String("1-phenylmethyl") ||
        bName == QLatin1String("(phenylmethyl)") || bName == QLatin1String("phenylmethyl")) {
        return QStringLiteral("benzyl");
    }
    if (bName.startsWith(QLatin1String("(1-")) && bName.endsWith(QLatin1String("methyl)"))) {
        const QString inner = bName.mid(3, bName.length() - 10);
        return (inner.startsWith('(') && inner.endsWith(')'))
            ? (QLatin1Char('[') + inner + QStringLiteral("methyl]"))
            : (QLatin1Char('(') + inner + QStringLiteral("methyl)"));
    }
    if (bName.startsWith(QLatin1String("1-")) && bName.endsWith(QLatin1String("methyl"))) {
        const QString inner = bName.mid(2, bName.length() - 8);
        return (inner.startsWith('(') && inner.endsWith(')'))
            ? (QLatin1Char('[') + inner + QStringLiteral("methyl]"))
            : (QLatin1Char('(') + inner + QStringLiteral("methyl)"));
    }
    return bName;
}

struct DiamineSubQuery {
    const Section4Env &env;
    int nNode = -1;
    int backboneNeighbor = -1;
    const std::vector<std::set<int>> &sssrRings;
    const std::set<int> &nPairForbid;
    Section4StereoState &stereo;
};

bool collectDiamineNSubs(const DiamineSubQuery &dq, std::vector<QString> &subs) {
    const Graph &g = dq.env.g;
    for (size_t i = 0; i < g.nodes[dq.nNode].neighbors.size(); ++i) {
        const int nei = g.nodes[dq.nNode].neighbors[i];
        if (nei == dq.backboneNeighbor) continue;
        if (g.nodes[dq.nNode].bondOrders[i] != 1) return false;
        const Section4BranchQuery bq{
            g, dq.env.mol, nei, dq.nNode, &dq.sssrRings, dq.nPairForbid, &dq.stereo
        };
        QString bName = iupacNameSection4Branch(bq);
        if (bName.isEmpty()) return false;
        subs.push_back(normalizeDiamineBranchName(std::move(bName)));
    }
    return true;
}

bool isSymmetricDiamineBackbone(const Graph &g,
                                const std::vector<int> &path,
                                const std::map<std::pair<int, int>, QChar> &diamBondCIP) {
    std::vector<int> fwdComb, revComb, fwdDb, revDb;
    std::vector<std::pair<int, int>> fwdSt, revSt;
    const int bLen = static_cast<int>(path.size()) - 2;
    for (int idx = 1; idx < bLen; ++idx) {
        const int u = path[idx];
        const int v = path[idx + 1];
        int bo = 1;
        for (size_t nb = 0; nb < g.nodes[u].neighbors.size(); ++nb) {
            if (g.nodes[u].neighbors[nb] == v) {
                bo = g.nodes[u].bondOrders[nb];
                break;
            }
        }
        if (bo == 2 || bo == 3) {
            fwdComb.push_back(idx);
            revComb.push_back(bLen - idx);
            if (bo == 2) {
                fwdDb.push_back(idx);
                revDb.push_back(bLen - idx);
                const auto bKey = std::make_pair(std::min(u, v), std::max(u, v));
                const auto bIt = diamBondCIP.find(bKey);
                if (bIt != diamBondCIP.end()) {
                    const int sRank = iupacStereoDescriptorRank(bIt->second);
                    fwdSt.push_back({idx, sRank});
                    revSt.push_back({bLen - idx, sRank});
                }
            }
        }
    }
    std::sort(revComb.begin(), revComb.end());
    std::sort(revDb.begin(), revDb.end());
    std::sort(revSt.begin(), revSt.end());
    return fwdComb == revComb && fwdDb == revDb && fwdSt == revSt;
}

QString formatDiaminePrefix(const std::vector<QString> &n1Substs,
                            const std::vector<QString> &n2Substs,
                            const QString &locN1,
                            const QString &locN2) {
    std::map<QString, QStringList> subGroups;
    for (const QString &s : n1Substs) subGroups[s].append(locN1);
    for (const QString &s : n2Substs) subGroups[s].append(locN2);

    struct SubGroup {
        QString name;
        QStringList locs;
    };
    auto nLocantValue = [](const QString &loc) -> int {
        return loc.mid(1).toInt();
    };
    std::vector<SubGroup> groups;
    for (auto it = subGroups.begin(); it != subGroups.end(); ++it) {
        QStringList sortedLocs = it->second;
        std::sort(sortedLocs.begin(), sortedLocs.end(), [&](const QString &a, const QString &b) {
            return nLocantValue(a) < nLocantValue(b);
        });
        groups.push_back({it->first, sortedLocs});
    }
    std::sort(groups.begin(), groups.end(), [](const SubGroup &a, const SubGroup &b) {
        const QString ka = alphabetizationKey(a.name).toLower();
        const QString kb = alphabetizationKey(b.name).toLower();
        return (ka != kb) ? (ka < kb) : (a.name < b.name);
    });

    QString prefix;
    for (size_t i = 0; i < groups.size(); ++i) {
        if (i > 0) prefix += QLatin1Char('-');
        prefix += groups[i].locs.join(QLatin1Char(','));
        prefix += QLatin1Char('-');
        prefix += iupacFormatMultipliedAmineSubstituent(static_cast<int>(groups[i].locs.size()), groups[i].name);
    }
    return prefix;
}

} // namespace

bool tryNameSection4Amidoxime(const Graph &g, IupacResult &outRes) {
    int countC = 0, countN = 0, countO = 0, countOtherHeavy = 0;
    for (const auto &n : g.nodes) {
        if (n.atomicNumber == 6) countC++;
        else if (n.atomicNumber == 7) countN++;
        else if (n.atomicNumber == 8) countO++;
        else if (n.atomicNumber > 1) countOtherHeavy++;
    }
    if (countN != 2 || countO != 1 || countOtherHeavy != 0) return false;

    int amidoximeCarbon = -1, doubleN = -1, singleN = -1;
    for (size_t i = 0; i < g.nodes.size(); ++i) {
        if (g.nodes[i].atomicNumber != 6) continue;
        int dN = -1, sN = -1;
        for (size_t j = 0; j < g.nodes[i].neighbors.size(); ++j) {
            const int nei = g.nodes[i].neighbors[j];
            const int order = g.nodes[i].bondOrders[j];
            if (g.nodes[nei].atomicNumber == 7) {
                if (order == 2) dN = nei;
                else if (order == 1) sN = nei;
            }
        }
        if (dN != -1 && sN != -1) {
            amidoximeCarbon = static_cast<int>(i);
            doubleN = dN;
            singleN = sN;
            break;
        }
    }
    if (amidoximeCarbon == -1) return false;

    bool terminalOH = false;
    for (size_t j = 0; j < g.nodes[doubleN].neighbors.size(); ++j) {
        const int nei = g.nodes[doubleN].neighbors[j];
        const int order = g.nodes[doubleN].bondOrders[j];
        if (g.nodes[nei].atomicNumber == 8 && order == 1) {
            if (g.nodes[nei].totalH >= 1 || g.nodes[nei].neighbors.size() == 1) {
                terminalOH = true;
                break;
            }
        }
    }
    const bool unsubAmino = (g.nodes[singleN].totalH >= 2 || g.nodes[singleN].neighbors.size() == 1);
    if (!terminalOH || !unsubAmino) return false;

    int rStart = -1;
    bool validR = true;
    for (size_t j = 0; j < g.nodes[amidoximeCarbon].neighbors.size(); ++j) {
        const int nei = g.nodes[amidoximeCarbon].neighbors[j];
        if (nei != doubleN && nei != singleN) {
            if (g.nodes[nei].atomicNumber == 6) {
                if (rStart != -1 || g.nodes[amidoximeCarbon].bondOrders[j] != 1) validR = false;
                rStart = nei;
            } else if (g.nodes[nei].atomicNumber != 1) {
                validR = false;
            }
        }
    }
    if (!validR) return false;

    const int expectedChainLen = (rStart != -1) ? iupacCountPlainAlkylChain(rStart, amidoximeCarbon, g) : 0;
    if (expectedChainLen != countC - 1) return false;

    const QString name = QStringLiteral("N'-hydroxy") + chainRoot(countC) + QStringLiteral("animidamide");
    outRes = {true, name, QString()};
    return true;
}

bool tryNameSection4NSubstitutedDiamine(const Section4Env &env, IupacResult &outRes) {
    const Graph &g = env.g;
    int countN = 0, countOtherHeavy = 0;
    for (const auto &n : g.nodes) {
        if (n.atomicNumber == 7) countN++;
        else if (n.atomicNumber > 1 && n.atomicNumber != 6 && n.atomicNumber != 8 &&
                 n.atomicNumber != 9 && n.atomicNumber != 17 && n.atomicNumber != 35 && n.atomicNumber != 53) {
            countOtherHeavy++;
        }
    }
    if (countN < 2 || countOtherHeavy != 0) return false;

    const std::vector<std::set<int>> sssrRings = iupacCollectGraphSSSRRings(env.mol, env.indigoToGraphIdx);
    int nNode1 = -1, nNode2 = -1, acyclicNCount = 0;
    for (size_t i = 0; i < g.nodes.size(); ++i) {
        if (g.nodes[i].atomicNumber != 7) continue;
        bool inRing = false;
        for (const auto &r : sssrRings) {
            if (r.count(static_cast<int>(i))) {
                inRing = true;
                break;
            }
        }
        if (!inRing) {
            acyclicNCount++;
            if (nNode1 == -1) nNode1 = static_cast<int>(i);
            else if (nNode2 == -1) nNode2 = static_cast<int>(i);
        }
    }
    if (acyclicNCount != 2 || nNode1 == -1 || nNode2 == -1) return false;

    std::map<int, int> parentMap;
    std::vector<int> q = {nNode1};
    parentMap[nNode1] = -1;
    while (!q.empty()) {
        const int curr = q.front();
        q.erase(q.begin());
        if (curr == nNode2) break;
        for (int nei : g.nodes[curr].neighbors) {
            if (parentMap.try_emplace(nei, curr).second) {
                q.push_back(nei);
            }
        }
    }
    if (parentMap.find(nNode2) == parentMap.end()) return false;

    std::vector<int> path;
    for (int curr = nNode2; curr != -1; curr = parentMap[curr]) path.push_back(curr);
    std::reverse(path.begin(), path.end());
    if (path.size() < 4) return false;
    for (size_t i = 1; i + 1 < path.size(); ++i) {
        if (g.nodes[path[i]].atomicNumber != 6) return false;
    }

    const int backboneLen = static_cast<int>(path.size()) - 2;
    for (size_t i = 1; i + 1 < path.size(); ++i) {
        int heavyDegree = 0;
        for (int nei : g.nodes[path[i]].neighbors) {
            if (g.nodes[nei].atomicNumber > 1) heavyDegree++;
        }
        if (heavyDegree != 2) return false;
    }

    bool hasCarboxylicAcid = false;
    bool hasOtherSeniorGroup = false;
    for (const auto &n : g.nodes) {
        if (n.atomicNumber == 6) {
            bool hasDblO = false, hasSglOH = false, hasTripleN = false;
            for (size_t k = 0; k < n.neighbors.size(); ++k) {
                const int nei = n.neighbors[k];
                const int nz = g.nodes[nei].atomicNumber;
                const int ord = n.bondOrders[k];
                if (nz == 8 && ord == 2) hasDblO = true;
                else if (nz == 8 && ord == 1 && (g.nodes[nei].totalH >= 1 || g.nodes[nei].neighbors.size() == 1)) hasSglOH = true;
                else if (nz == 7 && ord == 3) hasTripleN = true;
            }
            if (hasDblO && hasSglOH) {
                hasCarboxylicAcid = true;
                break;
            }
            if (hasDblO || hasTripleN || hasSglOH) hasOtherSeniorGroup = true;
        } else if (n.atomicNumber == 16) {
            for (size_t k = 0; k < n.neighbors.size(); ++k) {
                if (g.nodes[n.neighbors[k]].atomicNumber == 8 && n.bondOrders[k] == 2) {
                    hasOtherSeniorGroup = true;
                    break;
                }
            }
        }
    }
    if (hasCarboxylicAcid) {
        outRes = {false, QString(), QStringLiteral("Branched, ring, or unsaturated chains on N-substituted diamines are not supported")};
        return true;
    }
    if (hasOtherSeniorGroup) return false;

    static const QRegularExpression reLeadStereo(
        R"(^(\((?:[EZ]|(?:\d+[a-z]?'*)?(?:RS|SR|Ra|Sa|R|S|E|Z|r|s|M|P)\*?)(?:,(?:[EZ]|(?:\d+[a-z]?'*)?(?:RS|SR|Ra|Sa|R|S|E|Z|r|s|M|P)\*?))*\)-))");
    env.ensureStereo();
    const std::map<std::pair<int, int>, QChar> &diamBondCIP = env.getBondCIP();
    std::set<int> diamHandledStereo;
    std::set<std::pair<int, int>> diamHandledBonds;
    Section4StereoState stereoState{env.stereoByGraphId, diamBondCIP, &diamHandledStereo, &diamHandledBonds};

    std::set<int> backboneCarbons;
    for (size_t i = 1; i + 1 < path.size(); ++i) backboneCarbons.insert(path[i]);
    const std::set<int> principalCarbons = {path[1], path[path.size() - 2]};
    const std::set<int> nPairForbid = {nNode1, nNode2};
    std::map<int, int> backboneNodeLocants;

    Section4ChainParentQuery pq{
        g, env.mol, backboneCarbons, principalCarbons, nPairForbid,
        {}, Section4ParentKind::Amine, &sssrRings, &stereoState, &backboneNodeLocants
    };
    QString bareResName = iupacNameSection4ChainParent(pq);
    if (bareResName.isEmpty() || !bareResName.endsWith(QLatin1String("diamine"))) return false;

    QString diamStereoPfx;
    const QRegularExpressionMatch sm = reLeadStereo.match(bareResName);
    if (sm.hasMatch()) {
        diamStereoPfx = sm.captured(1);
        bareResName = bareResName.mid(diamStereoPfx.length());
    }

    std::vector<QString> n1Substs, n2Substs;
    if (!collectDiamineNSubs({env, nNode1, path[1], sssrRings, nPairForbid, stereoState}, n1Substs) ||
        !collectDiamineNSubs({env, nNode2, path[path.size() - 2], sssrRings, nPairForbid, stereoState}, n2Substs)) {
        return false;
    }

    QString locN1, locN2;
    if (!isSymmetricDiamineBackbone(g, path, diamBondCIP)) {
        const auto itB1 = backboneNodeLocants.find(path[1]);
        const auto itB2 = backboneNodeLocants.find(path[path.size() - 2]);
        if (itB1 == backboneNodeLocants.end() || itB2 == backboneNodeLocants.end()) return false;
        locN1 = QLatin1Char('N') + QString::number(itB1->second);
        locN2 = QLatin1Char('N') + QString::number(itB2->second);
    } else {
        std::vector<QString> n1Sorted = n1Substs;
        std::vector<QString> n2Sorted = n2Substs;
        auto cmpAlpha = [](const QString &a, const QString &b) {
            const QString ka = alphabetizationKey(a).toLower();
            const QString kb = alphabetizationKey(b).toLower();
            return (ka != kb) ? (ka < kb) : (a < b);
        };
        std::sort(n1Sorted.begin(), n1Sorted.end(), cmpAlpha);
        std::sort(n2Sorted.begin(), n2Sorted.end(), cmpAlpha);

        bool n1IsFirst = true;
        if (n1Sorted.size() != n2Sorted.size()) {
            n1IsFirst = n1Sorted.size() > n2Sorted.size();
        } else {
            for (size_t i = 0; i < n1Sorted.size(); ++i) {
                if (cmpAlpha(n1Sorted[i], n2Sorted[i])) { n1IsFirst = true; break; }
                if (cmpAlpha(n2Sorted[i], n1Sorted[i])) { n1IsFirst = false; break; }
            }
        }
        locN1 = n1IsFirst ? QStringLiteral("N1") : (QLatin1Char('N') + QString::number(backboneLen));
        locN2 = n1IsFirst ? (QLatin1Char('N') + QString::number(backboneLen)) : QStringLiteral("N1");
    }

    const QString prefix = formatDiaminePrefix(n1Substs, n2Substs, locN1, locN2);
    for (const auto &kv : env.stereoByGraphId) {
        if (!diamHandledStereo.count(kv.first)) return false;
    }
    for (const auto &kv : diamBondCIP) {
        if (!diamHandledBonds.count(kv.first)) return false;
    }

    outRes = {true, diamStereoPfx + prefix + bareResName, QString()};
    return true;
}
