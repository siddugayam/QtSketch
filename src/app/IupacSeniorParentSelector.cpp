#include "IupacCoreInternal.h"
#include "IupacSection4Namer.h"
#include "NameAssembly.h"
#include <QRegularExpression>
#include <algorithm>

namespace iupac_core {

static bool isSimpleAcyclicHydrocarbylPrefix(const QString &inner) {
    if (inner == QLatin1String("ethenyl") || inner == QLatin1String("ethynyl") ||
        inner == QLatin1String("phenyl")) return true;
    static const QRegularExpression reSimpleTail(
        QStringLiteral(R"(^(?:an|a?(?:-\d+(?:,\d+)*-(?:di|tri|tetra|penta|hexa)?(?:en|yn))+)(?:-\d+-yl|yl)$)"));
    for (int len = 1; len <= 100; ++len) {
        const QString r = chainRoot(len);
        if (inner == r + QLatin1String("yl")) return true;
        if (len >= 3 && inner == QLatin1String("cyclo") + r + QLatin1String("yl")) return true;
        if (inner.startsWith(r) && reSimpleTail.match(inner.mid(r.size())).hasMatch()) return true;
    }
    return false;
}

static bool isUnsubstitutedRingSystemGroup(const Graph &g, int ar, int sO,
                                           const std::vector<std::set<int>> &allSSSRRings) {
    std::set<int> ringSys;
    for (const auto &r : allSSSRRings) {
        if (r.count(ar)) ringSys.insert(r.begin(), r.end());
    }
    if (ringSys.empty()) return false;
    bool expanded = true;
    while (expanded) {
        expanded = false;
        for (const auto &r : allSSSRRings) {
            bool shares = false, hasNew = false;
            for (int n : r) {
                if (ringSys.count(n)) shares = true;
                else hasNew = true;
            }
            if (shares && hasNew) {
                ringSys.insert(r.begin(), r.end());
                expanded = true;
            }
        }
    }
    std::set<int> visited{sO, ar};
    std::vector<int> q{ar};
    for (size_t qi = 0; qi < q.size(); ++qi) {
        const int u = q[qi];
        for (int nb : g.nodes[u].neighbors) {
            if (g.nodes[nb].atomicNumber <= 1 || visited.count(nb)) continue;
            if (!ringSys.count(nb)) return false;
            visited.insert(nb);
            q.push_back(nb);
        }
    }
    return true;
}

} // namespace iupac_core

bool iupacIsSimpleEsterHydrocarbylGroup(const Graph &g,
                                        int ar,
                                        int sO,
                                        const std::vector<std::set<int>> &allSSSRRings,
                                        const QString &groupName) {
    if (isEntirelyBracketEnclosed(groupName) && groupName.front() != QLatin1Char('(')) return false;
    const QString inner = (isEntirelyBracketEnclosed(groupName) && groupName.front() == QLatin1Char('('))
        ? groupName.mid(1, groupName.size() - 2)
        : groupName;
    if (inner.contains(QLatin1Char('(')) || inner.contains(QLatin1Char(')')) ||
        inner.contains(QLatin1Char('[')) || inner.contains(QLatin1Char(']')) ||
        inner.contains(QLatin1Char('{')) || inner.contains(QLatin1Char('}')) ||
        inner.contains(QLatin1Char(' '))) {
        return false;
    }
    return iupac_core::isSimpleAcyclicHydrocarbylPrefix(inner) ||
        (!inner.startsWith(QLatin1String("bi")) &&
         !inner.startsWith(QLatin1String("ter")) &&
         !inner.startsWith(QLatin1String("quater")) &&
         !inner.startsWith(QLatin1String("spiro")) &&
         !inner.startsWith(QLatin1String("dispiro")) &&
         !inner.startsWith(QLatin1String("trispiro")) &&
         iupac_core::isUnsubstitutedRingSystemGroup(g, ar, sO, allSSSRRings));
}

QString iupacFormatMultipliedEsterGroup(const QString &base, int cnt, bool isSimple) {
    if (cnt <= 1) return base;
    const bool hasPunctOrDigit = base.contains(QLatin1Char('(')) || base.contains(QLatin1Char('[')) ||
                                 base.contains(QLatin1Char('{')) || base.contains(QLatin1Char('-')) ||
                                 base.contains(QLatin1Char(',')) ||
                                 std::any_of(base.begin(), base.end(), [](QChar ch) { return ch.isDigit(); });
    const bool needsEnclosure = !isSimple || hasPunctOrDigit;
    const QString mp = multiPrefix(cnt);
    const QString mult = isSimple ? mp
                       : (cnt == 2) ? QStringLiteral("bis")
                       : (cnt == 3) ? QStringLiteral("tris")
                                    : (mp.isEmpty() ? QString() : (mp + QStringLiteral("kis")));
    if (mult.isEmpty()) return QString();
    QString body = base;
    if (needsEnclosure && !isEntirelyBracketEnclosed(base)) {
        int topRank = 0, depth = 0;
        for (int i = 0; i < base.size(); ++i) {
            const QChar c = base[i];
            if (c == QLatin1Char('{') && i > 0 && base[i - 1] == QLatin1Char('^')) {
                while (i < base.size() && base[i] != QLatin1Char('}')) ++i;
                continue;
            }
            if (c == QLatin1Char('(') || c == QLatin1Char('[') || c == QLatin1Char('{')) {
                if (depth == 0) {
                    topRank = std::max(topRank, c == QLatin1Char('{') ? 3 : (c == QLatin1Char('[') ? 2 : 1));
                }
                ++depth;
            } else if (c == QLatin1Char(')') || c == QLatin1Char(']') || c == QLatin1Char('}')) {
                depth = std::max(0, depth - 1);
            }
        }
        if (topRank == 2) body = QLatin1Char('{') + base + QLatin1Char('}');
        else if (topRank == 1) body = QLatin1Char('[') + base + QLatin1Char(']');
        else body = QLatin1Char('(') + base + QLatin1Char(')');
    }
    return mult + body;
}

namespace iupac_core {

QString iupacFormatMultiEsterAlkylPrefixImpl(const MultiEsterPrefixQuery &q)
{
    const auto &pEsters = q.pEsters;
    const auto &esterAlkylRoot = q.esterAlkylRoot;
    const auto &esterOxygen = q.esterOxygen;
    const auto &g = q.g;
    const auto &allSSSRRings = q.allSSSRRings;
    const auto &indigoToGraphIdx = q.indigoToGraphIdx;
    int mol = q.mol;
    const auto &stereoByGraphId = q.stereoByGraphId;
    std::set<int> *handledBranchStereoIds = q.handledBranchStereoIds;
    const auto &branchBondStereo = q.branchBondStereo;
    std::set<std::pair<int, int>> *handledBranchBonds = q.handledBranchBonds;
    std::map<QString, int> counts;
    std::map<QString, bool> isSimpleByBase;
    for (int ec : pEsters) {
        auto itRoot = esterAlkylRoot.find(ec);
        auto itOx = esterOxygen.find(ec);
        if (itRoot == esterAlkylRoot.end() || itOx == esterOxygen.end()) return QString();
        int ar = itRoot->second;
        int sO = itOx->second;
        QString an = iupacNameEsterOAlkylGroupImpl(EsterOAlkylQuery{g, ar, sO, allSSSRRings, {}, indigoToGraphIdx, mol, stereoByGraphId, handledBranchStereoIds, branchBondStereo, handledBranchBonds});
        if (an.isEmpty()) return QString();
        const bool isSimple = iupacIsSimpleEsterHydrocarbylGroup(g, ar, sO, allSSSRRings, an);
        isSimpleByBase[an] = isSimpleByBase.count(an) ? (isSimpleByBase[an] && isSimple) : isSimple;
        counts[an]++;
    }
    std::vector<std::pair<QString, QString>> parts; // (sortKey, formattedPiece)
    for (const auto &kv : counts) {
        const QString &base = kv.first;
        const QString piece = iupacFormatMultipliedEsterGroup(base, kv.second, isSimpleByBase[base]);
        if (piece.isEmpty()) return QString();
        parts.push_back({alphabetizationKey(base).toLower(), piece});
    }
    std::sort(parts.begin(), parts.end(), [](const auto &a, const auto &b) {
        if (a.first != b.first) return a.first < b.first;
        return a.second < b.second;
    });
    QStringList joined;
    for (const auto &p : parts) joined.append(p.second);
    return joined.join(' ');
}

ParentChoice selectSeniorParent(
    const Graph &g,
    const std::set<int> &ringNodeSet,
    const std::vector<std::set<int>> &allSSSRRings,
    const FunctionalGroupClassification &fgc,
    bool alwaysCheckHeteroatom)
{
    ParentChoice choice;
    GroupType combinedWinner = fgc.combinedWinner;
    choice.winningClass = combinedWinner;
    if (combinedWinner == GroupType::NONE) {
        return choice;
    }

    auto isOnTargetRing = [&](int cNode) -> bool {
        return isExocyclicPrincipalCarbonOnRing(g, cNode, combinedWinner, ringNodeSet);
    };

    bool hasRingEster = false;
    if (combinedWinner == GroupType::ESTER) {
        for (const auto &pair : fgc.carbonGroup) {
            if (pair.second == GroupType::ESTER && isOnTargetRing(pair.first)) {
                hasRingEster = true;
                break;
            }
        }
    }

    std::set<int> allRingNodes;
    for (const auto &r : allSSSRRings) {
        allRingNodes.insert(r.begin(), r.end());
    }
    bool targetRingHasHeteroatom = false;
    for (int n : ringNodeSet) {
        if (g.nodes[n].atomicNumber != 6) {
            targetRingHasHeteroatom = true;
            break;
        }
    }

    for (const auto &pair : fgc.carbonGroup) {
        if (pair.second != combinedWinner) continue;
        int cNode = pair.first;
        bool isOnThisRing = isOnTargetRing(cNode);
        if (isOnThisRing) {
            ++choice.ringCount;
        } else {
            // An alkyl substituent on an endocyclic ring N (or tertiary ring N against
            // a heteroaromatic parent ring) is not a senior competing acyclic amine chain.
            if (combinedWinner == GroupType::AMINE) {
                bool cInAnyRing = allRingNodes.count(cNode) > 0;
                bool hasValidAmineN = false;
                for (size_t k = 0; k < g.nodes[cNode].neighbors.size(); ++k) {
                    int nei = g.nodes[cNode].neighbors[k];
                    if (g.nodes[nei].atomicNumber == 7 && g.nodes[cNode].bondOrders[k] == 1 &&
                        !isNitroNitrogen(nei, cNode, g) && !isNitrosoNitrogen(nei, cNode, g) &&
                        !isAzideNitrogen(nei, cNode, g) && !isIsocyanateNitrogen(nei, cNode, g)) {
                        if (!allRingNodes.count(nei) ||
                            (cInAnyRing && (!targetRingHasHeteroatom || g.nodes[nei].totalH >= 1))) {
                            hasValidAmineN = true;
                            break;
                        }
                    }
                }
                if (!hasValidAmineN) continue;
            }
            // An O-acyloxy substituent (-O-C(=O)R) separated from ringNodeSet by
            // its ester single oxygen does not compete against a ring-attached
            // carboxylate ester (P-65.6.3.3.2 / P-44).
            if (combinedWinner == GroupType::ESTER && hasRingEster && fgc.esterOxygen.count(cNode)) {
                int sO = fgc.esterOxygen.at(cNode);
                std::set<int> visAcyl{cNode};
                std::vector<int> qAcyl{cNode};
                bool acylReachesRing = false;
                for (size_t qi = 0; qi < qAcyl.size() && !acylReachesRing; ++qi) {
                    for (int an : g.nodes[qAcyl[qi]].neighbors) {
                        if (an == sO) continue;
                        if (ringNodeSet.count(an) > 0) { acylReachesRing = true; break; }
                        if (g.nodes[an].atomicNumber == 6 && visAcyl.insert(an).second) {
                            qAcyl.push_back(an);
                        }
                    }
                }
                if (!acylReachesRing) continue;
            }
            ++choice.chainDeepCount;
            ++choice.chainCount;
        }
    }

    if (alwaysCheckHeteroatom || choice.ringCount > 0) {
        for (int n : ringNodeSet) {
            if (g.nodes[n].atomicNumber != 6) {
                choice.ringHasHeteroatom = true;
                break;
            }
        }
    }

    if (!choice.ringHasHeteroatom &&
        (choice.chainCount > choice.ringCount ||
         (choice.chainCount == choice.ringCount && choice.chainDeepCount > 0))) {
        bool onlyFusedRingNAmineAlkyl = false;
        if (allSSSRRings.size() >= 2 && ringNodeSet.size() >= 7 &&
            combinedWinner == GroupType::AMINE && choice.ringCount > 0 &&
            choice.chainCount == choice.ringCount) {
            onlyFusedRingNAmineAlkyl = true;
            for (const auto &pair : fgc.carbonGroup) {
                if (pair.second != GroupType::AMINE) continue;
                int cNode = pair.first;
                if (isOnTargetRing(cNode)) continue;
                bool bondedToRingAttachedN = false;
                for (size_t k = 0; k < g.nodes[cNode].neighbors.size(); ++k) {
                    int nei = g.nodes[cNode].neighbors[k];
                    if (g.nodes[nei].atomicNumber == 7 && g.nodes[cNode].bondOrders[k] == 1 && !ringNodeSet.count(nei)) {
                        for (int nNei : g.nodes[nei].neighbors) {
                            if (ringNodeSet.count(nNei)) { bondedToRingAttachedN = true; break; }
                        }
                    }
                    if (bondedToRingAttachedN) break;
                }
                if (!bondedToRingAttachedN) { onlyFusedRingNAmineAlkyl = false; break; }
            }
        }
        if (!onlyFusedRingNAmineAlkyl) {
            choice.kind = SeniorParentKind::CHAIN_PARENT;
        }
    }
    return choice;
}

bool shouldDemoteRingToSubstituent(
    const FunctionalGroupClassification &fgcSubScan,
    GroupType ringBestGroup)
{
    if (ringBestGroup == GroupType::NONE) {
        return fgcSubScan.winningRingGroup == GroupType::NONE ||
               groupSeniorityRank(fgcSubScan.winningChainGroup) <= groupSeniorityRank(fgcSubScan.winningRingGroup);
    }
    return fgcSubScan.winningChainGroup != GroupType::NONE &&
           groupSeniorityRank(fgcSubScan.winningChainGroup) <= groupSeniorityRank(ringBestGroup);
}

bool detectPeriFusion(const Graph &g, const std::vector<std::set<int>> &allSSSRRings, std::set<int> *outPeriCenters) {
    const int nRings = static_cast<int>(allSSSRRings.size());
    std::vector<bool> ringHasDouble(nRings, false);
    for (int r = 0; r < nRings; ++r) {
        for (int n : allSSSRRings[r]) {
            for (int order : g.nodes[n].bondOrders) {
                if (order == 2 || order == 4) {
                    ringHasDouble[r] = true;
                    break;
                }
            }
            if (ringHasDouble[r]) break;
        }
    }

    bool hasPeri = false;
    for (int i = 0; i < nRings; ++i) {
        if (!ringHasDouble[i]) continue;
        for (int j = i + 1; j < nRings; ++j) {
            if (!ringHasDouble[j]) continue;
            for (int k = j + 1; k < nRings; ++k) {
                if (!ringHasDouble[k]) continue;
                for (int n : allSSSRRings[i]) {
                    if (allSSSRRings[j].count(n) && allSSSRRings[k].count(n)) {
                        if (!outPeriCenters) return true;
                        hasPeri = true;
                        outPeriCenters->insert(n);
                    }
                }
            }
        }
    }
    return hasPeri;
}

} // namespace iupac_core
