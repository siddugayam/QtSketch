#include "IupacSection4Namer.h"
#include "NameAssembly.h"
#include "indigo.h"
#include <QStringList>
#include <algorithm>
#include <climits>
#include <map>
#include <set>
#include <tuple>
#include <vector>

namespace {

struct ChainDfsState {
    const Graph &g;
    int nNode = -1;
    const std::set<int> &allRingAtoms;
    std::vector<int> currentPath;
    std::vector<bool> visited;
    std::vector<std::vector<int>> pathsFromNei;
};

void collectAcyclicChainPaths(ChainDfsState &st, int curr) {
    bool extended = false;
    for (int nei : st.g.nodes[curr].neighbors) {
        if (st.g.nodes[nei].atomicNumber == 6 && nei != st.nNode &&
            !st.allRingAtoms.count(nei) && !st.visited[nei]) {
            extended = true;
            st.visited[nei] = true;
            st.currentPath.push_back(nei);
            collectAcyclicChainPaths(st, nei);
            st.currentPath.pop_back();
            st.visited[nei] = false;
        }
    }
    if (!extended) {
        st.pathsFromNei.push_back(st.currentPath);
    }
}

struct AcyclicAmineParentChoice {
    int bestC = -1;
    int bestLen = 0;
    int bestUnsat = -1;
    int bestLoc = INT_MAX;
    int bestSubCount = -1;
    std::vector<int> bestSubLocs;
    std::vector<std::pair<QString, int>> bestAlphaSubs;
};

int selectBestAcyclicAmineCarbon(const Section4Env &env,
                                 int nNode,
                                 const std::vector<int> &alkylNeighbors,
                                 const std::vector<std::set<int>> &sssrRings,
                                 const std::set<int> &allRingAtoms) {
    const Graph &g = env.g;
    AcyclicAmineParentChoice best;
    for (int cNei : alkylNeighbors) {
        ChainDfsState st{g, nNode, allRingAtoms, {cNei}, std::vector<bool>(g.nodes.size(), false), {}};
        st.visited[cNei] = true;
        collectAcyclicChainPaths(st, cNei);
        const auto &pathsFromNei = st.pathsFromNei;

        auto evalChain = [&](const std::vector<int> &ch) {
            const int len = static_cast<int>(ch.size());
            if (best.bestC != -1 && len < best.bestLen) return;
            int unsat = 0;
            for (size_t i = 0; i + 1 < ch.size(); ++i) {
                const int u = ch[i], v = ch[i + 1];
                for (size_t k = 0; k < g.nodes[u].neighbors.size(); ++k) {
                    if (g.nodes[u].neighbors[k] == v && g.nodes[u].bondOrders[k] > 1) {
                        unsat++;
                        break;
                    }
                }
            }
            const std::set<int> chSet(ch.begin(), ch.end());
            std::vector<std::vector<int>> dirs = {ch};
            if (len > 1) {
                std::vector<int> rev = ch;
                std::reverse(rev.begin(), rev.end());
                if (rev != ch) dirs.push_back(std::move(rev));
            }
            for (const auto &dCh : dirs) {
                int amineLoc = 1;
                std::vector<int> subLocs;
                std::vector<std::pair<int, int>> subAtt;
                for (int i = 0; i < len; ++i) {
                    const int u = dCh[i];
                    if (u == cNei) amineLoc = i + 1;
                    for (int nei : g.nodes[u].neighbors) {
                        if (nei == nNode || chSet.count(nei) || g.nodes[nei].atomicNumber == 1) continue;
                        subLocs.push_back(i + 1);
                        subAtt.push_back({u, nei});
                    }
                }
                const int subCount = static_cast<int>(subLocs.size());
                const auto candKey = std::make_tuple(-len, -unsat, amineLoc, -subCount, subLocs);
                const auto bestKey = std::make_tuple(-best.bestLen, -best.bestUnsat, best.bestLoc,
                                                     -best.bestSubCount, best.bestSubLocs);
                if (best.bestC != -1 && bestKey < candKey) continue;
                std::set<int> chForb = chSet;
                chForb.insert(nNode);
                std::vector<std::pair<QString, int>> alphaSubs;
                for (size_t si = 0; si < subAtt.size(); ++si) {
                    QString sName = iupacNameAmineCandidateSub(
                        g, subAtt[si].first, subAtt[si].second, chForb, sssrRings, env.mol);
                    if (sName.isEmpty()) sName = QString::number(g.nodes[subAtt[si].second].atomicNumber);
                    alphaSubs.push_back({alphabetizationKey(sName).toLower(), subLocs[si]});
                }
                std::sort(alphaSubs.begin(), alphaSubs.end());
                if (best.bestC == -1 || candKey < bestKey || alphaSubs < best.bestAlphaSubs) {
                    best = {cNei, len, unsat, amineLoc, subCount, std::move(subLocs), std::move(alphaSubs)};
                }
            }
        };

        for (const auto &p : pathsFromNei) evalChain(p);
        for (size_t i = 0; i < pathsFromNei.size(); ++i) {
            for (size_t j = i + 1; j < pathsFromNei.size(); ++j) {
                if (pathsFromNei[i].size() >= 2 && pathsFromNei[j].size() >= 2 &&
                    pathsFromNei[i][1] != pathsFromNei[j][1]) {
                    const int combLen = static_cast<int>(pathsFromNei[i].size() + pathsFromNei[j].size()) - 1;
                    if (best.bestC != -1 && combLen < best.bestLen) continue;
                    std::vector<int> combined;
                    combined.reserve(static_cast<size_t>(combLen));
                    combined.insert(combined.end(), pathsFromNei[j].rbegin(), pathsFromNei[j].rend() - 1);
                    combined.insert(combined.end(), pathsFromNei[i].begin(), pathsFromNei[i].end());
                    evalChain(combined);
                }
            }
        }
    }
    return best.bestC;
}

struct AcyclicAmineParentResult {
    int maxIdx = -1;
    QString parentName;
    std::vector<Section4AmineSub> &substituents;
};

bool nameAcyclicAmineParentChain(const Section4Env &env,
                                 int nNode,
                                 const std::vector<int> &alkylNeighbors,
                                 const std::vector<std::set<int>> &sssrRings,
                                 AcyclicAmineParentResult &out) {
    int &outMaxIdx = out.maxIdx;
    QString &outParentName = out.parentName;
    const Graph &g = env.g;
    std::set<int> allRingAtoms;
    for (const auto &r : sssrRings) allRingAtoms.insert(r.begin(), r.end());

    const int bestC = selectBestAcyclicAmineCarbon(env, nNode, alkylNeighbors, sssrRings, allRingAtoms);
    if (bestC == -1) return false;
    outMaxIdx = bestC;

    std::set<int> compNodes = {bestC};
    std::vector<int> bfsQ = {bestC};
    for (size_t qi = 0; qi < bfsQ.size(); ++qi) {
        const int u = bfsQ[qi];
        for (int nei : g.nodes[u].neighbors) {
            if (nei == nNode || allRingAtoms.count(nei)) continue;
            if (g.nodes[nei].atomicNumber == 6 && !compNodes.count(nei)) {
                compNodes.insert(nei);
                bfsQ.push_back(nei);
            }
        }
    }

    struct AmineRingAttach {
        int attachC;
        int ringNode;
    };
    std::vector<AmineRingAttach> ringAttachments;
    bool hasNonSingleRingBond = false;
    bool hasNonCarbonAcyclicSub = false;
    for (int u : compNodes) {
        for (size_t j = 0; j < g.nodes[u].neighbors.size(); ++j) {
            const int nei = g.nodes[u].neighbors[j];
            if (nei == nNode || compNodes.count(nei)) continue;
            if (allRingAtoms.count(nei)) {
                if (g.nodes[u].bondOrders[j] != 1) hasNonSingleRingBond = true;
                ringAttachments.push_back({u, nei});
            } else if (g.nodes[nei].atomicNumber > 1) {
                hasNonCarbonAcyclicSub = true;
            }
        }
    }

    if (ringAttachments.empty()) {
        Section4ChainParentQuery pq{
            g, env.mol, {bestC}, {bestC}, {nNode}, {}, Section4ParentKind::Amine, nullptr, nullptr, nullptr
        };
        outParentName = iupacNameSection4ChainParent(pq);
    } else if (hasNonSingleRingBond) {
        return false;
    } else {
        bool isLinearSingleTerminalRing = (ringAttachments.size() == 1 && !hasNonCarbonAcyclicSub);
        if (isLinearSingleTerminalRing) {
            int terminalC = -1;
            if (compNodes.size() == 1) {
                terminalC = bestC;
            } else {
                int otherEndCount = 0;
                for (int u : compNodes) {
                    int deg = 0;
                    for (int nei : g.nodes[u].neighbors) {
                        if (compNodes.count(nei)) deg++;
                    }
                    if (u == bestC) {
                        if (deg != 1) { isLinearSingleTerminalRing = false; break; }
                    } else {
                        if (deg > 2) { isLinearSingleTerminalRing = false; break; }
                        if (deg == 1) { terminalC = u; otherEndCount++; }
                    }
                }
                if (otherEndCount != 1) isLinearSingleTerminalRing = false;
            }
            if (ringAttachments[0].attachC != terminalC) isLinearSingleTerminalRing = false;
        }

        std::set<int> excludeNodes = {nNode};
        excludeNodes.insert(allRingAtoms.begin(), allRingAtoms.end());
        if (isLinearSingleTerminalRing) {
            const auto &ra = ringAttachments[0];
            const Section4BranchQuery bq{g, env.mol, ra.ringNode, ra.attachC, &sssrRings, {ra.attachC}, nullptr};
            const QString rName = iupacNameSection4Branch(bq);
            if (rName.isEmpty()) return false;
            out.substituents.push_back({QString::number(static_cast<int>(compNodes.size())) + QLatin1Char('-') + rName, rName});
            Section4ChainParentQuery pq{
                g, env.mol, {bestC}, {bestC}, excludeNodes, {}, Section4ParentKind::Amine, nullptr, nullptr, nullptr
            };
            outParentName = iupacNameSection4ChainParent(pq);
        } else {
            std::vector<std::pair<int, QString>> extraSubs;
            for (const auto &ra : ringAttachments) {
                const Section4BranchQuery bq{g, env.mol, ra.ringNode, ra.attachC, &sssrRings, {ra.attachC}, nullptr};
                const QString rName = iupacNameSection4Branch(bq);
                if (rName.isEmpty()) return false;
                extraSubs.push_back({ra.attachC, rName});
            }
            Section4ChainParentQuery pq{
                g, env.mol, {bestC}, {bestC}, excludeNodes, extraSubs, Section4ParentKind::Amine, nullptr, nullptr, nullptr
            };
            outParentName = iupacNameSection4ChainParent(pq);
        }
    }

    if (outParentName.endsWith(QLatin1String("ethanamine")) &&
        !outParentName.endsWith(QLatin1String("methanamine")) &&
        outParentName != QLatin1String("ethanamine")) {
        outParentName.replace(QStringLiteral("ethanamine"), QStringLiteral("ethan-1-amine"));
    }
    return !outParentName.isEmpty();
}

} // namespace

std::vector<std::set<int>> iupacCollectGraphSSSRRings(int mol,
                                                      const std::map<int, int> &indigoToGraphIdx) {
    std::vector<std::set<int>> sssrRings;
    const int sssrIter = indigoIterateSSSR(mol);
    if (sssrIter < 0) return sssrRings;
    int subMol = 0;
    while ((subMol = indigoNext(sssrIter)) != 0) {
        std::set<int> rNodes;
        const int ringAtomIter = indigoIterateAtoms(subMol);
        if (ringAtomIter >= 0) {
            int atomHandle = 0;
            while ((atomHandle = indigoNext(ringAtomIter)) != 0) {
                const int idx = indigoIndex(atomHandle);
                const auto it = indigoToGraphIdx.find(idx);
                if (it != indigoToGraphIdx.end()) rNodes.insert(it->second);
                indigoFree(atomHandle);
            }
            indigoFree(ringAtomIter);
        }
        sssrRings.push_back(std::move(rNodes));
        indigoFree(subMol);
    }
    indigoFree(sssrIter);
    return sssrRings;
}

QString iupacFormatMultipliedAmineSubstituent(int count, const QString &name) {
    if (count <= 1) return name;
    bool isComplex = name.startsWith('(') || name.startsWith('[');
    if (!isComplex) {
        for (QChar ch : name) {
            if (ch.isDigit()) {
                isComplex = true;
                break;
            }
        }
    }
    if (!isComplex) return multiPrefix(count) + name;

    const QString prefix = (count == 2) ? QStringLiteral("bis")
                         : ((count == 3) ? QStringLiteral("tris")
                                         : (multiPrefix(count) + QStringLiteral("kis")));
    QString wrapped = name;
    if (!isEntirelyBracketEnclosed(name)) {
        wrapped = (name.contains('(') || name.contains(')'))
            ? (QLatin1Char('[') + name + QLatin1Char(']'))
            : (QLatin1Char('(') + name + QLatin1Char(')'));
    }
    return prefix + wrapped;
}

QString iupacAssembleGroupedAmineName(std::vector<Section4AmineSub> substituents,
                                      const QString &parentName) {
    std::vector<QString> locants;
    locants.reserve(substituents.size());
    for (const auto &s : substituents) {
        const int dashIdx = s.formatted.indexOf('-');
        locants.push_back(dashIdx >= 0 ? s.formatted.left(dashIdx) : QString());
    }

    std::vector<size_t> order(substituents.size());
    for (size_t i = 0; i < order.size(); ++i) order[i] = i;
    std::sort(order.begin(), order.end(), [&](size_t a, size_t b) {
        return alphabetizationKey(substituents[a].sortKey).toLower() <
               alphabetizationKey(substituents[b].sortKey).toLower();
    });

    std::vector<Section4AmineSub> sortedSubs;
    std::vector<QString> sortedLocants;
    for (size_t idx : order) {
        sortedSubs.push_back(substituents[idx]);
        sortedLocants.push_back(locants[idx]);
    }
    substituents = std::move(sortedSubs);
    locants = std::move(sortedLocants);

    std::vector<Section4AmineSub> groupedSubstituents;
    for (size_t i = 0; i < substituents.size();) {
        size_t j = i + 1;
        while (j < substituents.size() && substituents[j].sortKey == substituents[i].sortKey) j++;
        const int count = static_cast<int>(j - i);
        if (count == 1) {
            groupedSubstituents.push_back(substituents[i]);
        } else {
            std::vector<QString> nLocs, numLocs;
            for (size_t k = i; k < j; ++k) {
                if (locants[k].startsWith('N')) nLocs.push_back(locants[k]);
                else numLocs.push_back(locants[k]);
            }
            std::sort(numLocs.begin(), numLocs.end(), [](const QString &a, const QString &b) {
                return a.toInt() < b.toInt();
            });
            QStringList combined;
            for (const auto &l : nLocs) combined << l;
            for (const auto &l : numLocs) combined << l;
            const QString locPrefix = combined.join(QLatin1Char(',')) + QLatin1Char('-');
            const QString multiplied = iupacFormatMultipliedAmineSubstituent(count, substituents[i].sortKey);
            groupedSubstituents.push_back({locPrefix + multiplied, substituents[i].sortKey});
        }
        i = j;
    }

    QString fullName;
    for (const auto &sub : groupedSubstituents) {
        fullName += sub.formatted;
        if (!fullName.endsWith('-')) fullName += QLatin1Char('-');
    }
    if (fullName.endsWith('-')) fullName.chop(1);
    if (!fullName.isEmpty() && !parentName.isEmpty() && parentName.at(0).isDigit()) {
        fullName += QLatin1Char('-');
    }
    fullName += parentName;
    return fullName;
}

bool tryNameSection4NSubstitutedAmine(const Section4Env &env, IupacResult &outRes) {
    const Graph &g = env.g;
    int countN = 0;
    for (const auto &n : g.nodes) {
        if (n.atomicNumber == 7) countN++;
    }
    if (countN < 1) return false;

    const std::vector<std::set<int>> sssrRings = iupacCollectGraphSSSRRings(env.mol, env.indigoToGraphIdx);
    std::set<int> allRingAtoms;
    for (const auto &r : sssrRings) allRingAtoms.insert(r.begin(), r.end());

    int acyclicNCount = 0, acyclicOtherHeavy = 0, nNode = -1;
    for (size_t i = 0; i < g.nodes.size(); ++i) {
        const int z = g.nodes[i].atomicNumber;
        if (z == 7 && !allRingAtoms.count(static_cast<int>(i))) {
            acyclicNCount++;
            nNode = static_cast<int>(i);
        } else if (z > 1 && z != 6 && z != 7 && z != 9 && z != 17 && z != 35 && z != 53 &&
                   !allRingAtoms.count(static_cast<int>(i))) {
            acyclicOtherHeavy++;
        }
    }
    if (acyclicNCount != 1 || acyclicOtherHeavy != 0 || nNode == -1) return false;

    int heavyNeighbors = 0;
    for (int nei : g.nodes[nNode].neighbors) {
        if (g.nodes[nei].atomicNumber > 1) heavyNeighbors++;
    }
    std::vector<int> alkylNeighbors;
    for (size_t j = 0; j < g.nodes[nNode].neighbors.size(); ++j) {
        const int nei = g.nodes[nNode].neighbors[j];
        if (g.nodes[nei].atomicNumber == 6 && g.nodes[nNode].bondOrders[j] == 1) {
            alkylNeighbors.push_back(nei);
        }
    }

    const int a = indigoGetAtom(env.mol, g.nodes[nNode].indigoIdx);
    int charge = 0;
    if (a >= 0) {
        indigoGetCharge(a, &charge);
        indigoFree(a);
    }
    if (charge != 0 || (heavyNeighbors != 2 && heavyNeighbors != 3) ||
        static_cast<int>(alkylNeighbors.size()) != heavyNeighbors) {
        return false;
    }

    int ringNei = -1;
    for (int c : alkylNeighbors) {
        if (allRingAtoms.count(c)) {
            ringNei = c;
            break;
        }
    }
    if (ringNei != -1 && countN != 1) return false;

    env.ensureStereo();
    const std::map<std::pair<int, int>, QChar> &amineBondCIP = env.getBondCIP();
    std::set<int> amineHandledStereo;
    std::set<std::pair<int, int>> amineHandledBonds;
    Section4StereoState stereoState{env.stereoByGraphId, amineBondCIP, &amineHandledStereo, &amineHandledBonds};

    int maxIdx = -1;
    QString parentName;
    QString ringStereoPfx;
    std::vector<Section4AmineSub> substituents;

    if (ringNei != -1) {
        maxIdx = ringNei;
        const Section4RingAmineParentInput rIn{env, nNode, ringNei, sssrRings, stereoState};
        if (!iupacTryResolveRingAmineParent(rIn, parentName, ringStereoPfx, substituents)) return false;
    } else if (iupacMolHasStereoOrCisTrans(env.mol)) {
        return false;
    } else {
        AcyclicAmineParentResult acycOut{-1, QString(), substituents};
        if (!nameAcyclicAmineParentChain(env, nNode, alkylNeighbors, sssrRings, acycOut)) return false;
        maxIdx = acycOut.maxIdx;
        parentName = std::move(acycOut.parentName);
    }

    for (int cSub : alkylNeighbors) {
        if (cSub == maxIdx) continue;
        const Section4BranchQuery bq{g, env.mol, cSub, nNode, &sssrRings, {nNode}, &stereoState};
        const QString subName = iupacNameSection4Branch(bq);
        if (subName.isEmpty()) return false;
        substituents.push_back({QStringLiteral("N-") + subName, subName});
    }

    const QString fullName = ringStereoPfx + iupacAssembleGroupedAmineName(std::move(substituents), parentName);
    for (const auto &kv : env.stereoByGraphId) {
        if (!amineHandledStereo.count(kv.first)) return false;
    }
    for (const auto &kv : amineBondCIP) {
        if (!amineHandledBonds.count(kv.first)) return false;
    }

    outRes = {true, fullName, QString()};
    return true;
}
