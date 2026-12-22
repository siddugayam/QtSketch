#include "FusionConstructionInternal.h"

#include <algorithm>
#include <functional>

namespace fusion_construction_internal {

struct BranchResult {
    int compIdx{0};
    QString prefix;
    QString junctionDesc;
    bool isAbbreviated{false};
    bool isHigherOrder{false};
    QString compositeName;
    bool isComposite{false};
};

static std::vector<std::vector<BranchResult>> groupAndSortBranches(const std::vector<BranchResult> &branches) {
    std::vector<std::vector<BranchResult>> groups;
    for (const auto &b : branches) {
        bool placed = false;
        for (auto &grp : groups) {
            if (grp[0].prefix == b.prefix &&
                grp[0].isComposite == b.isComposite &&
                fcStripPrimes(grp[0].compositeName) == fcStripPrimes(b.compositeName)) {
                grp.push_back(b);
                placed = true;
                break;
            }
        }
        if (!placed) groups.push_back({b});
    }
    std::sort(groups.begin(), groups.end(), [](const auto &g1, const auto &g2) {
        return fcAlphabetizationKey(g1[0].prefix).toLower() < fcAlphabetizationKey(g2[0].prefix).toLower();
    });
    return groups;
}

static QString formatBranchGroups(const std::vector<std::vector<BranchResult>> &groups, bool topLevel) {
    QString out;
    for (const auto &grp : groups) {
        int k = static_cast<int>(grp.size());
        if (k == 1) {
            out += (grp[0].isComposite ? grp[0].compositeName : grp[0].prefix) + "[" + grp[0].junctionDesc + "]";
            continue;
        }
        QStringList descs;
        for (const auto &b : grp) descs.append(b.junctionDesc);
        QString combinedDesc;
        if (topLevel) {
            bool allAbbr = true;
            for (const auto &d : descs) {
                if (d.contains("-") || d.contains(":")) allAbbr = false;
            }
            combinedDesc = allAbbr ? ("[" + descs.join(",") + "]") : ("[" + descs.join(":") + "]");
        } else {
            bool hasCol = false;
            for (const auto &d : descs) {
                if (d.contains(":")) { hasCol = true; break; }
            }
            combinedDesc = hasCol ? ("[" + descs.join(";") + "]") : ("[" + descs.join(":") + "]");
        }
        if (grp[0].isComposite) {
            out += fcComplexMultPrefix(k) + "(" + grp[0].compositeName + ")" + combinedDesc;
        } else {
            out += fcSimpleMultPrefix(k) + grp[0].prefix + combinedDesc;
        }
    }
    return out;
}

static IntGrid buildTreeAdjacency(const ComponentTree &tree) {
    int nComps = static_cast<int>(tree.components.size());
    IntGrid treeAdj(nComps);
    for (const auto &j : tree.junctions) {
        auto [host, att] = fcSelectHostAndAtt(tree, j.comp1, j.comp2, false);
        treeAdj[host].push_back(att);
    }
    return treeAdj;
}

static std::map<int, int> computeGroupPrimes(const ComponentTree &tree, const IntGrid &treeAdj) {
    auto subtreesIsomorphic = [&](auto &self, int u, int v) -> bool {
        if (tree.components[u].prefix != tree.components[v].prefix) return false;
        if (treeAdj[u].size() != treeAdj[v].size()) return false;
        if (treeAdj[u].empty()) return true;
        for (size_t i = 0; i < treeAdj[u].size(); ++i) {
            if (!self(self, treeAdj[u][i], treeAdj[v][i])) return false;
        }
        return true;
    };

    int nComps = static_cast<int>(tree.components.size());
    std::map<int, int> groupPrime;
    for (int h = 0; h < nComps; ++h) {
        IntGrid isoGroups;
        for (int c : treeAdj[h]) {
            bool placed = false;
            for (auto &grp : isoGroups) {
                if (subtreesIsomorphic(subtreesIsomorphic, grp[0], c)) {
                    grp.push_back(c);
                    placed = true;
                    break;
                }
            }
            if (!placed) isoGroups.push_back({c});
        }
        for (const auto &grp : isoGroups) {
            if (grp.size() > 1) {
                for (size_t k = 0; k < grp.size(); ++k) groupPrime[grp[k]] = static_cast<int>(k);
            } else {
                groupPrime[grp[0]] = 0;
            }
        }
    }
    return groupPrime;
}

static bool buildJunctionDetailMap(
    const ComponentTree &tree,
    const Graph &g,
    const FusionNamePlan &plan,
    const std::map<int, int> &groupPrime,
    JunctionDetailMap &junctionMap)
{
    std::map<int, int> distinctParents;
    int nextParentPrime = 0;

    for (size_t ji : plan.junctionOrder) {
        const auto &j = tree.junctions[ji];
        auto [host, att] = fcSelectHostAndAtt(tree, j.comp1, j.comp2, false);
        auto [u, v] = fcFindJunctionEndpoints(j);
        if (u == -1 || v == -1) return false;

        const auto &hostNum = plan.allCompNumberings[host][plan.bestConfig[host]];
        const auto &attNum = plan.allCompNumberings[att][plan.bestConfig[att]];

        EdgePair edgeKey{std::min(u, v), std::max(u, v)};
        auto fwd = hostNum.forwardEdge.count(edgeKey) ? hostNum.forwardEdge.at(edgeKey) : EdgePair{u, v};
        int firstHost = fwd.first;
        int secondHost = fwd.second;

        QString letter = hostNum.bondLetters.count(edgeKey) ? hostNum.bondLetters.at(edgeKey) : QString();
        QString loc1 = attNum.atomLocants.count(firstHost) ? attNum.atomLocants.at(firstHost) : QString();
        QString loc2 = attNum.atomLocants.count(secondHost) ? attNum.atomLocants.at(secondHost) : QString();

        bool isHostParent = fcIsCoParent(tree, host);
        int attOrder = tree.components[att].order;
        int basePrimes = (attOrder > 1) ? (attOrder - 1) : 0;
        auto gpIt = groupPrime.find(att);
        int totalPrimes = basePrimes + ((gpIt != groupPrime.end()) ? gpIt->second : 0);
        loc1 = fcAddPrimesToLocant(loc1, totalPrimes);
        loc2 = fcAddPrimesToLocant(loc2, totalPrimes);

        QString periParentLetters;
        QString periAttLocants;
        if (j.sharedBonds.size() >= 2) {
            IntVec path = fcBuildOrientedPeriPath(j, hostNum, attNum);
            if (path.size() != j.sharedBonds.size() + 1) return false;
            QStringList aLocList;
            for (int pAtom : path) {
                if (attNum.atomLocants.count(pAtom)) {
                    const QString &rawLoc = attNum.atomLocants.at(pAtom);
                    if (fcIsFusionCarbonLocant(rawLoc, g.nodes[pAtom].atomicNumber)) continue;
                    aLocList.append(fcAddPrimesToLocant(rawLoc, totalPrimes));
                }
            }
            periAttLocants = aLocList.join(",");
            size_t foundPeriBonds = 0;
            for (size_t pi = 0; pi + 1 < path.size(); ++pi) {
                EdgePair bKey{std::min(path[pi], path[pi + 1]), std::max(path[pi], path[pi + 1])};
                if (hostNum.bondLetters.count(bKey)) {
                    periParentLetters += hostNum.bondLetters.at(bKey);
                    foundPeriBonds++;
                }
            }
            if (foundPeriBonds != j.sharedBonds.size()) periParentLetters.clear();
        }

        if (isHostParent) {
            auto [pIt, pIns] = distinctParents.try_emplace(host, 0);
            if (pIns) pIt->second = nextParentPrime++;
            letter = fcAddPrimesToLocant(letter, pIt->second);
            if (pIt->second > 0 && !periParentLetters.isEmpty()) {
                QString primedLetters;
                for (QChar ch : periParentLetters) {
                    primedLetters += ch;
                    primedLetters += QString(pIt->second, '\'');
                }
                periParentLetters = primedLetters;
            }
        }

        bool hasHigherOrderChildren = fcHasHigherOrderChildren(tree, att);
        bool omitLocants = (!hasHigherOrderChildren && tree.components[att].prefix == "benzo" && isHostParent);

        JunctionDetail jd;
        jd.host = host;
        jd.att = att;
        if (isHostParent) {
            jd.isHigherOrder = false;
            if (j.sharedBonds.size() >= 2) {
                if (periParentLetters.isEmpty()) return false;
                jd.isAbbreviated = omitLocants;
                jd.piece = omitLocants ? periParentLetters : (periAttLocants + "-" + periParentLetters);
            } else if (omitLocants) {
                if (letter.isEmpty()) return false;
                jd.isAbbreviated = true;
                jd.piece = letter;
            } else {
                if (letter.isEmpty() || loc1.isEmpty() || loc2.isEmpty()) return false;
                jd.isAbbreviated = false;
                jd.piece = loc1 + "," + loc2 + "-" + letter;
            }
        } else {
            jd.isHigherOrder = true;
            jd.isAbbreviated = false;
            QString hLoc1 = hostNum.atomLocants.count(firstHost) ? hostNum.atomLocants.at(firstHost) : QString();
            QString hLoc2 = hostNum.atomLocants.count(secondHost) ? hostNum.atomLocants.at(secondHost) : QString();
            if ((j.sharedBonds.size() >= 2 && tree.components[att].ringCount == 1) ||
                (tree.components[att].prefix == "benzo" && j.sharedBonds.size() == 1)) {
                if (fcLocantLess(hLoc2, hLoc1)) std::swap(hLoc1, hLoc2);
                jd.piece = hLoc1 + "," + hLoc2;
            } else {
                jd.piece = loc1 + "," + loc2 + ":" + hLoc1 + "," + hLoc2;
            }
        }
        junctionMap[{host, att}] = jd;
    }
    return true;
}

QString fcAssembleFusionName(const ComponentTree &tree, const Graph &g, const FusionNamePlan &plan) {
    IntGrid treeAdj = buildTreeAdjacency(tree);
    std::map<int, int> groupPrime = computeGroupPrimes(tree, treeAdj);
    JunctionDetailMap junctionMap;
    if (!buildJunctionDetailMap(tree, g, plan, groupPrime, junctionMap)) {
        return QString();
    }

    std::function<BranchResult(int, const JunctionDetail &)> buildBranch = [&](int u, const JunctionDetail &junc) -> BranchResult {
        BranchResult res;
        res.compIdx = u;
        res.prefix = tree.components[u].prefix.isEmpty() ? tree.components[u].name : tree.components[u].prefix;
        res.junctionDesc = junc.piece;
        res.isAbbreviated = junc.isAbbreviated;
        res.isHigherOrder = junc.isHigherOrder;

        if (treeAdj[u].empty()) {
            res.compositeName = res.prefix;
            res.isComposite = false;
            return res;
        }
        res.isComposite = true;
        std::vector<BranchResult> childBranches;
        for (int v : treeAdj[u]) {
            if (junctionMap.count({u, v})) childBranches.push_back(buildBranch(v, junctionMap.at({u, v})));
        }
        res.compositeName = formatBranchGroups(groupAndSortBranches(childBranches), false) + res.prefix;
        return res;
    };

    std::vector<BranchResult> topBranches;
    std::set<int> visitedTop;
    for (size_t i = 0; i < tree.components.size(); ++i) {
        if (!fcIsCoParent(tree, static_cast<int>(i))) continue;
        for (int child : treeAdj[i]) {
            if (visitedTop.count(child) == 0 && junctionMap.count({static_cast<int>(i), child})) {
                visitedTop.insert(child);
                topBranches.push_back(buildBranch(child, junctionMap.at({static_cast<int>(i), child})));
            }
        }
    }

    std::map<int, QStringList> multiParentJunctions;
    for (const auto &kv : junctionMap) {
        if (fcIsCoParent(tree, kv.first.first)) {
            multiParentJunctions[kv.first.second].append(kv.second.piece);
        }
    }
    for (auto &tb : topBranches) {
        if (multiParentJunctions.count(tb.compIdx) && multiParentJunctions[tb.compIdx].size() > 1) {
            auto list = multiParentJunctions[tb.compIdx];
            std::sort(list.begin(), list.end(), [](const QString &a, const QString &b) {
                if (a.contains("'") != b.contains("'")) return !a.contains("'");
                return a < b;
            });
            tb.junctionDesc = list.join(":");
        }
    }

    QString attachedString = formatBranchGroups(groupAndSortBranches(topBranches), true);
    const QString &parentName = tree.components[tree.parentIndex].name;
    int parentCount = 0;
    for (size_t ci = 0; ci < tree.components.size(); ++ci) {
        if (fcIsCoParent(tree, static_cast<int>(ci))) parentCount++;
    }

    QString parentString;
    if (parentCount > 1) {
        parentString = fcSimpleMultPrefix(parentCount) + parentName;
    } else {
        parentString = parentName;
        if (parentString.startsWith("2,1-")) parentString = "[2,1]" + parentString.mid(4);
        else if (parentString.startsWith("1,3-")) parentString = "[1,3]" + parentString.mid(4);
    }
    return attachedString + parentString;
}

QString fcConstructFusionName(const ComponentTree &tree, const Graph &g, int mol) {
    if (!tree.valid || tree.components.empty()) return QString();
    for (const auto &c : tree.components) {
        if (c.name.isEmpty()) return QString();
    }
    if (tree.components.size() == 1) return tree.components[0].name;

    FusionNamePlan plan = fcSearchBestFusionConfig(tree, g, mol);
    if (!plan.valid) return QString();
    return fcAssembleFusionName(tree, g, plan);
}

} // namespace fusion_construction_internal
