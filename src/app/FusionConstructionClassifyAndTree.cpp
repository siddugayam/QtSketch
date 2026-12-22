#include "FusionConstructionInternal.h"

#include <algorithm>
#include <queue>

namespace fusion_construction_internal {

bool fcHitsFr32Limitation(const ComponentTree &tree) {
    if (tree.components.size() < 3) return false;
    int n = static_cast<int>(tree.components.size());
    std::vector<std::vector<bool>> adj(n, std::vector<bool>(n, false));
    for (const auto &j : tree.junctions) {
        if (j.comp1 >= 0 && j.comp1 < n && j.comp2 >= 0 && j.comp2 < n && j.comp1 != j.comp2) {
            adj[j.comp1][j.comp2] = true;
            adj[j.comp2][j.comp1] = true;
        }
    }
    for (int i = 0; i < n; ++i) {
        for (int j = i + 1; j < n; ++j) {
            if (!adj[i][j]) continue;
            for (int k = j + 1; k < n; ++k) {
                if (adj[i][k] && adj[j][k]) return true;
            }
        }
    }
    return false;
}

static bool nodesAdjacent(const Graph &g, int a1, int a2) {
    if (a1 < 0 || a2 < 0 || a1 >= static_cast<int>(g.nodes.size())) return false;
    for (int nei : g.nodes[a1].neighbors) {
        if (nei == a2) return true;
    }
    return false;
}

static int ringHeteroDist(const Graph &g, const std::set<int> &ringAtoms, int a1, int a2) {
    if (nodesAdjacent(g, a1, a2)) return 1;
    for (int nei : g.nodes[a1].neighbors) {
        if (!ringAtoms.count(nei)) continue;
        if (nodesAdjacent(g, a2, nei)) return 2;
    }
    return 3;
}

FusionComponent fcClassifyMonocycle(int ringIdx, const std::set<int> &ringAtoms, const Graph &g) {
    FusionComponent comp;
    comp.ringCount = 1;
    comp.ringIndices = {ringIdx};
    comp.atomIndices = ringAtoms;

    int nAtoms = static_cast<int>(ringAtoms.size());
    std::map<int, int> heteroCounts;
    for (int a : ringAtoms) {
        if (a >= 0 && a < static_cast<int>(g.nodes.size())) {
            int z = g.nodes[a].atomicNumber;
            if (z != 6) heteroCounts[z]++;
        }
    }

    if (heteroCounts.empty()) {
        if (nAtoms == 6) { comp.name = "benzene"; comp.prefix = "benzo"; comp.seniorityRank = 100; }
        else if (nAtoms == 5) { comp.name = "cyclopentadiene"; comp.prefix = "cyclopenta"; comp.seniorityRank = 101; }
        else if (nAtoms == 7) { comp.name = "cycloheptatriene"; comp.prefix = "cyclohepta"; comp.seniorityRank = 102; }
        else if (nAtoms == 4) { comp.name = "cyclobutadiene"; comp.prefix = "cyclobuta"; comp.seniorityRank = 103; }
        else if (nAtoms == 3) { comp.name = "cyclopropene"; comp.prefix = "cyclopropa"; comp.seniorityRank = 104; }
        else if (nAtoms == 8) { comp.name = "cyclooctatetraene"; comp.prefix = "cycloocta"; comp.seniorityRank = 105; }
        else { comp.name.clear(); comp.prefix.clear(); comp.seniorityRank = 110; }
        return comp;
    }

    int totalHetero = 0;
    for (const auto &kv : heteroCounts) totalHetero += kv.second;
    int numO = heteroCounts[8];
    int numS = heteroCounts[16];
    int numN = heteroCounts[7];
    if (numO + numS + numN != totalHetero) {
        comp.name.clear();
        comp.prefix.clear();
        comp.seniorityRank = 35;
        return comp;
    }

    std::vector<int> nitrogens;
    for (int a : ringAtoms) {
        if (a >= 0 && a < static_cast<int>(g.nodes.size()) && g.nodes[a].atomicNumber == 7) {
            nitrogens.push_back(a);
        }
    }

    auto findRingAtomZ = [&](int targetZ) {
        for (int a : ringAtoms) {
            if (g.nodes[a].atomicNumber == targetZ) return a;
        }
        return -1;
    };

    if (nAtoms == 5) {
        if (numO == 1 && numN == 0 && numS == 0) {
            comp.name = "furan"; comp.prefix = "furo"; comp.seniorityRank = 20;
        } else if (numS == 1 && numN == 0 && numO == 0) {
            comp.name = "thiophene"; comp.prefix = "thieno"; comp.seniorityRank = 21;
        } else if (numN == 1 && numO == 0 && numS == 0) {
            comp.name = "pyrrole"; comp.prefix = "pyrrolo"; comp.seniorityRank = 13;
        } else if (numN == 2 && numO == 0 && numS == 0) {
            bool adjacent = (nitrogens.size() == 2) && nodesAdjacent(g, nitrogens[0], nitrogens[1]);
            if (adjacent) { comp.name = "pyrazole"; comp.prefix = "pyrazolo"; comp.seniorityRank = 10; }
            else { comp.name = "imidazole"; comp.prefix = "imidazo"; comp.seniorityRank = 11; }
        } else if (numN == 3 && numO == 0 && numS == 0) {
            int adjPairs = 0;
            for (size_t i = 0; i < nitrogens.size(); ++i) {
                for (size_t j = i + 1; j < nitrogens.size(); ++j) {
                    if (nodesAdjacent(g, nitrogens[i], nitrogens[j])) adjPairs++;
                }
            }
            if (adjPairs >= 2) { comp.name = "1,2,3-triazole"; comp.prefix = "[1,2,3]triazolo"; comp.seniorityRank = 5; }
            else { comp.name = "1,2,4-triazole"; comp.prefix = "[1,2,4]triazolo"; comp.seniorityRank = 6; }
        } else if (numN == 4 && numO == 0 && numS == 0) {
            comp.name = "tetrazole"; comp.prefix = "tetrazolo"; comp.seniorityRank = 4;
        } else if (numO == 1 && numN == 1 && numS == 0) {
            int oNode = findRingAtomZ(8);
            if (oNode != -1 && !nitrogens.empty() && nodesAdjacent(g, oNode, nitrogens[0])) {
                comp.name = "isoxazole"; comp.prefix = "isoxazolo"; comp.seniorityRank = 15;
            } else {
                comp.name = "oxazole"; comp.prefix = "oxazolo"; comp.seniorityRank = 15;
            }
        } else if (numS == 1 && numN == 1 && numO == 0) {
            int sNode = findRingAtomZ(16);
            if (sNode != -1 && !nitrogens.empty() && nodesAdjacent(g, sNode, nitrogens[0])) {
                comp.name = "isothiazole"; comp.prefix = "isothiazolo"; comp.seniorityRank = 16;
            } else {
                comp.name = "thiazole"; comp.prefix = "thiazolo"; comp.seniorityRank = 16;
            }
        } else {
            comp.name.clear(); comp.prefix.clear(); comp.seniorityRank = 30;
        }
    } else if (nAtoms == 6) {
        if (numN == 2 && numO == 0 && numS == 0) {
            int dist = (nitrogens.size() == 2) ? ringHeteroDist(g, ringAtoms, nitrogens[0], nitrogens[1]) : 3;
            if (dist == 1) { comp.name = "pyridazine"; comp.prefix = "pyridazino"; comp.seniorityRank = 7; }
            else if (dist == 2) { comp.name = "pyrimidine"; comp.prefix = "pyrimido"; comp.seniorityRank = 8; }
            else { comp.name = "pyrazine"; comp.prefix = "pyrazino"; comp.seniorityRank = 9; }
        } else if (numN == 3 && numO == 0 && numS == 0) {
            int adjPairs = 0;
            for (size_t i = 0; i < nitrogens.size(); ++i) {
                for (size_t j = i + 1; j < nitrogens.size(); ++j) {
                    if (nodesAdjacent(g, nitrogens[i], nitrogens[j])) adjPairs++;
                }
            }
            if (adjPairs == 2) { comp.name = "1,2,3-triazine"; comp.prefix = "[1,2,3]triazino"; comp.seniorityRank = 2; }
            else if (adjPairs == 1) { comp.name = "1,2,4-triazine"; comp.prefix = "[1,2,4]triazino"; comp.seniorityRank = 3; }
            else { comp.name = "1,3,5-triazine"; comp.prefix = "[1,3,5]triazino"; comp.seniorityRank = 3; }
        } else if (numN == 1 && numO == 0 && numS == 0) {
            comp.name = "pyridine"; comp.prefix = "pyrido"; comp.seniorityRank = 12;
        } else if (numO == 1 && numN == 0 && numS == 0) {
            comp.name = "pyran"; comp.prefix = "pyrano"; comp.seniorityRank = 22;
        } else if (numS == 1 && numN == 0 && numO == 0) {
            comp.name = "thiopyran"; comp.prefix = "thiopyrano"; comp.seniorityRank = 23;
        } else if (numO == 1 && numN == 1 && numS == 0) {
            int oNode = findRingAtomZ(8);
            int d = (oNode != -1 && !nitrogens.empty()) ? ringHeteroDist(g, ringAtoms, oNode, nitrogens[0]) : 3;
            if (d == 1) { comp.name = "1,2-oxazine"; comp.prefix = "[1,2]oxazino"; }
            else if (d == 2) { comp.name = "1,3-oxazine"; comp.prefix = "[1,3]oxazino"; }
            else { comp.name = "1,4-oxazine"; comp.prefix = "[1,4]oxazino"; }
            comp.seniorityRank = 17;
        } else if (numS == 1 && numN == 1 && numO == 0) {
            int sNode = findRingAtomZ(16);
            int d = (sNode != -1 && !nitrogens.empty()) ? ringHeteroDist(g, ringAtoms, sNode, nitrogens[0]) : 3;
            if (d == 1) { comp.name = "1,2-thiazine"; comp.prefix = "[1,2]thiazino"; }
            else if (d == 2) { comp.name = "1,3-thiazine"; comp.prefix = "[1,3]thiazino"; }
            else { comp.name = "1,4-thiazine"; comp.prefix = "[1,4]thiazino"; }
            comp.seniorityRank = 18;
        } else {
            comp.name.clear(); comp.prefix.clear(); comp.seniorityRank = 14;
        }
    } else if (nAtoms == 7) {
        if (numN == 1 && numO == 0 && numS == 0) {
            comp.name = "azepine"; comp.prefix = "azepino"; comp.seniorityRank = 24;
        } else if (numN == 2 && numO == 0 && numS == 0 && nitrogens.size() == 2) {
            int d = ringHeteroDist(g, ringAtoms, nitrogens[0], nitrogens[1]);
            if (d == 1) { comp.name = "1,2-diazepine"; comp.prefix = "[1,2]diazepino"; }
            else if (d == 2) { comp.name = "1,3-diazepine"; comp.prefix = "[1,3]diazepino"; }
            else { comp.name = "1,4-diazepine"; comp.prefix = "[1,4]diazepino"; }
            comp.seniorityRank = 25;
        } else if (numO == 1 && numN == 0 && numS == 0) {
            comp.name = "oxepine"; comp.prefix = "oxepino"; comp.seniorityRank = 26;
        } else if (numS == 1 && numN == 0 && numO == 0) {
            comp.name = "thiepine"; comp.prefix = "thiepino"; comp.seniorityRank = 27;
        } else if (numO == 1 && numN == 1 && numS == 0) {
            int oNode = findRingAtomZ(8);
            int d = (oNode != -1 && !nitrogens.empty()) ? ringHeteroDist(g, ringAtoms, oNode, nitrogens[0]) : 3;
            if (d == 1) { comp.name = "1,2-oxazepine"; comp.prefix = "[1,2]oxazepino"; }
            else if (d == 2) { comp.name = "1,3-oxazepine"; comp.prefix = "[1,3]oxazepino"; }
            else { comp.name = "1,4-oxazepine"; comp.prefix = "[1,4]oxazepino"; }
            comp.seniorityRank = 28;
        } else if (numS == 1 && numN == 1 && numO == 0) {
            int sNode = findRingAtomZ(16);
            int d = (sNode != -1 && !nitrogens.empty()) ? ringHeteroDist(g, ringAtoms, sNode, nitrogens[0]) : 3;
            if (d == 1) { comp.name = "1,2-thiazepine"; comp.prefix = "[1,2]thiazepino"; }
            else if (d == 2) { comp.name = "1,3-thiazepine"; comp.prefix = "[1,3]thiazepino"; }
            else { comp.name = "1,4-thiazepine"; comp.prefix = "[1,4]thiazepino"; }
            comp.seniorityRank = 29;
        } else {
            comp.name.clear(); comp.prefix.clear(); comp.seniorityRank = 35;
        }
    } else {
        comp.name.clear(); comp.prefix.clear(); comp.seniorityRank = 35;
    }
    return comp;
}

ComponentTree fcBuildTreeFromComponents(
    const std::vector<FusionComponent> &comps,
    int parentIdx,
    const Graph &g)
{
    ComponentTree tree;
    tree.components = comps;
    tree.parentIndex = parentIdx;
    for (size_t i = 0; i < tree.components.size(); ++i) {
        tree.components[i].id = static_cast<int>(i);
    }
    if (parentIdx >= 0 && parentIdx < static_cast<int>(tree.components.size())) {
        tree.components[parentIdx].order = 0;
    }

    for (size_t i = 0; i < tree.components.size(); ++i) {
        for (size_t j = i + 1; j < tree.components.size(); ++j) {
            std::vector<int> commonAtoms;
            for (int a : tree.components[i].atomIndices) {
                if (tree.components[j].atomIndices.count(a)) commonAtoms.push_back(a);
            }
            if (commonAtoms.empty()) continue;

            EdgePairList commonBonds;
            for (size_t u = 0; u < commonAtoms.size(); ++u) {
                for (size_t v = u + 1; v < commonAtoms.size(); ++v) {
                    if (nodesAdjacent(g, commonAtoms[u], commonAtoms[v])) {
                        commonBonds.push_back({commonAtoms[u], commonAtoms[v]});
                    }
                }
            }
            if (!commonBonds.empty() || commonAtoms.size() >= 2) {
                FusionJunction junc;
                junc.comp1 = static_cast<int>(i);
                junc.comp2 = static_cast<int>(j);
                junc.sharedAtoms = commonAtoms;
                junc.sharedBonds = commonBonds;
                tree.junctions.push_back(junc);
            }
        }
    }

    if (tree.parentIndex >= 0) {
        std::vector<int> order(tree.components.size(), -1);
        order[tree.parentIndex] = 0;
        std::queue<int> q;
        q.push(tree.parentIndex);
        while (!q.empty()) {
            int curr = q.front();
            q.pop();
            for (const auto &j : tree.junctions) {
                int nei = -1;
                if (j.comp1 == curr) nei = j.comp2;
                else if (j.comp2 == curr) nei = j.comp1;
                if (nei >= 0 && order[nei] == -1) {
                    order[nei] = order[curr] + 1;
                    q.push(nei);
                }
            }
        }
        for (size_t i = 0; i < tree.components.size(); ++i) {
            tree.components[i].order = (order[i] >= 0) ? order[i] : 1;
        }
    }

    tree.valid = true;
    return tree;
}

ParentScore fcScoreTree(const ComponentTree &tree, const Graph &g) {
    ParentScore score;
    if (tree.parentIndex < 0 || tree.parentIndex >= static_cast<int>(tree.components.size())) {
        return score;
    }
    const auto &p = tree.components[tree.parentIndex];
    bool hasHetero = false;
    for (int a : p.atomIndices) {
        if (a >= 0 && a < static_cast<int>(g.nodes.size()) && g.nodes[a].atomicNumber != 6) {
            hasHetero = true;
            break;
        }
    }
    score.heteroParent = hasHetero;
    score.parentRingCount = p.ringCount;
    score.parentSeniority = p.seniorityRank;
    score.noFr7Fallback = !fcHitsFr32Limitation(tree);
    score.parentName = p.name;
    score.sortedParentRings = std::vector<int>(p.ringIndices.begin(), p.ringIndices.end());
    std::sort(score.sortedParentRings.begin(), score.sortedParentRings.end());

    std::map<QString, int> attachedNameCounts;
    int bestInterparentSeniority = 9999;
    for (size_t i = 0; i < tree.components.size(); ++i) {
        if (static_cast<int>(i) == tree.parentIndex) continue;
        int ord = tree.components[i].order;
        if (ord == 1) {
            score.firstOrderCount++;
            attachedNameCounts[tree.components[i].prefix]++;
            if (tree.components[i].seniorityRank > 0 && tree.components[i].seniorityRank < bestInterparentSeniority) {
                bestInterparentSeniority = tree.components[i].seniorityRank;
            }
        } else if (ord > 1) {
            score.higherOrderCount++;
        }
    }
    score.interparentSeniority = bestInterparentSeniority;
    for (const auto &pair : attachedNameCounts) {
        if (pair.second > score.maxIdenticalAttached) {
            score.maxIdenticalAttached = pair.second;
        }
    }
    return score;
}

QString fcAlphabetizationKey(const QString &pName) {
    QString s = pName;
    if ((s.startsWith("(") && s.endsWith(")")) || (s.startsWith("[") && s.endsWith("]"))) {
        s = s.mid(1, s.length() - 2);
    } else if (s.startsWith("(") || s.startsWith("[")) {
        s = s.mid(1);
    }
    if (s.startsWith("(")) {
        int closeParen = s.indexOf(')');
        if (closeParen != -1 && closeParen + 1 < s.length() && s[closeParen + 1] == '-') {
            s = s.mid(closeParen + 2);
        }
    }
    int i = 0;
    while (i < s.length() && (s[i].isDigit() || s[i] == ',')) i++;
    if (i > 0 && i < s.length() && s[i] == '-') {
        s = s.mid(i + 1);
    }
    return s;
}

static std::vector<QStringList> collectBranches(
    const ComponentTree &tree,
    int compIdx,
    const IntGrid &treeAdj)
{
    std::vector<std::pair<QString, QStringList>> branches;
    for (int child : treeAdj[compIdx]) {
        auto subBranches = collectBranches(tree, child, treeAdj);
        QStringList fullBranch;
        for (const auto &b : subBranches) fullBranch.append(b);
        fullBranch.append(tree.components[child].prefix.isEmpty()
                              ? tree.components[child].name
                              : tree.components[child].prefix);
        QString key = fcAlphabetizationKey(fullBranch.first()).toLower();
        branches.push_back({key, fullBranch});
    }
    std::sort(branches.begin(), branches.end(), [](const auto &a, const auto &b) {
        return a.first < b.first;
    });
    std::vector<QStringList> result;
    for (const auto &p : branches) result.push_back(p.second);
    return result;
}

QStringList fcOrderCitation(const ComponentTree &tree) {
    QStringList result;
    if (!tree.valid || tree.parentIndex < 0 || tree.parentIndex >= static_cast<int>(tree.components.size())) {
        return result;
    }
    int n = static_cast<int>(tree.components.size());
    IntGrid treeAdj(n);
    for (const auto &j : tree.junctions) {
        if (j.comp1 < 0 || j.comp1 >= n || j.comp2 < 0 || j.comp2 >= n) continue;
        int o1 = tree.components[j.comp1].order;
        int o2 = tree.components[j.comp2].order;
        if (o2 == o1 + 1) treeAdj[j.comp1].push_back(j.comp2);
        else if (o1 == o2 + 1) treeAdj[j.comp2].push_back(j.comp1);
    }

    auto parentBranches = collectBranches(tree, tree.parentIndex, treeAdj);
    for (const auto &b : parentBranches) result.append(b);
    result.append(tree.components[tree.parentIndex].name);
    return result;
}

} // namespace fusion_construction_internal
