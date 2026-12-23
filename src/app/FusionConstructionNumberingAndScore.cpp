#include "FusionConstructionInternal.h"
#include "RetainedRingMatcher.h"
#include "indigo.h"

#include <algorithm>

namespace fusion_construction_internal {

QString fcSideLetter(int idx) {
    if (idx < 26) return QString(QChar('a' + idx));
    return QString(QChar('a' + (idx % 26))) + QString::number(idx / 26);
}

QString fcAddPrimesToLocant(const QString &loc, int numPrimes) {
    if (numPrimes <= 0) return loc;
    int idx = 0;
    while (idx < loc.size() && (loc[idx].isDigit() || loc[idx].isLetter())) {
        if (loc[idx] == '\'') break;
        ++idx;
    }
    QString res = loc;
    res.insert(idx, QString(numPrimes, '\''));
    return res;
}

bool fcLocantLess(const QString &a, const QString &b) {
    int aNum = 0, bNum = 0, aIdx = 0, bIdx = 0;
    while (aIdx < a.size() && a[aIdx].isDigit()) { aNum = aNum * 10 + (a[aIdx].toLatin1() - '0'); ++aIdx; }
    while (bIdx < b.size() && b[bIdx].isDigit()) { bNum = bNum * 10 + (b[bIdx].toLatin1() - '0'); ++bIdx; }
    if (aNum != bNum) return aNum < bNum;
    return a.mid(aIdx) < b.mid(bIdx);
}

QString fcStripPrimes(const QString &s) {
    QString res;
    for (QChar ch : s) {
        if (ch != '\'' && ch != '\"') res.append(ch);
    }
    return res;
}

QString fcSimpleMultPrefix(int k) {
    switch (k) {
        case 2: return "di";
        case 3: return "tri";
        case 4: return "tetra";
        case 5: return "penta";
        case 6: return "hexa";
        default: return QString();
    }
}

QString fcComplexMultPrefix(int k) {
    switch (k) {
        case 2: return "bis";
        case 3: return "tris";
        case 4: return "tetrakis";
        case 5: return "pentakis";
        default: return QString();
    }
}

static bool locantVecLess(const std::vector<QString> &a, const std::vector<QString> &b) {
    for (size_t i = 0; i < std::min(a.size(), b.size()); ++i) {
        if (a[i] != b[i]) return fcLocantLess(a[i], b[i]);
    }
    return a.size() < b.size();
}

bool Fr45Score::operator<(const Fr45Score &other) const {
    if (parentLettersSet != other.parentLettersSet) return parentLettersSet < other.parentLettersSet;
    if (parentLettersCitation != other.parentLettersCitation) return parentLettersCitation < other.parentLettersCitation;
    if (firstOrderLocantsSet != other.firstOrderLocantsSet) return locantVecLess(firstOrderLocantsSet, other.firstOrderLocantsSet);
    if (firstOrderLocantsCitation != other.firstOrderLocantsCitation) return locantVecLess(firstOrderLocantsCitation, other.firstOrderLocantsCitation);
    if (higherOrderLocantsSet != other.higherOrderLocantsSet) return locantVecLess(higherOrderLocantsSet, other.higherOrderLocantsSet);
    if (higherOrderLocantsCitation != other.higherOrderLocantsCitation) return locantVecLess(higherOrderLocantsCitation, other.higherOrderLocantsCitation);
    return false;
}

static int monoHeteroRank(int z) {
    switch (z) {
        case 8: return 1;
        case 16: return 2;
        case 34: return 3;
        case 52: return 4;
        case 7: return 5;
        case 15: return 6;
        case 33: return 7;
        case 51: return 8;
        case 83: return 9;
        case 14: return 10;
        case 32: return 11;
        case 50: return 12;
        case 82: return 13;
        case 5: return 14;
        default: return (z == 6) ? 999 : 99;
    }
}

CompNumList fcGenerateMonocycleNumberings(const FusionComponent &comp, const Graph &g) {
    CompNumList result;
    int n = static_cast<int>(comp.atomIndices.size());
    if (n < 3) return result;

    IntVec cycle;
    IntVec atoms(comp.atomIndices.begin(), comp.atomIndices.end());
    cycle.push_back(atoms[0]);
    std::set<int> visited = {atoms[0]};
    while (static_cast<int>(cycle.size()) < n) {
        int nextNode = -1;
        for (int nei : g.nodes[cycle.back()].neighbors) {
            if (comp.atomIndices.count(nei) && !visited.count(nei)) { nextNode = nei; break; }
        }
        if (nextNode == -1) break;
        visited.insert(nextNode);
        cycle.push_back(nextNode);
    }
    if (static_cast<int>(cycle.size()) != n) return result;

    bool closed = false;
    for (int nei : g.nodes[cycle.back()].neighbors) {
        if (nei == cycle[0]) { closed = true; break; }
    }
    if (!closed) return result;

    std::set<int> heteroRanks;
    for (int a : cycle) {
        int r = monoHeteroRank(g.nodes[a].atomicNumber);
        if (r < 999) heteroRanks.insert(r);
    }

    struct WalkScore {
        IntGrid locsPerHetero;
        bool operator<(const WalkScore &other) const { return locsPerHetero < other.locsPerHetero; }
        bool operator==(const WalkScore &other) const { return locsPerHetero == other.locsPerHetero; }
    };

    std::vector<std::pair<IntVec, WalkScore>> allWalks;
    WalkScore bestScore;
    bool hasBest = false;
    for (int dir : {1, -1}) {
        for (int s = 0; s < n; ++s) {
            IntVec walk(n);
            for (int i = 0; i < n; ++i) {
                int idx = (s + dir * i) % n;
                if (idx < 0) idx += n;
                walk[i] = cycle[idx];
            }
            WalkScore score;
            for (int hr : heteroRanks) {
                IntVec locs;
                for (int i = 0; i < n; ++i) {
                    if (monoHeteroRank(g.nodes[walk[i]].atomicNumber) == hr) locs.push_back(i + 1);
                }
                std::sort(locs.begin(), locs.end());
                score.locsPerHetero.push_back(locs);
            }
            if (!hasBest || score < bestScore) { bestScore = score; hasBest = true; }
            allWalks.push_back({walk, score});
        }
    }

    for (const auto &pair : allWalks) {
        if (!(pair.second == bestScore)) continue;
        ComponentNumbering num;
        const auto &w = pair.first;
        for (int i = 0; i < n; ++i) num.atomLocants[w[i]] = QString::number(i + 1);
        for (int i = 0; i < n; ++i) {
            int u = w[i];
            int v = w[(i + 1) % n];
            QString letter = fcSideLetter(i);
            num.bondLetters[{u, v}] = letter;
            num.bondLetters[{v, u}] = letter;
            num.forwardEdge[{std::min(u, v), std::max(u, v)}] = {u, v};
        }
        result.push_back(num);
    }
    return result;
}

CompNumList fcGeneratePolycycleNumberings(const FusionComponent &comp, const Graph &g, int mol) {
    CompNumList result;
    if (mol < 0) return result;

    const auto &registry = fullRegistry();
    const RetainedRingSystem *matchedSys = nullptr;
    for (const auto &sys : registry) {
        if (sys.name == comp.name) { matchedSys = &sys; break; }
    }
    if (!matchedSys) return result;

    int refMol = indigoLoadMoleculeFromString(matchedSys->referenceSmiles.toUtf8().constData());
    if (refMol < 0) return result;
    indigoAromatize(refMol);

    std::map<int, int> indigoToNode;
    for (size_t u = 0; u < g.nodes.size(); ++u) {
        int ind = (g.nodes[u].indigoIdx >= 0) ? g.nodes[u].indigoIdx : static_cast<int>(u);
        indigoToNode[ind] = static_cast<int>(u);
    }
    std::set<int> indigoCompAtoms;
    for (int u : comp.atomIndices) {
        int ind = (u >= 0 && u < static_cast<int>(g.nodes.size()) && g.nodes[u].indigoIdx >= 0)
                      ? g.nodes[u].indigoIdx : u;
        indigoCompAtoms.insert(ind);
    }

    std::map<int, int> baseMap;
    bool matched = matchesRetainedSystem(mol, indigoCompAtoms, *matchedSys, baseMap);
    if (!matched) {
        SkeletonMatchResult skel;
        if (skeletonMatchRetainedSystem(mol, indigoCompAtoms, *matchedSys, skel)) {
            baseMap = skel.atomMap;
            matched = true;
        }
    }
    if (!matched) { indigoFree(refMol); return result; }

    auto baseAutos = computeAutomorphisms(refMol);
    for (const auto &perm : baseAutos) {
        ComponentNumbering num;
        for (size_t i = 0; i < matchedSys->peripheralLocants.size(); ++i) {
            if (i >= perm.size()) continue;
            int refAtom = perm[i];
            auto bmIt = baseMap.find(refAtom);
            if (bmIt == baseMap.end()) continue;
            int targetIndigo = bmIt->second;
            auto nodeIt = indigoToNode.find(targetIndigo);
            int targetAtom = (nodeIt != indigoToNode.end()) ? nodeIt->second : targetIndigo;
            num.atomLocants[targetAtom] = matchedSys->peripheralLocants[i];
        }
        for (const auto &kv : matchedSys->peripheralBondLetters) {
            QString letter(kv.first);
            const QString &locA = kv.second.first;
            const QString &locB = kv.second.second;
            int targetA = -1, targetB = -1;
            for (const auto &pair : num.atomLocants) {
                if (pair.second == locA) targetA = pair.first;
                else if (pair.second == locB) targetB = pair.first;
            }
            if (targetA >= 0 && targetB >= 0) {
                num.bondLetters[{targetA, targetB}] = letter;
                num.bondLetters[{targetB, targetA}] = letter;
                num.forwardEdge[{std::min(targetA, targetB), std::max(targetA, targetB)}] = {targetA, targetB};
            }
        }
        result.push_back(num);
    }
    indigoFree(refMol);
    return result;
}

void fcBuildAllCompNumberings(const ComponentTree &tree, const Graph &g, int mol, CompNumGrid &outNums) {
    outNums.assign(tree.components.size(), {});
    for (size_t i = 0; i < tree.components.size(); ++i) {
        outNums[i] = (tree.components[i].ringCount == 1)
                         ? fcGenerateMonocycleNumberings(tree.components[i], g)
                         : fcGeneratePolycycleNumberings(tree.components[i], g, mol);
        if (outNums[i].empty()) {
            ComponentNumbering dummy;
            int idx = 1;
            for (int a : tree.components[i].atomIndices) dummy.atomLocants[a] = QString::number(idx++);
            outNums[i].push_back(dummy);
        }
    }
}

std::vector<size_t> fcBuildJunctionOrder(const ComponentTree &tree) {
    std::vector<size_t> junctionOrder;
    junctionOrder.reserve(tree.junctions.size());
    for (size_t ji = 0; ji < tree.junctions.size(); ++ji) junctionOrder.push_back(ji);
    std::sort(junctionOrder.begin(), junctionOrder.end(), [&](size_t a, size_t b) {
        int maxOrderA = std::max(tree.components[tree.junctions[a].comp1].order, tree.components[tree.junctions[a].comp2].order);
        int maxOrderB = std::max(tree.components[tree.junctions[b].comp1].order, tree.components[tree.junctions[b].comp2].order);
        if (maxOrderA != maxOrderB) return maxOrderA > maxOrderB;
        return a < b;
    });
    return junctionOrder;
}

bool fcComputeCombinationCount(const CompNumGrid &allNums, IntVec &numOptions, uint64_t &totalCombinations) {
    constexpr uint64_t kMaxFusionCombinations = 250000;
    numOptions.resize(allNums.size());
    totalCombinations = 1;
    for (size_t i = 0; i < allNums.size(); ++i) {
        numOptions[i] = static_cast<int>(allNums[i].size());
        if (numOptions[i] <= 0 || totalCombinations > kMaxFusionCombinations / static_cast<uint64_t>(numOptions[i])) {
            return false;
        }
        totalCombinations *= static_cast<uint64_t>(numOptions[i]);
    }
    return true;
}

IntVec fcDecodeConfig(uint64_t comb, const IntVec &numOptions) {
    IntVec currentConfig(numOptions.size());
    uint64_t rem = comb;
    for (int i = static_cast<int>(numOptions.size()) - 1; i >= 0; --i) {
        currentConfig[i] = static_cast<int>(rem % static_cast<uint64_t>(numOptions[i]));
        rem /= static_cast<uint64_t>(numOptions[i]);
    }
    return currentConfig;
}

bool fcIsCoParent(const ComponentTree &tree, int idx) {
    const QString &parentName = tree.components[tree.parentIndex].name;
    return idx == tree.parentIndex ||
           (tree.components[idx].name == parentName && tree.components[idx].order >= 2);
}

bool fcIsTreeParent(const ComponentTree &tree, int idx) {
    const QString &parentName = tree.components[tree.parentIndex].name;
    return tree.components[idx].name == parentName || tree.components[idx].order == 0;
}

EdgePair fcSelectHostAndAtt(const ComponentTree &tree, int c1, int c2, bool useTreeParent) {
    bool c1IsParent = useTreeParent ? fcIsTreeParent(tree, c1) : fcIsCoParent(tree, c1);
    bool c2IsParent = useTreeParent ? fcIsTreeParent(tree, c2) : fcIsCoParent(tree, c2);
    if (c1IsParent != c2IsParent) {
        return c1IsParent ? EdgePair{c1, c2} : EdgePair{c2, c1};
    }
    if (tree.components[c2].order > tree.components[c1].order) return {c1, c2};
    if (tree.components[c1].order > tree.components[c2].order) return {c2, c1};
    return (c1 == tree.parentIndex) ? EdgePair{c1, c2} : EdgePair{c2, c1};
}

EdgePair fcFindJunctionEndpoints(const FusionJunction &j) {
    if (j.sharedBonds.empty() || j.sharedAtoms.size() != j.sharedBonds.size() + 1) {
        return {-1, -1};
    }
    if (j.sharedBonds.size() == 1) {
        return {j.sharedBonds[0].first, j.sharedBonds[0].second};
    }
    std::map<int, IntVec> sAdj;
    for (const auto &b : j.sharedBonds) {
        sAdj[b.first].push_back(b.second);
        sAdj[b.second].push_back(b.first);
    }
    IntVec endpoints;
    for (const auto &kv : sAdj) {
        if (kv.second.size() > 2) return {-1, -1};
        if (kv.second.size() == 1) endpoints.push_back(kv.first);
    }
    if (endpoints.size() != 2) return {-1, -1};
    std::set<int> vis;
    int curr = endpoints[0], prev = -1;
    while (curr != -1 && vis.insert(curr).second) {
        int nxt = -1;
        for (int nei : sAdj[curr]) {
            if (nei != prev) { nxt = nei; break; }
        }
        prev = curr;
        curr = nxt;
    }
    if (vis.size() != j.sharedBonds.size() + 1) return {-1, -1};
    return {endpoints[0], endpoints[1]};
}

IntVec fcBuildOrientedPeriPath(
    const FusionJunction &fj,
    const ComponentNumbering &hostN,
    const ComponentNumbering &attN)
{
    if (fj.sharedBonds.empty() || fj.sharedAtoms.size() != fj.sharedBonds.size() + 1) return {};
    std::map<int, IntVec> sAdj;
    for (const auto &b : fj.sharedBonds) {
        sAdj[b.first].push_back(b.second);
        sAdj[b.second].push_back(b.first);
    }
    int startNode = -1;
    for (const auto &kv : sAdj) {
        if (kv.second.size() > 2) return {};
        if (kv.second.size() == 1 && startNode == -1) startNode = kv.first;
    }
    if (startNode == -1) return {};
    IntVec path;
    std::set<int> vis;
    int currNode = startNode, prevNode = -1;
    while (currNode != -1 && vis.insert(currNode).second) {
        path.push_back(currNode);
        int nextNode = -1;
        for (int nei : sAdj[currNode]) {
            if (nei != prevNode) { nextNode = nei; break; }
        }
        prevNode = currNode;
        currNode = nextNode;
    }
    if (path.size() != fj.sharedBonds.size() + 1) return {};
    if (path.size() >= 2) {
        int fwdCount = 0, bwdCount = 0;
        for (size_t pi = 0; pi + 1 < path.size(); ++pi) {
            EdgePair bKey{std::min(path[pi], path[pi + 1]), std::max(path[pi], path[pi + 1])};
            auto fIt = hostN.forwardEdge.find(bKey);
            if (fIt == hostN.forwardEdge.end()) continue;
            if (fIt->second.first == path[pi] && fIt->second.second == path[pi + 1]) fwdCount++;
            else if (fIt->second.first == path[pi + 1] && fIt->second.second == path[pi]) bwdCount++;
        }
        if (fwdCount + bwdCount > 0) {
            if (bwdCount > fwdCount) std::reverse(path.begin(), path.end());
        } else {
            QString firstLoc = attN.atomLocants.count(path.front()) ? attN.atomLocants.at(path.front()) : QString();
            QString lastLoc = attN.atomLocants.count(path.back()) ? attN.atomLocants.at(path.back()) : QString();
            if (fcLocantLess(lastLoc, firstLoc)) std::reverse(path.begin(), path.end());
        }
    }
    return path;
}

bool fcIsFusionCarbonLocant(const QString &loc, int atomicNumber) {
    if (atomicNumber != 6) return false;
    for (QChar ch : loc) {
        if (ch >= QLatin1Char('a') && ch <= QLatin1Char('z')) return true;
    }
    return false;
}

bool fcHasHigherOrderChildren(const ComponentTree &tree, int att) {
    for (const auto &otherJ : tree.junctions) {
        int o1 = otherJ.comp1, o2 = otherJ.comp2;
        if (o1 == att && tree.components[o2].order > tree.components[att].order) return true;
        if (o2 == att && tree.components[o1].order > tree.components[att].order) return true;
    }
    return false;
}

} // namespace fusion_construction_internal
