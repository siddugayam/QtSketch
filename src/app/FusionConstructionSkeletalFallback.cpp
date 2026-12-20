#include "FusionConstructionInternal.h"
#include "FusedSystemTopology.h"

#include <algorithm>

namespace fusion_construction_internal {

static QString replacementPrefix(int z, int count) {
    QString stem;
    switch (z) {
        case 7: stem = "aza"; break;
        case 8: stem = "oxa"; break;
        case 16: stem = "thia"; break;
        case 34: stem = "selena"; break;
        case 52: stem = "tellura"; break;
        case 15: stem = "phospha"; break;
        case 14: stem = "sila"; break;
        case 33: stem = "arsa"; break;
        case 5: stem = "bora"; break;
        default: stem = "hetero"; break;
    }
    if (count == 1) return stem;
    return fcSimpleMultPrefix(count) + stem;
}

static int skeletalHeteroSeniority(int z) {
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
        default: return 100;
    }
}

static int skeletalLocantRank(const QString &loc) {
    int num = 0;
    int idx = 0;
    while (idx < loc.size() && loc[idx].isDigit()) {
        num = num * 10 + (loc[idx].toLatin1() - '0');
        idx++;
    }
    int letter = 0;
    if (idx < loc.size()) letter = loc[idx].toLatin1() - 'a' + 1;
    return num * 100 + letter;
}

QString fcNameBySkeletalReplacementFallback(
    const ComponentTree &tree,
    const Graph &g,
    const RingSetList &rings,
    int mol)
{
    (void)tree;
    (void)mol;
    if (rings.empty()) return QString();

    std::set<int> allRingAtoms;
    for (const auto &r : rings) {
        for (int a : r) allRingAtoms.insert(a);
    }
    IntVec heteroNodes;
    for (int a : allRingAtoms) {
        if (g.nodes[a].atomicNumber != 6) heteroNodes.push_back(a);
    }
    if (heteroNodes.empty()) return QString();

    FusedSystemTopology topo(rings, g);
    auto perim = topo.perimeterCycle();
    auto interior = topo.interiorAtoms();
    size_t perimLen = perim.size();
    size_t interiorCount = interior.size();
    size_t totalAtoms = perimLen + interiorCount;
    size_t numRings = rings.size();

    auto isBh = [&](int atom) {
        int deg = 0;
        for (int nei : g.nodes[atom].neighbors) {
            if (topo.peripheralAtoms().count(nei) || interior.count(nei)) deg++;
        }
        return deg > 2;
    };

    QString parentName;
    enum class ParentType { None, CyclopentaPentalene, Phenalene, Pyrene };
    ParentType pType = ParentType::None;

    if (numRings == 3 && perimLen == 9 && interiorCount == 1 && totalAtoms == 10) {
        bool all5 = true;
        for (const auto &r : rings) {
            if (r.size() != 5) all5 = false;
        }
        if (all5) { parentName = "cyclopenta[cd]pentalene"; pType = ParentType::CyclopentaPentalene; }
    } else if (numRings == 3 && perimLen == 12 && interiorCount == 1 && totalAtoms == 13) {
        bool all6 = true;
        for (const auto &r : rings) {
            if (r.size() != 6) all6 = false;
        }
        if (all6) { parentName = "phenalene"; pType = ParentType::Phenalene; }
    } else if (numRings == 4 && perimLen == 14 && interiorCount == 2 && totalAtoms == 16) {
        bool all6 = true;
        for (const auto &r : rings) {
            if (r.size() != 6) all6 = false;
        }
        if (all6) { parentName = "pyrene"; pType = ParentType::Pyrene; }
    }

    if (pType == ParentType::None || parentName.isEmpty()) return QString();

    int n = static_cast<int>(perim.size());
    std::vector<AtomLocMap> validNumberings;

    for (int dir : {1, -1}) {
        for (int i = 0; i < n; ++i) {
            IntVec cand;
            cand.reserve(static_cast<size_t>(n));
            for (int k = 0; k < n; ++k) {
                int idx = (i + dir * k + n * 10) % n;
                cand.push_back(perim[idx]);
            }

            bool matchesPattern = false;
            AtomLocMap numMap;
            if (pType == ParentType::CyclopentaPentalene) {
                if (!isBh(cand[0]) && !isBh(cand[1]) && isBh(cand[2]) &&
                    !isBh(cand[3]) && !isBh(cand[4]) && isBh(cand[5]) &&
                    !isBh(cand[6]) && !isBh(cand[7]) && isBh(cand[8])) {
                    matchesPattern = true;
                    numMap[cand[0]] = "1";
                    numMap[cand[1]] = "2";
                    numMap[cand[2]] = "2a";
                    numMap[cand[3]] = "3";
                    numMap[cand[4]] = "4";
                    numMap[cand[5]] = "4a";
                    numMap[cand[6]] = "5";
                    numMap[cand[7]] = "6";
                    numMap[cand[8]] = "6a";
                    if (!interior.empty()) numMap[*interior.begin()] = "6b";
                }
            } else if (pType == ParentType::Phenalene) {
                if (!isBh(cand[0]) && !isBh(cand[1]) && !isBh(cand[2]) && isBh(cand[3]) &&
                    !isBh(cand[4]) && !isBh(cand[5]) && !isBh(cand[6]) && isBh(cand[7]) &&
                    !isBh(cand[8]) && !isBh(cand[9]) && !isBh(cand[10]) && isBh(cand[11])) {
                    matchesPattern = true;
                    numMap[cand[0]] = "1";
                    numMap[cand[1]] = "2";
                    numMap[cand[2]] = "3";
                    numMap[cand[3]] = "3a";
                    numMap[cand[4]] = "4";
                    numMap[cand[5]] = "5";
                    numMap[cand[6]] = "6";
                    numMap[cand[7]] = "6a";
                    numMap[cand[8]] = "7";
                    numMap[cand[9]] = "8";
                    numMap[cand[10]] = "9";
                    numMap[cand[11]] = "9a";
                    if (!interior.empty()) numMap[*interior.begin()] = "9b";
                }
            }
            if (matchesPattern) validNumberings.push_back(numMap);
        }
    }

    if (validNumberings.empty()) return QString();

    AtomLocMap bestNumbering;
    IntVec bestRanks;
    EdgePairList bestSeniorityAtLocs;

    for (const auto &numMap : validNumberings) {
        IntVec ranks;
        EdgePairList seniorityAtLocs;
        for (int hNode : heteroNodes) {
            auto it = numMap.find(hNode);
            if (it == numMap.end()) continue;
            int lr = skeletalLocantRank(it->second);
            ranks.push_back(lr);
            seniorityAtLocs.push_back({lr, skeletalHeteroSeniority(g.nodes[hNode].atomicNumber)});
        }
        std::sort(ranks.begin(), ranks.end());
        std::sort(seniorityAtLocs.begin(), seniorityAtLocs.end());
        if (bestRanks.empty() || ranks < bestRanks ||
            (ranks == bestRanks && seniorityAtLocs < bestSeniorityAtLocs)) {
            bestRanks = ranks;
            bestSeniorityAtLocs = seniorityAtLocs;
            bestNumbering = numMap;
        }
    }

    if (bestNumbering.empty()) return QString();

    std::map<int, std::vector<QString>> locantsByZ;
    for (int hNode : heteroNodes) {
        auto it = bestNumbering.find(hNode);
        if (it != bestNumbering.end()) {
            const int z = g.nodes[hNode].atomicNumber;
            locantsByZ[z].push_back(it->second);
        }
    }

    IntVec zOrder;
    for (const auto &pair : locantsByZ) zOrder.push_back(pair.first);
    std::sort(zOrder.begin(), zOrder.end(), [](int a, int b) {
        return skeletalHeteroSeniority(a) < skeletalHeteroSeniority(b);
    });

    QString prefixString;
    for (int z : zOrder) {
        auto &locs = locantsByZ[z];
        std::sort(locs.begin(), locs.end(), [](const QString &a, const QString &b) {
            return skeletalLocantRank(a) < skeletalLocantRank(b);
        });
        QStringList formattedLocs;
        bool has9b = (std::find(locs.begin(), locs.end(), QString("9b")) != locs.end());
        if (pType == ParentType::Phenalene && locs.size() == 4 && has9b) {
            for (const auto &l : locs) {
                if (l != "9b") formattedLocs.append(l);
            }
        } else {
            for (const auto &l : locs) formattedLocs.append(l);
        }
        prefixString += formattedLocs.join(",") + "-" + replacementPrefix(z, static_cast<int>(locs.size()));
    }

    return prefixString + parentName;
}

} // namespace fusion_construction_internal
