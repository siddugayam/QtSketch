#include "BondStereoPerception.h"
#include "indigo.h"
#include <QByteArray>
#include <QJsonDocument>
#include <QJsonObject>
#include <QJsonArray>
#include <QString>
#include <algorithm>
#include <functional>
#include <vector>

long cipRankingCost(int mol, long cap) {
    if (indigoCountAtoms(mol) <= 0) return 0;
    struct Edge { int to; int order; };
    std::map<int, int> slotOf; // Indigo indices can have gaps
    std::vector<std::vector<int>> key;
    int iter = indigoIterateAtoms(mol);
    for (int a = iter >= 0 ? indigoNext(iter) : 0; a > 0; a = indigoNext(iter)) {
        int h = 0;
        indigoCountHydrogens(a, &h);
        slotOf[indigoIndex(a)] = static_cast<int>(key.size());
        key.push_back({indigoAtomicNumber(a), indigoIsotope(a), h});
        indigoFree(a);
    }
    if (iter >= 0) indigoFree(iter);
    const int n = static_cast<int>(key.size());

    std::vector<std::vector<Edge>> graph(n);
    std::vector<std::pair<int, int>> centers; // atom, neighbour left out of the ranking (or -1)
    std::vector<std::pair<int, int>> stereoDoubles;
    iter = indigoIterateBonds(mol);
    for (int b = iter >= 0 ? indigoNext(iter) : 0; b > 0; b = indigoNext(iter)) {
        const int s = indigoSource(b), d = indigoDestination(b);
        const auto si = slotOf.find(indigoIndex(s)), di = slotOf.find(indigoIndex(d));
        const int order = indigoBondOrder(b);
        if (si != slotOf.end() && di != slotOf.end()) {
            graph[si->second].push_back({di->second, order});
            graph[di->second].push_back({si->second, order});
            const int stereo = indigoBondStereo(b);
            if (stereo == INDIGO_CIS || stereo == INDIGO_TRANS) stereoDoubles.push_back({si->second, di->second});
        }
        indigoFree(s);
        indigoFree(d);
        indigoFree(b);
    }
    if (iter >= 0) indigoFree(iter);
    // Indigo does not rank double bonds inside rings: still connected without the bond means ring.
    for (const auto& [from, to] : stereoDoubles) {
        std::vector<char> seen(n, 0);
        std::vector<int> queue{from};
        seen[from] = 1;
        for (size_t i = 0; i < queue.size() && !seen[to]; ++i)
            for (const Edge& e : graph[queue[i]])
                if (!seen[e.to] && !(queue[i] == from && e.to == to)) { seen[e.to] = 1; queue.push_back(e.to); }
        if (seen[to]) continue;
        centers.push_back({from, to});
        centers.push_back({to, from});
    }
    iter = indigoIterateStereocenters(mol);
    for (int a = iter >= 0 ? indigoNext(iter) : 0; a > 0; a = indigoNext(iter)) {
        const auto it = slotOf.find(indigoIndex(a));
        if (it != slotOf.end()) centers.push_back({it->second, -1});
        indigoFree(a);
    }
    if (iter >= 0) indigoFree(iter);
    if (centers.empty()) return 0;

    // Walk the same tree of comparisons the ranking walks, counting steps. Comparing two branches
    // sorts the substituents of both (each sort comparing sub-branches again) and then compares
    // them pairwise, so the cost grows exponentially with the depth to which branches look alike.
    enum { Hydrogen = -1, Duplicate = -2 };
    struct Node { int number; int atom; }; // atom: index, Hydrogen or Duplicate
    long steps = 0;
    std::vector<char> onPath(n, 0);
    auto substituents = [&](const Node& node, int from) {
        std::vector<Node> out;
        if (node.atom < 0) return out;
        for (const Edge& e : graph[node.atom]) {
            for (int extra = 1; extra < e.order && e.order < 4; ++extra) out.push_back({key[e.to][0], Duplicate});
            if (e.to == from) continue;
            out.push_back({key[e.to][0], onPath[e.to] ? static_cast<int>(Duplicate) : e.to});
        }
        for (int h = 0; h < key[node.atom][2]; ++h) out.push_back({1, Hydrogen});
        return out;
    };
    std::function<int(const Node&, const Node&, int, int)> compare =
        [&](const Node& x, const Node& y, int fromX, int fromY) -> int {
        if (++steps >= cap) return 0;
        if (x.number != y.number) return x.number < y.number ? -1 : 1;
        if (x.atom < 0 && y.atom < 0) return 0;
        auto sortedSubstituents = [&](const Node& node, int from) {
            if (node.atom >= 0) onPath[node.atom] = 1;
            std::vector<Node> out = substituents(node, from);
            // Insertion sort: unlike std::sort it stays safe when the budget ends mid-way.
            for (size_t i = 1; i < out.size(); ++i)
                for (size_t j = i; j > 0 && compare(out[j - 1], out[j], node.atom, node.atom) < 0; --j)
                    std::swap(out[j - 1], out[j]);
            if (node.atom >= 0) onPath[node.atom] = 0;
            return out;
        };
        const std::vector<Node> sx = sortedSubstituents(x, fromX), sy = sortedSubstituents(y, fromY);
        for (size_t i = 0; i < std::min(sx.size(), sy.size()); ++i)
            if (sx[i].number != sy[i].number) return sx[i].number < sy[i].number ? -1 : 1;
        if (sx.size() != sy.size()) return sx.size() < sy.size() ? -1 : 1;
        int result = 0;
        const bool hadX = x.atom >= 0 && onPath[x.atom], hadY = y.atom >= 0 && onPath[y.atom];
        if (x.atom >= 0) onPath[x.atom] = 1;
        if (y.atom >= 0) onPath[y.atom] = 1;
        for (size_t i = 0; i < sx.size() && result == 0 && steps < cap; ++i)
            result = compare(sx[i], sy[i], x.atom, y.atom);
        if (x.atom >= 0) onPath[x.atom] = hadX;
        if (y.atom >= 0) onPath[y.atom] = hadY;
        return result;
    };
    for (const auto& [center, leftOut] : centers) {
        onPath[center] = 1;
        std::vector<int> ligands;
        for (const Edge& e : graph[center]) if (e.to != leftOut) ligands.push_back(e.to);
        for (size_t i = 0; i < ligands.size(); ++i)
            for (size_t j = i + 1; j < ligands.size() && steps < cap; ++j)
                compare({key[ligands[i]][0], ligands[i]}, {key[ligands[j]][0], ligands[j]}, center, center);
        onPath[center] = 0;
        if (steps >= cap) return cap;
    }
    return steps;
}

int addCipDescriptorsBounded(int mol) {
    // Measured on 1,500 random fusions of the library templates: at this limit 35 of the 37 that
    // ran for more than 5 s are refused, against 3 that would have finished within 0.2 s.
    constexpr long kMaxRankingSteps = 300000;
    if (cipRankingCost(mol, kMaxRankingSteps) >= kMaxRankingSteps) return -1;
    return indigoAddCIPStereoDescriptors(mol);
}

// Compute E/Z CIP bond descriptors component-by-component so cross-component
// S-groups (which cause indigoJson(mol) to merge disconnected components into
// a single KET "molecule" node) never drop or shift bond atom indices.
std::map<std::pair<int,int>, QChar> computeIndigoBondCIP(int mol) {
    std::map<std::pair<int,int>, QChar> result;
    if (mol < 0) return result;
    const int nComp = indigoCountComponents(mol);
    if (nComp <= 0) return result;

    int prevOpt = 0;
    if (indigoGetOptionBool("json-saving-add-stereo-desc", &prevOpt) < 0) prevOpt = 0;

    for (int ci = 0; ci < nComp; ++ci) {
        int comp = indigoComponent(mol, ci);
        if (comp < 0) continue;
        QList<int> compAtoms;
        int iter = indigoIterateAtoms(comp);
        if (iter >= 0) {
            for (int a = indigoNext(iter); a > 0; a = indigoNext(iter)) {
                compAtoms.append(indigoIndex(a));
                indigoFree(a);
            }
            indigoFree(iter);
        }
        if (compAtoms.size() < 2) {
            indigoFree(comp);
            continue;
        }
        int sub = indigoClone(comp);
        indigoFree(comp);
        if (sub < 0) continue;

        // Indigo's CIP ranking needs Kekule bonds (aromatic bonds get no duplicate atoms).
        indigoDearomatize(sub);
        if (addCipDescriptorsBounded(sub) < 0) { indigoFree(sub); continue; }
        indigoSetOptionBool("json-saving-add-stereo-desc", 1);
        const char* ketStr = indigoJson(sub);
        const QByteArray ketBytes = ketStr ? QByteArray(ketStr) : QByteArray();
        indigoSetOptionBool("json-saving-add-stereo-desc", prevOpt);
        indigoFree(sub);
        if (ketBytes.isEmpty()) continue;

        const QJsonObject ketRoot = QJsonDocument::fromJson(ketBytes).object();
        const QJsonArray nodes = ketRoot.value("root").toObject().value("nodes").toArray();
        for (const QJsonValue &nodeVal : nodes) {
            const QString ref = nodeVal.toObject().value("$ref").toString();
            const QJsonObject molObj = ketRoot.value(ref).toObject();
            if (molObj.value("type").toString() != QLatin1String("molecule")) continue;
            if (molObj.value("atoms").toArray().size() != compAtoms.size()) continue;
            const QJsonArray bonds = molObj.value("bonds").toArray();
            for (const QJsonValue &bondVal : bonds) {
                const QJsonObject bondObj = bondVal.toObject();
                const QString label = bondObj.value("cip").toString();
                if (label != QLatin1String("E") && label != QLatin1String("Z")) continue;
                const QJsonArray bondAtoms = bondObj.value("atoms").toArray();
                if (bondAtoms.size() != 2) continue;
                const int l1 = bondAtoms.at(0).toInt(-1);
                const int l2 = bondAtoms.at(1).toInt(-1);
                if (l1 < 0 || l2 < 0 || l1 >= compAtoms.size() || l2 >= compAtoms.size()) continue;
                const int a1 = compAtoms.at(l1);
                const int a2 = compAtoms.at(l2);
                result[{std::min(a1, a2), std::max(a1, a2)}] = (label == QLatin1String("Z")) ? QChar('Z') : QChar('E');
            }
            break;
        }
    }
    return result;
}
