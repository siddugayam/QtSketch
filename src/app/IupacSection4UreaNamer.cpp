#include "IupacSection4Namer.h"
#include "NameAssembly.h"
#include <QStringList>
#include <algorithm>
#include <set>
#include <utility>
#include <vector>

namespace {

bool hasUreaCompetingSeniorGroup(const Graph &g,
                                 int ureaCarbon,
                                 int n1,
                                 int n2,
                                 const std::set<int> &ureaSSSRNodes) {
    for (size_t i = 0; i < g.nodes.size(); ++i) {
        const int ni = static_cast<int>(i);
        if (ni == ureaCarbon) continue;
        const int z = g.nodes[i].atomicNumber;
        if (z == 16) {
            bool isDblO = false, attachedToUreaN = false, isFreeNH2 = false;
            for (size_t j = 0; j < g.nodes[i].neighbors.size(); ++j) {
                const int nn = g.nodes[i].neighbors[j];
                if (g.nodes[nn].atomicNumber == 8 && g.nodes[i].bondOrders[j] == 2) isDblO = true;
                if (nn == n1 || nn == n2) attachedToUreaN = true;
                if (g.nodes[nn].atomicNumber == 7 && nn != n1 && nn != n2) isFreeNH2 = true;
            }
            if (isDblO && (!attachedToUreaN || isFreeNH2)) return true;
        } else if (z == 15) {
            return true;
        } else if (z == 6) {
            for (size_t j = 0; j < g.nodes[i].neighbors.size(); ++j) {
                const int nz = g.nodes[g.nodes[i].neighbors[j]].atomicNumber;
                const int bo = g.nodes[i].bondOrders[j];
                if ((nz == 8 || nz == 16) && bo == 2) return true;
                if (nz == 7 && bo == 3) return true;
            }
        }
    }
    for (int rn : ureaSSSRNodes) {
        for (int nei : g.nodes[rn].neighbors) {
            if (ureaSSSRNodes.count(nei)) continue;
            if (g.nodes[nei].atomicNumber == 8 && g.nodes[nei].neighbors.size() == 1) return true;
        }
    }
    return false;
}

QString assembleSubstitutedUreaName(const std::vector<QString> &subs1,
                                    const std::vector<QString> &subs2) {
    std::vector<QString> names = subs1;
    names.insert(names.end(), subs2.begin(), subs2.end());
    std::sort(names.begin(), names.end(), [](const QString &a, const QString &b) {
        const QString ka = alphabetizationKey(a).toLower();
        const QString kb = alphabetizationKey(b).toLower();
        return ka != kb ? ka < kb : a < b;
    });
    names.erase(std::unique(names.begin(), names.end()), names.end());

    auto layout = [&](const std::vector<QString> &unprimed, const std::vector<QString> &primed) {
        std::vector<std::pair<int, int>> v;
        v.reserve(names.size());
        for (const QString &n : names) {
            v.push_back({static_cast<int>(std::count(unprimed.begin(), unprimed.end(), n)),
                         static_cast<int>(std::count(primed.begin(), primed.end(), n))});
        }
        return v;
    };

    const bool firstUnprimed = (subs1.size() != subs2.size())
        ? (subs1.size() > subs2.size())
        : (layout(subs1, subs2) >= layout(subs2, subs1));
    const auto &unp = firstUnprimed ? subs1 : subs2;
    const auto &prm = firstUnprimed ? subs2 : subs1;
    const auto lay = layout(unp, prm);

    QStringList parts;
    for (size_t k = 0; k < names.size(); ++k) {
        QStringList locs;
        for (int c = 0; c < lay[k].first; ++c) locs << QStringLiteral("N");
        for (int c = 0; c < lay[k].second; ++c) locs << QStringLiteral("N'");
        const int cnt = lay[k].first + lay[k].second;
        parts.append(locs.join(QLatin1Char(',')) + QLatin1Char('-') +
                     iupacFormatMultipliedComplexOrSimpleSub(cnt, names[k]));
    }
    return parts.join(QLatin1Char('-')) + QStringLiteral("urea");
}

} // namespace

bool tryNameSection4Urea(const Section4Env &env, IupacResult &outRes) {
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
    if (countN < 2 || countO < 1) return false;

    const std::vector<std::set<int>> ureaSSSRRings = iupacCollectGraphSSSRRings(env.mol, env.indigoToGraphIdx);
    std::set<int> ureaSSSRNodes;
    for (const auto &r : ureaSSSRRings) ureaSSSRNodes.insert(r.begin(), r.end());

    int ureaCarbon = -1, n1 = -1, n2 = -1, candCount = 0;
    for (size_t i = 0; i < g.nodes.size(); ++i) {
        if (g.nodes[i].atomicNumber != 6 || ureaSSSRNodes.count(static_cast<int>(i))) continue;
        int dblO = -1;
        std::vector<int> sglN;
        bool otherJunk = false;
        for (size_t j = 0; j < g.nodes[i].neighbors.size(); ++j) {
            const int nei = g.nodes[i].neighbors[j];
            const int order = g.nodes[i].bondOrders[j];
            const int nz = g.nodes[nei].atomicNumber;
            if (nz == 8 && order == 2) dblO = nei;
            else if (nz == 7 && order == 1 && !ureaSSSRNodes.count(nei)) sglN.push_back(nei);
            else otherJunk = true;
        }
        if (!otherJunk && dblO != -1 && sglN.size() == 2) {
            candCount++;
            if (ureaCarbon == -1) {
                ureaCarbon = static_cast<int>(i);
                n1 = sglN[0];
                n2 = sglN[1];
            }
        }
    }
    if (candCount != 1 || ureaCarbon == -1) return false;
    if (hasUreaCompetingSeniorGroup(g, ureaCarbon, n1, n2, ureaSSSRNodes)) return false;

    env.ensureStereo();
    const std::map<std::pair<int, int>, QChar> &ureaBondCIP = env.getBondCIP();
    std::set<int> ureaHandledStereo;
    std::set<std::pair<int, int>> ureaHandledBonds;
    bool ureaSubErr = false;
    const std::set<int> ureaForbidden{ureaCarbon, n1, n2};
    Section4StereoState stereoState{env.stereoByGraphId, ureaBondCIP, &ureaHandledStereo, &ureaHandledBonds};
    Section4SubtreeContext subCtx{
        g, env.mol, ureaSSSRRings, env.ensureStereo, stereoState, ureaForbidden, &ureaSubErr
    };

    bool hasOHOnUreaN = false;
    bool hasNitrosoOnUreaN = false;
    for (int un : {n1, n2}) {
        for (int nei : g.nodes[un].neighbors) {
            if (nei != ureaCarbon && g.nodes[nei].atomicNumber == 8 && g.nodes[nei].neighbors.size() == 1) {
                hasOHOnUreaN = true;
            }
            if (nei != ureaCarbon && iupacIsNitrosoNitrogen(nei, un, g)) {
                hasNitrosoOnUreaN = true;
            }
        }
    }

    const int maxPerN = (!ureaSSSRNodes.empty() || hasOHOnUreaN || hasNitrosoOnUreaN) ? 2 : 1;
    auto collectNSubs = [&](int nNode, std::vector<QString> &outSubs) -> bool {
        int extraCount = 0;
        for (size_t j = 0; j < g.nodes[nNode].neighbors.size(); ++j) {
            const int nei = g.nodes[nNode].neighbors[j];
            if (nei == ureaCarbon || g.nodes[nei].atomicNumber == 1) continue;
            if (g.nodes[nNode].bondOrders[j] != 1) return false;
            extraCount++;
            const QString sn = (g.nodes[nei].atomicNumber == 8 && g.nodes[nei].neighbors.size() == 1)
                ? QStringLiteral("hydroxy")
                : iupacNameSection4Subtree(nei, nNode, subCtx);
            if (sn.isEmpty()) return false;
            outSubs.push_back(sn);
        }
        return extraCount <= maxPerN;
    };

    std::vector<QString> subs1, subs2;
    if (!collectNSubs(n1, subs1) || !collectNSubs(n2, subs2)) return false;

    QString name;
    const size_t totalSubs = subs1.size() + subs2.size();
    if (totalSubs == 0) {
        if (isAcyclic && countC == 1 && countN == 2 && countO == 1 && countOtherHeavy == 0) {
            name = QStringLiteral("urea");
        }
    } else if (totalSubs == 1) {
        name = (subs1.empty() ? subs2[0] : subs1[0]) + QStringLiteral("urea");
    } else {
        name = assembleSubstitutedUreaName(subs1, subs2);
    }

    if (name.isEmpty() || ureaSubErr) return false;
    for (const auto &kv : env.stereoByGraphId) {
        if (!ureaHandledStereo.count(kv.first)) return false;
    }
    for (const auto &kv : ureaBondCIP) {
        bool inSmall = false;
        for (const auto &r : ureaSSSRRings) {
            if (r.size() < 8 && r.count(kv.first.first) && r.count(kv.first.second)) {
                inSmall = true;
                break;
            }
        }
        if (!inSmall && !ureaHandledBonds.count(kv.first)) return false;
    }

    outRes = {true, name, QString()};
    return true;
}
