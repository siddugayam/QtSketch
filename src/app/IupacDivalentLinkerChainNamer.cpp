#include "IupacCoreInternal.h"
#include "NameAssembly.h"
#include <algorithm>
#include <climits>

namespace iupac_core {

QString iupacNameDivalentLinkerCaseD(const DivalentLinkerQuery &q)
{
    const auto &g = q.g;
    int mol = q.mol;
    const auto &linkerNodes = q.linkerNodes;
    int e0 = q.e0;
    int e1 = q.e1;
    const auto &outsideForbidden = q.outsideForbidden;
    const auto &allSSSRRings = q.allSSSRRings;
    const auto &carbonSulfonamide = q.carbonSulfonamide;
    const auto &carbonSulfinamide = q.carbonSulfinamide;
    const auto &stereoByGraphId = q.stereoByGraphId;
    const auto &ensureStereoFn = q.ensureStereoFn;
    const auto &graphBondCIP = q.graphBondCIP;
    // Case D: Divalent acyclic carbon chain (or P-51.4.1 >=4-heteroatom oxa/thia/aza replacement chain) containing both e0 and e1
    if (g.nodes[e0].atomicNumber != 6 || g.nodes[e1].atomicNumber != 6) return "";

    std::set<int> linkerCarbons;
    for (int n : linkerNodes) {
        if (g.nodes[n].atomicNumber == 6) linkerCarbons.insert(n);
    }
    if (!linkerCarbons.count(e0) || !linkerCarbons.count(e1)) return "";

    std::vector<std::vector<int>> allPaths;
    for (int start : linkerCarbons) {
        int cDeg = 0;
        for (int nn : g.nodes[start].neighbors) if (linkerCarbons.count(nn)) cDeg++;
        if (linkerCarbons.size() > 1 && cDeg > 1) continue;
        std::vector<int> cur{start};
        std::set<int> vis{start};
        auto dfs = [&](auto self, int u) -> void {
            bool ext = false;
            for (int nxt : g.nodes[u].neighbors) {
                if (linkerCarbons.count(nxt) && !vis.count(nxt)) {
                    ext = true;
                    vis.insert(nxt);
                    cur.push_back(nxt);
                    self(self, nxt);
                    cur.pop_back();
                    vis.erase(nxt);
                }
            }
            if (!ext && vis.count(e0) && vis.count(e1)) {
                allPaths.push_back(cur);
            }
        };
        dfs(dfs, start);
    }

    // P-51.4.1 fallback: unbranched divalent chain with >= 4 internal O/S/NH heteroatoms
    if (allPaths.empty() && e0 != e1) {
        // Find unique path from e0 to e1 through linkerNodes
        std::vector<int> bPath;
        std::set<int> bVis{e0};
        std::vector<int> cur{e0};
        auto bDfs = [&](auto self, int u) -> bool {
            if (u == e1) { bPath = cur; return true; }
            for (size_t nb = 0; nb < g.nodes[u].neighbors.size(); ++nb) {
                int v = g.nodes[u].neighbors[nb];
                if (!linkerNodes.count(v) || bVis.count(v) || g.nodes[u].bondOrders[nb] != 1) continue;
                int vz = g.nodes[v].atomicNumber;
                if (vz != 6 && vz != 8 && vz != 16 && vz != 7) continue;
                bVis.insert(v);
                cur.push_back(v);
                if (self(self, v)) return true;
                cur.pop_back();
            }
            return false;
        };
        if (bDfs(bDfs, e0) && bPath.size() >= 6) {
            std::set<int> bSet(bPath.begin(), bPath.end());
            int oxo0 = -1, oxo1 = -1;
            bool ok = true;
            for (size_t idx = 0; idx < bPath.size() && ok; ++idx) {
                int u = bPath[idx];
                int uz = g.nodes[u].atomicNumber;
                if (uz != 6) {
                    for (int v : g.nodes[u].neighbors) {
                        if (!bSet.count(v) && !outsideForbidden.count(v) && g.nodes[v].atomicNumber > 1) { ok = false; break; }
                    }
                    if (idx == 0 || idx + 1 == bPath.size()) ok = false;
                } else {
                    for (size_t nb = 0; nb < g.nodes[u].neighbors.size(); ++nb) {
                        int v = g.nodes[u].neighbors[nb];
                        if (bSet.count(v) || outsideForbidden.count(v)) continue;
                        if ((u == e0 || u == e1) && g.nodes[v].atomicNumber == 8 && g.nodes[u].bondOrders[nb] == 2 &&
                            g.nodes[v].neighbors.size() == 1) {
                            if (u == e0 && oxo0 == -1) oxo0 = v;
                            else if (u == e1 && oxo1 == -1) oxo1 = v;
                            else { ok = false; break; }
                        } else if (g.nodes[v].atomicNumber > 1) {
                            ok = false; break;
                        }
                    }
                }
            }
            // Confirm no leftover linkerNodes outside bSet U {oxo0, oxo1}
            int expectedCount = static_cast<int>(bSet.size()) + (oxo0 != -1 ? 1 : 0) + (oxo1 != -1 ? 1 : 0);
            if (ok && expectedCount == static_cast<int>(linkerNodes.size()) && (oxo0 != -1) == (oxo1 != -1)) {
                int kSkel = static_cast<int>(bPath.size());
                auto evalDir = [&](const std::vector<int> &dir) -> std::pair<std::vector<std::vector<int>>, QString> {
                    std::vector<int> hetLocs;
                    std::map<QString, std::vector<int>> prefixLocs;
                    for (int i = 0; i < kSkel; ++i) {
                        int z = g.nodes[dir[i]].atomicNumber;
                        if (z != 6) {
                            hetLocs.push_back(i + 1);
                            QString pf = (z == 8) ? "oxa" : (z == 16 ? "thia" : "aza");
                            prefixLocs[pf].push_back(i + 1);
                        }
                    }
                    if (hetLocs.size() < 4) return {{}, ""};
                    QString root = chainRoot(kSkel);
                    if (root.isEmpty()) return {{}, ""};
                    QStringList prefParts;
                    for (const QString &pf : {QStringLiteral("oxa"), QStringLiteral("thia"), QStringLiteral("aza")}) {
                        auto it = prefixLocs.find(pf);
                        if (it == prefixLocs.end()) continue;
                        QStringList ls;
                        for (int l : it->second) ls.append(QString::number(l));
                        QString mp = (it->second.size() > 1) ? multiPrefix(static_cast<int>(it->second.size())) : QString();
                        prefParts.append(ls.join(",") + "-" + mp + pf);
                    }
                    QString pfx = prefParts.join("-");
                    std::vector<std::vector<int>> rankKey = {
                        hetLocs, prefixLocs[QStringLiteral("oxa")],
                        prefixLocs[QStringLiteral("thia")], prefixLocs[QStringLiteral("aza")]};
                    if (oxo0 != -1) {
                        return {rankKey, pfx + root + "anedioyl"};
                    }
                    return {rankKey, pfx + root + QString("ane-1,%1-diyl").arg(kSkel)};
                };
                auto rFwd = evalDir(bPath);
                std::vector<int> rev = bPath; std::reverse(rev.begin(), rev.end());
                auto rRev = evalDir(rev);
                if (!rFwd.second.isEmpty() && !rRev.second.isEmpty()) {
                    return (rRev.first < rFwd.first) ? rRev.second : rFwd.second;
                }
            }
        }
    }
    if (allPaths.empty()) return "";

    size_t maxLen = 0;
    for (const auto &p : allPaths) maxLen = std::max(maxLen, p.size());
    int k = static_cast<int>(maxLen);

    struct LinkerCand {
        std::vector<int> chain;
        std::vector<int> attachLocs;
        std::vector<int> dbLocs;
        std::vector<int> tbLocs;
        std::vector<int> subLocs;
        std::vector<std::pair<QString, int>> namedSubs;
        bool isDioyl = false;
        std::set<int> handledStereo;
        QString formatted;
    };
    ChalcogenOxidationSets linkChalc = classifyChalcogenOxidationStates(g);
    if (ensureStereoFn) ensureStereoFn();

    std::vector<LinkerCand> cands;
    for (const auto &rawP : allPaths) {
        if (static_cast<int>(rawP.size()) != k) continue;
        std::vector<std::vector<int>> dirs = {rawP};
        if (k > 1) {
            auto rev = rawP; std::reverse(rev.begin(), rev.end());
            if (rev != rawP) dirs.push_back(rev);
        }
        for (const auto &dChain : dirs) {
            std::set<int> chainSet(dChain.begin(), dChain.end());
            std::map<int, int> nodeLoc;
            for (int i = 0; i < k; ++i) nodeLoc[dChain[i]] = i + 1;

            bool touchesCycleOnChain = false;
            for (int i = 0; i < k && !touchesCycleOnChain; ++i) {
                int u = dChain[i];
                for (int nei : g.nodes[u].neighbors) {
                    if (chainSet.count(nei) && std::abs(nodeLoc[nei] - (i + 1)) != 1) {
                        touchesCycleOnChain = true;
                        break;
                    }
                }
            }
            std::set<int> offChainVis;
            for (int i = 0; i < k && !touchesCycleOnChain; ++i) {
                int u = dChain[i];
                for (int nei : g.nodes[u].neighbors) {
                    if (chainSet.count(nei) || outsideForbidden.count(nei) ||
                        !linkerNodes.count(nei) || g.nodes[nei].atomicNumber <= 1 ||
                        offChainVis.count(nei)) continue;
                    std::vector<int> qSub{nei};
                    offChainVis.insert(nei);
                    int chainLinks = 0;
                    for (size_t qi = 0; qi < qSub.size(); ++qi) {
                        for (int nxt : g.nodes[qSub[qi]].neighbors) {
                            if (outsideForbidden.count(nxt) || g.nodes[nxt].atomicNumber <= 1) continue;
                            if (chainSet.count(nxt)) { ++chainLinks; continue; }
                            if (linkerNodes.count(nxt) && offChainVis.insert(nxt).second) qSub.push_back(nxt);
                        }
                    }
                    if (chainLinks > 1) { touchesCycleOnChain = true; break; }
                }
            }
            if (touchesCycleOnChain) continue;

            LinkerCand lc;
            lc.chain = dChain;
            lc.attachLocs = {nodeLoc[e0], nodeLoc[e1]};
            std::sort(lc.attachLocs.begin(), lc.attachLocs.end());

            for (int i = 0; i + 1 < k; ++i) {
                int u = dChain[i], v = dChain[i + 1];
                for (size_t nb = 0; nb < g.nodes[u].neighbors.size(); ++nb) {
                    if (g.nodes[u].neighbors[nb] == v) {
                        int bo = g.nodes[u].bondOrders[nb];
                        if (bo == 2) lc.dbLocs.push_back(i + 1);
                        else if (bo == 3) lc.tbLocs.push_back(i + 1);
                        break;
                    }
                }
            }

            // Detect terminal symmetric hexanedioyl pattern: -C(=O)-...-C(=O)- at {1, k}
            auto hasOnlyTerminalOxoOffPath = [&](int cNode) -> int {
                int oxoNode = -1;
                for (size_t nb = 0; nb < g.nodes[cNode].neighbors.size(); ++nb) {
                    int nn = g.nodes[cNode].neighbors[nb];
                    if (chainSet.count(nn) || outsideForbidden.count(nn)) continue;
                    if (g.nodes[nn].atomicNumber == 8 && g.nodes[cNode].bondOrders[nb] == 2 && g.nodes[nn].neighbors.size() == 1 && oxoNode == -1) {
                        oxoNode = nn;
                    } else {
                        return -1;
                    }
                }
                return oxoNode;
            };
            int oxo0 = (k >= 2 && lc.attachLocs[0] == 1 && lc.attachLocs[1] == k && lc.dbLocs.empty() && lc.tbLocs.empty())
                ? hasOnlyTerminalOxoOffPath(dChain.front()) : -1;
            int oxo1 = (oxo0 != -1) ? hasOnlyTerminalOxoOffPath(dChain.back()) : -1;
            bool dioylMode = (oxo0 != -1 && oxo1 != -1);

            bool valid = true;
            for (int i = 0; i < k; ++i) {
                int c = dChain[i];
                int loc = i + 1;
                for (size_t nb = 0; nb < g.nodes[c].neighbors.size(); ++nb) {
                    int nei = g.nodes[c].neighbors[nb];
                    if (chainSet.count(nei) || outsideForbidden.count(nei)) continue;
                    if (!linkerNodes.count(nei)) { valid = false; break; }
                    if (dioylMode && (nei == oxo0 || nei == oxo1)) continue;
                    int nz = g.nodes[nei].atomicNumber;
                    QString sn;
                    if ((nz == 9 || nz == 17 || nz == 35 || nz == 53) &&
                        g.nodes[nei].neighbors.size() == 1 && g.nodes[c].bondOrders[nb] == 1) {
                        sn = halogenPrefix(nz);
                    } else {
                        std::set<int> forb = outsideForbidden;
                        forb.insert(chainSet.begin(), chainSet.end());
                        std::function<void()> noEns;
                        bool sErr = false;
                        SubstituentContext lCtx{
                            g, mol, allSSSRRings, linkChalc, carbonSulfonamide, carbonSulfinamide,
                            stereoByGraphId, noEns, &lc.handledStereo, &graphBondCIP, nullptr, &chainSet, &sErr, true
                        };
                        sn = nameSubstituentSubtree(nei, c, forb, lCtx);
                        if (sErr || sn.isEmpty()) { valid = false; break; }
                    }
                    lc.subLocs.push_back(loc);
                    lc.namedSubs.push_back({sn, loc});
                }
                if (!valid) break;
            }
            if (!valid) continue;
            lc.isDioyl = dioylMode;
            std::sort(lc.subLocs.begin(), lc.subLocs.end());

            // Format candidate string including stereo
            std::map<int, QChar> stereoMap = stereoByGraphId;
            for (int i = 0; i + 1 < k; ++i) {
                int u = dChain[i], v = dChain[i + 1];
                auto bk = std::make_pair(std::min(u, v), std::max(u, v));
                auto bit = graphBondCIP.find(bk);
                if (bit != graphBondCIP.end()) stereoMap[u] = bit->second;
            }
            // Only keep stereo entries inside linkerNodes
            std::map<int, QChar> localStereo;
            for (const auto &sp : stereoMap) {
                if (linkerNodes.count(sp.first)) localStereo[sp.first] = sp.second;
            }
            StereoResult sRes = formatStereoPrefix(localStereo, nodeLoc, lc.handledStereo);
            if (!sRes.ok) continue;

            std::map<QString, std::vector<int>> pMap;
            for (const auto &ns : lc.namedSubs) pMap[ns.first].push_back(ns.second);
            std::vector<std::pair<QString, QString>> pGroups;
            for (auto &kv : pMap) {
                std::sort(kv.second.begin(), kv.second.end());
                QStringList ls; for (int l : kv.second) ls.append(QString::number(l));
                QString pStr = (k == 1)
                    ? ((kv.second.size() > 1 ? multiPrefix(static_cast<int>(kv.second.size())) : QString()) + kv.first)
                    : (ls.join(",") + "-" + (kv.second.size() > 1 ? multiPrefix(static_cast<int>(kv.second.size())) : QString()) + kv.first);
                pGroups.push_back({alphabetizationKey(kv.first).toLower(), pStr});
            }
            std::sort(pGroups.begin(), pGroups.end());
            QString prefixPart;
            if (!pGroups.empty()) {
                QStringList ps; for (const auto &pg : pGroups) ps.append(pg.second);
                prefixPart = ps.join(k == 1 ? "" : "-");
            }
            QString root = chainRoot(k);
            if (root.isEmpty()) continue;

            if (lc.isDioyl) {
                lc.formatted = sRes.prefix + prefixPart + root + "anedioyl";
            } else if (k == 1) {
                if (prefixPart.isEmpty()) lc.formatted = "methylene";
                else lc.formatted = sRes.prefix + prefixPart + "methylene";
            } else {
                QString infix;
                if (lc.dbLocs.empty() && lc.tbLocs.empty()) {
                    infix = "ane";
                } else if (!lc.dbLocs.empty() && lc.tbLocs.empty()) {
                    if (lc.dbLocs.size() == 1) infix = QString("-%1-ene").arg(lc.dbLocs[0]);
                    else {
                        root += "a";
                        QStringList ls; for (int l : lc.dbLocs) ls.append(QString::number(l));
                        infix = QString("-%1-%2ene").arg(ls.join(","), multiPrefix(static_cast<int>(lc.dbLocs.size())));
                    }
                } else if (lc.dbLocs.empty() && !lc.tbLocs.empty()) {
                    if (lc.tbLocs.size() == 1) infix = QString("-%1-yne").arg(lc.tbLocs[0]);
                    else {
                        root += "a";
                        QStringList ls; for (int l : lc.tbLocs) ls.append(QString::number(l));
                        infix = QString("-%1-%2yne").arg(ls.join(","), multiPrefix(static_cast<int>(lc.tbLocs.size())));
                    }
                } else {
                    continue;
                }
                lc.formatted = sRes.prefix + prefixPart + root + infix +
                    QString("-%1,%2-diyl").arg(lc.attachLocs[0]).arg(lc.attachLocs[1]);
            }
            cands.push_back(std::move(lc));
        }
    }
    if (cands.empty()) return "";

    auto bestIt = std::min_element(cands.begin(), cands.end(), [](const LinkerCand &a, const LinkerCand &b) {
        if (a.dbLocs.size() + a.tbLocs.size() != b.dbLocs.size() + b.tbLocs.size())
            return (a.dbLocs.size() + a.tbLocs.size()) > (b.dbLocs.size() + b.tbLocs.size());
        if (a.dbLocs.size() != b.dbLocs.size()) return a.dbLocs.size() > b.dbLocs.size();
        std::vector<int> am = a.dbLocs, bm = b.dbLocs;
        am.insert(am.end(), a.tbLocs.begin(), a.tbLocs.end()); std::sort(am.begin(), am.end());
        bm.insert(bm.end(), b.tbLocs.begin(), b.tbLocs.end()); std::sort(bm.begin(), bm.end());
        if (am != bm) return am < bm;
        if (a.dbLocs != b.dbLocs) return a.dbLocs < b.dbLocs;
        if (a.attachLocs != b.attachLocs) return a.attachLocs < b.attachLocs;
        if (a.subLocs != b.subLocs) return a.subLocs < b.subLocs;
        return a.formatted < b.formatted;
    });
    return bestIt->formatted;
}

} // namespace iupac_core
