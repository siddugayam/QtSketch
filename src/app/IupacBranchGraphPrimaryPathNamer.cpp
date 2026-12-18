#include "IupacCoreInternal.h"
#include "BondStereoPerception.h"
#include "FusedRingOrientation.h"
#include "FusedRingDirectionDetector.h"
#include "BareFusedHydrocarbonNamer.h"
#include "PeripheralNumbering.h"
#include "NameAssembly.h"
#include "IupacIsotopeNamer.h"
#include "IupacVonBaeyerNamer.h"
#include "IupacSpiroPeripheralNamer.h"
#include "IupacRingClassifier.h"
#include "IupacFusionNamer.h"
#include "IupacSpecialtyFunctionalNamer.h"
#include "RetainedRingMatcher.h"
#include "indigo.h"
#include <QRegularExpression>
#include <QStringList>
#include <algorithm>
#include <cctype>
#include <map>
#include <set>
#include <tuple>
#include <vector>

namespace iupac_core {

bool iupacTryBranchGraphPrimaryPaths(const BranchGraphQuery &q,
                                     const std::vector<std::vector<int>> &maxPaths,
                                     BranchSideMapCache &sideCache,
                                     bool &outHandled,
                                     QString &outName) {
    outHandled = false;
    outName.clear();
    const Graph &g = q.g;
    int rootIdx = q.rootIdx;
    int parentIdx = q.parentIdx;
    const std::vector<std::set<int>> &allIndependentRings = q.allIndependentRings;
    const std::map<int, QChar> &stereoByGraphId = q.stereoByGraphId;
    std::set<int> *handledBranchStereoIds = q.handledBranchStereoIds;
    const std::map<std::pair<int, int>, QChar> &branchBondStereo = q.branchBondStereo;
    std::set<std::pair<int, int>> *handledBranchBonds = q.handledBranchBonds;
    const std::set<int> &allRingAtoms = sideCache.allRingAtoms;
    struct CandidatePath {
        std::vector<int> path;
        int totalMultipleBonds = 0;
        int doubleBonds = 0;
        std::vector<int> multipleBondLocants; // sorted
        std::vector<int> doubleBondLocants;   // sorted
    };

    auto getCandidate = [&](const std::vector<int> &p) -> CandidatePath {
        CandidatePath cp;
        cp.path = p;
        for (size_t i = 0; i + 1 < p.size(); ++i) {
            int u = p[i];
            int v = p[i + 1];
            int bo = 1;
            for (size_t k = 0; k < g.nodes[u].neighbors.size(); ++k) {
                if (g.nodes[u].neighbors[k] == v) {
                    bo = g.nodes[u].bondOrders[k];
                    break;
                }
            }
            int locant = static_cast<int>(i + 1); // 1-based locant from rootIdx = position 1
            if (bo == 2) {
                cp.totalMultipleBonds++;
                cp.doubleBonds++;
                cp.multipleBondLocants.push_back(locant);
                cp.doubleBondLocants.push_back(locant);
            } else if (bo == 3) {
                cp.totalMultipleBonds++;
                cp.multipleBondLocants.push_back(locant);
            }
        }
        std::sort(cp.multipleBondLocants.begin(), cp.multipleBondLocants.end());
        std::sort(cp.doubleBondLocants.begin(), cp.doubleBondLocants.end());
        return cp;
    };

    std::vector<CandidatePath> candidates;
    for (const auto &p : maxPaths) {
        candidates.push_back(getCandidate(p));
    }

    // IUPAC P-44.4.1 (chain/path selection criteria) and P-31.1.1.1 (lowest-locants-as-a-set comparison rule):
    // For eligible equal-length candidate paths during the longest-path search, prefer (in this exact order):
    // 1. more multiple bonds total
    // 2. more double bonds specifically
    // 3. lowest locant set for multiple bonds as a whole
    // 4. lowest locant set for double bonds specifically
    auto isBetter = [](const CandidatePath &a, const CandidatePath &b) -> int {
        if (a.totalMultipleBonds != b.totalMultipleBonds) {
            return (a.totalMultipleBonds > b.totalMultipleBonds) ? 1 : -1;
        }
        if (a.doubleBonds != b.doubleBonds) {
            return (a.doubleBonds > b.doubleBonds) ? 1 : -1;
        }
        if (a.multipleBondLocants != b.multipleBondLocants) {
            return (a.multipleBondLocants < b.multipleBondLocants) ? 1 : -1;
        }
        if (a.doubleBondLocants != b.doubleBondLocants) {
            return (a.doubleBondLocants < b.doubleBondLocants) ? 1 : -1;
        }
        return 0;
    };

    CandidatePath bestCand = candidates[0];
    for (size_t i = 1; i < candidates.size(); ++i) {
        if (isBetter(candidates[i], bestCand) > 0) {
            bestCand = candidates[i];
        }
    }

    std::vector<CandidatePath> tiedBest;
    for (const auto &c : candidates) {
        if (isBetter(c, bestCand) == 0) {
            tiedBest.push_back(c);
        }
    }
    struct BranchPathInfo {
        QString name;
        std::vector<int> path;
        int subCount = 0;
        std::vector<int> subLocants;
        std::vector<std::pair<QString, int>> alphaSubs; // sorted by (alphaKey, locant)
        std::set<int> candStereo;
        std::set<std::pair<int, int>> candBonds;
    };

    auto nameGivenPath = [&](const std::vector<int> &candPath, BranchPathInfo *outInfo = nullptr) -> QString {
        int bLen = static_cast<int>(candPath.size());
        std::set<int> pathSet(candPath.begin(), candPath.end());

        // Check for cumulated bonds (allenes, cumulenes) on any node in candPath (Point 4)
        for (int cNode : candPath) {
            int dblCount = 0;
            int trplCount = 0;
            for (size_t j = 0; j < g.nodes[cNode].neighbors.size(); ++j) {
                int bo = g.nodes[cNode].bondOrders[j];
                if (bo == 2) dblCount++;
                else if (bo == 3) trplCount++;
            }
            if (dblCount >= 2 || (dblCount >= 1 && trplCount >= 1) || trplCount >= 2) {
                return "";
            }
        }

        // Collect double and triple bond locants along candPath
        std::vector<int> dbLocs;
        std::vector<int> tbLocs;
        for (size_t i = 0; i + 1 < candPath.size(); ++i) {
            int u = candPath[i];
            int v = candPath[i + 1];
            int bo = 1;
            for (size_t k = 0; k < g.nodes[u].neighbors.size(); ++k) {
                if (g.nodes[u].neighbors[k] == v) {
                    bo = g.nodes[u].bondOrders[k];
                    break;
                }
            }
            int locant = static_cast<int>(i + 1);
            if (bo == 2) dbLocs.push_back(locant);
            else if (bo == 3) tbLocs.push_back(locant);
            else if (bo != 1) return "";
        }


        bool isUnsaturated = (!dbLocs.empty() || !tbLocs.empty());

        // Point 4: Reject branched chains where branch point coincides with or is adjacent to unsaturation
        // (e.g. isopropenyl, 2-methylprop-2-en-1-yl)
        if (isUnsaturated) {
            std::set<int> unsaturatedNodes;
            for (size_t i = 0; i + 1 < candPath.size(); ++i) {
                int u = candPath[i];
                int v = candPath[i + 1];
                for (size_t k = 0; k < g.nodes[u].neighbors.size(); ++k) {
                    if (g.nodes[u].neighbors[k] == v && g.nodes[u].bondOrders[k] >= 2) {
                        unsaturatedNodes.insert(u);
                        unsaturatedNodes.insert(v);
                    }
                }
            }

            for (size_t i = 0; i < candPath.size(); ++i) {
                int cNode = candPath[i];
                bool isBranchPoint = false;
                for (int nei : g.nodes[cNode].neighbors) {
                    if (nei == parentIdx && i == 0) continue;
                    if (pathSet.count(nei)) continue;
                    if (g.nodes[nei].atomicNumber == 6 && !allRingAtoms.count(nei)) {
                        isBranchPoint = true;
                        break;
                    }
                }
                if (isBranchPoint) {
                    if (unsaturatedNodes.count(cNode)) {
                        return "";
                    }
                    bool hasHeteroOnBranchPoint = false;
                    for (int hNei : g.nodes[cNode].neighbors) {
                        if (g.nodes[hNei].atomicNumber != 6 && g.nodes[hNei].atomicNumber > 1) {
                            hasHeteroOnBranchPoint = true;
                            break;
                        }
                    }
                    if (!hasHeteroOnBranchPoint) {
                        for (int nei : g.nodes[cNode].neighbors) {
                            if (unsaturatedNodes.count(nei)) {
                                return "";
                            }
                        }
                    }
                }
            }
        }

        // Mixed double and triple bonds are out of scope (Point 4)
        if (!dbLocs.empty() && !tbLocs.empty()) {
            return "";
        }

        // Point 3: Recursively inspect side branches so unsaturation cannot disappear
        std::map<int, QStringList> locantPrefixes;
        for (int i = 0; i < bLen; ++i) {
            int cNode = candPath[i];
            int locant = i + 1;

            for (size_t j = 0; j < g.nodes[cNode].neighbors.size(); ++j) {
                int nei = g.nodes[cNode].neighbors[j];
                if (nei == parentIdx && i == 0) continue;
                if (pathSet.count(nei)) continue;

                QString subBranch = iupacNameSideBranchNeighbor(q, sideCache, SideBranchNeighborQuery{
                    nei, cNode, pathSet, outInfo ? &outInfo->candStereo : handledBranchStereoIds, outInfo ? &outInfo->candBonds : handledBranchBonds});
                if (subBranch.isEmpty()) return "";
                locantPrefixes[locant].append(subBranch);
            }
        }
        if (outInfo) {
            outInfo->subCount = 0;
            outInfo->subLocants.clear();
            outInfo->alphaSubs.clear();
            for (const auto &lp : locantPrefixes) {
                for (const QString &p : lp.second) {
                    outInfo->subCount++;
                    outInfo->subLocants.push_back(lp.first);
                    outInfo->alphaSubs.push_back({alphabetizationKey(p).toLower(), lp.first});
                }
            }
            std::sort(outInfo->subLocants.begin(), outInfo->subLocants.end());
            std::sort(outInfo->alphaSubs.begin(), outInfo->alphaSubs.end());
        }

        // Point 1 & Point 4: Base stem construction
        QString baseStem;
        if (dbLocs.empty() && tbLocs.empty()) {
            baseStem = chainRoot(bLen) + "yl";
        } else if (!dbLocs.empty() && tbLocs.empty()) {
            if (bLen == 2) {
                baseStem = "ethenyl";
            } else {
                QString root = chainRoot(bLen);
                if (dbLocs.size() == 1) {
                    baseStem = QString("%1-%2-en-1-yl").arg(root).arg(dbLocs[0]);
                } else {
                    root += "a";
                    QStringList lStrs;
                    for (int l : dbLocs) lStrs.append(QString::number(l));
                    baseStem = QString("%1-%2-%3en-1-yl").arg(root, lStrs.join(","), multiPrefix(static_cast<int>(dbLocs.size())));
                }
            }
        } else if (dbLocs.empty() && !tbLocs.empty()) {
            if (bLen == 2) {
                baseStem = "ethynyl";
            } else {
                QString root = chainRoot(bLen);
                if (tbLocs.size() == 1) {
                    baseStem = QString("%1-%2-yn-1-yl").arg(root).arg(tbLocs[0]);
                } else {
                    root += "a";
                    QStringList lStrs;
                    for (int l : tbLocs) lStrs.append(QString::number(l));
                    baseStem = QString("%1-%2-%3yn-1-yl").arg(root, lStrs.join(","), multiPrefix(static_cast<int>(tbLocs.size())));
                }
            }
        } else {
            return "";
        }

        if (!locantPrefixes.empty()) {
            std::map<QString, std::vector<int>> groupLocants;
            for (auto it = locantPrefixes.begin(); it != locantPrefixes.end(); ++it) {
                int loc = it->first;
                for (const QString &p : it->second) {
                    groupLocants[p].push_back(loc);
                }
            }

            std::vector<std::pair<QString, std::vector<int>>> sortedGroupLocants(groupLocants.begin(), groupLocants.end());
            std::sort(sortedGroupLocants.begin(), sortedGroupLocants.end(),
                [](const auto &a, const auto &b) {
                    return std::make_pair(alphabetizationKey(a.first).toLower(), a.first) <
                           std::make_pair(alphabetizationKey(b.first).toLower(), b.first);
                });

            QStringList formattedPrefixes;
            for (const auto &kv : sortedGroupLocants) {
                QString pName = kv.first;
                std::vector<int> locs = kv.second;
                std::sort(locs.begin(), locs.end());

                QString prefixStr;
                if (bLen == 1) {
                    if ((pName.startsWith("(") && pName.endsWith(")")) || (pName.startsWith("[") && pName.endsWith("]"))) {
                        QString inner = pName.mid(1, pName.length() - 2);
                        if (!inner.isEmpty() && !inner[0].isDigit() && !inner.endsWith("amino")) {
                            bool hasDigit = false;
                            for (QChar c : inner) {
                                if (c.isDigit()) {
                                    hasDigit = true;
                                    break;
                                }
                            }
                            if (hasDigit) {
                                pName = inner;
                            }
                        }
                    }
                    prefixStr = (locs.size() > 1) ? (multiPrefix(static_cast<int>(locs.size())) + pName) : pName;
                } else {
                    QStringList locStrs;
                    for (int l : locs) locStrs.append(QString::number(l));
                    prefixStr = locStrs.join(",");
                    if (locs.size() > 1) {
                        prefixStr += "-" + multiPrefix(static_cast<int>(locs.size())) + pName;
                    } else {
                        prefixStr += "-" + pName;
                    }
                }
                formattedPrefixes.append(prefixStr);
            }

            QString pStr = formattedPrefixes.join(bLen == 1 ? "" : "-");
            if (bLen == 1) {
                if (pStr.contains('{')) return "(" + pStr + baseStem + ")";
                if (pStr.contains('[')) return "{" + pStr + baseStem + "}";
                if (pStr.contains('(')) return "[" + pStr + baseStem + "]";
            }
            return QString("(%1%2)").arg(pStr, baseStem);
        }

        return baseStem;
    };

    // Check if every candidate in tiedBest failed to produce a name at all. This used to require
    // the failure to be specifically a Point 4 rejection (branch point coincides with/is adjacent
    // to unsaturation), but a structurally identical shape can fail for a DIFFERENT reason first:
    // when the unsaturation sits on the SHORTER of two arms off rootIdx (e.g. but-1-en-2-yl,
    // `c1ccccc1C(=C)CC`), the longest-path selection above picks the longer, saturated arm, whose
    // only unsaturated neighbor is a side branch -- Point 4's own "isUnsaturated" guard never even
    // runs for that candidate, since isUnsaturated is computed from the CHOSEN path's own edges,
    // not its side branches. That candidate instead fails later when the side branch (a plain,
    // terminal =CH2 double-bonded straight back to the chain) can't be named as a substituent
    // prefix. Gating the fallback on "failed for any reason" rather than "failed via Point 4
    // specifically" is safe: the fallback has its own complete, independent validation (cumulated
    // bonds, mixed double/triple bonds, acyl-carbon rejection, direct-Indigo stereo rejection) and
    // only ever returns a name when a candidate it enumerates itself passes every one of those
    // checks -- it can't launder an unrelated, genuinely-unfixable rejection into a wrong name.
    std::vector<BranchPathInfo> namedTied;
    for (const auto &c : tiedBest) {
        BranchPathInfo info;
        info.path = c.path;
        if (handledBranchStereoIds) info.candStereo = *handledBranchStereoIds;
        if (handledBranchBonds) info.candBonds = *handledBranchBonds;
        info.name = nameGivenPath(c.path, &info);
        if (!info.name.isEmpty()) {
            namedTied.push_back(std::move(info));
        }
    }
    bool allTiedFailed = namedTied.empty();

    if (!allTiedFailed) {
        // Point 2: Among paths tied on length and unsaturation, apply P-44.4.1 /
        // P-29.3.2 substituent criteria (max substituents -> lowest substituent
        // locants -> lowest locants in alphabetical order for matching sets);
        // reject as ambiguous only if best-ranked paths still tie yet disagree.
        bool parentIsCarbonylC = false;
        if (parentIdx >= 0 && parentIdx < static_cast<int>(g.nodes.size()) && g.nodes[parentIdx].atomicNumber == 6) {
            for (size_t pk = 0; pk < g.nodes[parentIdx].neighbors.size(); ++pk) {
                if (g.nodes[parentIdx].bondOrders[pk] == 2 &&
                    g.nodes[g.nodes[parentIdx].neighbors[pk]].atomicNumber == 8) {
                    parentIsCarbonylC = true;
                    break;
                }
            }
        }
        bool allowMixedNameAlphaTiebreak =
            (parentIdx >= 0 && parentIdx < static_cast<int>(g.nodes.size()) &&
             (g.nodes[parentIdx].atomicNumber == 8 || parentIsCarbonylC));
        auto cmpBranchBetter = [&](const BranchPathInfo &a, const BranchPathInfo &b) -> int {
            if (a.subCount != b.subCount) return (a.subCount > b.subCount) ? 1 : -1;
            if (a.subLocants != b.subLocants) return (a.subLocants < b.subLocants) ? 1 : -1;
            if (a.alphaSubs.size() == b.alphaSubs.size()) {
                bool sameNames = true;
                for (size_t i = 0; i < a.alphaSubs.size(); ++i) {
                    if (a.alphaSubs[i].first != b.alphaSubs[i].first) { sameNames = false; break; }
                }
                if (sameNames) {
                    for (size_t i = 0; i < a.alphaSubs.size(); ++i) {
                        if (a.alphaSubs[i].second != b.alphaSubs[i].second) {
                            return (a.alphaSubs[i].second < b.alphaSubs[i].second) ? 1 : -1;
                        }
                    }
                }
            }
            if (allowMixedNameAlphaTiebreak && a.alphaSubs != b.alphaSubs) {
                return (a.alphaSubs < b.alphaSubs) ? 1 : -1;
            }
            return 0;
        };

        const BranchPathInfo *bestNamed = &namedTied[0];
        bool allowSubTiebreak = (parentIdx < 0 || parentIdx >= static_cast<int>(g.nodes.size()) ||
                                 g.nodes[parentIdx].atomicNumber != 7 || iupacAllowSubordinateAmineTiebreak());
        if (allowSubTiebreak) {
            for (size_t i = 1; i < namedTied.size(); ++i) {
                if (cmpBranchBetter(namedTied[i], *bestNamed) > 0) {
                    bestNamed = &namedTied[i];
                }
            }
        }
        for (const auto &candInfo : namedTied) {
            if (candInfo.name != bestNamed->name &&
                (!allowSubTiebreak || (cmpBranchBetter(candInfo, *bestNamed) == 0 && cmpBranchBetter(*bestNamed, candInfo) == 0))) {
                outHandled = true; outName = ""; return false;
            }
        }
        if (handledBranchStereoIds) *handledBranchStereoIds = bestNamed->candStereo;
        if (handledBranchBonds) *handledBranchBonds = bestNamed->candBonds;
        iupacSetLastBranchPath(&g, rootIdx, parentIdx, bestNamed->path);
        outHandled = true;
        outName = bestNamed->name;
        return true;
    }
    return true;
}

} // namespace iupac_core
