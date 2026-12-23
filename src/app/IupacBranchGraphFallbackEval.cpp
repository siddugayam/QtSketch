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

QString iupacBranchGraphUnsatFallback(const BranchGraphQuery &q,
                                      const std::vector<std::vector<int>> &allPaths,
                                      BranchSideMapCache &sideCache) {
    std::set<int> fragmentNodeSet;
    std::set<std::vector<int>> candidatePathSet;
    if (!iupacPreflightBranchGraphFallback(q, allPaths, fragmentNodeSet, candidatePathSet)) {
        return "";
    }
    const Graph &g = q.g;
    int rootIdx = q.rootIdx;
    int parentIdx = q.parentIdx;
    const std::map<int, QChar> &stereoByGraphId = q.stereoByGraphId;
    std::set<int> *handledBranchStereoIds = q.handledBranchStereoIds;
    const std::map<std::pair<int, int>, QChar> &branchBondStereo = q.branchBondStereo;
    std::set<std::pair<int, int>> *handledBranchBonds = q.handledBranchBonds;
    struct FallbackCandidate {
        std::vector<int> path;
        int length = 0;
        int totalMultipleBonds = 0;
        int doubleBonds = 0;
        int attachmentLocant = 1;
        std::vector<int> multipleBondLocants;
        std::vector<int> doubleBondLocants;
        std::vector<int> substituentLocants;
        std::vector<int> citationOrderedSubstituentLocants;
        QString renderedName;
        std::set<int> stereoIds;
        std::set<std::pair<int, int>> handledBonds;
    };

    std::vector<FallbackCandidate> validCandidates;

    for (const auto &p : candidatePathSet) {
        if (std::count(p.begin(), p.end(), rootIdx) != 1) continue;

        int bLen = static_cast<int>(p.size());
        std::set<int> pathSet(p.begin(), p.end());

        // 1. Cumulated bonds check
        bool hasCumulated = false;
        for (int cNode : p) {
            int dblCount = 0;
            int trplCount = 0;
            for (size_t j = 0; j < g.nodes[cNode].neighbors.size(); ++j) {
                int bo = g.nodes[cNode].bondOrders[j];
                if (bo == 2) dblCount++;
                else if (bo == 3) trplCount++;
            }
            if (dblCount >= 2 || (dblCount >= 1 && trplCount >= 1) || trplCount >= 2) {
                hasCumulated = true;
                break;
            }
        }
        if (hasCumulated) continue;

        // 2. Attachment locant
        int rootPos = -1;
        for (int i = 0; i < bLen; ++i) {
            if (p[i] == rootIdx) {
                rootPos = i;
                break;
            }
        }
        if (rootPos == -1) continue;
        int attachmentLocant = rootPos + 1;

        // 4. Bond orders and unsaturation locants
        std::vector<int> dbLocs;
        std::vector<int> tbLocs;
        bool invalidBond = false;
        for (int i = 0; i + 1 < bLen; ++i) {
            int u = p[i];
            int v = p[i + 1];
            int bo = 1;
            for (size_t k = 0; k < g.nodes[u].neighbors.size(); ++k) {
                if (g.nodes[u].neighbors[k] == v) {
                    bo = g.nodes[u].bondOrders[k];
                    break;
                }
            }
            int locant = i + 1;
            if (bo == 2) dbLocs.push_back(locant);
            else if (bo == 3) tbLocs.push_back(locant);
            else if (bo != 1) { invalidBond = true; break; }
        }
        if (invalidBond) continue;

        // Mixed double and triple bonds are out of scope (Point 4)
        if (!dbLocs.empty() && !tbLocs.empty()) continue;

        std::sort(dbLocs.begin(), dbLocs.end());
        std::sort(tbLocs.begin(), tbLocs.end());

        std::vector<int> mbLocs = dbLocs;
        mbLocs.insert(mbLocs.end(), tbLocs.begin(), tbLocs.end());
        std::sort(mbLocs.begin(), mbLocs.end());

        // 5. Side branches
        std::map<int, QStringList> locantPrefixes;
        std::vector<int> substituentLocants;
        std::vector<std::pair<QString, int>> citationPairs;
        std::set<int> candStereo;
        std::set<std::pair<int, int>> candBonds;
        bool sideBranchFailed = false;

        for (int i = 0; i < bLen; ++i) {
            int cNode = p[i];
            int locant = i + 1;

            for (size_t j = 0; j < g.nodes[cNode].neighbors.size(); ++j) {
                int nei = g.nodes[cNode].neighbors[j];
                if (cNode == rootIdx && nei == parentIdx) continue;
                if (pathSet.count(nei)) continue;

                QString subBranch = iupacNameSideBranchNeighbor(q, sideCache, SideBranchNeighborQuery{nei, cNode, pathSet, &candStereo, &candBonds});
                if (subBranch.isEmpty()) {
                    sideBranchFailed = true;
                    break;
                }
                locantPrefixes[locant].append(subBranch);
                substituentLocants.push_back(locant);
                citationPairs.push_back({alphabetizationKey(subBranch).toLower(), locant});
            }
            if (sideBranchFailed) break;
        }
        if (sideBranchFailed) continue;

        std::sort(substituentLocants.begin(), substituentLocants.end());
        std::sort(citationPairs.begin(), citationPairs.end(), [](const auto &x, const auto &y) {
            if (x.first != y.first) return x.first < y.first;
            return x.second < y.second;
        });
        std::vector<int> citationOrderedLocs;
        for (const auto &cp : citationPairs) {
            citationOrderedLocs.push_back(cp.second);
        }

        // 6. Base stem construction
        QString baseStem;
        if (dbLocs.empty() && tbLocs.empty()) {
            if (attachmentLocant == 1) {
                baseStem = chainRoot(bLen) + "yl";
            } else {
                baseStem = QString("%1an-%2-yl").arg(chainRoot(bLen)).arg(attachmentLocant);
            }
        } else if (!dbLocs.empty() && tbLocs.empty()) {
            if (bLen == 2) {
                baseStem = "ethenyl";
            } else {
                QString root = chainRoot(bLen);
                if (dbLocs.size() == 1) {
                    baseStem = QString("%1-%2-en-%3-yl").arg(root).arg(dbLocs[0]).arg(attachmentLocant);
                } else {
                    root += "a";
                    QStringList lStrs;
                    for (int l : dbLocs) lStrs.append(QString::number(l));
                    baseStem = QString("%1-%2-%3en-%4-yl").arg(root).arg(lStrs.join(",")).arg(multiPrefix(static_cast<int>(dbLocs.size()))).arg(attachmentLocant);
                }
            }
        } else if (dbLocs.empty() && !tbLocs.empty()) {
            if (bLen == 2) {
                baseStem = "ethynyl";
            } else {
                QString root = chainRoot(bLen);
                if (tbLocs.size() == 1) {
                    baseStem = QString("%1-%2-yn-%3-yl").arg(root).arg(tbLocs[0]).arg(attachmentLocant);
                } else {
                    root += "a";
                    QStringList lStrs;
                    for (int l : tbLocs) lStrs.append(QString::number(l));
                    baseStem = QString("%1-%2-%3yn-%4-yl").arg(root).arg(lStrs.join(",")).arg(multiPrefix(static_cast<int>(tbLocs.size()))).arg(attachmentLocant);
                }
            }
        } else {
            continue;
        }
        if (baseStem.isEmpty()) continue;

        // 7. Prefix assembly
        QString renderedName;
        if (!locantPrefixes.empty()) {
            std::map<QString, std::vector<int>> groupLocants;
            for (auto it = locantPrefixes.begin(); it != locantPrefixes.end(); ++it) {
                int loc = it->first;
                for (const QString &pName : it->second) {
                    groupLocants[pName].push_back(loc);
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
                if (pStr.contains('{')) renderedName = "(" + pStr + baseStem + ")";
                else if (pStr.contains('[')) renderedName = "{" + pStr + baseStem + "}";
                else if (pStr.contains('(')) renderedName = "[" + pStr + baseStem + "]";
                else renderedName = QString("(%1%2)").arg(pStr, baseStem);
            } else {
                renderedName = QString("(%1%2)").arg(pStr, baseStem);
            }
        } else {
            renderedName = baseStem;
        }

        if (renderedName.isEmpty()) continue;

        if (!stereoByGraphId.empty() || !branchBondStereo.empty()) {
            std::vector<std::pair<int, QChar>> pathStereo;
            for (int i = 0; i < bLen; ++i) {
                int cNode = p[i];
                if (!candStereo.count(cNode)) {
                    auto sIt = stereoByGraphId.find(cNode);
                    if (sIt != stereoByGraphId.end()) {
                        pathStereo.push_back({i + 1, sIt->second});
                        candStereo.insert(cNode);
                    }
                }
                if (i + 1 < bLen) {
                    auto bKey = std::make_pair(std::min(p[i], p[i + 1]), std::max(p[i], p[i + 1]));
                    if (!candBonds.count(bKey)) {
                        auto bIt = branchBondStereo.find(bKey);
                        if (bIt != branchBondStereo.end()) {
                            pathStereo.push_back({i + 1, bIt->second});
                            candBonds.insert(bKey);
                        }
                    }
                }
            }
            bool missedFragStereo = false;
            for (int fn : fragmentNodeSet) {
                if (stereoByGraphId.count(fn) && !candStereo.count(fn)) {
                    missedFragStereo = true;
                    break;
                }
                for (int nei : g.nodes[fn].neighbors) {
                    if (fragmentNodeSet.count(nei)) {
                        auto bKey = std::make_pair(std::min(fn, nei), std::max(fn, nei));
                        if (branchBondStereo.count(bKey) && !candBonds.count(bKey)) {
                            missedFragStereo = true;
                            break;
                        }
                    }
                }
                if (missedFragStereo) break;
            }
            if (missedFragStereo) continue;
            if (!pathStereo.empty()) {
                std::sort(pathStereo.begin(), pathStereo.end(),
                          [](const std::pair<int, QChar> &a, const std::pair<int, QChar> &b) {
                              if (a.first != b.first) return a.first < b.first;
                              return a.second < b.second;
                          });
                QStringList spParts;
                for (const auto &sp : pathStereo) {
                    spParts.append(QString("%1%2").arg(sp.first).arg(sp.second));
                }
                QString spPfx = QString("(%1)-").arg(spParts.join(","));
                QString inner = renderedName;
                if (isEntirelyBracketEnclosed(inner)) {
                    inner = inner.mid(1, inner.length() - 2);
                }
                renderedName = QString("[%1%2]").arg(spPfx, inner);
            }
        }

        FallbackCandidate cand;
        cand.path = p;
        cand.length = bLen;
        cand.totalMultipleBonds = static_cast<int>(mbLocs.size());
        cand.doubleBonds = static_cast<int>(dbLocs.size());
        cand.attachmentLocant = attachmentLocant;
        cand.multipleBondLocants = mbLocs;
        cand.doubleBondLocants = dbLocs;
        cand.substituentLocants = substituentLocants;
        cand.citationOrderedSubstituentLocants = citationOrderedLocs;
        cand.renderedName = renderedName;
        cand.stereoIds = std::move(candStereo);
        cand.handledBonds = std::move(candBonds);
        validCandidates.push_back(cand);
    }

    if (validCandidates.empty()) return "";

    auto isBetterFallback = [](const FallbackCandidate &a, const FallbackCandidate &b) -> int {
        if (a.length != b.length) {
            return (a.length > b.length) ? 1 : -1;
        }
        if (a.totalMultipleBonds != b.totalMultipleBonds) {
            return (a.totalMultipleBonds > b.totalMultipleBonds) ? 1 : -1;
        }
        if (a.doubleBonds != b.doubleBonds) {
            return (a.doubleBonds > b.doubleBonds) ? 1 : -1;
        }
        if (a.attachmentLocant != b.attachmentLocant) {
            return (a.attachmentLocant < b.attachmentLocant) ? 1 : -1;
        }
        if (a.multipleBondLocants != b.multipleBondLocants) {
            return (a.multipleBondLocants < b.multipleBondLocants) ? 1 : -1;
        }
        if (a.doubleBondLocants != b.doubleBondLocants) {
            return (a.doubleBondLocants < b.doubleBondLocants) ? 1 : -1;
        }
        if (a.substituentLocants.size() != b.substituentLocants.size()) {
            return (a.substituentLocants.size() > b.substituentLocants.size()) ? 1 : -1;
        }
        if (a.substituentLocants != b.substituentLocants) {
            return (a.substituentLocants < b.substituentLocants) ? 1 : -1;
        }
        if (a.citationOrderedSubstituentLocants != b.citationOrderedSubstituentLocants) {
            return (a.citationOrderedSubstituentLocants < b.citationOrderedSubstituentLocants) ? 1 : -1;
        }
        return 0;
    };

    FallbackCandidate bestFallback = validCandidates[0];
    for (size_t i = 1; i < validCandidates.size(); ++i) {
        if (isBetterFallback(validCandidates[i], bestFallback) > 0) {
            bestFallback = validCandidates[i];
        }
    }

    std::vector<FallbackCandidate> tiedBestFallback;
    for (const auto &c : validCandidates) {
        if (isBetterFallback(c, bestFallback) == 0) {
            tiedBestFallback.push_back(c);
        }
    }

    const QString &firstName = tiedBestFallback[0].renderedName;
    for (size_t i = 1; i < tiedBestFallback.size(); ++i) {
        if (tiedBestFallback[i].renderedName != firstName) {
            return "";
        }
    }
    if (handledBranchStereoIds) {
        handledBranchStereoIds->insert(tiedBestFallback[0].stereoIds.begin(), tiedBestFallback[0].stereoIds.end());
    }
    if (handledBranchBonds) {
        handledBranchBonds->insert(tiedBestFallback[0].handledBonds.begin(), tiedBestFallback[0].handledBonds.end());
    }
    iupacSetLastBranchPath(&g, rootIdx, parentIdx, tiedBestFallback[0].path);
    return firstName;
}

} // namespace iupac_core
