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

bool iupacScoreRingAsSubCandidates(const RingAsSubQuery &q, RingSubWorkState &st) {
    const Graph &g = q.g;
    const std::set<int> &ringNodes = q.ringNodes;
    int attachmentNode = q.attachmentNode;
    int parentLinkNode = q.parentLinkNode;
    const std::vector<std::set<int>> &allIndependentRings = q.allIndependentRings;
    const std::map<int, QChar> &stereoByGraphId = q.stereoByGraphId;
    std::set<int> *handledBranchStereoIds = q.handledBranchStereoIds;
    bool *outErr = q.outErr;
    int mol = q.mol;
    const std::map<std::pair<int, int>, QChar> &branchBondStereo = q.branchBondStereo;
    std::set<std::pair<int, int>> *handledBranchBonds = q.handledBranchBonds;
    const std::set<int> &combinedForbidden = st.combinedForbidden;
    int ringSize = st.ringSize;
    const ChalcogenOxidationSets &chalc = st.chalc;
    const std::map<int, int> &localCarbonSulfonamide = st.localCarbonSulfonamide;
    const std::map<int, int> &localCarbonSulfinamide = st.localCarbonSulfinamide;
    const std::vector<int> &ringHeteroNodes = st.ringHeteroNodes;
    RingType rType = st.rType;
    const QString &parentNameRoot = st.parentNameRoot;
    const std::vector<int> &subHydroNodes = st.subHydroNodes;
    const std::vector<std::vector<int>> &ringCandidates = st.ringCandidates;
    // A fully saturated GENERAL_HETEROCYCLE ring (every ring-internal bond
    // order 1) uses the saturated Hantzsch-Widman stem directly (e.g.
    // "azepane", "1,3-dioxepane") and has no single distinguished sp3
    // "indicated hydrogen" position to cite -- every ring atom already is
    // one. The indicated-hydrogen logic below only applies to a mancude
    // (max-unsaturated) ring with exactly one sp3 position.
    bool &ringFullySaturatedSub = st.ringFullySaturatedSub;
    ringFullySaturatedSub = true;
    for (const auto &gb : g.bonds) {
        if (ringNodes.count(gb.u) && ringNodes.count(gb.v) && gb.order != 1) { ringFullySaturatedSub = false; break; }
    }

    struct SubEdgeCached {
        QString name;
        bool err = false;
    };
    std::map<std::pair<int, int>, SubEdgeCached> subEdgeCache;

    for (const auto &cand : ringCandidates) {
        std::map<int, int> locantMap;
        for (int i = 0; i < ringSize; ++i) {
            locantMap[cand[i]] = i + 1;
        }

        int attachLocant = locantMap[attachmentNode];

        bool candValid = true;

        RingSubCandidateScore cs;
        cs.attachLocant = attachLocant;
        if (!subHydroNodes.empty()) {
            for (int hNode : subHydroNodes) {
                auto hIt = locantMap.find(hNode);
                if (hIt != locantMap.end()) cs.hydroLocants.push_back(hIt->second);
            }
            std::sort(cs.hydroLocants.begin(), cs.hydroLocants.end());
            if ((rType == RingType::PYRAN || rType == RingType::THIOPYRAN) &&
                (cs.hydroLocants.size() == 1 || cs.hydroLocants.size() == 3)) {
                for (int l : cs.hydroLocants) {
                    if (l == 2 || l == 4 || l == 6) {
                        cs.indicatedH = l;
                        break;
                    }
                }
            }
        }

        // For GENERAL_HETEROCYCLE, build the HW name from this candidate's ring chain
        if (rType == RingType::GENERAL_HETEROCYCLE) {
            for (int i = 0; i < ringSize; ++i) {
                int z = g.nodes[cand[i]].atomicNumber;
                if (z != 6) {
                    cs.heteroatomLocants.push_back(i + 1);
                    cs.heteroatomSeniorityAtLocants.push_back(hwSeniorityRank(z));
                }
            }
            QString bareName = buildGeneralHeterocycleName(g, cand, ringSize, ringFullySaturatedSub);

            if (ringFullySaturatedSub) {
                // A single heteroatom in a saturated monocycle is always at
                // position 1 by construction (every candidate here is
                // seeded from it) -- citing "1-" is as redundant as it
                // would be for "piperidin-4-yl" (never "1-piperidin-4-yl"),
                // matching the identical suppression generateName's own
                // parent-ring path already applies for this exact case.
                if (ringHeteroNodes.size() == 1 && bareName.startsWith("1-")) {
                    bareName = bareName.mid(2);
                }
                cs.hwNameRoot = bareName;
            } else {
                // P-14.7.1: Check for indicated hydrogen (saturated ring position)
                std::vector<int> indicatedHLocants = findIndicatedHydrogenLocants(g, cand);
                if (!indicatedHLocants.empty()) {
                    // Build indicated hydrogen prefix: each locant gets its own trailing "H", comma-separated
                    QStringList hParts;
                    for (int locant : indicatedHLocants) {
                        hParts.append(QString("%1H").arg(locant));
                    }
                    QString hPrefix = hParts.join(",") + "-";
                    cs.hwNameRoot = hPrefix + bareName;
                } else {
                    // No indicated hydrogen needed, or check 5-membered oxo/thioxo heterocycle (e.g. dihydro-triazolone)
                    cs.hwNameRoot = bareName;
                    if (ringSize == 5) {
                        std::vector<int> exoOxoLocs;
                        std::vector<int> satNLocs;
                        std::vector<int> nhLocs;
                        for (int ii = 0; ii < ringSize; ++ii) {
                            int rNode = cand[ii];
                            int rz = g.nodes[rNode].atomicNumber;
                            if (rz == 6) {
                                bool hasExo = false;
                                for (size_t ki = 0; ki < g.nodes[rNode].neighbors.size(); ++ki) {
                                    int nb = g.nodes[rNode].neighbors[ki];
                                    if (!ringNodes.count(nb) && g.nodes[rNode].bondOrders[ki] == 2 &&
                                        (g.nodes[nb].atomicNumber == 8 || g.nodes[nb].atomicNumber == 16) &&
                                        g.nodes[nb].neighbors.size() == 1) {
                                        hasExo = true;
                                        break;
                                    }
                                }
                                if (hasExo) exoOxoLocs.push_back(ii + 1);
                            } else if (rz == 7) {
                                bool hasExSub = false;
                                for (size_t ki = 0; ki < g.nodes[rNode].neighbors.size(); ++ki) {
                                    int nb = g.nodes[rNode].neighbors[ki];
                                    if (!ringNodes.count(nb) && g.nodes[nb].atomicNumber > 1 && g.nodes[rNode].bondOrders[ki] == 1) {
                                        hasExSub = true;
                                        break;
                                    }
                                }
                                if (g.nodes[rNode].totalH >= 1) {
                                    satNLocs.push_back(ii + 1);
                                    nhLocs.push_back(ii + 1);
                                } else if (hasExSub || g.nodes[rNode].neighbors.size() >= 3) {
                                    satNLocs.push_back(ii + 1);
                                }
                            }
                        }
                        if (exoOxoLocs.size() == 1 && satNLocs.size() == 2) {
                            int ihLoc = !nhLocs.empty() ? nhLocs.front() : satNLocs.front();
                            int otherSatN = (satNLocs[0] == ihLoc) ? satNLocs[1] : satNLocs[0];
                            std::vector<int> dhLocs = {otherSatN, exoOxoLocs[0]};
                            std::sort(dhLocs.begin(), dhLocs.end());
                            cs.indicatedH = ihLoc;
                            cs.hydroLocants = dhLocs;
                            cs.hwNameRoot = QString("%1,%2-dihydro-%3H-").arg(dhLocs[0]).arg(dhLocs[1]).arg(ihLoc) + bareName;
                        }
                    }
                }
            }
        } else if (rType == RingType::LARGE_HETEROCYCLE) {
            std::map<int, std::vector<int>> locantsByZ;
            for (int i = 0; i < ringSize; ++i) {
                int z = g.nodes[cand[i]].atomicNumber;
                if (z != 6) {
                    int locant = i + 1;
                    cs.heteroatomLocants.push_back(locant);
                    cs.heteroatomSeniorityAtLocants.push_back(hwSeniorityRank(z));
                    locantsByZ[z].push_back(locant);
                }
            }
            bool hasArom = false;
            std::vector<GraphBond> largeRingBonds;
            for (const auto &gb : g.bonds) {
                if (ringNodes.count(gb.u) && ringNodes.count(gb.v)) {
                    largeRingBonds.push_back(gb);
                    if (gb.order == 4) hasArom = true;
                }
            }
            if (hasArom) {
                std::vector<int> spareValence(ringSize);
                int zeroSpareCount = 0;
                for (int i = 0; i < ringSize; ++i) {
                    int z = g.nodes[cand[i]].atomicNumber;
                    if (z == 8 || z == 16 || z == 34 || z == 52) {
                        spareValence[i] = 0;
                        zeroSpareCount++;
                    } else {
                        spareValence[i] = 1;
                    }
                }
                if (zeroSpareCount > 0) {
                    int startIdx = 0;
                    while (spareValence[startIdx] != 0) startIdx++;
                    int runLength = 0;
                    for (int i = 1; i <= ringSize; ++i) {
                        int idx = (startIdx + i) % ringSize;
                        if (spareValence[idx] == 1) {
                            runLength++;
                        } else {
                            if (runLength > 0) {
                                int runStart = (idx - runLength + ringSize) % ringSize;
                                for (int k = 0; k < runLength / 2; ++k) {
                                    int dbIdx = (runStart + 2 * k) % ringSize;
                                    cs.doubleBondLocants.push_back(dbIdx + 1);
                                }
                            }
                            runLength = 0;
                        }
                    }
                } else {
                    for (int k = 0; k < ringSize / 2; ++k) {
                        cs.doubleBondLocants.push_back(1 + 2 * k);
                    }
                }
                std::sort(cs.doubleBondLocants.begin(), cs.doubleBondLocants.end());
            } else {
                for (const auto &rb : largeRingBonds) {
                    int l1 = locantMap[rb.u];
                    int l2 = locantMap[rb.v];
                    int bLoc = std::min(l1, l2);
                    if ((l1 == 1 && l2 == ringSize) || (l1 == ringSize && l2 == 1)) bLoc = ringSize;
                    if (rb.order == 2) cs.doubleBondLocants.push_back(bLoc);
                    else if (rb.order == 3) cs.tripleBondLocants.push_back(bLoc);
                }
                std::sort(cs.doubleBondLocants.begin(), cs.doubleBondLocants.end());
                std::sort(cs.tripleBondLocants.begin(), cs.tripleBondLocants.end());
            }
            bool omitSingle = cs.doubleBondLocants.empty() && cs.tripleBondLocants.empty();
            QString heteroPrefix = buildSkeletalReplacementPrefix(locantsByZ, omitSingle);
            QString rootStr = heteroPrefix + parentNameRoot;
            const auto &dbLocs = cs.doubleBondLocants;
            const auto &tbLocs = cs.tripleBondLocants;
            if (dbLocs.empty() && tbLocs.empty()) {
                rootStr += "ane";
            } else if (!dbLocs.empty() && tbLocs.empty()) {
                if (dbLocs.size() == 1) {
                    rootStr += QString("-%1-ene").arg(dbLocs[0]);
                } else {
                    rootStr += "a";
                    QStringList lStrs;
                    for (int l : dbLocs) lStrs.append(QString::number(l));
                    rootStr += QString("-%1-%2ene").arg(lStrs.join(","), multiPrefix(static_cast<int>(dbLocs.size())));
                }
            } else if (dbLocs.empty() && !tbLocs.empty()) {
                if (tbLocs.size() == 1) {
                    rootStr += QString("-%1-yne").arg(tbLocs[0]);
                } else {
                    rootStr += "a";
                    QStringList lStrs;
                    for (int l : tbLocs) lStrs.append(QString::number(l));
                    rootStr += QString("-%1-%2yne").arg(lStrs.join(","), multiPrefix(static_cast<int>(tbLocs.size())));
                }
            } else {
                QStringList dStrs, tStrs;
                for (int l : dbLocs) dStrs.append(QString::number(l));
                for (int l : tbLocs) tStrs.append(QString::number(l));
                if (dbLocs.size() > 1) rootStr += "a";
                QString dPart = (dbLocs.size() > 1) ? QString("%1-%2en").arg(dStrs.join(","), multiPrefix(static_cast<int>(dbLocs.size()))) : QString("%1-en").arg(dStrs[0]);
                QString tPart = (tbLocs.size() > 1) ? QString("%1-%2yn").arg(tStrs.join(","), multiPrefix(static_cast<int>(tbLocs.size()))) : QString("%1-yn").arg(tStrs[0]);
                rootStr += QString("-%1-%2e").arg(dPart, tPart);
            }
            cs.hwNameRoot = rootStr;
        } else if (rType == RingType::CYCLOALKENE) {
            for (const auto &gb : g.bonds) {
                if (gb.order == 2 && ringNodes.count(gb.u) && ringNodes.count(gb.v)) {
                    int l1 = locantMap[gb.u];
                    int l2 = locantMap[gb.v];
                    int bLoc = std::min(l1, l2);
                    if ((l1 == 1 && l2 == ringSize) || (l1 == ringSize && l2 == 1)) bLoc = ringSize;
                    cs.doubleBondLocants.push_back(bLoc);
                }
            }
            std::sort(cs.doubleBondLocants.begin(), cs.doubleBondLocants.end());
        }

        for (int i = 0; i < ringSize; ++i) {
            int rNode = cand[i];
            int locant = i + 1;

            for (size_t j = 0; j < g.nodes[rNode].neighbors.size(); ++j) {
                int nei = g.nodes[rNode].neighbors[j];
                if (ringNodes.count(nei)) continue;
                if (rNode == attachmentNode && nei == parentLinkNode) continue;

                std::pair<int, int> edgeKey{rNode, nei};
                auto cacheIt = subEdgeCache.find(edgeKey);
                QString subName;
                bool thisOutErr = false;
                if (cacheIt != subEdgeCache.end()) {
                    subName = cacheIt->second.name;
                    thisOutErr = cacheIt->second.err;
                } else {
                    std::set<int> substForbidden = combinedForbidden;
                    substForbidden.insert(ringNodes.begin(), ringNodes.end());
                    if (parentLinkNode >= 0) substForbidden.insert(parentLinkNode);
                    std::function<void()> noEnsureStereo;
                    SubstituentContext ringSubCtx{
                        g, mol, allIndependentRings, chalc,
                        localCarbonSulfonamide, localCarbonSulfinamide,
                        stereoByGraphId, noEnsureStereo, handledBranchStereoIds,
                        &branchBondStereo, handledBranchBonds, &ringNodes, &thisOutErr, false
                    };
                    subName = nameSubstituentSubtree(nei, rNode, substForbidden, ringSubCtx);
                    subEdgeCache[edgeKey] = {subName, thisOutErr};
                }
                if (thisOutErr && outErr) *outErr = true;

                if (subName.isEmpty()) { candValid = false; break; }
                cs.sortedSubLocants.push_back(locant);
                cs.namedSubstituents.push_back({subName, locant});
            }
            if (!candValid) break;
        }

        if (candValid) {
            std::sort(cs.sortedSubLocants.begin(), cs.sortedSubLocants.end());
            cs.ringChain = cand;
            st.validScores.push_back(cs);
        }
    }
    return !st.validScores.empty();
}

} // namespace iupac_core
