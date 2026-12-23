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

RingAssemblyAnalysis iupacComputeRingAssemblyCandidatesImpl(const RingAssemblyQuery &q) {
    const Graph &g = q.g;
    const std::set<int> &ringNodes = q.ringNodes;
    int attachmentNode = q.attachmentNode;
    int parentLinkNode = q.parentLinkNode;
    const std::vector<std::set<int>> &allIndependentRings = q.allIndependentRings;
    const std::map<int, int> &carbonSulfonamide = q.carbonSulfonamide;
    const std::map<int, int> &carbonSulfinamide = q.carbonSulfinamide;
    int mol = q.mol;
    int otherAttachNode = q.otherAttachNode;
    int otherLinkNode = q.otherLinkNode;
    RingAssemblyAnalysis result;
    if (ringNodes.empty() || !ringNodes.count(attachmentNode)) return result;
    int ringSize = static_cast<int>(ringNodes.size());
    if (ringSize < 3 || ringSize > 10) return result;

    std::vector<int> ringCycle;
    int startNode = *ringNodes.begin();
    int current = startNode;
    int previous = -1;
    for (int step = 0; step < ringSize; ++step) {
        ringCycle.push_back(current);
        int nextNode = -1;
        for (int nei : g.nodes[current].neighbors) {
            if (ringNodes.count(nei) && nei != previous) { nextNode = nei; break; }
        }
        if (nextNode == -1) break;
        previous = current;
        current = nextNode;
    }
    if (static_cast<int>(ringCycle.size()) != ringSize) return result;
    for (int n : ringNodes) {
        int ringInternalDegree = 0;
        for (int nei : g.nodes[n].neighbors) {
            if (ringNodes.count(nei)) ringInternalDegree++;
        }
        if (ringInternalDegree != 2) return result;
    }

    std::vector<int> ringHeteroNodes;
    for (int idx : ringNodes) {
        if (g.nodes[idx].atomicNumber != 6) ringHeteroNodes.push_back(idx);
    }

    RingType rType;
    QString parentNameRoot;
    QString classErr;

    if (!ringHeteroNodes.empty()) {
        MonocyclicHeteroOptions mhOpts;
        mhOpts.allowSaturated = true;
        if (!classifyMonocyclicHeteroRing(g, ringHeteroNodes, ringSize, ringCycle, rType, parentNameRoot, classErr, mhOpts)) {
            return result;
        }
    } else {
        bool allAromatic = true;
        bool allSingle = true;
        bool hasDouble = false;
        bool hasTriple = false;
        for (const auto &gb : g.bonds) {
            if (ringNodes.count(gb.u) && ringNodes.count(gb.v)) {
                if (gb.order != 4) allAromatic = false;
                if (gb.order != 1) allSingle = false;
                if (gb.order == 2) hasDouble = true;
                if (gb.order == 3) hasTriple = true;
            }
        }
        if (hasTriple) return result;
        if (ringSize == 6 && (allAromatic || (!allSingle && !hasDouble))) {
            rType = RingType::BENZENE; parentNameRoot = "benzene";
        } else if (allSingle) {
            rType = RingType::CYCLOALKANE; parentNameRoot = "cyclo" + chainRoot(ringSize) + "ane";
        } else {
            rType = RingType::CYCLOALKENE; parentNameRoot = "cyclo" + chainRoot(ringSize);
        }
    }

    std::vector<std::vector<int>> ringCandidates;
    if (rType == RingType::FURAN || rType == RingType::THIOPHENE || rType == RingType::SELENOPHENE || rType == RingType::TELLUROPHENE || rType == RingType::PHOSPHININE || rType == RingType::PYRROLE || rType == RingType::PYRIDINE ||
        rType == RingType::PYRAN || rType == RingType::THIOPYRAN ||
        rType == RingType::PIPERIDINE || rType == RingType::PYRROLIDINE || rType == RingType::TETRAHYDROFURAN || rType == RingType::TETRAHYDROTHIOPHENE ||
        rType == RingType::AZEPINE || rType == RingType::OXEPINE ||
        rType == RingType::THIEPINE || rType == RingType::SELENEPINE ||
        rType == RingType::TELLUREPINE) {
        int hNode = ringHeteroNodes[0];
        int hIdx = -1;
        for (int i = 0; i < ringSize; ++i) {
            if (ringCycle[i] == hNode) { hIdx = i; break; }
        }
        std::vector<int> fwd(ringSize), bwd(ringSize);
        for (int i = 0; i < ringSize; ++i) {
            fwd[i] = ringCycle[(hIdx + i) % ringSize];
            bwd[i] = ringCycle[(hIdx - i + ringSize) % ringSize];
        }
        ringCandidates.push_back(fwd);
        ringCandidates.push_back(bwd);
    } else if (rType == RingType::IMIDAZOLE || rType == RingType::PYRAZOLE) {
        int hNH = pickAzolePyrrolicNitrogen(g, ringCycle, ringHeteroNodes[0], ringHeteroNodes[1]);
        int hN = (hNH == ringHeteroNodes[0]) ? ringHeteroNodes[1] : ringHeteroNodes[0];
        int hIdx = -1;
        for (int i = 0; i < ringSize; ++i) {
            if (ringCycle[i] == hNH) { hIdx = i; break; }
        }
        std::vector<int> fwd(ringSize), bwd(ringSize);
        for (int i = 0; i < ringSize; ++i) {
            fwd[i] = ringCycle[(hIdx + i) % ringSize];
            bwd[i] = ringCycle[(hIdx - i + ringSize) % ringSize];
        }
        int reqOtherIdx = (rType == RingType::IMIDAZOLE) ? 2 : 1;
        if (fwd[reqOtherIdx] == hN) ringCandidates.push_back(fwd);
        if (bwd[reqOtherIdx] == hN) ringCandidates.push_back(bwd);
    } else if (rType == RingType::PYRIMIDINE || rType == RingType::PYRIDAZINE || rType == RingType::PYRAZINE ||
               rType == RingType::PIPERAZINE || rType == RingType::MORPHOLINE || rType == RingType::THIOMORPHOLINE ||
               rType == RingType::IMIDAZOLIDINE || rType == RingType::OXAZOLIDINE || rType == RingType::THIAZOLIDINE ||
               rType == RingType::PYRAZOLIDINE || rType == RingType::ISOXAZOLIDINE || rType == RingType::ISOTHIAZOLIDINE) {
        int n1 = ringHeteroNodes[0], n2 = ringHeteroNodes[1];
        int reqOtherIdx = (rType == RingType::PYRIDAZINE || rType == RingType::PYRAZOLIDINE ||
                           rType == RingType::ISOXAZOLIDINE || rType == RingType::ISOTHIAZOLIDINE) ? 1 :
                          (rType == RingType::PYRIMIDINE || rType == RingType::IMIDAZOLIDINE ||
                           rType == RingType::OXAZOLIDINE || rType == RingType::THIAZOLIDINE) ? 2 : 3;
        std::vector<int> seeds;
        if (g.nodes[n1].atomicNumber == g.nodes[n2].atomicNumber) {
            seeds = {n1, n2};
        } else {
            seeds = {(hwSeniorityRank(g.nodes[n1].atomicNumber) < hwSeniorityRank(g.nodes[n2].atomicNumber)) ? n1 : n2};
        }
        for (int seed : seeds) {
            int otherNode = (seed == n1) ? n2 : n1;
            int idx = -1;
            for (int i = 0; i < ringSize; ++i) {
                if (ringCycle[i] == seed) { idx = i; break; }
            }
            std::vector<int> fwd(ringSize), bwd(ringSize);
            for (int i = 0; i < ringSize; ++i) {
                fwd[i] = ringCycle[(idx + i) % ringSize];
                bwd[i] = ringCycle[(idx - i + ringSize) % ringSize];
            }
            if (fwd[reqOtherIdx] == otherNode) ringCandidates.push_back(fwd);
            if (bwd[reqOtherIdx] == otherNode) ringCandidates.push_back(bwd);
        }
    } else if (rType == RingType::DIOXOLANE || rType == RingType::DITHIOLANE || rType == RingType::DIOXANE || rType == RingType::DITHIANE) {
        int n1 = ringHeteroNodes[0], n2 = ringHeteroNodes[1];
        int idx1 = -1, idx2 = -1;
        for (int i = 0; i < ringSize; ++i) {
            if (ringCycle[i] == n1) idx1 = i;
            if (ringCycle[i] == n2) idx2 = i;
        }
        int dist = std::abs(idx1 - idx2);
        int sep = std::min(dist, ringSize - dist);
        for (int seed : {n1, n2}) {
            int otherNode = (seed == n1) ? n2 : n1;
            int idx = (seed == n1) ? idx1 : idx2;
            std::vector<int> fwd(ringSize), bwd(ringSize);
            for (int i = 0; i < ringSize; ++i) {
                fwd[i] = ringCycle[(idx + i) % ringSize];
                bwd[i] = ringCycle[(idx - i + ringSize) % ringSize];
            }
            if (fwd[sep] == otherNode) ringCandidates.push_back(fwd);
            if (bwd[sep] == otherNode) ringCandidates.push_back(bwd);
        }
    } else if (rType == RingType::OXAZOLE || rType == RingType::ISOXAZOLE ||
               rType == RingType::THIAZOLE || rType == RingType::ISOTHIAZOLE ||
               rType == RingType::SELENAZOLE || rType == RingType::ISOSELENAZOLE) {
        int hOS = -1, hN = -1;
        int z0 = g.nodes[ringHeteroNodes[0]].atomicNumber;
        if (z0 == 8 || z0 == 16 || z0 == 34) {
            hOS = ringHeteroNodes[0]; hN = ringHeteroNodes[1];
        } else {
            hOS = ringHeteroNodes[1]; hN = ringHeteroNodes[0];
        }
        int hIdx = -1;
        for (int i = 0; i < ringSize; ++i) {
            if (ringCycle[i] == hOS) { hIdx = i; break; }
        }
        std::vector<int> fwd(ringSize), bwd(ringSize);
        for (int i = 0; i < ringSize; ++i) {
            fwd[i] = ringCycle[(hIdx + i) % ringSize];
            bwd[i] = ringCycle[(hIdx - i + ringSize) % ringSize];
        }
        int reqNIdx = (rType == RingType::ISOXAZOLE || rType == RingType::ISOTHIAZOLE ||
                       rType == RingType::ISOSELENAZOLE) ? 1 : 2;
        if (fwd[reqNIdx] == hN) ringCandidates.push_back(fwd);
        if (bwd[reqNIdx] == hN) ringCandidates.push_back(bwd);
    } else if (rType == RingType::GENERAL_HETEROCYCLE || rType == RingType::LARGE_HETEROCYCLE) {
        int minRank = 99;
        for (int nodeIdx : ringHeteroNodes) {
            int r = hwSeniorityRank(g.nodes[nodeIdx].atomicNumber);
            if (r < minRank) minRank = r;
        }
        std::vector<int> bestHetLocs;
        std::vector<std::vector<int>> bestByRank;
        bool haveBestHet = false;
        auto considerGenCand = [&](const std::vector<int> &gc) {
            std::vector<int> hLocs;
            std::map<int, std::vector<int>> byRank;
            for (int i = 0; i < ringSize; ++i) {
                int z = g.nodes[gc[i]].atomicNumber;
                if (z != 6) {
                    hLocs.push_back(i + 1);
                    byRank[hwSeniorityRank(z)].push_back(i + 1);
                }
            }
            std::vector<std::vector<int>> rankVec;
            for (auto &rk : byRank) rankVec.push_back(std::move(rk.second));
            if (!haveBestHet || std::tie(hLocs, rankVec) < std::tie(bestHetLocs, bestByRank)) {
                haveBestHet = true;
                bestHetLocs = std::move(hLocs);
                bestByRank = std::move(rankVec);
                ringCandidates = {gc};
            } else if (hLocs == bestHetLocs && rankVec == bestByRank) {
                ringCandidates.push_back(gc);
            }
        };
        for (int st = 0; st < ringSize; ++st) {
            int z = g.nodes[ringCycle[st]].atomicNumber;
            if (hwSeniorityRank(z) == minRank) {
                std::vector<int> fwd2(ringSize), bwd2(ringSize);
                for (int i = 0; i < ringSize; ++i) {
                    fwd2[i] = ringCycle[(st + i) % ringSize];
                    bwd2[i] = ringCycle[(st - i + ringSize) % ringSize];
                }
                considerGenCand(fwd2);
                considerGenCand(bwd2);
            }
        }
    } else {
        for (int st = 0; st < ringSize; ++st) {
            std::vector<int> fwd(ringSize), bwd(ringSize);
            for (int i = 0; i < ringSize; ++i) {
                fwd[i] = ringCycle[(st + i) % ringSize];
                bwd[i] = ringCycle[(st - i + ringSize) % ringSize];
            }
            ringCandidates.push_back(fwd);
            ringCandidates.push_back(bwd);
        }
    }

    bool ringFullySaturatedSub = true;
    for (const auto &gb : g.bonds) {
        if (ringNodes.count(gb.u) && ringNodes.count(gb.v) && gb.order != 1) { ringFullySaturatedSub = false; break; }
    }

    ChalcogenOxidationSets chalc = classifyChalcogenOxidationStates(g);
    std::map<int, int> localCarbonSulfonamide = carbonSulfonamide;
    std::map<int, int> localCarbonSulfinamide = carbonSulfinamide;
    if (localCarbonSulfonamide.empty() && localCarbonSulfinamide.empty()) {
        populateCarbonSulfonamides(g, localCarbonSulfonamide, localCarbonSulfinamide, allIndependentRings);
    }
    bool bareNameSet = false;

    for (const auto &cand : ringCandidates) {
        std::map<int, int> locantMap;
        for (int i = 0; i < ringSize; ++i) locantMap[cand[i]] = i + 1;
        int attachLocant = locantMap[attachmentNode];

        QString bareName;
        if (rType == RingType::GENERAL_HETEROCYCLE) {
            QString bn = buildGeneralHeterocycleName(g, cand, ringSize, ringFullySaturatedSub);
            if (ringFullySaturatedSub) {
                if (ringHeteroNodes.size() == 1 && bn.startsWith("1-")) bn = bn.mid(2);
            } else {
                std::vector<int> indicatedHLocants = findIndicatedHydrogenLocants(g, cand);
                if (!indicatedHLocants.empty()) {
                    QStringList hParts;
                    for (int locant : indicatedHLocants) hParts.append(QString("%1H").arg(locant));
                    bn = hParts.join(",") + "-" + bn;
                }
            }
            if (!bn.endsWith("furan") && !bn.endsWith("e")) bn += "e";
            bareName = bn;
        } else {
            bareName = parentNameRoot;
        }
        if (!bareNameSet) { result.bareParentName = bareName; bareNameSet = true; }

        std::vector<RingAssemblySub> subs;
        bool candOk = true;
        for (int i = 0; i < ringSize && candOk; ++i) {
            int rNode = cand[i];
            int locant = i + 1;
            for (size_t j = 0; j < g.nodes[rNode].neighbors.size(); ++j) {
                int nei = g.nodes[rNode].neighbors[j];
                if (ringNodes.count(nei)) continue;
                if (rNode == attachmentNode && nei == parentLinkNode) continue;
                if (rNode == otherAttachNode && nei == otherLinkNode) continue;
                bool thisOutErr = false;
                std::set<int> asmForbidden = ringNodes;
                if (parentLinkNode >= 0) asmForbidden.insert(parentLinkNode);
                if (otherLinkNode >= 0) asmForbidden.insert(otherLinkNode);
                std::map<int, QChar> emptyStereo;
                std::function<void()> noEnsureStereo;
                SubstituentContext asmSubCtx{
                    g, mol, allIndependentRings, chalc,
                    carbonSulfonamide, carbonSulfinamide,
                    emptyStereo, noEnsureStereo, nullptr,
                    nullptr, nullptr, &ringNodes, &thisOutErr, false
                };
                QString subName = nameSubstituentSubtree(nei, rNode, asmForbidden, asmSubCtx);
                if (thisOutErr) result.outErr = true;
                if (subName.isEmpty()) {
                    // Every candidate here shares the same physical ring atoms and
                    // exocyclic neighbors, so no rotation can rescue this -- bail the
                    // whole ring rather than silently dropping or mis-scoring it.
                    candOk = false;
                    break;
                }
                subs.push_back({subName, locant});
            }
        }
        if (!candOk) {
            bool savedOutErr = result.outErr;
            result = RingAssemblyAnalysis{};
            result.outErr = savedOutErr;
            return result;
        }

        RingAssemblyCandidate rc;
        rc.attachLocant = attachLocant;
        rc.substituents = subs;
        rc.bareParentName = bareName;
        for (int i = 0; i < ringSize; ++i) rc.locantOf[cand[i]] = i + 1;
        result.candidates.push_back(rc);
    }

    result.rType = rType;
    result.ok = !result.candidates.empty();
    return result;
}

} // namespace iupac_core
