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

bool iupacDiscoverRingSystemSub(const RingSystemAsSubQuery &q, RingSystemSubWorkState &st) {
    const Graph &g = q.g;
    int mol = q.mol;
    const std::set<int> &ringSystemNodes = q.ringSystemNodes;
    const std::vector<std::set<int>> &allIndependentRings = q.allIndependentRings;
    const std::set<int> &forbiddenNodes = q.forbiddenNodes;
    const std::map<int, QChar> &stereoByGraphId = q.stereoByGraphId;
    int parentIdx = q.parentIdx;
    const std::map<int, int> &carbonSulfonamide = q.carbonSulfonamide;
    const std::map<int, int> &carbonSulfinamide = q.carbonSulfinamide;
    const std::function<void()> &ensureStereoFn = q.ensureStereoFn;
    std::set<int> *handledBranchStereoIds = q.handledBranchStereoIds;
    const std::map<std::pair<int, int>, QChar> &branchBondStereo = q.branchBondStereo;
    std::set<std::pair<int, int>> *handledBranchBonds = q.handledBranchBonds;
    // Step 1: Classify the ring system and try each mechanism

    // Build indigoToGraphIdx map locally from g.nodes -- no Indigo API call
    // needed, every GraphNode already remembers its own originating index.
    std::map<int, int> &indigoToGraphIdx = st.indigoToGraphIdx;
    for (const auto &node : g.nodes) {
        indigoToGraphIdx[node.indigoIdx] = node.id;
    }

    // ringSystemNodes is only the SINGLE ring directly containing rootAtom
    // (nameBranchGraph's own rNodes loop variable) -- counting which rings
    // in allIndependentRings merely OVERLAP that one ring undercounts any
    // fused system beyond 2 rings, since a 3rd ring fused only to the 2nd
    // (not directly to the 1st) would never overlap ringSystemNodes at all.
    // Walk the real ortho-fusion adjacency (two rings sharing exactly 2
    // atoms, same convention namePhase31BenzoFusion/nameLinearChainFusion/
    // nameBranchingFusion all use for their own shared[i][j]==2 check) via
    // BFS from whichever ring in allIndependentRings IS ringSystemNodes, to
    // find every ring in the transitively-connected fused system.
    int &startRingIdx = st.startRingIdx;
    for (size_t i = 0; i < allIndependentRings.size(); ++i) {
        if (allIndependentRings[i] == ringSystemNodes) { startRingIdx = static_cast<int>(i); break; }
    }
    std::set<int> &fusedSystemRingIdx = st.fusedSystemRingIdx;
    if (startRingIdx != -1) {
        std::vector<int> queue{startRingIdx};
        fusedSystemRingIdx.insert(startRingIdx);
        size_t head = 0;
        while (head < queue.size()) {
            int cur = queue[head++];
            const auto &curRing = allIndependentRings[cur];
            for (size_t j = 0; j < allIndependentRings.size(); ++j) {
                if (fusedSystemRingIdx.count(static_cast<int>(j))) continue;
                int shared = 0;
                for (int n : curRing) if (allIndependentRings[j].count(n)) shared++;
                if (shared == 2) {
                    fusedSystemRingIdx.insert(static_cast<int>(j));
                    queue.push_back(static_cast<int>(j));
                }
            }
        }
    }
    int &ringCount = st.ringCount;
    ringCount = fusedSystemRingIdx.empty() ? 1 : static_cast<int>(fusedSystemRingIdx.size());

    // Spiro-as-substituent discovery: the BFS above only follows ortho-fusion
    // (shared==2) edges, so it finds nothing when rootAtom's ring is instead
    // joined to exactly one other ring via a single spiro atom (shared==1).
    // Detect that specific shape here -- exactly 2 rings, sharing exactly 1
    // atom, with no other ring overlapping either (computeSpiroNumbering's
    // own contract is monospiro only; reject rather than guess at anything
    // wider, same discipline as the ortho-fusion path's own scope cuts).
    std::set<int> &spiroSystemRingIdx = st.spiroSystemRingIdx;
    if (fusedSystemRingIdx.size() == 1 && startRingIdx != -1) {
        std::vector<int> sQueue{startRingIdx};
        spiroSystemRingIdx.insert(startRingIdx);
        size_t sHead = 0;
        bool allSingleAtomJunctions = true;
        while (sHead < sQueue.size()) {
            int cur = sQueue[sHead++];
            const auto &curRing = allIndependentRings[cur];
            for (size_t j = 0; j < allIndependentRings.size(); ++j) {
                if (spiroSystemRingIdx.count(static_cast<int>(j))) continue;
                int shared = 0;
                for (int n : curRing) if (allIndependentRings[j].count(n)) shared++;
                if (shared == 1) {
                    spiroSystemRingIdx.insert(static_cast<int>(j));
                    sQueue.push_back(static_cast<int>(j));
                } else if (shared > 1) {
                    allSingleAtomJunctions = false;
                }
            }
        }
        if (!allSingleAtomJunctions || spiroSystemRingIdx.size() < 2 || spiroSystemRingIdx.size() > 10) {
            spiroSystemRingIdx.clear();
        } else if (spiroSystemRingIdx.size() >= 3) {
            const int K = static_cast<int>(spiroSystemRingIdx.size());
            std::vector<int> spRings(spiroSystemRingIdx.begin(), spiroSystemRingIdx.end());
            std::set<int> spUnion;
            for (int ri : spRings) spUnion.insert(allIndependentRings[ri].begin(), allIndependentRings[ri].end());
            bool isLinearSpiro = true;
            for (int n : spUnion) {
                if (forbiddenNodes.count(n)) { isLinearSpiro = false; break; }
            }
            std::vector<std::vector<int>> spAdj(K);
            std::set<int> spAtoms;
            for (int i = 0; i < K && isLinearSpiro; ++i) {
                for (int j = i + 1; j < K; ++j) {
                    std::vector<int> sh;
                    for (int n : allIndependentRings[spRings[i]]) {
                        if (allIndependentRings[spRings[j]].count(n)) sh.push_back(n);
                    }
                    if (sh.size() > 1) { isLinearSpiro = false; break; }
                    if (sh.size() == 1) {
                        spAdj[i].push_back(j);
                        spAdj[j].push_back(i);
                        spAtoms.insert(sh[0]);
                    }
                }
            }
            if (isLinearSpiro) {
                int termCnt = 0;
                for (int i = 0; i < K; ++i) {
                    if (spAdj[i].size() == 1) ++termCnt;
                    else if (spAdj[i].size() != 2) { isLinearSpiro = false; break; }
                }
                if (termCnt != 2 || static_cast<int>(spAtoms.size()) != K - 1) isLinearSpiro = false;
            }
            if (isLinearSpiro) {
                for (int n : spUnion) {
                    int deg = 0;
                    for (int nei : g.nodes[n].neighbors) if (spUnion.count(nei)) ++deg;
                    if (deg != (spAtoms.count(n) ? 4 : 2)) { isLinearSpiro = false; break; }
                }
            }
            if (!isLinearSpiro) spiroSystemRingIdx.clear();
        }
    }
    // Von Baeyer 2-ring bicyclic discovery: find all rings connected to startRingIdx
    // sharing >= 2 atoms (covers both bridged shared>=3 and saturated ortho-fused shared==2).
    std::set<int> &bicycloSystemRingIdx = st.bicycloSystemRingIdx;
    if (startRingIdx != -1) {
        std::vector<int> bQueue{startRingIdx};
        bicycloSystemRingIdx.insert(startRingIdx);
        size_t bHead = 0;
        while (bHead < bQueue.size()) {
            int cur = bQueue[bHead++];
            const auto &curRing = allIndependentRings[cur];
            for (size_t j = 0; j < allIndependentRings.size(); ++j) {
                if (bicycloSystemRingIdx.count(static_cast<int>(j))) continue;
                int shared = 0;
                for (int n : curRing) if (allIndependentRings[j].count(n)) shared++;
                if (shared >= 2) {
                    bicycloSystemRingIdx.insert(static_cast<int>(j));
                    bQueue.push_back(static_cast<int>(j));
                }
            }
        }
        if (bicycloSystemRingIdx.size() != 2) {
            bicycloSystemRingIdx.clear();
        }
    }

    // Retained cage discovery (adamantane 10-node / 3-ring, cubane 8-node / 5-ring)
    std::set<int> &cageSystemRingIdx = st.cageSystemRingIdx;
    std::set<int> &cageSystemNodes = st.cageSystemNodes;
    if (startRingIdx != -1) {
        std::vector<int> cQueue{startRingIdx};
        cageSystemRingIdx.insert(startRingIdx);
        size_t cHead = 0;
        while (cHead < cQueue.size()) {
            int cur = cQueue[cHead++];
            const auto &curRing = allIndependentRings[cur];
            for (size_t j = 0; j < allIndependentRings.size(); ++j) {
                if (cageSystemRingIdx.count(static_cast<int>(j))) continue;
                int shared = 0;
                for (int n : curRing) if (allIndependentRings[j].count(n)) shared++;
                if (shared >= 2) {
                    cageSystemRingIdx.insert(static_cast<int>(j));
                    cQueue.push_back(static_cast<int>(j));
                }
            }
        }
        for (int idx : cageSystemRingIdx) {
            cageSystemNodes.insert(allIndependentRings[idx].begin(), allIndependentRings[idx].end());
        }
    }
    bool &isRetainedCage = st.isRetainedCage;
    isRetainedCage = ((cageSystemRingIdx.size() == 3 && cageSystemNodes.size() == 10) ||
                      (cageSystemRingIdx.size() == 5 && cageSystemNodes.size() == 8));
    bool &isBridgedPolyCage = st.isBridgedPolyCage;
    isBridgedPolyCage = (!isRetainedCage && cageSystemRingIdx.size() >= 3 &&
                              cageSystemRingIdx.size() > fusedSystemRingIdx.size());

    // Polycyclic / mono+poly spiro discovery: e.g. steroid-fused dioxolane
    // joined at one spiro atom to cyclopentane (AMCINONIDE) or ansa/fused
    // bicycle spiro-joined to piperidine (RIFABUTIN).
    int &polySpiroAtom = st.polySpiroAtom;
    std::vector<int> &polySpiroRingsA = st.polySpiroRingsA;
    std::vector<int> &polySpiroRingsB = st.polySpiroRingsB;
    std::set<int> &polySpiroNodesA = st.polySpiroNodesA;
    std::set<int> &polySpiroNodesB = st.polySpiroNodesB;
    bool startRingForbidden = (startRingIdx == -1);
    if (startRingIdx != -1) {
        for (int n : allIndependentRings[startRingIdx]) {
            if (forbiddenNodes.count(n)) { startRingForbidden = true; break; }
        }
    }
    if (!startRingForbidden && spiroSystemRingIdx.empty()) {
        std::set<int> allCompRingSet{startRingIdx};
        std::vector<int> allCompQueue{startRingIdx};
        bool hitForbidden = false;
        for (size_t qh = 0; qh < allCompQueue.size() && !hitForbidden; ++qh) {
            int cur = allCompQueue[qh];
            for (size_t j = 0; j < allIndependentRings.size(); ++j) {
                if (allCompRingSet.count(static_cast<int>(j))) continue;
                bool sharesAny = false;
                for (int n : allIndependentRings[cur]) {
                    if (allIndependentRings[j].count(n)) { sharesAny = true; break; }
                }
                if (sharesAny) {
                    for (int n : allIndependentRings[j]) {
                        if (forbiddenNodes.count(n)) { hitForbidden = true; break; }
                    }
                    if (hitForbidden) { allCompRingSet.clear(); break; }
                    allCompRingSet.insert(static_cast<int>(j));
                    allCompQueue.push_back(static_cast<int>(j));
                }
            }
        }
        if (allCompRingSet.size() >= 3) {
            std::vector<int> allCompRings(allCompRingSet.begin(), allCompRingSet.end());
            std::set<int> candSpiroAtoms;
            for (size_t i = 0; i < allCompRings.size(); ++i) {
                for (size_t j = i + 1; j < allCompRings.size(); ++j) {
                    std::vector<int> shared;
                    for (int n : allIndependentRings[allCompRings[i]]) {
                        if (allIndependentRings[allCompRings[j]].count(n)) shared.push_back(n);
                    }
                    if (shared.size() == 1) candSpiroAtoms.insert(shared[0]);
                }
            }
            for (int candS : candSpiroAtoms) {
                std::set<int> sideASet{allCompRings[0]};
                std::vector<int> sideAQ{allCompRings[0]};
                for (size_t ah = 0; ah < sideAQ.size(); ++ah) {
                    int cur = sideAQ[ah];
                    for (int ri : allCompRings) {
                        if (sideASet.count(ri)) continue;
                        std::vector<int> sh;
                        for (int n : allIndependentRings[cur]) {
                            if (allIndependentRings[ri].count(n)) sh.push_back(n);
                        }
                        if (!sh.empty() && !(sh.size() == 1 && sh[0] == candS)) {
                            sideASet.insert(ri);
                            sideAQ.push_back(ri);
                        }
                    }
                }
                if (sideASet.size() == allCompRings.size()) continue;
                std::vector<int> sideBList;
                for (int ri : allCompRings) if (!sideASet.count(ri)) sideBList.push_back(ri);
                std::set<int> nA, nB;
                for (int ri : sideASet) nA.insert(allIndependentRings[ri].begin(), allIndependentRings[ri].end());
                for (int ri : sideBList) nB.insert(allIndependentRings[ri].begin(), allIndependentRings[ri].end());
                std::vector<int> interAB;
                for (int n : nA) if (nB.count(n)) interAB.push_back(n);
                if (interAB.size() != 1 || interAB[0] != candS) continue;
                std::set<int> uAB = nA;
                uAB.insert(nB.begin(), nB.end());
                bool uABHasForbidden = false;
                for (int n : uAB) {
                    if (forbiddenNodes.count(n)) { uABHasForbidden = true; break; }
                }
                if (uABHasForbidden) continue;
                int degInU = 0;
                for (int nei : g.nodes[candS].neighbors) if (uAB.count(nei)) ++degInU;
                if (degInU == 4) {
                    polySpiroAtom = candS;
                    polySpiroRingsA.assign(sideASet.begin(), sideASet.end());
                    polySpiroRingsB = std::move(sideBList);
                    polySpiroNodesA = std::move(nA);
                    polySpiroNodesB = std::move(nB);
                    break;
                }
            }
        }
    }

    std::set<int> &fullSystemNodes = st.fullSystemNodes;
    if (polySpiroAtom != -1) {
        isRetainedCage = false;
        fullSystemNodes = polySpiroNodesA;
        fullSystemNodes.insert(polySpiroNodesB.begin(), polySpiroNodesB.end());
    } else if (isBridgedPolyCage) {
        fullSystemNodes = cageSystemNodes;
        ringCount = static_cast<int>(cageSystemRingIdx.size());
    } else if (fusedSystemRingIdx.size() > 1) {
        for (int idx : fusedSystemRingIdx) {
            fullSystemNodes.insert(allIndependentRings[idx].begin(), allIndependentRings[idx].end());
        }
    } else if (bicycloSystemRingIdx.size() == 2) {
        for (int idx : bicycloSystemRingIdx) {
            fullSystemNodes.insert(allIndependentRings[idx].begin(), allIndependentRings[idx].end());
        }
    } else if (spiroSystemRingIdx.size() >= 2) {
        for (int idx : spiroSystemRingIdx) {
            fullSystemNodes.insert(allIndependentRings[idx].begin(), allIndependentRings[idx].end());
        }
    } else if (isRetainedCage) {
        fullSystemNodes = cageSystemNodes;
    } else {
        fullSystemNodes = ringSystemNodes;
    }
    for (int fn : fullSystemNodes) {
        if (forbiddenNodes.count(fn)) return false;
    }

    ChalcogenOxidationSets chalc = classifyChalcogenOxidationStates(g);
    std::map<int, int> localCarbonSulfonamide = carbonSulfonamide;
    std::map<int, int> localCarbonSulfinamide = carbonSulfinamide;
    if (localCarbonSulfonamide.empty() && localCarbonSulfinamide.empty()) {
        populateCarbonSulfonamides(g, localCarbonSulfonamide, localCarbonSulfinamide, allIndependentRings);
    }
    SubstituentContext subCtx{
        g, mol, allIndependentRings, chalc,
        localCarbonSulfonamide, localCarbonSulfinamide,
        stereoByGraphId, ensureStereoFn, handledBranchStereoIds,
        &branchBondStereo, handledBranchBonds,
        &fullSystemNodes, nullptr, false
    };
    std::set<int> baseForbidden = forbiddenNodes;
    baseForbidden.insert(fullSystemNodes.begin(), fullSystemNodes.end());
    if (parentIdx >= 0) baseForbidden.insert(parentIdx);

    std::vector<std::pair<int, QString>> &extraBranches = st.extraBranches;
    for (int ringAtom : fullSystemNodes) {
        for (int nei : g.nodes[ringAtom].neighbors) {
            if (g.nodes[nei].atomicNumber == 1) continue;
            if (fullSystemNodes.count(nei)) continue;
            if (nei == parentIdx) continue;
            if (forbiddenNodes.count(nei)) return false;

            QString branchName = nameSubstituentSubtree(nei, ringAtom, baseForbidden, subCtx);
            if (branchName.isEmpty()) return false;
            extraBranches.push_back({ringAtom, branchName});
        }
    }



    std::vector<std::set<int>> &systemRingsIndigo = st.systemRingsIndigo;
    for (int idx : fusedSystemRingIdx) {
        std::set<int> indigoRing;
        for (int gIdx : allIndependentRings[idx]) {
            indigoRing.insert(g.nodes[gIdx].indigoIdx);
        }
        systemRingsIndigo.push_back(indigoRing);
    }

    thread_local int polySpiroRecDepth = 0;
    if (polySpiroAtom != -1 && polySpiroRecDepth < 2) {
        struct PolySpiroDepthGuard {
            int &d;
            explicit PolySpiroDepthGuard(int &dRef) : d(dRef) { ++d; }
            ~PolySpiroDepthGuard() { --d; }
        } depthGuard(polySpiroRecDepth);
        // reuse st.indigoToGraphIdx
        std::vector<RingSystemNameResult> candsA = resolveSpiroComponentCandidates({
            g, mol, indigoToGraphIdx, allIndependentRings, polySpiroAtom, polySpiroRingsA, polySpiroNodesA});
        std::vector<RingSystemNameResult> candsB = resolveSpiroComponentCandidates({
            g, mol, indigoToGraphIdx, allIndependentRings, polySpiroAtom, polySpiroRingsB, polySpiroNodesB});
        if (!candsA.empty() && !candsB.empty()) {
            auto splitBaseName = [](const QString &raw, QString &outHydro, QString &outIH, QString &outStem) {
                static const QRegularExpression re("^(?:((?:[0-9a-z]+,)*[0-9a-z]+)-[a-z]*hydro-?)?(?:([0-9a-z]+)H-)?(.+)$");
                auto m = re.match(raw);
                if (!m.hasMatch()) { outStem = raw; return; }
                outHydro = m.captured(1);
                outIH = m.captured(2);
                outStem = m.captured(3);
            };
            QString hydA, ihA, stemA, hydB, ihB, stemB;
            splitBaseName(candsA[0].baseName, hydA, ihA, stemA);
            splitBaseName(candsB[0].baseName, hydB, ihB, stemB);
            bool isIdenticalSpirobi = (polySpiroRingsA.size() >= 2 && polySpiroRingsB.size() >= 2 &&
                                       !stemA.isEmpty() && stemA == stemB && hydA == hydB);
            auto trySpiroPair = [&](const std::vector<RingSystemNameResult> &list1, const std::set<int> &n1,
                                    const QString &h1, const QString &ih1, const QString &s1,
                                    const std::vector<RingSystemNameResult> &list2, const std::set<int> &n2,
                                    const QString &h2, const QString &ih2, const QString &s2) {
                for (const auto &ca : list1) {
                    if (!ca.locantMap.count(polySpiroAtom)) continue;
                    QString l1 = ca.locantMap.at(polySpiroAtom);
                    if (!isValidPeripheralLocantToken(l1)) continue;
                    for (const auto &cb : list2) {
                        if (!cb.locantMap.count(polySpiroAtom)) continue;
                        QString l2 = cb.locantMap.at(polySpiroAtom);
                        if (!isValidPeripheralLocantToken(l2)) continue;
                        QString effIH;
                        bool needIH1 = !ih1.isEmpty() && ih1 != l1;
                        bool needIH2 = !ih2.isEmpty() && ih2 != l2;
                        if (needIH1 && needIH2) effIH = ih1 + "H," + ih2 + "'H-";
                        else if (needIH1) effIH = ih1 + "H-";
                        else if (needIH2) effIH = ih2 + "'H-";

                        QString effHydro;
                        if (!h1.isEmpty() || !h2.isEmpty()) {
                            std::vector<QString> hToks;
                            if (!h1.isEmpty()) for (const auto &t : h1.split(',', Qt::SkipEmptyParts)) hToks.push_back(t);
                            if (!h2.isEmpty()) for (const auto &t : h2.split(',', Qt::SkipEmptyParts)) hToks.push_back(t + "'");
                            std::sort(hToks.begin(), hToks.end(), locantLess);
                            QStringList hq; for (const auto &t : hToks) hq.append(t);
                            QString hydroTrail = (isIdenticalSpirobi || !effIH.isEmpty()) ? "-" : "";
                            effHydro = hq.join(",") + "-" + multiPrefix(static_cast<int>(hq.size())) + "hydro" + hydroTrail;
                        }
                        QString core = isIdenticalSpirobi
                            ? QString("%1%2%3,%4'-spirobi[%5]").arg(effHydro, effIH, l1, l2, s1)
                            : QString("%1%2spiro[%3-%4,%5'-%6]").arg(effHydro, effIH, s1, l1, l2, s2);
                        std::map<int, QString> mergedLoc;
                        for (const auto &kv : ca.locantMap) {
                            if (n1.count(kv.first)) mergedLoc[kv.first] = kv.second;
                        }
                        for (const auto &kv : cb.locantMap) {
                            if (n2.count(kv.first) && kv.first != polySpiroAtom) {
                                mergedLoc[kv.first] = kv.second + "'";
                            }
                        }
                        if (mergedLoc.size() == fullSystemNodes.size()) {
                            st.candidates.push_back(RingSystemNameResult{true, "", core, std::move(mergedLoc)});
                        }
                    }
                }
            };
            if (isIdenticalSpirobi) {
                trySpiroPair(candsA, polySpiroNodesA, hydA, ihA, stemA, candsB, polySpiroNodesB, hydB, ihB, stemB);
                trySpiroPair(candsB, polySpiroNodesB, hydB, ihB, stemB, candsA, polySpiroNodesA, hydA, ihA, stemA);
            } else {
                bool aFirst = (alphabetizationKey(stemA).toLower() <= alphabetizationKey(stemB).toLower());
                if (aFirst) {
                    trySpiroPair(candsA, polySpiroNodesA, hydA, ihA, stemA, candsB, polySpiroNodesB, hydB, ihB, stemB);
                } else {
                    trySpiroPair(candsB, polySpiroNodesB, hydB, ihB, stemB, candsA, polySpiroNodesA, hydA, ihA, stemA);
                }
            }
        }
    }
    return true;
}

} // namespace iupac_core
