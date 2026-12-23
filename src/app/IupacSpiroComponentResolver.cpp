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

bool isValidPeripheralLocantToken(const QString &s) {
    if (s.isEmpty() || !s[0].isDigit()) return false;
    int i = 0;
    while (i < s.size() && s[i].isDigit()) ++i;
    if (i == s.size()) return true;
    return (i + 1 == s.size() && s[i].isLower());
}

std::vector<RingSystemNameResult> iupacResolveSpiroComponentCandidatesImpl(const SpiroCompResolveQuery &q) {
    const Graph &g = q.g;
    int mol = q.mol;
    const std::map<int, int> &indigoToGraphIdx = q.indigoToGraphIdx;
    const std::vector<std::set<int>> &allSSSRRings = q.allSSSRRings;
    int spiroAtom = q.spiroAtom;
    const std::vector<int> &compRings = q.compRings;
    const std::set<int> &compNodes = q.compNodes;
    std::vector<RingSystemNameResult> outCands;
    std::map<int, int> graphToIndigo;
    for (const auto &kv : indigoToGraphIdx) graphToIndigo[kv.second] = kv.first;

    if (compRings.size() == 1) {
        for (int a : compNodes) {
            if (a == spiroAtom) continue;
            int d = 0;
            for (int nei : g.nodes[a].neighbors) if (compNodes.count(nei)) d++;
            if (d != 2) return outCands;
        }
        std::vector<int> monoCycle;
        int cur = spiroAtom, prev = -1;
        do {
            monoCycle.push_back(cur);
            int nxt = -1;
            for (int nei : g.nodes[cur].neighbors) {
                if (compNodes.count(nei) && nei != prev) { nxt = nei; break; }
            }
            prev = cur; cur = nxt;
        } while (cur != -1 && cur != spiroAtom && monoCycle.size() <= compNodes.size());
        if (monoCycle.size() != compNodes.size()) return outCands;

        bool monoArom = false;
        for (const auto &gb : g.bonds) {
            if (compNodes.count(gb.u) && compNodes.count(gb.v) && gb.order == 4) { monoArom = true; break; }
        }
        std::vector<int> monoHetero;
        for (int n : compNodes) if (g.nodes[n].atomicNumber != 6) monoHetero.push_back(n);
        int mSize = static_cast<int>(monoCycle.size());

        if (!monoArom && monoHetero.empty()) {
            QString root = "cyclo" + chainRoot(mSize);
            std::vector<std::pair<int, int>> dbs, tbs;
            for (const auto &gb : g.bonds) {
                if (compNodes.count(gb.u) && compNodes.count(gb.v)) {
                    if (gb.order == 2) dbs.push_back({gb.u, gb.v});
                    else if (gb.order == 3) tbs.push_back({gb.u, gb.v});
                }
            }
            if (dbs.empty() && tbs.empty()) {
                QString monoName = root + "ane";
                for (int dir = 0; dir < 2; ++dir) {
                    std::map<int, QString> lm;
                    for (int i = 0; i < mSize; ++i) {
                        int idx = (dir == 0) ? i : ((mSize - i) % mSize);
                        lm[monoCycle[idx]] = QString::number(i + 1);
                    }
                    outCands.push_back(RingSystemNameResult{true, "", monoName, std::move(lm)});
                }
            } else if (tbs.empty()) {
                std::vector<std::pair<std::vector<int>, std::map<int, QString>>> dbCands;
                for (int dir = 0; dir < 2; ++dir) {
                    std::map<int, int> lm;
                    for (int i = 0; i < mSize; ++i) {
                        int idx = (dir == 0) ? i : ((mSize - i) % mSize);
                        lm[monoCycle[idx]] = i + 1;
                    }
                    std::vector<int> dLocs;
                    bool wrapOk = true;
                    for (const auto &b : dbs) {
                        int l1 = std::min(lm[b.first], lm[b.second]);
                        int l2 = std::max(lm[b.first], lm[b.second]);
                        if (l2 - l1 == 1) dLocs.push_back(l1);
                        else wrapOk = false;
                    }
                    if (!wrapOk) continue;
                    std::sort(dLocs.begin(), dLocs.end());
                    std::map<int, QString> slm;
                    for (const auto &kv : lm) slm[kv.first] = QString::number(kv.second);
                    dbCands.push_back({dLocs, std::move(slm)});
                }
                if (!dbCands.empty()) {
                    auto bestDb = std::min_element(dbCands.begin(), dbCands.end(),
                        [](const auto &a, const auto &b) { return a.first < b.first; });
                    const auto &dLocs = bestDb->first;
                    QStringList ls; for (int l : dLocs) ls.append(QString::number(l));
                    QString monoName = (dLocs.size() == 1)
                        ? (root + "-" + ls[0] + "-ene")
                        : (root + "a-" + ls.join(",") + "-" + multiPrefix(static_cast<int>(dLocs.size())) + "ene");
                    for (const auto &c : dbCands) {
                        if (c.first == dLocs) outCands.push_back(RingSystemNameResult{true, "", monoName, c.second});
                    }
                }
            }
        } else if (!monoHetero.empty()) {
            RingType mType;
            QString mRoot, mErr;
            MonocyclicHeteroOptions mhOpts;
            mhOpts.allowSaturated = true;
            if (classifyMonocyclicHeteroRing(g, monoHetero, mSize, monoCycle, mType, mRoot, mErr, mhOpts)) {
                bool allSingleMono = true;
                for (const auto &gb : g.bonds) {
                    if (compNodes.count(gb.u) && compNodes.count(gb.v) && gb.order != 1) {
                        allSingleMono = false;
                        break;
                    }
                }
                QString monoName = (mType == RingType::GENERAL_HETEROCYCLE)
                    ? buildCanonicalGeneralHeterocycleName(g, monoCycle, monoHetero, allSingleMono)
                    : mRoot;
                if (monoHetero.size() == 1 && monoName.startsWith("1-")) {
                    monoName = monoName.mid(2);
                }
                using KeyT = std::pair<std::vector<int>, std::vector<std::pair<int, int>>>;
                std::vector<std::pair<KeyT, std::map<int, QString>>> allRot;
                for (int st = 0; st < mSize; ++st) {
                    if (g.nodes[monoCycle[st]].atomicNumber == 6) continue;
                    for (int dir = 0; dir < 2; ++dir) {
                        std::map<int, QString> lm;
                        std::vector<int> hLocs;
                        std::vector<std::pair<int, int>> senLocs;
                        for (int i = 0; i < mSize; ++i) {
                            int idx = (dir == 0) ? ((st + i) % mSize) : ((st - i + mSize) % mSize);
                            int at = monoCycle[idx];
                            lm[at] = QString::number(i + 1);
                            int z = g.nodes[at].atomicNumber;
                            if (z != 6) {
                                hLocs.push_back(i + 1);
                                senLocs.push_back({hwSeniorityRank(z), i + 1});
                            }
                        }
                        std::sort(senLocs.begin(), senLocs.end());
                        allRot.push_back({{hLocs, senLocs}, std::move(lm)});
                    }
                }
                if (!allRot.empty()) {
                    auto bestKey = std::min_element(allRot.begin(), allRot.end(),
                        [](const auto &a, const auto &b) { return a.first < b.first; })->first;
                    for (const auto &r : allRot) {
                        if (r.first == bestKey) outCands.push_back(RingSystemNameResult{true, "", monoName, r.second});
                    }
                }
            }
        }
        return outCands;
    }

    std::vector<std::set<int>> indRings;
    for (int ri : compRings) {
        std::set<int> ir;
        for (int n : allSSSRRings[ri]) if (graphToIndigo.count(n)) ir.insert(graphToIndigo[n]);
        indRings.push_back(std::move(ir));
    }
    std::vector<RingSystemNameResult> retSymCands;
    if (auto retRes = tryRetainedBaseDecomposition(mol, &indRings, &retSymCands)) {
        if (retSymCands.empty()) retSymCands.push_back(*retRes);
        for (const auto &rc : retSymCands) {
            RingSystemNameResult mapped;
            mapped.success = rc.success;
            mapped.baseName = rc.baseName;
            for (const auto &kv : rc.locantMap) {
                if (indigoToGraphIdx.count(kv.first)) mapped.locantMap[indigoToGraphIdx.at(kv.first)] = kv.second;
            }
            if (mapped.locantMap.size() == compNodes.size()) outCands.push_back(std::move(mapped));
        }
        if (!outCands.empty()) return outCands;
    }

    if (compRings.size() == 2) {
        RingSystemNameResult p31 = namePhase31BenzoFusion(g, mol, indigoToGraphIdx, 2, &indRings);
        if (p31.success && p31.locantMap.size() == compNodes.size()) {
            outCands.push_back(std::move(p31));
            return outCands;
        }
        TwoRingHeteroResult t2 = detectTwoRingHeteroFusion(g, mol, indigoToGraphIdx, &indRings, false);
        if (t2.matched) {
            std::set<int> compSys = t2.ring1Nodes;
            compSys.insert(t2.ring2Nodes.begin(), t2.ring2Nodes.end());
            std::set<int> subNodes;
            for (int n : compSys) {
                for (int nei : g.nodes[n].neighbors) {
                    if (!compSys.count(nei) && g.nodes[nei].atomicNumber != 1) subNodes.insert(n);
                }
            }
            std::set<int> hydroSet(t2.hydroNodes.begin(), t2.hydroNodes.end());
            PeripheralNumberingOptions pnOpts;
            pnOpts.substituentBearingNodes = subNodes;
            pnOpts.preferIndicatedHydrogenLocant = t2.needsIndicatedH;
            pnOpts.hydroLocantBearingNodes = hydroSet;
            pnOpts.mol = mol;
            std::map<int, QString> periphMap = computePeripheralNumbering(
                g, t2.ring1Nodes, t2.ring2Nodes, t2.bhA, t2.bhB, pnOpts);
            QString baseNm;
            if (!periphMap.empty() && formatTwoRingHeteroBaseName(t2, periphMap, baseNm)) {
                outCands.push_back(RingSystemNameResult{true, "", baseNm, std::move(periphMap)});
                return outCands;
            }
        }
        std::vector<Graph> bCands = buildBicyclicCandidateGraphs(g, mol, &indigoToGraphIdx, compNodes, true);
        std::optional<std::vector<std::pair<int, int>>> bestDbLocs;
        std::vector<RingSystemNameResult> bestBCands;
        for (const Graph &candG : bCands) {
            BicyclicEvalResult evalRes = evaluateBicyclicSystem(candG, compNodes, {});
            if (!evalRes.valid || evalRes.bestCands.empty()) continue;
            std::vector<RingSystemNameResult> phaseRes;
            for (const auto &c : evalRes.bestCands) {
                bool outRej = false;
                QString baseNm = buildBicyclicBaseName(candG, compNodes, evalRes, c, outRej, true);
                if (!outRej && !baseNm.isEmpty()) {
                    std::map<int, QString> lm;
                    for (const auto &kv : c.locantOf) lm[kv.first] = QString::number(kv.second);
                    phaseRes.push_back(RingSystemNameResult{true, "", baseNm, std::move(lm)});
                }
            }
            if (phaseRes.empty()) continue;
            const auto &dbLocs = evalRes.bestCands[0].doubleBondLocants;
            if (!bestDbLocs || lessDoubleBondLocants(dbLocs, *bestDbLocs)) {
                bestDbLocs = dbLocs;
                bestBCands = std::move(phaseRes);
            }
        }
        if (!bestBCands.empty()) return bestBCands;
    } else {
        auto linRes = nameLinearChainFusion({g, mol, indigoToGraphIdx, static_cast<int>(compRings.size()), -1, &indRings, {}, nullptr, true});
        if (!linRes.empty() && linRes[0].success && linRes[0].locantMap.size() == compNodes.size()) {
            return linRes;
        }
        auto brRes = nameBranchingFusion({g, mol, indigoToGraphIdx, static_cast<int>(compRings.size()), -1, &indRings, {}, nullptr, true});
        if (!brRes.empty() && brRes[0].success && brRes[0].locantMap.size() == compNodes.size()) {
            return brRes;
        }
        std::vector<Graph> polyCands = buildVonBaeyerCandidateGraphs(g, compNodes, true, true, mol, &indigoToGraphIdx, true);
        std::optional<std::vector<std::pair<int, int>>> bestDbLocs;
        std::vector<RingSystemNameResult> bestPCands;
        for (const Graph &candG : polyCands) {
            PolycyclicEvalResult evalRes = evaluatePolycyclicVonBaeyerSystem(candG, compNodes, {});
            if (!evalRes.valid || evalRes.bestCands.empty()) continue;
            std::vector<RingSystemNameResult> phaseRes;
            for (const auto &c : evalRes.bestCands) {
                bool outRej = false;
                QString baseNm = buildPolycyclicBaseName(candG, compNodes, evalRes, c, outRej);
                if (!outRej && !baseNm.isEmpty()) {
                    std::map<int, QString> lm;
                    for (const auto &kv : c.locantOf) lm[kv.first] = QString::number(kv.second);
                    phaseRes.push_back(RingSystemNameResult{true, "", baseNm, std::move(lm)});
                }
            }
            if (phaseRes.empty()) continue;
            const auto &dbLocs = evalRes.bestCands[0].doubleBondLocants;
            if (!bestDbLocs || lessDoubleBondLocants(dbLocs, *bestDbLocs)) {
                bestDbLocs = dbLocs;
                bestPCands = std::move(phaseRes);
            }
        }
        if (!bestPCands.empty()) return bestPCands;
    }
    return outCands;
}

} // namespace iupac_core
