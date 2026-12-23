#include "IupacCoreInternal.h"
#include "IupacVonBaeyerNamer.h"
#include "NameAssembly.h"
#include <algorithm>

namespace iupac_core {

std::vector<std::pair<std::pair<int, int>, QChar>> iupacCollectMacroEndoBonds(
    const FusedRuntimeEnv &env, const std::set<int> &ringUnionNodes,
    const std::map<std::pair<int, int>, QChar> &bondCIP) {
    const std::vector<std::set<int>> &allSSSRRings = env.allSSSRRings;
std::vector<std::pair<std::pair<int, int>, QChar>> endoBonds;
for (const auto &kv : bondCIP) {
    if (ringUnionNodes.count(kv.first.first) && ringUnionNodes.count(kv.first.second)) {
        bool inSmallRing = false;
        for (const auto &r : allSSSRRings) {
            if (r.size() < 8 && r.count(kv.first.first) && r.count(kv.first.second)) {
                inSmallRing = true;
                break;
            }
        }
        if (!inSmallRing) endoBonds.push_back(kv);
    }
}
return endoBonds;
    
}

bool iupacFormatVonBaeyerStereo(const VonBaeyerStereoQuery &q) {
    const std::map<int, QChar> &baseStereo = q.baseStereo;
    const std::map<int, int> &locantOf = q.locantOf;
    const std::set<int> &handledBranchStereo = q.handledBranchStereo;
    const std::vector<std::pair<std::pair<int, int>, QChar>> &macroEndoBonds = q.macroEndoBonds;
    StereoResult &outStereoRes = q.outStereoRes;
if (macroEndoBonds.empty()) {
    outStereoRes = formatStereoPrefix(baseStereo, locantOf, handledBranchStereo);
    return outStereoRes.ok;
}
std::map<int, QChar> mergedStereo = baseStereo;
for (const auto &kv : macroEndoBonds) {
    auto itU = locantOf.find(kv.first.first);
    auto itV = locantOf.find(kv.first.second);
    if (itU == locantOf.end() || itV == locantOf.end()) return false;
    int targetNode = (itU->second < itV->second) ? kv.first.first : kv.first.second;
    if (!mergedStereo.count(targetNode)) {
        mergedStereo[targetNode] = kv.second;
    }
}
outStereoRes = formatStereoPrefix(mergedStereo, locantOf, handledBranchStereo);
return outStereoRes.ok;
    
}

bool iupacTryAssemblePolycyclicVonBaeyerParent(const FusedRuntimeEnv &env, const VonBaeyerAssembleQuery &q) {
    const std::set<int> &ringUnionNodes = q.ringUnionNodes;
    const std::vector<std::pair<int, QString>> &extraSubs = q.extraSubs;
    const std::set<int> &extraSubNeighborRingsNodes = q.extraSubNeighborRingsNodes;
    IupacResult &outRes = q.outRes;
    bool allowGeneralDearomatize = q.allowAromaticOrGeneral;
    const std::set<int> &extraHandledStereo = q.extraHandledStereo;
    const std::set<std::pair<int, int>> &extraHandledBonds = q.extraHandledBonds;
    int mol = env.mol;
    const std::map<int, int> &indigoToGraphIdx = env.indigoToGraphIdx;
    const Graph &g = env.g;
    std::map<int, QChar> &stereoByGraphId = env.stereoByGraphId;
    const std::function<void()> &ensureStereo = env.ensureStereo;
    const std::function<const std::map<std::pair<int, int>, QChar> &()> &computeGraphBondCIP = env.computeGraphBondCIP;
    const std::vector<std::set<int>> &allSSSRRings = env.allSSSRRings;
    const int localMultAttachIndigoIdx = env.localMultAttachIndigoIdx;
    int *const localOutMultAttachLocant = env.localOutMultAttachLocant;
std::vector<Graph> polyCandidateGraphs = buildVonBaeyerCandidateGraphs(
    g, ringUnionNodes, true, true, mol, &indigoToGraphIdx, allowGeneralDearomatize);
if (polyCandidateGraphs.empty()) return false;

PolycyclicEvalResult evalCheck = evaluatePolycyclicVonBaeyerSystem(polyCandidateGraphs[0], ringUnionNodes, {});
if (!evalCheck.valid) return false;

AtomLocantTrialGuard locTrial(mol);
FunctionalGroupClassification fgcP = iupacClassifyFunctionalGroupsImpl(ClassifyFGQuery{env.g, env.mol, ringUnionNodes, env.allSSSRRings, env.fg});
if (fgcP.hasEarlyResult) return false;

if (iupacHasAcyclicChainSeniorGroup(env, ringUnionNodes, fgcP)) {
    ParentChoice pc = selectSeniorParent(g, ringUnionNodes, allSSSRRings, fgcP);
    if (pc.kind == SeniorParentKind::CHAIN_PARENT) {
        QString chainNm = iupacTryChainParentWithRingAndNSub(env, ringUnionNodes, fgcP);
        if (!chainNm.isEmpty()) {
            locTrial.commit();
            outRes = {true, chainNm, ""};
            return true;
        }
        return false;
    }
}

PreparedFusedContext prep = iupacPrepareFusedParentContext(env, ringUnionNodes, fgcP, extraSubNeighborRingsNodes);
if (!prep.supported) return false;

std::vector<std::pair<int, QString>> polySubs;
auto addSub = [&](int rNode, QString subName) {
    if (isSingleEnclosed(subName) && subName.startsWith("(") && subName.endsWith(")")) {
        QString inner = subName.mid(1, subName.length() - 2);
        if (!inner.isEmpty() && !inner[0].isDigit() && !inner.contains("oxo") &&
            !inner.contains('(') && !inner.contains('[') && !inner.contains('{')) {
            subName = inner;
        }
    }
    polySubs.push_back({rNode, subName});
};
for (const auto &es : extraSubs) addSub(es.first, es.second);
for (const auto &es : prep.extraSubs) addSub(es.first, es.second);

ensureStereo();
const std::map<std::pair<int, int>, QChar> bondCIP = computeGraphBondCIP();
std::set<int> handledBranchStereo = prep.handledStereoIds;
handledBranchStereo.insert(extraHandledStereo.begin(), extraHandledStereo.end());
std::set<std::pair<int, int>> handledBranchBonds = prep.handledBonds;
handledBranchBonds.insert(extraHandledBonds.begin(), extraHandledBonds.end());
for (int n : ringUnionNodes) {
    for (int nei : g.nodes[n].neighbors) {
        if (ringUnionNodes.count(nei) || g.nodes[nei].atomicNumber == 1) continue;
        if (prep.ctx.handledExocyclicNeighbors.count(nei)) continue;
        if (extraSubNeighborRingsNodes.count(nei)) continue;
        QString subName;
        if (!iupacBranchHasStereoOrCIP(BranchStereoCheckQuery{g, nei, n, ringUnionNodes, stereoByGraphId, bondCIP})) {
            subName = simpleRingSubstituentName(g, n, nei, ringUnionNodes, mol);
        }
        if (subName.isEmpty()) {
            subName = iupacNameFusedRingSubstituentImpl(FusedRingSubQuery{g, n, nei, ringUnionNodes, allSSSRRings, mol, false,
                                               stereoByGraphId, &handledBranchStereo,
                                               bondCIP, &handledBranchBonds});
        }
        if (subName.isEmpty()) {
            subName = nameBranchGraph({g, nei, n, allSSSRRings, ringUnionNodes, stereoByGraphId, &handledBranchStereo, mol, bondCIP, &handledBranchBonds});
            if (!subName.isEmpty() && iupacBranchHasStereoOrCIP(BranchStereoCheckQuery{g, nei, n, ringUnionNodes, stereoByGraphId, bondCIP, &handledBranchStereo, &handledBranchBonds})) {
                subName = spliceAcyclicBranchStereo({subName, g, nei, n, allSSSRRings, stereoByGraphId, &handledBranchStereo, bondCIP, &handledBranchBonds});
            }
        }
        if (subName.isEmpty()) return false;
        addSub(n, subName);
    }
}
for (const auto &kv : bondCIP) {
    if ((!ringUnionNodes.count(kv.first.first) || !ringUnionNodes.count(kv.first.second)) && !handledBranchBonds.count(kv.first)) {
        return false;
    }
}
auto macroEndoBonds = iupacCollectMacroEndoBonds(env, ringUnionNodes, bondCIP);

std::set<int> pNodesSet(prep.ctx.principalRingAtoms.begin(), prep.ctx.principalRingAtoms.end());
using PolyAlphaKey = std::vector<std::pair<std::pair<QString, QString>, std::vector<int>>>;
struct PolyKekCand {
    std::vector<std::pair<int, int>> dbLocs;
    PolyAlphaKey alphaKey;
    std::vector<int> esterAlphaLocs;
    QString fullName;
    std::map<int, int> locantOf;
};
auto buildPolyEsterAlphaLocs = [&](const std::map<int, int> &locOf) {
    struct KeyLoc { QString key; QString base; int loc; };
    std::vector<KeyLoc> items;
    items.reserve(prep.ctx.esterTerms.size());
    for (const auto &t : prep.ctx.esterTerms) {
        auto it = locOf.find(t.ringAtom);
        items.push_back({alphabetizationKey(t.alkylName).toLower(), t.alkylName,
                         it != locOf.end() ? it->second : 1000000});
    }
    std::sort(items.begin(), items.end(), [](const KeyLoc &a, const KeyLoc &b) {
        if (a.key != b.key) return a.key < b.key;
        if (a.base != b.base) return a.base < b.base;
        return a.loc < b.loc;
    });
    std::vector<int> out;
    out.reserve(items.size());
    for (const auto &it : items) out.push_back(it.loc);
    return out;
};
std::optional<PolyKekCand> bestPolyCand;
for (const Graph &candG : polyCandidateGraphs) {
    PolycyclicEvalResult evalRes = evaluatePolycyclicVonBaeyerSystem(candG, ringUnionNodes, polySubs, pNodesSet);
    if (!evalRes.valid || evalRes.bestCands.empty()) continue;
    for (const NumberingCand &best : evalRes.bestCands) {
        bool outRejected = false;
        QString baseName = buildPolycyclicBaseName(candG, ringUnionNodes, evalRes, best, outRejected);
        if (outRejected || baseName.isEmpty()) continue;

        if (!pNodesSet.empty() && !prep.ctx.suffixWord.isEmpty()) {
            if (best.principalLocants.size() != pNodesSet.size()) continue;
            QStringList pLocQList;
            for (int l : best.principalLocants) pLocQList.append(QString::number(l));
            if (prep.ctx.elideTerminalE && baseName.endsWith('e')) {
                baseName.chop(1);
            }
            baseName += "-" + pLocQList.join(",") + "-" + prep.ctx.suffixWord;
        }

        std::map<QString, std::vector<int>> prefixLocantsMap;
        for (const auto &ns : best.namedSubs) {
            prefixLocantsMap[ns.first].push_back(ns.second);
        }
        struct PolyPrefixGroup { QString key; QString text; };
        std::vector<PolyPrefixGroup> pGroups;
        for (auto &kv : prefixLocantsMap) {
            std::sort(kv.second.begin(), kv.second.end());
            QStringList ls;
            for (int l : kv.second) ls.append(QString::number(l));
            QString txt = joinLocantsAndSubstituent(ls, kv.first);
            pGroups.push_back({alphabetizationKey(kv.first).toLower(), txt});
        }
        for (const auto &frag : prep.ctx.nSubFragments) {
            pGroups.push_back({alphabetizationKey(frag.first).toLower(), frag.second});
        }
        std::sort(pGroups.begin(), pGroups.end(), [](const PolyPrefixGroup &a, const PolyPrefixGroup &b) {
            return a.key < b.key;
        });
        QString prefixPart;
        if (!pGroups.empty()) {
            QStringList ps;
            for (const auto &pg : pGroups) ps.append(pg.text);
            prefixPart = ps.join("-");
        }

        StereoResult stereoRes{};
        if (!iupacFormatVonBaeyerStereo(VonBaeyerStereoQuery{stereoByGraphId, best.locantOf, handledBranchStereo, macroEndoBonds, stereoRes})) continue;

        QString sep = (!prefixPart.isEmpty() && !baseName.isEmpty() && baseName[0].isDigit()) ? "-" : "";
        QString fullName = stereoRes.prefix + prefixPart + sep + baseName;
        const QString estPfx = iupacResolveFusedEsterPrefixInt(prep.ctx, best.locantOf);
        if (!estPfx.isEmpty()) {
            fullName = estPfx + " " + fullName;
        }
        PolyKekCand pk{best.doubleBondLocants, buildAlphabeticalLocantKey(best.namedSubs),
                       buildPolyEsterAlphaLocs(best.locantOf), fullName, best.locantOf};
        auto betterPoly = [](const PolyKekCand &a, const PolyKekCand &b) {
            if (a.dbLocs != b.dbLocs) return lessDoubleBondLocants(a.dbLocs, b.dbLocs);
            if (a.alphaKey != b.alphaKey) return a.alphaKey < b.alphaKey;
            if (a.esterAlphaLocs != b.esterAlphaLocs) return a.esterAlphaLocs < b.esterAlphaLocs;
            return a.fullName < b.fullName;
        };
        if (!bestPolyCand || betterPoly(pk, *bestPolyCand)) {
            bestPolyCand = std::move(pk);
        }
    }
}
if (!bestPolyCand) return false;
if (localOutMultAttachLocant && localMultAttachIndigoIdx >= 0 && indigoToGraphIdx.count(localMultAttachIndigoIdx)) {
    int multNode = indigoToGraphIdx.at(localMultAttachIndigoIdx);
    auto itM = bestPolyCand->locantOf.find(multNode);
    if (itM != bestPolyCand->locantOf.end() && itM->second > 0) {
        *localOutMultAttachLocant = itM->second;
    }
}
iupacMergeCapturedParentLocants(mol, g, bestPolyCand->locantOf);
locTrial.commit();
outRes = {true, bestPolyCand->fullName, ""};
return true;
    
}

bool iupacTryAssembleBicyclicVonBaeyerParent(const FusedRuntimeEnv &env, const VonBaeyerAssembleQuery &q) {
    const std::set<int> &ringUnionNodes = q.ringUnionNodes;
    const std::vector<std::pair<int, QString>> &extraSubs = q.extraSubs;
    const std::set<int> &extraSubNeighborRingsNodes = q.extraSubNeighborRingsNodes;
    IupacResult &outRes = q.outRes;
    bool allowAromaticRing = q.allowAromaticOrGeneral;
    bool allowUnsaturatedOrtho = q.allowUnsaturatedOrtho;
    const std::set<int> &extraHandledStereo = q.extraHandledStereo;
    const std::set<std::pair<int, int>> &extraHandledBonds = q.extraHandledBonds;
    int mol = env.mol;
    const std::map<int, int> &indigoToGraphIdx = env.indigoToGraphIdx;
    const Graph &g = env.g;
    std::map<int, QChar> &stereoByGraphId = env.stereoByGraphId;
    const std::function<void()> &ensureStereo = env.ensureStereo;
    const std::function<const std::map<std::pair<int, int>, QChar> &()> &computeGraphBondCIP = env.computeGraphBondCIP;
    const std::vector<std::set<int>> &allSSSRRings = env.allSSSRRings;
    const int localMultAttachIndigoIdx = env.localMultAttachIndigoIdx;
    int *const localOutMultAttachLocant = env.localOutMultAttachLocant;
std::vector<Graph> bicycCandidateGraphs = buildBicyclicCandidateGraphs(
    g, mol, &indigoToGraphIdx, ringUnionNodes, allowAromaticRing);
if (bicycCandidateGraphs.empty()) return false;

BicyclicEvalResult evalCheck = evaluateBicyclicSystem(bicycCandidateGraphs[0], ringUnionNodes, {});
if (!evalCheck.valid) return false;

QString rootCheck = chainRoot(evalCheck.totalCarbons);
if (rootCheck.isEmpty()) return false;

AtomLocantTrialGuard locTrial(mol);
FunctionalGroupClassification fgcB = iupacClassifyFunctionalGroupsImpl(ClassifyFGQuery{env.g, env.mol, ringUnionNodes, env.allSSSRRings, env.fg});
if (fgcB.hasEarlyResult) return false;

if (iupacHasAcyclicChainSeniorGroup(env, ringUnionNodes, fgcB)) {
    ParentChoice pc = selectSeniorParent(g, ringUnionNodes, allSSSRRings, fgcB);
    if (pc.kind == SeniorParentKind::CHAIN_PARENT) {
        QString chainNm = iupacTryChainParentWithRingAndNSub(env, ringUnionNodes, fgcB);
        if (!chainNm.isEmpty()) {
            locTrial.commit();
            outRes = {true, chainNm, ""};
            return true;
        }
        return false;
    }
}

PreparedFusedContext prep = iupacPrepareFusedParentContext(env, ringUnionNodes, fgcB, extraSubNeighborRingsNodes);
if (!prep.supported) return false;

std::vector<std::pair<int, QString>> bicycSubs;
auto addSub = [&](int rNode, QString subName) {
    if (isSingleEnclosed(subName) && subName.startsWith("(") && subName.endsWith(")")) {
        QString inner = subName.mid(1, subName.length() - 2);
        if (!inner.isEmpty() && !inner[0].isDigit() && !inner.contains("oxo") &&
            !inner.contains('(') && !inner.contains('[') && !inner.contains('{')) {
            subName = inner;
        }
    }
    bicycSubs.push_back({rNode, subName});
};
for (const auto &es : extraSubs) addSub(es.first, es.second);
for (const auto &es : prep.extraSubs) addSub(es.first, es.second);

ensureStereo();
const std::map<std::pair<int, int>, QChar> bondCIP = computeGraphBondCIP();
std::set<int> handledBranchStereo = prep.handledStereoIds;
handledBranchStereo.insert(extraHandledStereo.begin(), extraHandledStereo.end());
std::set<std::pair<int, int>> handledBranchBonds = prep.handledBonds;
handledBranchBonds.insert(extraHandledBonds.begin(), extraHandledBonds.end());
for (int n : ringUnionNodes) {
    for (size_t j = 0; j < g.nodes[n].neighbors.size(); ++j) {
        int nei = g.nodes[n].neighbors[j];
        int order = g.nodes[n].bondOrders[j];
        if (ringUnionNodes.count(nei) || g.nodes[nei].atomicNumber == 1) continue;
        if (prep.ctx.handledExocyclicNeighbors.count(nei)) continue;
        if (extraSubNeighborRingsNodes.count(nei)) continue;
        QString subName;
        if (order == 2 && g.nodes[nei].atomicNumber == 8 && g.nodes[nei].neighbors.size() == 1) {
            subName = "oxo";
        } else if (order == 2 && g.nodes[nei].atomicNumber == 16 && g.nodes[nei].neighbors.size() == 1) {
            subName = "sulfanylidene";
        } else {
            if (!iupacBranchHasStereoOrCIP(BranchStereoCheckQuery{g, nei, n, ringUnionNodes, stereoByGraphId, bondCIP})) {
                subName = simpleRingSubstituentName(g, n, nei, ringUnionNodes, mol);
            }
            if (subName.isEmpty()) {
                subName = iupacNameFusedRingSubstituentImpl(FusedRingSubQuery{g, n, nei, ringUnionNodes, allSSSRRings, mol, false,
                                                   stereoByGraphId, &handledBranchStereo,
                                                   bondCIP, &handledBranchBonds});
            }
            if (subName.isEmpty()) {
                subName = nameBranchGraph({g, nei, n, allSSSRRings, ringUnionNodes, stereoByGraphId, &handledBranchStereo, mol, bondCIP, &handledBranchBonds});
                if (!subName.isEmpty() && iupacBranchHasStereoOrCIP(BranchStereoCheckQuery{g, nei, n, ringUnionNodes, stereoByGraphId, bondCIP, &handledBranchStereo, &handledBranchBonds})) {
                    subName = spliceAcyclicBranchStereo({subName, g, nei, n, allSSSRRings, stereoByGraphId, &handledBranchStereo, bondCIP, &handledBranchBonds});
                }
            }
        }
        if (subName.isEmpty()) return false;
        addSub(n, subName);
    }
}
for (const auto &kv : bondCIP) {
    if ((!ringUnionNodes.count(kv.first.first) || !ringUnionNodes.count(kv.first.second)) && !handledBranchBonds.count(kv.first)) {
        return false;
    }
}
auto macroEndoBonds = iupacCollectMacroEndoBonds(env, ringUnionNodes, bondCIP);

std::set<int> pNodesSet(prep.ctx.principalRingAtoms.begin(), prep.ctx.principalRingAtoms.end());
using BicycAlphaKey = std::vector<std::pair<std::pair<QString, QString>, std::vector<int>>>;
struct BicycKekCand {
    std::vector<std::pair<int, int>> dbLocs;
    BicycAlphaKey alphaKey;
    std::vector<int> esterAlphaLocs;
    QString fullName;
    std::map<int, int> locantOf;
};
auto buildBicycEsterAlphaLocs = [&](const std::map<int, int> &locOf) {
    struct KeyLoc { QString key; QString base; int loc; };
    std::vector<KeyLoc> items;
    items.reserve(prep.ctx.esterTerms.size());
    for (const auto &t : prep.ctx.esterTerms) {
        auto it = locOf.find(t.ringAtom);
        items.push_back({alphabetizationKey(t.alkylName).toLower(), t.alkylName,
                         it != locOf.end() ? it->second : 1000000});
    }
    std::sort(items.begin(), items.end(), [](const KeyLoc &a, const KeyLoc &b) {
        if (a.key != b.key) return a.key < b.key;
        if (a.base != b.base) return a.base < b.base;
        return a.loc < b.loc;
    });
    std::vector<int> out;
    out.reserve(items.size());
    for (const auto &it : items) out.push_back(it.loc);
    return out;
};
std::optional<BicycKekCand> bestBicycCand;
for (const Graph &candG : bicycCandidateGraphs) {
    BicyclicEvalResult evalRes = evaluateBicyclicSystem(candG, ringUnionNodes, bicycSubs, pNodesSet);
    if (!evalRes.valid || evalRes.bestCands.empty()) continue;
    for (const NumberingCand &best : evalRes.bestCands) {
        bool outRejected = false;
        QString baseName = buildBicyclicBaseName(candG, ringUnionNodes, evalRes, best, outRejected, allowUnsaturatedOrtho);
        if (outRejected || baseName.isEmpty()) continue;

        if (!pNodesSet.empty() && !prep.ctx.suffixWord.isEmpty()) {
            if (best.principalLocants.size() != pNodesSet.size()) continue;
            QStringList pLocQList;
            for (int l : best.principalLocants) pLocQList.append(QString::number(l));
            if (prep.ctx.elideTerminalE && baseName.endsWith('e')) {
                baseName.chop(1);
            }
            baseName += "-" + pLocQList.join(",") + "-" + prep.ctx.suffixWord;
        }

        std::map<QString, std::vector<int>> prefixLocantsMap;
        for (const auto &ns : best.namedSubs) {
            prefixLocantsMap[ns.first].push_back(ns.second);
        }
        struct BicycPrefixGroup { QString key; QString text; };
        std::vector<BicycPrefixGroup> pGroups;
        for (auto &kv : prefixLocantsMap) {
            std::sort(kv.second.begin(), kv.second.end());
            QStringList ls;
            for (int l : kv.second) ls.append(QString::number(l));
            QString txt = joinLocantsAndSubstituent(ls, kv.first);
            pGroups.push_back({alphabetizationKey(kv.first).toLower(), txt});
        }
        for (const auto &frag : prep.ctx.nSubFragments) {
            pGroups.push_back({alphabetizationKey(frag.first).toLower(), frag.second});
        }
        std::sort(pGroups.begin(), pGroups.end(), [](const BicycPrefixGroup &a, const BicycPrefixGroup &b) {
            return a.key < b.key;
        });
        QString prefixPart;
        if (!pGroups.empty()) {
            QStringList ps;
            for (const auto &pg : pGroups) ps.append(pg.text);
            prefixPart = ps.join("-");
        }

        StereoResult stereoRes{};
        if (!iupacFormatVonBaeyerStereo(VonBaeyerStereoQuery{stereoByGraphId, best.locantOf, handledBranchStereo, macroEndoBonds, stereoRes})) continue;

        QString sep = (!prefixPart.isEmpty() && !baseName.isEmpty() && baseName[0].isDigit()) ? "-" : "";
        QString fullName = stereoRes.prefix + prefixPart + sep + baseName;
        const QString estPfx = iupacResolveFusedEsterPrefixInt(prep.ctx, best.locantOf);
        if (!estPfx.isEmpty()) {
            fullName = estPfx + " " + fullName;
        }
        BicycKekCand bk{best.doubleBondLocants, buildAlphabeticalLocantKey(best.namedSubs),
                        buildBicycEsterAlphaLocs(best.locantOf), fullName, best.locantOf};
        auto betterBicyc = [](const BicycKekCand &a, const BicycKekCand &b) {
            if (a.dbLocs != b.dbLocs) return lessDoubleBondLocants(a.dbLocs, b.dbLocs);
            if (a.alphaKey != b.alphaKey) return a.alphaKey < b.alphaKey;
            if (a.esterAlphaLocs != b.esterAlphaLocs) return a.esterAlphaLocs < b.esterAlphaLocs;
            return a.fullName < b.fullName;
        };
        if (!bestBicycCand || betterBicyc(bk, *bestBicycCand)) {
            bestBicycCand = std::move(bk);
        }
    }
}
if (!bestBicycCand) return false;
if (localOutMultAttachLocant && localMultAttachIndigoIdx >= 0 && indigoToGraphIdx.count(localMultAttachIndigoIdx)) {
    int multNode = indigoToGraphIdx.at(localMultAttachIndigoIdx);
    auto itM = bestBicycCand->locantOf.find(multNode);
    if (itM != bestBicycCand->locantOf.end() && itM->second > 0) {
        *localOutMultAttachLocant = itM->second;
    }
}
iupacMergeCapturedParentLocants(mol, g, bestBicycCand->locantOf);
locTrial.commit();
outRes = {true, bestBicycCand->fullName, ""};
return true;
    
}

} // namespace iupac_core
