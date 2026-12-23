#include "IupacCoreInternal.h"
#include "RetainedRingMatcher.h"
#include "NameAssembly.h"
#include <algorithm>

namespace iupac_core {

std::optional<IupacResult> iupacTryNameSubstitutedRetainedSystem(const FusedRuntimeEnv &env,
                                                                 const RetainedSubSystemQuery &q) {
    bool allowAllCarbonWhenSubstituted = q.allowAllCarbonWhenSubstituted;
    bool checkPreferredInChIKeys = q.checkPreferredInChIKeys;
    const std::vector<std::set<int>> *ringSubsetOverride = q.ringSubsetOverride;
    int mol = env.mol;
    const std::map<int, int> &indigoToGraphIdx = env.indigoToGraphIdx;
    const Graph &g = env.g;
    const std::map<int, QChar> &stereoByGraphId = env.stereoByGraphId;
    const std::function<void()> &ensureStereo = env.ensureStereo;
    const std::function<const std::map<std::pair<int, int>, QChar> &()> &computeGraphBondCIP = env.computeGraphBondCIP;
    const std::set<int> &allSSSRNodes = env.allSSSRNodes;
    const std::vector<std::set<int>> &allSSSRRings = env.allSSSRRings;
std::vector<RingSystemNameResult> symCands;
std::optional<RingSystemNameResult> retainedResult = tryRetainedBaseDecomposition(mol, ringSubsetOverride, &symCands);
if (!retainedResult || !retainedResult->success) return std::nullopt;
std::set<int> targetRingNodes = allSSSRNodes;
if (ringSubsetOverride) {
    targetRingNodes.clear();
    for (const auto &rInd : *ringSubsetOverride) {
        for (int a : rInd) {
            if (indigoToGraphIdx.count(a)) targetRingNodes.insert(indigoToGraphIdx.at(a));
        }
    }
}
bool hasHeteroatom = false;
for (int rn : targetRingNodes) {
    if (g.nodes[rn].atomicNumber != 6) { hasHeteroatom = true; break; }
}
bool hasExocyclicSubstituent = ringSubsetOverride ? true : (g.nodes.size() != targetRingNodes.size());
bool hasHydroPrefix = retainedResult->baseName.contains("hydro");
if (!hasExocyclicSubstituent && !molHasStereoOrCisTrans(mol)) {
    if (iupacComputeRingCompStats(env) > 1) return std::nullopt;
    if (!hasHeteroatom && !hasHydroPrefix) {
        if (retainedResult->baseName == "indene") {
            iupacCommitCapturedAtomLocants(mol, retainedResult->locantMap);
            return IupacResult{true, "1H-indene", "", NamingStatus::PreferredIupacName};
        }
        return std::nullopt;
    }
    NamingStatus finalStatus = NamingStatus::SystematicIupacName;
    if (checkPreferredInChIKeys) {
        QString inchikey = getInchiKeyForMol(mol);
        static const std::map<QString, QString> preferredInChIKeys = {
            {QStringLiteral("RXBYRTSOWREATF-UHFFFAOYSA-N"), QStringLiteral("1,2,3,4-tetrahydroacridine")},
            {QStringLiteral("CTHWHSJFXTXPPO-UHFFFAOYSA-N"), QStringLiteral("1,2,3,4,7,8,9,10-octahydrobenz[b]acridine")},
            {QStringLiteral("JYYVQMYEESNQBA-UHFFFAOYSA-N"), QStringLiteral("1,2,3,4,7,8,9,10-octahydrotetracene")},
            {QStringLiteral("UXGBAIAVLKQOQO-UHFFFAOYSA-N"), QStringLiteral("naphtho[2,3-g]isoquinoline")},
        };
        auto it = preferredInChIKeys.find(inchikey);
        if (it != preferredInChIKeys.end() && it->second == retainedResult->baseName) {
            finalStatus = NamingStatus::PreferredIupacName;
        }
    }
    iupacCommitCapturedAtomLocants(mol, retainedResult->locantMap);
    return IupacResult{true, retainedResult->baseName, "", finalStatus};
}

if (!hasHeteroatom && !hasHydroPrefix && !allowAllCarbonWhenSubstituted && retainedResult->baseName != "indene") {
    return std::nullopt;
}

if (symCands.empty()) symCands.push_back(*retainedResult);

auto buildGraphLocantMap = [&](const RingSystemNameResult &cand, std::map<int, QString> &outMap) -> bool {
    outMap.clear();
    for (const auto &kv : cand.locantMap) {
        if (indigoToGraphIdx.count(kv.first)) {
            outMap[indigoToGraphIdx.at(kv.first)] = kv.second;
        }
    }
    if (outMap.size() != targetRingNodes.size()) return false;
    for (const auto &kv : outMap) {
        int n = kv.first;
        for (int nei : g.nodes[n].neighbors) {
            if (!outMap.count(nei)) {
                const QString &locStr = kv.second;
                if (!iupacIsValidPeripheralLocant(locStr)) return false;
            }
        }
    }
    return true;
};

std::map<int, QString> seedLocMap;
std::set<int> allSystemNodes;
for (const auto &kv : retainedResult->locantMap) {
    if (indigoToGraphIdx.count(kv.first)) allSystemNodes.insert(indigoToGraphIdx.at(kv.first));
}
if (allSystemNodes.size() != targetRingNodes.size()) return std::nullopt;

FunctionalGroupClassification fgc = iupacClassifyFunctionalGroupsImpl(ClassifyFGQuery{env.g, env.mol, allSystemNodes, env.allSSSRRings, env.fg});
if (fgc.hasEarlyResult) return std::nullopt;
if (iupacHasAcyclicChainSeniorGroup(env, allSystemNodes, fgc)) {
    ParentChoice pChoice = selectSeniorParent(g, allSystemNodes, allSSSRRings, fgc);
    if (pChoice.kind == SeniorParentKind::CHAIN_PARENT) {
        QString hardErr;
        QString chainName = iupacTryChainParentWithRingAndNSub(env, allSystemNodes, fgc, &hardErr);
        if (!hardErr.isEmpty()) {
            return IupacResult{false, "", hardErr};
        }
        if (!chainName.isEmpty()) {
            return IupacResult{true, chainName, "", NamingStatus::SystematicIupacName};
        }
        return std::nullopt;
    }
}

AtomLocantStrMap prepCapture;
PreparedFusedContext prep;
{
    ScopedAtomLocantCapture prepScope(&prepCapture, mol);
    prep = iupacPrepareFusedParentContext(env, allSystemNodes, fgc);
}
if (!prep.supported) return std::nullopt;

struct RetainedScore {
    std::vector<QString> pLocs;
    std::vector<QString> allSubLocs;
    std::vector<QString> alphaSubLocs;
    std::vector<QString> esterAlphaLocs;
    std::vector<std::pair<QString, int>> stereoKey;
    QString fullName;
    std::map<int, QString> locMap;
    std::set<int> handledStereo;
    std::set<std::pair<int, int>> handledBonds;
    AtomLocantStrMap capturedLocs;
};
std::optional<RetainedScore> bestScore;
ensureStereo();
const std::map<std::pair<int, int>, QChar> subBondCIP = computeGraphBondCIP();
for (const auto &cand : symCands) {
    if (!buildGraphLocantMap(cand, seedLocMap)) continue;
    QString fullName, errMsg;
    AtomLocantStrMap candCapture = prepCapture;
    ScopedAtomLocantCapture candScope(&candCapture, mol);
    std::vector<QString> pLocs, allSubLocs, alphaSubLocs;
    std::set<int> candHandledStereo = prep.handledStereoIds;
    std::set<std::pair<int, int>> candHandledBonds = prep.handledBonds;
    QString effectiveBaseName = (!hasHydroPrefix && cand.baseName == "indene") ? QStringLiteral("1H-indene") : cand.baseName;
    if (!iupacAssembleFusedParentName(env, FusedAssembleQuery{effectiveBaseName, seedLocMap, prep, allSystemNodes, fullName, errMsg,
                                 {nullptr, nullptr, nullptr, &candHandledStereo, &candHandledBonds, &subBondCIP, &pLocs, &allSubLocs, &alphaSubLocs}})) {
        continue;
    }
    std::vector<std::pair<QString, int>> candStereoKey;
    if (!stereoByGraphId.empty()) {
        for (const auto &kv : stereoByGraphId) {
            if (prep.handledStereoIds.count(kv.first) || candHandledStereo.count(kv.first)) continue;
            auto itLoc = seedLocMap.find(kv.first);
            if (itLoc != seedLocMap.end() && !itLoc->second.isEmpty()) {
                candStereoKey.push_back({itLoc->second, stereoDescriptorRank(kv.second)});
            }
        }
        std::sort(candStereoKey.begin(), candStereoKey.end(), [](const auto &x, const auto &y) {
            if (x.first != y.first) return locantLess(x.first, y.first);
            return x.second < y.second;
        });
    }
    std::vector<QString> candEsterAlpha = iupacBuildFusedEsterAlphaLocs(prep.ctx, seedLocMap);
    RetainedScore s{std::move(pLocs), std::move(allSubLocs), std::move(alphaSubLocs), std::move(candEsterAlpha), std::move(candStereoKey),
                    fullName, seedLocMap, std::move(candHandledStereo), std::move(candHandledBonds), std::move(candCapture)};
    auto vecLocLess = [&](const std::vector<QString> &a, const std::vector<QString> &b) {
        return std::lexicographical_compare(a.begin(), a.end(), b.begin(), b.end(), locantLess);
    };
    auto stereoKeyLess = [](const std::vector<std::pair<QString, int>> &a,
                            const std::vector<std::pair<QString, int>> &b) {
        const size_t n = std::min(a.size(), b.size());
        for (size_t i = 0; i < n; ++i) {
            if (a[i].first != b[i].first) return locantLess(a[i].first, b[i].first);
            if (a[i].second != b[i].second) return a[i].second < b[i].second;
        }
        return a.size() < b.size();
    };
    auto betterThan = [&](const RetainedScore &a, const RetainedScore &b) {
        if (a.pLocs != b.pLocs) return vecLocLess(a.pLocs, b.pLocs);
        if (a.allSubLocs != b.allSubLocs) return vecLocLess(a.allSubLocs, b.allSubLocs);
        if (a.alphaSubLocs != b.alphaSubLocs) return vecLocLess(a.alphaSubLocs, b.alphaSubLocs);
        if (a.esterAlphaLocs != b.esterAlphaLocs) return vecLocLess(a.esterAlphaLocs, b.esterAlphaLocs);
        if (a.stereoKey != b.stereoKey) return stereoKeyLess(a.stereoKey, b.stereoKey);
        return a.fullName < b.fullName;
    };
    if (!bestScore || betterThan(s, *bestScore)) {
        bestScore = std::move(s);
    }
}
if (!bestScore) return std::nullopt;
ensureStereo();
std::vector<std::pair<QString, QChar>> retStereoPairs;
bool retStereoOk = true;
for (const auto &kv : stereoByGraphId) {
    if (prep.handledStereoIds.count(kv.first) || bestScore->handledStereo.count(kv.first)) continue;
    auto it = bestScore->locMap.find(kv.first);
    if (it == bestScore->locMap.end() || it->second.isEmpty()) {
        retStereoOk = false;
        break;
    }
    retStereoPairs.push_back({it->second, kv.second});
}
if (!retStereoOk) {
    return IupacResult{false, "", "Stereochemistry in this structure is not supported for naming yet."};
}
for (const auto &kv : subBondCIP) {
    bool inSmallRing = false;
    for (const auto &r : allSSSRRings) {
        if (r.size() < 8 && r.count(kv.first.first) && r.count(kv.first.second)) {
            inSmallRing = true;
            break;
        }
    }
    if (!inSmallRing &&
        (!allSystemNodes.count(kv.first.first) || !allSystemNodes.count(kv.first.second)) &&
        !prep.handledBonds.count(kv.first) && !bestScore->handledBonds.count(kv.first)) {
        return IupacResult{false, "", "Double-bond stereodescriptors on this substituted ring system are not supported."};
    }
}
QString stereoPrefix;
if (!retStereoPairs.empty()) {
    std::sort(retStereoPairs.begin(), retStereoPairs.end(), [&](const auto &a, const auto &b) {
        if (a.first != b.first) return locantLess(a.first, b.first);
        return a.second < b.second;
    });
    QStringList parts;
    for (const auto &p : retStereoPairs) {
        parts.append(p.first + p.second);
    }
    stereoPrefix = "(" + parts.join(",") + ")-";
}
AtomLocantStrMap indLocMap = bestScore->capturedLocs;
for (const auto &kv : bestScore->locMap) {
    if (kv.first >= 0 && kv.first < static_cast<int>(g.nodes.size()) && g.nodes[kv.first].indigoIdx >= 0) {
        indLocMap[g.nodes[kv.first].indigoIdx] = kv.second;
    }
}
iupacCommitCapturedAtomLocants(mol, indLocMap);
iupacRecordFusedMultAttachLocant(env, bestScore->locMap);
return IupacResult{true, iupacPrependFusedRingStereo(stereoPrefix, iupacResolveFusedEsterPrefix(prep.ctx, bestScore->locMap), bestScore->fullName), "", NamingStatus::SystematicIupacName};
    
}

} // namespace iupac_core
