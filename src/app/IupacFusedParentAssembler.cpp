#include "IupacCoreInternal.h"
#include "NameAssembly.h"
#include "PeripheralNumbering.h"
#include <algorithm>

namespace iupac_core {

QString iupacPrependFusedRingStereo(const QString &stereoPrefix, const QString &esterPrefix,
                                    const QString &fullName) {
if (stereoPrefix.isEmpty()) return fullName;
if (!esterPrefix.isEmpty() && fullName.startsWith(esterPrefix + " ")) {
    return esterPrefix + " " + stereoPrefix + fullName.mid(esterPrefix.length() + 1);
}
return stereoPrefix + fullName;
    
}

bool iupacIsValidPeripheralLocant(const QString &s) {
if (s.isEmpty() || !s[0].isDigit()) return false;
int i = 0;
while (i < s.size() && s[i].isDigit()) ++i;
if (i == s.size()) return true;
return (i + 1 == s.size() && s[i].isLower());
    
}

bool iupacAssembleFusedParentName(const FusedRuntimeEnv &env, const FusedAssembleQuery &q) {
    const QString &baseStem = q.baseStem;
    const std::map<int, QString> &locantMap = q.locantMap;
    const PreparedFusedContext &prep = q.prep;
    const std::set<int> &allSystemNodes = q.allSystemNodes;
    QString &outFullName = q.outFullName;
    QString &outError = q.outError;
    FusedAssembleTracking track = q.track;
    int mol = env.mol;
    const Graph &g = env.g;
    std::map<int, QChar> &stereoByGraphId = env.stereoByGraphId;
    const std::vector<std::set<int>> &allSSSRRings = env.allSSSRRings;
if (track.principalLocs) track.principalLocs->clear();
if (track.allSubLocs) track.allSubLocs->clear();
if (track.alphaSubLocs) track.alphaSubLocs->clear();
if (track.principalLocStrs) track.principalLocStrs->clear();
if (track.allSubLocStrs) track.allSubLocStrs->clear();
if (track.alphaSubLocStrs) track.alphaSubLocStrs->clear();
QString baseName = baseStem;
if (!prep.ctx.principalRingAtoms.empty() && !prep.ctx.suffixWord.isEmpty()) {
    std::vector<QString> pLocStrs;
    for (int pNode : prep.ctx.principalRingAtoms) {
        if (!locantMap.count(pNode)) {
            outError = "Fused ring systems other than naphthalene are not supported in this phase.";
            return false;
        }
        QString locStr = locantMap.at(pNode);
        if (!iupacIsValidPeripheralLocant(locStr)) {
            outError = "Fused ring systems other than naphthalene are not supported in this phase.";
            return false;
        }
        bool okInt = false;
        int pVal = locStr.toInt(&okInt);
        if (okInt && track.principalLocs) track.principalLocs->push_back(pVal);
        pLocStrs.push_back(locStr);
    }
    if (track.principalLocs) std::sort(track.principalLocs->begin(), track.principalLocs->end());
    std::sort(pLocStrs.begin(), pLocStrs.end(), locantLess);
    if (track.principalLocStrs) *track.principalLocStrs = pLocStrs;
    QStringList pLocQList;
    for (const QString &s : pLocStrs) pLocQList.append(s);
    if (prep.ctx.elideTerminalE && baseName.endsWith('e')) {
        baseName.chop(1);
    }
    baseName += "-" + pLocQList.join(",") + "-" + prep.ctx.suffixWord;
}

auto stripParens = [](QString &subName) {
    if (subName.startsWith("(") && subName.endsWith(")")) {
        QString inner = subName.mid(1, subName.length() - 2);
        if (!inner.isEmpty() && !inner[0].isDigit() && !inner.contains("oxo") &&
            !inner.contains('(') && !inner.contains('[') && !inner.contains('{')) {
            subName = inner;
        }
    }
};

std::vector<std::pair<QString, QString>> namedSubstituents;
for (const auto &es : prep.extraSubs) {
    int rNode = es.first;
    QString subName = es.second;
    if (!locantMap.count(rNode)) {
        outError = "Fused ring systems other than naphthalene are not supported in this phase.";
        return false;
    }
    QString locStr = locantMap.at(rNode);
    if (!iupacIsValidPeripheralLocant(locStr)) {
        outError = "Fused ring systems other than naphthalene are not supported in this phase.";
        return false;
    }
    stripParens(subName);
    namedSubstituents.push_back({subName, locStr});
}

for (int n : allSystemNodes) {
    for (int nei : g.nodes[n].neighbors) {
        if (allSystemNodes.count(nei)) continue;
        if (prep.ctx.handledExocyclicNeighbors.count(nei)) continue;
        if (!locantMap.count(n)) {
            outError = "Fused ring systems other than naphthalene are not supported in this phase.";
            return false;
        }
        QString locStr = locantMap.at(n);
        if (!iupacIsValidPeripheralLocant(locStr)) {
            outError = "Fused ring systems other than naphthalene are not supported in this phase.";
            return false;
        }
        QString subName;
        if (track.handledStereo && track.subBondCIP &&
            iupacBranchHasStereoOrCIP(BranchStereoCheckQuery{g, nei, n, allSystemNodes, stereoByGraphId, *track.subBondCIP})) {
            subName = iupacNameFusedRingSubstituentImpl(FusedRingSubQuery{g, n, nei, allSystemNodes, allSSSRRings, mol, false,
                                               stereoByGraphId, track.handledStereo, *track.subBondCIP, track.handledBonds});
            if (subName.isEmpty()) {
                subName = nameBranchGraph({g, nei, n, allSSSRRings, allSystemNodes, stereoByGraphId, track.handledStereo, mol, *track.subBondCIP, track.handledBonds});
                if (!subName.isEmpty() &&
                    iupacBranchHasStereoOrCIP(BranchStereoCheckQuery{g, nei, n, allSystemNodes, stereoByGraphId, *track.subBondCIP, track.handledStereo, track.handledBonds})) {
                    subName = spliceAcyclicBranchStereo({subName, g, nei, n, allSSSRRings, stereoByGraphId, track.handledStereo, *track.subBondCIP, track.handledBonds});
                }
            }
        } else {
            subName = iupacNameFusedRingSubstituentImpl(FusedRingSubQuery{g, n, nei, allSystemNodes, allSSSRRings, mol, false});
            if (subName.isEmpty()) {
                subName = nameBranchGraph({g, nei, n, allSSSRRings, allSystemNodes, {}, nullptr, mol});
            }
        }
        if (subName.isEmpty()) {
            outError = "Unrecognized or unsupported substituent on ring.";
            return false;
        }
        stripParens(subName);
        namedSubstituents.push_back({subName, locStr});
    }
}

std::map<QString, std::vector<QString>> prefixLocantsMap;
for (const auto &ns : namedSubstituents) {
    prefixLocantsMap[ns.first].push_back(ns.second);
}

struct PrefixGroup {
    QString baseName;
    QString formattedStr;
    std::vector<QString> locs;
};
std::vector<PrefixGroup> pGroups;
for (auto it = prefixLocantsMap.begin(); it != prefixLocantsMap.end(); ++it) {
    QString pName = it->first;
    std::vector<QString> locs = it->second;
    std::sort(locs.begin(), locs.end(), locantLess);
    QStringList locStrs;
    for (const QString &l : locs) {
        locStrs.append(l);
        bool okInt = false;
        int lVal = l.toInt(&okInt);
        if (okInt && track.allSubLocs) track.allSubLocs->push_back(lVal);
        if (track.allSubLocStrs) track.allSubLocStrs->push_back(l);
    }
    QString pStr = joinLocantsAndSubstituent(locStrs, pName);
    pGroups.push_back({alphabetizationKey(pName), pStr, locs});
}
for (const auto &frag : prep.ctx.nSubFragments) {
    pGroups.push_back({alphabetizationKey(frag.first), frag.second, {}});
}
if (track.allSubLocs) std::sort(track.allSubLocs->begin(), track.allSubLocs->end());
if (track.allSubLocStrs) std::sort(track.allSubLocStrs->begin(), track.allSubLocStrs->end(), locantLess);
std::sort(pGroups.begin(), pGroups.end(), [](const PrefixGroup &a, const PrefixGroup &b) {
    return a.baseName.toLower() < b.baseName.toLower();
});
if (track.alphaSubLocs || track.alphaSubLocStrs) {
    for (const auto &pg : pGroups) {
        for (const QString &l : pg.locs) {
            if (track.alphaSubLocStrs) track.alphaSubLocStrs->push_back(l);
            bool okInt = false;
            int lVal = l.toInt(&okInt);
            if (okInt && track.alphaSubLocs) track.alphaSubLocs->push_back(lVal);
        }
    }
}

QString prefixPart;
if (!pGroups.empty()) {
    QStringList pStrs;
    for (const auto &pg : pGroups) pStrs.append(pg.formattedStr);
    prefixPart = pStrs.join("-");
}

QString sep = (!prefixPart.isEmpty() && !baseName.isEmpty() && baseName[0].isDigit()) ? "-" : "";
outFullName = prefixPart.isEmpty() ? baseName : (prefixPart + sep + baseName);
if (!prep.ctx.esterPrefix.isEmpty()) {
    outFullName = prep.ctx.esterPrefix + " " + outFullName;
}
return true;
    
}

bool iupacApplyStereoToFusedLocants(const FusedRuntimeEnv &env, const FusedStereoLocantQuery &q) {
    const QString &baseFullName = q.baseFullName;
    const std::map<int, QString> &locantMap = q.locantMap;
    const std::set<int> &handledStereo = q.handledStereo;
    const std::set<std::pair<int, int>> &handledBonds = q.handledBonds;
    const std::map<std::pair<int, int>, QChar> &bondCIP = q.bondCIP;
    const QString &esterPrefix = q.esterPrefix;
    QString &outFullName = q.outFullName;
    QString &outError = q.outError;
    int mol = env.mol;
    std::map<int, QChar> &stereoByGraphId = env.stereoByGraphId;
    const std::function<void()> &ensureStereo = env.ensureStereo;
    const std::vector<std::set<int>> &allSSSRRings = env.allSSSRRings;
if (!molHasStereoOrCisTrans(mol)) {
    outFullName = baseFullName;
    return true;
}
ensureStereo();
std::vector<std::pair<QString, QChar>> stereoPairs;
for (const auto &kv : stereoByGraphId) {
    if (handledStereo.count(kv.first)) continue;
    auto it = locantMap.find(kv.first);
    if (it == locantMap.end() || it->second.isEmpty()) {
        outError = "Stereochemistry in this structure is not supported for naming yet.";
        return false;
    }
    stereoPairs.push_back({it->second, kv.second});
}
for (const auto &kv : bondCIP) {
    bool inSmallRing = false;
    for (const auto &r : allSSSRRings) {
        if (r.size() < 8 && r.count(kv.first.first) && r.count(kv.first.second)) {
            inSmallRing = true;
            break;
        }
    }
    if (!inSmallRing && !handledBonds.count(kv.first)) {
        outError = "Double-bond stereodescriptors on this substituted ring system are not supported.";
        return false;
    }
}
QString stereoPrefix;
if (!stereoPairs.empty()) {
    std::sort(stereoPairs.begin(), stereoPairs.end(), [&](const auto &a, const auto &b) {
        if (a.first != b.first) return locantLess(a.first, b.first);
        return a.second < b.second;
    });
    QStringList parts;
    for (const auto &p : stereoPairs) {
        parts.append(p.first + p.second);
    }
    stereoPrefix = "(" + parts.join(",") + ")-";
}
outFullName = iupacPrependFusedRingStereo(stereoPrefix, esterPrefix, baseFullName);
return true;
    
}

void iupacRecordFusedMultAttachLocant(const FusedRuntimeEnv &env, const std::map<int, QString> &locantMap) {
    const std::map<int, int> &indigoToGraphIdx = env.indigoToGraphIdx;
    const int localMultAttachIndigoIdx = env.localMultAttachIndigoIdx;
    int *const localOutMultAttachLocant = env.localOutMultAttachLocant;
if (!localOutMultAttachLocant || localMultAttachIndigoIdx < 0 || !indigoToGraphIdx.count(localMultAttachIndigoIdx)) return;
int multNode = indigoToGraphIdx.at(localMultAttachIndigoIdx);
auto itM = locantMap.find(multNode);
if (itM != locantMap.end()) {
    bool okM = false;
    int locNum = itM->second.toInt(&okM);
    if (okM && locNum > 0) *localOutMultAttachLocant = locNum;
}
    
}

bool iupacAssembleFusedParentNameWithStereo(const FusedRuntimeEnv &env, const FusedAssembleQuery &q) {
    const QString &baseStem = q.baseStem;
    const std::map<int, QString> &locantMap = q.locantMap;
    const PreparedFusedContext &prep = q.prep;
    const std::set<int> &allSystemNodes = q.allSystemNodes;
    QString &outFullName = q.outFullName;
    QString &outError = q.outError;
    const std::set<int> &extraHandledStereo = q.extraHandledStereo;
    const std::set<std::pair<int, int>> &extraHandledBonds = q.extraHandledBonds;
    const std::function<void(QString &)> &postBaseSuffixFn = q.postBaseSuffixFn;
    const std::function<void()> &ensureStereo = env.ensureStereo;
    const std::function<const std::map<std::pair<int, int>, QChar> &()> &computeGraphBondCIP = env.computeGraphBondCIP;
ensureStereo();
const std::map<std::pair<int, int>, QChar> bondCIP = computeGraphBondCIP();
std::set<int> handledStereo = prep.handledStereoIds;
handledStereo.insert(extraHandledStereo.begin(), extraHandledStereo.end());
std::set<std::pair<int, int>> handledBonds = prep.handledBonds;
handledBonds.insert(extraHandledBonds.begin(), extraHandledBonds.end());
QString rawName;
if (!iupacAssembleFusedParentName(env, FusedAssembleQuery{baseStem, locantMap, prep, allSystemNodes, rawName, outError,
                             {nullptr, nullptr, nullptr, &handledStereo, &handledBonds, &bondCIP}})) {
    return false;
}
if (postBaseSuffixFn) postBaseSuffixFn(rawName);
if (!iupacApplyStereoToFusedLocants(env, FusedStereoLocantQuery{
        rawName, locantMap, handledStereo, handledBonds, bondCIP, prep.ctx.esterPrefix, outFullName, outError})) {
    return false;
}
iupacRecordFusedMultAttachLocant(env, locantMap);
return true;
    
}

bool iupacApplyFusedRingResultStereo(const FusedRuntimeEnv &env, const FusedResultStereoQuery &q) {
    const RingSystemNameResult &res = q.res;
    const std::set<int> &handledStereo = q.handledStereo;
    const std::set<std::pair<int, int>> &handledBonds = q.handledBonds;
    const QString &esterPrefix = q.esterPrefix;
    QString &outName = q.outName;
    QString &outError = q.outError;
    int mol = env.mol;
    const std::function<void()> &ensureStereo = env.ensureStereo;
    const std::function<const std::map<std::pair<int, int>, QChar> &()> &computeGraphBondCIP = env.computeGraphBondCIP;
if (!molHasStereoOrCisTrans(mol)) {
    outName = res.baseName;
    iupacRecordFusedMultAttachLocant(env, res.locantMap);
    return true;
}
ensureStereo();
const std::map<std::pair<int, int>, QChar> bondCIP = computeGraphBondCIP();
if (!iupacApplyStereoToFusedLocants(env, FusedStereoLocantQuery{
        res.baseName, res.locantMap, handledStereo, handledBonds, bondCIP, esterPrefix, outName, outError})) {
    return false;
}
iupacRecordFusedMultAttachLocant(env, res.locantMap);
return true;
    
}

int iupacComputeRingCompStats(const FusedRuntimeEnv &env, std::map<int, int> *outCompRingCount,
                              std::vector<int> *outRingCompId) {
    const std::vector<std::set<int>> &allSSSRRings = env.allSSSRRings;
int NR = static_cast<int>(allSSSRRings.size());
if (NR == 0) return 0;
std::vector<int> parent(NR);
for (int i = 0; i < NR; ++i) parent[i] = i;
auto findComp = [&](int x) {
    while (parent[x] != x) x = parent[x];
    return x;
};
for (int i = 0; i < NR; ++i) {
    for (int j = i + 1; j < NR; ++j) {
        bool shareAtom = false;
        for (int a : allSSSRRings[i]) {
            if (allSSSRRings[j].count(a)) { shareAtom = true; break; }
        }
        if (shareAtom) {
            int ri = findComp(i), rj = findComp(j);
            if (ri != rj) parent[ri] = rj;
        }
    }
}
std::map<int, int> counts;
if (outRingCompId) outRingCompId->resize(NR);
for (int i = 0; i < NR; ++i) {
    int root = findComp(i);
    counts[root]++;
    if (outRingCompId) (*outRingCompId)[i] = root;
}
if (outCompRingCount) *outCompRingCount = counts;
return static_cast<int>(counts.size());
    
}

} // namespace iupac_core
