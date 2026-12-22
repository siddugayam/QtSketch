#include "IupacCoreInternal.h"
#include "IupacSpiroPeripheralNamer.h"
#include "NameAssembly.h"
#include <algorithm>

namespace iupac_core {

std::optional<IupacResult> iupacSelectAndAssembleMonoSpiro(const FusedRuntimeEnv &env,
                                                           const MonoSpiroAssembleQuery &q) {
    const std::vector<MonoSpiroCand> &cands = q.cands;
    const std::set<int> &unionNodes = q.unionNodes;
    QString root = q.root;
    const QString &spiroStemPrefix = q.spiroStemPrefix;
    const QString &bracketText = q.bracketText;
    const PreparedFusedContext *prep = q.prep;
    const Graph &g = env.g;
    const std::map<int, QChar> &stereoByGraphId = env.stereoByGraphId;
    const std::function<void()> &ensureStereo = env.ensureStereo;
    const std::function<const std::map<std::pair<int, int>, QChar> &()> &computeGraphBondCIP = env.computeGraphBondCIP;
    const std::vector<std::set<int>> &allSSSRRings = env.allSSSRRings;
if (cands.empty()) return std::nullopt;
auto compareBondLocs = [](const std::vector<std::pair<int, int>> &aBonds,
                          const std::vector<std::pair<int, int>> &bBonds) {
    auto countCompound = [](const std::vector<std::pair<int, int>> &bonds) {
        int cnt = 0;
        for (const auto &p : bonds) if (p.second - p.first != 1) cnt++;
        return cnt;
    };
    int aComp = countCompound(aBonds), bComp = countCompound(bBonds);
    if (aComp != bComp) return aComp < bComp;

    std::vector<int> aPrim, bPrim;
    aPrim.reserve(aBonds.size());
    bPrim.reserve(bBonds.size());
    for (const auto &p : aBonds) aPrim.push_back(p.first);
    for (const auto &p : bBonds) bPrim.push_back(p.first);
    if (aPrim != bPrim) return aPrim < bPrim;

    auto buildFullSet = [](const std::vector<std::pair<int, int>> &bonds) {
        std::vector<int> s;
        for (const auto &p : bonds) {
            s.push_back(p.first);
            if (p.second - p.first != 1) s.push_back(p.second);
        }
        std::sort(s.begin(), s.end());
        return s;
    };
    std::vector<int> aFull = buildFullSet(aBonds), bFull = buildFullSet(bBonds);
    if (aFull != bFull) return aFull < bFull;
    return aBonds < bBonds;
};

auto bestIt = std::min_element(cands.begin(), cands.end(),
    [&](const MonoSpiroCand &a, const MonoSpiroCand &b) {
        if (a.descriptor != b.descriptor) return a.descriptor < b.descriptor;
        if (a.heteroatomLocants != b.heteroatomLocants) return a.heteroatomLocants < b.heteroatomLocants;
        if (a.heteroatomSeniorityLocants != b.heteroatomSeniorityLocants) return a.heteroatomSeniorityLocants < b.heteroatomSeniorityLocants;
        if (a.principalGroupLocants != b.principalGroupLocants) return a.principalGroupLocants < b.principalGroupLocants;
        auto makeCombinedBonds = [](const MonoSpiroCand &c) {
            std::vector<std::pair<int, int>> comb = c.doubleBondLocants;
            comb.insert(comb.end(), c.tripleBondLocants.begin(), c.tripleBondLocants.end());
            std::sort(comb.begin(), comb.end());
            return comb;
        };
        auto aComb = makeCombinedBonds(a), bComb = makeCombinedBonds(b);
        if (aComb != bComb) return compareBondLocs(aComb, bComb);
        if (a.doubleBondLocants != b.doubleBondLocants) return compareBondLocs(a.doubleBondLocants, b.doubleBondLocants);
        if (a.tripleBondLocants != b.tripleBondLocants) return compareBondLocs(a.tripleBondLocants, b.tripleBondLocants);
        if (a.subLocants != b.subLocants) return a.subLocants < b.subLocants;
        if (!a.namedSubs.empty()) {
            auto firstAlpha = [](const std::vector<std::pair<QString, int>> &nm) {
                return std::min_element(nm.begin(), nm.end(),
                    [](const auto &x, const auto &y) {
                        return alphabetizationKey(x.first).toLower() < alphabetizationKey(y.first).toLower();
                    });
            };
            QString alphaName = firstAlpha(a.namedSubs)->first;
            auto findLoc = [&](const std::vector<std::pair<QString, int>> &nm) {
                int best = INT_MAX;
                for (const auto &ns : nm) if (ns.first == alphaName) best = std::min(best, ns.second);
                return best;
            };
            int aLoc = findLoc(a.namedSubs), bLoc = findLoc(b.namedSubs);
            if (aLoc != bLoc) return aLoc < bLoc;
        }
        return false;
    });

MonoSpiroCand best = *bestIt;
std::map<QString, std::vector<int>> prefixLocantsMap;
for (const auto &ns : best.namedSubs) prefixLocantsMap[ns.first].push_back(ns.second);
struct PrefixGroup { QString baseName; QString formattedStr; };
std::vector<PrefixGroup> pGroups;
for (auto it = prefixLocantsMap.begin(); it != prefixLocantsMap.end(); ++it) {
    QString pName = it->first;
    std::vector<int> locs = it->second;
    std::sort(locs.begin(), locs.end());
    QStringList locStrs;
    for (int l : locs) locStrs.append(QString::number(l));
    QString pStr = joinLocantsAndSubstituent(locStrs, pName);
    pGroups.push_back({alphabetizationKey(pName), pStr});
}
if (prep) {
    for (const auto &frag : prep->ctx.nSubFragments) {
        pGroups.push_back({alphabetizationKey(frag.first), frag.second});
    }
}
std::sort(pGroups.begin(), pGroups.end(),
    [](const PrefixGroup &a, const PrefixGroup &b) {
        const QString ka = alphabetizationKey(a.baseName).toLower();
        const QString kb = alphabetizationKey(b.baseName).toLower();
        return ka != kb ? ka < kb : a.baseName < b.baseName;
    });

QString prefixPart;
if (!pGroups.empty()) {
    QStringList pStrs;
    for (const auto &pg : pGroups) pStrs.append(pg.formattedStr);
    prefixPart = pStrs.join("-");
}
std::map<int, std::vector<int>> locantsByZ;
for (int n : unionNodes) {
    if (g.nodes[n].atomicNumber != 6) locantsByZ[g.nodes[n].atomicNumber].push_back(best.locantOf[n]);
}
QString heteroPrefix = buildSkeletalReplacementPrefix(locantsByZ, false);
if (!heteroPrefix.isEmpty()) {
    prefixPart = prefixPart.isEmpty() ? heteroPrefix : (prefixPart + "-" + heteroPrefix);
}

auto formatBondLoc = [](const std::pair<int, int> &p) -> QString {
    if (p.second - p.first == 1) return QString::number(p.first);
    return QString("%1(%2)").arg(p.first).arg(p.second);
};
const auto &dbLocs = best.doubleBondLocants;
const auto &tbLocs = best.tripleBondLocants;
QString infix;
if (dbLocs.empty() && tbLocs.empty()) {
    infix = "ane";
} else if (!dbLocs.empty() && tbLocs.empty()) {
    if (dbLocs.size() == 1) {
        infix = QString("-%1-ene").arg(formatBondLoc(dbLocs[0]));
    } else {
        root += "a";
        QStringList lStrs;
        for (const auto &p : dbLocs) lStrs.append(formatBondLoc(p));
        infix = QString("-%1-%2ene").arg(lStrs.join(","), multiPrefix(static_cast<int>(dbLocs.size())));
    }
} else if (dbLocs.empty() && !tbLocs.empty()) {
    if (tbLocs.size() == 1) {
        infix = QString("-%1-yne").arg(formatBondLoc(tbLocs[0]));
    } else {
        root += "a";
        QStringList lStrs;
        for (const auto &p : tbLocs) lStrs.append(formatBondLoc(p));
        infix = QString("-%1-%2yne").arg(lStrs.join(","), multiPrefix(static_cast<int>(tbLocs.size())));
    }
} else {
    if (dbLocs.size() > 1) root += "a";
    QStringList dStrs, tStrs;
    for (const auto &p : dbLocs) dStrs.append(formatBondLoc(p));
    for (const auto &p : tbLocs) tStrs.append(formatBondLoc(p));
    QString dPart = (dbLocs.size() > 1) ? QString("%1-%2en").arg(dStrs.join(","), multiPrefix(static_cast<int>(dbLocs.size()))) : QString("%1-en").arg(dStrs[0]);
    QString tPart = (tbLocs.size() > 1) ? QString("%1-%2yne").arg(tStrs.join(","), multiPrefix(static_cast<int>(tbLocs.size()))) : QString("%1-yne").arg(tStrs[0]);
    infix = QString("-%1-%2").arg(dPart, tPart);
}

ensureStereo();
StereoResult stereoRes = formatStereoPrefix(stereoByGraphId, best.locantOf, prep ? prep->handledStereoIds : std::set<int>());
if (!stereoRes.ok) return IupacResult{false, "", stereoRes.error};
const std::map<std::pair<int, int>, QChar> spBondCIP = computeGraphBondCIP();
for (const auto &kv : spBondCIP) {
    bool inSmallRing = false;
    for (const auto &r : allSSSRRings) {
        if (r.size() < 8 && r.count(kv.first.first) && r.count(kv.first.second)) {
            inSmallRing = true;
            break;
        }
    }
    if (!inSmallRing && (!prep || !prep->handledBonds.count(kv.first))) {
        return IupacResult{false, "", "Double-bond stereodescriptors on this spiro ring system are not supported."};
    }
}

QStringList descStrs;
for (int d : best.descriptor) descStrs.append(QString::number(d));
QString effBracket = !bracketText.isEmpty() ? bracketText : descStrs.join(".");
QString suffixPart;
if (prep && !prep->ctx.principalRingAtoms.empty() && !prep->ctx.suffixWord.isEmpty()) {
    std::vector<int> pLocs = best.principalGroupLocants;
    std::sort(pLocs.begin(), pLocs.end());
    QStringList pLocStrs;
    for (int l : pLocs) pLocStrs.append(QString::number(l));
    if (prep->ctx.elideTerminalE && infix.endsWith('e')) {
        infix.chop(1);
    }
    suffixPart = "-" + pLocStrs.join(",") + "-" + prep->ctx.suffixWord;
}
QString fullName = stereoRes.prefix + prefixPart + spiroStemPrefix + "spiro[" + effBracket + "]" + root + infix + suffixPart;
if (prep) {
    const QString estPfx = iupacResolveFusedEsterPrefixInt(prep->ctx, best.locantOf);
    if (!estPfx.isEmpty()) fullName = estPfx + " " + fullName;
}
iupacMergeCapturedParentLocants(env.mol, g, best.locantOf);
return IupacResult{true, fullName, ""};
    
}

bool iupacTryAssembleTwoRingSpiroParent(const FusedRuntimeEnv &env, const TwoRingSpiroQuery &q) {
    const std::set<int> &ring1Nodes = q.ring1Nodes;
    const std::set<int> &ring2Nodes = q.ring2Nodes;
    const std::vector<std::pair<int, QString>> &extraSubs = q.extraSubs;
    const std::set<int> &extraSkipNodes = q.extraSkipNodes;
    IupacResult &outRes = q.outRes;
    const std::set<int> &extraHandledStereo = q.extraHandledStereo;
    const std::set<std::pair<int, int>> &extraHandledBonds = q.extraHandledBonds;
    const Graph &g = env.g;
std::set<int> ringUnionNodes = ring1Nodes;
for (int n : ring2Nodes) ringUnionNodes.insert(n);
std::set<int> sharedNodes;
for (int n : ring1Nodes) {
    if (ring2Nodes.count(n)) sharedNodes.insert(n);
}
if (sharedNodes.size() != 1) return false;
int spiroNode = *sharedNodes.begin();

for (int n : ringUnionNodes) {
    if (g.nodes[n].atomicNumber != 6 && hwSeniorityRank(g.nodes[n].atomicNumber) == 99) return false;
}
for (int n : ringUnionNodes) {
    int ringDegree = 0;
    for (int nei : g.nodes[n].neighbors) if (ringUnionNodes.count(nei)) ringDegree++;
    if (n == spiroNode) { if (ringDegree != 4) return false; }
    else { if (ringDegree != 2) return false; }
}
for (const auto &gb : g.bonds) {
    if (ringUnionNodes.count(gb.u) && ringUnionNodes.count(gb.v) && gb.order != 1 && gb.order != 2 && gb.order != 3) {
        return false;
    }
}

std::vector<std::pair<int, QString>> ringSubstituents;
PreparedFusedContext spiroPrep;
IupacResult chainResSp;
if (!iupacCollectSpiroSubsAndContext(env, SpiroSubsQuery{ringUnionNodes, ringSubstituents, spiroPrep, extraSubs, extraSkipNodes, &chainResSp})) {
    if (chainResSp.success) {
        outRes = chainResSp;
        return true;
    }
    return false;
}
spiroPrep.handledStereoIds.insert(extraHandledStereo.begin(), extraHandledStereo.end());
spiroPrep.handledBonds.insert(extraHandledBonds.begin(), extraHandledBonds.end());

int cnt1 = static_cast<int>(ring1Nodes.size()) - 1;
int cnt2 = static_cast<int>(ring2Nodes.size()) - 1;
int totalCarbons = static_cast<int>(ringUnionNodes.size());
if (totalCarbons != cnt1 + cnt2 + 1) return false;
QString root = chainRoot(totalCarbons);
if (root.isEmpty()) return false;
int sizeA = std::min(cnt1, cnt2);
int sizeB = std::max(cnt1, cnt2);

const std::set<int> *rings[2] = { &ring1Nodes, &ring2Nodes };
const int rcnt[2] = { cnt1, cnt2 };
int spiro = spiroNode;

auto walkRingChain = [&](const std::set<int> &ringSet, int prevStart, int startNode) -> std::vector<int> {
    std::vector<int> chain;
    int prev = prevStart, curr = startNode;
    while (true) {
        chain.push_back(curr);
        int next = -1;
        for (int nei : g.nodes[curr].neighbors)
            if (ringSet.count(nei) && nei != prev) { next = nei; break; }
        if (next == -1 || next == spiro) break;
        prev = curr; curr = next;
    }
    return chain;
};

auto ringEnds = [&](const std::set<int> &ringSet) -> std::vector<int> {
    std::vector<int> ends;
    for (int n : ringSet) {
        if (n == spiro) continue;
        for (int nei : g.nodes[n].neighbors) if (nei == spiro) { ends.push_back(n); break; }
    }
    return ends;
};

std::vector<MonoSpiroCand> cands;
for (int firstIdx = 0; firstIdx < 2; ++firstIdx) {
    int secondIdx = 1 - firstIdx;
    if (rcnt[firstIdx] > rcnt[secondIdx]) continue;

    const std::set<int> &firstRing = *rings[firstIdx];
    const std::set<int> &secondRing = *rings[secondIdx];
    std::vector<int> firstEnds = ringEnds(firstRing);
    std::vector<int> secondEnds = ringEnds(secondRing);
    if (firstEnds.size() != 2 || secondEnds.size() != 2) continue;

    for (int fd = 0; fd < 2; ++fd) {
        std::vector<int> firstChain = walkRingChain(firstRing, spiro, firstEnds[fd]);
        if (static_cast<int>(firstChain.size()) != rcnt[firstIdx]) continue;

        for (int sd = 0; sd < 2; ++sd) {
            std::vector<int> secondChain = walkRingChain(secondRing, spiro, secondEnds[sd]);
            if (static_cast<int>(secondChain.size()) != rcnt[secondIdx]) continue;

            MonoSpiroCand cand;
            int loc = 0;
            for (int atom : firstChain) { loc++; cand.locantOf[atom] = loc; }
            loc++; cand.locantOf[spiro] = loc;
            for (int atom : secondChain) { loc++; cand.locantOf[atom] = loc; }
            if (static_cast<int>(cand.locantOf.size()) != totalCarbons) continue;

            iupacPopulateMonoSpiroCand(env, ringUnionNodes, ringSubstituents, cand, &spiroPrep);
            cands.push_back(cand);
        }
    }
}

if (auto res = iupacSelectAndAssembleMonoSpiro(env, MonoSpiroAssembleQuery{cands, ringUnionNodes, root, QString(), QString("%1.%2").arg(sizeA).arg(sizeB), &spiroPrep})) {
    outRes = *res;
    return outRes.success;
}
return false;
    
}

} // namespace iupac_core
