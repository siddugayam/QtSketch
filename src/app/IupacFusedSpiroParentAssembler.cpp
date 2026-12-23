#include "IupacCoreInternal.h"
#include "IupacSpiroPeripheralNamer.h"
#include "NameAssembly.h"
#include <QRegularExpression>
#include <algorithm>

namespace iupac_core {

bool iupacTryAssembleFusedSpiroParent(const FusedRuntimeEnv &env, const FusedSpiroAssembleQuery &q) {
    const std::vector<int> &compRingsA = q.compRingsA;
    const std::vector<int> &compRingsB = q.compRingsB;
    const std::vector<std::set<int>> &ringList = q.ringList;
    const std::vector<std::pair<int, QString>> &extraSubs = q.extraSubs;
    const std::set<int> &extraSkipNodes = q.extraSkipNodes;
    IupacResult &outRes = q.outRes;
    const std::set<int> &extraHandledStereo = q.extraHandledStereo;
    const std::set<std::pair<int, int>> &extraHandledBonds = q.extraHandledBonds;
    int mol = env.mol;
    const std::map<int, int> &indigoToGraphIdx = env.indigoToGraphIdx;
    const Graph &g = env.g;
    std::map<int, QChar> &stereoByGraphId = env.stereoByGraphId;
    const std::function<void()> &ensureStereo = env.ensureStereo;
    const std::function<const std::map<std::pair<int, int>, QChar> &()> &computeGraphBondCIP = env.computeGraphBondCIP;
    const std::vector<std::set<int>> &allSSSRRings = env.allSSSRRings;
if (compRingsA.size() < 2 && compRingsB.size() < 2) return false;
std::set<int> nodesA, nodesB;
for (int ri : compRingsA) nodesA.insert(ringList[ri].begin(), ringList[ri].end());
for (int ri : compRingsB) nodesB.insert(ringList[ri].begin(), ringList[ri].end());
std::vector<int> inter;
for (int n : nodesA) if (nodesB.count(n)) inter.push_back(n);
if (inter.size() != 1) return false;
int spiroAtom = inter[0];
for (int n : nodesA) {
    if (n == spiroAtom) continue;
    for (int nei : g.nodes[n].neighbors) {
        if (nodesB.count(nei) && nei != spiroAtom) return false;
    }
}
std::set<int> allUnion = nodesA;
allUnion.insert(nodesB.begin(), nodesB.end());
int spiroDeg = 0;
for (int nei : g.nodes[spiroAtom].neighbors) if (allUnion.count(nei)) spiroDeg++;
if (spiroDeg != 4) return false;

std::vector<RingSystemNameResult> candsA = resolveSpiroComponentCandidates({
    g, mol, indigoToGraphIdx, ringList, spiroAtom, compRingsA, nodesA});
std::vector<RingSystemNameResult> candsB = resolveSpiroComponentCandidates({
    g, mol, indigoToGraphIdx, ringList, spiroAtom, compRingsB, nodesB});
if (candsA.empty() || candsB.empty()) return false;

FunctionalGroupClassification fgcSp = iupacClassifyFunctionalGroupsImpl(ClassifyFGQuery{env.g, env.mol, allUnion, env.allSSSRRings, env.fg});
if (fgcSp.hasEarlyResult) return false;
if (iupacHasAcyclicChainSeniorGroup(env, allUnion, fgcSp)) {
    ParentChoice pc = selectSeniorParent(g, allUnion, allSSSRRings, fgcSp);
    if (pc.kind == SeniorParentKind::CHAIN_PARENT) {
        QString chainNm = iupacTryChainParentWithRingAndNSub(env, allUnion, fgcSp);
        if (!chainNm.isEmpty()) {
            outRes = {true, chainNm, ""};
            return true;
        }
    }
    return false;
}
PreparedFusedContext prepSp = iupacPrepareFusedParentContext(env, allUnion, fgcSp, extraSkipNodes);
if (!prepSp.supported) return false;
prepSp.handledStereoIds.insert(extraHandledStereo.begin(), extraHandledStereo.end());
prepSp.handledBonds.insert(extraHandledBonds.begin(), extraHandledBonds.end());

auto cleanSubStr = [](QString sn) -> QString {
    if (sn.startsWith("(") && sn.endsWith(")")) {
        QString inner = sn.mid(1, sn.length() - 2);
        if (!inner.isEmpty() && !inner[0].isDigit() &&
            !inner.startsWith('(') && !inner.startsWith('[') && !inner.startsWith('{')) {
            sn = inner;
        }
    }
    return sn;
};
std::vector<std::pair<int, QString>> subsA, subsB;
for (const auto &es : extraSubs) {
    QString sn = cleanSubStr(es.second);
    if (nodesA.count(es.first)) subsA.push_back({es.first, sn});
    else subsB.push_back({es.first, sn});
}
for (const auto &es : prepSp.extraSubs) {
    QString sn = cleanSubStr(es.second);
    if (nodesA.count(es.first)) subsA.push_back({es.first, sn});
    else subsB.push_back({es.first, sn});
}
ensureStereo();
const std::map<std::pair<int, int>, QChar> bondCIP = computeGraphBondCIP();
for (int n : allUnion) {
    for (size_t j = 0; j < g.nodes[n].neighbors.size(); ++j) {
        int nei = g.nodes[n].neighbors[j];
        int order = g.nodes[n].bondOrders[j];
        if (allUnion.count(nei) || g.nodes[nei].atomicNumber == 1) continue;
        if (prepSp.ctx.handledExocyclicNeighbors.count(nei)) continue;
        if (extraSkipNodes.count(nei)) continue;
        QString sName;
        if (order == 2 && g.nodes[nei].atomicNumber == 8 && g.nodes[nei].neighbors.size() == 1) {
            sName = "oxo";
        } else if (order == 2 && g.nodes[nei].atomicNumber == 16 && g.nodes[nei].neighbors.size() == 1) {
            sName = "sulfanylidene";
        } else {
            if (!iupacBranchHasStereoOrCIP(BranchStereoCheckQuery{g, nei, n, allUnion, stereoByGraphId, bondCIP})) {
                sName = simpleRingSubstituentName(g, n, nei, allUnion, mol);
            }
            if (sName.isEmpty()) {
                sName = iupacNameFusedRingSubstituentImpl(FusedRingSubQuery{g, n, nei, allUnion, allSSSRRings, mol, false,
                                                 stereoByGraphId, &prepSp.handledStereoIds,
                                                 bondCIP, &prepSp.handledBonds});
            }
            if (sName.isEmpty()) {
                sName = nameBranchGraph({g, nei, n, allSSSRRings, allUnion, stereoByGraphId, &prepSp.handledStereoIds, mol, bondCIP, &prepSp.handledBonds});
                if (!sName.isEmpty() && iupacBranchHasStereoOrCIP(BranchStereoCheckQuery{g, nei, n, allUnion, stereoByGraphId, bondCIP, &prepSp.handledStereoIds, &prepSp.handledBonds})) {
                    sName = spliceAcyclicBranchStereo({sName, g, nei, n, allSSSRRings, stereoByGraphId, &prepSp.handledStereoIds, bondCIP, &prepSp.handledBonds});
                }
            }
        }
        if (sName.isEmpty()) return false;
        sName = cleanSubStr(sName);
        if (nodesA.count(n)) subsA.push_back({n, sName});
        else subsB.push_back({n, sName});
    }
}
for (const auto &kv : bondCIP) {
    if ((!allUnion.count(kv.first.first) || !allUnion.count(kv.first.second)) && !prepSp.handledBonds.count(kv.first)) {
        return false;
    }
}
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

auto primeToken = [](const QString &s, bool primed) { return primed ? (s + "'") : s; };

bool isIdenticalSpirobi = (compRingsA.size() >= 2 && compRingsB.size() >= 2 &&
                           !stemA.isEmpty() && stemA == stemB && hydA == hydB);
struct SpiroGenCand {
    QString sp0, sp1;
    std::vector<QString> pLocs;
    std::vector<QString> sortedSubLocs;
    std::vector<QString> esterAlphaLocs;
    QString fullName;
};
std::optional<SpiroGenCand> bestSG;

auto tryPair = [&](const std::vector<RingSystemNameResult> &list1, const std::set<int> &n1,
                   const std::vector<std::pair<int, QString>> &subs1,
                   const std::vector<RingSystemNameResult> &list2, const std::set<int> &n2,
                   const std::vector<std::pair<int, QString>> &subs2) {
    for (const auto &ca : list1) {
        if (!ca.locantMap.count(spiroAtom)) continue;
        QString l1 = ca.locantMap.at(spiroAtom);
        if (!iupacIsValidPeripheralLocant(l1)) continue;
        bool ok1 = true;
        for (const auto &ps : subs1) {
            if (!ca.locantMap.count(ps.first) || !iupacIsValidPeripheralLocant(ca.locantMap.at(ps.first))) { ok1 = false; break; }
        }
        if (!ok1) continue;
        QString h1, ih1, s1;
        splitBaseName(ca.baseName, h1, ih1, s1);

        for (const auto &cb : list2) {
            if (!cb.locantMap.count(spiroAtom)) continue;
            QString l2 = cb.locantMap.at(spiroAtom);
            if (!iupacIsValidPeripheralLocant(l2)) continue;
            bool ok2 = true;
            for (const auto &ps : subs2) {
                if (!cb.locantMap.count(ps.first) || !iupacIsValidPeripheralLocant(cb.locantMap.at(ps.first))) { ok2 = false; break; }
            }
            if (!ok2) continue;
            QString h2, ih2, s2;
            splitBaseName(cb.baseName, h2, ih2, s2);
            const bool pairIdenticalSpirobi = (compRingsA.size() >= 2 && compRingsB.size() >= 2 &&
                                               !s1.isEmpty() && s1 == s2 && h1 == h2);

            std::vector<QString> pLocs;
            bool pOk = true;
            for (int pn : prepSp.ctx.principalRingAtoms) {
                if (n1.count(pn) && ca.locantMap.count(pn) && iupacIsValidPeripheralLocant(ca.locantMap.at(pn))) {
                    pLocs.push_back(ca.locantMap.at(pn));
                } else if (n2.count(pn) && cb.locantMap.count(pn) && iupacIsValidPeripheralLocant(cb.locantMap.at(pn))) {
                    pLocs.push_back(cb.locantMap.at(pn) + "'");
                } else {
                    pOk = false;
                    break;
                }
            }
            if (!pOk) continue;
            std::sort(pLocs.begin(), pLocs.end(), locantLess);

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
                QString hydroTrail = (pairIdenticalSpirobi || !effIH.isEmpty()) ? "-" : "";
                effHydro = hq.join(",") + "-" + multiPrefix(static_cast<int>(hq.size())) + "hydro" + hydroTrail;
            }

            std::vector<QString> allSubLocs;
            std::map<QString, std::vector<QString>> grouped;
            for (const auto &ps : subs1) {
                QString lv = ca.locantMap.at(ps.first);
                allSubLocs.push_back(lv);
                grouped[ps.second].push_back(lv);
            }
            for (const auto &ps : subs2) {
                QString lv = primeToken(cb.locantMap.at(ps.first), true);
                allSubLocs.push_back(lv);
                grouped[ps.second].push_back(lv);
            }
            std::sort(allSubLocs.begin(), allSubLocs.end(), locantLess);

            struct SPfx { QString key, text; };
            std::vector<SPfx> pGroups;
            for (auto &kv : grouped) {
                std::sort(kv.second.begin(), kv.second.end(), locantLess);
                QStringList ls;
                for (const auto &lv : kv.second) ls.append(lv);
                pGroups.push_back({alphabetizationKey(kv.first).toLower(), joinLocantsAndSubstituent(ls, kv.first)});
            }
            for (const auto &frag : prepSp.ctx.nSubFragments) {
                pGroups.push_back({alphabetizationKey(frag.first).toLower(), frag.second});
            }
            std::sort(pGroups.begin(), pGroups.end(), [](const SPfx &x, const SPfx &y) { return x.key < y.key; });
            QStringList pp; for (const auto &pg : pGroups) pp.append(pg.text);
            QString subPfx = pp.join("-");

            std::vector<std::pair<QString, QChar>> spStereoPairs;
            bool spStereoOk = true;
            for (const auto &kv : stereoByGraphId) {
                if (prepSp.handledStereoIds.count(kv.first)) continue;
                if (n1.count(kv.first) && ca.locantMap.count(kv.first)) {
                    spStereoPairs.push_back({ca.locantMap.at(kv.first), kv.second});
                } else if (n2.count(kv.first) && cb.locantMap.count(kv.first)) {
                    spStereoPairs.push_back({cb.locantMap.at(kv.first) + "'", kv.second});
                } else {
                    spStereoOk = false;
                    break;
                }
            }
            if (!spStereoOk) continue;
            for (const auto &bkv : bondCIP) {
                if (prepSp.handledBonds.count(bkv.first)) continue;
                int bu = bkv.first.first;
                int bv = bkv.first.second;
                if (n1.count(bu) && n1.count(bv) && ca.locantMap.count(bu) && ca.locantMap.count(bv)) {
                    QString lu = ca.locantMap.at(bu);
                    QString lv = ca.locantMap.at(bv);
                    QString lowLoc = locantLess(lu, lv) ? lu : lv;
                    spStereoPairs.push_back({lowLoc, bkv.second});
                } else if (n2.count(bu) && n2.count(bv) && cb.locantMap.count(bu) && cb.locantMap.count(bv)) {
                    QString lu = cb.locantMap.at(bu);
                    QString lv = cb.locantMap.at(bv);
                    QString lowLoc = locantLess(lu, lv) ? lu : lv;
                    spStereoPairs.push_back({lowLoc + "'", bkv.second});
                }
            }
            QString stereoPfx;
            if (!spStereoPairs.empty()) {
                std::sort(spStereoPairs.begin(), spStereoPairs.end(), [&](const auto &a, const auto &b) {
                    if (a.first != b.first) return locantLess(a.first, b.first);
                    return a.second < b.second;
                });
                QStringList stParts;
                for (const auto &sp : spStereoPairs) stParts.append(sp.first + sp.second);
                stereoPfx = "(" + stParts.join(",") + ")-";
            }

            QString core;
            if (pairIdenticalSpirobi) {
                core = QString("%1%2%3,%4'-spirobi[%5]").arg(effHydro, effIH, l1, l2, s1);
            } else {
                QString effS2 = s2;
                if (!pLocs.empty() && !prepSp.ctx.suffixWord.isEmpty() && prepSp.ctx.elideTerminalE && effS2.endsWith('e')) {
                    effS2.chop(1);
                }
                core = QString("%1%2spiro[%3-%4,%5'-%6]").arg(effHydro, effIH, s1, l1, l2, effS2);
            }
            if (!pLocs.empty() && !prepSp.ctx.suffixWord.isEmpty()) {
                QStringList pl;
                for (const QString &p : pLocs) pl.append(p);
                core += "-" + pl.join(",") + "-" + prepSp.ctx.suffixWord;
            }
            QString sep = (!subPfx.isEmpty() && !core.isEmpty() && core[0].isDigit()) ? "-" : "";
            QString fullName = stereoPfx + (subPfx.isEmpty() ? core : (subPfx + sep + core));
            std::vector<QString> esterAlphaLocs;
            if (!prepSp.ctx.esterTerms.empty() || !prepSp.ctx.esterPrefix.isEmpty()) {
                std::map<int, QString> spLocMap;
                for (const auto &kv : ca.locantMap) if (n1.count(kv.first)) spLocMap[kv.first] = kv.second;
                for (const auto &kv : cb.locantMap) if (n2.count(kv.first)) spLocMap[kv.first] = kv.second + "'";
                const QString estPfx = iupacResolveFusedEsterPrefix(prepSp.ctx, spLocMap);
                if (!estPfx.isEmpty()) fullName = estPfx + " " + fullName;
                esterAlphaLocs = iupacBuildFusedEsterAlphaLocs(prepSp.ctx, spLocMap);
            }

            SpiroGenCand ch{l1, l2, pLocs, allSubLocs, std::move(esterAlphaLocs), fullName};
            auto betterSG = [&](const SpiroGenCand &a, const SpiroGenCand &b) {
                if (a.sp0 != b.sp0) return locantLess(a.sp0, b.sp0);
                if (a.sp1 != b.sp1) return locantLess(a.sp1, b.sp1);
                auto vecLess = [&](const std::vector<QString> &x, const std::vector<QString> &y) {
                    return std::lexicographical_compare(x.begin(), x.end(), y.begin(), y.end(), locantLess);
                };
                if (a.pLocs != b.pLocs) return vecLess(a.pLocs, b.pLocs);
                if (a.sortedSubLocs != b.sortedSubLocs) return vecLess(a.sortedSubLocs, b.sortedSubLocs);
                if (a.esterAlphaLocs != b.esterAlphaLocs) return vecLess(a.esterAlphaLocs, b.esterAlphaLocs);
                return a.fullName < b.fullName;
            };
            if (!bestSG || betterSG(ch, *bestSG)) bestSG = std::move(ch);
        }
    }
};

if (isIdenticalSpirobi) {
    tryPair(candsA, nodesA, subsA, candsB, nodesB, subsB);
    tryPair(candsB, nodesB, subsB, candsA, nodesA, subsA);
} else {
    bool aFirst = (alphabetizationKey(stemA).toLower() <= alphabetizationKey(stemB).toLower());
    if (aFirst) {
        tryPair(candsA, nodesA, subsA, candsB, nodesB, subsB);
    } else {
        tryPair(candsB, nodesB, subsB, candsA, nodesA, subsA);
    }
}
if (bestSG) {
    outRes = {true, bestSG->fullName, "", NamingStatus::SystematicIupacName};
    return true;
}
return false;
    
}

} // namespace iupac_core
