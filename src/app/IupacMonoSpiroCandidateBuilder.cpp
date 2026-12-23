#include "IupacCoreInternal.h"
#include "IupacSpiroPeripheralNamer.h"
#include "NameAssembly.h"
#include <algorithm>

namespace iupac_core {

bool iupacCollectSpiroSubsAndContext(const FusedRuntimeEnv &env, const SpiroSubsQuery &q) {
    const std::set<int> &unionNodes = q.unionNodes;
    std::vector<std::pair<int, QString>> &ringSubstituents = q.ringSubstituents;
    PreparedFusedContext &outPrep = q.outPrep;
    const std::vector<std::pair<int, QString>> &extraSubs = q.extraSubs;
    const std::set<int> &extraSkipNodes = q.extraSkipNodes;
    IupacResult *outChainRes = q.outChainRes;
    int mol = env.mol;
    const Graph &g = env.g;
    std::map<int, QChar> &stereoByGraphId = env.stereoByGraphId;
    const std::function<void()> &ensureStereo = env.ensureStereo;
    const std::function<const std::map<std::pair<int, int>, QChar> &()> &computeGraphBondCIP = env.computeGraphBondCIP;
    const std::vector<std::set<int>> &allSSSRRings = env.allSSSRRings;
FunctionalGroupClassification fgcSpiro = iupacClassifyFunctionalGroupsImpl(ClassifyFGQuery{env.g, env.mol, unionNodes, env.allSSSRRings, env.fg});
if (fgcSpiro.hasEarlyResult) return false;
if (iupacHasAcyclicChainSeniorGroup(env, unionNodes, fgcSpiro)) {
    if (extraSubs.empty() && outChainRes) {
        ParentChoice pc = selectSeniorParent(g, unionNodes, allSSSRRings, fgcSpiro);
        if (pc.kind == SeniorParentKind::CHAIN_PARENT) {
            QString chainNm = iupacTryChainParentWithRingAndNSub(env, unionNodes, fgcSpiro);
            if (!chainNm.isEmpty()) {
                *outChainRes = {true, chainNm, ""};
            }
        }
    }
    return false;
}
outPrep = iupacPrepareFusedParentContext(env, unionNodes, fgcSpiro, extraSkipNodes);
if (!outPrep.supported) return false;
for (int pNode : outPrep.ctx.principalRingAtoms) {
    if (!unionNodes.count(pNode)) return false;
}
auto cleanSub = [](QString sn) -> QString {
    if (sn.startsWith("(") && sn.endsWith(")")) {
        QString inner = sn.mid(1, sn.length() - 2);
        if (!inner.isEmpty() && !inner[0].isDigit() &&
            !inner.startsWith('(') && !inner.startsWith('[') && !inner.startsWith('{')) {
            sn = inner;
        }
    }
    return sn;
};
for (const auto &es : extraSubs) {
    ringSubstituents.push_back({es.first, cleanSub(es.second)});
}
for (const auto &es : outPrep.extraSubs) {
    ringSubstituents.push_back({es.first, cleanSub(es.second)});
}
ensureStereo();
const std::map<std::pair<int, int>, QChar> bondCIP = computeGraphBondCIP();
for (int n : unionNodes) {
    for (size_t j = 0; j < g.nodes[n].neighbors.size(); ++j) {
        int nei = g.nodes[n].neighbors[j];
        int order = g.nodes[n].bondOrders[j];
        if (unionNodes.count(nei) || g.nodes[nei].atomicNumber == 1) continue;
        if (outPrep.ctx.handledExocyclicNeighbors.count(nei)) continue;
        if (extraSkipNodes.count(nei)) continue;
        QString subName;
        if (order == 2 && g.nodes[nei].atomicNumber == 8 && g.nodes[nei].neighbors.size() == 1) {
            subName = "oxo";
        } else if (order == 2 && g.nodes[nei].atomicNumber == 16 && g.nodes[nei].neighbors.size() == 1) {
            subName = "sulfanylidene";
        } else {
            if (!iupacBranchHasStereoOrCIP(BranchStereoCheckQuery{g, nei, n, unionNodes, stereoByGraphId, bondCIP})) {
                subName = simpleRingSubstituentName(g, n, nei, unionNodes, mol);
            }
            if (subName.isEmpty()) {
                subName = iupacNameFusedRingSubstituentImpl(FusedRingSubQuery{g, n, nei, unionNodes, allSSSRRings, mol, false,
                                                   stereoByGraphId, &outPrep.handledStereoIds,
                                                   bondCIP, &outPrep.handledBonds});
            }
            if (subName.isEmpty()) {
                subName = nameBranchGraph({g, nei, n, allSSSRRings, unionNodes, stereoByGraphId, &outPrep.handledStereoIds, mol, bondCIP, &outPrep.handledBonds});
                if (!subName.isEmpty() && iupacBranchHasStereoOrCIP(BranchStereoCheckQuery{g, nei, n, unionNodes, stereoByGraphId, bondCIP, &outPrep.handledStereoIds, &outPrep.handledBonds})) {
                    subName = spliceAcyclicBranchStereo({subName, g, nei, n, allSSSRRings, stereoByGraphId, &outPrep.handledStereoIds, bondCIP, &outPrep.handledBonds});
                }
            }
        }
        if (subName.isEmpty()) return false;
        ringSubstituents.push_back({n, cleanSub(subName)});
    }
}
for (const auto &kv : bondCIP) {
    bool inSmallSpiroRing = false;
    for (const auto &r : allSSSRRings) {
        if (r.size() < 8 && r.count(kv.first.first) && r.count(kv.first.second)) {
            inSmallSpiroRing = true;
            break;
        }
    }
    if (!inSmallSpiroRing &&
        (!unionNodes.count(kv.first.first) || !unionNodes.count(kv.first.second)) &&
        !outPrep.handledBonds.count(kv.first)) {
        return false;
    }
}
return true;
    
}

void iupacPopulateMonoSpiroCand(const FusedRuntimeEnv &env, const std::set<int> &unionNodes,
                                const std::vector<std::pair<int, QString>> &subs, MonoSpiroCand &cand,
                                const PreparedFusedContext *prep) {
    const Graph &g = env.g;
std::map<int, std::vector<int>> locsByRank;
for (int n : unionNodes) {
    if (g.nodes[n].atomicNumber != 6) {
        int lv = cand.locantOf.at(n);
        cand.heteroatomLocants.push_back(lv);
        locsByRank[hwSeniorityRank(g.nodes[n].atomicNumber)].push_back(lv);
    }
}
std::sort(cand.heteroatomLocants.begin(), cand.heteroatomLocants.end());
for (auto &kv : locsByRank) {
    std::sort(kv.second.begin(), kv.second.end());
    for (int l : kv.second) cand.heteroatomSeniorityLocants.push_back(l);
}
if (prep) {
    for (int pNode : prep->ctx.principalRingAtoms) {
        auto it = cand.locantOf.find(pNode);
        if (it != cand.locantOf.end()) cand.principalGroupLocants.push_back(it->second);
    }
    std::sort(cand.principalGroupLocants.begin(), cand.principalGroupLocants.end());
}
for (const auto &rs : subs) {
    auto it = cand.locantOf.find(rs.first);
    if (it == cand.locantOf.end()) { cand.subLocants.clear(); break; }
    cand.subLocants.push_back(it->second);
    cand.namedSubs.push_back({rs.second, it->second});
}
std::sort(cand.subLocants.begin(), cand.subLocants.end());
for (const auto &gb : g.bonds) {
    if (unionNodes.count(gb.u) && unionNodes.count(gb.v) && (gb.order == 2 || gb.order == 3)) {
        auto itU = cand.locantOf.find(gb.u);
        auto itV = cand.locantOf.find(gb.v);
        if (itU != cand.locantOf.end() && itV != cand.locantOf.end()) {
            int loc1 = std::min(itU->second, itV->second);
            int loc2 = std::max(itU->second, itV->second);
            if (gb.order == 2) cand.doubleBondLocants.push_back({loc1, loc2});
            else cand.tripleBondLocants.push_back({loc1, loc2});
        }
    }
}
std::sort(cand.doubleBondLocants.begin(), cand.doubleBondLocants.end());
std::sort(cand.tripleBondLocants.begin(), cand.tripleBondLocants.end());
    
}

} // namespace iupac_core
