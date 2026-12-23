#include "IupacCoreInternal.h"
#include "NameAssembly.h"
#include "IupacSpecialtyFunctionalNamer.h"
#include "IupacSpiroPeripheralNamer.h"
#include "indigo.h"
#include <QRegularExpression>
#include <QStringList>
#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <set>
#include <tuple>
#include <vector>

namespace iupac_core {

bool iupacBuildMultiCompTopology(const FusedRuntimeEnv &env, MultiCompWorkState &mc) {
    const int mol = env.mol;
    const auto &indigoToGraphIdx = env.indigoToGraphIdx;
    const Graph &g = env.g;
    auto &allRingsIndigo = mc.allRingsIndigo;
        int sssrIterMC = indigoIterateSSSR(mol);
        allRingsIndigo.clear();
        if (sssrIterMC >= 0) {
            int subMolMC = 0;
            while ((subMolMC = indigoNext(sssrIterMC)) != 0) {
                std::set<int> rAtoms;
                int ringAtomIterMC = indigoIterateAtoms(subMolMC);
                if (ringAtomIterMC >= 0) {
                    int ringAtomHandleMC = 0;
                    while ((ringAtomHandleMC = indigoNext(ringAtomIterMC)) != 0) {
                        rAtoms.insert(indigoIndex(ringAtomHandleMC));
                        indigoFree(ringAtomHandleMC);
                    }
                    indigoFree(ringAtomIterMC);
                }
                allRingsIndigo.push_back(rAtoms);
                indigoFree(subMolMC);
            }
            indigoFree(sssrIterMC);
        }

        int nRingsMC = static_cast<int>(allRingsIndigo.size());
        if (nRingsMC >= 2) {
            auto &componentsMC = mc.componentsMC;
            auto &realComponentRoots = mc.realComponentRoots;
            auto &isolatedRingIndices = mc.isolatedRingIndices;
            std::vector<int> parentMC(nRingsMC);
            for (int i = 0; i < nRingsMC; ++i) parentMC[i] = i;
            auto findMC = [&](int x) -> int {
                while (parentMC[x] != x) x = parentMC[x];
                return x;
            };
            for (int i = 0; i < nRingsMC; ++i) {
                for (int j = i + 1; j < nRingsMC; ++j) {
                    bool shareAtom = false;
                    for (int a : allRingsIndigo[i]) {
                        if (allRingsIndigo[j].count(a)) { shareAtom = true; break; }
                    }
                    if (shareAtom) {
                        int ri = findMC(i), rj = findMC(j);
                        if (ri != rj) parentMC[ri] = rj;
                    }
                }
            }
            componentsMC.clear();
            for (int i = 0; i < nRingsMC; ++i) componentsMC[findMC(i)].push_back(i);

            realComponentRoots.clear();
            isolatedRingIndices.clear();
            for (const auto &kv : componentsMC) {
                if (kv.second.size() > 1) {
                    realComponentRoots.push_back(kv.first);
                } else {
                    isolatedRingIndices.push_back(kv.second[0]);
                }
            }

            if (!realComponentRoots.empty() && (realComponentRoots.size() >= 2 || !isolatedRingIndices.empty())) {
                if (realComponentRoots.size() > 1) {
                    struct RealCompMeta {
                        int root;
                        int groupRank;
                        bool hasHet;
                        int ringCnt;
                        int nodeCnt;
                        int exoCnt;
                        int unsatNodeCnt = 0;
                        bool containsDemoted = false;
                    };
                    std::vector<RealCompMeta> metas;
                    const int demotedGraphIdx =
                        (iupacGetDemoteParentRingIndigoIdx() >= 0 && indigoToGraphIdx.count(iupacGetDemoteParentRingIndigoIdx()))
                            ? indigoToGraphIdx.at(iupacGetDemoteParentRingIndigoIdx())
                            : -1;
                    for (int rRoot : realComponentRoots) {
                        std::set<int> rUnion;
                        for (int ri : componentsMC[rRoot]) {
                            for (int a : allRingsIndigo[ri]) {
                                if (indigoToGraphIdx.count(a)) rUnion.insert(indigoToGraphIdx.at(a));
                            }
                        }
                        auto sr = iupacRingSeniorityRank(env, rUnion);
                        bool hasHet = false;
                        int exoCnt = 0;
                        int unsatNodeCnt = 0;
                        for (int n : rUnion) {
                            if (g.nodes[n].atomicNumber != 6) hasHet = true;
                            bool hasUnsat = false;
                            for (size_t k = 0; k < g.nodes[n].neighbors.size(); ++k) {
                                int nei = g.nodes[n].neighbors[k];
                                if (!rUnion.count(nei) && g.nodes[nei].atomicNumber > 1) ++exoCnt;
                                else if (rUnion.count(nei) && (g.nodes[n].bondOrders[k] == 4 || g.nodes[n].bondOrders[k] == 2)) hasUnsat = true;
                            }
                            if (hasUnsat) ++unsatNodeCnt;
                        }
                        bool containsDemoted = (demotedGraphIdx >= 0 && rUnion.count(demotedGraphIdx) > 0);
                        metas.push_back({rRoot, sr.second, hasHet, static_cast<int>(componentsMC[rRoot].size()), static_cast<int>(rUnion.size()), exoCnt, unsatNodeCnt, containsDemoted});
                    }
                    std::sort(metas.begin(), metas.end(), [](const RealCompMeta &a, const RealCompMeta &b) {
                        if (a.groupRank != b.groupRank) return a.groupRank < b.groupRank;
                        if (a.hasHet != b.hasHet) return a.hasHet;
                        if (a.ringCnt != b.ringCnt) return a.ringCnt > b.ringCnt;
                        if (a.nodeCnt != b.nodeCnt) return a.nodeCnt > b.nodeCnt;
                        if (a.exoCnt != b.exoCnt) return a.exoCnt > b.exoCnt;
                        if (a.unsatNodeCnt != b.unsatNodeCnt) return a.unsatNodeCnt > b.unsatNodeCnt;
                        if (a.containsDemoted != b.containsDemoted) return !a.containsDemoted;
                        return a.root < b.root;
                    });
                    realComponentRoots.clear();
                    for (const auto &m : metas) realComponentRoots.push_back(m.root);

                    auto buildCompGraphUnion = [&](int rRoot) {
                        std::set<int> rUnion;
                        for (int ri : componentsMC[rRoot]) {
                            for (int a : allRingsIndigo[ri]) {
                                if (indigoToGraphIdx.count(a)) rUnion.insert(indigoToGraphIdx.at(a));
                            }
                        }
                        return rUnion;
                    };
                    for (size_t i = 0; i < metas.size(); ++i) {
                        for (size_t j = i + 1; j < metas.size(); ++j) {
                            if (metas[i].groupRank != metas[j].groupRank ||
                                metas[i].ringCnt != metas[j].ringCnt ||
                                metas[i].nodeCnt != metas[j].nodeCnt) {
                                continue;
                            }
                            IupacResult multRes = iupacTryNameSymmetricMultiplicativePair(env, 
                                buildCompGraphUnion(metas[i].root), buildCompGraphUnion(metas[j].root));
                            if (multRes.success) { mc.earlyResult = multRes; return false; }
                        }
                    }
                }

            return true;
        }
        }
    return false;
}

void iupacTryFusedOrChainForMultiCompSystem(const FusedRuntimeEnv &env, const MultiCompFusedOrChainQuery &q) {
    const int mol = env.mol;
    const auto &indigoToGraphIdx = env.indigoToGraphIdx;
    const Graph &g = env.g;
    const auto &ensureStereo = env.ensureStereo;
    const auto &computeGraphBondCIP = env.computeGraphBondCIP;
    const auto &allSSSRRings = env.allSSSRRings;
    const auto &sysNodes = q.sysNodes;
    const TwoRingHeteroResult *t2Opt = q.t2Opt;
    const QString &baseNameIn = q.baseNameIn;
    const auto &locantMapIn = q.locantMapIn;
    bool &outOk = q.outOk;
    QString &outName = q.outName;
    const bool requireSeniorGroup = q.requireSeniorGroup;
    const auto &extraHandledStereo = q.extraHandledStereo;
    const auto &extraHandledBonds = q.extraHandledBonds;
    const auto *symCandsOpt = q.symCandsOpt;
    const bool isIndeneNormalize = q.isIndeneNormalize;
                    FunctionalGroupClassification fgcMC = iupacClassifyFunctionalGroupsImpl(ClassifyFGQuery{g, mol, sysNodes, allSSSRRings, env.fg});
                    if (fgcMC.hasEarlyResult) return;
                    if (requireSeniorGroup && fgcMC.combinedWinner == GroupType::NONE) return;

                    if (iupacHasAcyclicChainSeniorGroup(env, sysNodes, fgcMC)) {
                        ParentChoice pChoice = selectSeniorParent(g, sysNodes, allSSSRRings, fgcMC);
                        if (pChoice.kind == SeniorParentKind::CHAIN_PARENT) {
                            QString chainName = iupacTryChainParentWithRingAndNSub(env, sysNodes, fgcMC);
                            if (chainName.isEmpty() &&
                                (fgcMC.combinedWinner == GroupType::SULFONAMIDE ||
                                 fgcMC.combinedWinner == GroupType::SULFINAMIDE)) {
                                IupacResult chainDispRes;
                                if (iupacRunChainParentSeniorDispatch(env, sysNodes, fgcMC, chainDispRes) && chainDispRes.success) {
                                    chainName = chainDispRes.name;
                                }
                            }
                            if (!chainName.isEmpty()) {
                                outOk = true;
                                outName = chainName;
                            }
                            return;
                        }
                    }

                    PreparedFusedContext prep = iupacPrepareFusedParentContext(env, sysNodes, fgcMC);
                    if (!prep.supported) return;

                    if (t2Opt) {
                        std::set<int> principalBearingNodes(prep.ctx.principalRingAtoms.begin(), prep.ctx.principalRingAtoms.end());
                        std::set<int> substituentBearingNodes;
                        for (const auto &es : prep.extraSubs) substituentBearingNodes.insert(es.first);
                        for (int n : sysNodes) {
                            for (int nei : g.nodes[n].neighbors) {
                                if (!sysNodes.count(nei) && g.nodes[nei].atomicNumber != 1 &&
                                    !prep.ctx.handledExocyclicNeighbors.count(nei)) {
                                    substituentBearingNodes.insert(n);
                                }
                            }
                        }
                        std::set<int> hydroSet(t2Opt->hydroNodes.begin(), t2Opt->hydroNodes.end());
                        PeripheralNumberingOptions pnOpts;
                        pnOpts.substituentBearingNodes = substituentBearingNodes;
                        pnOpts.preferIndicatedHydrogenLocant = t2Opt->needsIndicatedH;
                        pnOpts.principalGroupBearingNodes = principalBearingNodes;
                        pnOpts.hydroLocantBearingNodes = hydroSet;
                        pnOpts.mol = mol;
                        pnOpts.allSSSRRings = &allSSSRRings;
                        pnOpts.ignoredExocyclicNeighbors = prep.ctx.handledExocyclicNeighbors;
                        for (const auto &es : prep.extraSubs) pnOpts.substituentCitationKeys[es.first].push_back(alphabetizationKey(es.second).toLower());
                        std::map<int, QString> periphMap = computePeripheralNumbering(
                            g, t2Opt->ring1Nodes, t2Opt->ring2Nodes, t2Opt->bhA, t2Opt->bhB, pnOpts);
                        QString effBase;
                        if (periphMap.empty() || !formatTwoRingHeteroBaseName(*t2Opt, periphMap, effBase)) return;
                        QString fullNameMC, errMC;
                        auto applyAddedH = [&](QString &fn) {
                            if (t2Opt->addedHNode != -1 && periphMap.count(t2Opt->addedHNode) &&
                                prep.ctx.suffixWord == "one" && prep.ctx.principalRingAtoms.size() == 1 &&
                                fn.endsWith("-one")) {
                                fn.chop(4);
                                fn += QString("(%1H)-one").arg(periphMap.at(t2Opt->addedHNode));
                            }
                        };
                        if (iupacAssembleFusedParentNameWithStereo(env, FusedAssembleQuery{effBase, periphMap, prep, sysNodes, fullNameMC, errMC, {},
                                                              extraHandledStereo, extraHandledBonds, applyAddedH})) {
                            outOk = true;
                            outName = fullNameMC;
                        }
                    } else {
                        QString chosenBase = baseNameIn;
                        std::map<int, QString> chosenLocMap = locantMapIn;
                        if (symCandsOpt && symCandsOpt->size() > 1) {
                            struct McSymScore {
                                std::vector<QString> pLocs;
                                std::vector<QString> allSubLocs;
                                std::vector<QString> alphaSubLocs;
                                QString fullName;
                                QString baseName;
                                std::map<int, QString> locMap;
                            };
                            std::optional<McSymScore> bestSym;
                            ensureStereo();
                            const std::map<std::pair<int, int>, QChar> symBondCIP = computeGraphBondCIP();
                            auto vecLocLess = [&](const std::vector<QString> &a, const std::vector<QString> &b) {
                                return std::lexicographical_compare(a.begin(), a.end(), b.begin(), b.end(), locantLess);
                            };
                            for (const auto &cand : *symCandsOpt) {
                                std::map<int, QString> cLocMap;
                                for (const auto &kv : cand.locantMap) {
                                    if (indigoToGraphIdx.count(kv.first)) {
                                        cLocMap[indigoToGraphIdx.at(kv.first)] = kv.second;
                                    }
                                }
                                if (cLocMap.size() != sysNodes.size()) continue;
                                QString candBase = (isIndeneNormalize && cand.baseName == "indene")
                                    ? QStringLiteral("1H-indene") : cand.baseName;
                                QString tmpName, tmpErr;
                                std::vector<QString> pLocs, allSubLocs, alphaSubLocs;
                                std::set<int> cHS = prep.handledStereoIds;
                                cHS.insert(extraHandledStereo.begin(), extraHandledStereo.end());
                                std::set<std::pair<int, int>> cHB = prep.handledBonds;
                                cHB.insert(extraHandledBonds.begin(), extraHandledBonds.end());
                                if (!iupacAssembleFusedParentName(env, FusedAssembleQuery{candBase, cLocMap, prep, sysNodes, tmpName, tmpErr,
                                                             {nullptr, nullptr, nullptr, &cHS, &cHB, &symBondCIP, &pLocs, &allSubLocs, &alphaSubLocs}})) {
                                    continue;
                                }
                                McSymScore sc{std::move(pLocs), std::move(allSubLocs), std::move(alphaSubLocs),
                                              tmpName, candBase, std::move(cLocMap)};
                                auto betterSym = [&](const McSymScore &a, const McSymScore &b) {
                                    if (a.pLocs != b.pLocs) return vecLocLess(a.pLocs, b.pLocs);
                                    if (a.allSubLocs != b.allSubLocs) return vecLocLess(a.allSubLocs, b.allSubLocs);
                                    if (a.alphaSubLocs != b.alphaSubLocs) return vecLocLess(a.alphaSubLocs, b.alphaSubLocs);
                                    return a.fullName < b.fullName;
                                };
                                if (!bestSym || betterSym(sc, *bestSym)) {
                                    bestSym = std::move(sc);
                                }
                            }
                            if (!bestSym) return;
                            chosenBase = bestSym->baseName;
                            chosenLocMap = bestSym->locMap;
                        }
                        QString fullNameMC, errMC;
                        if (iupacAssembleFusedParentNameWithStereo(env, FusedAssembleQuery{chosenBase, chosenLocMap, prep, sysNodes, fullNameMC, errMC, {},
                                                              extraHandledStereo, extraHandledBonds})) {
                            outOk = true;
                            outName = fullNameMC;
                        }
                    }
}

} // namespace iupac_core
