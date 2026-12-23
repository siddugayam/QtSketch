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

bool iupacScoreAndSelectAcyclicPath(const FusedRuntimeEnv &env, const AcyclicDispatchInput &in, AcyclicWorkState &st) {
    const int mol = env.mol;
    const Graph &g = env.g;
    auto &stereoByGraphId = env.stereoByGraphId;
    const auto &ensureStereo = env.ensureStereo;
    const auto &allSSSRNodes = env.allSSSRNodes;
    const auto &allSSSRRings = env.allSSSRRings;
    const auto &carbonSulfonamide = env.fg.carbonSulfonamide;
    const auto &carbonSulfinamide = env.fg.carbonSulfinamide;
    const auto &thioetherSulfurs = env.thioetherSulfurs;
    const auto &sulfoxideSulfurs = env.sulfoxideSulfurs;
    const auto &sulfoneSulfurs = env.sulfoneSulfurs;
    const auto &disulfideSulfurs = env.disulfideSulfurs;
    const auto &selenoetherSeleniums = env.selenoetherSeleniums;
    const auto &selenoxideSeleniums = env.selenoxideSeleniums;
    const auto &selenoneSeleniums = env.selenoneSeleniums;
    const auto &telluroetherTelluriums = env.telluroetherTelluriums;
    const auto &telluroxideTelluriums = env.telluroxideTelluriums;
    const auto &telluroneTelluriums = env.telluroneTelluriums;
    const auto &ringSubstituentInfos = in.ringSubstituentInfos;
    const auto &allRingSubstituentNodes = in.allRingSubstituentNodes;
    auto &winningType = st.winningType;
    auto &principalCarbons = st.principalCarbons;
    auto &topPaths = st.topPaths;
    auto &directedSignatures = st.directedSignatures;
    auto &demotedRingCompNodes = st.demotedRingCompNodes;
    auto &bestSig = st.bestSig;
    auto &graphIdToLocant = st.graphIdToLocant;
    auto &branchBondStereo = st.branchBondStereo;
    auto &handledBranchStereoIds = st.handledBranchStereoIds;
    auto &handledBranchBonds = st.handledBranchBonds;
    auto &stereoRes = st.stereoRes;
    auto &parentChain = st.parentChain;
    auto &chainSet = st.chainSet;
    auto &locantSubstituents = st.locantSubstituents;
        using PathSignature = AcyclicPathSignature;
        for (const auto &p : topPaths) {
            std::vector<std::vector<int>> dirs = {p};
            if (p.size() > 1) {
                std::vector<int> revP = p;
                std::reverse(revP.begin(), revP.end());
                dirs.push_back(revP);
            }

            for (const auto &dChain : dirs) {
                PathSignature sig;
                sig.parentChain = dChain;
                std::set<int> dChainSet(dChain.begin(), dChain.end());

                for (size_t i = 0; i < dChain.size(); ++i) {
                    int c = dChain[i];
                    int locant = static_cast<int>(i + 1);
                    bool isPrincipalC = principalCarbons.count(c) > 0;

                    if (isPrincipalC) {
                        std::set<int> skipSet = dChainSet;
                        skipSet.insert(allSSSRNodes.begin(), allSSSRNodes.end());
                        int nReps = countPrincipalGroupsOnCarbon(winningType, g, c, skipSet);
                        for (int rep = 0; rep < nReps; ++rep) {
                            sig.principalLocants.push_back(locant);
                        }
                    }

                    if (i + 1 < dChain.size()) {
                        int nextC = dChain[i+1];
                        for (size_t k = 0; k < g.nodes[c].neighbors.size(); ++k) {
                            if (g.nodes[c].neighbors[k] == nextC) {
                                int bo = g.nodes[c].bondOrders[k];
                                if (bo == 2) sig.doubleBondLocants.push_back(locant);
                                else if (bo == 3) sig.tripleBondLocants.push_back(locant);
                                break;
                            }
                        }
                    }

                    for (int nei : g.nodes[c].neighbors) {
                        if (dChainSet.count(nei)) continue;
                        if (!demotedRingCompNodes.empty() && demotedRingCompNodes.count(nei)) {
                            sig.touchesDemotedRing = true;
                        }
                        sig.substituentLocants.push_back(locant);

                        int nz = g.nodes[nei].atomicNumber;
                        QString subName;
                        if (isPrincipalC && (nz == 7 || nz == 8)) {
                        } else if ((nz == 9 || nz == 17 || nz == 35 || nz == 53) &&
                                   g.nodes[nei].neighbors.size() == 1 && g.nodes[nei].bondOrders[0] == 1) {
                            subName = halogenPrefix(nz);
                        } else if (allRingSubstituentNodes.count(nei)) {
                            for (const auto &info : ringSubstituentInfos) {
                                if (info.ringNodes.count(nei) && (info.attachmentChainCarbon < 0 || info.attachmentChainCarbon == c)) {
                                    subName = info.prefixName;
                                    break;
                                }
                            }
                            if (subName.startsWith("(")) subName = subName.mid(1);
                        } else if ((nz == 8 || nz == 16 || nz == 34 || nz == 52) && isChalcogenocyanateChalcogen(g, nei, c)) {
                            subName = chalcogenocyanatePrefixForZ(nz);
                        } else if (nz == 8 || nz == 7) {
                            subName = (nz == 8) ? "hydroxy" : "amino";
                        } else if (nz == 6) {
                            subName = nameBranchGraph({g, nei, c, allSSSRRings, dChainSet, {}, nullptr, mol});
                            if (subName.startsWith("(")) subName = subName.mid(1);
                        }
                        if (!subName.isEmpty()) {
                            sig.namedSubstituents.push_back({subName, locant});
                        }
                    }
                }
                std::sort(sig.principalLocants.begin(), sig.principalLocants.end());
                std::sort(sig.doubleBondLocants.begin(), sig.doubleBondLocants.end());
                std::sort(sig.tripleBondLocants.begin(), sig.tripleBondLocants.end());
                std::sort(sig.substituentLocants.begin(), sig.substituentLocants.end());
                directedSignatures.push_back(sig);
            }
        }

        if (directedSignatures.size() > 1 && molHasStereoOrCisTrans(mol)) {
            ensureStereo();
        }
        struct PrincNSigInfo {
            int hasChargedNei = 0;
            int hasUnsatPrincN = 0;
            int hasAcylOnPrincN = 0;
            int negPrincSubNCount = 0;
            std::vector<int> nSubLocants;
            std::vector<std::pair<QString, int>> namedNSubs;
        };
        std::map<const PathSignature *, PrincNSigInfo> princNCache;
        std::set<int> princNSssrNodes;
        for (const auto &r : allSSSRRings) princNSssrNodes.insert(r.begin(), r.end());
        ChalcogenOxidationSets princNChalc{
            thioetherSulfurs, sulfoxideSulfurs, sulfoneSulfurs,
            selenoetherSeleniums, selenoxideSeleniums, selenoneSeleniums,
            telluroetherTelluriums, telluroxideTelluriums, telluroneTelluriums,
            disulfideSulfurs
        };
        const bool needPrincNBondStereo = (directedSignatures.size() > 1 && !principalCarbons.empty() && molHasStereoOrCisTrans(mol));
        const std::map<std::pair<int, int>, QChar> emptyPrincNBondStereo;
        const std::map<std::pair<int, int>, QChar> *princNBondStereoPtr = &emptyPrincNBondStereo;
        bool princNBondStereoReady = !needPrincNBondStereo;
        auto getPrincNInfo = [&](const PathSignature &sig) -> const PrincNSigInfo & {
            auto it = princNCache.find(&sig);
            if (it != princNCache.end()) return it->second;
            PrincNSigInfo info;
            if (!principalCarbons.empty()) {
                if (!princNBondStereoReady) {
                    princNBondStereoPtr = &env.computeGraphBondCIP();
                    princNBondStereoReady = true;
                }
                const std::set<int> cSet(sig.parentChain.begin(), sig.parentChain.end());
                std::set<int> dummyNS;
                std::set<std::pair<int, int>> dummyNB;
                int princSubNCount = 0;
                for (size_t i = 0; i < sig.parentChain.size(); ++i) {
                    const int c = sig.parentChain[i];
                    const int loc = static_cast<int>(i + 1);
                    const bool isPrinc = principalCarbons.count(c) > 0;
                    for (size_t k = 0; k < g.nodes[c].neighbors.size(); ++k) {
                        const int nei = g.nodes[c].neighbors[k];
                        const int order = g.nodes[c].bondOrders[k];
                        if (cSet.count(nei) || g.nodes[nei].atomicNumber <= 1) continue;
                        if (mol >= 0 && g.nodes[nei].indigoIdx >= 0) {
                            int chg = 0;
                            const int aH = indigoGetAtom(mol, g.nodes[nei].indigoIdx);
                            if (aH >= 0) { indigoGetCharge(aH, &chg); indigoFree(aH); }
                            if (chg != 0) info.hasChargedNei = 1;
                        }
                        if (!isPrinc || !isPrincipalGroupHeteroNeighbor(winningType, g, c, nei, order)) continue;
                        const int nz = g.nodes[nei].atomicNumber;
                        std::vector<std::pair<int, int>> nAtoms;
                        if (nz == 7) {
                            nAtoms.push_back({nei, c});
                        } else if (nz == 16 && (winningType == GroupType::SULFONAMIDE || winningType == GroupType::SULFINAMIDE)) {
                            for (size_t sk = 0; sk < g.nodes[nei].neighbors.size(); ++sk) {
                                const int sn = g.nodes[nei].neighbors[sk];
                                if (g.nodes[sn].atomicNumber == 7 && g.nodes[nei].bondOrders[sk] == 1) {
                                    nAtoms.push_back({sn, nei});
                                }
                            }
                        }
                        for (const auto &np : nAtoms) {
                            bool hasExt = false;
                            for (size_t nk = 0; nk < g.nodes[np.first].neighbors.size(); ++nk) {
                                const int n2 = g.nodes[np.first].neighbors[nk];
                                if (g.nodes[np.first].bondOrders[nk] > 1) info.hasUnsatPrincN = 1;
                                if (n2 == np.second || g.nodes[n2].atomicNumber <= 1) continue;
                                hasExt = true;
                                if (g.nodes[n2].atomicNumber == 6 && !princNSssrNodes.count(n2)) {
                                    for (size_t nk2 = 0; nk2 < g.nodes[n2].neighbors.size(); ++nk2) {
                                        const int n3 = g.nodes[n2].neighbors[nk2];
                                        if (g.nodes[n2].bondOrders[nk2] == 2 &&
                                            (g.nodes[n3].atomicNumber == 8 || g.nodes[n3].atomicNumber == 16)) {
                                            info.hasAcylOnPrincN = -1;
                                        }
                                    }
                                }
                                info.nSubLocants.push_back(loc);
                                QString nSub;
                                if (g.nodes[n2].atomicNumber == 8 && g.nodes[n2].neighbors.size() == 1) {
                                    nSub = QStringLiteral("hydroxy");
                                } else {
                                    nSub = iupacNameBranchGraph(BranchGraphQuery{
                                        g, n2, np.first, allSSSRRings, cSet, stereoByGraphId, &dummyNS, mol, *princNBondStereoPtr, &dummyNB});
                                    if (!nSub.isEmpty()) {
                                        nSub = iupacSpliceAcyclicBranchStereoImpl(SpliceBranchStereoQuery{
                                            nSub, g, n2, np.first, allSSSRRings, stereoByGraphId, &dummyNS, *princNBondStereoPtr, &dummyNB});
                                    } else {
                                        std::set<int> nForbid = cSet;
                                        nForbid.insert(np.first);
                                        if (np.second != c) nForbid.insert(np.second);
                                        bool dummyErr = false;
                                        SubstituentContext nCtx{
                                            g, mol, allSSSRRings, princNChalc, carbonSulfonamide, carbonSulfinamide,
                                            stereoByGraphId, ensureStereo, &dummyNS, princNBondStereoPtr, &dummyNB, &nForbid, &dummyErr, false};
                                        nSub = nameSubstituentSubtree(n2, np.first, nForbid, nCtx);
                                        if (dummyErr) nSub.clear();
                                    }
                                }
                                if (!nSub.isEmpty()) info.namedNSubs.push_back({nSub, loc});
                            }
                            if (hasExt) ++princSubNCount;
                        }
                    }
                }
                info.negPrincSubNCount = -princSubNCount;
                std::sort(info.nSubLocants.begin(), info.nSubLocants.end());
            }
            return princNCache.emplace(&sig, std::move(info)).first->second;
        };
        auto cmpSection5Sig = [&](const PathSignature &a, const PathSignature &b) {
            if (a.touchesDemotedRing != b.touchesDemotedRing) return !a.touchesDemotedRing;
            if (a.principalLocants != b.principalLocants) return a.principalLocants < b.principalLocants;
            if (a.doubleBondLocants != b.doubleBondLocants) return a.doubleBondLocants < b.doubleBondLocants;
            if (a.tripleBondLocants != b.tripleBondLocants) return a.tripleBondLocants < b.tripleBondLocants;
            if (a.substituentLocants != b.substituentLocants) return a.substituentLocants < b.substituentLocants;

            const PrincNSigInfo &na = getPrincNInfo(a);
            const PrincNSigInfo &nb = getPrincNInfo(b);
            if (na.hasChargedNei != nb.hasChargedNei) return na.hasChargedNei < nb.hasChargedNei;
            if (na.hasUnsatPrincN != nb.hasUnsatPrincN) return na.hasUnsatPrincN < nb.hasUnsatPrincN;
            if (na.hasAcylOnPrincN != nb.hasAcylOnPrincN) return na.hasAcylOnPrincN < nb.hasAcylOnPrincN;
            if (na.negPrincSubNCount != nb.negPrincSubNCount) return na.negPrincSubNCount < nb.negPrincSubNCount;
            if (na.nSubLocants != nb.nSubLocants) return na.nSubLocants < nb.nSubLocants;

            if (!a.namedSubstituents.empty() || !b.namedSubstituents.empty()) {
                auto aConst = buildConstitutionalAlphabeticalLocantKey(a.namedSubstituents);
                auto bConst = buildConstitutionalAlphabeticalLocantKey(b.namedSubstituents);
                if (aConst != bConst) return aConst < bConst;
            }
            if (!na.namedNSubs.empty() || !nb.namedNSubs.empty()) {
                auto aNC = buildConstitutionalAlphabeticalLocantKey(na.namedNSubs);
                auto bNC = buildConstitutionalAlphabeticalLocantKey(nb.namedNSubs);
                if (aNC != bNC) return aNC < bNC;
            }
            if (!stereoByGraphId.empty()) {
                auto aSt = buildAtomListStereoKey(a.parentChain, stereoByGraphId);
                auto bSt = buildAtomListStereoKey(b.parentChain, stereoByGraphId);
                if (aSt != bSt) return aSt < bSt;
            }
            if (!a.namedSubstituents.empty() || !b.namedSubstituents.empty()) {
                auto aKey = buildAlphabeticalLocantKey(a.namedSubstituents);
                auto bKey = buildAlphabeticalLocantKey(b.namedSubstituents);
                if (aKey != bKey) return aKey < bKey;
            }
            if (!na.namedNSubs.empty() || !nb.namedNSubs.empty()) {
                auto aNK = buildAlphabeticalLocantKey(na.namedNSubs);
                auto bNK = buildAlphabeticalLocantKey(nb.namedNSubs);
                if (aNK != bNK) return aNK < bNK;
            }
            return false;
        };
        auto bestIt = std::min_element(directedSignatures.begin(), directedSignatures.end(), cmpSection5Sig);

        if (directedSignatures.empty() || bestIt == directedSignatures.end()) {
            { st.earlyResult = IupacResult{false, "", "Could not determine a valid parent chain for this structure."}; return false; }
        }
        std::vector<const PathSignature *> tiedBest;
        for (const auto &sig : directedSignatures) {
            if (!cmpSection5Sig(sig, *bestIt) && !cmpSection5Sig(*bestIt, sig)) {
                tiedBest.push_back(&sig);
            }
        }
        bestSig = *bestIt;
        if (tiedBest.size() > 1) {
            ensureStereo();
            ChalcogenOxidationSets tieChalc{
                thioetherSulfurs, sulfoxideSulfurs, sulfoneSulfurs,
                selenoetherSeleniums, selenoxideSeleniums, selenoneSeleniums,
                telluroetherTelluriums, telluroxideTelluriums, telluroneTelluriums,
                disulfideSulfurs
            };
            using TopoEntry = std::tuple<int, int, int, int>; // dist, atomicNumber, heavyDeg, parentBondOrder
            auto buildSubtreeTopoSig = [&](int root, int blocked) {
                std::vector<TopoEntry> sig;
                std::set<int> vis{root, blocked};
                int pOrder = 1;
                for (size_t k = 0; k < g.nodes[root].neighbors.size(); ++k) {
                    if (g.nodes[root].neighbors[k] == blocked) { pOrder = g.nodes[root].bondOrders[k]; break; }
                }
                std::vector<std::tuple<int, int, int>> q{{root, 0, pOrder}};
                for (size_t qi = 0; qi < q.size(); ++qi) {
                    int u = std::get<0>(q[qi]);
                    int dist = std::get<1>(q[qi]);
                    int ord = std::get<2>(q[qi]);
                    int hDeg = 0;
                    for (int v : g.nodes[u].neighbors) if (g.nodes[v].atomicNumber > 1) ++hDeg;
                    sig.push_back({dist, g.nodes[u].atomicNumber, hDeg, ord});
                    if (dist >= 8 || sig.size() >= 128) continue;
                    for (size_t k = 0; k < g.nodes[u].neighbors.size(); ++k) {
                        int v = g.nodes[u].neighbors[k];
                        if (g.nodes[v].atomicNumber > 1 && vis.insert(v).second) {
                            q.push_back({v, dist + 1, g.nodes[u].bondOrders[k]});
                        }
                    }
                }
                std::sort(sig.begin(), sig.end());
                return sig;
            };
            std::set<int> sssrNodeSet;
            for (const auto &r : allSSSRRings) sssrNodeSet.insert(r.begin(), r.end());
            using ChainTieKey = std::tuple<
                int, // 0 if all direct neighbors of parentChain are neutral, 1 if any has formalCharge != 0
                int, // 0 if no principal-N neighbor has multiple bonds (e.g. =N-), 1 if any does
                int, // -1 if principal-N is attached to an acyclic acyl/thioacyl carbon (C=O / C=S), 0 otherwise
                int, // negative count of principal-N atoms with external heavy substituents
                std::vector<int>, // sorted locants of external heavy substituents on principal-N atoms
                std::vector<std::tuple<QString, int, QString>>, // alphabetical N-substituent tie key
                std::vector<std::tuple<int, QString, QString>>, // expanded hetero/ether substituent names
                std::vector<std::tuple<int, int, std::vector<TopoEntry>>> // isomorphic graph signature fallback
            >;
            auto buildChainTieKey = [&](const PathSignature &sig) -> ChainTieKey {
                std::set<int> cSet(sig.parentChain.begin(), sig.parentChain.end());
                std::set<int> dummyStereo;
                std::set<std::pair<int, int>> dummyBonds;
                bool dummyErr = false;
                std::map<std::pair<int, int>, QChar> emptyBondStereo;
                const auto &tieBondStereo = molHasStereoOrCisTrans(mol) ? env.computeGraphBondCIP() : emptyBondStereo;
                SubstituentContext tieCtx{
                    g, mol, allSSSRRings, tieChalc,
                    carbonSulfonamide, carbonSulfinamide,
                    stereoByGraphId, ensureStereo, &dummyStereo,
                    &tieBondStereo, &dummyBonds,
                    &cSet, &dummyErr, false
                };
                int hasChargedNei = 0;
                int hasUnsatPrincN = 0;
                int hasAcylOnPrincN = 0;
                int princSubNCount = 0;
                std::vector<int> princNSubLocs;
                std::vector<std::tuple<QString, int, QString>> princNAlpha;
                std::vector<std::tuple<int, QString, QString>> namedHetero;
                std::vector<std::tuple<int, int, std::vector<TopoEntry>>> topoList;
                for (size_t i = 0; i < sig.parentChain.size(); ++i) {
                    int c = sig.parentChain[i];
                    int loc = static_cast<int>(i + 1);
                    bool isPrinc = principalCarbons.count(c) > 0;
                    for (size_t k = 0; k < g.nodes[c].neighbors.size(); ++k) {
                        int nei = g.nodes[c].neighbors[k];
                        if (cSet.count(nei) || g.nodes[nei].atomicNumber <= 1) continue;
                        if (mol >= 0 && g.nodes[nei].indigoIdx >= 0) {
                            int chg = 0;
                            int aH = indigoGetAtom(mol, g.nodes[nei].indigoIdx);
                            if (aH >= 0) { indigoGetCharge(aH, &chg); indigoFree(aH); }
                            if (chg != 0) hasChargedNei = 1;
                        }
                        int nz = g.nodes[nei].atomicNumber;
                        topoList.push_back({loc, nz, buildSubtreeTopoSig(nei, c)});
                        if (isPrinc && nz == 7) {
                            bool hasExt = false;
                            for (size_t nk = 0; nk < g.nodes[nei].neighbors.size(); ++nk) {
                                int n2 = g.nodes[nei].neighbors[nk];
                                if (g.nodes[nei].bondOrders[nk] > 1) hasUnsatPrincN = 1;
                                if (n2 != c && g.nodes[n2].atomicNumber > 1) {
                                    hasExt = true;
                                    princNSubLocs.push_back(loc);
                                    std::set<int> ef = cSet;
                                    ef.insert(nei);
                                    const QString nSub = nameSubstituentSubtree(n2, nei, ef, tieCtx);
                                    princNAlpha.push_back({alphabetizationKey(nSub).toLower(), loc, nSub});
                                    if (g.nodes[n2].atomicNumber == 6 && !sssrNodeSet.count(n2)) {
                                        for (size_t nk2 = 0; nk2 < g.nodes[n2].neighbors.size(); ++nk2) {
                                            int n3 = g.nodes[n2].neighbors[nk2];
                                            if (g.nodes[n2].bondOrders[nk2] == 2 &&
                                                (g.nodes[n3].atomicNumber == 8 || g.nodes[n3].atomicNumber == 16)) {
                                                hasAcylOnPrincN = -1;
                                            }
                                        }
                                    }
                                }
                            }
                            if (hasExt) ++princSubNCount;
                        }
                        QString expName;
                        if (nz == 8 && g.nodes[c].bondOrders[k] == 1 && st.etherOxygens.count(nei)) {
                            int alkNei = -1;
                            for (int oNei : g.nodes[nei].neighbors) {
                                if (oNei != c && g.nodes[oNei].atomicNumber > 1) { alkNei = oNei; break; }
                            }
                            if (alkNei != -1) {
                                std::set<int> ef = cSet;
                                ef.insert(nei);
                                expName = nameSubstituentSubtree(alkNei, nei, ef, tieCtx);
                            }
                        } else if (!isPrinc && nz == 7) {
                            int heavyNei = 0;
                            for (int n2 : g.nodes[nei].neighbors) if (g.nodes[n2].atomicNumber > 1) ++heavyNei;
                            if (heavyNei > 1) {
                                expName = nameSubstituentSubtree(nei, c, cSet, tieCtx);
                            }
                        }
                        if (!expName.isEmpty()) {
                            namedHetero.push_back({loc, alphabetizationKey(expName).toLower(), expName});
                        }
                    }
                }
                std::sort(princNSubLocs.begin(), princNSubLocs.end());
                std::sort(princNAlpha.begin(), princNAlpha.end());
                std::sort(namedHetero.begin(), namedHetero.end());
                std::sort(topoList.begin(), topoList.end());
                return {hasChargedNei, hasUnsatPrincN, hasAcylOnPrincN, -princSubNCount, std::move(princNSubLocs), std::move(princNAlpha), std::move(namedHetero), std::move(topoList)};
            };
            bool haveBestKey = false;
            ChainTieKey bestTieKey;
            for (const PathSignature *candPtr : tiedBest) {
                ChainTieKey k = buildChainTieKey(*candPtr);
                if (!haveBestKey || k < bestTieKey) {
                    haveBestKey = true;
                    bestTieKey = std::move(k);
                    bestSig = *candPtr;
                }
            }
        }
        ensureStereo();
        graphIdToLocant.clear();
        for (size_t i = 0; i < bestSig.parentChain.size(); ++i) {
            graphIdToLocant[bestSig.parentChain[i]] = static_cast<int>(i + 1);
        }
        branchBondStereo.clear();
        StereoResult ezRes = iupacProcessDoubleBondStereoImpl(DoubleBondStereoQuery{mol, g, allRingSubstituentNodes, graphIdToLocant, stereoByGraphId, branchBondStereo, false, allSSSRNodes});
        if (!ezRes.ok) {
            { st.earlyResult = IupacResult{false, "", ezRes.error}; return false; }
        }
        handledBranchStereoIds.clear();
        handledBranchBonds.clear();
        stereoRes = {};

        parentChain = bestSig.parentChain;
        chainSet = std::set<int>(parentChain.begin(), parentChain.end());

        locantSubstituents.clear();
    return true;
}

} // namespace iupac_core
