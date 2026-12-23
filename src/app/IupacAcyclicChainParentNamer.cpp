#include "IupacCoreInternal.h"
#include "NameAssembly.h"
#include <algorithm>
#include <climits>

namespace iupac_core {

// nameAcyclicChainParentWithSubstituents (Phase 54): the generalized acyclic
// chain-parent namer backing the P-44.1.1 chain-wins case for every principal
// GroupType the pure-acyclic path already names (ACID, AMIDE, NITRILE,
// ALDEHYDE, KETONE, ALCOHOL, THIOL, AMINE). It mirrors nameAcidChainFrom's
// chain walk + lowest-locant selection + prefix/infix formatting, with three
// generalizations: (a) the DFS is seeded from every winning-class principal
// carbon (a ketone/alcohol may sit mid-chain; a diol/diamine has two); (b)
// principalLocants is a real computed list, not hardcoded {1}; (c) both
// directions of every maximal candidate chain are considered, the lowest
// principal-locant set winning. The suffix always comes from the shared
// principalGroupSuffix helper so the per-class suffix table stays single-copy.
// `extraSubstituents` injects an attached ring as a substituent prefix exactly
// as in nameAcidChainFrom; `excludeNodes` keeps the walk acyclic (e.g. ring
// atoms). Returns the full name on success, or "" on failure.
QString iupacNameAcyclicChainParentImpl(const AcyclicChainParentQuery &q)
{
    const auto &g = q.g;
    const auto &seedCarbons = q.seedCarbons;
    const auto &principalCarbons = q.principalCarbons;
    const auto &excludeNodes = q.excludeNodes;
    const auto &extraSubstituents = q.extraSubstituents;
    GroupType winningType = q.winningType;
    int acylHalideHalogenZ = q.acylHalideHalogenZ;
    int mol = q.mol;
    const auto &allIndependentRings = q.allIndependentRings;
    const auto &stereoByGraphId = q.stereoByGraphId;
    std::set<int> *handledBranchStereoIds = q.handledBranchStereoIds;
    const auto &branchBondStereo = q.branchBondStereo;
    std::set<std::pair<int, int>> *handledBranchBonds = q.handledBranchBonds;
    std::map<int, int> *outNodeLocants = q.outNodeLocants;
    if (seedCarbons.empty()) return "";
    std::vector<std::vector<int>> candidatePaths;
    for (int startCarbon : seedCarbons) {
        if (startCarbon < 0 || startCarbon >= static_cast<int>(g.nodes.size())) return "";
        if (g.nodes[startCarbon].atomicNumber != 6) return "";

        // This function names genuinely acyclic chains only. Reject outright (return "")
        // if the reachable branch touches any ring/aromatic atom at all -- e.g. a
        // benzhydryl branch's phenyl rings -- rather than silently exploring partway into
        // a ring and producing a nonsense chain length. The caller (nameRingAsSubstituent
        // et al.) already falls back to the correct, ring-aware nameBranchGraph whenever
        // this function returns "".
        {
            std::vector<int> reachParent(g.nodes.size(), -2);
            std::vector<int> stack = {startCarbon};
            reachParent[startCarbon] = -1;
            while (!stack.empty()) {
                int curr = stack.back();
                stack.pop_back();
                for (size_t k = 0; k < g.nodes[curr].neighbors.size(); ++k) {
                    if (g.nodes[curr].bondOrders[k] == 4) return "";
                }
                for (size_t k = 0; k < g.nodes[curr].neighbors.size(); ++k) {
                    int nei = g.nodes[curr].neighbors[k];
                    if (g.nodes[nei].atomicNumber == 6 && !excludeNodes.count(nei)) {
                        if (reachParent[nei] == -2) {
                            reachParent[nei] = curr;
                            stack.push_back(nei);
                        } else if (nei != reachParent[curr]) {
                            return ""; // Non-aromatic carbon cycle reached
                        }
                    }
                }
            }
        }

        std::vector<int> currentPath = {startCarbon};
        std::vector<bool> visited(g.nodes.size(), false);
        visited[startCarbon] = true;
        constexpr size_t kMaxCandidatePaths = 4096;

        auto dfs = [&](auto self, int curr) -> void {
            if (candidatePaths.size() >= kMaxCandidatePaths) return;
            candidatePaths.push_back(currentPath);
            for (int nei : g.nodes[curr].neighbors) {
                if (candidatePaths.size() >= kMaxCandidatePaths) return;
                if (g.nodes[nei].atomicNumber == 6 && !excludeNodes.count(nei) && !visited[nei]) {
                    visited[nei] = true;
                    currentPath.push_back(nei);
                    self(self, nei);
                    currentPath.pop_back();
                    visited[nei] = false;
                }
            }
        };
        dfs(dfs, startCarbon);
    }

    if (candidatePaths.empty()) return "";

    // Phase 54: combine complementary single-seed paths for mid-chain
    // principal groups (ketone, alcohol, amine) where the principal
    // carbon sits between two chain extensions.  Each DFS path goes
    // out-and-back from the seed; we merge pairs that diverge at step 1.
    // Group by seed carbon
    auto countPathPrincipals = [&](const std::vector<int> &p) -> int {
        int pCount = 0;
        std::set<int> skipSet(p.begin(), p.end());
        skipSet.insert(excludeNodes.begin(), excludeNodes.end());
        for (int c : p) {
            if (principalCarbons.count(c)) {
                pCount += countPrincipalGroupsOnCarbon(winningType, g, c, skipSet);
            }
        }
        return pCount;
    };

    std::map<int, std::vector<std::vector<int>>> pathsBySeed;
    for (const auto &p : candidatePaths) pathsBySeed[p[0]].push_back(p);
    for (auto &kv : pathsBySeed) {
        const int seedP = countPathPrincipals({kv.first});
        struct ArmBucket {
            std::pair<int, size_t> bestKey{-1, 0};
            std::vector<std::vector<int>> arms;
        };
        std::map<int, ArmBucket> byFirstStep;
        for (const auto &arm : kv.second) {
            if (arm.size() < 2) continue;
            const std::pair<int, size_t> key{countPathPrincipals(arm) - seedP, arm.size()};
            auto &b = byFirstStep[arm[1]];
            if (key > b.bestKey) { b.bestKey = key; b.arms = {arm}; }
            else if (key == b.bestKey) { b.arms.push_back(arm); }
        }
        std::vector<const ArmBucket *> buckets;
        for (const auto &bkv : byFirstStep) buckets.push_back(&bkv.second);
        std::pair<int, size_t> bestPairKey{-1, 0};
        for (size_t i = 0; i < buckets.size(); ++i) {
            for (size_t j = i + 1; j < buckets.size(); ++j) {
                std::pair<int, size_t> pk{buckets[i]->bestKey.first + buckets[j]->bestKey.first,
                                          buckets[i]->bestKey.second + buckets[j]->bestKey.second};
                if (pk > bestPairKey) bestPairKey = pk;
            }
        }
        for (size_t i = 0; i < buckets.size() && candidatePaths.size() < 4096; ++i) {
            for (size_t j = i + 1; j < buckets.size() && candidatePaths.size() < 4096; ++j) {
                std::pair<int, size_t> pk{buckets[i]->bestKey.first + buckets[j]->bestKey.first,
                                          buckets[i]->bestKey.second + buckets[j]->bestKey.second};
                if (pk != bestPairKey) continue;
                for (const auto &a1 : buckets[i]->arms) {
                    for (const auto &a2 : buckets[j]->arms) {
                        if (candidatePaths.size() >= 4096) break;
                        std::vector<int> combined(a2.rbegin(), a2.rend() - 1);
                        combined.insert(combined.end(), a1.begin(), a1.end());
                        candidatePaths.push_back(std::move(combined));
                    }
                }
            }
        }
    }

    int maxPrincipal = -1, maxLength = -1, maxUnsat = -1;
    auto countPathUnsat = [&](const std::vector<int> &p) -> int {
        int uCount = 0;
        for (size_t i = 0; i + 1 < p.size(); ++i) {
            int u = p[i], v = p[i + 1];
            for (size_t k = 0; k < g.nodes[u].neighbors.size(); ++k) {
                if (g.nodes[u].neighbors[k] == v) {
                    if (g.nodes[u].bondOrders[k] > 1) uCount++;
                    break;
                }
            }
        }
        return uCount;
    };
    for (const auto &p : candidatePaths) {
        const int pCount = countPathPrincipals(p);
        const int len = static_cast<int>(p.size());
        const int uCount = countPathUnsat(p);
        if (std::tie(pCount, len, uCount) > std::tie(maxPrincipal, maxLength, maxUnsat)) {
            maxPrincipal = pCount; maxLength = len; maxUnsat = uCount;
        }
    }

    if (maxLength > 100 || maxLength < 1) return "";

    std::vector<std::vector<int>> topPaths;
    for (const auto &p : candidatePaths) {
        if (countPathPrincipals(p) == maxPrincipal &&
            static_cast<int>(p.size()) == maxLength &&
            countPathUnsat(p) == maxUnsat) {
            topPaths.push_back(p);
        }
    }

    struct PathSignature {
        std::vector<int> parentChain;
        std::vector<int> principalLocants;
        std::vector<int> doubleBondLocants;
        std::vector<int> tripleBondLocants;
        std::vector<int> substituentLocants;
        std::vector<int> nSubLocants;
        std::vector<std::pair<QString,int>> namedSubstituents, namedNSubstituents;
        std::set<int> handledStereoIds;
        std::set<std::pair<int, int>> handledBondIds;
        std::set<int> nSubStereoIds;
        std::set<std::pair<int, int>> nSubBondIds;
    };

    ChalcogenOxidationSets acycChalc = classifyChalcogenOxidationStates(g);
    std::map<int, int> acycCarbonSulfonamide, acycCarbonSulfinamide;
    populateCarbonSulfonamides(g, acycCarbonSulfonamide, acycCarbonSulfinamide);

    std::vector<PathSignature> directedSignatures;

    for (const auto &dChain0 : topPaths) {
        // Phase 54 generalization (c): consider both directions of every
        // maximal candidate chain; the lowest principal-locant set wins.
        std::vector<std::vector<int>> dirs = {dChain0};
        if (dChain0.size() > 1) {
            std::vector<int> revP = dChain0;
            std::reverse(revP.begin(), revP.end());
            dirs.push_back(revP);
        }

        for (const auto &dChain : dirs) {
            PathSignature sig;
            sig.parentChain = dChain;
            std::set<int> chainSet(dChain.begin(), dChain.end());
            std::map<int,int> nodeLocant;
            for (size_t nl = 0; nl < dChain.size(); ++nl) nodeLocant[dChain[nl]] = static_cast<int>(nl + 1);
            bool dirFailed = false;

            for (size_t i = 0; i < dChain.size() && !dirFailed; ++i) {
                int c = dChain[i];
                int locant = static_cast<int>(i + 1);

                // Phase 54 generalization (b): real principal-locant list.
                if (principalCarbons.count(c)) {
                    std::set<int> skipSet = chainSet;
                    skipSet.insert(excludeNodes.begin(), excludeNodes.end());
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

                for (size_t j = 0; j < g.nodes[c].neighbors.size(); ++j) {
                    int nei = g.nodes[c].neighbors[j];
                    int order = g.nodes[c].bondOrders[j];
                    if (chainSet.count(nei)) continue;
                    if (excludeNodes.count(nei)) continue;

                    int nz = g.nodes[nei].atomicNumber;
                    // Phase 54 generalization: skip the principal group's own
                    // heteroatoms at any principal carbon (the =O/-OH of an acid,
                    // the =O of a ketone, the -NH2 of an amine, ...) -- they are
                    // part of the suffix, not substituent prefixes. This subsumes
                    // nameAcidChainFrom's old i==0 acid-O skip via the shared
                    // isPrincipalGroupHeteroNeighbor helper.
                    if (principalCarbons.count(c) &&
                        isPrincipalGroupHeteroNeighbor(winningType, g, c, nei, order)) {
                        std::vector<std::pair<int, int>> nAtoms;
                        if (nz == 7) nAtoms.push_back({nei, c});
                        else if (nz == 16 && (winningType == GroupType::SULFONAMIDE || winningType == GroupType::SULFINAMIDE)) {
                            for (size_t sk = 0; sk < g.nodes[nei].neighbors.size(); ++sk) {
                                int sn = g.nodes[nei].neighbors[sk];
                                if (g.nodes[sn].atomicNumber == 7 && g.nodes[nei].bondOrders[sk] == 1) nAtoms.push_back({sn, nei});
                            }
                        }
                        std::function<void()> noEnsureN;
                        for (const auto &np : nAtoms) {
                            for (int n2 : g.nodes[np.first].neighbors) {
                                if (n2 == np.second || g.nodes[n2].atomicNumber <= 1) continue;
                                sig.nSubLocants.push_back(locant);
                                QString nSub;
                                if (g.nodes[n2].atomicNumber == 8 && g.nodes[n2].neighbors.size() == 1) {
                                    nSub = QStringLiteral("hydroxy");
                                } else {
                                    nSub = iupacNameBranchGraph(BranchGraphQuery{g, n2, np.first, allIndependentRings, chainSet, stereoByGraphId, &sig.nSubStereoIds, mol, branchBondStereo, &sig.nSubBondIds});
                                    if (!nSub.isEmpty()) {
                                        nSub = iupacSpliceAcyclicBranchStereoImpl(SpliceBranchStereoQuery{nSub, g, n2, np.first, allIndependentRings, stereoByGraphId, &sig.nSubStereoIds, branchBondStereo, &sig.nSubBondIds});
                                    } else {
                                        std::set<int> nForbid = chainSet;
                                        nForbid.insert(np.first);
                                        if (np.second != c) nForbid.insert(np.second);
                                        bool dummyErr = false;
                                        SubstituentContext nCtx{g, mol, allIndependentRings, acycChalc, acycCarbonSulfonamide, acycCarbonSulfinamide, stereoByGraphId, noEnsureN, &sig.nSubStereoIds, &branchBondStereo, &sig.nSubBondIds, &nForbid, &dummyErr, true};
                                        nSub = nameSubstituentSubtree(n2, np.first, nForbid, nCtx);
                                        if (dummyErr) nSub.clear();
                                    }
                                }
                                if (nSub.isEmpty()) { dirFailed = true; break; }
                                sig.namedNSubstituents.push_back({nSub, locant});
                            }
                            if (dirFailed) break;
                        }
                        if (dirFailed) break;
                        continue;
                    }

                    QString subName;
                    if ((nz == 9 || nz == 17 || nz == 35 || nz == 53) &&
                        g.nodes[nei].neighbors.size() == 1 && order == 1) {
                        subName = halogenPrefix(nz);
                    } else {
                        std::set<int> acycForbidden = excludeNodes;
                        acycForbidden.insert(chainSet.begin(), chainSet.end());
                        std::function<void()> noEnsureStereo;
                        bool acycSubErr = false;
                        SubstituentContext acycSubCtx{
                            g, mol, allIndependentRings, acycChalc,
                            acycCarbonSulfonamide, acycCarbonSulfinamide,
                            stereoByGraphId, noEnsureStereo, &sig.handledStereoIds,
                            &branchBondStereo, &sig.handledBondIds,
                            &chainSet, &acycSubErr, true
                        };
                        subName = nameSubstituentSubtree(nei, c, acycForbidden, acycSubCtx);
                        if (acycSubErr || subName.isEmpty()) { dirFailed = true; break; }
                    }

                    if (!subName.isEmpty()) {
                        sig.substituentLocants.push_back(locant);
                        sig.namedSubstituents.push_back({subName, locant});
                    }
                }
            }
            if (dirFailed) continue;
            // Inject the extra (ring) substituents the same way nameAcidChainFrom
            // does: bypass the paren-stripping above; the locant is the chain
            // position of the carbon the ring attaches to.
            for (const auto &es : extraSubstituents) {
                auto esIt = nodeLocant.find(es.first);
                if (esIt != nodeLocant.end()) {
                    sig.substituentLocants.push_back(esIt->second);
                    sig.namedSubstituents.push_back({es.second, esIt->second});
                } else {
                    dirFailed = true;
                    break;
                }
            }
            if (dirFailed) continue;
            std::sort(sig.principalLocants.begin(), sig.principalLocants.end());
            std::sort(sig.doubleBondLocants.begin(), sig.doubleBondLocants.end());
            std::sort(sig.tripleBondLocants.begin(), sig.tripleBondLocants.end());
            std::sort(sig.substituentLocants.begin(), sig.substituentLocants.end());
            std::sort(sig.nSubLocants.begin(), sig.nSubLocants.end());
            directedSignatures.push_back(sig);
        }
    }

    if (directedSignatures.empty()) return "";

    auto bestIt = std::min_element(directedSignatures.begin(), directedSignatures.end(),
        [&](const PathSignature &a, const PathSignature &b) {
            if (a.principalLocants != b.principalLocants) return a.principalLocants < b.principalLocants;
            std::vector<int> aMultiple = a.doubleBondLocants;
            aMultiple.insert(aMultiple.end(), a.tripleBondLocants.begin(), a.tripleBondLocants.end());
            std::sort(aMultiple.begin(), aMultiple.end());
            std::vector<int> bMultiple = b.doubleBondLocants;
            bMultiple.insert(bMultiple.end(), b.tripleBondLocants.begin(), b.tripleBondLocants.end());
            std::sort(bMultiple.begin(), bMultiple.end());
            if (aMultiple != bMultiple) return aMultiple < bMultiple;
            if (a.doubleBondLocants != b.doubleBondLocants) return a.doubleBondLocants < b.doubleBondLocants;
            if (a.tripleBondLocants != b.tripleBondLocants) return a.tripleBondLocants < b.tripleBondLocants;
            if (a.substituentLocants != b.substituentLocants) return a.substituentLocants < b.substituentLocants;
            if (a.nSubLocants != b.nSubLocants) return a.nSubLocants < b.nSubLocants;

            if (!a.namedSubstituents.empty() || !b.namedSubstituents.empty()) {
                auto aConst = buildConstitutionalAlphabeticalLocantKey(a.namedSubstituents);
                auto bConst = buildConstitutionalAlphabeticalLocantKey(b.namedSubstituents);
                if (aConst != bConst) return aConst < bConst;
            }
            if (!a.namedNSubstituents.empty() || !b.namedNSubstituents.empty()) {
                auto aNC = buildConstitutionalAlphabeticalLocantKey(a.namedNSubstituents);
                auto bNC = buildConstitutionalAlphabeticalLocantKey(b.namedNSubstituents);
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
            if (!a.namedNSubstituents.empty() || !b.namedNSubstituents.empty()) {
                auto aNK = buildAlphabeticalLocantKey(a.namedNSubstituents);
                auto bNK = buildAlphabeticalLocantKey(b.namedNSubstituents);
                if (aNK != bNK) return aNK < bNK;
            }
            return false;
        });

    PathSignature bestSig = *bestIt;
    int k = static_cast<int>(bestSig.parentChain.size());

    std::map<int, QStringList> locantSubstituents;
    for (const auto &ns : bestSig.namedSubstituents) locantSubstituents[ns.second].append(ns.first);

    std::map<QString, std::vector<int>> prefixLocantsMap;
    for (const auto &kv : locantSubstituents) for (const QString &p : kv.second) prefixLocantsMap[p].push_back(kv.first);

    struct PrefixGroup { QString baseName; QString formattedStr; };
    std::vector<PrefixGroup> pGroups;

    for (const auto &kv : prefixLocantsMap) {
        const QString &pName = kv.first;
        std::vector<int> locs = kv.second;
        std::sort(locs.begin(), locs.end());

        QString pStr;
        if (k == 1) {
            pStr = (locs.size() > 1 ? multiPrefix(static_cast<int>(locs.size())) : QString()) + pName;
        } else {
            QStringList locStrs;
            for (int l : locs) locStrs.append(QString::number(l));
            pStr = locStrs.join(",") + "-" + (locs.size() > 1 ? multiPrefix(static_cast<int>(locs.size())) : QString()) + pName;
        }
        pGroups.push_back({alphabetizationKey(pName), pStr});
    }

    std::sort(pGroups.begin(), pGroups.end(), [](const PrefixGroup &a, const PrefixGroup &b) {
        return a.baseName.toLower() < b.baseName.toLower();
    });

    QStringList pStrs;
    for (const auto &pg : pGroups) pStrs.append(pg.formattedStr);
    QString prefixPart = pStrs.join(k == 1 ? "" : "-");

    QString rootStr = chainRoot(k);
    if (rootStr.isEmpty()) return "";

    std::vector<int> dbLocs = bestSig.doubleBondLocants;
    std::vector<int> tbLocs = bestSig.tripleBondLocants;

    QString infix;
    if (dbLocs.empty() && tbLocs.empty()) {
        infix = "an";
    } else if (!dbLocs.empty() && tbLocs.empty()) {
        if (dbLocs.size() == 1) infix = (k <= 2) ? "en" : QString("-%1-en").arg(dbLocs[0]);
        else {
            rootStr += "a";
            QStringList lStrs;
            for (int l : dbLocs) lStrs.append(QString::number(l));
            infix = QString("-%1-%2en").arg(lStrs.join(","), multiPrefix(static_cast<int>(dbLocs.size())));
        }
    } else if (dbLocs.empty() && !tbLocs.empty()) {
        if (tbLocs.size() == 1) infix = (k <= 2) ? "yn" : QString("-%1-yn").arg(tbLocs[0]);
        else {
            rootStr += "a";
            QStringList lStrs;
            for (int l : tbLocs) lStrs.append(QString::number(l));
            infix = QString("-%1-%2yn").arg(lStrs.join(","), multiPrefix(static_cast<int>(tbLocs.size())));
        }
    } else {
        QStringList dStrs, tStrs;
        for (int l : dbLocs) dStrs.append(QString::number(l));
        for (int l : tbLocs) tStrs.append(QString::number(l));

        QString dPart = (dbLocs.size() > 1) ? QString("%1-%2en").arg(dStrs.join(","), multiPrefix(static_cast<int>(dbLocs.size()))) : QString("%1-en").arg(dStrs[0]);
        QString tPart = (tbLocs.size() > 1) ? QString("%1-%2yn").arg(tStrs.join(","), multiPrefix(static_cast<int>(tbLocs.size()))) : QString("%1-yn").arg(tStrs[0]);
        infix = QString("-%1-%2").arg(dPart, tPart);
    }

    QString stem = rootStr + infix;
    int pCount = static_cast<int>(bestSig.principalLocants.size());
    QString sfx = principalGroupSuffix(winningType, k, pCount, bestSig.principalLocants, acylHalideHalogenZ);
    if (iupacIsPrincipalHalideGroup(winningType) && sfx.isEmpty()) return "";

    QChar checkC;
    for (QChar ch : sfx) if (ch.isLetter()) { checkC = ch; break; }
    if (!isVowel(checkC)) stem += "e";

    QString stereoPfx;
    if (!stereoByGraphId.empty() || !branchBondStereo.empty()) {
        std::map<int, int> nodeLocantMap;
        for (size_t nl = 0; nl < bestSig.parentChain.size(); ++nl) nodeLocantMap[bestSig.parentChain[nl]] = static_cast<int>(nl + 1);
        std::map<int, QChar> parentStereoMap = stereoByGraphId;
        for (size_t nl = 0; nl + 1 < bestSig.parentChain.size(); ++nl) {
            int u = bestSig.parentChain[nl], v = bestSig.parentChain[nl + 1];
            auto bKey = std::make_pair(std::min(u, v), std::max(u, v));
            auto bIt = branchBondStereo.find(bKey);
            if (bIt != branchBondStereo.end() && !bestSig.handledBondIds.count(bKey)) {
                parentStereoMap[u] = bIt->second;
                bestSig.handledBondIds.insert(bKey);
            }
        }
        // Exocyclic double bonds (e.g. C=ring ylidene) attached directly to a
        // parent-chain carbon cite their descriptor at that chain atom's locant.
        if (!extraSubstituents.empty()) {
            for (size_t nl = 0; nl < bestSig.parentChain.size(); ++nl) {
                int u = bestSig.parentChain[nl];
                if (parentStereoMap.count(u)) continue;
                for (size_t ni = 0; ni < g.nodes[u].neighbors.size(); ++ni) {
                    int exo = g.nodes[u].neighbors[ni];
                    if (g.nodes[u].bondOrders[ni] != 2 || !excludeNodes.count(exo)) continue;
                    auto bKey = std::make_pair(std::min(u, exo), std::max(u, exo));
                    auto bIt = branchBondStereo.find(bKey);
                    if (bIt != branchBondStereo.end() && !bestSig.handledBondIds.count(bKey)) {
                        parentStereoMap[u] = bIt->second;
                        bestSig.handledBondIds.insert(bKey);
                        break;
                    }
                }
            }
        }
        std::set<int> combinedHandled = bestSig.handledStereoIds;
        combinedHandled.insert(bestSig.nSubStereoIds.begin(), bestSig.nSubStereoIds.end());
        if (handledBranchStereoIds) combinedHandled.insert(handledBranchStereoIds->begin(), handledBranchStereoIds->end());
        StereoResult sRes = formatStereoPrefix(parentStereoMap, nodeLocantMap, combinedHandled);
        if (!sRes.ok) return "";
        if (handledBranchStereoIds) for (const auto &kv : stereoByGraphId) if (nodeLocantMap.count(kv.first)) handledBranchStereoIds->insert(kv.first);
        stereoPfx = sRes.prefix;
    }
    if (handledBranchStereoIds) handledBranchStereoIds->insert(bestSig.handledStereoIds.begin(), bestSig.handledStereoIds.end());
    if (handledBranchBonds) handledBranchBonds->insert(bestSig.handledBondIds.begin(), bestSig.handledBondIds.end());

    if (outNodeLocants) {
        outNodeLocants->clear();
        for (size_t nl = 0; nl < bestSig.parentChain.size(); ++nl) (*outNodeLocants)[bestSig.parentChain[nl]] = static_cast<int>(nl + 1);
    }
    for (size_t nl = 0; nl < bestSig.parentChain.size(); ++nl) {
        const int gId = bestSig.parentChain[nl];
        if (gId >= 0 && gId < static_cast<int>(g.nodes.size()) && g.nodes[gId].indigoIdx >= 0) iupacRecordCapturedAtomLocant(mol, g.nodes[gId].indigoIdx, static_cast<int>(nl + 1));
    }

    return stereoPfx + prefixPart + stem + sfx;
}

} // namespace iupac_core
