#include "FusionConstructionInternal.h"

#include <algorithm>

namespace fusion_construction_internal {

FusionNamePlan fcSearchBestFusionConfig(const ComponentTree &tree, const Graph &g, int mol) {
    FusionNamePlan plan;
    fcBuildAllCompNumberings(tree, g, mol, plan.allCompNumberings);
    plan.junctionOrder = fcBuildJunctionOrder(tree);

    IntVec numOptions;
    uint64_t totalCombinations = 0;
    if (!fcComputeCombinationCount(plan.allCompNumberings, numOptions, totalCombinations)) {
        return plan;
    }

    Fr45Score bestScore;
    std::vector<int> bestConfig(tree.components.size(), 0);
    bool hasBest = false;

    for (uint64_t comb = 0; comb < totalCombinations; ++comb) {
        IntVec currentConfig = fcDecodeConfig(comb, numOptions);
        Fr45Score score;
        bool invalidConfig = false;

        for (size_t ji : plan.junctionOrder) {
            const auto &j = tree.junctions[ji];
            auto [host, att] = fcSelectHostAndAtt(tree, j.comp1, j.comp2, false);
            auto [u, v] = fcFindJunctionEndpoints(j);
            if (u == -1 || v == -1) { invalidConfig = true; break; }

            const auto &hostNum = plan.allCompNumberings[host][currentConfig[host]];
            const auto &attNum = plan.allCompNumberings[att][currentConfig[att]];

            EdgePair edgeKey{std::min(u, v), std::max(u, v)};
            auto fwd = hostNum.forwardEdge.count(edgeKey) ? hostNum.forwardEdge.at(edgeKey) : EdgePair{u, v};
            int firstHost = fwd.first;
            int secondHost = fwd.second;

            QString letter = hostNum.bondLetters.count(edgeKey) ? hostNum.bondLetters.at(edgeKey) : QString();
            QString loc1 = attNum.atomLocants.count(firstHost) ? attNum.atomLocants.at(firstHost) : QString();
            QString loc2 = attNum.atomLocants.count(secondHost) ? attNum.atomLocants.at(secondHost) : QString();

            bool isHostParent = fcIsCoParent(tree, host);
            if (isHostParent) {
                QString periParentLetters;
                std::vector<QString> periParentLetterTokens;
                QStringList periAttLocantTokens;
                if (j.sharedBonds.size() >= 2) {
                    IntVec path = fcBuildOrientedPeriPath(j, hostNum, attNum);
                    if (path.size() >= 2) {
                        for (int pAtom : path) {
                            if (attNum.atomLocants.count(pAtom)) {
                                const QString &rawLoc = attNum.atomLocants.at(pAtom);
                                if (fcIsFusionCarbonLocant(rawLoc, g.nodes[pAtom].atomicNumber)) continue;
                                periAttLocantTokens.append(rawLoc);
                            }
                        }
                        size_t foundPeriBonds = 0;
                        for (size_t pi = 0; pi + 1 < path.size(); ++pi) {
                            EdgePair bKey{std::min(path[pi], path[pi + 1]), std::max(path[pi], path[pi + 1])};
                            if (hostNum.bondLetters.count(bKey)) {
                                const QString &tok = hostNum.bondLetters.at(bKey);
                                periParentLetterTokens.push_back(tok);
                                periParentLetters += tok;
                                foundPeriBonds++;
                            }
                        }
                        if (foundPeriBonds != j.sharedBonds.size()) {
                            periParentLetters.clear();
                            periParentLetterTokens.clear();
                        }
                    }
                }
                if (j.sharedBonds.size() >= 2 && !periParentLetters.isEmpty()) {
                    for (const QString &tok : periParentLetterTokens) score.parentLettersSet.push_back(tok);
                    score.parentLettersCitation.push_back(periParentLetters);
                    for (const QString &aLoc : periAttLocantTokens) {
                        score.firstOrderLocantsSet.push_back(aLoc);
                        score.firstOrderLocantsCitation.push_back(aLoc);
                    }
                } else if (j.sharedBonds.size() >= 2) {
                    invalidConfig = true;
                    break;
                } else {
                    if (letter.isEmpty()) { invalidConfig = true; break; }
                    score.parentLettersSet.push_back(letter);
                    score.parentLettersCitation.push_back(letter);
                    score.firstOrderLocantsSet.push_back(loc1);
                    score.firstOrderLocantsSet.push_back(loc2);
                    score.firstOrderLocantsCitation.push_back(loc1);
                    score.firstOrderLocantsCitation.push_back(loc2);
                }
            } else {
                QString hLoc1 = hostNum.atomLocants.count(firstHost) ? hostNum.atomLocants.at(firstHost) : QString();
                QString hLoc2 = hostNum.atomLocants.count(secondHost) ? hostNum.atomLocants.at(secondHost) : QString();
                if ((j.sharedBonds.size() >= 2 && tree.components[att].ringCount == 1) ||
                    (tree.components[att].prefix == "benzo" && j.sharedBonds.size() == 1)) {
                    if (fcLocantLess(hLoc2, hLoc1)) std::swap(hLoc1, hLoc2);
                    score.higherOrderLocantsSet.push_back(hLoc1);
                    score.higherOrderLocantsSet.push_back(hLoc2);
                    score.higherOrderLocantsCitation.push_back(hLoc1);
                    score.higherOrderLocantsCitation.push_back(hLoc2);
                } else {
                    score.higherOrderLocantsSet.push_back(hLoc1);
                    score.higherOrderLocantsSet.push_back(hLoc2);
                    score.higherOrderLocantsSet.push_back(loc1);
                    score.higherOrderLocantsSet.push_back(loc2);
                    score.higherOrderLocantsCitation.push_back(hLoc1);
                    score.higherOrderLocantsCitation.push_back(hLoc2);
                    score.higherOrderLocantsCitation.push_back(loc1);
                    score.higherOrderLocantsCitation.push_back(loc2);
                }
            }
        }

        if (invalidConfig) continue;

        std::sort(score.parentLettersSet.begin(), score.parentLettersSet.end());
        std::sort(score.firstOrderLocantsSet.begin(), score.firstOrderLocantsSet.end(), fcLocantLess);
        std::sort(score.higherOrderLocantsSet.begin(), score.higherOrderLocantsSet.end(), fcLocantLess);

        if (!hasBest || score < bestScore) {
            bestScore = score;
            bestConfig = currentConfig;
            hasBest = true;
        }
    }

    if (hasBest) {
        plan.bestConfig = std::move(bestConfig);
        plan.valid = true;
    }
    return plan;
}

} // namespace fusion_construction_internal
