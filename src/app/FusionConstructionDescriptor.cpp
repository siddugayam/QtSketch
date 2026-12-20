#include "FusionConstructionInternal.h"

#include <algorithm>

namespace fusion_construction_internal {

QString fcEncodeFusionDescriptor(const ComponentTree &tree, const Graph &g, int mol) {
    if (!tree.valid || tree.components.size() < 2 || tree.junctions.empty()) {
        return QString();
    }
    for (const auto &c : tree.components) {
        if (c.name.isEmpty()) return QString();
    }

    CompNumGrid allCompNumberings;
    fcBuildAllCompNumberings(tree, g, mol, allCompNumberings);
    std::vector<size_t> junctionOrder = fcBuildJunctionOrder(tree);

    IntVec numOptions;
    uint64_t totalCombinations = 0;
    if (!fcComputeCombinationCount(allCompNumberings, numOptions, totalCombinations)) {
        return QString();
    }

    Fr45Score bestScore;
    QStringList bestPieces;
    bool hasBest = false;

    for (uint64_t comb = 0; comb < totalCombinations; ++comb) {
        IntVec currentConfig = fcDecodeConfig(comb, numOptions);
        Fr45Score score;
        QStringList pieces;
        bool invalidConfig = false;
        std::map<int, int> distinctAttached;
        std::map<QString, int> nextAttachedPrime;
        std::map<int, int> distinctParents;
        int nextParentPrime = 0;

        for (size_t ji : junctionOrder) {
            const auto &j = tree.junctions[ji];
            auto [host, att] = fcSelectHostAndAtt(tree, j.comp1, j.comp2, false);
            auto [u, v] = fcFindJunctionEndpoints(j);
            if (u == -1 || v == -1) { invalidConfig = true; break; }

            const auto &hostNum = allCompNumberings[host][currentConfig[host]];
            const auto &attNum = allCompNumberings[att][currentConfig[att]];

            EdgePair edgeKey{std::min(u, v), std::max(u, v)};
            auto fwd = hostNum.forwardEdge.count(edgeKey) ? hostNum.forwardEdge.at(edgeKey) : EdgePair{u, v};
            int firstHost = fwd.first;
            int secondHost = fwd.second;

            QString letter = hostNum.bondLetters.count(edgeKey) ? hostNum.bondLetters.at(edgeKey) : QString();
            QString loc1 = attNum.atomLocants.count(firstHost) ? attNum.atomLocants.at(firstHost) : QString();
            QString loc2 = attNum.atomLocants.count(secondHost) ? attNum.atomLocants.at(secondHost) : QString();

            auto [attIt, attIns] = distinctAttached.try_emplace(att, 0);
            if (attIns) attIt->second = nextAttachedPrime[tree.components[att].prefix]++;
            int attPrimes = attIt->second;
            loc1 = fcAddPrimesToLocant(loc1, attPrimes);
            loc2 = fcAddPrimesToLocant(loc2, attPrimes);

            bool isHostParent = fcIsCoParent(tree, host);
            if (isHostParent) {
                auto [pIt, pIns] = distinctParents.try_emplace(host, 0);
                if (pIns) pIt->second = nextParentPrime++;
                letter = fcAddPrimesToLocant(letter, pIt->second);
            }

            bool hasHigherOrderChildren = fcHasHigherOrderChildren(tree, att);
            bool omitLocants = (!hasHigherOrderChildren && tree.components[att].prefix == "benzo" && isHostParent);

            if (isHostParent) {
                if (j.sharedBonds.size() >= 2) {
                    IntVec path = fcBuildOrientedPeriPath(j, hostNum, attNum);
                    if (path.size() != j.sharedBonds.size() + 1) { invalidConfig = true; break; }
                    QString periParentLetters;
                    QStringList periAttLocantTokens;
                    for (int pAtom : path) {
                        if (attNum.atomLocants.count(pAtom)) {
                            const QString &rawLoc = attNum.atomLocants.at(pAtom);
                            if (fcIsFusionCarbonLocant(rawLoc, g.nodes[pAtom].atomicNumber)) continue;
                            periAttLocantTokens.append(fcAddPrimesToLocant(rawLoc, attPrimes));
                        }
                    }
                    size_t foundPeriBonds = 0;
                    for (size_t pi = 0; pi + 1 < path.size(); ++pi) {
                        EdgePair bKey{std::min(path[pi], path[pi + 1]), std::max(path[pi], path[pi + 1])};
                        if (hostNum.bondLetters.count(bKey)) {
                            const QString &tok = hostNum.bondLetters.at(bKey);
                            score.parentLettersSet.push_back(tok);
                            periParentLetters += tok;
                            foundPeriBonds++;
                        }
                    }
                    if (foundPeriBonds != j.sharedBonds.size() || periParentLetters.isEmpty()) {
                        invalidConfig = true;
                        break;
                    }
                    const int hPrimes = distinctParents[host];
                    periParentLetters = fcAddPrimesToLocant(periParentLetters, hPrimes);
                    pieces.append(omitLocants ? periParentLetters : (periAttLocantTokens.join(",") + "-" + periParentLetters));
                    score.parentLettersCitation.push_back(periParentLetters);
                    for (const QString &aLoc : periAttLocantTokens) {
                        score.firstOrderLocantsSet.push_back(aLoc);
                        score.firstOrderLocantsCitation.push_back(aLoc);
                    }
                } else {
                    if (letter.isEmpty()) { invalidConfig = true; break; }
                    if (omitLocants) {
                        pieces.append(letter);
                    } else {
                        if (loc1.isEmpty() || loc2.isEmpty()) { invalidConfig = true; break; }
                        pieces.append(loc1 + "," + loc2 + "-" + letter);
                    }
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
                if (j.sharedBonds.size() >= 2 && tree.components[att].ringCount == 1) {
                    if (fcLocantLess(hLoc2, hLoc1)) std::swap(hLoc1, hLoc2);
                    pieces.append(hLoc1 + "," + hLoc2);
                    score.higherOrderLocantsSet.push_back(hLoc1);
                    score.higherOrderLocantsSet.push_back(hLoc2);
                    score.higherOrderLocantsCitation.push_back(hLoc1);
                    score.higherOrderLocantsCitation.push_back(hLoc2);
                } else {
                    pieces.append(loc1 + "," + loc2 + ":" + hLoc1 + "," + hLoc2);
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
            bestPieces = pieces;
            hasBest = true;
        }
    }

    if (!hasBest || bestPieces.isEmpty()) return QString();
    bool allAbbr = true;
    bool hasColon = false;
    for (const auto &p : bestPieces) {
        if (p.contains("-") || p.contains(":")) allAbbr = false;
        if (p.contains(":")) hasColon = true;
    }
    if (allAbbr) return "[" + bestPieces.join(",") + "]";
    if (hasColon) return "[" + bestPieces.join(";") + "]";
    return "[" + bestPieces.join(":") + "]";
}

} // namespace fusion_construction_internal
