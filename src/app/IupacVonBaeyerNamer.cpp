#include "IupacVonBaeyerNamer.h"
#include "NameAssembly.h"
#include "indigo.h"
#include <QStringList>
#include <algorithm>
#include <climits>
#include <functional>
#include <map>
#include <set>
#include <tuple>
#include <utility>
#include <vector>

// P-22.2.2.1.3 citation-order seniority rank for Hantzsch-Widman naming.
// Lower rank = more senior (gets locant 1 preference).
// Order: O > S > Se > Te > N > P > As > Sb > Bi > Si > Ge > Sn > Pb > B
// NOTE: This is NOT the same as getRankHetero used for fused-ring base-component
// seniority (P-25.3.2) -- that ranks N highest and is a completely different rule.
int hwSeniorityRank(int z) {
    switch (z) {
        case  8: return  0; // O
        case 16: return  1; // S
        case 34: return  2; // Se
        case 52: return  3; // Te
        case  7: return  4; // N
        case 15: return  5; // P
        case 33: return  6; // As
        case 51: return  7; // Sb
        case 83: return  8; // Bi
        case 14: return  9; // Si
        case 32: return 10; // Ge
        case 50: return 11; // Sn
        case 82: return 12; // Pb
        case  5: return 13; // B
        default: return 99; // unsupported
    }
}

// Return the 'a'-replacement prefix for a supported heteroatom atomic number.
QString hwAPrefix(int z) {
    switch (z) {
        case  8: return "oxa";
        case 16: return "thia";
        case 34: return "selena";
        case 52: return "tellura";
        case  7: return "aza";
        case 15: return "phospha";
        case 33: return "arsa";
        case 51: return "stiba";
        case 83: return "bisma";
        case 14: return "sila";
        case 32: return "germa";
        case 50: return "stanna";
        case 82: return "plumba";
        case  5: return "bora";
        default: return "";
    }
}

// Build a skeletal replacement prefix chunk (e.g. "2,4-dioxa-6-aza") for a set of heteroatoms.
// Reuses hwSeniorityRank/hwAPrefix and citation order from LARGE_HETEROCYCLE.
QString buildSkeletalReplacementPrefix(const std::map<int, std::vector<int>> &locantsByZ, bool omitSingleLocant) {
    int totalHeteroCount = 0;
    for (const auto &kv : locantsByZ) totalHeteroCount += static_cast<int>(kv.second.size());
    if (totalHeteroCount == 0) return "";
    
    if (omitSingleLocant && totalHeteroCount == 1) {
        return hwAPrefix(locantsByZ.begin()->first);
    }
    
    static const int citationOrder[] = {8, 16, 34, 52, 7, 15, 33, 51, 83, 14, 32, 50, 82, 5};
    static const int citationOrderLen = 14;
    
    QStringList chunks;
    for (int k = 0; k < citationOrderLen; ++k) {
        int z = citationOrder[k];
        auto it = locantsByZ.find(z);
        if (it == locantsByZ.end()) continue;
        
        std::vector<int> locs = it->second;
        std::sort(locs.begin(), locs.end());
        QStringList locStrs;
        for (int l : locs) locStrs.append(QString::number(l));
        
        QString aPrefix = hwAPrefix(z);
        QString prefixWord;
        if (locs.size() == 1) {
            prefixWord = aPrefix;
        } else {
            // Skeletal replacement ('a') nomenclature keeps the trailing 'a' of
            // multiplying prefixes (e.g. tetraaza, tetraoxa, P-15.4 / P-23.2.5).
            prefixWord = multiPrefix(static_cast<int>(locs.size())) + aPrefix;
        }
        chunks.append(locStrs.join(",") + "-" + prefixWord);
    }
    return chunks.join("-");
}

bool rankRingSubstituentCandidate(
    const RingSystemNameResult &candidate,
    int rootAtom,
    const std::vector<std::pair<int, QString>> &extraBranches,
    RingSubstituentCandidateScore &outScore) {
    if (!candidate.success) return false;

    auto rIt = candidate.locantMap.find(rootAtom);
    if (rIt == candidate.locantMap.end()) return false;
    QString rBase = rIt->second;
    int rPrime = 0;
    if (rBase.endsWith('\'')) {
        rPrime = 1;
        rBase.chop(1);
    }
    if (rBase.isEmpty() || rBase.back().isLetter()) return false;
    bool rOk = false;
    int rNum = rBase.toInt(&rOk);
    if (!rOk) return false;
    int rLoc = rNum * 2 + rPrime;

    std::vector<int> sortedLocs;
    std::vector<std::pair<QString, int>> citationPairs;
    auto parseLocantRank = [](const QString &s, int &outRank) -> bool {
        if (s.isEmpty()) return false;
        QString base = s;
        int prime = 0;
        if (base.endsWith('\'')) {
            prime = 1;
            base.chop(1);
        }
        int split = 0;
        while (split < base.size() && base[split].isDigit()) ++split;
        if (split == 0) return false;
        bool ok = false;
        int num = base.left(split).toInt(&ok);
        if (!ok) return false;
        if (split == base.size()) {
            outRank = num * 200 + prime;
            return true;
        }
        if (split + 1 == base.size() && base[split].isLower()) {
            outRank = num * 200 + (base[split].unicode() - 'a' + 1) * 2 + prime;
            return true;
        }
        return false;
    };
    for (const auto &branch : extraBranches) {
        auto bIt = candidate.locantMap.find(branch.first);
        if (bIt == candidate.locantMap.end()) return false;
        const QString &bLocStr = bIt->second;
        int bLoc = 0;
        if (!parseLocantRank(bLocStr, bLoc)) return false;

        sortedLocs.push_back(bLoc);
        citationPairs.push_back({alphabetizationKey(branch.second).toLower(), bLoc});
    }

    std::sort(sortedLocs.begin(), sortedLocs.end());
    std::sort(citationPairs.begin(), citationPairs.end(), [](const auto &x, const auto &y) {
        if (x.first != y.first) return x.first < y.first;
        return x.second < y.second;
    });

    outScore.rootLocant = rLoc;
    outScore.sortedBranchLocants = std::move(sortedLocs);
    outScore.citationLocants.clear();
    for (const auto &cp : citationPairs) {
        outScore.citationLocants.push_back(cp.second);
    }
    return true;
}

bool rankCandidate(
    const RingSystemNameResult &candidate,
    int rootAtom,
    const std::vector<std::pair<int, QString>> &extraBranches,
    int &outRootLocant,
    std::vector<int> &outBranchLocants) {
    RingSubstituentCandidateScore s;
    if (!rankRingSubstituentCandidate(candidate, rootAtom, extraBranches, s)) return false;
    outRootLocant = s.rootLocant;
    outBranchLocants = s.sortedBranchLocants;
    return true;
}

int compareRingSubstituentCandidates(
    const RingSystemNameResult &a,
    const RingSystemNameResult &b,
    int rootAtom,
    const std::vector<std::pair<int, QString>> &extraBranches) {
    RingSubstituentCandidateScore scoreA, scoreB;
    bool elA = rankRingSubstituentCandidate(a, rootAtom, extraBranches, scoreA);
    bool elB = rankRingSubstituentCandidate(b, rootAtom, extraBranches, scoreB);
    if (!elA && !elB) return 0;
    if (elA && !elB) return -1;
    if (!elA && elB) return 1;
    if (scoreA < scoreB) return -1;
    if (scoreB < scoreA) return 1;
    return 0;
}


NumberingCand pickCanonicalVonBaeyerCand(
    const std::vector<NumberingCand> &cands,
    const std::map<int, QChar> &stereoByGraphId)
{
    auto buildCandStereoKey = [&](const NumberingCand &c) {
        std::vector<std::pair<int, int>> out;
        if (stereoByGraphId.empty()) return out;
        for (const auto &kv : c.locantOf) {
            auto it = stereoByGraphId.find(kv.first);
            if (it != stereoByGraphId.end()) {
                out.push_back({kv.second, stereoDescriptorRank(it->second)});
            }
        }
        std::sort(out.begin(), out.end());
        return out;
    };
    return *std::min_element(cands.begin(), cands.end(),
        [&](const NumberingCand &a, const NumberingCand &b) {
            auto aAlpha = buildAlphabeticalLocantKey(a.namedSubs);
            auto bAlpha = buildAlphabeticalLocantKey(b.namedSubs);
            if (aAlpha != bAlpha) return aAlpha < bAlpha;
            if (!stereoByGraphId.empty()) {
                auto aSt = buildCandStereoKey(a);
                auto bSt = buildCandStereoKey(b);
                if (aSt != bSt) return aSt < bSt;
            }
            return false;
        });
}



BicyclicEvalResult evaluateBicyclicSystem(const Graph& g, const std::set<int>& ringUnionNodes, const std::vector<std::pair<int, QString>>& ringSubstituents, const std::set<int>& principalRingAtoms) {

    BicyclicEvalResult res;

    

    std::vector<int> bridgeheads;

    bool validDegrees = true;



    for (int n : ringUnionNodes) {

        int ringDegree = 0;

        for (int nei : g.nodes[n].neighbors) {

            if (ringUnionNodes.count(nei)) {

                ringDegree++;

            }

        }

        if (ringDegree == 3) {

            bridgeheads.push_back(n);

        } else if (ringDegree != 2) {

            validDegrees = false;

            break;

        }

    }



    if (!validDegrees || bridgeheads.size() != 2) {

        res.error = "Invalid bridgeheads.";

        return res;

    }



    int bhA = bridgeheads[0];

    int bhB = bridgeheads[1];



    std::vector<int> bhANeighbors;

    for (int nei : g.nodes[bhA].neighbors) {

        if (ringUnionNodes.count(nei)) {

            bhANeighbors.push_back(nei);

        }

    }



    if (bhANeighbors.size() == 3) {

        struct Bridge { std::vector<int> interior; int length; };

        std::vector<Bridge> bridges;

        bool traceOk = true;



        for (int startNei : bhANeighbors) {

            Bridge br;

            br.length = 0;

            if (startNei == bhB) {

                bridges.push_back(br); 

                continue;

            }

            int prev = bhA;

            int curr = startNei;

            bool reachedB = false;

            while (true) {

                if (curr == bhB) { reachedB = true; break; }

                if ((int)br.interior.size() > (int)ringUnionNodes.size()) break;

                br.interior.push_back(curr);

                int nextN = -1;

                for (int nei : g.nodes[curr].neighbors) {

                    if (ringUnionNodes.count(nei) && nei != prev) { nextN = nei; break; }

                }

                if (nextN == -1) break;

                prev = curr;

                curr = nextN;

            }

            if (reachedB) { br.length = (int)br.interior.size(); bridges.push_back(br); }

            else { traceOk = false; break; }

        }



        if (traceOk && bridges.size() == 3) {

            int sumBridges = bridges[0].length + bridges[1].length + bridges[2].length;

            if (sumBridges + 2 != (int)ringUnionNodes.size()) {

                res.error = "Internal error: invalid bicyclic bridge decomposition.";

                return res;

            }

            int totalCarbons = (int)ringUnionNodes.size();

            res.totalCarbons = totalCarbons;



            std::vector<int> lengths = {bridges[0].length, bridges[1].length, bridges[2].length};

            std::sort(lengths.rbegin(), lengths.rend());

            res.lengths = lengths;



            std::vector<NumberingCand> cands;

            int starts[2] = { bhA, bhB };



            for (int sIdx = 0; sIdx < 2; ++sIdx) {

                int S = starts[sIdx];

                int Other = (S == bhA) ? bhB : bhA;

                std::vector<int> perm = {0, 1, 2};

                do {

                    if (!(bridges[perm[0]].length >= bridges[perm[1]].length &&

                          bridges[perm[1]].length >= bridges[perm[2]].length)) continue;



                    NumberingCand cand;

                    int loc = 1;

                    cand.locantOf[S] = loc; 



                    {

                        std::vector<int> path = bridges[perm[0]].interior;

                        if (S == bhB) std::reverse(path.begin(), path.end());

                        for (int atom : path) { loc++; cand.locantOf[atom] = loc; }

                        loc++; cand.locantOf[Other] = loc;

                    }

                    {

                        std::vector<int> path = bridges[perm[1]].interior;

                        if (S == bhA) std::reverse(path.begin(), path.end());

                        for (int atom : path) { loc++; cand.locantOf[atom] = loc; }

                    }

                    {

                        std::vector<int> path = bridges[perm[2]].interior;

                        if (S == bhB) std::reverse(path.begin(), path.end());

                        for (int atom : path) { loc++; cand.locantOf[atom] = loc; }

                    }



                    if ((int)cand.locantOf.size() != totalCarbons) continue;



                    for (int n : ringUnionNodes) {

                        if (g.nodes[n].atomicNumber != 6) {

                            cand.heteroatomLocants.push_back(cand.locantOf[n]);

                        }

                    }

                    std::sort(cand.heteroatomLocants.begin(), cand.heteroatomLocants.end());

                    

                    std::map<int, std::vector<int>> locsByRank;

                    for (int n : ringUnionNodes) {

                        if (g.nodes[n].atomicNumber != 6) {

                            locsByRank[hwSeniorityRank(g.nodes[n].atomicNumber)].push_back(cand.locantOf[n]);

                        }

                    }

                    for (auto &kv : locsByRank) {

                        std::sort(kv.second.begin(), kv.second.end());

                        for (int l : kv.second) cand.heteroatomSeniorityLocants.push_back(l);

                    }



                    for (int pNode : principalRingAtoms) {

                        auto it = cand.locantOf.find(pNode);

                        if (it != cand.locantOf.end()) {

                            cand.principalLocants.push_back(it->second);

                        }

                    }

                    std::sort(cand.principalLocants.begin(), cand.principalLocants.end());



                    for (const auto &rs : ringSubstituents) {

                        auto it = cand.locantOf.find(rs.first);

                        if (it == cand.locantOf.end()) { cand.subLocants.clear(); break; }

                        cand.subLocants.push_back(it->second);

                        cand.namedSubs.push_back({rs.second, it->second});

                    }

                    std::sort(cand.subLocants.begin(), cand.subLocants.end());



                    for (const auto &gb : g.bonds) {

                        if (ringUnionNodes.count(gb.u) && ringUnionNodes.count(gb.v)) {

                            if (gb.order == 2 || gb.order == 3) {

                                auto itU = cand.locantOf.find(gb.u);

                                auto itV = cand.locantOf.find(gb.v);

                                if (itU != cand.locantOf.end() && itV != cand.locantOf.end()) {

                                    int loc1 = std::min(itU->second, itV->second);
                                    int loc2 = std::max(itU->second, itV->second);

                                    if (gb.order == 2) cand.doubleBondLocants.push_back({loc1, loc2});

                                    if (gb.order == 3) cand.tripleBondLocants.push_back({loc1, loc2});

                                }

                            }

                        }

                    }

                    std::sort(cand.doubleBondLocants.begin(), cand.doubleBondLocants.end());

                    std::sort(cand.tripleBondLocants.begin(), cand.tripleBondLocants.end());



                    cands.push_back(cand);

                } while (std::next_permutation(perm.begin(), perm.end()));

            }



            if (!cands.empty()) {

                auto isLess = [](const NumberingCand &a, const NumberingCand &b) {

                    if (a.secondaryBridgeLocantsSorted != b.secondaryBridgeLocantsSorted) return a.secondaryBridgeLocantsSorted < b.secondaryBridgeLocantsSorted;

                    if (a.secondaryBridgeLocantsCited != b.secondaryBridgeLocantsCited) return a.secondaryBridgeLocantsCited < b.secondaryBridgeLocantsCited;

                    if (a.heteroatomLocants != b.heteroatomLocants) return a.heteroatomLocants < b.heteroatomLocants;

                    if (a.heteroatomSeniorityLocants != b.heteroatomSeniorityLocants) return a.heteroatomSeniorityLocants < b.heteroatomSeniorityLocants;

                    if (a.principalLocants != b.principalLocants) return a.principalLocants < b.principalLocants;

                    auto compareBondLocs = [](const std::vector<std::pair<int, int>> &aBonds,
                                              const std::vector<std::pair<int, int>> &bBonds) {
                        if (aBonds != bBonds) {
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
                        }
                        return false;
                    };
                    if (a.doubleBondLocants != b.doubleBondLocants)
                        return compareBondLocs(a.doubleBondLocants, b.doubleBondLocants);
                    if (a.tripleBondLocants != b.tripleBondLocants)
                        return compareBondLocs(a.tripleBondLocants, b.tripleBondLocants);

                    if (a.subLocants != b.subLocants) return a.subLocants < b.subLocants;

                    auto firstAlpha = [](const std::vector<std::pair<QString,int>> &nm) {

                        return std::min_element(nm.begin(), nm.end(),

                            [](const auto &x, const auto &y){ return alphabetizationKey(x.first).toLower() < alphabetizationKey(y.first).toLower(); });

                    };

                    if (!a.namedSubs.empty()) {

                        QString alphaName = firstAlpha(a.namedSubs)->first;

                        auto findLoc = [&](const std::vector<std::pair<QString,int>> &nm) {

                            int best = INT_MAX;

                            for (const auto &ns : nm) if (ns.first == alphaName) best = std::min(best, ns.second);

                            return best;

                        };

                        int aLoc = findLoc(a.namedSubs), bLoc = findLoc(b.namedSubs);

                        if (aLoc != bLoc) return aLoc < bLoc;

                    }

                    return false;

                };

                auto bestIt = std::min_element(cands.begin(), cands.end(), isLess);

                for (const auto& c : cands) {

                    if (!isLess(*bestIt, c) && !isLess(c, *bestIt)) {

                        res.bestCands.push_back(c);

                    }

                }

                res.allCands = cands;

                res.valid = true;

            } else {

                res.error = "No valid numbering found.";

            }

        }

    } else {

        res.error = "Invalid bridgeheads trace.";

    }

    return res;

}



QString buildBicyclicBaseName(

    const Graph &g,

    const std::set<int> &ringUnionNodes,

    const BicyclicEvalResult &evalRes,

    const NumberingCand &cand,

    bool &outRejectedAsMancudeFusion,

    bool allowUnsaturatedOrtho) {

    outRejectedAsMancudeFusion = false;

    if (!evalRes.valid || evalRes.lengths.size() != 3) return "";



    std::vector<int> lengths = evalRes.lengths;

    std::vector<std::pair<int, int>> dbLocs = cand.doubleBondLocants;

    std::vector<std::pair<int, int>> tbLocs = cand.tripleBondLocants;



    bool hasHetB = false;
    for (int n : ringUnionNodes) {
        if (g.nodes[n].atomicNumber != 6) { hasHetB = true; break; }
    }
    bool allowSmall4RingAlkene = (hasHetB && lengths.size() == 3 && lengths[1] == 2 && lengths[0] <= 4 &&
                                  !dbLocs.empty() && tbLocs.empty());
    if (lengths[2] == 0 && (!dbLocs.empty() || !tbLocs.empty()) && !allowSmall4RingAlkene && !allowUnsaturatedOrtho) {

        outRejectedAsMancudeFusion = true;

        return "";

    }



    for (const auto &gb : g.bonds) {

        if (ringUnionNodes.count(gb.u) && ringUnionNodes.count(gb.v)) {

            if (gb.order == 4) {

                outRejectedAsMancudeFusion = true;

                return "";

            }

        }

    }



    int totalCarbons = evalRes.totalCarbons;

    QString root = chainRoot(totalCarbons);

    if (root.isEmpty()) return "";



    std::map<int, std::vector<int>> locantsByZ;

    for (int n : ringUnionNodes) {

        if (g.nodes[n].atomicNumber != 6) {

            auto it = cand.locantOf.find(n);

            if (it != cand.locantOf.end()) {

                locantsByZ[g.nodes[n].atomicNumber].push_back(it->second);

            }

        }

    }

    QString heteroPrefix = buildSkeletalReplacementPrefix(locantsByZ, false);



    auto formatBondLoc = [](const std::pair<int, int> &p) -> QString {
        if (p.second - p.first == 1) return QString::number(p.first);
        return QString("%1(%2)").arg(p.first).arg(p.second);
    };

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

        QStringList dStrs, tStrs;

        for (const auto &p : dbLocs) dStrs.append(formatBondLoc(p));

        for (const auto &p : tbLocs) tStrs.append(formatBondLoc(p));

        QString dPart = (dbLocs.size() > 1) ? QString("%1-%2en").arg(dStrs.join(","), multiPrefix(static_cast<int>(dbLocs.size()))) : QString("%1-en").arg(dStrs[0]);

        QString tPart = (tbLocs.size() > 1) ? QString("%1-%2yne").arg(tStrs.join(","), multiPrefix(static_cast<int>(tbLocs.size()))) : QString("%1-yne").arg(tStrs[0]);

        infix = QString("-%1-%2").arg(dPart, tPart);

    }



    return heteroPrefix + QString("bicyclo[%1.%2.%3]%4%5")

        .arg(lengths[0]).arg(lengths[1]).arg(lengths[2]).arg(root).arg(infix);

}

struct SecBridgeExtracted {
    int u; // node in coreNodes
    int v; // node in coreNodes
    std::vector<int> internalNodes; // from u to v
    int length = 0;
};

static bool extractSecondaryBridges(
    const std::set<std::pair<int, int>> &remEdges,
    const std::set<int> &coreNodes,
    const std::set<int> &remNodes,
    int expectedCount,
    std::vector<SecBridgeExtracted> &outBridges)
{
    outBridges.clear();
    if (remEdges.empty()) {
        return (expectedCount == 0 && remNodes.empty());
    }

    std::map<int, std::vector<int>> remAdj;
    for (const auto &e : remEdges) {
        remAdj[e.first].push_back(e.second);
        remAdj[e.second].push_back(e.first);
    }

    for (int rn : remNodes) {
        auto it = remAdj.find(rn);
        if (it == remAdj.end() || it->second.size() != 2) return false;
    }

    std::set<std::pair<int, int>> visitedEdges;
    int internalNodesAccountedFor = 0;

    for (const auto &e : remEdges) {
        if (visitedEdges.count(e)) continue;

        if (coreNodes.count(e.first) && coreNodes.count(e.second)) {
            visitedEdges.insert(e);
            SecBridgeExtracted sb;
            sb.u = e.first;
            sb.v = e.second;
            sb.length = 0;
            outBridges.push_back(sb);
            continue;
        }

        int startCore = -1;
        int curr = -1;
        int prev = -1;

        if (coreNodes.count(e.first)) {
            startCore = e.first;
            curr = e.second;
            prev = e.first;
        } else if (coreNodes.count(e.second)) {
            startCore = e.second;
            curr = e.first;
            prev = e.second;
        } else {
            int walker = e.first;
            int walkerPrev = e.second;
            bool foundCore = false;
            std::set<int> seen;
            while (!foundCore) {
                seen.insert(walker);
                int nextWalker = -1;
                auto itW = remAdj.find(walker);
                if (itW != remAdj.end()) {
                    for (int nei : itW->second) {
                        if (nei != walkerPrev) { nextWalker = nei; break; }
                    }
                }
                if (nextWalker == -1) break;
                if (coreNodes.count(nextWalker)) {
                    startCore = nextWalker;
                    curr = walker;
                    prev = nextWalker;
                    foundCore = true;
                    break;
                }
                if (seen.count(nextWalker)) return false;
                walkerPrev = walker;
                walker = nextWalker;
            }
            if (!foundCore) return false;
        }

        SecBridgeExtracted sb;
        sb.u = startCore;
        visitedEdges.insert({std::min(prev, curr), std::max(prev, curr)});
        sb.internalNodes.push_back(curr);

        bool reachedEnd = false;
        std::set<int> visitedInternal;
        visitedInternal.insert(curr);

        while (!reachedEnd) {
            int nextNode = -1;
            auto itC = remAdj.find(curr);
            if (itC != remAdj.end()) {
                for (int nei : itC->second) {
                    if (nei != prev) {
                        nextNode = nei;
                        break;
                    }
                }
            }
            if (nextNode == -1) return false;
            visitedEdges.insert({std::min(curr, nextNode), std::max(curr, nextNode)});
            if (coreNodes.count(nextNode)) {
                sb.v = nextNode;
                reachedEnd = true;
                break;
            }
            if (visitedInternal.count(nextNode)) return false;
            visitedInternal.insert(nextNode);
            sb.internalNodes.push_back(nextNode);
            prev = curr;
            curr = nextNode;
        }

        if (sb.u == sb.v) return false;
        sb.length = static_cast<int>(sb.internalNodes.size());
        internalNodesAccountedFor += sb.length;
        outBridges.push_back(sb);
    }

    if (visitedEdges.size() != remEdges.size()) return false;
    if (internalNodesAccountedFor != static_cast<int>(remNodes.size())) return false;
    if (static_cast<int>(outBridges.size()) != expectedCount) return false;

    return true;
}

QString buildPolycyclicBaseName(
    const Graph &g,
    const std::set<int> &ringUnionNodes,
    const PolycyclicEvalResult &evalRes,
    const NumberingCand &cand,
    bool &outRejectedAsMancudeFusion) {
    outRejectedAsMancudeFusion = false;
    if (!evalRes.valid || evalRes.mainRingAndBridgeLengths.size() != 3) return "";

    std::vector<int> lengths = evalRes.mainRingAndBridgeLengths;
    std::vector<std::pair<int, int>> dbLocs = cand.doubleBondLocants;
    std::vector<std::pair<int, int>> tbLocs = cand.tripleBondLocants;

    for (const auto &gb : g.bonds) {
        if (ringUnionNodes.count(gb.u) && ringUnionNodes.count(gb.v)) {
            if (gb.order == 4) {
                outRejectedAsMancudeFusion = true;
                return "";
            }
        }
    }

    int totalCarbons = evalRes.totalCarbons;
    QString root = chainRoot(totalCarbons);
    if (root.isEmpty()) return "";

    auto formatBondLoc = [](const std::pair<int, int> &p) -> QString {
        if (p.second - p.first == 1) return QString::number(p.first);
        return QString("%1(%2)").arg(p.first).arg(p.second);
    };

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
        QStringList dStrs, tStrs;
        for (const auto &p : dbLocs) dStrs.append(formatBondLoc(p));
        for (const auto &p : tbLocs) tStrs.append(formatBondLoc(p));
        QString dPart = (dbLocs.size() > 1) ? QString("%1-%2en").arg(dStrs.join(","), multiPrefix(static_cast<int>(dbLocs.size()))) : QString("%1-en").arg(dStrs[0]);
        QString tPart = (tbLocs.size() > 1) ? QString("%1-%2yne").arg(tStrs.join(","), multiPrefix(static_cast<int>(tbLocs.size()))) : QString("%1-yne").arg(tStrs[0]);
        infix = QString("-%1-%2").arg(dPart, tPart);
    }

    QString bracket = QString("[%1.%2.%3").arg(lengths[0]).arg(lengths[1]).arg(lengths[2]);
    for (const auto &sb : cand.secondaryBridges) {
        bracket += QString(".%1^{%2,%3}").arg(sb.length).arg(sb.locant1).arg(sb.locant2);
    }
    bracket += "]";

    QString ringPrefix = multiPrefix(evalRes.ringCount) + "cyclo";
    std::map<int, std::vector<int>> locantsByZ;
    for (int n : ringUnionNodes) {
        if (g.nodes[n].atomicNumber != 6) {
            auto it = cand.locantOf.find(n);
            if (it != cand.locantOf.end()) locantsByZ[g.nodes[n].atomicNumber].push_back(it->second);
        }
    }
    QString heteroPrefix = buildSkeletalReplacementPrefix(locantsByZ, false);
    return heteroPrefix + ringPrefix + bracket + root + infix;
}

bool lessDoubleBondLocants(
    const std::vector<std::pair<int, int>> &a,
    const std::vector<std::pair<int, int>> &b)
{
    auto countComp = [](const std::vector<std::pair<int, int>> &bs) {
        int c = 0;
        for (const auto &p : bs) {
            if (p.second - p.first != 1) c++;
        }
        return c;
    };
    int ac = countComp(a), bc = countComp(b);
    if (ac != bc) return ac < bc;
    std::vector<int> ap, bp;
    for (const auto &p : a) ap.push_back(p.first);
    for (const auto &p : b) bp.push_back(p.first);
    if (ap != bp) return ap < bp;
    return a < b;
}

static std::vector<Graph> enumerateOneFactorGraphs(
    const Graph &g,
    const std::set<int> &ringUnionNodes,
    const std::vector<std::pair<int, int>> &aromEdges,
    const std::vector<int> &needDouble)
{
    std::vector<Graph> out;
    if (aromEdges.empty() || needDouble.empty() || (needDouble.size() % 2) != 0) return out;
    std::set<int> needSet(needDouble.begin(), needDouble.end());
    std::map<int, int> needIdx;
    for (size_t i = 0; i < needDouble.size(); ++i) needIdx[needDouble[i]] = static_cast<int>(i);
    int M = static_cast<int>(needDouble.size());
    std::vector<std::vector<int>> hAdj(M);
    for (const auto &ek : aromEdges) {
        if (needSet.count(ek.first) && needSet.count(ek.second)) {
            int iu = needIdx[ek.first], iv = needIdx[ek.second];
            hAdj[iu].push_back(iv);
            hAdj[iv].push_back(iu);
        }
    }
    std::vector<bool> compVis(M, false);
    std::vector<std::vector<std::vector<std::pair<int, int>>>> allCompMatchings;
    int totalCombos = 1;
    bool enumOk = true;
    for (int s = 0; s < M && enumOk; ++s) {
        if (compVis[s]) continue;
        std::vector<int> comp;
        compVis[s] = true;
        comp.push_back(s);
        for (size_t qi = 0; qi < comp.size(); ++qi) {
            for (int nxt : hAdj[comp[qi]]) {
                if (!compVis[nxt]) {
                    compVis[nxt] = true;
                    comp.push_back(nxt);
                }
            }
        }
        if (comp.size() % 2 != 0) { enumOk = false; break; }
        std::sort(comp.begin(), comp.end());
        int K = static_cast<int>(comp.size());
        std::map<int, int> localIdx;
        for (int ci = 0; ci < K; ++ci) localIdx[comp[ci]] = ci;
        std::vector<std::vector<int>> localAdj(K);
        for (int ci = 0; ci < K; ++ci) {
            for (int nxt : hAdj[comp[ci]]) {
                localAdj[ci].push_back(localIdx[nxt]);
            }
            std::sort(localAdj[ci].begin(), localAdj[ci].end());
        }
        std::vector<std::vector<std::pair<int, int>>> compMatchings;
        std::vector<bool> matched(K, false);
        std::vector<std::pair<int, int>> curMatch;
        std::function<void()> backtrackMatch = [&]() {
            if (compMatchings.size() > 16) return;
            int firstFree = -1;
            for (int ci = 0; ci < K; ++ci) {
                if (!matched[ci]) { firstFree = ci; break; }
            }
            if (firstFree == -1) {
                compMatchings.push_back(curMatch);
                return;
            }
            matched[firstFree] = true;
            int origU = needDouble[comp[firstFree]];
            for (int nb : localAdj[firstFree]) {
                if (matched[nb]) continue;
                matched[nb] = true;
                int origV = needDouble[comp[nb]];
                curMatch.push_back({std::min(origU, origV), std::max(origU, origV)});
                backtrackMatch();
                curMatch.pop_back();
                matched[nb] = false;
                if (compMatchings.size() > 16) break;
            }
            matched[firstFree] = false;
        };
        backtrackMatch();
        if (compMatchings.empty() || compMatchings.size() > 16) { enumOk = false; break; }
        if (totalCombos > 32 / static_cast<int>(compMatchings.size())) { enumOk = false; break; }
        totalCombos *= static_cast<int>(compMatchings.size());
        allCompMatchings.push_back(std::move(compMatchings));
    }
    if (!enumOk || allCompMatchings.empty() || totalCombos > 32) return out;
    std::vector<std::set<std::pair<int, int>>> combinedSets(1);
    for (const auto &cmList : allCompMatchings) {
        std::vector<std::set<std::pair<int, int>>> nextSets;
        nextSets.reserve(combinedSets.size() * cmList.size());
        for (const auto &baseSet : combinedSets) {
            for (const auto &cm : cmList) {
                auto ns = baseSet;
                ns.insert(cm.begin(), cm.end());
                nextSets.push_back(std::move(ns));
            }
        }
        combinedSets = std::move(nextSets);
    }
    for (const auto &dblEdgeSet : combinedSets) {
        Graph gm = g;
        for (auto &gb : gm.bonds) {
            if (ringUnionNodes.count(gb.u) && ringUnionNodes.count(gb.v) && gb.order == 4) {
                auto ek = std::make_pair(std::min(gb.u, gb.v), std::max(gb.u, gb.v));
                gb.order = dblEdgeSet.count(ek) ? 2 : 1;
            }
        }
        for (int u : ringUnionNodes) {
            for (size_t k = 0; k < gm.nodes[u].neighbors.size(); ++k) {
                int v = gm.nodes[u].neighbors[k];
                if (!ringUnionNodes.count(v)) continue;
                if (gm.nodes[u].bondOrders[k] == 4) {
                    auto ek = std::make_pair(std::min(u, v), std::max(u, v));
                    gm.nodes[u].bondOrders[k] = dblEdgeSet.count(ek) ? 2 : 1;
                }
            }
        }
        out.push_back(std::move(gm));
    }
    return out;
}

static std::vector<Graph> resolveLocalAromaticKekule(
    const Graph &g,
    const std::set<int> &ringUnionNodes)
{
    std::vector<std::pair<int, int>> aromEdges;
    std::set<int> aromNodes;
    for (const auto &gb : g.bonds) {
        if (ringUnionNodes.count(gb.u) && ringUnionNodes.count(gb.v) && gb.order == 4) {
            aromEdges.push_back({std::min(gb.u, gb.v), std::max(gb.u, gb.v)});
            aromNodes.insert(gb.u);
            aromNodes.insert(gb.v);
        }
    }
    if (aromEdges.empty()) return {};
    std::vector<int> needDouble;
    for (int rn : aromNodes) {
        bool hasExplicitMult = false;
        for (int bo : g.nodes[rn].bondOrders) {
            if (bo == 2 || bo == 3) { hasExplicitMult = true; break; }
        }
        if (hasExplicitMult) continue;
        int z = g.nodes[rn].atomicNumber;
        if (z == 6) {
            needDouble.push_back(rn);
        } else if ((z == 7 || z == 15 || z == 33) &&
                   g.nodes[rn].neighbors.size() == 2 && g.nodes[rn].totalH == 0) {
            needDouble.push_back(rn);
        }
    }
    return enumerateOneFactorGraphs(g, ringUnionNodes, aromEdges, needDouble);
}

int countRingHeteroatoms(const Graph &g, const std::set<int> &nodeSet)
{
    int cnt = 0;
    for (int n : nodeSet) {
        if (n >= 0 && n < static_cast<int>(g.nodes.size()) && g.nodes[n].atomicNumber != 6) {
            ++cnt;
        }
    }
    return cnt;
}

static std::vector<Graph> enumerateCanonicalKekuleCandidates(
    const Graph &g,
    const std::set<int> &ringUnionNodes,
    const std::map<std::pair<int, int>, int> &kekBondOrders,
    Graph &&fallbackGraph)
{
    std::vector<std::pair<int, int>> aromEdges;
    std::map<int, int> dblDeg;
    for (const auto &gb : g.bonds) {
        if (ringUnionNodes.count(gb.u) && ringUnionNodes.count(gb.v) && gb.order == 4) {
            auto ek = std::make_pair(std::min(gb.u, gb.v), std::max(gb.u, gb.v));
            aromEdges.push_back(ek);
            auto itK = kekBondOrders.find(ek);
            if (itK != kekBondOrders.end() && itK->second == 2) {
                dblDeg[ek.first]++;
                dblDeg[ek.second]++;
            }
        }
    }
    bool canEnum = !aromEdges.empty();
    std::vector<int> needDouble;
    for (int rn : ringUnionNodes) {
        int dd = dblDeg.count(rn) ? dblDeg[rn] : 0;
        if (dd > 1) { canEnum = false; break; }
        if (dd == 1) needDouble.push_back(rn);
    }
    if (canEnum) {
        std::vector<Graph> out = enumerateOneFactorGraphs(g, ringUnionNodes, aromEdges, needDouble);
        if (!out.empty()) return out;
    }
    std::vector<Graph> fallbackOut;
    fallbackOut.push_back(std::move(fallbackGraph));
    return fallbackOut;
}

std::vector<Graph> buildVonBaeyerCandidateGraphs(
    const Graph &g,
    const std::set<int> &ringUnionNodes,
    bool allowHeteroatoms,
    bool allowSingle6Aromatic,
    int mol,
    const std::map<int, int> *indigoToGraphIdx,
    bool allowGeneralDearomatize)
{
    int V_ring = static_cast<int>(ringUnionNodes.size());
    if (V_ring < 3 || V_ring > 56) return {};
    for (int n : ringUnionNodes) {
        if (g.nodes[n].atomicNumber != 6 && (!allowHeteroatoms || hwSeniorityRank(g.nodes[n].atomicNumber) == 99)) {
            return {};
        }
    }
    int ringEdges = 0;
    std::set<int> aromAtoms;
    int aromBondCount = 0;
    for (const auto &gb : g.bonds) {
        if (ringUnionNodes.count(gb.u) && ringUnionNodes.count(gb.v)) {
            if (gb.order == 4) {
                aromAtoms.insert(gb.u);
                aromAtoms.insert(gb.v);
                aromBondCount++;
            } else if (gb.order != 1 && gb.order != 2 && gb.order != 3) {
                return {};
            }
            ringEdges++;
        }
    }
    if (ringEdges - V_ring + 1 < 3) return {};

    std::set<int> vis{*ringUnionNodes.begin()};
    std::vector<int> q{*ringUnionNodes.begin()};
    for (size_t head = 0; head < q.size(); ++head) {
        for (int nei : g.nodes[q[head]].neighbors) {
            if (ringUnionNodes.count(nei) && vis.insert(nei).second) q.push_back(nei);
        }
    }
    if (vis.size() != ringUnionNodes.size()) return {};

    std::vector<Graph> out;
    if (aromBondCount == 0) {
        out.push_back(g);
        return out;
    }
    int nonAromRingEdges = ringEdges - aromBondCount;
    if (allowSingle6Aromatic && nonAromRingEdges >= 4) {
        bool allAromCarbon = true;
        for (int a : aromAtoms) {
            if (g.nodes[a].atomicNumber != 6) { allAromCarbon = false; break; }
        }
        if (allAromCarbon) {
            std::set<int> seenArom;
            std::vector<std::vector<int>> cycles6;
            std::vector<std::vector<int>> troponeCycles7;
            bool cyclesOk = true;
            for (int seed : aromAtoms) {
                if (!seenArom.insert(seed).second) continue;
                std::vector<int> comp;
                std::vector<int> bfs{seed};
                for (size_t bi = 0; bi < bfs.size(); ++bi) {
                    int u = bfs[bi];
                    comp.push_back(u);
                    for (size_t k = 0; k < g.nodes[u].neighbors.size(); ++k) {
                        int v = g.nodes[u].neighbors[k];
                        if (g.nodes[u].bondOrders[k] == 4 && aromAtoms.count(v) && seenArom.insert(v).second) {
                            bfs.push_back(v);
                        }
                    }
                }
                    if (comp.size() == 6) {
                        std::set<int> compSet(comp.begin(), comp.end());
                        int compEdges = 0;
                        for (int u : comp) {
                            int deg = 0;
                            for (size_t k = 0; k < g.nodes[u].neighbors.size(); ++k) {
                                int v = g.nodes[u].neighbors[k];
                                if (g.nodes[u].bondOrders[k] == 4 && compSet.count(v)) deg++;
                            }
                            if (deg != 2) { cyclesOk = false; break; }
                            compEdges += deg;
                        }
                        if (!cyclesOk || compEdges != 12) { cyclesOk = false; break; }
                        std::vector<int> cyc;
                        int prevA = -1, curA = comp[0];
                        for (int step = 0; step < 6; ++step) {
                            cyc.push_back(curA);
                            int nxtA = -1;
                            for (size_t k = 0; k < g.nodes[curA].neighbors.size(); ++k) {
                                int nb = g.nodes[curA].neighbors[k];
                                if (compSet.count(nb) && nb != prevA && g.nodes[curA].bondOrders[k] == 4) {
                                    nxtA = nb;
                                    break;
                                }
                            }
                            if (nxtA == -1) break;
                            prevA = curA;
                            curA = nxtA;
                        }
                        if (cyc.size() != 6 || curA != comp[0]) { cyclesOk = false; break; }
                        cycles6.push_back(std::move(cyc));
                    } else if (comp.size() == 7) {
                        std::set<int> compSet(comp.begin(), comp.end());
                        int compEdges = 0;
                        int oxoSeed = -1;
                        int oxoCount = 0;
                        for (int u : comp) {
                            int deg = 0;
                            int exoDbl = 0;
                            for (size_t k = 0; k < g.nodes[u].neighbors.size(); ++k) {
                                int v = g.nodes[u].neighbors[k];
                                if (g.nodes[u].bondOrders[k] == 4 && compSet.count(v)) deg++;
                                else if (!ringUnionNodes.count(v) && g.nodes[u].bondOrders[k] == 2) exoDbl++;
                            }
                            if (deg != 2) { cyclesOk = false; break; }
                            if (exoDbl == 1) { oxoSeed = u; oxoCount++; }
                            else if (exoDbl > 1) { cyclesOk = false; break; }
                            compEdges += deg;
                        }
                        if (!cyclesOk || compEdges != 14 || oxoCount != 1 || oxoSeed == -1) { cyclesOk = false; break; }
                        std::vector<int> tCyc;
                        int prevA = -1, curA = oxoSeed;
                        for (int step = 0; step < 7; ++step) {
                            tCyc.push_back(curA);
                            int nxtA = -1;
                            for (size_t k = 0; k < g.nodes[curA].neighbors.size(); ++k) {
                                int nb = g.nodes[curA].neighbors[k];
                                if (compSet.count(nb) && nb != prevA && g.nodes[curA].bondOrders[k] == 4) {
                                    nxtA = nb;
                                    break;
                                }
                            }
                            if (nxtA == -1) break;
                            prevA = curA;
                            curA = nxtA;
                        }
                        if (tCyc.size() != 7 || curA != oxoSeed) { cyclesOk = false; break; }
                        troponeCycles7.push_back(std::move(tCyc));
                    } else {
                        cyclesOk = false;
                        break;
                    }
                    if (cycles6.size() + troponeCycles7.size() > 5) { cyclesOk = false; break; }
                }
                if (cyclesOk && (!cycles6.empty() || !troponeCycles7.empty())) {
                    int combos = 1 << static_cast<int>(cycles6.size());
                    for (int mask = 0; mask < combos; ++mask) {
                        Graph gk = g;
                        auto setEdge = [&](int u, int v, int ord) {
                            for (auto &gb : gk.bonds) {
                                if ((gb.u == u && gb.v == v) || (gb.u == v && gb.v == u)) gb.order = ord;
                            }
                            for (size_t k = 0; k < gk.nodes[u].neighbors.size(); ++k) {
                                if (gk.nodes[u].neighbors[k] == v) gk.nodes[u].bondOrders[k] = ord;
                            }
                            for (size_t k = 0; k < gk.nodes[v].neighbors.size(); ++k) {
                                if (gk.nodes[v].neighbors[k] == u) gk.nodes[v].bondOrders[k] = ord;
                            }
                        };
                        for (size_t ci = 0; ci < cycles6.size(); ++ci) {
                            int phaseOffset = (mask >> ci) & 1;
                            for (int k = 0; k < 6; ++k) {
                                setEdge(cycles6[ci][k], cycles6[ci][(k + 1) % 6], ((k + phaseOffset) % 2 == 0) ? 1 : 2);
                            }
                        }
                        for (const auto &tCyc : troponeCycles7) {
                            for (int k = 0; k < 7; ++k) {
                                setEdge(tCyc[k], tCyc[(k + 1) % 7], (k % 2 == 0) ? 1 : 2);
                            }
                        }
                        out.push_back(std::move(gk));
                    }
                    return out;
                }
        }
    }

    bool hasExoCarbonylOnRing = false;
    for (int rn : ringUnionNodes) {
        for (size_t k = 0; k < g.nodes[rn].neighbors.size(); ++k) {
            int nei = g.nodes[rn].neighbors[k];
            if (!ringUnionNodes.count(nei) && g.nodes[rn].bondOrders[k] == 2 &&
                (g.nodes[nei].atomicNumber == 8 || g.nodes[nei].atomicNumber == 16)) {
                hasExoCarbonylOnRing = true;
                break;
            }
        }
        if (hasExoCarbonylOnRing) break;
    }

    int heteroInUnion = allowHeteroatoms ? countRingHeteroatoms(g, ringUnionNodes) : 0;
    if (allowGeneralDearomatize && mol >= 0 && indigoToGraphIdx != nullptr &&
        (nonAromRingEdges >= 2 || hasExoCarbonylOnRing || heteroInUnion >= 2)) {
        int kekMol = indigoClone(mol);
        if (kekMol >= 0) {
            indigoDearomatize(kekMol);
            std::map<std::pair<int, int>, int> kekBondOrders;
            int bIter = indigoIterateBonds(kekMol);
            if (bIter >= 0) {
                int bHandle = 0;
                while ((bHandle = indigoNext(bIter)) != 0) {
                    int bs = indigoSource(bHandle), be = indigoDestination(bHandle);
                    int is = indigoIndex(bs), ie = indigoIndex(be);
                    int ord = indigoBondOrder(bHandle);
                    indigoFree(bs); indigoFree(be); indigoFree(bHandle);
                    auto itU = indigoToGraphIdx->find(is);
                    auto itV = indigoToGraphIdx->find(ie);
                    if (itU != indigoToGraphIdx->end() && itV != indigoToGraphIdx->end()) {
                        int gu = itU->second, gv = itV->second;
                        if (ringUnionNodes.count(gu) && ringUnionNodes.count(gv) && ord >= 1 && ord <= 3) {
                            kekBondOrders[{std::min(gu, gv), std::max(gu, gv)}] = ord;
                        }
                    }
                }
                indigoFree(bIter);
            }
            indigoFree(kekMol);
            Graph gk = g;
            bool allResolved = !kekBondOrders.empty();
            for (auto &gb : gk.bonds) {
                if (ringUnionNodes.count(gb.u) && ringUnionNodes.count(gb.v) && gb.order == 4) {
                    auto key = std::make_pair(std::min(gb.u, gb.v), std::max(gb.u, gb.v));
                    auto it = kekBondOrders.find(key);
                    if (it == kekBondOrders.end()) { allResolved = false; break; }
                    gb.order = it->second;
                }
            }
            if (allResolved) {
                for (size_t u = 0; u < gk.nodes.size(); ++u) {
                    if (!ringUnionNodes.count(static_cast<int>(u))) continue;
                    for (size_t k = 0; k < gk.nodes[u].neighbors.size(); ++k) {
                        int v = gk.nodes[u].neighbors[k];
                        if (!ringUnionNodes.count(v)) continue;
                        if (gk.nodes[u].bondOrders[k] == 4) {
                            auto key = std::make_pair(std::min(static_cast<int>(u), v), std::max(static_cast<int>(u), v));
                            auto it = kekBondOrders.find(key);
                            if (it == kekBondOrders.end()) { allResolved = false; break; }
                            gk.nodes[u].bondOrders[k] = it->second;
                        }
                    }
                    if (!allResolved) break;
                }
            }
            if (allResolved) {
                return enumerateCanonicalKekuleCandidates(g, ringUnionNodes, kekBondOrders, std::move(gk));
            }
        }
        std::vector<Graph> localKek = resolveLocalAromaticKekule(g, ringUnionNodes);
        if (!localKek.empty()) return localKek;
    }
    return {};
}

std::vector<Graph> buildBicyclicCandidateGraphs(
    const Graph &g,
    int mol,
    const std::map<int, int> *indigoToGraphIdx,
    const std::set<int> &ringUnionNodes,
    bool allowAromaticRing)
{
    int V_ring = static_cast<int>(ringUnionNodes.size());
    if (V_ring < 3 || V_ring > 40) return {};
    for (int n : ringUnionNodes) {
        if (g.nodes[n].atomicNumber != 6 && hwSeniorityRank(g.nodes[n].atomicNumber) == 99) {
            return {};
        }
    }
    int ringEdges = 0;
    std::set<int> aromAtoms;
    int aromBondCount = 0;
    for (const auto &gb : g.bonds) {
        if (ringUnionNodes.count(gb.u) && ringUnionNodes.count(gb.v)) {
            if (gb.order == 4) {
                aromAtoms.insert(gb.u);
                aromAtoms.insert(gb.v);
                aromBondCount++;
            } else if (gb.order != 1 && gb.order != 2 && gb.order != 3) {
                return {};
            }
            ringEdges++;
        }
    }
    if (ringEdges - V_ring + 1 != 2) return {};

    std::set<int> vis{*ringUnionNodes.begin()};
    std::vector<int> q{*ringUnionNodes.begin()};
    for (size_t head = 0; head < q.size(); ++head) {
        for (int nei : g.nodes[q[head]].neighbors) {
            if (ringUnionNodes.count(nei) && vis.insert(nei).second) q.push_back(nei);
        }
    }
    if (vis.size() != ringUnionNodes.size()) return {};

    std::vector<Graph> out;
    if (aromBondCount == 0) {
        out.push_back(g);
        return out;
    }
    if (!allowAromaticRing) return {};

    int nonAromRingEdges = ringEdges - aromBondCount;
    if (aromAtoms.size() == 6 && aromBondCount == 6 && nonAromRingEdges >= 2) {
        bool allC = true;
        for (int a : aromAtoms) {
            if (g.nodes[a].atomicNumber != 6) { allC = false; break; }
        }
        if (allC) {
            std::vector<int> cyc;
            int prevA = -1, curA = *aromAtoms.begin();
            for (int step = 0; step < 6; ++step) {
                cyc.push_back(curA);
                int nxtA = -1;
                for (size_t k = 0; k < g.nodes[curA].neighbors.size(); ++k) {
                    int nb = g.nodes[curA].neighbors[k];
                    if (aromAtoms.count(nb) && nb != prevA && g.nodes[curA].bondOrders[k] == 4) {
                        nxtA = nb;
                        break;
                    }
                }
                if (nxtA == -1) break;
                prevA = curA;
                curA = nxtA;
            }
            if (cyc.size() == 6 && curA == cyc[0]) {
                for (int phase = 0; phase < 2; ++phase) {
                    Graph gk = g;
                    auto setEdge = [&](int u, int v, int ord) {
                        for (auto &gb : gk.bonds) {
                            if ((gb.u == u && gb.v == v) || (gb.u == v && gb.v == u)) gb.order = ord;
                        }
                        for (size_t k = 0; k < gk.nodes[u].neighbors.size(); ++k) {
                            if (gk.nodes[u].neighbors[k] == v) gk.nodes[u].bondOrders[k] = ord;
                        }
                        for (size_t k = 0; k < gk.nodes[v].neighbors.size(); ++k) {
                            if (gk.nodes[v].neighbors[k] == u) gk.nodes[v].bondOrders[k] = ord;
                        }
                    };
                    for (int k = 0; k < 6; ++k) {
                        setEdge(cyc[k], cyc[(k + 1) % 6], ((k + phase) % 2 == 0) ? 1 : 2);
                    }
                    out.push_back(std::move(gk));
                }
                return out;
            }
        }
    }

    if (mol >= 0 && indigoToGraphIdx != nullptr && nonAromRingEdges >= 1) {
        int kekMol = indigoClone(mol);
        if (kekMol >= 0) {
            indigoDearomatize(kekMol);
            std::map<std::pair<int, int>, int> kekBondOrders;
            int bIter = indigoIterateBonds(kekMol);
            if (bIter >= 0) {
                int bHandle = 0;
                while ((bHandle = indigoNext(bIter)) != 0) {
                    int bs = indigoSource(bHandle), be = indigoDestination(bHandle);
                    int is = indigoIndex(bs), ie = indigoIndex(be);
                    int ord = indigoBondOrder(bHandle);
                    indigoFree(bs); indigoFree(be); indigoFree(bHandle);
                    auto itU = indigoToGraphIdx->find(is);
                    auto itV = indigoToGraphIdx->find(ie);
                    if (itU != indigoToGraphIdx->end() && itV != indigoToGraphIdx->end()) {
                        int gu = itU->second, gv = itV->second;
                        if (ringUnionNodes.count(gu) && ringUnionNodes.count(gv) && ord >= 1 && ord <= 3) {
                            kekBondOrders[{std::min(gu, gv), std::max(gu, gv)}] = ord;
                        }
                    }
                }
                indigoFree(bIter);
            }
            indigoFree(kekMol);
            Graph gk = g;
            bool allResolved = !kekBondOrders.empty();
            for (auto &gb : gk.bonds) {
                if (ringUnionNodes.count(gb.u) && ringUnionNodes.count(gb.v) && gb.order == 4) {
                    auto key = std::make_pair(std::min(gb.u, gb.v), std::max(gb.u, gb.v));
                    auto it = kekBondOrders.find(key);
                    if (it == kekBondOrders.end()) { allResolved = false; break; }
                    gb.order = it->second;
                }
            }
            if (allResolved) {
                for (size_t u = 0; u < gk.nodes.size(); ++u) {
                    if (!ringUnionNodes.count(static_cast<int>(u))) continue;
                    for (size_t k = 0; k < gk.nodes[u].neighbors.size(); ++k) {
                        int v = gk.nodes[u].neighbors[k];
                        if (!ringUnionNodes.count(v)) continue;
                        if (gk.nodes[u].bondOrders[k] == 4) {
                            auto key = std::make_pair(std::min(static_cast<int>(u), v), std::max(static_cast<int>(u), v));
                            auto it = kekBondOrders.find(key);
                            if (it == kekBondOrders.end()) { allResolved = false; break; }
                            gk.nodes[u].bondOrders[k] = it->second;
                        }
                    }
                    if (!allResolved) break;
                }
            }
            if (allResolved) {
                return enumerateCanonicalKekuleCandidates(g, ringUnionNodes, kekBondOrders, std::move(gk));
            }
        }
    }
    if (allowAromaticRing && countRingHeteroatoms(g, ringUnionNodes) >= 2) {
        std::vector<Graph> localKek = resolveLocalAromaticKekule(g, ringUnionNodes);
        if (!localKek.empty()) return localKek;
    }
    return {};
}

PolycyclicEvalResult evaluatePolycyclicVonBaeyerSystem(
    const Graph& g,
    const std::set<int>& ringUnionNodes,
    const std::vector<std::pair<int, QString>>& ringSubstituents,
    const std::set<int>& principalRingAtoms)
{
    PolycyclicEvalResult res;
    int V_ring = static_cast<int>(ringUnionNodes.size());
    if (V_ring < 3 || V_ring > 56) {
        res.error = "Ring size out of bounds.";
        return res;
    }

    for (int n : ringUnionNodes) {
        if (g.nodes[n].atomicNumber != 6 && hwSeniorityRank(g.nodes[n].atomicNumber) == 99) {
            res.error = "Heteroatoms in polycyclic systems are not supported.";
            return res;
        }
        int ringDeg = 0;
        for (int nei : g.nodes[n].neighbors) {
            if (ringUnionNodes.count(nei)) ringDeg++;
        }
        if (ringDeg < 2) {
            res.error = "Every ring atom must have ring-degree >= 2.";
            return res;
        }
    }

    int ringBondCount = 0;
    for (const auto &gb : g.bonds) {
        if (ringUnionNodes.count(gb.u) && ringUnionNodes.count(gb.v)) {
            if (gb.order == 4) {
                res.error = "Aromatic bonds are not supported in von Baeyer systems.";
                return res;
            }
            ringBondCount++;
        }
    }

    int R = ringBondCount - V_ring + 1;
    if (R < 3) {
        res.error = "Cyclomatic number R < 3.";
        return res;
    }
    if (R > 9) {
        res.error = "Polycyclic von Baeyer systems above nonacyclic (R > 9) are not supported.";
        return res;
    }
    res.ringCount = R;
    res.totalCarbons = V_ring;

    std::vector<int> nodeList(ringUnionNodes.begin(), ringUnionNodes.end());
    std::map<int, int> nodeToIdx;
    for (int i = 0; i < V_ring; ++i) nodeToIdx[nodeList[i]] = i;

    std::vector<std::vector<int>> adj(V_ring);
    std::set<std::pair<int, int>> edgeSet;
    for (const auto &gb : g.bonds) {
        if (ringUnionNodes.count(gb.u) && ringUnionNodes.count(gb.v)) {
            int u = nodeToIdx[gb.u];
            int v = nodeToIdx[gb.v];
            adj[u].push_back(v);
            adj[v].push_back(u);
            edgeSet.insert({std::min(u, v), std::max(u, v)});
        }
    }

    const uint64_t allNodesMask = (V_ring >= 64) ? ~0ULL : ((1ULL << V_ring) - 1ULL);
    std::vector<uint64_t> adjMask(V_ring, 0);
    for (int u = 0; u < V_ring; ++u) {
        for (int v : adj[u]) adjMask[u] |= (1ULL << v);
    }

    // Enumerate simple cycles with lossless bitmask reachability + length pruning
    std::vector<std::vector<int>> allCycles;
    std::vector<int> path;
    uint64_t visitedMask = 0;
    int bestCycleLenFound = 3;
    std::function<void(int, int)> dfsCycle = [&](int start, int curr) {
        if (allCycles.size() >= 5000) return;
        for (int nxt : adj[curr]) {
            if (nxt == start && path.size() >= 3) {
                if (path[1] < path.back()) {
                    const int curLen = static_cast<int>(path.size());
                    if (curLen > bestCycleLenFound) {
                        bestCycleLenFound = curLen;
                        allCycles.clear();
                        allCycles.push_back(path);
                    } else if (curLen == bestCycleLenFound) {
                        allCycles.push_back(path);
                    }
                }
            } else if (nxt > start && !(visitedMask & (1ULL << nxt))) {
                uint64_t allowed = (~visitedMask) & (~((1ULL << (start + 1)) - 1ULL)) & allNodesMask;
                if (static_cast<int>(path.size()) + __builtin_popcountll(allowed) < bestCycleLenFound) continue;
                if (adj[curr].size() >= 3) {
                    uint64_t reach = (1ULL << nxt);
                    uint64_t frontier = reach;
                    while (frontier) {
                        int b = __builtin_ctzll(frontier);
                        frontier &= frontier - 1ULL;
                        uint64_t nb = adjMask[b] & allowed & ~reach;
                        reach |= nb;
                        frontier |= nb;
                    }
                    if ((reach & adjMask[start]) == 0) continue;
                    if (static_cast<int>(path.size()) + __builtin_popcountll(reach) < bestCycleLenFound) continue;
                }

                visitedMask |= (1ULL << nxt);
                path.push_back(nxt);
                dfsCycle(start, nxt);
                path.pop_back();
                visitedMask &= ~(1ULL << nxt);
            }
        }
    };
    for (int s = 0; s < V_ring; ++s) {
        if (V_ring - s < bestCycleLenFound) break;
        visitedMask |= (1ULL << s);
        path.push_back(s);
        dfsCycle(s, s);
        path.pop_back();
        visitedMask &= ~(1ULL << s);
    }
    if (allCycles.empty()) {
        res.error = "No simple cycles found.";
        return res;
    }
    int maxCycleLen = 0;
    for (const auto &c : allCycles) {
        if ((int)c.size() > maxCycleLen) maxCycleLen = (int)c.size();
    }

    struct DecompCand {
        int cycleLen;
        int cLen;
        int bLen;
        std::vector<int> sortedSecondaryLengths;
        std::vector<int> cycleNodes;
        int b1, b2;
        std::vector<int> arm1;
        std::vector<int> arm2;
        std::vector<int> mainBridgeInternal;
        std::vector<SecBridgeExtracted> secondaryBridges;
    };
    std::vector<DecompCand> decompositions;

    for (const auto &c : allCycles) {
        if ((int)c.size() != maxCycleLen) continue;
        std::set<int> cSet(c.begin(), c.end());
        uint64_t cMask = 0;
        for (int u : c) cMask |= (1ULL << u);
        uint64_t mustCoverOutsideC = 0;
        for (int v = 0; v < V_ring; ++v) {
            if (!(cMask & (1ULL << v)) && adj[v].size() != 2) {
                mustCoverOutsideC |= (1ULL << v);
            }
        }
        std::set<std::pair<int, int>> cEdges;
        for (size_t i = 0; i < c.size(); ++i) {
            int u = c[i], v = c[(i + 1) % c.size()];
            cEdges.insert({std::min(u, v), std::max(u, v)});
        }

        for (size_t i = 0; i < c.size(); ++i) {
            if (adj[c[i]].size() < 3) continue;
            for (size_t j = i + 1; j < c.size(); ++j) {
                if (adj[c[j]].size() < 3) continue;
                int b1 = c[i], b2 = c[j];
                std::vector<int> arm1;
                size_t k = (i + 1) % c.size();
                while (k != j) {
                    arm1.push_back(c[k]);
                    k = (k + 1) % c.size();
                }
                std::vector<int> arm2;
                k = (j + 1) % c.size();
                while (k != i) {
                    arm2.push_back(c[k]);
                    k = (k + 1) % c.size();
                }

                int armB_len = std::min(arm1.size(), arm2.size());

                std::vector<std::vector<int>> mainBridges;
                if (mustCoverOutsideC == 0 &&
                    edgeSet.count({std::min(b1, b2), std::max(b1, b2)}) &&
                    !cEdges.count({std::min(b1, b2), std::max(b1, b2)})) {
                    mainBridges.push_back({});
                }
                std::vector<int> bPath;
                uint64_t bVisitedMask = 0;
                std::function<void(int)> dfsBridge = [&](int curr) {
                    for (int nxt : adj[curr]) {
                        if (nxt == b2) {
                            if (!bPath.empty() && (bVisitedMask & mustCoverOutsideC) == mustCoverOutsideC) {
                                mainBridges.push_back(bPath);
                            }
                        } else if (!(cMask & (1ULL << nxt)) && !(bVisitedMask & (1ULL << nxt))) {
                            uint64_t allowedOut = (~cMask) & (~bVisitedMask) & allNodesMask;
                            uint64_t reachOut = (1ULL << nxt);
                            uint64_t frontier = reachOut;
                            while (frontier) {
                                int b = __builtin_ctzll(frontier);
                                frontier &= frontier - 1ULL;
                                uint64_t nb = adjMask[b] & allowedOut & ~reachOut;
                                reachOut |= nb;
                                frontier |= nb;
                            }
                            if ((reachOut & adjMask[b2]) == 0) continue;
                            if (((bVisitedMask | reachOut) & mustCoverOutsideC) != mustCoverOutsideC) continue;

                            bVisitedMask |= (1ULL << nxt);
                            bPath.push_back(nxt);
                            dfsBridge(nxt);
                            bPath.pop_back();
                            bVisitedMask &= ~(1ULL << nxt);
                        }
                    }
                };
                dfsBridge(b1);

                for (const auto &mbr : mainBridges) {
                    int cLen = static_cast<int>(mbr.size());
                    std::set<std::pair<int, int>> coreEdges = cEdges;
                    int prev = b1;
                    for (int node : mbr) {
                        coreEdges.insert({std::min(prev, node), std::max(prev, node)});
                        prev = node;
                    }
                    coreEdges.insert({std::min(prev, b2), std::max(prev, b2)});

                    std::set<int> coreNodes = cSet;
                    for (int node : mbr) coreNodes.insert(node);

                    std::set<std::pair<int, int>> remEdges;
                    for (const auto &e : edgeSet) {
                        if (!coreEdges.count(e)) remEdges.insert(e);
                    }
                    std::set<int> remNodes;
                    for (int idx = 0; idx < V_ring; ++idx) {
                        if (!coreNodes.count(idx)) remNodes.insert(idx);
                    }

                    std::vector<SecBridgeExtracted> secBridges;
                    if (!extractSecondaryBridges(remEdges, coreNodes, remNodes, R - 2, secBridges)) {
                        continue;
                    }

                    std::vector<int> secLengths;
                    for (const auto &sb : secBridges) secLengths.push_back(sb.length);
                    std::sort(secLengths.rbegin(), secLengths.rend());

                    DecompCand dc;
                    dc.cycleLen = maxCycleLen;
                    dc.cLen = cLen;
                    dc.bLen = armB_len;
                    dc.sortedSecondaryLengths = secLengths;
                    dc.cycleNodes = c;
                    dc.b1 = b1;
                    dc.b2 = b2;
                    dc.arm1 = arm1;
                    dc.arm2 = arm2;
                    dc.mainBridgeInternal = mbr;
                    dc.secondaryBridges = secBridges;
                    decompositions.push_back(dc);
                }
            }
        }
    }

    if (decompositions.empty()) {
        res.error = "No valid polycyclic decomposition found.";
        return res;
    }

    auto decompRankLess = [](const DecompCand &a, const DecompCand &b) {
        if (a.cLen != b.cLen) return a.cLen < b.cLen;
        if (a.bLen != b.bLen) return a.bLen < b.bLen;
        return a.sortedSecondaryLengths < b.sortedSecondaryLengths;
    };
    auto bestDecompIt = std::max_element(decompositions.begin(), decompositions.end(), decompRankLess);

    std::vector<DecompCand> winningDecomps;
    for (const auto &dc : decompositions) {
        if (!decompRankLess(*bestDecompIt, dc) && !decompRankLess(dc, *bestDecompIt)) {
            winningDecomps.push_back(dc);
        }
    }

    auto orientPath = [](const std::vector<int> &p, int startNode, int origU, int origV) -> std::vector<int> {
        if (startNode == origU) return p;
        std::vector<int> r = p;
        std::reverse(r.begin(), r.end());
        return r;
    };

    std::vector<NumberingCand> cands;

    for (const auto &dc : winningDecomps) {
        int b1 = dc.b1, b2 = dc.b2;
        int aLen = dc.cycleLen - 2 - dc.bLen;
        int bLen = dc.bLen;
        int cLen = dc.cLen;

        for (int S : {b1, b2}) {
            int Other = (S == b1) ? b2 : b1;

            std::vector<std::pair<int, int>> armOrderings;
            if (dc.arm1.size() == dc.arm2.size()) {
                armOrderings.push_back({0, 1});
                armOrderings.push_back({1, 0});
            } else if (dc.arm1.size() > dc.arm2.size()) {
                armOrderings.push_back({0, 1});
            } else {
                armOrderings.push_back({1, 0});
            }

            for (const auto &ao : armOrderings) {
                std::vector<int> pathA = (ao.first == 0) ?
                    orientPath(dc.arm1, S, b1, b2) :
                    orientPath(dc.arm2, S, b2, b1);

                std::vector<int> pathB = (ao.second == 1) ?
                    orientPath(dc.arm2, Other, b2, b1) :
                    orientPath(dc.arm1, Other, b1, b2);

                std::vector<int> pathC = orientPath(dc.mainBridgeInternal, S, b1, b2);

                std::map<int, int> baseLocantOf;
                int loc = 1;
                baseLocantOf[nodeList[S]] = loc;
                for (int n : pathA) { loc++; baseLocantOf[nodeList[n]] = loc; }
                loc++; baseLocantOf[nodeList[Other]] = loc;
                for (int n : pathB) { loc++; baseLocantOf[nodeList[n]] = loc; }
                for (int n : pathC) { loc++; baseLocantOf[nodeList[n]] = loc; }

                std::vector<int> nonZeroIdx, zeroIdx;
                for (int si = 0; si < static_cast<int>(dc.secondaryBridges.size()); ++si) {
                    if (dc.secondaryBridges[si].length > 0) nonZeroIdx.push_back(si);
                    else zeroIdx.push_back(si);
                }

                // IUPAC P-23.2.4 / P-23.2.3: secondary bridges are numbered sequentially
                // choosing next the bridge whose attachments have the highest locant pairs
                // (decreasing higher locant, then decreasing lower locant), and cited in the
                // descriptor in decreasing bridge length then increasing (loc1, loc2).
                bool budgetExceeded = false;
                auto assignSecondaryBridges = [&](auto &self,
                                                  const std::map<int, int> &currentLocantOf,
                                                  int maxLoc,
                                                  const std::vector<int> &remaining,
                                                  const std::vector<SecondaryBridgeDesc> &assignedDescs) -> void {
                    if (budgetExceeded) return;
                    if (cands.size() >= 50000) {
                        res.error = "Polycyclic von Baeyer candidate budget exceeded.";
                        budgetExceeded = true;
                        return;
                    }
                    if (remaining.empty()) {
                        std::vector<SecondaryBridgeDesc> allDescs = assignedDescs;
                        for (int idx : zeroIdx) {
                            const auto &sb = dc.secondaryBridges[idx];
                            auto itU = currentLocantOf.find(nodeList[sb.u]);
                            auto itV = currentLocantOf.find(nodeList[sb.v]);
                            if (itU == currentLocantOf.end() || itV == currentLocantOf.end() || itU->second == itV->second) {
                                return;
                            }
                            SecondaryBridgeDesc desc;
                            desc.length = 0;
                            desc.locant1 = std::min(itU->second, itV->second);
                            desc.locant2 = std::max(itU->second, itV->second);
                            allDescs.push_back(desc);
                        }
                        std::sort(allDescs.begin(), allDescs.end(), [](const SecondaryBridgeDesc &a, const SecondaryBridgeDesc &b) {
                            if (a.length != b.length) return a.length > b.length;
                            if (a.locant1 != b.locant1) return a.locant1 < b.locant1;
                            return a.locant2 < b.locant2;
                        });
                        std::vector<int> sortedSuperscriptLocs;
                        std::vector<std::pair<int, int>> citedSuperscriptLocs;
                        for (const auto &d : allDescs) {
                            sortedSuperscriptLocs.push_back(d.locant1);
                            sortedSuperscriptLocs.push_back(d.locant2);
                            citedSuperscriptLocs.push_back({d.locant1, d.locant2});
                        }
                        std::sort(sortedSuperscriptLocs.begin(), sortedSuperscriptLocs.end());

                        NumberingCand cand;
                        cand.locantOf = currentLocantOf;
                        cand.secondaryBridgeLocantsSorted = sortedSuperscriptLocs;
                        cand.secondaryBridgeLocantsCited = citedSuperscriptLocs;
                        cand.secondaryBridges = allDescs;

                        std::map<int, std::vector<int>> hetLocsByRank;
                        for (int n : ringUnionNodes) {
                            if (g.nodes[n].atomicNumber != 6) {
                                auto it = cand.locantOf.find(n);
                                if (it != cand.locantOf.end()) {
                                    cand.heteroatomLocants.push_back(it->second);
                                    hetLocsByRank[hwSeniorityRank(g.nodes[n].atomicNumber)].push_back(it->second);
                                }
                            }
                        }
                        std::sort(cand.heteroatomLocants.begin(), cand.heteroatomLocants.end());
                        for (auto &kv : hetLocsByRank) {
                            std::sort(kv.second.begin(), kv.second.end());
                            for (int l : kv.second) cand.heteroatomSeniorityLocants.push_back(l);
                        }

                        for (const auto &rs : ringSubstituents) {
                            auto it = cand.locantOf.find(rs.first);
                            if (it == cand.locantOf.end()) { cand.subLocants.clear(); break; }
                            cand.subLocants.push_back(it->second);
                            cand.namedSubs.push_back({rs.second, it->second});
                        }
                        std::sort(cand.subLocants.begin(), cand.subLocants.end());

                        for (int pNode : principalRingAtoms) {
                            auto it = cand.locantOf.find(pNode);
                            if (it != cand.locantOf.end()) {
                                cand.principalLocants.push_back(it->second);
                            }
                        }
                        std::sort(cand.principalLocants.begin(), cand.principalLocants.end());

                        for (const auto &gb : g.bonds) {
                            if (ringUnionNodes.count(gb.u) && ringUnionNodes.count(gb.v)) {
                                if (gb.order == 2 || gb.order == 3) {
                                    auto itU = cand.locantOf.find(gb.u);
                                    auto itV = cand.locantOf.find(gb.v);
                                    if (itU != cand.locantOf.end() && itV != cand.locantOf.end()) {
                                        int loc1 = std::min(itU->second, itV->second);
                                        int loc2 = std::max(itU->second, itV->second);
                                        if (gb.order == 2) cand.doubleBondLocants.push_back({loc1, loc2});
                                        if (gb.order == 3) cand.tripleBondLocants.push_back({loc1, loc2});
                                    }
                                }
                            }
                        }
                        std::sort(cand.doubleBondLocants.begin(), cand.doubleBondLocants.end());
                        std::sort(cand.tripleBondLocants.begin(), cand.tripleBondLocants.end());

                        cands.push_back(cand);
                        return;
                    }

                    struct ReadyBridge {
                        int idx;
                        int locU;
                        int locV;
                        std::tuple<int, int, int> key;
                    };
                    std::vector<ReadyBridge> ready;
                    for (int idx : remaining) {
                        const auto &sb = dc.secondaryBridges[idx];
                        auto itU = currentLocantOf.find(nodeList[sb.u]);
                        auto itV = currentLocantOf.find(nodeList[sb.v]);
                        if (itU == currentLocantOf.end() || itV == currentLocantOf.end() || itU->second == itV->second) {
                            continue;
                        }
                        int lu = itU->second;
                        int lv = itV->second;
                        ready.push_back({idx, lu, lv, std::make_tuple(std::max(lu, lv), std::min(lu, lv), sb.length)});
                    }
                    if (ready.empty()) return;

                    std::tuple<int, int, int> maxKey = ready[0].key;
                    for (const auto &rb : ready) {
                        if (rb.key > maxKey) maxKey = rb.key;
                    }
                    for (const auto &rb : ready) {
                        if (rb.key != maxKey) continue;
                        const auto &sb = dc.secondaryBridges[rb.idx];
                        std::map<int, int> nextLocantOf = currentLocantOf;
                        int nextMaxLoc = maxLoc;
                        int startAttach = (rb.locU > rb.locV) ? sb.u : sb.v;
                        std::vector<int> internalOriented = orientPath(sb.internalNodes, startAttach, sb.u, sb.v);
                        for (int atom : internalOriented) {
                            nextMaxLoc++;
                            nextLocantOf[nodeList[atom]] = nextMaxLoc;
                        }
                        std::vector<SecondaryBridgeDesc> nextDescs = assignedDescs;
                        SecondaryBridgeDesc desc;
                        desc.length = sb.length;
                        desc.locant1 = std::min(rb.locU, rb.locV);
                        desc.locant2 = std::max(rb.locU, rb.locV);
                        nextDescs.push_back(desc);

                        std::vector<int> nextRemaining;
                        nextRemaining.reserve(remaining.size() - 1);
                        for (int rIdx : remaining) {
                            if (rIdx != rb.idx) nextRemaining.push_back(rIdx);
                        }
                        self(self, nextLocantOf, nextMaxLoc, nextRemaining, nextDescs);
                        if (budgetExceeded) return;
                    }
                };

                assignSecondaryBridges(assignSecondaryBridges, baseLocantOf, aLen + bLen + cLen + 2, nonZeroIdx, {});
                if (budgetExceeded) return res;
            }
        }
    }

    if (cands.empty()) {
        res.error = "No valid candidate numbering generated.";
        return res;
    }

    auto isLess = [](const NumberingCand &a, const NumberingCand &b) {
        if (a.secondaryBridgeLocantsSorted != b.secondaryBridgeLocantsSorted)
            return a.secondaryBridgeLocantsSorted < b.secondaryBridgeLocantsSorted;
        if (a.secondaryBridgeLocantsCited != b.secondaryBridgeLocantsCited)
            return a.secondaryBridgeLocantsCited < b.secondaryBridgeLocantsCited;
        if (a.heteroatomLocants != b.heteroatomLocants) return a.heteroatomLocants < b.heteroatomLocants;
        if (a.heteroatomSeniorityLocants != b.heteroatomSeniorityLocants) return a.heteroatomSeniorityLocants < b.heteroatomSeniorityLocants;
        if (a.principalLocants != b.principalLocants) return a.principalLocants < b.principalLocants;
        auto compareBondLocs = [](const std::vector<std::pair<int, int>> &aBonds,
                                  const std::vector<std::pair<int, int>> &bBonds) {
            if (aBonds != bBonds) {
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
            }
            return false;
        };
        if (a.doubleBondLocants != b.doubleBondLocants)
            return compareBondLocs(a.doubleBondLocants, b.doubleBondLocants);
        if (a.tripleBondLocants != b.tripleBondLocants)
            return compareBondLocs(a.tripleBondLocants, b.tripleBondLocants);
        if (a.subLocants != b.subLocants) return a.subLocants < b.subLocants;

        auto firstAlpha = [](const std::vector<std::pair<QString,int>> &nm) {
            return std::min_element(nm.begin(), nm.end(),
                [](const auto &x, const auto &y){ return alphabetizationKey(x.first).toLower() < alphabetizationKey(y.first).toLower(); });
        };
        if (!a.namedSubs.empty()) {
            QString alphaName = firstAlpha(a.namedSubs)->first;
            auto findLoc = [&](const std::vector<std::pair<QString,int>> &nm) {
                int best = INT_MAX;
                for (const auto &ns : nm) if (ns.first == alphaName) best = std::min(best, ns.second);
                return best;
            };
            int aLoc = findLoc(a.namedSubs), bLoc = findLoc(b.namedSubs);
            if (aLoc != bLoc) return aLoc < bLoc;
        }
        return false;
    };

    auto bestIt = std::min_element(cands.begin(), cands.end(), isLess);
    for (const auto &c : cands) {
        if (!isLess(*bestIt, c) && !isLess(c, *bestIt)) {
            res.bestCands.push_back(c);
        }
    }
    res.allCands = cands;
    res.valid = true;
    res.mainRingAndBridgeLengths = {
        bestDecompIt->cycleLen - 2 - bestDecompIt->bLen,
        bestDecompIt->bLen,
        bestDecompIt->cLen
    };
    res.secondaryBridges = bestIt->secondaryBridges;

    return res;
}




RetainedCageResult evaluateRetainedCageSystem(
    const Graph &g,
    const std::set<int> &cageNodes,
    int ringCount)
{
    RetainedCageResult res;
    if (cageNodes.size() != 10 && cageNodes.size() != 8) return res;

    bool validSkeleton = true;
    res.ringNodesVec.assign(cageNodes.begin(), cageNodes.end());
    std::map<int, int> graphToRingIdx;
    for (size_t i = 0; i < res.ringNodesVec.size(); ++i) {
        graphToRingIdx[res.ringNodesVec[i]] = static_cast<int>(i);
        if (g.nodes[res.ringNodesVec[i]].atomicNumber != 6) validSkeleton = false;
    }
    if (!validSkeleton) return res;

    res.ringAdj.assign(res.ringNodesVec.size(), {});
    for (const auto &gb : g.bonds) {
        if (cageNodes.count(gb.u) && cageNodes.count(gb.v)) {
            if (gb.order != 1) { validSkeleton = false; break; }
            res.ringAdj[graphToRingIdx[gb.u]].push_back(graphToRingIdx[gb.v]);
            res.ringAdj[graphToRingIdx[gb.v]].push_back(graphToRingIdx[gb.u]);
        }
    }
    if (!validSkeleton) return res;

    // Connectivity
    std::set<int> visited;
    std::vector<int> q = {0};
    visited.insert(0);
    size_t head = 0;
    while (head < q.size()) {
        int curr = q[head++];
        for (int nei : res.ringAdj[curr]) {
            if (!visited.count(nei)) {
                visited.insert(nei);
                q.push_back(nei);
            }
        }
    }
    if (visited.size() != res.ringNodesVec.size()) return res;

    std::vector<std::vector<int>> refGraph;
    if (cageNodes.size() == 10 && (ringCount == -1 || ringCount == 3)) {
        int deg3 = 0, deg2 = 0;
        for (const auto &adj : res.ringAdj) {
            if (adj.size() == 3) deg3++;
            else if (adj.size() == 2) deg2++;
            else { validSkeleton = false; break; }
        }
        if (validSkeleton && deg3 == 4 && deg2 == 6) {
            refGraph = {{1,7,8}, {0,2}, {1,3,9}, {2,4}, {3,5,8}, {4,6}, {5,7,9}, {6,0}, {0,4}, {2,6}};
            res.baseName = "adamantane";
        } else {
            return res;
        }
    } else if (cageNodes.size() == 8 && (ringCount == -1 || ringCount == 5)) {
        int deg3 = 0;
        for (const auto &adj : res.ringAdj) {
            if (adj.size() == 3) deg3++;
            else { validSkeleton = false; break; }
        }
        if (validSkeleton && deg3 == 8) {
            refGraph = {
                {1, 5, 7}, {0, 2, 4}, {1, 3, 7}, {2, 4, 6},
                {1, 3, 5}, {0, 4, 6}, {3, 5, 7}, {0, 2, 6}
            };
            res.baseName = "cubane";
        } else {
            return res;
        }
    } else {
        return res;
    }

    std::vector<int> currentMapping(res.ringNodesVec.size(), -1);
    std::vector<bool> mappedRef(refGraph.size(), false);

    auto findIsos = [&](auto &self, int u) -> void {
        if (u == static_cast<int>(res.ringNodesVec.size())) {
            res.allMappings.push_back(currentMapping);
            return;
        }
        for (int i = 0; i < static_cast<int>(refGraph.size()); ++i) {
            if (!mappedRef[i]) {
                if (res.ringAdj[u].size() != refGraph[i].size()) continue;
                bool edgeMatch = true;
                for (int v = 0; v < u; ++v) {
                    bool edgeG = false;
                    for (int nei : res.ringAdj[u]) if (nei == v) edgeG = true;
                    bool edgeRef = false;
                    for (int nei : refGraph[i]) if (nei == currentMapping[v]) edgeRef = true;
                    if (edgeG != edgeRef) { edgeMatch = false; break; }
                }
                if (edgeMatch) {
                    currentMapping[u] = i;
                    mappedRef[i] = true;
                    self(self, u + 1);
                    mappedRef[i] = false;
                }
            }
        }
    };
    findIsos(findIsos, 0);

    if (!res.allMappings.empty()) {
        res.valid = true;
    }
    return res;
}

