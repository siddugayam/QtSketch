#include "IupacVonBaeyerNamer.h"
#include "NameAssembly.h"
#include "indigo.h"
#include <QStringList>
#include <algorithm>
#include <bit>
#include <climits>
#include <functional>
#include <map>
#include <set>
#include <tuple>
#include <utility>
#include <vector>
#include "IupacVonBaeyerInternal.h"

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



namespace von_baeyer_internal {
bool compareVonBaeyerUnsaturation(
    const NumberingCand &a,
    const NumberingCand &b,
    bool &outDecided)
{
    auto compareBondLocs = [](const std::vector<std::pair<int, int>> &aBonds,
                              const std::vector<std::pair<int, int>> &bBonds,
                              bool &decided) -> bool {
        if (aBonds == bBonds) {
            decided = false;
            return false;
        }
        auto countCompound = [](const std::vector<std::pair<int, int>> &bonds) {
            int cnt = 0;
            for (const auto &p : bonds) if (p.second - p.first != 1) cnt++;
            return cnt;
        };
        const int aComp = countCompound(aBonds), bComp = countCompound(bBonds);
        if (aComp != bComp) {
            decided = true;
            return aComp < bComp;
        }

        std::vector<int> aPrim, bPrim;
        aPrim.reserve(aBonds.size());
        bPrim.reserve(bBonds.size());
        for (const auto &p : aBonds) aPrim.push_back(p.first);
        for (const auto &p : bBonds) bPrim.push_back(p.first);
        if (aPrim != bPrim) {
            decided = true;
            return aPrim < bPrim;
        }

        auto buildFullSet = [](const std::vector<std::pair<int, int>> &bonds) {
            std::vector<int> s;
            for (const auto &p : bonds) {
                s.push_back(p.first);
                if (p.second - p.first != 1) s.push_back(p.second);
            }
            std::sort(s.begin(), s.end());
            return s;
        };
        const std::vector<int> aFull = buildFullSet(aBonds), bFull = buildFullSet(bBonds);
        if (aFull != bFull) {
            decided = true;
            return aFull < bFull;
        }

        decided = true;
        return aBonds < bBonds;
    };

    std::vector<std::pair<int, int>> aAll = a.doubleBondLocants;
    aAll.insert(aAll.end(), a.tripleBondLocants.begin(), a.tripleBondLocants.end());
    std::sort(aAll.begin(), aAll.end());

    std::vector<std::pair<int, int>> bAll = b.doubleBondLocants;
    bAll.insert(bAll.end(), b.tripleBondLocants.begin(), b.tripleBondLocants.end());
    std::sort(bAll.begin(), bAll.end());

    bool decided = false;
    bool res = compareBondLocs(aAll, bAll, decided);
    if (decided) {
        outDecided = true;
        return res;
    }
    res = compareBondLocs(a.doubleBondLocants, b.doubleBondLocants, decided);
    if (decided) {
        outDecided = true;
        return res;
    }
    res = compareBondLocs(a.tripleBondLocants, b.tripleBondLocants, decided);
    if (decided) {
        outDecided = true;
        return res;
    }
    outDecided = false;
    return false;
}

} // namespace von_baeyer_internal

using von_baeyer_internal::compareVonBaeyerUnsaturation;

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

    



    std::vector<int> bhANeighbors;

    for (int nei : g.nodes[bhA].neighbors) {

        if (ringUnionNodes.count(nei)) {

            bhANeighbors.push_back(nei);

        }

    }



    if (bhANeighbors.size() == 3) {
        int bhB = bridgeheads[1];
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

                    bool unsatDecided = false;
                    bool unsatLess = compareVonBaeyerUnsaturation(a, b, unsatDecided);
                    if (unsatDecided) return unsatLess;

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

