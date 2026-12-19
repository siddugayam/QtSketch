#include "IupacCoreInternal.h"
#include "NameAssembly.h"
#include <algorithm>

namespace iupac_core {

std::optional<IupacResult> iupacTryNamePhase29DispiroAndSpirobiBicyclic(const FusedRuntimeEnv &env, int ringCount) {
    const Graph &g = env.g;
    const std::vector<std::set<int>> &allSSSRRings = env.allSSSRRings;
    bool matched = true;
    IupacResult outRes = [&](bool &didMatch) -> IupacResult {
    if (ringCount == 6 && allSSSRRings.size() == 6) {
        std::vector<std::pair<int, int>> bicyclicPairs;
        for (int i = 0; i < 6; ++i) {
            for (int j = i + 1; j < 6; ++j) {
                int sharedCount = 0;
                for (int atom : allSSSRRings[i]) {
                    if (allSSSRRings[j].count(atom)) sharedCount++;
                }
                if (sharedCount >= 2) bicyclicPairs.push_back({i, j});
            }
        }
        
        if (bicyclicPairs.size() == 3) {
            std::vector<std::set<int>> comps(3);
            for (int k = 0; k < 3; ++k) {
                for (int a : allSSSRRings[bicyclicPairs[k].first]) comps[k].insert(a);
                for (int a : allSSSRRings[bicyclicPairs[k].second]) comps[k].insert(a);
            }
            
            std::set<int> usedRings;
            for (auto p : bicyclicPairs) {
                usedRings.insert(p.first);
                usedRings.insert(p.second);
            }
            
            if (usedRings.size() == 6) {
                int midCompIdx = -1;
                std::vector<int> spiroAtoms;
                std::vector<int> endComps;
                
                for (int i = 0; i < 3; ++i) {
                    int j1 = (i + 1) % 3;
                    int j2 = (i + 2) % 3;
                    
                    std::vector<int> shared1;
                    for (int a : comps[i]) {
                        if (comps[j1].count(a)) shared1.push_back(a);
                    }
                    std::vector<int> shared2;
                    for (int a : comps[i]) {
                        if (comps[j2].count(a)) shared2.push_back(a);
                    }
                    std::vector<int> sharedEnds;
                    for (int a : comps[j1]) {
                        if (comps[j2].count(a)) sharedEnds.push_back(a);
                    }
                    
                    if (shared1.size() == 1 && shared2.size() == 1 && sharedEnds.size() == 0) {
                        midCompIdx = i;
                        endComps = {j1, j2};
                        spiroAtoms = {shared1[0], shared2[0]};
                        break;
                    }
                }
                
                if (midCompIdx != -1) {
                    int compM = midCompIdx;
                    int compE1 = endComps[0];
                    int compE2 = endComps[1];
                    
                    bool validPreconditions = true;
                    for (int i = 0; i < static_cast<int>(g.nodes.size()); ++i) {
                        if (g.nodes[i].atomicNumber != 6) {
                            validPreconditions = false; break;
                        }
                        if (!comps[compE1].count(i) && !comps[compM].count(i) && !comps[compE2].count(i)) {
                            validPreconditions = false; break;
                        }
                    }
                    for (const auto &gb : g.bonds) {
                        if (gb.order != 1) {
                            validPreconditions = false; break;
                        }
                    }
                    
                    if (validPreconditions) {
                        BicyclicEvalResult resE1 = evaluateBicyclicSystem(g, comps[compE1], {});
                        BicyclicEvalResult resM = evaluateBicyclicSystem(g, comps[compM], {});
                        BicyclicEvalResult resE2 = evaluateBicyclicSystem(g, comps[compE2], {});
                        
                        if (resE1.valid && resM.valid && resE2.valid && 
                            resE1.lengths == resM.lengths && resM.lengths == resE2.lengths && 
                            resE1.totalCarbons == resM.totalCarbons && resM.totalCarbons == resE2.totalCarbons) {
                            
                            struct DispiroterCandidate {
                                int l1, l2, l3, l4;
                                bool operator<(const DispiroterCandidate& o) const {
                                    std::vector<int> mySet = {l1, l2, l3, l4};
                                    std::vector<int> oSet = {o.l1, o.l2, o.l3, o.l4};
                                    std::sort(mySet.begin(), mySet.end());
                                    std::sort(oSet.begin(), oSet.end());
                                    if (mySet != oSet) return mySet < oSet;
                                    std::vector<int> myCit = {l1, l2, l3, l4};
                                    std::vector<int> oCit = {o.l1, o.l2, o.l3, o.l4};
                                    return myCit < oCit;
                                }
                            };
                            
                            std::vector<DispiroterCandidate> cands;
                            for (const auto& cE1 : resE1.allCands) {
                                for (const auto& cM : resM.allCands) {
                                    for (const auto& cE2 : resE2.allCands) {
                                        int f_l1 = cE1.locantOf.at(spiroAtoms[0]);
                                        int f_l2 = cM.locantOf.at(spiroAtoms[0]);
                                        int f_l3 = cM.locantOf.at(spiroAtoms[1]);
                                        int f_l4 = cE2.locantOf.at(spiroAtoms[1]);
                                        cands.push_back({f_l1, f_l2, f_l3, f_l4});
                                        
                                        int r_l1 = cE2.locantOf.at(spiroAtoms[1]);
                                        int r_l2 = cM.locantOf.at(spiroAtoms[1]);
                                        int r_l3 = cM.locantOf.at(spiroAtoms[0]);
                                        int r_l4 = cE1.locantOf.at(spiroAtoms[0]);
                                        cands.push_back({r_l1, r_l2, r_l3, r_l4});
                                    }
                                }
                            }
                            
                            if (!cands.empty()) {
                                auto bestIt = std::min_element(cands.begin(), cands.end());
                                QString bracket = QString("bicyclo[%1.%2.%3]alkane").arg(resE1.lengths[0]).arg(resE1.lengths[1]).arg(resE1.lengths[2]);
                                QString root = chainRoot(resE1.totalCarbons);
                                bracket.replace("alkane", root + "ane");
                                
                                QString fullName = QString("%1,%2':%3',%4''-dispiroter[%5]")
                                    .arg(bestIt->l1).arg(bestIt->l2).arg(bestIt->l3).arg(bestIt->l4).arg(bracket);
                                return {true, fullName, ""};
                            }
                        }
                    }
                }
            }
        }
    }

    if (ringCount == 4 && allSSSRRings.size() == 4) {
        std::vector<std::pair<int, int>> bicyclicPairs;
        for (int i=0; i<4; ++i) {
            for (int j=i+1; j<4; ++j) {
                int sharedCount = 0;
                for (int atom : allSSSRRings[i]) {
                    if (allSSSRRings[j].count(atom)) sharedCount++;
                }
                if (sharedCount >= 2) bicyclicPairs.push_back({i, j});
            }
        }
        
        if (bicyclicPairs.size() == 2) {
            int r1 = bicyclicPairs[0].first;
            int r2 = bicyclicPairs[0].second;
            int r3 = bicyclicPairs[1].first;
            int r4 = bicyclicPairs[1].second;
            if (r1 != r3 && r1 != r4 && r2 != r3 && r2 != r4) {
                std::set<int> comp1Nodes;
                for (int a : allSSSRRings[r1]) comp1Nodes.insert(a);
                for (int a : allSSSRRings[r2]) comp1Nodes.insert(a);
                
                std::set<int> comp2Nodes;
                for (int a : allSSSRRings[r3]) comp2Nodes.insert(a);
                for (int a : allSSSRRings[r4]) comp2Nodes.insert(a);
                
                std::vector<int> sharedSpiro;
                for (int a : comp1Nodes) {
                    if (comp2Nodes.count(a)) sharedSpiro.push_back(a);
                }
                
                if (sharedSpiro.size() == 1) {
                    
                    bool validPreconditions = true;
                    for (int i=0; i<g.nodes.size(); ++i) {
                        if (g.nodes[i].atomicNumber != 6 && hwSeniorityRank(g.nodes[i].atomicNumber) == 99) {
                            validPreconditions = false; break;
                        }
                        if (!comp1Nodes.count(i) && !comp2Nodes.count(i)) {
                            validPreconditions = false; break;
                        }
                    }
                    
                    for (const auto &gb : g.bonds) {
                        if (gb.order != 1) {
                            validPreconditions = false; break;
                        }
                    }
                    
                    if (validPreconditions) {
                        BicyclicEvalResult res1 = evaluateBicyclicSystem(g, comp1Nodes, {});
                        BicyclicEvalResult res2 = evaluateBicyclicSystem(g, comp2Nodes, {});
                        
                        if (res1.valid && res2.valid && res1.lengths == res2.lengths && res1.totalCarbons == res2.totalCarbons) {
                            
                            struct SpiroLocant {
                                int num;
                                bool primed;
                                bool operator<(const SpiroLocant& o) const {
                                    if (num != o.num) return num < o.num;
                                    return primed < o.primed;
                                }
                                bool operator==(const SpiroLocant& o) const {
                                    return num == o.num && primed == o.primed;
                                }
                                QString toString() const {
                                    return QString::number(num) + (primed ? "'" : "");
                                }
                            };
                            
                            struct SpirobiCandidate {
                                const NumberingCand* cA;
                                const NumberingCand* cB;
                                bool comp1IsA;
                                int spiroA, spiroB;
                                std::vector<SpiroLocant> hetLocs;
                                std::vector<SpiroLocant> hetSenLocs;
                                std::map<int, std::vector<SpiroLocant>> locsByZ;

                                bool operator<(const SpirobiCandidate& o) const {
                                    if (spiroA != o.spiroA) return spiroA < o.spiroA;
                                    if (spiroB != o.spiroB) return spiroB < o.spiroB;
                                    if (hetLocs != o.hetLocs) return hetLocs < o.hetLocs;
                                    if (hetSenLocs != o.hetSenLocs) return hetSenLocs < o.hetSenLocs;
                                    return false;
                                }
                            };
                            
                            std::vector<SpirobiCandidate> spirobiCands;
                            for (const auto& c1 : res1.allCands) {
                                for (const auto& c2 : res2.allCands) {
                                    for (int swap = 0; swap < 2; ++swap) {
                                        SpirobiCandidate sc;
                                        sc.comp1IsA = (swap == 0);
                                        sc.cA = sc.comp1IsA ? &c1 : &c2;
                                        sc.cB = sc.comp1IsA ? &c2 : &c1;
                                        const auto& compA_nodes = sc.comp1IsA ? comp1Nodes : comp2Nodes;
                                        const auto& compB_nodes = sc.comp1IsA ? comp2Nodes : comp1Nodes;
                                        sc.spiroA = sc.cA->locantOf.at(sharedSpiro[0]);
                                        sc.spiroB = sc.cB->locantOf.at(sharedSpiro[0]);
                                        if (sc.spiroA > sc.spiroB) continue;
                                        
                                        auto getLoc = [&](int n) -> SpiroLocant {
                                            if (n == sharedSpiro[0]) return {sc.spiroA, false};
                                            if (compA_nodes.count(n)) return {sc.cA->locantOf.at(n), false};
                                            return {sc.cB->locantOf.at(n), true};
                                        };
                                        
                                        for (int n : comp1Nodes) {
                                            if (g.nodes[n].atomicNumber != 6) {
                                                SpiroLocant sl = getLoc(n);
                                                sc.hetLocs.push_back(sl);
                                                sc.locsByZ[g.nodes[n].atomicNumber].push_back(sl);
                                            }
                                        }
                                        for (int n : comp2Nodes) {
                                            if (n != sharedSpiro[0] && g.nodes[n].atomicNumber != 6) {
                                                SpiroLocant sl = getLoc(n);
                                                sc.hetLocs.push_back(sl);
                                                sc.locsByZ[g.nodes[n].atomicNumber].push_back(sl);
                                            }
                                        }
                                        std::sort(sc.hetLocs.begin(), sc.hetLocs.end());
                                        std::map<int, std::vector<SpiroLocant>> locsByRank;
                                        for (auto& kv : sc.locsByZ) {
                                            locsByRank[hwSeniorityRank(kv.first)] = kv.second;
                                            std::sort(kv.second.begin(), kv.second.end());
                                        }
                                        for (auto& kv : locsByRank) {
                                            std::sort(kv.second.begin(), kv.second.end());
                                            for (const auto &sl : kv.second) sc.hetSenLocs.push_back(sl);
                                        }
                                        spirobiCands.push_back(sc);
                                    }
                                }
                            }
                            
                            if (!spirobiCands.empty()) {
                                auto bestIt = std::min_element(spirobiCands.begin(), spirobiCands.end());
                                
                                QString bracket = QString("bicyclo[%1.%2.%3]alkane").arg(res1.lengths[0]).arg(res1.lengths[1]).arg(res1.lengths[2]);
                                QString root = chainRoot(res1.totalCarbons);
                                bracket.replace("alkane", root + "ane");
                                
                                QString prefix = "";
                                if (!bestIt->locsByZ.empty()) {
                                    static const int citationOrder[] = {8, 16, 34, 52, 7, 15, 33, 51, 83, 14, 32, 50, 82, 5};
                                    QStringList chunks;
                                    for (int z : citationOrder) {
                                        auto it = bestIt->locsByZ.find(z);
                                        if (it != bestIt->locsByZ.end()) {
                                            QStringList locStrs;
                                            for (const auto& sl : it->second) locStrs.push_back(sl.toString());
                                            
                                            QString aPrefix = hwAPrefix(z);
                                            QString prefixWord;
                                            if (it->second.size() == 1) {
                                                prefixWord = aPrefix;
                                            } else {
                                                QString mp = multiPrefix(static_cast<int>(it->second.size()));
                                                if (mp.endsWith('a') && isVowel(aPrefix[0])) mp.chop(1);
                                                prefixWord = mp + aPrefix;
                                            }
                                            
                                            chunks.push_back(locStrs.join(",") + "-" + prefixWord);
                                        }
                                    }
                                    prefix = chunks.join("-") + "-";
                                }
                                
                                QString fullName = QString("%1%2,%3'-spirobi[%4]").arg(prefix).arg(bestIt->spiroA).arg(bestIt->spiroB).arg(bracket);
                                return {true, fullName, ""};
                            }
                        }
                    }
                }
            }
        }
    }
        didMatch = false;
        return {};
    }(matched);
    if (matched) return outRes;
    return std::nullopt;
}

} // namespace iupac_core
