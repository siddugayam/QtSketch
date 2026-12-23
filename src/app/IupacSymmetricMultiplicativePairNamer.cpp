#include "IupacCoreInternal.h"
#include "BondStereoPerception.h"
#include "indigo.h"
#include "NameAssembly.h"
#include <algorithm>

namespace iupac_core {

IupacResult iupacTryNameSymmetricMultiplicativePair(const FusedRuntimeEnv &env, const std::set<int> &ringA,
                                                    const std::set<int> &ringB) {
    int mol = env.mol;
    const Graph &g = env.g;
    const std::map<int, QChar> &stereoByGraphId = env.stereoByGraphId;
    const std::function<void()> &ensureStereo = env.ensureStereo;
    const std::function<const std::map<std::pair<int, int>, QChar> &()> &computeGraphBondCIP = env.computeGraphBondCIP;
    const std::vector<std::set<int>> &allSSSRRings = env.allSSSRRings;
    const FunctionalGroupClassification &fgcSubScan = *env.fgcSubScan;
    const std::map<int, int> &carbonSulfonicAcid = env.fg.carbonSulfonicAcid;
    const std::map<int, int> &carbonSulfonamide = env.fg.carbonSulfonamide;
    const std::map<int, int> &carbonSulfinicAcid = env.fg.carbonSulfinicAcid;
    const std::map<int, int> &carbonSulfinamide = env.fg.carbonSulfinamide;
    const std::map<int, int> &carbonPhosphonicAcid = env.fg.carbonPhosphonicAcid;
        auto findUniqueBridgeExit = [&](const std::set<int> &fromRing, const std::set<int> &toRing,
                                        int &outRingAtom, int &outBridgeEntry) -> bool {
            std::vector<std::pair<int, int>> exits;
            for (int r : fromRing) {
                for (size_t nb = 0; nb < g.nodes[r].neighbors.size(); ++nb) {
                    int nei = g.nodes[r].neighbors[nb];
                    if (fromRing.count(nei) || toRing.count(nei)) continue;
                    std::set<int> vis{r, nei};
                    std::vector<int> q{nei};
                    bool hitsTo = false;
                    for (size_t qi = 0; qi < q.size() && !hitsTo; ++qi) {
                        for (int nxt : g.nodes[q[qi]].neighbors) {
                            if (toRing.count(nxt)) { hitsTo = true; break; }
                            if (!fromRing.count(nxt) && vis.insert(nxt).second) {
                                q.push_back(nxt);
                            }
                        }
                    }
                    if (hitsTo) {
                        if (g.nodes[r].bondOrders[nb] != 1) return false;
                        exits.push_back({r, nei});
                    }
                }
            }
            if (exits.size() != 1) return false;
            outRingAtom = exits[0].first;
            outBridgeEntry = exits[0].second;
            return true;
        };

        int rAtom0 = -1, bEntry0 = -1, rAtom1 = -1, bEntry1 = -1;
        if (!findUniqueBridgeExit(ringA, ringB, rAtom0, bEntry0) ||
            !findUniqueBridgeExit(ringB, ringA, rAtom1, bEntry1)) {
            return {false, "", ""};
        }
        auto collectCutComponent = [&](int seed, int cutNeighbor) -> std::set<int> {
            std::set<int> comp{seed};
            std::vector<int> st{seed};
            while (!st.empty()) {
                int u = st.back(); st.pop_back();
                for (int v : g.nodes[u].neighbors) {
                    if (u == seed && v == cutNeighbor) continue;
                    if (comp.insert(v).second) st.push_back(v);
                }
            }
            return comp;
        };
        std::set<int> half0 = collectCutComponent(rAtom0, bEntry0);
        std::set<int> half1 = collectCutComponent(rAtom1, bEntry1);
        for (int n : half0) if (half1.count(n)) return {false, "", ""};
        if (half0.size() != half1.size() || half0.count(bEntry0) || half1.count(bEntry1)) return {false, "", ""};

        std::set<int> linkerNodes;
        for (size_t i = 0; i < g.nodes.size(); ++i) {
            int nid = static_cast<int>(i);
            if (!half0.count(nid) && !half1.count(nid)) linkerNodes.insert(nid);
        }
        if (!linkerNodes.count(bEntry0) || !linkerNodes.count(bEntry1)) return {false, "", ""};

        auto rankToInt = [](GroupType gt) -> int {
            return (gt == GroupType::NONE) ? 99 : groupSeniorityRank(gt);
        };
        int halfRank = 99;
        for (int hn : half0) {
            auto it = fgcSubScan.carbonGroup.find(hn);
            if (it != fgcSubScan.carbonGroup.end()) halfRank = std::min(halfRank, rankToInt(it->second));
            if (carbonSulfonicAcid.count(hn)) halfRank = std::min(halfRank, rankToInt(GroupType::SULFONIC_ACID));
            if (carbonSulfinicAcid.count(hn)) halfRank = std::min(halfRank, rankToInt(GroupType::SULFINIC_ACID));
            if (carbonPhosphonicAcid.count(hn)) halfRank = std::min(halfRank, rankToInt(GroupType::PHOSPHONIC_ACID));
            if (carbonSulfonamide.count(hn)) halfRank = std::min(halfRank, rankToInt(GroupType::SULFONAMIDE));
        }
        int linkerRank = 99;
        for (int ln : linkerNodes) {
            auto it = fgcSubScan.carbonGroup.find(ln);
            if (it != fgcSubScan.carbonGroup.end()) linkerRank = std::min(linkerRank, rankToInt(it->second));
            if (carbonSulfonicAcid.count(ln)) linkerRank = std::min(linkerRank, rankToInt(GroupType::SULFONIC_ACID));
            if (carbonSulfinicAcid.count(ln)) linkerRank = std::min(linkerRank, rankToInt(GroupType::SULFINIC_ACID));
            if (carbonPhosphonicAcid.count(ln)) linkerRank = std::min(linkerRank, rankToInt(GroupType::PHOSPHONIC_ACID));
            if (carbonSulfonamide.count(ln)) linkerRank = std::min(linkerRank, rankToInt(GroupType::SULFONAMIDE));
        }
        if (!(halfRank < linkerRank)) return {false, "", ""};

        ensureStereo();
        const std::map<std::pair<int, int>, QChar> bondCIP = computeGraphBondCIP();
        if (stereoByGraphId.count(rAtom0) || stereoByGraphId.count(rAtom1)) {
            return {false, "", ""};
        }
        const bool needHalfStereoCheck =
            molHasStereoOrCisTrans(mol) || !stereoByGraphId.empty() || !bondCIP.empty();

        auto nameHalfSub = [&](const std::set<int> &halfSet, int targetGraphIdx, int &outAttachLoc,
                               AtomLocantStrMap &outOrigHalfLocs, bool primeLocants) -> IupacResult {
            outOrigHalfLocs.clear();
            std::vector<std::pair<int, int>> indAndGraph;
            indAndGraph.reserve(halfSet.size());
            for (int gn : halfSet) {
                indAndGraph.push_back({g.nodes[gn].indigoIdx, gn});
            }
            std::sort(indAndGraph.begin(), indAndGraph.end());
            std::vector<int> verts;
            verts.reserve(indAndGraph.size());
            int pos = -1;
            for (size_t vi = 0; vi < indAndGraph.size(); ++vi) {
                verts.push_back(indAndGraph[vi].first);
                if (indAndGraph[vi].second == targetGraphIdx) pos = static_cast<int>(vi);
            }
            if (pos < 0) return {false, "", ""};
            int sub = indigoGetSubmolecule(mol, static_cast<int>(verts.size()), verts.data());
            if (sub < 0) return {false, "", ""};
            int clone = indigoClone(sub);
            indigoFree(sub);
            if (clone < 0) return {false, "", ""};
            indigoAromatize(clone);
            std::map<int, int> graphToCloneInd;
            std::map<int, int> cloneIndToOrigInd;
            for (size_t vi = 0; vi < indAndGraph.size(); ++vi) {
                int ah = indigoGetAtom(clone, static_cast<int>(vi));
                int cIdx = (ah >= 0) ? indigoIndex(ah) : -1;
                if (ah >= 0) indigoFree(ah);
                if (cIdx < 0) {
                    indigoFree(clone);
                    return {false, "", ""};
                }
                graphToCloneInd[indAndGraph[vi].second] = cIdx;
                if (indAndGraph[vi].first >= 0) {
                    cloneIndToOrigInd[cIdx] = indAndGraph[vi].first;
                }
            }
            if (needHalfStereoCheck) {
                indigoLayout(clone);
                bool cloneRefused = false;
                const std::map<int, QChar> cloneAtomCip = computeAtomCIP(clone, &cloneRefused);
                if (cloneRefused) {
                    indigoFree(clone);
                    return {false, "", ""};
                }
                for (const auto &kv : graphToCloneInd) {
                    const QChar origD = stereoByGraphId.count(kv.first) ? stereoByGraphId.at(kv.first) : QChar();
                    const QChar cloneD = cloneAtomCip.count(kv.second) ? cloneAtomCip.at(kv.second) : QChar();
                    if (origD != cloneD) {
                        indigoFree(clone);
                        return {false, "", ""};
                    }
                }
                const auto rawCloneBonds = computeIndigoBondCIP(clone);
                const std::vector<std::set<int>> cloneSmallRings = collectSmallRingIndigoSets(clone);
                std::map<std::pair<int, int>, QChar> cloneBondCip;
                for (const auto &kv : rawCloneBonds) {
                    bool inSmallRing = false;
                    for (const auto &ring : cloneSmallRings) {
                        if (ring.count(kv.first.first) && ring.count(kv.first.second)) {
                            inSmallRing = true;
                            break;
                        }
                    }
                    if (!inSmallRing) cloneBondCip[kv.first] = kv.second;
                }
                std::map<std::pair<int, int>, QChar> expectedHalfBonds;
                for (const auto &kv : bondCIP) {
                    const auto it1 = graphToCloneInd.find(kv.first.first);
                    const auto it2 = graphToCloneInd.find(kv.first.second);
                    if (it1 != graphToCloneInd.end() && it2 != graphToCloneInd.end()) {
                        expectedHalfBonds[{std::min(it1->second, it2->second), std::max(it1->second, it2->second)}] = kv.second;
                    }
                }
                if (cloneBondCip != expectedHalfBonds) {
                    indigoFree(clone);
                    return {false, "", ""};
                }
            }
            int cloneTargetIdx = graphToCloneInd.at(targetGraphIdx);
            int locOut = -1;
            AtomLocantStrMap cloneLocs;
            IupacResult hRes;
            {
                ScopedAtomLocantCapture cloneCapture(&cloneLocs, clone);
                iupacSetMultAttachCapture(cloneTargetIdx, &locOut);
                hRes = IupacNamer::generateName(clone);
                iupacSetMultAttachCapture(-1, nullptr);
            }
            indigoFree(clone);
            outAttachLoc = locOut;
            if (hRes.success) {
                for (const auto &kv : cloneLocs) {
                    auto itOrig = cloneIndToOrigInd.find(kv.first);
                    if (itOrig != cloneIndToOrigInd.end() && !kv.second.isEmpty()) {
                        outOrigHalfLocs[itOrig->second] = primeLocants ? (kv.second + QLatin1Char('\'')) : kv.second;
                    }
                }
            }
            return hRes;
        };
        int loc0 = -1, loc1 = -1;
        AtomLocantStrMap halfLocs0, halfLocs1;
        IupacResult hRes0 = nameHalfSub(half0, rAtom0, loc0, halfLocs0, false);
        IupacResult hRes1 = (hRes0.success && loc0 > 0) ? nameHalfSub(half1, rAtom1, loc1, halfLocs1, true) : IupacResult{false, "", ""};
        if (!hRes0.success || !hRes1.success || loc0 <= 0 || loc0 != loc1 || hRes0.name != hRes1.name ||
            halfLocs0.empty() || halfLocs1.empty()) {
            return {false, "", ""};
        }
        std::set<int> outsideForbidden = half0;
        outsideForbidden.insert(half1.begin(), half1.end());
        QString linkerName = iupacNameDivalentLinkerImpl(DivalentLinkerQuery{
            g, mol, linkerNodes, bEntry0, bEntry1, outsideForbidden,
            allSSSRRings, carbonSulfonamide, carbonSulfinamide,
            stereoByGraphId, ensureStereo, bondCIP});
        if (linkerName.isEmpty()) return {false, "", ""};
        AtomLocantStrMap combinedMultLocs = std::move(halfLocs0);
        for (const auto &kv : halfLocs1) {
            combinedMultLocs[kv.first] = kv.second;
        }
        iupacCommitCapturedAtomLocants(mol, combinedMultLocs);

        QString pName = hRes0.name;
        bool simplePlain = true;
        for (QChar ch : pName) {
            if (ch.isDigit() || ch.isSpace() || ch == '-' || ch == '(' || ch == ')' || ch == '[' || ch == ']') {
                simplePlain = false; break;
            }
        }
        QString parentPart;
        if (simplePlain) {
            parentPart = "di" + pName;
        } else if (pName.contains('[') && !pName.contains('{')) {
            parentPart = "bis{" + pName + "}";
        } else if (pName.contains('(') || pName.contains('[')) {
            parentPart = "bis[" + pName + "]";
        } else {
            parentPart = "bis(" + pName + ")";
        }
        bool simpleLinker = (linkerName == "methylene" || linkerName == "oxy" ||
                             linkerName == "sulfonyl" || linkerName == "sulfinyl" ||
                             linkerName == "sulfanediyl" || linkerName == "azanediyl" ||
                             linkerName == "disulfanediyl");
        QString linkerPart = linkerName;
        if (!simpleLinker && !isEntirelyBracketEnclosed(linkerName)) {
            bool hasGroupBrace = false;
            for (int i = 0; i < linkerName.size(); ++i) {
                if (linkerName[i] == QLatin1Char('{') && (i == 0 || linkerName[i - 1] != QLatin1Char('^'))) {
                    hasGroupBrace = true;
                    break;
                }
            }
            if (hasGroupBrace) linkerPart = "(" + linkerName + ")";
            else if (linkerName.contains(QLatin1Char('['))) linkerPart = "{" + linkerName + "}";
            else if (linkerName.contains(QLatin1Char('('))) linkerPart = "[" + linkerName + "]";
            else linkerPart = "(" + linkerName + ")";
        }
        QString fullName = QString("%1,%2'-%3%4").arg(loc0).arg(loc0).arg(linkerPart, parentPart);
        return {true, fullName, ""};
}

} // namespace iupac_core
