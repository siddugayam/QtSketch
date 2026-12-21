#include "IupacOniumSaltNamer.h"
#include "IupacChargedNamer.h"
#include "IupacSection4Namer.h"
#include "NameAssembly.h"
#include "indigo.h"
#include <QRegularExpression>
#include <algorithm>
#include <map>
#include <set>
#include <vector>

bool iupacBuildCloneRemovalList(int srcMol, int cloneMol, const std::set<int> &removeHeavySrc,
                                std::map<int, int> &outSrcToClone, std::vector<int> &outCloneRemove) {
    outSrcToClone.clear(); outCloneRemove.clear();
    const int itS = indigoIterateAtoms(srcMol), itC = indigoIterateAtoms(cloneMol);
    if (itS < 0 || itC < 0) { if (itS >= 0) indigoFree(itS); if (itC >= 0) indigoFree(itC); return false; }
    bool mapOk = true;
    while (true) {
        const int aS = indigoNext(itS), aC = indigoNext(itC);
        if (aS <= 0 || aC <= 0) {
            if (aS > 0) indigoFree(aS); if (aC > 0) indigoFree(aC);
            if (aS != 0 || aC != 0) mapOk = false;
            break;
        }
        if (indigoAtomicNumber(aS) != indigoAtomicNumber(aC)) mapOk = false;
        outSrcToClone[indigoIndex(aS)] = indigoIndex(aC);
        indigoFree(aS); indigoFree(aC);
        if (!mapOk) break;
    }
    indigoFree(itS); indigoFree(itC);
    if (!mapOk) return false;

    std::set<int> remSet;
    for (int srcIdx : removeHeavySrc) {
        const auto it = outSrcToClone.find(srcIdx);
        if (it == outSrcToClone.end()) return false;
        remSet.insert(it->second);
    }
    const int aIt = indigoIterateAtoms(cloneMol);
    if (aIt < 0) return false;
    int ah = 0;
    while ((ah = indigoNext(aIt)) > 0) {
        if (indigoAtomicNumber(ah) == 1) {
            bool touchesRem = false, touchesKeep = false;
            const int nIt = indigoIterateNeighbors(ah);
            if (nIt >= 0) {
                int nei = 0;
                while ((nei = indigoNext(nIt)) > 0) {
                    if (remSet.count(indigoIndex(nei))) touchesRem = true;
                    else touchesKeep = true;
                    indigoFree(nei);
                }
                indigoFree(nIt);
            }
            if (touchesRem && !touchesKeep) remSet.insert(indigoIndex(ah));
        }
        indigoFree(ah);
    }
    indigoFree(aIt);
    if (ah < 0) return false;
    outCloneRemove.assign(remSet.begin(), remSet.end());
    return true;
}

namespace {

QString extractAmideOrBranchSubFromIodoName(const QString &origName) {
    static const QRegularExpression reAmideIodo(QStringLiteral(
        "^(.+)-N-\\((\\d+-)iodo([a-z0-9-]+)\\)(.+?)carboxamide$"));
    const auto m = reAmideIodo.match(origName);
    if (!m.hasMatch()) return QString();
    const QString arylBenz = m.captured(1) + QLatin1Char('-') + m.captured(4) + QStringLiteral("amido");
    return m.captured(2) + QLatin1Char('(') + arylBenz + QLatin1Char(')') + m.captured(3);
}

struct ProxyCutContext {
    const Graph &locG;
    int mol = -1;
    const std::vector<std::set<int>> &locRings;
    int nOrig = -1;
    int nG = -1;
    int bestScAttG = -1;
};

QString nameNonArom2RingCut(const ProxyCutContext &ctx,
                            const std::set<int> &tR,
                            const std::set<int> &ringNeighborsOnN,
                            const std::set<int> &qSubGSet) {
    for (const auto &otherR : ctx.locRings) {
        if (otherR == tR) continue;
        for (int rn : tR) if (otherR.count(rn)) return QString();
    }
    int nCnt = 0, oCnt = 0, cCnt = 0;
    for (int rn : tR) {
        const int z = ctx.locG.nodes[rn].atomicNumber;
        if (z == 7) nCnt++; else if (z == 8) oCnt++; else if (z == 6) cCnt++; else return QString();
        for (size_t k = 0; k < ctx.locG.nodes[rn].neighbors.size(); ++k) {
            if (tR.count(ctx.locG.nodes[rn].neighbors[k]) && ctx.locG.nodes[rn].bondOrders[k] != 1) return QString();
        }
    }
    if (nCnt + oCnt + cCnt != static_cast<int>(tR.size()) || ringNeighborsOnN.size() != 2) return QString();
    QString ringStem;
    int nLoc = 1;
    if (tR.size() == 5 && nCnt == 1 && oCnt == 0) ringStem = QStringLiteral("pyrrolidin");
    else if (tR.size() == 6 && nCnt == 1 && oCnt == 0) ringStem = QStringLiteral("piperidin");
    else if (tR.size() == 6 && nCnt == 1 && oCnt == 1) { ringStem = QStringLiteral("morpholin"); nLoc = 4; }
    if (ringStem.isEmpty()) return QString();

    std::vector<int> rStarts(ringNeighborsOnN.begin(), ringNeighborsOnN.end());
    std::tuple<std::vector<int>, std::vector<int>, QString> bestCand;
    bool hasBest = false;
    for (int dir = 0; dir < 2; ++dir) {
        std::vector<int> cyc = {ctx.nG, rStarts[dir]};
        int prev = ctx.nG, cur = rStarts[dir];
        while (cyc.size() < tR.size()) {
            int nxt = -1;
            for (int nb : ctx.locG.nodes[cur].neighbors) {
                if (nb != prev && tR.count(nb)) { nxt = nb; break; }
            }
            if (nxt < 0 || nxt == ctx.nG) break;
            cyc.push_back(nxt); prev = cur; cur = nxt;
        }
        if (cyc.size() != tR.size() || (nLoc == 4 && ctx.locG.nodes[cyc[3]].atomicNumber != 8)) continue;
        const std::vector<int> locs = (nLoc == 4)
            ? std::vector<int>{4, 3, 2, 1, 6, 5}
            : (tR.size() == 5 ? std::vector<int>{1, 2, 3, 4, 5} : std::vector<int>{1, 2, 3, 4, 5, 6});
        std::map<QString, std::vector<int>> subToLocs;
        std::vector<int> allLocs;
        bool ok = true;
        for (size_t idx = 0; idx < cyc.size() && ok; ++idx) {
            const int u = cyc[idx], loc = locs[idx];
            for (size_t k = 0; k < ctx.locG.nodes[u].neighbors.size(); ++k) {
                const int nb = ctx.locG.nodes[u].neighbors[k];
                if (tR.count(nb) || nb == ctx.bestScAttG || ctx.locG.nodes[nb].atomicNumber <= 1) continue;
                if (ctx.locG.nodes[u].atomicNumber == 8 || ctx.locG.nodes[u].bondOrders[k] != 1 || !qSubGSet.count(nb)) {
                    ok = false; break;
                }
                std::set<int> forb = tR; forb.insert(ctx.bestScAttG);
                QString sub;
                if (u == ctx.nG) {
                    sub = iupacNameSimpleBranch(ctx.locG, nb, u, ctx.locRings, forb, ctx.mol);
                    if (sub.isEmpty()) {
                        int rClone = indigoClone(ctx.mol);
                        if (rClone >= 0) {
                            std::set<int> rSide = {ctx.nG, nb}; std::vector<int> qR = {nb};
                            for (size_t ri = 0; ri < qR.size(); ++ri) {
                                for (int v : ctx.locG.nodes[qR[ri]].neighbors) {
                                    if (v != ctx.nG && rSide.insert(v).second) qR.push_back(v);
                                }
                            }
                            std::set<int> rmSrc;
                            for (const auto &nd : ctx.locG.nodes) if (!rSide.count(nd.id)) rmSrc.insert(nd.indigoIdx);
                            std::map<int, int> srcToCl; std::vector<int> rmR;
                            if (iupacBuildCloneRemovalList(ctx.mol, rClone, rmSrc, srcToCl, rmR) && srcToCl.count(ctx.nOrig)) {
                                const int iAt = indigoGetAtom(rClone, srcToCl.at(ctx.nOrig));
                                if (iAt >= 0) {
                                    indigoResetAtom(iAt, "I"); indigoSetCharge(iAt, 0); indigoFree(iAt);
                                    if ((rmR.empty() || indigoRemoveAtoms(rClone, static_cast<int>(rmR.size()), rmR.data()) >= 0) &&
                                        (compactIndigoMol(rClone), indigoCountComponents(rClone) == 1)) {
                                        indigoAromatize(rClone);
                                        const IupacResult rRes = IupacNamer::generateName(rClone);
                                        if (rRes.success) sub = extractAmideOrBranchSubFromIodoName(rRes.name);
                                    }
                                }
                            }
                            indigoFree(rClone);
                        }
                    }
                    if (!sub.isEmpty()) sub = wrapComplexTokenForInsertion(sub);
                } else {
                    const int z = ctx.locG.nodes[nb].atomicNumber;
                    if ((z == 9 || z == 17 || z == 35 || z == 53) && ctx.locG.nodes[nb].neighbors.size() == 1) {
                        sub = iupacHalogenPrefix(z);
                    } else {
                        sub = iupacNameSimpleBranch(ctx.locG, nb, u, ctx.locRings, forb, ctx.mol);
                        if (!sub.isEmpty()) sub = wrapComplexTokenForInsertion(sub);
                    }
                }
                if (sub.isEmpty()) { ok = false; break; }
                subToLocs[sub].push_back(loc); allLocs.push_back(loc);
            }
        }
        if (!ok) continue;
        std::sort(allLocs.begin(), allLocs.end());
        std::vector<std::pair<QString, std::vector<int>>> groups(subToLocs.begin(), subToLocs.end());
        std::sort(groups.begin(), groups.end(), [](const auto &a, const auto &b) {
            return alphabetizationKey(a.first).toLower() < alphabetizationKey(b.first).toLower();
        });
        std::vector<int> alphaLocs; QStringList pfxParts;
        for (auto &gp : groups) {
            std::sort(gp.second.begin(), gp.second.end());
            QStringList ls;
            for (int l : gp.second) { alphaLocs.push_back(l); ls.append(QString::number(l)); }
            pfxParts.append(ls.join(',') + "-" +
                            iupacFormatMultipliedComplexOrSimpleSub(static_cast<int>(gp.second.size()), gp.first));
        }
        const QString pfx = pfxParts.join('-');
        const QString full = QString("%1%2-%3-ium-%3-yl").arg(pfx, ringStem).arg(nLoc);
        const auto cand = std::make_tuple(allLocs, alphaLocs, full);
        if (!hasBest || cand < bestCand) { bestCand = cand; hasBest = true; }
    }
    return hasBest ? std::get<2>(bestCand) : QString();
}

struct CutSubtree {
    int qNG = -1;
    std::vector<int> qSubG;
    std::vector<int> qSubOrigIndices;
    QString qSubName;
};

QString resolveCutSubtreeName(const ProxyCutContext &ctx, const std::vector<int> &bestQSubG) {
    std::set<int> ringNeighborsOnN;
    std::vector<std::set<int>> ringsWithN;
    bool nArom = false;
    for (const auto &r : ctx.locRings) {
        if (!r.count(ctx.nG)) continue;
        ringsWithN.push_back(r);
        for (size_t k = 0; k < ctx.locG.nodes[ctx.nG].neighbors.size(); ++k) {
            const int nb = ctx.locG.nodes[ctx.nG].neighbors[k];
            if (r.count(nb)) {
                ringNeighborsOnN.insert(nb);
                if (ctx.locG.nodes[ctx.nG].bondOrders[k] == 4) nArom = true;
            }
        }
    }
    const int rBonds = static_cast<int>(ringNeighborsOnN.size());
    const std::set<int> qSubGSet(bestQSubG.begin(), bestQSubG.end());
    QString qSubName;

    int isoSub = indigoClone(ctx.mol);
    if (isoSub < 0) return qSubName;
    std::set<int> outsideSrc;
    for (const auto &nd : ctx.locG.nodes) {
        if (!qSubGSet.count(nd.id)) outsideSrc.insert(nd.indigoIdx);
    }
    std::map<int, int> srcToCl;
    std::vector<int> outsideClone;
    if (!iupacBuildCloneRemovalList(ctx.mol, isoSub, outsideSrc, srcToCl, outsideClone) ||
        !srcToCl.count(ctx.nOrig)) {
        indigoFree(isoSub);
        return qSubName;
    }
    if (nArom && rBonds == 2) indigoDearomatize(isoSub);
    const int nCl = indigoGetAtom(isoSub, srcToCl.at(ctx.nOrig));
    if (nCl < 0) { indigoFree(isoSub); return qSubName; }
    indigoResetAtom(nCl, "N"); indigoSetCharge(nCl, 0); indigoFree(nCl);
    if (!outsideClone.empty() &&
        indigoRemoveAtoms(isoSub, static_cast<int>(outsideClone.size()), outsideClone.data()) < 0) {
        indigoFree(isoSub);
        return qSubName;
    }
    compactIndigoMol(isoSub);
    if (indigoCountComponents(isoSub) == 1) {
        indigoAromatize(isoSub);
        const bool stereoSafe = !iupacMolHasEffectiveCipStereo(isoSub);
        if (nArom && rBonds == 2) {
            const IupacResult qRes = IupacNamer::generateName(isoSub);
            if (qRes.success && (stereoSafe || iupacNameHasStereoDescriptor(qRes.name))) {
                static const QRegularExpression reAzaBic(QStringLiteral("^(\\d+)-aza(bicyclo\\[[^\\]]+\\][^\\s\\)\\]]+?)e$"));
                const auto am = reAzaBic.match(qRes.name);
                if (am.hasMatch()) {
                    qSubName = QString("%1-aza%2-%1-ium-%1-yl").arg(am.captured(1), am.captured(2));
                } else if (qRes.name == QStringLiteral("pyridine")) {
                    qSubName = QStringLiteral("pyridin-1-ium-1-yl");
                }
            }
            if (qSubName.isEmpty() && ringsWithN.size() == 1 && ringsWithN[0].size() == 6) {
                qSubName = iupacNameSubstitutedPyridiniumCut(
                    PyridiniumCutQuery{ctx.locG, ctx.mol, ctx.locRings, ctx.nG, ringsWithN[0], qSubGSet});
            }
        } else if (!nArom && rBonds == 3) {
            const IupacResult qRes = IupacNamer::generateName(isoSub);
            if (qRes.success && (stereoSafe || iupacNameHasStereoDescriptor(qRes.name)) && qRes.name.endsWith('e')) {
                QString stem = qRes.name;
                stem.chop(1);
                qSubName = stem + QStringLiteral("-1-ium-1-yl");
            }
        } else if (!nArom && rBonds == 2 && ringsWithN.size() == 1 && stereoSafe) {
            qSubName = nameNonArom2RingCut(ctx, ringsWithN[0], ringNeighborsOnN, qSubGSet);
        }
    }
    indigoFree(isoSub);
    return qSubName;
}

bool findCutForQuatNode(const Graph &locG, int nG, int totalHeavy, const std::set<int> &allChargedG,
                        int &outBestScAttG, std::vector<int> &outBestQSubG) {
    int bestScaffoldSize = -1;
    outBestScAttG = -1; outBestQSubG.clear();
    for (size_t k = 0; k < locG.nodes[nG].neighbors.size(); ++k) {
        if (locG.nodes[nG].bondOrders[k] != 1) continue;
        const int nbr = locG.nodes[nG].neighbors[k];
        std::vector<int> compQ = {nG}; std::set<int> visQ = {nG};
        bool cyclesOrCharge = false;
        for (size_t ci = 0; ci < compQ.size() && !cyclesOrCharge; ++ci) {
            const int u = compQ[ci];
            if (u != nG && allChargedG.count(u)) { cyclesOrCharge = true; break; }
            for (int v : locG.nodes[u].neighbors) {
                if (u == nG && v == nbr) continue;
                if (v == nbr) { cyclesOrCharge = true; break; }
                if (visQ.insert(v).second) compQ.push_back(v);
            }
        }
        if (cyclesOrCharge) continue;
        const int sSize = totalHeavy - static_cast<int>(compQ.size());
        if (sSize >= 2 && sSize > bestScaffoldSize) {
            bestScaffoldSize = sSize; outBestScAttG = nbr; outBestQSubG = std::move(compQ);
        }
    }
    return outBestScAttG != -1 && !outBestQSubG.empty() && static_cast<int>(outBestQSubG.size()) < totalHeavy - 1;
}

} // namespace

bool tryNameQuaternaryOrAziniumSubstituentViaProxy(int mol, IupacResult &outRes) {
    int totalChg = 0, totalHeavy = 0;
    std::vector<int> nPosHandles, nPosIndices, oNegHandles, oNegIndices;
    bool hasRad = false, hasIso = false;
    const int aIt = indigoIterateAtoms(mol);
    if (aIt >= 0) {
        int ah = 0;
        while ((ah = indigoNext(aIt)) != 0) {
            int rad = 0;
            if (indigoGetRadicalElectrons(ah, &rad) == 1 && rad > 0) hasRad = true;
            if (indigoIsotope(ah) > 0) hasIso = true;
            const int z = indigoAtomicNumber(ah);
            if (z != 1) totalHeavy++;
            int chg = 0;
            indigoGetCharge(ah, &chg);
            if (chg != 0 && !isExemptDipolarChargeAtom(ah)) {
                totalChg++;
                if (z == 7 && chg == 1) { nPosHandles.push_back(ah); nPosIndices.push_back(indigoIndex(ah)); continue; }
                if (z == 8 && chg == -1) { oNegHandles.push_back(ah); oNegIndices.push_back(indigoIndex(ah)); continue; }
            }
            indigoFree(ah);
        }
        indigoFree(aIt);
    }
    auto freeAll = [&]() {
        for (int nh : nPosHandles) indigoFree(nh);
        for (int oh : oNegHandles) indigoFree(oh);
    };
    bool allOxyO = true;
    for (int oh : oNegHandles) if (!isOxyAcidAnionOxygen(oh)) { allOxyO = false; break; }
    if (hasRad || hasIso || nPosIndices.empty() || nPosIndices.size() > 2 ||
        oNegIndices.size() > 2 || !allOxyO || totalChg != static_cast<int>(nPosIndices.size() + oNegIndices.size())) {
        freeAll();
        return false;
    }

    Graph locG;
    std::map<int, int> locI2G;
    std::vector<std::set<int>> locRings;
    if (!buildLocalGraphForChargeHandler(mol, locG, locI2G, locRings)) { freeAll(); return false; }

    std::set<int> allChargedG;
    for (int idx : nPosIndices) if (locI2G.count(idx)) allChargedG.insert(locI2G.at(idx));
    for (int idx : oNegIndices) if (locI2G.count(idx)) allChargedG.insert(locI2G.at(idx));

    std::vector<CutSubtree> cuts;
    for (int nOrig : nPosIndices) {
        if (!locI2G.count(nOrig) || locG.nodes[locI2G.at(nOrig)].totalH != 0) { freeAll(); return false; }
        const int nG = locI2G.at(nOrig);
        int bestScAttG = -1;
        std::vector<int> bestQSubG;
        if (!findCutForQuatNode(locG, nG, totalHeavy, allChargedG, bestScAttG, bestQSubG)) { freeAll(); return false; }
        const ProxyCutContext cutCtx{locG, mol, locRings, nOrig, nG, bestScAttG};
        const QString qSubName = resolveCutSubtreeName(cutCtx, bestQSubG);
        if (qSubName.isEmpty()) { freeAll(); return false; }
        std::vector<int> qSubOrig;
        for (int gId : bestQSubG) qSubOrig.push_back(locG.nodes[gId].indigoIdx);
        cuts.push_back({nG, std::move(bestQSubG), std::move(qSubOrig), qSubName});
    }
    for (size_t i = 1; i < cuts.size(); ++i) {
        if (cuts[i].qSubName != cuts[0].qSubName) { freeAll(); return false; }
    }

    struct ProxySpec { const char *token; const char *atomSym; bool isNitro; int z; };
    static const ProxySpec kProxies[] = {
        {"nitro", "N", true, 7}, {"iodo", "I", false, 53}, {"bromo", "Br", false, 35},
        {"chloro", "Cl", false, 17}, {"fluoro", "F", false, 9},
    };
    std::set<int> allCutNodeSet;
    for (const auto &c : cuts) allCutNodeSet.insert(c.qSubG.begin(), c.qSubG.end());
    const QString qSubWrapped = QLatin1Char('(') + cuts[0].qSubName + QLatin1Char(')');
    const int nCuts = static_cast<int>(cuts.size());

    for (const auto &ps : kProxies) {
        bool usedInScaffold = false;
        for (const auto &nd : locG.nodes) {
            if (allCutNodeSet.count(nd.id)) continue;
            if (!ps.isNitro && nd.atomicNumber == ps.z) { usedInScaffold = true; break; }
            if (ps.isNitro && nd.atomicNumber == 7) {
                const int ah = indigoGetAtom(mol, nd.indigoIdx);
                if (ah >= 0) { if (isExemptNitroOrNitrateNitrogen(ah)) usedInScaffold = true; indigoFree(ah); }
                if (usedInScaffold) break;
            }
        }
        if (usedInScaffold) continue;
        int sClone = indigoClone(mol);
        if (sClone < 0) continue;

        std::set<int> remHeavySrc;
        for (const auto &c : cuts) {
            const int nOrig = locG.nodes[c.qNG].indigoIdx;
            for (int orig : c.qSubOrigIndices) if (orig != nOrig) remHeavySrc.insert(orig);
        }
        std::map<int, int> srcToCl;
        std::vector<int> atomsToRemove;
        bool prepOk = iupacBuildCloneRemovalList(mol, sClone, remHeavySrc, srcToCl, atomsToRemove);
        for (const auto &c : cuts) {
            if (!prepOk) break;
            const int nOrig = locG.nodes[c.qNG].indigoIdx;
            const int pAt = srcToCl.count(nOrig) ? indigoGetAtom(sClone, srcToCl.at(nOrig)) : -1;
            if (pAt < 0) { prepOk = false; break; }
            if (ps.isNitro) {
                indigoResetAtom(pAt, "N"); indigoSetCharge(pAt, 1);
                const int o1 = indigoAddAtom(sClone, "O"), o2 = indigoAddAtom(sClone, "O");
                const int b1 = (o1 >= 0 && o2 >= 0) ? indigoAddBond(pAt, o1, 2) : -1;
                const int b2 = (b1 >= 0) ? (indigoSetCharge(o2, -1), indigoAddBond(pAt, o2, 1)) : -1;
                if (b1 >= 0) indigoFree(b1); if (b2 >= 0) indigoFree(b2);
                if (o1 >= 0) indigoFree(o1); if (o2 >= 0) indigoFree(o2);
                if (b2 < 0) { indigoFree(pAt); prepOk = false; break; }
            } else {
                indigoResetAtom(pAt, ps.atomSym); indigoSetCharge(pAt, 0);
            }
            indigoFree(pAt);
        }
        if (!prepOk) { indigoFree(sClone); continue; }
        if (!atomsToRemove.empty() &&
            indigoRemoveAtoms(sClone, static_cast<int>(atomsToRemove.size()), atomsToRemove.data()) < 0) {
            indigoFree(sClone);
            continue;
        }
        if (indigoCountComponents(sClone) != 1) { indigoFree(sClone); continue; }
        const std::vector<int> postONeg = collectPostRemovalONegAndNeutralize(sClone);
        if (postONeg.size() != oNegIndices.size()) { indigoFree(sClone); continue; }
        indigoAromatize(sClone);
        const IupacResult sRes = IupacNamer::generateName(sClone);
        QString workName = sRes.success ? (!postONeg.empty() ? applyOxyAcidAnionList(sClone, sRes.name, postONeg) : sRes.name)
                                        : QString();
        indigoFree(sClone);
        if (workName.isEmpty()) continue;

        const QString pTok = QString::fromLatin1(ps.token);
        if (nCuts == 1) {
            QRegularExpression reP(QStringLiteral("(?<![a-z])%1(?!xy|so)(?=methyl|ethyl|propyl|butyl|pentyl|hexyl|methoxy|ethoxy|propoxy|butoxy|[^a-z]|$)")
                                       .arg(QRegularExpression::escape(pTok)));
            auto it = reP.globalMatch(workName);
            if (it.hasNext()) {
                const auto m = it.next();
                if (!it.hasNext()) {
                    QString out = replaceAndUpgradeEnclosingBrackets(workName, m.capturedStart(), m.capturedLength(), qSubWrapped);
                    if (!out.isEmpty()) {
                        const int netChg = 1 - static_cast<int>(oNegIndices.size());
                        if (netChg < 0) out += QString("(%1-)").arg(-netChg);
                        freeAll();
                        outRes = {true, out, QString()};
                        return true;
                    }
                }
            }
        } else if (nCuts == 2 || nCuts == 3) {
            const QString mult = (nCuts == 2) ? QStringLiteral("di") : QStringLiteral("tri");
            const QString bisMult = (nCuts == 2) ? QStringLiteral("bis") : QStringLiteral("tris");
            QRegularExpression reGrp(QStringLiteral("(?<![a-z])%1\\(([^()]*?)%2([^()]*?)\\)").arg(mult, QRegularExpression::escape(pTok)));
            auto gm = reGrp.globalMatch(workName);
            if (gm.hasNext()) {
                const auto m = gm.next();
                if (!gm.hasNext()) {
                    const QString rep = bisMult + QLatin1Char('[') + m.captured(1) + qSubWrapped + m.captured(2) + QLatin1Char(']');
                    QString out = replaceAndUpgradeEnclosingBrackets(workName, m.capturedStart(), m.capturedLength(), rep);
                    if (!out.isEmpty()) {
                        const int netChg = nCuts - static_cast<int>(oNegIndices.size());
                        if (netChg < 0) out += QString("(%1-)").arg(-netChg);
                        freeAll();
                        outRes = {true, out, QString()};
                        return true;
                    }
                }
            }
        }
    }
    freeAll();
    return false;
}
