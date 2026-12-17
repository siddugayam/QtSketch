#include "IupacOniumSaltNamer.h"
#include "IupacChargedNamer.h"
#include "NameAssembly.h"
#include "indigo.h"
#include <QRegularExpression>
#include <algorithm>
#include <map>
#include <set>
#include <vector>

namespace {

QString extractAmideOrBranchSubFromIodoName(const QString &origName) {
    static const QRegularExpression reAmideIodo(QStringLiteral(
        "^(.+)-N-\\((\\d+-)iodo([a-z0-9-]+)\\)(.+?)carboxamide$"));
    const auto m = reAmideIodo.match(origName);
    if (!m.hasMatch()) return QString();
    const QString arylBenz = m.captured(1) + QLatin1Char('-') + m.captured(4) + QStringLiteral("amido");
    return m.captured(2) + QLatin1Char('(') + arylBenz + QLatin1Char(')') + m.captured(3);
}

QString nameNonArom2RingCut(const Graph &locG,
                            int mol,
                            const std::vector<std::set<int>> &locRings,
                            const std::set<int> &qSubGSet,
                            const std::set<int> &tR,
                            const std::set<int> &ringNeighborsOnN,
                            int nG,
                            int nOrig,
                            int bestScAttG) {
    int nCnt = 0, oCnt = 0;
    for (int rn : tR) {
        if (locG.nodes[rn].atomicNumber == 7) nCnt++;
        else if (locG.nodes[rn].atomicNumber == 8) oCnt++;
    }
    QString ringStem;
    if (tR.size() == 5 && nCnt == 1 && oCnt == 0) ringStem = QStringLiteral("pyrrolidin");
    else if (tR.size() == 6 && nCnt == 1 && oCnt == 0) ringStem = QStringLiteral("piperidin");
    else if (tR.size() == 6 && nCnt == 1 && oCnt == 1) ringStem = QStringLiteral("morpholin");

    int exoR = -1;
    for (int nb : locG.nodes[nG].neighbors) {
        if (nb != bestScAttG && !ringNeighborsOnN.count(nb)) { exoR = nb; break; }
    }
    if (ringStem.isEmpty() || exoR == -1) return QString();

    QString rNm = iupacNameSimpleBranch(locG, exoR, nG, locRings, {nG}, mol);
    if (rNm.isEmpty()) {
        int rClone = indigoClone(mol);
        if (rClone >= 0) {
            std::set<int> rSide = {nG, exoR};
            std::vector<int> qR = {exoR};
            for (size_t ri = 0; ri < qR.size(); ++ri) {
                for (int v : locG.nodes[qR[ri]].neighbors) {
                    if (v != nG && rSide.insert(v).second) qR.push_back(v);
                }
            }
            std::vector<int> rmR;
            for (const auto &nd : locG.nodes) {
                if (!rSide.count(nd.id)) rmR.push_back(nd.indigoIdx);
            }
            const int iAt = indigoGetAtom(rClone, nOrig);
            if (iAt >= 0) { indigoResetAtom(iAt, "I"); indigoSetCharge(iAt, 0); indigoFree(iAt); }
            if (!rmR.empty()) indigoRemoveAtoms(rClone, static_cast<int>(rmR.size()), rmR.data());
            compactIndigoMol(rClone);
            if (indigoCountComponents(rClone) == 1) {
                indigoAromatize(rClone);
                const IupacResult rRes = IupacNamer::generateName(rClone);
                if (rRes.success) rNm = extractAmideOrBranchSubFromIodoName(rRes.name);
            }
            indigoFree(rClone);
        }
    }
    Q_UNUSED(qSubGSet);
    return rNm.isEmpty() ? QString() : QString("1-%1%2-1-ium-1-yl").arg(wrapComplexTokenForInsertion(rNm), ringStem);
}

struct CutSubtree {
    int qNG = -1;
    std::vector<int> qSubG;
    std::vector<int> qSubOrigIndices;
    QString qSubName;
};

QString resolveCutSubtreeName(const Graph &locG,
                              int mol,
                              const std::vector<std::set<int>> &locRings,
                              int nOrig,
                              int nG,
                              int bestScAttG,
                              const std::vector<int> &bestQSubG) {
    std::set<int> ringNeighborsOnN;
    std::vector<std::set<int>> ringsWithN;
    bool nArom = false;
    for (const auto &r : locRings) {
        if (!r.count(nG)) continue;
        ringsWithN.push_back(r);
        for (size_t k = 0; k < locG.nodes[nG].neighbors.size(); ++k) {
            const int nb = locG.nodes[nG].neighbors[k];
            if (r.count(nb)) {
                ringNeighborsOnN.insert(nb);
                if (locG.nodes[nG].bondOrders[k] == 4) nArom = true;
            }
        }
    }
    const int rBonds = static_cast<int>(ringNeighborsOnN.size());
    const std::set<int> qSubGSet(bestQSubG.begin(), bestQSubG.end());
    QString qSubName;

    int isoSub = indigoClone(mol);
    if (isoSub < 0) return qSubName;
    if (nArom && rBonds == 2) indigoDearomatize(isoSub);
    const int nCl = indigoGetAtom(isoSub, nOrig);
    if (nCl >= 0) { indigoResetAtom(nCl, "N"); indigoSetCharge(nCl, 0); indigoFree(nCl); }
    std::vector<int> outsideOrig;
    for (const auto &nd : locG.nodes) {
        if (!qSubGSet.count(nd.id)) outsideOrig.push_back(nd.indigoIdx);
    }
    if (!outsideOrig.empty()) indigoRemoveAtoms(isoSub, static_cast<int>(outsideOrig.size()), outsideOrig.data());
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
                    PyridiniumCutQuery{locG, mol, locRings, nG, ringsWithN[0], qSubGSet});
            }
        } else if (!nArom && rBonds == 3) {
            const IupacResult qRes = IupacNamer::generateName(isoSub);
            if (qRes.success && (stereoSafe || iupacNameHasStereoDescriptor(qRes.name)) && qRes.name.endsWith('e')) {
                QString stem = qRes.name;
                stem.chop(1);
                qSubName = stem + QStringLiteral("-1-ium-1-yl");
            }
        } else if (!nArom && rBonds == 2 && ringsWithN.size() == 1 && stereoSafe) {
            qSubName = nameNonArom2RingCut(locG, mol, locRings, qSubGSet, ringsWithN[0], ringNeighborsOnN, nG, nOrig, bestScAttG);
        }
    }
    indigoFree(isoSub);
    return qSubName;
}

bool findCutForQuatNode(const Graph &locG,
                        int nG,
                        int totalHeavy,
                        const std::set<int> &allChargedG,
                        int &outBestScAttG,
                        std::vector<int> &outBestQSubG) {
    int bestScaffoldSize = -1;
    outBestScAttG = -1;
    outBestQSubG.clear();
    for (size_t k = 0; k < locG.nodes[nG].neighbors.size(); ++k) {
        if (locG.nodes[nG].bondOrders[k] != 1) continue;
        const int nbr = locG.nodes[nG].neighbors[k];
        std::vector<int> compQ = {nG};
        std::set<int> visQ = {nG};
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
            bestScaffoldSize = sSize;
            outBestScAttG = nbr;
            outBestQSubG = std::move(compQ);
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
        const QString qSubName = resolveCutSubtreeName(locG, mol, locRings, nOrig, nG, bestScAttG, bestQSubG);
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

        std::vector<int> atomsToRemove;
        bool prepOk = true;
        for (const auto &c : cuts) {
            const int nOrig = locG.nodes[c.qNG].indigoIdx;
            const int pAt = indigoGetAtom(sClone, nOrig);
            if (pAt < 0) { prepOk = false; break; }
            if (ps.isNitro) {
                indigoResetAtom(pAt, "N");
                indigoSetCharge(pAt, 1);
                const int o1 = indigoAddAtom(sClone, "O"), o2 = indigoAddAtom(sClone, "O");
                int b1 = -1, b2 = -1;
                if (o1 >= 0 && o2 >= 0) {
                    indigoSetCharge(o2, -1);
                    b1 = indigoAddBond(pAt, o1, 2);
                    b2 = indigoAddBond(pAt, o2, 1);
                }
                if (b1 >= 0) indigoFree(b1);
                if (b2 >= 0) indigoFree(b2);
                if (o1 >= 0) indigoFree(o1);
                if (o2 >= 0) indigoFree(o2);
                if (b1 < 0 || b2 < 0) { indigoFree(pAt); prepOk = false; break; }
            } else {
                indigoResetAtom(pAt, ps.atomSym);
                indigoSetCharge(pAt, 0);
            }
            indigoFree(pAt);
            for (int orig : c.qSubOrigIndices) if (orig != nOrig) atomsToRemove.push_back(orig);
        }
        if (!prepOk) { indigoFree(sClone); continue; }
        if (!atomsToRemove.empty()) indigoRemoveAtoms(sClone, static_cast<int>(atomsToRemove.size()), atomsToRemove.data());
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
