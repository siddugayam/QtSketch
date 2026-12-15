#include "IupacIsotopeNamer.h"
#include "IupacChargedNamer.h"
#include "IupacNamer.h"
#include "NameAssembly.h"
#include "indigo.h"
#include <QRegularExpression>
#include <QStringList>
#include <algorithm>
#include <map>
#include <set>
#include <tuple>
#include <utility>
#include <vector>

QString isotopeElementSymbol(int atomicNumber) {
    switch (atomicNumber) {
        case 1: return "H";
        case 6: return "C";
        case 7: return "N";
        case 8: return "O";
        case 9: return "F";
        case 14: return "Si";
        case 15: return "P";
        case 16: return "S";
        case 17: return "Cl";
        case 34: return "Se";
        case 35: return "Br";
        case 53: return "I";
        default: return QString("E%1").arg(atomicNumber);
    }
}

QString isoMultiPrefix(size_t k) {
    switch (k) {
        case 2: return QStringLiteral("bis");
        case 3: return QStringLiteral("tris");
        case 4: return QStringLiteral("tetrakis");
        case 5: return QStringLiteral("pentakis");
        case 6: return QStringLiteral("hexakis");
        default: return QString();
    }
}

QString insertUniqueHeteroatomIsotopeDescriptor(const QString &baseName,
                                                       int atomicNumber,
                                                       const QString &isoDesc) {
    QString tok;
    switch (atomicNumber) {
        case  9: tok = QStringLiteral("fluoro"); break;
        case 17: tok = QStringLiteral("chloro"); break;
        case 35: tok = QStringLiteral("bromo"); break;
        case 53: tok = QStringLiteral("iodo"); break;
        case 34: tok = QStringLiteral("selanyl"); break;
        case 16: tok = QStringLiteral("sulfanyl"); break;
        default: return QString();
    }
    if (baseName.count(tok) != 1) return QString();
    const int pos = baseName.indexOf(tok);
    if (pos < 0) return QString();
    QString out = baseName;
    out.insert(pos, isoDesc);
    return hasBalancedDelimiters(out) ? out : QString();
}


QString tryFormatDeuteratedSubstituentName(
    int mol,
    const std::vector<std::tuple<int, int, int>> &dAtoms,
    const QString &baseName) {
    if (dAtoms.empty()) return QString();
    int maxAtomIdx = -1;
    {
        int cIt = indigoIterateAtoms(mol);
        if (cIt >= 0) {
            int ah = 0;
            while ((ah = indigoNext(cIt)) != 0) {
                maxAtomIdx = std::max(maxAtomIdx, indigoIndex(ah));
                indigoFree(ah);
            }
            indigoFree(cIt);
        }
    }
    if (maxAtomIdx < 0) return QString();
    const int tableSize = maxAtomIdx + 1;

    std::vector<std::vector<int>> heavyAdj(tableSize);
    std::vector<int> zOf(tableSize, 0);
    {
        int it = indigoIterateAtoms(mol);
        if (it >= 0) {
            int ah = 0;
            while ((ah = indigoNext(it)) != 0) {
                const int idx = indigoIndex(ah);
                if (idx >= 0 && idx < tableSize) zOf[idx] = indigoAtomicNumber(ah);
                int nIt = indigoIterateNeighbors(ah);
                if (nIt >= 0) {
                    int nb = 0;
                    while ((nb = indigoNext(nIt)) != 0) {
                        const int nIdx = indigoIndex(nb);
                        if (idx >= 0 && idx < tableSize && nIdx >= 0 && nIdx < tableSize &&
                            indigoAtomicNumber(nb) != 1) {
                            heavyAdj[idx].push_back(nIdx);
                        }
                        indigoFree(nb);
                    }
                    indigoFree(nIt);
                }
                indigoFree(ah);
            }
            indigoFree(it);
        }
    }

    std::map<int, std::vector<int>> dListByParent;
    std::vector<int> allDIndices;
    allDIndices.reserve(dAtoms.size());
    for (const auto &entry : dAtoms) {
        const int dIdx = std::get<0>(entry);
        const int dIso = std::get<1>(entry);
        const int dZ = std::get<2>(entry);
        if (dIdx < 0 || dIdx >= tableSize || dIso != 2 || dZ != 1) return QString();
        allDIndices.push_back(dIdx);
        int dh = indigoGetAtom(mol, dIdx);
        if (dh < 0) return QString();
        int parentIdx = -1, heavyCnt = 0;
        int nIt = indigoIterateNeighbors(dh);
        if (nIt >= 0) {
            int nb = 0;
            while ((nb = indigoNext(nIt)) != 0) {
                if (indigoAtomicNumber(nb) != 1) {
                    parentIdx = indigoIndex(nb);
                    heavyCnt++;
                }
                indigoFree(nb);
            }
            indigoFree(nIt);
        }
        indigoFree(dh);
        if (heavyCnt != 1 || parentIdx < 0 || parentIdx >= tableSize || zOf[parentIdx] != 6) {
            return QString();
        }
        dListByParent[parentIdx].push_back(dIdx);
    }

    auto resetDeuteriumsInClone = [&](int cl) {
        for (int dIdx : allDIndices) {
            int dh = indigoGetAtom(cl, dIdx);
            if (dh >= 0) { indigoSetIsotope(dh, 0); indigoFree(dh); }
        }
    };

    // Class D1: Single perdeuterated N-methyl (-N-CD3)
    if (dListByParent.size() == 1) {
        const int cIdx = dListByParent.begin()->first;
        const auto &dList = dListByParent.begin()->second;
        if (dList.size() == 3 && heavyAdj[cIdx].size() == 1 && zOf[heavyAdj[cIdx][0]] == 7) {
            int probe = indigoClone(mol);
            if (probe >= 0) {
                resetDeuteriumsInClone(probe);
                int cH = indigoGetAtom(probe, cIdx);
                int cNew = (cH >= 0) ? indigoAddAtom(probe, "C") : -1;
                if (cH >= 0 && cNew >= 0) {
                    indigoAddBond(cH, cNew, 1);
                    indigoFree(cNew);
                    indigoFree(cH);
                    indigoFoldHydrogens(probe);
                    indigoAromatize(probe);
                    IupacResult probeRes = IupacNamer::generateName(probe);
                    indigoFree(probe);
                    if (probeRes.success &&
                        baseName.count(QLatin1String("N-methyl")) == 1 &&
                        probeRes.name.count(QLatin1String("N-methyl")) == 0) {
                        QString work = baseName;
                        work.replace(QLatin1String("N-methyl"), QLatin1String("N-([2H3]methyl)"));
                        if (hasBalancedDelimiters(work)) return work;
                    }
                } else {
                    if (cH >= 0) indigoFree(cH);
                    indigoFree(probe);
                }
            }
        }
    }

    // Class D2: Perdeuterated methoxy (1..3 -O-CD3 groups)
    if (dListByParent.size() >= 1 && dListByParent.size() <= 3) {
        bool allOMethoxy = true;
        for (const auto &kv : dListByParent) {
            const int cIdx = kv.first;
            if (kv.second.size() != 3 || heavyAdj[cIdx].size() != 1) {
                allOMethoxy = false;
                break;
            }
            const int oIdx = heavyAdj[cIdx][0];
            if (zOf[oIdx] != 8 || heavyAdj[oIdx].size() != 2) {
                allOMethoxy = false;
                break;
            }
        }
        if (allOMethoxy) {
            int probe = indigoClone(mol);
            if (probe >= 0) {
                resetDeuteriumsInClone(probe);
                bool capOk = true;
                for (const auto &kv : dListByParent) {
                    int cH = indigoGetAtom(probe, kv.first);
                    int cNew = (cH >= 0) ? indigoAddAtom(probe, "C") : -1;
                    if (cH >= 0 && cNew >= 0) {
                        indigoAddBond(cH, cNew, 1);
                        indigoFree(cNew);
                        indigoFree(cH);
                    } else {
                        if (cH >= 0) indigoFree(cH);
                        capOk = false;
                        break;
                    }
                }
                if (capOk) {
                    indigoFoldHydrogens(probe);
                    indigoAromatize(probe);
                    IupacResult probeRes = IupacNamer::generateName(probe);
                    indigoFree(probe);
                    if (probeRes.success) {
                        const size_t k = dListByParent.size();
                        QString rePat, rep;
                        if (k == 1) {
                            rePat = QStringLiteral("(?<![a-z])methoxy");
                            rep = QStringLiteral("([2H3]methoxy)");
                        } else if (k == 2) {
                            rePat = QStringLiteral("(?<![a-z])dimethoxy");
                            rep = QStringLiteral("bis([2H3]methoxy)");
                        } else {
                            rePat = QStringLiteral("(?<![a-z])trimethoxy");
                            rep = QStringLiteral("tris([2H3]methoxy)");
                        }
                        QRegularExpression reM(rePat);
                        auto countRe = [&](const QString &s) {
                            int c = 0;
                            auto it = reM.globalMatch(s);
                            while (it.hasNext()) { it.next(); c++; }
                            return c;
                        };
                        if (countRe(baseName) == 1 && countRe(probeRes.name) == 0) {
                            QString work = baseName;
                            work.replace(reM, rep);
                            if (hasBalancedDelimiters(work)) return work;
                        }
                    }
                } else {
                    indigoFree(probe);
                }
            }
        }
    }

    // Class D3: Single perdeuterated tert-butyl (-C(CD3)3)
    if (dListByParent.size() == 3) {
        int sharedQuatC = -1;
        bool allTert = true;
        for (const auto &kv : dListByParent) {
            const int cIdx = kv.first;
            if (kv.second.size() != 3 || heavyAdj[cIdx].size() != 1) {
                allTert = false;
                break;
            }
            const int qIdx = heavyAdj[cIdx][0];
            if (zOf[qIdx] != 6 || heavyAdj[qIdx].size() != 4) {
                allTert = false;
                break;
            }
            if (sharedQuatC < 0) sharedQuatC = qIdx;
            else if (sharedQuatC != qIdx) { allTert = false; break; }
        }
        int attachAtomIdx = -1;
        if (allTert && sharedQuatC >= 0) {
            for (int nb : heavyAdj[sharedQuatC]) {
                if (!dListByParent.count(nb)) {
                    attachAtomIdx = nb;
                    break;
                }
            }
        }
        if (allTert && sharedQuatC >= 0 && attachAtomIdx >= 0) {
            std::map<int, QString> baseAtomLocants;
            int attachCompactedIdx = -1;
            IupacResult baseCheck;
            {
                int baseClone = indigoClone(mol);
                if (baseClone >= 0) {
                    resetDeuteriumsInClone(baseClone);
                    indigoFoldHydrogens(baseClone);
                    int bIt = indigoIterateAtoms(baseClone);
                    if (bIt >= 0) {
                        int bPos = 0, ba = 0;
                        while ((ba = indigoNext(bIt)) != 0) {
                            if (indigoIndex(ba) == attachAtomIdx) attachCompactedIdx = bPos;
                            indigoFree(ba);
                            ++bPos;
                        }
                        indigoFree(bIt);
                    }
                    compactIndigoMol(baseClone);
                    baseCheck = IupacNamer::generateNameWithAtomLocants(baseClone, baseAtomLocants);
                    indigoFree(baseClone);
                }
            }
            int probe = indigoClone(mol);
            if (probe >= 0) {
                resetDeuteriumsInClone(probe);
                int qH = indigoGetAtom(probe, sharedQuatC);
                if (qH >= 0) {
                    indigoResetAtom(qH, "F");
                    indigoSetCharge(qH, 0);
                    indigoFree(qH);
                    std::vector<int> rm = allDIndices;
                    for (const auto &kv : dListByParent) rm.push_back(kv.first);
                    indigoRemoveAtoms(probe, static_cast<int>(rm.size()), rm.data());
                    compactIndigoMol(probe);
                    indigoFoldHydrogens(probe);
                    indigoAromatize(probe);
                    IupacResult probeRes = IupacNamer::generateName(probe);
                    indigoFree(probe);
                    if (probeRes.success) {
                        auto baseFl = extractFluoroTokensWithDepth(baseName);
                        auto probeFl = extractFluoroTokensWithDepth(probeRes.name);
                        std::map<std::pair<QString, int>, int> baseCounts;
                        for (const auto &occ : baseFl) baseCounts[{occ.locant, occ.depth}]++;
                        std::vector<std::pair<QString, int>> added;
                        for (const auto &occ : probeFl) {
                            auto key = std::make_pair(occ.locant, occ.depth);
                            if (baseCounts[key] > 0) baseCounts[key]--;
                            else added.push_back(key);
                        }
                        if (added.size() == 1) {
                            const int fDepth = added[0].second;
                            auto computeDepthAt = [](const QString &nm) {
                                std::vector<int> dep(nm.length() + 1, 0);
                                int d = 0;
                                for (int i = 0; i < nm.length(); ++i) {
                                    dep[i] = d;
                                    if (nm[i] == '(' || nm[i] == '[' || nm[i] == '{') d++;
                                    else if (nm[i] == ')' || nm[i] == ']' || nm[i] == '}') d = std::max(0, d - 1);
                                }
                                return dep;
                            };
                            const std::vector<int> depthAt = computeDepthAt(baseName);
                            const std::vector<int> probeDepthAt = computeDepthAt(probeRes.name);
                            static const QRegularExpression reTert(QStringLiteral(
                                "(?<![a-z0-9])(\\d+(?:,\\d+)*)-((?:di|tri|tetra|bis|tris|tetrakis)?)\\(1,1-dimethylethyl\\)"));
                            auto countTertLocsAtDepth = [&](const QString &nm, const std::vector<int> &dep) {
                                int cnt = 0;
                                auto mIt = reTert.globalMatch(nm);
                                while (mIt.hasNext()) {
                                    auto m = mIt.next();
                                    const int sp = m.capturedStart(1);
                                    const int dp = (sp >= 0 && sp < static_cast<int>(dep.size())) ? dep[sp] : 0;
                                    if (dp == fDepth) cnt += m.captured(1).split(',').size();
                                }
                                return cnt;
                            };
                            const int baseTertCount = countTertLocsAtDepth(baseName, depthAt);
                            const int probeTertCount = countTertLocsAtDepth(probeRes.name, probeDepthAt);
                            if (probeTertCount != baseTertCount - 1) return QString();

                            struct THit { int start; int end; QStringList locs; int groupStart; int groupEnd; };
                            std::vector<THit> allDepthHits;
                            {
                                auto itAll = reTert.globalMatch(baseName);
                                while (itAll.hasNext()) {
                                    auto m = itAll.next();
                                    const int sp = m.capturedStart(1);
                                    const int dp = (sp >= 0 && sp < static_cast<int>(depthAt.size())) ? depthAt[sp] : 0;
                                    if (dp != fDepth) continue;
                                    const QStringList locs = m.captured(1).split(',');
                                    const int gs = m.capturedEnd(2);
                                    allDepthHits.push_back({static_cast<int>(m.capturedStart()), static_cast<int>(m.capturedEnd()),
                                                            locs, gs, static_cast<int>(m.capturedEnd())});
                                }
                            }
                            QString targetLoc;
                            if (baseCheck.success && baseCheck.name == baseName &&
                                attachCompactedIdx >= 0 && baseAtomLocants.count(attachCompactedIdx)) {
                                targetLoc = baseAtomLocants[attachCompactedIdx];
                            } else if (allDepthHits.size() == 1 && allDepthHits[0].locs.size() == 1) {
                                targetLoc = allDepthHits[0].locs[0];
                            } else {
                                return QString();
                            }

                            std::vector<THit> hits;
                            for (const THit &cand : allDepthHits) {
                                if (cand.locs.contains(targetLoc)) hits.push_back(cand);
                            }
                            if (hits.size() == 1) {
                                const THit &h = hits[0];
                                const QString dTert = QStringLiteral("(1,1-bis([2H3]methyl)[2,2,2-2H3]ethyl)");
                                QString work = baseName;
                                if (h.locs.size() == 1) {
                                    work.replace(h.groupStart, h.groupEnd - h.groupStart, dTert);
                                } else {
                                    QStringList remLocs;
                                    bool removedOne = false;
                                    for (const QString &l : h.locs) {
                                        if (!removedOne && l == targetLoc) { removedOne = true; continue; }
                                        remLocs.append(l);
                                    }
                                    if (!removedOne || remLocs.isEmpty()) return QString();
                                    const QString unlabeled = joinLocantsAndSubstituent(remLocs, QStringLiteral("(1,1-dimethylethyl)"));
                                    const QString labeled = targetLoc + "-" + dTert;
                                    if (unlabeled.isEmpty()) return QString();
                                    work.replace(h.start, h.end - h.start, unlabeled + "-" + labeled);
                                }
                                if (hasBalancedDelimiters(work)) return work;
                            }
                        }
                    }
                } else {
                    indigoFree(probe);
                }
            }
        }
    }

    // Class D4: Single ring-perdeuterated saturated cycloalkyl (k = 3..7)
    const size_t mRingCH2 = dListByParent.size();
    if (mRingCH2 >= 2 && mRingCH2 <= 6) {
        bool allCH2 = true;
        std::set<int> dCSet;
        for (const auto &kv : dListByParent) {
            if (kv.second.size() != 2 || zOf[kv.first] != 6 || heavyAdj[kv.first].size() != 2) {
                allCH2 = false;
                break;
            }
            dCSet.insert(kv.first);
        }
        if (allCH2) {
            int sharedAttC = -1;
            int endpoints = 0;
            for (int cIdx : dCSet) {
                int inSetCnt = 0;
                int outsideC = -1;
                for (int nb : heavyAdj[cIdx]) {
                    if (dCSet.count(nb)) inSetCnt++;
                    else outsideC = nb;
                }
                if (inSetCnt == 2 && outsideC < 0) continue;
                if (inSetCnt == 1 && outsideC >= 0 && zOf[outsideC] == 6 && heavyAdj[outsideC].size() == 3) {
                    if (sharedAttC < 0) sharedAttC = outsideC;
                    else if (sharedAttC != outsideC) { allCH2 = false; break; }
                    endpoints++;
                } else {
                    allCH2 = false;
                    break;
                }
            }
            if (endpoints != 2 || sharedAttC < 0) allCH2 = false;
        }
        if (allCH2) {
            const int kSize = static_cast<int>(mRingCH2) + 1;
            QString cycWord;
            switch (kSize) {
                case 3: cycWord = QStringLiteral("cyclopropyl"); break;
                case 4: cycWord = QStringLiteral("cyclobutyl"); break;
                case 5: cycWord = QStringLiteral("cyclopentyl"); break;
                case 6: cycWord = QStringLiteral("cyclohexyl"); break;
                case 7: cycWord = QStringLiteral("cycloheptyl"); break;
                default: break;
            }
            if (!cycWord.isEmpty() && baseName.count(cycWord) == 1) {
                int probe = indigoClone(mol);
                if (probe >= 0) {
                    resetDeuteriumsInClone(probe);
                    std::vector<int> rm = allDIndices;
                    for (int cIdx : dCSet) rm.push_back(cIdx);
                    indigoRemoveAtoms(probe, static_cast<int>(rm.size()), rm.data());
                    compactIndigoMol(probe);
                    indigoFoldHydrogens(probe);
                    indigoAromatize(probe);
                    IupacResult probeRes = IupacNamer::generateName(probe);
                    indigoFree(probe);
                    if (probeRes.success && probeRes.name.count(cycWord) == 0) {
                        QStringList dLocs;
                        for (int pos = 2; pos <= kSize; ++pos) {
                            dLocs << QString::number(pos) << QString::number(pos);
                        }
                        const QString rep = QString("([%1-2H%2]%3)")
                            .arg(dLocs.join(','), QString::number(2 * mRingCH2), cycWord);
                        QString work = baseName;
                        work.replace(cycWord, rep);
                        if (hasBalancedDelimiters(work)) return work;
                    }
                }
            }
        }
    }

    // Class D5: Symmetrical terminal hexadeuterated propane derivatives ([1,1,1,3,3,3-2H6]propan-2-*)
    if (dListByParent.size() == 2 && dAtoms.size() == 6 &&
        std::count(zOf.begin(), zOf.end(), 6) == 3) {
        auto it = dListByParent.begin();
        const int c1 = it->first;
        const size_t n1 = it->second.size();
        ++it;
        const int c2 = it->first;
        const size_t n2 = it->second.size();
        if (n1 == 3 && n2 == 3 && zOf[c1] == 6 && zOf[c2] == 6 &&
            heavyAdj[c1].size() == 1 && heavyAdj[c2].size() == 1 &&
            heavyAdj[c1][0] == heavyAdj[c2][0] && zOf[heavyAdj[c1][0]] == 6) {
            static const QRegularExpression reProp2(QStringLiteral("^(?:propan-2-(?:amine|ol|one|thiol)|propane)$"));
            if (reProp2.match(baseName).hasMatch()) {
                return QStringLiteral("[1,1,1,3,3,3-2H6]") + baseName;
            }
        }
    }

    return QString();
}

