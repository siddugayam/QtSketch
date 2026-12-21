#include "IupacCoreInternal.h"
#include "BondStereoPerception.h"
#include "FusedRingOrientation.h"
#include "FusedRingDirectionDetector.h"
#include "BareFusedHydrocarbonNamer.h"
#include "PeripheralNumbering.h"
#include "NameAssembly.h"
#include "IupacIsotopeNamer.h"
#include "IupacVonBaeyerNamer.h"
#include "IupacSpiroPeripheralNamer.h"
#include "IupacRingClassifier.h"
#include "IupacFusionNamer.h"
#include "IupacSpecialtyFunctionalNamer.h"
#include "RetainedRingMatcher.h"
#include "indigo.h"
#include <QRegularExpression>
#include <QStringList>
#include <algorithm>
#include <cctype>
#include <map>
#include <set>
#include <tuple>
#include <vector>

namespace iupac_core {

QString iupacNameRingAsSubstituent(const RingAsSubQuery &q) {
    RingSubWorkState st;
    if (!iupacClassifyRingAsSub(q, st)) return "";
    if (!iupacScoreRingAsSubCandidates(q, st)) return "";
    const Graph &g = q.g;
    const std::set<int> &ringNodes = q.ringNodes;
    int attachmentNode = q.attachmentNode;
    int parentLinkNode = q.parentLinkNode;
    const std::map<int, QChar> &stereoByGraphId = q.stereoByGraphId;
    std::set<int> *handledBranchStereoIds = q.handledBranchStereoIds;
    int mol = q.mol;
    const std::map<std::pair<int, int>, QChar> &branchBondStereo = q.branchBondStereo;
    std::set<std::pair<int, int>> *handledBranchBonds = q.handledBranchBonds;
    int ringSize = st.ringSize;
    const std::vector<int> &ringHeteroNodes = st.ringHeteroNodes;
    RingType rType = st.rType;
    const QString &parentNameRoot = st.parentNameRoot;
    const std::vector<int> &subHydroNodes = st.subHydroNodes;
    bool ringFullySaturatedSub = st.ringFullySaturatedSub;
    const std::vector<RingSubCandidateScore> &validScores = st.validScores;
    if (validScores.empty()) return "";

    auto buildRingStereoKey = [&](const RingSubCandidateScore &cs) {
        std::vector<std::pair<int, int>> out;
        std::map<int, int> locMap;
        for (int i = 0; i < static_cast<int>(cs.ringChain.size()); ++i) {
            locMap[cs.ringChain[i]] = i + 1;
            auto it = stereoByGraphId.find(cs.ringChain[i]);
            if (it != stereoByGraphId.end()) {
                out.push_back({i + 1, stereoDescriptorRank(it->second)});
            }
        }
        if (rType == RingType::LARGE_HETEROCYCLE && !branchBondStereo.empty()) {
            for (const auto &gb : g.bonds) {
                if (gb.order != 2 || !ringNodes.count(gb.u) || !ringNodes.count(gb.v)) continue;
                const auto bit = branchBondStereo.find({std::min(gb.u, gb.v), std::max(gb.u, gb.v)});
                if (bit == branchBondStereo.end()) continue;
                const auto it1 = locMap.find(gb.u);
                const auto it2 = locMap.find(gb.v);
                if (it1 == locMap.end() || it2 == locMap.end()) continue;
                const int l1 = it1->second, l2 = it2->second;
                const int bLoc = ((l1 == 1 && l2 == ringSize) || (l1 == ringSize && l2 == 1)) ? ringSize : std::min(l1, l2);
                const int bRank = (bit->second == QLatin1Char('Z')) ? 4 : (bit->second == QLatin1Char('E')) ? 5 : 6;
                out.push_back({bLoc, bRank});
            }
            std::sort(out.begin(), out.end());
        }
        return out;
    };

    const bool isMalformedValenceDeficientDiazole =
        (rType == RingType::GENERAL_HETEROCYCLE && ringSize == 5 && ringHeteroNodes.size() == 2 &&
         g.nodes[ringHeteroNodes[0]].atomicNumber == 7 && g.nodes[ringHeteroNodes[1]].atomicNumber == 7 &&
         g.nodes[ringHeteroNodes[0]].totalH == 0 && g.nodes[ringHeteroNodes[1]].totalH == 0 &&
         g.nodes[ringHeteroNodes[0]].neighbors.size() == 2 && g.nodes[ringHeteroNodes[1]].neighbors.size() == 2);

    auto bestIt = std::min_element(validScores.begin(), validScores.end(),
        [&](const RingSubCandidateScore &a, const RingSubCandidateScore &b) {
            if (rType == RingType::LARGE_HETEROCYCLE) {
                if (a.heteroatomLocants != b.heteroatomLocants) return a.heteroatomLocants < b.heteroatomLocants;
                if (a.heteroatomSeniorityAtLocants != b.heteroatomSeniorityAtLocants) return a.heteroatomSeniorityAtLocants < b.heteroatomSeniorityAtLocants;
                if (a.attachLocant != b.attachLocant) return a.attachLocant < b.attachLocant;
                std::vector<int> aMultiple = a.doubleBondLocants;
                aMultiple.insert(aMultiple.end(), a.tripleBondLocants.begin(), a.tripleBondLocants.end());
                std::sort(aMultiple.begin(), aMultiple.end());
                std::vector<int> bMultiple = b.doubleBondLocants;
                bMultiple.insert(bMultiple.end(), b.tripleBondLocants.begin(), b.tripleBondLocants.end());
                std::sort(bMultiple.begin(), bMultiple.end());
                if (aMultiple != bMultiple) return aMultiple < bMultiple;
                if (a.doubleBondLocants != b.doubleBondLocants) return a.doubleBondLocants < b.doubleBondLocants;
                if (a.tripleBondLocants != b.tripleBondLocants) return a.tripleBondLocants < b.tripleBondLocants;
                if (a.sortedSubLocants != b.sortedSubLocants) return a.sortedSubLocants < b.sortedSubLocants;
                if (!a.namedSubstituents.empty() || !b.namedSubstituents.empty()) {
                    auto aKey = buildAlphabeticalLocantKey(a.namedSubstituents);
                    auto bKey = buildAlphabeticalLocantKey(b.namedSubstituents);
                    if (aKey != bKey) return aKey < bKey;
                }
                if (!stereoByGraphId.empty() || !branchBondStereo.empty()) {
                    auto aSt = buildRingStereoKey(a);
                    auto bSt = buildRingStereoKey(b);
                    if (aSt != bSt) return aSt < bSt;
                }
                return false;
            }
            if (rType == RingType::GENERAL_HETEROCYCLE && !isMalformedValenceDeficientDiazole) {
                if (a.heteroatomLocants != b.heteroatomLocants) return a.heteroatomLocants < b.heteroatomLocants;
                if (a.heteroatomSeniorityAtLocants != b.heteroatomSeniorityAtLocants) return a.heteroatomSeniorityAtLocants < b.heteroatomSeniorityAtLocants;
            }
            if (a.attachLocant != b.attachLocant) return a.attachLocant < b.attachLocant;
            if (isMalformedValenceDeficientDiazole) {
                if (a.heteroatomLocants != b.heteroatomLocants) return a.heteroatomLocants < b.heteroatomLocants;
                if (a.heteroatomSeniorityAtLocants != b.heteroatomSeniorityAtLocants) return a.heteroatomSeniorityAtLocants < b.heteroatomSeniorityAtLocants;
            }
            if (a.indicatedH != b.indicatedH) return a.indicatedH < b.indicatedH;
            if (a.hydroLocants != b.hydroLocants) return a.hydroLocants < b.hydroLocants;
            if (rType == RingType::CYCLOALKENE && a.doubleBondLocants != b.doubleBondLocants) {
                return a.doubleBondLocants < b.doubleBondLocants;
            }
            if (a.sortedSubLocants != b.sortedSubLocants) return a.sortedSubLocants < b.sortedSubLocants;
            if (!a.namedSubstituents.empty() || !b.namedSubstituents.empty()) {
                auto aKey = buildAlphabeticalLocantKey(a.namedSubstituents);
                auto bKey = buildAlphabeticalLocantKey(b.namedSubstituents);
                if (aKey != bKey) return aKey < bKey;
            }
            if (!stereoByGraphId.empty()) {
                auto aSt = buildRingStereoKey(a);
                auto bSt = buildRingStereoKey(b);
                if (aSt != bSt) return aSt < bSt;
            }
            return false;
        });

    const RingSubCandidateScore &best = *bestIt;

    for (int ii = 0; ii < static_cast<int>(best.ringChain.size()); ++ii) {
        const int rNode = best.ringChain[ii];
        iupacRecordCapturedAtomLocant(mol, g.nodes[rNode].indigoIdx, ii + 1);
    }

    int nOxideSubLoc = -1;
    if (iupacGetActiveNOxideIndigoIdx() >= 0 &&
        rType != RingType::BENZENE && rType != RingType::CYCLOALKANE && rType != RingType::CYCLOALKENE &&
        rType != RingType::CYCLOPENTADIENE && rType != RingType::CYCLOHEPTATRIENE) {
        for (int ii = 0; ii < static_cast<int>(best.ringChain.size()); ++ii) {
            int rNode = best.ringChain[ii];
            if (g.nodes[rNode].atomicNumber == 7 && g.nodes[rNode].indigoIdx == iupacGetActiveNOxideIndigoIdx()) {
                nOxideSubLoc = ii + 1;
                break;
            }
        }
    }

    std::map<QString, std::vector<int>> prefixLocantsMap;
    for (const auto &ns : best.namedSubstituents) {
        prefixLocantsMap[ns.first].push_back(ns.second);
    }
    if (nOxideSubLoc > 0) {
        prefixLocantsMap[QStringLiteral("oxido")].push_back(nOxideSubLoc);
    }

    struct PrefixGroup {
        QString baseName;
        QString formattedStr;
    };
    std::vector<PrefixGroup> pGroups;
    for (auto it = prefixLocantsMap.begin(); it != prefixLocantsMap.end(); ++it) {
        QString pName = it->first;
        std::vector<int> locs = it->second;
        std::sort(locs.begin(), locs.end());

        QStringList locStrs;
        for (int l : locs) locStrs.append(QString::number(l));

        QString pStr = locStrs.join(",");
        // Wrap pName in enclosing marks if it contains internal enclosure but
        // is not already wrapped (IUPAC P-16.3.3 nesting: () -> [] -> {})
        // Skip wrapping for standard bis-/di-/tri- forms like "bis(2-chloroethyl)amino"
        // which are already unambiguous and don't need an extra enclosure level.
        QString wrappedPName = pName;
        bool skipWrap = pName.startsWith("bis(") || pName.startsWith("di") ||
                       pName.startsWith("tri") || pName.startsWith("tetra") ||
                       pName.startsWith("penta") || pName.startsWith("hexa") ||
                       pName.startsWith("hepta") || pName.startsWith("octa") ||
                       pName.startsWith("nona") || pName.startsWith("deca");
        if (!skipWrap && !((pName.startsWith("(") && pName.endsWith(")")) ||
              (pName.startsWith("[") && pName.endsWith("]")) ||
              (pName.startsWith("{") && pName.endsWith("}")))) {
            if (pName.contains('(') || pName.contains('[') || pName.contains('{')) {
                if (pName.contains('{')) {
                    wrappedPName = "{" + pName + "}";
                } else if (pName.contains('[')) {
                    wrappedPName = "[" + pName + "]";
                } else if (pName.contains('(')) {
                    wrappedPName = "[" + pName + "]";
                }
            }
        }
        if (locs.size() > 1) {
            pStr += "-" + multiPrefix(static_cast<int>(locs.size())) + wrappedPName;
        } else {
            pStr += "-" + wrappedPName;
        }

        PrefixGroup pg;
        pg.baseName = alphabetizationKey(pName);
        pg.formattedStr = pStr;
        pGroups.push_back(pg);
    }

    std::sort(pGroups.begin(), pGroups.end(), [](const PrefixGroup &a, const PrefixGroup &b) {
        return a.baseName.toLower() < b.baseName.toLower();
    });

    QString prefixPart;
    if (!pGroups.empty()) {
        QStringList pStrs;
        for (const auto &pg : pGroups) pStrs.append(pg.formattedStr);
        prefixPart = pStrs.join("-");
    }

    // IUPAC Blue Book Coverage.md item 6: a stereocenter on the ring's OWN atom
    // (as opposed to on a branch attached to a ring parent, P-93.5/93.6, already
    // handled elsewhere via formatBranchStereoPrefix) -- that function's chain-walk
    // numbering has no relation to a ring's real numbering, so it can't be reused
    // here; this ring already computed its own correct winning locant scheme
    // (best.ringChain), so it builds its own stereo prefix directly from that.
    if (!stereoByGraphId.empty() || (rType == RingType::LARGE_HETEROCYCLE && !branchBondStereo.empty())) {
        std::vector<std::pair<int, QChar>> locantStereo;
        std::map<int, int> bestLocMap;
        for (size_t i = 0; i < best.ringChain.size(); ++i) {
            int nodeIdx = best.ringChain[i];
            bestLocMap[nodeIdx] = static_cast<int>(i + 1);
            auto it = stereoByGraphId.find(nodeIdx);
            if (it != stereoByGraphId.end()) {
                locantStereo.push_back({static_cast<int>(i + 1), it->second});
                if (handledBranchStereoIds) handledBranchStereoIds->insert(nodeIdx);
            }
        }
        if (rType == RingType::LARGE_HETEROCYCLE && !branchBondStereo.empty()) {
            for (const auto &gb : g.bonds) {
                if (gb.order != 2 || !ringNodes.count(gb.u) || !ringNodes.count(gb.v)) continue;
                auto bKey = std::make_pair(std::min(gb.u, gb.v), std::max(gb.u, gb.v));
                auto bit = branchBondStereo.find(bKey);
                if (bit == branchBondStereo.end()) continue;
                auto it1 = bestLocMap.find(gb.u);
                auto it2 = bestLocMap.find(gb.v);
                if (it1 == bestLocMap.end() || it2 == bestLocMap.end()) continue;
                int l1 = it1->second;
                int l2 = it2->second;
                int bLoc = std::min(l1, l2);
                if ((l1 == 1 && l2 == ringSize) || (l1 == ringSize && l2 == 1)) bLoc = ringSize;
                locantStereo.push_back({bLoc, bit->second});
                if (handledBranchBonds) handledBranchBonds->insert(bKey);
            }
        }
        if (!locantStereo.empty()) {
            std::sort(locantStereo.begin(), locantStereo.end(),
                      [](const std::pair<int, QChar> &a, const std::pair<int, QChar> &b) {
                          if (a.first != b.first) return a.first < b.first;
                          return a.second < b.second;
                      });
            QStringList parts;
            for (const auto &p : locantStereo) parts.append(QString("%1%2").arg(p.first).arg(p.second));
            prefixPart = QString("(%1)-").arg(parts.join(",")) + prefixPart;
        }
    }

    QString res;
    if (rType == RingType::BENZENE) {
        res = prefixPart.isEmpty() ? "phenyl" : (prefixPart + "phenyl");
    } else if (rType == RingType::CYCLOALKANE) {
        QString stem = "cyclo" + chainRoot(ringSize) + "yl";
        res = prefixPart.isEmpty() ? stem : (prefixPart + stem);
    } else if (rType == RingType::CYCLOPENTADIENE) {
        QString stem = "cyclopentadienyl";
        res = prefixPart.isEmpty() ? stem : (prefixPart + stem);
    } else if (rType == RingType::CYCLOHEPTATRIENE) {
        QString stem = "cycloheptatrienyl";
        res = prefixPart.isEmpty() ? stem : (prefixPart + stem);
    } else {
        QString stem;
        if (rType == RingType::PYRIDINE) stem = "pyridin";
        else if (rType == RingType::PIPERIDINE) stem = "piperidin";
        else if (rType == RingType::PYRROLIDINE) stem = "pyrrolidin";
        else if (rType == RingType::PIPERAZINE) stem = "piperazin";
        else if (rType == RingType::MORPHOLINE) stem = "morpholin";
        else if (rType == RingType::THIOMORPHOLINE) stem = "thiomorpholin";
        else if (rType == RingType::IMIDAZOLIDINE) stem = "imidazolidin";
        else if (rType == RingType::OXAZOLIDINE) stem = "oxazolidin";
        else if (rType == RingType::THIAZOLIDINE) stem = "thiazolidin";
        else if (rType == RingType::PYRAZOLIDINE) stem = "pyrazolidin";
        else if (rType == RingType::ISOXAZOLIDINE) stem = "isoxazolidin";
        else if (rType == RingType::ISOTHIAZOLIDINE) stem = "isothiazolidin";
        else if (rType == RingType::DIOXOLANE || rType == RingType::DITHIOLANE ||
                 rType == RingType::DIOXANE || rType == RingType::DITHIANE) {
            // parentNameRoot already carries the observed locant prefix
            // baked in by classifyMonocyclicHeteroRing (e.g. "1,3-dioxolane")
            // since there's no single fixed relationship to hardcode here --
            // just drop the trailing "e" the same way every other stem here
            // already does, so "-2-yl" attaches correctly.
            stem = parentNameRoot;
            stem.chop(1);
        }
        else if (rType == RingType::FURAN) stem = "furan";
        else if (rType == RingType::THIOPHENE) stem = "thiophen";
        else if (rType == RingType::SELENOPHENE) stem = "selenophen";
        else if (rType == RingType::TELLUROPHENE) stem = "tellurophen";
        else if (rType == RingType::PHOSPHININE) stem = "phosphinin";
        else if (rType == RingType::PYRROLE) stem = "pyrrol";
        else if (rType == RingType::IMIDAZOLE) stem = "imidazol";
        else if (rType == RingType::PYRAZOLE) stem = "pyrazol";
        else if (rType == RingType::PYRIMIDINE) stem = "pyrimidin";
        else if (rType == RingType::PYRIDAZINE) stem = "pyridazin";
        else if (rType == RingType::PYRAZINE) stem = "pyrazin";
        else if (rType == RingType::OXAZOLE) stem = "oxazol";
        else if (rType == RingType::ISOXAZOLE) stem = "isoxazol";
        else if (rType == RingType::THIAZOLE) stem = "thiazol";
        else if (rType == RingType::ISOTHIAZOLE) stem = "isothiazol";
        else if (rType == RingType::SELENAZOLE) stem = "selenazol";
        else if (rType == RingType::ISOSELENAZOLE) stem = "isoselenazol";
        else if (rType == RingType::TETRAHYDROFURAN) stem = "tetrahydrofuran";
        else if (rType == RingType::TETRAHYDROTHIOPHENE) stem = "tetrahydrothiophen";
        else if (rType == RingType::AZEPINE) stem = "azepin";
        else if (rType == RingType::OXEPINE) stem = "oxepin";
        else if (rType == RingType::THIEPINE) stem = "thiepin";
        else if (rType == RingType::SELENEPINE) stem = "selenepin";
        else if (rType == RingType::TELLUREPINE) stem = "tellurepin";
        else if (rType == RingType::GENERAL_HETEROCYCLE || rType == RingType::LARGE_HETEROCYCLE) {
            // Every Hantzsch-Widman stem this file produces ends in "e"
            // (irene/irine, ete, ole, ine/inine, epine/epane, ocine/ocane,
            // onine/onane, ecine/ecane) -- drop it the same way every other
            // stem in this chain already does, so "-yl" attaches correctly.
            stem = best.hwNameRoot;
            if (stem.endsWith('e')) stem.chop(1);
        }
        else if (rType == RingType::CYCLOALKENE && !best.doubleBondLocants.empty()) {
            if (best.doubleBondLocants.size() == 1) {
                stem = parentNameRoot + QString("-%1-en").arg(best.doubleBondLocants[0]);
            } else {
                QStringList lStrs;
                for (int l : best.doubleBondLocants) lStrs.append(QString::number(l));
                stem = parentNameRoot + QString("a-%1-%2en").arg(lStrs.join(","), multiPrefix(static_cast<int>(best.doubleBondLocants.size())));
            }
        }
        else stem = parentNameRoot;

        if (!subHydroNodes.empty()) {
            std::map<int, int> bestLocantMap;
            for (size_t i = 0; i < best.ringChain.size(); ++i) {
                bestLocantMap[best.ringChain[i]] = static_cast<int>(i + 1);
            }
            QString hydroErr;
            if ((rType == RingType::PYRAN || rType == RingType::THIOPYRAN) &&
                (subHydroNodes.size() == 1 || subHydroNodes.size() == 3)) {
                QString dhpStem = formatDihydroPyranIndicatedStem(subHydroNodes, bestLocantMap, stem, hydroErr);
                if (dhpStem.isEmpty()) return "";
                stem = dhpStem;
            } else {
                QString hydroPrefix = formatMonocyclicHydroPrefix(subHydroNodes, bestLocantMap, ringSize, stem, hydroErr);
                if (hydroPrefix.isEmpty()) return "";
                stem = hydroPrefix + stem;
            }
        }

        if (!prefixPart.isEmpty() && !prefixPart.endsWith('-') && !stem.isEmpty() && stem[0].isDigit()) {
            prefixPart += "-";
        }

        QString suffix = QString("-%1-yl").arg(best.attachLocant);
        if (nOxideSubLoc > 0) {
            suffix = QString("-%1-ium-%2-yl").arg(nOxideSubLoc).arg(best.attachLocant);
            iupacMarkNOxideEmittedInSubRing();
        } else if (rType == RingType::GENERAL_HETEROCYCLE && !ringFullySaturatedSub &&
                   parentLinkNode >= 0 && !best.hwNameRoot.contains("H-")) {
            int linkOrder = 1;
            for (size_t k = 0; k < g.nodes[attachmentNode].neighbors.size(); ++k) {
                if (g.nodes[attachmentNode].neighbors[k] == parentLinkNode) {
                    linkOrder = g.nodes[attachmentNode].bondOrders[k];
                    break;
                }
            }
            if (linkOrder == 2) {
                std::vector<int> addHLocs;
                for (int ii = 0; ii < static_cast<int>(best.ringChain.size()); ++ii) {
                    int rNode = best.ringChain[ii];
                    if (g.nodes[rNode].atomicNumber == 7 &&
                        (g.nodes[rNode].totalH >= 1 || g.nodes[rNode].neighbors.size() >= 3)) {
                        addHLocs.push_back(ii + 1);
                    }
                }
                if (addHLocs.size() == 1) {
                    suffix = QString("-%1(%2H)-yl").arg(best.attachLocant).arg(addHLocs[0]);
                }
            }
        }
        res = prefixPart + stem + suffix;
    }

    if (rType != RingType::BENZENE && rType != RingType::CYCLOALKANE) {
        // Determine appropriate enclosure for ring name when used as substituent
        if (res.startsWith("{") && res.endsWith("}")) {
            return "(" + res + ")";
        } else if (res.startsWith("[") && res.endsWith("]")) {
            return "{" + res + "}";
        } else if (res.startsWith("(") && res.endsWith(")")) {
            return "[" + res + "]";
        } else {
            // Not already wrapped: check if it contains enclosure and wrap at next level
            if (res.contains('{') || res.contains('[') || res.contains('(')) {
                if (res.contains('{')) {
                    return "(" + res + ")";
                } else if (res.contains('[')) {
                    return "{" + res + "}";
                } else {
                    return "[" + res + "]";
                }
            }
            return "(" + res + ")";
        }
    }
    if (!prefixPart.isEmpty()) {
        // Same logic for CYCLOALKANE/BENZENE with prefix
        if (res.startsWith("{") && res.endsWith("}")) {
            return "(" + res + ")";
        } else if (res.startsWith("[") && res.endsWith("]")) {
            return "{" + res + "}";
        } else if (res.startsWith("(") && res.endsWith(")")) {
            return "[" + res + "]";
        } else {
            if (res.contains('{') || res.contains('[') || res.contains('(')) {
                if (res.contains('{')) {
                    return "(" + res + ")";
                } else if (res.contains('[')) {
                    return "{" + res + "}";
                } else {
                    return "[" + res + "]";
                }
            }
            return "(" + res + ")";
        }
    }
    return res;
}

} // namespace iupac_core
