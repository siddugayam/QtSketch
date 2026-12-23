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

QString iupacNameRingSystemAsSubstituent(const RingSystemAsSubQuery &q) {
    RingSystemSubWorkState st;
    if (!iupacDiscoverRingSystemSub(q, st)) return "";
    iupacPopulateSpiroAndVonBaeyerSubCands(q, st);
    if (!iupacPopulateFusedAndRetainedSubCands(q, st)) return "";

    int mol = q.mol;
    int rootAtom = q.rootAtom;
    const std::map<int, QChar> &stereoByGraphId = q.stereoByGraphId;
    const std::function<void()> &ensureStereoFn = q.ensureStereoFn;
    std::set<int> *handledBranchStereoIds = q.handledBranchStereoIds;
    const std::map<std::pair<int, int>, QChar> &branchBondStereo = q.branchBondStereo;
    std::set<std::pair<int, int>> *handledBranchBonds = q.handledBranchBonds;
    const std::vector<std::pair<int, QString>> &extraBranches = st.extraBranches;
    std::vector<RingSystemNameResult> &candidates = st.candidates;
    if (candidates.empty()) {
        // None of the three mechanisms (nor the naphthalene retained-name
        // check above) matched at all -- out of scope (peri-fused, bridged,
        // or something else not yet supported), matching nameBranchGraph's
        // existing contract for an unnameable substituent.
        return "";
    }

    // Step 2: Pick the best candidate using the comparator
    if (candidates.size() > 1 && ensureStereoFn && molHasStereoOrCisTrans(mol)) {
        ensureStereoFn();
    }
    auto buildFusedSubStereoKey = [&](const RingSystemNameResult &cand) {
        std::vector<std::pair<QString, int>> out;
        if (stereoByGraphId.empty()) return out;
        for (const auto &kv : cand.locantMap) {
            auto it = stereoByGraphId.find(kv.first);
            if (it != stereoByGraphId.end()) {
                out.push_back({kv.second, stereoDescriptorRank(it->second)});
            }
        }
        std::sort(out.begin(), out.end(), [](const auto &x, const auto &y) {
            if (x.first != y.first) return locantLess(x.first, y.first);
            return x.second < y.second;
        });
        return out;
    };
    auto fusedStereoKeyLess = [](const std::vector<std::pair<QString, int>> &a,
                                 const std::vector<std::pair<QString, int>> &b) {
        const size_t n = std::min(a.size(), b.size());
        for (size_t i = 0; i < n; ++i) {
            if (a[i].first != b[i].first) return locantLess(a[i].first, b[i].first);
            if (a[i].second != b[i].second) return a[i].second < b[i].second;
        }
        return a.size() < b.size();
    };
    RingSystemNameResult *bestCandidate = nullptr;
    RingSubstituentCandidateScore bestScore;
    std::vector<std::pair<QString, int>> bestStereoKey;

    for (auto &candidate : candidates) {
        RingSubstituentCandidateScore score;
        if (!rankRingSubstituentCandidate(candidate, rootAtom, extraBranches, score)) {
            continue;
        }
        auto candStereoKey = buildFusedSubStereoKey(candidate);
        bool better = (bestCandidate == nullptr) || (score < bestScore);
        if (!better && score == bestScore) {
            if (candStereoKey != bestStereoKey) {
                better = fusedStereoKeyLess(candStereoKey, bestStereoKey);
            } else if (candidate.baseName != bestCandidate->baseName) {
                better = candidate.baseName < bestCandidate->baseName;
            }
        }
        if (better) {
            bestCandidate = &candidate;
            bestScore = score;
            bestStereoKey = std::move(candStereoKey);
        }
    }
    
    if (bestCandidate == nullptr) {
        // No candidate has rootAtom at a clean numeric locant
        return "";
    }

    // Step 3: Format the result
    if (ensureStereoFn && molHasStereoOrCisTrans(mol)) {
        ensureStereoFn();
    }
    QString ringStereoPrefix;
    if (!stereoByGraphId.empty() || !branchBondStereo.empty()) {
        std::vector<std::pair<QString, QChar>> locantStereo;
        for (const auto &kv : bestCandidate->locantMap) {
            auto it = stereoByGraphId.find(kv.first);
            if (it != stereoByGraphId.end()) {
                locantStereo.push_back({kv.second, it->second});
                if (handledBranchStereoIds) handledBranchStereoIds->insert(kv.first);
            }
        }
        for (const auto &bkv : branchBondStereo) {
            auto uIt = bestCandidate->locantMap.find(bkv.first.first);
            auto vIt = bestCandidate->locantMap.find(bkv.first.second);
            if (uIt != bestCandidate->locantMap.end() && vIt != bestCandidate->locantMap.end()) {
                QString bLoc = locantLess(uIt->second, vIt->second) ? uIt->second : vIt->second;
                locantStereo.push_back({bLoc, bkv.second});
                if (handledBranchBonds) handledBranchBonds->insert(bkv.first);
            }
        }
        if (!locantStereo.empty()) {
            std::sort(locantStereo.begin(), locantStereo.end(), [](const auto &a, const auto &b) {
                if (a.first != b.first) return locantLess(a.first, b.first);
                return a.second < b.second;
            });
            QStringList sParts;
            for (const auto &p : locantStereo) sParts.append(p.first + p.second);
            ringStereoPrefix = QString("(%1)-").arg(sParts.join(","));
        }
    }

    QString locantStr = bestCandidate->locantMap[rootAtom];
    QString stem = bestCandidate->baseName;
    
    // Elide terminal 'e' before hyphen+digit (check existing convention in this file)
    if (stem.endsWith('e')) {
        stem.chop(1);
    } else if (stem.endsWith("e]")) {
        stem.chop(2);
        stem += ']';
    }
    
    if (extraBranches.empty()) {
        // Always wrap in parens, matching nameRingAsSubstituent's own convention
        // for any locant-hyphenated "-yl" substituent name (every result this
        // function produces has that shape) -- without this, concatenating onto
        // a following word (e.g. "ethanoic acid") produces an illegible run-on
        // like "anthracen-9-ylethanoic acid" instead of "(anthracen-9-yl)ethanoic acid".
        return "(" + ringStereoPrefix + stem + "-" + locantStr + "-yl" + ")";
    }

    std::map<QString, std::vector<QString>> prefixLocantsMap;
    for (const auto &b : extraBranches) {
        auto bIt = bestCandidate->locantMap.find(b.first);
        if (bIt == bestCandidate->locantMap.end()) return "";
        const QString &lStr = bIt->second;
        QString lBase = lStr;
        if (lBase.endsWith('\'')) lBase.chop(1);
        int split = 0;
        while (split < lBase.size() && lBase[split].isDigit()) ++split;
        bool ok = (split > 0) && (split == lBase.size() || (split + 1 == lBase.size() && lBase[split].isLower()));
        if (!ok) return "";
        prefixLocantsMap[b.second].push_back(lStr);
    }

    struct PrefixGroup {
        QString baseName;
        QString formattedStr;
    };
    std::vector<PrefixGroup> pGroups;
    auto fusedLocKey = [](const QString &s) {
        QString base = s;
        int prim = base.endsWith('\'') ? 1 : 0;
        if (prim) base.chop(1);
        int split = 0;
        while (split < base.size() && base[split].isDigit()) ++split;
        return std::make_tuple(base.left(split).toInt(), base.mid(split), prim);
    };

    for (auto it = prefixLocantsMap.begin(); it != prefixLocantsMap.end(); ++it) {
        QString pName = it->first;
        std::vector<QString> locs = it->second;
        std::sort(locs.begin(), locs.end(), [&](const QString &a, const QString &b) {
            return fusedLocKey(a) < fusedLocKey(b);
        });

        QStringList locStrs;
        for (const QString &l : locs) locStrs.append(l);
        QString pStr = locStrs.join(",");
        if (locs.size() > 1) {
            pStr += "-" + multiPrefix(static_cast<int>(locs.size())) + pName;
        } else {
            pStr += "-" + pName;
        }

        PrefixGroup pg;
        pg.baseName = alphabetizationKey(pName);
        pg.formattedStr = pStr;
        pGroups.push_back(pg);
    }

    std::sort(pGroups.begin(), pGroups.end(), [](const PrefixGroup &a, const PrefixGroup &b) {
        return a.baseName.toLower() < b.baseName.toLower();
    });

    QStringList pStrs;
    for (const auto &pg : pGroups) pStrs.append(pg.formattedStr);
    QString prefixPart = ringStereoPrefix + pStrs.join("-");

    QString sep = (!prefixPart.isEmpty() && !stem.isEmpty() && stem[0].isDigit()) ? "-" : "";
    return "(" + prefixPart + sep + stem + "-" + locantStr + "-yl" + ")";
}

} // namespace iupac_core
