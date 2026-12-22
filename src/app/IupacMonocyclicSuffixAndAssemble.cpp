#include "IupacCoreInternal.h"
#include "NameAssembly.h"
#include "IupacSpecialtyFunctionalNamer.h"
#include "IupacSpiroPeripheralNamer.h"
#include "indigo.h"
#include <QRegularExpression>
#include <QStringList>
#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <set>
#include <tuple>
#include <vector>

namespace iupac_core {

IupacResult iupacAssembleMonocyclicName(const FusedRuntimeEnv &env, MonocyclicWorkState &st) {
    const Graph &g = env.g;
    const auto &phosphonicDihalideZ = env.phosphonicDihalideZ;
    const auto &arsonicDihalideZ = env.arsonicDihalideZ;
    const auto &sulfonylHalideZ = env.sulfonylHalideZ;
    const auto &sulfinylHalideZ = env.sulfinylHalideZ;
    auto &ringNodeSet = st.ringNodeSet;
    auto &rType = st.rType;
    auto &parentNameRoot = st.parentNameRoot;
    auto &winningType = st.winningType;
    auto &principalCarbons = st.principalCarbons;
    auto &bestSig = st.bestSig;
    auto &usedNSubstituentPrefix = st.usedNSubstituentPrefix;
    auto &preMonoEsterPrefix = st.preMonoEsterPrefix;
    auto &stereoRes = st.stereoRes;
    std::map<QString, std::vector<int>> prefixLocantsMap;
    for (const auto &ns : bestSig.namedSubstituents) {
        prefixLocantsMap[ns.first].push_back(ns.second);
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

        QString pStr;
        if (prefixLocantsMap.size() == 1 && locs.size() == 1 && locs[0] == 1 && winningType == GroupType::NONE &&
            (rType == RingType::BENZENE || rType == RingType::CYCLOALKANE || rType == RingType::CYCLOALKENE)) {
            // Locant "1" is only omittable when this is the ONLY substituent on the ring --
            // position is unambiguous with nothing else to distinguish it from (e.g.
            // "chlorocyclohexane"). With a second, different substituent also present (even if
            // that one also happens to be numbered "1"), the locant must stay explicit to
            // disambiguate which position is which (e.g. "1-chloro-2-methylcyclohexane").
            pStr = pName;
        } else {
            pStr = locStrs.join(",");
            if (locs.size() > 1) {
                pStr += "-" + multiPrefix(static_cast<int>(locs.size())) + pName;
            } else {
                pStr += "-" + pName;
            }
        }

        PrefixGroup pg;
        pg.baseName = alphabetizationKey(pName);
        pg.formattedStr = pStr;
        pGroups.push_back(pg);
    }

    // A ring-parent AMIDE/THIOAMIDE/SULFONAMIDE/SULFINAMIDE's own principal N
    // substituent ("N-methyl", "N-(2-diethylaminoethyl)", ...) has no ring
    // locant of its own, so it can't come from prefixLocantsMap above -- but it
    // still needs to alphabetize together with whatever ring substituents DO
    // have locants (e.g. procainamide: "4-amino-N-[2-(diethylamino)ethyl]...",
    // not "N-[2-(diethylamino)ethyl]-4-amino..."). Feed it into the SAME
    // pGroups vector, by its own substituent name (not "N-"), before the one
    // sort both share.
    if (usedNSubstituentPrefix) {
        for (const auto &frag : st.preMonoNSub.fragments) {
            PrefixGroup pg;
            pg.baseName = alphabetizationKey(frag.first);
            pg.formattedStr = frag.second;
            pGroups.push_back(pg);
        }
    }

    std::sort(pGroups.begin(), pGroups.end(), [](const PrefixGroup &a, const PrefixGroup &b) {
        const QString ka = a.baseName.toLower();
        const QString kb = b.baseName.toLower();
        if (ka != kb) return ka < kb;
        return a.formattedStr < b.formattedStr;
    });

    QString rootStr = parentNameRoot;
    if (rType == RingType::CYCLOALKENE) {
        std::vector<int> dbLocs = bestSig.doubleBondLocants;
        if (dbLocs.size() == 1 && winningType == GroupType::NONE && pGroups.empty()) {
            rootStr += "en";
        } else if (dbLocs.size() == 1) {
            rootStr += QString("-%1-en").arg(dbLocs[0]);
        } else if (dbLocs.size() > 1) {
            rootStr += "a";
            QStringList lStrs;
            for (int l : dbLocs) lStrs.append(QString::number(l));
            rootStr += QString("-%1-%2en").arg(lStrs.join(","), multiPrefix(static_cast<int>(dbLocs.size())));
        }
    } else if (rType == RingType::LARGE_HETEROCYCLE) {
        std::vector<int> dbLocs = bestSig.doubleBondLocants;
        std::vector<int> tbLocs = bestSig.tripleBondLocants;
        if (dbLocs.empty() && tbLocs.empty()) {
            rootStr += "ane";
        } else if (!dbLocs.empty() && tbLocs.empty()) {
            if (dbLocs.size() == 1) {
                rootStr += QString("-%1-ene").arg(dbLocs[0]);
            } else {
                rootStr += "a";
                QStringList lStrs;
                for (int l : dbLocs) lStrs.append(QString::number(l));
                rootStr += QString("-%1-%2ene").arg(lStrs.join(","), multiPrefix(static_cast<int>(dbLocs.size())));
            }
        } else if (dbLocs.empty() && !tbLocs.empty()) {
            if (tbLocs.size() == 1) {
                rootStr += QString("-%1-yne").arg(tbLocs[0]);
            } else {
                rootStr += "a";
                QStringList lStrs;
                for (int l : tbLocs) lStrs.append(QString::number(l));
                rootStr += QString("-%1-%2yne").arg(lStrs.join(","), multiPrefix(static_cast<int>(tbLocs.size())));
            }
        } else {
            QStringList dStrs, tStrs;
            for (int l : dbLocs) dStrs.append(QString::number(l));
            for (int l : tbLocs) tStrs.append(QString::number(l));
            if (dbLocs.size() > 1) rootStr += "a";
            QString dPart = (dbLocs.size() > 1) ? QString("%1-%2en").arg(dStrs.join(","), multiPrefix(static_cast<int>(dbLocs.size()))) : QString("%1-en").arg(dStrs[0]);
            QString tPart = (tbLocs.size() > 1) ? QString("%1-%2yn").arg(tStrs.join(","), multiPrefix(static_cast<int>(tbLocs.size()))) : QString("%1-yn").arg(tStrs[0]);
            rootStr += QString("-%1-%2e").arg(dPart, tPart);
        }
    }

    QString prefixPart;
    if (!pGroups.empty()) {
        QStringList pStrs;
        for (const auto &pg : pGroups) pStrs.append(pg.formattedStr);
        prefixPart = pStrs.join("-");
        if (!rootStr.isEmpty() && rootStr[0].isDigit()) {
            prefixPart += "-";
        }
    }

    QString fullName;
    if (winningType == GroupType::NONE) {
        if (rType == RingType::BENZENE || rType == RingType::FURAN || rType == RingType::THIOPHENE ||
            rType == RingType::PYRROLE || rType == RingType::PYRIDINE || rType == RingType::CYCLOALKANE ||
            rType == RingType::IMIDAZOLE || rType == RingType::PYRIMIDINE ||
            rType == RingType::PYRAZOLE || rType == RingType::OXAZOLE || rType == RingType::ISOXAZOLE ||
            rType == RingType::THIAZOLE || rType == RingType::ISOTHIAZOLE || rType == RingType::PYRIDAZINE ||
            rType == RingType::PYRAZINE || rType == RingType::GENERAL_HETEROCYCLE ||
            rType == RingType::SELENOPHENE || rType == RingType::TELLUROPHENE ||
            rType == RingType::PHOSPHININE || rType == RingType::SELENAZOLE ||
            rType == RingType::ISOSELENAZOLE || rType == RingType::LARGE_HETEROCYCLE ||
            rType == RingType::PYRROLIDINE || rType == RingType::PIPERIDINE || rType == RingType::PIPERAZINE ||
            rType == RingType::MORPHOLINE || rType == RingType::THIOMORPHOLINE ||
            rType == RingType::IMIDAZOLIDINE || rType == RingType::OXAZOLIDINE || rType == RingType::THIAZOLIDINE ||
            rType == RingType::PYRAZOLIDINE || rType == RingType::ISOXAZOLIDINE || rType == RingType::ISOTHIAZOLIDINE ||
            rType == RingType::DIOXOLANE || rType == RingType::DITHIOLANE ||
            rType == RingType::DIOXANE || rType == RingType::DITHIANE ||
            rType == RingType::TETRAHYDROFURAN || rType == RingType::TETRAHYDROTHIOPHENE ||
            rType == RingType::CYCLOPENTADIENE || rType == RingType::CYCLOHEPTATRIENE ||
            rType == RingType::AZEPINE || rType == RingType::OXEPINE ||
            rType == RingType::THIEPINE || rType == RingType::SELENEPINE ||
            rType == RingType::TELLUREPINE || rType == RingType::PYRAN ||
            rType == RingType::THIOPYRAN) {
            fullName = prefixPart + rootStr;
        } else {
            fullName = prefixPart + rootStr + "e";
        }
    } else {
        bool isExocyclic = (winningType == GroupType::ACID || winningType == GroupType::AMIDE || winningType == GroupType::THIOAMIDE || winningType == GroupType::HYDRAZIDE || winningType == GroupType::AMIDINE ||
                            winningType == GroupType::NITRILE || winningType == GroupType::ALDEHYDE ||
                            winningType == GroupType::ACYL_HALIDE || winningType == GroupType::ESTER);
        int pCount = static_cast<int>(bestSig.principalLocants.size());

        if (isExocyclic) {
            QString sfx;
            if (winningType == GroupType::ACID) sfx = (pCount == 1) ? "carboxylic acid" : "dicarboxylic acid";
            else if (winningType == GroupType::AMIDE) sfx = (pCount == 1) ? "carboxamide" : "dicarboxamide";
            else if (winningType == GroupType::THIOAMIDE) sfx = (pCount == 1) ? "carbothioamide" : "dicarbothioamide";
            else if (winningType == GroupType::HYDRAZIDE) sfx = (pCount == 1) ? "carbohydrazide" : "dicarbohydrazide";
            else if (winningType == GroupType::AMIDINE) sfx = (pCount == 1) ? "carboximidamide" : "dicarboximidamide";
            else if (winningType == GroupType::NITRILE) sfx = (pCount == 1) ? "carbonitrile" : "dicarbonitrile";
            else if (winningType == GroupType::ALDEHYDE) sfx = (pCount == 1) ? "carbaldehyde" : "dicarbaldehyde";
            else if (winningType == GroupType::ESTER) sfx = (pCount == 1) ? "carboxylate" : (multiPrefix(pCount) + "carboxylate");
            else if (winningType == GroupType::ACYL_HALIDE) {
                int hz = -1;
                if (!iupacResolveUniformHalideMapZ(principalCarbons, st.fgc.acylHalideHalogen, hz)) {
                    return {false, "", "Multiple principal halide groups with different halogens are not supported in this phase."};
                }
                const QString hName = iupacAcylHalideSuffixWord(hz);
                if (hName.isEmpty()) {
                    return {false, "", "Principal halide group could not be resolved on the parent ring."};
                }
                sfx = (pCount == 1) ? ("carbonyl " + hName) : ("dicarbonyl " + hName);
            }

            // The principal-group locant is only safely omittable when the ring itself is
            // symmetric enough that a single substituent's position is unambiguous without
            // it (benzene, cyclohexane -- any position is equivalent by symmetry). Every
            // other ring type here is asymmetric (a heteroatom, or a ring double bond,
            // breaks the symmetry), so pyridine-2-, pyridine-3-, and pyridine-4-carboxamide
            // are genuinely different compounds and the locant is mandatory even when
            // pCount == 1. Confirmed real bug: nicotinamide (pyridine-3-carboxamide) and
            // pyrazinamide (pyrazine-2-carboxamide) were both silently losing their locant
            // ("pyridinecarboxamide"/"pyrazinecarboxamide"), found via a real-drug validation
            // pass and cross-check against PubChem's own names.
            bool ringSymmetricEnoughToOmitLocant = (rType == RingType::BENZENE || rType == RingType::CYCLOALKANE);
            if (pCount == 1 && ringSymmetricEnoughToOmitLocant) {
                // No space between the ring root and the suffix -- "carboxylic acid"'s own
                // internal space (between "carboxylic" and "acid") is already correctly
                // placed; the root concatenates directly onto it: "cyclohexanecarboxylic acid".
                fullName = prefixPart + rootStr + sfx;
            } else {
                QStringList lStrs;
                for (int l : bestSig.principalLocants) lStrs.append(QString::number(l));
                fullName = prefixPart + rootStr + QString("-%1-%2").arg(lStrs.join(","), sfx);
            }
        } else {
            QString sfx;
            if (winningType == GroupType::SULFONIC_ACID) sfx = (pCount == 1) ? "sulfonic acid" : "disulfonic acid";
            else if (winningType == GroupType::SULFONAMIDE) sfx = (pCount == 1) ? "sulfonamide" : "disulfonamide";
            else if (winningType == GroupType::SULFONYL_HALIDE) {
                int hz = -1;
                if (!iupacResolveUniformHalideMapZ(principalCarbons, sulfonylHalideZ, hz)) {
                    return {false, "", "Multiple principal halide groups with different halogens are not supported in this phase."};
                }
                const QString hName = halogenSuffixWord(hz);
                if (hName.isEmpty()) return {false, "", "Principal halide group could not be resolved on the parent ring."};
                sfx = (pCount == 1) ? ("sulfonyl " + hName) : ("disulfonyl " + hName);
            }
            else if (winningType == GroupType::SULFINYL_HALIDE) {
                int hz = -1;
                if (!iupacResolveUniformHalideMapZ(principalCarbons, sulfinylHalideZ, hz)) {
                    return {false, "", "Multiple principal halide groups with different halogens are not supported in this phase."};
                }
                const QString hName = halogenSuffixWord(hz);
                if (hName.isEmpty()) return {false, "", "Principal halide group could not be resolved on the parent ring."};
                sfx = (pCount == 1) ? ("sulfinyl " + hName) : ("disulfinyl " + hName);
            }
            else if (winningType == GroupType::SULFINIC_ACID) sfx = (pCount == 1) ? "sulfinic acid" : "disulfinic acid";
            else if (winningType == GroupType::SULFINAMIDE) sfx = (pCount == 1) ? "sulfinamide" : "disulfinamide";
            else if (winningType == GroupType::PHOSPHONIC_DIHALIDE) {
                int hz = -1;
                if (!iupacResolveUniformHalideMapZ(principalCarbons, phosphonicDihalideZ, hz)) {
                    return {false, "", "Multiple principal halide groups with different halogens are not supported in this phase."};
                }
                const QString hw = halogenSuffixWord(hz);
                if (hw.isEmpty()) return {false, "", "Principal halide group could not be resolved on the parent ring."};
                const QString hName = "di" + hw;
                sfx = (pCount == 1) ? ("phosphonic " + hName) : ("diphosphonic " + hName);
            }
            else if (winningType == GroupType::PHOSPHONIC_ACID) sfx = (pCount == 1) ? "phosphonic acid" : "diphosphonic acid";
            else if (winningType == GroupType::ARSONIC_ACID) sfx = (pCount == 1) ? "arsonic acid" : "diarsonic acid";
        else if (winningType == GroupType::STIBONIC_ACID) sfx = (pCount == 1) ? "stibonic acid" : "distibonic acid";
            else if (winningType == GroupType::ARSONIC_DIHALIDE) {
                int hz = -1;
                if (!iupacResolveUniformHalideMapZ(principalCarbons, arsonicDihalideZ, hz)) {
                    return {false, "", "Multiple principal halide groups with different halogens are not supported in this phase."};
                }
                const QString hw = halogenSuffixWord(hz);
                if (hw.isEmpty()) return {false, "", "Principal halide group could not be resolved on the parent ring."};
                const QString hName = "di" + hw;
                sfx = (pCount == 1) ? ("arsonic " + hName) : ("diarsonic " + hName);
            }
            else if (winningType == GroupType::THIOL) sfx = ((pCount == 1) ? "" : multiPrefix(pCount)) + "thiol";
            else if (winningType == GroupType::SELENOL) sfx = ((pCount == 1) ? "" : multiPrefix(pCount)) + "selenol";
            else if (winningType == GroupType::TELLUROL) sfx = ((pCount == 1) ? "" : multiPrefix(pCount)) + "tellurol";
            else if (winningType == GroupType::ALCOHOL) sfx = ((pCount == 1) ? "" : multiPrefix(pCount)) + "ol";
            else if (winningType == GroupType::HYDROPEROXIDE) sfx = ((pCount == 1) ? "" : multiPrefix(pCount)) + "peroxol";
            else if (winningType == GroupType::KETONE) sfx = ((pCount == 1) ? "" : multiPrefix(pCount)) + "one";
            else if (winningType == GroupType::THIONE) sfx = ((pCount == 1) ? "" : multiPrefix(pCount)) + "thione";
            else if (winningType == GroupType::AMINE) sfx = ((pCount == 1) ? "" : multiPrefix(pCount)) + "amine";
            else if (winningType == GroupType::IMINE) sfx = ((pCount == 1) ? "" : multiPrefix(pCount)) + "imine";

            bool allCarbon = true;
            for (int n : ringNodeSet) {
                if (g.nodes[n].atomicNumber != 6) {
                    allCarbon = false;
                    break;
                }
            }
            if (rType == RingType::BENZENE && winningType == GroupType::ALCOHOL && pCount == 1) {
                fullName = prefixPart + "phenol";
            } else if (rType == RingType::BENZENE && winningType == GroupType::AMINE && pCount == 1) {
                fullName = prefixPart + "aniline";
            } else if (winningType == GroupType::BORONIC_ACID) {
                if (pCount != 1) {
                    return {false, "", "Multiple boronic acid groups on a ring are not supported in this phase."};
                }
                if (rType == RingType::BENZENE) {
                    fullName = prefixPart + "phenylboronic acid";
                } else if (rType == RingType::CYCLOALKANE) {
                    QString base = rootStr;
                    if (base.endsWith("ane")) base.chop(3);
                    fullName = prefixPart + base + "ylboronic acid";
                } else {
                    QString stem = rootStr;
                    if (stem.endsWith("e")) stem.chop(1);
                    fullName = prefixPart + stem + QString("-%1-ylboronic acid").arg(bestSig.principalLocants[0]);
                }
            } else {
                QString stem = rootStr;
                if (stem.endsWith("e") && !sfx.isEmpty() && isVowel(sfx[0])) stem.chop(1);
                // prefixLocantsMap (not prefixPart) is the right "no real ring
                // position to disambiguate" test: for SULFONAMIDE/SULFINAMIDE,
                // prefixPart may now also carry an "N-<name>" fragment from
                // tryBuildPrincipalNSubstituentPrefix, which has no ring locant
                // of its own and shouldn't force one onto an otherwise-symmetric,
                // single-substituent ring (matches the AMIDE/THIOAMIDE isExocyclic
                // branch above, whose own omission check never depended on
                // prefixPart either).
                //
                // SULFONAMIDE/SULFINAMIDE additionally omit their own suffix
                // locant even when OTHER ring substituents are present (real
                // PIN precedent: "4-methylbenzenesulfonamide", not
                // "4-methylbenzene-1-sulfonamide" -- confirmed against
                // tamsulosin's actual PubChem/DrugBank name). This is
                // deliberately type-scoped, not a blanket rule: ALCOHOL/AMINE
                // keep their locant when another substituent exists ("2-
                // methylcyclohexan-1-amine" is the real, confirmed-live
                // current -- and correct -- output), so they're left on the
                // stricter prefixLocantsMap.empty() test below unchanged.
                bool omitSuffixLocant = (pCount == 1 && allCarbon &&
                    (rType == RingType::BENZENE || rType == RingType::CYCLOALKANE)) &&
                    (prefixLocantsMap.empty() ||
                     winningType == GroupType::SULFONAMIDE || winningType == GroupType::SULFINAMIDE);
                if (omitSuffixLocant) {
                    fullName = prefixPart + stem + sfx;
                } else if (st.monocyclicAddedHLocant > 0 && pCount == 1) {
                    fullName = prefixPart + stem + QString("-%1(%2H)-%3").arg(bestSig.principalLocants[0]).arg(st.monocyclicAddedHLocant).arg(sfx);
                } else {
                    QStringList lStrs;
                    for (int l : bestSig.principalLocants) lStrs.append(QString::number(l));
                    fullName = prefixPart + stem + QString("-%1-%2").arg(lStrs.join(","), sfx);
                }
            }
        }
    }

    fullName = stereoRes.prefix + fullName;
    if (winningType == GroupType::ESTER && !preMonoEsterPrefix.isEmpty()) {
        fullName = preMonoEsterPrefix + " " + fullName;
    }

    {
        if (!usedNSubstituentPrefix) {
            auto res = checkPrincipalHeteroatomsUnsubstituted(g, principalCarbons, winningType, ringNodeSet);
            if (res.hasError) return {false, "", res.msg};
        }
    }

    return {true, fullName, ""};
}

IupacResult iupacNamePhase2Monocyclic(const FusedRuntimeEnv &env, const Phase2CallbackEnv &p2) {
    MonocyclicWorkState st;
    if (!iupacPrepareMonocyclicAndHeteroAcids(env, p2, st)) return st.earlyResult.value_or(IupacResult{false, "", ""});
    if (!iupacGenerateMonocyclicCandidates(env, st)) return st.earlyResult.value_or(IupacResult{false, "", ""});
    if (!iupacScoreAndSelectMonocyclicCandidate(env, p2, st)) return st.earlyResult.value_or(IupacResult{false, "", ""});
    if (!iupacBuildMonocyclicStemAndCollectSubs(env, st)) return st.earlyResult.value_or(IupacResult{false, "", ""});
    return iupacAssembleMonocyclicName(env, st);
}

} // namespace iupac_core
