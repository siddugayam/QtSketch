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

IupacResult iupacAssembleAcyclicChainName(const FusedRuntimeEnv &env, AcyclicWorkState &st) {
    const int mol = env.mol;
    const Graph &g = env.g;
    const auto &allSSSRRings = env.allSSSRRings;
    const auto &carbonBoronicAcid = env.fg.carbonBoronicAcid;
    const auto &carbonBorinicAcid = env.fg.carbonBorinicAcid;
    const auto &allBorinicAcids = env.allBorinicAcids;
    const auto &carbonPhosphinicAcid = env.fg.carbonPhosphinicAcid;
    const auto &carbonArsinicAcid = env.fg.carbonArsinicAcid;
    const auto &carbonStibinicAcid = env.fg.carbonStibinicAcid;
    const auto &carbonPhosphine = env.fg.carbonPhosphine;
    const auto &phosphonicDihalideZ = env.phosphonicDihalideZ;
    const auto &arsonicDihalideZ = env.arsonicDihalideZ;
    const auto &sulfonylHalideZ = env.sulfonylHalideZ;
    const auto &sulfinylHalideZ = env.sulfinylHalideZ;
    auto &carbonGroup = st.carbonGroup;
    auto &acylHalideHalogen = st.acylHalideHalogen;
    auto &winningType = st.winningType;
    auto &principalCarbons = st.principalCarbons;
    auto &bestSig = st.bestSig;
    auto &stereoRes = st.stereoRes;
    auto &parentChain = st.parentChain;
    auto &locantSubstituents = st.locantSubstituents;
    auto &preEsterPrefix = st.preEsterPrefix;
    auto &usedNSubSection5 = st.usedNSubSection5;
    int k = static_cast<int>(parentChain.size());
    (void)k;
        std::map<QString, std::vector<int>> prefixLocantsMap;
        for (auto it = locantSubstituents.begin(); it != locantSubstituents.end(); ++it) {
            int loc = it->first;
            for (const QString &p : it->second) {
                prefixLocantsMap[p].push_back(loc);
            }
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

            QString pStr;
            if (k == 1) {
                // A single-carbon parent (methane) has only one possible attachment point --
                // locants are always "1" and add no information, so IUPAC omits them entirely
                // (e.g. "bromochlorofluoromethane", not "1-bromo-1-chloro-1-fluoromethane").
                pStr = (locs.size() > 1 ? multiPrefix(static_cast<int>(locs.size())) : QString()) + pName;
            } else if (k == 2 && prefixLocantsMap.size() == 1 && locs.size() == 1 && locs[0] == 1 && winningType == GroupType::NONE) {
                pStr = pName;
            } else {
                QStringList locStrs;
                for (int l : locs) locStrs.append(QString::number(l));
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

        std::sort(pGroups.begin(), pGroups.end(), [](const PrefixGroup &a, const PrefixGroup &b) {
            return a.baseName.toLower() < b.baseName.toLower();
        });

        QString prefixPart;
        if (!pGroups.empty()) {
            QStringList pStrs;
            for (const auto &pg : pGroups) pStrs.append(pg.formattedStr);
            // With a single-carbon parent there are no locant numbers to separate (see the
            // k==1 branch above), so the prefixes concatenate directly with no hyphens at all
            // ("bromochlorofluoro-", not "bromo-chloro-fluoro-"); otherwise each already-
            // locant-prefixed group is hyphen-joined as before.
            prefixPart = pStrs.join(k == 1 ? "" : "-");
        }

        QString rootStr = chainRoot(k);

        std::vector<int> dbLocs = bestSig.doubleBondLocants;
        std::vector<int> tbLocs = bestSig.tripleBondLocants;

        QString infix;
        if (dbLocs.empty() && tbLocs.empty()) {
            infix = "an";
        } else if (!dbLocs.empty() && tbLocs.empty()) {
            if (dbLocs.size() == 1) {
                if (k <= 2) infix = "en";
                else infix = QString("-%1-en").arg(dbLocs[0]);
            } else {
                rootStr += "a";
                QStringList lStrs;
                for (int l : dbLocs) lStrs.append(QString::number(l));
                infix = QString("-%1-%2en").arg(lStrs.join(","), multiPrefix(static_cast<int>(dbLocs.size())));
            }
        } else if (dbLocs.empty() && !tbLocs.empty()) {
            if (tbLocs.size() == 1) {
                if (k <= 2) infix = "yn";
                else infix = QString("-%1-yn").arg(tbLocs[0]);
            } else {
                rootStr += "a";
                QStringList lStrs;
                for (int l : tbLocs) lStrs.append(QString::number(l));
                infix = QString("-%1-%2yn").arg(lStrs.join(","), multiPrefix(static_cast<int>(tbLocs.size())));
            }
        } else {
            QStringList dStrs, tStrs;
            for (int l : dbLocs) dStrs.append(QString::number(l));
            for (int l : tbLocs) tStrs.append(QString::number(l));

            QString dPart = (dbLocs.size() > 1) ? QString("%1-%2en").arg(dStrs.join(","), multiPrefix(static_cast<int>(dbLocs.size()))) : QString("%1-en").arg(dStrs[0]);
            QString tPart = (tbLocs.size() > 1) ? QString("%1-%2yn").arg(tStrs.join(","), multiPrefix(static_cast<int>(tbLocs.size()))) : QString("%1-yn").arg(tStrs[0]);
            infix = QString("-%1-%2").arg(dPart, tPart);
        }

        QString fullName = prefixPart + rootStr + infix;
        int pCount = static_cast<int>(bestSig.principalLocants.size());
        if (winningType != GroupType::NONE) {
            if (pCount <= 0 && winningType != GroupType::BORINIC_ACID && winningType != GroupType::PHOSPHINIC_ACID &&
                winningType != GroupType::ARSINIC_ACID && winningType != GroupType::STIBINIC_ACID) {
                return {false, "", "Principal characteristic group could not be placed on the parent chain."};
            }
            QString stem = rootStr + infix;
            // Phase 54: per-class suffix is built by the shared helper so it
            // cannot drift from the chain-as-parent path. The acyl-halide
            // halogen lookup is reproduced verbatim from the pre-refactor block
            // (including the acylHalideHalogen[parentChain[0]] default).
            int acylHalideZForSfx = -1;
            if (winningType == GroupType::ACYL_HALIDE) {
                acylHalideZForSfx = acylHalideHalogen[bestSig.parentChain[0]];
                for (int pc : bestSig.parentChain) {
                    if (acylHalideHalogen.count(pc)) { acylHalideZForSfx = acylHalideHalogen[pc]; break; }
                }
            } else if (winningType == GroupType::SULFONYL_HALIDE) {
                acylHalideZForSfx = sulfonylHalideZ.at(bestSig.parentChain[0]);
                for (int pc : bestSig.parentChain) {
                    if (sulfonylHalideZ.count(pc)) { acylHalideZForSfx = sulfonylHalideZ.at(pc); break; }
                }
            } else if (winningType == GroupType::SULFINYL_HALIDE) {
                acylHalideZForSfx = sulfinylHalideZ.at(bestSig.parentChain[0]);
                for (int pc : bestSig.parentChain) {
                    if (sulfinylHalideZ.count(pc)) { acylHalideZForSfx = sulfinylHalideZ.at(pc); break; }
                }
            } else if (winningType == GroupType::PHOSPHONIC_DIHALIDE) {
                acylHalideZForSfx = phosphonicDihalideZ.at(bestSig.parentChain[0]);
                for (int pc : bestSig.parentChain) {
                    if (phosphonicDihalideZ.count(pc)) { acylHalideZForSfx = phosphonicDihalideZ.at(pc); break; }
                }
            } else if (winningType == GroupType::ARSONIC_DIHALIDE) {
                acylHalideZForSfx = arsonicDihalideZ.at(bestSig.parentChain[0]);
                for (int pc : bestSig.parentChain) {
                    if (arsonicDihalideZ.count(pc)) { acylHalideZForSfx = arsonicDihalideZ.at(pc); break; }
                }
            }
            QString sfx = principalGroupSuffix(winningType, k, pCount, bestSig.principalLocants, acylHalideZForSfx);

            QChar checkC;
            for (QChar ch : sfx) {
                if (ch.isLetter()) { checkC = ch; break; }
            }

            if (!isVowel(checkC)) {
                stem += "e";
            }
            if (sfx.startsWith("-")) {
                fullName = prefixPart + stem + sfx;
            } else {
                fullName = prefixPart + stem + sfx;
            }
        } else {
            fullName = prefixPart + rootStr + infix + "e";
        }

        if (winningType == GroupType::PHOSPHINE) {
            int pCarbon = -1;
            for (int pc : principalCarbons) {
                if (carbonGroup.count(pc) && carbonGroup[pc] == GroupType::PHOSPHINE) {
                    pCarbon = pc; break;
                }
            }
            if (pCarbon != -1) {
                int pNode = carbonPhosphine.at(pCarbon);
                QString alkylName = nameBranchGraph({g, pCarbon, pNode, {}, {}, {}, nullptr, mol});
                if (alkylName.isEmpty()) {
                    return {false, "", "Unsupported phosphine alkyl group."};
                }
                fullName = stereoRes.prefix + alkylName + "phosphine";
                return {true, fullName, ""};
            }
        } else if (winningType == GroupType::PHOSPHINIC_ACID) {
            int pNode = -1;
            for (auto it = carbonPhosphinicAcid.begin(); it != carbonPhosphinicAcid.end(); ++it) {
                pNode = it->second;
                break;
            }
            if (pNode != -1) {
                std::vector<int> pCarbons;
                for (int nei : g.nodes[pNode].neighbors) {
                    if (g.nodes[nei].atomicNumber == 6) {
                        pCarbons.push_back(nei);
                    }
                }
                if (pCarbons.size() == 2) {
                    QString name1 = nameBranchGraph({g, pCarbons[0], pNode, allSSSRRings, {}, {}, nullptr, mol});
                    QString name2 = nameBranchGraph({g, pCarbons[1], pNode, allSSSRRings, {}, {}, nullptr, mol});
                    if (name1.isEmpty() || name2.isEmpty()) {
                        return {false, "", "Unsupported phosphinic acid alkyl group."};
                    }
                    
                    auto stripBrackets = [](QString s) {
                        if (s.startsWith("(") && s.endsWith(")")) return s.mid(1, s.length() - 2);
                        if (s.startsWith("[") && s.endsWith("]")) return s.mid(1, s.length() - 2);
                        return s;
                    };
                    QString clean1 = stripBrackets(name1);
                    QString clean2 = stripBrackets(name2);
                    
                    if (clean1 == clean2) {
                        fullName = stereoRes.prefix + "di" + clean1 + "phosphinic acid";
                    } else {
                        QString a = alphabetizationKey(clean1).toLower() < alphabetizationKey(clean2).toLower() ? clean1 : clean2;
                        QString b = alphabetizationKey(clean1).toLower() < alphabetizationKey(clean2).toLower() ? clean2 : clean1;
                        fullName = stereoRes.prefix + a + "(" + b + ")phosphinic acid";
                    }
                    return {true, fullName, ""};
                }
            }
            return {false, "", "Unsupported phosphinic acid geometry."};
        } else if (winningType == GroupType::ARSINIC_ACID) {
            int asNode = -1;
            for (auto it = carbonArsinicAcid.begin(); it != carbonArsinicAcid.end(); ++it) {
                asNode = it->second;
                break;
            }
            if (asNode != -1) {
                std::vector<int> asCarbons;
                for (int nei : g.nodes[asNode].neighbors) {
                    if (g.nodes[nei].atomicNumber == 6) {
                        asCarbons.push_back(nei);
                    }
                }
                if (asCarbons.size() == 2) {
                    QString name1 = nameBranchGraph({g, asCarbons[0], asNode, allSSSRRings, {}, {}, nullptr, mol});
                    QString name2 = nameBranchGraph({g, asCarbons[1], asNode, allSSSRRings, {}, {}, nullptr, mol});
                    if (name1.isEmpty() || name2.isEmpty()) {
                        return {false, "", "Unsupported arsinic acid alkyl group."};
                    }
                    
                    auto stripBrackets = [](QString s) {
                        if (s.startsWith("(") && s.endsWith(")")) return s.mid(1, s.length() - 2);
                        if (s.startsWith("[") && s.endsWith("]")) return s.mid(1, s.length() - 2);
                        return s;
                    };
                    QString clean1 = stripBrackets(name1);
                    QString clean2 = stripBrackets(name2);
                    
                    if (clean1 == clean2) {
                        fullName = stereoRes.prefix + "di" + clean1 + "arsinic acid";
                    } else {
                        QString a = alphabetizationKey(clean1).toLower() < alphabetizationKey(clean2).toLower() ? clean1 : clean2;
                        QString b = alphabetizationKey(clean1).toLower() < alphabetizationKey(clean2).toLower() ? clean2 : clean1;
                        fullName = stereoRes.prefix + a + "(" + b + ")arsinic acid";
                    }
                    return {true, fullName, ""};
                }
            }
            return {false, "", "Unsupported arsinic acid geometry."};
        } else if (winningType == GroupType::STIBINIC_ACID) {
            int sbNode = -1;
            for (auto it = carbonStibinicAcid.begin(); it != carbonStibinicAcid.end(); ++it) {
                sbNode = it->second;
                break;
            }
            if (sbNode != -1) {
                std::vector<int> sbCarbons;
                for (int nei : g.nodes[sbNode].neighbors) {
                    if (g.nodes[nei].atomicNumber == 6) {
                        sbCarbons.push_back(nei);
                    }
                }
                if (sbCarbons.size() == 2) {
                    QString name1 = nameBranchGraph({g, sbCarbons[0], sbNode, allSSSRRings, {}, {}, nullptr, mol});
                    QString name2 = nameBranchGraph({g, sbCarbons[1], sbNode, allSSSRRings, {}, {}, nullptr, mol});
                    if (name1.isEmpty() || name2.isEmpty()) {
                        return {false, "", "Unsupported stibinic acid alkyl group."};
                    }
                    
                    auto stripBrackets = [](QString s) {
                        if (s.startsWith("(") && s.endsWith(")")) return s.mid(1, s.length() - 2);
                        if (s.startsWith("[") && s.endsWith("]")) return s.mid(1, s.length() - 2);
                        return s;
                    };
                    QString clean1 = stripBrackets(name1);
                    QString clean2 = stripBrackets(name2);
                    
                    if (clean1 == clean2) {
                        fullName = stereoRes.prefix + "di" + clean1 + "stibinic acid";
                    } else {
                        QString a = alphabetizationKey(clean1).toLower() < alphabetizationKey(clean2).toLower() ? clean1 : clean2;
                        QString b = alphabetizationKey(clean1).toLower() < alphabetizationKey(clean2).toLower() ? clean2 : clean1;
                        fullName = stereoRes.prefix + a + "(" + b + ")stibinic acid";
                    }
                    return {true, fullName, ""};
                }
            }
            return {false, "", "Unsupported stibinic acid geometry."};
        } else if (winningType == GroupType::BORINIC_ACID) {
            int bNode = -1;
            for (auto it = carbonBorinicAcid.begin(); it != carbonBorinicAcid.end(); ++it) {
                bNode = it->second;
                break;
            }
            if (bNode == -1 && !allBorinicAcids.empty()) bNode = *allBorinicAcids.begin();
            if (bNode != -1) {
                std::vector<QString> subNames;
                for (int nei : g.nodes[bNode].neighbors) {
                    int nz = g.nodes[nei].atomicNumber;
                    if (nz == 6) {
                        subNames.push_back(nameBranchGraph({g, nei, bNode, allSSSRRings, {}, {}, nullptr, mol}));
                    } else if ((nz == 9 || nz == 17 || nz == 35 || nz == 53) &&
                               g.nodes[nei].neighbors.size() == 1 && g.nodes[nei].bondOrders[0] == 1) {
                        subNames.push_back(halogenPrefix(nz));
                    }
                }
                if (subNames.size() == 2) {
                    QString name1 = subNames[0];
                    QString name2 = subNames[1];
                    if (name1.isEmpty() || name2.isEmpty()) {
                        return {false, "", "Unsupported borinic acid group."};
                    }
                    
                    auto stripBrackets = [](QString s) {
                        if (s.startsWith("(") && s.endsWith(")")) return s.mid(1, s.length() - 2);
                        if (s.startsWith("[") && s.endsWith("]")) return s.mid(1, s.length() - 2);
                        return s;
                    };
                    QString clean1 = stripBrackets(name1);
                    QString clean2 = stripBrackets(name2);
                    
                    if (clean1 == clean2) {
                        fullName = stereoRes.prefix + "di" + clean1 + "borinic acid";
                    } else {
                        QString a = alphabetizationKey(clean1).toLower() < alphabetizationKey(clean2).toLower() ? clean1 : clean2;
                        QString b = alphabetizationKey(clean1).toLower() < alphabetizationKey(clean2).toLower() ? clean2 : clean1;
                        fullName = stereoRes.prefix + a + "(" + b + ")borinic acid";
                    }
                    return {true, fullName, ""};
                }
            }
            return {false, "", "Unsupported borinic acid geometry."};
        } else if (winningType == GroupType::BORONIC_ACID) {
            int bCarbon = -1;
            for (int pc : principalCarbons) {
                if (carbonGroup.count(pc) && carbonGroup[pc] == GroupType::BORONIC_ACID) {
                    bCarbon = pc; break;
                }
            }
            if (bCarbon != -1) {
                int bNode = carbonBoronicAcid.at(bCarbon);
                QString alkylName = nameBranchGraph({g, bCarbon, bNode, {}, {}, {}, nullptr, mol});
                if (alkylName.isEmpty()) {
                    return {false, "", "Unsupported boronic acid alkyl group."};
                }
                fullName = stereoRes.prefix + alkylName + "boronic acid";
                return {true, fullName, ""};
            }
        }

        bool stereoAppliedForEster = false;
        if (winningType == GroupType::ESTER && !preEsterPrefix.isEmpty()) {
            // Stereo prefix belongs on the acyl portion ("ethyl (2S)-2-
            // chloropropanoate"), not in front of the alkyl-ester prefix
            // ("(2S)-ethyl 2-chloropropanoate" would be wrong) -- applied
            // here, before the "alkylName + ' '" prefix goes on, and
            // skipped in the generic stereoRes.prefix application below.
            fullName = preEsterPrefix + " " + stereoRes.prefix + fullName;
            stereoAppliedForEster = true;
        }

        if (usedNSubSection5) {
            QString nPrefix = formatSortedNFragments(st.preNSubSection5.fragments);
            if (!nPrefix.isEmpty()) {
                QString sep = (!fullName.isEmpty() && fullName[0].isDigit()) ? "-" : "";
                fullName = nPrefix + sep + fullName;
            }
        }

        if (!stereoAppliedForEster) {
            fullName = stereoRes.prefix + fullName;
        }
        for (size_t nl = 0; nl < bestSig.parentChain.size(); ++nl) {
            const int gId = bestSig.parentChain[nl];
            if (gId >= 0 && gId < static_cast<int>(g.nodes.size())) {
                iupacRecordCapturedAtomLocant(mol, g.nodes[gId].indigoIdx, static_cast<int>(nl + 1));
            }
        }
        return {true, fullName, ""};
}

std::optional<IupacResult> iupacTryNamePhase1AcyclicOrRingSubChain(const FusedRuntimeEnv &env, AcyclicDispatchInput &in) {
    AcyclicWorkState st;
    if (!iupacAcyclicPreDispatchAndInit(env, in, st)) {
        if (st.fallThroughToMonocyclic) return std::nullopt;
        return st.earlyResult;
    }
    if (!iupacRunAcyclicFunctionalScan(env, st)) return st.earlyResult;
    if (!iupacSelectAcyclicCandidatePaths(env, in, st)) {
        if (st.fallThroughToMonocyclic) return std::nullopt;
        return st.earlyResult;
    }
    if (!iupacScoreAndSelectAcyclicPath(env, in, st)) return st.earlyResult;
    if (!iupacCollectAcyclicChainSubstituents(env, in, st)) return st.earlyResult;
    return iupacAssembleAcyclicChainName(env, st);
}

} // namespace iupac_core
