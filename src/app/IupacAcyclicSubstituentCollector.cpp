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

bool iupacCollectAcyclicChainSubstituents(const FusedRuntimeEnv &env, const AcyclicDispatchInput &in,
                                          AcyclicWorkState &st) {
    const int mol = env.mol;
    const auto &indigoToGraphIdx = env.indigoToGraphIdx;
    const Graph &g = env.g;
    auto &stereoByGraphId = env.stereoByGraphId;
    const auto &ensureStereo = env.ensureStereo;
    const auto &allSSSRNodes = env.allSSSRNodes;
    const auto &allSSSRRings = env.allSSSRRings;
    const auto &carbonAzide = env.fg.carbonAzide;
    const auto &carbonSulfonicAcid = env.fg.carbonSulfonicAcid;
    const auto &carbonSulfonamide = env.fg.carbonSulfonamide;
    const auto &carbonSulfonylHalide = env.fg.carbonSulfonylHalide;
    const auto &carbonSulfinylHalide = env.fg.carbonSulfinylHalide;
    const auto &carbonSulfinicAcid = env.fg.carbonSulfinicAcid;
    const auto &carbonSulfinamide = env.fg.carbonSulfinamide;
    const auto &carbonThiol = env.fg.carbonThiol;
    const auto &carbonSelenol = env.fg.carbonSelenol;
    const auto &carbonTellurol = env.fg.carbonTellurol;
    const auto &carbonBoronicAcid = env.fg.carbonBoronicAcid;
    const auto &carbonPhosphonicAcid = env.fg.carbonPhosphonicAcid;
    const auto &carbonPhosphonicDihalide = env.fg.carbonPhosphonicDihalide;
    const auto &carbonArsonicAcid = env.fg.carbonArsonicAcid;
    const auto &carbonArsonicDihalide = env.fg.carbonArsonicDihalide;
    const auto &carbonStibonicAcid = env.fg.carbonStibonicAcid;
    const auto &carbonPhosphine = env.fg.carbonPhosphine;
    const auto &phosphonicDihalideZ = env.phosphonicDihalideZ;
    const auto &arsonicDihalideZ = env.arsonicDihalideZ;
    const auto &sulfonylHalideZ = env.sulfonylHalideZ;
    const auto &sulfinylHalideZ = env.sulfinylHalideZ;
    const auto &thioetherSulfurs = env.thioetherSulfurs;
    const auto &sulfoxideSulfurs = env.sulfoxideSulfurs;
    const auto &sulfoneSulfurs = env.sulfoneSulfurs;
    const auto &disulfideSulfurs = env.disulfideSulfurs;
    const auto &selenoetherSeleniums = env.selenoetherSeleniums;
    const auto &selenoxideSeleniums = env.selenoxideSeleniums;
    const auto &selenoneSeleniums = env.selenoneSeleniums;
    const auto &diselenideSeleniums = env.diselenideSeleniums;
    const auto &telluroetherTelluriums = env.telluroetherTelluriums;
    const auto &telluroxideTelluriums = env.telluroxideTelluriums;
    const auto &telluroneTelluriums = env.telluroneTelluriums;
    const auto &ditellurideTelluriums = env.ditellurideTelluriums;
    const auto &ringSubstituentInfos = in.ringSubstituentInfos;
    const auto &allRingSubstituentNodes = in.allRingSubstituentNodes;
    auto &carbonNitro = st.carbonNitro;
    auto &carbonNitroso = st.carbonNitroso;
    auto &carbonIsocyanate = st.carbonIsocyanate;
    auto &carbonGroup = st.carbonGroup;
    auto &acylHalideHalogen = st.acylHalideHalogen;
    auto &esterAlkylRoot = st.esterAlkylRoot;
    auto &esterOxygen = st.esterOxygen;
    auto &etherOxygens = st.etherOxygens;
    auto &carbonHydroperoxide = st.carbonHydroperoxide;
    auto &carbonImine = st.carbonImine;
    auto &winningType = st.winningType;
    auto &principalCarbons = st.principalCarbons;
    auto &graphIdToLocant = st.graphIdToLocant;
    auto &branchBondStereo = st.branchBondStereo;
    auto &handledBranchStereoIds = st.handledBranchStereoIds;
    auto &handledBranchBonds = st.handledBranchBonds;
    auto &stereoRes = st.stereoRes;
    auto &parentChain = st.parentChain;
    auto &chainSet = st.chainSet;
    auto &locantSubstituents = st.locantSubstituents;
    auto &preEsterPrefix = st.preEsterPrefix;
    auto &usedNSubSection5 = st.usedNSubSection5;
    auto &preNSubSection5 = st.preNSubSection5;
    int k = static_cast<int>(parentChain.size());
    ChalcogenOxidationSets acycChalc{thioetherSulfurs, sulfoxideSulfurs, sulfoneSulfurs, selenoetherSeleniums, selenoxideSeleniums, selenoneSeleniums, telluroetherTelluriums, telluroxideTelluriums, telluroneTelluriums, disulfideSulfurs};
    bool acycSubErr = false;
    SubstituentContext acycSubCtx{g, mol, allSSSRRings, acycChalc, carbonSulfonamide, carbonSulfinamide, stereoByGraphId, ensureStereo, &handledBranchStereoIds, &branchBondStereo, &handledBranchBonds, &chainSet, &acycSubErr, false};
        for (int i = 0; i < k; ++i) {
            int cNode = parentChain[i];
            int locant = i + 1;
            bool isPrincipalCarbon = principalCarbons.count(cNode) > 0;

            if (carbonNitro.count(cNode)) {
                for (size_t nIdx = 0; nIdx < carbonNitro[cNode].size(); ++nIdx) {
                    locantSubstituents[locant].append("nitro");
                }
            }
            if (carbonNitroso.count(cNode)) {
                for (size_t nIdx = 0; nIdx < carbonNitroso[cNode].size(); ++nIdx) {
                    locantSubstituents[locant].append("nitroso");
                }
            }
            bool cNodeIsAcylPseudohalideIsocyanate = winningType == GroupType::ACYL_HALIDE && acylHalideHalogen.count(cNode) &&
                (acylHalideHalogen[cNode] == -12 || acylHalideHalogen[cNode] == -13);
            bool cNodeIsAcylPseudohalideAzide = winningType == GroupType::ACYL_HALIDE && acylHalideHalogen.count(cNode) &&
                acylHalideHalogen[cNode] == -11;
            if (carbonIsocyanate.count(cNode) && !cNodeIsAcylPseudohalideIsocyanate) {
                for (int isoN : carbonIsocyanate[cNode]) {
                    QString isoPfx = isocyanateSubstituentPrefix(isoN, cNode, g);
                    if (!isoPfx.isEmpty()) locantSubstituents[locant].append(isoPfx);
                }
            }
            if (carbonAzide.count(cNode) && !cNodeIsAcylPseudohalideAzide) {
                for (size_t nIdx = 0; nIdx < carbonAzide.at(cNode).size(); ++nIdx) {
                    locantSubstituents[locant].append("azido");
                }
            }
            if (carbonSulfonicAcid.count(cNode) && winningType != GroupType::SULFONIC_ACID) {
                locantSubstituents[locant].append("sulfo");
            }
            if (carbonSulfonamide.count(cNode) && winningType != GroupType::SULFONAMIDE) {
                locantSubstituents[locant].append("sulfamoyl");
            }
            if (carbonSulfonylHalide.count(cNode) && winningType != GroupType::SULFONYL_HALIDE) {
                locantSubstituents[locant].append(halogenPrefix(sulfonylHalideZ.at(cNode)) + "sulfonyl");
            }
            if (carbonSulfinylHalide.count(cNode) && winningType != GroupType::SULFINYL_HALIDE) {
                locantSubstituents[locant].append(halogenPrefix(sulfinylHalideZ.at(cNode)) + "sulfinyl");
            }
            if (carbonSulfinicAcid.count(cNode) && winningType != GroupType::SULFINIC_ACID) {
                locantSubstituents[locant].append("sulfino");
            }
            if (carbonSulfinamide.count(cNode) && winningType != GroupType::SULFINAMIDE) {
                locantSubstituents[locant].append("sulfinamoyl");
            }
            if (carbonBoronicAcid.count(cNode) && winningType != GroupType::BORONIC_ACID) {
                locantSubstituents[locant].append("borono");
            }
            if (carbonPhosphonicAcid.count(cNode) && winningType != GroupType::PHOSPHONIC_ACID) {
                int pCnt = 0;
                for (size_t pk = 0; pk < g.nodes[cNode].neighbors.size(); ++pk) {
                    int pNei = g.nodes[cNode].neighbors[pk];
                    if (chainSet.count(pNei)) continue;
                    if (isPrincipalGroupHeteroNeighbor(GroupType::PHOSPHONIC_ACID, g, cNode, pNei, g.nodes[cNode].bondOrders[pk])) {
                        ++pCnt;
                    }
                }
                for (int pk = 0; pk < std::max(1, pCnt); ++pk) {
                    locantSubstituents[locant].append("phosphono");
                }
            }
            if (carbonPhosphonicDihalide.count(cNode) && winningType != GroupType::PHOSPHONIC_DIHALIDE) {
                locantSubstituents[locant].append("di" + halogenPrefix(phosphonicDihalideZ.at(cNode)) + "phosphoryl");
            }
            if (carbonArsonicAcid.count(cNode) && winningType != GroupType::ARSONIC_ACID) {
                locantSubstituents[locant].append("arsono");
            }
            if (carbonArsonicDihalide.count(cNode) && winningType != GroupType::ARSONIC_DIHALIDE) {
                locantSubstituents[locant].append("di" + halogenPrefix(arsonicDihalideZ.at(cNode)) + "arsoryl");
            }
            if (carbonStibonicAcid.count(cNode) && winningType != GroupType::STIBONIC_ACID) {
                locantSubstituents[locant].append("stibono");
            }
            if (carbonThiol.count(cNode) && winningType != GroupType::THIOL) {
                locantSubstituents[locant].append("sulfanyl");
            }
            if (carbonSelenol.count(cNode) && winningType != GroupType::SELENOL) {
                locantSubstituents[locant].append("selanyl");
            }
            if (carbonTellurol.count(cNode) && winningType != GroupType::TELLUROL) {
                locantSubstituents[locant].append("tellanyl");
            }
            if (carbonPhosphine.count(cNode) && winningType != GroupType::PHOSPHINE) {
                locantSubstituents[locant].append("phosphino");
            }
            if (carbonHydroperoxide.count(cNode) && winningType != GroupType::HYDROPEROXIDE) {
                locantSubstituents[locant].append("hydroperoxy");
            }
            if (carbonImine.count(cNode) && winningType != GroupType::IMINE) {
                locantSubstituents[locant].append("imino");
            }
            if (carbonGroup.count(cNode) && winningType != carbonGroup[cNode]) {
                // cNode is a chain carbon, so its carbon is already counted in the parent name:
                // the group is cited as hydroxy/halo/alkoxy plus oxo, not as carboxy/...carbonyl.
                if (carbonGroup[cNode] == GroupType::ACID) {
                    locantSubstituents[locant].append("hydroxy");
                    locantSubstituents[locant].append("oxo");
                } else if (carbonGroup[cNode] == GroupType::ACYL_HALIDE) {
                    const QString halPfx = halogenPrefix(acylHalideHalogen[cNode]);
                    if (!halPfx.isEmpty()) locantSubstituents[locant].append(halPfx);
                    locantSubstituents[locant].append("oxo");
                } else if (carbonGroup[cNode] == GroupType::ESTER) {
                    int alkylRoot = esterAlkylRoot[cNode];
                    int sO = esterOxygen[cNode];
                    QString alkylName = iupacNameEsterOAlkylGroupImpl(EsterOAlkylQuery{
                        g, alkylRoot, sO, allSSSRRings, chainSet, indigoToGraphIdx, mol,
                        stereoByGraphId, &handledBranchStereoIds, branchBondStereo, &handledBranchBonds});
                    if (alkylName.isEmpty()) {
                        { st.earlyResult = IupacResult{false, "", "Unsupported ester alkyl group."}; return false; }
                    }
                    QString oxySub;
                    if (alkylName == "methyl" || alkylName == "ethyl" || alkylName == "propyl" ||
                        alkylName == "butyl" || alkylName == "pentyl" || alkylName == "hexyl" ||
                        alkylName == "phenyl") {
                        oxySub = alkylName.left(alkylName.length() - 2) + "oxy";
                    } else if (alkylName.startsWith("{") && alkylName.endsWith("}")) {
                        oxySub = "[" + alkylName + "oxy]";
                    } else {
                        oxySub = wrapCompoundSuffix(alkylName, "oxy");
                    }
                    locantSubstituents[locant].append(oxySub);
                    locantSubstituents[locant].append("oxo");
                }
            }

            for (size_t j = 0; j < g.nodes[cNode].neighbors.size(); ++j) {
                int nei = g.nodes[cNode].neighbors[j];
                int order = g.nodes[cNode].bondOrders[j];
                if (chainSet.count(nei)) continue;

                int z = g.nodes[nei].atomicNumber;
                if (isPrincipalCarbon && isPrincipalGroupHeteroNeighbor(winningType, g, cNode, nei, order)) {
                    continue;
                }
                if (carbonSulfonicAcid.count(cNode) && carbonSulfonicAcid.at(cNode) == nei) continue;
                if (carbonSulfonamide.count(cNode) && carbonSulfonamide.at(cNode) == nei) continue;
                if (carbonSulfonylHalide.count(cNode) && carbonSulfonylHalide.at(cNode) == nei) continue;
                if (carbonSulfinylHalide.count(cNode) && carbonSulfinylHalide.at(cNode) == nei) continue;
                if (carbonSulfinicAcid.count(cNode) && carbonSulfinicAcid.at(cNode) == nei) continue;
                if (carbonSulfinamide.count(cNode) && carbonSulfinamide.at(cNode) == nei) continue;
                if (carbonPhosphonicAcid.count(cNode) && isPrincipalGroupHeteroNeighbor(GroupType::PHOSPHONIC_ACID, g, cNode, nei, order)) continue;
                if (carbonPhosphonicDihalide.count(cNode) && carbonPhosphonicDihalide.at(cNode) == nei) continue;
                if (carbonArsonicAcid.count(cNode) && carbonArsonicAcid.at(cNode) == nei) continue;
                if (carbonArsonicDihalide.count(cNode) && carbonArsonicDihalide.at(cNode) == nei) continue;
                if (carbonStibonicAcid.count(cNode) && carbonStibonicAcid.at(cNode) == nei) continue;
                if (carbonThiol.count(cNode) && carbonThiol.at(cNode) == nei) continue;
                if (carbonSelenol.count(cNode) && carbonSelenol.at(cNode) == nei) continue;
                if (carbonTellurol.count(cNode) && carbonTellurol.at(cNode) == nei) continue;
                if (carbonHydroperoxide.count(cNode) && carbonHydroperoxide[cNode] == nei) continue;
                if (carbonImine.count(cNode) && carbonImine[cNode] == nei) continue;
                if (carbonNitro.count(cNode) && std::find(carbonNitro[cNode].begin(), carbonNitro[cNode].end(), nei) != carbonNitro[cNode].end()) continue;
                if (carbonNitroso.count(cNode) && std::find(carbonNitroso[cNode].begin(), carbonNitroso[cNode].end(), nei) != carbonNitroso[cNode].end()) continue;
                if (carbonIsocyanate.count(cNode) && std::find(carbonIsocyanate[cNode].begin(), carbonIsocyanate[cNode].end(), nei) != carbonIsocyanate[cNode].end()) continue;
                if (carbonAzide.count(cNode) && std::find(carbonAzide.at(cNode).begin(), carbonAzide.at(cNode).end(), nei) != carbonAzide.at(cNode).end()) continue;

                if (carbonGroup.count(cNode) && winningType != carbonGroup[cNode]) {
                    if (carbonGroup[cNode] == GroupType::ACID || carbonGroup[cNode] == GroupType::ACYL_HALIDE || carbonGroup[cNode] == GroupType::ESTER) {
                        if (z == 8 || z == 9 || z == 17 || z == 35 || z == 53) continue;
                    }
                }

                auto nameDimerChalcogen = [&](int neiChalc, int cAttach, const QString &suffix) -> QString {
                    int chalcZ = g.nodes[neiChalc].atomicNumber;
                    int c2Nei = -1;
                    for (int oNei : g.nodes[neiChalc].neighbors) {
                        if (g.nodes[oNei].atomicNumber == chalcZ && oNei != cAttach) { c2Nei = oNei; break; }
                    }
                    if (c2Nei == -1 || g.nodes[c2Nei].neighbors.size() != 2 || g.nodes[c2Nei].totalH != 0) return "";
                    int alkylNei = -1;
                    for (int oNei : g.nodes[c2Nei].neighbors) {
                        if (g.nodes[oNei].atomicNumber == 6 && oNei != neiChalc) { alkylNei = oNei; break; }
                    }
                    if (alkylNei == -1) return "";
                    std::set<int> dimerForbidden = chainSet;
                    dimerForbidden.insert(neiChalc);
                    dimerForbidden.insert(c2Nei);
                    acycSubErr = false;
                    QString alkylName = nameSubstituentSubtree(alkylNei, c2Nei, dimerForbidden, acycSubCtx);
                    if (alkylName.isEmpty()) return "";
                    return wrapCompoundSuffix(alkylName, suffix);
                };

                if ((z == 8 || z == 16 || z == 34 || z == 52) && isChalcogenocyanateChalcogen(g, nei, cNode)) {
                    locantSubstituents[locant].append(chalcogenocyanatePrefixForZ(z));
                } else if (z == 16 && (thioetherSulfurs.count(nei) || sulfoxideSulfurs.count(nei) || sulfoneSulfurs.count(nei))) {
                    int alkylNei = -1;
                    for (int oNei : g.nodes[nei].neighbors) {
                        if (oNei != cNode && (thioetherSulfurs.count(nei) || g.nodes[oNei].atomicNumber == 6)) {
                            alkylNei = oNei; break;
                        }
                    }
                    if (alkylNei != -1) {
                        std::set<int> sForbidden = chainSet;
                        sForbidden.insert(nei);
                        acycSubErr = false;
                        QString alkylName;
                        if ((sulfoxideSulfurs.count(nei) || sulfoneSulfurs.count(nei)) &&
                            isTerminalSulfonylAlkylCarbon(g, alkylNei, nei)) {
                            alkylName = nameAcyclicChainParentWithSubstituents({g, {alkylNei}, {alkylNei}, {nei}, {}, GroupType::NONE, -1, mol,
                                                                               allSSSRRings, stereoByGraphId, &handledBranchStereoIds, branchBondStereo, &handledBranchBonds});
                        }
                        if (alkylName.isEmpty()) {
                            alkylName = nameSubstituentSubtree(alkylNei, nei, sForbidden, acycSubCtx);
                        }
                        if (alkylName.isEmpty()) { st.earlyResult = IupacResult{false, "", "Unrecognized or unsupported substituent."}; return false; }
                        QString sSfx = thioetherSulfurs.count(nei) ? "sulfanyl" : (sulfoxideSulfurs.count(nei) ? "sulfinyl" : "sulfonyl");
                        QString sSub = alkylName + sSfx;
                        if (sulfoxideSulfurs.count(nei) && stereoByGraphId.count(nei) && !handledBranchStereoIds.count(nei)) {
                            QString sDes = QString("(%1)-").arg(stereoByGraphId.at(nei));
                            if (alkylName.contains('-') || alkylName.contains('(') || alkylName.contains('[')) {
                                QString baseAlkyl = isEntirelyBracketEnclosed(alkylName) ? alkylName : ("(" + alkylName + ")");
                                sSub = "[" + sDes + baseAlkyl + sSfx + "]";
                            } else {
                                sSub = "[" + sDes + alkylName + sSfx + "]";
                            }
                            handledBranchStereoIds.insert(nei);
                        }
                        locantSubstituents[locant].append(sSub);
                    }
                } else if (z == 34 && (selenoxideSeleniums.count(nei) || selenoneSeleniums.count(nei))) {
                    int alkylNei = -1;
                    for (int oNei : g.nodes[nei].neighbors) {
                        if (g.nodes[oNei].atomicNumber == 6 && oNei != cNode) { alkylNei = oNei; break; }
                    }
                    if (alkylNei != -1) {
                        std::set<int> sForbidden = chainSet;
                        sForbidden.insert(nei);
                        QString alkylName = nameBranchGraph({g, alkylNei, nei, allSSSRRings, sForbidden, stereoByGraphId, &handledBranchStereoIds, mol, branchBondStereo});
                        if (alkylName.isEmpty()) { st.earlyResult = IupacResult{false, "", "Unrecognized or unsupported substituent."}; return false; }
                        alkylName += selenoxideSeleniums.count(nei) ? "seleninyl" : "selenonyl";
                        locantSubstituents[locant].append(alkylName);
                    }
                } else if (z == 52 && (telluroxideTelluriums.count(nei) || telluroneTelluriums.count(nei))) {
                    int alkylNei = -1;
                    for (int oNei : g.nodes[nei].neighbors) {
                        if (g.nodes[oNei].atomicNumber == 6 && oNei != cNode) { alkylNei = oNei; break; }
                    }
                    if (alkylNei != -1) {
                        std::set<int> sForbidden = chainSet;
                        sForbidden.insert(nei);
                        QString alkylName = nameBranchGraph({g, alkylNei, nei, allSSSRRings, sForbidden, stereoByGraphId, &handledBranchStereoIds, mol, branchBondStereo});
                        if (alkylName.isEmpty()) { st.earlyResult = IupacResult{false, "", "Unrecognized or unsupported substituent."}; return false; }
                        alkylName += telluroxideTelluriums.count(nei) ? "tellurinyl" : "telluronyl";
                        locantSubstituents[locant].append(alkylName);
                    }
                } else if (z == 16 && disulfideSulfurs.count(nei)) {
                    QString dName = nameDimerChalcogen(nei, cNode, "disulfanyl");
                    if (dName.isEmpty()) { st.earlyResult = IupacResult{false, "", "Unrecognized or unsupported substituent."}; return false; }
                    locantSubstituents[locant].append(dName);
                } else if (z == 34 && diselenideSeleniums.count(nei)) {
                    QString dName = nameDimerChalcogen(nei, cNode, "diselanyl");
                    if (dName.isEmpty()) { st.earlyResult = IupacResult{false, "", "Unrecognized or unsupported substituent."}; return false; }
                    locantSubstituents[locant].append(dName);
                } else if (z == 52 && ditellurideTelluriums.count(nei)) {
                    QString dName = nameDimerChalcogen(nei, cNode, "ditellanyl");
                    if (dName.isEmpty()) { st.earlyResult = IupacResult{false, "", "Unrecognized or unsupported substituent."}; return false; }
                    locantSubstituents[locant].append(dName);
                } else if (z == 16 && isPentafluorosulfanylSulfur(g, nei)) {
                    locantSubstituents[locant].append(QStringLiteral("(pentafluoro-lambda6-sulfanyl)"));
                } else if ((z == 9 || z == 17 || z == 35 || z == 53) &&
                           g.nodes[nei].neighbors.size() == 1 && order == 1) {
                    locantSubstituents[locant].append(halogenPrefix(z));
                } else if (z == 8 && order == 1 && etherOxygens.count(nei)) {
                    int alkylNei = -1;
                    for (int oNei : g.nodes[nei].neighbors) {
                        if (oNei != cNode) { alkylNei = oNei; break; }
                    }
                    if (alkylNei != -1) {
                        std::set<int> etherForbidden = chainSet;
                        etherForbidden.insert(nei);
                        acycSubErr = false;
                        QString alkylName = nameSubstituentSubtree(alkylNei, nei, etherForbidden, acycSubCtx);
                        if (alkylName.isEmpty()) { st.earlyResult = IupacResult{false, "", "Unrecognized or unsupported substituent."}; return false; }
                        if (alkylName.startsWith("(") && alkylName.endsWith(")")) {
                            QString inner = alkylName.mid(1, alkylName.length() - 2);
                            if (inner.endsWith("phenyl")) {
                                inner.chop(2);
                                alkylName = "(" + inner + "oxy)";
                            } else {
                                alkylName += "oxy";
                            }
                        } else if (alkylName == "methyl" || alkylName == "ethyl" || alkylName == "propyl" || alkylName == "butyl" || alkylName == "phenyl") {
                            alkylName.chop(2); alkylName += "oxy";
                        } else if (alkylName.endsWith("yl") && !alkylName.contains('(') && !alkylName.contains('[') &&
                                   !std::any_of(alkylName.begin(), alkylName.end(), [](QChar c) { return c.isDigit(); })) {
                            alkylName += "oxy";
                        } else {
                            alkylName = "(" + alkylName + ")oxy";
                        }
                        locantSubstituents[locant].append(alkylName);
                    }
                } else if (allRingSubstituentNodes.count(nei)) {
                    for (const auto &info : ringSubstituentInfos) {
                        if (info.ringNodes.count(nei) && (info.attachmentChainCarbon < 0 || info.attachmentChainCarbon == cNode)) {
                            locantSubstituents[locant].append(info.prefixName);
                            handledBranchStereoIds.insert(info.handledStereoIds.begin(), info.handledStereoIds.end());
                            handledBranchBonds.insert(info.handledBondIds.begin(), info.handledBondIds.end());
                            if (order == 2) {
                                auto bKey = std::make_pair(std::min(cNode, nei), std::max(cNode, nei));
                                auto bIt = branchBondStereo.find(bKey);
                                if (bIt != branchBondStereo.end()) {
                                    handledBranchBonds.insert(bKey);
                                    if (!stereoByGraphId.count(cNode)) {
                                        stereoByGraphId[cNode] = bIt->second;
                                    }
                                }
                            }
                            break;
                        }
                    }
                } else {
                    if (z == 8 && order == 1 && g.nodes[nei].neighbors.size() == 1 && winningType == GroupType::ALCOHOL) continue;
                    // Under an aldehyde suffix only the aldehyde =O is in the suffix; a chain ketone is "oxo".
                    if (z == 8 && order == 2 &&
                        (winningType == GroupType::KETONE || (winningType == GroupType::ALDEHYDE && isPrincipalCarbon))) continue;
                    if (z == 7 && isAzideNitrogen(nei, cNode, g)) continue;
                    if (z == 7 && order == 1 && isHydrazinylNitrogen(nei, cNode, g) &&
                        carbonGroup.count(cNode) && carbonGroup.at(cNode) == GroupType::HYDRAZIDE) {
                        { st.earlyResult = IupacResult{false, "", "Substituted amine/hydrazine substituents are not supported in this phase."}; return false; }
                    }
                    acycSubErr = false;
                    QString subName = nameSubstituentSubtree(nei, cNode, chainSet, acycSubCtx);
                    if (acycSubErr || (subName.isEmpty() && z == 7 && order == 1)) {
                        { st.earlyResult = IupacResult{false, "", "Substituted amine/hydrazine substituents are not supported in this phase."}; return false; }
                    }
                    if (subName.isEmpty()) {
                        { st.earlyResult = IupacResult{false, "", "Unrecognized or unsupported substituent."}; return false; }
                    }
                    locantSubstituents[locant].append(subName);
                }
            }
        }

        preEsterPrefix.clear();
        if (winningType == GroupType::ESTER) {
            std::vector<int> pEsters;
            for (int pc : principalCarbons) {
                if (chainSet.count(pc) && carbonGroup.count(pc) && carbonGroup[pc] == GroupType::ESTER) {
                    pEsters.push_back(pc);
                }
            }
            if (!pEsters.empty()) {
                preEsterPrefix = iupacFormatMultiEsterAlkylPrefixImpl(MultiEsterPrefixQuery{
                    pEsters, esterAlkylRoot, esterOxygen, g, allSSSRRings, indigoToGraphIdx, mol,
                    stereoByGraphId, &handledBranchStereoIds, branchBondStereo, &handledBranchBonds});
                if (preEsterPrefix.isEmpty()) {
                    { st.earlyResult = IupacResult{false, "", "Unsupported ester alkyl group."}; return false; }
                }
            }
        }

        usedNSubSection5 = false;
        preNSubSection5 = {};
        if (winningType == GroupType::AMINE || winningType == GroupType::AMIDE || winningType == GroupType::THIOAMIDE ||
            winningType == GroupType::SULFONAMIDE || winningType == GroupType::SULFINAMIDE || winningType == GroupType::HYDRAZIDE) {
            std::set<int> effectivePrincipalCarbons;
            for (int pc : principalCarbons) {
                if (chainSet.count(pc)) effectivePrincipalCarbons.insert(pc);
            }
            preNSubSection5 = iupacTryBuildPrincipalNSubPrefixImpl(PrincipalNSubQuery{
                g, effectivePrincipalCarbons, winningType, allSSSRRings, {}, mol,
                stereoByGraphId, &handledBranchStereoIds, branchBondStereo, &handledBranchBonds, ensureStereo, &graphIdToLocant});
            int subNCount = countSubstitutedPrincipalNitrogens(g, effectivePrincipalCarbons, allSSSRNodes, winningType);
            if (preNSubSection5.handled && !preNSubSection5.fragments.empty() &&
                preNSubSection5.coveredSubstitutedNitrogens == subNCount) {
                usedNSubSection5 = true;
            }
        }
        if (!usedNSubSection5) {
            std::set<int> effectiveCheckCarbons;
            for (int pc : principalCarbons) {
                if (chainSet.count(pc)) effectiveCheckCarbons.insert(pc);
            }
            auto res = checkPrincipalHeteroatomsUnsubstituted(g, effectiveCheckCarbons, winningType);
            if (res.hasError) { st.earlyResult = IupacResult{false, "", res.msg}; return false; }
        }

        if (handledBranchBonds.size() < branchBondStereo.size()) {
            { st.earlyResult = IupacResult{false, "", "Stereogenic double bonds not on the primary substituent path are not supported in this phase."}; return false; }
        }

        stereoRes = formatStereoPrefix(stereoByGraphId, graphIdToLocant, handledBranchStereoIds);
        if (!stereoRes.ok) {
            { st.earlyResult = IupacResult{false, "", stereoRes.error}; return false; }
        }

    return true;
}

} // namespace iupac_core
