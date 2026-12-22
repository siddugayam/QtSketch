#include "IupacCoreInternal.h"
#include "IupacSection4Namer.h"
#include "NameAssembly.h"
#include <algorithm>

namespace iupac_core {

IupacResult iupacAssembleNaphthaleneFusion(const FusedRuntimeEnv &env, const NaphthaleneFusionQuery &q,
                                           NaphthaleneWorkState &ws) {
    const std::set<int> &ringNodeSet = ws.ringNodeSet;
    GroupType winningType = ws.winningType;
    const std::set<int> &principalCarbons = ws.principalCarbons;
    const std::set<int> &naphthRingNodes = ws.naphthRingNodes;
    std::map<std::pair<int, int>, QChar> &branchBondStereo = ws.branchBondStereo;
    NaphthaleneSignature &bestSig = ws.bestSig;
    const std::map<int, int> &graphIdToLocant = ws.graphIdToLocant;
    const std::map<int, GroupType> &carbonGroup = ws.fgc.carbonGroup;
    const std::map<int, int> &acylHalideHalogen = ws.fgc.acylHalideHalogen;
    const std::map<int, int> &esterAlkylRoot = ws.fgc.esterAlkylRoot;
    const std::map<int, int> &esterOxygen = ws.fgc.esterOxygen;
    int mol = env.mol;
    const std::map<int, int> &indigoToGraphIdx = env.indigoToGraphIdx;
    const Graph &g = env.g;
    std::map<int, QChar> &stereoByGraphId = env.stereoByGraphId;
    const std::function<void()> &ensureStereo = env.ensureStereo;
    const std::set<int> &allSSSRNodes = env.allSSSRNodes;
    const std::vector<std::set<int>> &allSSSRRings = env.allSSSRRings;
    const std::map<int, int> &phosphonicDihalideZ = env.phosphonicDihalideZ;
    const std::map<int, int> &arsonicDihalideZ = env.arsonicDihalideZ;
    const std::map<int, int> &sulfonylHalideZ = env.sulfonylHalideZ;
    const std::map<int, int> &sulfinylHalideZ = env.sulfinylHalideZ;
    bool usedNaphthNSub = false;
    NSubstituentPrefixResult preNaphthNSub;
    if (winningType == GroupType::AMINE || winningType == GroupType::AMIDE || winningType == GroupType::THIOAMIDE ||
        winningType == GroupType::SULFONAMIDE || winningType == GroupType::SULFINAMIDE || winningType == GroupType::HYDRAZIDE) {
        int subNCount = countSubstitutedPrincipalNitrogens(g, principalCarbons, ringNodeSet, winningType);
        if (subNCount > 0) {
            preNaphthNSub = iupacTryBuildPrincipalNSubPrefixImpl(PrincipalNSubQuery{g, principalCarbons, winningType, allSSSRRings, ringNodeSet, mol,
                                                                stereoByGraphId, &bestSig.handledBranchStereoIds, branchBondStereo, &bestSig.handledBranchBonds, ensureStereo, &graphIdToLocant});
            if (preNaphthNSub.handled && preNaphthNSub.coveredSubstitutedNitrogens == subNCount) {
                usedNaphthNSub = true;
            }
        }
    }
    StereoResult ezRes = iupacProcessDoubleBondStereoImpl(DoubleBondStereoQuery{mol, g, naphthRingNodes, graphIdToLocant, stereoByGraphId, branchBondStereo, false, allSSSRNodes});
    if (!ezRes.ok) {
        return {false, "", ezRes.error};
    }
    QString preNaphthEsterPrefix;
    if (winningType == GroupType::ESTER) {
        std::vector<std::pair<QString, FusedEsterTerm>> locTerms;
        for (int pc : principalCarbons) {
            if (!carbonGroup.count(pc) || carbonGroup.at(pc) != GroupType::ESTER) continue;
            int ringNei = -1;
            for (int nei : g.nodes[pc].neighbors) {
                if (ringNodeSet.count(nei)) { ringNei = nei; break; }
            }
            if (ringNei == -1 || !esterAlkylRoot.count(pc) || !esterOxygen.count(pc) ||
                !graphIdToLocant.count(ringNei)) {
                return {false, "", "Unsupported ester alkyl group."};
            }
            int alkylRoot = esterAlkylRoot.at(pc);
            int sO = esterOxygen.at(pc);
            QString alkylName = iupacNameEsterOAlkylGroupImpl(EsterOAlkylQuery{
                g, alkylRoot, sO, allSSSRRings, ringNodeSet, indigoToGraphIdx, mol,
                stereoByGraphId, &bestSig.handledBranchStereoIds, branchBondStereo, &bestSig.handledBranchBonds});
            if (alkylName.isEmpty()) {
                return {false, "", "Unsupported ester alkyl group."};
            }
            const bool isSimple = iupacIsSimpleEsterHydrocarbylGroup(g, alkylRoot, sO, allSSSRRings, alkylName);
            locTerms.push_back({QString::number(graphIdToLocant.at(ringNei)), FusedEsterTerm{ringNei, alkylName, isSimple}});
        }
        if (!locTerms.empty()) {
            const QString estPfx = iupacFormatLocantPairedEsterPrefix(locTerms);
            if (estPfx.isEmpty()) {
                return {false, "", "Unsupported ester alkyl group."};
            }
            preNaphthEsterPrefix = estPfx + " ";
        }
    }
    if (bestSig.handledBranchBonds.size() < branchBondStereo.size()) {
        return {false, "", "Stereogenic double bonds not on the primary substituent path are not supported in this phase."};
    }
    StereoResult stereoRes = formatStereoPrefix(stereoByGraphId, graphIdToLocant, bestSig.handledBranchStereoIds);
    if (!stereoRes.ok) {
        return {false, "", stereoRes.error};
    }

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

        QString pStr = joinLocantsAndSubstituent(locStrs, pName);

        PrefixGroup pg;
        pg.baseName = alphabetizationKey(pName);
        pg.formattedStr = pStr;
        pGroups.push_back(pg);
    }
    if (usedNaphthNSub) {
        for (const auto &frag : preNaphthNSub.fragments) {
            pGroups.push_back({alphabetizationKey(frag.first), frag.second});
        }
    }

    std::sort(pGroups.begin(), pGroups.end(), [](const PrefixGroup &a, const PrefixGroup &b) {
        const QString ka = a.baseName.toLower();
        const QString kb = b.baseName.toLower();
        if (ka != kb) return ka < kb;
        return a.formattedStr < b.formattedStr;
    });

    QString prefixPart;
    if (!pGroups.empty()) {
        QStringList pStrs;
        for (const auto &pg : pGroups) pStrs.append(pg.formattedStr);
        prefixPart = pStrs.join("-");
    }

    QString fullName;
    if (winningType == GroupType::NONE) {
        fullName = prefixPart + "naphthalene";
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
                if (!iupacResolveUniformHalideMapZ(principalCarbons, acylHalideHalogen, hz)) {
                    return {false, "", "Multiple principal halide groups with different halogens are not supported in this phase."};
                }
                const QString hName = iupacAcylHalideSuffixWord(hz);
                if (hName.isEmpty()) {
                    return {false, "", "Principal halide group could not be resolved on the parent ring."};
                }
                sfx = (pCount == 1) ? ("carbonyl " + hName) : ("dicarbonyl " + hName);
            }

            if (pCount == 1) {
                fullName = prefixPart + QString("naphthalene-%1-%2").arg(bestSig.principalLocants[0]).arg(sfx);
            } else {
                QStringList lStrs;
                for (int l : bestSig.principalLocants) lStrs.append(QString::number(l));
                fullName = prefixPart + QString("naphthalene-%1-%2").arg(lStrs.join(","), sfx);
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

            if (pCount == 1) {
                QString root = (!sfx.isEmpty() && isVowel(sfx[0])) ? "naphthalen" : "naphthalene";
                fullName = prefixPart + QString("%1-%2-%3").arg(root).arg(bestSig.principalLocants[0]).arg(sfx);
            } else {
                QStringList lStrs;
                for (int l : bestSig.principalLocants) lStrs.append(QString::number(l));
                fullName = prefixPart + QString("naphthalene-%1-%2").arg(lStrs.join(","), sfx);
            }
        }
    }

    if (!preNaphthEsterPrefix.isEmpty()) {
        fullName = preNaphthEsterPrefix + fullName;
    }

    if (!usedNaphthNSub) {
        auto res = checkPrincipalHeteroatomsUnsubstituted(g, principalCarbons, winningType, ringNodeSet);
        if (res.hasError) return {false, "", res.msg};
    }

    for (const auto &kv : graphIdToLocant) {
        const int gId = kv.first;
        if (gId >= 0 && gId < static_cast<int>(g.nodes.size())) {
            iupacRecordCapturedAtomLocant(mol, g.nodes[gId].indigoIdx, kv.second);
        }
    }
    for (int gId : naphthRingNodes) {
        if (graphIdToLocant.count(gId) || gId < 0 || gId >= static_cast<int>(g.nodes.size())) continue;
        bool is4a = false, is8a = false;
        for (int nei : g.nodes[gId].neighbors) {
            auto it = graphIdToLocant.find(nei);
            if (it == graphIdToLocant.end()) continue;
            if (it->second == 4 || it->second == 5) is4a = true;
            else if (it->second == 8 || it->second == 1) is8a = true;
        }
        if (is4a) iupacRecordCapturedAtomLocant(mol, g.nodes[gId].indigoIdx, QStringLiteral("4a"));
        else if (is8a) iupacRecordCapturedAtomLocant(mol, g.nodes[gId].indigoIdx, QStringLiteral("8a"));
    }
    fullName = stereoRes.prefix + fullName;
    return {true, fullName, ""};
}

IupacResult iupacNameNaphthaleneFusion(const FusedRuntimeEnv &env, const NaphthaleneFusionQuery &q) {
    NaphthaleneWorkState ws;
    iupacScoreNaphthaleneFusion(env, q, ws);
    if (ws.hasEarlyExit) return ws.earlyResult;
    return iupacAssembleNaphthaleneFusion(env, q, ws);
}

} // namespace iupac_core
