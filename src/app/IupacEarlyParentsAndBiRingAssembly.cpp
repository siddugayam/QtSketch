#include "IupacCoreInternal.h"
#include "BondStereoPerception.h"
#include "IupacSection4Namer.h"
#include "IupacSpecialtyFunctionalNamer.h"
#include "NameAssembly.h"
#include "indigo.h"
#include <QStringList>
#include <algorithm>
#include <map>
#include <set>
#include <tuple>
#include <vector>

namespace iupac_core {

StereoLazyCache::StereoLazyCache(int m, const IntIntMap &i2g)
    : mol(m), indigoToGraphIdx(i2g) {
    indigoLayout(mol);

    ensureStereoFn = [this]() {
        if (stereoComputed) return;
        stereoComputed = true;
        bool boundedRefused = false;
        for (const auto &kv : computeAtomCIP(mol, &boundedRefused)) {
            auto it = indigoToGraphIdx.find(kv.first);
            if (it != indigoToGraphIdx.end()) {
                stereoByGraphId[it->second] = kv.second;
            }
        }
        if (boundedRefused && hasUnresolvedGraphAbsCenter(mol, indigoToGraphIdx, stereoByGraphId)) {
            hasUnresolvedAbsStereo = true;
        }
    };

    computeGraphBondCIPFn = [this]() -> const std::map<std::pair<int, int>, QChar> & {
        if (bondCipComputed) return cachedBondCIP;
        bondCipComputed = true;
        const std::map<std::pair<int, int>, QChar> raw = computeIndigoBondCIP(mol);
        const std::vector<std::set<int>> smallRings = collectSmallRingIndigoSets(mol);
        for (const auto &kv : raw) {
            bool inSmallRing = false;
            for (const auto &ring : smallRings) {
                if (ring.count(kv.first.first) && ring.count(kv.first.second)) {
                    inSmallRing = true;
                    break;
                }
            }
            if (inSmallRing) continue;
            auto uIt = indigoToGraphIdx.find(kv.first.first);
            auto vIt = indigoToGraphIdx.find(kv.first.second);
            if (uIt == indigoToGraphIdx.end() || vIt == indigoToGraphIdx.end()) continue;
            cachedBondCIP[{std::min(uIt->second, vIt->second), std::max(uIt->second, vIt->second)}] = kv.second;
        }
        return cachedBondCIP;
    };
}

std::vector<std::set<int>> iupacCollectLocalSSSRRings(int mol, const IntIntMap &indigoToGraphIdx) {
    std::vector<std::set<int>> rings;
    int sssrIt = indigoIterateSSSR(mol);
    if (sssrIt >= 0) {
        int subMol = 0;
        while ((subMol = indigoNext(sssrIt)) != 0) {
            std::set<int> rNodes;
            int rIt = indigoIterateAtoms(subMol);
            if (rIt >= 0) {
                int ah = 0;
                while ((ah = indigoNext(rIt)) != 0) {
                    auto it = indigoToGraphIdx.find(indigoIndex(ah));
                    if (it != indigoToGraphIdx.end()) rNodes.insert(it->second);
                    indigoFree(ah);
                }
                indigoFree(rIt);
            }
            rings.push_back(std::move(rNodes));
            indigoFree(subMol);
        }
        indigoFree(sssrIt);
    }
    return rings;
}

std::optional<IupacResult> iupacTryEarlyAndSection4Parents(int mol, int ringCount, const Graph &g,
                                                           StereoLazyCache &stereoCache) {
    {
        const bool stereoPresent = molHasStereoOrCisTrans(mol);
        const std::vector<std::set<int>> localRingsEarly = (ringCount > 0)
            ? iupacCollectLocalSSSRRings(mol, stereoCache.indigoToGraphIdx)
            : std::vector<std::set<int>>{};
        IupacResult heteroRes;
        if (tryNameEarlyHeteroFunctionalParent(HeteroParentInput{g, mol, ringCount, stereoPresent, localRingsEarly}, heteroRes)) {
            return heteroRes;
        }
    }

    if (!molHasStereoOrCisTrans(mol)) {
        std::vector<std::set<int>> localRingsSpec = (ringCount > 0)
            ? iupacCollectLocalSSSRRings(mol, stereoCache.indigoToGraphIdx)
            : std::vector<std::set<int>>{};
        SpecialtyNamerContext specCtx{
            g, mol, localRingsSpec,
            [&](int rIdx, int pIdx, const std::set<int> &forb) -> QString {
                QString res = nameBranchGraph({g, rIdx, pIdx, localRingsSpec, forb, {}, nullptr, mol});
                if (res.isEmpty()) {
                    ChalcogenOxidationSets subChalc = classifyChalcogenOxidationStates(g);
                    std::map<int, int> subSulf, subSulfin;
                    populateCarbonSulfonamides(g, subSulf, subSulfin, localRingsSpec);
                    std::map<int, QChar> emptyStereo;
                    std::function<void()> noEnsure;
                    SubstituentContext subCtx{
                        g, mol, localRingsSpec, subChalc, subSulf, subSulfin,
                        emptyStereo, noEnsure, nullptr, nullptr, nullptr, nullptr, nullptr, false
                    };
                    res = nameSubstituentSubtree(rIdx, pIdx, forb, subCtx);
                }
                return res;
            }
        };
        IupacResult specRes;
        if (tryNameSpecialtyFunctionalParent(specCtx, specRes)) {
            return specRes;
        }
    }

    for (const auto &nd : g.nodes) {
        if (nd.atomicNumber == 32 || nd.atomicNumber == 50) {
            return IupacResult{false, "", QString("Unsupported element (Z=%1) for Phase 1.").arg(nd.atomicNumber)};
        }
    }
    for (const auto &cn : g.nodes) {
        if (cn.atomicNumber != 6) continue;
        int dblNCount = 0;
        for (size_t k = 0; k < cn.neighbors.size(); ++k) {
            if (cn.bondOrders[k] == 2 && g.nodes[cn.neighbors[k]].atomicNumber == 7) dblNCount++;
        }
        if (dblNCount >= 2) {
            return IupacResult{false, "", "Ketenes, carbon dioxide/disulfide analogues, and other unsupported cumulated double-bond systems are not supported in this phase."};
        }
    }

    IupacResult oxoRes;
    if (tryNameDinuclearInorganicOxoacid(g, oxoRes)) return oxoRes;

    const Section4Env s4Env{
        g, mol, ringCount, stereoCache.indigoToGraphIdx,
        stereoCache.ensureStereoFn, stereoCache.stereoByGraphId, stereoCache.computeGraphBondCIPFn
    };
    IupacResult s4Res;
    if (tryNameSection4FunctionalParent(s4Env, s4Res)) {
        if (s4Res.success && stereoCache.hasUnresolvedAbsStereo) {
            return IupacResult{false, "", "Stereochemistry in this structure is not supported for naming yet."};
        }
        return s4Res;
    }

    return std::nullopt;
}

std::optional<IupacResult> iupacTryNameSymmetricTwoRingAssembly(int mol, int ringCount, const Graph &g,
                                                                const HeteroClassificationState &het) {
    // Step aside whenever a senior principal group is present so the normal
    // suffix-based parent pipeline handles it.
    if (ringCount != 2 || het.allSSSRRings.size() != 2 || hasSeniorPrincipalGroup(g)) {
        return std::nullopt;
    }
    const std::set<int> &ring1Nodes = het.allSSSRRings[0];
    const std::set<int> &ring2Nodes = het.allSSSRRings[1];
    if (ring1Nodes.size() != ring2Nodes.size() || ring1Nodes.size() < 3 || ring1Nodes.size() > 10) {
        return std::nullopt;
    }
    for (int n : ring1Nodes) {
        if (ring2Nodes.count(n)) return std::nullopt;
    }

    int attach1 = -1, attach2 = -1;
    int interBondOrder = 0;
    int interRingBondCount = 0;
    for (int n1 : ring1Nodes) {
        for (size_t j = 0; j < g.nodes[n1].neighbors.size(); ++j) {
            int nei = g.nodes[n1].neighbors[j];
            if (ring2Nodes.count(nei)) {
                interRingBondCount++;
                int bo = g.nodes[n1].bondOrders[j];
                if (bo == 1 || bo == 2) {
                    attach1 = n1;
                    attach2 = nei;
                    interBondOrder = bo;
                }
            }
        }
    }
    if (interRingBondCount != 1 || attach1 == -1 || (interBondOrder != 1 && interBondOrder != 2)) {
        return std::nullopt;
    }

    RingAssemblyAnalysis analysis1 = computeRingAssemblyCandidates({
        g, ring1Nodes, attach1, attach2, het.allSSSRRings, het.carbonSulfonamide, het.carbonSulfinamide, mol});
    RingAssemblyAnalysis analysis2 = computeRingAssemblyCandidates({
        g, ring2Nodes, attach2, attach1, het.allSSSRRings, het.carbonSulfonamide, het.carbonSulfinamide, mol});
    if (analysis1.outErr || analysis2.outErr) {
        return IupacResult{false, "", "N-substituted amino ring substituents are not supported"};
    }

    const bool smallSizeOk = (ring1Nodes.size() == 5 || ring1Nodes.size() == 6) ||
                             (analysis1.rType == RingType::CYCLOALKANE);
    const bool doubleBondTypeOk = (interBondOrder == 1) ||
                                  (analysis1.rType == RingType::CYCLOALKANE ||
                                   analysis1.rType == RingType::PIPERIDINE ||
                                   analysis1.rType == RingType::PYRROLIDINE ||
                                   analysis1.rType == RingType::PIPERAZINE);
    if (!analysis1.ok || !analysis2.ok || !smallSizeOk || !doubleBondTypeOk ||
        analysis1.rType != analysis2.rType) {
        return std::nullopt;
    }

    const bool phenylLike = (analysis1.rType == RingType::BENZENE);
    const bool cyclohexylLike = (analysis1.rType == RingType::CYCLOALKANE && ring1Nodes.size() == 6);

    struct AssemblyChoice {
        int attach0;
        int attach1v;
        QString parentName;
        std::vector<std::tuple<QString, int, int>> subs;
    };
    std::vector<AssemblyChoice> choices;
    for (const auto &ca : analysis1.candidates) {
        for (const auto &cb : analysis2.candidates) {
            if (ca.bareParentName.isEmpty() || ca.bareParentName != cb.bareParentName) continue;
            AssemblyChoice c1{ca.attachLocant, cb.attachLocant, ca.bareParentName, {}};
            for (const auto &s : ca.substituents) c1.subs.push_back({s.name, s.locant, 0});
            for (const auto &s : cb.substituents) c1.subs.push_back({s.name, s.locant, 1});
            choices.push_back(std::move(c1));

            AssemblyChoice c2{cb.attachLocant, ca.attachLocant, cb.bareParentName, {}};
            for (const auto &s : cb.substituents) c2.subs.push_back({s.name, s.locant, 0});
            for (const auto &s : ca.substituents) c2.subs.push_back({s.name, s.locant, 1});
            choices.push_back(std::move(c2));
        }
    }

    auto key2 = [](const AssemblyChoice &c) {
        std::vector<std::pair<int, int>> v;
        for (const auto &s : c.subs) v.push_back({std::get<1>(s), std::get<2>(s)});
        std::sort(v.begin(), v.end());
        return v;
    };
    auto key3 = [](const AssemblyChoice &c) {
        std::vector<std::pair<QString, std::pair<int, int>>> named;
        for (const auto &s : c.subs) {
            named.push_back({alphabetizationKey(std::get<0>(s)).toLower(), {std::get<1>(s), std::get<2>(s)}});
        }
        std::sort(named.begin(), named.end(), [](const auto &x, const auto &y) { return x.first < y.first; });
        std::vector<std::pair<int, int>> locs;
        for (const auto &p : named) locs.push_back(p.second);
        return locs;
    };

    const AssemblyChoice *best = nullptr;
    for (const auto &c : choices) {
        if (!best) { best = &c; continue; }
        if (c.attach0 != best->attach0) { if (c.attach0 < best->attach0) best = &c; continue; }
        if (c.attach1v != best->attach1v) { if (c.attach1v < best->attach1v) best = &c; continue; }
        auto k2c = key2(c), k2b = key2(*best);
        if (k2c != k2b) { if (k2c < k2b) best = &c; continue; }
        auto k3c = key3(c), k3b = key3(*best);
        if (k3c != k3b) { if (k3c < k3b) best = &c; continue; }
        if (c.parentName < best->parentName) best = &c;
    }
    if (!best) return std::nullopt;
    const QString &parentName = best->parentName;

    QString biBlock;
    if (interBondOrder == 2) {
        if (analysis1.rType == RingType::CYCLOALKANE && parentName.endsWith("ane")) {
            QString stem = parentName.left(parentName.length() - 3);
            biBlock = QString("%1,%2'-bi(%3ylidene)").arg(best->attach0).arg(best->attach1v).arg(stem);
        } else if (best->attach0 == best->attach1v) {
            QString stem = parentName.endsWith("e") ? parentName.left(parentName.length() - 1) : parentName;
            biBlock = QString("%1,%2'-bi(%3-%4-ylidene)").arg(best->attach0).arg(best->attach1v).arg(stem).arg(best->attach0);
        }
    } else {
        if (phenylLike) biBlock = "biphenyl";
        else if (cyclohexylLike) biBlock = "bicyclohexyl";
        else if (analysis1.rType == RingType::CYCLOALKANE && ring1Nodes.size() != 5 && ring1Nodes.size() != 6)
            biBlock = QString("%1,%2'-bi(%3)").arg(best->attach0).arg(best->attach1v).arg(parentName);
        else biBlock = QString("%1,%2'-bi%3").arg(best->attach0).arg(best->attach1v).arg(parentName);
    }
    if (biBlock.isEmpty()) return std::nullopt;

    std::map<QString, std::vector<std::pair<int, int>>> grouped;
    for (const auto &s : best->subs) grouped[std::get<0>(s)].push_back({std::get<1>(s), std::get<2>(s)});
    std::vector<QString> names;
    for (const auto &kv : grouped) names.push_back(kv.first);
    std::sort(names.begin(), names.end(), [](const QString &a, const QString &b) {
        const QString ka = alphabetizationKey(a).toLower();
        const QString kb = alphabetizationKey(b).toLower();
        return ka != kb ? ka < kb : a < b;
    });

    QStringList parts;
    for (const auto &name : names) {
        auto locs = grouped[name];
        std::sort(locs.begin(), locs.end());
        QStringList locStrs;
        for (const auto &lp : locs) locStrs.append(QString::number(lp.first) + (lp.second == 1 ? "'" : ""));
        parts.append(locStrs.join(",") + "-" + formatMultipliedComplexOrSimpleSubstituent(static_cast<int>(locs.size()), name));
    }
    const QString subPrefix = parts.join("-");
    const QString sep = (!biBlock.isEmpty() && biBlock[0].isDigit()) ? "-" : "";
    const QString finalName = subPrefix.isEmpty() ? biBlock : (subPrefix + sep + biBlock);
    return IupacResult{true, finalName, ""};
}

} // namespace iupac_core
