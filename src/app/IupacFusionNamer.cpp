#include "IupacFusionNamer.h"
#include "IupacFusionInternal.h"

RingSystemNameResult namePhase31BenzoFusion(
    const Graph &g,
    int mol,
    const std::map<int, int> &indigoToGraphIdx,
    int ringCount,
    const std::vector<std::set<int>> *ringSubsetOverride) {
    iupac_fusion::BenzoFusionQuery q{g, mol, indigoToGraphIdx, ringCount, ringSubsetOverride};
    return iupac_fusion::namePhase31BenzoFusionImpl(q);
}

bool formatTwoRingHeteroBaseName(
    const TwoRingHeteroResult &t2,
    const std::map<int, QString> &periphMap,
    QString &outBaseName) {
    return iupac_fusion::formatTwoRingHeteroBaseNameImpl(t2, periphMap, outBaseName);
}

void computeStereoMapsForFused(
    int mol,
    const Graph &g,
    const std::map<int, int> &indigoToGraphIdx,
    const std::set<int> &ringUnionNodes,
    std::map<int, QChar> &outStereoByGraphId,
    std::map<std::pair<int, int>, QChar> &outBondStereo,
    bool *outHasUnresolvedAbs) {
    iupac_fusion::FusionStereoQuery q{mol, g, indigoToGraphIdx, ringUnionNodes, nullptr, outHasUnresolvedAbs};
    iupac_fusion::computeStereoMapsForFusedImpl(q, outStereoByGraphId, outBondStereo);
}

TwoRingHeteroResult detectTwoRingHeteroFusion(
    const Graph &g,
    int mol,
    const std::map<int, int> &indigoToGraphIdx,
    const std::vector<std::set<int>> *ringSubsetOverride,
    bool allowOxoLactam) {
    iupac_fusion::TwoRingHeteroQuery q{g, mol, indigoToGraphIdx, ringSubsetOverride, allowOxoLactam};
    return iupac_fusion::detectTwoRingHeteroFusionImpl(q);
}

std::vector<RingSystemNameResult> nameLinearChainFusion(const FusionChainQuery &q) {
    return iupac_fusion::nameLinearChainFusionImpl(q);
}

std::vector<RingSystemNameResult> nameBranchingFusion(const FusionChainQuery &q) {
    return iupac_fusion::nameBranchingFusionImpl(q);
}
