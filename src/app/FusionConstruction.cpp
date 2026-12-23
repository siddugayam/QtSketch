#include "FusionConstructionInternal.h"

using namespace fusion_construction_internal;

bool hitsFr32Limitation(const ComponentTree &tree) {
    return fcHitsFr32Limitation(tree);
}

ParentScore scoreTree(const ComponentTree &tree, const Graph &g) {
    return fcScoreTree(tree, g);
}

ComponentTree decomposeComponentTree(
    const Graph &g,
    const std::vector<std::set<int>> &rings,
    const FusedRingSystemInput &input,
    int mol,
    bool allowFr32)
{
    return fcDecomposeComponentTree(g, rings, input, mol, allowFr32);
}

QStringList orderCitation(const ComponentTree &tree) {
    return fcOrderCitation(tree);
}

void applyBenzoheterocycleMerging(ComponentTree &tree, const Graph &g, int mol) {
    fcApplyBenzoheterocycleMerging(tree, g, mol);
}

QString encodeFusionDescriptor(const ComponentTree &tree, const Graph &g, int mol) {
    return fcEncodeFusionDescriptor(tree, g, mol);
}

QString constructFusionName(const ComponentTree &tree, const Graph &g, int mol) {
    return fcConstructFusionName(tree, g, mol);
}

QString nameBySkeletalReplacementFallback(
    const ComponentTree &tree,
    const Graph &g,
    const std::vector<std::set<int>> &rings,
    int mol)
{
    return fcNameBySkeletalReplacementFallback(tree, g, rings, mol);
}

QString nameByLessPreferredParentFallback(
    const Graph &g,
    const std::vector<std::set<int>> &rings,
    const FusedRingSystemInput &input,
    int mol)
{
    return fcNameByLessPreferredParentFallback(g, rings, input, mol);
}

QString nameByBridgedFusedFallback(
    const Graph &g,
    const std::vector<std::set<int>> &rings,
    const FusedRingSystemInput &input,
    int mol)
{
    return fcNameByBridgedFusedFallback(g, rings, input, mol);
}
