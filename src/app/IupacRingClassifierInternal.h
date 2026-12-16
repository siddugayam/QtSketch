#pragma once

#include "IupacRingClassifier.h"

namespace ring_classifier_internal {

struct SmallHeteroClassifyCtx {
    const Graph &g;
    const std::vector<int> &ringHeteroNodes;
    int ringSize;
    const std::vector<int> &ringCycle;
    bool heteroAromatic;
    bool allSingleInRing;
    const MonocyclicHeteroOptions &opts;
};

bool isValidSevenMemberMancudeHeterocycle(
    const Graph &g,
    const std::vector<int> &ringCycle,
    int heteroNode);

bool classifySevenMemberSingleHeteroMancude(
    const Graph &g,
    const std::vector<int> &ringCycle,
    int heteroNode,
    RingType &outType,
    QString &outNameRoot);

bool classifySaturatedSmallHeteroRing(
    const SmallHeteroClassifyCtx &ctx,
    RingType &outType,
    QString &outNameRoot);

bool classifySmallAndMediumHeteroRing(
    const SmallHeteroClassifyCtx &ctx,
    RingType &outType,
    QString &outNameRoot,
    QString &outErrorMsg);

} // namespace ring_classifier_internal
