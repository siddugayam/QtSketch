#pragma once

#include "BondStereoPerception.h"
#include <map>
#include <set>
#include <vector>

namespace bond_stereo_internal {

struct CipAtomInfo {
    int indigoIdx = -1;
    int z = 0;
    int isotope = 0;
    int implicitH = 0;
    int charge = 0;
    double x = 0.0;
    double y = 0.0;
    double zCoord = 0.0;
    std::vector<int> neighbors;
    std::vector<int> bondOrders;
    int aromAvgZScaled = 0;
};

struct CipBondInfo {
    int u = -1;
    int v = -1;
    int order = 1;
    int stereo = 0;
};

struct CipMolGraph {
    std::vector<CipAtomInfo> atoms;
    std::vector<CipBondInfo> bonds;
    std::map<int, int> indigoToDense;
    std::vector<std::set<int>> smallRings;
    std::map<std::pair<int, int>, int> bondOrderMap;
    std::map<std::pair<int, int>, int> bondStereoMap;
};

struct StereoCompareOpts {
    bool useStereo = false;
    bool invertChirality = false;
    const std::map<int, QChar> *atomCip = nullptr;
    const std::map<std::pair<int, int>, QChar> *bondCip = nullptr;
};

bool extractCipMolGraph(int mol, CipMolGraph &out);
int compareLigandsCIP(
    const CipMolGraph &cg,
    int rootDense,
    int ligandA,
    int firstOrderA,
    int ligandB,
    int firstOrderB,
    const StereoCompareOpts &opts);
int bondOrderBetween(const CipMolGraph &cg, int u, int v);
void resolveSymmetric14CyclohexaneAtomCIP(
    int mol,
    const std::set<int> &absIndices,
    std::map<int, QChar> &result,
    bool postIndigoNormalize,
    const std::vector<int> &indigoFilled);

} // namespace bond_stereo_internal
