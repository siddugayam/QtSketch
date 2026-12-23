#include "IupacSpecialtyFunctionalNamer.h"

namespace {

bool tryNameGroup15DinuclearOxoacid(const Graph &g,
                                    int elemZ,
                                    const char *stemIc,
                                    const char *stemOus,
                                    IupacResult &outResult) {
    if (g.nodes.size() < 6 || g.nodes.size() > 9) return false;
    int countX = 0, countO = 0;
    int xIndices[2] = {-1, -1};
    int bridgingO = -1, bridgingCount = 0;
    for (size_t i = 0; i < g.nodes.size(); ++i) {
        const GraphNode &n = g.nodes[i];
        if (n.atomicNumber == elemZ) {
            if (countX < 2) xIndices[countX] = static_cast<int>(i);
            countX++;
        } else if (n.atomicNumber == 8) {
            countO++;
            if (n.neighbors.size() == 2 && n.totalH == 0 &&
                g.nodes[n.neighbors[0]].atomicNumber == elemZ &&
                g.nodes[n.neighbors[1]].atomicNumber == elemZ) {
                bridgingO = static_cast<int>(i);
                bridgingCount++;
            }
        }
    }
    if (countX != 2 || countX + countO != static_cast<int>(g.nodes.size()) || xIndices[1] < 0) return false;

    bool hasDirectXX = false;
    for (int nei : g.nodes[xIndices[0]].neighbors) {
        if (nei == xIndices[1]) { hasDirectXX = true; break; }
    }

    int doubleO[2] = {0, 0}, terminalOH[2] = {0, 0}, bridgeO[2] = {0, 0};
    for (int idx = 0; idx < 2; ++idx) {
        const int xi = xIndices[idx];
        for (size_t j = 0; j < g.nodes[xi].neighbors.size(); ++j) {
            const int nei = g.nodes[xi].neighbors[j];
            const int order = g.nodes[xi].bondOrders[j];
            const GraphNode &nn = g.nodes[nei];
            if (nn.atomicNumber == 8) {
                if (nei == bridgingO && order == 1) bridgeO[idx]++;
                else if (order == 2 && nn.neighbors.size() == 1 && nn.totalH == 0) doubleO[idx]++;
                else if (order == 1 && nn.neighbors.size() == 1 && nn.totalH > 0) terminalOH[idx]++;
                else return false;
            } else if (nn.atomicNumber != elemZ || order != 1) {
                return false;
            }
        }
    }
    if (terminalOH[0] != 2 || terminalOH[1] != 2) return false;

    if (hasDirectXX) {
        if (doubleO[0] == 1 && doubleO[1] == 1) {
            outResult = {true, QStringLiteral("hypo") + QString::fromLatin1(stemIc) + QStringLiteral(" acid"), QString()};
            return true;
        }
        if (doubleO[0] == 0 && doubleO[1] == 0) {
            outResult = {true, QStringLiteral("hypo") + QString::fromLatin1(stemOus) + QStringLiteral(" acid"), QString()};
            return true;
        }
    } else if (bridgingCount == 1 && bridgeO[0] == 1 && bridgeO[1] == 1) {
        if (doubleO[0] == 1 && doubleO[1] == 1) {
            outResult = {true, QString::fromLatin1(stemIc) + QStringLiteral(" acid"), QString()};
            return true;
        }
        if (doubleO[0] == 0 && doubleO[1] == 0) {
            outResult = {true, QString::fromLatin1(stemOus) + QStringLiteral(" acid"), QString()};
            return true;
        }
    }
    return false;
}

bool tryNameDinuclearBoronOxoacid(const Graph &g, IupacResult &outResult) {
    if (g.nodes.size() < 5 || g.nodes.size() > 7) return false;
    int countB = 0, countO = 0;
    int bIndices[2] = {-1, -1};
    int bridgingO = -1, bridgingCount = 0;
    for (size_t i = 0; i < g.nodes.size(); ++i) {
        const GraphNode &n = g.nodes[i];
        if (n.atomicNumber == 5) {
            if (countB < 2) bIndices[countB] = static_cast<int>(i);
            countB++;
        } else if (n.atomicNumber == 8) {
            countO++;
            if (n.neighbors.size() == 2 && n.totalH == 0 &&
                g.nodes[n.neighbors[0]].atomicNumber == 5 &&
                g.nodes[n.neighbors[1]].atomicNumber == 5) {
                bridgingO = static_cast<int>(i);
                bridgingCount++;
            }
        }
    }
    if (countB != 2 || countB + countO != static_cast<int>(g.nodes.size()) || bIndices[1] < 0) return false;

    bool hasDirectBB = false;
    for (int nei : g.nodes[bIndices[0]].neighbors) {
        if (nei == bIndices[1]) { hasDirectBB = true; break; }
    }

    int terminalOH[2] = {0, 0}, bridgeO[2] = {0, 0}, directB[2] = {0, 0};
    for (int idx = 0; idx < 2; ++idx) {
        const int bi = bIndices[idx];
        for (size_t j = 0; j < g.nodes[bi].neighbors.size(); ++j) {
            const int nei = g.nodes[bi].neighbors[j];
            const int order = g.nodes[bi].bondOrders[j];
            const GraphNode &nn = g.nodes[nei];
            if (nn.atomicNumber == 8) {
                if (nei == bridgingO && order == 1) bridgeO[idx]++;
                else if (order == 1 && nn.neighbors.size() == 1 && nn.totalH > 0) terminalOH[idx]++;
                else return false;
            } else if (nn.atomicNumber == 5 && order == 1) {
                directB[idx]++;
            } else {
                return false;
            }
        }
    }
    if (hasDirectBB) {
        if (terminalOH[0] == 2 && terminalOH[1] == 2 && directB[0] == 1 && directB[1] == 1) {
            outResult = {true, QStringLiteral("hypodiboric acid"), QString()};
            return true;
        }
    } else if (bridgingCount == 1) {
        if (terminalOH[0] == 2 && terminalOH[1] == 2 && bridgeO[0] == 1 && bridgeO[1] == 1) {
            outResult = {true, QStringLiteral("diboric acid"), QString()};
            return true;
        }
    }
    return false;
}

} // namespace

bool tryNameDinuclearInorganicOxoacid(const Graph &g, IupacResult &outResult) {
    if (tryNameGroup15DinuclearOxoacid(g, 15, "diphosphoric", "diphosphorous", outResult)) return true;
    if (tryNameGroup15DinuclearOxoacid(g, 33, "diarsoric", "diarsorous", outResult)) return true;
    if (tryNameDinuclearBoronOxoacid(g, outResult)) return true;
    if (tryNameGroup15DinuclearOxoacid(g, 51, "distiboric", "distiborous", outResult)) return true;
    return false;
}
