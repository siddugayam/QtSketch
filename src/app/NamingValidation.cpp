#include "NamingValidation.h"

// Returns true if two nodes are directly connected by a bond in the graph
static bool areConnected(const Graph &g, int u, int v) {
    if (u < 0 || v < 0 || u >= static_cast<int>(g.nodes.size()) || v >= static_cast<int>(g.nodes.size())) {
        return false;
    }
    const auto &neighbors = g.nodes[u].neighbors;
    for (int n : neighbors) {
        if (n == v) {
            return true;
        }
    }
    return false;
}

bool validateRingCycle(const Graph &g, const std::vector<int> &cycle) {
    if (cycle.empty()) {
        return false;
    }
    
    // Check every element is distinct
    std::set<int> seen;
    for (int node : cycle) {
        if (seen.count(node)) {
            return false;  // Duplicate node in cycle
        }
        seen.insert(node);
    }
    
    // Check every consecutive pair (including last-to-first wraparound) is a real bond
    size_t n = cycle.size();
    for (size_t i = 0; i < n; ++i) {
        int a = cycle[i];
        int b = cycle[(i + 1) % n];
        if (!areConnected(g, a, b)) {
            return false;  // No bond between consecutive nodes
        }
    }
    
    return true;
}

static bool validateFusionBridgeheads(const Graph &g,
                                      const FusedRingSystemInput &input,
                                      int ring1,
                                      int ring2,
                                      int bhA,
                                      int bhB) {
    if (input.ringAtoms.empty()) {
        return true;
    }
    const int nAtomSets = static_cast<int>(input.ringAtoms.size());
    if (ring1 >= nAtomSets || ring2 >= nAtomSets) {
        return false;
    }
    const std::set<int> &r1 = input.ringAtoms[ring1];
    const std::set<int> &r2 = input.ringAtoms[ring2];
    if (!r1.count(bhA) || !r1.count(bhB) || !r2.count(bhA) || !r2.count(bhB)) {
        return false;
    }
    return areConnected(g, bhA, bhB);
}

static bool validateSingleFusionEdge(const Graph &g, const FusedRingSystemInput &input, const FusedRingEdge &edge) {
    const int ring1 = edge.ring1;
    const int ring2 = edge.ring2;
    const int numRings = static_cast<int>(input.ringSizes.size());
    if (ring1 < 0 || ring1 >= numRings || ring2 < 0 || ring2 >= numRings || ring1 == ring2) {
        return false;
    }
    const bool hasCycle = !input.ringDirectedCycles.empty() &&
                          ring1 < static_cast<int>(input.ringDirectedCycles.size()) &&
                          !input.ringDirectedCycles[ring1].empty();
    if (!hasCycle) {
        return edge.bondIndex.value >= 0 && edge.bondIndex.value < input.ringSizes[ring1];
    }
    const std::vector<int> &ring1Cycle = input.ringDirectedCycles[ring1];
    const int ring1Size = static_cast<int>(ring1Cycle.size());
    if (edge.bondIndex.value < 0 || edge.bondIndex.value >= ring1Size) {
        return false;
    }
    const int idx = edge.bondIndex.value;
    return validateFusionBridgeheads(g, input, ring1, ring2, ring1Cycle[idx], ring1Cycle[(idx + 1) % ring1Size]);
}

bool validateFusionInput(const Graph &g, const FusedRingSystemInput &input) {
    // Check that ringSizes is consistent
    if (input.ringSizes.empty()) {
        return input.fusions.empty() && input.closingFusions.empty();
    }

    for (int sz : input.ringSizes) {
        if (sz < 3) {
            return false;
        }
    }

    // Check that ringAtoms has the right size if it's non-empty
    if (!input.ringAtoms.empty() && input.ringAtoms.size() != input.ringSizes.size()) {
        return false;
    }

    // Check that ringDirectedCycles has the right size if it's non-empty
    if (!input.ringDirectedCycles.empty() && input.ringDirectedCycles.size() != input.ringSizes.size()) {
        return false;
    }

    for (const auto &edge : input.fusions) {
        if (!validateSingleFusionEdge(g, input, edge)) {
            return false;
        }
    }

    for (const auto &edge : input.closingFusions) {
        if (!validateSingleFusionEdge(g, input, edge)) {
            return false;
        }
    }

    return true;
}
