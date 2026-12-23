#include "FusedRingOrientation.h"
#include "FusedSystemTopology.h"
#include <queue>
#include <map>
#include <set>
#include <cmath>
#include <algorithm>

namespace {
constexpr double PI = 3.14159265358979323846;

// Apothem (center-to-edge-midpoint distance) of a regular N-gon with side
// length 1. Circumradius isn't needed -- only apothem-sum placement is used.
double apothem(int ringSize) {
    return 1.0 / (2.0 * std::tan(PI / ringSize));
}

// The absolute angle (radians, standard math convention: 0 = +x axis,
// counterclockwise positive) of the midpoint of a ring's bondIndex-th edge,
// given the ring's own absolute rotation (the angle its own vertex 0 sits
// at). Edge k's midpoint sits exactly between vertex k and vertex k+1, each
// vertex spaced 2*PI/ringSize apart.
double edgeMidpointAngle(double ringRotation, int ringSize, CycleEdgeIndex bondIndex) {
    double vertexSpacing = 2.0 * PI / ringSize;
    return ringRotation + (bondIndex.value + 0.5) * vertexSpacing;
}
}  // namespace

struct PlacedRing {
    double x = 0.0, y = 0.0;
    double rotation = 0.0;  // absolute angle of this ring's own vertex 0
    bool placed = false;
};

struct ScoreTuple {
    int maxRow;
    double ur;
    double inv_ll; 
    double above;
    
    bool operator<(const ScoreTuple& o) const {
        if (maxRow != o.maxRow) return maxRow < o.maxRow;
        if (ur != o.ur) return ur < o.ur;
        if (inv_ll != o.inv_ll) return inv_ll < o.inv_ll;
        return above < o.above;
    }
};

std::vector<FusedRingOrientationResult> computeAllPreferredOrientations(const FusedRingSystemInput &input) {
    FusedRingOrientationResult res;
    if (!input.error.empty()) {
        res.success = false;
        res.error = input.error;
        return {res};
    }
    if (input.ringSizes.empty()) {
        res.success = true;
        return {res};
    }

    // If full ring atoms are available, verify single perimeter component (reject bridged/cage)
    if (!input.ringAtoms.empty()) {
        std::vector<GraphBond> bonds;
        if (!input.ringDirectedCycles.empty()) {
            std::set<std::pair<int, int>> seenBonds;
            for (const auto &cyc : input.ringDirectedCycles) {
                for (size_t i = 0; i < cyc.size(); ++i) {
                    int u = cyc[i];
                    int v = cyc[(i + 1) % cyc.size()];
                    if (u > v) std::swap(u, v);
                    if (seenBonds.insert({u, v}).second) {
                        bonds.push_back({u, v, 1});
                    }
                }
            }
        }
        if (!bonds.empty()) {
            FusedSystemTopology topo(input.ringAtoms, bonds);
            if (!topo.hasSinglePerimeterComponent()) {
                res.success = false;
                res.error = "Bridged or non-planar ring systems without a single perimeter are not supported.";
                return {res};
            }
        }
    }

    int num_rings = static_cast<int>(input.ringSizes.size());

    // adj[ring] = list of (neighborRing, bondIndexWithinRing, isOutgoing)
    // -- isOutgoing true means THIS ring's bondIndex is the one recorded in
    // input.fusions (ring1==this ring); bondIndex is ONLY valid in ring1.
    struct AdjEntry { int neighbor; CycleEdgeIndex bondIndex; bool isOutgoing; };
    std::vector<std::vector<AdjEntry>> adj(num_rings);
    for (const auto &edge : input.fusions) {
        if (edge.ring1 >= 0 && edge.ring1 < num_rings && edge.ring2 >= 0 && edge.ring2 < num_rings) {
            adj[edge.ring1].push_back({edge.ring2, edge.bondIndex, true});
            adj[edge.ring2].push_back({edge.ring1, edge.bondIndex, false});
        }
    }
    for (const auto &edge : input.closingFusions) {
        if (edge.ring1 >= 0 && edge.ring1 < num_rings && edge.ring2 >= 0 && edge.ring2 < num_rings) {
            adj[edge.ring1].push_back({edge.ring2, edge.bondIndex, true});
            adj[edge.ring2].push_back({edge.ring1, edge.bondIndex, false});
        }
    }

    std::vector<int> inDegree(num_rings, 0);
    for (const auto &edge : input.fusions) {
        if (edge.ring2 >= 0 && edge.ring2 < num_rings) {
            inDegree[edge.ring2]++;
        }
    }
    int rootRing = 0;
    for (int i = 0; i < num_rings; ++i) {
        if (inDegree[i] == 0) {
            rootRing = i;
            break;
        }
    }

    std::vector<PlacedRing> placed(num_rings);
    placed[rootRing] = {0.0, 0.0, 0.0, true};

    std::queue<int> q;
    q.push(rootRing);
    int visited_count = 1;

    while (!q.empty()) {
        int u = q.front();
        q.pop();
        for (const auto &nbr : adj[u]) {
            // bondIndex is only defined for ring1 (isOutgoing == true)
            if (!nbr.isOutgoing) continue;
            int v = nbr.neighbor;
            if (placed[v].placed) continue;

            double edgeAngle = edgeMidpointAngle(placed[u].rotation, input.ringSizes[u], nbr.bondIndex);
            double dist = apothem(input.ringSizes[u]) + apothem(input.ringSizes[v]);
            double vx = placed[u].x + dist * std::cos(edgeAngle);
            double vy = placed[u].y + dist * std::sin(edgeAngle);
            double vRotation = edgeAngle + PI - 0.5 * (2.0 * PI / input.ringSizes[v]);
            placed[v] = {vx, vy, vRotation, true};
            visited_count++;
            q.push(v);
        }
    }

    if (visited_count != num_rings) {
        res.success = false;
        res.error = "Disconnected ring system";
        return {res};
    }

    // Validate ALL fusions (including closure edges) for geometric consistency
    auto checkFusionGeom = [&](const std::vector<FusedRingEdge> &edges) -> bool {
        for (const auto &edge : edges) {
            int r1 = edge.ring1;
            int r2 = edge.ring2;
            if (r1 < 0 || r1 >= num_rings || r2 < 0 || r2 >= num_rings) continue;
            double edgeAngle = edgeMidpointAngle(placed[r1].rotation, input.ringSizes[r1], edge.bondIndex);
            double dist = apothem(input.ringSizes[r1]) + apothem(input.ringSizes[r2]);
            double exp_x = placed[r1].x + dist * std::cos(edgeAngle);
            double exp_y = placed[r1].y + dist * std::sin(edgeAngle);
            double dx = placed[r2].x - exp_x;
            double dy = placed[r2].y - exp_y;
            if (dx * dx + dy * dy > 0.25) {
                return false;
            }
        }
        return true;
    };

    if (!checkFusionGeom(input.fusions) || !checkFusionGeom(input.closingFusions)) {
        res.success = false;
        res.error = "Geometric contradiction: Impossible cyclic fusion closure (mismatched ring sizes or distorted geometry)";
        return {res};
    }

    for (int i = 0; i < num_rings; i++) {
        for (int j = i + 1; j < num_rings; j++) {
            double dx = placed[i].x - placed[j].x;
            double dy = placed[i].y - placed[j].y;
            double distSq = dx * dx + dy * dy;
            double minExpectedDist = std::min(apothem(input.ringSizes[i]), apothem(input.ringSizes[j])) * 0.5;
            if (distSq < minExpectedDist * minExpectedDist) {
                res.success = false;
                res.error = "Geometric contradiction: Rings overlap";
                return {res};
            }
        }
    }

    // Candidate orientations: for each real fusion bond, the rotation that
    // aligns that bond's direction with the horizontal axis, times 2 for a
    // reflection (flip y), times 2 more for a 180-degree rotation -- a small,
    // chemically-meaningful candidate set (not continuous/arbitrary rotation
    // search), generalizing the old code's 12 discrete hex symmetries.
    bool hasSevenPlusRing = false;
    for (int s : input.ringSizes) {
        if (s >= 7) { hasSevenPlusRing = true; break; }
    }
    bool hasLinearFiveCenter3 = false;
    if (num_rings == 3 && input.closingFusions.empty()) {
        for (int k = 0; k < num_rings; ++k) {
            if (input.ringSizes[k] != 5 || adj[k].size() != 2) continue;
            int ni = adj[k][0].neighbor;
            int nj = adj[k][1].neighbor;
            if (ni == nj) continue;
            double v1x = placed[ni].x - placed[k].x, v1y = placed[ni].y - placed[k].y;
            double v2x = placed[nj].x - placed[k].x, v2y = placed[nj].y - placed[k].y;
            double len1 = std::hypot(v1x, v1y), len2 = std::hypot(v2x, v2y);
            if (len1 > 1e-6 && len2 > 1e-6 &&
                (v1x * v2x + v1y * v2y) < -0.70710678 * len1 * len2) {
                hasLinearFiveCenter3 = true;
                break;
            }
        }
    }
    const double rowTol = ((hasSevenPlusRing && num_rings >= 4) || hasLinearFiveCenter3) ? 0.50 : 0.10;

    std::vector<double> candidateRotations;
    auto addRotations = [&](const std::vector<FusedRingEdge> &edges) {
        for (const auto &edge : edges) {
            if (edge.ring1 >= 0 && edge.ring1 < num_rings) {
                double a = edgeMidpointAngle(placed[edge.ring1].rotation, input.ringSizes[edge.ring1], edge.bondIndex);
                candidateRotations.push_back(-a);
                candidateRotations.push_back(-a + PI);
            }
        }
    };
    addRotations(input.fusions);
    addRotations(input.closingFusions);
    if ((hasSevenPlusRing && num_rings >= 4) || hasLinearFiveCenter3) {
        for (int k = 0; k < num_rings; ++k) {
            if ((input.ringSizes[k] < 7 && !(hasLinearFiveCenter3 && input.ringSizes[k] == 5)) ||
                adj[k].size() < 2) continue;
            for (size_t a = 0; a < adj[k].size(); ++a) {
                for (size_t b = a + 1; b < adj[k].size(); ++b) {
                    int ni = adj[k][a].neighbor;
                    int nj = adj[k][b].neighbor;
                    if (ni == nj) continue;
                    double v1x = placed[ni].x - placed[k].x, v1y = placed[ni].y - placed[k].y;
                    double v2x = placed[nj].x - placed[k].x, v2y = placed[nj].y - placed[k].y;
                    double len1 = std::hypot(v1x, v1y), len2 = std::hypot(v2x, v2y);
                    if (len1 > 1e-6 && len2 > 1e-6 &&
                        (v1x * v2x + v1y * v2y) < -0.70710678 * len1 * len2) {
                        double axis = std::atan2(placed[nj].y - placed[ni].y, placed[nj].x - placed[ni].x);
                        candidateRotations.push_back(-axis);
                        candidateRotations.push_back(-axis + PI);
                    }
                }
            }
        }
    }
    if (candidateRotations.empty()) candidateRotations.push_back(0.0);

    struct CandidateResult {
        ScoreTuple score;
        std::vector<std::pair<double,double>> pos;
        std::vector<double> rotation;
        bool reflected;
        std::vector<bool> inMainRow;
    };
    std::vector<CandidateResult> allCandidates;

    for (double rot : candidateRotations) {
        for (int reflect = 0; reflect < 2; ++reflect) {
            std::vector<std::pair<double,double>> cur_pos(num_rings);
            std::vector<double> cur_rotation(num_rings);
            for (int i = 0; i < num_rings; i++) {
                double x = placed[i].x * std::cos(rot) - placed[i].y * std::sin(rot);
                double y = placed[i].x * std::sin(rot) + placed[i].y * std::cos(rot);
                if (reflect) y = -y;
                cur_pos[i] = {x, y};
                cur_rotation[i] = reflect ? (-placed[i].rotation - rot) : (placed[i].rotation + rot);
            }

            // Slide a rowTol window over heights so both reflections find the largest row.
            std::vector<int> idxByY(num_rings);
            for (int i = 0; i < num_rings; ++i) idxByY[i] = i;
            std::sort(idxByY.begin(), idxByY.end(), [&](int a, int b) {
                if (cur_pos[a].second != cur_pos[b].second) return cur_pos[a].second < cur_pos[b].second;
                return cur_pos[a].first < cur_pos[b].first;
            });

            int max_block_size = 0;
            double best_spread = 1e18;
            std::vector<bool> in_main_row(num_rings, false);
            size_t rIdx = 0;
            for (size_t lIdx = 0; lIdx < idxByY.size(); ++lIdx) {
                if (rIdx < lIdx) rIdx = lIdx;
                while (rIdx < idxByY.size() &&
                       (cur_pos[idxByY[rIdx]].second - cur_pos[idxByY[lIdx]].second) < rowTol) {
                    ++rIdx;
                }
                std::vector<bool> inWin(num_rings, false);
                for (size_t k = lIdx; k < rIdx; ++k) inWin[idxByY[k]] = true;
                std::vector<bool> visWin(num_rings, false);
                for (size_t k = lIdx; k < rIdx; ++k) {
                    const int seed = idxByY[k];
                    if (visWin[seed]) continue;
                    std::vector<int> comp = {seed};
                    visWin[seed] = true;
                    double minY = cur_pos[seed].second, maxY = minY;
                    for (size_t qi = 0; qi < comp.size(); ++qi) {
                        for (const auto &nbr : adj[comp[qi]]) {
                            if (inWin[nbr.neighbor] && !visWin[nbr.neighbor]) {
                                visWin[nbr.neighbor] = true;
                                comp.push_back(nbr.neighbor);
                                minY = std::min(minY, cur_pos[nbr.neighbor].second);
                                maxY = std::max(maxY, cur_pos[nbr.neighbor].second);
                            }
                        }
                    }
                    const int blockSize = static_cast<int>(comp.size());
                    const double spread = maxY - minY;
                    if (blockSize > max_block_size ||
                        (blockSize == max_block_size && spread + 1e-12 < best_spread)) {
                        max_block_size = blockSize;
                        best_spread = spread;
                        std::fill(in_main_row.begin(), in_main_row.end(), false);
                        for (int ri : comp) in_main_row[ri] = true;
                    }
                }
            }

            double y_sum = 0.0;
            std::vector<std::pair<double, int>> rowRings;
            rowRings.reserve(static_cast<size_t>(std::max(0, max_block_size)));
            for (int ri = 0; ri < num_rings; ++ri) {
                if (!in_main_row[ri]) continue;
                y_sum += cur_pos[ri].second;
                rowRings.push_back({cur_pos[ri].first, ri});
            }
            const double y_main = (max_block_size > 0) ? (y_sum / max_block_size) : 0.0;
            double x_mid = 0.0;
            int midL = -1, midR = -1;
            auto ringsAdj = [&](int rA, int rB) {
                return std::any_of(adj[rA].begin(), adj[rA].end(),
                                   [rB](const AdjEntry &e) { return e.neighbor == rB; });
            };
            if (!rowRings.empty()) {
                std::sort(rowRings.begin(), rowRings.end());
                const size_t mid = rowRings.size() / 2;
                if (rowRings.size() % 2 == 1) {
                    x_mid = rowRings[mid].first;
                } else {
                    midL = rowRings[mid - 1].second;
                    midR = rowRings[mid].second;
                    const double xL = rowRings[mid - 1].first, xR = rowRings[mid].first;
                    const double aL = apothem(input.ringSizes[midL]);
                    const double aR = apothem(input.ringSizes[midR]);
                    x_mid = (aL + aR > 0.0) ? (xL + aL * (xR - xL) / (aL + aR)) : (0.5 * (xL + xR));
                }
            }
            const bool midPairBonded = (midL >= 0 && midR >= 0 && ringsAdj(midL, midR));

            double ur = 0, ll = 0, above = 0;
            for (int i = 0; i < num_rings; i++) {
                double y_rel = cur_pos[i].second - y_main;
                double x_rel = cur_pos[i].first - x_mid;
                bool bisect_h = (std::abs(y_rel) <= rowTol);
                bool above_axis = !bisect_h && (y_rel > 0.0);
                bool below_axis = !bisect_h && (y_rel < 0.0);
                // Per IUPAC P-25.3.2.3.1 / P-25.3.2.3.3(b), a ring peri-fused to both
                // middle rings across their central vertical bond is bisected by the vertical axis.
                const bool periBisected = !bisect_h && midPairBonded && ringsAdj(i, midL) && ringsAdj(i, midR);
                bool bisect_v = periBisected || (std::abs(x_rel) <= 0.1);
                bool right_axis = !bisect_v && (x_rel > 0.1);
                bool left_axis = !bisect_v && (x_rel < -0.1);

                if (above_axis && right_axis) ur += 1.0;
                else if (bisect_h && right_axis) ur += 0.5;
                else if (above_axis && bisect_v) ur += 0.5;
                else if (bisect_h && bisect_v) ur += 0.25;

                if (below_axis && left_axis) ll += 1.0;
                else if (bisect_h && left_axis) ll += 0.5;
                else if (below_axis && bisect_v) ll += 0.5;
                else if (bisect_h && bisect_v) ll += 0.25;

                if (above_axis) above += 1.0;
                else if (bisect_h) above += 0.5;
            }

            ScoreTuple cand_score = {max_block_size, ur, -ll, above};
            allCandidates.push_back({cand_score, cur_pos, cur_rotation, reflect != 0, std::move(in_main_row)});
        }
    }

    ScoreTuple best_score = {-1, -1e9, -1e9, -1e9};
    for (const auto &c : allCandidates) {
        if (best_score < c.score) best_score = c.score;
    }

    auto scoreTies = [](const ScoreTuple &a, const ScoreTuple &b) {
        const double eps = 1e-6;
        return a.maxRow == b.maxRow && std::abs(a.ur - b.ur) < eps &&
               std::abs(a.inv_ll - b.inv_ll) < eps && std::abs(a.above - b.above) < eps;
    };

    std::vector<FusedRingOrientationResult> results;
    for (const auto &c : allCandidates) {
        if (!scoreTies(c.score, best_score)) continue;

        FusedRingOrientationResult r;
        r.success = true;
        r.ringsInHorizontalRow = best_score.maxRow;
        r.ringsInUpperRightQuadrant = best_score.ur;
        r.ringsInLowerLeftQuadrant = -best_score.inv_ll;
        r.ringsAboveHorizontalRow = best_score.above;

        std::vector<int> non_main_rings;
        std::vector<int> row_bucket(num_rings, 0);
        for (int i = 0; i < num_rings; ++i) {
            if (!c.inMainRow[i]) {
                non_main_rings.push_back(i);
            }
        }
        std::sort(non_main_rings.begin(), non_main_rings.end(), [&](int a, int b) {
            if (c.pos[a].second != c.pos[b].second) return c.pos[a].second > c.pos[b].second;
            return a < b;
        });
        int current_bucket = 1;
        double bucket_anchor_y = 0.0;
        for (size_t idx = 0; idx < non_main_rings.size(); ++idx) {
            int ri = non_main_rings[idx];
            double y = c.pos[ri].second;
            if (idx == 0) {
                bucket_anchor_y = y;
            } else if (std::abs(y - bucket_anchor_y) > rowTol) {
                ++current_bucket;
                bucket_anchor_y = y;
            }
            row_bucket[ri] = current_bucket;
        }

        std::vector<int> sorted_rings(num_rings);
        for (int i = 0; i < num_rings; i++) sorted_rings[i] = i;
        std::sort(sorted_rings.begin(), sorted_rings.end(), [&](int a, int b) {
            if (row_bucket[a] != row_bucket[b]) return row_bucket[a] < row_bucket[b];
            double xA = c.pos[a].first, xB = c.pos[b].first;
            if (xA != xB) return xA < xB;
            return a < b;
        });

        r.ringOrder = sorted_rings;
        r.ringPos = c.pos;
        r.ringRotation = c.rotation;
        r.reflected = c.reflected;
        results.push_back(r);
    }
    return results;
}

FusedRingOrientationResult computePreferredOrientation(const FusedRingSystemInput &input) {
    std::vector<FusedRingOrientationResult> all = computeAllPreferredOrientations(input);
    if (all.empty()) {
        FusedRingOrientationResult res;
        if (input.ringSizes.empty()) { res.success = true; return res; }
        res.success = false;
        res.error = "No valid orientation found for ring system.";
        return res;
    }
    return all[0];
}
