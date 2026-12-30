#pragma once

#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <cstdlib>
#include <span>
#include <stdexcept>
#include <string>
#include <unordered_map>

namespace rt {
constexpr int max_n = 30;
constexpr int max_cuts = max_n + 1;
constexpr int max_ends = 2 * max_cuts;
using Order = std::span<const int8_t>;

struct Graph {
    int cuts;
    std::array<uint8_t, max_ends> gray;
    std::array<uint8_t, max_cuts> cycle, length;
    uint32_t oriented = 0;
    uint32_t breakpoint_mask = 0;
    int c = 0, even = 0, odd = 0;

    explicit Graph(Order p) : cuts(static_cast<int>(p.size()) + 1) {
        if (cuts > max_cuts) throw std::runtime_error("order exceeds 30 markers");
        std::array<uint8_t, max_ends> label, location;
        label[0] = 0;
        label[2 * cuts - 1] = 2 * cuts - 1;
        for (int i = 0; i < cuts - 1; ++i) {
            const int x = p[i], a = 2 * std::abs(x) - 1;
            label[2 * i + 1] = a + (x < 0);
            label[2 * i + 2] = a + (x > 0);
        }
        for (int j = 0; j < 2 * cuts; ++j) location[label[j]] = j;
        for (int j = 0; j < 2 * cuts; ++j) gray[j] = location[label[j] ^ 1];
        analyse();
    }

    // Graph given by its gray matching on the positions 0, ..., 2 * cuts - 1.
    Graph(const uint8_t* matching, int size) : cuts(size) {
        std::copy(matching, matching + 2 * cuts, gray.begin());
        analyse();
    }

private:
    void analyse() {
        uint32_t unseen = (1u << cuts) - 1;
        while (unseen) {
            int x = 2 * std::countr_zero(unseen), size = 0;
            bool is_oriented = false;
            do {
                const int y = gray[x ^ 1], edge = x / 2;
                unseen &= ~(1u << edge);
                cycle[edge] = c;
                is_oriented |= ((x ^ 1 ^ y) & 1) == 0;
                ++size;
                x = y;
            } while (unseen & (1u << (x / 2)));
            length[c] = size;
            if (is_oriented) oriented |= 1u << c;
            ++c;
            odd += size % 2;
        }
        even = c - odd;
        for (int i = 0; i < cuts; ++i)
            if (gray[2 * i] != 2 * i + 1) breakpoint_mask |= 1u << i;
    }

public:
    int odd_bound() const { return (cuts - odd) / 2; }
    int breakpoint_bound() const { return (std::popcount(breakpoint_mask) + 2) / 3; }
    bool even_oriented() const {
        for (int i = 0; i < c; ++i)
            if ((oriented & (1u << i)) && length[i] % 2 == 0) return true;
        return false;
    }
};

inline int negative_runs(Order p) {
    int runs = 0;
    bool prev = false;
    for (int x : p) {
        runs += x < 0 && !prev;
        prev = x < 0;
    }
    return runs;
}

// Marking rules of the article. `oriented` is O', `with_even` is O^+,
// `largest` is M, and `table6`, ..., `table12` are M_6, ..., M_12. The rule
// `odd_oriented` (oriented components with only odd cycles) is an extra.
enum class Marking { odd_oriented, oriented, with_even, largest,
                     table6, table7, table8, table9, table10, table11, table12 };

// Largest number of black edges of the components that the rule looks up.
inline int table_limit(Marking rule) {
    return rule < Marking::table6 ? max_cuts : 6 + int(rule) - int(Marking::table6);
}

// Decides whether a component is resolvable by splits, by recursive search
// over the splits of its cycles. Answers are stored by configuration.
class Resolver {
    std::unordered_map<std::string, bool> known;

    static int restrict_to(const Graph& g, uint32_t edges, uint8_t* out) {
        std::array<uint8_t, max_cuts> index{};
        int size = 0;
        for (int e = 0; e < g.cuts; ++e)
            if (edges >> e & 1) index[e] = size++;
        for (int e = 0; e < g.cuts; ++e)
            if (edges >> e & 1)
                for (int side = 0; side < 2; ++side) {
                    const int y = g.gray[2 * e + side];
                    out[2 * index[e] + side] = 2 * index[y / 2] + y % 2;
                }
        return size;
    }

    // T(i,j,k) exchanges the positions 2i+1..2j and 2j+1..2k.
    static void transpose(const Graph& g, int i, int j, int k, uint8_t* out) {
        const auto move = [&](int x) {
            if (x <= 2 * i || x > 2 * k) return x;
            return x <= 2 * j ? x + 2 * (k - j) : x - 2 * (j - i);
        };
        for (int x = 0; x < 2 * g.cuts; ++x) out[move(x)] = move(g.gray[x]);
    }

    bool connected(const uint8_t* matching, int cuts);
    bool every_component(const Graph& g);

public:
    bool resolvable(const Graph& g, uint32_t edges) {
        std::array<uint8_t, max_ends> part;
        const int size = restrict_to(g, edges, part.data());
        return connected(part.data(), size);
    }
};

class Components {
    std::array<uint64_t, max_cuts> supports{};
    uint32_t nontrivial = 0;
    uint32_t mixed_or_even = 0;
    uint32_t with_orientation = 0;

    static int cover(std::span<const uint64_t> marked) {
        const int m = marked.size();
        if (m <= 1) return m;

        // A region is keyed by the preceding extremity of its parent
        // polygon. The exterior is a region without a parent polygon.
        constexpr int nodes = max_cuts + max_ends + 1;
        constexpr int exterior = max_cuts + max_ends;
        std::array<int8_t, nodes> parent, degree{};
        std::fill(parent.begin(), parent.end(), int8_t{-1});
        std::array<uint8_t, nodes> neighbor_a{}, neighbor_b{};
        const auto link = [&](int u, int v) {
            if (degree[u] == 0) neighbor_a[u] = v;
            if (degree[u] == 1) neighbor_b[u] = v;
            ++degree[u];
        };
        for (int i = 0; i < m; ++i) {
            const int left = std::countr_zero(marked[i]), right = 63 - std::countl_zero(marked[i]);
            int nearest = -1, smallest_span = max_ends;
            for (int j = 0; j < m; ++j) {
                const int a = std::countr_zero(marked[j]), b = 63 - std::countl_zero(marked[j]);
                if (a < left && right < b && b - a < smallest_span) {
                    nearest = j;
                    smallest_span = b - a;
                }
            }
            int region = exterior;
            if (nearest >= 0) {
                const uint64_t earlier = marked[nearest] & ((1ULL << left) - 1);
                region = max_cuts + 63 - std::countl_zero(earlier);
                if (parent[region] < 0) {
                    parent[region] = nearest;
                    link(region, nearest);
                    link(nearest, region);
                }
            }
            link(region, i);
            link(i, region);
        }
        // The only possible extraneous leaf region is the exterior.
        if (degree[exterior] == 1) {
            const int top = neighbor_a[exterior];
            --degree[top];
            if (neighbor_a[top] == exterior) neighbor_a[top] = neighbor_b[top];
        }
        int leaves = 0;
        for (int i = 0; i < m; ++i) leaves += degree[i] == 1;
        if (leaves < 3 || leaves % 2 == 0) return leaves;
        for (int i = 0; i < m; ++i) {
            if (degree[i] != 1) continue;
            int previous = i, u = neighbor_a[i];
            bool inner_polygon = false;
            while (degree[u] == 2) {
                inner_polygon |= u < m;
                const int v = neighbor_a[u] == previous ? neighbor_b[u] : neighbor_a[u];
                previous = u;
                u = v;
            }
            if (!inner_polygon) return leaves;
        }
        return leaves + 1;
    }

public:
    explicit Components(const Graph& g) {
        std::array<uint8_t, max_cuts> root;
        for (int i = 0; i < g.c; ++i) root[i] = i;
        const auto find = [&](int i) {
            while (i != root[i]) i = root[i];
            return i;
        };
        for (int a = 0; a < 2 * g.cuts; ++a) {
            const int b = g.gray[a];
            if (b <= a + 1) continue;
            for (int x = a + 1; x < b; ++x) {
                if (g.gray[x] <= b) continue;
                const int r = find(g.cycle[a / 2]), s = find(g.cycle[x / 2]);
                if (r != s) root[r] = s;
            }
        }
        for (int e = 0; e < g.cuts; ++e) {
            const int i = g.cycle[e], r = find(i);
            supports[r] |= 3ULL << (2 * e);
            if (g.length[i] > 1) nontrivial |= 1u << r;
            if (g.oriented & (1u << i)) with_orientation |= 1u << r;
            if (g.length[i] % 2 == 0) mixed_or_even |= 1u << r;
        }
    }

    uint32_t roots() const { return nontrivial; }
    bool oriented(int r) const { return with_orientation >> r & 1; }
    bool has_even(int r) const { return mixed_or_even >> r & 1; }
    uint32_t edges(int r) const {
        uint32_t result = 0;
        for (int e = 0; e < max_cuts; ++e)
            if (supports[r] >> (2 * e) & 1) result |= 1u << e;
        return result;
    }

    uint32_t marked(const Graph& g, Marking rule, Resolver* resolver = nullptr) const {
        if (rule == Marking::odd_oriented) return with_orientation & ~mixed_or_even;
        if (rule == Marking::oriented) return with_orientation;
        uint32_t result = with_orientation | mixed_or_even;
        if (rule == Marking::with_even) return result;
        for (uint32_t rest = nontrivial & ~result; rest; rest &= rest - 1) {
            const int r = std::countr_zero(rest);
            // An unoriented component with odd cycles and at most four
            // black edges is a single 3-cycle, which one split resolves.
            const uint32_t support = edges(r);
            const int size = std::popcount(support);
            if (size > 4 && size <= table_limit(rule) && !resolver->resolvable(g, support)) result |= 1u << r;
        }
        return result;
    }

    int coverage(uint32_t family) const {
        std::array<uint64_t, max_cuts> polygons;
        int m = 0;
        for (; family; family &= family - 1) polygons[m++] = supports[std::countr_zero(family)];
        return cover(std::span(polygons.data(), m));
    }
    int coverage(const Graph& g, Marking rule, Resolver* resolver = nullptr) const {
        return coverage(marked(g, rule, resolver));
    }
};

inline bool Resolver::connected(const uint8_t* matching, int cuts) {
    const std::string key(reinterpret_cast<const char*>(matching), 2 * cuts);
    if (const auto it = known.find(key); it != known.end()) return it->second;
    const Graph g(matching, cuts);
    bool result = false;
    if (g.oriented == 0 && g.even == 0)
        for (int i = 0; i < cuts && !result; ++i)
            for (int j = i + 1; j < cuts && !result; ++j) {
                if (g.cycle[j] != g.cycle[i]) continue;
                for (int k = j + 1; k < cuts && !result; ++k) {
                    if (g.cycle[k] != g.cycle[i]) continue;
                    std::array<uint8_t, max_ends> next;
                    transpose(g, i, j, k, next.data());
                    const Graph after(next.data(), cuts);
                    result = after.c == g.c + 2 && every_component(after);
                }
            }
    known[key] = result;
    return result;
}

inline bool Resolver::every_component(const Graph& g) {
    if (g.oriented || g.even) return false;
    const Components parts(g);
    for (uint32_t rest = parts.roots(); rest; rest &= rest - 1)
        if (!resolvable(g, parts.edges(std::countr_zero(rest)))) return false;
    return true;
}

// The bound B_F of the article for the given marking rule.
inline int cover_bound(const Graph& g, Marking rule, Resolver& resolver) {
    const int base = g.odd_bound();
    // Components with even cycles are paid for by E. An improvement needs a
    // marked component whose cycles are all odd.
    uint32_t odd_cycles = 0;
    for (int i = 0; i < g.c; ++i)
        if (g.length[i] % 2 && g.length[i] > 1) odd_cycles |= 1u << i;
    if (rule < Marking::largest) odd_cycles &= g.oriented;
    if (odd_cycles == 0) return base;
    const Components parts(g);
    const int excess = parts.coverage(g, rule, &resolver) - g.even;
    return base + (std::max(0, excess) + 1) / 2;
}
}  // namespace rt
