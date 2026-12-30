// Second implementation, written from the definitions in the article and
// independent of breakpoint.hpp. Black edge i joins the positions 2i, 2i+1.
#pragma once

#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdlib>
#include <string>
#include <unordered_map>
#include <vector>

namespace def {
constexpr int max_edges = 31;
using Mask = uint32_t;  // set of black edges, or of components

struct Component {
    Mask edges = 0;
    bool oriented = false, has_even = false, resolvable = false;
};

struct Graph {
    int size = 0;                          // number N of black edges
    std::array<int, 2 * max_edges> gray{};  // gray matching on the positions
    std::array<int, max_edges> cycle{}, length{};
    std::array<bool, max_edges> oriented{};
    int cycles = 0, even = 0;
    std::vector<Component> components;  // nontrivial ones
};

inline std::array<int, 2 * max_edges> gray_matching(const int8_t* p, int n) {
    // Extremity x^- has label 2x-1 and x^+ has label 2x.
    std::array<int, 2 * max_edges> place{}, gray{};
    place[0] = 0;
    place[2 * n + 1] = 2 * n + 1;
    for (int i = 0; i < n; ++i) {
        const int a = std::abs(p[i]);
        place[2 * a - 1] = 2 * i + (p[i] > 0 ? 1 : 2);
        place[2 * a] = 2 * i + (p[i] > 0 ? 2 : 1);
    }
    for (int x = 0; x <= n; ++x) {
        gray[place[2 * x]] = place[2 * x + 1];
        gray[place[2 * x + 1]] = place[2 * x];
    }
    return gray;
}

inline void find_cycles(Graph& g) {
    g.cycles = g.even = 0;
    g.cycle.fill(-1);
    for (int start = 0; start < g.size; ++start) {
        if (g.cycle[start] >= 0) continue;
        int edge = start, entry = 2 * start, length = 0;
        bool oriented = false;
        do {
            g.cycle[edge] = g.cycles;
            ++length;
            const int from = entry ^ 1, to = g.gray[from];
            oriented |= (from - to) % 2 == 0;
            entry = to;
            edge = to / 2;
        } while (edge != start);
        g.length[g.cycles] = length;
        g.oriented[g.cycles] = oriented;
        g.even += length % 2 == 0;
        ++g.cycles;
    }
}

inline void find_components(Graph& g) {
    std::array<int, max_edges> parent;
    for (int i = 0; i < g.cycles; ++i) parent[i] = i;
    const auto find = [&](int i) {
        while (parent[i] != i) i = parent[i];
        return i;
    };
    // Two gray chords cross if their endpoints alternate.
    for (int a = 0; a < 2 * g.size; ++a)
        for (int c = a + 1; c < g.gray[a]; ++c)
            if (g.gray[c] > g.gray[a]) parent[find(g.cycle[a / 2])] = find(g.cycle[c / 2]);
    std::array<int, max_edges> index;
    index.fill(-1);
    g.components.clear();
    for (int e = 0; e < g.size; ++e) {
        const int i = g.cycle[e];
        if (g.length[i] == 1) continue;
        const int r = find(i);
        if (index[r] < 0) {
            index[r] = g.components.size();
            g.components.emplace_back();
        }
        Component& k = g.components[index[r]];
        k.edges |= Mask{1} << e;
        k.oriented |= g.oriented[i];
        k.has_even |= g.length[i] % 2 == 0;
    }
}

// Resolvability by splits, by exhaustive recursion with stored answers.
class Resolver {
    std::unordered_map<std::string, bool> known;

    bool all_resolvable(Graph& g) {
        find_cycles(g);
        find_components(g);
        for (const Component& k : g.components)
            if (k.oriented || k.has_even) return false;
        for (const Component& k : g.components)
            if (!resolvable(g, k.edges)) return false;
        return true;
    }

public:
    bool resolvable(const Graph& g, Mask edges) {
        Graph part;
        std::array<int, max_edges> index{};
        for (int e = 0; e < g.size; ++e) if (edges >> e & 1) index[e] = part.size++;
        for (int x = 0; x < 2 * g.size; ++x)
            if (edges >> (x / 2) & 1)
                part.gray[2 * index[x / 2] + x % 2] = 2 * index[g.gray[x] / 2] + g.gray[x] % 2;
        std::string key;
        for (int x = 0; x < 2 * part.size; ++x) key.push_back(static_cast<char>(part.gray[x]));
        if (const auto it = known.find(key); it != known.end()) return it->second;
        find_cycles(part);
        bool answer = false, possible = part.even == 0;
        for (int i = 0; i < part.cycles; ++i) possible &= !part.oriented[i];
        const int n = part.size;
        for (int i = 0; possible && i < n && !answer; ++i)
            for (int j = i + 1; j < n && !answer; ++j)
                for (int k = j + 1; k < n && !answer; ++k) {
                    if (part.cycle[i] != part.cycle[j] || part.cycle[j] != part.cycle[k]) continue;
                    const auto move = [&](int x) {
                        if (x <= 2 * i || x > 2 * k) return x;
                        return x <= 2 * j ? x + 2 * (k - j) : x - 2 * (j - i);
                    };
                    Graph next;
                    next.size = n;
                    for (int x = 0; x < 2 * n; ++x) next.gray[move(x)] = move(part.gray[x]);
                    find_cycles(next);
                    answer = next.cycles == part.cycles + 2 && all_resolvable(next);
                }
        return known[key] = answer;
    }
};

inline Graph describe(const int8_t* p, int n, Resolver& resolver) {
    Graph g;
    g.size = n + 1;
    g.gray = gray_matching(p, n);
    find_cycles(g);
    find_components(g);
    for (Component& k : g.components)
        k.resolvable = !k.oriented && !k.has_even && resolver.resolvable(g, k.edges);
    return g;
}

enum Rule { O, O_prime, O_plus, M, rules };

inline std::vector<Mask> marked(const Graph& g, int rule) {
    std::vector<Mask> family;
    for (const Component& k : g.components)
        if ((rule == O && k.oriented && !k.has_even) || (rule == O_prime && k.oriented) ||
            (rule == O_plus && (k.oriented || k.has_even)) || (rule == M && !k.resolvable))
            family.push_back(k.edges);
    return family;
}

// Index of the gap of P that contains the component Q (0 is the exterior).
inline int gap_of(Mask p, Mask q) {
    const int before = __builtin_popcount(p & ((q & -q) - 1));
    return before == __builtin_popcount(p) ? 0 : before;
}

// Minimum cost of a cover by paths, from the definition (subset recursion).
// A path from A to B covers A, B and the polygons that separate them.
inline int cover_by_paths(const std::vector<Mask>& family) {
    const int m = family.size();
    if (m <= 1) return m;
    std::vector<Mask> paths;
    for (int a = 0; a < m; ++a)
        for (int b = a + 1; b < m; ++b) {
            Mask covered = Mask{1} << a | Mask{1} << b;
            for (int c = 0; c < m; ++c)
                if (c != a && c != b && gap_of(family[c], family[a]) != gap_of(family[c], family[b]))
                    covered |= Mask{1} << c;
            paths.push_back(covered);
        }
    std::vector<int> cost(Mask{1} << m, 0);
    for (Mask set = 1; set < cost.size(); ++set) {
        const Mask first = set & -set;
        cost[set] = 1 + cost[set ^ first];
        for (Mask path : paths)
            if (path & first) cost[set] = std::min(cost[set], 2 + cost[set & ~path]);
    }
    return cost.back();
}

// The same cost by leaves and fortress. A polygon is a leaf if the others lie
// in one of its gaps. A leaf's branch has an internal polygon if and only if
// removing the leaf creates a new one.
inline int cover_by_leaves(const std::vector<Mask>& family) {
    const int m = family.size();
    if (m <= 1) return m;
    const auto is_leaf = [&](int i, int removed) {
        int gap = -1;
        for (int j = 0; j < m; ++j) {
            if (j == i || j == removed) continue;
            const int here = gap_of(family[i], family[j]);
            if (gap >= 0 && here != gap) return false;
            gap = here;
        }
        return true;
    };
    std::vector<int> leaves;
    for (int i = 0; i < m; ++i) if (is_leaf(i, -1)) leaves.push_back(i);
    const int h = leaves.size();
    if (h < 3 || h % 2 == 0) return h;
    for (int leaf : leaves) {
        bool internal = false;
        for (int j = 0; j < m; ++j)
            if (j != leaf && !is_leaf(j, -1) && is_leaf(j, leaf)) internal = true;
        if (!internal) return h;
    }
    return h + 1;
}
}  // namespace def
