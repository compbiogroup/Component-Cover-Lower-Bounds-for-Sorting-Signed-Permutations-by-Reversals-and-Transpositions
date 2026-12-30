// Largest function g with L_odd + g(cov, E) zero at the identity and
// decreasing by at most one under every move, over all signed permutations of
// size at most NMAX. Prints g beside the correction max{0, cov - E}/2, rounded
// up, for the rules O', O^+ and M. This does not use the proof of the article.
// Usage: audit_optimality NMAX
#include "states.hpp"

#include <map>
#include <set>

using Pair = std::pair<int, int>;  // (cov, E)

int main(int argc, char** argv) {
    const int nmax = argc == 2 ? std::atoi(argv[1]) : 0;
    if (nmax < 1 || nmax > 8) return 2;
    const std::array<rt::Marking, 3> rules{rt::Marking::oriented, rt::Marking::with_even, rt::Marking::largest};
    const std::array<const char*, 3> names{"oriented", "even", "largest"};
    // arcs[rule][x][y]: least value of 1 + L(after) - L(before) over the moves from x to y.
    std::array<std::map<Pair, std::map<Pair, int>>, 3> arcs;
    for (int n = 1; n <= nmax; ++n) {
        const Space space(n);
        std::vector<uint32_t> state(space.states());  // L_odd, E and the three cover costs, four bits each
        rt::Resolver resolver;
        for (uint32_t r = 0; r < space.orders; ++r) {
            int8_t order[10], p[10];
            space.order(r, order);
            for (uint32_t s = 0; s < space.signs; ++s) {
                space.apply_signs(order, s, p);
                const rt::Graph g(rt::Order(p, n));
                const rt::Components parts(g);
                uint32_t code = g.odd_bound() | g.even << 4;
                for (int f = 0; f < 3; ++f) code |= parts.coverage(g, rules[f], &resolver) << (8 + 4 * f);
                state[uint64_t(r) * space.signs + s] = code;
            }
        }
        const auto moves = all_moves(n + 1);
        std::set<uint64_t> changes;
        #pragma omp parallel
        {
            std::set<uint64_t> mine;
            uint64_t last = ~0ull;
            #pragma omp for schedule(dynamic, 16)
            for (uint32_t r = 0; r < space.orders; ++r) {
                int8_t order[10];
                space.order(r, order);
                for (const Move& m : moves) {
                    const Target target(space, order, m);
                    for (uint32_t s = 0; s < space.signs; ++s) {
                        const uint64_t change = uint64_t(state[uint64_t(r) * space.signs + s]) << 32 | state[target(n, s)];
                        if (change != last) mine.insert(last = change);
                    }
                }
            }
            #pragma omp critical
            changes.insert(mine.begin(), mine.end());
        }
        for (uint64_t change : changes) {
            const uint32_t before = change >> 32, after = static_cast<uint32_t>(change);
            const int cost = 1 + int(after & 15) - int(before & 15);
            for (int f = 0; f < 3; ++f) {
                const Pair x{before >> (8 + 4 * f) & 15, before >> 4 & 15}, y{after >> (8 + 4 * f) & 15, after >> 4 & 15};
                const auto [entry, is_new] = arcs[f][x].try_emplace(y, cost);
                if (!is_new) entry->second = std::min(entry->second, cost);
            }
        }
    }
    bool differs = false;
    for (int f = 0; f < 3; ++f) {
        std::map<Pair, int> g;
        for (const auto& [x, row] : arcs[f]) g[x] = 99;
        g[{0, 0}] = 0;
        for (bool changed = true; changed;) {
            changed = false;
            for (const auto& [x, row] : arcs[f])
                for (const auto& [y, cost] : row)
                    if (g[y] + cost < g[x]) {
                        g[x] = g[y] + cost;
                        changed = true;
                    }
        }
        for (const auto& [x, value] : g) {
            const int correction = (std::max(0, x.first - x.second) + 1) / 2;
            differs |= value != correction;
            std::printf("%s,%d,%d,%d,%d\n", names[f], x.first, x.second, value, correction);
        }
    }
    return differs;
}
