// Configurations of unoriented components with only odd cycles and M black
// edges, one for each positive permutation of size M - 1 whose graph is a
// single component without trivial cycles. Classes are taken up to rotation
// and reflection of the circle, which preserve resolvability by splits.
// Usage: count_configurations M
#include "breakpoint.hpp"

#include <cstdio>
#include <numeric>
#include <vector>

int main(int argc, char** argv) {
    const int m = argc == 2 ? std::atoi(argv[1]) : 0;
    if (m < 3 || m > 12) return 2;
    std::vector<int8_t> p(m - 1);
    std::iota(p.begin(), p.end(), int8_t{1});
    rt::Resolver resolver;
    std::unordered_map<std::string, bool> classes;
    uint64_t configurations = 0, resolvable = 0, resolvable_classes = 0;
    do {
        const rt::Graph g(rt::Order(p.data(), m - 1));
        if (g.even || std::popcount(g.breakpoint_mask) != m) continue;
        if (std::popcount(rt::Components(g).roots()) != 1) continue;
        ++configurations;
        std::string smallest;
        for (int side = 0; side < 2; ++side)
            for (int turn = 0; turn < m; ++turn) {
                const auto image = [&](int x) {
                    x = (x + 2 * turn) % (2 * m);
                    return side ? 2 * m - 1 - x : x;
                };
                std::string key(2 * m, 0);
                for (int x = 0; x < 2 * m; ++x) key[image(x)] = static_cast<char>(image(g.gray[x]));
                if (smallest.empty() || key < smallest) smallest = key;
            }
        const auto [entry, is_new] = classes.try_emplace(smallest, false);
        if (is_new) {
            entry->second = resolver.resolvable(g, (1u << m) - 1);
            resolvable_classes += entry->second;
        }
        resolvable += entry->second;
    } while (std::next_permutation(p.begin(), p.end()));
    std::printf("%d,%llu,%llu,%zu,%llu\n", m, (unsigned long long)configurations, (unsigned long long)resolvable,
                classes.size(), (unsigned long long)resolvable_classes);
}
