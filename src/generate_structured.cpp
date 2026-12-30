// Panel of nested, side-by-side and positive permutations (group A, B, C).
// Usage: generate_structured SEED > structured.tsv
#include "breakpoint.hpp"

#include <cstdio>
#include <random>
#include <set>
#include <string>
#include <vector>

using Permutation = std::vector<int>;
std::mt19937_64 rng;

// Uniform integer in [low, high] by rejection, independent of the library.
int draw(int low, int high) {
    const uint64_t size = high - low + 1, limit = UINT64_MAX - UINT64_MAX % size;
    uint64_t x;
    do x = rng(); while (x >= limit);
    return low + static_cast<int>(x % size);
}

Permutation uniform_order(int n) {
    Permutation p(n);
    for (int i = 0; i < n; ++i) p[i] = i + 1;
    for (int i = n - 1; i > 0; --i) std::swap(p[i], p[draw(0, i)]);
    return p;
}

Permutation uniform_signed(int n) {
    Permutation p = uniform_order(n);
    for (int& x : p) if (draw(0, 1)) x = -x;
    return p;
}

// Appends n+1 and a shifted copy of `block`: the two stand side by side.
Permutation beside(Permutation p, const Permutation& block) {
    const int shift = p.size() + 1;
    p.push_back(shift);
    for (int x : block) p.push_back(x < 0 ? x - shift : x + shift);
    return p;
}

// Replaces the marker of absolute value v by v, `block`, v+m+1 (shifted).
Permutation inside(const Permutation& p, int v, const Permutation& block) {
    const int m = block.size();
    Permutation frame{v}, result;
    for (int x : block) frame.push_back(x < 0 ? x - v : x + v);
    frame.push_back(v + m + 1);
    for (int x : p) {
        const int a = std::abs(x), sign = x < 0 ? -1 : 1;
        if (a < v) result.push_back(x);
        else if (a > v) result.push_back(sign * (a + m + 1));
        else if (sign > 0) result.insert(result.end(), frame.begin(), frame.end());
        else for (int j = m + 1; j >= 0; --j) result.push_back(-frame[j]);
    }
    return result;
}

Permutation nested(int n) {
    const bool positive = draw(0, 2) == 0;
    const auto piece = [&](int m) { return positive ? uniform_order(m) : uniform_signed(m); };
    Permutation p = piece(draw(1, 5));
    while (static_cast<int>(p.size()) < n) {
        const int rest = n - 1 - static_cast<int>(p.size());
        if (rest < 1) return {};
        const Permutation block = piece(draw(1, std::min(5, rest)));
        p = draw(0, 2) ? beside(p, block) : inside(p, draw(1, p.size()), block);
    }
    return p;
}

int main(int argc, char** argv) {
    if (argc != 2) return 2;
    rng.seed(std::stoull(argv[1]));
    rt::Resolver resolver;
    std::printf("# structured panel, seed %s; A: B_O' - L_odd >= 2; B: B_M > B_O'; C: positive signs\n", argv[1]);
    for (int n : {11, 12, 14, 16})
        for (char group : {'A', 'B', 'C'}) {
            std::set<Permutation> chosen;
            long draws = 0;
            while (chosen.size() < 25) {
                ++draws;
                const Permutation p = group == 'C' ? uniform_order(n) : nested(n);
                if (p.empty()) continue;
                const std::vector<int8_t> word(p.begin(), p.end());
                const rt::Graph g(rt::Order(word.data(), n));
                if (std::popcount(g.breakpoint_mask) != n + 1) continue;  // no adjacency
                const int oriented = rt::cover_bound(g, rt::Marking::oriented, resolver);
                const int largest = rt::cover_bound(g, rt::Marking::largest, resolver);
                if (group == 'A' && oriented < g.odd_bound() + 2) continue;
                if (group == 'B' && largest <= oriented) continue;
                if (!chosen.insert(p).second) continue;
                std::printf("%c%d_%zu group%c", group, n, chosen.size(), group);
                for (int x : p) std::printf(" %d", x);
                std::printf("\n");
            }
            std::fprintf(stderr, "n=%d group %c: %ld draws\n", n, group, draws);
        }
}
