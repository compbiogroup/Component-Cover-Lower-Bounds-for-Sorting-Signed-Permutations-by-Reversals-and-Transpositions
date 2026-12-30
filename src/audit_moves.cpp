// Checks the change under every move on every signed permutation of size N.
// Usage: audit_moves N   (N <= 9; size 9 needs about 1 GB)
#include "definitions.hpp"

#include <cstdio>
#include <vector>

struct Move { int i, j, k; };  // k < 0 for the reversal R(i,j)

struct Extremes {
    uint64_t pairs = 0, cover_errors = 0, transport_errors = 0;
    std::array<uint64_t, def::rules> violations{};
    std::array<int, def::rules> split_drop{}, largest{};  // cover drop on splits; max of the drop
};

int main(int argc, char** argv) {
    const int n = argc == 2 ? std::atoi(argv[1]) : 0;
    if (n < 1 || n > 9) return 2;
    const int cuts = n + 1;
    const uint64_t signs = uint64_t{1} << n;
    std::array<uint64_t, 10> factorial{1};
    for (int i = 1; i < 10; ++i) factorial[i] = i * factorial[i - 1];
    const uint64_t orders = factorial[n];

    const auto unrank = [&](uint64_t rank, int8_t* p) {
        std::vector<int8_t> left;
        for (int x = 1; x <= n; ++x) left.push_back(x);
        for (int i = 0; i < n; ++i) {
            const uint64_t q = rank / factorial[n - 1 - i];
            rank %= factorial[n - 1 - i];
            p[i] = left[q];
            left.erase(left.begin() + q);
        }
    };
    const auto rank_of = [&](const int8_t* p) {
        uint64_t rank = 0;
        uint32_t left = (2u << n) - 2;
        for (int i = 0; i < n; ++i) {
            rank = rank * (n - i) + __builtin_popcount(left & ((1u << p[i]) - 1));
            left ^= 1u << p[i];
        }
        return rank;
    };

    // Invariants of a state: c, E and the four cover costs, four bits each.
    std::vector<uint32_t> state(orders * signs);
    uint64_t cover_errors = 0;
    #pragma omp parallel reduction(+ : cover_errors)
    {
        def::Resolver resolver;
        #pragma omp for schedule(dynamic, 64)
        for (uint64_t r = 0; r < orders; ++r) {
            int8_t order[9], p[9];
            unrank(r, order);
            for (uint64_t s = 0; s < signs; ++s) {
                for (int i = 0; i < n; ++i) p[i] = s >> i & 1 ? -order[i] : order[i];
                const def::Graph g = def::describe(p, n, resolver);
                uint32_t code = g.cycles | g.even << 4;
                for (int f = 0; f < def::rules; ++f) {
                    const auto family = def::marked(g, f);
                    const int cover = def::cover_by_paths(family);
                    cover_errors += cover != def::cover_by_leaves(family);
                    code |= cover << (8 + 4 * f);
                }
                state[r * signs + s] = code;
            }
        }
    }

    std::vector<Move> moves;
    for (int i = 0; i < cuts; ++i)
        for (int j = i + 1; j < cuts; ++j) moves.push_back({i, j, -1});
    for (int i = 0; i < cuts; ++i)
        for (int j = i + 1; j < cuts; ++j)
            for (int k = j + 1; k < cuts; ++k) moves.push_back({i, j, k});

    Extremes total;
    total.split_drop.fill(-99);
    total.largest.fill(-99);
    #pragma omp parallel
    {
        Extremes mine = total;
        #pragma omp for schedule(dynamic, 32)
        for (uint64_t r = 0; r < orders; ++r) {
            int8_t order[9], q[9], p[9];
            unrank(r, order);
            std::vector<std::array<int, def::max_edges>> cycle(signs);
            for (uint64_t s = 0; s < signs; ++s) {
                for (int i = 0; i < n; ++i) p[i] = s >> i & 1 ? -order[i] : order[i];
                def::Graph g;
                g.size = cuts;
                g.gray = def::gray_matching(p, n);
                def::find_cycles(g);
                cycle[s] = g.cycle;
            }
            for (const Move& m : moves) {
                std::array<int, 9> source;
                for (int x = 0; x < n; ++x) source[x] = x;
                if (m.k < 0) std::reverse(source.begin() + m.i, source.begin() + m.j);
                else std::rotate(source.begin() + m.i, source.begin() + m.j, source.begin() + m.k);
                for (int x = 0; x < n; ++x) q[x] = order[source[x]];
                const uint64_t target = rank_of(q) * signs;
                for (uint64_t s = 0; s < signs; ++s) {
                    uint64_t t = 0;
                    for (int x = 0; x < n; ++x) t |= (s >> source[x] & 1) << x;
                    if (m.k < 0) t ^= ((uint64_t{1} << m.j) - 1) ^ ((uint64_t{1} << m.i) - 1);
                    const uint32_t before = state[r * signs + s], after = state[target + t];
                    const int gain = int(after & 15) - int(before & 15);
                    const int even = int(before >> 4 & 15) - int(after >> 4 & 15);
                    const auto& c = cycle[s];
                    int cut_cycles = 1 + (c[m.i] != c[m.j]);
                    if (m.k >= 0) cut_cycles += c[m.k] != c[m.i] && c[m.k] != c[m.j];
                    ++mine.pairs;
                    for (int f = 0; f < def::rules; ++f) {
                        const int drop = int(before >> (8 + 4 * f) & 15) - int(after >> (8 + 4 * f) & 15);
                        mine.transport_errors += drop > (cut_cycles == 3 ? 4 : cut_cycles);
                        // Twice (N-c+cov)/2, or six times L_odd + (cov-E)/3 for O.
                        const int decrease = f == def::O ? 3 * gain + even + 2 * drop : gain + drop;
                        mine.violations[f] += decrease > (f == def::O ? 6 : 2);
                        mine.largest[f] = std::max(mine.largest[f], decrease);
                        if (gain == 2) mine.split_drop[f] = std::max(mine.split_drop[f], drop);
                    }
                }
            }
        }
        #pragma omp critical
        {
            total.pairs += mine.pairs;
            total.transport_errors += mine.transport_errors;
            for (int f = 0; f < def::rules; ++f) {
                total.violations[f] += mine.violations[f];
                total.largest[f] = std::max(total.largest[f], mine.largest[f]);
                total.split_drop[f] = std::max(total.split_drop[f], mine.split_drop[f]);
            }
        }
    }
    std::printf("%d,%llu,%llu,%llu,%llu", n, (unsigned long long)(orders * signs),
                (unsigned long long)total.pairs, (unsigned long long)cover_errors,
                (unsigned long long)total.transport_errors);
    for (auto x : total.violations) std::printf(",%llu", (unsigned long long)x);
    for (auto x : total.split_drop) std::printf(",%d", x);
    std::printf("\n");
    bool failed = cover_errors || total.transport_errors;
    for (auto x : total.violations) failed |= x != 0;
    return failed;
}
