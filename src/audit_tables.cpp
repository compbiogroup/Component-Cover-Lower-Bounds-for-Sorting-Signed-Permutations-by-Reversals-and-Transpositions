// Finite tables M_6, ..., M_10 against exact distances, on all signed
// permutations of size N and on those with positive signs.
// Usage: audit_tables N DISTANCE_FILE
#include "states.hpp"

#include <fstream>

constexpr int rules = 6;  // M_6, ..., M_10 and M
using Counts = std::array<uint64_t, rules + 2>;  // exact counts, large components, violations

int main(int argc, char** argv) {
    const int n = argc == 3 ? std::atoi(argv[1]) : 0;
    if (n < 1 || n > 9) return 2;
    const Space space(n);
    std::vector<uint8_t> dist(space.states());
    std::ifstream file(argv[2], std::ios::binary);
    file.read(reinterpret_cast<char*>(dist.data()), dist.size());
    if (!file || file.peek() != EOF) return 2;
    const std::array<rt::Marking, rules> marking{rt::Marking::table6, rt::Marking::table7, rt::Marking::table8,
                                                 rt::Marking::table9, rt::Marking::table10, rt::Marking::largest};
    std::array<Counts, 2> total{};
    #pragma omp parallel
    {
        rt::Resolver resolver;
        std::array<Counts, 2> mine{};
        #pragma omp for schedule(dynamic, 64)
        for (uint32_t r = 0; r < space.orders; ++r) {
            int8_t order[10], p[10];
            space.order(r, order);
            for (uint32_t s = 0; s < space.signs; ++s) {
                if (!r && !s) continue;
                space.apply_signs(order, s, p);
                const rt::Graph g(rt::Order(p, n));
                const rt::Components parts(g);
                int widest = 0;
                for (uint32_t rest = parts.roots(); rest; rest &= rest - 1)
                    widest = std::max(widest, std::popcount(parts.edges(std::countr_zero(rest))));
                const int d = dist[uint64_t(r) * space.signs + s];
                for (int sample = 0; sample <= (s == 0); ++sample) {
                    for (int j = 0; j < rules; ++j) {
                        const int bound = rt::cover_bound(g, marking[j], resolver);
                        mine[sample][j] += bound == d;
                        mine[sample][rules + 1] += bound > d;
                    }
                    mine[sample][rules] += widest >= n;
                }
            }
        }
        #pragma omp critical
        for (int sample = 0; sample < 2; ++sample)
            for (std::size_t j = 0; j < total[sample].size(); ++j) total[sample][j] += mine[sample][j];
    }
    for (int sample = 0; sample < 2; ++sample) {
        std::printf("%d,%s,%llu", n, sample ? "positive" : "all",
                    (unsigned long long)((sample ? space.orders : space.states()) - 1));
        for (auto x : total[sample]) std::printf(",%llu", (unsigned long long)x);
        std::printf("\n");
    }
    return total[0][rules + 1] != 0;
}
