// Lower bounds against exact distances on all signed permutations of size N.
// Prints two CSV rows: every nonidentity state, and those with positive signs.
#include "breakpoint.hpp"

#include <fstream>
#include <iostream>
#include <string>
#include <vector>

constexpr int bounds = 4;  // L_odd, then B_F for F = O', O^+, M

struct Totals {
    uint64_t states = 0, violations = 0;
    std::array<uint64_t, bounds> exact{}, shortfall{}, improved{};
    void add(int d, const std::array<int, bounds>& b) {
        ++states;
        for (int j = 0; j < bounds; ++j) {
            violations += b[j] > d;
            exact[j] += b[j] == d;
            shortfall[j] += d - b[j];
            if (j) improved[j] += b[j] > b[j - 1];
        }
    }
    void add(const Totals& t) {
        states += t.states;
        violations += t.violations;
        for (int j = 0; j < bounds; ++j) {
            exact[j] += t.exact[j];
            shortfall[j] += t.shortfall[j];
            improved[j] += t.improved[j];
        }
    }
    void print(int n, const char* name) const {
        std::cout << n << ',' << name << ',' << states;
        for (auto x : exact) std::cout << ',' << x;
        for (auto x : shortfall) std::cout << ',' << x;
        for (int j = 1; j < bounds; ++j) std::cout << ',' << improved[j];
        std::cout << ',' << violations << '\n';
    }
};

int main(int argc, char** argv) {
    if (argc != 3) {
        std::cerr << "Usage: audit_census N DISTANCE_FILE\n";
        return 2;
    }
    const int n = std::stoi(argv[1]);
    if (n < 1 || n > 9) return 2;
    std::array<int, 10> factorial{1};
    for (int k = 1; k <= n; ++k) factorial[k] = k * factorial[k - 1];
    const int signs = 1 << n;
    std::vector<uint8_t> dist(static_cast<std::size_t>(factorial[n]) * signs);
    std::ifstream file(argv[2], std::ios::binary);
    file.read(reinterpret_cast<char*>(dist.data()), dist.size());
    if (!file || file.peek() != EOF) return 2;

    Totals all, positive;
    #pragma omp parallel
    {
        rt::Resolver resolver;
        Totals mine, mine_positive;
        #pragma omp for schedule(static)
        for (int rank = 0; rank < factorial[n]; ++rank) {
            std::array<int8_t, 9> word{};
            unsigned remaining = signs - 1;
            int rest = rank;
            for (int j = 0; j < n; ++j) {
                unsigned options = remaining;
                const int choice = rest / factorial[n - 1 - j];
                for (int k = 0; k < choice; ++k) options &= options - 1;
                const int v = std::countr_zero(options);
                word[j] = v + 1;
                remaining ^= 1u << v;
                rest %= factorial[n - 1 - j];
            }
            for (int s = 0; s < signs; ++s) {
                if (!rank && !s) continue;
                auto p = word;
                for (int j = 0; j < n; ++j) if (s & (1 << j)) p[j] = -p[j];
                const rt::Graph graph(rt::Order(p.data(), n));
                const std::array<int, bounds> b{graph.odd_bound(),
                    rt::cover_bound(graph, rt::Marking::oriented, resolver),
                    rt::cover_bound(graph, rt::Marking::with_even, resolver),
                    rt::cover_bound(graph, rt::Marking::largest, resolver)};
                const int d = dist[(rank << n) | s];
                mine.add(d, b);
                if (s == 0) mine_positive.add(d, b);
            }
        }
        #pragma omp critical
        {
            all.add(mine);
            positive.add(mine_positive);
        }
    }
    all.print(n, "all");
    positive.print(n, "positive");
    return all.violations != 0;
}
