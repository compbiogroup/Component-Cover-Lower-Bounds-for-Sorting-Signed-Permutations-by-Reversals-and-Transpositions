// Eriksen's distance, with reversals of weight one and transpositions of
// weight two, by exact search over all signed permutations of size N, against
// N - c plus the cover cost of the unoriented components that are not
// resolvable by splits. An inverted transposition equals two reversals. Also
// counts the moves that lower the formula by more than their weight, and the
// transpositions by their change of c.
// Usage: audit_weighted N
#include "states.hpp"

int main(int argc, char** argv) {
    const int n = argc == 2 ? std::atoi(argv[1]) : 0;
    if (n < 1 || n > 8) return 2;
    const Space space(n);
    const uint64_t count = space.states();
    std::vector<uint8_t> formula(count), cycles(count), dist(count, 255);
    const auto moves = all_moves(n + 1);
    #pragma omp parallel
    {
        rt::Resolver resolver;
        #pragma omp for schedule(static)
        for (uint32_t r = 0; r < space.orders; ++r) {
            int8_t order[10], p[10];
            space.order(r, order);
            for (uint32_t s = 0; s < space.signs; ++s) {
                space.apply_signs(order, s, p);
                const rt::Graph g(rt::Order(p, n));
                const rt::Components parts(g);
                uint32_t family = 0;
                for (uint32_t rest = parts.marked(g, rt::Marking::largest, &resolver); rest; rest &= rest - 1)
                    if (!parts.oriented(std::countr_zero(rest))) family |= rest & -rest;
                const uint64_t u = uint64_t(r) * space.signs + s;
                cycles[u] = g.c;
                formula[u] = n + 1 - g.c + parts.coverage(family);
            }
        }
    }
    dist[0] = 0;
    int level = 0;
    for (uint64_t found = 1; found < count;) {
        ++level;
        uint64_t added = 0;
        #pragma omp parallel for schedule(dynamic, 16) reduction(+ : added)
        for (uint32_t r = 0; r < space.orders; ++r) {
            int8_t order[10];
            space.order(r, order);
            std::vector<Target> targets;
            for (const Move& m : moves) targets.emplace_back(space, order, m);
            for (uint32_t s = 0; s < space.signs; ++s) {
                uint8_t& cell = dist[uint64_t(r) * space.signs + s];
                if (__atomic_load_n(&cell, __ATOMIC_RELAXED) != 255) continue;
                for (std::size_t j = 0; j < moves.size(); ++j) {
                    const int previous = level - (moves[j].k < 0 ? 1 : 2);
                    if (previous < 0 || __atomic_load_n(&dist[targets[j](n, s)], __ATOMIC_RELAXED) != previous) continue;
                    __atomic_store_n(&cell, uint8_t(level), __ATOMIC_RELAXED);
                    ++added;
                    break;
                }
            }
        }
        found += added;
    }
    uint64_t mismatches = 0, pairs = 0, violations = 0;
    for (uint64_t u = 0; u < count; ++u) mismatches += dist[u] != formula[u];
    std::array<uint64_t, 5> change{};
    #pragma omp parallel reduction(+ : pairs, violations)
    {
        std::array<uint64_t, 5> mine{};
        #pragma omp for schedule(dynamic, 16)
        for (uint32_t r = 0; r < space.orders; ++r) {
            int8_t order[10];
            space.order(r, order);
            for (const Move& m : moves) {
                const Target target(space, order, m);
                for (uint32_t s = 0; s < space.signs; ++s) {
                    const uint64_t u = uint64_t(r) * space.signs + s, v = target(n, s);
                    ++pairs;
                    violations += int(formula[u]) - int(formula[v]) > (m.k < 0 ? 1 : 2);
                    if (m.k >= 0) ++mine[int(cycles[v]) - int(cycles[u]) + 2];
                }
            }
        }
        #pragma omp critical
        for (int j = 0; j < 5; ++j) change[j] += mine[j];
    }
    std::printf("%d,%llu,%d,%llu,%llu,%llu", n, (unsigned long long)count, level, (unsigned long long)mismatches,
                (unsigned long long)pairs, (unsigned long long)violations);
    for (auto x : change) std::printf(",%llu", (unsigned long long)x);
    std::printf("\n");
    return mismatches || violations;
}
