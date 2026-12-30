// Enumeration of signed permutations and moves, shared by the audit programs.
// A state is rank * 2^n + signs, with the lexicographic rank of the order.
#pragma once

#include "breakpoint.hpp"

#include <cstdio>
#include <vector>

struct Space {
    int n;
    uint32_t signs, orders;
    std::array<uint32_t, 11> factorial{1};

    explicit Space(int size) : n(size), signs(1u << size) {
        for (int i = 1; i < 11; ++i) factorial[i] = i * factorial[i - 1];
        orders = factorial[n];
    }
    uint64_t states() const { return uint64_t(orders) * signs; }
    void order(uint32_t rank, int8_t* p) const {
        unsigned left = signs - 1;
        for (int i = 0; i < n; ++i) {
            unsigned options = left;
            for (uint32_t q = rank / factorial[n - 1 - i]; q; --q) options &= options - 1;
            rank %= factorial[n - 1 - i];
            const int v = std::countr_zero(options);
            p[i] = v + 1;
            left ^= 1u << v;
        }
    }
    uint32_t rank(const int8_t* p) const {
        unsigned left = signs - 1;
        uint32_t r = 0;
        for (int i = 0; i < n; ++i) {
            const int v = p[i] - 1;
            r = r * (n - i) + std::popcount(left & ((1u << v) - 1));
            left ^= 1u << v;
        }
        return r;
    }
    void apply_signs(const int8_t* order, uint32_t s, int8_t* p) const {
        for (int i = 0; i < n; ++i) p[i] = s >> i & 1 ? -order[i] : order[i];
    }
};

struct Move { int i, j, k; };  // k < 0 for the reversal R(i,j)

inline std::vector<Move> all_moves(int cuts) {
    std::vector<Move> moves;
    for (int i = 0; i < cuts; ++i)
        for (int j = i + 1; j < cuts; ++j) moves.push_back({i, j, -1});
    for (int i = 0; i < cuts; ++i)
        for (int j = i + 1; j < cuts; ++j)
            for (int k = j + 1; k < cuts; ++k) moves.push_back({i, j, k});
    return moves;
}

// The states reached by one move from the states with a given order.
class Target {
    uint64_t base;
    std::array<int, 10> source;
    uint32_t flip = 0;

public:
    Target(const Space& space, const int8_t* order, const Move& m) {
        for (int x = 0; x < space.n; ++x) source[x] = x;
        if (m.k < 0) std::reverse(source.begin() + m.i, source.begin() + m.j);
        else std::rotate(source.begin() + m.i, source.begin() + m.j, source.begin() + m.k);
        int8_t q[10];
        for (int x = 0; x < space.n; ++x) q[x] = order[source[x]];
        base = uint64_t(space.rank(q)) * space.signs;
        if (m.k < 0) flip = ((1u << m.j) - 1) ^ ((1u << m.i) - 1);
    }
    uint64_t operator()(int n, uint32_t s) const {
        uint32_t t = 0;
        for (int x = 0; x < n; ++x) t |= (s >> source[x] & 1) << x;
        return base + (t ^ flip);
    }
};
