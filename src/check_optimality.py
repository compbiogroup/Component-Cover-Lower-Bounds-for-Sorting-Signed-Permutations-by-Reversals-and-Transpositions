"""Check the permutations used in the proof of the optimality theorem.

(1) For 0 <= E < v, the blocks (-1,-2,4,3), E copies of (-1) and v-1-E copies
    of (-1,-2): cover cost v, E even cycles, and T(0,3,4) raises E by two
    without changing L_odd or the cover cost.
(2) gamma_k: one oriented component with k cycles of length two, sorted by k
    reversals.
(3) For E >= v >= 1, gamma_{E-v+1} and v-1 copies of (-1): cover cost v, and
    E = L_odd even cycles.
Uses the definitions of check_examples.py.
"""
from itertools import combinations

from check_examples import apply, cycles, describe, graph, sorts

RULES = ("O'", "O+", "M")


def side_by_side(blocks):
    p, base = (), 0
    for block in blocks:
        if p:
            base += 1
            p += (base,)
        p += tuple(x + base if x > 0 else x - base for x in block)
        base += len(block)
    return p


def gamma(k):
    p = (-1,)
    for _ in range(k - 1):
        last, n = p[-1], len(p)
        raised = tuple(x + (1 if x > 0 else -1) if abs(x) > abs(last) else x for x in p[:-1])
        strip = (last, last + 1) if last > 0 else (last - 1, last)
        p = apply(raised + strip + (n + 2,), ("R", n, n + 2))
    return p


def reversals(p, k):
    """A scenario of k reversals that each create a cycle, or None."""
    if k == 0:
        return [] if p == tuple(range(1, len(p) + 1)) else None
    count = len(cycles(graph(p)))
    for i, j in combinations(range(len(p) + 1), 2):
        q = apply(p, ("R", i, j))
        if len(cycles(graph(q))) == count + 1:
            rest = reversals(q, k - 1)
            if rest is not None:
                return [("R", i, j)] + rest
    return None


def main():
    for v in range(1, 9):
        for e in range(v):
            p = side_by_side([(-1, -2, 4, 3)] + [(-1,)] * e + [(-1, -2)] * (v - 1 - e))
            a, b = describe(p), describe(apply(p, ("T", 0, 3, 4)))
            assert all(a["cov"][f] == b["cov"][f] == v for f in RULES)
            assert (a["E"], b["E"], b["L"]) == (e, e + 2, a["L"])
    print("(1) holds for v <= 8")
    for k in range(1, 13):
        p = gamma(k)
        d = describe(p)
        assert d["components"] == 1 and d["cycles"] == [2] * k and d["cov"]["O'"] == 1 and d["L"] == k
        if k <= 7:
            scenario = reversals(p, k)
            assert scenario is not None and sorts(p, scenario)
            print(f"gamma_{k} = {p}", scenario)
    print("(2) holds for k <= 12, with scenarios for k <= 7")
    for v in range(1, 6):
        for e in range(v, v + 7):
            d = describe(side_by_side([gamma(e - v + 1)] + [(-1,)] * (v - 1)))
            assert all(d["cov"][f] == v for f in RULES) and d["E"] == d["L"] == e
    print("(3) holds for v <= 5 and v <= E <= v + 6")


if __name__ == "__main__":
    main()
