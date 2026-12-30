"""Check the permutations quoted in the article, from the definitions.

Third implementation, in Python and independent of the C++ programs. The
cover cost is computed by enumerating paths and by subset recursion. The
rule O (oriented components with only odd cycles) and the permutation pi_11
are extras that the article does not use.
"""
from functools import lru_cache
from itertools import combinations


def graph(p):
    labels = [(0, "+")]
    for x in p:
        labels += [(x, "-"), (x, "+")] if x > 0 else [(-x, "+"), (-x, "-")]
    labels.append((len(p) + 1, "-"))
    place = {label: i for i, label in enumerate(labels)}
    gray = {}
    for x in range(len(p) + 1):
        a, b = place[(x, "+")], place[(x + 1, "-")]
        gray[a], gray[b] = b, a
    return gray


def cycles(gray):
    """List of (black edges, oriented)."""
    seen, result = set(), []
    for start in range(len(gray) // 2):
        if start in seen:
            continue
        edges, entry, oriented = [], 2 * start, False
        while entry // 2 not in seen:
            seen.add(entry // 2)
            edges.append(entry // 2)
            target = gray[entry ^ 1]
            oriented |= ((entry ^ 1) - target) % 2 == 0
            entry = target
        result.append((sorted(edges), oriented))
    return result


def components(gray):
    """Nontrivial components, each a list of cycles."""
    found = cycles(gray)
    owner = {e: i for i, (edges, _) in enumerate(found) for e in edges}
    parent = list(range(len(found)))

    def root(i):
        while parent[i] != i:
            i = parent[i]
        return i

    chords = sorted((a, b) for a, b in gray.items() if a < b)
    for (a, b), (c, d) in combinations(chords, 2):
        if a < c < b < d:
            parent[root(owner[a // 2])] = root(owner[c // 2])
    groups = {}
    for i, cycle in enumerate(found):
        if len(cycle[0]) > 1:
            groups.setdefault(root(i), []).append(cycle)
    return list(groups.values())


def support(component):
    return sorted(e for edges, _ in component for e in edges)


def gap(p, q):
    before = sum(e < q[0] for e in p)
    return 0 if before == len(p) else before


def cover(family):
    s = [support(k) for k in family]
    m = len(s)
    paths = [(1 << i, 1) for i in range(m)]
    for a, b in combinations(range(m), 2):
        covered = 1 << a | 1 << b
        for c in set(range(m)) - {a, b}:
            if gap(s[c], s[a]) != gap(s[c], s[b]):
                covered |= 1 << c
        paths.append((covered, 2))
    cost = [0] + [2 * m] * ((1 << m) - 1)
    for x in range(1, 1 << m):
        cost[x] = min(cost[x & ~path] + price for path, price in paths if path & x)
    return cost[-1]


def splits(gray, edges):
    """Matchings after each split of the cycle with the given black edges."""
    count = len(cycles(gray))
    for i, j, k in combinations(edges, 3):
        def move(x):
            if x <= 2 * i or x > 2 * k:
                return x
            return x + 2 * (k - j) if x <= 2 * j else x - 2 * (j - i)
        after = {move(a): move(b) for a, b in gray.items()}
        if len(cycles(after)) == count + 2:
            yield after


@lru_cache(None)
def matching_resolvable(key):
    gray = dict(enumerate(key))
    return all(resolvable(gray, k) for k in components(gray))


def resolvable(gray, component):
    if any(oriented or len(edges) % 2 == 0 for edges, oriented in component):
        return False
    index = {e: i for i, e in enumerate(support(component))}
    part = {2 * index[e] + s: 2 * index[gray[2 * e + s] // 2] + gray[2 * e + s] % 2
            for e in index for s in (0, 1)}
    return any(matching_resolvable(tuple(after[x] for x in range(len(after))))
               for edges, _ in cycles(part) for after in splits(part, edges))


def describe(p):
    gray = graph(p)
    found, comps = cycles(gray), components(gray)
    even = sum(len(edges) % 2 == 0 for edges, _ in found)
    odd_bound = (len(p) + 1 - len(found) + even) // 2
    is_oriented = lambda k: any(o for _, o in k)
    has_even = lambda k: any(len(edges) % 2 == 0 for edges, _ in k)
    families = {"O": [k for k in comps if is_oriented(k) and not has_even(k)],
                "O'": [k for k in comps if is_oriented(k)],
                "O+": [k for k in comps if is_oriented(k) or has_even(k)],
                "M": [k for k in comps if not resolvable(gray, k)]}
    cov = {name: cover(family) for name, family in families.items()}
    bound = {name: odd_bound + max(0, cov[name] - even + 1) // 2 for name in ("O'", "O+", "M")}
    lengths = sorted(len(edges) for edges, _ in found if len(edges) > 1)
    return dict(L=odd_bound, E=even, cycles=lengths, components=len(comps), cov=cov, B=bound)


def apply(p, move):
    kind, *cuts = move
    if kind == "R":
        i, j = cuts
        return p[:i] + tuple(-x for x in reversed(p[i:j])) + p[j:]
    i, j, k = cuts
    return p[:i] + p[j:k] + p[i:j] + p[k:]


def sorts(p, moves):
    for move in moves:
        p = apply(p, move)
    return p == tuple(range(1, len(p) + 1))


def beta(m):
    return tuple(x for x in (y if y % 3 == 0 else -y for y in range(1, 3 * m)))


def show(name, p):
    d = describe(p)
    print(f"{name:22} L_odd={d['L']} E={d['E']} cycles={d['cycles']} components={d['components']} "
          + " ".join(f"cov({k})={v}" for k, v in d["cov"].items()) + " "
          + " ".join(f"B({k})={v}" for k, v in d["B"].items()))
    return d


def main():
    d = show("(-1,-2,4,3)", (-1, -2, 4, 3))
    assert (d["L"], d["E"], d["cycles"], d["B"]["O'"]) == (2, 0, [5], 3)
    assert sorts((-1, -2, 4, 3), [("R", 0, 1), ("R", 1, 2), ("T", 2, 3, 4)])
    d = show("  after T(0,3,4)", apply((-1, -2, 4, 3), ("T", 0, 3, 4)))
    assert (d["L"], d["E"], d["components"], d["cov"]["O'"], d["cov"]["O"]) == (2, 2, 1, 1, 0)

    d = show("(-1)", (-1,))
    assert (d["L"], d["E"], d["cov"]["O'"], d["B"]["M"]) == (1, 1, 1, 1)
    d = show("(2,1)", (2, 1))
    assert (d["L"], d["cycles"], d["cov"]["M"]) == (1, [3], 0) and sorts((2, 1), [("T", 0, 1, 2)])
    d = show("(-1,-2)", (-1, -2))
    assert (d["L"], d["B"]["O'"]) == (1, 2) and sorts((-1, -2), [("R", 0, 1), ("R", 1, 2)])

    d = show("tree example", (-1, 2, -5, 4, -3, -8, 7, -6))
    assert (d["components"], d["cov"]["O'"]) == (4, 3)

    for p in ((4, 3, 2, 1), (5, 4, 3, 2, 1)):
        d = show(str(p).replace(" ", ""), p)
        assert (d["L"], d["B"]["O+"], d["B"]["M"]) == (2, 2, 3)
    assert describe((4, 3, 2, 1))["cycles"] == [5] and describe((5, 4, 3, 2, 1))["cycles"] == [3, 3]

    d = show("O+ example", (-1, -2, 3, -4, -5, 6, 9, 8, 7))
    assert (d["L"], d["B"]["O'"], d["B"]["O+"]) == (4, 4, 5)

    q = apply((2, -1), ("T", 0, 1, 2))
    assert q == (-1, 2) and len(cycles(graph(q))) == len(cycles(graph((2, -1)))) + 1
    show("(2,-1)", (2, -1))
    show("  after T(0,1,2)", q)

    d = show("(3,2,1)", (3, 2, 1))
    assert (d["L"], d["E"], d["cov"]["O'"]) == (2, 2, 0)
    assert sorts((3, 2, 1), [("T", 0, 1, 3), ("T", 0, 1, 2)])
    for name, p in (("gamma_2", (-2, -3, 1)), ("gamma_3", (-3, -4, 1, -5, -2))):
        d = show(name, p)
        assert d["components"] == 1 and set(d["cycles"]) == {2} and d["L"] == d["E"] == len(d["cycles"])

    for m in range(1, 7):
        d = show(f"beta_{m}", beta(m))
        assert (d["L"], d["E"], d["cov"]["O'"], d["B"]["O'"]) == (m, 0, m, m + (m + 1) // 2)

    p = (2, -1, 3, 5, -4, 6, 8, -7, 9, 11, -10)
    d = show("coefficient one", p)
    assert (d["L"], d["E"], d["cov"]["O'"]) == (4, 0, 4)
    assert sorts(p, [("T", 0, 7, 8), ("T", 2, 3, 7), ("T", 4, 5, 10), ("R", 0, 6),
                     ("T", 3, 9, 11), ("R", 1, 7), ("T", 3, 4, 10)])

    p = (-5, 3, 2, -4, -1, -6, 7, -10, 9, -8, -11)
    d = show("pi_11", p)
    q = apply(p, ("T", 1, 3, 8))
    a = show("  after T(1,3,8)", q)
    assert q == (-5, -4, -1, -6, 7, -10, 3, 2, 9, -8, -11)
    assert (d["L"] - a["L"], d["E"] - a["E"], d["cov"]["O"], a["cov"]["O"]) == (1, 2, 2, 0)
    print("  supports", [e for e, _ in cycles(graph(p)) if len(e) > 1],
          "after", [e for e, _ in cycles(graph(q)) if len(e) > 1])
    gray = graph(q)
    assert all(gray[x] == y for x, y in ((4, 14), (0, 6), (10, 20), (12, 18)))
    print("All examples agree with the article.")


if __name__ == "__main__":
    main()
