"""Validate paired interval outcomes and summarize the IDA* ablations.

Usage: summarize.py RAW PANEL OUTPUT_PREFIX [--previous INTERVALS] [--tables]
With --tables the variants are those of `ida_ablation tables`, run once each.
Writes OUTPUT_PREFIX_summary.csv and OUTPUT_PREFIX_pairs.csv.
"""
import argparse
import csv
import math
from collections import defaultdict
from pathlib import Path
from statistics import median

METHODS = ("base", "oriented", "even", "largest", "ahead")
PAIRS = (("base", "oriented"), ("base", "even"), ("base", "largest"),
         ("oriented", "even"), ("even", "largest"), ("even", "ahead"))
TABLES = ("even", "table6", "table8", "table10", "table12")
ROOT = ("n", "e", "even_oriented", "cov_oriented", "cov_even", "cov_largest", "lodd",
        "root_base", "root_oriented", "root_even", "root_largest", "upper0")
RUN = ("depth_lo", "depth_hi", "expanded", "transitions", "cover_calls", "cover_prunes",
       "inspections", "ahead_prunes", "cache_prunes")


def load(path, methods, repeats):
    groups = defaultdict(lambda: defaultdict(list))
    with path.open() as file:
        for row in csv.DictReader(file):
            for key in ROOT + RUN + ("rep",):
                row[key] = int(row[key])
            row["time_ms"] = float(row["time_ms"])
            groups[row["id"]][row["mode"]].append(row)
    results = []
    for ident, group in sorted(groups.items()):
        assert set(group) == set(methods), ident
        pair = {}
        for name, rows in group.items():
            assert sorted(r["rep"] for r in rows) == repeats, ident
            item = dict(rows[0])
            for field in ROOT + RUN + ("panel", "scenario"):
                assert all(r[field] == item[field] for r in rows), (ident, field)
            assert len(item["scenario"].split(";")) == item["depth_hi"]
            item["time_ms"] = median(r["time_ms"] for r in rows)
            item["gap"] = item["depth_hi"] - item["depth_lo"]
            item["solved"] = int(item["gap"] == 0)
            pair[name] = item
        assert max(p["depth_lo"] for p in pair.values()) <= min(p["depth_hi"] for p in pair.values()), ident
        for field in ROOT + ("panel",):
            assert len({p[field] for p in pair.values()}) == 1, (ident, field)
        results.append(pair)
    return results


def replay(pairs, panel):
    """Reapply every recorded scenario, independently of the solver."""
    data = {}
    for line in panel.read_text().splitlines():
        if line.strip() and not line.startswith("#"):
            ident, _, *order = line.split()
            data[ident] = list(map(int, order))
    assert len(data) == len(pairs) == len({tuple(p) for p in data.values()})
    count = 0
    for pair in pairs:
        for item in pair.values():
            p = data[item["id"]].copy()
            for operation in item["scenario"].split(";"):
                cuts = list(map(int, operation[1:].split(":")))
                assert cuts == sorted(set(cuts)) and 0 <= cuts[0] < cuts[-1] <= len(p)
                if operation[0] == "R":
                    i, j = cuts
                    p[i:j] = [-x for x in p[i:j][::-1]]
                else:
                    assert operation[0] == "T"
                    i, j, k = cuts
                    p[i:k] = p[j:k] + p[i:j]
            assert p == list(range(1, 1 + len(p))), (item["id"], item["mode"])
            count += 1
    return count


def check_previous(pairs, source, first):
    with source.open() as file:
        earlier = {r["id"]: (int(r["d_lo"]), int(r["d_hi"])) for r in csv.DictReader(file)}
    hits = exact = 0
    for pair in pairs:
        if pair[first]["id"] in earlier:
            lo, hi = earlier[pair[first]["id"]]
            assert all(max(lo, p["depth_lo"]) <= min(hi, p["depth_hi"]) for p in pair.values())
            hits += 1
            exact += lo == hi
    return hits, exact


def subsets(pairs, first):
    rows = [("all", pairs)]
    sizes = sorted({p[first]["n"] for p in pairs})
    rows += [(f"all_{n}", [p for p in pairs if p[first]["n"] == n]) for n in sizes]
    for panel in sorted({p[first]["panel"] for p in pairs}):
        subset = [p for p in pairs if p[first]["panel"] == panel]
        rows.append((panel, subset))
        rows += [(f"{panel}_{n}", [p for p in subset if p[first]["n"] == n]) for n in sizes]
        if panel == "stratified":
            for even in (0, 1):
                for high in (0, 1):
                    rows.append((f"stratified_even{even}_high{high}", [
                        p for p in subset if p[first]["even_oriented"] == even
                        and (p[first]["cov_oriented"] >= 2) == bool(high)]))
    for name in ("oriented", "even", "largest"):
        rows.append((f"stronger_root_{name}",
                     [p for p in pairs if p[first][f"root_{name}"] > p[first]["root_base"]]))
        rows.append((f"same_root_{name}",
                     [p for p in pairs if p[first][f"root_{name}"] <= p[first]["root_base"]]))
    return [(name, subset) for name, subset in rows if subset]


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("raw", type=Path)
    parser.add_argument("panel", type=Path)
    parser.add_argument("output")
    parser.add_argument("--previous", type=Path)
    parser.add_argument("--tables", action="store_true")
    args = parser.parse_args()
    methods = TABLES if args.tables else METHODS
    compared = tuple((TABLES[0], m) for m in TABLES[1:]) if args.tables else PAIRS
    first = methods[0]
    pairs = load(args.raw, methods, [1] if args.tables else [1, 2, 3])
    print("Scenarios reapplied:", replay(pairs, args.panel), "for", len(pairs), "inputs")
    if args.previous:
        print("Historical intervals checked, exact among them:", *check_previous(pairs, args.previous, first))
    # fsum gives the same time in every Python version.
    total = lambda group, method, key: math.fsum(p[method][key] for p in group) if key == "time_ms" \
        else sum(p[method][key] for p in group)
    with open(args.output + "_summary.csv", "w") as out:
        print("subset,instances,method,solved,mean_width,expanded,transitions,sum_median_s,"
              "median_ms,cover_calls,cover_prunes,inspections,ahead_prunes", file=out)
        for name, group in subsets(pairs, first):
            for m in methods:
                print(name, len(group), m, total(group, m, "solved"),
                      f'{total(group, m, "gap") / len(group):.6f}', total(group, m, "expanded"),
                      total(group, m, "transitions"), f'{total(group, m, "time_ms") / 1000:.6f}',
                      f'{median(p[m]["time_ms"] for p in group):.6f}', total(group, m, "cover_calls"),
                      total(group, m, "cover_prunes"), total(group, m, "inspections"),
                      total(group, m, "ahead_prunes"), sep=",", file=out)
    with open(args.output + "_pairs.csv", "w") as out:
        print("subset,instances,left,right,added_solved,lost_solved,narrower,wider,"
              "fewer_transitions,more_transitions,both_solved_with_transitions,median_time_ratio", file=out)
        for name, group in subsets(pairs, first):
            for left, right in compared:
                more = lambda key, a, b: sum(p[a][key] > p[b][key] for p in group)
                both = [p for p in group if p[left]["solved"] and p[right]["solved"]
                        and p[left]["transitions"] and p[right]["transitions"]]
                ratio = median(p[right]["time_ms"] / p[left]["time_ms"] for p in both) if both else math.nan
                print(name, len(group), left, right, more("solved", right, left), more("solved", left, right),
                      more("gap", left, right), more("gap", right, left),
                      more("transitions", left, right), more("transitions", right, left),
                      len(both), f"{ratio:.6f}", sep=",", file=out)


if __name__ == "__main__":
    main()
