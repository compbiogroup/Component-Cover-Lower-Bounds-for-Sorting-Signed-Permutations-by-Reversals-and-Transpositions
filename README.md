# Component-cover lower bounds: reproduction archive

This archive accompanies *Component-Cover Lower Bounds for Sorting Signed
Permutations by Reversals and Transpositions*. A cut is numbered from zero.
In a stored scenario, `R0:1` reverses the interval between cuts 0 and 1,
and `T1:3:8` swaps the adjacent intervals delimited by cuts 1, 3 and 8.
Apply moves from left to right to the current permutation.

The names of the marking rules in the programs and tables are `oriented`
(all oriented components, O' in the article), `even` (components that are
oriented or contain an even cycle, O+) and `largest` (components that are
not resolvable by splits, M). The rules `table6` to `table12` are the finite
tables M_6 to M_12: O+ and the components of M with at most that many black
edges.

Two items are extras that the article does not use: the rule `odd_oriented`
(oriented components with only odd cycles, O) in `moves.csv` and
`examples.txt`, and the permutation pi_11 in `check_examples.py`. They
belong to an earlier analysis of O, whose potential has the coefficients 1/3
and 1/3.

## Contents

| Path | Contents |
| --- | --- |
| `src/projected_bfs.cpp` | Exact distance table generator, with all reversals and transpositions |
| `src/breakpoint.hpp` | Signed breakpoint graph, component tree, marking rules and lower bounds |
| `src/ida_ablation.cpp` | Exact search: reference, one variant per marking rule, one-step lookahead, and the finite tables |
| `src/vendor/scenario_heuristics_v12.hpp` | Shared initial-scenario generators |
| `src/audit_census.cpp` | Comparison of the lower bounds with the exact distances on all states |
| `src/definitions.hpp` | Second implementation, from the definitions, that shares no code with `breakpoint.hpp` |
| `src/states.hpp` | Enumeration of states and moves for the next three programs |
| `src/audit_tables.cpp` | Finite tables against the exact distances, and the size of the largest component |
| `src/audit_optimality.cpp` | Largest function g of the optimality theorem (Theorem 13), computed from every move |
| `src/audit_weighted.cpp` | Eriksen's formula against exact weighted distances, and its change under every move |
| `src/count_configurations.cpp` | Unoriented configurations with only odd cycles, resolvable or not |
| `src/audit_moves.cpp` | Check of the unit decrease and of the cover-transport bounds on every move, with `definitions.hpp` |
| `src/check_examples.py` | Third implementation, in Python: the permutations quoted in the article |
| `src/check_optimality.py` | The permutations used in the proof of Theorem 13, with the definitions of `check_examples.py` |
| `src/generate_controls.py`, `src/generate_structured.cpp` | Generators of the control and structured inputs |
| `src/summarize.py` | Aggregation, interval checks and independent scenario replay |
| `data/panel.tsv` | Frozen 520-instance panel in measurement order |
| `data/stratified.tsv`, `data/previous.tsv` | 320 stratified inputs and 200 controls, the two parts of the panel |
| `data/previous_intervals.csv` | Historical control intervals |
| `data/structured.tsv` | 300 structured inputs, 25 per size in each of the groups A, B and C |
| `results/ablation.csv`, `results/structured.csv` | 7,800 and 4,500 measured runs with counters, intervals and scenarios |
| `results/*_summary.csv`, `results/*_pairs.csv` | Aggregate and paired measurements of the two panels |
| `results/bfs.log`, `results/bfs_sha256.txt` | Layer counts and hashes of the exact projection tables |
| `results/census.csv` | Exhaustive counts for sizes 2 through 9, for all states and for positive signs |
| `results/moves.csv` | Exhaustive check of every move for sizes 2 through 9 |
| `results/examples.txt`, `results/constructions.txt` | Output of `check_examples.py` and `check_optimality.py` |
| `results/census_tables.csv` | Exhaustive counts with the finite tables for sizes 2 through 9 |
| `results/configurations.csv` | Number of configurations with 3 to 11 black edges |
| `results/optimality.csv` | Largest g for each value of the cover cost and of E, for all moves of size at most 7 |
| `results/weighted.csv` | Eriksen's formula for sizes 2 through 8 |
| `results/tables_*.csv` | Searches with the finite tables on the two panels, one run per input and variant, with their `_summary` and `_pairs` files |

## Check the stored measurements

The following uses Python 3 with its standard library.

```sh
mkdir -p build
python3 src/generate_controls.py > build/previous.tsv
diff -u data/previous.tsv build/previous.tsv
python3 src/summarize.py results/ablation.csv data/panel.tsv build/ablation \
    --previous data/previous_intervals.csv
python3 src/summarize.py results/structured.csv data/structured.tsv build/structured
for table in ablation_summary ablation_pairs structured_summary structured_pairs; do
    diff -u "results/$table.csv" "build/$table.csv"
done
python3 src/check_examples.py > build/examples.txt
diff -u results/examples.txt build/examples.txt
python3 src/check_optimality.py > build/constructions.txt
diff -u results/constructions.txt build/constructions.txt
python3 src/summarize.py results/tables_ablation.csv data/panel.tsv build/tables_ablation \
    --previous data/previous_intervals.csv --tables
python3 src/summarize.py results/tables_structured.csv data/structured.tsv \
    build/tables_structured --tables
for table in tables_ablation_summary tables_ablation_pairs \
        tables_structured_summary tables_structured_pairs; do
    diff -u "results/$table.csv" "build/$table.csv"
done
```

The summary script checks repeat counts and interval compatibility and
reapplies the recorded scenarios. In the raw CSV, the modes are `base`
(reference), `oriented`, `even`, `largest` and `ahead` (rule `even` with
one-step lookahead). `depth_lo` and `depth_hi` are the certified interval
endpoints. `cov_*` and `root_*` give the cover cost and the lower bound at
the input for each rule, and `root_base` the reference bound. Times are in
milliseconds and differ across runs. The other columns are deterministic.
Other jobs were running when the times in `structured.csv` and in
`tables_*.csv` were taken, and the article does not report them.

The control generator uses seed 2026112600 and one continuous stream across
sizes 11, 12, 14 and 16. Each size contributes 25 permutations on either
side of the threshold (maximum cycle length below 12 or at least 12). The
historical intervals come from a separate C++ iterative-deepening search
with odd-cycle pruning, memoization and a cap of 500,000 transitions per
instance. The archive uses them only as a consistency check and does not
include that program.

## Build and regenerate the exact distance tables

Use a C++20 compiler with OpenMP. On Linux the commands below use GCC. On
macOS, install GCC with Homebrew and set `rt_cxx` to its versioned GNU C++
executable (for example, `g++-14` for GCC 14).

```sh
rt_cxx=g++
mkdir -p build
for program in projected_bfs audit_census audit_moves audit_tables \
        audit_optimality audit_weighted; do
    "$rt_cxx" -O3 -std=c++20 -fopenmp "src/$program.cpp" -o "build/$program"
done
for program in ida_ablation generate_structured count_configurations; do
    "$rt_cxx" -O3 -std=c++20 "src/$program.cpp" -o "build/$program"
done

export OMP_NUM_THREADS=6
for n in 1 2 3 4 5 6 7 8 9; do
    build/projected_bfs "$n" "build/dist_$n.bin" || exit 1
done 2> build/bfs.log

# Linux
(cd build && sha256sum -c ../results/bfs_sha256.txt)
# macOS alternative
# (cd build && shasum -a 256 -c ../results/bfs_sha256.txt)
```

The table for nine markers is about 178 MiB on disk. Allow at least 3 GiB
of memory to generate the tables. Decrease the OpenMP thread count if
required by the machine.

## Reproduce the census and the check of every move

```sh
{
    head -n 1 results/census.csv
    for n in 2 3 4 5 6 7 8 9; do
        build/audit_census "$n" "build/dist_$n.bin" || exit 1
    done
} > build/census.csv
diff -u results/census.csv build/census.csv

{
    head -n 1 results/moves.csv
    for n in 2 3 4 5 6 7 8 9; do build/audit_moves "$n" || exit 1; done
} > build/moves.csv
diff -u results/moves.csv build/moves.csv
```

In `census.csv`, `exact_*` counts the states where a bound equals the
distance, `shortfall_*` adds the differences, and `x_gt_y` counts the states
where bound `x` exceeds bound `y`. In `moves.csv`, `cover_errors` counts the
states where the two computations of a cover cost differ, `transport_errors`
the violations of the bounds 1, 2 and 4 on the drop of the cover cost, and
`violations_*` the moves that decrease a potential by more than one. For the
rule `odd_oriented` (O in the article) the potential has the coefficients
1/3 and 1/3, and for the other rules 1/2 and 1/2. `split_drop_*` is the
largest drop of the cover cost over all moves that raise the number of
cycles by two. Size nine of `audit_moves` needs about 1 GiB of memory and took
nine minutes with six threads on the machine of the article.

## Reproduce the finite tables, the optimality check and Eriksen's formula

```sh
{
    head -n 1 results/census_tables.csv
    for n in 2 3 4 5 6 7 8 9; do
        build/audit_tables "$n" "build/dist_$n.bin" || exit 1
    done
} > build/census_tables.csv
diff -u results/census_tables.csv build/census_tables.csv

{
    head -n 1 results/configurations.csv
    for m in 3 4 5 6 7 8 9 10 11; do build/count_configurations "$m"; done
} > build/configurations.csv
diff -u results/configurations.csv build/configurations.csv

{
    head -n 1 results/optimality.csv
    build/audit_optimality 7
} > build/optimality.csv
diff -u results/optimality.csv build/optimality.csv

{
    head -n 1 results/weighted.csv
    for n in 2 3 4 5 6 7 8; do build/audit_weighted "$n" || exit 1; done
} > build/weighted.csv
diff -u results/weighted.csv build/weighted.csv
```

In `census_tables.csv`, `component_ge_n` counts the states with a component of
at least `n` black edges. In `configurations.csv`, a class is a set of
configurations that differ by a rotation or a reflection of the circle. In
`optimality.csv`, `largest_g` is the largest value that the moves allow and
`correction` is the one of the bound in the article. In `weighted.csv`,
`mismatches` counts the states where the formula differs from the distance,
`violations` the moves that lower it by more than their weight, and
`change_m2` to `change_p2` the transpositions that change the number of
cycles by -2 to 2.

## Repeat the searches

```sh
build/generate_structured 2026122502 > build/structured.tsv
diff -u data/structured.tsv build/structured.tsv
build/ida_ablation run build data/panel.tsv 2000000 3 0 1 > build/ablation.csv
build/ida_ablation run build data/structured.tsv 2000000 3 0 1 > build/structured.csv
python3 src/summarize.py build/ablation.csv data/panel.tsv build/ablation \
    --previous data/previous_intervals.csv
python3 src/summarize.py build/structured.csv data/structured.tsv build/structured
build/ida_ablation tables build data/panel.tsv 2000000 1 0 1 > build/tables_ablation.csv
build/ida_ablation tables build data/structured.tsv 2000000 1 0 1 > build/tables_structured.csv
```

The numeric arguments after the input are the per-call transition budget,
the number of repeats, the shard index and the number of shards. The reported
timings use one process bound to one CPU (`taskset -c 2`), so shards were not
used. To divide the work, run the command for `0 4`, `1 4`, `2 4` and `3 4`
with separate output files, then concatenate the CSV bodies under one header.
Report timing results with the environment in which they were collected.

The optional command `build/ida_ablation generate build/stratified.tsv 20
2026112502` samples the stratified inputs. Use the archived panel for exact
replication, because C++ standard libraries may implement shuffling
differently. `generate_structured` does not depend on the library.
