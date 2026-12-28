# Projected-subproblem Hanoi MIP benchmark (C++17 + Gurobi 13)

## Purpose

Test whether the new **projected Hanoi inequalities** improve (a) the exact continuous LP relaxation and (b) integer optimization, compared with the original time-indexed formulation and the previously strengthened model.

The CSV contains **three like-for-like formulations**, all on identical instances, horizons, seeds, and solver limits:

1. `base`: original MIP (no reachability fixings, incumbent-independent presolve rows, or projection cuts).
2. `full`: previous best MIP: reachability fixings, front-loaded moves, incidence inequalities, and (for three pegs only) forced-spare-peg inequalities. For four pegs, this means the incidence-strengthened formulation.
3. `full_projection`: identical to `full`, **plus static projected-subproblem cuts**.

For each proper subset `S` of size 2 or 3 (optionally 4), the program constructs the reduced Hanoi problem on the selected discs **without capacities or forbidden states**. It preserves each retained disc's directed moves, eligible pegs, start and target pegs, and original arc costs. It uses its own exact state-space Dijkstra algorithm to obtain:

- `L_moves(S)`: least number of moves in the projected problem (every arc costs 1), producing `sum_{d in S,u,v,t} y[d,u,v,t] >= L_moves(S)`;
- `L_cost(S)`: least actual movement cost in the projected problem, producing `sum_{d in S,u,v,t} c[d,u,v]*y[d,u,v,t] >= L_cost(S)` for weighted instances.

These inequalities are globally valid for the full model because deleting moves of discarded discs yields a legal path in the relaxed projection. These are **not** cuts found with the full problem's optimal solution. Only **proper** subsets are used to avoid solving the original problem as a source of constraints. For all-unit-cost instances, the weighted inequality is identical and is not added twice.

A projected instance that is provably unreachable gives a valid infeasibility certificate for the full instance.

## Installation (your previous Windows / Visual Studio setup)

1. Extract `hanoi_projection_benchmark.zip` to `C:\hanoi_projection_benchmark`. Do not mix it into the previous `C:\hanoi_benchmark`; this preserves the earlier experiment data.
2. Open **x64 Native Tools Command Prompt for VS 2022**.
3. Run exactly:

```bat
cd /d C:\hanoi_projection_benchmark
set "GUROBI_HOME=C:\gurobi1303\win64"
compile_windows.bat
```

If `cl` is unrecognized, you are not in the Visual Studio **x64 Native Tools Command Prompt**. If `gurobi_c.h` is missing, fix `GUROBI_HOME`. The program links the **Gurobi C library only** (`gurobi130.lib`) and does not use `gurobi_c++md2017.lib`.

## Experiment commands

First, run the short check:

```bat
run_projection_windows.bat smoke
```

This generates `results\projection_smoke.csv`. Inspect the output for `ERROR`, `FAIL`, and mismatched optima. If Gurobi is not licensed or fails to initialize, the CSV records `ERROR`; stop and send that CSV and the terminal output.

Next, run the focused pilot on **12 instances**, one Gurobi seed and three formulations per instance (36 MIP runs):

```bat
run_projection_windows.bat pilot
```

**Send the pilot output if you prefer us to review it before the full run**. A 120-second time limit applies to **each MIP**. LP relaxations receive a *separate* 30-second limit. Model construction and projected-shortest-path generation are measured separately and are not counted in Gurobi's MIP time limit. The worst-case optimization-only duration for the pilot is ~72 minutes, plus LP/build time.

For a larger study with 17 instances and solver seeds `1,2,3` (153 MIP runs, up to ~5.1 hours of MIP time, plus LP/build):

```bat
run_projection_windows.bat main
```

You may skip this longer command until we have reviewed the pilot.

To package outputs for sending to ChatGPT:

```bat
run_projection_windows.bat pack
```

Upload `results\hanoi_projection_outputs.zip`.

## Manual customization

```bat
hanoi_benchmark.exe --mode pilot --variants trio --seeds 1,2 --projection-max 3 --horizon independent --time 120 --lp-time 30 --slack 0 --out results\my_run.csv
```

For a *single instance*:

```bat
hanoi_benchmark.exe --mode pilot --case combo_hybrid_capacity --variants trio --seeds 1 --time 120 --out results\single_case.csv
```

Use `--projection-max 4` to consider proper subsets of up to four discs; this often adds more rows and generation time. The default maximum is three. `--slack 5` tests sensitivity to a larger horizon (independent choice H + 5). The `--case` argument is a substring filter. Do **not** use `--horizon legacy` for a final comparison, because it can select a horizon using the exact reference solution. The scripts always use `--horizon independent`.

## Included experiment families

- Classic, linear, cyclic, disc-weighted, hybrid, and height-constrained.
- Weighted directed cyclic moves (`combo_weighted_cyclic`).
- Hybrid disc-dependent movement with a height-constrained peg (`combo_hybrid_capacity`).
- Weighted movement with parity-type eligibility on a four-peg graph (`combo_weighted_eligibility`).
- Weighted movement with a forbidden regular configuration (`combo_forbidden`).
- Weighted disc-dependent moves, eligibility, capacity, and a forbidden state combined (`combo_all`).

The full instance generation is deterministic and explicitly specified in `make_instance()` in the C++ source; we do not purport to reproduce every originally studied literature instance. These are **reproducible experimental combinations** inspired by the modeling features of our paper.

## CSV metrics and interpretation

- `objective`, `best_bound`, `mip_gap`, `status`, `seconds`, `bb_nodes`, `solution_count`, `path_verification` and `reference_check` describe the MIP run.
- `lp_bound`, `lp_seconds`, `lp_status` refer to **an independently solved copy** with every movement variable made continuous. This is the **full original LP relaxation optimum**, not necessarily the LP bound reported by Gurobi's presolved root branch-and-bound node.
- `projection_subsets`, `projection_rows`, `projection_generation_seconds` report how many projected instances were generated and the size/cost of the additional cuts. **Generation is performed once per instance**, and the same cuts are used across formulations and seeds.
- `build_seconds` covers model creation; `seconds` covers the Gurobi integer optimization only, so the timings of model generation, cut generation and LP evaluation are not hidden.
- `reference_cost` and `reference_moves` come from an **independent exact Dijkstra solver on the complete admissible state graph**. They serve exclusively for validation and are **not used for choosing H** under the required `independent` policy.
- `projection_check` tests that the independently found full optimal path satisfies every projected move-count and projected cost inequality.

Some instances have weighted objectives; consequently the `objective` column should **not** be interpreted as a move count. It is a total cost. The field `reference_moves` is available separately. All runs use one solver thread and a relative optimality gap of 1e-8.

The analysis script `analyze_projection_results.py` (Python standard library only) reports solver outcomes and **matched full-versus-projection comparisons**. Avoid comparing runtime across hardware configurations or across different horizon/seed settings.

## Validation status / limitations

The C++ source was compiled locally with `g++ -DHANOI_NO_GUROBI`, the full Gurobi-dependent code was syntax-checked using a **mock header** (not a real Gurobi installation), and the independent Dijkstra/projection checks passed for smoke and pilot instance sets. The original core MIP code was previously used in your Windows/Gurobi experiments. **This new Gurobi-enabled code has not yet been built or run against the native Gurobi DLL in this environment.** Please send any compiler or solver error without trying to guess which output columns to ignore.

The benchmark makes no claim that the projection cuts improve integer solution times until you run the native Gurobi experiments.