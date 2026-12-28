# Unified MIP framework for generalized Tower of Hanoi problems

This directory contains the C++17/Gurobi 13 benchmark implementation and the recorded three-seed experimental audit accompanying the article by **Mohammed L. Nadji** and **El-Mehdi Mehiri**.

The code compares three models on identically generated instances: `base` (time-indexed MIP), `full` (reachability preprocessing and legality inequalities), and `full_projection` (`full` plus projected-subproblem cuts). It also includes an independent shortest-path checker and constructs deterministic instances with directed, weighted, parity/eligibility, capacity, and forbidden-state restrictions.

## Rebuild and run (Windows)

Requires Visual Studio x64 Native Tools, Gurobi 13 and Python 3 (for reporting only).

```bat
set "GUROBI_HOME=C:\gurobi1303\win64"
compile_windows.bat
run_projection_windows.bat smoke
run_projection_windows.bat main
```

The main test uses 17 instances, all three formulations and seeds 1, 2, 3 with a 120-second limit for each MIP. The source defines all instances in `make_instance()`; the reference solver validates their optima. The main horizon policy is `independent`, so reference optima are **not** used to select the horizon. See `README_original.md` for all options.

## Outputs and interpretation

The experimental audit is `EXPERIMENT_AUDIT.md`. The archived three-seed output is provided in `data/hanoi_projection_outputs.zip` (CSV files and machine metadata). The code also generates new CSVs in a local `results` directory. MIP optimization time excludes model construction and projected-cut generation. LP bounds are computed separately. Solver timings may differ with hardware and seeds.

## Repository organization

The experiment is stored on the isolated `hanoi-mip-reproducibility` branch to avoid modifying the unrelated default branch of this account's existing repository. The exact branch and files cited by the manuscript constitute the reproducibility release.
