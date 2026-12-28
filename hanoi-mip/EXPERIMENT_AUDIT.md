# Three-seed projected Hanoi benchmark — results audit

Dataset: `hanoi_projection_outputs(1).zip` supplied by user on 18 October 2026, containing `projection_main.csv`, `projection_pilot.csv`, `projection_smoke.csv`, and `machine_info.txt`.

## Design and completeness
- 17 distinct instances, three formulations (`base`, `full`, `full_projection`), seeds 1, 2, 3: 153 unique matched MIP runs, 51 per formulation. Each run receives an independent 120-second MIP time limit. The one-thread Gurobi version is 13.0.3.
- Machine: AMD Ryzen 5 3500U, 4 cores / 8 threads, 10,359,048 KB reported visible RAM, Windows 10 Home, MSVC 19.51.36260 x64. `cl` called without source in the machine-info script prints a harmless diagnostic; the benchmark itself produced usable output.
- Independent horizon selection for all runs: 15 `constructive`, 18 `constructive_cost_bound`, and 18 `universal` runs per formulation. Optimal reference cost was obtained separately by Dijkstra (not used for horizon or cuts).
- The projected-cut model adds proper subsets of 2–3 discs, retaining disc-specific movements, eligible pegs and movement costs; capacities and forbidden states are relaxed. It adds 3–40 inequalities per instance and costs under 0.003 s for generating projections in this dataset.
- All 153 projection checks passed; all 153 LP relaxations solved to optimality. Every returned incumbent path passed independent path verification; all optimal objectives match the corresponding exact reference. Time-limit runs with no incumbent have undefined path verification, as expected.

## Optimality status

| Formulation | Optimal | Time limit | At time limit with no incumbent |
|---|---:|---:|---:|
| Base | 24 / 51 | 27 / 51 | 7 |
| Full | 48 / 51 | 3 / 51 | 0 |
| Full + Projection | 48 / 51 | 3 / 51 | 0 |

The single unresolved *instance* under both strong formulations is `weighted_p3_n5`, with all three seeds reaching 120 seconds. Dijkstra's exact optimum for that instance is 163 cost units, but the two strong MIPs do not prove it within the cutoff. Full+Projection has better final dual bounds for all three seeds: (124, 126, 122) versus (103, 116, 120) for Full; incumbents remain above the true optimum.

## Strength of LP relaxations
- All 17 distinct instances satisfy `LP(Full+Projection) > LP(Full)`.
- The **median fraction of the residual LP integrality gap closed**, `(LP_Proj - LP_Full)/(z_ref - LP_Full)`, is **50.0%** across 17 distinct instances (not 51 repeated seed rows).
- Example: linear `(p,n)=(3,4)`, bound 8.00 → 34.67, exact move optimum 80; weighted cyclic `(3,4)`, bound 30.00 → 120.00, exact cost 168.
- Weighted/eligible `(4,3)` achieves LP optimum 27, equal to exact reference objective 27.

## Runtime and sensitivity to seeds
- Both stronger variants prove exactly the same 48 runs optimal. For the 16 instances where both prove optimal in all three seeds, comparing three-seed median optimization time, **Full+Projection is slower for 15 instances** and approximately tied for one (at two-decimal-second reporting precision). No such instance has a faster median with the new cuts.
- Within all 51 matched seed pairs, projection is faster in only 5, slower in 41, and equally fast in 5 when using unrounded reported runtime values. This count includes numerical differences much smaller than 0.01 seconds and time-limit cases; it should not be presented as a robust speedup measure.
- Classical `(3,6)` median: Full 23.93 s, Full+Projection 52.59 s.
- Linear `(3,4)` median: Full 5.76 s, Full+Projection 9.72 s.
- The capacity `(3,4)` pilot speedup is seed-dependent. Seed 1 Full 103.46 s vs Projection 8.73 s; seeds 2 and 3 Full 1.73 and 1.96 s vs Projection 3.83 and 8.25 s. Three-seed medians: Full 1.96 s vs Projection 8.25 s.
- On many tiny cases running at ~0.03–0.1 s, hundredths-of-a-second differences are not meaningful.

## Interpretation and limitations
The projected inequalities **are valid and clearly improve LP bounds**. Their unconditional inclusion **does not produce a consistent MIP speedup** within this benchmark. The reported paper should distinguish root-free continuous relaxation bounds from dual bounds obtained during branch-and-bound, avoid comparisons of time between old and new machine-unverified batches, and not claim superiority to specialized Hanoi algorithms. Each family-size combination contributes one deterministic generated instance; results across three Gurobi seeds measure solver sensitivity, not instance-distribution variability.

Potential future research: select violated projection cuts at the fractional solution or add only the strongest per unit LP benefit rather than all static subsets. This is future work, not a result validated by the current data.

## Deliverables
- `manuscript/main.tex`, `manuscript/references.bib`, `manuscript/main.pdf`: manuscript updated to include 17-instance, three-seed experiment and revised abstract/conclusion.
- `manuscript/07_projection_benchmark.tex`: stand-alone LaTeX addition.
- `instance_summary.csv`: all 17 per-instance LP bounds, reference optima, run medians, node counts, generation data, and validation.
- `analyze_final.py`: source for audit statistics, executable without Gurobi.
- Raw CSVs and `machine_info.txt`: exact unmodified files from the uploaded archive.