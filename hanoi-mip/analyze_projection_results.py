"""Summary of Hanoi MIP benchmark CSV results. Python standard library only."""
import csv
import math
import statistics
import sys
from collections import defaultdict

def num(x):
    try:
        v = float(x)
        return v if math.isfinite(v) else None
    except (TypeError, ValueError):
        return None

def analyze(paths):
    rows = []
    for path in paths:
        with open(path, newline='', encoding='utf-8-sig') as fh:
            data = list(csv.DictReader(fh))
        print(f"{path}: {len(data)} runs")
        rows.extend(data)
    failed = [r for r in rows if r.get("status") == "ERROR"
              or r.get("reference_check") == "FAIL"
              or r.get("path_verification") == "FAIL"
              or r.get("projection_check") == "FAIL"]
    print("Validation failures:", len(failed))
    by_formulation = defaultdict(list)
    by_pair = defaultdict(dict)
    for r in rows:
        by_formulation[r["formulation"]].append(r)
        by_pair[(r["instance"],r["horizon"],r["seed"])][r["formulation"]] = r
    for name, group in sorted(by_formulation.items()):
        durations = [num(r.get("seconds")) for r in group if r["status"]=="OPTIMAL"]
        durations = [x for x in durations if x is not None]
        med = statistics.median(durations) if durations else float('nan')
        print(f"{name:18s}: {len(group)} runs, "
              f"{sum(r['status']=='OPTIMAL' for r in group)} optimal, "
              f"median optimal seconds={med:.3f}")
    pairs=[(v["full"],v["full_projection"]) for v in by_pair.values()
           if "full" in v and "full_projection" in v]
    improved = sum(1 for a,b in pairs if num(a.get("lp_bound")) is not None
                   and num(b.get("lp_bound")) is not None
                   and num(b["lp_bound"])>num(a["lp_bound"])+1e-6)
    print(f"Matched full/projection pairs: {len(pairs)}, improved LP: {improved}")
    if failed:
        for r in failed[:10]:
            print(r["instance"],r["formulation"],r.get("message",""))
        sys.exit(2)

if __name__=="__main__":
    if len(sys.argv)<2:
        sys.exit("Usage: python analyze_projection_results.py FILE.csv ...")
    analyze(sys.argv[1:])
