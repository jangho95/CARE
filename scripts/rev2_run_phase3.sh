#!/usr/bin/env bash
set -euo pipefail

ROOT="$(cd "$(dirname "$0")/.." && pwd)"
export ROOT
BIN="$ROOT/bin/coverage_lacam2_phase3"
PY="$ROOT/.venv_rev2/bin/python"
OUT="$ROOT/results/revision"

echo "=== [0/4] Phase 3 binary 360-window holdout regression gate ==="
"$BIN" holdout_exec "$ROOT/results/holdout/holdout_manifest.txt" "$OUT/phase3_regression_360.csv" 0 4
python3 - << 'EOF'
import csv
ref = {(r['map'], r['seed'], r['win']): r for r in csv.DictReader(open('results/analysis/holdout_deadline_confirmation.csv'))}
cur = list(csv.DictReader(open('results/revision/phase3_regression_360.csv')))
assert len(cur) == 360
dj = sum(1 for r in cur if r['judge_outcome'] != ref[(r['map'], r['seed'], r['win'])]['judge_outcome'])
dl = sum(1 for r in cur if r['loop_terminal'] != ref[(r['map'], r['seed'], r['win'])]['loop_terminal'])
assert dj == 0 and dl == 0, (dj, dl)
print("Phase 3 binary 360-window Regression Gate: 360/360 PASS (diff_judge=0, diff_loop=0)")
EOF

echo "=== [1/4] Practical sweep 782-instance Ablation (4 variants, HK cache hits/misses, CPU 0) ==="
"$BIN" phase3_practical_ablation "$ROOT/results/scaling/scaling_manifest_practical.txt" "$OUT/phase3_practical_ablation_782.csv" 0

echo "=== [2/4] Paired Clustered/Uniform 240-window L_route Bisection + dom_mean/max_k (30s, CPU 0) ==="
"$BIN" phase3_dist_bisect "$OUT/phase2_dist_manifest.txt" "$OUT/phase3_dist_bisect_240.csv" 30000 0

echo "=== [3/4] Remaining 6 Unresolved Holdout Windows Exact (Q,S) Probe (30s each, CPU 0) ==="
"$BIN" phase3_holdout6_exact "$ROOT/results/holdout/holdout_manifest.txt" "$OUT/phase3_holdout6_exact.csv" 30000 0

echo "=== [4/4] Independent CP-SAT Verification of room_s10006_w1 at T=15 (INFEASIBLE) & T=16 (FEASIBLE) ==="
"$PY" - << 'EOF'
import os, sys, json
sys.path.insert(0, os.path.join(os.environ['ROOT'], 'scripts'))
from rev2_cpsat_benchmark import parse_rmat, solve_cpsat_rt, pin_cpus
pin_cpus("0")
items = {x[0]: x for x in parse_rmat(os.path.join(os.environ['ROOT'], 'results/revision/phase1_holdout_337.rmat'))}
name, N, M, _T_old, dst, dtt = items['room_s10006_w1']
r15 = solve_cpsat_rt(N, M, dst, dtt, 15, budget_ms=30000.0, pruned=True, workers=1)
r16 = solve_cpsat_rt(N, M, dst, dtt, 16, budget_ms=30000.0, pruned=True, workers=1)
out = {'instance': name, 'T15': r15, 'T16': r16}
with open(os.path.join(os.environ['ROOT'], 'results/revision/phase3_room10006_cpsat_check.json'), 'w') as f:
    json.dump(out, f, indent=2)
print("CP-SAT room_s10006_w1 T=15:", r15['effective_outcome'], f"({r15['total_ms']:.2f}ms)")
print("CP-SAT room_s10006_w1 T=16:", r16['effective_outcome'], f"({r16['total_ms']:.2f}ms)")
assert r15['effective_outcome'] == 'certified_by_route_relaxation'
assert r16['effective_outcome'] == 'relaxation_feasible'
print("INDEPENDENT CP-SAT PROOF CONFIRMED: L_route(room_s10006_w1) = 16!")
EOF

echo "=== ALL PHASE 3 COMPUTATIONS COMPLETE ==="
