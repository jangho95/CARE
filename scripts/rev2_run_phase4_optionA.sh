#!/usr/bin/env bash
set -euo pipefail

ROOT="$(cd "$(dirname "$0")/.." && pwd)"
BIN="$ROOT/bin/coverage_lacam2_phase4"
PY="$ROOT/.venv_rev2/bin/python"
OUT="$ROOT/results/revision"

echo "=== [0/4] Phase 4 binary 360-window holdout regression gate (CPU 0) ==="
"$BIN" holdout_exec "$ROOT/results/holdout/holdout_manifest.txt" "$OUT/phase4_regression_360.csv" 0 4
python3 - "$ROOT" << 'EOF'
import csv, sys, os
root = sys.argv[1]
ref = {(r['map'], r['seed'], r['win']): r for r in csv.DictReader(open(os.path.join(root, 'results/analysis/holdout_deadline_confirmation.csv')))}
cur = list(csv.DictReader(open(os.path.join(root, 'results/revision/phase4_regression_360.csv'))))
assert len(cur) == 360
dj = sum(1 for r in cur if r['judge_outcome'] != ref[(r['map'], r['seed'], r['win'])]['judge_outcome'])
dl = sum(1 for r in cur if r['loop_terminal'] != ref[(r['map'], r['seed'], r['win'])]['loop_terminal'])
assert dj == 0 and dl == 0, (dj, dl)
print("Phase 4 binary 360-window Regression Gate: 360/360 PASS (diff_judge=0, diff_loop=0)")
EOF

echo "=== [1/4] Experiment 2: Large-Fleet 43-Instance Bound-Gap Analysis (30s total bisect + 1s reseed, CPU 0) ==="
"$BIN" phase4_largefleet_gap \
  "$ROOT/results/extension/agent_scale_manifest.txt" \
  "$OUT/phase4_largefleet_sample.csv" \
  "$OUT/phase4_largefleet_gap43.csv" \
  30000.0 0

echo "=== [2/4] Experiment 3: Hard-140 SCF-MILP (1s & 30s, 4GB RLIMIT_AS, CPU 0, isolated VmHWM) ==="
"$PY" "$ROOT/scripts/rev2_scf_hard140_benchmark.py" \
  --rmat "$OUT/phase1_hard_subset.rmat" \
  --meta "$OUT/phase1_hard_subset_meta.csv" \
  --out "$OUT/phase4_hard140_scf_1s.csv" \
  --budget-ms 1000 --mem-limit-mb 4096 --cpu 0

"$PY" "$ROOT/scripts/rev2_scf_hard140_benchmark.py" \
  --rmat "$OUT/phase1_hard_subset.rmat" \
  --meta "$OUT/phase1_hard_subset_meta.csv" \
  --out "$OUT/phase4_hard140_scf_30s.csv" \
  --budget-ms 30000 --mem-limit-mb 4096 --cpu 0

python3 - "$ROOT" << 'EOF'
import csv, sys, os
root = sys.argv[1]
CONCL = {'certified_by_route_relaxation', 'relaxation_feasible'}
c30 = {r['name']: r['effective_outcome'] for r in csv.DictReader(open(os.path.join(root, 'results/revision/phase1_hard172_care_30s.csv')))}
p30 = {r['name']: r['effective_outcome'] for r in csv.DictReader(open(os.path.join(root, 'results/revision/phase1_hard172_cpsat_pruned_30s.csv')))}
for tag in ('1s', '30s'):
    rows = list(csv.DictReader(open(os.path.join(root, f'results/revision/phase4_hard140_scf_{tag}.csv'))))
    assert len(rows) == 140
    mism = 0
    for r in rows:
        so = r['effective_outcome']
        k = r['name']
        for rname, ro in (('CARE30', c30[k]), ('CPSAT30', p30[k])):
            if so in CONCL and ro in CONCL and so != ro:
                print('MISMATCH:', tag, k, rname, so, ro)
                mism += 1
    assert mism == 0
    print(f"Hard-140 SCF-MILP ({tag}) consistency check: 0 conclusive mismatches!")
EOF

echo "=== [3/4] Experiment 1: Time-to-Proof on All 249 CARE Route-Certified Holdout Windows (30s CovLaCAM::solve, CPU 0) ==="
"$BIN" phase4_ttp249 \
  "$ROOT/results/holdout/holdout_manifest.txt" \
  "$ROOT/results/analysis/holdout_deadline_confirmation.csv" \
  "$OUT/phase4_ttp249.csv" \
  30000 0

echo "=== [4/4] ALL PHASE 4 OPTION A EXPERIMENTS COMPLETE ==="
