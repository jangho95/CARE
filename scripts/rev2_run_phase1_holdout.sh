#!/usr/bin/env bash
set -euo pipefail

ROOT="$(cd "$(dirname "$0")/.." && pwd)"
PY="$ROOT/.venv_rev2/bin/python"
BENCH="$ROOT/scripts/rev2_cpsat_benchmark.py"
BIN="$ROOT/bin/coverage_lacam2_rev2"
RMAT="$ROOT/results/revision/phase1_holdout_337.rmat"
OUT="$ROOT/results/revision"

echo "=== [1/6] Holdout 337: CARE rev2 (1s, CPU 0, isolated RSS) ==="
"$PY" "$BENCH" --care-bin "$BIN" --matrix "$RMAT" --out "$OUT/phase1_holdout337_care_1s.csv" --budget-ms 1000 --cpus 0

echo "=== [2/6] Holdout 337: CARE rev2 (30s, CPU 0, isolated RSS) ==="
"$PY" "$BENCH" --care-bin "$BIN" --matrix "$RMAT" --out "$OUT/phase1_holdout337_care_30s.csv" --budget-ms 30000 --cpus 0

echo "=== [3/6] Holdout 337: CP-SAT pruned (1s, 1T, CPU 0, isolated RSS) ==="
"$PY" "$BENCH" --matrix "$RMAT" --out "$OUT/phase1_holdout337_cpsat_pruned_1s.csv" --budget-ms 1000 --workers 1 --cpus 0 --isolate-rss

echo "=== [4/6] Holdout 337: CP-SAT pruned (30s, 1T, CPU 0, isolated RSS) ==="
"$PY" "$BENCH" --matrix "$RMAT" --out "$OUT/phase1_holdout337_cpsat_pruned_30s.csv" --budget-ms 30000 --workers 1 --cpus 0 --isolate-rss

echo "=== [5/6] Holdout 337: CP-SAT unpruned (1s, 1T, CPU 0, isolated RSS) ==="
"$PY" "$BENCH" --matrix "$RMAT" --out "$OUT/phase1_holdout337_cpsat_unpruned_1s.csv" --budget-ms 1000 --unpruned --workers 1 --cpus 0 --isolate-rss

echo "=== [6/6] Holdout 337: CP-SAT pruned (1s, 8W, CPUs 0,2,4,6,8,10,12,14, isolated RSS) ==="
"$PY" "$BENCH" --matrix "$RMAT" --out "$OUT/phase1_holdout337_cpsat_pruned_8w_1s.csv" --budget-ms 1000 --workers 8 --cpus 0,2,4,6,8,10,12,14 --isolate-rss

echo "=== ALL 6 HOLDOUT 337 ARMS COMPLETE ==="
