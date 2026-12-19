#!/usr/bin/env bash
set -euo pipefail

ROOT="$(cd "$(dirname "$0")/.." && pwd)"
PY="$ROOT/.venv_rev2/bin/python"
BENCH="$ROOT/scripts/rev2_cpsat_benchmark.py"
BIN="$ROOT/bin/coverage_lacam2_rev2"
RMAT="$ROOT/results/revision/phase1_hard_subset.rmat"
OUT="$ROOT/results/revision"

echo "=== [1/4] Hard Subset 172: CARE rev2 (1s, CPU 0, isolated RSS) ==="
"$PY" "$BENCH" --care-bin "$BIN" --matrix "$RMAT" --out "$OUT/phase1_hard172_care_1s.csv" --budget-ms 1000 --cpus 0

echo "=== [2/4] Hard Subset 172: CARE rev2 (30s, CPU 0, isolated RSS) ==="
"$PY" "$BENCH" --care-bin "$BIN" --matrix "$RMAT" --out "$OUT/phase1_hard172_care_30s.csv" --budget-ms 30000 --cpus 0

echo "=== [3/4] Hard Subset 172: CP-SAT pruned (1s, 1T, CPU 0, isolated RSS) ==="
"$PY" "$BENCH" --matrix "$RMAT" --out "$OUT/phase1_hard172_cpsat_pruned_1s.csv" --budget-ms 1000 --workers 1 --cpus 0 --isolate-rss

echo "=== [4/4] Hard Subset 172: CP-SAT pruned (30s, 1T, CPU 0, isolated RSS) ==="
"$PY" "$BENCH" --matrix "$RMAT" --out "$OUT/phase1_hard172_cpsat_pruned_30s.csv" --budget-ms 30000 --workers 1 --cpus 0 --isolate-rss

echo "=== ALL 4 HARD SUBSET 172 ARMS COMPLETE ==="
