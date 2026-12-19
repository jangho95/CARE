#!/usr/bin/env bash
set -euo pipefail

ROOT="$(cd "$(dirname "$0")/.." && pwd)"
PY="$ROOT/.venv_rev2/bin/python"
OUT="$ROOT/results/revision"

echo "=== [1/2] 2x2 LP Ablation on Holdout 337 ({MTZ, SCF} x {unpruned, pruned}, CPU 0) ==="
"$PY" "$ROOT/scripts/rev2_lp_2x2_check.py"

echo "=== [2/2] SCF-MILP 30s on Holdout 337 (1T, CPU 0, isolated RSS) ==="
"$PY" "$ROOT/scripts/rev2_scf_milp_benchmark.py" \
  --matrix "$OUT/phase1_holdout_337.rmat" \
  --out "$OUT/phase1_holdout337_scf_30s.csv" \
  --budget-ms 30000 --cpus 0 --isolate-rss

echo "=== DONE ==="
