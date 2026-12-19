#!/usr/bin/env bash
set -euo pipefail

ROOT="$(cd "$(dirname "$0")/.." && pwd)"
PY="$ROOT/.venv_rev2/bin/python"
SCF="$ROOT/scripts/rev2_scf_milp_benchmark.py"
OUT="$ROOT/results/revision"

echo "=== [1/3] SCF-MILP + Root LP: Holdout 337 (1s, 1T, CPU 0, isolated RSS) ==="
"$PY" "$SCF" --matrix "$OUT/phase1_holdout_337.rmat" --out "$OUT/phase1_holdout337_scf_1s.csv" --budget-ms 1000 --cpus 0 --isolate-rss

echo "=== [2/3] SCF-MILP + Root LP: load_boundary 32 (1s, 1T, CPU 0, isolated RSS) ==="
"$PY" "$SCF" --matrix "$OUT/phase1_load_boundary_32.rmat" --out "$OUT/phase1_load_boundary32_scf_1s.csv" --budget-ms 1000 --cpus 0 --isolate-rss

echo "=== [3/3] SCF-MILP + Root LP: load_boundary 32 (30s, 1T, CPU 0, isolated RSS) ==="
"$PY" "$SCF" --matrix "$OUT/phase1_load_boundary_32.rmat" --out "$OUT/phase1_load_boundary32_scf_30s.csv" --budget-ms 30000 --cpus 0 --isolate-rss

echo "=== SCF-MILP BATCH COMPLETE ==="
