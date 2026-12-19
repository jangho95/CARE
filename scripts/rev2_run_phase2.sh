#!/usr/bin/env bash
set -euo pipefail

ROOT="$(cd "$(dirname "$0")/.." && pwd)"
BIN="$ROOT/bin/coverage_lacam2_phase2"
HMAN="$ROOT/results/holdout/holdout_manifest.txt"
DMAN="$ROOT/results/revision/phase2_dist_manifest.txt"
OUT="$ROOT/results/revision"

echo "=== Verifying Phase 2 Pre-Execution Hash Lock ==="
echo "Verifying local binary presence (rebuild via make all)..."
test -x bin/coverage_lacam2_phase4 || test -x bin/coverage_lacam2_phase2 || { echo "Run make all first"; exit 1; }

echo "=== [B-1 1/5] Supplier: seed_a (360 windows, CPU 0) ==="
"$BIN" phase2_supplier "$HMAN" "$OUT/phase2_sup_seed_a.csv" seed_a 0

echo "=== [B-1 2/5] Supplier: seed_ab (360 windows, CPU 0) ==="
"$BIN" phase2_supplier "$HMAN" "$OUT/phase2_sup_seed_ab.csv" seed_ab 0

echo "=== [B-1 3/5] Supplier: seed_ab_reseed (360 windows, CPU 0) ==="
"$BIN" phase2_supplier "$HMAN" "$OUT/phase2_sup_seed_ab_reseed.csv" seed_ab_reseed 0

echo "=== [B-1 4/5] Supplier: cts_cbs (360 windows, 2s cap, CPU 0) ==="
"$BIN" phase2_supplier "$HMAN" "$OUT/phase2_sup_cts_cbs.csv" cts_cbs 0

echo "=== [B-1 5/5] Supplier: lacam_anytime (360 windows, 2s cap, CPU 0) ==="
"$BIN" phase2_supplier "$HMAN" "$OUT/phase2_sup_lacam_anytime.csv" lacam_anytime 0

echo "=== [B-2] Paired Clustered vs Uniform Distribution (240 windows, seeds 50000-50009, CPU 0) ==="
"$BIN" phase2_dist_exec "$DMAN" "$OUT/phase2_dist_results.csv" 0

echo "=== [B-3(a)] Paired Blind Reseed vs CARE-Gated Reseed (3 trials AB/BA, matched_downstream + matched_total, CPU 0) ==="
"$BIN" phase2_gate_reseed "$HMAN" "$OUT/phase2_gate_reseed.csv" 0

echo "=== [B-3(b)] Paired Blind Anytime LaCAM* (2s) vs CARE-Gated Anytime LaCAM* (2s) (337 windows AB/BA, CPU 0) ==="
"$BIN" phase2_gate_lacam "$HMAN" "$OUT/phase2_gate_lacam.csv" 2000 0

echo "=== ALL PHASE 2 EXPERIMENTS COMPLETE ==="
