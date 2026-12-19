# Phase 2 Frozen Protocol — Supplier Sensitivity, Target Distribution, and Practical Gate Value

- **Frozen Date**: 2026-12-10
- **Phase 1 Lock Preserved**: `bin/coverage_lacam2_rev2`, `src/coverage_lacam2_rev2.cpp`, `results/revision/phase1_hashes.sha256`, and `results/revision/phase1_outputs_hashes.sha256` remain strictly untouched.
- **Phase 2 Binary**: `bin/coverage_lacam2_phase2` (`src/coverage_lacam2_phase2.cpp`, `g++ 13.3`, `-O2 -std=c++17`), leaving the certification kernel identical to `coverage_lacam2_rev2`. Mandatory 360-window holdout regression gate must pass 360/360 before any Phase 2 run.
- **CPU Affinity**: Single-threaded execution pinned to physical Core 0 (`CPU 0`, `sched_getcpu() == 0`).

---

## 1. Experiment B-1: Incumbent Supplier Sensitivity Ladder (Same Frozen 360 Windows)
- **Instances**: Frozen 360 holdout windows (`results/holdout/holdout_manifest.txt`, 4 maps × 30 seeds `10000–10029` × 3 rolling windows, $N=30, W=40$). Every supplier solves the **exact same 360 start/target configurations**.
- **Suppliers (5)**:
  1. `seed_a`: Greedy min-max assignment + nearest-neighbor routing + PIBT executor.
  2. `seed_ab`: Frozen two-candidate baseline (`min(Seed A, 8-restart Seed B)`).
  3. `seed_ab_reseed`: Initialized from `seed_ab`, plus up to 10 reseeding attempts under 1 s cap (`'X'` stream), guaranteeing $U_{\mathrm{A+B+reseed}} \le U_{\mathrm{A+B}} \le U_{\mathrm{A}}$.
  4. `cts_cbs`: In-house adapted assign-then-CBS proxy (2 s budget), returning a full collision-free plan verified by independent `validate_plan_w`.
  5. `lacam_anytime`: In-house LaCAM\*-based anonymous free-terminal makespan coverage adaptation (`CovLaCAM::solve(2000)`, unseeded `warm_cost=-1`, 2,000 ms internal anytime budget, independently validated via `validate_plan_w`). Separately logs `plan_first_ms`, `plan_first_U`, `plan_search_ms`, `plan_return_ms`, `plan_validate_ms`, and `plan_over_cap`.
- **Denominators & Separation**:
  - **Primary common denominator**: `/360` (failed/timeout plans remain in `/360` as uncertified).
  - **Secondary supplier-specific denominator**: `/root-uncertified` (recomputed per supplier).
  - **Strict separation**: Plan-unchanged initial direct certification (`T = U_sup - 1`, 1 s cap) vs. post-improvement optimal termination (1 s whole-loop cap, ≤10 iters).
- **Hard Soundness Sanity Gate**: Cross-checked against locked exact $L_{\mathrm{route}}$ (`results/analysis/holdout_incumbent_gap.csv`, 359 exact + 1 interval): assert $U_{\mathrm{sup}} \ge L_{\mathrm{route}}$ on every validated plan and `CARE direct certified ⇔ U_sup == L_route` (modulo any undecided cap).

---

## 2. Experiment B-2: Paired Target-Distribution Sensitivity (Clustered vs. Uniform, 240 Windows)
- **Unused Revision Seed Band**: **`50000–50009`** (disjoint from all prior bands: `1–30`, `9980–9992`, `10000–10029`, `20000–20014`, `30000–30009`, `40000–40002`, `41000–41009`).
- **Design**: 4 maps × 10 seeds × 3 rolling snapshots = **120 Clustered + 120 Uniform = 240 windows** at $N=30, W=40$.
- **Paired Start Control**: For each `(map, seed, win)`, Clustered and Uniform share the **EXACT SAME start configuration `POS`** (from the clustered rolling trajectory), isolating target-distribution effects from start-position drift.
- **Nature of Study**: Descriptive sensitivity study with **no pass/fail threshold**; all outcomes reported regardless of direction, with `/120` and `/root-uncertified` denominators and initial certification separated from post-improvement optimality.
- **Pre-Execution Lock**: Manifest (`results/revision/phase2_dist_manifest.txt`) generated and SHA256-locked BEFORE running CARE (`phase2_dist_exec`).

---

## 3. Experiment B-3: Paired Practical Value — CARE as an Exact Stopping Gate
Both studies run on the 337 root-uncertified holdout windows (root verifier applied identically to both arms) on CPU `0` using `bin/coverage_lacam2_phase2`:

1. **B-3(a) `Blind Reseed` vs. `CARE-Gated Reseed`**:
   - **Controls**: Identical `'X'` reseeding RNG stream, 3 repeated trials with alternating arm order (`trial 0: AB`, `trial 1: BA`, `trial 2: AB`), reporting median across trials.
   - **Two budget conditions**:
     - `matched_downstream`: 10 attempts / 1,000 ms cap when downstream is called (measures eliminated downstream calls & compute).
     - `matched_total`: 1,000 ms total wall-clock cap per window (`care_gated` allocates `max(0, 1000 - care_ms)` to reseeding; measures net quality & optimality rate under identical total compute).
   - **Metrics**: Total wall-clock time, downstream call count, proven-optimal rate, final makespan, improved windows, deadline overruns.
2. **B-3(b) `Blind Anytime LaCAM* (2s)` vs. `CARE-Gated Anytime LaCAM* (2s)`**:
   - Both warm-seeded with the frozen `Seed A+B` incumbent plan; alternating `AB/BA` arm order per window across all 337 root-uncertified windows.
   - `blind`: runs warm-seeded `CovLaCAM::solve(2000)` on all 337 windows.
   - `care_gated`: runs CARE (`U-1`, 1,000 ms) first → stops immediately if certified; otherwise runs warm-seeded `CovLaCAM::solve(max(0, 2000 - care_ms))` under matched 2,000 ms total budget.
   - **Metrics**: Total wall-clock time, downstream LaCAM\* call count, proven-optimal rate (`care` vs `lacam_exhaust`), final makespan, improved windows, overruns.
