# Phase 4 (Option A — Final Experiment Batch) Frozen Protocol

- **Freeze Date**: 2026-12-11 (prior to executing any Option A experiment)
- **Hard Experiment Freeze Rule**: No further experiments after Option A completes. All existing Phase 0–3 binaries, CSVs, and hash locks remain strictly untouched.
- **CPU Pinning**: Single-threaded, strictly pinned to physical Core 0 (`CPU 0`), executed sequentially (zero CPU contention).
- **Binary**: `src/coverage_lacam2_phase4.cpp` → `bin/coverage_lacam2_phase4` (strictly additive on top of `coverage_lacam2_phase3.cpp`; must pass mandatory 360/360 holdout regression gate against `results/analysis/holdout_deadline_confirmation.csv` before running Experiments 1–2).

---

## Experiment 1: Time-to-Proof on All 249 CARE Route-Certified Holdout Windows
- **Objective**: Directly quantify how often and how quickly the collision-aware exact `(Q,S)` solver (`CovLaCAM::solve`, the exact same implementation that proved optimality on 90/96 small D2 grids in 10 s and 0/337 holdout windows in 2 s) can certify optimality when given a 30 s budget on the 249 holdout windows that CARE certified in <1 s.
- **Population**: ALL 249 CARE route-certified holdout windows (from locked `holdout_deadline_confirmation.csv`, zero sub-sampling).
- **Conditions**:
  - Identical starts, targets, validated frozen Seed A+B incumbent $U$, and root bounds (`max_amst`).
  - No CARE certificate or witness is provided to `CovLaCAM::solve`.
  - Budget: 30,000 ms internal search budget per window on CPU 0.
  - Primary metric: strictly `exact_status == "optimal"` (OPEN exhausted) and wall-clock `return_ms` (right-censored at 30,000 ms if `exact_status != "optimal"`). Do NOT count `best_U == L_route` as proved by `CovLaCAM::solve`.
  - **Mandatory Soundness Abort Gate**: If `CovLaCAM::solve` ever finds a validated plan with `best_U < U_incumbent` on any CARE-certified window, immediately abort (`exit 2`).
- **Output**: `results/revision/phase4_ttp249.csv`
- **Interpretation guard**: Conditional on the 249 CARE-certified windows; never generalized as an unconditional speedup over all 360 windows.

## Experiment 2: Large-Fleet Uncertified Bound-Gap ($U - L_{\mathrm{route}}$) & Failure Analysis
- **Objective**: Directly address Reviewer 3 Weakness #3 (*"representative uncertified instances from both the main and large-scale experiments"*) on the large-fleet suite ($N \le 500, W \le 500$).
- **Pre-Specified Sample (`results/revision/phase4_largefleet_sample.csv`)**:
  - Generated solely from locked `results/extension/agent_scale_raw.csv` using fixed seed `20261211` BEFORE running bisection.
  - Stratified across all 15 `(N, W)` cells (both fixed-$W$ and $W/N=1$ families): up to 2 `relaxation_feasible` per cell (30 instances) + up to 2 `undecided_timeout` per cell with timeouts (13 instances) = **43 instances**.
- **Conditions**:
  - Wide-mask `route_judge_g` binary search over $[L_{\mathrm{root}}, U_{\mathrm{orig}}]$ under a **strict 30,000 ms TOTAL per-instance bisection wall-clock budget** (passing `remaining_ms` to each threshold call).
  - Records exact $L_{\mathrm{route}}$ (if $L_{\mathrm{lo}} == L_{\mathrm{hi}}$) or proven relaxation interval $[\ell_r, u_r]$, bound gap $U - L_{\mathrm{route}} \in [U - u_r, U - \ell_r]$, `dom_mean`, `dom_max`, `max_k`, `bisection_steps`, `bisection_ms`, and `bisection_term` (`exact`, `timeout`, `hk_limit`).
  - Also runs a 1 s wide-mask randomized reseeding check (up to 5 restarts of `searched_route_seed_w`, independently validated via `validate_plan_w`) to test whether any incumbent drops to $L_{\mathrm{route}}$ (certifying $\mathrm{OPT} = L_{\mathrm{route}}$ if $U_{\mathrm{reseed}} = \ell_r = u_r$; otherwise reporting $\mathrm{OPT} \in [\ell_r, \min(U_{\mathrm{orig}}, U_{\mathrm{reseed}})]$ honestly without overclaiming exact $\mathrm{OPT}$ separation).
- **Output**: `results/revision/phase4_largefleet_gap43.csv`

## Experiment 3: Hard 172 SCF-MILP Completion (Remaining 140 Instances, 1 s & 30 s)
- **Objective**: Complete SCF-MILP evaluation across all 172 instances of the pre-specified Hard Subset (combining with locked `load_boundary` 32 at 1 s and 30 s) under both 1 s and 30 s budgets to eliminate any table asymmetry or strawman concern.
- **Population**: Remaining 140 instances of `phase1_hard_subset.rmat` (`practical_high_rho` 32, `extension_wide_W` 48, `large_fleet` 60).
- **Conditions**:
  - Identical Gavish–Graves SCF-MILP formulation + threshold pruning + 2-stage Root LP pre-check (`check_lp=True`) in HiGHS 1.14.0 on CPU 0 (`scripts/rev2_scf_hard140_benchmark.py`).
  - Isolated per-instance subprocess with strict **4,096 MB `RLIMIT_AS` memory limit** and `VmHWM` peak RSS measurement.
  - Explicit termination-cause separation: `certified_by_route_relaxation`, `relaxation_feasible`, `undecided_build_timeout`, `undecided_solve_timeout`, `undecided_mem_limit`.
  - **Mandatory Consistency Gate**: 0 conclusive mismatches against CARE and CP-SAT at both 1 s and 30 s.
- **Outputs**: `results/revision/phase4_hard140_scf_1s.csv`, `results/revision/phase4_hard140_scf_30s.csv`

---

## Protocol Amendment — Experiment 3 Only (2026-12-11 12:10 KST)

Post-execution auditing of Experiment 3 identified three runner defects in earlier runs:
1. **Run 1 (`verify_witness` signature bug & full-`.rmat` worker load)**: Fixed prior to Run 2 (single-instance `--single-rmat` isolation and aligned `solve_ms = lp_ms + mip_ms`); Run 1 CSVs were overwritten prior to establishing `results/revision/invalidated/`.
2. **Run 2 (archived intact under `results/revision/invalidated/phase4_hard140_scf_{1s,30s}_run2_crash_misclass.csv`)**: Independent repeat testing on `room_N20_W60_s20001` revealed intermittent abnormal subprocess terminations (`SIGABRT`/`SIGSEGV`; root cause not diagnosed) of the solver process (`HiGHS 1.14.0` / `highspy`) even without `RLIMIT_AS` (normal execution used ~195 MB RSS / ~301 MB VM and certified in 5.7–5.9 s). Run 2 erroneously classified these aborts as `undecided_mem_limit` and substituted `rss_mb = 4096.0`.

**Amended Experiment 3 Rules (applied strictly before Run 3 execution):**
- **Explicit crash vs. OOM classification**:
  - `undecided_mem_limit` is recorded **only** on explicit out-of-memory exceptions (`MemoryError`, `std::bad_alloc`, or `cannot allocate memory`).
  - Non-OOM abnormal subprocess terminations (`SIGABRT`, `SIGSEGV`, or other non-zero exit codes) are classified separately as `crashed`, logging `attempts`, `crashes`, `last_rc`, and `stderr_tail` per row.
- **No fabricated RSS**: `rss_mb` is recorded strictly from measured `/proc/self/status` `VmHWM` on normally returning worker processes; any process that crashes, hits OOM, or exceeds the outer hard wall timeout leaves `rss_mb` blank (`""`, reported as undetermined rather than `4096.0` or `0.0`). `RLIMIT_AS = 4096 MB` is reported separately as a virtual address-space cap, not a measured RSS.
- **Fresh-process crash retry rule**: Any `crashed` attempt is retried in a fresh isolated worker subprocess up to **5 retries** (at most 6 total attempts), recording exact `attempts`, `crashes`, `last_rc`, and `stderr_tail` (including prior crash diagnostics even when a subsequent retry succeeds).
- **Clean teardown margin**: Outer subprocess wall timeout is set to `max(20 s, budget + 30 s)` so HiGHS post-limit cleanup finishes and reports `VmHWM` cleanly.
- **Mandatory Post-Run Gates**: (i) `0` conclusive mismatches against CARE and CP-SAT at both 1 s and 30 s, and (ii) `0` remaining `crashed` instances after retries. All retried HiGHS crashes are transparently disclosed in the Supplementary Material.
- Experiments 1 (`phase4_ttp249.csv`) and 2 (`phase4_largefleet_gap43.csv`) are completely unaffected and remain locked.
