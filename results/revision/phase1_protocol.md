# Phase 1 Frozen Protocol — Representative-Scale Exact Solver Comparison

- **Frozen Date**: 2026-12-10
- **Hardware**: AMD Ryzen 9 9950X3D (16 physical cores, 32 threads; logical CPUs `0,2,4,6,8,10,12,14` are 8 distinct physical cores with zero SMT sibling sharing).
- **Software Versions**:
  - CARE `rev2`: `bin/coverage_lacam2_rev2` (`g++ 13.3`, `-O2 -std=c++17`)
  - OR-Tools CP-SAT: `9.15.6755` in `.venv_rev2` (Python 3.12, `scipy 1.17.1`, `highspy`)

## 1. Unified Timing, Deadline, and Memory Accounting
- **Total solver time**:
  $$t_{\mathrm{total}} = t_{\mathrm{build/preprocess}} + t_{\mathrm{solve}} + t_{\mathrm{witness\ validation}}$$
  measured **after** independent witness validation completes.
- **Common BFS distance-matrix construction** (`dbuild_ms`) is recorded separately in `*_meta.csv`; solver-specific preprocessing (CARE singleton/pair domains; CP-SAT model construction) is included in $t_{\mathrm{total}}$.
- **Strict effective deadline**: Any result with $t_{\mathrm{total}} > \text{budget}$ is classified as `undecided_timeout_postcheck` (raw outcome retained as diagnostic column).
- **Error separation**: `MODEL_INVALID` aborts immediately (never merged into timeout).
- **Presolve separation**: CP-SAT `UNKNOWN` with `branches == 0` and `conflicts == 0` is flagged as `stopped_in_presolve = 1`.
- **Per-instance Peak RSS**: Measured via isolated fresh subprocess per instance reading `/proc/self/status` `VmHWM` right before exit (`rss_mode = isolated_proc_vmhwm`).
- **Conclusive mismatch abort rule**: Any pair of solvers returning opposite conclusive verdicts (`certified_by_route_relaxation` vs. `relaxation_feasible`) on the same instance triggers an immediate verification abort.

## 2. Solver Arms & CPU Affinity
| Arm | Pruning Description | Threads / Affinity | Budgets |
| :--- | :--- | :--- | :--- |
| `CARE rev2` | Singleton + pair cuts + incremental exact HK | 1 thread, CPU `0` | 1 s, 30 s |
| `CP-SAT pruned (1T)` | Singleton ($d(s_i,t)\le T$) + symmetric pair cuts + exact directed arc pruning ($d(s_i,u)+d(u,v)\le T$) | 1 worker, CPU `0` | 1 s, 30 s |
| `CP-SAT unpruned (1T)` | Full $N\times M$ assignment + all target arcs, no threshold pruning | 1 worker, CPU `0` | 1 s (on 337 holdout) |
| `CP-SAT pruned (8W)` | Same pruned formulation (parallel portfolio sensitivity, NOT matched-resource) | 8 workers, CPUs `0,2,4,6,8,10,12,14` | 1 s (on 337 holdout) |

## 3. Frozen Evaluation Sets (Hashes in `results/revision/phase1_hashes.sha256`)
1. **D2 Exact-Reference** (`phase1_d2.rmat`, 96 instances): Re-validated with 0 conclusive mismatches (96/96 exact match vs. `L_route`).
2. **Sentinel Dev Set** (`phase1_sentinel.rmat`, 33 root-uncertified windows at $N=30, W=40$): Tuning & presolve check complete (0 mismatches; CP-SAT pruned 1s: 28/33 conclusive, 0 presolve stops; 30s: 33/33 conclusive; unpruned 1s: 0/33 conclusive).
3. **Fixed-Operating-Point Holdout** (`phase1_holdout_337.rmat`, 337 root-uncertified windows at $N=30, W=40$).
4. **Pre-Specified Stratified Hard Subset** (`phase1_hard_subset.rmat`, 172 root-uncertified instances, selection seed `20261210` over manifests only):
   - `practical_high_rho`: 32 instances ($N \in \{10,20\}, W \in \{50,60\}$, 2/cell × 4 cells × 4 maps)
   - `load_boundary`: 32 instances (`scaling_manifest_kmax_long.txt`, 1/cell × 8 cells × 4 maps)
   - `extension_wide_W`: 48 instances ($W \in \{80,96,128\}, N \in \{30,60\}$, 2/cell × 6 cells × 4 maps)
   - `large_fleet`: 60 instances (all 15 $(N,W)$ cells up to $(500,500)$, 1/cell × 15 cells × 4 maps)
