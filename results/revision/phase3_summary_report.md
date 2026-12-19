# Phase 3 Formal Diagnostic Report — Stratified Ablation, Complexity, Gaps & SCF-MILP

## 1. Practical Sweep 782-Instance Solver Ablation (Stratified by $\rho$ and $\bar{a}$)
- Outcome-blind $\bar{a}$ quartile cuts: `Q1 <= 2.52`, `Q2 <= 3.18`, `Q3 <= 4.07`, `Q4 > 4.07`.

### 1.1 Pooled (782 root-uncertified instances, 1 s cap)
| Variant | Cert | Feas | Undec (TO / Node / HK) | p50 / p95 (ms) | Nodes p50 / p95 | HK Calls p50 / p95 | HK Cache Hit Rate |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `full` | 553 | 215 | 14 (14/0/0) | 0.07 / 46.75 | 10 / 83 | 533 / 7104 | 97.1% |
| `no_pair` | 552 | 211 | 19 (19/0/0) | 0.06 / 100.01 | 10 / 83 | 567 / 8027 | 96.6% |
| `static_order` | 209 | 116 | 457 (19/430/8) | 201.58 / 507.47 | 5000001 / 5000001 | 10000179 / 14651736 | 100.0% |
| `no_memo` | 550 | 207 | 25 (25/0/0) | 0.11 / 175.85 | 10 / 83 | 533 / 7104 | 0.0% |

### 1.2 Stratified by Workload $\rho = \lceil W/N \rceil$ (Undecided count & p95 runtime ms)
| Stratum (n) | `full` Undec / p95 | `no_pair` Undec / p95 | `static_order` Undec / p95 | `no_memo` Undec / p95 | `full` Cache Hit % |
| :--- | ---: | ---: | ---: | ---: | ---: |
| `rho=1` (284) | 0 (0.0%) / 2.23 | 0 (0.0%) / 2.77 | 162 (57.0%) / 339.12 | 0 (0.0%) / 4.85 | 92.9% |
| `rho=2` (271) | 2 (0.7%) / 25.54 | 2 (0.7%) / 25.91 | 163 (60.1%) / 324.49 | 4 (1.5%) / 63.65 | 98.7% |
| `rho=3` (114) | 3 (2.6%) / 311.33 | 3 (2.6%) / 374.23 | 66 (57.9%) / 507.47 | 5 (4.4%) / 925.15 | 91.0% |
| `rho>=4` (113) | 9 (8.0%) / 1007.20 | 14 (12.4%) / 1007.11 | 66 (58.4%) / 1001.78 | 16 (14.2%) / 1002.50 | 84.9% |

### 1.3 Stratified by Mean Candidate-Domain Size $\bar{a}$ Quartile (Undecided count & p95 runtime ms)
| Stratum (n) | `full` Undec / p95 | `no_pair` Undec / p95 | `static_order` Undec / p95 | `no_memo` Undec / p95 | `full` Cache Hit % |
| :--- | ---: | ---: | ---: | ---: | ---: |
| `Q1 (<= 2.52)` (197) | 2 (1.0%) / 40.63 | 4 (2.0%) / 41.09 | 57 (28.9%) / 619.41 | 7 (3.6%) / 127.11 | 99.2% |
| `Q2 (2.52–3.18)` (195) | 4 (2.1%) / 134.14 | 7 (3.6%) / 132.31 | 108 (55.4%) / 491.20 | 8 (4.1%) / 347.20 | 94.5% |
| `Q3 (3.18–4.07)` (196) | 5 (2.6%) / 55.63 | 5 (2.6%) / 305.12 | 135 (68.9%) / 443.53 | 6 (3.1%) / 707.73 | 95.4% |
| `Q4 (> 4.07)` (194) | 3 (1.5%) / 50.32 | 3 (1.5%) / 81.22 | 157 (80.9%) / 668.91 | 4 (2.1%) / 139.38 | 89.1% |

## 2. Complete 360/360 Holdout Gap Decomposition & Outlier Verification
- **Independent CP-SAT Verification of `room_s10006_w1`**: $R(15)$ = `certified_by_route_relaxation` (43.86 ms), $R(16)$ = `relaxation_feasible` (30.44 ms) + validated plans with $U=16$ (`cts_cbs`, `seed_ab_reseed`, `lacam` loop) ⇒ **$L_{\mathrm{route}} = \mathrm{OPT} = 16$** (all 360/360 exact $L_{\mathrm{route}}$ now known!).
- **Exact `OPT` coverage across 360 holdout windows**: **354/360** exact `OPT` proved (0 cross-supplier disagreements); **collision-relaxation gap $\mathrm{OPT} - L_{\mathrm{route}} = 0$ on 354/354** proved windows.

### 2.1 Remaining 6 Unresolved Holdout Windows — 30 s Warm-Seeded Exact `(Q,S)` Probe
| Window | $U_{\text{frozen}}$ | $L_{\text{root}}$ | $L_{\text{route}}$ | Best $U$ | Proven Interval $[L_{\text{route}}, U]$ | Status | States | Time (ms) |
| :--- | ---: | ---: | ---: | ---: | :--- | :--- | ---: | ---: |
| `warehouse/10000/w0` | 43 | 42 | 42 | 43 | [42, 43] | `suboptimal` | 1758523 | 33510.0 |
| `room/10001/w0` | 32 | 31 | 31 | 32 | [31, 32] | `suboptimal` | 694426 | 31066.0 |
| `room/10015/w2` | 19 | 8 | 18 | 19 | [18, 19] | `suboptimal` | 916317 | 31493.7 |
| `room/10017/w0` | 34 | 28 | 32 | 33 | [32, 33] | `suboptimal` | 503950 | 30890.5 |
| `room/10019/w0` | 18 | 15 | 17 | 18 | [17, 18] | `suboptimal` | 1115462 | 31975.4 |
| `random/10008/w1` | 15 | 6 | 13 | 15 | [13, 15] | `suboptimal` | 1413161 | 32540.0 |

### 2.2 All 5 Suppliers — Complete 360/360 Gap & Post-hoc Ratio $U/L_{\mathrm{route}}$ Diagnostic
*(Post-hoc 30 s bisection + cross-supplier exact $L_{\mathrm{route}}$; diagnostic only, not a 1 s pipeline output.)*
| Supplier | Median $U$ | Mean $U$ | Gap $=0$ | Gap $\le 1$ | Gap $\le 2$ | Median $U/L_{\mathrm{route}}$ | p95 $U/L_{\mathrm{route}}$ | Max $U/L_{\mathrm{route}}$ |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Seed A+B+reseed | 18.0 | 22.00 | 338/360 (93.9%) | 356/360 (98.9%) | 359/360 (99.7%) | 1.000 | 1.045 | 1.15 |
| Seed A+B (frozen) | 18.0 | 23.07 | 272/360 (75.6%) | 337/360 (93.6%) | 355/360 (98.6%) | 1.000 | 1.100 | 19.88 |
| CTS-CBS proxy (2s) | 20.0 | 24.27 | 97/360 (26.9%) | 154/360 (42.8%) | 226/360 (62.8%) | 1.104 | 1.364 | 1.77 |
| Seed A (greedy) | 20.0 | 37.79 | 96/360 (26.7%) | 157/360 (43.6%) | 226/360 (62.8%) | 1.100 | 1.385 | 174.07 |
| LaCAM* adaptation (2s) | 21.0 | 26.34 | 75/360 (20.8%) | 103/360 (28.6%) | 159/360 (44.2%) | 1.167 | 1.600 | 2.00 |

## 3. Paired Clustered vs. Uniform (240 Windows) — Exact $L_{\mathrm{route}}$ & Solver Mechanics
| Distribution | Exact $L_{\mathrm{route}}$ Recovered | Median $U$ | Median $\Delta=U-L_{\mathrm{route}}$ | $\Delta=0$ | $\Delta \le 2$ | Median $\bar{a}$ at $T$ | Median $\max k$ | HK Cache Hit % | CARE p50 / p95 (ms) |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `clustered` | 120/120 | 18.5 | 0.0 | 98/120 (81.7%) | 117/120 (97.5%) | 2.41 | 6.0 | 99.0% | 0.11 / 4.78 |
| `uniform` | 120/120 | 33.5 | 0.0 | 64/120 (53.3%) | 92/120 (76.7%) | 5.22 | 4.0 | 90.9% | 0.11 / 0.19 |

## 4. CARE Gate Timeout-Cap Trade-Off (Holdout 337, `rev2` 1 s isolated runs)
| Gate Cap (ms) | Retained Route Certificates (/249) | Total CARE Time Across 337 Windows (s) |
| ---: | ---: | ---: |
| 1 ms | 225/249 (90.4%) | 0.11 s |
| 5 ms | 243/249 (97.6%) | 0.24 s |
| 10 ms | 245/249 (98.4%) | 0.32 s |
| 50 ms | 246/249 (98.8%) | 0.64 s |
| 250 ms | 249/249 (100.0%) | 1.14 s |
| 1000 ms | 249/249 (100.0%) | 1.89 s |

## 5. Strengthened SCF-MILP (HiGHS) & Root LP Bound Summary
*(Targeted follow-up with HiGHS 1-thread, CPU 0, isolated VmHWM RSS, primal/dual tol 1e-7, MIP tol 1e-6; solver-reported status; 0 conclusive mismatches against CARE & CP-SAT across all tested instances.)*
| Set / Budget | Cert | Feas | Undec | Conclusive | Pruned SCF Root-LP Infeas. | p50 / p95 (ms) | RSS p50 / max (MB) |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| D2 96 (1 s) | 90 | 6 | 0 | 100.0% | **68/96** | 0.95 / 179.02 | 35.5 / 58.9 |
| Sentinel 33 (1 s) | 24 | 0 | 9 | 72.7% | **11/33** | 95.83 / 1031.95 | 46.8 / 138.3 |
| Holdout 337 (1 s) | 224 | 23 | 90 | 73.3% | **113/337** | 129.96 / 1033.06 | 53.3 / 196.9 |
| load_boundary 32 (1 s) | 2 | 1 | 29 | 9.4% | **1/32** | 1016.04 / 1249.08 | 118.6 / 194.4 |
| load_boundary 32 (30 s) | 13 | 2 | 17 | 46.9% | **1/32** | 30012.58 / 30089.87 | 206.1 / 532.2 |
