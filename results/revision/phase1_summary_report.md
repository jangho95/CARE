# Phase 1 Formal Summary Report — CARE vs. OR-Tools CP-SAT

> **Reporting conventions**: Medians use standard `statistics.median` (midpoint for even $n$); p95 uses nearest-rank (`ceil(0.95*n)`). All CP-SAT arms use default OR-Tools 9.15.6755 parameters (untuned). `pruned` applies CARE's singleton/pair filters plus exact directed arc pruning ($d(s_i,u)+d(u,v)\le T$), isolating search-engine efficiency. Process-level isolated `VmHWM` for Python/OR-Tools includes ~87–92 MB interpreter/library baseline overhead; peak scaling memory (`max RSS`) reflects solver memory growth.

## 1. Fixed-Operating-Point Holdout (337 root-uncertified windows, N=30, W=40)
- Pairwise conclusive mismatches across all 6 arms: **0**

| Arm | Cert | Feas | Undec (TO / HK) | Conclusive | p50 (ms) | p95 (ms) | Mean (ms) | RSS p50 / max (MB) | Zero-branch UNKNOWN |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| CARE rev2 (1s, 1T) | 249 | 87 | 1 (1/0) | 99.7% | 0.13 | 7.13 | 5.80 | 3.8 / 16.8 | 0 |
| CARE rev2 (30s, 1T) | 249 | 87 | 1 (0/1) | 99.7% | 0.12 | 6.64 | 56.70 | 3.8 / 123.8 | 0 |
| CP-SAT pruned (1s, 1T) | 246 | 84 | 7 (7/0) | 97.9% | 44.51 | 350.37 | 94.07 | 97.9 / 178.1 | 1 |
| CP-SAT pruned (30s, 1T) | 248 | 87 | 2 (2/0) | 99.4% | 44.51 | 347.68 | 295.52 | 97.9 / 218.3 | 0 |
| CP-SAT unpruned (1s, 1T) | 13 | 0 | 324 (324/0) | 3.9% | 1001.23 | 1003.56 | 959.90 | 162.4 / 178.1 | 37 |
| CP-SAT pruned (1s, 8W) | 249 | 86 | 2 (2/0) | 99.4% | 35.01 | 185.35 | 60.74 | 112.0 / 188.6 | 1 |

## 2. Instance-Wise Paired Speedup (Jointly Solved Instances)
| Evaluation Set | Budget | Jointly Solved | CARE Faster | Median Paired Speedup | Min Paired Speedup |
| :--- | :--- | ---: | ---: | ---: | ---: |
| Holdout 337 (vs 1T pruned) | 1 s | 330 | 330/330 | **226.2×** | 1.97× |
| Holdout 337 (vs 8W pruned) | 1 s | 335 | 332/335 | **200.5×** | 0.19× |
| Holdout 337 (vs 1T pruned) | 30 s | 334 | 334/334 | **227.8×** | 1.95× |
| Hard 172 (vs 1T pruned) | 1 s | 65 | 65/65 | **150.5×** | 2.43× |
| Hard 172 (vs 1T pruned) | 30 s | 107 | 104/107 | **134.5×** | 0.53× |

## 3. Pre-Specified Stratified Hard Subset (172 instances, seed 20261210)
- Pairwise conclusive mismatches across all 4 arms: **0**

### 3.1 Pooled (172 instances)
| Arm | Cert | Feas | Undec (TO / HK) | Conclusive | p50 (ms) | p95 (ms) | Mean (ms) | RSS p50 / max (MB) | Zero-branch UNKNOWN / Build-TO |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| CARE rev2 (1s, 1T) | 57 | 65 | 50 (50/0) | 70.9% | 33.58 | 1039.25 | 365.50 | 6.2 / 64.5 | 0 / 0 |
| CARE rev2 (30s, 1T) | 62 | 75 | 35 (3/32) | 79.7% | 33.64 | 16084.90 | 2529.24 | 6.2 / 151.8 | 0 / 0 |
| CP-SAT pruned (1s, 1T) | 42 | 26 | 104 (104/0) | 39.5% | 908.11 | 1013.95 | 665.46 | 111.2 / 326.6 | 35 / 4 |
| CP-SAT pruned (30s, 1T) | 51 | 64 | 57 (57/0) | 66.9% | 2103.90 | 30020.14 | 12247.47 | 122.8 / 1553.3 | 0 / 0 |

- **1s CARE vs 30s CP-SAT**: 122/172 vs 115/172 (discordant 22 vs 15, exact McNemar $p=0.324$) → comparable conclusive rate at 30× smaller budget.
- **30s CARE vs 30s CP-SAT**: 137/172 vs 115/172 (both=107, CARE-only=30, CP-SAT-only=8, neither=27; exact McNemar $p=0.00047$).
- **CP-SAT-only 8 cases at 30s**: CP-SAT outcomes = `{'relaxation_feasible': 8}`; CARE 30s termination causes = `{'undecided_hk_limit': 7, 'undecided_timeout_postcheck': 1}`. (Note: these 8 cases are all relaxation-feasible witnesses, not 8 additional optimality certificates; union 145/172 = 84.3% reflects two independent 30s runs, not a single 30s portfolio.)

### 3.2 Per-Stratum Breakdown (Hard 172)

#### Stratum: `practical_high_rho` (32 instances)
| Arm | Cert | Feas | Undec (TO / HK) | Conclusive | p50 (ms) | p95 (ms) | RSS p50 / max (MB) | Zero-branch UNKNOWN / Build-TO |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| CARE rev2 (1s, 1T) | 20 | 9 | 3 (3/0) | 90.6% | 1.57 | 1003.39 | 3.8 / 63.7 | 0 / 0 |
| CARE rev2 (30s, 1T) | 20 | 10 | 2 (0/2) | 93.8% | 1.55 | 3871.44 | 3.8 / 123.8 | 0 / 0 |
| CP-SAT pruned (1s, 1T) | 18 | 3 | 11 (11/0) | 65.6% | 185.03 | 1002.00 | 102.8 / 113.6 | 1 / 0 |
| CP-SAT pruned (30s, 1T) | 19 | 8 | 5 (5/0) | 84.4% | 181.70 | 30002.63 | 103.1 / 145.2 | 0 / 0 |
- 30s overlap (`practical_high_rho`): both=26, CARE-only=4, CP-SAT-only=1, neither=1

#### Stratum: `load_boundary` (32 instances)
| Arm | Cert | Feas | Undec (TO / HK) | Conclusive | p50 (ms) | p95 (ms) | RSS p50 / max (MB) | Zero-branch UNKNOWN / Build-TO |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| CARE rev2 (1s, 1T) | 8 | 0 | 24 (24/0) | 25.0% | 1002.36 | 1021.41 | 16.8 / 63.8 | 0 / 0 |
| CARE rev2 (30s, 1T) | 13 | 0 | 19 (0/19) | 40.6% | 4060.93 | 17644.30 | 123.5 / 123.9 | 0 / 0 |
| CP-SAT pruned (1s, 1T) | 1 | 1 | 30 (30/0) | 6.2% | 1001.08 | 1010.45 | 107.0 / 116.9 | 5 / 0 |
| CP-SAT pruned (30s, 1T) | 4 | 3 | 25 (25/0) | 21.9% | 30001.05 | 30014.17 | 134.3 / 164.6 | 0 / 0 |
- 30s overlap (`load_boundary`): both=4, CARE-only=9, CP-SAT-only=3, neither=16

#### Stratum: `extension_wide_W` (48 instances)
| Arm | Cert | Feas | Undec (TO / HK) | Conclusive | p50 (ms) | p95 (ms) | RSS p50 / max (MB) | Zero-branch UNKNOWN / Build-TO |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| CARE rev2 (1s, 1T) | 13 | 20 | 15 (15/0) | 68.8% | 103.55 | 1068.23 | 9.3 / 63.9 | 0 / 0 |
| CARE rev2 (30s, 1T) | 13 | 26 | 9 (1/8) | 81.2% | 103.83 | 19338.80 | 10.6 / 124.4 | 0 / 0 |
| CP-SAT pruned (1s, 1T) | 7 | 5 | 36 (36/0) | 25.0% | 923.25 | 1007.70 | 118.8 / 239.6 | 16 / 1 |
| CP-SAT pruned (30s, 1T) | 12 | 21 | 15 (15/0) | 68.8% | 4769.06 | 30041.25 | 131.0 / 1286.6 | 0 / 0 |
- 30s overlap (`extension_wide_W`): both=31, CARE-only=8, CP-SAT-only=2, neither=7

#### Stratum: `large_fleet` (60 instances)
| Arm | Cert | Feas | Undec (TO / HK) | Conclusive | p50 (ms) | p95 (ms) | RSS p50 / max (MB) | Zero-branch UNKNOWN / Build-TO |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| CARE rev2 (1s, 1T) | 16 | 36 | 8 (8/0) | 86.7% | 4.68 | 1055.88 | 5.0 / 64.5 | 0 / 0 |
| CARE rev2 (30s, 1T) | 16 | 39 | 5 (2/3) | 91.7% | 4.83 | 16084.90 | 5.0 / 151.8 | 0 / 0 |
| CP-SAT pruned (1s, 1T) | 16 | 17 | 27 (27/0) | 55.0% | 582.55 | 1042.34 | 114.5 / 326.6 | 13 / 3 |
| CP-SAT pruned (30s, 1T) | 16 | 32 | 12 (12/0) | 80.0% | 585.09 | 30037.67 | 114.3 / 1553.3 | 0 / 0 |
- 30s overlap (`large_fleet`): both=46, CARE-only=9, CP-SAT-only=2, neither=3
