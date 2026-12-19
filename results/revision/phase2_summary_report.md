# Phase 2 Formal Summary Report — Suppliers, Target Distribution, and Stopping-Gate Value

## 1. Experiment B-1: Incumbent Supplier Sensitivity (Frozen 360 Holdout Windows)
- **Hard Soundness Sanity Gate**: `U_sup < L_route` violations = **0**, `CARE cert ⇔ U_sup == L_route` mismatches = **0**, `U_reseed <= U_ab <= U_a` violations = **0** → **100% PASS**

| Supplier | Valid /360 | Mean $U$ (valid) | Mean $U-L_{\text{route}}$ | Root-Cert (/360) | Route-Cert (/root-unc.) | Direct Cert (/360) | Undecided | Post-Improv. Opt (/360) | Plan p50 / p95 (ms) | CARE p50 / p95 (ms) |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Seed A (greedy PIBT) | 360/360 (100.0%) | 37.79 | 14.59 | 19 (5.3%) | 77/341 (22.6%) | **96/360 (26.7%)** | 3 | **283/360 (78.6%)** | 1.5 / 12.3 | 0.49 / 18.21 |
| Seed A+B (frozen baseline) | 360/360 (100.0%) | 23.07 | 0.32 | 23 (6.4%) | 249/337 (73.9%) | **272/360 (75.6%)** | 1 | **345/360 (95.8%)** | 6.3 / 26.3 | 0.12 / 6.64 |
| Seed A+B+reseed (≤10, 1s) | 360/360 (100.0%) | 22.00 | 0.08 | 25 (6.9%) | 313/335 (93.4%) | **338/360 (93.9%)** | 0 | **353/360 (98.1%)** | 53.6 / 190.1 | 0.08 / 3.37 |
| CTS-CBS proxy (2s) | 360/360 (100.0%) | 24.27 | 2.36 | 20 (5.6%) | 77/340 (22.6%) | **97/360 (26.9%)** | 0 | **290/360 (80.6%)** | 4.4 / 34.2 | 0.46 / 9.85 |
| LaCAM* adaptation (2s) | 360/360 (100.0%) | 26.34 | 4.42 | 10 (2.8%) | 65/350 (18.6%) | **75/360 (20.8%)** | 0 | **258/360 (71.7%)** | 2216.3 / 2257.3 | 0.57 / 25.30 |

- **LaCAM* adaptation (2s anytime) timing breakdown**: valid=360/360, mean first-$U$=26.48 → final-$U$=26.34; first-plan p50/p95=0.0/1.0 ms, internal search p50/p95=2001.0/2001.0 ms, total return p50/p95=2216.3/2257.3 ms, validator p50/p95=0.03/0.08 ms, >2s returns=350/360.

## 2. Experiment B-2: Paired Target-Distribution Sensitivity (Clustered vs. Uniform, Seeds 50000–50009)
*(4 maps × 10 seeds × 3 rolling snapshots = 120 windows per distribution; paired cohorts share identical start configurations `POS`.)*

| Distribution | Scope | Windows | Mean $U$ | Root-Cert (/N) | Route-Cert (/root-unc.) | Direct Cert (/N) | Undecided | Post-Improv. Opt (/N) | CARE p50 / p95 (ms) |
| :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| **clustered** | **ALL** | 120 | 23.04 | 8 (6.7%) | 90/112 (80.4%) | **98/120 (81.7%)** | 0 | **117/120 (97.5%)** | 0.11 / 4.91 |
| clustered | warehouse | 30 | 19.67 | 3 (10.0%) | 21/27 (77.8%) | 24/30 (80.0%) | 0 | 29/30 (96.7%) | 0.12 / 6.61 |
| clustered | room | 30 | 19.40 | 1 (3.3%) | 22/29 (75.9%) | 23/30 (76.7%) | 0 | 29/30 (96.7%) | 0.17 / 4.91 |
| clustered | random | 30 | 14.73 | 4 (13.3%) | 21/26 (80.8%) | 25/30 (83.3%) | 0 | 29/30 (96.7%) | 0.05 / 0.40 |
| clustered | den520d | 30 | 38.37 | 0 (0.0%) | 26/30 (86.7%) | 26/30 (86.7%) | 0 | 30/30 (100.0%) | 0.15 / 7.02 |
| **uniform** | **ALL** | 120 | 45.41 | 37 (30.8%) | 27/83 (32.5%) | **64/120 (53.3%)** | 0 | **98/120 (81.7%)** | 0.10 / 0.19 |
| uniform | warehouse | 30 | 35.70 | 8 (26.7%) | 3/22 (13.6%) | 11/30 (36.7%) | 0 | 24/30 (80.0%) | 0.12 / 0.20 |
| uniform | room | 30 | 32.87 | 8 (26.7%) | 6/22 (27.3%) | 14/30 (46.7%) | 0 | 21/30 (70.0%) | 0.10 / 0.16 |
| uniform | random | 30 | 24.70 | 11 (36.7%) | 5/19 (26.3%) | 16/30 (53.3%) | 0 | 26/30 (86.7%) | 0.09 / 0.15 |
| uniform | den520d | 30 | 88.37 | 10 (33.3%) | 13/20 (65.0%) | 23/30 (76.7%) | 0 | 27/30 (90.0%) | 0.04 / 0.16 |

## 3. Experiment B-3(a): Paired Stopping Gate — Blind Reseed vs. CARE-Gated Reseed (337 root-uncertified, 3 AB/BA trials)

| Budget Mode | Arm | Total Time (med of 3 trials, s) | Time Saved | Downstream Calls | Proven-Opt (/337) | Mean Final $U$ | Improved Windows | Overruns |
| :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| matched_downstream | blind | 24.86 s | -- | 337/337 | 0/337 (0.0%) | 21.561 | 71 | 0 |
| matched_downstream | care_gated | 7.33 s | **-17.53 s (70.5%)** | 88/337 | 249/337 (73.9%) | 21.561 | 71 | 0 |
| matched_total | blind | 24.75 s | -- | 337/337 | 0/337 (0.0%) | 21.561 | 71 | 0 |
| matched_total | care_gated | 7.21 s | **-17.54 s (70.9%)** | 87/337 | 249/337 (73.9%) | 22.457 | 70 | 1 |
- **Honest overhead disclosure (`matched_total`, trial 0)**: windows where CARE time deduction led to strictly worse final $U$ than blind reseed = **1/337** (strictly better = 0/337).

## 4. Experiment B-3(b): Paired Stopping Gate — Blind vs. CARE-Gated Warm-Seeded Anytime LaCAM* (2 s, 337 root-uncertified, AB/BA)

| Arm | Total Wall-Clock (s) | Net Time Saved | LaCAM* Calls | Proven-Opt (/337) | Opt Source (CARE / LaCAM*) | Mean Final $U$ | Improved Windows | Overruns (>2s) |
| :--- | ---: | ---: | ---: | ---: | :--- | ---: | ---: | ---: |
| blind | 740.4 s | -- | 337/337 | **0/337 (0.0%)** | 0 / 0 | 21.813 | 3 | 337 |
| care_gated | 193.9 s | **-546.5 s (73.8%)** | 88/337 | **249/337 (73.9%)** | 249 / 0 | 21.813 | 3 | 88 |
- **Quality parity (`blind` vs `care_gated` 2s LaCAM*)**: gated worse=0/337, gated better=0/337, tie=337/337.
