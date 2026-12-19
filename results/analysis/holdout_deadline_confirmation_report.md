# Holdout internal-deadline robustness audit

Post-hoc confirmation on the same locked 360-window manifest. The v3.23 raw file remains the primary result.

| quantity | v3.23 locked | internal-deadline confirmation |
|---|---:|---:|
| root certified | 23 | 23 |
| additional route certified | 249 | 249 |
| route feasible | 87 | 87 |
| undecided (failure) | 1 | 1 |
| proven-optimal terminal (root + loop) | 343 | 343 |

Conclusive truth-value changes: 0/360.
Detailed outcome-label changes: 1.
- room/10006/window 1: `undecided_hk_limit` -> `undecided_timeout`

Timing values are run-specific diagnostics and are not used to replace the locked performance measurements.
