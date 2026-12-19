# Threshold-solver component ablation

Same 337 root-uncertified fixed-operating-point windows; T=U-1; 1 s cap.
Undecided outcomes remain failures. Conclusive truth-value mismatches: 0.

| variant | certified | feasible | undecided | runtime p50/p95 ms | nodes p50/p95 | exact-route calls p50/p95 |
|---|---:|---:|---:|---:|---:|---:|
| Full solver | 249 | 87 | 1 | 0.124/6.843 | 15/101 | 623/5275 |
| No pair pre-pruning | 249 | 87 | 1 | 0.106/6.736 | 15/101 | 630/5673 |
| Static target order | 119 | 64 | 154 | 101.807/292.010 | 1500407/5000001 | 4124031/14568260 |
| No Held--Karp memoization | 248 | 87 | 2 | 0.199/25.076 | 15/101 | 623/5275 |
