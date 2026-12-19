# Holdout random-reseed counterfactual

Post-hoc diagnostic. The reseed arm receives up to 10 independent searched-route attempts and the same 1 s outer cap, but no threshold-judge or route-witness guidance. It is therefore a deliberately strong control.

| metric | CARE witness-guided loop | random reseed |
|---|---:|---:|
| improved windows | 72/337 | 71/337 |
| total makespan reduction | 94 | 388 |

Paired overlap: both 60, CARE-only 12, reseed-only 11, neither 254.
Late-return rows discarded by the reseed arm: 0.
