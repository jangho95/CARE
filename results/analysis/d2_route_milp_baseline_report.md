# Same-relaxation generic MILP baseline

Post-hoc small-instance exact-reference comparison; 96 instances; identical R(U_seed-1) decisions.
C++ cap 1 s; generic SciPy/HiGHS MILP cap 30 s. Undecided remains failure.

| method | certified | feasible | undecided | truth matches | p50/p95 ms |
|---|---:|---:|---:|---:|---:|
| CARE threshold solver | 90 | 6 | 0 | 96/96 | 0.007/0.083 |
| Generic route MILP | 90 | 6 | 0 | 96/96 | 206.544/1033.686 |
