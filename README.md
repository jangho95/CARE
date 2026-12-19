# CARE

CARE checks whether a given multi-robot coverage plan has the shortest possible makespan. If the plan takes $U$ steps, CARE tests whether the robots could cover all targets in $U-1$ steps with collisions ignored. An infeasible test proves optimality. A feasible assignment in the relaxation may still involve collisions. If the search reaches a resource limit, the result is undecided.

This repository contains the solver, benchmark inputs, recorded runs and reproduction scripts for *Post-hoc Optimality Certification via Collision-Relaxed Assignment and Routing for Multi-Robot Coverage* by JangHo Seo and Joonwoo Lee, Kyungpook National University.

## Check the results

Run these commands on Linux with GNU Make, Python 3.12 and GNU coreutils.

~~~sh
git clone https://github.com/jangho95/CARE.git
cd CARE
make verify-hashes
make verify-primary
make reproduce-tables
~~~

The primary check reads the [recorded holdout runs](results/holdout/holdout_raw_primary.csv). The initial bounds certified 23 of 360 plans. CARE certified 249 of the remaining 337, bringing the total to 272. After the improvement loop, 343 windows had a plan with proven optimal makespan.

The table generator checks 30 LaTeX files against [the reference hashes](integrated/revision_tables.sha256) and writes them to `TIST/paper/2nd_round/generated_rev2/`. The routing bounds for the 360 windows go to `reproduced/holdout_bounds.csv`.

## Build and test the solver

The reference build used GCC 13.3 with C++17. The graph routines are included in [third_party/lacam2](third_party/lacam2). The regression test compares the solver decisions and improvement outcomes with the recorded results on all 360 windows.

~~~sh
make -j4 all
make unit-selftest
make regression-gate-360
~~~

## Reproduce individual studies

| Study | Command | Records and methods |
| --- | --- | --- |
| Holdout routing bounds | `make verify-holdout-bounds` | [Bound reconstruction](integrated/README.md) |
| Short solver budgets and supplier pilot | `make verify-decisions` | [Budget trials](decisions/README.md) |
| Reseeding, target distributions and route checks | `make verify-followup` | [Paired comparisons](followup/README.md) |
| Public solver, target placement and node limits | `make verify-controlled` | [Controlled trials](controlled/README.md) |
| Plans for 500 robots and 500 targets | `make verify-fleet` | [Plan and bound checks](fleet40/README.md) |
| Two five-step infeasibility proofs | `make verify-proofs` | [DRAT verification](fleet40/proofs/README.md) |
| Execution traces and estimated checking costs | `make verify-integrated` | [Calculations](integrated/README.md) |

The proof check requires GCC. To redraw the figures and recompute the confidence intervals, install the plotting dependencies and run the following commands.

~~~sh
python3 -m venv .venv
source .venv/bin/activate
python3 -m pip install numpy scipy matplotlib==3.10.8
make reproduce-figures
make reproduce-intervals
~~~

The [reference environment](environment/versions.txt) lists the versions of OR-Tools and HiGHS used for fresh solver comparisons. Use a separate checkout for new measurements. Some benchmark scripts write to the original result paths.

## Files and checksums

[SHA256SUMS](SHA256SUMS) covers this checkout. The [execution manifests](results/revision/provenance_locks) record the files used during measurement, including earlier source versions and compiled binaries. The original SCF diagnostic manifests are stored there as `scf_inputs.sha256` and `scf_outputs.sha256`. The diagnostic scripts check the copies for this checkout.

In the paper, Table 10 compares route-check timing on 782 instances. Table S24 gives bounds for six holdout windows. The [original study plan](followup/original/route_design.md) uses the earlier number S24 for the timing comparison.

See [LICENSE](LICENSE) for the authors' copyright and third-party notices.
