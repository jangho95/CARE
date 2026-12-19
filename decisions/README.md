# Short budgets and supplier integration

The short-budget measurements use the same distance matrices as main Table 5. The pilot uses a separate development sample. Neither study selects new cases based on the results. The original protocol and preflight digests describe the execution workspace. The distributed scripts use paths relative to this archive. Run the commands below from the archive root.

## Reproduce the results

`make verify-decisions` uses Python 3.10 or later and the standard library. It checks each measured row against the saved order and the original matrix headers. It checks conclusive outcomes against the 1 s and 30 s records, validates all pilot paths, and reproduces the manuscript counts. Files under `data/` are observed records. The keys h and d denote the holdout and the stratified hard subset.

```sh
python3 -B decisions/summarize.py --write reproduced/decisions
python3 -B decisions/figure.py reproduced/decisions/fig_budget.pdf
```

The figure requires Matplotlib and uses Liberation Sans (3.10.8 for the reference Matplotlib build). Font availability can affect the output bytes. The labels give the median counts at 50 ms on the holdout and 250 ms on the hard subset. The CSV `generated/paired.csv` gives every trial and the intersections between solvers. Trial 0 is the single archived 1,000 ms comparison from Table 5. Each other budget has three measured trials per cohort. Compute the median and range across the three counts per method. Both certificates and verified relaxed witnesses count. A late or incomplete response leaves the case undecided. Times exclude process startup and construction of the shared distances. The clock covers solver preparation, solving and witness checks. Table S19 separately projects certificate retention from the original CARE run.

The 20 pilot manifests come from the first five development windows on each map. An in-house adapter links OR-Tools Routing to the unmodified LaCAM* solver from lacam2 revision 61a4c40ce91ce18c06eb2fe070aa9f1951eecb8d (see third_party/lacam2/LICENCE.txt). The supplier has a 5 s budget. The separate CARE call receives 1 s if needed. The integration threshold was 18 valid plans by 5 s and no invalid path or abnormal exit. Certificate counts were descriptive. Table 6 excludes the pilot.

The post hoc comparison in Supplementary Section S7 is descriptive. The pilot used the recorded starts and targets of each development window, not a sequence of new windows generated from the pilot trajectories. The primary objective of OR-Tools Routing matches the minimum longest route in CARE's collision relaxation. The pipeline also breaks ties by total distance and runs a collision-aware solver. The two suppliers are compared on makespan and direct certification only.

The summary script writes one row per window in generated/pilot_comparison.csv. It checks the complete inputs against results/pilot/sentinel_manifest.txt. For Seed A+B, equality with the root bound certifies two plans. For the other 18, the script joins the archived one-second CARE outcomes in phase1_sentinel_care_1s.csv by name and checks the fingerprint, bound and threshold against phase1_sentinel_meta.csv. A shorter plan means the pipeline achieved a lower makespan than Seed A+B. The independent pilot path check runs before the comparison.

## Optional fresh runs

Build the archive binaries and the stage wrapper first. Use a Linux host with logical CPU 0 available and OR-Tools 9.15.6755 in the active Python environment. Each run writes to a new directory. Runtimes, returned paths and decisions close to a deadline can vary. The smoke option runs the first pair in the saved order. The full budget option runs all 12,216 measured calls.

```sh
make all pilot-wrapper
python3 -B decisions/run.py smoke reproduced/smoke
python3 -B decisions/run.py pilot reproduced/pilot
python3 -B decisions/run.py budget reproduced/new-budget
```
