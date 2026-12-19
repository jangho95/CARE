# Supporting calculations and trace checks

Run `make verify-integrated` from the archive root with Python 3.11 or later. The target uses only archived records and the Python standard library.

## Estimated cost of checking before reseeding

The command `python3 integrated/cost_table.py` writes the Table S28 LaTeX source to standard output. It matches the 337 holdout identifiers and thresholds before combining the reference runs, short-budget comparisons and three unconditional reseeding trials. Each of the 81 combinations retains the full downstream allowance on windows without a certificate. The checks include the difference from measured CARE totals and the solver-only sensitivity. Shared-budget trials have a different allocation rule and are excluded.

## Execution and queue traces

The plan and query logs record the window on the room map with demand seed 10006 and window index 1. The first log records the two initial plans and candidate moves. The second also records the sequence of assignments and the subset limit. The trace checker reconstructs the plans on the supplied map, checks moves and conflicts, and recomputes target visits. It checks the asynchronous queue records, replays them with execution intervals and compares the resulting report with `diagnostic.log`. Neither check starts a new benchmark.

## Table 5

The 30-second SCF-MILP row for 172 hard queries counts first attempts. The 32 load-boundary records contain no retries. In the other 140 records an instance with a positive crash count contributes an unresolved first attempt. The first attempts therefore comprise 57 certificates, 20 verified relaxed assignments, 82 timeouts and 13 abnormal exits. The timing and memory fields are blank because the affected records contain only the final process measurements. With fresh budgets on retries, five more instances were resolved (Table S9). Source records and solver binaries used for the experiments have not changed.

## Execution notes

The benchmark driver passed arguments to the witness verifier in the wrong order in the first discarded batch. The second treated abnormal exits as explicit allocation failures and recorded the address-space limit as measured memory. The protocol was amended before the reported batch. An additional diagnostic recorded 70 returns under a debugger without an abnormal exit. A separate serial diagnostic reproduced abnormal exits with and without the limit. In the controlled follow-up, pauses between timed inputs in repetitions 1 and 23 did not cause any input to be measured twice.

## Routing bounds on the holdout

Run `python3 integrated/holdout_bounds.py` to reconstruct the window-level evidence from archived results. The 359 numerical values from the original analysis and the interval for the room window at seed 10006, index 1, remain unchanged. The separate CP-SAT checks at 15 and 16 close that interval at 16. The program joins all records by map, demand seed and window index. The 272 initial matches, 71 further matches in the main loop and 11 additional matches in the reseeding study give 354 distinct windows. Among 88 initially uncertified plans, 82 have a shorter plan attaining the bound. One other window has a shorter validated plan above the bound. Six optimal values remain open.

For a new timing-dependent replay of the historical bisection alone, build `make bin/coverage_lacam2` and run `python3 scripts/holdout_incumbent_gap.py`. It derives the bounds implied by the primary and confirmation records, then calls the threshold solver on the 17 remaining windows with a 30-second allowance per query. New files go under `reproduced/`. This optional replay does not replace the archived measurements used in the paper. The 30-file reproduction command requires no solver replay.
