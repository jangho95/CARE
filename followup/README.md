# Follow-up studies and sensitivity to execution conditions

Run these commands in the archive root with Python 3.10 or later. They leave the archived data intact.

~~~sh
make verify-hashes
make verify-followup
make -j2 followup-checks
python3 -B followup/reproduce.py --write reproduced/study
~~~

The first analysis checks the input keys, paired outcomes and comparisons underlying the added results. It verifies Tables 7, 10, S23 and S25 and the study macros against the files in generated/. It also verifies the original complete route witnesses by grid BFS. The build target compiles two C++17 programs using the same solver translation units and runs the route tests on the small reference set. See original/protocol.md for the two matched comparisons. The first launch stopped before collecting outcomes. The full analysis uses the subsequent completed run.

## Original trials

The following commands remeasure these conditions and require logical CPU 0. Choose fresh output names. The trial totals and near-deadline outcomes can vary by machine. The paper uses the archived observations. The 250 ms allowance was chosen after the holdout. Only the fresh-seed set evaluates the policy on new inputs.

~~~sh
mkdir -p reproduced
taskset -c 0 bin/policy_study gate results/holdout/holdout_manifest.txt reproduced/holdout.csv
taskset -c 0 bin/policy_study gate followup/original/fresh_manifest.txt reproduced/fresh.csv
taskset -c 0 bin/policy_study cross followup/original/cross_input.txt reproduced/cross.csv
taskset -c 0 bin/route_checks measure followup/original/schedule.txt reproduced/routes.csv
~~~

The timing comparison used 782 practical inputs. The resource limits were 1 second including validation, five million search nodes and 20 targets per exact subset. Inputs were screened before timing for the possibility of 21 pairwise compatible targets. All three variants retain the singleton and pair filters. A is the original CARE implementation. B checks the modified route immediately before branching. C checks routes only at complete assignments and backtracks within the same search. The schedule balances positions over three runs. See original/input_screen.csv and original/measurements.csv. Main Table 10 uses the original five-million-node limit. See [the design and historical ledgers](original/route_design.md). Table S27 reports a separate follow-up test with and without that limit.

## How to read the records

The 105 compressed CSVs in records/ contain all 661,800 accepted input observations. The added columns repeat, batch and case_key identify the run number, scheduling mode and input key. Original trial numbers may be zero-based. The index gives the number of original measurements included in each series. Original runs determine the main estimates. Each remaining run reused the same inputs. The serial and exclusive batches ran without other benchmark jobs. Parallel scheduling allowed six jobs on distinct logical CPUs, and regression jobs used a separate two-core arrangement. The concurrent fleet diagnostics used CPU 8 and the original flow study used CPU 0. parallel_flow.csv counts other jobs at launch. The raw timestamps are observations of the measured environment.

- 001–010 contain development and small reference checks.
- 011–018 cover the holdout. 019–024 cover hard cases. IDs 023 and 024 contain the 32 boundary cases, with the other 140 in 049 and 050.
- 025–031 cover suppliers and placement. 032–037 contain the stopping policies, with blind 032–034 matched to 035–037.
- 038–041 contain the original practical ablation. 042–044 concern gap estimates. 045–048 cover the continuous relaxations.
- 051–052 contain the conditional proof search and the 43-case sample.
- 053 and 055 contain the 13 selected SCF cases with and without a 4 GiB limit. Runs 1–10 were part of a concurrent diagnostic. Runs 11–25 ran one process at a time in alternating paired order. The original separate case, 054 and 056, already had 50 runs under each setting. The archive's earlier report and verification script cover only the original diagnostic. The serial checks are in followup/reproduce.py. The partial recovery log retry_events.csv records the later scheduler's events. These overlap the crash fields in some benchmark records. They must not be added to the diagnostic counts.
- 057–062 contain the holdout replay and the new-seed policies. 063–066 cross supply and distribution. 067–082 contain paired shorter budgets. 083 is the two-solver pilot.
- 084–089 cover fleet and flow checks. Flow runs reused the original plans and lower-bound intervals. One previously proved case required no flow call. 090–092 are flow reference tests. 093–099 are regression checks.
- 100–102 contain the small route-check tests and 103–105 the practical route-check comparisons.

The compressed files are normalized copies of the accepted records. Internal source labels and original input IDs are retained for matching. The distribution manifest covers the files in this archive. The benchmark host, working directories, dashboard and scheduler are not required to reproduce the tables.
