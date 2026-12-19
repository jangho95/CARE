# Process exits in the single-commodity flow solver

## Scope

The original 30 s run on the 140 non-boundary hard cases had 17 abnormal exits on 13 cases. The hard set also includes 32 boundary cases. Across all 172, 77 decisions were conclusive on the first attempt and 82 after recovery. Each fresh worker received its own budget. Only the last returning worker supplied the published time and memory measurements. Elapsed times for aborted attempts are unavailable.

This follow-up retains the original decisions. The sample includes all 13 retried cases and one additional case reported to have failed earlier. That additional case returned normally on the first attempt of the final benchmark. The question was whether an abnormal exit would recur with or without the 4 GiB process address-space limit.

## Scheduled pairs

The fixed schedule in `schedule.csv` assigns 10 pairs per retried case and 50 pairs to the separate case. Each worker used one thread and a fresh process. The ordering of the two conditions alternated. Different cases could run concurrently. The study was designed to observe process exits. Wall times should not be compared with the serial benchmark.

| Group | Address-space limit | Runs | Normal exits | Certificates | Relaxed witnesses | Undecided |
|---|---|---:|---:|---:|---:|---:|
| 13 retried cases | 4 GiB | 130 | 130 | 10 | 30 | 90 |
| 13 retried cases | No process limit | 130 | 130 | 10 | 31 | 89 |
| Separate case | 4 GiB | 50 | 50 | 50 | 0 | 0 |
| Separate case | No process limit | 50 | 50 | 50 | 0 | 0 |

All 360 runs passed the affinity and process-limit checks. There were no signal exits, watchdog interventions, explicit allocation failures or Python errors. All 181 conclusive decisions agreed with available archived decisions. In 179 pairs the two outcomes agreed. In pair 8 for `random_N10_W50_s20004`, the limited process returned undecided and the unlimited process returned a checked relaxed witness. The worker uses the label `undecided_solve_timeout` for solver returns without a conclusion as well as for late decisions. The paired record does not retain the native solver status, so that label alone cannot establish a deadline overrun.

Across these cases, the largest sampled virtual peaks were 1,969.33 MiB with the limit and 1,969.31 MiB without it. The respective largest worker-reported resident peaks were 587.60 and 580.25 MiB. The virtual peaks come from periodic procfs samples and may omit the final interval. They do not describe the processes that aborted in the original run.

## Separate debugger observations

No uncapped process in the paired test exited by signal. The tie rule therefore selected the first retried instance in schedule order as the second debugger case. The following 70 uncapped observations are recorded separately in `debugger.csv`. They are excluded from the paired counts.

| Case | GDB starts | Normal exits | Worker result |
|---|---:|---:|---|
| `room_N20_W60_s20001` | 50 | 50 | 50 certificates |
| `random_N10_W50_s20004` | 20 | 20 | 20 relaxed witnesses |

For each start, the debugger ran a new worker with the same single-instance input and 30 s budget. Both workers selected logical CPU 28. For the second case the launcher also pinned the debugger before library imports. GDB 15.1 ran in batch mode with network symbol lookup disabled and address randomization left enabled. The debugger requested a backtrace of up to 42 frames and a local core on a stopped process. All processes exited normally, so there was no crash stack or core to examine.

To reconstruct the debugger inputs, use `make_inputs` and `command` from `scripts/rev2_scf_diagnostic.py` with a new scratch directory, the instance name, CPU 28 and `cap_mib=0`. The invocation used the following options before the command returned by `command`.

```sh
gdb -q -nx -batch -ex 'set debuginfod enabled off' -ex 'set disable-randomization off' \
  -ex 'set print thread-events off' -ex 'set print frame-arguments none' \
  -ex run -ex 'bt 42' -ex 'generate-core-file scf.core' --args ...
```

## Interpretation and audit

Neither condition reproduced the earlier abnormal exits. The cause remains unresolved. These selected, repeated runs do not establish a population failure rate or a causal effect of the memory limit.

From the archive root, run the checks below. The first three verify the inputs, raw paired records and derived files. The last recomputes the grouped counts and tests paired assignments and reference agreement. The debugger file contains sanitized outcomes only.

```sh
sha256sum -c results/revision/scf_diagnostic/inputs.sha256
sha256sum -c results/revision/scf_diagnostic/records.sha256
sha256sum -c results/revision/scf_diagnostic/outputs.sha256
python3 scripts/rev2_audit_scf_diagnostic.py
```
