# Paired diagnostic of SCF worker exits

This follow-up is conditional on earlier failures. It neither estimates the failure rate on new instances nor revises Table 5. All 360 scheduled invocations are retained. Original attempts and time limits remain unchanged. Frozen before the first diagnostic invocation on 13 December 2026 KST.

## Design

* For each of the 13 non-boundary instances retried in the final 30 s batch, run 10 pairs. For the separate earlier reproducer room_N20_W60_s20001, run 50 pairs. That instance returned normally on the first attempt of the final batch. Report groups separately.
* Each pair compares a 4096 MiB address-space limit with no process address-space limit. The latter still shares the host memory resources. Alternate AB and BA within each instance and reverse the starting arm on alternate lanes. The schedule fixes all assignments, independently of future outcomes. No retries and no stopping on a particular count.
* Run the unchanged single-matrix worker with HiGHS 1.14.0, one thread, 30 s including construction, and an external 60 s cleanup watchdog. Use a fresh process per invocation. Pin each instance to a separate physical core (logical CPUs 0,2,...,26), paired conditions on the same CPU sequentially. Different instances can run concurrently. The trials are diagnostic only and do not support speed comparisons.
* Record signal, return code, stderr, wall time, worker measurements when returned, and observed maxima of VmPeak and VmHWM sampled from procfs approximately every 50 ms. Samples can miss the final interval. Never substitute the cap for memory usage. Check affinity and address-space limit during the run.
* Primary description reports counts of spontaneous signal exits per condition and group, plus per-instance paired counts. Separate explicit memory failures, watchdog events and Python errors. Compare conclusive outcomes with archived references where available. Non-reproduction does not establish causation. No independence or rate generalization is assumed.
* Outside the schedule, use GDB on the earlier reproducer without the process limit for up to 50 starts or until the first SIGABRT or SIGSEGV. If none is observed, try the instance with most uncapped signal exits (ties by schedule) for up to 20 starts. Preserve the first available stack and a local core if possible. Distribute only sanitized stack information. The detection site alone cannot locate the underlying defect.

## Reproduction

From the archive root run `python3 scripts/rev2_scf_diagnostic.py --out /tmp/scf-replay` with a new path. Use `--cpus 0` for a sequential replay on CPU 0 or specify a list of available logical CPUs. Compare the assigned cells and outcomes, allowing nondeterministic exits. Checksums of input files are relative to the package root.
