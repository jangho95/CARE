# Controlled studies in Section S11

We designed these tests after inspecting earlier results. The results in Tables S26 and S27 come from round 1 under the frozen protocol. The original three-run comparison in main Table 10 is a separate experiment. The unit of replication is a timed run on the same inputs. See [run statistics](data/run_statistics.md) for the first observations, medians and ranges. See original/protocol.md for all arms, including their stopping and reporting rules.

## Checking the archived results

From the archive root, run `make verify-controlled` with Python 3.10 or later. It checks the 75 schedules and 90,200 decisions, reconstructs the aggregate tables, checks the 12,000 trace records, and checks route witnesses on the input grids. The 25 schedules are under inputs. The compressed CSV files contain all individual runs and return times. The trace index maps each round and input to the SHA-256 of the gzip file under paths. Byte-identical files share storage. The script also checks the historical fleet comparison in S8, the 50 ms certificate counts and the hard-instance stopping reasons. To write the typesetting fragments elsewhere, run `python3 -B controlled/reproduce.py --write reproduced/controlled`.

From the same root, run `make -j2 controlled-checks` to build the two experimental drivers, check the old 500-robot manifests, regenerate all 120 ordered fleet inputs, and run the small-instance checks. C++17 and the archived graph implementation are required. The two comparison arms use the unmodified header from followup/src. The practically inactive node limit is LONG_MAX. The 20-target subset and one-second limits still apply.

## Fresh measurements

After `make -j2 controlled-build`, use the OR-Tools 9.15.6755 Python environment described in decisions/README.md. The public supplier and threshold query reuse decisions/pilot.py and decisions/measure.py. Pin to logical CPU 0 on Linux and keep other benchmarks idle. Choose a new output directory.

    OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 taskset -c 0 python3 -B controlled/replay.py reproduced/new-run --trials 1

Omit --trials to execute 25 rounds. Add --study public, --study fleet or --study nodes for one comparison. Add --smoke to exercise the first input of each selected comparison. New wall-clock observations will vary. The adapter supplies the same frozen window starts in each replay. The release driver leaves the original measurements untouched.

## Provenance

The original directory stores the preflight and output ledgers from the measurement workspace. These historical ledgers include local relative names and binaries. Use the root SHA256SUMS for the portable archive. The original log shows an input-boundary pause after public window 134 in round 1. A wrapper fixed the reporting module import path. The initial wrapper launch failed before Python started. The corrected wrapper resumed at window 135 with all 134 original rows preserved. The node trial in round 23 paused between inputs from 12:32:07 to 14:00:00 KST. The analysis retains all rounds, including the higher timeout counts in round 22.

The historical scale configuration recorded 16 cells and 640 instances before duplicate removal. The generator includes (128,128) once. The resulting 15 cells and 600 inputs match the manifest and Table S10. To reproduce S8, join cbs_fleet.csv to fleet_sweep.csv by map, N, M and seed. Compare each solved proxy makespan with the smaller of the route and tour costs. One unsolved proxy input remains in the denominator for success.

