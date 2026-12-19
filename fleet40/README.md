# Replaying the 500-robot diagnostic

Section 8.2 and Supplement S6 revisit 40 previously studied windows. Each has 500 robots and 500 targets. The one-second outcomes in the main comparison remain fixed. The follow-up used separate budgets and ended at the development stage. See protocol.md for the stopping rule and method.md for the Boolean encoding and timing policy.

## Check the archived run

Run the following from the archive root with Python 3.10 or newer, using the standard library.

```sh
make verify-hashes verify-fleet
python3 -B fleet40/reproduce.py --write reproduced/fleet40
```

The checker reads the raw transcripts, checks all 112 pairs of reference decisions against the archived optima, validates the returned plans on the original graphs, and reconstructs the relaxed and physical bounds. It also checks each retained reseeding improvement. The second command writes both tables and the numerical macros for the paper. Separate [DRAT proof traces and verification instructions](proofs/README.md) cover the two five-step infeasibility results in Table S22. Other negative decisions rely on solver reports.

* `inputs/` and `reseed/` hold the input windows and paths retained during reseeding. `data/attempts.csv` records candidate times.
* `bounds.csv` gives the starting brackets for the relaxed search. `manifest/` holds the networks, incumbent plans and case lists. `raw/` contains solver transcripts. `data/` contains the corresponding decision and timing records.
* `per_case.csv` gives the remaining uncertainty by case. The supplier gap in the original protocol uses the plan at the 60-second checkpoint. Table S22 measures the gap from the initial plan, before reseeding.
* `provenance/` contains the digests recorded in the original workspace. Some paths refer to the original host layout and build products. Use the root SHA256SUMS to check this distribution.

## Optional solver runs

The reference build used a C++17 compiler and CaDiCaL 1.7.4. Provide the header under `$CADICAL_PREFIX/include` and the static library under `$CADICAL_PREFIX/lib/x86_64-linux-gnu`. The default prefix is /usr. Set CADICAL_LIB on the make command line for a different library location. The solver library is a separate dependency.

```sh
make -C fleet40 all
make -C fleet40 reference
```

The second command issues 224 fresh decisions in separate processes. A single fleet case can also be explored from the archive root on Linux with logical CPU 0 available.

```sh
scratch=$(mktemp -d)
taskset -c 0 fleet40/reseed_solver run fleet40/inputs/random_41006.txt "$scratch/paths" short > "$scratch/reseed.log"
taskset -c 0 fleet40/route fleet40/inputs/random_41006.txt 6 8 30000 > "$scratch/route.json"
taskset -c 0 fleet40/flow opt fleet40/manifest/random_41006.net 6 9 60000 > "$scratch/flow.json"
```

The three commands are independent. The last two start from the stored brackets and plan, even if a new reseeding run returns a different plan. The times are in milliseconds. The flow command takes the physical lower bound and a feasible upper bound. The archived fleet run also used a 16 GiB address-space ceiling and a separate watchdog. Actual return times can exceed the decision budget. See method.md for the distinction between accepted results and process return times.
