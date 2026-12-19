# Two five-step infeasibility proofs

The logged six-step paths for random-map seeds 41001 and 41009 supply the feasible upper bounds in Table S22. A separate verification run regenerated the two five-step formulas and emitted binary DRAT proofs. This check did not change the original solver records or timing results.

From the archive root, `make verify-proofs` builds the included checker with GCC in a temporary directory and checks both archived proofs against their DIMACS inputs. The expected result is two lines reading `s VERIFIED`. The checker comes from [DRAT-trim](https://github.com/marijnheule/drat-trim/tree/2e3b2dc0ecf938addbd779d42877b6ed69d9a985). Its [license](src/LICENSE.txt) accompanies the source. In backward mode it can report ignored deletions of unit clauses. The full verification logs are included.

To regenerate both formulas and proofs with CaDiCaL 1.7.4, run the following commands. Set `--prefix` to the desired installation prefix and optionally supply `--lib` with the full path to the static library.

```sh
python3 -B fleet40/proofs/src/prove.py fleet40 reproduced/proofs --prefix /usr
bash fleet40/proofs/src/verify.sh reproduced/proofs reproduced/checks
for n in random_41001 random_41009; do
    cmp fleet40/proofs/data/$n.cnf reproduced/proofs/$n.cnf
done
```

The script instruments a copy of the same C++ model, intercepting all eight clause-emission sites. It checks the horizon, variable and clause counts against the archived solver transcript and uses the preceding six-step plan only as a phase preference. It also validates that plan. The proof establishes infeasibility of the supplied Boolean formula. Section S6 gives the mathematical argument connecting this formula to collision-free coverage and justifies the additional visit-order constraints.
