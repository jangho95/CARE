#!/usr/bin/env python3


import csv
import random
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "results/extension/agent_scale_raw.csv"
OUT = ROOT / "results/revision/phase4_largefleet_sample.csv"
SEED = 20261211


def main():
    rows = list(csv.DictReader(open(SRC)))
    buckets = defaultdict(list)
    for r in rows:
        outc = r["effective_outcome"]
        if outc == "relaxation_feasible":
            buckets[(int(r["N"]), int(r["W"]), "feasible")].append(r)
        elif "timeout" in outc or outc.startswith("undecided"):
            buckets[(int(r["N"]), int(r["W"]), "timeout")].append(r)

    rng = random.Random(SEED)
    selected = []
    for key in sorted(buckets.keys()):
        pool = sorted(buckets[key], key=lambda r: (r["map"], int(r["seed"])))
        k = min(2, len(pool))
        picks = rng.sample(pool, k)
        picks.sort(key=lambda r: (r["map"], int(r["seed"])))
        for r in picks:
            selected.append({
                "N": r["N"],
                "W": r["W"],
                "map": r["map"],
                "seed": r["seed"],
                "stratum_kind": key[2],
                "orig_outcome": r["effective_outcome"],
                "U_orig": r["U"],
                "L_root_orig": r["L"],
            })

    OUT.parent.mkdir(parents=True, exist_ok=True)
    with open(OUT, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(selected[0].keys()))
        w.writeheader()
        w.writerows(selected)

    n_f = sum(1 for s in selected if s["stratum_kind"] == "feasible")
    n_t = sum(1 for s in selected if s["stratum_kind"] == "timeout")
    cells = len({(s["N"], s["W"]) for s in selected})
    print(f"Froze {len(selected)} large-fleet uncertified instances across {cells} cells "
          f"(feasible={n_f}, timeout={n_t}, seed={SEED}) -> {OUT}")


if __name__ == "__main__":
    main()
