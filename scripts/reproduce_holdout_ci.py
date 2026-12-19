#!/usr/bin/env python3


from __future__ import annotations

import csv
import random
import sys
from collections import defaultdict
from pathlib import Path

B = 10000
BOOT_SEED = 20260817
MAPS = ["warehouse", "room", "random", "den520d"]


def rate_ci(clusters, B, rng):
    if not clusters:
        return (float("nan"), float("nan"))
    vals = []
    for _ in range(B):
        c = s = 0
        for _ in range(len(clusters)):
            k, d = clusters[rng.randrange(len(clusters))]
            c += k
            s += d
        vals.append(c / s if s else 0.0)
    vals.sort()
    return (vals[int(0.025 * B)], vals[min(B - 1, int(0.975 * B))])


def main() -> int:
    root = Path(__file__).resolve().parents[1]
    inputs = root / "results" / "holdout"
    out = root / "reproduced" / "holdout_intervals.csv"
    exp_d, exp_v = "0", "4"
    with (inputs / "holdout_raw_primary.csv").open(newline="") as raw:
        rows = list(csv.DictReader(raw))
    man_p = inputs / "holdout_manifest.txt"

    man_keys, fail_windows = [], 0
    for l in man_p.read_text().splitlines():
        if l.startswith("WIN "):
            f = l.split()
            man_keys.append((f[1], f[2], f[3]))
        elif l.startswith("WINFAIL"):
            fail_windows += 1
        elif l.startswith("RUNFAIL"):
            fail_windows += 3
    raw_keys = [(r["map"], r["seed"], r["win"]) for r in rows]
    if len(set(raw_keys)) != len(raw_keys):
        print("ABORT: duplicate raw keys", file=sys.stderr)
        return 1
    if raw_keys != man_keys:
        print("ABORT: raw keys do not match manifest keys/order", file=sys.stderr)
        return 1
    total_windows = len(rows) + fail_windows
    for r in rows:
        if r["disp_cpu"] != exp_d:
            print("ABORT: dispatcher CPU mismatch", file=sys.stderr)
            return 1
        if r["root_cert"] == "0" and r["verif_cpu"] != exp_v:
            print("ABORT: verifier CPU mismatch", file=sys.stderr)
            return 1
        if r["root_cert"] == "0" and r["cold_match"] != "1":
            print("ABORT: cached-D vs cold rebuild mismatch", file=sys.stderr)
            return 1

    den = [r for r in rows if r["root_cert"] == "0"]
    if total_windows != 360 or fail_windows or len(den) != 337:
        raise ValueError("Primary holdout count mismatch")
    rng = random.Random(BOOT_SEED)
    agg = defaultdict(lambda: [0, 0])
    for r in den:
        k = (r["map"], r["seed"])
        agg[k][1] += 1
        if r["judge_outcome"] == "certified_by_route_relaxation":
            agg[k][0] += 1
    cl_all = [tuple(v) for _, v in sorted(agg.items())]
    cl_map = defaultdict(list)
    for (m, s), v in sorted(agg.items()):
        cl_map[m].append(tuple(v))
    results = []
    for label, clusters in [("pooled", cl_all)] + [(m, cl_map[m]) for m in MAPS]:
        lo, hi = rate_ci(clusters, B, rng)
        successes = sum(pair[0] for pair in clusters)
        size = sum(pair[1] for pair in clusters)
        results.append([label, successes, size, f"{100*successes/size:.1f}",
                        f"{100*lo:.1f}", f"{100*hi:.1f}"])
        print(f"{label}  {successes}/{size}  95% CI [{100*lo:.1f}%, {100*hi:.1f}%]")
    out.parent.mkdir(exist_ok=True)
    temp = out.with_suffix(".tmp")
    with temp.open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(["map", "certified", "eligible", "percent", "lower_pct", "upper_pct"])
        writer.writerows(results)
    temp.replace(out)
    return 0


if __name__ == "__main__":
    sys.exit(main())
