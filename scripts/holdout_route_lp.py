#!/usr/bin/env python3


import argparse
import csv
import hashlib
import math
import os
import platform
import time
from collections import Counter

import numpy as np
import scipy
from scipy.optimize import linprog
from scipy.sparse import coo_matrix

import holdout_incumbent_gap as common


ROOT = common.ROOT
CONFIRM = common.CONFIRM
GAP = os.path.join(ROOT, "results/analysis/holdout_incumbent_gap.csv")
GAP_SHA = "65907c9c57662236f8dfbb653fdb8ee2f7cf8ac07538b090da8c09f21b16e04e"
OUT = os.path.join(ROOT, "results/analysis/holdout_route_lp.csv")
REPORT = os.path.join(ROOT, "results/analysis/holdout_route_lp_report.md")


def sha(path):
    return hashlib.sha256(open(path, "rb").read()).hexdigest()


def solve_lp(dst, dtt, threshold, time_limit):

    n, m = len(dst), len(dtt)
    index = {}
    cursor = 0
    for agent in range(n):
        for target in range(m):
            index[("x", agent, target)] = cursor
            cursor += 1
        for target in range(m):
            index[("d", agent, target)] = cursor
            cursor += 1
        for left in range(m):
            for right in range(m):
                if left != right:
                    index[("y", agent, left, right)] = cursor
                    cursor += 1
        for target in range(m):
            index[("z", agent, target)] = cursor
            cursor += 1
    variables = cursor
    bounds = [(0.0, float(m) if key[0] == "z" else 1.0)
              for key, _ in sorted(index.items(), key=lambda item: item[1])]
    equalities = []
    inequalities = []

    def eq(coefficients, rhs):
        equalities.append((coefficients, rhs))

    def le(coefficients, rhs):
        inequalities.append((coefficients, rhs))

    for target in range(m):
        eq({index[("x", agent, target)]: 1.0 for agent in range(n)}, 1.0)
    for agent in range(n):
        for target in range(m):
            coefficients = {
                index[("d", agent, target)]: 1.0,
                index[("x", agent, target)]: -1.0,
            }
            for previous in range(m):
                if previous != target:
                    coefficients[index[("y", agent, previous, target)]] = 1.0
            eq(coefficients, 0.0)
        for left in range(m):
            coefficients = {index[("x", agent, left)]: -1.0}
            for right in range(m):
                if left != right:
                    coefficients[index[("y", agent, left, right)]] = 1.0
            le(coefficients, 0.0)
        le({index[("d", agent, target)]: 1.0 for target in range(m)}, 1.0)
        for target in range(m):
            le({index[("z", agent, target)]: -1.0,
                index[("x", agent, target)]: 1.0}, 0.0)
            le({index[("z", agent, target)]: 1.0,
                index[("x", agent, target)]: -float(m)}, 0.0)
            le({index[("z", agent, target)]: -1.0,
                index[("d", agent, target)]: float(m)}, float(m - 1))
        for left in range(m):
            for right in range(m):
                if left == right:
                    continue
                le({index[("z", agent, right)]: -1.0,
                    index[("z", agent, left)]: 1.0,
                    index[("y", agent, left, right)]: float(m)},
                   float(m - 1))
        cost = {index[("d", agent, target)]: float(dst[agent][target])
                for target in range(m)}
        for left in range(m):
            for right in range(m):
                if left != right:
                    cost[index[("y", agent, left, right)]] = float(dtt[left][right])
        le(cost, float(threshold))

    def matrix(rows):
        rr, cc, vv = [], [], []
        rhs = []
        for row_index, (coefficients, value) in enumerate(rows):
            for column, coefficient in coefficients.items():
                if coefficient:
                    rr.append(row_index)
                    cc.append(column)
                    vv.append(coefficient)
            rhs.append(value)
        return (coo_matrix((vv, (rr, cc)),
                           shape=(len(rows), variables)).tocsr(),
                np.asarray(rhs, dtype=float))

    build_start = time.perf_counter()
    a_eq, b_eq = matrix(equalities)
    a_ub, b_ub = matrix(inequalities)
    build_ms = 1000.0 * (time.perf_counter() - build_start)
    solve_start = time.perf_counter()
    result = linprog(np.zeros(variables), A_ub=a_ub, b_ub=b_ub,
                     A_eq=a_eq, b_eq=b_eq, bounds=bounds, method="highs",
                     options={"time_limit": time_limit})
    solve_ms = 1000.0 * (time.perf_counter() - solve_start)
    outcome = ("feasible" if result.status == 0 else
               "certified" if result.status == 2 else "undecided")
    return outcome, build_ms, solve_ms, result.status, variables, (
        len(equalities) + len(inequalities))


def percentile(values, fraction):
    ordered = sorted(values)
    return ordered[max(0, math.ceil(fraction * len(ordered)) - 1)]


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--limit", type=int, default=0)
    args = parser.parse_args()
    common.check_inputs()
    if sha(GAP) != GAP_SHA:
        raise SystemExit("ABORT: incumbent-gap input mismatch")
    manifest = common.parse_manifest()
    confirmation = list(csv.DictReader(open(CONFIRM)))
    gap = {(row["map"], row["seed"], row["win"]): row
           for row in csv.DictReader(open(GAP))}
    judged = [row for row in confirmation if row["root_cert"] == "0"]
    if len(judged) != 337 or len(gap) != 360:
        raise SystemExit("ABORT: unexpected denominators")
    selected = judged[:args.limit] if args.limit else judged
    map_cache = {}
    output = []
    for position, row in enumerate(selected, 1):
        key = (row["map"], row["seed"], row["win"])
        starts, targets = manifest[key]
        before = time.perf_counter()
        dst, dtt = common.matrices(row["map"], starts, targets, map_cache)
        distance_ms = 1000.0 * (time.perf_counter() - before)
        outcome, build_ms, solve_ms, status, variables, constraints = solve_lp(
            dst, dtt, int(row["U"]) - 1, 30.0)
        known = gap[key]
        if known["L_route"] != "NA":
            expected = ("certified" if int(known["L_route"]) > int(row["U"]) - 1
                        else "feasible")
            if outcome == "certified" and expected != "certified":
                raise SystemExit(f"ABORT: invalid LP certificate at {key}")
        else:
            expected = "interval"
        output.append({
            "map": row["map"], "seed": row["seed"], "win": row["win"],
            "U": row["U"], "L_root": row["L"], "T": int(row["U"]) - 1,
            "exact_route_outcome": row["judge_outcome"],
            "gap_expected": expected, "lp_outcome": outcome,
            "distance_ms": f"{distance_ms:.6f}",
            "build_ms": f"{build_ms:.6f}", "solve_ms": f"{solve_ms:.6f}",
            "status": status, "variables": variables,
            "constraints": constraints,
        })
        if position % 25 == 0:
            print(f"holdout route LP: {position}/{len(selected)}")

    path = (OUT if not args.limit else
            os.path.join(ROOT, f"results/analysis/holdout_route_lp_dev{args.limit}.csv"))
    temporary = path + ".tmp"
    with open(temporary, "w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(output[0]))
        writer.writeheader()
        writer.writerows(output)
    os.replace(temporary, path)

    counts = Counter(row["lp_outcome"] for row in output)
    exact_cert = sum(row["exact_route_outcome"] ==
                     "certified_by_route_relaxation" for row in output)
    report = [
        "# Holdout intermediate MTZ-LP rung",
        "",
        "Continuous relaxation of the generic open-route MTZ formulation.",
        "This is a deliberately weak reference LP, not a strongest-known routing relaxation.",
        "",
        f"Rows: {len(output)}; SciPy {scipy.__version__}; Python {platform.python_version()}.",
        f"LP certified/feasible/undecided: {counts['certified']}/"
        f"{counts['feasible']}/{counts['undecided']}.",
        f"Exact 1 s route-judge certificates on the same rows: {exact_cert}.",
        f"Additional exact certificates beyond LP: {exact_cert-counts['certified']}.",
        f"LP build p50/p95: {percentile([float(r['build_ms']) for r in output], .5):.3f}/"
        f"{percentile([float(r['build_ms']) for r in output], .95):.3f} ms.",
        f"LP solve p50/p95: {percentile([float(r['solve_ms']) for r in output], .5):.3f}/"
        f"{percentile([float(r['solve_ms']) for r in output], .95):.3f} ms.",
        "",
    ]
    report_path = (REPORT if not args.limit else
                   os.path.join(ROOT, f"results/analysis/holdout_route_lp_dev{args.limit}_report.md"))
    report_tmp = report_path + ".tmp"
    with open(report_tmp, "w") as stream:
        stream.write("\n".join(report))
    os.replace(report_tmp, report_path)
    print(f"holdout route LP complete: {len(output)} rows -> {path}")


if __name__ == "__main__":
    main()
