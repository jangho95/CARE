#!/usr/bin/env python3


import csv
import math
import os
import statistics
import time
from collections import Counter
from pathlib import Path

import highspy
import numpy as np

from rev2_scf_milp_benchmark import parse_rmat, pin_cpus

ROOT = Path(__file__).resolve().parents[1]
RMAT = ROOT / "results/revision/phase1_holdout_337.rmat"
OUT_CSV = ROOT / "results/revision/phase3_lp_2x2_holdout337.csv"


def solve_lp_only(N, M, dst, dtt, T, form="scf", pruned=True, budget_ms=1000.0):
    t0 = time.perf_counter()
    budget_s = budget_ms / 1000.0

    if pruned:
        elig_agents = [[] for _ in range(M)]
        elig_targets = [[] for _ in range(N)]
        for t in range(M):
            for i in range(N):
                if 0 <= dst[i][t] <= T:
                    elig_agents[t].append(i)
                    elig_targets[i].append(t)
            if not elig_agents[t]:
                ms = (time.perf_counter() - t0) * 1000.0
                return "lp_infeasible_singleton", ms, ms, 0.0
    else:
        elig_agents = [list(range(N)) for _ in range(M)]
        elig_targets = [list(range(M)) for _ in range(N)]

    idx_x, idx_a0, idx_ae, idx_a = {}, {}, {}, {}
    idx_f0, idx_f, idx_u = {}, {}, {}
    in_arcs, out_arcs = {}, {}
    col_lb, col_ub = [], []

    def add_v(lb, ub):
        c = len(col_lb)
        col_lb.append(lb)
        col_ub.append(ub)
        return c

    for t in range(M):
        for i in elig_agents[t]:
            idx_x[(i, t)] = add_v(0.0, 1.0)

    pair_cuts = []
    for i in range(N):
        V_i = elig_targets[i]
        if not V_i:
            continue
        K_i = float(len(V_i))
        for u in V_i:
            idx_a0[(i, u)] = add_v(0.0, 1.0)
            idx_ae[(i, u)] = add_v(0.0, 1.0)
            if form == "scf":
                idx_f0[(i, u)] = add_v(0.0, K_i)
            else:
                idx_u[(i, u)] = add_v(0.0, K_i)
            in_arcs[(i, u)] = []
            out_arcs[(i, u)] = []
        for pu, u in enumerate(V_i):
            du = dst[i][u]
            for pv, v in enumerate(V_i):
                if u == v:
                    continue
                duv = dtt[u][v]
                if duv < 0:
                    continue
                if pruned and du + duv > T:
                    if pu < pv and (dst[i][v] + dtt[v][u] > T):
                        pair_cuts.append((i, u, v))
                    continue
                idx_a[(i, u, v)] = add_v(0.0, 1.0)
                if form == "scf":
                    idx_f[(i, u, v)] = add_v(0.0, max(0.0, K_i - 1.0))
                out_arcs[(i, u)].append(v)
                in_arcs[(i, v)].append(u)

    inf = highspy.kHighsInf
    row_lb, row_ub, row_start, row_idx, row_val = [], [], [0], [], []

    def add_row(terms, lb, ub):
        row_lb.append(lb)
        row_ub.append(ub)
        for c, v in terms:
            row_idx.append(c)
            row_val.append(float(v))
        row_start.append(len(row_idx))

    for t in range(M):
        add_row([(idx_x[(i, t)], 1.0) for i in elig_agents[t]], 1.0, 1.0)
    for i, u, v in pair_cuts:
        add_row([(idx_x[(i, u)], 1.0), (idx_x[(i, v)], 1.0)], -inf, 1.0)

    for i in range(N):
        V_i = elig_targets[i]
        if not V_i:
            continue
        K_i = float(len(V_i))
        add_row([(idx_a0[(i, u)], 1.0) for u in V_i], 0.0, 1.0)
        add_row([(idx_a0[(i, u)], 1.0) for u in V_i] + [(idx_ae[(i, u)], -1.0) for u in V_i], 0.0, 0.0)
        cost_terms = []
        for u in V_i:
            if dst[i][u] > 0:
                cost_terms.append((idx_a0[(i, u)], float(dst[i][u])))
            for v in out_arcs[(i, u)]:
                if dtt[u][v] > 0:
                    cost_terms.append((idx_a[(i, u, v)], float(dtt[u][v])))
        if cost_terms:
            add_row(cost_terms, -inf, float(T))

        for u in V_i:
            add_row([(idx_a0[(i, u)], 1.0), (idx_x[(i, u)], -1.0)] + [(idx_a[(i, w, u)], 1.0) for w in in_arcs[(i, u)]], 0.0, 0.0)
            add_row([(idx_ae[(i, u)], 1.0), (idx_x[(i, u)], -1.0)] + [(idx_a[(i, u, v)], 1.0) for v in out_arcs[(i, u)]], 0.0, 0.0)
            if form == "scf":
                add_row(
                    [(idx_f0[(i, u)], 1.0), (idx_x[(i, u)], -1.0)]
                    + [(idx_f[(i, w, u)], 1.0) for w in in_arcs[(i, u)]]
                    + [(idx_f[(i, u, v)], -1.0) for v in out_arcs[(i, u)]],
                    0.0, 0.0
                )
                add_row([(idx_f0[(i, u)], 1.0), (idx_a0[(i, u)], -K_i)], -inf, 0.0)
                cap_uv = max(0.0, K_i - 1.0)
                for v in out_arcs[(i, u)]:
                    add_row([(idx_f[(i, u, v)], 1.0), (idx_a[(i, u, v)], -cap_uv)], -inf, 0.0)
            else:

                add_row([(idx_u[(i, u)], 1.0), (idx_x[(i, u)], -K_i)], -inf, 0.0)
                for v in out_arcs[(i, u)]:
                    add_row([(idx_u[(i, u)], 1.0), (idx_u[(i, v)], -1.0), (idx_a[(i, u, v)], K_i)], -inf, K_i - 1.0)

    h = highspy.Highs()
    h.setOptionValue("output_flag", False)
    h.setOptionValue("threads", 1)
    h.setOptionValue("primal_feasibility_tolerance", 1e-7)
    h.setOptionValue("dual_feasibility_tolerance", 1e-7)

    lp = highspy.HighsLp()
    lp.num_col_ = len(col_lb)
    lp.num_row_ = len(row_lb)
    lp.col_cost_ = np.zeros(len(col_lb), dtype=np.float64)
    lp.col_lower_ = np.array(col_lb, dtype=np.float64)
    lp.col_upper_ = np.array(col_ub, dtype=np.float64)
    lp.row_lower_ = np.array(row_lb, dtype=np.float64)
    lp.row_upper_ = np.array(row_ub, dtype=np.float64)
    lp.a_matrix_.format_ = highspy.MatrixFormat.kRowwise
    lp.a_matrix_.start_ = np.array(row_start, dtype=np.int32)
    lp.a_matrix_.index_ = np.array(row_idx, dtype=np.int32)
    lp.a_matrix_.value_ = np.array(row_val, dtype=np.float64)
    h.passModel(lp)

    build_s = time.perf_counter() - t0
    rem = max(0.001, budget_s - build_s)
    h.setOptionValue("time_limit", rem)
    ts0 = time.perf_counter()
    h.run()
    solve_ms = (time.perf_counter() - ts0) * 1000.0
    tot_ms = (time.perf_counter() - t0) * 1000.0
    st = h.getModelStatus()
    if tot_ms > budget_ms:
        out = "lp_timeout"
    elif st == highspy.HighsModelStatus.kInfeasible:
        out = "lp_infeasible"
    elif st == highspy.HighsModelStatus.kOptimal:
        out = "lp_feasible"
    else:
        out = f"lp_other_{h.modelStatusToString(st)}"
    return out, tot_ms, build_s * 1000.0, solve_ms


def main():
    pin_cpus("0")
    items = parse_rmat(str(RMAT))
    rows = []
    for form, pruned in [("mtz", False), ("mtz", True), ("scf", False), ("scf", True)]:
        cnt = Counter()
        tms = []
        for name, N, M, T, dst, dtt in items:
            out, tot_ms, b_ms, s_ms = solve_lp_only(N, M, dst, dtt, T, form=form, pruned=pruned, budget_ms=5000.0)
            cnt[out] += 1
            tms.append(tot_ms)
            rows.append({
                "form": form, "pruned": int(pruned), "name": name,
                "outcome": out, "build_ms": f"{b_ms:.3f}", "solve_ms": f"{s_ms:.3f}",
                "total_ms": f"{tot_ms:.3f}",
            })
        inf_n = cnt["lp_infeasible"] + cnt["lp_infeasible_singleton"]
        p50 = statistics.median(tms)
        p95 = sorted(tms)[max(0, math.ceil(0.95 * len(tms)) - 1)]
        print(f"LP 2x2 [{form:3s}, pruned={str(pruned):5s}]: infeasible={inf_n:3d}/337 | counts={dict(cnt)} | p50={p50:.2f}ms p95={p95:.2f}ms", flush=True)

    with open(OUT_CSV, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    print("Wrote", OUT_CSV)


if __name__ == "__main__":
    main()
