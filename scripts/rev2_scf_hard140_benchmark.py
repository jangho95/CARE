#!/usr/bin/env python3


import argparse
import csv
import json
import os
import resource
import subprocess
import sys
import tempfile
import time
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
from rev2_scf_milp_benchmark import (
    parse_rmat,
    pin_cpus,
    read_vmhwm_mb,
    verify_witness,
    write_single_rmat,
)

import highspy
import numpy as np


def solve_scf_worker(N, M, dst, dtt, T, budget_ms, mem_limit_mb):

    if mem_limit_mb > 0:
        lim_bytes = int(mem_limit_mb) * 1024 * 1024
        resource.setrlimit(resource.RLIMIT_AS, (lim_bytes, lim_bytes))

    t0 = time.perf_counter()
    budget_s = budget_ms / 1000.0

    def time_left():
        return budget_s - (time.perf_counter() - t0)

    def make_out(eff, raw, b_ms, lp_ms, s_ms, v_ms, lp_inf=0, nodes=0, status_s=""):
        tot = (time.perf_counter() - t0) * 1000.0
        return {
            "raw_outcome": raw,
            "effective_outcome": eff,
            "status_name": status_s,
            "build_ms": b_ms,
            "lp_ms": lp_ms,
            "solve_ms": s_ms,
            "verify_ms": v_ms,
            "total_ms": tot,
            "lp_infeasible": lp_inf,
            "mip_nodes": nodes,
            "rss_mb": read_vmhwm_mb(),
        }

    try:
        elig_agents = [[] for _ in range(M)]
        elig_targets = [[] for _ in range(N)]
        for t in range(M):
            for i in range(N):
                if 0 <= dst[i][t] <= T:
                    elig_agents[t].append(i)
                    elig_targets[i].append(t)
            if not elig_agents[t]:
                b_ms = (time.perf_counter() - t0) * 1000.0
                return make_out("certified_by_route_relaxation", "certified_singleton",
                                b_ms, 0.0, 0.0, 0.0, lp_inf=1, status_s="SINGLETON_EMPTY")


        idx_x, idx_a0, idx_ae, idx_a = {}, {}, {}, {}
        idx_f0, idx_f = {}, {}
        in_arcs, out_arcs = {}, {}
        col_lb, col_ub, col_int = [], [], []

        def add_v(lb, ub, is_int):
            c = len(col_lb)
            col_lb.append(lb)
            col_ub.append(ub)
            col_int.append(is_int)
            return c

        for t in range(M):
            for i in elig_agents[t]:
                idx_x[(i, t)] = add_v(0.0, 1.0, True)

        pair_cuts = []
        for i in range(N):
            if time_left() <= 0.0:
                b_ms = (time.perf_counter() - t0) * 1000.0
                return make_out("undecided_build_timeout", "undecided_build_timeout",
                                b_ms, 0.0, 0.0, 0.0, status_s="BUILD_TIMEOUT_VARS")
            V_i = elig_targets[i]
            if not V_i:
                continue
            K_i = float(len(V_i))
            for u in V_i:
                idx_a0[(i, u)] = add_v(0.0, 1.0, True)
                idx_ae[(i, u)] = add_v(0.0, 1.0, True)
                idx_f0[(i, u)] = add_v(0.0, K_i, False)
                in_arcs[(i, u)] = []
                out_arcs[(i, u)] = []
            for pu, u in enumerate(V_i):
                if (pu & 31) == 0 and time_left() <= 0.0:
                    b_ms = (time.perf_counter() - t0) * 1000.0
                    return make_out("undecided_build_timeout", "undecided_build_timeout",
                                    b_ms, 0.0, 0.0, 0.0, status_s="BUILD_TIMEOUT_ARCS")
                du = dst[i][u]
                for pv, v in enumerate(V_i):
                    if u == v:
                        continue
                    duv = dtt[u][v]
                    if duv < 0:
                        continue
                    if du + duv > T:
                        if pu < pv and (dst[i][v] + dtt[v][u] > T):
                            pair_cuts.append((i, u, v))
                        continue
                    idx_a[(i, u, v)] = add_v(0.0, 1.0, True)
                    idx_f[(i, u, v)] = add_v(0.0, max(0.0, K_i - 1.0), False)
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
        for idx_p, (i, u, v) in enumerate(pair_cuts):
            if (idx_p & 4095) == 0 and time_left() <= 0.0:
                b_ms = (time.perf_counter() - t0) * 1000.0
                return make_out("undecided_build_timeout", "undecided_build_timeout",
                                b_ms, 0.0, 0.0, 0.0, status_s="BUILD_TIMEOUT_PAIR")
            add_row([(idx_x[(i, u)], 1.0), (idx_x[(i, v)], 1.0)], -inf, 1.0)

        for i in range(N):
            if time_left() <= 0.0:
                b_ms = (time.perf_counter() - t0) * 1000.0
                return make_out("undecided_build_timeout", "undecided_build_timeout",
                                b_ms, 0.0, 0.0, 0.0, status_s="BUILD_TIMEOUT_ROWS")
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
                add_row(
                    [(idx_f0[(i, u)], 1.0), (idx_x[(i, u)], -1.0)]
                    + [(idx_f[(i, w, u)], 1.0) for w in in_arcs[(i, u)]]
                    + [(idx_f[(i, u, v)], -1.0) for v in out_arcs[(i, u)]],
                    0.0, 0.0,
                )
                add_row([(idx_f0[(i, u)], 1.0), (idx_a0[(i, u)], -K_i)], -inf, 0.0)
                cap_uv = max(0.0, K_i - 1.0)
                for v in out_arcs[(i, u)]:
                    add_row([(idx_f[(i, u, v)], 1.0), (idx_a[(i, u, v)], -cap_uv)], -inf, 0.0)

        h = highspy.Highs()
        h.setOptionValue("output_flag", False)
        h.setOptionValue("threads", 1)
        h.setOptionValue("random_seed", 42)
        h.setOptionValue("primal_feasibility_tolerance", 1e-7)
        h.setOptionValue("dual_feasibility_tolerance", 1e-7)
        h.setOptionValue("mip_feasibility_tolerance", 1e-6)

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

        b_ms = (time.perf_counter() - t0) * 1000.0
        rem = time_left()
        if rem <= 0.001:
            return make_out("undecided_build_timeout", "undecided_build_timeout",
                            b_ms, 0.0, 0.0, 0.0, status_s="BUILD_TIMEOUT_PASS")


        h.setOptionValue("time_limit", rem)
        tl0 = time.perf_counter()
        h.run()
        lp_ms = (time.perf_counter() - tl0) * 1000.0
        st_lp = h.getModelStatus()
        if st_lp == highspy.HighsModelStatus.kInfeasible:
            tot = (time.perf_counter() - t0) * 1000.0
            eff = "undecided_solve_timeout" if tot > budget_ms else "certified_by_route_relaxation"
            return make_out(eff, "certified_by_route_relaxation", b_ms, lp_ms, lp_ms, 0.0,
                            lp_inf=1, status_s="LP_INFEASIBLE")
        if time_left() <= 0.001:
            return make_out("undecided_solve_timeout", "undecided_solve_timeout",
                            b_ms, lp_ms, lp_ms, 0.0, status_s="LP_TIMEOUT")


        int_cols = [c for c, is_i in enumerate(col_int) if is_i]
        h.changeColsIntegrality(
            len(int_cols),
            np.array(int_cols, dtype=np.int32),
            np.full(len(int_cols), highspy.HighsVarType.kInteger),
        )
        rem2 = max(0.001, time_left())
        h.setOptionValue("time_limit", rem2)
        ts0 = time.perf_counter()
        h.run()
        mip_ms = (time.perf_counter() - ts0) * 1000.0
        s_ms = lp_ms + mip_ms
        st = h.getModelStatus()
        st_name = h.modelStatusToString(st)
        nodes = int(h.getInfo().mip_node_count)

        if st == highspy.HighsModelStatus.kInfeasible:
            tot = (time.perf_counter() - t0) * 1000.0
            eff = "undecided_solve_timeout" if tot > budget_ms else "certified_by_route_relaxation"
            return make_out(eff, "certified_by_route_relaxation", b_ms, lp_ms, s_ms, 0.0,
                            nodes=nodes, status_s=st_name)
        elif st == highspy.HighsModelStatus.kOptimal:
            tv0 = time.perf_counter()
            sol = h.getSolution().col_value
            routes = [[] for _ in range(N)]
            for i in range(N):
                V_i = elig_targets[i]
                if not V_i:
                    continue
                nxt = {}
                first = None
                for u in V_i:
                    if sol[idx_a0[(i, u)]] > 0.5:
                        first = u
                    for v in out_arcs[(i, u)]:
                        if sol[idx_a[(i, u, v)]] > 0.5:
                            nxt[u] = v
                if first is not None:
                    cur = first
                    seen_i = set()
                    while cur is not None and cur not in seen_i:
                        routes[i].append(cur)
                        seen_i.add(cur)
                        cur = nxt.get(cur)
            ok_w, err_w = verify_witness(routes, N, M, T, dst, dtt)
            v_ms = (time.perf_counter() - tv0) * 1000.0
            if not ok_w:
                raise RuntimeError(f"WITNESS VERIFY FAILED: {err_w}")
            tot = (time.perf_counter() - t0) * 1000.0
            eff = "undecided_solve_timeout" if tot > budget_ms else "relaxation_feasible"
            return make_out(eff, "relaxation_feasible", b_ms, lp_ms, s_ms, v_ms,
                            nodes=nodes, status_s=st_name)
        else:
            return make_out("undecided_solve_timeout", "undecided_solve_timeout",
                            b_ms, lp_ms, s_ms, 0.0, nodes=nodes, status_s=st_name)

    except MemoryError:
        b_ms = (time.perf_counter() - t0) * 1000.0
        return make_out("undecided_mem_limit", "undecided_mem_limit",
                        b_ms, 0.0, 0.0, 0.0, status_s="MEMORY_ERROR")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--rmat", required=False, default="")
    ap.add_argument("--meta", required=False, default="")
    ap.add_argument("--out", required=False, default="")
    ap.add_argument("--budget-ms", type=float, default=1000.0)
    ap.add_argument("--mem-limit-mb", type=int, default=4096)
    ap.add_argument("--cpu", default="0")
    ap.add_argument("--max-retries", type=int, default=5)
    ap.add_argument("--single-rmat", default="")
    args = ap.parse_args()

    pin_cpus(args.cpu)

    if args.single_rmat:
        name, N, M, T, dst, dtt = parse_rmat(args.single_rmat)[0]
        res = solve_scf_worker(N, M, dst, dtt, T, args.budget_ms, args.mem_limit_mb)
        print(json.dumps(res), flush=True)
        return

    items = parse_rmat(args.rmat)
    meta = {r["name"]: r["stratum"] for r in csv.DictReader(open(args.meta))}

    target_indices = [idx for idx, it in enumerate(items) if meta[it[0]] != "load_boundary"]
    assert len(target_indices) == 140, f"Expected 140 non-load_boundary instances, got {len(target_indices)}"

    fieldnames = [
        "name", "stratum", "N", "W", "T", "raw_outcome", "effective_outcome",
        "status_name", "build_ms", "lp_ms", "solve_ms", "verify_ms", "total_ms",
        "lp_infeasible", "mip_nodes", "rss_mb", "attempts", "crashes", "last_rc", "stderr_tail",
    ]
    cnt = Counter()
    total_crashes = 0
    retried_instances = 0
    py = sys.executable
    script = str(Path(__file__).resolve())
    wall_timeout_s = max(20.0, args.budget_ms / 1000.0 + 30.0)

    with tempfile.TemporaryDirectory(prefix="scf_h140_") as td, open(args.out, "w", newline="") as f:
        rmat_tmp = os.path.join(td, "one.rmat")
        w = csv.DictWriter(f, fieldnames=fieldnames)
        w.writeheader()
        f.flush()

        for pos, idx in enumerate(target_indices, 1):
            name, N, M, T, dst, dtt = items[idx]
            st_name = meta[name]
            write_single_rmat(rmat_tmp, name, N, M, T, dst, dtt)
            cmd = [
                py, script, "--single-rmat", rmat_tmp,
                "--budget-ms", str(args.budget_ms), "--mem-limit-mb", str(args.mem_limit_mb),
                "--cpu", args.cpu,
            ]

            attempts = 0
            crashes = 0
            last_rc = 0
            last_stderr = ""
            res = None
            max_attempts = 1 + max(0, args.max_retries)

            while attempts < max_attempts:
                attempts += 1
                t_sub = time.perf_counter()
                try:
                    proc = subprocess.run(cmd, capture_output=True, text=True, timeout=wall_timeout_s)
                    last_rc = proc.returncode
                    stderr_raw = (proc.stderr or "").strip()
                    if stderr_raw:

                        last_stderr = " | ".join(ln.strip() for ln in stderr_raw.splitlines()[-3:])[:240]
                    if proc.returncode == 0 and proc.stdout.strip():
                        res = json.loads(proc.stdout.strip().splitlines()[-1])
                        if res["effective_outcome"] == "undecided_mem_limit":
                            res["rss_mb"] = None
                        break
                    else:
                        elapsed_ms = (time.perf_counter() - t_sub) * 1000.0
                        stderr_l = stderr_raw.lower()
                        is_explicit_oom = (
                            "memoryerror" in stderr_l
                            or "std::bad_alloc" in stderr_l
                            or "bad_alloc" in stderr_l
                            or "cannot allocate memory" in stderr_l
                        )
                        if is_explicit_oom:
                            res = {
                                "raw_outcome": "undecided_mem_limit",
                                "effective_outcome": "undecided_mem_limit",
                                "status_name": f"EXPLICIT_OOM_RC{proc.returncode}",
                                "build_ms": elapsed_ms, "lp_ms": 0.0, "solve_ms": 0.0, "verify_ms": 0.0,
                                "total_ms": elapsed_ms, "lp_infeasible": 0, "mip_nodes": 0,
                                "rss_mb": None,
                            }
                            break


                        crashes += 1
                        total_crashes += 1
                        res = {
                            "raw_outcome": "crashed",
                            "effective_outcome": "crashed",
                            "status_name": f"CRASH_RC{proc.returncode}",
                            "build_ms": elapsed_ms, "lp_ms": 0.0, "solve_ms": 0.0, "verify_ms": 0.0,
                            "total_ms": elapsed_ms, "lp_infeasible": 0, "mip_nodes": 0,
                            "rss_mb": None,
                        }

                        if proc.returncode > 0 and "traceback (most recent call last)" in stderr_l:
                            raise RuntimeError(f"Python bug in worker on {name} (rc={proc.returncode}):\n{stderr_raw}")
                        if attempts < max_attempts:
                            print(
                                f"  [RETRY {crashes}/{args.max_retries}] {name} crashed (rc={proc.returncode}, {last_stderr})",
                                flush=True,
                            )
                            continue
                        break
                except subprocess.TimeoutExpired:
                    elapsed_ms = (time.perf_counter() - t_sub) * 1000.0
                    last_rc = -9
                    last_stderr = "HARD_WALL_TIMEOUT"
                    res = {
                        "raw_outcome": "undecided_solve_timeout",
                        "effective_outcome": "undecided_solve_timeout",
                        "status_name": "HARD_WALL_TIMEOUT",
                        "build_ms": elapsed_ms, "lp_ms": 0.0, "solve_ms": 0.0, "verify_ms": 0.0,
                        "total_ms": elapsed_ms, "lp_infeasible": 0, "mip_nodes": 0,
                        "rss_mb": None,
                    }
                    break

            if crashes > 0:
                retried_instances += 1
            cnt[res["effective_outcome"]] += 1
            rss_str = "" if res["rss_mb"] is None else f"{res['rss_mb']:.2f}"
            w.writerow({
                "name": name, "stratum": st_name, "N": N, "W": M, "T": T,
                "raw_outcome": res["raw_outcome"],
                "effective_outcome": res["effective_outcome"],
                "status_name": res["status_name"],
                "build_ms": f"{res['build_ms']:.3f}",
                "lp_ms": f"{res['lp_ms']:.3f}",
                "solve_ms": f"{res['solve_ms']:.3f}",
                "verify_ms": f"{res['verify_ms']:.3f}",
                "total_ms": f"{res['total_ms']:.3f}",
                "lp_infeasible": res["lp_infeasible"],
                "mip_nodes": res["mip_nodes"],
                "rss_mb": rss_str,
                "attempts": attempts,
                "crashes": crashes,
                "last_rc": last_rc,
                "stderr_tail": last_stderr,
            })
            f.flush()
            if pos % 20 == 0 or pos == len(target_indices):
                print(
                    f"  Hard-140 SCF-MILP ({args.budget_ms:.0f}ms) progress: {pos}/140 {dict(cnt)} "
                    f"(retried_inst={retried_instances}, total_crashes={total_crashes})",
                    flush=True,
                )

    print(
        f"Wrote {args.out}: {dict(cnt)} | retried_instances={retried_instances}, "
        f"total_crashes={total_crashes}, remaining_crashes={cnt['crashed']}",
        flush=True,
    )
    if cnt["crashed"] > 0:
        raise RuntimeError(f"GATE FAILED: {cnt['crashed']} instance(s) still crashed after {args.max_retries} retries!")


if __name__ == "__main__":
    main()
