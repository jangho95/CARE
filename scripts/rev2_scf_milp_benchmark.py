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

import highspy
import numpy as np

ROOT = Path(__file__).resolve().parents[1]


def read_vmhwm_mb():
    try:
        with open("/proc/self/status") as f:
            for line in f:
                if line.startswith("VmHWM:"):
                    return float(line.split()[1]) / 1024.0
    except Exception:
        pass
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0


def pin_cpus(cpus_str):
    cpus = {int(x) for x in cpus_str.split(",") if x.strip() != ""}
    os.sched_setaffinity(0, cpus)
    actual = os.sched_getaffinity(0)
    if actual != cpus:
        raise RuntimeError(f"CPU affinity mismatch: requested {cpus}, got {actual}")
    return sorted(cpus)


def verify_witness(routes, N, M, T, dst, dtt):
    if len(routes) != N:
        return False, "wrong agent count"
    seen = [0] * M
    for i in range(N):
        r = routes[i]
        if not r:
            continue
        cost = dst[i][r[0]]
        if cost < 0:
            return False, f"unreachable start->t for agent {i}"
        for idx, t in enumerate(r):
            if t < 0 or t >= M:
                return False, f"invalid target {t}"
            seen[t] += 1
            if seen[t] != 1:
                return False, f"duplicate target {t}"
            if idx > 0:
                leg = dtt[r[idx - 1]][t]
                if leg < 0:
                    return False, f"unreachable leg {r[idx-1]}->{t}"
                cost += leg
        if cost > T:
            return False, f"agent {i} cost {cost} > T={T}"
    if any(c != 1 for c in seen):
        return False, "incomplete coverage"
    return True, "ok"


def parse_rmat(matrix_path):
    with open(matrix_path) as f:
        tokens = f.read().split()
    it = iter(tokens)
    magic = next(it)
    assert magic in ("ROUTE_MATRIX_V1", "ROUTE_MATRIX_V2"), magic
    expected_n = int(next(it))
    items = []
    for _ in range(expected_n):
        name = next(it)
        N = int(next(it))
        M = int(next(it))
        T = int(next(it))
        dst = [[int(next(it)) for _ in range(M)] for _ in range(N)]
        dtt = [[int(next(it)) for _ in range(M)] for _ in range(M)]
        items.append((name, N, M, T, dst, dtt))
    return items


def write_single_rmat(path, name, N, M, T, dst, dtt):
    with open(path, "w") as f:
        f.write(f"ROUTE_MATRIX_V2 1\n{name} {N} {M} {T}\n")
        for row in dst:
            f.write(" ".join(map(str, row)) + "\n")
        for row in dtt:
            f.write(" ".join(map(str, row)) + "\n")


def solve_scf_milp(N, M, dst, dtt, T, budget_ms=1000.0, check_lp=True):
    t_start = time.perf_counter()
    budget_s = budget_ms / 1000.0


    elig_agents = [[] for _ in range(M)]
    elig_targets = [[] for _ in range(N)]
    for t in range(M):
        for i in range(N):
            if 0 <= dst[i][t] <= T:
                elig_agents[t].append(i)
                elig_targets[i].append(t)
        if not elig_agents[t]:
            tot = (time.perf_counter() - t_start) * 1000.0
            eff = "undecided_timeout_postcheck" if tot > budget_ms else "certified_by_route_relaxation"
            return {
                "raw_outcome": "certified_by_route_relaxation",
                "effective_outcome": eff,
                "highs_status": "SINGLETON_PRUNED",
                "lp_infeasible": 1,
                "lp_ms": 0.0,
                "build_ms": tot,
                "solve_ms": 0.0,
                "verify_ms": 0.0,
                "total_ms": tot,
                "num_vars": 0,
                "num_bin": 0,
                "num_rows": 0,
                "mip_nodes": 0,
            }


    idx_x = {}
    idx_a0 = {}
    idx_ae = {}
    idx_a = {}
    idx_f0 = {}
    idx_f = {}
    in_arcs = {}
    out_arcs = {}
    col_lower = []
    col_upper = []
    col_is_int = []

    def add_var(lb, ub, is_int):
        cid = len(col_lower)
        col_lower.append(lb)
        col_upper.append(ub)
        col_is_int.append(is_int)
        return cid

    for t in range(M):
        for i in elig_agents[t]:
            idx_x[(i, t)] = add_var(0.0, 1.0, True)

    pair_cuts = []
    for i in range(N):
        V_i = elig_targets[i]
        if not V_i:
            continue
        if (time.perf_counter() - t_start) > budget_s:
            tot = (time.perf_counter() - t_start) * 1000.0
            return {
                "raw_outcome": "undecided_timeout_build",
                "effective_outcome": "undecided_timeout_build",
                "highs_status": "SKIPPED_BUILD_TIMEOUT",
                "lp_infeasible": 0,
                "lp_ms": 0.0,
                "build_ms": tot,
                "solve_ms": 0.0,
                "verify_ms": 0.0,
                "total_ms": tot,
                "num_vars": len(col_lower),
                "num_bin": sum(col_is_int),
                "num_rows": 0,
                "mip_nodes": 0,
            }
        K_i = float(len(V_i))
        for u in V_i:
            idx_a0[(i, u)] = add_var(0.0, 1.0, True)
            idx_ae[(i, u)] = add_var(0.0, 1.0, True)
            idx_f0[(i, u)] = add_var(0.0, K_i, False)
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
                if du + duv > T:
                    if pu < pv and (dst[i][v] + dtt[v][u] > T):
                        pair_cuts.append((i, u, v))
                    continue
                cid_a = add_var(0.0, 1.0, True)
                cid_f = add_var(0.0, max(0.0, K_i - 1.0), False)
                idx_a[(i, u, v)] = cid_a
                idx_f[(i, u, v)] = cid_f
                out_arcs[(i, u)].append(v)
                in_arcs[(i, v)].append(u)

    n_vars = len(col_lower)
    n_bin = sum(col_is_int)
    inf = highspy.kHighsInf


    row_lower = []
    row_upper = []
    row_start = [0]
    row_idx = []
    row_val = []

    def add_row(terms, lb, ub):
        row_lower.append(lb)
        row_upper.append(ub)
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

            terms_in = [(idx_a0[(i, u)], 1.0), (idx_x[(i, u)], -1.0)]
            for w in in_arcs[(i, u)]:
                terms_in.append((idx_a[(i, w, u)], 1.0))
            add_row(terms_in, 0.0, 0.0)


            terms_out = [(idx_ae[(i, u)], 1.0), (idx_x[(i, u)], -1.0)]
            for v in out_arcs[(i, u)]:
                terms_out.append((idx_a[(i, u, v)], 1.0))
            add_row(terms_out, 0.0, 0.0)


            terms_fl = [(idx_f0[(i, u)], 1.0), (idx_x[(i, u)], -1.0)]
            for w in in_arcs[(i, u)]:
                terms_fl.append((idx_f[(i, w, u)], 1.0))
            for v in out_arcs[(i, u)]:
                terms_fl.append((idx_f[(i, u, v)], -1.0))
            add_row(terms_fl, 0.0, 0.0)


            add_row([(idx_f0[(i, u)], 1.0), (idx_a0[(i, u)], -K_i)], -inf, 0.0)


            cap_uv = max(0.0, K_i - 1.0)
            for v in out_arcs[(i, u)]:
                add_row([(idx_f[(i, u, v)], 1.0), (idx_a[(i, u, v)], -cap_uv)], -inf, 0.0)

    n_rows = len(row_lower)
    h = highspy.Highs()
    h.setOptionValue("output_flag", False)
    h.setOptionValue("threads", 1)
    h.setOptionValue("random_seed", 42)
    h.setOptionValue("primal_feasibility_tolerance", 1e-7)
    h.setOptionValue("dual_feasibility_tolerance", 1e-7)
    h.setOptionValue("mip_feasibility_tolerance", 1e-6)

    lp_model = highspy.HighsLp()
    lp_model.num_col_ = n_vars
    lp_model.num_row_ = n_rows
    lp_model.col_cost_ = np.zeros(n_vars, dtype=np.float64)
    lp_model.col_lower_ = np.array(col_lower, dtype=np.float64)
    lp_model.col_upper_ = np.array(col_upper, dtype=np.float64)
    lp_model.row_lower_ = np.array(row_lower, dtype=np.float64)
    lp_model.row_upper_ = np.array(row_upper, dtype=np.float64)
    lp_model.a_matrix_.format_ = highspy.MatrixFormat.kRowwise
    lp_model.a_matrix_.start_ = np.array(row_start, dtype=np.int32)
    lp_model.a_matrix_.index_ = np.array(row_idx, dtype=np.int32)
    lp_model.a_matrix_.value_ = np.array(row_val, dtype=np.float64)
    h.passModel(lp_model)

    build_s = time.perf_counter() - t_start
    build_ms = build_s * 1000.0
    if build_s >= budget_s:
        return {
            "raw_outcome": "undecided_timeout_build",
            "effective_outcome": "undecided_timeout_build",
            "highs_status": "SKIPPED_BUILD_TIMEOUT",
            "lp_infeasible": 0,
            "lp_ms": 0.0,
            "build_ms": build_ms,
            "solve_ms": 0.0,
            "verify_ms": 0.0,
            "total_ms": build_ms,
            "num_vars": n_vars,
            "num_bin": n_bin,
            "num_rows": n_rows,
            "mip_nodes": 0,
        }


    lp_infeasible = 0
    lp_ms = 0.0
    if check_lp:
        t_lp0 = time.perf_counter()
        rem_lp = max(0.001, budget_s - (time.perf_counter() - t_start))
        h.setOptionValue("time_limit", rem_lp)
        h.run()
        lp_ms = (time.perf_counter() - t_lp0) * 1000.0
        lp_st = h.getModelStatus()
        if lp_st == highspy.HighsModelStatus.kInfeasible:
            lp_infeasible = 1
            tot = (time.perf_counter() - t_start) * 1000.0
            eff = "undecided_timeout_postcheck" if tot > budget_ms else "certified_by_route_relaxation"
            return {
                "raw_outcome": "certified_by_route_relaxation",
                "effective_outcome": eff,
                "highs_status": "LP_INFEASIBLE",
                "lp_infeasible": 1,
                "lp_ms": lp_ms,
                "build_ms": build_ms,
                "solve_ms": lp_ms,
                "verify_ms": 0.0,
                "total_ms": tot,
                "num_vars": n_vars,
                "num_bin": n_bin,
                "num_rows": n_rows,
                "mip_nodes": 0,
            }


    int_indices = np.array([c for c, is_i in enumerate(col_is_int) if is_i], dtype=np.int32)
    int_types = np.full(len(int_indices), highspy.HighsVarType.kInteger)
    h.changeColsIntegrality(len(int_indices), int_indices, int_types)

    rem_s = budget_s - (time.perf_counter() - t_start)
    if rem_s <= 0.0:
        tot = (time.perf_counter() - t_start) * 1000.0
        return {
            "raw_outcome": "undecided_timeout_postcheck",
            "effective_outcome": "undecided_timeout_postcheck",
            "highs_status": "TIMEOUT_BEFORE_MIP",
            "lp_infeasible": lp_infeasible,
            "lp_ms": lp_ms,
            "build_ms": build_ms,
            "solve_ms": lp_ms,
            "verify_ms": 0.0,
            "total_ms": tot,
            "num_vars": n_vars,
            "num_bin": n_bin,
            "num_rows": n_rows,
            "mip_nodes": 0,
        }

    h.setOptionValue("time_limit", rem_s)
    t_mip0 = time.perf_counter()
    h.run()
    mip_ms = (time.perf_counter() - t_mip0) * 1000.0
    solve_ms = lp_ms + mip_ms
    st = h.getModelStatus()
    st_name = h.modelStatusToString(st)
    info = h.getInfo()
    mip_nodes = int(info.mip_node_count)

    t_ver0 = time.perf_counter()
    if st == highspy.HighsModelStatus.kInfeasible:
        raw_outcome = "certified_by_route_relaxation"
    elif st == highspy.HighsModelStatus.kOptimal or (
        info.primal_solution_status == highspy.SolutionStatus.kSolutionStatusFeasible
    ):
        sol = h.getSolution().col_value
        routes = [[] for _ in range(N)]
        for i in range(N):
            V_i = elig_targets[i]
            if not V_i:
                continue
            starts_i = [u for u in V_i if sol[idx_a0[(i, u)]] > 0.5]
            if not starts_i:
                continue
            if len(starts_i) != 1:
                raise RuntimeError(f"SCF-MILP invalid multiple start arcs for agent {i}")
            cur = starts_i[0]
            visited = set()
            while True:
                if cur in visited:
                    raise RuntimeError(f"SCF-MILP cycle detected for agent {i}")
                visited.add(cur)
                routes[i].append(cur)
                if sol[idx_ae[(i, cur)]] > 0.5:
                    break
                nxts = [v for v in out_arcs[(i, cur)] if sol[idx_a[(i, cur, v)]] > 0.5]
                if len(nxts) != 1:
                    raise RuntimeError(f"SCF-MILP broken chain for agent {i} at {cur}")
                cur = nxts[0]
        ok, msg = verify_witness(routes, N, M, T, dst, dtt)
        if not ok:
            raise RuntimeError(f"SCF-MILP INVALID WITNESS: {msg}")
        raw_outcome = "relaxation_feasible"
    elif st in (highspy.HighsModelStatus.kTimeLimit, highspy.HighsModelStatus.kIterationLimit,
                highspy.HighsModelStatus.kSolutionLimit, highspy.HighsModelStatus.kNotset,
                highspy.HighsModelStatus.kUnknown):
        raw_outcome = "undecided_timeout"
    else:
        raise RuntimeError(f"Unexpected HiGHS status: {st_name}")

    verify_ms = (time.perf_counter() - t_ver0) * 1000.0
    total_ms = (time.perf_counter() - t_start) * 1000.0
    eff_outcome = "undecided_timeout_postcheck" if total_ms > budget_ms else raw_outcome

    return {
        "raw_outcome": raw_outcome,
        "effective_outcome": eff_outcome,
        "highs_status": st_name,
        "lp_infeasible": lp_infeasible,
        "lp_ms": lp_ms,
        "build_ms": build_ms,
        "solve_ms": solve_ms,
        "verify_ms": verify_ms,
        "total_ms": total_ms,
        "num_vars": n_vars,
        "num_bin": n_bin,
        "num_rows": n_rows,
        "mip_nodes": mip_nodes,
    }


def run_single_worker(single_rmat, budget_ms, cpus_str, check_lp):
    pin_cpus(cpus_str)
    name, N, M, T, dst, dtt = parse_rmat(single_rmat)[0]
    res = solve_scf_milp(N, M, dst, dtt, T, budget_ms=budget_ms, check_lp=check_lp)
    res["name"] = name
    res["N"] = N
    res["M"] = M
    res["T"] = T
    res["rss_mb"] = read_vmhwm_mb()
    res["rss_mode"] = "isolated_proc_vmhwm"
    res["cpus"] = cpus_str
    print(json.dumps(res))


def run_matrix(matrix_path, out_csv, budget_ms, cpus_str, isolate_rss, check_lp):
    items = parse_rmat(matrix_path)
    rows_out = []
    counts = Counter()
    lp_certs = 0
    if isolate_rss:
        with tempfile.TemporaryDirectory(prefix="scf_iso_") as td:
            rmat_tmp = os.path.join(td, "one.rmat")
            for idx, (name, N, M, T, dst, dtt) in enumerate(items, 1):
                write_single_rmat(rmat_tmp, name, N, M, T, dst, dtt)
                cmd = [
                    sys.executable, os.path.abspath(__file__),
                    "--single-worker-rmat", rmat_tmp,
                    "--budget-ms", str(budget_ms),
                    "--cpus", cpus_str,
                ]
                if not check_lp:
                    cmd.append("--no-lp")
                proc = subprocess.run(cmd, check=True, capture_output=True, text=True)
                res = json.loads(proc.stdout.strip().splitlines()[-1])
                counts[res["effective_outcome"]] += 1
                lp_certs += int(res["lp_infeasible"])
                rows_out.append({
                    "name": res["name"], "N": res["N"], "M": res["M"], "T": res["T"],
                    "raw_outcome": res["raw_outcome"], "effective_outcome": res["effective_outcome"],
                    "highs_status": res["highs_status"], "lp_infeasible": res["lp_infeasible"],
                    "lp_ms": f"{res['lp_ms']:.3f}", "build_ms": f"{res['build_ms']:.3f}",
                    "solve_ms": f"{res['solve_ms']:.3f}", "verify_ms": f"{res['verify_ms']:.3f}",
                    "total_ms": f"{res['total_ms']:.3f}", "num_vars": res["num_vars"],
                    "num_bin": res["num_bin"], "num_rows": res["num_rows"],
                    "mip_nodes": res["mip_nodes"], "rss_mb": f"{res['rss_mb']:.2f}",
                    "rss_mode": res["rss_mode"], "cpus": cpus_str,
                })
                if idx % 50 == 0 or idx == len(items):
                    print(f"  SCF-MILP isolated progress: {idx}/{len(items)} {dict(counts)} lp_inf={lp_certs}", flush=True)
    else:
        pin_cpus(cpus_str)
        for idx, (name, N, M, T, dst, dtt) in enumerate(items, 1):
            res = solve_scf_milp(N, M, dst, dtt, T, budget_ms=budget_ms, check_lp=check_lp)
            rss_mb = read_vmhwm_mb()
            counts[res["effective_outcome"]] += 1
            lp_certs += int(res["lp_infeasible"])
            rows_out.append({
                "name": name, "N": N, "M": M, "T": T,
                "raw_outcome": res["raw_outcome"], "effective_outcome": res["effective_outcome"],
                "highs_status": res["highs_status"], "lp_infeasible": res["lp_infeasible"],
                "lp_ms": f"{res['lp_ms']:.3f}", "build_ms": f"{res['build_ms']:.3f}",
                "solve_ms": f"{res['solve_ms']:.3f}", "verify_ms": f"{res['verify_ms']:.3f}",
                "total_ms": f"{res['total_ms']:.3f}", "num_vars": res["num_vars"],
                "num_bin": res["num_bin"], "num_rows": res["num_rows"],
                "mip_nodes": res["mip_nodes"], "rss_mb": f"{rss_mb:.2f}",
                "rss_mode": "shared_proc_vmhwm", "cpus": cpus_str,
            })

    Path(out_csv).parent.mkdir(parents=True, exist_ok=True)
    tmp = str(out_csv) + ".tmp"
    with open(tmp, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows_out[0].keys()))
        w.writeheader()
        w.writerows(rows_out)
    os.replace(tmp, out_csv)
    print(f"SCF-MILP ({len(rows_out)} rows, budget={budget_ms}ms, lp_inf={lp_certs}): {dict(counts)} -> {out_csv}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--single-worker-rmat")
    ap.add_argument("--matrix")
    ap.add_argument("--out")
    ap.add_argument("--budget-ms", type=float, default=1000.0)
    ap.add_argument("--cpus", default="0")
    ap.add_argument("--isolate-rss", action="store_true")
    ap.add_argument("--no-lp", action="store_true")
    args = ap.parse_args()

    check_lp = not args.no_lp
    if args.single_worker_rmat:
        run_single_worker(args.single_worker_rmat, args.budget_ms, args.cpus, check_lp)
    elif args.matrix and args.out:
        run_matrix(args.matrix, args.out, args.budget_ms, args.cpus, args.isolate_rss, check_lp)
    else:
        ap.error("Specify --matrix + --out or --single-worker-rmat")


if __name__ == "__main__":
    main()
