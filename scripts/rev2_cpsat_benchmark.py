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
from collections import Counter, deque
from pathlib import Path

from ortools.sat.python import cp_model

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


def solve_cpsat_rt(N, M, dst, dtt, T, budget_ms=1000.0, pruned=True, workers=1):

    t_start = time.perf_counter()
    budget_s = budget_ms / 1000.0

    if pruned:
        eligible_agents = [[] for _ in range(M)]
        eligible_targets = [[] for _ in range(N)]
        for t in range(M):
            for i in range(N):
                if 0 <= dst[i][t] <= T:
                    eligible_agents[t].append(i)
                    eligible_targets[i].append(t)
            if not eligible_agents[t]:
                total_ms = (time.perf_counter() - t_start) * 1000.0
                eff = "undecided_timeout_postcheck" if total_ms > budget_ms else "certified_by_route_relaxation"
                return {
                    "raw_outcome": "certified_by_route_relaxation",
                    "effective_outcome": eff,
                    "cpsat_status": "SINGLETON_PRUNED",
                    "stopped_in_presolve": 0,
                    "build_ms": total_ms,
                    "solve_ms": 0.0,
                    "verify_ms": 0.0,
                    "total_ms": total_ms,
                    "cpsat_wall_ms": 0.0,
                    "num_vars": 0,
                    "num_arcs": 0,
                    "conflicts": 0,
                    "branches": 0,
                }
    else:
        eligible_agents = [list(range(N)) for _ in range(M)]
        eligible_targets = [list(range(M)) for _ in range(N)]

    model = cp_model.CpModel()
    x = {}
    for t in range(M):
        for i in eligible_agents[t]:
            x[(i, t)] = model.NewBoolVar(f"x_{i}_{t}")
        model.AddExactlyOne([x[(i, t)] for i in eligible_agents[t]])

    arc_vars = {}
    local_to_target = {}
    num_arcs = 0

    for i in range(N):
        V_i = eligible_targets[i]
        if not V_i:
            continue
        if (time.perf_counter() - t_start) > budget_s:
            total_ms = (time.perf_counter() - t_start) * 1000.0
            return {
                "raw_outcome": "undecided_timeout_build",
                "effective_outcome": "undecided_timeout_build",
                "cpsat_status": "SKIPPED_BUILD_TIMEOUT",
                "stopped_in_presolve": 0,
                "build_ms": total_ms,
                "solve_ms": 0.0,
                "verify_ms": 0.0,
                "total_ms": total_ms,
                "cpsat_wall_ms": 0.0,
                "num_vars": len(x) + num_arcs,
                "num_arcs": num_arcs,
                "conflicts": 0,
                "branches": 0,
            }

        local_to_target[i] = V_i
        idle_i = model.NewBoolVar(f"idle_{i}")
        arcs = [(0, 0, idle_i)]
        cost_terms = []

        for idx_u, u in enumerate(V_i, start=1):
            xu = x[(i, u)]
            arcs.append((idx_u, idx_u, xu.Not()))
            model.AddImplication(xu, idle_i.Not())

            du = dst[i][u]
            if du >= 0 and (not pruned or du <= T):
                a0u = model.NewBoolVar(f"a_{i}_0_{idx_u}")
                arcs.append((0, idx_u, a0u))
                arc_vars[(i, 0, idx_u)] = a0u
                num_arcs += 1
                if du > 0:
                    cost_terms.append(du * a0u)

            au0 = model.NewBoolVar(f"a_{i}_{idx_u}_0")
            arcs.append((idx_u, 0, au0))
            arc_vars[(i, idx_u, 0)] = au0
            num_arcs += 1

        for idx_u, u in enumerate(V_i, start=1):
            du = dst[i][u]
            for idx_v, v in enumerate(V_i, start=1):
                if idx_u == idx_v:
                    continue
                duv = dtt[u][v]
                if duv < 0:
                    continue
                if pruned:
                    dv = dst[i][v]
                    if du + duv > T:
                        if idx_u < idx_v and (dv + dtt[v][u] > T):
                            model.AddBoolOr([x[(i, u)].Not(), x[(i, v)].Not()])
                        continue
                auv = model.NewBoolVar(f"a_{i}_{idx_u}_{idx_v}")
                arcs.append((idx_u, idx_v, auv))
                arc_vars[(i, idx_u, idx_v)] = auv
                num_arcs += 1
                if duv > 0:
                    cost_terms.append(duv * auv)

        model.AddCircuit(arcs)
        if cost_terms:
            model.Add(sum(cost_terms) <= T)

    build_s = time.perf_counter() - t_start
    build_ms = build_s * 1000.0
    if build_s >= budget_s:
        return {
            "raw_outcome": "undecided_timeout_build",
            "effective_outcome": "undecided_timeout_build",
            "cpsat_status": "SKIPPED_BUILD_TIMEOUT",
            "stopped_in_presolve": 0,
            "build_ms": build_ms,
            "solve_ms": 0.0,
            "verify_ms": 0.0,
            "total_ms": build_ms,
            "cpsat_wall_ms": 0.0,
            "num_vars": len(x) + num_arcs,
            "num_arcs": num_arcs,
            "conflicts": 0,
            "branches": 0,
        }

    solver = cp_model.CpSolver()
    solver.parameters.num_search_workers = workers
    solver.parameters.max_time_in_seconds = max(0.001, budget_s - build_s)
    solver.parameters.random_seed = 42

    t_solve0 = time.perf_counter()
    status = solver.Solve(model)
    solve_ms = (time.perf_counter() - t_solve0) * 1000.0
    status_name = solver.StatusName(status)
    cpsat_wall_ms = solver.WallTime() * 1000.0
    conflicts = solver.NumConflicts()
    branches = solver.NumBranches()

    if status == cp_model.MODEL_INVALID:
        raise RuntimeError(f"CP-SAT MODEL_INVALID: {model.Validate()}")

    t_ver0 = time.perf_counter()
    stopped_in_presolve = 0
    if status == cp_model.INFEASIBLE:
        raw_outcome = "certified_by_route_relaxation"
    elif status in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        routes = [[] for _ in range(N)]
        for i in range(N):
            V_i = local_to_target.get(i)
            if not V_i:
                continue
            nxt = {}
            for idx_u in range(len(V_i) + 1):
                for idx_v in range(len(V_i) + 1):
                    if idx_u == idx_v:
                        continue
                    v = arc_vars.get((i, idx_u, idx_v))
                    if v is not None and solver.Value(v) == 1:
                        nxt[idx_u] = idx_v
            cur = nxt.get(0, 0)
            steps = 0
            while cur != 0:
                routes[i].append(V_i[cur - 1])
                cur = nxt.get(cur, 0)
                steps += 1
                if steps > M + 2:
                    raise RuntimeError(f"CP-SAT witness cycle error for agent {i}")
        ok, msg = verify_witness(routes, N, M, T, dst, dtt)
        if not ok:
            raise RuntimeError(f"CP-SAT INVALID WITNESS: {msg}")
        raw_outcome = "relaxation_feasible"
    elif status == cp_model.UNKNOWN:
        raw_outcome = "undecided_timeout"
        if branches == 0 and conflicts == 0:
            stopped_in_presolve = 1
    else:
        raise RuntimeError(f"Unexpected CP-SAT status: {status_name}")

    verify_ms = (time.perf_counter() - t_ver0) * 1000.0
    total_ms = (time.perf_counter() - t_start) * 1000.0


    if total_ms > budget_ms:
        effective_outcome = "undecided_timeout_postcheck"
    else:
        effective_outcome = raw_outcome

    return {
        "raw_outcome": raw_outcome,
        "effective_outcome": effective_outcome,
        "cpsat_status": status_name,
        "stopped_in_presolve": stopped_in_presolve,
        "build_ms": build_ms,
        "solve_ms": solve_ms,
        "verify_ms": verify_ms,
        "total_ms": total_ms,
        "cpsat_wall_ms": cpsat_wall_ms,
        "num_vars": len(x) + num_arcs,
        "num_arcs": num_arcs,
        "conflicts": conflicts,
        "branches": branches,
    }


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


def run_single_worker_json(single_rmat, budget_ms, pruned, workers, cpus_str):
    pin_cpus(cpus_str)
    items = parse_rmat(single_rmat)
    name, N, M, T, dst, dtt = items[0]
    res = solve_cpsat_rt(N, M, dst, dtt, T, budget_ms=budget_ms, pruned=pruned, workers=workers)
    res["name"] = name
    res["N"] = N
    res["M"] = M
    res["T"] = T
    res["rss_mb"] = read_vmhwm_mb()
    res["rss_mode"] = "isolated_proc_vmhwm"
    res["cpus"] = cpus_str
    print(json.dumps(res))


def run_care_isolated(matrix_path, out_csv, budget_ms, cpu_id, care_bin):
    items = parse_rmat(matrix_path)
    rows_out = []
    counts_eff = Counter()
    with tempfile.TemporaryDirectory(prefix="care_iso_") as td:
        rmat_tmp = os.path.join(td, "one.rmat")
        csv_tmp = os.path.join(td, "one.csv")
        for name, N, M, T, dst, dtt in items:
            write_single_rmat(rmat_tmp, name, N, M, T, dst, dtt)
            cmd = [care_bin, "rev2_route_matrix_batch", rmat_tmp, csv_tmp,
                   str(budget_ms), str(cpu_id), "1"]
            proc = subprocess.run(cmd, check=True, capture_output=True, text=True)
            with open(csv_tmp) as f:
                row = list(csv.DictReader(f))[0]
            row["rss_mode"] = "isolated_proc_vmhwm"
            rows_out.append(row)
            counts_eff[row["effective_outcome"]] += 1

    Path(out_csv).parent.mkdir(parents=True, exist_ok=True)
    tmp = str(out_csv) + ".tmp"
    with open(tmp, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows_out[0].keys()))
        w.writeheader()
        w.writerows(rows_out)
    os.replace(tmp, out_csv)
    print(f"CARE isolated ({len(rows_out)} rows, budget={budget_ms}ms, cpu={cpu_id}): {dict(counts_eff)} -> {out_csv}")


def run_matrix_cpsat(matrix_path, out_csv, budget_ms, pruned, workers, cpus_str, isolate_rss):
    items = parse_rmat(matrix_path)
    rows_out = []
    counts_eff = Counter()
    presolve_stops = 0

    if isolate_rss:
        with tempfile.TemporaryDirectory(prefix="cpsat_iso_") as td:
            rmat_tmp = os.path.join(td, "one.rmat")
            for idx, (name, N, M, T, dst, dtt) in enumerate(items, 1):
                write_single_rmat(rmat_tmp, name, N, M, T, dst, dtt)
                cmd = [
                    sys.executable, os.path.abspath(__file__),
                    "--single-worker-rmat", rmat_tmp,
                    "--budget-ms", str(budget_ms),
                    "--workers", str(workers),
                    "--cpus", cpus_str,
                ]
                if not pruned:
                    cmd.append("--unpruned")
                proc = subprocess.run(cmd, check=True, capture_output=True, text=True)
                res = json.loads(proc.stdout.strip().splitlines()[-1])
                counts_eff[res["effective_outcome"]] += 1
                presolve_stops += int(res["stopped_in_presolve"])
                rows_out.append({
                    "name": res["name"], "N": res["N"], "M": res["M"], "T": res["T"],
                    "raw_outcome": res["raw_outcome"], "effective_outcome": res["effective_outcome"],
                    "cpsat_status": res["cpsat_status"],
                    "stopped_in_presolve": res["stopped_in_presolve"],
                    "build_ms": f"{res['build_ms']:.3f}", "solve_ms": f"{res['solve_ms']:.3f}",
                    "verify_ms": f"{res['verify_ms']:.3f}", "total_ms": f"{res['total_ms']:.3f}",
                    "cpsat_wall_ms": f"{res['cpsat_wall_ms']:.3f}",
                    "num_vars": res["num_vars"], "num_arcs": res["num_arcs"],
                    "conflicts": res["conflicts"], "branches": res["branches"],
                    "rss_mb": f"{res['rss_mb']:.2f}", "rss_mode": res["rss_mode"],
                    "workers": workers, "cpus": cpus_str,
                })
                if idx % 50 == 0 or idx == len(items):
                    print(f"  CP-SAT isolated progress: {idx}/{len(items)} {dict(counts_eff)}", flush=True)
    else:
        pin_cpus(cpus_str)
        for idx, (name, N, M, T, dst, dtt) in enumerate(items, 1):
            res = solve_cpsat_rt(N, M, dst, dtt, T, budget_ms=budget_ms, pruned=pruned, workers=workers)
            rss_mb = read_vmhwm_mb()
            counts_eff[res["effective_outcome"]] += 1
            presolve_stops += int(res["stopped_in_presolve"])
            rows_out.append({
                "name": name, "N": N, "M": M, "T": T,
                "raw_outcome": res["raw_outcome"], "effective_outcome": res["effective_outcome"],
                "cpsat_status": res["cpsat_status"],
                "stopped_in_presolve": res["stopped_in_presolve"],
                "build_ms": f"{res['build_ms']:.3f}", "solve_ms": f"{res['solve_ms']:.3f}",
                "verify_ms": f"{res['verify_ms']:.3f}", "total_ms": f"{res['total_ms']:.3f}",
                "cpsat_wall_ms": f"{res['cpsat_wall_ms']:.3f}",
                "num_vars": res["num_vars"], "num_arcs": res["num_arcs"],
                "conflicts": res["conflicts"], "branches": res["branches"],
                "rss_mb": f"{rss_mb:.2f}", "rss_mode": "shared_proc_vmhwm",
                "workers": workers, "cpus": cpus_str,
            })
            if idx % 50 == 0 or idx == len(items):
                print(f"  CP-SAT progress: {idx}/{len(items)} {dict(counts_eff)}", flush=True)

    Path(out_csv).parent.mkdir(parents=True, exist_ok=True)
    tmp = str(out_csv) + ".tmp"
    with open(tmp, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows_out[0].keys()))
        w.writeheader()
        w.writerows(rows_out)
    os.replace(tmp, out_csv)
    print(f"Matrix CP-SAT ({len(rows_out)} rows, pruned={pruned}, workers={workers}, "
          f"budget={budget_ms}ms, presolve_stops={presolve_stops}): {dict(counts_eff)} -> {out_csv}")


def bfs_grid(grid, source):
    rows, cols = len(grid), len(grid[0])
    source = tuple(source)
    dist = {source: 0}
    q = deque([source])
    while q:
        y, x = q.popleft()
        for ny, nx in ((y - 1, x), (y + 1, x), (y, x - 1), (y, x + 1)):
            if 0 <= ny < rows and 0 <= nx < cols and grid[ny][nx] != "@" and (ny, nx) not in dist:
                dist[(ny, nx)] = dist[(y, x)] + 1
                q.append((ny, nx))
    return dist


def export_d2_rmat(out_rmat):
    instances = json.load(open(ROOT / "docs/pilot/d2_instances.json"))
    d2 = {r["name"]: r for r in csv.DictReader(open(ROOT / "results/pilot/d2_exact.csv"))}
    Path(out_rmat).parent.mkdir(parents=True, exist_ok=True)
    with open(out_rmat, "w") as f:
        f.write(f"ROUTE_MATRIX_V2 {len(instances)}\n")
        for inst in instances:
            name = inst["name"]
            targets = [tuple(t) for t in inst["targets"]]
            starts = [tuple(s) for s in inst["starts"]]
            fields = [bfs_grid(inst["grid"], t) for t in targets]
            N, M = len(starts), len(targets)
            T = int(d2[name]["U_seed"]) - 1
            f.write(f"{name} {N} {M} {T}\n")
            for i in range(N):
                f.write(" ".join(str(fields[t][starts[i]]) for t in range(M)) + "\n")
            for u in range(M):
                f.write(" ".join(str(fields[u][targets[v]]) for v in range(M)) + "\n")
    print(f"Exported D2 ({len(instances)} instances) -> {out_rmat}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--export-d2", help="Export D2 96 instances to ROUTE_MATRIX_V2")
    ap.add_argument("--single-worker-rmat", help="Internal isolated worker mode")
    ap.add_argument("--matrix", help="Path to ROUTE_MATRIX_V2 file")
    ap.add_argument("--out", help="Output CSV path")
    ap.add_argument("--care-bin", help="Run CARE rev2 in isolated-process mode instead of CP-SAT")
    ap.add_argument("--budget-ms", type=float, default=1000.0)
    ap.add_argument("--unpruned", action="store_true")
    ap.add_argument("--workers", type=int, default=1)
    ap.add_argument("--cpus", default="0", help="Comma-separated CPU list for sched_setaffinity")
    ap.add_argument("--isolate-rss", action="store_true", help="Run each instance in a fresh subprocess for true per-instance VmHWM")
    args = ap.parse_args()

    pruned = not args.unpruned
    if args.export_d2:
        export_d2_rmat(args.export_d2)
    elif args.single_worker_rmat:
        run_single_worker_json(args.single_worker_rmat, args.budget_ms, pruned, args.workers, args.cpus)
    elif args.care_bin and args.matrix and args.out:
        run_care_isolated(args.matrix, args.out, args.budget_ms, int(args.cpus.split(",")[0]), args.care_bin)
    elif args.matrix and args.out:
        run_matrix_cpsat(args.matrix, args.out, args.budget_ms, pruned, args.workers, args.cpus, args.isolate_rss)
    else:
        ap.error("Specify --export-d2 or --matrix + --out")


if __name__ == "__main__":
    main()
