#!/usr/bin/env python3


from __future__ import annotations

import hashlib
import json
import os
import subprocess
import sys
import time
from collections import deque
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
import mcpf_max_ilp_baseline as mb

BIN = ROOT / "bin" / "coverage_lacam2"
JSON_PATH = ROOT / "docs" / "pilot" / "d2_instances.json"
SHA_PATH = ROOT / "docs" / "pilot" / "d2_instances.sha256"
OUT_CSV = ROOT / "results" / "pilot" / "d2_exact.csv"
CPP_BUDGET_MS = 10_000
MILP_CAP_S = 120.0

GRIDS = [6, 8, 10, 12]
NS = [2, 4]
MS = [8, 10, 12]
TOPOS = [("open", mb.open_inst), ("disp", mb.disp_inst),
         ("obst", mb.obst_inst), ("struct", mb.struct_inst)]


def corner_starts(R: int, C: int, n: int):
    return [(0, 0), (R - 1, C - 1), (0, C - 1), (R - 1, 0)][:n]


def check_instance(inst: mb.Inst, n: int, m: int) -> str | None:


    grid = inst.grid
    R, C = len(grid), len(grid[0])
    pts = list(inst.starts) + list(inst.targets)
    if len(inst.starts) != n:
        return f"starts {len(inst.starts)} != {n}"
    if len(inst.targets) != m:
        return f"targets {len(inst.targets)} != {m}"
    if len(set(pts)) != len(set(inst.starts)) + len(set(inst.targets)) or \
       len(set(inst.starts)) != n or len(set(inst.targets)) != m:
        return "duplicate/overlapping starts or targets"
    for (y, x) in pts:
        if not (0 <= y < R and 0 <= x < C) or grid[y][x] != ".":
            return f"point ({y},{x}) blocked or out of range"
    seen = {inst.starts[0]}
    dq = deque([inst.starts[0]])
    while dq:
        y, x = dq.popleft()
        for dy, dx in ((1, 0), (-1, 0), (0, 1), (0, -1)):
            p = (y + dy, x + dx)
            if 0 <= p[0] < R and 0 <= p[1] < C and grid[p[0]][p[1]] == "." and p not in seen:
                seen.add(p)
                dq.append(p)
    for p in pts:
        if p not in seen:
            return f"point {p} disconnected from start component"
    return None


def build_instances():
    insts = []
    for g in GRIDS:
        for n in NS:
            for m in MS:
                for tname, fn in TOPOS:
                    name = f"{tname}{g}x{g}_n{n}_m{m}"
                    inst = fn(name, g, g, corner_starts(g, g, n), m)
                    err = check_instance(inst, n, m)
                    if err:
                        print(f"FREEZE FAILURE: {name}: {err}", file=sys.stderr)
                        sys.exit(1)
                    insts.append((tname, g, n, m, inst))
    if len(insts) != 96:
        print(f"FREEZE FAILURE: {len(insts)} instances != 96", file=sys.stderr)
        sys.exit(1)
    return insts


def freeze_json(insts) -> str:
    JSON_PATH.parent.mkdir(parents=True, exist_ok=True)
    payload = [{
        "name": inst.name, "topology": t, "R": g, "C": g, "N": n, "M": m,
        "grid": list(inst.grid),
        "starts": [list(p) for p in inst.starts],
        "targets": [list(p) for p in inst.targets],
    } for (t, g, n, m, inst) in insts]
    blob = json.dumps(payload, sort_keys=True, separators=(",", ":")).encode()
    sha = hashlib.sha256(blob).hexdigest()
    if JSON_PATH.exists():
        old = JSON_PATH.read_bytes()
        if hashlib.sha256(old).hexdigest() != sha:
            print("FREEZE FAILURE: existing d2_instances.json differs from the "
                  "regenerated set -- refusing to overwrite a frozen list",
                  file=sys.stderr)
            sys.exit(1)
    else:
        JSON_PATH.write_bytes(blob)
        SHA_PATH.write_text(sha + "\n")
    print(f"d2 instance list frozen: 96 instances, sha256={sha}")
    return sha


def run_cpp(inst: mb.Inst, tmpdir: Path):
    f = tmpdir / f"{inst.name}.txt"
    grid = inst.grid
    with f.open("w") as fh:
        fh.write(f"{len(grid)} {len(grid[0])}\n")
        for row in grid:
            fh.write(row + "\n")
        fh.write(f"{len(inst.starts)}\n")
        for y, x in inst.starts:
            fh.write(f"{y} {x}\n")
        fh.write(f"{len(inst.targets)}\n")
        for y, x in inst.targets:
            fh.write(f"{y} {x}\n")
    t0 = time.time()
    p = subprocess.run([str(BIN), "d2_solve", str(f), str(CPP_BUDGET_MS), "0"],
                       capture_output=True, text=True,
                       timeout=CPP_BUDGET_MS / 1000 + 120)
    total_s = time.time() - t0
    if p.returncode != 0:
        print(f"ABORT: d2_solve failed on {inst.name} (rc={p.returncode}):\n"
              f"{p.stderr}", file=sys.stderr)
        sys.exit(1)
    line = next(l for l in p.stdout.splitlines() if l.startswith("D2RESULT,"))
    f_ = line.split(",")
    kv = {f_[i]: f_[i + 1] for i in range(1, len(f_) - 1, 2)}
    return {"U": int(kv["U"]), "seed_ms": float(kv["seed_ms"]),
            "status": kv["status"], "best": int(kv["best"]),
            "root_lb": int(kv["root_lb"]), "solve_ms": float(kv["solve_ms"]),
            "states": int(kv["states"]), "total_s": total_s}


def ilp_opt_budget(inst: mb.Inst, ub: int, cap_s: float = MILP_CAP_S):


    t0 = time.time()
    last_vars = last_cons = 0
    status = ""
    for T in range(ub + 1):
        remaining = cap_s - (time.time() - t0)
        if remaining <= 0:
            return -1, last_vars, last_cons, time.time() - t0, "timeout"
        ok, code, nvar, ncons, msg = mb.solve_feasible(inst, T, tl=remaining)
        last_vars, last_cons, status = nvar, ncons, str(msg).replace(",", ";")
        if ok:
            return T, last_vars, last_cons, time.time() - t0, status
        if code != 2:
            lbl = "timeout" if code == 1 else f"nonopt(code={code})"
            return -1, last_vars, last_cons, time.time() - t0, lbl
    return -1, last_vars, last_cons, time.time() - t0, status or "exhausted<=ub"


def main() -> int:
    insts = build_instances()
    freeze_json(insts)
    tmpdir = ROOT / "results" / "pilot" / ".d2_tmp"
    tmpdir.mkdir(parents=True, exist_ok=True)
    tmp_csv = OUT_CSV.with_suffix(".csv.tmp")
    rows_written = 0
    cpp_solved = milp_solved = agree_n = cpp_to = milp_to = seed_fail = 0
    with tmp_csv.open("w") as out:
        out.write("name,topology,R,C,N,M,U_seed,seed_ms,cpp_status,cpp_best,"
                  "cpp_root_lb,cpp_solve_ms,cpp_states,cpp_total_s,"
                  "milp_T,milp_vars,milp_cons,milp_s,milp_status,agree\n")
        for i, (t, g, n, m, inst) in enumerate(insts):
            c = run_cpp(inst, tmpdir)
            U = c["U"]
            if U < 0:
                seed_fail += 1
            ub = U if U >= 0 else 2 * (g + g) + 2
            T, nv, nc, secs, mstat = ilp_opt_budget(inst, ub)
            cpp_ok = c["status"] == "optimal"
            milp_ok = T >= 0
            if cpp_ok:
                cpp_solved += 1
            else:
                cpp_to += 1
            if milp_ok:
                milp_solved += 1
            else:
                milp_to += 1

            if U >= 0 and c["best"] >= 0 and c["best"] > U:
                print(f"ABORT: cpp best {c['best']} > U {U} on {inst.name}",
                      file=sys.stderr)
                return 1
            if milp_ok and U >= 0 and T > U:
                print(f"ABORT: MILP T {T} > U {U} on {inst.name}", file=sys.stderr)
                return 1
            agree = ""
            if cpp_ok and milp_ok:
                if c["best"] != T:
                    print(f"ABORT: OPTIMUM MISMATCH on {inst.name}: "
                          f"cpp={c['best']} milp={T}", file=sys.stderr)
                    return 1
                agree = "1"
                agree_n += 1
            out.write(f"{inst.name},{t},{g},{g},{n},{m},{U},{c['seed_ms']:.3f},"
                      f"{c['status']},{c['best']},{c['root_lb']},"
                      f"{c['solve_ms']:.3f},{c['states']},{c['total_s']:.3f},"
                      f"{T},{nv},{nc},{secs:.3f},{mstat},{agree}\n")
            rows_written += 1
            if (i + 1) % 8 == 0:
                print(f"d2: {i + 1}/96", file=sys.stderr)
        out.flush()
    if rows_written != 96:
        print(f"ABORT: {rows_written} rows != 96 -- canonical untouched",
              file=sys.stderr)
        return 1
    os.replace(tmp_csv, OUT_CSV)
    print(f"d2_exact: 96/96 rows. cpp solved(optimal)={cpp_solved} "
          f"(non-optimal {cpp_to}), milp solved={milp_solved} "
          f"(timeout {milp_to}), both-solved agreement={agree_n}/{agree_n}, "
          f"seed_fail={seed_fail}")
    print(f"wrote {OUT_CSV}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
