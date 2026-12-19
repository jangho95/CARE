#!/usr/bin/env python3


from __future__ import annotations

import csv
import time
from collections import deque
from dataclasses import dataclass
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import lil_matrix


ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results" / "exact_baseline" / "mcpf_max_ilp.csv"

MILP_CAP_S = 120.0
BRUTE_MAX_STATES = 6_000_000


@dataclass(frozen=True)
class Inst:
    name: str
    typ: str
    grid: tuple[str, ...]
    starts: tuple[tuple[int, int], ...]
    targets: tuple[tuple[int, int], ...]
    expected: int


def graph(inst: Inst):
    cells = []
    index = {}
    for r, row in enumerate(inst.grid):
        for c, ch in enumerate(row):
            if ch != "@":
                index[(r, c)] = len(cells)
                cells.append((r, c))
    nbr = [[] for _ in cells]
    for (r, c), i in index.items():
        for dr, dc in [(0, 0), (1, 0), (-1, 0), (0, 1), (0, -1)]:
            q = (r + dr, c + dc)
            if q in index:
                nbr[i].append(index[q])
    edges = []
    for i, (r, c) in enumerate(cells):
        for dr, dc in [(1, 0), (0, 1)]:
            q = (r + dr, c + dc)
            if q in index:
                edges.append((i, index[q]))
    starts = [index[p] for p in inst.starts]
    targets = [index[p] for p in inst.targets]
    return cells, nbr, edges, starts, targets


def brute_bfs(inst: Inst, cap: int = BRUTE_MAX_STATES):


    _, nbr, _edges, starts, targets = graph(inst)
    tbit = {v: i for i, v in enumerate(targets)}
    allmask = (1 << len(targets)) - 1

    def cov(q):
        m = 0
        for v in q:
            if v in tbit:
                m |= 1 << tbit[v]
        return m

    def succ(q):
        cur = [0] * len(q)
        out = []

        def rec(i):
            if i == len(q):
                if len(set(cur)) != len(cur):
                    return
                for a in range(len(q)):
                    for b in range(a + 1, len(q)):
                        if cur[a] == q[b] and cur[b] == q[a]:
                            return
                out.append(tuple(cur))
                return
            for v in nbr[q[i]]:
                cur[i] = v
                rec(i + 1)

        rec(0)
        return out

    q0 = tuple(starts)
    s0 = cov(q0)
    if s0 == allmask:
        return 0
    seen = {(q0, s0)}
    dq = deque([(q0, s0, 0)])
    while dq:
        q, s, d = dq.popleft()
        for q2 in succ(q):
            s2 = s | cov(q2)
            if s2 == allmask:
                return d + 1
            key = (q2, s2)
            if key not in seen:
                if len(seen) >= cap:
                    return None
                seen.add(key)
                dq.append((q2, s2, d + 1))
    return -1


def solve_feasible(inst: Inst, T: int, tl: float = 25.0):


    cells, nbr, edges, starts, targets = graph(inst)
    N, V = len(starts), len(cells)

    def vid(a: int, v: int, t: int) -> int:
        return (t * N + a) * V + v

    nvar = (T + 1) * N * V
    rows, lb, ub = [], [], []

    def add(coeffs: dict[int, float], lo: float, hi: float):
        rows.append(coeffs)
        lb.append(lo)
        ub.append(hi)

    for t in range(T + 1):
        for a in range(N):
            add({vid(a, v, t): 1.0 for v in range(V)}, 1.0, 1.0)
    for a, s in enumerate(starts):
        add({vid(a, s, 0): 1.0}, 1.0, 1.0)
    for t in range(T):
        for a in range(N):
            for u in range(V):
                coeff = {vid(a, u, t): 1.0}
                for v in nbr[u]:
                    coeff[vid(a, v, t + 1)] = coeff.get(vid(a, v, t + 1), 0.0) - 1.0
                add(coeff, -np.inf, 0.0)
    for t in range(T + 1):
        for v in range(V):
            add({vid(a, v, t): 1.0 for a in range(N)}, -np.inf, 1.0)
    for t in range(T):
        for u, v in edges:
            for a in range(N):
                for b in range(N):
                    if a == b:
                        continue
                    add({vid(a, u, t): 1.0, vid(a, v, t + 1): 1.0,
                         vid(b, v, t): 1.0, vid(b, u, t + 1): 1.0}, -np.inf, 3.0)
    for target in targets:
        coeff = {}
        for t in range(T + 1):
            for a in range(N):
                coeff[vid(a, target, t)] = 1.0
        add(coeff, 1.0, np.inf)

    A = lil_matrix((len(rows), nvar), dtype=float)
    for r, coeffs in enumerate(rows):
        for c, val in coeffs.items():
            A[r, c] = val
    constraints = LinearConstraint(A.tocsr(), np.array(lb), np.array(ub))
    res = milp(c=np.zeros(nvar), integrality=np.ones(nvar),
               bounds=Bounds(np.zeros(nvar), np.ones(nvar)),
               constraints=constraints,
               options={"mip_rel_gap": 0.0, "disp": False, "time_limit": tl})
    return res.success, int(res.status), nvar, len(rows), res.message


def ilp_opt(inst: Inst, ub: int, cap_s: float = MILP_CAP_S):


    t0 = time.time()
    last_vars = last_cons = 0
    status = ""
    for T in range(ub + 1):
        if time.time() - t0 > cap_s:
            return -1, last_vars, last_cons, time.time() - t0, "timeout"
        ok, code, nvar, ncons, msg = solve_feasible(inst, T)
        last_vars, last_cons, status = nvar, ncons, str(msg).replace(",", ";")
        if ok:
            return T, last_vars, last_cons, time.time() - t0, status
        if code != 2:
            lbl = "timeout" if code == 1 else f"nonopt(code={code})"
            return -1, last_vars, last_cons, time.time() - t0, lbl
    return -1, last_vars, last_cons, time.time() - t0, status


def _blank(R, C):
    return [["." for _ in range(C)] for _ in range(R)]


def _grid_str(g):
    return tuple("".join(row) for row in g)


def open_inst(name, R, C, starts, m):

    used = set(starts)
    cand = [(r, c) for r in range(R) for c in range(C) if (r, c) not in used]
    step = max(1, len(cand) // (m + 2))
    tg = []
    i = 0
    while len(tg) < m and i < len(cand):
        if cand[i] not in tg:
            tg.append(cand[i])
        i += step
        if i >= len(cand):
            i = (i % len(cand)) + 1
    tg = tg[:m]
    return Inst(name, "open", _grid_str(_blank(R, C)), tuple(starts), tuple(tg), -1)


def disp_inst(name, R, C, starts, m):

    used = set(starts)
    perim = [(0, c) for c in range(C)] + [(R - 1, c) for c in range(C)] + \
            [(r, 0) for r in range(1, R - 1)] + [(r, C - 1) for r in range(1, R - 1)]
    perim = [p for p in perim if p not in used]
    step = max(1, len(perim) // (m + 1))
    tg = []
    i = 0
    while len(tg) < m and i < len(perim):
        if perim[i] not in tg:
            tg.append(perim[i])
        i += step

    if len(tg) < m:
        for r in range(1, R - 1):
            for c in range(1, C - 1):
                if (r, c) not in used and (r, c) not in tg:
                    tg.append((r, c))
                    if len(tg) >= m:
                        break
            if len(tg) >= m:
                break
    return Inst(name, "dispersed", _grid_str(_blank(R, C)), tuple(starts), tuple(tg[:m]), -1)


def obst_inst(name, R, C, starts, m):

    g = _blank(R, C)
    wallc = C // 2
    gap = R // 2
    for r in range(R):
        if r != gap:
            g[r][wallc] = "@"
    used = set(starts) | {(r, wallc) for r in range(R) if r != gap}
    cand = [(r, c) for r in range(R) for c in range(C) if (r, c) not in used]
    step = max(1, len(cand) // (m + 2))
    tg = []
    i = 0
    while len(tg) < m and i < len(cand):
        if cand[i] not in tg:
            tg.append(cand[i])
        i += step
    return Inst(name, "obstacle", _grid_str(g), tuple(starts), tuple(tg[:m]), -1)


def struct_inst(name, R, C, starts, m):

    g = _blank(R, C)
    for c in range(1, C - 1, 2):
        for r in range(1, R - 1):
            if r % 3 != 0:
                g[r][c] = "@"
    used = set(starts)
    free = [(r, c) for r in range(R) for c in range(C) if g[r][c] == "." and (r, c) not in used]
    step = max(1, len(free) // (m + 1))
    tg = []
    i = 0
    while len(tg) < m and i < len(free):
        if free[i] not in tg:
            tg.append(free[i])
        i += step
    return Inst(name, "structured", _grid_str(g), tuple(starts), tuple(tg[:m]), -1)


def gen_instances():
    insts = []

    insts += [
        Inst("open3x3_n2_m3", "open", ("...", "...", "..."), ((0, 0), (2, 2)), ((0, 2), (2, 0), (1, 1)), 4),
        Inst("open3x4_n2_m4", "open", ("....", "....", "...."), ((0, 0), (2, 3)), ((0, 3), (2, 0), (1, 1), (1, 2)), 4),
        Inst("obst3x4_n2_m3", "obstacle", ("....", ".@..", "...."), ((0, 0), (2, 3)), ((0, 3), (2, 0), (1, 2)), 4),
        Inst("assignTrap4_n2_m4", "dispersed", ("....", "....", "....", "...."), ((0, 0), (2, 1)), ((1, 3), (1, 1), (0, 3), (3, 0)), 4),
    ]

    c = [(0, 0), (4, 4), (0, 4), (4, 0)]
    def cn(R, C, n):
        return [(0, 0), (R - 1, C - 1), (0, C - 1), (R - 1, 0)][:n]
    specs = [

        (open_inst, "open5x5_n2_m8", 5, 5, 2, 8),
        (open_inst, "open5x5_n3_m8", 5, 5, 3, 8),
        (open_inst, "open6x6_n2_m10", 6, 6, 2, 10),
        (open_inst, "open6x6_n2_m12", 6, 6, 2, 12),
        (open_inst, "open6x6_n3_m8", 6, 6, 3, 8),
        (open_inst, "open8x8_n2_m10", 8, 8, 2, 10),
        (open_inst, "open10x10_n2_m8", 10, 10, 2, 8),
        (open_inst, "open4x4_n4_m6", 4, 4, 4, 6),

        (disp_inst, "disp6x6_n2_m10", 6, 6, 2, 10),
        (disp_inst, "disp6x6_n3_m6", 6, 6, 3, 6),
        (disp_inst, "disp8x8_n2_m8", 8, 8, 2, 8),
        (disp_inst, "disp8x8_n2_m12", 8, 8, 2, 12),
        (disp_inst, "disp10x10_n2_m6", 10, 10, 2, 6),
        (disp_inst, "disp5x5_n4_m5", 5, 5, 4, 5),

        (obst_inst, "obst5x5_n2_m6", 5, 5, 2, 6),
        (obst_inst, "obst6x6_n2_m8", 6, 6, 2, 8),
        (obst_inst, "obst6x6_n3_m6", 6, 6, 3, 6),
        (obst_inst, "obst8x8_n2_m8", 8, 8, 2, 8),

        (struct_inst, "struct6x6_n2_m6", 6, 6, 2, 6),
        (struct_inst, "struct8x8_n2_m6", 8, 8, 2, 6),
        (struct_inst, "struct8x8_n2_m8", 8, 8, 2, 8),
        (struct_inst, "struct6x6_n3_m6", 6, 6, 3, 6),
    ]
    for fn, name, R, C, n, m in specs:
        insts.append(fn(name, R, C, cn(R, C, n), m))
    return insts


def main() -> None:
    OUT.parent.mkdir(parents=True, exist_ok=True)
    insts = gen_instances()
    rows = []
    agree = milp_to = brute_to = 0
    maxM_agree = 0
    for inst in insts:
        N, M = len(inst.starts), len(inst.targets)
        bf = brute_bfs(inst)

        ub = (bf if bf and bf > 0 else 2 * (len(inst.grid) + len(inst.grid[0]))) + 2
        ilp, nvar, ncons, sec, status = ilp_opt(inst, ub)
        bstr = "TO" if bf is None else str(bf)
        istr = "TO" if ilp < 0 else str(ilp)
        ok = (bf is not None and ilp >= 0 and bf == ilp)
        if bf is None:
            brute_to += 1
        if ilp < 0:
            milp_to += 1
        if ok:
            agree += 1
            maxM_agree = max(maxM_agree, M)

        if inst.expected >= 0 and not (bf == inst.expected and ilp == inst.expected):
            raise SystemExit(f"regression mismatch on {inst.name}: bfs={bstr} ilp={istr} expected={inst.expected}")

        if bf is not None and ilp >= 0 and bf != ilp:
            raise SystemExit(f"CROSS-CHECK DISAGREEMENT on {inst.name}: brute={bf} milp={ilp}")
        rows.append([inst.name, inst.typ, N, M, len(inst.grid[0]), len(inst.grid),
                     bstr, istr, "yes" if ok else "no", nvar, ncons, f"{sec:.1f}", status])
        print(f"{inst.name:20s} {inst.typ:11s} N{N} M{M:2d} brute={bstr:>5} milp={istr:>3} "
              f"agree={'Y' if ok else '-'} ({sec:.1f}s)")
    with OUT.open("w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["instance", "type", "N", "M", "cols", "rows", "brute", "ilp",
                    "agree", "vars", "constraints", "seconds", "status"])
        w.writerows(rows)
    both = agree
    print(f"\n=== cross-check summary ===")
    print(f"instances: {len(insts)} | both-solved & AGREE: {both} | "
          f"MILP timeouts: {milp_to} | brute timeouts: {brute_to} | max M in agreement set: {maxM_agree}")


if __name__ == "__main__":
    main()
