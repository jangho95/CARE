from pathlib import Path
import csv, math, json, re
from functools import lru_cache
A=Path(__file__).resolve().parent
M=A/'manifest'
D=A/'data'
ROOT=A.parent
R=ROOT/'results/revision'
def write(path,s):
    with path.open('x') as f:f.write(s)
CERT = "certified_by_route_relaxation"
FEAS = "relaxation_feasible"
CARE = ROOT / "bin/coverage_lacam2_rev2"
BENCH = ROOT / "scripts/rev2_cpsat_benchmark.py"
MATS = {"h": R / "phase1_holdout_337.rmat", "d": R / "phase1_hard_subset.rmat"}
LABEL = {"h": "Holdout", "d": "Hard"}
SIZES = {"h": 337, "d": 172}
ARMS = {"care": "care", "cp": "cpsat_pruned"}
BUDGETS = [50, 100, 250, 500]
MAPS = {
    k: ROOT / p
    for k, p in re.findall(
        r'\{"(\w+)", "(data/movingai-mapf/[^"]+\.map)"\}',
        (ROOT / "src/coverage_lacam2_phase4.cpp")
        .read_text()
        .split("static const HoldoutMapDef HOLDOUT_MAPS[4] = {")[1]
        .split("};")[0],
    )
}


def check(ok, *err):
    if not ok:
        raise RuntimeError(" ".join(str(e) for e in err))


def csvrows(f):
    with f.open() as fp:
        return list(csv.DictReader(fp))


def emit(f, rs):
    with f.open("x", newline="") as fp:
        w = csv.DictWriter(fp, fieldnames=list(rs[0]))
        w.writeheader()
        w.writerows(rs)


def sha(f):
    return hashlib.sha256(f.read_bytes()).hexdigest()


def old(k, a, b=1):
    return R / f"phase1_{'holdout337' if k == 'h' else 'hard172'}_{ARMS[a]}_{b}s.csv"


def casekey(r):
    return r["map"] + "_" + str(r["seed"])


def parse(f):
    head, pos, tgt = f.read_text().splitlines()

    def pairs(l):
        a = list(map(int, l.split()[1:]))
        return list(zip(a[::2], a[1::2]))

    return head.split(), pairs(pos), pairs(tgt)


@lru_cache(None)
def grid(m):
    lines = MAPS[m].read_text().splitlines()
    w = int(lines[2].split()[-1])
    cells = {y * w + x for y, l in enumerate(lines[4:]) for x, c in enumerate(l) if c not in "T@"}
    adj = {
        i: {
            v
            for v in (i - 1, i + 1, i - w, i + w)
            if v in cells and abs(i // w - v // w) + abs(i % w - v % w) == 1
        }
        for i in cells
    }
    return w, adj


def indices(f):
    h, s, t = parse(f)
    w, adj = grid(h[1])
    x = [y * w + c for y, c in s]
    y = [j * w + c for j, c in t]
    check(len(set(x)) == len(x) and len(set(y)) == len(y) and all(i in adj for i in x + y), "inputs", f)
    return h, x, y, adj


def validate(path, s, t, adj):
    check(len(path) > 0 and path[0] == s, "start")
    todo = set(t)
    for h, q in enumerate(path):
        check(len(q) == len(s) == len(set(q)) and all(v in adj for v in q), "vertices", h)
        if h:
            edges = set(zip(path[h - 1], q))
            check(
                all(x == y or (y in adj[x] and (y, x) not in edges) for x, y in edges), "move or swap", h
            )
        todo.difference_update(q)
        if not todo:
            return h
    raise ValueError("missing targets")


def plans():
    return json.loads((M / "plans.json").read_text())


def matrixparts(k):
    it = iter(MATS[k].read_bytes().splitlines(keepends=True))
    check(int(next(it).split()[1]) == SIZES[k], "matrix size")
    out = {}
    for i in range(SIZES[k]):
        line = next(it)
        name, n, w, t = line.decode().split()
        check(name not in out, "duplicate matrix")
        out[name] = (
            int(n),
            int(w),
            int(t),
            b"ROUTE_MATRIX_V2 1\n" + line + b"".join(next(it) for _ in range(int(n) + int(w))),
        )
    check(not b"".join(it).strip(), "trailing matrix")
    return out


def code(e):
    if e == CERT or e == "root":
        return "c"
    if e == FEAS:
        return "f"
    check(e.startswith("undecided"), "unknown status", e)
    return "u"


def same(known, key, r):
    val = code(r)
    if val != "u":
        check(known.setdefault(key, val) == val, "contradictory decisions", key, r)


def baselines():
    known = {}
    anchor = []
    ids = {}
    for k in MATS:
        pieces = matrixparts(k)
        ids[k] = {name: x[:3] for name, x in pieces.items()}
        for b in [1, 30]:
            for arm in ARMS:
                rs = csvrows(old(k, arm, b))
                check(len(rs) == SIZES[k] and {x["name"] for x in rs} == set(pieces), "anchor keys")
                for q in rs:
                    name = q["name"]
                    check(tuple(int(q[t]) for t in ["N", "M", "T"]) == ids[k][name], "anchor threshold")
                    same(known, (k, name), q["effective_outcome"])
                    if b == 1:
                        anchor.append(dict(q, cohort=k, arm=arm, trial=0, ms=1000))
    return known, ids, anchor


def budget_one(r, exp, known, ids):
    check(all(str(r[k]) == str(exp[k]) for k in exp), "schedule mismatch", r["name"])
    key = (r["cohort"], r["name"])
    check(
        tuple(int(r[f]) for f in ["N", "M", "T"]) == ids[key[0]][key[1]] and int(r["cpu"]) == 0,
        "identity",
        key,
    )
    t = float(r["total_ms"])
    b = int(r["ms"])
    e = r["effective_outcome"]
    raw = r["raw_outcome"]
    check(math.isfinite(t) and t >= 0 and float(r["rss_mb"]) > 0, "worker timing")
    check(e == raw or (e == "undecided_timeout_postcheck" and t >= b - 0.001), "effective", key)
    check(code(e) == "u" or t <= b + 0.001, "late", key)
    same(known, key, e)
    same(known, key, raw)


def read_a(f):
    rs = csvrows(f)
    design = plans()["design"]
    check(len(rs) == len(design), "A coverage")
    known, ids, _ = baselines()
    for r, q in zip(rs, design):
        budget_one(r, q, known, ids)
    return rs


def checkpilot(rs, base):
    check([r["name"] for r in rs] == plans()["pilot"], "pilot inventory")
    for r in rs:
        name = r["name"]
        h, s, t, adj = indices(M / (name + ".txt"))
        trace = json.loads((base / (name + ".json")).read_text())
        check(trace["header"] == h and r["fp"] == h[8] and r["cpu"] == "0", "pilot fingerprint", name)
        check(bool(int(r["overrun"])) == (float(r["return_ms"]) > 5000), "pilot time")
        if r["valid"] == "1":
            check(sorted(sum(trace["routes"], [])) == sorted(t), "route coverage")
            u = validate(trace["path"], s, t, adj)
            check(u == int(r["U"]) == len(trace["path"]) - 1 and u >= int(h[7]), "plan readback", name)
            check(
                (u == int(h[7])) == (r["effective"] == "root")
                and int(r["direct"]) == (code(r["effective"]) == "c"),
                "pilot proof",
            )
        else:
            check(r["effective"] == "no_plan" and not int(r["direct"]), "missing plan")


