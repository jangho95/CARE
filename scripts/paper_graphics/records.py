import csv
import math
import random
import itertools
from pathlib import Path
from collections import defaultdict, Counter
import numpy as np

I = Path(__file__).resolve().parent
ROOT = I.parents[1]
WAREHOUSE = ROOT / "data/movingai-mapf/warehouse-10-20-10-2-1/warehouse-10-20-10-2-1.map"


def read(n):
    with (ROOT / "results/scaling" / ("scaling_" + n + ".csv")).open() as f:
        return list(csv.DictReader(f))


def key(row):
    return tuple(int(row[c]) for c in ("N", "W"))


def result(r):
    o = r["effective_outcome"]
    return {
        "certified_by_route_relaxation": 0,
        "relaxation_feasible": 1,
        "undecided_hk_limit": 2,
        "undecided_timeout_postcheck": 3,
    }.get(o, 4)


def analyses():
    data = read("practical")
    rows = [r for r in data if r["seed_ok"] == "1" and r["effective_outcome"] != "root"]
    assert len(rows) == 782 and len(data) == 1000
    cert = lambda t: sum(result(r) == 0 for r in t)
    assert cert(rows) == 553
    cells = defaultdict(list)
    for r in rows:
        cells[key(r)].append(r)
    ns, ws = map(lambda x: sorted(set(x)), zip(*cells.keys()))
    M = [[round(100 * cert(cells[n, w]) / len(cells[n, w])) for w in ws] for n in ns]
    assert M == [
        [100, 86, 63, 57, 37],
        [95, 84, 58, 69, 39],
        [100, 89, 83, 62, 51],
        [87, 95, 74, 66, 61],
        [94, 96, 64, 67, 64],
    ]
    base = read("kmax")
    lookup = {r["fingerprint"]: r for r in base}
    follow = read("kmax_long")
    assert (
        len(lookup) == len(base) == 800
        and len(follow) == len(set(x["fingerprint"] for x in follow)) == 160
    )
    transitions = Counter()
    counts = defaultdict(lambda: [[0] * 4 for i in range(2)])
    for b in follow:
        a = lookup[b["fingerprint"]]
        assert all(a[t] == b[t] for t in ("N", "W", "map", "seed", "U", "fingerprint"))
        assert (a["deadline_ms"], b["deadline_ms"]) == ("1000", "30000")
        transitions[result(a), result(b)] += 1
        for j, r in enumerate((a, b)):
            counts[key(b)][j][result(r)] += 1
    assert transitions == Counter(
        {(0, 0): 30, (1, 1): 1, (3, 0): 23, (3, 1): 6, (3, 2): 98, (3, 3): 2}
    )
    assert len(counts) == 8 and all(sum(col) == 20 for group in counts.values() for col in group)
    print("Fig. 4a", M, "Fig. 4b", sorted(counts.items()), transitions)
    return ns, ws, M, sorted(counts.items()), rows


def dispersion(rows):
    def rank(a, p):
        return sorted(a)[math.ceil(len(a) * p) - 1]

    cuts = [rank([float(r["disp_norm"]) for r in rows], x) for x in [0.25, 0.5, 0.75]]
    rng = random.Random(20260817)
    ans = []
    for q in range(4):
        R = [r for r in rows if sum(float(r["disp_norm"]) > b for b in cuts) == q]
        clusters = defaultdict(lambda: [0, 0])
        for r in R:
            bucket = clusters[r["map"], r["seed"]]
            bucket[0] += int(result(r) == 0)
            bucket[1] += 1
        groups = [v for k, v in sorted(clusters.items())]
        boot = []
        for j in range(10000):
            c = n = 0
            for _ in groups:
                x, y = groups[rng.randrange(len(groups))]
                c += x
                n += y
            boot.append(100 * c / n)
        boot.sort()
        ans.append(
            (
                len(R),
                100 * sum(result(r) == 0 for r in R) / len(R),
                boot[250],
                boot[9750],
                rank([float(r["judge_ms"]) for r in R], 0.95),
            )
        )
    assert [[n, round(v, 1), round(l, 1), round(h, 1), round(t, 2)] for n, v, l, h, t in ans] == [
        [196, 67.3, 60.8, 73.8, 135.72],
        [195, 70.3, 64.2, 76.3, 35.77],
        [196, 74.0, 66.7, 81.3, 43.11],
        [195, 71.3, 65.3, 77.1, 69.78],
    ]
    print("Fig. S2 quartiles and 95% intervals", ans)
    return np.array(ans).T


def trajectory(warehouse=False):
    steps = {}
    targets = []
    if warehouse:
        grid = np.array(
            [
                [c in "@T" for c in row]
                for row in WAREHOUSE.read_text().splitlines()[4:]
            ]
        )
        assert grid.shape == (63, 161)
        fn, n, w, budgets = "improve", 30, 40, [28, 27]
    else:
        fn, grid, n, w, budgets = "dense", np.zeros((20, 20), bool), 10, 50, [17, 15]
    for line in (I / (fn + ".txt")).read_text().splitlines():
        s = line.split()
        if s[0] == "TARGET":
            targets.append(tuple(map(int, s[2:])))
        if s[0] == "STEP":
            steps[s[1], int(s[2]), int(s[3])] = tuple(map(int, s[4:]))
    assert len(set(targets)) == w
    plans = []
    for which, T in zip(["initial", "final"], budgets):
        pos = np.array([[steps[which, t, a] for a in range(n)] for t in range(T + 1)])
        assert (pos >= 0).all() and not grid[pos[:, :, 0], pos[:, :, 1]].any()
        assert (np.abs(np.diff(pos, axis=0)).sum(axis=2) <= 1).all()
        times = {}
        for t, row in enumerate(pos):
            pts = list(map(tuple, row))
            assert len(set(pts)) == n
            if t:
                edges = set(zip(prev, pts))
                assert not any((u, v) in edges for v, u in edges if u != v)
            for a, p in enumerate(pts):
                if p in targets:
                    times.setdefault(p, (t, a))
            prev = pts
        assert len(times) == w and max(t for t, a in times.values()) == T
        plans.append(pos)
        print("S1", fn, which, T, "coverage, motion, vertex and swap checks passed")
    assert np.array_equal(plans[0][0], plans[1][0])
    return np.array(targets), grid, plans, times


def toy():
    starts = [(2, 0), (2, 4)]
    targets = [(0, 0), (0, 1), (3, 1)]

    def d(a, b):
        return sum(abs(x - y) for x, y in zip(a, b))

    def duration(visits):
        return max(
            sum(d(a, b) for a, b in zip([start] + stops, stops))
            for start, stops in zip(starts, visits)
        )

    inc = [targets, []]
    opt = [targets[:2], targets[2:]]
    assert duration(inc) == 6 and duration(opt) == 4
    assert (
        min(
            duration([list(seq[:j]), list(seq[j:])])
            for seq in itertools.permutations(targets)
            for j in range(4)
        )
        == 4
    )
    assert max(min(d(s, t) for s in starts) for t in targets) == 3

    def steps(agent, stops):
        y, x = agent
        out = [agent]
        for ty, tx in stops:
            while y != ty:
                y += 1 if y < ty else -1
                out.append((y, x))
            while x != tx:
                x += 1 if x < tx else -1
                out.append((y, x))
        return out

    paths = []
    for assign in [inc, opt]:
        a, b = [steps(s, ts) for s, ts in zip(starts, assign)]
        assert set(a).isdisjoint(b)
        paths.append([np.array(p) for p in [a, b]])
    return starts, targets, paths
