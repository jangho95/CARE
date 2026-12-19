import csv
from collections import defaultdict

def replay(path):
    rows = list(csv.DictReader(open(path)))
    runs = defaultdict(list)
    for r in rows:
        runs[(r["map"], r["seed"])].append(r)
    stats = {"judged": 0, "censored": [], "worst": (0.0, None)}
    for key in runs:
        wins = sorted(runs[key], key=lambda r: int(r["win"]))
        t_dispatch = 0.0
        t_free = 0.0
        for r in wins:
            U = float(r["U"])
            if r["root_cert"] == "0":
                stats["judged"] += 1
                svc = float(r["judge_ms"]) / 1000.0
                finish = max(t_dispatch, t_free) + svc
                t_free = finish
                arr = finish - t_dispatch
                if arr > U:
                    stats["censored"].append((r["map"], r["seed"], r["win"],
                                              round(arr, 3), U))
                ratio = arr / U if U > 0 else float("inf")
                if ratio > stats["worst"][0]:
                    stats["worst"] = (ratio, (r["map"], r["seed"], r["win"],
                                              round(arr, 3), U))
            t_dispatch += U
    return rows, stats


