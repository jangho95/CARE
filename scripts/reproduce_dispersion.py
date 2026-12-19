#!/usr/bin/env python3


import csv
import hashlib
import math
import os
import random
from collections import defaultdict

os.environ["SOURCE_DATE_EPOCH"] = "1797206400"
from paper_graphics import figures
import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUTPUT = os.path.join(ROOT, "reproduced")
os.makedirs(OUTPUT, exist_ok=True)
RAW = os.path.join(ROOT, "results/scaling/scaling_practical.csv")
LOCK = "31bdd62bb68f19607ad248d8b49756ee1417c58c89df37f0c273485646574ad4"
B = 10000
SEED = 20260817
MAPS = ["warehouse", "room", "random", "den520d"]

h = hashlib.sha256(open(RAW, "rb").read()).hexdigest()
if h != LOCK:
    raise SystemExit(f"ABORT: {RAW} sha256 {h} != locked {LOCK}")

with open(RAW, newline="") as raw:
    rows = list(csv.DictReader(raw))
ok = [r for r in rows if r["seed_ok"] == "1"]
den = [r for r in ok if r["effective_outcome"] != "root"]
assert len(ok) == 1000 and len(den) == 782


def nearest_rank(sorted_vals, q):
    return sorted_vals[max(0, math.ceil(q * len(sorted_vals)) - 1)]


dv = sorted(float(r["disp_norm"]) for r in den)
E1, E2, E3 = (nearest_rank(dv, q) for q in (0.25, 0.5, 0.75))


def quart(r):
    v = float(r["disp_norm"])
    return 0 if v <= E1 else 1 if v <= E2 else 2 if v <= E3 else 3


def p(vals, q):
    s = sorted(vals)
    return s[max(0, math.ceil(q * len(s)) - 1)] if s else float("nan")


def cert(rs):
    return [r for r in rs if r["effective_outcome"] == "certified_by_route_relaxation"]


def rate_ci(rs, rng):
    cl = defaultdict(lambda: [0, 0])
    for r in rs:
        k = (r["map"], r["seed"])
        cl[k][1] += 1
        if r["effective_outcome"] == "certified_by_route_relaxation":
            cl[k][0] += 1
    clusters = [tuple(v) for _, v in sorted(cl.items())]
    vals = []
    for _ in range(B):
        c = s = 0
        for _ in range(len(clusters)):
            a, b = clusters[rng.randrange(len(clusters))]
            c += a
            s += b
        vals.append(c / s if s else 0.0)
    vals.sort()
    return vals[int(0.025 * B)], vals[min(B - 1, int(0.975 * B))]


gap_med = nearest_rank(sorted(float(r["gap_rel"]) for r in den), 0.5)

Q = [[r for r in den if quart(r) == q] for q in range(4)]
rng = random.Random(SEED)
CI = [rate_ci(Q[q], rng) for q in range(4)]

L = []
A = L.append
A("# Figure S2. Normalized target dispersion")
A("")
A(f"Verified scaling_practical.csv (SHA-256 {LOCK}). The primary sample contains "
  "782 root-uncertified cases. The auxiliary summary includes all 1,000 cases.")
A(f"Bootstrap samples per quartile = {B}, seed = {SEED}.")
A(f"Nearest-rank cutoffs (ties stay in the lower quartile) = {E1:.4f}, {E2:.4f}, {E3:.4f}.")
A("")
A("## Primary sample")
A("")
A("| Quartile | Cases | Certified | 95% CI | Feasible | Timeout | Other undecided | "
  "Solver p50/p95 (ms) | Median relative gap |")
A("|---|---|---|---|---|---|---|---|---|")
for q in range(4):
    rs = Q[q]
    c = len(cert(rs))
    fe = sum(r["effective_outcome"] == "relaxation_feasible" for r in rs)
    to = sum(r["effective_outcome"].startswith("undecided_timeout") for r in rs)
    un = sum(r["effective_outcome"].startswith("undecided") for r in rs) - to
    A(f"| Q{q+1} | {len(rs)} | {100*c/len(rs):.1f}% ({c}/{len(rs)}) | "
      f"[{100*CI[q][0]:.1f}, {100*CI[q][1]:.1f}]% | {100*fe/len(rs):.1f}% | "
      f"{100*to/len(rs):.1f}% | {100*un/len(rs):.1f}% | "
      f"{p([float(r['judge_ms']) for r in rs],0.5):.2f}/"
      f"{p([float(r['judge_ms']) for r in rs],0.95):.2f} | "
      f"{p([float(r['gap_rel']) for r in rs],0.5):.3f} |")
A("")
A("## Direct certification over all 1,000 cases using the same cutoffs")
A("")
A("| Quartile | Cases | Root | Route | Direct |")
A("|---|---|---|---|---|")
for q in range(4):
    rs = [r for r in ok if quart(r) == q]
    rc = sum(r["effective_outcome"] == "root" for r in rs)
    qc = len(cert(rs))
    A(f"| Q{q+1} | {len(rs)} | {rc} | {qc} | "
      f"{100*(rc+qc)/len(rs):.1f}% ({rc+qc}/{len(rs)}) |")
A("")
A("## Rates by load and quartile (parentheses indicate fewer than ten cases)")
A("")
rhos = sorted({math.ceil(int(r["W"]) / int(r["N"])) for r in den})
A("| ρ | " + " | ".join(f"Q{q+1}" for q in range(4)) + " |")
A("|---|" + "---|" * 4)
for rho in rhos:
    row = [str(rho)]
    for q in range(4):
        rs = [r for r in Q[q] if math.ceil(int(r["W"]) / int(r["N"])) == rho]
        if not rs:
            row.append("—")
        else:
            v = f"{100*len(cert(rs))/len(rs):.0f}% ({len(rs)})"
            row.append(f"({v})" if len(rs) < 10 else v)
    A("| " + " | ".join(row) + " |")
A("")
A("## Rates by map family")
A("")
A("| family | " + " | ".join(f"Q{q+1}" for q in range(4)) + " |")
A("|---|" + "---|" * 4)
for m in MAPS:
    row = [m]
    for q in range(4):
        rs = [r for r in Q[q] if r["map"] == m]
        row.append(f"{100*len(cert(rs))/len(rs):.0f}% ({len(rs)})" if rs else "—")
    A("| " + " | ".join(row) + " |")
A("")
A(f"## Sensitivity by quartile and median relative gap "
  f"({gap_med:.3f})")
A("")
A("| gap_rel | " + " | ".join(f"Q{q+1}" for q in range(4)) + " |")
A("|---|" + "---|" * 4)
for lo in (True, False):
    row = ["≤median" if lo else ">median"]
    for q in range(4):
        rs = [r for r in Q[q] if (float(r["gap_rel"]) <= gap_med) == lo]
        row.append(f"{100*len(cert(rs))/len(rs):.0f}% ({len(rs)})" if rs else "—")
    A("| " + " | ".join(row) + " |")
A("")
A("The analysis describes associations. The intervals quantify sampling uncertainty.")

report = "\n".join(L) + "\n"
out = os.path.join(OUTPUT, "dispersion_report.md")
tmp = out + ".tmp"
with open(tmp, "w", encoding="utf-8") as out_file:
    out_file.write(report)
os.replace(tmp, out)
print(report)


rates = [100 * len(cert(Q[q])) / len(Q[q]) for q in range(4)]
mac = ["% AUTO-GENERATED by scripts/reproduce_dispersion.py from locked artifacts."]
for q in range(4):
    mac.append(f"\\newcommand{{\\DispQ{'ABCD'[q]}}}{{{rates[q]:.1f}\\%}}")
    mac.append(f"\\newcommand{{\\DispQ{'ABCD'[q]}Lo}}{{{100*CI[q][0]:.1f}\\%}}")
    mac.append(f"\\newcommand{{\\DispQ{'ABCD'[q]}Hi}}{{{100*CI[q][1]:.1f}\\%}}")
mac.append(f"\\newcommand{{\\DispSpread}}{{{max(rates)-min(rates):.1f}}}")
gen = os.path.join(OUTPUT, "dispersion.tex")
tmp = gen + ".tmp"
with open(tmp, "w", encoding="utf-8") as out_file:
    out_file.write("\n".join(mac) + "\n")
os.replace(tmp, gen)


jp = [p([float(r["judge_ms"]) for r in Q[q]], 0.95) for q in range(4)]
data = np.array([[len(Q[q]), rates[q], 100 * CI[q][0], 100 * CI[q][1], jp[q]]
                 for q in range(4)]).T
figures.apply_publication_style()
figures.make_trend(data)
print("wrote reproduced/fig_dispersion.pdf and reproduced/dispersion.tex")
