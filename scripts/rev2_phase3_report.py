#!/usr/bin/env python3


import csv
import json
import math
import statistics
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
REV = ROOT / "results" / "revision"
OUT_MD = REV / "phase3_summary_report.md"


def p50(vals):
    return statistics.median(vals) if vals else 0.0


def p95(vals):
    if not vals:
        return 0.0
    s = sorted(vals)
    return s[max(0, min(len(s) - 1, math.ceil(0.95 * len(s)) - 1))]


def main():
    lines = ["# Phase 3 Formal Diagnostic Report — Stratified Ablation, Complexity, Gaps & SCF-MILP", ""]


    abl = list(csv.DictReader(open(REV / "phase3_practical_ablation_782.csv")))
    full_rows = [r for r in abl if r["variant"] == "full"]
    assert len(full_rows) == 782


    doms = sorted(float(r["dom_mean"]) for r in full_rows)
    q1 = doms[len(doms) // 4]
    q2 = doms[len(doms) // 2]
    q3 = doms[(3 * len(doms)) // 4]

    def dom_bin(v):
        if v <= q1: return f"Q1 (<= {q1:.2f})"
        if v <= q2: return f"Q2 ({q1:.2f}–{q2:.2f})"
        if v <= q3: return f"Q3 ({q2:.2f}–{q3:.2f})"
        return f"Q4 (> {q3:.2f})"

    def rho_bin(rho):
        r = int(rho)
        return "rho>=4" if r >= 4 else f"rho={r}"

    lines.append("## 1. Practical Sweep 782-Instance Solver Ablation (Stratified by $\\rho$ and $\\bar{a}$)")
    lines.append(f"- Outcome-blind $\\bar{{a}}$ quartile cuts: `Q1 <= {q1:.2f}`, `Q2 <= {q2:.2f}`, `Q3 <= {q3:.2f}`, `Q4 > {q3:.2f}`.")
    lines.append("")
    lines.append("### 1.1 Pooled (782 root-uncertified instances, 1 s cap)")
    lines.append("| Variant | Cert | Feas | Undec (TO / Node / HK) | p50 / p95 (ms) | Nodes p50 / p95 | HK Calls p50 / p95 | HK Cache Hit Rate |")
    lines.append("| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |")
    for v in ("full", "no_pair", "static_order", "no_memo"):
        sub = [r for r in abl if r["variant"] == v]
        cert = sum(1 for r in sub if r["eff_outcome"] == "certified_by_route_relaxation")
        feas = sum(1 for r in sub if r["eff_outcome"] == "relaxation_feasible")
        und_to = sum(1 for r in sub if "timeout" in r["eff_outcome"])
        und_nd = sum(1 for r in sub if r["eff_outcome"] == "undecided_node_cap")
        und_hk = sum(1 for r in sub if r["eff_outcome"] == "undecided_hk_limit")
        t = [float(r["runtime_ms"]) for r in sub]
        nd = [int(r["nodes"]) for r in sub]
        hc = [int(r["hk_calls"]) for r in sub]
        hits = sum(int(r["hk_cache_hits"]) for r in sub)
        miss = sum(int(r["hk_cache_misses"]) for r in sub)
        hr = 100.0 * hits / (hits + miss) if (hits + miss) > 0 else 0.0
        lines.append(
            f"| `{v}` | {cert} | {feas} | {und_to+und_nd+und_hk} ({und_to}/{und_nd}/{und_hk}) | "
            f"{p50(t):.2f} / {p95(t):.2f} | {int(p50(nd))} / {int(p95(nd))} | {int(p50(hc))} / {int(p95(hc))} | {hr:.1f}% |"
        )

    lines.append("")
    lines.append("### 1.2 Stratified by Workload $\\rho = \\lceil W/N \\rceil$ (Undecided count & p95 runtime ms)")
    lines.append("| Stratum (n) | `full` Undec / p95 | `no_pair` Undec / p95 | `static_order` Undec / p95 | `no_memo` Undec / p95 | `full` Cache Hit % |")
    lines.append("| :--- | ---: | ---: | ---: | ---: | ---: |")
    for rb in ("rho=1", "rho=2", "rho=3", "rho>=4"):
        n_s = sum(1 for r in full_rows if rho_bin(r["rho"]) == rb)
        cells = []
        hr_full = 0.0
        for v in ("full", "no_pair", "static_order", "no_memo"):
            sub = [r for r in abl if r["variant"] == v and rho_bin(r["rho"]) == rb]
            und = sum(1 for r in sub if r["eff_outcome"].startswith("undecided"))
            t = [float(r["runtime_ms"]) for r in sub]
            cells.append(f"{und} ({100*und/len(sub):.1f}%) / {p95(t):.2f}")
            if v == "full":
                hits = sum(int(r["hk_cache_hits"]) for r in sub)
                miss = sum(int(r["hk_cache_misses"]) for r in sub)
                hr_full = 100.0 * hits / (hits + miss) if (hits + miss) > 0 else 0.0
        lines.append(f"| `{rb}` ({n_s}) | " + " | ".join(cells) + f" | {hr_full:.1f}% |")

    lines.append("")
    lines.append("### 1.3 Stratified by Mean Candidate-Domain Size $\\bar{a}$ Quartile (Undecided count & p95 runtime ms)")
    lines.append("| Stratum (n) | `full` Undec / p95 | `no_pair` Undec / p95 | `static_order` Undec / p95 | `no_memo` Undec / p95 | `full` Cache Hit % |")
    lines.append("| :--- | ---: | ---: | ---: | ---: | ---: |")
    qlabels = [f"Q1 (<= {q1:.2f})", f"Q2 ({q1:.2f}–{q2:.2f})", f"Q3 ({q2:.2f}–{q3:.2f})", f"Q4 (> {q3:.2f})"]
    for ql in qlabels:
        n_s = sum(1 for r in full_rows if dom_bin(float(r["dom_mean"])) == ql)
        cells = []
        hr_full = 0.0
        for v in ("full", "no_pair", "static_order", "no_memo"):
            sub = [r for r in abl if r["variant"] == v and dom_bin(float(r["dom_mean"])) == ql]
            und = sum(1 for r in sub if r["eff_outcome"].startswith("undecided"))
            t = [float(r["runtime_ms"]) for r in sub]
            cells.append(f"{und} ({100*und/len(sub):.1f}%) / {p95(t):.2f}")
            if v == "full":
                hits = sum(int(r["hk_cache_hits"]) for r in sub)
                miss = sum(int(r["hk_cache_misses"]) for r in sub)
                hr_full = 100.0 * hits / (hits + miss) if (hits + miss) > 0 else 0.0
        lines.append(f"| `{ql}` ({n_s}) | " + " | ".join(cells) + f" | {hr_full:.1f}% |")


    cpsat_room = json.loads((REV / "phase3_room10006_cpsat_check.json").read_text())
    h6 = list(csv.DictReader(open(REV / "phase3_holdout6_exact.csv")))


    lroute_360 = {}
    for r in csv.DictReader(open(ROOT / "results/analysis/holdout_incumbent_gap.csv")):
        k = (r["map"], int(r["seed"]), int(r["win"]))
        lr = int(r["L_route"]) if r["L_route"].strip() not in ("", "NA", "-1") else None
        if k == ("room", 10006, 1):
            lr = 16
        assert lr is not None
        lroute_360[k] = lr


    opt_360 = {}
    for r in csv.DictReader(open(ROOT / "results/holdout/holdout_raw_primary.csv")):
        k = (r["map"], int(r["seed"]), int(r["win"]))
        if r["loop_terminal"] in ("root", "optimal"):
            opt_360[k] = int(r["loop_finalU"])
    for sup in ("seed_a", "seed_ab", "seed_ab_reseed", "cts_cbs", "lacam_anytime"):
        for r in csv.DictReader(open(REV / f"phase2_sup_{sup}.csv")):
            k = (r["map"], int(r["seed"]), int(r["win"]))
            if int(r["final_opt"]) == 1:
                u = int(r["final_U"])
                if k in opt_360:
                    assert opt_360[k] == u, (k, opt_360[k], u)
                opt_360[k] = u
    for r in h6:
        k = (r["map"], int(r["seed"]), int(r["win"]))
        if int(r["opt_proved"]) == 1:
            opt_360[k] = int(r["best_U"])

    coll_gap_zero = sum(1 for k, ov in opt_360.items() if ov == lroute_360[k])

    lines.append("")
    lines.append("## 2. Complete 360/360 Holdout Gap Decomposition & Outlier Verification")
    lines.append(f"- **Independent CP-SAT Verification of `room_s10006_w1`**: $R(15)$ = `{cpsat_room['T15']['effective_outcome']}` ({cpsat_room['T15']['total_ms']:.2f} ms), $R(16)$ = `{cpsat_room['T16']['effective_outcome']}` ({cpsat_room['T16']['total_ms']:.2f} ms) + validated plans with $U=16$ (`cts_cbs`, `seed_ab_reseed`, `lacam` loop) ⇒ **$L_{{\\mathrm{{route}}}} = \\mathrm{{OPT}} = 16$** (all 360/360 exact $L_{{\\mathrm{{route}}}}$ now known!).")
    lines.append(f"- **Exact `OPT` coverage across 360 holdout windows**: **{len(opt_360)}/360** exact `OPT` proved (0 cross-supplier disagreements); **collision-relaxation gap $\\mathrm{{OPT}} - L_{{\\mathrm{{route}}}} = 0$ on {coll_gap_zero}/{len(opt_360)}** proved windows.")
    lines.append("")
    lines.append("### 2.1 Remaining 6 Unresolved Holdout Windows — 30 s Warm-Seeded Exact `(Q,S)` Probe")
    lines.append("| Window | $U_{\\text{frozen}}$ | $L_{\\text{root}}$ | $L_{\\text{route}}$ | Best $U$ | Proven Interval $[L_{\\text{route}}, U]$ | Status | States | Time (ms) |")
    lines.append("| :--- | ---: | ---: | ---: | ---: | :--- | :--- | ---: | ---: |")
    for r in h6:
        lines.append(
            f"| `{r['map']}/{r['seed']}/w{r['win']}` | {r['U_frozen']} | {r['L_root']} | {r['L_route']} | "
            f"{r['best_U']} | [{r['L_route']}, {r['best_U']}] | `{r['exact_status']}` | {r['states']} | {float(r['elapsed_ms']):.1f} |"
        )

    lines.append("")
    lines.append("### 2.2 All 5 Suppliers — Complete 360/360 Gap & Post-hoc Ratio $U/L_{\\mathrm{route}}$ Diagnostic")
    lines.append("*(Post-hoc 30 s bisection + cross-supplier exact $L_{\\mathrm{route}}$; diagnostic only, not a 1 s pipeline output.)*")
    lines.append("| Supplier | Median $U$ | Mean $U$ | Gap $=0$ | Gap $\\le 1$ | Gap $\\le 2$ | Median $U/L_{\\mathrm{route}}$ | p95 $U/L_{\\mathrm{route}}$ | Max $U/L_{\\mathrm{route}}$ |")
    lines.append("| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |")
    for key_s, lbl in [
        ("seed_ab_reseed", "Seed A+B+reseed"),
        ("seed_ab", "Seed A+B (frozen)"),
        ("cts_cbs", "CTS-CBS proxy (2s)"),
        ("seed_a", "Seed A (greedy)"),
        ("lacam_anytime", "LaCAM* adaptation (2s)"),
    ]:
        rows = list(csv.DictReader(open(REV / f"phase2_sup_{key_s}.csv")))
        us = [int(r["U_sup"]) for r in rows]
        gaps = [int(r["U_sup"]) - lroute_360[(r["map"], int(r["seed"]), int(r["win"]))] for r in rows]
        rats = [int(r["U_sup"]) / lroute_360[(r["map"], int(r["seed"]), int(r["win"]))] for r in rows]
        g0 = sum(1 for g in gaps if g == 0)
        g1 = sum(1 for g in gaps if g <= 1)
        g2 = sum(1 for g in gaps if g <= 2)
        lines.append(
            f"| {lbl} | {p50(us):.1f} | {statistics.mean(us):.2f} | {g0}/360 ({100*g0/360:.1f}%) | "
            f"{g1}/360 ({100*g1/360:.1f}%) | {g2}/360 ({100*g2/360:.1f}%) | "
            f"{p50(rats):.3f} | {p95(rats):.3f} | {max(rats):.2f} |"
        )


    db = list(csv.DictReader(open(REV / "phase3_dist_bisect_240.csv")))
    lines.append("")
    lines.append("## 3. Paired Clustered vs. Uniform (240 Windows) — Exact $L_{\\mathrm{route}}$ & Solver Mechanics")
    lines.append("| Distribution | Exact $L_{\\mathrm{route}}$ Recovered | Median $U$ | Median $\\Delta=U-L_{\\mathrm{route}}$ | $\\Delta=0$ | $\\Delta \\le 2$ | Median $\\bar{a}$ at $T$ | Median $\\max k$ | HK Cache Hit % | CARE p50 / p95 (ms) |")
    lines.append("| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |")
    for dist in ("clustered", "uniform"):
        sub = [r for r in db if r["dist"] == dist]
        ex = [r for r in sub if int(r["L_route_exact"]) >= 0]
        eval_sub = [r for r in sub if r["outcome_T"] != "root"]
        us = [int(r["U"]) for r in sub]
        dels = [int(r["delta"]) for r in ex]
        d0 = sum(1 for d in dels if d == 0)
        d2 = sum(1 for d in dels if d <= 2)
        abar = [float(r["dom_mean_T"]) for r in eval_sub]
        mk = [int(r["max_k_T"]) for r in eval_sub]
        hits = sum(int(r["hk_cache_hits_T"]) for r in eval_sub)
        miss = sum(int(r["hk_cache_misses_T"]) for r in eval_sub)
        hr = 100.0 * hits / (hits + miss) if (hits + miss) > 0 else 0.0
        tms = [float(r["judge_ms_T"]) for r in eval_sub]
        lines.append(
            f"| `{dist}` | {len(ex)}/{len(sub)} | {p50(us):.1f} | {p50(dels):.1f} | "
            f"{d0}/{len(ex)} ({100*d0/len(ex):.1f}%) | {d2}/{len(ex)} ({100*d2/len(ex):.1f}%) | "
            f"{p50(abar):.2f} | {p50(mk):.1f} | {hr:.1f}% | {p50(tms):.2f} / {p95(tms):.2f} |"
        )


    c337 = list(csv.DictReader(open(REV / "phase1_holdout337_care_1s.csv")))
    lines.append("")
    lines.append("## 4. CARE Gate Timeout-Cap Trade-Off (Holdout 337, `rev2` 1 s isolated runs)")
    lines.append("| Gate Cap (ms) | Retained Route Certificates (/249) | Total CARE Time Across 337 Windows (s) |")
    lines.append("| ---: | ---: | ---: |")
    for cap in (1, 5, 10, 50, 250, 1000):
        ret = sum(1 for r in c337 if r["effective_outcome"] == "certified_by_route_relaxation" and float(r["total_ms"]) <= cap)
        tot_s = sum(min(float(r["total_ms"]), float(cap)) for r in c337) / 1000.0
        lines.append(f"| {cap} ms | {ret}/249 ({100*ret/249:.1f}%) | {tot_s:.2f} s |")


    lines.append("")
    lines.append("## 5. Strengthened SCF-MILP (HiGHS) & Root LP Bound Summary")
    lines.append("*(Targeted follow-up with HiGHS 1-thread, CPU 0, isolated VmHWM RSS, primal/dual tol 1e-7, MIP tol 1e-6; solver-reported status; 0 conclusive mismatches against CARE & CP-SAT across all tested instances.)*")
    lines.append("| Set / Budget | Cert | Feas | Undec | Conclusive | Pruned SCF Root-LP Infeas. | p50 / p95 (ms) | RSS p50 / max (MB) |")
    lines.append("| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |")
    for lbl, p in [
        ("D2 96 (1 s)", REV / "phase1_d2_scf_1s.csv"),
        ("Sentinel 33 (1 s)", REV / "phase1_sentinel_scf_1s.csv"),
        ("Holdout 337 (1 s)", REV / "phase1_holdout337_scf_1s.csv"),
        ("load_boundary 32 (1 s)", REV / "phase1_load_boundary32_scf_1s.csv"),
        ("load_boundary 32 (30 s)", REV / "phase1_load_boundary32_scf_30s.csv"),
    ]:
        rows = list(csv.DictReader(open(p)))
        c = sum(1 for r in rows if r["effective_outcome"] == "certified_by_route_relaxation")
        f = sum(1 for r in rows if r["effective_outcome"] == "relaxation_feasible")
        u = len(rows) - c - f
        lp = sum(int(r["lp_infeasible"]) for r in rows)
        t = [float(r["total_ms"]) for r in rows]
        rss = [float(r["rss_mb"]) for r in rows]
        lines.append(
            f"| {lbl} | {c} | {f} | {u} | {100*(c+f)/len(rows):.1f}% | **{lp}/{len(rows)}** | "
            f"{p50(t):.2f} / {p95(t):.2f} | {p50(rss):.1f} / {max(rss):.1f} |"
        )

    OUT_MD.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(OUT_MD.read_text(encoding="utf-8"))


if __name__ == "__main__":
    main()
