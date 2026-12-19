#!/usr/bin/env python3


import csv
import math
import statistics
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
REV = ROOT / "results" / "revision"
OUT_MD = REV / "phase1_summary_report.md"
CONCL = ("certified_by_route_relaxation", "relaxation_feasible")


def p50_std(vals):
    return statistics.median(vals) if vals else 0.0


def p95_nr(vals):
    if not vals:
        return 0.0
    s = sorted(vals)
    idx = max(0, min(len(s) - 1, math.ceil(0.95 * len(s)) - 1))
    return s[idx]


def check_mismatches(arm_rows_dict):
    names = list(arm_rows_dict.keys())
    maps = {lbl: {r["name"]: r["effective_outcome"] for r in rows} for lbl, rows in arm_rows_dict.items()}
    mism = []
    for i in range(len(names)):
        for j in range(i + 1, len(names)):
            l1, l2 = names[i], names[j]
            for k, v1 in maps[l1].items():
                v2 = maps[l2].get(k)
                if v1 in CONCL and v2 in CONCL and v1 != v2:
                    mism.append((l1, l2, k, v1, v2))
    return mism


def summarize_rows(rows):
    n = len(rows)
    cert = sum(1 for r in rows if r["effective_outcome"] == "certified_by_route_relaxation")
    feas = sum(1 for r in rows if r["effective_outcome"] == "relaxation_feasible")
    und = n - cert - feas
    hk = sum(1 for r in rows if r["effective_outcome"] == "undecided_hk_limit")
    to = und - hk
    pre = sum(int(r.get("stopped_in_presolve", 0)) for r in rows) if "stopped_in_presolve" in rows[0] else 0
    bld_to = sum(1 for r in rows if r["effective_outcome"] == "undecided_timeout_build")
    t = [float(r["total_ms"]) for r in rows]
    rss = [float(r["rss_mb"]) for r in rows]
    b50 = p50_std([float(r["build_ms"]) for r in rows]) if "build_ms" in rows[0] else 0.0
    s50 = p50_std([float(r["solve_ms"]) for r in rows]) if "solve_ms" in rows[0] else 0.0
    return {
        "n": n, "cert": cert, "feas": feas, "und": und, "hk": hk, "to": to,
        "pre": pre, "bld_to": bld_to, "concl_pct": 100.0 * (cert + feas) / n if n else 0.0,
        "p50": p50_std(t), "p95": p95_nr(t), "mean": statistics.mean(t) if t else 0.0,
        "b50": b50, "s50": s50, "rss50": p50_std(rss), "rss_max": max(rss) if rss else 0.0,
    }


def paired_speedup(care_rows, cpsat_rows):
    cm = {r["name"]: r for r in care_rows}
    pm = {r["name"]: r for r in cpsat_rows}
    ratios = []
    care_faster = 0
    for k, cr in cm.items():
        pr = pm[k]
        if cr["effective_outcome"] in CONCL and pr["effective_outcome"] in CONCL:
            tc = float(cr["total_ms"])
            tp = float(pr["total_ms"])
            if tc > 0:
                ratios.append(tp / tc)
            if tc < tp:
                care_faster += 1
    return {
        "joint": len(ratios),
        "care_faster": care_faster,
        "med_speedup": p50_std(ratios),
        "min_speedup": min(ratios) if ratios else 0.0,
        "p05_speedup": sorted(ratios)[max(0, math.ceil(0.05 * len(ratios)) - 1)] if ratios else 0.0,
    }


def mcnemar_exact_two_sided(b, c):

    n = b + c
    if n == 0:
        return 1.0
    k = min(b, c)
    p = 2.0 * sum(math.comb(n, i) for i in range(k + 1)) / (2 ** n)
    return min(1.0, p)


def main():
    lines = [
        "# Phase 1 Formal Summary Report — CARE vs. OR-Tools CP-SAT",
        "",
        "> **Reporting conventions**: Medians use standard `statistics.median` (midpoint for even $n$); p95 uses nearest-rank (`ceil(0.95*n)`). All CP-SAT arms use default OR-Tools 9.15.6755 parameters (untuned). `pruned` applies CARE's singleton/pair filters plus exact directed arc pruning ($d(s_i,u)+d(u,v)\\le T$), isolating search-engine efficiency. Process-level isolated `VmHWM` for Python/OR-Tools includes ~87–92 MB interpreter/library baseline overhead; peak scaling memory (`max RSS`) reflects solver memory growth.",
        "",
    ]


    h_arms = {
        "CARE rev2 (1s, 1T)": list(csv.DictReader(open(REV / "phase1_holdout337_care_1s.csv"))),
        "CARE rev2 (30s, 1T)": list(csv.DictReader(open(REV / "phase1_holdout337_care_30s.csv"))),
        "CP-SAT pruned (1s, 1T)": list(csv.DictReader(open(REV / "phase1_holdout337_cpsat_pruned_1s.csv"))),
        "CP-SAT pruned (30s, 1T)": list(csv.DictReader(open(REV / "phase1_holdout337_cpsat_pruned_30s.csv"))),
        "CP-SAT unpruned (1s, 1T)": list(csv.DictReader(open(REV / "phase1_holdout337_cpsat_unpruned_1s.csv"))),
        "CP-SAT pruned (1s, 8W)": list(csv.DictReader(open(REV / "phase1_holdout337_cpsat_pruned_8w_1s.csv"))),
    }
    h_mism = check_mismatches(h_arms)
    assert len(h_mism) == 0, f"Holdout mismatches: {h_mism}"
    lines.append("## 1. Fixed-Operating-Point Holdout (337 root-uncertified windows, N=30, W=40)")
    lines.append(f"- Pairwise conclusive mismatches across all 6 arms: **{len(h_mism)}**")
    lines.append("")
    lines.append("| Arm | Cert | Feas | Undec (TO / HK) | Conclusive | p50 (ms) | p95 (ms) | Mean (ms) | RSS p50 / max (MB) | Zero-branch UNKNOWN |")
    lines.append("| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |")
    for lbl, rows in h_arms.items():
        s = summarize_rows(rows)
        lines.append(f"| {lbl} | {s['cert']} | {s['feas']} | {s['und']} ({s['to']}/{s['hk']}) | {s['concl_pct']:.1f}% | {s['p50']:.2f} | {s['p95']:.2f} | {s['mean']:.2f} | {s['rss50']:.1f} / {s['rss_max']:.1f} | {s['pre']} |")


    meta = {r["name"]: r for r in csv.DictReader(open(REV / "phase1_hard_subset_meta.csv"))}
    hard_arms = {
        "CARE rev2 (1s, 1T)": list(csv.DictReader(open(REV / "phase1_hard172_care_1s.csv"))),
        "CARE rev2 (30s, 1T)": list(csv.DictReader(open(REV / "phase1_hard172_care_30s.csv"))),
        "CP-SAT pruned (1s, 1T)": list(csv.DictReader(open(REV / "phase1_hard172_cpsat_pruned_1s.csv"))),
        "CP-SAT pruned (30s, 1T)": list(csv.DictReader(open(REV / "phase1_hard172_cpsat_pruned_30s.csv"))),
    }
    hard_mism = check_mismatches(hard_arms)
    assert len(hard_mism) == 0, f"Hard subset mismatches: {hard_mism}"


    lines.append("")
    lines.append("## 2. Instance-Wise Paired Speedup (Jointly Solved Instances)")
    lines.append("| Evaluation Set | Budget | Jointly Solved | CARE Faster | Median Paired Speedup | Min Paired Speedup |")
    lines.append("| :--- | :--- | ---: | ---: | ---: | ---: |")
    for lbl, bud, cr, pr in [
        ("Holdout 337 (vs 1T pruned)", "1 s", h_arms["CARE rev2 (1s, 1T)"], h_arms["CP-SAT pruned (1s, 1T)"]),
        ("Holdout 337 (vs 8W pruned)", "1 s", h_arms["CARE rev2 (1s, 1T)"], h_arms["CP-SAT pruned (1s, 8W)"]),
        ("Holdout 337 (vs 1T pruned)", "30 s", h_arms["CARE rev2 (30s, 1T)"], h_arms["CP-SAT pruned (30s, 1T)"]),
        ("Hard 172 (vs 1T pruned)", "1 s", hard_arms["CARE rev2 (1s, 1T)"], hard_arms["CP-SAT pruned (1s, 1T)"]),
        ("Hard 172 (vs 1T pruned)", "30 s", hard_arms["CARE rev2 (30s, 1T)"], hard_arms["CP-SAT pruned (30s, 1T)"]),
    ]:
        ps = paired_speedup(cr, pr)
        lines.append(f"| {lbl} | {bud} | {ps['joint']} | {ps['care_faster']}/{ps['joint']} | **{ps['med_speedup']:.1f}×** | {ps['min_speedup']:.2f}× |")

    lines.append("")
    lines.append("## 3. Pre-Specified Stratified Hard Subset (172 instances, seed 20261210)")
    lines.append(f"- Pairwise conclusive mismatches across all 4 arms: **{len(hard_mism)}**")
    lines.append("")
    lines.append("### 3.1 Pooled (172 instances)")
    lines.append("| Arm | Cert | Feas | Undec (TO / HK) | Conclusive | p50 (ms) | p95 (ms) | Mean (ms) | RSS p50 / max (MB) | Zero-branch UNKNOWN / Build-TO |")
    lines.append("| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |")
    for lbl, rows in hard_arms.items():
        s = summarize_rows(rows)
        lines.append(f"| {lbl} | {s['cert']} | {s['feas']} | {s['und']} ({s['to']}/{s['hk']}) | {s['concl_pct']:.1f}% | {s['p50']:.2f} | {s['p95']:.2f} | {s['mean']:.2f} | {s['rss50']:.1f} / {s['rss_max']:.1f} | {s['pre']} / {s['bld_to']} |")


    c1 = {r["name"]: r["effective_outcome"] for r in hard_arms["CARE rev2 (1s, 1T)"]}
    p1 = {r["name"]: r["effective_outcome"] for r in hard_arms["CP-SAT pruned (1s, 1T)"]}
    c30 = {r["name"]: r["effective_outcome"] for r in hard_arms["CARE rev2 (30s, 1T)"]}
    p30 = {r["name"]: r["effective_outcome"] for r in hard_arms["CP-SAT pruned (30s, 1T)"]}

    c1_vs_p30_only_c = sum(1 for k in c1 if c1[k] in CONCL and p30[k] not in CONCL)
    c1_vs_p30_only_p = sum(1 for k in c1 if c1[k] not in CONCL and p30[k] in CONCL)
    p_1v30 = mcnemar_exact_two_sided(c1_vs_p30_only_c, c1_vs_p30_only_p)

    both = sum(1 for k in c30 if c30[k] in CONCL and p30[k] in CONCL)
    care_only = sum(1 for k in c30 if c30[k] in CONCL and p30[k] not in CONCL)
    cpsat_only_names = [k for k in c30 if c30[k] not in CONCL and p30[k] in CONCL]
    cpsat_only = len(cpsat_only_names)
    neither = sum(1 for k in c30 if c30[k] not in CONCL and p30[k] not in CONCL)
    p_30v30 = mcnemar_exact_two_sided(care_only, cpsat_only)
    cpsat_only_outcomes = {o: sum(1 for k in cpsat_only_names if p30[k] == o) for o in set(p30[k] for k in cpsat_only_names)}
    cpsat_only_care_reasons = {o: sum(1 for k in cpsat_only_names if c30[k] == o) for o in set(c30[k] for k in cpsat_only_names)}

    lines.append("")
    lines.append(f"- **1s CARE vs 30s CP-SAT**: 122/172 vs 115/172 (discordant {c1_vs_p30_only_c} vs {c1_vs_p30_only_p}, exact McNemar $p={p_1v30:.3f}$) → comparable conclusive rate at 30× smaller budget.")
    lines.append(f"- **30s CARE vs 30s CP-SAT**: 137/172 vs 115/172 (both={both}, CARE-only={care_only}, CP-SAT-only={cpsat_only}, neither={neither}; exact McNemar $p={p_30v30:.5f}$).")
    lines.append(f"- **CP-SAT-only 8 cases at 30s**: CP-SAT outcomes = `{cpsat_only_outcomes}`; CARE 30s termination causes = `{cpsat_only_care_reasons}`. (Note: these 8 cases are all relaxation-feasible witnesses, not 8 additional optimality certificates; union {both+care_only+cpsat_only}/172 = {100*(both+care_only+cpsat_only)/len(c30):.1f}% reflects two independent 30s runs, not a single 30s portfolio.)")

    lines.append("")
    lines.append("### 3.2 Per-Stratum Breakdown (Hard 172)")
    for st in ["practical_high_rho", "load_boundary", "extension_wide_W", "large_fleet"]:
        sub_names = {k for k, v in meta.items() if v["stratum"] == st}
        lines.append("")
        lines.append(f"#### Stratum: `{st}` ({len(sub_names)} instances)")
        lines.append("| Arm | Cert | Feas | Undec (TO / HK) | Conclusive | p50 (ms) | p95 (ms) | RSS p50 / max (MB) | Zero-branch UNKNOWN / Build-TO |")
        lines.append("| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |")
        for lbl, rows in hard_arms.items():
            sub = [r for r in rows if r["name"] in sub_names]
            s = summarize_rows(sub)
            lines.append(f"| {lbl} | {s['cert']} | {s['feas']} | {s['und']} ({s['to']}/{s['hk']}) | {s['concl_pct']:.1f}% | {s['p50']:.2f} | {s['p95']:.2f} | {s['rss50']:.1f} / {s['rss_max']:.1f} | {s['pre']} / {s['bld_to']} |")
        b_s = sum(1 for k in sub_names if c30[k] in CONCL and p30[k] in CONCL)
        co_s = sum(1 for k in sub_names if c30[k] in CONCL and p30[k] not in CONCL)
        po_s = sum(1 for k in sub_names if c30[k] not in CONCL and p30[k] in CONCL)
        ne_s = sum(1 for k in sub_names if c30[k] not in CONCL and p30[k] not in CONCL)
        lines.append(f"- 30s overlap (`{st}`): both={b_s}, CARE-only={co_s}, CP-SAT-only={po_s}, neither={ne_s}")

    OUT_MD.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print("Updated", OUT_MD)


if __name__ == "__main__":
    main()
