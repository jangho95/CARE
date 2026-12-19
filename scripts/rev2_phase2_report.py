#!/usr/bin/env python3


import csv
import math
import statistics
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
REV = ROOT / "results" / "revision"
OUT_MD = REV / "phase2_summary_report.md"


def p50(vals):
    return statistics.median(vals) if vals else 0.0


def p95(vals):
    if not vals:
        return 0.0
    s = sorted(vals)
    return s[max(0, min(len(s) - 1, math.ceil(0.95 * len(s)) - 1))]


def main():
    lines = ["# Phase 2 Formal Summary Report — Suppliers, Target Distribution, and Stopping-Gate Value", ""]


    gap_map = {}
    for r in csv.DictReader(open(ROOT / "results/analysis/holdout_incumbent_gap.csv")):
        k = (r["map"], int(r["seed"]), int(r["win"]))
        lr = int(r["L_route"]) if r["L_route"].strip() not in ("", "NA", "-1") else None
        lo = int(r["route_lo"])
        hi = int(r["route_hi"])
        gap_map[k] = (lr, lo, hi)


    sups = [
        ("seed_a", "Seed A (greedy PIBT)"),
        ("seed_ab", "Seed A+B (frozen baseline)"),
        ("seed_ab_reseed", "Seed A+B+reseed (≤10, 1s)"),
        ("cts_cbs", "CTS-CBS proxy (2s)"),
        ("lacam_anytime", "LaCAM* adaptation (2s)"),
    ]
    sup_data = {}
    admiss_violations = 0
    cert_lroute_mismatches = 0

    for key_s, _ in sups:
        rows = list(csv.DictReader(open(REV / f"phase2_sup_{key_s}.csv")))
        assert len(rows) == 360, (key_s, len(rows))
        sup_data[key_s] = rows
        for r in rows:
            if int(r["plan_valid"]) != 1:
                continue
            k = (r["map"], int(r["seed"]), int(r["win"]))
            u = int(r["U_sup"])
            lr, lo, hi = gap_map[k]
            if u < lo:
                admiss_violations += 1
                print(f"ADMISSIBILITY VIOLATION: {key_s} {k} U={u} < route_lo={lo}")
            if lr is not None:
                eff = r["care_eff"]
                if eff == "certified_by_route_relaxation" and u != lr:
                    cert_lroute_mismatches += 1
                    print(f"CERT MISMATCH: {key_s} {k} U={u} != L_route={lr}")
                if eff == "relaxation_feasible" and u == lr:
                    cert_lroute_mismatches += 1
                    print(f"FEAS MISMATCH: {key_s} {k} U={u} == L_route={lr}")


    mono_violations = 0
    for ra, rab, rres in zip(sup_data["seed_a"], sup_data["seed_ab"], sup_data["seed_ab_reseed"]):
        ua, uab, ures = int(ra["U_sup"]), int(rab["U_sup"]), int(rres["U_sup"])
        if not (ures <= uab <= ua):
            mono_violations += 1

    assert admiss_violations == 0, f"Admissibility violations: {admiss_violations}"
    assert cert_lroute_mismatches == 0, f"Cert-L_route mismatches: {cert_lroute_mismatches}"
    assert mono_violations == 0, f"Monotonicity violations: {mono_violations}"

    lines.append("## 1. Experiment B-1: Incumbent Supplier Sensitivity (Frozen 360 Holdout Windows)")
    lines.append(f"- **Hard Soundness Sanity Gate**: `U_sup < L_route` violations = **{admiss_violations}**, `CARE cert ⇔ U_sup == L_route` mismatches = **{cert_lroute_mismatches}**, `U_reseed <= U_ab <= U_a` violations = **{mono_violations}** → **100% PASS**")
    lines.append("")
    lines.append("| Supplier | Valid /360 | Mean $U$ (valid) | Mean $U-L_{\\text{route}}$ | Root-Cert (/360) | Route-Cert (/root-unc.) | Direct Cert (/360) | Undecided | Post-Improv. Opt (/360) | Plan p50 / p95 (ms) | CARE p50 / p95 (ms) |")
    lines.append("| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |")
    for key_s, lbl in sups:
        rows = sup_data[key_s]
        valid_rows = [r for r in rows if int(r["plan_valid"]) == 1]
        n_val = len(valid_rows)
        mean_u = statistics.mean(int(r["U_sup"]) for r in valid_rows) if valid_rows else 0.0
        gaps = []
        for r in valid_rows:
            lr, _, _ = gap_map[(r["map"], int(r["seed"]), int(r["win"]))]
            if lr is not None:
                gaps.append(int(r["U_sup"]) - lr)
        mean_gap = statistics.mean(gaps) if gaps else 0.0
        root_c = sum(int(r["root_cert"]) for r in valid_rows)
        root_unc_rows = [r for r in valid_rows if int(r["root_cert"]) == 0]
        route_c = sum(1 for r in root_unc_rows if r["care_eff"] == "certified_by_route_relaxation")
        undec = sum(1 for r in root_unc_rows if r["care_eff"].startswith("undecided"))
        direct_c = root_c + route_c
        final_opt = sum(int(r["final_opt"]) for r in valid_rows)
        p_ms = [float(r["plan_return_ms"]) for r in rows]
        c_ms = [float(r["care_ms"]) for r in root_unc_rows]
        rc_pct = 100.0 * route_c / len(root_unc_rows) if root_unc_rows else 0.0
        lines.append(
            f"| {lbl} | {n_val}/360 ({100*n_val/360:.1f}%) | {mean_u:.2f} | {mean_gap:.2f} | "
            f"{root_c} ({100*root_c/360:.1f}%) | {route_c}/{len(root_unc_rows)} ({rc_pct:.1f}%) | "
            f"**{direct_c}/360 ({100*direct_c/360:.1f}%)** | {undec} | **{final_opt}/360 ({100*final_opt/360:.1f}%)** | "
            f"{p50(p_ms):.1f} / {p95(p_ms):.1f} | {p50(c_ms):.2f} / {p95(c_ms):.2f} |"
        )


    lac = sup_data["lacam_anytime"]
    lac_val = [r for r in lac if int(r["plan_valid"]) == 1]
    t_first = [float(r["plan_first_ms"]) for r in lac_val if float(r["plan_first_ms"]) >= 0]
    t_search = [float(r["plan_search_ms"]) for r in lac]
    t_ret = [float(r["plan_return_ms"]) for r in lac]
    t_v = [float(r["plan_validate_ms"]) for r in lac]
    over2 = sum(int(r["plan_over_cap"]) for r in lac)
    first_u_mean = statistics.mean(int(r["plan_first_U"]) for r in lac_val if int(r["plan_first_U"]) >= 0)
    lines.append("")
    lines.append(f"- **LaCAM* adaptation (2s anytime) timing breakdown**: valid={len(lac_val)}/360, mean first-$U$={first_u_mean:.2f} → final-$U$={statistics.mean(int(r['U_sup']) for r in lac_val):.2f}; first-plan p50/p95={p50(t_first):.1f}/{p95(t_first):.1f} ms, internal search p50/p95={p50(t_search):.1f}/{p95(t_search):.1f} ms, total return p50/p95={p50(t_ret):.1f}/{p95(t_ret):.1f} ms, validator p50/p95={p50(t_v):.2f}/{p95(t_v):.2f} ms, >2s returns={over2}/360.")


    drows = list(csv.DictReader(open(REV / "phase2_dist_results.csv")))
    assert len(drows) == 240
    lines.append("")
    lines.append("## 2. Experiment B-2: Paired Target-Distribution Sensitivity (Clustered vs. Uniform, Seeds 50000–50009)")
    lines.append("*(4 maps × 10 seeds × 3 rolling snapshots = 120 windows per distribution; paired cohorts share identical start configurations `POS`.)*")
    lines.append("")
    lines.append("| Distribution | Scope | Windows | Mean $U$ | Root-Cert (/N) | Route-Cert (/root-unc.) | Direct Cert (/N) | Undecided | Post-Improv. Opt (/N) | CARE p50 / p95 (ms) |")
    lines.append("| :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |")
    for dist in ("clustered", "uniform"):
        for scope in ("ALL", "warehouse", "room", "random", "den520d"):
            sub = [r for r in drows if r["dist"] == dist and (scope == "ALL" or r["map"] == scope)]
            n = len(sub)
            mu = statistics.mean(int(r["U"]) for r in sub)
            rc = sum(int(r["root_cert"]) for r in sub)
            runc = [r for r in sub if int(r["root_cert"]) == 0]
            rt = sum(1 for r in runc if r["care_eff"] == "certified_by_route_relaxation")
            und = sum(1 for r in runc if r["care_eff"].startswith("undecided"))
            dc = rc + rt
            fo = sum(int(r["final_opt"]) for r in sub)
            cms = [float(r["care_ms"]) for r in runc]
            rt_pct = 100.0 * rt / len(runc) if runc else 0.0
            b = "**" if scope == "ALL" else ""
            lines.append(
                f"| {b}{dist}{b} | {b}{scope}{b} | {n} | {mu:.2f} | {rc} ({100*rc/n:.1f}%) | "
                f"{rt}/{len(runc)} ({rt_pct:.1f}%) | {b}{dc}/{n} ({100*dc/n:.1f}%){b} | {und} | "
                f"{b}{fo}/{n} ({100*fo/n:.1f}%){b} | {p50(cms):.2f} / {p95(cms):.2f} |"
            )


    grows = list(csv.DictReader(open(REV / "phase2_gate_reseed.csv")))
    lines.append("")
    lines.append("## 3. Experiment B-3(a): Paired Stopping Gate — Blind Reseed vs. CARE-Gated Reseed (337 root-uncertified, 3 AB/BA trials)")
    lines.append("")
    lines.append("| Budget Mode | Arm | Total Time (med of 3 trials, s) | Time Saved | Downstream Calls | Proven-Opt (/337) | Mean Final $U$ | Improved Windows | Overruns |")
    lines.append("| :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |")
    for mode in ("matched_downstream", "matched_total"):
        tots = {}
        for arm in ("blind", "care_gated"):
            trial_stats = []
            for tr in (0, 1, 2):
                sub = [r for r in grows if r["mode"] == mode and r["arm"] == arm and int(r["trial"]) == tr]
                assert len(sub) == 337
                tot_s = sum(float(r["total_ms"]) for r in sub) / 1000.0
                calls = sum(int(r["downstream_called"]) for r in sub)
                popt = sum(int(r["proven_opt"]) for r in sub)
                mfu = statistics.mean(int(r["final_U"]) for r in sub)
                imp = sum(int(r["improved"]) for r in sub)
                ovr = sum(int(r["overrun"]) for r in sub)
                trial_stats.append((tot_s, calls, popt, mfu, imp, ovr))
            med_tot = p50([x[0] for x in trial_stats])
            tots[arm] = med_tot
            med_calls = int(round(p50([x[1] for x in trial_stats])))
            med_popt = int(round(p50([x[2] for x in trial_stats])))
            med_mfu = p50([x[3] for x in trial_stats])
            med_imp = int(round(p50([x[4] for x in trial_stats])))
            med_ovr = int(round(p50([x[5] for x in trial_stats])))
            saved = "--" if arm == "blind" else f"**-{tots['blind'] - med_tot:.2f} s ({100*(tots['blind']-med_tot)/tots['blind']:.1f}%)**"
            lines.append(
                f"| {mode} | {arm} | {med_tot:.2f} s | {saved} | {med_calls}/337 | "
                f"{med_popt}/337 ({100*med_popt/337:.1f}%) | {med_mfu:.3f} | {med_imp} | {med_ovr} |"
            )


    sub_b = {(r["map"], r["seed"], r["win"]): int(r["final_U"]) for r in grows if r["mode"] == "matched_total" and r["arm"] == "blind" and int(r["trial"]) == 0}
    sub_g = {(r["map"], r["seed"], r["win"]): int(r["final_U"]) for r in grows if r["mode"] == "matched_total" and r["arm"] == "care_gated" and int(r["trial"]) == 0}
    worse_g = sum(1 for k in sub_b if sub_g[k] > sub_b[k])
    better_g = sum(1 for k in sub_b if sub_g[k] < sub_b[k])
    lines.append(f"- **Honest overhead disclosure (`matched_total`, trial 0)**: windows where CARE time deduction led to strictly worse final $U$ than blind reseed = **{worse_g}/337** (strictly better = {better_g}/337).")


    lrows = list(csv.DictReader(open(REV / "phase2_gate_lacam.csv")))
    lines.append("")
    lines.append("## 4. Experiment B-3(b): Paired Stopping Gate — Blind vs. CARE-Gated Warm-Seeded Anytime LaCAM* (2 s, 337 root-uncertified, AB/BA)")
    lines.append("")
    lines.append("| Arm | Total Wall-Clock (s) | Net Time Saved | LaCAM* Calls | Proven-Opt (/337) | Opt Source (CARE / LaCAM*) | Mean Final $U$ | Improved Windows | Overruns (>2s) |")
    lines.append("| :--- | ---: | ---: | ---: | ---: | :--- | ---: | ---: | ---: |")
    ltots = {}
    for arm in ("blind", "care_gated"):
        sub = [r for r in lrows if r["arm"] == arm]
        assert len(sub) == 337
        tot_s = sum(float(r["total_ms"]) for r in sub) / 1000.0
        ltots[arm] = tot_s
        calls = sum(int(r["downstream_called"]) for r in sub)
        popt = sum(int(r["proven_opt"]) for r in sub)
        c_src = Counter(r["opt_source"] for r in sub)
        mfu = statistics.mean(int(r["final_U"]) for r in sub)
        imp = sum(int(r["improved"]) for r in sub)
        ovr = sum(int(r["overrun"]) for r in sub)
        saved = "--" if arm == "blind" else f"**-{ltots['blind'] - tot_s:.1f} s ({100*(ltots['blind']-tot_s)/ltots['blind']:.1f}%)**"
        lines.append(
            f"| {arm} | {tot_s:.1f} s | {saved} | {calls}/337 | "
            f"**{popt}/337 ({100*popt/337:.1f}%)** | {c_src['care']} / {c_src['lacam_exhaust']} | "
            f"{mfu:.3f} | {imp} | {ovr} |"
        )

    lb = {(r["map"], r["seed"], r["win"]): int(r["final_U"]) for r in lrows if r["arm"] == "blind"}
    lg = {(r["map"], r["seed"], r["win"]): int(r["final_U"]) for r in lrows if r["arm"] == "care_gated"}
    l_worse = sum(1 for k in lb if lg[k] > lb[k])
    l_better = sum(1 for k in lb if lg[k] < lb[k])
    lines.append(f"- **Quality parity (`blind` vs `care_gated` 2s LaCAM*)**: gated worse={l_worse}/337, gated better={l_better}/337, tie={337-l_worse-l_better}/337.")

    OUT_MD.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(OUT_MD.read_text(encoding="utf-8"))


if __name__ == "__main__":
    main()
