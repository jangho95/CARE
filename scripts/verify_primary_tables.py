#!/usr/bin/env python3


import csv
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]

def main():

    h = list(csv.DictReader(open(ROOT / "results/holdout/holdout_raw_primary.csv")))
    assert len(h) == 360
    root_c = sum(1 for r in h if r["judge_outcome"] == "root")
    runc = [r for r in h if r["judge_outcome"] != "root"]
    route_c = sum(1 for r in runc if r["judge_outcome"] == "certified_by_route_relaxation")
    opt_all = sum(1 for r in h if r["judge_outcome"] == "root" or r["loop_terminal"] == "optimal")
    print(f"Holdout 360: root={root_c}, route={route_c}/{len(runc)} ({100*route_c/len(runc):.1f}%), "
          f"direct={root_c+route_c}/360 ({100*(root_c+route_c)/360:.1f}%), "
          f"post-improv opt={opt_all}/360 ({100*opt_all/360:.1f}%)")
    assert (root_c, route_c, len(runc), opt_all) == (23, 249, 337, 343)


    sp = list(csv.DictReader(open(ROOT / "results/scaling/scaling_practical.csv")))
    assert len(sp) == 1000
    sp_runc = [r for r in sp if r["effective_outcome"] != "root"]
    sp_cert = sum(1 for r in sp_runc if r["effective_outcome"] == "certified_by_route_relaxation")
    print(f"Practical sweep 1000: route={sp_cert}/{len(sp_runc)} ({100*sp_cert/len(sp_runc):.1f}%)")
    assert (sp_cert, len(sp_runc)) == (553, 782)


    ag = list(csv.DictReader(open(ROOT / "results/extension/agent_scale_raw.csv")))
    assert len(ag) == 600
    c500 = [r for r in ag if int(r["N"]) == 500 and int(r["W"]) == 500]
    d500 = sum(1 for r in c500 if r["effective_outcome"] in ("root", "certified_by_route_relaxation"))
    print(f"Large-fleet 600: (500,500) direct={d500}/{len(c500)}")
    assert d500 == 0


    d2 = list(csv.DictReader(open(ROOT / "results/analysis/d2_route_milp_baseline.csv")))
    assert len(d2) == 96
    mism = sum(1 for r in d2 if r["cpp_outcome"] in ("certified", "feasible") and r["cpp_outcome"] != r["expected"])
    assert mism == 0
    print("D2 exact reference 96: 0 mismatches")
    print("ALL PRIMARY HEADLINE METRICS VERIFIED!")

if __name__ == "__main__":
    main()
