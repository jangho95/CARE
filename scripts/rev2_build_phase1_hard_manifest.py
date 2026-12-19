#!/usr/bin/env python3


import csv
import json
import random
import subprocess
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
REV = ROOT / "results" / "revision"
BIN = ROOT / "bin" / "coverage_lacam2_rev2"


def read_scaling_manifest_root_uncert(path):
    items = []
    with open(path) as f:
        while True:
            line = f.readline()
            if not line:
                break
            if not line.startswith("WIN "):
                continue
            parts = line.split()
            mkey, N, W, seed, U, L, fp = parts[1], int(parts[2]), int(parts[3]), int(parts[4]), int(parts[5]), int(parts[6]), parts[7]
            _pos = f.readline()
            _tgt = f.readline()
            if U > L and U > 0:
                name = f"{mkey}_N{N}_W{W}_s{seed}"
                items.append({"name": name, "map": mkey, "N": N, "W": W, "seed": seed, "U": U, "L": L, "fp": fp})
    return items


def main():
    rng = random.Random(20261210)
    REV.mkdir(parents=True, exist_ok=True)

    specs = []


    prac = read_scaling_manifest_root_uncert(ROOT / "results/scaling/scaling_manifest_practical.txt")
    by_cell = defaultdict(list)
    for it in prac:
        if it["N"] in (10, 20) and it["W"] in (50, 60):
            by_cell[(it["map"], it["N"], it["W"])].append(it)
    sel_prac = []
    for k in sorted(by_cell):
        pool = sorted(by_cell[k], key=lambda x: x["seed"])
        picks = rng.sample(pool, min(2, len(pool)))
        for p in sorted(picks, key=lambda x: x["seed"]):
            p["stratum"] = "practical_high_rho"
            sel_prac.append(p)
    specs.append(("practical_high_rho", ROOT / "results/scaling/scaling_manifest_practical.txt", sel_prac))


    kmax = read_scaling_manifest_root_uncert(ROOT / "results/scaling/scaling_manifest_kmax_long.txt")
    by_cell = defaultdict(list)
    for it in kmax:
        by_cell[(it["map"], it["N"], it["W"])].append(it)
    sel_kmax = []
    for k in sorted(by_cell):
        pool = sorted(by_cell[k], key=lambda x: x["seed"])
        picks = rng.sample(pool, min(1, len(pool)))
        for p in picks:
            p["stratum"] = "load_boundary"
            sel_kmax.append(p)
    specs.append(("load_boundary", ROOT / "results/scaling/scaling_manifest_kmax_long.txt", sel_kmax))


    ext = read_scaling_manifest_root_uncert(ROOT / "results/extension/extension_manifest.txt")
    by_cell = defaultdict(list)
    for it in ext:
        by_cell[(it["map"], it["N"], it["W"])].append(it)
    sel_ext = []
    for k in sorted(by_cell):
        pool = sorted(by_cell[k], key=lambda x: x["seed"])
        picks = rng.sample(pool, min(2, len(pool)))
        for p in sorted(picks, key=lambda x: x["seed"]):
            p["stratum"] = "extension_wide_W"
            sel_ext.append(p)
    specs.append(("extension_wide_W", ROOT / "results/extension/extension_manifest.txt", sel_ext))


    ag = read_scaling_manifest_root_uncert(ROOT / "results/extension/agent_scale_manifest.txt")
    by_cell = defaultdict(list)
    for it in ag:
        by_cell[(it["map"], it["N"], it["W"])].append(it)
    sel_ag = []
    for k in sorted(by_cell):
        pool = sorted(by_cell[k], key=lambda x: x["seed"])
        picks = rng.sample(pool, min(1, len(pool)))
        for p in picks:
            p["stratum"] = "large_fleet"
            sel_ag.append(p)
    specs.append(("large_fleet", ROOT / "results/extension/agent_scale_manifest.txt", sel_ag))

    all_selected = []
    part_rmats = []
    part_metas = []
    for sname, mpath, items in specs:
        flt = REV / f"_tmp_filter_{sname}.txt"
        rmat = REV / f"_tmp_{sname}.rmat"
        meta = REV / f"_tmp_{sname}_meta.csv"
        flt.write_text("\n".join(it["name"] for it in items) + "\n")
        subprocess.run([str(BIN), "rev2_export_matrices", "scaling", str(mpath), str(flt), str(rmat), str(meta)], check=True)
        part_rmats.append(rmat)
        part_metas.append((sname, meta))
        all_selected.extend(items)
        print(f"Stratum {sname:20s}: {len(items)} instances")


    merged_rmat = REV / "phase1_hard_subset.rmat"
    with open(merged_rmat, "w") as out_f:
        out_f.write(f"ROUTE_MATRIX_V2 {len(all_selected)}\n")
        for rmat in part_rmats:
            with open(rmat) as inf:
                hdr = inf.readline()
                out_f.write(inf.read())
            rmat.unlink()

    merged_meta = REV / "phase1_hard_subset_meta.csv"
    rows_meta = []
    for sname, meta in part_metas:
        for r in csv.DictReader(open(meta)):
            r["stratum"] = sname
            rows_meta.append(r)
        meta.unlink()
    for sname, _, _ in specs:
        (REV / f"_tmp_filter_{sname}.txt").unlink()

    with open(merged_meta, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["stratum"] + [k for k in rows_meta[0].keys() if k != "stratum"])
        w.writeheader()
        w.writerows(rows_meta)

    manifest_json = REV / "phase1_hard_subset_manifest.json"
    manifest_json.write_text(json.dumps({
        "selection_seed": 20261210,
        "total_instances": len(all_selected),
        "strata_counts": {sname: len(items) for sname, _, items in specs},
        "instances": all_selected,
    }, indent=2) + "\n")
    print(f"Merged hard subset: {len(all_selected)} instances -> {merged_rmat}")


if __name__ == "__main__":
    main()
