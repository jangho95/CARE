import csv, sys, subprocess, time, json
from contextlib import contextmanager
from common import BENCH, CARE, check, csvrows, indices, CERT


def solve(arm, cap, matrix, tmp):
    cmd = ["taskset", "-c", "0"]
    if arm == "cp":
        cmd.extend(
            [
                sys.executable,
                "-B",
                str(BENCH),
                "--single-worker-rmat",
                str(matrix),
                "--budget-ms",
                str(cap),
                "--workers",
                "1",
                "--cpus",
                "0",
            ]
        )
    else:
        out = tmp / "single.csv"
        out.unlink(missing_ok=True)
        cmd.extend([str(CARE), "rev2_route_matrix_batch", str(matrix), str(out), str(cap), "0", "1"])
    st = time.monotonic()
    res = subprocess.run(cmd, capture_output=True, text=True, timeout=120)
    wall = 1000 * (time.monotonic() - st)
    check(
        res.returncode == 0, arm, "worker failed", res.returncode, res.stderr[-800:], res.stdout[-150:]
    )
    if arm == "cp":
        r = json.loads(res.stdout)
        check(r["cpus"] == "0", "pinning")
    else:
        rr = csvrows(out)
        check(len(rr) == 1 and rr[0]["cpu"] == "0", "single case")
        r = rr[0]
    return dict(
        **{
            k: r.get(k, "")
            for k in (
                "name",
                "N",
                "M",
                "T",
                "raw_outcome",
                "effective_outcome",
                "build_ms",
                "solve_ms",
                "verify_ms",
                "total_ms",
                "rss_mb",
                "nodes",
                "max_k",
                "cpsat_status",
                "stopped_in_presolve",
                "branches",
                "num_arcs",
                "conflicts",
            )
        },
        wall_ms=round(wall, 4),
        cpu=0,
    )


def pilot_query(f, row, art, tmp):
    import pilot

    h, s, t, adj = indices(f)
    r = dict(row)
    r.update(effective="no_plan", care_ms="", direct=0)
    if r["valid"]:
        if int(r["U"]) == int(h[7]):
            r.update(effective="root", care_ms=0, direct=1)
        else:
            matrix = pilot.distances(s, t, adj)
            inp = tmp / "pilot.rmat"
            inp.write_text(
                "ROUTE_MATRIX_V2 1\n"
                + f.stem
                + " "
                + str(len(s))
                + " "
                + str(len(t))
                + " "
                + str(int(r["U"]) - 1)
                + "\n"
                + "".join(" ".join(map(str, l[len(s) : -1])) + "\n" for l in matrix[:-1])
            )
            q = solve("care", 1000, inp, tmp)
            check(q["name"] == f.stem and int(q["T"]) == r["U"] - 1, "pilot query identity")
            r.update(
                effective=q["effective_outcome"],
                care_ms=q["total_ms"],
                direct=int(q["effective_outcome"] == CERT),
            )
    return r


