#!/usr/bin/env python3


import csv
import hashlib
import math
import os
import subprocess
from collections import Counter, deque


ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
MANIFEST = os.path.join(ROOT, "results/holdout/holdout_manifest.txt")
PRIMARY = os.path.join(ROOT, "results/holdout/holdout_raw_primary.csv")
CONFIRM = os.path.join(ROOT, "results/analysis/holdout_deadline_confirmation.csv")
OUT = os.path.join(ROOT, "reproduced/holdout_incumbent_gap.csv")
REPORT = os.path.join(ROOT, "reproduced/holdout_incumbent_gap_report.md")
LOCK = os.path.join(ROOT, "SHA256SUMS")
CONFIRM_SHA = "8fd4e949b75dd9dedd47c93ca4c0944149c242f65a79d9494b3296ba3d22efbc"
MAPS = {
    "warehouse": "data/movingai-mapf/warehouse-10-20-10-2-1/warehouse-10-20-10-2-1.map",
    "room": "data/movingai-mapf/room-64-64-8/room-64-64-8.map",
    "random": "data/movingai-mapf/random-64-64-20/random-64-64-20.map",
    "den520d": "data/movingai-mapf/den520d/den520d.map",
}


def sha(path):
    digest = hashlib.sha256()
    with open(path, "rb") as stream:
        for chunk in iter(lambda: stream.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def check_inputs():
    locked = {}
    with open(LOCK) as stream:
        for line in stream:
            digest, path = line.strip().split(None, 1)
            locked[path] = digest
    for rel in ("results/holdout/holdout_manifest.txt",
                "results/holdout/holdout_raw_primary.csv"):
        if sha(os.path.join(ROOT, rel)) != locked.get(rel):
            raise SystemExit(f"ABORT: locked input mismatch: {rel}")
    if sha(CONFIRM) != CONFIRM_SHA:
        raise SystemExit("ABORT: fixed-deadline confirmation mismatch")


def load_map(path):
    lines = open(path).read().splitlines()
    height = int(lines[1].split()[1])
    width = int(lines[2].split()[1])
    grid = lines[4:4 + height]
    if len(grid) != height or any(len(row) != width for row in grid):
        raise SystemExit(f"ABORT: malformed map {path}")
    return grid


def bfs(grid, source):
    height, width = len(grid), len(grid[0])
    distance = [[-1] * width for _ in range(height)]
    sy, sx = source
    distance[sy][sx] = 0
    queue = deque([source])
    while queue:
        y, x = queue.popleft()
        for ny, nx in ((y - 1, x), (y + 1, x), (y, x - 1), (y, x + 1)):
            if (0 <= ny < height and 0 <= nx < width
                    and grid[ny][nx] not in "@T"
                    and distance[ny][nx] < 0):
                distance[ny][nx] = distance[y][x] + 1
                queue.append((ny, nx))
    return distance


def parse_manifest():
    lines = open(MANIFEST).read().splitlines()
    parsed = {}
    index = 0
    while index < len(lines):
        if not lines[index].startswith("WIN "):
            index += 1
            continue
        head = lines[index].split()
        map_name, seed, win = head[1], int(head[2]), int(head[3])
        width = int(head[5])
        pos = list(map(int, lines[index + 1].split()[1:]))
        tgt = list(map(int, lines[index + 2].split()[1:]))
        starts = [(pos[k], pos[k + 1]) for k in range(0, len(pos), 2)]
        targets = [(tgt[k], tgt[k + 1]) for k in range(0, len(tgt), 2)]
        if len(starts) != 30 or len(targets) != width:
            raise SystemExit("ABORT: manifest coordinate count")
        parsed[(map_name, str(seed), str(win))] = (starts, targets)
        index += 3
    if len(parsed) != 360:
        raise SystemExit(f"ABORT: expected 360 manifest windows, got {len(parsed)}")
    return parsed


def matrices(map_name, starts, targets, cache):
    grid = cache.setdefault(map_name, load_map(os.path.join(ROOT, MAPS[map_name])))
    fields = [bfs(grid, target) for target in targets]
    dst = [[fields[t][start[0]][start[1]] for t in range(len(targets))]
           for start in starts]
    dtt = [[fields[u][targets[v][0]][targets[v][1]]
            for v in range(len(targets))] for u in range(len(targets))]
    if any(value < 0 for row in dst + dtt for value in row):
        raise SystemExit("ABORT: disconnected distance")
    return dst, dtt


def judge(name, dst, dtt, threshold):
    matrix_path = os.path.join(ROOT, "reproduced/.holdout_gap_matrix.txt")
    raw_path = os.path.join(ROOT, "reproduced/.holdout_gap_judge.csv")
    with open(matrix_path + ".tmp", "w") as stream:
        stream.write("ROUTE_MATRIX_V1 1\n")
        values = [str(value) for row in dst for value in row]
        values += [str(value) for row in dtt for value in row]
        stream.write(f"{name} {len(dst)} {len(dtt)} {threshold} "
                     + " ".join(values) + "\n")
    os.replace(matrix_path + ".tmp", matrix_path)
    subprocess.run([os.path.join(ROOT, "bin/coverage_lacam2"),
                    "route_matrix_batch", matrix_path, raw_path, "30000"],
                   cwd=ROOT, check=True, stdout=subprocess.DEVNULL)
    rows = list(csv.DictReader(open(raw_path)))
    if len(rows) != 1 or rows[0]["name"] != name:
        raise SystemExit("ABORT: malformed route-matrix result")
    os.remove(matrix_path)
    os.remove(raw_path)
    return rows[0]


def main():
    check_inputs()
    os.makedirs(os.path.dirname(OUT),exist_ok=True)
    manifest = parse_manifest()
    primary = list(csv.DictReader(open(PRIMARY)))
    confirm = list(csv.DictReader(open(CONFIRM)))
    if len(primary) != 360 or len(confirm) != 360:
        raise SystemExit("ABORT: incomplete holdout input")
    by_key = {(row["map"], row["seed"], row["win"]): row for row in confirm}
    if len(by_key) != 360:
        raise SystemExit("ABORT: duplicate confirmation keys")

    out = []
    map_cache = {}
    searched = 0
    for old in primary:
        key = (old["map"], old["seed"], old["win"])
        row = by_key.get(key)
        if row is None or old["U"] != row["U"] or old["L"] != row["L"]:
            raise SystemExit(f"ABORT: old/new mismatch at {key}")
        incumbent = int(row["U"])
        root = int(row["L"])
        direct = row["judge_outcome"] in ("root", "certified_by_route_relaxation")
        exact = None
        source = ""
        lower = root
        upper = incumbent
        reason = ""
        if row["judge_outcome"] == "root":
            exact, source = incumbent, "root_equality"
        elif row["judge_outcome"] == "certified_by_route_relaxation":
            exact, source = incumbent, "initial_route_certificate"
        elif row["loop_terminal"] == "optimal":
            exact, source = int(row["loop_finalU"]), "terminal_route_certificate"
        else:
            searched += 1
            starts, targets = manifest[key]
            dst, dtt = matrices(row["map"], starts, targets, map_cache)
            if row["judge_outcome"] == "relaxation_feasible":
                upper = incumbent - 1
            tested = {}
            while lower < upper:
                threshold = (lower + upper) // 2
                result = judge(f"w{searched}_t{threshold}", dst, dtt, threshold)
                tested[threshold] = result["outcome"]
                if result["outcome"] == "certified_by_route_relaxation":
                    lower = threshold + 1
                elif result["outcome"] == "relaxation_feasible":
                    upper = threshold
                else:
                    reason = result["outcome"]
                    break
            if not reason:
                candidate = lower
                for threshold, wanted in ((candidate - 1, "certified_by_route_relaxation"),
                                          (candidate, "relaxation_feasible")):
                    if threshold < 0:
                        continue
                    if threshold not in tested:
                        tested[threshold] = judge(
                            f"w{searched}_b{threshold}", dst, dtt, threshold)["outcome"]
                    if tested[threshold] != wanted:
                        reason = tested[threshold]
                        break
                if not reason:
                    exact, source = candidate, "searched_exact"

        out.append({
            "map": row["map"], "seed": row["seed"], "win": row["win"],
            "U": incumbent, "L_root": root,
            "L_route": exact if exact is not None else "NA",
            "route_lo": exact if exact is not None else lower,
            "route_hi": exact if exact is not None else upper,
            "delta": incumbent - exact if exact is not None else "NA",
            "direct": int(direct), "loop_terminal": row["loop_terminal"],
            "source": source if exact is not None else "interval",
            "undecided_reason": reason,
        })

    exact_rows = [row for row in out if row["L_route"] != "NA"]
    unresolved = [row for row in out if row["source"] in ("searched_exact", "interval")]
    deltas = Counter(int(row["delta"]) for row in exact_rows)
    delta_direct = Counter()
    for row in exact_rows:
        delta_direct[int(row["delta"])] += int(row["direct"])
    false_direct = [row for row in exact_rows
                    if row["direct"] and int(row["delta"]) != 0]
    if false_direct:
        raise SystemExit("ABORT: direct certificate with nonzero exact gap")

    tmp = OUT + ".tmp"
    with open(tmp, "w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(out[0]))
        writer.writeheader()
        writer.writerows(out)
    os.replace(tmp, OUT)

    lines = [
        "# Holdout incumbent-gap completion",
        "",
        "Post-hoc derived analysis; the primary holdout outcomes are unchanged.",
        "",
        f"Exact L_route obtained: {len(exact_rows)}/360.",
        f"Previously unresolved windows searched: {len(unresolved)}.",
        f"Remaining interval-censored windows: {len(out)-len(exact_rows)}.",
        "",
        "| Delta = U-L_route | windows | initially direct-certified | rate |",
        "|---:|---:|---:|---:|",
    ]
    for delta in sorted(deltas):
        count = deltas[delta]
        direct_count = delta_direct[delta]
        lines.append(f"| {delta} | {count} | {direct_count} | "
                     f"{100*direct_count/count:.1f}% |")
    lines += ["", "## Completion of the 17 formerly unresolved windows", "",
              "| map/seed/window | exact or interval | reason |",
              "|---|---:|---|"]
    for row in unresolved:
        value = (str(row["L_route"]) if row["L_route"] != "NA"
                 else f"[{row['route_lo']},{row['route_hi']}]")
        lines.append(f"| {row['map']}/{row['seed']}/{row['win']} | "
                     f"{value} | {row['source'] if row['source'] != 'interval' else row['undecided_reason']} |")
    lines.append("")
    temporary = REPORT + ".tmp"
    with open(temporary, "w") as stream:
        stream.write("\n".join(lines))
    os.replace(temporary, REPORT)
    print(f"holdout incumbent gap: exact {len(exact_rows)}/360; "
          f"interval {len(out)-len(exact_rows)}")


if __name__ == "__main__":
    main()
