#!/usr/bin/env python3


import csv
import os
from collections import deque


ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(ROOT, "results/analysis/collision_gap_star.csv")
REPORT = os.path.join(ROOT, "results/analysis/collision_gap_star_report.md")
TEX = os.path.join(ROOT, "TIST/paper/generated/tab_collision_gap_star.tex")
MAC = os.path.join(ROOT, "TIST/paper/generated/collision_gap_star.tex")


def graph(instance_size):

    count = 2 * instance_size + 1
    neighbors = [[v] for v in range(count)]
    for leaf in range(1, count):
        neighbors[0].append(leaf)
        neighbors[leaf].append(0)
    starts = list(range(1, instance_size + 1))
    targets = list(range(instance_size + 1, 2 * instance_size + 1))
    return neighbors, starts, targets


def distances(neighbors, source):
    distance = [-1] * len(neighbors)
    distance[source] = 0
    queue = deque([source])
    while queue:
        vertex = queue.popleft()
        for nxt in neighbors[vertex]:
            if distance[nxt] < 0:
                distance[nxt] = distance[vertex] + 1
                queue.append(nxt)
    return distance


def route_optimum(neighbors, starts, targets):
    n, m = len(starts), len(targets)
    from_start = [distances(neighbors, start) for start in starts]
    from_target = [distances(neighbors, target) for target in targets]
    full = 1 << m
    class_costs = []
    for agent in range(n):
        dp = [[10**9] * m for _ in range(full)]
        for target in range(m):
            dp[1 << target][target] = from_start[agent][targets[target]]
        for mask in range(full):
            for last in range(m):
                current = dp[mask][last]
                if current >= 10**9:
                    continue
                for nxt in range(m):
                    if mask & (1 << nxt):
                        continue
                    next_mask = mask | (1 << nxt)
                    value = current + from_target[last][targets[nxt]]
                    dp[next_mask][nxt] = min(dp[next_mask][nxt], value)
        class_costs.append([0] + [min(dp[mask]) for mask in range(1, full)])

    best = [10**9] * full
    best[0] = 0
    for agent in range(n):
        next_best = [10**9] * full
        for assigned in range(full):
            if best[assigned] >= 10**9:
                continue
            remaining = (full - 1) ^ assigned
            subset = remaining
            while True:
                joined = assigned | subset
                next_best[joined] = min(
                    next_best[joined], max(best[assigned], class_costs[agent][subset])
                )
                if subset == 0:
                    break
                subset = (subset - 1) & remaining
        best = next_best
    return best[-1]


def collision_optimum(neighbors, starts, targets):
    n = len(starts)
    target_bit = {vertex: bit for bit, vertex in enumerate(targets)}
    full = (1 << len(targets)) - 1

    def cover(configuration):
        mask = 0
        for vertex in configuration:
            if vertex in target_bit:
                mask |= 1 << target_bit[vertex]
        return mask

    initial = tuple(starts)
    initial_state = (initial, cover(initial))
    queue = deque([(initial, initial_state[1], 0)])
    seen = {initial_state}
    candidate = [0] * n
    while queue:
        configuration, covered, depth = queue.popleft()

        def expand(agent):
            if agent == n:
                if len(set(candidate)) != n:
                    return None
                for left in range(n):
                    for right in range(left + 1, n):
                        if (candidate[left] == configuration[right]
                                and candidate[right] == configuration[left]):
                            return None
                next_configuration = tuple(candidate)
                next_covered = covered | cover(next_configuration)
                if next_covered == full:
                    return depth + 1
                state = (next_configuration, next_covered)
                if state not in seen:
                    seen.add(state)
                    queue.append((next_configuration, next_covered, depth + 1))
                return None
            for vertex in neighbors[configuration[agent]]:
                candidate[agent] = vertex
                answer = expand(agent + 1)
                if answer is not None:
                    return answer
            return None

        answer = expand(0)
        if answer is not None:
            return answer, len(seen)
    raise RuntimeError("unreachable star instance")


rows = []
for m in (2, 3, 4, 5):
    neighbors, starts, targets = graph(m)
    relaxed = route_optimum(neighbors, starts, targets)
    optimum, states = collision_optimum(neighbors, starts, targets)
    if relaxed > optimum:
        raise SystemExit(f"ABORT: inadmissible result at m={m}")
    rows.append({"m": m, "N": m, "W": m, "vertices": 2 * m + 1,
                 "L_route": relaxed, "OPT": optimum,
                 "gap": optimum - relaxed, "bfs_states": states})

os.makedirs(os.path.dirname(OUT), exist_ok=True)
tmp = OUT + ".tmp"
with open(tmp, "w", newline="") as stream:
    writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
    writer.writeheader()
    writer.writerows(rows)
os.replace(tmp, OUT)

md = ["# Increasing single-hub collision-gap diagnostic", "",
      "Post-hoc exact construction; not part of prospective performance denominators.", "",
      "| m=N=W | vertices | L_route | OPT | gap | BFS states |",
      "|---:|---:|---:|---:|---:|---:|"]
tex = ["% AUTO-GENERATED by scripts/collision_gap_star.py. Do not edit.",
       "\\begingroup\\small\\setlength{\\tabcolsep}{4pt}",
       "\\begin{tabular}{rrrrr}", "\\toprule",
       "$m=N=W$ & Vertices & $L_{\\mathrm{route}}$ & $\\mathrm{OPT}$ & Gap \\\\",
       "\\midrule"]
for row in rows:
    md.append(f"| {row['m']} | {row['vertices']} | {row['L_route']} | {row['OPT']} | {row['gap']} | {row['bfs_states']} |")
    tex.append(f"{row['m']} & {row['vertices']} & {row['L_route']} & {row['OPT']} & +{row['gap']} \\\\")
tex += ["\\bottomrule", "\\end{tabular}", "\\endgroup", ""]
md += ["", f"Maximum observed exact gap: {max(row['gap'] for row in rows)}.", ""]
mac = ["% AUTO-GENERATED by scripts/collision_gap_star.py. Do not edit.",
       f"\\newcommand{{\\StarGapMax}}{{{max(row['gap'] for row in rows)}}}",
       f"\\newcommand{{\\StarGapLargestM}}{{{max(row['m'] for row in rows)}}}", ""]
for path, content in ((REPORT, "\n".join(md)), (TEX, "\n".join(tex)), (MAC, "\n".join(mac))):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    temporary = path + ".tmp"
    with open(temporary, "w") as stream:
        stream.write(content)
    os.replace(temporary, path)
    print("wrote", os.path.relpath(path, ROOT))
