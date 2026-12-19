import collections, time, subprocess, json, os
from ortools.constraint_solver import pywrapcp, routing_enums_pb2
from common import A, MAPS, check, validate, indices, write


def distances(starts, targets, adj):
    matrix = [[0] * (len(targets) + 1 + len(starts)) for _ in range(len(starts) + len(targets) + 1)]
    for j, target in enumerate(targets):
        q = collections.deque([target])
        dd = {target: 0}
        while q:
            a = q.popleft()
            for b in adj[a]:
                if b not in dd:
                    dd[b] = dd[a] + 1
                    q.append(b)
        for i, s in enumerate(starts + targets):
            matrix[i][j + len(starts)] = dd[s]
    return matrix


def plan(starts, targets, matrix):
    n = len(starts)
    sink = n + len(targets)
    manager = pywrapcp.RoutingIndexManager(sink + 1, n, list(range(n)), [sink] * n)
    r = pywrapcp.RoutingModel(manager)

    def dist(i, j):
        return matrix[manager.IndexToNode(i)][manager.IndexToNode(j)]

    cb = r.RegisterTransitCallback(dist)
    r.SetArcCostEvaluatorOfAllVehicles(cb)
    r.AddDimension(cb, 0, 1000000, True, "distance")
    r.GetDimensionOrDie("distance").SetGlobalSpanCostCoefficient(30000001)
    pars = pywrapcp.DefaultRoutingSearchParameters()
    pars.first_solution_strategy = routing_enums_pb2.FirstSolutionStrategy.PARALLEL_CHEAPEST_INSERTION
    pars.local_search_metaheuristic = routing_enums_pb2.LocalSearchMetaheuristic.GUIDED_LOCAL_SEARCH
    pars.time_limit.FromMilliseconds(750)
    pars.sat_parameters.num_workers = 1
    sol = r.SolveWithParameters(pars)
    if not sol:
        return None
    routes = []
    for i in range(n):
        a = r.Start(i)
        path = []
        while not r.IsEnd(a):
            a = sol.Value(r.NextVar(a))
            if not r.IsEnd(a):
                path.append(targets[manager.IndexToNode(a) - n])
        routes.append(path)
    check(sorted(sum(routes, [])) == sorted(targets), "target coverage")
    return routes


def trial(f, artefact):
    check(os.sched_getaffinity(0) == {0}, "pilot CPU")
    h, s, t, adj = indices(f)
    n = len(s)
    m = h[1]
    tick = time.monotonic
    a = tick()

    def elapsed():
        return (tick() - a) * 1000

    log = dict(header=h, stages=[], path=[s])
    out = dict(
        name=f.stem,
        fp=h[8],
        baseline_U=int(h[6]),
        L=int(h[7]),
        U="",
        valid=0,
        stages=0,
        prep_ms=0,
        routing_ms=0,
        return_ms=0,
        overrun=0,
        cpu=0,
    )

    def finish(status):
        out.update(status=status, return_ms=round(elapsed(), 5))
        out["overrun"] = int(out["return_ms"] > 5000)
        write(artefact, json.dumps(log, separators=(",", ":")))
        return out

    mat = distances(s, t, adj)
    out["prep_ms"] = elapsed()
    routes = plan(s, t, mat)
    out["routing_ms"] = elapsed() - out["prep_ms"]
    if routes is None:
        return finish("routing_failed")
    log["routes"] = routes
    todo = set(t) - set(s)
    cur = s
    for j in range(len(t)):
        if not todo:
            break
        if elapsed() >= 5000:
            return finish("supplier_timeout")
        goals = [next((x for x in path if x in todo), None) for path in routes]
        occupied = {v for v in goals if v is not None}
        for i, u in enumerate(cur):
            if goals[i] is None and u not in occupied:
                goals[i] = u
                occupied.add(u)
        leftovers = iter(sorted(set(cur) - occupied))
        goals = [next(leftovers) if v is None else v for v in goals]
        check(len(set(goals)) == n, "goals")
        cap = max(1, min(300, int(5000 - elapsed())))
        seed = int(h[8][:8], 16) ^ j
        cmd = [str(A / "bin/lacam_stage"), str(MAPS[m]), str(cap), str(seed)]
        inp = " ".join(map(str, [n] + cur + goals)) + "\n"
        out["stages"] += 1
        log["stages"].append(dict(goals=goals, ms=cap, seed=seed))
        try:
            ret = subprocess.run(cmd, input=inp, text=True, capture_output=True, timeout=2.0)
        except subprocess.TimeoutExpired:
            return finish("stage_timeout")
        if ret.returncode:
            log["exit"] = [ret.returncode, ret.stderr[-500:]]
            return finish("lacam_error")
        lines = ret.stdout.strip().splitlines()
        check(
            lines and lines[0].split()[0] == "PATH" and len(lines) == int(lines[0].split()[1]) + 1,
            "bridge protocol",
            lines[:2],
        )
        if len(lines) == 1:
            return finish("stage_no_plan")
        stage = [list(map(int, l.split())) for l in lines[1:]]
        if stage[0] != cur or stage[-1] != goals:
            return finish("invalid_segment")
        earlier = len(todo)
        for row in stage[1:]:
            log["path"].append(row)
            todo.difference_update(row)
            if len(todo) < earlier:
                break
        cur = log["path"][-1]
    if todo:
        return finish("uncovered")
    try:
        u = validate(log["path"], s, t, adj)
    except (RuntimeError, ValueError):
        return finish("invalid_plan")
    check(u == len(log["path"]) - 1 and u >= out["L"], "pilot bound")
    out.update(U=u, valid=1)
    return finish("valid")
