template<bool leafOnly> static RouteJudge delayed(int N, int M, const vector<vector<int>>& dst,
                              const vector<vector<int>>& dtt, int T,
                              long iter_cap = 10000, long node_cap = 5000000,
                              double deadline_ms = -1.0,
                              RouteJudgeOptions opts = RouteJudgeOptions{}) {
  RouteJudge R;
  auto jt0 = std::chrono::steady_clock::now();
  auto expired = [&]() {
    if (deadline_ms < 0) return false;
    return std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() -
                                                     jt0).count() > deadline_ms;
  };

  std::chrono::steady_clock::time_point hk_abs;
  const std::chrono::steady_clock::time_point* hk_dl = nullptr;
  if (deadline_ms >= 0) {
    hk_abs = jt0 + std::chrono::microseconds((long long)(deadline_ms * 1000.0));
    hk_dl = &hk_abs;
  }
  vector<uint64_t> allowed(M, 0);
  for (int t = 0; t < M; ++t)
    for (int i = 0; i < N; ++i)
      if (dst[i][t] >= 0 && dst[i][t] <= T) allowed[t] |= (1ULL << i);
  for (int t = 0; t < M; ++t)
    if (!allowed[t]) {
      R.outcome = "certified_by_route_relaxation";
      return R;
    }

  vector<vector<uint64_t>> pairbad(N, vector<uint64_t>(M, 0));
  if (opts.pair_pruning) {
    for (int i = 0; i < N; ++i)
      for (int u = 0; u < M; ++u) {
        if (!((allowed[u] >> i) & 1ULL)) continue;
        for (int v = u + 1; v < M; ++v) {
          if (!((allowed[v] >> i) & 1ULL)) continue;
          long a = (long)dst[i][u] + dtt[u][v], b = (long)dst[i][v] + dtt[v][u];
          if (std::min(a, b) > T) {
            pairbad[i][u] |= (1ULL << v);
            pairbad[i][v] |= (1ULL << u);
          }
        }
      }
  }


  vector<vector<uint64_t>> nogood(N);
  vector<std::map<uint64_t, int>> memo(N);
  if (R.iters < iter_cap) {
    R.iters++;

    vector<uint64_t> A(N, 0);
    vector<char> assigned(M, 0);
    long nodes = 0;
    bool capped = false, timed_out = false, hk_hit = false;
    auto exact_cost = [&](int i, uint64_t subset, vector<int>* order) -> int {
      if (opts.memoize_hk)
        return hk_exact(dst[i], dtt, subset, order, memo[i], &R.max_k, hk_dl,
                        &R.hk_cache_hits, &R.hk_cache_misses);
      std::map<uint64_t, int> scratch;
      return hk_exact(dst[i], dtt, subset, order, scratch, &R.max_k, hk_dl,
                      &R.hk_cache_hits, &R.hk_cache_misses);
    };
    auto feas_agent = [&](int t, int i, bool placement=false) -> bool {
      if (!((allowed[t] >> i) & 1ULL)) return false;
      if (A[i] & pairbad[i][t]) return false;
      if (!placement || leafOnly) return true;
      uint64_t Ai = A[i] | (1ULL << t);
      for (uint64_t ng : nogood[i])
        if ((Ai & ng) == ng) return false;
      R.hk_calls++;
      int h = exact_cost(i, Ai, nullptr);
      if (h == HK_UNKNOWN) { hk_hit = true; R.hk_unknown++; return false; }
      if (h == HK_TIMEOUT) { timed_out = true; return false; }
      return h <= T;
    };
    std::function<bool(int)> dfs = [&](int left) -> bool {
      if (capped || timed_out || hk_hit) return false;
      if (++nodes > node_cap) { capped = true; return false; }
      if ((nodes & 1023) == 0 && expired()) { timed_out = true; return false; }
      if (left == 0) {
        if constexpr (leafOnly) {
          for (int i=0; i<N; ++i) if (A[i]) {
            ++R.hk_calls;
            int cost=exact_cost(i,A[i],nullptr);
            if (cost==HK_UNKNOWN) { hk_hit=true; ++R.hk_unknown; return false; }
            if (cost==HK_TIMEOUT) { timed_out=true; return false; }
            if (cost>T) return false;
          }
        }
        return true;
      }
      int bt = -1, bcnt = N + 1;
      if (opts.fail_first) {
        for (int t = 0; t < M; ++t) {
          if (assigned[t]) continue;
          int cnt = 0;
          for (int i = 0; i < N && cnt < bcnt; ++i)
            if (feas_agent(t, i)) cnt++;
          if (cnt == 0) return false;
          if (cnt < bcnt) { bcnt = cnt; bt = t; }
        }
      } else {
        for (int t = 0; t < M; ++t)
          if (!assigned[t]) { bt = t; break; }
        int cnt = 0;
        for (int i = 0; i < N; ++i)
          if (feas_agent(bt, i)) cnt++;
        if (cnt == 0) return false;
      }
      assigned[bt] = 1;
      for (int i = 0; i < N; ++i) {
        if (!feas_agent(bt, i, true)) continue;
        if (hk_hit) return false;
        A[i] |= (1ULL << bt);
        if (dfs(left - 1)) return true;
        A[i] &= ~(1ULL << bt);
        if (capped || timed_out || hk_hit) return false;
      }
      assigned[bt] = 0;
      return false;
    };
    bool found = dfs(M);
    R.master_nodes += nodes;

    if (hk_hit) { R.outcome = "undecided_hk_limit"; return R; }
    if (timed_out || expired()) { R.outcome = "undecided_timeout"; return R; }
    if (capped) { R.outcome = "undecided_node_cap"; return R; }
    if (!found) {
      R.outcome = "certified_by_route_relaxation";
      return R;
    }
    for (int i = 0; i < N; ++i) {
      if (!A[i]) continue;
      R.hk_calls++;
      int c = exact_cost(i, A[i], nullptr);
      if (c == HK_UNKNOWN) { R.outcome = "undecided_hk_limit"; R.hk_unknown++; return R; }
      if (c == HK_TIMEOUT) { R.outcome = "undecided_timeout"; return R; }
      if (c > T) throw std::logic_error("invalid accepted leaf");
      if (expired()) { R.outcome = "undecided_timeout"; return R; }
    }
    {
      R.outcome = "relaxation_feasible";
      R.routes.assign(N, {});
      R.route_cost.assign(N, 0);
      for (int i = 0; i < N; ++i)
        if (A[i]) {
          R.hk_calls++;
          R.route_cost[i] =
              exact_cost(i, A[i], &R.routes[i]);
          if (R.route_cost[i] == HK_TIMEOUT) {
            R.routes.clear();
            R.route_cost.clear();
            R.outcome = "undecided_timeout";
            return R;
          }
        }
      return R;
    }
    if (expired()) { R.outcome = "undecided_timeout"; return R; }
  }
  R.outcome = "undecided_iteration_cap";
  return R;
}

