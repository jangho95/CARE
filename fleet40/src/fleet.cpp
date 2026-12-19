#define main phase4_cli_not_used
#include "src/coverage_lacam2_phase4.cpp"
#undef main
#include <iomanip>
#include <stdexcept>
namespace fleet {
using Point = std::chrono::steady_clock::time_point;
Point now() { return std::chrono::steady_clock::now(); }
double ms(Point p) {
  return std::chrono::duration<double, std::milli>(now() - p).count();
}
void ensure(bool b, const char *e) {
  if (!b)
    throw std::runtime_error(e);
}
int run(int argc, char **argv) {
  ensure(argc == 5 && sched_getcpu() == 0, "arguments or pinning");
  const bool smoke = std::string(argv[1]) == "test";
  ensure(smoke || std::string(argv[1]) == "run", "mode");
  std::ifstream in(argv[2]);
  std::string tok, map, fp;
  int n, w, seed, u, l;
  in >> tok >> map >> n >> w >> seed >> u >> l >> fp;
  ensure(in && tok == "WIN" && (smoke || (n == 500 && w == 500)), "instance");
  int mi = 0;
  while (mi < 4 && HOLDOUT_MAPS[mi].key != map)
    ++mi;
  ensure(mi < 4, "map");
  vector<std::pair<int, int>> s(n), t(w);
  in >> tok;
  ensure(tok == "POS", "POS");
  for (auto &q : s)
    in >> q.first >> q.second;
  in >> tok;
  ensure(tok == "TGT", "TGT");
  for (auto &q : t)
    in >> q.first >> q.second;
  ensure(in.good() && !(in >> tok), "input length");
  Graph g(HOLDOUT_MAPS[mi].path);
  ensure(!g.V.empty(), "map missing: launch from repository root");
  auto starts = make_config(&g, s), targets = make_config(&g, t);
  PilotInstance pi;
  pi.starts = starts;
  pi.targets = targets;
  ensure(pg_fingerprint(pi) == fp, "signature");
  int limit = 20 * (int)pg_largest_component(&g).size();
  uint64_t master = pg_key(0x40D0072026ULL, 'A', mi, 0), b = n * 1000 + w;
  auto key = [&](char tag, uint64_t v) {
    return (int)(pg_key(master, tag, v, b) & 0x7fffffff);
  };
  auto t0 = now();
  CovLaCAM base(&g, starts, targets, "coverage", key('C', seed), true);
  base.use_pibt = true;
  base.heuristic = "max_amst";
  auto p = base.greedy_route_seed_w(limit);
  CovLaCAM alt(&g, starts, targets, "coverage", key('T', seed), true);
  alt.use_pibt = true;
  alt.heuristic = "max_amst";
  auto q = alt.searched_route_seed_w(limit, 8);
  auto &best = (p.first < 0 || (q.first >= 0 && q.first < p.first)) ? q : p;
  CovLaCAM v(&g, starts, targets, "coverage", key('V', seed), true, &base.D);
  v.use_pibt = true;
  ensure(best.first == u && v.validate_plan_w(u, best.second), "baseline plan");
  double base_ms = ms(t0);
  auto st = v.cover_w(starts);
  ensure(l == std::max({v.h_bottleneck_w(starts, st), v.h_pack_w(st),
                        v.h_amst_w(starts, st)}),
         "bound");
  vector<vector<int>> dst(n, vector<int>(w)), dtt(w, vector<int>(w));
  for (int i = 0; i < n; i++)
    for (int j = 0; j < w; j++)
      dst[i][j] = v.D[j][starts[i]->id];
  for (int i = 0; i < w; i++)
    for (int j = 0; j < w; j++)
      dtt[i][j] = v.D[j][targets[i]->id];
  std::cout << std::setprecision(15);
  std::cout << "BASE " << map << " " << seed << " " << fp << " " << u << " "
            << l << " " << base_ms << std::endl;
  std::ofstream paths(argv[3]);
  paths.exceptions(std::ios::failbit | std::ios::badbit);
  auto save = [&](int i, int length, const vector<Config> &plans) {
    paths << i << " " << length << "\n";
    for (int h = 0; h <= length; ++h) {
      for (auto x : plans.at(h))
        paths << x->index << " ";
      paths << "\n";
    }
    paths.flush();
  };
  save(-1, u, best.second);
  auto check_route = [&](int checkpoint, int cur, int attempts, double ready,
                         double spent, int cap) {
    ensure(sched_getcpu() == 0, "CPU migration");
    std::string raw = "root";
    double dur = 0;
    int k = 0;
    long nodes = 0;
    if (cur > l) {
      auto begin = now();
      auto j = route_judge_g(n, w, dst, dtt, cur - 1, 10000, 5000000, cap);
      if (j.outcome == "relaxation_feasible")
        ensure(verify_route_witness_g(j, n, w, cur - 1, dst, dtt), "witness");
      dur = ms(begin);
      raw = j.outcome;
      k = j.max_k;
      nodes = j.master_nodes;
    }
    std::cout << "ROW " << checkpoint << " " << cur << " " << attempts << " "
              << ready << " " << spent << " " << cap << " " << raw << " "
              << (dur > cap ? "undecided_timeout_postcheck" : raw) << " " << dur
              << " " << k << " " << nodes << " " << sched_getcpu() << std::endl;
  };


  vector<int> caps =
      smoke ? vector<int>{25, 60, 120} : vector<int>{10000, 30000, 60000};
  struct Accepted {
    double end;
    int value;
  };
  vector<Accepted> completed;
  int incumbent = u;
  auto start = now();
  for (int i = 0; ms(start) < caps.back(); i++) {
    auto sid = key('X', (uint64_t)seed * 100ULL + i);
    auto before = ms(start);
    if (before >= caps.back())
      break;
    CovLaCAM r(&g, starts, targets, "coverage", sid, true, &base.D);
    r.use_pibt = true;
    r.heuristic = "max_amst";
    auto cand = r.searched_route_seed_w(limit, 8);
    auto made = ms(start);
    bool better = cand.first >= 0 && cand.first < incumbent;
    if (better)
      ensure(cand.first >= l && v.validate_plan_w(cand.first, cand.second),
             "new plan");
    auto finished = ms(start);
    if (better && finished <= caps.back()) {
      incumbent = cand.first;
      save(i, incumbent, cand.second);
    }
    completed.push_back({finished, incumbent});
    std::cout << "TRY " << i << " " << sid << " " << before << " " << made
              << " " << finished << " " << cand.first << " " << better << " "
              << incumbent << std::endl;
  }
  double total = ms(start);
  for (int cp : caps) {
    int value = u, count = 0;
    double ready = 0;
    for (auto a : completed)
      if (a.end <= cp) {
        count++;
        if (a.value < value) {
          ready = a.end;
          value = a.value;
        }
      }
    check_route(cp, value, count, ready, total, 1000);
  }
  if (std::string(argv[4]) == "long")
    check_route(0, u, 0, 0, 0, 30000);
  return 0;
}
}
int main(int argc, char **argv) {
  try {
    return fleet::run(argc, argv);
  } catch (const std::exception &e) {
    std::cerr << e.what() << std::endl;
    return 1;
  }
}
