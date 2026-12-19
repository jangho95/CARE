#define main paper_main_unused
#include "src/coverage_lacam2_phase4.cpp"
#undef main
#include <iomanip>
#include <stdexcept>
namespace sweep {
void require(bool b) {
  if (!b)
    throw std::runtime_error("route invariant");
}
int run(int argc, char **argv) {
  require(argc == 5 && sched_getcpu() == 0);
  int lo = std::stoi(argv[2]), hi = std::stoi(argv[3]),
      cap = std::stoi(argv[4]);
  std::ifstream in(argv[1]);
  std::string tok, map, fp;
  int n, w, seed, u, l;
  in >> tok >> map >> n >> w >> seed >> u >> l >> fp;
  require(in && tok == "WIN" && lo >= l && lo <= hi && hi <= u);
  int mi = 0;
  while (mi < 4 && HOLDOUT_MAPS[mi].key != map)
    ++mi;
  require(mi < 4);
  vector<std::pair<int, int>> s(n), t(w);
  in >> tok;
  require(tok == "POS");
  for (auto &q : s)
    in >> q.first >> q.second;
  in >> tok;
  require(tok == "TGT");
  for (auto &q : t)
    in >> q.first >> q.second;
  require(in && !(in >> tok));
  Graph g(HOLDOUT_MAPS[mi].path);
  require(!g.V.empty());
  auto pos = make_config(&g, s), wt = make_config(&g, t);
  PilotInstance pi;
  pi.starts = pos;
  pi.targets = wt;
  require(pg_fingerprint(pi) == fp);
  auto start = std::chrono::steady_clock::now();
  auto ms = [&]() {
    return std::chrono::duration<double, std::milli>(
               std::chrono::steady_clock::now() - start)
        .count();
  };
  CovLaCAM P(&g, pos, wt, "coverage", 0, true);
  vector<vector<int>> dst(n, vector<int>(w)), dtt(w, vector<int>(w));
  for (int a = 0; a < n; a++)
    for (int j = 0; j < w; j++)
      dst[a][j] = P.D[j][pos[a]->id];
  for (int a = 0; a < w; a++)
    for (int j = 0; j < w; j++)
      dtt[a][j] = P.D[j][wt[a]->id];
  double prep = ms();
  std::cout << std::setprecision(15);
  std::string status = "exact";
  while (lo < hi) {
    int mid = lo + (hi - lo) / 2;
    double a = ms();
    if (cap - a <= 5) {
      status = "undecided_timeout";
      break;
    }
    RouteJudgeG r = route_judge_g(n, w, dst, dtt, mid, 10000, 5000000, cap - a);
    bool sat = r.outcome == "relaxation_feasible";
    bool cert = r.outcome == "certified_by_route_relaxation";
    if (sat)
      require(verify_route_witness_g(r, n, w, mid, dst, dtt));
    double b = ms();
    if (b > cap)
      status = "undecided_timeout_postcheck";
    else if (sat)
      hi = mid;
    else if (cert)
      lo = mid + 1;
    else
      status = r.outcome;
    std::cout << "{\"T\":" << mid << ",\"raw\":\"" << r.outcome
              << "\",\"t_ms\":" << b << ",\"query_ms\":" << b - a
              << ",\"lo\":" << lo << ",\"hi\":" << hi
              << ",\"nodes\":" << r.master_nodes << ",\"max_k\":" << r.max_k
              << ",\"hk_calls\":" << r.hk_calls << ",\"routes\":[";
    if (sat)
      for (int i = 0; i < n; i++) {
        if (i)
          std::cout << ',';
        std::cout << "[";
        bool first = true;
        for (int x : r.routes[i]) {
          if (!first)
            std::cout << ",";
          first = false;
          std::cout << x;
        }
        std::cout << "]";
      }
    std::cout << "]}" << std::endl;
    if (status != "exact")
      break;
  }
  require(lo <= hi && (lo == hi) == (status == "exact"));
  std::cout << "{\"fp\":\"" << fp << "\",\"lo\":" << lo << ",\"hi\":" << hi
            << ",\"term\":\"" << status << "\",\"prep_ms\":" << prep
            << ",\"elapsed_ms\":" << ms() << ",\"rss_mib\":" << read_vmhwm_mb()
            << "}" << std::endl;
  return 0;
}
}
int main(int argc, char **argv) { return sweep::run(argc, argv); }
