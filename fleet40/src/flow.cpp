#include <algorithm>
#include <cadical.hpp>
#include <chrono>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <queue>
#include <sched.h>
#include <stdexcept>
#include <sys/resource.h>
#include <vector>
using namespace std;
using Clock = chrono::steady_clock;
using Vec = vector<int>;
using Matrix = vector<Vec>;
void need(bool ok, const char *reason) {
  if (!ok)
    throw runtime_error(reason);
}
double ms(Clock::time_point p) {
  return chrono::duration<double, milli>(Clock::now() - p).count();
}
struct StopBuild {};
struct Deadline : CaDiCaL::Terminator {
  Clock::time_point start = Clock::now();
  double cap;
  explicit Deadline(double c) : cap(c) {}
  bool terminate() override { return ms(start) >= cap; }
  void check() {
    if (terminate())
      throw StopBuild{};
  }
};
struct Instance {
  int V, N, W;
  Matrix adj, hint;
  Vec targets, starts;
  Instance(istream &f) {
    int E, len;
    f >> V >> E >> N >> W >> len;
    need(f && V > 0 && E >= 0 && N > 0 && N <= V && W >= 0 && W <= V &&
             len >= 0,
         "header");
    auto vertex = [&]() {
      int x;
      f >> x;
      need(f && x >= 0 && x < V, "index");
      return x;
    };
    adj.resize(V);
    for (int i = 0; i < V; i++)
      adj[i].push_back(i);
    for (int e = 0; e < E; e++) {
      int i = vertex(), j = vertex();
      need(i < j, "edge");
      adj[i].push_back(j);
      adj[j].push_back(i);
    }
    for (auto &a : adj) {
      sort(a.begin() + 1, a.end());
      need(adjacent_find(a.begin(), a.end()) == a.end(), "duplicate edge");
    }
    for (int i = 0; i < N; i++)
      starts.push_back(vertex());
    for (int i = 0; i < W; i++)
      targets.push_back(vertex());
    for (int j = 0; j < len; j++) {
      Vec q;
      for (int a = 0; a < N; a++)
        q.push_back(vertex());
      hint.push_back(move(q));
    }
    string extra;
    need(!(f >> extra), "trailing input");
  }
  Vec dist(const Vec &src) const {
    Vec d(V, numeric_limits<int>::max());
    queue<int> q;
    for (int v : src) {
      q.push(v);
      d[v] = 0;
    }
    while (!q.empty()) {
      int v = q.front();
      q.pop();
      for (int u : adj[v])
        if (d[u] > d[v] + 1) {
          d[u] = d[v] + 1;
          q.push(u);
        }
    }
    return d;
  }
};


int validate(const Instance &g, const Matrix &plan, int T) {
  need((int)plan.size() == T + 1 && plan[0] == g.starts, "start");
  Vec seen(g.V, T + 1);
  for (int t = 0; t <= T; t++) {
    Vec owner(g.V, -1);
    for (int i = 0; i < g.N; i++) {
      int v = plan[t][i];
      need(0 <= v && v < g.V && owner[v] == -1, "collision");
      owner[v] = i;
      seen[v] = min(seen[v], t);
    }
    if (t)
      for (int i = 0; i < g.N; i++) {
        int v = plan[t - 1][i], u = plan[t][i];
        need(find(g.adj[v].begin(), g.adj[v].end(), u) != g.adj[v].end(),
             "illegal move");
        need(u == v || owner[v] < 0 || plan[t - 1][owner[v]] != u, "swap");
      }
  }
  int c = 0;
  for (int v : g.targets)
    c = max(c, seen[v]);
  need(c <= T, "coverage");
  return c;
}
struct Model {
  const Instance &g;
  int V, T, vars = 0;
  long clauses = 0;
  Deadline &timer;
  CaDiCaL::Solver sat;
  Matrix y, base;
  Vec depth;
  Model(const Instance &ins, int horizon, Deadline &d)
      : g(ins), V(g.V), T(horizon), timer(d) {
    need(sat.set("quiet", 1), "solver config");
    need(sat.set("phase", 0), "phase");
    sat.connect_terminator(&timer);
  }
  void binary(int a, int b) {
    sat.add(a);
    sat.add(b);
    sat.add(0);
    clauses++;
  }
  void clause(const Vec &x) {
    for (int v : x)
      sat.add(v);
    sat.add(0);
    clauses++;
  }

  void incident(int occ, const Vec &arcs) {
    for (int i = 0; i < (int)arcs.size(); i++) {
      binary(-arcs[i], occ);
      for (int j = 0; j < i; j++)
        binary(-arcs[i], -arcs[j]);
    }
    sat.add(-occ);
    for (int v : arcs)
      sat.add(v);
    sat.add(0);
    clauses++;
  }
  int arc(int h, int u, int v) const {
    const auto &a = g.adj[u];
    auto it = find(a.begin(), a.end(), v);
    need(base[h][u] && it != a.end(), "bad arc");
    return base[h][u] + int(it - a.begin());
  }


  void visit_cuts() {
    const int w = g.W, n = g.N;
    Matrix by(w, Vec(T + 1));
    for (int j = 0; j < w; j++) {
      for (int h = 0; h <= T; h++) {
        int cur = by[j][h] = ++vars, occ = y[h][g.targets[j]];
        Vec support{-cur};
        if (h) {
          binary(-by[j][h - 1], cur);
          support.push_back(by[j][h - 1]);
        }
        if (occ) {
          binary(-occ, cur);
          support.push_back(occ);
        }
        clause(support);
      }
      clause({by[j][T]});
    }
    auto atmost = [&](const Vec &xs) {
      int before = 0;
      if (xs.size() < 6) {
        for (int i = 0; i < (int)xs.size(); i++)
          for (int j = 0; j < i; j++)
            binary(-xs[i], -xs[j]);
        return;
      }
      for (int x : xs) {
        if (before)
          binary(-x, -before);
        int u = ++vars;
        binary(-x, u);
        if (before)
          binary(-before, u);
        before = u;
      }
    };
    Matrix succ(n + w);
    for (int j = 0; j < w; j++) {
      Vec pred;
      Vec d = g.dist({g.targets[j]});
      for (int i = 0; i < n + w; i++) {
        int a = i < n ? g.starts[i] : g.targets[i - n];
        if (i == n + j || d[a] > T || depth[a] > T - d[a])
          continue;
        int use = ++vars;
        pred.push_back(use);
        succ[i].push_back(use);
        if (d[a])
          binary(-use, -by[j][d[a] - 1]);
        if (i >= n)
          for (int h = d[a]; h <= T; h++)
            clause({-use, -by[j][h], by[i - n][h - d[a]]});
      }
      atmost(pred);
      clause(pred);
      timer.check();
    }
    for (const auto &l : succ)
      atmost(l);
  }
  void build() {
    depth = g.dist(g.starts);
    y.assign(T + 1, Vec(V));
    base.assign(T, Vec(V));
    for (int h = 0; h <= T; h++) {
      for (int u = 0; u < V; u++)
        if (depth[u] <= h) {
          y[h][u] = ++vars;
          if (h < T) {
            base[h][u] = vars + 1;
            vars += int(g.adj[u].size());
          }
        }
      timer.check();
    }
    sat.reserve(vars);
    for (int u : g.starts)
      clause({y[0][u]});

    for (int u : g.targets) {
      Vec c;
      for (int h = 0; h <= T; h++)
        if (y[h][u])
          c.push_back(y[h][u]);
      clause(c);


      if (V <= 256) {
        Vec d = g.dist({u});
        for (int h = 1; h < T; h++) {
          Vec cone;
          for (int k = 0; k < h; k++)
            if (y[k][u])
              cone.push_back(y[k][u]);
          for (int v = 0; v < V; v++)
            if (d[v] <= T - h && y[h][v])
              cone.push_back(y[h][v]);
          clause(cone);
        }
      }
    }
    Vec incoming, outgoing;
    for (int h = 0; h <= T; h++) {
      for (int v = 0; v < V; v++) {
        if (!(v % 512))
          timer.check();
        if (!y[h][v])
          continue;
        if (h) {
          incoming.clear();
          for (int u : g.adj[v])
            if (base[h - 1][u])
              incoming.push_back(arc(h - 1, u, v));
          incident(y[h][v], incoming);
        }
        if (h < T) {
          outgoing.clear();
          for (int u : g.adj[v]) {
            int x = arc(h, v, u);
            outgoing.push_back(x);
            if (v < u && base[h][u])
              binary(-x, -arc(h, u, v));
          }
          incident(y[h][v], outgoing);
        }
      }
    }
    visit_cuts();

    for (int h = 0; h <= T && h < (int)g.hint.size(); h++)
      for (int a = 0; a < g.N; a++) {
        int v = g.hint[h][a];
        need(y[h][v], "hint position");
        sat.phase(y[h][v]);
        if (h)
          sat.phase(arc(h - 1, g.hint[h - 1][a], v));
      }
    timer.check();
  }
  Matrix paths() {
    Matrix p = {g.starts};
    for (int h = 0; h < T; h++) {
      Vec q;
      for (int v : p[h]) {
        int dest = -1;
        need(y[h][v] && sat.val(y[h][v]) > 0, "empty vertex");
        for (int u : g.adj[v])
          if (sat.val(arc(h, v, u)) > 0) {
            need(dest < 0, "fork");
            dest = u;
          }
        need(dest >= 0 && sat.val(y[h + 1][dest]) > 0, "broken path");
        q.push_back(dest);
      }
      p.push_back(move(q));
    }
    return p;
  }
};
struct Result {
  int T, vars = 0, cost = -1;
  long clauses = 0;
  double build = 0, solve = 0, extract = 0, check = 0, accept = 0;
  string raw = "build_timeout", decision = "unknown";
  Matrix plan;
  explicit Result(int h) : T(h) {}
  void query(const Instance &g, Deadline &d) {
    auto a = Clock::now();
    Model m(g, T, d);
    try {
      m.build();
    } catch (StopBuild &) {
      build = ms(a);
      vars = m.vars;
      clauses = m.clauses;
      accept = ms(d.start);
      return;
    }
    build = ms(a);
    vars = m.vars;
    clauses = m.clauses;
    a = Clock::now();
    int rc = m.sat.solve();
    solve = ms(a);
    if (rc == 10) {
      raw = "sat";
      a = Clock::now();
      plan = m.paths();
      extract = ms(a);
      a = Clock::now();
      cost = validate(g, plan, T);
      check = ms(a);
    } else if (rc == 20)
      raw = "unsat";
    else {
      need(rc == 0, "unexpected solver status");
      raw = "solve_timeout";
    }
    accept = ms(d.start);
    if (accept <= d.cap && (rc == 10 || rc == 20))
      decision = raw;
  }
  void print(int lo, int hi, double total) {
    rusage usage{};
    getrusage(RUSAGE_SELF, &usage);
    cout << setprecision(13) << "{\"T\":" << T << ",\"raw\":\"" << raw
         << "\",\"decision\":\"" << decision << "\",\"cost\":" << cost
         << ",\"lo\":" << lo << ",\"hi\":" << hi << ",\"vars\":" << vars
         << ",\"clauses\":" << clauses << ",\"build_ms\":" << build
         << ",\"solve_ms\":" << solve << ",\"extract_ms\":" << extract
         << ",\"validate_ms\":" << check << ",\"accept_ms\":" << accept
         << ",\"total_ms\":" << total
         << ",\"rss_mib\":" << usage.ru_maxrss / 1024.0 << ",\"path\":[";
    for (size_t t = 0; t < plan.size(); t++) {
      if (t)
        cout << ",";
      cout << "[";
      for (size_t j = 0; j < plan[t].size(); j++) {
        if (j)
          cout << ",";
        cout << plan[t][j];
      }
      cout << "]";
    }
    cout << "]}" << endl;
  }
};
int main(int argc, char **argv) {
  try {
    need(argc == 6, "usage: binary mode input lower upper milliseconds");
    string mode = argv[1];
    bool gate = mode == "test";
    need(gate || mode == "opt", "mode");
    ifstream infile(argv[2]);
    need(bool(infile), "open input");
    int lo = stoi(argv[3]), hi = stoi(argv[4]);
    double cap = stod(argv[5]);
    need(0 <= lo && lo <= hi && hi < 10000 && cap > 0, "bounds");
    Deadline deadline(cap);
    Instance g(infile);
    if (!gate)
      need(!g.hint.empty() && validate(g, g.hint, hi) == hi, "incumbent");
    int T = gate ? hi : hi - 1;
    while (gate || lo < hi) {
      Result r(T);
      r.query(g, deadline);
      if (!gate) {
        if (r.decision == "sat") {
          need(r.cost >= lo && r.cost < hi, "bad bound");
          hi = r.cost;
          g.hint = r.plan;
          g.hint.resize(hi + 1);
        }
        if (r.decision == "unsat")
          lo = T + 1;
      }
      r.print(lo, hi, ms(deadline.start));
      if (gate || r.decision == "unknown" || deadline.terminate())
        break;
      T = lo + (hi - lo) / 2;
    }
  } catch (const exception &e) {
    cerr << e.what() << endl;
    return 2;
  }
  return 0;
}
