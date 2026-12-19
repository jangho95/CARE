#include <graph.hpp>
#include <utils.hpp>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <atomic>
#include <condition_variable>
#include <deque>
#include <fstream>
#include <functional>
#include <map>
#include <mutex>
#include <pthread.h>
#include <queue>
#include <sched.h>
#include <sys/resource.h>
#include <sstream>
#include <thread>
#include <random>
#include <set>
#include <stack>
#include <tuple>
#include <unistd.h>
#include <unordered_map>
#include <unordered_set>
#include <vector>

using std::vector;
static const int BIG = 1000000000;


struct Inst {
  std::string name;
  vector<std::string> rows;
  vector<std::pair<int, int>> starts, targets;
  int expected;
};

static Graph* load_graph(const vector<std::string>& rows) {


  static long seq = 0;
  std::string path = "/tmp/cov_lacam2_map_" + std::to_string((long)getpid()) + "_" +
                     std::to_string(seq++) + ".map";
  std::ofstream f(path);
  f << "type octile\nheight " << rows.size() << "\nwidth " << rows[0].size()
    << "\nmap\n";
  for (const auto& r : rows) f << r << "\n";
  f.close();
  Graph* g = new Graph(path);
  std::remove(path.c_str());
  return g;
}

static Config make_config(Graph* G, const vector<std::pair<int, int>>& cells) {
  Config C;
  for (const auto& yx : cells) C.push_back(G->U[yx.first * G->width + yx.second]);
  return C;
}


static vector<vector<int>> target_dist(Graph* G, const Config& targets) {
  vector<vector<int>> D(targets.size(), vector<int>(G->V.size(), BIG));
  for (size_t t = 0; t < targets.size(); ++t) {
    std::queue<Vertex*> q;
    D[t][targets[t]->id] = 0;
    q.push(targets[t]);
    while (!q.empty()) {
      Vertex* u = q.front();
      q.pop();
      for (Vertex* w : u->neighbor)
        if (D[t][w->id] > D[t][u->id] + 1) {
          D[t][w->id] = D[t][u->id] + 1;
          q.push(w);
        }
    }
  }
  return D;
}

static uint64_t coverage_allmask(size_t m) {
  if (m > 64) throw std::invalid_argument("coverage mask supports at most 64 targets");
  return m == 64 ? ~0ULL : ((1ULL << m) - 1);
}


static int route_nn_est(const vector<vector<int>>& D, const Config& starts,
                        const Config& targets, int agent, const vector<int>& ts) {
  if (ts.empty()) return 0;
  vector<int> rem = ts;
  Vertex* cur = starts[agent];
  int cost = 0;
  while (!rem.empty()) {
    int bi = -1, bd = BIG;
    for (int i = 0; i < (int)rem.size(); ++i) {
      int d = D[rem[i]][cur->id];
      if (d < bd) { bd = d; bi = i; }
    }
    if (bd >= BIG) return BIG;
    cost += bd;
    cur = targets[rem[bi]];
    rem.erase(rem.begin() + bi);
  }
  return cost;
}

static vector<int> fixed_assignment_minmax(Graph* G, const Config& starts,
                                           const Config& targets) {
  const int N = (int)starts.size(), M = (int)targets.size();
  auto D = target_dist(G, targets);
  vector<int> order(M);
  for (int t = 0; t < M; ++t) order[t] = t;
  std::stable_sort(order.begin(), order.end(), [&](int a, int b) {
    int da = BIG, db = BIG;
    for (Vertex* s : starts) { da = std::min(da, D[a][s->id]); db = std::min(db, D[b][s->id]); }
    return da > db;
  });

  vector<vector<int>> groups(N);
  vector<int> owner(M, 0);
  for (int t : order) {
    int best_a = 0, best_max = BIG, best_sum = BIG;
    for (int a = 0; a < N; ++a) {
      groups[a].push_back(t);
      int mx = 0, sum = 0;
      for (int i = 0; i < N; ++i) {
        int c = route_nn_est(D, starts, targets, i, groups[i]);
        mx = std::max(mx, c);
        if (c < BIG) sum += c;
      }
      groups[a].pop_back();
      if (mx < best_max || (mx == best_max && sum < best_sum)) {
        best_max = mx;
        best_sum = sum;
        best_a = a;
      }
    }
    groups[best_a].push_back(t);
    owner[t] = best_a;
  }
  return owner;
}


struct LNode {
  vector<int> who;
  vector<Vertex*> where;
  int depth;
  LNode() : depth(0) {}
  LNode(LNode* p, int i, Vertex* v)
      : who(p->who), where(p->where), depth(p->depth + 1) {
    who.push_back(i);
    where.push_back(v);
  }
};

struct CNode {
  Config C;
  uint64_t S;
  CNode* parent;
  uint g, h, f;
  vector<int> order;
  std::queue<LNode*> tree;
  vector<CNode*> nbr;


  CNode(const Config& c, uint64_t s, CNode* p, uint g_, uint h_,
        vector<LNode*>* lpool = nullptr)
      : C(c), S(s), parent(p), g(g_), h(h_), f(g_ + h_) {
    LNode* root = new LNode();
    if (lpool) lpool->push_back(root);
    tree.push(root);
  }
};

struct Key {
  vector<uint> ids;
  uint64_t S;
  bool operator==(const Key& o) const { return S == o.S && ids == o.ids; }
};
struct KeyH {
  size_t operator()(const Key& k) const {
    size_t h = (size_t)k.S * 1000000007ULL;
    for (uint x : k.ids) h ^= (size_t)x + 0x9e3779b97f4a7c15ULL + (h << 6) + (h >> 2);
    return h;
  }
};
static Key mkkey(const Config& C, uint64_t S) {
  Key k;
  k.S = S;
  k.ids.reserve(C.size());
  for (Vertex* v : C) k.ids.push_back(v->id);
  return k;
}


struct CAgent {
  int id;
  Vertex* v_now;
  Vertex* v_next;
  CAgent(int i) : id(i), v_now(nullptr), v_next(nullptr) {}
};


using WMask = std::vector<uint64_t>;
static WMask wm_zero(size_t m) { return WMask((m + 63) / 64, 0ULL); }
static void wm_set(WMask& w, size_t i) { w[i >> 6] |= (1ULL << (i & 63)); }
static bool wm_test(const WMask& w, size_t i) { return (w[i >> 6] >> (i & 63)) & 1ULL; }
static void wm_ior(WMask& a, const WMask& b) {
  for (size_t k = 0; k < a.size(); ++k) a[k] |= b[k];
}
static size_t wm_count(const WMask& w) {
  size_t c = 0;
  for (uint64_t x : w) c += (size_t)__builtin_popcountll(x);
  return c;
}
static bool wm_covers_all(const WMask& w, size_t m) { return wm_count(w) == m; }


struct CovLaCAM {
  Graph* G;
  Config starts, targets;
  vector<vector<int>> D;
  vector<int> tbit;
  vector<int> target_owner;


  Config dests;
  std::string objective = "makespan";
  vector<vector<int>> Ddest;
  void set_dests(const Config& d) { dests = d; Ddest = target_dist(G, d); }


  int warm_cost = -1;
  vector<Config> warm_path;
  uint64_t allmask;
  bool wide_only = false;
  int N;
  std::string ordering;
  std::mt19937 rng;
  long num_states = 0;
  int root_lb = -1;
  long state_cap = -1;

  double t_first = -1, t_total = -1;
  long states_first = -1;
  int mk_first = -1;


  vector<std::pair<double, int>> anytime_events;
  double t_exhaust = -1;
  vector<Config> path;
  vector<int> occ_from, occ_to;
  bool restrict = false;


  bool use_pibt = true;
  vector<CAgent*> A;
  vector<CAgent*> occ_now, occ_next;
  vector<vector<Vertex*>> C_next;
  vector<float> tie_breakers;
  vector<int> touched_next;
  vector<int> goal_of;
  std::uniform_real_distribution<float> urd{0.0f, 1.0f};
  float urand() { return urd(rng); }


  std::string heuristic = "bottleneck";
  std::unordered_map<uint64_t, int> memo_mst, memo_pack;
  int ttd(int t1, int t2) { return D[t1][targets[t2]->id]; }

  bool labeled() const { return !target_owner.empty(); }


  CovLaCAM(Graph* g, Config s, Config t, std::string ord, int seed, bool wide = false,
           const vector<vector<int>>* D_shared = nullptr)
      : G(g), starts(s), targets(t), ordering(ord), rng(seed) {
    if (t.size() > 64 && !wide)
      throw std::invalid_argument("CovLaCAM supports at most 64 targets (uint64_t coverage mask)");
    wide_only = t.size() > 64;
    N = (int)s.size();
    if (D_shared) {
      if (D_shared->size() != t.size())
        throw std::invalid_argument("D_shared size mismatch with targets");
      D = *D_shared;
    } else {
      D = target_dist(g, t);
    }
    allmask = wide_only ? 0ULL : coverage_allmask(t.size());
    tbit.assign(g->V.size(), -1);
    for (size_t i = 0; i < t.size(); ++i) tbit[t[i]->id] = (int)i;
    occ_from.assign(g->V.size(), 0);
    occ_to.assign(g->V.size(), 0);
    A.resize(N);
    for (int i = 0; i < N; ++i) A[i] = new CAgent(i);
    occ_now.assign(g->V.size(), nullptr);
    occ_next.assign(g->V.size(), nullptr);
    C_next.resize(N);
    tie_breakers.assign(g->V.size(), 0.0f);
  }


  ~CovLaCAM() {
    for (CAgent* a : A) delete a;
  }
  CovLaCAM(const CovLaCAM&) = delete;
  CovLaCAM& operator=(const CovLaCAM&) = delete;


  void require_u64(const char* api) const {
    if (wide_only)
      throw std::logic_error(std::string(api) +
                             ": uint64 mask API called on wide (M > 64) instance");
  }
  uint64_t cover(const Config& C) {
    require_u64("cover");
    uint64_t m = 0;
    if (!labeled()) {
      for (Vertex* v : C) {
        int b = tbit[v->id];
        if (b >= 0) m |= (1ULL << b);
      }
    } else {
      for (int t = 0; t < (int)targets.size(); ++t) {
        int a = target_owner[t];
        if (a >= 0 && a < (int)C.size() && C[a] == targets[t]) m |= (1ULL << t);
      }
    }
    return m;
  }


  int get_edge_cost(const Config& C1, const Config& C2) {
    if (objective != "soc") return 1;
    int c = 0;
    for (int i = 0; i < N; ++i)
      if (!(C1[i] == dests[i] && C2[i] == dests[i])) c += 1;
    return c;
  }

  bool is_goal(const Config& C, uint64_t S) {
    if (S != allmask) return false;
    for (int i = 0; i < (int)dests.size(); ++i)
      if (C[i] != dests[i]) return false;
    return true;
  }
  bool set_warm(int cost, const vector<Config>& p) {
    require_u64("set_warm");
    warm_cost = -1;
    warm_path.clear();
    if (cost < 0 || p.empty() || (int)p.size() - 1 != cost) return false;
    if ((int)p.front().size() != N) return false;
    for (int i = 0; i < N; ++i)
      if (p.front()[i] != starts[i]) return false;
    uint64_t S = 0;
    int csum = 0;
    for (size_t step = 0; step < p.size(); ++step) {
      const Config& C = p[step];
      if ((int)C.size() != N) return false;
      for (int i = 0; i < N; ++i) if (C[i] == nullptr) return false;
      for (int i = 0; i < N; ++i)
        for (int j = i + 1; j < N; ++j)
          if (C[i] == C[j]) return false;
      S |= cover(C);
      if (step == 0) continue;
      const Config& P = p[step - 1];
      for (int i = 0; i < N; ++i) {
        bool adj = (P[i] == C[i]);
        if (!adj)
          for (Vertex* nb : P[i]->neighbor)
            if (nb == C[i]) { adj = true; break; }
        if (!adj) return false;
      }
      for (int i = 0; i < N; ++i)
        for (int j = i + 1; j < N; ++j)
          if (C[i] == P[j] && C[j] == P[i]) return false;
      csum += get_edge_cost(P, C);
    }
    if (csum != cost) return false;
    if (!is_goal(p.back(), S)) return false;
    warm_cost = cost;
    warm_path = p;
    return true;
  }

  bool valid_joint_move(const Config& from, const Config& to) const {
    if ((int)from.size() != N || (int)to.size() != N) return false;
    std::unordered_set<int> occ;
    for (int i = 0; i < N; ++i) {
      if (from[i] == nullptr || to[i] == nullptr) return false;
      bool adj = (from[i] == to[i]);
      if (!adj)
        for (Vertex* nb : from[i]->neighbor)
          if (nb == to[i]) { adj = true; break; }
      if (!adj) return false;
      if (!occ.insert(to[i]->id).second) return false;
    }
    for (int i = 0; i < N; ++i)
      for (int j = i + 1; j < N; ++j)
        if (from[i] == to[j] && from[j] == to[i]) return false;
    return true;
  }

  int nearestUnv(Vertex* v, uint64_t S, int agent = -1) {
    int best = BIG;
    for (size_t t = 0; t < targets.size(); ++t) {
      if (labeled() && agent >= 0 && target_owner[t] != agent) continue;
      if (!(S & (1ULL << t))) best = std::min(best, D[t][v->id]);
    }
    if (best == BIG && labeled() && agent >= 0) {
      for (size_t t = 0; t < targets.size(); ++t)
        if (!(S & (1ULL << t))) best = std::min(best, D[t][v->id]);
    }
    return best == BIG ? 0 : best;
  }


  int h_bottleneck(const Config& C, uint64_t S) {
    int h = 0;
    for (size_t t = 0; t < targets.size(); ++t) {
      if (S & (1ULL << t)) continue;
      int b = BIG;
      if (labeled()) {
        int a = target_owner[t];
        if (a >= 0 && a < (int)C.size()) b = D[t][C[a]->id];
      } else {
        for (Vertex* v : C) b = std::min(b, D[t][v->id]);
      }
      if (b >= BIG) return BIG;
      h = std::max(h, b);
    }
    return h;
  }


  int h_mst(uint64_t S) {
    auto it = memo_mst.find(S);
    if (it != memo_mst.end()) return it->second;
    vector<int> U;
    for (int t = 0; t < (int)targets.size(); ++t) if (!(S & (1ULL << t))) U.push_back(t);
    int res = 0;
    if (U.size() > 1) {
      int n = (int)U.size();
      vector<int> mind(n, BIG);
      vector<char> in(n, 0);
      mind[0] = 0;
      long total = 0;
      for (int it2 = 0; it2 < n; ++it2) {
        int u = -1;
        for (int j = 0; j < n; ++j) if (!in[j] && (u < 0 || mind[j] < mind[u])) u = j;
        in[u] = 1;
        total += mind[u];
        for (int j = 0; j < n; ++j) if (!in[j]) mind[j] = std::min(mind[j], ttd(U[u], U[j]));
      }
      res = (int)((total + N - 1) / N);
    }
    memo_mst[S] = res;
    return res;
  }


  int h_pack(uint64_t S) {
    auto it = memo_pack.find(S);
    if (it != memo_pack.end()) return it->second;
    vector<int> U;
    for (int t = 0; t < (int)targets.size(); ++t) if (!(S & (1ULL << t))) U.push_back(t);
    int k = N + 1, res = 0;
    if ((int)U.size() >= k) {

      int a = 0, b = 1, best = -1;
      for (int i = 0; i < (int)U.size(); ++i)
        for (int j = i + 1; j < (int)U.size(); ++j) {
          int d = ttd(U[i], U[j]);
          if (d > best) { best = d; a = i; b = j; }
        }
      vector<int> chosen{a, b};
      vector<char> used(U.size(), 0);
      used[a] = used[b] = 1;
      while ((int)chosen.size() < k) {
        int bi = -1, bm = -1;
        for (int i = 0; i < (int)U.size(); ++i) {
          if (used[i]) continue;
          int mn = BIG;
          for (int c : chosen) mn = std::min(mn, ttd(U[i], U[c]));
          if (mn > bm) { bm = mn; bi = i; }
        }
        chosen.push_back(bi);
        used[bi] = 1;
      }
      res = BIG;
      for (int i = 0; i < (int)chosen.size(); ++i)
        for (int j = i + 1; j < (int)chosen.size(); ++j)
          res = std::min(res, ttd(U[chosen[i]], U[chosen[j]]));
    }
    memo_pack[S] = res;
    return res;
  }


  int h_amst(const Config& C, uint64_t S) {
    vector<int> U;
    for (int t = 0; t < (int)targets.size(); ++t) if (!(S & (1ULL << t))) U.push_back(t);
    int n = (int)U.size();
    if (n == 0) return 0;
    vector<int> key(n, BIG);
    for (int j = 0; j < n; ++j)
      for (Vertex* v : C) key[j] = std::min(key[j], D[U[j]][v->id]);
    vector<char> in(n, 0);
    long W = 0;
    for (int it = 0; it < n; ++it) {
      int u = -1;
      for (int j = 0; j < n; ++j) if (!in[j] && (u < 0 || key[j] < key[u])) u = j;
      in[u] = 1;


      if (key[u] >= BIG) return BIG;
      W += key[u];
      for (int j = 0; j < n; ++j) if (!in[j]) key[j] = std::min(key[j], ttd(U[u], U[j]));
    }
    return (int)((W + N - 1) / N);
  }

  uint hval(const Config& C, uint64_t S) {
    require_u64("hval");
    if (objective == "soc") {


      int h = 0;
      for (int i = 0; i < N; ++i) h += Ddest[i][C[i]->id];
      return (uint)h;
    }
    if (S == allmask) return 0;
    int hb = h_bottleneck(C, S);
    if (hb >= BIG) return (uint)BIG;
    if (heuristic == "bottleneck") return (uint)hb;
    if (heuristic == "mst") return (uint)h_mst(S);
    if (heuristic == "pack") return (uint)h_pack(S);
    if (heuristic == "max_mst") return (uint)std::max(hb, h_mst(S));
    if (heuristic == "max_pack") return (uint)std::max(hb, h_pack(S));
    if (heuristic == "amst") return (uint)h_amst(C, S);
    if (heuristic == "max_amst")
      return (uint)std::max({hb, h_amst(C, S), h_pack(S)});
    if (heuristic == "max_amst_nd")
      return (uint)std::max(hb, h_amst(C, S));
    return (uint)hb;
  }


  WMask cover_w(const Config& C) {
    WMask m = wm_zero(targets.size());
    for (Vertex* v : C) {
      int b = tbit[v->id];
      if (b >= 0) wm_set(m, (size_t)b);
    }
    return m;
  }
  int h_bottleneck_w(const Config& C, const WMask& S) {
    int h = 0;
    for (size_t t = 0; t < targets.size(); ++t) {
      if (wm_test(S, t)) continue;
      int b = BIG;
      for (Vertex* v : C) b = std::min(b, D[t][v->id]);
      if (b >= BIG) return BIG;
      h = std::max(h, b);
    }
    return h;
  }
  int h_pack_w(const WMask& S) {
    vector<int> U;
    for (int t = 0; t < (int)targets.size(); ++t) if (!wm_test(S, (size_t)t)) U.push_back(t);
    int k = N + 1, res = 0;
    if ((int)U.size() >= k) {
      int a = 0, b = 1, best = -1;
      for (int i = 0; i < (int)U.size(); ++i)
        for (int j = i + 1; j < (int)U.size(); ++j) {
          int d = ttd(U[i], U[j]);
          if (d > best) { best = d; a = i; b = j; }
        }
      vector<int> chosen{a, b};
      vector<char> used(U.size(), 0);
      used[a] = used[b] = 1;
      while ((int)chosen.size() < k) {
        int bi = -1, bm = -1;
        for (int i = 0; i < (int)U.size(); ++i) {
          if (used[i]) continue;
          int mn = BIG;
          for (int c : chosen) mn = std::min(mn, ttd(U[i], U[c]));
          if (mn > bm) { bm = mn; bi = i; }
        }
        chosen.push_back(bi);
        used[bi] = 1;
      }
      res = BIG;
      for (int i = 0; i < (int)chosen.size(); ++i)
        for (int j = i + 1; j < (int)chosen.size(); ++j)
          res = std::min(res, ttd(U[chosen[i]], U[chosen[j]]));
    }
    return res;
  }
  int h_amst_w(const Config& C, const WMask& S) {
    vector<int> U;
    for (int t = 0; t < (int)targets.size(); ++t) if (!wm_test(S, (size_t)t)) U.push_back(t);
    int n = (int)U.size();
    if (n == 0) return 0;
    vector<int> key(n, BIG);
    for (int j = 0; j < n; ++j)
      for (Vertex* v : C) key[j] = std::min(key[j], D[U[j]][v->id]);
    vector<char> in(n, 0);
    long W = 0;
    for (int it = 0; it < n; ++it) {
      int u = -1;
      for (int j = 0; j < n; ++j) if (!in[j] && (u < 0 || key[j] < key[u])) u = j;
      in[u] = 1;
      if (key[u] >= BIG) return BIG;
      W += key[u];
      for (int j = 0; j < n; ++j) if (!in[j]) key[j] = std::min(key[j], ttd(U[u], U[j]));
    }
    return (int)((W + N - 1) / N);
  }
  int hval_root_w(const Config& C, const WMask& S) {
    if (wm_covers_all(S, targets.size())) return 0;
    int hb = h_bottleneck_w(C, S);
    if (hb >= BIG) return BIG;
    return std::max({hb, h_amst_w(C, S), h_pack_w(S)});
  }
  std::pair<int, vector<Config>> execute_routes_w(const vector<vector<int>>& route,
                                                  int max_steps) {
    vector<int> cursor(N, 0);
    goal_of.assign(N, -1);
    auto setgoals = [&](const Config& Q) {
      for (int i = 0; i < N; ++i) {
        while (cursor[i] < (int)route[i].size() && Q[i] == targets[route[i][cursor[i]]]) cursor[i]++;
        goal_of[i] = (cursor[i] < (int)route[i].size()) ? route[i][cursor[i]] : -1;
      }
    };
    const size_t M = targets.size();
    Config Q = starts;
    WMask S = cover_w(Q);
    vector<Config> p{Q};
    setgoals(Q);
    for (int step = 1; step <= max_steps && !wm_covers_all(S, M); ++step) {
      Config Q2;
      if (!route_step(Q, 0ULL, Q2)) break;
      Q = Q2;
      { WMask c = cover_w(Q); wm_ior(S, c); }
      p.push_back(Q);
      setgoals(Q);
    }
    if (!wm_covers_all(S, M)) return {-1, {}};
    return {(int)p.size() - 1, p};
  }
  std::pair<int, vector<Config>> greedy_route_seed_w(int max_steps) {
    vector<int> owner = fixed_assignment_minmax(G, starts, targets);
    return execute_routes_w(nn_routes_from_owner(owner), max_steps);
  }
  std::pair<int, vector<Config>> searched_route_seed_w(int max_steps, int restarts = 8) {
    return execute_routes_w(searched_route_assignment(restarts), max_steps);
  }


  bool validate_plan_w(int cost, const vector<Config>& p) {
    if (cost < 0 || p.empty() || (int)p.size() - 1 != cost) return false;
    if ((int)p.front().size() != N) return false;
    for (int i = 0; i < N; ++i)
      if (p.front()[i] != starts[i]) return false;
    WMask S = wm_zero(targets.size());
    for (size_t step = 0; step < p.size(); ++step) {
      const Config& C = p[step];
      if ((int)C.size() != N) return false;
      for (int i = 0; i < N; ++i) if (C[i] == nullptr) return false;
      for (int i = 0; i < N; ++i)
        for (int j = i + 1; j < N; ++j)
          if (C[i] == C[j]) return false;
      { WMask c = cover_w(C); wm_ior(S, c); }
      if (step == 0) continue;
      const Config& P = p[step - 1];
      for (int i = 0; i < N; ++i) {
        bool adj = (P[i] == C[i]);
        if (!adj)
          for (Vertex* nb : P[i]->neighbor)
            if (nb == C[i]) { adj = true; break; }
        if (!adj) return false;
      }
      for (int i = 0; i < N; ++i)
        for (int j = i + 1; j < N; ++j)
          if (C[i] == P[j] && C[j] == P[i]) return false;
    }
    return wm_covers_all(S, targets.size());
  }
  vector<int> getOrder(const Config& C, uint64_t S) {
    vector<int> o(N);
    for (int i = 0; i < N; ++i) o[i] = i;
    if (ordering == "static") return o;
    std::shuffle(o.begin(), o.end(), rng);
    std::stable_sort(o.begin(), o.end(),
                     [&](int a, int b) { return nearestUnv(C[a], S, a) > nearestUnv(C[b], S, b); });
    return o;
  }
  vector<Vertex*> orderCands(Vertex* v, uint64_t S, int agent = -1) {
    vector<Vertex*> c;
    c.push_back(v);
    for (Vertex* u : v->neighbor) c.push_back(u);
    if (ordering == "random") {
      std::shuffle(c.begin(), c.end(), rng);
    } else if (ordering == "static") {

    } else {
      std::stable_sort(c.begin(), c.end(),
                       [&](Vertex* a, Vertex* b) { return nearestUnv(a, S, agent) < nearestUnv(b, S, agent); });
    }


    if (restrict && c.size() > 1) c.pop_back();
    return c;
  }


  std::set<vector<uint>> tree_successors(const Config& Q, uint64_t S) {
    CNode nd(Q, S, nullptr, 0, 0);
    nd.order = getOrder(Q, S);
    std::set<vector<uint>> out;
    while (!nd.tree.empty()) {
      LNode* L = nd.tree.front();
      nd.tree.pop();
      if (L->depth < N) {
        int i = nd.order[L->depth];
        for (Vertex* u : orderCands(nd.C[i], nd.S, i)) nd.tree.push(new LNode(L, i, u));
      } else {
        Config q2;
        if (gen(&nd, L, q2)) {
          vector<uint> ids;
          for (Vertex* v : q2) ids.push_back(v->id);
          out.insert(ids);
        }
      }
    }
    return out;
  }


  std::set<vector<uint>> generator_stream_successors(const Config& Q, uint64_t S) {
    CNode nd(Q, S, nullptr, 0, 0);
    nd.order = getOrder(Q, S);
    std::set<vector<uint>> out;
    while (!nd.tree.empty()) {
      LNode* L = nd.tree.front();
      nd.tree.pop();
      Config q2;
      if (gen(&nd, L, q2)) {
        vector<uint> ids;
        for (Vertex* v : q2) ids.push_back(v->id);
        out.insert(ids);
      }
      if (L->depth < N) {
        int i = nd.order[L->depth];
        for (Vertex* u : orderCands(nd.C[i], nd.S, i)) nd.tree.push(new LNode(L, i, u));
      }
    }
    return out;
  }


  bool gen(CNode* Nd, LNode* L, Config& out) {
    return use_pibt ? gen_pibt(Nd, L, out) : gen_greedy(Nd, L, out);
  }


  bool gen_greedy(CNode* Nd, LNode* L, Config& out) {
    out.assign(N, nullptr);
    for (size_t k = 0; k < L->who.size(); ++k) out[L->who[k]] = L->where[k];
    vector<int> touched;
    bool ok = true;
    for (int i = 0; i < N; ++i) {
      Vertex* vf = Nd->C[i];
      occ_from[vf->id] = i + 1;
      touched.push_back(vf->id);
      if (out[i] == nullptr) out[i] = orderCands(vf, Nd->S, i)[0];
      Vertex* vt = out[i];
      if (occ_to[vt->id] != 0) { ok = false; break; }
      int j = occ_from[vt->id];
      if (j != 0 && j - 1 != i && out[j - 1] == vf) { ok = false; break; }
      occ_to[vt->id] = i + 1;
      touched.push_back(vt->id);
    }
    for (int id : touched) { occ_from[id] = 0; occ_to[id] = 0; }
    return ok;
  }


  bool gen_pibt(CNode* Nd, LNode* L, Config& out) {
    const uint64_t S = Nd->S;
    for (int i = 0; i < N; ++i) { A[i]->v_now = Nd->C[i]; A[i]->v_next = nullptr; }
    for (int i = 0; i < N; ++i) occ_now[Nd->C[i]->id] = A[i];
    bool ok = true;

    for (size_t k = 0; k < L->who.size() && ok; ++k) {
      int i = L->who[k];
      Vertex* vto = L->where[k];
      Vertex* vpre = Nd->C[i];
      if (occ_next[vto->id] != nullptr) { ok = false; break; }
      if (occ_next[vpre->id] != nullptr && occ_now[vto->id] != nullptr &&
          occ_next[vpre->id]->id == occ_now[vto->id]->id) { ok = false; break; }
      A[i]->v_next = vto;
      occ_next[vto->id] = A[i];
      touched_next.push_back(vto->id);
    }


    if (ok) {
      for (int k : Nd->order) {
        if (A[k]->v_next == nullptr && !funcPIBT(A[k], S)) { ok = false; break; }
      }
    }
    if (ok) {
      out.assign(N, nullptr);
      for (int i = 0; i < N; ++i) out[i] = A[i]->v_next;
    }


    for (int i = 0; i < N; ++i) occ_now[Nd->C[i]->id] = nullptr;
    for (int id : touched_next) occ_next[id] = nullptr;
    touched_next.clear();
    return ok;
  }

  vector<Vertex*> snapshot_next() const {
    vector<Vertex*> saved(N, nullptr);
    for (int k = 0; k < N; ++k) saved[k] = A[k]->v_next;
    return saved;
  }

  void rollback_next(size_t mark, const vector<Vertex*>& saved) {
    for (size_t j = mark; j < touched_next.size(); ++j) occ_next[touched_next[j]] = nullptr;
    touched_next.resize(mark);
    for (int k = 0; k < N; ++k) A[k]->v_next = saved[k];
  }


  bool funcPIBT(CAgent* ai, uint64_t S) {
    const int i = ai->id;
    vector<Vertex*>& cand = C_next[i];
    cand.clear();
    for (Vertex* u : ai->v_now->neighbor) { cand.push_back(u); tie_breakers[u->id] = urand(); }
    cand.push_back(ai->v_now);
    tie_breakers[ai->v_now->id] = urand();

    std::sort(cand.begin(), cand.end(), [&](Vertex* v, Vertex* u) {
      return nearestUnv(v, S, i) + tie_breakers[v->id] < nearestUnv(u, S, i) + tie_breakers[u->id];
    });
    for (Vertex* u : cand) {
      if (occ_next[u->id] != nullptr) continue;
      CAgent* ak = occ_now[u->id];
      if (ak != nullptr && ak->v_next == ai->v_now) continue;
      size_t mark = touched_next.size();
      vector<Vertex*> saved = snapshot_next();
      occ_next[u->id] = ai;
      touched_next.push_back(u->id);
      ai->v_next = u;
      if (ak != nullptr && ak != ai && ak->v_next == nullptr && !funcPIBT(ak, S)) {


        rollback_next(mark, saved);
        continue;
      }
      return true;
    }

    occ_next[ai->v_now->id] = ai;
    touched_next.push_back(ai->v_now->id);
    ai->v_next = ai->v_now;
    return false;
  }


  bool funcPIBT_goal(CAgent* ai) {
    const int i = ai->id, gt = goal_of[i];
    vector<Vertex*>& cand = C_next[i];
    cand.clear();
    for (Vertex* u : ai->v_now->neighbor) { cand.push_back(u); tie_breakers[u->id] = urand(); }
    cand.push_back(ai->v_now);
    tie_breakers[ai->v_now->id] = urand();
    auto kd = [&](Vertex* v) { return gt < 0 ? 0 : D[gt][v->id]; };
    std::sort(cand.begin(), cand.end(), [&](Vertex* a, Vertex* b) {
      return kd(a) + tie_breakers[a->id] < kd(b) + tie_breakers[b->id];
    });
    for (Vertex* u : cand) {
      if (occ_next[u->id] != nullptr) continue;
      CAgent* ak = occ_now[u->id];
      if (ak != nullptr && ak->v_next == ai->v_now) continue;
      size_t mark = touched_next.size();
      vector<Vertex*> saved = snapshot_next();
      occ_next[u->id] = ai;
      touched_next.push_back(u->id);
      ai->v_next = u;
      if (ak != nullptr && ak != ai && ak->v_next == nullptr && !funcPIBT_goal(ak)) {
        rollback_next(mark, saved);
        continue;
      }
      return true;
    }
    occ_next[ai->v_now->id] = ai;
    touched_next.push_back(ai->v_now->id);
    ai->v_next = ai->v_now;
    return false;
  }


  bool route_step(const Config& Qc, uint64_t S, Config& out) {
    (void)S;
    for (int i = 0; i < N; ++i) { A[i]->v_now = Qc[i]; A[i]->v_next = nullptr; }
    for (int i = 0; i < N; ++i) occ_now[Qc[i]->id] = A[i];
    vector<int> ord(N);
    for (int i = 0; i < N; ++i) ord[i] = i;
    std::sort(ord.begin(), ord.end(), [&](int a, int b) {
      int da = goal_of[a] < 0 ? -1 : D[goal_of[a]][Qc[a]->id];
      int db = goal_of[b] < 0 ? -1 : D[goal_of[b]][Qc[b]->id];
      return da > db;
    });
    bool ok = true;
    for (int k : ord)
      if (A[k]->v_next == nullptr && !funcPIBT_goal(A[k])) { ok = false; break; }
    if (ok) { out.assign(N, nullptr); for (int i = 0; i < N; ++i) out[i] = A[i]->v_next; }
    for (int i = 0; i < N; ++i) occ_now[Qc[i]->id] = nullptr;
    for (int id : touched_next) occ_next[id] = nullptr;
    touched_next.clear();
    return ok;
  }


  int route_cost(int agent, const vector<int>& route) const {
    Vertex* cur = starts[agent];
    int c = 0;
    for (int ti : route) {
      int d = D[ti][cur->id];
      if (d >= BIG) return BIG;
      c += d;
      cur = targets[ti];
    }
    return c;
  }

  std::pair<int, int> route_objective(const vector<vector<int>>& route) const {
    int mx = 0, sum = 0;
    for (int i = 0; i < N; ++i) {
      int c = route_cost(i, route[i]);
      mx = std::max(mx, c);
      if (c >= BIG) return {BIG, BIG};
      sum += c;
    }
    return {mx, sum};
  }

  vector<vector<int>> nn_routes_from_owner(const vector<int>& owner) const {
    vector<vector<int>> tlist(N);
    for (int t = 0; t < (int)targets.size(); ++t)
      if (owner[t] >= 0 && owner[t] < N) tlist[owner[t]].push_back(t);
    vector<vector<int>> route(N);
    for (int i = 0; i < N; ++i) {
      vector<int> rem = tlist[i];
      Vertex* cur = starts[i];
      while (!rem.empty()) {
        int bi = -1, bd = BIG;
        for (int j = 0; j < (int)rem.size(); ++j) { int d = D[rem[j]][cur->id]; if (d < bd) { bd = d; bi = j; } }
        route[i].push_back(rem[bi]);
        cur = targets[rem[bi]];
        rem.erase(rem.begin() + bi);
      }
    }
    return route;
  }

  std::pair<int, vector<Config>> execute_routes(const vector<vector<int>>& route, int max_steps) {
    require_u64("execute_routes");
    vector<int> cursor(N, 0);
    goal_of.assign(N, -1);
    auto setgoals = [&](const Config& Q) {
      for (int i = 0; i < N; ++i) {
        while (cursor[i] < (int)route[i].size() && Q[i] == targets[route[i][cursor[i]]]) cursor[i]++;
        goal_of[i] = (cursor[i] < (int)route[i].size()) ? route[i][cursor[i]] : -1;
      }
    };
    Config Q = starts;
    uint64_t S = cover(Q);
    vector<Config> p{Q};
    setgoals(Q);
    for (int step = 1; step <= max_steps && S != allmask; ++step) {
      Config Q2;
      if (!route_step(Q, S, Q2)) break;
      Q = Q2;
      S |= cover(Q);
      p.push_back(Q);
      setgoals(Q);
    }
    if (S != allmask) return {-1, {}};
    return {(int)p.size() - 1, p};
  }

  std::pair<int, vector<Config>> greedy_route_seed(int max_steps) {
    require_u64("greedy_route_seed");
    vector<int> owner = fixed_assignment_minmax(G, starts, targets);
    return execute_routes(nn_routes_from_owner(owner), max_steps);
  }


  vector<vector<int>> searched_route_assignment(int restarts = 8) {
    const int M = (int)targets.size();
    vector<int> base(M);
    for (int t = 0; t < M; ++t) base[t] = t;
    const int KAG = std::min(N, 24);
    vector<vector<int>> near_agents(M);
    for (int t = 0; t < M; ++t) {
      near_agents[t].resize(N);
      for (int a = 0; a < N; ++a) near_agents[t][a] = a;
      std::sort(near_agents[t].begin(), near_agents[t].end(), [&](int a, int b) {
        int da = D[t][starts[a]->id], db = D[t][starts[b]->id];
        if (da != db) return da < db;
        return a < b;
      });
      near_agents[t].resize(KAG);
    }
    vector<vector<int>> best_route = nn_routes_from_owner(fixed_assignment_minmax(G, starts, targets));
    auto best_obj = route_objective(best_route);

    auto better_obj = [](std::pair<int, int> a, std::pair<int, int> b) {
      return a.first < b.first || (a.first == b.first && a.second < b.second);
    };

    for (int r = 0; r < restarts; ++r) {
      vector<int> order = base;
      std::shuffle(order.begin(), order.end(), rng);
      vector<vector<int>> route(N);
      vector<int> costs(N, 0);
      for (int ti : order) {
        struct Cand { int a, pos, mx, sum; };
        vector<Cand> cand;
        cand.reserve(N);
        for (int a : near_agents[ti]) {
          for (int pos = 0; pos <= (int)route[a].size(); ++pos) {
            vector<int> tmp = route[a];
            tmp.insert(tmp.begin() + pos, ti);
            int nc = route_cost(a, tmp);
            if (nc >= BIG) continue;
            int mx = nc, sum = nc;
            for (int i = 0; i < N; ++i) if (i != a) { mx = std::max(mx, costs[i]); sum += costs[i]; }
            cand.push_back({a, pos, mx, sum});
          }
        }
        if (cand.empty()) continue;
        std::sort(cand.begin(), cand.end(), [&](const Cand& x, const Cand& y) {
          if (x.mx != y.mx) return x.mx < y.mx;
          if (x.sum != y.sum) return x.sum < y.sum;
          return tie_breakers[x.a] < tie_breakers[y.a];
        });
        int pick_cap = std::min<int>(3, cand.size());
        int pick = (r % 4 == 0 && pick_cap > 1) ? (int)(rng() % pick_cap) : 0;
        Cand c = cand[pick];
        route[c.a].insert(route[c.a].begin() + c.pos, ti);
        costs[c.a] = route_cost(c.a, route[c.a]);
      }


      bool changed = true;
      for (int pass = 0; changed && pass < 1; ++pass) {
        changed = false;
        auto cur_obj = route_objective(route);
        vector<vector<int>> cur_best = route;
        for (int a = 0; a < N; ++a) {
          for (int p = 0; p < (int)route[a].size(); ++p) {
            int ti = route[a][p];
            for (int b : near_agents[ti]) {
              for (int q = 0; q <= (int)route[b].size(); ++q) {
                if (a == b && (q == p || q == p + 1)) continue;
                vector<vector<int>> trial = route;
                trial[a].erase(trial[a].begin() + p);
                int qq = q;
                if (a == b && q > p) --qq;
                trial[b].insert(trial[b].begin() + qq, ti);
                auto obj = route_objective(trial);
                if (better_obj(obj, cur_obj)) {
                  cur_obj = obj;
                  cur_best.swap(trial);
                  changed = true;
                }
              }
            }
          }
        }
        route.swap(cur_best);
      }
      auto obj = route_objective(route);
      if (better_obj(obj, best_obj)) { best_obj = obj; best_route = route; }
    }
    return best_route;
  }

  std::pair<int, vector<Config>> searched_route_seed(int max_steps, int restarts = 8) {
    require_u64("searched_route_seed");
    return execute_routes(searched_route_assignment(restarts), max_steps);
  }


  std::pair<int, vector<Config>> execute_routes_agenda_swap(const vector<vector<int>>& route,
                                                            int max_steps) {
    require_u64("execute_routes_agenda_swap");
    vector<std::deque<int>> agenda(N);
    for (int i = 0; i < N; ++i)
      for (int t : route[i]) agenda[i].push_back(t);

    auto prune = [&](const Config& Q, uint64_t S) {
      for (int i = 0; i < N; ++i) {
        while (!agenda[i].empty()) {
          int t = agenda[i].front();
          if ((S >> t) & 1ULL) agenda[i].pop_front();
          else if (Q[i] == targets[t]) agenda[i].pop_front();
          else break;
        }
      }
    };
    auto setgoals_from_agenda = [&]() {
      goal_of.assign(N, -1);
      for (int i = 0; i < N; ++i) goal_of[i] = agenda[i].empty() ? -1 : agenda[i].front();
    };
    auto preferred_next = [&](Vertex* v, int t) {
      if (t < 0) return v;
      Vertex* best = v;
      int bd = D[t][v->id];
      for (Vertex* u : v->neighbor) {
        int d = D[t][u->id];
        if (d < bd || (d == bd && u->id < best->id)) {
          bd = d;
          best = u;
        }
      }
      return best;
    };

    Config Q = starts;
    uint64_t S = cover(Q);
    vector<Config> p{Q};
    prune(Q, S);
    for (int step = 1; step <= max_steps && S != allmask; ++step) {
      setgoals_from_agenda();
      vector<Vertex*> want(N);
      for (int i = 0; i < N; ++i) want[i] = preferred_next(Q[i], goal_of[i]);


      vector<char> swapped(N, 0);
      for (int i = 0; i < N; ++i) {
        if (goal_of[i] < 0 || swapped[i]) continue;
        for (int j = i + 1; j < N; ++j) {
          if (goal_of[j] < 0 || swapped[j]) continue;
          if (want[i] == Q[j] && want[j] == Q[i]) {
            std::swap(agenda[i], agenda[j]);
            swapped[i] = swapped[j] = 1;
            break;
          }
        }
      }


      setgoals_from_agenda();
      for (int i = 0; i < N; ++i) want[i] = preferred_next(Q[i], goal_of[i]);
      std::unordered_map<int, vector<int>> contest;
      for (int i = 0; i < N; ++i)
        if (goal_of[i] >= 0 && want[i] != Q[i]) contest[want[i]->id].push_back(i);
      for (auto& kv : contest) {
        if (kv.second.size() != 2) continue;
        int a = kv.second[0], b = kv.second[1];
        int ga = goal_of[a], gb = goal_of[b];
        if (ga < 0 || gb < 0 || ga == gb) continue;
        int keep = D[ga][Q[a]->id] + D[gb][Q[b]->id];
        int exch = D[ga][Q[b]->id] + D[gb][Q[a]->id];
        if (exch < keep) std::swap(agenda[a], agenda[b]);
      }

      setgoals_from_agenda();
      Config Q2;
      if (!route_step(Q, S, Q2)) return {-1, {}};
      Q = Q2;
      S |= cover(Q);
      p.push_back(Q);
      prune(Q, S);
    }
    if (S != allmask) return {-1, {}};
    return {(int)p.size() - 1, p};
  }

  std::pair<int, vector<Config>> edelkamp_style_seed(int max_steps, int restarts = 8) {
    return execute_routes_agenda_swap(searched_route_assignment(restarts), max_steps);
  }


  struct NRPAResult { double score; vector<int> tour; };
  vector<int> nrpa_pool;
  int nrpa_KA = 0;
  double nrpa_dscale = 1;
  vector<double> nrpa_startbias;
  static constexpr double NRPA_BIAS = 4.0;

  int nrpa_loc(int tok) const {
    const int M = (int)targets.size();
    if (tok < nrpa_KA) return (int)starts[nrpa_pool[tok]]->id;
    return (int)targets[tok - nrpa_KA]->id;
  }

  double nrpa_score(const vector<int>& tour) const {
    long cost = 0, span = 0, ms = 0;
    int prevloc = -1;
    for (int tok : tour) {
      if (tok < nrpa_KA) {
        if (span > ms) ms = span;
        span = 0; prevloc = (int)starts[nrpa_pool[tok]]->id;
        continue;
      }
      int g = tok - nrpa_KA;
      int dlen = (prevloc < 0) ? BIG : D[g][prevloc];
      if (dlen >= BIG) dlen = BIG;
      cost += dlen; span += dlen; prevloc = (int)targets[g]->id;
    }
    if (span > ms) ms = span;
    return (double)ms + (double)cost / (double)std::max(1, N);
  }


  double nrpa_preset(int node, int tok) const {
    const int M = (int)targets.size();
    if (tok < nrpa_KA) return nrpa_startbias[tok];
    int g = tok - nrpa_KA;
    if (node == nrpa_KA + M) return 0.0;
    int dlen = D[g][nrpa_loc(node)];
    if (dlen >= BIG) dlen = BIG;
    return -NRPA_BIAS * (double)dlen / nrpa_dscale;
  }

  NRPAResult nrpa_rollout(const std::unordered_map<long long, double>& pol) {
    const int M = (int)targets.size(), ROOT = nrpa_KA + M;
    vector<char> usedS(nrpa_KA, 0), usedG(M, 0);
    int goalsLeft = M, node = ROOT;
    bool open = false;
    vector<int> tour; tour.reserve(2 * M + 4);
    vector<int> mv; vector<double> val;
    auto polval = [&](int n, int t) {
      auto it = pol.find((long long)n * (nrpa_KA + M) + t);
      return it != pol.end() ? it->second : nrpa_preset(n, t);
    };
    while (goalsLeft > 0) {
      mv.clear(); val.clear();
      double z = 0;
      for (int s = 0; s < nrpa_KA; ++s) if (!usedS[s]) { double v = std::exp(polval(node, s)); mv.push_back(s); val.push_back(v); z += v; }
      if (open) for (int g = 0; g < M; ++g) if (!usedG[g]) { double v = std::exp(polval(node, nrpa_KA + g)); mv.push_back(nrpa_KA + g); val.push_back(v); z += v; }
      if (mv.empty()) break;
      int pick = (int)mv.size() - 1;
      if (z > 0) { double r = std::uniform_real_distribution<double>(0.0, z)(rng), acc = 0;
        for (size_t i = 0; i < mv.size(); ++i) { acc += val[i]; if (r <= acc) { pick = (int)i; break; } } }
      else pick = (int)(rng() % mv.size());
      int tok = mv[pick];
      tour.push_back(tok);
      if (tok < nrpa_KA) { usedS[tok] = 1; open = true; } else { usedG[tok - nrpa_KA] = 1; --goalsLeft; }
      node = tok;
    }
    return {nrpa_score(tour), tour};
  }


  void nrpa_adapt(std::unordered_map<long long, double>& pol, const vector<int>& tour) {
    const int M = (int)targets.size(), ROOT = nrpa_KA + M;
    const std::unordered_map<long long, double> global = pol;
    auto key = [&](int n, int t) { return (long long)n * (nrpa_KA + M) + t; };
    auto gval = [&](int n, int t) { auto it = global.find(key(n, t)); return it != global.end() ? it->second : nrpa_preset(n, t); };
    vector<char> usedS(nrpa_KA, 0), usedG(M, 0);
    int node = ROOT; bool open = false;
    for (int tok : tour) {
      double lam = (node < nrpa_KA || node == ROOT) ? 1.0 : 1.0 / std::max(1, N);
      double z = 0;
      for (int s = 0; s < nrpa_KA; ++s) if (!usedS[s]) z += std::exp(gval(node, s));
      if (open) for (int g = 0; g < M; ++g) if (!usedG[g]) z += std::exp(gval(node, nrpa_KA + g));
      if (z <= 0) z = 1;
      if (!pol.count(key(node, tok))) pol[key(node, tok)] = nrpa_preset(node, tok);
      pol[key(node, tok)] += lam;
      for (int s = 0; s < nrpa_KA; ++s) if (!usedS[s]) { long long k = key(node, s); if (!pol.count(k)) pol[k] = nrpa_preset(node, s); pol[k] -= lam * std::exp(gval(node, s)) / z; }
      if (open) for (int g = 0; g < M; ++g) if (!usedG[g]) { long long k = key(node, nrpa_KA + g); if (!pol.count(k)) pol[k] = nrpa_preset(node, nrpa_KA + g); pol[k] -= lam * std::exp(gval(node, nrpa_KA + g)) / z; }
      if (tok < nrpa_KA) { usedS[tok] = 1; open = true; } else usedG[tok - nrpa_KA] = 1;
      node = tok;
    }
  }


  NRPAResult nrpa_search(int level, int iterations, std::unordered_map<long long, double> pol, Deadline* dl) {
    if (level == 0) return nrpa_rollout(pol);
    NRPAResult best; best.score = 1e18;
    for (int i = 0; i < iterations; ++i) {
      if (is_expired(dl)) break;
      NRPAResult r = nrpa_search(level - 1, iterations, pol, dl);
      if (r.score < best.score) best = r;
      if (!best.tour.empty()) nrpa_adapt(pol, best.tour);
    }
    return best;
  }


  vector<vector<int>> nrpa_tour_assignment(int level, int iterations, int tl_ms) {
    const int M = (int)targets.size();


    nrpa_pool.resize(N); for (int a = 0; a < N; ++a) nrpa_pool[a] = a;
    nrpa_KA = N;

    long long dsum = 0; int dcnt = 0;
    for (int g = 0; g < M; ++g) {
      int best = BIG;
      for (int a = 0; a < N; ++a) best = std::min(best, D[g][starts[a]->id]);
      if (best < BIG) { dsum += best; ++dcnt; }
    }
    nrpa_dscale = std::max(1.0, dcnt ? (double)dsum / dcnt : 1.0);

    nrpa_startbias.assign(N, 0.0);
    for (int a = 0; a < N; ++a) {
      int sloc = (int)starts[a]->id, best = BIG;
      for (int g = 0; g < M; ++g) best = std::min(best, D[g][sloc]);
      nrpa_startbias[a] = -NRPA_BIAS * (double)best / nrpa_dscale;
    }
    std::unordered_map<long long, double> pol;
    Deadline dl(tl_ms);
    NRPAResult best = nrpa_search(level, iterations, pol, &dl);
    vector<vector<int>> routes(N);
    int agent = -1;
    for (int tok : best.tour) {
      if (tok < nrpa_KA) agent = nrpa_pool[tok];
      else if (agent >= 0) routes[agent].push_back(tok - nrpa_KA);
    }
    return routes;
  }


  std::pair<int, vector<Config>> edelkamp_nrpa_seed(int max_steps, int level = 3,
                                                    int iterations = 12, int tl_ms = 2000) {
    return execute_routes_agenda_swap(nrpa_tour_assignment(level, iterations, tl_ms), max_steps);
  }


  std::pair<int, vector<Config>> prio_plan(int HORIZON, bool greedy_assign = false) {
    if (wide_only) return {-1, {}};
    int M = (int)targets.size();
    long long Vsz = (long long)G->V.size();


    vector<vector<int>> tlist(N);
    if (greedy_assign) {
      for (int ti = 0; ti < M; ++ti) {
        int bi = 0, bd = BIG;
        for (int i = 0; i < N; ++i) { int d = D[ti][starts[i]->id]; if (d < bd) { bd = d; bi = i; } }
        tlist[bi].push_back(ti);
      }
    } else {
      vector<int> owner = fixed_assignment_minmax(G, starts, targets);
      for (int ti = 0; ti < M; ++ti)
        if (owner[ti] >= 0 && owner[ti] < N) tlist[owner[ti]].push_back(ti);
    }
    vector<vector<int>> route(N);
    for (int i = 0; i < N; ++i) {
      vector<int> rem = tlist[i]; Vertex* cur = starts[i];
      while (!rem.empty()) {
        int bi = -1, bd = BIG;
        for (int j = 0; j < (int)rem.size(); ++j) { int d = D[rem[j]][cur->id]; if (d < bd) { bd = d; bi = j; } }
        route[i].push_back(rem[bi]); cur = targets[rem[bi]]; rem.erase(rem.begin() + bi);
      }
    }


    vector<int> fcell(N);
    std::unordered_set<int> finals;
    for (int i = 0; i < N; ++i) {
      fcell[i] = route[i].empty() ? (int)starts[i]->id : (int)targets[route[i].back()]->id;
      finals.insert(fcell[i]);
    }
    vector<int> order(N); for (int i = 0; i < N; ++i) order[i] = i;
    auto tourcost = [&](int i) { int c = 0; Vertex* cur = starts[i]; for (int ti : route[i]) { c += D[ti][cur->id]; cur = targets[ti]; } return c; };
    std::sort(order.begin(), order.end(), [&](int a, int b) { return tourcost(a) > tourcost(b); });
    std::unordered_set<long long> vres, eres;


    std::unordered_set<int> pending;
    for (int i = 0; i < N; ++i) pending.insert((int)starts[i]->id);
    auto vkey = [&](long long v, long long t) { return v * (long long)(HORIZON + 2) + t; };
    auto ekey = [&](long long u, long long v, long long t) { return (u * Vsz + v) * (long long)(HORIZON + 2) + t; };
    vector<vector<Vertex*>> P(N);
    long long budget = 8000000;
    for (int oi = 0; oi < N; ++oi) {
      int i = order[oi];
      pending.erase((int)starts[i]->id);
      vector<Vertex*> path; path.push_back(starts[i]);
      bool ok = true;
      for (int ti : route[i]) {
        Vertex* gv = targets[ti];
        Vertex* sv = path.back(); int t0 = (int)path.size() - 1;
        if (sv == gv) continue;
        std::priority_queue<std::tuple<int, int, int>, vector<std::tuple<int, int, int>>, std::greater<std::tuple<int, int, int>>> pq;
        std::unordered_map<long long, long long> parent;
        std::unordered_set<long long> seen;
        long long s0 = vkey(sv->id, t0); parent[s0] = -1;
        pq.push(std::make_tuple(t0 + D[ti][sv->id], t0, (int)sv->id));
        bool found = false; long long goalstate = -1;
        while (!pq.empty()) {
          std::tuple<int, int, int> top = pq.top(); pq.pop();
          int t = std::get<1>(top), vid = std::get<2>(top);
          long long st = vkey(vid, t);
          if (seen.count(st)) continue;
          seen.insert(st);
          if (--budget < 0) { ok = false; break; }
          if (vid == (int)gv->id) { found = true; goalstate = st; break; }
          if (t + 1 > HORIZON) continue;
          Vertex* vv = G->V[vid];
          long long wk = vkey(vid, t + 1);
          if (!vres.count(wk) && !seen.count(wk)) {
            if (parent.find(wk) == parent.end()) parent[wk] = st;
            pq.push(std::make_tuple((t + 1) + D[ti][vid], t + 1, vid));
          }
          for (Vertex* nv : vv->neighbor) {
            if (pending.count((int)nv->id)) continue;
            if ((int)nv->id != fcell[i] && finals.count((int)nv->id)) continue;
            long long nk = vkey(nv->id, t + 1);
            if (vres.count(nk)) continue;
            if (eres.count(ekey(nv->id, vid, t))) continue;
            if (seen.count(nk)) continue;
            if (parent.find(nk) == parent.end()) parent[nk] = st;
            pq.push(std::make_tuple((t + 1) + D[ti][nv->id], t + 1, (int)nv->id));
          }
        }
        if (!ok || !found) { ok = false; break; }
        vector<Vertex*> seg;
        for (long long st = goalstate; st != -1; st = parent[st]) seg.push_back(G->V[(int)(st / (long long)(HORIZON + 2))]);
        std::reverse(seg.begin(), seg.end());
        for (size_t k = 1; k < seg.size(); ++k) path.push_back(seg[k]);
      }
      if (!ok) return {-1, {}};
      P[i] = path;
      int Ti = (int)path.size() - 1;
      for (int t = 0; t <= Ti; ++t) vres.insert(vkey(path[t]->id, t));
      for (int t = 0; t < Ti; ++t) eres.insert(ekey(path[t]->id, path[t + 1]->id, t));
      for (int t = Ti + 1; t <= HORIZON; ++t) vres.insert(vkey(path[Ti]->id, t));
    }
    int mk = 0; for (int i = 0; i < N; ++i) mk = std::max(mk, (int)P[i].size() - 1);
    vector<Config> out;
    for (int t = 0; t <= mk; ++t) {
      Config C(N);
      for (int i = 0; i < N; ++i) { int Ti = (int)P[i].size() - 1; C[i] = P[i][std::min(t, Ti)]; }
      out.push_back(C);
    }
    return {mk, out};
  }

  std::pair<int, std::string> solve(int time_limit_ms) {
    if (wide_only) return {-1, "wide-mask instance: (Q,S) search requires M <= 64"};
    anytime_events.clear();
    t_exhaust = -1;


    vector<CNode*> cnode_pool;
    vector<LNode*> lnode_pool;
    struct PoolGuard {
      vector<CNode*>& cp;
      vector<LNode*>& lp;
      ~PoolGuard() {
        for (LNode* l : lp) delete l;
        for (CNode* c : cp) delete c;
      }
    } pool_guard{cnode_pool, lnode_pool};
    Deadline deadline(time_limit_ms);
    std::stack<CNode*> OPEN;
    std::unordered_map<Key, CNode*, KeyH> EX;
    CNode* Ngoal = nullptr;

    long best_cost = LONG_MAX;
    if (warm_cost >= 0) { best_cost = warm_cost; t_first = 0; states_first = 0; mk_first = warm_cost; }
    auto considerGoal = [&](CNode* n) {
      if (is_goal(n->C, n->S) && (long)n->g < best_cost) {
        if (warm_cost < 0 && !Ngoal) {
          t_first = deadline.elapsed_ms();
          states_first = (long)EX.size();
          mk_first = (int)n->g;
        }
        Ngoal = n;
        best_cost = (long)n->g;
        anytime_events.push_back({deadline.elapsed_ms(), (int)n->g});
      }
    };
    uint64_t S0 = cover(starts);
    root_lb = (int)hval(starts, S0);
    CNode* Ni = new CNode(starts, S0, nullptr, 0, hval(starts, S0), &lnode_pool);
    cnode_pool.push_back(Ni);
    Ni->order = getOrder(starts, S0);
    OPEN.push(Ni);
    EX[mkkey(starts, S0)] = Ni;
    considerGoal(Ni);
    while (!OPEN.empty() && !is_expired(&deadline)) {
      if (state_cap > 0 && (long)EX.size() > state_cap) break;
      CNode* Nd = OPEN.top();
      if (best_cost <= (long)Nd->f) { OPEN.pop(); continue; }
      if (Nd->tree.empty()) { OPEN.pop(); continue; }
      LNode* L = Nd->tree.front();
      Nd->tree.pop();
      if (L->depth < N) {
        int i = Nd->order[L->depth];
        for (Vertex* u : orderCands(Nd->C[i], Nd->S, i)) {
          LNode* nl = new LNode(L, i, u);
          lnode_pool.push_back(nl);
          Nd->tree.push(nl);
        }
      }
      Config Q;
      if (!gen(Nd, L, Q)) continue;
      if (!valid_joint_move(Nd->C, Q)) continue;
      uint64_t St = Nd->S | cover(Q);
      Key k = mkkey(Q, St);
      auto it = EX.find(k);
      if (it != EX.end()) {
        CNode* Nk = it->second;
        Nd->nbr.push_back(Nk);
        OPEN.push(Nk);
        std::queue<CNode*> Dq;
        Dq.push(Nd);
        while (!Dq.empty()) {
          CNode* Nf = Dq.front();
          Dq.pop();
          for (CNode* Nt : Nf->nbr) {
            uint g = Nf->g + get_edge_cost(Nf->C, Nt->C);
            if (g < Nt->g) {
              Nt->g = g;
              Nt->f = g + Nt->h;
              Nt->parent = Nf;
              Dq.push(Nt);
              considerGoal(Nt);
              if ((long)Nt->f < best_cost) OPEN.push(Nt);
            }
          }
        }
      } else {
        CNode* Nn = new CNode(Q, St, Nd, Nd->g + get_edge_cost(Nd->C, Q), hval(Q, St),
                              &lnode_pool);
        cnode_pool.push_back(Nn);
        Nn->order = getOrder(Q, St);
        Nd->nbr.push_back(Nn);
        OPEN.push(Nn);
        EX[k] = Nn;
        considerGoal(Nn);
      }
    }
    num_states = (long)EX.size();
    t_total = deadline.elapsed_ms();
    if (OPEN.empty()) t_exhaust = t_total;
    path.clear();
    if (Ngoal) {
      for (CNode* n = Ngoal; n != nullptr; n = n->parent) path.push_back(n->C);
      std::reverse(path.begin(), path.end());
      return {(int)Ngoal->g, OPEN.empty() ? "optimal" : "suboptimal"};
    }
    if (warm_cost >= 0) {
      path = warm_path;
      return {warm_cost, OPEN.empty() ? "optimal" : "suboptimal"};
    }
    return {-1, OPEN.empty() ? "unsolvable" : "timeout"};
  }
};


static std::string check_solution(const vector<Config>& path, const Config& starts,
                                  const Config& targets, int claimed_makespan,
                                  const vector<int>& owner = vector<int>()) {
  if (path.empty()) return "empty path";
  if (path.front().size() != starts.size()) return "start arity mismatch";
  for (size_t i = 0; i < starts.size(); ++i)
    if (path.front()[i] != starts[i]) return "path does not start at starts";
  if ((int)path.size() - 1 != claimed_makespan) return "path length != claimed makespan";
  for (size_t t = 0; t + 1 < path.size(); ++t) {
    const Config& a = path[t];
    const Config& b = path[t + 1];
    for (size_t i = 0; i < b.size(); ++i) {
      bool adj = (a[i] == b[i]);
      if (!adj)
        for (Vertex* nb : a[i]->neighbor)
          if (nb == b[i]) { adj = true; break; }
      if (!adj) return "non-adjacent move at step " + std::to_string(t);
    }
    for (size_t i = 0; i < b.size(); ++i)
      for (size_t j = i + 1; j < b.size(); ++j)
        if (b[i] == b[j]) return "vertex conflict at step " + std::to_string(t + 1);
    for (size_t i = 0; i < b.size(); ++i)
      for (size_t j = i + 1; j < b.size(); ++j)
        if (b[i] == a[j] && b[j] == a[i]) return "swap conflict at step " + std::to_string(t + 1);
  }
  std::set<Vertex*> tset(targets.begin(), targets.end());
  std::set<Vertex*> covered;
  if (owner.empty()) {
    for (const Config& c : path)
      for (Vertex* v : c)
        if (tset.count(v)) covered.insert(v);
  } else {
    for (const Config& c : path)
      for (int t = 0; t < (int)targets.size(); ++t) {
        int a = owner[t];
        if (a >= 0 && a < (int)c.size() && c[a] == targets[t]) covered.insert(targets[t]);
      }
  }
  if (covered.size() != tset.size()) return "coverage incomplete";
  return "";
}


static void rec_succ(Graph* G, const vector<uint>& q, int i, vector<uint>& cur,
                     vector<vector<uint>>& out) {
  if (i == (int)q.size()) {
    for (size_t a = 0; a < cur.size(); ++a)
      for (size_t b = a + 1; b < cur.size(); ++b)
        if (cur[a] == cur[b]) return;
    for (size_t a = 0; a < cur.size(); ++a)
      for (size_t b = a + 1; b < cur.size(); ++b)
        if (cur[a] == q[b] && cur[b] == q[a]) return;
    out.push_back(cur);
    return;
  }
  Vertex* v = G->V[q[i]];
  cur[i] = v->id;
  rec_succ(G, q, i + 1, cur, out);
  for (Vertex* u : v->neighbor) {
    cur[i] = u->id;
    rec_succ(G, q, i + 1, cur, out);
  }
}


static int brute_from(Graph* G, const Config& q0, uint64_t S0, const Config& targets,
                      const vector<int>& owner = vector<int>()) {
  vector<int> tbit(G->V.size(), -1);
  for (size_t i = 0; i < targets.size(); ++i) tbit[targets[i]->id] = (int)i;
  vector<uint> target_ids;
  for (Vertex* v : targets) target_ids.push_back(v->id);
  uint64_t all = coverage_allmask(targets.size());
  auto cov = [&](const vector<uint>& q) {
    uint64_t m = 0;
    if (owner.empty()) {
      for (uint id : q) { int b = tbit[id]; if (b >= 0) m |= (1ULL << b); }
    } else {
      for (int t = 0; t < (int)targets.size(); ++t) {
        int a = owner[t];
        if (a >= 0 && a < (int)q.size() && q[a] == target_ids[t]) m |= (1ULL << t);
      }
    }
    return m;
  };
  vector<uint> s0;
  for (Vertex* v : q0) s0.push_back(v->id);
  uint64_t s_init = S0 | cov(s0);
  if (s_init == all) return 0;
  std::unordered_set<Key, KeyH> seen;
  auto key = [&](const vector<uint>& q, uint64_t s) { Key k; k.ids = q; k.S = s; return k; };
  seen.insert(key(s0, s_init));
  std::queue<std::pair<vector<uint>, uint64_t>> fr;
  fr.push({s0, s_init});
  int depth = 0;
  while (!fr.empty()) {
    ++depth;
    int sz = (int)fr.size();
    for (int e = 0; e < sz; ++e) {
      auto [q, s] = fr.front();
      fr.pop();
      vector<vector<uint>> succ;
      vector<uint> cur(q.size());
      rec_succ(G, q, 0, cur, succ);
      for (auto& q2 : succ) {
        uint64_t s2 = s | cov(q2);
        if (s2 == all) return depth;
        Key k = key(q2, s2);
        if (seen.insert(k).second) fr.push({q2, s2});
      }
    }
  }
  return -1;
}

static int brute(Graph* G, const Config& starts, const Config& targets) {
  return brute_from(G, starts, 0ULL, targets);
}

static int brute_labeled(Graph* G, const Config& starts, const Config& targets,
                         const vector<int>& owner) {
  return brute_from(G, starts, 0ULL, targets, owner);
}


static int best_fixed_opt(Graph* G, const Config& starts, const Config& targets, int cap) {
  int N = (int)starts.size(), M = (int)targets.size();
  long total = 1;
  for (int i = 0; i < M; ++i) { total *= N; if (total > cap) return -1; }
  vector<int> owner(M, 0);
  int best = BIG;
  for (long code = 0; code < total; ++code) {
    long c = code;
    for (int t = 0; t < M; ++t) { owner[t] = (int)(c % N); c /= N; }
    int v = brute_labeled(G, starts, targets, owner);
    if (v >= 0 && v < best) best = v;
  }
  return best == BIG ? -1 : best;
}


static int brute_soc(Graph* G, const Config& starts, const Config& targets,
                     const Config& dests) {
  const int N = (int)starts.size(), M = (int)targets.size();
  vector<int> tbit(G->V.size(), -1);
  for (int i = 0; i < M; ++i) tbit[targets[i]->id] = i;
  vector<uint> dest_ids;
  for (Vertex* d : dests) dest_ids.push_back(d->id);
  uint64_t all = coverage_allmask(M);
  auto cov = [&](const vector<uint>& q) {
    uint64_t m = 0;
    for (uint id : q) { int b = tbit[id]; if (b >= 0) m |= (1ULL << b); }
    return m;
  };
  auto edge = [&](const vector<uint>& q1, const vector<uint>& q2) {
    int c = 0;
    for (int i = 0; i < N; ++i)
      if (!(q1[i] == dest_ids[i] && q2[i] == dest_ids[i])) c += 1;
    return c;
  };
  auto goal = [&](const vector<uint>& q, uint64_t s) {
    if (s != all) return false;
    for (int i = 0; i < N; ++i) if (q[i] != dest_ids[i]) return false;
    return true;
  };
  vector<uint> s0;
  for (Vertex* v : starts) s0.push_back(v->id);
  uint64_t S0 = cov(s0);
  std::unordered_map<Key, int, KeyH> dist;
  using PQE = std::pair<int, std::pair<vector<uint>, uint64_t>>;
  std::priority_queue<PQE, vector<PQE>, std::greater<PQE>> pq;
  dist[Key{s0, S0}] = 0;
  pq.push({0, {s0, S0}});
  while (!pq.empty()) {
    auto top = pq.top();
    pq.pop();
    int c = top.first;
    vector<uint> q = top.second.first;
    uint64_t s = top.second.second;
    auto it = dist.find(Key{q, s});
    if (it != dist.end() && c > it->second) continue;
    if (goal(q, s)) return c;
    vector<vector<uint>> succ;
    vector<uint> cur(q.size());
    rec_succ(G, q, 0, cur, succ);
    for (auto& q2 : succ) {
      uint64_t s2 = s | cov(q2);
      int nc = c + edge(q, q2);
      Key k2{q2, s2};
      auto it2 = dist.find(k2);
      if (it2 == dist.end() || nc < it2->second) { dist[k2] = nc; pq.push({nc, {q2, s2}}); }
    }
  }
  return -1;
}


static std::set<vector<uint>> exhaustive_set(Graph* G, const Config& Q) {
  vector<uint> q;
  for (Vertex* v : Q) q.push_back(v->id);
  vector<vector<uint>> succ;
  vector<uint> cur(q.size());
  rec_succ(G, q, 0, cur, succ);
  return std::set<vector<uint>>(succ.begin(), succ.end());
}


static vector<Config> sample_configs(Graph* G, const Config& starts,
                                     const Config& targets, int maxn) {
  vector<int> tbit(G->V.size(), -1);
  for (size_t i = 0; i < targets.size(); ++i) tbit[targets[i]->id] = (int)i;
  auto cov = [&](const vector<uint>& q) {
    uint64_t m = 0;
    for (uint id : q) { int b = tbit[id]; if (b >= 0) m |= (1ULL << b); }
    return m;
  };
  auto toConfig = [&](const vector<uint>& q) {
    Config C;
    for (uint id : q) C.push_back(G->V[id]);
    return C;
  };
  vector<uint> s0;
  for (Vertex* v : starts) s0.push_back(v->id);
  uint64_t S0 = cov(s0);
  std::unordered_set<Key, KeyH> seenQS;
  std::set<vector<uint>> seenQ;
  std::queue<std::pair<vector<uint>, uint64_t>> fr;
  seenQS.insert(Key{s0, S0});
  fr.push({s0, S0});
  vector<Config> out;
  seenQ.insert(s0);
  out.push_back(toConfig(s0));
  while (!fr.empty() && (int)out.size() < maxn) {
    auto [q, s] = fr.front();
    fr.pop();
    vector<vector<uint>> succ;
    vector<uint> cur(q.size());
    rec_succ(G, q, 0, cur, succ);
    for (auto& q2 : succ) {
      uint64_t s2 = s | cov(q2);
      if (seenQS.insert(Key{q2, s2}).second) {
        fr.push({q2, s2});
        if (seenQ.insert(q2).second && (int)out.size() < maxn) out.push_back(toConfig(q2));
      }
    }
  }
  return out;
}


static vector<std::pair<Config, uint64_t>> sample_states(Graph* G, const Config& starts,
                                                         const Config& targets, int maxn) {
  vector<int> tbit(G->V.size(), -1);
  for (size_t i = 0; i < targets.size(); ++i) tbit[targets[i]->id] = (int)i;
  auto cov = [&](const vector<uint>& q) {
    uint64_t m = 0;
    for (uint id : q) { int b = tbit[id]; if (b >= 0) m |= (1ULL << b); }
    return m;
  };
  auto toConfig = [&](const vector<uint>& q) {
    Config C;
    for (uint id : q) C.push_back(G->V[id]);
    return C;
  };
  vector<uint> s0;
  for (Vertex* v : starts) s0.push_back(v->id);
  uint64_t S0 = cov(s0);
  std::unordered_set<Key, KeyH> seen;
  std::queue<std::pair<vector<uint>, uint64_t>> fr;
  seen.insert(Key{s0, S0});
  fr.push({s0, S0});
  vector<std::pair<Config, uint64_t>> out;
  out.push_back({toConfig(s0), S0});
  while (!fr.empty() && (int)out.size() < maxn) {
    auto [q, s] = fr.front();
    fr.pop();
    vector<vector<uint>> succ;
    vector<uint> cur(q.size());
    rec_succ(G, q, 0, cur, succ);
    for (auto& q2 : succ) {
      uint64_t s2 = s | cov(q2);
      if (seen.insert(Key{q2, s2}).second) {
        fr.push({q2, s2});
        if ((int)out.size() < maxn) out.push_back({toConfig(q2), s2});
      }
    }
  }
  return out;
}


static bool admissibility_exhaustive(Graph* G, const Config& starts, const Config& targets,
                                     CovLaCAM& P, const char* mode, int cap,
                                     long& checked, long& viol, int& wh, int& whs) {
  vector<int> tbit(G->V.size(), -1);
  for (size_t i = 0; i < targets.size(); ++i) tbit[targets[i]->id] = (int)i;
  uint64_t all = coverage_allmask(targets.size());
  auto cov = [&](const vector<uint>& q) {
    uint64_t m = 0;
    for (uint id : q) { int b = tbit[id]; if (b >= 0) m |= (1ULL << b); }
    return m;
  };
  std::unordered_map<Key, int, KeyH> id;
  vector<std::pair<vector<uint>, uint64_t>> st;
  vector<vector<int>> adj;
  auto intern = [&](const vector<uint>& q, uint64_t s, bool& isnew) -> int {
    Key k{q, s};
    auto it = id.find(k);
    if (it != id.end()) { isnew = false; return it->second; }
    if ((int)st.size() >= cap) { isnew = false; return -1; }
    int n = (int)st.size();
    id[k] = n;
    st.push_back({q, s});
    adj.push_back({});
    isnew = true;
    return n;
  };
  vector<uint> s0;
  for (Vertex* v : starts) s0.push_back(v->id);
  std::queue<int> bfs;
  bool nw;
  bfs.push(intern(s0, cov(s0), nw));
  while (!bfs.empty()) {
    int u = bfs.front();
    bfs.pop();
    if (st[u].second == all) continue;
    vector<vector<uint>> succ;
    vector<uint> cur(st[u].first.size());
    rec_succ(G, st[u].first, 0, cur, succ);
    for (auto& q2 : succ) {
      int v = intern(q2, st[u].second | cov(q2), nw);
      if (v < 0) return false;
      adj[u].push_back(v);
      if (nw) bfs.push(v);
    }
  }

  vector<vector<int>> radj(st.size());
  for (int u = 0; u < (int)st.size(); ++u)
    for (int v : adj[u]) radj[v].push_back(u);
  vector<int> hstar(st.size(), -1);
  std::queue<int> gq;
  for (int u = 0; u < (int)st.size(); ++u)
    if (st[u].second == all) { hstar[u] = 0; gq.push(u); }
  while (!gq.empty()) {
    int u = gq.front();
    gq.pop();
    for (int p : radj[u]) if (hstar[p] < 0) { hstar[p] = hstar[u] + 1; gq.push(p); }
  }
  P.heuristic = mode;
  checked = viol = 0;
  wh = whs = 0;
  for (int u = 0; u < (int)st.size(); ++u) {
    if (st[u].second == all || hstar[u] < 0) continue;
    Config Q;
    for (uint idd : st[u].first) Q.push_back(G->V[idd]);
    int h = (int)P.hval(Q, st[u].second);
    checked++;
    if (h > hstar[u]) { viol++; if (h - hstar[u] > wh - whs) { wh = h; whs = hstar[u]; } }
  }
  return true;
}


static void make_open_instance(int H, int W, int N, int M, Graph*& G,
                               Config& starts, Config& targets) {
  vector<std::string> rows(H, std::string(W, '.'));
  G = load_graph(rows);
  int Vn = (int)G->V.size();
  starts.clear();
  targets.clear();
  std::set<int> usedS, usedT;
  for (int i = 0; i < N; ++i) { starts.push_back(G->V[i]); usedS.insert(i); }
  int stride = std::max(1, Vn / M);
  for (int idx = Vn - 1; idx >= 0 && (int)targets.size() < M; idx -= stride)
    if (!usedS.count(idx) && usedT.insert(idx).second) targets.push_back(G->V[idx]);
  for (int idx = Vn - 1; idx >= 0 && (int)targets.size() < M; --idx)
    if (!usedS.count(idx) && usedT.insert(idx).second) targets.push_back(G->V[idx]);
}


static void make_dispersed_instance(int H, int W, int N, int M, Graph*& G,
                                    Config& starts, Config& targets) {
  vector<std::string> rows(H, std::string(W, '.'));
  G = load_graph(rows);
  double cy = (H - 1) / 2.0, cx = (W - 1) / 2.0;
  vector<std::pair<double, int>> byd;
  for (int i = 0; i < (int)G->V.size(); ++i) {
    int idx = (int)G->V[i]->index, y = idx / W, x = idx % W;
    byd.push_back({(y - cy) * (y - cy) + (x - cx) * (x - cx), i});
  }
  std::sort(byd.begin(), byd.end());
  starts.clear();
  targets.clear();
  std::set<int> usedS;
  for (int i = 0; i < N; ++i) { starts.push_back(G->V[byd[i].second]); usedS.insert(byd[i].second); }
  for (int i = (int)byd.size() - 1; i >= 0 && (int)targets.size() < M; --i)
    if (!usedS.count(byd[i].second)) targets.push_back(G->V[byd[i].second]);
}

static void run_bench(int seeds = 5, int seed0 = 0) {
  struct B { const char* name; int H, W, N, M; bool dispersed; };
  vector<B> bs = {{"open8", 8, 8, 6, 12, false},
                  {"open10", 10, 10, 8, 20, false},
                  {"open12", 12, 12, 10, 30, false},
                  {"disp14", 14, 14, 4, 7, true},
                  {"disp16", 16, 16, 5, 9, true}};
  const int tl = 2000;


  struct Cfg { const char* tag; bool pibt; const char* heur; bool fixed; bool warm; };
  vector<Cfg> cfgs = {{"C1 greedy/bott    ", false, "bottleneck", false, false},
                      {"C2 PIBT  /bott    ", true, "bottleneck", false, false},
                      {"O5 anon  /max_amst", true, "max_amst", false, false},
                      {"T0 fixed /max_amst", true, "max_amst", true, false},
                      {"WS warm  /max_amst", true, "max_amst", false, true}};
  const int K = (int)cfgs.size();
  printf("=== scaling / anytime: C1/C2/O5 anon vs T0 fixed vs WS warm-start, %dms, mean of %d seeds ===\n", tl, seeds);
  printf("(WS = fixed seed then anonymous (Q,S) refine; 1st = first incumbent; opt = #seeds proved optimal)\n\n");
  for (auto& b : bs) {
    Graph* G;
    Config s, t;
    if (b.dispersed) make_dispersed_instance(b.H, b.W, b.N, b.M, G, s, t);
    else make_open_instance(b.H, b.W, b.N, b.M, G, s, t);
    vector<int> owner = fixed_assignment_minmax(G, s, t);
    vector<double> tf(K, 0), sf(K, 0), mf(K, 0), ms(K, 0), stt(K, 0);
    vector<int> solved(K, 0), opt(K, 0), invalid(K, 0);
    for (int seed = seed0; seed < seed0 + seeds; ++seed) {
      for (int c = 0; c < K; ++c) {
        CovLaCAM P(G, s, t, "coverage", seed);
        P.use_pibt = cfgs[c].pibt;
        P.heuristic = cfgs[c].heur;
        if (cfgs[c].fixed) P.target_owner = owner;
        if (cfgs[c].warm) {
          CovLaCAM Pf(G, s, t, "coverage", seed);
          Pf.use_pibt = true;
          Pf.heuristic = "max_amst";
          Pf.target_owner = owner;
          auto rf = Pf.solve(std::min(tl, 500));
          if (rf.first >= 0) P.set_warm(rf.first, Pf.path);
        }
        auto r = P.solve(tl);
        stt[c] += P.num_states;
        if (r.first >= 0) {
          solved[c]++;
          tf[c] += P.t_first;
          sf[c] += P.states_first;
          mf[c] += P.mk_first;
          ms[c] += r.first;
          if (!check_solution(P.path, s, t, r.first, cfgs[c].fixed ? owner : vector<int>()).empty())
            invalid[c]++;
        }
        if (r.second == "optimal") opt[c]++;
      }
    }
    auto A = [](double x, int n) { return n > 0 ? x / n : -1.0; };
    printf("%-7s N%-2d M%-2d (%dx%d, %d cells)\n", b.name, b.N, b.M, b.H, b.W, b.H * b.W);
    for (int c = 0; c < K; ++c)
      printf("  %s: solved %d/%d | 1st mk=%.1f @ %.1fms (%.0f st) | final mk=%.1f, %.0f st, opt %d/%d | invalid %d\n",
             cfgs[c].tag, solved[c], seeds, A(mf[c], solved[c]), A(tf[c], solved[c]), A(sf[c], solved[c]),
             A(ms[c], solved[c]), stt[c] / seeds, opt[c], seeds, invalid[c]);
    printf("\n");
    delete G;
  }
}


static void run_anytime(int tl_long, int nseeds, int seed0 = 0) {
  (void)tl_long;
  struct B { const char* name; int H, W, N, M; bool disp; };
  vector<B> bs = {
      {"open12", 12, 12, 10, 12, false},
      {"open12b", 12, 12, 8, 16, false},
      {"open14", 14, 14, 10, 18, false},
      {"open16", 16, 16, 12, 20, false},
      {"open16b", 16, 16, 10, 24, false},
      {"open18", 18, 18, 12, 24, false},
      {"disp12", 12, 12, 5, 10, true},
      {"disp14", 14, 14, 6, 12, true},
      {"disp16", 16, 16, 6, 16, true},
      {"disp18", 18, 18, 8, 18, true},
      {"disp20", 20, 20, 8, 20, true},
      {"disp22", 22, 22, 8, 24, true},
  };
  const vector<int> budgets = {1000, 2000, 5000, 10000};
  const long SCAP = 2000000;
  std::ofstream csv("results/coverage_c1/anytime.csv");
  csv << "instance,N,M,seed,seed_mk,seed_ms,lb,root_cert,"
         "mk_1s,cert_1s,mk_2s,cert_2s,mk_5s,cert_5s,mk_10s,cert_10s,states_10s\n";
  for (auto& b : bs) {
    for (int seed = seed0; seed < seed0 + nseeds; ++seed) {

      Graph* Gs; Config ss, ts;
      if (b.disp) make_dispersed_instance(b.H, b.W, b.N, b.M, Gs, ss, ts);
      else make_open_instance(b.H, b.W, b.N, b.M, Gs, ss, ts);
      auto c0 = std::chrono::steady_clock::now();
      CovLaCAM Pr(Gs, ss, ts, "coverage", seed);
      auto rr = Pr.greedy_route_seed(20 * b.H * b.W);
      CovLaCAM Pt(Gs, ss, ts, "coverage", seed);
      auto rt = Pt.searched_route_seed(20 * b.H * b.W);
      int seed_mk = std::min(rr.first, rt.first);
      auto& seedpath = (rr.first <= rt.first) ? rr.second : rt.second;
      double seed_ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - c0).count();
      vector<int> mk(budgets.size(), -1), cert(budgets.size(), 0);
      int lb = -1; long st10 = 0;
      for (size_t bi = 0; bi < budgets.size(); ++bi) {
        CovLaCAM P(Gs, ss, ts, "coverage", seed); P.use_pibt = true; P.heuristic = "max_amst";
        P.state_cap = SCAP;
        if (seed_mk >= 0) P.set_warm(seed_mk, seedpath);
        auto r = P.solve(budgets[bi]);
        mk[bi] = r.first; cert[bi] = (r.second == "optimal") ? 1 : 0;
        if (bi == 0) lb = P.root_lb;
        if (budgets[bi] == 10000) st10 = P.num_states;
      }
      int root_cert = (lb >= 0 && seed_mk == lb) ? 1 : 0;
      csv << b.name << "," << b.N << "," << b.M << "," << seed << "," << seed_mk << ","
          << (long)seed_ms << "," << lb << "," << root_cert << ","
          << mk[0] << "," << cert[0] << "," << mk[1] << "," << cert[1] << ","
          << mk[2] << "," << cert[2] << "," << mk[3] << "," << cert[3] << "," << st10 << "\n";
      csv.flush();
      delete Gs;
    }
    fprintf(stderr, "anytime %s done\n", b.name);
  }
  csv.close();
  printf("wrote results/coverage_c1/anytime.csv\n");
}


static void run_app(int nseeds, int seed0 = 0,
                    const std::string& trace_path = "results/movingai_coverage/app_dispatch_windows.csv") {
  const char* path = "data/movingai-mapf/warehouse-10-20-10-2-1/warehouse-10-20-10-2-1.map";
  Graph* G = new Graph(path);
  if (G->V.empty()) { fprintf(stderr, "app: load fail\n"); return; }
  std::vector<char> vis(G->V.size(), 0);
  std::queue<Vertex*> bq; bq.push(G->V[0]); vis[G->V[0]->id] = 1;
  vector<Vertex*> R;
  while (!bq.empty()) { Vertex* u = bq.front(); bq.pop(); R.push_back(u);
    for (Vertex* w : u->neighbor) if (!vis[w->id]) { vis[w->id] = 1; bq.push(w); } }
  const int N = 30, TOT = 120, NCLUST = 6;
  const int SLA_D = 80;
  const int OPW = 40;

  vector<int> Ws = {5, 10, 15, 20, 30, 40, 60};
  std::ofstream trace(trace_path);
  if (trace) {
    trace << "map,N,total,window,seed,method,epoch,pending_idx,chosen_w,attempted_w,certified,cost\n";
  }
  printf("map,N,total,window,seed,method,nwin,total_mk,throughput,cert_windows,cert_requests,mean_completion,p95_completion,sla_viol_rate,uncert_dispatch_ratio,solver_ms,sla_deadline\n");
  for (int W : Ws) {
    for (int seed = seed0; seed < seed0 + nseeds; ++seed) {
      std::mt19937 rng(seed * 6151 + W * 97 + 13);
      vector<Vertex*> RR = R; std::shuffle(RR.begin(), RR.end(), rng);
      Config starts; std::set<int> used;
      for (int i = 0; i < N && i < (int)RR.size(); ++i) { starts.push_back(RR[i]); used.insert(RR[i]->id); }

      vector<Vertex*> centers;
      for (int c = 0, i = N; c < NCLUST && i < (int)RR.size(); ++c, ++i) centers.push_back(RR[i]);
      vector<Vertex*> pool;
      { std::mt19937 r2(seed * 131 + W); int guard = 0;
        while ((int)pool.size() < TOT && guard++ < TOT * 200) {
          Vertex* ctr = centers[r2() % centers.size()];

          Vertex* v = ctr; int steps = r2() % 6;
          for (int s = 0; s < steps; ++s) if (!v->neighbor.empty()) v = v->neighbor[r2() % v->neighbor.size()];
          if (!used.count(v->id)) { pool.push_back(v); used.insert(v->id); }
        }
        for (Vertex* v : R) {
          if ((int)pool.size() >= TOT) break;
          if (!used.count(v->id)) { pool.push_back(v); used.insert(v->id); }
        } }
      if ((int)pool.size() < TOT) { continue; }


      for (int strat = 0; strat < 4; ++strat) {
        if ((strat == 2 || strat == 3) && W != OPW) continue;
        Config pos = starts; int idx = 0, total_mk = 0, nwin = 0, certw = 0, cert_req = 0; bool fail = false;
        double solver_ms = 0.0;
        vector<int> completion_times;
        while (idx < TOT && !fail) {
          int w = std::min(W, TOT - idx);
          int pending_idx = idx;
          int step_cost = -1;
          bool step_cert = false;
          std::string attempted = std::to_string(w);
          int base_time = total_mk;
          Config served_targets;
          vector<Config> step_path;
          auto solve_t0 = std::chrono::steady_clock::now();
          if (strat == 0) {
            Config wt(pool.begin() + idx, pool.begin() + idx + w);
            CovLaCAM P(G, pos, wt, "coverage", seed);
            P.use_pibt = true; P.heuristic = "max_amst";
            auto sr = P.greedy_route_seed(20 * (int)R.size());
            if (sr.first >= 0) P.set_warm(sr.first, sr.second);
            auto r = P.solve(500);
            if (r.first < 0 || P.path.empty()) { fail = true; break; }
            total_mk += r.first;
            step_cost = r.first;
            step_cert = r.second == "optimal";
            if (step_cert) { certw++; cert_req += w; }
            pos = P.path.back();
            served_targets = wt;
            step_path = P.path;
          } else if (strat == 1) {
            Config wt(pool.begin() + idx, pool.begin() + idx + w);
            CovLaCAM P(G, pos, wt, "coverage", seed);
            P.use_pibt = true; P.heuristic = "max_amst";
            auto r = P.prio_plan(2000);
            if (r.first < 0 || r.second.empty()) { fail = true; break; }
            total_mk += r.first; step_cost = r.first; step_cert = false; pos = r.second.back();
            served_targets = wt;
            step_path = r.second;
          } else {


            bool rush = (strat == 3) && (total_mk > SLA_D / 2);
            struct Trial { int w=-1, cost=-1; bool opt=false; Config end; vector<Config> path; };
            Trial chosen;
            attempted.clear();
            int last_ww = -1;
            std::vector<int> cands = rush ? std::vector<int>{OPW} : std::vector<int>{40, 20, 10, 5};
            for (int cand : cands) {
              int ww = std::min({cand, W, TOT - idx});
              if (ww <= 0) continue;
              if (ww == last_ww) continue;
              last_ww = ww;
              if (!attempted.empty()) attempted += ";";
              attempted += std::to_string(ww);
              Config wt(pool.begin() + idx, pool.begin() + idx + ww);
              CovLaCAM P(G, pos, wt, "coverage", seed);
              P.use_pibt = true; P.heuristic = "max_amst";
              auto sr = P.greedy_route_seed(20 * (int)R.size());
              if (sr.first >= 0) P.set_warm(sr.first, sr.second);
              auto r = P.solve(500);
              if (r.first < 0 || P.path.empty()) continue;
              chosen = {ww, r.first, r.second == "optimal", P.path.back(), P.path};
              if (chosen.opt) break;
            }
            if (chosen.cost < 0) { fail = true; break; }
            w = chosen.w;
            total_mk += chosen.cost; step_cost = chosen.cost; step_cert = chosen.opt;
            if (step_cert) { certw++; cert_req += w; }
            pos = chosen.end;
            served_targets = Config(pool.begin() + idx, pool.begin() + idx + w);
            step_path = chosen.path;
          }
          solver_ms += std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - solve_t0).count();
          const char* step_name = strat == 0 ? "warm-dispatch" : (strat == 1 ? "prio-dispatch" : (strat == 2 ? "warm-adaptive" : "sla-aware"));
          if (trace) {
            trace << "warehouse," << N << "," << TOT << "," << W << "," << seed << ","
                  << step_name << "," << nwin << "," << pending_idx << "," << w << ","
                  << attempted << "," << (step_cert ? 1 : 0) << "," << step_cost << "\n";
          }
          for (Vertex* target : served_targets) {
            int cover_t = step_cost;
            for (int tt = 0; tt < (int)step_path.size(); ++tt) {
              bool hit = false;
              for (Vertex* v : step_path[tt]) if (v == target) { hit = true; break; }
              if (hit) { cover_t = tt; break; }
            }
            completion_times.push_back(base_time + cover_t);
          }
          idx += w; nwin++;
        }
        const char* mname = strat == 0 ? "warm-dispatch" : (strat == 1 ? "prio-dispatch" : (strat == 2 ? "warm-adaptive" : "sla-aware"));
        if (fail) {
          printf("warehouse,%d,%d,%d,%d,%s,%d,-1,0,0,0,0,0,0,0,0,%d\n", N, TOT, W, seed, mname, nwin, SLA_D);
        } else {
          std::sort(completion_times.begin(), completion_times.end());
          double mean_completion = 0.0;
          for (int c : completion_times) mean_completion += c;
          mean_completion /= std::max(1, (int)completion_times.size());
          int p95_idx = std::max(0, (int)((95LL * completion_times.size() + 99) / 100) - 1);
          int p95_completion = completion_times.empty() ? 0 : completion_times[p95_idx];
          int viol = 0; for (int c : completion_times) if (c > SLA_D) viol++;
          double sla_viol = (double)viol / std::max(1, (int)completion_times.size());
          double uncert = (double)(TOT - cert_req) / (double)TOT;
          printf("warehouse,%d,%d,%d,%d,%s,%d,%d,%.3f,%d,%d,%.1f,%d,%.3f,%.3f,%.1f,%d\n", N, TOT, W, seed, mname, nwin,
                 total_mk, (double)TOT / total_mk, certw, cert_req, mean_completion, p95_completion,
                 sla_viol, uncert, solver_ms, SLA_D);
        }
        fflush(stdout);
      }
    }
  }
  delete G;
}


namespace cbsbase {
struct AgentCons {
  std::set<long long> vcon;
  std::set<std::tuple<int, int, int>> econ;
};
static vector<int> low_level(Graph* G, const vector<vector<int>>& D,
                             const Config& targets, Vertex* start,
                             const vector<int>& seq, const AgentCons& C, int Hmax) {
  const long long Vn = (long long)G->V.size();
  const int K = (int)seq.size();
  auto adv = [&](int k, int vid) { while (k < K && (int)targets[seq[k]]->id == vid) ++k; return k; };
  auto kkey = [&](int t, int k, int vid) -> long long { return ((long long)t * (K + 1) + k) * Vn + vid; };
  int k0 = adv(0, (int)start->id);
  if (C.vcon.count(start->id)) return {};
  std::queue<std::tuple<int, int, int>> q;
  std::unordered_map<long long, long long> par;
  q.push({(int)start->id, k0, 0});
  par[kkey(0, k0, (int)start->id)] = -1;
  long long goal = -1;
  while (!q.empty()) {
    auto [vid, k, t] = q.front(); q.pop();
    if (k == K) { goal = kkey(t, k, vid); break; }
    if (t >= Hmax) continue;
    Vertex* cv = G->V[vid];
    for (int ci = -1; ci < (int)cv->neighbor.size(); ++ci) {
      Vertex* w = (ci < 0) ? cv : cv->neighbor[ci];
      int nt = t + 1;
      if (C.vcon.count((long long)nt * Vn + w->id)) continue;
      if (w != cv && C.econ.count({t, vid, (int)w->id})) continue;
      int nk = adv(k, (int)w->id);
      long long kk = kkey(nt, nk, (int)w->id);
      if (par.count(kk)) continue;
      par[kk] = kkey(t, k, vid);
      q.push({(int)w->id, nk, nt});
    }
  }
  if (goal < 0) return {};
  vector<int> rev;
  for (long long key = goal; key != -1;) {
    rev.push_back((int)(key % Vn));
    auto it = par.find(key); key = (it == par.end() ? -1 : it->second);
  }
  std::reverse(rev.begin(), rev.end());
  return rev;
}
static int solve(Graph* G, const Config& starts, const Config& targets, int tl_ms,
                 vector<Config>* out_plan = nullptr) {
  const int N = (int)starts.size(), M = (int)targets.size();
  if (M == 0) {
    if (out_plan) *out_plan = {starts};
    return 0;
  }
  auto D = target_dist(G, targets);
  auto owner = fixed_assignment_minmax(G, starts, targets);
  vector<vector<int>> seq(N);
  {
    vector<vector<int>> grp(N);
    for (int t = 0; t < M; ++t) grp[owner[t]].push_back(t);
    for (int a = 0; a < N; ++a) {
      vector<int> rem = grp[a]; int curid = (int)starts[a]->id;
      while (!rem.empty()) {
        int bi = 0, bd = BIG;
        for (int i = 0; i < (int)rem.size(); ++i) { int d = D[rem[i]][curid]; if (d < bd) { bd = d; bi = i; } }
        seq[a].push_back(rem[bi]); curid = (int)targets[rem[bi]]->id; rem.erase(rem.begin() + bi);
      }
    }
  }
  const int Hmax = 4 * (int)(G->width + G->height) + 4 * M + 20;
  struct Node { vector<AgentCons> cons; vector<vector<int>> paths; int mk; };
  auto plan_all = [&](Node& nd) -> bool {
    nd.paths.assign(N, {});
    for (int a = 0; a < N; ++a) {
      auto p = low_level(G, D, targets, starts[a], seq[a], nd.cons[a], Hmax);
      if (p.empty()) return false;
      nd.paths[a] = p;
    }
    nd.mk = 0; for (int a = 0; a < N; ++a) nd.mk = std::max(nd.mk, (int)nd.paths[a].size() - 1);
    return true;
  };
  Node root; root.cons.assign(N, {});
  if (!plan_all(root)) return -1;
  auto cmp = [](const Node& a, const Node& b) { return a.mk > b.mk; };
  std::priority_queue<Node, vector<Node>, decltype(cmp)> open(cmp);
  open.push(root);
  auto t0 = std::chrono::steady_clock::now();
  auto loc = [](const vector<int>& p, int t) { return p[std::min(t, (int)p.size() - 1)]; };
  long nodes = 0;
  while (!open.empty()) {
    if (std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count() > tl_ms) return -1;
    Node cur = open.top(); open.pop(); ++nodes;
    int mk = cur.mk, ca = -1, cb = -1, cv = -1, cu = -1, cw = -1, ct = -1; bool edge = false, found = false;
    for (int t = 0; t <= mk && !found; ++t)
      for (int a = 0; a < N && !found; ++a)
        for (int b = a + 1; b < N && !found; ++b) {
          int la = loc(cur.paths[a], t), lb = loc(cur.paths[b], t);
          if (la == lb) { ca = a; cb = b; cv = la; ct = t; edge = false; found = true; }
          else if (t < mk) {
            int la2 = loc(cur.paths[a], t + 1), lb2 = loc(cur.paths[b], t + 1);
            if (la == lb2 && lb == la2) { ca = a; cb = b; cu = la; cw = lb; ct = t; edge = true; found = true; }
          }
        }
    if (!found) {
      if (out_plan) {
        out_plan->assign(mk + 1, Config(N, nullptr));
        for (int t = 0; t <= mk; ++t)
          for (int a = 0; a < N; ++a)
            (*out_plan)[t][a] = G->V[loc(cur.paths[a], t)];
      }
      return mk;
    }
    int compa = (int)cur.paths[ca].size() - 1, compb = (int)cur.paths[cb].size() - 1;
    auto branch = [&](int ag, bool vtx) {
      Node ch = cur;
      if (vtx) ch.cons[ag].vcon.insert((long long)ct * (long long)G->V.size() + cv);
      else { if (ag == ca) ch.cons[ag].econ.insert({ct, cu, cw}); else ch.cons[ag].econ.insert({ct, cw, cu}); }
      auto p = low_level(G, D, targets, starts[ag], seq[ag], ch.cons[ag], Hmax);
      if (p.empty()) return;
      ch.paths[ag] = p; ch.mk = 0;
      for (int a = 0; a < N; ++a) ch.mk = std::max(ch.mk, (int)ch.paths[a].size() - 1);
      open.push(ch);
    };
    if (!edge) {
      bool aPark = ct >= compa, bPark = ct >= compb;
      if (aPark && !bPark) branch(cb, true);
      else if (bPark && !aPark) branch(ca, true);
      else { branch(ca, true); branch(cb, true); }
    } else { branch(ca, false); branch(cb, false); }
    if (nodes > 200000) return -1;
  }
  return -1;
}
}

static void run_cbs() {
  std::vector<Inst> A = {
      {"open3x3", {"...", "...", "..."}, {{0, 0}, {2, 2}}, {{0, 2}, {2, 0}, {1, 1}}, 4},
      {"open4x4", {"....", "....", "....", "...."}, {{0, 0}, {3, 3}}, {{0, 3}, {3, 0}, {1, 1}, {2, 2}}, 5},
      {"open3x4", {"....", "....", "...."}, {{0, 0}, {2, 0}, {1, 3}}, {{0, 3}, {2, 3}, {0, 1}, {2, 1}, {1, 1}}, 3},
      {"obst3x4", {"....", ".@..", "...."}, {{0, 0}, {2, 3}}, {{0, 3}, {2, 0}, {1, 2}}, 4},
      {"assignTrap4", {"....", "....", "....", "...."}, {{0, 0}, {2, 1}}, {{1, 3}, {1, 1}, {0, 3}, {3, 0}}, 4},
  };
  std::ofstream csv("results/coverage_c1/cbs_baseline.csv");
  csv << "instance,N,M,anon_opt,cbs_makespan,gap_pct\n";
  for (auto& I : A) {
    Graph* G = load_graph(I.rows);
    Config s = make_config(G, I.starts), t = make_config(G, I.targets);
    int anon = brute(G, s, t);
    int cbs = cbsbase::solve(G, s, t, 10000);
    int gp = (cbs >= 0 && anon > 0) ? (100 * (cbs - anon) / anon) : -1;
    std::string cbss = (cbs < 0) ? "TO" : std::to_string(cbs);
    std::string gps = (cbs < 0) ? "TO" : std::to_string(gp);
    csv << I.name << "," << s.size() << "," << t.size() << "," << anon << "," << cbss << "," << gps << "\n";
    printf("%-12s N%zu M%zu  anon_opt=%d  assign->CBS=%s  gap=%s%%\n",
           I.name.c_str(), s.size(), t.size(), anon, cbss.c_str(), gps.c_str());
    delete G;
  }
  csv.close();
  printf("wrote results/coverage_c1/cbs_baseline.csv\n");
}


static void run_cbs_fleet(int tl, int nseeds, int seed0 = 0) {
  vector<const char*> maps = {
      "data/movingai-mapf/room-64-64-8/room-64-64-8.map",
      "data/movingai-mapf/warehouse-10-20-10-2-1/warehouse-10-20-10-2-1.map",
      "data/movingai-mapf/random-64-64-20/random-64-64-20.map",
      "data/movingai-mapf/den520d/den520d.map",
  };
  vector<int> Ns = {50, 100, 150, 200};
  vector<int> Ms = {20, 40, 60};
  std::ofstream csv("results/movingai_coverage/cbs_fleet.csv");
  csv << "map,N,M,seed,solved,makespan,ms\n";
  for (const char* path : maps) {
    Graph* G = new Graph(path);
    if (G->V.empty()) { fprintf(stderr, "load fail %s\n", path); continue; }
    std::vector<char> vis(G->V.size(), 0);
    std::queue<Vertex*> bq; bq.push(G->V[0]); vis[G->V[0]->id] = 1;
    vector<Vertex*> R;
    while (!bq.empty()) { Vertex* u = bq.front(); bq.pop(); R.push_back(u);
      for (Vertex* w : u->neighbor) if (!vis[w->id]) { vis[w->id] = 1; bq.push(w); } }
    const char* mn = strrchr(path, '/') ? strrchr(path, '/') + 1 : path;
    for (int N : Ns) for (int M : Ms) {
      if ((int)R.size() < N + M) continue;
      for (int seed = seed0; seed < seed0 + nseeds; ++seed) {
        vector<Vertex*> RR = R;
        std::mt19937 rng(seed * 7919 + N * 131 + M);
        std::shuffle(RR.begin(), RR.end(), rng);
        Config s, t; std::set<int> used;
        for (int i = 0; i < N; ++i) { s.push_back(RR[i]); used.insert(RR[i]->id); }
        for (int i = N; (int)t.size() < M && i < (int)RR.size(); ++i)
          if (!used.count(RR[i]->id)) { t.push_back(RR[i]); used.insert(RR[i]->id); }
        auto c0 = std::chrono::steady_clock::now();
        int mk = cbsbase::solve(G, s, t, tl);
        double ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - c0).count();
        csv << mn << "," << N << "," << M << "," << seed << "," << (mk >= 0 ? 1 : 0) << ","
            << (mk >= 0 ? std::to_string(mk) : std::string("NA")) << "," << (long)ms << "\n";
        csv.flush();
      }
    }
    delete G;
    fprintf(stderr, "cbs-fleet %s done\n", mn);
  }
  csv.close();
  printf("wrote results/movingai_coverage/cbs_fleet.csv\n");
}


static void run_boundterms(int nseeds, int seed0 = 0) {
  vector<const char*> maps = {
      "data/movingai-mapf/room-64-64-8/room-64-64-8.map",
      "data/movingai-mapf/warehouse-10-20-10-2-1/warehouse-10-20-10-2-1.map",
      "data/movingai-mapf/random-64-64-20/random-64-64-20.map",
      "data/movingai-mapf/den520d/den520d.map",
  };
  vector<int> Ns = {50, 100, 150, 200};
  vector<int> Ms = {20, 40, 60};
  std::ofstream csv("results/movingai_coverage/bound_terms.csv");
  csv << "map,N,M,seed,U,hb,pack,amst,maxb,certified\n";
  for (const char* path : maps) {
    Graph* G = new Graph(path);
    if (G->V.empty()) { fprintf(stderr, "load fail %s\n", path); continue; }
    std::vector<char> vis(G->V.size(), 0);
    std::queue<Vertex*> bq; bq.push(G->V[0]); vis[G->V[0]->id] = 1;
    vector<Vertex*> R;
    while (!bq.empty()) { Vertex* u = bq.front(); bq.pop(); R.push_back(u);
      for (Vertex* w : u->neighbor) if (!vis[w->id]) { vis[w->id] = 1; bq.push(w); } }
    const char* mn = strrchr(path, '/') ? strrchr(path, '/') + 1 : path;
    for (int N : Ns) for (int M : Ms) {
      if ((int)R.size() < N + M) continue;
      for (int seed = seed0; seed < seed0 + nseeds; ++seed) {
        vector<Vertex*> RR = R;
        std::mt19937 rng(seed * 7919 + N * 131 + M);
        std::shuffle(RR.begin(), RR.end(), rng);
        Config s, t; std::set<int> used;
        for (int i = 0; i < N; ++i) { s.push_back(RR[i]); used.insert(RR[i]->id); }
        for (int i = N; (int)t.size() < M && i < (int)RR.size(); ++i)
          if (!used.count(RR[i]->id)) { t.push_back(RR[i]); used.insert(RR[i]->id); }
        CovLaCAM P(G, s, t, "coverage", seed);
        int mks = 20 * (int)R.size();


        int u_route = P.greedy_route_seed(mks).first;
        int u_tour = P.searched_route_seed(mks).first;
        int U = -1;
        if (u_route >= 0) U = u_route;
        if (u_tour >= 0 && (U < 0 || u_tour < U)) U = u_tour;
        uint64_t S0 = P.cover(s);
        int hb = P.h_bottleneck(s, S0), pk = P.h_pack(S0), am = P.h_amst(s, S0);
        int mx = std::max({hb, pk, am});
        int cert = (U >= 0 && mx == U) ? 1 : 0;
        csv << mn << "," << N << "," << M << "," << seed << "," << U << ","
            << hb << "," << pk << "," << am << "," << mx << "," << cert << "\n";
        csv.flush();
      }
    }
    delete G;
    fprintf(stderr, "bound-terms %s done\n", mn);
  }
  csv.close();
  printf("wrote results/movingai_coverage/bound_terms.csv\n");
}


static void run_nrpatest() {
  struct B { const char* name; int H, W, N, M; bool disp; bool brute_ok; };
  vector<B> bs = {

      {"k=m", 5, 5, 3, 3, false, true},
      {"k=m", 6, 6, 3, 3, false, true},
      {"m>k", 5, 5, 3, 5, false, true},
      {"m>k", 6, 6, 3, 6, false, true},
      {"m>k", 6, 6, 2, 6, false, true},
      {"m>k", 6, 6, 3, 6, true, true},

      {"m>k", 16, 16, 6, 18, false, false},
      {"m>k", 16, 16, 8, 24, false, false},
      {"m>k", 20, 20, 10, 30, false, false},
      {"m>k", 24, 24, 10, 40, false, false},
      {"m>k", 20, 20, 8, 32, true, false},
  };
  printf("regime,N,M,seed,brute_opt,nrpa_mk,seed_mk,nrpa_gap,seed_gap\n");
  for (auto& b : bs) for (int seed = 0; seed < 5; ++seed) {
    Graph* G; Config s, t;
    if (b.disp) make_dispersed_instance(b.H, b.W, b.N, b.M, G, s, t);
    else make_open_instance(b.H, b.W, b.N, b.M, G, s, t);
    int opt = b.brute_ok ? brute(G, s, t) : -1;
    CovLaCAM Pn(G, s, t, "coverage", seed);
    auto rn = Pn.edelkamp_nrpa_seed(20 * b.H * b.W, 3, 20, 2000);
    CovLaCAM Ps(G, s, t, "coverage", seed);
    auto rs = Ps.searched_route_seed(20 * b.H * b.W);

    int ref = opt > 0 ? opt : rs.first;
    double ng = ref > 0 ? 100.0 * (rn.first - ref) / ref : 0;
    double sg = (opt > 0 && rs.first > 0) ? 100.0 * (rs.first - opt) / opt : 0;
    printf("%s,%d,%d,%d,%d,%d,%d,%.0f,%.0f\n", b.name, b.N, b.M, seed, opt, rn.first, rs.first, ng, sg);
    fflush(stdout);
    delete G;
  }
}


static void run_nrpabudget() {
  printf("N,M,seed,seed_mk,nrpa_2s,nrpa_10s,nrpa_30s\n");
  for (int seed = 0; seed < 3; ++seed) {
    Graph* G; Config s, t;
    make_open_instance(20, 20, 10, 30, G, s, t);
    CovLaCAM Ps(G, s, t, "coverage", seed);
    int smk = Ps.searched_route_seed(20 * 400).first;
    CovLaCAM Pa(G, s, t, "coverage", seed); int a2 = Pa.edelkamp_nrpa_seed(20 * 400, 3, 30, 2000).first;
    CovLaCAM Pb(G, s, t, "coverage", seed); int b10 = Pb.edelkamp_nrpa_seed(20 * 400, 4, 30, 10000).first;
    CovLaCAM Pc(G, s, t, "coverage", seed); int c30 = Pc.edelkamp_nrpa_seed(20 * 400, 5, 30, 30000).first;
    printf("10,30,%d,%d,%d,%d,%d\n", seed, smk, a2, b10, c30);
    fflush(stdout);
    delete G;
  }
}

static void run_ablation(int seeds = 5) {
  std::vector<Inst> A = {
      {"open4x4", {"....", "....", "....", "...."}, {{0, 0}, {3, 3}}, {{0, 3}, {3, 0}, {1, 1}, {2, 2}}, 5},
      {"open3x4", {"....", "....", "...."}, {{0, 0}, {2, 0}, {1, 3}}, {{0, 3}, {2, 3}, {0, 1}, {2, 1}, {1, 1}}, 3},
      {"obst3x4", {"....", ".@..", "...."}, {{0, 0}, {2, 3}}, {{0, 3}, {2, 0}, {1, 2}}, 4},
      {"assignTrap4", {"....", "....", "....", "...."}, {{0, 0}, {2, 1}}, {{1, 3}, {1, 1}, {0, 3}, {3, 0}}, 4},
  };
  std::ofstream csv("results/coverage_c1/ablation.csv");
  csv << "instance,axis,variant,mean_states,makespan,brute,optimal\n";
  const char* bounds[] = {"bottleneck", "max_pack", "max_amst_nd", "max_amst"};
  const char* ords[] = {"pibt", "static"};
  for (auto& I : A) {
    Graph* G = load_graph(I.rows);
    Config s = make_config(G, I.starts), t = make_config(G, I.targets);
    int bf = brute(G, s, t);
    for (const char* h : bounds) {
      long st = 0; int mk = -1; bool opt = true;
      for (int sd = 0; sd < seeds; ++sd) {
        CovLaCAM P(G, s, t, "coverage", sd); P.use_pibt = true; P.heuristic = h;
        auto r = P.solve(15000);
        if (r.first != bf || r.second != "optimal" || !check_solution(P.path, s, t, r.first).empty()) opt = false;
        mk = r.first; st += P.num_states;
      }
      csv << I.name << ",bound," << h << "," << (double)st / seeds << "," << mk << "," << bf << "," << (opt ? 1 : 0) << "\n";
    }
    for (const char* o : ords) {
      long st = 0; int mk = -1; bool opt = true;
      for (int sd = 0; sd < seeds; ++sd) {
        CovLaCAM P(G, s, t, "coverage", sd); P.use_pibt = true; P.heuristic = "max_amst";
        P.ordering = (std::string(o) == "static") ? "static" : "";
        auto r = P.solve(15000);
        if (r.first != bf || r.second != "optimal" || !check_solution(P.path, s, t, r.first).empty()) opt = false;
        mk = r.first; st += P.num_states;
      }
      csv << I.name << ",order," << o << "," << (double)st / seeds << "," << mk << "," << bf << "," << (opt ? 1 : 0) << "\n";
    }
    delete G;
    printf("ablation %-12s brute=%d done\n", I.name.c_str(), bf);
  }
  csv.close();
  printf("wrote results/coverage_c1/ablation.csv\n");
}

static void run_movingai_bench(int tl, int nseeds, int seed0 = 0, bool edel_only = false) {
  vector<const char*> maps = {
      "data/movingai-mapf/room-64-64-8/room-64-64-8.map",
      "data/movingai-mapf/warehouse-10-20-10-2-1/warehouse-10-20-10-2-1.map",
      "data/movingai-mapf/random-64-64-20/random-64-64-20.map",
      "data/movingai-mapf/den520d/den520d.map",
  };


  vector<int> Ns = {50, 100, 150, 200};
  vector<int> Ms = {20, 40, 60};
  vector<std::pair<int, int>> nm;
  for (int N : Ns) for (int M : Ms) nm.push_back({N, M});
  const int PURE_MAX_N = 50;
  printf("map,N,M,seed,method,solved,cost,opt,states,ms,valid,lb\n");
  for (const char* path : maps) {
    Graph* G = new Graph(path);
    if (G->V.empty()) { fprintf(stderr, "load fail %s\n", path); continue; }
    std::vector<char> vis(G->V.size(), 0);
    std::queue<Vertex*> bq;
    bq.push(G->V[0]);
    vis[G->V[0]->id] = 1;
    vector<Vertex*> R;
    while (!bq.empty()) {
      Vertex* u = bq.front();
      bq.pop();
      R.push_back(u);
      for (Vertex* w : u->neighbor) if (!vis[w->id]) { vis[w->id] = 1; bq.push(w); }
    }
    const char* mn = strrchr(path, '/') ? strrchr(path, '/') + 1 : path;
    for (auto nmp : nm) {
      int N = nmp.first, M = nmp.second;
      if ((int)R.size() < N + M) continue;
      for (int seed = seed0; seed < seed0 + nseeds; ++seed) {
        vector<Vertex*> RR = R;
        std::mt19937 rng(seed * 7919 + N * 131 + M);
        std::shuffle(RR.begin(), RR.end(), rng);
        Config s, t;
        std::set<int> used;
        for (int i = 0; i < N; ++i) { s.push_back(RR[i]); used.insert(RR[i]->id); }
        for (int i = N; (int)t.size() < M && i < (int)RR.size(); ++i)
          if (!used.count(RR[i]->id)) { t.push_back(RR[i]); used.insert(RR[i]->id); }

        CovLaCAM Ps(G, s, t, "coverage", seed);
        Ps.use_pibt = true; Ps.heuristic = "max_amst";
        auto c0 = std::chrono::steady_clock::now();
        auto seedr = Ps.greedy_route_seed(20 * (int)R.size());
        double sms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - c0).count();
        int sv = (seedr.first >= 0 && check_solution(seedr.second, s, t, seedr.first).empty()) ? 1 : 0;
        printf("%s,%d,%d,%d,route,%d,%d,0,0,%.1f,%d,%d\n", mn, N, M, seed, seedr.first >= 0, seedr.first, sms, sv, Ps.root_lb);

        CovLaCAM Pt(G, s, t, "coverage", seed);
        auto ct = std::chrono::steady_clock::now();
        auto rt = Pt.searched_route_seed(20 * (int)R.size());
        double tms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - ct).count();
        int tv = (rt.first >= 0 && check_solution(rt.second, s, t, rt.first).empty()) ? 1 : 0;
        printf("%s,%d,%d,%d,tour,%d,%d,0,0,%.1f,%d,%d\n", mn, N, M, seed, rt.first >= 0, rt.first, tms, tv, Pt.root_lb);
        if (edel_only) {


          CovLaCAM Pe(G, s, t, "coverage", seed);
          auto ce = std::chrono::steady_clock::now();
          auto re = Pe.edelkamp_nrpa_seed(20 * (int)R.size(), 3, 12, 2000);
          double ems = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - ce).count();
          int ev = (re.first >= 0 && check_solution(re.second, s, t, re.first).empty()) ? 1 : 0;
          printf("%s,%d,%d,%d,edel,%d,%d,0,0,%.1f,%d,%d\n", mn, N, M, seed, re.first >= 0, re.first, ems, ev, Pe.root_lb);
          fflush(stdout);
          continue;
        }

        CovLaCAM Pb(G, s, t, "coverage", seed);
        auto cb = std::chrono::steady_clock::now();
        auto rb = Pb.prio_plan(2000);
        double bms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - cb).count();
        int bv = (rb.first >= 0 && check_solution(rb.second, s, t, rb.first).empty()) ? 1 : 0;
        printf("%s,%d,%d,%d,prio,%d,%d,0,0,%.1f,%d,%d\n", mn, N, M, seed, rb.first >= 0, rb.first, bms, bv, Pb.root_lb);

        CovLaCAM Pg(G, s, t, "coverage", seed);
        auto cg = std::chrono::steady_clock::now();
        auto rg = Pg.prio_plan(2000, true);
        double gms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - cg).count();
        int gv = (rg.first >= 0 && check_solution(rg.second, s, t, rg.first).empty()) ? 1 : 0;
        printf("%s,%d,%d,%d,priog,%d,%d,0,0,%.1f,%d,%d\n", mn, N, M, seed, rg.first >= 0, rg.first, gms, gv, Pg.root_lb);

        if (N <= PURE_MAX_N) {
          CovLaCAM Pp(G, s, t, "coverage", seed);
          Pp.use_pibt = true; Pp.heuristic = "max_amst";
          auto rp = Pp.solve(tl);
          int pv = (rp.first >= 0 && check_solution(Pp.path, s, t, rp.first).empty()) ? 1 : 0;
          printf("%s,%d,%d,%d,pure,%d,%d,%d,%ld,%.1f,%d,%d\n", mn, N, M, seed, rp.first >= 0, rp.first,
                 rp.second == "optimal" ? 1 : 0, Pp.num_states, Pp.t_total, pv, Pp.root_lb);
        }

        CovLaCAM Pw(G, s, t, "coverage", seed);
        Pw.use_pibt = true; Pw.heuristic = "max_amst";
        bool warm_seeded = false;
        if (tv && (!sv || rt.first < seedr.first)) warm_seeded = Pw.set_warm(rt.first, rt.second);
        else if (sv) warm_seeded = Pw.set_warm(seedr.first, seedr.second);
        (void)warm_seeded;
        auto rw = Pw.solve(tl);
        int wv = (rw.first >= 0 && check_solution(Pw.path, s, t, rw.first).empty()) ? 1 : 0;
        printf("%s,%d,%d,%d,warm,%d,%d,%d,%ld,%.1f,%d,%d\n", mn, N, M, seed, rw.first >= 0, rw.first,
               rw.second == "optimal" ? 1 : 0, Pw.num_states, Pw.t_total, wv, Pw.root_lb);
        fflush(stdout);
      }
    }
    delete G;
  }
}


static uint64_t pg_mix(uint64_t x) {
  x += 0x9e3779b97f4a7c15ULL;
  x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
  x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
  return x ^ (x >> 31);
}
static uint64_t pg_key(uint64_t master, uint64_t tag, uint64_t a = 0, uint64_t b = 0) {
  return pg_mix(master ^ pg_mix(tag ^ pg_mix(a ^ pg_mix(b))));
}

struct PilotMapInfo {
  const char* key;
  const char* path;
  int diameter;
  int K[6];
};
static const int PG_LADDER[6] = {4, 6, 8, 12, 16, 20};
static const PilotMapInfo PG_MAPS[4] = {
    {"room", "data/movingai-mapf/room-64-64-8/room-64-64-8.map", 158,
     {39, 69, 117, 226, 358, 501}},
    {"warehouse", "data/movingai-mapf/warehouse-10-20-10-2-1/warehouse-10-20-10-2-1.map",
     218, {41, 85, 145, 313, 520, 739}},
    {"random", "data/movingai-mapf/random-64-64-20/random-64-64-20.map", 126,
     {41, 79, 129, 264, 446, 675}},
    {"den520d", "data/movingai-mapf/den520d/den520d.map", 452,
     {41, 85, 145, 313, 545, 841}},
};
static int pg_cluster_count(int level) {
  switch (level) {
    case 1: return 1;
    case 2: return 2;
    case 3: return 4;
    case 4: return 8;
  }
  return 0;
}


static int pg_r_eff(const PilotMapInfo& mi, int level, int M) {
  int c = pg_cluster_count(level);
  if (c == 0) return 0;
  for (int i = 0; i < 6; ++i)
    if ((long)c * mi.K[i] >= 2L * M) return PG_LADDER[i];
  return -1;
}

static vector<Vertex*> pg_largest_component(Graph* G) {
  size_t n = G->V.size();
  std::vector<char> vis(n, 0);
  vector<Vertex*> best;
  for (size_t s = 0; s < n; ++s) {
    if (vis[G->V[s]->id]) continue;
    vector<Vertex*> comp;
    std::queue<Vertex*> q;
    q.push(G->V[s]);
    vis[G->V[s]->id] = 1;
    while (!q.empty()) {
      Vertex* u = q.front();
      q.pop();
      comp.push_back(u);
      for (Vertex* w : u->neighbor)
        if (!vis[w->id]) { vis[w->id] = 1; q.push(w); }
    }
    if (comp.size() > best.size()) best = std::move(comp);
  }
  return best;
}

static vector<Vertex*> pg_ball(Graph* G, Vertex* c, int r) {
  std::vector<int> dist(G->V.size(), -1);
  vector<Vertex*> ball;
  std::queue<Vertex*> q;
  q.push(c);
  dist[c->id] = 0;
  while (!q.empty()) {
    Vertex* u = q.front();
    q.pop();
    ball.push_back(u);
    if (dist[u->id] == r) continue;
    for (Vertex* w : u->neighbor)
      if (dist[w->id] == -1) { dist[w->id] = dist[u->id] + 1; q.push(w); }
  }
  return ball;
}

struct PilotInstance {
  Config starts, targets;
  vector<Vertex*> centers;
  vector<vector<Vertex*>> cluster_targets;
  int c = 0, r = 0, backtracks = 0;
  double realized_disp = -1.0;
};

static bool pilot_generate(Graph* G, const vector<Vertex*>& R, uint64_t master,
                           int level, int N, int M, int r, PilotInstance& out) {
  const int c = pg_cluster_count(level);
  out = PilotInstance{};
  out.c = c;
  out.r = r;
  std::set<int> taken;
  if (c == 0) {
    if ((int)R.size() < M + N) return false;
    vector<Vertex*> pool = R;
    std::mt19937 tr((uint32_t)pg_key(master, 'T'));
    std::shuffle(pool.begin(), pool.end(), tr);
    out.targets.assign(pool.begin(), pool.begin() + M);
    for (Vertex* v : out.targets) taken.insert(v->id);
  } else {
    vector<int> quota(c);
    for (int i = 0; i < c; ++i) quota[i] = M / c + (i < M % c ? 1 : 0);
    vector<Vertex*> P = R;
    std::mt19937 pr((uint32_t)pg_key(master, 'P'));
    std::shuffle(P.begin(), P.end(), pr);
    struct Lvl {
      vector<Vertex*> order;
      size_t next = 0;
      Vertex* center = nullptr;
      vector<Vertex*> assigned;
    };
    vector<Lvl> lv(c);
    auto build_order = [&](int i) {
      lv[i] = Lvl{};
      if (i == 0) {
        lv[i].order = P;
        return;
      }
      std::vector<int> dmin(G->V.size(), -1);
      std::queue<Vertex*> q;
      for (int j = 0; j < i; ++j) {
        q.push(lv[j].center);
        dmin[lv[j].center->id] = 0;
      }
      while (!q.empty()) {
        Vertex* u = q.front();
        q.pop();
        for (Vertex* w : u->neighbor)
          if (dmin[w->id] == -1) { dmin[w->id] = dmin[u->id] + 1; q.push(w); }
      }
      vector<Vertex*> ord = P;
      std::stable_sort(ord.begin(), ord.end(), [&](Vertex* a, Vertex* b) {
        return dmin[a->id] > dmin[b->id];
      });
      lv[i].order = std::move(ord);
    };
    int i = 0;
    build_order(0);
    while (i < c) {
      Lvl& L = lv[i];
      bool placed = false;
      while (L.next < L.order.size()) {
        Vertex* cand = L.order[L.next++];
        vector<Vertex*> ball = pg_ball(G, cand, r);
        vector<Vertex*> res;
        for (Vertex* u : ball)
          if (!taken.count(u->id)) res.push_back(u);
        if ((int)res.size() < quota[i]) continue;

        std::mt19937 tr((uint32_t)pg_key(master, 'T', (uint64_t)i, (uint64_t)cand->id));
        std::shuffle(res.begin(), res.end(), tr);
        L.center = cand;
        L.assigned.assign(res.begin(), res.begin() + quota[i]);
        for (Vertex* u : L.assigned) taken.insert(u->id);
        placed = true;
        break;
      }
      if (placed) {
        ++i;
        if (i < c) build_order(i);
      } else {
        if (i == 0) return false;
        --i;
        out.backtracks++;
        for (Vertex* u : lv[i].assigned) taken.erase(u->id);
        lv[i].assigned.clear();
        lv[i].center = nullptr;
      }
    }
    for (int j = 0; j < c; ++j) {
      out.centers.push_back(lv[j].center);
      out.cluster_targets.push_back(lv[j].assigned);
      for (Vertex* u : lv[j].assigned) out.targets.push_back(u);
    }
  }
  vector<Vertex*> pool;
  for (Vertex* v : R)
    if (!taken.count(v->id)) pool.push_back(v);
  if ((int)pool.size() < N) return false;
  std::mt19937 sr((uint32_t)pg_key(master, 'S'));
  std::shuffle(pool.begin(), pool.end(), sr);
  out.starts.assign(pool.begin(), pool.begin() + N);
  return true;
}


static std::string pg_fingerprint(const PilotInstance& inst) {
  uint64_t h = 0xcbf29ce484222325ULL;
  auto mix = [&](uint64_t v) { h ^= v; h *= 0x100000001b3ULL; };
  for (Vertex* v : inst.starts) mix((uint64_t)v->id + 1);
  mix(0xFFFFFFFFULL);
  for (Vertex* v : inst.targets) mix((uint64_t)v->id + 1);
  char buf[17];
  snprintf(buf, sizeof buf, "%016llx", (unsigned long long)h);
  return std::string(buf);
}

static double pg_realized_disp(Graph* G, const Config& targets, int diameter) {
  auto D = target_dist(G, targets);
  const int M = (int)targets.size();
  if (M < 2 || diameter <= 0) return 0.0;
  double sum = 0.0;
  long cnt = 0;
  for (int i = 0; i < M; ++i)
    for (int j = i + 1; j < M; ++j) { sum += D[i][targets[j]->id]; cnt++; }
  return (sum / (double)cnt) / (double)diameter;
}


static int run_gen_preflight(int nseeds) {
  struct Cell { const char* region; int map_idx, level, N, M; };
  vector<Cell> cells;
  for (int mi = 0; mi < 4; ++mi)
    for (int level = 1; level <= 5; ++level)
      for (int N : {8, 16, 32})
        for (int M : {16, 32, 48, 64}) cells.push_back({"A", mi, level, N, M});
  for (int mi = 0; mi < 4; ++mi)
    for (int level : {3, 4, 5})
      for (int N : {8, 16, 32})
        for (int M : {96, 128}) cells.push_back({"Aext", mi, level, N, M});
  for (int mi : {0, 2, 3})
    for (int level : {1, 3, 5})
      for (int N : {4, 8, 12, 16})
        for (int M : {8, 12, 16, 20, 24}) cells.push_back({"B", mi, level, N, M});


  {
    Graph* GL = load_graph({"......."});
    vector<Vertex*> RL = pg_largest_component(GL);
    long bt_total = 0;
    bool ok = true;
    for (int seed = 0; seed < 20 && ok; ++seed) {
      uint64_t master = pg_key(0xB7EA57u, 'L', 0, (uint64_t)seed);
      PilotInstance a, b;
      if (!pilot_generate(GL, RL, master, 2, 1, 6, 1, a)) { ok = false; break; }
      if (!pilot_generate(GL, RL, master, 2, 1, 6, 1, b)) { ok = false; break; }
      if (a.backtracks != b.backtracks || a.targets.size() != b.targets.size()) ok = false;
      for (size_t k = 0; ok && k < a.targets.size(); ++k)
        if (a.targets[k] != b.targets[k]) ok = false;
      bt_total += a.backtracks;
    }
    if (!ok || bt_total == 0) {
      fprintf(stderr, "forced-backtrack unit test FAILED (ok=%d, backtracks=%ld)\n",
              ok ? 1 : 0, bt_total);
      return 1;
    }
    printf("forced-backtrack unit test: PASS (%ld backtracks over 20 seeds, deterministic)\n",
           bt_total);
  }

  Graph* GM[4] = {nullptr, nullptr, nullptr, nullptr};
  vector<Vertex*> RM[4];
  for (int mi = 0; mi < 4; ++mi) {
    GM[mi] = new Graph(PG_MAPS[mi].path);
    if (GM[mi]->V.empty()) { fprintf(stderr, "map load fail: %s\n", PG_MAPS[mi].path); return 1; }
    RM[mi] = pg_largest_component(GM[mi]);
  }


  std::string out_path = "results/pilot/gen_preflight.csv";
  if (nseeds != 10) {
    out_path = "results/pilot/gen_preflight_dev" + std::to_string(nseeds) + "seeds.csv";
    fprintf(stderr,
            "gen_preflight: nseeds=%d != 10 -> dev output %s (canonical CSV "
            "requires exactly 10 seeds)\n",
            nseeds, out_path.c_str());
  }


  std::string tmp_path = out_path + ".tmp";
  std::ofstream csv(tmp_path);
  if (!csv) {
    fprintf(stderr, "gen_preflight: cannot open %s for writing\n", tmp_path.c_str());
    return 1;
  }
  csv << "region,map,level,c,r,N,M,seed,gen_ok,backtracks,realized_disp,fingerprint\n";
  long total = 0, ok_cnt = 0, excluded = 0;
  bool all_ok = true;
  for (const Cell& cell : cells) {
    const PilotMapInfo& mi = PG_MAPS[cell.map_idx];
    int r;
    if (std::string(cell.region) == "B")
      r = cell.level == 1 ? 4 : (cell.level == 3 ? 8 : 0);
    else
      r = pg_r_eff(mi, cell.level, cell.M);
    if (r < 0) {
      fprintf(stderr, "DESIGN-EXCLUDED cell %s %s D%d N%d M%d\n", cell.region,
              mi.key, cell.level, cell.N, cell.M);
      excluded++;
      all_ok = false;
      continue;
    }
    for (int seed = 0; seed < nseeds; ++seed) {
      total++;
      uint64_t master = pg_key(pg_key(0x9E1707A5u, (uint64_t)cell.region[0],
                                      (uint64_t)cell.map_idx, (uint64_t)cell.level),
                               (uint64_t)r, (uint64_t)(cell.N * 1000 + cell.M),
                               (uint64_t)seed);
      PilotInstance inst, inst2;
      bool ok = pilot_generate(GM[cell.map_idx], RM[cell.map_idx], master,
                               cell.level, cell.N, cell.M, r, inst);

      if (ok) {
        std::set<int> ids;
        for (Vertex* v : inst.targets) ids.insert(v->id);
        if ((int)ids.size() != cell.M) ok = false;
        for (Vertex* v : inst.starts)
          if (!ids.insert(v->id).second) ok = false;
        if ((int)ids.size() != cell.M + cell.N) ok = false;
        if (inst.c > 0) {
          for (int j = 0; j < inst.c && ok; ++j) {
            vector<Vertex*> ball = pg_ball(GM[cell.map_idx], inst.centers[j], r);
            std::set<int> bs;
            for (Vertex* u : ball) bs.insert(u->id);
            for (Vertex* u : inst.cluster_targets[j])
              if (!bs.count(u->id)) ok = false;
          }
        }
        if (ok && pilot_generate(GM[cell.map_idx], RM[cell.map_idx], master,
                                 cell.level, cell.N, cell.M, r, inst2)) {
          if (inst2.backtracks != inst.backtracks ||
              inst2.targets.size() != inst.targets.size() ||
              inst2.starts.size() != inst.starts.size())
            ok = false;
          else {
            for (size_t k = 0; k < inst.targets.size(); ++k)
              if (inst.targets[k] != inst2.targets[k]) ok = false;
            for (size_t k = 0; k < inst.starts.size(); ++k)
              if (inst.starts[k] != inst2.starts[k]) ok = false;
          }
        } else if (ok) {
          ok = false;
        }
      }
      double disp = -1.0;
      std::string fp = "NA";
      if (ok) {
        disp = pg_realized_disp(GM[cell.map_idx], inst.targets, mi.diameter);
        fp = pg_fingerprint(inst);
        ok_cnt++;
      } else {
        all_ok = false;
      }
      csv << cell.region << "," << mi.key << ",D" << cell.level << ","
          << pg_cluster_count(cell.level) << "," << r << "," << cell.N << ","
          << cell.M << "," << seed << "," << (ok ? 1 : 0) << ","
          << inst.backtracks << ",";
      if (disp >= 0) csv << disp;
      else csv << "NA";
      csv << "," << fp << "\n";
    }
  }
  csv.flush();
  bool stream_ok = csv.good();
  csv.close();
  printf("gen_preflight: %ld/%ld generated+verified (design-excluded cells: %ld)\n",
         ok_cnt, total, excluded);
  if (all_ok && stream_ok) {
    if (std::rename(tmp_path.c_str(), out_path.c_str()) != 0) {
      fprintf(stderr, "gen_preflight: atomic rename to %s failed\n", out_path.c_str());
      return 1;
    }
    printf("wrote %s\n", out_path.c_str());
    printf("gen_preflight: FREEZE CONDITION MET\n");
    return 0;
  }
  fprintf(stderr, "gen_preflight: %s -- canonical untouched, partial output left at %s\n",
          all_ok ? "stream write failure" : "FREEZE CONDITION FAILED", tmp_path.c_str());
  return 1;
}


static int run_pilot_attrib() {
  std::ifstream in("results/pilot/gen_preflight.csv");
  if (!in) {
    fprintf(stderr, "pilot_attrib: missing frozen results/pilot/gen_preflight.csv\n");
    return 1;
  }
  struct Row {
    std::string region, map, level, disp, fp;
    int c, r, N, M, seed, gen_ok;
  };
  vector<Row> rows;
  std::set<std::string> keys;
  std::string line;
  std::getline(in, line);
  if (line != "region,map,level,c,r,N,M,seed,gen_ok,backtracks,realized_disp,fingerprint") {
    fprintf(stderr, "pilot_attrib: unexpected frozen CSV header\n");
    return 1;
  }
  long total_rows = 0;
  while (std::getline(in, line)) {
    if (line.empty()) continue;
    total_rows++;
    vector<std::string> f;
    size_t p = 0;
    while (true) {
      size_t q = line.find(',', p);
      if (q == std::string::npos) { f.push_back(line.substr(p)); break; }
      f.push_back(line.substr(p, q - p));
      p = q + 1;
    }
    if (f.size() != 12) {
      fprintf(stderr, "pilot_attrib: malformed frozen row: %s\n", line.c_str());
      return 1;
    }
    std::string key = f[0] + "|" + f[1] + "|" + f[2] + "|" + f[5] + "|" + f[6] + "|" + f[7];
    if (!keys.insert(key).second) {
      fprintf(stderr, "pilot_attrib: duplicate frozen key %s -- ABORT\n", key.c_str());
      return 1;
    }
    if (f[0] != "A" && f[0] != "Aext") continue;
    Row r;
    r.region = f[0]; r.map = f[1]; r.level = f[2];
    r.c = atoi(f[3].c_str()); r.r = atoi(f[4].c_str());
    r.N = atoi(f[5].c_str()); r.M = atoi(f[6].c_str()); r.seed = atoi(f[7].c_str());
    r.gen_ok = atoi(f[8].c_str());
    r.disp = f[10]; r.fp = f[11];
    if (r.gen_ok != 1 || r.fp == "NA") {
      fprintf(stderr, "pilot_attrib: frozen row not gen_ok: %s -- ABORT\n", key.c_str());
      return 1;
    }
    rows.push_back(r);
  }
  if (total_rows != 4920) {
    fprintf(stderr, "pilot_attrib: frozen CSV has %ld data rows, expected 4920 -- ABORT\n",
            total_rows);
    return 1;
  }
  if ((long)rows.size() != 3120) {
    fprintf(stderr, "pilot_attrib: A+Aext rows %zu, expected 3120 -- ABORT\n", rows.size());
    return 1;
  }
  {
    std::unordered_map<std::string, int> seen;
    for (const Row& r : rows)
      seen[r.region + "|" + r.map + "|" + r.level + "|" + std::to_string(r.N) + "|" +
           std::to_string(r.M)]++;
    std::set<std::string> expect;
    for (int mi = 0; mi < 4; ++mi)
      for (int lv = 1; lv <= 5; ++lv)
        for (int N : {8, 16, 32})
          for (int M : {16, 32, 48, 64})
            expect.insert(std::string("A|") + PG_MAPS[mi].key + "|D" + std::to_string(lv) +
                          "|" + std::to_string(N) + "|" + std::to_string(M));
    for (int mi = 0; mi < 4; ++mi)
      for (int lv : {3, 4, 5})
        for (int N : {8, 16, 32})
          for (int M : {96, 128})
            expect.insert(std::string("Aext|") + PG_MAPS[mi].key + "|D" + std::to_string(lv) +
                          "|" + std::to_string(N) + "|" + std::to_string(M));
    if (seen.size() != expect.size()) {
      fprintf(stderr, "pilot_attrib: cell coverage %zu != declared %zu -- ABORT\n",
              seen.size(), expect.size());
      return 1;
    }
    for (const std::string& k : expect)
      if (!seen.count(k) || seen[k] != 10) {
        fprintf(stderr, "pilot_attrib: missing/short frozen cell %s -- ABORT\n", k.c_str());
        return 1;
      }
  }

  Graph* GM[4];
  vector<Vertex*> RM[4];
  for (int mi = 0; mi < 4; ++mi) {
    GM[mi] = new Graph(PG_MAPS[mi].path);
    if (GM[mi]->V.empty()) {
      fprintf(stderr, "pilot_attrib: map load fail %s\n", PG_MAPS[mi].path);
      return 1;
    }
    RM[mi] = pg_largest_component(GM[mi]);
  }

  std::string out_path = "results/pilot/bound_attrib.csv";
  std::string tmp_path = out_path + ".tmp";
  std::ofstream csv(tmp_path);
  if (!csv) {
    fprintf(stderr, "pilot_attrib: cannot open %s for writing\n", tmp_path.c_str());
    return 1;
  }
  csv << "region,map,level,c,r,N,M,seed,fingerprint,realized_disp,route_ok,tour_ok,"
         "U_route,U_tour,U,hb,hpack,hamst,h_base,h_full,tight_terms,cert_base,"
         "cert_full,rescue,dominance,closure,t_dist_ms,t_bound_ms,t_route_ms,t_tour_ms\n";
  auto ms = [](std::chrono::steady_clock::time_point a,
               std::chrono::steady_clock::time_point b) {
    return std::chrono::duration<double, std::milli>(b - a).count();
  };
  long done = 0, seedfail_n = 0, cert_base_n = 0, cert_full_n = 0, rescue_n = 0, dom_n = 0;
  for (const Row& row : rows) {
    int mi = -1;
    for (int k = 0; k < 4; ++k)
      if (row.map == PG_MAPS[k].key) mi = k;
    if (mi < 0) { fprintf(stderr, "pilot_attrib: unknown map %s\n", row.map.c_str()); return 1; }
    int level = atoi(row.level.c_str() + 1);
    uint64_t master = pg_key(pg_key(0x9E1707A5u, (uint64_t)row.region[0], (uint64_t)mi,
                                    (uint64_t)level),
                             (uint64_t)row.r, (uint64_t)(row.N * 1000 + row.M),
                             (uint64_t)row.seed);
    PilotInstance inst;
    if (!pilot_generate(GM[mi], RM[mi], master, level, row.N, row.M, row.r, inst)) {
      fprintf(stderr, "pilot_attrib: regeneration failed (%s %s %s N%d M%d seed%d) -- ABORT\n",
              row.region.c_str(), row.map.c_str(), row.level.c_str(), row.N, row.M, row.seed);
      return 1;
    }
    if (pg_fingerprint(inst) != row.fp) {
      fprintf(stderr,
              "pilot_attrib: FINGERPRINT MISMATCH (%s %s %s N%d M%d seed%d) -- ABORT\n",
              row.region.c_str(), row.map.c_str(), row.level.c_str(), row.N, row.M, row.seed);
      return 1;
    }
    const bool wide = row.M > 64;
    auto t0 = std::chrono::steady_clock::now();
    CovLaCAM PB(GM[mi], inst.starts, inst.targets, "coverage", row.seed, wide);
    auto t1 = std::chrono::steady_clock::now();
    PB.use_pibt = true;
    PB.heuristic = "max_amst";
    WMask S0 = PB.cover_w(inst.starts);
    auto t2 = std::chrono::steady_clock::now();
    int hb = PB.h_bottleneck_w(inst.starts, S0);
    int hp = PB.h_pack_w(S0);
    int ha = PB.h_amst_w(inst.starts, S0);
    auto t3 = std::chrono::steady_clock::now();
    int h_base = std::max(hb, hp), h_full = std::max(h_base, ha);
    int cap = 20 * (int)RM[mi].size();
    CovLaCAM P1(GM[mi], inst.starts, inst.targets, "coverage", row.seed, wide);
    P1.use_pibt = true;
    P1.heuristic = "max_amst";
    auto t4 = std::chrono::steady_clock::now();
    auto route = wide ? P1.greedy_route_seed_w(cap) : P1.greedy_route_seed(cap);
    auto t5 = std::chrono::steady_clock::now();
    CovLaCAM P2(GM[mi], inst.starts, inst.targets, "coverage", row.seed, wide);
    P2.use_pibt = true;
    P2.heuristic = "max_amst";
    auto t6 = std::chrono::steady_clock::now();
    auto tour = wide ? P2.searched_route_seed_w(cap, 8) : P2.searched_route_seed(cap, 8);
    auto t7 = std::chrono::steady_clock::now();
    bool route_ok = route.first >= 0, tour_ok = tour.first >= 0;
    if (route_ok && !PB.validate_plan_w(route.first, route.second)) {
      fprintf(stderr, "pilot_attrib: route plan FAILED VALIDATION (%s %s N%d M%d seed%d) -- ABORT\n",
              row.map.c_str(), row.level.c_str(), row.N, row.M, row.seed);
      return 1;
    }
    if (tour_ok && !PB.validate_plan_w(tour.first, tour.second)) {
      fprintf(stderr, "pilot_attrib: tour plan FAILED VALIDATION (%s %s N%d M%d seed%d) -- ABORT\n",
              row.map.c_str(), row.level.c_str(), row.N, row.M, row.seed);
      return 1;
    }
    int U = -1;
    if (route_ok) U = route.first;
    if (tour_ok && (U < 0 || tour.first < U)) U = tour.first;
    if (U >= 0 && h_full > U) {
      fprintf(stderr,
              "pilot_attrib: ADMISSIBILITY VIOLATION h_full=%d > U=%d "
              "(%s %s N%d M%d seed%d) -- ABORT (correctness failure)\n",
              h_full, U, row.map.c_str(), row.level.c_str(), row.N, row.M, row.seed);
      return 1;
    }
    bool seed_fail = U < 0;
    bool cb = !seed_fail && h_base == U, cf = !seed_fail && h_full == U;
    bool rescue = cf && !cb, dom = ha > h_base;
    std::string tight;
    if (hb == h_full) tight += 'b';
    if (hp == h_full) tight += 'p';
    if (ha == h_full) tight += 'a';
    std::string closure = "NA";
    if (!seed_fail && U > h_base) {
      char buf[32];
      snprintf(buf, sizeof buf, "%.6g", (double)(h_full - h_base) / (double)(U - h_base));
      closure = buf;
    }
    if (seed_fail) seedfail_n++;
    if (cb) cert_base_n++;
    if (cf) cert_full_n++;
    if (rescue) rescue_n++;
    if (dom) dom_n++;
    csv << row.region << "," << row.map << "," << row.level << "," << row.c << ","
        << row.r << "," << row.N << "," << row.M << "," << row.seed << "," << row.fp
        << "," << row.disp << "," << (route_ok ? 1 : 0) << "," << (tour_ok ? 1 : 0)
        << "," << route.first << "," << tour.first << "," << U << "," << hb << ","
        << hp << "," << ha << "," << h_base << "," << h_full << "," << tight << ","
        << (cb ? 1 : 0) << "," << (cf ? 1 : 0) << "," << (rescue ? 1 : 0) << ","
        << (dom ? 1 : 0) << "," << closure << "," << ms(t0, t1) << "," << ms(t2, t3)
        << "," << ms(t4, t5) << "," << ms(t6, t7) << "\n";
    done++;
    if (done % 260 == 0) fprintf(stderr, "pilot_attrib: %ld/3120\n", done);
  }
  csv.flush();
  bool stream_ok = csv.good();
  csv.close();
  if (done != 3120 || !stream_ok) {
    fprintf(stderr, "pilot_attrib: incomplete run (%ld rows, stream %s) -- canonical untouched\n",
            done, stream_ok ? "ok" : "bad");
    return 1;
  }
  if (std::rename(tmp_path.c_str(), out_path.c_str()) != 0) {
    fprintf(stderr, "pilot_attrib: atomic rename failed\n");
    return 1;
  }
  printf("pilot_attrib: 3120/3120 rows (A 2400 + Aext 720)\n");
  printf("  seed_fail=%ld cert_base=%ld cert_full=%ld rescue=%ld dominance=%ld\n",
         seedfail_n, cert_base_n, cert_full_n, rescue_n, dom_n);
  printf("wrote %s\n", out_path.c_str());
  return 0;
}


static int run_pilot_bsearch(int max_rows, int shard_k = -1, int shard_of = 0) {
  std::ifstream in("results/pilot/gen_preflight.csv");
  if (!in) {
    fprintf(stderr, "pilot_bsearch: missing frozen results/pilot/gen_preflight.csv\n");
    return 1;
  }
  struct Row {
    std::string map, level, disp, fp;
    int c, r, N, M, seed;
  };
  vector<Row> rows;
  std::string line;
  std::getline(in, line);
  if (line != "region,map,level,c,r,N,M,seed,gen_ok,backtracks,realized_disp,fingerprint") {
    fprintf(stderr, "pilot_bsearch: unexpected frozen CSV header\n");
    return 1;
  }
  long total_rows = 0;
  std::set<std::string> keys;
  while (std::getline(in, line)) {
    if (line.empty()) continue;
    total_rows++;
    vector<std::string> f;
    size_t p = 0;
    while (true) {
      size_t q = line.find(',', p);
      if (q == std::string::npos) { f.push_back(line.substr(p)); break; }
      f.push_back(line.substr(p, q - p));
      p = q + 1;
    }
    if (f.size() != 12) { fprintf(stderr, "pilot_bsearch: malformed row\n"); return 1; }
    std::string key = f[0] + "|" + f[1] + "|" + f[2] + "|" + f[5] + "|" + f[6] + "|" + f[7];
    if (!keys.insert(key).second) {
      fprintf(stderr, "pilot_bsearch: duplicate frozen key %s -- ABORT\n", key.c_str());
      return 1;
    }
    if (f[0] != "B") continue;
    Row r;
    r.map = f[1]; r.level = f[2];
    r.c = atoi(f[3].c_str()); r.r = atoi(f[4].c_str());
    r.N = atoi(f[5].c_str()); r.M = atoi(f[6].c_str()); r.seed = atoi(f[7].c_str());
    r.disp = f[10]; r.fp = f[11];
    if (atoi(f[8].c_str()) != 1 || r.fp == "NA") {
      fprintf(stderr, "pilot_bsearch: frozen B row not gen_ok -- ABORT\n");
      return 1;
    }
    rows.push_back(r);
  }
  if (total_rows != 4920 || (long)rows.size() != 1800) {
    fprintf(stderr, "pilot_bsearch: frozen CSV rows %ld / B rows %zu (expected 4920/1800)\n",
            total_rows, rows.size());
    return 1;
  }
  const bool sharded = shard_of > 0;
  if (sharded && (shard_k < 0 || shard_k >= shard_of)) {
    fprintf(stderr, "pilot_bsearch: bad shard %d/%d\n", shard_k, shard_of);
    return 1;
  }
  if (sharded) {
    vector<Row> mine;
    for (size_t i = 0; i < rows.size(); ++i)
      if ((int)(i % shard_of) == shard_k) mine.push_back(rows[i]);
    rows.swap(mine);
  }
  const bool canonical = !sharded && (max_rows <= 0 || max_rows >= (int)rows.size());
  if (!sharded && !canonical) rows.resize(max_rows);

  Graph* GM[4];
  vector<Vertex*> RM[4];
  for (int mi = 0; mi < 4; ++mi) {
    GM[mi] = new Graph(PG_MAPS[mi].path);
    if (GM[mi]->V.empty()) { fprintf(stderr, "pilot_bsearch: map load fail\n"); return 1; }
    RM[mi] = pg_largest_component(GM[mi]);
  }

  std::string out_path =
      sharded ? "results/pilot/bsearch_shard_" + std::to_string(shard_k) + "_" +
                    std::to_string(shard_of) + ".csv"
              : (canonical ? "results/pilot/bsearch.csv"
                           : "results/pilot/bsearch_dev" + std::to_string(max_rows) + ".csv");
  std::string tmp_path = out_path + ".tmp";
  std::ofstream csv(tmp_path);
  if (!csv) { fprintf(stderr, "pilot_bsearch: cannot open %s\n", tmp_path.c_str()); return 1; }
  csv << "region,map,level,c,r,N,M,seed,fingerprint,realized_disp,U,seed_ms,"
         "base_status,base_best,base_root_lb,base_states,base_solve_ms,base_exhaust_ms,base_cert,"
         "full_status,full_best,full_root_lb,full_states,full_solve_ms,full_exhaust_ms,full_cert,"
         "full_B100,full_B1000,full_Bend,improved,full_events\n";
  const int BUDGET_MS = 10000;
  long done = 0, seedfail_n = 0, improved_n = 0, nonroot_n = 0, root_n = 0;
  for (const Row& row : rows) {
    int mi = -1;
    for (int k = 0; k < 4; ++k)
      if (row.map == PG_MAPS[k].key) mi = k;
    if (mi < 0) { fprintf(stderr, "pilot_bsearch: unknown map\n"); return 1; }
    int level = atoi(row.level.c_str() + 1);
    uint64_t master = pg_key(pg_key(0x9E1707A5u, (uint64_t)'B', (uint64_t)mi, (uint64_t)level),
                             (uint64_t)row.r, (uint64_t)(row.N * 1000 + row.M),
                             (uint64_t)row.seed);
    PilotInstance inst;
    if (!pilot_generate(GM[mi], RM[mi], master, level, row.N, row.M, row.r, inst)) {
      fprintf(stderr, "pilot_bsearch: regeneration failed -- ABORT\n");
      return 1;
    }
    if (pg_fingerprint(inst) != row.fp) {
      fprintf(stderr, "pilot_bsearch: FINGERPRINT MISMATCH (%s %s N%d M%d seed%d) -- ABORT\n",
              row.map.c_str(), row.level.c_str(), row.N, row.M, row.seed);
      return 1;
    }

    int cap = 20 * (int)RM[mi].size();
    auto s0 = std::chrono::steady_clock::now();
    CovLaCAM P1(GM[mi], inst.starts, inst.targets, "coverage", row.seed);
    P1.use_pibt = true; P1.heuristic = "max_amst";
    auto route = P1.greedy_route_seed(cap);
    CovLaCAM P2(GM[mi], inst.starts, inst.targets, "coverage", row.seed);
    P2.use_pibt = true; P2.heuristic = "max_amst";
    auto tour = P2.searched_route_seed(cap, 8);
    auto s1 = std::chrono::steady_clock::now();
    double seed_ms = std::chrono::duration<double, std::milli>(s1 - s0).count();
    int U = -1;
    const vector<Config>* best_plan = nullptr;
    if (route.first >= 0) { U = route.first; best_plan = &route.second; }
    if (tour.first >= 0 && (U < 0 || tour.first < U)) { U = tour.first; best_plan = &tour.second; }
    struct VR {
      std::string status = "seed_fail", cert = "none";
      int best = -1, root_lb = -1;
      long states = -1;
      double solve_ms = -1, exhaust_ms = -1;
      vector<std::pair<double, int>> events;
    };
    auto run_variant = [&](const char* heur) {
      VR v;
      if (U < 0) return v;
      CovLaCAM PS(GM[mi], inst.starts, inst.targets, "coverage", row.seed);
      PS.use_pibt = true;
      PS.heuristic = heur;
      if (!PS.validate_plan_w(U, *best_plan) || !PS.set_warm(U, *best_plan)) {
        fprintf(stderr, "pilot_bsearch: seed plan failed validation/warm -- ABORT\n");
        exit(2);
      }
      auto r = PS.solve(BUDGET_MS);
      v.status = r.second;
      v.best = r.first;
      v.root_lb = PS.root_lb;
      v.states = PS.num_states;
      v.solve_ms = PS.t_total;
      v.exhaust_ms = PS.t_exhaust;
      v.events = PS.anytime_events;
      if (v.root_lb > U) {
        fprintf(stderr,
                "pilot_bsearch: ADMISSIBILITY VIOLATION root_lb=%d > U=%d "
                "(%s heur=%s %s N%d M%d seed%d) -- ABORT\n",
                v.root_lb, U, row.map.c_str(), heur, row.level.c_str(), row.N, row.M,
                row.seed);
        exit(2);
      }
      if (v.status == "optimal")
        v.cert = (v.best == v.root_lb) ? "root" : "nonroot";
      return v;
    };
    VR base = run_variant("max_pack");
    VR full = run_variant("max_amst");
    if (U < 0) seedfail_n++;
    bool improved = !full.events.empty();
    if (improved) improved_n++;
    if (full.cert == "nonroot") nonroot_n++;
    if (full.cert == "root") root_n++;
    auto b_at = [&](double cut_ms) {
      int b = U;
      for (auto& e : full.events)
        if (e.first <= cut_ms && e.second < b) b = e.second;
      return b;
    };
    std::string ev;
    for (auto& e : full.events) {
      char buf[40];
      snprintf(buf, sizeof buf, "%.1f:%d", e.first, e.second);
      if (!ev.empty()) ev += ";";
      ev += buf;
    }
    csv << "B," << row.map << "," << row.level << "," << row.c << "," << row.r << ","
        << row.N << "," << row.M << "," << row.seed << "," << row.fp << "," << row.disp
        << "," << U << "," << seed_ms << "," << base.status << "," << base.best << ","
        << base.root_lb << "," << base.states << "," << base.solve_ms << ","
        << base.exhaust_ms << "," << base.cert << "," << full.status << "," << full.best
        << "," << full.root_lb << "," << full.states << "," << full.solve_ms << ","
        << full.exhaust_ms << "," << full.cert << "," << (U < 0 ? -1 : b_at(100)) << ","
        << (U < 0 ? -1 : b_at(1000)) << "," << (U < 0 ? -1 : (full.best >= 0 ? full.best : U))
        << "," << (improved ? 1 : 0) << "," << ev << "\n";
    done++;
    if (done % 100 == 0) fprintf(stderr, "pilot_bsearch: %ld/%zu\n", done, rows.size());
  }
  csv.flush();
  bool stream_ok = csv.good();
  csv.close();
  if (done != (long)rows.size() || !stream_ok) {
    fprintf(stderr, "pilot_bsearch: incomplete (%ld rows) -- canonical untouched\n", done);
    return 1;
  }
  if (std::rename(tmp_path.c_str(), out_path.c_str()) != 0) {
    fprintf(stderr, "pilot_bsearch: atomic rename failed\n");
    return 1;
  }
  printf("pilot_bsearch: %ld rows (%s)\n", done,
         sharded ? ("shard " + std::to_string(shard_k) + "/" + std::to_string(shard_of)).c_str()
                 : (canonical ? "canonical 1800" : "DEV"));
  printf("  seed_fail=%ld improved=%ld full_cert_root=%ld full_cert_nonroot=%ld\n",
         seedfail_n, improved_n, root_n, nonroot_n);
  printf("wrote %s\n", out_path.c_str());
  return 0;
}


static int run_pilot_emeasure(int nseeds, bool censor = false, int seed0 = 0,
                              bool verify = true, bool dump = false) {
  const char* path = "data/movingai-mapf/warehouse-10-20-10-2-1/warehouse-10-20-10-2-1.map";
  Graph* G = new Graph(path);
  if (G->V.empty()) { fprintf(stderr, "pilot_emeasure: map load fail\n"); return 1; }
  std::vector<char> vis(G->V.size(), 0);
  std::queue<Vertex*> bq;
  bq.push(G->V[0]);
  vis[G->V[0]->id] = 1;
  vector<Vertex*> R;
  while (!bq.empty()) {
    Vertex* u = bq.front();
    bq.pop();
    R.push_back(u);
    for (Vertex* w : u->neighbor)
      if (!vis[w->id]) { vis[w->id] = 1; bq.push(w); }
  }
  const int N = 30, TOT = 120, NCLUST = 6, OPW = 40;
  const double TS_WALL_S = 1.0;
  const int SLA_D = 80;
  const int VERIFY_BUDGET_MS = 10000;

  std::string out_path;
  if (dump)
    out_path = "results/pilot/e_windows_dump.txt";
  else if (censor)
    out_path = "results/pilot/e_censor.csv";
  else if (seed0 == 0 && nseeds == 10 && verify)
    out_path = "results/pilot/e_trace.csv";
  else
    out_path = "results/pilot/e_trace_s" + std::to_string(seed0) + "_" +
               std::to_string(nseeds) + (verify ? "" : "_nv") + ".csv";
  std::string tmp_path = out_path + ".tmp";
  std::ofstream csv(tmp_path);
  if (!csv) { fprintf(stderr, "pilot_emeasure: cannot open %s\n", tmp_path.c_str()); return 1; }
  if (!dump)
    csv << "seed,brow,win,idx,cand_ws,cand_U,cand_seed_ms,t_decision_ms,chosen_w,U,L,"
           "prov_root,t_cover_ms,t_root_ms,t_prep_verifier_ms,B,solve_status,"
           "t_first_improve_ms,t_cert_dispatched_ms,t_exhaust_ms,solve_ms,states,"
           "events,cover_offsets\n";
  auto msf = [](std::chrono::steady_clock::time_point a,
                std::chrono::steady_clock::time_point b) {
    return std::chrono::duration<double, std::milli>(b - a).count();
  };
  long rows_out = 0;
  for (int seed = seed0; seed < seed0 + nseeds; ++seed) {

    std::mt19937 rng(seed * 6151 + OPW * 97 + 13);
    vector<Vertex*> RR = R;
    std::shuffle(RR.begin(), RR.end(), rng);
    Config starts;
    std::set<int> used;
    for (int i = 0; i < N && i < (int)RR.size(); ++i) {
      starts.push_back(RR[i]);
      used.insert(RR[i]->id);
    }
    vector<Vertex*> centers;
    for (int c = 0, i = N; c < NCLUST && i < (int)RR.size(); ++c, ++i)
      centers.push_back(RR[i]);
    vector<Vertex*> pool;
    {
      std::mt19937 r2(seed * 131 + OPW);
      int guard = 0;
      while ((int)pool.size() < TOT && guard++ < TOT * 200) {
        Vertex* ctr = centers[r2() % centers.size()];
        Vertex* v = ctr;
        int steps = r2() % 6;
        for (int s = 0; s < steps; ++s)
          if (!v->neighbor.empty()) v = v->neighbor[r2() % v->neighbor.size()];
        if (!used.count(v->id)) { pool.push_back(v); used.insert(v->id); }
      }
      for (Vertex* v : R) {
        if ((int)pool.size() >= TOT) break;
        if (!used.count(v->id)) { pool.push_back(v); used.insert(v->id); }
      }
    }
    if ((int)pool.size() < TOT) {
      fprintf(stderr, "pilot_emeasure: pool short (seed %d) -- ABORT\n", seed);
      return 1;
    }
    uint64_t master_e = pg_key(0xE5EED5EEDULL, 'E', (uint64_t)seed, 0);
    for (const char* brow : {"fixed", "slack"}) {
      const bool slack_row = std::string(brow) == "slack";
      if ((censor || dump) && slack_row) continue;
      Config pos = starts;
      int idx = 0, win = 0;
      double base_t = 0.0;
      while (idx < TOT) {
        int remaining = TOT - idx;
        vector<int> cands;
        if (slack_row) {
          int last = -1;
          for (int c : {40, 20, 10, 5}) {
            int ww = std::min(c, remaining);
            if (ww > 0 && ww != last) { cands.push_back(ww); last = ww; }
          }
        } else {
          cands.push_back(std::min(OPW, remaining));
        }
        struct Cand {
          int w = 0, U = -1;
          double seed_ms = 0;
          vector<Config> plan;
          vector<vector<int>> D;
        };
        vector<Cand> cs;
        double t_decision = 0.0;
        for (int ww : cands) {
          Cand c;
          c.w = ww;
          Config wt(pool.begin() + idx, pool.begin() + idx + ww);
          uint32_t s1 = (uint32_t)pg_key(master_e, 'C', (uint64_t)idx, (uint64_t)ww);
          uint32_t s2 = (uint32_t)pg_key(master_e, 'T', (uint64_t)idx, (uint64_t)ww);
          auto t0 = std::chrono::steady_clock::now();
          CovLaCAM P1(G, pos, wt, "coverage", (int)(s1 & 0x7fffffff));
          P1.use_pibt = true;
          P1.heuristic = "max_amst";
          auto route = P1.greedy_route_seed(20 * (int)R.size());
          CovLaCAM P2(G, pos, wt, "coverage", (int)(s2 & 0x7fffffff));
          P2.use_pibt = true;
          P2.heuristic = "max_amst";
          auto tour = P2.searched_route_seed(20 * (int)R.size(), 8);
          auto t1 = std::chrono::steady_clock::now();
          c.seed_ms = msf(t0, t1);
          if (route.first >= 0) { c.U = route.first; c.plan = route.second; }
          if (tour.first >= 0 && (c.U < 0 || tour.first < c.U)) {
            c.U = tour.first;
            c.plan = tour.second;
          }
          c.D = P1.D;
          t_decision += c.seed_ms;
          cs.push_back(std::move(c));
        }
        base_t += t_decision / 1000.0;

        int pick = -1;
        if (slack_row) {
          double slack_s = SLA_D * TS_WALL_S - base_t;
          for (size_t i = 0; i < cs.size(); ++i)
            if (cs[i].U >= 0 && cs[i].U * TS_WALL_S <= slack_s) { pick = (int)i; break; }
          if (pick < 0)
            for (int i = (int)cs.size() - 1; i >= 0; --i)
              if (cs[i].U >= 0) { pick = i; break; }
        } else if (cs[0].U >= 0) {
          pick = 0;
        }
        if (pick < 0) {
          fprintf(stderr, "pilot_emeasure: all candidate seeds failed (seed %d win %d) -- ABORT\n",
                  seed, win);
          return 1;
        }
        Cand& ch = cs[pick];
        Config wt(pool.begin() + idx, pool.begin() + idx + ch.w);

        uint32_t vs = (uint32_t)pg_key(master_e, 'V', (uint64_t)idx, (uint64_t)ch.w);
        auto tv0 = std::chrono::steady_clock::now();
        CovLaCAM PV(G, pos, wt, "coverage", (int)(vs & 0x7fffffff), false, &ch.D);
        auto tv1 = std::chrono::steady_clock::now();
        PV.use_pibt = true;
        PV.heuristic = "max_amst";
        if (!PV.validate_plan_w(ch.U, ch.plan)) {
          fprintf(stderr, "pilot_emeasure: chosen plan FAILED VALIDATION -- ABORT\n");
          return 1;
        }
        auto tc0 = std::chrono::steady_clock::now();
        WMask S0 = PV.cover_w(pos);
        auto tc1 = std::chrono::steady_clock::now();
        int hb = PV.h_bottleneck_w(pos, S0);
        int hp = PV.h_pack_w(S0);
        int ha = PV.h_amst_w(pos, S0);
        auto tc2 = std::chrono::steady_clock::now();
        int L = std::max({hb, hp, ha});
        if (L > ch.U) {
          fprintf(stderr, "pilot_emeasure: ADMISSIBILITY VIOLATION L=%d > U=%d -- ABORT\n",
                  L, ch.U);
          return 1;
        }
        bool root_cert = (L == ch.U);
        if (dump) {
          if (!root_cert) {
            csv << "WIN " << seed << " " << win << " " << idx << " " << ch.w << " "
                << ch.U << " " << L << "\n";
            csv << "POS";
            for (Vertex* v : pos)
              csv << " " << (v->index / G->width) << " " << (v->index % G->width);
            csv << "\nTGT";
            for (Vertex* v : wt)
              csv << " " << (v->index / G->width) << " " << (v->index % G->width);
            csv << "\n";
            rows_out++;
          }
          base_t += ch.U * TS_WALL_S;
          pos = ch.plan.back();
          idx += ch.w;
          win++;
          continue;
        }
        int B = ch.U;
        std::string status = root_cert ? "root_certified" : "not_run";
        double t_first_imp = -1, t_cert_disp = -1, t_exh = -1, solve_ms = -1;
        long states = -1;
        std::string ev;
        if (!root_cert && verify) {
          if (!PV.set_warm(ch.U, ch.plan)) {
            fprintf(stderr, "pilot_emeasure: warm rejected -- ABORT\n");
            return 1;
          }
          auto r = PV.solve(censor ? (int)(ch.U * 1000.0 * TS_WALL_S) : VERIFY_BUDGET_MS);
          status = r.second;
          B = r.first;
          states = PV.num_states;
          solve_ms = PV.t_total;
          t_exh = PV.t_exhaust;
          if (!PV.anytime_events.empty()) t_first_imp = PV.anytime_events.front().first;

          if (r.second == "optimal" && r.first == ch.U) t_cert_disp = PV.t_exhaust;
          for (auto& e : PV.anytime_events) {
            char buf[40];
            snprintf(buf, sizeof buf, "%.1f:%d", e.first, e.second);
            if (!ev.empty()) ev += ";";
            ev += buf;
          }
        }

        std::string offs;
        for (Vertex* target : wt) {
          int cover_t = ch.U;
          for (int tt = 0; tt < (int)ch.plan.size(); ++tt) {
            bool hit = false;
            for (Vertex* v : ch.plan[tt])
              if (v == target) { hit = true; break; }
            if (hit) { cover_t = tt; break; }
          }
          char buf[16];
          snprintf(buf, sizeof buf, "%d", cover_t);
          if (!offs.empty()) offs += ";";
          offs += buf;
        }
        std::string cw, cu, cm;
        for (auto& c : cs) {
          if (!cw.empty()) { cw += "|"; cu += "|"; cm += "|"; }
          cw += std::to_string(c.w);
          cu += std::to_string(c.U);
          char buf[24];
          snprintf(buf, sizeof buf, "%.2f", c.seed_ms);
          cm += buf;
        }
        csv << seed << "," << brow << "," << win << "," << idx << "," << cw << ","
            << cu << "," << cm << "," << t_decision << "," << ch.w << "," << ch.U
            << "," << L << "," << (root_cert ? "root_initial" : "none") << ","
            << msf(tc0, tc1) << "," << msf(tc1, tc2) << "," << msf(tv0, tv1) << ","
            << B << "," << status << "," << t_first_imp << "," << t_cert_disp << ","
            << t_exh << "," << solve_ms << "," << states << "," << ev << "," << offs
            << "\n";
        rows_out++;
        base_t += ch.U * TS_WALL_S;
        pos = ch.plan.back();
        idx += ch.w;
        win++;
      }
      fprintf(stderr, "pilot_emeasure: seed %d row %s done (%d windows)\n", seed, brow, win);
    }
  }
  csv.flush();
  bool ok = csv.good();
  csv.close();
  if (!ok) {
    fprintf(stderr, "pilot_emeasure: stream failure -- canonical untouched\n");
    return 1;
  }
  if (std::rename(tmp_path.c_str(), out_path.c_str()) != 0) {
    fprintf(stderr, "pilot_emeasure: atomic rename failed\n");
    return 1;
  }
  printf("pilot_emeasure: %ld window traces (%d seeds x fixed/slack)\n", rows_out, nseeds);
  printf("wrote %s\n", out_path.c_str());
  return 0;
}


static int run_pilot_erootcheck(int nseeds, int seed0) {
  const char* path = "data/movingai-mapf/warehouse-10-20-10-2-1/warehouse-10-20-10-2-1.map";
  Graph* G = new Graph(path);
  if (G->V.empty()) { fprintf(stderr, "pilot_erootcheck: map load fail\n"); return 1; }
  std::vector<char> vis(G->V.size(), 0);
  std::queue<Vertex*> bq;
  bq.push(G->V[0]);
  vis[G->V[0]->id] = 1;
  vector<Vertex*> R;
  while (!bq.empty()) {
    Vertex* u = bq.front();
    bq.pop();
    R.push_back(u);
    for (Vertex* w : u->neighbor)
      if (!vis[w->id]) { vis[w->id] = 1; bq.push(w); }
  }
  const int N = 30, TOT = 120, NCLUST = 6, OPW = 40;
  const double TS_WALL_S = 1.0, SLA_S = 80.0;
  std::string out_path = "results/pilot/e_rootcheck_s" + std::to_string(seed0) + "_" +
                         std::to_string(nseeds) + ".csv";
  std::string tmp_path = out_path + ".tmp";
  std::ofstream csv(tmp_path);
  if (!csv) { fprintf(stderr, "pilot_erootcheck: cannot open %s\n", tmp_path.c_str()); return 1; }
  csv << "seed,win,idx,cand_ws,cand_U,cand_L,cand_seed_ms,cand_check_ms,"
         "t_decision_ms,chosen_w,cert,U,exec_ts,cover_offsets\n";
  auto msf = [](std::chrono::steady_clock::time_point a,
                std::chrono::steady_clock::time_point b) {
    return std::chrono::duration<double, std::milli>(b - a).count();
  };
  long win_total = 0, win_cert = 0, req_total = 0, req_cert = 0;
  double viol_sum = 0, tput_sum = 0;
  vector<double> check_frac;
  for (int seed = seed0; seed < seed0 + nseeds; ++seed) {
    std::mt19937 rng(seed * 6151 + OPW * 97 + 13);
    vector<Vertex*> RR = R;
    std::shuffle(RR.begin(), RR.end(), rng);
    Config starts;
    std::set<int> used;
    for (int i = 0; i < N && i < (int)RR.size(); ++i) {
      starts.push_back(RR[i]);
      used.insert(RR[i]->id);
    }
    vector<Vertex*> centers;
    for (int c = 0, i = N; c < NCLUST && i < (int)RR.size(); ++c, ++i)
      centers.push_back(RR[i]);
    vector<Vertex*> pool;
    {
      std::mt19937 r2(seed * 131 + OPW);
      int guard = 0;
      while ((int)pool.size() < TOT && guard++ < TOT * 200) {
        Vertex* ctr = centers[r2() % centers.size()];
        Vertex* v = ctr;
        int steps = r2() % 6;
        for (int s = 0; s < steps; ++s)
          if (!v->neighbor.empty()) v = v->neighbor[r2() % v->neighbor.size()];
        if (!used.count(v->id)) { pool.push_back(v); used.insert(v->id); }
      }
      for (Vertex* v : R) {
        if ((int)pool.size() >= TOT) break;
        if (!used.count(v->id)) { pool.push_back(v); used.insert(v->id); }
      }
    }
    if ((int)pool.size() < TOT) { fprintf(stderr, "pilot_erootcheck: pool short\n"); return 1; }
    uint64_t master_e = pg_key(0xE5EED5EEDULL, 'E', (uint64_t)seed, 0);
    Config pos = starts;
    int idx = 0, win = 0;
    double clock = 0.0;
    vector<double> completions;
    while (idx < TOT) {
      int remaining = TOT - idx;
      vector<int> cands;
      int last = -1;
      for (int c : {40, 20, 10, 5}) {
        int ww = std::min(c, remaining);
        if (ww > 0 && ww != last) { cands.push_back(ww); last = ww; }
      }
      struct Cand {
        int w = 0, U = -1, L = -1;
        double seed_ms = 0, check_ms = 0;
        vector<Config> plan;
      };
      vector<Cand> cs;
      double t_decision = 0.0, t_checks = 0.0;
      for (int ww : cands) {
        Cand c;
        c.w = ww;
        Config wt(pool.begin() + idx, pool.begin() + idx + ww);
        uint32_t s1 = (uint32_t)pg_key(master_e, 'C', (uint64_t)idx, (uint64_t)ww);
        uint32_t s2 = (uint32_t)pg_key(master_e, 'T', (uint64_t)idx, (uint64_t)ww);
        auto t0 = std::chrono::steady_clock::now();
        CovLaCAM P1(G, pos, wt, "coverage", (int)(s1 & 0x7fffffff));
        P1.use_pibt = true;
        P1.heuristic = "max_amst";
        auto route = P1.greedy_route_seed(20 * (int)R.size());
        CovLaCAM P2(G, pos, wt, "coverage", (int)(s2 & 0x7fffffff));
        P2.use_pibt = true;
        P2.heuristic = "max_amst";
        auto tour = P2.searched_route_seed(20 * (int)R.size(), 8);
        auto t1 = std::chrono::steady_clock::now();
        c.seed_ms = msf(t0, t1);
        if (route.first >= 0) { c.U = route.first; c.plan = route.second; }
        if (tour.first >= 0 && (c.U < 0 || tour.first < c.U)) {
          c.U = tour.first;
          c.plan = tour.second;
        }
        if (c.U >= 0) {
          uint32_t vs = (uint32_t)pg_key(master_e, 'V', (uint64_t)idx, (uint64_t)ww);
          auto tk0 = std::chrono::steady_clock::now();
          CovLaCAM PV(G, pos, wt, "coverage", (int)(vs & 0x7fffffff), false, &P1.D);
          PV.use_pibt = true;
          WMask S0 = PV.cover_w(pos);
          c.L = std::max({PV.h_bottleneck_w(pos, S0), PV.h_pack_w(S0), PV.h_amst_w(pos, S0)});
          auto tk1 = std::chrono::steady_clock::now();
          c.check_ms = msf(tk0, tk1);
          if (c.L > c.U) {
            fprintf(stderr, "pilot_erootcheck: ADMISSIBILITY VIOLATION -- ABORT\n");
            return 1;
          }
          if (!PV.validate_plan_w(c.U, c.plan)) {
            fprintf(stderr, "pilot_erootcheck: plan FAILED VALIDATION -- ABORT\n");
            return 1;
          }
        }
        t_decision += c.seed_ms + c.check_ms;
        t_checks += c.check_ms;
        cs.push_back(std::move(c));
      }
      clock += t_decision / 1000.0;
      double slack_s = SLA_S - clock;
      int pick = -1;
      for (size_t i = 0; i < cs.size(); ++i)
        if (cs[i].U >= 0 && cs[i].U * TS_WALL_S <= slack_s && cs[i].L == cs[i].U) {
          pick = (int)i;
          break;
        }
      if (pick < 0)
        for (size_t i = 0; i < cs.size(); ++i)
          if (cs[i].U >= 0 && cs[i].U * TS_WALL_S <= slack_s) { pick = (int)i; break; }
      if (pick < 0)
        for (int i = (int)cs.size() - 1; i >= 0; --i)
          if (cs[i].U >= 0) { pick = i; break; }
      if (pick < 0) { fprintf(stderr, "pilot_erootcheck: all seeds failed -- ABORT\n"); return 1; }
      Cand& ch = cs[pick];
      bool cert = (ch.L == ch.U);
      Config wt(pool.begin() + idx, pool.begin() + idx + ch.w);
      std::string offs;
      for (Vertex* target : wt) {
        int cover_t = ch.U;
        for (int tt = 0; tt < (int)ch.plan.size(); ++tt) {
          bool hit = false;
          for (Vertex* v : ch.plan[tt])
            if (v == target) { hit = true; break; }
          if (hit) { cover_t = tt; break; }
        }
        completions.push_back(clock + cover_t * TS_WALL_S);
        char buf[16];
        snprintf(buf, sizeof buf, "%d", cover_t);
        if (!offs.empty()) offs += ";";
        offs += buf;
      }
      std::string cw, cu, cl, cm, ck;
      for (auto& c : cs) {
        if (!cw.empty()) { cw += "|"; cu += "|"; cl += "|"; cm += "|"; ck += "|"; }
        cw += std::to_string(c.w);
        cu += std::to_string(c.U);
        cl += std::to_string(c.L);
        char buf[24];
        snprintf(buf, sizeof buf, "%.2f", c.seed_ms);
        cm += buf;
        snprintf(buf, sizeof buf, "%.3f", c.check_ms);
        ck += buf;
      }
      csv << seed << "," << win << "," << idx << "," << cw << "," << cu << "," << cl
          << "," << cm << "," << ck << "," << t_decision << "," << ch.w << ","
          << (cert ? 1 : 0) << "," << ch.U << "," << ch.U << "," << offs << "\n";
      win_total++;
      req_total += ch.w;
      if (cert) { win_cert++; req_cert += ch.w; }
      if (t_decision > 0) check_frac.push_back(t_checks / t_decision);
      clock += ch.U * TS_WALL_S;
      pos = ch.plan.back();
      idx += ch.w;
      win++;
    }
    int viol = 0;
    for (double c : completions)
      if (c > SLA_S) viol++;
    viol_sum += (double)viol / TOT;
    tput_sum += TOT / clock;
    fprintf(stderr, "pilot_erootcheck: seed %d done (%d windows, wall %.1f s)\n", seed,
            win, clock);
  }
  csv.flush();
  bool ok = csv.good();
  csv.close();
  if (!ok) { fprintf(stderr, "pilot_erootcheck: stream failure\n"); return 1; }
  if (std::rename(tmp_path.c_str(), out_path.c_str()) != 0) {
    fprintf(stderr, "pilot_erootcheck: atomic rename failed\n");
    return 1;
  }
  std::sort(check_frac.begin(), check_frac.end());
  double p95c = check_frac.empty()
                    ? 0
                    : check_frac[std::max<size_t>(0, (size_t)std::ceil(0.95 * check_frac.size()) - 1)];
  printf("pilot_erootcheck: %ld windows, cert windows %ld, request-weighted cert %.1f%%\n",
         win_total, win_cert, 100.0 * req_cert / std::max(1L, req_total));
  printf("  mean SLA viol %.2f%%  mean throughput %.3f req/s  root-check cost p95 %.3f%% of decision\n",
         100.0 * viol_sum / nseeds, tput_sum / nseeds, 100.0 * p95c);
  printf("wrote %s\n", out_path.c_str());
  return 0;
}


static int run_pilot_fdelay(int nseeds) {
  const char* path = "data/movingai-mapf/warehouse-10-20-10-2-1/warehouse-10-20-10-2-1.map";
  Graph* G = new Graph(path);
  if (G->V.empty()) { fprintf(stderr, "pilot_fdelay: map load fail\n"); return 1; }
  std::vector<char> vis(G->V.size(), 0);
  std::queue<Vertex*> bq;
  bq.push(G->V[0]);
  vis[G->V[0]->id] = 1;
  vector<Vertex*> R;
  while (!bq.empty()) {
    Vertex* u = bq.front();
    bq.pop();
    R.push_back(u);
    for (Vertex* w : u->neighbor)
      if (!vis[w->id]) { vis[w->id] = 1; bq.push(w); }
  }
  const int N = 30, TOT = 120, NCLUST = 6, OPW = 40;
  const double TS_WALL_S = 1.0, SLA_S = 80.0;
  const double PS[3] = {0.01, 0.05, 0.10};

  std::string win_path = "results/pilot/f_delay.csv", win_tmp = win_path + ".tmp";
  std::string ev_path = "results/pilot/f_events.csv", ev_tmp = ev_path + ".tmp";
  std::ofstream wcsv(win_tmp), ecsv(ev_tmp);
  if (!wcsv || !ecsv) { fprintf(stderr, "pilot_fdelay: cannot open outputs\n"); return 1; }
  wcsv << "p,dseed,dlseed,win,W,U,L,cert0,exec_ts,exec_timeout,n_dev,n_dev_detected,"
          "invalidated,recert_attempts,recert_success,statecert_attempts,"
          "statecert_success,stale_discarded,sla_viol_req,nreq,n_covered,decision_ms\n";
  ecsv << "p,dseed,dlseed,win,version,ts,active_invalidated,t_state_ms,t_replay_ms,"
          "t_root_ms,t_total_ms,Ut,Lt,recert,replay_complete,replay_steps,stale\n";
  auto msf = [](std::chrono::steady_clock::time_point a,
                std::chrono::steady_clock::time_point b) {
    return std::chrono::duration<double, std::milli>(b - a).count();
  };
  bool g7a_traj_ok = true, g7a_detect_ok = true;
  long rows = 0;
  for (int dseed = 0; dseed < nseeds; ++dseed) {

    std::mt19937 rng(dseed * 6151 + OPW * 97 + 13);
    vector<Vertex*> RR = R;
    std::shuffle(RR.begin(), RR.end(), rng);
    Config starts;
    std::set<int> used;
    for (int i = 0; i < N && i < (int)RR.size(); ++i) {
      starts.push_back(RR[i]);
      used.insert(RR[i]->id);
    }
    vector<Vertex*> centers;
    for (int c = 0, i = N; c < NCLUST && i < (int)RR.size(); ++c, ++i)
      centers.push_back(RR[i]);
    vector<Vertex*> pool;
    {
      std::mt19937 r2(dseed * 131 + OPW);
      int guard = 0;
      while ((int)pool.size() < TOT && guard++ < TOT * 200) {
        Vertex* ctr = centers[r2() % centers.size()];
        Vertex* v = ctr;
        int steps = r2() % 6;
        for (int s = 0; s < steps; ++s)
          if (!v->neighbor.empty()) v = v->neighbor[r2() % v->neighbor.size()];
        if (!used.count(v->id)) { pool.push_back(v); used.insert(v->id); }
      }
      for (Vertex* v : R) {
        if ((int)pool.size() >= TOT) break;
        if (!used.count(v->id)) { pool.push_back(v); used.insert(v->id); }
      }
    }
    if ((int)pool.size() < TOT) { fprintf(stderr, "pilot_fdelay: pool short\n"); return 1; }
    uint64_t master_e = pg_key(0xE5EED5EEDULL, 'E', (uint64_t)dseed, 0);
    for (int pi = -1; pi < 3; ++pi) {
      double p = pi < 0 ? 0.0 : PS[pi];
      int ndl = pi < 0 ? 1 : 3;
      for (int dlseed = 0; dlseed < ndl; ++dlseed) {
        std::mt19937_64 drng(pg_key(master_e, 'D', (uint64_t)(pi + 1), (uint64_t)dlseed));
        Config pos = starts;
        int idx = 0, win = 0;
        double clock = 0.0;
        vector<double> completions;
        while (idx < TOT) {
          int ww = std::min(OPW, TOT - idx);
          Config wt(pool.begin() + idx, pool.begin() + idx + ww);
          uint32_t s1 = (uint32_t)pg_key(master_e, 'C', (uint64_t)idx, (uint64_t)ww);
          uint32_t s2 = (uint32_t)pg_key(master_e, 'T', (uint64_t)idx, (uint64_t)ww);
          auto td0 = std::chrono::steady_clock::now();
          CovLaCAM P1(G, pos, wt, "coverage", (int)(s1 & 0x7fffffff));
          P1.use_pibt = true;
          P1.heuristic = "max_amst";
          auto route = P1.greedy_route_seed(20 * (int)R.size());
          CovLaCAM P2(G, pos, wt, "coverage", (int)(s2 & 0x7fffffff));
          P2.use_pibt = true;
          P2.heuristic = "max_amst";
          auto tour = P2.searched_route_seed(20 * (int)R.size(), 8);
          auto td1 = std::chrono::steady_clock::now();
          int U = -1;
          const vector<Config>* planp = nullptr;
          if (route.first >= 0) { U = route.first; planp = &route.second; }
          if (tour.first >= 0 && (U < 0 || tour.first < U)) { U = tour.first; planp = &tour.second; }
          if (U < 0) { fprintf(stderr, "pilot_fdelay: seed fail -- ABORT\n"); return 1; }
          const vector<Config>& plan = *planp;
          const int T = (int)plan.size() - 1;
          uint32_t vs = (uint32_t)pg_key(master_e, 'V', (uint64_t)idx, (uint64_t)ww);
          CovLaCAM PV(G, pos, wt, "coverage", (int)(vs & 0x7fffffff), false, &P1.D);
          PV.use_pibt = true;
          WMask S0 = PV.cover_w(pos);
          int L = std::max({PV.h_bottleneck_w(pos, S0), PV.h_pack_w(S0), PV.h_amst_w(pos, S0)});
          if (L > U) { fprintf(stderr, "pilot_fdelay: ADMISSIBILITY VIOLATION -- ABORT\n"); return 1; }
          bool cert0 = (L == U);
          clock += msf(td0, td1) / 1000.0;

          vector<int> ai(N, 0);
          Config cur = plan[0];
          vector<char> visited(ww, 0);
          vector<double> visit_ts(ww, -1);
          auto mark = [&](const Config& C, int ts) {
            for (int k = 0; k < ww; ++k)
              if (!visited[k])
                for (Vertex* v : C)
                  if (v == wt[k]) { visited[k] = 1; visit_ts[k] = ts; break; }
          };
          mark(cur, 0);

          auto step = [&](vector<int>& aidx, Config& c, double delay_p, std::mt19937_64* dr,
                          vector<char>* deviated) -> int {
            vector<Vertex*> intend(N);
            vector<char> moving(N, 0), cancel(N, 0);
            for (int i = 0; i < N; ++i) {
              intend[i] = plan[std::min(aidx[i] + 1, T)][i];
              moving[i] = intend[i] != c[i];
            }
            if (delay_p > 0 && dr)
              for (int i = 0; i < N; ++i)
                if (moving[i] && ((*dr)() % 1000000) < (uint64_t)(delay_p * 1000000))
                  cancel[i] = 1;
            bool ch = true;
            while (ch) {
              ch = false;
              for (int i = 0; i < N; ++i) {
                if (!moving[i] || cancel[i]) continue;
                for (int j = 0; j < N; ++j) {
                  if (j == i) continue;
                  bool j_stays = !moving[j] || cancel[j];
                  if (j_stays && intend[i] == c[j]) { cancel[i] = 1; ch = true; break; }
                  if (moving[j] && !cancel[j]) {
                    if (intend[i] == intend[j]) { cancel[i] = 1; cancel[j] = 1; ch = true; break; }
                    if (intend[i] == c[j] && intend[j] == c[i]) {
                      cancel[i] = 1; cancel[j] = 1; ch = true; break;
                    }
                  }
                }
              }
            }
            int ndev = 0;
            for (int i = 0; i < N; ++i) {
              if (moving[i] && !cancel[i]) {
                c[i] = intend[i];
                aidx[i] = std::min(aidx[i] + 1, T);
              } else if (!moving[i]) {
                aidx[i] = std::min(aidx[i] + 1, T);
              }
              if (moving[i] && cancel[i]) {
                ndev++;
                if (deviated) (*deviated)[i] = 1;
              }
            }
            return ndev;
          };
          int cap_ts = 10 * std::max(1, U);
          int ts = 0, n_dev = 0, n_det = 0, invalidated = 0, rc_att = 0, rc_ok = 0;
          int sc_att = 0, sc_ok = 0, stale_n = 0, version = 0;
          bool active_cert = cert0, timeout = false;
          double pending_ready = -1;
          int pending_ver = -1;
          bool pending_recert = false, pending_was_active = false;
          auto alldone = [&]() {
            for (int i = 0; i < N; ++i)
              if (ai[i] < T) return false;
            return true;
          };
          while (!alldone() && ts < cap_ts) {
            vector<char> dev(N, 0);
            int nd = step(ai, cur, p, &drng, &dev);
            ts++;
            mark(cur, ts);

            if (pending_ver >= 0 && ts * 1000.0 * TS_WALL_S >= pending_ready) {
              if (pending_ver == version) {
                if (pending_recert) { if (pending_was_active) rc_ok++; sc_ok++; active_cert = true; }
              } else {
                stale_n++;
              }
              pending_ver = -1;
            }
            if (nd > 0) {
              n_dev += nd;
              int det = 0;
              for (int i = 0; i < N; ++i)
                if (dev[i]) det++;
              n_det += det;
              if (det != nd) g7a_detect_ok = false;
              version++;
              bool was_active = active_cert;
              if (active_cert) { invalidated++; active_cert = false; }

              auto m0 = std::chrono::steady_clock::now();
              WMask St = wm_zero(ww);
              for (int k = 0; k < ww; ++k)
                if (visited[k]) wm_set(St, k);
              auto m1 = std::chrono::steady_clock::now();
              vector<int> ri = ai;
              Config rc = cur;
              int rsteps = 0;
              auto replay_done = [&]() {
                for (int i = 0; i < N; ++i)
                  if (ri[i] < T) return false;
                return true;
              };
              while (rsteps < cap_ts && !replay_done()) {
                step(ri, rc, -1.0, nullptr, nullptr);
                rsteps++;
              }


              bool replay_complete = replay_done();
              int Ut = replay_complete ? rsteps : -1;
              auto m2 = std::chrono::steady_clock::now();
              int Lt = std::max({PV.h_bottleneck_w(cur, St), PV.h_pack_w(St),
                                 PV.h_amst_w(cur, St)});
              auto m3 = std::chrono::steady_clock::now();
              bool recert = replay_complete && (Lt == Ut);
              sc_att++;
              if (was_active) rc_att++;
              double mon_ms = msf(m0, m3);


              pending_ver = version;
              pending_ready = ts * 1000.0 * TS_WALL_S + mon_ms;
              pending_recert = recert;
              pending_was_active = was_active;
              ecsv << p << "," << dseed << "," << dlseed << "," << win << "," << version
                   << "," << ts << "," << (was_active ? 1 : 0) << "," << msf(m0, m1)
                   << "," << msf(m1, m2) << "," << msf(m2, m3) << "," << mon_ms << ","
                   << Ut << "," << Lt << "," << (recert ? 1 : 0) << ","
                   << (replay_complete ? 1 : 0) << "," << rsteps << ",0\n";
            }
          }
          if (!alldone()) timeout = true;
          if (p == 0.0) {
            if (ts != T || n_dev != 0) g7a_traj_ok = false;
            for (int i = 0; i < N; ++i)
              if (cur[i] != plan[T][i]) g7a_traj_ok = false;
          }
          int viol = 0, nreq = 0;
          for (int k = 0; k < ww; ++k) {
            nreq++;
            double comp = clock + (visit_ts[k] >= 0 ? visit_ts[k] : cap_ts) * TS_WALL_S;
            completions.push_back(comp);
            if (comp > SLA_S) viol++;
          }
          int n_cov = 0;
          for (int k = 0; k < ww; ++k)
            if (visited[k]) n_cov++;
          wcsv << p << "," << dseed << "," << dlseed << "," << win << "," << ww << ","
               << U << "," << L << "," << (cert0 ? 1 : 0) << "," << ts << ","
               << (timeout ? 1 : 0) << "," << n_dev << "," << n_det << "," << invalidated
               << "," << rc_att << "," << rc_ok << "," << sc_att << "," << sc_ok << ","
               << stale_n << "," << viol << "," << nreq << "," << n_cov << ","
               << msf(td0, td1) << "\n";
          rows++;
          clock += ts * TS_WALL_S;
          pos = cur;
          idx += ww;
          win++;
        }
      }
    }
    fprintf(stderr, "pilot_fdelay: dseed %d done\n", dseed);
  }
  wcsv.flush();
  ecsv.flush();
  bool ok = wcsv.good() && ecsv.good();
  wcsv.close();
  ecsv.close();
  if (!ok) { fprintf(stderr, "pilot_fdelay: stream failure\n"); return 1; }
  if (std::rename(win_tmp.c_str(), win_path.c_str()) != 0 ||
      std::rename(ev_tmp.c_str(), ev_path.c_str()) != 0) {
    fprintf(stderr, "pilot_fdelay: atomic rename failed\n");
    return 1;
  }
  printf("pilot_fdelay: %ld window rows\n", rows);
  printf("G7a trajectory (p=0 == nominal): %s\n", g7a_traj_ok ? "PASS" : "FAIL");
  printf("G7a detection (all delayed/cancelled flagged): %s\n",
         g7a_detect_ok ? "PASS" : "FAIL");
  printf("wrote %s and %s\n", win_path.c_str(), ev_path.c_str());
  return (g7a_traj_ok && g7a_detect_ok) ? 0 : 1;
}


struct RouteJudge {


  std::string outcome = "undecided_iteration_cap";
  vector<vector<int>> routes;
  vector<int> route_cost;
  vector<std::pair<int, uint64_t>> cut_list;
  long iters = 0, cuts = 0, master_nodes = 0, hk_calls = 0;
  long hk_cache_hits = 0, hk_cache_misses = 0;
  int max_k = 0, hk_unknown = 0;
};
struct RouteJudgeOptions {
  bool pair_pruning = true;
  bool fail_first = true;
  bool memoize_hk = true;
};
static bool judge_undecided(const std::string& o) {
  return o.rfind("undecided", 0) == 0;
}


static const int KMAX_HK = 20;
static const int HK_UNKNOWN = -2;


static const int HK_TIMEOUT = -3;
static int hk_exact(const vector<int>& dst_i, const vector<vector<int>>& dtt,
                    uint64_t subset, vector<int>* order,
                    std::map<uint64_t, int>& memo, int* max_k_seen = nullptr,
                    const std::chrono::steady_clock::time_point* deadline = nullptr,
                    long* cache_hits = nullptr, long* cache_misses = nullptr) {
  if (!subset) {
    if (order) order->clear();
    return 0;
  }
  if (!order) {
    auto it = memo.find(subset);
    if (it != memo.end()) {
      if (cache_hits) (*cache_hits)++;
      return it->second;
    }
    if (cache_misses) (*cache_misses)++;
  }
  vector<int> ts;
  for (int t = 0; t < 64; ++t)
    if ((subset >> t) & 1ULL) ts.push_back(t);
  int k = (int)ts.size();
  if (max_k_seen && k > *max_k_seen) *max_k_seen = k;
  if (k > KMAX_HK) return HK_UNKNOWN;
  size_t full = ((size_t)1 << k) - 1;
  vector<vector<int>> dp(full + 1, vector<int>(k, BIG));
  vector<vector<int>> par;
  if (order) par.assign(full + 1, vector<int>(k, -1));
  for (int j = 0; j < k; ++j) dp[(size_t)1 << j][j] = dst_i[ts[j]];
  for (size_t mask = 0; mask <= full; ++mask)
    for (int j = 0; j < k; ++j) {
      if (deadline && j == 0 && (mask & 4095) == 0 &&
          std::chrono::steady_clock::now() > *deadline)
        return HK_TIMEOUT;
      int cur = dp[mask][j];
      if (cur >= BIG || !((mask >> j) & 1)) continue;
      for (int l = 0; l < k; ++l) {
        if ((mask >> l) & 1) continue;
        size_t nm = mask | ((size_t)1 << l);
        int nv = cur + dtt[ts[j]][ts[l]];
        if (nv < dp[nm][l]) {
          dp[nm][l] = nv;
          if (order) par[nm][l] = j;
        }
      }
    }
  int best = BIG, bj = -1;
  for (int j = 0; j < k; ++j)
    if (dp[full][j] < best) { best = dp[full][j]; bj = j; }
  if (order) {
    order->clear();
    size_t mask = full;
    int j = bj;
    while (j >= 0) {
      order->push_back(ts[j]);
      int pj = par[mask][j];
      mask ^= (size_t)1 << j;
      j = pj;
    }
    std::reverse(order->begin(), order->end());
  } else {
    memo[subset] = best;
  }
  return best;
}


static void wm_clear(WMask& w, size_t i) { w[i >> 6] &= ~(1ULL << (i & 63)); }
static bool wm_any_and(const WMask& a, const WMask& b) {
  for (size_t k = 0; k < a.size(); ++k)
    if (a[k] & b[k]) return true;
  return false;
}
static bool wm_subset(const WMask& sub, const WMask& sup) {
  for (size_t k = 0; k < sub.size(); ++k)
    if (sub[k] & ~sup[k]) return false;
  return true;
}
static bool wm_tail_ok(const WMask& w, size_t m) {
  size_t r = m & 63;
  if (r && (w.back() >> r)) return false;
  return true;
}

static int hk_exact_g(const vector<int>& dst_i, const vector<vector<int>>& dtt,
                      const WMask& subset, int M, vector<int>* order,
                      std::map<WMask, int>& memo, int* max_k_seen = nullptr,
                      const std::chrono::steady_clock::time_point* deadline = nullptr) {
  if (wm_count(subset) == 0) {
    if (order) order->clear();
    return 0;
  }
  if (!order) {
    auto it = memo.find(subset);
    if (it != memo.end()) return it->second;
  }
  vector<int> ts;
  for (int t = 0; t < M; ++t)
    if (wm_test(subset, (size_t)t)) ts.push_back(t);
  int k = (int)ts.size();
  if (max_k_seen && k > *max_k_seen) *max_k_seen = k;
  if (k > KMAX_HK) return HK_UNKNOWN;
  size_t full = ((size_t)1 << k) - 1;
  vector<vector<int>> dp(full + 1, vector<int>(k, BIG));
  vector<vector<int>> par;
  if (order) par.assign(full + 1, vector<int>(k, -1));
  for (int j = 0; j < k; ++j) dp[(size_t)1 << j][j] = dst_i[ts[j]];
  for (size_t mask = 0; mask <= full; ++mask)
    for (int j = 0; j < k; ++j) {
      if (deadline && j == 0 && (mask & 4095) == 0 &&
          std::chrono::steady_clock::now() > *deadline)
        return HK_TIMEOUT;
      int cur = dp[mask][j];
      if (cur >= BIG || !((mask >> j) & 1)) continue;
      for (int l = 0; l < k; ++l) {
        if ((mask >> l) & 1) continue;
        size_t nm = mask | ((size_t)1 << l);
        int nv = cur + dtt[ts[j]][ts[l]];
        if (nv < dp[nm][l]) {
          dp[nm][l] = nv;
          if (order) par[nm][l] = j;
        }
      }
    }
  int best = BIG, bj = -1;
  for (int j = 0; j < k; ++j)
    if (dp[full][j] < best) { best = dp[full][j]; bj = j; }
  if (order) {
    order->clear();
    size_t mask = full;
    int j = bj;
    while (j >= 0) {
      order->push_back(ts[j]);
      int pj = par[mask][j];
      mask ^= (size_t)1 << j;
      j = pj;
    }
    std::reverse(order->begin(), order->end());
  } else {
    memo[subset] = best;
  }
  return best;
}

struct RouteJudgeG {
  std::string outcome = "undecided_iteration_cap";
  vector<vector<int>> routes;
  vector<int> route_cost;
  vector<std::pair<int, WMask>> cut_list;
  long iters = 0, cuts = 0, master_nodes = 0, hk_calls = 0;
  long hk_cache_hits = 0, hk_cache_misses = 0;
  int max_k = 0, hk_unknown = 0;
  double dom_mean = 0.0;
  int dom_max = 0;
};

static RouteJudgeG route_judge_g(int N, int M, const vector<vector<int>>& dst,
                                 const vector<vector<int>>& dtt, int T,
                                 long iter_cap = 10000, long node_cap = 5000000,
                                 double deadline_ms = -1.0) {
  RouteJudgeG R;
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
  vector<WMask> allowed(M, wm_zero((size_t)N));
  long dom_sum = 0;
  for (int t = 0; t < M; ++t)
    for (int i = 0; i < N; ++i)
      if (dst[i][t] >= 0 && dst[i][t] <= T) wm_set(allowed[t], (size_t)i);
  for (int t = 0; t < M; ++t) {
    size_t c = wm_count(allowed[t]);
    if (c == 0) {
      R.outcome = "certified_by_route_relaxation";
      return R;
    }
    dom_sum += (long)c;
    R.dom_max = std::max(R.dom_max, (int)c);
  }
  R.dom_mean = M > 0 ? (double)dom_sum / (double)M : 0.0;
  vector<vector<WMask>> pairbad(N, vector<WMask>(M, wm_zero(M)));
  for (int i = 0; i < N; ++i)
    for (int u = 0; u < M; ++u) {
      if (!wm_test(allowed[u], (size_t)i)) continue;
      for (int v = u + 1; v < M; ++v) {
        if (!wm_test(allowed[v], (size_t)i)) continue;
        long a = (long)dst[i][u] + dtt[u][v], b = (long)dst[i][v] + dtt[v][u];
        if (std::min(a, b) > T) {
          wm_set(pairbad[i][u], (size_t)v);
          wm_set(pairbad[i][v], (size_t)u);
        }
      }
    }
  vector<vector<WMask>> nogood(N);
  vector<std::map<WMask, int>> memo(N);
  while (R.iters < iter_cap) {
    R.iters++;
    vector<WMask> A(N, wm_zero(M));
    vector<char> assigned(M, 0);
    long nodes = 0;
    bool capped = false, timed_out = false, hk_hit = false;
    auto feas_agent = [&](int t, int i) -> bool {
      if (!wm_test(allowed[t], (size_t)i)) return false;
      if (wm_any_and(A[i], pairbad[i][t])) return false;
      wm_set(A[i], (size_t)t);
      bool ng_block = false;
      for (const WMask& ng : nogood[i])
        if (wm_subset(ng, A[i])) { ng_block = true; break; }
      int h = HK_UNKNOWN;
      if (!ng_block) {
        R.hk_calls++;
        h = hk_exact_g(dst[i], dtt, A[i], M, nullptr, memo[i], &R.max_k, hk_dl);
      }
      wm_clear(A[i], (size_t)t);
      if (ng_block) return false;
      if (h == HK_UNKNOWN) { hk_hit = true; R.hk_unknown++; return false; }
      if (h == HK_TIMEOUT) { timed_out = true; return false; }
      return h <= T;
    };
    std::function<bool(int)> dfs = [&](int left) -> bool {
      if (capped || timed_out || hk_hit) return false;
      if (++nodes > node_cap) { capped = true; return false; }
      if ((nodes & 1023) == 0 && expired()) { timed_out = true; return false; }
      if (left == 0) return true;
      int bt = -1, bcnt = N + 1;
      for (int t = 0; t < M; ++t) {
        if (assigned[t]) continue;
        int cnt = 0;
        for (int i = 0; i < N && cnt < bcnt; ++i)
          if (feas_agent(t, i)) cnt++;
        if (cnt == 0) return false;
        if (cnt < bcnt) { bcnt = cnt; bt = t; }
      }
      assigned[bt] = 1;
      for (int i = 0; i < N; ++i) {
        if (!feas_agent(bt, i)) continue;
        if (hk_hit) return false;
        wm_set(A[i], (size_t)bt);
        if (dfs(left - 1)) return true;
        wm_clear(A[i], (size_t)bt);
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
    bool violated = false;
    for (int i = 0; i < N; ++i) {
      if (wm_count(A[i]) == 0) continue;
      R.hk_calls++;
      int c = hk_exact_g(dst[i], dtt, A[i], M, nullptr, memo[i], &R.max_k, hk_dl);
      if (c == HK_UNKNOWN) { R.outcome = "undecided_hk_limit"; R.hk_unknown++; return R; }
      if (c == HK_TIMEOUT) { R.outcome = "undecided_timeout"; return R; }
      if (c > T) {
        violated = true;
        WMask S = A[i];
        for (int t = 0; t < M; ++t) {
          if (!wm_test(S, (size_t)t) || wm_count(S) <= 1) continue;
          WMask S2 = S;
          wm_clear(S2, (size_t)t);
          R.hk_calls++;
          int hs = hk_exact_g(dst[i], dtt, S2, M, nullptr, memo[i], &R.max_k, hk_dl);
          if (hs == HK_TIMEOUT) { R.outcome = "undecided_timeout"; return R; }
          if (hs != HK_UNKNOWN && hs > T) S = S2;
        }
        nogood[i].push_back(S);
        R.cut_list.push_back({i, S});
        R.cuts++;
      }
      if (expired()) { R.outcome = "undecided_timeout"; return R; }
    }
    if (!violated) {
      R.outcome = "relaxation_feasible";
      R.routes.assign(N, {});
      R.route_cost.assign(N, 0);
      for (int i = 0; i < N; ++i)
        if (wm_count(A[i]) > 0) {
          R.hk_calls++;
          R.route_cost[i] =
              hk_exact_g(dst[i], dtt, A[i], M, &R.routes[i], memo[i], &R.max_k, hk_dl);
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

static RouteJudge route_judge(int N, int M, const vector<vector<int>>& dst,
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
  while (R.iters < iter_cap) {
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
    auto feas_agent = [&](int t, int i) -> bool {
      if (!((allowed[t] >> i) & 1ULL)) return false;
      if (A[i] & pairbad[i][t]) return false;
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
      if (left == 0) return true;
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
        if (!feas_agent(bt, i)) continue;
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
    bool violated = false;
    for (int i = 0; i < N; ++i) {
      if (!A[i]) continue;
      R.hk_calls++;
      int c = exact_cost(i, A[i], nullptr);
      if (c == HK_UNKNOWN) { R.outcome = "undecided_hk_limit"; R.hk_unknown++; return R; }
      if (c == HK_TIMEOUT) { R.outcome = "undecided_timeout"; return R; }
      if (c > T) {
        violated = true;
        uint64_t S = A[i];
        for (int t = 0; t < M; ++t) {
          uint64_t bit = 1ULL << t;
          if (!(S & bit) || __builtin_popcountll(S) <= 1) continue;
          R.hk_calls++;
          int hs = exact_cost(i, S & ~bit, nullptr);
          if (hs == HK_TIMEOUT) { R.outcome = "undecided_timeout"; return R; }
          if (hs != HK_UNKNOWN && hs > T) S &= ~bit;
        }
        nogood[i].push_back(S);
        R.cut_list.push_back({i, S});
        R.cuts++;
      }
      if (expired()) { R.outcome = "undecided_timeout"; return R; }
    }
    if (!violated) {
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

static vector<int> bfs_dist(Graph* G, Vertex* s) {
  vector<int> d(G->V.size(), -1);
  std::queue<Vertex*> q;
  q.push(s);
  d[s->id] = 0;
  while (!q.empty()) {
    Vertex* u = q.front();
    q.pop();
    for (Vertex* w : u->neighbor)
      if (d[w->id] < 0) { d[w->id] = d[u->id] + 1; q.push(w); }
  }
  return d;
}


static int brute_hp(const vector<int>& dst_i, const vector<vector<int>>& dtt,
                    vector<int> ts) {
  if (ts.empty()) return 0;
  std::sort(ts.begin(), ts.end());
  int best = BIG;
  do {
    long c = dst_i[ts[0]];
    if (c < 0) continue;
    bool ok = true;
    for (size_t j = 1; j < ts.size(); ++j) {
      int leg = dtt[ts[j - 1]][ts[j]];
      if (leg < 0) { ok = false; break; }
      c += leg;
    }
    if (ok) best = std::min(best, (int)std::min<long>(c, BIG));
  } while (std::next_permutation(ts.begin(), ts.end()));
  return best;
}

static int run_route_selftest() {
  int fails = 0;
  auto check = [&](bool ok, const char* what) {
    printf("%s: %s\n", ok ? "PASS" : "FAIL", what);
    if (!ok) fails++;
  };
  auto build = [&](const vector<std::string>& rows,
                   const vector<std::pair<int, int>>& sy,
                   const vector<std::pair<int, int>>& ty, vector<vector<int>>& dst,
                   vector<vector<int>>& dtt) {
    Graph* G = load_graph(rows);
    Config s = make_config(G, sy), t = make_config(G, ty);
    int N = (int)s.size(), M = (int)t.size();
    dst.assign(N, vector<int>(M, -1));
    dtt.assign(M, vector<int>(M, -1));
    vector<vector<int>> td;
    for (Vertex* v : t) td.push_back(v ? bfs_dist(G, v) : vector<int>());
    for (int i = 0; i < N; ++i)
      for (int m = 0; m < M; ++m)
        dst[i][m] = (s[i] && t[m]) ? td[m][s[i]->id] : -1;
    for (int u = 0; u < M; ++u)
      for (int v = 0; v < M; ++v)
        dtt[u][v] = (t[u] && t[v]) ? td[u][t[v]->id] : -1;
  };

  auto exact_L = [&](const vector<vector<int>>& dst, const vector<vector<int>>& dtt) {
    int N = (int)dst.size(), M = N ? (int)dst[0].size() : 0;
    if (M == 0) return 0;
    long total = 1;
    for (int m = 0; m < M; ++m) total *= N;
    int best = BIG;
    for (long code = 0; code < total; ++code) {
      long c = code;
      vector<vector<int>> A(N);
      for (int m = 0; m < M; ++m) { A[c % N].push_back(m); c /= N; }
      int mx = 0;
      for (int i = 0; i < N && mx < BIG; ++i)
        mx = std::max(mx, brute_hp(dst[i], dtt, A[i]));
      best = std::min(best, mx);
    }
    return best;
  };

  auto battery = [&](const vector<vector<int>>& dst, const vector<vector<int>>& dtt,
                     const char* name) {
    int L = exact_L(dst, dtt);
    bool ok = true;
    if (L >= BIG) {
      ok = route_judge((int)dst.size(), (int)dst[0].size(), dst, dtt, 100).outcome ==
           "certified_by_route_relaxation";
    } else {
      if (L > 0) {
        RouteJudge r = route_judge((int)dst.size(), (int)dst[0].size(), dst, dtt, L - 1);
        if (r.outcome != "certified_by_route_relaxation") ok = false;
        for (auto& [i, S] : r.cut_list) {
          vector<int> ts;
          for (int t = 0; t < 64; ++t)
            if ((S >> t) & 1ULL) ts.push_back(t);
          if (brute_hp(dst[i], dtt, ts) <= L - 1) ok = false;
        }
      }
      RouteJudge r = route_judge((int)dst.size(), (int)dst[0].size(), dst, dtt, L);
      if (r.outcome != "relaxation_feasible") ok = false;
      if (ok && r.outcome == "relaxation_feasible") {
        vector<char> seen(dst[0].size(), 0);
        size_t tot = 0;
        for (size_t i = 0; i < r.routes.size(); ++i) {
          long leg = 0;
          int cur = -1;
          for (int t : r.routes[i]) {
            leg += (cur < 0 ? dst[i][t] : dtt[cur][t]);
            cur = t;
            if (seen[t]) ok = false;
            seen[t] = 1;
            tot++;
          }
          if (leg != r.route_cost[i] || leg > L) ok = false;
        }
        if (tot != dst[0].size()) ok = false;
      }
    }
    check(ok, name);
  };

  vector<std::string> open5{".....", ".....", ".....", ".....", "....."};
  {
    vector<vector<int>> dst(2, vector<int>()), dtt;
    RouteJudge r = route_judge(2, 0, dst, dtt, 0);
    check(r.outcome == "relaxation_feasible", "boundary M=0 -> feasible, empty routes");
  }
  {
    vector<vector<int>> dst, dtt;
    build(open5, {{0, 0}}, {{0, 4}, {4, 4}, {4, 0}}, dst, dtt);
    battery(dst, dtt, "boundary N=1 exact TSP-path agreement");
  }
  {
    vector<vector<int>> dst, dtt;
    build(open5, {{0, 0}, {0, 1}}, {{4, 4}}, dst, dtt);
    check(route_judge(2, 1, dst, dtt, 3).outcome == "certified_by_route_relaxation",
          "boundary singleton-only infeasibility (all dst > T)");
  }
  {
    vector<vector<int>> dst, dtt;
    build(open5, {{2, 0}, {2, 4}}, {{0, 0}, {4, 0}}, dst, dtt);
    battery(dst, dtt, "boundary pair-conflict split agreement");
  }
  {
    vector<vector<int>> dst, dtt;
    build(open5, {{0, 0}, {4, 4}}, {{0, 4}, {4, 0}}, dst, dtt);
    battery(dst, dtt, "boundary symmetric multi-optimal agreement");
  }
  {
    vector<std::string> walled{".....", ".....", "@@@@@", ".....", "....."};
    vector<vector<int>> dst, dtt;
    build(walled, {{0, 0}, {0, 4}}, {{4, 2}}, dst, dtt);
    battery(dst, dtt, "boundary unreachable target -> certified at any T");
  }
  {
    std::mt19937 rng(20260816);
    bool ok = true;
    for (int c = 0; c < 20 && ok; ++c) {
      int R = 8, C = 8, N = 2 + (int)(rng() % 2), M = 3 + (int)(rng() % 4);
      vector<std::string> rows(R, std::string(C, '.'));
      if (c % 2)
        for (int k = 0; k < 8; ++k) rows[rng() % R][rng() % C] = '@';
      std::set<std::pair<int, int>> used;
      auto pick = [&]() {
        while (true) {
          int y = rng() % R, x = rng() % C;
          if (rows[y][x] == '.' && !used.count({y, x})) {
            used.insert({y, x});
            return std::pair<int, int>{y, x};
          }
        }
      };
      vector<std::pair<int, int>> sy, ty;
      for (int i = 0; i < N; ++i) sy.push_back(pick());
      for (int m = 0; m < M; ++m) ty.push_back(pick());
      vector<vector<int>> dst, dtt;
      build(rows, sy, ty, dst, dtt);
      int L = exact_L(dst, dtt);
      if (L >= BIG) {
        if (route_judge(N, M, dst, dtt, 100).outcome != "certified_by_route_relaxation")
          ok = false;
        continue;
      }
      if (L > 0 &&
          route_judge(N, M, dst, dtt, L - 1).outcome != "certified_by_route_relaxation")
        ok = false;
      if (route_judge(N, M, dst, dtt, L).outcome != "relaxation_feasible") ok = false;
    }
    check(ok, "20 randomized small instances vs exhaustive enumeration");
  }

  {
    vector<vector<int>> dst, dtt;
    build(open5, {{2, 0}, {2, 4}}, {{0, 0}, {4, 0}}, dst, dtt);
    RouteJudge r = route_judge(2, 2, dst, dtt, 6, 10000, 5000000, 0.0);
    check(r.outcome == "undecided_timeout", "forced deadline=0 -> undecided_timeout");
  }
  {
    vector<vector<int>> dst, dtt;
    build(open5, {{2, 0}, {2, 4}}, {{0, 0}, {4, 0}}, dst, dtt);
    RouteJudge r = route_judge(2, 2, dst, dtt, 6, 0);
    check(r.outcome == "undecided_iteration_cap",
          "forced iter_cap=0 -> undecided_iteration_cap");
  }
  {
    vector<std::pair<int, int>> sy{{0, 0}}, ty;
    for (int y = 0; y < 5 && (int)ty.size() < 21; ++y)
      for (int x = 0; x < 5 && (int)ty.size() < 21; ++x)
        if (!(y == 0 && x == 0)) ty.push_back({y, x});
    vector<vector<int>> dst, dtt;
    build(open5, sy, ty, dst, dtt);
    RouteJudge r = route_judge(1, 21, dst, dtt, 10000);
    check(r.outcome == "undecided_hk_limit" && r.hk_unknown >= 1 && r.max_k >= 21,
          "forced M=21 single agent -> undecided_hk_limit (never feasible/certified)");
  }

  {


    vector<std::pair<int, int>> sy{{0, 0}}, ty;
    for (int y = 0; y < 5 && (int)ty.size() < 16; ++y)
      for (int x = 0; x < 5 && (int)ty.size() < 16; ++x)
        if (!(y == 0 && x == 0)) ty.push_back({y, x});
    vector<vector<int>> dst, dtt;
    build(open5, sy, ty, dst, dtt);
    RouteJudge rt = route_judge(1, 16, dst, dtt, 10000, 10000, 5000000, 0.0);
    RouteJudge rf = route_judge(1, 16, dst, dtt, 10000);
    check(rt.outcome == "undecided_timeout" && rf.outcome == "relaxation_feasible",
          "forced HK-internal deadline -> undecided_timeout; no deadline -> feasible");
  }
  {
    vector<std::pair<int, int>> sy{{0, 0}}, ty;
    for (int y = 0; y < 5 && (int)ty.size() < 21; ++y)
      for (int x = 0; x < 5 && (int)ty.size() < 21; ++x)
        if (!(y == 0 && x == 0)) ty.push_back({y, x});
    vector<vector<int>> dst, dtt;
    build(open5, sy, ty, dst, dtt);
    RouteJudge r = route_judge(1, 21, dst, dtt, 10000, 10000, 5000000, 1e9);
    check(r.outcome == "undecided_hk_limit",
          "forced k=21 with huge deadline -> still undecided_hk_limit (structural)");
  }

  {
    bool ok = true;
    for (int M : {80, 96, 128}) {
      WMask w = wm_zero((size_t)M);
      vector<int> bits;
      for (int b : {63, 64, 65, 95, 96, 127})
        if (b < M) bits.push_back(b);
      for (int b : bits) wm_set(w, (size_t)b);
      ok &= wm_tail_ok(w, (size_t)M);
      vector<int> seen;
      for (int t = 0; t < M; ++t)
        if (wm_test(w, (size_t)t)) seen.push_back(t);
      ok &= seen == bits;
      ok &= (int)wm_count(w) == (int)bits.size();
      for (int b : bits) wm_clear(w, (size_t)b);
      ok &= wm_count(w) == 0 && wm_tail_ok(w, (size_t)M);
      WMask a = wm_zero((size_t)M), bmask = wm_zero((size_t)M);
      wm_set(a, 63); wm_set(a, (size_t)std::min(64, M - 1));
      wm_set(bmask, (size_t)std::min(64, M - 1));
      ok &= wm_any_and(a, bmask) && wm_subset(bmask, a) && !wm_subset(a, bmask);
    }
    check(ok, "wide boundary bits 63/64/65/95/96/127 + tail canonicalization");
  }
  {
    std::mt19937 rng(20260817);
    bool ok = true;
    for (int c = 0; c < 20 && ok; ++c) {
      int Rr = 8, Cc = 8, Nn = 2 + (int)(rng() % 3), Mm = 3 + (int)(rng() % 6);
      vector<std::string> rows(Rr, std::string(Cc, '.'));
      if (c % 2)
        for (int k = 0; k < 8; ++k) rows[rng() % Rr][rng() % Cc] = '@';
      std::set<std::pair<int, int>> used;
      auto pick = [&]() {
        while (true) {
          int y = rng() % Rr, x = rng() % Cc;
          if (rows[y][x] == '.' && !used.count({y, x})) {
            used.insert({y, x});
            return std::pair<int, int>{y, x};
          }
        }
      };
      vector<std::pair<int, int>> sy, ty;
      for (int i = 0; i < Nn; ++i) sy.push_back(pick());
      for (int m = 0; m < Mm; ++m) ty.push_back(pick());
      vector<vector<int>> dst, dtt;
      build(rows, sy, ty, dst, dtt);
      for (int T = 0; T <= 24; T += 3) {
        RouteJudge a = route_judge(Nn, Mm, dst, dtt, T);
        RouteJudgeG b = route_judge_g(Nn, Mm, dst, dtt, T);
        if (a.outcome != b.outcome || a.iters != b.iters || a.cuts != b.cuts ||
            a.master_nodes != b.master_nodes || a.routes != b.routes ||
            a.route_cost != b.route_cost)
          ok = false;
      }
    }
    check(ok, "wide vs narrow W<=64 parity (outcome/iters/cuts/nodes/witness), 20x9 thresholds");
  }
  {


    vector<std::string> g(19, std::string(18, '.'));
    vector<std::pair<int, int>> sy, ty;
    for (int r = 0; r < 4; ++r) {
      sy.push_back({6 * r, 0});
      for (int x = 1; x <= 17; ++x) ty.push_back({6 * r, x});
    }
    vector<vector<int>> dst, dtt;
    build(g, sy, ty, dst, dtt);
    RouteJudgeG rf = route_judge_g(4, 68, dst, dtt, 17);
    RouteJudgeG rc = route_judge_g(4, 68, dst, dtt, 16);
    bool ok = rf.outcome == "relaxation_feasible" &&
              rc.outcome == "certified_by_route_relaxation";
    if (ok) {
      vector<char> seen(68, 0);
      long tot = 0;
      for (int i = 0; i < 4 && ok; ++i) {
        long leg = 0;
        int cur = -1;
        for (int t : rf.routes[i]) {
          leg += (cur < 0 ? dst[i][t] : dtt[cur][t]);
          cur = t;
          if (seen[t]) ok = false;
          seen[t] = 1;
          tot++;
        }
        if (leg != rf.route_cost[i] || leg > 17) ok = false;
      }
      if (tot != 68) ok = false;
    }
    check(ok, "wide W=68 analytic corridors: feasible at L=17, certified at 16, witness valid");
  }
  {
    vector<std::string> g(19, std::string(18, '.'));
    vector<std::pair<int, int>> sy, ty;
    for (int r = 0; r < 4; ++r) {
      sy.push_back({6 * r, 0});
      for (int x = 1; x <= 17; ++x) ty.push_back({6 * r, x});
    }
    vector<vector<int>> dst, dtt;
    build(g, sy, ty, dst, dtt);
    RouteJudgeG a = route_judge_g(4, 68, dst, dtt, 17);
    RouteJudgeG b = route_judge_g(4, 68, dst, dtt, 17);
    check(a.outcome == b.outcome && a.iters == b.iters && a.cuts == b.cuts &&
              a.master_nodes == b.master_nodes && a.routes == b.routes &&
              a.route_cost == b.route_cost && a.hk_calls == b.hk_calls,
          "wide determinism: two identical runs, identical non-time fields");
  }

  {
    bool ok = true;
    WMask am = wm_zero(500);
    vector<int> bits{63, 64, 65, 127, 128, 255, 256, 499};
    for (int b : bits) wm_set(am, (size_t)b);
    ok &= wm_tail_ok(am, 500) && (int)wm_count(am) == (int)bits.size();
    vector<int> seen;
    for (int i = 0; i < 500; ++i)
      if (wm_test(am, (size_t)i)) seen.push_back(i);
    ok &= seen == bits;
    for (int b : bits) wm_clear(am, (size_t)b);
    ok &= wm_count(am) == 0 && wm_tail_ok(am, 500);
    check(ok, "agent-mask boundary bits 63/64/65/127/128/255/256/499 on N=500");
  }
  {

    vector<std::string> g(100, std::string(3, '.'));
    vector<std::pair<int, int>> sy, ty;
    for (int r = 0; r < 100; ++r) { sy.push_back({r, 0}); ty.push_back({r, 2}); }
    vector<vector<int>> dst, dtt;
    build(g, sy, ty, dst, dtt);
    RouteJudgeG rf = route_judge_g(100, 100, dst, dtt, 2);
    RouteJudgeG rc = route_judge_g(100, 100, dst, dtt, 1);
    bool ok = rf.outcome == "relaxation_feasible" &&
              rc.outcome == "certified_by_route_relaxation";
    if (ok) {
      vector<char> seen(100, 0);
      long tot = 0;
      for (int i = 0; i < 100 && ok; ++i) {
        long leg = 0; int cur = -1;
        for (int t : rf.routes[i]) {
          leg += (cur < 0 ? dst[i][t] : dtt[cur][t]);
          cur = t;
          if (seen[t]) ok = false;
          seen[t] = 1; tot++;
        }
        if (leg != rf.route_cost[i] || leg > 2) ok = false;
      }
      if (tot != 100) ok = false;
    }
    ok = ok && rf.dom_mean > 0 && rf.dom_max >= 1;
    check(ok, "wide-agent N=100 analytic: feasible at L=2, certified at 1, witness valid");
  }
  {
    vector<std::string> g(100, std::string(3, '.'));
    vector<std::pair<int, int>> sy, ty;
    for (int r = 0; r < 100; ++r) { sy.push_back({r, 0}); ty.push_back({r, 2}); }
    vector<vector<int>> dst, dtt;
    build(g, sy, ty, dst, dtt);
    RouteJudgeG a = route_judge_g(100, 100, dst, dtt, 2);
    RouteJudgeG b = route_judge_g(100, 100, dst, dtt, 2);
    check(a.outcome == b.outcome && a.routes == b.routes &&
              a.master_nodes == b.master_nodes && a.hk_calls == b.hk_calls,
          "wide-agent determinism: identical runs, identical non-time fields");
  }
  printf(fails == 0 ? "route_selftest: ALL PASS\n" : "route_selftest: %d FAILURE(S)\n",
         fails);
  return fails == 0 ? 0 : 1;
}


static uint64_t plan_fingerprint(const vector<Config>& p) {
  uint64_t h = 0xcbf29ce484222325ULL;
  auto mix = [&](uint64_t v) { h ^= v; h *= 0x100000001b3ULL; };
  for (const Config& c : p) {
    for (Vertex* v : c) mix((uint64_t)v->id + 1);
    mix(0xFFFFFFFFULL);
  }
  return h;
}


static int run_route_loop_dev(bool with_time = true) {
  const char* path = "data/movingai-mapf/warehouse-10-20-10-2-1/warehouse-10-20-10-2-1.map";
  Graph* G = new Graph(path);
  if (G->V.empty()) { fprintf(stderr, "route_loop_dev: map load fail\n"); return 1; }
  std::vector<char> vis(G->V.size(), 0);
  std::queue<Vertex*> bq;
  bq.push(G->V[0]);
  vis[G->V[0]->id] = 1;
  long nR = 0;
  while (!bq.empty()) {
    Vertex* u = bq.front();
    bq.pop();
    nR++;
    for (Vertex* w : u->neighbor)
      if (!vis[w->id]) { vis[w->id] = 1; bq.push(w); }
  }
  std::ifstream df("results/pilot/e_windows_dump.txt");
  if (!df) { fprintf(stderr, "route_loop_dev: missing dump\n"); return 1; }
  const int ITER_CAP = 10;
  const double WALL_CAP_S = 1.0;
  std::string tok;
  while (df >> tok) {
    if (tok != "WIN") return 1;
    int seed, win, idx, W, U0, L0;
    df >> seed >> win >> idx >> W >> U0 >> L0;
    df >> tok;
    vector<std::pair<int, int>> py, ty;
    for (int i = 0; i < 30; ++i) { int y, x; df >> y >> x; py.push_back({y, x}); }
    df >> tok;
    for (int i = 0; i < W; ++i) { int y, x; df >> y >> x; ty.push_back({y, x}); }
    Config s = make_config(G, py), t = make_config(G, ty);
    const int N = 30, M = W;
    uint64_t master_e = pg_key(0xE5EED5EEDULL, 'E', (uint64_t)seed, 0);

    uint32_t s1 = (uint32_t)pg_key(master_e, 'C', (uint64_t)idx, (uint64_t)W);
    uint32_t s2 = (uint32_t)pg_key(master_e, 'T', (uint64_t)idx, (uint64_t)W);
    CovLaCAM P1(G, s, t, "coverage", (int)(s1 & 0x7fffffff));
    P1.use_pibt = true;
    P1.heuristic = "max_amst";
    auto route = P1.greedy_route_seed((int)(20 * nR));
    CovLaCAM P2(G, s, t, "coverage", (int)(s2 & 0x7fffffff));
    P2.use_pibt = true;
    P2.heuristic = "max_amst";
    auto tour = P2.searched_route_seed((int)(20 * nR), 8);
    int U = -1;
    vector<Config> inc;
    if (route.first >= 0) { U = route.first; inc = route.second; }
    if (tour.first >= 0 && (U < 0 || tour.first < U)) { U = tour.first; inc = tour.second; }
    if (U != U0) { fprintf(stderr, "route_loop_dev: seed U mismatch -- ABORT\n"); return 1; }

    auto td0 = std::chrono::steady_clock::now();
    vector<vector<int>> dst(N, vector<int>(M)), dtt(M, vector<int>(M));
    {
      vector<vector<int>> td;
      for (Vertex* v : t) td.push_back(bfs_dist(G, v));
      for (int i = 0; i < N; ++i)
        for (int m = 0; m < M; ++m) dst[i][m] = td[m][s[i]->id];
      for (int u = 0; u < M; ++u)
        for (int v = 0; v < M; ++v) dtt[u][v] = td[u][t[v]->id];
    }
    auto td1 = std::chrono::steady_clock::now();
    CovLaCAM PVal(G, s, t, "coverage", 0);
    double judge_ms = 0, exec_ms = 0, valid_ms = 0;
    int adopts = 0, iter = 0;
    std::string terminal = "unresolved";
    auto w0 = std::chrono::steady_clock::now();
    while (iter < ITER_CAP) {
      double wall = std::chrono::duration<double>(std::chrono::steady_clock::now() - w0).count();
      if (wall > WALL_CAP_S) { terminal = "timeout"; break; }
      iter++;
      auto j0 = std::chrono::steady_clock::now();
      RouteJudge R = route_judge(N, M, dst, dtt, U - 1);
      auto j1 = std::chrono::steady_clock::now();
      judge_ms += std::chrono::duration<double, std::milli>(j1 - j0).count();
      if (R.outcome == "certified_by_route_relaxation") { terminal = "optimal"; break; }
      if (judge_undecided(R.outcome)) { terminal = R.outcome; break; }
      uint64_t fp_before = plan_fingerprint(inc);

      uint32_t hs = (uint32_t)pg_key(master_e, 'C', (uint64_t)idx, (uint64_t)W);
      auto e0 = std::chrono::steady_clock::now();
      CovLaCAM PC(G, s, t, "coverage", (int)(hs & 0x7fffffff));
      PC.use_pibt = true;
      PC.heuristic = "max_amst";
      auto cand = PC.execute_routes(R.routes, U - 1);
      auto e1 = std::chrono::steady_clock::now();
      exec_ms += std::chrono::duration<double, std::milli>(e1 - e0).count();
      if (cand.first < 0) {
        if (plan_fingerprint(inc) != fp_before) {
          fprintf(stderr, "route_loop_dev: INVARIANCE VIOLATION -- ABORT\n");
          return 1;
        }
        printf("LOOPROW %d %d %d %d nonimproving_horizon\n", seed, win, iter, U);
        terminal = "unresolved_nonimproving";
        break;
      }
      auto v0 = std::chrono::steady_clock::now();
      bool valid = PVal.validate_plan_w(cand.first, cand.second);
      auto v1 = std::chrono::steady_clock::now();
      valid_ms += std::chrono::duration<double, std::milli>(v1 - v0).count();
      if (!valid) {
        fprintf(stderr, "route_loop_dev: INVALID CANDIDATE (correctness failure) -- ABORT\n");
        return 1;
      }
      int Uc = (int)cand.second.size() - 1;
      if (Uc != cand.first) {
        fprintf(stderr, "route_loop_dev: makespan recompute mismatch -- ABORT\n");
        return 1;
      }
      if (Uc < U) {
        printf("LOOPROW %d %d %d %d improved %d\n", seed, win, iter, U, Uc);
        U = Uc;
        inc = cand.second;
        adopts++;
        continue;
      }
      if (plan_fingerprint(inc) != fp_before) {
        fprintf(stderr, "route_loop_dev: INVARIANCE VIOLATION -- ABORT\n");
        return 1;
      }
      printf("LOOPROW %d %d %d %d %s %d\n", seed, win, iter, U,
             Uc == U ? "equal" : "worse", Uc);
      terminal = "unresolved_nonimproving";
      break;
    }
    double d_ms = std::chrono::duration<double, std::milli>(td1 - td0).count();
    if (with_time)
      printf("LOOPRES %d %d %d %s %d %d %d %.3f %.3f %.3f %.3f\n", seed, win, idx,
             terminal.c_str(), U, U0 - U, adopts, d_ms, judge_ms, exec_ms, valid_ms);
    else
      printf("LOOPRES %d %d %d %s %d %d %d\n", seed, win, idx, terminal.c_str(), U,
             U0 - U, adopts);
  }
  return 0;
}


struct HoldoutMapDef { const char* key; const char* path; };
static const HoldoutMapDef HOLDOUT_MAPS[4] = {
    {"warehouse", "data/movingai-mapf/warehouse-10-20-10-2-1/warehouse-10-20-10-2-1.map"},
    {"room", "data/movingai-mapf/room-64-64-8/room-64-64-8.map"},
    {"random", "data/movingai-mapf/random-64-64-20/random-64-64-20.map"},
    {"den520d", "data/movingai-mapf/den520d/den520d.map"},
};


static int run_holdout_manifest(int SEED0 = 10000, int NSEEDS = 30,
                                const char* out = "results/holdout/holdout_manifest.txt") {
  const HoldoutMapDef* MAPS = HOLDOUT_MAPS;
  const int N = 30, TOT = 120, NCLUST = 6, W = 40;
  std::string out_path = out;
  std::string tmp_path = out_path + ".tmp";
  std::ofstream mf(tmp_path);
  if (!mf) { fprintf(stderr, "holdout_manifest: cannot open %s\n", tmp_path.c_str()); return 1; }
  long windows = 0, seed_fail = 0;
  for (int mi = 0; mi < 4; ++mi) {
    Graph* G = new Graph(MAPS[mi].path);
    if (G->V.empty()) { fprintf(stderr, "holdout_manifest: load fail %s\n", MAPS[mi].path); return 1; }
    vector<Vertex*> R = pg_largest_component(G);
    if ((int)R.size() < N + TOT) { fprintf(stderr, "holdout_manifest: component too small\n"); return 1; }
    uint64_t master_h = pg_key(0x40D0072026ULL, 'H', (uint64_t)mi, 0);
    for (int seed = SEED0; seed < SEED0 + NSEEDS; ++seed) {

      vector<Vertex*> RR = R;
      std::mt19937 pr((uint32_t)pg_key(master_h, 'P', (uint64_t)seed, 0));
      std::shuffle(RR.begin(), RR.end(), pr);
      Config starts;
      std::set<int> used;
      for (int i = 0; i < N; ++i) { starts.push_back(RR[i]); used.insert(RR[i]->id); }
      vector<Vertex*> centers;
      for (int c = 0, i = N; c < NCLUST; ++c, ++i) centers.push_back(RR[i]);
      vector<Vertex*> pool;
      {
        std::mt19937 qr((uint32_t)pg_key(master_h, 'Q', (uint64_t)seed, 0));
        int guard = 0;
        while ((int)pool.size() < TOT && guard++ < TOT * 200) {
          Vertex* v = centers[qr() % centers.size()];
          int steps = qr() % 6;
          for (int s2 = 0; s2 < steps; ++s2)
            if (!v->neighbor.empty()) v = v->neighbor[qr() % v->neighbor.size()];
          if (!used.count(v->id)) { pool.push_back(v); used.insert(v->id); }
        }
        for (Vertex* v : R) {
          if ((int)pool.size() >= TOT) break;
          if (!used.count(v->id)) { pool.push_back(v); used.insert(v->id); }
        }
      }
      if ((int)pool.size() < TOT) {
        mf << "RUNFAIL " << MAPS[mi].key << " " << seed << " pool_short\n";
        seed_fail += 3;
        windows += 3;
        continue;
      }

      {
        std::set<int> ids;
        bool ok = true;
        for (Vertex* v : starts) ok &= ids.insert(v->id).second;
        for (Vertex* v : pool) ok &= ids.insert(v->id).second;
        std::set<int> comp;
        for (Vertex* v : R) comp.insert(v->id);
        for (Vertex* v : starts) ok &= comp.count(v->id) > 0;
        for (Vertex* v : pool) ok &= comp.count(v->id) > 0;
        if (!ok) { fprintf(stderr, "holdout_manifest: INVARIANT VIOLATION -- ABORT\n"); return 1; }
      }
      Config pos = starts;
      bool run_dead = false;
      for (int win = 0; win < 3; ++win) {
        int idx = win * W;
        Config wt(pool.begin() + idx, pool.begin() + idx + W);
        if (run_dead) {
          mf << "WINFAIL " << MAPS[mi].key << " " << seed << " " << win << " dependent_seed_fail\n";
          seed_fail++;
          windows++;
          continue;
        }
        uint32_t s1 = (uint32_t)pg_key(master_h, 'C', (uint64_t)(seed * 1000 + idx), (uint64_t)W);
        uint32_t s2 = (uint32_t)pg_key(master_h, 'T', (uint64_t)(seed * 1000 + idx), (uint64_t)W);
        CovLaCAM P1(G, pos, wt, "coverage", (int)(s1 & 0x7fffffff));
        P1.use_pibt = true;
        P1.heuristic = "max_amst";
        auto route = P1.greedy_route_seed(20 * (int)R.size());
        CovLaCAM P2(G, pos, wt, "coverage", (int)(s2 & 0x7fffffff));
        P2.use_pibt = true;
        P2.heuristic = "max_amst";
        auto tour = P2.searched_route_seed(20 * (int)R.size(), 8);
        int U = -1;
        const vector<Config>* plan = nullptr;
        if (route.first >= 0) { U = route.first; plan = &route.second; }
        if (tour.first >= 0 && (U < 0 || tour.first < U)) { U = tour.first; plan = &tour.second; }
        if (U < 0) {
          mf << "WINFAIL " << MAPS[mi].key << " " << seed << " " << win << " seed_fail\n";
          seed_fail++;
          windows++;
          run_dead = true;
          continue;
        }
        uint32_t vs = (uint32_t)pg_key(master_h, 'V', (uint64_t)(seed * 1000 + idx), (uint64_t)W);
        CovLaCAM PV(G, pos, wt, "coverage", (int)(vs & 0x7fffffff), false, &P1.D);
        PV.use_pibt = true;
        if (!PV.validate_plan_w(U, *plan)) {
          fprintf(stderr, "holdout_manifest: seed plan FAILED VALIDATION -- ABORT\n");
          return 1;
        }
        WMask S0 = PV.cover_w(pos);
        int L = std::max({PV.h_bottleneck_w(pos, S0), PV.h_pack_w(S0), PV.h_amst_w(pos, S0)});
        if (L > U) { fprintf(stderr, "holdout_manifest: ADMISSIBILITY VIOLATION -- ABORT\n"); return 1; }
        PilotInstance inst;
        inst.starts = pos;
        inst.targets = wt;
        mf << "WIN " << MAPS[mi].key << " " << seed << " " << win << " " << idx << " "
           << W << " " << U << " " << L << " " << pg_fingerprint(inst) << "\n";
        mf << "POS";
        for (Vertex* v : pos) mf << " " << (v->index / G->width) << " " << (v->index % G->width);
        mf << "\nTGT";
        for (Vertex* v : wt) mf << " " << (v->index / G->width) << " " << (v->index % G->width);
        mf << "\n";
        windows++;
        pos = plan->back();
      }
    }
    fprintf(stderr, "holdout_manifest: %s done\n", MAPS[mi].key);
  }
  mf.flush();
  bool ok = mf.good();
  mf.close();
  if (!ok || windows != 4L * NSEEDS * 3) {
    fprintf(stderr, "holdout_manifest: incomplete (%ld windows) -- canonical untouched\n", windows);
    return 1;
  }
  if (std::rename(tmp_path.c_str(), out_path.c_str()) != 0) {
    fprintf(stderr, "holdout_manifest: atomic rename failed\n");
    return 1;
  }
  printf("holdout_manifest: %ld windows (seed_fail %ld) -> %s\n", windows, seed_fail,
         out_path.c_str());
  return 0;
}


struct HJob {
  int widx = -1, mi = 0, U = 0, W = 0;
  vector<vector<int>> dst, dtt;
  Config pos, wt;
  std::chrono::steady_clock::time_point enq;
};
struct HRes {
  std::string outcome = "not_run";
  long iters = 0, cuts = 0, nodes = 0;
  int max_load = 0, hk_unknown = 0, max_k = 0, cpu = -1, cold_match = 1;
  double queue_ms = 0, judge_ms = 0, arrival_ms = 0, cold_dbuild_ms = 0,
         cold_judge_ms = 0;
};

static int run_holdout_exec(const char* manifest_path, const char* out_path,
                            int disp_cpu, int verif_cpu) {
  const double JUDGE_DEADLINE_MS = 1000.0;
  {
    cpu_set_t cs;
    CPU_ZERO(&cs);
    CPU_SET(disp_cpu, &cs);
    pthread_setaffinity_np(pthread_self(), sizeof(cs), &cs);
    if (sched_getcpu() != disp_cpu) {
      fprintf(stderr, "holdout_exec: dispatcher CPU mismatch -- ABORT\n");
      return 1;
    }
  }
  Graph* GM[4];
  vector<Vertex*> RM[4];
  for (int mi = 0; mi < 4; ++mi) {
    GM[mi] = new Graph(HOLDOUT_MAPS[mi].path);
    if (GM[mi]->V.empty()) { fprintf(stderr, "holdout_exec: map load fail\n"); return 1; }
    RM[mi] = pg_largest_component(GM[mi]);
  }
  struct Win {
    int mi, seed, win, idx, W, U, L;
    std::string fp;
    vector<std::pair<int, int>> pos, tgt;
  };
  vector<Win> wins;
  {
    std::ifstream mf(manifest_path);
    if (!mf) { fprintf(stderr, "holdout_exec: missing manifest %s\n", manifest_path); return 1; }
    std::string line;
    while (std::getline(mf, line)) {
      if (line.rfind("WIN ", 0) != 0) {
        if (line.rfind("RUNFAIL", 0) == 0 || line.rfind("WINFAIL", 0) == 0) continue;
        if (line.rfind("POS", 0) == 0 || line.rfind("TGT", 0) == 0) continue;
        if (line.empty()) continue;
        fprintf(stderr, "holdout_exec: unexpected manifest line -- ABORT\n");
        return 1;
      }
      std::istringstream ss(line.substr(4));
      Win w;
      std::string mkey;
      ss >> mkey >> w.seed >> w.win >> w.idx >> w.W >> w.U >> w.L >> w.fp;
      w.mi = -1;
      for (int k = 0; k < 4; ++k)
        if (mkey == HOLDOUT_MAPS[k].key) w.mi = k;
      if (w.mi < 0) { fprintf(stderr, "holdout_exec: unknown map -- ABORT\n"); return 1; }
      std::string pl, tl, tag;
      std::getline(mf, pl);
      std::getline(mf, tl);
      std::istringstream ps(pl), ts(tl);
      ps >> tag;
      for (int i = 0; i < 30; ++i) { int y, x; ps >> y >> x; w.pos.push_back({y, x}); }
      ts >> tag;
      for (int i = 0; i < w.W; ++i) { int y, x; ts >> y >> x; w.tgt.push_back({y, x}); }
      wins.push_back(std::move(w));
    }
  }
  for (size_t k = 1; k < wins.size(); ++k) {
    const Win &a = wins[k - 1], &b = wins[k];
    bool ok = (b.mi > a.mi && b.win == 0) ||
              (b.mi == a.mi && b.seed == a.seed && b.win == a.win + 1) ||
              (b.mi == a.mi && b.seed == a.seed + 1 && a.win == 2 && b.win == 0);
    if (!ok) { fprintf(stderr, "holdout_exec: ORDER VIOLATION -- ABORT\n"); return 1; }
  }

  std::deque<HJob> jq;
  std::mutex jm;
  std::condition_variable jcv;
  bool jdone = false;
  std::atomic<bool> fatal{false};
  vector<HRes> res(wins.size());
  std::atomic<long> completed{0};
  std::thread worker([&]() {
    cpu_set_t cs;
    CPU_ZERO(&cs);
    CPU_SET(verif_cpu, &cs);
    pthread_setaffinity_np(pthread_self(), sizeof(cs), &cs);
    if (sched_getcpu() != verif_cpu) { fatal = true; return; }
    while (true) {
      HJob j;
      {
        std::unique_lock<std::mutex> lk(jm);
        jcv.wait(lk, [&] { return jdone || !jq.empty(); });
        if (jq.empty()) {
          if (jdone) return;
          continue;
        }
        j = std::move(jq.front());
        jq.pop_front();
      }
      HRes& r = res[j.widx];
      auto s0 = std::chrono::steady_clock::now();
      r.queue_ms = std::chrono::duration<double, std::milli>(s0 - j.enq).count();
      RouteJudge R = route_judge(30, j.W, j.dst, j.dtt, j.U - 1, 10000, 5000000,
                                 JUDGE_DEADLINE_MS);
      auto s1 = std::chrono::steady_clock::now();
      r.judge_ms = std::chrono::duration<double, std::milli>(s1 - s0).count();
      r.arrival_ms = std::chrono::duration<double, std::milli>(s1 - j.enq).count();
      r.outcome = R.outcome;
      r.iters = R.iters;
      r.cuts = R.cuts;
      r.nodes = R.master_nodes;
      r.hk_unknown = R.hk_unknown;
      r.max_k = R.max_k;
      if (R.outcome == "relaxation_feasible")
        for (auto& rt : R.routes) r.max_load = std::max(r.max_load, (int)rt.size());
      r.cpu = sched_getcpu();
      if (r.cpu != verif_cpu) { fatal = true; return; }

      auto c0 = std::chrono::steady_clock::now();
      vector<vector<int>> dst2(30, vector<int>(j.W)), dtt2(j.W, vector<int>(j.W));
      {
        vector<vector<int>> td;
        for (Vertex* v : j.wt) td.push_back(bfs_dist(GM[j.mi], v));
        for (int i = 0; i < 30; ++i)
          for (int m = 0; m < j.W; ++m) dst2[i][m] = td[m][j.pos[i]->id];
        for (int u = 0; u < j.W; ++u)
          for (int v = 0; v < j.W; ++v) dtt2[u][v] = td[u][j.wt[v]->id];
      }
      auto c1 = std::chrono::steady_clock::now();
      r.cold_dbuild_ms = std::chrono::duration<double, std::milli>(c1 - c0).count();
      if (dst2 != j.dst || dtt2 != j.dtt) { r.cold_match = 0; fatal = true; return; }
      RouteJudge R2 = route_judge(30, j.W, dst2, dtt2, j.U - 1, 10000, 5000000,
                                  JUDGE_DEADLINE_MS);
      auto c2 = std::chrono::steady_clock::now();
      r.cold_judge_ms = std::chrono::duration<double, std::milli>(c2 - c1).count();
      if (R2.outcome != R.outcome && !judge_undecided(R.outcome) &&
          !judge_undecided(R2.outcome)) {
        r.cold_match = 0;
        fatal = true;
        return;
      }
      completed++;
    }
  });
  std::string tmp_out = out_path;
  std::ofstream csv(tmp_out);
  if (!csv) { fprintf(stderr, "holdout_exec: cannot open %s\n", tmp_out.c_str()); return 1; }
  csv << "map,seed,win,U,L,root_cert,none_decision_ms,extract_ms,"
         "contention_decision_ms,queue_ms,judge_ms,arrival_ms,censored,"
         "judge_outcome,judge_iters,judge_cuts,judge_nodes,max_load,hk_unknown,"
         "max_k,cold_dbuild_ms,cold_judge_ms,cold_match,loop_terminal,"
         "loop_finalU,loop_adopts,loop_iters,loop_ms,disp_cpu,verif_cpu\n";
  auto msf = [](std::chrono::steady_clock::time_point a,
                std::chrono::steady_clock::time_point b) {
    return std::chrono::duration<double, std::milli>(b - a).count();
  };
  long done = 0, enqueued = 0;
  struct DRow {
    double none_ms = 0, extract_ms = 0, cont_ms = 0, loop_ms = 0;
    std::string terminal;
    int finalU = 0, adopts = 0, liter = 0;
    bool root_cert = false;
  };
  vector<DRow> drow(wins.size());
  for (size_t wi = 0; wi < wins.size() && !fatal; ++wi) {
    const Win& w = wins[wi];
    Graph* G = GM[w.mi];
    Config pos = make_config(G, w.pos), wt = make_config(G, w.tgt);
    PilotInstance pin;
    pin.starts = pos;
    pin.targets = wt;
    if (pg_fingerprint(pin) != w.fp) {
      fprintf(stderr, "holdout_exec: FINGERPRINT MISMATCH -- ABORT\n");
      return 1;
    }
    uint64_t master_h = pg_key(0x40D0072026ULL, 'H', (uint64_t)w.mi, 0);
    uint32_t s1 = (uint32_t)pg_key(master_h, 'C', (uint64_t)(w.seed * 1000 + w.idx), (uint64_t)w.W);
    uint32_t s2 = (uint32_t)pg_key(master_h, 'T', (uint64_t)(w.seed * 1000 + w.idx), (uint64_t)w.W);
    DRow& d = drow[wi];

    auto n0 = std::chrono::steady_clock::now();
    int U = -1;
    vector<Config> plan;
    vector<vector<int>> dst(30, vector<int>(w.W)), dtt(w.W, vector<int>(w.W));
    {
      CovLaCAM P1(G, pos, wt, "coverage", (int)(s1 & 0x7fffffff));
      P1.use_pibt = true;
      P1.heuristic = "max_amst";
      auto route = P1.greedy_route_seed(20 * (int)RM[w.mi].size());
      CovLaCAM P2(G, pos, wt, "coverage", (int)(s2 & 0x7fffffff));
      P2.use_pibt = true;
      P2.heuristic = "max_amst";
      auto tour = P2.searched_route_seed(20 * (int)RM[w.mi].size(), 8);
      if (route.first >= 0) { U = route.first; plan = route.second; }
      if (tour.first >= 0 && (U < 0 || tour.first < U)) { U = tour.first; plan = tour.second; }
      if (U != w.U) { fprintf(stderr, "holdout_exec: U MISMATCH -- ABORT\n"); return 1; }
      uint32_t vs = (uint32_t)pg_key(master_h, 'V', (uint64_t)(w.seed * 1000 + w.idx), (uint64_t)w.W);
      CovLaCAM PV(G, pos, wt, "coverage", (int)(vs & 0x7fffffff), false, &P1.D);
      PV.use_pibt = true;
      if (!PV.validate_plan_w(U, plan)) { fprintf(stderr, "holdout_exec: seed invalid -- ABORT\n"); return 1; }
      WMask S0 = PV.cover_w(pos);
      int L = std::max({PV.h_bottleneck_w(pos, S0), PV.h_pack_w(S0), PV.h_amst_w(pos, S0)});
      if (L != w.L) { fprintf(stderr, "holdout_exec: L MISMATCH -- ABORT\n"); return 1; }
      auto e0 = std::chrono::steady_clock::now();
      for (int i = 0; i < 30; ++i)
        for (int m = 0; m < w.W; ++m) dst[i][m] = P1.D[m][pos[i]->id];
      for (int u = 0; u < w.W; ++u)
        for (int v = 0; v < w.W; ++v) dtt[u][v] = P1.D[u][wt[v]->id];
      auto e1 = std::chrono::steady_clock::now();
      d.extract_ms = msf(e0, e1);
    }
    auto n1 = std::chrono::steady_clock::now();
    d.none_ms = msf(n0, n1) - d.extract_ms;
    d.root_cert = (w.L == w.U);

    if (!d.root_cert) {
      HJob j;
      j.widx = (int)wi;
      j.mi = w.mi;
      j.U = w.U;
      j.W = w.W;
      j.dst = dst;
      j.dtt = dtt;
      j.pos = pos;
      j.wt = wt;
      j.enq = std::chrono::steady_clock::now();
      {
        std::lock_guard<std::mutex> lk(jm);
        jq.push_back(std::move(j));
      }
      jcv.notify_one();
      enqueued++;
    }

    {
      auto a0 = std::chrono::steady_clock::now();
      CovLaCAM P1(G, pos, wt, "coverage", (int)(s1 & 0x7fffffff));
      P1.use_pibt = true;
      P1.heuristic = "max_amst";
      auto route = P1.greedy_route_seed(20 * (int)RM[w.mi].size());
      CovLaCAM P2(G, pos, wt, "coverage", (int)(s2 & 0x7fffffff));
      P2.use_pibt = true;
      P2.heuristic = "max_amst";
      auto tour = P2.searched_route_seed(20 * (int)RM[w.mi].size(), 8);
      (void)route;
      (void)tour;
      d.cont_ms = msf(a0, std::chrono::steady_clock::now());
    }

    d.terminal = d.root_cert ? "root_certified" : "unresolved";
    d.finalU = w.U;
    if (!d.root_cert) {
      auto l0 = std::chrono::steady_clock::now();
      int Ucur = w.U;
      vector<Config> inc = plan;
      while (d.liter < 10) {
        double el = msf(l0, std::chrono::steady_clock::now());
        if (el > 1000.0) { d.terminal = "timeout"; break; }
        d.liter++;
        RouteJudge R = route_judge(30, w.W, dst, dtt, Ucur - 1, 10000, 5000000,
                                   1000.0 - el);


        if (msf(l0, std::chrono::steady_clock::now()) > 1000.0) {
          d.terminal = "timeout";
          break;
        }
        if (R.outcome == "certified_by_route_relaxation") { d.terminal = "optimal"; break; }
        if (judge_undecided(R.outcome)) { d.terminal = R.outcome; break; }
        uint64_t fpb = plan_fingerprint(inc);
        uint32_t hs = (uint32_t)pg_key(master_h, 'R', (uint64_t)(w.seed * 1000 + w.idx), (uint64_t)w.W);
        CovLaCAM PC(G, pos, wt, "coverage", (int)(hs & 0x7fffffff));
        PC.use_pibt = true;
        PC.heuristic = "max_amst";
        auto cand = PC.execute_routes(R.routes, Ucur - 1);
        if (cand.first < 0) {
          if (plan_fingerprint(inc) != fpb) { fprintf(stderr, "holdout_exec: INVARIANCE -- ABORT\n"); return 1; }
          d.terminal = "unresolved_nonimproving";
          break;
        }
        CovLaCAM PVal(G, pos, wt, "coverage", 0);
        if (!PVal.validate_plan_w(cand.first, cand.second)) {
          fprintf(stderr, "holdout_exec: INVALID CANDIDATE -- ABORT\n");
          return 1;
        }
        int Uc = (int)cand.second.size() - 1;
        if (Uc < Ucur) {
          Ucur = Uc;
          inc = cand.second;
          d.adopts++;
          continue;
        }
        if (plan_fingerprint(inc) != fpb) { fprintf(stderr, "holdout_exec: INVARIANCE -- ABORT\n"); return 1; }
        d.terminal = "unresolved_nonimproving";
        break;
      }
      if (d.terminal == "unresolved" && d.liter >= 10)
        d.terminal = "undecided_iteration_cap";
      d.finalU = Ucur;
      d.loop_ms = msf(l0, std::chrono::steady_clock::now());
    }
    done++;
    if (done % 60 == 0) fprintf(stderr, "holdout_exec: %ld/%zu dispatched\n", done, wins.size());
  }
  {
    std::lock_guard<std::mutex> lk(jm);
    jdone = true;
  }
  jcv.notify_one();
  worker.join();
  if (fatal) {
    fprintf(stderr, "holdout_exec: FATAL (CPU/cold-match violation) -- ABORT\n");
    return 1;
  }
  if (completed != enqueued) {
    fprintf(stderr, "holdout_exec: verifier incomplete -- ABORT\n");
    return 1;
  }
  int dcpu = sched_getcpu();
  if (dcpu != disp_cpu) { fprintf(stderr, "holdout_exec: dispatcher CPU drift -- ABORT\n"); return 1; }
  for (size_t wi = 0; wi < wins.size(); ++wi) {
    const Win& w = wins[wi];
    const DRow& d = drow[wi];
    const HRes& r = res[wi];
    int censored = (!d.root_cert && r.arrival_ms > w.U * 1000.0) ? 1 : 0;
    csv << HOLDOUT_MAPS[w.mi].key << "," << w.seed << "," << w.win << "," << w.U << ","
        << w.L << "," << (d.root_cert ? 1 : 0) << "," << d.none_ms << ","
        << d.extract_ms << "," << d.cont_ms << "," << r.queue_ms << "," << r.judge_ms
        << "," << r.arrival_ms << "," << censored << ","
        << (d.root_cert ? "root" : r.outcome) << "," << r.iters << "," << r.cuts << ","
        << r.nodes << "," << r.max_load << "," << r.hk_unknown << "," << r.max_k << ","
        << r.cold_dbuild_ms << "," << r.cold_judge_ms << "," << r.cold_match << ","
        << d.terminal << "," << d.finalU << "," << d.adopts << "," << d.liter << ","
        << d.loop_ms << "," << disp_cpu << "," << (d.root_cert ? -1 : r.cpu) << "\n";
  }
  csv.flush();
  bool ok = csv.good();
  csv.close();
  if (!ok || done != (long)wins.size()) {
    fprintf(stderr, "holdout_exec: incomplete -- output invalid\n");
    return 1;
  }
  printf("holdout_exec: %ld windows -> %s (no promotion; make wrapper promotes)\n",
         done, out_path);
  return 0;
}


static int run_holdout_reseed_control(const char* manifest_path,
                                      const char* out_path, int cpu) {
  cpu_set_t affinity;
  CPU_ZERO(&affinity);
  CPU_SET(cpu, &affinity);
  pthread_setaffinity_np(pthread_self(), sizeof(affinity), &affinity);
  if (sched_getcpu() != cpu) return 1;
  Graph* maps[4];
  vector<Vertex*> components[4];
  for (int mi = 0; mi < 4; ++mi) {
    maps[mi] = new Graph(HOLDOUT_MAPS[mi].path);
    if (maps[mi]->V.empty()) return 1;
    components[mi] = pg_largest_component(maps[mi]);
  }
  struct Win {
    int mi = -1, seed = 0, win = 0, idx = 0, W = 0, U = 0, L = 0;
    std::string fp;
    vector<std::pair<int, int>> starts, targets;
  };
  vector<Win> windows;
  {
    std::ifstream input(manifest_path);
    if (!input) return 1;
    std::string line;
    while (std::getline(input, line)) {
      if (line.rfind("WIN ", 0) != 0) continue;
      std::istringstream header(line.substr(4));
      Win window;
      std::string map_name;
      header >> map_name >> window.seed >> window.win >> window.idx
             >> window.W >> window.U >> window.L >> window.fp;
      for (int mi = 0; mi < 4; ++mi)
        if (map_name == HOLDOUT_MAPS[mi].key) window.mi = mi;
      if (window.mi < 0) return 1;
      std::string pos_line, target_line, tag;
      if (!std::getline(input, pos_line) || !std::getline(input, target_line))
        return 1;
      std::istringstream positions(pos_line), targets(target_line);
      positions >> tag;
      if (tag != "POS") return 1;
      for (int i = 0; i < 30; ++i) {
        int y, x;
        if (!(positions >> y >> x)) return 1;
        window.starts.push_back({y, x});
      }
      targets >> tag;
      if (tag != "TGT") return 1;
      for (int target = 0; target < window.W; ++target) {
        int y, x;
        if (!(targets >> y >> x)) return 1;
        window.targets.push_back({y, x});
      }
      windows.push_back(std::move(window));
    }
  }
  if (windows.size() != 360) return 1;
  std::string temporary = std::string(out_path) + ".tmp";
  std::ofstream output(temporary);
  if (!output) return 1;
  output << "map,seed,win,U,L,attempts,bestU,improved,steps,elapsed_ms,"
            "late_return,cpu\n";
  int written = 0;
  for (const Win& window : windows) {
    if (window.L == window.U) continue;
    Graph* graph = maps[window.mi];
    Config starts = make_config(graph, window.starts);
    Config targets = make_config(graph, window.targets);
    PilotInstance fingerprint_instance;
    fingerprint_instance.starts = starts;
    fingerprint_instance.targets = targets;
    if (pg_fingerprint(fingerprint_instance) != window.fp) return 1;
    uint64_t master = pg_key(0x40D0072026ULL, 'H',
                             (uint64_t)window.mi, 0);
    uint32_t seed_a = (uint32_t)pg_key(
        master, 'C', (uint64_t)(window.seed * 1000 + window.idx),
        (uint64_t)window.W);
    uint32_t seed_b = (uint32_t)pg_key(
        master, 'T', (uint64_t)(window.seed * 1000 + window.idx),
        (uint64_t)window.W);
    int regenerated_u = -1;
    vector<Config> regenerated_plan;
    CovLaCAM first(graph, starts, targets, "coverage",
                   (int)(seed_a & 0x7fffffff));
    first.use_pibt = true;
    first.heuristic = "max_amst";
    auto greedy = first.greedy_route_seed(20 * (int)components[window.mi].size());
    CovLaCAM second(graph, starts, targets, "coverage",
                    (int)(seed_b & 0x7fffffff));
    second.use_pibt = true;
    second.heuristic = "max_amst";
    auto searched = second.searched_route_seed(
        20 * (int)components[window.mi].size(), 8);
    if (greedy.first >= 0) {
      regenerated_u = greedy.first;
      regenerated_plan = greedy.second;
    }
    if (searched.first >= 0 &&
        (regenerated_u < 0 || searched.first < regenerated_u)) {
      regenerated_u = searched.first;
      regenerated_plan = searched.second;
    }
    if (regenerated_u != window.U) return 1;
    CovLaCAM validator(graph, starts, targets, "coverage", 0);
    if (!validator.validate_plan_w(regenerated_u, regenerated_plan)) return 1;
    WMask initial = validator.cover_w(starts);
    int lower = std::max({validator.h_bottleneck_w(starts, initial),
                          validator.h_pack_w(initial),
                          validator.h_amst_w(starts, initial)});
    if (lower != window.L) return 1;

    auto begin = std::chrono::steady_clock::now();
    int attempts = 0, best_u = window.U, late = 0;
    auto elapsed = [&]() {
      return std::chrono::duration<double, std::milli>(
          std::chrono::steady_clock::now() - begin).count();
    };
    while (attempts < 10 && elapsed() <= 1000.0) {
      uint64_t instance_key = (uint64_t)window.seed * 1000000ULL
                            + (uint64_t)window.idx * 100ULL
                            + (uint64_t)attempts;
      uint32_t reseed = (uint32_t)pg_key(
          master, 'X', instance_key, (uint64_t)window.W);
      CovLaCAM candidate(graph, starts, targets, "coverage",
                         (int)(reseed & 0x7fffffff));
      candidate.use_pibt = true;
      candidate.heuristic = "max_amst";
      auto plan = candidate.searched_route_seed(
          20 * (int)components[window.mi].size(), 8);
      attempts++;
      if (elapsed() > 1000.0) {
        late = 1;
        break;
      }
      if (plan.first < 0) continue;
      if (!validator.validate_plan_w(plan.first, plan.second)) return 1;
      best_u = std::min(best_u, plan.first);
    }
    double elapsed_ms = elapsed();
    output << HOLDOUT_MAPS[window.mi].key << "," << window.seed << ","
           << window.win << "," << window.U << "," << window.L << ","
           << attempts << "," << best_u << "," << (best_u < window.U)
           << "," << (window.U - best_u) << "," << elapsed_ms << ","
           << late << "," << sched_getcpu() << "\n";
    written++;
  }
  output.flush();
  bool okay = output.good() && written == 337 && sched_getcpu() == cpu;
  output.close();
  if (!okay || std::rename(temporary.c_str(), out_path) != 0) return 1;
  printf("holdout_reseed_control: %d windows -> %s\n", written, out_path);
  return 0;
}


static int run_holdout_trajectory(const char* manifest_path, const char* out_path,
                                  const char* wanted_map, int wanted_seed,
                                  int wanted_win) {
  struct TrajWin {
    int mi = -1, seed = 0, win = 0, idx = 0, W = 0, U = 0, L = 0;
    std::string fp;
    vector<std::pair<int, int>> pos, tgt;
  } w;
  {
    std::ifstream mf(manifest_path);
    if (!mf) { fprintf(stderr, "holdout_trajectory: missing manifest\n"); return 1; }
    std::string line;
    bool found = false;
    while (std::getline(mf, line)) {
      if (line.rfind("WIN ", 0) != 0) continue;
      std::istringstream ss(line.substr(4));
      std::string mkey;
      TrajWin z;
      ss >> mkey >> z.seed >> z.win >> z.idx >> z.W >> z.U >> z.L >> z.fp;
      std::string pl, tl, tag;
      if (!std::getline(mf, pl) || !std::getline(mf, tl)) return 1;
      if (mkey != wanted_map || z.seed != wanted_seed || z.win != wanted_win) continue;
      for (int k = 0; k < 4; ++k) if (mkey == HOLDOUT_MAPS[k].key) z.mi = k;
      if (z.mi < 0) return 1;
      std::istringstream ps(pl), ts(tl);
      ps >> tag;
      if (tag != "POS") return 1;
      for (int i = 0; i < 30; ++i) {
        int y, x; if (!(ps >> y >> x)) return 1; z.pos.push_back({y, x});
      }
      ts >> tag;
      if (tag != "TGT") return 1;
      for (int i = 0; i < z.W; ++i) {
        int y, x; if (!(ts >> y >> x)) return 1; z.tgt.push_back({y, x});
      }
      w = std::move(z);
      found = true;
      break;
    }
    if (!found) { fprintf(stderr, "holdout_trajectory: window not found\n"); return 1; }
  }

  Graph* G = new Graph(HOLDOUT_MAPS[w.mi].path);
  if (G->V.empty()) return 1;
  vector<Vertex*> R = pg_largest_component(G);
  Config pos = make_config(G, w.pos), wt = make_config(G, w.tgt);
  PilotInstance pi; pi.starts = pos; pi.targets = wt;
  if (pg_fingerprint(pi) != w.fp) {
    fprintf(stderr, "holdout_trajectory: fingerprint mismatch\n"); delete G; return 1;
  }
  uint64_t master_h = pg_key(0x40D0072026ULL, 'H', (uint64_t)w.mi, 0);
  uint32_t s1 = (uint32_t)pg_key(master_h, 'C', (uint64_t)(w.seed * 1000 + w.idx),
                                 (uint64_t)w.W);
  uint32_t s2 = (uint32_t)pg_key(master_h, 'T', (uint64_t)(w.seed * 1000 + w.idx),
                                 (uint64_t)w.W);
  CovLaCAM P1(G, pos, wt, "coverage", (int)(s1 & 0x7fffffff));
  P1.use_pibt = true; P1.heuristic = "max_amst";
  auto route = P1.greedy_route_seed(20 * (int)R.size());
  CovLaCAM P2(G, pos, wt, "coverage", (int)(s2 & 0x7fffffff));
  P2.use_pibt = true; P2.heuristic = "max_amst";
  auto tour = P2.searched_route_seed(20 * (int)R.size(), 8);
  int U = -1;
  vector<Config> initial;
  if (route.first >= 0) { U = route.first; initial = route.second; }
  if (tour.first >= 0 && (U < 0 || tour.first < U)) { U = tour.first; initial = tour.second; }
  CovLaCAM PVal(G, pos, wt, "coverage", 0, false, &P1.D);
  if (U != w.U || !PVal.validate_plan_w(U, initial)) {
    fprintf(stderr, "holdout_trajectory: incumbent mismatch\n"); delete G; return 1;
  }
  WMask S0 = PVal.cover_w(pos);
  int L = std::max({PVal.h_bottleneck_w(pos, S0), PVal.h_pack_w(S0),
                    PVal.h_amst_w(pos, S0)});
  if (L != w.L) { fprintf(stderr, "holdout_trajectory: root bound mismatch\n"); delete G; return 1; }

  vector<vector<int>> dst(30, vector<int>(w.W)), dtt(w.W, vector<int>(w.W));
  for (int i = 0; i < 30; ++i)
    for (int t = 0; t < w.W; ++t) dst[i][t] = P1.D[t][pos[i]->id];
  for (int u = 0; u < w.W; ++u)
    for (int v = 0; v < w.W; ++v) dtt[u][v] = P1.D[u][wt[v]->id];

  vector<Config> final = initial;
  int Ucur = U, adopts = 0, iters = 0;
  std::string first_outcome = "root", terminal = (L == U ? "root" : "unresolved");
  if (L != U) {
    while (iters < 10) {
      ++iters;
      RouteJudge J = route_judge(30, w.W, dst, dtt, Ucur - 1, 10000, 5000000, 1000.0);
      if (iters == 1) first_outcome = J.outcome;
      if (J.outcome == "certified_by_route_relaxation") { terminal = "optimal"; break; }
      if (judge_undecided(J.outcome)) { terminal = J.outcome; break; }
      uint32_t hs = (uint32_t)pg_key(master_h, 'R',
                                     (uint64_t)(w.seed * 1000 + w.idx),
                                     (uint64_t)w.W);
      CovLaCAM PC(G, pos, wt, "coverage", (int)(hs & 0x7fffffff));
      PC.use_pibt = true; PC.heuristic = "max_amst";
      auto cand = PC.execute_routes(J.routes, Ucur - 1);
      if (cand.first < 0) { terminal = "unresolved"; break; }
      CovLaCAM CV(G, pos, wt, "coverage", 0);
      if (!CV.validate_plan_w(cand.first, cand.second)) {
        fprintf(stderr, "holdout_trajectory: invalid candidate\n"); delete G; return 1;
      }
      int Uc = (int)cand.second.size() - 1;
      if (Uc >= Ucur) { terminal = "unresolved"; break; }
      Ucur = Uc;
      final = cand.second;
      ++adopts;
    }
    if (terminal == "unresolved" && iters >= 10) terminal = "iteration_limit";
  }

  std::string tmp = std::string(out_path) + ".tmp";
  std::ofstream out(tmp);
  if (!out) { delete G; return 1; }
  out << "META " << wanted_map << " " << w.seed << " " << w.win << " "
      << U << " " << L << " " << first_outcome << " " << Ucur << " "
      << adopts << " " << iters << " " << terminal << "\n";
  for (int t = 0; t < w.W; ++t)
    out << "TARGET " << t << " " << w.tgt[t].first << " " << w.tgt[t].second << "\n";
  auto dump_plan = [&](const char* name, const vector<Config>& plan) {
    for (size_t tm = 0; tm < plan.size(); ++tm)
      for (int a = 0; a < 30; ++a)
        out << "STEP " << name << " " << tm << " " << a << " "
            << (plan[tm][a]->index / G->width) << " "
            << (plan[tm][a]->index % G->width) << "\n";
  };
  dump_plan("initial", initial);
  dump_plan("final", final);
  out.flush();
  bool ok = out.good();
  out.close();
  if (!ok || std::rename(tmp.c_str(), out_path) != 0) {
    std::remove(tmp.c_str()); delete G; return 1;
  }
  delete G;
  return 0;
}


static int run_large_trajectory_stress(const char* out_path, int seed) {
  const int N = 64, W = 6400, MAX_STEPS = 20000;
  const int mi = 3;
  auto wall0 = std::chrono::steady_clock::now();
  Graph* G = new Graph(HOLDOUT_MAPS[mi].path);
  if (G->V.empty()) { fprintf(stderr, "large_trajectory: map load fail\n"); return 1; }
  vector<Vertex*> R = pg_largest_component(G);
  if ((int)R.size() < N + W) {
    fprintf(stderr, "large_trajectory: component has %zu < %d cells\n", R.size(), N + W);
    delete G;
    return 1;
  }

  uint64_t master = pg_key(0x40D0072026ULL, 'Z', (uint64_t)mi, 0);
  std::mt19937 gen((uint32_t)pg_key(master, 'P', (uint64_t)seed,
                                   (uint64_t)N * 100000ULL + W));
  std::shuffle(R.begin(), R.end(), gen);
  Config starts(R.begin(), R.begin() + N);
  Config targets(R.begin() + N, R.begin() + N + W);
  auto init_done = std::chrono::steady_clock::now();

  uint32_t planner_seed = (uint32_t)pg_key(master, 'C', (uint64_t)seed, W);
  auto d0 = std::chrono::steady_clock::now();
  CovLaCAM P(G, starts, targets, "coverage", (int)(planner_seed & 0x7fffffff), true);
  P.use_pibt = true;
  P.heuristic = "max_amst";
  auto d1 = std::chrono::steady_clock::now();


  vector<int> owner(W, 0), load(N, 0);
  auto a0 = std::chrono::steady_clock::now();
  for (int t = 0; t < W; ++t) {
    int ba = 0, bd = BIG;
    for (int a = 0; a < N; ++a) {
      int d = P.D[t][starts[a]->id];
      if (d < bd) { bd = d; ba = a; }
    }
    if (bd >= BIG) {
      fprintf(stderr, "large_trajectory: unreachable target\n"); delete G; return 1;
    }
    owner[t] = ba;
    load[ba]++;
  }
  vector<vector<int>> routes = P.nn_routes_from_owner(owner);
  auto a1 = std::chrono::steady_clock::now();

  auto e0 = std::chrono::steady_clock::now();
  auto plan = P.execute_routes_w(routes, MAX_STEPS);
  auto e1 = std::chrono::steady_clock::now();
  if (plan.first < 0) {
    fprintf(stderr, "large_trajectory: route-following seed failed\n"); delete G; return 1;
  }
  auto v0 = std::chrono::steady_clock::now();
  if (!P.validate_plan_w(plan.first, plan.second)) {
    fprintf(stderr, "large_trajectory: plan validation failed\n"); delete G; return 1;
  }
  auto v1 = std::chrono::steady_clock::now();

  auto b0 = std::chrono::steady_clock::now();
  WMask S0 = P.cover_w(starts);
  int hb = P.h_bottleneck_w(starts, S0);
  int hp = P.h_pack_w(S0);
  int ha = P.h_amst_w(starts, S0);
  int L = std::max({hb, hp, ha});
  auto b1 = std::chrono::steady_clock::now();
  if (L > plan.first) {
    fprintf(stderr, "large_trajectory: admissibility violation\n"); delete G; return 1;
  }

  struct rusage ru;
  getrusage(RUSAGE_SELF, &ru);
  auto ms = [](auto x, auto y) {
    return std::chrono::duration<double, std::milli>(y - x).count();
  };
  std::string tmp = std::string(out_path) + ".tmp";
  std::ofstream out(tmp);
  if (!out) { delete G; return 1; }
  int min_load = *std::min_element(load.begin(), load.end());
  int max_load = *std::max_element(load.begin(), load.end());
  out << "META den520d " << seed << " " << N << " " << W << " "
      << plan.first << " " << L << " " << hb << " " << hp << " " << ha << " "
      << min_load << " " << max_load << " "
      << ms(wall0, init_done) << " " << ms(d0, d1) << " " << ms(a0, a1) << " "
      << ms(e0, e1) << " " << ms(v0, v1) << " " << ms(b0, b1) << " "
      << ((double)ru.ru_maxrss / 1024.0) << "\n";
  for (int t = 0; t < W; ++t)
    out << "TARGET " << t << " " << (targets[t]->index / G->width) << " "
        << (targets[t]->index % G->width) << " " << owner[t] << "\n";
  for (size_t tm = 0; tm < plan.second.size(); ++tm)
    for (int a = 0; a < N; ++a)
      out << "STEP " << tm << " " << a << " "
          << (plan.second[tm][a]->index / G->width) << " "
          << (plan.second[tm][a]->index % G->width) << "\n";
  out.flush();
  bool ok = out.good();
  out.close();
  if (!ok || std::rename(tmp.c_str(), out_path) != 0) {
    std::remove(tmp.c_str()); delete G; return 1;
  }
  printf("large_trajectory: N=%d W=%d U=%d L=%d load=%d..%d total=%.1f ms rss=%.1f MB -> %s\n",
         N, W, plan.first, L, min_load, max_load,
         ms(wall0, std::chrono::steady_clock::now()), (double)ru.ru_maxrss / 1024.0,
         out_path);
  delete G;
  return 0;
}


static int run_small_trajectory_stress(const char* out_path, int W, int seed,
                                       double deadline_ms,
                                       const std::string& regime = "uniform") {
  const int N = 10, SIDE = 20, MAX_STEPS = 20 * SIDE * SIDE;
  if (W < 20 || W > 160 || W % N != 0 ||
      (regime != "uniform" && regime != "sector")) {
    fprintf(stderr, "small_trajectory: W in [20,160], divisible by 10; regime uniform|sector\n");
    return 1;
  }
  vector<std::string> rows(SIDE, std::string(SIDE, '.'));
  Graph* G = load_graph(rows);
  if (G->V.empty() || (int)G->V.size() < N + W) return 1;
  uint64_t master = pg_key(0x40D0072026ULL, 'Y', (uint64_t)W,
                           regime == "sector" ? 1 : 0);
  Config starts, targets;
  if (regime == "uniform") {
    vector<Vertex*> cells = G->V;
    std::mt19937 gen((uint32_t)pg_key(master, 'P', (uint64_t)seed, N));
    std::shuffle(cells.begin(), cells.end(), gen);
    starts.assign(cells.begin(), cells.begin() + N);
    targets.assign(cells.begin() + N, cells.begin() + N + W);
  } else {


    const int quota = W / N;
    vector<std::pair<int, int>> scell;
    for (int sr = 0; sr < 2; ++sr)
      for (int sc = 0; sc < 5; ++sc)
        scell.push_back({sr * 10 + 5, sc * 4 + 2});
    starts = make_config(G, scell);
    std::set<int> start_ids;
    for (Vertex* v : starts) start_ids.insert(v->id);
    for (int s = 0; s < N; ++s) {
      int sr = s / 5, sc = s % 5;
      vector<Vertex*> pool;
      for (int y = sr * 10; y < (sr + 1) * 10; ++y)
        for (int x = sc * 4; x < (sc + 1) * 4; ++x) {
          Vertex* v = G->U[y * G->width + x];
          if (v && !start_ids.count(v->id)) pool.push_back(v);
        }
      std::mt19937 qgen((uint32_t)pg_key(master, 'Q', (uint64_t)seed, (uint64_t)s));
      std::shuffle(pool.begin(), pool.end(), qgen);
      if ((int)pool.size() < quota) { delete G; return 1; }
      targets.insert(targets.end(), pool.begin(), pool.begin() + quota);
    }
  }

  auto s0 = std::chrono::steady_clock::now();
  uint32_t cseed = (uint32_t)pg_key(master, 'C', (uint64_t)seed, W);
  uint32_t tseed = (uint32_t)pg_key(master, 'T', (uint64_t)seed, W);
  CovLaCAM P1(G, starts, targets, "coverage", (int)(cseed & 0x7fffffff), true);
  P1.use_pibt = true; P1.heuristic = "max_amst";
  auto route = P1.greedy_route_seed_w(MAX_STEPS);
  CovLaCAM P2(G, starts, targets, "coverage", (int)(tseed & 0x7fffffff), true);
  P2.use_pibt = true; P2.heuristic = "max_amst";
  auto tour = P2.searched_route_seed_w(MAX_STEPS, 8);
  int U = -1;
  const vector<Config>* plan = nullptr;
  if (route.first >= 0) { U = route.first; plan = &route.second; }
  if (tour.first >= 0 && (U < 0 || tour.first < U)) { U = tour.first; plan = &tour.second; }
  auto s1 = std::chrono::steady_clock::now();
  if (!plan || U < 0 || !P1.validate_plan_w(U, *plan)) {
    fprintf(stderr, "small_trajectory: seed/validation failure\n"); delete G; return 1;
  }

  WMask S0 = P1.cover_w(starts);
  int hb = P1.h_bottleneck_w(starts, S0);
  int hp = P1.h_pack_w(S0);
  int ha = P1.h_amst_w(starts, S0);
  int L = std::max({hb, hp, ha});
  if (L > U) { fprintf(stderr, "small_trajectory: admissibility violation\n"); delete G; return 1; }
  vector<vector<int>> dst(N, vector<int>(W)), dtt(W, vector<int>(W));
  for (int i = 0; i < N; ++i)
    for (int t = 0; t < W; ++t) dst[i][t] = P1.D[t][starts[i]->id];
  for (int u = 0; u < W; ++u)
    for (int v = 0; v < W; ++v) dtt[u][v] = P1.D[u][targets[v]->id];
  auto j0 = std::chrono::steady_clock::now();
  RouteJudgeG J = route_judge_g(N, W, dst, dtt, U - 1, 10000, 5000000,
                                deadline_ms);
  auto j1 = std::chrono::steady_clock::now();

  const int LOOP_ITER_CAP = 10;
  const vector<Config> initial_plan = *plan;
  vector<Config> final_plan = initial_plan;
  int final_U = U, adopts = 0, loop_judges = 1;
  std::string loop_terminal = "unresolved";
  RouteJudgeG cur = J;
  while (true) {
    double elapsed = std::chrono::duration<double, std::milli>(
                         std::chrono::steady_clock::now() - j0).count();


    if (elapsed > deadline_ms) {
      loop_terminal = "undecided_timeout_postcheck";
      break;
    }
    if (cur.outcome == "certified_by_route_relaxation") {
      loop_terminal = "optimal";
      break;
    }
    if (cur.outcome != "relaxation_feasible") {
      loop_terminal = cur.outcome;
      break;
    }

    uint32_t hseed = (uint32_t)pg_key(master, 'R', (uint64_t)seed, (uint64_t)W);
    CovLaCAM PC(G, starts, targets, "coverage", (int)(hseed & 0x7fffffff), true,
                &P1.D);
    PC.use_pibt = true;
    PC.heuristic = "max_amst";
    auto cand = PC.execute_routes_w(cur.routes, final_U - 1);
    if (cand.first < 0) {
      loop_terminal = "unresolved_nonimproving";
      break;
    }
    if (!P1.validate_plan_w(cand.first, cand.second) ||
        cand.first != (int)cand.second.size() - 1) {
      fprintf(stderr, "small_trajectory: invalid improvement candidate -- ABORT\n");
      delete G;
      return 1;
    }
    elapsed = std::chrono::duration<double, std::milli>(
                  std::chrono::steady_clock::now() - j0).count();
    if (elapsed > deadline_ms) {
      loop_terminal = "undecided_timeout_postcheck";
      break;
    }
    if (cand.first >= final_U) {
      loop_terminal = "unresolved_nonimproving";
      break;
    }
    final_U = cand.first;
    final_plan = std::move(cand.second);
    adopts++;
    if (loop_judges >= LOOP_ITER_CAP) {
      loop_terminal = "undecided_iteration_cap";
      break;
    }
    elapsed = std::chrono::duration<double, std::milli>(
                  std::chrono::steady_clock::now() - j0).count();
    double remaining = deadline_ms - elapsed;
    if (remaining <= 0) {
      loop_terminal = "undecided_timeout_postcheck";
      break;
    }
    cur = route_judge_g(N, W, dst, dtt, final_U - 1, 10000, 5000000,
                        remaining);
    loop_judges++;
  }
  auto loop_end = std::chrono::steady_clock::now();
  if (!P1.validate_plan_w(final_U, final_plan)) {
    fprintf(stderr, "small_trajectory: final plan validation failure -- ABORT\n");
    delete G;
    return 1;
  }

  auto ms = [](auto x, auto y) {
    return std::chrono::duration<double, std::milli>(y - x).count();
  };
  struct rusage ru;
  getrusage(RUSAGE_SELF, &ru);
  std::string tmp = std::string(out_path) + ".tmp";
  std::ofstream out(tmp);
  if (!out) { delete G; return 1; }
  out << "META open20-" << regime << " " << seed << " " << N << " " << W << " " << U << " "
      << L << " " << hb << " " << hp << " " << ha << " " << J.outcome << " "
      << J.iters << " " << J.cuts << " " << J.master_nodes << " " << J.max_k
      << " " << J.hk_unknown << " " << J.dom_mean << " " << J.dom_max << " "
      << ms(s0, s1) << " " << ms(j0, j1) << " "
      << ((double)ru.ru_maxrss / 1024.0) << " " << final_U << " " << adopts << " "
      << loop_terminal << " " << loop_judges << " " << ms(j0, loop_end) << "\n";
  for (int i = 0; i < N; ++i)
    out << "START " << i << " " << (starts[i]->index / G->width) << " "
        << (starts[i]->index % G->width) << "\n";
  for (int t = 0; t < W; ++t)
    out << "TARGET " << t << " " << (targets[t]->index / G->width) << " "
        << (targets[t]->index % G->width) << "\n";
  for (size_t tm = 0; tm < initial_plan.size(); ++tm)
    for (int a = 0; a < N; ++a)
      out << "STEP initial " << tm << " " << a << " "
          << (initial_plan[tm][a]->index / G->width) << " "
          << (initial_plan[tm][a]->index % G->width) << "\n";
  for (size_t tm = 0; tm < final_plan.size(); ++tm)
    for (int a = 0; a < N; ++a)
      out << "STEP final " << tm << " " << a << " "
          << (final_plan[tm][a]->index / G->width) << " "
          << (final_plan[tm][a]->index % G->width) << "\n";
  out.flush();
  bool ok = out.good();
  out.close();
  if (!ok || std::rename(tmp.c_str(), out_path) != 0) {
    std::remove(tmp.c_str()); delete G; return 1;
  }
  printf("small_trajectory: %s N=%d W=%d U=%d->%d L=%d first=%s terminal=%s "
         "adopts=%d judges=%d loop=%.1fms -> %s\n",
         regime.c_str(), N, W, U, final_U, L, J.outcome.c_str(),
         loop_terminal.c_str(), adopts, loop_judges, ms(j0, loop_end), out_path);
  delete G;
  return 0;
}


struct ScalCell { int mi, N, W, seed; };
static void scaling_grid_cells(const char* grid, vector<ScalCell>& out) {
  vector<int> Ns, Ws, seeds;
  if (grid[0] == 'A') {
    Ns = {10, 20, 30, 45, 60};
    Ws = {20, 30, 40, 50, 60};
    for (int s = 20000; s <= 20009; ++s) seeds.push_back(s);
  } else if (grid[0] == 'B') {
    Ns = {1, 2, 3, 4, 8};
    Ws = {16, 20, 21, 40, 41, 60, 61, 64};
    for (int s = 20010; s <= 20014; ++s) seeds.push_back(s);
  } else if (grid[0] == 'L') {

    for (int mi = 0; mi < 4; ++mi)
      for (auto [N, W] : {std::pair<int,int>{1,20}, {1,21}, {2,40}, {2,41},
                          {3,60}, {3,61}, {4,60}, {4,61}})
        for (int s = 20010; s <= 20014; ++s) out.push_back({mi, N, W, s});
    return;
  } else {
    Ns = {1, 30};
    Ws = {21, 40};
    seeds = {9980, 9981};
  }
  for (int mi = 0; mi < 4; ++mi)
    for (int N : Ns)
      for (int W : Ws)
        for (int s : seeds) out.push_back({mi, N, W, s});
}

static int run_scaling_manifest(const char* grid, const char* out) {
  const HoldoutMapDef* MAPS = HOLDOUT_MAPS;
  const int NCLUST = 6;
  std::string out_path = out, tmp_path = out_path + ".tmp";
  std::ofstream mf(tmp_path);
  if (!mf) { fprintf(stderr, "scaling_manifest: cannot open %s\n", tmp_path.c_str()); return 1; }
  vector<ScalCell> cells;
  scaling_grid_cells(grid, cells);
  Graph* GM[4] = {nullptr, nullptr, nullptr, nullptr};
  vector<Vertex*> RM[4];
  long rows = 0, fails = 0;
  for (const ScalCell& c : cells) {
    if (!GM[c.mi]) {
      GM[c.mi] = new Graph(MAPS[c.mi].path);
      if (GM[c.mi]->V.empty()) { fprintf(stderr, "scaling_manifest: load fail\n"); return 1; }
      RM[c.mi] = pg_largest_component(GM[c.mi]);
    }
    Graph* G = GM[c.mi];
    vector<Vertex*>& R = RM[c.mi];
    if ((int)R.size() < c.N + NCLUST + c.W) {
      fprintf(stderr, "scaling_manifest: component too small -- ABORT\n");
      return 1;
    }
    uint64_t master_s = pg_key(0x40D0072026ULL, 'S', (uint64_t)c.mi, 0);
    uint64_t b = (uint64_t)(c.N * 100 + c.W);
    vector<Vertex*> RR = R;
    std::mt19937 pr((uint32_t)pg_key(master_s, 'P', (uint64_t)c.seed, b));
    std::shuffle(RR.begin(), RR.end(), pr);
    Config starts;
    std::set<int> used;
    for (int i = 0; i < c.N; ++i) { starts.push_back(RR[i]); used.insert(RR[i]->id); }
    vector<Vertex*> centers;
    for (int k = 0, i = c.N; k < NCLUST; ++k, ++i) centers.push_back(RR[i]);
    vector<Vertex*> pool;
    {
      std::mt19937 qr((uint32_t)pg_key(master_s, 'Q', (uint64_t)c.seed, b));
      int guard = 0;
      while ((int)pool.size() < c.W && guard++ < c.W * 200) {
        Vertex* v = centers[qr() % centers.size()];
        int steps = qr() % 6;
        for (int s2 = 0; s2 < steps; ++s2)
          if (!v->neighbor.empty()) v = v->neighbor[qr() % v->neighbor.size()];
        if (!used.count(v->id)) { pool.push_back(v); used.insert(v->id); }
      }
      for (Vertex* v : R) {
        if ((int)pool.size() >= c.W) break;
        if (!used.count(v->id)) { pool.push_back(v); used.insert(v->id); }
      }
    }
    if ((int)pool.size() < c.W) {
      mf << "WINFAIL " << MAPS[c.mi].key << " " << c.N << " " << c.W << " " << c.seed
         << " pool_short\n";
      fails++; rows++;
      continue;
    }
    {
      std::set<int> ids;
      bool ok = true;
      for (Vertex* v : starts) ok &= ids.insert(v->id).second;
      for (Vertex* v : pool) ok &= ids.insert(v->id).second;
      std::set<int> comp;
      for (Vertex* v : R) comp.insert(v->id);
      for (Vertex* v : starts) ok &= comp.count(v->id) > 0;
      for (Vertex* v : pool) ok &= comp.count(v->id) > 0;
      if (!ok) { fprintf(stderr, "scaling_manifest: INVARIANT VIOLATION -- ABORT\n"); return 1; }
    }
    Config wt(pool.begin(), pool.begin() + c.W);
    uint32_t s1 = (uint32_t)pg_key(master_s, 'C', (uint64_t)c.seed, b);
    uint32_t s2 = (uint32_t)pg_key(master_s, 'T', (uint64_t)c.seed, b);
    CovLaCAM P1(G, starts, wt, "coverage", (int)(s1 & 0x7fffffff));
    P1.use_pibt = true;
    P1.heuristic = "max_amst";
    auto route = P1.greedy_route_seed(20 * (int)R.size());
    CovLaCAM P2(G, starts, wt, "coverage", (int)(s2 & 0x7fffffff));
    P2.use_pibt = true;
    P2.heuristic = "max_amst";
    auto tour = P2.searched_route_seed(20 * (int)R.size(), 8);
    int U = -1;
    const vector<Config>* plan = nullptr;
    if (route.first >= 0) { U = route.first; plan = &route.second; }
    if (tour.first >= 0 && (U < 0 || tour.first < U)) { U = tour.first; plan = &tour.second; }
    if (U < 0) {
      mf << "WINFAIL " << MAPS[c.mi].key << " " << c.N << " " << c.W << " " << c.seed
         << " seed_fail\n";
      fails++; rows++;
      continue;
    }
    uint32_t vs = (uint32_t)pg_key(master_s, 'V', (uint64_t)c.seed, b);
    CovLaCAM PV(G, starts, wt, "coverage", (int)(vs & 0x7fffffff), false, &P1.D);
    PV.use_pibt = true;
    if (!PV.validate_plan_w(U, *plan)) {
      fprintf(stderr, "scaling_manifest: seed plan FAILED VALIDATION -- ABORT\n");
      return 1;
    }
    WMask S0 = PV.cover_w(starts);
    int L = std::max({PV.h_bottleneck_w(starts, S0), PV.h_pack_w(S0), PV.h_amst_w(starts, S0)});
    if (L > U) { fprintf(stderr, "scaling_manifest: ADMISSIBILITY VIOLATION -- ABORT\n"); return 1; }
    PilotInstance inst;
    inst.starts = starts;
    inst.targets = wt;
    mf << "WIN " << MAPS[c.mi].key << " " << c.N << " " << c.W << " " << c.seed << " "
       << U << " " << L << " " << pg_fingerprint(inst) << "\n";
    mf << "POS";
    for (Vertex* v : starts) mf << " " << (v->index / G->width) << " " << (v->index % G->width);
    mf << "\nTGT";
    for (Vertex* v : wt) mf << " " << (v->index / G->width) << " " << (v->index % G->width);
    mf << "\n";
    rows++;
  }
  mf.flush();
  bool ok = mf.good();
  mf.close();
  if (!ok || rows != (long)cells.size()) {
    fprintf(stderr, "scaling_manifest: incomplete -- canonical untouched\n");
    return 1;
  }
  if (std::rename(tmp_path.c_str(), out_path.c_str()) != 0) return 1;
  printf("scaling_manifest %s: %ld cells (%ld fail) -> %s\n", grid, rows, fails, out_path.c_str());
  return 0;
}

static int run_scaling_exec(const char* manifest_path, const char* out_path, int cpu,
                            double deadline_ms = 1000.0) {
  const double JUDGE_DEADLINE_MS = deadline_ms;
  const double ENFORCE_TOL_MS = 50.0;

  const int MAP_DIAM[4] = {218, 158, 126, 452};
  {
    cpu_set_t cs;
    CPU_ZERO(&cs);
    CPU_SET(cpu, &cs);
    pthread_setaffinity_np(pthread_self(), sizeof(cs), &cs);
    if (sched_getcpu() != cpu) { fprintf(stderr, "scaling_exec: CPU mismatch -- ABORT\n"); return 1; }
  }
  const HoldoutMapDef* MAPS = HOLDOUT_MAPS;
  Graph* GM[4] = {nullptr, nullptr, nullptr, nullptr};
  vector<Vertex*> RM[4];
  struct Ent { bool fail; std::string reason; int mi, N, W, seed, U, L;
               std::string fp; vector<std::pair<int,int>> pos, tgt; };
  vector<Ent> ents;
  {
    std::ifstream mf(manifest_path);
    if (!mf) { fprintf(stderr, "scaling_exec: missing manifest\n"); return 1; }
    std::string line;
    while (std::getline(mf, line)) {
      if (line.empty()) continue;
      std::istringstream ss(line);
      std::string tag, mkey;
      ss >> tag;
      Ent e;
      if (tag == "WINFAIL") {
        e.fail = true;
        ss >> mkey >> e.N >> e.W >> e.seed >> e.reason;
      } else if (tag == "WIN") {
        e.fail = false;
        ss >> mkey >> e.N >> e.W >> e.seed >> e.U >> e.L >> e.fp;
        std::string pl, tl, t2;
        std::getline(mf, pl);
        std::getline(mf, tl);
        std::istringstream ps(pl), ts(tl);
        ps >> t2;
        for (int i = 0; i < e.N; ++i) { int y, x; ps >> y >> x; e.pos.push_back({y, x}); }
        ts >> t2;
        for (int i = 0; i < e.W; ++i) { int y, x; ts >> y >> x; e.tgt.push_back({y, x}); }
      } else { fprintf(stderr, "scaling_exec: bad manifest line -- ABORT\n"); return 1; }
      e.mi = -1;
      for (int k = 0; k < 4; ++k)
        if (mkey == MAPS[k].key) e.mi = k;
      if (e.mi < 0) { fprintf(stderr, "scaling_exec: unknown map -- ABORT\n"); return 1; }
      ents.push_back(std::move(e));
    }
  }
  std::ofstream csv(out_path);
  if (!csv) { fprintf(stderr, "scaling_exec: cannot open %s\n", out_path); return 1; }
  csv << "map,N,W,seed,fingerprint,seed_ok,U,hb,hpack,hamst,L,gapUL,gap_rel,"
         "raw_outcome,effective_outcome,deadline_ms,judge_ms,near_deadline,"
         "cap_enforcement_violation,judge_iters,judge_cuts,judge_nodes,hk_calls,"
         "max_k,hk_unknown,witness_max_load,extract_ms,cold_dbuild_ms,"
         "est_hk_peak_bytes,disp_mean_dtt,disp_norm,cpu\n";
  auto msf = [](std::chrono::steady_clock::time_point a,
                std::chrono::steady_clock::time_point b) {
    return std::chrono::duration<double, std::milli>(b - a).count();
  };
  long done = 0;
  for (const Ent& e : ents) {
    if (e.fail) {
      csv << MAPS[e.mi].key << "," << e.N << "," << e.W << "," << e.seed
          << ",NA,0,-1,-1,-1,-1,-1,-1,-1," << e.reason << "," << e.reason << ","
          << JUDGE_DEADLINE_MS << ",-1,0,0,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,"
          << cpu << "\n";
      done++;
      continue;
    }
    if (!GM[e.mi]) {
      GM[e.mi] = new Graph(MAPS[e.mi].path);
      RM[e.mi] = pg_largest_component(GM[e.mi]);
    }
    Graph* G = GM[e.mi];
    Config pos = make_config(G, e.pos), wt = make_config(G, e.tgt);
    PilotInstance inst;
    inst.starts = pos;
    inst.targets = wt;
    if (pg_fingerprint(inst) != e.fp) { fprintf(stderr, "scaling_exec: FINGERPRINT -- ABORT\n"); return 1; }
    uint64_t master_s = pg_key(0x40D0072026ULL, 'S', (uint64_t)e.mi, 0);
    uint64_t b = (uint64_t)(e.N * 100 + e.W);
    uint32_t s1 = (uint32_t)pg_key(master_s, 'C', (uint64_t)e.seed, b);
    uint32_t s2 = (uint32_t)pg_key(master_s, 'T', (uint64_t)e.seed, b);
    CovLaCAM P1(G, pos, wt, "coverage", (int)(s1 & 0x7fffffff));
    P1.use_pibt = true;
    P1.heuristic = "max_amst";
    auto route = P1.greedy_route_seed(20 * (int)RM[e.mi].size());
    CovLaCAM P2(G, pos, wt, "coverage", (int)(s2 & 0x7fffffff));
    P2.use_pibt = true;
    P2.heuristic = "max_amst";
    auto tour = P2.searched_route_seed(20 * (int)RM[e.mi].size(), 8);
    int U = -1;
    const vector<Config>* plan = nullptr;
    if (route.first >= 0) { U = route.first; plan = &route.second; }
    if (tour.first >= 0 && (U < 0 || tour.first < U)) { U = tour.first; plan = &tour.second; }
    if (U != e.U) { fprintf(stderr, "scaling_exec: U MISMATCH -- ABORT\n"); return 1; }
    uint32_t vsd = (uint32_t)pg_key(master_s, 'V', (uint64_t)e.seed, b);
    CovLaCAM PV(G, pos, wt, "coverage", (int)(vsd & 0x7fffffff), false, &P1.D);
    PV.use_pibt = true;
    if (!PV.validate_plan_w(U, *plan)) { fprintf(stderr, "scaling_exec: INVALID SEED PLAN -- ABORT\n"); return 1; }
    WMask S0 = PV.cover_w(pos);
    int hb = PV.h_bottleneck_w(pos, S0), hp = PV.h_pack_w(S0), ha = PV.h_amst_w(pos, S0);
    int L = std::max({hb, hp, ha});
    if (L != e.L) { fprintf(stderr, "scaling_exec: L MISMATCH -- ABORT\n"); return 1; }
    if (L > U) { fprintf(stderr, "scaling_exec: ADMISSIBILITY VIOLATION -- ABORT\n"); return 1; }

    auto e0 = std::chrono::steady_clock::now();
    vector<vector<int>> dst(e.N, vector<int>(e.W)), dtt(e.W, vector<int>(e.W));
    for (int i = 0; i < e.N; ++i)
      for (int m = 0; m < e.W; ++m) dst[i][m] = P1.D[m][pos[i]->id];
    for (int u = 0; u < e.W; ++u)
      for (int v = 0; v < e.W; ++v) dtt[u][v] = P1.D[u][wt[v]->id];
    auto e1 = std::chrono::steady_clock::now();
    double extract_ms = msf(e0, e1);

    auto c0 = std::chrono::steady_clock::now();
    {
      vector<vector<int>> td;
      for (Vertex* v : wt) td.push_back(bfs_dist(G, v));
      vector<vector<int>> dst2(e.N, vector<int>(e.W)), dtt2(e.W, vector<int>(e.W));
      for (int i = 0; i < e.N; ++i)
        for (int m = 0; m < e.W; ++m) dst2[i][m] = td[m][pos[i]->id];
      for (int u = 0; u < e.W; ++u)
        for (int v = 0; v < e.W; ++v) dtt2[u][v] = td[u][wt[v]->id];
      if (dst2 != dst || dtt2 != dtt) { fprintf(stderr, "scaling_exec: CACHED-D MISMATCH -- ABORT\n"); return 1; }
    }
    double cold_ms = msf(c0, std::chrono::steady_clock::now());
    double disp = 0.0;
    if (e.W > 1) {
      long cnt = 0; double sum = 0.0;
      for (int u = 0; u < e.W; ++u)
        for (int v = u + 1; v < e.W; ++v) { sum += dtt[u][v]; cnt++; }
      disp = sum / (double)cnt;
    }
    std::string raw_outcome = "root", eff_outcome = "root";
    double judge_ms = 0.0;
    long ji = 0, jc = 0, jn = 0, jhk = 0;
    int mk = 0, hku = 0, wml = -1, near_dl = 0, cap_viol = 0;
    if (L < U) {
      auto j0 = std::chrono::steady_clock::now();
      RouteJudge R = route_judge(e.N, e.W, dst, dtt, U - 1, 10000, 5000000,
                                 JUDGE_DEADLINE_MS);
      judge_ms = msf(j0, std::chrono::steady_clock::now());
      raw_outcome = R.outcome;
      ji = R.iters; jc = R.cuts; jn = R.master_nodes; jhk = R.hk_calls;
      mk = R.max_k; hku = R.hk_unknown;


      eff_outcome = raw_outcome;
      if (judge_ms > JUDGE_DEADLINE_MS) eff_outcome = "undecided_timeout_postcheck";
      if (judge_ms > JUDGE_DEADLINE_MS + ENFORCE_TOL_MS) cap_viol = 1;
      near_dl = judge_ms >= 0.9 * JUDGE_DEADLINE_MS ? 1 : 0;
      if (raw_outcome == "relaxation_feasible") {
        vector<char> seen(e.W, 0);
        long tot = 0;
        wml = 0;
        for (int i = 0; i < e.N; ++i) {
          long leg = 0; int cur = -1;
          for (int t : R.routes[i]) {
            leg += (cur < 0 ? dst[i][t] : dtt[cur][t]);
            cur = t;
            if (seen[t]) { fprintf(stderr, "scaling_exec: WITNESS DUP -- ABORT\n"); return 1; }
            seen[t] = 1; tot++;
          }
          if (leg != R.route_cost[i] || leg > U - 1) {
            fprintf(stderr, "scaling_exec: WITNESS INVALID -- ABORT\n");
            return 1;
          }
          wml = std::max(wml, (int)R.routes[i].size());
        }
        if (tot != e.W) { fprintf(stderr, "scaling_exec: WITNESS COVERAGE -- ABORT\n"); return 1; }
      }
    }
    int kk = std::min(mk, KMAX_HK);
    size_t est = kk > 0 ? ((size_t)1 << kk) * (size_t)kk * 4 : 0;
    double gap_rel = U > 0 ? (double)(U - L) / (double)U : -1.0;
    double disp_norm = disp / (double)MAP_DIAM[e.mi];
    csv << MAPS[e.mi].key << "," << e.N << "," << e.W << "," << e.seed << "," << e.fp
        << ",1," << U << "," << hb << "," << hp << "," << ha << "," << L << ","
        << (U - L) << "," << gap_rel << "," << raw_outcome << "," << eff_outcome
        << "," << JUDGE_DEADLINE_MS << "," << judge_ms << "," << near_dl << ","
        << cap_viol << "," << ji << "," << jc << "," << jn << "," << jhk << ","
        << mk << "," << hku << "," << wml << "," << extract_ms << "," << cold_ms
        << "," << est << "," << disp << "," << disp_norm << ","
        << sched_getcpu() << "\n";
    done++;
    if (done % 100 == 0) fprintf(stderr, "scaling_exec: %ld/%zu\n", done, ents.size());
  }
  csv.flush();
  bool ok = csv.good();
  csv.close();
  if (!ok || done != (long)ents.size()) { fprintf(stderr, "scaling_exec: incomplete\n"); return 1; }
  if (sched_getcpu() != cpu) { fprintf(stderr, "scaling_exec: CPU drift -- ABORT\n"); return 1; }
  printf("scaling_exec: %ld rows -> %s (no promotion; make wrapper promotes)\n", done, out_path);
  return 0;
}


static int run_extension_manifest(const char* out) {
  const HoldoutMapDef* MAPS = HOLDOUT_MAPS;
  const int NCLUST = 6;
  std::string out_path = out, tmp_path = out_path + ".tmp";
  std::ofstream mf(tmp_path);
  if (!mf) { fprintf(stderr, "extension_manifest: cannot open\n"); return 1; }
  Graph* GM[4] = {nullptr, nullptr, nullptr, nullptr};
  vector<Vertex*> RM[4];
  long rows = 0, fails = 0;
  for (int mi = 0; mi < 4; ++mi)
    for (int N : {30, 60})
      for (int W : {80, 96, 128})
        for (int seed = 30000; seed <= 30009; ++seed) {
          if (!GM[mi]) {
            GM[mi] = new Graph(MAPS[mi].path);
            if (GM[mi]->V.empty()) { fprintf(stderr, "extension_manifest: load fail\n"); return 1; }
            RM[mi] = pg_largest_component(GM[mi]);
          }
          Graph* G = GM[mi];
          vector<Vertex*>& R = RM[mi];
          if ((int)R.size() < N + NCLUST + W) {
            fprintf(stderr, "extension_manifest: component too small -- ABORT\n");
            return 1;
          }
          uint64_t master_x = pg_key(0x40D0072026ULL, 'X', (uint64_t)mi, 0);
          uint64_t b = (uint64_t)(N * 1000 + W);
          vector<Vertex*> RR = R;
          std::mt19937 pr((uint32_t)pg_key(master_x, 'P', (uint64_t)seed, b));
          std::shuffle(RR.begin(), RR.end(), pr);
          Config starts;
          std::set<int> used;
          for (int i = 0; i < N; ++i) { starts.push_back(RR[i]); used.insert(RR[i]->id); }
          vector<Vertex*> centers;
          for (int k = 0, i = N; k < NCLUST; ++k, ++i) centers.push_back(RR[i]);
          vector<Vertex*> pool;
          {
            std::mt19937 qr((uint32_t)pg_key(master_x, 'Q', (uint64_t)seed, b));
            int guard = 0;
            while ((int)pool.size() < W && guard++ < W * 200) {
              Vertex* v = centers[qr() % centers.size()];
              int steps = qr() % 6;
              for (int s2 = 0; s2 < steps; ++s2)
                if (!v->neighbor.empty()) v = v->neighbor[qr() % v->neighbor.size()];
              if (!used.count(v->id)) { pool.push_back(v); used.insert(v->id); }
            }
            for (Vertex* v : R) {
              if ((int)pool.size() >= W) break;
              if (!used.count(v->id)) { pool.push_back(v); used.insert(v->id); }
            }
          }
          if ((int)pool.size() < W) {
            mf << "WINFAIL " << MAPS[mi].key << " " << N << " " << W << " " << seed
               << " pool_short\n";
            fails++; rows++;
            continue;
          }
          {
            std::set<int> ids;
            bool ok = true;
            for (Vertex* v : starts) ok &= ids.insert(v->id).second;
            for (Vertex* v : pool) ok &= ids.insert(v->id).second;
            std::set<int> comp;
            for (Vertex* v : R) comp.insert(v->id);
            for (Vertex* v : starts) ok &= comp.count(v->id) > 0;
            for (Vertex* v : pool) ok &= comp.count(v->id) > 0;
            if (!ok) { fprintf(stderr, "extension_manifest: INVARIANT -- ABORT\n"); return 1; }
          }
          Config wt(pool.begin(), pool.begin() + W);
          uint32_t s1 = (uint32_t)pg_key(master_x, 'C', (uint64_t)seed, b);
          uint32_t s2 = (uint32_t)pg_key(master_x, 'T', (uint64_t)seed, b);
          CovLaCAM P1(G, starts, wt, "coverage", (int)(s1 & 0x7fffffff), true);
          P1.use_pibt = true;
          P1.heuristic = "max_amst";
          auto route = P1.greedy_route_seed_w(20 * (int)R.size());
          CovLaCAM P2(G, starts, wt, "coverage", (int)(s2 & 0x7fffffff), true);
          P2.use_pibt = true;
          P2.heuristic = "max_amst";
          auto tour = P2.searched_route_seed_w(20 * (int)R.size(), 8);
          int U = -1;
          const vector<Config>* plan = nullptr;
          if (route.first >= 0) { U = route.first; plan = &route.second; }
          if (tour.first >= 0 && (U < 0 || tour.first < U)) { U = tour.first; plan = &tour.second; }
          if (U < 0) {
            mf << "WINFAIL " << MAPS[mi].key << " " << N << " " << W << " " << seed
               << " seed_fail\n";
            fails++; rows++;
            continue;
          }
          uint32_t vs = (uint32_t)pg_key(master_x, 'V', (uint64_t)seed, b);
          CovLaCAM PV(G, starts, wt, "coverage", (int)(vs & 0x7fffffff), true, &P1.D);
          PV.use_pibt = true;
          if (!PV.validate_plan_w(U, *plan)) {
            fprintf(stderr, "extension_manifest: seed plan FAILED VALIDATION -- ABORT\n");
            return 1;
          }
          WMask S0 = PV.cover_w(starts);
          int L = std::max({PV.h_bottleneck_w(starts, S0), PV.h_pack_w(S0),
                            PV.h_amst_w(starts, S0)});
          if (L > U) { fprintf(stderr, "extension_manifest: ADMISSIBILITY -- ABORT\n"); return 1; }
          PilotInstance inst;
          inst.starts = starts;
          inst.targets = wt;
          mf << "WIN " << MAPS[mi].key << " " << N << " " << W << " " << seed << " "
             << U << " " << L << " " << pg_fingerprint(inst) << "\n";
          mf << "POS";
          for (Vertex* v : starts) mf << " " << (v->index / G->width) << " " << (v->index % G->width);
          mf << "\nTGT";
          for (Vertex* v : wt) mf << " " << (v->index / G->width) << " " << (v->index % G->width);
          mf << "\n";
          rows++;
        }
  mf.flush();
  bool ok = mf.good();
  mf.close();
  if (!ok || rows != 240) { fprintf(stderr, "extension_manifest: incomplete\n"); return 1; }
  if (std::rename(tmp_path.c_str(), out_path.c_str()) != 0) return 1;
  printf("extension_manifest: %ld cells (%ld fail) -> %s\n", rows, fails, out_path.c_str());
  return 0;
}

static int run_extension_exec(const char* manifest_path, const char* out_path, int cpu) {
  const double JUDGE_DEADLINE_MS = 1000.0;
  const double ENFORCE_TOL_MS = 50.0;
  const int MAP_DIAM[4] = {218, 158, 126, 452};
  {
    cpu_set_t cs;
    CPU_ZERO(&cs);
    CPU_SET(cpu, &cs);
    pthread_setaffinity_np(pthread_self(), sizeof(cs), &cs);
    if (sched_getcpu() != cpu) { fprintf(stderr, "extension_exec: CPU mismatch -- ABORT\n"); return 1; }
  }
  const HoldoutMapDef* MAPS = HOLDOUT_MAPS;
  Graph* GM[4] = {nullptr, nullptr, nullptr, nullptr};
  vector<Vertex*> RM[4];
  struct Ent { bool fail; std::string reason; int mi, N, W, seed, U, L;
               std::string fp; vector<std::pair<int,int>> pos, tgt; };
  vector<Ent> ents;
  {
    std::ifstream mf(manifest_path);
    if (!mf) { fprintf(stderr, "extension_exec: missing manifest\n"); return 1; }
    std::string line;
    while (std::getline(mf, line)) {
      if (line.empty()) continue;
      std::istringstream ss(line);
      std::string tag, mkey;
      ss >> tag;
      Ent e;
      if (tag == "WINFAIL") {
        e.fail = true;
        ss >> mkey >> e.N >> e.W >> e.seed >> e.reason;
      } else if (tag == "WIN") {
        e.fail = false;
        ss >> mkey >> e.N >> e.W >> e.seed >> e.U >> e.L >> e.fp;
        std::string pl, tl, t2;
        std::getline(mf, pl);
        std::getline(mf, tl);
        std::istringstream ps(pl), ts(tl);
        ps >> t2;
        for (int i = 0; i < e.N; ++i) { int y, x; ps >> y >> x; e.pos.push_back({y, x}); }
        ts >> t2;
        for (int i = 0; i < e.W; ++i) { int y, x; ts >> y >> x; e.tgt.push_back({y, x}); }
      } else { fprintf(stderr, "extension_exec: bad manifest line -- ABORT\n"); return 1; }
      e.mi = -1;
      for (int k = 0; k < 4; ++k)
        if (mkey == MAPS[k].key) e.mi = k;
      if (e.mi < 0) { fprintf(stderr, "extension_exec: unknown map -- ABORT\n"); return 1; }
      ents.push_back(std::move(e));
    }
  }
  std::ofstream csv(out_path);
  if (!csv) { fprintf(stderr, "extension_exec: cannot open out\n"); return 1; }
  csv << "map,N,W,seed,fingerprint,seed_ok,U,hb,hpack,hamst,L,gapUL,gap_rel,"
         "raw_outcome,effective_outcome,deadline_ms,judge_ms,near_deadline,"
         "cap_enforcement_violation,judge_iters,judge_cuts,judge_nodes,hk_calls,"
         "max_k,hk_unknown,witness_max_load,extract_ms,cold_dbuild_ms,"
         "est_hk_peak_bytes,disp_mean_dtt,disp_norm,cpu\n";
  auto msf = [](std::chrono::steady_clock::time_point a,
                std::chrono::steady_clock::time_point b) {
    return std::chrono::duration<double, std::milli>(b - a).count();
  };
  long done = 0;
  for (const Ent& e : ents) {
    if (e.fail) {
      csv << MAPS[e.mi].key << "," << e.N << "," << e.W << "," << e.seed
          << ",NA,0,-1,-1,-1,-1,-1,-1,-1," << e.reason << "," << e.reason << ","
          << JUDGE_DEADLINE_MS << ",-1,0,0,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,"
          << cpu << "\n";
      done++;
      continue;
    }
    if (!GM[e.mi]) {
      GM[e.mi] = new Graph(MAPS[e.mi].path);
      RM[e.mi] = pg_largest_component(GM[e.mi]);
    }
    Graph* G = GM[e.mi];
    Config pos = make_config(G, e.pos), wt = make_config(G, e.tgt);
    PilotInstance inst;
    inst.starts = pos;
    inst.targets = wt;
    if (pg_fingerprint(inst) != e.fp) { fprintf(stderr, "extension_exec: FINGERPRINT -- ABORT\n"); return 1; }
    uint64_t master_x = pg_key(0x40D0072026ULL, 'X', (uint64_t)e.mi, 0);
    uint64_t b = (uint64_t)(e.N * 1000 + e.W);
    uint32_t s1 = (uint32_t)pg_key(master_x, 'C', (uint64_t)e.seed, b);
    uint32_t s2 = (uint32_t)pg_key(master_x, 'T', (uint64_t)e.seed, b);
    CovLaCAM P1(G, pos, wt, "coverage", (int)(s1 & 0x7fffffff), true);
    P1.use_pibt = true;
    P1.heuristic = "max_amst";
    auto route = P1.greedy_route_seed_w(20 * (int)RM[e.mi].size());
    CovLaCAM P2(G, pos, wt, "coverage", (int)(s2 & 0x7fffffff), true);
    P2.use_pibt = true;
    P2.heuristic = "max_amst";
    auto tour = P2.searched_route_seed_w(20 * (int)RM[e.mi].size(), 8);
    int U = -1;
    const vector<Config>* plan = nullptr;
    if (route.first >= 0) { U = route.first; plan = &route.second; }
    if (tour.first >= 0 && (U < 0 || tour.first < U)) { U = tour.first; plan = &tour.second; }
    if (U != e.U) { fprintf(stderr, "extension_exec: U MISMATCH -- ABORT\n"); return 1; }
    uint32_t vsd = (uint32_t)pg_key(master_x, 'V', (uint64_t)e.seed, b);
    CovLaCAM PV(G, pos, wt, "coverage", (int)(vsd & 0x7fffffff), true, &P1.D);
    PV.use_pibt = true;
    if (!PV.validate_plan_w(U, *plan)) { fprintf(stderr, "extension_exec: INVALID SEED PLAN -- ABORT\n"); return 1; }
    WMask S0 = PV.cover_w(pos);
    int hb = PV.h_bottleneck_w(pos, S0), hp = PV.h_pack_w(S0), ha = PV.h_amst_w(pos, S0);
    int L = std::max({hb, hp, ha});
    if (L != e.L) { fprintf(stderr, "extension_exec: L MISMATCH -- ABORT\n"); return 1; }
    if (L > U) { fprintf(stderr, "extension_exec: ADMISSIBILITY -- ABORT\n"); return 1; }
    auto e0 = std::chrono::steady_clock::now();
    vector<vector<int>> dst(e.N, vector<int>(e.W)), dtt(e.W, vector<int>(e.W));
    for (int i = 0; i < e.N; ++i)
      for (int m = 0; m < e.W; ++m) dst[i][m] = P1.D[m][pos[i]->id];
    for (int u = 0; u < e.W; ++u)
      for (int v = 0; v < e.W; ++v) dtt[u][v] = P1.D[u][wt[v]->id];
    auto e1 = std::chrono::steady_clock::now();
    double extract_ms = msf(e0, e1);
    auto c0 = std::chrono::steady_clock::now();
    {
      vector<vector<int>> td;
      for (Vertex* v : wt) td.push_back(bfs_dist(G, v));
      vector<vector<int>> dst2(e.N, vector<int>(e.W)), dtt2(e.W, vector<int>(e.W));
      for (int i = 0; i < e.N; ++i)
        for (int m = 0; m < e.W; ++m) dst2[i][m] = td[m][pos[i]->id];
      for (int u = 0; u < e.W; ++u)
        for (int v = 0; v < e.W; ++v) dtt2[u][v] = td[u][wt[v]->id];
      if (dst2 != dst || dtt2 != dtt) { fprintf(stderr, "extension_exec: CACHED-D MISMATCH -- ABORT\n"); return 1; }
    }
    double cold_ms = msf(c0, std::chrono::steady_clock::now());
    double disp = 0.0;
    if (e.W > 1) {
      long cnt = 0; double sum = 0.0;
      for (int u = 0; u < e.W; ++u)
        for (int v = u + 1; v < e.W; ++v) { sum += dtt[u][v]; cnt++; }
      disp = sum / (double)cnt;
    }
    std::string raw_outcome = "root", eff_outcome = "root";
    double judge_ms = 0.0;
    long ji = 0, jc = 0, jn = 0, jhk = 0;
    int mk = 0, hku = 0, wml = -1, near_dl = 0, cap_viol = 0;
    if (L < U) {
      auto j0 = std::chrono::steady_clock::now();
      RouteJudgeG R = route_judge_g(e.N, e.W, dst, dtt, U - 1, 10000, 5000000,
                                    JUDGE_DEADLINE_MS);
      judge_ms = msf(j0, std::chrono::steady_clock::now());
      raw_outcome = R.outcome;
      ji = R.iters; jc = R.cuts; jn = R.master_nodes; jhk = R.hk_calls;
      mk = R.max_k; hku = R.hk_unknown;
      eff_outcome = raw_outcome;
      if (judge_ms > JUDGE_DEADLINE_MS) eff_outcome = "undecided_timeout_postcheck";
      if (judge_ms > JUDGE_DEADLINE_MS + ENFORCE_TOL_MS) cap_viol = 1;
      near_dl = judge_ms >= 0.9 * JUDGE_DEADLINE_MS ? 1 : 0;
      if (raw_outcome == "relaxation_feasible") {
        vector<char> seen(e.W, 0);
        long tot = 0;
        wml = 0;
        for (int i = 0; i < e.N; ++i) {
          long leg = 0; int cur = -1;
          for (int t : R.routes[i]) {
            leg += (cur < 0 ? dst[i][t] : dtt[cur][t]);
            cur = t;
            if (seen[t]) { fprintf(stderr, "extension_exec: WITNESS DUP -- ABORT\n"); return 1; }
            seen[t] = 1; tot++;
          }
          if (leg != R.route_cost[i] || leg > U - 1) {
            fprintf(stderr, "extension_exec: WITNESS INVALID -- ABORT\n");
            return 1;
          }
          wml = std::max(wml, (int)R.routes[i].size());
        }
        if (tot != e.W) { fprintf(stderr, "extension_exec: WITNESS COVERAGE -- ABORT\n"); return 1; }
      }
    }
    int kk = std::min(mk, KMAX_HK);
    size_t est = kk > 0 ? ((size_t)1 << kk) * (size_t)kk * 4 : 0;
    double gap_rel = U > 0 ? (double)(U - L) / (double)U : -1.0;
    double disp_norm = disp / (double)MAP_DIAM[e.mi];
    csv << MAPS[e.mi].key << "," << e.N << "," << e.W << "," << e.seed << "," << e.fp
        << ",1," << U << "," << hb << "," << hp << "," << ha << "," << L << ","
        << (U - L) << "," << gap_rel << "," << raw_outcome << "," << eff_outcome
        << "," << JUDGE_DEADLINE_MS << "," << judge_ms << "," << near_dl << ","
        << cap_viol << "," << ji << "," << jc << "," << jn << "," << jhk << ","
        << mk << "," << hku << "," << wml << "," << extract_ms << "," << cold_ms
        << "," << est << "," << disp << "," << disp_norm << ","
        << sched_getcpu() << "\n";
    done++;
    if (done % 60 == 0) fprintf(stderr, "extension_exec: %ld/%zu\n", done, ents.size());
  }
  csv.flush();
  bool ok = csv.good();
  csv.close();
  if (!ok || done != (long)ents.size()) { fprintf(stderr, "extension_exec: incomplete\n"); return 1; }
  if (sched_getcpu() != cpu) { fprintf(stderr, "extension_exec: CPU drift -- ABORT\n"); return 1; }
  printf("extension_exec: %ld rows -> %s (no promotion; make wrapper promotes)\n", done, out_path);
  return 0;
}


static int run_holdout_bounds(const char* manifest_path, const char* out_path) {
  const HoldoutMapDef* MAPS = HOLDOUT_MAPS;
  Graph* GM[4] = {nullptr, nullptr, nullptr, nullptr};
  std::ifstream mf(manifest_path);
  if (!mf) { fprintf(stderr, "holdout_bounds: missing manifest\n"); return 1; }
  std::ofstream csv(out_path);
  csv << "map,seed,win,U,L,hb,hpack,hamst,bound_ms\n";
  std::string line;
  long n = 0;
  while (std::getline(mf, line)) {
    if (line.rfind("WIN ", 0) != 0) continue;
    std::istringstream ss(line.substr(4));
    std::string mkey, fp;
    int seed, win, idx, W, U, L;
    ss >> mkey >> seed >> win >> idx >> W >> U >> L >> fp;
    int mi = -1;
    for (int k = 0; k < 4; ++k)
      if (mkey == MAPS[k].key) mi = k;
    if (mi < 0) { fprintf(stderr, "holdout_bounds: unknown map\n"); return 1; }
    if (!GM[mi]) GM[mi] = new Graph(MAPS[mi].path);
    Graph* G = GM[mi];
    std::string pl, tl, tag;
    std::getline(mf, pl);
    std::getline(mf, tl);
    std::istringstream ps(pl), ts(tl);
    ps >> tag;
    vector<std::pair<int, int>> py, ty2;
    for (int i = 0; i < 30; ++i) { int y, x; ps >> y >> x; py.push_back({y, x}); }
    ts >> tag;
    for (int i = 0; i < W; ++i) { int y, x; ts >> y >> x; ty2.push_back({y, x}); }
    Config pos = make_config(G, py), wt = make_config(G, ty2);
    PilotInstance inst;
    inst.starts = pos;
    inst.targets = wt;
    if (pg_fingerprint(inst) != fp) { fprintf(stderr, "holdout_bounds: FINGERPRINT -- ABORT\n"); return 1; }
    CovLaCAM V(G, pos, wt, "coverage", 0);
    V.use_pibt = true;
    auto b0 = std::chrono::steady_clock::now();
    WMask S0 = V.cover_w(pos);
    int hb = V.h_bottleneck_w(pos, S0);
    int hp = V.h_pack_w(S0);
    int ha = V.h_amst_w(pos, S0);
    double bms = std::chrono::duration<double, std::milli>(
                     std::chrono::steady_clock::now() - b0).count();
    if (std::max({hb, hp, ha}) != L) {
      fprintf(stderr, "holdout_bounds: L MISMATCH -- ABORT\n");
      return 1;
    }
    csv << mkey << "," << seed << "," << win << "," << U << "," << L << "," << hb
        << "," << hp << "," << ha << "," << bms << "\n";
    n++;
  }
  csv.flush();
  if (!csv.good() || n != 360) { fprintf(stderr, "holdout_bounds: incomplete\n"); return 1; }
  printf("holdout_bounds: %ld windows, all max(hb,hp,ha)==L -> %s\n", n, out_path);
  return 0;
}


static bool verify_route_witness(const RouteJudge& R, int N, int M, int T,
                                 const vector<vector<int>>& dst,
                                 const vector<vector<int>>& dtt) {
  if (R.outcome != "relaxation_feasible" || (int)R.routes.size() != N ||
      (int)R.route_cost.size() != N) return false;
  vector<int> seen(M, 0);
  for (int i = 0; i < N; ++i) {
    int cost = 0;
    if (!R.routes[i].empty()) {
      int first = R.routes[i][0];
      if (first < 0 || first >= M) return false;
      cost = dst[i][first];
      for (size_t j = 0; j < R.routes[i].size(); ++j) {
        int t = R.routes[i][j];
        if (t < 0 || t >= M || ++seen[t] != 1) return false;
        if (j) cost += dtt[R.routes[i][j - 1]][t];
      }
    }
    if (cost != R.route_cost[i] || cost > T) return false;
  }
  return std::all_of(seen.begin(), seen.end(), [](int c) { return c == 1; });
}

static int run_route_solver_ablation(const char* manifest_path, const char* out_path,
                                     int cpu = 0) {
  cpu_set_t cs;
  CPU_ZERO(&cs);
  CPU_SET(cpu, &cs);
  pthread_setaffinity_np(pthread_self(), sizeof(cs), &cs);
  if (sched_getcpu() != cpu) {
    fprintf(stderr, "route_solver_ablation: CPU mismatch -- ABORT\n");
    return 1;
  }
  Graph* GM[4] = {nullptr, nullptr, nullptr, nullptr};
  std::ifstream mf(manifest_path);
  if (!mf) {
    fprintf(stderr, "route_solver_ablation: missing manifest\n");
    return 1;
  }
  std::string tmp = std::string(out_path) + ".tmp";
  std::ofstream csv(tmp);
  if (!csv) return 1;
  csv << "map,seed,win,variant,outcome,judge_ms,nodes,hk_calls,max_k\n";
  struct Arm { const char* name; RouteJudgeOptions opts; };
  vector<Arm> arms;
  arms.push_back({"full", RouteJudgeOptions{true, true, true}});
  arms.push_back({"no_pair", RouteJudgeOptions{false, true, true}});
  arms.push_back({"static_order", RouteJudgeOptions{true, false, true}});
  arms.push_back({"no_memo", RouteJudgeOptions{true, true, false}});
  std::string line;
  long windows = 0, rows = 0;
  while (std::getline(mf, line)) {
    if (line.rfind("WIN ", 0) != 0) continue;
    std::istringstream ss(line.substr(4));
    std::string mkey, fp;
    int seed, win, idx, M, U, L;
    ss >> mkey >> seed >> win >> idx >> M >> U >> L >> fp;
    int mi = -1;
    for (int k = 0; k < 4; ++k)
      if (mkey == HOLDOUT_MAPS[k].key) mi = k;
    if (mi < 0) return 1;
    if (!GM[mi]) GM[mi] = new Graph(HOLDOUT_MAPS[mi].path);
    Graph* G = GM[mi];
    std::string pl, tl, tag;
    std::getline(mf, pl);
    std::getline(mf, tl);
    std::istringstream ps(pl), ts(tl);
    ps >> tag;
    vector<std::pair<int, int>> py, ty;
    for (int i = 0; i < 30; ++i) { int y, x; ps >> y >> x; py.push_back({y, x}); }
    ts >> tag;
    for (int t = 0; t < M; ++t) { int y, x; ts >> y >> x; ty.push_back({y, x}); }
    Config pos = make_config(G, py), wt = make_config(G, ty);
    PilotInstance inst;
    inst.starts = pos;
    inst.targets = wt;
    if (pg_fingerprint(inst) != fp) {
      fprintf(stderr, "route_solver_ablation: fingerprint mismatch -- ABORT\n");
      return 1;
    }
    windows++;
    if (L == U) continue;
    vector<vector<int>> td;
    for (Vertex* t : wt) td.push_back(bfs_dist(G, t));
    vector<vector<int>> dst(30, vector<int>(M)), dtt(M, vector<int>(M));
    for (int i = 0; i < 30; ++i)
      for (int t = 0; t < M; ++t) dst[i][t] = td[t][pos[i]->id];
    for (int u = 0; u < M; ++u)
      for (int v = 0; v < M; ++v) dtt[u][v] = td[u][wt[v]->id];
    std::string full_out;
    for (const Arm& arm : arms) {
      auto t0 = std::chrono::steady_clock::now();
      RouteJudge R = route_judge(30, M, dst, dtt, U - 1, 10000, 5000000,
                                 1000.0, arm.opts);
      double ms = std::chrono::duration<double, std::milli>(
                      std::chrono::steady_clock::now() - t0).count();
      if (R.outcome == "relaxation_feasible" &&
          !verify_route_witness(R, 30, M, U - 1, dst, dtt)) {
        fprintf(stderr, "route_solver_ablation: invalid witness -- ABORT\n");
        return 1;
      }
      if (arm.name == std::string("full")) full_out = R.outcome;
      else if (!judge_undecided(full_out) && !judge_undecided(R.outcome) &&
               ((full_out == "certified_by_route_relaxation") !=
                (R.outcome == "certified_by_route_relaxation"))) {
        fprintf(stderr, "route_solver_ablation: conclusive mismatch -- ABORT\n");
        return 1;
      }
      csv << mkey << "," << seed << "," << win << "," << arm.name << ","
          << R.outcome << "," << ms << "," << R.master_nodes << ","
          << R.hk_calls << "," << R.max_k << "\n";
      rows++;
    }
  }
  csv.flush();
  bool ok = csv.good() && windows == 360 && rows == 337 * 4 && sched_getcpu() == cpu;
  csv.close();
  if (!ok) {
    fprintf(stderr, "route_solver_ablation: incomplete -- canonical untouched\n");
    return 1;
  }
  if (std::rename(tmp.c_str(), out_path) != 0) return 1;
  printf("route_solver_ablation: %ld rows -> %s\n", rows, out_path);
  return 0;
}


static int run_route_matrix_batch(const char* input_path, const char* out_path,
                                  double deadline_ms) {
  std::ifstream in(input_path);
  std::string magic;
  int expected = 0;
  if (!(in >> magic >> expected) || magic != "ROUTE_MATRIX_V1" || expected <= 0)
    return 1;
  std::string tmp = std::string(out_path) + ".tmp";
  std::ofstream csv(tmp);
  if (!csv) return 1;
  csv << "name,outcome,judge_ms,nodes,hk_calls,max_k\n";
  int rows = 0;
  while (rows < expected) {
    std::string name;
    int N, M, T;
    if (!(in >> name >> N >> M >> T)) break;
    if (N <= 0 || N > 64 || M < 0 || M > 64) return 1;
    vector<vector<int>> dst(N, vector<int>(M)), dtt(M, vector<int>(M));
    for (int i = 0; i < N; ++i)
      for (int t = 0; t < M; ++t)
        if (!(in >> dst[i][t])) return 1;
    for (int u = 0; u < M; ++u)
      for (int v = 0; v < M; ++v)
        if (!(in >> dtt[u][v])) return 1;
    auto t0 = std::chrono::steady_clock::now();
    RouteJudge R = route_judge(N, M, dst, dtt, T, 10000, 5000000,
                               deadline_ms);
    double ms = std::chrono::duration<double, std::milli>(
                    std::chrono::steady_clock::now() - t0).count();
    if (R.outcome == "relaxation_feasible" &&
        !verify_route_witness(R, N, M, T, dst, dtt)) {
      fprintf(stderr, "route_matrix_batch: invalid witness -- ABORT\n");
      return 1;
    }
    csv << name << "," << R.outcome << "," << ms << ","
        << R.master_nodes << "," << R.hk_calls << "," << R.max_k << "\n";
    rows++;
  }
  csv.flush();
  bool ok = csv.good() && rows == expected;
  csv.close();
  std::string extra;
  if (in >> extra) ok = false;
  if (!ok || std::rename(tmp.c_str(), out_path) != 0) {
    fprintf(stderr, "route_matrix_batch: incomplete -- output not promoted\n");
    return 1;
  }
  printf("route_matrix_batch: %d rows -> %s\n", rows, out_path);
  return 0;
}


static bool verify_route_witness_g(const RouteJudgeG& R, int N, int M, int T,
                                   const vector<vector<int>>& dst,
                                   const vector<vector<int>>& dtt) {
  if (R.outcome != "relaxation_feasible" || (int)R.routes.size() != N ||
      (int)R.route_cost.size() != N) return false;
  vector<int> seen(M, 0);
  for (int i = 0; i < N; ++i) {
    int cost = 0;
    if (!R.routes[i].empty()) {
      int first = R.routes[i][0];
      if (first < 0 || first >= M) return false;
      cost = dst[i][first];
      for (size_t j = 0; j < R.routes[i].size(); ++j) {
        int t = R.routes[i][j];
        if (t < 0 || t >= M || ++seen[t] != 1) return false;
        if (j) cost += dtt[R.routes[i][j - 1]][t];
      }
    }
    if (cost != R.route_cost[i] || cost > T) return false;
  }
  return std::all_of(seen.begin(), seen.end(), [](int c) { return c == 1; });
}

static double read_vmhwm_mb() {
  std::ifstream st("/proc/self/status");
  std::string line;
  while (std::getline(st, line)) {
    if (line.rfind("VmHWM:", 0) == 0) {
      std::istringstream ss(line.substr(6));
      double kb = 0.0;
      if (ss >> kb) return kb / 1024.0;
    }
  }
  struct rusage ru;
  getrusage(RUSAGE_SELF, &ru);
  return (double)ru.ru_maxrss / 1024.0;
}

static int run_rev2_route_matrix_batch(const char* input_path, const char* out_path,
                                       double deadline_ms, int cpu = 0,
                                       bool write_header = true) {
  cpu_set_t cs;
  CPU_ZERO(&cs);
  CPU_SET(cpu, &cs);
  pthread_setaffinity_np(pthread_self(), sizeof(cs), &cs);
  if (sched_getcpu() != cpu) {
    fprintf(stderr, "rev2_route_matrix_batch: CPU mismatch (got %d, want %d) -- ABORT\n",
            sched_getcpu(), cpu);
    return 1;
  }
  std::ifstream in(input_path);
  std::string magic;
  int expected = 0;
  if (!(in >> magic >> expected) ||
      (magic != "ROUTE_MATRIX_V1" && magic != "ROUTE_MATRIX_V2") || expected <= 0)
    return 1;
  std::string tmp = std::string(out_path) + ".tmp";
  std::ofstream csv(tmp);
  if (!csv) return 1;
  if (write_header) {
    csv << "name,N,M,T,raw_outcome,effective_outcome,solve_ms,verify_ms,total_ms,"
           "nodes,hk_calls,max_k,dom_mean,dom_max,rss_mb,cpu\n";
  }
  int rows = 0;
  while (rows < expected) {
    std::string name;
    int N, M, T;
    if (!(in >> name >> N >> M >> T)) break;
    if (N <= 0 || M < 0) return 1;
    vector<vector<int>> dst(N, vector<int>(M)), dtt(M, vector<int>(M));
    for (int i = 0; i < N; ++i)
      for (int t = 0; t < M; ++t)
        if (!(in >> dst[i][t])) return 1;
    for (int u = 0; u < M; ++u)
      for (int v = 0; v < M; ++v)
        if (!(in >> dtt[u][v])) return 1;
    long dom_sum = 0;
    int dom_max = 0;
    for (int t = 0; t < M; ++t) {
      int c = 0;
      for (int i = 0; i < N; ++i)
        if (dst[i][t] >= 0 && dst[i][t] <= T) c++;
      dom_sum += c;
      if (c > dom_max) dom_max = c;
    }
    double dom_mean = M > 0 ? (double)dom_sum / (double)M : 0.0;
    auto t0 = std::chrono::steady_clock::now();
    std::string raw_outcome;
    long nodes = 0, hk_calls = 0;
    int max_k = 0;
    double solve_ms = 0.0, verify_ms = 0.0;
    if (N <= 64 && M <= 64) {
      RouteJudge R = route_judge(N, M, dst, dtt, T, 10000, 5000000, deadline_ms);
      auto t1 = std::chrono::steady_clock::now();
      solve_ms = std::chrono::duration<double, std::milli>(t1 - t0).count();
      if (R.outcome == "relaxation_feasible") {
        if (!verify_route_witness(R, N, M, T, dst, dtt)) {
          fprintf(stderr, "rev2_route_matrix_batch: invalid witness -- ABORT\n");
          return 1;
        }
      }
      auto t2 = std::chrono::steady_clock::now();
      verify_ms = std::chrono::duration<double, std::milli>(t2 - t1).count();
      raw_outcome = R.outcome;
      nodes = R.master_nodes;
      hk_calls = R.hk_calls;
      max_k = R.max_k;
    } else {
      RouteJudgeG R = route_judge_g(N, M, dst, dtt, T, 10000, 5000000, deadline_ms);
      auto t1 = std::chrono::steady_clock::now();
      solve_ms = std::chrono::duration<double, std::milli>(t1 - t0).count();
      if (R.outcome == "relaxation_feasible") {
        if (!verify_route_witness_g(R, N, M, T, dst, dtt)) {
          fprintf(stderr, "rev2_route_matrix_batch: invalid wide witness -- ABORT\n");
          return 1;
        }
      }
      auto t2 = std::chrono::steady_clock::now();
      verify_ms = std::chrono::duration<double, std::milli>(t2 - t1).count();
      raw_outcome = R.outcome;
      nodes = R.master_nodes;
      hk_calls = R.hk_calls;
      max_k = R.max_k;
    }
    double total_ms = std::chrono::duration<double, std::milli>(
                          std::chrono::steady_clock::now() - t0).count();
    std::string eff_outcome = raw_outcome;
    if (total_ms > deadline_ms) {
      eff_outcome = "undecided_timeout_postcheck";
    }
    double rss_mb = read_vmhwm_mb();
    csv << name << "," << N << "," << M << "," << T << "," << raw_outcome << ","
        << eff_outcome << "," << solve_ms << "," << verify_ms << "," << total_ms << ","
        << nodes << "," << hk_calls << "," << max_k << ","
        << dom_mean << "," << dom_max << "," << rss_mb << "," << cpu << "\n";
    rows++;
  }
  csv.flush();
  bool ok = csv.good() && rows == expected;
  csv.close();
  if (!ok || std::rename(tmp.c_str(), out_path) != 0) {
    fprintf(stderr, "rev2_route_matrix_batch: incomplete -- output not promoted\n");
    return 1;
  }
  if (write_header) printf("rev2_route_matrix_batch: %d rows -> %s\n", rows, out_path);
  return 0;
}


static int run_rev2_export_matrices(const char* mode_c, const char* manifest_path,
                                    const char* filter_file, const char* out_rmat,
                                    const char* out_meta_csv) {
  std::string mode(mode_c);
  std::unordered_set<std::string> wanted;
  bool use_filter = (std::string(filter_file) != "-");
  if (use_filter) {
    std::ifstream ff(filter_file);
    if (!ff) { fprintf(stderr, "rev2_export_matrices: cannot open filter %s\n", filter_file); return 1; }
    std::string tok;
    while (ff >> tok) wanted.insert(tok);
  }
  struct Item {
    std::string name, mkey, fp;
    int mi = -1, N = 0, W = 0, U = 0, L = 0;
    vector<std::pair<int, int>> pos, tgt;
  };
  vector<Item> items;
  std::ifstream mf(manifest_path);
  if (!mf) { fprintf(stderr, "rev2_export_matrices: missing manifest %s\n", manifest_path); return 1; }
  std::string line;
  while (std::getline(mf, line)) {
    if (line.rfind("WIN ", 0) != 0) continue;
    std::istringstream ss(line.substr(4));
    Item it;
    if (mode == "holdout") {
      int seed = 0, win = 0, idx = 0;
      ss >> it.mkey >> seed >> win >> idx >> it.W >> it.U >> it.L >> it.fp;
      it.N = 30;
      it.name = it.mkey + "_s" + std::to_string(seed) + "_w" + std::to_string(win);
    } else {
      int seed = 0;
      ss >> it.mkey >> it.N >> it.W >> seed >> it.U >> it.L >> it.fp;
      it.name = it.mkey + "_N" + std::to_string(it.N) + "_W" + std::to_string(it.W) +
                "_s" + std::to_string(seed);
    }
    std::string pl, tl, tag;
    if (!std::getline(mf, pl) || !std::getline(mf, tl)) break;
    if (use_filter) {
      if (!wanted.count(it.name)) continue;
    } else {
      if (it.U <= it.L || it.U <= 0) continue;
    }
    for (int k = 0; k < 4; ++k) if (it.mkey == HOLDOUT_MAPS[k].key) it.mi = k;
    if (it.mi < 0) return 1;
    std::istringstream ps(pl), ts(tl);
    ps >> tag;
    for (int i = 0; i < it.N; ++i) { int y, x; ps >> y >> x; it.pos.push_back({y, x}); }
    ts >> tag;
    for (int i = 0; i < it.W; ++i) { int y, x; ts >> y >> x; it.tgt.push_back({y, x}); }
    items.push_back(std::move(it));
  }
  Graph* GM[4] = {nullptr, nullptr, nullptr, nullptr};
  std::ofstream rmat(out_rmat);
  std::ofstream meta(out_meta_csv);
  if (!rmat || !meta) return 1;
  rmat << "ROUTE_MATRIX_V2 " << items.size() << "\n";
  meta << "name,map,N,W,U,L_root,T,fp,dbuild_ms\n";
  for (const auto& it : items) {
    if (!GM[it.mi]) GM[it.mi] = new Graph(HOLDOUT_MAPS[it.mi].path);
    Config pos = make_config(GM[it.mi], it.pos), wt = make_config(GM[it.mi], it.tgt);
    PilotInstance pi; pi.starts = pos; pi.targets = wt;
    if (pg_fingerprint(pi) != it.fp) {
      fprintf(stderr, "rev2_export_matrices: fp mismatch on %s\n", it.name.c_str());
      return 1;
    }
    auto t0 = std::chrono::steady_clock::now();
    CovLaCAM P(GM[it.mi], pos, wt, "coverage", 0, (it.W > 64 || it.N > 64));
    double dbuild_ms = std::chrono::duration<double, std::milli>(
                           std::chrono::steady_clock::now() - t0).count();
    int T = it.U - 1;
    rmat << it.name << " " << it.N << " " << it.W << " " << T << "\n";
    for (int i = 0; i < it.N; ++i) {
      for (int t = 0; t < it.W; ++t) {
        if (t) rmat << " ";
        rmat << P.D[t][pos[i]->id];
      }
      rmat << "\n";
    }
    for (int u = 0; u < it.W; ++u) {
      for (int v = 0; v < it.W; ++v) {
        if (v) rmat << " ";
        rmat << P.D[u][wt[v]->id];
      }
      rmat << "\n";
    }
    meta << it.name << "," << it.mkey << "," << it.N << "," << it.W << ","
         << it.U << "," << it.L << "," << T << "," << it.fp << "," << dbuild_ms << "\n";
  }
  for (int k = 0; k < 4; ++k) delete GM[k];
  printf("rev2_export_matrices: exported %zu instances -> %s\n", items.size(), out_rmat);
  return 0;
}


static int run_rev2_lacam_smoke(const char* manifest_path, const char* out_path,
                                int budget_ms = 2000, int cpu = 0) {
  cpu_set_t cs;
  CPU_ZERO(&cs);
  CPU_SET(cpu, &cs);
  pthread_setaffinity_np(pthread_self(), sizeof(cs), &cs);
  Graph* GM[4] = {nullptr, nullptr, nullptr, nullptr};
  std::ifstream mf(manifest_path);
  if (!mf) { fprintf(stderr, "rev2_lacam_smoke: missing manifest\n"); return 1; }
  std::ofstream csv(out_path);
  if (!csv) return 1;
  csv << "map,seed,win,U_seed,L_root,lacam_ok,lacam_valid,lacam_status,U_lacam,lacam_ms,lacam_states\n";
  std::string line;
  int total = 0, solved = 0, valid_cnt = 0;
  while (std::getline(mf, line)) {
    if (line.rfind("WIN ", 0) != 0) continue;
    std::istringstream ss(line.substr(4));
    std::string mkey, fp;
    int seed = 0, win = 0, idx = 0, W = 0, U = 0, L = 0;
    ss >> mkey >> seed >> win >> idx >> W >> U >> L >> fp;
    std::string pl, tl, tag;
    if (!std::getline(mf, pl) || !std::getline(mf, tl)) break;
    int mi = -1;
    for (int k = 0; k < 4; ++k) if (mkey == HOLDOUT_MAPS[k].key) mi = k;
    if (mi < 0) continue;
    if (!GM[mi]) GM[mi] = new Graph(HOLDOUT_MAPS[mi].path);
    vector<std::pair<int, int>> pos_xy, tgt_xy;
    std::istringstream ps(pl), ts(tl);
    ps >> tag;
    for (int i = 0; i < 30; ++i) { int y, x; ps >> y >> x; pos_xy.push_back({y, x}); }
    ts >> tag;
    for (int i = 0; i < W; ++i) { int y, x; ts >> y >> x; tgt_xy.push_back({y, x}); }
    Config pos = make_config(GM[mi], pos_xy), wt = make_config(GM[mi], tgt_xy);
    CovLaCAM PL(GM[mi], pos, wt, "coverage", seed * 100 + win);
    PL.use_pibt = true;
    PL.heuristic = "max_amst";
    PL.warm_cost = -1;
    auto t0 = std::chrono::steady_clock::now();
    auto r = PL.solve(budget_ms);
    double ms = std::chrono::duration<double, std::milli>(
                    std::chrono::steady_clock::now() - t0).count();
    int ok = (r.first >= 0) ? 1 : 0;
    int valid = 0;
    if (ok) {
      CovLaCAM PVal(GM[mi], pos, wt, "coverage", 0, false, &PL.D);
      valid = PVal.validate_plan_w(r.first, PL.path) ? 1 : 0;
    }
    total++;
    solved += ok;
    valid_cnt += valid;
    csv << mkey << "," << seed << "," << win << "," << U << "," << L << ","
        << ok << "," << valid << "," << r.second << "," << r.first << ","
        << ms << "," << PL.num_states << "\n";
  }
  for (int k = 0; k < 4; ++k) delete GM[k];
  printf("rev2_lacam_smoke: %d/%d solved, %d/%d validated -> %s\n",
         solved, total, valid_cnt, total, out_path);
  return 0;
}


struct Phase2Win {
  std::string dist = "clustered";
  int mi = -1, seed = 0, win = 0, idx = 0, W = 0, U = 0, L = 0;
  std::string fp;
  vector<std::pair<int, int>> starts, targets;
};

static bool load_holdout_windows(const char* manifest_path, vector<Phase2Win>& windows) {
  std::ifstream input(manifest_path);
  if (!input) return false;
  std::string line;
  while (std::getline(input, line)) {
    if (line.rfind("WIN ", 0) != 0) continue;
    std::istringstream header(line.substr(4));
    Phase2Win w;
    std::string map_name;
    header >> map_name >> w.seed >> w.win >> w.idx >> w.W >> w.U >> w.L >> w.fp;
    for (int mi = 0; mi < 4; ++mi)
      if (map_name == HOLDOUT_MAPS[mi].key) w.mi = mi;
    if (w.mi < 0) return false;
    std::string pos_line, target_line, tag;
    if (!std::getline(input, pos_line) || !std::getline(input, target_line)) return false;
    std::istringstream ps(pos_line), ts(target_line);
    ps >> tag; if (tag != "POS") return false;
    for (int i = 0; i < 30; ++i) { int y, x; if (!(ps >> y >> x)) return false; w.starts.push_back({y, x}); }
    ts >> tag; if (tag != "TGT") return false;
    for (int i = 0; i < w.W; ++i) { int y, x; if (!(ts >> y >> x)) return false; w.targets.push_back({y, x}); }
    windows.push_back(std::move(w));
  }
  return !windows.empty();
}

static void run_care_direct_and_loop(Graph* G, const Config& starts, const Config& targets,
                                     const vector<vector<int>>& D, int U_init, int L_root,
                                     uint64_t hint_seed_base, double budget_ms,
                                     std::string& raw_out, std::string& eff_out,
                                     double& judge_ms, int& direct_cert,
                                     std::string& loop_terminal, int& final_U,
                                     int& final_opt, int& adopts, double& loop_ms) {
  const int N = (int)starts.size(), W = (int)targets.size();
  if (U_init == L_root) {
    raw_out = "root"; eff_out = "root"; judge_ms = 0.0; direct_cert = 1;
    loop_terminal = "root"; final_U = U_init; final_opt = 1; adopts = 0; loop_ms = 0.0;
    return;
  }
  vector<vector<int>> dst(N, vector<int>(W)), dtt(W, vector<int>(W));
  for (int i = 0; i < N; ++i)
    for (int t = 0; t < W; ++t) dst[i][t] = D[t][starts[i]->id];
  for (int u = 0; u < W; ++u)
    for (int v = 0; v < W; ++v) dtt[u][v] = D[u][targets[v]->id];

  auto l0 = std::chrono::steady_clock::now();
  auto lelapsed = [&]() {
    return std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - l0).count();
  };
  RouteJudge J0 = route_judge(N, W, dst, dtt, U_init - 1, 10000, 5000000, budget_ms);
  if (J0.outcome == "relaxation_feasible" && !verify_route_witness(J0, N, W, U_init - 1, dst, dtt)) {
    fprintf(stderr, "phase2: invalid direct witness -- ABORT\n");
    std::exit(1);
  }
  judge_ms = lelapsed();
  raw_out = J0.outcome;
  eff_out = (judge_ms > budget_ms) ? "undecided_timeout_postcheck" : raw_out;
  direct_cert = (eff_out == "certified_by_route_relaxation") ? 1 : 0;


  int Ucur = U_init;
  adopts = 0;
  loop_terminal = "iteration_limit";
  final_opt = 0;
  for (int iter = 1; iter <= 10; ++iter) {
    if (iter > 1) {
      double rem = budget_ms - lelapsed();
      if (rem <= 0.0) { loop_terminal = "undecided_timeout_postcheck"; break; }
    }
    RouteJudge J = (iter == 1) ? J0 : route_judge(N, W, dst, dtt, Ucur - 1, 10000, 5000000,
                                                  std::max(0.0, budget_ms - lelapsed()));
    if (iter > 1 && J.outcome == "relaxation_feasible" &&
        !verify_route_witness(J, N, W, Ucur - 1, dst, dtt)) {
      fprintf(stderr, "phase2: invalid loop witness -- ABORT\n");
      std::exit(1);
    }
    if (lelapsed() > budget_ms) { loop_terminal = "undecided_timeout_postcheck"; break; }
    if (J.outcome == "certified_by_route_relaxation") {
      loop_terminal = "optimal";
      final_opt = 1;
      break;
    }
    if (judge_undecided(J.outcome)) { loop_terminal = J.outcome; break; }
    uint32_t hs = (uint32_t)pg_key(hint_seed_base, 'R', (uint64_t)iter, (uint64_t)W);
    CovLaCAM PC(G, starts, targets, "coverage", (int)(hs & 0x7fffffff), false, &D);
    PC.use_pibt = true; PC.heuristic = "max_amst";
    auto cand = PC.execute_routes(J.routes, Ucur - 1);
    if (lelapsed() > budget_ms) { loop_terminal = "undecided_timeout_postcheck"; break; }
    if (cand.first < 0) { loop_terminal = "unresolved_nonimproving"; break; }
    CovLaCAM CV(G, starts, targets, "coverage", 0, false, &D);
    if (!CV.validate_plan_w(cand.first, cand.second)) {
      fprintf(stderr, "phase2: invalid candidate plan -- ABORT\n");
      std::exit(1);
    }
    int Uc = (int)cand.second.size() - 1;
    if (Uc >= Ucur) { loop_terminal = "unresolved_nonimproving"; break; }
    Ucur = Uc;
    ++adopts;
  }
  final_U = Ucur;
  loop_ms = (direct_cert ? judge_ms : lelapsed());
}

static int run_phase2_supplier(const char* manifest_path, const char* out_csv,
                               const char* supplier_c, int cpu) {
  cpu_set_t cs; CPU_ZERO(&cs); CPU_SET(cpu, &cs);
  pthread_setaffinity_np(pthread_self(), sizeof(cs), &cs);
  if (sched_getcpu() != cpu) { fprintf(stderr, "phase2_supplier: CPU mismatch\n"); return 1; }

  std::string sup(supplier_c);
  vector<Phase2Win> windows;
  if (!load_holdout_windows(manifest_path, windows)) return 1;
  Graph* maps[4];
  vector<Vertex*> comps[4];
  for (int mi = 0; mi < 4; ++mi) {
    maps[mi] = new Graph(HOLDOUT_MAPS[mi].path);
    if (maps[mi]->V.empty()) return 1;
    comps[mi] = pg_largest_component(maps[mi]);
  }
  std::string tmp = std::string(out_csv) + ".tmp";
  std::ofstream out(tmp);
  if (!out) return 1;
  out << "supplier,map,seed,win,U_frozen,L_root,plan_ok,plan_valid,U_sup,root_cert,"
         "plan_first_ms,plan_first_U,plan_search_ms,plan_return_ms,plan_validate_ms,plan_over_cap,"
         "care_raw,care_eff,care_ms,direct_cert,loop_terminal,final_U,final_opt,adopts,loop_ms,cpu\n";

  for (size_t wi = 0; wi < windows.size(); ++wi) {
    const Phase2Win& w = windows[wi];
    Graph* G = maps[w.mi];
    Config starts = make_config(G, w.starts), targets = make_config(G, w.targets);
    PilotInstance pi; pi.starts = starts; pi.targets = targets;
    if (pg_fingerprint(pi) != w.fp) { fprintf(stderr, "phase2_supplier: fp mismatch\n"); return 1; }
    uint64_t master = pg_key(0x40D0072026ULL, 'H', (uint64_t)w.mi, 0);
    uint32_t seed_a = (uint32_t)pg_key(master, 'C', (uint64_t)(w.seed * 1000 + w.idx), (uint64_t)w.W);
    uint32_t seed_b = (uint32_t)pg_key(master, 'T', (uint64_t)(w.seed * 1000 + w.idx), (uint64_t)w.W);
    CovLaCAM PVal(G, starts, targets, "coverage", 0);
    WMask S0 = PVal.cover_w(starts);
    int L_root = std::max({PVal.h_bottleneck_w(starts, S0), PVal.h_pack_w(S0), PVal.h_amst_w(starts, S0)});
    if (L_root != w.L) { fprintf(stderr, "phase2_supplier: L_root mismatch\n"); return 1; }

    int U_sup = -1, first_U = -1, over_cap = 0;
    double t_first = -1.0, t_search = 0.0, t_ret = 0.0, t_val = 0.0;
    vector<Config> plan;
    auto p0 = std::chrono::steady_clock::now();
    if (sup == "seed_a") {
      CovLaCAM P1(G, starts, targets, "coverage", (int)(seed_a & 0x7fffffff), false, &PVal.D);
      P1.use_pibt = true; P1.heuristic = "max_amst";
      auto r = P1.greedy_route_seed(20 * (int)comps[w.mi].size());
      t_search = t_ret = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - p0).count();
      U_sup = r.first; plan = std::move(r.second); first_U = U_sup; t_first = t_ret;
    } else if (sup == "seed_ab" || sup == "seed_ab_reseed") {
      CovLaCAM P1(G, starts, targets, "coverage", (int)(seed_a & 0x7fffffff), false, &PVal.D);
      P1.use_pibt = true; P1.heuristic = "max_amst";
      auto r1 = P1.greedy_route_seed(20 * (int)comps[w.mi].size());
      CovLaCAM P2(G, starts, targets, "coverage", (int)(seed_b & 0x7fffffff), false, &PVal.D);
      P2.use_pibt = true; P2.heuristic = "max_amst";
      auto r2 = P2.searched_route_seed(20 * (int)comps[w.mi].size(), 8);
      if (r1.first >= 0) { U_sup = r1.first; plan = std::move(r1.second); }
      if (r2.first >= 0 && (U_sup < 0 || r2.first < U_sup)) { U_sup = r2.first; plan = std::move(r2.second); }
      if (U_sup != w.U) { fprintf(stderr, "phase2_supplier: frozen U mismatch\n"); return 1; }
      first_U = U_sup;
      t_first = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - p0).count();
      if (sup == "seed_ab_reseed" && U_sup > L_root) {
        auto rstart = std::chrono::steady_clock::now();
        for (int att = 0; att < 10; ++att) {
          double el = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - rstart).count();
          if (el > 1000.0) break;
          uint64_t ik = (uint64_t)w.seed * 1000000ULL + (uint64_t)w.idx * 100ULL + (uint64_t)att;
          uint32_t rs = (uint32_t)pg_key(master, 'X', ik, (uint64_t)w.W);
          CovLaCAM PC(G, starts, targets, "coverage", (int)(rs & 0x7fffffff), false, &PVal.D);
          PC.use_pibt = true; PC.heuristic = "max_amst";
          auto cand = PC.searched_route_seed(20 * (int)comps[w.mi].size(), 8);
          el = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - rstart).count();
          if (el > 1000.0) { over_cap = 1; break; }
          if (cand.first >= 0 && cand.first < U_sup && PVal.validate_plan_w(cand.first, cand.second)) {
            U_sup = cand.first; plan = std::move(cand.second);
          }
        }
      }
      t_search = t_ret = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - p0).count();
    } else if (sup == "cts_cbs") {
      int mk = cbsbase::solve(G, starts, targets, 2000, &plan);
      t_search = t_ret = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - p0).count();
      U_sup = mk; first_U = mk; t_first = t_ret;
      over_cap = (t_ret > 2000.0) ? 1 : 0;
    } else if (sup == "lacam_anytime") {
      CovLaCAM PL(G, starts, targets, "coverage", w.seed * 100 + w.win, false, &PVal.D);
      PL.use_pibt = true; PL.heuristic = "max_amst"; PL.warm_cost = -1;
      auto r = PL.solve(2000);
      t_ret = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - p0).count();
      t_search = PL.t_total;
      t_first = PL.t_first;
      first_U = PL.mk_first;
      U_sup = r.first;
      plan = std::move(PL.path);
      over_cap = (t_ret > 2000.0) ? 1 : 0;
    } else {
      fprintf(stderr, "Unknown supplier: %s\n", supplier_c);
      return 1;
    }

    int plan_ok = (U_sup >= 0) ? 1 : 0;
    int plan_valid = 0;
    auto v0 = std::chrono::steady_clock::now();
    if (plan_ok) {
      plan_valid = PVal.validate_plan_w(U_sup, plan) ? 1 : 0;
      if (!plan_valid) {
        fprintf(stderr, "phase2_supplier: VALIDATOR FAILED on %s %s %d %d -- ABORT\n",
                supplier_c, HOLDOUT_MAPS[w.mi].key, w.seed, w.win);
        return 1;
      }
    }
    t_val = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - v0).count();

    int root_cert = (plan_valid && U_sup == L_root) ? 1 : 0;
    std::string raw_o = "plan_fail", eff_o = "plan_fail", loop_term = "plan_fail";
    double judge_ms = 0.0, loop_ms = 0.0;
    int direct_cert = 0, final_U = -1, final_opt = 0, adopts = 0;
    if (plan_valid) {
      uint64_t hbase = pg_key(master, 'S', (uint64_t)(w.seed * 1000 + w.idx), (uint64_t)sup.size());
      run_care_direct_and_loop(G, starts, targets, PVal.D, U_sup, L_root, hbase, 1000.0,
                               raw_o, eff_o, judge_ms, direct_cert,
                               loop_term, final_U, final_opt, adopts, loop_ms);
    }
    out << sup << "," << HOLDOUT_MAPS[w.mi].key << "," << w.seed << "," << w.win << ","
        << w.U << "," << L_root << "," << plan_ok << "," << plan_valid << "," << U_sup << ","
        << root_cert << "," << t_first << "," << first_U << "," << t_search << "," << t_ret << ","
        << t_val << "," << over_cap << "," << raw_o << "," << eff_o << "," << judge_ms << ","
        << direct_cert << "," << loop_term << "," << final_U << "," << final_opt << ","
        << adopts << "," << loop_ms << "," << sched_getcpu() << "\n";
    if ((wi + 1) % 90 == 0 || wi + 1 == windows.size()) {
      printf("phase2_supplier[%s]: %zu/%zu done\n", supplier_c, wi + 1, windows.size());
      fflush(stdout);
    }
  }
  out.flush();
  bool ok = out.good();
  out.close();
  for (int mi = 0; mi < 4; ++mi) delete maps[mi];
  if (!ok || std::rename(tmp.c_str(), out_csv) != 0) return 1;
  return 0;
}


static int run_phase2_dist_manifest(const char* out_path) {
  const int N = 30, W = 40, NWINS = 3, TOT = W * NWINS, NCLUST = 6;
  std::string tmp = std::string(out_path) + ".tmp";
  std::ofstream mf(tmp);
  if (!mf) return 1;
  int total_rows = 0;
  for (int mi = 0; mi < 4; ++mi) {
    Graph* G = new Graph(HOLDOUT_MAPS[mi].path);
    if (G->V.empty()) return 1;
    vector<Vertex*> R = pg_largest_component(G);
    uint64_t master_c = pg_key(0x50D0072026ULL, 'C', (uint64_t)mi, 0);
    uint64_t master_u = pg_key(0x50D0072026ULL, 'U', (uint64_t)mi, 0);
    for (int seed = 50000; seed <= 50009; ++seed) {

      vector<Vertex*> RR = R;
      std::mt19937 pr((uint32_t)pg_key(master_c, 'P', (uint64_t)seed, 0));
      std::shuffle(RR.begin(), RR.end(), pr);
      Config cur_pos;
      std::set<int> used_pool;
      for (int i = 0; i < N; ++i) { cur_pos.push_back(RR[i]); used_pool.insert(RR[i]->id); }
      vector<Vertex*> centers;
      for (int k = 0; k < NCLUST; ++k) centers.push_back(RR[N + k]);
      std::mt19937 qr((uint32_t)pg_key(master_c, 'Q', (uint64_t)seed, 0));
      vector<Vertex*> pool;
      for (int tries = 0; (int)pool.size() < TOT && tries < 200 * TOT; ++tries) {
        Vertex* v = centers[qr() % NCLUST];
        int steps = (int)(qr() % 6);
        for (int st = 0; st < steps; ++st)
          if (!v->neighbor.empty()) v = v->neighbor[qr() % v->neighbor.size()];
        if (!used_pool.count(v->id)) { used_pool.insert(v->id); pool.push_back(v); }
      }
      for (Vertex* v : R) {
        if ((int)pool.size() >= TOT) break;
        if (!used_pool.count(v->id)) { used_pool.insert(v->id); pool.push_back(v); }
      }
      if ((int)pool.size() < TOT) { fprintf(stderr, "dist_manifest: pool shortfall\n"); return 1; }

      for (int win = 0; win < NWINS; ++win) {
        int idx = win * W;
        Config wt_clust(pool.begin() + idx, pool.begin() + idx + W);


        std::set<int> start_ids;
        for (Vertex* v : cur_pos) start_ids.insert(v->id);
        vector<Vertex*> elig;
        elig.reserve(R.size());
        for (Vertex* v : R) if (!start_ids.count(v->id)) elig.push_back(v);
        std::mt19937 ur((uint32_t)pg_key(master_u, 'Q', (uint64_t)(seed * 1000 + win), (uint64_t)W));
        std::shuffle(elig.begin(), elig.end(), ur);
        Config wt_unif(elig.begin(), elig.begin() + W);


        Config next_pos;
        for (int d = 0; d < 2; ++d) {
          const char* dname = (d == 0) ? "clustered" : "uniform";
          const Config& wt = (d == 0) ? wt_clust : wt_unif;
          uint64_t mkey = (d == 0) ? master_c : master_u;
          uint32_t s1 = (uint32_t)pg_key(mkey, 'C', (uint64_t)(seed * 1000 + idx), (uint64_t)W);
          uint32_t s2 = (uint32_t)pg_key(mkey, 'T', (uint64_t)(seed * 1000 + idx), (uint64_t)W);
          CovLaCAM PVal(G, cur_pos, wt, "coverage", 0);
          CovLaCAM P1(G, cur_pos, wt, "coverage", (int)(s1 & 0x7fffffff), false, &PVal.D);
          P1.use_pibt = true; P1.heuristic = "max_amst";
          auto r1 = P1.greedy_route_seed(20 * (int)R.size());
          CovLaCAM P2(G, cur_pos, wt, "coverage", (int)(s2 & 0x7fffffff), false, &PVal.D);
          P2.use_pibt = true; P2.heuristic = "max_amst";
          auto r2 = P2.searched_route_seed(20 * (int)R.size(), 8);
          int U = -1;
          vector<Config> best_plan;
          if (r1.first >= 0) { U = r1.first; best_plan = std::move(r1.second); }
          if (r2.first >= 0 && (U < 0 || r2.first < U)) { U = r2.first; best_plan = std::move(r2.second); }
          if (U < 0 || !PVal.validate_plan_w(U, best_plan)) {
            fprintf(stderr, "dist_manifest: seed fail on %s %s %d %d\n", dname, HOLDOUT_MAPS[mi].key, seed, win);
            return 1;
          }
          WMask S0 = PVal.cover_w(cur_pos);
          int L = std::max({PVal.h_bottleneck_w(cur_pos, S0), PVal.h_pack_w(S0), PVal.h_amst_w(cur_pos, S0)});
          PilotInstance pi; pi.starts = cur_pos; pi.targets = wt;
          std::string fp = pg_fingerprint(pi);
          mf << "WIN " << dname << " " << HOLDOUT_MAPS[mi].key << " " << seed << " " << win
             << " " << idx << " " << W << " " << U << " " << L << " " << fp << "\n";
          mf << "POS";
          for (Vertex* v : cur_pos) mf << " " << (v->index / G->width) << " " << (v->index % G->width);
          mf << "\nTGT";
          for (Vertex* v : wt) mf << " " << (v->index / G->width) << " " << (v->index % G->width);
          mf << "\n";
          total_rows++;
          if (d == 0) next_pos = best_plan.back();
        }
        cur_pos = std::move(next_pos);
      }
    }
    delete G;
  }
  mf.flush();
  bool ok = mf.good() && total_rows == 240;
  mf.close();
  if (!ok || std::rename(tmp.c_str(), out_path) != 0) return 1;
  printf("phase2_dist_manifest: wrote %d paired windows -> %s\n", total_rows, out_path);
  return 0;
}

static int run_phase2_dist_exec(const char* manifest_path, const char* out_csv, int cpu) {
  cpu_set_t cs; CPU_ZERO(&cs); CPU_SET(cpu, &cs);
  pthread_setaffinity_np(pthread_self(), sizeof(cs), &cs);
  if (sched_getcpu() != cpu) return 1;
  std::ifstream input(manifest_path);
  if (!input) return 1;
  Graph* maps[4];
  for (int mi = 0; mi < 4; ++mi) {
    maps[mi] = new Graph(HOLDOUT_MAPS[mi].path);
    if (maps[mi]->V.empty()) return 1;
  }
  std::string tmp = std::string(out_csv) + ".tmp";
  std::ofstream out(tmp);
  if (!out) return 1;
  out << "dist,map,seed,win,U,L_root,root_cert,care_raw,care_eff,care_ms,direct_cert,"
         "loop_terminal,final_U,final_opt,adopts,loop_ms,cpu\n";
  std::string line;
  int rows = 0;
  while (std::getline(input, line)) {
    if (line.rfind("WIN ", 0) != 0) continue;
    std::istringstream hdr(line.substr(4));
    std::string dist, mkey, fp;
    int seed = 0, win = 0, idx = 0, W = 0, U = 0, L = 0;
    hdr >> dist >> mkey >> seed >> win >> idx >> W >> U >> L >> fp;
    int mi = -1;
    for (int k = 0; k < 4; ++k) if (mkey == HOLDOUT_MAPS[k].key) mi = k;
    if (mi < 0) return 1;
    std::string pl, tl, tag;
    if (!std::getline(input, pl) || !std::getline(input, tl)) return 1;
    vector<std::pair<int, int>> pxy, txy;
    std::istringstream ps(pl), ts(tl);
    ps >> tag; for (int i = 0; i < 30; ++i) { int y, x; ps >> y >> x; pxy.push_back({y, x}); }
    ts >> tag; for (int i = 0; i < W; ++i) { int y, x; ts >> y >> x; txy.push_back({y, x}); }
    Graph* G = maps[mi];
    Config starts = make_config(G, pxy), targets = make_config(G, txy);
    PilotInstance pi; pi.starts = starts; pi.targets = targets;
    if (pg_fingerprint(pi) != fp) { fprintf(stderr, "phase2_dist_exec: fp mismatch\n"); return 1; }
    CovLaCAM PVal(G, starts, targets, "coverage", 0);
    WMask S0 = PVal.cover_w(starts);
    int Lc = std::max({PVal.h_bottleneck_w(starts, S0), PVal.h_pack_w(S0), PVal.h_amst_w(starts, S0)});
    if (Lc != L) return 1;
    uint64_t master = pg_key(0x50D0072026ULL, (dist == "clustered" ? 'C' : 'U'), (uint64_t)mi, 0);
    uint64_t hbase = pg_key(master, 'L', (uint64_t)(seed * 1000 + idx), (uint64_t)W);
    std::string raw_o, eff_o, loop_term;
    double judge_ms = 0.0, loop_ms = 0.0;
    int direct_cert = 0, final_U = U, final_opt = 0, adopts = 0;
    run_care_direct_and_loop(G, starts, targets, PVal.D, U, L, hbase, 1000.0,
                             raw_o, eff_o, judge_ms, direct_cert,
                             loop_term, final_U, final_opt, adopts, loop_ms);
    out << dist << "," << mkey << "," << seed << "," << win << "," << U << "," << L << ","
        << (U == L ? 1 : 0) << "," << raw_o << "," << eff_o << "," << judge_ms << ","
        << direct_cert << "," << loop_term << "," << final_U << "," << final_opt << ","
        << adopts << "," << loop_ms << "," << sched_getcpu() << "\n";
    rows++;
  }
  out.flush();
  bool ok = out.good() && rows == 240;
  out.close();
  for (int mi = 0; mi < 4; ++mi) delete maps[mi];
  if (!ok || std::rename(tmp.c_str(), out_csv) != 0) return 1;
  printf("phase2_dist_exec: %d rows -> %s\n", rows, out_csv);
  return 0;
}


static int run_phase2_gate_reseed(const char* manifest_path, const char* out_csv, int cpu) {
  cpu_set_t cs; CPU_ZERO(&cs); CPU_SET(cpu, &cs);
  pthread_setaffinity_np(pthread_self(), sizeof(cs), &cs);
  if (sched_getcpu() != cpu) return 1;
  vector<Phase2Win> windows;
  if (!load_holdout_windows(manifest_path, windows)) return 1;
  Graph* maps[4]; vector<Vertex*> comps[4];
  for (int mi = 0; mi < 4; ++mi) {
    maps[mi] = new Graph(HOLDOUT_MAPS[mi].path);
    if (maps[mi]->V.empty()) return 1;
    comps[mi] = pg_largest_component(maps[mi]);
  }
  std::string tmp = std::string(out_csv) + ".tmp";
  std::ofstream out(tmp);
  if (!out) return 1;
  out << "trial,order,mode,arm,map,seed,win,U_init,L_root,care_ms,care_outcome,"
         "downstream_called,attempts,downstream_ms,total_ms,final_U,improved,proven_opt,overrun,cpu\n";

  for (int trial = 0; trial < 3; ++trial) {
    std::string order = (trial % 2 == 0) ? "AB" : "BA";
    for (const std::string& mode : {std::string("matched_downstream"), std::string("matched_total")}) {
      for (const Phase2Win& w : windows) {
        if (w.U == w.L) continue;
        Graph* G = maps[w.mi];
        Config starts = make_config(G, w.starts), targets = make_config(G, w.targets);
        CovLaCAM PVal(G, starts, targets, "coverage", 0);
        uint64_t master = pg_key(0x40D0072026ULL, 'H', (uint64_t)w.mi, 0);
        vector<vector<int>> dst(30, vector<int>(w.W)), dtt(w.W, vector<int>(w.W));
        for (int i = 0; i < 30; ++i)
          for (int t = 0; t < w.W; ++t) dst[i][t] = PVal.D[t][starts[i]->id];
        for (int u = 0; u < w.W; ++u)
          for (int v = 0; v < w.W; ++v) dtt[u][v] = PVal.D[u][targets[v]->id];

        auto run_arm = [&](const std::string& arm) {
          auto t0 = std::chrono::steady_clock::now();
          double care_ms = 0.0, down_ms = 0.0;
          std::string care_out = "skipped";
          int down_called = 0, attempts = 0, best_u = w.U, proven_opt = 0, overrun = 0;
          bool skip_down = false;
          if (arm == "care_gated") {
            auto c0 = std::chrono::steady_clock::now();
            RouteJudge J = route_judge(30, w.W, dst, dtt, w.U - 1, 10000, 5000000, 1000.0);
            if (J.outcome == "relaxation_feasible" && !verify_route_witness(J, 30, w.W, w.U - 1, dst, dtt))
              std::exit(1);
            care_ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - c0).count();
            care_out = (care_ms > 1000.0) ? "undecided_timeout_postcheck" : J.outcome;
            if (care_out == "certified_by_route_relaxation") {
              proven_opt = 1;
              skip_down = true;
            }
          }
          if (!skip_down) {
            double down_cap = (mode == "matched_total" && arm == "care_gated")
                                  ? std::max(0.0, 1000.0 - care_ms)
                                  : 1000.0;
            if (down_cap > 0.0) {
              down_called = 1;
              auto d0 = std::chrono::steady_clock::now();
              auto delapsed = [&]() {
                return std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - d0).count();
              };
              while (attempts < 10 && delapsed() <= down_cap) {
                uint64_t ik = (uint64_t)w.seed * 1000000ULL + (uint64_t)w.idx * 100ULL + (uint64_t)attempts;
                uint32_t rs = (uint32_t)pg_key(master, 'X', ik, (uint64_t)w.W);
                CovLaCAM cand(G, starts, targets, "coverage", (int)(rs & 0x7fffffff), false, &PVal.D);
                cand.use_pibt = true; cand.heuristic = "max_amst";
                auto p = cand.searched_route_seed(20 * (int)comps[w.mi].size(), 8);
                attempts++;
                if (delapsed() > down_cap) { overrun = 1; break; }
                if (p.first >= 0 && p.first < best_u) {
                  if (!PVal.validate_plan_w(p.first, p.second)) std::exit(1);
                  best_u = p.first;
                }
              }
              down_ms = delapsed();
            } else {
              overrun = 1;
            }
          }
          double total_ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
          out << trial << "," << order << "," << mode << "," << arm << ","
              << HOLDOUT_MAPS[w.mi].key << "," << w.seed << "," << w.win << ","
              << w.U << "," << w.L << "," << care_ms << "," << care_out << ","
              << down_called << "," << attempts << "," << down_ms << "," << total_ms << ","
              << best_u << "," << (best_u < w.U ? 1 : 0) << "," << proven_opt << ","
              << overrun << "," << sched_getcpu() << "\n";
        };
        if (order == "AB") { run_arm("blind"); run_arm("care_gated"); }
        else { run_arm("care_gated"); run_arm("blind"); }
      }
    }
    printf("phase2_gate_reseed: trial %d/3 complete\n", trial + 1);
    fflush(stdout);
  }
  out.flush();
  bool ok = out.good();
  out.close();
  for (int mi = 0; mi < 4; ++mi) delete maps[mi];
  if (!ok || std::rename(tmp.c_str(), out_csv) != 0) return 1;
  return 0;
}


static int run_phase2_gate_lacam(const char* manifest_path, const char* out_csv,
                                 int budget_ms, int cpu) {
  cpu_set_t cs; CPU_ZERO(&cs); CPU_SET(cpu, &cs);
  pthread_setaffinity_np(pthread_self(), sizeof(cs), &cs);
  if (sched_getcpu() != cpu) return 1;
  vector<Phase2Win> windows;
  if (!load_holdout_windows(manifest_path, windows)) return 1;
  Graph* maps[4]; vector<Vertex*> comps[4];
  for (int mi = 0; mi < 4; ++mi) {
    maps[mi] = new Graph(HOLDOUT_MAPS[mi].path);
    if (maps[mi]->V.empty()) return 1;
    comps[mi] = pg_largest_component(maps[mi]);
  }
  std::string tmp = std::string(out_csv) + ".tmp";
  std::ofstream out(tmp);
  if (!out) return 1;
  out << "order,arm,map,seed,win,U_init,L_root,care_ms,care_outcome,downstream_called,"
         "lacam_search_ms,lacam_return_ms,total_ms,final_U,improved,proven_opt,opt_source,overrun,cpu\n";

  int eval_idx = 0;
  for (const Phase2Win& w : windows) {
    if (w.U == w.L) continue;
    Graph* G = maps[w.mi];
    Config starts = make_config(G, w.starts), targets = make_config(G, w.targets);
    CovLaCAM PVal(G, starts, targets, "coverage", 0);

    uint64_t master = pg_key(0x40D0072026ULL, 'H', (uint64_t)w.mi, 0);
    uint32_t s1 = (uint32_t)pg_key(master, 'C', (uint64_t)(w.seed * 1000 + w.idx), (uint64_t)w.W);
    uint32_t s2 = (uint32_t)pg_key(master, 'T', (uint64_t)(w.seed * 1000 + w.idx), (uint64_t)w.W);
    CovLaCAM P1(G, starts, targets, "coverage", (int)(s1 & 0x7fffffff), false, &PVal.D);
    P1.use_pibt = true; P1.heuristic = "max_amst";
    auto r1 = P1.greedy_route_seed(20 * (int)comps[w.mi].size());
    CovLaCAM P2(G, starts, targets, "coverage", (int)(s2 & 0x7fffffff), false, &PVal.D);
    P2.use_pibt = true; P2.heuristic = "max_amst";
    auto r2 = P2.searched_route_seed(20 * (int)comps[w.mi].size(), 8);
    int U_inc = r1.first; vector<Config> inc_plan = std::move(r1.second);
    if (r2.first >= 0 && (U_inc < 0 || r2.first < U_inc)) { U_inc = r2.first; inc_plan = std::move(r2.second); }
    if (U_inc != w.U) return 1;

    vector<vector<int>> dst(30, vector<int>(w.W)), dtt(w.W, vector<int>(w.W));
    for (int i = 0; i < 30; ++i)
      for (int t = 0; t < w.W; ++t) dst[i][t] = PVal.D[t][starts[i]->id];
    for (int u = 0; u < w.W; ++u)
      for (int v = 0; v < w.W; ++v) dtt[u][v] = PVal.D[u][targets[v]->id];

    std::string order = (eval_idx % 2 == 0) ? "AB" : "BA";
    auto run_arm = [&](const std::string& arm) {
      auto t0 = std::chrono::steady_clock::now();
      double care_ms = 0.0, l_search = 0.0, l_ret = 0.0;
      std::string care_out = "skipped", opt_src = "none";
      int down_called = 0, final_U = w.U, proven_opt = 0, overrun = 0;
      bool skip = false;
      if (arm == "care_gated") {
        auto c0 = std::chrono::steady_clock::now();
        RouteJudge J = route_judge(30, w.W, dst, dtt, w.U - 1, 10000, 5000000, 1000.0);
        if (J.outcome == "relaxation_feasible" && !verify_route_witness(J, 30, w.W, w.U - 1, dst, dtt))
          std::exit(1);
        care_ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - c0).count();
        care_out = (care_ms > 1000.0) ? "undecided_timeout_postcheck" : J.outcome;
        if (care_out == "certified_by_route_relaxation") {
          proven_opt = 1;
          opt_src = "care";
          skip = true;
        }
      }
      if (!skip) {
        int rem_ms = (arm == "care_gated") ? std::max(0, (int)std::floor((double)budget_ms - care_ms)) : budget_ms;
        if (rem_ms > 0) {
          down_called = 1;
          auto l0 = std::chrono::steady_clock::now();
          CovLaCAM PL(G, starts, targets, "coverage", w.seed * 100 + w.win, false, &PVal.D);
          PL.use_pibt = true; PL.heuristic = "max_amst";
          PL.warm_cost = U_inc; PL.warm_path = inc_plan;
          auto r = PL.solve(rem_ms);
          l_ret = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - l0).count();
          l_search = PL.t_total;
          if (r.first >= 0 && r.first < final_U) {
            if (!PVal.validate_plan_w(r.first, PL.path)) std::exit(1);
            final_U = r.first;
          }
          if (r.second == "optimal") {
            proven_opt = 1;
            opt_src = "lacam_exhaust";
          }
        }
      }
      double total_ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
      if (total_ms > (double)budget_ms) overrun = 1;
      out << order << "," << arm << "," << HOLDOUT_MAPS[w.mi].key << "," << w.seed << "," << w.win << ","
          << w.U << "," << w.L << "," << care_ms << "," << care_out << "," << down_called << ","
          << l_search << "," << l_ret << "," << total_ms << "," << final_U << ","
          << (final_U < w.U ? 1 : 0) << "," << proven_opt << "," << opt_src << ","
          << overrun << "," << sched_getcpu() << "\n";
    };
    if (order == "AB") { run_arm("blind"); run_arm("care_gated"); }
    else { run_arm("care_gated"); run_arm("blind"); }
    eval_idx++;
    if (eval_idx % 50 == 0 || eval_idx == 337) {
      printf("phase2_gate_lacam: %d/337 done\n", eval_idx);
      fflush(stdout);
    }
  }
  out.flush();
  bool ok = out.good() && eval_idx == 337;
  out.close();
  for (int mi = 0; mi < 4; ++mi) delete maps[mi];
  if (!ok || std::rename(tmp.c_str(), out_csv) != 0) return 1;
  return 0;
}


static int run_phase3_practical_ablation(const char* manifest_path, const char* out_csv, int cpu) {
  cpu_set_t cs; CPU_ZERO(&cs); CPU_SET(cpu, &cs);
  pthread_setaffinity_np(pthread_self(), sizeof(cs), &cs);
  if (sched_getcpu() != cpu) return 1;

  std::ifstream mf(manifest_path);
  if (!mf) return 1;
  Graph* maps[4] = {nullptr, nullptr, nullptr, nullptr};
  std::string tmp = std::string(out_csv) + ".tmp";
  std::ofstream out(tmp);
  if (!out) return 1;
  out << "map,N,W,rho,seed,U,L_root,dom_mean,dom_max,variant,raw_outcome,eff_outcome,"
         "runtime_ms,nodes,hk_calls,hk_cache_hits,hk_cache_misses,max_k,cpu\n";

  struct VarDef { const char* name; RouteJudgeOptions opts; };
  VarDef vars[4] = {
      {"full", {true, true, true}},
      {"no_pair", {false, true, true}},
      {"static_order", {true, false, true}},
      {"no_memo", {true, true, false}},
  };

  std::string line;
  int eval_cnt = 0;
  while (std::getline(mf, line)) {
    if (line.rfind("WIN ", 0) != 0) continue;
    std::istringstream ss(line.substr(4));
    std::string mkey, fp;
    int N = 0, W = 0, seed = 0, U = 0, L = 0;
    ss >> mkey >> N >> W >> seed >> U >> L >> fp;
    std::string pl, tl, tag;
    if (!std::getline(mf, pl) || !std::getline(mf, tl)) return 1;
    if (U <= L || U <= 0) continue;
    int mi = -1;
    for (int k = 0; k < 4; ++k) if (mkey == HOLDOUT_MAPS[k].key) mi = k;
    if (mi < 0) return 1;
    if (!maps[mi]) maps[mi] = new Graph(HOLDOUT_MAPS[mi].path);
    Graph* G = maps[mi];
    vector<std::pair<int, int>> pxy, txy;
    std::istringstream ps(pl), ts(tl);
    ps >> tag; for (int i = 0; i < N; ++i) { int y, x; ps >> y >> x; pxy.push_back({y, x}); }
    ts >> tag; for (int i = 0; i < W; ++i) { int y, x; ts >> y >> x; txy.push_back({y, x}); }
    Config starts = make_config(G, pxy), targets = make_config(G, txy);
    PilotInstance pi; pi.starts = starts; pi.targets = targets;
    if (pg_fingerprint(pi) != fp) return 1;
    CovLaCAM PVal(G, starts, targets, "coverage", 0);
    vector<vector<int>> dst(N, vector<int>(W)), dtt(W, vector<int>(W));
    for (int i = 0; i < N; ++i)
      for (int t = 0; t < W; ++t) dst[i][t] = PVal.D[t][starts[i]->id];
    for (int u = 0; u < W; ++u)
      for (int v = 0; v < W; ++v) dtt[u][v] = PVal.D[u][targets[v]->id];
    int T = U - 1;
    long dom_sum = 0; int dom_max = 0;
    for (int t = 0; t < W; ++t) {
      int c = 0;
      for (int i = 0; i < N; ++i) if (dst[i][t] >= 0 && dst[i][t] <= T) c++;
      dom_sum += c; if (c > dom_max) dom_max = c;
    }
    double dom_mean = W > 0 ? (double)dom_sum / (double)W : 0.0;
    int rho = (W + N - 1) / N;

    std::string full_concl;
    for (int vi = 0; vi < 4; ++vi) {
      auto t0 = std::chrono::steady_clock::now();
      RouteJudge J = route_judge(N, W, dst, dtt, T, 10000, 5000000, 1000.0, vars[vi].opts);
      if (J.outcome == "relaxation_feasible" && !verify_route_witness(J, N, W, T, dst, dtt)) return 1;
      double ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
      std::string eff = (ms > 1000.0) ? "undecided_timeout_postcheck" : J.outcome;
      if (vi == 0 && (eff == "certified_by_route_relaxation" || eff == "relaxation_feasible"))
        full_concl = eff;
      if (vi > 0 && !full_concl.empty() &&
          (eff == "certified_by_route_relaxation" || eff == "relaxation_feasible") &&
          eff != full_concl) {
        fprintf(stderr, "phase3_practical_ablation: DISAGREEMENT -- ABORT\n");
        return 1;
      }
      out << mkey << "," << N << "," << W << "," << rho << "," << seed << "," << U << "," << L
          << "," << dom_mean << "," << dom_max << "," << vars[vi].name << "," << J.outcome << ","
          << eff << "," << ms << "," << J.master_nodes << "," << J.hk_calls << ","
          << J.hk_cache_hits << "," << J.hk_cache_misses << "," << J.max_k << "," << sched_getcpu() << "\n";
    }
    eval_cnt++;
    if (eval_cnt % 150 == 0 || eval_cnt == 782) {
      printf("phase3_practical_ablation: %d/782 done\n", eval_cnt);
      fflush(stdout);
    }
  }
  out.flush();
  bool ok = out.good() && eval_cnt == 782;
  out.close();
  for (int k = 0; k < 4; ++k) delete maps[k];
  if (!ok || std::rename(tmp.c_str(), out_csv) != 0) return 1;
  return 0;
}

static int run_phase3_holdout6_exact(const char* manifest_path, const char* out_csv,
                                     int budget_ms, int cpu) {
  cpu_set_t cs; CPU_ZERO(&cs); CPU_SET(cpu, &cs);
  pthread_setaffinity_np(pthread_self(), sizeof(cs), &cs);
  if (sched_getcpu() != cpu) return 1;
  std::set<std::tuple<std::string, int, int>> targets6 = {
      {"random", 10008, 1}, {"room", 10001, 0}, {"room", 10015, 2},
      {"room", 10017, 0}, {"room", 10019, 0}, {"warehouse", 10000, 0},
  };
  vector<Phase2Win> windows;
  if (!load_holdout_windows(manifest_path, windows)) return 1;
  Graph* maps[4]; vector<Vertex*> comps[4];
  for (int mi = 0; mi < 4; ++mi) {
    maps[mi] = new Graph(HOLDOUT_MAPS[mi].path);
    comps[mi] = pg_largest_component(maps[mi]);
  }
  std::ofstream out(out_csv);
  if (!out) return 1;
  out << "map,seed,win,U_frozen,L_root,L_route,best_U,exact_status,opt_proved,elapsed_ms,states\n";
  for (const Phase2Win& w : windows) {
    std::string mkey = HOLDOUT_MAPS[w.mi].key;
    if (!targets6.count({mkey, w.seed, w.win})) continue;
    Graph* G = maps[w.mi];
    Config starts = make_config(G, w.starts), targets = make_config(G, w.targets);
    CovLaCAM PVal(G, starts, targets, "coverage", 0);
    uint64_t master = pg_key(0x40D0072026ULL, 'H', (uint64_t)w.mi, 0);
    uint32_t s1 = (uint32_t)pg_key(master, 'C', (uint64_t)(w.seed * 1000 + w.idx), (uint64_t)w.W);
    uint32_t s2 = (uint32_t)pg_key(master, 'T', (uint64_t)(w.seed * 1000 + w.idx), (uint64_t)w.W);
    CovLaCAM P1(G, starts, targets, "coverage", (int)(s1 & 0x7fffffff), false, &PVal.D);
    P1.use_pibt = true; P1.heuristic = "max_amst";
    auto r1 = P1.greedy_route_seed(20 * (int)comps[w.mi].size());
    CovLaCAM P2(G, starts, targets, "coverage", (int)(s2 & 0x7fffffff), false, &PVal.D);
    P2.use_pibt = true; P2.heuristic = "max_amst";
    auto r2 = P2.searched_route_seed(20 * (int)comps[w.mi].size(), 8);
    int best_u = r1.first; vector<Config> best_p = std::move(r1.second);
    if (r2.first >= 0 && (best_u < 0 || r2.first < best_u)) { best_u = r2.first; best_p = std::move(r2.second); }
    for (int att = 0; att < 10; ++att) {
      uint64_t ik = (uint64_t)w.seed * 1000000ULL + (uint64_t)w.idx * 100ULL + (uint64_t)att;
      uint32_t rs = (uint32_t)pg_key(master, 'X', ik, (uint64_t)w.W);
      CovLaCAM PC(G, starts, targets, "coverage", (int)(rs & 0x7fffffff), false, &PVal.D);
      PC.use_pibt = true; PC.heuristic = "max_amst";
      auto cand = PC.searched_route_seed(20 * (int)comps[w.mi].size(), 8);
      if (cand.first >= 0 && cand.first < best_u && PVal.validate_plan_w(cand.first, cand.second)) {
        best_u = cand.first; best_p = std::move(cand.second);
      }
    }
    vector<vector<int>> dst(30, vector<int>(w.W)), dtt(w.W, vector<int>(w.W));
    for (int i = 0; i < 30; ++i)
      for (int t = 0; t < w.W; ++t) dst[i][t] = PVal.D[t][starts[i]->id];
    for (int u = 0; u < w.W; ++u)
      for (int v = 0; v < w.W; ++v) dtt[u][v] = PVal.D[u][targets[v]->id];
    int lo = w.L, hi = best_u;
    while (lo < hi) {
      int mid = lo + (hi - lo) / 2;
      RouteJudge J = route_judge(30, w.W, dst, dtt, mid, 10000, 5000000, 30000.0);
      if (J.outcome == "certified_by_route_relaxation") lo = mid + 1;
      else if (J.outcome == "relaxation_feasible") hi = mid;
      else break;
    }
    int l_route = (lo == hi) ? lo : -1;

    auto t0 = std::chrono::steady_clock::now();
    CovLaCAM PX(G, starts, targets, "coverage", w.seed * 100 + w.win, false, &PVal.D);
    PX.use_pibt = true; PX.heuristic = "max_amst";
    PX.warm_cost = best_u; PX.warm_path = best_p;
    auto res = PX.solve(budget_ms);
    double ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
    if (res.first >= 0 && res.first < best_u && PVal.validate_plan_w(res.first, PX.path))
      best_u = res.first;
    int opt_p = (res.second == "optimal" || (l_route >= 0 && best_u == l_route)) ? 1 : 0;
    out << mkey << "," << w.seed << "," << w.win << "," << w.U << "," << w.L << ","
        << l_route << "," << best_u << "," << res.second << "," << opt_p << ","
        << ms << "," << PX.num_states << "\n";
    printf("phase3_holdout6_exact: %s/%d/w%d L_route=%d best_U=%d status=%s (%.1fms)\n",
           mkey.c_str(), w.seed, w.win, l_route, best_u, res.second.c_str(), ms);
    fflush(stdout);
  }
  for (int mi = 0; mi < 4; ++mi) delete maps[mi];
  return 0;
}

static int run_phase4_ttp249(const char* manifest_path, const char* ref_csv_path,
                             const char* out_csv, int budget_ms, int cpu) {
  cpu_set_t cs; CPU_ZERO(&cs); CPU_SET(cpu, &cs);
  pthread_setaffinity_np(pthread_self(), sizeof(cs), &cs);
  if (sched_getcpu() != cpu) { fprintf(stderr, "phase4_ttp249: CPU mismatch\n"); return 1; }


  std::set<std::tuple<std::string, int, int>> cert249;
  {
    std::ifstream rf(ref_csv_path);
    if (!rf) { fprintf(stderr, "phase4_ttp249: cannot open %s\n", ref_csv_path); return 1; }
    std::string hdr, line;
    std::getline(rf, hdr);

    vector<std::string> cols;
    {
      std::istringstream hs(hdr);
      std::string tok;
      while (std::getline(hs, tok, ',')) cols.push_back(tok);
    }
    int c_map = -1, c_seed = -1, c_win = -1, c_jo = -1;
    for (int i = 0; i < (int)cols.size(); ++i) {
      if (cols[i] == "map") c_map = i;
      else if (cols[i] == "seed") c_seed = i;
      else if (cols[i] == "win") c_win = i;
      else if (cols[i] == "judge_outcome") c_jo = i;
    }
    if (c_map < 0 || c_seed < 0 || c_win < 0 || c_jo < 0) {
      fprintf(stderr, "phase4_ttp249: bad header in %s\n", ref_csv_path);
      return 1;
    }
    while (std::getline(rf, line)) {
      if (line.empty()) continue;
      vector<std::string> vals;
      std::istringstream ls(line);
      std::string tok;
      while (std::getline(ls, tok, ',')) vals.push_back(tok);
      if ((int)vals.size() <= std::max({c_map, c_seed, c_win, c_jo})) continue;
      if (vals[c_jo] == "certified_by_route_relaxation") {
        cert249.insert({vals[c_map], std::stoi(vals[c_seed]), std::stoi(vals[c_win])});
      }
    }
  }
  if ((int)cert249.size() != 249) {
    fprintf(stderr, "phase4_ttp249: expected 249 certified windows, got %zu -- ABORT\n", cert249.size());
    return 1;
  }

  vector<Phase2Win> windows;
  if (!load_holdout_windows(manifest_path, windows)) return 1;
  Graph* maps[4]; vector<Vertex*> comps[4];
  for (int mi = 0; mi < 4; ++mi) {
    maps[mi] = new Graph(HOLDOUT_MAPS[mi].path);
    comps[mi] = pg_largest_component(maps[mi]);
  }
  std::ofstream out(out_csv);
  if (!out) return 1;
  out << "map,seed,win,U_inc,L_root,care_ms,exact_budget_ms,exact_status,proved_by_exact,prove_ms,return_ms,best_U,states,cpu\n";

  int done = 0, n_proved = 0;
  for (const Phase2Win& w : windows) {
    std::string mkey = HOLDOUT_MAPS[w.mi].key;
    if (!cert249.count({mkey, w.seed, w.win})) continue;
    Graph* G = maps[w.mi];
    Config starts = make_config(G, w.starts), targets = make_config(G, w.targets);
    CovLaCAM PVal(G, starts, targets, "coverage", 0);


    uint64_t master = pg_key(0x40D0072026ULL, 'H', (uint64_t)w.mi, 0);
    uint32_t s1 = (uint32_t)pg_key(master, 'C', (uint64_t)(w.seed * 1000 + w.idx), (uint64_t)w.W);
    uint32_t s2 = (uint32_t)pg_key(master, 'T', (uint64_t)(w.seed * 1000 + w.idx), (uint64_t)w.W);
    CovLaCAM P1(G, starts, targets, "coverage", (int)(s1 & 0x7fffffff), false, &PVal.D);
    P1.use_pibt = true; P1.heuristic = "max_amst";
    auto r1 = P1.greedy_route_seed(20 * (int)comps[w.mi].size());
    CovLaCAM P2(G, starts, targets, "coverage", (int)(s2 & 0x7fffffff), false, &PVal.D);
    P2.use_pibt = true; P2.heuristic = "max_amst";
    auto r2 = P2.searched_route_seed(20 * (int)comps[w.mi].size(), 8);
    int best_u = r1.first; vector<Config> best_p = std::move(r1.second);
    if (r2.first >= 0 && (best_u < 0 || r2.first < best_u)) { best_u = r2.first; best_p = std::move(r2.second); }
    if (best_u != w.U || !PVal.validate_plan_w(best_u, best_p)) {
      fprintf(stderr, "phase4_ttp249: incumbent mismatch on %s/%d/w%d (%d vs %d) -- ABORT\n",
              mkey.c_str(), w.seed, w.win, best_u, w.U);
      return 2;
    }


    vector<vector<int>> dst(30, vector<int>(w.W)), dtt(w.W, vector<int>(w.W));
    for (int i = 0; i < 30; ++i)
      for (int t = 0; t < w.W; ++t) dst[i][t] = PVal.D[t][starts[i]->id];
    for (int u = 0; u < w.W; ++u)
      for (int v = 0; v < w.W; ++v) dtt[u][v] = PVal.D[u][targets[v]->id];
    auto c0 = std::chrono::steady_clock::now();
    RouteJudge J = route_judge(30, w.W, dst, dtt, best_u - 1, 10000, 5000000, 1000.0);
    double care_ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - c0).count();
    if (J.outcome != "certified_by_route_relaxation") {
      fprintf(stderr, "phase4_ttp249: CARE re-check failed on %s/%d/w%d (%s) -- ABORT\n",
              mkey.c_str(), w.seed, w.win, J.outcome.c_str());
      return 2;
    }


    auto t0 = std::chrono::steady_clock::now();
    CovLaCAM PX(G, starts, targets, "coverage", w.seed * 100 + w.win, false, &PVal.D);
    PX.use_pibt = true; PX.heuristic = "max_amst";
    PX.warm_cost = best_u; PX.warm_path = best_p;
    auto res = PX.solve(budget_ms);
    double ret_ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();


    if (res.first >= 0 && res.first < best_u && PVal.validate_plan_w(res.first, PX.path)) {
      fprintf(stderr, "phase4_ttp249: SOUNDNESS VIOLATION on %s/%d/w%d: exact found U=%d < CARE-certified %d -- ABORT!\n",
              mkey.c_str(), w.seed, w.win, res.first, best_u);
      return 2;
    }

    int proved = (res.second == "optimal") ? 1 : 0;
    double prove_ms = proved ? ret_ms : -1.0;
    if (proved) n_proved++;
    done++;

    out << mkey << "," << w.seed << "," << w.win << "," << best_u << "," << w.L << ","
        << care_ms << "," << budget_ms << "," << res.second << "," << proved << ","
        << prove_ms << "," << ret_ms << "," << res.first << "," << PX.num_states << "," << cpu << "\n";
    out.flush();
    if (done % 10 == 0 || done == 249 || proved) {
      printf("phase4_ttp249: %d/249 (%s/%d/w%d) status=%s proved=%d ret=%.1fms states=%ld total_proved=%d\n",
             done, mkey.c_str(), w.seed, w.win, res.second.c_str(), proved, ret_ms, PX.num_states, n_proved);
      fflush(stdout);
    }
  }
  for (int mi = 0; mi < 4; ++mi) delete maps[mi];
  if (done != 249) {
    fprintf(stderr, "phase4_ttp249: incomplete (%d/249) -- ABORT\n", done);
    return 1;
  }
  printf("phase4_ttp249 DONE: 249/249 evaluated, proved_by_exact=%d/249, soundness_violations=0\n", n_proved);
  return 0;
}

static int run_phase4_largefleet_gap(const char* manifest_path, const char* sample_csv_path,
                                     const char* out_csv, double total_bisect_ms, int cpu) {
  cpu_set_t cs; CPU_ZERO(&cs); CPU_SET(cpu, &cs);
  pthread_setaffinity_np(pthread_self(), sizeof(cs), &cs);
  if (sched_getcpu() != cpu) { fprintf(stderr, "phase4_largefleet_gap: CPU mismatch\n"); return 1; }

  struct SampleKey {
    std::string stratum_kind;
    std::string orig_outcome;
    int U_orig, L_root_orig;
  };
  std::map<std::tuple<int, int, std::string, int>, SampleKey> sample_map;
  {
    std::ifstream sf(sample_csv_path);
    if (!sf) { fprintf(stderr, "phase4_largefleet_gap: cannot open %s\n", sample_csv_path); return 1; }
    std::string hdr, line;
    std::getline(sf, hdr);
    while (std::getline(sf, line)) {
      if (line.empty()) continue;
      vector<std::string> v;
      std::istringstream ls(line);
      std::string tok;
      while (std::getline(ls, tok, ',')) v.push_back(tok);
      if (v.size() < 8) continue;

      sample_map[{std::stoi(v[0]), std::stoi(v[1]), v[2], std::stoi(v[3])}] = {
          v[4], v[5], std::stoi(v[6]), std::stoi(v[7])
      };
    }
  }
  if (sample_map.empty()) { fprintf(stderr, "phase4_largefleet_gap: empty sample\n"); return 1; }

  const char* MAP_KEYS[4] = {"warehouse", "room", "random", "den520d"};
  Graph* GM[4] = {nullptr, nullptr, nullptr, nullptr};
  vector<Vertex*> RM[4];
  struct Ent { bool fail; int mi, N, W, seed, U, L; std::string fp; vector<std::pair<int,int>> pos, tgt; };
  vector<Ent> ents;
  {
    std::ifstream mf(manifest_path);
    if (!mf) { fprintf(stderr, "phase4_largefleet_gap: missing manifest\n"); return 1; }
    std::string line;
    while (std::getline(mf, line)) {
      if (line.empty()) continue;
      std::istringstream ss(line);
      std::string tag, mkey;
      ss >> tag;
      Ent e;
      if (tag == "WINFAIL") {
        e.fail = true;
        std::string reason;
        ss >> mkey >> e.N >> e.W >> e.seed >> reason;
      } else if (tag == "WIN") {
        e.fail = false;
        ss >> mkey >> e.N >> e.W >> e.seed >> e.U >> e.L >> e.fp;
        std::string pl, tl, t2;
        std::getline(mf, pl); std::getline(mf, tl);
        std::istringstream ps(pl), ts(tl);
        ps >> t2;
        for (int i = 0; i < e.N; ++i) { int y, x; ps >> y >> x; e.pos.push_back({y, x}); }
        ts >> t2;
        for (int i = 0; i < e.W; ++i) { int y, x; ts >> y >> x; e.tgt.push_back({y, x}); }
      } else { return 1; }
      e.mi = -1;
      for (int k = 0; k < 4; ++k) if (mkey == MAP_KEYS[k]) e.mi = k;
      if (e.mi < 0) return 1;
      ents.push_back(std::move(e));
    }
  }

  std::ofstream out(out_csv);
  if (!out) return 1;
  out << "N,W,map,seed,stratum_kind,orig_outcome,U_orig,L_root,L_lo,L_hi,L_exact,U_reseed,opt_certified,gap_lo,gap_hi,dom_mean_U1,dom_max_U1,max_k_obs,bisect_steps,bisect_ms,reseed_ms,bisect_term,cpu\n";

  auto msf = [](std::chrono::steady_clock::time_point a, std::chrono::steady_clock::time_point b) {
    return std::chrono::duration<double, std::milli>(b - a).count();
  };

  int done = 0;
  for (const Ent& e : ents) {
    if (e.fail) continue;
    auto it = sample_map.find({e.N, e.W, MAP_KEYS[e.mi], e.seed});
    if (it == sample_map.end()) continue;
    const SampleKey& sk = it->second;

    if (!GM[e.mi]) {
      GM[e.mi] = new Graph(HOLDOUT_MAPS[e.mi].path);
      RM[e.mi] = pg_largest_component(GM[e.mi]);
    }
    Graph* G = GM[e.mi];
    Config pos = make_config(G, e.pos), wt = make_config(G, e.tgt);
    PilotInstance inst; inst.starts = pos; inst.targets = wt;
    if (pg_fingerprint(inst) != e.fp) { fprintf(stderr, "phase4_largefleet_gap: FINGERPRINT ABORT\n"); return 2; }


    uint64_t master_a = pg_key(0x40D0072026ULL, 'A', (uint64_t)e.mi, 0);
    uint64_t b = (uint64_t)(e.N * 1000 + e.W);
    uint32_t s1 = (uint32_t)pg_key(master_a, 'C', (uint64_t)e.seed, b);
    CovLaCAM P1(G, pos, wt, "coverage", (int)(s1 & 0x7fffffff), true);
    P1.use_pibt = true; P1.heuristic = "max_amst";

    vector<vector<int>> dst(e.N, vector<int>(e.W)), dtt(e.W, vector<int>(e.W));
    for (int i = 0; i < e.N; ++i)
      for (int m = 0; m < e.W; ++m) dst[i][m] = P1.D[m][pos[i]->id];
    for (int u = 0; u < e.W; ++u)
      for (int v = 0; v < e.W; ++v) dtt[u][v] = P1.D[u][wt[v]->id];


    int T0 = e.U - 1;
    long dom_sum = 0; int dom_max_u1 = 0;
    for (int t = 0; t < e.W; ++t) {
      int cnt = 0;
      for (int i = 0; i < e.N; ++i) if (dst[i][t] >= 0 && dst[i][t] <= T0) cnt++;
      dom_sum += cnt;
      if (cnt > dom_max_u1) dom_max_u1 = cnt;
    }
    double dom_mean_u1 = (e.W > 0) ? (double)dom_sum / (double)e.W : 0.0;


    int lo = e.L, hi = e.U;
    int max_k_obs = 0, steps = 0;
    std::string term = "exact";
    auto tb0 = std::chrono::steady_clock::now();


    if (sk.stratum_kind == "feasible" && lo < hi) {
      double rem = total_bisect_ms - msf(tb0, std::chrono::steady_clock::now());
      if (rem > 5.0) {
        RouteJudgeG R = route_judge_g(e.N, e.W, dst, dtt, e.U - 1, 10000, 5000000, rem);
        steps++;
        if (R.max_k > max_k_obs) max_k_obs = R.max_k;
        if (R.outcome == "relaxation_feasible") hi = e.U - 1;
        else if (R.outcome == "certified_by_route_relaxation") lo = e.U;
        else term = R.outcome;
      }
    }

    while (lo < hi && term == "exact") {
      double rem = total_bisect_ms - msf(tb0, std::chrono::steady_clock::now());
      if (rem <= 5.0) { term = "undecided_timeout"; break; }
      int mid = lo + (hi - lo) / 2;
      RouteJudgeG R = route_judge_g(e.N, e.W, dst, dtt, mid, 10000, 5000000, rem);
      steps++;
      if (R.max_k > max_k_obs) max_k_obs = R.max_k;
      if (R.outcome == "certified_by_route_relaxation") lo = mid + 1;
      else if (R.outcome == "relaxation_feasible") hi = mid;
      else {
        term = R.outcome;
        break;
      }
    }
    double bisect_ms = msf(tb0, std::chrono::steady_clock::now());
    if (lo == hi) term = "exact";
    int l_exact = (lo == hi) ? lo : -1;


    auto tr0 = std::chrono::steady_clock::now();
    int u_reseed = e.U;
    CovLaCAM PV(G, pos, wt, "coverage", 0, true, &P1.D);
    PV.use_pibt = true;
    for (int att = 0; att < 5; ++att) {
      if (msf(tr0, std::chrono::steady_clock::now()) >= 1000.0) break;
      uint32_t rs = (uint32_t)pg_key(master_a, 'X', (uint64_t)e.seed * 100ULL + (uint64_t)att, b);
      CovLaCAM PR(G, pos, wt, "coverage", (int)(rs & 0x7fffffff), true, &P1.D);
      PR.use_pibt = true; PR.heuristic = "max_amst";
      auto cand = PR.searched_route_seed_w(20 * (int)RM[e.mi].size(), 8);
      if (cand.first >= 0 && cand.first < u_reseed && PV.validate_plan_w(cand.first, cand.second)) {
        u_reseed = cand.first;
      }
      if (l_exact >= 0 && u_reseed == l_exact) break;
    }
    double reseed_ms = msf(tr0, std::chrono::steady_clock::now());
    if (u_reseed < lo) {
      fprintf(stderr, "phase4_largefleet_gap: ADMISSIBILITY VIOLATION %d < %d -- ABORT!\n", u_reseed, lo);
      return 2;
    }

    int opt_cert = (l_exact >= 0 && u_reseed == l_exact) ? 1 : 0;
    int gap_lo = e.U - hi;
    int gap_hi = e.U - lo;
    done++;

    out << e.N << "," << e.W << "," << MAP_KEYS[e.mi] << "," << e.seed << ","
        << sk.stratum_kind << "," << sk.orig_outcome << "," << e.U << "," << e.L << ","
        << lo << "," << hi << "," << l_exact << "," << u_reseed << "," << opt_cert << ","
        << gap_lo << "," << gap_hi << "," << dom_mean_u1 << "," << dom_max_u1 << ","
        << max_k_obs << "," << steps << "," << bisect_ms << "," << reseed_ms << ","
        << term << "," << cpu << "\n";
    out.flush();
    printf("phase4_largefleet_gap: %d/%zu (%d,%d %s/%d %s) U=%d L_root=%d L_route=[%d,%d] U_reseed=%d opt_cert=%d term=%s (%.1fms)\n",
           done, sample_map.size(), e.N, e.W, MAP_KEYS[e.mi], e.seed, sk.stratum_kind.c_str(),
           e.U, e.L, lo, hi, u_reseed, opt_cert, term.c_str(), bisect_ms);
    fflush(stdout);
  }

  for (int k = 0; k < 4; ++k) delete GM[k];
  if (done != (int)sample_map.size()) {
    fprintf(stderr, "phase4_largefleet_gap: incomplete (%d/%zu) -- ABORT\n", done, sample_map.size());
    return 1;
  }
  printf("phase4_largefleet_gap DONE: %d/%zu instances completed!\n", done, sample_map.size());
  return 0;
}

static int run_phase3_dist_bisect(const char* manifest_path, const char* out_csv,
                                  double budget_ms, int cpu) {
  cpu_set_t cs; CPU_ZERO(&cs); CPU_SET(cpu, &cs);
  pthread_setaffinity_np(pthread_self(), sizeof(cs), &cs);
  if (sched_getcpu() != cpu) return 1;
  std::ifstream input(manifest_path);
  if (!input) return 1;
  Graph* maps[4];
  for (int mi = 0; mi < 4; ++mi) maps[mi] = new Graph(HOLDOUT_MAPS[mi].path);
  std::string tmp = std::string(out_csv) + ".tmp";
  std::ofstream out(tmp);
  if (!out) return 1;
  out << "dist,map,seed,win,U,L_root,route_lo,route_hi,L_route_exact,delta,dom_mean_T,dom_max_T,"
         "max_k_T,hk_calls_T,hk_cache_hits_T,hk_cache_misses_T,nodes_T,judge_ms_T,outcome_T\n";
  std::string line;
  int rows = 0;
  while (std::getline(input, line)) {
    if (line.rfind("WIN ", 0) != 0) continue;
    std::istringstream hdr(line.substr(4));
    std::string dist, mkey, fp;
    int seed = 0, win = 0, idx = 0, W = 0, U = 0, L = 0;
    hdr >> dist >> mkey >> seed >> win >> idx >> W >> U >> L >> fp;
    int mi = -1;
    for (int k = 0; k < 4; ++k) if (mkey == HOLDOUT_MAPS[k].key) mi = k;
    std::string pl, tl, tag;
    if (!std::getline(input, pl) || !std::getline(input, tl)) return 1;
    vector<std::pair<int, int>> pxy, txy;
    std::istringstream ps(pl), ts(tl);
    ps >> tag; for (int i = 0; i < 30; ++i) { int y, x; ps >> y >> x; pxy.push_back({y, x}); }
    ts >> tag; for (int i = 0; i < W; ++i) { int y, x; ts >> y >> x; txy.push_back({y, x}); }
    Graph* G = maps[mi];
    Config starts = make_config(G, pxy), targets = make_config(G, txy);
    CovLaCAM PVal(G, starts, targets, "coverage", 0);
    vector<vector<int>> dst(30, vector<int>(W)), dtt(W, vector<int>(W));
    for (int i = 0; i < 30; ++i)
      for (int t = 0; t < W; ++t) dst[i][t] = PVal.D[t][starts[i]->id];
    for (int u = 0; u < W; ++u)
      for (int v = 0; v < W; ++v) dtt[u][v] = PVal.D[u][targets[v]->id];
    int T = U - 1;
    long dom_sum = 0; int dom_max = 0;
    for (int t = 0; t < W; ++t) {
      int c = 0;
      for (int i = 0; i < 30; ++i) if (dst[i][t] >= 0 && dst[i][t] <= T) c++;
      dom_sum += c; if (c > dom_max) dom_max = c;
    }
    double dom_mean = (double)dom_sum / (double)W;
    int lo = L, hi = U;
    long nodes_T = 0, hk_calls_T = 0, hits_T = 0, miss_T = 0;
    int max_k_T = 0; double ms_T = 0.0; std::string out_T = "root";
    if (U > L) {
      auto t0 = std::chrono::steady_clock::now();
      RouteJudge JT = route_judge(30, W, dst, dtt, T, 10000, 5000000, 1000.0);
      ms_T = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
      out_T = (ms_T > 1000.0) ? "undecided_timeout_postcheck" : JT.outcome;
      nodes_T = JT.master_nodes; hk_calls_T = JT.hk_calls;
      hits_T = JT.hk_cache_hits; miss_T = JT.hk_cache_misses; max_k_T = JT.max_k;
      if (out_T == "certified_by_route_relaxation") { lo = U; hi = U; }
      else {
        if (out_T == "relaxation_feasible") hi = T;
        while (lo < hi) {
          int mid = lo + (hi - lo) / 2;
          RouteJudge J = route_judge(30, W, dst, dtt, mid, 10000, 5000000, budget_ms);
          if (J.outcome == "certified_by_route_relaxation") lo = mid + 1;
          else if (J.outcome == "relaxation_feasible") hi = mid;
          else break;
        }
      }
    }
    int lr_exact = (lo == hi) ? lo : -1;
    int delta = (lr_exact >= 0) ? (U - lr_exact) : -1;
    out << dist << "," << mkey << "," << seed << "," << win << "," << U << "," << L << ","
        << lo << "," << hi << "," << lr_exact << "," << delta << "," << dom_mean << "," << dom_max << ","
        << max_k_T << "," << hk_calls_T << "," << hits_T << "," << miss_T << "," << nodes_T << ","
        << ms_T << "," << out_T << "\n";
    rows++;
  }
  out.flush();
  bool ok = out.good() && rows == 240;
  out.close();
  for (int mi = 0; mi < 4; ++mi) delete maps[mi];
  if (!ok || std::rename(tmp.c_str(), out_csv) != 0) return 1;
  printf("phase3_dist_bisect: %d rows -> %s\n", rows, out_csv);
  return 0;
}


static int run_agent_pilot_manifest(const char* out, int SEED0 = 40000,
                                    int NSEEDS = 3) {
  const HoldoutMapDef* MAPS = HOLDOUT_MAPS;
  const int NCLUST = 6;
  std::string out_path = out, tmp_path = out_path + ".tmp";
  std::ofstream mf(tmp_path);
  if (!mf) { fprintf(stderr, "agent_pilot_manifest: cannot open\n"); return 1; }
  vector<std::pair<int,int>> cells;
  for (int N : {64, 128, 256, 500})
    for (int W : {40, 80, 128}) cells.push_back({N, W});
  for (int k : {64, 128, 256, 500})
    if (std::find(cells.begin(), cells.end(), std::pair<int,int>{k, k}) ==
        cells.end())
      cells.push_back({k, k});
  Graph* GM[4] = {nullptr, nullptr, nullptr, nullptr};
  vector<Vertex*> RM[4];
  long rows = 0, fails = 0;
  for (int mi = 0; mi < 4; ++mi)
    for (auto [N, W] : cells)
      for (int seed = SEED0; seed < SEED0 + NSEEDS; ++seed) {
        if (!GM[mi]) {
          GM[mi] = new Graph(MAPS[mi].path);
          if (GM[mi]->V.empty()) { fprintf(stderr, "agent_pilot_manifest: load fail\n"); return 1; }
          RM[mi] = pg_largest_component(GM[mi]);
        }
        Graph* G = GM[mi];
        vector<Vertex*>& R = RM[mi];
        if ((int)R.size() < N + NCLUST + W) {
          mf << "WINFAIL " << MAPS[mi].key << " " << N << " " << W << " " << seed
             << " component_small\n";
          fails++; rows++;
          continue;
        }
        uint64_t master_a = pg_key(0x40D0072026ULL, 'A', (uint64_t)mi, 0);
        uint64_t b = (uint64_t)(N * 1000 + W);
        vector<Vertex*> RR = R;
        std::mt19937 pr((uint32_t)pg_key(master_a, 'P', (uint64_t)seed, b));
        std::shuffle(RR.begin(), RR.end(), pr);
        Config starts;
        std::set<int> used;
        for (int i = 0; i < N; ++i) { starts.push_back(RR[i]); used.insert(RR[i]->id); }
        vector<Vertex*> centers;
        for (int k = 0, i = N; k < NCLUST; ++k, ++i) centers.push_back(RR[i]);
        vector<Vertex*> pool;
        {
          std::mt19937 qr((uint32_t)pg_key(master_a, 'Q', (uint64_t)seed, b));
          int guard = 0;
          while ((int)pool.size() < W && guard++ < W * 200) {
            Vertex* v = centers[qr() % centers.size()];
            int steps = qr() % 6;
            for (int s2 = 0; s2 < steps; ++s2)
              if (!v->neighbor.empty()) v = v->neighbor[qr() % v->neighbor.size()];
            if (!used.count(v->id)) { pool.push_back(v); used.insert(v->id); }
          }
          for (Vertex* v : R) {
            if ((int)pool.size() >= W) break;
            if (!used.count(v->id)) { pool.push_back(v); used.insert(v->id); }
          }
        }
        if ((int)pool.size() < W) {
          mf << "WINFAIL " << MAPS[mi].key << " " << N << " " << W << " " << seed
             << " pool_short\n";
          fails++; rows++;
          continue;
        }
        Config wt(pool.begin(), pool.begin() + W);
        uint32_t s1 = (uint32_t)pg_key(master_a, 'C', (uint64_t)seed, b);
        uint32_t s2 = (uint32_t)pg_key(master_a, 'T', (uint64_t)seed, b);
        CovLaCAM P1(G, starts, wt, "coverage", (int)(s1 & 0x7fffffff), true);
        P1.use_pibt = true;
        P1.heuristic = "max_amst";
        auto route = P1.greedy_route_seed_w(20 * (int)R.size());
        CovLaCAM P2(G, starts, wt, "coverage", (int)(s2 & 0x7fffffff), true);
        P2.use_pibt = true;
        P2.heuristic = "max_amst";
        auto tour = P2.searched_route_seed_w(20 * (int)R.size(), 8);
        int U = -1;
        const vector<Config>* plan = nullptr;
        if (route.first >= 0) { U = route.first; plan = &route.second; }
        if (tour.first >= 0 && (U < 0 || tour.first < U)) { U = tour.first; plan = &tour.second; }
        if (U < 0) {
          mf << "WINFAIL " << MAPS[mi].key << " " << N << " " << W << " " << seed
             << " seed_fail\n";
          fails++; rows++;
          continue;
        }
        uint32_t vs = (uint32_t)pg_key(master_a, 'V', (uint64_t)seed, b);
        CovLaCAM PV(G, starts, wt, "coverage", (int)(vs & 0x7fffffff), true, &P1.D);
        PV.use_pibt = true;
        if (!PV.validate_plan_w(U, *plan)) {
          fprintf(stderr, "agent_pilot_manifest: seed plan FAILED VALIDATION -- ABORT\n");
          return 1;
        }
        WMask S0 = PV.cover_w(starts);
        int L = std::max({PV.h_bottleneck_w(starts, S0), PV.h_pack_w(S0),
                          PV.h_amst_w(starts, S0)});
        if (L > U) { fprintf(stderr, "agent_pilot_manifest: ADMISSIBILITY -- ABORT\n"); return 1; }
        PilotInstance inst;
        inst.starts = starts;
        inst.targets = wt;
        mf << "WIN " << MAPS[mi].key << " " << N << " " << W << " " << seed << " "
           << U << " " << L << " " << pg_fingerprint(inst) << "\n";
        mf << "POS";
        for (Vertex* v : starts) mf << " " << (v->index / G->width) << " " << (v->index % G->width);
        mf << "\nTGT";
        for (Vertex* v : wt) mf << " " << (v->index / G->width) << " " << (v->index % G->width);
        mf << "\n";
        rows++;
        if (rows % 24 == 0) fprintf(stderr, "agent_pilot_manifest: %ld/%ld\n", rows, 4L * (long)cells.size() * NSEEDS);
      }
  mf.flush();
  bool ok = mf.good();
  mf.close();
  if (!ok || rows != 4L * (long)cells.size() * NSEEDS) { fprintf(stderr, "agent_pilot_manifest: incomplete\n"); return 1; }
  if (std::rename(tmp_path.c_str(), out_path.c_str()) != 0) return 1;
  printf("agent_pilot_manifest: %ld cells (%ld fail) -> %s\n", rows, fails, out_path.c_str());
  return 0;
}

static int run_agent_pilot_exec(const char* manifest_path, const char* out_path, int cpu) {
  const double JUDGE_DEADLINE_MS = 1000.0;
  {
    cpu_set_t cs;
    CPU_ZERO(&cs);
    CPU_SET(cpu, &cs);
    pthread_setaffinity_np(pthread_self(), sizeof(cs), &cs);
    if (sched_getcpu() != cpu) { fprintf(stderr, "agent_pilot_exec: CPU mismatch -- ABORT\n"); return 1; }
  }
  const HoldoutMapDef* MAPS = HOLDOUT_MAPS;
  Graph* GM[4] = {nullptr, nullptr, nullptr, nullptr};
  vector<Vertex*> RM[4];
  struct Ent { bool fail; std::string reason; int mi, N, W, seed, U, L;
               std::string fp; vector<std::pair<int,int>> pos, tgt; };
  vector<Ent> ents;
  {
    std::ifstream mf(manifest_path);
    if (!mf) { fprintf(stderr, "agent_pilot_exec: missing manifest\n"); return 1; }
    std::string line;
    while (std::getline(mf, line)) {
      if (line.empty()) continue;
      std::istringstream ss(line);
      std::string tag, mkey;
      ss >> tag;
      Ent e;
      if (tag == "WINFAIL") {
        e.fail = true;
        ss >> mkey >> e.N >> e.W >> e.seed >> e.reason;
      } else if (tag == "WIN") {
        e.fail = false;
        ss >> mkey >> e.N >> e.W >> e.seed >> e.U >> e.L >> e.fp;
        std::string pl, tl, t2;
        std::getline(mf, pl);
        std::getline(mf, tl);
        std::istringstream ps(pl), ts(tl);
        ps >> t2;
        for (int i = 0; i < e.N; ++i) { int y, x; ps >> y >> x; e.pos.push_back({y, x}); }
        ts >> t2;
        for (int i = 0; i < e.W; ++i) { int y, x; ts >> y >> x; e.tgt.push_back({y, x}); }
      } else { fprintf(stderr, "agent_pilot_exec: bad manifest line -- ABORT\n"); return 1; }
      e.mi = -1;
      for (int k = 0; k < 4; ++k)
        if (mkey == MAPS[k].key) e.mi = k;
      if (e.mi < 0) { fprintf(stderr, "agent_pilot_exec: unknown map -- ABORT\n"); return 1; }
      ents.push_back(std::move(e));
    }
  }
  std::ofstream csv(out_path);
  if (!csv) { fprintf(stderr, "agent_pilot_exec: cannot open out\n"); return 1; }
  csv << "map,N,W,seed,fingerprint,seed_ok,U,hb,hpack,hamst,L,gapUL,"
         "raw_outcome,effective_outcome,deadline_ms,seed_ms,bound_ms,extract_ms,"
         "cold_dbuild_ms,judge_ms,near_deadline,cap_enforcement_violation,"
         "judge_iters,judge_cuts,judge_nodes,hk_calls,max_k,hk_unknown,"
         "witness_max_load,dom_mean,dom_max,rss_mb,cpu\n";
  auto msf = [](std::chrono::steady_clock::time_point a,
                std::chrono::steady_clock::time_point b) {
    return std::chrono::duration<double, std::milli>(b - a).count();
  };
  auto rss_mb = []() {
    struct rusage ru;
    getrusage(RUSAGE_SELF, &ru);
    return (double)ru.ru_maxrss / 1024.0;
  };
  long done = 0;
  for (const Ent& e : ents) {
    if (e.fail) {
      csv << MAPS[e.mi].key << "," << e.N << "," << e.W << "," << e.seed
          << ",NA,0,-1,-1,-1,-1,-1,-1," << e.reason << "," << e.reason << ","
          << JUDGE_DEADLINE_MS << ",-1,-1,-1,-1,-1,0,0,-1,-1,-1,-1,-1,-1,-1,-1,-1,"
          << rss_mb() << "," << cpu << "\n";
      done++;
      continue;
    }
    if (!GM[e.mi]) {
      GM[e.mi] = new Graph(MAPS[e.mi].path);
      RM[e.mi] = pg_largest_component(GM[e.mi]);
    }
    Graph* G = GM[e.mi];
    Config pos = make_config(G, e.pos), wt = make_config(G, e.tgt);
    PilotInstance inst;
    inst.starts = pos;
    inst.targets = wt;
    if (pg_fingerprint(inst) != e.fp) { fprintf(stderr, "agent_pilot_exec: FINGERPRINT -- ABORT\n"); return 1; }
    uint64_t master_a = pg_key(0x40D0072026ULL, 'A', (uint64_t)e.mi, 0);
    uint64_t b = (uint64_t)(e.N * 1000 + e.W);
    uint32_t s1 = (uint32_t)pg_key(master_a, 'C', (uint64_t)e.seed, b);
    uint32_t s2 = (uint32_t)pg_key(master_a, 'T', (uint64_t)e.seed, b);
    auto sd0 = std::chrono::steady_clock::now();
    CovLaCAM P1(G, pos, wt, "coverage", (int)(s1 & 0x7fffffff), true);
    P1.use_pibt = true;
    P1.heuristic = "max_amst";
    auto route = P1.greedy_route_seed_w(20 * (int)RM[e.mi].size());
    CovLaCAM P2(G, pos, wt, "coverage", (int)(s2 & 0x7fffffff), true);
    P2.use_pibt = true;
    P2.heuristic = "max_amst";
    auto tour = P2.searched_route_seed_w(20 * (int)RM[e.mi].size(), 8);
    int U = -1;
    const vector<Config>* plan = nullptr;
    if (route.first >= 0) { U = route.first; plan = &route.second; }
    if (tour.first >= 0 && (U < 0 || tour.first < U)) { U = tour.first; plan = &tour.second; }
    if (U != e.U) { fprintf(stderr, "agent_pilot_exec: U MISMATCH -- ABORT\n"); return 1; }
    uint32_t vsd = (uint32_t)pg_key(master_a, 'V', (uint64_t)e.seed, b);
    CovLaCAM PV(G, pos, wt, "coverage", (int)(vsd & 0x7fffffff), true, &P1.D);
    PV.use_pibt = true;
    if (!PV.validate_plan_w(U, *plan)) { fprintf(stderr, "agent_pilot_exec: INVALID SEED PLAN -- ABORT\n"); return 1; }
    double seed_ms = msf(sd0, std::chrono::steady_clock::now());
    auto b0 = std::chrono::steady_clock::now();
    WMask S0 = PV.cover_w(pos);
    int hb = PV.h_bottleneck_w(pos, S0), hp = PV.h_pack_w(S0), ha = PV.h_amst_w(pos, S0);
    double bound_ms = msf(b0, std::chrono::steady_clock::now());
    int L = std::max({hb, hp, ha});
    if (L != e.L) { fprintf(stderr, "agent_pilot_exec: L MISMATCH -- ABORT\n"); return 1; }
    auto e0 = std::chrono::steady_clock::now();
    vector<vector<int>> dst(e.N, vector<int>(e.W)), dtt(e.W, vector<int>(e.W));
    for (int i = 0; i < e.N; ++i)
      for (int m = 0; m < e.W; ++m) dst[i][m] = P1.D[m][pos[i]->id];
    for (int u = 0; u < e.W; ++u)
      for (int v = 0; v < e.W; ++v) dtt[u][v] = P1.D[u][wt[v]->id];
    double extract_ms = msf(e0, std::chrono::steady_clock::now());
    auto c0 = std::chrono::steady_clock::now();
    {
      vector<vector<int>> td;
      for (Vertex* v : wt) td.push_back(bfs_dist(G, v));
      vector<vector<int>> dst2(e.N, vector<int>(e.W)), dtt2(e.W, vector<int>(e.W));
      for (int i = 0; i < e.N; ++i)
        for (int m = 0; m < e.W; ++m) dst2[i][m] = td[m][pos[i]->id];
      for (int u = 0; u < e.W; ++u)
        for (int v = 0; v < e.W; ++v) dtt2[u][v] = td[u][wt[v]->id];
      if (dst2 != dst || dtt2 != dtt) { fprintf(stderr, "agent_pilot_exec: CACHED-D MISMATCH -- ABORT\n"); return 1; }
    }
    double cold_ms = msf(c0, std::chrono::steady_clock::now());
    std::string raw_outcome = "root", eff_outcome = "root";
    double judge_ms = 0.0, dom_mean = 0.0;
    long ji = 0, jc = 0, jn = 0, jhk = 0;
    int mk = 0, hku = 0, wml = -1, near_dl = 0, cap_viol = 0, dom_max = 0;
    if (L < U) {
      auto j0 = std::chrono::steady_clock::now();
      RouteJudgeG R = route_judge_g(e.N, e.W, dst, dtt, U - 1, 10000, 5000000,
                                    JUDGE_DEADLINE_MS);
      judge_ms = msf(j0, std::chrono::steady_clock::now());
      raw_outcome = R.outcome;
      ji = R.iters; jc = R.cuts; jn = R.master_nodes; jhk = R.hk_calls;
      mk = R.max_k; hku = R.hk_unknown;
      dom_mean = R.dom_mean; dom_max = R.dom_max;
      eff_outcome = raw_outcome;
      if (judge_ms > JUDGE_DEADLINE_MS) eff_outcome = "undecided_timeout_postcheck";
      if (judge_ms > JUDGE_DEADLINE_MS + 50.0) cap_viol = 1;
      near_dl = judge_ms >= 0.9 * JUDGE_DEADLINE_MS ? 1 : 0;
      if (raw_outcome == "relaxation_feasible") {
        vector<char> seen(e.W, 0);
        long tot = 0;
        wml = 0;
        for (int i = 0; i < e.N; ++i) {
          long leg = 0; int cur = -1;
          for (int t : R.routes[i]) {
            leg += (cur < 0 ? dst[i][t] : dtt[cur][t]);
            cur = t;
            if (seen[t]) { fprintf(stderr, "agent_pilot_exec: WITNESS DUP -- ABORT\n"); return 1; }
            seen[t] = 1; tot++;
          }
          if (leg != R.route_cost[i] || leg > U - 1) {
            fprintf(stderr, "agent_pilot_exec: WITNESS INVALID -- ABORT\n");
            return 1;
          }
          wml = std::max(wml, (int)R.routes[i].size());
        }
        if (tot != e.W) { fprintf(stderr, "agent_pilot_exec: WITNESS COVERAGE -- ABORT\n"); return 1; }
      }
    }
    csv << MAPS[e.mi].key << "," << e.N << "," << e.W << "," << e.seed << "," << e.fp
        << ",1," << U << "," << hb << "," << hp << "," << ha << "," << L << ","
        << (U - L) << "," << raw_outcome << "," << eff_outcome << ","
        << JUDGE_DEADLINE_MS << "," << seed_ms << "," << bound_ms << ","
        << extract_ms << "," << cold_ms << "," << judge_ms << "," << near_dl << ","
        << cap_viol << "," << ji << "," << jc << "," << jn << "," << jhk << ","
        << mk << "," << hku << "," << wml << "," << dom_mean << "," << dom_max
        << "," << rss_mb() << "," << sched_getcpu() << "\n";
    done++;
    if (done % 16 == 0) fprintf(stderr, "agent_pilot_exec: %ld/%zu\n", done, ents.size());
  }
  csv.flush();
  bool ok = csv.good();
  csv.close();
  if (!ok || done != (long)ents.size()) { fprintf(stderr, "agent_pilot_exec: incomplete\n"); return 1; }
  printf("agent_pilot_exec: %ld rows -> %s\n", done, out_path);
  return 0;
}


static int run_route_judge_dev() {
  const char* path = "data/movingai-mapf/warehouse-10-20-10-2-1/warehouse-10-20-10-2-1.map";
  Graph* G = new Graph(path);
  if (G->V.empty()) { fprintf(stderr, "route_judge_dev: map load fail\n"); return 1; }
  std::ifstream df("results/pilot/e_windows_dump.txt");
  if (!df) { fprintf(stderr, "route_judge_dev: missing dump\n"); return 1; }
  std::string tok;
  while (df >> tok) {
    if (tok != "WIN") return 1;
    int seed, win, idx, W, U, L;
    df >> seed >> win >> idx >> W >> U >> L;
    df >> tok;
    vector<std::pair<int, int>> pos, tgt;
    for (int i = 0; i < 30; ++i) { int y, x; df >> y >> x; pos.push_back({y, x}); }
    df >> tok;
    for (int i = 0; i < W; ++i) { int y, x; df >> y >> x; tgt.push_back({y, x}); }
    Config s = make_config(G, pos), t = make_config(G, tgt);
    int N = 30, M = W;
    vector<vector<int>> dst(N, vector<int>(M)), dtt(M, vector<int>(M));
    vector<vector<int>> td;
    for (Vertex* v : t) td.push_back(bfs_dist(G, v));
    for (int i = 0; i < N; ++i)
      for (int m = 0; m < M; ++m) dst[i][m] = td[m][s[i]->id];
    for (int u = 0; u < M; ++u)
      for (int v = 0; v < M; ++v) dtt[u][v] = td[u][t[v]->id];
    auto t0 = std::chrono::steady_clock::now();
    RouteJudge R = route_judge(N, M, dst, dtt, U - 1);
    auto t1 = std::chrono::steady_clock::now();
    int maxc = 0;
    long total_targets = 0;
    if (R.outcome == "relaxation_feasible") {
      vector<char> seen(M, 0);
      for (int i = 0; i < N; ++i) {
        long legsum = 0;
        int cur = -1;
        for (int tt : R.routes[i]) {
          legsum += (cur < 0 ? dst[i][tt] : dtt[cur][tt]);
          cur = tt;
          if (seen[tt]) { fprintf(stderr, "DUP target in witness -- ABORT\n"); return 1; }
          seen[tt] = 1;
          total_targets++;
        }
        if (legsum != R.route_cost[i]) {
          fprintf(stderr, "witness cost mismatch -- ABORT\n");
          return 1;
        }
        if (legsum > U - 1) { fprintf(stderr, "witness cost > T -- ABORT\n"); return 1; }
        maxc = std::max(maxc, (int)legsum);
      }
      if (total_targets != M) { fprintf(stderr, "witness misses targets -- ABORT\n"); return 1; }
    }
    printf("JUDGERES %d %d %d %s %d %ld %ld %.3f\n", seed, win, idx, R.outcome.c_str(),
           maxc, R.iters, R.cuts,
           std::chrono::duration<double, std::milli>(t1 - t0).count());
  }
  return 0;
}


static int run_pilot_ehint(const char* hints_path = "results/pilot/route_hints.txt") {
  const char* path = "data/movingai-mapf/warehouse-10-20-10-2-1/warehouse-10-20-10-2-1.map";
  Graph* G = new Graph(path);
  if (G->V.empty()) { fprintf(stderr, "pilot_ehint: map load fail\n"); return 1; }
  std::vector<char> vis(G->V.size(), 0);
  std::queue<Vertex*> bq;
  bq.push(G->V[0]);
  vis[G->V[0]->id] = 1;
  long nR = 0;
  while (!bq.empty()) {
    Vertex* u = bq.front();
    bq.pop();
    nR++;
    for (Vertex* w : u->neighbor)
      if (!vis[w->id]) { vis[w->id] = 1; bq.push(w); }
  }

  std::ifstream df("results/pilot/e_windows_dump.txt");
  if (!df) { fprintf(stderr, "pilot_ehint: missing dump\n"); return 1; }
  struct Win {
    int seed, win, idx, W, U, L;
    vector<std::pair<int, int>> pos, tgt;
  };
  std::map<std::tuple<int, int, int>, Win> wins;
  std::string tok;
  while (df >> tok) {
    if (tok != "WIN") { fprintf(stderr, "pilot_ehint: bad dump\n"); return 1; }
    Win w;
    df >> w.seed >> w.win >> w.idx >> w.W >> w.U >> w.L;
    df >> tok;
    for (int i = 0; i < 30; ++i) { int y, x; df >> y >> x; w.pos.push_back({y, x}); }
    df >> tok;
    for (int i = 0; i < w.W; ++i) { int y, x; df >> y >> x; w.tgt.push_back({y, x}); }
    wins[{w.seed, w.win, w.idx}] = w;
  }
  std::ifstream hfs(hints_path);
  if (!hfs) { fprintf(stderr, "pilot_ehint: missing hints\n"); return 1; }
  std::string line;
  int seed = -1, win = -1, idx = -1;
  vector<vector<int>> routes;
  int nfail = 0;
  auto flush_window = [&]() {
    if (seed < 0) return;
    auto it = wins.find({seed, win, idx});
    if (it == wins.end()) { fprintf(stderr, "pilot_ehint: hint window not in dump\n"); exit(1); }
    Win& w = it->second;
    Config s = make_config(G, w.pos), t = make_config(G, w.tgt);
    uint64_t master_e = pg_key(0xE5EED5EEDULL, 'E', (uint64_t)seed, 0);
    uint32_t s1 = (uint32_t)pg_key(master_e, 'C', (uint64_t)idx, (uint64_t)w.W);
    auto t0 = std::chrono::steady_clock::now();
    CovLaCAM P(G, s, t, "coverage", (int)(s1 & 0x7fffffff));
    P.use_pibt = true;
    P.heuristic = "max_amst";
    auto r = P.execute_routes(routes, (int)(20 * nR));
    auto t1 = std::chrono::steady_clock::now();
    double ms = std::chrono::duration<double, std::milli>(t1 - t0).count();
    int valid = 0;
    if (r.first >= 0) valid = P.validate_plan_w(r.first, r.second) ? 1 : 0;
    if (r.first >= 0 && !valid) nfail++;
    printf("HINTRES %d %d %d %d %.3f %d\n", seed, win, idx, r.first, ms, valid);
    routes.assign(30, {});
  };
  routes.assign(30, {});
  while (std::getline(hfs, line)) {
    if (line.rfind("HINT ", 0) == 0) {
      sscanf(line.c_str(), "HINT %d %d %d", &seed, &win, &idx);
      routes.assign(30, {});
    } else if (line.rfind("AGENT ", 0) == 0) {
      std::istringstream ss(line.substr(6));
      int i;
      ss >> i;
      int t;
      while (ss >> t) routes[i].push_back(t);
    } else if (line == "END") {
      flush_window();
      seed = -1;
    }
  }
  return nfail == 0 ? 0 : 2;
}


static int run_pilot_elegacy(int nseeds, int seed0) {
  const char* path = "data/movingai-mapf/warehouse-10-20-10-2-1/warehouse-10-20-10-2-1.map";
  Graph* G = new Graph(path);
  if (G->V.empty()) { fprintf(stderr, "pilot_elegacy: map load fail\n"); return 1; }
  std::vector<char> vis(G->V.size(), 0);
  std::queue<Vertex*> bq;
  bq.push(G->V[0]);
  vis[G->V[0]->id] = 1;
  vector<Vertex*> R;
  while (!bq.empty()) {
    Vertex* u = bq.front();
    bq.pop();
    R.push_back(u);
    for (Vertex* w : u->neighbor)
      if (!vis[w->id]) { vis[w->id] = 1; bq.push(w); }
  }
  const int N = 30, TOT = 120, NCLUST = 6, OPW = 40;
  const double TS_WALL_S = 1.0, SLA_S = 80.0;
  const int LEGACY_SOLVE_MS = 500;

  std::string out_path = (seed0 == 0 && nseeds == 10)
                             ? "results/pilot/e_legacy.csv"
                             : "results/pilot/e_legacy_s" + std::to_string(seed0) + "_" +
                                   std::to_string(nseeds) + ".csv";
  std::string tmp_path = out_path + ".tmp";
  std::ofstream csv(tmp_path);
  if (!csv) { fprintf(stderr, "pilot_elegacy: cannot open %s\n", tmp_path.c_str()); return 1; }
  csv << "seed,win,idx,attempted,chosen_w,cert,provenance,U_seed,B_exec,L,"
         "decision_ms,exec_ts,cover_offsets\n";
  auto msf = [](std::chrono::steady_clock::time_point a,
                std::chrono::steady_clock::time_point b) {
    return std::chrono::duration<double, std::milli>(b - a).count();
  };
  long win_total = 0, win_cert = 0, prov_root = 0, prov_exh = 0, prov_imp = 0;
  double viol_sum = 0, tput_sum = 0;
  for (int seed = seed0; seed < seed0 + nseeds; ++seed) {
    std::mt19937 rng(seed * 6151 + OPW * 97 + 13);
    vector<Vertex*> RR = R;
    std::shuffle(RR.begin(), RR.end(), rng);
    Config starts;
    std::set<int> used;
    for (int i = 0; i < N && i < (int)RR.size(); ++i) {
      starts.push_back(RR[i]);
      used.insert(RR[i]->id);
    }
    vector<Vertex*> centers;
    for (int c = 0, i = N; c < NCLUST && i < (int)RR.size(); ++c, ++i)
      centers.push_back(RR[i]);
    vector<Vertex*> pool;
    {
      std::mt19937 r2(seed * 131 + OPW);
      int guard = 0;
      while ((int)pool.size() < TOT && guard++ < TOT * 200) {
        Vertex* ctr = centers[r2() % centers.size()];
        Vertex* v = ctr;
        int steps = r2() % 6;
        for (int s = 0; s < steps; ++s)
          if (!v->neighbor.empty()) v = v->neighbor[r2() % v->neighbor.size()];
        if (!used.count(v->id)) { pool.push_back(v); used.insert(v->id); }
      }
      for (Vertex* v : R) {
        if ((int)pool.size() >= TOT) break;
        if (!used.count(v->id)) { pool.push_back(v); used.insert(v->id); }
      }
    }
    if ((int)pool.size() < TOT) { fprintf(stderr, "pilot_elegacy: pool short\n"); return 1; }
    uint64_t master_e = pg_key(0xE5EED5EEDULL, 'E', (uint64_t)seed, 0);
    Config pos = starts;
    int idx = 0, win = 0, nreq = 0, cert_req = 0;
    double clock = 0.0;
    vector<double> completions;
    while (idx < TOT) {
      int remaining = TOT - idx;
      vector<int> cands;
      int last = -1;
      for (int c : {40, 20, 10, 5}) {
        int ww = std::min(c, remaining);
        if (ww > 0 && ww != last) { cands.push_back(ww); last = ww; }
      }
      double decision_ms = 0.0;
      std::string attempted;
      struct Pick {
        int w = -1, U = -1, B = -1, L = -1;
        bool cert = false;
        std::string prov = "none";
        vector<Config> plan;
      } chosen;
      for (int ww : cands) {
        if (!attempted.empty()) attempted += ";";
        attempted += std::to_string(ww);
        Config wt(pool.begin() + idx, pool.begin() + idx + ww);
        uint32_t s1 = (uint32_t)pg_key(master_e, 'C', (uint64_t)idx, (uint64_t)ww);
        uint32_t s2 = (uint32_t)pg_key(master_e, 'T', (uint64_t)idx, (uint64_t)ww);
        auto t0 = std::chrono::steady_clock::now();
        CovLaCAM P1(G, pos, wt, "coverage", (int)(s1 & 0x7fffffff));
        P1.use_pibt = true;
        P1.heuristic = "max_amst";
        auto route = P1.greedy_route_seed(20 * (int)R.size());
        CovLaCAM P2(G, pos, wt, "coverage", (int)(s2 & 0x7fffffff));
        P2.use_pibt = true;
        P2.heuristic = "max_amst";
        auto tour = P2.searched_route_seed(20 * (int)R.size(), 8);
        int U = -1;
        const vector<Config>* plan = nullptr;
        if (route.first >= 0) { U = route.first; plan = &route.second; }
        if (tour.first >= 0 && (U < 0 || tour.first < U)) { U = tour.first; plan = &tour.second; }
        if (U < 0) { auto t1 = std::chrono::steady_clock::now(); decision_ms += msf(t0, t1); continue; }
        uint32_t vs = (uint32_t)pg_key(master_e, 'V', (uint64_t)idx, (uint64_t)ww);
        CovLaCAM PV(G, pos, wt, "coverage", (int)(vs & 0x7fffffff), false, &P1.D);
        PV.use_pibt = true;
        PV.heuristic = "max_amst";
        if (!PV.validate_plan_w(U, *plan)) {
          fprintf(stderr, "pilot_elegacy: plan FAILED VALIDATION -- ABORT\n");
          return 1;
        }
        WMask S0 = PV.cover_w(pos);
        int L = std::max({PV.h_bottleneck_w(pos, S0), PV.h_pack_w(S0), PV.h_amst_w(pos, S0)});
        if (L > U) { fprintf(stderr, "pilot_elegacy: ADMISSIBILITY VIOLATION -- ABORT\n"); return 1; }
        if (L == U) {
          auto t1 = std::chrono::steady_clock::now();
          decision_ms += msf(t0, t1);
          chosen = {ww, U, U, L, true, "root_initial", *plan};
          break;
        }
        if (!PV.set_warm(U, *plan)) { fprintf(stderr, "pilot_elegacy: warm rejected -- ABORT\n"); return 1; }
        auto r = PV.solve(LEGACY_SOLVE_MS);
        auto t1 = std::chrono::steady_clock::now();
        decision_ms += msf(t0, t1);
        bool opt = (r.second == "optimal");

        chosen = {ww, U, r.first, L, opt,
                  opt ? (r.first == U ? "nonroot_exhaust" : "improved_opt") : "none",
                  PV.path};
        if (opt) break;
      }
      if (chosen.w < 0) { fprintf(stderr, "pilot_elegacy: all candidates failed -- ABORT\n"); return 1; }
      Config wt(pool.begin() + idx, pool.begin() + idx + chosen.w);
      int exec_ts = (int)chosen.plan.size() - 1;
      double t_dispatch = clock + decision_ms / 1000.0;
      std::string offs;
      for (Vertex* target : wt) {
        int cover_t = exec_ts;
        for (int tt = 0; tt < (int)chosen.plan.size(); ++tt) {
          bool hit = false;
          for (Vertex* v : chosen.plan[tt])
            if (v == target) { hit = true; break; }
          if (hit) { cover_t = tt; break; }
        }
        completions.push_back(t_dispatch + cover_t * TS_WALL_S);
        char buf[16];
        snprintf(buf, sizeof buf, "%d", cover_t);
        if (!offs.empty()) offs += ";";
        offs += buf;
      }
      nreq += chosen.w;
      if (chosen.cert) { win_cert++; cert_req += chosen.w; }
      if (chosen.prov == "root_initial") prov_root++;
      if (chosen.prov == "nonroot_exhaust") prov_exh++;
      if (chosen.prov == "improved_opt") prov_imp++;
      csv << seed << "," << win << "," << idx << "," << attempted << "," << chosen.w
          << "," << (chosen.cert ? 1 : 0) << "," << chosen.prov << "," << chosen.U
          << "," << chosen.B << "," << chosen.L << "," << decision_ms << ","
          << exec_ts << "," << offs << "\n";
      clock = t_dispatch + exec_ts * TS_WALL_S;
      pos = chosen.plan.back();
      idx += chosen.w;
      win++;
      win_total++;
    }
    int viol = 0;
    for (double c : completions)
      if (c > SLA_S) viol++;
    viol_sum += (double)viol / nreq;
    tput_sum += TOT / clock;
    fprintf(stderr, "pilot_elegacy: seed %d done (%d windows, cert_req %d/%d, wall %.1f s)\n",
            seed, win, cert_req, nreq, clock);
  }
  csv.flush();
  bool ok = csv.good();
  csv.close();
  if (!ok) { fprintf(stderr, "pilot_elegacy: stream failure\n"); return 1; }
  if (std::rename(tmp_path.c_str(), out_path.c_str()) != 0) {
    fprintf(stderr, "pilot_elegacy: atomic rename failed\n");
    return 1;
  }
  printf("pilot_elegacy: %ld windows, certified %ld (prov: root=%ld exhaust=%ld improved=%ld)\n",
         win_total, win_cert, prov_root, prov_exh, prov_imp);
  printf("  mean SLA viol %.2f%%  mean throughput %.3f req/s\n",
         100.0 * viol_sum / nseeds, tput_sum / nseeds);
  printf("wrote %s\n", out_path.c_str());
  return 0;
}


static int run_d2_solve(const char* path, int budget_ms, int seed) {
  std::ifstream in(path);
  if (!in) { fprintf(stderr, "d2_solve: cannot open %s\n", path); return 1; }
  int H, W;
  if (!(in >> H >> W)) { fprintf(stderr, "d2_solve: bad header\n"); return 1; }
  vector<std::string> rows(H);
  for (int y = 0; y < H; ++y) {
    if (!(in >> rows[y]) || (int)rows[y].size() != W) {
      fprintf(stderr, "d2_solve: bad row %d\n", y);
      return 1;
    }
  }
  int N, M;
  vector<std::pair<int, int>> sy, ty;
  if (!(in >> N)) return 1;
  for (int i = 0; i < N; ++i) { int y, x; if (!(in >> y >> x)) return 1; sy.push_back({y, x}); }
  if (!(in >> M)) return 1;
  for (int i = 0; i < M; ++i) { int y, x; if (!(in >> y >> x)) return 1; ty.push_back({y, x}); }
  Graph* G = load_graph(rows);
  if (G->V.empty()) { fprintf(stderr, "d2_solve: graph load fail\n"); return 1; }
  Config s = make_config(G, sy), t = make_config(G, ty);
  for (Vertex* v : s) if (!v) { fprintf(stderr, "d2_solve: start on blocked cell\n"); return 1; }
  for (Vertex* v : t) if (!v) { fprintf(stderr, "d2_solve: target on blocked cell\n"); return 1; }

  int cap = 20 * (int)G->V.size();
  auto t0 = std::chrono::steady_clock::now();
  CovLaCAM P1(G, s, t, "coverage", seed);
  P1.use_pibt = true; P1.heuristic = "max_amst";
  auto route = P1.greedy_route_seed(cap);
  CovLaCAM P2(G, s, t, "coverage", seed);
  P2.use_pibt = true; P2.heuristic = "max_amst";
  auto tour = P2.searched_route_seed(cap, 8);
  auto t1 = std::chrono::steady_clock::now();
  CovLaCAM PS(G, s, t, "coverage", seed);
  PS.use_pibt = true; PS.heuristic = "max_amst";
  if (route.first >= 0 && !PS.validate_plan_w(route.first, route.second)) {
    fprintf(stderr, "d2_solve: route plan FAILED VALIDATION -- correctness abort\n");
    return 2;
  }
  if (tour.first >= 0 && !PS.validate_plan_w(tour.first, tour.second)) {
    fprintf(stderr, "d2_solve: tour plan FAILED VALIDATION -- correctness abort\n");
    return 2;
  }
  int U = -1;
  const vector<Config>* best = nullptr;
  if (route.first >= 0) { U = route.first; best = &route.second; }
  if (tour.first >= 0 && (U < 0 || tour.first < U)) { U = tour.first; best = &tour.second; }
  if (best && !PS.set_warm(U, *best)) {
    fprintf(stderr, "d2_solve: warm-start rejected a validated plan -- correctness abort\n");
    return 2;
  }
  auto t2 = std::chrono::steady_clock::now();
  auto r = PS.solve(budget_ms);
  auto t3 = std::chrono::steady_clock::now();
  double seed_ms = std::chrono::duration<double, std::milli>(t1 - t0).count();
  double solve_ms = std::chrono::duration<double, std::milli>(t3 - t2).count();
  printf("D2RESULT,U,%d,seed_ms,%.3f,status,%s,best,%d,root_lb,%d,solve_ms,%.3f,states,%ld\n",
         U, seed_ms, r.second.c_str(), r.first, PS.root_lb, solve_ms, PS.num_states);
  return 0;
}


static int run_rootverify_selftest() {
  int fails = 0;
  auto check = [&](bool ok, const char* what) {
    printf("%s: %s\n", ok ? "PASS" : "FAIL", what);
    if (!ok) fails++;
  };


  {
    std::mt19937_64 r(12345);
    bool ok = true;
    for (int M : {96, 128}) {
      for (int round = 0; round < 200 && ok; ++round) {
        std::set<int> ref;
        WMask w = wm_zero(M);
        int adds = (int)(r() % (M + 1));
        for (int k = 0; k < adds; ++k) {
          int i = (int)(r() % M);
          ref.insert(i);
          wm_set(w, i);
        }
        for (int i = 0; i < M && ok; ++i)
          if (wm_test(w, i) != (ref.count(i) > 0)) ok = false;
        if (wm_count(w) != ref.size()) ok = false;
        if (wm_covers_all(w, M) != ((int)ref.size() == M)) ok = false;

        std::set<int> ref2;
        WMask w2 = wm_zero(M);
        for (int k = 0; k < 17; ++k) { int i = (int)(r() % M); ref2.insert(i); wm_set(w2, i); }
        wm_ior(w, w2);
        for (int i : ref2) ref.insert(i);
        if (wm_count(w) != ref.size()) ok = false;
        for (int i = 0; i < M && ok; ++i)
          if (wm_test(w, i) != (ref.count(i) > 0)) ok = false;
      }
    }
    check(ok, "(a) WMask property tests (M=96/128, set reference)");
  }
  {
    bool ok = true;
    for (int M : {63, 64, 65, 96, 127, 128}) {
      WMask w = wm_zero(M);
      if (wm_count(w) != 0 || wm_covers_all(w, M)) ok = false;
      for (int i = 0; i < M; ++i) wm_set(w, i);
      if (wm_count(w) != (size_t)M || !wm_covers_all(w, M)) ok = false;
      w[(M - 1) >> 6] &= ~(1ULL << ((M - 1) & 63));
      if (wm_covers_all(w, M) || wm_count(w) != (size_t)(M - 1)) ok = false;
      if (wm_test(w, M - 1)) ok = false;
      if (M > 64 && !wm_test(w, 63)) ok = false;
      if (M > 65 && !wm_test(w, 64)) ok = false;
    }
    check(ok, "(a) WMask boundary tests (M=63/64/65/96/127/128, full-set/last-bit)");
  }


  auto grid_rows = [](int R, int C, unsigned obst_seed, int obst_pct) {
    vector<std::string> rows(R, std::string(C, '.'));
    if (obst_pct > 0) {
      std::mt19937 r(obst_seed);
      for (int y = 0; y < R; ++y)
        for (int x = 0; x < C; ++x)
          if ((int)(r() % 100) < obst_pct) rows[y][x] = '@';
    }
    return rows;
  };
  auto reachable = [](Graph* G) {
    std::vector<char> vis(G->V.size(), 0);
    std::queue<Vertex*> bq;
    vector<Vertex*> R;
    bq.push(G->V[0]);
    vis[G->V[0]->id] = 1;
    while (!bq.empty()) {
      Vertex* u = bq.front(); bq.pop(); R.push_back(u);
      for (Vertex* w : u->neighbor) if (!vis[w->id]) { vis[w->id] = 1; bq.push(w); }
    }
    return R;
  };


  {
    bool ok_cover = true, ok_bounds = true, ok_greedy = true, ok_searched = true,
         ok_valid = true;
    Graph* Gopen = load_graph(grid_rows(16, 16, 0, 0));
    Graph* Gobst = load_graph(grid_rows(16, 16, 7, 15));
    const std::pair<int, int> NM[] = {{2, 8}, {4, 16}, {6, 32}, {8, 48}, {10, 64}};
    for (Graph* G : {Gopen, Gobst}) {
      vector<Vertex*> R = reachable(G);
      for (auto [n, m] : NM) {
        if ((int)R.size() < n + m) continue;
        for (int seed = 0; seed < 3; ++seed) {
          vector<Vertex*> RR = R;
          std::mt19937 rng(seed * 977 + n * 31 + m);
          std::shuffle(RR.begin(), RR.end(), rng);
          Config s(RR.begin(), RR.begin() + n);
          Config t(RR.begin() + n, RR.begin() + n + m);
          CovLaCAM P64(G, s, t, "coverage", seed);
          CovLaCAM PW(G, s, t, "coverage", seed, true);
          P64.use_pibt = PW.use_pibt = true;

          uint64_t c64 = P64.cover(s);
          WMask cw = PW.cover_w(s);
          for (int b = 0; b < m; ++b)
            if (((c64 >> b) & 1ULL) != (wm_test(cw, b) ? 1ULL : 0ULL)) ok_cover = false;

          std::mt19937_64 mr(seed * 131 + m);
          uint64_t low = (m == 64) ? ~0ULL : ((1ULL << m) - 1);
          for (int round = 0; round < 25; ++round) {
            uint64_t S = (round == 0) ? 0ULL : ((mr() & mr()) & low);
            WMask SW = wm_zero(m);
            for (int b = 0; b < m; ++b) if ((S >> b) & 1ULL) wm_set(SW, b);
            if (P64.h_bottleneck(s, S) != PW.h_bottleneck_w(s, SW)) ok_bounds = false;
            if (P64.h_pack(S) != PW.h_pack_w(SW)) ok_bounds = false;
            if (P64.h_amst(s, S) != PW.h_amst_w(s, SW)) ok_bounds = false;
          }

          int cap = 20 * (int)R.size();
          auto g64 = P64.greedy_route_seed(cap);
          auto gw = PW.greedy_route_seed_w(cap);
          if (g64.first != gw.first || g64.second.size() != gw.second.size())
            ok_greedy = false;
          else
            for (size_t st = 0; st < g64.second.size(); ++st)
              for (int i = 0; i < n; ++i)
                if (g64.second[st][i] != gw.second[st][i]) ok_greedy = false;
          auto s64 = P64.searched_route_seed(cap, 8);
          auto sw = PW.searched_route_seed_w(cap, 8);
          if (s64.first != sw.first || s64.second.size() != sw.second.size())
            ok_searched = false;
          else
            for (size_t st = 0; st < s64.second.size(); ++st)
              for (int i = 0; i < n; ++i)
                if (s64.second[st][i] != sw.second[st][i]) ok_searched = false;

          if (g64.first >= 0) {
            if (!PW.validate_plan_w(g64.first, g64.second)) ok_valid = false;
            if (g64.second.size() > 1) {
              auto bad = g64.second;
              bad.pop_back();
              if (PW.validate_plan_w(g64.first, bad)) ok_valid = false;
            }
          }
        }
      }
    }
    check(ok_cover, "(b) M<=64 cover equivalence (wide vs uint64)");
    check(ok_bounds, "(b) M<=64 bound equivalence h_b/h_pack/h_amst (25 random S each)");
    check(ok_greedy, "(b) M<=64 greedy seed equivalence (cost+path)");
    check(ok_searched, "(b) M<=64 searched seed equivalence (cost+path, restarts=8)");
    check(ok_valid, "(b) M<=64 validator accept/reject");
  }


  {
    bool ok_restr = true, ok_seed = true, ok_lu = true, ok_guard = true;
    Graph* G = load_graph(grid_rows(24, 24, 0, 0));
    vector<Vertex*> R = reachable(G);
    for (int M : {96, 128}) {
      const int n = 8;
      for (int seed = 0; seed < 2; ++seed) {
        vector<Vertex*> RR = R;
        std::mt19937 rng(seed * 4241 + M);
        std::shuffle(RR.begin(), RR.end(), rng);
        Config s(RR.begin(), RR.begin() + n);
        Config t(RR.begin() + n, RR.begin() + n + M);
        CovLaCAM PW(G, s, t, "coverage", seed, true);
        PW.use_pibt = true;

        if (PW.solve(10).first != -1) ok_guard = false;
        if (PW.prio_plan(10).first != -1) ok_guard = false;

        std::mt19937 sub(seed * 17 + M);
        for (int round = 0; round < 6; ++round) {
          int k = (round % 3 == 0) ? 16 : (round % 3 == 1 ? 48 : 64);
          vector<int> idx(M);
          for (int i = 0; i < M; ++i) idx[i] = i;
          std::shuffle(idx.begin(), idx.end(), sub);
          vector<int> keep(idx.begin(), idx.begin() + k);
          std::sort(keep.begin(), keep.end());
          WMask S = wm_zero(M);
          for (int i = 0; i < M; ++i) wm_set(S, i);
          Config tsub;
          for (int i : keep) {
            S[i >> 6] &= ~(1ULL << (i & 63));
            tsub.push_back(t[i]);
          }
          CovLaCAM Psub(G, s, tsub, "coverage", seed);
          if (PW.h_bottleneck_w(s, S) != Psub.h_bottleneck(s, 0ULL)) ok_restr = false;
          if (PW.h_pack_w(S) != Psub.h_pack(0ULL)) ok_restr = false;
          if (PW.h_amst_w(s, S) != Psub.h_amst(s, 0ULL)) ok_restr = false;
        }

        int cap = 20 * (int)R.size();
        auto gw = PW.greedy_route_seed_w(cap);
        auto sw = PW.searched_route_seed_w(cap, 8);
        if (gw.first < 0 || sw.first < 0) ok_seed = false;
        if (gw.first >= 0 && !PW.validate_plan_w(gw.first, gw.second)) ok_seed = false;
        if (sw.first >= 0 && !PW.validate_plan_w(sw.first, sw.second)) ok_seed = false;
        int U = BIG;
        if (gw.first >= 0) U = std::min(U, gw.first);
        if (sw.first >= 0) U = std::min(U, sw.first);
        if (U < BIG) {
          WMask S0 = PW.cover_w(s);
          int L = PW.hval_root_w(s, S0);
          if (L > U) ok_lu = false;
        }
      }
    }
    check(ok_guard, "(c) M>64 uint64 search/planner guards refuse wide instances");
    check(ok_restr, "(c) M=96/128 restriction equivalence vs uint64 sub-instances");
    check(ok_seed, "(c) M=96/128 wide seeds execute + validator accepts");
    check(ok_lu, "(c) M=96/128 root L <= seed U (admissibility smoke)");
  }


  {
    bool ok = true;
    Graph* G = load_graph(grid_rows(24, 24, 0, 0));
    vector<Vertex*> R = reachable(G);
    const int n = 4, M = 96;
    vector<Vertex*> RR = R;
    std::mt19937 rng(99);
    std::shuffle(RR.begin(), RR.end(), rng);
    Config s(RR.begin(), RR.begin() + n);
    Config t(RR.begin() + n, RR.begin() + n + M);
    CovLaCAM PW(G, s, t, "coverage", 0, true);
    PW.use_pibt = true;
    auto expect_throw = [&](const char* what, auto&& fn) {
      bool threw = false;
      try { fn(); } catch (const std::logic_error&) { threw = true; }
      if (!threw) { ok = false; fprintf(stderr, "  no logic_error from %s\n", what); }
    };
    auto wp = PW.greedy_route_seed_w(20 * (int)R.size());
    expect_throw("cover", [&] { (void)PW.cover(s); });
    expect_throw("hval", [&] { (void)PW.hval(s, 0ULL); });
    expect_throw("set_warm", [&] { (void)PW.set_warm(wp.first, wp.second); });
    expect_throw("greedy_route_seed", [&] { (void)PW.greedy_route_seed(10); });
    expect_throw("searched_route_seed", [&] { (void)PW.searched_route_seed(10, 1); });
    expect_throw("execute_routes",
                 [&] { (void)PW.execute_routes(vector<vector<int>>(n), 10); });
    expect_throw("execute_routes_agenda_swap",
                 [&] { (void)PW.execute_routes_agenda_swap(vector<vector<int>>(n), 10); });
    check(ok, "(d) wide instance rejects uint64 APIs with logic_error (7 sites)");
  }

  printf(fails == 0 ? "rootverify_selftest: ALL PASS\n"
                    : "rootverify_selftest: %d FAILURE(S)\n",
         fails);
  return fails == 0 ? 0 : 1;
}

int main(int argc, char** argv) {
  if (argc > 1 && std::string(argv[1]) == "rootverify_selftest") {
    return run_rootverify_selftest();
  }
  if (argc > 1 && std::string(argv[1]) == "gen_preflight") {
    return run_gen_preflight(argc > 2 ? atoi(argv[2]) : 10);
  }
  if (argc > 1 && std::string(argv[1]) == "pilot_attrib") {
    return run_pilot_attrib();
  }
  if (argc > 1 && std::string(argv[1]) == "pilot_bsearch") {
    return run_pilot_bsearch(argc > 2 ? atoi(argv[2]) : 0);
  }
  if (argc > 3 && std::string(argv[1]) == "pilot_bsearch_shard") {
    return run_pilot_bsearch(0, atoi(argv[2]), atoi(argv[3]));
  }
  if (argc > 1 && std::string(argv[1]) == "pilot_emeasure") {
    return run_pilot_emeasure(argc > 2 ? atoi(argv[2]) : 10, false,
                              argc > 3 ? atoi(argv[3]) : 0,
                              argc > 4 ? atoi(argv[4]) != 0 : true);
  }
  if (argc > 1 && std::string(argv[1]) == "pilot_ecensor") {
    return run_pilot_emeasure(argc > 2 ? atoi(argv[2]) : 10, true);
  }
  if (argc > 1 && std::string(argv[1]) == "pilot_edump") {
    return run_pilot_emeasure(argc > 2 ? atoi(argv[2]) : 10, false, 0, false, true);
  }
  if (argc > 1 && std::string(argv[1]) == "pilot_ehint") {
    return run_pilot_ehint(argc > 2 ? argv[2] : "results/pilot/route_hints.txt");
  }
  if (argc > 1 && std::string(argv[1]) == "route_judge_dev") {
    return run_route_judge_dev();
  }
  if (argc > 1 && std::string(argv[1]) == "route_selftest") {
    return run_route_selftest();
  }
  if (argc > 1 && std::string(argv[1]) == "route_loop_dev") {
    return run_route_loop_dev(argc <= 2 || std::string(argv[2]) != "notime");
  }
  if (argc > 3 && std::string(argv[1]) == "holdout_bounds") {
    return run_holdout_bounds(argv[2], argv[3]);
  }
  if (argc > 3 && std::string(argv[1]) == "route_solver_ablation") {
    return run_route_solver_ablation(argv[2], argv[3], argc > 4 ? atoi(argv[4]) : 0);
  }
  if (argc > 3 && std::string(argv[1]) == "route_matrix_batch") {
    return run_route_matrix_batch(argv[2], argv[3],
                                  argc > 4 ? atof(argv[4]) : 1000.0);
  }
  if (argc > 3 && std::string(argv[1]) == "rev2_route_matrix_batch") {
    return run_rev2_route_matrix_batch(argv[2], argv[3],
                                       argc > 4 ? atof(argv[4]) : 1000.0,
                                       argc > 5 ? atoi(argv[5]) : 0,
                                       argc > 6 ? (atoi(argv[6]) != 0) : true);
  }
  if (argc > 6 && std::string(argv[1]) == "rev2_export_matrices") {
    return run_rev2_export_matrices(argv[2], argv[3], argv[4], argv[5], argv[6]);
  }
  if (argc > 3 && std::string(argv[1]) == "rev2_lacam_smoke") {
    return run_rev2_lacam_smoke(argv[2], argv[3],
                                argc > 4 ? atoi(argv[4]) : 2000,
                                argc > 5 ? atoi(argv[5]) : 0);
  }
  if (argc > 4 && std::string(argv[1]) == "phase2_supplier") {
    return run_phase2_supplier(argv[2], argv[3], argv[4], argc > 5 ? atoi(argv[5]) : 0);
  }
  if (argc > 2 && std::string(argv[1]) == "phase2_dist_manifest") {
    return run_phase2_dist_manifest(argv[2]);
  }
  if (argc > 3 && std::string(argv[1]) == "phase2_dist_exec") {
    return run_phase2_dist_exec(argv[2], argv[3], argc > 4 ? atoi(argv[4]) : 0);
  }
  if (argc > 3 && std::string(argv[1]) == "phase2_gate_reseed") {
    return run_phase2_gate_reseed(argv[2], argv[3], argc > 4 ? atoi(argv[4]) : 0);
  }
  if (argc > 3 && std::string(argv[1]) == "phase2_gate_lacam") {
    return run_phase2_gate_lacam(argv[2], argv[3],
                                 argc > 4 ? atoi(argv[4]) : 2000,
                                 argc > 5 ? atoi(argv[5]) : 0);
  }
  if (argc > 3 && std::string(argv[1]) == "phase3_practical_ablation") {
    return run_phase3_practical_ablation(argv[2], argv[3], argc > 4 ? atoi(argv[4]) : 0);
  }
  if (argc > 3 && std::string(argv[1]) == "phase3_holdout6_exact") {
    return run_phase3_holdout6_exact(argv[2], argv[3],
                                     argc > 4 ? atoi(argv[4]) : 30000,
                                     argc > 5 ? atoi(argv[5]) : 0);
  }
  if (argc > 3 && std::string(argv[1]) == "phase3_dist_bisect") {
    return run_phase3_dist_bisect(argv[2], argv[3],
                                  argc > 4 ? atof(argv[4]) : 30000.0,
                                  argc > 5 ? atoi(argv[5]) : 0);
  }
  if (argc > 4 && std::string(argv[1]) == "phase4_ttp249") {
    return run_phase4_ttp249(argv[2], argv[3], argv[4],
                             argc > 5 ? atoi(argv[5]) : 30000,
                             argc > 6 ? atoi(argv[6]) : 0);
  }
  if (argc > 4 && std::string(argv[1]) == "phase4_largefleet_gap") {
    return run_phase4_largefleet_gap(argv[2], argv[3], argv[4],
                                     argc > 5 ? atof(argv[5]) : 30000.0,
                                     argc > 6 ? atoi(argv[6]) : 0);
  }
  if (argc > 1 && std::string(argv[1]) == "agent_pilot_manifest") {
    return run_agent_pilot_manifest(argc > 2 ? argv[2]
                                             : "results/extension/agent_pilot_manifest.txt");
  }
  if (argc > 1 && std::string(argv[1]) == "agent_scale_manifest") {
    return run_agent_pilot_manifest(
        argc > 2 ? argv[2] : "results/extension/agent_scale_manifest.txt", 41000, 10);
  }
  if (argc > 3 && std::string(argv[1]) == "agent_pilot_exec") {
    return run_agent_pilot_exec(argv[2], argv[3], argc > 4 ? atoi(argv[4]) : 0);
  }
  if (argc > 1 && std::string(argv[1]) == "extension_manifest") {
    return run_extension_manifest(argc > 2 ? argv[2]
                                           : "results/extension/extension_manifest.txt");
  }
  if (argc > 3 && std::string(argv[1]) == "extension_exec") {
    return run_extension_exec(argv[2], argv[3], argc > 4 ? atoi(argv[4]) : 0);
  }
  if (argc > 2 && std::string(argv[1]) == "scaling_manifest") {
    return run_scaling_manifest(argv[2],
                                argc > 3 ? argv[3] : "results/scaling/scaling_manifest.txt");
  }
  if (argc > 3 && std::string(argv[1]) == "scaling_exec") {
    return run_scaling_exec(argv[2], argv[3], argc > 4 ? atoi(argv[4]) : 0,
                            argc > 5 ? atof(argv[5]) : 1000.0);
  }
  if (argc > 1 && std::string(argv[1]) == "holdout_manifest") {
    return run_holdout_manifest();
  }
  if (argc > 1 && std::string(argv[1]) == "sentinel_manifest") {
    return run_holdout_manifest(9990, 3, "results/pilot/sentinel_manifest.txt");
  }
  if (argc > 2 && std::string(argv[1]) == "holdout_exec") {
    return run_holdout_exec(argv[2],
                            argc > 3 ? argv[3] : "results/holdout/holdout_raw.csv",
                            argc > 4 ? atoi(argv[4]) : 0, argc > 5 ? atoi(argv[5]) : 4);
  }
  if (argc > 2 && std::string(argv[1]) == "holdout_reseed_control") {
    return run_holdout_reseed_control(
        argv[2], argc > 3 ? argv[3] : "results/analysis/holdout_reseed_control.csv",
        argc > 4 ? atoi(argv[4]) : 0);
  }
  if (argc > 6 && std::string(argv[1]) == "holdout_trajectory") {
    return run_holdout_trajectory(argv[2], argv[3], argv[4], atoi(argv[5]),
                                  atoi(argv[6]));
  }
  if (argc > 2 && std::string(argv[1]) == "large_trajectory_stress") {
    return run_large_trajectory_stress(argv[2], argc > 3 ? atoi(argv[3]) : 42000);
  }
  if (argc > 2 && std::string(argv[1]) == "small_trajectory_stress") {
    return run_small_trajectory_stress(argv[2], argc > 3 ? atoi(argv[3]) : 140,
                                       argc > 4 ? atoi(argv[4]) : 43000,
                                       argc > 5 ? atof(argv[5]) : 1000.0,
                                       argc > 6 ? argv[6] : "uniform");
  }
  if (argc > 1 && std::string(argv[1]) == "pilot_elegacy") {
    return run_pilot_elegacy(argc > 2 ? atoi(argv[2]) : 10, argc > 3 ? atoi(argv[3]) : 0);
  }
  if (argc > 1 && std::string(argv[1]) == "pilot_erootcheck") {
    return run_pilot_erootcheck(argc > 2 ? atoi(argv[2]) : 10, argc > 3 ? atoi(argv[3]) : 0);
  }
  if (argc > 1 && std::string(argv[1]) == "pilot_fdelay") {
    return run_pilot_fdelay(argc > 2 ? atoi(argv[2]) : 10);
  }
  if (argc > 2 && std::string(argv[1]) == "d2_solve") {
    return run_d2_solve(argv[2], argc > 3 ? atoi(argv[3]) : 10000,
                        argc > 4 ? atoi(argv[4]) : 0);
  }
  if (argc > 1 && std::string(argv[1]) == "bench") {
    int seeds = argc > 2 ? atoi(argv[2]) : 5;
    int seed0 = argc > 3 ? atoi(argv[3]) : 0;
    run_bench(seeds, seed0);
    return 0;
  }
  if (argc > 1 && std::string(argv[1]) == "cbs") {
    run_cbs();
    return 0;
  }
  if (argc > 1 && std::string(argv[1]) == "cbsfleet") {
    int tl = argc > 2 ? atoi(argv[2]) : 2000;
    int nseeds = argc > 3 ? atoi(argv[3]) : 5;
    run_cbs_fleet(tl, nseeds);
    return 0;
  }
  if (argc > 1 && std::string(argv[1]) == "boundterms") {
    int nseeds = argc > 2 ? atoi(argv[2]) : 25;
    run_boundterms(nseeds);
    return 0;
  }
  if (argc > 1 && std::string(argv[1]) == "anytime") {
    int tl_long = argc > 2 ? atoi(argv[2]) : 10000;
    int nseeds = argc > 3 ? atoi(argv[3]) : 5;
    run_anytime(tl_long, nseeds);
    return 0;
  }
  if (argc > 1 && std::string(argv[1]) == "nrpatest") {
    run_nrpatest();
    return 0;
  }
  if (argc > 1 && std::string(argv[1]) == "nrpabudget") {
    run_nrpabudget();
    return 0;
  }
  if (argc > 1 && std::string(argv[1]) == "ablation") {
    int seeds = argc > 2 ? atoi(argv[2]) : 5;
    run_ablation(seeds);
    return 0;
  }
  if (argc > 1 && std::string(argv[1]) == "movingai") {
    int tl = argc > 2 ? atoi(argv[2]) : 1000;
    int seeds = argc > 3 ? atoi(argv[3]) : 3;
    int seed0 = argc > 4 ? atoi(argv[4]) : 0;
    run_movingai_bench(tl, seeds, seed0);
    return 0;
  }
  if (argc > 1 && std::string(argv[1]) == "movingai_edel") {
    int tl = argc > 2 ? atoi(argv[2]) : 1000;
    int seeds = argc > 3 ? atoi(argv[3]) : 3;
    int seed0 = argc > 4 ? atoi(argv[4]) : 0;
    run_movingai_bench(tl, seeds, seed0, true);
    return 0;
  }
  if (argc > 1 && std::string(argv[1]) == "app") {
    int seeds = argc > 2 ? atoi(argv[2]) : 5;
    int seed0 = argc > 3 ? atoi(argv[3]) : 0;
    std::string trace_path = argc > 4 ? argv[4] : "results/movingai_coverage/app_dispatch_windows.csv";
    run_app(seeds, seed0, trace_path);
    return 0;
  }
  vector<Inst> insts = {
      {"open3x3 N2 M3", {"...", "...", "..."}, {{0, 0}, {2, 2}}, {{0, 2}, {2, 0}, {1, 1}}, 4},
      {"open4x4 N2 M4", {"....", "....", "....", "...."}, {{0, 0}, {3, 3}}, {{0, 3}, {3, 0}, {1, 1}, {2, 2}}, 5},
      {"open3x4 N3 M5", {"....", "....", "...."}, {{0, 0}, {2, 0}, {1, 3}}, {{0, 3}, {2, 3}, {0, 1}, {2, 1}, {1, 1}}, 3},
      {"openMN  N2 M2", {"...", "...", "..."}, {{0, 0}, {2, 2}}, {{0, 2}, {2, 0}}, 2},
      {"obst3x4 N2 M3", {"....", ".@..", "...."}, {{0, 0}, {2, 3}}, {{0, 3}, {2, 0}, {1, 2}}, 4},


      {"assignTrap4", {"....", "....", "....", "...."}, {{0, 0}, {2, 1}}, {{1, 3}, {1, 1}, {0, 3}, {3, 0}}, 4},


      {"cex3 N3 M3", {".........", "........."}, {{0, 0}, {0, 4}, {0, 8}}, {{1, 0}, {1, 4}, {1, 8}}, 1},
  };
  bool all_ok = true;


  printf("=== O2 canary (CT leaves == exhaustive; generator stream subset) ===\n");
  for (auto& I : insts) {
    Graph* G = load_graph(I.rows);
    Config starts = make_config(G, I.starts), targets = make_config(G, I.targets);
    CovLaCAM P(G, starts, targets, "coverage", 0);
    auto samples = sample_states(G, starts, targets, 80);
    int checked = 0;
    bool green = true;
    for (auto& qs : samples) {
      auto& Q = qs.first;
      uint64_t S = qs.second;
      auto ex = exhaustive_set(G, Q);
      auto leaf = P.tree_successors(Q, S);
      auto stream = P.generator_stream_successors(Q, S);
      if (leaf != ex) { green = false; break; }
      for (auto& qid : stream)
        if (!ex.count(qid)) { green = false; break; }
      if (!green) break;
      ++checked;
    }
    P.restrict = true;
    bool caught = false;
    int miss = 0;
    for (auto& qs : samples) {
      auto& Q = qs.first;
      uint64_t S = qs.second;
      auto gs = P.tree_successors(Q, S);
      auto ex = exhaustive_set(G, Q);
      if (gs.size() < ex.size()) { caught = true; miss += (int)(ex.size() - gs.size()); }
    }
    P.restrict = false;
    bool ok = green && caught;
    all_ok = all_ok && ok;
    printf("%s %-14s: GREEN over %d (Q,S) states; mutation %s (missed %d successors)\n",
           ok ? "PASS" : "FAIL", I.name.c_str(), checked,
           caught ? "RED" : "NOT caught", miss);
    delete G;
  }


  printf("\n=== optimality + fill A/B (both fills must == brute == python baseline) ===\n");
  for (auto& I : insts) {
    Graph* G = load_graph(I.rows);
    Config starts = make_config(G, I.starts), targets = make_config(G, I.targets);
    int bf = brute(G, starts, targets);
    bool ok = true;
    int mk_g = -1, mk_p = -1;
    long st_g = 0, st_p = 0;
    const int seeds = 5;
    std::string bad;
    for (int seed = 0; seed < seeds; ++seed) {
      CovLaCAM Pg(G, starts, targets, "coverage", seed);
      Pg.use_pibt = false;
      auto rg = Pg.solve(15000);
      if (rg.first != bf || rg.second != "optimal") ok = false;
      std::string vg = check_solution(Pg.path, starts, targets, rg.first);
      if (!vg.empty()) { ok = false; bad = "greedy:" + vg; }
      mk_g = rg.first;
      st_g += Pg.num_states;
      CovLaCAM Pp(G, starts, targets, "coverage", seed);
      Pp.use_pibt = true;
      auto rp = Pp.solve(15000);
      if (rp.first != bf || rp.second != "optimal") ok = false;
      std::string vp = check_solution(Pp.path, starts, targets, rp.first);
      if (!vp.empty()) { ok = false; bad = "pibt:" + vp; }
      mk_p = rp.first;
      st_p += Pp.num_states;
    }
    double ag = (double)st_g / seeds, ap = (double)st_p / seeds;
    double red = ag > 0 ? 100.0 * (ag - ap) / ag : 0.0;
    bool good = ok && mk_g == bf && mk_p == bf && bf == I.expected;
    all_ok = all_ok && good;
    printf("%s %-14s: makespan greedy=%d pibt=%d brute=%d python=%d | mean states %.0f -> %.0f (%+.0f%%) | path %s\n",
           good ? "PASS" : "FAIL", I.name.c_str(), mk_g, mk_p, bf, I.expected, ag, ap, -red,
           bad.empty() ? "valid" : bad.c_str());
    delete G;
  }


  printf("\n=== O5 admissibility canary (h(Q,S) <= h*; EXHAUSTIVE over reachable (Q,S)) ===\n");
  const char* modes[] = {"bottleneck", "mst", "pack", "amst", "max_amst"};
  const int ADM_CAP = 400000;
  for (auto& I : insts) {
    Graph* G = load_graph(I.rows);
    Config starts = make_config(G, I.starts), targets = make_config(G, I.targets);
    CovLaCAM P(G, starts, targets, "coverage", 0);
    long checked = 0, viol = 0;
    int wh = 0, whs = 0;
    bool complete = admissibility_exhaustive(G, starts, targets, P, "bottleneck", ADM_CAP,
                                             checked, viol, wh, whs);
    printf("  %-13s (%s %ld states):", I.name.c_str(), complete ? "EXHAUSTIVE" : "capped@", checked);
    for (const char* m : modes) {
      if (complete) {
        admissibility_exhaustive(G, starts, targets, P, m, ADM_CAP, checked, viol, wh, whs);
      } else {
        auto states = sample_states(G, starts, targets, 2000);
        P.heuristic = m;
        viol = 0; wh = whs = 0;
        for (auto& s : states) {
          if (s.second == P.allmask) continue;
          int h = (int)P.hval(s.first, s.second), hs = brute_from(G, s.first, s.second, targets);
          if (h > hs) { viol++; if (h - hs > wh - whs) { wh = h; whs = hs; } }
        }
      }
      bool admissible_mode = (std::string(m) != "mst");
      if (viol == 0) printf("  %s=OK", m);
      else {
        printf("  %s=BAD(%ld viol,h=%d>h*=%d)", m, viol, wh, whs);
        if (admissible_mode) all_ok = false;
      }
    }
    printf("\n");
    delete G;
  }


  printf("\n=== O5 heuristic A/B (PIBT fill; bottleneck vs max_amst[strong v2]; both == brute optimal) ===\n");
  for (auto& I : insts) {
    Graph* G = load_graph(I.rows);
    Config starts = make_config(G, I.starts), targets = make_config(G, I.targets);
    int bf = brute(G, starts, targets);
    const int seeds = 5;
    long sb = 0, sm = 0;
    int mkb = -1, mkm = -1;
    bool ok = true;
    for (int seed = 0; seed < seeds; ++seed) {
      CovLaCAM Pb(G, starts, targets, "coverage", seed);
      Pb.use_pibt = true;
      Pb.heuristic = "bottleneck";
      auto rb = Pb.solve(15000);
      if (rb.first != bf || rb.second != "optimal" || !check_solution(Pb.path, starts, targets, rb.first).empty()) ok = false;
      mkb = rb.first;
      sb += Pb.num_states;
      CovLaCAM Pm(G, starts, targets, "coverage", seed);
      Pm.use_pibt = true;
      Pm.heuristic = "max_amst";
      auto rm = Pm.solve(15000);
      if (rm.first != bf || rm.second != "optimal" || !check_solution(Pm.path, starts, targets, rm.first).empty()) ok = false;
      mkm = rm.first;
      sm += Pm.num_states;
    }
    double ab = (double)sb / seeds, am = (double)sm / seeds;
    double red = ab > 0 ? 100.0 * (ab - am) / ab : 0.0;
    bool good = ok && mkb == bf && mkm == bf;
    all_ok = all_ok && good;
    printf("%s %-13s: mk bott=%d max_amst=%d brute=%d | mean states %.0f -> %.0f (%+.0f%%)\n",
           good ? "PASS" : "FAIL", I.name.c_str(), mkb, mkm, bf, ab, am, -red);
    delete G;
  }


  printf("\n=== Tier-0 fixed-assignment proxy (CTS-style assign-first; gap = decoupling) ===\n");
  for (auto& I : insts) {
    Graph* G = load_graph(I.rows);
    Config starts = make_config(G, I.starts), targets = make_config(G, I.targets);
    vector<int> owner = fixed_assignment_minmax(G, starts, targets);
    int anon_opt = brute(G, starts, targets);
    int greedy_opt = brute_labeled(G, starts, targets, owner);
    int best_fixed = best_fixed_opt(G, starts, targets, 200000);
    bool theorem_ok = (best_fixed < 0) || (best_fixed == anon_opt);
    const int seeds = 5;
    bool ok = theorem_ok;
    int mk = -1;
    long st = 0;
    std::string bad;
    for (int seed = 0; seed < seeds; ++seed) {
      CovLaCAM P(G, starts, targets, "coverage", seed);
      P.use_pibt = true;
      P.heuristic = "max_amst";
      P.target_owner = owner;
      auto r = P.solve(15000);
      if (r.first != greedy_opt || r.second != "optimal") ok = false;
      std::string v = check_solution(P.path, starts, targets, r.first, owner);
      if (!v.empty()) { ok = false; bad = v; }
      mk = r.first;
      st += P.num_states;
    }


    CovLaCAM Pf(G, starts, targets, "coverage", 0);
    Pf.use_pibt = true; Pf.heuristic = "max_amst"; Pf.target_owner = owner;
    auto rf = Pf.solve(15000);
    int warm_mk = -1;
    bool warm_ok = (rf.first == greedy_opt);
    for (int seed = 0; seed < seeds; ++seed) {
      CovLaCAM Pw(G, starts, targets, "coverage", seed);
      Pw.use_pibt = true; Pw.heuristic = "max_amst";
      if (!Pw.set_warm(rf.first, Pf.path)) warm_ok = false;
      auto rw = Pw.solve(15000);
      if (rw.first != anon_opt || rw.second != "optimal") warm_ok = false;
      if (!check_solution(Pw.path, starts, targets, rw.first).empty()) warm_ok = false;
      warm_mk = rw.first;
    }
    ok = ok && warm_ok && warm_mk == anon_opt;
    double gap = anon_opt > 0 ? 100.0 * (greedy_opt - anon_opt) / anon_opt : 0.0;
    all_ok = all_ok && ok;
    printf("%s %-13s: anon=%d best_fixed=%d greedy=%d (%+.0f%%) warm=%d | solver=%d states=%.0f | %s\n",
           ok ? "PASS" : "FAIL", I.name.c_str(), anon_opt,
           best_fixed < 0 ? -1 : best_fixed, greedy_opt, gap, warm_mk, mk,
           (double)st / seeds,
           bad.empty() ? (theorem_ok && warm_ok ? "valid" : (warm_ok ? "THEOREM-FAIL" : "WARM-FAIL")) : bad.c_str());
    delete G;
  }


  struct SoCInst {
    const char* name;
    vector<std::string> rows;
    vector<std::pair<int, int>> starts, targets, dests;
    int cbss_soc;
  };
  vector<SoCInst> socs = {
      {"soc_a_3x3", {"...", "...", "..."}, {{0, 0}, {0, 2}}, {{1, 1}, {2, 1}}, {{2, 0}, {2, 2}}, 6},
      {"soc_b_4x4", {"....", "....", "....", "...."}, {{0, 0}, {0, 3}}, {{1, 1}, {2, 2}, {1, 2}}, {{3, 0}, {3, 3}}, 10},
      {"soc_c_3x4o", {"....", ".@..", "...."}, {{0, 0}, {2, 3}}, {{0, 3}, {2, 0}, {1, 2}}, {{0, 2}, {2, 1}}, 10},
  };
  printf("\n=== Tier-1 SoC cross-check (ours == brute_soc == CBSS; SoC only, NOT makespan) ===\n");
  for (auto& I : socs) {
    Graph* G = load_graph(I.rows);
    Config starts = make_config(G, I.starts), targets = make_config(G, I.targets),
           dests = make_config(G, I.dests);
    int Nn = (int)starts.size();
    int bsoc = brute_soc(G, starts, targets, dests);
    bool ok = true;
    int mk = -1;
    std::string bad;
    for (int seed = 0; seed < 5; ++seed) {
      CovLaCAM P(G, starts, targets, "coverage", seed);
      P.objective = "soc";
      P.use_pibt = true;
      P.set_dests(dests);
      auto r = P.solve(15000);
      if (r.first != bsoc || r.second != "optimal") ok = false;
      mk = r.first;


      std::string v = check_solution(P.path, starts, targets, (int)P.path.size() - 1);
      bool ends_ok = !P.path.empty();
      for (int i = 0; i < Nn && !P.path.empty(); ++i)
        if (P.path.back()[i] != dests[i]) ends_ok = false;
      int soc_re = 0;
      for (size_t t = 0; t + 1 < P.path.size(); ++t)
        for (int i = 0; i < Nn; ++i)
          if (!(P.path[t][i] == dests[i] && P.path[t + 1][i] == dests[i])) soc_re++;
      if (!v.empty()) { ok = false; bad = v; }
      if (!ends_ok) { ok = false; bad = "not-at-dest"; }
      if (soc_re != r.first) { ok = false; bad = "soc-recompute-mismatch"; }
    }
    bool good = ok && mk == bsoc && bsoc == I.cbss_soc;
    all_ok = all_ok && good;
    printf("%s %-11s: ours_soc=%d brute_soc=%d cbss_soc=%d | path %s\n",
           good ? "PASS" : "FAIL", I.name, mk, bsoc, I.cbss_soc, bad.empty() ? "valid" : bad.c_str());
    delete G;
  }

  printf("\nRESULT: %s\n", all_ok ? "ALL PASS" : "FAILURES PRESENT");
  return all_ok ? 0 : 1;
}
