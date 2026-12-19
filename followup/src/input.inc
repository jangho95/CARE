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

