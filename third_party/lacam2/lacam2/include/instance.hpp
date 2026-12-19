#pragma once
#include <random>

#include "graph.hpp"
#include "utils.hpp"

struct Instance {
  const Graph G;
  Config starts;
  Config goals;
  const uint N;


  Instance(const std::string& map_filename,
           const std::vector<uint>& start_indexes,
           const std::vector<uint>& goal_indexes);

  Instance(const std::string& scen_filename, const std::string& map_filename,
           const uint _N = 1);

  Instance(const std::string& map_filename, std::mt19937* MT,
           const uint _N = 1);
  ~Instance() {}


  bool is_valid(const int verbose = 0) const;
};


using Solution = std::vector<Config>;
std::ostream& operator<<(std::ostream& os, const Solution& solution);
