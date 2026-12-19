#pragma once

#include "graph.hpp"
#include "instance.hpp"
#include "utils.hpp"

struct DistTable {
  const uint V_size;
  std::vector<std::vector<uint> >
      table;
  std::vector<std::queue<Vertex*> > OPEN;

  inline uint get(uint i, uint v_id);
  uint get(uint i, Vertex* v);

  DistTable(const Instance& ins);
  DistTable(const Instance* ins);

  void setup(const Instance* ins);
};
