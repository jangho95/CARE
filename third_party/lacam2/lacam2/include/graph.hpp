#pragma once
#include "utils.hpp"

struct Vertex {
  const uint id;
  const uint index;
  std::vector<Vertex*> neighbor;

  Vertex(uint _id, uint _index);
};
using Vertices = std::vector<Vertex*>;
using Config = std::vector<Vertex*>;

struct Graph {
  Vertices V;
  Vertices U;
  uint width;
  uint height;
  Graph();
  Graph(const std::string& filename);
  ~Graph();

  uint size() const;
};

bool is_same_config(
    const Config& C1,
    const Config& C2);


struct ConfigHasher {
  uint operator()(const Config& C) const;
};

std::ostream& operator<<(std::ostream& os, const Vertex* v);
std::ostream& operator<<(std::ostream& os, const Config& config);
