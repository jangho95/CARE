#include "lacam2.hpp"
#include <sched.h>
int main(int argc, char **argv) {
  if (argc != 4 || sched_getcpu() != 0)
    return 2;
  Deadline limit(std::stod(argv[2]));
  std::mt19937 rng(std::stoul(argv[3]));
  unsigned n;
  if (!(std::cin >> n) || n == 0)
    return 2;
  std::vector<unsigned> a(n), b(n);
  for (auto &x : a)
    if (!(std::cin >> x))
      return 2;
  for (auto &x : b)
    if (!(std::cin >> x))
      return 2;
  Instance ins(argv[1], a, b);
  if (!ins.is_valid())
    return 3;
  std::string message;
  auto solution = solve(ins, message, -1, &limit, &rng, OBJ_MAKESPAN);
  std::cout << "PATH " << solution.size() << '\n';
  for (auto &row : solution) {
    for (auto v : row)
      std::cout << v->index << ' ';
    std::cout << '\n';
  }
  return 0;
}
