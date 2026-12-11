#ifndef IQTREE_TREEQMC_MQLIB_UTIL_RANDOM_H_
#define IQTREE_TREEQMC_MQLIB_UTIL_RANDOM_H_
#include <random>

namespace treeqmc { namespace mqlib {

class Random {
 public:
  static std::mt19937& Engine() {
    static thread_local std::mt19937 engine;
    return engine;
  }

  static double RandDouble() {
    return static_cast<double>(Engine()()) / (static_cast<double>(std::mt19937::max()) + 1.0);
  }

  static int RandInt(int min_val, int max_val) {
    return std::uniform_int_distribution<int>(min_val, max_val)(Engine());
  }
};

} } // namespace treeqmc::mqlib

#endif
