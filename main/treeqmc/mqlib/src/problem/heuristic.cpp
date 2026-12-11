#include <stdlib.h>
#include <time.h>
#include <iomanip>
#include <iostream>
#include <vector>
#include "problem/heuristic.h"

namespace treeqmc { namespace mqlib {

Heuristic::Heuristic(double runtime_limit, bool validation) :
  validation_(validation),
  start_time_(std::chrono::steady_clock::now()),
  best_(0.0),
  runtime_limit_(runtime_limit) {}

double Heuristic::Runtime() {
  return std::chrono::duration<double>(std::chrono::steady_clock::now() - start_time_).count();
}

std::string Heuristic::History() {
  std::stringstream out_str;
  out_str << std::setprecision(15) << "[";
  for (int i = 0; i < past_solution_values_.size(); i++) {
    if (i > 0) out_str << ";";
    out_str << past_solution_values_[i] << ":" << past_solution_times_[i];
  }
  out_str << "]";
  return out_str.str();
}

} } // namespace treeqmc::mqlib
