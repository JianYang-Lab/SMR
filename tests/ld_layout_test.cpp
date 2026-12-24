#include "data/genotype/bed_file.hpp"
#include "data/genotype/ld_matrix.hpp"

#include <climits>
#include <cstdint>
#include <iostream>
#include <string>
#include <vector>

namespace SMRDATA {
int get_ld_layout(bInfo* bdata, int ldWind, std::vector<std::uint64_t>& cols);
}

namespace {
SMRDATA::bInfo make_panel(const std::vector<int>& positions, const std::vector<int>& chromosomes = {}) {
  SMRDATA::bInfo panel;
  panel._bp = positions;
  panel._chr = chromosomes.empty() ? std::vector<int>(positions.size(), 1) : chromosomes;
  panel._include.resize(positions.size());
  for (int i = 0; i < static_cast<int>(positions.size()); ++i) panel._include[i] = i;
  return panel;
}

bool check_case(const std::string& name, SMRDATA::bInfo panel, int window_kb, int expected_window,
                const std::vector<std::uint64_t>& expected_cols) {
  std::vector<std::uint64_t> cols;
  const int actual_window = SMRDATA::get_ld_layout(&panel, window_kb, cols);
  if (actual_window == expected_window && cols == expected_cols) return true;
  std::cerr << name << ": window=" << actual_window << ", expected=" << expected_window << "; cols=";
  for (const auto value : cols) std::cerr << value << ',';
  std::cerr << "; expected cols=";
  for (const auto value : expected_cols) std::cerr << value << ',';
  std::cerr << '\n';
  return false;
}
}  // namespace

int main() {
  int failures = 0;
  failures += !check_case("no partners", make_panel({1000, 5000}), 1, 1, {0, 0, 0});
  failures += !check_case("one partner", make_panel({1000, 2000, 5000}), 1, 2, {0, 1, 1, 1});
  failures += !check_case("three partners", make_panel({1000, 2000, 3000, 4000, 9000}), 3, 4,
                          {0, 3, 5, 6, 6, 6});
  failures += !check_case("four partners", make_panel({1000, 2000, 3000, 4000, 5000, 10000}), 4, 8,
                          {0, 4, 7, 9, 10, 10, 10});
  failures += !check_case("seven partners", make_panel({1000, 2000, 3000, 4000, 5000, 6000, 7000, 8000, 20000}), 7,
                          8, {0, 7, 13, 18, 22, 25, 27, 28, 28, 28});
  failures += !check_case("different chromosomes", make_panel({1000, 2000}, {1, 2}), INT_MAX, 1, {0, 0, 0});
  failures += !check_case("large window", make_panel({1000, 2000, 3000, 4000}), INT_MAX, 4, {0, 3, 5, 6, 6});

  if (failures != 0) {
    std::cerr << failures << " LD layout cases failed\n";
    return 1;
  }
  std::cout << "All LD layout cases passed\n";
  return 0;
}
