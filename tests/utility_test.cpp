#include "CommFunc.hpp"
#include "StatFunc.hpp"
#include "StrFunc.hpp"
#include "mmap_read.hpp"
#include "perf_timer.hpp"

#include <cmath>
#include <cstdio>
#include <cstring>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

#include <unistd.h>

namespace {

int failures = 0;

void check(bool condition, const std::string& label) {
  if (condition) return;
  std::cerr << "FAILED: " << label << '\n';
  ++failures;
}

void check_close(double actual, double expected, const std::string& label) {
  check(std::fabs(actual - expected) < 1e-8, label + ": got " + std::to_string(actual) + ", expected " + std::to_string(expected));
}

template <typename T>
void check_vector(const std::vector<T>& actual, const std::vector<T>& expected, const std::string& label) {
  check(actual == expected, label);
}

void test_comm_func() {
  std::vector<int> values{1, 1, 2};
  std::vector<int> ranks;
  CommFunc::getRank_norep(values, ranks);
  check_vector(ranks, std::vector<int>{1, 0, 2}, "getRank_norep duplicate handling");

  std::vector<std::uint32_t> left{10, 20, 30};
  std::vector<std::uint32_t> right{30, 10};
  std::vector<int> matches;
  CommFunc::match(left, right, matches);
  check_vector(matches, std::vector<int>{1, -9, 0}, "match present and missing ids");

  std::vector<double> x{1.0, 2.0};
  std::vector<double> y{2.0, 4.0};
  check_close(CommFunc::cor(y, x), 1.0, "cor perfectly correlated pair");

  auto expect_read_error = [](auto reader, const std::string& label) {
    FILE* file = std::tmpfile();
    check(file != nullptr, label + " tmpfile");
    if (file == nullptr) return;
    bool threw = false;
    try {
      reader(file);
    } catch (const std::runtime_error&) {
      threw = true;
    }
    std::fclose(file);
    check(threw, label + " short read");
  };
  expect_read_error([](FILE* file) { return CommFunc::readfloat(file); }, "readfloat");
  expect_read_error([](FILE* file) { return CommFunc::readuint32(file); }, "readuint32");
  expect_read_error([](FILE* file) { return CommFunc::readuint64(file); }, "readuint64");
  expect_read_error([](FILE* file) { return CommFunc::readint(file); }, "readint");
}

void test_str_func() {
  std::vector<std::string> fields;
  check(StrFunc::split_string("a\r\nb\x7f\xc3\xbf" "c", fields, ", \t\n") == 3, "split control and high bytes");
  check_vector(fields, std::vector<std::string>{"a", "b", "c"}, "split fields");
  check(StrFunc::split_string("", fields, ", \t\n") == 0, "split empty input");

  check(StrFunc::has_suffix("file.gz", ".gz"), "has_suffix positive");
  check(!StrFunc::has_suffix("file.gz", ".gzx"), "has_suffix short input");
  check(!StrFunc::has_suffix("file.txt", ".gz"), "has_suffix negative");

  std::vector<std::string> strings{"b", "a", "c", "a"};
  std::vector<std::string> string_result;
  StrFunc::set_intersect(strings, {"a", "c", "d"}, string_result);
  check_vector(string_result, std::vector<std::string>{"a", "c", "a"}, "set_intersect preserves left order");
  std::vector<int> numbers{2, 1, 3, 1};
  std::vector<int> int_result;
  StrFunc::set_intersect(numbers, {1, 3, 4}, int_result);
  check_vector(int_result, std::vector<int>{1, 3, 1}, "set_intersect int");
  StrFunc::set_complement(std::vector<int>{1}, numbers, int_result);
  check_vector(int_result, std::vector<int>{2, 3}, "set_complement int");

  std::string text = "a1";
  StrFunc::to_upper(text);
  check(text == "A1", "to_upper string");
  char raw[] = "a1";
  StrFunc::to_upper(raw, 2);
  check(std::string(raw) == "A1", "to_upper buffer");
}

void test_stat_func() {
  check(StatFunc::pchisq(-1, 1) == -9, "pchisq negative input");
  check(StatFunc::qchisq(-1, 1) == -9, "qchisq negative input");
  check(StatFunc::qchisq(1, 1) == 0, "qchisq upper boundary");
  check(std::isfinite(StatFunc::qchisq(1e-170, 1)) && StatFunc::qchisq(1e-170, 1) > 0, "qchisq tiny lower tail");
  check(std::isfinite(StatFunc::qchisq(1e-200, 1)) && StatFunc::qchisq(1e-200, 1) > 0, "qchisq extreme lower tail");

  Eigen::VectorXd zero_lambda = Eigen::VectorXd::Zero(2);
  check_close(StatFunc::pchisqsum(0, zero_lambda), 2.0, "pchisqsum zero lambda");
  Eigen::VectorXd one_lambda = Eigen::VectorXd::Ones(1);
  check_close(StatFunc::Brents_Kp_min_x(one_lambda, 10, -1, 1, 1e-8), 1, "Brent no sign change");

  double gamser = 0;
  double gln = 0;
  bool threw = false;
  try {
    StatFunc::gser(gamser, 1e9, 1e9, gln);
  } catch (const std::runtime_error&) {
    threw = true;
  }
  check(threw, "gser iteration exhaustion");

  threw = false;
  try {
    StatFunc::gser(gamser, 1, -1, gln);
  } catch (const std::runtime_error&) {
    threw = true;
  }
  check(threw, "gser negative argument");

  threw = false;
  double gammcf = 0;
  try {
    StatFunc::gcf(gammcf, 1e9, 1e9, gln);
  } catch (const std::runtime_error&) {
    threw = true;
  }
  check(threw, "gcf iteration exhaustion");
}

std::string make_temp_file(const std::string& contents, bool empty) {
  char pattern[] = "/tmp/opencode/smr-utility-XXXXXX";
  int fd = mkstemp(pattern);
  check(fd != -1, "mkstemp");
  if (fd == -1) return {};
  if (!empty && !contents.empty()) {
    ssize_t written = write(fd, contents.data(), contents.size());
    check(written == static_cast<ssize_t>(contents.size()), "write temporary file");
  }
  close(fd);
  return pattern;
}

void test_mmap() {
  MappedFile missing = mmap_file("/tmp/opencode/smr-utility-absent-file");
  check(!missing.valid(), "mmap missing file");

  std::string invalid_name = make_temp_file("abc", false);
  MappedFile invalid = mmap_file(invalid_name.c_str());
  check(!invalid.valid(), "mmap invalid file size");
  unlink(invalid_name.c_str());

  std::string empty_name = make_temp_file("", true);
  MappedFile empty = mmap_file(empty_name.c_str());
  check(!empty.valid(), "mmap empty file");
  unlink(empty_name.c_str());

  const float values[] = {1.0f, 2.0f, 3.0f, 4.0f};
  std::string valid_name = make_temp_file(std::string(reinterpret_cast<const char*>(values), sizeof(values)), false);
  MappedFile valid = mmap_file(valid_name.c_str());
  check(valid.valid(), "mmap valid file");
  check_close(valid.read_from<float>(0), 1.0, "mmap read_from");
  float copied[4] = {};
  valid.read_array(copied, 0, 4);
  check(std::memcmp(copied, values, sizeof(values)) == 0, "mmap read_array");
  check(valid.size() == sizeof(values), "mmap size");
  valid.unmap();
  check(!valid.valid(), "mmap unmap");
  unlink(valid_name.c_str());
}

void test_timer() {
  PerfTimer timer("utility");
  timer.elapsed("first");
  timer.elapsed("second");
  timer.stop();
  timer.stop();
  check(get_memory_usage() > 0, "memory usage");
}

}  // namespace

int main() {
  test_comm_func();
  test_str_func();
  test_stat_func();
  test_mmap();
  test_timer();
  if (failures != 0) {
    std::cerr << failures << " utility checks failed\n";
    return 1;
  }
  std::cout << "All utility checks passed\n";
  return 0;
}
