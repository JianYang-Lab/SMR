#include "infra/comm_func.hpp"
#include "infra/distributions.hpp"
#include "infra/string_utils.hpp"
#include "infra/mmap_read.hpp"

#include <cerrno>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <functional>
#include <iostream>
#include <map>
#include <stdexcept>
#include <unordered_map>
#include <string>
#include <system_error>
#include <vector>

#include <dirent.h>
#include <sys/stat.h>
#if defined(__linux__)
#include <sys/syscall.h>
#endif
#include <unistd.h>

#define private public
#include "infra/perf_timer.hpp"
#undef private

#include "data/genotype/bed_file.hpp"

namespace {

int failures = 0;
#if defined(__linux__)
bool fail_next_fstat = false;
#endif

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

template <typename Map>
Map make_filter_map() {
  return Map{{"a", 3}, {"b", 1}, {"c", 2}, {"d", 4}};
}

template <typename Map, typename Filter>
void check_map_filter(Filter filter, Map id_map, const Map& expected_map, const std::vector<int>& expected_keep,
                      const std::string& label) {
  std::vector<int> keep{99};
  filter({"b", "d", "missing"}, id_map, keep);
  check(id_map == expected_map, label + " id_map contents");
  check_vector(keep, expected_keep, label + " clear and sorted value rebuild");
}

void check_max_abs_id_overloads(const std::vector<double>& values, int expected, const std::string& label) {
  std::vector<double> vector_values = values;
  check(comm_func::max_abs_id(vector_values) == expected, label + " std::vector");
  Eigen::VectorXd eigen_values(values.size());
  for (int i = 0; i < values.size(); ++i) eigen_values[i] = values[i];
  check(comm_func::max_abs_id(eigen_values) == expected, label + " Eigen::VectorXd");
}

void test_comm_func() {
  std::vector<int> values{1, 1, 2};
  std::vector<int> ranks;
  comm_func::getRank_norep(values, ranks);
  check_vector(ranks, std::vector<int>{1, 0, 2}, "getRank_norep duplicate handling");

  std::vector<std::uint32_t> left{10, 20, 30};
  std::vector<std::uint32_t> right{30, 10};
  std::vector<int> matches;
  comm_func::match(left, right, matches);
  check_vector(matches, std::vector<int>{1, -9, 0}, "match present and missing ids");

  std::vector<double> x{1.0, 2.0};
  std::vector<double> y{2.0, 4.0};
  check_close(comm_func::cor(y, x), 1.0, "cor perfectly correlated pair");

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
  expect_read_error([](FILE* file) { return comm_func::readfloat(file); }, "readfloat");
  expect_read_error([](FILE* file) { return comm_func::readuint32(file); }, "readuint32");
  expect_read_error([](FILE* file) { return comm_func::readuint64(file); }, "readuint64");
  expect_read_error([](FILE* file) { return comm_func::readint(file); }, "readint");

  using OrderedMap = std::map<std::string, int>;
  using UnorderedMap = std::unordered_map<std::string, int>;
  check_map_filter(comm_func::update_map_kp, make_filter_map<OrderedMap>(), OrderedMap{{"b", 1}, {"d", 4}},
                   std::vector<int>{1, 4}, "update_map_kp intersection");
  check_map_filter(comm_func::update_map_rm, make_filter_map<OrderedMap>(), OrderedMap{{"a", 3}, {"c", 2}},
                   std::vector<int>{2, 3}, "update_map_rm difference");
  check_map_filter(comm_func::update_id_map_kp, make_filter_map<UnorderedMap>(), UnorderedMap{{"b", 1}, {"d", 4}},
                   std::vector<int>{1, 4}, "update_id_map_kp intersection");
  check_map_filter(comm_func::update_id_map_rm, make_filter_map<UnorderedMap>(), UnorderedMap{{"a", 3}, {"c", 2}},
                   std::vector<int>{2, 3}, "update_id_map_rm difference");

  check_max_abs_id_overloads({1.0, -7.0, 2.0}, 1, "max_abs_id maximum");
  check_max_abs_id_overloads({7.0, -7.0}, 1, "max_abs_id exact tie picks later index");
  check_max_abs_id_overloads({7.0, 6.9999995}, 1, "max_abs_id within 1e-6 window picks later index");
  check_max_abs_id_overloads({7.0, 7.0 - 1e-6}, 0, "max_abs_id exact 1e-6 boundary keeps earlier index");
}

void test_str_func() {
  std::vector<std::string> fields;
  check(string_utils::split_string("a\r\nb\x7f\xc3\xbf" "c", fields, ", \t\n") == 3, "split control and high bytes");
  check_vector(fields, std::vector<std::string>{"a", "b", "c"}, "split fields");
  check(string_utils::split_string("", fields, ", \t\n") == 0, "split empty input");

  check(string_utils::has_suffix("file.gz", ".gz"), "has_suffix positive");
  check(!string_utils::has_suffix("file.gz", ".gzx"), "has_suffix short input");
  check(!string_utils::has_suffix("file.txt", ".gz"), "has_suffix negative");

  std::vector<std::string> strings{"b", "a", "c", "a"};
  std::vector<std::string> string_result;
  string_utils::set_intersect(strings, {"a", "c", "d"}, string_result);
  check_vector(string_result, std::vector<std::string>{"a", "c", "a"}, "set_intersect preserves left order");
  std::vector<int> numbers{2, 1, 3, 1};
  std::vector<int> int_result;
  string_utils::set_intersect(numbers, {1, 3, 4}, int_result);
  check_vector(int_result, std::vector<int>{1, 3, 1}, "set_intersect int");
  string_utils::set_complement(std::vector<int>{1}, numbers, int_result);
  check_vector(int_result, std::vector<int>{2, 3}, "set_complement int");

  std::string text = "a1";
  string_utils::to_upper(text);
  check(text == "A1", "to_upper string");
  char raw[] = "a1";
  string_utils::to_upper(raw, 2);
  check(std::string(raw) == "A1", "to_upper buffer");
}

void test_stat_func() {
  check(distributions::pchisq(-1, 1) == -9, "pchisq negative input");
  check(distributions::qchisq(-1, 1) == -9, "qchisq negative input");
  check(distributions::qchisq(1, 1) == 0, "qchisq upper boundary");
  check(std::isfinite(distributions::qchisq(1e-170, 1)) && distributions::qchisq(1e-170, 1) > 0, "qchisq tiny lower tail");
  check(std::isfinite(distributions::qchisq(1e-200, 1)) && distributions::qchisq(1e-200, 1) > 0, "qchisq extreme lower tail");

  Eigen::VectorXd zero_lambda = Eigen::VectorXd::Zero(2);
  check_close(distributions::pchisqsum(0, zero_lambda), 2.0, "pchisqsum zero lambda");
  Eigen::VectorXd one_lambda = Eigen::VectorXd::Ones(1);
  check_close(distributions::Brents_Kp_min_x(one_lambda, 10, -1, 1, 1e-8), 1, "Brent no sign change");

  double gamser = 0;
  double gln = 0;
  bool threw = false;
  try {
    distributions::gser(gamser, 1e9, 1e9, gln);
  } catch (const std::runtime_error&) {
    threw = true;
  }
  check(threw, "gser iteration exhaustion");

  threw = false;
  try {
    distributions::gser(gamser, 1, -1, gln);
  } catch (const std::runtime_error&) {
    threw = true;
  }
  check(threw, "gser negative argument");

  threw = false;
  double gammcf = 0;
  try {
    distributions::gcf(gammcf, 1e9, 1e9, gln);
  } catch (const std::runtime_error&) {
    threw = true;
  }
  check(threw, "gcf iteration exhaustion");
}

// Scratch directory holding the temporary files; empty when it could not be created.
std::filesystem::path scratch_dir;

std::filesystem::path mkdtemp_under(const std::filesystem::path& base) {
  std::string pattern = (base / "smr-utility-XXXXXX").string();
  if (mkdtemp(pattern.data()) == nullptr) return {};
  return pattern;
}

// Create a private directory for the temporary files below the system temporary directory, or
// below /tmp when that is unusable, and record a failed check when neither accepts it.
void make_scratch_dir() {
  std::error_code ec;
  std::filesystem::path base = std::filesystem::temp_directory_path(ec);
  if (!ec && !base.empty()) scratch_dir = mkdtemp_under(base);
  if (scratch_dir.empty()) scratch_dir = mkdtemp_under("/tmp");
  if (scratch_dir.empty()) check(false, std::string("mkdtemp scratch directory: ") + std::strerror(errno));
}

void remove_scratch_dir() {
  if (scratch_dir.empty()) return;
  std::error_code ec;
  std::filesystem::remove_all(scratch_dir, ec);
}

std::string scratch_file_path(const std::string& name) {
  if (scratch_dir.empty()) return {};
  return (scratch_dir / name).string();
}


std::string make_temp_file(const std::string& contents, bool empty) {
  std::string pattern = scratch_file_path("smr-utility-XXXXXX");
  if (pattern.empty()) return {};
  int fd = mkstemp(pattern.data());
  check(fd != -1, "mkstemp: errno=" + std::string(std::strerror(errno)));
  if (fd == -1) return {};
  if (!empty && !contents.empty()) {
    ssize_t written = write(fd, contents.data(), contents.size());
    check(written == static_cast<ssize_t>(contents.size()),
          "write temporary file: errno=" + std::string(std::strerror(errno)));
    if (written != static_cast<ssize_t>(contents.size())) {
      close(fd);
      unlink(pattern.c_str());
      return {};
    }
  }
  check(close(fd) == 0, "close temporary file");
  return pattern;
}

void test_mmap() {
  std::string absent_path = scratch_file_path("smr-utility-absent-file");
  if (absent_path.empty()) return;
  MappedFile missing = mmap_file(absent_path.c_str());
  check(!missing.valid(), "mmap missing file");

  std::string invalid_name = make_temp_file("abc", false);
  if (invalid_name.empty()) return;
  MappedFile invalid = mmap_file(invalid_name.c_str());
  check(!invalid.valid(), "mmap invalid file size");
  unlink(invalid_name.c_str());

  std::string empty_name = make_temp_file("", true);
  if (empty_name.empty()) return;
  MappedFile empty = mmap_file(empty_name.c_str());
  check(!empty.valid(), "mmap empty file");
  unlink(empty_name.c_str());

  const float values[] = {1.0f, 2.0f, 3.0f, 4.0f};
  std::string valid_name = make_temp_file(std::string(reinterpret_cast<const char*>(values), sizeof(values)), false);
  if (valid_name.empty()) return;
  MappedFile valid = mmap_file(valid_name.c_str());
  check(valid.valid(), "mmap valid file");
  if (!valid.valid()) return;
  check_close(valid.read_from<float>(0), 1.0, "mmap read_from");
  float copied[4] = {};
  valid.read_array(copied, 0, 4);
  check(std::memcmp(copied, values, sizeof(values)) == 0, "mmap read_array");
  check(valid.size() == sizeof(values), "mmap size");
  valid.unmap();
  check(!valid.valid(), "mmap unmap");
  unlink(valid_name.c_str());
}

#if defined(__linux__)
std::string capture_stderr(const std::function<void()>& action) {
  std::fflush(stderr);
  int pipe_fds[2];
  check(pipe(pipe_fds) == 0, "stderr pipe");
  int saved_stderr = dup(STDERR_FILENO);
  check(saved_stderr != -1, "stderr dup");
  dup2(pipe_fds[1], STDERR_FILENO);
  close(pipe_fds[1]);

  action();

  std::fflush(stderr);
  dup2(saved_stderr, STDERR_FILENO);
  close(saved_stderr);

  std::string output;
  char buffer[512];
  ssize_t count = 0;
  while ((count = read(pipe_fds[0], buffer, sizeof(buffer))) > 0) {
    output.append(buffer, static_cast<std::size_t>(count));
  }
  close(pipe_fds[0]);
  return output;
}

long count_open_fds() {
  DIR* dir = opendir("/proc/self/fd");
  if (dir == nullptr) return -1;
  long count = 0;
  while (dirent* entry = readdir(dir)) {
    if (std::strcmp(entry->d_name, ".") != 0 && std::strcmp(entry->d_name, "..") != 0) ++count;
  }
  closedir(dir);
  return count;
}

void test_mmap_fstat_failure() {
  const float values[] = {1.0f, 2.0f};
  std::string file_name = make_temp_file(std::string(reinterpret_cast<const char*>(values), sizeof(values)), false);
  if (file_name.empty()) return;
  const long fds_before = count_open_fds();

  fail_next_fstat = true;
  MappedFile failed{};
  std::string diagnostic = capture_stderr([&]() { failed = mmap_file(file_name.c_str()); });
  fail_next_fstat = false;

  check(!failed.valid(), "fstat failure leaves mapping invalid");
  check(diagnostic.find("failed to get file size, path=" + file_name) == 0,
        "fstat failure diagnostic prefix: " + diagnostic);
  check(diagnostic.find("err=" + std::string(std::strerror(EIO))) != std::string::npos,
        "fstat failure diagnostic errno: " + diagnostic);
  check(diagnostic.find("not a multiple") == std::string::npos, "fstat failure skips size check");
  if (fds_before >= 0) {
    check(count_open_fds() == fds_before, "fstat failure closes opened fd");
  }

  MappedFile retry = mmap_file(file_name.c_str());
  check(retry.valid(), "mmap succeeds after fstat failure flag reset");
  retry.unmap();
  unlink(file_name.c_str());
}
#endif

void test_binfo_is_x() {
  smr::BedData bdata{};
  bdata.autosome_num_ = 22;
  check(!bdata.is_x(0), "is_x zero false");
  check(!bdata.is_x(1), "is_x chr1 false");
  check(!bdata.is_x(22), "is_x chr22 false");
  check(bdata.is_x(23), "is_x chrX (23) true");
  check(!bdata.is_x(24), "is_x chrY (24) false");
  bdata.autosome_num_ = 19;
  check(bdata.is_x(20), "is_x uses configured autosome count");
}

void check_formatted_seconds(const std::string& formatted, const std::string& expected_hm_prefix,
                             double expected_seconds, const std::string& label) {
  bool shape_ok = formatted.rfind(expected_hm_prefix, 0) == 0 && formatted.back() == 's' &&
                  formatted.size() >= expected_hm_prefix.size() + 6 && formatted.size() <= expected_hm_prefix.size() + 7;
  check(shape_ok, label + " shape: " + formatted);
  if (shape_ok) {
    std::size_t sec_pos = formatted.rfind(':');
    double seconds_value = std::stod(formatted.substr(sec_pos + 1));
    check(seconds_value >= expected_seconds && seconds_value < expected_seconds + 0.2,
          label + " seconds value: " + formatted);
  }
}

void test_timer() {
  using Clock = std::chrono::high_resolution_clock;
  PerfTimer timer("utility");
  timer.elapsed("first");
  timer.elapsed("second");
  timer.stop();
  timer.stop();
  check(timer.stopped_, "timer stopped flag after stop");
  check(get_memory_usage() > 0, "memory usage");

  // Sub-second branch keeps the plain millisecond format.
  std::string ms_str = timer.elapsed_to(Clock::now() - std::chrono::milliseconds(125)).first;
  check(ms_str.size() > 3 && ms_str.compare(ms_str.size() - 2, 2, "ms") == 0 && ms_str.find(':') == std::string::npos,
        "sub-second ms format: " + ms_str);

  // Seconds branch: 1s <= duration < 60s formats as 00:00:SS.mmm.
  auto call_start = Clock::now();
  auto seconds_result = timer.elapsed_to(call_start - std::chrono::milliseconds(2500));
  check_formatted_seconds(seconds_result.first, "00:00:", 2.5, "seconds branch");
  check(seconds_result.second >= call_start && seconds_result.second <= Clock::now(),
        "elapsed_to returns capture end_time");

  // Minutes branch: 60s <= duration < 3600s formats as 00:MM:SS.mmm.
  check_formatted_seconds(timer.elapsed_to(Clock::now() - std::chrono::milliseconds(245250)).first, "00:04:", 5.25,
                          "minutes branch");
  check_formatted_seconds(timer.elapsed_to(Clock::now() - std::chrono::milliseconds(60010)).first, "00:01:", 0.01,
                          "60-second lower boundary");
  check_formatted_seconds(timer.elapsed_to(Clock::now() - std::chrono::milliseconds(3599500)).first, "00:59:", 59.5,
                          "59-minute upper boundary");

  // Hours branch: duration >= 3600s formats as HH:MM:SS.mmm with wrapped minutes.
  check_formatted_seconds(timer.elapsed_to(Clock::now() - std::chrono::milliseconds(3600000)).first, "01:00:", 0.0,
                          "one hour boundary");
  check_formatted_seconds(timer.elapsed_to(Clock::now() - std::chrono::milliseconds(2 * 3600000 + 3 * 60000 + 4500)).first,
                          "02:03:", 4.5, "hours branch");
  check_formatted_seconds(
      timer.elapsed_to(Clock::now() - std::chrono::milliseconds(25 * 3600000 + 65 * 60000 + 61000)).first, "26:06:",
      1.0, "multi-day hours branch wraps minutes");

  // elapsed() on an old elapsed_time_ advances elapsed_time_ without stopping the timer.
  PerfTimer live_timer("live");
  live_timer.elapsed_time_ = Clock::now() - std::chrono::minutes(2);
  auto previous_elapsed_time = live_timer.elapsed_time_;
  live_timer.elapsed("two minutes");
  check(!live_timer.stopped_, "elapsed() does not set stopped flag");
  check(live_timer.elapsed_time_ > previous_elapsed_time, "elapsed() advances elapsed_time_");

  live_timer.stop();
  check(live_timer.stopped_, "live timer stop sets stopped flag");
  auto stopped_elapsed_time = live_timer.elapsed_time_;
  live_timer.elapsed("after stop");
  live_timer.stop();
  check(live_timer.elapsed_time_ == stopped_elapsed_time, "stopped timer ignores elapsed() and repeated stop()");
}

}  // namespace

#if defined(__linux__)
extern "C" int fstat(int fd, struct stat* buf) {
  if (fail_next_fstat) {
    errno = EIO;
    return -1;
  }
  return static_cast<int>(syscall(SYS_fstat, fd, buf));
}
#endif

int main() {
  make_scratch_dir();
  test_comm_func();
  test_str_func();
  test_stat_func();
  test_mmap();
#if defined(__linux__)
  test_mmap_fstat_failure();
#endif
  test_binfo_is_x();
  test_timer();
  remove_scratch_dir();
  if (failures != 0) {
    std::cerr << failures << " utility checks failed\n";
    return 1;
  }
  std::cout << "All utility checks passed\n";
  return 0;
}
