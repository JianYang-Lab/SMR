#include "SMR_data.hpp"
#include "analysis/analysis_options.hpp"
#include "analysis/heidi/heidi_test.hpp"
#include "analysis/heidi/ld_covariance.hpp"
#include "analysis/multi_smr.h"
#include "analysis/smr/smr_analysis.hpp"
#include "analysis/smr/smr_workspace.hpp"
#include "data/besd/import.h"
#include "data/besd/transform.h"
#include "data/genotype/bed_file.hpp"
#include "data/genotype/ld_matrix.hpp"
#include "data/summary/epi_esi_reader.hpp"
#include "data/summary/gwas_reader.hpp"
#include "infra/runtime_context.hpp"
#include "reporting/smr_report.hpp"

#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <functional>
#include <iostream>
#include <map>
#include <stdexcept>
#include <string>
#include <system_error>
#include <unordered_map>
#include <vector>

#if defined(__linux__)
#include <unistd.h>
#endif

FILE* techeQTLfile = nullptr;

namespace smr {
bool freq_ck_fail(double bfrq, double gfrq, double efrq, double freqthresh);
void allele_check(EqtlData* etrait, EqtlData* esdata);
long fill_trans_smr_wk(BedData* bdata, GwasData* gdata, EqtlData* esdata, SmrWorkspace* smrwk, std::vector<int>& topTransRowid,
                       std::vector<int>& topTransBP, std::vector<int>& topTransChr, const char* refSNP, int cis_itvl,
                       int trans_itvl, bool heidioffFlag, int tridx);
long fill_trans_smr_wk(LdData* ldinfo, GwasData* gdata, EqtlData* esdata, SmrWorkspace* smrwk,
                       std::vector<int>& topTransRowid, std::vector<int>& topTransBP, std::vector<int>& topTransChr,
                       const char* refSNP, int cis_itvl, int trans_itvl, bool heidioffFlag, int tridx);
}

namespace {

constexpr double kTol = 1e-9;

bool check_bool(const std::string& name, bool actual, bool expected) {
  if (actual == expected) return true;
  std::cerr << name << ": got " << (actual ? "true" : "false") << ", expected "
            << (expected ? "true" : "false") << '\n';
  return false;
}

bool check_int(const std::string& name, long actual, long expected) {
  if (actual == expected) return true;
  std::cerr << name << ": got " << actual << ", expected " << expected << '\n';
  return false;
}

bool check_double(const std::string& name, double actual, double expected) {
  if (std::fabs(actual - expected) <= kTol) return true;
  std::cerr << name << ": got " << actual << ", expected " << expected << '\n';
  return false;
}

bool check_double_tol(const std::string& name, double actual, double expected, double tol) {
  if (std::fabs(actual - expected) <= tol) return true;
  std::cerr << name << ": got " << actual << ", expected " << expected << '\n';
  return false;
}

bool check_matrix_tol(const std::string& name, const Eigen::MatrixXd& actual,
                      const std::vector<std::vector<double>>& expected, double tol) {
  if (actual.rows() != static_cast<Eigen::Index>(expected.size()) ||
      actual.cols() != static_cast<Eigen::Index>(expected.size())) {
    std::cerr << name << ": shape " << actual.rows() << "x" << actual.cols() << ", expected "
              << expected.size() << "x" << expected.size() << '\n';
    return false;
  }
  for (std::size_t i = 0; i < expected.size(); ++i) {
    for (std::size_t j = 0; j < expected.size(); ++j) {
      if (std::fabs(actual(static_cast<Eigen::Index>(i), static_cast<Eigen::Index>(j)) - expected[i][j]) <= tol)
        continue;
      std::cerr << name << "(" << i << "," << j << "): got "
                << actual(static_cast<Eigen::Index>(i), static_cast<Eigen::Index>(j)) << ", expected "
                << expected[i][j] << '\n';
      return false;
    }
  }
  return true;
}

bool check_matrix_identical(const std::string& name, const Eigen::MatrixXd& actual, const Eigen::MatrixXd& expected) {
  if (actual.rows() != expected.rows() || actual.cols() != expected.cols()) {
    std::cerr << name << ": shape differs\n";
    return false;
  }
  for (Eigen::Index i = 0; i < actual.rows(); ++i) {
    for (Eigen::Index j = 0; j < actual.cols(); ++j) {
      if (actual(i, j) == expected(i, j)) continue;
      std::cerr << name << "(" << i << "," << j << "): got " << actual(i, j) << ", expected " << expected(i, j)
                << '\n';
      return false;
    }
  }
  return true;
}

template <typename T>
bool check_vector(const std::string& name, const std::vector<T>& actual, const std::vector<T>& expected) {
  if (actual == expected) return true;
  std::cerr << name << ": mismatch; got [";
  for (std::size_t i = 0; i < actual.size(); ++i) std::cerr << (i == 0 ? "" : ", ") << actual[i];
  std::cerr << "], expected [";
  for (std::size_t i = 0; i < expected.size(); ++i) std::cerr << (i == 0 ? "" : ", ") << expected[i];
  std::cerr << "]\n";
  return false;
}

template <typename T>
bool check_double_vector(const std::string& name, const std::vector<T>& actual,
                         const std::vector<double>& expected) {
  if (actual.size() != expected.size()) {
    std::cerr << name << ": size " << actual.size() << ", expected " << expected.size() << '\n';
    return false;
  }
  for (std::size_t i = 0; i < actual.size(); ++i) {
    if (std::fabs(static_cast<double>(actual[i]) - expected[i]) <= kTol) continue;
    std::cerr << name << "[" << i << "]: got " << actual[i] << ", expected " << expected[i] << '\n';
    return false;
  }
  return true;
}

template <typename Map>
bool check_map_keys(const std::string& name, const Map& actual, const std::vector<std::string>& expected) {
  if (actual.size() != expected.size()) {
    std::cerr << name << ": size " << actual.size() << ", expected " << expected.size() << '\n';
    return false;
  }
  for (const auto& key : expected) {
    if (actual.find(key) != actual.end()) continue;
    std::cerr << name << ": missing key " << key << '\n';
    return false;
  }
  return true;
}

struct SmrExpected {
  int cur_id_;
  double bxz_;
  double sexz_;
  double zxz_;
  double byz_;
  double seyz_;
  double pyz_;
  double freq_;
  int bp_;
  int chrom_;
  std::string rs_;
  std::string allele1_;
  std::string allele2_;
};

bool check_smr_wk(const std::string& name, const smr::SmrWorkspace& wk, const std::vector<SmrExpected>& expected) {
  bool ok = true;
  std::vector<std::uint32_t> cur_id;
  std::vector<double> bxz, sexz, zxz, byz, seyz, pyz, freq;
  std::vector<int> bp, chrom;
  std::vector<std::string> rs, allele1, allele2;
  for (const auto& snp : expected) {
    cur_id.push_back(static_cast<std::uint32_t>(snp.cur_id_));
    bxz.push_back(snp.bxz_);
    sexz.push_back(snp.sexz_);
    zxz.push_back(snp.zxz_);
    byz.push_back(snp.byz_);
    seyz.push_back(snp.seyz_);
    pyz.push_back(snp.pyz_);
    freq.push_back(snp.freq_);
    bp.push_back(snp.bp_);
    chrom.push_back(snp.chrom_);
    rs.push_back(snp.rs_);
    allele1.push_back(snp.allele1_);
    allele2.push_back(snp.allele2_);
  }
  ok &= check_vector(name + " curId", wk.cur_id_, cur_id);
  ok &= check_double_vector(name + " bxz", wk.bxz_, bxz);
  ok &= check_double_vector(name + " sexz", wk.sexz_, sexz);
  ok &= check_double_vector(name + " zxz", wk.zxz_, zxz);
  ok &= check_double_vector(name + " byz", wk.byz_, byz);
  ok &= check_double_vector(name + " seyz", wk.seyz_, seyz);
  ok &= check_double_vector(name + " pyz", wk.pyz_, pyz);
  ok &= check_double_vector(name + " freq", wk.freq_, freq);
  ok &= check_vector(name + " bpsnp", wk.bpsnp_, bp);
  ok &= check_vector(name + " snpchrom", wk.snpchrom_, chrom);
  ok &= check_vector(name + " rs", wk.rs_, rs);
  ok &= check_vector(name + " allele1", wk.allele1_, allele1);
  ok &= check_vector(name + " allele2", wk.allele2_, allele2);
  return ok;
}

void set_eqtl_snp_geometry(smr::EqtlData& esdata) {
  esdata.snp_num_ = 8;
  esdata.prob_num_ = 1;
  esdata.esi_chr_ = {1, 1, 1, 1, 1, 1, 2, 2};
  esdata.esi_bp_ = {1000, 1200, 1300, 1500, 1800, 2100, 1300, 1500};
  esdata.esi_rs_ = {"rs0", "rs1", "rs2", "rs3", "rs4", "rs5", "rs6", "rs7"};
  esdata.esi_gd_ = {0, 1, 2, 3, 4, 5, 6, 7};
  esdata.esi_allele1_ = {"A", "A", "A", "A", "A", "A", "C", "C"};
  esdata.esi_allele2_ = {"G", "G", "G", "G", "G", "G", "T", "T"};
  esdata.esi_freq_ = {0.125, 0.25, 0.4375, 0.5, 0.625, 0.75, 0.875, 0.0625};
  esdata.esi_include_ = {0, 1, 2, 3, 4, 5, 6, 7};
  for (int i = 0; i < 8; ++i) esdata.snp_name_map_.emplace(esdata.esi_rs_[i], i);
  esdata.epi_chr_ = {1};
  esdata.epi_bp_ = {1500};
  esdata.epi_prb_id_ = {"probe0"};
  esdata.epi_gene_ = {"gene0"};
  esdata.epi_orien_ = {'+'};
  esdata.include_ = {0};
}

smr::EqtlData make_dense_fill_eqtl() {
  smr::EqtlData esdata;
  set_eqtl_snp_geometry(esdata);
  esdata.bxz_ = {{0.5, 0.25, 1.0, 0.75, 1.25, 0.125, 0.5, 0.5}};
  esdata.sexz_ = {{0.25, 0.125, -9.0, 0.25, 0.125, 0.0625, 0.125, 0.125}};
  esdata.esi_position_sorted_ = true;
  return esdata;
}

smr::EqtlData make_sparse_fill_eqtl() {
  smr::EqtlData esdata;
  set_eqtl_snp_geometry(esdata);
  esdata.rowid_ = {4, 2, 1, 5, 3, 0, 7, 6};
  esdata.cols_ = {0, 8};
  esdata.val_ = {0.5,  0.25, 0.75, 1.0,  1.5,  0.125, 0.375, 0.625, 0.125, 0.0625,
                 0.25, 0.5,  0.5,  0.0625, 0.125, 0.25};
  esdata.esi_position_sorted_ = false;
  return esdata;
}

smr::GwasData make_fill_gwas() {
  smr::GwasData gdata;
  gdata.snp_num_ = 8;
  gdata.snp_name_ = {"rs0", "rs1", "rs2", "rs3", "rs4", "rs5", "rs6", "rs7"};
  gdata.snp_bp_ = {1000, 1200, 1300, 1500, 1800, 2100, 1300, 1500};
  gdata.allele_1_.assign(8, "A");
  gdata.allele_2_.assign(8, "G");
  gdata.freq_.assign(8, 0.5);
  gdata.byz_ = {1.5, 2.5, 3.5, 4.5, 5.5, 6.5, 7.5, 8.5};
  gdata.seyz_ = {0.5, 0.25, 0.75, 0.125, -9.0, 0.375, 0.625, 0.875};
  gdata.pvalue_ = {0.0625, 0.125, 0.1875, 0.25, 0.3125, 0.375, 0.4375, 0.5};
  gdata.include_ = {0, 1, 2, 3, 4, 5, 6, 7};
  for (int i = 0; i < 8; ++i) gdata.snp_name_map_.emplace(gdata.snp_name_[i], i);
  return gdata;
}

smr::BedData make_fill_binfo() {
  smr::BedData bdata;
  bdata.snp_num_ = 8;
  bdata.snp_name_ = {"rs0", "rs1", "rs2", "rs3", "rs4", "rs5", "rs6", "rs7"};
  for (int i = 0; i < 8; ++i) bdata.snp_name_map_.emplace(bdata.snp_name_[i], i);
  bdata.include_ = {4, 7, 2, 5, 0, 3, 6, 1};
  bdata.mu_ = {0.25, 0.5, 0.75, 1.0, 1.25, 1.5, 1.75, 2.0};
  bdata.allele1_.assign(8, "A");
  bdata.allele2_.assign(8, "G");
  bdata.ref_a_.assign(8, "A");
  bdata.other_a_.assign(8, "G");
  return bdata;
}

smr::LdData make_fill_ldinfo() {
  smr::LdData ldinfo;
  ldinfo.snp_num_ = 8;
  ldinfo.esi_include_ = {2, 5, 0, 7, 1, 4, 6, 3};
  ldinfo.esi_freq_ = {0.9375, 0.8125, 0.6875, 0.5625, 0.4375, 0.3125, 0.1875, 0.0625};
  ldinfo.esi_rs_ = {"rs0", "rs1", "rs2", "rs3", "rs4", "rs5", "rs6", "rs7"};
  ldinfo.esi_allele1_.assign(8, "A");
  ldinfo.esi_allele2_.assign(8, "G");
  ldinfo.esi_chr_ = {1, 1, 1, 1, 1, 1, 2, 2};
  ldinfo.esi_bp_ = {1000, 1200, 1300, 1500, 1800, 2100, 1300, 1500};
  ldinfo.esi_gd_.assign(8, 0);
  for (int i = 0; i < 8; ++i) ldinfo.snp_name_map_.emplace(ldinfo.esi_rs_[i], i);
  return ldinfo;
}

FILE* make_bld_fixture(int indicator, const std::vector<std::uint64_t>& cols,
                       const std::vector<float>& values) {
  FILE* fp = std::tmpfile();
  if (fp == nullptr) throw std::runtime_error("tmpfile failed");
  int header[16];
  for (int i = 0; i < 16; ++i) header[i] = -9;
  header[0] = indicator;
  std::fwrite(header, sizeof(int), 16, fp);
  const std::uint64_t valnum = values.size();
  std::fwrite(&valnum, sizeof(valnum), 1, fp);
  std::fwrite(cols.data(), sizeof(std::uint64_t), cols.size(), fp);
  if (!values.empty()) std::fwrite(values.data(), sizeof(float), values.size(), fp);
  std::fflush(fp);
  std::rewind(fp);
  return fp;
}

class NamedBldIoFixture {
 public:
  explicit NamedBldIoFixture(const std::vector<std::uint64_t>& cols) : cols_(cols) {
    const auto unique = std::chrono::high_resolution_clock::now().time_since_epoch().count();
    root_ = std::filesystem::temp_directory_path() / ("smr_numeric_bld_io_" + std::to_string(unique));
    if (!std::filesystem::create_directory(root_)) throw std::runtime_error("failed to create named BLD directory");
    ldinfo.snp_num_ = 4;
    ldinfo.esi_include_ = {2, 0, 3, 1};
    ldinfo.esi_gd_ = {10, 10, 20, 20};
    ldinfo.cols_ = cols_;
  }

  ~NamedBldIoFixture() {
    if (file_ != nullptr) std::fclose(file_);
    if (ldinfo.bld_mapped_.valid()) ldinfo.bld_mapped_.unmap();
    std::error_code error;
    std::filesystem::remove_all(root_, error);
  }

  NamedBldIoFixture(const NamedBldIoFixture&) = delete;
  NamedBldIoFixture& operator=(const NamedBldIoFixture&) = delete;

  void write_inputs(int indicator, const std::vector<float>& values) {
    write_bld_bytes(full_path(indicator), indicator, values, full_size());
    write_bld_bytes(partial_path(indicator), indicator, values, data_offset() + sizeof(float));
    if (indicator == 0) write_bld_bytes(short_path(), indicator, values, 2 * sizeof(int));
  }

  void use_full_file(int indicator) {
    unmap();
    if (file_ != nullptr) std::fclose(file_);
    file_ = std::fopen(full_path(indicator).c_str(), "rb");
    if (file_ == nullptr) throw std::runtime_error("failed to open full BLD fixture");
  }

  void map_full(int indicator) { map_path(full_path(indicator)); }
  void map_partial(int indicator) { map_path(partial_path(indicator)); }
  void map_short() { map_path(short_path()); }

  void unmap() {
    if (ldinfo.bld_mapped_.valid()) ldinfo.bld_mapped_.unmap();
  }

  smr::LdData ldinfo;
  FILE* file_ = nullptr;

 private:
  std::filesystem::path full_path(int indicator) const {
    return root_ / (indicator == 0 ? "full_r.bld" : "full_r2.bld");
  }
  std::filesystem::path partial_path(int indicator) const {
    return root_ / (indicator == 0 ? "partial_r.bld" : "partial_r2.bld");
  }
  std::filesystem::path short_path() const { return root_ / "short.bld"; }
  std::size_t data_offset() const {
    return 16 * sizeof(int) + sizeof(std::uint64_t) + cols_.size() * sizeof(std::uint64_t);
  }
  std::size_t full_size() const { return data_offset() + 6 * sizeof(float); }

  void map_path(const std::filesystem::path& path) {
    unmap();
    const std::string filename = path.string();
    ldinfo.bld_mapped_ = mmap_file(filename.c_str());
    if (!ldinfo.bld_mapped_.valid()) throw std::runtime_error("failed to map named BLD fixture");
  }

  void write_bld_bytes(const std::filesystem::path& path, int indicator, const std::vector<float>& values,
                       std::size_t byte_count) const {
    int header[16];
    for (int& field : header) field = -9;
    header[0] = indicator;
    const std::uint64_t value_count = values.size();
    std::vector<std::uint8_t> bytes(full_size(), 0);
    std::memcpy(bytes.data(), header, sizeof(header));
    std::memcpy(bytes.data() + sizeof(header), &value_count, sizeof(value_count));
    std::memcpy(bytes.data() + sizeof(header) + sizeof(value_count), cols_.data(), cols_.size() * sizeof(std::uint64_t));
    std::memcpy(bytes.data() + data_offset(), values.data(), values.size() * sizeof(float));
    if (byte_count > bytes.size()) throw std::runtime_error("invalid BLD fixture truncation");
    std::ofstream output(path, std::ios::binary | std::ios::trunc);
    output.write(reinterpret_cast<const char*>(bytes.data()), static_cast<std::streamsize>(byte_count));
    output.close();
    if (!output) throw std::runtime_error("failed to write named BLD fixture");
  }

  std::filesystem::path root_;
  std::vector<std::uint64_t> cols_;
};

smr::LdData make_bld_ldinfo() {
  smr::LdData ldinfo;
  ldinfo.snp_num_ = 4;
  ldinfo.esi_chr_ = {1, 1, 1, 1};
  ldinfo.esi_bp_ = {1000, 2000, 3000, 4000};
  ldinfo.esi_rs_ = {"rs0", "rs1", "rs2", "rs3"};
  ldinfo.esi_allele1_.assign(4, "A");
  ldinfo.esi_allele2_.assign(4, "G");
  ldinfo.esi_gd_.assign(4, 0);
  ldinfo.esi_freq_ = {0.125, 0.25, 0.375, 0.5};
  ldinfo.esi_include_ = {0, 1, 2, 3};
  ldinfo.cols_ = {0, 3, 5, 6, 6};
  return ldinfo;
}

smr::SmrWorkspace make_heidi_work() {
  smr::SmrWorkspace wk;
  wk.cur_chr_ = 1;
  wk.cur_prbidx_ = 0;
  wk.bxz_ = {8.0, 5.0, 6.0, 3.5};
  wk.sexz_ = {1.0, 1.0, 1.0, 1.0};
  wk.zxz_ = {8.0, 5.0, 6.0, 3.5};
  wk.byz_ = {10.0, 8.0, 9.0, 5.0};
  wk.seyz_ = {1.0, 0.75, 0.85, 0.5};
  wk.pyz_ = {0.0625, 0.125, 0.1875, 0.25};
  wk.freq_ = {0.5, 0.4, 0.3, 0.2};
  wk.cur_id_ = {0, 1, 2, 3};
  wk.bpsnp_ = {1000, 2000, 3000, 4000};
  wk.snpchrom_ = {1, 1, 1, 1};
  wk.rs_ = {"rs0", "rs1", "rs2", "rs3"};
  wk.allele1_.assign(4, "A");
  wk.allele2_.assign(4, "G");
  return wk;
}

smr::BedData make_binfo_from_dosages(const std::vector<std::vector<int>>& snps) {
  smr::BedData bdata;
  bdata.snp_num_ = static_cast<int>(snps.size());
  bdata.snp_name_ = {"rs0", "rs1", "rs2", "rs3"};
  for (int i = 0; i < bdata.snp_num_; ++i) bdata.snp_name_map_.emplace(bdata.snp_name_[i], i);
  bdata.include_ = {0, 1, 2, 3};
  bdata.mu_.assign(4, 1.0);
  bdata.allele1_.assign(4, "A");
  bdata.allele2_.assign(4, "G");
  bdata.ref_a_.assign(4, "A");
  bdata.other_a_.assign(4, "G");
  const int n_indi = static_cast<int>(snps[0].size());
  bdata.keep_.resize(n_indi);
  for (int i = 0; i < n_indi; ++i) bdata.keep_[i] = i;
  bdata.snp_1_.resize(snps.size());
  bdata.snp_2_.resize(snps.size());
  for (std::size_t k = 0; k < snps.size(); ++k) {
    bdata.snp_1_[k].resize(n_indi);
    bdata.snp_2_[k].resize(n_indi);
    for (int i = 0; i < n_indi; ++i) {
      const int dosage = snps[k][i];
      bdata.snp_1_[k][i] = (dosage == 2);
      bdata.snp_2_[k][i] = (dosage == 1 || dosage == 2);
    }
  }
  return bdata;
}

smr::info4trans make_trans_snp(const char* rs, const char* a1, const char* a2, int chr, int bp, float beta,
                                   float se) {
  smr::info4trans snp{};
  snp.snprs_ = const_cast<char*>(rs);
  snp.a1_ = const_cast<char*>(a1);
  snp.a2_ = const_cast<char*>(a2);
  snp.snpchr_ = chr;
  snp.bp_ = bp;
  snp.beta_ = beta;
  snp.se_ = se;
  return snp;
}

#if defined(__linux__)
std::string capture_stdout(const std::function<void()>& action) {
  std::fflush(stdout);
  int pipe_fds[2];
  if (pipe(pipe_fds) != 0) throw std::runtime_error("stdout pipe failed");
  const int saved_stdout = dup(STDOUT_FILENO);
  if (saved_stdout == -1) {
    close(pipe_fds[0]);
    close(pipe_fds[1]);
    throw std::runtime_error("stdout dup failed");
  }
  if (dup2(pipe_fds[1], STDOUT_FILENO) == -1) {
    close(saved_stdout);
    close(pipe_fds[0]);
    close(pipe_fds[1]);
    throw std::runtime_error("stdout dup2 failed");
  }
  close(pipe_fds[1]);
  action();
  std::fflush(stdout);
  dup2(saved_stdout, STDOUT_FILENO);
  close(saved_stdout);

  std::string output;
  char buffer[512];
  ssize_t count = 0;
  while ((count = read(pipe_fds[0], buffer, sizeof(buffer))) > 0) {
    output.append(buffer, static_cast<std::size_t>(count));
  }
  close(pipe_fds[0]);
  return output;
}
#else
std::string capture_stdout(const std::function<void()>& action) {
  action();
  return {};
}
#endif

std::vector<SmrExpected> dense_bounds_expected(double freq1, double freq3, double freq4) {
  return {
      {1, 0.25, 0.125, 2.0, 2.5, 0.25, 0.125, freq1, 1200, 1, "rs1", "A", "G"},
      {3, 0.75, 0.25, 3.0, 4.5, 0.125, 0.25, freq3, 1500, 1, "rs3", "A", "G"},
      {4, 1.25, 0.125, 10.0, 5.5, -9.0, 0.3125, freq4, 1800, 1, "rs4", "A", "G"},
  };
}

std::vector<SmrExpected> dense_cis_expected(double freq1, double freq3) {
  return {
      {1, 0.25, 0.125, 2.0, 2.5, 0.25, 0.125, freq1, 1200, 1, "rs1", "A", "G"},
      {3, 0.75, 0.25, 3.0, 4.5, 0.125, 0.25, freq3, 1500, 1, "rs3", "A", "G"},
  };
}

std::vector<SmrExpected> sparse_bounds_expected(double freq4, double freq2, double freq1, double freq3) {
  return {
      {4, 0.5, 0.125, 4.0, 5.5, -9.0, 0.3125, freq4, 1800, 1, "rs4", "A", "G"},
      {2, 0.25, 0.0625, 4.0, 3.5, 0.75, 0.1875, freq2, 1300, 1, "rs2", "A", "G"},
      {1, 0.75, 0.25, 3.0, 2.5, 0.25, 0.125, freq1, 1200, 1, "rs1", "A", "G"},
      {3, 1.5, 0.5, 3.0, 4.5, 0.125, 0.25, freq3, 1500, 1, "rs3", "A", "G"},
  };
}

std::vector<SmrExpected> sparse_cis_expected(double freq2, double freq1, double freq3) {
  return {
      {2, 0.25, 0.0625, 4.0, 3.5, 0.75, 0.1875, freq2, 1300, 1, "rs2", "A", "G"},
      {1, 0.75, 0.25, 3.0, 2.5, 0.25, 0.125, freq1, 1200, 1, "rs1", "A", "G"},
      {3, 1.5, 0.5, 3.0, 4.5, 0.125, 0.25, freq3, 1500, 1, "rs3", "A", "G"},
  };
}

bool test_freq_ck_fail() {
  struct Case {
    const char* name_;
    double bfrq_;
    double gfrq_;
    double efrq_;
    double thresh_;
    bool expected_;
  };
  const Case cases[] = {
      {"all equal", 0.25, 0.25, 0.25, 0.125, false},
      {"all pair boundary", 0.25, 0.125, 0.25, 0.125, false},
      {"all pair boundary 2", 0.25, 0.375, 0.25, 0.125, false},
      {"all pair b-g fail", 0.25, 0.5, 0.25, 0.125, true},
      {"all pair b-e fail", 0.25, 0.25, 0.5, 0.125, true},
      {"all pair g-e fail", 0.125, 0.25, 0.5, 0.125, true},
      {"b missing g-e fail", -9.0, 0.25, 0.5, 0.125, true},
      {"b missing g-e boundary", -9.0, 0.25, 0.375, 0.125, false},
      {"b and e missing", -9.0, 0.25, -9.0, 0.125, false},
      {"g missing b-e fail", 0.5, -9.0, 0.25, 0.125, true},
      {"g missing b-e boundary", 0.375, -9.0, 0.25, 0.125, false},
      {"g and e missing", 0.5, -9.0, -9.0, 0.125, false},
      {"e missing b-g fail", 0.5, 0.25, -9.0, 0.125, true},
      {"e missing b-g boundary", 0.375, 0.25, -9.0, 0.125, false},
      {"e missing equal", 0.5, 0.5, -9.0, 0.125, false},
      {"zero e frequency", 0.5, 0.25, 0.0, 0.125, false},
      {"all missing", -9.0, -9.0, -9.0, 0.125, false},
      {"zero e with missing b", 0.25, -9.0, 0.0, 0.125, false},
  };
  bool ok = true;
  for (const auto& c : cases) {
    ok &= check_bool(std::string("freq_ck_fail ") + c.name_,
                     smr::freq_ck_fail(c.bfrq_, c.gfrq_, c.efrq_, c.thresh_), c.expected_);
  }
  return ok;
}

bool test_get_square_idxes() {
  bool ok = true;
  Eigen::VectorXd zsxz(9);
  zsxz << 0.0, 0.5, 1.0, -1.0, 1.0000002, 1.000002, -1.001, 2.0, -1.002;
  std::vector<int> sn_ids = {7, 9};
  smr::get_square_idxes(sn_ids, zsxz, 1.0);
  ok &= check_vector("get_square_idxes append", sn_ids, std::vector<int>{7, 9, 5, 6, 7, 8});
  return ok;
}

bool test_rm_cor_sbat() {
  bool ok = true;

  Eigen::MatrixXd no_edges = Eigen::MatrixXd::Zero(3, 3);
  no_edges(1, 0) = 0.8;
  no_edges(2, 1) = -0.5;
  std::vector<int> removed = {4};
  smr::rm_cor_sbat(no_edges, 0.8, 3, removed);
  ok &= check_vector("rm_cor_sbat no edges leaves output", removed, std::vector<int>{4});

  Eigen::MatrixXd chain = Eigen::MatrixXd::Zero(4, 4);
  chain(1, 0) = 0.9;
  chain(2, 1) = -0.85;
  chain(2, 0) = 0.1;
  chain(3, 2) = 0.8;
  removed = {99};
  smr::rm_cor_sbat(chain, 0.8, 4, removed);
  ok &= check_vector("rm_cor_sbat chain", removed, std::vector<int>{1});

  Eigen::MatrixXd triangle = Eigen::MatrixXd::Zero(4, 4);
  triangle(1, 0) = 0.9;
  triangle(2, 0) = -0.9;
  triangle(2, 1) = 0.9;
  removed = {};
  smr::rm_cor_sbat(triangle, 0.8, 4, removed);
  ok &= check_vector("rm_cor_sbat triangle tie", removed, std::vector<int>{0, 1});

  Eigen::MatrixXd star = Eigen::MatrixXd::Zero(4, 4);
  star(3, 0) = 0.9;
  star(3, 1) = -0.9;
  star(3, 2) = 0.9;
  star(1, 0) = 0.1;
  removed = {};
  smr::rm_cor_sbat(star, 0.8, 4, removed);
  ok &= check_vector("rm_cor_sbat star", removed, std::vector<int>{3});
  return ok;
}

bool test_update_ge_indx() {
  bool ok = true;

  smr::BedData bdata;
  smr::GwasData gdata;
  smr::EqtlData esdata;
  bdata.include_ = {3, 1, 5};
  gdata.include_ = {10, 11, 12, 13, 14, 15, 16};
  esdata.esi_include_ = {20, 21, 22, 23, 24, 25, 26};
  smr::update_geIndx(&bdata, &gdata, &esdata);
  ok &= check_vector("update_geIndx BedData/gwas gdata", gdata.include_, std::vector<int>{13, 11, 15});
  ok &= check_vector("update_geIndx BedData/gwas esdata", esdata.esi_include_, std::vector<int>{23, 21, 25});

  smr::EqtlData etrait;
  bdata.include_ = {2, 0, 1};
  etrait.esi_include_ = {100, 101, 102};
  esdata.esi_include_ = {200, 201, 202};
  smr::update_geIndx(&bdata, &etrait, &esdata);
  ok &= check_vector("update_geIndx BedData/eqtl etrait", etrait.esi_include_, std::vector<int>{102, 100, 101});
  ok &= check_vector("update_geIndx BedData/eqtl esdata", esdata.esi_include_, std::vector<int>{202, 200, 201});
  return ok;
}

bool test_fill_smr_wk_binfo_bounds() {
  bool ok = true;
  smr::EqtlData esdata = make_dense_fill_eqtl();
  smr::GwasData gdata = make_fill_gwas();
  smr::BedData bdata = make_fill_binfo();

  smr::SmrWorkspace wk;
  wk.cur_chr_ = 1;
  wk.cur_prbidx_ = 0;
  long maxid = smr::fill_smr_wk(&bdata, &gdata, &esdata, &wk, "rs3", 1200, 1800, false);
  ok &= check_int("fill BedData bounds dense maxid", maxid, 1);
  ok &= check_smr_wk("fill BedData bounds dense heidioff false", wk, dense_bounds_expected(1.0, 0.75, 0.125));

  smr::SmrWorkspace wkh;
  wkh.cur_chr_ = 1;
  wkh.cur_prbidx_ = 0;
  maxid = smr::fill_smr_wk(&bdata, &gdata, &esdata, &wkh, nullptr, 1200, 1800, true);
  ok &= check_int("fill BedData bounds dense nullptr maxid", maxid, -9);
  ok &= check_smr_wk("fill BedData bounds dense heidioff true", wkh, dense_bounds_expected(0.25, 0.5, 0.625));

  smr::SmrWorkspace wko;
  wko.cur_chr_ = 1;
  wko.cur_prbidx_ = 0;
  maxid = smr::fill_smr_wk(&bdata, &gdata, &esdata, &wko, "rs0", 1200, 1800, false);
  ok &= check_int("fill BedData bounds dense outside refSNP", maxid, -9);

  smr::SmrWorkspace wkc;
  wkc.cur_chr_ = 2;
  wkc.cur_prbidx_ = 0;
  maxid = smr::fill_smr_wk(&bdata, &gdata, &esdata, &wkc, "rs3", 1200, 1800, false);
  ok &= check_int("fill BedData bounds dense chr mismatch maxid", maxid, -9);
  ok &= check_bool("fill BedData bounds dense chr mismatch empty", wkc.rs_.empty(), true);

  smr::EqtlData unsorted = esdata;
  unsorted.esi_position_sorted_ = false;
  smr::SmrWorkspace wku;
  wku.cur_chr_ = 1;
  wku.cur_prbidx_ = 0;
  maxid = smr::fill_smr_wk(&bdata, &gdata, &unsorted, &wku, "rs3", 1200, 1800, false);
  ok &= check_int("fill BedData bounds dense unsorted maxid", maxid, 1);
  ok &= check_smr_wk("fill BedData bounds dense unsorted", wku, dense_bounds_expected(1.0, 0.75, 0.125));

  smr::EqtlData sparse = make_sparse_fill_eqtl();
  smr::SmrWorkspace wks;
  wks.cur_chr_ = 1;
  wks.cur_prbidx_ = 0;
  maxid = smr::fill_smr_wk(&bdata, &gdata, &sparse, &wks, "rs3", 1200, 1800, false);
  ok &= check_int("fill BedData bounds sparse maxid", maxid, 3);
  ok &= check_smr_wk("fill BedData bounds sparse heidioff false", wks,
                     sparse_bounds_expected(0.125, 0.375, 1.0, 0.75));

  smr::SmrWorkspace wksh;
  wksh.cur_chr_ = 1;
  wksh.cur_prbidx_ = 0;
  maxid = smr::fill_smr_wk(&bdata, &gdata, &sparse, &wksh, "rs5", 1200, 1800, true);
  ok &= check_int("fill BedData bounds sparse outside refSNP", maxid, -9);
  ok &= check_smr_wk("fill BedData bounds sparse heidioff true", wksh,
                     sparse_bounds_expected(0.625, 0.4375, 0.25, 0.5));
  return ok;
}

bool test_fill_smr_wk_binfo_cis() {
  bool ok = true;
  smr::EqtlData esdata = make_dense_fill_eqtl();
  smr::GwasData gdata = make_fill_gwas();
  smr::BedData bdata = make_fill_binfo();

  smr::SmrWorkspace wk;
  wk.cur_chr_ = 1;
  wk.cur_prbidx_ = 0;
  long maxid = smr::fill_smr_wk(&bdata, &gdata, &esdata, &wk, "rs3", 400, false);
  ok &= check_int("fill BedData cis dense maxid", maxid, 1);
  ok &= check_smr_wk("fill BedData cis dense heidioff false", wk, dense_cis_expected(1.0, 0.75));

  smr::SmrWorkspace wkh;
  wkh.cur_chr_ = 1;
  wkh.cur_prbidx_ = 0;
  maxid = smr::fill_smr_wk(&bdata, &gdata, &esdata, &wkh, "rs4", 400, true);
  ok &= check_int("fill BedData cis dense missing gwas SE refSNP", maxid, -9);
  ok &= check_smr_wk("fill BedData cis dense heidioff true", wkh, dense_cis_expected(0.25, 0.5));

  smr::EqtlData sparse = make_sparse_fill_eqtl();
  smr::SmrWorkspace wks;
  wks.cur_chr_ = 1;
  wks.cur_prbidx_ = 0;
  maxid = smr::fill_smr_wk(&bdata, &gdata, &sparse, &wks, "rs3", 400, false);
  ok &= check_int("fill BedData cis sparse maxid", maxid, 2);
  ok &= check_smr_wk("fill BedData cis sparse heidioff false", wks, sparse_cis_expected(0.375, 1.0, 0.75));

  smr::SmrWorkspace wksh;
  wksh.cur_chr_ = 1;
  wksh.cur_prbidx_ = 0;
  maxid = smr::fill_smr_wk(&bdata, &gdata, &sparse, &wksh, "rs4", 400, true);
  ok &= check_int("fill BedData cis sparse missing gwas SE refSNP", maxid, -9);
  ok &= check_smr_wk("fill BedData cis sparse heidioff true", wksh, sparse_cis_expected(0.4375, 0.25, 0.5));
  return ok;
}

bool test_fill_smr_wk_ldinfo_cis() {
  bool ok = true;
  smr::EqtlData esdata = make_dense_fill_eqtl();
  smr::GwasData gdata = make_fill_gwas();
  smr::LdData ldinfo = make_fill_ldinfo();

  smr::SmrWorkspace wk;
  wk.cur_chr_ = 1;
  wk.cur_prbidx_ = 0;
  long maxid = smr::fill_smr_wk(&ldinfo, &gdata, &esdata, &wk, "rs3", 400, false);
  ok &= check_int("fill LdData cis dense maxid", maxid, 1);
  ok &= check_smr_wk("fill LdData cis dense heidioff false", wk, dense_cis_expected(0.3125, 0.0625));

  smr::SmrWorkspace wkh;
  wkh.cur_chr_ = 1;
  wkh.cur_prbidx_ = 0;
  maxid = smr::fill_smr_wk(&ldinfo, &gdata, &esdata, &wkh, nullptr, 400, true);
  ok &= check_int("fill LdData cis dense heidioff nullptr", maxid, -9);
  ok &= check_smr_wk("fill LdData cis dense heidioff true", wkh, dense_cis_expected(0.25, 0.5));

  smr::EqtlData sparse = make_sparse_fill_eqtl();
  smr::SmrWorkspace wks;
  wks.cur_chr_ = 1;
  wks.cur_prbidx_ = 0;
  maxid = smr::fill_smr_wk(&ldinfo, &gdata, &sparse, &wks, "rs3", 400, false);
  ok &= check_int("fill LdData cis sparse maxid", maxid, 2);
  ok &= check_smr_wk("fill LdData cis sparse heidioff false", wks, sparse_cis_expected(0.9375, 0.3125, 0.0625));

  smr::SmrWorkspace wksh;
  wksh.cur_chr_ = 1;
  wksh.cur_prbidx_ = 0;
  maxid = smr::fill_smr_wk(&ldinfo, &gdata, &sparse, &wksh, "rs4", 400, true);
  ok &= check_int("fill LdData cis sparse missing gwas SE refSNP", maxid, -9);
  ok &= check_smr_wk("fill LdData cis sparse heidioff true", wksh, sparse_cis_expected(0.4375, 0.25, 0.5));
  return ok;
}

bool test_fill_trans_smr_wk_binfo() {
  bool ok = true;
  smr::EqtlData dense = make_dense_fill_eqtl();
  smr::GwasData gdata = make_fill_gwas();
  smr::BedData bdata = make_fill_binfo();

  std::vector<int> topRow = {0, 3};
  std::vector<int> topBP = {1000, 1500};
  std::vector<int> topChr = {1, 1};
  smr::SmrWorkspace wk;
  wk.cur_chr_ = 1;
  wk.cur_prbidx_ = 0;
  long maxid = smr::fill_trans_smr_wk(&bdata, &gdata, &dense, &wk, topRow, topBP, topChr, "rs1", 0, 300, false,
                                          1);
  ok &= check_int("fill_trans BedData dense backward maxid", maxid, 1);
  const std::vector<SmrExpected> dense_false_expected = {
      {3, 0.75, 0.25, 3.0, 4.5, 0.125, 0.25, 0.75, 1500, 1, "rs3", "A", "G"},
      {1, 0.25, 0.125, 2.0, 2.5, 0.25, 0.125, 1.0, 1200, 1, "rs1", "A", "G"},
  };
  ok &= check_smr_wk("fill_trans BedData dense backward heidioff false", wk, dense_false_expected);

  std::vector<int> topRowOne = {1};
  std::vector<int> topBPOne = {1200};
  std::vector<int> topChrOne = {1};
  smr::SmrWorkspace wkh;
  wkh.cur_chr_ = 1;
  wkh.cur_prbidx_ = 0;
  maxid = smr::fill_trans_smr_wk(&bdata, &gdata, &dense, &wkh, topRowOne, topBPOne, topChrOne, "rs3", 0, 300,
                                     true, 0);
  ok &= check_int("fill_trans BedData dense forward maxid", maxid, 2);
  const std::vector<SmrExpected> dense_true_expected = {
      {1, 0.25, 0.125, 2.0, 2.5, 0.25, 0.125, 0.25, 1200, 1, "rs1", "A", "G"},
      {0, 0.5, 0.25, 2.0, 1.5, 0.5, 0.0625, 0.125, 1000, 1, "rs0", "A", "G"},
      {3, 0.75, 0.25, 3.0, 4.5, 0.125, 0.25, 0.5, 1500, 1, "rs3", "A", "G"},
  };
  ok &= check_smr_wk("fill_trans BedData dense forward heidioff true", wkh, dense_true_expected);

  smr::SmrWorkspace wkf;
  wkf.cur_chr_ = 1;
  wkf.cur_prbidx_ = 0;
  maxid = smr::fill_trans_smr_wk(&bdata, &gdata, &dense, &wkf, topRowOne, topBPOne, topChrOne, "rs3", 0, 300,
                                     false, 0);
  ok &= check_int("fill_trans BedData dense forward heidioff false maxid", maxid, 2);
  const std::vector<SmrExpected> dense_forward_false_expected = {
      {1, 0.25, 0.125, 2.0, 2.5, 0.25, 0.125, 1.0, 1200, 1, "rs1", "A", "G"},
      {0, 0.5, 0.25, 2.0, 1.5, 0.5, 0.0625, 0.625, 1000, 1, "rs0", "A", "G"},
      {3, 0.75, 0.25, 3.0, 4.5, 0.125, 0.25, 0.75, 1500, 1, "rs3", "A", "G"},
  };
  ok &= check_smr_wk("fill_trans BedData dense forward heidioff false", wkf, dense_forward_false_expected);

  smr::EqtlData sparse = make_sparse_fill_eqtl();
  std::vector<int> sparseRow = {0};
  std::vector<int> sparseBP = {1300};
  std::vector<int> sparseChr = {1};
  smr::SmrWorkspace wks;
  wks.cur_chr_ = 1;
  wks.cur_prbidx_ = 0;
  maxid = smr::fill_trans_smr_wk(&bdata, &gdata, &sparse, &wks, sparseRow, sparseBP, sparseChr, "rs3", 0, 300,
                                     false, 0);
  ok &= check_int("fill_trans BedData sparse maxid", maxid, 2);
  const std::vector<SmrExpected> sparse_false_expected = {
      {2, 0.25, 0.0625, 4.0, 3.5, 0.75, 0.1875, 0.375, 1300, 1, "rs2", "A", "G"},
      {1, 0.75, 0.25, 3.0, 2.5, 0.25, 0.125, 1.0, 1200, 1, "rs1", "A", "G"},
      {3, 1.5, 0.5, 3.0, 4.5, 0.125, 0.25, 0.75, 1500, 1, "rs3", "A", "G"},
      {0, 0.125, 0.0625, 2.0, 1.5, 0.5, 0.0625, 0.625, 1000, 1, "rs0", "A", "G"},
  };
  ok &= check_smr_wk("fill_trans BedData sparse heidioff false", wks, sparse_false_expected);

  smr::SmrWorkspace wksh;
  wksh.cur_chr_ = 1;
  wksh.cur_prbidx_ = 0;
  maxid = smr::fill_trans_smr_wk(&bdata, &gdata, &sparse, &wksh, sparseRow, sparseBP, sparseChr, nullptr, 0, 300,
                                     true, 0);
  ok &= check_int("fill_trans BedData sparse heidioff true maxid", maxid, 0);
  const std::vector<SmrExpected> sparse_true_expected = {
      {2, 0.25, 0.0625, 4.0, 3.5, 0.75, 0.1875, 0.4375, 1300, 1, "rs2", "A", "G"},
      {1, 0.75, 0.25, 3.0, 2.5, 0.25, 0.125, 0.25, 1200, 1, "rs1", "A", "G"},
      {3, 1.5, 0.5, 3.0, 4.5, 0.125, 0.25, 0.5, 1500, 1, "rs3", "A", "G"},
      {0, 0.125, 0.0625, 2.0, 1.5, 0.5, 0.0625, 0.125, 1000, 1, "rs0", "A", "G"},
  };
  ok &= check_smr_wk("fill_trans BedData sparse heidioff true", wksh, sparse_true_expected);
  return ok;
}

bool test_fill_trans_smr_wk_ldinfo() {
  bool ok = true;
  smr::EqtlData dense = make_dense_fill_eqtl();
  smr::GwasData gdata = make_fill_gwas();
  smr::LdData ldinfo = make_fill_ldinfo();

  std::vector<int> topRow = {0, 3};
  std::vector<int> topBP = {1000, 1500};
  std::vector<int> topChr = {1, 1};
  smr::SmrWorkspace wk;
  wk.cur_chr_ = 1;
  wk.cur_prbidx_ = 0;
  long maxid = smr::fill_trans_smr_wk(&ldinfo, &gdata, &dense, &wk, topRow, topBP, topChr, "rs1", 0, 300, false,
                                          1);
  ok &= check_int("fill_trans LdData dense backward maxid", maxid, 1);
  const std::vector<SmrExpected> dense_false_expected = {
      {3, 0.75, 0.25, 3.0, 4.5, 0.125, 0.25, 0.0625, 1500, 1, "rs3", "A", "G"},
      {1, 0.25, 0.125, 2.0, 2.5, 0.25, 0.125, 0.3125, 1200, 1, "rs1", "A", "G"},
  };
  ok &= check_smr_wk("fill_trans LdData dense backward heidioff false", wk, dense_false_expected);

  std::vector<int> topRowOne = {1};
  std::vector<int> topBPOne = {1200};
  std::vector<int> topChrOne = {1};
  smr::SmrWorkspace wkh;
  wkh.cur_chr_ = 1;
  wkh.cur_prbidx_ = 0;
  maxid = smr::fill_trans_smr_wk(&ldinfo, &gdata, &dense, &wkh, topRowOne, topBPOne, topChrOne, "rs3", 0, 300,
                                     true, 0);
  ok &= check_int("fill_trans LdData dense forward heidioff true maxid", maxid, 2);
  const std::vector<SmrExpected> dense_true_expected = {
      {1, 0.25, 0.125, 2.0, 2.5, 0.25, 0.125, 0.25, 1200, 1, "rs1", "A", "G"},
      {0, 0.5, 0.25, 2.0, 1.5, 0.5, 0.0625, 0.125, 1000, 1, "rs0", "A", "G"},
      {3, 0.75, 0.25, 3.0, 4.5, 0.125, 0.25, 0.5, 1500, 1, "rs3", "A", "G"},
  };
  ok &= check_smr_wk("fill_trans LdData dense forward heidioff true", wkh, dense_true_expected);

  smr::SmrWorkspace wkf;
  wkf.cur_chr_ = 1;
  wkf.cur_prbidx_ = 0;
  maxid = smr::fill_trans_smr_wk(&ldinfo, &gdata, &dense, &wkf, topRowOne, topBPOne, topChrOne, "rs3", 0, 300,
                                     false, 0);
  ok &= check_int("fill_trans LdData dense forward heidioff false maxid", maxid, 2);
  const std::vector<SmrExpected> dense_forward_false_expected = {
      {1, 0.25, 0.125, 2.0, 2.5, 0.25, 0.125, 0.3125, 1200, 1, "rs1", "A", "G"},
      {0, 0.5, 0.25, 2.0, 1.5, 0.5, 0.0625, 0.6875, 1000, 1, "rs0", "A", "G"},
      {3, 0.75, 0.25, 3.0, 4.5, 0.125, 0.25, 0.0625, 1500, 1, "rs3", "A", "G"},
  };
  ok &= check_smr_wk("fill_trans LdData dense forward heidioff false", wkf, dense_forward_false_expected);

  smr::SmrWorkspace wkn;
  wkn.cur_chr_ = 1;
  wkn.cur_prbidx_ = 0;
  maxid = smr::fill_trans_smr_wk(&ldinfo, &gdata, &dense, &wkn, topRowOne, topBPOne, topChrOne, "rs3", 0, 200,
                                     false, 0);
  ok &= check_int("fill_trans LdData dense narrow maxid", maxid, 0);
  const std::vector<SmrExpected> dense_narrow_expected = {
      {1, 0.25, 0.125, 2.0, 2.5, 0.25, 0.125, 0.3125, 1200, 1, "rs1", "A", "G"},
      {0, 0.5, 0.25, 2.0, 1.5, 0.5, 0.0625, 0.6875, 1000, 1, "rs0", "A", "G"},
  };
  ok &= check_smr_wk("fill_trans LdData dense narrow window", wkn, dense_narrow_expected);

  smr::EqtlData sparse = make_sparse_fill_eqtl();
  std::vector<int> sparseRow = {0};
  std::vector<int> sparseBP = {1300};
  std::vector<int> sparseChr = {1};
  smr::SmrWorkspace wks;
  wks.cur_chr_ = 1;
  wks.cur_prbidx_ = 0;
  maxid = smr::fill_trans_smr_wk(&ldinfo, &gdata, &sparse, &wks, sparseRow, sparseBP, sparseChr, "rs3", 0, 300,
                                     false, 0);
  ok &= check_int("fill_trans LdData sparse maxid", maxid, 2);
  const std::vector<SmrExpected> sparse_false_expected = {
      {2, 0.25, 0.0625, 4.0, 3.5, 0.75, 0.1875, 0.3125, 1300, 1, "rs2", "A", "G"},
      {1, 0.75, 0.25, 3.0, 2.5, 0.25, 0.125, 0.9375, 1200, 1, "rs1", "A", "G"},
      {3, 1.5, 0.5, 3.0, 4.5, 0.125, 0.25, 0.8125, 1500, 1, "rs3", "A", "G"},
      {0, 0.125, 0.0625, 2.0, 1.5, 0.5, 0.0625, 0.4375, 1000, 1, "rs0", "A", "G"},
  };
  ok &= check_smr_wk("fill_trans LdData sparse heidioff false", wks, sparse_false_expected);

  smr::SmrWorkspace wksh;
  wksh.cur_chr_ = 1;
  wksh.cur_prbidx_ = 0;
  maxid = smr::fill_trans_smr_wk(&ldinfo, &gdata, &sparse, &wksh, sparseRow, sparseBP, sparseChr, "rs4", 0, 300,
                                     true, 0);
  ok &= check_int("fill_trans LdData sparse heidioff true maxid", maxid, 0);
  const std::vector<SmrExpected> sparse_true_expected = {
      {2, 0.25, 0.0625, 4.0, 3.5, 0.75, 0.1875, 0.4375, 1300, 1, "rs2", "A", "G"},
      {1, 0.75, 0.25, 3.0, 2.5, 0.25, 0.125, 0.25, 1200, 1, "rs1", "A", "G"},
      {3, 1.5, 0.5, 3.0, 4.5, 0.125, 0.25, 0.5, 1500, 1, "rs3", "A", "G"},
      {0, 0.125, 0.0625, 2.0, 1.5, 0.5, 0.0625, 0.125, 1000, 1, "rs0", "A", "G"},
  };
  ok &= check_smr_wk("fill_trans LdData sparse heidioff true", wksh, sparse_true_expected);
  return ok;
}

bool test_fill_smr_wk_dense_technical_filter() {
  bool ok = true;
  smr::EqtlData esdata = make_dense_fill_eqtl();
  esdata.epi_start_ = {1150};
  esdata.epi_end_ = {1350};
  smr::GwasData gdata = make_fill_gwas();
  smr::BedData bdata = make_fill_binfo();
  smr::LdData ldinfo = make_fill_ldinfo();
  const std::vector<SmrExpected> binf_cis_expected = {
      {3, 0.75, 0.25, 3.0, 4.5, 0.125, 0.25, 0.75, 1500, 1, "rs3", "A", "G"},
  };
  const std::vector<SmrExpected> ld_cis_expected = {
      {3, 0.75, 0.25, 3.0, 4.5, 0.125, 0.25, 0.0625, 1500, 1, "rs3", "A", "G"},
  };

  smr::SmrWorkspace wk;
  wk.cur_chr_ = 1;
  wk.cur_prbidx_ = 0;
  smr::fill_smr_wk(&bdata, &gdata, &esdata, &wk, "rs3", 1200, 1800, false);
  ok &= check_smr_wk("fill BedData bounds ignores technical filter arrays", wk,
                     dense_bounds_expected(1.0, 0.75, 0.125));

  smr::SmrWorkspace wkc;
  wkc.cur_chr_ = 1;
  wkc.cur_prbidx_ = 0;
  smr::fill_smr_wk(&bdata, &gdata, &esdata, &wkc, "rs3", 400, false);
  ok &= check_smr_wk("fill BedData cis technical filter", wkc, binf_cis_expected);

  smr::SmrWorkspace wkl;
  wkl.cur_chr_ = 1;
  wkl.cur_prbidx_ = 0;
  smr::fill_smr_wk(&ldinfo, &gdata, &esdata, &wkl, "rs3", 400, false);
  ok &= check_smr_wk("fill LdData cis technical filter", wkl, ld_cis_expected);
  return ok;
}

bool test_cor_calc_ldinfo() {
  bool ok = true;
  smr::LdData ldinfo;
  ldinfo.snp_num_ = 4;
  ldinfo.esi_include_ = {2, 0, 3, 1};
  ldinfo.esi_gd_ = {10, 10, 20, 20};
  const std::vector<std::uint32_t> curId = {0, 1, 2, 3};
  const std::vector<std::uint64_t> cols = {0, 3, 5, 6, 6};
  ldinfo.cols_ = cols;
  const std::vector<float> values_r = {0.2f, 0.4f, 0.6f, 0.5f, 0.7f, 0.8f};
  std::vector<float> values_r2;
  for (float v : values_r) values_r2.push_back(v * v);
  const std::vector<std::vector<double>> expected = {
      {1.0, -0.4, 0.8, -0.5},
      {-0.4, 1.0, -0.6, 0.2},
      {0.8, -0.6, 1.0, -0.7},
      {-0.5, 0.2, -0.7, 1.0},
  };

  FILE* fp = make_bld_fixture(0, cols, values_r);
  Eigen::MatrixXd LD;
  smr::cor_calc(LD, &ldinfo, fp, curId, 0);
  ok &= check_matrix_tol("cor_calc LdData r", LD, expected, 1e-6);
  std::fclose(fp);

  fp = make_bld_fixture(1, cols, values_r2);
  smr::cor_calc(LD, &ldinfo, fp, curId, 1);
  ok &= check_matrix_tol("cor_calc LdData r2", LD, expected, 1e-6);
  std::fclose(fp);
  return ok;
}

bool test_bld_mmap_file_io() {
  bool ok = true;
  const std::vector<std::uint64_t> cols = {0, 3, 5, 6, 6};
  const std::vector<float> values_r = {0.2f, 0.4f, 0.6f, 0.5f, 0.7f, 0.8f};
  std::vector<float> values_r2;
  for (float value : values_r) values_r2.push_back(value * value);
  NamedBldIoFixture fixture(cols);
  fixture.write_inputs(0, values_r);
  fixture.write_inputs(1, values_r2);
  std::vector<std::uint32_t> cur_id = {0, 1, 2, 3};
  const std::vector<std::vector<double>> expected_matrix = {
      {1.0, -0.4, 0.8, -0.5},
      {-0.4, 1.0, -0.6, 0.2},
      {0.8, -0.6, 1.0, -0.7},
      {-0.5, 0.2, -0.7, 1.0},
  };

  for (int indicator = 0; indicator <= 1; ++indicator) {
    const std::string mode = indicator == 0 ? "r" : "r2";
    const std::vector<float>& values = indicator == 0 ? values_r : values_r2;
    fixture.use_full_file(indicator);
    Eigen::MatrixXd file_matrix;
    smr::cor_calc(file_matrix, &fixture.ldinfo, fixture.file_, cur_id, indicator);
    ok &= check_matrix_tol("BLD " + mode + " FILE independent matrix", file_matrix, expected_matrix, 1e-6);
    ok &= check_double_tol("BLD " + mode + " FILE first triangular element", file_matrix(1, 3), 0.2, 1e-6);
    ok &= check_double_tol("BLD " + mode + " FILE last triangular element", file_matrix(0, 2), 0.8, 1e-6);
    for (Eigen::Index index = 0; index < file_matrix.rows(); ++index) {
      ok &= check_double("BLD " + mode + " FILE self correlation", file_matrix(index, index), 1.0);
    }

    std::vector<float> file_fetch_first;
    std::vector<float> file_fetch_last;
    smr::fetch_ld_by_id(&fixture.ldinfo, fixture.file_, cur_id, 0, file_fetch_first);
    smr::fetch_ld_by_id(&fixture.ldinfo, fixture.file_, cur_id, 3, file_fetch_last);
    const std::vector<float> expected_first = {1.0f, values[1], values[5], values[3]};
    const std::vector<float> expected_last = {values[3], values[0], values[4], 1.0f};
    ok &= check_vector("BLD " + mode + " FILE fetch first/last/self", file_fetch_first, expected_first);
    ok &= check_vector("BLD " + mode + " FILE fetch first triangular", file_fetch_last, expected_last);

    auto check_mmap_mode = [&](const std::string& label) {
      Eigen::MatrixXd mapped_matrix;
      smr::cor_calc(mapped_matrix, &fixture.ldinfo, fixture.file_, cur_id, indicator);
      ok &= check_matrix_identical("BLD " + mode + " " + label + " cor_calc vs FILE", mapped_matrix, file_matrix);
      ok &= check_matrix_tol("BLD " + mode + " " + label + " cor_calc expected", mapped_matrix,
                             expected_matrix, 1e-6);
      std::vector<float> mapped_fetch_first;
      std::vector<float> mapped_fetch_last;
      smr::fetch_ld_by_id(&fixture.ldinfo, fixture.file_, cur_id, 0, mapped_fetch_first);
      smr::fetch_ld_by_id(&fixture.ldinfo, fixture.file_, cur_id, 3, mapped_fetch_last);
      ok &= check_vector("BLD " + mode + " " + label + " fetch vs FILE", mapped_fetch_first, file_fetch_first);
      ok &= check_vector("BLD " + mode + " " + label + " fetch expected first/last/self", mapped_fetch_first,
                         expected_first);
      ok &= check_vector("BLD " + mode + " " + label + " fetch expected first triangular", mapped_fetch_last,
                         expected_last);
    };

    fixture.map_full(indicator);
    check_mmap_mode("valid mmap");
    fixture.map_partial(indicator);
    check_mmap_mode("truncated mmap FILE fallback");
    fixture.map_short();
    check_mmap_mode("out-of-range mmap FILE fallback");
  }
  return ok;
}

bool test_heidi_test_new_ldinfo() {
  bool ok = true;
  smr::LdData ldinfo = make_bld_ldinfo();
  const std::vector<std::uint64_t> cols = {0, 3, 5, 6, 6};
  const std::vector<float> values_r = {0.6f, 0.65f, 0.1f, 0.85f, 0.2f, 0.3f};
  std::vector<float> values_r2;
  for (float v : values_r) values_r2.push_back(v * v);

  FILE* fp_r = make_bld_fixture(0, cols, values_r);
  FILE* fp_r2 = make_bld_fixture(1, cols, values_r2);

  {
    smr::SmrWorkspace wk = make_heidi_work();
    long nsnp = -123;
    double pdev = smr::heidi_test_new(&ldinfo, fp_r, &wk, 0.5, 9.0, 5, nsnp, 0.05, 3, false, 0.0);
    ok &= check_double("heidi_test_new LdData early m_hetero", pdev, -9.0);
    ok &= check_int("heidi_test_new LdData early m_hetero nsnp", nsnp, -123);
  }
  {
    smr::SmrWorkspace wk = make_heidi_work();
    long nsnp = -123;
    double pdev = smr::heidi_test_new(&ldinfo, fp_r, &wk, 0.5, 9.0, 4, nsnp, 0.05, 3, false, 0.0);
    ok &= check_double("heidi_test_new LdData post LD filter m_hetero", pdev, -9.0);
    ok &= check_int("heidi_test_new LdData post LD filter nsnp", nsnp, -123);
  }
  {
    smr::SmrWorkspace wk = make_heidi_work();
    long nsnp = -123;
    double pdev = smr::heidi_test_new(&ldinfo, fp_r, &wk, 0.5, 9.0, 3, nsnp, 0.05, 3, false, 0.0);
    ok &= check_double("heidi_test_new LdData post rm m_hetero", pdev, -9.0);
    ok &= check_int("heidi_test_new LdData post rm nsnp", nsnp, -123);
  }
  {
    smr::SmrWorkspace wk = make_heidi_work();
    long nsnp = 77;
    double pdev = smr::heidi_test_new(&ldinfo, fp_r, &wk, 0.5, 9.0, 2, nsnp, 0.05, 3, false, 0.0);
    ok &= check_double_tol("heidi_test_new LdData heterogeneous", pdev, 0.2575346105614868, 1e-4);
    ok &= check_int("heidi_test_new LdData heterogeneous nsnp", nsnp, 1);
  }
  {
    smr::SmrWorkspace wk = make_heidi_work();
    long nsnp = 77;
    double pdev = smr::heidi_test_new(&ldinfo, fp_r2, &wk, 0.5, 9.0, 2, nsnp, 0.05, 3, true, 0.25);
    ok &= check_double_tol("heidi_test_new LdData sample overlap r2", pdev, 0.2037614334375736, 1e-4);
    ok &= check_int("heidi_test_new LdData sample overlap nsnp", nsnp, 1);
  }
  {
    smr::SmrWorkspace wk = make_heidi_work();
    long nsnp = 77;
    double pdev = smr::heidi_test_new(&ldinfo, fp_r, &wk, 1.0, 9.0, 2, nsnp, 0.0, 2, false, 0.0);
    ok &= check_double_tol("heidi_test_new LdData opt_hetero trim", pdev, 0.2575346105614868, 1e-4);
    ok &= check_int("heidi_test_new LdData opt_hetero trim nsnp", nsnp, 1);
  }
  std::fclose(fp_r);
  std::fclose(fp_r2);
  return ok;
}

bool test_heidi_test_ref_new_ldinfo() {
  bool ok = true;
  smr::LdData ldinfo = make_bld_ldinfo();
  const std::vector<std::uint64_t> cols = {0, 3, 5, 6, 6};
  const std::vector<float> values_r = {0.4f, 0.5f, 0.4f, 0.85f, 0.5f, 0.6f};
  std::vector<float> values_r2;
  for (float v : values_r) values_r2.push_back(v * v);

  FILE* fp_r = make_bld_fixture(0, cols, values_r);
  FILE* fp_r2 = make_bld_fixture(1, cols, values_r2);

  {
    smr::SmrWorkspace wk = make_heidi_work();
    long nsnp = -123;
    double pdev = smr::heidi_test_ref_new(&ldinfo, fp_r, &wk, 0.5, 9.0, 5, nsnp, 3, 0.05, 2, false, 0.0);
    ok &= check_double("heidi_test_ref_new LdData early m_hetero", pdev, -9.0);
    ok &= check_int("heidi_test_ref_new LdData early nsnp", nsnp, -123);
  }
  {
    smr::SmrWorkspace wk = make_heidi_work();
    long nsnp = -123;
    double pdev = smr::heidi_test_ref_new(&ldinfo, fp_r, &wk, 0.1, 9.0, 2, nsnp, 3, 0.05, 2, false, 0.0);
    ok &= check_double("heidi_test_ref_new LdData post LD filter", pdev, -9.0);
    ok &= check_int("heidi_test_ref_new LdData post LD filter nsnp", nsnp, -123);
  }
  {
    smr::SmrWorkspace wk = make_heidi_work();
    long nsnp = -123;
    double pdev = smr::heidi_test_ref_new(&ldinfo, fp_r, &wk, 0.5, 9.0, 4, nsnp, 3, 0.05, 2, false, 0.0);
    ok &= check_double("heidi_test_ref_new LdData post rm m_hetero", pdev, -9.0);
    ok &= check_int("heidi_test_ref_new LdData post rm nsnp", nsnp, -123);
  }
  {
    smr::SmrWorkspace wk = make_heidi_work();
    long nsnp = 77;
    double pdev = smr::heidi_test_ref_new(&ldinfo, fp_r, &wk, 0.5, 9.0, 2, nsnp, 3, 0.05, 2, false, 0.0);
    ok &= check_double_tol("heidi_test_ref_new LdData refid replacement", pdev, 0.6421707783591277, 1e-4);
    ok &= check_int("heidi_test_ref_new LdData refid replacement nsnp", nsnp, 1);
  }
  {
    smr::SmrWorkspace wk = make_heidi_work();
    long nsnp = 77;
    double pdev = smr::heidi_test_ref_new(&ldinfo, fp_r2, &wk, 0.5, 9.0, 2, nsnp, 3, 0.05, 3, true, 0.25);
    ok &= check_double_tol("heidi_test_ref_new LdData sample overlap r2", pdev, 0.4518653844332328, 1e-4);
    ok &= check_int("heidi_test_ref_new LdData sample overlap nsnp", nsnp, 2);
  }
  std::fclose(fp_r);
  std::fclose(fp_r2);
  return ok;
}

bool test_heidi_binfo_helpers() {
  bool ok = true;
  const std::vector<std::vector<int>> g1 = {
      {1, 0, 1, 1, 1, 0, 2, 2, 1, 2, 0, 0},
      {0, 2, 0, 2, 2, 1, 1, 0, 0, 0, 1, 2},
      {2, 0, 2, 0, 0, 1, 2, 2, 2, 2, 1, 0},
      {0, 2, 1, 0, 1, 0, 2, 0, 2, 1, 2, 0},
  };
  const std::vector<std::vector<int>> g2 = {
      {2, 0, 1, 1, 0, 0, 2, 1, 2, 1, 0, 1},
      {2, 0, 1, 0, 0, 1, 1, 1, 2, 1, 1, 2},
      {0, 2, 2, 2, 2, 2, 2, 2, 0, 2, 1, 0},
      {0, 2, 2, 2, 2, 1, 0, 2, 1, 0, 2, 1},
  };
  smr::BedData b1 = make_binfo_from_dosages(g1);
  smr::BedData b2 = make_binfo_from_dosages(g2);

  {
    smr::SmrWorkspace wk = make_heidi_work();
    long nsnp = -123;
    double pdev = smr::heidi_test_new(&b1, &wk, 0.5, 9.0, 5, nsnp, 0.05, 3, false, 0.0);
    ok &= check_double("heidi_test_new BedData early m_hetero", pdev, -9.0);
    ok &= check_int("heidi_test_new BedData early nsnp", nsnp, -123);
  }
  {
    smr::SmrWorkspace wk = make_heidi_work();
    long nsnp = -123;
    double pdev = smr::heidi_test_new(&b1, &wk, 0.5, 9.0, 4, nsnp, 0.05, 3, false, 0.0);
    ok &= check_double("heidi_test_new BedData post LD filter", pdev, -9.0);
  }
  {
    smr::SmrWorkspace wk = make_heidi_work();
    long nsnp = -123;
    double pdev = smr::heidi_test_new(&b1, &wk, 0.5, 9.0, 3, nsnp, 0.05, 3, false, 0.0);
    ok &= check_double("heidi_test_new BedData post rm m_hetero", pdev, -9.0);
  }
  {
    smr::SmrWorkspace wk = make_heidi_work();
    long nsnp = 77;
    double pdev = smr::heidi_test_new(&b1, &wk, 0.5, 9.0, 2, nsnp, 0.05, 3, false, 0.0);
    ok &= check_double_tol("heidi_test_new BedData rm skip", pdev, 0.2673764001290577, 1e-4);
    ok &= check_int("heidi_test_new BedData rm skip nsnp", nsnp, 1);
  }
  {
    smr::SmrWorkspace wk = make_heidi_work();
    long nsnp = 77;
    double pdev = smr::heidi_test_new(&b1, &wk, 0.5, 9.0, 2, nsnp, 0.05, 3, true, 0.25);
    ok &= check_double_tol("heidi_test_new BedData sample overlap", pdev, 0.2129249251715423, 1e-4);
    ok &= check_int("heidi_test_new BedData sample overlap nsnp", nsnp, 1);
  }
  {
    smr::SmrWorkspace wk = make_heidi_work();
    long nsnp = 77;
    double pdev = smr::heidi_test_new(&b1, &wk, 0.5, 9.0, 2, nsnp, 0.05, 1, false, 0.0);
    ok &= check_double("heidi_test_new BedData opt_hetero leaves one", pdev, -1.0);
    ok &= check_int("heidi_test_new BedData opt_hetero leaves one nsnp", nsnp, -9);
  }
  {
    smr::SmrWorkspace wk = make_heidi_work();
    long nsnp = -123;
    double pdev = smr::heidi_test_ref_new(&b2, &wk, 0.5, 9.0, 5, nsnp, 3, 0.05, 2, false, 0.0);
    ok &= check_double("heidi_test_ref_new BedData early m_hetero", pdev, -9.0);
    ok &= check_int("heidi_test_ref_new BedData early nsnp", nsnp, -123);
  }
  {
    smr::SmrWorkspace wk = make_heidi_work();
    long nsnp = -123;
    double pdev = smr::heidi_test_ref_new(&b2, &wk, 0.15, 9.0, 3, nsnp, 3, 0.05, 2, false, 0.0);
    ok &= check_double("heidi_test_ref_new BedData post LD filter", pdev, -9.0);
  }
  {
    smr::SmrWorkspace wk = make_heidi_work();
    long nsnp = -123;
    double pdev = smr::heidi_test_ref_new(&b2, &wk, 0.5, 9.0, 4, nsnp, 3, 0.05, 2, false, 0.0);
    ok &= check_double("heidi_test_ref_new BedData post rm m_hetero", pdev, -9.0);
  }
  {
    smr::SmrWorkspace wk = make_heidi_work();
    long nsnp = 77;
    double pdev = smr::heidi_test_ref_new(&b2, &wk, 0.5, 9.0, 2, nsnp, 3, 0.05, 2, false, 0.0);
    ok &= check_double_tol("heidi_test_ref_new BedData refid replacement", pdev, 0.7458549135374981, 1e-4);
    ok &= check_int("heidi_test_ref_new BedData refid replacement nsnp", nsnp, 1);
  }
  {
    smr::SmrWorkspace wk = make_heidi_work();
    long nsnp = 77;
    double pdev = smr::heidi_test_ref_new(&b2, &wk, 0.5, 9.0, 2, nsnp, 3, 0.05, 2, true, 0.25);
    ok &= check_double_tol("heidi_test_ref_new BedData sample overlap", pdev, 0.7212707047905678, 1e-4);
    ok &= check_int("heidi_test_ref_new BedData sample overlap nsnp", nsnp, 1);
  }
  return ok;
}

bool test_setbased_pvalue_oracle() {
  bool ok = true;
  std::vector<std::uint32_t> slct_id = {0, 1, 2};
  std::vector<double> slct_bxz = {4.0, 3.0, 2.0};
  std::vector<double> slct_sexz = {1.0, 1.0, 1.0};
  std::vector<double> slct_byz = {6.0, 4.0, 3.0};
  std::vector<double> slct_seyz = {1.0, 1.0, 1.0};

  // rs0 and rs1 are identical, so LD pruning keeps the stronger rs0. rs2 is
  // orthogonal to rs0. The retained zy/zx pairs are (6, 4) and (3, 2):
  // q = 6^2*4^2/(6^2+4^2) + 3^2*2^2/(3^2+2^2) = 180/13.
  // The retained correlation matrix is I_2, with eigenvalues {1, 1}.
  // Independent Kuonen + Zelen-Severo evaluation, not values read from C++:
  const double expected_smr = 0.00101274269002418;
  const double expected_gwas = 1.780797329981432e-10;  // chisq_zy = 45
  const double expected_eqtl = 4.698644006609563e-05;   // chisq_zx = 20

  auto check_result = [&](const std::string& label, int snp_count, const std::vector<std::string>& snp4msmr,
                          double p_smr, double p_gwas, double p_eqtl) {
    ok &= check_int(label + " retained count", snp_count, 2);
    ok &= check_vector(label + " retained SNPs", snp4msmr, std::vector<std::string>{"rs0", "rs2"});
    ok &= check_double_tol(label + " p_SMR_multi", p_smr, expected_smr, 1e-9);
    ok &= check_double_tol(label + " p_GWAS_multi", p_gwas, expected_gwas, 1e-12);
    ok &= check_double_tol(label + " p_eQTL_multi", p_eqtl, expected_eqtl, 1e-9);
  };

  smr::BedData bdata = make_binfo_from_dosages({
      {0, 0, 1, 1, 2, 2},
      {0, 0, 1, 1, 2, 2},
      {0, 1, 0, 1, 0, 1},
  });
  std::vector<std::string> snp4msmr;
  double p_smr = -9.0;
  double p_gwas = -9.0;
  double p_eqtl = -9.0;
  int snp_count = smr::smr_setbased_test(&bdata, slct_id, slct_bxz, slct_sexz, slct_byz, slct_seyz, 0.05, 0.81,
                                         p_smr, p_gwas, p_eqtl, snp4msmr, 1);
  check_result("setbased BedData", snp_count, snp4msmr, p_smr, p_gwas, p_eqtl);

  smr::LdData ldinfo;
  ldinfo.snp_num_ = 3;
  ldinfo.esi_include_ = {0, 1, 2};
  ldinfo.esi_gd_ = {0, 0, 0};
  ldinfo.cols_ = {0, 2, 3, 3};
  smr::EqtlData esdata;
  esdata.esi_rs_ = {"rs0", "rs1", "rs2"};
  FILE* fp = make_bld_fixture(0, {0, 2, 3, 3}, {1.0f, 0.0f, 0.0f});
  snp4msmr.clear();
  p_smr = p_gwas = p_eqtl = -9.0;
  snp_count = smr::smr_setbased_test(&ldinfo, fp, &esdata, slct_id, slct_bxz, slct_sexz, slct_byz, slct_seyz, 0.05,
                                     0.81, p_smr, p_gwas, p_eqtl, snp4msmr, 1);
  std::fclose(fp);
  check_result("setbased LdData", snp_count, snp4msmr, p_smr, p_gwas, p_eqtl);
  return ok;
}

bool test_allele_check_binfo_gwas_eqtl() {
  bool ok = true;
  {
    smr::BedData bdata;
    bdata.snp_num_ = 7;
    bdata.snp_name_ = {"rs0", "rs1", "rs2", "rs3", "rs4", "rs5", "rs6"};
    for (int i = 0; i < 7; ++i) bdata.snp_name_map_.emplace(bdata.snp_name_[i], i);
    bdata.include_ = {0, 1, 2, 3, 4, 5, 6};
    bdata.allele1_ = {"A", "A", "G", "G", "A", "G", "A"};
    bdata.allele2_ = {"G", "G", "A", "A", "G", "A", "G"};
    bdata.ref_a_ = bdata.allele1_;
    bdata.other_a_ = bdata.allele2_;

    smr::GwasData gdata;
    gdata.snp_num_ = 7;
    gdata.snp_name_ = {"rs0", "rs1", "rs2", "rs3", "rs4", "rs5", "rs6"};
    for (int i = 0; i < 7; ++i) gdata.snp_name_map_.emplace(gdata.snp_name_[i], i);
    gdata.allele_1_ = {"A", "G", "A", "G", "A", "A", "A"};
    gdata.allele_2_ = {"G", "A", "G", "A", "T", "C", "G"};
    gdata.freq_ = {0.125, 0.25, 0.375, 0.625, 0.75, 0.875, 0.5};
    gdata.byz_ = {1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0};
    gdata.seyz_.assign(7, 0.25);
    gdata.pvalue_.assign(7, 0.5);
    gdata.include_ = {0, 1, 2, 3, 4, 5, 6};

    smr::EqtlData esdata;
    esdata.snp_num_ = 6;
    esdata.prob_num_ = 1;
    esdata.esi_rs_ = {"rs0", "rs1", "rs2", "rs3", "rs4", "rs5"};
    esdata.esi_allele1_.assign(6, "A");
    esdata.esi_allele2_.assign(6, "G");
    esdata.esi_freq_.assign(6, 0.5);
    esdata.esi_include_ = {0, 1, 2, 3, 4, 5};
    for (int i = 0; i < 6; ++i) esdata.snp_name_map_.emplace(esdata.esi_rs_[i], i);

    smr::allele_check(&bdata, &gdata, &esdata);
    ok &= check_vector("allele_check BedData full bdata include", bdata.include_, std::vector<int>{0, 1, 2, 3});
    ok &= check_vector("allele_check BedData full gdata include", gdata.include_, std::vector<int>{0, 1, 2, 3});
    ok &= check_vector("allele_check BedData full eqtl include", esdata.esi_include_, std::vector<int>{0, 1, 2, 3});
    ok &= check_map_keys("allele_check BedData full map", bdata.snp_name_map_,
                         std::vector<std::string>{"rs0", "rs1", "rs2", "rs3"});
    ok &= check_vector("allele_check BedData full gwas alleles1", gdata.allele_1_,
                       std::vector<std::string>{"A", "A", "A", "A", "A", "A", "A"});
    ok &= check_vector("allele_check BedData full gwas alleles2", gdata.allele_2_,
                       std::vector<std::string>{"G", "G", "G", "G", "T", "C", "G"});
    ok &= check_double_vector("allele_check BedData full gwas freq", gdata.freq_,
                              {0.125, 0.75, 0.375, 0.375, 0.75, 0.875, 0.5});
    ok &= check_double_vector("allele_check BedData full gwas byz", gdata.byz_,
                              {1.0, -2.0, 3.0, -4.0, 5.0, 6.0, 7.0});
    ok &= check_vector("allele_check BedData full bdata allele1 unchanged", bdata.allele1_,
                       std::vector<std::string>{"A", "A", "G", "G", "A", "G", "A"});
    ok &= check_vector("allele_check BedData full bdata ref_A", bdata.ref_a_,
                       std::vector<std::string>{"A", "A", "A", "A", "A", "G", "A"});
    ok &= check_vector("allele_check BedData full bdata other_A", bdata.other_a_,
                       std::vector<std::string>{"G", "G", "G", "G", "G", "A", "G"});
  }
  {
    smr::BedData bdata;
    bdata.snp_num_ = 3;
    bdata.snp_name_ = {"rs0", "rs1", "rs2"};
    for (int i = 0; i < 3; ++i) bdata.snp_name_map_.emplace(bdata.snp_name_[i], i);
    bdata.include_ = {2, 0};
    bdata.allele1_.assign(3, "A");
    bdata.allele2_.assign(3, "G");
    bdata.ref_a_ = bdata.allele1_;
    bdata.other_a_ = bdata.allele2_;

    smr::GwasData gdata;
    gdata.snp_num_ = 3;
    gdata.snp_name_ = {"rs0", "rs1", "rs2"};
    gdata.allele_1_ = {"G", "A", "A"};
    gdata.allele_2_ = {"A", "G", "G"};
    gdata.freq_ = {0.25, 0.5, 0.625};
    gdata.byz_ = {1.5, 2.5, 3.5};
    gdata.seyz_.assign(3, 0.25);
    gdata.pvalue_.assign(3, 0.5);
    gdata.include_ = {0, 1, 2};

    smr::EqtlData esdata;
    esdata.snp_num_ = 3;
    esdata.esi_rs_ = {"rs2", "rs1", "rs0"};
    esdata.esi_allele1_.assign(3, "A");
    esdata.esi_allele2_.assign(3, "G");
    esdata.esi_include_ = {0, 1, 2};
    esdata.snp_name_map_.emplace("rs0", 2);

    smr::allele_check(&bdata, &gdata, &esdata);
    ok &= check_vector("allele_check BedData subset bdata include", bdata.include_, std::vector<int>{2, 0});
    ok &= check_vector("allele_check BedData subset gdata include", gdata.include_, std::vector<int>{2, 0});
    ok &= check_vector("allele_check BedData subset eqtl include", esdata.esi_include_, std::vector<int>{0, 2});
    ok &= check_map_keys("allele_check BedData subset map", bdata.snp_name_map_,
                         std::vector<std::string>{"rs0", "rs2"});
    ok &= check_vector("allele_check BedData subset gwas alleles1", gdata.allele_1_,
                       std::vector<std::string>{"A", "A", "A"});
    ok &= check_vector("allele_check BedData subset gwas alleles2", gdata.allele_2_,
                       std::vector<std::string>{"G", "G", "G"});
    ok &= check_double_vector("allele_check BedData subset gwas freq", gdata.freq_, {0.75, 0.5, 0.625});
    ok &= check_double_vector("allele_check BedData subset gwas byz", gdata.byz_, {-1.5, 2.5, 3.5});
  }
  return ok;
}

bool test_allele_check_ldinfo_gwas_eqtl() {
  bool ok = true;
  const std::string names[15] = {"rs0", "rs1", "rs2", "rs3", "rs4", "rs5", "rs6", "rs7",
                                 "rs8", "rs9", "rs10", "rs11", "rs12", "rs13", "rs14"};
  smr::EqtlData esdata;
  esdata.snp_num_ = 15;
  esdata.esi_rs_.assign(names, names + 15);
  esdata.esi_allele1_.assign(15, "A");
  esdata.esi_allele2_.assign(15, "G");
  esdata.esi_freq_ = {0.75, 0.6875, 0.5, 0.6875, 0.5, 0.6875, 0.75, 0.03125,
                      0.03125, 0.0625, 0.5, 0.5, 0.5, 0.5, 0.5};
  esdata.esi_include_ = {0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14};
  esdata.snp_name_map_.emplace("stale", 0);

  smr::LdData ldinfo;
  ldinfo.snp_num_ = 15;
  ldinfo.esi_rs_.assign(names, names + 15);
  ldinfo.esi_allele1_.assign(15, "A");
  ldinfo.esi_allele2_.assign(15, "G");
  for (int i : {3, 4, 5, 11}) {
    ldinfo.esi_allele1_[i] = "G";
    ldinfo.esi_allele2_[i] = "A";
  }
  ldinfo.esi_freq_ = {0.75, 0.75, 0.5, 0.25, -9.0, 0.25, 0.25, 0.03125,
                      0.96875, 0.0625, 0.5, 0.5, 0.5, 0.5, 0.5};
  ldinfo.esi_gd_.resize(15);
  for (int i = 0; i < 15; ++i) {
    ldinfo.esi_gd_[i] = 100 + i;
    if (i != 14) ldinfo.snp_name_map_.emplace(names[i], i);
  }
  ldinfo.esi_include_ = {0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14};

  smr::GwasData gdata;
  gdata.snp_num_ = 15;
  gdata.snp_name_.assign(names, names + 15);
  gdata.allele_1_.assign(15, "A");
  gdata.allele_2_.assign(15, "G");
  for (int i : {1, 2, 5, 6}) {
    gdata.allele_1_[i] = "G";
    gdata.allele_2_[i] = "A";
  }
  gdata.allele_2_[10] = "T";
  gdata.allele_2_[11] = "T";
  gdata.freq_ = {0.625, 0.25, -9.0, 0.75, 0.5, 0.25, 0.25, 0.03125,
                0.03125, 0.0625, 0.5, 0.5, 0.25, 0.5, 0.5};
  gdata.byz_.resize(15);
  gdata.seyz_.assign(15, 0.25);
  gdata.pvalue_.assign(15, 0.5);
  for (int i = 0; i < 15; ++i) {
    gdata.byz_[i] = 10.0 + i;
    if (i != 13) gdata.snp_name_map_.emplace(names[i], i);
  }
  gdata.include_ = {0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14};

  double freqthresh = 0.125;
  double percenthresh = 0.2;
  smr::allele_check(&ldinfo, &gdata, &esdata, 0.0625, freqthresh, percenthresh);

  const std::vector<int> expected_include = {0, 1, 2, 3, 4, 5, 9};
  const std::vector<std::string> expected_keys = {"rs0", "rs1", "rs2", "rs3", "rs4", "rs5", "rs9"};
  ok &= check_vector("allele_check LdData gwas include", gdata.include_, expected_include);
  ok &= check_vector("allele_check LdData eqtl include", esdata.esi_include_, expected_include);
  ok &= check_vector("allele_check LdData ld include", ldinfo.esi_include_, expected_include);
  ok &= check_map_keys("allele_check LdData gwas map", gdata.snp_name_map_, expected_keys);
  ok &= check_map_keys("allele_check LdData eqtl map", esdata.snp_name_map_, expected_keys);
  ok &= check_map_keys("allele_check LdData ld map", ldinfo.snp_name_map_, expected_keys);
  ok &= check_double("allele_check LdData freqthresh unchanged", freqthresh, 0.125);
  ok &= check_double("allele_check LdData percenthresh unchanged", percenthresh, 0.2);

  ok &= check_double_vector("allele_check LdData gwas byz", gdata.byz_,
                            {10.0, -11.0, -12.0, 13.0, 14.0, -15.0, 16.0, 17.0, 18.0, 19.0,
                             20.0, 21.0, 22.0, 23.0, 24.0});
  ok &= check_double_vector("allele_check LdData gwas freq", gdata.freq_,
                            {0.625, 0.75, -9.0, 0.75, 0.5, 0.75, 0.25, 0.03125,
                             0.03125, 0.0625, 0.5, 0.5, 0.25, 0.5, 0.5});
  ok &= check_vector("allele_check LdData gwas allele1", gdata.allele_1_,
                     std::vector<std::string>{"A", "A", "A", "A", "A", "A", "G", "A",
                                              "A", "A", "A", "A", "A", "A", "A"});
  ok &= check_vector("allele_check LdData gwas allele2", gdata.allele_2_,
                     std::vector<std::string>{"G", "G", "G", "G", "G", "G", "A", "G",
                                              "G", "G", "T", "T", "G", "G", "G"});

  ok &= check_double_vector("allele_check LdData ld freq", ldinfo.esi_freq_,
                            {0.75, 0.75, 0.5, 0.75, -9.0, 0.75, 0.25, 0.03125,
                             0.96875, 0.0625, 0.5, 0.5, 0.5, 0.5, 0.5});
  ok &= check_vector("allele_check LdData ld allele1", ldinfo.esi_allele1_,
                     std::vector<std::string>{"A", "A", "A", "A", "A", "A", "A", "A",
                                              "A", "A", "A", "G", "A", "A", "A"});
  ok &= check_vector("allele_check LdData ld allele2", ldinfo.esi_allele2_,
                     std::vector<std::string>{"G", "G", "G", "G", "G", "G", "G", "G",
                                              "G", "G", "G", "A", "G", "G", "G"});
  ok &= check_vector("allele_check LdData ld gd", ldinfo.esi_gd_,
                     std::vector<int>{100, 101, 102, -1, -1, -1, 106, 107, 108, 109, 110, 111, 112,
                                      113, 114});
  return ok;
}

bool test_allele_check_gwas_eqtl() {
  bool ok = true;
  {
    smr::GwasData gdata;
    gdata.snp_num_ = 5;
    gdata.snp_name_ = {"rs4", "rs2", "rs0", "rs3", "rs1"};
    gdata.allele_1_ = {"A", "A", "G", "A", "G"};
    gdata.allele_2_ = {"T", "G", "A", "G", "A"};
    gdata.freq_ = {0.5, 0.5, -9.0, 0.5, 0.25};
    gdata.byz_ = {1.0, 2.0, 5.0, 3.0, -3.0};
    gdata.include_ = {0};

    smr::EqtlData esdata;
    esdata.snp_num_ = 5;
    esdata.esi_rs_ = {"rs0", "rs1", "rs2", "rs3", "rs4"};
    esdata.esi_allele1_.assign(5, "A");
    esdata.esi_allele2_.assign(5, "G");
    esdata.esi_include_ = {3, 1, 4, 0};

    smr::allele_check(&gdata, &esdata);
    ok &= check_vector("allele_check gwas/eqtl subset gwas include", gdata.include_, std::vector<int>{3, 4, 2});
    ok &= check_vector("allele_check gwas/eqtl subset eqtl include", esdata.esi_include_,
                       std::vector<int>{3, 1, 0});
    ok &= check_vector("allele_check gwas/eqtl subset allele1", gdata.allele_1_,
                       std::vector<std::string>{"A", "A", "A", "A", "A"});
    ok &= check_vector("allele_check gwas/eqtl subset allele2", gdata.allele_2_,
                       std::vector<std::string>{"T", "G", "G", "G", "G"});
    ok &= check_double_vector("allele_check gwas/eqtl subset freq", gdata.freq_,
                              {0.5, 0.5, -9.0, 0.5, 0.75});
    ok &= check_double_vector("allele_check gwas/eqtl subset byz", gdata.byz_, {1.0, 2.0, -5.0, 3.0, 3.0});
  }
  {
    smr::GwasData gdata;
    gdata.snp_num_ = 2;
    gdata.snp_name_ = {"rsB", "rsA"};
    gdata.allele_1_ = {"G", "A"};
    gdata.allele_2_ = {"A", "G"};
    gdata.freq_ = {0.375, 0.5};
    gdata.byz_ = {7.0, 4.0};
    gdata.include_ = {};

    smr::EqtlData esdata;
    esdata.snp_num_ = 2;
    esdata.esi_rs_ = {"rsA", "rsB"};
    esdata.esi_allele1_.assign(2, "A");
    esdata.esi_allele2_.assign(2, "G");
    esdata.esi_include_ = {0, 1};

    smr::allele_check(&gdata, &esdata);
    ok &= check_vector("allele_check gwas/eqtl full gwas include", gdata.include_, std::vector<int>{1, 0});
    ok &= check_vector("allele_check gwas/eqtl full eqtl include", esdata.esi_include_, std::vector<int>{0, 1});
    ok &= check_vector("allele_check gwas/eqtl full allele1", gdata.allele_1_,
                       std::vector<std::string>{"A", "A"});
    ok &= check_vector("allele_check gwas/eqtl full allele2", gdata.allele_2_,
                       std::vector<std::string>{"G", "G"});
    ok &= check_double_vector("allele_check gwas/eqtl full freq", gdata.freq_, {0.625, 0.5});
    ok &= check_double_vector("allele_check gwas/eqtl full byz", gdata.byz_, {-7.0, 4.0});
  }
  return ok;
}

bool test_allele_check_eqtl_dense() {
  bool ok = true;
  smr::EqtlData esdata;
  esdata.snp_num_ = 5;
  esdata.esi_rs_ = {"rs0", "rs1", "rs2", "rs3", "rs4"};
  esdata.esi_allele1_.assign(5, "A");
  esdata.esi_allele2_.assign(5, "G");
  esdata.esi_freq_ = {0.125, 0.25, 0.375, 0.5, 0.625};
  esdata.esi_include_ = {4, 1, 3};

  smr::EqtlData etrait;
  etrait.snp_num_ = 5;
  etrait.esi_rs_ = {"rs3", "rs4", "rs2", "rs1", "rsX"};
  etrait.esi_allele1_ = {"C", "A", "A", "G", "A"};
  etrait.esi_allele2_ = {"T", "G", "G", "A", "G"};
  etrait.esi_freq_ = {0.5, 0.375, 0.5, 0.25, 0.5};
  etrait.esi_include_ = {1, 3, 0, 2};
  etrait.include_ = {0, 1};
  etrait.bxz_ = {{0.5, 1.0, 1.5, 2.0, 2.5}, {3.0, 3.5, 4.0, 4.5, 5.0}};
  etrait.sexz_ = {{0.25, 0.25, 0.25, 0.25, 0.25}, {0.5, 0.5, 0.5, -9.0, 0.5}};

  smr::allele_check(&etrait, &esdata);
  ok &= check_vector("allele_check etrait dense etrait include", etrait.esi_include_, std::vector<int>{1, 3});
  ok &= check_vector("allele_check etrait dense esdata include", esdata.esi_include_, std::vector<int>{4, 1});
  ok &= check_vector("allele_check etrait dense allele1", etrait.esi_allele1_,
                     std::vector<std::string>{"C", "A", "A", "A", "A"});
  ok &= check_vector("allele_check etrait dense allele2", etrait.esi_allele2_,
                     std::vector<std::string>{"T", "G", "G", "G", "G"});
  ok &= check_double_vector("allele_check etrait dense freq", etrait.esi_freq_,
                            {0.5, 0.375, 0.5, 0.75, 0.5});
  ok &= check_double_vector("allele_check etrait dense bxz row0", etrait.bxz_[0],
                            {0.5, 1.0, 1.5, -2.0, 2.5});
  ok &= check_double_vector("allele_check etrait dense bxz row1", etrait.bxz_[1],
                            {3.0, 3.5, 4.0, 4.5, 5.0});
  ok &= check_double_vector("allele_check etrait dense sexz row0", etrait.sexz_[0],
                            {0.25, 0.25, 0.25, 0.25, 0.25});
  ok &= check_double_vector("allele_check etrait dense sexz row1", etrait.sexz_[1],
                            {0.5, 0.5, 0.5, -9.0, 0.5});
  return ok;
}

bool test_allele_check_eqtl_sparse() {
  bool ok = true;
  smr::EqtlData esdata;
  esdata.snp_num_ = 4;
  esdata.esi_rs_ = {"rsD", "rsA", "rsB", "rsC"};
  esdata.esi_allele1_.assign(4, "A");
  esdata.esi_allele2_.assign(4, "G");
  esdata.esi_include_ = {0, 1, 2, 3};

  smr::EqtlData etrait;
  etrait.snp_num_ = 4;
  etrait.esi_rs_ = {"rsC", "rsA", "rsD", "rsB"};
  etrait.esi_allele1_ = {"C", "A", "G", "G"};
  etrait.esi_allele2_ = {"T", "G", "A", "A"};
  etrait.esi_freq_ = {0.5, 0.375, -9.0, 0.25};
  etrait.esi_include_ = {0, 1, 2, 3};
  etrait.rowid_ = {2, 3, 2, 0, 3, 2, 1, 3};
  etrait.val_ = {10.0f, 20.0f, 30.0f, 40.0f, 50.0f, 60.0f, 70.0f, 80.0f};

  smr::allele_check(&etrait, &esdata);
  ok &= check_vector("allele_check etrait sparse etrait include", etrait.esi_include_,
                     std::vector<int>{2, 1, 3});
  ok &= check_vector("allele_check etrait sparse esdata include", esdata.esi_include_,
                     std::vector<int>{0, 1, 2});
  ok &= check_vector("allele_check etrait sparse allele1", etrait.esi_allele1_,
                     std::vector<std::string>{"C", "A", "A", "A"});
  ok &= check_vector("allele_check etrait sparse allele2", etrait.esi_allele2_,
                     std::vector<std::string>{"T", "G", "G", "G"});
  ok &= check_double_vector("allele_check etrait sparse freq", etrait.esi_freq_,
                            {0.5, 0.375, -9.0, 0.75});
  ok &= check_double_vector("allele_check etrait sparse val", etrait.val_,
                            {-10.0, -20.0, 30.0, 40.0, 50.0, -60.0, 70.0, -80.0});
  return ok;
}

bool test_allele_check_binfo_etrait_dense() {
  bool ok = true;
  smr::BedData bdata;
  bdata.snp_num_ = 4;
  bdata.snp_name_ = {"rs0", "rs1", "rs2", "rs3"};
  for (int i = 0; i < 4; ++i) bdata.snp_name_map_.emplace(bdata.snp_name_[i], i);
  bdata.include_ = {0, 1, 2, 3};
  bdata.allele1_ = {"A", "A", "G", "A"};
  bdata.allele2_ = {"G", "G", "A", "G"};
  bdata.ref_a_ = bdata.allele1_;
  bdata.other_a_ = bdata.allele2_;

  smr::EqtlData etrait;
  etrait.snp_num_ = 4;
  etrait.esi_rs_ = {"rs2", "rs0", "rs1", "rs3"};
  etrait.esi_allele1_ = {"G", "A", "G", "A"};
  etrait.esi_allele2_ = {"A", "G", "A", "C"};
  etrait.esi_freq_ = {-9.0, 0.5, 0.25, 0.5};
  etrait.esi_include_ = {0, 1, 2, 3};
  etrait.include_ = {0, 1};
  etrait.bxz_ = {{1.0, 2.0, 3.0, 4.0}, {5.0, 6.0, 7.0, 8.0}};
  etrait.sexz_ = {{0.25, 0.25, 0.25, 0.25}, {0.5, 0.5, -9.0, 0.5}};

  smr::EqtlData esdata;
  esdata.snp_num_ = 5;
  esdata.esi_rs_ = {"rs1", "rs2", "rs0", "rs3", "rs4"};
  esdata.esi_allele1_.assign(5, "A");
  esdata.esi_allele2_.assign(5, "G");
  esdata.esi_freq_ = {0.125, 0.25, 0.375, 0.5, 0.625};
  esdata.esi_include_ = {0, 1, 2, 3};

  smr::allele_check(&bdata, &etrait, &esdata);
  ok &= check_vector("allele_check BedData etrait dense bdata include", bdata.include_,
                     std::vector<int>{0, 1, 2});
  ok &= check_vector("allele_check BedData etrait dense etrait include", etrait.esi_include_,
                     std::vector<int>{1, 2, 0});
  ok &= check_vector("allele_check BedData etrait dense esdata include", esdata.esi_include_,
                     std::vector<int>{2, 0, 1});
  ok &= check_map_keys("allele_check BedData etrait dense map", bdata.snp_name_map_,
                       std::vector<std::string>{"rs0", "rs1", "rs2"});
  ok &= check_vector("allele_check BedData etrait dense bdata allele1 unchanged", bdata.allele1_,
                     std::vector<std::string>{"A", "A", "G", "A"});
  ok &= check_vector("allele_check BedData etrait dense bdata ref_A", bdata.ref_a_,
                     std::vector<std::string>{"A", "A", "A", "A"});
  ok &= check_vector("allele_check BedData etrait dense bdata other_A", bdata.other_a_,
                     std::vector<std::string>{"G", "G", "G", "G"});
  ok &= check_vector("allele_check BedData etrait dense etrait allele1", etrait.esi_allele1_,
                     std::vector<std::string>{"A", "A", "A", "A"});
  ok &= check_vector("allele_check BedData etrait dense etrait allele2", etrait.esi_allele2_,
                     std::vector<std::string>{"G", "G", "G", "C"});
  ok &= check_double_vector("allele_check BedData etrait dense etrait freq", etrait.esi_freq_,
                            {-9.0, 0.5, 0.75, 0.5});
  ok &= check_double_vector("allele_check BedData etrait dense bxz row0", etrait.bxz_[0],
                            {-1.0, 2.0, -3.0, 4.0});
  ok &= check_double_vector("allele_check BedData etrait dense bxz row1", etrait.bxz_[1],
                            {-5.0, 6.0, 7.0, 8.0});
  return ok;
}

bool test_allele_check_binfo_etrait_sparse() {
  bool ok = true;
  smr::BedData bdata;
  bdata.snp_num_ = 3;
  bdata.snp_name_ = {"rs0", "rs1", "rs2"};
  for (int i = 0; i < 3; ++i) bdata.snp_name_map_.emplace(bdata.snp_name_[i], i);
  bdata.include_ = {0, 1, 2};
  bdata.allele1_ = {"A", "A", "G"};
  bdata.allele2_ = {"G", "G", "A"};
  bdata.ref_a_ = bdata.allele1_;
  bdata.other_a_ = bdata.allele2_;

  smr::EqtlData etrait;
  etrait.snp_num_ = 3;
  etrait.esi_rs_ = {"rs0", "rs1", "rs2"};
  etrait.esi_allele1_ = {"A", "G", "G"};
  etrait.esi_allele2_ = {"G", "A", "A"};
  etrait.esi_freq_ = {0.5, 0.25, 0.375};
  etrait.esi_include_ = {0, 1, 2};
  etrait.rowid_ = {0, 1, 2, 1, 2, 0, 2, 1};
  etrait.val_ = {1.0f, 2.0f, 3.0f, 4.0f, 5.0f, 6.0f, 7.0f, 8.0f};

  smr::EqtlData esdata;
  esdata.snp_num_ = 3;
  esdata.esi_rs_ = {"rs0", "rs1", "rs2"};
  esdata.esi_allele1_.assign(3, "A");
  esdata.esi_allele2_.assign(3, "G");
  esdata.esi_include_ = {0, 1, 2};

  smr::allele_check(&bdata, &etrait, &esdata);
  ok &= check_vector("allele_check BedData etrait sparse bdata include", bdata.include_,
                     std::vector<int>{0, 1, 2});
  ok &= check_vector("allele_check BedData etrait sparse etrait include", etrait.esi_include_,
                     std::vector<int>{0, 1, 2});
  ok &= check_vector("allele_check BedData etrait sparse esdata include", esdata.esi_include_,
                     std::vector<int>{0, 1, 2});
  ok &= check_map_keys("allele_check BedData etrait sparse map", bdata.snp_name_map_,
                       std::vector<std::string>{"rs0", "rs1", "rs2"});
  ok &= check_vector("allele_check BedData etrait sparse bdata allele1 unchanged", bdata.allele1_,
                     std::vector<std::string>{"A", "A", "G"});
  ok &= check_vector("allele_check BedData etrait sparse bdata ref_A", bdata.ref_a_,
                     std::vector<std::string>{"A", "A", "A"});
  ok &= check_vector("allele_check BedData etrait sparse bdata other_A", bdata.other_a_,
                     std::vector<std::string>{"G", "G", "G"});
  ok &= check_vector("allele_check BedData etrait sparse etrait allele1", etrait.esi_allele1_,
                     std::vector<std::string>{"A", "A", "A"});
  ok &= check_vector("allele_check BedData etrait sparse etrait allele2", etrait.esi_allele2_,
                     std::vector<std::string>{"G", "G", "G"});
  ok &= check_double_vector("allele_check BedData etrait sparse etrait freq", etrait.esi_freq_,
                            {0.5, 0.75, 0.625});
  ok &= check_double_vector("allele_check BedData etrait sparse val", etrait.val_,
                            {1.0, -2.0, -3.0, 4.0, 5.0, 6.0, -7.0, -8.0});
  return ok;
}

bool test_slct_trans_per_prb() {
  bool ok = true;
  smr::probeinfolst prbifo{};
  prbifo.probe_id_ = const_cast<char*>("probe0");
  prbifo.genename_ = const_cast<char*>("gene0");
  prbifo.probechr_ = 1;
  prbifo.bp_ = 1000;
  const long cis_itvl = 500;
  const long trans_itvl = 1000;
  const double transThres = 0.05;
  {
    std::vector<smr::info4trans> snps = {
        make_trans_snp("r0", "A", "G", 1, 400, 1.0f, 0.1f),
        make_trans_snp("r1", "A", "G", 1, 600, 1.0f, 0.1f),
        make_trans_snp("r2", "A", "G", 2, 5000, 1.0f, -9.0f),
        make_trans_snp("r3", "A", "G", 2, 6000, 0.0f, 1.0f),
        make_trans_snp("r4", "A", "G", 2, 7000, 1.0f, 0.1f),
        make_trans_snp("r5", "A", "G", 2, 7500, 1.0f, -9.0f),
        make_trans_snp("r6", "A", "G", 2, 7600, 0.0f, 1.0f),
        make_trans_snp("r7", "A", "G", 2, 8000, 1.0f, 0.1f),
    };
    std::vector<int> slct_idx;
    std::vector<int> regionChr;
    std::vector<long> snpNumPerRegion;
    std::vector<long> leftbound;
    std::vector<long> rightbound;
    smr::slct_trans_per_prb(slct_idx, regionChr, snpNumPerRegion, leftbound, rightbound, &prbifo, snps, cis_itvl,
                                trans_itvl, transThres);
    ok &= check_vector("slct_trans threshold missing cis idx", slct_idx, std::vector<int>{0, 4, 3, 6, 7});
    ok &= check_vector("slct_trans threshold missing cis chr", regionChr, std::vector<int>{1, 2});
    ok &= check_vector("slct_trans threshold missing cis count", snpNumPerRegion, std::vector<long>{1, 4});
    ok &= check_vector("slct_trans threshold missing cis left", leftbound, std::vector<long>{0, 6000});
    ok &= check_vector("slct_trans threshold missing cis right", rightbound, std::vector<long>{600, 8000});
  }
  {
    std::vector<smr::info4trans> snps = {
        make_trans_snp("r0", "A", "G", 1, 1400, 1.0f, 0.1f),
        make_trans_snp("r1", "A", "G", 1, 1700, 1.0f, 0.1f),
    };
    std::vector<int> slct_idx;
    std::vector<int> regionChr;
    std::vector<long> snpNumPerRegion;
    std::vector<long> leftbound;
    std::vector<long> rightbound;
    smr::slct_trans_per_prb(slct_idx, regionChr, snpNumPerRegion, leftbound, rightbound, &prbifo, snps, cis_itvl,
                                trans_itvl, transThres);
    ok &= check_vector("slct_trans backward cis idx", slct_idx, std::vector<int>{1});
    ok &= check_vector("slct_trans backward cis chr", regionChr, std::vector<int>{1});
    ok &= check_vector("slct_trans backward cis count", snpNumPerRegion, std::vector<long>{1});
    ok &= check_vector("slct_trans backward cis left", leftbound, std::vector<long>{1400});
    ok &= check_vector("slct_trans backward cis right", rightbound, std::vector<long>{2700});
  }
  {
    std::vector<smr::info4trans> snps = {
        make_trans_snp("r0", "A", "G", 2, 1000, 1.0f, 0.1f),
        make_trans_snp("r1", "A", "G", 2, 1900, 0.0f, 1.0f),
        make_trans_snp("r2", "A", "G", 2, 2000, 1.0f, -9.0f),
        make_trans_snp("r3", "A", "G", 2, 2100, 1.0f, 0.1f),
    };
    std::vector<int> slct_idx;
    std::vector<int> regionChr;
    std::vector<long> snpNumPerRegion;
    std::vector<long> leftbound;
    std::vector<long> rightbound;
    smr::slct_trans_per_prb(slct_idx, regionChr, snpNumPerRegion, leftbound, rightbound, &prbifo, snps, cis_itvl,
                                trans_itvl, transThres);
    ok &= check_vector("slct_trans merge idx", slct_idx, std::vector<int>{0, 1, 3});
    ok &= check_vector("slct_trans merge chr", regionChr, std::vector<int>{2});
    ok &= check_vector("slct_trans merge count", snpNumPerRegion, std::vector<long>{3});
    ok &= check_vector("slct_trans merge left", leftbound, std::vector<long>{0});
    ok &= check_vector("slct_trans merge right", rightbound, std::vector<long>{3100});
  }
  return ok;
}

bool test_max_zsmr_id() {
  bool ok = true;
  {
    smr::SmrWorkspace wk;
    wk.bxz_ = {0.0, 0.0};
    wk.sexz_ = {1.0, 1.0};
    wk.byz_ = {1.0, 1.0};
    wk.seyz_ = {1.0, 1.0};
    wk.rs_ = {"rs0", "rs1"};
    ok &= check_int("max_zsmr_id no candidates", smr::max_zsmr_id(&wk, 0.05), -9);
  }
  {
    smr::SmrWorkspace wk;
    wk.bxz_ = {10.0, 5.0};
    wk.sexz_ = {1.0, 1.0};
    wk.byz_ = {5.0, 1.0};
    wk.seyz_ = {1.0, 1.0};
    wk.rs_ = {"rs0", "rs1"};
    ok &= check_int("max_zsmr_id same top", smr::max_zsmr_id(&wk, 0.05), 0);
  }
  {
    smr::SmrWorkspace wk;
    wk.bxz_ = {10.0, 5.0};
    wk.sexz_ = {1.0, 1.0};
    wk.byz_ = {1.0, 10.0};
    wk.seyz_ = {1.0, 1.0};
    wk.rs_ = {"rs0", "rs1"};
    ok &= check_int("max_zsmr_id top smr differs", smr::max_zsmr_id(&wk, 0.05), 1);
  }
  return ok;
}

bool test_smr_heidi_func_memory_and_reporting() {
  bool ok = true;
  smr::EqtlData esdata = make_dense_fill_eqtl();
  esdata.val_num_ = 0;
  smr::GwasData gdata = make_fill_gwas();
  smr::BedData bdata = make_fill_binfo();
  smr::RuntimeContext runtime;
  smr::AnalysisOptions analysis_options;
  std::vector<smr::SmrResult> results;

  auto run_analysis = [&](std::vector<smr::SmrResult>& output_results, smr::SmrReportWriter* writer, const char* ref_snp,
                          bool heidi_off, double p_smr, double heidi_skip, bool sample_overlap, int min_cor) {
    std::unordered_map<std::string, std::string> probe_snp;
    smr::smr_heidi_func(output_results, writer, &bdata, &gdata, &esdata, 1, heidi_off, heidi_skip, ref_snp, 0.05,
                        0.9, 3, p_smr, 0.05, true, false, 0.0, 20, sample_overlap, 0.001, min_cor, probe_snp, false,
                        runtime, analysis_options);
  };

  std::string memory_diagnostic = capture_stdout([&]() {
    run_analysis(results, nullptr, nullptr, true, 0.05, 0.05, false, 2);
  });
  double baseline_se = 0.0;
  ok &= check_int("smr_heidi_func memory result count", results.size(), 1);
  if (results.size() == 1) {
    const smr::SmrResult& result = results.front();
    const double expected_b = 4.5 / 0.75;
    const double expected_se = std::sqrt((0.125 * 0.125 * 0.75 * 0.75 + 0.25 * 0.25 * 4.5 * 4.5) /
                                         (0.75 * 0.75 * 0.75 * 0.75));
    const double expected_p = std::erfc(std::sqrt(expected_b * expected_b / (expected_se * expected_se) / 2.0));
    baseline_se = expected_se;
    ok &= check_bool("smr_heidi_func memory top SNP", result.probe_id_ == "probe0" && result.snp_ == "rs3", true);
    ok &= check_double_tol("smr_heidi_func Wald b", result.b_smr_, expected_b, 1e-9);
    ok &= check_double_tol("smr_heidi_func Wald se", result.se_smr_, expected_se, 1e-6);
    ok &= check_double_tol("smr_heidi_func Wald p", result.p_smr_, expected_p, 1e-6);
    ok &= check_double_tol("smr_heidi_func eQTL p", result.p_eqtl_, std::erfc(3.0 / std::sqrt(2.0)), 1e-6);
    ok &= check_double("smr_heidi_func HEIDI off p", result.p_het_, -9.0);
    ok &= check_int("smr_heidi_func HEIDI off nsnp", result.nsnp_, -9);
  }
#if defined(__linux__)
  ok &= check_bool("smr_heidi_func memory diagnostic",
                   memory_diagnostic.find("Results of 1 probes have been returned.") != std::string::npos, true);
#endif

  const std::string prefix = "smr_numeric_direct_report";
  const std::string path = prefix + ".smr";
  std::remove(path.c_str());
  std::vector<smr::SmrResult> file_results;
  smr::SmrReportWriter writer;
  capture_stdout([&]() {
    writer.open(prefix.c_str(), false);
    run_analysis(file_results, &writer, nullptr, true, 0.05, 0.05, false, 2);
  });
  const std::string close_diagnostic = capture_stdout([&]() { writer.close(); });
  ok &= check_int("smr_heidi_func file write count", writer.write_count(), 1);
  std::string header;
  std::string row;
  std::string extra;
  {
    std::ifstream input(path);
    std::getline(input, header);
    std::getline(input, row);
    const bool has_extra_row = static_cast<bool>(std::getline(input, extra));
    ok &= check_bool("smr_heidi_func file one row", has_extra_row, false);
  }
  std::remove(path.c_str());
  ok &= check_bool("smr_heidi_func file mode has no memory rows", file_results.empty(), true);
  ok &= check_bool("smr_heidi_func file header", header.find("topSNP") != std::string::npos, true);
  ok &= check_bool("smr_heidi_func file top SNP",
                   row.find("probe0\t1\tgene0\t1500\trs3\t1\t1500") == 0, true);
  ok &= check_bool("smr_heidi_func file HEIDI off NA", row.find("\tNA\tNA") != std::string::npos, true);
#if defined(__linux__)
  ok &= check_bool("smr_heidi_func close diagnostic",
                   close_diagnostic.find("Results of 1 probes have been saved in file " + path) != std::string::npos,
                   true);
#endif

  runtime.mute_ = true;
  run_analysis(results, nullptr, "rs1", true, 0.05, 0.05, false, 2);
  ok &= check_int("smr_heidi_func target result count", results.size(), 1);
  if (results.size() == 1) {
    ok &= check_bool("smr_heidi_func target SNP", results.front().snp_ == "rs1", true);
    ok &= check_double_tol("smr_heidi_func target Wald b", results.front().b_smr_, 10.0, 1e-9);
  }

  run_analysis(results, nullptr, nullptr, false, 0.05, 0.0, false, 2);
  ok &= check_int("smr_heidi_func HEIDI skip result count", results.size(), 1);
  if (results.size() == 1) {
    ok &= check_double("smr_heidi_func HEIDI skip p", results.front().p_het_, -9.0);
    ok &= check_int("smr_heidi_func HEIDI skip nsnp", results.front().nsnp_, -9);
  }

  run_analysis(results, nullptr, nullptr, true, 1e-45, 0.05, false, 2);
  ok &= check_bool("smr_heidi_func p_SMR early return", results.empty(), true);
  run_analysis(results, nullptr, "rs_missing", true, 0.05, 0.05, false, 2);
  ok &= check_bool("smr_heidi_func missing target early return", results.empty(), true);
  run_analysis(results, nullptr, nullptr, true, 0.05, 0.05, true, 100);
  ok &= check_bool("smr_heidi_func sample-overlap minCor early return", results.empty(), true);

  // Keep two null SNPs with distinct z scores so the overlap correlation is defined.
  gdata.seyz_[1] = 2.5;
  esdata.bxz_[0][0] = 0.125;
  run_analysis(results, nullptr, nullptr, true, 0.05, 0.05, true, 2);
  ok &= check_int("smr_heidi_func sample-overlap result count", results.size(), 1);
  if (results.size() == 1) {
    ok &= check_bool("smr_heidi_func sample-overlap finite Wald",
                     std::isfinite(results.front().se_smr_) && std::isfinite(results.front().p_smr_), true);
    ok &= check_bool("smr_heidi_func sample-overlap changes se",
                     std::fabs(results.front().se_smr_ - baseline_se) > 1e-6, true);
  }
  return ok;
}

bool test_comp_equal_branches() {
  bool ok = true;
  smr::probeinfolst p1{};
  p1.probechr_ = 1;
  p1.bp_ = 100;
  smr::probeinfolst p2 = p1;
  smr::probeinfolst p3 = p1;
  p3.bp_ = 200;
  smr::probeinfolst p4 = p1;
  p4.probechr_ = 2;
  ok &= check_int("comp equal", smr::comp(&p1, &p2), 0);
  ok &= check_int("comp bp less", smr::comp(&p1, &p3), -1);
  ok &= check_int("comp bp greater", smr::comp(&p3, &p1), 1);
  ok &= check_int("comp chr less", smr::comp(&p1, &p4), -1);
  ok &= check_int("comp chr greater", smr::comp(&p4, &p1), 1);

  smr::probeinfolst2 q1{};
  q1.probechr_ = 1;
  q1.bp_ = 100;
  smr::probeinfolst2 q2 = q1;
  smr::probeinfolst2 q3 = q1;
  q3.bp_ = 200;
  smr::probeinfolst2 q4 = q1;
  q4.probechr_ = 2;
  ok &= check_int("comp2 equal", smr::comp2(&q1, &q2), 0);
  ok &= check_int("comp2 bp less", smr::comp2(&q1, &q3), -1);
  ok &= check_int("comp2 bp greater", smr::comp2(&q3, &q1), 1);
  ok &= check_int("comp2 chr less", smr::comp2(&q1, &q4), -1);
  ok &= check_int("comp2 chr greater", smr::comp2(&q4, &q1), 1);

  smr::snpinfolst s1{};
  s1.snpchr_ = 1;
  s1.bp_ = 100;
  s1.estn_ = 0.5f;
  smr::snpinfolst s2 = s1;
  smr::snpinfolst s3 = s1;
  s3.bp_ = 200;
  s3.estn_ = 0.25f;
  smr::snpinfolst s4 = s1;
  s4.snpchr_ = 2;
  ok &= check_int("comp_esi equal", smr::comp_esi(&s1, &s2), 0);
  ok &= check_int("comp_esi bp less", smr::comp_esi(&s1, &s3), -1);
  ok &= check_int("comp_esi bp greater", smr::comp_esi(&s3, &s1), 1);
  ok &= check_int("comp_esi chr less", smr::comp_esi(&s1, &s4), -1);
  ok &= check_int("comp_esi chr greater", smr::comp_esi(&s4, &s1), 1);
  ok &= check_int("comp_estn equal", smr::comp_estn(&s1, &s2), 0);
  ok &= check_int("comp_estn less", smr::comp_estn(&s3, &s1), -1);
  ok &= check_int("comp_estn greater", smr::comp_estn(&s1, &s3), 1);

  smr::info4trans t1{};
  t1.snpchr_ = 1;
  t1.bp_ = 100;
  smr::info4trans t2 = t1;
  smr::info4trans t3 = t1;
  t3.bp_ = 200;
  smr::info4trans t4 = t1;
  t4.snpchr_ = 2;
  ok &= check_int("comp_i4tran equal", smr::comp_i4tran(&t1, &t2), 0);
  ok &= check_int("comp_i4tran bp less", smr::comp_i4tran(&t1, &t3), -1);
  ok &= check_int("comp_i4tran bp greater", smr::comp_i4tran(&t3, &t1), 1);
  ok &= check_int("comp_i4tran chr less", smr::comp_i4tran(&t1, &t4), -1);
  ok &= check_int("comp_i4tran chr greater", smr::comp_i4tran(&t4, &t1), 1);
  return ok;
}

bool test_nonpacked_mu_and_zscore_vec() {
  bool ok = true;
  smr::BedData b{};
  b.autosome_num_ = 22;
  b.snp_num_ = 2;
  b.chr_ = {1, 1};
  b.include_ = {0, 1};
  b.keep_ = {0, 1, 2};
  b.sex_ = {1, 2, 1};
  b.allele1_ = {"A", "G"};
  b.allele2_ = {"G", "A"};
  b.ref_a_ = {"A", "A"};
  b.snp_1_ = {{false, false, true}, {true, false, true}};
  b.snp_2_ = {{false, true, true}, {false, true, true}};

  smr::calcu_mu(&b);
  ok &= check_int("calcu_mu bitplane mu size", b.mu_.size(), 2);
  ok &= check_double_tol("calcu_mu bitplane unflipped mu", b.mu_[0], 1.0, 1e-12);
  ok &= check_double_tol("calcu_mu bitplane flipped missing mu", b.mu_[1], 0.5, 1e-12);

  Eigen::VectorXf x;
  smr::make_geno_zscore_vec(&b, 0, x, true);
  ok &= check_int("make_geno_zscore_vec bitplane unflipped size", x.size(), 3);
  const double expected_x[] = {-1.0, 0.0, 1.0};
  for (Eigen::Index i = 0; i < x.size(); ++i) {
    ok &= check_double_tol("make_geno_zscore_vec bitplane unflipped[" + std::to_string(i) + "]",
                           x(i), expected_x[i], 1e-12);
  }

  Eigen::VectorXf x2(3);
  smr::make_geno_zscore_vec(&b, 1, x2, false);
  ok &= check_int("make_geno_zscore_vec bitplane flipped size", x2.size(), 3);
  const double expected_x2[] = {0.0, 1.0, -1.0};
  for (Eigen::Index i = 0; i < x2.size(); ++i) {
    ok &= check_double_tol("make_geno_zscore_vec bitplane flipped[" + std::to_string(i) + "]",
                           x2(i), expected_x2[i], 1e-12);
  }
  return ok;
}

bool test_ld_calc_o2m_centered() {
  bool ok = true;
  Eigen::MatrixXd X(3, 2);
  X.col(0) << 1, 2, 2;
  X.col(1) << 2, 2, -1;
  Eigen::VectorXd ld_v;
  smr::ld_calc_o2m(ld_v, 1, X, true);
  ok &= check_int("ld_calc_o2m centered size", ld_v.size(), 2);
  ok &= check_double_tol("ld_calc_o2m centered col0", ld_v(0), 4.0 / 9.0, 1e-12);
  ok &= check_double_tol("ld_calc_o2m centered col1", ld_v(1), 1.0, 1e-12);
  return ok;
}

}  // namespace

int main() {
  int failures = 0;
  failures += !test_freq_ck_fail();
  failures += !test_get_square_idxes();
  failures += !test_rm_cor_sbat();
  failures += !test_update_ge_indx();
  failures += !test_fill_smr_wk_binfo_bounds();
  failures += !test_fill_smr_wk_binfo_cis();
  failures += !test_fill_smr_wk_ldinfo_cis();
  failures += !test_fill_smr_wk_dense_technical_filter();
  failures += !test_fill_trans_smr_wk_binfo();
  failures += !test_fill_trans_smr_wk_ldinfo();
  failures += !test_cor_calc_ldinfo();
  failures += !test_bld_mmap_file_io();
  failures += !test_heidi_test_new_ldinfo();
  failures += !test_heidi_test_ref_new_ldinfo();
  failures += !test_heidi_binfo_helpers();
  failures += !test_setbased_pvalue_oracle();
  failures += !test_slct_trans_per_prb();
  failures += !test_max_zsmr_id();
  failures += !test_smr_heidi_func_memory_and_reporting();
  failures += !test_comp_equal_branches();
  failures += !test_allele_check_binfo_gwas_eqtl();
  failures += !test_allele_check_ldinfo_gwas_eqtl();
  failures += !test_allele_check_gwas_eqtl();
  failures += !test_allele_check_eqtl_dense();
  failures += !test_allele_check_eqtl_sparse();
  failures += !test_allele_check_binfo_etrait_dense();
  failures += !test_allele_check_binfo_etrait_sparse();
  failures += !test_nonpacked_mu_and_zscore_vec();
  failures += !test_ld_calc_o2m_centered();
  if (failures != 0) {
    std::cerr << failures << " numeric cases failed\n";
    return 1;
  }
  std::cout << "All numeric cases passed\n";
  return 0;
}
