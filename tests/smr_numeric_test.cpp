#include "SMR_data.hpp"
#include "data/genotype/bed_file.hpp"
#include "data/genotype/ld_matrix.hpp"

#include <cmath>
#include <cstdint>
#include <cstdio>
#include <iostream>
#include <map>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>

int thread_num = 1;
int MAX_NUM_LD = 500;
bool mute = true;
bool forcefrqck = false;
FILE* techeQTLfile = nullptr;
char* outFileName = nullptr;

namespace SMRDATA {
bool freq_ck_fail(double bfrq, double gfrq, double efrq, double freqthresh);
void allele_check(eqtlInfo* etrait, eqtlInfo* esdata);
long fill_trans_smr_wk(bInfo* bdata, gwasData* gdata, eqtlInfo* esdata, SMRWK* smrwk, std::vector<int>& topTransRowid,
                       std::vector<int>& topTransBP, std::vector<int>& topTransChr, const char* refSNP, int cis_itvl,
                       int trans_itvl, bool heidioffFlag, int tridx);
long fill_trans_smr_wk(ldInfo* ldinfo, gwasData* gdata, eqtlInfo* esdata, SMRWK* smrwk,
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
  int cur_id;
  double bxz;
  double sexz;
  double zxz;
  double byz;
  double seyz;
  double pyz;
  double freq;
  int bp;
  int chrom;
  std::string rs;
  std::string allele1;
  std::string allele2;
};

bool check_smr_wk(const std::string& name, const SMRDATA::SMRWK& wk, const std::vector<SmrExpected>& expected) {
  bool ok = true;
  std::vector<std::uint32_t> cur_id;
  std::vector<double> bxz, sexz, zxz, byz, seyz, pyz, freq;
  std::vector<int> bp, chrom;
  std::vector<std::string> rs, allele1, allele2;
  for (const auto& snp : expected) {
    cur_id.push_back(static_cast<std::uint32_t>(snp.cur_id));
    bxz.push_back(snp.bxz);
    sexz.push_back(snp.sexz);
    zxz.push_back(snp.zxz);
    byz.push_back(snp.byz);
    seyz.push_back(snp.seyz);
    pyz.push_back(snp.pyz);
    freq.push_back(snp.freq);
    bp.push_back(snp.bp);
    chrom.push_back(snp.chrom);
    rs.push_back(snp.rs);
    allele1.push_back(snp.allele1);
    allele2.push_back(snp.allele2);
  }
  ok &= check_vector(name + " curId", wk.curId, cur_id);
  ok &= check_double_vector(name + " bxz", wk.bxz, bxz);
  ok &= check_double_vector(name + " sexz", wk.sexz, sexz);
  ok &= check_double_vector(name + " zxz", wk.zxz, zxz);
  ok &= check_double_vector(name + " byz", wk.byz, byz);
  ok &= check_double_vector(name + " seyz", wk.seyz, seyz);
  ok &= check_double_vector(name + " pyz", wk.pyz, pyz);
  ok &= check_double_vector(name + " freq", wk.freq, freq);
  ok &= check_vector(name + " bpsnp", wk.bpsnp, bp);
  ok &= check_vector(name + " snpchrom", wk.snpchrom, chrom);
  ok &= check_vector(name + " rs", wk.rs, rs);
  ok &= check_vector(name + " allele1", wk.allele1, allele1);
  ok &= check_vector(name + " allele2", wk.allele2, allele2);
  return ok;
}

void set_eqtl_snp_geometry(SMRDATA::eqtlInfo& esdata) {
  esdata._snpNum = 8;
  esdata._probNum = 1;
  esdata._esi_chr = {1, 1, 1, 1, 1, 1, 2, 2};
  esdata._esi_bp = {1000, 1200, 1300, 1500, 1800, 2100, 1300, 1500};
  esdata._esi_rs = {"rs0", "rs1", "rs2", "rs3", "rs4", "rs5", "rs6", "rs7"};
  esdata._esi_gd = {0, 1, 2, 3, 4, 5, 6, 7};
  esdata._esi_allele1 = {"A", "A", "A", "A", "A", "A", "C", "C"};
  esdata._esi_allele2 = {"G", "G", "G", "G", "G", "G", "T", "T"};
  esdata._esi_freq = {0.125, 0.25, 0.4375, 0.5, 0.625, 0.75, 0.875, 0.0625};
  esdata._esi_include = {0, 1, 2, 3, 4, 5, 6, 7};
  for (int i = 0; i < 8; ++i) esdata._snp_name_map.emplace(esdata._esi_rs[i], i);
  esdata._epi_chr = {1};
  esdata._epi_bp = {1500};
  esdata._epi_prbID = {"probe0"};
  esdata._epi_gene = {"gene0"};
  esdata._epi_orien = {'+'};
  esdata._include = {0};
}

SMRDATA::eqtlInfo make_dense_fill_eqtl() {
  SMRDATA::eqtlInfo esdata;
  set_eqtl_snp_geometry(esdata);
  esdata._bxz = {{0.5, 0.25, 1.0, 0.75, 1.25, 0.125, 0.5, 0.5}};
  esdata._sexz = {{0.25, 0.125, -9.0, 0.25, 0.125, 0.0625, 0.125, 0.125}};
  esdata._esi_position_sorted = true;
  return esdata;
}

SMRDATA::eqtlInfo make_sparse_fill_eqtl() {
  SMRDATA::eqtlInfo esdata;
  set_eqtl_snp_geometry(esdata);
  esdata._rowid = {4, 2, 1, 5, 3, 0, 7, 6};
  esdata._cols = {0, 8};
  esdata._val = {0.5,  0.25, 0.75, 1.0,  1.5,  0.125, 0.375, 0.625, 0.125, 0.0625,
                 0.25, 0.5,  0.5,  0.0625, 0.125, 0.25};
  esdata._esi_position_sorted = false;
  return esdata;
}

SMRDATA::gwasData make_fill_gwas() {
  SMRDATA::gwasData gdata;
  gdata.snpNum = 8;
  gdata.snpName = {"rs0", "rs1", "rs2", "rs3", "rs4", "rs5", "rs6", "rs7"};
  gdata.snpBp = {1000, 1200, 1300, 1500, 1800, 2100, 1300, 1500};
  gdata.allele_1.assign(8, "A");
  gdata.allele_2.assign(8, "G");
  gdata.freq.assign(8, 0.5);
  gdata.byz = {1.5, 2.5, 3.5, 4.5, 5.5, 6.5, 7.5, 8.5};
  gdata.seyz = {0.5, 0.25, 0.75, 0.125, -9.0, 0.375, 0.625, 0.875};
  gdata.pvalue = {0.0625, 0.125, 0.1875, 0.25, 0.3125, 0.375, 0.4375, 0.5};
  gdata._include = {0, 1, 2, 3, 4, 5, 6, 7};
  for (int i = 0; i < 8; ++i) gdata._snp_name_map.emplace(gdata.snpName[i], i);
  return gdata;
}

SMRDATA::bInfo make_fill_binfo() {
  SMRDATA::bInfo bdata;
  bdata._snp_num = 8;
  bdata._snp_name = {"rs0", "rs1", "rs2", "rs3", "rs4", "rs5", "rs6", "rs7"};
  for (int i = 0; i < 8; ++i) bdata._snp_name_map.emplace(bdata._snp_name[i], i);
  bdata._include = {4, 7, 2, 5, 0, 3, 6, 1};
  bdata._mu = {0.25, 0.5, 0.75, 1.0, 1.25, 1.5, 1.75, 2.0};
  bdata._allele1.assign(8, "A");
  bdata._allele2.assign(8, "G");
  bdata._ref_A.assign(8, "A");
  bdata._other_A.assign(8, "G");
  return bdata;
}

SMRDATA::ldInfo make_fill_ldinfo() {
  SMRDATA::ldInfo ldinfo;
  ldinfo._snpNum = 8;
  ldinfo._esi_include = {2, 5, 0, 7, 1, 4, 6, 3};
  ldinfo._esi_freq = {0.9375, 0.8125, 0.6875, 0.5625, 0.4375, 0.3125, 0.1875, 0.0625};
  ldinfo._esi_rs = {"rs0", "rs1", "rs2", "rs3", "rs4", "rs5", "rs6", "rs7"};
  ldinfo._esi_allele1.assign(8, "A");
  ldinfo._esi_allele2.assign(8, "G");
  ldinfo._esi_chr = {1, 1, 1, 1, 1, 1, 2, 2};
  ldinfo._esi_bp = {1000, 1200, 1300, 1500, 1800, 2100, 1300, 1500};
  ldinfo._esi_gd.assign(8, 0);
  for (int i = 0; i < 8; ++i) ldinfo._snp_name_map.emplace(ldinfo._esi_rs[i], i);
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

SMRDATA::ldInfo make_bld_ldinfo() {
  SMRDATA::ldInfo ldinfo;
  ldinfo._snpNum = 4;
  ldinfo._esi_chr = {1, 1, 1, 1};
  ldinfo._esi_bp = {1000, 2000, 3000, 4000};
  ldinfo._esi_rs = {"rs0", "rs1", "rs2", "rs3"};
  ldinfo._esi_allele1.assign(4, "A");
  ldinfo._esi_allele2.assign(4, "G");
  ldinfo._esi_gd.assign(4, 0);
  ldinfo._esi_freq = {0.125, 0.25, 0.375, 0.5};
  ldinfo._esi_include = {0, 1, 2, 3};
  ldinfo._cols = {0, 3, 5, 6, 6};
  return ldinfo;
}

SMRDATA::SMRWK make_heidi_work() {
  SMRDATA::SMRWK wk;
  wk.cur_chr = 1;
  wk.cur_prbidx = 0;
  wk.bxz = {8.0, 5.0, 6.0, 3.5};
  wk.sexz = {1.0, 1.0, 1.0, 1.0};
  wk.zxz = {8.0, 5.0, 6.0, 3.5};
  wk.byz = {10.0, 8.0, 9.0, 5.0};
  wk.seyz = {1.0, 0.75, 0.85, 0.5};
  wk.pyz = {0.0625, 0.125, 0.1875, 0.25};
  wk.freq = {0.5, 0.4, 0.3, 0.2};
  wk.curId = {0, 1, 2, 3};
  wk.bpsnp = {1000, 2000, 3000, 4000};
  wk.snpchrom = {1, 1, 1, 1};
  wk.rs = {"rs0", "rs1", "rs2", "rs3"};
  wk.allele1.assign(4, "A");
  wk.allele2.assign(4, "G");
  return wk;
}

SMRDATA::bInfo make_binfo_from_dosages(const std::vector<std::vector<int>>& snps) {
  SMRDATA::bInfo bdata;
  bdata._snp_num = static_cast<int>(snps.size());
  bdata._snp_name = {"rs0", "rs1", "rs2", "rs3"};
  for (int i = 0; i < bdata._snp_num; ++i) bdata._snp_name_map.emplace(bdata._snp_name[i], i);
  bdata._include = {0, 1, 2, 3};
  bdata._mu.assign(4, 1.0);
  bdata._allele1.assign(4, "A");
  bdata._allele2.assign(4, "G");
  bdata._ref_A.assign(4, "A");
  bdata._other_A.assign(4, "G");
  const int n_indi = static_cast<int>(snps[0].size());
  bdata._keep.resize(n_indi);
  for (int i = 0; i < n_indi; ++i) bdata._keep[i] = i;
  bdata._snp_1.resize(snps.size());
  bdata._snp_2.resize(snps.size());
  for (std::size_t k = 0; k < snps.size(); ++k) {
    bdata._snp_1[k].resize(n_indi);
    bdata._snp_2[k].resize(n_indi);
    for (int i = 0; i < n_indi; ++i) {
      const int dosage = snps[k][i];
      bdata._snp_1[k][i] = (dosage == 2);
      bdata._snp_2[k][i] = (dosage == 1 || dosage == 2);
    }
  }
  return bdata;
}

SMRDATA::info4trans make_trans_snp(const char* rs, const char* a1, const char* a2, int chr, int bp, float beta,
                                   float se) {
  SMRDATA::info4trans snp{};
  snp.snprs = const_cast<char*>(rs);
  snp.a1 = const_cast<char*>(a1);
  snp.a2 = const_cast<char*>(a2);
  snp.snpchr = chr;
  snp.bp = bp;
  snp.beta = beta;
  snp.se = se;
  return snp;
}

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
    const char* name;
    double bfrq;
    double gfrq;
    double efrq;
    double thresh;
    bool expected;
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
    ok &= check_bool(std::string("freq_ck_fail ") + c.name,
                     SMRDATA::freq_ck_fail(c.bfrq, c.gfrq, c.efrq, c.thresh), c.expected);
  }
  return ok;
}

bool test_get_square_idxes() {
  bool ok = true;
  Eigen::VectorXd zsxz(9);
  zsxz << 0.0, 0.5, 1.0, -1.0, 1.0000002, 1.000002, -1.001, 2.0, -1.002;
  std::vector<int> sn_ids = {7, 9};
  SMRDATA::get_square_idxes(sn_ids, zsxz, 1.0);
  ok &= check_vector("get_square_idxes append", sn_ids, std::vector<int>{7, 9, 5, 6, 7, 8});
  return ok;
}

bool test_rm_cor_sbat() {
  bool ok = true;

  Eigen::MatrixXd no_edges = Eigen::MatrixXd::Zero(3, 3);
  no_edges(1, 0) = 0.8;
  no_edges(2, 1) = -0.5;
  std::vector<int> removed = {4};
  SMRDATA::rm_cor_sbat(no_edges, 0.8, 3, removed);
  ok &= check_vector("rm_cor_sbat no edges leaves output", removed, std::vector<int>{4});

  Eigen::MatrixXd chain = Eigen::MatrixXd::Zero(4, 4);
  chain(1, 0) = 0.9;
  chain(2, 1) = -0.85;
  chain(2, 0) = 0.1;
  chain(3, 2) = 0.8;
  removed = {99};
  SMRDATA::rm_cor_sbat(chain, 0.8, 4, removed);
  ok &= check_vector("rm_cor_sbat chain", removed, std::vector<int>{1});

  Eigen::MatrixXd triangle = Eigen::MatrixXd::Zero(4, 4);
  triangle(1, 0) = 0.9;
  triangle(2, 0) = -0.9;
  triangle(2, 1) = 0.9;
  removed = {};
  SMRDATA::rm_cor_sbat(triangle, 0.8, 4, removed);
  ok &= check_vector("rm_cor_sbat triangle tie", removed, std::vector<int>{0, 1});

  Eigen::MatrixXd star = Eigen::MatrixXd::Zero(4, 4);
  star(3, 0) = 0.9;
  star(3, 1) = -0.9;
  star(3, 2) = 0.9;
  star(1, 0) = 0.1;
  removed = {};
  SMRDATA::rm_cor_sbat(star, 0.8, 4, removed);
  ok &= check_vector("rm_cor_sbat star", removed, std::vector<int>{3});
  return ok;
}

bool test_update_ge_indx() {
  bool ok = true;

  SMRDATA::bInfo bdata;
  SMRDATA::gwasData gdata;
  SMRDATA::eqtlInfo esdata;
  bdata._include = {3, 1, 5};
  gdata._include = {10, 11, 12, 13, 14, 15, 16};
  esdata._esi_include = {20, 21, 22, 23, 24, 25, 26};
  SMRDATA::update_geIndx(&bdata, &gdata, &esdata);
  ok &= check_vector("update_geIndx bInfo/gwas gdata", gdata._include, std::vector<int>{13, 11, 15});
  ok &= check_vector("update_geIndx bInfo/gwas esdata", esdata._esi_include, std::vector<int>{23, 21, 25});

  SMRDATA::eqtlInfo etrait;
  bdata._include = {2, 0, 1};
  etrait._esi_include = {100, 101, 102};
  esdata._esi_include = {200, 201, 202};
  SMRDATA::update_geIndx(&bdata, &etrait, &esdata);
  ok &= check_vector("update_geIndx bInfo/eqtl etrait", etrait._esi_include, std::vector<int>{102, 100, 101});
  ok &= check_vector("update_geIndx bInfo/eqtl esdata", esdata._esi_include, std::vector<int>{202, 200, 201});
  return ok;
}

bool test_fill_smr_wk_binfo_bounds() {
  bool ok = true;
  SMRDATA::eqtlInfo esdata = make_dense_fill_eqtl();
  SMRDATA::gwasData gdata = make_fill_gwas();
  SMRDATA::bInfo bdata = make_fill_binfo();

  SMRDATA::SMRWK wk;
  wk.cur_chr = 1;
  wk.cur_prbidx = 0;
  long maxid = SMRDATA::fill_smr_wk(&bdata, &gdata, &esdata, &wk, "rs3", 1200, 1800, false);
  ok &= check_int("fill bInfo bounds dense maxid", maxid, 1);
  ok &= check_smr_wk("fill bInfo bounds dense heidioff false", wk, dense_bounds_expected(1.0, 0.75, 0.125));

  SMRDATA::SMRWK wkh;
  wkh.cur_chr = 1;
  wkh.cur_prbidx = 0;
  maxid = SMRDATA::fill_smr_wk(&bdata, &gdata, &esdata, &wkh, nullptr, 1200, 1800, true);
  ok &= check_int("fill bInfo bounds dense nullptr maxid", maxid, -9);
  ok &= check_smr_wk("fill bInfo bounds dense heidioff true", wkh, dense_bounds_expected(0.25, 0.5, 0.625));

  SMRDATA::SMRWK wko;
  wko.cur_chr = 1;
  wko.cur_prbidx = 0;
  maxid = SMRDATA::fill_smr_wk(&bdata, &gdata, &esdata, &wko, "rs0", 1200, 1800, false);
  ok &= check_int("fill bInfo bounds dense outside refSNP", maxid, -9);

  SMRDATA::SMRWK wkc;
  wkc.cur_chr = 2;
  wkc.cur_prbidx = 0;
  maxid = SMRDATA::fill_smr_wk(&bdata, &gdata, &esdata, &wkc, "rs3", 1200, 1800, false);
  ok &= check_int("fill bInfo bounds dense chr mismatch maxid", maxid, -9);
  ok &= check_bool("fill bInfo bounds dense chr mismatch empty", wkc.rs.empty(), true);

  SMRDATA::eqtlInfo unsorted = esdata;
  unsorted._esi_position_sorted = false;
  SMRDATA::SMRWK wku;
  wku.cur_chr = 1;
  wku.cur_prbidx = 0;
  maxid = SMRDATA::fill_smr_wk(&bdata, &gdata, &unsorted, &wku, "rs3", 1200, 1800, false);
  ok &= check_int("fill bInfo bounds dense unsorted maxid", maxid, 1);
  ok &= check_smr_wk("fill bInfo bounds dense unsorted", wku, dense_bounds_expected(1.0, 0.75, 0.125));

  SMRDATA::eqtlInfo sparse = make_sparse_fill_eqtl();
  SMRDATA::SMRWK wks;
  wks.cur_chr = 1;
  wks.cur_prbidx = 0;
  maxid = SMRDATA::fill_smr_wk(&bdata, &gdata, &sparse, &wks, "rs3", 1200, 1800, false);
  ok &= check_int("fill bInfo bounds sparse maxid", maxid, 3);
  ok &= check_smr_wk("fill bInfo bounds sparse heidioff false", wks,
                     sparse_bounds_expected(0.125, 0.375, 1.0, 0.75));

  SMRDATA::SMRWK wksh;
  wksh.cur_chr = 1;
  wksh.cur_prbidx = 0;
  maxid = SMRDATA::fill_smr_wk(&bdata, &gdata, &sparse, &wksh, "rs5", 1200, 1800, true);
  ok &= check_int("fill bInfo bounds sparse outside refSNP", maxid, -9);
  ok &= check_smr_wk("fill bInfo bounds sparse heidioff true", wksh,
                     sparse_bounds_expected(0.625, 0.4375, 0.25, 0.5));
  return ok;
}

bool test_fill_smr_wk_binfo_cis() {
  bool ok = true;
  SMRDATA::eqtlInfo esdata = make_dense_fill_eqtl();
  SMRDATA::gwasData gdata = make_fill_gwas();
  SMRDATA::bInfo bdata = make_fill_binfo();

  SMRDATA::SMRWK wk;
  wk.cur_chr = 1;
  wk.cur_prbidx = 0;
  long maxid = SMRDATA::fill_smr_wk(&bdata, &gdata, &esdata, &wk, "rs3", 400, false);
  ok &= check_int("fill bInfo cis dense maxid", maxid, 1);
  ok &= check_smr_wk("fill bInfo cis dense heidioff false", wk, dense_cis_expected(1.0, 0.75));

  SMRDATA::SMRWK wkh;
  wkh.cur_chr = 1;
  wkh.cur_prbidx = 0;
  maxid = SMRDATA::fill_smr_wk(&bdata, &gdata, &esdata, &wkh, "rs4", 400, true);
  ok &= check_int("fill bInfo cis dense missing gwas SE refSNP", maxid, -9);
  ok &= check_smr_wk("fill bInfo cis dense heidioff true", wkh, dense_cis_expected(0.25, 0.5));

  SMRDATA::eqtlInfo sparse = make_sparse_fill_eqtl();
  SMRDATA::SMRWK wks;
  wks.cur_chr = 1;
  wks.cur_prbidx = 0;
  maxid = SMRDATA::fill_smr_wk(&bdata, &gdata, &sparse, &wks, "rs3", 400, false);
  ok &= check_int("fill bInfo cis sparse maxid", maxid, 2);
  ok &= check_smr_wk("fill bInfo cis sparse heidioff false", wks, sparse_cis_expected(0.375, 1.0, 0.75));

  SMRDATA::SMRWK wksh;
  wksh.cur_chr = 1;
  wksh.cur_prbidx = 0;
  maxid = SMRDATA::fill_smr_wk(&bdata, &gdata, &sparse, &wksh, "rs4", 400, true);
  ok &= check_int("fill bInfo cis sparse missing gwas SE refSNP", maxid, -9);
  ok &= check_smr_wk("fill bInfo cis sparse heidioff true", wksh, sparse_cis_expected(0.4375, 0.25, 0.5));
  return ok;
}

bool test_fill_smr_wk_ldinfo_cis() {
  bool ok = true;
  SMRDATA::eqtlInfo esdata = make_dense_fill_eqtl();
  SMRDATA::gwasData gdata = make_fill_gwas();
  SMRDATA::ldInfo ldinfo = make_fill_ldinfo();

  SMRDATA::SMRWK wk;
  wk.cur_chr = 1;
  wk.cur_prbidx = 0;
  long maxid = SMRDATA::fill_smr_wk(&ldinfo, &gdata, &esdata, &wk, "rs3", 400, false);
  ok &= check_int("fill ldInfo cis dense maxid", maxid, 1);
  ok &= check_smr_wk("fill ldInfo cis dense heidioff false", wk, dense_cis_expected(0.3125, 0.0625));

  SMRDATA::SMRWK wkh;
  wkh.cur_chr = 1;
  wkh.cur_prbidx = 0;
  maxid = SMRDATA::fill_smr_wk(&ldinfo, &gdata, &esdata, &wkh, nullptr, 400, true);
  ok &= check_int("fill ldInfo cis dense heidioff nullptr", maxid, -9);
  ok &= check_smr_wk("fill ldInfo cis dense heidioff true", wkh, dense_cis_expected(0.25, 0.5));

  SMRDATA::eqtlInfo sparse = make_sparse_fill_eqtl();
  SMRDATA::SMRWK wks;
  wks.cur_chr = 1;
  wks.cur_prbidx = 0;
  maxid = SMRDATA::fill_smr_wk(&ldinfo, &gdata, &sparse, &wks, "rs3", 400, false);
  ok &= check_int("fill ldInfo cis sparse maxid", maxid, 2);
  ok &= check_smr_wk("fill ldInfo cis sparse heidioff false", wks, sparse_cis_expected(0.9375, 0.3125, 0.0625));

  SMRDATA::SMRWK wksh;
  wksh.cur_chr = 1;
  wksh.cur_prbidx = 0;
  maxid = SMRDATA::fill_smr_wk(&ldinfo, &gdata, &sparse, &wksh, "rs4", 400, true);
  ok &= check_int("fill ldInfo cis sparse missing gwas SE refSNP", maxid, -9);
  ok &= check_smr_wk("fill ldInfo cis sparse heidioff true", wksh, sparse_cis_expected(0.4375, 0.25, 0.5));
  return ok;
}

bool test_fill_trans_smr_wk_binfo() {
  bool ok = true;
  SMRDATA::eqtlInfo dense = make_dense_fill_eqtl();
  SMRDATA::gwasData gdata = make_fill_gwas();
  SMRDATA::bInfo bdata = make_fill_binfo();

  std::vector<int> topRow = {0, 3};
  std::vector<int> topBP = {1000, 1500};
  std::vector<int> topChr = {1, 1};
  SMRDATA::SMRWK wk;
  wk.cur_chr = 1;
  wk.cur_prbidx = 0;
  long maxid = SMRDATA::fill_trans_smr_wk(&bdata, &gdata, &dense, &wk, topRow, topBP, topChr, "rs1", 0, 300, false,
                                          1);
  ok &= check_int("fill_trans bInfo dense backward maxid", maxid, 1);
  const std::vector<SmrExpected> dense_false_expected = {
      {3, 0.75, 0.25, 3.0, 4.5, 0.125, 0.25, 0.75, 1500, 1, "rs3", "A", "G"},
      {1, 0.25, 0.125, 2.0, 2.5, 0.25, 0.125, 1.0, 1200, 1, "rs1", "A", "G"},
  };
  ok &= check_smr_wk("fill_trans bInfo dense backward heidioff false", wk, dense_false_expected);

  std::vector<int> topRowOne = {1};
  std::vector<int> topBPOne = {1200};
  std::vector<int> topChrOne = {1};
  SMRDATA::SMRWK wkh;
  wkh.cur_chr = 1;
  wkh.cur_prbidx = 0;
  maxid = SMRDATA::fill_trans_smr_wk(&bdata, &gdata, &dense, &wkh, topRowOne, topBPOne, topChrOne, "rs3", 0, 300,
                                     true, 0);
  ok &= check_int("fill_trans bInfo dense forward maxid", maxid, 2);
  const std::vector<SmrExpected> dense_true_expected = {
      {1, 0.25, 0.125, 2.0, 2.5, 0.25, 0.125, 0.25, 1200, 1, "rs1", "A", "G"},
      {0, 0.5, 0.25, 2.0, 1.5, 0.5, 0.0625, 0.125, 1000, 1, "rs0", "A", "G"},
      {3, 0.75, 0.25, 3.0, 4.5, 0.125, 0.25, 0.5, 1500, 1, "rs3", "A", "G"},
  };
  ok &= check_smr_wk("fill_trans bInfo dense forward heidioff true", wkh, dense_true_expected);

  SMRDATA::SMRWK wkf;
  wkf.cur_chr = 1;
  wkf.cur_prbidx = 0;
  maxid = SMRDATA::fill_trans_smr_wk(&bdata, &gdata, &dense, &wkf, topRowOne, topBPOne, topChrOne, "rs3", 0, 300,
                                     false, 0);
  ok &= check_int("fill_trans bInfo dense forward heidioff false maxid", maxid, 2);
  const std::vector<SmrExpected> dense_forward_false_expected = {
      {1, 0.25, 0.125, 2.0, 2.5, 0.25, 0.125, 1.0, 1200, 1, "rs1", "A", "G"},
      {0, 0.5, 0.25, 2.0, 1.5, 0.5, 0.0625, 0.625, 1000, 1, "rs0", "A", "G"},
      {3, 0.75, 0.25, 3.0, 4.5, 0.125, 0.25, 0.75, 1500, 1, "rs3", "A", "G"},
  };
  ok &= check_smr_wk("fill_trans bInfo dense forward heidioff false", wkf, dense_forward_false_expected);

  SMRDATA::eqtlInfo sparse = make_sparse_fill_eqtl();
  std::vector<int> sparseRow = {0};
  std::vector<int> sparseBP = {1300};
  std::vector<int> sparseChr = {1};
  SMRDATA::SMRWK wks;
  wks.cur_chr = 1;
  wks.cur_prbidx = 0;
  maxid = SMRDATA::fill_trans_smr_wk(&bdata, &gdata, &sparse, &wks, sparseRow, sparseBP, sparseChr, "rs3", 0, 300,
                                     false, 0);
  ok &= check_int("fill_trans bInfo sparse maxid", maxid, 2);
  const std::vector<SmrExpected> sparse_false_expected = {
      {2, 0.25, 0.0625, 4.0, 3.5, 0.75, 0.1875, 0.375, 1300, 1, "rs2", "A", "G"},
      {1, 0.75, 0.25, 3.0, 2.5, 0.25, 0.125, 1.0, 1200, 1, "rs1", "A", "G"},
      {3, 1.5, 0.5, 3.0, 4.5, 0.125, 0.25, 0.75, 1500, 1, "rs3", "A", "G"},
      {0, 0.125, 0.0625, 2.0, 1.5, 0.5, 0.0625, 0.625, 1000, 1, "rs0", "A", "G"},
  };
  ok &= check_smr_wk("fill_trans bInfo sparse heidioff false", wks, sparse_false_expected);

  SMRDATA::SMRWK wksh;
  wksh.cur_chr = 1;
  wksh.cur_prbidx = 0;
  maxid = SMRDATA::fill_trans_smr_wk(&bdata, &gdata, &sparse, &wksh, sparseRow, sparseBP, sparseChr, nullptr, 0, 300,
                                     true, 0);
  ok &= check_int("fill_trans bInfo sparse heidioff true maxid", maxid, 0);
  const std::vector<SmrExpected> sparse_true_expected = {
      {2, 0.25, 0.0625, 4.0, 3.5, 0.75, 0.1875, 0.4375, 1300, 1, "rs2", "A", "G"},
      {1, 0.75, 0.25, 3.0, 2.5, 0.25, 0.125, 0.25, 1200, 1, "rs1", "A", "G"},
      {3, 1.5, 0.5, 3.0, 4.5, 0.125, 0.25, 0.5, 1500, 1, "rs3", "A", "G"},
      {0, 0.125, 0.0625, 2.0, 1.5, 0.5, 0.0625, 0.125, 1000, 1, "rs0", "A", "G"},
  };
  ok &= check_smr_wk("fill_trans bInfo sparse heidioff true", wksh, sparse_true_expected);
  return ok;
}

bool test_fill_trans_smr_wk_ldinfo() {
  bool ok = true;
  SMRDATA::eqtlInfo dense = make_dense_fill_eqtl();
  SMRDATA::gwasData gdata = make_fill_gwas();
  SMRDATA::ldInfo ldinfo = make_fill_ldinfo();

  std::vector<int> topRow = {0, 3};
  std::vector<int> topBP = {1000, 1500};
  std::vector<int> topChr = {1, 1};
  SMRDATA::SMRWK wk;
  wk.cur_chr = 1;
  wk.cur_prbidx = 0;
  long maxid = SMRDATA::fill_trans_smr_wk(&ldinfo, &gdata, &dense, &wk, topRow, topBP, topChr, "rs1", 0, 300, false,
                                          1);
  ok &= check_int("fill_trans ldInfo dense backward maxid", maxid, 1);
  const std::vector<SmrExpected> dense_false_expected = {
      {3, 0.75, 0.25, 3.0, 4.5, 0.125, 0.25, 0.0625, 1500, 1, "rs3", "A", "G"},
      {1, 0.25, 0.125, 2.0, 2.5, 0.25, 0.125, 0.3125, 1200, 1, "rs1", "A", "G"},
  };
  ok &= check_smr_wk("fill_trans ldInfo dense backward heidioff false", wk, dense_false_expected);

  std::vector<int> topRowOne = {1};
  std::vector<int> topBPOne = {1200};
  std::vector<int> topChrOne = {1};
  SMRDATA::SMRWK wkh;
  wkh.cur_chr = 1;
  wkh.cur_prbidx = 0;
  maxid = SMRDATA::fill_trans_smr_wk(&ldinfo, &gdata, &dense, &wkh, topRowOne, topBPOne, topChrOne, "rs3", 0, 300,
                                     true, 0);
  ok &= check_int("fill_trans ldInfo dense forward heidioff true maxid", maxid, 2);
  const std::vector<SmrExpected> dense_true_expected = {
      {1, 0.25, 0.125, 2.0, 2.5, 0.25, 0.125, 0.25, 1200, 1, "rs1", "A", "G"},
      {0, 0.5, 0.25, 2.0, 1.5, 0.5, 0.0625, 0.125, 1000, 1, "rs0", "A", "G"},
      {3, 0.75, 0.25, 3.0, 4.5, 0.125, 0.25, 0.5, 1500, 1, "rs3", "A", "G"},
  };
  ok &= check_smr_wk("fill_trans ldInfo dense forward heidioff true", wkh, dense_true_expected);

  SMRDATA::SMRWK wkf;
  wkf.cur_chr = 1;
  wkf.cur_prbidx = 0;
  maxid = SMRDATA::fill_trans_smr_wk(&ldinfo, &gdata, &dense, &wkf, topRowOne, topBPOne, topChrOne, "rs3", 0, 300,
                                     false, 0);
  ok &= check_int("fill_trans ldInfo dense forward heidioff false maxid", maxid, 2);
  const std::vector<SmrExpected> dense_forward_false_expected = {
      {1, 0.25, 0.125, 2.0, 2.5, 0.25, 0.125, 0.3125, 1200, 1, "rs1", "A", "G"},
      {0, 0.5, 0.25, 2.0, 1.5, 0.5, 0.0625, 0.6875, 1000, 1, "rs0", "A", "G"},
      {3, 0.75, 0.25, 3.0, 4.5, 0.125, 0.25, 0.0625, 1500, 1, "rs3", "A", "G"},
  };
  ok &= check_smr_wk("fill_trans ldInfo dense forward heidioff false", wkf, dense_forward_false_expected);

  SMRDATA::SMRWK wkn;
  wkn.cur_chr = 1;
  wkn.cur_prbidx = 0;
  maxid = SMRDATA::fill_trans_smr_wk(&ldinfo, &gdata, &dense, &wkn, topRowOne, topBPOne, topChrOne, "rs3", 0, 200,
                                     false, 0);
  ok &= check_int("fill_trans ldInfo dense narrow maxid", maxid, 0);
  const std::vector<SmrExpected> dense_narrow_expected = {
      {1, 0.25, 0.125, 2.0, 2.5, 0.25, 0.125, 0.3125, 1200, 1, "rs1", "A", "G"},
      {0, 0.5, 0.25, 2.0, 1.5, 0.5, 0.0625, 0.6875, 1000, 1, "rs0", "A", "G"},
  };
  ok &= check_smr_wk("fill_trans ldInfo dense narrow window", wkn, dense_narrow_expected);

  SMRDATA::eqtlInfo sparse = make_sparse_fill_eqtl();
  std::vector<int> sparseRow = {0};
  std::vector<int> sparseBP = {1300};
  std::vector<int> sparseChr = {1};
  SMRDATA::SMRWK wks;
  wks.cur_chr = 1;
  wks.cur_prbidx = 0;
  maxid = SMRDATA::fill_trans_smr_wk(&ldinfo, &gdata, &sparse, &wks, sparseRow, sparseBP, sparseChr, "rs3", 0, 300,
                                     false, 0);
  ok &= check_int("fill_trans ldInfo sparse maxid", maxid, 2);
  const std::vector<SmrExpected> sparse_false_expected = {
      {2, 0.25, 0.0625, 4.0, 3.5, 0.75, 0.1875, 0.3125, 1300, 1, "rs2", "A", "G"},
      {1, 0.75, 0.25, 3.0, 2.5, 0.25, 0.125, 0.9375, 1200, 1, "rs1", "A", "G"},
      {3, 1.5, 0.5, 3.0, 4.5, 0.125, 0.25, 0.8125, 1500, 1, "rs3", "A", "G"},
      {0, 0.125, 0.0625, 2.0, 1.5, 0.5, 0.0625, 0.4375, 1000, 1, "rs0", "A", "G"},
  };
  ok &= check_smr_wk("fill_trans ldInfo sparse heidioff false", wks, sparse_false_expected);

  SMRDATA::SMRWK wksh;
  wksh.cur_chr = 1;
  wksh.cur_prbidx = 0;
  maxid = SMRDATA::fill_trans_smr_wk(&ldinfo, &gdata, &sparse, &wksh, sparseRow, sparseBP, sparseChr, "rs4", 0, 300,
                                     true, 0);
  ok &= check_int("fill_trans ldInfo sparse heidioff true maxid", maxid, 0);
  const std::vector<SmrExpected> sparse_true_expected = {
      {2, 0.25, 0.0625, 4.0, 3.5, 0.75, 0.1875, 0.4375, 1300, 1, "rs2", "A", "G"},
      {1, 0.75, 0.25, 3.0, 2.5, 0.25, 0.125, 0.25, 1200, 1, "rs1", "A", "G"},
      {3, 1.5, 0.5, 3.0, 4.5, 0.125, 0.25, 0.5, 1500, 1, "rs3", "A", "G"},
      {0, 0.125, 0.0625, 2.0, 1.5, 0.5, 0.0625, 0.125, 1000, 1, "rs0", "A", "G"},
  };
  ok &= check_smr_wk("fill_trans ldInfo sparse heidioff true", wksh, sparse_true_expected);
  return ok;
}

bool test_fill_smr_wk_dense_technical_filter() {
  bool ok = true;
  SMRDATA::eqtlInfo esdata = make_dense_fill_eqtl();
  esdata._epi_start = {1150};
  esdata._epi_end = {1350};
  SMRDATA::gwasData gdata = make_fill_gwas();
  SMRDATA::bInfo bdata = make_fill_binfo();
  SMRDATA::ldInfo ldinfo = make_fill_ldinfo();
  const std::vector<SmrExpected> binf_cis_expected = {
      {3, 0.75, 0.25, 3.0, 4.5, 0.125, 0.25, 0.75, 1500, 1, "rs3", "A", "G"},
  };
  const std::vector<SmrExpected> ld_cis_expected = {
      {3, 0.75, 0.25, 3.0, 4.5, 0.125, 0.25, 0.0625, 1500, 1, "rs3", "A", "G"},
  };

  SMRDATA::SMRWK wk;
  wk.cur_chr = 1;
  wk.cur_prbidx = 0;
  SMRDATA::fill_smr_wk(&bdata, &gdata, &esdata, &wk, "rs3", 1200, 1800, false);
  ok &= check_smr_wk("fill bInfo bounds ignores technical filter arrays", wk,
                     dense_bounds_expected(1.0, 0.75, 0.125));

  SMRDATA::SMRWK wkc;
  wkc.cur_chr = 1;
  wkc.cur_prbidx = 0;
  SMRDATA::fill_smr_wk(&bdata, &gdata, &esdata, &wkc, "rs3", 400, false);
  ok &= check_smr_wk("fill bInfo cis technical filter", wkc, binf_cis_expected);

  SMRDATA::SMRWK wkl;
  wkl.cur_chr = 1;
  wkl.cur_prbidx = 0;
  SMRDATA::fill_smr_wk(&ldinfo, &gdata, &esdata, &wkl, "rs3", 400, false);
  ok &= check_smr_wk("fill ldInfo cis technical filter", wkl, ld_cis_expected);
  return ok;
}

bool test_cor_calc_ldinfo() {
  bool ok = true;
  SMRDATA::ldInfo ldinfo;
  ldinfo._snpNum = 4;
  ldinfo._esi_include = {2, 0, 3, 1};
  ldinfo._esi_gd = {10, 10, 20, 20};
  const std::vector<std::uint32_t> curId = {0, 1, 2, 3};
  const std::vector<std::uint64_t> cols = {0, 3, 5, 6, 6};
  ldinfo._cols = cols;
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
  SMRDATA::cor_calc(LD, &ldinfo, fp, curId, 0);
  ok &= check_matrix_tol("cor_calc ldInfo r", LD, expected, 1e-6);
  std::fclose(fp);

  fp = make_bld_fixture(1, cols, values_r2);
  SMRDATA::cor_calc(LD, &ldinfo, fp, curId, 1);
  ok &= check_matrix_tol("cor_calc ldInfo r2", LD, expected, 1e-6);
  std::fclose(fp);
  return ok;
}

bool test_heidi_test_new_ldinfo() {
  bool ok = true;
  SMRDATA::ldInfo ldinfo = make_bld_ldinfo();
  const std::vector<std::uint64_t> cols = {0, 3, 5, 6, 6};
  const std::vector<float> values_r = {0.6f, 0.65f, 0.1f, 0.85f, 0.2f, 0.3f};
  std::vector<float> values_r2;
  for (float v : values_r) values_r2.push_back(v * v);

  FILE* fp_r = make_bld_fixture(0, cols, values_r);
  FILE* fp_r2 = make_bld_fixture(1, cols, values_r2);

  {
    SMRDATA::SMRWK wk = make_heidi_work();
    long nsnp = -123;
    double pdev = SMRDATA::heidi_test_new(&ldinfo, fp_r, &wk, 0.5, 9.0, 5, nsnp, 0.05, 3, false, 0.0);
    ok &= check_double("heidi_test_new ldInfo early m_hetero", pdev, -9.0);
    ok &= check_int("heidi_test_new ldInfo early m_hetero nsnp", nsnp, -123);
  }
  {
    SMRDATA::SMRWK wk = make_heidi_work();
    long nsnp = -123;
    double pdev = SMRDATA::heidi_test_new(&ldinfo, fp_r, &wk, 0.5, 9.0, 4, nsnp, 0.05, 3, false, 0.0);
    ok &= check_double("heidi_test_new ldInfo post LD filter m_hetero", pdev, -9.0);
    ok &= check_int("heidi_test_new ldInfo post LD filter nsnp", nsnp, -123);
  }
  {
    SMRDATA::SMRWK wk = make_heidi_work();
    long nsnp = -123;
    double pdev = SMRDATA::heidi_test_new(&ldinfo, fp_r, &wk, 0.5, 9.0, 3, nsnp, 0.05, 3, false, 0.0);
    ok &= check_double("heidi_test_new ldInfo post rm m_hetero", pdev, -9.0);
    ok &= check_int("heidi_test_new ldInfo post rm nsnp", nsnp, -123);
  }
  {
    SMRDATA::SMRWK wk = make_heidi_work();
    long nsnp = 77;
    double pdev = SMRDATA::heidi_test_new(&ldinfo, fp_r, &wk, 0.5, 9.0, 2, nsnp, 0.05, 3, false, 0.0);
    ok &= check_double_tol("heidi_test_new ldInfo heterogeneous", pdev, 0.2575346105614868, 1e-4);
    ok &= check_int("heidi_test_new ldInfo heterogeneous nsnp", nsnp, 1);
  }
  {
    SMRDATA::SMRWK wk = make_heidi_work();
    long nsnp = 77;
    double pdev = SMRDATA::heidi_test_new(&ldinfo, fp_r2, &wk, 0.5, 9.0, 2, nsnp, 0.05, 3, true, 0.25);
    ok &= check_double_tol("heidi_test_new ldInfo sample overlap r2", pdev, 0.2037614334375736, 1e-4);
    ok &= check_int("heidi_test_new ldInfo sample overlap nsnp", nsnp, 1);
  }
  {
    SMRDATA::SMRWK wk = make_heidi_work();
    long nsnp = 77;
    double pdev = SMRDATA::heidi_test_new(&ldinfo, fp_r, &wk, 1.0, 9.0, 2, nsnp, 0.0, 2, false, 0.0);
    ok &= check_double_tol("heidi_test_new ldInfo opt_hetero trim", pdev, 0.2575346105614868, 1e-4);
    ok &= check_int("heidi_test_new ldInfo opt_hetero trim nsnp", nsnp, 1);
  }
  std::fclose(fp_r);
  std::fclose(fp_r2);
  return ok;
}

bool test_heidi_test_ref_new_ldinfo() {
  bool ok = true;
  SMRDATA::ldInfo ldinfo = make_bld_ldinfo();
  const std::vector<std::uint64_t> cols = {0, 3, 5, 6, 6};
  const std::vector<float> values_r = {0.4f, 0.5f, 0.4f, 0.85f, 0.5f, 0.6f};
  std::vector<float> values_r2;
  for (float v : values_r) values_r2.push_back(v * v);

  FILE* fp_r = make_bld_fixture(0, cols, values_r);
  FILE* fp_r2 = make_bld_fixture(1, cols, values_r2);

  {
    SMRDATA::SMRWK wk = make_heidi_work();
    long nsnp = -123;
    double pdev = SMRDATA::heidi_test_ref_new(&ldinfo, fp_r, &wk, 0.5, 9.0, 5, nsnp, 3, 0.05, 2, false, 0.0);
    ok &= check_double("heidi_test_ref_new ldInfo early m_hetero", pdev, -9.0);
    ok &= check_int("heidi_test_ref_new ldInfo early nsnp", nsnp, -123);
  }
  {
    SMRDATA::SMRWK wk = make_heidi_work();
    long nsnp = -123;
    double pdev = SMRDATA::heidi_test_ref_new(&ldinfo, fp_r, &wk, 0.1, 9.0, 2, nsnp, 3, 0.05, 2, false, 0.0);
    ok &= check_double("heidi_test_ref_new ldInfo post LD filter", pdev, -9.0);
    ok &= check_int("heidi_test_ref_new ldInfo post LD filter nsnp", nsnp, -123);
  }
  {
    SMRDATA::SMRWK wk = make_heidi_work();
    long nsnp = -123;
    double pdev = SMRDATA::heidi_test_ref_new(&ldinfo, fp_r, &wk, 0.5, 9.0, 4, nsnp, 3, 0.05, 2, false, 0.0);
    ok &= check_double("heidi_test_ref_new ldInfo post rm m_hetero", pdev, -9.0);
    ok &= check_int("heidi_test_ref_new ldInfo post rm nsnp", nsnp, -123);
  }
  {
    SMRDATA::SMRWK wk = make_heidi_work();
    long nsnp = 77;
    double pdev = SMRDATA::heidi_test_ref_new(&ldinfo, fp_r, &wk, 0.5, 9.0, 2, nsnp, 3, 0.05, 2, false, 0.0);
    ok &= check_double_tol("heidi_test_ref_new ldInfo refid replacement", pdev, 0.6421707783591277, 1e-4);
    ok &= check_int("heidi_test_ref_new ldInfo refid replacement nsnp", nsnp, 1);
  }
  {
    SMRDATA::SMRWK wk = make_heidi_work();
    long nsnp = 77;
    double pdev = SMRDATA::heidi_test_ref_new(&ldinfo, fp_r2, &wk, 0.5, 9.0, 2, nsnp, 3, 0.05, 3, true, 0.25);
    ok &= check_double_tol("heidi_test_ref_new ldInfo sample overlap r2", pdev, 0.4518653844332328, 1e-4);
    ok &= check_int("heidi_test_ref_new ldInfo sample overlap nsnp", nsnp, 2);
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
  SMRDATA::bInfo b1 = make_binfo_from_dosages(g1);
  SMRDATA::bInfo b2 = make_binfo_from_dosages(g2);

  {
    SMRDATA::SMRWK wk = make_heidi_work();
    long nsnp = -123;
    double pdev = SMRDATA::heidi_test_new(&b1, &wk, 0.5, 9.0, 5, nsnp, 0.05, 3, false, 0.0);
    ok &= check_double("heidi_test_new bInfo early m_hetero", pdev, -9.0);
    ok &= check_int("heidi_test_new bInfo early nsnp", nsnp, -123);
  }
  {
    SMRDATA::SMRWK wk = make_heidi_work();
    long nsnp = -123;
    double pdev = SMRDATA::heidi_test_new(&b1, &wk, 0.5, 9.0, 4, nsnp, 0.05, 3, false, 0.0);
    ok &= check_double("heidi_test_new bInfo post LD filter", pdev, -9.0);
  }
  {
    SMRDATA::SMRWK wk = make_heidi_work();
    long nsnp = -123;
    double pdev = SMRDATA::heidi_test_new(&b1, &wk, 0.5, 9.0, 3, nsnp, 0.05, 3, false, 0.0);
    ok &= check_double("heidi_test_new bInfo post rm m_hetero", pdev, -9.0);
  }
  {
    SMRDATA::SMRWK wk = make_heidi_work();
    long nsnp = 77;
    double pdev = SMRDATA::heidi_test_new(&b1, &wk, 0.5, 9.0, 2, nsnp, 0.05, 3, false, 0.0);
    ok &= check_double_tol("heidi_test_new bInfo rm skip", pdev, 0.2673764001290577, 1e-4);
    ok &= check_int("heidi_test_new bInfo rm skip nsnp", nsnp, 1);
  }
  {
    SMRDATA::SMRWK wk = make_heidi_work();
    long nsnp = 77;
    double pdev = SMRDATA::heidi_test_new(&b1, &wk, 0.5, 9.0, 2, nsnp, 0.05, 3, true, 0.25);
    ok &= check_double_tol("heidi_test_new bInfo sample overlap", pdev, 0.2129249251715423, 1e-4);
    ok &= check_int("heidi_test_new bInfo sample overlap nsnp", nsnp, 1);
  }
  {
    SMRDATA::SMRWK wk = make_heidi_work();
    long nsnp = 77;
    double pdev = SMRDATA::heidi_test_new(&b1, &wk, 0.5, 9.0, 2, nsnp, 0.05, 1, false, 0.0);
    ok &= check_double("heidi_test_new bInfo opt_hetero leaves one", pdev, -1.0);
    ok &= check_int("heidi_test_new bInfo opt_hetero leaves one nsnp", nsnp, -9);
  }
  {
    SMRDATA::SMRWK wk = make_heidi_work();
    long nsnp = -123;
    double pdev = SMRDATA::heidi_test_ref_new(&b2, &wk, 0.5, 9.0, 5, nsnp, 3, 0.05, 2, false, 0.0);
    ok &= check_double("heidi_test_ref_new bInfo early m_hetero", pdev, -9.0);
    ok &= check_int("heidi_test_ref_new bInfo early nsnp", nsnp, -123);
  }
  {
    SMRDATA::SMRWK wk = make_heidi_work();
    long nsnp = -123;
    double pdev = SMRDATA::heidi_test_ref_new(&b2, &wk, 0.15, 9.0, 3, nsnp, 3, 0.05, 2, false, 0.0);
    ok &= check_double("heidi_test_ref_new bInfo post LD filter", pdev, -9.0);
  }
  {
    SMRDATA::SMRWK wk = make_heidi_work();
    long nsnp = -123;
    double pdev = SMRDATA::heidi_test_ref_new(&b2, &wk, 0.5, 9.0, 4, nsnp, 3, 0.05, 2, false, 0.0);
    ok &= check_double("heidi_test_ref_new bInfo post rm m_hetero", pdev, -9.0);
  }
  {
    SMRDATA::SMRWK wk = make_heidi_work();
    long nsnp = 77;
    double pdev = SMRDATA::heidi_test_ref_new(&b2, &wk, 0.5, 9.0, 2, nsnp, 3, 0.05, 2, false, 0.0);
    ok &= check_double_tol("heidi_test_ref_new bInfo refid replacement", pdev, 0.7458549135374981, 1e-4);
    ok &= check_int("heidi_test_ref_new bInfo refid replacement nsnp", nsnp, 1);
  }
  {
    SMRDATA::SMRWK wk = make_heidi_work();
    long nsnp = 77;
    double pdev = SMRDATA::heidi_test_ref_new(&b2, &wk, 0.5, 9.0, 2, nsnp, 3, 0.05, 2, true, 0.25);
    ok &= check_double_tol("heidi_test_ref_new bInfo sample overlap", pdev, 0.7212707047905678, 1e-4);
    ok &= check_int("heidi_test_ref_new bInfo sample overlap nsnp", nsnp, 1);
  }
  return ok;
}

bool test_allele_check_binfo_gwas_eqtl() {
  bool ok = true;
  {
    SMRDATA::bInfo bdata;
    bdata._snp_num = 7;
    bdata._snp_name = {"rs0", "rs1", "rs2", "rs3", "rs4", "rs5", "rs6"};
    for (int i = 0; i < 7; ++i) bdata._snp_name_map.emplace(bdata._snp_name[i], i);
    bdata._include = {0, 1, 2, 3, 4, 5, 6};
    bdata._allele1 = {"A", "A", "G", "G", "A", "G", "A"};
    bdata._allele2 = {"G", "G", "A", "A", "G", "A", "G"};
    bdata._ref_A = bdata._allele1;
    bdata._other_A = bdata._allele2;

    SMRDATA::gwasData gdata;
    gdata.snpNum = 7;
    gdata.snpName = {"rs0", "rs1", "rs2", "rs3", "rs4", "rs5", "rs6"};
    for (int i = 0; i < 7; ++i) gdata._snp_name_map.emplace(gdata.snpName[i], i);
    gdata.allele_1 = {"A", "G", "A", "G", "A", "A", "A"};
    gdata.allele_2 = {"G", "A", "G", "A", "T", "C", "G"};
    gdata.freq = {0.125, 0.25, 0.375, 0.625, 0.75, 0.875, 0.5};
    gdata.byz = {1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0};
    gdata.seyz.assign(7, 0.25);
    gdata.pvalue.assign(7, 0.5);
    gdata._include = {0, 1, 2, 3, 4, 5, 6};

    SMRDATA::eqtlInfo esdata;
    esdata._snpNum = 6;
    esdata._probNum = 1;
    esdata._esi_rs = {"rs0", "rs1", "rs2", "rs3", "rs4", "rs5"};
    esdata._esi_allele1.assign(6, "A");
    esdata._esi_allele2.assign(6, "G");
    esdata._esi_freq.assign(6, 0.5);
    esdata._esi_include = {0, 1, 2, 3, 4, 5};
    for (int i = 0; i < 6; ++i) esdata._snp_name_map.emplace(esdata._esi_rs[i], i);

    SMRDATA::allele_check(&bdata, &gdata, &esdata);
    ok &= check_vector("allele_check bInfo full bdata include", bdata._include, std::vector<int>{0, 1, 2, 3});
    ok &= check_vector("allele_check bInfo full gdata include", gdata._include, std::vector<int>{0, 1, 2, 3});
    ok &= check_vector("allele_check bInfo full eqtl include", esdata._esi_include, std::vector<int>{0, 1, 2, 3});
    ok &= check_map_keys("allele_check bInfo full map", bdata._snp_name_map,
                         std::vector<std::string>{"rs0", "rs1", "rs2", "rs3"});
    ok &= check_vector("allele_check bInfo full gwas alleles1", gdata.allele_1,
                       std::vector<std::string>{"A", "A", "A", "A", "A", "A", "A"});
    ok &= check_vector("allele_check bInfo full gwas alleles2", gdata.allele_2,
                       std::vector<std::string>{"G", "G", "G", "G", "T", "C", "G"});
    ok &= check_double_vector("allele_check bInfo full gwas freq", gdata.freq,
                              {0.125, 0.75, 0.375, 0.375, 0.75, 0.875, 0.5});
    ok &= check_double_vector("allele_check bInfo full gwas byz", gdata.byz,
                              {1.0, -2.0, 3.0, -4.0, 5.0, 6.0, 7.0});
    ok &= check_vector("allele_check bInfo full bdata allele1 unchanged", bdata._allele1,
                       std::vector<std::string>{"A", "A", "G", "G", "A", "G", "A"});
    ok &= check_vector("allele_check bInfo full bdata ref_A", bdata._ref_A,
                       std::vector<std::string>{"A", "A", "A", "A", "A", "G", "A"});
    ok &= check_vector("allele_check bInfo full bdata other_A", bdata._other_A,
                       std::vector<std::string>{"G", "G", "G", "G", "G", "A", "G"});
  }
  {
    SMRDATA::bInfo bdata;
    bdata._snp_num = 3;
    bdata._snp_name = {"rs0", "rs1", "rs2"};
    for (int i = 0; i < 3; ++i) bdata._snp_name_map.emplace(bdata._snp_name[i], i);
    bdata._include = {2, 0};
    bdata._allele1.assign(3, "A");
    bdata._allele2.assign(3, "G");
    bdata._ref_A = bdata._allele1;
    bdata._other_A = bdata._allele2;

    SMRDATA::gwasData gdata;
    gdata.snpNum = 3;
    gdata.snpName = {"rs0", "rs1", "rs2"};
    gdata.allele_1 = {"G", "A", "A"};
    gdata.allele_2 = {"A", "G", "G"};
    gdata.freq = {0.25, 0.5, 0.625};
    gdata.byz = {1.5, 2.5, 3.5};
    gdata.seyz.assign(3, 0.25);
    gdata.pvalue.assign(3, 0.5);
    gdata._include = {0, 1, 2};

    SMRDATA::eqtlInfo esdata;
    esdata._snpNum = 3;
    esdata._esi_rs = {"rs2", "rs1", "rs0"};
    esdata._esi_allele1.assign(3, "A");
    esdata._esi_allele2.assign(3, "G");
    esdata._esi_include = {0, 1, 2};
    esdata._snp_name_map.emplace("rs0", 2);

    SMRDATA::allele_check(&bdata, &gdata, &esdata);
    ok &= check_vector("allele_check bInfo subset bdata include", bdata._include, std::vector<int>{2, 0});
    ok &= check_vector("allele_check bInfo subset gdata include", gdata._include, std::vector<int>{2, 0});
    ok &= check_vector("allele_check bInfo subset eqtl include", esdata._esi_include, std::vector<int>{0, 2});
    ok &= check_map_keys("allele_check bInfo subset map", bdata._snp_name_map,
                         std::vector<std::string>{"rs0", "rs2"});
    ok &= check_vector("allele_check bInfo subset gwas alleles1", gdata.allele_1,
                       std::vector<std::string>{"A", "A", "A"});
    ok &= check_vector("allele_check bInfo subset gwas alleles2", gdata.allele_2,
                       std::vector<std::string>{"G", "G", "G"});
    ok &= check_double_vector("allele_check bInfo subset gwas freq", gdata.freq, {0.75, 0.5, 0.625});
    ok &= check_double_vector("allele_check bInfo subset gwas byz", gdata.byz, {-1.5, 2.5, 3.5});
  }
  return ok;
}

bool test_allele_check_ldinfo_gwas_eqtl() {
  bool ok = true;
  const std::string names[15] = {"rs0", "rs1", "rs2", "rs3", "rs4", "rs5", "rs6", "rs7",
                                 "rs8", "rs9", "rs10", "rs11", "rs12", "rs13", "rs14"};
  SMRDATA::eqtlInfo esdata;
  esdata._snpNum = 15;
  esdata._esi_rs.assign(names, names + 15);
  esdata._esi_allele1.assign(15, "A");
  esdata._esi_allele2.assign(15, "G");
  esdata._esi_freq = {0.75, 0.6875, 0.5, 0.6875, 0.5, 0.6875, 0.75, 0.03125,
                      0.03125, 0.0625, 0.5, 0.5, 0.5, 0.5, 0.5};
  esdata._esi_include = {0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14};
  esdata._snp_name_map.emplace("stale", 0);

  SMRDATA::ldInfo ldinfo;
  ldinfo._snpNum = 15;
  ldinfo._esi_rs.assign(names, names + 15);
  ldinfo._esi_allele1.assign(15, "A");
  ldinfo._esi_allele2.assign(15, "G");
  for (int i : {3, 4, 5, 11}) {
    ldinfo._esi_allele1[i] = "G";
    ldinfo._esi_allele2[i] = "A";
  }
  ldinfo._esi_freq = {0.75, 0.75, 0.5, 0.25, -9.0, 0.25, 0.25, 0.03125,
                      0.96875, 0.0625, 0.5, 0.5, 0.5, 0.5, 0.5};
  ldinfo._esi_gd.resize(15);
  for (int i = 0; i < 15; ++i) {
    ldinfo._esi_gd[i] = 100 + i;
    if (i != 14) ldinfo._snp_name_map.emplace(names[i], i);
  }
  ldinfo._esi_include = {0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14};

  SMRDATA::gwasData gdata;
  gdata.snpNum = 15;
  gdata.snpName.assign(names, names + 15);
  gdata.allele_1.assign(15, "A");
  gdata.allele_2.assign(15, "G");
  for (int i : {1, 2, 5, 6}) {
    gdata.allele_1[i] = "G";
    gdata.allele_2[i] = "A";
  }
  gdata.allele_2[10] = "T";
  gdata.allele_2[11] = "T";
  gdata.freq = {0.625, 0.25, -9.0, 0.75, 0.5, 0.25, 0.25, 0.03125,
                0.03125, 0.0625, 0.5, 0.5, 0.25, 0.5, 0.5};
  gdata.byz.resize(15);
  gdata.seyz.assign(15, 0.25);
  gdata.pvalue.assign(15, 0.5);
  for (int i = 0; i < 15; ++i) {
    gdata.byz[i] = 10.0 + i;
    if (i != 13) gdata._snp_name_map.emplace(names[i], i);
  }
  gdata._include = {0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14};

  double freqthresh = 0.125;
  double percenthresh = 0.2;
  SMRDATA::allele_check(&ldinfo, &gdata, &esdata, 0.0625, freqthresh, percenthresh);

  const std::vector<int> expected_include = {0, 1, 2, 3, 4, 5, 9};
  const std::vector<std::string> expected_keys = {"rs0", "rs1", "rs2", "rs3", "rs4", "rs5", "rs9"};
  ok &= check_vector("allele_check ldInfo gwas include", gdata._include, expected_include);
  ok &= check_vector("allele_check ldInfo eqtl include", esdata._esi_include, expected_include);
  ok &= check_vector("allele_check ldInfo ld include", ldinfo._esi_include, expected_include);
  ok &= check_map_keys("allele_check ldInfo gwas map", gdata._snp_name_map, expected_keys);
  ok &= check_map_keys("allele_check ldInfo eqtl map", esdata._snp_name_map, expected_keys);
  ok &= check_map_keys("allele_check ldInfo ld map", ldinfo._snp_name_map, expected_keys);
  ok &= check_double("allele_check ldInfo freqthresh unchanged", freqthresh, 0.125);
  ok &= check_double("allele_check ldInfo percenthresh unchanged", percenthresh, 0.2);

  ok &= check_double_vector("allele_check ldInfo gwas byz", gdata.byz,
                            {10.0, -11.0, -12.0, 13.0, 14.0, -15.0, 16.0, 17.0, 18.0, 19.0,
                             20.0, 21.0, 22.0, 23.0, 24.0});
  ok &= check_double_vector("allele_check ldInfo gwas freq", gdata.freq,
                            {0.625, 0.75, -9.0, 0.75, 0.5, 0.75, 0.25, 0.03125,
                             0.03125, 0.0625, 0.5, 0.5, 0.25, 0.5, 0.5});
  ok &= check_vector("allele_check ldInfo gwas allele1", gdata.allele_1,
                     std::vector<std::string>{"A", "A", "A", "A", "A", "A", "G", "A",
                                              "A", "A", "A", "A", "A", "A", "A"});
  ok &= check_vector("allele_check ldInfo gwas allele2", gdata.allele_2,
                     std::vector<std::string>{"G", "G", "G", "G", "G", "G", "A", "G",
                                              "G", "G", "T", "T", "G", "G", "G"});

  ok &= check_double_vector("allele_check ldInfo ld freq", ldinfo._esi_freq,
                            {0.75, 0.75, 0.5, 0.75, -9.0, 0.75, 0.25, 0.03125,
                             0.96875, 0.0625, 0.5, 0.5, 0.5, 0.5, 0.5});
  ok &= check_vector("allele_check ldInfo ld allele1", ldinfo._esi_allele1,
                     std::vector<std::string>{"A", "A", "A", "A", "A", "A", "A", "A",
                                              "A", "A", "A", "G", "A", "A", "A"});
  ok &= check_vector("allele_check ldInfo ld allele2", ldinfo._esi_allele2,
                     std::vector<std::string>{"G", "G", "G", "G", "G", "G", "G", "G",
                                              "G", "G", "G", "A", "G", "G", "G"});
  ok &= check_vector("allele_check ldInfo ld gd", ldinfo._esi_gd,
                     std::vector<int>{100, 101, 102, -1, -1, -1, 106, 107, 108, 109, 110, 111, 112,
                                      113, 114});
  return ok;
}

bool test_allele_check_gwas_eqtl() {
  bool ok = true;
  {
    SMRDATA::gwasData gdata;
    gdata.snpNum = 5;
    gdata.snpName = {"rs4", "rs2", "rs0", "rs3", "rs1"};
    gdata.allele_1 = {"A", "A", "G", "A", "G"};
    gdata.allele_2 = {"T", "G", "A", "G", "A"};
    gdata.freq = {0.5, 0.5, -9.0, 0.5, 0.25};
    gdata.byz = {1.0, 2.0, 5.0, 3.0, -3.0};
    gdata._include = {0};

    SMRDATA::eqtlInfo esdata;
    esdata._snpNum = 5;
    esdata._esi_rs = {"rs0", "rs1", "rs2", "rs3", "rs4"};
    esdata._esi_allele1.assign(5, "A");
    esdata._esi_allele2.assign(5, "G");
    esdata._esi_include = {3, 1, 4, 0};

    SMRDATA::allele_check(&gdata, &esdata);
    ok &= check_vector("allele_check gwas/eqtl subset gwas include", gdata._include, std::vector<int>{3, 4, 2});
    ok &= check_vector("allele_check gwas/eqtl subset eqtl include", esdata._esi_include,
                       std::vector<int>{3, 1, 0});
    ok &= check_vector("allele_check gwas/eqtl subset allele1", gdata.allele_1,
                       std::vector<std::string>{"A", "A", "A", "A", "A"});
    ok &= check_vector("allele_check gwas/eqtl subset allele2", gdata.allele_2,
                       std::vector<std::string>{"T", "G", "G", "G", "G"});
    ok &= check_double_vector("allele_check gwas/eqtl subset freq", gdata.freq,
                              {0.5, 0.5, -9.0, 0.5, 0.75});
    ok &= check_double_vector("allele_check gwas/eqtl subset byz", gdata.byz, {1.0, 2.0, -5.0, 3.0, 3.0});
  }
  {
    SMRDATA::gwasData gdata;
    gdata.snpNum = 2;
    gdata.snpName = {"rsB", "rsA"};
    gdata.allele_1 = {"G", "A"};
    gdata.allele_2 = {"A", "G"};
    gdata.freq = {0.375, 0.5};
    gdata.byz = {7.0, 4.0};
    gdata._include = {};

    SMRDATA::eqtlInfo esdata;
    esdata._snpNum = 2;
    esdata._esi_rs = {"rsA", "rsB"};
    esdata._esi_allele1.assign(2, "A");
    esdata._esi_allele2.assign(2, "G");
    esdata._esi_include = {0, 1};

    SMRDATA::allele_check(&gdata, &esdata);
    ok &= check_vector("allele_check gwas/eqtl full gwas include", gdata._include, std::vector<int>{1, 0});
    ok &= check_vector("allele_check gwas/eqtl full eqtl include", esdata._esi_include, std::vector<int>{0, 1});
    ok &= check_vector("allele_check gwas/eqtl full allele1", gdata.allele_1,
                       std::vector<std::string>{"A", "A"});
    ok &= check_vector("allele_check gwas/eqtl full allele2", gdata.allele_2,
                       std::vector<std::string>{"G", "G"});
    ok &= check_double_vector("allele_check gwas/eqtl full freq", gdata.freq, {0.625, 0.5});
    ok &= check_double_vector("allele_check gwas/eqtl full byz", gdata.byz, {-7.0, 4.0});
  }
  return ok;
}

bool test_allele_check_eqtl_dense() {
  bool ok = true;
  SMRDATA::eqtlInfo esdata;
  esdata._snpNum = 5;
  esdata._esi_rs = {"rs0", "rs1", "rs2", "rs3", "rs4"};
  esdata._esi_allele1.assign(5, "A");
  esdata._esi_allele2.assign(5, "G");
  esdata._esi_freq = {0.125, 0.25, 0.375, 0.5, 0.625};
  esdata._esi_include = {4, 1, 3};

  SMRDATA::eqtlInfo etrait;
  etrait._snpNum = 5;
  etrait._esi_rs = {"rs3", "rs4", "rs2", "rs1", "rsX"};
  etrait._esi_allele1 = {"C", "A", "A", "G", "A"};
  etrait._esi_allele2 = {"T", "G", "G", "A", "G"};
  etrait._esi_freq = {0.5, 0.375, 0.5, 0.25, 0.5};
  etrait._esi_include = {1, 3, 0, 2};
  etrait._include = {0, 1};
  etrait._bxz = {{0.5, 1.0, 1.5, 2.0, 2.5}, {3.0, 3.5, 4.0, 4.5, 5.0}};
  etrait._sexz = {{0.25, 0.25, 0.25, 0.25, 0.25}, {0.5, 0.5, 0.5, -9.0, 0.5}};

  SMRDATA::allele_check(&etrait, &esdata);
  ok &= check_vector("allele_check etrait dense etrait include", etrait._esi_include, std::vector<int>{1, 3});
  ok &= check_vector("allele_check etrait dense esdata include", esdata._esi_include, std::vector<int>{4, 1});
  ok &= check_vector("allele_check etrait dense allele1", etrait._esi_allele1,
                     std::vector<std::string>{"C", "A", "A", "A", "A"});
  ok &= check_vector("allele_check etrait dense allele2", etrait._esi_allele2,
                     std::vector<std::string>{"T", "G", "G", "G", "G"});
  ok &= check_double_vector("allele_check etrait dense freq", etrait._esi_freq,
                            {0.5, 0.375, 0.5, 0.75, 0.5});
  ok &= check_double_vector("allele_check etrait dense bxz row0", etrait._bxz[0],
                            {0.5, 1.0, 1.5, -2.0, 2.5});
  ok &= check_double_vector("allele_check etrait dense bxz row1", etrait._bxz[1],
                            {3.0, 3.5, 4.0, 4.5, 5.0});
  ok &= check_double_vector("allele_check etrait dense sexz row0", etrait._sexz[0],
                            {0.25, 0.25, 0.25, 0.25, 0.25});
  ok &= check_double_vector("allele_check etrait dense sexz row1", etrait._sexz[1],
                            {0.5, 0.5, 0.5, -9.0, 0.5});
  return ok;
}

bool test_allele_check_eqtl_sparse() {
  bool ok = true;
  SMRDATA::eqtlInfo esdata;
  esdata._snpNum = 4;
  esdata._esi_rs = {"rsD", "rsA", "rsB", "rsC"};
  esdata._esi_allele1.assign(4, "A");
  esdata._esi_allele2.assign(4, "G");
  esdata._esi_include = {0, 1, 2, 3};

  SMRDATA::eqtlInfo etrait;
  etrait._snpNum = 4;
  etrait._esi_rs = {"rsC", "rsA", "rsD", "rsB"};
  etrait._esi_allele1 = {"C", "A", "G", "G"};
  etrait._esi_allele2 = {"T", "G", "A", "A"};
  etrait._esi_freq = {0.5, 0.375, -9.0, 0.25};
  etrait._esi_include = {0, 1, 2, 3};
  etrait._rowid = {2, 3, 2, 0, 3, 2, 1, 3};
  etrait._val = {10.0f, 20.0f, 30.0f, 40.0f, 50.0f, 60.0f, 70.0f, 80.0f};

  SMRDATA::allele_check(&etrait, &esdata);
  ok &= check_vector("allele_check etrait sparse etrait include", etrait._esi_include,
                     std::vector<int>{2, 1, 3});
  ok &= check_vector("allele_check etrait sparse esdata include", esdata._esi_include,
                     std::vector<int>{0, 1, 2});
  ok &= check_vector("allele_check etrait sparse allele1", etrait._esi_allele1,
                     std::vector<std::string>{"C", "A", "A", "A"});
  ok &= check_vector("allele_check etrait sparse allele2", etrait._esi_allele2,
                     std::vector<std::string>{"T", "G", "G", "G"});
  ok &= check_double_vector("allele_check etrait sparse freq", etrait._esi_freq,
                            {0.5, 0.375, -9.0, 0.75});
  ok &= check_double_vector("allele_check etrait sparse val", etrait._val,
                            {-10.0, -20.0, 30.0, 40.0, 50.0, -60.0, 70.0, -80.0});
  return ok;
}

bool test_allele_check_binfo_etrait_dense() {
  bool ok = true;
  SMRDATA::bInfo bdata;
  bdata._snp_num = 4;
  bdata._snp_name = {"rs0", "rs1", "rs2", "rs3"};
  for (int i = 0; i < 4; ++i) bdata._snp_name_map.emplace(bdata._snp_name[i], i);
  bdata._include = {0, 1, 2, 3};
  bdata._allele1 = {"A", "A", "G", "A"};
  bdata._allele2 = {"G", "G", "A", "G"};
  bdata._ref_A = bdata._allele1;
  bdata._other_A = bdata._allele2;

  SMRDATA::eqtlInfo etrait;
  etrait._snpNum = 4;
  etrait._esi_rs = {"rs2", "rs0", "rs1", "rs3"};
  etrait._esi_allele1 = {"G", "A", "G", "A"};
  etrait._esi_allele2 = {"A", "G", "A", "C"};
  etrait._esi_freq = {-9.0, 0.5, 0.25, 0.5};
  etrait._esi_include = {0, 1, 2, 3};
  etrait._include = {0, 1};
  etrait._bxz = {{1.0, 2.0, 3.0, 4.0}, {5.0, 6.0, 7.0, 8.0}};
  etrait._sexz = {{0.25, 0.25, 0.25, 0.25}, {0.5, 0.5, -9.0, 0.5}};

  SMRDATA::eqtlInfo esdata;
  esdata._snpNum = 5;
  esdata._esi_rs = {"rs1", "rs2", "rs0", "rs3", "rs4"};
  esdata._esi_allele1.assign(5, "A");
  esdata._esi_allele2.assign(5, "G");
  esdata._esi_freq = {0.125, 0.25, 0.375, 0.5, 0.625};
  esdata._esi_include = {0, 1, 2, 3};

  SMRDATA::allele_check(&bdata, &etrait, &esdata);
  ok &= check_vector("allele_check bInfo etrait dense bdata include", bdata._include,
                     std::vector<int>{0, 1, 2});
  ok &= check_vector("allele_check bInfo etrait dense etrait include", etrait._esi_include,
                     std::vector<int>{1, 2, 0});
  ok &= check_vector("allele_check bInfo etrait dense esdata include", esdata._esi_include,
                     std::vector<int>{2, 0, 1});
  ok &= check_map_keys("allele_check bInfo etrait dense map", bdata._snp_name_map,
                       std::vector<std::string>{"rs0", "rs1", "rs2"});
  ok &= check_vector("allele_check bInfo etrait dense bdata allele1 unchanged", bdata._allele1,
                     std::vector<std::string>{"A", "A", "G", "A"});
  ok &= check_vector("allele_check bInfo etrait dense bdata ref_A", bdata._ref_A,
                     std::vector<std::string>{"A", "A", "A", "A"});
  ok &= check_vector("allele_check bInfo etrait dense bdata other_A", bdata._other_A,
                     std::vector<std::string>{"G", "G", "G", "G"});
  ok &= check_vector("allele_check bInfo etrait dense etrait allele1", etrait._esi_allele1,
                     std::vector<std::string>{"A", "A", "A", "A"});
  ok &= check_vector("allele_check bInfo etrait dense etrait allele2", etrait._esi_allele2,
                     std::vector<std::string>{"G", "G", "G", "C"});
  ok &= check_double_vector("allele_check bInfo etrait dense etrait freq", etrait._esi_freq,
                            {-9.0, 0.5, 0.75, 0.5});
  ok &= check_double_vector("allele_check bInfo etrait dense bxz row0", etrait._bxz[0],
                            {-1.0, 2.0, -3.0, 4.0});
  ok &= check_double_vector("allele_check bInfo etrait dense bxz row1", etrait._bxz[1],
                            {-5.0, 6.0, 7.0, 8.0});
  return ok;
}

bool test_allele_check_binfo_etrait_sparse() {
  bool ok = true;
  SMRDATA::bInfo bdata;
  bdata._snp_num = 3;
  bdata._snp_name = {"rs0", "rs1", "rs2"};
  for (int i = 0; i < 3; ++i) bdata._snp_name_map.emplace(bdata._snp_name[i], i);
  bdata._include = {0, 1, 2};
  bdata._allele1 = {"A", "A", "G"};
  bdata._allele2 = {"G", "G", "A"};
  bdata._ref_A = bdata._allele1;
  bdata._other_A = bdata._allele2;

  SMRDATA::eqtlInfo etrait;
  etrait._snpNum = 3;
  etrait._esi_rs = {"rs0", "rs1", "rs2"};
  etrait._esi_allele1 = {"A", "G", "G"};
  etrait._esi_allele2 = {"G", "A", "A"};
  etrait._esi_freq = {0.5, 0.25, 0.375};
  etrait._esi_include = {0, 1, 2};
  etrait._rowid = {0, 1, 2, 1, 2, 0, 2, 1};
  etrait._val = {1.0f, 2.0f, 3.0f, 4.0f, 5.0f, 6.0f, 7.0f, 8.0f};

  SMRDATA::eqtlInfo esdata;
  esdata._snpNum = 3;
  esdata._esi_rs = {"rs0", "rs1", "rs2"};
  esdata._esi_allele1.assign(3, "A");
  esdata._esi_allele2.assign(3, "G");
  esdata._esi_include = {0, 1, 2};

  SMRDATA::allele_check(&bdata, &etrait, &esdata);
  ok &= check_vector("allele_check bInfo etrait sparse bdata include", bdata._include,
                     std::vector<int>{0, 1, 2});
  ok &= check_vector("allele_check bInfo etrait sparse etrait include", etrait._esi_include,
                     std::vector<int>{0, 1, 2});
  ok &= check_vector("allele_check bInfo etrait sparse esdata include", esdata._esi_include,
                     std::vector<int>{0, 1, 2});
  ok &= check_map_keys("allele_check bInfo etrait sparse map", bdata._snp_name_map,
                       std::vector<std::string>{"rs0", "rs1", "rs2"});
  ok &= check_vector("allele_check bInfo etrait sparse bdata allele1 unchanged", bdata._allele1,
                     std::vector<std::string>{"A", "A", "G"});
  ok &= check_vector("allele_check bInfo etrait sparse bdata ref_A", bdata._ref_A,
                     std::vector<std::string>{"A", "A", "A"});
  ok &= check_vector("allele_check bInfo etrait sparse bdata other_A", bdata._other_A,
                     std::vector<std::string>{"G", "G", "G"});
  ok &= check_vector("allele_check bInfo etrait sparse etrait allele1", etrait._esi_allele1,
                     std::vector<std::string>{"A", "A", "A"});
  ok &= check_vector("allele_check bInfo etrait sparse etrait allele2", etrait._esi_allele2,
                     std::vector<std::string>{"G", "G", "G"});
  ok &= check_double_vector("allele_check bInfo etrait sparse etrait freq", etrait._esi_freq,
                            {0.5, 0.75, 0.625});
  ok &= check_double_vector("allele_check bInfo etrait sparse val", etrait._val,
                            {1.0, -2.0, -3.0, 4.0, 5.0, 6.0, -7.0, -8.0});
  return ok;
}

bool test_slct_trans_per_prb() {
  bool ok = true;
  SMRDATA::probeinfolst prbifo{};
  prbifo.probeId = const_cast<char*>("probe0");
  prbifo.genename = const_cast<char*>("gene0");
  prbifo.probechr = 1;
  prbifo.bp = 1000;
  const long cis_itvl = 500;
  const long trans_itvl = 1000;
  const double transThres = 0.05;
  {
    std::vector<SMRDATA::info4trans> snps = {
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
    SMRDATA::slct_trans_per_prb(slct_idx, regionChr, snpNumPerRegion, leftbound, rightbound, &prbifo, snps, cis_itvl,
                                trans_itvl, transThres);
    ok &= check_vector("slct_trans threshold missing cis idx", slct_idx, std::vector<int>{0, 4, 3, 6, 7});
    ok &= check_vector("slct_trans threshold missing cis chr", regionChr, std::vector<int>{1, 2});
    ok &= check_vector("slct_trans threshold missing cis count", snpNumPerRegion, std::vector<long>{1, 4});
    ok &= check_vector("slct_trans threshold missing cis left", leftbound, std::vector<long>{0, 6000});
    ok &= check_vector("slct_trans threshold missing cis right", rightbound, std::vector<long>{600, 8000});
  }
  {
    std::vector<SMRDATA::info4trans> snps = {
        make_trans_snp("r0", "A", "G", 1, 1400, 1.0f, 0.1f),
        make_trans_snp("r1", "A", "G", 1, 1700, 1.0f, 0.1f),
    };
    std::vector<int> slct_idx;
    std::vector<int> regionChr;
    std::vector<long> snpNumPerRegion;
    std::vector<long> leftbound;
    std::vector<long> rightbound;
    SMRDATA::slct_trans_per_prb(slct_idx, regionChr, snpNumPerRegion, leftbound, rightbound, &prbifo, snps, cis_itvl,
                                trans_itvl, transThres);
    ok &= check_vector("slct_trans backward cis idx", slct_idx, std::vector<int>{1});
    ok &= check_vector("slct_trans backward cis chr", regionChr, std::vector<int>{1});
    ok &= check_vector("slct_trans backward cis count", snpNumPerRegion, std::vector<long>{1});
    ok &= check_vector("slct_trans backward cis left", leftbound, std::vector<long>{1400});
    ok &= check_vector("slct_trans backward cis right", rightbound, std::vector<long>{2700});
  }
  {
    std::vector<SMRDATA::info4trans> snps = {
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
    SMRDATA::slct_trans_per_prb(slct_idx, regionChr, snpNumPerRegion, leftbound, rightbound, &prbifo, snps, cis_itvl,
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
    SMRDATA::SMRWK wk;
    wk.bxz = {0.0, 0.0};
    wk.sexz = {1.0, 1.0};
    wk.byz = {1.0, 1.0};
    wk.seyz = {1.0, 1.0};
    wk.rs = {"rs0", "rs1"};
    ok &= check_int("max_zsmr_id no candidates", SMRDATA::max_zsmr_id(&wk, 0.05), -9);
  }
  {
    SMRDATA::SMRWK wk;
    wk.bxz = {10.0, 5.0};
    wk.sexz = {1.0, 1.0};
    wk.byz = {5.0, 1.0};
    wk.seyz = {1.0, 1.0};
    wk.rs = {"rs0", "rs1"};
    ok &= check_int("max_zsmr_id same top", SMRDATA::max_zsmr_id(&wk, 0.05), 0);
  }
  {
    SMRDATA::SMRWK wk;
    wk.bxz = {10.0, 5.0};
    wk.sexz = {1.0, 1.0};
    wk.byz = {1.0, 10.0};
    wk.seyz = {1.0, 1.0};
    wk.rs = {"rs0", "rs1"};
    ok &= check_int("max_zsmr_id top smr differs", SMRDATA::max_zsmr_id(&wk, 0.05), 1);
  }
  return ok;
}

bool test_comp_equal_branches() {
  bool ok = true;
  SMRDATA::probeinfolst p1{};
  p1.probechr = 1;
  p1.bp = 100;
  SMRDATA::probeinfolst p2 = p1;
  SMRDATA::probeinfolst p3 = p1;
  p3.bp = 200;
  SMRDATA::probeinfolst p4 = p1;
  p4.probechr = 2;
  ok &= check_int("comp equal", SMRDATA::comp(&p1, &p2), 0);
  ok &= check_int("comp bp less", SMRDATA::comp(&p1, &p3), -1);
  ok &= check_int("comp bp greater", SMRDATA::comp(&p3, &p1), 1);
  ok &= check_int("comp chr less", SMRDATA::comp(&p1, &p4), -1);
  ok &= check_int("comp chr greater", SMRDATA::comp(&p4, &p1), 1);

  SMRDATA::probeinfolst2 q1{};
  q1.probechr = 1;
  q1.bp = 100;
  SMRDATA::probeinfolst2 q2 = q1;
  SMRDATA::probeinfolst2 q3 = q1;
  q3.bp = 200;
  SMRDATA::probeinfolst2 q4 = q1;
  q4.probechr = 2;
  ok &= check_int("comp2 equal", SMRDATA::comp2(&q1, &q2), 0);
  ok &= check_int("comp2 bp less", SMRDATA::comp2(&q1, &q3), -1);
  ok &= check_int("comp2 bp greater", SMRDATA::comp2(&q3, &q1), 1);
  ok &= check_int("comp2 chr less", SMRDATA::comp2(&q1, &q4), -1);
  ok &= check_int("comp2 chr greater", SMRDATA::comp2(&q4, &q1), 1);

  SMRDATA::snpinfolst s1{};
  s1.snpchr = 1;
  s1.bp = 100;
  s1.estn = 0.5f;
  SMRDATA::snpinfolst s2 = s1;
  SMRDATA::snpinfolst s3 = s1;
  s3.bp = 200;
  s3.estn = 0.25f;
  SMRDATA::snpinfolst s4 = s1;
  s4.snpchr = 2;
  ok &= check_int("comp_esi equal", SMRDATA::comp_esi(&s1, &s2), 0);
  ok &= check_int("comp_esi bp less", SMRDATA::comp_esi(&s1, &s3), -1);
  ok &= check_int("comp_esi bp greater", SMRDATA::comp_esi(&s3, &s1), 1);
  ok &= check_int("comp_esi chr less", SMRDATA::comp_esi(&s1, &s4), -1);
  ok &= check_int("comp_esi chr greater", SMRDATA::comp_esi(&s4, &s1), 1);
  ok &= check_int("comp_estn equal", SMRDATA::comp_estn(&s1, &s2), 0);
  ok &= check_int("comp_estn less", SMRDATA::comp_estn(&s3, &s1), -1);
  ok &= check_int("comp_estn greater", SMRDATA::comp_estn(&s1, &s3), 1);

  SMRDATA::info4trans t1{};
  t1.snpchr = 1;
  t1.bp = 100;
  SMRDATA::info4trans t2 = t1;
  SMRDATA::info4trans t3 = t1;
  t3.bp = 200;
  SMRDATA::info4trans t4 = t1;
  t4.snpchr = 2;
  ok &= check_int("comp_i4tran equal", SMRDATA::comp_i4tran(&t1, &t2), 0);
  ok &= check_int("comp_i4tran bp less", SMRDATA::comp_i4tran(&t1, &t3), -1);
  ok &= check_int("comp_i4tran bp greater", SMRDATA::comp_i4tran(&t3, &t1), 1);
  ok &= check_int("comp_i4tran chr less", SMRDATA::comp_i4tran(&t1, &t4), -1);
  ok &= check_int("comp_i4tran chr greater", SMRDATA::comp_i4tran(&t4, &t1), 1);
  return ok;
}

bool test_nonpacked_mu_and_zscore_vec() {
  bool ok = true;
  SMRDATA::bInfo b{};
  b._autosome_num = 22;
  b._snp_num = 2;
  b._chr = {1, 1};
  b._include = {0, 1};
  b._keep = {0, 1, 2};
  b._sex = {1, 2, 1};
  b._allele1 = {"A", "G"};
  b._allele2 = {"G", "A"};
  b._ref_A = {"A", "A"};
  b._snp_1 = {{false, false, true}, {true, false, true}};
  b._snp_2 = {{false, true, true}, {false, true, true}};

  SMRDATA::calcu_mu(&b);
  ok &= check_int("calcu_mu bitplane mu size", b._mu.size(), 2);
  ok &= check_double_tol("calcu_mu bitplane unflipped mu", b._mu[0], 1.0, 1e-12);
  ok &= check_double_tol("calcu_mu bitplane flipped missing mu", b._mu[1], 0.5, 1e-12);

  Eigen::VectorXf x;
  SMRDATA::make_geno_zscore_vec(&b, 0, x, true);
  ok &= check_int("make_geno_zscore_vec bitplane unflipped size", x.size(), 3);
  const double expected_x[] = {-1.0, 0.0, 1.0};
  for (Eigen::Index i = 0; i < x.size(); ++i) {
    ok &= check_double_tol("make_geno_zscore_vec bitplane unflipped[" + std::to_string(i) + "]",
                           x(i), expected_x[i], 1e-12);
  }

  Eigen::VectorXf x2(3);
  SMRDATA::make_geno_zscore_vec(&b, 1, x2, false);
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
  SMRDATA::ld_calc_o2m(ld_v, 1, X, true);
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
  failures += !test_heidi_test_new_ldinfo();
  failures += !test_heidi_test_ref_new_ldinfo();
  failures += !test_heidi_binfo_helpers();
  failures += !test_slct_trans_per_prb();
  failures += !test_max_zsmr_id();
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
