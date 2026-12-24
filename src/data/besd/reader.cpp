// BESD, ESI, EPI, and GWAS summary data readers and full-BESD export.

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <unordered_set>
#include <utility>
#include <vector>

#include <fmt/base.h>
#include <spdlog/spdlog.h>

#include "infra/comm_func.hpp"
#include "SMR_data.hpp"
#include "infra/distributions.hpp"
#include "infra/string_utils.hpp"
#include "error_codes.hpp"

using namespace CommFunc;
using namespace StatFunc;
using namespace StrFunc;

namespace SMRDATA {

bool is_na(const std::string& val) { return val == "NA" || val == "na"; }

void progress_print(float progress) {
  int barWidth = 70;
  std::cout << "[";
  int pos = barWidth * progress;
  for (int i = 0; i < barWidth; ++i) {
    if (i < pos) std::cout << "=";
    else if (i == pos) std::cout << ">";
    else std::cout << " ";
  }
  std::cout << "] " << static_cast<int>(progress * 100.0) << " %\r";
  std::cout.flush();
}

void update_epi(eqtlInfo* eqtlinfo) {
  eqtlinfo->_probNum = eqtlinfo->_include.size();

  std::vector<int> chr_buf, gd_buf, bp_buf, start, end;
  std::vector<std::string> prbID_buf, gene_buf;
  std::vector<char> orien_buf;

  // Reserve capacity to avoid reallocations
  size_t n_include = eqtlinfo->_include.size();
  chr_buf.reserve(n_include);
  gd_buf.reserve(n_include);
  bp_buf.reserve(n_include);
  prbID_buf.reserve(n_include);
  gene_buf.reserve(n_include);
  orien_buf.reserve(n_include);
  if (!eqtlinfo->_epi_start.empty()) start.reserve(n_include);
  if (!eqtlinfo->_epi_end.empty()) end.reserve(n_include);

  for (size_t i = 0; i < n_include; i++) {
    chr_buf.push_back(eqtlinfo->_epi_chr[eqtlinfo->_include[i]]);
    gd_buf.push_back(eqtlinfo->_epi_gd[eqtlinfo->_include[i]]);
    bp_buf.push_back(eqtlinfo->_epi_bp[eqtlinfo->_include[i]]);
    prbID_buf.push_back(eqtlinfo->_epi_prbID[eqtlinfo->_include[i]]);
    gene_buf.push_back(eqtlinfo->_epi_gene[eqtlinfo->_include[i]]);
    orien_buf.push_back(eqtlinfo->_epi_orien[eqtlinfo->_include[i]]);
    if (!eqtlinfo->_epi_start.empty()) start.push_back(eqtlinfo->_epi_start[eqtlinfo->_include[i]]);
    if (!eqtlinfo->_epi_end.empty()) end.push_back(eqtlinfo->_epi_end[eqtlinfo->_include[i]]);
  }
  eqtlinfo->_epi_chr.clear();
  eqtlinfo->_epi_gd.clear();
  eqtlinfo->_epi_bp.clear();
  eqtlinfo->_epi_prbID.clear();
  eqtlinfo->_epi_gene.clear();
  eqtlinfo->_epi_orien.clear();
  eqtlinfo->_epi_start.clear();
  eqtlinfo->_epi_end.clear();
  eqtlinfo->_epi_chr.swap(chr_buf);
  eqtlinfo->_epi_gd.swap(gd_buf);
  eqtlinfo->_epi_bp.swap(bp_buf);
  eqtlinfo->_epi_prbID.swap(prbID_buf);
  eqtlinfo->_epi_gene.swap(gene_buf);
  eqtlinfo->_epi_orien.swap(orien_buf);
  eqtlinfo->_epi_start.swap(start);
  eqtlinfo->_epi_end.swap(end);

  eqtlinfo->_include.clear();
  eqtlinfo->_probe_name_map.clear();
  for (int i = 0; i < eqtlinfo->_probNum; i++) {
    eqtlinfo->_include.push_back(i);
    eqtlinfo->_probe_name_map.emplace(eqtlinfo->_epi_prbID[i], i);
  }
}

void update_esi(eqtlInfo* eqtlinfo) {
  eqtlinfo->_esi_position_sorted = false;
  eqtlinfo->_snpNum = eqtlinfo->_esi_include.size();

  std::vector<int> chr_buf, gd_buf, bp_buf;
  std::vector<std::string> rs_buf;
  std::vector<std::string> allele1_buf, allele2_buf;
  std::vector<float> freq_buf;

  // Reserve capacity to avoid reallocations
  size_t n_snp = eqtlinfo->_snpNum;
  chr_buf.reserve(n_snp);
  gd_buf.reserve(n_snp);
  bp_buf.reserve(n_snp);
  rs_buf.reserve(n_snp);
  allele1_buf.reserve(n_snp);
  allele2_buf.reserve(n_snp);
  freq_buf.reserve(n_snp);

  for (size_t i = 0; i < n_snp; i++) {
    chr_buf.push_back(eqtlinfo->_esi_chr[eqtlinfo->_esi_include[i]]);
    gd_buf.push_back(eqtlinfo->_esi_gd[eqtlinfo->_esi_include[i]]);
    bp_buf.push_back(eqtlinfo->_esi_bp[eqtlinfo->_esi_include[i]]);
    rs_buf.push_back(eqtlinfo->_esi_rs[eqtlinfo->_esi_include[i]]);
    allele1_buf.push_back(eqtlinfo->_esi_allele1[eqtlinfo->_esi_include[i]]);
    allele2_buf.push_back(eqtlinfo->_esi_allele2[eqtlinfo->_esi_include[i]]);
    freq_buf.push_back(eqtlinfo->_esi_freq[eqtlinfo->_esi_include[i]]);
  }
  eqtlinfo->_esi_chr.clear();
  eqtlinfo->_esi_gd.clear();
  eqtlinfo->_esi_bp.clear();
  eqtlinfo->_esi_rs.clear();
  eqtlinfo->_esi_allele1.clear();
  eqtlinfo->_esi_allele2.clear();
  eqtlinfo->_esi_freq.clear();
  eqtlinfo->_esi_chr.swap(chr_buf);
  eqtlinfo->_esi_gd.swap(gd_buf);
  eqtlinfo->_esi_bp.swap(bp_buf);
  eqtlinfo->_esi_rs.swap(rs_buf);
  eqtlinfo->_esi_allele1.swap(allele1_buf);
  eqtlinfo->_esi_allele2.swap(allele2_buf);
  eqtlinfo->_esi_freq.swap(freq_buf);

  eqtlinfo->_esi_include.clear();
  eqtlinfo->_snp_name_map.clear();
  for (int i = 0; i < eqtlinfo->_snpNum; i++) {
    eqtlinfo->_esi_include.push_back(i);
    eqtlinfo->_snp_name_map.emplace(eqtlinfo->_esi_rs[i], i);
  }
}

static inline bool is_sep_char(char ch) {
  return ch == ' ' || ch == '\t' || ch == ',' || ch == '\n' || ch == '\r';
}

static inline int split_tokens_view(const char* line, std::string_view* tokens, int max_tokens) {
  int count = 0;
  const char* p = line;
  while (*p != '\0') {
    while (*p != '\0' && is_sep_char(*p)) ++p;
    if (*p == '\0') break;
    const char* start = p;
    while (*p != '\0' && !is_sep_char(*p)) ++p;
    if (count < max_tokens) {
      tokens[count] = std::string_view(start, static_cast<std::size_t>(p - start));
    }
    ++count;
  }
  return count;
}

static inline bool is_na_view(std::string_view s) {
  return s.size() == 2 && (s[0] == 'N' || s[0] == 'n') && (s[1] == 'A' || s[1] == 'a');
}

static inline double parse_double_view(std::string_view s) {
  char tmp[128];
  const std::size_t len = s.size() < sizeof(tmp) - 1 ? s.size() : sizeof(tmp) - 1;
  std::memcpy(tmp, s.data(), len);
  tmp[len] = '\0';
  return std::strtod(tmp, nullptr);
}

static inline int parse_int_view(std::string_view s) {
  char tmp[64];
  const std::size_t len = s.size() < sizeof(tmp) - 1 ? s.size() : sizeof(tmp) - 1;
  std::memcpy(tmp, s.data(), len);
  tmp[len] = '\0';
  return std::atoi(tmp);
}

static inline std::string to_upper_string(std::string_view s) {
  std::string out(s);
  to_upper(out);
  return out;
}

static inline std::size_t estimate_lines_from_file(FILE* fp, std::size_t avg_bytes_per_line) {
  const long cur = std::ftell(fp);
  if (cur < 0) return 0;
  if (std::fseek(fp, 0, SEEK_END) != 0) return 0;
  const long end = std::ftell(fp);
  std::fseek(fp, cur, SEEK_SET);
  if (end <= cur) return 0;
  return static_cast<std::size_t>(end - cur) / avg_bytes_per_line + 16;
}

void read_gwas_data(gwasData* gdata, char* gwasFileName, bool enableGwasComments) {
  bool warnnullfreq = false;
  FILE* gwas_fp = std::fopen(gwasFileName, "r");
  if (!gwas_fp) {
    fprintf(stderr, "%s: Couldn't open file %s\n", gwasFileName, strerror(errno));
    exit(EXIT_FAILURE);
  }
  std::vector<char> io_buf(1 << 20);
  std::setvbuf(gwas_fp, io_buf.data(), _IOFBF, io_buf.size());
  std::cout << "Reading GWAS summary data from [" + std::string(gwasFileName) + "]." << std::endl;
  gdata->reset();

  std::vector<char> line_buf(MAX_LINE_SIZE);
  char* buf = line_buf.data();
  int lineNumNoComments = 0;
  int lineNumWithComments = 0;
  // Read the header
  if (!std::fgets(buf, static_cast<int>(MAX_LINE_SIZE), gwas_fp) || buf[0] == '\0' || buf[0] == '\n' ||
      buf[0] == '\r') {
    std::fclose(gwas_fp);
    printf("ERROR: the first row of the file %s is empty.\n", gwasFileName);
    exit(EXIT_FAILURE);
  }
  std::string_view header_tokens[16];
  const int header_count = split_tokens_view(buf, header_tokens, 16);
  std::string first_header = header_count > 0 ? to_upper_string(header_tokens[0]) : std::string();
  if (first_header != "SNP") {
    std::fclose(gwas_fp);
    printf("ERROR: %s should have headers that start with \"snp\".\n", gwasFileName);
    exit(EXIT_FAILURE);
  }
  const std::size_t est_lines = estimate_lines_from_file(gwas_fp, 56);
  gdata->snpName.reserve(est_lines);
  gdata->allele_1.reserve(est_lines);
  gdata->allele_2.reserve(est_lines);
  gdata->freq.reserve(est_lines);
  gdata->byz.reserve(est_lines);
  gdata->seyz.reserve(est_lines);
  gdata->pvalue.reserve(est_lines);
  gdata->splSize.reserve(est_lines);
  gdata->_include.reserve(est_lines);
  gdata->_snp_name_map.reserve(est_lines);

  std::string_view cols[12];
  while (std::fgets(buf, static_cast<int>(MAX_LINE_SIZE), gwas_fp)) {
    if (buf[0] == '\0' || buf[0] == '\n' || buf[0] == '\r') {
      continue;
    }

    // Skip comment line
    if (enableGwasComments && buf[0] == '#') {
      lineNumWithComments++;
      continue;
    }

    const int col_num = split_tokens_view(buf, cols, 12);
    if (col_num != 8) {
      std::fclose(gwas_fp);
      printf("ERROR: column number is not correct in row %d!\n", lineNumWithComments + 2);
      exit(EXIT_FAILURE);
    }
    if (is_na_view(cols[0])) {
      std::fclose(gwas_fp);
      printf("ERROR: the SNP name is 'NA' in row %d.\n", lineNumWithComments + 2);
      exit(EXIT_FAILURE);
    }
    std::string snp_id(cols[0]);
    if (gdata->containsSNP(snp_id)) {
      std::string renamed = snp_id + "_" + std::to_string(lineNumNoComments + 1);
      fmt::print("WARNING: Duplicated SNP ID '{}' has been changed to '{}'.\n", snp_id, renamed);
      snp_id = std::move(renamed);
    }
    gdata->_snp_name_map.emplace(snp_id, lineNumNoComments);
    gdata->snpName.push_back(std::move(snp_id));
    if (is_na_view(cols[1])) {
      std::fclose(gwas_fp);
      printf("ERROR: allele1 is 'NA' in row %d.\n", lineNumWithComments + 2);
      exit(EXIT_FAILURE);
    }
    gdata->allele_1.push_back(to_upper_string(cols[1]));

    if (is_na_view(cols[2])) {
      std::fclose(gwas_fp);
      printf("ERROR: allele2 is 'NA' in row %d.\n", lineNumWithComments + 2);
      exit(EXIT_FAILURE);
    }
    gdata->allele_2.push_back(to_upper_string(cols[2]));

    if (is_na_view(cols[3])) {
      if (!warnnullfreq) {
        warnnullfreq = true;
        printf("WARNING: frequency is 'NA' in one or more rows.\n");
      }
      gdata->freq.push_back(-9);

    } else {
      gdata->freq.push_back(parse_double_view(cols[3]));
    }

    if (is_na_view(cols[4])) {
      printf("WARNING: effect size is 'NA' in row %d.\n", lineNumWithComments + 2);
      gdata->byz.push_back(0);
    } else {
      gdata->byz.push_back(parse_double_view(cols[4]));
    }
    if (is_na_view(cols[5])) {
      printf("WARNING: standard error is 'NA' in row %d.\n", lineNumWithComments + 2);
      gdata->seyz.push_back(-9);
    } else {
      gdata->seyz.push_back(parse_double_view(cols[5]));
    }

    gdata->pvalue.push_back(parse_double_view(cols[6]));
    gdata->splSize.push_back(parse_int_view(cols[7]));
    gdata->_include.push_back(lineNumNoComments);
    lineNumNoComments++;
    lineNumWithComments++;
  }
  gdata->snpNum = gdata->_include.size();
  fmt::print("GWAS summary data of {} SNPs to be included from [{}].\n", gdata->snpNum, gwasFileName);
  std::fclose(gwas_fp);
}

void read_esifile(eqtlInfo* eqtlinfo, const std::string& esifile, bool prtscr) {
  FILE* esi_fp = std::fopen(esifile.c_str(), "r");
  if (!esi_fp) throw std::runtime_error("ERROR: can not open the file [" + esifile + "] to read.");
  std::vector<char> io_buf(1 << 20);
  std::setvbuf(esi_fp, io_buf.data(), _IOFBF, io_buf.size());
  if (prtscr) std::cout << "Reading eQTL SNP information from [" + esifile + "]." << std::endl;
  eqtlinfo->reset_esi();

  std::vector<char> line_buf(MAX_LINE_SIZE);
  char* buf = line_buf.data();
  int lineNum = 0;
  bool ptrnullfrq = false, warn1 = false, warn2 = false;
  const std::size_t est_lines = estimate_lines_from_file(esi_fp, 40);
  eqtlinfo->_esi_chr.reserve(est_lines);
  eqtlinfo->_esi_rs.reserve(est_lines);
  eqtlinfo->_esi_gd.reserve(est_lines);
  eqtlinfo->_esi_bp.reserve(est_lines);
  eqtlinfo->_esi_allele1.reserve(est_lines);
  eqtlinfo->_esi_allele2.reserve(est_lines);
  eqtlinfo->_esi_freq.reserve(est_lines);
  eqtlinfo->_esi_include.reserve(est_lines);
  eqtlinfo->_snp_name_map.reserve(est_lines);

  std::string_view cols[10];
  while (std::fgets(buf, static_cast<int>(MAX_LINE_SIZE), esi_fp)) {
    if (buf[0] == '\0' || buf[0] == '\n' || buf[0] == '\r') continue;

    const int col_num = split_tokens_view(buf, cols, 10);

    if (col_num != 6 && col_num != 7) {
      std::fclose(esi_fp);
      printf("ERROR: the number of columns is incorrect in row %d!\n", lineNum + 1);
      exit(EXIT_FAILURE);
    }

    if (is_na_view(cols[0]) || cols[0] == "0") {
      std::fclose(esi_fp);
      printf("ERROR: chromosome is \"NA\" in row %d.\n", lineNum + 1);
      exit(EXIT_FAILURE);
    }
    int chr_idx;
    if (cols[0] == "X" || cols[0] == "x") chr_idx = 23;
    else if (cols[0] == "Y" || cols[0] == "y") chr_idx = 24;
    else chr_idx = parse_int_view(cols[0]);
    eqtlinfo->_esi_chr.push_back(chr_idx);

    if (is_na_view(cols[1])) {
      std::fclose(esi_fp);
      printf("ERROR: the SNP name is 'NA' in row %d.\n", lineNum + 1);
      exit(EXIT_FAILURE);
    }
    std::string snp_id(cols[1]);
    if (eqtlinfo->containsSNP(snp_id)) {
      std::string renamed = snp_id + "_" + std::to_string(lineNum + 1);
      fmt::print("WARNING: Duplicated SNP ID '{}', has been changed to '{}'.\n", snp_id, renamed);
      snp_id = std::move(renamed);
    }
    eqtlinfo->_snp_name_map.emplace(snp_id, lineNum);
    eqtlinfo->_esi_rs.push_back(std::move(snp_id));
    eqtlinfo->_esi_gd.push_back(parse_int_view(cols[2]));

    if (is_na_view(cols[3])) {
      std::fclose(esi_fp);
      printf("ERROR: SNP BP is 'NA' in row %d.\n", lineNum + 1);
      exit(EXIT_FAILURE);
    }
    eqtlinfo->_esi_bp.push_back(parse_int_view(cols[3]));

    if (is_na_view(cols[4])) {
      if (!warn1) {
        printf("WARNING: at least one allele1 is \"NA\".\n");
        warn1 = true;
      }
    }
    eqtlinfo->_esi_allele1.push_back(to_upper_string(cols[4]));
    if (is_na_view(cols[5])) {
      if (!warn2) {
        printf("WARNING: at lease one allele2 is \"NA\".\n");
        warn2 = true;
      }
    }
    eqtlinfo->_esi_allele2.push_back(to_upper_string(cols[5]));

    if (col_num == 7) {
      if (is_na_view(cols[6])) {
        if (!ptrnullfrq) {
          printf("WARNING: frequency is \"NA\" in one or more rows.\n");
          ptrnullfrq = true;
        }
        eqtlinfo->_esi_freq.push_back(-9);
      } else {
        eqtlinfo->_esi_freq.push_back(static_cast<float>(parse_double_view(cols[6])));
      }
    } else {
      eqtlinfo->_esi_freq.push_back(-9);
    }

    eqtlinfo->_esi_include.push_back(lineNum);
    lineNum++;
  }

  eqtlinfo->_snpNum = lineNum;
  if (prtscr) std::cout << eqtlinfo->_snpNum << " SNPs to be included from [" + esifile + "]." << std::endl;
  std::fclose(esi_fp);
}

// read esifile rows which chr field equal param chr
void read_esifile_by_chr(eqtlInfo* eqtlinfo, const std::string& esifile, int snpchr, bool prtscr) {
  std::ifstream esi(esifile.c_str());
  if (!esi.is_open()) throw std::runtime_error("ERROR: can not open the file [" + esifile + "] to read.");
  if (prtscr) std::cout << "Reading eQTL SNP information from [" + esifile + "]." << std::endl;
  eqtlinfo->reset_esi();

  // int to string
  std::string snpchrstr = std::to_string(snpchr);

  char buf[MAX_LINE_SIZE];
  std::vector<std::string> cols;
  int lineNum(0);
  int chrSnpNum(0);
  bool ptrnullfrq = false, warn1 = false, warn2 = false;
  while (esi.getline(buf, MAX_LINE_SIZE)) {
    if (buf[0] == '\0') continue;

    cols.clear();
    int col_num = split_string(buf, cols, ", \t\n");

    if (col_num != 6 && col_num != 7) {
      printf("ERROR: the number of columns is incorrect in row %d!\n", lineNum + 1);
      exit(EXIT_FAILURE);
    }

    if (is_na(cols[0]) || cols[0] == "0") {
      printf("ERROR: chromosome is \"NA\" in row %d.\n", lineNum + 1);
      exit(EXIT_FAILURE);
    }

    // filter snp by chr field
    if (cols[0] != snpchrstr) {
      // incr lineNum, otherwise an error will occur when reading the besd file
      // The SNPs in your .esi file are not in consistency with the one in .besd file

      // use default value fill in eqtl fields
      eqtlinfo->_esi_chr.push_back(-9);
      eqtlinfo->_esi_rs.push_back(cols[1]);
      eqtlinfo->_esi_gd.push_back(-9);
      eqtlinfo->_esi_bp.push_back(-9);
      eqtlinfo->_esi_allele1.emplace_back("-9");
      eqtlinfo->_esi_allele2.emplace_back("-9");
      eqtlinfo->_esi_freq.push_back(-9);
      eqtlinfo->_esi_include.push_back(lineNum);
      lineNum++;

      continue;
    }

    int chr_idx;
    if (cols[0] == "X" || cols[0] == "x") chr_idx = 23;
    else if (cols[0] == "Y" || cols[0] == "y") chr_idx = 24;
    else chr_idx = atoi(cols[0].c_str());

    // add esi chrome infor into _esi_chr int vector.
    eqtlinfo->_esi_chr.push_back(chr_idx);

    if (is_na(cols[1])) {
      fmt::println("ERROR: the SNP name is 'NA' in row {}.", lineNum + 1);
      exit(EXIT_FAILURE);
    }
    if (eqtlinfo->containsSNP(cols[1])) {
      std::stringstream ss;
      ss << cols[1] << "_" << lineNum + 1;
      fmt::println("WARNING: Duplicated SNP ID '{}' has been changed to '{}'.", cols[1], ss.str());
      cols[1] = ss.str();
    }
    // add (esi_name => lineNum_index) pair into map, for future duplication check.
    eqtlinfo->_snp_name_map.emplace(cols[1], lineNum);
    // add esi name into string vector.
    eqtlinfo->_esi_rs.push_back(cols[1]);
    // add third colomn into string vector.
    eqtlinfo->_esi_gd.push_back(atoi(cols[2].c_str()));

    if (is_na(cols[3])) {
      printf("ERROR: SNP BP is \'NA\' in row %d.\n", lineNum + 1);
      exit(EXIT_FAILURE);
    }
    // add esi position infor into int vector.
    eqtlinfo->_esi_bp.push_back(atoi(cols[3].c_str()));

    if (is_na(cols[4]))
      if (!warn1) {
        printf("WARNING: at least one allele1 is \"NA\".\n");
        warn1 = true;
      }
    to_upper(cols[4]);
    eqtlinfo->_esi_allele1.push_back(cols[4]);
    if (is_na(cols[5]))
      if (!warn2) {
        printf("WARNING: at lease one allele2 is \"NA\".\n");
        warn2 = true;
      }
    to_upper(cols[5]);
    eqtlinfo->_esi_allele2.push_back(cols[5]);

    // the seventh column is frequence, and if it is missing, using -9 to indicate.
    if (col_num == 7) {
      if (is_na(cols[6])) {
        if (!ptrnullfrq) {
          printf("WARNING: frequency is \"NA\" in one or more rows.\n");
          ptrnullfrq = true;
        }
        eqtlinfo->_esi_freq.push_back(-9);
      } else {
        eqtlinfo->_esi_freq.push_back(atof(cols[6].c_str()));
      }
    } else {
      eqtlinfo->_esi_freq.push_back(-9);
    }

    eqtlinfo->_esi_include.push_back(lineNum);
    lineNum++;
    chrSnpNum++;
  }
  // esi file reading loop is ended here.

  eqtlinfo->_snpNum = lineNum;
  if (prtscr) std::cout << chrSnpNum << " SNPs to be included from [" + esifile + "]." << std::endl;
  esi.close();
}

/*
    Read epi file which is part of beqtl summary file.
    and store the content into eqtlInfo structure.
 */
void read_epifile(eqtlInfo* eqtlinfo, const std::string& epifile, bool prtscr) {
  FILE* epi_fp = std::fopen(epifile.c_str(), "r");
  if (!epi_fp) throw std::runtime_error("ERROR: can not open the file [" + epifile + "] to read.");
  std::vector<char> io_buf(1 << 20);
  std::setvbuf(epi_fp, io_buf.data(), _IOFBF, io_buf.size());
  if (prtscr) std::cout << "Reading eQTL probe information from [" + epifile + "]." << std::endl;

  eqtlinfo->reset_epi();

  std::vector<char> line_buf(MAX_LINE_SIZE);
  char* buf = line_buf.data();
  int rowNum = 0;
  const std::size_t est_lines = estimate_lines_from_file(epi_fp, 40);
  eqtlinfo->_epi_chr.reserve(est_lines);
  eqtlinfo->_epi_prbID.reserve(est_lines);
  eqtlinfo->_epi_gd.reserve(est_lines);
  eqtlinfo->_epi_bp.reserve(est_lines);
  eqtlinfo->_epi_gene.reserve(est_lines);
  eqtlinfo->_epi_orien.reserve(est_lines);
  eqtlinfo->_include.reserve(est_lines);
  eqtlinfo->_probe_name_map.reserve(est_lines);

  std::string_view cols[10];
  while (std::fgets(buf, static_cast<int>(MAX_LINE_SIZE), epi_fp)) {
    rowNum++;
    if (buf[0] == '\0' || buf[0] == '\n' || buf[0] == '\r') continue;

    const int col_num = split_tokens_view(buf, cols, 10);
    if (col_num < 6) {
      std::fclose(epi_fp);
      printf("ERROR: the number of columns is incorrect in row %d.\n", rowNum);
      exit(EXIT_FAILURE);
    }

    const std::string_view chr_field = cols[0];
    if (is_na_view(chr_field) || chr_field == "-9") {
      std::fclose(epi_fp);
      printf("ERROR: chromosome is \"NA\" in row %d.\n", rowNum);
      exit(EXIT_FAILURE);
    }

    int chr_idx;
    if (chr_field == "X" || chr_field == "x") chr_idx = 23;
    else if (chr_field == "Y" || chr_field == "y") chr_idx = 24;
    else chr_idx = parse_int_view(chr_field);

    int probe_idx = static_cast<int>(eqtlinfo->_epi_prbID.size());
    eqtlinfo->_epi_chr.push_back(chr_idx);
    eqtlinfo->_include.push_back(probe_idx);

    std::string probe_id(cols[1]);
    if (eqtlinfo->_probe_name_map.find(probe_id) != eqtlinfo->_probe_name_map.end()) {
      std::cout << "Warning: Duplicated probe ID \"" + probe_id + "\" ";
      probe_id = probe_id + "_" + std::to_string(rowNum);
      std::cout << "has been changed to \"" + probe_id + "\".\n";
    }
    eqtlinfo->_probe_name_map.emplace(probe_id, probe_idx);
    eqtlinfo->_epi_prbID.push_back(std::move(probe_id));

    eqtlinfo->_epi_gd.push_back(parse_int_view(cols[2]));

    if (is_na_view(cols[3]) || cols[3] == "0") {
      std::fclose(epi_fp);
      printf("ERROR: probe BP is \"NA\" in row %d.\n", rowNum);
      exit(EXIT_FAILURE);
    }
    eqtlinfo->_epi_bp.push_back(parse_int_view(cols[3]));

    eqtlinfo->_epi_gene.emplace_back(cols[4]);
    eqtlinfo->_epi_orien.push_back(cols[5][0]);
  }
  eqtlinfo->_probNum = eqtlinfo->_include.size();

  if (prtscr) std::cout << eqtlinfo->_probNum << " Probes to be included from [" + epifile + "]." << std::endl;
  std::fclose(epi_fp);
}

int shown(const std::string& besdfile) {
  std::string fname = besdfile + ".besd";
  FILE* besd = fopen(fname.c_str(), "rb");
  if (!besd) {
    printf("ERROR: Couldn't open file %s\n", fname.c_str());
    exit(EXIT_FAILURE);
  }

  printf("Reading sample size from %s \n", fname.c_str());
  std::uint32_t indicator;
  int ss = -9;
  if (fread(&indicator, sizeof(std::uint32_t), 1, besd) != 1) {
    printf("ERROR: File %s read failed!\n", fname.c_str());
    exit(EXIT_FAILURE);
  }

  if (indicator == SPARSE_FILE_TYPE_3 || indicator == DENSE_FILE_TYPE_3) {
    if (fread(&ss, sizeof(int), 1, besd) != 1) {
      printf("ERROR: File %s read failed!\n", fname.c_str());
      exit(EXIT_FAILURE);
    }
    if (ss == -9) {
      printf("The sample size is missing. You may use --add-n to add it to the BESD file.\n");
    } else {
      printf("The sample size is %d\n", ss);
    }
  } else {
    printf("This file is in the old BESD format which doesn't contain the information of sample size.\n");
  }
  fclose(besd);
  return ss;
}

void read_besdfile(eqtlInfo* eqtlinfo, const std::string& besdfile, bool prtscr) {
  if (eqtlinfo->_include.empty()) throw std::runtime_error("Error: No probe is retained for analysis.");
  if (eqtlinfo->_esi_include.empty()) throw std::runtime_error("Error: No SNP is retained for analysis.");
  bool sorted = std::is_sorted(eqtlinfo->_esi_include.begin(), eqtlinfo->_esi_include.end()) &&
                std::is_sorted(eqtlinfo->_include.begin(), eqtlinfo->_include.end());

  eqtlinfo->reset_besd_sparse();
  eqtlinfo->reset_besd_dense();

  // the fastest way is using malloc and memcpy
  char SIGN[sizeof(std::uint64_t) + 8];
  std::ifstream besd(besdfile.c_str(), std::ios::in | std::ios::binary);
  if (!besd) {
    fprintf(stderr, "%s: Couldn't open file %s\n", besdfile.c_str(), strerror(errno));
    exit(EXIT_FAILURE);
  }

  if (prtscr) std::cout << "Reading eQTL summary data from [" + besdfile + "]." << std::endl;

  besd.read(SIGN, 4);
  std::uint32_t gflag = *reinterpret_cast<std::uint32_t*>(SIGN);
  std::cout << "gflag:" << gflag << std::endl;

  if (gflag == 0x40000000) {
    std::cout << "gflag == 0x40000000" << std::endl;

    // clear datastruct for dense befor read sparse
    std::cout << "This is an old file format. Please use --make-besd to update the file format." << std::endl;
    eqtlinfo->_bxz.clear();
    eqtlinfo->_sexz.clear();

    std::uint64_t colNum = (eqtlinfo->_probNum << 1) + 1;
    std::uint64_t valNum;
    std::uint64_t lSize;
    char* buffer;
    besd.seekg(0, besd.end);
    lSize = besd.tellg();

    besd.seekg(4);  // same as besd.seekg(4, besd.beg);
    besd.read(SIGN, sizeof(std::uint64_t));
    valNum = *reinterpret_cast<std::uint64_t*>(SIGN);
    if (lSize - (sizeof(float) + sizeof(std::uint64_t) + (colNum + valNum) * sizeof(std::uint32_t) +
                 valNum * sizeof(float)) !=
        0) {
      printf("The file size is %zu", lSize);
      printf(" %zu + %zu + %zu + %zu + %zu\n", sizeof(float), sizeof(std::uint64_t), colNum * sizeof(std::uint32_t),
             valNum * sizeof(std::uint32_t), valNum * sizeof(float));
      printf("ERROR: failed in binary file check.\n");
      exit(EXIT_FAILURE);
    }

    buffer = static_cast<char*>(malloc(sizeof(char) * (lSize)));
    if (buffer == nullptr) {
      fputs("Memory error.\n", stderr);
      exit(1);
    }
    besd.read(buffer, lSize);
    if (besd.gcount() + sizeof(float) + sizeof(std::uint64_t) != lSize) {
      fputs("Reading error", stderr);
      exit(2);
    }

    std::uint32_t* ptr;
    ptr = reinterpret_cast<std::uint32_t*>(buffer);

    if (eqtlinfo->_include.size() < eqtlinfo->_probNum || eqtlinfo->_esi_include.size() < eqtlinfo->_snpNum ||
        !sorted) {
      eqtlinfo->_cols.resize((eqtlinfo->_include.size() << 1) + 1);
      eqtlinfo->_cols[0] = *ptr;
      std::uint32_t* row_ptr;
      row_ptr = ptr + colNum;
      float* val_ptr;
      val_ptr = reinterpret_cast<float*>(row_ptr + valNum);

      std::map<int, int> _incld_id_map;
      long size = 0;
      for (int i = 0; i < eqtlinfo->_esi_include.size(); i++) {
        _incld_id_map.insert(std::pair<int, int>(eqtlinfo->_esi_include[i], i));
        if (size == _incld_id_map.size())
          throw std::runtime_error("Error: Duplicated SNP IDs found: \"" +
                                   eqtlinfo->_esi_rs[eqtlinfo->_esi_include[i]] + "\".");
        size = _incld_id_map.size();
      }

      for (int i = 0; i < eqtlinfo->_include.size(); i++) {
        std::uint32_t pid = eqtlinfo->_include[i];
        std::uint32_t pos = *(ptr + (pid << 1));
        std::uint32_t pos1 = *(ptr + (pid << 1) + 1);
        std::uint32_t num = pos1 - pos;
        std::uint32_t real_num = 0;
        for (int j = 0; j < num << 1; j++) {
          std::uint32_t rid = *(row_ptr + pos + j);

          std::map<int, int>::iterator iter;
          iter = _incld_id_map.find(rid);
          if (iter != _incld_id_map.end()) {
            int sid = iter->second;

            eqtlinfo->_rowid.push_back(sid);
            eqtlinfo->_val.push_back(*(val_ptr + pos + j));
            real_num++;
          }
        }
        eqtlinfo->_cols[(i << 1) + 1] = (real_num >> 1) + eqtlinfo->_cols[i << 1];
        eqtlinfo->_cols[(i + 1) << 1] = real_num + eqtlinfo->_cols[i << 1];
      }
      eqtlinfo->_valNum = eqtlinfo->_val.size();
      if (prtscr)
        std::cout << "eQTL summary data of " << eqtlinfo->_include.size() << " Probes and "
                  << eqtlinfo->_esi_include.size() << " SNPs to be included from [" + besdfile + "]." << std::endl;
      if (eqtlinfo->_include.size() < eqtlinfo->_probNum) update_epi(eqtlinfo);
      if (eqtlinfo->_esi_include.size() < eqtlinfo->_snpNum) update_esi(eqtlinfo);
    } else {
      eqtlinfo->_cols.resize(colNum);
      eqtlinfo->_rowid.resize(valNum);
      eqtlinfo->_val.resize(valNum);

      for (std::uint64_t i = 0; i < colNum; i++) eqtlinfo->_cols[i] = *ptr++;
      for (std::uint64_t i = 0; i < valNum; i++) eqtlinfo->_rowid[i] = *ptr++;
      auto* val_ptr = reinterpret_cast<float*>(ptr);
      for (std::uint64_t i = 0; i < valNum; i++) eqtlinfo->_val[i] = *val_ptr++;
      eqtlinfo->_valNum = valNum;
      if (prtscr)
        std::cout << "eQTL summary-level statistics of " << eqtlinfo->_probNum << " Probes and " << eqtlinfo->_snpNum
                  << " SNPs to be included from [" + besdfile + "]." << std::endl;
    }
    // terminate
    free(buffer);
  } else if (gflag == DENSE_FILE_TYPE_1 || gflag == DENSE_FILE_TYPE_3) {
    // clear datastruct for sparse befor read dense
    if (gflag == DENSE_FILE_TYPE_3) {
      int length = (RESERVEDUNITS - 1) * sizeof(int);
      char* indicators = new char[length];
      besd.read(indicators, length);
      auto* tmp = reinterpret_cast<int*>(indicators);
      int ss = *tmp++;
      if (ss != -9) {
        printf("The sample size is %d.\n", ss);
      }
      if (*tmp++ != eqtlinfo->_snpNum) {
        printf("ERROR: The SNPs in your .esi file are not in consistency with the one in .besd file %s.\n",
               besdfile.c_str());
        exit(EXIT_FAILURE);
      }
      if (*tmp++ != eqtlinfo->_probNum) {
        printf("ERROR: The probes in your .epi file are not in consistency with the one in .besd file %s.\n",
               besdfile.c_str());
        exit(EXIT_FAILURE);
      }
      delete[] indicators;
    }

    int infoLen = sizeof(std::uint32_t);
    if (gflag == DENSE_FILE_TYPE_3) infoLen = RESERVEDUNITS * sizeof(int);
    eqtlinfo->_cols.clear();
    eqtlinfo->_rowid.clear();
    eqtlinfo->_val.clear();
    eqtlinfo->_valNum = 0;
    std::uint64_t memsize2use = eqtlinfo->_include.size() * eqtlinfo->_esi_include.size() * 2 * sizeof(float);
    if (memsize2use > 0x200000000)
      printf("WARNING: %zu GB should be allocated for your besd file.\n", memsize2use >> 30);
    eqtlinfo->_bxz.resize(eqtlinfo->_include.size());
    eqtlinfo->_sexz.resize(eqtlinfo->_include.size());
    for (unsigned int i = 0; i < eqtlinfo->_include.size(); i++) {
      eqtlinfo->_bxz[i].resize(eqtlinfo->_esi_include.size());
      eqtlinfo->_sexz[i].resize(eqtlinfo->_esi_include.size());
    }
    char* buffer;
    buffer = static_cast<char*>(malloc(sizeof(char) * eqtlinfo->_snpNum << 3));
    if (buffer == nullptr) {
      fputs("Memory error", stderr);
      exit(1);
    }
    float* ft;
    float* se_ptr;
    if (eqtlinfo->_include.size() < eqtlinfo->_probNum || eqtlinfo->_esi_include.size() < eqtlinfo->_snpNum ||
        !sorted)  // means with the parameter --extract-probe. This also can read all the probes, but currently I don't
                  // think it is good for too many I/Os.
    {
      for (int i = 0; i < eqtlinfo->_include.size(); i++) {
        unsigned long pid = eqtlinfo->_include[i];
        besd.seekg(((pid * eqtlinfo->_snpNum) << 3) + infoLen);
        memset(buffer, 0, sizeof(char) * eqtlinfo->_snpNum << 3);
        besd.read(buffer, eqtlinfo->_snpNum << 3);
        ft = reinterpret_cast<float*>(buffer);
        for (int j = 0; j < eqtlinfo->_esi_include.size(); j++)
          eqtlinfo->_bxz[i][j] = *(ft + eqtlinfo->_esi_include[j]);
        se_ptr = ft + eqtlinfo->_snpNum;
        for (int j = 0; j < eqtlinfo->_esi_include.size(); j++)
          eqtlinfo->_sexz[i][j] = *(se_ptr + eqtlinfo->_esi_include[j]);
      }
      if (prtscr)
        std::cout << "eQTL summary-level statistics of " << eqtlinfo->_include.size() << " Probes and "
                  << eqtlinfo->_esi_include.size() << " SNPs to be included from [" + besdfile + "]." << std::endl;
      update_epi(eqtlinfo);
      update_esi(eqtlinfo);
    } else {
      // Read beta and SE directly into their destination rows. This avoids a
      // fixed 1 GiB staging allocation and handles payloads larger than a chunk.
      const std::streamsize perbeta = static_cast<std::streamsize>(eqtlinfo->_snpNum * sizeof(float));
      double disp = 0;
      for (std::uint64_t probcount = 0; probcount < eqtlinfo->_probNum; ++probcount) {
        besd.read(reinterpret_cast<char*>(eqtlinfo->_bxz[probcount].data()), perbeta);
        besd.read(reinterpret_cast<char*>(eqtlinfo->_sexz[probcount].data()), perbeta);
        if (!besd) {
          fprintf(stderr, "ERROR: failed to read complete dense BESD data from %s.\n", besdfile.c_str());
          exit(EXIT_FAILURE);
        }
        progress(static_cast<int>(probcount + 1), disp, static_cast<int>(eqtlinfo->_probNum));
      }
      if (prtscr)
        std::cout << "\neQTL summary data of " << eqtlinfo->_probNum << " Probes and " << eqtlinfo->_snpNum
                  << " SNPs to be included from [" + besdfile + "]." << std::endl;
    }
    free(buffer);
  }

  else if (gflag == 0x3f800000) {
    std::cout << "This is an old file format. Please use --make-besd to update the file format." << std::endl;
    // clear datastruct for dense befor read sparse
    eqtlinfo->_bxz.clear();
    eqtlinfo->_sexz.clear();

    std::uint64_t colNum = eqtlinfo->_probNum << 1;
    std::uint64_t valNum;
    std::uint64_t lSize;
    char* buffer;
    besd.seekg(0, besd.end);
    lSize = besd.tellg();

    besd.seekg(4);  // same as besd.seekg(4, besd.beg);
    besd.read(SIGN, 4);
    valNum = static_cast<std::uint32_t>(
        *reinterpret_cast<float*>(SIGN));  // int to float then float to int back can lose pricision. hence this clause
                                           // and bellow are unbelievable
    if (lSize - ((3 + colNum + (valNum << 1)) << 2) != 0) {
      printf("The file size is %zu", lSize);
      printf(" %zu + %zu + %zu + %zu + %zu\n", sizeof(float), sizeof(float), (1 + colNum) * sizeof(float),
             valNum * sizeof(float), valNum * sizeof(float));
      printf("ERROR: failed in binary file check.\n");
      exit(EXIT_FAILURE);
    }

    valNum = ((lSize >> 2) - 3 - colNum) >> 1;

    buffer = static_cast<char*>(malloc(sizeof(char) * (lSize - 8)));
    if (buffer == nullptr) {
      fputs("Memory error", stderr);
      exit(1);
    }
    besd.read(buffer, (lSize - 8));
    if (besd.gcount() + 8 != lSize) {
      fputs("Reading error", stderr);
      exit(2);
    }
    float* ptr;
    ptr = reinterpret_cast<float*>(buffer);

    if (eqtlinfo->_include.size() < eqtlinfo->_probNum || eqtlinfo->_esi_include.size() < eqtlinfo->_snpNum ||
        !sorted) {
      eqtlinfo->_cols.resize((eqtlinfo->_include.size() << 1) + 1);
      eqtlinfo->_cols[0] = static_cast<std::uint32_t>(*ptr);
      float* row_ptr;
      row_ptr = ptr + colNum + 1;
      float* val_ptr;
      val_ptr = row_ptr + valNum;

      std::map<int, int> _incld_id_map;
      long size = 0;
      for (int i = 0; i < eqtlinfo->_esi_include.size(); i++) {
        _incld_id_map.insert(std::pair<int, int>(eqtlinfo->_esi_include[i], i));
        if (size == _incld_id_map.size())
          throw std::runtime_error("Error: Duplicated SNP IDs found: \"" +
                                   eqtlinfo->_esi_rs[eqtlinfo->_esi_include[i]] + "\".");
        size = _incld_id_map.size();
      }

      for (int i = 0; i < eqtlinfo->_include.size(); i++) {
        unsigned long pid = eqtlinfo->_include[i];
        auto pos = static_cast<std::uint32_t>(*(ptr + (pid << 1)));
        auto pos1 = static_cast<std::uint32_t>(*(ptr + (pid << 1) + 1));
        std::uint32_t num = pos1 - pos;
        std::uint32_t real_num = 0;
        for (int j = 0; j < num << 1; j++) {
          auto rid = static_cast<std::uint32_t>(*(row_ptr + pos + j));

          std::map<int, int>::iterator iter;
          iter = _incld_id_map.find(rid);
          if (iter != _incld_id_map.end()) {
            int sid = iter->second;
            eqtlinfo->_rowid.push_back(sid);
            eqtlinfo->_val.push_back(*(val_ptr + pos + j));
            real_num++;
          }
        }
        eqtlinfo->_cols[(i << 1) + 1] = (real_num >> 1) + eqtlinfo->_cols[i << 1];
        eqtlinfo->_cols[(i + 1) << 1] = real_num + eqtlinfo->_cols[i << 1];
      }
      eqtlinfo->_valNum = eqtlinfo->_val.size();
      if (prtscr)
        std::cout << "eQTL summary data of " << eqtlinfo->_include.size() << " Probes and "
                  << eqtlinfo->_esi_include.size() << " SNPs to be included from [" + besdfile + "]." << std::endl;
      update_epi(eqtlinfo);
      update_esi(eqtlinfo);
    } else {
      eqtlinfo->_cols.resize(colNum + 1);
      eqtlinfo->_rowid.resize(valNum);
      eqtlinfo->_val.resize(valNum);
      for (int i = 0; i <= colNum; i++) eqtlinfo->_cols[i] = static_cast<std::uint32_t>(*ptr++);
      for (std::uint64_t i = 0; i < valNum; i++) eqtlinfo->_rowid[i] = static_cast<std::uint32_t>(*ptr++);
      for (std::uint64_t i = 0; i < valNum; i++) eqtlinfo->_val[i] = *ptr++;
      eqtlinfo->_valNum = valNum;
      if (prtscr)
        std::cout << "eQTL summary data of " << eqtlinfo->_probNum << " Probes and " << eqtlinfo->_snpNum
                  << " SNPs to be included from [" + besdfile + "]." << std::endl;
    }
    // terminate
    free(buffer);
  }

  else if (gflag == SPARSE_FILE_TYPE_3F || gflag == SPARSE_FILE_TYPE_3) {
    // clear datastruct for dense befor read sparse
    eqtlinfo->_bxz.clear();
    eqtlinfo->_sexz.clear();
    char* buffer;
    std::uint64_t colNum = (eqtlinfo->_probNum << 1) + 1;
    std::uint64_t valNum;
    std::uint64_t lSize;

    besd.seekg(0, besd.end);
    lSize = besd.tellg();

    besd.seekg(4);  // same as besd.seekg(4, besd.beg);
    if (gflag == SPARSE_FILE_TYPE_3) {
      int length = (RESERVEDUNITS - 1) * sizeof(int);
      char* indicators = new char[length];
      besd.read(indicators, length);
      auto* tmp = reinterpret_cast<int*>(indicators);
      int ss = *tmp++;
      if (ss != -9) {
        printf("The sample size is %d.\n", ss);
      }
      if (*tmp++ != eqtlinfo->_snpNum) {
        printf("ERROR: The SNPs in your .esi file are not in consistency with the one in .besd file %s.\n",
               besdfile.c_str());
        exit(EXIT_FAILURE);
      }
      if (*tmp++ != eqtlinfo->_probNum) {
        printf("ERROR: The probes in your .epi file are not in consistency with the one in .besd file %s.\n",
               besdfile.c_str());
        exit(EXIT_FAILURE);
      }
      delete[] indicators;
    }

    besd.read(SIGN, sizeof(std::uint64_t));
    valNum = *reinterpret_cast<std::uint64_t*>(SIGN);

    if (gflag == SPARSE_FILE_TYPE_3F) {
      if (lSize - (sizeof(std::uint32_t) + sizeof(std::uint64_t) + colNum * sizeof(std::uint64_t) +
                   valNum * sizeof(std::uint32_t) + valNum * sizeof(float)) !=
          0) {
        printf("The file size is %zu", lSize);
        printf(" %zu + %zu + %zu + %zu + %zu\n", sizeof(std::uint32_t), sizeof(std::uint64_t),
               colNum * sizeof(std::uint64_t), valNum * sizeof(std::uint32_t), valNum * sizeof(float));
        printf("ERROR: wrong value number. File %s is ruined.\n", besdfile.c_str());
        exit(EXIT_FAILURE);
      }
    } else {
      if (lSize - (RESERVEDUNITS * sizeof(int) + sizeof(std::uint64_t) + colNum * sizeof(std::uint64_t) +
                   valNum * sizeof(std::uint32_t) + valNum * sizeof(float)) !=
          0) {
        printf("The file size is %zu", lSize);
        printf(" %zu + %zu + %zu + %zu + %zu\n", RESERVEDUNITS * sizeof(int), sizeof(std::uint64_t),
               colNum * sizeof(std::uint64_t), valNum * sizeof(std::uint32_t), valNum * sizeof(float));
        printf("ERROR: wrong value number. File %s is ruined.\n", besdfile.c_str());
        exit(EXIT_FAILURE);
      }
    }

    if (eqtlinfo->_include.size() < eqtlinfo->_probNum || eqtlinfo->_esi_include.size() < eqtlinfo->_snpNum ||
        !sorted) {
      std::uint64_t colsize = colNum * sizeof(std::uint64_t);
      buffer = static_cast<char*>(malloc(sizeof(char) * (colsize)));
      if (buffer == nullptr) {
        fputs("Memory error when reading sparse BESD file.", stderr);
        exit(1);
      }
      besd.read(buffer, colsize);

      auto* ptr = reinterpret_cast<std::uint64_t*>(buffer);

      eqtlinfo->_cols.resize((eqtlinfo->_include.size() << 1) + 1);
      eqtlinfo->_cols[0] = *ptr;

      // Dense O(1) lookup from raw SNP index -> filtered index in _esi_include
      std::vector<int> snp_to_filtered(eqtlinfo->_snpNum, -1);
      for (std::size_t i = 0; i < eqtlinfo->_esi_include.size(); ++i) {
        const int raw_snp = eqtlinfo->_esi_include[i];
        if (snp_to_filtered[raw_snp] != -1) {
          throw std::runtime_error("Error: Duplicated SNP IDs found: \"" + eqtlinfo->_esi_rs[raw_snp] + "\".");
        }
        snp_to_filtered[raw_snp] = static_cast<int>(i);
      }

      std::uint64_t rowSTART = 0;
      std::uint64_t valSTART = 0;
      if (gflag == SPARSE_FILE_TYPE_3F) {
        rowSTART = sizeof(std::uint32_t) + sizeof(std::uint64_t) + colNum * sizeof(std::uint64_t);
        valSTART = sizeof(std::uint32_t) + sizeof(std::uint64_t) + colNum * sizeof(std::uint64_t) +
                   valNum * sizeof(std::uint32_t);
      } else {
        rowSTART = RESERVEDUNITS * sizeof(int) + sizeof(std::uint64_t) + colNum * sizeof(std::uint64_t);
        valSTART = RESERVEDUNITS * sizeof(int) + sizeof(std::uint64_t) + colNum * sizeof(std::uint64_t) +
                   valNum * sizeof(std::uint32_t);
      }
      std::vector<std::uint32_t> row_buf;
      std::vector<float> val_buf;
      for (std::size_t i = 0; i < eqtlinfo->_include.size(); ++i) {
        std::uint32_t pid = eqtlinfo->_include[i];
        std::uint64_t pos = *(ptr + (pid << 1));       // BETA START
        std::uint64_t pos1 = *(ptr + (pid << 1) + 1);  // SE START
        std::uint64_t num = pos1 - pos;

        std::uint64_t real_num = 0;
        if (num == 0) {
          eqtlinfo->_cols[(i << 1) + 1] = eqtlinfo->_cols[i << 1];
          eqtlinfo->_cols[(i + 1) << 1] = eqtlinfo->_cols[i << 1];
          continue;
        }
        const std::size_t count = static_cast<std::size_t>(num << 1);
        row_buf.resize(count);
        val_buf.resize(count);
        besd.seekg(rowSTART + pos * sizeof(std::uint32_t));
        besd.read(reinterpret_cast<char*>(row_buf.data()), static_cast<std::streamsize>(count * sizeof(std::uint32_t)));
        besd.seekg(valSTART + pos * sizeof(float));
        besd.read(reinterpret_cast<char*>(val_buf.data()), static_cast<std::streamsize>(count * sizeof(float)));
        for (std::size_t j = 0; j < count; ++j) {
          const std::uint32_t rid = row_buf[j];
          if (rid < eqtlinfo->_snpNum) {
            const int sid = snp_to_filtered[rid];
            if (sid >= 0) {
              eqtlinfo->_rowid.push_back(sid);
              eqtlinfo->_val.push_back(val_buf[j]);
              ++real_num;
            }
          }
        }
        eqtlinfo->_cols[(i << 1) + 1] = (real_num >> 1) + eqtlinfo->_cols[i << 1];
        eqtlinfo->_cols[(i + 1) << 1] = real_num + eqtlinfo->_cols[i << 1];
      }
      eqtlinfo->_valNum = eqtlinfo->_val.size();

      if (prtscr)
        std::cout << "eQTL summary data of " << eqtlinfo->_include.size()
                  << " Probes to be included from [" + besdfile + "]." << std::endl;
      update_epi(eqtlinfo);
      update_esi(eqtlinfo);
      free(buffer);
    } else {
      eqtlinfo->_cols.resize(colNum);
      eqtlinfo->_rowid.resize(valNum);
      eqtlinfo->_val.resize(valNum);

      const std::uint64_t expected_payload =
          colNum * sizeof(std::uint64_t) + valNum * sizeof(std::uint32_t) + valNum * sizeof(float);
      const std::uint64_t header_bytes =
          (gflag == SPARSE_FILE_TYPE_3F) ? (sizeof(std::uint32_t) + sizeof(std::uint64_t))
                                         : (RESERVEDUNITS * sizeof(int) + sizeof(std::uint64_t));
      std::uint64_t total_read = 0;
      if (colNum > 0) {
        besd.read(reinterpret_cast<char*>(eqtlinfo->_cols.data()),
                  static_cast<std::streamsize>(colNum * sizeof(std::uint64_t)));
        total_read += static_cast<std::uint64_t>(besd.gcount());
      }
      if (valNum > 0) {
        besd.read(reinterpret_cast<char*>(eqtlinfo->_rowid.data()),
                  static_cast<std::streamsize>(valNum * sizeof(std::uint32_t)));
        total_read += static_cast<std::uint64_t>(besd.gcount());
        besd.read(reinterpret_cast<char*>(eqtlinfo->_val.data()),
                  static_cast<std::streamsize>(valNum * sizeof(float)));
        total_read += static_cast<std::uint64_t>(besd.gcount());
      }
      if (total_read != expected_payload || total_read + header_bytes != lSize) {
        printf("ERROR: reading file %s error.\n", besdfile.c_str());
        exit(EXIT_FAILURE);
      }

      eqtlinfo->_valNum = valNum;
      if (prtscr)
        std::cout << "eQTL summary data of " << eqtlinfo->_probNum << " Probes to be included from [" + besdfile + "]."
                  << std::endl;
    }
  } else {
    std::cout
        << "SMR doesn't support this format. Please use OSCA (http://cnsgenomics.com/software/osca) to transform it "
           "to SMR format."
        << std::endl;
  }
  besd.close();
  eqtlinfo->detect_esi_position_order();
}

void filter_probe_null(eqtlInfo* eqtlinfo) {
  std::vector<std::string> nullprobes;
  nullprobes.reserve(eqtlinfo->_probNum);
  std::cout << "\nfiltering out the probes with no value..." << std::endl;
  if (eqtlinfo->_valNum == 0) {
    eqtlinfo->_include.clear();
    eqtlinfo->_include.reserve(eqtlinfo->_probNum);
    for (int i = 0; i < eqtlinfo->_probNum; i++) {
      bool NA_flag = true;
      for (int j = 0; j < eqtlinfo->_snpNum; j++) {
        if (fabs(eqtlinfo->_sexz[i][j] + 9) > 1e-6) {
          NA_flag = false;
          break;
        }
      }
      if (!NA_flag) eqtlinfo->_include.push_back(i);
      else nullprobes.push_back(eqtlinfo->_epi_prbID[i]);
    }
  } else {
    eqtlinfo->_include.clear();
    eqtlinfo->_include.reserve(eqtlinfo->_probNum);
    for (int i = 0; i < eqtlinfo->_probNum; i++) {
      if (eqtlinfo->_cols[(i << 1) + 1] > eqtlinfo->_cols[i << 1]) eqtlinfo->_include.push_back(i);
      else nullprobes.push_back(eqtlinfo->_epi_prbID[i]);
    }
  }
  eqtlinfo->_probe_name_map.clear();
  for (int i = 0, n = eqtlinfo->_include.size(); i < n; i++) {
    eqtlinfo->_probe_name_map.emplace(eqtlinfo->_epi_prbID[eqtlinfo->_include[i]], eqtlinfo->_include[i]);
  }
  if (!nullprobes.empty()) {
    std::string fname = "chr" + atos(eqtlinfo->_esi_chr[0]) + ".nullprobes.log";
    FILE* nullprobefile = fopen(fname.c_str(), "w");
    if (!(nullprobefile)) {
      printf("Error: Failed to open null probe log file.\n");
      exit(EXIT_FAILURE);
    }
    for (const auto& nullprobe : nullprobes) {
      fputs(nullprobe.c_str(), nullprobefile);
      fputs("\n", nullprobefile);
    }
    fclose(nullprobefile);
  }

  std::cout << eqtlinfo->_include.size() << " probes to be included." << std::endl;
}

bool has_suffix(const std::string& str, const std::string& suffix) {
  return str.size() >= suffix.size() && str.compare(str.size() - suffix.size(), suffix.size(), suffix) == 0;
}
bool has_prefix(const std::string& str, const std::string& prefix) {
  return str.size() >= prefix.size() && str.compare(0, prefix.size(), prefix) == 0;
}


void make_full_besd(char* outFileName, char* eqtlFileName, char* snplstName, char* problstName, bool bFlag,
                    bool make_besd_flag, char* snplst2exclde, char* problst2exclde, int cis_itvl, char* genelistName,
                    int chr, int prbchr, char* prbname, char* fromprbname, char* toprbname, int prbWind, int fromprbkb,
                    int toprbkb, bool prbwindFlag, char* genename, int snpchr, char* snprs, char* fromsnprs,
                    char* tosnprs, int snpWind, int fromsnpkb, int tosnpkb, bool snpwindFlag, bool cis_flag, int addn) {
  eqtlInfo eqtlinfo;

  std::cout << std::endl << "Reading eQTL summary data..." << std::endl;
  if (eqtlFileName != nullptr) {
    read_epifile(&eqtlinfo, std::string(eqtlFileName) + ".epi");
    epi_man(&eqtlinfo, problstName, genelistName, chr, prbchr, prbname, fromprbname, toprbname, prbWind, fromprbkb,
            toprbkb, prbwindFlag, genename);
    if (problst2exclde != nullptr) exclude_prob(&eqtlinfo, problst2exclde);

    read_esifile(&eqtlinfo, std::string(eqtlFileName) + ".esi");
    esi_man(&eqtlinfo, snplstName, chr, snpchr, snprs, fromsnprs, tosnprs, snpWind, fromsnpkb, tosnpkb, snpwindFlag,
            cis_flag, cis_itvl, prbname);
    if (snplst2exclde != nullptr) exclude_eqtl_snp(&eqtlinfo, snplst2exclde);

    read_besdfile(&eqtlinfo, std::string(eqtlFileName) + ".besd");
    if (eqtlinfo._rowid.empty() && eqtlinfo._bxz.empty()) {
      printf("No data included in the analysis.\n");
      exit(EXIT_FAILURE);
    }

  } else
    throw std::runtime_error(
        "Error: please input the eQTL summary information for the eQTL data files by the option --beqtl-summary.");

  filter_probe_null(&eqtlinfo);  // at the same time, reset the vector _include // checked 20171120, filterring
                                 // probe here is right.
  std::cout << "\nsaving eQTL data..." << std::endl;
  std::string esdfile = std::string(outFileName) + ".esi";
  std::ofstream smr(esdfile.c_str());
  if (!smr) throw std::runtime_error("Error: can not open the ESI file " + esdfile + " to save!");
  for (int i = 0; i < eqtlinfo._esi_include.size(); i++) {
    smr << eqtlinfo._esi_chr[eqtlinfo._esi_include[i]] << '\t' << eqtlinfo._esi_rs[eqtlinfo._esi_include[i]] << '\t'
        << eqtlinfo._esi_gd[eqtlinfo._esi_include[i]] << '\t' << eqtlinfo._esi_bp[eqtlinfo._esi_include[i]] << '\t'
        << eqtlinfo._esi_allele1[eqtlinfo._esi_include[i]] << '\t' << eqtlinfo._esi_allele2[eqtlinfo._esi_include[i]]
        << '\t' << eqtlinfo._esi_freq[eqtlinfo._esi_include[i]] << '\n';
  }
  smr.close();
  std::cout << eqtlinfo._esi_include.size() << " SNPs have been saved in the file [" + esdfile + "]." << std::endl;

  esdfile = std::string(outFileName) + ".epi";
  smr.open(esdfile.c_str());
  if (!smr) throw std::runtime_error("Error: can not open the EPI file " + esdfile + " to save!");
  for (int i = 0; i < eqtlinfo._include.size(); i++) {
    smr << eqtlinfo._epi_chr[eqtlinfo._include[i]] << '\t' << eqtlinfo._epi_prbID[eqtlinfo._include[i]] << '\t'
        << eqtlinfo._epi_gd[eqtlinfo._include[i]] << '\t' << eqtlinfo._epi_bp[eqtlinfo._include[i]] << '\t'
        << eqtlinfo._epi_gene[eqtlinfo._include[i]] << '\t' << eqtlinfo._epi_orien[eqtlinfo._include[i]] << '\n';
  }
  smr.close();
  std::cout << eqtlinfo._include.size() << " probes have been saved in the file [" + esdfile + "]." << std::endl;

  esdfile = std::string(outFileName) + ".besd";
  FILE* smr1;
  smr1 = fopen(esdfile.c_str(), "wb");
  if (!smr1) throw std::runtime_error("Error: can not open the BESD file " + esdfile + " to save!");
  if (eqtlinfo._valNum == 0) {
    std::vector<int> ten_ints(RESERVEDUNITS);
    ten_ints[0] = DENSE_FILE_TYPE_3;
    if (addn != -9) {
      printf("Adding the sample size  %d to the file %s.\n", addn, esdfile.c_str());
      ten_ints[1] = addn;
    } else {
      ten_ints[1] = -9;
    }
    ten_ints[2] = static_cast<int>(eqtlinfo._esi_include.size());
    ten_ints[3] = static_cast<int>(eqtlinfo._include.size());
    for (int i = 4; i < RESERVEDUNITS; i++) ten_ints[i] = -9;
    fwrite(&ten_ints[0], sizeof(int), RESERVEDUNITS, smr1);

    std::uint64_t bsize = (eqtlinfo._include.size() * eqtlinfo._snpNum << 1);
    auto* buffer = static_cast<float*>(malloc(sizeof(float) * bsize));
    memset(buffer, 0, sizeof(float) * bsize);
    float* ptr = buffer;
    std::uint64_t pro_num = eqtlinfo._include.size();
    std::uint64_t snp_num = eqtlinfo._snpNum;
    for (int i = 0; i < pro_num; i++) {
      memcpy(ptr + (i << 1) * snp_num, &eqtlinfo._bxz[eqtlinfo._include[i]][0], sizeof(float) * snp_num);
      memcpy(ptr + ((i << 1) + 1) * snp_num, &eqtlinfo._sexz[eqtlinfo._include[i]][0], sizeof(float) * snp_num);
    }
    fwrite(buffer, sizeof(float), bsize, smr1);
    free(buffer);
  } else {
    std::vector<int> ten_ints(RESERVEDUNITS);
    ten_ints[0] = SPARSE_FILE_TYPE_3;
    if (addn != -9) {
      printf("Adding the sample size  %d to the file %s.\n", addn, esdfile.c_str());
      ten_ints[1] = addn;
    } else {
      ten_ints[1] = -9;
    }
    ten_ints[2] = static_cast<int>(eqtlinfo._esi_include.size());
    ten_ints[3] = static_cast<int>(eqtlinfo._include.size());
    for (int i = 4; i < RESERVEDUNITS; i++) ten_ints[i] = -9;
    fwrite(&ten_ints[0], sizeof(int), RESERVEDUNITS, smr1);

    std::uint64_t colSize = sizeof(std::uint64_t) * ((eqtlinfo._include.size() << 1) + 1);
    std::uint64_t rowSize = sizeof(std::uint32_t) * eqtlinfo._valNum;
    std::uint64_t valSize = sizeof(float) * eqtlinfo._valNum;
    std::uint64_t valNum = eqtlinfo._valNum;
    std::uint64_t bufsize = sizeof(std::uint64_t) + colSize + rowSize + valSize;

    auto* buffer = static_cast<char*>(malloc(sizeof(char) * bufsize));
    memset(buffer, 0, sizeof(char) * bufsize);
    char* wptr = buffer;
    memcpy(wptr, &valNum, sizeof(std::uint64_t));
    wptr += sizeof(std::uint64_t);
    auto* uptr = reinterpret_cast<std::uint64_t*>(wptr);
    *uptr++ = 0;
    for (int i = 0; i < eqtlinfo._include.size(); i++) {
      *uptr++ = eqtlinfo._cols[(eqtlinfo._include[i] << 1) + 1];
      *uptr++ = eqtlinfo._cols[(eqtlinfo._include[i] + 1) << 1];
    }
    wptr += colSize;
    memcpy(wptr, &eqtlinfo._rowid[0], rowSize);
    wptr += rowSize;
    memcpy(wptr, &eqtlinfo._val[0], valSize);
    fwrite(buffer, sizeof(char), bufsize, smr1);
    free(buffer);
  }
  fclose(smr1);

  std::cout << "Effect sizes (beta) and SEfor " << eqtlinfo._include.size() << " Probes and " << eqtlinfo._snpNum
            << " SNPs have been saved in the binary file [" + esdfile + "]." << std::endl;
}

// sort in ascend order
int comp(const void* a, const void* b) {
  if ((*reinterpret_cast<const probeinfolst*>(a)).probechr != (*reinterpret_cast<const probeinfolst*>(b)).probechr)
    return ((*reinterpret_cast<const probeinfolst*>(a)).probechr > (*reinterpret_cast<const probeinfolst*>(b)).probechr)
               ? 1
               : -1;
  if ((*reinterpret_cast<const probeinfolst*>(a)).bp != (*reinterpret_cast<const probeinfolst*>(b)).bp)
    return ((*reinterpret_cast<const probeinfolst*>(a)).bp > (*reinterpret_cast<const probeinfolst*>(b)).bp) ? 1 : -1;
  return 0;
}

int comp2(const void* a, const void* b) {
  if ((*reinterpret_cast<const probeinfolst2*>(a)).probechr != (*reinterpret_cast<const probeinfolst2*>(b)).probechr)
    return ((*reinterpret_cast<const probeinfolst2*>(a)).probechr >
            (*reinterpret_cast<const probeinfolst2*>(b)).probechr)
               ? 1
               : -1;
  if ((*reinterpret_cast<const probeinfolst2*>(a)).bp != (*reinterpret_cast<const probeinfolst2*>(b)).bp)
    return ((*reinterpret_cast<const probeinfolst2*>(a)).bp > (*reinterpret_cast<const probeinfolst2*>(b)).bp) ? 1 : -1;
  return 0;
}

int comp_esi(const void* a, const void* b) {
  if ((*reinterpret_cast<const snpinfolst*>(a)).snpchr != (*reinterpret_cast<const snpinfolst*>(b)).snpchr)
    return ((*reinterpret_cast<const snpinfolst*>(a)).snpchr > (*reinterpret_cast<const snpinfolst*>(b)).snpchr) ? 1
                                                                                                                 : -1;
  if ((*reinterpret_cast<const snpinfolst*>(a)).bp != (*reinterpret_cast<const snpinfolst*>(b)).bp)
    return ((*reinterpret_cast<const snpinfolst*>(a)).bp > (*reinterpret_cast<const snpinfolst*>(b)).bp) ? 1 : -1;
  return 0;
}

int comp_i4tran(const void* a, const void* b) {
  if ((*reinterpret_cast<const info4trans*>(a)).snpchr != (*reinterpret_cast<const info4trans*>(b)).snpchr)
    return ((*reinterpret_cast<const info4trans*>(a)).snpchr > (*reinterpret_cast<const info4trans*>(b)).snpchr) ? 1
                                                                                                                 : -1;
  if ((*reinterpret_cast<const info4trans*>(a)).bp != (*reinterpret_cast<const info4trans*>(b)).bp)
    return ((*reinterpret_cast<const info4trans*>(a)).bp > (*reinterpret_cast<const info4trans*>(b)).bp) ? 1 : -1;
  return 0;
}

int comp_estn(const void* a, const void* b) {
  if ((*reinterpret_cast<const snpinfolst*>(a)).estn == (*reinterpret_cast<const snpinfolst*>(b)).estn) return 0;
  return ((*reinterpret_cast<const snpinfolst*>(a)).estn > (*reinterpret_cast<const snpinfolst*>(b)).estn) ? 1 : -1;
}

void free_snplist(std::vector<snpinfolst>& a) {
  for (auto& i : a) {
    if (i.snprs) free2(&i.snprs);
    if (i.a1) free2(&i.a1);
    if (i.a2) free2(&i.a2);
  }
}

void free_probelist(std::vector<probeinfolst>& a) {
  for (auto& i : a) {
    if (i.probeId) free2(&i.probeId);
    if (i.genename) free2(&i.genename);
    if (i.esdpath) free2(&i.esdpath);
    if (i.bfilepath) free2(&i.bfilepath);
  }
}

void free_snplist(std::vector<info4trans>& a) {
  for (auto& i : a) {
    if (i.snprs) free2(&i.snprs);
    if (i.a1) free2(&i.a1);
    if (i.a2) free2(&i.a2);
  }
}

void free_probelist(std::vector<probeinfolst2>& a) {
  for (auto& i : a) {
    if (i.probeId) free2(&i.probeId);
    if (i.genename) free2(&i.genename);
  }
}

void update_freq(char* eqtlFileName, char* frqfile) {
  eqtlInfo eqtlinfo;
  if (eqtlFileName == nullptr)
    throw std::runtime_error(
        "Error: please input eQTL summary data for updating allele frequency information by the flag --eqtl-summary.");

  read_esifile(&eqtlinfo, std::string(eqtlFileName) + ".esi");
  std::ifstream frq(frqfile);
  if (!frq) throw std::runtime_error("Error: can not open the file [" + std::string(frqfile) + "] to read.");
  std::cout << "Reading allele frequency information from [" + std::string(frqfile) + "]." << std::endl;
  FILE* fsnpfptr = fopen((std::string(frqfile) + ".unmatched.snp.list").c_str(), "w");
  if (!(fsnpfptr)) {
    printf("Error: Failed to open unmatched SNP log file.\n");
    exit(EXIT_FAILURE);
  }

  std::vector<std::string> vs_buf;
  std::unordered_map<std::string, int>::iterator iter;
  char buf[MAX_LINE_SIZE];
  int lineNum(0);
  int fsnpNum(0);
  int falleleNum(0);
  int hitNum(0);
  while (!frq.eof()) {
    frq.getline(buf, MAX_LINE_SIZE);
    if (buf[0] != '\0') {
      vs_buf.clear();
      int col_num = split_string(buf, vs_buf, ", \t\n");
      if (col_num != 4) {
        printf("ERROR: column number is not correct in row %d!\n", lineNum + 1);
        exit(EXIT_FAILURE);
      }
      if (is_na(vs_buf[0]) || vs_buf[0] == "0") {
        printf("ERROR: SNP name is \"NA\" in row %d.\n", lineNum + 1);
        exit(EXIT_FAILURE);
      }
      if (is_na(vs_buf[3])) {
        printf("ERROR: frequency of the effect allele is \"NA\" in row %d.\n", lineNum + 1);
        exit(EXIT_FAILURE);
      }
      if (atof(vs_buf[3].c_str()) >= 1 || atof(vs_buf[3].c_str()) <= 0) {
        printf("ERROR: frequency should be between (0 , 1) in row %d.\n", lineNum + 1);
        exit(EXIT_FAILURE);
      }
      iter = eqtlinfo._snp_name_map.find(vs_buf[0]);
      if (iter != eqtlinfo._snp_name_map.end()) {
        int snpidx = iter->second;
        if (eqtlinfo._esi_allele1[snpidx] == vs_buf[1] && eqtlinfo._esi_allele2[snpidx] == vs_buf[2]) {
          eqtlinfo._esi_freq[snpidx] = atof(vs_buf[3].c_str());
          hitNum++;
        } else if (eqtlinfo._esi_allele1[snpidx] == vs_buf[2] && eqtlinfo._esi_allele2[snpidx] == vs_buf[1]) {
          eqtlinfo._esi_freq[snpidx] = 1 - atof(vs_buf[3].c_str());
          hitNum++;
        } else {
          falleleNum++;
          std::string logstr = vs_buf[0] + '\t' + "failedAlleleCheck" + '\n';
          fputs(logstr.c_str(), fsnpfptr);
        }

      } else {
        fsnpNum++;
        std::string logstr = vs_buf[0] + '\t' + "failedSNPMatch" + '\n';
        fputs(logstr.c_str(), fsnpfptr);
      }
      lineNum++;
    }
  }
  fclose(fsnpfptr);
  frq.close();
  std::cout << lineNum << " SNPs to be included from [" + std::string(frqfile) + "]." << std::endl;
  printf("%d SNPs hitted, %d SNPs failed in SNP match and %d SNPs failed in allele check.\n", hitNum, fsnpNum,
         falleleNum);

  std::string esifile = std::string(eqtlFileName) + ".esi";
  std::ofstream smr(esifile.c_str());
  if (!smr) throw std::runtime_error("Error: can not open the ESI file " + esifile + " to save!");
  for (int i = 0; i < eqtlinfo._snpNum; i++) {
    smr << eqtlinfo._esi_chr[i] << '\t' << eqtlinfo._esi_rs[i] << '\t' << eqtlinfo._esi_gd[i] << '\t'
        << eqtlinfo._esi_bp[i] << '\t' << eqtlinfo._esi_allele1[i] << '\t' << eqtlinfo._esi_allele2[i] << '\t'
        << eqtlinfo._esi_freq[i] << '\n';
  }
  smr.close();
  std::cout << eqtlinfo._snpNum << " SNPs have been saved in the file [" + esifile + "]." << std::endl;
}


void read_besdfile_mmap(eqtlInfo* eqtlinfo, MappedFile mapped, bool prtscr) {
  if (eqtlinfo->_include.empty()) throw std::runtime_error("Error: No probe is retained for analysis.");
  if (eqtlinfo->_esi_include.empty()) throw std::runtime_error("Error: No SNP is retained for analysis.");
  bool sorted = std::is_sorted(eqtlinfo->_esi_include.begin(), eqtlinfo->_esi_include.end()) &&
                std::is_sorted(eqtlinfo->_include.begin(), eqtlinfo->_include.end());

  eqtlinfo->_cols.clear();
  eqtlinfo->_rowid.clear();
  eqtlinfo->_val.clear();
  eqtlinfo->_valNum = 0;
  eqtlinfo->_bxz.clear();
  eqtlinfo->_sexz.clear();

  // the fastest way is using malloc and memcpy
  const std::string& besdfile = mapped.filename();
  if (!mapped.valid()) {
    fprintf(stderr, "besd file mapped failed, path=%s", besdfile.c_str());
    exit(EXIT_FAILURE);
  }

  if (prtscr) std::cout << "Reading eQTL summary data from [" + besdfile + "]." << std::endl;

  auto gflag = mapped.read_from<std::uint32_t>(0);

  std::cout << "gflag:" << gflag << std::endl;

  if (gflag == 0x40000000) {
    std::cout << "gflag == 0x40000000" << std::endl;

    // clear datastruct for dense befor read sparse
    std::cout << "This is an old file format. Please use --make-besd to update the file format." << std::endl;
    eqtlinfo->_bxz.clear();
    eqtlinfo->_sexz.clear();

    std::uint64_t colNum = (eqtlinfo->_probNum << 1) + 1;
    std::uint64_t valNum;
    std::uint64_t lSize;
    char* buffer;
    lSize = mapped.size();

    valNum = mapped.read_from<std::uint64_t>(4);
    if (lSize - (sizeof(float) + sizeof(std::uint64_t) + (colNum + valNum) * sizeof(std::uint32_t) +
                 valNum * sizeof(float)) !=
        0) {
      printf("The file size is %zu", lSize);
      printf(" %zu + %zu + %zu + %zu + %zu\n", sizeof(float), sizeof(std::uint64_t), colNum * sizeof(std::uint32_t),
             valNum * sizeof(std::uint32_t), valNum * sizeof(float));
      printf("ERROR: failed in binary file check.\n");
      exit(EXIT_FAILURE);
    }

    buffer = mapped.offset<char*>(4 + sizeof(std::uint64_t));
    if (buffer == nullptr) {
      fputs("Memory error.\n", stderr);
      exit(1);
    }

    std::uint32_t* ptr;
    ptr = reinterpret_cast<std::uint32_t*>(buffer);

    if (eqtlinfo->_include.size() < eqtlinfo->_probNum || eqtlinfo->_esi_include.size() < eqtlinfo->_snpNum ||
        !sorted) {
      eqtlinfo->_cols.resize((eqtlinfo->_include.size() << 1) + 1);
      eqtlinfo->_cols[0] = *ptr;
      std::uint32_t* row_ptr;
      row_ptr = ptr + colNum;
      float* val_ptr;
      val_ptr = reinterpret_cast<float*>(row_ptr + valNum);

      std::map<int, int> _incld_id_map;
      long size = 0;
      for (int i = 0; i < eqtlinfo->_esi_include.size(); i++) {
        _incld_id_map.emplace(eqtlinfo->_esi_include[i], i);
        if (size == _incld_id_map.size())
          throw std::runtime_error("Error: Duplicated SNP IDs found: \"" +
                                   eqtlinfo->_esi_rs[eqtlinfo->_esi_include[i]] + "\".");
        size = _incld_id_map.size();
      }

      for (int i = 0; i < eqtlinfo->_include.size(); i++) {
        std::uint32_t pid = eqtlinfo->_include[i];
        std::uint32_t pos = *(ptr + (pid << 1));
        std::uint32_t pos1 = *(ptr + (pid << 1) + 1);
        std::uint32_t num = pos1 - pos;
        std::uint32_t real_num = 0;
        for (int j = 0; j < num << 1; j++) {
          std::uint32_t rid = *(row_ptr + pos + j);

          std::map<int, int>::iterator iter;
          iter = _incld_id_map.find(rid);
          if (iter != _incld_id_map.end()) {
            int sid = iter->second;
            eqtlinfo->_rowid.push_back(sid);
            eqtlinfo->_val.push_back(*(val_ptr + pos + j));
            real_num++;
          }
        }
        eqtlinfo->_cols[(i << 1) + 1] = (real_num >> 1) + eqtlinfo->_cols[i << 1];
        eqtlinfo->_cols[(i + 1) << 1] = real_num + eqtlinfo->_cols[i << 1];
      }
      eqtlinfo->_valNum = eqtlinfo->_val.size();
      if (prtscr)
        std::cout << "eQTL summary data of " << eqtlinfo->_include.size() << " Probes and "
                  << eqtlinfo->_esi_include.size() << " SNPs to be included from [" + besdfile + "]." << std::endl;
      if (eqtlinfo->_include.size() < eqtlinfo->_probNum) update_epi(eqtlinfo);
      if (eqtlinfo->_esi_include.size() < eqtlinfo->_snpNum) update_esi(eqtlinfo);
    } else {
      eqtlinfo->_cols.resize(colNum);
      eqtlinfo->_rowid.resize(valNum);
      eqtlinfo->_val.resize(valNum);

      for (std::uint64_t i = 0; i < colNum; i++) eqtlinfo->_cols[i] = *ptr++;
      for (std::uint64_t i = 0; i < valNum; i++) eqtlinfo->_rowid[i] = *ptr++;
      auto* val_ptr = reinterpret_cast<float*>(ptr);
      for (std::uint64_t i = 0; i < valNum; i++) eqtlinfo->_val[i] = *val_ptr++;
      eqtlinfo->_valNum = valNum;
      if (prtscr)
        std::cout << "eQTL summary-level statistics of " << eqtlinfo->_probNum << " Probes and " << eqtlinfo->_snpNum
                  << " SNPs to be included from [" + besdfile + "]." << std::endl;
    }
  } else if (gflag == DENSE_FILE_TYPE_1 || gflag == DENSE_FILE_TYPE_3) {
    // clear datastruct for sparse befor read dense
    if (gflag == DENSE_FILE_TYPE_3) {
      int length = (RESERVEDUNITS - 1) * sizeof(int);
      char* indicators = mapped.offset<char*>(4);

      auto* tmp = reinterpret_cast<int*>(indicators);
      int ss = *tmp++;
      if (ss != -9) {
        printf("The sample size is %d.\n", ss);
      }
      if (*tmp++ != eqtlinfo->_snpNum) {
        printf("ERROR: The SNPs in your .esi file are not in consistency with the one in .besd file %s.\n",
               besdfile.c_str());
        exit(EXIT_FAILURE);
      }
      if (*tmp++ != eqtlinfo->_probNum) {
        printf("ERROR: The probes in your .epi file are not in consistency with the one in .besd file %s.\n",
               besdfile.c_str());
        exit(EXIT_FAILURE);
      }
    }

    int infoLen = sizeof(std::uint32_t);
    if (gflag == DENSE_FILE_TYPE_3) infoLen = RESERVEDUNITS * sizeof(int);
    eqtlinfo->_cols.clear();
    eqtlinfo->_rowid.clear();
    eqtlinfo->_val.clear();
    eqtlinfo->_valNum = 0;
    std::uint64_t memsize2use = eqtlinfo->_include.size() * eqtlinfo->_esi_include.size() * 2 * sizeof(float);
    if (memsize2use > 0x200000000)
      printf("WARNING: %lu GB should be allocated for your besd file.\n", memsize2use >> 30);
    eqtlinfo->_bxz.resize(eqtlinfo->_include.size());
    eqtlinfo->_sexz.resize(eqtlinfo->_include.size());
    for (unsigned int i = 0; i < eqtlinfo->_include.size(); i++) {
      eqtlinfo->_bxz[i].resize(eqtlinfo->_esi_include.size());
      eqtlinfo->_sexz[i].resize(eqtlinfo->_esi_include.size());
    }
    char* buffer;
    float* ft;
    float* se_ptr;
    if (eqtlinfo->_include.size() < eqtlinfo->_probNum || eqtlinfo->_esi_include.size() < eqtlinfo->_snpNum ||
        !sorted)  // means with the parameter --extract-probe. This also can read all the probes, but currently I don't
                  // think it is good for too many I/Os.
    {
      for (int i = 0; i < eqtlinfo->_include.size(); i++) {
        unsigned long pid = eqtlinfo->_include[i];
        buffer = mapped.offset<char*>(((pid * eqtlinfo->_snpNum) << 3) + infoLen);
        ft = reinterpret_cast<float*>(buffer);
        for (int j = 0; j < eqtlinfo->_esi_include.size(); j++)
          eqtlinfo->_bxz[i][j] = *(ft + eqtlinfo->_esi_include[j]);
        se_ptr = ft + eqtlinfo->_snpNum;
        for (int j = 0; j < eqtlinfo->_esi_include.size(); j++)
          eqtlinfo->_sexz[i][j] = *(se_ptr + eqtlinfo->_esi_include[j]);
      }
      if (prtscr)
        std::cout << "eQTL summary-level statistics of " << eqtlinfo->_include.size() << " Probes and "
                  << eqtlinfo->_esi_include.size() << " SNPs to be included from [" + besdfile + "]." << std::endl;
      update_epi(eqtlinfo);
      update_esi(eqtlinfo);
    } else {
      const std::uint64_t perbeta = eqtlinfo->_snpNum * sizeof(float);
      const std::uint64_t probe_bytes = perbeta << 1;
      if (probe_bytes == 0 || mapped.size() < static_cast<std::uint64_t>(infoLen) ||
          mapped.size() - infoLen != eqtlinfo->_probNum * probe_bytes) {
        throw std::runtime_error("Error: dense BESD file has an invalid size: " + besdfile);
      }

      size_t read_offset = static_cast<size_t>(infoLen);
      double disp = 0;
      for (std::uint64_t probcount = 0; probcount < eqtlinfo->_probNum; ++probcount) {
        const char* rptr = mapped.offset<char*>(read_offset);
        memcpy(&eqtlinfo->_bxz[probcount][0], rptr, perbeta);
        rptr += perbeta;
        memcpy(&eqtlinfo->_sexz[probcount][0], rptr, perbeta);
        read_offset += probe_bytes;
        progress(static_cast<int>(probcount + 1), disp, static_cast<int>(eqtlinfo->_probNum));
      }
      if (prtscr)
        std::cout << "\neQTL summary data of " << eqtlinfo->_probNum << " Probes and " << eqtlinfo->_snpNum
                  << " SNPs to be included from [" + besdfile + "]." << std::endl;
    }
  }

  else if (gflag == 0x3f800000) {
    std::cout << "This is an old file format. Please use --make-besd to update the file format." << std::endl;
    // clear datastruct for dense befor read sparse
    eqtlinfo->_bxz.clear();
    eqtlinfo->_sexz.clear();

    std::uint64_t colNum = eqtlinfo->_probNum << 1;
    std::uint64_t valNum;
    std::uint64_t lSize;
    char* buffer;
    lSize = mapped.size();

    valNum = static_cast<std::uint32_t>(mapped.read_from<float>(4));
    if (lSize - ((3 + colNum + (valNum << 1)) << 2) != 0) {
      printf("The file size is %zu", lSize);
      printf(" %zu + %zu + %zu + %zu + %zu\n", sizeof(float), sizeof(float), (1 + colNum) * sizeof(float),
             valNum * sizeof(float), valNum * sizeof(float));
      printf("ERROR: failed in binary file check.\n");
      exit(EXIT_FAILURE);
    }

    valNum = ((lSize >> 2) - 3 - colNum) >> 1;

    buffer = mapped.offset<char*>(8);
    float* ptr;
    ptr = reinterpret_cast<float*>(buffer);

    if (eqtlinfo->_include.size() < eqtlinfo->_probNum || eqtlinfo->_esi_include.size() < eqtlinfo->_snpNum ||
        !sorted) {
      eqtlinfo->_cols.resize((eqtlinfo->_include.size() << 1) + 1);
      eqtlinfo->_cols[0] = static_cast<std::uint32_t>(*ptr);
      float* row_ptr;
      row_ptr = ptr + colNum + 1;
      float* val_ptr;
      val_ptr = row_ptr + valNum;

      std::map<int, int> _incld_id_map;
      long size = 0;
      for (int i = 0; i < eqtlinfo->_esi_include.size(); i++) {
        _incld_id_map.insert(std::pair<int, int>(eqtlinfo->_esi_include[i], i));
        if (size == _incld_id_map.size())
          throw std::runtime_error("Error: Duplicated SNP IDs found: \"" +
                                   eqtlinfo->_esi_rs[eqtlinfo->_esi_include[i]] + "\".");
        size = _incld_id_map.size();
      }

      for (int i = 0; i < eqtlinfo->_include.size(); i++) {
        unsigned long pid = eqtlinfo->_include[i];
        auto pos = static_cast<std::uint32_t>(*(ptr + (pid << 1)));
        auto pos1 = static_cast<std::uint32_t>(*(ptr + (pid << 1) + 1));
        std::uint32_t num = pos1 - pos;
        std::uint32_t real_num = 0;
        for (int j = 0; j < num << 1; j++) {
          auto rid = static_cast<std::uint32_t>(*(row_ptr + pos + j));

          std::map<int, int>::iterator iter;
          iter = _incld_id_map.find(rid);
          if (iter != _incld_id_map.end()) {
            int sid = iter->second;
            eqtlinfo->_rowid.push_back(sid);
            eqtlinfo->_val.push_back(*(val_ptr + pos + j));
            real_num++;
          }
        }
        eqtlinfo->_cols[(i << 1) + 1] = (real_num >> 1) + eqtlinfo->_cols[i << 1];
        eqtlinfo->_cols[(i + 1) << 1] = real_num + eqtlinfo->_cols[i << 1];
      }
      eqtlinfo->_valNum = eqtlinfo->_val.size();
      if (prtscr)
        std::cout << "eQTL summary data of " << eqtlinfo->_include.size() << " Probes and "
                  << eqtlinfo->_esi_include.size() << " SNPs to be included from [" + besdfile + "]." << std::endl;
      update_epi(eqtlinfo);
      update_esi(eqtlinfo);
    } else {
      eqtlinfo->_cols.resize(colNum + 1);
      eqtlinfo->_rowid.resize(valNum);
      eqtlinfo->_val.resize(valNum);
      for (int i = 0; i <= colNum; i++) eqtlinfo->_cols[i] = static_cast<std::uint32_t>(*ptr++);
      for (std::uint64_t i = 0; i < valNum; i++) eqtlinfo->_rowid[i] = static_cast<std::uint32_t>(*ptr++);
      for (std::uint64_t i = 0; i < valNum; i++) eqtlinfo->_val[i] = *ptr++;
      eqtlinfo->_valNum = valNum;
      if (prtscr)
        std::cout << "eQTL summary data of " << eqtlinfo->_probNum << " Probes and " << eqtlinfo->_snpNum
                  << " SNPs to be included from [" + besdfile + "]." << std::endl;
    }
    // terminate
  }

  else if (gflag == SPARSE_FILE_TYPE_3F || gflag == SPARSE_FILE_TYPE_3) {
    // clear datastruct for dense befor read sparse
    eqtlinfo->_bxz.clear();
    eqtlinfo->_sexz.clear();
    std::uint64_t colNum = (eqtlinfo->_probNum << 1) + 1;
    std::uint64_t valNum;
    std::uint64_t lSize;

    lSize = mapped.size();

    size_t read_offset = 4;
    if (gflag == SPARSE_FILE_TYPE_3) {
      int length = (RESERVEDUNITS - 1) * sizeof(int);
      char* indicators = mapped.offset<char*>(read_offset);
      read_offset += length;

      auto* tmp = reinterpret_cast<int*>(indicators);
      int ss = *tmp++;
      if (ss != -9) {
        printf("The sample size is %d.\n", ss);
      }
      if (*tmp++ != eqtlinfo->_snpNum) {
        printf("ERROR: The SNPs in your .esi file are not in consistency with the one in .besd file %s.\n",
               besdfile.c_str());
        exit(EXIT_FAILURE);
      }
      if (*tmp++ != eqtlinfo->_probNum) {
        printf("ERROR: The probes in your .epi file are not in consistency with the one in .besd file %s.\n",
               besdfile.c_str());
        exit(EXIT_FAILURE);
      }
    }

    valNum = mapped.read_from<std::uint64_t>(read_offset);
    read_offset += sizeof(std::uint64_t);

    if (gflag == SPARSE_FILE_TYPE_3F) {
      if (lSize - (sizeof(std::uint32_t) + sizeof(std::uint64_t) + colNum * sizeof(std::uint64_t) +
                   valNum * sizeof(std::uint32_t) + valNum * sizeof(float)) !=
          0) {
        printf("The file size is %zu", lSize);
        printf(" %zu + %zu + %zu + %zu + %zu\n", sizeof(std::uint32_t), sizeof(std::uint64_t),
               colNum * sizeof(std::uint64_t), valNum * sizeof(std::uint32_t), valNum * sizeof(float));
        printf("ERROR: wrong value number. File %s is ruined.\n", besdfile.c_str());
        exit(EXIT_FAILURE);
      }
    } else {
      if (lSize - (RESERVEDUNITS * sizeof(int) + sizeof(std::uint64_t) + colNum * sizeof(std::uint64_t) +
                   valNum * sizeof(std::uint32_t) + valNum * sizeof(float)) !=
          0) {
        printf("The file size is %zu", lSize);
        printf(" %zu + %zu + %zu + %zu + %zu\n", RESERVEDUNITS * sizeof(int), sizeof(std::uint64_t),
               colNum * sizeof(std::uint64_t), valNum * sizeof(std::uint32_t), valNum * sizeof(float));
        printf("ERROR: wrong value number. File %s is ruined.\n", besdfile.c_str());
        exit(EXIT_FAILURE);
      }
    }

    if (eqtlinfo->_include.size() < eqtlinfo->_probNum || eqtlinfo->_esi_include.size() < eqtlinfo->_snpNum ||
        !sorted) {
      eqtlinfo->_cols.resize((eqtlinfo->_include.size() << 1) + 1);
      eqtlinfo->_cols[0] = mapped.read_from<std::uint64_t>(read_offset);

      // snp indices to index in _esi_include
      // Dense O(1) lookup from raw SNP index -> filtered index in _esi_include
      std::vector<int> snp_to_filtered(eqtlinfo->_snpNum, -1);
      for (std::size_t i = 0; i < eqtlinfo->_esi_include.size(); ++i) {
        const int raw_snp = eqtlinfo->_esi_include[i];
        if (snp_to_filtered[raw_snp] != -1) {
          throw std::runtime_error("Error: Duplicated SNP IDs found: \"" + eqtlinfo->_esi_rs[raw_snp] + "\".");
        }
        snp_to_filtered[raw_snp] = static_cast<int>(i);
      }

      std::uint64_t rowSTART = 0;
      std::uint64_t valSTART = 0;
      if (gflag == SPARSE_FILE_TYPE_3F) {
        rowSTART = sizeof(std::uint32_t) + sizeof(std::uint64_t) + colNum * sizeof(std::uint64_t);
        valSTART = sizeof(std::uint32_t) + sizeof(std::uint64_t) + colNum * sizeof(std::uint64_t) +
                   valNum * sizeof(std::uint32_t);
      } else {
        rowSTART = RESERVEDUNITS * sizeof(int) + sizeof(std::uint64_t) + colNum * sizeof(std::uint64_t);
        valSTART = RESERVEDUNITS * sizeof(int) + sizeof(std::uint64_t) + colNum * sizeof(std::uint64_t) +
                   valNum * sizeof(std::uint32_t);
      }
      for (std::size_t i = 0; i < eqtlinfo->_include.size(); ++i) {
        std::uint32_t pid = eqtlinfo->_include[i];
        std::uint64_t pos = mapped.read_from<std::uint64_t>(read_offset + (pid << 1) * sizeof(std::uint64_t));
        std::uint64_t pos1 = mapped.read_from<std::uint64_t>(read_offset + ((pid << 1) + 1) * sizeof(std::uint64_t));
        std::uint64_t num = pos1 - pos;

        std::uint64_t real_num = 0;
        if (num == 0) {
          eqtlinfo->_cols[(i << 1) + 1] = eqtlinfo->_cols[i << 1];
          eqtlinfo->_cols[(i + 1) << 1] = eqtlinfo->_cols[i << 1];
          continue;
        }
        for (std::uint64_t j = 0; j < (num << 1); ++j) {
          const std::uint32_t rid = mapped.read_from<std::uint32_t>(rowSTART + (pos + j) * sizeof(std::uint32_t));
          if (rid < eqtlinfo->_snpNum) {
            const int sid = snp_to_filtered[rid];
            if (sid >= 0) {
              eqtlinfo->_rowid.push_back(sid);
              eqtlinfo->_val.push_back(mapped.read_from<float>(valSTART + (pos + j) * sizeof(float)));
              ++real_num;
            }
          }
        }
        eqtlinfo->_cols[(i << 1) + 1] = (real_num >> 1) + eqtlinfo->_cols[i << 1];
        eqtlinfo->_cols[(i + 1) << 1] = real_num + eqtlinfo->_cols[i << 1];
      }
      eqtlinfo->_valNum = eqtlinfo->_val.size();

      if (prtscr)
        std::cout << "eQTL summary data of " << eqtlinfo->_include.size()
                  << " Probes to be included from [" + besdfile + "]." << std::endl;
      update_epi(eqtlinfo);
      update_esi(eqtlinfo);
    } else {
      eqtlinfo->_cols.resize(colNum);
      eqtlinfo->_rowid.resize(valNum);
      eqtlinfo->_val.resize(valNum);

      mapped.read_array(eqtlinfo->_cols.data(), read_offset, colNum);
      read_offset += colNum * sizeof(std::uint64_t);
      mapped.read_array(eqtlinfo->_rowid.data(), read_offset, valNum);
      read_offset += valNum * sizeof(std::uint32_t);
      mapped.read_array(eqtlinfo->_val.data(), read_offset, valNum);

      eqtlinfo->_valNum = valNum;
      if (prtscr)
        std::cout << "eQTL summary data of " << eqtlinfo->_probNum << " Probes to be included from [" + besdfile + "]."
                  << std::endl;
    }
    // terminate
  } else {
    std::cout
        << "SMR doesn't support this format. Please use OSCA (http://cnsgenomics.com/software/osca) to transform it "
           "to SMR format."
        << std::endl;
  }
  eqtlinfo->detect_esi_position_order();
}


}  // namespace SMRDATA
