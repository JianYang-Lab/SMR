// ESI and EPI summary metadata readers.

#include "data/summary/epi_esi_reader.hpp"

#include <cstddef>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

#include <fmt/base.h>

#include "infra/comm_func.hpp"
#include "infra/string_utils.hpp"
#include "data/summary/text_parse.hpp"

using namespace comm_func;
using namespace string_utils;

namespace smr {

void read_esi_file(EqtlData* eqtlinfo, const std::string& esifile, bool prtscr) {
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
  // A directory opens for reading but cannot yield a line: do not seek, reserve or read it.
  const bool is_dir = is_directory_stream(esi_fp);
  const std::size_t est_lines = is_dir ? 0 : estimate_lines_from_file(esi_fp, 40);
  eqtlinfo->esi_chr_.reserve(est_lines);
  eqtlinfo->esi_rs_.reserve(est_lines);
  eqtlinfo->esi_gd_.reserve(est_lines);
  eqtlinfo->esi_bp_.reserve(est_lines);
  eqtlinfo->esi_allele1_.reserve(est_lines);
  eqtlinfo->esi_allele2_.reserve(est_lines);
  eqtlinfo->esi_freq_.reserve(est_lines);
  eqtlinfo->esi_include_.reserve(est_lines);
  eqtlinfo->snp_name_map_.reserve(est_lines);

  std::string_view cols[10];
  while (!is_dir && std::fgets(buf, static_cast<int>(MAX_LINE_SIZE), esi_fp)) {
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
    eqtlinfo->esi_chr_.push_back(chr_idx);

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
    eqtlinfo->snp_name_map_.emplace(snp_id, lineNum);
    eqtlinfo->esi_rs_.push_back(std::move(snp_id));
    eqtlinfo->esi_gd_.push_back(parse_int_view(cols[2]));

    if (is_na_view(cols[3])) {
      std::fclose(esi_fp);
      printf("ERROR: SNP BP is 'NA' in row %d.\n", lineNum + 1);
      exit(EXIT_FAILURE);
    }
    eqtlinfo->esi_bp_.push_back(parse_int_view(cols[3]));

    if (is_na_view(cols[4])) {
      if (!warn1) {
        printf("WARNING: at least one allele1 is \"NA\".\n");
        warn1 = true;
      }
    }
    eqtlinfo->esi_allele1_.push_back(to_upper_string(cols[4]));
    if (is_na_view(cols[5])) {
      if (!warn2) {
        printf("WARNING: at lease one allele2 is \"NA\".\n");
        warn2 = true;
      }
    }
    eqtlinfo->esi_allele2_.push_back(to_upper_string(cols[5]));

    if (col_num == 7) {
      if (is_na_view(cols[6])) {
        if (!ptrnullfrq) {
          printf("WARNING: frequency is \"NA\" in one or more rows.\n");
          ptrnullfrq = true;
        }
        eqtlinfo->esi_freq_.push_back(-9);
      } else {
        eqtlinfo->esi_freq_.push_back(static_cast<float>(parse_double_view(cols[6])));
      }
    } else {
      eqtlinfo->esi_freq_.push_back(-9);
    }

    eqtlinfo->esi_include_.push_back(lineNum);
    lineNum++;
  }

  eqtlinfo->snp_num_ = lineNum;
  if (prtscr) std::cout << eqtlinfo->snp_num_ << " SNPs to be included from [" + esifile + "]." << std::endl;
  std::fclose(esi_fp);
}

// read esifile rows which chr field equal param chr
void read_esi_file_by_chr(EqtlData* eqtlinfo, const std::string& esifile, int snpchr, bool prtscr) {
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
      eqtlinfo->esi_chr_.push_back(-9);
      eqtlinfo->esi_rs_.push_back(cols[1]);
      eqtlinfo->esi_gd_.push_back(-9);
      eqtlinfo->esi_bp_.push_back(-9);
      eqtlinfo->esi_allele1_.emplace_back("-9");
      eqtlinfo->esi_allele2_.emplace_back("-9");
      eqtlinfo->esi_freq_.push_back(-9);
      eqtlinfo->esi_include_.push_back(lineNum);
      lineNum++;

      continue;
    }

    int chr_idx;
    if (cols[0] == "X" || cols[0] == "x") chr_idx = 23;
    else if (cols[0] == "Y" || cols[0] == "y") chr_idx = 24;
    else chr_idx = atoi(cols[0].c_str());

    eqtlinfo->esi_chr_.push_back(chr_idx);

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
    eqtlinfo->snp_name_map_.emplace(cols[1], lineNum);
    // add esi name into string vector.
    eqtlinfo->esi_rs_.push_back(cols[1]);
    eqtlinfo->esi_gd_.push_back(atoi(cols[2].c_str()));

    if (is_na(cols[3])) {
      printf("ERROR: SNP BP is \'NA\' in row %d.\n", lineNum + 1);
      exit(EXIT_FAILURE);
    }
    // add esi position infor into int vector.
    eqtlinfo->esi_bp_.push_back(atoi(cols[3].c_str()));

    if (is_na(cols[4]))
      if (!warn1) {
        printf("WARNING: at least one allele1 is \"NA\".\n");
        warn1 = true;
      }
    to_upper(cols[4]);
    eqtlinfo->esi_allele1_.push_back(cols[4]);
    if (is_na(cols[5]))
      if (!warn2) {
        printf("WARNING: at lease one allele2 is \"NA\".\n");
        warn2 = true;
      }
    to_upper(cols[5]);
    eqtlinfo->esi_allele2_.push_back(cols[5]);

    // the seventh column is frequence, and if it is missing, using -9 to indicate.
    if (col_num == 7) {
      if (is_na(cols[6])) {
        if (!ptrnullfrq) {
          printf("WARNING: frequency is \"NA\" in one or more rows.\n");
          ptrnullfrq = true;
        }
        eqtlinfo->esi_freq_.push_back(-9);
      } else {
        eqtlinfo->esi_freq_.push_back(atof(cols[6].c_str()));
      }
    } else {
      eqtlinfo->esi_freq_.push_back(-9);
    }

    eqtlinfo->esi_include_.push_back(lineNum);
    lineNum++;
    chrSnpNum++;
  }
  // esi file reading loop is ended here.

  eqtlinfo->snp_num_ = lineNum;
  if (prtscr) std::cout << chrSnpNum << " SNPs to be included from [" + esifile + "]." << std::endl;
  esi.close();
}

/*
    Read epi file which is part of beqtl summary file.
    and store the content into EqtlData structure.
 */
void read_epi_file(EqtlData* eqtlinfo, const std::string& epifile, bool prtscr) {
  FILE* epi_fp = std::fopen(epifile.c_str(), "r");
  if (!epi_fp) throw std::runtime_error("ERROR: can not open the file [" + epifile + "] to read.");
  std::vector<char> io_buf(1 << 20);
  std::setvbuf(epi_fp, io_buf.data(), _IOFBF, io_buf.size());
  if (prtscr) std::cout << "Reading eQTL probe information from [" + epifile + "]." << std::endl;

  eqtlinfo->reset_epi();

  std::vector<char> line_buf(MAX_LINE_SIZE);
  char* buf = line_buf.data();
  int rowNum = 0;
  // A directory opens for reading but cannot yield a line: do not seek, reserve or read it.
  const bool is_dir = is_directory_stream(epi_fp);
  const std::size_t est_lines = is_dir ? 0 : estimate_lines_from_file(epi_fp, 40);
  eqtlinfo->epi_chr_.reserve(est_lines);
  eqtlinfo->epi_prb_id_.reserve(est_lines);
  eqtlinfo->epi_gd_.reserve(est_lines);
  eqtlinfo->epi_bp_.reserve(est_lines);
  eqtlinfo->epi_gene_.reserve(est_lines);
  eqtlinfo->epi_orien_.reserve(est_lines);
  eqtlinfo->include_.reserve(est_lines);
  eqtlinfo->probe_name_map_.reserve(est_lines);

  std::string_view cols[10];
  while (!is_dir && std::fgets(buf, static_cast<int>(MAX_LINE_SIZE), epi_fp)) {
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

    int probe_idx = static_cast<int>(eqtlinfo->epi_prb_id_.size());
    eqtlinfo->epi_chr_.push_back(chr_idx);
    eqtlinfo->include_.push_back(probe_idx);

    std::string probe_id(cols[1]);
    if (eqtlinfo->probe_name_map_.find(probe_id) != eqtlinfo->probe_name_map_.end()) {
      std::cout << "Warning: Duplicated probe ID \"" + probe_id + "\" ";
      probe_id = probe_id + "_" + std::to_string(rowNum);
      std::cout << "has been changed to \"" + probe_id + "\".\n";
    }
    eqtlinfo->probe_name_map_.emplace(probe_id, probe_idx);
    eqtlinfo->epi_prb_id_.push_back(std::move(probe_id));

    eqtlinfo->epi_gd_.push_back(parse_int_view(cols[2]));

    if (is_na_view(cols[3]) || cols[3] == "0") {
      std::fclose(epi_fp);
      printf("ERROR: probe BP is \"NA\" in row %d.\n", rowNum);
      exit(EXIT_FAILURE);
    }
    eqtlinfo->epi_bp_.push_back(parse_int_view(cols[3]));

    eqtlinfo->epi_gene_.emplace_back(cols[4]);
    eqtlinfo->epi_orien_.push_back(cols[5][0]);
  }
  eqtlinfo->prob_num_ = eqtlinfo->include_.size();

  if (prtscr) std::cout << eqtlinfo->prob_num_ << " Probes to be included from [" + epifile + "]." << std::endl;
  std::fclose(epi_fp);
}
}  // namespace smr
