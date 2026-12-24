// ESI and EPI summary metadata readers.

#include "data/summary/epi_esi_reader.hpp"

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
#include "SMR_data.hpp"
#include "infra/string_utils.hpp"
#include "data/summary/text_parse.hpp"

using namespace comm_func;
using namespace string_utils;

namespace smr {

void read_esi_file(eqtlInfo* eqtlinfo, const std::string& esifile, bool prtscr) {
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
void read_esi_file_by_chr(eqtlInfo* eqtlinfo, const std::string& esifile, int snpchr, bool prtscr) {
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
void read_epi_file(eqtlInfo* eqtlinfo, const std::string& epifile, bool prtscr) {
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
}  // namespace smr
