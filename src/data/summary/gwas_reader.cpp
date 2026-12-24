// GWAS summary text reader.

#include "data/summary/gwas_reader.hpp"

#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <iostream>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

#include <fmt/base.h>

#include "infra/comm_func.hpp"
#include "SMR_data.hpp"
#include "data/summary/text_parse.hpp"

using namespace comm_func;
using namespace string_utils;

namespace smr {

void read_gwas_data(GwasData* gdata, char* gwasFileName, bool enableGwasComments) {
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
  gdata->snp_name_.reserve(est_lines);
  gdata->allele_1_.reserve(est_lines);
  gdata->allele_2_.reserve(est_lines);
  gdata->freq_.reserve(est_lines);
  gdata->byz_.reserve(est_lines);
  gdata->seyz_.reserve(est_lines);
  gdata->pvalue_.reserve(est_lines);
  gdata->spl_size_.reserve(est_lines);
  gdata->include_.reserve(est_lines);
  gdata->snp_name_map_.reserve(est_lines);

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
    gdata->snp_name_map_.emplace(snp_id, lineNumNoComments);
    gdata->snp_name_.push_back(std::move(snp_id));
    if (is_na_view(cols[1])) {
      std::fclose(gwas_fp);
      printf("ERROR: allele1 is 'NA' in row %d.\n", lineNumWithComments + 2);
      exit(EXIT_FAILURE);
    }
    gdata->allele_1_.push_back(to_upper_string(cols[1]));

    if (is_na_view(cols[2])) {
      std::fclose(gwas_fp);
      printf("ERROR: allele2 is 'NA' in row %d.\n", lineNumWithComments + 2);
      exit(EXIT_FAILURE);
    }
    gdata->allele_2_.push_back(to_upper_string(cols[2]));

    if (is_na_view(cols[3])) {
      if (!warnnullfreq) {
        warnnullfreq = true;
        printf("WARNING: frequency is 'NA' in one or more rows.\n");
      }
      gdata->freq_.push_back(-9);

    } else {
      gdata->freq_.push_back(parse_double_view(cols[3]));
    }

    if (is_na_view(cols[4])) {
      printf("WARNING: effect size is 'NA' in row %d.\n", lineNumWithComments + 2);
      gdata->byz_.push_back(0);
    } else {
      gdata->byz_.push_back(parse_double_view(cols[4]));
    }
    if (is_na_view(cols[5])) {
      printf("WARNING: standard error is 'NA' in row %d.\n", lineNumWithComments + 2);
      gdata->seyz_.push_back(-9);
    } else {
      gdata->seyz_.push_back(parse_double_view(cols[5]));
    }

    gdata->pvalue_.push_back(parse_double_view(cols[6]));
    gdata->spl_size_.push_back(parse_int_view(cols[7]));
    gdata->include_.push_back(lineNumNoComments);
    lineNumNoComments++;
    lineNumWithComments++;
  }
  gdata->snp_num_ = gdata->include_.size();
  fmt::print("GWAS summary data of {} SNPs to be included from [{}].\n", gdata->snp_num_, gwasFileName);
  std::fclose(gwas_fp);
}
}  // namespace smr
