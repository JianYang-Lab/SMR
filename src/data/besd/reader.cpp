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

#include "data/besd/reader.h"
#include "data/besd/import.h"
#include "data/besd/transform.h"
#include "data/summary/epi_esi_reader.hpp"
#include "infra/comm_func.hpp"
#include "SMR_data.hpp"
#include "infra/distributions.hpp"
#include "infra/string_utils.hpp"
#include "error_codes.hpp"

using namespace comm_func;
using namespace distributions;
using namespace string_utils;

namespace smr {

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

void update_epi(EqtlData* eqtlinfo) {
  eqtlinfo->prob_num_ = eqtlinfo->include_.size();

  std::vector<int> chr_buf, gd_buf, bp_buf, start, end;
  std::vector<std::string> prbID_buf, gene_buf;
  std::vector<char> orien_buf;

  // Reserve capacity to avoid reallocations
  size_t n_include = eqtlinfo->include_.size();
  chr_buf.reserve(n_include);
  gd_buf.reserve(n_include);
  bp_buf.reserve(n_include);
  prbID_buf.reserve(n_include);
  gene_buf.reserve(n_include);
  orien_buf.reserve(n_include);
  if (!eqtlinfo->epi_start_.empty()) start.reserve(n_include);
  if (!eqtlinfo->epi_end_.empty()) end.reserve(n_include);

  for (size_t i = 0; i < n_include; i++) {
    chr_buf.push_back(eqtlinfo->epi_chr_[eqtlinfo->include_[i]]);
    gd_buf.push_back(eqtlinfo->epi_gd_[eqtlinfo->include_[i]]);
    bp_buf.push_back(eqtlinfo->epi_bp_[eqtlinfo->include_[i]]);
    prbID_buf.push_back(eqtlinfo->epi_prb_id_[eqtlinfo->include_[i]]);
    gene_buf.push_back(eqtlinfo->epi_gene_[eqtlinfo->include_[i]]);
    orien_buf.push_back(eqtlinfo->epi_orien_[eqtlinfo->include_[i]]);
    if (!eqtlinfo->epi_start_.empty()) start.push_back(eqtlinfo->epi_start_[eqtlinfo->include_[i]]);
    if (!eqtlinfo->epi_end_.empty()) end.push_back(eqtlinfo->epi_end_[eqtlinfo->include_[i]]);
  }
  eqtlinfo->epi_chr_.clear();
  eqtlinfo->epi_gd_.clear();
  eqtlinfo->epi_bp_.clear();
  eqtlinfo->epi_prb_id_.clear();
  eqtlinfo->epi_gene_.clear();
  eqtlinfo->epi_orien_.clear();
  eqtlinfo->epi_start_.clear();
  eqtlinfo->epi_end_.clear();
  eqtlinfo->epi_chr_.swap(chr_buf);
  eqtlinfo->epi_gd_.swap(gd_buf);
  eqtlinfo->epi_bp_.swap(bp_buf);
  eqtlinfo->epi_prb_id_.swap(prbID_buf);
  eqtlinfo->epi_gene_.swap(gene_buf);
  eqtlinfo->epi_orien_.swap(orien_buf);
  eqtlinfo->epi_start_.swap(start);
  eqtlinfo->epi_end_.swap(end);

  eqtlinfo->include_.clear();
  eqtlinfo->probe_name_map_.clear();
  for (int i = 0; i < eqtlinfo->prob_num_; i++) {
    eqtlinfo->include_.push_back(i);
    eqtlinfo->probe_name_map_.emplace(eqtlinfo->epi_prb_id_[i], i);
  }
}

void update_esi(EqtlData* eqtlinfo) {
  eqtlinfo->esi_position_sorted_ = false;
  eqtlinfo->snp_num_ = eqtlinfo->esi_include_.size();

  std::vector<int> chr_buf, gd_buf, bp_buf;
  std::vector<std::string> rs_buf;
  std::vector<std::string> allele1_buf, allele2_buf;
  std::vector<float> freq_buf;

  // Reserve capacity to avoid reallocations
  size_t n_snp = eqtlinfo->snp_num_;
  chr_buf.reserve(n_snp);
  gd_buf.reserve(n_snp);
  bp_buf.reserve(n_snp);
  rs_buf.reserve(n_snp);
  allele1_buf.reserve(n_snp);
  allele2_buf.reserve(n_snp);
  freq_buf.reserve(n_snp);

  for (size_t i = 0; i < n_snp; i++) {
    chr_buf.push_back(eqtlinfo->esi_chr_[eqtlinfo->esi_include_[i]]);
    gd_buf.push_back(eqtlinfo->esi_gd_[eqtlinfo->esi_include_[i]]);
    bp_buf.push_back(eqtlinfo->esi_bp_[eqtlinfo->esi_include_[i]]);
    rs_buf.push_back(eqtlinfo->esi_rs_[eqtlinfo->esi_include_[i]]);
    allele1_buf.push_back(eqtlinfo->esi_allele1_[eqtlinfo->esi_include_[i]]);
    allele2_buf.push_back(eqtlinfo->esi_allele2_[eqtlinfo->esi_include_[i]]);
    freq_buf.push_back(eqtlinfo->esi_freq_[eqtlinfo->esi_include_[i]]);
  }
  eqtlinfo->esi_chr_.clear();
  eqtlinfo->esi_gd_.clear();
  eqtlinfo->esi_bp_.clear();
  eqtlinfo->esi_rs_.clear();
  eqtlinfo->esi_allele1_.clear();
  eqtlinfo->esi_allele2_.clear();
  eqtlinfo->esi_freq_.clear();
  eqtlinfo->esi_chr_.swap(chr_buf);
  eqtlinfo->esi_gd_.swap(gd_buf);
  eqtlinfo->esi_bp_.swap(bp_buf);
  eqtlinfo->esi_rs_.swap(rs_buf);
  eqtlinfo->esi_allele1_.swap(allele1_buf);
  eqtlinfo->esi_allele2_.swap(allele2_buf);
  eqtlinfo->esi_freq_.swap(freq_buf);

  eqtlinfo->esi_include_.clear();
  eqtlinfo->snp_name_map_.clear();
  for (int i = 0; i < eqtlinfo->snp_num_; i++) {
    eqtlinfo->esi_include_.push_back(i);
    eqtlinfo->snp_name_map_.emplace(eqtlinfo->esi_rs_[i], i);
  }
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

void read_besd_file(EqtlData* eqtlinfo, const std::string& besdfile, bool prtscr) {
  if (eqtlinfo->include_.empty()) throw std::runtime_error("Error: No probe is retained for analysis.");
  if (eqtlinfo->esi_include_.empty()) throw std::runtime_error("Error: No SNP is retained for analysis.");
  bool sorted = std::is_sorted(eqtlinfo->esi_include_.begin(), eqtlinfo->esi_include_.end()) &&
                std::is_sorted(eqtlinfo->include_.begin(), eqtlinfo->include_.end());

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
    eqtlinfo->bxz_.clear();
    eqtlinfo->sexz_.clear();

    std::uint64_t colNum = (eqtlinfo->prob_num_ << 1) + 1;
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

    if (eqtlinfo->include_.size() < eqtlinfo->prob_num_ || eqtlinfo->esi_include_.size() < eqtlinfo->snp_num_ ||
        !sorted) {
      eqtlinfo->cols_.resize((eqtlinfo->include_.size() << 1) + 1);
      eqtlinfo->cols_[0] = *ptr;
      std::uint32_t* row_ptr;
      row_ptr = ptr + colNum;
      float* val_ptr;
      val_ptr = reinterpret_cast<float*>(row_ptr + valNum);

      std::map<int, int> _incld_id_map;
      long size = 0;
      for (int i = 0; i < eqtlinfo->esi_include_.size(); i++) {
        _incld_id_map.insert(std::pair<int, int>(eqtlinfo->esi_include_[i], i));
        if (size == _incld_id_map.size())
          throw std::runtime_error("Error: Duplicated SNP IDs found: \"" +
                                   eqtlinfo->esi_rs_[eqtlinfo->esi_include_[i]] + "\".");
        size = _incld_id_map.size();
      }

      for (int i = 0; i < eqtlinfo->include_.size(); i++) {
        std::uint32_t pid = eqtlinfo->include_[i];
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

            eqtlinfo->rowid_.push_back(sid);
            eqtlinfo->val_.push_back(*(val_ptr + pos + j));
            real_num++;
          }
        }
        eqtlinfo->cols_[(i << 1) + 1] = (real_num >> 1) + eqtlinfo->cols_[i << 1];
        eqtlinfo->cols_[(i + 1) << 1] = real_num + eqtlinfo->cols_[i << 1];
      }
      eqtlinfo->val_num_ = eqtlinfo->val_.size();
      if (prtscr)
        std::cout << "eQTL summary data of " << eqtlinfo->include_.size() << " Probes and "
                  << eqtlinfo->esi_include_.size() << " SNPs to be included from [" + besdfile + "]." << std::endl;
      if (eqtlinfo->include_.size() < eqtlinfo->prob_num_) update_epi(eqtlinfo);
      if (eqtlinfo->esi_include_.size() < eqtlinfo->snp_num_) update_esi(eqtlinfo);
    } else {
      eqtlinfo->cols_.resize(colNum);
      eqtlinfo->rowid_.resize(valNum);
      eqtlinfo->val_.resize(valNum);

      for (std::uint64_t i = 0; i < colNum; i++) eqtlinfo->cols_[i] = *ptr++;
      for (std::uint64_t i = 0; i < valNum; i++) eqtlinfo->rowid_[i] = *ptr++;
      auto* val_ptr = reinterpret_cast<float*>(ptr);
      for (std::uint64_t i = 0; i < valNum; i++) eqtlinfo->val_[i] = *val_ptr++;
      eqtlinfo->val_num_ = valNum;
      if (prtscr)
        std::cout << "eQTL summary-level statistics of " << eqtlinfo->prob_num_ << " Probes and " << eqtlinfo->snp_num_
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
      if (*tmp++ != eqtlinfo->snp_num_) {
        printf("ERROR: The SNPs in your .esi file are not in consistency with the one in .besd file %s.\n",
               besdfile.c_str());
        exit(EXIT_FAILURE);
      }
      if (*tmp++ != eqtlinfo->prob_num_) {
        printf("ERROR: The probes in your .epi file are not in consistency with the one in .besd file %s.\n",
               besdfile.c_str());
        exit(EXIT_FAILURE);
      }
      delete[] indicators;
    }

    int infoLen = sizeof(std::uint32_t);
    if (gflag == DENSE_FILE_TYPE_3) infoLen = RESERVEDUNITS * sizeof(int);
    eqtlinfo->cols_.clear();
    eqtlinfo->rowid_.clear();
    eqtlinfo->val_.clear();
    eqtlinfo->val_num_ = 0;
    std::uint64_t memsize2use = eqtlinfo->include_.size() * eqtlinfo->esi_include_.size() * 2 * sizeof(float);
    if (memsize2use > 0x200000000)
      printf("WARNING: %zu GB should be allocated for your besd file.\n", memsize2use >> 30);
    eqtlinfo->bxz_.resize(eqtlinfo->include_.size());
    eqtlinfo->sexz_.resize(eqtlinfo->include_.size());
    for (unsigned int i = 0; i < eqtlinfo->include_.size(); i++) {
      eqtlinfo->bxz_[i].resize(eqtlinfo->esi_include_.size());
      eqtlinfo->sexz_[i].resize(eqtlinfo->esi_include_.size());
    }
    char* buffer;
    buffer = static_cast<char*>(malloc(sizeof(char) * eqtlinfo->snp_num_ << 3));
    if (buffer == nullptr) {
      fputs("Memory error", stderr);
      exit(1);
    }
    float* ft;
    float* se_ptr;
    if (eqtlinfo->include_.size() < eqtlinfo->prob_num_ || eqtlinfo->esi_include_.size() < eqtlinfo->snp_num_ ||
        !sorted)  // means with the parameter --extract-probe. This also can read all the probes, but currently I don't
                  // think it is good for too many I/Os.
    {
      for (int i = 0; i < eqtlinfo->include_.size(); i++) {
        unsigned long pid = eqtlinfo->include_[i];
        besd.seekg(((pid * eqtlinfo->snp_num_) << 3) + infoLen);
        memset(buffer, 0, sizeof(char) * eqtlinfo->snp_num_ << 3);
        besd.read(buffer, eqtlinfo->snp_num_ << 3);
        ft = reinterpret_cast<float*>(buffer);
        for (int j = 0; j < eqtlinfo->esi_include_.size(); j++)
          eqtlinfo->bxz_[i][j] = *(ft + eqtlinfo->esi_include_[j]);
        se_ptr = ft + eqtlinfo->snp_num_;
        for (int j = 0; j < eqtlinfo->esi_include_.size(); j++)
          eqtlinfo->sexz_[i][j] = *(se_ptr + eqtlinfo->esi_include_[j]);
      }
      if (prtscr)
        std::cout << "eQTL summary-level statistics of " << eqtlinfo->include_.size() << " Probes and "
                  << eqtlinfo->esi_include_.size() << " SNPs to be included from [" + besdfile + "]." << std::endl;
      update_epi(eqtlinfo);
      update_esi(eqtlinfo);
    } else {
      // Read beta and SE directly into their destination rows. This avoids a
      // fixed 1 GiB staging allocation and handles payloads larger than a chunk.
      const std::streamsize perbeta = static_cast<std::streamsize>(eqtlinfo->snp_num_ * sizeof(float));
      double disp = 0;
      for (std::uint64_t probcount = 0; probcount < eqtlinfo->prob_num_; ++probcount) {
        besd.read(reinterpret_cast<char*>(eqtlinfo->bxz_[probcount].data()), perbeta);
        besd.read(reinterpret_cast<char*>(eqtlinfo->sexz_[probcount].data()), perbeta);
        if (!besd) {
          fprintf(stderr, "ERROR: failed to read complete dense BESD data from %s.\n", besdfile.c_str());
          exit(EXIT_FAILURE);
        }
        progress(static_cast<int>(probcount + 1), disp, static_cast<int>(eqtlinfo->prob_num_));
      }
      if (prtscr)
        std::cout << "\neQTL summary data of " << eqtlinfo->prob_num_ << " Probes and " << eqtlinfo->snp_num_
                  << " SNPs to be included from [" + besdfile + "]." << std::endl;
    }
    free(buffer);
  }

  else if (gflag == 0x3f800000) {
    std::cout << "This is an old file format. Please use --make-besd to update the file format." << std::endl;
    // clear datastruct for dense befor read sparse
    eqtlinfo->bxz_.clear();
    eqtlinfo->sexz_.clear();

    std::uint64_t colNum = eqtlinfo->prob_num_ << 1;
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

    if (eqtlinfo->include_.size() < eqtlinfo->prob_num_ || eqtlinfo->esi_include_.size() < eqtlinfo->snp_num_ ||
        !sorted) {
      eqtlinfo->cols_.resize((eqtlinfo->include_.size() << 1) + 1);
      eqtlinfo->cols_[0] = static_cast<std::uint32_t>(*ptr);
      float* row_ptr;
      row_ptr = ptr + colNum + 1;
      float* val_ptr;
      val_ptr = row_ptr + valNum;

      std::map<int, int> _incld_id_map;
      long size = 0;
      for (int i = 0; i < eqtlinfo->esi_include_.size(); i++) {
        _incld_id_map.insert(std::pair<int, int>(eqtlinfo->esi_include_[i], i));
        if (size == _incld_id_map.size())
          throw std::runtime_error("Error: Duplicated SNP IDs found: \"" +
                                   eqtlinfo->esi_rs_[eqtlinfo->esi_include_[i]] + "\".");
        size = _incld_id_map.size();
      }

      for (int i = 0; i < eqtlinfo->include_.size(); i++) {
        unsigned long pid = eqtlinfo->include_[i];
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
            eqtlinfo->rowid_.push_back(sid);
            eqtlinfo->val_.push_back(*(val_ptr + pos + j));
            real_num++;
          }
        }
        eqtlinfo->cols_[(i << 1) + 1] = (real_num >> 1) + eqtlinfo->cols_[i << 1];
        eqtlinfo->cols_[(i + 1) << 1] = real_num + eqtlinfo->cols_[i << 1];
      }
      eqtlinfo->val_num_ = eqtlinfo->val_.size();
      if (prtscr)
        std::cout << "eQTL summary data of " << eqtlinfo->include_.size() << " Probes and "
                  << eqtlinfo->esi_include_.size() << " SNPs to be included from [" + besdfile + "]." << std::endl;
      update_epi(eqtlinfo);
      update_esi(eqtlinfo);
    } else {
      eqtlinfo->cols_.resize(colNum + 1);
      eqtlinfo->rowid_.resize(valNum);
      eqtlinfo->val_.resize(valNum);
      for (int i = 0; i <= colNum; i++) eqtlinfo->cols_[i] = static_cast<std::uint32_t>(*ptr++);
      for (std::uint64_t i = 0; i < valNum; i++) eqtlinfo->rowid_[i] = static_cast<std::uint32_t>(*ptr++);
      for (std::uint64_t i = 0; i < valNum; i++) eqtlinfo->val_[i] = *ptr++;
      eqtlinfo->val_num_ = valNum;
      if (prtscr)
        std::cout << "eQTL summary data of " << eqtlinfo->prob_num_ << " Probes and " << eqtlinfo->snp_num_
                  << " SNPs to be included from [" + besdfile + "]." << std::endl;
    }
    // terminate
    free(buffer);
  }

  else if (gflag == SPARSE_FILE_TYPE_3F || gflag == SPARSE_FILE_TYPE_3) {
    // clear datastruct for dense befor read sparse
    eqtlinfo->bxz_.clear();
    eqtlinfo->sexz_.clear();
    char* buffer;
    std::uint64_t colNum = (eqtlinfo->prob_num_ << 1) + 1;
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
      if (*tmp++ != eqtlinfo->snp_num_) {
        printf("ERROR: The SNPs in your .esi file are not in consistency with the one in .besd file %s.\n",
               besdfile.c_str());
        exit(EXIT_FAILURE);
      }
      if (*tmp++ != eqtlinfo->prob_num_) {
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

    if (eqtlinfo->include_.size() < eqtlinfo->prob_num_ || eqtlinfo->esi_include_.size() < eqtlinfo->snp_num_ ||
        !sorted) {
      std::uint64_t colsize = colNum * sizeof(std::uint64_t);
      buffer = static_cast<char*>(malloc(sizeof(char) * (colsize)));
      if (buffer == nullptr) {
        fputs("Memory error when reading sparse BESD file.", stderr);
        exit(1);
      }
      besd.read(buffer, colsize);

      auto* ptr = reinterpret_cast<std::uint64_t*>(buffer);

      eqtlinfo->cols_.resize((eqtlinfo->include_.size() << 1) + 1);
      eqtlinfo->cols_[0] = *ptr;

      // Dense O(1) lookup from raw SNP index -> filtered index in _esi_include
      std::vector<int> snp_to_filtered(eqtlinfo->snp_num_, -1);
      for (std::size_t i = 0; i < eqtlinfo->esi_include_.size(); ++i) {
        const int raw_snp = eqtlinfo->esi_include_[i];
        if (snp_to_filtered[raw_snp] != -1) {
          throw std::runtime_error("Error: Duplicated SNP IDs found: \"" + eqtlinfo->esi_rs_[raw_snp] + "\".");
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
      for (std::size_t i = 0; i < eqtlinfo->include_.size(); ++i) {
        std::uint32_t pid = eqtlinfo->include_[i];
        std::uint64_t pos = *(ptr + (pid << 1));       // BETA START
        std::uint64_t pos1 = *(ptr + (pid << 1) + 1);  // SE START
        std::uint64_t num = pos1 - pos;

        std::uint64_t real_num = 0;
        if (num == 0) {
          eqtlinfo->cols_[(i << 1) + 1] = eqtlinfo->cols_[i << 1];
          eqtlinfo->cols_[(i + 1) << 1] = eqtlinfo->cols_[i << 1];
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
          if (rid < eqtlinfo->snp_num_) {
            const int sid = snp_to_filtered[rid];
            if (sid >= 0) {
              eqtlinfo->rowid_.push_back(sid);
              eqtlinfo->val_.push_back(val_buf[j]);
              ++real_num;
            }
          }
        }
        eqtlinfo->cols_[(i << 1) + 1] = (real_num >> 1) + eqtlinfo->cols_[i << 1];
        eqtlinfo->cols_[(i + 1) << 1] = real_num + eqtlinfo->cols_[i << 1];
      }
      eqtlinfo->val_num_ = eqtlinfo->val_.size();

      if (prtscr)
        std::cout << "eQTL summary data of " << eqtlinfo->include_.size()
                  << " Probes to be included from [" + besdfile + "]." << std::endl;
      update_epi(eqtlinfo);
      update_esi(eqtlinfo);
      free(buffer);
    } else {
      eqtlinfo->cols_.resize(colNum);
      eqtlinfo->rowid_.resize(valNum);
      eqtlinfo->val_.resize(valNum);

      const std::uint64_t expected_payload =
          colNum * sizeof(std::uint64_t) + valNum * sizeof(std::uint32_t) + valNum * sizeof(float);
      const std::uint64_t header_bytes =
          (gflag == SPARSE_FILE_TYPE_3F) ? (sizeof(std::uint32_t) + sizeof(std::uint64_t))
                                         : (RESERVEDUNITS * sizeof(int) + sizeof(std::uint64_t));
      std::uint64_t total_read = 0;
      if (colNum > 0) {
        besd.read(reinterpret_cast<char*>(eqtlinfo->cols_.data()),
                  static_cast<std::streamsize>(colNum * sizeof(std::uint64_t)));
        total_read += static_cast<std::uint64_t>(besd.gcount());
      }
      if (valNum > 0) {
        besd.read(reinterpret_cast<char*>(eqtlinfo->rowid_.data()),
                  static_cast<std::streamsize>(valNum * sizeof(std::uint32_t)));
        total_read += static_cast<std::uint64_t>(besd.gcount());
        besd.read(reinterpret_cast<char*>(eqtlinfo->val_.data()),
                  static_cast<std::streamsize>(valNum * sizeof(float)));
        total_read += static_cast<std::uint64_t>(besd.gcount());
      }
      if (total_read != expected_payload || total_read + header_bytes != lSize) {
        printf("ERROR: reading file %s error.\n", besdfile.c_str());
        exit(EXIT_FAILURE);
      }

      eqtlinfo->val_num_ = valNum;
      if (prtscr)
        std::cout << "eQTL summary data of " << eqtlinfo->prob_num_ << " Probes to be included from [" + besdfile + "]."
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

void filter_probe_null(EqtlData* eqtlinfo) {
  std::vector<std::string> nullprobes;
  nullprobes.reserve(eqtlinfo->prob_num_);
  std::cout << "\nfiltering out the probes with no value..." << std::endl;
  if (eqtlinfo->val_num_ == 0) {
    eqtlinfo->include_.clear();
    eqtlinfo->include_.reserve(eqtlinfo->prob_num_);
    for (int i = 0; i < eqtlinfo->prob_num_; i++) {
      bool NA_flag = true;
      for (int j = 0; j < eqtlinfo->snp_num_; j++) {
        if (fabs(eqtlinfo->sexz_[i][j] + 9) > 1e-6) {
          NA_flag = false;
          break;
        }
      }
      if (!NA_flag) eqtlinfo->include_.push_back(i);
      else nullprobes.push_back(eqtlinfo->epi_prb_id_[i]);
    }
  } else {
    eqtlinfo->include_.clear();
    eqtlinfo->include_.reserve(eqtlinfo->prob_num_);
    for (int i = 0; i < eqtlinfo->prob_num_; i++) {
      if (eqtlinfo->cols_[(i << 1) + 1] > eqtlinfo->cols_[i << 1]) eqtlinfo->include_.push_back(i);
      else nullprobes.push_back(eqtlinfo->epi_prb_id_[i]);
    }
  }
  eqtlinfo->probe_name_map_.clear();
  for (int i = 0, n = eqtlinfo->include_.size(); i < n; i++) {
    eqtlinfo->probe_name_map_.emplace(eqtlinfo->epi_prb_id_[eqtlinfo->include_[i]], eqtlinfo->include_[i]);
  }
  if (!nullprobes.empty()) {
    std::string fname = "chr" + atos(eqtlinfo->esi_chr_[0]) + ".nullprobes.log";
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

  std::cout << eqtlinfo->include_.size() << " probes to be included." << std::endl;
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
  EqtlData eqtlinfo;

  std::cout << std::endl << "Reading eQTL summary data..." << std::endl;
  if (eqtlFileName != nullptr) {
    read_epi_file(&eqtlinfo, std::string(eqtlFileName) + ".epi");
    epi_man(&eqtlinfo, problstName, genelistName, chr, prbchr, prbname, fromprbname, toprbname, prbWind, fromprbkb,
            toprbkb, prbwindFlag, genename);
    if (problst2exclde != nullptr) exclude_prob(&eqtlinfo, problst2exclde);

    read_esi_file(&eqtlinfo, std::string(eqtlFileName) + ".esi");
    esi_man(&eqtlinfo, snplstName, chr, snpchr, snprs, fromsnprs, tosnprs, snpWind, fromsnpkb, tosnpkb, snpwindFlag,
            cis_flag, cis_itvl, prbname);
    if (snplst2exclde != nullptr) exclude_eqtl_snp(&eqtlinfo, snplst2exclde);

    read_besd_file(&eqtlinfo, std::string(eqtlFileName) + ".besd");
    if (eqtlinfo.rowid_.empty() && eqtlinfo.bxz_.empty()) {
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
  for (int i = 0; i < eqtlinfo.esi_include_.size(); i++) {
    smr << eqtlinfo.esi_chr_[eqtlinfo.esi_include_[i]] << '\t' << eqtlinfo.esi_rs_[eqtlinfo.esi_include_[i]] << '\t'
        << eqtlinfo.esi_gd_[eqtlinfo.esi_include_[i]] << '\t' << eqtlinfo.esi_bp_[eqtlinfo.esi_include_[i]] << '\t'
        << eqtlinfo.esi_allele1_[eqtlinfo.esi_include_[i]] << '\t' << eqtlinfo.esi_allele2_[eqtlinfo.esi_include_[i]]
        << '\t' << eqtlinfo.esi_freq_[eqtlinfo.esi_include_[i]] << '\n';
  }
  smr.close();
  std::cout << eqtlinfo.esi_include_.size() << " SNPs have been saved in the file [" + esdfile + "]." << std::endl;

  esdfile = std::string(outFileName) + ".epi";
  smr.open(esdfile.c_str());
  if (!smr) throw std::runtime_error("Error: can not open the EPI file " + esdfile + " to save!");
  for (int i = 0; i < eqtlinfo.include_.size(); i++) {
    smr << eqtlinfo.epi_chr_[eqtlinfo.include_[i]] << '\t' << eqtlinfo.epi_prb_id_[eqtlinfo.include_[i]] << '\t'
        << eqtlinfo.epi_gd_[eqtlinfo.include_[i]] << '\t' << eqtlinfo.epi_bp_[eqtlinfo.include_[i]] << '\t'
        << eqtlinfo.epi_gene_[eqtlinfo.include_[i]] << '\t' << eqtlinfo.epi_orien_[eqtlinfo.include_[i]] << '\n';
  }
  smr.close();
  std::cout << eqtlinfo.include_.size() << " probes have been saved in the file [" + esdfile + "]." << std::endl;

  esdfile = std::string(outFileName) + ".besd";
  FILE* smr1;
  smr1 = fopen(esdfile.c_str(), "wb");
  if (!smr1) throw std::runtime_error("Error: can not open the BESD file " + esdfile + " to save!");
  if (eqtlinfo.val_num_ == 0) {
    std::vector<int> ten_ints(RESERVEDUNITS);
    ten_ints[0] = DENSE_FILE_TYPE_3;
    if (addn != -9) {
      printf("Adding the sample size  %d to the file %s.\n", addn, esdfile.c_str());
      ten_ints[1] = addn;
    } else {
      ten_ints[1] = -9;
    }
    ten_ints[2] = static_cast<int>(eqtlinfo.esi_include_.size());
    ten_ints[3] = static_cast<int>(eqtlinfo.include_.size());
    for (int i = 4; i < RESERVEDUNITS; i++) ten_ints[i] = -9;
    fwrite(&ten_ints[0], sizeof(int), RESERVEDUNITS, smr1);

    std::uint64_t bsize = (eqtlinfo.include_.size() * eqtlinfo.snp_num_ << 1);
    auto* buffer = static_cast<float*>(malloc(sizeof(float) * bsize));
    memset(buffer, 0, sizeof(float) * bsize);
    float* ptr = buffer;
    std::uint64_t pro_num = eqtlinfo.include_.size();
    std::uint64_t snp_num = eqtlinfo.snp_num_;
    for (int i = 0; i < pro_num; i++) {
      memcpy(ptr + (i << 1) * snp_num, &eqtlinfo.bxz_[eqtlinfo.include_[i]][0], sizeof(float) * snp_num);
      memcpy(ptr + ((i << 1) + 1) * snp_num, &eqtlinfo.sexz_[eqtlinfo.include_[i]][0], sizeof(float) * snp_num);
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
    ten_ints[2] = static_cast<int>(eqtlinfo.esi_include_.size());
    ten_ints[3] = static_cast<int>(eqtlinfo.include_.size());
    for (int i = 4; i < RESERVEDUNITS; i++) ten_ints[i] = -9;
    fwrite(&ten_ints[0], sizeof(int), RESERVEDUNITS, smr1);

    std::uint64_t colSize = sizeof(std::uint64_t) * ((eqtlinfo.include_.size() << 1) + 1);
    std::uint64_t rowSize = sizeof(std::uint32_t) * eqtlinfo.val_num_;
    std::uint64_t valSize = sizeof(float) * eqtlinfo.val_num_;
    std::uint64_t valNum = eqtlinfo.val_num_;
    std::uint64_t bufsize = sizeof(std::uint64_t) + colSize + rowSize + valSize;

    auto* buffer = static_cast<char*>(malloc(sizeof(char) * bufsize));
    memset(buffer, 0, sizeof(char) * bufsize);
    char* wptr = buffer;
    memcpy(wptr, &valNum, sizeof(std::uint64_t));
    wptr += sizeof(std::uint64_t);
    auto* uptr = reinterpret_cast<std::uint64_t*>(wptr);
    *uptr++ = 0;
    for (int i = 0; i < eqtlinfo.include_.size(); i++) {
      *uptr++ = eqtlinfo.cols_[(eqtlinfo.include_[i] << 1) + 1];
      *uptr++ = eqtlinfo.cols_[(eqtlinfo.include_[i] + 1) << 1];
    }
    wptr += colSize;
    memcpy(wptr, &eqtlinfo.rowid_[0], rowSize);
    wptr += rowSize;
    memcpy(wptr, &eqtlinfo.val_[0], valSize);
    fwrite(buffer, sizeof(char), bufsize, smr1);
    free(buffer);
  }
  fclose(smr1);

  std::cout << "Effect sizes (beta) and SEfor " << eqtlinfo.include_.size() << " Probes and " << eqtlinfo.snp_num_
            << " SNPs have been saved in the binary file [" + esdfile + "]." << std::endl;
}

// sort in ascend order
int comp(const void* a, const void* b) {
  if ((*reinterpret_cast<const probeinfolst*>(a)).probechr_ != (*reinterpret_cast<const probeinfolst*>(b)).probechr_)
    return ((*reinterpret_cast<const probeinfolst*>(a)).probechr_ > (*reinterpret_cast<const probeinfolst*>(b)).probechr_)
               ? 1
               : -1;
  if ((*reinterpret_cast<const probeinfolst*>(a)).bp_ != (*reinterpret_cast<const probeinfolst*>(b)).bp_)
    return ((*reinterpret_cast<const probeinfolst*>(a)).bp_ > (*reinterpret_cast<const probeinfolst*>(b)).bp_) ? 1 : -1;
  return 0;
}

int comp2(const void* a, const void* b) {
  if ((*reinterpret_cast<const probeinfolst2*>(a)).probechr_ != (*reinterpret_cast<const probeinfolst2*>(b)).probechr_)
    return ((*reinterpret_cast<const probeinfolst2*>(a)).probechr_ >
            (*reinterpret_cast<const probeinfolst2*>(b)).probechr_)
               ? 1
               : -1;
  if ((*reinterpret_cast<const probeinfolst2*>(a)).bp_ != (*reinterpret_cast<const probeinfolst2*>(b)).bp_)
    return ((*reinterpret_cast<const probeinfolst2*>(a)).bp_ > (*reinterpret_cast<const probeinfolst2*>(b)).bp_) ? 1 : -1;
  return 0;
}

int comp_esi(const void* a, const void* b) {
  if ((*reinterpret_cast<const snpinfolst*>(a)).snpchr_ != (*reinterpret_cast<const snpinfolst*>(b)).snpchr_)
    return ((*reinterpret_cast<const snpinfolst*>(a)).snpchr_ > (*reinterpret_cast<const snpinfolst*>(b)).snpchr_) ? 1
                                                                                                                 : -1;
  if ((*reinterpret_cast<const snpinfolst*>(a)).bp_ != (*reinterpret_cast<const snpinfolst*>(b)).bp_)
    return ((*reinterpret_cast<const snpinfolst*>(a)).bp_ > (*reinterpret_cast<const snpinfolst*>(b)).bp_) ? 1 : -1;
  return 0;
}

int comp_i4tran(const void* a, const void* b) {
  if ((*reinterpret_cast<const info4trans*>(a)).snpchr_ != (*reinterpret_cast<const info4trans*>(b)).snpchr_)
    return ((*reinterpret_cast<const info4trans*>(a)).snpchr_ > (*reinterpret_cast<const info4trans*>(b)).snpchr_) ? 1
                                                                                                                 : -1;
  if ((*reinterpret_cast<const info4trans*>(a)).bp_ != (*reinterpret_cast<const info4trans*>(b)).bp_)
    return ((*reinterpret_cast<const info4trans*>(a)).bp_ > (*reinterpret_cast<const info4trans*>(b)).bp_) ? 1 : -1;
  return 0;
}

int comp_estn(const void* a, const void* b) {
  if ((*reinterpret_cast<const snpinfolst*>(a)).estn_ == (*reinterpret_cast<const snpinfolst*>(b)).estn_) return 0;
  return ((*reinterpret_cast<const snpinfolst*>(a)).estn_ > (*reinterpret_cast<const snpinfolst*>(b)).estn_) ? 1 : -1;
}

void free_snplist(std::vector<snpinfolst>& a) {
  for (auto& i : a) {
    if (i.snprs_) free2(&i.snprs_);
    if (i.a1_) free2(&i.a1_);
    if (i.a2_) free2(&i.a2_);
  }
}

void free_probelist(std::vector<probeinfolst>& a) {
  for (auto& i : a) {
    if (i.probe_id_) free2(&i.probe_id_);
    if (i.genename_) free2(&i.genename_);
    if (i.esdpath_) free2(&i.esdpath_);
    if (i.bfilepath_) free2(&i.bfilepath_);
  }
}

void free_snplist(std::vector<info4trans>& a) {
  for (auto& i : a) {
    if (i.snprs_) free2(&i.snprs_);
    if (i.a1_) free2(&i.a1_);
    if (i.a2_) free2(&i.a2_);
  }
}

void free_probelist(std::vector<probeinfolst2>& a) {
  for (auto& i : a) {
    if (i.probe_id_) free2(&i.probe_id_);
    if (i.genename_) free2(&i.genename_);
  }
}


void read_besd_file_mmap(EqtlData* eqtlinfo, MappedFile mapped, bool prtscr) {
  if (eqtlinfo->include_.empty()) throw std::runtime_error("Error: No probe is retained for analysis.");
  if (eqtlinfo->esi_include_.empty()) throw std::runtime_error("Error: No SNP is retained for analysis.");
  bool sorted = std::is_sorted(eqtlinfo->esi_include_.begin(), eqtlinfo->esi_include_.end()) &&
                std::is_sorted(eqtlinfo->include_.begin(), eqtlinfo->include_.end());

  eqtlinfo->cols_.clear();
  eqtlinfo->rowid_.clear();
  eqtlinfo->val_.clear();
  eqtlinfo->val_num_ = 0;
  eqtlinfo->bxz_.clear();
  eqtlinfo->sexz_.clear();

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
    eqtlinfo->bxz_.clear();
    eqtlinfo->sexz_.clear();

    std::uint64_t colNum = (eqtlinfo->prob_num_ << 1) + 1;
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

    if (eqtlinfo->include_.size() < eqtlinfo->prob_num_ || eqtlinfo->esi_include_.size() < eqtlinfo->snp_num_ ||
        !sorted) {
      eqtlinfo->cols_.resize((eqtlinfo->include_.size() << 1) + 1);
      eqtlinfo->cols_[0] = *ptr;
      std::uint32_t* row_ptr;
      row_ptr = ptr + colNum;
      float* val_ptr;
      val_ptr = reinterpret_cast<float*>(row_ptr + valNum);

      std::map<int, int> _incld_id_map;
      long size = 0;
      for (int i = 0; i < eqtlinfo->esi_include_.size(); i++) {
        _incld_id_map.emplace(eqtlinfo->esi_include_[i], i);
        if (size == _incld_id_map.size())
          throw std::runtime_error("Error: Duplicated SNP IDs found: \"" +
                                   eqtlinfo->esi_rs_[eqtlinfo->esi_include_[i]] + "\".");
        size = _incld_id_map.size();
      }

      for (int i = 0; i < eqtlinfo->include_.size(); i++) {
        std::uint32_t pid = eqtlinfo->include_[i];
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
            eqtlinfo->rowid_.push_back(sid);
            eqtlinfo->val_.push_back(*(val_ptr + pos + j));
            real_num++;
          }
        }
        eqtlinfo->cols_[(i << 1) + 1] = (real_num >> 1) + eqtlinfo->cols_[i << 1];
        eqtlinfo->cols_[(i + 1) << 1] = real_num + eqtlinfo->cols_[i << 1];
      }
      eqtlinfo->val_num_ = eqtlinfo->val_.size();
      if (prtscr)
        std::cout << "eQTL summary data of " << eqtlinfo->include_.size() << " Probes and "
                  << eqtlinfo->esi_include_.size() << " SNPs to be included from [" + besdfile + "]." << std::endl;
      if (eqtlinfo->include_.size() < eqtlinfo->prob_num_) update_epi(eqtlinfo);
      if (eqtlinfo->esi_include_.size() < eqtlinfo->snp_num_) update_esi(eqtlinfo);
    } else {
      eqtlinfo->cols_.resize(colNum);
      eqtlinfo->rowid_.resize(valNum);
      eqtlinfo->val_.resize(valNum);

      for (std::uint64_t i = 0; i < colNum; i++) eqtlinfo->cols_[i] = *ptr++;
      for (std::uint64_t i = 0; i < valNum; i++) eqtlinfo->rowid_[i] = *ptr++;
      auto* val_ptr = reinterpret_cast<float*>(ptr);
      for (std::uint64_t i = 0; i < valNum; i++) eqtlinfo->val_[i] = *val_ptr++;
      eqtlinfo->val_num_ = valNum;
      if (prtscr)
        std::cout << "eQTL summary-level statistics of " << eqtlinfo->prob_num_ << " Probes and " << eqtlinfo->snp_num_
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
      if (*tmp++ != eqtlinfo->snp_num_) {
        printf("ERROR: The SNPs in your .esi file are not in consistency with the one in .besd file %s.\n",
               besdfile.c_str());
        exit(EXIT_FAILURE);
      }
      if (*tmp++ != eqtlinfo->prob_num_) {
        printf("ERROR: The probes in your .epi file are not in consistency with the one in .besd file %s.\n",
               besdfile.c_str());
        exit(EXIT_FAILURE);
      }
    }

    int infoLen = sizeof(std::uint32_t);
    if (gflag == DENSE_FILE_TYPE_3) infoLen = RESERVEDUNITS * sizeof(int);
    eqtlinfo->cols_.clear();
    eqtlinfo->rowid_.clear();
    eqtlinfo->val_.clear();
    eqtlinfo->val_num_ = 0;
    std::uint64_t memsize2use = eqtlinfo->include_.size() * eqtlinfo->esi_include_.size() * 2 * sizeof(float);
    if (memsize2use > 0x200000000)
      printf("WARNING: %lu GB should be allocated for your besd file.\n", memsize2use >> 30);
    eqtlinfo->bxz_.resize(eqtlinfo->include_.size());
    eqtlinfo->sexz_.resize(eqtlinfo->include_.size());
    for (unsigned int i = 0; i < eqtlinfo->include_.size(); i++) {
      eqtlinfo->bxz_[i].resize(eqtlinfo->esi_include_.size());
      eqtlinfo->sexz_[i].resize(eqtlinfo->esi_include_.size());
    }
    char* buffer;
    float* ft;
    float* se_ptr;
    if (eqtlinfo->include_.size() < eqtlinfo->prob_num_ || eqtlinfo->esi_include_.size() < eqtlinfo->snp_num_ ||
        !sorted)  // means with the parameter --extract-probe. This also can read all the probes, but currently I don't
                  // think it is good for too many I/Os.
    {
      for (int i = 0; i < eqtlinfo->include_.size(); i++) {
        unsigned long pid = eqtlinfo->include_[i];
        buffer = mapped.offset<char*>(((pid * eqtlinfo->snp_num_) << 3) + infoLen);
        ft = reinterpret_cast<float*>(buffer);
        for (int j = 0; j < eqtlinfo->esi_include_.size(); j++)
          eqtlinfo->bxz_[i][j] = *(ft + eqtlinfo->esi_include_[j]);
        se_ptr = ft + eqtlinfo->snp_num_;
        for (int j = 0; j < eqtlinfo->esi_include_.size(); j++)
          eqtlinfo->sexz_[i][j] = *(se_ptr + eqtlinfo->esi_include_[j]);
      }
      if (prtscr)
        std::cout << "eQTL summary-level statistics of " << eqtlinfo->include_.size() << " Probes and "
                  << eqtlinfo->esi_include_.size() << " SNPs to be included from [" + besdfile + "]." << std::endl;
      update_epi(eqtlinfo);
      update_esi(eqtlinfo);
    } else {
      const std::uint64_t perbeta = eqtlinfo->snp_num_ * sizeof(float);
      const std::uint64_t probe_bytes = perbeta << 1;
      if (probe_bytes == 0 || mapped.size() < static_cast<std::uint64_t>(infoLen) ||
          mapped.size() - infoLen != eqtlinfo->prob_num_ * probe_bytes) {
        throw std::runtime_error("Error: dense BESD file has an invalid size: " + besdfile);
      }

      size_t read_offset = static_cast<size_t>(infoLen);
      double disp = 0;
      for (std::uint64_t probcount = 0; probcount < eqtlinfo->prob_num_; ++probcount) {
        const char* rptr = mapped.offset<char*>(read_offset);
        memcpy(&eqtlinfo->bxz_[probcount][0], rptr, perbeta);
        rptr += perbeta;
        memcpy(&eqtlinfo->sexz_[probcount][0], rptr, perbeta);
        read_offset += probe_bytes;
        progress(static_cast<int>(probcount + 1), disp, static_cast<int>(eqtlinfo->prob_num_));
      }
      if (prtscr)
        std::cout << "\neQTL summary data of " << eqtlinfo->prob_num_ << " Probes and " << eqtlinfo->snp_num_
                  << " SNPs to be included from [" + besdfile + "]." << std::endl;
    }
  }

  else if (gflag == 0x3f800000) {
    std::cout << "This is an old file format. Please use --make-besd to update the file format." << std::endl;
    // clear datastruct for dense befor read sparse
    eqtlinfo->bxz_.clear();
    eqtlinfo->sexz_.clear();

    std::uint64_t colNum = eqtlinfo->prob_num_ << 1;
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

    if (eqtlinfo->include_.size() < eqtlinfo->prob_num_ || eqtlinfo->esi_include_.size() < eqtlinfo->snp_num_ ||
        !sorted) {
      eqtlinfo->cols_.resize((eqtlinfo->include_.size() << 1) + 1);
      eqtlinfo->cols_[0] = static_cast<std::uint32_t>(*ptr);
      float* row_ptr;
      row_ptr = ptr + colNum + 1;
      float* val_ptr;
      val_ptr = row_ptr + valNum;

      std::map<int, int> _incld_id_map;
      long size = 0;
      for (int i = 0; i < eqtlinfo->esi_include_.size(); i++) {
        _incld_id_map.insert(std::pair<int, int>(eqtlinfo->esi_include_[i], i));
        if (size == _incld_id_map.size())
          throw std::runtime_error("Error: Duplicated SNP IDs found: \"" +
                                   eqtlinfo->esi_rs_[eqtlinfo->esi_include_[i]] + "\".");
        size = _incld_id_map.size();
      }

      for (int i = 0; i < eqtlinfo->include_.size(); i++) {
        unsigned long pid = eqtlinfo->include_[i];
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
            eqtlinfo->rowid_.push_back(sid);
            eqtlinfo->val_.push_back(*(val_ptr + pos + j));
            real_num++;
          }
        }
        eqtlinfo->cols_[(i << 1) + 1] = (real_num >> 1) + eqtlinfo->cols_[i << 1];
        eqtlinfo->cols_[(i + 1) << 1] = real_num + eqtlinfo->cols_[i << 1];
      }
      eqtlinfo->val_num_ = eqtlinfo->val_.size();
      if (prtscr)
        std::cout << "eQTL summary data of " << eqtlinfo->include_.size() << " Probes and "
                  << eqtlinfo->esi_include_.size() << " SNPs to be included from [" + besdfile + "]." << std::endl;
      update_epi(eqtlinfo);
      update_esi(eqtlinfo);
    } else {
      eqtlinfo->cols_.resize(colNum + 1);
      eqtlinfo->rowid_.resize(valNum);
      eqtlinfo->val_.resize(valNum);
      for (int i = 0; i <= colNum; i++) eqtlinfo->cols_[i] = static_cast<std::uint32_t>(*ptr++);
      for (std::uint64_t i = 0; i < valNum; i++) eqtlinfo->rowid_[i] = static_cast<std::uint32_t>(*ptr++);
      for (std::uint64_t i = 0; i < valNum; i++) eqtlinfo->val_[i] = *ptr++;
      eqtlinfo->val_num_ = valNum;
      if (prtscr)
        std::cout << "eQTL summary data of " << eqtlinfo->prob_num_ << " Probes and " << eqtlinfo->snp_num_
                  << " SNPs to be included from [" + besdfile + "]." << std::endl;
    }
    // terminate
  }

  else if (gflag == SPARSE_FILE_TYPE_3F || gflag == SPARSE_FILE_TYPE_3) {
    // clear datastruct for dense befor read sparse
    eqtlinfo->bxz_.clear();
    eqtlinfo->sexz_.clear();
    std::uint64_t colNum = (eqtlinfo->prob_num_ << 1) + 1;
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
      if (*tmp++ != eqtlinfo->snp_num_) {
        printf("ERROR: The SNPs in your .esi file are not in consistency with the one in .besd file %s.\n",
               besdfile.c_str());
        exit(EXIT_FAILURE);
      }
      if (*tmp++ != eqtlinfo->prob_num_) {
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

    if (eqtlinfo->include_.size() < eqtlinfo->prob_num_ || eqtlinfo->esi_include_.size() < eqtlinfo->snp_num_ ||
        !sorted) {
      eqtlinfo->cols_.resize((eqtlinfo->include_.size() << 1) + 1);
      eqtlinfo->cols_[0] = mapped.read_from<std::uint64_t>(read_offset);

      // snp indices to index in _esi_include
      // Dense O(1) lookup from raw SNP index -> filtered index in _esi_include
      std::vector<int> snp_to_filtered(eqtlinfo->snp_num_, -1);
      for (std::size_t i = 0; i < eqtlinfo->esi_include_.size(); ++i) {
        const int raw_snp = eqtlinfo->esi_include_[i];
        if (snp_to_filtered[raw_snp] != -1) {
          throw std::runtime_error("Error: Duplicated SNP IDs found: \"" + eqtlinfo->esi_rs_[raw_snp] + "\".");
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
      for (std::size_t i = 0; i < eqtlinfo->include_.size(); ++i) {
        std::uint32_t pid = eqtlinfo->include_[i];
        std::uint64_t pos = mapped.read_from<std::uint64_t>(read_offset + (pid << 1) * sizeof(std::uint64_t));
        std::uint64_t pos1 = mapped.read_from<std::uint64_t>(read_offset + ((pid << 1) + 1) * sizeof(std::uint64_t));
        std::uint64_t num = pos1 - pos;

        std::uint64_t real_num = 0;
        if (num == 0) {
          eqtlinfo->cols_[(i << 1) + 1] = eqtlinfo->cols_[i << 1];
          eqtlinfo->cols_[(i + 1) << 1] = eqtlinfo->cols_[i << 1];
          continue;
        }
        for (std::uint64_t j = 0; j < (num << 1); ++j) {
          const std::uint32_t rid = mapped.read_from<std::uint32_t>(rowSTART + (pos + j) * sizeof(std::uint32_t));
          if (rid < eqtlinfo->snp_num_) {
            const int sid = snp_to_filtered[rid];
            if (sid >= 0) {
              eqtlinfo->rowid_.push_back(sid);
              eqtlinfo->val_.push_back(mapped.read_from<float>(valSTART + (pos + j) * sizeof(float)));
              ++real_num;
            }
          }
        }
        eqtlinfo->cols_[(i << 1) + 1] = (real_num >> 1) + eqtlinfo->cols_[i << 1];
        eqtlinfo->cols_[(i + 1) << 1] = real_num + eqtlinfo->cols_[i << 1];
      }
      eqtlinfo->val_num_ = eqtlinfo->val_.size();

      if (prtscr)
        std::cout << "eQTL summary data of " << eqtlinfo->include_.size()
                  << " Probes to be included from [" + besdfile + "]." << std::endl;
      update_epi(eqtlinfo);
      update_esi(eqtlinfo);
    } else {
      eqtlinfo->cols_.resize(colNum);
      eqtlinfo->rowid_.resize(valNum);
      eqtlinfo->val_.resize(valNum);

      mapped.read_array(eqtlinfo->cols_.data(), read_offset, colNum);
      read_offset += colNum * sizeof(std::uint64_t);
      mapped.read_array(eqtlinfo->rowid_.data(), read_offset, valNum);
      read_offset += valNum * sizeof(std::uint32_t);
      mapped.read_array(eqtlinfo->val_.data(), read_offset, valNum);

      eqtlinfo->val_num_ = valNum;
      if (prtscr)
        std::cout << "eQTL summary data of " << eqtlinfo->prob_num_ << " Probes to be included from [" + besdfile + "]."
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


}  // namespace smr
