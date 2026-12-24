//
//  ld_matrix.hpp
//  SMR_CPP
//
//  Created by Futao Zhang on 5/07/2018.
//  Copyright © 2018 Futao Zhang. All rights reserved.
//

#pragma once

#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <map>
#include <string>
#include <vector>

#include <Eigen/Eigen>

#include "infra/comm_func.hpp"
#include "infra/mmap_read.hpp"

using namespace Eigen;

namespace smr {
struct BedData;

struct BldHeader {
  std::vector<int> fields_;
  std::size_t fields_read_ = 0;
};

struct BldLayout {
  std::uint64_t value_count_ = 0;
  std::uint64_t column_count_ = 0;
  std::uint64_t data_offset_ = 0;
  std::vector<std::uint64_t> cols_;
  bool file_size_matches_ = false;
};

std::uint64_t bld_data_offset(std::uint64_t snp_count);
// The caller owns diagnostics and decides whether a partial header is fatal.
BldHeader read_bld_header(FILE* file);
// Starts at the current FILE position; readuint64 errors propagate unchanged.
BldLayout read_bld_layout(FILE* file, std::uint64_t snp_count);

// LD panel data (.bld + .esi) in Struct-of-Arrays layout.
struct LdData {
  std::vector<int> esi_chr_;         // chromosome code per SNP (from .esi)
  std::vector<std::string> esi_rs_;  // SNP rs ID
  std::vector<int> esi_gd_;          // genetic distance (esi col 3); passed through to outputs, not used in analysis
  std::vector<int> esi_bp_;          // base-pair position per SNP
  std::vector<std::string> esi_allele1_;  // coded allele (A1) from .esi
  std::vector<std::string> esi_allele2_;  // the other allele (A2) from .esi
  std::vector<int>
      esi_include_;  // indices of SNPs retained in the LD panel (subset of [0, _snpNum), maintained by ld_esi_man)
  std::map<std::string, int> snp_name_map_;  // SNP rs ID -> SNP index

  std::vector<float> esi_freq_;  // frequency of A1 per SNP (used by the allele-frequency QC)

  std::vector<std::uint64_t> cols_;  // .bld cols array: cumulative LD value counts per SNP (random access into _val)
  std::vector<float> val_;           // all LD values in .bld order (r or r^2, per the header indicator)

  std::uint64_t snp_num_;  // SNP count (from the .bld header)
  std::uint64_t val_num_;  // total number of LD values (from the .bld header)
  MappedFile bld_mapped_;  // optional read-only mmap of .bld for zero-syscall random LD lookup

  ~LdData() {
    if (bld_mapped_.valid()) bld_mapped_.unmap();
  }
  LdData() = default;
  LdData(const LdData&) = delete;
  LdData& operator=(const LdData&) = delete;
  LdData(LdData&&) = default;
  LdData& operator=(LdData&&) = default;
};

// Non-owning reader; raw_id1 and raw_id2 must differ, and self values are handled by callers.
class BldReader {
 public:
  BldReader(LdData* ldinfo, FILE* file);
  inline float read(int raw_id1, int raw_id2) {
    const std::uint64_t elem_offset =
        (raw_id1 > raw_id2)
            ? (ldinfo_->cols_[raw_id2] + static_cast<std::uint64_t>(raw_id1 - raw_id2 - 1))
            : (ldinfo_->cols_[raw_id1] + static_cast<std::uint64_t>(raw_id2 - raw_id1 - 1));
    const std::uint64_t byte_offset = elem_offset * sizeof(float) + data_offset_;
    if (use_mmap_ && elem_offset <= (mapped_size_ - data_offset_) / sizeof(float) &&
        byte_offset + sizeof(float) <= mapped_size_) {
      return ldinfo_->bld_mapped_.read_from<float>(static_cast<std::size_t>(byte_offset));
    }
    if (std::fseek(file_, static_cast<long>(byte_offset), SEEK_SET) != 0) {
      std::printf("ERROR: File seek failed!\n");
      std::exit(EXIT_FAILURE);
    }
    return comm_func::readfloat(file_);
  }

 private:
  LdData* ldinfo_;
  FILE* file_;
  std::uint64_t data_offset_;
  bool use_mmap_;
  std::size_t mapped_size_;
};

int get_ld_layout(BedData* bdata, int ldWind, std::vector<std::uint64_t>& cols);
void ld_report(char* outFileName, char* bFileName, char* indilstName, char* indilst2remove, char* snplstName,
               char* snplst2exclde, int chr, char* rs, double maf, bool ldr, bool ldr2, int ldWind);
void lookup(char* outFileName, char* bldFileName, char* snplstName, char* snplst2exclde, int chr, char* snprs,
            char* snprs2exclde, char* fromsnprs, char* tosnprs, int snpWind, bool snpWindflg, int fromsnpkb,
            int tosnpkb, int ld_wind);
void read_ld_esi_file(LdData* ldinfo, char* esiFileName);
void ld_esi_man(LdData* ldinfo, char* snplstName, char* snplst2exclde, int chr, char* snprs, char* fromsnprs,
                char* tosnprs, int snpWind, bool snpwindFlag, int fromsnpkb, int tosnpkb, char* snprs2exclde);
void fetch_ld_by_id(LdData* ldinfo, FILE* ldfprt, std::vector<std::uint32_t>& curId, int sid, std::vector<float>& ld);
void ld_calc_o2m(VectorXd& ld_v, long target, const MatrixXd& X, bool centered = false);
void extract_ld_esi_by_chr(LdData* ldinfo, int snpchr);
void extract_ld_esi_snps(LdData* ldinfo, std::string snplstName);
void extract_ld_esi_snps(LdData* ldinfo, std::string snp, int Wind);
void extract_ld_esi_single_snp(LdData* ldinfo, std::string snprs);
void extract_ld_esi_snps(LdData* ldinfo, std::string fromsnprs, std::string tosnprs);
void extract_ld_esi_snps(LdData* ldinfo, int chr, int fromsnpkb, int tosnpkb);
void exclude_ld_esi_snp(LdData* ldinfo, std::string snplstName);
void exclude_ld_esi_snps(LdData* ldinfo, std::string snprs2exclde);
}  // namespace smr
