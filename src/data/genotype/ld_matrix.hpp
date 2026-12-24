//
//  ld_matrix.hpp
//  SMR_CPP
//
//  Created by Futao Zhang on 5/07/2018.
//  Copyright © 2018 Futao Zhang. All rights reserved.
//

#pragma once

#include <cstdint>
#include <cstdio>
#include <map>
#include <string>
#include <vector>

#include <Eigen/Eigen>

#include "infra/mmap_read.hpp"

using namespace Eigen;

namespace SMRDATA {
struct bInfo;

// LD panel data (.bld + .esi) in Struct-of-Arrays layout.
struct ldInfo {
  std::vector<int> _esi_chr;         // chromosome code per SNP (from .esi)
  std::vector<std::string> _esi_rs;  // SNP rs ID
  std::vector<int> _esi_gd;          // genetic distance (esi col 3); passed through to outputs, not used in analysis
  std::vector<int> _esi_bp;          // base-pair position per SNP
  std::vector<std::string> _esi_allele1;  // coded allele (A1) from .esi
  std::vector<std::string> _esi_allele2;  // the other allele (A2) from .esi
  std::vector<int>
      _esi_include;  // indices of SNPs retained in the LD panel (subset of [0, _snpNum), maintained by ld_esi_man)
  std::map<std::string, int> _snp_name_map;  // SNP rs ID -> SNP index

  std::vector<float> _esi_freq;  // frequency of A1 per SNP (used by the allele-frequency QC)

  std::vector<std::uint64_t> _cols;  // .bld cols array: cumulative LD value counts per SNP (random access into _val)
  std::vector<float> _val;           // all LD values in .bld order (r or r^2, per the header indicator)

  std::uint64_t _snpNum;  // SNP count (from the .bld header)
  std::uint64_t _valNum;  // total number of LD values (from the .bld header)
  MappedFile _bld_mapped;  // optional read-only mmap of .bld for zero-syscall random LD lookup

  ~ldInfo() {
    if (_bld_mapped.valid()) _bld_mapped.unmap();
  }
  ldInfo() = default;
  ldInfo(const ldInfo&) = delete;
  ldInfo& operator=(const ldInfo&) = delete;
  ldInfo(ldInfo&&) = default;
  ldInfo& operator=(ldInfo&&) = default;
};

int get_ld_layout(bInfo* bdata, int ldWind, std::vector<std::uint64_t>& cols);
void ld_report(char* outFileName, char* bFileName, char* indilstName, char* indilst2remove, char* snplstName,
               char* snplst2exclde, int chr, char* rs, double maf, bool ldr, bool ldr2, int ldWind);
void lookup(char* outFileName, char* bldFileName, char* snplstName, char* snplst2exclde, int chr, char* snprs,
            char* snprs2exclde, char* fromsnprs, char* tosnprs, int snpWind, bool snpWindflg, int fromsnpkb,
            int tosnpkb, int ld_wind);
void read_ld_esifile(ldInfo* ldinfo, char* esiFileName);
void ld_esi_man(ldInfo* ldinfo, char* snplstName, char* snplst2exclde, int chr, char* snprs, char* fromsnprs,
                char* tosnprs, int snpWind, bool snpwindFlag, int fromsnpkb, int tosnpkb, char* snprs2exclde);
void fetch_ld_by_id(ldInfo* ldinfo, FILE* ldfprt, std::vector<std::uint32_t>& curId, int sid, std::vector<float>& ld);
void ld_calc_o2m(VectorXd& ld_v, long target, const MatrixXd& X, bool centered = false);
void extract_ld_esi_by_chr(ldInfo* ldinfo, int snpchr);
void extract_ld_esi_snps(ldInfo* ldinfo, std::string snplstName);
void extract_ld_esi_snps(ldInfo* ldinfo, std::string snp, int Wind);
void extract_ld_esi_single_snp(ldInfo* ldinfo, std::string snprs);
void extract_ld_esi_snps(ldInfo* ldinfo, std::string fromsnprs, std::string tosnprs);
void extract_ld_esi_snps(ldInfo* ldinfo, int chr, int fromsnpkb, int tosnpkb);
void exclude_ld_esi_snp(ldInfo* ldinfo, std::string snplstName);
void exclude_ld_esi_snps(ldInfo* ldinfo, std::string snprs2exclde);
}  // namespace SMRDATA
