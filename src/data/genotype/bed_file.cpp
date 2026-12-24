//
//  bed_file.cpp
//  SMR_CPP
//
//  Created by Futao Zhang on 5/07/2018.
//  Copyright © 2018 Futao Zhang. All rights reserved.
//

#include "data/genotype/bed_file.hpp"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <limits>
#include <stdexcept>

#include <fmt/base.h>
#include <Eigen/Eigen>

#include "infra/comm_func.hpp"
#include "infra/string_utils.hpp"
#include "linalg/ExecutionContext.hpp"
#include "linalg/Gemm.h"

using namespace comm_func;
using namespace string_utils;

namespace smr {
void read_fam_file(BedData* bdata, const std::string& famfile) {
  bdata->_autosome_num = 22;
  std::ifstream ifs_fam(famfile.c_str());
  if (!ifs_fam) throw std::runtime_error("Error: can not open the file [" + famfile + "] to read.");
  std::cout << "Reading PLINK FAM file from [" + famfile + "]." << std::endl;

  std::string buf;
  bdata->_fid.clear();
  bdata->_pid.clear();
  bdata->_fa_id.clear();
  bdata->_mo_id.clear();
  bdata->_sex.clear();
  bdata->_pheno.clear();
  while (ifs_fam) {
    ifs_fam >> buf;
    if (ifs_fam.eof()) break;
    bdata->_fid.push_back(buf);
    ifs_fam >> buf;
    bdata->_pid.push_back(buf);
    ifs_fam >> buf;
    bdata->_fa_id.push_back(buf);
    ifs_fam >> buf;
    bdata->_mo_id.push_back(buf);
    ifs_fam >> buf;
    bdata->_sex.push_back(atoi(buf.c_str()));
    ifs_fam >> buf;
    bdata->_pheno.push_back(atoi(buf.c_str()));
  }
  ifs_fam.clear();
  ifs_fam.close();
  bdata->_indi_num = bdata->_fid.size();
  std::cout << bdata->_indi_num << " individuals to be included from [" + famfile + "]." << std::endl;

  // Initialize _keep
  bdata->_keep.clear();
  bdata->_keep.resize(bdata->_indi_num);
  bdata->_id_map.clear();
  int size = 0;
  for (int i = 0; i < bdata->_indi_num; i++) {
    bdata->_keep[i] = i;
    bdata->_id_map.emplace(bdata->_fid[i] + ":" + bdata->_pid[i], i);
    if (size == bdata->_id_map.size())
      throw std::runtime_error("Error: Duplicate individual ID found: \"" + bdata->_fid[i] + "\t" + bdata->_pid[i] +
                               "\".");
    size = bdata->_id_map.size();
  }
}

void update_bim(BedData* bdata, std::vector<int>& rsnp) {
  int i = 0;

  // update bim information
  std::vector<int> chr_buf, bp_buf;
  std::vector<std::string> a1_buf, a2_buf, ref_A_buf, other_A_buf;
  std::vector<std::string> snp_name_buf;
  std::vector<double> genet_dst_buf, impRsq_buf;
  for (i = 0; i < bdata->_snp_num; i++) {
    if (!rsnp[i]) continue;
    chr_buf.push_back(bdata->_chr[i]);
    snp_name_buf.push_back(bdata->_snp_name[i]);
    genet_dst_buf.push_back(bdata->_genet_dst[i]);
    bp_buf.push_back(bdata->_bp[i]);
    a1_buf.push_back(bdata->_allele1[i]);
    a2_buf.push_back(bdata->_allele2[i]);
    ref_A_buf.push_back(bdata->_ref_A[i]);
    other_A_buf.push_back(bdata->_other_A[i]);
    if (bdata->_impRsq.size() > 0) impRsq_buf.push_back(bdata->_impRsq[i]);
  }
  bdata->_chr.clear();
  bdata->_snp_name.clear();
  bdata->_genet_dst.clear();
  bdata->_bp.clear();
  bdata->_allele1.clear();
  bdata->_allele2.clear();
  bdata->_ref_A.clear();
  bdata->_other_A.clear();
  bdata->_impRsq.clear();
  bdata->_chr = chr_buf;
  bdata->_snp_name = snp_name_buf;
  bdata->_genet_dst = genet_dst_buf;
  bdata->_bp = bp_buf;
  bdata->_allele1 = a1_buf;
  bdata->_allele2 = a2_buf;
  bdata->_ref_A = ref_A_buf;
  bdata->_other_A = other_A_buf;
  bdata->_impRsq = impRsq_buf;
  bdata->_snp_num = bdata->_chr.size();
  bdata->_include.clear();
  bdata->_include.resize(bdata->_snp_num);
  bdata->_snp_name_map.clear();

  for (i = 0; i < bdata->_snp_num; i++) {
    bdata->_include[i] = i;
    bdata->_snp_name_map.emplace(bdata->_snp_name[i], i);
  }
}

void update_fam(BedData* bdata, std::vector<int>& rindi) {
  // update fam information
  int i = 0;
  std::vector<std::string> fid_buf, pid_buf, fa_id_buf, mo_id_buf;
  std::vector<int> sex_buf;
  std::vector<double> pheno_buf;
  for (i = 0; i < bdata->_indi_num; i++) {
    if (!rindi[i]) continue;
    fid_buf.push_back(bdata->_fid[i]);
    pid_buf.push_back(bdata->_pid[i]);
    fa_id_buf.push_back(bdata->_fa_id[i]);
    mo_id_buf.push_back(bdata->_mo_id[i]);
    sex_buf.push_back(bdata->_sex[i]);
    pheno_buf.push_back(bdata->_pheno[i]);
  }
  bdata->_fid.clear();
  bdata->_pid.clear();
  bdata->_fa_id.clear();
  bdata->_mo_id.clear();
  bdata->_sex.clear();
  bdata->_pheno.clear();
  bdata->_fid = fid_buf;
  bdata->_pid = pid_buf;
  bdata->_fa_id = fa_id_buf;
  bdata->_mo_id = mo_id_buf;
  bdata->_sex = sex_buf;
  bdata->_pheno = pheno_buf;

  bdata->_indi_num = bdata->_fid.size();
  bdata->_keep.clear();
  bdata->_keep.resize(bdata->_indi_num);
  bdata->_id_map.clear();
  for (i = 0; i < bdata->_indi_num; i++) {
    bdata->_keep[i] = i;
    bdata->_id_map.emplace(bdata->_fid[i] + ":" + bdata->_pid[i], i);
  }
}

void read_bim_file(BedData* bdata, const std::string& bimfile) {
  // Read bim file: recombination rate is defined between SNP i and SNP i-1
  int ibuf = 0;
  std::string cbuf = "0";
  double dbuf = 0.0;
  std::string str_buf;
  std::ifstream ifs_bim(bimfile.c_str());
  if (!ifs_bim) throw std::runtime_error("Error: can not open the file [" + bimfile + "] to read.");
  std::cout << "Reading PLINK BIM file from [" + bimfile + "]." << std::endl;
  bdata->_chr.clear();
  bdata->_snp_name.clear();
  bdata->_genet_dst.clear();
  bdata->_bp.clear();
  bdata->_allele1.clear();
  bdata->_allele2.clear();
  while (ifs_bim) {
    ifs_bim >> ibuf;
    if (ifs_bim.eof()) break;
    bdata->_chr.push_back(ibuf);
    ifs_bim >> str_buf;
    bdata->_snp_name.push_back(str_buf);
    ifs_bim >> dbuf;
    bdata->_genet_dst.push_back(dbuf);
    ifs_bim >> ibuf;
    bdata->_bp.push_back(ibuf);
    ifs_bim >> cbuf;
    string_utils::to_upper(cbuf);
    bdata->_allele1.push_back(cbuf);
    ifs_bim >> cbuf;
    string_utils::to_upper(cbuf);
    bdata->_allele2.push_back(cbuf);
  }
  ifs_bim.close();
  bdata->_snp_num = bdata->_chr.size();
  // by default, allele1 is ref allele
  bdata->_ref_A = bdata->_allele1;
  bdata->_other_A = bdata->_allele2;
  std::cout << bdata->_snp_num << " SNPs to be included from [" + bimfile + "]." << std::endl;

  // Initialize _include
  bdata->_include.clear();
  bdata->_include.resize(bdata->_snp_num);
  bdata->_snp_name_map.clear();

  for (int i = 0; i < bdata->_snp_num; i++) {
    bdata->_include[i] = i;
    if (bdata->containsSNP(bdata->_snp_name[i])) {
      std::stringstream ss;
      ss << bdata->_snp_name[i] << "_" << i + 1;
      fmt::println("Warning: Duplicated SNP ID '{}' has been changed to '{}'.", bdata->_snp_name[i], ss.str());
      bdata->_snp_name[i] = ss.str();
    }
    bdata->_snp_name_map.emplace(bdata->_snp_name[i], i);
  }
}

// some code are adopted from PLINK with modifications
void read_bed_file(BedData* bdata, const std::string& bedfile) {
  int i = 0, j = 0;

  // Flag for reading individuals and SNPs
  std::vector<int> rindi, rsnp;
  // get_rindi
  rindi.clear();
  rindi.resize(bdata->_indi_num);
  for (int i = 0; i < bdata->_indi_num; i++) {
    if (bdata->_id_map.find(bdata->_fid[i] + ":" + bdata->_pid[i]) != bdata->_id_map.end()) rindi[i] = 1;
    else rindi[i] = 0;
  }
  // get_rsnp
  rsnp.clear();
  rsnp.resize(bdata->_snp_num);
  for (int i = 0; i < bdata->_snp_num; i++) {
    if (bdata->containsSNP(bdata->_snp_name[i])) rsnp[i] = 1;
    else rsnp[i] = 0;
  }

  if (bdata->_include.size() == 0) throw std::runtime_error("Error: No SNP is retained for analysis.");
  if (bdata->_keep.size() == 0) throw std::runtime_error("Error: No individual is retained for analysis.");

  const std::size_t num_kept_snps = bdata->_include.size();
  const std::size_t num_kept_indis = bdata->_keep.size();
  const std::size_t packed_kept_bytes = (num_kept_indis + 3) / 4;
  bdata->_snp_1.clear();
  bdata->_snp_2.clear();
  bdata->_packed_bytes_per_snp = packed_kept_bytes;
  bdata->_packed_bed.assign(num_kept_snps * packed_kept_bytes, 0);

  // Read one packed SNP row at a time. When all individuals are kept, copy the
  // raw PLINK BED row directly without bit-unpacking; otherwise compact only
  // kept individuals into the 2-bit packed buffer.
  const std::streamsize bytes_per_snp = (bdata->_indi_num + 3) / 4;
  std::vector<unsigned char> packed_row(bytes_per_snp);
  std::vector<int> kept_indices;
  kept_indices.reserve(num_kept_indis);
  for (i = 0; i < bdata->_indi_num; ++i) {
    if (rindi[i]) kept_indices.push_back(i);
  }
  const bool keep_all_indis = (kept_indices.size() == static_cast<std::size_t>(bdata->_indi_num));
  std::fstream BIT(bedfile.c_str(), std::ios::in | std::ios::binary);
  if (!BIT) throw std::runtime_error("Error: can not open the file [" + bedfile + "] to read.");
  std::cout << "Reading PLINK BED file from [" + bedfile + "] in SNP-major format ..." << std::endl;
  unsigned char bed_magic[3] = {0, 0, 0};
  BIT.read(reinterpret_cast<char*>(bed_magic), 3);
  if (!BIT || bed_magic[0] != 0x6C || bed_magic[1] != 0x1B || bed_magic[2] != 0x01)
    throw std::runtime_error("Error: [" + bedfile + "] is not a valid PLINK BED file in SNP-major format.");
  int snp_indx = 0;
  for (j = 0; j < bdata->_snp_num; ++j) {
    if (!rsnp[j]) {
      BIT.seekg(bytes_per_snp, std::ios::cur);
      if (!BIT) throw std::runtime_error("Error: problem with the BED file ... has the FAM/BIM file been changed?");
      continue;
    }
    std::uint8_t* dst_row = bdata->_packed_bed.data() + static_cast<std::size_t>(snp_indx) * packed_kept_bytes;
    if (keep_all_indis) {
      BIT.read(reinterpret_cast<char*>(dst_row), bytes_per_snp);
      if (!BIT) throw std::runtime_error("Error: problem with the BED file ... has the FAM/BIM file been changed?");
    } else {
      BIT.read(reinterpret_cast<char*>(packed_row.data()), bytes_per_snp);
      if (!BIT) throw std::runtime_error("Error: problem with the BED file ... has the FAM/BIM file been changed?");
      for (std::size_t indi_indx = 0; indi_indx < kept_indices.size(); ++indi_indx) {
        const int original_indi = kept_indices[indi_indx];
        const unsigned int code = (packed_row[original_indi >> 2] >> (2 * (original_indi & 3))) & 0x3U;
        dst_row[indi_indx >> 2] |= static_cast<std::uint8_t>(code << (2 * (indi_indx & 3)));
      }
    }
    ++snp_indx;
    if (snp_indx == static_cast<int>(num_kept_snps)) break;
  }
  BIT.close();
  std::cout << "Genotype data for " << bdata->_keep.size() << " individuals and " << bdata->_include.size()
            << " SNPs to be included from [" + bedfile + "]." << std::endl;

  update_fam(bdata, rindi);
  update_bim(bdata, rsnp);
}

void keep_indi(BedData* bdata, const std::string& indi_list_file) {
  std::vector<std::string> indi_list;
  read_indi_list(indi_list_file, indi_list);
  update_id_map_kp(indi_list, bdata->_id_map, bdata->_keep);
  std::cout << bdata->_keep.size() << " individuals are kept from [" + indi_list_file + "]." << std::endl;
}

void remove_indi(BedData* bdata, const std::string& indi_list_file) {
  std::vector<std::string> indi_list;
  read_indi_list(indi_list_file, indi_list);
  int prev_size = bdata->_keep.size();
  update_id_map_rm(indi_list, bdata->_id_map, bdata->_keep);
  std::cout << prev_size - bdata->_keep.size()
            << " individuals are removed from [" + indi_list_file + "] and there are " << bdata->_keep.size()
            << " individuals remaining." << std::endl;
}

void extract_region_bp(BedData* bdata, int chr, int fromkb, int tokb) {
  int frombp = fromkb * 1000;
  int tobp = tokb * 1000;
  std::vector<std::string> snplist;
  for (int i = 0; i < bdata->_include.size(); i++) {
    int j = bdata->_include[i];
    if (bdata->_chr[j] == chr && bdata->_bp[j] <= tobp && bdata->_bp[j] >= frombp)
      snplist.push_back(bdata->_snp_name[j]);
  }
  if (snplist.empty()) throw std::runtime_error("Error: on SNP found in this region.");
  update_id_map_kp(snplist, bdata->_snp_name_map, bdata->_include);
  std::cout << bdata->_include.size() << " SNPs are extracted from SNP BP: " << fromkb << "Kb" << "to SNP BP: " << tokb
            << "Kb." << std::endl;
}

void extract_snp(BedData* bdata, int chr) {
  std::vector<std::string> snplist;
  for (int i = 0; i < bdata->_include.size(); i++) {
    int j = bdata->_include[i];
    if (bdata->_chr[j] == chr) snplist.push_back(bdata->_snp_name[j]);
  }
  if (snplist.empty()) throw std::runtime_error("Error: on SNP found in this region.");
  update_id_map_kp(snplist, bdata->_snp_name_map, bdata->_include);
  std::cout << bdata->_include.size() << " SNPs are extracted from chromosome " << chr << "." << std::endl;
}

void extract_snp(BedData* bdata, const std::string& snplistfile) {
  std::vector<std::string> snplist;
  std::string msg = "SNPs";
  read_msg_list(snplistfile, snplist, msg);
  update_id_map_kp(snplist, bdata->_snp_name_map, bdata->_include);
  std::cout << bdata->_include.size() << " SNPs are extracted from [" + snplistfile + "]." << std::endl;
}

void exclude_snp(BedData* bdata, const std::string& snplistfile) {
  std::vector<std::string> snplist;
  std::string msg = "SNPs";
  read_msg_list(snplistfile, snplist, msg);
  int prev_size = bdata->_include.size();
  update_id_map_rm(snplist, bdata->_snp_name_map, bdata->_include);
  std::cout << prev_size - bdata->_include.size() << " SNPs are excluded from [" + snplistfile + "] and there are "
            << bdata->_include.size() << " SNPs remaining." << std::endl;
}

void mu_func(BedData* bdata, int j, const std::vector<double>& fac) {
  double fcount = 0.0, mu_acc = 0.0;
  const int snp_idx = bdata->_include[j];
  const bool flip = (bdata->_allele2[snp_idx] == bdata->_ref_A[snp_idx]);
  if (bdata->has_packed_bed()) {
    const std::uint8_t* packed =
        bdata->_packed_bed.data() + static_cast<std::size_t>(snp_idx) * bdata->_packed_bytes_per_snp;
    const double dosage_lut[4] = {flip ? 0.0 : 2.0, -1.0, 1.0, flip ? 2.0 : 0.0};
    const std::size_t keep_count = bdata->_keep.size();
    for (std::size_t i = 0; i < keep_count; ++i) {
      const int indi_idx = bdata->_keep[i];
      const unsigned int code = (packed[indi_idx >> 2] >> (2 * (indi_idx & 3))) & 0x3U;
      if (code != 1U) {
        mu_acc += fac[i] * dosage_lut[code];
        fcount += fac[i];
      }
    }
  } else {
    const auto& snp_row1 = bdata->_snp_1[snp_idx];
    const auto& snp_row2 = bdata->_snp_2[snp_idx];
    for (size_t i = 0; i < bdata->_keep.size(); i++) {
      int indi_idx = bdata->_keep[i];
      auto snp1 = snp_row1[indi_idx];
      auto snp2 = snp_row2[indi_idx];
      if (!snp1 || snp2) {
        double f_buf = snp1 + snp2;
        if (flip) f_buf = 2.0 - f_buf;
        mu_acc += fac[i] * f_buf;
        fcount += fac[i];
      }
    }
  }

  if (fcount > 0.0) bdata->_mu[snp_idx] = mu_acc / fcount;
}

void calcu_mu(BedData* bdata, bool ssq_flag) {
  std::vector<double> auto_fac(bdata->_keep.size()), xfac(bdata->_keep.size()), fac(bdata->_keep.size());
  for (size_t i = 0; i < bdata->_keep.size(); i++) {
    auto_fac[i] = 1.0;
    if (bdata->_sex[bdata->_keep[i]] == 1) xfac[i] = 0.5;
    else if (bdata->_sex[bdata->_keep[i]] == 2) xfac[i] = 1.0;
    fac[i] = 0.5;
  }

  std::cout << "Calculating allele frequencies ..." << std::endl;
  bdata->_mu.clear();
  bdata->_mu.resize(bdata->_snp_num);

  #pragma omp parallel for
  for (size_t j = 0; j < bdata->_include.size(); j++) {
    if (bdata->is_autosome(bdata->_chr[bdata->_include[j]])) mu_func(bdata, j, auto_fac);
    else if (bdata->is_x(bdata->_chr[bdata->_include[j]])) mu_func(bdata, j, xfac);
    else mu_func(bdata, j, fac);
  }
}

// Build the genotype z-score matrix for a subset of SNPs.
//   For each SNP in snp_indx and each kept individual: z = dosage(g) - mu (missing genotype -> z = 0),
//   then the column is scaled by 1/sd so that sum(z^2)/(n-1) = 1,
//   i.e. each entry is the per-SNP z-score of the individual's dosage (used for LD / correlation).
//   snp_indx: positions in bdata->_include of the SNPs to build (not raw SNP indices).
//   Returns false if snp_indx is empty; otherwise fills X (keep.size() x snp_indx.size(),
//   individuals x SNPs, column-major) and returns true.
bool make_geno_zscore_matrix(BedData* bdata, MatrixXf& X, std::vector<int>& snp_indx) {
  if (snp_indx.empty()) return false;
  if (bdata->_mu.empty()) calcu_mu(bdata);

  const int n = static_cast<int>(bdata->_keep.size());
  const int m = static_cast<int>(snp_indx.size());
  std::vector<double> sd_snp(m);  // per-SNP sum of squared z, later converted to the 1/sd scale factor

  X.resize(n, m);
  #pragma omp parallel for schedule(static)
  for (int j = 0; j < m; j++) {
    const int snp_idx = bdata->_include[snp_indx[j]];                        // raw SNP index of the j-th selected SNP
    const bool flip = (bdata->_allele1[snp_idx] != bdata->_ref_A[snp_idx]);  // count the other allele's dosage
    const double mu = bdata->_mu[snp_idx];                                   // mean dosage of this SNP
    double sd = 0.0;                                                         // sum of squared z for this SNP
    float* col_out = X.col(j).data();
    if (bdata->has_packed_bed()) {
      const std::uint8_t* packed =
          bdata->_packed_bed.data() + static_cast<std::size_t>(snp_idx) * bdata->_packed_bytes_per_snp;
      const float centered_lut[4] = {
          static_cast<float>((flip ? 0.0 : 2.0) - mu),
          0.0f,
          static_cast<float>(1.0 - mu),
          static_cast<float>((flip ? 2.0 : 0.0) - mu),
      };
      for (int i = 0; i < n; i++) {
        const int indi_idx = bdata->_keep[i];
        const unsigned int code = (packed[indi_idx >> 2] >> (2 * (indi_idx & 3))) & 0x3U;
        const float val = centered_lut[code];
        col_out[i] = val;
        sd += val * val;
      }
    } else {
      const auto& snp_row1 = bdata->_snp_1[snp_idx];
      const auto& snp_row2 = bdata->_snp_2[snp_idx];
      for (int i = 0; i < n; i++) {
        const int indi_idx = bdata->_keep[i];
        const bool snp1 = snp_row1[indi_idx];
        const bool snp2 = snp_row2[indi_idx];
        if (!snp1 || snp2) {
          const int g = snp1 + snp2;
          col_out[i] = static_cast<float>((flip ? 2.0 - g : g) - mu);
        } else {
          col_out[i] = 0.0f;
        }
        sd += static_cast<double>(col_out[i]) * static_cast<double>(col_out[i]);
      }
    }
    sd_snp[j] = sd;
  }

  for (int j = 0; j < m; j++) {
    sd_snp[j] = sd_snp[j] / (n - 1.0);
    if (fabs(sd_snp[j]) < 1.0e-50) sd_snp[j] = 0.0;
    else sd_snp[j] = sqrt(1.0 / sd_snp[j]);
    X.col(j) = X.col(j).array() * sd_snp[j];
  }

  return true;
}

// Build the genotype z-score vector of a single SNP (same construction as make_geno_zscore_matrix).
//   j: position in bdata->_include of the SNP (not a raw SNP index).
//   resize: whether to resize x to keep.size() first.
//   Returns nothing; x is filled with the genotype z-scores of the kept individuals (missing -> 0).
void make_geno_zscore_vec(BedData* bdata, int j, VectorXf& x, bool resize) {
  const std::size_t n = bdata->_keep.size();
  if (resize) x.resize(n);
  const int snp_idx = bdata->_include[j];                                  // raw SNP index of the selected SNP
  const bool flip = (bdata->_allele1[snp_idx] != bdata->_ref_A[snp_idx]);  // count the other allele's dosage
  const double mu = bdata->_mu[snp_idx];                                   // mean dosage of this SNP
  double sd_snp = 0.0;                                                     // sum of squared z for this SNP
  float* out = x.data();
  if (bdata->has_packed_bed()) {
    const std::uint8_t* packed =
        bdata->_packed_bed.data() + static_cast<std::size_t>(snp_idx) * bdata->_packed_bytes_per_snp;
    const float centered_lut[4] = {
        static_cast<float>((flip ? 0.0 : 2.0) - mu),
        0.0f,
        static_cast<float>(1.0 - mu),
        static_cast<float>((flip ? 2.0 : 0.0) - mu),
    };
    for (std::size_t i = 0; i < n; ++i) {
      const int indi_idx = bdata->_keep[i];
      const unsigned int code = (packed[indi_idx >> 2] >> (2 * (indi_idx & 3))) & 0x3U;
      const float val = centered_lut[code];
      out[i] = val;
      sd_snp += val * val;
    }
  } else {
    const auto& snp_row1 = bdata->_snp_1[snp_idx];
    const auto& snp_row2 = bdata->_snp_2[snp_idx];
    for (std::size_t i = 0; i < n; ++i) {
      const int indi_idx = bdata->_keep[i];
      const bool snp1 = snp_row1[indi_idx];
      const bool snp2 = snp_row2[indi_idx];
      if (!snp1 || snp2) {
        const int g = snp1 + snp2;
        out[i] = static_cast<float>((flip ? 2.0 - g : g) - mu);
      } else {
        out[i] = 0.0f;
      }
      sd_snp += static_cast<double>(out[i]) * static_cast<double>(out[i]);
    }
  }

  sd_snp /= (n - 1.0);
  if (fabs(sd_snp) < 1.0e-50) sd_snp = 0.0;
  else sd_snp = sqrt(1.0 / sd_snp);
  x *= sd_snp;
}

// Fill zwin with SNPs [0, m): z = (g - mu)/sd per SNP, missing genotypes -> z = 0.
void init_zwin(BedData* bdata, MatrixXf& zwin, long snpnum) {
  std::vector<int> snpids(snpnum);
  for (int i = 0; i < snpnum; i++) snpids[i] = i;
  make_geno_zscore_matrix(bdata, zwin, snpids);
}

void write_smr_esi(char* outFileName, BedData* binfo) {
  std::string epiName = std::string(outFileName) + ".esi";
  FILE* efile = fopen(epiName.c_str(), "w");
  if (!(efile)) {
    printf("Error: Failed to open file %s.\n", epiName.c_str());
    exit(EXIT_FAILURE);
  }

  printf("Saving SNP information ...\n");
  for (int i = 0; i < binfo->_include.size(); i++) {
    std::string chrstr;
    if (binfo->_chr[binfo->_include[i]] == 23) chrstr = "X";
    else if (binfo->_chr[binfo->_include[i]] == 24) chrstr = "Y";
    else chrstr = atosm(binfo->_chr[binfo->_include[i]]);
    std::string freqstr;
    if (binfo->_mu.empty()) freqstr = "NA";
    else freqstr = atos(binfo->_mu[binfo->_include[i]] / 2);
    std::string str = chrstr + '\t' + binfo->_snp_name[binfo->_include[i]] + '\t' + atos(0) + '\t' +
                      atosm(binfo->_bp[binfo->_include[i]]) + '\t' + binfo->_allele1[binfo->_include[i]] + '\t' +
                      binfo->_allele2[binfo->_include[i]] + '\t' + freqstr + '\n';
    if (fputs_checked(str.c_str(), efile)) {
      printf("ERROR: in writing file %s .\n", epiName.c_str());
    }
  }
  fclose(efile);
  printf("%ld SNPs have been saved in the file %s .\n", binfo->_include.size(), epiName.c_str());
}

void filter_snp_maf(BedData* bdata, double maf) {
  if (bdata->_mu.empty()) calcu_mu(bdata);

  std::cout << "Pruning SNPs with MAF > " << maf << " ..." << std::endl;
  std::unordered_map<std::string, int> id_map_buf(bdata->_snp_name_map);
  std::unordered_map<std::string, int>::iterator iter, end = id_map_buf.end();
  int prev_size = bdata->_include.size();
  double fbuf = 0.0;
  bdata->_include.clear();
  bdata->_snp_name_map.clear();
  for (iter = id_map_buf.begin(); iter != end; iter++) {
    fbuf = bdata->_mu[iter->second] * 0.5;
    if (fbuf <= maf || (1.0 - fbuf) <= maf) continue;
    bdata->_snp_name_map.insert(*iter);
    bdata->_include.push_back(iter->second);
  }
  if (bdata->_include.size() == 0) throw std::runtime_error("Error: No SNP is retained for analysis.");
  else {
    std::stable_sort(bdata->_include.begin(), bdata->_include.end());
    std::cout << "After pruning SNPs with MAF > " << maf << ", there are " << bdata->_include.size() << " SNPs ("
              << prev_size - bdata->_include.size() << " SNPs with MAF < " << maf << ")." << std::endl;
  }
}

void extract_snp_kb(BedData* bdata, std::string rsnames, int windInKb) {
  auto iter = bdata->_snp_name_map.find(rsnames);
  if (iter == bdata->_snp_name_map.end()) {
    printf("ERROR: Can't find SNP %s.\n", rsnames.c_str());
    exit(EXIT_FAILURE);
  }
  long idx = iter->second;
  int snpbp = bdata->_bp[idx];
  int snpchr = bdata->_chr[idx];
  int upbound = snpbp + windInKb * 1000;
  int tmpint = snpbp - windInKb * 1000;
  int lowbound = tmpint > 0 ? tmpint : 0;
  std::vector<std::string> snplist;
  for (int i = 0; i < bdata->_include.size(); i++) {
    tmpint = bdata->_include[i];
    if (bdata->_chr[tmpint] == snpchr && bdata->_bp[tmpint] >= lowbound && bdata->_bp[tmpint] <= upbound)
      snplist.push_back(bdata->_snp_name[tmpint]);
  }
  update_id_map_kp(snplist, bdata->_snp_name_map, bdata->_include);
  printf("%ld SNPs including %s are extracted.\n", bdata->_include.size(), rsnames.c_str());
}
}  // namespace smr
