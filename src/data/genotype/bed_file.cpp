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
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>

#include <fmt/base.h>
#include <Eigen/Eigen>

#include "infra/comm_func.hpp"
#include "infra/string_utils.hpp"

using namespace comm_func;
using namespace string_utils;

namespace smr {
void read_fam_file(BedData* bdata, const std::string& famfile) {
  bdata->autosome_num_ = 22;
  std::ifstream ifs_fam(famfile.c_str());
  if (!ifs_fam) throw std::runtime_error("Error: can not open the file [" + famfile + "] to read.");
  std::cout << "Reading PLINK FAM file from [" + famfile + "]." << std::endl;

  std::string buf;
  bdata->fid_.clear();
  bdata->pid_.clear();
  bdata->fa_id_.clear();
  bdata->mo_id_.clear();
  bdata->sex_.clear();
  bdata->pheno_.clear();
  while (ifs_fam) {
    ifs_fam >> buf;
    if (ifs_fam.eof()) break;
    bdata->fid_.push_back(buf);
    ifs_fam >> buf;
    bdata->pid_.push_back(buf);
    ifs_fam >> buf;
    bdata->fa_id_.push_back(buf);
    ifs_fam >> buf;
    bdata->mo_id_.push_back(buf);
    ifs_fam >> buf;
    bdata->sex_.push_back(atoi(buf.c_str()));
    ifs_fam >> buf;
    bdata->pheno_.push_back(atoi(buf.c_str()));
  }
  ifs_fam.clear();
  ifs_fam.close();
  bdata->indi_num_ = bdata->fid_.size();
  std::cout << bdata->indi_num_ << " individuals to be included from [" + famfile + "]." << std::endl;

  // Initialize _keep
  bdata->keep_.clear();
  bdata->keep_.resize(bdata->indi_num_);
  bdata->id_map_.clear();
  int size = 0;
  for (int i = 0; i < bdata->indi_num_; i++) {
    bdata->keep_[i] = i;
    bdata->id_map_.emplace(bdata->fid_[i] + ":" + bdata->pid_[i], i);
    if (size == bdata->id_map_.size())
      throw std::runtime_error("Error: Duplicate individual ID found: \"" + bdata->fid_[i] + "\t" + bdata->pid_[i] +
                               "\".");
    size = bdata->id_map_.size();
  }
}

void update_bim(BedData* bdata, std::vector<int>& rsnp) {
  int i = 0;

  // update bim information
  std::vector<int> chr_buf, bp_buf;
  std::vector<std::string> a1_buf, a2_buf, ref_A_buf, other_A_buf;
  std::vector<std::string> snp_name_buf;
  std::vector<double> genet_dst_buf, impRsq_buf;
  for (i = 0; i < bdata->snp_num_; i++) {
    if (!rsnp[i]) continue;
    chr_buf.push_back(bdata->chr_[i]);
    snp_name_buf.push_back(bdata->snp_name_[i]);
    genet_dst_buf.push_back(bdata->genet_dst_[i]);
    bp_buf.push_back(bdata->bp_[i]);
    a1_buf.push_back(bdata->allele1_[i]);
    a2_buf.push_back(bdata->allele2_[i]);
    ref_A_buf.push_back(bdata->ref_a_[i]);
    other_A_buf.push_back(bdata->other_a_[i]);
    if (bdata->imp_rsq_.size() > 0) impRsq_buf.push_back(bdata->imp_rsq_[i]);
  }
  bdata->chr_.clear();
  bdata->snp_name_.clear();
  bdata->genet_dst_.clear();
  bdata->bp_.clear();
  bdata->allele1_.clear();
  bdata->allele2_.clear();
  bdata->ref_a_.clear();
  bdata->other_a_.clear();
  bdata->imp_rsq_.clear();
  bdata->chr_ = chr_buf;
  bdata->snp_name_ = snp_name_buf;
  bdata->genet_dst_ = genet_dst_buf;
  bdata->bp_ = bp_buf;
  bdata->allele1_ = a1_buf;
  bdata->allele2_ = a2_buf;
  bdata->ref_a_ = ref_A_buf;
  bdata->other_a_ = other_A_buf;
  bdata->imp_rsq_ = impRsq_buf;
  bdata->snp_num_ = bdata->chr_.size();
  bdata->include_.clear();
  bdata->include_.resize(bdata->snp_num_);
  bdata->snp_name_map_.clear();

  for (i = 0; i < bdata->snp_num_; i++) {
    bdata->include_[i] = i;
    bdata->snp_name_map_.emplace(bdata->snp_name_[i], i);
  }
}

void update_fam(BedData* bdata, std::vector<int>& rindi) {
  // update fam information
  int i = 0;
  std::vector<std::string> fid_buf, pid_buf, fa_id_buf, mo_id_buf;
  std::vector<int> sex_buf;
  std::vector<double> pheno_buf;
  for (i = 0; i < bdata->indi_num_; i++) {
    if (!rindi[i]) continue;
    fid_buf.push_back(bdata->fid_[i]);
    pid_buf.push_back(bdata->pid_[i]);
    fa_id_buf.push_back(bdata->fa_id_[i]);
    mo_id_buf.push_back(bdata->mo_id_[i]);
    sex_buf.push_back(bdata->sex_[i]);
    pheno_buf.push_back(bdata->pheno_[i]);
  }
  bdata->fid_.clear();
  bdata->pid_.clear();
  bdata->fa_id_.clear();
  bdata->mo_id_.clear();
  bdata->sex_.clear();
  bdata->pheno_.clear();
  bdata->fid_ = fid_buf;
  bdata->pid_ = pid_buf;
  bdata->fa_id_ = fa_id_buf;
  bdata->mo_id_ = mo_id_buf;
  bdata->sex_ = sex_buf;
  bdata->pheno_ = pheno_buf;

  bdata->indi_num_ = bdata->fid_.size();
  bdata->keep_.clear();
  bdata->keep_.resize(bdata->indi_num_);
  bdata->id_map_.clear();
  for (i = 0; i < bdata->indi_num_; i++) {
    bdata->keep_[i] = i;
    bdata->id_map_.emplace(bdata->fid_[i] + ":" + bdata->pid_[i], i);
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
  bdata->chr_.clear();
  bdata->snp_name_.clear();
  bdata->genet_dst_.clear();
  bdata->bp_.clear();
  bdata->allele1_.clear();
  bdata->allele2_.clear();
  while (ifs_bim) {
    ifs_bim >> ibuf;
    if (ifs_bim.eof()) break;
    bdata->chr_.push_back(ibuf);
    ifs_bim >> str_buf;
    bdata->snp_name_.push_back(str_buf);
    ifs_bim >> dbuf;
    bdata->genet_dst_.push_back(dbuf);
    ifs_bim >> ibuf;
    bdata->bp_.push_back(ibuf);
    ifs_bim >> cbuf;
    string_utils::to_upper(cbuf);
    bdata->allele1_.push_back(cbuf);
    ifs_bim >> cbuf;
    string_utils::to_upper(cbuf);
    bdata->allele2_.push_back(cbuf);
  }
  ifs_bim.close();
  bdata->snp_num_ = bdata->chr_.size();
  // by default, allele1 is ref allele
  bdata->ref_a_ = bdata->allele1_;
  bdata->other_a_ = bdata->allele2_;
  std::cout << bdata->snp_num_ << " SNPs to be included from [" + bimfile + "]." << std::endl;

  // Initialize _include
  bdata->include_.clear();
  bdata->include_.resize(bdata->snp_num_);
  bdata->snp_name_map_.clear();

  for (int i = 0; i < bdata->snp_num_; i++) {
    bdata->include_[i] = i;
    if (bdata->containsSNP(bdata->snp_name_[i])) {
      std::stringstream ss;
      ss << bdata->snp_name_[i] << "_" << i + 1;
      fmt::println("Warning: Duplicated SNP ID '{}' has been changed to '{}'.", bdata->snp_name_[i], ss.str());
      bdata->snp_name_[i] = ss.str();
    }
    bdata->snp_name_map_.emplace(bdata->snp_name_[i], i);
  }
}

// some code are adopted from PLINK with modifications
void read_bed_file(BedData* bdata, const std::string& bedfile) {
  int i = 0, j = 0;

  // Flag for reading individuals and SNPs
  std::vector<int> rindi, rsnp;
  // get_rindi
  rindi.clear();
  rindi.resize(bdata->indi_num_);
  for (int i = 0; i < bdata->indi_num_; i++) {
    if (bdata->id_map_.find(bdata->fid_[i] + ":" + bdata->pid_[i]) != bdata->id_map_.end()) rindi[i] = 1;
    else rindi[i] = 0;
  }
  // get_rsnp
  rsnp.clear();
  rsnp.resize(bdata->snp_num_);
  for (int i = 0; i < bdata->snp_num_; i++) {
    if (bdata->containsSNP(bdata->snp_name_[i])) rsnp[i] = 1;
    else rsnp[i] = 0;
  }

  if (bdata->include_.size() == 0) throw std::runtime_error("Error: No SNP is retained for analysis.");
  if (bdata->keep_.size() == 0) throw std::runtime_error("Error: No individual is retained for analysis.");

  const std::size_t num_kept_snps = bdata->include_.size();
  const std::size_t num_kept_indis = bdata->keep_.size();
  const std::size_t packed_kept_bytes = (num_kept_indis + 3) / 4;
  bdata->snp_1_.clear();
  bdata->snp_2_.clear();
  bdata->packed_bytes_per_snp_ = packed_kept_bytes;
  bdata->packed_bed_.assign(num_kept_snps * packed_kept_bytes, 0);

  // Read one packed SNP row at a time. When all individuals are kept, copy the
  // raw PLINK BED row directly without bit-unpacking; otherwise compact only
  // kept individuals into the 2-bit packed buffer.
  const std::streamsize bytes_per_snp = (bdata->indi_num_ + 3) / 4;
  std::vector<unsigned char> packed_row(bytes_per_snp);
  std::vector<int> kept_indices;
  kept_indices.reserve(num_kept_indis);
  for (i = 0; i < bdata->indi_num_; ++i) {
    if (rindi[i]) kept_indices.push_back(i);
  }
  const bool keep_all_indis = (kept_indices.size() == static_cast<std::size_t>(bdata->indi_num_));
  std::fstream BIT(bedfile.c_str(), std::ios::in | std::ios::binary);
  if (!BIT) throw std::runtime_error("Error: can not open the file [" + bedfile + "] to read.");
  std::cout << "Reading PLINK BED file from [" + bedfile + "] in SNP-major format ..." << std::endl;
  unsigned char bed_magic[3] = {0, 0, 0};
  BIT.read(reinterpret_cast<char*>(bed_magic), 3);
  if (!BIT || bed_magic[0] != 0x6C || bed_magic[1] != 0x1B || bed_magic[2] != 0x01)
    throw std::runtime_error("Error: [" + bedfile + "] is not a valid PLINK BED file in SNP-major format.");
  int snp_indx = 0;
  for (j = 0; j < bdata->snp_num_; ++j) {
    if (!rsnp[j]) {
      BIT.seekg(bytes_per_snp, std::ios::cur);
      if (!BIT) throw std::runtime_error("Error: problem with the BED file ... has the FAM/BIM file been changed?");
      continue;
    }
    std::uint8_t* dst_row = bdata->packed_bed_.data() + static_cast<std::size_t>(snp_indx) * packed_kept_bytes;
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
  std::cout << "Genotype data for " << bdata->keep_.size() << " individuals and " << bdata->include_.size()
            << " SNPs to be included from [" + bedfile + "]." << std::endl;

  update_fam(bdata, rindi);
  update_bim(bdata, rsnp);
}

void keep_indi(BedData* bdata, const std::string& indi_list_file) {
  std::vector<std::string> indi_list;
  read_indi_list(indi_list_file, indi_list);
  update_id_map_kp(indi_list, bdata->id_map_, bdata->keep_);
  std::cout << bdata->keep_.size() << " individuals are kept from [" + indi_list_file + "]." << std::endl;
}

void remove_indi(BedData* bdata, const std::string& indi_list_file) {
  std::vector<std::string> indi_list;
  read_indi_list(indi_list_file, indi_list);
  int prev_size = bdata->keep_.size();
  update_id_map_rm(indi_list, bdata->id_map_, bdata->keep_);
  std::cout << prev_size - bdata->keep_.size()
            << " individuals are removed from [" + indi_list_file + "] and there are " << bdata->keep_.size()
            << " individuals remaining." << std::endl;
}

void extract_region_bp(BedData* bdata, int chr, int fromkb, int tokb) {
  int frombp = fromkb * 1000;
  int tobp = tokb * 1000;
  std::vector<std::string> snplist;
  for (int i = 0; i < bdata->include_.size(); i++) {
    int j = bdata->include_[i];
    if (bdata->chr_[j] == chr && bdata->bp_[j] <= tobp && bdata->bp_[j] >= frombp)
      snplist.push_back(bdata->snp_name_[j]);
  }
  if (snplist.empty()) throw std::runtime_error("Error: on SNP found in this region.");
  update_id_map_kp(snplist, bdata->snp_name_map_, bdata->include_);
  std::cout << bdata->include_.size() << " SNPs are extracted from SNP BP: " << fromkb << "Kb" << "to SNP BP: " << tokb
            << "Kb." << std::endl;
}

void extract_snp(BedData* bdata, int chr) {
  std::vector<std::string> snplist;
  for (int i = 0; i < bdata->include_.size(); i++) {
    int j = bdata->include_[i];
    if (bdata->chr_[j] == chr) snplist.push_back(bdata->snp_name_[j]);
  }
  if (snplist.empty()) throw std::runtime_error("Error: on SNP found in this region.");
  update_id_map_kp(snplist, bdata->snp_name_map_, bdata->include_);
  std::cout << bdata->include_.size() << " SNPs are extracted from chromosome " << chr << "." << std::endl;
}

void extract_snp(BedData* bdata, const std::string& snplistfile) {
  std::vector<std::string> snplist;
  std::string msg = "SNPs";
  read_msg_list(snplistfile, snplist, msg);
  update_id_map_kp(snplist, bdata->snp_name_map_, bdata->include_);
  std::cout << bdata->include_.size() << " SNPs are extracted from [" + snplistfile + "]." << std::endl;
}

void exclude_snp(BedData* bdata, const std::string& snplistfile) {
  std::vector<std::string> snplist;
  std::string msg = "SNPs";
  read_msg_list(snplistfile, snplist, msg);
  int prev_size = bdata->include_.size();
  update_id_map_rm(snplist, bdata->snp_name_map_, bdata->include_);
  std::cout << prev_size - bdata->include_.size() << " SNPs are excluded from [" + snplistfile + "] and there are "
            << bdata->include_.size() << " SNPs remaining." << std::endl;
}

void mu_func(BedData* bdata, int j, const std::vector<double>& fac) {
  double fcount = 0.0, mu_acc = 0.0;
  const int snp_idx = bdata->include_[j];
  const bool flip = (bdata->allele2_[snp_idx] == bdata->ref_a_[snp_idx]);
  if (bdata->has_packed_bed()) {
    const std::uint8_t* packed =
        bdata->packed_bed_.data() + static_cast<std::size_t>(snp_idx) * bdata->packed_bytes_per_snp_;
    const double dosage_lut[4] = {flip ? 0.0 : 2.0, -1.0, 1.0, flip ? 2.0 : 0.0};
    const std::size_t keep_count = bdata->keep_.size();
    for (std::size_t i = 0; i < keep_count; ++i) {
      const int indi_idx = bdata->keep_[i];
      const unsigned int code = (packed[indi_idx >> 2] >> (2 * (indi_idx & 3))) & 0x3U;
      if (code != 1U) {
        mu_acc += fac[i] * dosage_lut[code];
        fcount += fac[i];
      }
    }
  } else {
    const auto& snp_row1 = bdata->snp_1_[snp_idx];
    const auto& snp_row2 = bdata->snp_2_[snp_idx];
    for (size_t i = 0; i < bdata->keep_.size(); i++) {
      int indi_idx = bdata->keep_[i];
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

  if (fcount > 0.0) bdata->mu_[snp_idx] = mu_acc / fcount;
}

void calcu_mu(BedData* bdata, bool ssq_flag) {
  std::vector<double> auto_fac(bdata->keep_.size()), xfac(bdata->keep_.size()), fac(bdata->keep_.size());
  for (size_t i = 0; i < bdata->keep_.size(); i++) {
    auto_fac[i] = 1.0;
    if (bdata->sex_[bdata->keep_[i]] == 1) xfac[i] = 0.5;
    else if (bdata->sex_[bdata->keep_[i]] == 2) xfac[i] = 1.0;
    fac[i] = 0.5;
  }

  std::cout << "Calculating allele frequencies ..." << std::endl;
  bdata->mu_.clear();
  bdata->mu_.resize(bdata->snp_num_);

  #pragma omp parallel for
  for (size_t j = 0; j < bdata->include_.size(); j++) {
    if (bdata->is_autosome(bdata->chr_[bdata->include_[j]])) mu_func(bdata, j, auto_fac);
    else if (bdata->is_x(bdata->chr_[bdata->include_[j]])) mu_func(bdata, j, xfac);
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
  if (bdata->mu_.empty()) calcu_mu(bdata);

  const int n = static_cast<int>(bdata->keep_.size());
  const int m = static_cast<int>(snp_indx.size());
  std::vector<double> sd_snp(m);  // per-SNP sum of squared z, later converted to the 1/sd scale factor

  X.resize(n, m);
  #pragma omp parallel for schedule(static)
  for (int j = 0; j < m; j++) {
    const int snp_idx = bdata->include_[snp_indx[j]];                        // raw SNP index of the j-th selected SNP
    const bool flip = (bdata->allele1_[snp_idx] != bdata->ref_a_[snp_idx]);  // count the other allele's dosage
    const double mu = bdata->mu_[snp_idx];                                   // mean dosage of this SNP
    double sd = 0.0;                                                         // sum of squared z for this SNP
    float* col_out = X.col(j).data();
    if (bdata->has_packed_bed()) {
      const std::uint8_t* packed =
          bdata->packed_bed_.data() + static_cast<std::size_t>(snp_idx) * bdata->packed_bytes_per_snp_;
      const float centered_lut[4] = {
          static_cast<float>((flip ? 0.0 : 2.0) - mu),
          0.0f,
          static_cast<float>(1.0 - mu),
          static_cast<float>((flip ? 2.0 : 0.0) - mu),
      };
      for (int i = 0; i < n; i++) {
        const int indi_idx = bdata->keep_[i];
        const unsigned int code = (packed[indi_idx >> 2] >> (2 * (indi_idx & 3))) & 0x3U;
        const float val = centered_lut[code];
        col_out[i] = val;
        sd += val * val;
      }
    } else {
      const auto& snp_row1 = bdata->snp_1_[snp_idx];
      const auto& snp_row2 = bdata->snp_2_[snp_idx];
      for (int i = 0; i < n; i++) {
        const int indi_idx = bdata->keep_[i];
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
  const std::size_t n = bdata->keep_.size();
  if (resize) x.resize(n);
  const int snp_idx = bdata->include_[j];                                  // raw SNP index of the selected SNP
  const bool flip = (bdata->allele1_[snp_idx] != bdata->ref_a_[snp_idx]);  // count the other allele's dosage
  const double mu = bdata->mu_[snp_idx];                                   // mean dosage of this SNP
  double sd_snp = 0.0;                                                     // sum of squared z for this SNP
  float* out = x.data();
  if (bdata->has_packed_bed()) {
    const std::uint8_t* packed =
        bdata->packed_bed_.data() + static_cast<std::size_t>(snp_idx) * bdata->packed_bytes_per_snp_;
    const float centered_lut[4] = {
        static_cast<float>((flip ? 0.0 : 2.0) - mu),
        0.0f,
        static_cast<float>(1.0 - mu),
        static_cast<float>((flip ? 2.0 : 0.0) - mu),
    };
    for (std::size_t i = 0; i < n; ++i) {
      const int indi_idx = bdata->keep_[i];
      const unsigned int code = (packed[indi_idx >> 2] >> (2 * (indi_idx & 3))) & 0x3U;
      const float val = centered_lut[code];
      out[i] = val;
      sd_snp += val * val;
    }
  } else {
    const auto& snp_row1 = bdata->snp_1_[snp_idx];
    const auto& snp_row2 = bdata->snp_2_[snp_idx];
    for (std::size_t i = 0; i < n; ++i) {
      const int indi_idx = bdata->keep_[i];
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
  for (int i = 0; i < binfo->include_.size(); i++) {
    std::string chrstr;
    if (binfo->chr_[binfo->include_[i]] == 23) chrstr = "X";
    else if (binfo->chr_[binfo->include_[i]] == 24) chrstr = "Y";
    else chrstr = atosm(binfo->chr_[binfo->include_[i]]);
    std::string freqstr;
    if (binfo->mu_.empty()) freqstr = "NA";
    else freqstr = atos(binfo->mu_[binfo->include_[i]] / 2);
    std::string str = chrstr + '\t' + binfo->snp_name_[binfo->include_[i]] + '\t' + atos(0) + '\t' +
                      atosm(binfo->bp_[binfo->include_[i]]) + '\t' + binfo->allele1_[binfo->include_[i]] + '\t' +
                      binfo->allele2_[binfo->include_[i]] + '\t' + freqstr + '\n';
    if (fputs_checked(str.c_str(), efile)) {
      printf("ERROR: in writing file %s .\n", epiName.c_str());
    }
  }
  fclose(efile);
  printf("%ld SNPs have been saved in the file %s .\n", binfo->include_.size(), epiName.c_str());
}

void filter_snp_maf(BedData* bdata, double maf) {
  if (bdata->mu_.empty()) calcu_mu(bdata);

  std::cout << "Pruning SNPs with MAF > " << maf << " ..." << std::endl;
  std::unordered_map<std::string, int> id_map_buf(bdata->snp_name_map_);
  std::unordered_map<std::string, int>::iterator iter, end = id_map_buf.end();
  int prev_size = bdata->include_.size();
  double fbuf = 0.0;
  bdata->include_.clear();
  bdata->snp_name_map_.clear();
  for (iter = id_map_buf.begin(); iter != end; iter++) {
    fbuf = bdata->mu_[iter->second] * 0.5;
    if (fbuf <= maf || (1.0 - fbuf) <= maf) continue;
    bdata->snp_name_map_.insert(*iter);
    bdata->include_.push_back(iter->second);
  }
  if (bdata->include_.size() == 0) throw std::runtime_error("Error: No SNP is retained for analysis.");
  else {
    std::stable_sort(bdata->include_.begin(), bdata->include_.end());
    std::cout << "After pruning SNPs with MAF > " << maf << ", there are " << bdata->include_.size() << " SNPs ("
              << prev_size - bdata->include_.size() << " SNPs with MAF < " << maf << ")." << std::endl;
  }
}

void extract_snp_kb(BedData* bdata, std::string rsnames, int windInKb) {
  auto iter = bdata->snp_name_map_.find(rsnames);
  if (iter == bdata->snp_name_map_.end()) {
    printf("ERROR: Can't find SNP %s.\n", rsnames.c_str());
    exit(EXIT_FAILURE);
  }
  long idx = iter->second;
  int snpbp = bdata->bp_[idx];
  int snpchr = bdata->chr_[idx];
  int upbound = snpbp + windInKb * 1000;
  int tmpint = snpbp - windInKb * 1000;
  int lowbound = tmpint > 0 ? tmpint : 0;
  std::vector<std::string> snplist;
  for (int i = 0; i < bdata->include_.size(); i++) {
    tmpint = bdata->include_[i];
    if (bdata->chr_[tmpint] == snpchr && bdata->bp_[tmpint] >= lowbound && bdata->bp_[tmpint] <= upbound)
      snplist.push_back(bdata->snp_name_[tmpint]);
  }
  update_id_map_kp(snplist, bdata->snp_name_map_, bdata->include_);
  printf("%ld SNPs including %s are extracted.\n", bdata->include_.size(), rsnames.c_str());
}
}  // namespace smr
