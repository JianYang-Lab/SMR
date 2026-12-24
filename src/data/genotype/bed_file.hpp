//
//  bed_file.hpp
//  SMR_CPP
//
//  Created by Futao Zhang on 5/07/2018.
//  Copyright © 2018 Futao Zhang. All rights reserved.
//

#pragma once

#include <cstdint>
#include <string>
#include <unordered_map>
#include <vector>

#include <Eigen/Eigen>

using namespace Eigen;

namespace smr {
// PLINK binary genotype data (bed/bim/fam) in Struct-of-Arrays layout:
// every vector below is indexed by SNP index k or individual index i.
struct BedData {
  // bim file
  int autosome_num_;      // number of autosomes (22 for human); 1..22 = autosomes, 23 = X, 24 = Y, 25 = XY, 26 = MT
  std::vector<int> chr_;  // chromosome code per SNP (PLINK coding above)
  std::vector<std::string> snp_name_;
  std::unordered_map<std::string, int> snp_name_map_;  // SNP rs ID -> SNP index

  std::vector<double> genet_dst_;  // genetic distance (bim col 3); passed through to output files, not used in analysis
  std::vector<int> bp_;            // base-pair position per SNP
  std::vector<std::string> allele1_;  // A1 from the .bim file: the coded (effect) allele,
                                      // unchanged after load (used for output)
  std::vector<std::string> allele2_;  // A2 from the .bim file: the other allele, unchanged after load
  std::vector<std::string> ref_a_;    // reference allele (dosages are counted for this allele);
                                      // initialized as _allele1, swapped with _other_A by allele_check
                                      // to match the summary data's coded allele
  std::vector<std::string> other_a_;  // the allele paired with _ref_A; initialized as _allele2,
                                      // swapped together with _ref_A
  int snp_num_;                       // total number of SNPs in the .bim file
  std::vector<int> include_;          // indices of SNPs retained for analysis (subset of [0, _snp_num), maintained by
                                      // extract/exclude/filter ops)
  VectorXd maf_;                      // allele frequencies per SNP (used by plot paths; analysis uses _mu/2 instead)

  // fam file
  std::vector<std::string> fid_;                 // family ID per individual (fam col 1)
  std::vector<std::string> pid_;                 // individual ID per individual (fam col 2)
  std::unordered_map<std::string, int> id_map_;  // "<fam_id>:<iid>" to individual index
  std::vector<std::string> fa_id_;               // paternal ID per individual (fam col 3)
  std::vector<std::string> mo_id_;               // maternal ID per individual (fam col 4)
  std::vector<int> sex_;       // sex code per individual (fam col 5): 1 = male, 2 = female, other = unknown; used for X
                               // dosage weighting in calcu_mu
  std::vector<double> pheno_;  // phenotype value per individual (fam col 6); parsed but not used by SMR analyses
  int indi_num_;               // total number of individuals in the .fam file
  std::vector<int> keep_;      // individual indices, initialized in the read_fam_file()

  // bed file
  std::vector<std::vector<bool>> snp_1_;  // packed genotype bitplane 1: _snp_1[k][i]
  std::vector<std::vector<bool>>
      snp_2_;  // packed genotype bitplane 2: _snp_2[k][i]; (snp1,snp2): 00 = BB, 01 = het, 11 = AA, 10 = missing
  // Compact 2-bit packed SNP-major genotypes (matching PLINK BED layout, 4 individuals per byte,
  // stored contiguously for kept individuals in _keep order when populated by read_bed_file).
  // Byte code per individual (2 bits): 0=homA1(dosage 2), 1=missing, 2=het(dosage 1), 3=homA2(dosage 0).
  std::vector<std::uint8_t> packed_bed_;
  std::size_t packed_bytes_per_snp_ = 0;

  bool has_packed_bed() const { return packed_bytes_per_snp_ > 0 && !packed_bed_.empty(); }

  // imputed data
  std::vector<std::vector<float>> geno_dose_;  // imputed dosage matrix [snp][individual] (populated by the imputed-data
                                               // reader; unused by current analysis paths)
  std::vector<double> imp_rsq_;                 // imputation quality score (R^2) per SNP

  // the mean dosage of SNP k over kept, non-missing individuals
  std::vector<double> mu_;

  bool containsSNP(const std::string& snp) const { return snp_name_map_.find(snp) != snp_name_map_.end(); }
  bool is_autosome(int chr) const { return chr >= 1 && chr <= autosome_num_; }
  bool is_x(int chr) const { return chr == autosome_num_ + 1; }
};

void filter_snp_maf(BedData* bdata, double maf);
void calcu_mu(BedData* bdata, bool ssq_flag = false);
void read_fam_file(BedData* bdata, const std::string& famfile);
void update_bim(BedData* bdata, std::vector<int>& rsnp);
void update_fam(BedData* bdata, std::vector<int>& rindi);
void read_bim_file(BedData* bdata, const std::string& bimfile);
void read_bed_file(BedData* bdata, const std::string& bedfile);
void keep_indi(BedData* bdata, const std::string& indi_list_file);
void remove_indi(BedData* bdata, const std::string& indi_list_file);
void extract_region_bp(BedData* bdata, int chr, int fromkb, int tokb);
void extract_snp(BedData* bdata, const std::string& snplistfile);
void extract_snp(BedData* bdata, int chr);
void exclude_snp(BedData* bdata, const std::string& snplistfile);
void mu_func(BedData* bdata, int j, const std::vector<double>& fac);
bool make_geno_zscore_matrix(BedData* bdata, MatrixXf& X, std::vector<int>& snp_indx);
void make_geno_zscore_vec(BedData* bdata, int j, VectorXf& x, bool resize);
void init_zwin(BedData* bdata, MatrixXf& zwin, long snpnum);
void write_smr_esi(char* outFileName, BedData* binfo);
void extract_snp_kb(BedData* bdata, std::string rsnames, int windInKb);
}  // namespace smr
