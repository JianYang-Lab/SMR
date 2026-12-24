// GWAS summary text reader interface.

#pragma once

#include <cstdint>
#include <string>
#include <unordered_map>
#include <vector>

namespace smr {

struct GwasData {
  long snp_num_;
  std::vector<std::string> snp_name_;
  std::vector<int> snp_bp_;
  std::vector<std::string> allele_1_;
  std::vector<std::string> allele_2_;
  std::vector<double> freq_;
  std::vector<double> byz_;
  std::vector<double> seyz_;
  std::vector<double> pvalue_;
  std::vector<std::uint32_t> spl_size_;
  std::vector<int> include_;
  std::unordered_map<std::string, int> snp_name_map_;

  void reset() {
    snp_num_ = 0;
    include_.clear();
    snp_name_map_.clear();
    snp_name_.clear();
    snp_bp_.clear();
    allele_1_.clear();
    allele_2_.clear();
    freq_.clear();
    byz_.clear();
    seyz_.clear();
    pvalue_.clear();
    spl_size_.clear();
  }

  bool containsSNP(const std::string& snp_name) const { return snp_name_map_.find(snp_name) != snp_name_map_.end(); }
};

void read_gwas_data(GwasData* gdata, char* gwasFileName, bool enableGwasComments = false);
void free_gwas_data(GwasData* gdata);
void update_gwas(GwasData* gdata);

}  // namespace smr
