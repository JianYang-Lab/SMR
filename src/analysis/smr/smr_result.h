#pragma once

#include <string>

namespace smr {

struct SmrResult {
  std::string probe_id_;
  int probe_chr_;
  std::string gene_;
  int probe_bp_;
  std::string snp_;
  int snp_chr_;
  int snp_bp_;
  std::string a1_;
  std::string a2_;
  float freq_;
  float b_gwas_;
  float se_gwas_;
  double p_gwas_;
  float b_eqtl_;
  float se_eqtl_;
  double p_eqtl_;
  float b_smr_;
  float se_smr_;
  double p_smr_;
  double p_het_;
  int nsnp_;
  char orien_;
  double p_ssmr_;
};

}  // namespace smr
