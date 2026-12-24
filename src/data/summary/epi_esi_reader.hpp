// ESI and EPI summary metadata reader interface.

#pragma once

#include <cstdint>
#include <string>
#include <unordered_map>
#include <vector>

namespace smr {

struct EqtlData {
  std::vector<int> esi_chr_;
  std::vector<std::string> esi_rs_;
  std::vector<int> esi_gd_;
  std::vector<int> esi_bp_;
  std::vector<std::string> esi_allele1_;
  std::vector<std::string> esi_allele2_;
  std::vector<int> esi_include_;  // snp indices (lineNum in *.esi file), initialized in the readesi
  std::unordered_map<std::string, int> snp_name_map_;

  std::vector<float> esi_freq_;

  std::vector<int> epi_chr_;
  std::vector<std::string> epi_prb_id_;
  std::vector<int> epi_gd_;
  std::vector<int> epi_bp_;
  std::vector<std::string> epi_gene_;
  std::vector<char> epi_orien_;
  // initialized in the readepi, probe_idx
  std::vector<int> include_;
  std::unordered_map<std::string, int> probe_name_map_;
  /* if no probe sequence region input, its size should be 0.
     for the probe not for probe sequence file, the value should be
     std::set as -9, no technical eQTL would be removed from this probe.
   */
  std::vector<int> epi_start_;
  std::vector<int> epi_end_;

  // for sparse
  std::vector<std::uint64_t> cols_;
  std::vector<std::uint32_t> rowid_;  // index of snp in _esi_include
  std::vector<float> val_;
  // for dense
  std::vector<std::vector<float>> bxz_;  // first dimension is probe, second is snp
  std::vector<std::vector<float>> sexz_;

  std::uint64_t prob_num_;
  std::uint64_t snp_num_;
  std::uint64_t val_num_;
  bool esi_position_sorted_ = false;

  void detect_esi_position_order() {
    esi_position_sorted_ = true;
    for (size_t i = 1; i < esi_chr_.size(); ++i) {
      if (esi_chr_[i - 1] > esi_chr_[i] ||
          (esi_chr_[i - 1] == esi_chr_[i] && esi_bp_[i - 1] > esi_bp_[i])) {
        esi_position_sorted_ = false;
        break;
      }
    }
  }

  void reset_esi() {
    esi_chr_.clear();
    esi_rs_.clear();
    esi_gd_.clear();
    esi_bp_.clear();
    esi_allele1_.clear();
    esi_allele2_.clear();
    esi_include_.clear();
    snp_name_map_.clear();
    esi_freq_.clear();
    esi_position_sorted_ = false;
  }

  void reset_epi() {
    epi_chr_.clear();
    epi_prb_id_.clear();
    epi_gd_.clear();
    epi_bp_.clear();
    epi_gene_.clear();
    epi_orien_.clear();
    include_.clear();
    probe_name_map_.clear();
  }

  void reset_besd_sparse() {
    cols_.clear();
    rowid_.clear();
    val_.clear();
    val_num_ = 0;
  }

  void reset_besd_dense() {
    bxz_.clear();
    sexz_.clear();
  }

  bool containsSNP(const std::string& snp_name) const { return snp_name_map_.find(snp_name) != snp_name_map_.end(); }
};

void read_esi_file(EqtlData* eqtlinfo, const std::string& esifile, bool prtscr = true);
void read_esi_file_by_chr(EqtlData* eqtlinfo, const std::string& esifile, int snpchr, bool prtscr = true);
void read_epi_file(EqtlData* eqtlinfo, const std::string& epifile, bool prtscr = true);

}  // namespace smr
