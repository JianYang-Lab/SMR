#include "analysis/smr/smr_workspace.hpp"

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

#include "infra/comm_func.hpp"
#include "SMR_data.hpp"
#include "infra/distributions.hpp"
#include "infra/string_utils.hpp"
#include "error_codes.hpp"
#include "linalg/DenseSolvers.h"
#include "linalg/ExecutionContext.hpp"
#include "linalg/Syrk.h"

using namespace comm_func;
using namespace distributions;
using namespace string_utils;

namespace smr {

void init_smr_wk(SmrWorkspace* smrwk) {
  smrwk->bxz_.clear(), smrwk->sexz_.clear(), smrwk->cur_id_.clear(), smrwk->rs_.clear(), smrwk->snpchrom_.clear(),
      smrwk->byz_.clear();
  smrwk->seyz_.clear(), smrwk->pyz_.clear(), smrwk->bpsnp_.clear(), smrwk->allele1_.clear(), smrwk->allele2_.clear(),
      smrwk->freq_.clear(), smrwk->zxz_.clear();
}
std::pair<int, int> dense_snp_window(const EqtlData* esdata, int chromosome, std::int64_t lower_bp,
                                             std::int64_t upper_bp) {
  const int count = static_cast<int>(esdata->esi_chr_.size());
  if (!esdata->esi_position_sorted_) return {0, count};

  int left = 0;
  int right = count;
  while (left < right) {
    const int mid = left + (right - left) / 2;
    if (esdata->esi_chr_[mid] < chromosome) left = mid + 1;
    else right = mid;
  }
  const int chr_begin = left;
  right = count;
  while (left < right) {
    const int mid = left + (right - left) / 2;
    if (esdata->esi_chr_[mid] <= chromosome) left = mid + 1;
    else right = mid;
  }
  const int chr_end = left;

  left = chr_begin;
  right = chr_end;
  while (left < right) {
    const int mid = left + (right - left) / 2;
    if (esdata->esi_bp_[mid] < lower_bp) left = mid + 1;
    else right = mid;
  }
  const int begin = left;
  right = chr_end;
  while (left < right) {
    const int mid = left + (right - left) / 2;
    if (esdata->esi_bp_[mid] <= upper_bp) left = mid + 1;
    else right = mid;
  }
  return {begin, left};
}
long fill_smr_wk(BedData* bdata, GwasData* gdata, EqtlData* esdata, SmrWorkspace* smrwk, const char* refSNP, int lowerbp,
                 int upperbp, bool heidioffFlag) {
  int i = smrwk->cur_prbidx_;
  long maxid = -9;
  if (esdata->rowid_.empty()) {
    const auto window = esdata->epi_chr_[i] == smrwk->cur_chr_
                            ? dense_snp_window(esdata, smrwk->cur_chr_, lowerbp, upperbp)
                            : std::pair<int, int>{0, 0};
    for (int j = window.first; j < window.second;
         ++j)  // bdata._include.size() == esdata._esi_include.size() == gdata._include.size()
    {
      if (fabs(esdata->sexz_[i][j] + 9) > 1e-6) {
        int snpbp = esdata->esi_bp_[j];
        int snpchr = esdata->esi_chr_[j];
        if (snpchr == esdata->epi_chr_[i] && snpchr == smrwk->cur_chr_ && snpbp >= lowerbp && snpbp <= upperbp) {
          smrwk->bxz_.push_back(esdata->bxz_[i][j]);
          smrwk->sexz_.push_back(esdata->sexz_[i][j]);
          smrwk->zxz_.push_back(esdata->bxz_[i][j] / esdata->sexz_[i][j]);
          smrwk->byz_.push_back(gdata->byz_[j]);
          smrwk->seyz_.push_back(gdata->seyz_[j]);
          smrwk->pyz_.push_back(gdata->pvalue_[j]);
          smrwk->cur_id_.push_back(j);
          smrwk->rs_.push_back(esdata->esi_rs_[j]);
          smrwk->snpchrom_.push_back(esdata->esi_chr_[j]);
          smrwk->allele1_.push_back(esdata->esi_allele1_[j]);
          smrwk->allele2_.push_back(esdata->esi_allele2_[j]);
          if (refSNP != nullptr && esdata->esi_rs_[j] == std::string(refSNP)) maxid = (smrwk->rs_.size() - 1);
          smrwk->bpsnp_.push_back(esdata->esi_bp_[j]);
          if (!heidioffFlag)
            smrwk->freq_.push_back(bdata->mu_[bdata->include_[j]] /
                                  2);  // for bdata, _include should be used with j, for others, fine.
          else smrwk->freq_.push_back(esdata->esi_freq_[j]);
        }
      }
    }

  } else {
    std::uint64_t beta_start = esdata->cols_[i << 1];
    std::uint64_t se_start = esdata->cols_[1 + (i << 1)];
    std::uint64_t numsnps = se_start - beta_start;
    for (int j = 0; j < numsnps; j++) {
      int ge_rowid = esdata->rowid_[beta_start + j];
      int snpbp = esdata->esi_bp_[ge_rowid];
      int snpchr = esdata->esi_chr_[ge_rowid];

      if (snpchr == esdata->epi_chr_[i] && snpchr == smrwk->cur_chr_ && snpbp >= lowerbp && snpbp <= upperbp) {
        smrwk->bxz_.push_back(esdata->val_[beta_start + j]);
        smrwk->sexz_.push_back(esdata->val_[se_start + j]);
        smrwk->zxz_.push_back(esdata->val_[beta_start + j] / esdata->val_[se_start + j]);
        smrwk->byz_.push_back(gdata->byz_[ge_rowid]);
        smrwk->seyz_.push_back(gdata->seyz_[ge_rowid]);
        smrwk->pyz_.push_back(gdata->pvalue_[ge_rowid]);
        smrwk->cur_id_.push_back(ge_rowid);
        smrwk->rs_.push_back(esdata->esi_rs_[ge_rowid]);
        smrwk->snpchrom_.push_back(esdata->esi_chr_[ge_rowid]);
        smrwk->allele1_.push_back(esdata->esi_allele1_[ge_rowid]);
        smrwk->allele2_.push_back(esdata->esi_allele2_[ge_rowid]);
        if (refSNP != nullptr && esdata->esi_rs_[ge_rowid] == std::string(refSNP)) maxid = (smrwk->rs_.size() - 1);
        smrwk->bpsnp_.push_back(esdata->esi_bp_[ge_rowid]);
        if (!heidioffFlag) smrwk->freq_.push_back(bdata->mu_[bdata->include_[ge_rowid]] / 2);
        else smrwk->freq_.push_back(esdata->esi_freq_[ge_rowid]);
      }
    }
  }
  return maxid;
}
long fill_smr_wk(BedData* bdata, GwasData* gdata, EqtlData* esdata, SmrWorkspace* smrwk, const char* refSNP, int cis_itvl,
                 bool heidioffFlag) {
  int i = smrwk->cur_prbidx_;
  long maxid = -9;
  if (esdata->rowid_.empty()) {
    const auto window = dense_snp_window(esdata, esdata->epi_chr_[i],
                                         static_cast<std::int64_t>(esdata->epi_bp_[i]) - cis_itvl,
                                         static_cast<std::int64_t>(esdata->epi_bp_[i]) + cis_itvl);
    for (int j = window.first; j < window.second;
         ++j)  // bdata._include.size() == esdata._esi_include.size() == gdata._include.size()
    {
      if (fabs(esdata->sexz_[i][j] + 9) > 1e-6) {
        int snpbp = esdata->esi_bp_[j];
        int snpchr = esdata->esi_chr_[j];
        if (snpchr == esdata->epi_chr_[i] && abs(esdata->epi_bp_[i] - snpbp) <= cis_itvl && gdata->seyz_[j] + 9 > 1e-6) {
          if (esdata->epi_start_.size() > 0 && esdata->epi_end_.size() > 0)  // technical eQTLs should be removed
          {
            if (esdata->epi_end_[i] == -9 || snpbp < esdata->epi_start_[i] || snpbp > esdata->epi_end_[i]) {
              smrwk->bxz_.push_back(static_cast<double>(esdata->bxz_[i][j]));
              smrwk->sexz_.push_back(static_cast<double>(esdata->sexz_[i][j]));
              smrwk->zxz_.push_back(static_cast<double>(esdata->bxz_[i][j]) / static_cast<double>(esdata->sexz_[i][j]));
              smrwk->byz_.push_back(gdata->byz_[j]);
              smrwk->seyz_.push_back(gdata->seyz_[j]);
              smrwk->pyz_.push_back(gdata->pvalue_[j]);
              smrwk->cur_id_.push_back(j);
              smrwk->rs_.push_back(esdata->esi_rs_[j]);
              smrwk->snpchrom_.push_back(esdata->esi_chr_[j]);
              smrwk->allele1_.push_back(esdata->esi_allele1_[j]);
              smrwk->allele2_.push_back(esdata->esi_allele2_[j]);
              if (refSNP != nullptr && esdata->esi_rs_[j] == std::string(refSNP)) maxid = (smrwk->rs_.size() - 1);
              smrwk->bpsnp_.push_back(esdata->esi_bp_[j]);
              if (!heidioffFlag)
                smrwk->freq_.push_back(bdata->mu_[bdata->include_[j]] /
                                      2);  // for bdata, _include should be used with j, for others, fine.
              else smrwk->freq_.push_back(esdata->esi_freq_[j]);
            } else {
              printf("Shown below is the technical eQTL and will be excluded from the analysis.\n");
              double z = (esdata->bxz_[i][j] / esdata->sexz_[i][j]);
              double p = pchisq(z * z, 1);
              std::string tmp = atos(esdata->esi_rs_[j]) + "\t" + atos(esdata->esi_chr_[j]) + "\t" +
                                atos(esdata->esi_bp_[j]) + "\t" + atos(esdata->esi_allele1_[j]) + "\t" +
                                atos(esdata->esi_allele2_[j]) + "\t" + atos(esdata->esi_freq_[j]) + "\t" +
                                atos(esdata->epi_prb_id_[i]) + "\t" + atos(esdata->epi_chr_[i]) + "\t" +
                                atos(esdata->epi_bp_[i]) + "\t" + atos(esdata->epi_gene_[i]) + "\t" +
                                atos(esdata->epi_orien_[i]) + "\t" + atos(esdata->bxz_[i][j]) + "\t" +
                                atos(esdata->sexz_[i][j]) + "\t" + dtos(p) + "\n";

              printf("%s\n", tmp.c_str());
            }

          } else {
            smrwk->bxz_.push_back(static_cast<double>(esdata->bxz_[i][j]));
            smrwk->sexz_.push_back(static_cast<double>(esdata->sexz_[i][j]));
            smrwk->zxz_.push_back(static_cast<double>(esdata->bxz_[i][j]) / static_cast<double>(esdata->sexz_[i][j]));
            smrwk->byz_.push_back(gdata->byz_[j]);
            smrwk->seyz_.push_back(gdata->seyz_[j]);
            smrwk->pyz_.push_back(gdata->pvalue_[j]);
            smrwk->cur_id_.push_back(j);
            smrwk->rs_.push_back(esdata->esi_rs_[j]);
            smrwk->snpchrom_.push_back(esdata->esi_chr_[j]);
            smrwk->allele1_.push_back(esdata->esi_allele1_[j]);
            smrwk->allele2_.push_back(esdata->esi_allele2_[j]);
            if (refSNP != nullptr && esdata->esi_rs_[j] == std::string(refSNP)) maxid = (smrwk->rs_.size() - 1);
            smrwk->bpsnp_.push_back(esdata->esi_bp_[j]);
            if (!heidioffFlag)
              smrwk->freq_.push_back(bdata->mu_[bdata->include_[j]] /
                                    2);  // for bdata, _include should be used with j, for others, fine.
            else smrwk->freq_.push_back(esdata->esi_freq_[j]);
          }
        }
      }
    }

  } else {
    std::uint64_t beta_start = esdata->cols_[i << 1];
    std::uint64_t se_start = esdata->cols_[1 + (i << 1)];
    std::uint64_t numsnps = se_start - beta_start;
    for (int j = 0; j < numsnps; j++) {
      int ge_rowid = esdata->rowid_[beta_start + j];
      int snpbp = esdata->esi_bp_[ge_rowid];
      int snpchr = esdata->esi_chr_[ge_rowid];
      if (snpchr == esdata->epi_chr_[i] && abs(esdata->epi_bp_[i] - snpbp) <= cis_itvl &&
          gdata->seyz_[ge_rowid] + 9 > 1e-6) {
        if (esdata->epi_start_.size() > 0 && esdata->epi_end_.size() > 0) {
          if (esdata->epi_end_[i] == -9 || snpbp < esdata->epi_start_[i] || snpbp > esdata->epi_end_[i]) {
            smrwk->bxz_.push_back(static_cast<double>(esdata->val_[beta_start + j]));
            smrwk->sexz_.push_back(static_cast<double>(esdata->val_[se_start + j]));
            smrwk->zxz_.push_back(static_cast<double>(esdata->val_[beta_start + j]) /
                                 static_cast<double>(esdata->val_[se_start + j]));
            smrwk->byz_.push_back(gdata->byz_[ge_rowid]);
            smrwk->seyz_.push_back(gdata->seyz_[ge_rowid]);
            smrwk->pyz_.push_back(gdata->pvalue_[ge_rowid]);
            smrwk->cur_id_.push_back(ge_rowid);  // save snp id of the raw datastruct
            smrwk->rs_.push_back(esdata->esi_rs_[ge_rowid]);
            smrwk->snpchrom_.push_back(esdata->esi_chr_[ge_rowid]);
            smrwk->allele1_.push_back(esdata->esi_allele1_[ge_rowid]);
            smrwk->allele2_.push_back(esdata->esi_allele2_[ge_rowid]);
            if (refSNP != nullptr && esdata->esi_rs_[ge_rowid] == std::string(refSNP)) maxid = (smrwk->rs_.size() - 1);
            smrwk->bpsnp_.push_back(esdata->esi_bp_[ge_rowid]);
            if (!heidioffFlag) smrwk->freq_.push_back(bdata->mu_[bdata->include_[ge_rowid]] / 2);
            else smrwk->freq_.push_back(esdata->esi_freq_[ge_rowid]);
          } else {
            printf("Shown below is the technical eQTL and will be excluded from the analysis.\n");
            const double beta_val = static_cast<double>(esdata->val_[beta_start + j]);
            const double se_val = static_cast<double>(esdata->val_[se_start + j]);
            double z = beta_val / se_val;
            double p = pchisq(z * z, 1);
            std::string tmp = atos(esdata->esi_rs_[ge_rowid]) + "\t" + atos(esdata->esi_chr_[ge_rowid]) + "\t" +
                              atos(esdata->esi_bp_[ge_rowid]) + "\t" + atos(esdata->esi_allele1_[ge_rowid]) + "\t" +
                              atos(esdata->esi_allele2_[ge_rowid]) + "\t" + atos(esdata->esi_freq_[ge_rowid]) + "\t" +
                              atos(esdata->epi_prb_id_[i]) + "\t" + atos(esdata->epi_chr_[i]) + "\t" +
                              atos(esdata->epi_bp_[i]) + "\t" + atos(esdata->epi_gene_[i]) + "\t" +
                              atos(esdata->epi_orien_[i]) + "\t" + atos(beta_val) + "\t" + atos(se_val) + "\t" +
                              dtos(p) + "\n";

            printf("%s\n", tmp.c_str());
          }

        } else {
          smrwk->bxz_.push_back(static_cast<double>(esdata->val_[beta_start + j]));
          smrwk->sexz_.push_back(static_cast<double>(esdata->val_[se_start + j]));
          smrwk->zxz_.push_back(static_cast<double>(esdata->val_[beta_start + j]) /
                               static_cast<double>(esdata->val_[se_start + j]));
          smrwk->byz_.push_back(gdata->byz_[ge_rowid]);
          smrwk->seyz_.push_back(gdata->seyz_[ge_rowid]);
          smrwk->pyz_.push_back(gdata->pvalue_[ge_rowid]);
          smrwk->cur_id_.push_back(ge_rowid);  // save snp id of the raw datastruct
          smrwk->rs_.push_back(esdata->esi_rs_[ge_rowid]);
          smrwk->snpchrom_.push_back(esdata->esi_chr_[ge_rowid]);
          smrwk->allele1_.push_back(esdata->esi_allele1_[ge_rowid]);
          smrwk->allele2_.push_back(esdata->esi_allele2_[ge_rowid]);
          if (refSNP != nullptr && esdata->esi_rs_[ge_rowid] == std::string(refSNP)) maxid = (smrwk->rs_.size() - 1);
          smrwk->bpsnp_.push_back(esdata->esi_bp_[ge_rowid]);
          if (!heidioffFlag) smrwk->freq_.push_back(bdata->mu_[bdata->include_[ge_rowid]] / 2);
          else smrwk->freq_.push_back(esdata->esi_freq_[ge_rowid]);
        }
      }
    }
  }

  return maxid;
}
long fill_smr_wk_bounds(LdData* ldinfo, GwasData* gdata, EqtlData* esdata, SmrWorkspace* smrwk, const char* refSNP,
                         std::int64_t lowerbp, std::int64_t upperbp, bool heidioffFlag);

long fill_smr_wk(LdData* ldinfo, GwasData* gdata, EqtlData* esdata, SmrWorkspace* smrwk, const char* refSNP, int cis_itvl,
                 bool heidioffFlag) {
  const int probe_index = smrwk->cur_prbidx_;
  const auto probe_bp = static_cast<std::int64_t>(esdata->epi_bp_[probe_index]);
  return fill_smr_wk_bounds(ldinfo, gdata, esdata, smrwk, refSNP, probe_bp - cis_itvl, probe_bp + cis_itvl,
                            heidioffFlag);
}
long fill_smr_wk_bounds(LdData* ldinfo, GwasData* gdata, EqtlData* esdata, SmrWorkspace* smrwk, const char* refSNP,
                         std::int64_t lowerbp, std::int64_t upperbp, bool heidioffFlag) {
  int i = smrwk->cur_prbidx_;
  long maxid = -9;
  if (esdata->rowid_.empty()) {
    const auto window = dense_snp_window(esdata, esdata->epi_chr_[i], lowerbp, upperbp);
    for (int j = window.first; j < window.second;
         ++j)  // bdata._include.size() == esdata._esi_include.size() == gdata._include.size()
    {
      if (fabs(esdata->sexz_[i][j] + 9) > 1e-6) {
        int snpbp = esdata->esi_bp_[j];
        int snpchr = esdata->esi_chr_[j];
        if (snpchr == esdata->epi_chr_[i] && snpbp >= lowerbp && snpbp <= upperbp && gdata->seyz_[j] + 9 > 1e-6) {
          if (esdata->epi_start_.size() > 0 && esdata->epi_end_.size() > 0)  // technical eQTLs should be removed
          {
            if (esdata->epi_end_[i] == -9 || snpbp < esdata->epi_start_[i] || snpbp > esdata->epi_end_[i]) {
              smrwk->bxz_.push_back(esdata->bxz_[i][j]);
              smrwk->sexz_.push_back(esdata->sexz_[i][j]);
              smrwk->zxz_.push_back(esdata->bxz_[i][j] / esdata->sexz_[i][j]);
              smrwk->byz_.push_back(gdata->byz_[j]);
              smrwk->seyz_.push_back(gdata->seyz_[j]);
              smrwk->pyz_.push_back(gdata->pvalue_[j]);
              smrwk->cur_id_.push_back(j);
              smrwk->rs_.push_back(esdata->esi_rs_[j]);
              smrwk->snpchrom_.push_back(esdata->esi_chr_[j]);
              smrwk->allele1_.push_back(esdata->esi_allele1_[j]);
              smrwk->allele2_.push_back(esdata->esi_allele2_[j]);
              if (refSNP != nullptr && esdata->esi_rs_[j] == std::string(refSNP)) maxid = (smrwk->rs_.size() - 1);
              smrwk->bpsnp_.push_back(esdata->esi_bp_[j]);
              if (!heidioffFlag)
                smrwk->freq_.push_back(ldinfo->esi_freq_[ldinfo->esi_include_[j]]);  // for bdata, _include should be
                                                                                    // used with j, for others, fine.
              else smrwk->freq_.push_back(esdata->esi_freq_[j]);
            } else {
              printf("Shown below is the technical eQTL and will be excluded from the analysis.\n");
              double z = (esdata->bxz_[i][j] / esdata->sexz_[i][j]);
              double p = pchisq(z * z, 1);
              std::string tmp = atos(esdata->esi_rs_[j]) + "\t" + atos(esdata->esi_chr_[j]) + "\t" +
                                atos(esdata->esi_bp_[j]) + "\t" + atos(esdata->esi_allele1_[j]) + "\t" +
                                atos(esdata->esi_allele2_[j]) + "\t" + atos(esdata->esi_freq_[j]) + "\t" +
                                atos(esdata->epi_prb_id_[i]) + "\t" + atos(esdata->epi_chr_[i]) + "\t" +
                                atos(esdata->epi_bp_[i]) + "\t" + atos(esdata->epi_gene_[i]) + "\t" +
                                atos(esdata->epi_orien_[i]) + "\t" + atos(esdata->bxz_[i][j]) + "\t" +
                                atos(esdata->sexz_[i][j]) + "\t" + dtos(p) + "\n";

              printf("%s\n", tmp.c_str());
            }

          } else {
            smrwk->bxz_.push_back(esdata->bxz_[i][j]);
            smrwk->sexz_.push_back(esdata->sexz_[i][j]);
            smrwk->zxz_.push_back(esdata->bxz_[i][j] / esdata->sexz_[i][j]);
            smrwk->byz_.push_back(gdata->byz_[j]);
            smrwk->seyz_.push_back(gdata->seyz_[j]);
            smrwk->pyz_.push_back(gdata->pvalue_[j]);
            smrwk->cur_id_.push_back(j);
            smrwk->rs_.push_back(esdata->esi_rs_[j]);
            smrwk->snpchrom_.push_back(esdata->esi_chr_[j]);
            smrwk->allele1_.push_back(esdata->esi_allele1_[j]);
            smrwk->allele2_.push_back(esdata->esi_allele2_[j]);
            if (refSNP != nullptr && esdata->esi_rs_[j] == std::string(refSNP)) maxid = (smrwk->rs_.size() - 1);
            smrwk->bpsnp_.push_back(esdata->esi_bp_[j]);
            if (!heidioffFlag)
              smrwk->freq_.push_back(ldinfo->esi_freq_[ldinfo->esi_include_[j]]);  // for bdata, _include should be used
                                                                                  // with j, for others, fine.
            else smrwk->freq_.push_back(esdata->esi_freq_[j]);
          }
        }
      }
    }

  } else {
    std::uint64_t beta_start = esdata->cols_[i << 1];
    std::uint64_t se_start = esdata->cols_[1 + (i << 1)];
    std::uint64_t numsnps = se_start - beta_start;
    for (int j = 0; j < numsnps; j++) {
      int ge_rowid = esdata->rowid_[beta_start + j];
      int snpbp = esdata->esi_bp_[ge_rowid];
      int snpchr = esdata->esi_chr_[ge_rowid];
      if (snpchr == esdata->epi_chr_[i] && snpbp >= lowerbp && snpbp <= upperbp &&
          gdata->seyz_[ge_rowid] + 9 > 1e-6) {
        if (esdata->epi_start_.size() > 0 && esdata->epi_end_.size() > 0) {
          if (esdata->epi_end_[i] == -9 || snpbp < esdata->epi_start_[i] || snpbp > esdata->epi_end_[i]) {
            smrwk->bxz_.push_back(esdata->val_[beta_start + j]);
            smrwk->sexz_.push_back(esdata->val_[se_start + j]);
            smrwk->zxz_.push_back(esdata->val_[beta_start + j] / esdata->val_[se_start + j]);
            smrwk->byz_.push_back(gdata->byz_[ge_rowid]);
            smrwk->seyz_.push_back(gdata->seyz_[ge_rowid]);
            smrwk->pyz_.push_back(gdata->pvalue_[ge_rowid]);
            smrwk->cur_id_.push_back(ge_rowid);  // save snp id of the raw datastruct
            smrwk->rs_.push_back(esdata->esi_rs_[ge_rowid]);
            smrwk->snpchrom_.push_back(esdata->esi_chr_[ge_rowid]);
            smrwk->allele1_.push_back(esdata->esi_allele1_[ge_rowid]);
            smrwk->allele2_.push_back(esdata->esi_allele2_[ge_rowid]);
            if (refSNP != nullptr && esdata->esi_rs_[ge_rowid] == std::string(refSNP)) maxid = (smrwk->rs_.size() - 1);
            smrwk->bpsnp_.push_back(esdata->esi_bp_[ge_rowid]);
            if (!heidioffFlag) smrwk->freq_.push_back(ldinfo->esi_freq_[ldinfo->esi_include_[ge_rowid]]);
            else smrwk->freq_.push_back(esdata->esi_freq_[ge_rowid]);
          } else {
            printf("Shown below is the technical eQTL and will be excluded from the analysis.\n");
            const double beta_val = static_cast<double>(esdata->val_[beta_start + j]);
            const double se_val = static_cast<double>(esdata->val_[se_start + j]);
            double z = beta_val / se_val;
            double p = pchisq(z * z, 1);
            std::string tmp = atos(esdata->esi_rs_[ge_rowid]) + "\t" + atos(esdata->esi_chr_[ge_rowid]) + "\t" +
                              atos(esdata->esi_bp_[ge_rowid]) + "\t" + atos(esdata->esi_allele1_[ge_rowid]) + "\t" +
                              atos(esdata->esi_allele2_[ge_rowid]) + "\t" + atos(esdata->esi_freq_[ge_rowid]) + "\t" +
                              atos(esdata->epi_prb_id_[i]) + "\t" + atos(esdata->epi_chr_[i]) + "\t" +
                              atos(esdata->epi_bp_[i]) + "\t" + atos(esdata->epi_gene_[i]) + "\t" +
                              atos(esdata->epi_orien_[i]) + "\t" + atos(beta_val) + "\t" + atos(se_val) + "\t" +
                              dtos(p) + "\n";

            printf("%s\n", tmp.c_str());
          }

        } else {
          smrwk->bxz_.push_back(esdata->val_[beta_start + j]);
          smrwk->sexz_.push_back(esdata->val_[se_start + j]);
          smrwk->zxz_.push_back(esdata->val_[beta_start + j] / esdata->val_[se_start + j]);
          smrwk->byz_.push_back(gdata->byz_[ge_rowid]);
          smrwk->seyz_.push_back(gdata->seyz_[ge_rowid]);
          smrwk->pyz_.push_back(gdata->pvalue_[ge_rowid]);
          smrwk->cur_id_.push_back(ge_rowid);  // save snp id of the raw datastruct
          smrwk->rs_.push_back(esdata->esi_rs_[ge_rowid]);
          smrwk->snpchrom_.push_back(esdata->esi_chr_[ge_rowid]);
          smrwk->allele1_.push_back(esdata->esi_allele1_[ge_rowid]);
          smrwk->allele2_.push_back(esdata->esi_allele2_[ge_rowid]);
          if (refSNP != nullptr && esdata->esi_rs_[ge_rowid] == std::string(refSNP)) maxid = (smrwk->rs_.size() - 1);
          smrwk->bpsnp_.push_back(esdata->esi_bp_[ge_rowid]);
          if (!heidioffFlag) smrwk->freq_.push_back(ldinfo->esi_freq_[ldinfo->esi_include_[ge_rowid]]);
          else smrwk->freq_.push_back(esdata->esi_freq_[ge_rowid]);
        }
      }
    }
  }

  return maxid;
}
long fill_trans_smr_wk(BedData* bdata, GwasData* gdata, EqtlData* esdata, SmrWorkspace* smrwk, std::vector<int>& topTransRowid,
                       std::vector<int>& topTransBP, std::vector<int>& topTransChr, const char* refSNP, int cis_itvl,
                       int trans_itvl, bool heidioffFlag, int tridx) {
  int i = smrwk->cur_prbidx_;
  long maxid = -9;
  if (esdata->rowid_.empty()) {
    for (int j = topTransRowid[tridx]; j >= 0; j--) {
      if (fabs(esdata->sexz_[i][j] + 9) > 1e-6) {
        int snpbp = esdata->esi_bp_[j];
        int snpchr = esdata->esi_chr_[j];
        if (snpchr == topTransChr[tridx] && abs(topTransBP[tridx] - snpbp) <= trans_itvl && gdata->seyz_[j] + 9 > 1e-6) {
          smrwk->bxz_.push_back(esdata->bxz_[i][j]);
          smrwk->sexz_.push_back(esdata->sexz_[i][j]);
          smrwk->zxz_.push_back(esdata->bxz_[i][j] / esdata->sexz_[i][j]);
          smrwk->byz_.push_back(gdata->byz_[j]);
          smrwk->seyz_.push_back(gdata->seyz_[j]);
          smrwk->pyz_.push_back(gdata->pvalue_[j]);
          smrwk->cur_id_.push_back(j);
          smrwk->rs_.push_back(esdata->esi_rs_[j]);
          smrwk->snpchrom_.push_back(esdata->esi_chr_[j]);
          smrwk->allele1_.push_back(esdata->esi_allele1_[j]);
          smrwk->allele2_.push_back(esdata->esi_allele2_[j]);
          if ((refSNP != nullptr && esdata->esi_rs_[j] == std::string(refSNP)) || snpbp == topTransBP[tridx])
            maxid = (smrwk->rs_.size() - 1);
          smrwk->bpsnp_.push_back(esdata->esi_bp_[j]);
          if (!heidioffFlag)
            smrwk->freq_.push_back(bdata->mu_[bdata->include_[j]] /
                                  2);  // for bdata, _include should be used with j, for others, fine.
          else smrwk->freq_.push_back(esdata->esi_freq_[j]);
        }
      }
    }
    for (int j = topTransRowid[tridx] + 1; j < bdata->include_.size();
         j++)  // bdata._include.size() == esdata._esi_include.size() == gdata._include.size()
    {
      if (fabs(esdata->sexz_[i][j] + 9) > 1e-6) {
        int snpbp = esdata->esi_bp_[j];
        int snpchr = esdata->esi_chr_[j];
        if (snpchr == topTransChr[tridx] && abs(topTransBP[tridx] - snpbp) <= trans_itvl && gdata->seyz_[j] + 9 > 1e-6) {
          smrwk->bxz_.push_back(esdata->bxz_[i][j]);
          smrwk->sexz_.push_back(esdata->sexz_[i][j]);
          smrwk->zxz_.push_back(esdata->bxz_[i][j] / esdata->sexz_[i][j]);
          smrwk->byz_.push_back(gdata->byz_[j]);
          smrwk->seyz_.push_back(gdata->seyz_[j]);
          smrwk->pyz_.push_back(gdata->pvalue_[j]);
          smrwk->cur_id_.push_back(j);
          smrwk->rs_.push_back(esdata->esi_rs_[j]);
          smrwk->snpchrom_.push_back(esdata->esi_chr_[j]);
          smrwk->allele1_.push_back(esdata->esi_allele1_[j]);
          smrwk->allele2_.push_back(esdata->esi_allele2_[j]);
          if ((refSNP != nullptr && esdata->esi_rs_[j] == std::string(refSNP)) || snpbp == topTransBP[tridx])
            maxid = (smrwk->rs_.size() - 1);
          smrwk->bpsnp_.push_back(esdata->esi_bp_[j]);
          if (!heidioffFlag)
            smrwk->freq_.push_back(bdata->mu_[bdata->include_[j]] /
                                  2);  // for bdata, _include should be used with j, for others, fine.
          else smrwk->freq_.push_back(esdata->esi_freq_[j]);
        }
      }
    }
  } else {
    std::uint64_t beta_start = esdata->cols_[i << 1];
    std::uint64_t se_start = esdata->cols_[1 + (i << 1)];
    std::uint64_t numsnps = se_start - beta_start;
    for (int j = 0; j < numsnps; j++) {
      int ge_rowid = esdata->rowid_[beta_start + j];
      int snpbp = esdata->esi_bp_[ge_rowid];
      int snpchr = esdata->esi_chr_[ge_rowid];
      if (snpchr == topTransChr[tridx] && abs(topTransBP[tridx] - snpbp) <= trans_itvl &&
          gdata->seyz_[ge_rowid] + 9 > 1e-6) {
        smrwk->bxz_.push_back(esdata->val_[beta_start + j]);
        smrwk->sexz_.push_back(esdata->val_[se_start + j]);
        smrwk->zxz_.push_back(esdata->val_[beta_start + j] / esdata->val_[se_start + j]);
        smrwk->byz_.push_back(gdata->byz_[ge_rowid]);
        smrwk->seyz_.push_back(gdata->seyz_[ge_rowid]);
        smrwk->pyz_.push_back(gdata->pvalue_[ge_rowid]);
        smrwk->cur_id_.push_back(ge_rowid);  // save snp id of the raw datastruct
        smrwk->rs_.push_back(esdata->esi_rs_[ge_rowid]);
        smrwk->snpchrom_.push_back(esdata->esi_chr_[ge_rowid]);
        smrwk->allele1_.push_back(esdata->esi_allele1_[ge_rowid]);
        smrwk->allele2_.push_back(esdata->esi_allele2_[ge_rowid]);
        if ((refSNP != nullptr && esdata->esi_rs_[ge_rowid] == std::string(refSNP)) || snpbp == topTransBP[tridx])
          maxid = (smrwk->rs_.size() - 1);
        smrwk->bpsnp_.push_back(esdata->esi_bp_[ge_rowid]);
        if (!heidioffFlag) smrwk->freq_.push_back(bdata->mu_[bdata->include_[ge_rowid]] / 2);
        else smrwk->freq_.push_back(esdata->esi_freq_[ge_rowid]);
      }
    }
  }
  return maxid;
}
long fill_trans_smr_wk(LdData* ldinfo, GwasData* gdata, EqtlData* esdata, SmrWorkspace* smrwk, std::vector<int>& topTransRowid,
                       std::vector<int>& topTransBP, std::vector<int>& topTransChr, const char* refSNP, int cis_itvl,
                       int trans_itvl, bool heidioffFlag, int tridx) {
  int i = smrwk->cur_prbidx_;
  long maxid = -9;
  if (esdata->rowid_.empty()) {
    for (int j = topTransRowid[tridx]; j >= 0; j--) {
      if (fabs(esdata->sexz_[i][j] + 9) > 1e-6) {
        int snpbp = esdata->esi_bp_[j];
        int snpchr = esdata->esi_chr_[j];
        if (snpchr == topTransChr[tridx] && ABS(topTransBP[tridx] - snpbp) <= trans_itvl && gdata->seyz_[j] + 9 > 1e-6) {
          smrwk->bxz_.push_back(esdata->bxz_[i][j]);
          smrwk->sexz_.push_back(esdata->sexz_[i][j]);
          smrwk->zxz_.push_back(esdata->bxz_[i][j] / esdata->sexz_[i][j]);
          smrwk->byz_.push_back(gdata->byz_[j]);
          smrwk->seyz_.push_back(gdata->seyz_[j]);
          smrwk->pyz_.push_back(gdata->pvalue_[j]);
          smrwk->cur_id_.push_back(j);
          smrwk->rs_.push_back(esdata->esi_rs_[j]);
          smrwk->snpchrom_.push_back(esdata->esi_chr_[j]);
          smrwk->allele1_.push_back(esdata->esi_allele1_[j]);
          smrwk->allele2_.push_back(esdata->esi_allele2_[j]);
          if ((refSNP != nullptr && esdata->esi_rs_[j] == std::string(refSNP)) || snpbp == topTransBP[tridx])
            maxid = (smrwk->rs_.size() - 1);
          smrwk->bpsnp_.push_back(esdata->esi_bp_[j]);
          if (!heidioffFlag)
            smrwk->freq_.push_back(ldinfo->esi_freq_[ldinfo->esi_include_[j]]);  // for bdata, _include should be used
                                                                                // with j, for others, fine.
          else smrwk->freq_.push_back(esdata->esi_freq_[j]);
        }
      }
    }
    for (int j = topTransRowid[tridx] + 1; j < ldinfo->esi_include_.size();
         j++)  // bdata._include.size() == esdata._esi_include.size() == gdata._include.size()
    {
      if (fabs(esdata->sexz_[i][j] + 9) > 1e-6) {
        int snpbp = esdata->esi_bp_[j];
        int snpchr = esdata->esi_chr_[j];
        if (snpchr == topTransChr[tridx] && ABS(topTransBP[tridx] - snpbp) <= trans_itvl && gdata->seyz_[j] + 9 > 1e-6) {
          smrwk->bxz_.push_back(esdata->bxz_[i][j]);
          smrwk->sexz_.push_back(esdata->sexz_[i][j]);
          smrwk->zxz_.push_back(esdata->bxz_[i][j] / esdata->sexz_[i][j]);
          smrwk->byz_.push_back(gdata->byz_[j]);
          smrwk->seyz_.push_back(gdata->seyz_[j]);
          smrwk->pyz_.push_back(gdata->pvalue_[j]);
          smrwk->cur_id_.push_back(j);
          smrwk->rs_.push_back(esdata->esi_rs_[j]);
          smrwk->snpchrom_.push_back(esdata->esi_chr_[j]);
          smrwk->allele1_.push_back(esdata->esi_allele1_[j]);
          smrwk->allele2_.push_back(esdata->esi_allele2_[j]);
          if ((refSNP != nullptr && esdata->esi_rs_[j] == std::string(refSNP)) || snpbp == topTransBP[tridx])
            maxid = (smrwk->rs_.size() - 1);
          smrwk->bpsnp_.push_back(esdata->esi_bp_[j]);
          if (!heidioffFlag)
            smrwk->freq_.push_back(ldinfo->esi_freq_[ldinfo->esi_include_[j]]);  // for bdata, _include should be used
                                                                                // with j, for others, fine.
          else smrwk->freq_.push_back(esdata->esi_freq_[j]);
        }
      }
    }
  } else {
    std::uint64_t beta_start = esdata->cols_[i << 1];
    std::uint64_t se_start = esdata->cols_[1 + (i << 1)];
    std::uint64_t numsnps = se_start - beta_start;
    for (int j = 0; j < numsnps; j++) {
      int ge_rowid = esdata->rowid_[beta_start + j];
      int snpbp = esdata->esi_bp_[ge_rowid];
      int snpchr = esdata->esi_chr_[ge_rowid];
      if (snpchr == topTransChr[tridx] && abs(topTransBP[tridx] - snpbp) <= trans_itvl &&
          gdata->seyz_[ge_rowid] + 9 > 1e-6) {
        smrwk->bxz_.push_back(esdata->val_[beta_start + j]);
        smrwk->sexz_.push_back(esdata->val_[se_start + j]);
        smrwk->zxz_.push_back(esdata->val_[beta_start + j] / esdata->val_[se_start + j]);
        smrwk->byz_.push_back(gdata->byz_[ge_rowid]);
        smrwk->seyz_.push_back(gdata->seyz_[ge_rowid]);
        smrwk->pyz_.push_back(gdata->pvalue_[ge_rowid]);
        smrwk->cur_id_.push_back(ge_rowid);  // save snp id of the raw datastruct
        smrwk->rs_.push_back(esdata->esi_rs_[ge_rowid]);
        smrwk->snpchrom_.push_back(esdata->esi_chr_[ge_rowid]);
        smrwk->allele1_.push_back(esdata->esi_allele1_[ge_rowid]);
        smrwk->allele2_.push_back(esdata->esi_allele2_[ge_rowid]);
        if ((refSNP != nullptr && esdata->esi_rs_[ge_rowid] == std::string(refSNP)) || snpbp == topTransBP[tridx])
          maxid = (smrwk->rs_.size() - 1);
        smrwk->bpsnp_.push_back(esdata->esi_bp_[ge_rowid]);
        if (!heidioffFlag) smrwk->freq_.push_back(ldinfo->esi_freq_[ldinfo->esi_include_[j]]);
        else smrwk->freq_.push_back(esdata->esi_freq_[ge_rowid]);
      }
    }
  }
  return maxid;
}
int max_zsmr_id(SmrWorkspace* smrwk, double p_smr) {
  printf("selecting candidiate instrument ...\n");
  std::vector<int> z_candid;
  for (int i = 0; i < smrwk->bxz_.size(); i++) {
    double zxz = smrwk->bxz_[i] / smrwk->sexz_[i];
    double pxz = pchisq(zxz * zxz, 1);
    if (pxz <= p_smr) z_candid.push_back(i);
  }
  printf("%ld eQTLs found in this region that passed a p value threshold %e.\n", z_candid.size(), p_smr);

  int id = -9, idzx = -9;
  double mzxz2 = -9, mzxy2 = -9;
  for (int cid : z_candid) {
    double zxz = smrwk->bxz_[cid] / smrwk->sexz_[cid];
    double zyz = smrwk->byz_[cid] / smrwk->seyz_[cid];
    double zxy2 = (zxz * zxz * zyz * zyz) / (zxz * zxz + zyz * zyz);
    double zxz2 = zxz * zxz;
    if (zxz2 > mzxz2) {
      mzxz2 = zxz2;
      idzx = cid;
    }
    if (zxy2 > mzxy2) {
      mzxy2 = zxy2;
      id = cid;
    }
  }
  if (id != -9 && idzx != -9) {
    if (id == idzx) {
      printf("SNP %s is the top eQTL and the top SMR as well.\n", smrwk->rs_[id].c_str());
    } else {
      printf("SNP %s is the top eQTL and SNP %s is the top SMR. We pick up SNP %s as the instrument.\n",
             smrwk->rs_[idzx].c_str(), smrwk->rs_[id].c_str(), smrwk->rs_[id].c_str());
    }

  } else {
    printf("NO eQTLs found in this region that passed a p value threshold %e.\n", p_smr);
  }
  return (id);
}

}  // namespace smr
