#include "analysis/smr/smr_analysis.hpp"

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

#include "analysis/analysis_options.hpp"
#include "infra/comm_func.hpp"
#include "infra/runtime_context.hpp"
#include "SMR_data.hpp"
#include "infra/distributions.hpp"
#include "infra/string_utils.hpp"
#include "error_codes.hpp"
#include "linalg/DenseSolvers.h"
#include "linalg/ExecutionContext.hpp"
#include "linalg/Syrk.h"
#include "analysis/heidi/heidi_test.hpp"
#include "analysis/smr/smr_workspace.hpp"

using namespace comm_func;
using namespace distributions;
using namespace string_utils;

namespace smr {

void progress_print(float progress);

int get_num_probes(EqtlData* esdata, double p_smr, int cis_itvl) {
  int numprb = 0;
  const double chi2_threshold = p_smr == 0 ? 0 : qchisq(p_smr, 1);
  const bool direct_pvalue = p_smr == 0 || chi2_threshold < 0;
  const auto passes_threshold = [p_smr, chi2_threshold, direct_pvalue](double z) {
    if (direct_pvalue) return pchisq(z * z, 1) <= p_smr;
    return z * z >= chi2_threshold;
  };
  if (esdata->val_num_ == 0) {
    for (int ii = 0; ii < esdata->include_.size(); ii++) {
      long i = esdata->include_[ii];
      bool significant = false;

      int prbbp = esdata->epi_bp_[i];
      int prbchr = esdata->epi_chr_[i];
      int cisR = prbbp + cis_itvl * 1000;
      int cisL = (prbbp - cis_itvl * 1000) > 0 ? (prbbp - cis_itvl * 1000) : 0;
      const auto window = dense_snp_window(esdata, prbchr, cisL, cisR);
      for (int j = window.first; j < window.second; ++j) {
        int snpbp = esdata->esi_bp_[j];
        int snpchr = esdata->esi_chr_[j];
        if (snpchr == prbchr && snpbp >= cisL && snpbp <= cisR) {
          double beta = esdata->bxz_[i][j];
          double se = esdata->sexz_[i][j];
          if (fabs(se + 9) < 1e-6) continue;
          double zsxz = beta / se;
          if (passes_threshold(zsxz)) {
            significant = true;
            break;
          }
        }
      }
      if (significant) numprb++;
    }
  } else {
    for (int ii = 0; ii < esdata->include_.size(); ii++) {
      std::uint64_t proid = esdata->include_[ii];
      std::uint64_t pos = esdata->cols_[proid << 1];
      std::uint64_t pos1 = esdata->cols_[(proid << 1) + 1];
      std::uint64_t num = pos1 - pos;

      bool significant = false;
      int prbbp = esdata->epi_bp_[proid];
      int prbchr = esdata->epi_chr_[proid];
      int cisR = prbbp + cis_itvl * 1000;
      int cisL = (prbbp - cis_itvl * 1000) > 0 ? (prbbp - cis_itvl * 1000) : 0;
      for (int j = 0; j < num; j++) {
        int esiid = esdata->rowid_[pos + j];
        int snpbp = esdata->esi_bp_[esiid];
        int snpchr = esdata->esi_chr_[esiid];
        if (snpchr == prbchr && snpbp >= cisL && snpbp <= cisR) {
          double beta = esdata->val_[pos + j];
          double se = esdata->val_[pos + j + num];
          double zsxz = beta / se;
          if (passes_threshold(zsxz)) {
            significant = true;
            break;
          }
        }
      }
      if (significant) numprb++;
    }
  }

  return numprb;
}
void smr_heidi_func(std::vector<SmrResult>& smrrlts, char* outFileName, BedData* bdata, GwasData* gdata, EqtlData* esdata,
                    int cis_itvl, bool heidioffFlag, double heidiskipthresh, const char* refSNP, double p_hetero,
                    double ld_top, int m_hetero, double p_smr, double threshpsmrest, bool new_heidi_mth, bool opt,
                    double ld_min, int opt_hetero, bool sampleoverlap, double pmecs, int minCor,
                    std::unordered_map<std::string, std::string>& prb_snp, bool targetLstFlg, const RuntimeContext& runtime, const AnalysisOptions& analysis_options) {
  std::uint64_t probNum = esdata->include_.size();
  double thresh_heidi = chi_val(1, p_hetero), theta = 0;
  VectorXd zsxz;
  FILE* smr = nullptr;
  long write_count = 0, noSNPprb = 0, noSNPprbPassthresh = 0;
  std::string outstr = "";
  std::string smrfile = "";
  if (outFileName != nullptr) {
    smrfile = std::string(outFileName) + ".smr";
    smr = fopen(smrfile.c_str(), "w");
    if (!(smr)) {
      printf("ERROR: open error %s\n", smrfile.c_str());
      exit(1);
    }
    if (refSNP || targetLstFlg)
      outstr =
          "probeID\tProbeChr\tGene\tProbe_bp\ttargetSNP\ttargetSNP_chr\ttargetSNP_bp\tA1\tA2\tFreq\tb_GWAS\tse_GWAS\tp_"
          "GWAS\tb_eQTL\tse_eQTL\tp_eQTL\tb_SMR\tse_SMR\tp_SMR\tp_HEIDI\tnsnp_HEIDI\n";
    else
      outstr =
          "probeID\tProbeChr\tGene\tProbe_bp\ttopSNP\ttopSNP_chr\ttopSNP_bp\tA1\tA2\tFreq\tb_GWAS\tse_GWAS\tp_GWAS\tb_"
          "eQTL\tse_eQTL\tp_eQTL\tb_SMR\tse_SMR\tp_SMR\tp_HEIDI\tnsnp_HEIDI\n";
    fputs_checked(outstr.c_str(), smr);
  } else {
    smrrlts.clear();
  }
  int numsigprobe = get_num_probes(esdata, p_smr, cis_itvl);
  SmrWorkspace smrwk;
  if (!runtime.mute_) {
    printf(
        "\nPerforming SMR analysis (SMR and HEIDI tests) for %d probes (with at least a cis-eQTL at p < %0.2e)... \n",
        numsigprobe, p_smr);
    printf("For each probe, the analysis will only include SNPs with eQTL p-values < %e,\n", p_hetero);
    printf(
        "then exclude SNPs with LD r-squared between top-SNP > %0.2f or < %0.2f, and further exclude one of each pair "
        "of the remaining SNPs with LD r-squared > %0.2f.\n",
        ld_top, ld_min, ld_top);
  }

  cis_itvl = cis_itvl * 1000;
  double cr = 0;
  for (int ii = 0; ii < probNum; ii++) {
    if (!runtime.mute_) progress(ii, cr, static_cast<int>(probNum));
    int i = esdata->include_[ii];
    int probebp = esdata->epi_bp_[i];
    int probechr = esdata->epi_chr_[i];
    std::string probename = esdata->epi_prb_id_[i];
    std::string probegene = esdata->epi_gene_[i];
    char probeorien = esdata->epi_orien_[i];
    std::string specifiedsnp;
    if (prb_snp.size() > 0) {
      auto iter = prb_snp.find(probename);
      if (iter != prb_snp.end()) {
        specifiedsnp = iter->second;
        if (targetLstFlg) {
          refSNP = specifiedsnp.c_str();
        }  // else printf("The SNP %s of probe %s extracted from the SNP - probe
      }
    }

    init_smr_wk(&smrwk);
    smrwk.cur_prbidx_ = i;
    smrwk.cur_chr_ = probechr;
    long maxid = -9;
    if (refSNP || prb_snp.size() > 0) {
      std::vector<int> topTransBP;
      std::vector<int> topTransRowid;
      std::vector<int> topTransChr;
      if (prb_snp.size() == 0) specifiedsnp = std::string(refSNP);
      auto iter2 = esdata->snp_name_map_.find(specifiedsnp);
      if (iter2 != esdata->snp_name_map_.end()) {
        int idx = iter2->second;
        topTransRowid.push_back(idx);
        topTransBP.push_back(esdata->esi_bp_[idx]);
        topTransChr.push_back(esdata->esi_chr_[idx]);
        maxid = fill_trans_smr_wk(bdata, gdata, esdata, &smrwk, topTransRowid, topTransBP, topTransChr, refSNP,
                                  cis_itvl, cis_itvl, heidioffFlag, 0);
      } else {
        continue;
      }

    } else maxid = fill_smr_wk(bdata, gdata, esdata, &smrwk, refSNP, cis_itvl, heidioffFlag);

    if (refSNP != nullptr && maxid == -9) {
      continue;
    }
    if (smrwk.bxz_.size() == 0) {
      noSNPprb++;
      continue;
    }

    Map<VectorXd> ei_bxz(&smrwk.bxz_[0], smrwk.bxz_.size());
    Map<VectorXd> ei_sexz(&smrwk.sexz_[0], smrwk.sexz_.size());
    if (sampleoverlap) {
      double z2mecs = qchisq(pmecs, 1);
      double zmecs = sqrt(z2mecs);
      std::vector<double> zxz, zyz;
      for (int k = 0; k < smrwk.bxz_.size(); k++) {
        double z1 = smrwk.bxz_[k] / smrwk.sexz_[k];
        double z2 = smrwk.byz_[k] / smrwk.seyz_[k];
        if (fabs(z1) < zmecs && fabs(z2) < zmecs) {
          zxz.push_back(z1);
          zyz.push_back(z2);
        }
      }
      if (zxz.size() < minCor) {
        continue;
      } else {
        theta = cor(zxz, zyz);
      }
    }
    zsxz = ei_bxz.array() / ei_sexz.array();

    if (refSNP == nullptr) {
      if (opt) maxid = max_zsmr_id(&smrwk, p_smr);
      else maxid = max_abs_id(zsxz);
    }
    if (maxid == -9) {
      noSNPprbPassthresh++;
      continue;
    }
    double pxz_val = pchisq(zsxz[maxid] * zsxz[maxid], 1);

    if (refSNP == nullptr && pxz_val > p_smr) {
      noSNPprbPassthresh++;
      continue;
    } else {
    }

    /*****test***/
    //

    /******/

    double byzt = smrwk.byz_[maxid], bxzt = smrwk.bxz_[maxid], seyzt = smrwk.seyz_[maxid], sexzt = smrwk.sexz_[maxid];

    // SMR test (Zhu et al. 2016, Nat Genet 48:481-487, doi:10.1038/ng.3538):
    // b_SMR = b_zy / b_zx (Wald ratio at the top cis-eQTL), se_SMR by the first-order
    // delta method, and T_SMR = (b_SMR/se_SMR)^2 ~ chi2(1) below.
    double bxy_val = byzt / bxzt;
    double sexy_val = -9;
    if (sampleoverlap) {
      sexy_val = sqrt(seyzt * seyzt / (bxzt * bxzt) + sexzt * sexzt * byzt * byzt / (bxzt * bxzt * bxzt * bxzt) -
                      2 * theta * seyzt * sexzt * byzt / (bxzt * bxzt * bxzt));
    } else {
      sexy_val = sqrt((seyzt * seyzt * bxzt * bxzt + sexzt * sexzt * byzt * byzt) / (bxzt * bxzt * bxzt * bxzt));
    }
    double chisqxy = bxy_val * bxy_val / (sexy_val * sexy_val);
    double pxy_val = pchisq(chisqxy, 1);  //   double pxy=chi_prob(1,chisqxy); //works

    SmrResult currlt;
    if (smr) {
      outstr = probename + '\t' + atos(probechr) + '\t' + probegene + '\t' + atos(probebp) + '\t' + smrwk.rs_[maxid] +
               '\t' + atos(smrwk.snpchrom_[maxid]) + '\t' + atos(smrwk.bpsnp_[maxid]) + '\t' + smrwk.allele1_[maxid] +
               '\t' + smrwk.allele2_[maxid] + '\t' + atos(smrwk.freq_[maxid]) + '\t';
      outstr += atos(smrwk.byz_[maxid]) + '\t' + atos(smrwk.seyz_[maxid]) + '\t' + dtos(smrwk.pyz_[maxid]) + '\t';
      outstr += atos(smrwk.bxz_[maxid]) + '\t' + atos(smrwk.sexz_[maxid]) + '\t' + dtos(pxz_val) + '\t';
      outstr += atos(bxy_val) + '\t' + atos(sexy_val) + '\t' + dtos(pxy_val) + '\t';

    } else {
      currlt.probe_id_ = probename;
      currlt.probe_chr_ = probechr;
      currlt.gene_ = probegene;
      currlt.probe_bp_ = probebp;
      currlt.orien_ = probeorien;
      currlt.snp_ = smrwk.rs_[maxid];
      currlt.snp_chr_ = smrwk.snpchrom_[maxid];
      currlt.snp_bp_ = smrwk.bpsnp_[maxid];
      currlt.a1_ = smrwk.allele1_[maxid];
      currlt.a2_ = smrwk.allele2_[maxid];
      currlt.freq_ = smrwk.freq_[maxid];
      currlt.b_gwas_ = smrwk.byz_[maxid];
      currlt.se_gwas_ = smrwk.seyz_[maxid];
      currlt.p_gwas_ = smrwk.pyz_[maxid];
      currlt.b_eqtl_ = smrwk.bxz_[maxid];
      currlt.se_eqtl_ = smrwk.sexz_[maxid];
      currlt.p_eqtl_ = pxz_val;
      currlt.b_smr_ = bxy_val;
      currlt.se_smr_ = sexy_val;
      currlt.p_smr_ = pxy_val;
    }

    if (heidioffFlag || pxy_val > heidiskipthresh) {
      if (smr) {
        outstr += std::string("NA") + '\t' + std::string("NA") + '\n';
        if (fputs_checked(outstr.c_str(), smr)) {
          printf("ERROR: in writing file %s .\n", smrfile.c_str());
          exit(EXIT_FAILURE);
        }
        write_count++;
      } else {
        currlt.p_het_ = -9;
        currlt.nsnp_ = -9;
        smrrlts.push_back(std::move(currlt));
      }

    } else {
      /****Generate the test data***/
      /*****/

      long nsnp = -9;
      double pdev = -9;
      if (!heidioffFlag) {
        if (new_heidi_mth) {
          if (refSNP != nullptr)
            pdev = heidi_test_ref_new(bdata, &smrwk, ld_top, thresh_heidi, m_hetero, nsnp, static_cast<int>(maxid),
                                      ld_min, opt_hetero, sampleoverlap, theta, runtime.num_threads_, analysis_options.max_num_ld_);
          else
            pdev = heidi_test_new(bdata, &smrwk, ld_top, thresh_heidi, m_hetero, nsnp, ld_min, opt_hetero,
                                  sampleoverlap, theta, runtime.num_threads_, analysis_options.max_num_ld_);
        } else pdev = heidi_test(bdata, &smrwk, maxid, ld_top, thresh_heidi, m_hetero, nsnp, runtime.num_threads_);
      }
      if (smr) {
        outstr += (pdev >= 0 ? dtos(pdev) : "NA") + '\t' + (nsnp > 0 ? atos(nsnp + 1) : "NA") + '\n';
        if (fputs_checked(outstr.c_str(), smr)) {
          printf("ERROR: in writing file %s .\n", smrfile.c_str());
          exit(EXIT_FAILURE);
        }
        write_count++;
      } else {
        currlt.p_het_ = pdev;
        currlt.nsnp_ = static_cast<int>(nsnp);
        smrrlts.push_back(std::move(currlt));
      }
    }
  }
  if (smr) {
    printf("Results of %ld probes have been saved in file %s.\n", write_count, smrfile.c_str());
    fclose(smr);
  } else {
    if (!runtime.mute_) printf("Results of %ld probes have been returned.\n", smrrlts.size());
  }
}
void smr_heidi_func(std::vector<SmrResult>& smrrlts, char* outFileName, LdData* ldinfo, FILE* ldfptr, GwasData* gdata,
                    EqtlData* esdata, int cis_itvl, bool heidioffFlag, double heidiskipthresh, const char* refSNP,
                    double p_hetero, double ld_top, int m_hetero, double p_smr, double threshpsmrest,
                    bool new_heidi_mth, bool opt, double ld_min, int opt_hetero, bool sampleoverlap, double pmecs,
                    int minCor, std::unordered_map<std::string, std::string>& prb_snp, bool targetLstFlg, const RuntimeContext& runtime, const AnalysisOptions& analysis_options) {
  std::uint64_t probNum = esdata->include_.size();
  double thresh_heidi = chi_val(1, p_hetero), theta = 0;
  VectorXd _byz, _seyz, bxz_, sexz_, _zsxz, ld_v, zsxz;
  MatrixXd _X, _LD, _LD_heidi, _X_heidi;
  std::unordered_map<std::string, std::string>::iterator iter;
  std::unordered_map<std::string, int>::iterator iter2;
  FILE* smr = nullptr;
  long write_count = 0, noSNPprb = 0, noSNPprbPassthresh = 0;
  std::string outstr = "";
  std::string smrfile = "";
  if (outFileName != nullptr) {
    smrfile = std::string(outFileName) + ".smr";
    smr = fopen(smrfile.c_str(), "w");
    if (!(smr)) {
      printf("ERROR: open error %s\n", smrfile.c_str());
      exit(1);
    }
    if (refSNP || targetLstFlg)
      outstr =
          "probeID\tProbeChr\tGene\tProbe_bp\ttargetSNP\ttargetSNP_chr\ttargetSNP_bp\tA1\tA2\tFreq\tb_GWAS\tse_GWAS\tp_"
          "GWAS\tb_eQTL\tse_eQTL\tp_eQTL\tb_SMR\tse_SMR\tp_SMR\tp_HEIDI\tnsnp_HEIDI\n";
    else
      outstr =
          "probeID\tProbeChr\tGene\tProbe_bp\ttopSNP\ttopSNP_chr\ttopSNP_bp\tA1\tA2\tFreq\tb_GWAS\tse_GWAS\tp_GWAS\tb_"
          "eQTL\tse_eQTL\tp_eQTL\tb_SMR\tse_SMR\tp_SMR\tp_HEIDI\tnsnp_HEIDI\n";
    fputs_checked(outstr.c_str(), smr);
  }
  int numsigprobe = get_num_probes(esdata, p_smr, cis_itvl);
  SmrWorkspace smrwk;
  printf("\nPerforming SMR analysis (SMR and HEIDI tests) for %d probes (with at least a cis-eQTL at p < %0.2e)... \n",
         numsigprobe, p_smr);
  printf("For each probe, the analysis will only include SNPs with eQTL p-values < %e,\n", p_hetero);
  printf(
      "then exclude SNPs with LD r-squared between top-SNP > %0.2f or < %0.2f, and further exclude one of each "
      "pair of the remaining SNPs with LD r-squared > %0.2f.\n",
      ld_top, ld_min, ld_top);

  cis_itvl = cis_itvl * 1000;
  double cr = 0;
  for (int ii = 0; ii < probNum; ii++) {
    progress(ii, cr, static_cast<int>(probNum));

    int i = esdata->include_[ii];
    int probebp = esdata->epi_bp_[i];
    int probechr = esdata->epi_chr_[i];
    std::string probename = esdata->epi_prb_id_[i];
    std::string probegene = esdata->epi_gene_[i];
    std::string specifiedsnp;
    if (prb_snp.size() > 0) {
      iter = prb_snp.find(probename);
      if (iter != prb_snp.end()) {
        specifiedsnp = iter->second;
        if (targetLstFlg) {
          refSNP = specifiedsnp.c_str();
        }
      }
    }

    init_smr_wk(&smrwk);
    smrwk.cur_prbidx_ = i;
    smrwk.cur_chr_ = probechr;
    long maxid = -9;
    if (refSNP || prb_snp.size() > 0) {
      std::vector<int> topTransBP;
      std::vector<int> topTransRowid;
      std::vector<int> topTransChr;
      if (prb_snp.size() == 0) specifiedsnp = std::string(refSNP);
      iter2 = esdata->snp_name_map_.find(specifiedsnp);
      if (iter2 != esdata->snp_name_map_.end()) {
        int idx = iter2->second;
        topTransRowid.push_back(idx);
        topTransBP.push_back(esdata->esi_bp_[idx]);
        topTransChr.push_back(esdata->esi_chr_[idx]);
        maxid = fill_trans_smr_wk(ldinfo, gdata, esdata, &smrwk, topTransRowid, topTransBP, topTransChr, refSNP,
                                  cis_itvl, cis_itvl, heidioffFlag, 0);
      } else {
        continue;
      }

    } else maxid = fill_smr_wk(ldinfo, gdata, esdata, &smrwk, refSNP, cis_itvl, heidioffFlag);

    if (refSNP != nullptr && maxid == -9) {
      continue;
    }
    if (smrwk.bxz_.size() == 0) {
      noSNPprb++;
      continue;
    }

    Map<VectorXd> ei_bxz(&smrwk.bxz_[0], smrwk.bxz_.size());
    Map<VectorXd> ei_sexz(&smrwk.sexz_[0], smrwk.sexz_.size());
    if (sampleoverlap) {
      double z2mecs = qchisq(pmecs, 1);
      double zmecs = sqrt(z2mecs);
      std::vector<double> zxz, zyz;
      for (int k = 0; k < smrwk.bxz_.size(); k++) {
        double z1 = smrwk.bxz_[k] / smrwk.sexz_[k];
        double z2 = smrwk.byz_[k] / smrwk.seyz_[k];
        if (fabs(z1) < zmecs && fabs(z2) < zmecs) {
          zxz.push_back(z1);
          zyz.push_back(z2);
        }
      }
      if (zxz.size() < minCor) {
        continue;
      } else {
        theta = cor(zxz, zyz);
      }
    }
    zsxz = ei_bxz.array() / ei_sexz.array();

    if (refSNP == nullptr) {
      if (opt) maxid = max_zsmr_id(&smrwk, p_smr);
      else maxid = max_abs_id(zsxz);
    }
    if (maxid == -9) {
      noSNPprbPassthresh++;
      continue;
    }
    double pxz_val = pchisq(zsxz[maxid] * zsxz[maxid], 1);

    if (refSNP == nullptr && pxz_val > p_smr) {
      noSNPprbPassthresh++;
      continue;
    }

    double byzt = smrwk.byz_[maxid], bxzt = smrwk.bxz_[maxid], seyzt = smrwk.seyz_[maxid], sexzt = smrwk.sexz_[maxid];
    // SMR test (Zhu et al. 2016, Nat Genet 48:481-487, doi:10.1038/ng.3538):
    // b_SMR = b_zy / b_zx (Wald ratio at the top cis-eQTL), se_SMR by the first-order
    // delta method, and T_SMR = (b_SMR/se_SMR)^2 ~ chi2(1) below.
    double bxy_val = byzt / bxzt;
    double sexy_val = -9;
    if (sampleoverlap) {
      sexy_val = sqrt(seyzt * seyzt / (bxzt * bxzt) + sexzt * sexzt * byzt * byzt / (bxzt * bxzt * bxzt * bxzt) -
                      2 * theta * seyzt * sexzt * byzt / (bxzt * bxzt * bxzt));
    } else {
      sexy_val = sqrt((seyzt * seyzt * bxzt * bxzt + sexzt * sexzt * byzt * byzt) / (bxzt * bxzt * bxzt * bxzt));
    }
    double chisqxy = bxy_val * bxy_val / (sexy_val * sexy_val);
    double pxy_val = pchisq(chisqxy, 1);  //   double pxy=chi_prob(1,chisqxy); //works

    if (smr) {
      outstr = probename + '\t' + atos(probechr) + '\t' + probegene + '\t' + atos(probebp) + '\t' + smrwk.rs_[maxid] +
               '\t' + atos(smrwk.snpchrom_[maxid]) + '\t' + atos(smrwk.bpsnp_[maxid]) + '\t' + smrwk.allele1_[maxid] +
               '\t' + smrwk.allele2_[maxid] + '\t' + atos(smrwk.freq_[maxid]) + '\t';
      outstr += atos(smrwk.byz_[maxid]) + '\t' + atos(smrwk.seyz_[maxid]) + '\t' + dtos(smrwk.pyz_[maxid]) + '\t';
      outstr += atos(smrwk.bxz_[maxid]) + '\t' + atos(smrwk.sexz_[maxid]) + '\t' + dtos(pxz_val) + '\t';
      outstr += atos(bxy_val) + '\t' + atos(sexy_val) + '\t' + dtos(pxy_val) + '\t';
    }

    if (heidioffFlag || pxy_val > threshpsmrest) {
      if (smr) {
        outstr += std::string("NA") + '\t' + std::string("NA") + '\n';
        if (fputs_checked(outstr.c_str(), smr)) {
          printf("ERROR: in writing file %s .\n", smrfile.c_str());
          exit(EXIT_FAILURE);
        }
        write_count++;
      }
    } else {
      long nsnp = -9;
      double pdev = -9;
      if (!heidioffFlag) {
        pdev = heidi_test_ref_new(ldinfo, ldfptr, &smrwk, ld_top, thresh_heidi, m_hetero, nsnp, static_cast<int>(maxid),
                                  ld_min, opt_hetero, sampleoverlap, theta, runtime.num_threads_, analysis_options.max_num_ld_);
      }
      if (smr) {
        outstr += (pdev >= 0 ? dtos(pdev) : "NA") + '\t' + (nsnp > 0 ? atos(nsnp + 1) : "NA") + '\n';
        if (fputs_checked(outstr.c_str(), smr)) {
          printf("ERROR: in writing file %s .\n", smrfile.c_str());
          exit(EXIT_FAILURE);
        }
        write_count++;
      }
    }
  }
  if (smr) {
    printf("Results of %ld probes have been saved in file %s.\n", write_count, smrfile.c_str());
    fclose(smr);
  }
}
void run_smr(char* outFileName, char* bFileName, char* bldFileName, char* gwasFileName, char* eqtlFileName, double maf,
         char* indilstName, char* snplstName, char* problstName, bool bFlag, double p_hetero, double ld_top,
         int m_hetero, int opt_hetero, char* indilst2remove, char* snplst2exclde, char* problst2exclde, double p_smr,
         char* refSNP, bool heidioffFlag, double heidiskipthresh, int cis_itvl, char* genelistName, int chr, int prbchr,
         const char* prbname, char* fromprbname, char* toprbname, int prbWind, int fromprbkb, int toprbkb,
         bool prbwindFlag, char* genename, int snpchr, char* snprs, char* fromsnprs, char* tosnprs, int snpWind,
         int fromsnpkb, int tosnpkb, bool snpwindFlag, bool cis_flag, double threshpsmrest, bool new_het_mth, bool opt,
         char* prbseqregion, double ld_min, bool sampleoverlap, double pmecs, int minCor, char* targetsnpproblstName,
         char* snpproblstName, double afthresh, double percenthresh, const RuntimeContext& runtime, const AnalysisOptions& analysis_options) {
  if (ld_min > ld_top) {
    printf("ERROR: --ld-min %f is larger than --ld-top %f.\n", ld_min, ld_top);
    exit(EXIT_FAILURE);
  }
  if (refSNP && targetsnpproblstName) {
    printf("ERROR: --target-snp and --extract-target-snp-probe both found in your command. please disable one.\n");
    exit(EXIT_FAILURE);
  }
  if (snpproblstName && targetsnpproblstName) {
    printf(
        "ERROR: --extract-target-snp-probe and --extract-snp-probe both found in your command. please disable one.\n");
    exit(EXIT_FAILURE);
  }
  setNbThreads(runtime.num_threads_);

  BedData bdata;
  LdData ldinfo;
  FILE* bld = nullptr;
  GwasData gdata;
  EqtlData esdata;
  bool targetLstflg = false;
  std::unordered_map<std::string, std::string> prb_snp;

  if (!heidioffFlag && bFileName == nullptr && bldFileName == nullptr)
    throw std::runtime_error(
        "ERROR: please input Plink file or LD file for the SMR analysis using the flag --bfile or --bld.");
  if (gwasFileName == nullptr)
    throw std::runtime_error(
        "ERROR: please input GWAS summary data for the SMR analysis using the flag --gwas-summary.");
  if (eqtlFileName == nullptr)
    throw std::runtime_error(
        "ERROR: please input eQTL summary data for the SMR analysis using the flag --eqtl-summary.");

  read_gwas_data(&gdata, gwasFileName);
  read_esi_file(&esdata, std::string(eqtlFileName) + ".esi");
  esi_man(&esdata, snplstName, chr, snpchr, snprs, fromsnprs, tosnprs, snpWind, fromsnpkb, tosnpkb, snpwindFlag, false,
          cis_itvl, prbname);
  if (snplst2exclde != nullptr) exclude_eqtl_snp(&esdata, snplst2exclde);
  if (!heidioffFlag) {
    if (bFileName) {
      read_fam_file(&bdata, std::string(bFileName) + ".fam");
      if (indilstName != nullptr) keep_indi(&bdata, indilstName);
      if (indilst2remove != nullptr) remove_indi(&bdata, indilst2remove);
      read_bim_file(&bdata, std::string(bFileName) + ".bim");
      if (snplstName != nullptr) extract_snp(&bdata, snplstName);
      if (snplst2exclde != nullptr) exclude_snp(&bdata, snplst2exclde);
      allele_check(&bdata, &gdata, &esdata);
      read_bed_file(&bdata, std::string(bFileName) + ".bed");
      if (bdata.mu_.empty()) calcu_mu(&bdata);
      if (maf > 0) {
        filter_snp_maf(&bdata, maf);
        update_geIndx(&bdata, &gdata, &esdata);
      }
      if (analysis_options.force_freq_check_) {
        double prop = freq_check(&bdata, &gdata, &esdata, afthresh, percenthresh, outFileName);
        if (prop > percenthresh) {
          printf(
              "ERROR: the analysis stopped because more than %0.2f%% of the SNPs were removed by the allele frequency "
              "difference check. You can change the proportion threshold by the flag --diff-freq-prop.\n",
              100 * percenthresh);
          exit(EXIT_FAILURE);
        }
      }

    } else {
      char inputname[FNAMESIZE];
      memcpy(inputname, bldFileName, strlen(bldFileName) + 1);
      char* suffix = inputname + strlen(bldFileName);
      memcpy(suffix, ".esi", 5);
      read_ld_esi_file(&ldinfo, inputname);
      ld_esi_man(&ldinfo, snplstName, snplst2exclde, chr, snprs, fromsnprs, tosnprs, snpWind, false, fromsnpkb, tosnpkb,
                 nullptr);
      if (ldinfo.esi_include_.size() == 0) {
        printf("Error: no SNP included.\n");
        exit(EXIT_FAILURE);
      }
      allele_check(&ldinfo, &gdata, &esdata, maf, afthresh, percenthresh);
      memcpy(suffix, ".bld", 5);
      std::vector<int> headers;
      headers.resize(RESERVEDUNITS);
      bld = fopen(inputname, "rb");
      if (bld == nullptr) {
        printf("Error: can't open file %s.\n", inputname);
        exit(EXIT_FAILURE);
      }
      if (fread(&headers[0], sizeof(int), RESERVEDUNITS, bld) != RESERVEDUNITS) {
        printf("ERROR: File %s read failed!\n", inputname);
        exit(EXIT_FAILURE);
      }
      int indicator = headers[0];
      if (indicator == 0) printf("\nReading ld r from binary file %s...\n", inputname);
      else printf("\nReading ld r-squared from binary file %s...\n", inputname);
      std::uint64_t valnum = readuint64(bld), colNum = ldinfo.snp_num_ + 1;
      std::uint64_t cur_pos = ftell(bld);
      fseek(bld, 0L, SEEK_END);
      std::uint64_t size_file = ftell(bld);
      fseek(bld, cur_pos, SEEK_SET);
      if (size_file - (RESERVEDUNITS * sizeof(int) + sizeof(std::uint64_t) + colNum * sizeof(std::uint64_t) +
                       valnum * sizeof(float)) !=
          0) {
        printf("ERROR: File %s is broken!\n", inputname);
        exit(EXIT_FAILURE);
      }
      ldinfo.cols_.resize(colNum);
      fread(&ldinfo.cols_[0], sizeof(std::uint64_t), colNum, bld);
      ldinfo.bld_mapped_ = mmap_file(inputname);
    }
  } else {
    allele_check(&gdata, &esdata);
    if (analysis_options.force_freq_check_) {
      double prop = freq_check(&gdata, &esdata, afthresh, percenthresh, outFileName);
      if (prop > percenthresh) {
        printf(
            "ERROR: the analysis stopped because more than %0.2f%% of the SNPs were removed by the allele frequency "
            "difference check. You can change the proportion threshold by the flag --diff-freq-prop.\n",
            100 * percenthresh);
        exit(EXIT_FAILURE);
      }
    }
  }
  update_gwas(&gdata);

  std::cout << "Reading eQTL summary data..." << std::endl;
  read_epi_file(&esdata, std::string(eqtlFileName) + ".epi");
  if (prbseqregion != nullptr) {
    read_epistartend(&esdata, prbseqregion);
  }
  epi_man(&esdata, problstName, genelistName, chr, prbchr, prbname, fromprbname, toprbname, prbWind, fromprbkb, toprbkb,
          prbwindFlag, genename);
  if (targetsnpproblstName) {
    targetLstflg = true;
    extract_targets(&esdata, targetsnpproblstName, prb_snp);
  }
  if (snpproblstName) extract_targets(&esdata, snpproblstName, prb_snp);

  if (problst2exclde != nullptr) exclude_prob(&esdata, problst2exclde);
  read_besd_file(&esdata, std::string(eqtlFileName) + ".besd");
  if (esdata.rowid_.empty() && esdata.bxz_.empty()) {
    printf("ERROR: no data are included in the analysis.\n");
    exit(ERROR_EQTL_NO_DATA);
  }

  std::vector<SmrResult> smrrlts;
  if (bFileName)
    smr_heidi_func(smrrlts, outFileName, &bdata, &gdata, &esdata, cis_itvl, heidioffFlag, heidiskipthresh, refSNP,
                   p_hetero, ld_top, m_hetero, p_smr, threshpsmrest, new_het_mth, opt, ld_min, opt_hetero,
                   sampleoverlap, pmecs, minCor, prb_snp, targetLstflg, runtime, analysis_options);
  else {
    smr_heidi_func(smrrlts, outFileName, &ldinfo, bld, &gdata, &esdata, cis_itvl, heidioffFlag, heidiskipthresh, refSNP,
                   p_hetero, ld_top, m_hetero, p_smr, threshpsmrest, new_het_mth, opt, ld_min, opt_hetero,
                   sampleoverlap, pmecs, minCor, prb_snp, targetLstflg, runtime, analysis_options);
    if (bld) {
      fclose(bld);
    }
  }
}
void slct_trans_per_prb(std::vector<int>& slct_idx, std::vector<int>& regionChr, std::vector<long>& snpNumPerRegion,
                        std::vector<long>& leftbound, std::vector<long>& rightbound, probeinfolst* prbifo,
                        std::vector<info4trans>& snpinfo, long cis_itvl, long trans_itvl, double transThres) {
  std::map<std::string, int> rsa_map;
  std::map<std::string, int>::iterator iter;
  long rsNum = 0;

  std::vector<bool> extend;
  std::vector<bool> merge;

  // extract info
  std::string probid = prbifo->probe_id_;
  long probbp = prbifo->bp_;
  long probchr = prbifo->probechr_;
  long cisuperBounder = probbp + cis_itvl;
  long cislowerBounder = ((probbp - cis_itvl > 0) ? (probbp - cis_itvl) : 0);

  for (int l = 0; l < snpinfo.size(); l++) {
    if (fabs(snpinfo[l].se_ + 9) > 1e-6) {
      double zsxz = snpinfo[l].beta_ / snpinfo[l].se_;
      double pxz = pchisq(zsxz * zsxz, 1);

      if (!(snpinfo[l].snpchr_ == probchr && snpinfo[l].bp_ <= cisuperBounder && snpinfo[l].bp_ >= cislowerBounder) &&
          pxz <= transThres) {
        std::uint64_t transNum = 0;
        int curChr = snpinfo[l].snpchr_;
        std::string chckstr =
            std::string(snpinfo[l].snprs_) + ":" + std::string(snpinfo[l].a1_) + ":" + std::string(snpinfo[l].a2_);
        rsa_map.insert(std::pair<std::string, int>(chckstr, rsNum));
        if (rsNum < rsa_map.size()) {
          slct_idx.push_back(l);
          rsNum = rsa_map.size();
          transNum++;
        }

        long transbp = snpinfo[l].bp_;
        long translowerBounder = ((transbp - trans_itvl > 0) ? (transbp - trans_itvl) : 0);
        long transuperBounder = transbp + trans_itvl;
        bool extended = false;
        bool merged = false;

        int startptr = l - 1;
        while (startptr >= 0 && curChr == snpinfo[startptr].snpchr_ && transbp - snpinfo[startptr].bp_ <= trans_itvl) {
          if (fabs(snpinfo[startptr].se_ + 9) > 1e-6) {
            translowerBounder = snpinfo[startptr].bp_;
            if (rightbound.size() > 0 && translowerBounder <= rightbound[rightbound.size() - 1] &&
                regionChr[rightbound.size() - 1] == snpinfo[startptr].snpchr_)  // trans region merges
            {
              merged = true;
              transNum = transNum + snpNumPerRegion[snpNumPerRegion.size() - 1];
              break;
            }
            if (snpinfo[startptr].snpchr_ == probchr && translowerBounder <= cisuperBounder &&
                translowerBounder >= cislowerBounder)  // trans touches cis region
            {
              break;
            }
            std::string chckstr = std::string(snpinfo[startptr].snprs_) + ":" + std::string(snpinfo[startptr].a1_) + ":" +
                                  std::string(snpinfo[startptr].a2_);

            rsa_map.insert(std::pair<std::string, int>(chckstr, rsNum));
            if (rsNum < rsa_map.size()) {
              slct_idx.push_back(startptr);
              rsNum = rsa_map.size();
              transNum++;
            }
          }

          startptr--;
        }
        startptr = l + 1;
        while (startptr < snpinfo.size() && curChr == snpinfo[startptr].snpchr_ &&
               snpinfo[startptr].bp_ - transbp <= trans_itvl) {
          if (fabs(snpinfo[startptr].se_ + 9) > 1e-6) {
            transuperBounder = snpinfo[startptr].bp_;
            if (snpinfo[startptr].snpchr_ == probchr && transuperBounder >= cislowerBounder &&
                transuperBounder <= cisuperBounder)  // trans touches cis region
            {
              break;

            } else {
              std::string chckstr = std::string(snpinfo[startptr].snprs_) + ":" + std::string(snpinfo[startptr].a1_) +
                                    ":" + std::string(snpinfo[startptr].a2_);
              rsa_map.insert(std::pair<std::string, int>(chckstr, rsNum));
              if (rsNum < rsa_map.size()) {
                slct_idx.push_back(startptr);
                rsNum = rsa_map.size();
                transNum++;
                double zsxz_tmp = snpinfo[startptr].beta_ / snpinfo[startptr].se_;
                double pxz_tmp = pchisq(zsxz_tmp * zsxz_tmp, 1);
                if (pxz_tmp < transThres)  // trans region extends
                {
                  extended = true;
                  transbp = snpinfo[startptr].bp_;
                }
                l = startptr;
              }
            }
          }
          startptr++;
        }
        if (merged) {
          rightbound[rightbound.size() - 1] = transuperBounder;
          snpNumPerRegion[snpNumPerRegion.size() - 1] = transNum;
          extend[snpNumPerRegion.size() - 1] = extended;
          merge[snpNumPerRegion.size() - 1] = merged;
        } else {
          regionChr.push_back(curChr);
          rightbound.push_back(transuperBounder);
          leftbound.push_back(translowerBounder);
          snpNumPerRegion.push_back(transNum);
          extend.push_back(extended);
          merge.push_back(merged);
        }
      }
    }
  }
  long transnum = snpNumPerRegion.size();
  long transsnpnum = 0;
  for (long l : snpNumPerRegion) transsnpnum += l;

  // log
  if (snpNumPerRegion.size()) {
    std::string logstr = "{" + probid + "," + atos(probchr) + "," + atos(probbp) + "}\t";
    for (int h = 0; h < snpNumPerRegion.size(); h++) {
      logstr += "<" + atos(regionChr[h]) + "," + atos(leftbound[h]) + "," + atos(rightbound[h]) + "," +
                atos(snpNumPerRegion[h]) + ">\t";
    }
  }
}
void smr_heidi_trans_region_func(std::vector<SmrResult>& smrrlts, char* outFileName, BedData* bdata, GwasData* gdata,
                                 EqtlData* esdata, int cis_itvl, int trans_itvl, double p_trans, bool heidioffFlag,
                                 const char* refSNP, double p_hetero, double ld_top, int m_hetero, double p_smr,
                                 double threshpsmrest, bool new_heidi_mth, bool opt, double ld_min, int opt_hetero, const RuntimeContext& runtime, const AnalysisOptions& analysis_options) {
  bool sampleoverlap = false;
  double theta = 0;
  // select trans-eQTL using --peqtl-trans. run SMR analysis using --peqtl-smr.
  std::uint64_t probNum = esdata->include_.size();
  double thresh_heidi = chi_val(1, p_hetero);
  VectorXd _byz, _seyz, bxz_, sexz_, _zsxz, ld_v, zsxz;
  MatrixXd _X, _LD, _LD_heidi, _X_heidi;

  FILE* smr = nullptr;
  long write_count = 0;
  std::string outstr = "";
  std::string smrfile = "";
  if (outFileName != nullptr) {
    smrfile = std::string(outFileName) + ".smr";
    smr = fopen(smrfile.c_str(), "w");
    if (!(smr)) {
      printf("ERROR: open error %s\n", smrfile.c_str());
      exit(1);
    }
    outstr =
        "probeID\tProbeChr\tGene\tProbe_bp\ttrans_chr\ttrans_leftBound\ttrans_rightBound\ttopSNP\ttopSNP_chr\ttopSNP_"
        "bp\tA1\tA2\tFreq\tb_GWAS\tse_GWAS\tp_GWAS\tb_eQTL\tse_eQTL\tp_eQTL\tb_SMR\tse_SMR\tp_SMR\tp_HEIDI\tnsnp_"
        "HEIDI\n";
    fputs_checked(outstr.c_str(), smr);
  }

  std::vector<info4trans> snpinfo;
  SmrWorkspace smrwk;
  std::cout << std::endl << "Performing SMR analysis (SMR and HEIDI tests)..... " << std::endl;
  float progr0 = 0.0, progr1;
  progress_print(progr0);

  printf(
      "Trans-eQTLs would be selected aside %d Kb from the target probe. %d Kb will be opened around the top trans-SNP "
      "as the trans-region.\n",
      cis_itvl, trans_itvl);
  cis_itvl = cis_itvl * 1000;
  trans_itvl = trans_itvl * 1000;

  for (int ii = 0; ii < probNum; ii++) {
    progr1 = 1.0 * ii / probNum;
    if (progr1 - progr0 - 0.05 > 1e-6 || ii + 1 == probNum) {
      if (ii + 1 == probNum) progr1 = 1.0;
      progress_print(progr1);
      progr0 = progr1;
    }
    int i = esdata->include_[ii];

    probeinfolst prbifo;
    prbifo.bp_ = esdata->epi_bp_[i];
    prbifo.probechr_ = esdata->epi_chr_[i];
    strcpy2(&prbifo.probe_id_, esdata->epi_prb_id_[i]);
    strcpy2(&prbifo.genename_, esdata->epi_gene_[i]);
    prbifo.orien_ = esdata->epi_orien_[i];

    snpinfo.clear();

    if (esdata->rowid_.empty()) {
      for (std::size_t j = 0; j < esdata->esi_include_.size(); ++j) {
        if (fabs(esdata->sexz_[i][j] + 9) > 1e-6) {
          if (gdata->seyz_[j] + 9 > 1e-6 &&
              (esdata->esi_chr_[j] != prbifo.probechr_ ||
               (esdata->esi_chr_[j] == prbifo.probechr_ && ABS(prbifo.bp_ - esdata->esi_bp_[j]) > cis_itvl))) {
            info4trans snpinfotmp;
            strcpy2(&snpinfotmp.snprs_, esdata->esi_rs_[j]);
            snpinfotmp.snpchr_ = esdata->esi_chr_[j];
            snpinfotmp.bp_ = esdata->esi_bp_[j];
            snpinfotmp.gd_ = j;
            strcpy2(&snpinfotmp.a1_, esdata->esi_allele1_[j]);
            strcpy2(&snpinfotmp.a2_, esdata->esi_allele2_[j]);
            if (!heidioffFlag) snpinfotmp.freq_ = bdata->mu_[bdata->include_[j]] / 2;
            else snpinfotmp.freq_ = esdata->esi_freq_[j];
            snpinfotmp.beta_ = esdata->bxz_[i][j];
            snpinfotmp.se_ = esdata->sexz_[i][j];
            snpinfotmp.byz_ = gdata->byz_[j];
            snpinfotmp.seyz_ = gdata->seyz_[j];
            snpinfotmp.pyz_ = gdata->pvalue_[j];

            snpinfo.push_back(snpinfotmp);
          }
        }
      }

    } else {
      std::uint64_t beta_start = esdata->cols_[i << 1];
      std::uint64_t se_start = esdata->cols_[1 + (i << 1)];
      std::uint64_t numsnps = se_start - beta_start;
      for (int j = 0; j < numsnps; j++) {
        // rowid in sparse is not ordered if there are trans region. because when we get trans-eQTL, we would reverse to
        // get the SNPs in trans-region.
        //  it brings me a lot of trouble. I should have sorted the ids after sparse extraction of each probe.
        int ge_rowid = esdata->rowid_[beta_start + j];
        if (gdata->seyz_[ge_rowid] + 9 > 1e-6 && (esdata->esi_chr_[ge_rowid] != prbifo.probechr_ ||
                                                 (esdata->esi_chr_[ge_rowid] == prbifo.probechr_ &&
                                                  ABS(prbifo.bp_ - esdata->esi_bp_[ge_rowid]) > cis_itvl))) {
          info4trans snpinfotmp;
          snpinfotmp.beta_ = esdata->val_[beta_start + j];
          snpinfotmp.se_ = esdata->val_[se_start + j];
          strcpy2(&snpinfotmp.snprs_, esdata->esi_rs_[ge_rowid]);
          snpinfotmp.snpchr_ = esdata->esi_chr_[ge_rowid];
          snpinfotmp.bp_ = esdata->esi_bp_[ge_rowid];
          snpinfotmp.gd_ = ge_rowid;  // save snp id of the raw datastruct
          strcpy2(&snpinfotmp.a1_, esdata->esi_allele1_[ge_rowid]);
          strcpy2(&snpinfotmp.a2_, esdata->esi_allele2_[ge_rowid]);
          if (!heidioffFlag) snpinfotmp.freq_ = bdata->mu_[bdata->include_[ge_rowid]] / 2;
          else snpinfotmp.freq_ = esdata->esi_freq_[ge_rowid];
          snpinfotmp.byz_ = gdata->byz_[ge_rowid];
          snpinfotmp.seyz_ = gdata->seyz_[ge_rowid];
          snpinfotmp.pyz_ = gdata->pvalue_[ge_rowid];

          snpinfo.push_back(snpinfotmp);
        }
      }
    }

    if (!snpinfo.empty()) {
      info4trans* sortptr = snpinfo.data();
      qsort(sortptr, snpinfo.size(), sizeof(info4trans), comp_i4tran);
    }
    std::vector<long> snpNumPerRegion;
    std::vector<long> leftbound;
    std::vector<long> rightbound;
    std::vector<int> slct_idx;
    std::vector<int> regionChr;
    slct_trans_per_prb(slct_idx, regionChr, snpNumPerRegion, leftbound, rightbound, &prbifo, snpinfo, cis_itvl,
                       trans_itvl, p_trans);
    // the output would be a little different from the sparse .summary file. because here the SNPs are the common SNPs
    // of the three datasets.
    if (snpNumPerRegion.size() == 0) {
      printf("WARNING: no trans-eQTL for probe %s at the p-value threshold %e.\n", prbifo.probe_id_, p_trans);
    }
    int statidx = 0;
    for (int jj = 0; jj < snpNumPerRegion.size(); jj++) {
      init_smr_wk(&smrwk);
      smrwk.cur_prbidx_ = i;
      smrwk.cur_chr_ = prbifo.probechr_;
      long maxid = -9;
      for (int k = 0; k < snpNumPerRegion[jj]; k++) {
        int idx = statidx + k;
        smrwk.bxz_.push_back(snpinfo[slct_idx[idx]].beta_);
        smrwk.sexz_.push_back(snpinfo[slct_idx[idx]].se_);
        smrwk.zxz_.push_back(snpinfo[slct_idx[idx]].beta_ / snpinfo[slct_idx[idx]].se_);
        smrwk.byz_.push_back(snpinfo[slct_idx[idx]].byz_);
        smrwk.seyz_.push_back(snpinfo[slct_idx[idx]].seyz_);
        smrwk.pyz_.push_back(snpinfo[slct_idx[idx]].pyz_);
        smrwk.cur_id_.push_back(snpinfo[slct_idx[idx]].gd_);  // save snp id of the raw datastruct
        smrwk.rs_.emplace_back(snpinfo[slct_idx[idx]].snprs_);
        smrwk.snpchrom_.push_back(snpinfo[slct_idx[idx]].snpchr_);
        smrwk.allele1_.emplace_back(snpinfo[slct_idx[idx]].a1_);
        smrwk.allele2_.emplace_back(snpinfo[slct_idx[idx]].a2_);
        if ((refSNP != nullptr && snpinfo[slct_idx[idx]].snprs_ == std::string(refSNP))) maxid = (smrwk.rs_.size() - 1);
        smrwk.bpsnp_.push_back(snpinfo[slct_idx[idx]].bp_);
        smrwk.freq_.push_back(snpinfo[slct_idx[idx]].freq_);
      }
      statidx += snpNumPerRegion[jj];
      if (refSNP != nullptr && maxid == -9) {
        printf("WARNING: can't find target SNP %s for probe %s.\n", refSNP, prbifo.probe_id_);
        continue;
      }
      Map<VectorXd> ei_bxz(&smrwk.bxz_[0], smrwk.bxz_.size());
      Map<VectorXd> ei_sexz(&smrwk.sexz_[0], smrwk.sexz_.size());

      zsxz = ei_bxz.array() / ei_sexz.array();
      if (refSNP == nullptr) {
        if (opt) maxid = max_zsmr_id(&smrwk, p_smr);
        else maxid = max_abs_id(zsxz);
      }
      if (maxid == -9)
        continue;  // no eQTL in this region passed p_smr. (we seletct trans-region with p_trans which could be bigger
                   // than p_smr)
      double pxz_val = pchisq(zsxz[maxid] * zsxz[maxid], 1);

      if (refSNP == nullptr && pxz_val > p_smr) {
        printf(
            "WARNING: current trans-eQTL with p-value %e doen's pass a p-value threshold (--peqtl-smr) %e for the SMR "
            "analysis for probe %s.\n",
            pxz_val, p_smr, prbifo.probe_id_);
        continue;
      } else {
        printf("Analysing probe %s...\n", prbifo.probe_id_);
      }
      double bxy_val = smrwk.byz_[maxid] / smrwk.bxz_[maxid];
      double sexy_val = sqrt((smrwk.seyz_[maxid] * smrwk.seyz_[maxid] * smrwk.bxz_[maxid] * smrwk.bxz_[maxid] +
                              smrwk.sexz_[maxid] * smrwk.sexz_[maxid] * smrwk.byz_[maxid] * smrwk.byz_[maxid]) /
                             (smrwk.bxz_[maxid] * smrwk.bxz_[maxid] * smrwk.bxz_[maxid] * smrwk.bxz_[maxid]));
      double chisqxy = bxy_val * bxy_val / (sexy_val * sexy_val);
      double pxy_val = pchisq(chisqxy, 1);  //   double pxy=chi_prob(1,chisqxy); //works
      if (smr) {
        outstr = atos(prbifo.probe_id_) + '\t' + atos(prbifo.probechr_) + '\t' + atos(prbifo.genename_) + '\t' +
                 atos(prbifo.bp_) + '\t' + atos(regionChr[jj]) + '\t' + atos(leftbound[jj]) + '\t' +
                 atos(rightbound[jj]) + '\t' + smrwk.rs_[maxid] + '\t' + atos(smrwk.snpchrom_[maxid]) + '\t' +
                 atos(smrwk.bpsnp_[maxid]) + '\t' + smrwk.allele1_[maxid] + '\t' + smrwk.allele2_[maxid] + '\t' +
                 atos(smrwk.freq_[maxid]) + '\t';
        outstr += atos(smrwk.byz_[maxid]) + '\t' + atos(smrwk.seyz_[maxid]) + '\t' + dtos(smrwk.pyz_[maxid]) + '\t';
        outstr += atos(smrwk.bxz_[maxid]) + '\t' + atos(smrwk.sexz_[maxid]) + '\t' + dtos(pxz_val) + '\t';
        outstr += atos(bxy_val) + '\t' + atos(sexy_val) + '\t' + dtos(pxy_val) + '\t';
      }
      if (heidioffFlag || pxy_val > threshpsmrest) {
        printf(
            "INFO: the HEIDI test for probe %s is skipped because HEIDI test is turned off by the --heidi-off option "
            "or p_SMR does not pass the %e threshold.\n",
            prbifo.probe_id_, threshpsmrest);
        if (smr) {
          outstr += std::string("NA") + '\t' + std::string("NA") + '\n';
          if (fputs_checked(outstr.c_str(), smr)) {
            printf("ERROR: in writing file %s .\n", smrfile.c_str());
            exit(EXIT_FAILURE);
          }
          write_count++;
        }

      } else {
        long nsnp = -9;
        double pdev = -9;
        if (!heidioffFlag) {
          if (new_heidi_mth)
            pdev = heidi_test_ref_new(bdata, &smrwk, ld_top, thresh_heidi, m_hetero, nsnp, static_cast<int>(maxid),
                                      ld_min, opt_hetero, sampleoverlap, theta, runtime.num_threads_, analysis_options.max_num_ld_);
          else pdev = heidi_test(bdata, &smrwk, maxid, ld_top, thresh_heidi, m_hetero, nsnp, runtime.num_threads_);
        }
        if (smr) {
          outstr += (pdev > 0 ? dtos(pdev) : "NA") + '\t' + (nsnp > 0 ? atos(nsnp + 1) : "NA") + '\n';
          if (fputs_checked(outstr.c_str(), smr)) {
            printf("ERROR: in writing file %s .\n", smrfile.c_str());
            exit(EXIT_FAILURE);
          }
          write_count++;
        }
      }
    }
    free_snplist(snpinfo);
    free2(&prbifo.genename_);
    free2(&prbifo.probe_id_);
  }
  if (smr) {
    printf("Results of %ld probes have been saved in file %s.\n", write_count, smrfile.c_str());
    fclose(smr);
  }
}
void smr_trans_region(char* outFileName, char* bFileName, char* gwasFileName, char* eqtlFileName, double maf,
                      char* indilstName, char* snplstName, char* problstName, bool bFlag, double p_hetero,
                      double ld_top, int m_hetero, int opt_hetero, char* indilst2remove, char* snplst2exclde,
                      char* problst2exclde, double p_trans, char* refSNP, bool heidioffFlag, int cis_itvl,
                      int trans_itvl, char* genelistName, int chr, int prbchr, const char* prbname, char* fromprbname,
                      char* toprbname, int prbWind, int fromprbkb, int toprbkb, bool prbwindFlag, char* genename,
                      int snpchr, char* snprs, char* fromsnprs, char* tosnprs, int snpWind, int fromsnpkb, int tosnpkb,
                      bool snpwindFlag, bool cis_flag, double threshpsmrest, bool new_het_mth, double p_smr, bool opt,
                      double ld_min, double afthresh, double percenthresh, const RuntimeContext& runtime, const AnalysisOptions& analysis_options) {
  setNbThreads(runtime.num_threads_);
  if (ld_min > ld_top) {
    printf("ERROR: --ld-min %f is larger than --ld-top %f.\n", ld_min, ld_top);
    exit(EXIT_FAILURE);
  }
  BedData bdata;
  GwasData gdata;
  EqtlData esdata;
  double threshold = chi_val(1, p_hetero);
  bool heidiFlag = false;

  if (!heidioffFlag && bFileName == nullptr)
    throw std::runtime_error("Error: please input Plink file for SMR analysis by the flag --bfile.");
  if (gwasFileName == nullptr)
    throw std::runtime_error("Error: please input GWAS summary data for SMR analysis by the flag --gwas-summary.");
  if (eqtlFileName == nullptr)
    throw std::runtime_error("Error: please input eQTL summary data for SMR analysis by the flag --eqtl-summary.");
  if (refSNP != nullptr) heidiFlag = true;
  read_gwas_data(&gdata, gwasFileName);
  read_esi_file(&esdata, std::string(eqtlFileName) + ".esi");
  esi_man(&esdata, snplstName, chr, snpchr, snprs, fromsnprs, tosnprs, snpWind, fromsnpkb, tosnpkb, snpwindFlag, false,
          0, prbname);
  if (snplst2exclde != nullptr) exclude_eqtl_snp(&esdata, snplst2exclde);
  if (!heidioffFlag) {
    read_fam_file(&bdata, std::string(bFileName) + ".fam");
    if (indilstName != nullptr) keep_indi(&bdata, indilstName);
    if (indilst2remove != nullptr) remove_indi(&bdata, indilst2remove);
    read_bim_file(&bdata, std::string(bFileName) + ".bim");
    if (snplstName != nullptr) extract_snp(&bdata, snplstName);
    if (snplst2exclde != nullptr) exclude_snp(&bdata, snplst2exclde);
    allele_check(&bdata, &gdata, &esdata);
    read_bed_file(&bdata, std::string(bFileName) + ".bed");
    if (bdata.mu_.empty()) calcu_mu(&bdata);
    if (maf > 0) {
      filter_snp_maf(&bdata, maf);
      update_geIndx(&bdata, &gdata, &esdata);
    }
    if (analysis_options.force_freq_check_) {
      double prop = freq_check(&bdata, &gdata, &esdata, afthresh, percenthresh, outFileName);
      if (prop > percenthresh) {
        printf(
            "ERROR: the analysis stopped because more than %0.2f%% of the SNPs were removed by the allele frequency "
            "difference check. You can change the proportion threshold by the flag --diff-freq-prop.\n",
            100 * percenthresh);
        exit(EXIT_FAILURE);
      }
    }

  } else {
    allele_check(&gdata, &esdata);
    if (analysis_options.force_freq_check_) {
      double prop = freq_check(&gdata, &esdata, afthresh, percenthresh, outFileName);
      if (prop > percenthresh) {
        printf(
            "ERROR: the analysis stopped because more than %0.2f%% of the SNPs were removed by the allele frequency "
            "difference check. You can change the proportion threshold by the flag --diff-freq-prop.\n",
            100 * percenthresh);
        exit(EXIT_FAILURE);
      }
    }
  }

  update_gwas(&gdata);
  std::cout << "Reading eQTL summary data..." << std::endl;
  read_epi_file(&esdata, std::string(eqtlFileName) + ".epi");
  epi_man(&esdata, problstName, genelistName, chr, prbchr, prbname, fromprbname, toprbname, prbWind, fromprbkb, toprbkb,
          prbwindFlag, genename);
  if (problst2exclde != nullptr) exclude_prob(&esdata, problst2exclde);
  read_besd_file(&esdata, std::string(eqtlFileName) + ".besd");
  if (esdata.rowid_.empty() && esdata.bxz_.empty()) {
    printf("No data included in the analysis.\n");
    exit(EXIT_FAILURE);
  }
  std::vector<SmrResult> smrrlts;
  smr_heidi_trans_region_func(smrrlts, outFileName, &bdata, &gdata, &esdata, cis_itvl, trans_itvl, p_trans,
                              heidioffFlag, refSNP, p_hetero, ld_top, m_hetero, p_smr, threshpsmrest, new_het_mth, opt,
                              ld_min, opt_hetero, runtime, analysis_options);
}

}  // namespace smr
