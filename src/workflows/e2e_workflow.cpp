// Dual-xQTL (exposure-to-outcome) SMR workflow.

#include "e2e_workflow.h"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>

#include "analysis/multi_smr.h"
#include "analysis/smr/smr_analysis.hpp"
#include "analysis/analysis_options.hpp"
#include "infra/comm_func.hpp"
#include "infra/runtime_context.hpp"
#include "data/besd/reader.h"
#include "data/genotype/bed_file.hpp"
#include "data/summary/epi_esi_reader.hpp"
#include "data/summary/gwas_reader.hpp"
#include "data/summary/qc_filter.hpp"
#include "infra/distributions.hpp"
#include "infra/string_utils.hpp"

using namespace comm_func;
using namespace distributions;
using namespace string_utils;

namespace smr {

void smr_e2e(char* outFileName, char* bFileName, char* eqtlFileName, char* eqtlFileName2, double maf, char* indilstName,
             char* snplstName, char* problstName, char* oproblstName, char* eproblstName, bool bFlag, double p_hetero,
             double ld_top, int m_hetero, int opt_hetero, char* indilst2remove, char* snplst2exclde,
             char* problst2exclde, char* oproblst2exclde, char* eproblst2exclde, double p_smr, char* refSNP,
             bool heidioffFlag, double heidiskipthresh, int cis_itvl, char* traitlstName, int op_wind, char* oprobe,
             char* eprobe, char* oprobe2rm, char* eprobe2rm, double threshpsmrest, bool new_het_mth, bool opt,
             double ld_min, bool cis2all, bool sampleoverlap, double pmecs, int minCor, bool ssmrflag, int expanWind,
             double ld_top_multi, char* targetsnpproblstName, char* snpproblstName, double afthresh,
             double percenthresh, const RuntimeContext& runtime, const AnalysisOptions& analysis_options) {
  // here eqtlFileName is the outcome and eqtlFileName2 is the exposure.
  // in the main we pass the outcome (eqtlFileName2) to eqtlFileName
  // and the exposure (eqtlFileName) to eqtlFileName2
  setNbThreads(runtime.num_threads_);
  std::string logstr;
  if (oproblstName != nullptr && oprobe != nullptr) {
    logstr =
        "WARNING: --extract-single-outcome-probe is not surpposed to use together with --extract-outcome-probe. "
        "--extract-single-outcome-probe will be disabled.\n";
    oprobe = nullptr;
    fputs(logstr.c_str(), stdout);
  }
  if (eproblstName != nullptr && eprobe != nullptr) {
    logstr =
        "WARNING: --extract-single-exposure-probe is not surpposed to use together with --extract-exposure-probe. "
        "--extract-single-exposure-probe will be disabled.\n";
    eprobe = nullptr;
    fputs(logstr.c_str(), stdout);
  }
  if (oproblst2exclde != nullptr && oprobe2rm != nullptr) {
    logstr =
        "WARNING: --exclude-single-outcome-probe is not surpposed to use together with --exclude-outcome-probe. "
        "--exclude-single-outcome-probe will be disabled.\n";
    oprobe2rm = nullptr;
    fputs(logstr.c_str(), stdout);
  }
  if (eproblst2exclde != nullptr && eprobe2rm != nullptr) {
    logstr =
        "WARNING: --exclude-single-exposure-probe is not surpposed to use together with --exclude-exposure-probe. "
        "--exclude-single-exposure-probe will be disabled.\n";
    eprobe2rm = nullptr;
    fputs(logstr.c_str(), stdout);
  }
  if (ld_min > ld_top) {
    printf("ERROR: --ld-min %f is larger than --ld-top %f.\n", ld_min, ld_top);
    exit(EXIT_FAILURE);
  }
  if (refSNP && targetsnpproblstName) {
    printf("ERROR: --target-snp and --target-snp-probe-list both found in your command. please disable one.\n");
    exit(EXIT_FAILURE);
  }
  if (snpproblstName && targetsnpproblstName) {
    printf(
        "ERROR: --extract-target-snp-probe and --extract-snp-probe both found in your command. please disable one.\n");
    exit(EXIT_FAILURE);
  }
  bool targetLstflg = false;
  std::unordered_map<std::string, std::string> prb_snp;
  EqtlData etrait;
  EqtlData esdata;
  BedData bdata;
  bool heidiFlag = false;

  const bool need_ld = !heidioffFlag || ssmrflag;
  if (need_ld && bFileName == nullptr)
    throw std::runtime_error("Error: please input Plink file for SMR analysis by the flag --bfile.");
  if (refSNP != nullptr) heidiFlag = true;
  if (problstName != nullptr)
    std::cout << "WARNING: --extract-probe works when the probes are used as either exposures dataset or outcomes.\n"
              << std::endl;
  read_esi_file(&etrait, std::string(eqtlFileName) + ".esi");
  if (snplstName != nullptr) extract_eqtl_snp(&etrait, snplstName);
  if (snplst2exclde != nullptr) exclude_eqtl_snp(&etrait, snplst2exclde);
  read_epi_file(&etrait, std::string(eqtlFileName) + ".epi");
  if (problstName != nullptr) extract_prob(&etrait, problstName);
  if (problst2exclde != nullptr) exclude_prob(&etrait, problst2exclde);
  if (oproblstName != nullptr) extract_prob(&etrait, oproblstName);
  else if (oprobe != nullptr) extract_eqtl_single_probe(&etrait, oprobe);
  if (oproblst2exclde != nullptr) exclude_prob(&etrait, oproblst2exclde);
  else if (oprobe2rm != nullptr) exclude_eqtl_single_probe(&etrait, oprobe2rm);

  read_besd_file(&etrait, std::string(eqtlFileName) + ".besd");
  if (etrait.rowid_.empty() && etrait.bxz_.empty()) {
    printf("No data included in the analysis.\n");
    exit(EXIT_FAILURE);
  }
  read_esi_file(&esdata, std::string(eqtlFileName2) + ".esi");
  if (need_ld) {
    read_fam_file(&bdata, std::string(bFileName) + ".fam");
    if (indilstName != nullptr) keep_indi(&bdata, indilstName);
    if (indilst2remove != nullptr) remove_indi(&bdata, indilst2remove);
    read_bim_file(&bdata, std::string(bFileName) + ".bim");
    allele_check(&bdata, &etrait, &esdata);
    // if no snp left after check
    read_bed_file(&bdata, std::string(bFileName) + ".bed");
    if (bdata.mu_.empty()) calcu_mu(&bdata);
    if (maf > 0) {
      filter_snp_maf(&bdata, maf);
      update_geIndx(&bdata, &etrait, &esdata);
    }
    if (analysis_options.force_freq_check_) {
      double prop = freq_check(&bdata, &etrait, &esdata, afthresh, percenthresh, outFileName);
      if (prop > percenthresh) {
        printf(
            "ERROR: the analysis stopped because more than %0.2f%% of the SNPs were removed by the allele frequency "
            "difference check. You can change the proportion threshold by the flag --diff-freq-prop.\n",
            100 * percenthresh);
        exit(EXIT_FAILURE);
      }
    }

  } else {
    allele_check(&etrait, &esdata);
    if (analysis_options.force_freq_check_) {
      double prop = freq_check(&etrait, &esdata, afthresh, percenthresh, outFileName);
      if (prop > percenthresh) {
        printf(
            "ERROR: the analysis stopped because more than %0.2f%% of the SNPs were removed by the allele frequency "
            "difference check. You can change the proportion threshold by the flag --diff-freq-prop.\n",
            100 * percenthresh);
        exit(EXIT_FAILURE);
      }
    }
  }

  // the etrait is not updated, so from now on _esi_include should be used always.
  std::cout << "Reading eQTL summary data..." << std::endl;
  read_epi_file(&esdata, std::string(eqtlFileName2) + ".epi");
  if (problstName != nullptr) extract_prob(&esdata, problstName);
  if (problst2exclde != nullptr) exclude_prob(&esdata, problst2exclde);
  if (eproblstName != nullptr) extract_prob(&esdata, eproblstName);
  else if (eprobe != nullptr) extract_eqtl_single_probe(&esdata, eprobe);
  if (targetsnpproblstName) {
    targetLstflg = true;
    extract_targets(&esdata, targetsnpproblstName, prb_snp);
  }
  if (snpproblstName) extract_targets(&esdata, snpproblstName, prb_snp);
  if (eproblst2exclde != nullptr) exclude_prob(&esdata, eproblst2exclde);
  else if (eprobe2rm != nullptr) exclude_eqtl_single_probe(&esdata, eprobe2rm);

  read_besd_file(&esdata, std::string(eqtlFileName2) + ".besd");
  if (esdata.rowid_.empty() && esdata.bxz_.empty()) {
    printf("ERROR: no data included in the analysis.\n");
    exit(EXIT_FAILURE);
  }

  long itemcount = 0;
  long etraitcount = 0;
  std::string outstr = "";
  std::string smrfile = std::string(outFileName) + ".smr";
  if (ssmrflag) smrfile = std::string(outFileName) + ".msmr";
  FILE* smr = fopen(smrfile.c_str(), "w");
  if (!(smr)) {
    printf("ERROR: open error %s\n", smrfile.c_str());
    exit(1);
  }
  if (ssmrflag)
    outstr =
        "Expo_ID\tExpo_Chr\tExpo_Gene\tExpo_bp\tOutco_ID\tOutco_Chr\tOutco_Gene\tOutco_bp\ttopSNP\ttopSNP_chr\ttopSNP_"
        "bp\tA1\tA2\tFreq\tb_Outco\tse_Outco\tp_Outco\tb_Expo\tse_Expo\tp_Expo\tb_SMR\tse_SMR\tp_SMR\tp_SMR_multi\tp_"
        "HEIDI\tnsnp_HEIDI\n";
  else
    outstr =
        "Expo_ID\tExpo_Chr\tExpo_Gene\tExpo_bp\tOutco_ID\tOutco_Chr\tOutco_Gene\tOutco_bp\ttopSNP\ttopSNP_chr\ttopSNP_"
        "bp\tA1\tA2\tFreq\tb_Outco\tse_Outco\tp_Outco\tb_Expo\tse_Expo\tp_Expo\tb_SMR\tse_SMR\tp_SMR\tp_HEIDI\tnsnp_"
        "HEIDI\n";
  fputs_checked(outstr.c_str(), smr);

  std::vector<int> includebk = esdata.include_;
  // Precompute dense O(1) lookup from raw outcome SNP index -> filtered index
  // in etrait._esi_include and reuse gdata buffers across outcome probes.
  std::vector<int> outcome_snp_to_filtered(etrait.snp_num_, -1);
  for (std::size_t idx = 0; idx < etrait.esi_include_.size(); ++idx) {
    outcome_snp_to_filtered[etrait.esi_include_[idx]] = static_cast<int>(idx);
  }
  const std::size_t num_outcome_snps = etrait.esi_include_.size();
  GwasData gdata;
  gdata.allele_1_.resize(num_outcome_snps);
  gdata.allele_2_.resize(num_outcome_snps);
  gdata.byz_.resize(num_outcome_snps);
  gdata.seyz_.resize(num_outcome_snps);
  gdata.freq_.resize(num_outcome_snps);
  gdata.pvalue_.resize(num_outcome_snps);
  gdata.spl_size_.resize(num_outcome_snps);
  gdata.snp_name_.resize(num_outcome_snps);
  gdata.snp_num_ = num_outcome_snps;

  int outcome_probe_wind = op_wind * 1000;
  double disp = 0.0;
  RuntimeContext inner_runtime = runtime;
  inner_runtime.mute_ = true;
  for (int ii = 0; ii < etrait.prob_num_; ii++) {
    progress(ii, disp, static_cast<int>(etrait.prob_num_));
    gdata.allele_1_.resize(num_outcome_snps);
    gdata.allele_2_.resize(num_outcome_snps);
    gdata.byz_.resize(num_outcome_snps);
    gdata.seyz_.assign(num_outcome_snps, -9.0);
    gdata.freq_.resize(num_outcome_snps);
    gdata.pvalue_.assign(num_outcome_snps, -9.0);
    gdata.spl_size_.resize(num_outcome_snps);
    gdata.snp_name_.resize(num_outcome_snps);
    gdata.snp_num_ = num_outcome_snps;
    gdata.include_.clear();

    std::string traitname = etrait.epi_prb_id_[ii];
    int traitchr = etrait.epi_chr_[ii];
    std::string traitgene = etrait.epi_gene_[ii];
    int traitbp = etrait.epi_bp_[ii];
    if (etrait.rowid_.empty()) {
      for (std::size_t j = 0; j < num_outcome_snps; ++j) {
        const int raw_snp = etrait.esi_include_[j];
        if (fabs(etrait.sexz_[ii][raw_snp] + 9) > 1e-6) {
          gdata.byz_[j] = etrait.bxz_[ii][raw_snp];
          gdata.seyz_[j] = etrait.sexz_[ii][raw_snp];
          double z = etrait.bxz_[ii][raw_snp] / etrait.sexz_[ii][raw_snp];
          double p = pchisq(z * z, 1);
          gdata.pvalue_[j] = p;
          gdata.snp_name_[j] = etrait.esi_rs_[raw_snp];
          gdata.allele_1_[j] = etrait.esi_allele1_[raw_snp];
          gdata.allele_2_[j] = etrait.esi_allele2_[raw_snp];
          gdata.include_.push_back(raw_snp);  // row id selected
        }
      }
    } else {
      std::uint64_t beta_start = etrait.cols_[ii << 1];
      std::uint64_t se_start = etrait.cols_[1 + (ii << 1)];
      std::uint64_t numsnps = se_start - beta_start;
      for (std::uint64_t j = 0; j < numsnps; ++j) {
        const int ge_rowid = etrait.rowid_[beta_start + j];
        const int idx = outcome_snp_to_filtered[ge_rowid];
        if (idx >= 0) {
          gdata.byz_[idx] = etrait.val_[beta_start + j];
          gdata.seyz_[idx] = etrait.val_[se_start + j];
          double z = etrait.val_[beta_start + j] / etrait.val_[se_start + j];
          double p = pchisq(z * z, 1);
          gdata.pvalue_[idx] = p;
          gdata.snp_name_[idx] = etrait.esi_rs_[ge_rowid];
          gdata.allele_1_[idx] = etrait.esi_allele1_[ge_rowid];
          gdata.allele_2_[idx] = etrait.esi_allele2_[ge_rowid];
          gdata.include_.push_back(idx);
        }
      }
    }
    if (gdata.snp_name_.size() < m_hetero) {
      continue;
    }
    if (cis2all) {
    } else {
      int lowerbounder = (traitbp - outcome_probe_wind) > 0 ? (traitbp - outcome_probe_wind) : 0;
      int upperbounder = traitbp + outcome_probe_wind;
      esdata.include_.clear();
      for (int j : includebk) {
        int bptmp = esdata.epi_bp_[j];
        if (esdata.epi_chr_[j] == traitchr && bptmp >= lowerbounder && bptmp <= upperbounder)
          esdata.include_.push_back(j);
      }
      if (esdata.include_.size() == 0) continue;
    }
    std::vector<SmrResult> smrrlts;
    if (ssmrflag)
      ssmr_heidi_func(smrrlts, nullptr, &bdata, &gdata, &esdata, cis_itvl, heidioffFlag, heidiskipthresh, refSNP,
                      p_hetero, ld_top, m_hetero, p_smr, threshpsmrest, ld_min, opt_hetero, expanWind, sampleoverlap,
                      pmecs, minCor, ld_top_multi, inner_runtime, analysis_options);
    else
      smr_heidi_func(smrrlts, nullptr, &bdata, &gdata, &esdata, cis_itvl, heidioffFlag, heidiskipthresh, refSNP,
                     p_hetero, ld_top, m_hetero, p_smr, threshpsmrest, new_het_mth, opt, ld_min, opt_hetero,
                     sampleoverlap, pmecs, minCor, prb_snp, targetLstflg, inner_runtime, analysis_options);
    if (smrrlts.size() > 0) {
      etraitcount++;
      itemcount += smrrlts.size();
    }
    for (auto& smrrlt : smrrlts) {
      outstr = smrrlt.probe_id_ + '\t' + atos(smrrlt.probe_chr_) + '\t' + smrrlt.gene_ + '\t' + atos(smrrlt.probe_bp_) +
               '\t' + traitname + '\t' + atos(traitchr) + '\t' + traitgene + '\t' + atos(traitbp) + '\t' + smrrlt.snp_ +
               '\t' + atos(smrrlt.snp_chr_) + '\t' + atos(smrrlt.snp_bp_) + '\t' + smrrlt.a1_ + '\t' + smrrlt.a2_ + '\t' +
               atos(smrrlt.freq_) + '\t' + atos(smrrlt.b_gwas_) + '\t' + atos(smrrlt.se_gwas_) + '\t' +
               dtos(smrrlt.p_gwas_) + '\t' + atos(smrrlt.b_eqtl_) + '\t' + atos(smrrlt.se_eqtl_) + '\t' +
               dtos(smrrlt.p_eqtl_) + '\t' + atos(smrrlt.b_smr_) + '\t' + atos(smrrlt.se_smr_) + '\t' +
               dtos(smrrlt.p_smr_) + '\t';
      if (ssmrflag)
        outstr += dtos(smrrlt.p_ssmr_) + '\t' + (smrrlt.p_het_ >= 0 ? dtos(smrrlt.p_het_) : "NA") + '\t' +
                  (smrrlt.nsnp_ > 0 ? atos(smrrlt.nsnp_ + 1) : "NA") + '\n';
      else
        outstr += (smrrlt.p_het_ >= 0 ? dtos(smrrlt.p_het_) : "NA") + '\t' +
                  (smrrlt.nsnp_ > 0 ? atos(smrrlt.nsnp_ + 1) : "NA") + '\n';
      if (fputs_checked(outstr.c_str(), smr)) {
        printf("ERROR: in writing file %s .\n", smrfile.c_str());
        exit(EXIT_FAILURE);
      }
    }
  }
  fclose(smr);
  if (ssmrflag)
    printf(
        "muti-SNP SMR and HEIDI analyses completed.\nSMR and heterogeneity analysis results of %ld exposure probes ( "
        "%ld outcome probes) have been saved in the file %s.\n",
        itemcount, etraitcount, smrfile.c_str());
  else
    printf(
        "SMR and HEIDI analyses completed.\nSMR and heterogeneity analysis results of %ld exposure probes ( %ld "
        "outcome probes) have been saved in the file %s.\n",
        itemcount, etraitcount, smrfile.c_str());
}

}  // namespace smr
