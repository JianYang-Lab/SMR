// Dual-xQTL (exposure-to-outcome) SMR workflow.

#include "e2e_workflow.h"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>

#include "CommFunc.hpp"
#include "SMR_data.hpp"
#include "StatFunc.hpp"
#include "StrFunc.hpp"

using namespace CommFunc;
using namespace StatFunc;
using namespace StrFunc;

namespace SMRDATA {

void smr_e2e(char* outFileName, char* bFileName, char* eqtlFileName, char* eqtlFileName2, double maf, char* indilstName,
             char* snplstName, char* problstName, char* oproblstName, char* eproblstName, bool bFlag, double p_hetero,
             double ld_top, int m_hetero, int opt_hetero, char* indilst2remove, char* snplst2exclde,
             char* problst2exclde, char* oproblst2exclde, char* eproblst2exclde, double p_smr, char* refSNP,
             bool heidioffFlag, double heidiskipthresh, int cis_itvl, char* traitlstName, int op_wind, char* oprobe,
             char* eprobe, char* oprobe2rm, char* eprobe2rm, double threshpsmrest, bool new_het_mth, bool opt,
             double ld_min, bool cis2all, bool sampleoverlap, double pmecs, int minCor, bool ssmrflag, int expanWind,
             double ld_top_multi, char* targetsnpproblstName, char* snpproblstName, double afthresh,
             double percenthresh) {
  // here eqtlFileName is the outcome and eqtlFileName2 is the exposure.
  // in the main we pass the outcome (eqtlFileName2) to eqtlFileName
  // and the exposure (eqtlFileName) to eqtlFileName2
  setNbThreads(thread_num);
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
  eqtlInfo etrait;
  eqtlInfo esdata;
  bInfo bdata;
  bool heidiFlag = false;

  const bool need_ld = !heidioffFlag || ssmrflag;
  if (need_ld && bFileName == nullptr)
    throw std::runtime_error("Error: please input Plink file for SMR analysis by the flag --bfile.");
  if (eqtlFileName == nullptr)
    throw std::runtime_error("Error: please input eQTL summary data for SMR analysis by the flag --eqtl-summary.");
  if (refSNP != nullptr) heidiFlag = true;
  if (problstName != nullptr)
    std::cout << "WARNING: --extract-probe works when the probes are used as either exposures dataset or outcomes.\n"
              << std::endl;
  read_esifile(&etrait, std::string(eqtlFileName) + ".esi");
  if (snplstName != nullptr) extract_eqtl_snp(&etrait, snplstName);
  if (snplst2exclde != nullptr) exclude_eqtl_snp(&etrait, snplst2exclde);
  read_epifile(&etrait, std::string(eqtlFileName) + ".epi");
  if (problstName != nullptr) extract_prob(&etrait, problstName);
  if (problst2exclde != nullptr) exclude_prob(&etrait, problst2exclde);
  if (oproblstName != nullptr) extract_prob(&etrait, oproblstName);
  else if (oprobe != nullptr) extract_eqtl_single_probe(&etrait, oprobe);
  if (oproblst2exclde != nullptr) exclude_prob(&etrait, oproblst2exclde);
  else if (oprobe2rm != nullptr) exclude_eqtl_single_probe(&etrait, oprobe2rm);

  read_besdfile(&etrait, std::string(eqtlFileName) + ".besd");
  if (etrait._rowid.empty() && etrait._bxz.empty()) {
    printf("No data included in the analysis.\n");
    exit(EXIT_FAILURE);
  }
  read_esifile(&esdata, std::string(eqtlFileName2) + ".esi");
  if (need_ld) {
    read_famfile(&bdata, std::string(bFileName) + ".fam");
    if (indilstName != nullptr) keep_indi(&bdata, indilstName);
    if (indilst2remove != nullptr) remove_indi(&bdata, indilst2remove);
    read_bimfile(&bdata, std::string(bFileName) + ".bim");
    allele_check(&bdata, &etrait, &esdata);
    // if no snp left after check
    read_bedfile(&bdata, std::string(bFileName) + ".bed");
    if (bdata._mu.empty()) calcu_mu(&bdata);
    if (maf > 0) {
      filter_snp_maf(&bdata, maf);
      update_geIndx(&bdata, &etrait, &esdata);
    }
    if (forcefrqck) {
      double prop = freq_check(&bdata, &etrait, &esdata, afthresh, percenthresh);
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
    if (forcefrqck) {
      double prop = freq_check(&etrait, &esdata, afthresh, percenthresh);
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
  read_epifile(&esdata, std::string(eqtlFileName2) + ".epi");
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

  read_besdfile(&esdata, std::string(eqtlFileName2) + ".besd");
  if (esdata._rowid.empty() && esdata._bxz.empty()) {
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
  if (fputs_checked(outstr.c_str(), smr)) {
    printf("ERROR: in writing file %s .\n", smrfile.c_str());
    exit(EXIT_FAILURE);
  }

  std::vector<int> includebk = esdata._include;
  // Precompute dense O(1) lookup from raw outcome SNP index -> filtered index
  // in etrait._esi_include and reuse gdata buffers across outcome probes.
  std::vector<int> outcome_snp_to_filtered(etrait._snpNum, -1);
  for (std::size_t idx = 0; idx < etrait._esi_include.size(); ++idx) {
    outcome_snp_to_filtered[etrait._esi_include[idx]] = static_cast<int>(idx);
  }
  const std::size_t num_outcome_snps = etrait._esi_include.size();
  gwasData gdata;
  gdata.allele_1.resize(num_outcome_snps);
  gdata.allele_2.resize(num_outcome_snps);
  gdata.byz.resize(num_outcome_snps);
  gdata.seyz.resize(num_outcome_snps);
  gdata.freq.resize(num_outcome_snps);
  gdata.pvalue.resize(num_outcome_snps);
  gdata.splSize.resize(num_outcome_snps);
  gdata.snpName.resize(num_outcome_snps);
  gdata.snpNum = num_outcome_snps;

  int outcome_probe_wind = op_wind * 1000;
  double disp = 0.0;
  const bool prev_mute = mute;
  for (int ii = 0; ii < etrait._probNum; ii++) {
    progress(ii, disp, static_cast<int>(etrait._probNum));
    gdata.allele_1.resize(num_outcome_snps);
    gdata.allele_2.resize(num_outcome_snps);
    gdata.byz.resize(num_outcome_snps);
    gdata.seyz.assign(num_outcome_snps, -9.0);
    gdata.freq.resize(num_outcome_snps);
    gdata.pvalue.assign(num_outcome_snps, -9.0);
    gdata.splSize.resize(num_outcome_snps);
    gdata.snpName.resize(num_outcome_snps);
    gdata.snpNum = num_outcome_snps;
    gdata._include.clear();

    std::string traitname = etrait._epi_prbID[ii];
    int traitchr = etrait._epi_chr[ii];
    std::string traitgene = etrait._epi_gene[ii];
    int traitbp = etrait._epi_bp[ii];
    if (etrait._rowid.empty()) {
      for (std::size_t j = 0; j < num_outcome_snps; ++j) {
        const int raw_snp = etrait._esi_include[j];
        if (fabs(etrait._sexz[ii][raw_snp] + 9) > 1e-6) {
          gdata.byz[j] = etrait._bxz[ii][raw_snp];
          gdata.seyz[j] = etrait._sexz[ii][raw_snp];
          double z = etrait._bxz[ii][raw_snp] / etrait._sexz[ii][raw_snp];
          double p = pchisq(z * z, 1);
          gdata.pvalue[j] = p;
          gdata.snpName[j] = etrait._esi_rs[raw_snp];
          gdata.allele_1[j] = etrait._esi_allele1[raw_snp];
          gdata.allele_2[j] = etrait._esi_allele2[raw_snp];
          gdata._include.push_back(raw_snp);  // row id selected
        }
      }
    } else {
      std::uint64_t beta_start = etrait._cols[ii << 1];
      std::uint64_t se_start = etrait._cols[1 + (ii << 1)];
      std::uint64_t numsnps = se_start - beta_start;
      for (std::uint64_t j = 0; j < numsnps; ++j) {
        const int ge_rowid = etrait._rowid[beta_start + j];
        const int idx = outcome_snp_to_filtered[ge_rowid];
        if (idx >= 0) {
          gdata.byz[idx] = etrait._val[beta_start + j];
          gdata.seyz[idx] = etrait._val[se_start + j];
          double z = etrait._val[beta_start + j] / etrait._val[se_start + j];
          double p = pchisq(z * z, 1);
          gdata.pvalue[idx] = p;
          gdata.snpName[idx] = etrait._esi_rs[ge_rowid];
          gdata.allele_1[idx] = etrait._esi_allele1[ge_rowid];
          gdata.allele_2[idx] = etrait._esi_allele2[ge_rowid];
          gdata._include.push_back(idx);
        }
      }
    }
    if (gdata.snpName.size() < m_hetero) {
      continue;
    }
    if (cis2all) {
    } else {
      int lowerbounder = (traitbp - outcome_probe_wind) > 0 ? (traitbp - outcome_probe_wind) : 0;
      int upperbounder = traitbp + outcome_probe_wind;
      esdata._include.clear();
      for (int j : includebk) {
        int bptmp = esdata._epi_bp[j];
        if (esdata._epi_chr[j] == traitchr && bptmp >= lowerbounder && bptmp <= upperbounder)
          esdata._include.push_back(j);
      }
      if (esdata._include.size() == 0) continue;
    }
    std::vector<SMRRLT> smrrlts;
    mute = true;
    if (ssmrflag)
      ssmr_heidi_func(smrrlts, nullptr, &bdata, &gdata, &esdata, cis_itvl, heidioffFlag, heidiskipthresh, refSNP,
                      p_hetero, ld_top, m_hetero, p_smr, threshpsmrest, ld_min, opt_hetero, expanWind, sampleoverlap,
                      pmecs, minCor, ld_top_multi);
    else
      smr_heidi_func(smrrlts, nullptr, &bdata, &gdata, &esdata, cis_itvl, heidioffFlag, heidiskipthresh, refSNP,
                     p_hetero, ld_top, m_hetero, p_smr, threshpsmrest, new_het_mth, opt, ld_min, opt_hetero,
                     sampleoverlap, pmecs, minCor, prb_snp, targetLstflg);
    if (smrrlts.size() > 0) {
      etraitcount++;
      itemcount += smrrlts.size();
    }
    for (auto& smrrlt : smrrlts) {
      outstr = smrrlt.ProbeID + '\t' + atos(smrrlt.ProbeChr) + '\t' + smrrlt.Gene + '\t' + atos(smrrlt.Probe_bp) +
               '\t' + traitname + '\t' + atos(traitchr) + '\t' + traitgene + '\t' + atos(traitbp) + '\t' + smrrlt.SNP +
               '\t' + atos(smrrlt.SNP_Chr) + '\t' + atos(smrrlt.SNP_bp) + '\t' + smrrlt.A1 + '\t' + smrrlt.A2 + '\t' +
               atos(smrrlt.Freq) + '\t' + atos(smrrlt.b_GWAS) + '\t' + atos(smrrlt.se_GWAS) + '\t' +
               dtos(smrrlt.p_GWAS) + '\t' + atos(smrrlt.b_eQTL) + '\t' + atos(smrrlt.se_eQTL) + '\t' +
               dtos(smrrlt.p_eQTL) + '\t' + atos(smrrlt.b_SMR) + '\t' + atos(smrrlt.se_SMR) + '\t' +
               dtos(smrrlt.p_SMR) + '\t';
      if (ssmrflag)
        outstr += dtos(smrrlt.p_SSMR) + '\t' + (smrrlt.p_HET >= 0 ? dtos(smrrlt.p_HET) : "NA") + '\t' +
                  (smrrlt.nsnp > 0 ? atos(smrrlt.nsnp + 1) : "NA") + '\n';
      else
        outstr += (smrrlt.p_HET >= 0 ? dtos(smrrlt.p_HET) : "NA") + '\t' +
                  (smrrlt.nsnp > 0 ? atos(smrrlt.nsnp + 1) : "NA") + '\n';
      if (fputs_checked(outstr.c_str(), smr)) {
        printf("ERROR: in writing file %s .\n", smrfile.c_str());
        exit(EXIT_FAILURE);
      }
    }
  }
  mute = prev_mute;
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

}  // namespace SMRDATA
