// BESD query, recode and effective sample-size estimation.
//
// Created by Futao Zhang on 10/03/2016.
// Copyright (c) 2016 Futao Zhang. All rights reserved.

#include "query.h"

#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>

#include "infra/comm_func.hpp"
#include "data/summary/epi_esi_reader.hpp"
#include "data/besd/reader.h"
#include "data/summary/qc_filter.hpp"
#include "infra/distributions.hpp"
#include "infra/string_utils.hpp"

using namespace comm_func;
using namespace distributions;
using namespace string_utils;

namespace smr {
void get_thres_sets(EqtlData* eqtlinfo, std::vector<std::string>& prbIds, std::vector<float>& beta,
                    std::vector<float>& se, std::vector<std::string>& rs, float thres) {
  // pchisq(z^2, 1) is the upper-tail survival function and decreases monotonically with z^2,
  // so pval < thres is only possible above chi_val(1, thres). chi_val is a numerical inverse,
  // so the 0.999 margin keeps this prefilter conservative: cells below the cutoff cannot pass,
  // and borderline cells still take the original pchisq path. thres >= 1.0 filters nothing.
  const double zsq_cutoff = (thres < 1.0) ? chi_val(1.0, thres) * 0.999 : 0.0;
  if (eqtlinfo->rowid_.empty()) {
    for (int i = 0; i < eqtlinfo->include_.size(); i++) {
      std::string probeId = eqtlinfo->epi_prb_id_[eqtlinfo->include_[i]];
      int probechr = eqtlinfo->epi_chr_[eqtlinfo->include_[i]];
      for (int j = 0; j < eqtlinfo->esi_include_.size(); j++) {
        if (fabs(eqtlinfo->sexz_[eqtlinfo->include_[i]][eqtlinfo->esi_include_[j]] + 9) > 1e-6) {
          int snpchr = eqtlinfo->esi_chr_[eqtlinfo->esi_include_[j]];
          std::string rstmp = eqtlinfo->esi_rs_[eqtlinfo->esi_include_[j]];
          if (snpchr == probechr) {
            float bxz = eqtlinfo->bxz_[eqtlinfo->include_[i]][eqtlinfo->esi_include_[j]];
            float sexz = eqtlinfo->sexz_[eqtlinfo->include_[i]][eqtlinfo->esi_include_[j]];
            float zxz = bxz / sexz;
            zxz *= zxz;
            // A NaN comparison is false, so NaN cells keep the original path.
            if (zxz < zsq_cutoff) continue;
            double pval = pchisq(zxz, 1);
            if (pval < thres) {
              prbIds.push_back(probeId);
              beta.push_back(bxz);
              se.push_back(sexz);
              rs.push_back(rstmp);
            }
          }
        }
      }
    }

  } else {
    for (int i = 0; i < eqtlinfo->include_.size(); i++) {
      std::string probeId = eqtlinfo->epi_prb_id_[eqtlinfo->include_[i]];
      int probechr = eqtlinfo->epi_chr_[eqtlinfo->include_[i]];

      std::uint64_t beta_start = eqtlinfo->cols_[eqtlinfo->include_[i] << 1];
      std::uint64_t se_start = eqtlinfo->cols_[1 + (eqtlinfo->include_[i] << 1)];
      std::uint64_t numsnps = se_start - beta_start;
      for (int j = 0; j < numsnps; j++) {
        int ge_rowid = eqtlinfo->rowid_[beta_start + j];
        int snpchr = eqtlinfo->esi_chr_[ge_rowid];
        std::string snptmp = eqtlinfo->esi_rs_[ge_rowid];
        if (snpchr == probechr) {
          float bxz = eqtlinfo->val_[beta_start + j];
          float sexz = eqtlinfo->val_[se_start + j];
          float zxz = bxz / sexz;
          zxz *= zxz;
          // A NaN comparison is false, so NaN cells keep the original path.
          if (zxz < zsq_cutoff) continue;
          double pval = pchisq(zxz, 1);
          if (pval < thres) {
            prbIds.push_back(probeId);
            beta.push_back(bxz);
            se.push_back(sexz);
            rs.push_back(snptmp);
          }
        }
      }
    }
  }
}

long est_n(std::vector<float>& beta, std::vector<float>& se) {
  long n;
  VectorXd Y(se.size());
  MatrixXd X(beta.size(), 2);
  for (int i = 0; i < se.size(); i++) {
    Y(i) = se[i] * se[i];
    X(i, 0) = 1.0;
    X(i, 1) = beta[i] * beta[i] - Y(i);
  }

  MatrixXd XtX_i = (X.transpose() * X).inverse();
  VectorXd w_hat = XtX_i * X.transpose() * Y;
  n = -1 / w_hat[1];
  return n;
}
void est_effect_splsize(char* eqtlsmaslstName, char* eqtlFileName, char* snplstName, char* problstName,
                        char* snplst2exclde, char* problst2exclde, float thres) {
  std::vector<std::string> prbIds;
  std::vector<float> beta;
  std::vector<float> se;
  std::vector<std::string> rs;

  std::vector<std::string> smasNames;
  if (eqtlsmaslstName != nullptr) {
    read_smas_list(smasNames, std::string(eqtlsmaslstName));
    if (smasNames.size() == 0)
      throw std::runtime_error("No eqtl summary file list in [ " + std::string(eqtlsmaslstName) + " ]");
    for (const auto& smasName : smasNames) {
      EqtlData eqtlinfo;
      read_esi_file(&eqtlinfo, smasName + ".esi");
      if (snplstName != nullptr) extract_eqtl_snp(&eqtlinfo, snplstName);
      if (snplst2exclde != nullptr) exclude_eqtl_snp(&eqtlinfo, snplst2exclde);
      read_epi_file(&eqtlinfo, smasName + ".epi");
      if (problstName != nullptr) extract_prob(&eqtlinfo, problstName);
      if (problst2exclde != nullptr) exclude_prob(&eqtlinfo, problst2exclde);
      read_besd_file(&eqtlinfo, smasName + ".besd");
      if (eqtlinfo.rowid_.empty() && eqtlinfo.bxz_.empty()) {
        printf("No data included from %s in the analysis.\n", smasName.c_str());
        exit(EXIT_FAILURE);
      }
      get_thres_sets(&eqtlinfo, prbIds, beta, se, rs, thres);
    }

  } else if (eqtlFileName != nullptr) {
    EqtlData eqtlinfo;
    read_esi_file(&eqtlinfo, std::string(eqtlFileName) + ".esi");
    if (snplstName != nullptr) extract_eqtl_snp(&eqtlinfo, snplstName);
    if (snplst2exclde != nullptr) exclude_eqtl_snp(&eqtlinfo, snplst2exclde);
    read_epi_file(&eqtlinfo, std::string(eqtlFileName) + ".epi");
    if (problstName != nullptr) extract_prob(&eqtlinfo, problstName);
    if (problst2exclde != nullptr) exclude_prob(&eqtlinfo, problst2exclde);
    read_besd_file(&eqtlinfo, std::string(eqtlFileName) + ".besd");
    if (eqtlinfo.rowid_.empty() && eqtlinfo.bxz_.empty()) {
      printf("No data included from %s in the analysis.\n", eqtlFileName);
      exit(EXIT_FAILURE);
    }
    get_thres_sets(&eqtlinfo, prbIds, beta, se, rs, thres);

  } else {
    throw std::runtime_error(
        "Error: please input eQTL summary data files list or eQTL summary data by the flag --beqtl-summaries or "
        "--beqtl-summary.");
  }

  std::cout << prbIds.size() << " eQTLs are inluded to estimate the effective population size." << std::endl;
  ///////

  std::string tstfile = "tst.top.bse.txt";
  std::ofstream tst(tstfile.c_str());
  if (!tst) throw std::runtime_error("Error: can not open the fam file " + tstfile + " to save!");

  tst << "Probe" << '\t' << "SNP" << '\t' << "b" << '\t' << "se" << '\n';

  for (int i = 0; i < beta.size(); i++) {
    tst << prbIds[i] << '\t' << rs[i] << '\t' << beta[i] << '\t' << se[i] << '\n';
  }

  tst.close();

  //////

  long n = est_n(beta, se);
  std::cout << "The estimated effective population size is: " << n << std::endl;
}

void make_cojo(char* outFileName, char* eqtlFileName, char* snplstName, char* snplst2exclde, char* problstName,
               char* problst2exclde, char* genelistName, bool bFlag) {
  EqtlData eqtlinfo;
  std::cout << std::endl << "Reading eQTL summary data..." << std::endl;
  if (eqtlFileName != nullptr) {
    read_esi_file(&eqtlinfo, std::string(eqtlFileName) + ".esi");
    if (snplstName != nullptr) extract_eqtl_snp(&eqtlinfo, snplstName);
    if (snplst2exclde != nullptr) exclude_eqtl_snp(&eqtlinfo, snplst2exclde);
    read_epi_file(&eqtlinfo, std::string(eqtlFileName) + ".epi");
    if (problstName != nullptr) extract_prob(&eqtlinfo, problstName);
    if (genelistName != nullptr) extract_prob_by_gene(&eqtlinfo, genelistName);
    if (problst2exclde != nullptr) exclude_prob(&eqtlinfo, problst2exclde);
    read_besd_file(&eqtlinfo, std::string(eqtlFileName) + ".besd");
    if (eqtlinfo.rowid_.empty() && eqtlinfo.bxz_.empty()) {
      printf("No data included from %s in the analysis.\n", eqtlFileName);
      exit(EXIT_FAILURE);
    }

  } else
    throw std::runtime_error(
        "Error: please input the eQTL summary information for the eQTL data files by the option --beqtl-summary.");

  std::vector<int> out_esi_id;
  std::vector<int> out_epi_id;
  std::vector<float> out_beta;
  std::vector<float> out_se;
  std::vector<double> out_pval;
  if (eqtlinfo.val_num_ == 0) {
    for (std::uint32_t i = 0; i < eqtlinfo.prob_num_; i++) {
      for (std::uint32_t j = 0; j < eqtlinfo.snp_num_; j++) {
        double beta = eqtlinfo.bxz_[i][j];
        double se = eqtlinfo.sexz_[i][j];
        if (fabs(se + 9) < 1e-6) continue;
        double zsxz = beta / se;
        double pxz = pchisq(zsxz * zsxz, 1);
        out_esi_id.push_back(j);
        out_epi_id.push_back(i);
        out_beta.push_back(beta);
        out_se.push_back(se);
        out_pval.push_back(pxz);
      }
    }
  } else {
    for (std::uint32_t i = 0; i < eqtlinfo.prob_num_; i++) {
      std::uint64_t proid = eqtlinfo.include_[i];
      std::uint64_t pos = eqtlinfo.cols_[proid << 1];
      std::uint64_t pos1 = eqtlinfo.cols_[(proid << 1) + 1];
      std::uint64_t num = pos1 - pos;
      for (int j = 0; j < num; j++) {
        double beta = eqtlinfo.val_[pos + j];
        double se = eqtlinfo.val_[pos + j + num];
        double zsxz = beta / se;
        double pxz = pchisq(zsxz * zsxz, 1);

        out_esi_id.push_back(eqtlinfo.rowid_[pos + j]);
        out_epi_id.push_back(i);
        out_beta.push_back(beta);
        out_se.push_back(se);
        out_pval.push_back(pxz);
      }
    }
  }

  std::string smrfile = std::string(outFileName) + ".raw";
  std::ofstream smr(smrfile.c_str());
  if (!smr) throw std::runtime_error("Error: can not open the fam file " + smrfile + " to save!");

  smr << "ProbeID" << '\t' << "SNP" << '\t' << "Chr" << '\t' << "A1" << '\t' << "A2" << '\t' << "b" << '\t' << "SE"
      << '\t' << "p" << '\n';

  for (int i = 0; i < out_esi_id.size(); i++) {
    smr << eqtlinfo.epi_prb_id_[out_epi_id[i]] << '\t' << eqtlinfo.esi_rs_[out_esi_id[i]] << '\t'
        << eqtlinfo.esi_chr_[out_esi_id[i]] << '\t' << eqtlinfo.esi_allele1_[out_esi_id[i]] << '\t'
        << eqtlinfo.esi_allele2_[out_esi_id[i]] << '\t' << out_beta[i] << '\t' << out_se[i] << '\t' << out_pval[i]
        << '\n';
  }

  smr.close();
  std::cout << "Extracted results of " << out_esi_id.size()
            << " items have been saved in the plaint text file [" + smrfile + "]." << std::endl;
}

/*
    Function:
        lookup eqtl summary date, and filter by some conditions, such as p_value,
        chromosome number, et al.

    Arguments:
        outFileName: output file name.
        eqtlFileName: eqtl summary file name prefix.

 */

void lookup(char* outFileName, char* eqtlFileName, char* snplstName, char* problstName, char* genelistName,
            double plookup, bool bFlag, int chr, int prbchr, int snpchr, char* snprs, char* fromsnprs, char* tosnprs,
            char* prbname, char* fromprbname, char* toprbname, int snpWind, int prbWind, char* genename, int fromsnpkb,
            int tosnpkb, int fromprbkb, int toprbkb, bool snpwindFlag, bool prbwindFlag, bool cis_flag, int cis_itvl,
            char* snpproblstName) {
  std::string logstr;
  int flag4chr = 0;
  if (chr != 0) flag4chr++;
  if (prbchr != 0 || snpchr != 0) flag4chr++;
  if (flag4chr == 2) {
    logstr =
        "WARNING: --chr is not surpposed to use together with --probe-chr \
                or --snp-chr. --chr will be disabled.\n";
    chr = 0;
    fputs(logstr.c_str(), stdout);
  }

  std::unordered_map<std::string, std::string> prb_snp;
  EqtlData eqtlinfo;

  std::cout << std::endl << "Reading eQTL summary data..." << std::endl;
  // eqtlFileName if prefix of eqtl summary data. it contain epi, esi and besd file.
  if (eqtlFileName != nullptr) {
    read_epi_file(&eqtlinfo, std::string(eqtlFileName) + ".epi");
    epi_man(&eqtlinfo, problstName, genelistName, chr, prbchr, prbname, fromprbname, toprbname, prbWind, fromprbkb,
            toprbkb, prbwindFlag, genename);

    read_esi_file(&eqtlinfo, std::string(eqtlFileName) + ".esi");
    esi_man(&eqtlinfo, snplstName, chr, snpchr, snprs, fromsnprs, tosnprs, snpWind, fromsnpkb, tosnpkb, snpwindFlag,
            cis_flag, cis_itvl, prbname);

    if (snpproblstName) extract_targets(&eqtlinfo, snpproblstName, prb_snp);

    read_besd_file(&eqtlinfo, std::string(eqtlFileName) + ".besd");
    if (eqtlinfo.rowid_.empty() && eqtlinfo.bxz_.empty()) {
      printf("No data included from %s in the analysis.\n", eqtlFileName);
      exit(EXIT_FAILURE);
    }
  } else
    throw std::runtime_error(
        "Error: please input the eQTL summary information for the eQTL data files by the option --beqtl-summary.\n");

  std::vector<int> out_esi_id;
  std::vector<int> out_epi_id;
  std::vector<float> out_beta;
  std::vector<float> out_se;
  std::vector<double> out_pval;
  // pchisq(z^2, 1) is the upper-tail survival function and decreases monotonically with z^2,
  // so pxz <= plookup requires z^2 >= chi_val(1, plookup). chi_val is a numerical inverse whose
  // stepping stops at walk < 1e-8 (so it can slightly undershoot or overshoot the exact critical
  // value). Scaling it by 0.999 for plookup < 1.0 puts the cutoff safely below the true threshold:
  // cells below the cutoff have pxz > plookup, while borderline cells at or above it still take
  // the original pchisq path. For plookup >= 1.0 nothing can be filtered out (cutoff = 0.0).
  const double zsq_cutoff = (plookup < 1.0) ? chi_val(1.0, plookup) * 0.999 : 0.0;
  if (eqtlinfo.val_num_ == 0) {
    for (std::uint32_t i = 0; i < eqtlinfo.prob_num_; i++) {
      std::string rstarget = "";
      if (snpproblstName) {
        auto iter = prb_snp.find(eqtlinfo.epi_prb_id_[i]);
        rstarget = iter->second;
      }

      for (std::uint32_t j = 0; j < eqtlinfo.snp_num_; j++) {
        if (!snpproblstName || (snpproblstName && (rstarget == eqtlinfo.esi_rs_[j]))) {
          double beta = eqtlinfo.bxz_[i][j];
          double se = eqtlinfo.sexz_[i][j];
          if (fabs(se + 9) < 1e-6) continue;
          double zsxz, pxz;
          if (beta == 0.0 && se == 0.0) {
            pxz = 1.0;
          } else {
            zsxz = beta / se;
            // NaN zsxz*zsxz makes this comparison false, preserving the original NaN path.
            if (zsxz * zsxz < zsq_cutoff) continue;
            pxz = pchisq(zsxz * zsxz, 1);
            if (pxz == 0.0) {
              printf("WARNING: p-value of 0 found in the query format and changed to min double value %e.\n",
                     __DBL_MIN__);
              pxz = __DBL_MIN__;
            }
          }

          if (pxz <= plookup) {
            out_esi_id.push_back(j);
            out_epi_id.push_back(i);
            out_beta.push_back(beta);
            out_se.push_back(se);
            out_pval.push_back(pxz);
          }
        }
      }
    }
  } else {
    for (std::uint32_t i = 0; i < eqtlinfo.prob_num_; i++) {
      std::uint64_t proid = eqtlinfo.include_[i];
      std::uint64_t pos = eqtlinfo.cols_[proid << 1];
      std::uint64_t pos1 = eqtlinfo.cols_[(proid << 1) + 1];
      std::uint64_t num = pos1 - pos;
      std::string rstarget = "";
      if (snpproblstName) {
        auto iter = prb_snp.find(eqtlinfo.epi_prb_id_[proid]);
        rstarget = iter->second;
      }
      for (int j = 0; j < num; j++) {
        if (!snpproblstName || (snpproblstName && (rstarget == eqtlinfo.esi_rs_[eqtlinfo.rowid_[pos + j]]))) {
          double beta = eqtlinfo.val_[pos + j];
          double se = eqtlinfo.val_[pos + j + num];
          double zsxz, pxz;
          if (beta == 0.0 && se == 0.0) {
            pxz = 1.0;
          } else {
            zsxz = beta / se;
            // NaN zsxz*zsxz makes this comparison false, preserving the original NaN path.
            if (zsxz * zsxz < zsq_cutoff) continue;
            pxz = pchisq(zsxz * zsxz, 1);
            if (pxz == 0.0) {
              printf("WARNING: p-value of 0 found in the query format and changed to min double value %e.\n",
                     __DBL_MIN__);
              pxz = __DBL_MIN__;
            }
          }
          if (pxz <= plookup) {
            out_esi_id.push_back(eqtlinfo.rowid_[pos + j]);
            out_epi_id.push_back(i);
            out_beta.push_back(beta);
            out_se.push_back(se);
            out_pval.push_back(pxz);
          }
        }
      }
    }
  }

  std::string smrfile = std::string(outFileName) + ".txt";
  std::ofstream smr(smrfile.c_str());
  if (!smr) throw std::runtime_error("Error: can not open the file " + smrfile + " to save!");

  smr << "SNP" << '\t' << "Chr" << '\t' << "BP" << '\t' << "A1" << '\t' << "A2" << '\t' << "Freq" << '\t' << "Probe"
      << '\t' << "Probe_Chr" << '\t' << "Probe_bp" << '\t' << "Gene" << '\t' << "Orientation" << '\t' << "b" << '\t'
      << "SE" << '\t' << "p" << '\n';

  for (int i = 0; i < out_esi_id.size(); i++) {
    smr << eqtlinfo.esi_rs_[out_esi_id[i]] << '\t' << eqtlinfo.esi_chr_[out_esi_id[i]] << '\t'
        << eqtlinfo.esi_bp_[out_esi_id[i]] << '\t' << eqtlinfo.esi_allele1_[out_esi_id[i]] << '\t'
        << eqtlinfo.esi_allele2_[out_esi_id[i]] << '\t'
        << ((eqtlinfo.esi_freq_[out_esi_id[i]] + 9 > 1e-6) ? atos(eqtlinfo.esi_freq_[out_esi_id[i]]) : "NA") << '\t'
        << eqtlinfo.epi_prb_id_[out_epi_id[i]] << '\t' << eqtlinfo.epi_chr_[out_epi_id[i]] << '\t'
        << eqtlinfo.epi_bp_[out_epi_id[i]] << '\t' << eqtlinfo.epi_gene_[out_epi_id[i]] << '\t'
        << eqtlinfo.epi_orien_[out_epi_id[i]] << '\t' << out_beta[i] << '\t' << out_se[i] << '\t' << out_pval[i]
        << '\n';
  }

  smr.close();
  std::cout << "Extracted results of " << out_esi_id.size() << " SNPs have been saved in the file [" + smrfile + "]."
            << std::endl;
}


}  // namespace smr
