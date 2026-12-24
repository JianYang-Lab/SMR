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

#include "CommFunc.hpp"
#include "SMR_data.hpp"
#include "StatFunc.hpp"
#include "StrFunc.hpp"

using namespace CommFunc;
using namespace StatFunc;
using namespace StrFunc;

namespace SMRDATA {
void get_thres_sets(eqtlInfo* eqtlinfo, std::vector<std::string>& prbIds, std::vector<float>& beta,
                    std::vector<float>& se, std::vector<std::string>& rs, float thres) {
  // pchisq(z^2, 1) is the upper-tail survival function and decreases monotonically with z^2,
  // so pval < thres is only possible above chi_val(1, thres). chi_val is a numerical inverse,
  // so the 0.999 margin keeps this prefilter conservative: cells below the cutoff cannot pass,
  // and borderline cells still take the original pchisq path. thres >= 1.0 filters nothing.
  const double zsq_cutoff = (thres < 1.0) ? chi_val(1.0, thres) * 0.999 : 0.0;
  if (eqtlinfo->_rowid.empty()) {
    for (int i = 0; i < eqtlinfo->_include.size(); i++) {
      std::string probeId = eqtlinfo->_epi_prbID[eqtlinfo->_include[i]];
      int probechr = eqtlinfo->_epi_chr[eqtlinfo->_include[i]];
      for (int j = 0; j < eqtlinfo->_esi_include.size(); j++) {
        if (fabs(eqtlinfo->_sexz[eqtlinfo->_include[i]][eqtlinfo->_esi_include[j]] + 9) > 1e-6) {
          int snpchr = eqtlinfo->_esi_chr[eqtlinfo->_esi_include[j]];
          std::string rstmp = eqtlinfo->_esi_rs[eqtlinfo->_esi_include[j]];
          if (snpchr == probechr) {
            float bxz = eqtlinfo->_bxz[eqtlinfo->_include[i]][eqtlinfo->_esi_include[j]];
            float sexz = eqtlinfo->_sexz[eqtlinfo->_include[i]][eqtlinfo->_esi_include[j]];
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
    for (int i = 0; i < eqtlinfo->_include.size(); i++) {
      std::string probeId = eqtlinfo->_epi_prbID[eqtlinfo->_include[i]];
      int probechr = eqtlinfo->_epi_chr[eqtlinfo->_include[i]];

      std::uint64_t beta_start = eqtlinfo->_cols[eqtlinfo->_include[i] << 1];
      std::uint64_t se_start = eqtlinfo->_cols[1 + (eqtlinfo->_include[i] << 1)];
      std::uint64_t numsnps = se_start - beta_start;
      for (int j = 0; j < numsnps; j++) {
        int ge_rowid = eqtlinfo->_rowid[beta_start + j];
        int snpchr = eqtlinfo->_esi_chr[ge_rowid];
        std::string snptmp = eqtlinfo->_esi_rs[ge_rowid];
        if (snpchr == probechr) {
          float bxz = eqtlinfo->_val[beta_start + j];
          float sexz = eqtlinfo->_val[se_start + j];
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
    read_smaslist(smasNames, std::string(eqtlsmaslstName));
    if (smasNames.size() == 0)
      throw std::runtime_error("No eqtl summary file list in [ " + std::string(eqtlsmaslstName) + " ]");
    for (const auto& smasName : smasNames) {
      eqtlInfo eqtlinfo;
      read_esifile(&eqtlinfo, smasName + ".esi");
      if (snplstName != nullptr) extract_eqtl_snp(&eqtlinfo, snplstName);
      if (snplst2exclde != nullptr) exclude_eqtl_snp(&eqtlinfo, snplst2exclde);
      read_epifile(&eqtlinfo, smasName + ".epi");
      if (problstName != nullptr) extract_prob(&eqtlinfo, problstName);
      if (problst2exclde != nullptr) exclude_prob(&eqtlinfo, problst2exclde);
      read_besdfile(&eqtlinfo, smasName + ".besd");
      if (eqtlinfo._rowid.empty() && eqtlinfo._bxz.empty()) {
        printf("No data included from %s in the analysis.\n", smasName.c_str());
        exit(EXIT_FAILURE);
      }
      get_thres_sets(&eqtlinfo, prbIds, beta, se, rs, thres);
    }

  } else if (eqtlFileName != nullptr) {
    eqtlInfo eqtlinfo;
    read_esifile(&eqtlinfo, std::string(eqtlFileName) + ".esi");
    if (snplstName != nullptr) extract_eqtl_snp(&eqtlinfo, snplstName);
    if (snplst2exclde != nullptr) exclude_eqtl_snp(&eqtlinfo, snplst2exclde);
    read_epifile(&eqtlinfo, std::string(eqtlFileName) + ".epi");
    if (problstName != nullptr) extract_prob(&eqtlinfo, problstName);
    if (problst2exclde != nullptr) exclude_prob(&eqtlinfo, problst2exclde);
    read_besdfile(&eqtlinfo, std::string(eqtlFileName) + ".besd");
    if (eqtlinfo._rowid.empty() && eqtlinfo._bxz.empty()) {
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
  eqtlInfo eqtlinfo;
  std::cout << std::endl << "Reading eQTL summary data..." << std::endl;
  if (eqtlFileName != nullptr) {
    read_esifile(&eqtlinfo, std::string(eqtlFileName) + ".esi");
    if (snplstName != nullptr) extract_eqtl_snp(&eqtlinfo, snplstName);
    if (snplst2exclde != nullptr) exclude_eqtl_snp(&eqtlinfo, snplst2exclde);
    read_epifile(&eqtlinfo, std::string(eqtlFileName) + ".epi");
    if (problstName != nullptr) extract_prob(&eqtlinfo, problstName);
    if (genelistName != nullptr) extract_prob_by_gene(&eqtlinfo, genelistName);
    if (problst2exclde != nullptr) exclude_prob(&eqtlinfo, problst2exclde);
    read_besdfile(&eqtlinfo, std::string(eqtlFileName) + ".besd");
    if (eqtlinfo._rowid.empty() && eqtlinfo._bxz.empty()) {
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
  if (eqtlinfo._valNum == 0) {
    for (std::uint32_t i = 0; i < eqtlinfo._probNum; i++) {
      for (std::uint32_t j = 0; j < eqtlinfo._snpNum; j++) {
        double beta = eqtlinfo._bxz[i][j];
        double se = eqtlinfo._sexz[i][j];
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
    if (eqtlinfo._val.size() == 0) {
      throw std::runtime_error("Error: No data extracted from the input, please check.");
    }

    for (std::uint32_t i = 0; i < eqtlinfo._probNum; i++) {
      std::uint64_t proid = eqtlinfo._include[i];
      std::uint64_t pos = eqtlinfo._cols[proid << 1];
      std::uint64_t pos1 = eqtlinfo._cols[(proid << 1) + 1];
      std::uint64_t num = pos1 - pos;
      for (int j = 0; j < num; j++) {
        double beta = eqtlinfo._val[pos + j];
        double se = eqtlinfo._val[pos + j + num];
        double zsxz = beta / se;
        double pxz = pchisq(zsxz * zsxz, 1);

        out_esi_id.push_back(eqtlinfo._rowid[pos + j]);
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
    smr << eqtlinfo._epi_prbID[out_epi_id[i]] << '\t' << eqtlinfo._esi_rs[out_esi_id[i]] << '\t'
        << eqtlinfo._esi_chr[out_esi_id[i]] << '\t' << eqtlinfo._esi_allele1[out_esi_id[i]] << '\t'
        << eqtlinfo._esi_allele2[out_esi_id[i]] << '\t' << out_beta[i] << '\t' << out_se[i] << '\t' << out_pval[i]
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
  eqtlInfo eqtlinfo;

  std::cout << std::endl << "Reading eQTL summary data..." << std::endl;
  // eqtlFileName if prefix of eqtl summary data. it contain epi, esi and besd file.
  if (eqtlFileName != nullptr) {
    read_epifile(&eqtlinfo, std::string(eqtlFileName) + ".epi");
    epi_man(&eqtlinfo, problstName, genelistName, chr, prbchr, prbname, fromprbname, toprbname, prbWind, fromprbkb,
            toprbkb, prbwindFlag, genename);

    read_esifile(&eqtlinfo, std::string(eqtlFileName) + ".esi");
    esi_man(&eqtlinfo, snplstName, chr, snpchr, snprs, fromsnprs, tosnprs, snpWind, fromsnpkb, tosnpkb, snpwindFlag,
            cis_flag, cis_itvl, prbname);

    if (snpproblstName) extract_targets(&eqtlinfo, snpproblstName, prb_snp);

    read_besdfile(&eqtlinfo, std::string(eqtlFileName) + ".besd");
    if (eqtlinfo._rowid.empty() && eqtlinfo._bxz.empty()) {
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
  if (eqtlinfo._valNum == 0) {
    for (std::uint32_t i = 0; i < eqtlinfo._probNum; i++) {
      std::string rstarget = "";
      if (snpproblstName) {
        auto iter = prb_snp.find(eqtlinfo._epi_prbID[i]);
        if (iter == prb_snp.end()) {
          printf("ERROR: Bugs found.\n ");
          exit(EXIT_FAILURE);
        }
        rstarget = iter->second;
      }

      for (std::uint32_t j = 0; j < eqtlinfo._snpNum; j++) {
        if (!snpproblstName || (snpproblstName && (rstarget == eqtlinfo._esi_rs[j]))) {
          double beta = eqtlinfo._bxz[i][j];
          double se = eqtlinfo._sexz[i][j];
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
    if (eqtlinfo._val.size() == 0) {
      throw std::runtime_error("Error: No data extracted from the input, please check.\n");
    }

    for (std::uint32_t i = 0; i < eqtlinfo._probNum; i++) {
      std::uint64_t proid = eqtlinfo._include[i];
      std::uint64_t pos = eqtlinfo._cols[proid << 1];
      std::uint64_t pos1 = eqtlinfo._cols[(proid << 1) + 1];
      std::uint64_t num = pos1 - pos;
      std::string rstarget = "";
      if (snpproblstName) {
        auto iter = prb_snp.find(eqtlinfo._epi_prbID[proid]);
        if (iter == prb_snp.end()) {
          printf("ERROR: Bugs found.\n ");
          exit(EXIT_FAILURE);
        }
        rstarget = iter->second;
      }
      for (int j = 0; j < num; j++) {
        if (!snpproblstName || (snpproblstName && (rstarget == eqtlinfo._esi_rs[eqtlinfo._rowid[pos + j]]))) {
          double beta = eqtlinfo._val[pos + j];
          double se = eqtlinfo._val[pos + j + num];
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
            out_esi_id.push_back(eqtlinfo._rowid[pos + j]);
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
    smr << eqtlinfo._esi_rs[out_esi_id[i]] << '\t' << eqtlinfo._esi_chr[out_esi_id[i]] << '\t'
        << eqtlinfo._esi_bp[out_esi_id[i]] << '\t' << eqtlinfo._esi_allele1[out_esi_id[i]] << '\t'
        << eqtlinfo._esi_allele2[out_esi_id[i]] << '\t'
        << ((eqtlinfo._esi_freq[out_esi_id[i]] + 9 > 1e-6) ? atos(eqtlinfo._esi_freq[out_esi_id[i]]) : "NA") << '\t'
        << eqtlinfo._epi_prbID[out_epi_id[i]] << '\t' << eqtlinfo._epi_chr[out_epi_id[i]] << '\t'
        << eqtlinfo._epi_bp[out_epi_id[i]] << '\t' << eqtlinfo._epi_gene[out_epi_id[i]] << '\t'
        << eqtlinfo._epi_orien[out_epi_id[i]] << '\t' << out_beta[i] << '\t' << out_se[i] << '\t' << out_pval[i]
        << '\n';
  }

  smr.close();
  std::cout << "Extracted results of " << out_esi_id.size() << " SNPs have been saved in the file [" + smrfile + "]."
            << std::endl;
}


}  // namespace SMRDATA
