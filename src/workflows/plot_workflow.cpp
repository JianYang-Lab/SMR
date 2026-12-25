//
//  SMR_plot.cpp
//  SMR_CPP
//
//  Created by Futao Zhang on 29/06/2016.
//  Copyright (c) 2016 Futao Zhang. All rights reserved.
//

#include "workflows/plot_workflow.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <map>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

#include <Eigen/Eigen>

#include "analysis/heidi/heidi_test.hpp"
#include "analysis/heidi/ld_covariance.hpp"
#include "analysis/smr/smr_analysis.hpp"
#include "analysis/smr/smr_workspace.hpp"
#include "analysis/smr/wald_ratio.hpp"
#include "analysis/analysis_options.hpp"
#include "data/besd/import.h"
#include "data/besd/transform.h"
#include "infra/comm_func.hpp"
#include "infra/runtime_context.hpp"
#include "data/besd/reader.h"
#include "data/genotype/bed_file.hpp"
#include "data/genotype/ld_matrix.hpp"
#include "data/summary/annotation.h"
#include "data/summary/epi_esi_reader.hpp"
#include "data/summary/gwas_reader.hpp"
#include "data/summary/qc_filter.hpp"
#include "infra/distributions.hpp"
#include "infra/string_utils.hpp"

using namespace comm_func;
using namespace distributions;
using namespace string_utils;
using namespace Eigen;

namespace smr {

void psudoclone(EqtlData* eqtlinfo, EqtlData* eqtlinfo2) {
  eqtlinfo2->epi_bp_ = eqtlinfo->epi_bp_;
  eqtlinfo2->epi_chr_ = eqtlinfo->epi_chr_;
  eqtlinfo2->epi_prb_id_ = eqtlinfo->epi_prb_id_;
  eqtlinfo2->epi_gd_ = eqtlinfo->epi_gd_;
  eqtlinfo2->epi_gene_ = eqtlinfo->epi_gene_;
  eqtlinfo2->epi_orien_ = eqtlinfo->epi_orien_;
  eqtlinfo2->include_ = eqtlinfo->include_;
  eqtlinfo2->probe_name_map_ = eqtlinfo->probe_name_map_;
  eqtlinfo2->esi_chr_ = eqtlinfo->esi_chr_;
  eqtlinfo2->esi_rs_ = eqtlinfo->esi_rs_;
  eqtlinfo2->esi_gd_ = eqtlinfo->esi_gd_;
  eqtlinfo2->esi_bp_ = eqtlinfo->esi_bp_;
  eqtlinfo2->esi_allele1_ = eqtlinfo->esi_allele1_;
  eqtlinfo2->esi_allele2_ = eqtlinfo->esi_allele2_;
  eqtlinfo2->esi_include_ = eqtlinfo->esi_include_;
  eqtlinfo2->snp_name_map_ = eqtlinfo->snp_name_map_;
  eqtlinfo2->esi_freq_ = eqtlinfo->esi_freq_;
  eqtlinfo2->snp_num_ = eqtlinfo->snp_num_;
  eqtlinfo2->prob_num_ = eqtlinfo->prob_num_;
  eqtlinfo2->val_num_ = eqtlinfo->val_num_;
}
void psudoclone(GwasData* gdata, GwasData* gdata2) {
  gdata2->snp_name_ = gdata->snp_name_;
  gdata2->snp_bp_ = gdata->snp_bp_;
  gdata2->allele_1_ = gdata->allele_1_;
  gdata2->allele_2_ = gdata->allele_2_;
  gdata2->freq_ = gdata->freq_;
  gdata2->byz_ = gdata->byz_;
  gdata2->seyz_ = gdata->seyz_;
  gdata2->pvalue_ = gdata->pvalue_;
  gdata2->spl_size_ = gdata->spl_size_;
  gdata2->include_ = gdata->include_;
  gdata2->snp_num_ = gdata->snp_num_;
}
void psudoclone(BedData* bdata, BedData* bdata2) {
  bdata2->chr_ = bdata->chr_;
  bdata2->snp_name_ = bdata->snp_name_;
  bdata2->snp_name_map_ = bdata->snp_name_map_;
  bdata2->genet_dst_ = bdata->genet_dst_;
  bdata2->bp_ = bdata->bp_;
  bdata2->allele1_ = bdata->allele1_;
  bdata2->allele2_ = bdata->allele2_;
  bdata2->ref_a_ = bdata->ref_a_;
  bdata2->other_a_ = bdata->other_a_;
  bdata2->include_ = bdata->include_;
  bdata2->snp_num_ = bdata->snp_num_;
  bdata2->maf_ = bdata->maf_;
  bdata2->fid_ = bdata->fid_;
  bdata2->pid_ = bdata->pid_;
  bdata2->id_map_ = bdata->id_map_;
  bdata2->fa_id_ = bdata->fa_id_;
  bdata2->mo_id_ = bdata->mo_id_;
  bdata2->sex_ = bdata->sex_;
  bdata2->pheno_ = bdata->pheno_;
  bdata2->indi_num_ = bdata->indi_num_;
  bdata2->keep_ = bdata->keep_;
  bdata2->mu_ = bdata->mu_;
  bdata2->autosome_num_ = bdata->autosome_num_;
}

double heidi_test_new_plot(BedData* bdata, SmrWorkspace* smrwk, std::vector<int>& ldnperprb, std::vector<std::string>& ldrs,
                           std::vector<double>& outld, long maxid, double ldr2_top, double threshold, int m_hetero,
                           long& nsnp, double threshpheidiest, double ld_min, int opt_hetero, bool sampleoverlap,
                           double theta, const RuntimeContext& runtime, const AnalysisOptions& analysis_options) {
  VectorXd ld_v;
  MatrixXd _X;
  std::vector<int> sn_ids;
  double pthres = pchisq(threshold, 1);
  for (int i = 0; i < smrwk->zxz_.size(); i++) {
    if (smrwk->zxz_[i] * smrwk->zxz_[i] - threshold > 1e-6) sn_ids.push_back(i);
  }
  if (sn_ids.size() < m_hetero) {
    return -9;
  }
  update_snidx(smrwk, sn_ids, analysis_options.max_num_ld_, "LD pruning");

  SmrWorkspace smrwk_heidi;
  extract_smrwk(smrwk, sn_ids, &smrwk_heidi);
  long maxid_heidi = max_abs_id(smrwk_heidi.zxz_);

  make_x_mat(bdata, smrwk_heidi.cur_id_, _X);
  ld_calc_o2m(ld_v, maxid_heidi, _X);

  if (fabs(ldr2_top - 1) > 1e-6 || ld_min > 0) {
    sn_ids.clear();
    for (int i = 0; i < smrwk_heidi.zxz_.size(); i++) {
      if (i != maxid_heidi) {
        double ldtmp = ld_v(i) * ld_v(i);
        if ((ldtmp - ldr2_top) < 1e-6 && (ldtmp > ld_min)) sn_ids.push_back(i);
      } else {
        sn_ids.push_back(i);
      }
    }
  }
  if (sn_ids.size() < m_hetero) {
    return -9;
  }
  update_smrwk_x(&smrwk_heidi, sn_ids, _X);
  maxid_heidi = max_abs_id(smrwk_heidi.zxz_);
  int m = static_cast<int>(smrwk_heidi.bxz_.size());
  std::vector<int> rm_ID1;
  MatrixXd C;
  cor_calc(C, _X, runtime.num_threads_);
  double ld_top = sqrt(ldr2_top);
  if (ld_top < 1) rm_cor_sbat(C, ld_top, m, rm_ID1);
  if (m - rm_ID1.size() < m_hetero) {
    return -9;
  }
  // Create new index
  sn_ids.clear();
  int qi = 0;
  for (int i = 0; i < m; i++) {
    if (rm_ID1.size() == 0) sn_ids.push_back(i);
    else {
      if (qi < rm_ID1.size() && rm_ID1[qi] == i) qi++;  // Skip removed snp
      else sn_ids.push_back(i);
    }
  }

  update_snidx(&smrwk_heidi, sn_ids, opt_hetero, "HEIDI test");
  if (sn_ids.size() < C.size()) {  // Build new matrix
    MatrixXd D(sn_ids.size(), sn_ids.size());
    for (int i = 0; i < sn_ids.size(); i++) {
      for (int j = 0; j < sn_ids.size(); j++) {
        D(i, j) = C(sn_ids[i], sn_ids[j]);
      }
    }
    C = D;
  }

  VectorXd _byz, _seyz, bxz_, sexz_, _zsxz;
  _byz.resize(sn_ids.size());
  _seyz.resize(sn_ids.size());
  bxz_.resize(sn_ids.size());
  sexz_.resize(sn_ids.size());
  _zsxz.resize(sn_ids.size());
  #pragma omp parallel for
  for (int j = 0; j < sn_ids.size(); j++) {
    _byz[j] = smrwk_heidi.byz_[sn_ids[j]];
    _seyz[j] = smrwk_heidi.seyz_[sn_ids[j]];
    bxz_[j] = smrwk_heidi.bxz_[sn_ids[j]];
    sexz_[j] = smrwk_heidi.sexz_[sn_ids[j]];
    _zsxz[j] = smrwk_heidi.zxz_[sn_ids[j]];
  }

  // out ld
  int id = 0;
  double tmpVal, cmpVal = fabs(smrwk_heidi.zxz_[sn_ids[0]]);
  for (int jj = 1; jj < sn_ids.size(); jj++) {
    tmpVal = fabs(smrwk_heidi.zxz_[sn_ids[jj]]);
    if (cmpVal - tmpVal < 1e-6) {
      cmpVal = tmpVal;
      id = jj;
    }
  }

  nsnp = sn_ids.size();
  double pdev = -9;
  if (sampleoverlap) pdev = bxy_mltheter_so(_byz, bxz_, _seyz, sexz_, _zsxz, C, &nsnp, theta, runtime.num_threads_);
  else pdev = bxy_hetero3(_byz, bxz_, _seyz, sexz_, _zsxz, C, &nsnp, runtime.num_threads_);

  if (pdev >= threshpheidiest) {
    // if after pairwise LD pruning, the SNP number > 20, id should be 0. otherwise id should also recalulated
    ldnperprb.push_back(static_cast<int>(sn_ids.size()) + ldnperprb[ldnperprb.size() - 1]);
    for (int jj = 0; jj < sn_ids.size(); jj++) {
      ldrs.push_back(smrwk_heidi.rs_[sn_ids[jj]]);
      outld.push_back(C(id, jj));
    }
  }

  return pdev;
}
double heidi_test_plot(BedData* bdata, SmrWorkspace* smrwk, std::vector<int>& ldnperprb, std::vector<std::string>& ldrs,
                       std::vector<double>& outld, long maxid, double ld_top, double threshold, int m_hetero,
                       long& nsnp, double threshpheidiest, const RuntimeContext& runtime) {
  VectorXd ld_v;
  MatrixXd _X;
  std::vector<int> sn_ids;
  Map<VectorXd> ei_bxz(&smrwk->bxz_[0], smrwk->bxz_.size());
  Map<VectorXd> ei_sexz(&smrwk->sexz_[0], smrwk->sexz_.size());

  VectorXd zsxz = ei_bxz.array() / ei_sexz.array();

  make_x_mat(bdata, smrwk->cur_id_, _X);
  ld_calc_o2m(ld_v, maxid, _X);
  if (fabs(ld_top - 1) < 1e-6) get_square_idxes(sn_ids, zsxz, threshold);
  else get_square_ldpruning_idxes(sn_ids, zsxz, threshold, ld_v, maxid, ld_top);
  if (sn_ids.size() < m_hetero) {
    printf("INFO: HEIDI test is skipped because the number of SNPs (%ld) is less than a threshold (%d).\n",
           sn_ids.size(), m_hetero);
    return -9;
  }

  VectorXd _byz, _seyz, bxz_, sexz_, _zsxz;
  MatrixXd _X_heidi, _LD_heidi;
  _byz.resize(sn_ids.size());
  _seyz.resize(sn_ids.size());
  bxz_.resize(sn_ids.size());
  sexz_.resize(sn_ids.size());
  _zsxz.resize(sn_ids.size());
  _X_heidi.resize(_X.rows(), sn_ids.size());

  #pragma omp parallel for
  for (int j = 0; j < sn_ids.size(); j++) {
    _byz[j] = smrwk->byz_[sn_ids[j]];
    _seyz[j] = smrwk->seyz_[sn_ids[j]];
    bxz_[j] = smrwk->bxz_[sn_ids[j]];
    sexz_[j] = smrwk->sexz_[sn_ids[j]];
    _zsxz[j] = zsxz(sn_ids[j]);
    _X_heidi.col(j) = _X.col(sn_ids[j]);
  }
  _X.resize(0, 0);
  cor_calc(_LD_heidi, _X_heidi, runtime.num_threads_);

  _X_heidi.resize(0, 0);

  nsnp = sn_ids.size();
  double pdev = bxy_hetero3(_byz, bxz_, _seyz, sexz_, _zsxz, _LD_heidi, &nsnp, runtime.num_threads_);

  if (pdev >= threshpheidiest) {
    // out ld
    long maxid_heidi = max_abs_id(smrwk->zxz_);
    ldnperprb.push_back(static_cast<int>(sn_ids.size()) + ldnperprb[ldnperprb.size() - 1]);
    for (int jj = 0; jj < sn_ids.size(); jj++) {
      ldrs.push_back(smrwk->rs_[sn_ids[jj]]);
      outld.push_back(_LD_heidi(maxid_heidi, jj));
    }
  }
  return pdev;
}

void smr_heidi_plot(std::vector<SmrResult>& smrrlts, std::vector<int>& ldprbid, std::vector<std::string>& ldprb,
                    std::vector<int>& ldnperprb, std::vector<std::string>& ldrs, std::vector<double>& outld,
                    BedData* bdata, GwasData* gdata, EqtlData* esdata, int cis_itvl, bool heidioffFlag,
                    const char* refSNP, double p_hetero, double ld_top, int m_hetero, double p_smr,
                    double threshpsmrest, double threshpheidiest, double ld_min, bool new_heidi_mth, int opt_hetero,
                    bool sampleoverlap, double pmecs, int minCor, const RuntimeContext& runtime, const AnalysisOptions& analysis_options) {
  ldnperprb.push_back(0);

  std::uint64_t probNum = esdata->include_.size();
  double thresh_heidi = chi_val(1, p_hetero), theta = 0;
  VectorXd _byz, _seyz, bxz_, sexz_, _zsxz, ld_v, zsxz;
  MatrixXd _X, _LD, _LD_heidi, _X_heidi;

  smrrlts.clear();
  SmrWorkspace smrwk;
  std::cout << std::endl << "Performing SMR analysis (SMR and HEIDI tests)..... " << std::endl;
  float progr0 = 0.0, progr1;
  progress_print(progr0);

  cis_itvl = cis_itvl * 1000;
  for (int ii = 0; ii < probNum; ii++) {
    progr1 = 1.0 * ii / probNum;
    if (progr1 - progr0 - 0.05 > 1e-6 || ii + 1 == probNum) {
      if (ii + 1 == probNum) progr1 = 1.0;
      progress_print(progr1);
      progr0 = progr1;
    }
    int i = esdata->include_[ii];
    int probebp = esdata->epi_bp_[i];
    int probechr = esdata->epi_chr_[i];
    std::string probename = esdata->epi_prb_id_[i];
    std::string probegene = esdata->epi_gene_[i];
    char probeorien = esdata->epi_orien_[i];

    init_smr_wk(&smrwk);
    smrwk.cur_prbidx_ = i;
    smrwk.cur_chr_ = probechr;
    long maxid = fill_smr_wk(bdata, gdata, esdata, &smrwk, refSNP, cis_itvl, heidioffFlag);

    if (refSNP != nullptr && maxid == -9) {
      continue;
    }
    if (smrwk.bxz_.size() == 0) {
      continue;
    }

    Map<VectorXd> ei_bxz(&smrwk.bxz_[0], smrwk.bxz_.size());
    Map<VectorXd> ei_sexz(&smrwk.sexz_[0], smrwk.sexz_.size());

    zsxz = ei_bxz.array() / ei_sexz.array();
    if (refSNP == nullptr) maxid = max_abs_id(zsxz);
    double pxz_val = pchisq(zsxz[maxid] * zsxz[maxid], 1);

    if (refSNP == nullptr && pxz_val > p_smr) {
      continue;
    } else {
    }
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
        printf("The estimated correlation is %f.\n", theta);
      }
    }

    double byzt = smrwk.byz_[maxid], bxzt = smrwk.bxz_[maxid], seyzt = smrwk.seyz_[maxid], sexzt = smrwk.sexz_[maxid];
    const SmrEstimate smr_estimate = compute_smr_estimate(byzt, seyzt, bxzt, sexzt, theta, sampleoverlap);
    double bxy_val = smr_estimate.effect_;
    double sexy_val = smr_estimate.standard_error_;
    double pxy_val = smr_estimate.p_value_;

    SmrResult currlt;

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

    if (heidioffFlag || pxy_val > threshpsmrest) {
      printf(
          "INFO: the HEIDI test for probe %s is skipped because HEIDI test is turned off by the --heidi-off option or "
          "p_SMR does not pass the %e threshold.\n",
          probename.c_str(), threshpsmrest);

      currlt.p_het_ = -9;
      currlt.nsnp_ = -9;
      smrrlts.push_back(std::move(currlt));

    } else {
      long nsnp = -9;
      double pdev = -9;
      if (!heidioffFlag) {
        if (new_heidi_mth)
          pdev = heidi_test_new_plot(bdata, &smrwk, ldnperprb, ldrs, outld, maxid, ld_top, thresh_heidi, m_hetero, nsnp,
                                     threshpheidiest, ld_min, opt_hetero, sampleoverlap, theta, runtime, analysis_options);
        else
          pdev = heidi_test_plot(bdata, &smrwk, ldnperprb, ldrs, outld, maxid, ld_top, thresh_heidi, m_hetero, nsnp,
                                 threshpheidiest, runtime);
        if (pdev >= threshpheidiest) {
          ldprbid.push_back(i);
          ldprb.push_back(probename);
        }
      }

      currlt.p_het_ = pdev;
      currlt.nsnp_ = static_cast<int>(nsnp);
      smrrlts.push_back(std::move(currlt));
    }
  }

  printf("Results of %ld probes have been returned.\n", smrrlts.size());
}

void get_eTrait(GwasData* gdata, EqtlData* edata, int eTraitIdx) {
  gdata->allele_1_.clear();
  gdata->allele_2_.clear();
  gdata->byz_.clear();
  gdata->seyz_.clear();
  gdata->freq_.clear();
  gdata->pvalue_.clear();
  gdata->spl_size_.clear();
  gdata->include_.clear();
  gdata->snp_name_.clear();
  gdata->snp_bp_.clear();
  if (edata->rowid_.empty()) {
    for (int j = 0; j < edata->esi_include_.size(); j++) {
      if (fabs(edata->sexz_[eTraitIdx][edata->esi_include_[j]] + 9) > 1e-6) {
        gdata->byz_.push_back(edata->bxz_[eTraitIdx][edata->esi_include_[j]]);
        gdata->seyz_.push_back(edata->sexz_[eTraitIdx][edata->esi_include_[j]]);
        double z = edata->bxz_[0][edata->esi_include_[j]] / edata->sexz_[eTraitIdx][edata->esi_include_[j]];
        gdata->pvalue_.push_back(pchisq(z * z, 1));
        gdata->snp_name_.push_back(edata->esi_rs_[edata->esi_include_[j]]);
        gdata->allele_1_.push_back(edata->esi_allele1_[edata->esi_include_[j]]);
        gdata->allele_2_.push_back(edata->esi_allele2_[edata->esi_include_[j]]);
        gdata->freq_.push_back(edata->esi_freq_[edata->esi_include_[j]]);
        gdata->snp_bp_.push_back(edata->esi_bp_[edata->esi_include_[j]]);
        gdata->include_.push_back(edata->esi_include_[j]);  // row id selected
      }
    }
  } else {
    int ii = 0;
    std::uint64_t beta_start = edata->cols_[ii << 1];
    std::uint64_t se_start = edata->cols_[1 + (ii << 1)];
    std::uint64_t numsnps = se_start - beta_start;
    for (int j = 0; j < numsnps; j++) {
      int ge_rowid = edata->rowid_[beta_start + j];
      if (std::binary_search(edata->esi_include_.begin(), edata->esi_include_.end(), ge_rowid)) {
        gdata->byz_.push_back(edata->val_[beta_start + j]);
        gdata->seyz_.push_back(edata->val_[se_start + j]);
        double z = edata->val_[beta_start + j] / edata->val_[se_start + j];
        gdata->pvalue_.push_back(pchisq(z * z, 1));
        gdata->snp_name_.push_back(edata->esi_rs_[ge_rowid]);
        gdata->allele_1_.push_back(edata->esi_allele1_[ge_rowid]);
        gdata->allele_2_.push_back(edata->esi_allele2_[ge_rowid]);
        gdata->freq_.push_back(edata->esi_freq_[ge_rowid]);
        gdata->snp_bp_.push_back(edata->esi_bp_[ge_rowid]);
        gdata->include_.push_back(ge_rowid);
      }
    }
  }
  gdata->snp_num_ = gdata->snp_name_.size();
}
void plot_triple(char* outFileName, char* bFileName, char* gwasFileName, char* eqtlFileName, char* meqtlFileName,
                 double maf, char* indilstName, char* snplstName, double p_hetero, double ld_top, int m_hetero,
                 int opt_hetero, char* indilst2remove, char* snplst2exclde, double p_smr, char* refSNP, int cis_itvl,
                 char* prbname, int prbWind, bool prbwindFlag, int snpchr, char* snprs, char* fromsnprs, char* tosnprs,
                 int snpWind, int fromsnpkb, int tosnpkb, bool snpwindFlag, bool cis_flag, char* geneAnnoName,
                 double pthres_me2esmr, double threshpsmrest, bool new_het_mtd, double threshphet, bool opt,
                 double ld_min, bool sampleoverlap, double pmecs, int minCor, char* targetsnpproblstName,
                 double afthresh, double percenthresh, double heidiskipthresh, const RuntimeContext& runtime, const AnalysisOptions& analysis_options) {
  setNbThreads(runtime.num_threads_);
  if (prbname == nullptr) throw std::runtime_error("Error: please input probe to plot by the flag --probe.");
  if (!prbwindFlag) throw std::runtime_error("Error: please input probe window by the flag --probe-wind.");
  if (bFileName == nullptr) throw std::runtime_error("Error: please input Plink file by the flag --bfile.");
  if (gwasFileName == nullptr)
    throw std::runtime_error("Error: please input GWAS summary data  by the flag --gwas-summary.");
  if (geneAnnoName == nullptr)
    throw std::runtime_error("Error: please input gene annotation file by the flag --gene-list.");
  if (ld_min > ld_top) {
    printf("ERROR: --ld-min %f is larger than --ld-top %f.\n", ld_min, ld_top);
    exit(EXIT_FAILURE);
  }
  if (targetsnpproblstName) {
    printf("ERROR: --target-snp-probe-list can't be applied for the time being. please disable it.\n");
    exit(EXIT_FAILURE);
  }
  bool targetLstFlg = false;
  std::unordered_map<std::string, std::string> prb_snp;
  std::vector<int> gene_anno_chr;
  std::vector<std::string> gene_anno_genename;
  std::vector<int> gene_anno_start;
  std::vector<int> gene_anno_end;
  std::vector<std::string> strand;
  read_gene_anno_strand(geneAnnoName, gene_anno_chr, gene_anno_genename, gene_anno_start, gene_anno_end, strand);
  if (strand.size() == 0) {
    printf("ERROR: please input the gene list file containing strand information.\n");
    exit(EXIT_FAILURE);
  }
  std::unordered_map<std::string, int> gene_anno_map;
  std::unordered_map<std::string, int>::iterator iter;
  for (int i = 0; i < gene_anno_genename.size(); i++) gene_anno_map.emplace(gene_anno_genename[i], i);

  EqtlData edata;
  EqtlData mdata;
  BedData bdata;
  GwasData gdata;
  read_epi_file(&edata, std::string(eqtlFileName) + ".epi");
  extract_prob(&edata, prbname, prbWind);

  long idx = -9;
  for (int i = 0; i < edata.include_.size(); i++)
    if (edata.epi_prb_id_[edata.include_[i]] == prbname) idx = edata.include_[i];
  int prbbp = edata.epi_bp_[idx];
  int curchr = edata.epi_chr_[idx];
  int plotfrombp = (prbbp - prbWind * 1000 > 0) ? prbbp - prbWind * 1000 : 0;
  int plottobp = prbbp + prbWind * 1000;
  printf("The position of probe %s is %d. the plot region [%d , %d] is set.\n", prbname, prbbp, plotfrombp, plottobp);

  // get gene list in this plot region
  std::vector<int> gidx;
  for (int i = 0; i < gene_anno_genename.size(); i++)
    if (gene_anno_chr[i] == curchr && gene_anno_start[i] >= plotfrombp && gene_anno_end[i] <= plottobp)
      gidx.push_back(i);
  printf("%ld genes are included in the plot region.\n", gidx.size());

  int plotfromkb = ceil(plotfrombp / 1000.0);
  int plottokb = ceil(plottobp / 1000.0);
  read_epi_file(&mdata, std::string(meqtlFileName) + ".epi");
  extract_eqtl_prob(&mdata, curchr, plotfromkb, plottokb);

  int from_esnpbp = (plotfrombp - cis_itvl * 1000 > 0) ? plotfrombp - cis_itvl * 1000 : 0;
  int end_esnpbp = plottobp + cis_itvl * 1000;

  printf("\nTo conduct SMR test and HEIDI test, the analysis region [%d , %d] is set.\n", from_esnpbp, end_esnpbp);
  int from_esnpkb = ceil(from_esnpbp / 1000.0);
  int end_esnpkb = ceil(end_esnpbp / 1000.0);

  read_esi_file(&edata, std::string(eqtlFileName) + ".esi");
  extract_eqtl_snp(&edata, curchr, from_esnpkb, end_esnpkb);
  if (snplst2exclde != nullptr) exclude_eqtl_snp(&edata, snplst2exclde);

  read_esi_file(&mdata, std::string(meqtlFileName) + ".esi");
  extract_eqtl_snp(&mdata, curchr, from_esnpkb, end_esnpkb);
  if (snplst2exclde != nullptr) exclude_eqtl_snp(&mdata, snplst2exclde);

  read_fam_file(&bdata, std::string(bFileName) + ".fam");
  if (indilstName != nullptr) keep_indi(&bdata, indilstName);
  if (indilst2remove != nullptr) remove_indi(&bdata, indilst2remove);
  read_bim_file(&bdata, std::string(bFileName) + ".bim");
  extract_region_bp(&bdata, curchr, from_esnpkb, end_esnpkb);
  if (snplstName != nullptr) extract_snp(&bdata, snplstName);
  if (snplst2exclde != nullptr) exclude_snp(&bdata, snplst2exclde);

  read_gwas_data(&gdata, gwasFileName);
  std::vector<int> idx1;
  gdata.snp_bp_.clear();
  gdata.snp_bp_.resize(gdata.snp_name_.size());
  gdata.include_.clear();

  idx1.resize(gdata.snp_name_.size());
  for (int l = 0; l < gdata.snp_name_.size(); l++) {
    iter = bdata.snp_name_map_.find(gdata.snp_name_[l]);
    if (iter != bdata.snp_name_map_.end()) idx1[l] = iter->second;
    else {
      idx1[l] = -9;
    }
  }
  for (int i = 0; i < gdata.snp_name_.size(); i++) {
    if (idx1[i] != -9) {
      gdata.include_.push_back(i);
      gdata.snp_bp_[i] = bdata.bp_[idx1[i]];
    }
  }
  printf("%ld SNPs are extracted from SNP BP: %d Kb to SNP BP: %d Kb of GWAS summary dataset.\n\n",
         gdata.include_.size(), from_esnpkb, end_esnpkb);
  update_gwas(&gdata);

  // eSMR begins
  printf("\nPerforming SMR test the and HEIDI test ...\n");
  EqtlData edata_clone;
  EqtlData mdata_clone;
  BedData bdata_clone;
  GwasData gdata_clone;
  psudoclone(&edata, &edata_clone);
  psudoclone(&gdata, &gdata_clone);
  psudoclone(&bdata, &bdata_clone);

  allele_check(&bdata_clone, &gdata_clone, &edata_clone);

  read_bed_file(&bdata_clone, std::string(bFileName) + ".bed");
  if (bdata_clone.mu_.empty()) calcu_mu(&bdata_clone);
  if (maf > 0) {
    filter_snp_maf(&bdata_clone, maf);
    update_geIndx(&bdata_clone, &gdata_clone, &edata_clone);
  }
  if (analysis_options.force_freq_check_) {
    double prop = freq_check(&bdata_clone, &gdata_clone, &edata_clone, afthresh, percenthresh, outFileName);
    if (prop > percenthresh) {
      printf(
          "ERROR: the analysis stopped because more than %0.2f%% of the SNPs were removed by the allele frequency "
          "difference check. You can change the proportion threshold by the flag --diff-freq-prop.\n",
          100 * percenthresh);
      exit(EXIT_FAILURE);
    }
  }
  update_gwas(&gdata_clone);
  read_besd_file(&edata_clone, std::string(eqtlFileName) + ".besd");
  if (edata_clone.rowid_.empty() && edata_clone.bxz_.empty()) {
    printf("No data included in the analysis.\n");
    exit(EXIT_FAILURE);
  }

  std::vector<SmrResult> smrrlts;
  smr_heidi_func(smrrlts, nullptr, &bdata_clone, &gdata_clone, &edata_clone, cis_itvl, false, heidiskipthresh, refSNP,
                 p_hetero, ld_top, m_hetero, p_smr, threshpsmrest, new_het_mtd, opt, ld_min, opt_hetero, sampleoverlap,
                 pmecs, minCor, prb_snp, targetLstFlg, runtime, analysis_options);
  std::vector<int> egstart;
  std::vector<int> egend;
  for (auto& smrrlt : smrrlts) {
    iter = gene_anno_map.find(smrrlt.gene_);
    if (iter != gene_anno_map.end()) {
      egstart.push_back(gene_anno_start[iter->second]);
      egend.push_back(gene_anno_end[iter->second]);
    } else {
      egstart.push_back(-9);
      egend.push_back(-9);
    }
  }

  // mSMR begins
  printf("\nPerforming SMR test the and HEIDI test ...\n");
  psudoclone(&gdata, &gdata_clone);
  psudoclone(&mdata, &mdata_clone);
  psudoclone(&bdata, &bdata_clone);

  allele_check(&bdata_clone, &gdata_clone, &mdata_clone);
  read_bed_file(&bdata_clone, std::string(bFileName) + ".bed");
  if (bdata_clone.mu_.empty()) calcu_mu(&bdata_clone);
  if (maf > 0) {
    filter_snp_maf(&bdata_clone, maf);
    update_geIndx(&bdata_clone, &gdata_clone, &mdata_clone);
  }
  if (analysis_options.force_freq_check_) {
    double prop = freq_check(&bdata_clone, &gdata_clone, &mdata_clone, afthresh, percenthresh, outFileName);
    if (prop > percenthresh) {
      printf(
          "ERROR: the analysis stopped because more than %0.2f%% of the SNPs were removed by the allele frequency "
          "difference check. You can change the proportion threshold by the flag --diff-freq-prop.\n",
          100 * percenthresh);
      exit(EXIT_FAILURE);
    }
  }
  update_gwas(&gdata_clone);
  read_besd_file(&mdata_clone, std::string(meqtlFileName) + ".besd");
  if (mdata_clone.rowid_.empty() && mdata_clone.bxz_.empty()) {
    printf("No data included in the analysis.\n");
    exit(EXIT_FAILURE);
  }

  std::vector<SmrResult> msmrrlts;
  smr_heidi_func(msmrrlts, nullptr, &bdata_clone, &gdata_clone, &mdata_clone, cis_itvl, false, heidiskipthresh, refSNP,
                 p_hetero, ld_top, m_hetero, p_smr, threshpsmrest, new_het_mtd, opt, ld_min, opt_hetero, sampleoverlap,
                 pmecs, minCor, prb_snp, targetLstFlg, runtime, analysis_options);
  std::vector<int> mgstart;
  std::vector<int> mgend;
  for (auto& msmrrlt : msmrrlts) {
    iter = gene_anno_map.find(msmrrlt.gene_.substr(0, msmrrlt.gene_.length() - 1));
    if (iter != gene_anno_map.end()) {
      mgstart.push_back(gene_anno_start[iter->second]);
      mgend.push_back(gene_anno_end[iter->second]);
    } else {
      mgstart.push_back(-9);
      mgend.push_back(-9);
    }
  }

  // m2eSMR begins
  printf("\nPerforming SMR analysis of molecular traits ...\n");
  psudoclone(&edata, &edata_clone);
  extract_eqtl_single_probe(&edata_clone, prbname);
  read_besd_file(&edata_clone, std::string(eqtlFileName) + ".besd");
  if (edata_clone.rowid_.empty() && edata_clone.bxz_.empty()) {
    printf("No data included in the analysis.\n");
    exit(EXIT_FAILURE);
  }
  int eTraitIdx = 0;
  get_eTrait(&gdata_clone, &edata_clone, eTraitIdx);
  if (gdata_clone.snp_name_.size() < m_hetero) {
    printf("ERROR: %ld  common SNPs (less than parameter m_hetero: %d are included from eTrait %s.\n",
           gdata_clone.snp_num_, m_hetero, prbname);
    exit(EXIT_FAILURE);
  }
  psudoclone(&mdata, &mdata_clone);
  psudoclone(&bdata, &bdata_clone);
  allele_check(&bdata_clone, &gdata_clone, &mdata_clone);
  read_bed_file(&bdata_clone, std::string(bFileName) + ".bed");
  if (bdata_clone.mu_.empty()) calcu_mu(&bdata_clone);
  if (maf > 0) {
    filter_snp_maf(&bdata_clone, maf);
    update_geIndx(&bdata_clone, &gdata_clone, &mdata_clone);
  }
  if (analysis_options.force_freq_check_) {
    double prop = freq_check(&bdata_clone, &gdata_clone, &mdata_clone, afthresh, percenthresh, outFileName);
    if (prop > percenthresh) {
      printf(
          "ERROR: the analysis stopped because more than %0.2f%% of the SNPs were removed by the allele frequency "
          "difference check. You can change the proportion threshold by the flag --diff-freq-prop.\n",
          100 * percenthresh);
      exit(EXIT_FAILURE);
    }
  }
  update_gwas(&gdata_clone);
  read_besd_file(&mdata_clone, std::string(meqtlFileName) + ".besd");
  if (mdata_clone.rowid_.empty() && mdata_clone.bxz_.empty()) {
    printf("No data included in the analysis.\n");
    exit(EXIT_FAILURE);
  }

  std::vector<SmrResult> e2msmrrlts;
  // eqtl ld info
  std::vector<int> ldprbid;
  std::vector<std::string> ldprb;
  std::vector<int> ldnperprb;
  std::vector<std::string> ldrs;
  std::vector<double> outld;

  smr_heidi_plot(e2msmrrlts, ldprbid, ldprb, ldnperprb, ldrs, outld, &bdata_clone, &gdata_clone, &mdata_clone, cis_itvl,
                 false, refSNP, p_hetero, ld_top, m_hetero, p_smr, threshpsmrest, threshphet, ld_min, new_het_mtd,
                 opt_hetero, sampleoverlap, pmecs, minCor, runtime, analysis_options);
  std::vector<int> e2mgstart;
  std::vector<int> e2mgend;
  for (auto& e2msmrrlt : e2msmrrlts) {
    iter = gene_anno_map.find(e2msmrrlt.gene_.substr(0, e2msmrrlt.gene_.length() - 1));
    if (iter != gene_anno_map.end()) {
      e2mgstart.push_back(gene_anno_start[iter->second]);
      e2mgend.push_back(gene_anno_end[iter->second]);
    } else {
      e2mgstart.push_back(-9);
      e2mgend.push_back(-9);
    }
  }

  // SNP info (combined gwas, eQTL and mQTL)
  std::vector<std::string> out_rs;
  std::vector<int> out_chr;
  std::vector<int> out_bp;
  std::vector<std::string> out_a1;
  std::vector<std::string> out_a2;
  std::map<std::string, int> snp_name_map;
  long mapsize = 0;

  // use mQTL as baseline to conduct allele check.
  rm_unmatched_snp(&gdata, &mdata);  // allele check at the same time
  update_gwas(&gdata);

  // mQTL info
  printf("\nRetrieving mQTL summary information from plot region...\n");
  std::vector<std::string> out_epi_name_m;
  std::map<std::string, int> mprb_map;
  long mprbsize = 0;
  for (int i = 0; i < msmrrlts.size(); i++) {
    if (msmrrlts[i].p_het_ >= threshphet) {
      mprb_map.insert(std::pair<std::string, int>(msmrrlts[i].probe_id_, i));
      if (mprbsize < mprb_map.size()) {
        out_epi_name_m.push_back(msmrrlts[i].probe_id_);
        mprbsize = mprb_map.size();
      }
    }
  }
  for (int i = 0; i < e2msmrrlts.size(); i++) {
    if (e2msmrrlts[i].p_het_ >= threshphet) {
      mprb_map.insert(std::pair<std::string, int>(e2msmrrlts[i].probe_id_, i));
      if (mprbsize < mprb_map.size()) {
        out_epi_name_m.push_back(e2msmrrlts[i].probe_id_);
        mprbsize = mprb_map.size();
      }
    }
  }
  printf(
      "%ld mQTL probes are extracted by the estimated SMR test threshold %e and the estimated HEIDI test threshold "
      "%f.\n",
      out_epi_name_m.size(), threshpsmrest, threshphet);
  std::vector<int> minclude;
  for (const auto& i : out_epi_name_m) {
    iter = mdata.probe_name_map_.find(i);
    if (iter != mdata.probe_name_map_.end()) {
      minclude.push_back(iter->second);
    }
  }
  std::stable_sort(minclude.begin(), minclude.end());
  mdata.include_.swap(minclude);
  extract_eqtl_snp(&mdata, curchr, from_esnpkb, end_esnpkb);
  read_besd_file(&mdata, std::string(meqtlFileName) + ".besd");
  std::vector<int> out_esi_id_m;
  std::vector<int> out_epi_id_m;
  out_epi_name_m.clear();
  std::vector<float> out_beta_m;
  std::vector<float> out_se_m;
  std::vector<double> out_pval_m;
  if (mdata.val_num_ == 0) {
    for (std::uint32_t i = 0; i < mdata.prob_num_; i++) {
      for (std::uint32_t j = 0; j < mdata.snp_num_; j++) {
        double beta = mdata.bxz_[i][j];
        double se = mdata.sexz_[i][j];
        if (ABS(se + 9) < 1e-6) continue;
        double zsxz = beta / se;
        double pxz = pchisq(zsxz * zsxz, 1);
        if (pxz <= 1) {
          out_esi_id_m.push_back(j);
          out_epi_id_m.push_back(i);
          out_epi_name_m.push_back(mdata.epi_prb_id_[i]);
          out_beta_m.push_back(beta);
          out_se_m.push_back(se);
          out_pval_m.push_back(pxz);
        }
      }
    }
  } else {
    for (std::uint32_t i = 0; i < mdata.prob_num_; i++) {
      std::uint64_t proid = mdata.include_[i];
      std::uint64_t pos = mdata.cols_[proid << 1];
      std::uint64_t pos1 = mdata.cols_[(proid << 1) + 1];
      std::uint64_t num = pos1 - pos;
      for (int j = 0; j < num; j++) {
        double beta = mdata.val_[pos + j];
        double se = mdata.val_[pos + j + num];
        double zsxz = beta / se;
        double pxz = pchisq(zsxz * zsxz, 1);
        if (pxz <= 1) {
          out_esi_id_m.push_back(mdata.rowid_[pos + j]);
          out_epi_id_m.push_back(i);
          out_beta_m.push_back(beta);
          out_se_m.push_back(se);
          out_pval_m.push_back(pxz);
        }
      }
    }
  }

  std::vector<double> out_esi_ld_m;
  std::vector<std::string> out_esi_rs_m;
  std::vector<int> stend_m;
  stend_m.push_back(0);
  int curprid_m = out_epi_id_m[0];
  for (int i = 0; i < out_esi_id_m.size(); i++) {
    if (out_epi_id_m[i] != curprid_m) {
      stend_m.push_back(i);
      curprid_m = out_epi_id_m[i];
    }
    out_esi_rs_m.push_back(mdata.esi_rs_[out_esi_id_m[i]]);
    out_esi_ld_m.push_back(-9);
    snp_name_map.insert(std::pair<std::string, int>(mdata.esi_rs_[out_esi_id_m[i]], mapsize));
    if (mapsize < snp_name_map.size()) {
      out_rs.push_back(mdata.esi_rs_[out_esi_id_m[i]]);
      out_chr.push_back(mdata.esi_chr_[out_esi_id_m[i]]);
      out_bp.push_back(mdata.esi_bp_[out_esi_id_m[i]]);
      out_a1.push_back(mdata.esi_allele1_[out_esi_id_m[i]]);
      out_a2.push_back(mdata.esi_allele2_[out_esi_id_m[i]]);
      mapsize = snp_name_map.size();
    }
  }
  stend_m.push_back(static_cast<int>(out_esi_id_m.size()));

  for (std::uint32_t ii = 0; ii < ldprb.size(); ii++) {
    std::string curprb = ldprb[ii];
    int mpid = -9;
    for (int j : out_epi_id_m) {
      if (mdata.epi_prb_id_[j] == curprb) {
        mpid = j;
        break;
      }
    }

    std::vector<std::string> outrs;
    for (int j = stend_m[mpid]; j < stend_m[mpid + 1]; j++) outrs.push_back(out_esi_rs_m[j]);
    std::vector<std::string> ldsnp;
    for (int j = ldnperprb[ii]; j < ldnperprb[ii + 1]; j++) ldsnp.push_back(ldrs[j]);
    std::vector<int> idx;
    match(ldsnp, outrs, idx);
    for (int j = 0; j < idx.size(); j++) out_esi_ld_m[stend_m[mpid] + idx[j]] = outld[ldnperprb[ii] + j];
  }
  std::cout << "Total " << out_esi_id_m.size() << " eQTLs for " << ldprbid.size() << " probes are extracted."
            << std::endl;

  // gwas info
  printf("\nRetrieving GWAS summary information from plot region...\n");
  std::vector<std::string> gwas_rs;
  std::vector<float> gwas_be;
  std::vector<float> gwas_se;
  for (int i = 0; i < gdata.snp_num_; i++) {
    if (gdata.snp_bp_[i] >= plotfrombp && gdata.snp_bp_[i] <= plottobp) {
      gwas_rs.push_back(gdata.snp_name_[i]);
      gwas_be.push_back(gdata.byz_[i]);
      gwas_se.push_back(gdata.seyz_[i]);
      snp_name_map.insert(std::pair<std::string, int>(gdata.snp_name_[i], mapsize));
      if (mapsize < snp_name_map.size()) {
        out_rs.push_back(gdata.snp_name_[i]);
        out_chr.push_back(curchr);
        out_bp.push_back(gdata.snp_bp_[i]);
        out_a1.push_back(gdata.allele_1_[i]);
        out_a2.push_back(gdata.allele_2_[i]);
        mapsize = snp_name_map.size();
      }
    }
  }
  printf("%ld SNPs are extracted from SNP BP: %d bp to SNP BP %d bp of GWAS summary dataset.\n", gwas_rs.size(),
         plotfrombp, plottobp);

  // eQTL info
  printf("\nRetrieving eQTL summary information from plot region...\n");
  std::vector<std::string> out_epi_name;
  for (auto& smrrlt : smrrlts) {
    if (smrrlt.p_het_ >= threshphet) {
      out_epi_name.push_back(smrrlt.probe_id_);
    }
  }
  printf(
      "%ld eQTL probes are extracted by the estimated SMR test threshold %e and the estimated HEIDI test threshold "
      "%f.\n",
      out_epi_name.size(), threshpsmrest, threshphet);
  std::vector<int> include;
  for (const auto& i : out_epi_name) {
    iter = edata.probe_name_map_.find(i);
    if (iter != edata.probe_name_map_.end()) {
      include.push_back(iter->second);
    }
  }
  std::stable_sort(include.begin(), include.end());
  edata.include_.swap(include);
  extract_eqtl_snp(&edata, curchr, from_esnpkb, end_esnpkb);
  read_besd_file(&edata, std::string(eqtlFileName) + ".besd");

  rm_unmatched_snp(&edata, &mdata);

  std::vector<int> out_esi_id;
  std::vector<int> out_epi_id;
  out_epi_name.clear();
  std::vector<float> out_beta;
  std::vector<float> out_se;
  std::vector<double> out_pval;
  if (edata.val_num_ == 0) {
    for (std::uint32_t i = 0; i < edata.prob_num_; i++) {
      for (std::uint32_t j = 0; j < edata.snp_num_; j++) {
        double beta = edata.bxz_[i][j];
        double se = edata.sexz_[i][j];
        if (ABS(se + 9) < 1e-6) continue;
        double zsxz = beta / se;
        double pxz = pchisq(zsxz * zsxz, 1);
        if (pxz <= 1) {
          out_esi_id.push_back(j);
          out_epi_id.push_back(i);
          out_epi_name.push_back(edata.epi_prb_id_[i]);
          out_beta.push_back(beta);
          out_se.push_back(se);
          out_pval.push_back(pxz);
        }
      }
    }
  } else {
    for (std::uint32_t i = 0; i < edata.prob_num_; i++) {
      std::uint64_t proid = edata.include_[i];
      std::uint64_t pos = edata.cols_[proid << 1];
      std::uint64_t pos1 = edata.cols_[(proid << 1) + 1];
      std::uint64_t num = pos1 - pos;
      for (int j = 0; j < num; j++) {
        double beta = edata.val_[pos + j];
        double se = edata.val_[pos + j + num];
        double zsxz = beta / se;
        double pxz = pchisq(zsxz * zsxz, 1);
        if (pxz <= 1) {
          out_esi_id.push_back(edata.rowid_[pos + j]);
          out_epi_id.push_back(i);
          out_beta.push_back(beta);
          out_se.push_back(se);
          out_pval.push_back(pxz);
        }
      }
    }
  }

  std::vector<double> out_esi_ld;
  std::vector<std::string> out_esi_rs;
  std::vector<int> stend;
  stend.push_back(0);
  int curprid = out_epi_id[0];
  for (int i = 0; i < out_esi_id.size(); i++) {
    if (out_epi_id[i] != curprid) {
      stend.push_back(i);
      curprid = out_epi_id[i];
    }
    out_esi_rs.push_back(edata.esi_rs_[out_esi_id[i]]);
    out_esi_ld.push_back(-9);
    snp_name_map.insert(std::pair<std::string, int>(edata.esi_rs_[out_esi_id[i]], mapsize));
    if (mapsize < snp_name_map.size()) {
      out_rs.push_back(edata.esi_rs_[out_esi_id[i]]);
      out_chr.push_back(edata.esi_chr_[out_esi_id[i]]);
      out_bp.push_back(edata.esi_bp_[out_esi_id[i]]);
      out_a1.push_back(edata.esi_allele1_[out_esi_id[i]]);
      out_a2.push_back(edata.esi_allele2_[out_esi_id[i]]);
      mapsize = snp_name_map.size();
    }
  }
  stend.push_back(static_cast<int>(out_esi_id.size()));

  std::vector<int> bprank;
  getRank_norep(out_bp, bprank);
  std::vector<std::string> tmptmpstr;
  tmptmpstr.resize(out_rs.size());
  for (int i = 0; i < out_rs.size(); i++) tmptmpstr[bprank[i]] = out_rs[i];
  out_rs.swap(tmptmpstr);
  std::vector<int> tmptmpint;
  tmptmpint.resize(out_rs.size());
  for (int i = 0; i < out_rs.size(); i++) tmptmpint[bprank[i]] = out_bp[i];
  out_bp.swap(tmptmpint);
  std::vector<std::string> tmptmpchar;
  tmptmpchar.resize(out_rs.size());
  for (int i = 0; i < out_rs.size(); i++) tmptmpchar[bprank[i]] = out_a1[i];
  out_a1.swap(tmptmpchar);
  tmptmpchar.resize(out_rs.size());
  for (int i = 0; i < out_rs.size(); i++) tmptmpchar[bprank[i]] = out_a2[i];
  out_a2.swap(tmptmpchar);

  // for plot
  std::string plotdir = "";
  std::string plotnm = outFileName;
  for (long j = strlen(outFileName) - 1; j >= 0; j--) {
    if (outFileName[j] == '/') {
      plotdir = std::string(outFileName).substr(0, j + 1);
      plotnm = std::string(outFileName).substr(j + 1, strlen(outFileName));
      break;
    }
  }
  if (plotdir == "") plotdir = "./";
  plotdir = std::string(plotdir) + "plot";
  struct stat st = {0};
  if (stat(plotdir.c_str(), &st) == -1) {
#if defined _WIN64 || defined _WIN32
    _mkdir(plotdir.c_str());
#else
    mkdir(plotdir.c_str(), 0755);
#endif
  }
  std::string plot_path = std::string(plotdir) + "/" + plotnm + "." + prbname + ".txt";
  FILE* plotfile = nullptr;
  plotfile = fopen(plot_path.c_str(), "w");
  if (!(plotfile)) {
    printf("Open error %s\n", plot_path.c_str());
    exit(1);
  }
  std::string outstr = "$eprobe " + atos(smrrlts.size()) + " " + prbname + '\n';
  fputs_checked(outstr.c_str(), plotfile);

  for (int i = 0; i < smrrlts.size(); i++) {
    outstr = smrrlts[i].probe_id_ + ' ' + atos(smrrlts[i].probe_chr_) + ' ' + atos(smrrlts[i].probe_bp_) + ' ' +
             smrrlts[i].gene_ + ' ' + (egstart[i] == -9 ? "NA" : atos(egstart[i])) + ' ' +
             (egend[i] == -9 ? "NA" : atos(egend[i])) + ' ' + smrrlts[i].orien_ + ' ' +
             (smrrlts[i].p_smr_ + 9 < 1e-6 ? "NA" : dtos(smrrlts[i].p_smr_)) + ' ' +
             (smrrlts[i].p_het_ + 9 < 1e-6 ? "NA" : dtos(smrrlts[i].p_het_)) + '\n';
    if (fputs_checked(outstr.c_str(), plotfile)) {
      printf("ERROR: in writing file %s .\n", plot_path.c_str());
      exit(EXIT_FAILURE);
    }
  }
  outstr = "$mprobe " + atos(msmrrlts.size()) + '\n';
  if (fputs_checked(outstr.c_str(), plotfile)) {
    printf("ERROR: in writing file %s .\n", plot_path.c_str());
    exit(EXIT_FAILURE);
  }

  for (int i = 0; i < msmrrlts.size(); i++) {
    outstr = msmrrlts[i].probe_id_ + ' ' + atos(msmrrlts[i].probe_chr_) + ' ' + atos(msmrrlts[i].probe_bp_) + ' ' +
             msmrrlts[i].gene_ + ' ' + (mgstart[i] == -9 ? "NA" : atos(mgstart[i])) + ' ' +
             (mgend[i] == -9 ? "NA" : atos(mgend[i])) + ' ' + msmrrlts[i].orien_ + ' ' +
             (msmrrlts[i].p_smr_ + 9 < 1e-6 ? "NA" : dtos(msmrrlts[i].p_smr_)) + ' ' +
             (msmrrlts[i].p_het_ + 9 < 1e-6 ? "NA" : dtos(msmrrlts[i].p_het_)) + '\n';
    if (fputs_checked(outstr.c_str(), plotfile)) {
      printf("ERROR: in writing file %s .\n", plot_path.c_str());
      exit(EXIT_FAILURE);
    }
  }
  outstr = "$m2eprobe " + atos(e2msmrrlts.size()) + '\n';
  if (fputs_checked(outstr.c_str(), plotfile)) {
    printf("ERROR: in writing file %s .\n", plot_path.c_str());
    exit(EXIT_FAILURE);
  }

  for (int i = 0; i < e2msmrrlts.size(); i++) {
    outstr = e2msmrrlts[i].probe_id_ + ' ' + atos(e2msmrrlts[i].probe_chr_) + ' ' + atos(e2msmrrlts[i].probe_bp_) + ' ' +
             e2msmrrlts[i].gene_ + ' ' + (e2mgstart[i] == -9 ? "NA" : atos(e2mgstart[i])) + ' ' +
             (e2mgend[i] == -9 ? "NA" : atos(e2mgend[i])) + ' ' + e2msmrrlts[i].orien_ + ' ' +
             (e2msmrrlts[i].p_smr_ + 9 < 1e-6 ? "NA" : dtos(e2msmrrlts[i].p_smr_)) + ' ' +
             (e2msmrrlts[i].p_het_ + 9 < 1e-6 ? "NA" : dtos(e2msmrrlts[i].p_het_)) + '\n';
    if (fputs_checked(outstr.c_str(), plotfile)) {
      printf("ERROR: in writing file %s .\n", plot_path.c_str());
      exit(EXIT_FAILURE);
    }
  }

  outstr = "$SNP " + atos(out_rs.size()) + '\n';
  if (fputs_checked(outstr.c_str(), plotfile)) {
    printf("ERROR: in writing file %s .\n", plot_path.c_str());
    exit(EXIT_FAILURE);
  }
  for (int i = 0; i < out_rs.size(); i++) {
    outstr = out_rs[i] + ' ' + atos(out_chr[i]) + ' ' + atos(out_bp[i]) + ' ' + out_a1[i] + ' ' + out_a2[i] + '\n';
    if (fputs_checked(outstr.c_str(), plotfile)) {
      printf("ERROR: in writing file %s .\n", plot_path.c_str());
      exit(EXIT_FAILURE);
    }
  }
  outstr = "$GWAS " + atos(gwas_rs.size()) + '\n';
  if (fputs_checked(outstr.c_str(), plotfile)) {
    printf("ERROR: in writing file %s .\n", plot_path.c_str());
    exit(EXIT_FAILURE);
  }
  for (int i = 0; i < gwas_rs.size(); i++) {
    outstr = gwas_rs[i] + ' ' + atos(gwas_be[i]) + ' ' + atos(gwas_se[i]) + '\n';
    if (fputs_checked(outstr.c_str(), plotfile)) {
      printf("ERROR: in writing file %s .\n", plot_path.c_str());
      exit(EXIT_FAILURE);
    }
  }
  outstr = "$eQTL " + atos(edata.prob_num_) + '\n';
  if (fputs_checked(outstr.c_str(), plotfile)) {
    printf("ERROR: in writing file %s .\n", plot_path.c_str());
    exit(EXIT_FAILURE);
  }
  for (int i = 0; i < stend.size() - 1; i++) {
    outstr = edata.epi_prb_id_[out_epi_id[stend[i]]] + " " + atos(stend[i + 1] - stend[i]) + '\n';
    if (fputs_checked(outstr.c_str(), plotfile)) {
      printf("ERROR: in writing file %s .\n", plot_path.c_str());
      exit(EXIT_FAILURE);
    }
    for (int j = stend[i]; j < stend[i + 1]; j++) {
      outstr = out_esi_rs[j] + ' ' + atos(out_beta[j]) + ' ' + atos(out_se[j]) + ' ' +
               (out_esi_ld[j] + 9 < 1e-6 ? "NA" : atos(out_esi_ld[j])) + '\n';
      if (fputs_checked(outstr.c_str(), plotfile)) {
        printf("ERROR: in writing file %s .\n", plot_path.c_str());
        exit(EXIT_FAILURE);
      }
    }
  }
  outstr = "$mQTL " + atos(mdata.prob_num_) + '\n';
  if (fputs_checked(outstr.c_str(), plotfile)) {
    printf("ERROR: in writing file %s .\n", plot_path.c_str());
    exit(EXIT_FAILURE);
  }
  for (int i = 0; i < stend_m.size() - 1; i++) {
    outstr = mdata.epi_prb_id_[out_epi_id_m[stend_m[i]]] + " " + atos(stend_m[i + 1] - stend_m[i]) + '\n';
    if (fputs_checked(outstr.c_str(), plotfile)) {
      printf("ERROR: in writing file %s .\n", plot_path.c_str());
      exit(EXIT_FAILURE);
    }
    for (int j = stend_m[i]; j < stend_m[i + 1]; j++) {
      outstr = out_esi_rs_m[j] + ' ' + atos(out_beta_m[j]) + ' ' + atos(out_se_m[j]) + ' ' +
               (out_esi_ld_m[j] + 9 < 1e-6 ? "NA" : atos(out_esi_ld_m[j])) + '\n';
      if (fputs_checked(outstr.c_str(), plotfile)) {
        printf("ERROR: in writing file %s .\n", plot_path.c_str());
        exit(EXIT_FAILURE);
      }
    }
  }
  outstr = "$Gene " + atos(gidx.size()) + '\n';
  if (fputs_checked(outstr.c_str(), plotfile)) {
    printf("ERROR: in writing file %s .\n", plot_path.c_str());
    exit(EXIT_FAILURE);
  }
  for (int i : gidx) {
    outstr = atos(gene_anno_chr[i]) + ' ' + atos(gene_anno_start[i]) + ' ' + atos(gene_anno_end[i]) + ' ' +
             gene_anno_genename[i] + ' ' + strand[i] + '\n';
    if (fputs_checked(outstr.c_str(), plotfile)) {
      printf("ERROR: in writing file %s .\n", plot_path.c_str());
      exit(EXIT_FAILURE);
    }
  }

  fclose(plotfile);

  std::cout << "Information for plot has been saved in " << plot_path << "." << std::endl;
}

void plot_newheidi(char* outFileName, char* bFileName, char* gwasFileName, char* eqtlFileName, double maf,
                   char* indilstName, char* snplstName, char* problstName, bool bFlag, double p_hetero, double ld_top,
                   int m_hetero, int opt_hetero, char* indilst2remove, char* snplst2exclde, char* problst2exclde,
                   double p_smr, char* refSNP, bool heidioffFlag, int cis_itvl, char* genelistName, int chr, int prbchr,
                   char* prbname, char* fromprbname, char* toprbname, int prbWind, int fromprbkb, int toprbkb,
                   bool prbwindFlag, char* genename, int snpchr, char* snprs, char* fromsnprs, char* tosnprs,
                   int snpWind, int fromsnpkb, int tosnpkb, bool snpwindFlag, bool cis_flag, char* geneAnnoName,
                   double threshpsmrest, bool new_het_mtd, double threshphet, double ld_min, bool sampleoverlap,
                   double pmecs, int minCor, double afthresh, double percenthresh, const RuntimeContext& runtime, const AnalysisOptions& analysis_options) {
  setNbThreads(runtime.num_threads_);
  if (prbname == nullptr) throw std::runtime_error("Error: please input probe to plot by the flag --probe.");
  if (!prbwindFlag) throw std::runtime_error("Error: please input probe window by the flag --probe-wind.");
  if (bFileName == nullptr)
    throw std::runtime_error("Error: please input Plink file by the flag --bfile.");
  if (gwasFileName == nullptr)
    throw std::runtime_error("Error: please input GWAS summary data  by the flag --gwas-summary.");
  if (eqtlFileName == nullptr)
    throw std::runtime_error("Error: please input eQTL summary data  by the flag --eqtl-summary.");
  if (geneAnnoName == nullptr)
    throw std::runtime_error("Error: please input gene annotation file by the flag --gene-list.");
  if (ld_min > ld_top) {
    printf("ERROR: --ld-min %f is larger than --ld-top %f.\n", ld_min, ld_top);
    exit(EXIT_FAILURE);
  }
  std::vector<int> gene_anno_chr;
  std::vector<std::string> gene_anno_genename;
  std::vector<int> gene_anno_start;
  std::vector<int> gene_anno_end;
  std::vector<std::string> strand;
  read_gene_anno_strand(geneAnnoName, gene_anno_chr, gene_anno_genename, gene_anno_start, gene_anno_end, strand);
  std::unordered_map<std::string, int> gene_anno_map;
  std::unordered_map<std::string, int>::iterator iter;
  for (int i = 0; i < gene_anno_genename.size(); i++) gene_anno_map.emplace(gene_anno_genename[i], i);

  EqtlData edata;
  BedData bdata;
  GwasData gdata;
  read_epi_file(&edata, std::string(eqtlFileName) + ".epi");
  extract_prob(&edata, prbname, prbWind);

  long idx = -9;
  for (int i = 0; i < edata.include_.size(); i++)
    if (edata.epi_prb_id_[edata.include_[i]] == prbname) idx = edata.include_[i];
  int prbbp = edata.epi_bp_[idx];
  int curchr = edata.epi_chr_[idx];
  int plotfrombp = (prbbp - prbWind * 1000 > 0) ? prbbp - prbWind * 1000 : 0;
  int plottobp = prbbp + prbWind * 1000;
  printf("The position of probe %s is %d. the plot region [%d , %d] is set.\n", prbname, prbbp, plotfrombp, plottobp);

  // get gene list in this plot region
  std::vector<int> gidx;
  for (int i = 0; i < gene_anno_genename.size(); i++)
    if (gene_anno_chr[i] == curchr && gene_anno_start[i] >= plotfrombp && gene_anno_end[i] <= plottobp)
      gidx.push_back(i);
  printf("%ld genes are included in the plot region.\n", gidx.size());

  int from_esnpbp = (plotfrombp - cis_itvl * 1000 > 0) ? plotfrombp - cis_itvl * 1000 : 0;
  int end_esnpbp = plottobp + cis_itvl * 1000;

  printf("\nTo conduct SMR test and HEIDI test, the analysis region [%d , %d] is set.\n", from_esnpbp, end_esnpbp);
  int from_esnpkb = ceil(from_esnpbp / 1000.0);
  int end_esnpkb = ceil(end_esnpbp / 1000.0);

  read_esi_file(&edata, std::string(eqtlFileName) + ".esi");
  extract_eqtl_snp(&edata, curchr, from_esnpkb, end_esnpkb);
  if (snplst2exclde != nullptr) exclude_eqtl_snp(&edata, snplst2exclde);

  read_fam_file(&bdata, std::string(bFileName) + ".fam");
  if (indilstName != nullptr) keep_indi(&bdata, indilstName);
  if (indilst2remove != nullptr) remove_indi(&bdata, indilst2remove);
  read_bim_file(&bdata, std::string(bFileName) + ".bim");
  extract_region_bp(&bdata, curchr, from_esnpkb, end_esnpkb);
  if (snplstName != nullptr) extract_snp(&bdata, snplstName);
  if (snplst2exclde != nullptr) exclude_snp(&bdata, snplst2exclde);

  read_gwas_data(&gdata, gwasFileName);
  std::vector<int> idx1;
  gdata.snp_bp_.clear();
  gdata.snp_bp_.resize(gdata.snp_name_.size());
  gdata.include_.clear();

  idx1.resize(gdata.snp_name_.size());
  for (int l = 0; l < gdata.snp_name_.size(); l++) {
    iter = bdata.snp_name_map_.find(gdata.snp_name_[l]);
    if (iter != bdata.snp_name_map_.end()) idx1[l] = iter->second;
    else {
      idx1[l] = -9;
    }
  }
  for (int i = 0; i < gdata.snp_name_.size(); i++) {
    if (idx1[i] != -9) {
      gdata.include_.push_back(i);
      gdata.snp_bp_[i] = bdata.bp_[idx1[i]];
    }
  }
  printf("%ld SNPs are extracted from SNP BP: %d Kb to SNP BP: %d Kb of GWAS summary dataset.\n\n",
         gdata.include_.size(), from_esnpkb, end_esnpkb);
  update_gwas(&gdata);

  // eSMR begins
  printf("\nPerforming SMR test the and HEIDI test ...\n");
  EqtlData edata_clone;
  EqtlData mdata_clone;
  BedData bdata_clone;
  GwasData gdata_clone;
  psudoclone(&edata, &edata_clone);
  psudoclone(&gdata, &gdata_clone);
  psudoclone(&bdata, &bdata_clone);

  allele_check(&bdata_clone, &gdata_clone, &edata_clone);
  read_bed_file(&bdata_clone, std::string(bFileName) + ".bed");
  if (bdata_clone.mu_.empty()) calcu_mu(&bdata_clone);
  if (maf > 0) {
    filter_snp_maf(&bdata_clone, maf);
    update_geIndx(&bdata_clone, &gdata_clone, &edata_clone);
  }
  if (analysis_options.force_freq_check_) {
    double prop = freq_check(&bdata_clone, &gdata_clone, &edata_clone, afthresh, percenthresh, outFileName);
    if (prop > percenthresh) {
      printf(
          "ERROR: the analysis stopped because more than %0.2f%% of the SNPs were removed by the allele frequency "
          "difference check. You can change the proportion threshold by the flag --diff-freq-prop.\n",
          100 * percenthresh);
      exit(EXIT_FAILURE);
    }
  }
  update_gwas(&gdata_clone);
  read_besd_file(&edata_clone, std::string(eqtlFileName) + ".besd");
  if (edata_clone.rowid_.empty() && edata_clone.bxz_.empty()) {
    printf("No data included in the analysis.\n");
    exit(EXIT_FAILURE);
  }

  std::vector<SmrResult> smrrlts;
  // eqtl ld info
  std::vector<int> ldprbid;
  std::vector<std::string> ldprb;
  std::vector<int> ldnperprb;
  std::vector<std::string> ldrs;
  std::vector<double> outld;

  smr_heidi_plot(smrrlts, ldprbid, ldprb, ldnperprb, ldrs, outld, &bdata_clone, &gdata_clone, &edata_clone, cis_itvl,
                 false, refSNP, p_hetero, ld_top, m_hetero, p_smr, threshpsmrest, threshphet, ld_min, new_het_mtd,
                 opt_hetero, sampleoverlap, pmecs, minCor, runtime, analysis_options);
  std::vector<int> egstart;
  std::vector<int> egend;
  for (auto& smrrlt : smrrlts) {
    iter = gene_anno_map.find(smrrlt.gene_);
    if (iter != gene_anno_map.end()) {
      egstart.push_back(gene_anno_start[iter->second]);
      egend.push_back(gene_anno_end[iter->second]);
    } else {
      egstart.push_back(-9);
      egend.push_back(-9);
    }
  }

  // before get gwas and eQTL info, unmatched SNPs should be removed and switched alleles should be aligned
  rm_unmatched_snp(&gdata, &edata);  // allele check at the same time
  update_gwas(&gdata);

  // SNP info (combined gwas, eQTL)
  std::vector<std::string> out_rs;
  std::vector<int> out_chr;
  std::vector<int> out_bp;
  std::vector<std::string> out_a1;
  std::vector<std::string> out_a2;
  std::map<std::string, int> snp_name_map;
  long mapsize = 0;

  // eQTL info
  printf("\nRetrieving eQTL summary information from plot region...\n");
  std::vector<std::string> out_epi_name;
  for (auto& smrrlt : smrrlts) {
    // output all the eQTL that passed a threshold.
    if (threshphet == 0 || smrrlt.p_het_ - threshphet >= 0) {
      out_epi_name.push_back(smrrlt.probe_id_);
    }
  }
  printf(
      "%ld eQTL probes are extracted by the estimated SMR test threshold %e and the estimated HEIDI test threshold "
      "%f.\n",
      out_epi_name.size(), threshpsmrest, threshphet);
  std::vector<int> include;
  for (const auto& i : out_epi_name) {
    iter = edata.probe_name_map_.find(i);
    if (iter != edata.probe_name_map_.end()) {
      include.push_back(iter->second);
    }
  }
  std::stable_sort(include.begin(), include.end());
  edata.include_.swap(include);
  extract_eqtl_snp(&edata, curchr, from_esnpkb, end_esnpkb);
  read_besd_file(&edata, std::string(eqtlFileName) + ".besd");
  std::vector<int> out_esi_id;
  std::vector<int> out_epi_id;
  out_epi_name.clear();
  std::vector<float> out_beta;
  std::vector<float> out_se;
  std::vector<double> out_pval;
  if (edata.val_num_ == 0) {
    for (std::uint32_t i = 0; i < edata.prob_num_; i++) {
      for (std::uint32_t j = 0; j < edata.snp_num_; j++) {
        double beta = edata.bxz_[i][j];
        double se = edata.sexz_[i][j];
        if (ABS(se + 9) < 1e-6) continue;
        double zsxz = beta / se;
        double pxz = pchisq(zsxz * zsxz, 1);
        if (pxz <= 1) {
          out_esi_id.push_back(j);
          out_epi_id.push_back(i);
          out_epi_name.push_back(edata.epi_prb_id_[i]);
          out_beta.push_back(beta);
          out_se.push_back(se);
          out_pval.push_back(pxz);
        }
      }
    }
  } else {
    for (std::uint32_t i = 0; i < edata.prob_num_; i++) {
      std::uint64_t proid = edata.include_[i];
      std::uint64_t pos = edata.cols_[proid << 1];
      std::uint64_t pos1 = edata.cols_[(proid << 1) + 1];
      std::uint64_t num = pos1 - pos;
      for (int j = 0; j < num; j++) {
        double beta = edata.val_[pos + j];
        double se = edata.val_[pos + j + num];
        double zsxz = beta / se;
        double pxz = pchisq(zsxz * zsxz, 1);
        if (pxz <= 1) {
          out_esi_id.push_back(edata.rowid_[pos + j]);
          out_epi_id.push_back(i);
          out_beta.push_back(beta);
          out_se.push_back(se);
          out_pval.push_back(pxz);
        }
      }
    }
  }

  std::vector<double> out_esi_ld;
  std::vector<std::string> out_esi_rs;
  std::vector<int> stend;
  stend.push_back(0);
  int curprid = out_epi_id[0];
  for (int i = 0; i < out_esi_id.size(); i++) {
    if (out_epi_id[i] != curprid) {
      stend.push_back(i);
      curprid = out_epi_id[i];
    }
    out_esi_rs.push_back(edata.esi_rs_[out_esi_id[i]]);
    out_esi_ld.push_back(-9);
    snp_name_map.insert(std::pair<std::string, int>(edata.esi_rs_[out_esi_id[i]], mapsize));
    if (mapsize < snp_name_map.size()) {
      out_rs.push_back(edata.esi_rs_[out_esi_id[i]]);
      out_chr.push_back(edata.esi_chr_[out_esi_id[i]]);
      out_bp.push_back(edata.esi_bp_[out_esi_id[i]]);
      out_a1.push_back(edata.esi_allele1_[out_esi_id[i]]);
      out_a2.push_back(edata.esi_allele2_[out_esi_id[i]]);
      mapsize = snp_name_map.size();
    }
  }
  stend.push_back(static_cast<int>(out_esi_id.size()));

  for (std::uint32_t ii = 0; ii < ldprbid.size(); ii++) {
    std::vector<std::string> outrs;
    for (int j = stend[ii]; j < stend[ii + 1]; j++) outrs.push_back(out_esi_rs[j]);
    std::vector<std::string> ldsnp;
    for (int j = ldnperprb[ii]; j < ldnperprb[ii + 1]; j++) ldsnp.push_back(ldrs[j]);
    std::vector<int> idx;
    match(ldsnp, outrs, idx);
    for (int j = 0; j < idx.size(); j++) out_esi_ld[stend[ii] + idx[j]] = outld[ldnperprb[ii] + j];
  }
  std::cout << "Total " << out_esi_id.size() << " eQTLs for " << ldprbid.size() << " probes are extracted."
            << std::endl;

  // gwas info
  printf("\nRetrieving GWAS summary information from plot region...\n");
  std::vector<std::string> gwas_rs;
  std::vector<float> gwas_be;
  std::vector<float> gwas_se;
  for (int i = 0; i < gdata.snp_num_; i++) {
    if (gdata.snp_bp_[i] >= plotfrombp && gdata.snp_bp_[i] <= plottobp) {
      gwas_rs.push_back(gdata.snp_name_[i]);
      gwas_be.push_back(gdata.byz_[i]);
      gwas_se.push_back(gdata.seyz_[i]);
      snp_name_map.insert(std::pair<std::string, int>(gdata.snp_name_[i], mapsize));
      if (mapsize < snp_name_map.size()) {
        out_rs.push_back(gdata.snp_name_[i]);
        out_chr.push_back(curchr);
        out_bp.push_back(gdata.snp_bp_[i]);
        out_a1.push_back(gdata.allele_1_[i]);
        out_a2.push_back(gdata.allele_2_[i]);
        mapsize = snp_name_map.size();
      }
    }
  }
  printf("%ld SNPs are extracted from SNP BP: %d bp to SNP BP %d bp of GWAS summary dataset.\n", gwas_rs.size(),
         plotfrombp, plottobp);

  // sort SNPs
  std::vector<int> bprank;
  getRank_norep(out_bp, bprank);
  std::vector<std::string> tmptmpstr;
  tmptmpstr.resize(out_rs.size());
  for (int i = 0; i < out_rs.size(); i++) tmptmpstr[bprank[i]] = out_rs[i];
  out_rs.swap(tmptmpstr);
  std::vector<int> tmptmpint;
  tmptmpint.resize(out_rs.size());
  for (int i = 0; i < out_rs.size(); i++) tmptmpint[bprank[i]] = out_bp[i];
  out_bp.swap(tmptmpint);
  std::vector<std::string> tmptmpchar;
  tmptmpchar.resize(out_rs.size());
  for (int i = 0; i < out_rs.size(); i++) tmptmpchar[bprank[i]] = out_a1[i];
  out_a1.swap(tmptmpchar);
  tmptmpchar.resize(out_rs.size());
  for (int i = 0; i < out_rs.size(); i++) tmptmpchar[bprank[i]] = out_a2[i];
  out_a2.swap(tmptmpchar);

  // for plot
  std::string plotdir = "";
  std::string plotnm = outFileName;
  for (long j = strlen(outFileName) - 1; j >= 0; j--) {
    if (outFileName[j] == '/') {
      plotdir = std::string(outFileName).substr(0, j + 1);
      plotnm = std::string(outFileName).substr(j + 1, strlen(outFileName));
      break;
    }
  }
  if (plotdir == "") plotdir = "./";
  plotdir = std::string(plotdir) + "plot";
  struct stat st = {0};
  if (stat(plotdir.c_str(), &st) == -1) {
#if defined _WIN64 || defined _WIN32
    _mkdir(plotdir.c_str());
#else
    mkdir(plotdir.c_str(), 0755);
#endif
  }
  std::string plot_path = std::string(plotdir) + "/" + plotnm + "." + prbname + ".txt";
  FILE* plotfile = nullptr;
  plotfile = fopen(plot_path.c_str(), "w");
  if (!(plotfile)) {
    printf("Open error %s\n", plot_path.c_str());
    exit(1);
  }
  std::string outstr = "$probe " + atos(smrrlts.size()) + " " + prbname + '\n';
  fputs_checked(outstr.c_str(), plotfile);

  for (int i = 0; i < smrrlts.size(); i++) {
    outstr = smrrlts[i].probe_id_ + ' ' + atos(smrrlts[i].probe_chr_) + ' ' + atos(smrrlts[i].probe_bp_) + ' ' +
             smrrlts[i].gene_ + ' ' + (egstart[i] == -9 ? "NA" : atos(egstart[i])) + ' ' +
             (egend[i] == -9 ? "NA" : atos(egend[i])) + ' ' + smrrlts[i].orien_ + ' ' +
             (smrrlts[i].p_smr_ + 9 < 1e-6 ? "NA" : dtos(smrrlts[i].p_smr_)) + ' ' +
             (smrrlts[i].p_het_ + 9 < 1e-6 ? "NA" : dtos(smrrlts[i].p_het_)) + '\n';
    if (fputs_checked(outstr.c_str(), plotfile)) {
      printf("ERROR: in writing file %s .\n", plot_path.c_str());
      exit(EXIT_FAILURE);
    }
  }

  outstr = "$SNP " + atos(out_rs.size()) + '\n';
  if (fputs_checked(outstr.c_str(), plotfile)) {
    printf("ERROR: in writing file %s .\n", plot_path.c_str());
    exit(EXIT_FAILURE);
  }
  for (int i = 0; i < out_rs.size(); i++) {
    outstr = out_rs[i] + ' ' + atos(out_chr[i]) + ' ' + atos(out_bp[i]) + ' ' + out_a1[i] + ' ' + out_a2[i] + '\n';
    if (fputs_checked(outstr.c_str(), plotfile)) {
      printf("ERROR: in writing file %s .\n", plot_path.c_str());
      exit(EXIT_FAILURE);
    }
  }
  outstr = "$GWAS " + atos(gwas_rs.size()) + '\n';
  if (fputs_checked(outstr.c_str(), plotfile)) {
    printf("ERROR: in writing file %s .\n", plot_path.c_str());
    exit(EXIT_FAILURE);
  }
  for (int i = 0; i < gwas_rs.size(); i++) {
    outstr = gwas_rs[i] + ' ' + atos(gwas_be[i]) + ' ' + atos(gwas_se[i]) + '\n';
    if (fputs_checked(outstr.c_str(), plotfile)) {
      printf("ERROR: in writing file %s .\n", plot_path.c_str());
      exit(EXIT_FAILURE);
    }
  }
  outstr = "$eQTL " + atos(edata.prob_num_) + '\n';
  if (fputs_checked(outstr.c_str(), plotfile)) {
    printf("ERROR: in writing file %s .\n", plot_path.c_str());
    exit(EXIT_FAILURE);
  }
  for (int i = 0; i < stend.size() - 1; i++) {
    outstr = edata.epi_prb_id_[out_epi_id[stend[i]]] + " " + atos(stend[i + 1] - stend[i]) + '\n';
    if (fputs_checked(outstr.c_str(), plotfile)) {
      printf("ERROR: in writing file %s .\n", plot_path.c_str());
      exit(EXIT_FAILURE);
    }
    for (int j = stend[i]; j < stend[i + 1]; j++) {
      outstr = out_esi_rs[j] + ' ' + atos(out_beta[j]) + ' ' + atos(out_se[j]) + ' ' +
               (out_esi_ld[j] + 9 < 1e-6 ? "NA" : atos(out_esi_ld[j])) + '\n';
      if (fputs_checked(outstr.c_str(), plotfile)) {
        printf("ERROR: in writing file %s .\n", plot_path.c_str());
        exit(EXIT_FAILURE);
      }
    }
  }

  if (strand.size() > 0) {
    outstr = "$Gene " + atos(gidx.size()) + '\n';
    if (fputs_checked(outstr.c_str(), plotfile)) {
      printf("ERROR: in writing file %s .\n", plot_path.c_str());
      exit(EXIT_FAILURE);
    }
    for (int i : gidx) {
      outstr = atos(gene_anno_chr[i]) + ' ' + atos(gene_anno_start[i]) + ' ' + atos(gene_anno_end[i]) + ' ' +
               gene_anno_genename[i] + ' ' + strand[i] + '\n';
      if (fputs_checked(outstr.c_str(), plotfile)) {
        printf("ERROR: in writing file %s .\n", plot_path.c_str());
        exit(EXIT_FAILURE);
      }
    }
  }

  fclose(plotfile);

  std::cout << "Information for plot has been saved in " << plot_path << "." << std::endl;
}

void count_cis(char* outFileName, char* eqtlFileName, double p_smr, int cis_itvl) {
  std::string logstr;

  EqtlData eqtlinfo;
  std::cout << std::endl << "Reading eQTL summary data..." << std::endl;
  if (eqtlFileName != nullptr) {
    read_epi_file(&eqtlinfo, std::string(eqtlFileName) + ".epi");
    read_esi_file(&eqtlinfo, std::string(eqtlFileName) + ".esi");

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
  if (eqtlinfo.val_num_ == 0) {
    for (std::uint32_t i = 0; i < eqtlinfo.prob_num_; i++) {
      double beta_top = 0;
      double se_top = 1;
      double pxz_top = 1;
      int esi_id_top = -1;
      int epi_id_top = -1;
      int prbbp = eqtlinfo.epi_bp_[i];
      int prbchr = eqtlinfo.epi_chr_[i];
      int cisR = prbbp + cis_itvl * 1000;
      int cisL = (prbbp - cis_itvl * 1000) > 0 ? (prbbp - cis_itvl * 1000) : 0;

      for (std::uint32_t j = 0; j < eqtlinfo.snp_num_; j++) {
        int snpbp = eqtlinfo.esi_bp_[j];
        int snpchr = eqtlinfo.esi_chr_[j];
        if (snpchr == prbchr && snpbp >= cisL && snpbp <= cisR) {
          double beta = eqtlinfo.bxz_[i][j];
          double se = eqtlinfo.sexz_[i][j];
          if (ABS(se + 9) < 1e-6) continue;
          double zsxz = beta / se;
          double pxz = pchisq(zsxz * zsxz, 1);
          if (pxz <= pxz_top) {
            esi_id_top = j;
            epi_id_top = i;
            beta_top = beta;
            se_top = se;
            pxz_top = pxz;
          }
        }
      }

      if (pxz_top <= p_smr) {
        out_esi_id.push_back(esi_id_top);
        out_epi_id.push_back(epi_id_top);
        out_beta.push_back(beta_top);
        out_se.push_back(se_top);
        out_pval.push_back(pxz_top);
      }
    }
  } else {
    for (std::uint32_t i = 0; i < eqtlinfo.prob_num_; i++) {
      std::uint64_t proid = eqtlinfo.include_[i];
      std::uint64_t pos = eqtlinfo.cols_[proid << 1];
      std::uint64_t pos1 = eqtlinfo.cols_[(proid << 1) + 1];
      std::uint64_t num = pos1 - pos;
      double beta_top = 0;
      double se_top = 1;
      double pxz_top = 1;
      int esi_id_top = -1;
      int epi_id_top = -1;
      int prbbp = eqtlinfo.epi_bp_[proid];
      int prbchr = eqtlinfo.epi_chr_[proid];
      int cisR = prbbp + cis_itvl * 1000;
      int cisL = (prbbp - cis_itvl * 1000) > 0 ? (prbbp - cis_itvl * 1000) : 0;
      for (int j = 0; j < num; j++) {
        int esiid = eqtlinfo.rowid_[pos + j];
        int snpbp = eqtlinfo.esi_bp_[esiid];
        int snpchr = eqtlinfo.esi_chr_[esiid];
        if (snpchr == prbchr && snpbp >= cisL && snpbp <= cisR) {
          double beta = eqtlinfo.val_[pos + j];
          double se = eqtlinfo.val_[pos + j + num];
          double zsxz = beta / se;
          double pxz = pchisq(zsxz * zsxz, 1);
          if (pxz <= pxz_top) {
            esi_id_top = eqtlinfo.rowid_[pos + j];
            epi_id_top = i;
            beta_top = beta;
            se_top = se;
            pxz_top = pxz;
          }
        }
      }
      if (pxz_top <= p_smr) {
        out_esi_id.push_back(esi_id_top);
        out_epi_id.push_back(epi_id_top);
        out_beta.push_back(beta_top);
        out_se.push_back(se_top);
        out_pval.push_back(pxz_top);
      }
    }
  }

  std::string smrfile = std::string(outFileName) + ".cis.summary.txt";
  std::ofstream smr(smrfile.c_str());
  if (!smr) throw std::runtime_error("Error: can not open the file " + smrfile + " to save!");

  smr << "Probe" << '\t' << "Probe_Chr" << '\t' << "Probe_bp" << '\t' << "Gene" << '\t' << "Orientation" << '\t'
      << "cis_Chr" << '\t' << "cis_left" << '\t' << "cis_right" << '\t' << "TopSNP" << '\t' << "SNP_Chr" << '\t' << "BP"
      << '\t' << "A1" << '\t' << "A2" << '\t' << "Freq" << '\t' << "b" << '\t' << "se" << '\t' << "p" << '\n';

  for (int i = 0; i < out_esi_id.size(); i++) {
    smr << eqtlinfo.epi_prb_id_[out_epi_id[i]] << '\t' << eqtlinfo.epi_chr_[out_epi_id[i]] << '\t'
        << eqtlinfo.epi_bp_[out_epi_id[i]] << '\t' << eqtlinfo.epi_gene_[out_epi_id[i]] << '\t'
        << eqtlinfo.epi_orien_[out_epi_id[i]] << '\t' << eqtlinfo.esi_chr_[out_esi_id[i]] << '\t'
        << (eqtlinfo.epi_bp_[out_epi_id[i]] - cis_itvl * 1000 > 0 ? (eqtlinfo.epi_bp_[out_epi_id[i]] - cis_itvl * 1000)
                                                                  : 0)
        << '\t' << eqtlinfo.epi_bp_[out_epi_id[i]] + cis_itvl * 1000 << '\t' << eqtlinfo.esi_rs_[out_esi_id[i]] << '\t'
        << eqtlinfo.esi_chr_[out_esi_id[i]] << '\t' << eqtlinfo.esi_bp_[out_esi_id[i]] << '\t'
        << eqtlinfo.esi_allele1_[out_esi_id[i]] << '\t' << eqtlinfo.esi_allele2_[out_esi_id[i]] << '\t'
        << ((eqtlinfo.esi_freq_[out_esi_id[i]] + 9 > 1e-6) ? atos(eqtlinfo.esi_freq_[out_esi_id[i]]) : "NA") << '\t'
        << out_beta[i] << '\t' << out_se[i] << '\t' << out_pval[i] << '\n';
  }

  smr.close();
  std::cout << "Results of " << out_esi_id.size() << " probes have been saved in the file [" + smrfile + "]."
            << std::endl;
}
void count_trans(char* outFileName, char* eqtlFileName, double transThres, long cis_itvl, long trans_itvl) {
  std::string logstr;

  EqtlData eqtlinfo;
  std::cout << std::endl << "Reading eQTL summary data..." << std::endl;
  if (eqtlFileName != nullptr) {
    read_epi_file(&eqtlinfo, std::string(eqtlFileName) + ".epi");
    read_esi_file(&eqtlinfo, std::string(eqtlFileName) + ".esi");

    read_besd_file(&eqtlinfo, std::string(eqtlFileName) + ".besd");
    if (eqtlinfo.rowid_.empty() && eqtlinfo.bxz_.empty()) {
      printf("No data included from %s in the analysis.\n", eqtlFileName);
      exit(EXIT_FAILURE);
    }

  } else
    throw std::runtime_error(
        "Error: please input the eQTL summary information for the eQTL data files by the option --beqtl-summary.\n");
  std::string smrfile = std::string(outFileName) + ".trans.summary.txt";
  std::ofstream smr(smrfile.c_str());
  if (!smr) throw std::runtime_error("Error: can not open the file " + smrfile + " to save!");

  smr << "Probe" << '\t' << "Probe_Chr" << '\t' << "Probe_bp" << '\t' << "Gene" << '\t' << "Orientation" << '\t'
      << "Trans_Chr" << '\t' << "Trans_left" << '\t' << "Trans_right" << '\t' << "TopSNP" << '\t' << "Chr" << '\t'
      << "BP" << '\t' << "A1" << '\t' << "A2" << '\t' << "Freq" << '\t' << "b" << '\t' << "se" << '\t' << "p" << '\n';

  cis_itvl = cis_itvl * 1000;
  trans_itvl = trans_itvl * 1000;
  long probNum = eqtlinfo.include_.size();
  std::vector<info4trans> snpinfo;
  int writc = 0;
  for (int ii = 0; ii < probNum; ii++) {
    int i = eqtlinfo.include_[ii];
    probeinfolst prbifo;
    prbifo.bp_ = eqtlinfo.epi_bp_[i];
    prbifo.probechr_ = eqtlinfo.epi_chr_[i];
    strcpy2(&prbifo.probe_id_, eqtlinfo.epi_prb_id_[i]);
    strcpy2(&prbifo.genename_, eqtlinfo.epi_gene_[i]);
    prbifo.orien_ = eqtlinfo.epi_orien_[i];

    snpinfo.clear();

    if (eqtlinfo.rowid_.empty()) {
      for (int j = 0; j < eqtlinfo.esi_include_.size(); j++) {
        if (fabs(eqtlinfo.sexz_[i][j] + 9) > 1e-6) {
          if ((eqtlinfo.esi_chr_[j] != prbifo.probechr_ ||
               (eqtlinfo.esi_chr_[j] == prbifo.probechr_ && ABS(prbifo.bp_ - eqtlinfo.esi_bp_[j]) > cis_itvl))) {
            info4trans snpinfotmp;
            strcpy2(&snpinfotmp.snprs_, eqtlinfo.esi_rs_[j]);
            snpinfotmp.snpchr_ = eqtlinfo.esi_chr_[j];
            snpinfotmp.bp_ = eqtlinfo.esi_bp_[j];
            snpinfotmp.gd_ = j;
            strcpy2(&snpinfotmp.a1_, eqtlinfo.esi_allele1_[j]);
            strcpy2(&snpinfotmp.a2_, eqtlinfo.esi_allele2_[j]);
            snpinfotmp.freq_ = eqtlinfo.esi_freq_[j];
            snpinfotmp.beta_ = eqtlinfo.bxz_[i][j];
            snpinfotmp.se_ = eqtlinfo.sexz_[i][j];

            snpinfo.push_back(snpinfotmp);
          }
        }
      }

    } else {
      std::uint64_t beta_start = eqtlinfo.cols_[i << 1];
      std::uint64_t se_start = eqtlinfo.cols_[1 + (i << 1)];
      std::uint64_t numsnps = se_start - beta_start;
      for (int j = 0; j < numsnps; j++) {
        int ge_rowid = eqtlinfo.rowid_[beta_start + j];
        if ((eqtlinfo.esi_chr_[ge_rowid] != prbifo.probechr_ ||
             (eqtlinfo.esi_chr_[ge_rowid] == prbifo.probechr_ &&
              ABS(prbifo.bp_ - eqtlinfo.esi_bp_[ge_rowid]) > cis_itvl))) {
          info4trans snpinfotmp;
          snpinfotmp.beta_ = eqtlinfo.val_[beta_start + j];
          snpinfotmp.se_ = eqtlinfo.val_[se_start + j];
          strcpy2(&snpinfotmp.snprs_, eqtlinfo.esi_rs_[ge_rowid]);
          snpinfotmp.snpchr_ = eqtlinfo.esi_chr_[ge_rowid];
          snpinfotmp.bp_ = eqtlinfo.esi_bp_[ge_rowid];
          snpinfotmp.gd_ = ge_rowid;  // save snp id of the raw datastruct
          strcpy2(&snpinfotmp.a1_, eqtlinfo.esi_allele1_[ge_rowid]);
          strcpy2(&snpinfotmp.a2_, eqtlinfo.esi_allele2_[ge_rowid]);
          snpinfotmp.freq_ = eqtlinfo.esi_freq_[ge_rowid];

          snpinfo.push_back(snpinfotmp);
        }
      }
    }

    info4trans* sortptr = &snpinfo[0];
    qsort(sortptr, snpinfo.size(), sizeof(info4trans), comp_i4tran);
    std::vector<long> snpNumPerRegion;
    std::vector<long> leftbound;
    std::vector<long> rightbound;
    std::vector<int> slct_idx;
    std::vector<int> regionChr;
    slct_trans_per_prb(slct_idx, regionChr, snpNumPerRegion, leftbound, rightbound, &prbifo, snpinfo, cis_itvl,
                       trans_itvl, transThres);
    if (snpNumPerRegion.size() == 0) {
    }

    int statidx = 0;
    for (int jj = 0; jj < snpNumPerRegion.size(); jj++) {
      int topid = 0;
      double topz2 = 0;
      for (int k = 0; k < snpNumPerRegion[jj]; k++) {
        int idx = statidx + k;
        double beta = snpinfo[slct_idx[idx]].beta_;
        double se = snpinfo[slct_idx[idx]].se_;
        double z2 = beta / se;
        z2 *= z2;
        if (z2 > topz2) {
          topid = slct_idx[idx];
          topz2 = z2;
        }
      }
      smr << eqtlinfo.epi_prb_id_[i] << '\t' << eqtlinfo.epi_chr_[i] << '\t' << eqtlinfo.epi_bp_[i] << '\t'
          << eqtlinfo.epi_gene_[i] << '\t' << eqtlinfo.epi_orien_[i] << '\t' << regionChr[jj] << '\t' << leftbound[jj]
          << '\t' << rightbound[jj] << '\t' << snpinfo[topid].snprs_ << '\t' << snpinfo[topid].snpchr_ << '\t'
          << snpinfo[topid].bp_ << '\t' << snpinfo[topid].a1_ << '\t' << snpinfo[topid].a2_ << '\t'
          << ((snpinfo[topid].freq_ + 9 > 1e-6) ? atos(snpinfo[topid].freq_) : "NA") << '\t' << snpinfo[topid].beta_
          << '\t' << snpinfo[topid].se_ << '\t' << pchisq(topz2, 1) << '\n';
      writc++;
      statidx += snpNumPerRegion[jj];
    }

    free2(&prbifo.genename_);
    free2(&prbifo.probe_id_);
  }
  free_snplist(snpinfo);

  smr.close();
  std::cout << "Results of " << writc << " trans-regions have been saved in the file [" + smrfile + "]." << std::endl;
}

}  // namespace smr
