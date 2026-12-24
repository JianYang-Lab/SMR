#include "analysis/heidi/heidi_test.hpp"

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
#include "analysis/heidi/ld_covariance.hpp"

using namespace comm_func;
using namespace distributions;
using namespace string_utils;

namespace smr {

void get_square_idxes(std::vector<int>& sn_ids, VectorXd& zsxz, double threshold) {
  for (int i = 0; i < zsxz.size(); i++) {
    if (zsxz[i] * zsxz[i] - threshold > 1e-6) sn_ids.push_back(i);
  }
}
void get_square_ldpruning_idxes(std::vector<int>& sn_ids, VectorXd& zsxz, double threshold, VectorXd& ld_v, long maxid,
                                double ld_top) {
  for (int i = 0; i < zsxz.size(); i++) {
    if (i != maxid) {
      if ((zsxz[i] * zsxz[i] - threshold) > 1e-6 && (ld_v(i) * ld_v(i) - ld_top) < 1e-6) sn_ids.push_back(i);
    } else {
      if ((zsxz[i] * zsxz[i] - threshold) > 1e-6) sn_ids.push_back(i);
    }
  }
}
// HEIDI test (Zhu et al. 2016, Supplementary Note): covariance matrix of the
// per-SNP ratio estimates b_i = b_iy/b_ix via the first-order delta method,
// with LD between SNPs entering through _LD_heidi-scaled outer products.
void est_cov_bxy(MatrixXd& covbxy, VectorXd& _zsxz, VectorXd& _bxy, VectorXd& _seyz, VectorXd& bxz_,
                 MatrixXd& _LD_heidi) {
  long nsnp = _zsxz.size();
  if (nsnp > 1) {
    MatrixXd bxytbxy = _bxy * _bxy.transpose();
    MatrixXd zsxztzsxz = _zsxz * _zsxz.transpose();
    covbxy = _LD_heidi.array() * ((_seyz * _seyz.transpose()).array() / (bxz_ * bxz_.transpose()).array() +
                                  bxytbxy.array() / zsxztzsxz.array()) -
             bxytbxy.array() / (zsxztzsxz.array() * zsxztzsxz.array());
  }
}
// est_cov_bxy with sample-overlap correction: theta is the correlation between
// the outcome and exposure effect estimates induced by overlapping samples.
void est_cov_bxy_so(MatrixXd& covbxy, VectorXd& _byz, VectorXd& bxz_, VectorXd& _seyz, VectorXd& sexz_,
                    MatrixXd& _LD_heidi, double theta) {
  long nsnp = _byz.size();
  if (nsnp > 1) {
    VectorXd ivect = VectorXd::Ones(nsnp);
    MatrixXd bexpo = bxz_ * bxz_.transpose();
    MatrixXd seexpo = sexz_ * sexz_.transpose();
    MatrixXd boutco = _byz * _byz.transpose();
    MatrixXd seoutco = _seyz * _seyz.transpose();
    VectorXd _bxz2 = bxz_.array() * bxz_.array();
    MatrixXd cov1 = _LD_heidi.array() * (seoutco.array() / bexpo.array()) +
                    _LD_heidi.array() * seexpo.array() * boutco.array() / (bexpo.array() * bexpo.array());
    MatrixXd cov2 = -2 * theta * _LD_heidi.array() * (_seyz * sexz_.transpose()).array() *
                    (_byz * ivect.transpose()).array() / (_bxz2 * bxz_.transpose()).array();

    covbxy = cov1 + cov2;
  }
}
// HEIDI test statistic (Zhu et al. 2016, Supplementary Note): deviations
// d_i = b_i - b_top of the per-SNP ratio estimates from the top SNP, then
// T_HEIDI = d' Var(d)^-1 d ~ chi2(m-1). The tail probability of the resulting
// weighted chi-square mixture is evaluated by saddlepoint approximation
// (pchisqsum; Kuonen 1999, Biometrika 86:929-935).
double bxy_hetero3(VectorXd& _byz, VectorXd& bxz_, VectorXd& _seyz, VectorXd& sexz_, VectorXd& _zsxz,
                   MatrixXd& _LD_heidi, long* snp_num, int num_threads) {
  VectorXd _bxy;
  VectorXd _sexy;
  VectorXd dev;
  VectorXd tmp3;
  long nsnp = *snp_num;
  int maxid;
  double pdev = -1.0;
  MatrixXd covbxy(nsnp, nsnp);
  MatrixXd vdev(nsnp - 1, nsnp - 1);

  VectorXd bxz2;
  dev.resize(nsnp - 1);
  if (nsnp > 1) {
    _bxy = _byz.array() / bxz_.array();
    bxz2 = bxz_.array() * bxz_.array();
    _sexy =
        (_seyz.array() * _seyz.array() * bxz2.array() + sexz_.array() * sexz_.array() * _byz.array() * _byz.array()) /
        (bxz2.array() * bxz2.array()).sqrt();

    maxid = max_abs_id(_zsxz);

    for (int j = 0; j < maxid; j++) dev[j] = _bxy[maxid] - _bxy[j];
    for (int j = maxid + 1; j < nsnp; j++) dev[j - 1] = _bxy[maxid] - _bxy[j];

    est_cov_bxy(covbxy, _zsxz, _bxy, _seyz, bxz_, _LD_heidi);

    double tmp1 = covbxy(maxid, maxid);
    tmp3.resize(nsnp - 1);
    for (int i = 0; i < maxid; i++) tmp3[i] = covbxy(maxid, i);
    for (int i = maxid + 1; i < nsnp; i++) tmp3[i - 1] = covbxy(maxid, i);
    // vdev as tmp2
    vdev.block(0, 0, maxid, maxid) = covbxy.block(0, 0, maxid, maxid);
    vdev.block(0, maxid, maxid, nsnp - maxid - 1) = covbxy.block(0, maxid + 1, maxid, nsnp - maxid - 1);
    vdev.block(maxid, 0, nsnp - maxid - 1, maxid) = covbxy.block(maxid + 1, 0, nsnp - maxid - 1, maxid);
    vdev.block(maxid, maxid, nsnp - maxid - 1, nsnp - maxid - 1) =
        covbxy.block(maxid + 1, maxid + 1, nsnp - maxid - 1, nsnp - maxid - 1);

    // get vdev
    VectorXd v1 = VectorXd::Zero(nsnp - 1);
    v1 = v1.array() + 1.0;

    vdev = tmp1 + vdev.array() - (v1 * tmp3.transpose()).array() - (tmp3 * v1.transpose()).array();
    for (int i = 0; i < nsnp - 1; i++) vdev(i, i) += 1e-8;  // in R code

    // tmp3 as vardev
    for (int i = 0; i < maxid; i++) tmp3[i] = tmp1 + covbxy(i, i) - 2 * tmp3[i] + 1e-8;
    for (int i = maxid + 1; i < nsnp; i++) tmp3[i - 1] = tmp1 + covbxy(i, i) - 2 * tmp3[i - 1] + 1e-8;

    // dev as chisq_dev

    for (int i = 0; i < nsnp - 1; i++) dev[i] = dev[i] * dev[i] / tmp3[i];

    double sumChisq_dev = 0.0;
    for (int i = 0; i < nsnp - 1; i++) sumChisq_dev += dev[i];

    // using covbxy to store corr_dev
    covbxy.resize(nsnp - 1, nsnp - 1);
    covbxy = vdev.array() / sqrt((vdev.diagonal() * vdev.diagonal().transpose()).array());

    const gcta_linalg::ExecutionContext context{num_threads};
    const gcta_linalg::SymmetricEigenResult decomposed = gcta_linalg::symmetric_eigen(context, covbxy);
    VectorXd lambda = decomposed.eigenvalues_;

    pdev = pchisqsum(sumChisq_dev, lambda);
    *snp_num = lambda.size();

  } else *snp_num = -9;

  return (pdev);
}
float bxy_mltheter_so(VectorXd& _byz, VectorXd& bxz_, VectorXd& _seyz, VectorXd& sexz_, VectorXd& _zsxz,
                      MatrixXd& _LD_heidi, long* snp_num, double theta, int num_threads) {
  VectorXd _bxy;
  VectorXd _sexy;
  VectorXd dev;
  VectorXd tmp3;
  long nsnp = *snp_num;
  int maxid;
  float pdev = -1.0;
  MatrixXd covbxy(nsnp, nsnp);
  MatrixXd vdev(nsnp - 1, nsnp - 1);

  VectorXd bxz2;
  dev.resize(nsnp - 1);
  if (nsnp > 1) {
    _bxy = _byz.array() / bxz_.array();
    bxz2 = bxz_.array() * bxz_.array();
    _sexy =
        (_seyz.array() * _seyz.array() * bxz2.array() + sexz_.array() * sexz_.array() * _byz.array() * _byz.array()) /
        (bxz2.array() * bxz2.array()).sqrt();

    maxid = max_abs_id(_zsxz);

    for (int j = 0; j < maxid; j++) dev[j] = _bxy[maxid] - _bxy[j];
    for (int j = maxid + 1; j < nsnp; j++) dev[j - 1] = _bxy[maxid] - _bxy[j];

    est_cov_bxy_so(covbxy, _byz, bxz_, _seyz, sexz_, _LD_heidi, theta);

    double tmp1 = covbxy(maxid, maxid);
    tmp3.resize(nsnp - 1);
    for (int i = 0; i < maxid; i++) tmp3[i] = covbxy(maxid, i);
    for (int i = maxid + 1; i < nsnp; i++) tmp3[i - 1] = covbxy(maxid, i);
    // vdev as tmp2
    vdev.block(0, 0, maxid, maxid) = covbxy.block(0, 0, maxid, maxid);
    vdev.block(0, maxid, maxid, nsnp - maxid - 1) = covbxy.block(0, maxid + 1, maxid, nsnp - maxid - 1);
    vdev.block(maxid, 0, nsnp - maxid - 1, maxid) = covbxy.block(maxid + 1, 0, nsnp - maxid - 1, maxid);
    vdev.block(maxid, maxid, nsnp - maxid - 1, nsnp - maxid - 1) =
        covbxy.block(maxid + 1, maxid + 1, nsnp - maxid - 1, nsnp - maxid - 1);

    // get vdev
    VectorXd v1 = VectorXd::Zero(nsnp - 1);
    v1 = v1.array() + 1.0;

    vdev = tmp1 + vdev.array() - (v1 * tmp3.transpose()).array() - (tmp3 * v1.transpose()).array();
    for (int i = 0; i < nsnp - 1; i++) vdev(i, i) += 1e-8;  // in R code

    // tmp3 as vardev
    for (int i = 0; i < maxid; i++) tmp3[i] = tmp1 + covbxy(i, i) - 2 * tmp3[i] + 1e-8;
    for (int i = maxid + 1; i < nsnp; i++) tmp3[i - 1] = tmp1 + covbxy(i, i) - 2 * tmp3[i - 1] + 1e-8;

    // dev as chisq_dev

    for (int i = 0; i < nsnp - 1; i++) dev[i] = dev[i] * dev[i] / tmp3[i];

    double sumChisq_dev = 0.0;
    for (int i = 0; i < nsnp - 1; i++) sumChisq_dev += dev[i];

    // using covbxy to store corr_dev
    covbxy.resize(nsnp - 1, nsnp - 1);
    covbxy = vdev.array() / sqrt((vdev.diagonal() * vdev.diagonal().transpose()).array());
    covbxy.triangularView<Lower>() = covbxy.transpose();  // they make the matrix symmetrical in the Rscript

    const gcta_linalg::ExecutionContext context{num_threads};
    const gcta_linalg::SymmetricEigenResult decomposed = gcta_linalg::symmetric_eigen(context, covbxy);
    VectorXd lambda = decomposed.eigenvalues_;

    pdev = pchisqsum(sumChisq_dev, lambda);
    *snp_num = lambda.size();

  } else *snp_num = -9;

  return (pdev);
}
double heidi_test(BedData* bdata, SmrWorkspace* smrwk, long maxid, double ld_top, double threshold, int m_hetero, long& nsnp, int num_threads) {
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

  for (int j = 0; j < sn_ids.size(); j++) {
    _byz[j] = smrwk->byz_[sn_ids[j]];
    _seyz[j] = smrwk->seyz_[sn_ids[j]];
    bxz_[j] = smrwk->bxz_[sn_ids[j]];
    sexz_[j] = smrwk->sexz_[sn_ids[j]];
    _zsxz[j] = zsxz(sn_ids[j]);
    _X_heidi.col(j) = _X.col(sn_ids[j]);
  }
  _X.resize(0, 0);
  cor_calc(_LD_heidi, _X_heidi, num_threads);

  _X_heidi.resize(0, 0);

  nsnp = sn_ids.size();
  double pdev = bxy_hetero3(_byz, bxz_, _seyz, sexz_, _zsxz, _LD_heidi, &nsnp, num_threads);

  return pdev;
}
void update_snidx(SmrWorkspace* smrwk, std::vector<int>& sn_ids, int max_snp_slct, std::string forwhat) {
  if (sn_ids.size() > max_snp_slct) {
    auto cmp = [&](int a, int b) { return fabs(smrwk->zxz_[a]) > fabs(smrwk->zxz_[b]); };
    std::nth_element(sn_ids.begin(), sn_ids.begin() + max_snp_slct, sn_ids.end(), cmp);
    sn_ids.resize(max_snp_slct);
    std::sort(sn_ids.begin(), sn_ids.end(), cmp);
  }
}
void extract_smrwk(SmrWorkspace* smrwk, std::vector<int>& sn_ids, SmrWorkspace* smrwk2) {
  smrwk2->init(smrwk->cur_chr_, smrwk->cur_prbidx_, sn_ids.size());
  for (int sn_id : sn_ids) {
    smrwk2->bxz_.push_back(smrwk->bxz_[sn_id]);
    smrwk2->sexz_.push_back(smrwk->sexz_[sn_id]);
    smrwk2->freq_.push_back(smrwk->freq_[sn_id]);
    smrwk2->byz_.push_back(smrwk->byz_[sn_id]);
    smrwk2->seyz_.push_back(smrwk->seyz_[sn_id]);
    smrwk2->pyz_.push_back(smrwk->pyz_[sn_id]);
    smrwk2->zxz_.push_back(smrwk->zxz_[sn_id]);
    smrwk2->cur_id_.push_back(smrwk->cur_id_[sn_id]);
    smrwk2->bpsnp_.push_back(smrwk->bpsnp_[sn_id]);
    smrwk2->snpchrom_.push_back(smrwk->snpchrom_[sn_id]);
    smrwk2->rs_.push_back(smrwk->rs_[sn_id]);
    smrwk2->allele1_.push_back(smrwk->allele1_[sn_id]);
    smrwk2->allele2_.push_back(smrwk->allele2_[sn_id]);
  }
}
void rm_cor_sbat(const MatrixXd& R, double R_cutoff, int m, std::vector<int>& rm_ID1) {
  // Approximate maximum independent set by greedily removing the most-connected node
  // from each correlated pair.

  std::vector<std::pair<int, int>> edges;
  edges.reserve(m);

  // 1. Collect all correlated pairs
  for (int i = 1; i < m; i++) {
    for (int j = 0; j < i; j++) {
      if (std::fabs(R(i, j)) > R_cutoff) {
        edges.emplace_back(j, i);
      }
    }
  }

  if (edges.empty()) return;

  // 2. Count how many correlated pairs each index participates in
  std::unordered_map<int, int> degree;
  degree.reserve(edges.size());
  for (const auto& [a, b] : edges) {
    ++degree[a];
    ++degree[b];
  }

  // 3. For each pair, mark the higher-degree node for removal
  //    (swap so rm_ID1 always gets the more-connected index)
  std::unordered_set<int> removed;
  removed.reserve(degree.size());
  for (const auto& [a, b] : edges) {
    int to_remove = (degree[a] >= degree[b]) ? a : b;
    removed.insert(to_remove);
  }

  // 4. Produce sorted output
  rm_ID1.assign(removed.begin(), removed.end());
  std::sort(rm_ID1.begin(), rm_ID1.end());
}
void update_smrwk(SmrWorkspace* smrwk, std::vector<int>& sn_ids) {
  std::vector<double> byz, seyz, bxz, sexz, zxz, freq, pyz;
  std::vector<std::uint32_t> curId;
  std::vector<int> bpsnp, snpchrom;
  std::vector<std::string> rs, allele1, allele2;

  byz.resize(sn_ids.size());
  seyz.resize(sn_ids.size());
  bxz.resize(sn_ids.size());
  sexz.resize(sn_ids.size());
  zxz.resize(sn_ids.size());
  freq.resize(sn_ids.size());
  pyz.resize(sn_ids.size());
  curId.resize(sn_ids.size());
  bpsnp.resize(sn_ids.size());
  snpchrom.resize(sn_ids.size());
  rs.resize(sn_ids.size());
  allele1.resize(sn_ids.size());
  allele2.resize(sn_ids.size());

  for (size_t j = 0; j < sn_ids.size(); j++) {
    byz[j] = smrwk->byz_[sn_ids[j]];
    seyz[j] = smrwk->seyz_[sn_ids[j]];
    bxz[j] = smrwk->bxz_[sn_ids[j]];
    sexz[j] = smrwk->sexz_[sn_ids[j]];
    zxz[j] = smrwk->zxz_[sn_ids[j]];
    freq[j] = smrwk->freq_[sn_ids[j]];
    pyz[j] = smrwk->pyz_[sn_ids[j]];
    curId[j] = smrwk->cur_id_[sn_ids[j]];
    bpsnp[j] = smrwk->bpsnp_[sn_ids[j]];
    snpchrom[j] = smrwk->snpchrom_[sn_ids[j]];
    rs[j] = smrwk->rs_[sn_ids[j]];
    allele1[j] = smrwk->allele1_[sn_ids[j]];
    allele2[j] = smrwk->allele2_[sn_ids[j]];
  }
  smrwk->bxz_.swap(bxz);
  smrwk->sexz_.swap(sexz);
  smrwk->freq_.swap(freq);
  smrwk->byz_.swap(byz);
  smrwk->seyz_.swap(seyz);
  smrwk->pyz_.swap(pyz);
  smrwk->zxz_.swap(zxz);
  smrwk->cur_id_.swap(curId);
  smrwk->bpsnp_.swap(bpsnp);
  smrwk->snpchrom_.swap(snpchrom);
  smrwk->rs_.swap(rs);
  smrwk->allele1_.swap(allele1);
  smrwk->allele2_.swap(allele2);
}
void update_smrwk_x(SmrWorkspace* smrwk, std::vector<int>& sn_ids, MatrixXd& X) {
  std::vector<double> byz, seyz, bxz, sexz, zxz, freq, pyz;
  std::vector<std::uint32_t> curId;
  std::vector<int> bpsnp, snpchrom;
  std::vector<std::string> rs, allele1, allele2;
  MatrixXd _X;
  byz.resize(sn_ids.size());
  seyz.resize(sn_ids.size());
  bxz.resize(sn_ids.size());
  sexz.resize(sn_ids.size());
  zxz.resize(sn_ids.size());
  freq.resize(sn_ids.size());
  pyz.resize(sn_ids.size());
  curId.resize(sn_ids.size());
  bpsnp.resize(sn_ids.size());
  snpchrom.resize(sn_ids.size());
  rs.resize(sn_ids.size());
  allele1.resize(sn_ids.size());
  allele2.resize(sn_ids.size());
  _X.resize(X.rows(), sn_ids.size());

  for (size_t j = 0; j < sn_ids.size(); j++) {
    byz[j] = smrwk->byz_[sn_ids[j]];
    seyz[j] = smrwk->seyz_[sn_ids[j]];
    bxz[j] = smrwk->bxz_[sn_ids[j]];
    sexz[j] = smrwk->sexz_[sn_ids[j]];
    zxz[j] = smrwk->zxz_[sn_ids[j]];
    freq[j] = smrwk->freq_[sn_ids[j]];
    pyz[j] = smrwk->pyz_[sn_ids[j]];
    curId[j] = smrwk->cur_id_[sn_ids[j]];
    bpsnp[j] = smrwk->bpsnp_[sn_ids[j]];
    snpchrom[j] = smrwk->snpchrom_[sn_ids[j]];
    rs[j] = smrwk->rs_[sn_ids[j]];
    allele1[j] = smrwk->allele1_[sn_ids[j]];
    allele2[j] = smrwk->allele2_[sn_ids[j]];
    _X.col(j) = X.col(sn_ids[j]);
  }
  smrwk->bxz_.swap(bxz);
  smrwk->sexz_.swap(sexz);
  smrwk->freq_.swap(freq);
  smrwk->byz_.swap(byz);
  smrwk->seyz_.swap(seyz);
  smrwk->pyz_.swap(pyz);
  smrwk->zxz_.swap(zxz);
  smrwk->cur_id_.swap(curId);
  smrwk->bpsnp_.swap(bpsnp);
  smrwk->snpchrom_.swap(snpchrom);
  smrwk->rs_.swap(rs);
  smrwk->allele1_.swap(allele1);
  smrwk->allele2_.swap(allele2);
  X.swap(_X);
}
// New HEIDI procedure (default, --heidi-mtd 1): select SNPs by eQTL threshold,
// prune by LD against the top SNP (ld_top / ld_min), and test heterogeneity on
// the remaining top-m SNPs (Zhu et al. 2016; SMR documentation).
double heidi_test_new(BedData* bdata, SmrWorkspace* smrwk, double ldr2_top, double threshold, int m_hetero, long& nsnp,
                      double ld_min, int opt_hetero, bool sampleoverlap, double theta, int num_threads, int max_num_ld) {
  // the new method would calcualte maxid after each filtering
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
  update_snidx(smrwk, sn_ids, max_num_ld, "LD pruning");

  SmrWorkspace smrwk_heidi;
  extract_smrwk(smrwk, sn_ids, &smrwk_heidi);
  long maxid_heidi = max_abs_id(smrwk_heidi.zxz_);

  make_x_mat(bdata, smrwk_heidi.cur_id_, _X);
  spdlog::debug("Removing SNPs with LD r-squared between top-SNP {:<11} > {} or < {}...",
                smrwk_heidi.rs_[maxid_heidi].c_str(), ldr2_top, ld_min);
  ld_calc_o2m(ld_v, maxid_heidi, _X);

  if (fabs(ldr2_top - 1) > 1e-6 || ld_min > 0) {
    sn_ids.clear();
    for (int i = 0; i < smrwk_heidi.zxz_.size(); i++) {
      if (i != maxid_heidi) {
        double ldr2tmp = ld_v(i) * ld_v(i);
        if ((ldr2tmp < ldr2_top) && (ldr2tmp > ld_min)) sn_ids.push_back(i);
      } else {
        sn_ids.push_back(i);
      }
    }
  }
  spdlog::debug("{:3d} SNPs are removed and {:3d} SNPs are retained.", smrwk_heidi.zxz_.size() - sn_ids.size(),
                sn_ids.size());
  if (sn_ids.size() < m_hetero) {
    return -9;
  }

  update_smrwk_x(&smrwk_heidi, sn_ids, _X);
  maxid_heidi = max_abs_id(smrwk_heidi.zxz_);

  int m = static_cast<int>(smrwk_heidi.bxz_.size());
  std::vector<int> rm_ID1;
  MatrixXd C;
  cor_calc(C, _X, num_threads);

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
  if (sn_ids.size() < static_cast<size_t>(C.rows())) {  // Build new matrix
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

  for (int j = 0; j < sn_ids.size(); j++) {
    _byz[j] = smrwk_heidi.byz_[sn_ids[j]];
    _seyz[j] = smrwk_heidi.seyz_[sn_ids[j]];
    bxz_[j] = smrwk_heidi.bxz_[sn_ids[j]];
    sexz_[j] = smrwk_heidi.sexz_[sn_ids[j]];
    _zsxz[j] = smrwk_heidi.zxz_[sn_ids[j]];
  }
  nsnp = sn_ids.size();
  double pdev = -9;
  if (sampleoverlap) pdev = bxy_mltheter_so(_byz, bxz_, _seyz, sexz_, _zsxz, C, &nsnp, theta, num_threads);
  else pdev = bxy_hetero3(_byz, bxz_, _seyz, sexz_, _zsxz, C, &nsnp, num_threads);

  return pdev;
}
double heidi_test_ref_new(BedData* bdata, SmrWorkspace* smrwk, double ldr2_top, double threshold, int m_hetero, long& nsnp,
                          int refid, double ld_min, int opt_hetero, bool sampleoverlap, double theta, int num_threads, int max_num_ld) {
  // refid is the id in smrwk for the target eQTL
  VectorXd ld_v;
  MatrixXd _X;
  std::vector<int> sn_ids;
  std::string refrs = smrwk->rs_[refid];
  double pthres = pchisq(threshold, 1);
  for (int i = 0; i < smrwk->zxz_.size(); i++) {
    if (i == refid || smrwk->zxz_[i] * smrwk->zxz_[i] - threshold > 1e-6) sn_ids.push_back(i);
  }
  if (sn_ids.size() < m_hetero) {
    return -9;
  }
  update_snidx(smrwk, sn_ids, max_num_ld, "LD pruning");

  if (std::find(sn_ids.begin(), sn_ids.end(), refid) == sn_ids.end()) sn_ids.push_back(refid);
  SmrWorkspace smrwk_heidi;
  extract_smrwk(smrwk, sn_ids, &smrwk_heidi);
  long refid_heidi = std::find(smrwk_heidi.rs_.begin(), smrwk_heidi.rs_.end(), refrs) - smrwk_heidi.rs_.begin();

  make_x_mat(bdata, smrwk_heidi.cur_id_, _X);
  ld_calc_o2m(ld_v, refid_heidi, _X);

  if (fabs(ldr2_top - 1) > 1e-6 || ld_min > 0) {
    sn_ids.clear();
    for (int i = 0; i < smrwk_heidi.zxz_.size(); i++) {
      if (i != refid_heidi) {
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
  refid_heidi = std::find(smrwk_heidi.rs_.begin(), smrwk_heidi.rs_.end(), refrs) - smrwk_heidi.rs_.begin();
  int m = static_cast<int>(smrwk_heidi.bxz_.size());
  std::vector<int> rm_ID1;
  MatrixXd C;
  cor_calc(C, _X, num_threads);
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
  if (std::find(sn_ids.begin(), sn_ids.end(), refid_heidi) == sn_ids.end()) {
    sn_ids[sn_ids.size() - 1] = static_cast<int>(refid_heidi);  // in case of target SNP is not in top 20
  }
  if (sn_ids.size() < static_cast<size_t>(C.rows())) {  // Build new matrix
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

  for (int j = 0; j < sn_ids.size(); j++) {
    _byz[j] = smrwk_heidi.byz_[sn_ids[j]];
    _seyz[j] = smrwk_heidi.seyz_[sn_ids[j]];
    bxz_[j] = smrwk_heidi.bxz_[sn_ids[j]];
    sexz_[j] = smrwk_heidi.sexz_[sn_ids[j]];
    _zsxz[j] = smrwk_heidi.zxz_[sn_ids[j]];
  }

  nsnp = sn_ids.size();
  double pdev = -9;
  if (sampleoverlap) pdev = bxy_mltheter_so(_byz, bxz_, _seyz, sexz_, _zsxz, C, &nsnp, theta, num_threads);
  else pdev = bxy_hetero3(_byz, bxz_, _seyz, sexz_, _zsxz, C, &nsnp, num_threads);

  return pdev;
}
double heidi_test_ref_new(LdData* ldinfo, FILE* ldfptr, SmrWorkspace* smrwk, double ldr2_top, double threshold, int m_hetero,
                          long& nsnp, int refid, double ld_min, int opt_hetero, bool sampleoverlap, double theta, int num_threads, int max_num_ld) {
  std::vector<int> sn_ids;
  std::string refrs = smrwk->rs_[refid];

  double pthres = pchisq(threshold, 1);
  for (int i = 0; i < smrwk->zxz_.size(); i++) {
    if (i == refid || smrwk->zxz_[i] * smrwk->zxz_[i] - threshold > 1e-6) sn_ids.push_back(i);
  }
  if (sn_ids.size() < m_hetero) {
    return -9;
  }
  update_snidx(smrwk, sn_ids, max_num_ld, "LD pruning");
  if (std::find(sn_ids.begin(), sn_ids.end(), refid) == sn_ids.end()) sn_ids.push_back(refid);

  SmrWorkspace smrwk_heidi;
  extract_smrwk(smrwk, sn_ids, &smrwk_heidi);
  long refid_heidi = std::find(smrwk_heidi.rs_.begin(), smrwk_heidi.rs_.end(), refrs) - smrwk_heidi.rs_.begin();

  fseek(ldfptr, 0L, SEEK_SET);
  int indicator = readint(ldfptr);
  std::vector<float> ld;
  fetch_ld_by_id(ldinfo, ldfptr, smrwk_heidi.cur_id_, static_cast<int>(refid_heidi), ld);
  if (fabs(ldr2_top - 1) > 1e-6 || ld_min > 0) {
    sn_ids.clear();
    for (int i = 0; i < smrwk_heidi.zxz_.size(); i++) {
      if (i != refid_heidi) {
        double ldtmp = ld[i];
        if (!indicator) ldtmp *= ldtmp;
        if ((ldtmp - ldr2_top) < 1e-6 && (ldtmp > ld_min)) sn_ids.push_back(i);
      } else {
        sn_ids.push_back(i);
      }
    }
  }
  if (sn_ids.size() < m_hetero) {
    return -9;
  }

  update_smrwk(&smrwk_heidi, sn_ids);
  refid_heidi = std::find(smrwk_heidi.rs_.begin(), smrwk_heidi.rs_.end(), refrs) - smrwk_heidi.rs_.begin();

  int m = static_cast<int>(smrwk_heidi.bxz_.size());
  std::vector<int> rm_ID1;
  MatrixXd C;
  cor_calc(C, ldinfo, ldfptr, smrwk_heidi.cur_id_, indicator);
  double ld_top = sqrt(ldr2_top);
  if (ld_top < 1) rm_cor_sbat(C, ld_top, m, rm_ID1);
  if (m - rm_ID1.size() < m_hetero) return -9;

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
  if (std::find(sn_ids.begin(), sn_ids.end(), refid_heidi) == sn_ids.end()) {
    sn_ids[sn_ids.size() - 1] = static_cast<int>(refid_heidi);  // in case that target SNP is not in top 20
  }
  if (sn_ids.size() < static_cast<size_t>(C.rows())) {  // Build new matrix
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

  for (int j = 0; j < sn_ids.size(); j++) {
    _byz[j] = smrwk_heidi.byz_[sn_ids[j]];
    _seyz[j] = smrwk_heidi.seyz_[sn_ids[j]];
    bxz_[j] = smrwk_heidi.bxz_[sn_ids[j]];
    sexz_[j] = smrwk_heidi.sexz_[sn_ids[j]];
    _zsxz[j] = smrwk_heidi.zxz_[sn_ids[j]];
  }
  nsnp = sn_ids.size();
  double pdev = -9;
  if (sampleoverlap) pdev = bxy_mltheter_so(_byz, bxz_, _seyz, sexz_, _zsxz, C, &nsnp, theta, num_threads);
  else pdev = bxy_hetero3(_byz, bxz_, _seyz, sexz_, _zsxz, C, &nsnp, num_threads);
  return pdev;
}
double heidi_test_new(LdData* ldinfo, FILE* ldfptr, SmrWorkspace* smrwk, double ldr2_top, double threshold, int m_hetero,
                      long& nsnp, double ld_min, int opt_hetero, bool sampleoverlap, double theta, int num_threads, int max_num_ld) {
  std::vector<int> sn_ids;
  double pthres = pchisq(threshold, 1);
  for (int i = 0; i < smrwk->zxz_.size(); i++) {
    if (smrwk->zxz_[i] * smrwk->zxz_[i] - threshold > 1e-6) sn_ids.push_back(i);
  }
  if (sn_ids.size() < m_hetero) {
    return -9;
  }
  update_snidx(smrwk, sn_ids, max_num_ld, "LD pruning");

  SmrWorkspace smrwk_heidi;
  extract_smrwk(smrwk, sn_ids, &smrwk_heidi);
  long maxid_heidi = max_abs_id(smrwk_heidi.zxz_);

  fseek(ldfptr, 0L, SEEK_SET);
  int indicator = readint(ldfptr);
  std::vector<float> ld;
  fetch_ld_by_id(ldinfo, ldfptr, smrwk_heidi.cur_id_, static_cast<int>(maxid_heidi), ld);

  if (fabs(ldr2_top - 1) > 1e-6 || ld_min > 0) {
    sn_ids.clear();
    for (int i = 0; i < smrwk_heidi.zxz_.size(); i++) {
      if (i != maxid_heidi) {
        double ldtmp = ld[i];
        if (!indicator) ldtmp *= ldtmp;
        if ((ldtmp - ldr2_top) < 1e-6 && (ldtmp > ld_min)) sn_ids.push_back(i);
      } else {
        sn_ids.push_back(i);
      }
    }
  }
  if (sn_ids.size() < m_hetero) {
    return -9;
  }

  update_smrwk(&smrwk_heidi, sn_ids);
  maxid_heidi = max_abs_id(smrwk_heidi.zxz_);

  int m = static_cast<int>(smrwk_heidi.bxz_.size());
  std::vector<int> rm_ID1;
  MatrixXd C;
  cor_calc(C, ldinfo, ldfptr, smrwk_heidi.cur_id_, indicator);

  double ld_top = sqrt(ldr2_top);
  if (ld_top < 1) rm_cor_sbat(C, ld_top, m, rm_ID1);
  if (m - rm_ID1.size() < m_hetero) return -9;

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
  if (sn_ids.size() < static_cast<size_t>(C.rows())) {  // Build new matrix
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

  for (int j = 0; j < sn_ids.size(); j++) {
    _byz[j] = smrwk_heidi.byz_[sn_ids[j]];
    _seyz[j] = smrwk_heidi.seyz_[sn_ids[j]];
    bxz_[j] = smrwk_heidi.bxz_[sn_ids[j]];
    sexz_[j] = smrwk_heidi.sexz_[sn_ids[j]];
    _zsxz[j] = smrwk_heidi.zxz_[sn_ids[j]];
  }
  nsnp = sn_ids.size();
  double pdev = -9;
  if (sampleoverlap) pdev = bxy_mltheter_so(_byz, bxz_, _seyz, sexz_, _zsxz, C, &nsnp, theta, num_threads);
  else pdev = bxy_hetero3(_byz, bxz_, _seyz, sexz_, _zsxz, C, &nsnp, num_threads);
  return pdev;
}

}  // namespace smr
