// Single-SNP SMR, trans-SMR, and HEIDI statistical analysis and workflows.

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

#include "CommFunc.hpp"
#include "SMR_data.hpp"
#include "StatFunc.hpp"
#include "StrFunc.hpp"
#include "error_codes.hpp"
#include "linalg/DenseSolvers.h"
#include "linalg/ExecutionContext.hpp"
#include "linalg/Syrk.h"

using namespace CommFunc;
using namespace StatFunc;
using namespace StrFunc;

extern int MAX_NUM_LD;

namespace SMRDATA {

void progress_print(float progress);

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
void est_cov_bxy(MatrixXd& covbxy, VectorXd& _zsxz, VectorXd& _bxy, VectorXd& _seyz, VectorXd& _bxz,
                 MatrixXd& _LD_heidi) {
  long nsnp = _zsxz.size();
  if (nsnp > 1) {
    MatrixXd bxytbxy = _bxy * _bxy.transpose();
    MatrixXd zsxztzsxz = _zsxz * _zsxz.transpose();
    covbxy = _LD_heidi.array() * ((_seyz * _seyz.transpose()).array() / (_bxz * _bxz.transpose()).array() +
                                  bxytbxy.array() / zsxztzsxz.array()) -
             bxytbxy.array() / (zsxztzsxz.array() * zsxztzsxz.array());
  }
}

// est_cov_bxy with sample-overlap correction: theta is the correlation between
// the outcome and exposure effect estimates induced by overlapping samples.
void est_cov_bxy_so(MatrixXd& covbxy, VectorXd& _byz, VectorXd& _bxz, VectorXd& _seyz, VectorXd& _sexz,
                    MatrixXd& _LD_heidi, double theta) {
  long nsnp = _byz.size();
  if (nsnp > 1) {
    VectorXd ivect = VectorXd::Ones(nsnp);
    MatrixXd bexpo = _bxz * _bxz.transpose();
    MatrixXd seexpo = _sexz * _sexz.transpose();
    MatrixXd boutco = _byz * _byz.transpose();
    MatrixXd seoutco = _seyz * _seyz.transpose();
    VectorXd _bxz2 = _bxz.array() * _bxz.array();
    MatrixXd cov1 = _LD_heidi.array() * (seoutco.array() / bexpo.array()) +
                    _LD_heidi.array() * seexpo.array() * boutco.array() / (bexpo.array() * bexpo.array());
    MatrixXd cov2 = -2 * theta * _LD_heidi.array() * (_seyz * _sexz.transpose()).array() *
                    (_byz * ivect.transpose()).array() / (_bxz2 * _bxz.transpose()).array();

    covbxy = cov1 + cov2;
  }
}

// HEIDI test statistic (Zhu et al. 2016, Supplementary Note): deviations
// d_i = b_i - b_top of the per-SNP ratio estimates from the top SNP, then
// T_HEIDI = d' Var(d)^-1 d ~ chi2(m-1). The tail probability of the resulting
// weighted chi-square mixture is evaluated by saddlepoint approximation
// (pchisqsum; Kuonen 1999, Biometrika 86:929-935).
double bxy_hetero3(VectorXd& _byz, VectorXd& _bxz, VectorXd& _seyz, VectorXd& _sexz, VectorXd& _zsxz,
                   MatrixXd& _LD_heidi, long* snp_num) {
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
    _bxy = _byz.array() / _bxz.array();
    bxz2 = _bxz.array() * _bxz.array();
    _sexy =
        (_seyz.array() * _seyz.array() * bxz2.array() + _sexz.array() * _sexz.array() * _byz.array() * _byz.array()) /
        (bxz2.array() * bxz2.array()).sqrt();

    maxid = max_abs_id(_zsxz);

    for (int j = 0; j < maxid; j++) dev[j] = _bxy[maxid] - _bxy[j];
    for (int j = maxid + 1; j < nsnp; j++) dev[j - 1] = _bxy[maxid] - _bxy[j];

    est_cov_bxy(covbxy, _zsxz, _bxy, _seyz, _bxz, _LD_heidi);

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

    const gcta_linalg::ExecutionContext context{thread_num};
    const gcta_linalg::SymmetricEigenResult decomposed = gcta_linalg::symmetric_eigen(context, covbxy);
    VectorXd lambda = decomposed.eigenvalues_;

    pdev = pchisqsum(sumChisq_dev, lambda);
    *snp_num = lambda.size();

  } else *snp_num = -9;

  return (pdev);
}

float bxy_mltheter_so(VectorXd& _byz, VectorXd& _bxz, VectorXd& _seyz, VectorXd& _sexz, VectorXd& _zsxz,
                      MatrixXd& _LD_heidi, long* snp_num, double theta) {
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
    _bxy = _byz.array() / _bxz.array();
    bxz2 = _bxz.array() * _bxz.array();
    _sexy =
        (_seyz.array() * _seyz.array() * bxz2.array() + _sexz.array() * _sexz.array() * _byz.array() * _byz.array()) /
        (bxz2.array() * bxz2.array()).sqrt();

    maxid = max_abs_id(_zsxz);

    for (int j = 0; j < maxid; j++) dev[j] = _bxy[maxid] - _bxy[j];
    for (int j = maxid + 1; j < nsnp; j++) dev[j - 1] = _bxy[maxid] - _bxy[j];

    est_cov_bxy_so(covbxy, _byz, _bxz, _seyz, _sexz, _LD_heidi, theta);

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

    const gcta_linalg::ExecutionContext context{thread_num};
    const gcta_linalg::SymmetricEigenResult decomposed = gcta_linalg::symmetric_eigen(context, covbxy);
    VectorXd lambda = decomposed.eigenvalues_;

    pdev = pchisqsum(sumChisq_dev, lambda);
    *snp_num = lambda.size();

  } else *snp_num = -9;

  return (pdev);
}


void make_XMat(bInfo* bdata, std::vector<std::uint32_t>& snpids, MatrixXd& X, bool minus_2p) {
  // Eigen is column-major by default. here row of X is individual, column of X is SNP.
  const std::size_t snp_size = snpids.size();
  const std::size_t keep_size = bdata->_keep.size();
  X.resize(keep_size, snp_size);
  const bool use_packed = bdata->has_packed_bed();
  #pragma omp parallel for
  for (std::size_t i = 0; i < snp_size; ++i) {
    const int snp_idx = bdata->_include[snpids[i]];
    const bool flip = (bdata->_allele1[snp_idx] != bdata->_ref_A[snp_idx]);
    const double mu = bdata->_mu[snp_idx];
    double* col_out = X.col(static_cast<Eigen::Index>(i)).data();
    if (use_packed) {
      const std::uint8_t* packed =
          bdata->_packed_bed.data() + static_cast<std::size_t>(snp_idx) * bdata->_packed_bytes_per_snp;
      const double sub = minus_2p ? mu : 0.0;
      const double lut[4] = {
          (flip ? 0.0 : 2.0) - sub,
          mu - sub,
          1.0 - sub,
          (flip ? 2.0 : 0.0) - sub,
      };
      for (std::size_t j = 0; j < keep_size; ++j) {
        const int indi_idx = bdata->_keep[j];
        const unsigned int code = (packed[indi_idx >> 2] >> (2 * (indi_idx & 3))) & 0x3U;
        col_out[j] = lut[code];
      }
    } else {
      const auto& snp_row1 = bdata->_snp_1[snp_idx];
      const auto& snp_row2 = bdata->_snp_2[snp_idx];
      for (std::size_t j = 0; j < keep_size; ++j) {
        const int indi_idx = bdata->_keep[j];
        const auto snp1 = snp_row1[indi_idx];
        const auto snp2 = snp_row2[indi_idx];
        double val = mu;
        if (!snp1 || snp2) {
          val = flip ? (2.0 - (snp1 + snp2)) : static_cast<double>(snp1 + snp2);
        }
        if (minus_2p) val -= mu;
        col_out[j] = val;
      }
    }
  }
}
void cor_calc(MatrixXd& LD, ldInfo* ldinfo, FILE* ldfprt, const std::vector<std::uint32_t>& curId, int indicator) {
  LD.resize(curId.size(), curId.size());
  const std::uint64_t valSTART =
      RESERVEDUNITS * sizeof(int) + sizeof(std::uint64_t) + (ldinfo->_snpNum + 1) * sizeof(std::uint64_t);
  const bool use_mmap = ldinfo->_bld_mapped.valid();
  const std::size_t mapped_size = use_mmap ? ldinfo->_bld_mapped.size() : 0;

  for (std::size_t i = 0; i < curId.size(); ++i) {
    LD(i, i) = 1;
    const int id1 = ldinfo->_esi_include[curId[i]];

    for (std::size_t j = i + 1; j < curId.size(); ++j) {
      const int id2 = ldinfo->_esi_include[curId[j]];
      const std::uint64_t elem_offset = (id1 > id2)
                                            ? (ldinfo->_cols[id2] + static_cast<std::uint64_t>(id1 - id2 - 1))
                                            : (ldinfo->_cols[id1] + static_cast<std::uint64_t>(id2 - id1 - 1));
      const std::uint64_t byte_offset = elem_offset * sizeof(float) + valSTART;
      float raw_ld = 0.0f;
      if (use_mmap && elem_offset <= (mapped_size - valSTART) / sizeof(float) &&
          byte_offset + sizeof(float) <= mapped_size) {
        raw_ld = ldinfo->_bld_mapped.read_from<float>(static_cast<std::size_t>(byte_offset));
      } else {
        if (fseek(ldfprt, static_cast<long>(byte_offset), SEEK_SET) != 0) {
          printf("ERROR: File seek failed!\n");
          exit(EXIT_FAILURE);
        }
        raw_ld = readfloat(ldfprt);
      }
      double ld_val = indicator ? sqrt(raw_ld) : static_cast<double>(raw_ld);
      if (ldinfo->_esi_gd[id1] != ldinfo->_esi_gd[id2]) {
        ld_val = -ld_val;
      }
      LD(i, j) = LD(j, i) = ld_val;
    }
  }
}

void cor_calc(MatrixXd& LD, MatrixXd& X) {
  const Eigen::Index n = X.rows();
  const Eigen::Index p = X.cols();

  // 1. Column sums and squared sums in a single pass over X
  VectorXd sum = VectorXd::Zero(p);
  VectorXd sum_sq = VectorXd::Zero(p);

  #pragma omp parallel for
  for (Eigen::Index j = 0; j < p; j++) {
    double s = 0.0, sq = 0.0;
    for (Eigen::Index i = 0; i < n; i++) {
      const double v = X(i, j);
      s += v;
      sq += v * v;
    }
    sum(j) = s;
    sum_sq(j) = sq;
  }

  // 2. Compute scatter matrix via gcta::linalg::syrk_lower on the transposed
  // genotype view (half the flops of a full GEMM: X^T * X).
  LD.resize(p, p);
  LD.setZero();
  const MatrixXd x_transposed = X.transpose();
  const gcta_linalg::ExecutionContext context{thread_num};
  gcta_linalg::syrk_lower<double>(context, gcta_linalg::ConstMatrixView<double>(x_transposed),
                                  gcta_linalg::MatrixView<double>(LD));

  // 3. Compute n^2 * covariance on the lower triangle only: n*X'X - sum*sum'
  LD.triangularView<Eigen::Lower>() *= n;
  LD.selfadjointView<Eigen::Lower>().rankUpdate(sum, -1.0);
  LD.triangularView<Eigen::Upper>() = LD.triangularView<Eigen::Lower>().transpose();

  // 4. Compute n*std_dev (denominator factors)
  VectorXd scale = (n * sum_sq.array() - sum.array().square()).sqrt();

  // Handle zero variance to avoid NaN
  scale = scale.cwiseMax(Eigen::NumTraits<double>::epsilon());

  // 5. Scale to correlation using reciprocal multiplication (avoid division & temporary matrix)
  // Instead of: LD ./ (scale * scale') which creates a p×p temporary
  scale = scale.cwiseInverse();
  LD.array().colwise() *= scale.array();
  LD.array().rowwise() *= scale.transpose().array();
}


void init_smr_wk(SMRWK* smrwk) {
  smrwk->bxz.clear(), smrwk->sexz.clear(), smrwk->curId.clear(), smrwk->rs.clear(), smrwk->snpchrom.clear(),
      smrwk->byz.clear();
  smrwk->seyz.clear(), smrwk->pyz.clear(), smrwk->bpsnp.clear(), smrwk->allele1.clear(), smrwk->allele2.clear(),
      smrwk->freq.clear(), smrwk->zxz.clear();
}
static std::pair<int, int> dense_snp_window(const eqtlInfo* esdata, int chromosome, std::int64_t lower_bp,
                                             std::int64_t upper_bp) {
  const int count = static_cast<int>(esdata->_esi_chr.size());
  if (!esdata->_esi_position_sorted) return {0, count};

  int left = 0;
  int right = count;
  while (left < right) {
    const int mid = left + (right - left) / 2;
    if (esdata->_esi_chr[mid] < chromosome) left = mid + 1;
    else right = mid;
  }
  const int chr_begin = left;
  right = count;
  while (left < right) {
    const int mid = left + (right - left) / 2;
    if (esdata->_esi_chr[mid] <= chromosome) left = mid + 1;
    else right = mid;
  }
  const int chr_end = left;

  left = chr_begin;
  right = chr_end;
  while (left < right) {
    const int mid = left + (right - left) / 2;
    if (esdata->_esi_bp[mid] < lower_bp) left = mid + 1;
    else right = mid;
  }
  const int begin = left;
  right = chr_end;
  while (left < right) {
    const int mid = left + (right - left) / 2;
    if (esdata->_esi_bp[mid] <= upper_bp) left = mid + 1;
    else right = mid;
  }
  return {begin, left};
}

long fill_smr_wk(bInfo* bdata, gwasData* gdata, eqtlInfo* esdata, SMRWK* smrwk, const char* refSNP, int lowerbp,
                 int upperbp, bool heidioffFlag) {
  int i = smrwk->cur_prbidx;
  long maxid = -9;
  if (esdata->_rowid.empty()) {
    const auto window = esdata->_epi_chr[i] == smrwk->cur_chr
                            ? dense_snp_window(esdata, smrwk->cur_chr, lowerbp, upperbp)
                            : std::pair<int, int>{0, 0};
    for (int j = window.first; j < window.second;
         ++j)  // bdata._include.size() == esdata._esi_include.size() == gdata._include.size()
    {
      if (fabs(esdata->_sexz[i][j] + 9) > 1e-6) {
        int snpbp = esdata->_esi_bp[j];
        int snpchr = esdata->_esi_chr[j];
        if (snpchr == esdata->_epi_chr[i] && snpchr == smrwk->cur_chr && snpbp >= lowerbp && snpbp <= upperbp) {
          smrwk->bxz.push_back(esdata->_bxz[i][j]);
          smrwk->sexz.push_back(esdata->_sexz[i][j]);
          smrwk->zxz.push_back(esdata->_bxz[i][j] / esdata->_sexz[i][j]);
          smrwk->byz.push_back(gdata->byz[j]);
          smrwk->seyz.push_back(gdata->seyz[j]);
          smrwk->pyz.push_back(gdata->pvalue[j]);
          smrwk->curId.push_back(j);
          smrwk->rs.push_back(esdata->_esi_rs[j]);
          smrwk->snpchrom.push_back(esdata->_esi_chr[j]);
          smrwk->allele1.push_back(esdata->_esi_allele1[j]);
          smrwk->allele2.push_back(esdata->_esi_allele2[j]);
          if (refSNP != nullptr && esdata->_esi_rs[j] == std::string(refSNP)) maxid = (smrwk->rs.size() - 1);
          smrwk->bpsnp.push_back(esdata->_esi_bp[j]);
          if (!heidioffFlag)
            smrwk->freq.push_back(bdata->_mu[bdata->_include[j]] /
                                  2);  // for bdata, _include should be used with j, for others, fine.
          else smrwk->freq.push_back(esdata->_esi_freq[j]);
        }
      }
    }

  } else {
    std::uint64_t beta_start = esdata->_cols[i << 1];
    std::uint64_t se_start = esdata->_cols[1 + (i << 1)];
    std::uint64_t numsnps = se_start - beta_start;
    for (int j = 0; j < numsnps; j++) {
      int ge_rowid = esdata->_rowid[beta_start + j];
      int snpbp = esdata->_esi_bp[ge_rowid];
      int snpchr = esdata->_esi_chr[ge_rowid];

      if (snpchr == esdata->_epi_chr[i] && snpchr == smrwk->cur_chr && snpbp >= lowerbp && snpbp <= upperbp) {
        smrwk->bxz.push_back(esdata->_val[beta_start + j]);
        smrwk->sexz.push_back(esdata->_val[se_start + j]);
        smrwk->zxz.push_back(esdata->_val[beta_start + j] / esdata->_val[se_start + j]);
        smrwk->byz.push_back(gdata->byz[ge_rowid]);
        smrwk->seyz.push_back(gdata->seyz[ge_rowid]);
        smrwk->pyz.push_back(gdata->pvalue[ge_rowid]);
        smrwk->curId.push_back(ge_rowid);
        smrwk->rs.push_back(esdata->_esi_rs[ge_rowid]);
        smrwk->snpchrom.push_back(esdata->_esi_chr[ge_rowid]);
        smrwk->allele1.push_back(esdata->_esi_allele1[ge_rowid]);
        smrwk->allele2.push_back(esdata->_esi_allele2[ge_rowid]);
        if (refSNP != nullptr && esdata->_esi_rs[ge_rowid] == std::string(refSNP)) maxid = (smrwk->rs.size() - 1);
        smrwk->bpsnp.push_back(esdata->_esi_bp[ge_rowid]);
        if (!heidioffFlag) smrwk->freq.push_back(bdata->_mu[bdata->_include[ge_rowid]] / 2);
        else smrwk->freq.push_back(esdata->_esi_freq[ge_rowid]);
      }
    }
  }
  return maxid;
}
long fill_smr_wk(bInfo* bdata, gwasData* gdata, eqtlInfo* esdata, SMRWK* smrwk, const char* refSNP, int cis_itvl,
                 bool heidioffFlag) {
  int i = smrwk->cur_prbidx;
  long maxid = -9;
  if (esdata->_rowid.empty()) {
    const auto window = dense_snp_window(esdata, esdata->_epi_chr[i],
                                         static_cast<std::int64_t>(esdata->_epi_bp[i]) - cis_itvl,
                                         static_cast<std::int64_t>(esdata->_epi_bp[i]) + cis_itvl);
    for (int j = window.first; j < window.second;
         ++j)  // bdata._include.size() == esdata._esi_include.size() == gdata._include.size()
    {
      if (fabs(esdata->_sexz[i][j] + 9) > 1e-6) {
        int snpbp = esdata->_esi_bp[j];
        int snpchr = esdata->_esi_chr[j];
        if (snpchr == esdata->_epi_chr[i] && abs(esdata->_epi_bp[i] - snpbp) <= cis_itvl && gdata->seyz[j] + 9 > 1e-6) {
          if (esdata->_epi_start.size() > 0 && esdata->_epi_end.size() > 0)  // technical eQTLs should be removed
          {
            if (esdata->_epi_end[i] == -9 || snpbp < esdata->_epi_start[i] || snpbp > esdata->_epi_end[i]) {
              smrwk->bxz.push_back(static_cast<double>(esdata->_bxz[i][j]));
              smrwk->sexz.push_back(static_cast<double>(esdata->_sexz[i][j]));
              smrwk->zxz.push_back(static_cast<double>(esdata->_bxz[i][j]) / static_cast<double>(esdata->_sexz[i][j]));
              smrwk->byz.push_back(gdata->byz[j]);
              smrwk->seyz.push_back(gdata->seyz[j]);
              smrwk->pyz.push_back(gdata->pvalue[j]);
              smrwk->curId.push_back(j);
              smrwk->rs.push_back(esdata->_esi_rs[j]);
              smrwk->snpchrom.push_back(esdata->_esi_chr[j]);
              smrwk->allele1.push_back(esdata->_esi_allele1[j]);
              smrwk->allele2.push_back(esdata->_esi_allele2[j]);
              if (refSNP != nullptr && esdata->_esi_rs[j] == std::string(refSNP)) maxid = (smrwk->rs.size() - 1);
              smrwk->bpsnp.push_back(esdata->_esi_bp[j]);
              if (!heidioffFlag)
                smrwk->freq.push_back(bdata->_mu[bdata->_include[j]] /
                                      2);  // for bdata, _include should be used with j, for others, fine.
              else smrwk->freq.push_back(esdata->_esi_freq[j]);
            } else {
              printf("Shown below is the technical eQTL and will be excluded from the analysis.\n");
              double z = (esdata->_bxz[i][j] / esdata->_sexz[i][j]);
              double p = pchisq(z * z, 1);
              std::string tmp = atos(esdata->_esi_rs[j]) + "\t" + atos(esdata->_esi_chr[j]) + "\t" +
                                atos(esdata->_esi_bp[j]) + "\t" + atos(esdata->_esi_allele1[j]) + "\t" +
                                atos(esdata->_esi_allele2[j]) + "\t" + atos(esdata->_esi_freq[j]) + "\t" +
                                atos(esdata->_epi_prbID[i]) + "\t" + atos(esdata->_epi_chr[i]) + "\t" +
                                atos(esdata->_epi_bp[i]) + "\t" + atos(esdata->_epi_gene[i]) + "\t" +
                                atos(esdata->_epi_orien[i]) + "\t" + atos(esdata->_bxz[i][j]) + "\t" +
                                atos(esdata->_sexz[i][j]) + "\t" + dtos(p) + "\n";

              printf("%s\n", tmp.c_str());
            }

          } else {
            smrwk->bxz.push_back(static_cast<double>(esdata->_bxz[i][j]));
            smrwk->sexz.push_back(static_cast<double>(esdata->_sexz[i][j]));
            smrwk->zxz.push_back(static_cast<double>(esdata->_bxz[i][j]) / static_cast<double>(esdata->_sexz[i][j]));
            smrwk->byz.push_back(gdata->byz[j]);
            smrwk->seyz.push_back(gdata->seyz[j]);
            smrwk->pyz.push_back(gdata->pvalue[j]);
            smrwk->curId.push_back(j);
            smrwk->rs.push_back(esdata->_esi_rs[j]);
            smrwk->snpchrom.push_back(esdata->_esi_chr[j]);
            smrwk->allele1.push_back(esdata->_esi_allele1[j]);
            smrwk->allele2.push_back(esdata->_esi_allele2[j]);
            if (refSNP != nullptr && esdata->_esi_rs[j] == std::string(refSNP)) maxid = (smrwk->rs.size() - 1);
            smrwk->bpsnp.push_back(esdata->_esi_bp[j]);
            if (!heidioffFlag)
              smrwk->freq.push_back(bdata->_mu[bdata->_include[j]] /
                                    2);  // for bdata, _include should be used with j, for others, fine.
            else smrwk->freq.push_back(esdata->_esi_freq[j]);
          }
        }
      }
    }

  } else {
    std::uint64_t beta_start = esdata->_cols[i << 1];
    std::uint64_t se_start = esdata->_cols[1 + (i << 1)];
    std::uint64_t numsnps = se_start - beta_start;
    for (int j = 0; j < numsnps; j++) {
      int ge_rowid = esdata->_rowid[beta_start + j];
      int snpbp = esdata->_esi_bp[ge_rowid];
      int snpchr = esdata->_esi_chr[ge_rowid];
      if (snpchr == esdata->_epi_chr[i] && abs(esdata->_epi_bp[i] - snpbp) <= cis_itvl &&
          gdata->seyz[ge_rowid] + 9 > 1e-6) {
        if (esdata->_epi_start.size() > 0 && esdata->_epi_end.size() > 0) {
          if (esdata->_epi_end[i] == -9 || snpbp < esdata->_epi_start[i] || snpbp > esdata->_epi_end[i]) {
            smrwk->bxz.push_back(static_cast<double>(esdata->_val[beta_start + j]));
            smrwk->sexz.push_back(static_cast<double>(esdata->_val[se_start + j]));
            smrwk->zxz.push_back(static_cast<double>(esdata->_val[beta_start + j]) /
                                 static_cast<double>(esdata->_val[se_start + j]));
            smrwk->byz.push_back(gdata->byz[ge_rowid]);
            smrwk->seyz.push_back(gdata->seyz[ge_rowid]);
            smrwk->pyz.push_back(gdata->pvalue[ge_rowid]);
            smrwk->curId.push_back(ge_rowid);  // save snp id of the raw datastruct
            smrwk->rs.push_back(esdata->_esi_rs[ge_rowid]);
            smrwk->snpchrom.push_back(esdata->_esi_chr[ge_rowid]);
            smrwk->allele1.push_back(esdata->_esi_allele1[ge_rowid]);
            smrwk->allele2.push_back(esdata->_esi_allele2[ge_rowid]);
            if (refSNP != nullptr && esdata->_esi_rs[ge_rowid] == std::string(refSNP)) maxid = (smrwk->rs.size() - 1);
            smrwk->bpsnp.push_back(esdata->_esi_bp[ge_rowid]);
            if (!heidioffFlag) smrwk->freq.push_back(bdata->_mu[bdata->_include[ge_rowid]] / 2);
            else smrwk->freq.push_back(esdata->_esi_freq[ge_rowid]);
          } else {
            printf("Shown below is the technical eQTL and will be excluded from the analysis.\n");
            const double beta_val = static_cast<double>(esdata->_val[beta_start + j]);
            const double se_val = static_cast<double>(esdata->_val[se_start + j]);
            double z = beta_val / se_val;
            double p = pchisq(z * z, 1);
            std::string tmp = atos(esdata->_esi_rs[ge_rowid]) + "\t" + atos(esdata->_esi_chr[ge_rowid]) + "\t" +
                              atos(esdata->_esi_bp[ge_rowid]) + "\t" + atos(esdata->_esi_allele1[ge_rowid]) + "\t" +
                              atos(esdata->_esi_allele2[ge_rowid]) + "\t" + atos(esdata->_esi_freq[ge_rowid]) + "\t" +
                              atos(esdata->_epi_prbID[i]) + "\t" + atos(esdata->_epi_chr[i]) + "\t" +
                              atos(esdata->_epi_bp[i]) + "\t" + atos(esdata->_epi_gene[i]) + "\t" +
                              atos(esdata->_epi_orien[i]) + "\t" + atos(beta_val) + "\t" + atos(se_val) + "\t" +
                              dtos(p) + "\n";

            printf("%s\n", tmp.c_str());
          }

        } else {
          smrwk->bxz.push_back(static_cast<double>(esdata->_val[beta_start + j]));
          smrwk->sexz.push_back(static_cast<double>(esdata->_val[se_start + j]));
          smrwk->zxz.push_back(static_cast<double>(esdata->_val[beta_start + j]) /
                               static_cast<double>(esdata->_val[se_start + j]));
          smrwk->byz.push_back(gdata->byz[ge_rowid]);
          smrwk->seyz.push_back(gdata->seyz[ge_rowid]);
          smrwk->pyz.push_back(gdata->pvalue[ge_rowid]);
          smrwk->curId.push_back(ge_rowid);  // save snp id of the raw datastruct
          smrwk->rs.push_back(esdata->_esi_rs[ge_rowid]);
          smrwk->snpchrom.push_back(esdata->_esi_chr[ge_rowid]);
          smrwk->allele1.push_back(esdata->_esi_allele1[ge_rowid]);
          smrwk->allele2.push_back(esdata->_esi_allele2[ge_rowid]);
          if (refSNP != nullptr && esdata->_esi_rs[ge_rowid] == std::string(refSNP)) maxid = (smrwk->rs.size() - 1);
          smrwk->bpsnp.push_back(esdata->_esi_bp[ge_rowid]);
          if (!heidioffFlag) smrwk->freq.push_back(bdata->_mu[bdata->_include[ge_rowid]] / 2);
          else smrwk->freq.push_back(esdata->_esi_freq[ge_rowid]);
        }
      }
    }
  }

  return maxid;
}
long fill_smr_wk_bounds(ldInfo* ldinfo, gwasData* gdata, eqtlInfo* esdata, SMRWK* smrwk, const char* refSNP,
                         std::int64_t lowerbp, std::int64_t upperbp, bool heidioffFlag);

long fill_smr_wk(ldInfo* ldinfo, gwasData* gdata, eqtlInfo* esdata, SMRWK* smrwk, const char* refSNP, int cis_itvl,
                 bool heidioffFlag) {
  const int probe_index = smrwk->cur_prbidx;
  const auto probe_bp = static_cast<std::int64_t>(esdata->_epi_bp[probe_index]);
  return fill_smr_wk_bounds(ldinfo, gdata, esdata, smrwk, refSNP, probe_bp - cis_itvl, probe_bp + cis_itvl,
                            heidioffFlag);
}

long fill_smr_wk_bounds(ldInfo* ldinfo, gwasData* gdata, eqtlInfo* esdata, SMRWK* smrwk, const char* refSNP,
                         std::int64_t lowerbp, std::int64_t upperbp, bool heidioffFlag) {
  int i = smrwk->cur_prbidx;
  long maxid = -9;
  if (esdata->_rowid.empty()) {
    const auto window = dense_snp_window(esdata, esdata->_epi_chr[i], lowerbp, upperbp);
    for (int j = window.first; j < window.second;
         ++j)  // bdata._include.size() == esdata._esi_include.size() == gdata._include.size()
    {
      if (fabs(esdata->_sexz[i][j] + 9) > 1e-6) {
        int snpbp = esdata->_esi_bp[j];
        int snpchr = esdata->_esi_chr[j];
        if (snpchr == esdata->_epi_chr[i] && snpbp >= lowerbp && snpbp <= upperbp && gdata->seyz[j] + 9 > 1e-6) {
          if (esdata->_epi_start.size() > 0 && esdata->_epi_end.size() > 0)  // technical eQTLs should be removed
          {
            if (esdata->_epi_end[i] == -9 || snpbp < esdata->_epi_start[i] || snpbp > esdata->_epi_end[i]) {
              smrwk->bxz.push_back(esdata->_bxz[i][j]);
              smrwk->sexz.push_back(esdata->_sexz[i][j]);
              smrwk->zxz.push_back(esdata->_bxz[i][j] / esdata->_sexz[i][j]);
              smrwk->byz.push_back(gdata->byz[j]);
              smrwk->seyz.push_back(gdata->seyz[j]);
              smrwk->pyz.push_back(gdata->pvalue[j]);
              smrwk->curId.push_back(j);
              smrwk->rs.push_back(esdata->_esi_rs[j]);
              smrwk->snpchrom.push_back(esdata->_esi_chr[j]);
              smrwk->allele1.push_back(esdata->_esi_allele1[j]);
              smrwk->allele2.push_back(esdata->_esi_allele2[j]);
              if (refSNP != nullptr && esdata->_esi_rs[j] == std::string(refSNP)) maxid = (smrwk->rs.size() - 1);
              smrwk->bpsnp.push_back(esdata->_esi_bp[j]);
              if (!heidioffFlag)
                smrwk->freq.push_back(ldinfo->_esi_freq[ldinfo->_esi_include[j]]);  // for bdata, _include should be
                                                                                    // used with j, for others, fine.
              else smrwk->freq.push_back(esdata->_esi_freq[j]);
            } else {
              printf("Shown below is the technical eQTL and will be excluded from the analysis.\n");
              double z = (esdata->_bxz[i][j] / esdata->_sexz[i][j]);
              double p = pchisq(z * z, 1);
              std::string tmp = atos(esdata->_esi_rs[j]) + "\t" + atos(esdata->_esi_chr[j]) + "\t" +
                                atos(esdata->_esi_bp[j]) + "\t" + atos(esdata->_esi_allele1[j]) + "\t" +
                                atos(esdata->_esi_allele2[j]) + "\t" + atos(esdata->_esi_freq[j]) + "\t" +
                                atos(esdata->_epi_prbID[i]) + "\t" + atos(esdata->_epi_chr[i]) + "\t" +
                                atos(esdata->_epi_bp[i]) + "\t" + atos(esdata->_epi_gene[i]) + "\t" +
                                atos(esdata->_epi_orien[i]) + "\t" + atos(esdata->_bxz[i][j]) + "\t" +
                                atos(esdata->_sexz[i][j]) + "\t" + dtos(p) + "\n";

              printf("%s\n", tmp.c_str());
            }

          } else {
            smrwk->bxz.push_back(esdata->_bxz[i][j]);
            smrwk->sexz.push_back(esdata->_sexz[i][j]);
            smrwk->zxz.push_back(esdata->_bxz[i][j] / esdata->_sexz[i][j]);
            smrwk->byz.push_back(gdata->byz[j]);
            smrwk->seyz.push_back(gdata->seyz[j]);
            smrwk->pyz.push_back(gdata->pvalue[j]);
            smrwk->curId.push_back(j);
            smrwk->rs.push_back(esdata->_esi_rs[j]);
            smrwk->snpchrom.push_back(esdata->_esi_chr[j]);
            smrwk->allele1.push_back(esdata->_esi_allele1[j]);
            smrwk->allele2.push_back(esdata->_esi_allele2[j]);
            if (refSNP != nullptr && esdata->_esi_rs[j] == std::string(refSNP)) maxid = (smrwk->rs.size() - 1);
            smrwk->bpsnp.push_back(esdata->_esi_bp[j]);
            if (!heidioffFlag)
              smrwk->freq.push_back(ldinfo->_esi_freq[ldinfo->_esi_include[j]]);  // for bdata, _include should be used
                                                                                  // with j, for others, fine.
            else smrwk->freq.push_back(esdata->_esi_freq[j]);
          }
        }
      }
    }

  } else {
    std::uint64_t beta_start = esdata->_cols[i << 1];
    std::uint64_t se_start = esdata->_cols[1 + (i << 1)];
    std::uint64_t numsnps = se_start - beta_start;
    for (int j = 0; j < numsnps; j++) {
      int ge_rowid = esdata->_rowid[beta_start + j];
      int snpbp = esdata->_esi_bp[ge_rowid];
      int snpchr = esdata->_esi_chr[ge_rowid];
      if (snpchr == esdata->_epi_chr[i] && snpbp >= lowerbp && snpbp <= upperbp &&
          gdata->seyz[ge_rowid] + 9 > 1e-6) {
        if (esdata->_epi_start.size() > 0 && esdata->_epi_end.size() > 0) {
          if (esdata->_epi_end[i] == -9 || snpbp < esdata->_epi_start[i] || snpbp > esdata->_epi_end[i]) {
            smrwk->bxz.push_back(esdata->_val[beta_start + j]);
            smrwk->sexz.push_back(esdata->_val[se_start + j]);
            smrwk->zxz.push_back(esdata->_val[beta_start + j] / esdata->_val[se_start + j]);
            smrwk->byz.push_back(gdata->byz[ge_rowid]);
            smrwk->seyz.push_back(gdata->seyz[ge_rowid]);
            smrwk->pyz.push_back(gdata->pvalue[ge_rowid]);
            smrwk->curId.push_back(ge_rowid);  // save snp id of the raw datastruct
            smrwk->rs.push_back(esdata->_esi_rs[ge_rowid]);
            smrwk->snpchrom.push_back(esdata->_esi_chr[ge_rowid]);
            smrwk->allele1.push_back(esdata->_esi_allele1[ge_rowid]);
            smrwk->allele2.push_back(esdata->_esi_allele2[ge_rowid]);
            if (refSNP != nullptr && esdata->_esi_rs[ge_rowid] == std::string(refSNP)) maxid = (smrwk->rs.size() - 1);
            smrwk->bpsnp.push_back(esdata->_esi_bp[ge_rowid]);
            if (!heidioffFlag) smrwk->freq.push_back(ldinfo->_esi_freq[ldinfo->_esi_include[ge_rowid]]);
            else smrwk->freq.push_back(esdata->_esi_freq[ge_rowid]);
          } else {
            printf("Shown below is the technical eQTL and will be excluded from the analysis.\n");
            const double beta_val = static_cast<double>(esdata->_val[beta_start + j]);
            const double se_val = static_cast<double>(esdata->_val[se_start + j]);
            double z = beta_val / se_val;
            double p = pchisq(z * z, 1);
            std::string tmp = atos(esdata->_esi_rs[ge_rowid]) + "\t" + atos(esdata->_esi_chr[ge_rowid]) + "\t" +
                              atos(esdata->_esi_bp[ge_rowid]) + "\t" + atos(esdata->_esi_allele1[ge_rowid]) + "\t" +
                              atos(esdata->_esi_allele2[ge_rowid]) + "\t" + atos(esdata->_esi_freq[ge_rowid]) + "\t" +
                              atos(esdata->_epi_prbID[i]) + "\t" + atos(esdata->_epi_chr[i]) + "\t" +
                              atos(esdata->_epi_bp[i]) + "\t" + atos(esdata->_epi_gene[i]) + "\t" +
                              atos(esdata->_epi_orien[i]) + "\t" + atos(beta_val) + "\t" + atos(se_val) + "\t" +
                              dtos(p) + "\n";

            printf("%s\n", tmp.c_str());
          }

        } else {
          smrwk->bxz.push_back(esdata->_val[beta_start + j]);
          smrwk->sexz.push_back(esdata->_val[se_start + j]);
          smrwk->zxz.push_back(esdata->_val[beta_start + j] / esdata->_val[se_start + j]);
          smrwk->byz.push_back(gdata->byz[ge_rowid]);
          smrwk->seyz.push_back(gdata->seyz[ge_rowid]);
          smrwk->pyz.push_back(gdata->pvalue[ge_rowid]);
          smrwk->curId.push_back(ge_rowid);  // save snp id of the raw datastruct
          smrwk->rs.push_back(esdata->_esi_rs[ge_rowid]);
          smrwk->snpchrom.push_back(esdata->_esi_chr[ge_rowid]);
          smrwk->allele1.push_back(esdata->_esi_allele1[ge_rowid]);
          smrwk->allele2.push_back(esdata->_esi_allele2[ge_rowid]);
          if (refSNP != nullptr && esdata->_esi_rs[ge_rowid] == std::string(refSNP)) maxid = (smrwk->rs.size() - 1);
          smrwk->bpsnp.push_back(esdata->_esi_bp[ge_rowid]);
          if (!heidioffFlag) smrwk->freq.push_back(ldinfo->_esi_freq[ldinfo->_esi_include[ge_rowid]]);
          else smrwk->freq.push_back(esdata->_esi_freq[ge_rowid]);
        }
      }
    }
  }

  return maxid;
}
long fill_trans_smr_wk(bInfo* bdata, gwasData* gdata, eqtlInfo* esdata, SMRWK* smrwk, std::vector<int>& topTransRowid,
                       std::vector<int>& topTransBP, std::vector<int>& topTransChr, const char* refSNP, int cis_itvl,
                       int trans_itvl, bool heidioffFlag, int tridx) {
  int i = smrwk->cur_prbidx;
  long maxid = -9;
  if (esdata->_rowid.empty()) {
    for (int j = topTransRowid[tridx]; j >= 0; j--) {
      if (fabs(esdata->_sexz[i][j] + 9) > 1e-6) {
        int snpbp = esdata->_esi_bp[j];
        int snpchr = esdata->_esi_chr[j];
        if (snpchr == topTransChr[tridx] && abs(topTransBP[tridx] - snpbp) <= trans_itvl && gdata->seyz[j] + 9 > 1e-6) {
          smrwk->bxz.push_back(esdata->_bxz[i][j]);
          smrwk->sexz.push_back(esdata->_sexz[i][j]);
          smrwk->zxz.push_back(esdata->_bxz[i][j] / esdata->_sexz[i][j]);
          smrwk->byz.push_back(gdata->byz[j]);
          smrwk->seyz.push_back(gdata->seyz[j]);
          smrwk->pyz.push_back(gdata->pvalue[j]);
          smrwk->curId.push_back(j);
          smrwk->rs.push_back(esdata->_esi_rs[j]);
          smrwk->snpchrom.push_back(esdata->_esi_chr[j]);
          smrwk->allele1.push_back(esdata->_esi_allele1[j]);
          smrwk->allele2.push_back(esdata->_esi_allele2[j]);
          if ((refSNP != nullptr && esdata->_esi_rs[j] == std::string(refSNP)) || snpbp == topTransBP[tridx])
            maxid = (smrwk->rs.size() - 1);
          smrwk->bpsnp.push_back(esdata->_esi_bp[j]);
          if (!heidioffFlag)
            smrwk->freq.push_back(bdata->_mu[bdata->_include[j]] /
                                  2);  // for bdata, _include should be used with j, for others, fine.
          else smrwk->freq.push_back(esdata->_esi_freq[j]);
        }
      }
    }
    for (int j = topTransRowid[tridx] + 1; j < bdata->_include.size();
         j++)  // bdata._include.size() == esdata._esi_include.size() == gdata._include.size()
    {
      if (fabs(esdata->_sexz[i][j] + 9) > 1e-6) {
        int snpbp = esdata->_esi_bp[j];
        int snpchr = esdata->_esi_chr[j];
        if (snpchr == topTransChr[tridx] && abs(topTransBP[tridx] - snpbp) <= trans_itvl && gdata->seyz[j] + 9 > 1e-6) {
          smrwk->bxz.push_back(esdata->_bxz[i][j]);
          smrwk->sexz.push_back(esdata->_sexz[i][j]);
          smrwk->zxz.push_back(esdata->_bxz[i][j] / esdata->_sexz[i][j]);
          smrwk->byz.push_back(gdata->byz[j]);
          smrwk->seyz.push_back(gdata->seyz[j]);
          smrwk->pyz.push_back(gdata->pvalue[j]);
          smrwk->curId.push_back(j);
          smrwk->rs.push_back(esdata->_esi_rs[j]);
          smrwk->snpchrom.push_back(esdata->_esi_chr[j]);
          smrwk->allele1.push_back(esdata->_esi_allele1[j]);
          smrwk->allele2.push_back(esdata->_esi_allele2[j]);
          if ((refSNP != nullptr && esdata->_esi_rs[j] == std::string(refSNP)) || snpbp == topTransBP[tridx])
            maxid = (smrwk->rs.size() - 1);
          smrwk->bpsnp.push_back(esdata->_esi_bp[j]);
          if (!heidioffFlag)
            smrwk->freq.push_back(bdata->_mu[bdata->_include[j]] /
                                  2);  // for bdata, _include should be used with j, for others, fine.
          else smrwk->freq.push_back(esdata->_esi_freq[j]);
        }
      }
    }
  } else {
    std::uint64_t beta_start = esdata->_cols[i << 1];
    std::uint64_t se_start = esdata->_cols[1 + (i << 1)];
    std::uint64_t numsnps = se_start - beta_start;
    for (int j = 0; j < numsnps; j++) {
      int ge_rowid = esdata->_rowid[beta_start + j];
      int snpbp = esdata->_esi_bp[ge_rowid];
      int snpchr = esdata->_esi_chr[ge_rowid];
      if (snpchr == topTransChr[tridx] && abs(topTransBP[tridx] - snpbp) <= trans_itvl &&
          gdata->seyz[ge_rowid] + 9 > 1e-6) {
        smrwk->bxz.push_back(esdata->_val[beta_start + j]);
        smrwk->sexz.push_back(esdata->_val[se_start + j]);
        smrwk->zxz.push_back(esdata->_val[beta_start + j] / esdata->_val[se_start + j]);
        smrwk->byz.push_back(gdata->byz[ge_rowid]);
        smrwk->seyz.push_back(gdata->seyz[ge_rowid]);
        smrwk->pyz.push_back(gdata->pvalue[ge_rowid]);
        smrwk->curId.push_back(ge_rowid);  // save snp id of the raw datastruct
        smrwk->rs.push_back(esdata->_esi_rs[ge_rowid]);
        smrwk->snpchrom.push_back(esdata->_esi_chr[ge_rowid]);
        smrwk->allele1.push_back(esdata->_esi_allele1[ge_rowid]);
        smrwk->allele2.push_back(esdata->_esi_allele2[ge_rowid]);
        if ((refSNP != nullptr && esdata->_esi_rs[ge_rowid] == std::string(refSNP)) || snpbp == topTransBP[tridx])
          maxid = (smrwk->rs.size() - 1);
        smrwk->bpsnp.push_back(esdata->_esi_bp[ge_rowid]);
        if (!heidioffFlag) smrwk->freq.push_back(bdata->_mu[bdata->_include[ge_rowid]] / 2);
        else smrwk->freq.push_back(esdata->_esi_freq[ge_rowid]);
      }
    }
  }
  return maxid;
}
long fill_trans_smr_wk(ldInfo* ldinfo, gwasData* gdata, eqtlInfo* esdata, SMRWK* smrwk, std::vector<int>& topTransRowid,
                       std::vector<int>& topTransBP, std::vector<int>& topTransChr, const char* refSNP, int cis_itvl,
                       int trans_itvl, bool heidioffFlag, int tridx) {
  int i = smrwk->cur_prbidx;
  long maxid = -9;
  if (esdata->_rowid.empty()) {
    for (int j = topTransRowid[tridx]; j >= 0; j--) {
      if (fabs(esdata->_sexz[i][j] + 9) > 1e-6) {
        int snpbp = esdata->_esi_bp[j];
        int snpchr = esdata->_esi_chr[j];
        if (snpchr == topTransChr[tridx] && ABS(topTransBP[tridx] - snpbp) <= trans_itvl && gdata->seyz[j] + 9 > 1e-6) {
          smrwk->bxz.push_back(esdata->_bxz[i][j]);
          smrwk->sexz.push_back(esdata->_sexz[i][j]);
          smrwk->zxz.push_back(esdata->_bxz[i][j] / esdata->_sexz[i][j]);
          smrwk->byz.push_back(gdata->byz[j]);
          smrwk->seyz.push_back(gdata->seyz[j]);
          smrwk->pyz.push_back(gdata->pvalue[j]);
          smrwk->curId.push_back(j);
          smrwk->rs.push_back(esdata->_esi_rs[j]);
          smrwk->snpchrom.push_back(esdata->_esi_chr[j]);
          smrwk->allele1.push_back(esdata->_esi_allele1[j]);
          smrwk->allele2.push_back(esdata->_esi_allele2[j]);
          if ((refSNP != nullptr && esdata->_esi_rs[j] == std::string(refSNP)) || snpbp == topTransBP[tridx])
            maxid = (smrwk->rs.size() - 1);
          smrwk->bpsnp.push_back(esdata->_esi_bp[j]);
          if (!heidioffFlag)
            smrwk->freq.push_back(ldinfo->_esi_freq[ldinfo->_esi_include[j]]);  // for bdata, _include should be used
                                                                                // with j, for others, fine.
          else smrwk->freq.push_back(esdata->_esi_freq[j]);
        }
      }
    }
    for (int j = topTransRowid[tridx] + 1; j < ldinfo->_esi_include.size();
         j++)  // bdata._include.size() == esdata._esi_include.size() == gdata._include.size()
    {
      if (fabs(esdata->_sexz[i][j] + 9) > 1e-6) {
        int snpbp = esdata->_esi_bp[j];
        int snpchr = esdata->_esi_chr[j];
        if (snpchr == topTransChr[tridx] && ABS(topTransBP[tridx] - snpbp) <= trans_itvl && gdata->seyz[j] + 9 > 1e-6) {
          smrwk->bxz.push_back(esdata->_bxz[i][j]);
          smrwk->sexz.push_back(esdata->_sexz[i][j]);
          smrwk->zxz.push_back(esdata->_bxz[i][j] / esdata->_sexz[i][j]);
          smrwk->byz.push_back(gdata->byz[j]);
          smrwk->seyz.push_back(gdata->seyz[j]);
          smrwk->pyz.push_back(gdata->pvalue[j]);
          smrwk->curId.push_back(j);
          smrwk->rs.push_back(esdata->_esi_rs[j]);
          smrwk->snpchrom.push_back(esdata->_esi_chr[j]);
          smrwk->allele1.push_back(esdata->_esi_allele1[j]);
          smrwk->allele2.push_back(esdata->_esi_allele2[j]);
          if ((refSNP != nullptr && esdata->_esi_rs[j] == std::string(refSNP)) || snpbp == topTransBP[tridx])
            maxid = (smrwk->rs.size() - 1);
          smrwk->bpsnp.push_back(esdata->_esi_bp[j]);
          if (!heidioffFlag)
            smrwk->freq.push_back(ldinfo->_esi_freq[ldinfo->_esi_include[j]]);  // for bdata, _include should be used
                                                                                // with j, for others, fine.
          else smrwk->freq.push_back(esdata->_esi_freq[j]);
        }
      }
    }
  } else {
    std::uint64_t beta_start = esdata->_cols[i << 1];
    std::uint64_t se_start = esdata->_cols[1 + (i << 1)];
    std::uint64_t numsnps = se_start - beta_start;
    for (int j = 0; j < numsnps; j++) {
      int ge_rowid = esdata->_rowid[beta_start + j];
      int snpbp = esdata->_esi_bp[ge_rowid];
      int snpchr = esdata->_esi_chr[ge_rowid];
      if (snpchr == topTransChr[tridx] && abs(topTransBP[tridx] - snpbp) <= trans_itvl &&
          gdata->seyz[ge_rowid] + 9 > 1e-6) {
        smrwk->bxz.push_back(esdata->_val[beta_start + j]);
        smrwk->sexz.push_back(esdata->_val[se_start + j]);
        smrwk->zxz.push_back(esdata->_val[beta_start + j] / esdata->_val[se_start + j]);
        smrwk->byz.push_back(gdata->byz[ge_rowid]);
        smrwk->seyz.push_back(gdata->seyz[ge_rowid]);
        smrwk->pyz.push_back(gdata->pvalue[ge_rowid]);
        smrwk->curId.push_back(ge_rowid);  // save snp id of the raw datastruct
        smrwk->rs.push_back(esdata->_esi_rs[ge_rowid]);
        smrwk->snpchrom.push_back(esdata->_esi_chr[ge_rowid]);
        smrwk->allele1.push_back(esdata->_esi_allele1[ge_rowid]);
        smrwk->allele2.push_back(esdata->_esi_allele2[ge_rowid]);
        if ((refSNP != nullptr && esdata->_esi_rs[ge_rowid] == std::string(refSNP)) || snpbp == topTransBP[tridx])
          maxid = (smrwk->rs.size() - 1);
        smrwk->bpsnp.push_back(esdata->_esi_bp[ge_rowid]);
        if (!heidioffFlag) smrwk->freq.push_back(ldinfo->_esi_freq[ldinfo->_esi_include[j]]);
        else smrwk->freq.push_back(esdata->_esi_freq[ge_rowid]);
      }
    }
  }
  return maxid;
}

double heidi_test(bInfo* bdata, SMRWK* smrwk, long maxid, double ld_top, double threshold, int m_hetero, long& nsnp) {
  VectorXd ld_v;
  MatrixXd _X;
  std::vector<int> sn_ids;
  Map<VectorXd> ei_bxz(&smrwk->bxz[0], smrwk->bxz.size());
  Map<VectorXd> ei_sexz(&smrwk->sexz[0], smrwk->sexz.size());

  VectorXd zsxz = ei_bxz.array() / ei_sexz.array();

  make_XMat(bdata, smrwk->curId, _X);
  ld_calc_o2m(ld_v, maxid, _X);
  if (fabs(ld_top - 1) < 1e-6) get_square_idxes(sn_ids, zsxz, threshold);
  else get_square_ldpruning_idxes(sn_ids, zsxz, threshold, ld_v, maxid, ld_top);
  if (sn_ids.size() < m_hetero) {
    printf("INFO: HEIDI test is skipped because the number of SNPs (%ld) is less than a threshold (%d).\n",
           sn_ids.size(), m_hetero);
    return -9;
  }

  VectorXd _byz, _seyz, _bxz, _sexz, _zsxz;
  MatrixXd _X_heidi, _LD_heidi;
  _byz.resize(sn_ids.size());
  _seyz.resize(sn_ids.size());
  _bxz.resize(sn_ids.size());
  _sexz.resize(sn_ids.size());
  _zsxz.resize(sn_ids.size());
  _X_heidi.resize(_X.rows(), sn_ids.size());

  for (int j = 0; j < sn_ids.size(); j++) {
    _byz[j] = smrwk->byz[sn_ids[j]];
    _seyz[j] = smrwk->seyz[sn_ids[j]];
    _bxz[j] = smrwk->bxz[sn_ids[j]];
    _sexz[j] = smrwk->sexz[sn_ids[j]];
    _zsxz[j] = zsxz(sn_ids[j]);
    _X_heidi.col(j) = _X.col(sn_ids[j]);
  }
  _X.resize(0, 0);
  cor_calc(_LD_heidi, _X_heidi);

  _X_heidi.resize(0, 0);

  nsnp = sn_ids.size();
  double pdev = bxy_hetero3(_byz, _bxz, _seyz, _sexz, _zsxz, _LD_heidi, &nsnp);

  return pdev;
}

void update_snidx(SMRWK* smrwk, std::vector<int>& sn_ids, int max_snp_slct, std::string forwhat) {
  if (sn_ids.size() > max_snp_slct) {
    auto cmp = [&](int a, int b) { return fabs(smrwk->zxz[a]) > fabs(smrwk->zxz[b]); };
    std::nth_element(sn_ids.begin(), sn_ids.begin() + max_snp_slct, sn_ids.end(), cmp);
    sn_ids.resize(max_snp_slct);
    std::sort(sn_ids.begin(), sn_ids.end(), cmp);
  }
}

void extract_smrwk(SMRWK* smrwk, std::vector<int>& sn_ids, SMRWK* smrwk2) {
  smrwk2->init(smrwk->cur_chr, smrwk->cur_prbidx, sn_ids.size());
  for (int sn_id : sn_ids) {
    smrwk2->bxz.push_back(smrwk->bxz[sn_id]);
    smrwk2->sexz.push_back(smrwk->sexz[sn_id]);
    smrwk2->freq.push_back(smrwk->freq[sn_id]);
    smrwk2->byz.push_back(smrwk->byz[sn_id]);
    smrwk2->seyz.push_back(smrwk->seyz[sn_id]);
    smrwk2->pyz.push_back(smrwk->pyz[sn_id]);
    smrwk2->zxz.push_back(smrwk->zxz[sn_id]);
    smrwk2->curId.push_back(smrwk->curId[sn_id]);
    smrwk2->bpsnp.push_back(smrwk->bpsnp[sn_id]);
    smrwk2->snpchrom.push_back(smrwk->snpchrom[sn_id]);
    smrwk2->rs.push_back(smrwk->rs[sn_id]);
    smrwk2->allele1.push_back(smrwk->allele1[sn_id]);
    smrwk2->allele2.push_back(smrwk->allele2[sn_id]);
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

void update_smrwk(SMRWK* smrwk, std::vector<int>& sn_ids) {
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
    byz[j] = smrwk->byz[sn_ids[j]];
    seyz[j] = smrwk->seyz[sn_ids[j]];
    bxz[j] = smrwk->bxz[sn_ids[j]];
    sexz[j] = smrwk->sexz[sn_ids[j]];
    zxz[j] = smrwk->zxz[sn_ids[j]];
    freq[j] = smrwk->freq[sn_ids[j]];
    pyz[j] = smrwk->pyz[sn_ids[j]];
    curId[j] = smrwk->curId[sn_ids[j]];
    bpsnp[j] = smrwk->bpsnp[sn_ids[j]];
    snpchrom[j] = smrwk->snpchrom[sn_ids[j]];
    rs[j] = smrwk->rs[sn_ids[j]];
    allele1[j] = smrwk->allele1[sn_ids[j]];
    allele2[j] = smrwk->allele2[sn_ids[j]];
  }
  smrwk->bxz.swap(bxz);
  smrwk->sexz.swap(sexz);
  smrwk->freq.swap(freq);
  smrwk->byz.swap(byz);
  smrwk->seyz.swap(seyz);
  smrwk->pyz.swap(pyz);
  smrwk->zxz.swap(zxz);
  smrwk->curId.swap(curId);
  smrwk->bpsnp.swap(bpsnp);
  smrwk->snpchrom.swap(snpchrom);
  smrwk->rs.swap(rs);
  smrwk->allele1.swap(allele1);
  smrwk->allele2.swap(allele2);
}
void update_smrwk_x(SMRWK* smrwk, std::vector<int>& sn_ids, MatrixXd& X) {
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
    byz[j] = smrwk->byz[sn_ids[j]];
    seyz[j] = smrwk->seyz[sn_ids[j]];
    bxz[j] = smrwk->bxz[sn_ids[j]];
    sexz[j] = smrwk->sexz[sn_ids[j]];
    zxz[j] = smrwk->zxz[sn_ids[j]];
    freq[j] = smrwk->freq[sn_ids[j]];
    pyz[j] = smrwk->pyz[sn_ids[j]];
    curId[j] = smrwk->curId[sn_ids[j]];
    bpsnp[j] = smrwk->bpsnp[sn_ids[j]];
    snpchrom[j] = smrwk->snpchrom[sn_ids[j]];
    rs[j] = smrwk->rs[sn_ids[j]];
    allele1[j] = smrwk->allele1[sn_ids[j]];
    allele2[j] = smrwk->allele2[sn_ids[j]];
    _X.col(j) = X.col(sn_ids[j]);
  }
  smrwk->bxz.swap(bxz);
  smrwk->sexz.swap(sexz);
  smrwk->freq.swap(freq);
  smrwk->byz.swap(byz);
  smrwk->seyz.swap(seyz);
  smrwk->pyz.swap(pyz);
  smrwk->zxz.swap(zxz);
  smrwk->curId.swap(curId);
  smrwk->bpsnp.swap(bpsnp);
  smrwk->snpchrom.swap(snpchrom);
  smrwk->rs.swap(rs);
  smrwk->allele1.swap(allele1);
  smrwk->allele2.swap(allele2);
  X.swap(_X);
}

// New HEIDI procedure (default, --heidi-mtd 1): select SNPs by eQTL threshold,
// prune by LD against the top SNP (ld_top / ld_min), and test heterogeneity on
// the remaining top-m SNPs (Zhu et al. 2016; SMR documentation).
double heidi_test_new(bInfo* bdata, SMRWK* smrwk, double ldr2_top, double threshold, int m_hetero, long& nsnp,
                      double ld_min, int opt_hetero, bool sampleoverlap, double theta) {
  // the new method would calcualte maxid after each filtering
  VectorXd ld_v;
  MatrixXd _X;
  std::vector<int> sn_ids;
  double pthres = pchisq(threshold, 1);
  for (int i = 0; i < smrwk->zxz.size(); i++) {
    if (smrwk->zxz[i] * smrwk->zxz[i] - threshold > 1e-6) sn_ids.push_back(i);
  }
  if (sn_ids.size() < m_hetero) {
    return -9;
  }
  update_snidx(smrwk, sn_ids, MAX_NUM_LD, "LD pruning");

  SMRWK smrwk_heidi;
  extract_smrwk(smrwk, sn_ids, &smrwk_heidi);
  long maxid_heidi = max_abs_id(smrwk_heidi.zxz);

  make_XMat(bdata, smrwk_heidi.curId, _X);
  spdlog::debug("Removing SNPs with LD r-squared between top-SNP {:<11} > {} or < {}...",
                smrwk_heidi.rs[maxid_heidi].c_str(), ldr2_top, ld_min);
  ld_calc_o2m(ld_v, maxid_heidi, _X);

  if (fabs(ldr2_top - 1) > 1e-6 || ld_min > 0) {
    sn_ids.clear();
    for (int i = 0; i < smrwk_heidi.zxz.size(); i++) {
      if (i != maxid_heidi) {
        double ldr2tmp = ld_v(i) * ld_v(i);
        if ((ldr2tmp < ldr2_top) && (ldr2tmp > ld_min)) sn_ids.push_back(i);
      } else {
        sn_ids.push_back(i);
      }
    }
  }
  spdlog::debug("{:3d} SNPs are removed and {:3d} SNPs are retained.", smrwk_heidi.zxz.size() - sn_ids.size(),
                sn_ids.size());
  if (sn_ids.size() < m_hetero) {
    return -9;
  }

  update_smrwk_x(&smrwk_heidi, sn_ids, _X);
  maxid_heidi = max_abs_id(smrwk_heidi.zxz);

  int m = static_cast<int>(smrwk_heidi.bxz.size());
  std::vector<int> rm_ID1;
  MatrixXd C;
  cor_calc(C, _X);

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

  VectorXd _byz, _seyz, _bxz, _sexz, _zsxz;
  _byz.resize(sn_ids.size());
  _seyz.resize(sn_ids.size());
  _bxz.resize(sn_ids.size());
  _sexz.resize(sn_ids.size());
  _zsxz.resize(sn_ids.size());

  for (int j = 0; j < sn_ids.size(); j++) {
    _byz[j] = smrwk_heidi.byz[sn_ids[j]];
    _seyz[j] = smrwk_heidi.seyz[sn_ids[j]];
    _bxz[j] = smrwk_heidi.bxz[sn_ids[j]];
    _sexz[j] = smrwk_heidi.sexz[sn_ids[j]];
    _zsxz[j] = smrwk_heidi.zxz[sn_ids[j]];
  }
  nsnp = sn_ids.size();
  double pdev = -9;
  if (sampleoverlap) pdev = bxy_mltheter_so(_byz, _bxz, _seyz, _sexz, _zsxz, C, &nsnp, theta);
  else pdev = bxy_hetero3(_byz, _bxz, _seyz, _sexz, _zsxz, C, &nsnp);

  return pdev;
}

int get_num_probes(eqtlInfo* esdata, double p_smr, int cis_itvl) {
  int numprb = 0;
  const double chi2_threshold = p_smr == 0 ? 0 : qchisq(p_smr, 1);
  const bool direct_pvalue = p_smr == 0 || chi2_threshold < 0;
  const auto passes_threshold = [p_smr, chi2_threshold, direct_pvalue](double z) {
    if (direct_pvalue) return pchisq(z * z, 1) <= p_smr;
    return z * z >= chi2_threshold;
  };
  if (esdata->_valNum == 0) {
    for (int ii = 0; ii < esdata->_include.size(); ii++) {
      long i = esdata->_include[ii];
      bool significant = false;

      int prbbp = esdata->_epi_bp[i];
      int prbchr = esdata->_epi_chr[i];
      int cisR = prbbp + cis_itvl * 1000;
      int cisL = (prbbp - cis_itvl * 1000) > 0 ? (prbbp - cis_itvl * 1000) : 0;
      const auto window = dense_snp_window(esdata, prbchr, cisL, cisR);
      for (int j = window.first; j < window.second; ++j) {
        int snpbp = esdata->_esi_bp[j];
        int snpchr = esdata->_esi_chr[j];
        if (snpchr == prbchr && snpbp >= cisL && snpbp <= cisR) {
          double beta = esdata->_bxz[i][j];
          double se = esdata->_sexz[i][j];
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
    if (esdata->_val.size() == 0) {
      printf("Error: No data extracted from the input, please check.\n");
      exit(EXIT_FAILURE);
    }

    for (int ii = 0; ii < esdata->_include.size(); ii++) {
      std::uint64_t proid = esdata->_include[ii];
      std::uint64_t pos = esdata->_cols[proid << 1];
      std::uint64_t pos1 = esdata->_cols[(proid << 1) + 1];
      std::uint64_t num = pos1 - pos;

      bool significant = false;
      int prbbp = esdata->_epi_bp[proid];
      int prbchr = esdata->_epi_chr[proid];
      int cisR = prbbp + cis_itvl * 1000;
      int cisL = (prbbp - cis_itvl * 1000) > 0 ? (prbbp - cis_itvl * 1000) : 0;
      for (int j = 0; j < num; j++) {
        int esiid = esdata->_rowid[pos + j];
        int snpbp = esdata->_esi_bp[esiid];
        int snpchr = esdata->_esi_chr[esiid];
        if (snpchr == prbchr && snpbp >= cisL && snpbp <= cisR) {
          double beta = esdata->_val[pos + j];
          double se = esdata->_val[pos + j + num];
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
void smr_heidi_func(std::vector<SMRRLT>& smrrlts, char* outFileName, bInfo* bdata, gwasData* gdata, eqtlInfo* esdata,
                    int cis_itvl, bool heidioffFlag, double heidiskipthresh, const char* refSNP, double p_hetero,
                    double ld_top, int m_hetero, double p_smr, double threshpsmrest, bool new_heidi_mth, bool opt,
                    double ld_min, int opt_hetero, bool sampleoverlap, double pmecs, int minCor,
                    std::unordered_map<std::string, std::string>& prb_snp, bool targetLstFlg) {
  std::uint64_t probNum = esdata->_include.size();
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
    if (fputs_checked(outstr.c_str(), smr)) {
      printf("ERROR: error in writing file %s .\n", smrfile.c_str());
      exit(EXIT_FAILURE);
    }
  } else {
    smrrlts.clear();
  }
  int numsigprobe = get_num_probes(esdata, p_smr, cis_itvl);
  SMRWK smrwk;
  if (!mute) {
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
    if (!mute) progress(ii, cr, static_cast<int>(probNum));
    int i = esdata->_include[ii];
    int probebp = esdata->_epi_bp[i];
    int probechr = esdata->_epi_chr[i];
    std::string probename = esdata->_epi_prbID[i];
    std::string probegene = esdata->_epi_gene[i];
    char probeorien = esdata->_epi_orien[i];
    std::string specifiedsnp;
    if (prb_snp.size() > 0) {
      auto iter = prb_snp.find(probename);
      if (iter != prb_snp.end()) {
        specifiedsnp = iter->second;
        if (targetLstFlg) {
          refSNP = specifiedsnp.c_str();
        }  // else printf("The SNP %s of probe %s extracted from the SNP - probe
      } else {
        printf("Can't happen. Please report.\n");
        continue;
      }
    }

    init_smr_wk(&smrwk);
    smrwk.cur_prbidx = i;
    smrwk.cur_chr = probechr;
    long maxid = -9;
    if (refSNP || prb_snp.size() > 0) {
      std::vector<int> topTransBP;
      std::vector<int> topTransRowid;
      std::vector<int> topTransChr;
      if (prb_snp.size() == 0) specifiedsnp = std::string(refSNP);
      auto iter2 = esdata->_snp_name_map.find(specifiedsnp);
      if (iter2 != esdata->_snp_name_map.end()) {
        int idx = iter2->second;
        topTransRowid.push_back(idx);
        topTransBP.push_back(esdata->_esi_bp[idx]);
        topTransChr.push_back(esdata->_esi_chr[idx]);
        maxid = fill_trans_smr_wk(bdata, gdata, esdata, &smrwk, topTransRowid, topTransBP, topTransChr, refSNP,
                                  cis_itvl, cis_itvl, heidioffFlag, 0);
      } else {
        continue;
      }

    } else maxid = fill_smr_wk(bdata, gdata, esdata, &smrwk, refSNP, cis_itvl, heidioffFlag);

    if (refSNP != nullptr && maxid == -9) {
      continue;
    }
    if (smrwk.bxz.size() == 0) {
      noSNPprb++;
      continue;
    }

    Map<VectorXd> ei_bxz(&smrwk.bxz[0], smrwk.bxz.size());
    Map<VectorXd> ei_sexz(&smrwk.sexz[0], smrwk.sexz.size());
    if (sampleoverlap) {
      double z2mecs = qchisq(pmecs, 1);
      double zmecs = sqrt(z2mecs);
      std::vector<double> zxz, zyz;
      for (int k = 0; k < smrwk.bxz.size(); k++) {
        double z1 = smrwk.bxz[k] / smrwk.sexz[k];
        double z2 = smrwk.byz[k] / smrwk.seyz[k];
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

    double byzt = smrwk.byz[maxid], bxzt = smrwk.bxz[maxid], seyzt = smrwk.seyz[maxid], sexzt = smrwk.sexz[maxid];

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

    SMRRLT currlt;
    if (smr) {
      outstr = probename + '\t' + atos(probechr) + '\t' + probegene + '\t' + atos(probebp) + '\t' + smrwk.rs[maxid] +
               '\t' + atos(smrwk.snpchrom[maxid]) + '\t' + atos(smrwk.bpsnp[maxid]) + '\t' + smrwk.allele1[maxid] +
               '\t' + smrwk.allele2[maxid] + '\t' + atos(smrwk.freq[maxid]) + '\t';
      outstr += atos(smrwk.byz[maxid]) + '\t' + atos(smrwk.seyz[maxid]) + '\t' + dtos(smrwk.pyz[maxid]) + '\t';
      outstr += atos(smrwk.bxz[maxid]) + '\t' + atos(smrwk.sexz[maxid]) + '\t' + dtos(pxz_val) + '\t';
      outstr += atos(bxy_val) + '\t' + atos(sexy_val) + '\t' + dtos(pxy_val) + '\t';

    } else {
      currlt.ProbeID = probename;
      currlt.ProbeChr = probechr;
      currlt.Gene = probegene;
      currlt.Probe_bp = probebp;
      currlt.Orien = probeorien;
      currlt.SNP = smrwk.rs[maxid];
      currlt.SNP_Chr = smrwk.snpchrom[maxid];
      currlt.SNP_bp = smrwk.bpsnp[maxid];
      currlt.A1 = smrwk.allele1[maxid];
      currlt.A2 = smrwk.allele2[maxid];
      currlt.Freq = smrwk.freq[maxid];
      currlt.b_GWAS = smrwk.byz[maxid];
      currlt.se_GWAS = smrwk.seyz[maxid];
      currlt.p_GWAS = smrwk.pyz[maxid];
      currlt.b_eQTL = smrwk.bxz[maxid];
      currlt.se_eQTL = smrwk.sexz[maxid];
      currlt.p_eQTL = pxz_val;
      currlt.b_SMR = bxy_val;
      currlt.se_SMR = sexy_val;
      currlt.p_SMR = pxy_val;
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
        currlt.p_HET = -9;
        currlt.nsnp = -9;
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
                                      ld_min, opt_hetero, sampleoverlap, theta);
          else
            pdev = heidi_test_new(bdata, &smrwk, ld_top, thresh_heidi, m_hetero, nsnp, ld_min, opt_hetero,
                                  sampleoverlap, theta);
        } else pdev = heidi_test(bdata, &smrwk, maxid, ld_top, thresh_heidi, m_hetero, nsnp);
      }
      if (smr) {
        outstr += (pdev >= 0 ? dtos(pdev) : "NA") + '\t' + (nsnp > 0 ? atos(nsnp + 1) : "NA") + '\n';
        if (fputs_checked(outstr.c_str(), smr)) {
          printf("ERROR: in writing file %s .\n", smrfile.c_str());
          exit(EXIT_FAILURE);
        }
        write_count++;
      } else {
        currlt.p_HET = pdev;
        currlt.nsnp = static_cast<int>(nsnp);
        smrrlts.push_back(std::move(currlt));
      }
    }
  }
  if (smr) {
    printf("Results of %ld probes have been saved in file %s.\n", write_count, smrfile.c_str());
    fclose(smr);
  } else {
    if (!mute) printf("Results of %ld probes have been returned.\n", smrrlts.size());
  }
}
void smr_heidi_func(std::vector<SMRRLT>& smrrlts, char* outFileName, ldInfo* ldinfo, FILE* ldfptr, gwasData* gdata,
                    eqtlInfo* esdata, int cis_itvl, bool heidioffFlag, double heidiskipthresh, const char* refSNP,
                    double p_hetero, double ld_top, int m_hetero, double p_smr, double threshpsmrest,
                    bool new_heidi_mth, bool opt, double ld_min, int opt_hetero, bool sampleoverlap, double pmecs,
                    int minCor, std::unordered_map<std::string, std::string>& prb_snp, bool targetLstFlg) {
  std::uint64_t probNum = esdata->_include.size();
  double thresh_heidi = chi_val(1, p_hetero), theta = 0;
  VectorXd _byz, _seyz, _bxz, _sexz, _zsxz, ld_v, zsxz;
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
    if (fputs_checked(outstr.c_str(), smr)) {
      printf("ERROR: error in writing file %s .\n", smrfile.c_str());
      exit(EXIT_FAILURE);
    }
  } else {
    smrrlts.clear();
  }
  int numsigprobe = get_num_probes(esdata, p_smr, cis_itvl);
  SMRWK smrwk;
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

    int i = esdata->_include[ii];
    int probebp = esdata->_epi_bp[i];
    int probechr = esdata->_epi_chr[i];
    std::string probename = esdata->_epi_prbID[i];
    std::string probegene = esdata->_epi_gene[i];
    char probeorien = esdata->_epi_orien[i];
    std::string specifiedsnp;
    if (prb_snp.size() > 0) {
      iter = prb_snp.find(probename);
      if (iter != prb_snp.end()) {
        specifiedsnp = iter->second;
        if (targetLstFlg) {
          refSNP = specifiedsnp.c_str();
        }
      } else {
        printf("Can't happen. Please report.\n");
        continue;
      }
    }

    init_smr_wk(&smrwk);
    smrwk.cur_prbidx = i;
    smrwk.cur_chr = probechr;
    long maxid = -9;
    if (refSNP || prb_snp.size() > 0) {
      std::vector<int> topTransBP;
      std::vector<int> topTransRowid;
      std::vector<int> topTransChr;
      if (prb_snp.size() == 0) specifiedsnp = std::string(refSNP);
      iter2 = esdata->_snp_name_map.find(specifiedsnp);
      if (iter2 != esdata->_snp_name_map.end()) {
        int idx = iter2->second;
        topTransRowid.push_back(idx);
        topTransBP.push_back(esdata->_esi_bp[idx]);
        topTransChr.push_back(esdata->_esi_chr[idx]);
        maxid = fill_trans_smr_wk(ldinfo, gdata, esdata, &smrwk, topTransRowid, topTransBP, topTransChr, refSNP,
                                  cis_itvl, cis_itvl, heidioffFlag, 0);
      } else {
        continue;
      }

    } else maxid = fill_smr_wk(ldinfo, gdata, esdata, &smrwk, refSNP, cis_itvl, heidioffFlag);

    if (refSNP != nullptr && maxid == -9) {
      continue;
    }
    if (smrwk.bxz.size() == 0) {
      noSNPprb++;
      continue;
    }

    Map<VectorXd> ei_bxz(&smrwk.bxz[0], smrwk.bxz.size());
    Map<VectorXd> ei_sexz(&smrwk.sexz[0], smrwk.sexz.size());
    if (sampleoverlap) {
      double z2mecs = qchisq(pmecs, 1);
      double zmecs = sqrt(z2mecs);
      std::vector<double> zxz, zyz;
      for (int k = 0; k < smrwk.bxz.size(); k++) {
        double z1 = smrwk.bxz[k] / smrwk.sexz[k];
        double z2 = smrwk.byz[k] / smrwk.seyz[k];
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

    double byzt = smrwk.byz[maxid], bxzt = smrwk.bxz[maxid], seyzt = smrwk.seyz[maxid], sexzt = smrwk.sexz[maxid];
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

    SMRRLT currlt;
    if (smr) {
      outstr = probename + '\t' + atos(probechr) + '\t' + probegene + '\t' + atos(probebp) + '\t' + smrwk.rs[maxid] +
               '\t' + atos(smrwk.snpchrom[maxid]) + '\t' + atos(smrwk.bpsnp[maxid]) + '\t' + smrwk.allele1[maxid] +
               '\t' + smrwk.allele2[maxid] + '\t' + atos(smrwk.freq[maxid]) + '\t';
      outstr += atos(smrwk.byz[maxid]) + '\t' + atos(smrwk.seyz[maxid]) + '\t' + dtos(smrwk.pyz[maxid]) + '\t';
      outstr += atos(smrwk.bxz[maxid]) + '\t' + atos(smrwk.sexz[maxid]) + '\t' + dtos(pxz_val) + '\t';
      outstr += atos(bxy_val) + '\t' + atos(sexy_val) + '\t' + dtos(pxy_val) + '\t';

    } else {
      currlt.ProbeID = probename;
      currlt.ProbeChr = probechr;
      currlt.Gene = probegene;
      currlt.Probe_bp = probebp;
      currlt.Orien = probeorien;
      currlt.SNP = smrwk.rs[maxid];
      currlt.SNP_Chr = smrwk.snpchrom[maxid];
      currlt.SNP_bp = smrwk.bpsnp[maxid];
      currlt.A1 = smrwk.allele1[maxid];
      currlt.A2 = smrwk.allele2[maxid];
      currlt.Freq = smrwk.freq[maxid];
      currlt.b_GWAS = smrwk.byz[maxid];
      currlt.se_GWAS = smrwk.seyz[maxid];
      currlt.p_GWAS = smrwk.pyz[maxid];
      currlt.b_eQTL = smrwk.bxz[maxid];
      currlt.se_eQTL = smrwk.sexz[maxid];
      currlt.p_eQTL = pxz_val;
      currlt.b_SMR = bxy_val;
      currlt.se_SMR = sexy_val;
      currlt.p_SMR = pxy_val;
    }

    if (heidioffFlag || pxy_val > threshpsmrest) {
      if (smr) {
        outstr += std::string("NA") + '\t' + std::string("NA") + '\n';
        if (fputs_checked(outstr.c_str(), smr)) {
          printf("ERROR: in writing file %s .\n", smrfile.c_str());
          exit(EXIT_FAILURE);
        }
        write_count++;
      } else {
        currlt.p_HET = -9;
        currlt.nsnp = -9;
        smrrlts.push_back(std::move(currlt));
      }

    } else {
      long nsnp = -9;
      double pdev = -9;
      if (!heidioffFlag) {
        pdev = heidi_test_ref_new(ldinfo, ldfptr, &smrwk, ld_top, thresh_heidi, m_hetero, nsnp, static_cast<int>(maxid),
                                  ld_min, opt_hetero, sampleoverlap, theta);
      }
      if (smr) {
        outstr += (pdev >= 0 ? dtos(pdev) : "NA") + '\t' + (nsnp > 0 ? atos(nsnp + 1) : "NA") + '\n';
        if (fputs_checked(outstr.c_str(), smr)) {
          printf("ERROR: in writing file %s .\n", smrfile.c_str());
          exit(EXIT_FAILURE);
        }
        write_count++;
      } else {
        currlt.p_HET = pdev;
        currlt.nsnp = static_cast<int>(nsnp);
        smrrlts.push_back(std::move(currlt));
      }
    }
  }
  if (smr) {
    printf("Results of %ld probes have been saved in file %s.\n", write_count, smrfile.c_str());
    fclose(smr);
  } else {
    printf("Results of %ld probes have been returned.\n", smrrlts.size());
  }
}
void smr(char* outFileName, char* bFileName, char* bldFileName, char* gwasFileName, char* eqtlFileName, double maf,
         char* indilstName, char* snplstName, char* problstName, bool bFlag, double p_hetero, double ld_top,
         int m_hetero, int opt_hetero, char* indilst2remove, char* snplst2exclde, char* problst2exclde, double p_smr,
         char* refSNP, bool heidioffFlag, double heidiskipthresh, int cis_itvl, char* genelistName, int chr, int prbchr,
         const char* prbname, char* fromprbname, char* toprbname, int prbWind, int fromprbkb, int toprbkb,
         bool prbwindFlag, char* genename, int snpchr, char* snprs, char* fromsnprs, char* tosnprs, int snpWind,
         int fromsnpkb, int tosnpkb, bool snpwindFlag, bool cis_flag, double threshpsmrest, bool new_het_mth, bool opt,
         char* prbseqregion, double ld_min, bool sampleoverlap, double pmecs, int minCor, char* targetsnpproblstName,
         char* snpproblstName, double afthresh, double percenthresh) {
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
  setNbThreads(thread_num);

  bInfo bdata;
  ldInfo ldinfo;
  FILE* bld = nullptr;
  gwasData gdata;
  eqtlInfo esdata;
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
  read_esifile(&esdata, std::string(eqtlFileName) + ".esi");
  esi_man(&esdata, snplstName, chr, snpchr, snprs, fromsnprs, tosnprs, snpWind, fromsnpkb, tosnpkb, snpwindFlag, false,
          cis_itvl, prbname);
  if (snplst2exclde != nullptr) exclude_eqtl_snp(&esdata, snplst2exclde);
  if (!heidioffFlag) {
    if (bFileName) {
      read_famfile(&bdata, std::string(bFileName) + ".fam");
      if (indilstName != nullptr) keep_indi(&bdata, indilstName);
      if (indilst2remove != nullptr) remove_indi(&bdata, indilst2remove);
      read_bimfile(&bdata, std::string(bFileName) + ".bim");
      if (snplstName != nullptr) extract_snp(&bdata, snplstName);
      if (snplst2exclde != nullptr) exclude_snp(&bdata, snplst2exclde);
      allele_check(&bdata, &gdata, &esdata);
      read_bedfile(&bdata, std::string(bFileName) + ".bed");
      if (bdata._mu.empty()) calcu_mu(&bdata);
      if (maf > 0) {
        filter_snp_maf(&bdata, maf);
        update_geIndx(&bdata, &gdata, &esdata);
      }
      if (forcefrqck) {
        double prop = freq_check(&bdata, &gdata, &esdata, afthresh, percenthresh);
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
      read_ld_esifile(&ldinfo, inputname);
      ld_esi_man(&ldinfo, snplstName, snplst2exclde, chr, snprs, fromsnprs, tosnprs, snpWind, false, fromsnpkb, tosnpkb,
                 nullptr);
      if (ldinfo._esi_include.size() == 0) {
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
      std::uint64_t valnum = readuint64(bld), colNum = ldinfo._snpNum + 1;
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
      ldinfo._cols.resize(colNum);
      if (fread(&ldinfo._cols[0], sizeof(std::uint64_t), colNum, bld) != colNum) {
        printf("ERROR: File %s read failed!\n", inputname);
        exit(EXIT_FAILURE);
      }
      ldinfo._bld_mapped = mmap_file(inputname);
    }
  } else {
    allele_check(&gdata, &esdata);
    if (forcefrqck) {
      double prop = freq_check(&gdata, &esdata, afthresh, percenthresh);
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
  read_epifile(&esdata, std::string(eqtlFileName) + ".epi");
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
  read_besdfile(&esdata, std::string(eqtlFileName) + ".besd");
  if (esdata._rowid.empty() && esdata._bxz.empty()) {
    printf("ERROR: no data are included in the analysis.\n");
    exit(ERROR_EQTL_NO_DATA);
  }

  std::vector<SMRRLT> smrrlts;
  if (bFileName)
    smr_heidi_func(smrrlts, outFileName, &bdata, &gdata, &esdata, cis_itvl, heidioffFlag, heidiskipthresh, refSNP,
                   p_hetero, ld_top, m_hetero, p_smr, threshpsmrest, new_het_mth, opt, ld_min, opt_hetero,
                   sampleoverlap, pmecs, minCor, prb_snp, targetLstflg);
  else {
    smr_heidi_func(smrrlts, outFileName, &ldinfo, bld, &gdata, &esdata, cis_itvl, heidioffFlag, heidiskipthresh, refSNP,
                   p_hetero, ld_top, m_hetero, p_smr, threshpsmrest, new_het_mth, opt, ld_min, opt_hetero,
                   sampleoverlap, pmecs, minCor, prb_snp, targetLstflg);
    if (bld) {
      fclose(bld);
    }
  }
}
double heidi_test_ref_new(bInfo* bdata, SMRWK* smrwk, double ldr2_top, double threshold, int m_hetero, long& nsnp,
                          int refid, double ld_min, int opt_hetero, bool sampleoverlap, double theta) {
  // refid is the id in smrwk for the target eQTL
  VectorXd ld_v;
  MatrixXd _X;
  std::vector<int> sn_ids;
  std::string refrs = smrwk->rs[refid];
  double pthres = pchisq(threshold, 1);
  for (int i = 0; i < smrwk->zxz.size(); i++) {
    if (i == refid || smrwk->zxz[i] * smrwk->zxz[i] - threshold > 1e-6) sn_ids.push_back(i);
  }
  if (sn_ids.size() < m_hetero) {
    return -9;
  }
  update_snidx(smrwk, sn_ids, MAX_NUM_LD, "LD pruning");

  if (std::find(sn_ids.begin(), sn_ids.end(), refid) == sn_ids.end()) sn_ids.push_back(refid);
  SMRWK smrwk_heidi;
  extract_smrwk(smrwk, sn_ids, &smrwk_heidi);
  long refid_heidi = std::find(smrwk_heidi.rs.begin(), smrwk_heidi.rs.end(), refrs) - smrwk_heidi.rs.begin();

  make_XMat(bdata, smrwk_heidi.curId, _X);
  ld_calc_o2m(ld_v, refid_heidi, _X);

  if (fabs(ldr2_top - 1) > 1e-6 || ld_min > 0) {
    sn_ids.clear();
    for (int i = 0; i < smrwk_heidi.zxz.size(); i++) {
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
  refid_heidi = std::find(smrwk_heidi.rs.begin(), smrwk_heidi.rs.end(), refrs) - smrwk_heidi.rs.begin();
  int m = static_cast<int>(smrwk_heidi.bxz.size());
  std::vector<int> rm_ID1;
  MatrixXd C;
  cor_calc(C, _X);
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

  VectorXd _byz, _seyz, _bxz, _sexz, _zsxz;
  _byz.resize(sn_ids.size());
  _seyz.resize(sn_ids.size());
  _bxz.resize(sn_ids.size());
  _sexz.resize(sn_ids.size());
  _zsxz.resize(sn_ids.size());

  for (int j = 0; j < sn_ids.size(); j++) {
    _byz[j] = smrwk_heidi.byz[sn_ids[j]];
    _seyz[j] = smrwk_heidi.seyz[sn_ids[j]];
    _bxz[j] = smrwk_heidi.bxz[sn_ids[j]];
    _sexz[j] = smrwk_heidi.sexz[sn_ids[j]];
    _zsxz[j] = smrwk_heidi.zxz[sn_ids[j]];
  }

  nsnp = sn_ids.size();
  double pdev = -9;
  if (sampleoverlap) pdev = bxy_mltheter_so(_byz, _bxz, _seyz, _sexz, _zsxz, C, &nsnp, theta);
  else pdev = bxy_hetero3(_byz, _bxz, _seyz, _sexz, _zsxz, C, &nsnp);

  return pdev;
}
double heidi_test_ref_new(ldInfo* ldinfo, FILE* ldfptr, SMRWK* smrwk, double ldr2_top, double threshold, int m_hetero,
                          long& nsnp, int refid, double ld_min, int opt_hetero, bool sampleoverlap, double theta) {
  std::vector<int> sn_ids;
  std::string refrs = smrwk->rs[refid];

  double pthres = pchisq(threshold, 1);
  for (int i = 0; i < smrwk->zxz.size(); i++) {
    if (i == refid || smrwk->zxz[i] * smrwk->zxz[i] - threshold > 1e-6) sn_ids.push_back(i);
  }
  if (sn_ids.size() < m_hetero) {
    return -9;
  }
  update_snidx(smrwk, sn_ids, MAX_NUM_LD, "LD pruning");
  if (std::find(sn_ids.begin(), sn_ids.end(), refid) == sn_ids.end()) sn_ids.push_back(refid);

  SMRWK smrwk_heidi;
  extract_smrwk(smrwk, sn_ids, &smrwk_heidi);
  long refid_heidi = std::find(smrwk_heidi.rs.begin(), smrwk_heidi.rs.end(), refrs) - smrwk_heidi.rs.begin();

  fseek(ldfptr, 0L, SEEK_SET);
  int indicator = readint(ldfptr);
  std::vector<float> ld;
  fetch_ld_by_id(ldinfo, ldfptr, smrwk_heidi.curId, static_cast<int>(refid_heidi), ld);
  if (fabs(ldr2_top - 1) > 1e-6 || ld_min > 0) {
    sn_ids.clear();
    for (int i = 0; i < smrwk_heidi.zxz.size(); i++) {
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
  refid_heidi = std::find(smrwk_heidi.rs.begin(), smrwk_heidi.rs.end(), refrs) - smrwk_heidi.rs.begin();

  int m = static_cast<int>(smrwk_heidi.bxz.size());
  std::vector<int> rm_ID1;
  MatrixXd C;
  cor_calc(C, ldinfo, ldfptr, smrwk_heidi.curId, indicator);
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

  VectorXd _byz, _seyz, _bxz, _sexz, _zsxz;
  _byz.resize(sn_ids.size());
  _seyz.resize(sn_ids.size());
  _bxz.resize(sn_ids.size());
  _sexz.resize(sn_ids.size());
  _zsxz.resize(sn_ids.size());

  for (int j = 0; j < sn_ids.size(); j++) {
    _byz[j] = smrwk_heidi.byz[sn_ids[j]];
    _seyz[j] = smrwk_heidi.seyz[sn_ids[j]];
    _bxz[j] = smrwk_heidi.bxz[sn_ids[j]];
    _sexz[j] = smrwk_heidi.sexz[sn_ids[j]];
    _zsxz[j] = smrwk_heidi.zxz[sn_ids[j]];
  }
  nsnp = sn_ids.size();
  double pdev = -9;
  if (sampleoverlap) pdev = bxy_mltheter_so(_byz, _bxz, _seyz, _sexz, _zsxz, C, &nsnp, theta);
  else pdev = bxy_hetero3(_byz, _bxz, _seyz, _sexz, _zsxz, C, &nsnp);
  return pdev;
}

double heidi_test_new(ldInfo* ldinfo, FILE* ldfptr, SMRWK* smrwk, double ldr2_top, double threshold, int m_hetero,
                      long& nsnp, double ld_min, int opt_hetero, bool sampleoverlap, double theta) {
  std::vector<int> sn_ids;
  double pthres = pchisq(threshold, 1);
  for (int i = 0; i < smrwk->zxz.size(); i++) {
    if (smrwk->zxz[i] * smrwk->zxz[i] - threshold > 1e-6) sn_ids.push_back(i);
  }
  if (sn_ids.size() < m_hetero) {
    return -9;
  }
  update_snidx(smrwk, sn_ids, MAX_NUM_LD, "LD pruning");

  SMRWK smrwk_heidi;
  extract_smrwk(smrwk, sn_ids, &smrwk_heidi);
  long maxid_heidi = max_abs_id(smrwk_heidi.zxz);

  fseek(ldfptr, 0L, SEEK_SET);
  int indicator = readint(ldfptr);
  std::vector<float> ld;
  fetch_ld_by_id(ldinfo, ldfptr, smrwk_heidi.curId, static_cast<int>(maxid_heidi), ld);

  if (fabs(ldr2_top - 1) > 1e-6 || ld_min > 0) {
    sn_ids.clear();
    for (int i = 0; i < smrwk_heidi.zxz.size(); i++) {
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
  maxid_heidi = max_abs_id(smrwk_heidi.zxz);

  int m = static_cast<int>(smrwk_heidi.bxz.size());
  std::vector<int> rm_ID1;
  MatrixXd C;
  cor_calc(C, ldinfo, ldfptr, smrwk_heidi.curId, indicator);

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

  VectorXd _byz, _seyz, _bxz, _sexz, _zsxz;
  _byz.resize(sn_ids.size());
  _seyz.resize(sn_ids.size());
  _bxz.resize(sn_ids.size());
  _sexz.resize(sn_ids.size());
  _zsxz.resize(sn_ids.size());

  for (int j = 0; j < sn_ids.size(); j++) {
    _byz[j] = smrwk_heidi.byz[sn_ids[j]];
    _seyz[j] = smrwk_heidi.seyz[sn_ids[j]];
    _bxz[j] = smrwk_heidi.bxz[sn_ids[j]];
    _sexz[j] = smrwk_heidi.sexz[sn_ids[j]];
    _zsxz[j] = smrwk_heidi.zxz[sn_ids[j]];
  }
  nsnp = sn_ids.size();
  double pdev = -9;
  if (sampleoverlap) pdev = bxy_mltheter_so(_byz, _bxz, _seyz, _sexz, _zsxz, C, &nsnp, theta);
  else pdev = bxy_hetero3(_byz, _bxz, _seyz, _sexz, _zsxz, C, &nsnp);
  return pdev;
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
  std::string probid = prbifo->probeId;
  long probbp = prbifo->bp;
  long probchr = prbifo->probechr;
  long cisuperBounder = probbp + cis_itvl;
  long cislowerBounder = ((probbp - cis_itvl > 0) ? (probbp - cis_itvl) : 0);

  for (int l = 0; l < snpinfo.size(); l++) {
    if (fabs(snpinfo[l].se + 9) > 1e-6) {
      double zsxz = snpinfo[l].beta / snpinfo[l].se;
      double pxz = pchisq(zsxz * zsxz, 1);

      if (!(snpinfo[l].snpchr == probchr && snpinfo[l].bp <= cisuperBounder && snpinfo[l].bp >= cislowerBounder) &&
          pxz <= transThres) {
        std::uint64_t transNum = 0;
        int curChr = snpinfo[l].snpchr;
        std::string chckstr =
            std::string(snpinfo[l].snprs) + ":" + std::string(snpinfo[l].a1) + ":" + std::string(snpinfo[l].a2);
        rsa_map.insert(std::pair<std::string, int>(chckstr, rsNum));
        if (rsNum < rsa_map.size()) {
          slct_idx.push_back(l);
          rsNum = rsa_map.size();
          transNum++;
        }

        long transbp = snpinfo[l].bp;
        long translowerBounder = ((transbp - trans_itvl > 0) ? (transbp - trans_itvl) : 0);
        long transuperBounder = transbp + trans_itvl;
        bool extended = false;
        bool merged = false;

        int startptr = l - 1;
        while (startptr >= 0 && curChr == snpinfo[startptr].snpchr && transbp - snpinfo[startptr].bp <= trans_itvl) {
          if (fabs(snpinfo[startptr].se + 9) > 1e-6) {
            translowerBounder = snpinfo[startptr].bp;
            if (rightbound.size() > 0 && translowerBounder <= rightbound[rightbound.size() - 1] &&
                regionChr[rightbound.size() - 1] == snpinfo[startptr].snpchr)  // trans region merges
            {
              merged = true;
              transNum = transNum + snpNumPerRegion[snpNumPerRegion.size() - 1];
              break;
            }
            if (snpinfo[startptr].snpchr == probchr && translowerBounder <= cisuperBounder &&
                translowerBounder >= cislowerBounder)  // trans touches cis region
            {
              break;
            }
            std::string chckstr = std::string(snpinfo[startptr].snprs) + ":" + std::string(snpinfo[startptr].a1) + ":" +
                                  std::string(snpinfo[startptr].a2);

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
        while (startptr < snpinfo.size() && curChr == snpinfo[startptr].snpchr &&
               snpinfo[startptr].bp - transbp <= trans_itvl) {
          if (fabs(snpinfo[startptr].se + 9) > 1e-6) {
            transuperBounder = snpinfo[startptr].bp;
            if (snpinfo[startptr].snpchr == probchr && transuperBounder >= cislowerBounder &&
                transuperBounder <= cisuperBounder)  // trans touches cis region
            {
              break;

            } else {
              std::string chckstr = std::string(snpinfo[startptr].snprs) + ":" + std::string(snpinfo[startptr].a1) +
                                    ":" + std::string(snpinfo[startptr].a2);
              rsa_map.insert(std::pair<std::string, int>(chckstr, rsNum));
              if (rsNum < rsa_map.size()) {
                slct_idx.push_back(startptr);
                rsNum = rsa_map.size();
                transNum++;
                double zsxz_tmp = snpinfo[startptr].beta / snpinfo[startptr].se;
                double pxz_tmp = pchisq(zsxz_tmp * zsxz_tmp, 1);
                if (pxz_tmp < transThres)  // trans region extends
                {
                  extended = true;
                  transbp = snpinfo[startptr].bp;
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
    if (snpNumPerRegion.size() > 0) {
      for (int h = 0; h < snpNumPerRegion.size(); h++) {
        logstr += "<" + atos(regionChr[h]) + "," + atos(leftbound[h]) + "," + atos(rightbound[h]) + "," +
                  atos(snpNumPerRegion[h]) + ">\t";
      }
    } else logstr += "<>\t";
  }
}
int max_zsmr_id(SMRWK* smrwk, double p_smr) {
  printf("selecting candidiate instrument ...\n");
  std::vector<int> z_candid;
  for (int i = 0; i < smrwk->bxz.size(); i++) {
    double zxz = smrwk->bxz[i] / smrwk->sexz[i];
    double pxz = pchisq(zxz * zxz, 1);
    if (pxz <= p_smr) z_candid.push_back(i);
  }
  printf("%ld eQTLs found in this region that passed a p value threshold %e.\n", z_candid.size(), p_smr);

  int id = -9, idzx = -9;
  double mzxz2 = -9, mzxy2 = -9;
  for (int cid : z_candid) {
    double zxz = smrwk->bxz[cid] / smrwk->sexz[cid];
    double zyz = smrwk->byz[cid] / smrwk->seyz[cid];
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
      printf("SNP %s is the top eQTL and the top SMR as well.\n", smrwk->rs[id].c_str());
    } else {
      printf("SNP %s is the top eQTL and SNP %s is the top SMR. We pick up SNP %s as the instrument.\n",
             smrwk->rs[idzx].c_str(), smrwk->rs[id].c_str(), smrwk->rs[id].c_str());
    }

  } else {
    printf("NO eQTLs found in this region that passed a p value threshold %e.\n", p_smr);
  }
  return (id);
}

void smr_heidi_trans_region_func(std::vector<SMRRLT>& smrrlts, char* outFileName, bInfo* bdata, gwasData* gdata,
                                 eqtlInfo* esdata, int cis_itvl, int trans_itvl, double p_trans, bool heidioffFlag,
                                 const char* refSNP, double p_hetero, double ld_top, int m_hetero, double p_smr,
                                 double threshpsmrest, bool new_heidi_mth, bool opt, double ld_min, int opt_hetero) {
  bool sampleoverlap = false;
  double theta = 0;
  // select trans-eQTL using --peqtl-trans. run SMR analysis using --peqtl-smr.
  std::uint64_t probNum = esdata->_include.size();
  double thresh_heidi = chi_val(1, p_hetero);
  VectorXd _byz, _seyz, _bxz, _sexz, _zsxz, ld_v, zsxz;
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
    if (fputs_checked(outstr.c_str(), smr)) {
      printf("ERROR: error in writing file %s .\n", smrfile.c_str());
      exit(EXIT_FAILURE);
    }
  } else {
    smrrlts.clear();
  }

  std::vector<info4trans> snpinfo;
  SMRWK smrwk;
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
    int i = esdata->_include[ii];

    probeinfolst prbifo;
    prbifo.bp = esdata->_epi_bp[i];
    prbifo.probechr = esdata->_epi_chr[i];
    strcpy2(&prbifo.probeId, esdata->_epi_prbID[i]);
    strcpy2(&prbifo.genename, esdata->_epi_gene[i]);
    prbifo.orien = esdata->_epi_orien[i];

    snpinfo.clear();

    if (esdata->_rowid.empty()) {
      for (std::size_t j = 0; j < esdata->_esi_include.size(); ++j) {
        if (fabs(esdata->_sexz[i][j] + 9) > 1e-6) {
          if (gdata->seyz[j] + 9 > 1e-6 &&
              (esdata->_esi_chr[j] != prbifo.probechr ||
               (esdata->_esi_chr[j] == prbifo.probechr && ABS(prbifo.bp - esdata->_esi_bp[j]) > cis_itvl))) {
            info4trans snpinfotmp;
            strcpy2(&snpinfotmp.snprs, esdata->_esi_rs[j]);
            snpinfotmp.snpchr = esdata->_esi_chr[j];
            snpinfotmp.bp = esdata->_esi_bp[j];
            snpinfotmp.gd = j;
            strcpy2(&snpinfotmp.a1, esdata->_esi_allele1[j]);
            strcpy2(&snpinfotmp.a2, esdata->_esi_allele2[j]);
            if (!heidioffFlag) snpinfotmp.freq = bdata->_mu[bdata->_include[j]] / 2;
            else snpinfotmp.freq = esdata->_esi_freq[j];
            snpinfotmp.beta = esdata->_bxz[i][j];
            snpinfotmp.se = esdata->_sexz[i][j];
            snpinfotmp.byz = gdata->byz[j];
            snpinfotmp.seyz = gdata->seyz[j];
            snpinfotmp.pyz = gdata->pvalue[j];

            snpinfo.push_back(snpinfotmp);
          }
        }
      }

    } else {
      std::uint64_t beta_start = esdata->_cols[i << 1];
      std::uint64_t se_start = esdata->_cols[1 + (i << 1)];
      std::uint64_t numsnps = se_start - beta_start;
      for (int j = 0; j < numsnps; j++) {
        // rowid in sparse is not ordered if there are trans region. because when we get trans-eQTL, we would reverse to
        // get the SNPs in trans-region.
        //  it brings me a lot of trouble. I should have sorted the ids after sparse extraction of each probe.
        int ge_rowid = esdata->_rowid[beta_start + j];
        if (gdata->seyz[ge_rowid] + 9 > 1e-6 && (esdata->_esi_chr[ge_rowid] != prbifo.probechr ||
                                                 (esdata->_esi_chr[ge_rowid] == prbifo.probechr &&
                                                  ABS(prbifo.bp - esdata->_esi_bp[ge_rowid]) > cis_itvl))) {
          info4trans snpinfotmp;
          snpinfotmp.beta = esdata->_val[beta_start + j];
          snpinfotmp.se = esdata->_val[se_start + j];
          strcpy2(&snpinfotmp.snprs, esdata->_esi_rs[ge_rowid]);
          snpinfotmp.snpchr = esdata->_esi_chr[ge_rowid];
          snpinfotmp.bp = esdata->_esi_bp[ge_rowid];
          snpinfotmp.gd = ge_rowid;  // save snp id of the raw datastruct
          strcpy2(&snpinfotmp.a1, esdata->_esi_allele1[ge_rowid]);
          strcpy2(&snpinfotmp.a2, esdata->_esi_allele2[ge_rowid]);
          if (!heidioffFlag) snpinfotmp.freq = bdata->_mu[bdata->_include[ge_rowid]] / 2;
          else snpinfotmp.freq = esdata->_esi_freq[ge_rowid];
          snpinfotmp.byz = gdata->byz[ge_rowid];
          snpinfotmp.seyz = gdata->seyz[ge_rowid];
          snpinfotmp.pyz = gdata->pvalue[ge_rowid];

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
      printf("WARNING: no trans-eQTL for probe %s at the p-value threshold %e.\n", prbifo.probeId, p_trans);
    }
    int statidx = 0;
    for (int jj = 0; jj < snpNumPerRegion.size(); jj++) {
      init_smr_wk(&smrwk);
      smrwk.cur_prbidx = i;
      smrwk.cur_chr = prbifo.probechr;
      long maxid = -9;
      for (int k = 0; k < snpNumPerRegion[jj]; k++) {
        int idx = statidx + k;
        smrwk.bxz.push_back(snpinfo[slct_idx[idx]].beta);
        smrwk.sexz.push_back(snpinfo[slct_idx[idx]].se);
        smrwk.zxz.push_back(snpinfo[slct_idx[idx]].beta / snpinfo[slct_idx[idx]].se);
        smrwk.byz.push_back(snpinfo[slct_idx[idx]].byz);
        smrwk.seyz.push_back(snpinfo[slct_idx[idx]].seyz);
        smrwk.pyz.push_back(snpinfo[slct_idx[idx]].pyz);
        smrwk.curId.push_back(snpinfo[slct_idx[idx]].gd);  // save snp id of the raw datastruct
        smrwk.rs.emplace_back(snpinfo[slct_idx[idx]].snprs);
        smrwk.snpchrom.push_back(snpinfo[slct_idx[idx]].snpchr);
        smrwk.allele1.emplace_back(snpinfo[slct_idx[idx]].a1);
        smrwk.allele2.emplace_back(snpinfo[slct_idx[idx]].a2);
        if ((refSNP != nullptr && snpinfo[slct_idx[idx]].snprs == std::string(refSNP))) maxid = (smrwk.rs.size() - 1);
        smrwk.bpsnp.push_back(snpinfo[slct_idx[idx]].bp);
        smrwk.freq.push_back(snpinfo[slct_idx[idx]].freq);
      }
      statidx += snpNumPerRegion[jj];
      if (refSNP != nullptr && maxid == -9) {
        printf("WARNING: can't find target SNP %s for probe %s.\n", refSNP, prbifo.probeId);
        continue;
      }
      if (smrwk.bxz.size() == 0) {
        printf("WARNING: no SNP fetched for probe %s.\n", prbifo.probeId);
        continue;
      }
      Map<VectorXd> ei_bxz(&smrwk.bxz[0], smrwk.bxz.size());
      Map<VectorXd> ei_sexz(&smrwk.sexz[0], smrwk.sexz.size());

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
            pxz_val, p_smr, prbifo.probeId);
        continue;
      } else {
        printf("Analysing probe %s...\n", prbifo.probeId);
      }
      double bxy_val = smrwk.byz[maxid] / smrwk.bxz[maxid];
      double sexy_val = sqrt((smrwk.seyz[maxid] * smrwk.seyz[maxid] * smrwk.bxz[maxid] * smrwk.bxz[maxid] +
                              smrwk.sexz[maxid] * smrwk.sexz[maxid] * smrwk.byz[maxid] * smrwk.byz[maxid]) /
                             (smrwk.bxz[maxid] * smrwk.bxz[maxid] * smrwk.bxz[maxid] * smrwk.bxz[maxid]));
      double chisqxy = bxy_val * bxy_val / (sexy_val * sexy_val);
      double pxy_val = pchisq(chisqxy, 1);  //   double pxy=chi_prob(1,chisqxy); //works
      SMRRLT currlt;
      if (smr) {
        outstr = atos(prbifo.probeId) + '\t' + atos(prbifo.probechr) + '\t' + atos(prbifo.genename) + '\t' +
                 atos(prbifo.bp) + '\t' + atos(regionChr[jj]) + '\t' + atos(leftbound[jj]) + '\t' +
                 atos(rightbound[jj]) + '\t' + smrwk.rs[maxid] + '\t' + atos(smrwk.snpchrom[maxid]) + '\t' +
                 atos(smrwk.bpsnp[maxid]) + '\t' + smrwk.allele1[maxid] + '\t' + smrwk.allele2[maxid] + '\t' +
                 atos(smrwk.freq[maxid]) + '\t';
        outstr += atos(smrwk.byz[maxid]) + '\t' + atos(smrwk.seyz[maxid]) + '\t' + dtos(smrwk.pyz[maxid]) + '\t';
        outstr += atos(smrwk.bxz[maxid]) + '\t' + atos(smrwk.sexz[maxid]) + '\t' + dtos(pxz_val) + '\t';
        outstr += atos(bxy_val) + '\t' + atos(sexy_val) + '\t' + dtos(pxy_val) + '\t';

      } else {
        currlt.ProbeID = prbifo.probeId;
        currlt.ProbeChr = prbifo.probechr;
        currlt.Gene = prbifo.genename;
        currlt.Probe_bp = prbifo.bp;
        currlt.Orien = prbifo.orien;
        currlt.SNP = smrwk.rs[maxid];
        currlt.SNP_Chr = smrwk.snpchrom[maxid];
        currlt.SNP_bp = smrwk.bpsnp[maxid];
        currlt.A1 = smrwk.allele1[maxid];
        currlt.A2 = smrwk.allele2[maxid];
        currlt.Freq = smrwk.freq[maxid];
        currlt.b_GWAS = smrwk.byz[maxid];
        currlt.se_GWAS = smrwk.seyz[maxid];
        currlt.p_GWAS = smrwk.pyz[maxid];
        currlt.b_eQTL = smrwk.bxz[maxid];
        currlt.se_eQTL = smrwk.sexz[maxid];
        currlt.p_eQTL = pxz_val;
        currlt.b_SMR = bxy_val;
        currlt.se_SMR = sexy_val;
        currlt.p_SMR = pxy_val;
      }
      if (heidioffFlag || pxy_val > threshpsmrest) {
        printf(
            "INFO: the HEIDI test for probe %s is skipped because HEIDI test is turned off by the --heidi-off option "
            "or p_SMR does not pass the %e threshold.\n",
            prbifo.probeId, threshpsmrest);
        if (smr) {
          outstr += std::string("NA") + '\t' + std::string("NA") + '\n';
          if (fputs_checked(outstr.c_str(), smr)) {
            printf("ERROR: in writing file %s .\n", smrfile.c_str());
            exit(EXIT_FAILURE);
          }
          write_count++;
        } else {
          currlt.p_HET = -9;
          currlt.nsnp = -9;
          smrrlts.push_back(std::move(currlt));
        }

      } else {
        long nsnp = -9;
        double pdev = -9;
        if (!heidioffFlag) {
          if (new_heidi_mth)
            pdev = heidi_test_ref_new(bdata, &smrwk, ld_top, thresh_heidi, m_hetero, nsnp, static_cast<int>(maxid),
                                      ld_min, opt_hetero, sampleoverlap, theta);
          else pdev = heidi_test(bdata, &smrwk, maxid, ld_top, thresh_heidi, m_hetero, nsnp);
        }
        if (smr) {
          outstr += (pdev > 0 ? dtos(pdev) : "NA") + '\t' + (nsnp > 0 ? atos(nsnp + 1) : "NA") + '\n';
          if (fputs_checked(outstr.c_str(), smr)) {
            printf("ERROR: in writing file %s .\n", smrfile.c_str());
            exit(EXIT_FAILURE);
          }
          write_count++;
        } else {
          currlt.p_HET = pdev;
          currlt.nsnp = static_cast<int>(nsnp);
          smrrlts.push_back(std::move(currlt));
        }
      }
    }
    free_snplist(snpinfo);
    free2(&prbifo.genename);
    free2(&prbifo.probeId);
  }
  if (smr) {
    printf("Results of %ld probes have been saved in file %s.\n", write_count, smrfile.c_str());
    fclose(smr);
  } else {
    printf("Results of %ld probes have been returned.\n", smrrlts.size());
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
                      double ld_min, double afthresh, double percenthresh) {
  setNbThreads(thread_num);
  if (ld_min > ld_top) {
    printf("ERROR: --ld-min %f is larger than --ld-top %f.\n", ld_min, ld_top);
    exit(EXIT_FAILURE);
  }
  bInfo bdata;
  gwasData gdata;
  eqtlInfo esdata;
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
  read_esifile(&esdata, std::string(eqtlFileName) + ".esi");
  esi_man(&esdata, snplstName, chr, snpchr, snprs, fromsnprs, tosnprs, snpWind, fromsnpkb, tosnpkb, snpwindFlag, false,
          0, prbname);
  if (snplst2exclde != nullptr) exclude_eqtl_snp(&esdata, snplst2exclde);
  if (!heidioffFlag) {
    read_famfile(&bdata, std::string(bFileName) + ".fam");
    if (indilstName != nullptr) keep_indi(&bdata, indilstName);
    if (indilst2remove != nullptr) remove_indi(&bdata, indilst2remove);
    read_bimfile(&bdata, std::string(bFileName) + ".bim");
    if (snplstName != nullptr) extract_snp(&bdata, snplstName);
    if (snplst2exclde != nullptr) exclude_snp(&bdata, snplst2exclde);
    allele_check(&bdata, &gdata, &esdata);
    read_bedfile(&bdata, std::string(bFileName) + ".bed");
    if (bdata._mu.empty()) calcu_mu(&bdata);
    if (maf > 0) {
      filter_snp_maf(&bdata, maf);
      update_geIndx(&bdata, &gdata, &esdata);
    }
    if (forcefrqck) {
      double prop = freq_check(&bdata, &gdata, &esdata, afthresh, percenthresh);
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
    if (forcefrqck) {
      double prop = freq_check(&gdata, &esdata, afthresh, percenthresh);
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
  read_epifile(&esdata, std::string(eqtlFileName) + ".epi");
  epi_man(&esdata, problstName, genelistName, chr, prbchr, prbname, fromprbname, toprbname, prbWind, fromprbkb, toprbkb,
          prbwindFlag, genename);
  if (problst2exclde != nullptr) exclude_prob(&esdata, problst2exclde);
  read_besdfile(&esdata, std::string(eqtlFileName) + ".besd");
  if (esdata._rowid.empty() && esdata._bxz.empty()) {
    printf("No data included in the analysis.\n");
    exit(EXIT_FAILURE);
  }
  std::vector<SMRRLT> smrrlts;
  smr_heidi_trans_region_func(smrrlts, outFileName, &bdata, &gdata, &esdata, cis_itvl, trans_itvl, p_trans,
                              heidioffFlag, refSNP, p_hetero, ld_top, m_hetero, p_smr, threshpsmrest, new_het_mth, opt,
                              ld_min, opt_hetero);
}


}  // namespace SMRDATA
