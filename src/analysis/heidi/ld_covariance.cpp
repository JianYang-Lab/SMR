#include "analysis/heidi/ld_covariance.hpp"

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

extern int MAX_NUM_LD;

namespace smr {

void make_x_mat(BedData* bdata, std::vector<std::uint32_t>& snpids, MatrixXd& X, bool minus_2p) {
  // Eigen is column-major by default. here row of X is individual, column of X is SNP.
  const std::size_t snp_size = snpids.size();
  const std::size_t keep_size = bdata->keep_.size();
  X.resize(keep_size, snp_size);
  const bool use_packed = bdata->has_packed_bed();
  #pragma omp parallel for
  for (std::size_t i = 0; i < snp_size; ++i) {
    const int snp_idx = bdata->include_[snpids[i]];
    const bool flip = (bdata->allele1_[snp_idx] != bdata->ref_a_[snp_idx]);
    const double mu = bdata->mu_[snp_idx];
    double* col_out = X.col(static_cast<Eigen::Index>(i)).data();
    if (use_packed) {
      const std::uint8_t* packed =
          bdata->packed_bed_.data() + static_cast<std::size_t>(snp_idx) * bdata->packed_bytes_per_snp_;
      const double sub = minus_2p ? mu : 0.0;
      const double lut[4] = {
          (flip ? 0.0 : 2.0) - sub,
          mu - sub,
          1.0 - sub,
          (flip ? 2.0 : 0.0) - sub,
      };
      for (std::size_t j = 0; j < keep_size; ++j) {
        const int indi_idx = bdata->keep_[j];
        const unsigned int code = (packed[indi_idx >> 2] >> (2 * (indi_idx & 3))) & 0x3U;
        col_out[j] = lut[code];
      }
    } else {
      const auto& snp_row1 = bdata->snp_1_[snp_idx];
      const auto& snp_row2 = bdata->snp_2_[snp_idx];
      for (std::size_t j = 0; j < keep_size; ++j) {
        const int indi_idx = bdata->keep_[j];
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
void cor_calc(MatrixXd& LD, LdData* ldinfo, FILE* ldfprt, const std::vector<std::uint32_t>& curId, int indicator) {
  LD.resize(curId.size(), curId.size());
  const std::uint64_t valSTART =
      RESERVEDUNITS * sizeof(int) + sizeof(std::uint64_t) + (ldinfo->snp_num_ + 1) * sizeof(std::uint64_t);
  const bool use_mmap = ldinfo->bld_mapped_.valid();
  const std::size_t mapped_size = use_mmap ? ldinfo->bld_mapped_.size() : 0;

  for (std::size_t i = 0; i < curId.size(); ++i) {
    LD(i, i) = 1;
    const int id1 = ldinfo->esi_include_[curId[i]];

    for (std::size_t j = i + 1; j < curId.size(); ++j) {
      const int id2 = ldinfo->esi_include_[curId[j]];
      const std::uint64_t elem_offset = (id1 > id2)
                                            ? (ldinfo->cols_[id2] + static_cast<std::uint64_t>(id1 - id2 - 1))
                                            : (ldinfo->cols_[id1] + static_cast<std::uint64_t>(id2 - id1 - 1));
      const std::uint64_t byte_offset = elem_offset * sizeof(float) + valSTART;
      float raw_ld = 0.0f;
      if (use_mmap && elem_offset <= (mapped_size - valSTART) / sizeof(float) &&
          byte_offset + sizeof(float) <= mapped_size) {
        raw_ld = ldinfo->bld_mapped_.read_from<float>(static_cast<std::size_t>(byte_offset));
      } else {
        if (fseek(ldfprt, static_cast<long>(byte_offset), SEEK_SET) != 0) {
          printf("ERROR: File seek failed!\n");
          exit(EXIT_FAILURE);
        }
        raw_ld = readfloat(ldfprt);
      }
      double ld_val = indicator ? sqrt(raw_ld) : static_cast<double>(raw_ld);
      if (ldinfo->esi_gd_[id1] != ldinfo->esi_gd_[id2]) {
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

}  // namespace smr
