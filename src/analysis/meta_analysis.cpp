#include "analysis/meta_analysis.h"

#include <cmath>
#include <cstddef>
#include <cstdio>
#include <vector>

#include "infra/comm_func.hpp"
#include "infra/distributions.hpp"
#include "linalg/DenseSolvers.h"
#include "linalg/ExecutionContext.hpp"

using namespace comm_func;
using namespace distributions;

namespace smr {

namespace {

void inverse_V(MatrixXd& Vi, bool& determinant_zero, int num_threads) {
  const gcta_linalg::ExecutionContext context{num_threads};
  const gcta_linalg::SymmetricEigenResult decomposed = gcta_linalg::symmetric_eigen(context, Vi);
  VectorXd eval = decomposed.eigenvalues_;
  for (int i = 0; i < eval.size(); i++) {
    if (fabs(eval(i)) < 1e-6) {
      determinant_zero = true;
      eval(i) = 0;
    } else {
      eval(i) = 1.0 / eval(i);
    }
  }
  Vi = decomposed.eigenvectors_ * DiagonalMatrix<double, Dynamic, Dynamic>(eval) *
       decomposed.eigenvectors_.transpose();
}

bool pcc(MatrixXd& PCC, float* buffer_beta, float* buffer_se, long snpnum, long cohortnum, double pmecs, int nmecs) {
  // pearson correlation with pairwise.complete.obs
  double zmecs = qchisq(pmecs, 1);
  std::vector<double> beta1, beta2;
  std::vector<int> pairsNoCor1, pairsNoCor2;
  double sumcor = 0.0;
  int pairHasCorNUm = 0;
  for (int i = 0; i < cohortnum; i++)
    for (int j = i + 1; j < cohortnum; j++) {
      beta1.clear();
      beta2.clear();
      for (int k = 0; k < snpnum; k++) {
        double sei = buffer_se[i * snpnum + k];
        double betai = buffer_beta[i * snpnum + k];
        double sej = buffer_se[j * snpnum + k];
        double betaj = buffer_beta[j * snpnum + k];
        if (fabs(sei + 9) > 1e-6 && fabs(sej + 9) > 1e-6) {
          double zi = betai / sei;
          double zj = betaj / sej;
          zi *= zi;
          zj *= zj;
          if (zi < zmecs && zj < zmecs) {
            beta1.push_back(betai);
            beta2.push_back(betaj);
          }
        }
      }
      if (beta1.size() < nmecs) {
        pairsNoCor1.push_back(i);
        pairsNoCor2.push_back(j);
        PCC(i, j) = PCC(j, i) = 0;
      } else {
        double corrtmp = cor(beta1, beta2);
        sumcor += corrtmp;
        PCC(i, j) = PCC(j, i) = corrtmp;
        pairHasCorNUm++;
      }
    }
  if (pairsNoCor1.size() > 0) {
    if (pairHasCorNUm == 0) {
      return false;
    }
    double corMean = sumcor / pairHasCorNUm;
    for (int i = 0; i < pairsNoCor1.size(); i++) {
      int p1 = pairsNoCor1[i];
      int p2 = pairsNoCor2[i];
      PCC(p1, p2) = PCC(p2, p1) = corMean;
    }
  }
  for (int i = 0; i < cohortnum; i++) PCC(i, i) = 1;
  return true;
}
void subMatrix_symm(MatrixXd& to, MatrixXd& from, std::vector<int>& idx) {
  long num = idx.size();
  to.resize(num, num);
  for (int i = 0; i < num; i++)
    for (int j = i; j < num; j++) to(i, j) = to(j, i) = from(idx[i], idx[j]);
}

}  // namespace

bool mecs_per_prob(float* buffer_beta, float* buffer_se, long snpnum, long cohortnum, double pmecs,
                   std::vector<int>& noninvertible, std::vector<int>& negativedeno, int nmecs, int num_threads) {
  MatrixXd Corr(cohortnum, cohortnum);
  bool enoughsnp = pcc(Corr, buffer_beta, buffer_se, snpnum, cohortnum, pmecs, nmecs);
  if (!enoughsnp) return false;

  #pragma omp parallel
  {
    std::vector<int> noninvertible_th, negativedeno_th;
    #pragma omp for nowait
    for (int j = 0; j < snpnum; j++) {
      std::vector<double> ses, betas;
      std::vector<int> keep;
      MatrixXd Corr_work;
      int nmiss = 0, miss = 0;
      for (int k = 0; k < cohortnum; k++) {
        double se = buffer_se[k * snpnum + j];
        double beta = buffer_beta[k * snpnum + j];
        buffer_se[k * snpnum + j] = -9;
        if (fabs(se + 9) > 1e-6) {
          ses.push_back(se);
          betas.push_back(beta);
          keep.push_back(k);
          nmiss++;
        } else {
          miss++;
        }
      }

      if (nmiss == 1) {
        buffer_beta[j] = betas[0];
        buffer_se[j] = ses[0];
      } else if (nmiss > 1) {
        if (nmiss < cohortnum) subMatrix_symm(Corr_work, Corr, keep);
        else if (nmiss == cohortnum) Corr_work = Corr;
        else {
          printf("Can't happen. I can guarantee!\n");
        }
        VectorXd sev(ses.size());
        for (int k = 0; k < ses.size(); k++) sev(k) = ses[k];
        MatrixXd W = sev * sev.transpose();
        W = W.array() * Corr_work.array();
        bool determinant_zero = false;
        inverse_V(W, determinant_zero, num_threads);
        if (determinant_zero) noninvertible_th.push_back(j);
        double deno = W.sum();
        if (deno <= 0) {
          negativedeno_th.push_back(j);
        } else {
          VectorXd colsum = W.colwise().sum();
          double numerator = 0.0;
          for (int k = 0; k < betas.size(); k++) numerator += colsum(k) * betas[k];
          buffer_beta[j] = numerator / deno;
          buffer_se[j] = 1 / sqrt(deno);
        }
      }
    }
    #pragma omp critical
    {
      noninvertible.insert(noninvertible.end(), noninvertible_th.begin(), noninvertible_th.end());
      negativedeno.insert(negativedeno.end(), negativedeno_th.begin(), negativedeno_th.end());
    }
  }
  return true;
}
void meta_per_prob(float* buffer_beta, float* buffer_se, long snpnum, long cohortnum) {
  #pragma omp parallel for
  for (size_t j = 0; j < snpnum; j++) {
    double numerator = 0.0;
    double deno = 0.0;
    int nmiss = 0;
    for (int k = 0; k < cohortnum; k++) {
      double se = buffer_se[k * snpnum + j];
      double beta = buffer_beta[k * snpnum + j];
      buffer_se[k * snpnum + j] = -9;
      if (fabs(se + 9) > 1e-6) {
        double tmp2 = se * se;
        deno += 1 / tmp2;
        numerator += beta / tmp2;
        nmiss++;
      }
    }
    if (nmiss > 0) {
      buffer_beta[j] = numerator / deno;
      buffer_se[j] = 1 / sqrt(deno);
    }
  }
}

}  // namespace smr
