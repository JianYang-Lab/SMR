// BESD meta-analysis and MeCS combination.

#include "meta.h"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <map>
#include <string>
#include <utility>
#include <vector>

#include "infra/comm_func.hpp"
#include "data/summary/epi_esi_reader.hpp"
#include "SMR_data.hpp"
#include "infra/distributions.hpp"
#include "infra/string_utils.hpp"
#include "linalg/DenseSolvers.h"
#include "linalg/ExecutionContext.hpp"

using namespace comm_func;
using namespace distributions;
using namespace string_utils;

namespace smr {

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

void combine_epi(std::vector<smr_probeinfo>& probeinfo, std::vector<std::string>& besds,
                 std::vector<std::uint64_t>& nprb, char* problstName, char* problst2exclde, char* genelistName, int chr,
                 int prbchr, const char* prbname, char* fromprbname, char* toprbname, int prbWind, int fromprbkb,
                 int toprbkb, bool prbwindFlag, char* genename) {
  long counter = 0;
  std::map<std::string, int> prb_map;
  std::map<std::string, int> prbbp_map;
  std::map<std::string, int>::iterator iter;
  nprb.clear();
  char inputname[FNAMESIZE];
  for (int i = 0; i < besds.size(); i++) {
    EqtlData etmp;
    memcpy(inputname, besds[i].c_str(), besds[i].length() + 1);
    char* suffix = inputname + besds[i].length();
    memcpy(suffix, ".epi", 5);
    read_epi_file(&etmp, inputname);
    epi_man(&etmp, problstName, genelistName, chr, prbchr, prbname, fromprbname, toprbname, prbWind, fromprbkb, toprbkb,
            prbwindFlag, genename);
    if (problst2exclde != nullptr) exclude_prob(&etmp, problst2exclde);
    nprb.push_back(etmp.prob_num_);
    for (int jj = 0; jj < etmp.include_.size(); jj++) {
      int j = etmp.include_[jj];
      std::string crsbpstr = etmp.epi_prb_id_[j] + ":" + atos(etmp.epi_bp_[j]);
      prb_map.insert(std::pair<std::string, int>(etmp.epi_prb_id_[j].c_str(), counter));
      prbbp_map.insert(std::pair<std::string, int>(crsbpstr.c_str(), counter));
      if (prb_map.size() != prbbp_map.size()) {
        printf("ERROR: inconsistent physical position of probe %s  in different .epi files.\n",
               etmp.epi_prb_id_[j].c_str());
        exit(EXIT_FAILURE);
      }

      if (counter < prb_map.size()) {
        smr_probeinfo probinfotmp;
        counter = prb_map.size();
        probinfotmp.probechr_ = etmp.epi_chr_[j];
        strcpy2(&probinfotmp.probe_id_, etmp.epi_prb_id_[j]);
        probinfotmp.bp_ = etmp.epi_bp_[j];
        probinfotmp.gd_ = etmp.epi_gd_[j];
        strcpy2(&probinfotmp.genename_, etmp.epi_gene_[j]);
        probinfotmp.orien_ = etmp.epi_orien_[j];
        probinfotmp.bfilepath_ = nullptr;
        probinfotmp.esdpath_ = nullptr;
        probinfotmp.ptr_ = new int[besds.size()];
        for (int k = 0; k < besds.size(); k++) {
          if (i == k) {
            probinfotmp.ptr_[k] = j;
          } else {
            probinfotmp.ptr_[k] = -9;
          }
        }
        probeinfo.push_back(probinfotmp);

      } else {
        iter = prb_map.find(etmp.epi_prb_id_[j]);
        if (iter != prb_map.end()) {
          probeinfo[iter->second].ptr_[i] = j;  // probeinfo with prb_map
        }
      }
    }
  }
  printf("A total %ld probes to be included from %ld epi files.\n", probeinfo.size(), besds.size());
}
void combine_esi(std::vector<smr_snpinfo>& snpinfo, std::vector<std::string>& besds, std::vector<std::uint64_t>& nsnp,
                 char* snplstName, char* snplst2exclde, int chr, int snpchr, char* snprs, char* fromsnprs,
                 char* tosnprs, int snpWind, int fromsnpkb, int tosnpkb, bool smpwindFlag) {
  long ex_counter = 0;
  snpinfo.clear();
  std::vector<std::string> ex_snp;
  std::map<std::string, int> in_map;
  std::map<std::string, int> ex_map;
  std::map<std::string, int>::iterator iter;
  nsnp.clear();
  char inputname[FNAMESIZE];
  printf("\nPerforming allele checking....\n");
  for (int i = 0; i < besds.size(); i++) {
    EqtlData etmp;
    memcpy(inputname, besds[i].c_str(), besds[i].length() + 1);
    char* suffix = inputname + besds[i].length();
    memcpy(suffix, ".esi", 5);
    read_esi_file(&etmp, inputname);
    esi_man(&etmp, snplstName, chr, snpchr, snprs, fromsnprs, tosnprs, snpWind, fromsnpkb, tosnpkb, smpwindFlag, false,
            0, nullptr);
    if (snplst2exclde != nullptr) exclude_eqtl_snp(&etmp, snplst2exclde);

    nsnp.push_back(etmp.snp_num_);
    for (int jj = 0; jj < etmp.esi_include_.size(); jj++) {
      int j = etmp.esi_include_[jj];
      if (ex_map.size() > 0) {
        iter = ex_map.find(etmp.esi_rs_[j]);
        if (iter != ex_map.end()) continue;
      }

      iter = in_map.find(etmp.esi_rs_[j]);
      if (iter == in_map.end()) {
        in_map.insert(
            std::pair<std::string, int>(etmp.esi_rs_[j].c_str(), snpinfo.size()));  // the second is snpinfo id

        smr_snpinfo snpinfotmp;
        snpinfotmp.snpchr_ = etmp.esi_chr_[j];
        strcpy2(&snpinfotmp.snprs_, etmp.esi_rs_[j]);
        snpinfotmp.bp_ = etmp.esi_bp_[j];
        snpinfotmp.gd_ = etmp.esi_gd_[j];
        strcpy2(&snpinfotmp.a1_, etmp.esi_allele1_[j]);
        strcpy2(&snpinfotmp.a2_, etmp.esi_allele2_[j]);
        snpinfotmp.freq_ = etmp.esi_freq_[j];

        snpinfotmp.rstr_ = new int[besds.size()];
        snpinfotmp.revs_ = new bool[besds.size()];
        for (int k = 0; k < besds.size(); k++) {
          if (i == k) {
            snpinfotmp.rstr_[k] = j;
            snpinfotmp.revs_[k] = false;
          } else {
            snpinfotmp.rstr_[k] = -9;
            snpinfotmp.revs_[k] = false;
          }
        }
        snpinfo.push_back(snpinfotmp);
      } else {
        if ((snpinfo[iter->second].snpchr_ != etmp.esi_chr_[j]) || (snpinfo[iter->second].bp_ != etmp.esi_bp_[j])) {
          printf("ERROR: inconsistent physical positions of the SNP %s in different .esi files.\n",
                 etmp.esi_rs_[j].c_str());
          exit(EXIT_FAILURE);
        }
        std::string a1 = etmp.esi_allele1_[j];
        std::string a2 = etmp.esi_allele2_[j];
        std::string a3 = snpinfo[iter->second].a1_;
        std::string a4 = snpinfo[iter->second].a2_;
        if (a1 == a3 && a2 == a4) {
          snpinfo[iter->second].rstr_[i] = j;
        } else if (a1 == a4 && a2 == a3) {
          snpinfo[iter->second].rstr_[i] = j;
          snpinfo[iter->second].revs_[i] = true;
        } else {
          ex_snp.push_back(etmp.esi_rs_[j]);
          ex_map.insert(std::pair<std::string, int>(etmp.esi_rs_[j], ex_counter));
          ex_counter = ex_map.size();
          in_map.erase(iter->first);
        }
      }
    }
  }
  long ttl_snp_common = snpinfo.size();
  std::string failName = "failed.snp.list";
  FILE* failfptr = fopen(failName.c_str(), "w");
  if (failfptr == nullptr) {
    printf("ERROR: failed in open file %s.\n", failName.c_str());
    exit(EXIT_FAILURE);
  }
  std::vector<smr_snpinfo> snpinfo_adj;
  snpinfo_adj.resize(in_map.size());
  int ids = 0;
  for (auto& i : snpinfo) {
    iter = in_map.find(i.snprs_);
    if (iter != in_map.end()) {
      snpinfo_adj[ids++] = i;
    } else {
      std::string snpstr = std::string(i.snprs_) + '\n';
      if (fputs_checked(snpstr.c_str(), failfptr)) {
        printf("ERROR: in writing file %s .\n", failName.c_str());
        exit(EXIT_FAILURE);
      }
      if (i.a1_) free2(&i.a1_);
      if (i.a2_) free2(&i.a2_);
      if (i.snprs_) free2(&i.snprs_);
      if (i.rstr_) free2(&i.rstr_);
      if (i.revs_) free2(&i.revs_);
    }
  }
  snpinfo.swap(snpinfo_adj);
  snpinfo_adj.clear();
  fclose(failfptr);

  printf(
      "A total of %ld SNPs to be included from %ld esi files (%ld SNPs failed in allele check. %ld SNPs retained for "
      "analysis).\n",
      ttl_snp_common, besds.size(), ex_snp.size(), in_map.size());
  printf("%ld SNPs that failed in allele check are saved in file %s.\n", ex_snp.size(), failName.c_str());
}
void get_besd_headers(char* besdFileName, std::vector<int>& headers)  //
{
  headers.resize(RESERVEDUNITS);
  FILE* besd = fopen(besdFileName, "rb");
  if (besd == nullptr) {
    exit(EXIT_FAILURE);
  }
  printf("Reading eQTL summary data from %s. \n", besdFileName);
  if (fread(&headers[0], sizeof(int), RESERVEDUNITS, besd) < 1) {
    printf("ERROR: File %s read failed!\n", besdFileName);
    exit(EXIT_FAILURE);
  }
  fclose(besd);
}
void check_besds_format(std::vector<std::string>& besds, std::vector<int>& format, std::vector<int>& smpsize) {
  char inputname[FNAMESIZE];
  format.clear();
  smpsize.clear();
  std::vector<int> headers;
  for (const auto& besd : besds) {
    std::string tmpstr = besd + ".besd";
    memcpy(inputname, tmpstr.c_str(), tmpstr.length() + 1);
    get_besd_headers(inputname, headers);
    format.push_back(headers[0]);
    if (headers[0] == DENSE_FILE_TYPE_1 || headers[0] == SPARSE_FILE_TYPE_3F) smpsize.push_back(-9);
    else smpsize.push_back(headers[1]);
  }
}
void extract_prb_sparse(FILE* fptr, std::uint64_t pid, std::uint64_t probnum, std::vector<std::uint32_t>& row_ids,
                        std::vector<float>& betases) {
  row_ids.clear();
  betases.clear();
  fseek(fptr, 0L, SEEK_SET);
  std::uint32_t indicator = readuint32(fptr);
  if (indicator == SPARSE_FILE_TYPE_3F || indicator == SPARSE_FILE_TYPE_3) {
    int infoLen = sizeof(std::uint32_t);
    if (indicator == SPARSE_FILE_TYPE_3) {
      infoLen = RESERVEDUNITS * sizeof(int);
      int length = (RESERVEDUNITS - 1) * sizeof(int);
      char* indicators = new char[length];
      fread(indicators, sizeof(int), (RESERVEDUNITS - 1), fptr);
      auto* tmp = reinterpret_cast<int*>(indicators);
      int ss = *tmp++;
      if (ss != -9) {
        printf("The sample size is %d.\n", ss);
      }
      delete[] indicators;
    }

    std::uint64_t colNum = (probnum << 1) + 1;
    std::uint64_t valnum = readuint64(fptr);
    fseek(fptr, (pid << 1) * sizeof(std::uint64_t), SEEK_CUR);
    std::uint64_t betaStart = readuint64(fptr);
    std::uint64_t seStart = readuint64(fptr);
    long num = seStart - betaStart;
    if (num > 0) {
      row_ids.resize(num);
      betases.resize(2 * num);
      std::uint64_t rowSTART = infoLen + sizeof(std::uint64_t) + colNum * sizeof(std::uint64_t);
      std::uint64_t valSTART =
          infoLen + sizeof(std::uint64_t) + colNum * sizeof(std::uint64_t) + valnum * sizeof(std::uint32_t);
      fseek(fptr, rowSTART + betaStart * sizeof(std::uint32_t), SEEK_SET);
      fread(&row_ids[0], sizeof(std::uint32_t), num, fptr);
      fseek(fptr, valSTART + betaStart * sizeof(float), SEEK_SET);
      fread(&betases[0], sizeof(float), 2 * num, fptr);
    }
  }
}
void extract_prb_dense(FILE* fptr, std::uint64_t pid, std::uint64_t epinum, std::uint64_t esinum,
                       std::vector<float>& betases) {
  if (epinum == 0 || esinum == 0) {
    printf("ERROR: .epi file or .esi file is empty. please check.\n");
    exit(EXIT_FAILURE);
  }

  fseek(fptr, 0L, SEEK_SET);
  std::uint32_t indicator = readuint32(fptr);
  if (indicator == DENSE_FILE_TYPE_1 || indicator == DENSE_FILE_TYPE_3) {
    if (indicator == DENSE_FILE_TYPE_3) {
      int length = (RESERVEDUNITS - 1) * sizeof(int);
      char* indicators = new char[length];
      fread(indicators, sizeof(int), (RESERVEDUNITS - 1), fptr);
      auto* tmp = reinterpret_cast<int*>(indicators);
      int ss = *tmp++;
      if (ss != -9) {
        printf("The sample size is %d.\n", ss);
      }
      delete[] indicators;
    }
    int infoLen = sizeof(std::uint32_t);
    if (indicator == DENSE_FILE_TYPE_3) infoLen = RESERVEDUNITS * sizeof(int);

    betases.resize(2 * esinum);
    fseek(fptr, ((pid * esinum) << 3) + infoLen, SEEK_SET);
    fread(&betases[0], sizeof(float), 2 * esinum, fptr);
  }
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
struct sort_snpinfo {
  inline bool operator()(const smr_snpinfo& a, const smr_snpinfo& b) {
    return ((a.snpchr_ < b.snpchr_) || ((a.snpchr_ == b.snpchr_) && (a.bp_ < b.bp_)));
  }
};
struct sort_probeinfo {
  inline bool operator()(const smr_probeinfo& a, const smr_probeinfo& b) {
    return ((a.probechr_ < b.probechr_) || ((a.probechr_ == b.probechr_) && (a.bp_ < b.bp_)));
  }
};

void meta(char* besdlistFileName, char* outFileName, int meta_mth, double pthresh, bool cis_flag, int cis_itvl,
          int nmecs, char* problstName, char* problst2exclde, char* genelistName, int chr, int prbchr,
          const char* prbname, char* fromprbname, char* toprbname, int prbWind, int fromprbkb, int toprbkb,
          bool prbwindFlag, char* genename, char* snplstName, char* snplst2exclde, int snpchr, char* snprs,
          char* fromsnprs, char* tosnprs, int snpWind, int fromsnpkb, int tosnpkb, bool smpwindFlag, int num_threads) {
  cis_flag = true;  // for later update. !!!
  printf("NOTE: Only the data in the cis-region would be used.\n");

  std::string analysisType = "";
  if (meta_mth) analysisType = "MeCS";
  else analysisType = "Meta";
  std::vector<std::string> besds;
  std::vector<smr_snpinfo> snpinfo;
  std::vector<smr_probeinfo> probeinfo;
  std::vector<std::uint64_t> nprb, nsnp;  // store the total number in besd file.
  std::vector<std::vector<int>> lookup;

  read_msg_list(besdlistFileName, besds, "eQTL summary file names");
  if (besds.size() <= 1) {
    printf("ERROR: at least two eQTL summary files are required in the list %s.\n", besdlistFileName);
    exit(EXIT_FAILURE);
  }
  printf("%ld eQTL summary files are included.\n", besds.size());

  printf("Checking the BESD format...\n");
  std::vector<int> format, smpsize;
  check_besds_format(besds, format, smpsize);
  int label = -1;
  for (int i : format) {
    if (i == DENSE_FILE_TYPE_1 || i == DENSE_FILE_TYPE_3) {
      if (label == -1) {
        label = 0;
      } else if (label == 1) {
        label = 2;
        break;
      }

    } else if (i == SPARSE_FILE_TYPE_3F || i == SPARSE_FILE_TYPE_3) {
      if (label == -1) {
        label = 1;
      } else if (label == 0) {
        label = 2;
        break;
      }
    } else {
      printf("ERROR: some BESDs are of old sparse format. please use SMR to re-make it.\n");
      exit(EXIT_FAILURE);
    }
  }

  if (meta_mth) label = 1;  // for later update. !!!!

  combine_epi(probeinfo, besds, nprb, problstName, problst2exclde, genelistName, chr, prbchr, prbname, fromprbname,
              toprbname, prbWind, fromprbkb, toprbkb, prbwindFlag, genename);
  combine_esi(snpinfo, besds, nsnp, snplstName, snplst2exclde, chr, snpchr, snprs, fromsnprs, tosnprs, snpWind,
              fromsnpkb, tosnpkb, smpwindFlag);
  if (probeinfo.size() == 0) {
    printf("ERROR: No probe to be included!\n");
    exit(EXIT_FAILURE);
  }
  std::sort(probeinfo.begin(), probeinfo.end(), sort_probeinfo());
  if (snpinfo.size() == 0) {
    printf("ERROR: No SNP to be included!\n");
    exit(EXIT_FAILURE);
  }
  std::sort(snpinfo.begin(), snpinfo.end(), sort_snpinfo());

  long besdNum = besds.size();
  long metaPrbNum = probeinfo.size();
  long metaSNPnum = snpinfo.size();

  printf("\nGenerating the epi file...\n");

  std::string epiName = std::string(outFileName) + ".epi";
  FILE* efile = fopen(epiName.c_str(), "w");
  if (efile == nullptr) exit(EXIT_FAILURE);
  for (auto& i : probeinfo) {
    std::string chrstr;
    if (i.probechr_ == 23) chrstr = "X";
    else if (i.probechr_ == 24) chrstr = "Y";
    else chrstr = atosm(i.probechr_);

    std::string str = chrstr + '\t' + i.probe_id_ + '\t' + atos(0) + '\t' + atosm(i.bp_) + '\t' + i.genename_ + '\t' +
                      (i.orien_ == '*' ? "NA" : atos(i.orien_)) + '\n';
    if (fputs_checked(str.c_str(), efile)) {
      printf("ERROR: writing file %s failed.\n", epiName.c_str());
      exit(EXIT_FAILURE);
    }
  }
  fclose(efile);
  printf("%ld probes have been saved in the file %s .\n", probeinfo.size(), epiName.c_str());

  printf("\nGenerating the esi file...\n");
  std::string esiName = std::string(outFileName) + ".esi";
  efile = fopen(esiName.c_str(), "w");
  if (efile == nullptr) exit(EXIT_FAILURE);
  for (auto& i : snpinfo) {
    std::string chrstr;
    if (i.snpchr_ == 23) chrstr = "X";
    else if (i.snpchr_ == 24) chrstr = "Y";
    else chrstr = atosm(i.snpchr_);
    std::string str = chrstr + '\t' + i.snprs_ + '\t' + atos(0) + '\t' + atosm(i.bp_) + '\t' + i.a1_ + '\t' + i.a2_ + '\t' +
                      (fabs(i.freq_ + 9) > 1e-6 ? atos(i.freq_) : "NA") + '\n';
    if (fputs_checked(str.c_str(), efile)) {
      printf("ERROR: writing file %s failed.\n", esiName.c_str());
      exit(EXIT_FAILURE);
    }
  }
  fclose(efile);
  printf("%ld SNPs have been saved in the file %s .\n", snpinfo.size(), esiName.c_str());

  lookup.resize(besdNum);
  for (int i = 0; i < besdNum; i++) lookup[i].resize(nsnp[i]);
  for (int i = 0; i < besdNum; i++)
    for (int& j : lookup[i]) j = -9;
  for (int i = 0; i < metaSNPnum; i++) {
    for (int j = 0; j < besdNum; j++) {
      int tmpval = snpinfo[i].rstr_[j];
      if (tmpval >= 0) {
        lookup[j][tmpval] = i;
      }
    }
  }

  printf("\nPerforming %s analysis (the result will be saved in BESD format)....\n", analysisType.c_str());
  if (meta_mth) {
    printf("Estimate the cohort correlation using the beta values of pair-wised common SNPs.\n");
    printf(
        "We exclude the significant common SNPs with a p-value threshold %6.2e to estimate the correlation matrix.\n",
        pthresh);
  }
  FILE** fptrs = static_cast<FILE**>(malloc(sizeof(FILE*) * besds.size()));
  for (int i = 0; i < besdNum; i++) {
    std::string besdFileName = besds[i] + ".besd";
    fptrs[i] = fopen(besdFileName.c_str(), "rb");
  }
  std::vector<std::uint64_t> cols;
  std::vector<std::uint32_t> rowids;
  std::vector<float> val;
  std::string besdName = std::string(outFileName) + ".besd";
  efile = fopen(besdName.c_str(), "wb");
  if (efile == nullptr) exit(EXIT_FAILURE);

  std::uint32_t filetype = SPARSE_FILE_TYPE_3;
  cols.resize((metaPrbNum << 1) + 1);
  cols[0] = 0;

  int nresv = RESERVEDUNITS;
  std::vector<int> ten_ints(nresv);
  ten_ints[0] = filetype;
  ten_ints[1] = -9;
  ten_ints[2] = static_cast<int>(snpinfo.size());
  ten_ints[3] = static_cast<int>(probeinfo.size());
  for (int i = 4; i < nresv; i++) ten_ints[i] = -9;
  fwrite(&ten_ints[0], sizeof(int), nresv, efile);

  auto* buffer_beta = static_cast<float*>(malloc(sizeof(float) * besdNum * metaSNPnum));
  if (buffer_beta == nullptr) {
    printf("ERROR: memory allocation failed for beta values.\n");
    exit(EXIT_FAILURE);
  }  // probe major

  auto* buffer_se = static_cast<float*>(malloc(sizeof(float) * besdNum * metaSNPnum));
  if (buffer_se == nullptr) {
    printf("ERROR: memory allocation failed for SEs.\n");
    exit(EXIT_FAILURE);
  }
  for (long i = 0; i < besdNum * metaSNPnum; i++) {
    buffer_beta[i] = -9;
    buffer_se[i] = -9;
  }
  std::vector<std::string> noninvtb_prbs;
  std::vector<std::string> nega_prbs;
  std::vector<std::string> snpdeficent;
  double cr = 0.0;
  for (int i = 0; i < metaPrbNum; i++) {
    progress(i, cr, static_cast<int>(metaPrbNum));

    std::vector<float> betases;
    std::vector<std::uint32_t> row_ids;
    int probebp = probeinfo[i].bp_;
    int probechr = probeinfo[i].probechr_;
    long cohortnum = 0;
    for (int j = 0; j < besds.size(); j++) {
      int pid = probeinfo[i].ptr_[j];
      betases.clear();
      row_ids.clear();
      if (pid >= 0) {
        if (format[j] == SPARSE_FILE_TYPE_3 || format[j] == SPARSE_FILE_TYPE_3F) {
          extract_prb_sparse(fptrs[j], static_cast<std::uint64_t>(pid), nprb[j], row_ids, betases);
          long num = row_ids.size();
          if (num == 0) {
            continue;
          }
          long alignnum = 0;
          for (int k = 0; k < num; k++) {
            // align each cohort to the buffer. we don't have -9 of se from sparse.
            int idx = lookup[j][row_ids[k]];
            if (idx >= 0) {
              int snpchr = snpinfo[idx].snpchr_;
              int snpbp = snpinfo[idx].bp_;
              if (cis_flag) {
                // extract cis if mecs
                int startpos = (probebp - cis_itvl * 1000) > 0 ? (probebp - cis_itvl * 1000) : 0;
                int endpos = probebp + cis_itvl * 1000;
                if (snpchr == probechr && snpbp >= startpos && snpbp <= endpos) {
                  if (snpinfo[idx].revs_[j]) buffer_beta[cohortnum * metaSNPnum + idx] = -1.0 * betases[k];
                  else buffer_beta[cohortnum * metaSNPnum + idx] = betases[k];
                  buffer_se[cohortnum * metaSNPnum + idx] = betases[k + num];
                  alignnum++;
                }
              }
            }
          }
        } else if (format[j] == DENSE_FILE_TYPE_1 || format[j] == DENSE_FILE_TYPE_3) {
          extract_prb_dense(fptrs[j], static_cast<std::uint64_t>(pid), nprb[j], nsnp[j], betases);
          long alignnum = 0;
          for (int k = 0; k < nsnp[j]; k++) {
            int idx = lookup[j][k];
            if (idx >= 0) {
              int snpchr = snpinfo[idx].snpchr_;
              int snpbp = snpinfo[idx].bp_;
              if (cis_flag) {
                // extract cis if mecs
                int startpos = (probebp - cis_itvl * 1000) > 0 ? (probebp - cis_itvl * 1000) : 0;
                int endpos = probebp + cis_itvl * 1000;
                if (snpchr == probechr && snpbp >= startpos && snpbp <= endpos) {
                  if (snpinfo[idx].revs_[j]) buffer_beta[cohortnum * metaSNPnum + idx] = -1.0 * betases[k];
                  else buffer_beta[cohortnum * metaSNPnum + idx] = betases[k];
                  buffer_se[cohortnum * metaSNPnum + idx] = betases[k + nsnp[j]];
                  alignnum++;
                }
              }
            }
          }
        }
        cohortnum++;
      } else {
      }
    }
    if (cohortnum == 0) {
    } else if (cohortnum == 1) {
    } else if (cohortnum > 1) {
      if (meta_mth) {
        std::vector<int> noninvertible, negativedeno;
        bool mecsflag =
            mecs_per_prob(buffer_beta, buffer_se, metaSNPnum, cohortnum, pthresh, noninvertible, negativedeno, nmecs, num_threads);
        if (!mecsflag) snpdeficent.emplace_back(probeinfo[i].probe_id_);
        else {
          if (noninvertible.size() > 0) {
            noninvtb_prbs.emplace_back(probeinfo[i].probe_id_);
          }
          if (negativedeno.size() > 0) {
            nega_prbs.emplace_back(probeinfo[i].probe_id_);
          }
        }
      } else {
        meta_per_prob(buffer_beta, buffer_se, metaSNPnum, cohortnum);
      }
    }

    std::vector<float> tmpse;
    std::vector<std::uint32_t> tmprid;
    for (int k = 0; k < metaSNPnum; k++) {
      if (fabs(buffer_se[k] + 9) > 1e-6) {
        val.push_back(buffer_beta[k]);
        rowids.push_back(k);
        tmpse.push_back(buffer_se[k]);
        tmprid.push_back(k);
        buffer_se[k] = -9;
      }
    }
    for (int k = 0; k < tmpse.size(); k++) {
      val.push_back(tmpse[k]);
      rowids.push_back(tmprid[k]);
    }
    std::uint64_t real_num = tmpse.size();
    cols[(i << 1) + 1] = real_num + cols[i << 1];
    cols[(i + 1) << 1] = (real_num << 1) + cols[i << 1];
  }

  std::uint64_t valNum = val.size();
  fwrite(&valNum, sizeof(std::uint64_t), 1, efile);
  fwrite(&cols[0], sizeof(std::uint64_t), cols.size(), efile);
  fwrite(&rowids[0], sizeof(std::uint32_t), rowids.size(), efile);
  fwrite(&val[0], sizeof(float), val.size(), efile);
  if (snpdeficent.size() > 0) {
    std::string filename = std::string(outFileName) + ".nmecs" + atos(nmecs) + ".probe.list";
    FILE* tmpfile = fopen(filename.c_str(), "w");
    if (!tmpfile) {
      printf("ERROR: open file %s.\n", filename.c_str());
      exit(EXIT_FAILURE);
    }
    for (const auto& t : snpdeficent) {
      std::string str = t + '\n';
      fputs(str.c_str(), tmpfile);
    }
    fclose(tmpfile);
  }

  if (noninvtb_prbs.size() > 0) {
    std::string filename = std::string(outFileName) + ".non-invertible.probe.list";
    FILE* tmpfile = fopen(filename.c_str(), "w");
    if (!tmpfile) {
      printf("ERROR: open file %s.\n", filename.c_str());
      exit(EXIT_FAILURE);
    }
    for (const auto& noninvtb_prb : noninvtb_prbs) {
      std::string str = noninvtb_prb + '\n';
      fputs(str.c_str(), tmpfile);
    }
    fclose(tmpfile);
  }

  if (nega_prbs.size() > 0) {
    std::string filename = std::string(outFileName) + ".negative.probe.list";
    FILE* tmpfile = fopen(filename.c_str(), "w");
    if (!tmpfile) {
      printf("ERROR: open file %s.\n", filename.c_str());
      exit(EXIT_FAILURE);
    }
    for (const auto& nega_prb : nega_prbs) {
      std::string str = nega_prb + '\n';
      fputs(str.c_str(), tmpfile);
    }
    fclose(tmpfile);
  }

  for (auto& i : probeinfo) {
    if (i.genename_) free2(&i.genename_);
    if (i.probe_id_) free2(&i.probe_id_);
    if (i.ptr_) free2(&i.ptr_);
    if (i.bfilepath_) free2(&i.bfilepath_);
    if (i.esdpath_) free2(&i.esdpath_);
  }
  for (auto& i : snpinfo) {
    if (i.a1_) free2(&i.a1_);
    if (i.a2_) free2(&i.a2_);
    if (i.snprs_) free2(&i.snprs_);
    if (i.rstr_) free2(&i.rstr_);
    if (i.revs_) free2(&i.revs_);
  }
  for (int i = 0; i < besds.size(); i++) {
    fclose(fptrs[i]);
  }
  fclose(efile);
  free(fptrs);
  free(buffer_se);
  free(buffer_beta);

  printf("The meta-analysed eQTL results of %ld probes and %ld SNPs have been saved in the file %s.\n", metaPrbNum,
         metaSNPnum, besdName.c_str());
}


}  // namespace smr
