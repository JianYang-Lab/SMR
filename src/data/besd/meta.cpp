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

#include "CommFunc.hpp"
#include "SMR_data.hpp"
#include "StatFunc.hpp"
#include "StrFunc.hpp"
#include "linalg/DenseSolvers.h"
#include "linalg/ExecutionContext.hpp"

using namespace CommFunc;
using namespace StatFunc;
using namespace StrFunc;

namespace SMRDATA {

void inverse_V(MatrixXd& Vi, bool& determinant_zero) {
  const gcta_linalg::ExecutionContext context{thread_num};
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
    eqtlInfo etmp;
    memcpy(inputname, besds[i].c_str(), besds[i].length() + 1);
    char* suffix = inputname + besds[i].length();
    memcpy(suffix, ".epi", 5);
    read_epifile(&etmp, inputname);
    epi_man(&etmp, problstName, genelistName, chr, prbchr, prbname, fromprbname, toprbname, prbWind, fromprbkb, toprbkb,
            prbwindFlag, genename);
    if (problst2exclde != nullptr) exclude_prob(&etmp, problst2exclde);
    nprb.push_back(etmp._probNum);
    for (int jj = 0; jj < etmp._include.size(); jj++) {
      int j = etmp._include[jj];
      std::string crsbpstr = etmp._epi_prbID[j] + ":" + atos(etmp._epi_bp[j]);
      prb_map.insert(std::pair<std::string, int>(etmp._epi_prbID[j].c_str(), counter));
      prbbp_map.insert(std::pair<std::string, int>(crsbpstr.c_str(), counter));
      if (prb_map.size() != prbbp_map.size()) {
        printf("ERROR: inconsistent physical position of probe %s  in different .epi files.\n",
               etmp._epi_prbID[j].c_str());
        exit(EXIT_FAILURE);
      }

      if (counter < prb_map.size()) {
        smr_probeinfo probinfotmp;
        counter = prb_map.size();
        probinfotmp.probechr = etmp._epi_chr[j];
        strcpy2(&probinfotmp.probeId, etmp._epi_prbID[j]);
        probinfotmp.bp = etmp._epi_bp[j];
        probinfotmp.gd = etmp._epi_gd[j];
        strcpy2(&probinfotmp.genename, etmp._epi_gene[j]);
        probinfotmp.orien = etmp._epi_orien[j];
        probinfotmp.bfilepath = nullptr;
        probinfotmp.esdpath = nullptr;
        probinfotmp.ptr = new int[besds.size()];
        for (int k = 0; k < besds.size(); k++) {
          if (i == k) {
            probinfotmp.ptr[k] = j;
          } else {
            probinfotmp.ptr[k] = -9;
          }
        }
        probeinfo.push_back(probinfotmp);

      } else {
        iter = prb_map.find(etmp._epi_prbID[j]);
        if (iter != prb_map.end()) {
          probeinfo[iter->second].ptr[i] = j;  // probeinfo with prb_map
        } else {
          printf("ERROR: This would never happen. please help to report this bug.\n");
          exit(EXIT_FAILURE);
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
    eqtlInfo etmp;
    memcpy(inputname, besds[i].c_str(), besds[i].length() + 1);
    char* suffix = inputname + besds[i].length();
    memcpy(suffix, ".esi", 5);
    read_esifile(&etmp, inputname);
    esi_man(&etmp, snplstName, chr, snpchr, snprs, fromsnprs, tosnprs, snpWind, fromsnpkb, tosnpkb, smpwindFlag, false,
            0, nullptr);
    if (snplst2exclde != nullptr) exclude_eqtl_snp(&etmp, snplst2exclde);

    nsnp.push_back(etmp._snpNum);
    for (int jj = 0; jj < etmp._esi_include.size(); jj++) {
      int j = etmp._esi_include[jj];
      if (ex_map.size() > 0) {
        iter = ex_map.find(etmp._esi_rs[j]);
        if (iter != ex_map.end()) continue;
      }

      iter = in_map.find(etmp._esi_rs[j]);
      if (iter == in_map.end()) {
        in_map.insert(
            std::pair<std::string, int>(etmp._esi_rs[j].c_str(), snpinfo.size()));  // the second is snpinfo id

        smr_snpinfo snpinfotmp;
        snpinfotmp.snpchr = etmp._esi_chr[j];
        strcpy2(&snpinfotmp.snprs, etmp._esi_rs[j]);
        snpinfotmp.bp = etmp._esi_bp[j];
        snpinfotmp.gd = etmp._esi_gd[j];
        strcpy2(&snpinfotmp.a1, etmp._esi_allele1[j]);
        strcpy2(&snpinfotmp.a2, etmp._esi_allele2[j]);
        snpinfotmp.freq = etmp._esi_freq[j];

        snpinfotmp.rstr = new int[besds.size()];
        snpinfotmp.revs = new bool[besds.size()];
        for (int k = 0; k < besds.size(); k++) {
          if (i == k) {
            snpinfotmp.rstr[k] = j;
            snpinfotmp.revs[k] = false;
          } else {
            snpinfotmp.rstr[k] = -9;
            snpinfotmp.revs[k] = false;
          }
        }
        snpinfo.push_back(snpinfotmp);
      } else {
        if ((snpinfo[iter->second].snpchr != etmp._esi_chr[j]) || (snpinfo[iter->second].bp != etmp._esi_bp[j])) {
          printf("ERROR: inconsistent physical positions of the SNP %s in different .esi files.\n",
                 etmp._esi_rs[j].c_str());
          exit(EXIT_FAILURE);
        }
        std::string a1 = etmp._esi_allele1[j];
        std::string a2 = etmp._esi_allele2[j];
        std::string a3 = snpinfo[iter->second].a1;
        std::string a4 = snpinfo[iter->second].a2;
        if (a1 == a3 && a2 == a4) {
          snpinfo[iter->second].rstr[i] = j;
        } else if (a1 == a4 && a2 == a3) {
          snpinfo[iter->second].rstr[i] = j;
          snpinfo[iter->second].revs[i] = true;
        } else {
          ex_snp.push_back(etmp._esi_rs[j]);
          ex_map.insert(std::pair<std::string, int>(etmp._esi_rs[j], ex_counter));
          ex_counter = ex_map.size();
          in_map.erase(iter->first);
        }
      }
    }
  }
  if (in_map.size() + ex_map.size() != snpinfo.size()) {
    printf("ERROR: bugs found in allele check. please report.\n");
    exit(EXIT_FAILURE);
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
    iter = in_map.find(i.snprs);
    if (iter != in_map.end()) {
      snpinfo_adj[ids++] = i;
    } else {
      std::string snpstr = std::string(i.snprs) + '\n';
      if (fputs_checked(snpstr.c_str(), failfptr)) {
        printf("ERROR: in writing file %s .\n", failName.c_str());
        exit(EXIT_FAILURE);
      }
      if (i.a1) free2(&i.a1);
      if (i.a2) free2(&i.a2);
      if (i.snprs) free2(&i.snprs);
      if (i.rstr) free2(&i.rstr);
      if (i.revs) free2(&i.revs);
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
void get_BesdHeaders(char* besdFileName, std::vector<int>& headers)  //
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
    get_BesdHeaders(inputname, headers);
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
  } else {
    printf("ERROR: OSCA format. please use OSCA to do this analysis.\n");
    exit(EXIT_FAILURE);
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
  } else {
    printf("ERROR: OSCA format. please use OSCA to do this analysis.\n");
    exit(EXIT_FAILURE);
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
  if (num > from.cols()) {
    printf("ERROR: to extract sub-matrix. the size of index %ld is larger than the matrix dimension (%ld,%ld).\n", num,
           from.rows(), from.cols());
    exit(EXIT_FAILURE);
  } else if (num == 0) {
    printf("ERROR: the size of index is 0.\n");
    exit(EXIT_FAILURE);
  } else {
    to.resize(num, num);
    for (int i = 0; i < num; i++)
      for (int j = i; j < num; j++) to(i, j) = to(j, i) = from(idx[i], idx[j]);
  }
}
bool mecs_per_prob(float* buffer_beta, float* buffer_se, long snpnum, long cohortnum, double pmecs,
                   std::vector<int>& noninvertible, std::vector<int>& negativedeno, int nmecs) {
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
        inverse_V(W, determinant_zero);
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
    return ((a.snpchr < b.snpchr) || ((a.snpchr == b.snpchr) && (a.bp < b.bp)));
  }
};
struct sort_probeinfo {
  inline bool operator()(const smr_probeinfo& a, const smr_probeinfo& b) {
    return ((a.probechr < b.probechr) || ((a.probechr == b.probechr) && (a.bp < b.bp)));
  }
};

void meta(char* besdlistFileName, char* outFileName, int meta_mth, double pthresh, bool cis_flag, int cis_itvl,
          int nmecs, char* problstName, char* problst2exclde, char* genelistName, int chr, int prbchr,
          const char* prbname, char* fromprbname, char* toprbname, int prbWind, int fromprbkb, int toprbkb,
          bool prbwindFlag, char* genename, char* snplstName, char* snplst2exclde, int snpchr, char* snprs,
          char* fromsnprs, char* tosnprs, int snpWind, int fromsnpkb, int tosnpkb, bool smpwindFlag) {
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

  read_msglist(besdlistFileName, besds, "eQTL summary file names");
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
    if (i.probechr == 23) chrstr = "X";
    else if (i.probechr == 24) chrstr = "Y";
    else chrstr = atosm(i.probechr);

    std::string str = chrstr + '\t' + i.probeId + '\t' + atos(0) + '\t' + atosm(i.bp) + '\t' + i.genename + '\t' +
                      (i.orien == '*' ? "NA" : atos(i.orien)) + '\n';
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
    if (i.snpchr == 23) chrstr = "X";
    else if (i.snpchr == 24) chrstr = "Y";
    else chrstr = atosm(i.snpchr);
    std::string str = chrstr + '\t' + i.snprs + '\t' + atos(0) + '\t' + atosm(i.bp) + '\t' + i.a1 + '\t' + i.a2 + '\t' +
                      (fabs(i.freq + 9) > 1e-6 ? atos(i.freq) : "NA") + '\n';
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
      int tmpval = snpinfo[i].rstr[j];
      if (tmpval >= 0) {
        if (tmpval >= lookup[j].size()) {
          printf("ERROR: out of bundary error.\n");
          exit(1);
        }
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
    if (fptrs[i] == nullptr) {
      printf("ERROR: in opening file %s .\n", besdFileName.c_str());
      exit(EXIT_FAILURE);
    }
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
    int probebp = probeinfo[i].bp;
    int probechr = probeinfo[i].probechr;
    long cohortnum = 0;
    for (int j = 0; j < besds.size(); j++) {
      int pid = probeinfo[i].ptr[j];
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
              int snpchr = snpinfo[idx].snpchr;
              int snpbp = snpinfo[idx].bp;
              if (cis_flag) {
                // extract cis if mecs
                int startpos = (probebp - cis_itvl * 1000) > 0 ? (probebp - cis_itvl * 1000) : 0;
                int endpos = probebp + cis_itvl * 1000;
                if (snpchr == probechr && snpbp >= startpos && snpbp <= endpos) {
                  if (snpinfo[idx].revs[j]) buffer_beta[cohortnum * metaSNPnum + idx] = -1.0 * betases[k];
                  else buffer_beta[cohortnum * metaSNPnum + idx] = betases[k];
                  buffer_se[cohortnum * metaSNPnum + idx] = betases[k + num];
                  alignnum++;
                }
              } else {
                if (snpinfo[idx].revs[j]) buffer_beta[cohortnum * metaSNPnum + idx] = -1.0 * betases[k];
                else buffer_beta[cohortnum * metaSNPnum + idx] = betases[k];
                buffer_se[cohortnum * metaSNPnum + idx] = betases[k + num];
                alignnum++;
              }
            }
          }
        } else if (format[j] == DENSE_FILE_TYPE_1 || format[j] == DENSE_FILE_TYPE_3) {
          extract_prb_dense(fptrs[j], static_cast<std::uint64_t>(pid), nprb[j], nsnp[j], betases);
          long alignnum = 0;
          for (int k = 0; k < nsnp[j]; k++) {
            int idx = lookup[j][k];
            if (idx >= 0) {
              int snpchr = snpinfo[idx].snpchr;
              int snpbp = snpinfo[idx].bp;
              if (cis_flag) {
                // extract cis if mecs
                int startpos = (probebp - cis_itvl * 1000) > 0 ? (probebp - cis_itvl * 1000) : 0;
                int endpos = probebp + cis_itvl * 1000;
                if (snpchr == probechr && snpbp >= startpos && snpbp <= endpos) {
                  if (snpinfo[idx].revs[j]) buffer_beta[cohortnum * metaSNPnum + idx] = -1.0 * betases[k];
                  else buffer_beta[cohortnum * metaSNPnum + idx] = betases[k];
                  buffer_se[cohortnum * metaSNPnum + idx] = betases[k + nsnp[j]];
                  alignnum++;
                }
              } else {
                if (snpinfo[idx].revs[j]) buffer_beta[cohortnum * metaSNPnum + idx] = -1.0 * betases[k];
                else buffer_beta[cohortnum * metaSNPnum + idx] = betases[k];
                buffer_se[cohortnum * metaSNPnum + idx] = betases[k + nsnp[j]];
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
            mecs_per_prob(buffer_beta, buffer_se, metaSNPnum, cohortnum, pthresh, noninvertible, negativedeno, nmecs);
        if (!mecsflag) snpdeficent.emplace_back(probeinfo[i].probeId);
        else {
          if (noninvertible.size() > 0) {
            noninvtb_prbs.emplace_back(probeinfo[i].probeId);
          }
          if (negativedeno.size() > 0) {
            nega_prbs.emplace_back(probeinfo[i].probeId);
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
    if (i.genename) free2(&i.genename);
    if (i.probeId) free2(&i.probeId);
    if (i.ptr) free2(&i.ptr);
    if (i.bfilepath) free2(&i.bfilepath);
    if (i.esdpath) free2(&i.esdpath);
  }
  for (auto& i : snpinfo) {
    if (i.a1) free2(&i.a1);
    if (i.a2) free2(&i.a2);
    if (i.snprs) free2(&i.snprs);
    if (i.rstr) free2(&i.rstr);
    if (i.revs) free2(&i.revs);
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


}  // namespace SMRDATA
