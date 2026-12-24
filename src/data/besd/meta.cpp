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
#include "data/summary/qc_filter.hpp"
#include "infra/string_utils.hpp"

using namespace comm_func;
using namespace string_utils;

namespace smr {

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

}  // namespace smr
