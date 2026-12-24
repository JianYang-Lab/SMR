#include "workflows/meta_workflow.h"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <map>
#include <string>
#include <utility>
#include <vector>

#include "analysis/meta_analysis.h"
#include "data/besd/format.h"
#include "data/besd/meta.h"
#include "infra/comm_func.hpp"
#include "infra/string_utils.hpp"
#include "SMR_data.hpp"

using namespace comm_func;
using namespace string_utils;

namespace smr {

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

  write_besd_header(efile, filetype, -9, static_cast<int>(snpinfo.size()), static_cast<int>(probeinfo.size()));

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
