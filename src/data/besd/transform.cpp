//
//  transform.cpp
//  SMR_CPP
//
//  Created by Futao Zhang on 15/06/2016.
//  Copyright (c) 2016 Futao Zhang. All rights reserved.
//

#include "transform.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <map>
#include <stdexcept>
#include <string>
#include <vector>

#include "data/summary/epi_esi_reader.hpp"
#include "infra/comm_func.hpp"
#include "SMR_data.hpp"
#include "infra/distributions.hpp"

using namespace comm_func;
using namespace distributions;

namespace smr {
void combine_esi(std::vector<snpinfolst>& snpinfo, std::vector<std::string>& smasNames, bool genouni) {
  long counter = 0;
  std::map<std::string, int> rs_map;
  std::map<std::string, int> rsbp_map;
  long f2r = smasNames.size();
  if (genouni) f2r = 1;

  for (int i = 0; i < f2r; i++) {
    EqtlData etmp;
    std::string esifile = smasNames[i] + ".esi";
    // the EqtlData structure contain esi and epi date, and for this momment only esi date was filled.
    read_esi_file(&etmp, esifile);

    for (int j = 0; j < etmp.snp_num_; j++) {
      // make a std::string which combined esi name and its position.
      std::string crsbpstr = etmp.esi_rs_[j] + ":" + atos(etmp.esi_bp_[j]);

      rs_map.insert(std::pair<std::string, int>(etmp.esi_rs_[j].c_str(), counter));
      rsbp_map.insert(std::pair<std::string, int>(crsbpstr.c_str(), counter));
      if (rs_map.size() != rsbp_map.size()) {
        // SNP in one esi file has BP1 but in another esi file has BP2
        printf("ERROR: inconsistent position for the SNP %s in different ESI files. Please check.\n",
               etmp.esi_rs_[j].c_str());
        exit(EXIT_FAILURE);
      }

      if (counter < rs_map.size()) {
        // snpinfolst is structure container for only a line.
        snpinfolst snpinfotmp;
        counter = rs_map.size();
        snpinfotmp.snpchr_ = etmp.esi_chr_[j];
        strcpy2(&snpinfotmp.snprs_, etmp.esi_rs_[j]);
        snpinfotmp.bp_ = etmp.esi_bp_[j];
        snpinfotmp.gd_ = etmp.esi_gd_[j];
        strcpy2(&snpinfotmp.a1_, etmp.esi_allele1_[j]);
        strcpy2(&snpinfotmp.a2_, etmp.esi_allele2_[j]);
        snpinfotmp.freq_ = etmp.esi_freq_[j];
        snpinfo.push_back(snpinfotmp);
      }
    }
  }
  // interation for all esi file ended here.

  printf("Total %ld SNPs to be included from %ld esi files.\n", snpinfo.size(), f2r);
}

void combine_epi(std::vector<probeinfolst2>& probeinfo, std::vector<std::string>& smasNames) {
  long counter = 0;
  std::map<std::string, int> prb_map;
  std::map<std::string, int> prbbp_map;
  std::map<std::string, int>::iterator iter;
  for (const auto& smasName : smasNames) {
    EqtlData etmp;
    std::string epifile = smasName + ".epi";
    read_epi_file(&etmp, epifile);
    for (int j = 0; j < etmp.prob_num_; j++) {
      std::string crsbpstr = etmp.epi_prb_id_[j] + ":" + atos(etmp.epi_bp_[j]);
      prb_map.insert(std::pair<std::string, int>(etmp.epi_prb_id_[j].c_str(), counter));
      prbbp_map.insert(std::pair<std::string, int>(crsbpstr.c_str(), counter));
      if (prb_map.size() != prbbp_map.size()) {
        printf("ERROR: inconsistent position for the probe %s  in different EPI files. Please check.\n",
               etmp.epi_prb_id_[j].c_str());
        exit(EXIT_FAILURE);
      }

      if (counter < prb_map.size()) {
        probeinfolst2 probinfotmp;
        counter = prb_map.size();
        probinfotmp.probechr_ = etmp.epi_chr_[j];
        strcpy2(&probinfotmp.probe_id_, etmp.epi_prb_id_[j]);
        probinfotmp.bp_ = etmp.epi_bp_[j];
        probinfotmp.gd_ = etmp.epi_gd_[j];
        strcpy2(&probinfotmp.genename_, etmp.epi_gene_[j]);
        probinfotmp.orien_ = etmp.epi_orien_[j];
        probinfotmp.vnum_ = 0;
        probinfotmp.rowid_ = nullptr;
        probinfotmp.beta_se_ = nullptr;
        probinfotmp.sinfo_ = nullptr;
        probinfotmp.besdpath_.reserve(0x20);
        probinfotmp.besdpath_.push_back(smasName);
        probeinfo.push_back(probinfotmp);

      } else {
        iter = prb_map.find(etmp.epi_prb_id_[j]);
        probeinfo[iter->second].besdpath_.push_back(smasName);
      }
    }
  }

  printf("Total %ld probes to be included from %ld epi files.\n", probeinfo.size(), smasNames.size());
}

/*


 */
std::uint64_t countNotNullNum(std::vector<std::string>& smasNames, int& densefnum, int& sparsefnum) {
  std::uint64_t count = 0;
  for (const auto& smasName : smasNames) {
    EqtlData etmp;
    std::string besdfile = smasName + ".besd";
    FILE* fptr = fopen(besdfile.c_str(), "rb");
    if (!fptr) {
      printf("ERROR: Couldn't open file %s\n", besdfile.c_str());
      exit(EXIT_FAILURE);
    }
    std::uint32_t filetype = readuint32(fptr);
    std::uint64_t valnum = 0;
    if (filetype == SPARSE_FILE_TYPE_3F || filetype == 0x40000000) {
      valnum = readuint64(fptr);
      sparsefnum++;
    }
    if (filetype == SPARSE_FILE_TYPE_3) {
      for (int j = 1; j < RESERVEDUNITS; j++) readint(fptr);
      valnum = readuint64(fptr);
      sparsefnum++;
    }
    if (filetype == 0x3f800000) {
      valnum = static_cast<std::uint64_t>(readfloat(fptr));
      sparsefnum++;
    }
    if (filetype == DENSE_FILE_TYPE_1) {
      densefnum++;
      float tmpfloat;
      while (fread(&tmpfloat, sizeof(float), 1, fptr) == 1) {
        if (fabs(tmpfloat + 9) > 1e-6) valnum++;
      }
    }
    if (filetype == DENSE_FILE_TYPE_3) {
      readint(fptr);
      long esinum = readint(fptr);
      long epinum = readint(fptr);
      if (esinum == -9 || epinum == -9) {
        printf("ERROR: File is ruined %s\n", besdfile.c_str());
        exit(EXIT_FAILURE);
      }
      valnum = esinum * epinum;
      densefnum++;
    }
    fclose(fptr);
    count += (valnum >> 1);
  }

  return count;
}

void save_besds_dbesd(char* outFileName, std::vector<snpinfolst>& snpinfo, std::vector<probeinfolst2>& probeinfo,
                      std::vector<std::string>& esi_rs, std::vector<std::string>& esi_a1,
                      std::vector<std::string>& esi_a2, int addn) {
  std::map<std::string, int> esi_map;
  for (int j = 0; j < esi_rs.size(); j++) {
    esi_map.insert(std::pair<std::string, int>(esi_rs[j], j));
  }

  // get esd info
  long esiNum = snpinfo.size();
  int epiNum = static_cast<int>(probeinfo.size());
  std::string esdfile = std::string(outFileName) + std::string(".besd");
  FILE* smr1;
  smr1 = fopen(esdfile.c_str(), "wb");
  if (!(smr1)) {
    printf("ERROR: failed to open file %s.\n", esdfile.c_str());
    exit(EXIT_FAILURE);
  }
  std::uint32_t ft2save = DENSE_FILE_TYPE_3;
  std::uint64_t bsize = static_cast<std::uint64_t>(esiNum) << 1;
  auto* buffer = static_cast<float*>(malloc(sizeof(float) * bsize));
  if (nullptr == buffer) {
    printf("ERROR: failed to allocate write buffer for file %s.\n", esdfile.c_str());
    exit(EXIT_FAILURE);
  }
  bool prtscr = false;
  std::map<std::string, int>::iterator iter;
  EqtlData eqtlinfo;
  int ssck = -9;
  double dis = 0;
  for (int j = 0; j < epiNum; j++) {
    progress(j, dis, epiNum);
    std::string prbname = probeinfo[j].probe_id_;
    for (int k = 0; k < bsize; k++) buffer[k] = -9;  // init
    for (const auto& k : probeinfo[j].besdpath_) {
      std::string besdfilepre = k;
      std::vector<std::string> _rs;
      std::vector<float> _beta;
      std::vector<float> _se;
      std::vector<int> chr_;
      std::vector<std::string> _a1;
      std::vector<std::string> _a2;
      std::vector<int> bp_;
      std::vector<float> _freq;

      read_epi_file(&eqtlinfo, std::string(k) + ".epi", prtscr);
      extract_eqtl_single_probe(&eqtlinfo, prbname, prtscr);
      read_esi_file(&eqtlinfo, std::string(k) + ".esi", prtscr);
      int tmp = shown(std::string(k));
      if (tmp != -9) {
        printf("The sample size is %d.\n", tmp);
        if (ssck == -9) {
          ssck = tmp;
        } else {
          if (ssck != tmp) {
            printf("ERROR: You are trying merge BESD files with different sample sizes.\n");
            exit(EXIT_FAILURE);
          }
        }
      }
      read_besd_file(&eqtlinfo, std::string(k) + ".besd", prtscr);

      if (eqtlinfo.rowid_.empty() && eqtlinfo.bxz_.empty()) {
        continue;
      }
      if (eqtlinfo.val_num_ == 0) {
        for (std::uint32_t jj = 0; jj < eqtlinfo.snp_num_; jj++) {
          float beta = eqtlinfo.bxz_[0][jj];
          float se = eqtlinfo.sexz_[0][jj];
          if (fabs(se + 9) < 1e-6) continue;
          _beta.push_back(beta);
          _se.push_back(se);
          _rs.push_back(eqtlinfo.esi_rs_[jj]);
          chr_.push_back(eqtlinfo.esi_chr_[jj]);
          _a1.push_back(eqtlinfo.esi_allele1_[jj]);
          _a2.push_back(eqtlinfo.esi_allele2_[jj]);
          bp_.push_back(eqtlinfo.esi_bp_[jj]);
          _freq.push_back(eqtlinfo.esi_freq_[jj]);
        }
      } else {
        for (std::uint32_t ii = 0; ii < eqtlinfo.prob_num_; ii++) {
          std::uint64_t proid = eqtlinfo.include_[ii];
          std::uint64_t pos = eqtlinfo.cols_[proid << 1];
          std::uint64_t pos1 = eqtlinfo.cols_[(proid << 1) + 1];
          std::uint64_t num = pos1 - pos;
          for (int jj = 0; jj < num; jj++) {
            double beta = eqtlinfo.val_[pos + jj];
            double se = eqtlinfo.val_[pos + jj + num];
            int rowid = eqtlinfo.rowid_[pos + jj];
            _beta.push_back(beta);
            _se.push_back(se);
            _rs.push_back(eqtlinfo.esi_rs_[rowid]);
            chr_.push_back(eqtlinfo.esi_chr_[rowid]);
            _a1.push_back(eqtlinfo.esi_allele1_[rowid]);
            _a2.push_back(eqtlinfo.esi_allele2_[rowid]);
            bp_.push_back(eqtlinfo.esi_bp_[rowid]);
            _freq.push_back(eqtlinfo.esi_freq_[rowid]);
          }
        }
      }

      std::vector<int> rsid(_rs.size());
      for (int l = 0; l < _rs.size(); l++) {
        iter = esi_map.find(_rs[l]);
        rsid[l] = iter->second;
      }
      for (int l = 0; l < rsid.size(); l++) {
        if (esi_a1[rsid[l]] == _a1[l] && esi_a2[rsid[l]] == _a2[l]) {
          buffer[rsid[l]] = _beta[l];
          buffer[esiNum + rsid[l]] = _se[l];
        } else if (esi_a1[rsid[l]] == _a2[l] && esi_a2[rsid[l]] == _a1[l]) {
          buffer[rsid[l]] = -1.0 * _beta[l];
          buffer[esiNum + rsid[l]] = _se[l];
        } else {
          printf("ERROR: inconsistent allele pairs of SNP %s found.\n", _rs[l].c_str());
          printf("Discrepant Allele pairs: (%s,%s) with (%s,%s).\n", esi_a1[rsid[l]].c_str(), esi_a2[rsid[l]].c_str(),
                 _a1[l].c_str(), _a2[l].c_str());
          exit(EXIT_FAILURE);
        }
      }
    }
    if (j == 0) {
      std::vector<int> ten_ints(RESERVEDUNITS);
      ten_ints[0] = ft2save;
      if (addn != -9) {
        printf("Adding the sample size  %d to the file %s.\n", addn, esdfile.c_str());
        ten_ints[1] = addn;
      } else if (ssck != -9) {
        printf("Saving the sample size %d to the file %s.\n", ssck, esdfile.c_str());
        ten_ints[1] = ssck;
      } else {
        ten_ints[1] = -9;
      }
      ten_ints[2] = static_cast<int>(esiNum);
      ten_ints[3] = epiNum;
      for (int i = 4; i < RESERVEDUNITS; i++) ten_ints[i] = -9;
      fwrite(&ten_ints[0], sizeof(int), RESERVEDUNITS, smr1);
    }
    fwrite(buffer, sizeof(float), bsize, smr1);
  }
  fclose(smr1);
  free(buffer);
  std::cout << "Effect sizes (beta) and SE for " << epiNum << " probes and " << esiNum
            << " SNPs have been saved in a binary file [" + esdfile + "]." << std::endl;
}

void save_besds_dbesd(char* outFileName, std::vector<snpinfolst>& snpinfo, std::vector<probeinfolst2>& probeinfo,
                      int addn) {
  // because read only once .esi file. so the alleles of each SNP in every .esi should be the same and in the same
  // alignment.
  //  get esd info
  long esiNum = snpinfo.size();
  long epiNum = probeinfo.size();
  std::string esdfile = std::string(outFileName) + std::string(".besd");
  FILE* smr1;
  smr1 = fopen(esdfile.c_str(), "wb");
  if (!(smr1)) {
    printf("ERROR: failed to open file %s.\n", esdfile.c_str());
    exit(EXIT_FAILURE);
  }
  std::uint32_t ft2save = DENSE_FILE_TYPE_3;

  std::uint64_t sizeperprb = sizeof(float) * esiNum * 2;
  std::uint64_t bsize = 0x7FFFFFC0;
  auto* buffer = static_cast<float*>(malloc(bsize));
  while (nullptr == buffer && bsize > sizeperprb) {
    buffer = static_cast<float*>(malloc(bsize >>= 1));
  }
  if (nullptr == buffer) {
    printf("ERROR: Can't malloc the reading buffer for %llu MB.\n", static_cast<unsigned long long>(bsize >> 20));
    exit(EXIT_FAILURE);
  } else {
    printf("%llu MB memory has been allocated as the reading buffer.\n", static_cast<unsigned long long>(bsize >> 20));
  }
  long prbperloop = bsize / sizeperprb;
  bool prtscr = false;
  std::unordered_map<std::string, int>::iterator iter;
  EqtlData eqtlinfo;
  read_esi_file(&eqtlinfo, std::string(probeinfo[0].besdpath_[0]) + ".esi", prtscr);
  if (esiNum != eqtlinfo.snp_num_) {
    printf("ERROR: the SNPs in the .esi files are not consistent. Please disable --geno-uni and have another try.\n");
    exit(EXIT_FAILURE);
  }
  int loops = ceil(1.0 * epiNum / prbperloop);
  int ssck = -9;
  double dis = 0;
  for (int j = 0; j < loops; j++) {
    progress(j, dis, loops);
    std::uint64_t numprbcurloop = prbperloop;
    if (j == loops - 1) numprbcurloop = epiNum - j * numprbcurloop;
    std::uint64_t vnum = numprbcurloop * esiNum * 2;
    for (int k = 0; k < vnum; k++) buffer[k] = -9;  // init
    std::unordered_map<std::string, int> fcurloop;
    long fnum = 0;
    std::vector<F2Prb> f2prb;
    for (int k = 0; k < numprbcurloop; k++) {
      long curPrid = j * prbperloop + k;
      if (curPrid >= probeinfo.size()) break;
      std::string prbname = probeinfo[curPrid].probe_id_;
      if (probeinfo[curPrid].besdpath_.size() > 1) {
        printf(
            "ERROR: the probe %s is found in %ld BESD files. Please check whether the SNPs are in consistency among "
            "the .esi files, if yes, please remove one of the duplicate probe then have a try, if not, please disable "
            "--geno-uni, then have a try.\n",
            prbname.c_str(), probeinfo[curPrid].besdpath_.size());
        exit(EXIT_FAILURE);
      }
      iter = fcurloop.find(probeinfo[curPrid].besdpath_[0]);
      if (iter != fcurloop.end()) {
        f2prb[iter->second].pid_.push_back(k);
      } else {
        fcurloop.emplace(probeinfo[curPrid].besdpath_[0], fnum);
        F2Prb fptmp;
        fptmp.besdpath_ = probeinfo[curPrid].besdpath_[0];
        fptmp.pid_.push_back(k);
        f2prb.push_back(fptmp);
        fnum++;
      }
    }

    for (auto& l : f2prb) {
      std::string besdfilepre = l.besdpath_;
      read_epi_file(&eqtlinfo, besdfilepre + ".epi", prtscr);

      std::string besdfile = std::string(besdfilepre) + ".besd";
      FILE* fptr = fopen(besdfile.c_str(), "rb");
      if (!fptr) {
        printf("ERROR: Couldn't open file %s\n", besdfile.c_str());
        exit(EXIT_FAILURE);
      }

      std::uint32_t filetype = readuint32(fptr);
      int descriptive = 1;
      if (filetype == SPARSE_FILE_TYPE_3 || filetype == DENSE_FILE_TYPE_3) descriptive = RESERVEDUNITS;
      std::uint64_t valNum = 0;
      std::uint64_t* ptr = nullptr;
      std::uint64_t rowSTART = 0;
      std::uint64_t valSTART = 0;
      if (filetype == SPARSE_FILE_TYPE_3F || filetype == SPARSE_FILE_TYPE_3) {
        std::uint64_t colNum = (eqtlinfo.prob_num_ << 1) + 1;
        fseek(fptr, 0L, SEEK_END);
        std::uint64_t lSize = ftell(fptr);
        fseek(fptr, 0L, SEEK_SET);
        readuint32(fptr);
        if (filetype == SPARSE_FILE_TYPE_3) {
          int tmp = readint(fptr);
          if (tmp != -9) {
            printf("The sample size is %d.\n", tmp);
            if (ssck == -9) {
              ssck = tmp;
            } else {
              if (ssck != tmp) {
                printf("ERROR: You are trying merge BESD files with different sample sizes.\n");
                exit(EXIT_FAILURE);
              }
            }
          }
          tmp = readint(fptr);
          if (tmp != eqtlinfo.snp_num_) {
            printf("ERROR: The SNPs in your .esi file are not in consistency with the one in .besd file %s.\n",
                   besdfile.c_str());
            exit(EXIT_FAILURE);
          }
          tmp = readint(fptr);
          if (tmp != eqtlinfo.prob_num_) {
            printf("ERROR: The probes in your .epi file are not in consistency with the one in .besd file %s.\n",
                   besdfile.c_str());
            exit(EXIT_FAILURE);
          }
          for (int k = 4; k < RESERVEDUNITS; k++) readint(fptr);
        }

        valNum = readuint64(fptr);
        if (filetype == SPARSE_FILE_TYPE_3F) {
          if (lSize - (sizeof(std::uint32_t) + sizeof(std::uint64_t) + colNum * sizeof(std::uint64_t) +
                       valNum * sizeof(std::uint32_t) + valNum * sizeof(float)) !=
              0) {
            printf("ERROR: wrong value number. File %s is ruined.\n", besdfile.c_str());
            exit(EXIT_FAILURE);
          }
        } else {
          if (lSize - (RESERVEDUNITS * sizeof(int) + sizeof(std::uint64_t) + colNum * sizeof(std::uint64_t) +
                       valNum * sizeof(std::uint32_t) + valNum * sizeof(float)) !=
              0) {
            printf("ERROR: wrong value number. File %s is ruined.\n", besdfile.c_str());
            exit(EXIT_FAILURE);
          }
        }

        std::uint64_t colsize = colNum * sizeof(std::uint64_t);
        auto* colbuf = static_cast<std::uint64_t*>(malloc(colsize));
        if (nullptr == colbuf) {
          printf("ERROR: Can't malloc the reading cols buffer for %llu MB.\n",
                 static_cast<unsigned long long>(colsize >> 20));
          exit(EXIT_FAILURE);
        }
        if (fread(colbuf, sizeof(std::uint64_t), colNum, fptr) != colNum) {
          printf("ERROR: File read failed!\n");
          exit(EXIT_FAILURE);
        }

        ptr = colbuf;
        rowSTART = descriptive * sizeof(int) + sizeof(std::uint64_t) + colNum * sizeof(std::uint64_t);
        valSTART = descriptive * sizeof(int) + sizeof(std::uint64_t) + colNum * sizeof(std::uint64_t) +
                   valNum * sizeof(std::uint32_t);

        for (int p : l.pid_) {
          long curPrid = j * prbperloop + p;
          std::string curprb = probeinfo[curPrid].probe_id_;
          iter = eqtlinfo.probe_name_map_.find(curprb);
          if (iter != eqtlinfo.probe_name_map_.end()) {
            std::uint64_t pid = iter->second;
            std::uint64_t pos = *(ptr + (pid << 1));       // BETA START
            std::uint64_t pos1 = *(ptr + (pid << 1) + 1);  // SE START
            std::uint64_t num = pos1 - pos;

            char* row_char_ptr;
            row_char_ptr = static_cast<char*>(malloc(sizeof(char) * 2 * num * sizeof(std::uint32_t)));
            if (row_char_ptr == nullptr) {
              fputs("Memory error", stderr);
              exit(1);
            }
            char* val_char_ptr;
            val_char_ptr = static_cast<char*>(malloc(sizeof(char) * 2 * num * sizeof(float)));
            if (val_char_ptr == nullptr) {
              fputs("Memory error", stderr);
              exit(1);
            }
            memset(row_char_ptr, 0, sizeof(char) * 2 * num * sizeof(std::uint32_t));
            memset(val_char_ptr, 0, sizeof(char) * 2 * num * sizeof(float));
            fseek(fptr, rowSTART + pos * sizeof(std::uint32_t), SEEK_SET);
            fread(row_char_ptr, sizeof(std::uint32_t), 2 * num, fptr);
            auto* row_ptr = reinterpret_cast<std::uint32_t*>(row_char_ptr);
            fseek(fptr, valSTART + pos * sizeof(float), SEEK_SET);
            fread(val_char_ptr, sizeof(float), 2 * num, fptr);
            auto* val_ptr = reinterpret_cast<float*>(val_char_ptr);
            for (int j = 0; j < num; j++) {
              std::uint32_t rid = *(row_ptr + j);
              *(buffer + p * esiNum * 2 + rid) = *(val_ptr + j);
              *(buffer + p * esiNum * 2 + rid + esiNum) = *(val_ptr + j + num);
            }

            free(row_char_ptr);
            free(val_char_ptr);
          }
        }
        free(colbuf);
      } else if (filetype == DENSE_FILE_TYPE_1 || filetype == DENSE_FILE_TYPE_3) {
        if (filetype == DENSE_FILE_TYPE_3) {
          int tmp = readint(fptr);
          if (tmp != -9) {
            printf("The sample size is %d.\n", tmp);
            if (ssck == -9) {
              ssck = tmp;
            } else {
              if (ssck != tmp) {
                printf("ERROR: You are trying merge BESD files with different sample sizes.\n");
                exit(EXIT_FAILURE);
              }
            }
          }
          tmp = readint(fptr);
          if (tmp != eqtlinfo.snp_num_) {
            printf("ERROR: The SNPs in your .esi file are not in consistency with the one in .besd file %s.\n",
                   besdfile.c_str());
            exit(EXIT_FAILURE);
          }
          tmp = readint(fptr);
          if (tmp != eqtlinfo.prob_num_) {
            printf("ERROR: The probes in your .epi file are not in consistency with the one in .besd file %s.\n",
                   besdfile.c_str());
            exit(EXIT_FAILURE);
          }
          for (int k = 4; k < RESERVEDUNITS; k++) readint(fptr);
        }

        for (int p : l.pid_) {
          long curPrid = j * prbperloop + p;
          std::string curprb = probeinfo[curPrid].probe_id_;
          iter = eqtlinfo.probe_name_map_.find(curprb);
          if (iter != eqtlinfo.probe_name_map_.end()) {
            std::uint64_t pid = iter->second;
            fseek(fptr, ((pid << 1) * eqtlinfo.snp_num_ + descriptive) << 2, SEEK_SET);
            float* wptr = buffer + p * esiNum * 2;
            fread(wptr, sizeof(char), eqtlinfo.snp_num_ << 3, fptr);
          }
        }
      } else {
        printf("Your file is in the old sparse format. please first re-make it by --beqtl-summary and --make-besd.\n");
        exit(EXIT_FAILURE);
      }
      fclose(fptr);
    }
    if (j == 0) {
      std::vector<int> ten_ints(RESERVEDUNITS);
      ten_ints[0] = ft2save;
      if (addn != -9) {
        printf("Adding the sample size  %d to the file %s.\n", addn, esdfile.c_str());
        ten_ints[1] = addn;
      } else if (ssck != -9) {
        printf("Saving the sample size %d to the file %s.\n", ssck, esdfile.c_str());
        ten_ints[1] = ssck;
      } else {
        ten_ints[1] = -9;
      }
      ten_ints[2] = static_cast<int>(esiNum);
      ten_ints[3] = static_cast<int>(epiNum);
      for (int i = 4; i < RESERVEDUNITS; i++) ten_ints[i] = -9;
      fwrite(&ten_ints[0], sizeof(int), RESERVEDUNITS, smr1);
    }
    fwrite(buffer, sizeof(float), vnum, smr1);
  }
  fclose(smr1);
  free(buffer);
  std::cout << "Effect sizes (beta) and SE for " << epiNum << " probes and " << esiNum
            << " SNPs have been saved in a binary file [" + esdfile + "]." << std::endl;
}

void save_besds_sbesd(char* outFileName, std::vector<snpinfolst>& snpinfo, std::vector<probeinfolst2>& probeinfo,
                      std::vector<std::string>& esi_rs, std::vector<std::string>& esi_a1,
                      std::vector<std::string>& esi_a2, std::vector<std::string>& smasNames, int addn) {
  // double init
  //
  std::map<std::string, int> esi_map;
  for (int j = 0; j < esi_rs.size(); j++) {
    esi_map.insert(std::pair<std::string, int>(esi_rs[j], j));
  }
  std::map<std::string, int> epi_map;
  std::map<std::string, int>::iterator iter;
  for (int j = 0; j < probeinfo.size(); j++) {
    epi_map.insert(std::pair<std::string, int>(probeinfo[j].probe_id_, j));
  }

  // get esd info
  long esiNum = snpinfo.size();
  long epiNum = probeinfo.size();
  std::string esdfile = std::string(outFileName) + std::string(".besd");
  FILE* smr1;
  smr1 = fopen(esdfile.c_str(), "wb");
  if (!(smr1)) {
    printf("ERROR: failed to open file %s.\n", esdfile.c_str());
    exit(EXIT_FAILURE);
  }
  std::uint32_t ft2save = SPARSE_FILE_TYPE_3;
  bool prtscr = false;

  EqtlData etmp;
  printf("Reading besd files....\n");
  int ssck = -9;
  double dis = 0;
  for (int i = 0; i < smasNames.size(); i++) {
    progress(i, dis, static_cast<int>(smasNames.size()));

    std::string esifile = smasNames[i] + ".esi";
    read_esi_file(&etmp, esifile, prtscr);

    std::string epifile = smasNames[i] + ".epi";
    read_epi_file(&etmp, epifile, prtscr);

    std::string besdfile = smasNames[i] + ".besd";
    FILE* fptr = fopen(besdfile.c_str(), "rb");
    if (!fptr) {
      printf("ERROR: Couldn't open file %s\n", besdfile.c_str());
      exit(EXIT_FAILURE);
    }
    std::uint32_t filetype = readuint32(fptr);
    int descriptive = 1;
    if (filetype == SPARSE_FILE_TYPE_3 || filetype == DENSE_FILE_TYPE_3) descriptive = RESERVEDUNITS;
    std::uint64_t valNum = 0;
    std::uint64_t* ptr = nullptr;
    std::uint64_t rowSTART = 0;
    std::uint64_t valSTART = 0;
    if (filetype == SPARSE_FILE_TYPE_3F || filetype == SPARSE_FILE_TYPE_3) {
      std::uint64_t colNum = (etmp.prob_num_ << 1) + 1;
      fseek(fptr, 0L, SEEK_END);
      std::uint64_t lSize = 0;
#if defined(__linux__) || defined(__APPLE__)
      long fsize = 0;
      fsize = ftell(fptr);
#elif defined _WIN32 || _WIN64
      int64_t fsize = 0;
      fsize = _ftelli64(fptr);
#endif
      if (fsize == -1) {
        fprintf(stderr, "error, ftell function error\n");
      } else {
        lSize = static_cast<std::uint64_t>(fsize);
      }

      fseek(fptr, 0L, SEEK_SET);
      readuint32(fptr);
      if (filetype == SPARSE_FILE_TYPE_3) {
        int tmp = readint(fptr);
        if (tmp != -9) {
          printf("The sample size is %d.\n", tmp);
          if (ssck == -9) {
            ssck = tmp;
          } else {
            if (ssck != tmp) {
              printf("ERROR: You are trying merge BESD files with different sample sizes.\n");
              exit(EXIT_FAILURE);
            }
          }
        }
        tmp = readint(fptr);
        if (tmp != etmp.snp_num_) {
          printf("ERROR: The SNPs in your .esi file are not in consistency with the one in .besd file %s.\n",
                 besdfile.c_str());
          exit(EXIT_FAILURE);
        }
        tmp = readint(fptr);
        if (tmp != etmp.prob_num_) {
          printf("ERROR: The probes in your .epi file are not in consistency with the one in .besd file %s.\n",
                 besdfile.c_str());
          exit(EXIT_FAILURE);
        }
        for (int k = 4; k < RESERVEDUNITS; k++) readint(fptr);
      }

      valNum = readuint64(fptr);
      if (filetype == SPARSE_FILE_TYPE_3F) {
        if (lSize - (sizeof(std::uint32_t) + sizeof(std::uint64_t) + colNum * sizeof(std::uint64_t) +
                     valNum * sizeof(std::uint32_t) + valNum * sizeof(float)) !=
            0) {
          printf("ERROR: wrong value number. File %s is ruined.\n", besdfile.c_str());
          exit(EXIT_FAILURE);
        }
      } else {
        if (lSize - (RESERVEDUNITS * sizeof(int) + sizeof(std::uint64_t) + colNum * sizeof(std::uint64_t) +
                     valNum * sizeof(std::uint32_t) + valNum * sizeof(float)) !=
            0) {
          printf("ERROR: wrong value number. File %s is ruined.\n", besdfile.c_str());
          exit(EXIT_FAILURE);
        }
      }

      std::uint64_t colsize = colNum * sizeof(std::uint64_t);
      auto* colbuf = static_cast<std::uint64_t*>(malloc(colsize));
      if (nullptr == colbuf) {
        printf("ERROR: Can't malloc the reading cols buffer for %llu MB.\n",
               static_cast<unsigned long long>(colsize >> 20));
        exit(EXIT_FAILURE);
      }
      if (fread(colbuf, sizeof(std::uint64_t), colNum, fptr) != colNum) {
        printf("ERROR: File read failed!\n");
        exit(EXIT_FAILURE);
      }

      ptr = colbuf;
      rowSTART = descriptive * sizeof(std::uint32_t) + sizeof(std::uint64_t) + colNum * sizeof(std::uint64_t);
      valSTART = descriptive * sizeof(std::uint32_t) + sizeof(std::uint64_t) + colNum * sizeof(std::uint64_t) +
                 valNum * sizeof(std::uint32_t);

      for (int j = 0; j < etmp.prob_num_; j++) {
        std::string curprb = etmp.epi_prb_id_[j];
        iter = epi_map.find(curprb);
        int prbindx = iter->second;
        if (probeinfo[prbindx].besdpath_.size() > 1) {
          std::string bpaths = probeinfo[prbindx].besdpath_[0];
          for (int thid = 1; thid < probeinfo[prbindx].besdpath_.size(); thid++)
            bpaths += ", " + probeinfo[prbindx].besdpath_[thid];
          printf("Reading summary data of the probe %s from %ld BESD files(%s).\n", curprb.c_str(),
                 probeinfo[prbindx].besdpath_.size(), bpaths.c_str());
        }

        std::uint64_t pos = *(ptr + (j << 1));       // BETA START
        std::uint64_t pos1 = *(ptr + (j << 1) + 1);  // SE START
        std::uint64_t num = pos1 - pos;
        if (num > 0) {
          auto* ridbuff = static_cast<std::uint32_t*>(malloc(num * 2 * sizeof(std::uint32_t)));
          if (nullptr == ridbuff) {
            printf("ERROR: Memory allocation error when when reading the probe %s in the file %s.\n", curprb.c_str(),
                   besdfile.c_str());
            exit(EXIT_FAILURE);
          }
          memset(ridbuff, 0, num * 2 * sizeof(std::uint32_t));
          auto* betasebuff = static_cast<float*>(malloc(num * 2 * sizeof(float)));
          if (nullptr == betasebuff) {
            printf("ERROR: Memory allocation error when when reading the probe %s in the file %s.\n", curprb.c_str(),
                   besdfile.c_str());
            exit(EXIT_FAILURE);
          }
          memset(betasebuff, 0, num * 2 * sizeof(float));

          fseek(fptr, rowSTART + pos * sizeof(std::uint32_t), SEEK_SET);
          fread(ridbuff, sizeof(std::uint32_t), 2 * num, fptr);
          fseek(fptr, valSTART + pos * sizeof(float), SEEK_SET);
          fread(betasebuff, sizeof(float), 2 * num, fptr);
          std::vector<std::string> _rs;
          std::vector<std::string> _a1;
          std::vector<std::string> _a2;
          _rs.reserve(num);
          _a1.reserve(num);
          _a2.reserve(num);
          for (int l = 0; l < num; l++) {
            _rs.push_back(etmp.esi_rs_[ridbuff[l]]);
            _a1.push_back(etmp.esi_allele1_[ridbuff[l]]);
            _a2.push_back(etmp.esi_allele2_[ridbuff[l]]);
          }
          for (int l = 0; l < _rs.size(); l++) {
            iter = esi_map.find(_rs[l]);
            int esiidx = iter->second;
            ridbuff[l] = iter->second;
            if (esi_a1[esiidx] == _a1[l] && esi_a2[esiidx] == _a2[l]) {
            } else if (esi_a1[esiidx] == _a2[l] && esi_a2[esiidx] == _a1[l]) {
              betasebuff[l] = -1.0 * betasebuff[l];
            } else {
              printf("ERROR: SNP %s with multiple alleles <%s,%s> and <%s,%s> does not pass the allele check.\n",
                     _rs[l].c_str(), esi_a1[esiidx].c_str(), esi_a2[esiidx].c_str(), _a1[l].c_str(), _a2[l].c_str());
              exit(EXIT_FAILURE);
            }
          }
          // if geno in uniform, etmp._esi_rs identifies with esi_rs, ridbuff identifies with rsid

          if (probeinfo[prbindx].vnum_ == 0) {
            probeinfo[prbindx].rowid_ = ridbuff;
            probeinfo[prbindx].beta_se_ = betasebuff;
            probeinfo[prbindx].vnum_ = num;
          } else {
            std::map<int, int> rid_map;
            for (int l = 0; l < probeinfo[prbindx].vnum_; l++) {
              rid_map.insert(std::pair<int, int>(probeinfo[prbindx].rowid_[l], l));
            }
            int ridsize = rid_map.size();
            std::vector<int> keepid;
            for (int l = 0; l < num; l++) {
              if (fabs(betasebuff[l + num] + 9) > 1e-6) {
                rid_map.insert(std::pair<int, int>(ridbuff[l], ridsize));
                if (ridsize < rid_map.size()) {
                  keepid.push_back(l);
                  ridsize++;
                } else {
                  printf(
                      "WARNING: duplicated SNP %s for the probe %s found in current summary data file\"%s\" and the "
                      "besd file(s) read before. This one would be skipped. Please make sure they are the same.\n",
                      _rs[l].c_str(), curprb.c_str(), besdfile.c_str());
                }

              } else {
                printf("WARNING: SNP %s  with \"NA\" value found and skipped.\n", _rs[l].c_str());
              }
            }
            long num_new = probeinfo[prbindx].vnum_ + keepid.size();
            auto* rid_new = static_cast<std::uint32_t*>(malloc(num_new * 2 * sizeof(std::uint32_t)));
            if (nullptr == rid_new) {
              printf("ERROR: Memory allocation error when when merging data of probe %s.\n", curprb.c_str());
              exit(EXIT_FAILURE);
            }
            memset(rid_new, 0, num_new * 2 * sizeof(std::uint32_t));
            auto* betase_new = static_cast<float*>(malloc(num_new * 2 * sizeof(float)));
            if (nullptr == betase_new) {
              printf("ERROR: Memory allocation error when when merging data of probe %s.\n", curprb.c_str());
              exit(EXIT_FAILURE);
            }
            memset(betase_new, 0, num_new * 2 * sizeof(float));

            if (keepid.size() < num) {
              memcpy(rid_new, probeinfo[prbindx].rowid_, probeinfo[prbindx].vnum_ * sizeof(std::uint32_t));
              for (int l = 0; l < keepid.size(); l++) *(rid_new + probeinfo[prbindx].vnum_ + l) = *(ridbuff + keepid[l]);
              memcpy(rid_new + probeinfo[prbindx].vnum_ + keepid.size(), rid_new,
                     (probeinfo[prbindx].vnum_ + keepid.size()) * sizeof(std::uint32_t));

              memcpy(betase_new, probeinfo[prbindx].beta_se_, probeinfo[prbindx].vnum_ * sizeof(float));
              for (int l = 0; l < keepid.size(); l++)
                *(betase_new + probeinfo[prbindx].vnum_ + l) = *(betasebuff + keepid[l]);
              memcpy(betase_new + probeinfo[prbindx].vnum_ + keepid.size(),
                     probeinfo[prbindx].beta_se_ + probeinfo[prbindx].vnum_, probeinfo[prbindx].vnum_ * sizeof(float));
              for (int l = 0; l < keepid.size(); l++)
                *(betase_new + 2 * probeinfo[prbindx].vnum_ + keepid.size() + l) = *(betasebuff + num + keepid[l]);

            } else {
              memcpy(rid_new, probeinfo[prbindx].rowid_, probeinfo[prbindx].vnum_ * sizeof(std::uint32_t));
              memcpy(rid_new + probeinfo[prbindx].vnum_, ridbuff, num * sizeof(std::uint32_t));
              memcpy(rid_new + probeinfo[prbindx].vnum_ + num, rid_new,
                     (probeinfo[prbindx].vnum_ + num) * sizeof(std::uint32_t));

              memcpy(betase_new, probeinfo[prbindx].beta_se_, probeinfo[prbindx].vnum_ * sizeof(float));
              memcpy(betase_new + probeinfo[prbindx].vnum_, betasebuff, num * sizeof(float));
              memcpy(betase_new + probeinfo[prbindx].vnum_ + num, probeinfo[prbindx].beta_se_ + probeinfo[prbindx].vnum_,
                     probeinfo[prbindx].vnum_ * sizeof(float));
              memcpy(betase_new + 2 * probeinfo[prbindx].vnum_ + num, betasebuff + num, num * sizeof(float));
            }
            free(ridbuff);
            free(betasebuff);
            free(probeinfo[prbindx].rowid_);
            free(probeinfo[prbindx].beta_se_);
            probeinfo[prbindx].rowid_ = rid_new;
            probeinfo[prbindx].beta_se_ = betase_new;
            probeinfo[prbindx].vnum_ = num_new;
          }
          // no memory free here. later.
        } else {
          printf("Probe %s has no values in BESD file %s.\n", curprb.c_str(), besdfile.c_str());
        }
      }

      free(colbuf);
    } else if (filetype == DENSE_FILE_TYPE_1 || filetype == DENSE_FILE_TYPE_3) {
      if (filetype == DENSE_FILE_TYPE_3) {
        int tmp = readint(fptr);
        if (tmp != -9) {
          printf("The sample size is %d.\n", tmp);
          if (ssck == -9) {
            ssck = tmp;
          } else {
            if (ssck != tmp) {
              printf("ERROR: You are trying merge BESD files with different sample sizes.\n");
              exit(EXIT_FAILURE);
            }
          }
        }
        tmp = readint(fptr);
        if (tmp != etmp.snp_num_) {
          printf("ERROR: The SNPs in your .esi file are not in consistency with the one in .besd file %s.\n",
                 besdfile.c_str());
          exit(EXIT_FAILURE);
        }
        tmp = readint(fptr);
        if (tmp != etmp.prob_num_) {
          printf("ERROR: The probes in your .epi file are not in consistency with the one in .besd file %s.\n",
                 besdfile.c_str());
          exit(EXIT_FAILURE);
        }
        for (int k = 4; k < RESERVEDUNITS; k++) readint(fptr);
      }

      auto* tmpbetase = static_cast<float*>(malloc(sizeof(float) * etmp.snp_num_ << 1));
      if (nullptr == tmpbetase) {
        printf("ERROR: Can't malloc the reading cols buffer for %llu MB.\n",
               static_cast<unsigned long long>(etmp.snp_num_ >> 17));
        exit(EXIT_FAILURE);
      }

      for (int j = 0; j < etmp.prob_num_; j++) {
        std::string curprb = etmp.epi_prb_id_[j];
        iter = epi_map.find(curprb);
        int prbindx = iter->second;
        if (probeinfo[prbindx].besdpath_.size() > 1) {
          std::string bpaths = probeinfo[prbindx].besdpath_[0];
          for (int thid = 1; thid < probeinfo[prbindx].besdpath_.size(); thid++)
            bpaths += ", " + probeinfo[prbindx].besdpath_[thid];
          printf("Reading summary data of the probe %s from %ld BESD files(%s).\n", curprb.c_str(),
                 probeinfo[prbindx].besdpath_.size(), bpaths.c_str());
        }
        memset(tmpbetase, 0, sizeof(float) * etmp.snp_num_ << 1);
        fseek(fptr, ((j << 1) * etmp.snp_num_ + descriptive) << 2, SEEK_SET);
        fread(tmpbetase, sizeof(float), etmp.snp_num_ << 1, fptr);
        std::uint64_t realnum = 0;
        for (int k = 0; k < etmp.snp_num_; k++)
          if (tmpbetase[etmp.snp_num_ + k] + 9 > 1e-6) realnum++;
        if (realnum > 0) {
          auto* ridbuff = static_cast<std::uint32_t*>(malloc(realnum * 2 * sizeof(std::uint32_t)));
          if (nullptr == ridbuff) {
            printf("ERROR: Memory allocation error when when reading the probe %s in the file %s.\n", curprb.c_str(),
                   besdfile.c_str());
            exit(EXIT_FAILURE);
          }
          memset(ridbuff, 0, realnum * 2 * sizeof(std::uint32_t));
          auto* betasebuff = static_cast<float*>(malloc(realnum * 2 * sizeof(float)));
          if (nullptr == betasebuff) {
            printf("ERROR: Memory allocation error when when reading the probe %s in the file %s.\n", curprb.c_str(),
                   besdfile.c_str());
            exit(EXIT_FAILURE);
          }
          memset(betasebuff, 0, realnum * 2 * sizeof(std::uint32_t));
          std::uint64_t numcount = 0;
          for (int k = 0; k < etmp.snp_num_; k++) {
            if (tmpbetase[etmp.snp_num_ + k] + 9 > 1e-6) {
              ridbuff[numcount] = k;
              ridbuff[realnum + numcount] = k;
              betasebuff[numcount] = tmpbetase[k];
              betasebuff[realnum + numcount] = tmpbetase[etmp.snp_num_ + k];
              numcount++;
            }
          }

          std::vector<std::string> _rs;
          std::vector<std::string> _a1;
          std::vector<std::string> _a2;
          _rs.reserve(realnum);
          _a1.reserve(realnum);
          _a2.reserve(realnum);
          for (int l = 0; l < realnum; l++) {
            _rs.push_back(etmp.esi_rs_[ridbuff[l]]);
            _a1.push_back(etmp.esi_allele1_[ridbuff[l]]);
            _a2.push_back(etmp.esi_allele2_[ridbuff[l]]);
          }
          for (int l = 0; l < _rs.size(); l++) {
            iter = esi_map.find(_rs[l]);
            int esiidx = iter->second;
            ridbuff[l] = iter->second;
            if (esi_a1[esiidx] == _a1[l] && esi_a2[esiidx] == _a2[l]) {
            } else if (esi_a1[esiidx] == _a2[l] && esi_a2[esiidx] == _a1[l]) {
              betasebuff[l] = -1.0 * betasebuff[l];
            } else {
              printf("ERROR: SNP %s with multiple alleles <%s,%s> and <%s,%s> does not pass the allele check.\n",
                     _rs[l].c_str(), esi_a1[esiidx].c_str(), esi_a2[esiidx].c_str(), _a1[l].c_str(), _a2[l].c_str());
              exit(EXIT_FAILURE);
            }
          }
          // if geno in uniform, etmp._esi_rs identifies with esi_rs, ridbuff identifies with rsid

          if (probeinfo[prbindx].vnum_ == 0) {
            probeinfo[prbindx].rowid_ = ridbuff;
            probeinfo[prbindx].beta_se_ = betasebuff;
            probeinfo[prbindx].vnum_ = realnum;
          } else {
            std::map<int, int> rid_map;
            for (int l = 0; l < probeinfo[prbindx].vnum_; l++) {
              rid_map.insert(std::pair<int, int>(probeinfo[prbindx].rowid_[l], l));
            }
            int ridsize = rid_map.size();
            std::vector<int> keepid;
            for (int l = 0; l < realnum; l++) {
              rid_map.insert(std::pair<int, int>(ridbuff[l], ridsize));
              if (ridsize < rid_map.size()) {
                keepid.push_back(l);
                ridsize++;
              } else {
                printf(
                    "WARNING: duplicated SNP %s for the probe %s found in current summary data file\"%s\" and the "
                    "besd file(s) read before. This one would be skipped. Please make sure they are the same.\n",
                    _rs[l].c_str(), curprb.c_str(), besdfile.c_str());
              }
            }
            long num_new = probeinfo[prbindx].vnum_ + keepid.size();
            auto* rid_new = static_cast<std::uint32_t*>(malloc(num_new * 2 * sizeof(std::uint32_t)));
            if (nullptr == rid_new) {
              printf("ERROR: Memory allocation error when when merging data of probe %s.\n", curprb.c_str());
              exit(EXIT_FAILURE);
            }
            memset(rid_new, 0, num_new * 2 * sizeof(std::uint32_t));
            auto* betase_new = static_cast<float*>(malloc(num_new * 2 * sizeof(float)));
            if (nullptr == betase_new) {
              printf("ERROR: Memory allocation error when when merging data of probe %s.\n", curprb.c_str());
              exit(EXIT_FAILURE);
            }
            memset(betase_new, 0, num_new * 2 * sizeof(float));

            if (keepid.size() < realnum) {
              memcpy(rid_new, probeinfo[prbindx].rowid_, probeinfo[prbindx].vnum_ * sizeof(std::uint32_t));
              for (int l = 0; l < keepid.size(); l++) *(rid_new + probeinfo[prbindx].vnum_ + l) = *(ridbuff + keepid[l]);
              memcpy(rid_new + probeinfo[prbindx].vnum_ + keepid.size(), rid_new,
                     (probeinfo[prbindx].vnum_ + keepid.size()) * sizeof(std::uint32_t));

              memcpy(betase_new, probeinfo[prbindx].beta_se_, probeinfo[prbindx].vnum_ * sizeof(float));
              for (int l = 0; l < keepid.size(); l++)
                *(betase_new + probeinfo[prbindx].vnum_ + l) = *(betasebuff + keepid[l]);
              memcpy(betase_new + probeinfo[prbindx].vnum_ + keepid.size(),
                     probeinfo[prbindx].beta_se_ + probeinfo[prbindx].vnum_, probeinfo[prbindx].vnum_ * sizeof(float));
              for (int l = 0; l < keepid.size(); l++)
                *(betase_new + 2 * probeinfo[prbindx].vnum_ + keepid.size() + l) = *(betasebuff + realnum + keepid[l]);

            } else {
              memcpy(rid_new, probeinfo[prbindx].rowid_, probeinfo[prbindx].vnum_ * sizeof(std::uint32_t));
              memcpy(rid_new + probeinfo[prbindx].vnum_, ridbuff, realnum * sizeof(std::uint32_t));
              memcpy(rid_new + probeinfo[prbindx].vnum_ + realnum, rid_new,
                     (probeinfo[prbindx].vnum_ + realnum) * sizeof(std::uint32_t));

              memcpy(betase_new, probeinfo[prbindx].beta_se_, probeinfo[prbindx].vnum_ * sizeof(float));
              memcpy(betase_new + probeinfo[prbindx].vnum_, betasebuff, realnum * sizeof(float));
              memcpy(betase_new + probeinfo[prbindx].vnum_ + realnum,
                     probeinfo[prbindx].beta_se_ + probeinfo[prbindx].vnum_, probeinfo[prbindx].vnum_ * sizeof(float));
              memcpy(betase_new + 2 * probeinfo[prbindx].vnum_ + realnum, betasebuff + realnum, realnum * sizeof(float));
            }
            free(ridbuff);
            free(betasebuff);
            free(probeinfo[prbindx].rowid_);
            free(probeinfo[prbindx].beta_se_);
            probeinfo[prbindx].rowid_ = rid_new;
            probeinfo[prbindx].beta_se_ = betase_new;
            probeinfo[prbindx].vnum_ = num_new;
          }

        } else {
          printf("Probe %s has no values in BESD file %s.\n", curprb.c_str(), besdfile.c_str());
        }
      }
      free(tmpbetase);
    } else {
      printf("Your file is in the old sparse format. please first re-make it by --beqtl-summary and --make-besd.\n");
      exit(EXIT_FAILURE);
    }
    fclose(fptr);
  }
  std::vector<std::uint64_t> cols((epiNum << 1) + 1);
  std::uint64_t valNum = 0;
  cols[0] = 0;

  for (int j = 0; j < epiNum; j++) {
    std::uint64_t real_num = probeinfo[j].vnum_;
    cols[(j << 1) + 1] = real_num + cols[j << 1];
    cols[(j + 1) << 1] = (real_num << 1) + cols[j << 1];
    valNum += real_num * 2;
  }
  std::vector<int> ten_ints(RESERVEDUNITS);
  ten_ints[0] = ft2save;
  if (addn != -9) {
    printf("Adding the sample size  %d to the file %s.\n", addn, esdfile.c_str());
    ten_ints[1] = addn;
  } else if (ssck != -9) {
    printf("Saving the sample size %d to the file %s.\n", ssck, esdfile.c_str());
    ten_ints[1] = ssck;
  } else {
    ten_ints[1] = -9;
  }
  ten_ints[2] = static_cast<int>(esiNum);
  ten_ints[3] = static_cast<int>(epiNum);
  for (int i = 4; i < RESERVEDUNITS; i++) ten_ints[i] = -9;
  fwrite(&ten_ints[0], sizeof(int), RESERVEDUNITS, smr1);

  fwrite(&valNum, sizeof(std::uint64_t), 1, smr1);
  fwrite(&cols[0], sizeof(std::uint64_t), cols.size(), smr1);
  double disp = 0;
  for (int j = 0; j < epiNum; j++) {
    progress(j, disp, static_cast<int>(epiNum));
    fwrite(probeinfo[j].rowid_, sizeof(std::uint32_t), probeinfo[j].vnum_ * 2, smr1);
  }
  for (int j = 0; j < epiNum; j++) {
    fwrite(probeinfo[j].beta_se_, sizeof(float), probeinfo[j].vnum_ * 2, smr1);
  }
  fclose(smr1);
  for (int j = 0; j < epiNum; j++) {
    free(probeinfo[j].beta_se_);
    probeinfo[j].beta_se_ = nullptr;
    free(probeinfo[j].rowid_);
    probeinfo[j].rowid_ = nullptr;
  }
  std::cout << "Effect sizes (beta) and SE for " << epiNum << " probes and " << esiNum
            << " SNPs have been saved in a binary file [" + esdfile + "]." << std::endl;
}
void save_besds_sbesd(char* outFileName, std::vector<snpinfolst>& snpinfo, std::vector<probeinfolst2>& probeinfo,
                      std::vector<std::string>& smasNames, int addn) {
  std::map<std::string, int> epi_map;
  std::map<std::string, int>::iterator iter;
  for (int j = 0; j < probeinfo.size(); j++) {
    epi_map.insert(std::pair<std::string, int>(probeinfo[j].probe_id_, j));
  }
  // get esd info
  long esiNum = snpinfo.size();
  long epiNum = probeinfo.size();
  std::string esdfile = std::string(outFileName) + std::string(".besd");
  FILE* smr1;
  smr1 = fopen(esdfile.c_str(), "wb");
  if (!(smr1)) {
    printf("ERROR: failed to open file %s.\n", esdfile.c_str());
    exit(EXIT_FAILURE);
  }
  std::uint32_t ft2save = SPARSE_FILE_TYPE_3;
  bool prtscr = false;

  EqtlData etmp;
  read_esi_file(&etmp, std::string(probeinfo[0].besdpath_[0]) + ".esi", prtscr);
  if (esiNum != etmp.snp_num_) {
    printf("ERROR: The SNPs in your .esi files are not in consistency, please disable --geno-uni, then have a try.\n");
    exit(EXIT_FAILURE);
  }
  printf("Reading besd files....\n");

  int ssck = -9;
  double disp = 0;
  for (int i = 0; i < smasNames.size(); i++) {
    progress(i, disp, static_cast<int>(smasNames.size()));

    std::string epifile = smasNames[i] + ".epi";
    read_epi_file(&etmp, epifile, prtscr);

    std::string besdfile = smasNames[i] + ".besd";
    FILE* fptr = fopen(besdfile.c_str(), "rb");
    if (!fptr) {
      printf("ERROR: Couldn't open file %s\n", besdfile.c_str());
      exit(EXIT_FAILURE);
    }
    std::uint32_t filetype = readuint32(fptr);
    int descriptive = 1;
    if (filetype == SPARSE_FILE_TYPE_3 || filetype == DENSE_FILE_TYPE_3) descriptive = RESERVEDUNITS;
    std::uint64_t valNum = 0;
    std::uint64_t* ptr = nullptr;
    std::uint64_t rowSTART = 0;
    std::uint64_t valSTART = 0;
    if (filetype == SPARSE_FILE_TYPE_3F || filetype == SPARSE_FILE_TYPE_3) {
      std::uint64_t colNum = (etmp.prob_num_ << 1) + 1;
      fseek(fptr, 0L, SEEK_END);
      std::uint64_t lSize = ftell(fptr);
      fseek(fptr, 0L, SEEK_SET);
      readuint32(fptr);
      if (filetype == SPARSE_FILE_TYPE_3) {
        int tmp = readint(fptr);
        if (tmp != -9) {
          printf("The sample size is %d.\n", tmp);
          if (ssck == -9) {
            ssck = tmp;
          } else {
            if (ssck != tmp) {
              printf("ERROR: You are trying merge BESD files with different sample sizes.\n");
              exit(EXIT_FAILURE);
            }
          }
        }
        tmp = readint(fptr);
        if (tmp != etmp.snp_num_) {
          printf("ERROR: The SNPs in your .esi file are not in consistency with the one in .besd file %s.\n",
                 besdfile.c_str());
          exit(EXIT_FAILURE);
        }
        tmp = readint(fptr);
        if (tmp != etmp.prob_num_) {
          printf("ERROR: The probes in your .epi file are not in consistency with the one in .besd file %s.\n",
                 besdfile.c_str());
          exit(EXIT_FAILURE);
        }
        for (int k = 4; k < RESERVEDUNITS; k++) readint(fptr);
      }
      valNum = readuint64(fptr);
      if (filetype == SPARSE_FILE_TYPE_3F) {
        if (lSize - (sizeof(std::uint32_t) + sizeof(std::uint64_t) + colNum * sizeof(std::uint64_t) +
                     valNum * sizeof(std::uint32_t) + valNum * sizeof(float)) !=
            0) {
          printf("ERROR: wrong value number. File %s is ruined.\n", besdfile.c_str());
          exit(EXIT_FAILURE);
        }
      } else {
        if (lSize - (RESERVEDUNITS * sizeof(int) + sizeof(std::uint64_t) + colNum * sizeof(std::uint64_t) +
                     valNum * sizeof(std::uint32_t) + valNum * sizeof(float)) !=
            0) {
          printf("ERROR: wrong value number. File %s is ruined.\n", besdfile.c_str());
          exit(EXIT_FAILURE);
        }
      }

      std::uint64_t colsize = colNum * sizeof(std::uint64_t);
      auto* colbuf = static_cast<std::uint64_t*>(malloc(colsize));
      if (nullptr == colbuf) {
        printf("ERROR: Can't malloc the reading cols buffer for %llu MB.\n",
               static_cast<unsigned long long>(colsize >> 20));
        exit(EXIT_FAILURE);
      }
      if (fread(colbuf, sizeof(std::uint64_t), colNum, fptr) != colNum) {
        printf("ERROR: File read failed!\n");
        exit(EXIT_FAILURE);
      }

      ptr = colbuf;
      rowSTART = descriptive * sizeof(int) + sizeof(std::uint64_t) + colNum * sizeof(std::uint64_t);
      valSTART = descriptive * sizeof(int) + sizeof(std::uint64_t) + colNum * sizeof(std::uint64_t) +
                 valNum * sizeof(std::uint32_t);

      for (int j = 0; j < etmp.prob_num_; j++) {
        std::string curprb = etmp.epi_prb_id_[j];
        iter = epi_map.find(curprb);
        int prbindx = iter->second;
        if (probeinfo[prbindx].besdpath_.size() > 1)  // or if(probeinfo[prbindx].beta_se.size()>0)
        {
          printf(
              "ERROR: Probe %s is found in %ld BESD files. please check wether the SNPs are in consistency among .esi "
              "files, if yes, please remove one of the duplicated probe then have a try, if no, please disable "
              "--geno-uni, then have a try.\n",
              curprb.c_str(), probeinfo[prbindx].besdpath_.size());
          exit(EXIT_FAILURE);
        }

        std::uint64_t pos = *(ptr + (j << 1));       // BETA START
        std::uint64_t pos1 = *(ptr + (j << 1) + 1);  // SE START
        std::uint64_t num = pos1 - pos;
        if (num > 0) {
          auto* ridbuff = static_cast<std::uint32_t*>(malloc(num * 2 * sizeof(std::uint32_t)));
          if (nullptr == ridbuff) {
            printf("ERROR: Memory allocation error when when reading the probe %s in the file %s.\n", curprb.c_str(),
                   besdfile.c_str());
            exit(EXIT_FAILURE);
          }
          memset(ridbuff, 0, num * 2 * sizeof(std::uint32_t));
          auto* betasebuff = static_cast<float*>(malloc(num * 2 * sizeof(float)));
          if (nullptr == betasebuff) {
            printf("ERROR: Memory allocation error when when reading the probe %s in the file %s.\n", curprb.c_str(),
                   besdfile.c_str());
            exit(EXIT_FAILURE);
          }
          memset(betasebuff, 0, num * 2 * sizeof(float));

          fseek(fptr, rowSTART + pos * sizeof(std::uint32_t), SEEK_SET);
          fread(ridbuff, sizeof(std::uint32_t), 2 * num, fptr);
          probeinfo[prbindx].rowid_ = ridbuff;
          fseek(fptr, valSTART + pos * sizeof(float), SEEK_SET);
          fread(betasebuff, sizeof(float), 2 * num, fptr);
          probeinfo[prbindx].beta_se_ = betasebuff;
          probeinfo[prbindx].vnum_ = num;

          // no memory free here. later.
        } else {
        }
      }

      free(colbuf);
    } else if (filetype == DENSE_FILE_TYPE_1 || filetype == DENSE_FILE_TYPE_3) {
      if (filetype == DENSE_FILE_TYPE_3) {
        int tmp = readint(fptr);
        if (tmp != -9) {
          printf("The sample size is %d.\n", tmp);
          if (ssck == -9) {
            ssck = tmp;
          } else {
            if (ssck != tmp) {
              printf("ERROR: You are trying merge BESD files with different sample sizes.\n");
              exit(EXIT_FAILURE);
            }
          }
        }
        tmp = readint(fptr);
        if (tmp != etmp.snp_num_) {
          printf("ERROR: The SNPs in your .esi file are not in consistency with the one in .besd file %s.\n",
                 besdfile.c_str());
          exit(EXIT_FAILURE);
        }
        tmp = readint(fptr);
        if (tmp != etmp.prob_num_) {
          printf("ERROR: The probes in your .epi file are not in consistency with the one in .besd file %s.\n",
                 besdfile.c_str());
          exit(EXIT_FAILURE);
        }
        for (int k = 4; k < RESERVEDUNITS; k++) readint(fptr);
      }

      auto* tmpbetase = static_cast<float*>(malloc(sizeof(float) * etmp.snp_num_ << 1));
      if (nullptr == tmpbetase) {
        printf("ERROR: Can't malloc the reading cols buffer for %llu MB.\n",
               static_cast<unsigned long long>(etmp.snp_num_ >> 17));
        exit(EXIT_FAILURE);
      }

      for (int j = 0; j < etmp.prob_num_; j++) {
        std::string curprb = etmp.epi_prb_id_[j];
        iter = epi_map.find(curprb);
        int prbindx = iter->second;
        if (probeinfo[prbindx].besdpath_.size() > 1) {
          printf(
              "ERROR: Probe %s is found in %ld BESD files. please check wether the SNPs are in consistency among .esi "
              "files, if yes, please remove one of the duplicated probe then have a try, if no, please disable "
              "--geno-uni, then have a try.\n",
              curprb.c_str(), probeinfo[prbindx].besdpath_.size());
          exit(EXIT_FAILURE);
        }
        memset(tmpbetase, 0, sizeof(float) * etmp.snp_num_ << 1);
        fseek(fptr, ((j << 1) * etmp.snp_num_ + descriptive) << 2, SEEK_SET);
        fread(tmpbetase, sizeof(float), etmp.snp_num_ << 1, fptr);
        std::uint64_t realnum = 0;
        for (int k = 0; k < etmp.snp_num_; k++)
          if (fabs(tmpbetase[etmp.snp_num_ + k] + 9) > 1e-6) realnum++;
        probeinfo[prbindx].vnum_ = realnum;
        auto* ridbuff = static_cast<std::uint32_t*>(malloc(realnum * 2 * sizeof(std::uint32_t)));
        if (nullptr == ridbuff) {
          printf("ERROR: Memory allocation error when when reading the probe %s in the file %s.\n", curprb.c_str(),
                 besdfile.c_str());
          exit(EXIT_FAILURE);
        }
        memset(ridbuff, 0, realnum * 2 * sizeof(std::uint32_t));
        auto* betasebuff = static_cast<float*>(malloc(realnum * 2 * sizeof(float)));
        if (nullptr == betasebuff) {
          printf("ERROR: Memory allocation error when when reading the probe %s in the file %s.\n", curprb.c_str(),
                 besdfile.c_str());
          exit(EXIT_FAILURE);
        }
        memset(betasebuff, 0, realnum * 2 * sizeof(std::uint32_t));
        realnum = 0;
        for (int k = 0; k < etmp.snp_num_; k++) {
          if (fabs(tmpbetase[etmp.snp_num_ + k] + 9) > 1e-6) {
            ridbuff[realnum] = k;
            betasebuff[realnum] = tmpbetase[k];
            realnum++;
          }
        }
        for (int k = 0; k < etmp.snp_num_; k++) {
          if (fabs(tmpbetase[etmp.snp_num_ + k] + 9) > 1e-6) {
            ridbuff[realnum] = k;
            betasebuff[realnum] = tmpbetase[etmp.snp_num_ + k];
            realnum++;
          }
        }
        probeinfo[prbindx].rowid_ = ridbuff;
        probeinfo[prbindx].beta_se_ = betasebuff;
      }
      free(tmpbetase);
    } else {
      printf("Your file is in the old sparse format. please first re-make it by --beqtl-summary and --make-besd.\n");
      exit(EXIT_FAILURE);
    }
    fclose(fptr);
  }

  std::vector<std::uint64_t> cols((epiNum << 1) + 1);
  std::uint64_t valNum = 0;
  cols[0] = 0;

  for (int j = 0; j < epiNum; j++) {
    std::uint64_t real_num = probeinfo[j].vnum_;
    cols[(j << 1) + 1] = real_num + cols[j << 1];
    cols[(j + 1) << 1] = (real_num << 1) + cols[j << 1];
    valNum += real_num * 2;
  }

  std::vector<int> ten_ints(RESERVEDUNITS);
  ten_ints[0] = ft2save;
  if (addn != -9) {
    printf("Adding the sample size  %d to the file %s.\n", addn, esdfile.c_str());
    ten_ints[1] = addn;
  } else if (ssck != -9) {
    printf("Saving the sample size %d to the file %s.\n", ssck, esdfile.c_str());
    ten_ints[1] = ssck;
  } else {
    ten_ints[1] = -9;
  }
  ten_ints[2] = static_cast<int>(esiNum);
  ten_ints[3] = static_cast<int>(epiNum);
  for (int i = 4; i < RESERVEDUNITS; i++) ten_ints[i] = -9;
  fwrite(&ten_ints[0], sizeof(int), RESERVEDUNITS, smr1);

  fwrite(&valNum, sizeof(std::uint64_t), 1, smr1);
  fwrite(&cols[0], sizeof(std::uint64_t), cols.size(), smr1);
  disp = 0;
  for (int j = 0; j < epiNum; j++) {
    fwrite(probeinfo[j].rowid_, sizeof(std::uint32_t), probeinfo[j].vnum_ * 2, smr1);
  }

  for (int j = 0; j < epiNum; j++) {
    progress(j, disp, static_cast<int>(epiNum));
    fwrite(probeinfo[j].beta_se_, sizeof(float), probeinfo[j].vnum_ * 2, smr1);
  }
  fclose(smr1);
  for (int j = 0; j < epiNum; j++) {
    free(probeinfo[j].beta_se_);
    probeinfo[j].beta_se_ = nullptr;
    free(probeinfo[j].rowid_);
    probeinfo[j].rowid_ = nullptr;
  }
  std::cout << "Effect sizes (beta) and SE for " << epiNum << " probes and " << esiNum
            << " SNPs have been saved in a file [" + esdfile + "]." << std::endl;
}

void save_slct_besds_sbesd(char* outFileName, std::vector<probeinfolst2>& probeinfo, std::vector<std::string>& esi_rs,
                           std::vector<std::string>& esi_a1, std::vector<std::string>& esi_a2, int cis_itvl,
                           int trans_itvl, float transThres, float restThres, std::vector<std::string>& smasNames,
                           int addn) {
  std::map<std::string, int> esi_map;
  for (int j = 0; j < esi_rs.size(); j++) {
    esi_map.insert(std::pair<std::string, int>(esi_rs[j], j));
  }

  std::map<std::string, int> epi_map;
  std::map<std::string, int>::iterator iter;
  for (int j = 0; j < probeinfo.size(); j++) {
    epi_map.insert(std::pair<std::string, int>(probeinfo[j].probe_id_, j));
  }

  // get esd info
  long epiNum = probeinfo.size();
  std::string esdfile = std::string(outFileName) + std::string(".besd");
  FILE* smr1;
  smr1 = fopen(esdfile.c_str(), "wb");
  if (!(smr1)) {
    printf("ERROR: failed to open file %s.\n", esdfile.c_str());
    exit(EXIT_FAILURE);
  }
  std::uint32_t ft2save = SPARSE_FILE_TYPE_3;

  std::vector<std::uint64_t> cols((epiNum << 1) + 1);
  ;
  std::vector<std::uint32_t> rowids;
  std::vector<float> val;
  cols[0] = 0;
  bool prtscr = false;

  // log file
  FILE* logfile = nullptr;
  std::string logfname = std::string(outFileName) + ".summary";
  logfile = fopen(logfname.c_str(), "w");
  if (!(logfile)) {
    printf("Error: Failed to open log file.\n");
    exit(1);
  }
  std::string logstr = "cis-window:\t" + itos(cis_itvl) + "Kb\ntrans-window:\t" + itos(trans_itvl) +
                       "Kb\np-value threshold of trans:\t" + dtos(transThres) + "\np-value threshold of others:\t" +
                       dtos(restThres) + "\n";
  logstr +=
      "\ncis region is indicated by [Chr, Start bp, End bp, nsnp];\ntrans region is indicated \
            by <Chr, Start bp, End bp, nsnp>;\nthe number of other SNPs selected is indicated by (NumSNPs beyond cis and trans).\n";
  logstr +=
      "\n{ProbeID, ProbeChr, "
      "ProbeBP}\t[Chr,cis_startBP,cis_endBP,NumSNPs]\t<Chr,trans_startBP,trans_endBP,NumSNPs>\t(NumSNPs)\n";
  fputs(logstr.c_str(), logfile);
  fflush(logfile);

  cis_itvl = cis_itvl * 1000;
  trans_itvl = trans_itvl * 1000;

  std::vector<snpinfolst> snpinfo;
  int ssck = -9;
  double disp = 0;
  EqtlData eqtlinfo;

  for (int j = 0; j < epiNum; j++) {
    progress(j, disp, static_cast<int>(epiNum));

    std::string prbname = probeinfo[j].probe_id_;
    std::vector<std::uint32_t> tmprid;
    std::vector<float> tmpse;

    snpinfo.clear();
    std::map<std::string, int> snp_map;
    long snpmapsize = 0;
    for (const auto& k : probeinfo[j].besdpath_) {
      read_epi_file(&eqtlinfo, std::string(k) + ".epi", prtscr);
      extract_eqtl_single_probe(&eqtlinfo, prbname, prtscr);
      read_esi_file(&eqtlinfo, std::string(k) + ".esi", prtscr);
      int tmp = shown(std::string(k));
      if (tmp != -9) {
        printf("The sample size is %d.\n", tmp);
        if (ssck == -9) {
          ssck = tmp;
        } else {
          if (ssck != tmp) {
            printf("ERROR: You are trying merge BESD files with different sample sizes.\n");
            exit(EXIT_FAILURE);
          }
        }
      }

      read_besd_file(&eqtlinfo, std::string(k) + ".besd", prtscr);

      if (eqtlinfo.rowid_.empty() && eqtlinfo.bxz_.empty()) {
        continue;
      }
      if (eqtlinfo.val_num_ == 0) {
        for (std::uint32_t jj = 0; jj < eqtlinfo.snp_num_; jj++) {
          float beta = eqtlinfo.bxz_[0][jj];
          float se = eqtlinfo.sexz_[0][jj];
          if (fabs(se + 9) < 1e-6) continue;
          snp_map.insert(std::pair<std::string, int>(eqtlinfo.esi_rs_[jj], snpmapsize));
          if (snpmapsize < snp_map.size()) {
            snpinfolst tmpinfo;
            tmpinfo.beta_ = beta;
            tmpinfo.se_ = se;
            tmpinfo.snpchr_ = eqtlinfo.esi_chr_[jj];
            strcpy2(&tmpinfo.snprs_, eqtlinfo.esi_rs_[jj]);
            strcpy2(&tmpinfo.a1_, eqtlinfo.esi_allele1_[jj]);
            strcpy2(&tmpinfo.a2_, eqtlinfo.esi_allele2_[jj]);
            tmpinfo.bp_ = eqtlinfo.esi_bp_[jj];
            snpinfo.push_back(tmpinfo);
            snpmapsize = snp_map.size();
          } else {
            printf("WARNING: duplicate SNP %s of probe %s found in different summary data files.\n",
                   eqtlinfo.esi_rs_[jj].c_str(), prbname.c_str());
          }
        }
      } else {
        for (std::uint32_t ii = 0; ii < eqtlinfo.prob_num_; ii++)  // eqtlinfo._probNum should be 1 here
        {
          std::uint64_t proid = eqtlinfo.include_[ii];
          std::uint64_t pos = eqtlinfo.cols_[proid << 1];
          std::uint64_t pos1 = eqtlinfo.cols_[(proid << 1) + 1];
          std::uint64_t num = pos1 - pos;
          for (int jj = 0; jj < num; jj++) {
            double beta = eqtlinfo.val_[pos + jj];
            double se = eqtlinfo.val_[pos + jj + num];
            if (fabs(se + 9) < 1e-6) continue;
            int rowid = eqtlinfo.rowid_[pos + jj];
            snp_map.insert(std::pair<std::string, int>(eqtlinfo.esi_rs_[rowid], snpmapsize));
            if (snpmapsize < snp_map.size()) {
              snpinfolst tmpinfo;
              tmpinfo.beta_ = beta;
              tmpinfo.se_ = se;
              tmpinfo.snpchr_ = eqtlinfo.esi_chr_[rowid];
              strcpy2(&tmpinfo.snprs_, eqtlinfo.esi_rs_[rowid]);
              strcpy2(&tmpinfo.a1_, eqtlinfo.esi_allele1_[rowid]);
              strcpy2(&tmpinfo.a2_, eqtlinfo.esi_allele2_[rowid]);
              tmpinfo.bp_ = eqtlinfo.esi_bp_[rowid];
              snpinfo.push_back(tmpinfo);
              snpmapsize = snp_map.size();
            } else {
              printf("WARNING: duplicate SNP %s of probe %s found in different summary data files.\n",
                     eqtlinfo.esi_rs_[rowid].c_str(), prbname.c_str());
            }
          }
        }
      }
    }
    if (snpinfo.size() > 0) {
      snpinfolst* sortptr = &snpinfo[0];
      qsort(sortptr, snpinfo.size(), sizeof(snpinfolst),
            comp_esi);  // when reading sparse, the rowids in file is not in order, so snpinfo is not in order, so sort
                        // should be implement here.

      probeinfolst prbifo;
      prbifo.bp_ = probeinfo[j].bp_;
      prbifo.probechr_ = probeinfo[j].probechr_;
      strcpy2(&prbifo.probe_id_, probeinfo[j].probe_id_);

      std::vector<int> slct_idx;
      slct_sparse_per_prb(slct_idx, &prbifo, snpinfo, cis_itvl, trans_itvl, transThres, restThres, logfile,
                          false);  // slct_idx with no order if there are trans-rgeions
      free2(&prbifo.probe_id_);
      std::stable_sort(slct_idx.begin(), slct_idx.end());
      std::vector<std::string> _rs(slct_idx.size()), _a1(slct_idx.size()), _a2(slct_idx.size());
      std::vector<float> _beta(slct_idx.size()), _se(slct_idx.size());

      for (int l = 0; l < slct_idx.size(); l++) {
        _rs[l] = snpinfo[slct_idx[l]].snprs_;
        _a1[l] = snpinfo[slct_idx[l]].a1_;
        _a2[l] = snpinfo[slct_idx[l]].a2_;
        _beta[l] = snpinfo[slct_idx[l]].beta_;
        _se[l] = snpinfo[slct_idx[l]].se_;
      }
      std::vector<int> rsid(_rs.size());
      for (int l = 0; l < _rs.size(); l++) {
        iter = esi_map.find(_rs[l]);
        rsid[l] = iter->second;
      }
      for (int l = 0; l < rsid.size(); l++)  // here rsid is not in order, so the rowids in the file is not in order
      {
        if (esi_a1[rsid[l]] == _a1[l] && esi_a2[rsid[l]] == _a2[l]) {
          val.push_back(_beta[l]);
          rowids.push_back(rsid[l]);
          tmpse.push_back(_se[l]);
          tmprid.push_back(rsid[l]);
        } else if (esi_a1[rsid[l]] == _a2[l] && esi_a2[rsid[l]] == _a1[l]) {
          val.push_back(-1.0 * _beta[l]);
          rowids.push_back(rsid[l]);
          tmpse.push_back(_se[l]);
          tmprid.push_back(rsid[l]);
        } else {
          printf("ERROR: inconsistent allele pairs of SNP %s found.\n", _rs[l].c_str());
          printf("Discrepant Allele pairs: (%s,%s) with (%s,%s).\n", esi_a1[rsid[l]].c_str(), esi_a2[rsid[l]].c_str(),
                 _a1[l].c_str(), _a2[l].c_str());
          exit(EXIT_FAILURE);
        }
      }
      for (int k = 0; k < tmpse.size(); k++) {
        val.push_back(tmpse[k]);
        rowids.push_back(tmprid[k]);
      }
      std::uint64_t real_num = tmpse.size();
      cols[(j << 1) + 1] = real_num + cols[j << 1];
      cols[(j + 1) << 1] = (real_num << 1) + cols[j << 1];
    } else {
      cols[(j << 1) + 1] = cols[j << 1];
      cols[(j + 1) << 1] = cols[j << 1];
    }
    free_snplist(snpinfo);
  }

  std::vector<int> ten_ints(RESERVEDUNITS);
  ten_ints[0] = ft2save;
  if (addn != -9) {
    printf("Adding the sample size  %d to the file %s.\n", addn, esdfile.c_str());
    ten_ints[1] = addn;
  } else if (ssck != -9) {
    printf("Saving the sample size %d to the file %s.\n", ssck, esdfile.c_str());
    ten_ints[1] = ssck;
  } else {
    ten_ints[1] = -9;
  }
  ten_ints[2] = static_cast<int>(esi_rs.size());
  ten_ints[3] = static_cast<int>(epiNum);
  for (int i = 4; i < RESERVEDUNITS; i++) ten_ints[i] = -9;
  fwrite(&ten_ints[0], sizeof(int), RESERVEDUNITS, smr1);

  std::uint64_t valNum = val.size();
  fwrite(&valNum, sizeof(std::uint64_t), 1, smr1);
  if (!cols.empty()) fwrite(cols.data(), sizeof(std::uint64_t), cols.size(), smr1);
  if (!rowids.empty()) fwrite(rowids.data(), sizeof(std::uint32_t), rowids.size(), smr1);
  if (!val.empty()) fwrite(val.data(), sizeof(float), val.size(), smr1);
  fclose(smr1);
  printf("Summary data of the specified SNPs and probes has been saved in %s.\n", logfname.c_str());
  std::cout << "\nEffect sizes (beta) and SE for " << epiNum
            << " Probes have been saved in a binary file [" + esdfile + "]." << std::endl;
  fclose(logfile);
}

void save_slct_besds_sbesd(char* outFileName, std::vector<probeinfolst2>& probeinfo, int cis_itvl, int trans_itvl,
                           float transThres, float restThres, std::vector<std::string>& smasNames, int addn) {
  std::map<std::string, int> epi_map;
  std::map<std::string, int>::iterator iter;
  for (int j = 0; j < probeinfo.size(); j++) {
    epi_map.insert(std::pair<std::string, int>(probeinfo[j].probe_id_, j));
  }
  // get esd info
  long epiNum = probeinfo.size();
  std::string esdfile = std::string(outFileName) + std::string(".besd");
  FILE* smr1;
  smr1 = fopen(esdfile.c_str(), "wb");
  if (!(smr1)) {
    printf("ERROR: failed to open file %s.\n", esdfile.c_str());
    exit(EXIT_FAILURE);
  }
  std::uint32_t ft2save = SPARSE_FILE_TYPE_3;

  bool prtscr = false;

  // log file
  FILE* logfile = nullptr;
  std::string logfname = std::string(outFileName) + ".summary";
  logfile = fopen(logfname.c_str(), "w");
  if (!(logfile)) {
    printf("Error: Failed to open log file.\n");
    exit(1);
  }
  std::string logstr = "cis-window:\t" + itos(cis_itvl) + "Kb\ntrans-window:\t" + itos(trans_itvl) +
                       "Kb\np-value threshold of trans:\t" + dtos(transThres) + "\np-value threshold of others:\t" +
                       dtos(restThres) + "\n";
  logstr +=
      "\ncis region is indicated by [Chr, Start bp, End bp, nsnp];\ntrans region is indicated by <Chr, Start bp, End "
      "bp, nsnp>;\nthe number of other SNPs selected is indicated by (NumSNPs beyond cis and trans).\n";

  logstr +=
      "\n{ProbeID, ProbeChr, "
      "ProbeBP}\t[Chr,cis_startBP,cis_endBP,NumSNPs]\t<Chr,trans_startBP,trans_endBP,NumSNPs>\t(NumSNPs)\n";
  fputs(logstr.c_str(), logfile);
  fflush(logfile);
  cis_itvl = cis_itvl * 1000;
  trans_itvl = trans_itvl * 1000;
  std::vector<snpinfolst> snpinfo;
  EqtlData eqtlinfo;

  read_esi_file(&eqtlinfo, std::string(probeinfo[0].besdpath_[0]) + ".esi", prtscr);
  int ssck = -9;
  double disp = 0;
  for (int i = 0; i < smasNames.size(); i++) {
    progress(i, disp, static_cast<int>(smasNames.size()));

    std::string epifile = smasNames[i] + ".epi";
    read_epi_file(&eqtlinfo, epifile, prtscr);

    std::string besdfile = smasNames[i] + ".besd";
    FILE* fptr = fopen(besdfile.c_str(), "rb");
    if (!fptr) {
      printf("ERROR: Couldn't open file %s\n", besdfile.c_str());
      exit(EXIT_FAILURE);
    }
    std::uint32_t filetype = readuint32(fptr);
    int descriptive = 1;
    if (filetype == SPARSE_FILE_TYPE_3 || filetype == DENSE_FILE_TYPE_3) descriptive = RESERVEDUNITS;
    std::uint64_t valNum = 0;
    std::uint64_t* ptr = nullptr;
    std::uint64_t rowSTART = 0;
    std::uint64_t valSTART = 0;
    if (filetype == SPARSE_FILE_TYPE_3F || filetype == SPARSE_FILE_TYPE_3) {
      std::uint64_t colNum = (eqtlinfo.prob_num_ << 1) + 1;
      fseek(fptr, 0L, SEEK_END);
      std::uint64_t lSize = ftell(fptr);
      fseek(fptr, 0L, SEEK_SET);
      readuint32(fptr);
      if (filetype == SPARSE_FILE_TYPE_3) {
        int tmp = readint(fptr);
        if (tmp != -9) {
          printf("The sample size is %d.\n", tmp);
          if (ssck == -9) {
            ssck = tmp;
          } else {
            if (ssck != tmp) {
              printf("ERROR: You are trying merge BESD files with different sample sizes.\n");
              exit(EXIT_FAILURE);
            }
          }
        }
        tmp = readint(fptr);
        if (tmp != eqtlinfo.snp_num_) {
          printf("ERROR: The SNPs in your .esi file are not in consistency with the one in .besd file %s.\n",
                 besdfile.c_str());
          exit(EXIT_FAILURE);
        }
        tmp = readint(fptr);
        if (tmp != eqtlinfo.prob_num_) {
          printf("ERROR: The probes in your .epi file are not in consistency with the one in .besd file %s.\n",
                 besdfile.c_str());
          exit(EXIT_FAILURE);
        }
        for (int k = 4; k < RESERVEDUNITS; k++) readint(fptr);
      }

      valNum = readuint64(fptr);
      if (filetype == SPARSE_FILE_TYPE_3F) {
        if (lSize - (sizeof(std::uint32_t) + sizeof(std::uint64_t) + colNum * sizeof(std::uint64_t) +
                     valNum * sizeof(std::uint32_t) + valNum * sizeof(float)) !=
            0) {
          printf("ERROR: wrong value number. File %s is ruined.\n", besdfile.c_str());
          exit(EXIT_FAILURE);
        }
      } else {
        if (lSize - (RESERVEDUNITS * sizeof(int) + sizeof(std::uint64_t) + colNum * sizeof(std::uint64_t) +
                     valNum * sizeof(std::uint32_t) + valNum * sizeof(float)) !=
            0) {
          printf("ERROR: wrong value number. File %s is ruined.\n", besdfile.c_str());
          exit(EXIT_FAILURE);
        }
      }

      std::uint64_t colsize = colNum * sizeof(std::uint64_t);
      auto* colbuf = static_cast<std::uint64_t*>(malloc(colsize));
      if (nullptr == colbuf) {
        printf("ERROR: Can't malloc the reading cols buffer for %llu MB.\n",
               static_cast<unsigned long long>(colsize >> 20));
        exit(EXIT_FAILURE);
      }
      if (fread(colbuf, sizeof(std::uint64_t), colNum, fptr) != colNum) {
        printf("ERROR: File read failed!\n");
        exit(EXIT_FAILURE);
      }

      ptr = colbuf;
      rowSTART = descriptive * sizeof(std::uint32_t) + sizeof(std::uint64_t) + colNum * sizeof(std::uint64_t);
      valSTART = descriptive * sizeof(std::uint32_t) + sizeof(std::uint64_t) + colNum * sizeof(std::uint64_t) +
                 valNum * sizeof(std::uint32_t);

      for (int j = 0; j < eqtlinfo.prob_num_; j++) {
        snpinfo.clear();
        std::string curprb = eqtlinfo.epi_prb_id_[j];
        iter = epi_map.find(curprb);
        int prbindx = iter->second;
        if (probeinfo[prbindx].besdpath_.size() > 1)  // or if(probeinfo[prbindx].beta_se.size()>0)
        {
          printf(
              "ERROR: Probe %s is found in %ld BESD files. please check wether the SNPs are in consistency among .esi "
              "files, if yes, please remove one of the duplicate probe then have a try, if no, please disable "
              "--geno-uni, then have a try.\n",
              curprb.c_str(), probeinfo[prbindx].besdpath_.size());
          exit(EXIT_FAILURE);
        }
        std::vector<std::uint32_t> rowidx;
        std::uint64_t pos = *(ptr + (j << 1));       // BETA START
        std::uint64_t pos1 = *(ptr + (j << 1) + 1);  // SE START
        std::uint64_t num = pos1 - pos;
        if (num > 0) {
          auto* ridbuff = static_cast<std::uint32_t*>(malloc(num * 2 * sizeof(std::uint32_t)));
          if (nullptr == ridbuff) {
            printf("ERROR: Memory allocation error when when reading the probe %s in the file %s.\n", curprb.c_str(),
                   besdfile.c_str());
            exit(EXIT_FAILURE);
          }
          memset(ridbuff, 0, num * 2 * sizeof(std::uint32_t));
          auto* betasebuff = static_cast<float*>(malloc(num * 2 * sizeof(float)));
          if (nullptr == betasebuff) {
            printf("ERROR: Memory allocation error when when reading the probe %s in the file %s.\n", curprb.c_str(),
                   besdfile.c_str());
            exit(EXIT_FAILURE);
          }
          memset(betasebuff, 0, num * 2 * sizeof(float));

          fseek(fptr, rowSTART + pos * sizeof(std::uint32_t), SEEK_SET);
          fread(ridbuff, sizeof(std::uint32_t), 2 * num, fptr);
          fseek(fptr, valSTART + pos * sizeof(float), SEEK_SET);
          fread(betasebuff, sizeof(float), 2 * num, fptr);
          for (int jj = 0; jj < num; jj++) {
            double beta = betasebuff[jj];
            double se = betasebuff[jj + num];
            if (fabs(se + 9) < 1e-6) continue;
            int rowid = ridbuff[jj];
            snpinfolst tmpinfo;
            tmpinfo.beta_ = beta;
            tmpinfo.se_ = se;
            tmpinfo.snpchr_ = eqtlinfo.esi_chr_[rowid];
            strcpy2(&tmpinfo.snprs_, eqtlinfo.esi_rs_[rowid]);
            strcpy2(&tmpinfo.a1_, eqtlinfo.esi_allele1_[rowid]);
            strcpy2(&tmpinfo.a2_, eqtlinfo.esi_allele2_[rowid]);
            tmpinfo.bp_ = eqtlinfo.esi_bp_[rowid];
            snpinfo.push_back(tmpinfo);
            rowidx.push_back(rowid);
          }
          free(ridbuff);
          free(betasebuff);

        } else {
        }

        if (snpinfo.size() > 0) {
          snpinfolst* sortptr = &snpinfo[0];
          qsort(sortptr, snpinfo.size(), sizeof(snpinfolst),
                comp_esi);  // when reading sparse, the rowids in file is not in order, so snpinfo is not in order, so
                            // sort should be implement here.

          probeinfolst prbifo;
          prbifo.bp_ = eqtlinfo.epi_bp_[j];         // probeinfo[prbindx].bp;
          prbifo.probechr_ = eqtlinfo.epi_chr_[j];  // probeinfo[prbindx].probechr;
          strcpy2(&prbifo.probe_id_, curprb);        // probeinfo[prbindx].probeId;

          std::vector<int> slct_idx;
          slct_sparse_per_prb(slct_idx, &prbifo, snpinfo, cis_itvl, trans_itvl, transThres, restThres, logfile,
                              false);  // slct_idx with no order if there are trans-rgeions
          std::stable_sort(slct_idx.begin(), slct_idx.end());
          free2(&prbifo.probe_id_);
          auto* ridbuff = static_cast<std::uint32_t*>(malloc(slct_idx.size() * 2 * sizeof(std::uint32_t)));
          if (nullptr == ridbuff) {
            printf("ERROR: Memory allocation error when when dealing with probe %s in the file %s.\n", curprb.c_str(),
                   besdfile.c_str());
            exit(EXIT_FAILURE);
          }
          memset(ridbuff, 0, slct_idx.size() * 2 * sizeof(std::uint32_t));
          auto* betasebuff = static_cast<float*>(malloc(slct_idx.size() * 2 * sizeof(float)));
          if (nullptr == betasebuff) {
            printf("ERROR: Memory allocation error when when dealing with probe %s in the file %s.\n", curprb.c_str(),
                   besdfile.c_str());
            exit(EXIT_FAILURE);
          }
          memset(betasebuff, 0, slct_idx.size() * 2 * sizeof(float));

          for (int l = 0; l < slct_idx.size(); l++) {
            ridbuff[l] = rowidx[slct_idx[l]];
            betasebuff[l] = snpinfo[slct_idx[l]].beta_;
          }

          for (int l = 0; l < slct_idx.size(); l++) {
            ridbuff[l + slct_idx.size()] = rowidx[slct_idx[l]];
            betasebuff[l + slct_idx.size()] = snpinfo[slct_idx[l]].se_;
          }
          probeinfo[prbindx].vnum_ = slct_idx.size();
          probeinfo[prbindx].rowid_ = ridbuff;
          probeinfo[prbindx].beta_se_ = betasebuff;
        }
        free_snplist(snpinfo);
      }

      free(colbuf);
    } else if (filetype == DENSE_FILE_TYPE_1 || filetype == DENSE_FILE_TYPE_3) {
      if (filetype == DENSE_FILE_TYPE_3) {
        int tmp = readint(fptr);
        if (tmp != -9) {
          printf("The sample size is %d.\n", tmp);
          if (ssck == -9) {
            ssck = tmp;
          } else {
            if (ssck != tmp) {
              printf("ERROR: You are trying merge BESD files with different sample sizes.\n");
              exit(EXIT_FAILURE);
            }
          }
        }
        tmp = readint(fptr);
        if (tmp != eqtlinfo.snp_num_) {
          printf("ERROR: The SNPs in your .esi file are not in consistency with the one in .besd file %s.\n",
                 besdfile.c_str());
          exit(EXIT_FAILURE);
        }
        tmp = readint(fptr);
        if (tmp != eqtlinfo.prob_num_) {
          printf("ERROR: The probes in your .epi file are not in consistency with the one in .besd file %s.\n",
                 besdfile.c_str());
          exit(EXIT_FAILURE);
        }
        for (int k = 4; k < RESERVEDUNITS; k++) readint(fptr);
      }

      auto* tmpbetase = static_cast<float*>(malloc(sizeof(float) * eqtlinfo.snp_num_ << 1));
      if (nullptr == tmpbetase) {
        printf("ERROR: Can't malloc the reading cols buffer for %llu MB.\n",
               static_cast<unsigned long long>(eqtlinfo.snp_num_ >> 17));
        exit(EXIT_FAILURE);
      }

      for (int j = 0; j < eqtlinfo.prob_num_; j++) {
        snpinfo.clear();
        std::vector<std::uint32_t> rowidx;
        std::string curprb = eqtlinfo.epi_prb_id_[j];
        iter = epi_map.find(curprb);
        int prbindx = iter->second;
        if (probeinfo[prbindx].besdpath_.size() > 1) {
          printf(
              "ERROR: Probe %s is found in %ld BESD files. please check wether the SNPs are in consistency among .esi "
              "files, if yes, please remove one of the duplicate probe then have a try, if no, please disable "
              "--geno-uni, then have a try.\n",
              curprb.c_str(), probeinfo[prbindx].besdpath_.size());
          exit(EXIT_FAILURE);
        }
        memset(tmpbetase, 0, sizeof(float) * eqtlinfo.snp_num_ << 1);
        fseek(fptr, ((j << 1) * eqtlinfo.snp_num_ + descriptive) << 2, SEEK_SET);
        fread(tmpbetase, sizeof(float), eqtlinfo.snp_num_ << 1, fptr);
        for (std::uint32_t jj = 0; jj < eqtlinfo.snp_num_; jj++) {
          float beta = tmpbetase[jj];
          float se = tmpbetase[jj + eqtlinfo.snp_num_];
          if (fabs(se + 9) < 1e-6) continue;

          snpinfolst tmpinfo;
          tmpinfo.beta_ = beta;
          tmpinfo.se_ = se;
          tmpinfo.snpchr_ = eqtlinfo.esi_chr_[jj];
          strcpy2(&tmpinfo.snprs_, eqtlinfo.esi_rs_[jj]);
          strcpy2(&tmpinfo.a1_, eqtlinfo.esi_allele1_[jj]);
          strcpy2(&tmpinfo.a2_, eqtlinfo.esi_allele2_[jj]);
          tmpinfo.bp_ = eqtlinfo.esi_bp_[jj];
          snpinfo.push_back(tmpinfo);
          rowidx.push_back(jj);
        }

        if (snpinfo.size() > 0) {
          snpinfolst* sortptr = &snpinfo[0];
          qsort(sortptr, snpinfo.size(), sizeof(snpinfolst),
                comp_esi);  // when reading sparse, the rowids in file is not in order, so snpinfo is not in order, so
                            // sort should be implement here.

          probeinfolst prbifo;
          prbifo.bp_ = eqtlinfo.epi_bp_[j];         // probeinfo[prbindx].bp;
          prbifo.probechr_ = eqtlinfo.epi_chr_[j];  // probeinfo[prbindx].probechr;
          strcpy2(&prbifo.probe_id_, curprb);        // probeinfo[prbindx].probeId;

          std::vector<int> slct_idx;
          slct_sparse_per_prb(slct_idx, &prbifo, snpinfo, cis_itvl, trans_itvl, transThres, restThres, logfile,
                              false);  // slct_idx with no order if there are trans-rgeions
          std::stable_sort(slct_idx.begin(), slct_idx.end());
          free2(&prbifo.probe_id_);
          auto* ridbuff = static_cast<std::uint32_t*>(malloc(slct_idx.size() * 2 * sizeof(std::uint32_t)));
          if (nullptr == ridbuff) {
            printf("ERROR: Memory allocation error when when dealing with probe %s in the file %s.\n", curprb.c_str(),
                   besdfile.c_str());
            exit(EXIT_FAILURE);
          }
          memset(ridbuff, 0, slct_idx.size() * 2 * sizeof(std::uint32_t));
          auto* betasebuff = static_cast<float*>(malloc(slct_idx.size() * 2 * sizeof(float)));
          if (nullptr == betasebuff) {
            printf("ERROR: Memory allocation error when when dealing with probe %s in the file %s.\n", curprb.c_str(),
                   besdfile.c_str());
            exit(EXIT_FAILURE);
          }
          memset(betasebuff, 0, slct_idx.size() * 2 * sizeof(float));

          for (int l = 0; l < slct_idx.size(); l++) {
            ridbuff[l] = rowidx[slct_idx[l]];
            betasebuff[l] = snpinfo[slct_idx[l]].beta_;
          }

          for (int l = 0; l < slct_idx.size(); l++) {
            ridbuff[l + slct_idx.size()] = rowidx[slct_idx[l]];
            betasebuff[l + slct_idx.size()] = snpinfo[slct_idx[l]].se_;
          }
          probeinfo[prbindx].vnum_ = slct_idx.size();
          probeinfo[prbindx].rowid_ = ridbuff;
          probeinfo[prbindx].beta_se_ = betasebuff;
        }
        free_snplist(snpinfo);
      }
      free(tmpbetase);
    } else {
      printf("Your file is in the old sparse format. please first re-make it by --beqtl-summary and --make-besd.\n");
      exit(EXIT_FAILURE);
    }
    fclose(fptr);
  }

  std::vector<std::uint64_t> cols((epiNum << 1) + 1);
  std::uint64_t valNum = 0;
  cols[0] = 0;

  for (int j = 0; j < epiNum; j++) {
    std::uint64_t real_num = probeinfo[j].vnum_;
    cols[(j << 1) + 1] = real_num + cols[j << 1];
    cols[(j + 1) << 1] = (real_num << 1) + cols[j << 1];
    valNum += real_num * 2;
  }

  std::vector<int> ten_ints(RESERVEDUNITS);
  ten_ints[0] = ft2save;
  if (addn != -9) {
    printf("Adding the sample size  %d to the file %s.\n", addn, esdfile.c_str());
    ten_ints[1] = addn;
  } else if (ssck != -9) {
    printf("Saving the sample size %d to the file %s.\n", ssck, esdfile.c_str());
    ten_ints[1] = ssck;
  } else {
    ten_ints[1] = -9;
  }
  ten_ints[2] = static_cast<int>(eqtlinfo.snp_num_);
  ten_ints[3] = static_cast<int>(epiNum);
  for (int i = 4; i < RESERVEDUNITS; i++) ten_ints[i] = -9;
  fwrite(&ten_ints[0], sizeof(int), RESERVEDUNITS, smr1);

  fwrite(&valNum, sizeof(std::uint64_t), 1, smr1);
  fwrite(&cols[0], sizeof(std::uint64_t), cols.size(), smr1);

  for (int j = 0; j < epiNum; j++) {
    fwrite(probeinfo[j].rowid_, sizeof(std::uint32_t), probeinfo[j].vnum_ * 2, smr1);
  }
  disp = 0;
  for (int j = 0; j < epiNum; j++) {
    progress(j, disp, static_cast<int>(epiNum));

    fwrite(probeinfo[j].beta_se_, sizeof(float), probeinfo[j].vnum_ * 2, smr1);
  }
  fclose(smr1);
  for (int j = 0; j < epiNum; j++) {
    free(probeinfo[j].beta_se_);
    probeinfo[j].beta_se_ = nullptr;
    free(probeinfo[j].rowid_);
    probeinfo[j].rowid_ = nullptr;
  }
  printf("Summary data of the specified SNPs and probes has been saved in %s.\n", logfname.c_str());
  std::cout << "\nEffect sizes (beta) and SE for " << epiNum
            << " Probes have been saved in a binary file [" + esdfile + "]." << std::endl;
  fclose(logfile);
}

void combine_besd(char* eqtlsmaslstName, char* outFileName, bool save_dense_flag, int cis_itvl, int trans_itvl,
                 float transThres, float restThres, bool genouni, int addn) {
  std::vector<std::string> smasNames;

  std::vector<snpinfolst> snpinfo;

  std::vector<probeinfolst2> probeinfo;

  if (genouni) {
    printf(
        "WARNING: --geno-uni is enable. Please ensure the SNPs and their alleles identical across all the text "
        "files.\n");
  }

  // read beqtl-summary list.
  read_smas_list(smasNames, std::string(eqtlsmaslstName));
  for (std::string ss : smasNames) {
    std::cout << ss << std::endl;
  }
  if (smasNames.size() == 0)
    throw std::runtime_error("No eqtl summary file list in [ " + std::string(eqtlsmaslstName) + " ]");

  /*
     read lines of all smas file. and store lines infor into snpinfo std::vector.
     esi id duplication was checked during this process. same esi id but different
     position was checked too.
   */
  combine_esi(snpinfo, smasNames, genouni);
  if (snpinfo.size() == 0) {
    printf("ERROR: No SNP to be included!\n");
    exit(EXIT_FAILURE);
  }
  // sorted snp by chromosome and pb position.
  snpinfolst* esiptr = &snpinfo[0];
  qsort(esiptr, snpinfo.size(), sizeof(snpinfolst), comp_esi);

  /*
      read and load all probe information into probeinfolst2 std::vector, and probe sorce file was
      recored by besdpath std::vector. and if there multi probe showed in different file, the file
      name was appended.
   */
  combine_epi(probeinfo, smasNames);
  if (probeinfo.size() == 0) {
    printf("ERROR: No probe to be included!\n");
    exit(EXIT_FAILURE);
  }
  // sort probe by chromsome and pb position.
  probeinfolst2* epiptr = &probeinfo[0];
  qsort(epiptr, probeinfo.size(), sizeof(probeinfolst2), comp2);

  printf("\nGenerating the .epi file...\n");
  std::string epifile = std::string(outFileName) + std::string(".epi");
  std::ofstream epi(epifile.c_str());
  if (!epi) throw std::runtime_error("Error: can not open the EPI file " + epifile + " to save!");

  for (int j = 0; j < probeinfo.size(); j++) {
    epi << probeinfo[j].probechr_ << '\t' << probeinfo[j].probe_id_ << '\t' << 0 << '\t' << probeinfo[+j].bp_ << '\t'
        << probeinfo[j].genename_ << '\t' << probeinfo[j].orien_ << '\n';
  }
  epi.close();
  printf("%ld probes have been saved in the file %s.\n", probeinfo.size(), epifile.c_str());

  for (probeinfolst2 line : probeinfo) {
    std::cout << line.probe_id_ << std::endl;
    for (std::string pp : line.besdpath_) {
      std::cout << pp << std::endl;
    }
    std::cout << "-----------" << std::endl;
  }

  printf("\nGenerating the .esi file...\n");
  std::vector<std::string> esi_rs, esi_a1, esi_a2;
  if (!genouni) {
    esi_rs.resize(snpinfo.size());
    esi_a1.resize(snpinfo.size());
    esi_a2.resize(snpinfo.size());
  }

  std::string esifile = std::string(outFileName) + std::string(".esi");
  std::ofstream esi(esifile.c_str());
  if (!esi) throw std::runtime_error("Error: can not open the ESI file to save!");
  for (long j = 0; j < snpinfo.size(); j++) {
    esi << snpinfo[j].snpchr_ << '\t' << snpinfo[j].snprs_ << '\t' << snpinfo[j].gd_ << '\t' << snpinfo[j].bp_ << '\t'
        << snpinfo[j].a1_ << '\t' << snpinfo[j].a2_ << '\t'
        << (fabs(snpinfo[j].freq_ + 9) > 1e-6 ? atos(snpinfo[j].freq_) : "NA") << '\n';
    if (!genouni) {
      // here record snprs allel1 and allel2 information.
      esi_rs[j] = snpinfo[j].snprs_;
      esi_a1[j] = snpinfo[j].a1_;
      esi_a2[j] = snpinfo[j].a2_;
    }
  }
  esi.close();
  printf("%ld SNPs have been saved in the file %s.\n", snpinfo.size(), esifile.c_str());
  /*
      so far here, every thing same good, and all process is read all file lines,
      and check duplication and put lines information container together, and
      output. as same as cat files line.
   */

  int densefnum = 0;
  int sparsefnum = 0;
  printf("\nGenerating the .besd file...\n");

  // count dense besd file amount and sparse besd file num, and return totall value number.
  std::uint64_t valnum = countNotNullNum(smasNames, densefnum, sparsefnum);
  // here valnum is used to calcultate sparsity value.
  printf(">>%d %d %lu\n", densefnum, sparsefnum, valnum);

  if (save_dense_flag) {
    double sparsity = 1.0 * valnum / (probeinfo.size() * snpinfo.size());
    if (sparsity >= 0.4) {
      printf("The density of your data is %f. The data will be saved in dense format.\n", sparsity);
      if (genouni) save_besds_dbesd(outFileName, snpinfo, probeinfo, addn);
      else save_besds_dbesd(outFileName, snpinfo, probeinfo, esi_rs, esi_a1, esi_a2, addn);
      // if the sparsity is less than 0.4, sparse format will be used even save_dense_flag is true.
    } else {
      printf("The density of your data is %f. The data will be saved in sparse format.\n", sparsity);
      if (genouni) save_besds_sbesd(outFileName, snpinfo, probeinfo, smasNames, addn);
      else save_besds_sbesd(outFileName, snpinfo, probeinfo, esi_rs, esi_a1, esi_a2, smasNames, addn);
    }
  } else {
    long esiNum = snpinfo.size();
    if (genouni)
      save_slct_besds_sbesd(outFileName, probeinfo, cis_itvl, trans_itvl, transThres, restThres, smasNames, addn);
    else {
      save_slct_besds_sbesd(outFileName, probeinfo, esi_rs, esi_a1, esi_a2, cis_itvl, trans_itvl, transThres, restThres,
                            smasNames, addn);
    }
  }

  free_probelist(probeinfo);
  free_snplist(snpinfo);
}

float est_sample_size(float freq, float beta, float se) {
  return (1.0 - 2 * freq * (1 - freq) * beta * beta) / (2 * freq * (1 - freq) * se * se);
}

void get_snpinfo_cur_prb_sparse(std::vector<snpinfolst>& snpinfo, FILE* fptr, std::uint64_t pid, std::uint64_t* ptr,
                                std::uint64_t rowSTART, std::uint64_t valSTART, EqtlData* etmp,
                                std::map<int, int>& _incld_id_map, bool qcflag, bool rmTechnicaleQTL, bool& techHit,
                                double pTech, double pinsnp, double pexsnp) {
  std::uint64_t pos = *(ptr + (pid << 1));       // BETA START
  std::uint64_t pos1 = *(ptr + (pid << 1) + 1);  // SE START
  std::uint64_t num = pos1 - pos;
  std::uint64_t real_num = 0;
  int probechr = etmp->epi_chr_[pid];
  int hybridstart = -9;
  int hybridend = -9;
  if (rmTechnicaleQTL) {
    hybridstart = etmp->epi_start_[pid];
    hybridend = etmp->epi_end_[pid];
  }
  bool nufreqwarnflg = false;
  char* row_char_ptr;
  row_char_ptr = static_cast<char*>(malloc(sizeof(char) * 2 * num * sizeof(std::uint32_t)));
  if (row_char_ptr == nullptr) {
    fputs("Memory error", stderr);
    exit(1);
  }
  char* val_char_ptr;
  val_char_ptr = static_cast<char*>(malloc(sizeof(char) * 2 * num * sizeof(float)));
  if (val_char_ptr == nullptr) {
    fputs("Memory error", stderr);
    exit(1);
  }
  memset(row_char_ptr, 0, sizeof(char) * 2 * num * sizeof(std::uint32_t));
  memset(val_char_ptr, 0, sizeof(char) * 2 * num * sizeof(float));
  fseek(fptr, rowSTART + pos * sizeof(std::uint32_t), SEEK_SET);
  fread(row_char_ptr, sizeof(std::uint32_t), 2 * num, fptr);

  auto* row_ptr = reinterpret_cast<std::uint32_t*>(row_char_ptr);
  fseek(fptr, valSTART + pos * sizeof(float), SEEK_SET);
  fread(val_char_ptr, sizeof(float), 2 * num, fptr);
  auto* val_ptr = reinterpret_cast<float*>(val_char_ptr);
  for (int j = 0; j < num; j++) {
    snpinfolst snpinfotmp;
    std::uint32_t rid = *(row_ptr + j);

    std::map<int, int>::iterator iter;
    iter = _incld_id_map.find(rid);
    if (iter != _incld_id_map.end()) {
      strcpy2(&snpinfotmp.snprs_, etmp->esi_rs_[rid]);
      snpinfotmp.snpchr_ = etmp->esi_chr_[rid];
      snpinfotmp.bp_ = etmp->esi_bp_[rid];
      snpinfotmp.gd_ = etmp->esi_gd_[rid];
      strcpy2(&snpinfotmp.a1_, etmp->esi_allele1_[rid]);
      strcpy2(&snpinfotmp.a2_, etmp->esi_allele2_[rid]);
      snpinfotmp.freq_ = etmp->esi_freq_[rid];
      snpinfotmp.beta_ = *(val_ptr + j);
      snpinfotmp.se_ = *(val_ptr + j + num);
      double ztmp = snpinfotmp.beta_ / snpinfotmp.se_;
      double pval = pchisq(ztmp * ztmp, 1);
      if (pinsnp >= 0) {
        if (pval > pinsnp) continue;
      }
      if (pexsnp >= 0) {
        if (pval < pexsnp) continue;
      }
      if (rmTechnicaleQTL) {
        if (etmp->esi_chr_[rid] == probechr && etmp->esi_bp_[rid] >= hybridstart && etmp->esi_bp_[rid] <= hybridend &&
            pval <= pTech) {
          techHit = true;
        }
      }
      if (qcflag) {
        if (fabs(snpinfotmp.freq_ + 9) < 1e-6 && !nufreqwarnflg) {
          printf("WARNING: one or more NA freqencies found. This SNP would be excluded.\n");
          nufreqwarnflg = true;
          continue;
        }
        if (snpinfotmp.freq_ < 1e-8) {
          printf("WARNING: %s frequency is 0. This SNP would be excluded.\n", snpinfotmp.snprs_);
          continue;
        }
        snpinfotmp.estn_ = est_sample_size(snpinfotmp.freq_, snpinfotmp.beta_, snpinfotmp.se_);
        if (snpinfotmp.estn_ < 0) {
          printf("ERROR: Negative estimated sample size found of SNP %s.\n", snpinfotmp.snprs_);
          exit(EXIT_FAILURE);
        }
        snpinfo.push_back(snpinfotmp);
      } else {
        snpinfotmp.estn_ = -9;
        snpinfo.push_back(snpinfotmp);
      }

      real_num++;
    }
  }
  free(row_char_ptr);
  free(val_char_ptr);
}

void qc(std::vector<snpinfolst>& snpinfo, probeinfolst* prbifo, int qc_mtd, int z_thresh, std::vector<float>& suminfo,
        FILE* outlierfptr) {
  snpinfolst* sortptr = &snpinfo[0];
  qsort(sortptr, snpinfo.size(), sizeof(snpinfolst), comp_estn);
  long ttlnum = snpinfo.size();
  float minn = snpinfo[0].estn_;
  float maxn = snpinfo[ttlnum - 1].estn_;
  float mediann = snpinfo[ttlnum / 2].estn_;
  float sumn = 0;
  for (int i = 0; i < ttlnum; i++) {
    sumn += snpinfo[i].estn_;
  }
  float avgn = sumn / ttlnum;
  float sdn = 0;
  for (int i = 0; i < ttlnum; i++) {
    sdn += (snpinfo[i].estn_ - avgn) * (snpinfo[i].estn_ - avgn);
  }
  sdn = sqrt(sdn / (ttlnum - 1));
  suminfo.push_back(maxn);
  suminfo.push_back(minn);
  suminfo.push_back(avgn);
  suminfo.push_back(mediann);
  suminfo.push_back(sdn);
  suminfo.push_back(ttlnum);
  long lowidx = -1;
  long upidx = ttlnum;
  if (qc_mtd == 0) {
    float cutoff_ratio = 0.0005;
    long cutnum = ceil(cutoff_ratio * ttlnum);
    lowidx = cutnum;
    upidx = ttlnum - cutnum + 1;

  } else if (qc_mtd == 1) {
    for (long i = 0; i < ttlnum; i++) {
      float z = (snpinfo[i].estn_ - avgn) / sdn;
      if (fabs(z) > 3) lowidx = i;
      else break;
    }
    for (long i = ttlnum - 1; i >= 0; i--) {
      float z = (snpinfo[i].estn_ - avgn) / sdn;
      if (fabs(z) > z_thresh) upidx = i;
      else break;
    }

  } else if (qc_mtd == 2) {
    printf("ERROR: MAD method is comming soon.\n");
    exit(EXIT_FAILURE);
  }
  if (lowidx > -1) {
    for (long i = 0; i <= lowidx; i++) {
      std::string logstr = std::string(snpinfo[i].snprs_) + '\t' + atos(snpinfo[i].snpchr_) + '\t' + atos(snpinfo[i].bp_) +
                           '\t' + snpinfo[i].a1_ + '\t' + snpinfo[i].a2_ + '\t' + atos(snpinfo[i].freq_) + '\t' + '\t' +
                           prbifo->probe_id_ + '\t' + atos(prbifo->probechr_) + '\t' + atos(prbifo->bp_) + '\t' +
                           prbifo->genename_ + '\t' + prbifo->orien_ + '\t' + atos(snpinfo[i].beta_) + '\t' +
                           atos(snpinfo[i].se_) + '\t' + atos(snpinfo[i].estn_) + '\n';
      fputs(logstr.c_str(), outlierfptr);
      fflush(outlierfptr);
    }
  }
  if (upidx < ttlnum) {
    for (long i = ttlnum - 1; i >= upidx; i--) {
      std::string logstr = std::string(snpinfo[i].snprs_) + '\t' + atos(snpinfo[i].snpchr_) + '\t' + atos(snpinfo[i].bp_) +
                           '\t' + snpinfo[i].a1_ + '\t' + snpinfo[i].a2_ + '\t' + atos(snpinfo[i].freq_) + '\t' + '\t' +
                           prbifo->probe_id_ + '\t' + atos(prbifo->probechr_) + '\t' + atos(prbifo->bp_) + '\t' +
                           prbifo->genename_ + '\t' + prbifo->orien_ + '\t' + atos(snpinfo[i].beta_) + '\t' +
                           atos(snpinfo[i].se_) + '\t' + atos(snpinfo[i].estn_) + '\n';
      fputs(logstr.c_str(), outlierfptr);
      fflush(outlierfptr);
    }
  }
  long rmnum = 0;
  if (lowidx > -1) {
    rmnum = lowidx + 1;
    snpinfo.erase(snpinfo.begin(), snpinfo.begin() + rmnum);
  }
  if (upidx < ttlnum) {
    rmnum += ttlnum - upidx;
    snpinfo.erase(snpinfo.end() - ttlnum + upidx, snpinfo.end());
  }
  suminfo.push_back(rmnum);
}

void make_sparse_besd(char* eqtlFileName, char* outFileName, int cis_itvl, int trans_itvl, float transThres,
                      float restThres, char* genelistName, int chr, int prbchr, char* prbname, char* fromprbname,
                      char* toprbname, int prbWind, int fromprbkb, int toprbkb, bool prbwindFlag, char* genename,
                      int snpchr, char* snprs, char* fromsnprs, char* tosnprs, int snpWind, int fromsnpkb, int tosnpkb,
                      bool snpwindFlag, bool cis_flag, char* snplstName, char* problstName, char* snplst2exclde,
                      char* problst2exclde, bool qcflag, int qc_mtd, int z_thresh, bool extract_cis_only,
                      char* prbseqregion, double ptech, double pinsnp, double pexsnp, int addn) {
  if (pinsnp >= 0) {
    printf("Only the significant eQTL that passes a p-value threshold %e would be included.\n", pinsnp);
  }
  if (pexsnp >= 0) {
    printf("The significant eQTL that passes a p-value threshold %e would be excluded.\n", pexsnp);
  }
  if (pinsnp >= 0 && pexsnp >= 0 && pinsnp < pexsnp) {
    printf("The p-value threshold to include eQTL %e should be larger than the p-value threshold to excluded %e.\n",
           pinsnp, pexsnp);
    exit(EXIT_FAILURE);
  }
  EqtlData etmp;
  bool rmTechnicaleQTL = false;
  bool techHit = false;
  if (extract_cis_only) printf("Only cis information would be extracted.\n");
  read_esi_file(&etmp, std::string(eqtlFileName) + ".esi");
  esi_man(&etmp, snplstName, chr, snpchr, snprs, fromsnprs, tosnprs, snpWind, fromsnpkb, tosnpkb, snpwindFlag, cis_flag,
          cis_itvl, prbname);
  if (snplst2exclde != nullptr) exclude_eqtl_snp(&etmp, snplst2exclde);
  read_epi_file(&etmp, std::string(eqtlFileName) + ".epi");
  if (prbseqregion != nullptr) {
    rmTechnicaleQTL = true;
    read_epistartend(&etmp, prbseqregion);

    if (rmTechnicaleQTL) {
      std::string tmp = std::string(outFileName) + ".technical_eQTL.txt";
      techeQTLfile = fopen(tmp.c_str(), "w");
      if (!(techeQTLfile)) {
        printf("Error: Failed to open techeQTL file.\n");
        exit(EXIT_FAILURE);
      }
    }
    if (techeQTLfile) {
      std::string tmp = "SNP\tChr\tBP\tA1\tA2\tFreq\tProbe\tProbe_Chr\tProbe_bp\tGene\tOrientation\tb\tSE\tp\n";
      fputs(tmp.c_str(), techeQTLfile);
      fflush(techeQTLfile);
    }
  }
  epi_man(&etmp, problstName, genelistName, chr, prbchr, prbname, fromprbname, toprbname, prbWind, fromprbkb, toprbkb,
          prbwindFlag, genename);
  if (problst2exclde != nullptr) exclude_prob(&etmp, problst2exclde);

  printf("\nGenerating the .epi file...\n");
  std::string epifile = std::string(outFileName) + std::string(".epi");
  std::ofstream epi(epifile.c_str());
  if (!epi) throw std::runtime_error("Error: can not open the EPI file " + epifile + " to save!");
  for (int j = 0; j < etmp.include_.size(); j++) {
    epi << etmp.epi_chr_[etmp.include_[j]] << '\t' << etmp.epi_prb_id_[etmp.include_[j]] << '\t'
        << etmp.epi_gd_[etmp.include_[j]] << '\t' << etmp.epi_bp_[etmp.include_[j]] << '\t'
        << etmp.epi_gene_[etmp.include_[j]] << '\t' << etmp.epi_orien_[etmp.include_[j]] << '\n';
  }
  epi.close();
  printf("%ld probes have been saved in the file %s.\n", etmp.include_.size(), epifile.c_str());

  printf("\nGenerating the .esi file...\n");
  std::map<std::string, int> esi_map;
  std::vector<std::string> esi_rs(etmp.esi_include_.size());
  std::string esifile = std::string(outFileName) + std::string(".esi");
  std::ofstream esi(esifile.c_str());
  if (!esi) throw std::runtime_error("Error: can not open the ESI file to save.\n");
  for (long j = 0; j < etmp.esi_include_.size(); j++) {
    esi << etmp.esi_chr_[etmp.esi_include_[j]] << '\t' << etmp.esi_rs_[etmp.esi_include_[j]] << '\t'
        << etmp.esi_gd_[etmp.esi_include_[j]] << '\t' << etmp.esi_bp_[etmp.esi_include_[j]] << '\t'
        << etmp.esi_allele1_[etmp.esi_include_[j]] << '\t' << etmp.esi_allele2_[etmp.esi_include_[j]] << '\t'
        << etmp.esi_freq_[etmp.esi_include_[j]] << '\n';
    esi_map.insert(std::pair<std::string, int>(etmp.esi_rs_[etmp.esi_include_[j]], j));
    esi_rs[j] = etmp.esi_rs_[etmp.esi_include_[j]];
  }
  esi.close();
  printf("%ld SNPs have been saved in the file %s.\n", etmp.esi_include_.size(), esifile.c_str());

  printf("\nGenerating the .besd file...\n");
  std::string esdfile = std::string(outFileName) + std::string(".besd");
  FILE* smr1;
  smr1 = fopen(esdfile.c_str(), "wb");
  if (!(smr1)) {
    printf("ERROR: failed to open file %s.\n", esdfile.c_str());
    exit(EXIT_FAILURE);
  }
  std::uint32_t ft2save = SPARSE_FILE_TYPE_3;
  int ssck = -9;

  std::vector<std::uint64_t> cols((etmp.include_.size() << 1) + 1);
  ;
  std::vector<std::uint32_t> rowids;
  std::vector<float> val;
  cols[0] = 0;
  std::string besdfile = std::string(eqtlFileName) + ".besd";
  FILE* fptr = fopen(besdfile.c_str(), "rb");
  if (!fptr) {
    printf("ERROR: Couldn't open file %s\n", besdfile.c_str());
    exit(EXIT_FAILURE);
  }

  std::map<int, int> _incld_id_map;
  long size = 0;
  for (int i = 0; i < etmp.esi_include_.size(); i++) {
    _incld_id_map.insert(std::pair<int, int>(etmp.esi_include_[i], i));
    if (size == _incld_id_map.size())
      throw std::runtime_error("Error: Duplicated SNP IDs found: \"" + etmp.esi_rs_[etmp.esi_include_[i]] + "\".");
    size = _incld_id_map.size();
  }
  std::uint32_t filetype = readuint32(fptr);
  int descriptive = 1;
  if (filetype == SPARSE_FILE_TYPE_3 || filetype == DENSE_FILE_TYPE_3) descriptive = RESERVEDUNITS;
  char* buffer = nullptr;
  std::uint64_t valNum = 0;
  std::uint64_t* ptr = nullptr;
  std::uint64_t rowSTART = 0;
  std::uint64_t valSTART = 0;
  if (filetype == SPARSE_FILE_TYPE_3F || filetype == SPARSE_FILE_TYPE_3) {
    std::uint64_t colNum = (etmp.prob_num_ << 1) + 1;
    fseek(fptr, 0L, SEEK_END);
    std::uint64_t lSize = ftell(fptr);
    fseek(fptr, 0L, SEEK_SET);
    readuint32(fptr);
    if (filetype == SPARSE_FILE_TYPE_3) {
      ssck = readint(fptr);
      if (ssck != -9) {
        printf("The sample size is %d.\n", ssck);
      }
      int tmp = readint(fptr);
      if (tmp != etmp.snp_num_) {
        printf("ERROR: The SNPs in your .esi file are not in consistency with the one in .besd file %s.\n",
               besdfile.c_str());
        exit(EXIT_FAILURE);
      }
      tmp = readint(fptr);
      if (tmp != etmp.prob_num_) {
        printf("ERROR: The probes in your .epi file are not in consistency with the one in .besd file %s.\n",
               besdfile.c_str());
        exit(EXIT_FAILURE);
      }
      for (int k = 4; k < RESERVEDUNITS; k++) readint(fptr);
    }

    valNum = readuint64(fptr);
    if (filetype == SPARSE_FILE_TYPE_3F) {
      if (lSize - (sizeof(std::uint32_t) + sizeof(std::uint64_t) + colNum * sizeof(std::uint64_t) +
                   valNum * sizeof(std::uint32_t) + valNum * sizeof(float)) !=
          0) {
        printf("ERROR: wrong value number. File %s is ruined.\n", besdfile.c_str());
        exit(EXIT_FAILURE);
      }
    } else {
      if (lSize - (RESERVEDUNITS * sizeof(int) + sizeof(std::uint64_t) + colNum * sizeof(std::uint64_t) +
                   valNum * sizeof(std::uint32_t) + valNum * sizeof(float)) !=
          0) {
        printf("ERROR: wrong value number. File %s is ruined.\n", besdfile.c_str());
        exit(EXIT_FAILURE);
      }
    }
    std::uint64_t colsize = colNum * sizeof(std::uint64_t);
    buffer = static_cast<char*>(malloc(sizeof(char) * (colsize)));
    if (buffer == nullptr) {
      fputs("Memory error when reading sparse BESD file.", stderr);
      exit(1);
    }
    fread(buffer, colsize, sizeof(char), fptr);

    ptr = reinterpret_cast<std::uint64_t*>(buffer);
    if (filetype == SPARSE_FILE_TYPE_3F) {
      rowSTART = sizeof(std::uint32_t) + sizeof(std::uint64_t) + colNum * sizeof(std::uint64_t);
      valSTART = sizeof(std::uint32_t) + sizeof(std::uint64_t) + colNum * sizeof(std::uint64_t) +
                 valNum * sizeof(std::uint32_t);
    } else {
      rowSTART = RESERVEDUNITS * sizeof(int) + sizeof(std::uint64_t) + colNum * sizeof(std::uint64_t);
      valSTART = RESERVEDUNITS * sizeof(int) + sizeof(std::uint64_t) + colNum * sizeof(std::uint64_t) +
                 valNum * sizeof(std::uint32_t);
    }

  } else if (filetype == DENSE_FILE_TYPE_1 || filetype == DENSE_FILE_TYPE_3) {
    if (filetype == DENSE_FILE_TYPE_3) {
      ssck = readint(fptr);
      if (ssck != -9) {
        printf("The sample size is %d.\n", ssck);
      }
      int tmp = readint(fptr);
      if (tmp != etmp.snp_num_) {
        printf("ERROR: The SNPs in your .esi file are not in consistency with the one in .besd file %s.\n",
               besdfile.c_str());
        exit(EXIT_FAILURE);
      }
      tmp = readint(fptr);
      if (tmp != etmp.prob_num_) {
        printf("ERROR: The probes in your .epi file are not in consistency with the one in .besd file %s.\n",
               besdfile.c_str());
        exit(EXIT_FAILURE);
      }
      for (int k = 4; k < RESERVEDUNITS; k++) readint(fptr);
    }

    buffer = static_cast<char*>(malloc(sizeof(char) * etmp.snp_num_ << 3));
    if (buffer == nullptr) {
      printf("Memory error when reading dense BESD file.\n");
      exit(EXIT_FAILURE);
    }
  } else {
    printf("Your file is in the old sparse format. please first re-make it by --beqtl-summary and --make-besd.\n");
    exit(EXIT_FAILURE);
  }

  // log file
  FILE* logfile = nullptr;
  std::string logfname = std::string(outFileName) + ".summary";
  logfile = fopen(logfname.c_str(), "w");
  if (!(logfile)) {
    printf("Error: Failed to open log file.\n");
    exit(1);
  }
  std::string logstr = "cis-window:\t" + itos(cis_itvl) + "Kb\ntrans-window:\t" + itos(trans_itvl) +
                       "Kb\np-value threshold of trans:\t" + dtos(transThres) + "\np-value threshold of others:\t" +
                       dtos(restThres) + "\n";
  logstr +=
      "\ncis region is indicated by [Chr, Start bp, End bp, nsnp];\ntrans region is indicated by <Chr, Start bp, End "
      "bp, nsnp>;\nthe number of other SNPs selected is indicated by (NumSNPs beyond cis and trans).\n";

  logstr +=
      "\n{ProbeID, ProbeChr, "
      "ProbeBP}\t[Chr,cis_startBP,cis_endBP,NumSNPs]\t<Chr,trans_startBP,trans_endBP,NumSNPs>\t(NumSNPs)\n";
  fputs(logstr.c_str(), logfile);
  fflush(logfile);
  cis_itvl = cis_itvl * 1000;
  trans_itvl = trans_itvl * 1000;
  std::vector<snpinfolst> snpinfo;
  std::map<std::string, int>::iterator iter;
  FILE* outlierfptr = nullptr;
  FILE* qcsryfptr = nullptr;
  if (qcflag) {
    // outlier file
    std::string outlierfname = std::string(outFileName) + ".outlier";
    outlierfptr = fopen(outlierfname.c_str(), "w");
    if (!(outlierfptr)) {
      printf("Error: Failed to open log file.\n");
      exit(1);
    }
    logstr = "SNP\tChr\tBP\tA1\tA2\tFreq\tProbe\tProbe_Chr\tProbe_bp\tGene\tOrientation\tb\tse\test_n\n";
    fputs(logstr.c_str(), outlierfptr);
    fflush(outlierfptr);
    // qc summary file
    std::string qcsryfname = std::string(outFileName) + ".qc.summary";
    qcsryfptr = fopen(qcsryfname.c_str(), "w");
    if (!(qcsryfptr)) {
      printf("Error: Failed to open log file.\n");
      exit(1);
    }
    logstr = "ProbeID\tmaxn\tminn\tavgn\tmediann\tsdn\tttlnum\trmnum\n";
    fputs(logstr.c_str(), qcsryfptr);
    fflush(qcsryfptr);
  }
  double disp = 0;
  for (int i = 0; i < etmp.include_.size(); i++) {
    progress(i, disp, static_cast<int>(etmp.include_.size()));

    techHit = false;
    bool nufreqwarnflg = false;
    std::string prbname = etmp.epi_prb_id_[etmp.include_[i]];
    int prbbp = etmp.epi_bp_[etmp.include_[i]];
    std::vector<std::uint32_t> tmprid;
    std::vector<float> tmpse;
    snpinfo.clear();
    std::uint64_t pid = etmp.include_[i];
    if (filetype == SPARSE_FILE_TYPE_3F || filetype == SPARSE_FILE_TYPE_3)
      get_snpinfo_cur_prb_sparse(snpinfo, fptr, pid, ptr, rowSTART, valSTART, &etmp, _incld_id_map, qcflag,
                                 rmTechnicaleQTL, techHit, ptech, pinsnp, pexsnp);
    else {
      int probechr = etmp.epi_chr_[pid];
      int hybridstart = -9;
      int hybridend = -9;
      if (rmTechnicaleQTL) {
        hybridstart = etmp.epi_start_[pid];
        hybridend = etmp.epi_end_[pid];
      }

      fseek(fptr, ((pid << 1) * etmp.snp_num_ + descriptive) << 2, SEEK_SET);
      memset(buffer, 0, sizeof(char) * etmp.snp_num_ << 3);
      fread(buffer, sizeof(char), etmp.snp_num_ << 3, fptr);
      auto* ft = reinterpret_cast<float*>(buffer);
      float* se_ptr = ft + etmp.snp_num_;
      for (int j = 0; j < etmp.esi_include_.size(); j++) {
        float se = *(se_ptr + etmp.esi_include_[j]);
        if (fabs(se + 9) > 1e-6) {
          snpinfolst snpinfotmp;
          strcpy2(&snpinfotmp.snprs_, etmp.esi_rs_[etmp.esi_include_[j]]);
          snpinfotmp.snpchr_ = etmp.esi_chr_[etmp.esi_include_[j]];
          snpinfotmp.bp_ = etmp.esi_bp_[etmp.esi_include_[j]];
          snpinfotmp.gd_ = etmp.esi_gd_[etmp.esi_include_[j]];
          strcpy2(&snpinfotmp.a1_, etmp.esi_allele1_[etmp.esi_include_[j]]);
          strcpy2(&snpinfotmp.a2_, etmp.esi_allele2_[etmp.esi_include_[j]]);
          snpinfotmp.freq_ = etmp.esi_freq_[etmp.esi_include_[j]];
          snpinfotmp.beta_ = *(ft + etmp.esi_include_[j]);
          snpinfotmp.se_ = se;
          double ztmp = snpinfotmp.beta_ / snpinfotmp.se_;
          double pval = pchisq(ztmp * ztmp, 1);
          if (pinsnp >= 0) {
            if (pval > pinsnp) continue;
          }
          if (pexsnp >= 0) {
            if (pval < pexsnp) continue;
          }
          if (rmTechnicaleQTL) {
            if (etmp.esi_chr_[etmp.esi_include_[j]] == probechr && etmp.esi_bp_[etmp.esi_include_[j]] >= hybridstart &&
                etmp.esi_bp_[etmp.esi_include_[j]] <= hybridend && pval <= ptech) {
              techHit = true;
            }
          }

          if (qcflag) {
            if (fabs(snpinfotmp.freq_ + 9) < 1e-6 && !nufreqwarnflg) {
              printf("WARNING: one or more NA freqencies found. This SNP would be excluded.\n");
              nufreqwarnflg = true;
              continue;
            }
            if (fabs(snpinfotmp.freq_) < 1e-8) {
              printf("WARNING: %s frequency is 0. This SNP would be excluded.\n", snpinfotmp.snprs_);
              continue;
            }
            snpinfotmp.estn_ = est_sample_size(snpinfotmp.freq_, snpinfotmp.beta_, se);
            if (snpinfotmp.estn_ < 0) {
              printf("ERROR: Negative estimated sample size found of SNP %s.\n", snpinfotmp.snprs_);
              exit(EXIT_FAILURE);
            }
            snpinfo.push_back(snpinfotmp);
          } else {
            snpinfotmp.estn_ = -9;
            snpinfo.push_back(snpinfotmp);
          }
        }
      }
    }
    if (rmTechnicaleQTL && techHit)
      printf("Probe %s contains technical SNPs. The cis-region of this probe would be removed.\n", prbname.c_str());
    probeinfolst prbifo;
    prbifo.bp_ = etmp.epi_bp_[etmp.include_[i]];
    prbifo.probechr_ = etmp.epi_chr_[etmp.include_[i]];
    strcpy2(&prbifo.probe_id_, etmp.epi_prb_id_[etmp.include_[i]]);
    strcpy2(&prbifo.genename_, etmp.epi_gene_[etmp.include_[i]]);
    prbifo.orien_ = etmp.epi_orien_[etmp.include_[i]];
    if (etmp.epi_start_.size() > 0 && etmp.epi_end_.size() > 0)  // remove technical eQTL
    {
      prbifo.start_ = etmp.epi_start_[etmp.include_[i]];
      prbifo.end_ = etmp.epi_end_[etmp.include_[i]];
    }

    //  QC
    if (qcflag && snpinfo.size() > 0) {
      std::vector<float> suminfo;  // maxn,minn,avgn,mediann,sdn,ttnum,rmnum
      qc(snpinfo, &prbifo, qc_mtd, z_thresh, suminfo, outlierfptr);
      logstr = prbname;
      for (float j : suminfo) {
        logstr += '\t' + atos(j);
      }
      logstr += '\n';
      fputs(logstr.c_str(), qcsryfptr);
      fflush(qcsryfptr);
    }
    // end of QC

    snpinfolst* sortptr = &snpinfo[0];
    qsort(sortptr, snpinfo.size(), sizeof(snpinfolst), comp_esi);

    std::vector<int> slct_idx;
    slct_sparse_per_prb(slct_idx, &prbifo, snpinfo, cis_itvl, trans_itvl, transThres, restThres, logfile,
                        extract_cis_only, techHit);  // slct_idx with no order if there are trans-rgeions
    std::stable_sort(slct_idx.begin(), slct_idx.end());
    std::vector<std::string> _rs(slct_idx.size());
    std::vector<float> _beta(slct_idx.size()), _se(slct_idx.size());

    for (int l = 0; l < slct_idx.size(); l++) {
      _rs[l] = snpinfo[slct_idx[l]].snprs_;
      _beta[l] = snpinfo[slct_idx[l]].beta_;
      _se[l] = snpinfo[slct_idx[l]].se_;
    }
    std::vector<int> rsid(_rs.size());
    for (int l = 0; l < _rs.size(); l++) {
      iter = esi_map.find(_rs[l]);
      rsid[l] = iter->second;
    }
    std::map<std::string, int> rsa_map;
    long rsNum = 0;
    for (int l = 0; l < rsid.size(); l++) {
      val.push_back(_beta[l]);
      rowids.push_back(rsid[l]);
      tmpse.push_back(_se[l]);
      tmprid.push_back(rsid[l]);
      rsNum = rsa_map.size();
    }
    for (int k = 0; k < tmpse.size(); k++) {
      val.push_back(tmpse[k]);
      rowids.push_back(tmprid[k]);
    }
    std::uint64_t real_num = tmpse.size();
    cols[(i << 1) + 1] = real_num + cols[i << 1];
    cols[(i + 1) << 1] = (real_num << 1) + cols[i << 1];

    free_snplist(snpinfo);
    free2(&prbifo.probe_id_);
    free2(&prbifo.genename_);
  }

  std::vector<int> ten_ints(RESERVEDUNITS);
  ten_ints[0] = ft2save;
  if (addn != -9) {
    printf("Adding the sample size  %d to the file %s.\n", addn, esdfile.c_str());
    ten_ints[1] = addn;
  } else if (ssck != -9) {
    printf("Saving the sample size %d to the file %s.\n", ssck, esdfile.c_str());
    ten_ints[1] = ssck;
  } else {
    ten_ints[1] = -9;
  }
  ten_ints[2] = static_cast<int>(etmp.esi_include_.size());
  ten_ints[3] = static_cast<int>(etmp.include_.size());
  for (int i = 4; i < RESERVEDUNITS; i++) ten_ints[i] = -9;
  fwrite(&ten_ints[0], sizeof(int), RESERVEDUNITS, smr1);

  std::uint64_t valNum2write = val.size();
  fwrite(&valNum2write, sizeof(std::uint64_t), 1, smr1);
  if (!cols.empty()) fwrite(cols.data(), sizeof(std::uint64_t), cols.size(), smr1);
  if (!rowids.empty()) fwrite(rowids.data(), sizeof(std::uint32_t), rowids.size(), smr1);
  if (!val.empty()) fwrite(val.data(), sizeof(float), val.size(), smr1);
  fclose(smr1);

  printf("Summary data of the specified SNPs and probes has been saved in %s.\n", logfname.c_str());
  std::cout << "\nEffect sizes (beta) and SE for " << etmp.include_.size()
            << " Probes have been saved in a binary file [" + esdfile + "]." << std::endl;

  if (buffer) free(buffer);
  fclose(fptr);
  fclose(logfile);
  if (qcflag) {
    fclose(outlierfptr);
    fclose(qcsryfptr);
  }
  if (techeQTLfile) fclose(techeQTLfile);
}

}  // namespace smr
