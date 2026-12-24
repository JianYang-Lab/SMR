// BESD metadata updates.
//
// Created by Futao Zhang on 10/03/2016.
// Copyright (c) 2016 Futao Zhang. All rights reserved.

#include "update.h"

#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>

#include "infra/comm_func.hpp"
#include "data/summary/text_parse.hpp"
#include "SMR_data.hpp"
#include "infra/string_utils.hpp"

using namespace comm_func;
using namespace string_utils;

namespace smr {
void write_epi(std::string outFileName, EqtlData* esdata) {
  printf("\nGenerating the .epi file...\n");
  std::string epifile = std::string(outFileName) + std::string(".epi");
  std::ofstream epi(epifile.c_str());
  if (!epi) throw std::runtime_error("Error: can not open the EPI file " + epifile + " to save!");
  for (int j = 0; j < esdata->_include.size(); j++) {
    epi << ((esdata->_epi_chr[esdata->_include[j]] == -9) ? "NA" : atos(esdata->_epi_chr[esdata->_include[j]])) << '\t'
        << esdata->_epi_prbID[esdata->_include[j]] << '\t' << esdata->_epi_gd[esdata->_include[j]] << '\t'
        << ((esdata->_epi_bp[esdata->_include[j]] == -9) ? "NA" : atos(esdata->_epi_bp[esdata->_include[j]])) << '\t'
        << esdata->_epi_gene[esdata->_include[j]] << '\t'
        << ((esdata->_epi_orien[esdata->_include[j]] == 'N') ? "NA" : atos(esdata->_epi_orien[esdata->_include[j]]))
        << '\n';
  }
  epi.close();
  printf("%ld probes have been saved in the file %s.\n", esdata->_include.size(), epifile.c_str());
}
void write_esi(std::string outFileName, EqtlData* esdata) {
  printf("\nGenerating the .esi file...\n");
  std::string esifile = std::string(outFileName) + std::string(".esi");
  std::ofstream esi(esifile.c_str());
  if (!esi) throw std::runtime_error("Error: can not open the ESI file to save!");
  for (int j = 0; j < esdata->_esi_include.size(); j++) {
    esi << ((esdata->_esi_chr[esdata->_esi_include[j]] == -9) ? "NA" : atos(esdata->_esi_chr[esdata->_esi_include[j]]))
        << '\t' << esdata->_esi_rs[esdata->_esi_include[j]] << '\t' << esdata->_esi_gd[esdata->_esi_include[j]] << '\t'
        << ((esdata->_esi_bp[esdata->_esi_include[j]] == -9) ? "NA" : atos(esdata->_esi_bp[esdata->_esi_include[j]]))
        << '\t' << esdata->_esi_allele1[esdata->_esi_include[j]] << '\t'
        << esdata->_esi_allele2[esdata->_esi_include[j]] << '\t'
        << (esdata->_esi_freq[esdata->_esi_include[j]] + 9 > 1e-6 ? atos(esdata->_esi_freq[esdata->_esi_include[j]])
                                                                  : "NA")
        << '\n';
  }
  esi.close();
  printf("%ld SNPs have been saved in the file %s.\n", esdata->_esi_include.size(), esifile.c_str());
}
void read_epi4u(EqtlData* eqtlinfo, std::string epifile) {
  std::ifstream epi(epifile.c_str());
  if (!epi) throw std::runtime_error("ERROR: can not open the file [" + epifile + "] to read.");
  std::cout << "Reading eQTL probe information from [" + epifile + "]." << std::endl;
  eqtlinfo->_epi_chr.clear();
  eqtlinfo->_epi_prbID.clear();
  eqtlinfo->_epi_gd.clear();
  eqtlinfo->_epi_bp.clear();
  eqtlinfo->_epi_gene.clear();
  eqtlinfo->_epi_orien.clear();
  eqtlinfo->_include.clear();
  eqtlinfo->_probe_name_map.clear();

  char buf[MAX_LINE_SIZE];
  int lineNum(0);
  while (!epi.eof()) {
    epi.getline(buf, MAX_LINE_SIZE);
    lineNum++;
  }
  if (buf[0] == '\0') lineNum--;
  eqtlinfo->_probNum = lineNum;
  std::cout << eqtlinfo->_probNum << " Probes to be included from [" + epifile + "]." << std::endl;

  eqtlinfo->_epi_chr.resize(lineNum);
  eqtlinfo->_epi_prbID.resize(lineNum);
  eqtlinfo->_epi_gd.resize(lineNum);
  eqtlinfo->_epi_bp.resize(lineNum);
  eqtlinfo->_epi_gene.resize(lineNum);
  eqtlinfo->_epi_orien.resize(lineNum);
  eqtlinfo->_include.resize(lineNum);
  epi.clear(std::ios::goodbit);
  epi.seekg(0, std::ios::beg);
  for (int i = 0; i < lineNum; i++) {
    std::string tmpStr;
    epi.getline(buf, MAX_LINE_SIZE);
    std::istringstream iss(buf);
    iss >> tmpStr;
    if (tmpStr == "NA" || tmpStr == "na" || tmpStr == "-9") {
      eqtlinfo->_epi_chr[i] = -9;
    } else {
      int tmpchr;
      if (tmpStr == "X" || tmpStr == "x") tmpchr = 23;
      else if (tmpStr == "Y" || tmpStr == "y") tmpchr = 24;
      else tmpchr = atoi(tmpStr.c_str());
      eqtlinfo->_epi_chr[i] = tmpchr;
    }
    iss >> tmpStr;
    eqtlinfo->_include[i] = i;
    if (eqtlinfo->_probe_name_map.find(tmpStr) != eqtlinfo->_probe_name_map.end()) {
      std::cout << "Warning: Duplicated probe ID \"" + tmpStr + "\" ";
      std::stringstream ss;
      ss << tmpStr << "_" << i + 1;
      tmpStr = ss.str();
      std::cout << "has been changed to \"" + tmpStr + "\".\n";
    }
    eqtlinfo->_probe_name_map.insert(std::pair<std::string, int>(tmpStr, i));

    eqtlinfo->_epi_prbID[i] = tmpStr;
    iss >> tmpStr;
    eqtlinfo->_epi_gd[i] = atoi(tmpStr.c_str());
    iss >> tmpStr;
    if (tmpStr == "NA" || tmpStr == "na" || tmpStr == "0") {
      eqtlinfo->_epi_bp[i] = -9;
    } else {
      eqtlinfo->_epi_bp[i] = atoi(tmpStr.c_str());
    }
    iss >> tmpStr;
    eqtlinfo->_epi_gene[i] = tmpStr.c_str();
    iss >> tmpStr;
    eqtlinfo->_epi_orien[i] = tmpStr.c_str()[0];
  }

  epi.close();
}
void read_esi4u(EqtlData* eqtlinfo, std::string esifile) {
  std::ifstream esi(esifile.c_str());
  if (!esi) throw std::runtime_error("ERROR: can not open the file [" + esifile + "] to read.");
  std::cout << "Reading eQTL SNP information from [" + esifile + "]." << std::endl;
  eqtlinfo->_esi_chr.clear();
  eqtlinfo->_esi_rs.clear();
  eqtlinfo->_esi_gd.clear();
  eqtlinfo->_esi_bp.clear();
  eqtlinfo->_esi_allele1.clear();
  eqtlinfo->_esi_allele2.clear();
  eqtlinfo->_esi_include.clear();
  eqtlinfo->_snp_name_map.clear();
  eqtlinfo->_esi_freq.clear();

  char buf[MAX_LINE_SIZE];
  std::vector<std::string> vs_buf;
  int lineNum(0);
  bool ptrnullfrq = false;
  while (!esi.eof()) {
    esi.getline(buf, MAX_LINE_SIZE);
    if (buf[0] != '\0') {
      vs_buf.clear();
      int col_num = split_string(buf, vs_buf, ", \t\n");
      if (col_num != 6 && col_num != 7) {
        printf("ERROR: the number of columns is incorrect in row %d!\n", lineNum + 1);
        exit(EXIT_FAILURE);
      }
      if (vs_buf[0] == "NA" || vs_buf[0] == "na" || vs_buf[0] == "0") {
        eqtlinfo->_esi_chr.push_back(-9);
      } else {
        int tmpchr;
        if (vs_buf[0] == "X" || vs_buf[0] == "x") tmpchr = 23;
        else if (vs_buf[0] == "Y" || vs_buf[0] == "y") tmpchr = 24;
        else tmpchr = atoi(vs_buf[0].c_str());
        eqtlinfo->_esi_chr.push_back(tmpchr);
      }
      if (vs_buf[1] == "NA" || vs_buf[1] == "na") {
        printf("ERROR: the SNP name is \'NA\' in row %d.\n", lineNum + 1);
        exit(EXIT_FAILURE);
      }
      if (eqtlinfo->_snp_name_map.find(vs_buf[1]) != eqtlinfo->_snp_name_map.end()) {
        std::cout << "WARNING: Duplicated SNP ID \"" + vs_buf[1] + "\" ";
        std::stringstream ss;
        ss << vs_buf[1] << "_" << lineNum + 1;
        vs_buf[1] = ss.str();
        std::cout << "has been changed to \"" + vs_buf[1] + "\".\n";
      }
      eqtlinfo->_snp_name_map.insert(std::pair<std::string, int>(vs_buf[1], lineNum));
      eqtlinfo->_esi_rs.push_back(vs_buf[1]);
      eqtlinfo->_esi_gd.push_back(atoi(vs_buf[2].c_str()));
      if (vs_buf[3] == "NA" || vs_buf[3] == "na") {
        eqtlinfo->_esi_bp.push_back(-9);
      } else {
        eqtlinfo->_esi_bp.push_back(atoi(vs_buf[3].c_str()));
      }

      to_upper(vs_buf[4]);
      eqtlinfo->_esi_allele1.push_back(vs_buf[4]);
      to_upper(vs_buf[5]);
      eqtlinfo->_esi_allele2.push_back(vs_buf[5]);
      if (col_num == 7) {
        if (vs_buf[6] == "NA" || vs_buf[6] == "na") {
          if (!ptrnullfrq) {
            ptrnullfrq = true;
          }
          eqtlinfo->_esi_freq.push_back(-9);
        } else {
          eqtlinfo->_esi_freq.push_back(atof(vs_buf[6].c_str()));
        }
      } else {
        eqtlinfo->_esi_freq.push_back(-9);
      }
      eqtlinfo->_esi_include.push_back(lineNum);
      lineNum++;
    }
  }
  eqtlinfo->_snpNum = lineNum;
  std::cout << eqtlinfo->_snpNum << " SNPs to be included from [" + esifile + "]." << std::endl;
  esi.close();
}
void update_epi_file(char* eqtlFileName, char* s_epiFileName) {
  EqtlData eqtlinfo;
  if (eqtlFileName == nullptr) {
    printf("Error: please input the BESD file by the option --beqtl-summary.\n");
    exit(EXIT_FAILURE);
  }
  std::string fname = std::string(eqtlFileName) + ".epi";
  read_epi4u(&eqtlinfo, fname);

  std::vector<std::string> update_lines;
  FILE* epifile = fopen(s_epiFileName, "r");
  char Tbuf[MAX_LINE_SIZE];
  while (fgets(Tbuf, MAX_LINE_SIZE, epifile)) update_lines.emplace_back(Tbuf);
  fclose(epifile);

  fname = std::string(eqtlFileName) + ".bak";
  write_epi(fname, &eqtlinfo);

  std::unordered_map<std::string, int>::iterator iter;
  std::vector<std::string> strlist;
  std::uint32_t line_idx = 0;
  int hit = 0;
  for (const auto& update_line : update_lines) {
    split_string(update_line, strlist, ", \t\n");
    if (strlist.size() > 6) {
    }
    if (strlist.size() < 6) {
      printf("ERROR: line %u has less than 6 items.\n", line_idx);
      exit(EXIT_FAILURE);
    }
    iter = eqtlinfo._probe_name_map.find(strlist[1]);
    if (iter != eqtlinfo._probe_name_map.end()) {
      int probeidx = iter->second;
      if (strlist[0] == "X" || strlist[0] == "x") eqtlinfo._epi_chr[probeidx] = 23;
      else if (strlist[0] == "Y" || strlist[0] == "y") eqtlinfo._epi_chr[probeidx] = 24;
      else if (atoi(strlist[0].c_str()) == 0) {
        printf("ERROR: unrecongized chromomose found:\n");
        printf("%s\n", update_line.c_str());
        printf("ERROR: please use a different number to keep this probe:\n");
        exit(EXIT_FAILURE);
      } else if (atoi(strlist[0].c_str()) > 24) {
        eqtlinfo._epi_chr[probeidx] = atoi(strlist[0].c_str());
      } else eqtlinfo._epi_chr[probeidx] = atoi(strlist[0].c_str());
      if (strlist[3] == "NA" | strlist[3] == "na") {
        printf("ERROR: probe BP is missing:\n");
        printf("%s\n", update_line.c_str());
        exit(EXIT_FAILURE);
      }
      eqtlinfo._epi_bp[probeidx] = atoi(strlist[3].c_str());
      if (strlist[4] == "NA" | strlist[4] == "na") {
      }
      eqtlinfo._epi_gene[probeidx] = strlist[4].c_str();
      if (strlist[5] == "NA" | strlist[5] == "na") {
        eqtlinfo._epi_orien[probeidx] = '*';
      } else eqtlinfo._epi_orien[probeidx] = strlist[5][0];
      hit++;
    }

    line_idx++;
  }
  write_epi(std::string(eqtlFileName), &eqtlinfo);
  printf("%d of %llu probes are updated.\n", hit, static_cast<unsigned long long>(eqtlinfo._probNum));
}
void update_esi_file(char* eqtlFileName, char* s_esiFileName) {
  EqtlData eqtlinfo;
  if (eqtlFileName == nullptr) {
    printf("Error: please input the BESD file by the option --beqtl-summary.\n");
    exit(EXIT_FAILURE);
  }
  std::string fname = std::string(eqtlFileName) + ".esi";
  read_esi4u(&eqtlinfo, fname);

  std::vector<std::string> update_lines;
  FILE* esifile = fopen(s_esiFileName, "r");
  char Tbuf[MAX_LINE_SIZE];
  while (fgets(Tbuf, MAX_LINE_SIZE, esifile)) update_lines.emplace_back(Tbuf);
  fclose(esifile);

  fname = std::string(eqtlFileName) + ".bak";
  write_esi(fname, &eqtlinfo);

  std::unordered_map<std::string, int>::iterator iter;
  std::vector<std::string> strlist;
  std::uint32_t line_idx = 0;
  int hit = 0;
  for (const auto& update_line : update_lines) {
    split_string(update_line, strlist, ", \t\n");
    if (strlist.size() > 7) {
    }
    if (strlist.size() < 6) {
      printf("ERROR: line %u has less than 6 items.\n", line_idx);
      exit(EXIT_FAILURE);
    }
    iter = eqtlinfo._snp_name_map.find(strlist[1]);
    if (iter != eqtlinfo._snp_name_map.end()) {
      int snpidx = iter->second;
      if (strlist[0] == "X" || strlist[0] == "x") eqtlinfo._esi_chr[snpidx] = 23;
      else if (strlist[0] == "Y" || strlist[0] == "y") eqtlinfo._esi_chr[snpidx] = 24;
      else if (atoi(strlist[0].c_str()) == 0) {
        printf("ERROR: unrecongized chromomose found:\n");
        printf("%s\n", update_line.c_str());
        printf("ERROR: please use a different number to keep this SNP:\n");
        exit(EXIT_FAILURE);
      } else if (atoi(strlist[0].c_str()) > 24) {
        eqtlinfo._esi_chr[snpidx] = atoi(strlist[0].c_str());
      } else eqtlinfo._esi_chr[snpidx] = atoi(strlist[0].c_str());
      if (strlist[3] == "NA" | strlist[3] == "na") {
        printf("ERROR: SNP BP is missing:\n");
        printf("%s\n", update_line.c_str());
        exit(EXIT_FAILURE);
      }
      eqtlinfo._esi_bp[snpidx] = atoi(strlist[3].c_str());
      if (strlist[4] == "NA" | strlist[4] == "na") {
      }
      eqtlinfo._esi_allele1[snpidx] = strlist[4].c_str();
      if (strlist[5] == "NA" | strlist[5] == "na") {
      }
      eqtlinfo._esi_allele2[snpidx] = strlist[5].c_str();
      if (strlist.size() == 7) {
        if (strlist[6] == "NA" || strlist[6] == "na") {
        } else {
          eqtlinfo._esi_freq[snpidx] = atof(strlist[6].c_str());
        }
      }
      hit++;
    }
    line_idx++;
  }
  write_esi(std::string(eqtlFileName), &eqtlinfo);
  printf("%d of %llu SNPs are updated.\n", hit, static_cast<unsigned long long>(eqtlinfo._snpNum));
}

void update_freq(char* eqtlFileName, char* frqfile) {
  EqtlData eqtlinfo;
  if (eqtlFileName == nullptr)
    throw std::runtime_error(
        "Error: please input eQTL summary data for updating allele frequency information by the flag --eqtl-summary.");

  read_esi_file(&eqtlinfo, std::string(eqtlFileName) + ".esi");
  std::ifstream frq(frqfile);
  if (!frq) throw std::runtime_error("Error: can not open the file [" + std::string(frqfile) + "] to read.");
  std::cout << "Reading allele frequency information from [" + std::string(frqfile) + "]." << std::endl;
  FILE* fsnpfptr = fopen((std::string(frqfile) + ".unmatched.snp.list").c_str(), "w");
  if (!(fsnpfptr)) {
    printf("Error: Failed to open unmatched SNP log file.\n");
    exit(EXIT_FAILURE);
  }

  std::vector<std::string> vs_buf;
  std::unordered_map<std::string, int>::iterator iter;
  char buf[MAX_LINE_SIZE];
  int lineNum(0);
  int fsnpNum(0);
  int falleleNum(0);
  int hitNum(0);
  while (!frq.eof()) {
    frq.getline(buf, MAX_LINE_SIZE);
    if (buf[0] != '\0') {
      vs_buf.clear();
      int col_num = split_string(buf, vs_buf, ", \t\n");
      if (col_num != 4) {
        printf("ERROR: column number is not correct in row %d!\n", lineNum + 1);
        exit(EXIT_FAILURE);
      }
      if (is_na(vs_buf[0]) || vs_buf[0] == "0") {
        printf("ERROR: SNP name is \"NA\" in row %d.\n", lineNum + 1);
        exit(EXIT_FAILURE);
      }
      if (is_na(vs_buf[3])) {
        printf("ERROR: frequency of the effect allele is \"NA\" in row %d.\n", lineNum + 1);
        exit(EXIT_FAILURE);
      }
      if (atof(vs_buf[3].c_str()) >= 1 || atof(vs_buf[3].c_str()) <= 0) {
        printf("ERROR: frequency should be between (0 , 1) in row %d.\n", lineNum + 1);
        exit(EXIT_FAILURE);
      }
      iter = eqtlinfo._snp_name_map.find(vs_buf[0]);
      if (iter != eqtlinfo._snp_name_map.end()) {
        int snpidx = iter->second;
        if (eqtlinfo._esi_allele1[snpidx] == vs_buf[1] && eqtlinfo._esi_allele2[snpidx] == vs_buf[2]) {
          eqtlinfo._esi_freq[snpidx] = atof(vs_buf[3].c_str());
          hitNum++;
        } else if (eqtlinfo._esi_allele1[snpidx] == vs_buf[2] && eqtlinfo._esi_allele2[snpidx] == vs_buf[1]) {
          eqtlinfo._esi_freq[snpidx] = 1 - atof(vs_buf[3].c_str());
          hitNum++;
        } else {
          falleleNum++;
          std::string logstr = vs_buf[0] + '\t' + "failedAlleleCheck" + '\n';
          fputs(logstr.c_str(), fsnpfptr);
        }

      } else {
        fsnpNum++;
        std::string logstr = vs_buf[0] + '\t' + "failedSNPMatch" + '\n';
        fputs(logstr.c_str(), fsnpfptr);
      }
      lineNum++;
    }
  }
  fclose(fsnpfptr);
  frq.close();
  std::cout << lineNum << " SNPs to be included from [" + std::string(frqfile) + "]." << std::endl;
  printf("%d SNPs hitted, %d SNPs failed in SNP match and %d SNPs failed in allele check.\n", hitNum, fsnpNum,
         falleleNum);

  std::string esifile = std::string(eqtlFileName) + ".esi";
  std::ofstream smr(esifile.c_str());
  if (!smr) throw std::runtime_error("Error: can not open the ESI file " + esifile + " to save!");
  for (int i = 0; i < eqtlinfo._snpNum; i++) {
    smr << eqtlinfo._esi_chr[i] << '\t' << eqtlinfo._esi_rs[i] << '\t' << eqtlinfo._esi_gd[i] << '\t'
        << eqtlinfo._esi_bp[i] << '\t' << eqtlinfo._esi_allele1[i] << '\t' << eqtlinfo._esi_allele2[i] << '\t'
        << eqtlinfo._esi_freq[i] << '\n';
  }
  smr.close();
  std::cout << eqtlinfo._snpNum << " SNPs have been saved in the file [" + esifile + "]." << std::endl;
}


///////////////////////////////////////////////////////////////////////////////
//                       SMR with shared GWAS and xQTL                       //
///////////////////////////////////////////////////////////////////////////////

}  // namespace smr
