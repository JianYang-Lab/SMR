// Summary allele harmonization, gene annotation, and SNP-set readers.

#include "annotation.h"

#include <algorithm>
#include <climits>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>

#include "infra/comm_func.hpp"
#include "infra/string_utils.hpp"

using namespace comm_func;
using namespace string_utils;

namespace smr {

void rm_unmatched_snp(GwasData* gdata, EqtlData* esdata) {
  std::cout << "Checking the consistency of SNP alleles between GWAS summary data and eQTL summary data..."
            << std::endl;
  // get the common SNPs
  std::vector<std::string> slctSNPs;
  std::vector<int> id_unmatched_esd;
  std::vector<int> id_unmatched_gwas;
  std::vector<int> gdId;
  std::vector<int> edId;
  edId.clear();
  std::vector<std::string> essnp;
  if (esdata->_esi_include.size() < esdata->_snpNum) {
    for (int i = 0; i < esdata->_esi_include.size(); i++) essnp.push_back(esdata->_esi_rs[esdata->_esi_include[i]]);
    string_utils::match_only(essnp, gdata->snpName, gdId);
    if (gdId.empty()) throw std::runtime_error("Error: no common SNPs found.");
    for (int i : gdId) slctSNPs.push_back(gdata->snpName[i]);
  } else {
    string_utils::match_only(esdata->_esi_rs, gdata->snpName, gdId);
    if (gdId.empty()) throw std::runtime_error("Error: no common SNPs found.");
    for (int i : gdId) slctSNPs.push_back(gdata->snpName[i]);
  }

  // alleles check
  string_utils::match(slctSNPs, esdata->_esi_rs, edId);
  id_unmatched_esd.clear();
  id_unmatched_gwas.clear();
  for (int i = 0; i < edId.size(); i++) {
    std::string ga1, ga2, ea1, ea2;
    ga1 = gdata->allele_1[gdId[i]];
    ga2 = gdata->allele_2[gdId[i]];
    ea1 = esdata->_esi_allele1[edId[i]];
    ea2 = esdata->_esi_allele2[edId[i]];
    // use the allele in eQTL summary data as the reference allele. so we won't get the whole besd into memroy
    if (ea1 == ga1 && ea2 == ga2) {
    } else if (ea1 == ga2 && ea2 == ga1) {
      gdata->byz[gdId[i]] = -gdata->byz[gdId[i]];

    } else {
      id_unmatched_esd.push_back(edId[i]);
      id_unmatched_gwas.push_back(gdId[i]);
    }
  }
  if (id_unmatched_esd.size() > 0) {
    std::vector<int> tmpvec;
    esdata->_esi_include.swap(tmpvec);
    set_complement(id_unmatched_esd, tmpvec, esdata->_esi_include);
  }
  if (id_unmatched_gwas.size() > 0) {
    std::vector<int> tmpvec;
    gdata->_include.swap(tmpvec);
    set_complement(id_unmatched_gwas, tmpvec, gdata->_include);
  }
  std::cout << id_unmatched_esd.size() << " SNPs failed in allele check and have been excluded. Total "
            << gdata->_include.size() << " SNPs left in GWAS summary dataset and " << esdata->_esi_include.size()
            << " SNPs left in eQTL summary dtaset." << std::endl;
}

void rm_unmatched_snp(EqtlData* etrait, EqtlData* esdata) {
  std::vector<int> id_unmatched_esd;
  std::vector<int> id_unmatched_etrait;
  // get the common SNPs
  std::vector<std::string> slctSNPs;
  std::vector<std::string> cmmnSNPs;
  std::vector<int> gdId;
  std::vector<int> edId;
  cmmnSNPs.clear();
  edId.clear();
  std::string logstr = "Checking the consistency of SNP allelesbetween 2 eQTL summary datasets. ";
  std::cout << logstr << std::endl;
  std::vector<std::string> etsnp;
  std::vector<std::string> essnp;
  if (esdata->_esi_include.size() < esdata->_snpNum || etrait->_esi_include.size() < etrait->_snpNum) {
    for (int i = 0; i < esdata->_esi_include.size(); i++) essnp.push_back(esdata->_esi_rs[esdata->_esi_include[i]]);
    for (int i = 0; i < etrait->_esi_include.size(); i++) etsnp.push_back(etrait->_esi_rs[etrait->_esi_include[i]]);
    match_only(essnp, etsnp, gdId);
    if (gdId.empty()) throw std::runtime_error("Error: no SNPs in common.");
    for (int i : gdId) slctSNPs.push_back(etsnp[i]);
  } else {
    string_utils::match_only(esdata->_esi_rs, etrait->_esi_rs, gdId);
    if (gdId.empty()) throw std::runtime_error("Error: no SNPs in common.");
    for (int i : gdId) slctSNPs.push_back(etrait->_esi_rs[i]);
  }

  // alleles check
  match(slctSNPs, esdata->_esi_rs, edId);
  gdId.clear();
  match(slctSNPs, etrait->_esi_rs, gdId);
  cmmnSNPs.clear();

  for (int i = 0; i < edId.size(); i++) {
    std::string ta1, ta2, ea1, ea2;

    ta1 = etrait->_esi_allele1[gdId[i]];
    ta2 = etrait->_esi_allele2[gdId[i]];
    ea1 = esdata->_esi_allele1[edId[i]];
    ea2 = esdata->_esi_allele2[edId[i]];
    // use the allele in eQTL summary data as the reference allele. so we won't get the whole besd into memroy
    if (ea1 == ta1 && ea2 == ta2) {
    } else if (ea1 == ta2 && ea2 == ta1) {
      if (etrait->_val.size() > 0) {
        int count = 0;
        for (int j = 0; j < etrait->_rowid.size(); j++) {
          if (etrait->_rowid[j] == gdId[i]) {
            count++;
            if (count & 1) etrait->_val[j] = -etrait->_val[j];
          }
        }
      } else {
        for (int j = 0; j < etrait->_include.size(); j++)
          if (etrait->_sexz[j][gdId[i]] + 9 > 1e-6) etrait->_bxz[j][gdId[i]] = -etrait->_bxz[j][gdId[i]];
      }

    } else {
      id_unmatched_esd.push_back(edId[i]);
      id_unmatched_etrait.push_back(gdId[i]);
    }
  }

  if (id_unmatched_esd.size() > 0) {
    std::vector<int> tmpvec;
    esdata->_esi_include.swap(tmpvec);
    set_complement(id_unmatched_esd, tmpvec, esdata->_esi_include);
  }
  if (id_unmatched_etrait.size() > 0) {
    std::vector<int> tmpvec;
    etrait->_esi_include.swap(tmpvec);
    set_complement(id_unmatched_etrait, tmpvec, etrait->_esi_include);
  }

  std::cout << id_unmatched_esd.size() << " SNPs failed in allele check and have been excluded. Total "
            << etrait->_esi_include.size() << " SNPs left in one eQTL summary dataset and "
            << esdata->_esi_include.size() << " SNPs left in another eQTL summary dtaset." << std::endl;
}

void read_gene_anno_strand(char* geneAnnoName, std::vector<int>& chr, std::vector<std::string>& genename,
                           std::vector<int>& start, std::vector<int>& end, std::vector<std::string>& strand) {
  std::ifstream flptr;
  flptr.open(geneAnnoName);
  if (!flptr) throw std::runtime_error("Error: can not open the file [" + std::string(geneAnnoName) + "] to read.");

  std::cout << "Reading gene annotation information from [" + std::string(geneAnnoName) + "]." << std::endl;

  char buf[MAX_LINE_SIZE];
  int lineNum(0);
  std::vector<std::string> vs_buf;
  int col_num = -9;

  while (!flptr.eof()) {
    std::string tmpStr;
    flptr.getline(buf, MAX_LINE_SIZE);
    if (buf[0] != '\0') {
      vs_buf.clear();
      int tmpnum = split_string(buf, vs_buf, ", \t\n");
      if (tmpnum != 4 && tmpnum != 5) {
        printf("ERROR: column number is not correct in row %d!\n", lineNum + 2);
        exit(EXIT_FAILURE);
      }
      if (col_num == -9) {
        col_num = tmpnum;
      } else {
        if (col_num != tmpnum) {
          printf("ERROR: column number is not correct in row %d!\n", lineNum + 2);
          exit(EXIT_FAILURE);
        }
      }
      int tmpchr;
      if (vs_buf[0] == "X" || vs_buf[0] == "x") tmpchr = 23;
      else if (vs_buf[0] == "Y" || vs_buf[0] == "y") tmpchr = 24;
      else tmpchr = atoi(vs_buf[0].c_str());
      chr.push_back(tmpchr);
      start.push_back(atoi(vs_buf[1].c_str()));
      end.push_back(atoi(vs_buf[2].c_str()));
      genename.emplace_back(vs_buf[3].c_str());
      if (col_num == 5) strand.emplace_back(vs_buf[4].c_str());
      lineNum++;
    }
  }
  std::cout << lineNum << " gene annotation infomation to be included from [" + std::string(geneAnnoName) + "]."
            << std::endl;
  flptr.close();
}

void read_geneAnno(std::string gAnno_file, std::vector<std::string>& gene_name, std::vector<int>& gene_chr,
                   std::vector<int>& gene_bp1, std::vector<int>& gene_bp2) {
  std::ifstream in_gAnno(gAnno_file.c_str());
  if (!in_gAnno) throw std::runtime_error("Error: can not open the file [" + gAnno_file + "] to read.");
  std::cout << "Reading physical positions of the genes from [" + gAnno_file + "]." << std::endl;
  std::string str_buf;
  std::vector<std::string> vs_buf;
  while (std::getline(in_gAnno, str_buf)) {
    if (string_utils::split_string(str_buf, vs_buf) != 4) throw std::runtime_error("Error: in line \"" + str_buf + "\".");
    gene_chr.push_back(atoi(vs_buf[0].c_str()));
    gene_bp1.push_back(atoi(vs_buf[1].c_str()));
    gene_bp2.push_back(atoi(vs_buf[2].c_str()));
    gene_name.push_back(vs_buf[3]);
  }
  in_gAnno.close();
  std::cout << "Physical positions of " << gene_name.size() << " genes have been include." << std::endl;
}

void sbat_read_snpset(BedData* bdata, char* snpset_file, std::vector<std::string>& set_name, std::vector<int>& gene_chr,
                      std::vector<int>& gene_bp1, std::vector<int>& gene_bp2,
                      std::vector<std::vector<std::string>>& snpset) {
  std::ifstream in_snpset(snpset_file);
  if (!in_snpset) throw std::runtime_error("Error: can not open the file [" + std::string(snpset_file) + "] to read.");
  std::cout << "\nReading SNP sets from [" + std::string(snpset_file) + "]." << std::endl;
  std::string str_buf;
  std::vector<std::string> vs_buf, snpset_buf, snp_name;
  std::unordered_map<std::string, int>::iterator iter;
  int i = 0;
  std::unordered_map<int, int> chr_map;
  bool warning = false;
  while (in_snpset >> str_buf) {
    if (str_buf != "END" && str_buf != "end") vs_buf.push_back(str_buf);
    else {
      if (vs_buf.empty()) continue;
      int bp1 = INT_MAX;
      int bp2 = 0;
      int chr = 0;
      chr_map.clear();
      for (i = 1; i < vs_buf.size(); i++) {
        iter = bdata->_snp_name_map.find(vs_buf[i]);
        if (iter != bdata->_snp_name_map.end()) {
          int snpbp = bdata->_bp[iter->second];
          bp1 = bp1 < snpbp ? bp1 : snpbp;
          bp2 = bp2 > snpbp ? bp2 : snpbp;
          chr = snpbp = bdata->_chr[iter->second];
          chr_map.emplace(chr, i);
          if (chr_map.size() > 1) {
            printf("ERROR: SNPs from different chromosomes found in SNP set: %s.\n", vs_buf[0].c_str());
            exit(EXIT_FAILURE);
          }
          snpset_buf.push_back(vs_buf[i]);
          snp_name.push_back(vs_buf[i]);
        }
      }

      if (snpset_buf.size() > 0) {
        if (bp2 - bp1 > 1000000 && !warning) {
          printf("WARNING: The size of at least one SNP set is over 1Mb.\n");
          warning = true;
        }

        set_name.push_back(vs_buf[0]);
        gene_chr.push_back(chr);
        gene_bp1.push_back(bp1);
        gene_bp2.push_back(bp2);
        snpset.push_back(snpset_buf);
      }
      vs_buf.clear();
      snpset_buf.clear();
    }
  }
  in_snpset.close();
  snp_name.erase(std::unique(snp_name.begin(), snp_name.end()), snp_name.end());
  std::cout << snp_name.size() << " SNPs in " << snpset.size() << " sets have been matched and included." << std::endl;
}

}  // namespace smr
