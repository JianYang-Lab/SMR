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
  if (esdata->esi_include_.size() < esdata->snp_num_) {
    for (int i = 0; i < esdata->esi_include_.size(); i++) essnp.push_back(esdata->esi_rs_[esdata->esi_include_[i]]);
    string_utils::match_only(essnp, gdata->snp_name_, gdId);
    if (gdId.empty()) throw std::runtime_error("Error: no common SNPs found.");
    for (int i : gdId) slctSNPs.push_back(gdata->snp_name_[i]);
  } else {
    string_utils::match_only(esdata->esi_rs_, gdata->snp_name_, gdId);
    if (gdId.empty()) throw std::runtime_error("Error: no common SNPs found.");
    for (int i : gdId) slctSNPs.push_back(gdata->snp_name_[i]);
  }

  // alleles check
  string_utils::match(slctSNPs, esdata->esi_rs_, edId);
  id_unmatched_esd.clear();
  id_unmatched_gwas.clear();
  for (int i = 0; i < edId.size(); i++) {
    std::string ga1, ga2, ea1, ea2;
    ga1 = gdata->allele_1_[gdId[i]];
    ga2 = gdata->allele_2_[gdId[i]];
    ea1 = esdata->esi_allele1_[edId[i]];
    ea2 = esdata->esi_allele2_[edId[i]];
    // use the allele in eQTL summary data as the reference allele. so we won't get the whole besd into memroy
    if (ea1 == ga1 && ea2 == ga2) {
    } else if (ea1 == ga2 && ea2 == ga1) {
      gdata->byz_[gdId[i]] = -gdata->byz_[gdId[i]];

    } else {
      id_unmatched_esd.push_back(edId[i]);
      id_unmatched_gwas.push_back(gdId[i]);
    }
  }
  if (id_unmatched_esd.size() > 0) {
    std::vector<int> tmpvec;
    esdata->esi_include_.swap(tmpvec);
    set_complement(id_unmatched_esd, tmpvec, esdata->esi_include_);
  }
  if (id_unmatched_gwas.size() > 0) {
    std::vector<int> tmpvec;
    gdata->include_.swap(tmpvec);
    set_complement(id_unmatched_gwas, tmpvec, gdata->include_);
  }
  std::cout << id_unmatched_esd.size() << " SNPs failed in allele check and have been excluded. Total "
            << gdata->include_.size() << " SNPs left in GWAS summary dataset and " << esdata->esi_include_.size()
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
  if (esdata->esi_include_.size() < esdata->snp_num_ || etrait->esi_include_.size() < etrait->snp_num_) {
    for (int i = 0; i < esdata->esi_include_.size(); i++) essnp.push_back(esdata->esi_rs_[esdata->esi_include_[i]]);
    for (int i = 0; i < etrait->esi_include_.size(); i++) etsnp.push_back(etrait->esi_rs_[etrait->esi_include_[i]]);
    match_only(essnp, etsnp, gdId);
    if (gdId.empty()) throw std::runtime_error("Error: no SNPs in common.");
    for (int i : gdId) slctSNPs.push_back(etsnp[i]);
  } else {
    string_utils::match_only(esdata->esi_rs_, etrait->esi_rs_, gdId);
    if (gdId.empty()) throw std::runtime_error("Error: no SNPs in common.");
    for (int i : gdId) slctSNPs.push_back(etrait->esi_rs_[i]);
  }

  // alleles check
  match(slctSNPs, esdata->esi_rs_, edId);
  gdId.clear();
  match(slctSNPs, etrait->esi_rs_, gdId);
  cmmnSNPs.clear();

  for (int i = 0; i < edId.size(); i++) {
    std::string ta1, ta2, ea1, ea2;

    ta1 = etrait->esi_allele1_[gdId[i]];
    ta2 = etrait->esi_allele2_[gdId[i]];
    ea1 = esdata->esi_allele1_[edId[i]];
    ea2 = esdata->esi_allele2_[edId[i]];
    // use the allele in eQTL summary data as the reference allele. so we won't get the whole besd into memroy
    if (ea1 == ta1 && ea2 == ta2) {
    } else if (ea1 == ta2 && ea2 == ta1) {
      if (etrait->val_.size() > 0) {
        int count = 0;
        for (int j = 0; j < etrait->rowid_.size(); j++) {
          if (etrait->rowid_[j] == gdId[i]) {
            count++;
            if (count & 1) etrait->val_[j] = -etrait->val_[j];
          }
        }
      } else {
        for (int j = 0; j < etrait->include_.size(); j++)
          if (etrait->sexz_[j][gdId[i]] + 9 > 1e-6) etrait->bxz_[j][gdId[i]] = -etrait->bxz_[j][gdId[i]];
      }

    } else {
      id_unmatched_esd.push_back(edId[i]);
      id_unmatched_etrait.push_back(gdId[i]);
    }
  }

  if (id_unmatched_esd.size() > 0) {
    std::vector<int> tmpvec;
    esdata->esi_include_.swap(tmpvec);
    set_complement(id_unmatched_esd, tmpvec, esdata->esi_include_);
  }
  if (id_unmatched_etrait.size() > 0) {
    std::vector<int> tmpvec;
    etrait->esi_include_.swap(tmpvec);
    set_complement(id_unmatched_etrait, tmpvec, etrait->esi_include_);
  }

  std::cout << id_unmatched_esd.size() << " SNPs failed in allele check and have been excluded. Total "
            << etrait->esi_include_.size() << " SNPs left in one eQTL summary dataset and "
            << esdata->esi_include_.size() << " SNPs left in another eQTL summary dtaset." << std::endl;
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
        iter = bdata->snp_name_map_.find(vs_buf[i]);
        if (iter != bdata->snp_name_map_.end()) {
          int snpbp = bdata->bp_[iter->second];
          bp1 = bp1 < snpbp ? bp1 : snpbp;
          bp2 = bp2 > snpbp ? bp2 : snpbp;
          chr = snpbp = bdata->chr_[iter->second];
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
