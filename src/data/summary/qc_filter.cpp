// Summary-data SNP/probe filtering, allele harmonization, and frequency QC.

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

using namespace comm_func;
using namespace distributions;
using namespace string_utils;

namespace smr {

bool is_na(const std::string& val);

void free_gwas_data(GwasData* gdata) {
  gdata->snpName.clear();
  gdata->allele_1.clear();
  gdata->allele_2.clear();
  gdata->freq.clear();
  gdata->byz.clear();
  gdata->seyz.clear();
  gdata->pvalue.clear();
  gdata->splSize.clear();
}

void read_snp_prb_list(std::string snpprblistfile, std::vector<std::string>& prblist,
                     std::unordered_map<std::string, std::string>& prb_snp) {
  // Read probe file
  prblist.clear();
  prb_snp.clear();
  FILE* rfile = fopen(snpprblistfile.c_str(), "r");
  if (!rfile) {
  }
  printf("Reading the SNP - probe list from %s ...\n", snpprblistfile.c_str());
  char Tbuf[MAX_LINE_SIZE];
  int line_idx = 0;
  std::vector<std::string> strlist;
  while (fgets(Tbuf, MAX_LINE_SIZE, rfile)) {
    split_string(Tbuf, strlist, ", \t\n");
    if (strlist.size() != 2) {
      printf("ERROR: line %d doesn't have 2 items.\n", line_idx);
      exit(EXIT_FAILURE);
    }
    std::string tarsnp = strlist[0];
    std::string tarprb = strlist[1];
    prb_snp.emplace(tarprb, tarsnp);
    if (prb_snp.size() == line_idx) {
      printf("ERROR: Duplicate probe found : %s.\n", tarprb.c_str());
      exit(EXIT_FAILURE);
    }
    prblist.push_back(tarprb);
    line_idx++;
  }
  fclose(rfile);
  printf("%d SNP - probe pairs have been read from %s.\n", line_idx, snpprblistfile.c_str());
}

void extract_targets(EqtlData* eqtlinfo, const std::string& snpprblistfile,
                     std::unordered_map<std::string, std::string>& prb_snp) {
  std::vector<std::string> prblist;
  read_snp_prb_list(snpprblistfile, prblist, prb_snp);
  std::vector<std::string> raw_problist;
  for (int i = 0; i < eqtlinfo->_include.size(); i++)
    raw_problist.push_back(eqtlinfo->_epi_prbID[eqtlinfo->_include[i]]);
  std::vector<std::string> common_probes;
  set_intersect(prblist, raw_problist, common_probes);
  eqtlinfo->_include.clear();
  string_utils::match_only(common_probes, eqtlinfo->_epi_prbID, eqtlinfo->_include);
  std::stable_sort(eqtlinfo->_include.begin(), eqtlinfo->_include.end());
  std::cout << eqtlinfo->_include.size() << " probes are extracted from [" + snpprblistfile + "]." << std::endl;
}

void extract_eqtl_by_chr(EqtlData* eqtlinfo, int snpchr) {
  for (auto it = eqtlinfo->_esi_include.begin(); it != eqtlinfo->_esi_include.end();) {
    if (eqtlinfo->_esi_chr[*it] != snpchr) {
      it = eqtlinfo->_esi_include.erase(it);
    } else {
      ++it;
    }
  }

  size_t esi_size = eqtlinfo->_esi_include.size();
  fmt::println("{} SNPs are extracted from chromosome [{}].", esi_size, snpchr);
}

void extract_epi_by_chr(EqtlData* eqtlinfo, int prbchr) {
  for (auto it = eqtlinfo->_include.begin(); it != eqtlinfo->_include.end();) {
    if (eqtlinfo->_epi_chr[*it] != prbchr) {
      it = eqtlinfo->_include.erase(it);
    } else {
      ++it;
    }
  }

  size_t epi_size = eqtlinfo->_include.size();
  fmt::println("{} probes are extracted from chromosome [{}].", epi_size, prbchr);
}

void extract_eqtl_snp(EqtlData* eqtlinfo, const std::string& snplstName) {
  std::vector<std::string> snplist;
  std::string msg = "SNPs";
  read_msg_list(snplstName, snplist, msg);
  if (eqtlinfo->_esi_include.size() == eqtlinfo->_snpNum) {
    eqtlinfo->_esi_include.clear();
    string_utils::match_only(snplist, eqtlinfo->_esi_rs, eqtlinfo->_esi_include);
    std::stable_sort(eqtlinfo->_esi_include.begin(), eqtlinfo->_esi_include.end());
  } else {
    std::vector<int> icld_step1;
    string_utils::match_only(snplist, eqtlinfo->_esi_rs, icld_step1);

    std::vector<int> common_probes;
    set_intersect(icld_step1, eqtlinfo->_esi_include, common_probes);
    eqtlinfo->_esi_include.clear();
    eqtlinfo->_esi_include = common_probes;
    std::stable_sort(eqtlinfo->_esi_include.begin(), eqtlinfo->_esi_include.end());
  }

  std::cout << eqtlinfo->_esi_include.size() << " SNPs are extracted from [" + snplstName + "]." << std::endl;
}

void extract_eqtl_snp(EqtlData* eqtlinfo, const std::string& snporprb, int Wind, const std::string& msg) {
  std::string logstr;

  int bp = -9;
  int chr = -9;
  if (msg == "SNP") {
    const auto snp_it = eqtlinfo->_snp_name_map.find(snporprb);
    if (snp_it == eqtlinfo->_snp_name_map.end()) {
      logstr = "ERROR: Can't find the SNP " + snporprb + ". Please check.\n";
      fputs(logstr.c_str(), stdout);
      exit(1);
    }
    const int idx = snp_it->second;
    bp = eqtlinfo->_esi_bp[idx];
    chr = eqtlinfo->_esi_chr[idx];
  } else if (msg == "probe") {
    long idx = -9;
    const auto probe_it = eqtlinfo->_probe_name_map.find(snporprb);
    if (probe_it != eqtlinfo->_probe_name_map.end() &&
        std::binary_search(eqtlinfo->_include.begin(), eqtlinfo->_include.end(), probe_it->second)) {
      idx = probe_it->second;
    } else {
      for (int i = 0; i < eqtlinfo->_include.size(); i++) {
        if (eqtlinfo->_epi_prbID[eqtlinfo->_include[i]] == snporprb) idx = eqtlinfo->_include[i];
      }
    }
    if (idx == -9) {
      logstr = "ERROR: Can't find the probe " + snporprb + ". Please check.\n";
      fputs(logstr.c_str(), stdout);
      exit(1);
    }
    bp = eqtlinfo->_epi_bp[idx];
    chr = eqtlinfo->_epi_chr[idx];
  }

  int upbound = bp + Wind * 1000;
  int tmpint = bp - Wind * 1000;
  int lowbound = tmpint > 0 ? tmpint : 0;
  std::vector<int> newIcld;
  for (int i = 0; i < eqtlinfo->_esi_include.size(); i++) {
    tmpint = eqtlinfo->_esi_include[i];
    if (eqtlinfo->_esi_chr[tmpint] == chr && eqtlinfo->_esi_bp[tmpint] >= lowbound &&
        eqtlinfo->_esi_bp[tmpint] <= upbound)
      newIcld.push_back(tmpint);
  }
  eqtlinfo->_esi_include.clear();
  eqtlinfo->_esi_include = newIcld;
  std::cout << eqtlinfo->_esi_include.size()
            << " SNPs are extracted from the region: " + atos(Wind) + " Kb around [" + snporprb + "]." << std::endl;
}
void extract_eqtl_single_snp(EqtlData* eqtlinfo, const std::string& snprs) {
  std::string logstr;
  const auto snp_it = eqtlinfo->_snp_name_map.find(snprs);
  if (snp_it == eqtlinfo->_snp_name_map.end()) {
    logstr = "ERROR: Can't find the SNP " + snprs + " in the dataset. Please check.\n";
    fputs(logstr.c_str(), stdout);
    exit(1);
  }
  const int idx = snp_it->second;
  eqtlinfo->_esi_include.clear();
  eqtlinfo->_esi_include.push_back(static_cast<int>(idx));
  std::cout << snprs << " is extracted. " << std::endl;
}
void extract_eqtl_snp(EqtlData* eqtlinfo, const std::string& fromsnprs, const std::string& tosnprs) {
  std::string logstr;
  long fromidx = std::find(eqtlinfo->_esi_rs.begin(), eqtlinfo->_esi_rs.end(), fromsnprs) - eqtlinfo->_esi_rs.begin();
  if (fromidx == eqtlinfo->_esi_rs.size()) {
    logstr = "ERROR: Can't find the SNP " + fromsnprs + " in the dataset. Please check.\n";
    fputs(logstr.c_str(), stdout);
    exit(1);
  }
  int fromsnpbp = eqtlinfo->_esi_bp[fromidx];
  int snpchr = eqtlinfo->_esi_chr[fromidx];

  long toidx = std::find(eqtlinfo->_esi_rs.begin(), eqtlinfo->_esi_rs.end(), tosnprs) - eqtlinfo->_esi_rs.begin();
  if (toidx == eqtlinfo->_esi_rs.size()) {
    logstr = "ERROR: Can't find the SNP " + tosnprs + " in the dataset. Please check.\n";
    fputs(logstr.c_str(), stdout);
    exit(1);
  }
  int tosnpbp = eqtlinfo->_esi_bp[toidx];
  int tosnpchr = eqtlinfo->_esi_chr[toidx];
  if (tosnpchr != snpchr) {
    logstr = "ERROR: SNP " + fromsnprs + " and SNP " + tosnprs + " are not one the same chromosome. Please check.\n";
    fputs(logstr.c_str(), stdout);
    exit(1);
  }

  if (fromsnpbp > tosnpbp) {
    int tmp = fromsnpbp;
    fromsnpbp = tosnpbp;
    tosnpbp = tmp;
  }

  std::vector<int> newIcld;
  for (int i = 0; i < eqtlinfo->_esi_include.size(); i++) {
    int tmpint = eqtlinfo->_esi_include[i];
    if (eqtlinfo->_esi_chr[tmpint] == snpchr && eqtlinfo->_esi_bp[tmpint] >= fromsnpbp &&
        eqtlinfo->_esi_bp[tmpint] <= tosnpbp)
      newIcld.push_back(tmpint);
  }
  eqtlinfo->_esi_include.clear();
  eqtlinfo->_esi_include = newIcld;
  std::cout << eqtlinfo->_esi_include.size() << " SNPs are extracted from SNP " + fromsnprs + " to SNP " + tosnprs + "."
            << std::endl;
}
void extract_eqtl_snp(EqtlData* eqtlinfo, int chr, int fromsnpkb, int tosnpkb) {
  int fromsnpbp = fromsnpkb * 1000;
  int tosnpbp = tosnpkb * 1000;

  if (fromsnpbp > tosnpbp) {
    int tmp = fromsnpbp;
    fromsnpbp = tosnpbp;
    tosnpbp = tmp;
  }

  std::vector<int> newIcld;
  for (int i = 0; i < eqtlinfo->_esi_include.size(); i++) {
    int tmpint = eqtlinfo->_esi_include[i];
    if (eqtlinfo->_esi_chr[tmpint] == chr && eqtlinfo->_esi_bp[tmpint] >= fromsnpbp &&
        eqtlinfo->_esi_bp[tmpint] <= tosnpbp)
      newIcld.push_back(tmpint);
  }
  eqtlinfo->_esi_include.clear();
  eqtlinfo->_esi_include = newIcld;
  std::cout << eqtlinfo->_esi_include.size()
            << " SNPs are extracted from SNP BP: " + atos(fromsnpkb) + " Kb to SNP BP: " + atos(tosnpkb) + " Kb."
            << std::endl;
}

void exclude_eqtl_snp(EqtlData* eqtlinfo, const std::string& snplstName) {
  std::vector<std::string> snplist;
  std::vector<std::string> mapstr;
  std::vector<int> tmp;
  std::string msg = "SNPs";
  read_msg_list(snplstName, snplist, msg);
  int pre_num = eqtlinfo->_esi_include.size();
  mapstr.resize(pre_num);
  tmp.resize(pre_num);
  for (int i = 0; i < pre_num; i++) {
    mapstr[i] = eqtlinfo->_esi_rs[eqtlinfo->_esi_include[i]];
    tmp[i] = eqtlinfo->_esi_include[i];
  }

  eqtlinfo->_esi_include.clear();
  string_utils::set_complement(snplist, mapstr, tmp, eqtlinfo->_esi_include);  // sorted
  std::stable_sort(eqtlinfo->_esi_include.begin(), eqtlinfo->_esi_include.end());
  std::cout << pre_num - eqtlinfo->_esi_include.size() << " SNPs are excluded from [" + snplstName + "] and there are "
            << eqtlinfo->_esi_include.size() << " SNPs remaining." << std::endl;
}

void read_epistartend(EqtlData* eqtlinfo, char* prbseqregion) {
  std::vector<std::string> problist;
  std::vector<int> start;
  std::vector<int> end;
  eqtlinfo->_epi_start.resize(eqtlinfo->_probNum);
  eqtlinfo->_epi_end.resize(eqtlinfo->_probNum);
  for (int i = 0; i < eqtlinfo->_probNum; i++) {
    eqtlinfo->_epi_start[i] = -9;
    eqtlinfo->_epi_end[i] = -9;
  }
  char Tbuf[MAX_LINE_SIZE];
  FILE* epifile = fopen(prbseqregion, "r");
  if (!epifile) {
    printf("File %s open failed.\n", prbseqregion);
    exit(EXIT_FAILURE);
  }
  printf("Reading the information of the probe hybridization region from %s ...\n", prbseqregion);
  std::vector<std::string> strlist;
  int line_idx = 0, hit = 0;
  std::unordered_map<std::string, int>::iterator iter;
  while (fgets(Tbuf, MAX_LINE_SIZE, epifile)) {
    split_string(Tbuf, strlist, ", \t\n");
    if (strlist.size() < 4) {
      printf("ERROR: line %u has more than 5 items.\n", line_idx);
      exit(EXIT_FAILURE);
    }
    std::string prbname = strlist[1];
    iter = eqtlinfo->_probe_name_map.find(prbname);
    if (iter != eqtlinfo->_probe_name_map.end()) {
      int sta = atoi(strlist[2].c_str());
      int en = atoi(strlist[3].c_str());
      if (sta < 0) {
        printf("ERROR: the start position %d should not be negative.\n", sta);
        exit(EXIT_FAILURE);
      }
      if (en < 0) {
        printf("ERROR: the end position %d should not be negative.\n", en);
        exit(EXIT_FAILURE);
      }
      if (sta > en) {
        printf("ERROR: the start position %d should not be larger than the end position %d.\n", sta, en);
        exit(EXIT_FAILURE);
      }
      eqtlinfo->_epi_start[iter->second] = sta;
      eqtlinfo->_epi_end[iter->second] = en;
      hit++;
    }
    line_idx++;
  }
  printf("%d rows are included from %s and %d of them are matched with %ld probes in the .epi file.\n", line_idx,
         prbseqregion, hit, eqtlinfo->_include.size());
  fclose(epifile);
}

void extract_prob(EqtlData* eqtlinfo, const std::string& problstName) {
  std::vector<std::string> problist;
  std::string msg = "probes";
  read_msg_list(problstName, problist, msg);
  std::vector<std::string> raw_problist;
  for (int i = 0; i < eqtlinfo->_include.size(); i++)
    raw_problist.push_back(eqtlinfo->_epi_prbID[eqtlinfo->_include[i]]);
  std::vector<std::string> common_probes;
  set_intersect(problist, raw_problist, common_probes);
  eqtlinfo->_include.clear();
  string_utils::match_only(common_probes, eqtlinfo->_epi_prbID, eqtlinfo->_include);
  std::stable_sort(eqtlinfo->_include.begin(), eqtlinfo->_include.end());
  std::cout << eqtlinfo->_include.size() << " probes are extracted from [" + problstName + "]." << std::endl;
}

void extract_prob_by_gene(EqtlData* eqtlinfo, const std::string& genelistName) {
  std::vector<std::string> genelist;
  std::string msg = "genes";
  read_msg_list(genelistName, genelist, msg);
  std::unordered_set<std::string> target_genes;
  target_genes.reserve(genelist.size());
  for (const auto& gene : genelist) target_genes.emplace(gene);

  std::vector<int> new_include;
  new_include.reserve(eqtlinfo->_include.size());
  std::vector<std::string> aliases;
  for (const auto idx : eqtlinfo->_include) {
    const std::string& gene = eqtlinfo->_epi_gene[idx];
    if (target_genes.find(gene) != target_genes.end()) {
      new_include.push_back(idx);
      continue;
    }

    aliases.clear();
    if (split_string(gene, aliases) > 1) {
      for (const auto& alias : aliases) {
        if (target_genes.find(alias) != target_genes.end()) {
          new_include.push_back(idx);
          break;
        }
      }
    }
  }
  eqtlinfo->_include.swap(new_include);
  std::stable_sort(eqtlinfo->_include.begin(), eqtlinfo->_include.end());
  std::cout << eqtlinfo->_include.size() << " probes are extracted from [" + genelistName + "]." << std::endl;
}

void extract_prob(EqtlData* eqtlinfo, const std::string& prbname, int prbWind) {
  std::string logstr;
  const auto probe_it = eqtlinfo->_probe_name_map.find(prbname);
  if (probe_it == eqtlinfo->_probe_name_map.end()) {
    logstr = "ERROR: Can't find probe " + prbname + " in the dataset. Please check.\n";
    fputs(logstr.c_str(), stdout);
    exit(1);
  }
  const int idx = probe_it->second;
  int prbbp = eqtlinfo->_epi_bp[idx];
  int prbchr = eqtlinfo->_epi_chr[idx];
  int upbound = prbbp + prbWind * 1000;
  int tmpint = prbbp - prbWind * 1000;
  int lowbound = tmpint > 0 ? tmpint : 0;
  std::vector<int> newIcld;
  newIcld.reserve(eqtlinfo->_include.size());
  for (int i = 0; i < eqtlinfo->_include.size(); i++) {
    tmpint = eqtlinfo->_include[i];
    if (eqtlinfo->_epi_chr[tmpint] == prbchr && eqtlinfo->_epi_bp[tmpint] >= lowbound &&
        eqtlinfo->_epi_bp[tmpint] <= upbound)
      newIcld.push_back(tmpint);
  }
  eqtlinfo->_include.clear();
  eqtlinfo->_include = std::move(newIcld);
  std::cout << eqtlinfo->_include.size()
            << " probes are extracted from the region: " + atos(prbWind) + " Kb around [" + prbname + "]." << std::endl;
}

void extract_eqtl_single_probe(EqtlData* eqtlinfo, const std::string& prbname, bool prtscr) {
  std::string logstr;
  const auto probe_it = eqtlinfo->_probe_name_map.find(prbname);
  if (probe_it == eqtlinfo->_probe_name_map.end()) {
    logstr = "ERROR: Can't find probe " + prbname + ". Please check.\n";
    fputs(logstr.c_str(), stdout);
    exit(1);
  }
  const int idx = probe_it->second;

  eqtlinfo->_include.clear();
  eqtlinfo->_include.push_back(idx);
  if (prtscr) std::cout << prbname << " is extracted. " << std::endl;
}

void extract_eqtl_prob(EqtlData* eqtlinfo, const std::string& fromprbname, const std::string& toprbname) {
  std::string logstr;
  const auto from_it = eqtlinfo->_probe_name_map.find(fromprbname);
  if (from_it == eqtlinfo->_probe_name_map.end()) {
    logstr = "ERROR: Can't find SNP " + fromprbname + " in the dataset. Please check.\n";
    fputs(logstr.c_str(), stdout);
    exit(1);
  }
  const int fromidx = from_it->second;
  int fromprbbp = eqtlinfo->_epi_bp[fromidx];
  int prbchr = eqtlinfo->_epi_chr[fromidx];

  const auto to_it = eqtlinfo->_probe_name_map.find(toprbname);
  if (to_it == eqtlinfo->_probe_name_map.end()) {
    logstr = "ERROR: Can't find SNP " + toprbname + " in the dataset. Please check.\n";
    fputs(logstr.c_str(), stdout);
    exit(1);
  }
  const int toidx = to_it->second;
  int toprbbp = eqtlinfo->_epi_bp[toidx];
  int toprbchr = eqtlinfo->_epi_chr[toidx];
  if (toprbchr != prbchr) {
    logstr =
        "ERROR: probe " + fromprbname + " and probe " + toprbname + " are not on the same chromosome. Please check.\n";
    fputs(logstr.c_str(), stdout);
    exit(1);
  }

  if (fromprbbp > toprbbp) {
    int tmp = fromprbbp;
    fromprbbp = toprbbp;
    toprbbp = tmp;
  }

  std::vector<int> newIcld;
  for (int i = 0; i < eqtlinfo->_include.size(); i++) {
    int tmpint = eqtlinfo->_include[i];
    if (eqtlinfo->_epi_chr[tmpint] == prbchr && eqtlinfo->_epi_bp[tmpint] >= fromprbbp &&
        eqtlinfo->_epi_bp[tmpint] <= toprbbp)
      newIcld.push_back(tmpint);
  }
  eqtlinfo->_include.clear();
  eqtlinfo->_include = newIcld;
  std::cout << eqtlinfo->_include.size()
            << " probes are extracted from probe : " + fromprbname + " to probe " + toprbname + "." << std::endl;
}

void extract_eqtl_prob(EqtlData* eqtlinfo, int chr, int fromprbkb, int toprbkb) {
  int fromprbbp = fromprbkb * 1000;
  int toprbbp = toprbkb * 1000;

  if (fromprbbp > toprbbp) {
    std::swap(fromprbbp, toprbbp);
  }

  for (auto it = eqtlinfo->_include.begin(); it != eqtlinfo->_include.end();) {
    if (eqtlinfo->_epi_chr[*it] == chr && eqtlinfo->_epi_bp[*it] >= fromprbbp && eqtlinfo->_epi_bp[*it] <= toprbbp) {
      ++it;
    } else {
      it = eqtlinfo->_include.erase(it);
    }
  }

  size_t probs_len = eqtlinfo->_include.size();
  fmt::println("{} probes are extracted from probe BP: {}Kb to probe BP: {}Kb.", probs_len, fromprbkb, toprbkb);
}

void extract_prob_by_single_gene(EqtlData* eqtlinfo, const std::string& genename) {
  std::vector<int> newIcld;
  for (int i = 0; i < eqtlinfo->_include.size(); i++) {
    int tmpint = eqtlinfo->_include[i];
    if (eqtlinfo->_epi_gene[tmpint] == genename) newIcld.push_back(tmpint);
  }
  eqtlinfo->_include.clear();
  eqtlinfo->_include = newIcld;
  std::cout << eqtlinfo->_include.size() << " probes are extracted that are mapping to gene: " + genename + "."
            << std::endl;
}

void exclude_prob(EqtlData* eqtlinfo, const std::string& problstName) {
  std::vector<std::string> problist;
  std::vector<std::string> mappro;
  std::vector<int> tmp;
  std::string msg = "probes";
  read_msg_list(problstName, problist, msg);
  int pre_num = eqtlinfo->_include.size();
  mappro.resize(pre_num);
  tmp.resize(pre_num);
  for (int i = 0; i < pre_num; i++) {
    mappro[i] = eqtlinfo->_epi_prbID[eqtlinfo->_include[i]];
    tmp[i] = eqtlinfo->_include[i];
  }

  eqtlinfo->_include.clear();
  string_utils::set_complement(problist, mappro, tmp, eqtlinfo->_include);

  std::cout << pre_num - eqtlinfo->_include.size() << " probes are excluded from [" + problstName + "]and there are "
            << eqtlinfo->_include.size() << " probes remaining." << std::endl;
}

void exclude_eqtl_single_probe(EqtlData* eqtlinfo, std::string prbname) {
  std::string logstr;
  std::vector<int> newIcld;
  for (int i = 0; i < eqtlinfo->_include.size(); i++) {
    int idx = eqtlinfo->_include[i];
    if (eqtlinfo->_epi_prbID[idx] != prbname) newIcld.push_back(idx);
  }

  if (newIcld.size() == eqtlinfo->_include.size()) {
    logstr = "WARNING: Can't find probe " + prbname + " in the dataset. Nothing to exclude.\n";
    fputs(logstr.c_str(), stdout);

  } else {
    eqtlinfo->_include.clear();
    eqtlinfo->_include = newIcld;
    std::cout << prbname << " is excluded from the dataset. " << std::endl;
  }
}

void allele_check(BedData* bdata, GwasData* gdata, EqtlData* esdata) {
  // get the common SNPs
  std::vector<std::string> slctSNPs;
  std::vector<std::string> b_snp_name;
  std::vector<std::string> common_snps;
  std::vector<int> bdId;
  std::vector<int> gdId;
  std::vector<int> edId;
  common_snps.clear();
  edId.clear();
  std::string logstr =
      "Checking the consistency of the alleles of each SNP between pairwise data sets (including the GWAS summary "
      "data, the eQTL summary data and the LD reference data).";
  std::cout << logstr << std::endl;

  std::vector<std::string> bsnp;
  std::vector<std::string> essnp;
  if (bdata->_include.size() < bdata->_snp_num || esdata->_esi_include.size() < esdata->_snpNum) {
    for (int i = 0; i < bdata->_include.size(); i++) bsnp.push_back(bdata->_snp_name[bdata->_include[i]]);
    for (int i = 0; i < esdata->_esi_include.size(); i++) essnp.push_back(esdata->_esi_rs[esdata->_esi_include[i]]);
    string_utils::match_only(bsnp, gdata->snpName, edId);
    if (edId.empty()) throw std::runtime_error("Error: no SNPs in common between reference data and GWAS data.");
    for (int i : edId) common_snps.push_back(gdata->snpName[i]);
    string_utils::match_only(common_snps, essnp, edId);
    if (edId.empty()) throw std::runtime_error("Error: no SNPs in common.");
    for (int& i : edId) i = esdata->_esi_include[i];
    for (int i : edId) slctSNPs.push_back(esdata->_esi_rs[i]);
  } else {
    string_utils::match_only(bdata->_snp_name, gdata->snpName, edId);
    if (edId.empty()) throw std::runtime_error("Error: no SNPs in common  between reference data and GWAS data.");
    for (int i : edId) common_snps.push_back(gdata->snpName[i]);
    edId.clear();
    string_utils::match_only(common_snps, esdata->_esi_rs, edId);
    if (edId.empty()) throw std::runtime_error("Error: no SNPs in common.");
    for (int i : edId) slctSNPs.push_back(esdata->_esi_rs[i]);
  }

  // slctSNPs is in the order as bdata. so bdId is in increase order. edId and gdId may not.

  // alleles check
  string_utils::match(slctSNPs, bdata->_snp_name, bdId);
  string_utils::match(slctSNPs, gdata->snpName, gdId);
  common_snps.clear();
  bdata->_include.clear();
  gdata->_include.clear();
  esdata->_esi_include.clear();

  for (int i = 0; i < edId.size(); i++) {
    std::string a1, a2, ga1, ga2, ea1, ea2;
    a1 = bdata->_allele1[bdId[i]];
    a2 = bdata->_allele2[bdId[i]];
    ga1 = gdata->allele_1[gdId[i]];
    ga2 = gdata->allele_2[gdId[i]];
    ea1 = esdata->_esi_allele1[edId[i]];
    ea2 = esdata->_esi_allele2[edId[i]];
    // use the allele in eQTL summary data as the reference allele. so we won't get the whole besd into memroy
    if (ea1 == a1 && ea2 == a2) {
      if (ea1 == ga1 && ea2 == ga2) {
        bdata->_include.push_back(bdId[i]);
        gdata->_include.push_back(gdId[i]);
        esdata->_esi_include.push_back(edId[i]);
      } else if (ea1 == ga2 && ea2 == ga1) {
        bdata->_include.push_back(bdId[i]);
        gdata->_include.push_back(gdId[i]);
        esdata->_esi_include.push_back(edId[i]);

        gdata->byz[gdId[i]] = -gdata->byz[gdId[i]];
        std::string tmpch = gdata->allele_1[gdId[i]];
        gdata->allele_1[gdId[i]] = gdata->allele_2[gdId[i]];
        gdata->allele_2[gdId[i]] = tmpch;
        if (gdata->freq[gdId[i]] > 0) gdata->freq[gdId[i]] = 1 - gdata->freq[gdId[i]];
      }
    } else if (ea1 == a2 && ea2 == a1) {
      if (ea1 == ga1 && ea2 == ga2) {
        bdata->_include.push_back(bdId[i]);
        gdata->_include.push_back(gdId[i]);
        esdata->_esi_include.push_back(edId[i]);

        std::string tmpch = bdata->_ref_A[bdId[i]];
        bdata->_ref_A[bdId[i]] = bdata->_other_A[bdId[i]];
        bdata->_other_A[bdId[i]] = tmpch;

      } else if (ea1 == ga2 && ea2 == ga1) {
        bdata->_include.push_back(bdId[i]);
        gdata->_include.push_back(gdId[i]);
        esdata->_esi_include.push_back(edId[i]);

        gdata->byz[gdId[i]] = -gdata->byz[gdId[i]];
        std::string tmpch = gdata->allele_1[gdId[i]];
        gdata->allele_1[gdId[i]] = gdata->allele_2[gdId[i]];
        gdata->allele_2[gdId[i]] = tmpch;
        if (gdata->freq[gdId[i]] > 0) gdata->freq[gdId[i]] = 1 - gdata->freq[gdId[i]];

        tmpch = bdata->_ref_A[bdId[i]];
        bdata->_ref_A[bdId[i]] = bdata->_other_A[bdId[i]];
        bdata->_other_A[bdId[i]] = tmpch;
      }
    }
  }

  logstr = itos(bdata->_include.size()) + " SNPs are included after allele checking. ";
  std::cout << logstr << std::endl;

  // only update _snp_name_map which would be used in read bed file.
  std::unordered_map<std::string, int> id_map_buf(bdata->_snp_name_map);
  for (int i = 0; i < bdata->_include.size(); i++) id_map_buf.erase(bdata->_snp_name[bdata->_include[i]]);
  std::unordered_map<std::string, int>::iterator iter;
  for (iter = id_map_buf.begin(); iter != id_map_buf.end(); iter++) bdata->_snp_name_map.erase(iter->first);
}
bool freq_ck_fail(double bfrq, double gfrq, double efrq, double freqthresh) {
  bool fail = false;
  if (bfrq < 0 && gfrq > 0 && efrq > 0) {
    if (fabs(gfrq - efrq) > freqthresh) fail = true;
  } else if (bfrq > 0 && gfrq < 0 && efrq > 0) {
    if (fabs(bfrq - efrq) > freqthresh) fail = true;
  } else if (bfrq > 0 && gfrq > 0 && efrq < 0) {
    if (fabs(bfrq - gfrq) > freqthresh) fail = true;
  } else if (bfrq > 0 && gfrq > 0 && efrq > 0) {
    if (fabs(bfrq - gfrq) > freqthresh || fabs(bfrq - efrq) > freqthresh || fabs(gfrq - efrq) > freqthresh) fail = true;
  }
  return fail;
}
void allele_check(LdData* ldinfo, GwasData* gdata, EqtlData* esdata, double maf, double& freqthresh,
                  double& percenthresh) {
  printf(
      "Checking the consistency of the alleles of each SNP between pairwise data sets (including the GWAS summary "
      "data, the eQTL summary data and the LD reference data).\n");
  std::vector<int> binc, einc, ginc;
  std::map<std::string, int> bmap;
  std::unordered_map<std::string, int> emap, gmap;
  binc.reserve(ldinfo->_esi_include.size());
  einc.reserve(esdata->_esi_include.size());
  ginc.reserve(gdata->_include.size());

  int comm_count = 0, fail_maf = 0, fail_allele = 0, fail_frq = 0;

  for (int i = 0; i < esdata->_esi_include.size(); i++) {
    int eid = esdata->_esi_include[i];
    std::string rs = esdata->_esi_rs[eid];
    auto iter0 = gdata->_snp_name_map.find(rs);
    auto iter1 = ldinfo->_snp_name_map.find(rs);
    if (iter0 != gdata->_snp_name_map.end() && iter1 != ldinfo->_snp_name_map.end()) {
      comm_count++;
      int gid = iter0->second;
      int bid = iter1->second;
      std::string a1, a2, ga1, ga2, ea1, ea2;
      double efrq, gfrq, bfrq;
      a1 = ldinfo->_esi_allele1[bid];
      a2 = ldinfo->_esi_allele2[bid];
      bfrq = ldinfo->_esi_freq[bid];
      ga1 = gdata->allele_1[gid];
      ga2 = gdata->allele_2[gid];
      gfrq = gdata->freq[gid];
      ea1 = esdata->_esi_allele1[eid];
      ea2 = esdata->_esi_allele2[eid];
      efrq = esdata->_esi_freq[eid];
      if (bfrq > 0 && (bfrq < maf || (1.0 - bfrq) < maf)) {
        fail_maf++;
        continue;
      }
      if (ea1 == a1 && ea2 == a2) {
        if (ea1 == ga1 && ea2 == ga2) {
          if (freq_ck_fail(bfrq, gfrq, efrq, freqthresh)) {
            fail_frq++;
            continue;
          }
          binc.push_back(bid);
          ginc.push_back(gid);
          einc.push_back(eid);
          bmap.emplace(rs, bid);
          emap.emplace(rs, eid);
          gmap.emplace(rs, gid);
        } else if (ea1 == ga2 && ea2 == ga1) {
          if (gfrq > 0) gfrq = 1 - gfrq;
          if (freq_ck_fail(bfrq, gfrq, efrq, freqthresh)) {
            fail_frq++;
            continue;
          }
          binc.push_back(bid);
          ginc.push_back(gid);
          einc.push_back(eid);
          bmap.emplace(rs, bid);
          emap.emplace(rs, eid);
          gmap.emplace(rs, gid);

          gdata->byz[gid] = -1.0 * gdata->byz[gid];
          std::swap(gdata->allele_1[gid], gdata->allele_2[gid]);
          if (gdata->freq[gid] > 0) gdata->freq[gid] = 1 - gdata->freq[gid];
        } else fail_allele++;

      } else if (ea1 == a2 && ea2 == a1) {
        if (ea1 == ga1 && ea2 == ga2) {
          if (bfrq > 0) bfrq = 1 - bfrq;
          if (freq_ck_fail(bfrq, gfrq, efrq, freqthresh)) {
            fail_frq++;
            continue;
          }
          binc.push_back(bid);
          ginc.push_back(gid);
          einc.push_back(eid);
          bmap.emplace(rs, bid);
          emap.emplace(rs, eid);
          gmap.emplace(rs, gid);

          ldinfo->_esi_gd[bid] = -1;
          std::swap(ldinfo->_esi_allele1[bid], ldinfo->_esi_allele2[bid]);
          if (ldinfo->_esi_freq[bid] > 0) ldinfo->_esi_freq[bid] = 1 - ldinfo->_esi_freq[bid];
        } else if (ea1 == ga2 && ea2 == ga1) {
          if (bfrq > 0) bfrq = 1 - bfrq;
          if (gfrq > 0) gfrq = 1 - gfrq;
          if (freq_ck_fail(bfrq, gfrq, efrq, freqthresh)) {
            fail_frq++;
            continue;
          }
          binc.push_back(bid);
          ginc.push_back(gid);
          einc.push_back(eid);
          bmap.emplace(rs, bid);
          emap.emplace(rs, eid);
          gmap.emplace(rs, gid);

          ldinfo->_esi_gd[bid] = -1;
          std::swap(ldinfo->_esi_allele1[bid], ldinfo->_esi_allele2[bid]);
          if (ldinfo->_esi_freq[bid] > 0) ldinfo->_esi_freq[bid] = 1 - ldinfo->_esi_freq[bid];

          gdata->byz[gid] = -1.0 * gdata->byz[gid];
          std::swap(gdata->allele_1[gid], gdata->allele_2[gid]);
          if (gdata->freq[gid] > 0) gdata->freq[gid] = 1 - gdata->freq[gid];
        } else fail_allele++;
      } else fail_allele++;
    }
  }

  gdata->_include.swap(ginc);
  esdata->_esi_include.swap(einc);
  ldinfo->_esi_include.swap(binc);
  gdata->_snp_name_map.swap(gmap);
  esdata->_snp_name_map.swap(emap);
  ldinfo->_snp_name_map.swap(bmap);
  if (maf > 0)
    printf(
        "Total %d SNPs in common, among which %d failed in MAF threshold, %d failed in allele check and %d failed in "
        "frequency check.\n",
        comm_count, fail_maf, fail_allele, fail_frq);
  else
    printf("Total %d SNPs in common, among which %d failed in allele check and %d failed in frequency check.\n",
           comm_count, fail_allele, fail_frq);
  printf("%ld SNPs are finally included.\n", gdata->_include.size());
}

void allele_check(GwasData* gdata, EqtlData* esdata) {
  // get the common SNPs
  std::vector<std::string> slctSNPs;
  std::vector<std::string> cmmnSNPs;
  std::vector<int> gdId;
  std::vector<int> edId;
  cmmnSNPs.clear();
  edId.clear();
  std::string logstr =
      "Checking the consistency of the alleles of each SNP between pairwise data sets (including the GWAS summary data "
      "and the eQTL summary data).\n ";
  std::cout << logstr << std::endl;

  std::vector<std::string> essnp;
  if (esdata->_esi_include.size() < esdata->_snpNum) {
    for (int i = 0; i < esdata->_esi_include.size(); i++) essnp.push_back(esdata->_esi_rs[esdata->_esi_include[i]]);
    string_utils::match_only(essnp, gdata->snpName, gdId);
    if (gdId.empty()) throw std::runtime_error("Error: no SNPs in common.");
    for (int i : gdId) slctSNPs.push_back(gdata->snpName[i]);
  } else {
    string_utils::match_only(esdata->_esi_rs, gdata->snpName, gdId);
    if (gdId.empty()) throw std::runtime_error("Error: no SNPs in common.");
    for (int i : gdId) slctSNPs.push_back(gdata->snpName[i]);
  }

  // alleles check
  string_utils::match(slctSNPs, esdata->_esi_rs, edId);
  cmmnSNPs.clear();
  gdata->_include.clear();
  esdata->_esi_include.clear();

  for (int i = 0; i < edId.size(); i++) {
    std::string ga1, ga2, ea1, ea2;

    ga1 = gdata->allele_1[gdId[i]];
    ga2 = gdata->allele_2[gdId[i]];
    ea1 = esdata->_esi_allele1[edId[i]];
    ea2 = esdata->_esi_allele2[edId[i]];
    // use the allele in eQTL summary data as the reference allele. so we won't get the whole besd into memroy
    if (ea1 == ga1 && ea2 == ga2) {
      gdata->_include.push_back(gdId[i]);
      esdata->_esi_include.push_back(edId[i]);
    } else if (ea1 == ga2 && ea2 == ga1) {
      gdata->_include.push_back(gdId[i]);
      esdata->_esi_include.push_back(edId[i]);

      gdata->byz[gdId[i]] = -gdata->byz[gdId[i]];
      std::string tmpch = gdata->allele_1[gdId[i]];
      gdata->allele_1[gdId[i]] = gdata->allele_2[gdId[i]];
      gdata->allele_2[gdId[i]] = tmpch;
      if (gdata->freq[gdId[i]] > 0) gdata->freq[gdId[i]] = 1 - gdata->freq[gdId[i]];
    }
  }
  printf("%ld SNPs are included after allele check.\n", gdata->_include.size());
}

void allele_check(EqtlData* etrait, EqtlData* esdata) {
  // get the common SNPs
  std::vector<std::string> slctSNPs;
  std::vector<std::string> cmmnSNPs;
  std::vector<int> gdId;
  std::vector<int> edId;
  cmmnSNPs.clear();
  edId.clear();
  std::string logstr =
      "Checking the consistency of the alleles of each SNP between pairwise data sets (including the outcome eQTL "
      "summary data and the exposure eQTL summary data ).\n ";
  std::cout << logstr << std::endl;
  std::vector<std::string> etsnp;
  std::vector<std::string> essnp;
  if (esdata->_esi_include.size() < esdata->_snpNum || etrait->_esi_include.size() < etrait->_snpNum) {
    for (int i = 0; i < esdata->_esi_include.size(); i++) essnp.push_back(esdata->_esi_rs[esdata->_esi_include[i]]);
    for (int i = 0; i < etrait->_esi_include.size(); i++) etsnp.push_back(etrait->_esi_rs[etrait->_esi_include[i]]);
    string_utils::match_only(essnp, etsnp, gdId);
    if (gdId.empty()) throw std::runtime_error("Error: no SNPs in common.");
    for (int i : gdId) slctSNPs.push_back(etsnp[i]);
  } else {
    string_utils::match_only(esdata->_esi_rs, etrait->_esi_rs, gdId);
    if (gdId.empty()) throw std::runtime_error("Error: no SNPs in common.");
    for (int i : gdId) slctSNPs.push_back(etrait->_esi_rs[i]);
  }

  // alleles check
  string_utils::match(slctSNPs, esdata->_esi_rs, edId);
  gdId.clear();
  string_utils::match(slctSNPs, etrait->_esi_rs, gdId);
  cmmnSNPs.clear();
  etrait->_esi_include.clear();
  esdata->_esi_include.clear();

  for (int i = 0; i < edId.size(); i++) {
    std::string ta1, ta2, ea1, ea2;

    ta1 = etrait->_esi_allele1[gdId[i]];
    ta2 = etrait->_esi_allele2[gdId[i]];
    ea1 = esdata->_esi_allele1[edId[i]];
    ea2 = esdata->_esi_allele2[edId[i]];
    // use the allele in eQTL summary data as the reference allele. so we won't get the whole besd into memroy
    if (ea1 == ta1 && ea2 == ta2) {
      etrait->_esi_include.push_back(gdId[i]);
      esdata->_esi_include.push_back(edId[i]);
    } else if (ea1 == ta2 && ea2 == ta1) {
      etrait->_esi_include.push_back(gdId[i]);
      esdata->_esi_include.push_back(edId[i]);
      std::string tmpch = etrait->_esi_allele1[gdId[i]];
      etrait->_esi_allele1[gdId[i]] = etrait->_esi_allele2[gdId[i]];
      etrait->_esi_allele2[gdId[i]] = tmpch;
      if (etrait->_esi_freq[gdId[i]] > 0) etrait->_esi_freq[gdId[i]] = 1 - etrait->_esi_freq[gdId[i]];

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
          if (fabs(etrait->_sexz[j][gdId[i]] + 9) > 1e-6) etrait->_bxz[j][gdId[i]] = -etrait->_bxz[j][gdId[i]];
      }
    }
  }
  printf("%ld SNPs are included after allele check. \n", etrait->_esi_include.size());
}

void allele_check(BedData* bdata, EqtlData* etrait, EqtlData* esdata) {
  // get the common SNPs
  std::vector<std::string> slctSNPs;
  std::vector<std::string> b_snp_name;
  std::vector<std::string> cmmnSNPs;
  std::vector<int> bdId;
  std::vector<int> gdId;
  std::vector<int> edId;
  cmmnSNPs.clear();
  edId.clear();
  std::string logstr =
      "Checking the consistency of the alleles of each SNP between pairwise data sets (including the GWAS summary "
      "data, the eQTL summary data and the LD reference data).\n";
  std::cout << logstr << std::endl;

  std::vector<std::string> bsnp(bdata->_include.size());
  std::vector<std::string> etsnp(etrait->_esi_include.size());
  std::vector<std::string> essnp(esdata->_esi_include.size());
  if (bdata->_include.size() < bdata->_snp_num || esdata->_esi_include.size() < esdata->_snpNum ||
      etrait->_esi_include.size() < etrait->_snpNum) {
    for (int i = 0; i < bdata->_include.size(); i++) bsnp[i] = bdata->_snp_name[bdata->_include[i]];
    for (int i = 0; i < etrait->_esi_include.size(); i++) etsnp[i] = etrait->_esi_rs[etrait->_esi_include[i]];
    for (int i = 0; i < esdata->_esi_include.size(); i++) essnp[i] = esdata->_esi_rs[esdata->_esi_include[i]];
    match_only(bsnp, etsnp, edId);
    if (edId.empty()) throw std::runtime_error("Error: no common SNPs between PLink data and eTrait data.");
    cmmnSNPs.resize(edId.size());
    for (int i = 0; i < edId.size(); i++) cmmnSNPs[i] = etsnp[edId[i]];
    match_only(cmmnSNPs, essnp, edId);
    if (edId.empty()) throw std::runtime_error("Error: no common SNPs found.");
    for (int& i : edId) i = esdata->_esi_include[i];
    slctSNPs.resize(edId.size());
    for (int i = 0; i < edId.size(); i++) slctSNPs[i] = esdata->_esi_rs[edId[i]];
  } else {
    match_only(bdata->_snp_name, etrait->_esi_rs, edId);
    if (edId.empty()) throw std::runtime_error("Error: no common SNPs between PLink data and GWAS data.");
    cmmnSNPs.resize(edId.size());
    for (int i = 0; i < edId.size(); i++) cmmnSNPs[i] = etrait->_esi_rs[edId[i]];
    edId.clear();
    match_only(cmmnSNPs, esdata->_esi_rs, edId);
    if (edId.empty()) throw std::runtime_error("Error: no common SNPs found.");
    slctSNPs.resize(edId.size());
    for (int i = 0; i < edId.size(); i++) slctSNPs[i] = esdata->_esi_rs[edId[i]];
  }

  // slctSNPs is in the order as bdata. so bdId is in increase order. edId and gdId may not.

  // alleles check
  match(slctSNPs, bdata->_snp_name, bdId);
  match(slctSNPs, etrait->_esi_rs, gdId);
  cmmnSNPs.clear();
  bdata->_include.clear();
  etrait->_esi_include.clear();
  esdata->_esi_include.clear();
  double disp = 0;
  for (int i = 0; i < edId.size(); i++) {
    progress(i, disp, static_cast<int>(edId.size()));

    std::string a1, a2, ta1, ta2, ea1, ea2;
    a1 = bdata->_allele1[bdId[i]];
    a2 = bdata->_allele2[bdId[i]];
    ta1 = etrait->_esi_allele1[gdId[i]];
    ta2 = etrait->_esi_allele2[gdId[i]];
    ea1 = esdata->_esi_allele1[edId[i]];
    ea2 = esdata->_esi_allele2[edId[i]];

    // use the allele in eQTL summary data "esdata" as the reference allele. so we won't get the whole besd into memroy
    if (ea1 == a1 && ea2 == a2) {
      if (ea1 == ta1 && ea2 == ta2) {
        bdata->_include.push_back(bdId[i]);
        etrait->_esi_include.push_back(gdId[i]);
        esdata->_esi_include.push_back(edId[i]);
      } else if (ea1 == ta2 && ea2 == ta1) {
        bdata->_include.push_back(bdId[i]);
        etrait->_esi_include.push_back(gdId[i]);
        esdata->_esi_include.push_back(edId[i]);

        std::string tmpch = etrait->_esi_allele1[gdId[i]];
        etrait->_esi_allele1[gdId[i]] = etrait->_esi_allele2[gdId[i]];
        etrait->_esi_allele2[gdId[i]] = tmpch;
        if (etrait->_esi_freq[gdId[i]] > 0) etrait->_esi_freq[gdId[i]] = 1 - etrait->_esi_freq[gdId[i]];

        if (etrait->_val.size() > 0) {
          int count = 0;
          for (int j = 0; j < etrait->_rowid.size(); j++) {
            if (etrait->_rowid[j] == gdId[i]) {
              count++;
              if (count & 1) etrait->_val[j] = -1 * etrait->_val[j];
            }
          }

        } else {
          int gid = gdId[i];
          for (int j = 0; j < etrait->_include.size(); j++)
            if (fabs(etrait->_sexz[j][gid] + 9) > 1e-6) etrait->_bxz[j][gid] = -1 * etrait->_bxz[j][gid];
        }
      }
    } else if (ea1 == a2 && ea2 == a1) {
      if (ea1 == ta1 && ea2 == ta2) {
        bdata->_include.push_back(bdId[i]);
        etrait->_esi_include.push_back(gdId[i]);
        esdata->_esi_include.push_back(edId[i]);

        std::string tmpch = bdata->_ref_A[bdId[i]];
        bdata->_ref_A[bdId[i]] = bdata->_other_A[bdId[i]];
        bdata->_other_A[bdId[i]] = tmpch;

      } else if (ea1 == ta2 && ea2 == ta1) {
        bdata->_include.push_back(bdId[i]);
        etrait->_esi_include.push_back(gdId[i]);
        esdata->_esi_include.push_back(edId[i]);

        std::string tmpch = etrait->_esi_allele1[gdId[i]];
        etrait->_esi_allele1[gdId[i]] = etrait->_esi_allele2[gdId[i]];
        etrait->_esi_allele2[gdId[i]] = tmpch;
        if (etrait->_esi_freq[gdId[i]] > 0) etrait->_esi_freq[gdId[i]] = 1 - etrait->_esi_freq[gdId[i]];
        if (etrait->_val.size() > 0) {
          int count = 0;
          for (int j = 0; j < etrait->_rowid.size(); j++) {
            if (etrait->_rowid[j] == gdId[i]) {
              count++;
              if (count & 1) etrait->_val[j] = -etrait->_val[j];
            }
          }

        } else {
          int gid = gdId[i];
          for (int j = 0; j < etrait->_include.size(); j++)
            if (fabs(etrait->_sexz[j][gid] + 9) > 1e-6) etrait->_bxz[j][gid] = -1 * etrait->_bxz[j][gid];
        }
        tmpch = bdata->_ref_A[bdId[i]];
        bdata->_ref_A[bdId[i]] = bdata->_other_A[bdId[i]];
        bdata->_other_A[bdId[i]] = tmpch;
      }
    }
  }

  logstr = atos(bdata->_include.size()) + " SNPs are included after allele check. ";
  std::cout << logstr << std::endl;

  // only update _snp_name_map which would be used in read bed file.
  std::unordered_map<std::string, int> id_map_buf(bdata->_snp_name_map);
  for (int i = 0; i < bdata->_include.size(); i++) id_map_buf.erase(bdata->_snp_name[bdata->_include[i]]);
  for (const auto& [snp, _] : id_map_buf) bdata->_snp_name_map.erase(snp);
}

void update_gwas(GwasData* gdata) {
  bool hasBP = false;
  if (gdata->snpBp.size() > 0) hasBP = true;
  std::vector<int> snpBp;
  if (hasBP) snpBp.resize(gdata->_include.size());
  std::vector<std::string> snpName(gdata->_include.size());
  std::vector<std::string> allele_1(gdata->_include.size());
  std::vector<std::string> allele_2(gdata->_include.size());
  std::vector<double> freq(gdata->_include.size());
  std::vector<double> byz(gdata->_include.size());
  std::vector<double> seyz(gdata->_include.size());
  std::vector<double> pvalue(gdata->_include.size());
  std::vector<std::uint32_t> splSize(gdata->_include.size());

  gdata->snpNum = gdata->_include.size();
  for (int i = 0; i < gdata->_include.size(); i++) {
    snpName[i] = gdata->snpName[gdata->_include[i]];
    allele_1[i] = gdata->allele_1[gdata->_include[i]];
    allele_2[i] = gdata->allele_2[gdata->_include[i]];
    freq[i] = gdata->freq[gdata->_include[i]];
    byz[i] = gdata->byz[gdata->_include[i]];
    seyz[i] = gdata->seyz[gdata->_include[i]];
    pvalue[i] = gdata->pvalue[gdata->_include[i]];
    if (!gdata->splSize.empty()) splSize[i] = gdata->splSize[gdata->_include[i]];
    if (hasBP) snpBp[i] = gdata->snpBp[gdata->_include[i]];
  }

  gdata->allele_1.clear();
  gdata->allele_2.clear();
  gdata->freq.clear();
  gdata->byz.clear();
  gdata->seyz.clear();
  gdata->pvalue.clear();
  gdata->splSize.clear();

  gdata->snpName.swap(snpName);
  gdata->allele_1.swap(allele_1);
  gdata->allele_2.swap(allele_2);
  gdata->freq.swap(freq);
  gdata->byz.swap(byz);
  gdata->seyz.swap(seyz);
  gdata->pvalue.swap(pvalue);
  gdata->splSize.swap(splSize);

  if (hasBP) gdata->snpBp = snpBp;
  gdata->_snp_name_map.clear();
  for (int i = 0; i < gdata->snpNum; i++) {
    gdata->_include[i] = i;
    gdata->_snp_name_map.emplace(gdata->snpName[i], i);
  }
}


void update_geIndx(BedData* bdata, GwasData* gdata, EqtlData* esdata) {
  std::vector<int> tmpIdx1;
  std::vector<int> tmpIdx2;
  for (int i : bdata->_include) {
    tmpIdx1.push_back(gdata->_include[i]);
    tmpIdx2.push_back(esdata->_esi_include[i]);
  }
  gdata->_include.clear();
  esdata->_esi_include.clear();
  gdata->_include = tmpIdx1;
  esdata->_esi_include = tmpIdx2;
}
double freq_check(BedData* bdata, GwasData* gdata, EqtlData* esdata, double& freqthresh, double& percenthresh) {
  printf(
      "Checking the consistency of allele frequency of each SNP between pairwise data sets (including the GWAS summary "
      "data, the eQTL summary data and the LD reference data).\n");
  bool success = true;
  long failcount = 0, snpnum = bdata->_include.size();
  std::vector<int> pasbid, pasgid, paseid;
  std::string fname = std::string(outFileName) + ".snp_failed_freq_ck.list";
  FILE* tmpfile = fopen(fname.c_str(), "w");
  if (!(tmpfile)) {
    printf("Error: Failed to open file %s.\n", fname.c_str());
    exit(EXIT_FAILURE);
  }
  std::string tmpstr = "SNP\tAllele\tReferencePanel\tGWAS\teQTL\n";
  fputs(tmpstr.c_str(), tmpfile);
  for (int i = 0; i < bdata->_include.size(); i++) {
    double bfreq = bdata->_mu[bdata->_include[i]] / 2;
    double gfreq = gdata->freq[gdata->_include[i]];
    double efreq = esdata->_esi_freq[esdata->_esi_include[i]];
    if (gfreq < 0 && efreq > 0) {
      if (fabs(bfreq - efreq) > freqthresh) {
        failcount++;
        tmpstr = esdata->_esi_rs[esdata->_esi_include[i]] + '\t' + esdata->_esi_allele1[esdata->_esi_include[i]] +
                 '\t' + atos(bfreq) + '\t' + atos(gfreq) + '\t' + atos(efreq) + '\n';
        fputs(tmpstr.c_str(), tmpfile);
      } else {
        pasbid.push_back(bdata->_include[i]);
        pasgid.push_back(gdata->_include[i]);
        paseid.push_back(esdata->_esi_include[i]);
      }
    } else if (gfreq > 0 && efreq < 0) {
      if (fabs(bfreq - gfreq) > freqthresh) {
        failcount++;
        tmpstr = esdata->_esi_rs[esdata->_esi_include[i]] + '\t' + esdata->_esi_allele1[esdata->_esi_include[i]] +
                 '\t' + atos(bfreq) + '\t' + atos(gfreq) + '\t' + atos(efreq) + '\n';
        fputs(tmpstr.c_str(), tmpfile);
      } else {
        pasbid.push_back(bdata->_include[i]);
        pasgid.push_back(gdata->_include[i]);
        paseid.push_back(esdata->_esi_include[i]);
      }
    } else if (gfreq > 0 && efreq > 0) {
      if (fabs(bfreq - gfreq) > freqthresh || fabs(bfreq - efreq) > freqthresh || fabs(gfreq - efreq) > freqthresh) {
        failcount++;
        tmpstr = esdata->_esi_rs[esdata->_esi_include[i]] + '\t' + esdata->_esi_allele1[esdata->_esi_include[i]] +
                 '\t' + atos(bfreq) + '\t' + atos(gfreq) + '\t' + atos(efreq) + '\n';
        fputs(tmpstr.c_str(), tmpfile);
      } else {
        pasbid.push_back(bdata->_include[i]);
        pasgid.push_back(gdata->_include[i]);
        paseid.push_back(esdata->_esi_include[i]);
      }
    } else {
      pasbid.push_back(bdata->_include[i]);
      pasgid.push_back(gdata->_include[i]);
      paseid.push_back(esdata->_esi_include[i]);
    }
  }
  if (paseid.size() == 0) {
    printf(
        "Error: No SNP passed Allele Frequency check. please check the frequecny colomn in your GWAS summmay data and "
        "your .esi file.\n");
    exit(EXIT_FAILURE);
  }
  bdata->_include = pasbid;
  gdata->_include = pasgid;
  esdata->_esi_include = paseid;

  double prop = 1.0 * failcount / snpnum;
  if (prop > percenthresh) {
    success = false;
    printf(
        "%ld SNPs (%0.2f%% > %0.2f%%) with allele frequency differences > %0.2f between any pair of the data sets are "
        "excluded from the analysis.\n",
        failcount, 100.0 * failcount / snpnum, 100 * percenthresh, freqthresh);
  } else
    printf(
        "%ld SNPs (%0.2f%% <= %0.2f%%) with allele frequency differences > %0.2f between any pair of the data "
        "sets are excluded from the analysis.\n",
        failcount, 100.0 * failcount / snpnum, 100 * percenthresh, freqthresh);

  fclose(tmpfile);
  return prop;
}
double freq_check(GwasData* gdata, EqtlData* esdata, double& freqthresh, double& percenthresh) {
  printf(
      "Checking the consistency of allele frequency of each SNP between pairwise data sets (including the GWAS summary "
      "data and the eQTL summary data).\n");
  bool success = true;
  long failcount = 0, snpnum = esdata->_esi_include.size();
  std::vector<int> pasgid, paseid;
  std::string fname = std::string(outFileName) + ".snp_failed_freq_ck.list";
  FILE* tmpfile = fopen(fname.c_str(), "w");
  if (!(tmpfile)) {
    printf("Error: Failed to open file %s.\n", fname.c_str());
    exit(EXIT_FAILURE);
  }
  std::string tmpstr = "SNP\tAllele\tGWAS\teQTL\n";
  fputs(tmpstr.c_str(), tmpfile);
  for (int i = 0; i < esdata->_esi_include.size(); i++) {
    double gfreq = gdata->freq[gdata->_include[i]];
    double efreq = esdata->_esi_freq[esdata->_esi_include[i]];
    if (gfreq > 0 && efreq > 0) {
      if (fabs(gfreq - efreq) > freqthresh) {
        failcount++;
        tmpstr = esdata->_esi_rs[esdata->_esi_include[i]] + '\t' + esdata->_esi_allele1[esdata->_esi_include[i]] +
                 '\t' + atos(gfreq) + '\t' + atos(efreq) + '\n';
        fputs(tmpstr.c_str(), tmpfile);
      } else {
        pasgid.push_back(gdata->_include[i]);
        paseid.push_back(esdata->_esi_include[i]);
      }
    } else {
      pasgid.push_back(gdata->_include[i]);
      paseid.push_back(esdata->_esi_include[i]);
    }
  }
  if (paseid.size() == 0) {
    printf(
        "Error: No SNP passed Allele Frequency check. please check the frequecny colomn in your GWAS summmay data and "
        "your .esi file.\n");
    exit(EXIT_FAILURE);
  }
  gdata->_include = pasgid;
  esdata->_esi_include = paseid;
  double prop = 1.0 * failcount / snpnum;
  if (prop > percenthresh) {
    success = false;
    printf(
        "%ld SNPs (%0.2f%% > %0.2f%%) with allele frequency differences > %0.2f between any pair of the data sets "
        "are excluded from the analysis.\n",
        failcount, 100.0 * failcount / snpnum, 100 * percenthresh, freqthresh);
  } else
    printf(
        "%ld SNPs (%0.2f%% <= %0.2f%%) with allele frequency differences > %0.2f between any pair of the data "
        "sets are excluded from the analysis.\n",
        failcount, 100.0 * failcount / snpnum, 100 * percenthresh, freqthresh);

  fclose(tmpfile);
  return prop;
}
double freq_check(BedData* bdata, EqtlData* etrait, EqtlData* esdata, double& freqthresh, double& percenthresh) {
  printf(
      "Checking the consistency of allele frequency of each SNP between pairwise data sets (including the outcome eQTL "
      "summary data, the exposure eQTL summary data and the LD reference data).\n");
  bool success = true;
  long failcount = 0, snpnum = bdata->_include.size();
  std::vector<int> pasbid, pasgid, paseid;
  std::string fname = std::string(outFileName) + ".snp_failed_freq_ck.list";
  FILE* tmpfile = fopen(fname.c_str(), "w");
  if (!(tmpfile)) {
    printf("Error: Failed to open file %s.\n", fname.c_str());
    exit(EXIT_FAILURE);
  }
  std::string tmpstr = "SNP\tAllele\tReferencePanel\tGWAS\teQTL\n";
  fputs(tmpstr.c_str(), tmpfile);
  for (int i = 0; i < bdata->_include.size(); i++) {
    double bfreq = bdata->_mu[bdata->_include[i]] / 2;
    double gfreq = etrait->_esi_freq[etrait->_esi_include[i]];
    double efreq = esdata->_esi_freq[esdata->_esi_include[i]];
    if (gfreq < 0 && efreq > 0) {
      if (fabs(bfreq - efreq) > freqthresh) {
        failcount++;
        tmpstr = esdata->_esi_rs[esdata->_esi_include[i]] + '\t' + esdata->_esi_allele1[esdata->_esi_include[i]] +
                 '\t' + atos(bfreq) + '\t' + atos(gfreq) + '\t' + atos(efreq) + '\n';
        fputs(tmpstr.c_str(), tmpfile);
      } else {
        pasbid.push_back(bdata->_include[i]);
        pasgid.push_back(etrait->_esi_include[i]);
        paseid.push_back(esdata->_esi_include[i]);
      }
    } else if (gfreq > 0 && efreq < 0) {
      if (fabs(bfreq - gfreq) > freqthresh) {
        failcount++;
        tmpstr = esdata->_esi_rs[esdata->_esi_include[i]] + '\t' + esdata->_esi_allele1[esdata->_esi_include[i]] +
                 '\t' + atos(bfreq) + '\t' + atos(gfreq) + '\t' + atos(efreq) + '\n';
        fputs(tmpstr.c_str(), tmpfile);
      } else {
        pasbid.push_back(bdata->_include[i]);
        pasgid.push_back(etrait->_esi_include[i]);
        paseid.push_back(esdata->_esi_include[i]);
      }
    } else if (gfreq > 0 && efreq > 0) {
      if (fabs(bfreq - gfreq) > freqthresh || fabs(bfreq - efreq) > freqthresh || fabs(gfreq - efreq) > freqthresh) {
        failcount++;
        tmpstr = esdata->_esi_rs[esdata->_esi_include[i]] + '\t' + esdata->_esi_allele1[esdata->_esi_include[i]] +
                 '\t' + atos(bfreq) + '\t' + atos(gfreq) + '\t' + atos(efreq) + '\n';
        fputs(tmpstr.c_str(), tmpfile);
      } else {
        pasbid.push_back(bdata->_include[i]);
        pasgid.push_back(etrait->_esi_include[i]);
        paseid.push_back(esdata->_esi_include[i]);
      }
    } else {
      pasbid.push_back(bdata->_include[i]);
      pasgid.push_back(etrait->_esi_include[i]);
      paseid.push_back(esdata->_esi_include[i]);
    }
  }
  if (paseid.size() == 0) {
    printf(
        "Error: No SNP passed Allele Frequency check. please check the frequecny colomn in your GWAS summmay data and "
        "your .esi file.\n");
    exit(EXIT_FAILURE);
  }
  bdata->_include = pasbid;
  etrait->_esi_include = pasgid;
  esdata->_esi_include = paseid;
  double prop = 1.0 * failcount / snpnum;
  if (prop > percenthresh) {
    success = false;
    printf(
        "%ld SNPs (%0.2f%% > %0.2f%%) with allele frequency differences > %0.2f between any pair of the data sets "
        "are excluded from the analysis.\n",
        failcount, 100.0 * failcount / snpnum, 100 * percenthresh, freqthresh);
  } else
    printf(
        "%ld SNPs (%0.2f%% <= %0.2f%%) with allele frequency differences > %0.2f between any pair of the data "
        "sets are excluded from the analysis.\n",
        failcount, 100.0 * failcount / snpnum, 100 * percenthresh, freqthresh);

  fclose(tmpfile);
  return prop;
}
double freq_check(EqtlData* etrait, EqtlData* esdata, double& freqthresh, double& percenthresh) {
  printf(
      "Checking the consistency of allele frequency of each SNP between pairwise data sets (including the outcome eQTL "
      "summary data and the exposure eQTL summary data).\n");
  bool success = true;
  long failcount = 0, snpnum = esdata->_esi_include.size();
  std::vector<int> pasbid, pasgid, paseid;
  std::string fname = std::string(outFileName) + ".snp_failed_freq_ck.list";
  FILE* tmpfile = fopen(fname.c_str(), "w");
  if (!(tmpfile)) {
    printf("Error: Failed to open file %s.\n", fname.c_str());
    exit(EXIT_FAILURE);
  }
  std::string tmpstr = "SNP\tAllele\tOutcome\tExposure\n";
  fputs(tmpstr.c_str(), tmpfile);
  for (int i = 0; i < esdata->_esi_include.size(); i++) {
    double gfreq = etrait->_esi_freq[etrait->_esi_include[i]];
    double efreq = esdata->_esi_freq[esdata->_esi_include[i]];
    if (gfreq > 0 && efreq > 0) {
      if (fabs(gfreq - efreq) > freqthresh) {
        failcount++;
        tmpstr = esdata->_esi_rs[esdata->_esi_include[i]] + '\t' + esdata->_esi_allele1[esdata->_esi_include[i]] +
                 '\t' + atos(gfreq) + '\t' + atos(efreq) + '\n';
        fputs(tmpstr.c_str(), tmpfile);
      } else {
        pasgid.push_back(etrait->_esi_include[i]);
        paseid.push_back(esdata->_esi_include[i]);
      }
    } else {
      pasgid.push_back(etrait->_esi_include[i]);
      paseid.push_back(esdata->_esi_include[i]);
    }
  }
  if (paseid.size() == 0) {
    printf(
        "Error: No SNP passed Allele Frequency check. please check the frequecny colomn in your GWAS summmay data and "
        "your .esi file.\n");
    exit(EXIT_FAILURE);
  }
  etrait->_esi_include = pasgid;
  esdata->_esi_include = paseid;
  double prop = 1.0 * failcount / snpnum;
  if (prop > percenthresh) {
    success = false;
    printf(
        "%ld SNPs (%0.2f%% > %0.2f%%) with allele frequency differences > %0.2f between any pair of the data sets "
        "are excluded from the analysis.\n",
        failcount, 100.0 * failcount / snpnum, 100 * percenthresh, freqthresh);
  } else
    printf(
        "%ld SNPs (%0.2f%% <= %0.2f%%) with allele frequency differences > %0.2f between any pair of the data "
        "sets are excluded from the analysis.\n",
        failcount, 100.0 * failcount / snpnum, 100 * percenthresh, freqthresh);

  fclose(tmpfile);
  return prop;
}
void update_geIndx(BedData* bdata, EqtlData* etrait, EqtlData* esdata) {
  std::vector<int> tmpIdx1;
  std::vector<int> tmpIdx2;
  for (int i : bdata->_include) {
    tmpIdx1.push_back(etrait->_esi_include[i]);
    tmpIdx2.push_back(esdata->_esi_include[i]);
  }
  etrait->_esi_include.clear();
  esdata->_esi_include.clear();
  etrait->_esi_include = tmpIdx1;
  esdata->_esi_include = tmpIdx2;
}

void read_smas_list(std::vector<std::string>& smasNames, const std::string& eqtlsmaslstName) {
  std::ifstream smas(eqtlsmaslstName.c_str());
  if (!smas) throw std::runtime_error("Error: can not open the file [" + eqtlsmaslstName + "] to read.");
  std::cout << "Reading eQTL summary file names from [" + eqtlsmaslstName + "]." << std::endl;
  char buf[MAX_LINE_SIZE];
  std::map<std::string, int> probe_map;
  long mapsize = 0;
  while (smas.getline(buf, MAX_LINE_SIZE)) {
    if (buf[0] != '\0') {
      std::vector<std::string> vs_buf;
      int col_num = split_string(buf, vs_buf, ", \t\n");
      if (col_num == 0) {
        printf("Blank row found and skipped!\n");
        continue;
      } else if (col_num > 1) {
        printf("Column number is not correct with this row\n %s\n", buf);
      } else {
        probe_map.insert(std::pair<std::string, int>(vs_buf[0], mapsize));
        if (mapsize < probe_map.size()) {
          smasNames.push_back(vs_buf[0]);
          mapsize = probe_map.size();
        } else {
          printf("WARNING: duplicate summary file name %s found and skipped.\n", vs_buf[0].c_str());
        }
      }
    }
  }
  std::cout << smasNames.size() << " eQTL summary file names are included from [" + eqtlsmaslstName + "]." << std::endl;
  smas.close();
}


void esi_man(EqtlData* eqtlinfo, char* snplstName, int chr, int snpchr, char* snprs, char* fromsnprs, char* tosnprs,
             int snpWind, int fromsnpkb, int tosnpkb, bool snpwindFlag, bool cis_flag, int cis_itvl,
             const char* prbname) {
  std::string logstr;
  int flags4snp = 0;
  if (snplstName != nullptr) flags4snp++;
  if (snprs != nullptr) flags4snp++;
  if (fromsnprs != nullptr) flags4snp++;
  if (fromsnpkb >= 0) flags4snp++;
  if (flags4snp > 1) {
    logstr =
        "WARNING: Flags for SNPs in this section are mutual exclusive. The priority order (from high to low) is: "
        "--extract-snp, --snp-wind, --snp, --from(to)--snp, --from(to)-snp-kb.\n";
    fputs(logstr.c_str(), stdout);
  }
  if (snpchr != 0) {
    extract_eqtl_by_chr(eqtlinfo, snpchr);
  } else if (chr != 0) {
    extract_eqtl_by_chr(eqtlinfo, chr);
  }

  if (prbname != nullptr && cis_flag) {
    extract_eqtl_snp(eqtlinfo, prbname, cis_itvl, "probe");  // extract cis eQTLs
  } else if (snplstName != nullptr) extract_eqtl_snp(eqtlinfo, snplstName);
  else if (snpwindFlag) {
    if (snprs == nullptr) {
      logstr = "ERROR: please specify the SNP name by --snp when using --snp-wind.\n";
      fputs(logstr.c_str(), stdout);
      exit(1);
    }
    extract_eqtl_snp(eqtlinfo, snprs, snpWind, "SNP");
  } else if (snprs != nullptr) {
    extract_eqtl_single_snp(eqtlinfo, snprs);
  } else if (fromsnprs != nullptr) {
    if (tosnprs == nullptr) {
      logstr = "ERROR: please specify the SNP name by --to-snp.\n";
      fputs(logstr.c_str(), stdout);
      exit(1);
    }
    extract_eqtl_snp(eqtlinfo, fromsnprs, tosnprs);
  } else if (fromsnpkb >= 0) {
    if (fromsnpkb >= 0 && chr == 0 && snpchr == 0) {
      logstr = "ERROR: please specify the chromosome by --snp-chr or --chr.\n";
      fputs(logstr.c_str(), stdout);
      exit(1);
    }

    if (tosnpkb < 0) {
      logstr = "ERROR: SNP BP can't be negative.\n";
      fputs(logstr.c_str(), stdout);
      exit(1);
    }
    if (snpchr != 0) extract_eqtl_snp(eqtlinfo, snpchr, fromsnpkb, tosnpkb);
    else if (chr != 0) extract_eqtl_snp(eqtlinfo, chr, fromsnpkb, tosnpkb);
  }
}

void epi_man(EqtlData* eqtlinfo, char* problstName, char* genelistName, int chr, int prbchr, const char* prbname,
             char* fromprbname, char* toprbname, int prbWind, int fromprbkb, int toprbkb, bool prbwindFlag,
             char* genename) {
  std::string logstr;
  int flags4prb = 0;
  if (problstName != nullptr) flags4prb++;
  if (prbname != nullptr) flags4prb++;
  if (fromprbname != nullptr) flags4prb++;
  if (fromprbkb >= 0) flags4prb++;
  if (genename != nullptr) flags4prb++;
  if (flags4prb > 1) {
    logstr =
        "WARNING: Flags for probes in this section are mutual exclusive. \
                The priority order (from high to low) is: --extract-probe, \
                --gene-list, --probe-wind, --probe, --from(to)--probe, --from(to)-probe-kb, --gene.\n";
    fputs(logstr.c_str(), stdout);
  }

  if (prbchr != 0) {
    extract_epi_by_chr(eqtlinfo, prbchr);
  } else if (chr != 0) {
    extract_epi_by_chr(eqtlinfo, chr);
  }

  if (problstName != nullptr || genelistName != nullptr) {
    if (problstName != nullptr) extract_prob(eqtlinfo, problstName);
    if (genelistName != nullptr) extract_prob_by_gene(eqtlinfo, genelistName);
  } else if (prbwindFlag) {
    if (prbname == nullptr) {
      logstr = "ERROR: Please identify the probe name by --probe when using --probe-wind.\n";
      fputs(logstr.c_str(), stdout);
      exit(1);
    }
    extract_prob(eqtlinfo, prbname, prbWind);
  } else if (prbname != nullptr) {
    extract_eqtl_single_probe(eqtlinfo, prbname);
  } else if (fromprbname != nullptr) {
    if (toprbname == nullptr) {
      logstr = "ERROR: Please identify the probe name by --to-probe.\n";
      fputs(logstr.c_str(), stdout);
      exit(1);
    }
    extract_eqtl_prob(eqtlinfo, fromprbname, toprbname);
  } else if (fromprbkb >= 0) {
    if (fromprbkb >= 0 && chr == 0 && prbchr == 0) {
      logstr = "ERROR: Please identify the chromosome by --probe-chr or --chr.\n";
      fputs(logstr.c_str(), stdout);
      exit(1);
    }
    if (toprbkb < 0) {
      logstr = "ERROR: probe BP can't be negative.\n";
      fputs(logstr.c_str(), stdout);
      exit(1);
    }
    if (prbchr != 0) extract_eqtl_prob(eqtlinfo, prbchr, fromprbkb, toprbkb);
    else extract_eqtl_prob(eqtlinfo, chr, fromprbkb, toprbkb);
  } else if (genename != nullptr) {
    extract_prob_by_single_gene(eqtlinfo, genename);
  }
}


}  // namespace smr
