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

#include "data/summary/qc_filter.hpp"

#include "data/genotype/bed_file.hpp"
#include "data/genotype/ld_matrix.hpp"
#include "data/summary/epi_esi_reader.hpp"
#include "data/summary/gwas_reader.hpp"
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
  gdata->snp_name_.clear();
  gdata->allele_1_.clear();
  gdata->allele_2_.clear();
  gdata->freq_.clear();
  gdata->byz_.clear();
  gdata->seyz_.clear();
  gdata->pvalue_.clear();
  gdata->spl_size_.clear();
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
  for (int i = 0; i < eqtlinfo->include_.size(); i++)
    raw_problist.push_back(eqtlinfo->epi_prb_id_[eqtlinfo->include_[i]]);
  std::vector<std::string> common_probes;
  set_intersect(prblist, raw_problist, common_probes);
  eqtlinfo->include_.clear();
  string_utils::match_only(common_probes, eqtlinfo->epi_prb_id_, eqtlinfo->include_);
  std::stable_sort(eqtlinfo->include_.begin(), eqtlinfo->include_.end());
  std::cout << eqtlinfo->include_.size() << " probes are extracted from [" + snpprblistfile + "]." << std::endl;
}

void extract_eqtl_by_chr(EqtlData* eqtlinfo, int snpchr) {
  for (auto it = eqtlinfo->esi_include_.begin(); it != eqtlinfo->esi_include_.end();) {
    if (eqtlinfo->esi_chr_[*it] != snpchr) {
      it = eqtlinfo->esi_include_.erase(it);
    } else {
      ++it;
    }
  }

  size_t esi_size = eqtlinfo->esi_include_.size();
  fmt::println("{} SNPs are extracted from chromosome [{}].", esi_size, snpchr);
}

void extract_epi_by_chr(EqtlData* eqtlinfo, int prbchr) {
  for (auto it = eqtlinfo->include_.begin(); it != eqtlinfo->include_.end();) {
    if (eqtlinfo->epi_chr_[*it] != prbchr) {
      it = eqtlinfo->include_.erase(it);
    } else {
      ++it;
    }
  }

  size_t epi_size = eqtlinfo->include_.size();
  fmt::println("{} probes are extracted from chromosome [{}].", epi_size, prbchr);
}

void extract_eqtl_snp(EqtlData* eqtlinfo, const std::string& snplstName) {
  std::vector<std::string> snplist;
  std::string msg = "SNPs";
  read_msg_list(snplstName, snplist, msg);
  if (eqtlinfo->esi_include_.size() == eqtlinfo->snp_num_) {
    eqtlinfo->esi_include_.clear();
    string_utils::match_only(snplist, eqtlinfo->esi_rs_, eqtlinfo->esi_include_);
    std::stable_sort(eqtlinfo->esi_include_.begin(), eqtlinfo->esi_include_.end());
  } else {
    std::vector<int> icld_step1;
    string_utils::match_only(snplist, eqtlinfo->esi_rs_, icld_step1);

    std::vector<int> common_probes;
    set_intersect(icld_step1, eqtlinfo->esi_include_, common_probes);
    eqtlinfo->esi_include_.clear();
    eqtlinfo->esi_include_ = common_probes;
    std::stable_sort(eqtlinfo->esi_include_.begin(), eqtlinfo->esi_include_.end());
  }

  std::cout << eqtlinfo->esi_include_.size() << " SNPs are extracted from [" + snplstName + "]." << std::endl;
}

void extract_eqtl_snp(EqtlData* eqtlinfo, const std::string& snporprb, int Wind, const std::string& msg) {
  std::string logstr;

  int bp = -9;
  int chr = -9;
  if (msg == "SNP") {
    const auto snp_it = eqtlinfo->snp_name_map_.find(snporprb);
    if (snp_it == eqtlinfo->snp_name_map_.end()) {
      logstr = "ERROR: Can't find the SNP " + snporprb + ". Please check.\n";
      fputs(logstr.c_str(), stdout);
      exit(1);
    }
    const int idx = snp_it->second;
    bp = eqtlinfo->esi_bp_[idx];
    chr = eqtlinfo->esi_chr_[idx];
  } else if (msg == "probe") {
    long idx = -9;
    const auto probe_it = eqtlinfo->probe_name_map_.find(snporprb);
    if (probe_it != eqtlinfo->probe_name_map_.end() &&
        std::binary_search(eqtlinfo->include_.begin(), eqtlinfo->include_.end(), probe_it->second)) {
      idx = probe_it->second;
    } else {
      for (int i = 0; i < eqtlinfo->include_.size(); i++) {
        if (eqtlinfo->epi_prb_id_[eqtlinfo->include_[i]] == snporprb) idx = eqtlinfo->include_[i];
      }
    }
    if (idx == -9) {
      logstr = "ERROR: Can't find the probe " + snporprb + ". Please check.\n";
      fputs(logstr.c_str(), stdout);
      exit(1);
    }
    bp = eqtlinfo->epi_bp_[idx];
    chr = eqtlinfo->epi_chr_[idx];
  }

  int upbound = bp + Wind * 1000;
  int tmpint = bp - Wind * 1000;
  int lowbound = tmpint > 0 ? tmpint : 0;
  std::vector<int> newIcld;
  for (int i = 0; i < eqtlinfo->esi_include_.size(); i++) {
    tmpint = eqtlinfo->esi_include_[i];
    if (eqtlinfo->esi_chr_[tmpint] == chr && eqtlinfo->esi_bp_[tmpint] >= lowbound &&
        eqtlinfo->esi_bp_[tmpint] <= upbound)
      newIcld.push_back(tmpint);
  }
  eqtlinfo->esi_include_.clear();
  eqtlinfo->esi_include_ = newIcld;
  std::cout << eqtlinfo->esi_include_.size()
            << " SNPs are extracted from the region: " + atos(Wind) + " Kb around [" + snporprb + "]." << std::endl;
}
void extract_eqtl_single_snp(EqtlData* eqtlinfo, const std::string& snprs) {
  std::string logstr;
  const auto snp_it = eqtlinfo->snp_name_map_.find(snprs);
  if (snp_it == eqtlinfo->snp_name_map_.end()) {
    logstr = "ERROR: Can't find the SNP " + snprs + " in the dataset. Please check.\n";
    fputs(logstr.c_str(), stdout);
    exit(1);
  }
  const int idx = snp_it->second;
  eqtlinfo->esi_include_.clear();
  eqtlinfo->esi_include_.push_back(static_cast<int>(idx));
  std::cout << snprs << " is extracted. " << std::endl;
}
void extract_eqtl_snp(EqtlData* eqtlinfo, const std::string& fromsnprs, const std::string& tosnprs) {
  std::string logstr;
  long fromidx = std::find(eqtlinfo->esi_rs_.begin(), eqtlinfo->esi_rs_.end(), fromsnprs) - eqtlinfo->esi_rs_.begin();
  if (fromidx == eqtlinfo->esi_rs_.size()) {
    logstr = "ERROR: Can't find the SNP " + fromsnprs + " in the dataset. Please check.\n";
    fputs(logstr.c_str(), stdout);
    exit(1);
  }
  int fromsnpbp = eqtlinfo->esi_bp_[fromidx];
  int snpchr = eqtlinfo->esi_chr_[fromidx];

  long toidx = std::find(eqtlinfo->esi_rs_.begin(), eqtlinfo->esi_rs_.end(), tosnprs) - eqtlinfo->esi_rs_.begin();
  if (toidx == eqtlinfo->esi_rs_.size()) {
    logstr = "ERROR: Can't find the SNP " + tosnprs + " in the dataset. Please check.\n";
    fputs(logstr.c_str(), stdout);
    exit(1);
  }
  int tosnpbp = eqtlinfo->esi_bp_[toidx];
  int tosnpchr = eqtlinfo->esi_chr_[toidx];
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
  for (int i = 0; i < eqtlinfo->esi_include_.size(); i++) {
    int tmpint = eqtlinfo->esi_include_[i];
    if (eqtlinfo->esi_chr_[tmpint] == snpchr && eqtlinfo->esi_bp_[tmpint] >= fromsnpbp &&
        eqtlinfo->esi_bp_[tmpint] <= tosnpbp)
      newIcld.push_back(tmpint);
  }
  eqtlinfo->esi_include_.clear();
  eqtlinfo->esi_include_ = newIcld;
  std::cout << eqtlinfo->esi_include_.size() << " SNPs are extracted from SNP " + fromsnprs + " to SNP " + tosnprs + "."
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
  for (int i = 0; i < eqtlinfo->esi_include_.size(); i++) {
    int tmpint = eqtlinfo->esi_include_[i];
    if (eqtlinfo->esi_chr_[tmpint] == chr && eqtlinfo->esi_bp_[tmpint] >= fromsnpbp &&
        eqtlinfo->esi_bp_[tmpint] <= tosnpbp)
      newIcld.push_back(tmpint);
  }
  eqtlinfo->esi_include_.clear();
  eqtlinfo->esi_include_ = newIcld;
  std::cout << eqtlinfo->esi_include_.size()
            << " SNPs are extracted from SNP BP: " + atos(fromsnpkb) + " Kb to SNP BP: " + atos(tosnpkb) + " Kb."
            << std::endl;
}

void exclude_eqtl_snp(EqtlData* eqtlinfo, const std::string& snplstName) {
  std::vector<std::string> snplist;
  std::vector<std::string> mapstr;
  std::vector<int> tmp;
  std::string msg = "SNPs";
  read_msg_list(snplstName, snplist, msg);
  int pre_num = eqtlinfo->esi_include_.size();
  mapstr.resize(pre_num);
  tmp.resize(pre_num);
  for (int i = 0; i < pre_num; i++) {
    mapstr[i] = eqtlinfo->esi_rs_[eqtlinfo->esi_include_[i]];
    tmp[i] = eqtlinfo->esi_include_[i];
  }

  eqtlinfo->esi_include_.clear();
  string_utils::set_complement(snplist, mapstr, tmp, eqtlinfo->esi_include_);  // sorted
  std::stable_sort(eqtlinfo->esi_include_.begin(), eqtlinfo->esi_include_.end());
  std::cout << pre_num - eqtlinfo->esi_include_.size() << " SNPs are excluded from [" + snplstName + "] and there are "
            << eqtlinfo->esi_include_.size() << " SNPs remaining." << std::endl;
}

void read_epistartend(EqtlData* eqtlinfo, char* prbseqregion) {
  std::vector<std::string> problist;
  std::vector<int> start;
  std::vector<int> end;
  eqtlinfo->epi_start_.resize(eqtlinfo->prob_num_);
  eqtlinfo->epi_end_.resize(eqtlinfo->prob_num_);
  for (int i = 0; i < eqtlinfo->prob_num_; i++) {
    eqtlinfo->epi_start_[i] = -9;
    eqtlinfo->epi_end_[i] = -9;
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
    iter = eqtlinfo->probe_name_map_.find(prbname);
    if (iter != eqtlinfo->probe_name_map_.end()) {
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
      eqtlinfo->epi_start_[iter->second] = sta;
      eqtlinfo->epi_end_[iter->second] = en;
      hit++;
    }
    line_idx++;
  }
  printf("%d rows are included from %s and %d of them are matched with %ld probes in the .epi file.\n", line_idx,
         prbseqregion, hit, eqtlinfo->include_.size());
  fclose(epifile);
}

void extract_prob(EqtlData* eqtlinfo, const std::string& problstName) {
  std::vector<std::string> problist;
  std::string msg = "probes";
  read_msg_list(problstName, problist, msg);
  std::vector<std::string> raw_problist;
  for (int i = 0; i < eqtlinfo->include_.size(); i++)
    raw_problist.push_back(eqtlinfo->epi_prb_id_[eqtlinfo->include_[i]]);
  std::vector<std::string> common_probes;
  set_intersect(problist, raw_problist, common_probes);
  eqtlinfo->include_.clear();
  string_utils::match_only(common_probes, eqtlinfo->epi_prb_id_, eqtlinfo->include_);
  std::stable_sort(eqtlinfo->include_.begin(), eqtlinfo->include_.end());
  std::cout << eqtlinfo->include_.size() << " probes are extracted from [" + problstName + "]." << std::endl;
}

void extract_prob_by_gene(EqtlData* eqtlinfo, const std::string& genelistName) {
  std::vector<std::string> genelist;
  std::string msg = "genes";
  read_msg_list(genelistName, genelist, msg);
  std::unordered_set<std::string> target_genes;
  target_genes.reserve(genelist.size());
  for (const auto& gene : genelist) target_genes.emplace(gene);

  std::vector<int> new_include;
  new_include.reserve(eqtlinfo->include_.size());
  std::vector<std::string> aliases;
  for (const auto idx : eqtlinfo->include_) {
    const std::string& gene = eqtlinfo->epi_gene_[idx];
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
  eqtlinfo->include_.swap(new_include);
  std::stable_sort(eqtlinfo->include_.begin(), eqtlinfo->include_.end());
  std::cout << eqtlinfo->include_.size() << " probes are extracted from [" + genelistName + "]." << std::endl;
}

void extract_prob(EqtlData* eqtlinfo, const std::string& prbname, int prbWind) {
  std::string logstr;
  const auto probe_it = eqtlinfo->probe_name_map_.find(prbname);
  if (probe_it == eqtlinfo->probe_name_map_.end()) {
    logstr = "ERROR: Can't find probe " + prbname + " in the dataset. Please check.\n";
    fputs(logstr.c_str(), stdout);
    exit(1);
  }
  const int idx = probe_it->second;
  int prbbp = eqtlinfo->epi_bp_[idx];
  int prbchr = eqtlinfo->epi_chr_[idx];
  int upbound = prbbp + prbWind * 1000;
  int tmpint = prbbp - prbWind * 1000;
  int lowbound = tmpint > 0 ? tmpint : 0;
  std::vector<int> newIcld;
  newIcld.reserve(eqtlinfo->include_.size());
  for (int i = 0; i < eqtlinfo->include_.size(); i++) {
    tmpint = eqtlinfo->include_[i];
    if (eqtlinfo->epi_chr_[tmpint] == prbchr && eqtlinfo->epi_bp_[tmpint] >= lowbound &&
        eqtlinfo->epi_bp_[tmpint] <= upbound)
      newIcld.push_back(tmpint);
  }
  eqtlinfo->include_.clear();
  eqtlinfo->include_ = std::move(newIcld);
  std::cout << eqtlinfo->include_.size()
            << " probes are extracted from the region: " + atos(prbWind) + " Kb around [" + prbname + "]." << std::endl;
}

void extract_eqtl_single_probe(EqtlData* eqtlinfo, const std::string& prbname, bool prtscr) {
  std::string logstr;
  const auto probe_it = eqtlinfo->probe_name_map_.find(prbname);
  if (probe_it == eqtlinfo->probe_name_map_.end()) {
    logstr = "ERROR: Can't find probe " + prbname + ". Please check.\n";
    fputs(logstr.c_str(), stdout);
    exit(1);
  }
  const int idx = probe_it->second;

  eqtlinfo->include_.clear();
  eqtlinfo->include_.push_back(idx);
  if (prtscr) std::cout << prbname << " is extracted. " << std::endl;
}

void extract_eqtl_prob(EqtlData* eqtlinfo, const std::string& fromprbname, const std::string& toprbname) {
  std::string logstr;
  const auto from_it = eqtlinfo->probe_name_map_.find(fromprbname);
  if (from_it == eqtlinfo->probe_name_map_.end()) {
    logstr = "ERROR: Can't find SNP " + fromprbname + " in the dataset. Please check.\n";
    fputs(logstr.c_str(), stdout);
    exit(1);
  }
  const int fromidx = from_it->second;
  int fromprbbp = eqtlinfo->epi_bp_[fromidx];
  int prbchr = eqtlinfo->epi_chr_[fromidx];

  const auto to_it = eqtlinfo->probe_name_map_.find(toprbname);
  if (to_it == eqtlinfo->probe_name_map_.end()) {
    logstr = "ERROR: Can't find SNP " + toprbname + " in the dataset. Please check.\n";
    fputs(logstr.c_str(), stdout);
    exit(1);
  }
  const int toidx = to_it->second;
  int toprbbp = eqtlinfo->epi_bp_[toidx];
  int toprbchr = eqtlinfo->epi_chr_[toidx];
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
  for (int i = 0; i < eqtlinfo->include_.size(); i++) {
    int tmpint = eqtlinfo->include_[i];
    if (eqtlinfo->epi_chr_[tmpint] == prbchr && eqtlinfo->epi_bp_[tmpint] >= fromprbbp &&
        eqtlinfo->epi_bp_[tmpint] <= toprbbp)
      newIcld.push_back(tmpint);
  }
  eqtlinfo->include_.clear();
  eqtlinfo->include_ = newIcld;
  std::cout << eqtlinfo->include_.size()
            << " probes are extracted from probe : " + fromprbname + " to probe " + toprbname + "." << std::endl;
}

void extract_eqtl_prob(EqtlData* eqtlinfo, int chr, int fromprbkb, int toprbkb) {
  int fromprbbp = fromprbkb * 1000;
  int toprbbp = toprbkb * 1000;

  if (fromprbbp > toprbbp) {
    std::swap(fromprbbp, toprbbp);
  }

  for (auto it = eqtlinfo->include_.begin(); it != eqtlinfo->include_.end();) {
    if (eqtlinfo->epi_chr_[*it] == chr && eqtlinfo->epi_bp_[*it] >= fromprbbp && eqtlinfo->epi_bp_[*it] <= toprbbp) {
      ++it;
    } else {
      it = eqtlinfo->include_.erase(it);
    }
  }

  size_t probs_len = eqtlinfo->include_.size();
  fmt::println("{} probes are extracted from probe BP: {}Kb to probe BP: {}Kb.", probs_len, fromprbkb, toprbkb);
}

void extract_prob_by_single_gene(EqtlData* eqtlinfo, const std::string& genename) {
  std::vector<int> newIcld;
  for (int i = 0; i < eqtlinfo->include_.size(); i++) {
    int tmpint = eqtlinfo->include_[i];
    if (eqtlinfo->epi_gene_[tmpint] == genename) newIcld.push_back(tmpint);
  }
  eqtlinfo->include_.clear();
  eqtlinfo->include_ = newIcld;
  std::cout << eqtlinfo->include_.size() << " probes are extracted that are mapping to gene: " + genename + "."
            << std::endl;
}

void exclude_prob(EqtlData* eqtlinfo, const std::string& problstName) {
  std::vector<std::string> problist;
  std::vector<std::string> mappro;
  std::vector<int> tmp;
  std::string msg = "probes";
  read_msg_list(problstName, problist, msg);
  int pre_num = eqtlinfo->include_.size();
  mappro.resize(pre_num);
  tmp.resize(pre_num);
  for (int i = 0; i < pre_num; i++) {
    mappro[i] = eqtlinfo->epi_prb_id_[eqtlinfo->include_[i]];
    tmp[i] = eqtlinfo->include_[i];
  }

  eqtlinfo->include_.clear();
  string_utils::set_complement(problist, mappro, tmp, eqtlinfo->include_);

  std::cout << pre_num - eqtlinfo->include_.size() << " probes are excluded from [" + problstName + "]and there are "
            << eqtlinfo->include_.size() << " probes remaining." << std::endl;
}

void exclude_eqtl_single_probe(EqtlData* eqtlinfo, std::string prbname) {
  std::string logstr;
  std::vector<int> newIcld;
  for (int i = 0; i < eqtlinfo->include_.size(); i++) {
    int idx = eqtlinfo->include_[i];
    if (eqtlinfo->epi_prb_id_[idx] != prbname) newIcld.push_back(idx);
  }

  if (newIcld.size() == eqtlinfo->include_.size()) {
    logstr = "WARNING: Can't find probe " + prbname + " in the dataset. Nothing to exclude.\n";
    fputs(logstr.c_str(), stdout);

  } else {
    eqtlinfo->include_.clear();
    eqtlinfo->include_ = newIcld;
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
  if (bdata->include_.size() < bdata->snp_num_ || esdata->esi_include_.size() < esdata->snp_num_) {
    for (int i = 0; i < bdata->include_.size(); i++) bsnp.push_back(bdata->snp_name_[bdata->include_[i]]);
    for (int i = 0; i < esdata->esi_include_.size(); i++) essnp.push_back(esdata->esi_rs_[esdata->esi_include_[i]]);
    string_utils::match_only(bsnp, gdata->snp_name_, edId);
    if (edId.empty()) throw std::runtime_error("Error: no SNPs in common between reference data and GWAS data.");
    for (int i : edId) common_snps.push_back(gdata->snp_name_[i]);
    string_utils::match_only(common_snps, essnp, edId);
    if (edId.empty()) throw std::runtime_error("Error: no SNPs in common.");
    for (int& i : edId) i = esdata->esi_include_[i];
    for (int i : edId) slctSNPs.push_back(esdata->esi_rs_[i]);
  } else {
    string_utils::match_only(bdata->snp_name_, gdata->snp_name_, edId);
    if (edId.empty()) throw std::runtime_error("Error: no SNPs in common  between reference data and GWAS data.");
    for (int i : edId) common_snps.push_back(gdata->snp_name_[i]);
    edId.clear();
    string_utils::match_only(common_snps, esdata->esi_rs_, edId);
    if (edId.empty()) throw std::runtime_error("Error: no SNPs in common.");
    for (int i : edId) slctSNPs.push_back(esdata->esi_rs_[i]);
  }

  // slctSNPs is in the order as bdata. so bdId is in increase order. edId and gdId may not.

  // alleles check
  string_utils::match(slctSNPs, bdata->snp_name_, bdId);
  string_utils::match(slctSNPs, gdata->snp_name_, gdId);
  common_snps.clear();
  bdata->include_.clear();
  gdata->include_.clear();
  esdata->esi_include_.clear();

  for (int i = 0; i < edId.size(); i++) {
    std::string a1, a2, ga1, ga2, ea1, ea2;
    a1 = bdata->allele1_[bdId[i]];
    a2 = bdata->allele2_[bdId[i]];
    ga1 = gdata->allele_1_[gdId[i]];
    ga2 = gdata->allele_2_[gdId[i]];
    ea1 = esdata->esi_allele1_[edId[i]];
    ea2 = esdata->esi_allele2_[edId[i]];
    // use the allele in eQTL summary data as the reference allele. so we won't get the whole besd into memroy
    if (ea1 == a1 && ea2 == a2) {
      if (ea1 == ga1 && ea2 == ga2) {
        bdata->include_.push_back(bdId[i]);
        gdata->include_.push_back(gdId[i]);
        esdata->esi_include_.push_back(edId[i]);
      } else if (ea1 == ga2 && ea2 == ga1) {
        bdata->include_.push_back(bdId[i]);
        gdata->include_.push_back(gdId[i]);
        esdata->esi_include_.push_back(edId[i]);

        gdata->byz_[gdId[i]] = -gdata->byz_[gdId[i]];
        std::string tmpch = gdata->allele_1_[gdId[i]];
        gdata->allele_1_[gdId[i]] = gdata->allele_2_[gdId[i]];
        gdata->allele_2_[gdId[i]] = tmpch;
        if (gdata->freq_[gdId[i]] > 0) gdata->freq_[gdId[i]] = 1 - gdata->freq_[gdId[i]];
      }
    } else if (ea1 == a2 && ea2 == a1) {
      if (ea1 == ga1 && ea2 == ga2) {
        bdata->include_.push_back(bdId[i]);
        gdata->include_.push_back(gdId[i]);
        esdata->esi_include_.push_back(edId[i]);

        std::string tmpch = bdata->ref_a_[bdId[i]];
        bdata->ref_a_[bdId[i]] = bdata->other_a_[bdId[i]];
        bdata->other_a_[bdId[i]] = tmpch;

      } else if (ea1 == ga2 && ea2 == ga1) {
        bdata->include_.push_back(bdId[i]);
        gdata->include_.push_back(gdId[i]);
        esdata->esi_include_.push_back(edId[i]);

        gdata->byz_[gdId[i]] = -gdata->byz_[gdId[i]];
        std::string tmpch = gdata->allele_1_[gdId[i]];
        gdata->allele_1_[gdId[i]] = gdata->allele_2_[gdId[i]];
        gdata->allele_2_[gdId[i]] = tmpch;
        if (gdata->freq_[gdId[i]] > 0) gdata->freq_[gdId[i]] = 1 - gdata->freq_[gdId[i]];

        tmpch = bdata->ref_a_[bdId[i]];
        bdata->ref_a_[bdId[i]] = bdata->other_a_[bdId[i]];
        bdata->other_a_[bdId[i]] = tmpch;
      }
    }
  }

  logstr = itos(bdata->include_.size()) + " SNPs are included after allele checking. ";
  std::cout << logstr << std::endl;

  // only update _snp_name_map which would be used in read bed file.
  std::unordered_map<std::string, int> id_map_buf(bdata->snp_name_map_);
  for (int i = 0; i < bdata->include_.size(); i++) id_map_buf.erase(bdata->snp_name_[bdata->include_[i]]);
  std::unordered_map<std::string, int>::iterator iter;
  for (iter = id_map_buf.begin(); iter != id_map_buf.end(); iter++) bdata->snp_name_map_.erase(iter->first);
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
  binc.reserve(ldinfo->esi_include_.size());
  einc.reserve(esdata->esi_include_.size());
  ginc.reserve(gdata->include_.size());

  int comm_count = 0, fail_maf = 0, fail_allele = 0, fail_frq = 0;

  for (int i = 0; i < esdata->esi_include_.size(); i++) {
    int eid = esdata->esi_include_[i];
    std::string rs = esdata->esi_rs_[eid];
    auto iter0 = gdata->snp_name_map_.find(rs);
    auto iter1 = ldinfo->snp_name_map_.find(rs);
    if (iter0 != gdata->snp_name_map_.end() && iter1 != ldinfo->snp_name_map_.end()) {
      comm_count++;
      int gid = iter0->second;
      int bid = iter1->second;
      std::string a1, a2, ga1, ga2, ea1, ea2;
      double efrq, gfrq, bfrq;
      a1 = ldinfo->esi_allele1_[bid];
      a2 = ldinfo->esi_allele2_[bid];
      bfrq = ldinfo->esi_freq_[bid];
      ga1 = gdata->allele_1_[gid];
      ga2 = gdata->allele_2_[gid];
      gfrq = gdata->freq_[gid];
      ea1 = esdata->esi_allele1_[eid];
      ea2 = esdata->esi_allele2_[eid];
      efrq = esdata->esi_freq_[eid];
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

          gdata->byz_[gid] = -1.0 * gdata->byz_[gid];
          std::swap(gdata->allele_1_[gid], gdata->allele_2_[gid]);
          if (gdata->freq_[gid] > 0) gdata->freq_[gid] = 1 - gdata->freq_[gid];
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

          ldinfo->esi_gd_[bid] = -1;
          std::swap(ldinfo->esi_allele1_[bid], ldinfo->esi_allele2_[bid]);
          if (ldinfo->esi_freq_[bid] > 0) ldinfo->esi_freq_[bid] = 1 - ldinfo->esi_freq_[bid];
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

          ldinfo->esi_gd_[bid] = -1;
          std::swap(ldinfo->esi_allele1_[bid], ldinfo->esi_allele2_[bid]);
          if (ldinfo->esi_freq_[bid] > 0) ldinfo->esi_freq_[bid] = 1 - ldinfo->esi_freq_[bid];

          gdata->byz_[gid] = -1.0 * gdata->byz_[gid];
          std::swap(gdata->allele_1_[gid], gdata->allele_2_[gid]);
          if (gdata->freq_[gid] > 0) gdata->freq_[gid] = 1 - gdata->freq_[gid];
        } else fail_allele++;
      } else fail_allele++;
    }
  }

  gdata->include_.swap(ginc);
  esdata->esi_include_.swap(einc);
  ldinfo->esi_include_.swap(binc);
  gdata->snp_name_map_.swap(gmap);
  esdata->snp_name_map_.swap(emap);
  ldinfo->snp_name_map_.swap(bmap);
  if (maf > 0)
    printf(
        "Total %d SNPs in common, among which %d failed in MAF threshold, %d failed in allele check and %d failed in "
        "frequency check.\n",
        comm_count, fail_maf, fail_allele, fail_frq);
  else
    printf("Total %d SNPs in common, among which %d failed in allele check and %d failed in frequency check.\n",
           comm_count, fail_allele, fail_frq);
  printf("%ld SNPs are finally included.\n", gdata->include_.size());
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
  if (esdata->esi_include_.size() < esdata->snp_num_) {
    for (int i = 0; i < esdata->esi_include_.size(); i++) essnp.push_back(esdata->esi_rs_[esdata->esi_include_[i]]);
    string_utils::match_only(essnp, gdata->snp_name_, gdId);
    if (gdId.empty()) throw std::runtime_error("Error: no SNPs in common.");
    for (int i : gdId) slctSNPs.push_back(gdata->snp_name_[i]);
  } else {
    string_utils::match_only(esdata->esi_rs_, gdata->snp_name_, gdId);
    if (gdId.empty()) throw std::runtime_error("Error: no SNPs in common.");
    for (int i : gdId) slctSNPs.push_back(gdata->snp_name_[i]);
  }

  // alleles check
  string_utils::match(slctSNPs, esdata->esi_rs_, edId);
  cmmnSNPs.clear();
  gdata->include_.clear();
  esdata->esi_include_.clear();

  for (int i = 0; i < edId.size(); i++) {
    std::string ga1, ga2, ea1, ea2;

    ga1 = gdata->allele_1_[gdId[i]];
    ga2 = gdata->allele_2_[gdId[i]];
    ea1 = esdata->esi_allele1_[edId[i]];
    ea2 = esdata->esi_allele2_[edId[i]];
    // use the allele in eQTL summary data as the reference allele. so we won't get the whole besd into memroy
    if (ea1 == ga1 && ea2 == ga2) {
      gdata->include_.push_back(gdId[i]);
      esdata->esi_include_.push_back(edId[i]);
    } else if (ea1 == ga2 && ea2 == ga1) {
      gdata->include_.push_back(gdId[i]);
      esdata->esi_include_.push_back(edId[i]);

      gdata->byz_[gdId[i]] = -gdata->byz_[gdId[i]];
      std::string tmpch = gdata->allele_1_[gdId[i]];
      gdata->allele_1_[gdId[i]] = gdata->allele_2_[gdId[i]];
      gdata->allele_2_[gdId[i]] = tmpch;
      if (gdata->freq_[gdId[i]] > 0) gdata->freq_[gdId[i]] = 1 - gdata->freq_[gdId[i]];
    }
  }
  printf("%ld SNPs are included after allele check.\n", gdata->include_.size());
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
  if (esdata->esi_include_.size() < esdata->snp_num_ || etrait->esi_include_.size() < etrait->snp_num_) {
    for (int i = 0; i < esdata->esi_include_.size(); i++) essnp.push_back(esdata->esi_rs_[esdata->esi_include_[i]]);
    for (int i = 0; i < etrait->esi_include_.size(); i++) etsnp.push_back(etrait->esi_rs_[etrait->esi_include_[i]]);
    string_utils::match_only(essnp, etsnp, gdId);
    if (gdId.empty()) throw std::runtime_error("Error: no SNPs in common.");
    for (int i : gdId) slctSNPs.push_back(etsnp[i]);
  } else {
    string_utils::match_only(esdata->esi_rs_, etrait->esi_rs_, gdId);
    if (gdId.empty()) throw std::runtime_error("Error: no SNPs in common.");
    for (int i : gdId) slctSNPs.push_back(etrait->esi_rs_[i]);
  }

  // alleles check
  string_utils::match(slctSNPs, esdata->esi_rs_, edId);
  gdId.clear();
  string_utils::match(slctSNPs, etrait->esi_rs_, gdId);
  cmmnSNPs.clear();
  etrait->esi_include_.clear();
  esdata->esi_include_.clear();

  for (int i = 0; i < edId.size(); i++) {
    std::string ta1, ta2, ea1, ea2;

    ta1 = etrait->esi_allele1_[gdId[i]];
    ta2 = etrait->esi_allele2_[gdId[i]];
    ea1 = esdata->esi_allele1_[edId[i]];
    ea2 = esdata->esi_allele2_[edId[i]];
    // use the allele in eQTL summary data as the reference allele. so we won't get the whole besd into memroy
    if (ea1 == ta1 && ea2 == ta2) {
      etrait->esi_include_.push_back(gdId[i]);
      esdata->esi_include_.push_back(edId[i]);
    } else if (ea1 == ta2 && ea2 == ta1) {
      etrait->esi_include_.push_back(gdId[i]);
      esdata->esi_include_.push_back(edId[i]);
      std::string tmpch = etrait->esi_allele1_[gdId[i]];
      etrait->esi_allele1_[gdId[i]] = etrait->esi_allele2_[gdId[i]];
      etrait->esi_allele2_[gdId[i]] = tmpch;
      if (etrait->esi_freq_[gdId[i]] > 0) etrait->esi_freq_[gdId[i]] = 1 - etrait->esi_freq_[gdId[i]];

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
          if (fabs(etrait->sexz_[j][gdId[i]] + 9) > 1e-6) etrait->bxz_[j][gdId[i]] = -etrait->bxz_[j][gdId[i]];
      }
    }
  }
  printf("%ld SNPs are included after allele check. \n", etrait->esi_include_.size());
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

  std::vector<std::string> bsnp(bdata->include_.size());
  std::vector<std::string> etsnp(etrait->esi_include_.size());
  std::vector<std::string> essnp(esdata->esi_include_.size());
  if (bdata->include_.size() < bdata->snp_num_ || esdata->esi_include_.size() < esdata->snp_num_ ||
      etrait->esi_include_.size() < etrait->snp_num_) {
    for (int i = 0; i < bdata->include_.size(); i++) bsnp[i] = bdata->snp_name_[bdata->include_[i]];
    for (int i = 0; i < etrait->esi_include_.size(); i++) etsnp[i] = etrait->esi_rs_[etrait->esi_include_[i]];
    for (int i = 0; i < esdata->esi_include_.size(); i++) essnp[i] = esdata->esi_rs_[esdata->esi_include_[i]];
    match_only(bsnp, etsnp, edId);
    if (edId.empty()) throw std::runtime_error("Error: no common SNPs between PLink data and eTrait data.");
    cmmnSNPs.resize(edId.size());
    for (int i = 0; i < edId.size(); i++) cmmnSNPs[i] = etsnp[edId[i]];
    match_only(cmmnSNPs, essnp, edId);
    if (edId.empty()) throw std::runtime_error("Error: no common SNPs found.");
    for (int& i : edId) i = esdata->esi_include_[i];
    slctSNPs.resize(edId.size());
    for (int i = 0; i < edId.size(); i++) slctSNPs[i] = esdata->esi_rs_[edId[i]];
  } else {
    match_only(bdata->snp_name_, etrait->esi_rs_, edId);
    if (edId.empty()) throw std::runtime_error("Error: no common SNPs between PLink data and GWAS data.");
    cmmnSNPs.resize(edId.size());
    for (int i = 0; i < edId.size(); i++) cmmnSNPs[i] = etrait->esi_rs_[edId[i]];
    edId.clear();
    match_only(cmmnSNPs, esdata->esi_rs_, edId);
    if (edId.empty()) throw std::runtime_error("Error: no common SNPs found.");
    slctSNPs.resize(edId.size());
    for (int i = 0; i < edId.size(); i++) slctSNPs[i] = esdata->esi_rs_[edId[i]];
  }

  // slctSNPs is in the order as bdata. so bdId is in increase order. edId and gdId may not.

  // alleles check
  match(slctSNPs, bdata->snp_name_, bdId);
  match(slctSNPs, etrait->esi_rs_, gdId);
  cmmnSNPs.clear();
  bdata->include_.clear();
  etrait->esi_include_.clear();
  esdata->esi_include_.clear();
  double disp = 0;
  for (int i = 0; i < edId.size(); i++) {
    progress(i, disp, static_cast<int>(edId.size()));

    std::string a1, a2, ta1, ta2, ea1, ea2;
    a1 = bdata->allele1_[bdId[i]];
    a2 = bdata->allele2_[bdId[i]];
    ta1 = etrait->esi_allele1_[gdId[i]];
    ta2 = etrait->esi_allele2_[gdId[i]];
    ea1 = esdata->esi_allele1_[edId[i]];
    ea2 = esdata->esi_allele2_[edId[i]];

    // use the allele in eQTL summary data "esdata" as the reference allele. so we won't get the whole besd into memroy
    if (ea1 == a1 && ea2 == a2) {
      if (ea1 == ta1 && ea2 == ta2) {
        bdata->include_.push_back(bdId[i]);
        etrait->esi_include_.push_back(gdId[i]);
        esdata->esi_include_.push_back(edId[i]);
      } else if (ea1 == ta2 && ea2 == ta1) {
        bdata->include_.push_back(bdId[i]);
        etrait->esi_include_.push_back(gdId[i]);
        esdata->esi_include_.push_back(edId[i]);

        std::string tmpch = etrait->esi_allele1_[gdId[i]];
        etrait->esi_allele1_[gdId[i]] = etrait->esi_allele2_[gdId[i]];
        etrait->esi_allele2_[gdId[i]] = tmpch;
        if (etrait->esi_freq_[gdId[i]] > 0) etrait->esi_freq_[gdId[i]] = 1 - etrait->esi_freq_[gdId[i]];

        if (etrait->val_.size() > 0) {
          int count = 0;
          for (int j = 0; j < etrait->rowid_.size(); j++) {
            if (etrait->rowid_[j] == gdId[i]) {
              count++;
              if (count & 1) etrait->val_[j] = -1 * etrait->val_[j];
            }
          }

        } else {
          int gid = gdId[i];
          for (int j = 0; j < etrait->include_.size(); j++)
            if (fabs(etrait->sexz_[j][gid] + 9) > 1e-6) etrait->bxz_[j][gid] = -1 * etrait->bxz_[j][gid];
        }
      }
    } else if (ea1 == a2 && ea2 == a1) {
      if (ea1 == ta1 && ea2 == ta2) {
        bdata->include_.push_back(bdId[i]);
        etrait->esi_include_.push_back(gdId[i]);
        esdata->esi_include_.push_back(edId[i]);

        std::string tmpch = bdata->ref_a_[bdId[i]];
        bdata->ref_a_[bdId[i]] = bdata->other_a_[bdId[i]];
        bdata->other_a_[bdId[i]] = tmpch;

      } else if (ea1 == ta2 && ea2 == ta1) {
        bdata->include_.push_back(bdId[i]);
        etrait->esi_include_.push_back(gdId[i]);
        esdata->esi_include_.push_back(edId[i]);

        std::string tmpch = etrait->esi_allele1_[gdId[i]];
        etrait->esi_allele1_[gdId[i]] = etrait->esi_allele2_[gdId[i]];
        etrait->esi_allele2_[gdId[i]] = tmpch;
        if (etrait->esi_freq_[gdId[i]] > 0) etrait->esi_freq_[gdId[i]] = 1 - etrait->esi_freq_[gdId[i]];
        if (etrait->val_.size() > 0) {
          int count = 0;
          for (int j = 0; j < etrait->rowid_.size(); j++) {
            if (etrait->rowid_[j] == gdId[i]) {
              count++;
              if (count & 1) etrait->val_[j] = -etrait->val_[j];
            }
          }

        } else {
          int gid = gdId[i];
          for (int j = 0; j < etrait->include_.size(); j++)
            if (fabs(etrait->sexz_[j][gid] + 9) > 1e-6) etrait->bxz_[j][gid] = -1 * etrait->bxz_[j][gid];
        }
        tmpch = bdata->ref_a_[bdId[i]];
        bdata->ref_a_[bdId[i]] = bdata->other_a_[bdId[i]];
        bdata->other_a_[bdId[i]] = tmpch;
      }
    }
  }

  logstr = atos(bdata->include_.size()) + " SNPs are included after allele check. ";
  std::cout << logstr << std::endl;

  // only update _snp_name_map which would be used in read bed file.
  std::unordered_map<std::string, int> id_map_buf(bdata->snp_name_map_);
  for (int i = 0; i < bdata->include_.size(); i++) id_map_buf.erase(bdata->snp_name_[bdata->include_[i]]);
  for (const auto& [snp, _] : id_map_buf) bdata->snp_name_map_.erase(snp);
}

void update_gwas(GwasData* gdata) {
  bool hasBP = false;
  if (gdata->snp_bp_.size() > 0) hasBP = true;
  std::vector<int> snpBp;
  if (hasBP) snpBp.resize(gdata->include_.size());
  std::vector<std::string> snpName(gdata->include_.size());
  std::vector<std::string> allele_1(gdata->include_.size());
  std::vector<std::string> allele_2(gdata->include_.size());
  std::vector<double> freq(gdata->include_.size());
  std::vector<double> byz(gdata->include_.size());
  std::vector<double> seyz(gdata->include_.size());
  std::vector<double> pvalue(gdata->include_.size());
  std::vector<std::uint32_t> splSize(gdata->include_.size());

  gdata->snp_num_ = gdata->include_.size();
  for (int i = 0; i < gdata->include_.size(); i++) {
    snpName[i] = gdata->snp_name_[gdata->include_[i]];
    allele_1[i] = gdata->allele_1_[gdata->include_[i]];
    allele_2[i] = gdata->allele_2_[gdata->include_[i]];
    freq[i] = gdata->freq_[gdata->include_[i]];
    byz[i] = gdata->byz_[gdata->include_[i]];
    seyz[i] = gdata->seyz_[gdata->include_[i]];
    pvalue[i] = gdata->pvalue_[gdata->include_[i]];
    if (!gdata->spl_size_.empty()) splSize[i] = gdata->spl_size_[gdata->include_[i]];
    if (hasBP) snpBp[i] = gdata->snp_bp_[gdata->include_[i]];
  }

  gdata->allele_1_.clear();
  gdata->allele_2_.clear();
  gdata->freq_.clear();
  gdata->byz_.clear();
  gdata->seyz_.clear();
  gdata->pvalue_.clear();
  gdata->spl_size_.clear();

  gdata->snp_name_.swap(snpName);
  gdata->allele_1_.swap(allele_1);
  gdata->allele_2_.swap(allele_2);
  gdata->freq_.swap(freq);
  gdata->byz_.swap(byz);
  gdata->seyz_.swap(seyz);
  gdata->pvalue_.swap(pvalue);
  gdata->spl_size_.swap(splSize);

  if (hasBP) gdata->snp_bp_ = snpBp;
  gdata->snp_name_map_.clear();
  for (int i = 0; i < gdata->snp_num_; i++) {
    gdata->include_[i] = i;
    gdata->snp_name_map_.emplace(gdata->snp_name_[i], i);
  }
}


void update_geIndx(BedData* bdata, GwasData* gdata, EqtlData* esdata) {
  std::vector<int> tmpIdx1;
  std::vector<int> tmpIdx2;
  for (int i : bdata->include_) {
    tmpIdx1.push_back(gdata->include_[i]);
    tmpIdx2.push_back(esdata->esi_include_[i]);
  }
  gdata->include_.clear();
  esdata->esi_include_.clear();
  gdata->include_ = tmpIdx1;
  esdata->esi_include_ = tmpIdx2;
}
double freq_check(BedData* bdata, GwasData* gdata, EqtlData* esdata, double& freqthresh, double& percenthresh, const char* out_file_name) {
  printf(
      "Checking the consistency of allele frequency of each SNP between pairwise data sets (including the GWAS summary "
      "data, the eQTL summary data and the LD reference data).\n");
  bool success = true;
  long failcount = 0, snpnum = bdata->include_.size();
  std::vector<int> pasbid, pasgid, paseid;
  std::string fname = std::string(out_file_name) + ".snp_failed_freq_ck.list";
  FILE* tmpfile = fopen(fname.c_str(), "w");
  if (!(tmpfile)) {
    printf("Error: Failed to open file %s.\n", fname.c_str());
    exit(EXIT_FAILURE);
  }
  std::string tmpstr = "SNP\tAllele\tReferencePanel\tGWAS\teQTL\n";
  fputs(tmpstr.c_str(), tmpfile);
  for (int i = 0; i < bdata->include_.size(); i++) {
    double bfreq = bdata->mu_[bdata->include_[i]] / 2;
    double gfreq = gdata->freq_[gdata->include_[i]];
    double efreq = esdata->esi_freq_[esdata->esi_include_[i]];
    if (gfreq < 0 && efreq > 0) {
      if (fabs(bfreq - efreq) > freqthresh) {
        failcount++;
        tmpstr = esdata->esi_rs_[esdata->esi_include_[i]] + '\t' + esdata->esi_allele1_[esdata->esi_include_[i]] +
                 '\t' + atos(bfreq) + '\t' + atos(gfreq) + '\t' + atos(efreq) + '\n';
        fputs(tmpstr.c_str(), tmpfile);
      } else {
        pasbid.push_back(bdata->include_[i]);
        pasgid.push_back(gdata->include_[i]);
        paseid.push_back(esdata->esi_include_[i]);
      }
    } else if (gfreq > 0 && efreq < 0) {
      if (fabs(bfreq - gfreq) > freqthresh) {
        failcount++;
        tmpstr = esdata->esi_rs_[esdata->esi_include_[i]] + '\t' + esdata->esi_allele1_[esdata->esi_include_[i]] +
                 '\t' + atos(bfreq) + '\t' + atos(gfreq) + '\t' + atos(efreq) + '\n';
        fputs(tmpstr.c_str(), tmpfile);
      } else {
        pasbid.push_back(bdata->include_[i]);
        pasgid.push_back(gdata->include_[i]);
        paseid.push_back(esdata->esi_include_[i]);
      }
    } else if (gfreq > 0 && efreq > 0) {
      if (fabs(bfreq - gfreq) > freqthresh || fabs(bfreq - efreq) > freqthresh || fabs(gfreq - efreq) > freqthresh) {
        failcount++;
        tmpstr = esdata->esi_rs_[esdata->esi_include_[i]] + '\t' + esdata->esi_allele1_[esdata->esi_include_[i]] +
                 '\t' + atos(bfreq) + '\t' + atos(gfreq) + '\t' + atos(efreq) + '\n';
        fputs(tmpstr.c_str(), tmpfile);
      } else {
        pasbid.push_back(bdata->include_[i]);
        pasgid.push_back(gdata->include_[i]);
        paseid.push_back(esdata->esi_include_[i]);
      }
    } else {
      pasbid.push_back(bdata->include_[i]);
      pasgid.push_back(gdata->include_[i]);
      paseid.push_back(esdata->esi_include_[i]);
    }
  }
  if (paseid.size() == 0) {
    printf(
        "Error: No SNP passed Allele Frequency check. please check the frequecny colomn in your GWAS summmay data and "
        "your .esi file.\n");
    exit(EXIT_FAILURE);
  }
  bdata->include_ = pasbid;
  gdata->include_ = pasgid;
  esdata->esi_include_ = paseid;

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
double freq_check(GwasData* gdata, EqtlData* esdata, double& freqthresh, double& percenthresh, const char* out_file_name) {
  printf(
      "Checking the consistency of allele frequency of each SNP between pairwise data sets (including the GWAS summary "
      "data and the eQTL summary data).\n");
  bool success = true;
  long failcount = 0, snpnum = esdata->esi_include_.size();
  std::vector<int> pasgid, paseid;
  std::string fname = std::string(out_file_name) + ".snp_failed_freq_ck.list";
  FILE* tmpfile = fopen(fname.c_str(), "w");
  if (!(tmpfile)) {
    printf("Error: Failed to open file %s.\n", fname.c_str());
    exit(EXIT_FAILURE);
  }
  std::string tmpstr = "SNP\tAllele\tGWAS\teQTL\n";
  fputs(tmpstr.c_str(), tmpfile);
  for (int i = 0; i < esdata->esi_include_.size(); i++) {
    double gfreq = gdata->freq_[gdata->include_[i]];
    double efreq = esdata->esi_freq_[esdata->esi_include_[i]];
    if (gfreq > 0 && efreq > 0) {
      if (fabs(gfreq - efreq) > freqthresh) {
        failcount++;
        tmpstr = esdata->esi_rs_[esdata->esi_include_[i]] + '\t' + esdata->esi_allele1_[esdata->esi_include_[i]] +
                 '\t' + atos(gfreq) + '\t' + atos(efreq) + '\n';
        fputs(tmpstr.c_str(), tmpfile);
      } else {
        pasgid.push_back(gdata->include_[i]);
        paseid.push_back(esdata->esi_include_[i]);
      }
    } else {
      pasgid.push_back(gdata->include_[i]);
      paseid.push_back(esdata->esi_include_[i]);
    }
  }
  if (paseid.size() == 0) {
    printf(
        "Error: No SNP passed Allele Frequency check. please check the frequecny colomn in your GWAS summmay data and "
        "your .esi file.\n");
    exit(EXIT_FAILURE);
  }
  gdata->include_ = pasgid;
  esdata->esi_include_ = paseid;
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
double freq_check(BedData* bdata, EqtlData* etrait, EqtlData* esdata, double& freqthresh, double& percenthresh, const char* out_file_name) {
  printf(
      "Checking the consistency of allele frequency of each SNP between pairwise data sets (including the outcome eQTL "
      "summary data, the exposure eQTL summary data and the LD reference data).\n");
  bool success = true;
  long failcount = 0, snpnum = bdata->include_.size();
  std::vector<int> pasbid, pasgid, paseid;
  std::string fname = std::string(out_file_name) + ".snp_failed_freq_ck.list";
  FILE* tmpfile = fopen(fname.c_str(), "w");
  if (!(tmpfile)) {
    printf("Error: Failed to open file %s.\n", fname.c_str());
    exit(EXIT_FAILURE);
  }
  std::string tmpstr = "SNP\tAllele\tReferencePanel\tGWAS\teQTL\n";
  fputs(tmpstr.c_str(), tmpfile);
  for (int i = 0; i < bdata->include_.size(); i++) {
    double bfreq = bdata->mu_[bdata->include_[i]] / 2;
    double gfreq = etrait->esi_freq_[etrait->esi_include_[i]];
    double efreq = esdata->esi_freq_[esdata->esi_include_[i]];
    if (gfreq < 0 && efreq > 0) {
      if (fabs(bfreq - efreq) > freqthresh) {
        failcount++;
        tmpstr = esdata->esi_rs_[esdata->esi_include_[i]] + '\t' + esdata->esi_allele1_[esdata->esi_include_[i]] +
                 '\t' + atos(bfreq) + '\t' + atos(gfreq) + '\t' + atos(efreq) + '\n';
        fputs(tmpstr.c_str(), tmpfile);
      } else {
        pasbid.push_back(bdata->include_[i]);
        pasgid.push_back(etrait->esi_include_[i]);
        paseid.push_back(esdata->esi_include_[i]);
      }
    } else if (gfreq > 0 && efreq < 0) {
      if (fabs(bfreq - gfreq) > freqthresh) {
        failcount++;
        tmpstr = esdata->esi_rs_[esdata->esi_include_[i]] + '\t' + esdata->esi_allele1_[esdata->esi_include_[i]] +
                 '\t' + atos(bfreq) + '\t' + atos(gfreq) + '\t' + atos(efreq) + '\n';
        fputs(tmpstr.c_str(), tmpfile);
      } else {
        pasbid.push_back(bdata->include_[i]);
        pasgid.push_back(etrait->esi_include_[i]);
        paseid.push_back(esdata->esi_include_[i]);
      }
    } else if (gfreq > 0 && efreq > 0) {
      if (fabs(bfreq - gfreq) > freqthresh || fabs(bfreq - efreq) > freqthresh || fabs(gfreq - efreq) > freqthresh) {
        failcount++;
        tmpstr = esdata->esi_rs_[esdata->esi_include_[i]] + '\t' + esdata->esi_allele1_[esdata->esi_include_[i]] +
                 '\t' + atos(bfreq) + '\t' + atos(gfreq) + '\t' + atos(efreq) + '\n';
        fputs(tmpstr.c_str(), tmpfile);
      } else {
        pasbid.push_back(bdata->include_[i]);
        pasgid.push_back(etrait->esi_include_[i]);
        paseid.push_back(esdata->esi_include_[i]);
      }
    } else {
      pasbid.push_back(bdata->include_[i]);
      pasgid.push_back(etrait->esi_include_[i]);
      paseid.push_back(esdata->esi_include_[i]);
    }
  }
  if (paseid.size() == 0) {
    printf(
        "Error: No SNP passed Allele Frequency check. please check the frequecny colomn in your GWAS summmay data and "
        "your .esi file.\n");
    exit(EXIT_FAILURE);
  }
  bdata->include_ = pasbid;
  etrait->esi_include_ = pasgid;
  esdata->esi_include_ = paseid;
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
double freq_check(EqtlData* etrait, EqtlData* esdata, double& freqthresh, double& percenthresh, const char* out_file_name) {
  printf(
      "Checking the consistency of allele frequency of each SNP between pairwise data sets (including the outcome eQTL "
      "summary data and the exposure eQTL summary data).\n");
  bool success = true;
  long failcount = 0, snpnum = esdata->esi_include_.size();
  std::vector<int> pasbid, pasgid, paseid;
  std::string fname = std::string(out_file_name) + ".snp_failed_freq_ck.list";
  FILE* tmpfile = fopen(fname.c_str(), "w");
  if (!(tmpfile)) {
    printf("Error: Failed to open file %s.\n", fname.c_str());
    exit(EXIT_FAILURE);
  }
  std::string tmpstr = "SNP\tAllele\tOutcome\tExposure\n";
  fputs(tmpstr.c_str(), tmpfile);
  for (int i = 0; i < esdata->esi_include_.size(); i++) {
    double gfreq = etrait->esi_freq_[etrait->esi_include_[i]];
    double efreq = esdata->esi_freq_[esdata->esi_include_[i]];
    if (gfreq > 0 && efreq > 0) {
      if (fabs(gfreq - efreq) > freqthresh) {
        failcount++;
        tmpstr = esdata->esi_rs_[esdata->esi_include_[i]] + '\t' + esdata->esi_allele1_[esdata->esi_include_[i]] +
                 '\t' + atos(gfreq) + '\t' + atos(efreq) + '\n';
        fputs(tmpstr.c_str(), tmpfile);
      } else {
        pasgid.push_back(etrait->esi_include_[i]);
        paseid.push_back(esdata->esi_include_[i]);
      }
    } else {
      pasgid.push_back(etrait->esi_include_[i]);
      paseid.push_back(esdata->esi_include_[i]);
    }
  }
  if (paseid.size() == 0) {
    printf(
        "Error: No SNP passed Allele Frequency check. please check the frequecny colomn in your GWAS summmay data and "
        "your .esi file.\n");
    exit(EXIT_FAILURE);
  }
  etrait->esi_include_ = pasgid;
  esdata->esi_include_ = paseid;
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
  for (int i : bdata->include_) {
    tmpIdx1.push_back(etrait->esi_include_[i]);
    tmpIdx2.push_back(esdata->esi_include_[i]);
  }
  etrait->esi_include_.clear();
  esdata->esi_include_.clear();
  etrait->esi_include_ = tmpIdx1;
  esdata->esi_include_ = tmpIdx2;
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
