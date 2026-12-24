// Summary-data SNP/probe filtering, allele harmonization, and frequency QC.

#pragma once

#include <string>
#include <unordered_map>
#include <vector>

#include "data/genotype/bed_file.hpp"
#include "data/genotype/ld_matrix.hpp"
#include "data/summary/epi_esi_reader.hpp"
#include "data/summary/gwas_reader.hpp"

namespace smr {

void extract_targets(EqtlData* eqtlinfo, const std::string& snpprblistfile,
                     std::unordered_map<std::string, std::string>& prb_snp);
void extract_eqtl_by_chr(EqtlData* eqtlinfo, int snpchr);
void extract_epi_by_chr(EqtlData* eqtlinfo, int prbchr);
void extract_eqtl_snp(EqtlData* eqtlinfo, const std::string& snplstName);
void extract_eqtl_snp(EqtlData* eqtlinfo, const std::string& snporprb, int Wind, const std::string& msg);
void extract_eqtl_single_snp(EqtlData* eqtlinfo, const std::string& snprs);
void extract_eqtl_snp(EqtlData* eqtlinfo, const std::string& fromsnprs, const std::string& tosnprs);
void extract_eqtl_snp(EqtlData* eqtlinfo, int chr, int fromsnpkb, int tosnpkb);
void exclude_eqtl_snp(EqtlData* eqtlinfo, const std::string& snplstName);
void read_epistartend(EqtlData* eqtlinfo, char* prbseqregion);
void extract_prob(EqtlData* eqtlinfo, const std::string& problstName);
void extract_prob_by_gene(EqtlData* eqtlinfo, const std::string& genelistName);
void extract_prob(EqtlData* eqtlinfo, const std::string& prbname, int prbWind);
void extract_eqtl_single_probe(EqtlData* eqtlinfo, const std::string& prbname, bool prtscr = true);
void extract_eqtl_prob(EqtlData* eqtlinfo, const std::string& fromprbname, const std::string& toprbname);
void extract_eqtl_prob(EqtlData* eqtlinfo, int chr, int fromprbkb, int toprbkb);
void extract_prob_by_single_gene(EqtlData* eqtlinfo, const std::string& genename);
void exclude_prob(EqtlData* eqtlinfo, const std::string& problstName);
void exclude_eqtl_single_probe(EqtlData* eqtlinfo, std::string prbname);

void allele_check(BedData* bdata, GwasData* gdata, EqtlData* esdata);
void allele_check(LdData* ldinfo, GwasData* gdata, EqtlData* esdata, double maf, double& freqthresh,
                  double& percenthresh);
void allele_check(GwasData* gdata, EqtlData* esdata);
void allele_check(EqtlData* etrait, EqtlData* esdata);
void allele_check(BedData* bdata, EqtlData* etrait, EqtlData* esdata);
void update_geIndx(BedData* bdata, GwasData* gdata, EqtlData* esdata);
void update_geIndx(BedData* bdata, EqtlData* etrait, EqtlData* esdata);

double freq_check(BedData* bdata, GwasData* gdata, EqtlData* esdata, double& freqthresh, double& percenthresh,
                  const char* out_file_name);
double freq_check(GwasData* gdata, EqtlData* esdata, double& freqthresh, double& percenthresh,
                  const char* out_file_name);
double freq_check(BedData* bdata, EqtlData* etrait, EqtlData* esdata, double& freqthresh, double& percenthresh,
                  const char* out_file_name);
double freq_check(EqtlData* etrait, EqtlData* esdata, double& freqthresh, double& percenthresh,
                  const char* out_file_name);

void read_smas_list(std::vector<std::string>& smasNames, const std::string& eqtlsmaslstName);
void esi_man(EqtlData* eqtlinfo, char* snplstName, int chr, int snpchr, char* snprs, char* fromsnprs, char* tosnprs,
             int snpWind, int fromsnpkb, int tosnpkb, bool snpwindFlag, bool cis_flag, int cis_itvl,
             const char* prbname);
void epi_man(EqtlData* eqtlinfo, char* problstName, char* genelistName, int chr, int prbchr, const char* prbname,
             char* fromprbname, char* toprbname, int prbWind, int fromprbkb, int toprbkb, bool prbwindFlag,
             char* genename);

}  // namespace smr
