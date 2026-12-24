//
//  SMR_data.h
//  SRM_CPP
//
//  Created by Futao Zhang on 29/06/15.
//  Copyright (c) 2015 Futao Zhang. All rights reserved.
//

#pragma once

#include <string>
#include <unordered_map>
#include <vector>

#include "data/besd/import.h"
#include "data/besd/meta.h"
#include "data/besd/transform.h"
#include "data/genotype/bed_file.hpp"
#include "data/genotype/ld_matrix.hpp"
#include "data/summary/epi_esi_reader.hpp"
#include "data/summary/gwas_reader.hpp"
#include "infra/mmap_read.hpp"

extern FILE* techeQTLfile;

namespace smr {

struct AnalysisOptions;
struct RuntimeContext;

void read_bim_file(BedData* bdata, const std::string& bimfile);
void read_fam_file(BedData* bdata, const std::string& famfile);
void read_bed_file(BedData* bdata, const std::string& bedfile);
void read_gwas_data(GwasData* gdata, char* gwasFileName, bool enableGwasComments = false);
void read_esi_file(EqtlData* eqtlinfo, const std::string& esifile, bool prtscr = true);
void read_esi_file_by_chr(EqtlData* eqtlinfo, const std::string& esifile, int snpchr, bool prtscr = true);

void read_epi_file(EqtlData* eqtlinfo, const std::string& epifile, bool prtscr = true);
void read_besd_file(EqtlData* eqtlinfo, const std::string& besdfile, bool prtscr = true);
void read_besd_file_mmap(EqtlData* eqtlinfo, MappedFile mapped, bool prtscr = true);

bool has_prefix(const std::string& str, const std::string& prefix);
bool has_suffix(const std::string& str, const std::string& suffix);
void allele_check(BedData* bdata, GwasData* gdata, EqtlData* esdata);
void allele_check(LdData* ldinfo, GwasData* gdata, EqtlData* esdata, double maf, double& freqthresh,
                  double& percenthresh);

void update_geIndx(BedData* bdata, GwasData* gdata, EqtlData* esdata);
void allele_check(GwasData* gdata, EqtlData* esdata);
void update_gwas(GwasData* gdata);


void keep_indi(BedData* bdata, const std::string& indi_list_file);
void extract_snp(BedData* bdata, const std::string& snplistfile);
void extract_snp(BedData* bdata, int chr);

void extract_prob(EqtlData* eqtlinfo, const std::string& problstName);
void extract_eqtl_snp(EqtlData* eqtlinfo, const std::string& snplstName);
void exclude_eqtl_snp(EqtlData* eqtlinfo, const std::string& snplstName);
void exclude_prob(EqtlData* eqtlinfo, const std::string& problstName);

void free_gwas_data(GwasData* gdata);


void make_full_besd(char* outFileName, char* eqtlFileName, char* snplstName, char* problstName, bool bFlag,
                    bool make_besd_flag, char* snplst2exclde, char* problst2exclde, int cis_itvl, char* genelistName,
                    int chr, int prbchr, char* prbname, char* fromprbname, char* toprbname, int prbWind, int fromprbkb,
                    int toprbkb, bool prbwindFlag, char* genename, int snpchr, char* snprs, char* fromsnprs,
                    char* tosnprs, int snpWind, int fromsnpkb, int tosnpkb, bool snpwindFlag, bool cis_flag, int addn);

void smr_e2e(char* outFileName, char* bFileName, char* eqtlFileName, char* eqtlFileName2, double maf, char* indilstName,
             char* snplstName, char* problstName, char* eproblstName, char* mproblstName, bool bFlag, double p_hetero,
             double ld_prune, int m_hetero, int opt_hetero, char* indilst2remove, char* snplst2exclde,
             char* problst2exclde, char* eproblst2exclde, char* mproblst2exclde, double p_smr, char* refSNP,
             bool heidioffFlag, double heidiskipthresh, int cis_itvl, char* traitlstName, int op_wind, char* oprobe,
             char* eprobe, char* oprobe2rm, char* eprobe2rm, double prepsmrthres, bool new_het_mth, bool opt,
             double ld_min, bool cis2all, bool sampleoverlap, double pmecs, int minCor, bool ssmrflg, int expanWind,
             double ld_top_multi, char* targetsnpproblstName, char* snpproblstName, double afthresh,
             double percenthresh, const RuntimeContext& runtime, const AnalysisOptions& analysis_options);

int comp_esi(const void* a, const void* b);
int comp(const void* a, const void* b);
int comp2(const void* a, const void* b);
int comp_estn(const void* a, const void* b);
int comp_i4tran(const void* a, const void* b);

void read_smas_list(std::vector<std::string>& smasNames, const std::string& eqtlsmaslstName);
void remove_indi(BedData* bdata, const std::string& indi_list_file);
void exclude_snp(BedData* bdata, const std::string& snplistfile);
void allele_check(BedData* bdata, EqtlData* etrait, EqtlData* esdata);
void update_geIndx(BedData* bdata, EqtlData* etrait, EqtlData* esdata);
void progress_print(float progress);

void extract_prob_by_gene(EqtlData* eqtlinfo, const std::string& genelistName);
void update_freq(char* eqtlFileName, char* frqfile);
void extract_region_bp(BedData* bdata, int chr, int fromkb, int tokb);
void extract_eqtl_single_snp(EqtlData* eqtlinfo, const std::string& snprs);
void extract_eqtl_snp(EqtlData* eqtlinfo, const std::string& fromsnprs, const std::string& tosnprs);
void extract_eqtl_snp(EqtlData* eqtlinfo, int chr, int fromsnpkb, int tosnpkb);
void extract_prob(EqtlData* eqtlinfo, const std::string& prbname, int prbWind);
void extract_eqtl_single_probe(EqtlData* eqtlinfo, const std::string& prbname, bool prtscr = true);
void extract_eqtl_prob(EqtlData* eqtlinfo, const std::string& fromprbname, const std::string& toprbname);
void extract_eqtl_prob(EqtlData* eqtlinfo, int chr, int fromprbkb, int toprbkb);
void extract_prob_by_single_gene(EqtlData* eqtlinfo, const std::string& genename);
void extract_epi_by_chr(EqtlData* eqtlinfo, int prbchr);
void extract_eqtl_by_chr(EqtlData* eqtlinfo, int snpchr);
void extract_eqtl_snp(EqtlData* eqtlinfo, const std::string& snporprb, int Wind, const std::string& msg);
void epi_man(EqtlData* eqtlinfo, char* problstName, char* genelistName, int chr, int prbchr, const char* prbname,
             char* fromprbname, char* toprbname, int prbWind, int fromprbkb, int toprbkb, bool prbwindFlag,
             char* genename);
void esi_man(EqtlData* eqtlinfo, char* snplstName, int chr, int snpchr, char* snprs, char* fromsnprs, char* tosnprs,
             int snpWind, int fromsnpkb, int tosnpkb, bool snpwindFlag, bool cis_flag, int cis_itvl,
             const char* prbname);
void exclude_eqtl_single_probe(EqtlData* eqtlinfo, std::string prbname);
void slct_sparse_per_prb(std::vector<int>& slct_idx, probeinfolst* prbifo, std::vector<snpinfolst>& snpinfo,
                         long cis_itvl, long trans_itvl, double transThres, double restThres, FILE* logfile,
                         bool extract_cis_only, bool techHit = false);
void read_gene_anno_strand(char* geneAnnoName, std::vector<int>& chr, std::vector<std::string>& genename,
                           std::vector<int>& start, std::vector<int>& end, std::vector<std::string>& strand);
void rm_unmatched_snp(GwasData* gdata, EqtlData* esdata);
void rm_unmatched_snp(EqtlData* etrait, EqtlData* esdata);
void free_snplist(std::vector<snpinfolst>& a);
void free_probelist(std::vector<probeinfolst>& a);
void free_snplist(std::vector<info4trans>& a);
void free_probelist(std::vector<probeinfolst2>& a);
void read_epistartend(EqtlData* eqtlinfo, char* prbseqregion);
int shown(const std::string& besdfile);
double freq_check(BedData* bdata, GwasData* gdata, EqtlData* esdata, double& freqthresh, double& percenthresh, const char* out_file_name);
double freq_check(GwasData* gdata, EqtlData* esdata, double& freqthresh, double& percenthresh, const char* out_file_name);
double freq_check(BedData* bdata, EqtlData* etrait, EqtlData* esdata, double& freqthresh, double& percenthresh, const char* out_file_name);
double freq_check(EqtlData* etrait, EqtlData* esdata, double& freqthresh, double& percenthresh, const char* out_file_name);
void allele_check(EqtlData* etrait, EqtlData* esdata);
void extract_targets(EqtlData* eqtlinfo, const std::string& snpprblistfile,
                     std::unordered_map<std::string, std::string>& prb_snp);
}  // namespace smr
