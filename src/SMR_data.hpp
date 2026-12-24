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

#include "data/genotype/bed_file.hpp"
#include "data/genotype/ld_matrix.hpp"
#include "infra/mmap_read.hpp"

extern FILE* techeQTLfile;

namespace smr {

struct AnalysisOptions;
struct RuntimeContext;

struct GwasData {
  long snpNum;
  std::vector<std::string> snpName;
  std::vector<int> snpBp;
  std::vector<std::string> allele_1;
  std::vector<std::string> allele_2;
  std::vector<double> freq;
  std::vector<double> byz;
  std::vector<double> seyz;
  std::vector<double> pvalue;
  std::vector<std::uint32_t> splSize;
  std::vector<int> include_;
  std::unordered_map<std::string, int> snp_name_map_;

  void reset() {
    snpNum = 0;
    include_.clear();
    snp_name_map_.clear();
    snpName.clear();
    snpBp.clear();
    allele_1.clear();
    allele_2.clear();
    freq.clear();
    byz.clear();
    seyz.clear();
    pvalue.clear();
    splSize.clear();
  }

  bool containsSNP(const std::string& snp_name) const { return snp_name_map_.find(snp_name) != snp_name_map_.end(); }
};

struct EqtlData {
  std::vector<int> esi_chr_;
  std::vector<std::string> esi_rs_;
  std::vector<int> esi_gd_;
  std::vector<int> esi_bp_;
  std::vector<std::string> esi_allele1_;
  std::vector<std::string> esi_allele2_;
  std::vector<int> esi_include_;  // snp indices (lineNum in *.esi file), initialized in the readesi
  std::unordered_map<std::string, int> snp_name_map_;

  std::vector<float> esi_freq_;

  std::vector<int> epi_chr_;
  std::vector<std::string> epi_prb_id_;
  std::vector<int> epi_gd_;
  std::vector<int> epi_bp_;
  std::vector<std::string> epi_gene_;
  std::vector<char> epi_orien_;
  // initialized in the readepi, probe_idx
  std::vector<int> include_;
  std::unordered_map<std::string, int> probe_name_map_;
  /* if no probe sequence region input, its size should be 0.
     for the probe not for probe sequence file, the value should be
     std::set as -9, no technical eQTL would be removed from this probe.
   */
  std::vector<int> epi_start_;
  std::vector<int> epi_end_;

  // for sparse
  std::vector<std::uint64_t> cols_;
  std::vector<std::uint32_t> rowid_;  // index of snp in _esi_include
  std::vector<float> val_;
  // for dense
  std::vector<std::vector<float>> bxz_;  // first dimension is probe, second is snp
  std::vector<std::vector<float>> sexz_;

  std::uint64_t prob_num_;
  std::uint64_t snp_num_;
  std::uint64_t val_num_;
  bool esi_position_sorted_ = false;

  void detect_esi_position_order() {
    esi_position_sorted_ = true;
    for (size_t i = 1; i < esi_chr_.size(); ++i) {
      if (esi_chr_[i - 1] > esi_chr_[i] ||
          (esi_chr_[i - 1] == esi_chr_[i] && esi_bp_[i - 1] > esi_bp_[i])) {
        esi_position_sorted_ = false;
        break;
      }
    }
  }

  void reset_esi() {
    esi_chr_.clear();
    esi_rs_.clear();
    esi_gd_.clear();
    esi_bp_.clear();
    esi_allele1_.clear();
    esi_allele2_.clear();
    esi_include_.clear();
    snp_name_map_.clear();
    esi_freq_.clear();
    esi_position_sorted_ = false;
  }

  void reset_epi() {
    epi_chr_.clear();
    epi_prb_id_.clear();
    epi_gd_.clear();
    epi_bp_.clear();
    epi_gene_.clear();
    epi_orien_.clear();
    include_.clear();
    probe_name_map_.clear();
  }

  void reset_besd_sparse() {
    cols_.clear();
    rowid_.clear();
    val_.clear();
    val_num_ = 0;
  }

  void reset_besd_dense() {
    bxz_.clear();
    sexz_.clear();
  }

  bool containsSNP(const std::string& snp_name) const { return snp_name_map_.find(snp_name) != snp_name_map_.end(); }
};

struct probeinfolst {
  char* probeId;
  char* genename;
  char* esdpath;
  char* bfilepath;
  int probechr;
  int gd;
  int bp;
  char orien;
  int start;
  int end;
};

struct snpinfolst {
  char* snprs;
  char* a1;
  char* a2;
  int snpchr;
  int gd;
  int bp;
  float beta;
  float se;
  float freq;
  float estn;
};

struct probeinfolst2 {
  std::vector<std::string> besdpath;
  char* probeId;
  char* genename;
  int probechr;
  int gd;
  int bp;
  char orien;
  std::uint64_t vnum;
  std::uint32_t* rowid;
  float* beta_se;
  snpinfolst* sinfo;
};

struct info4trans {
  char* snprs;
  char* a1;
  char* a2;
  int snpchr;
  int gd;  // to store curID
  int bp;
  float beta;
  float se;
  float freq;
  float byz;
  float seyz;
  float pyz;
};

struct SmrWorkspace {
  int cur_chr;
  int cur_prbidx;
  std::vector<double> bxz, sexz, freq, byz, seyz;
  std::vector<double> pyz, zxz;
  std::vector<std::uint32_t> curId;
  std::vector<int> bpsnp, snpchrom;
  std::vector<std::string> rs, allele1, allele2;

  void init(int chr, int prbidx, size_t data_size) {
    cur_chr = chr;
    cur_prbidx = prbidx;
    bxz.reserve(data_size);
    sexz.reserve(data_size);
    freq.reserve(data_size);
    byz.reserve(data_size);
    seyz.reserve(data_size);
    pyz.reserve(data_size);
    zxz.reserve(data_size);
    curId.reserve(data_size);
    bpsnp.reserve(data_size);
    snpchrom.reserve(data_size);
    rs.reserve(data_size);
    allele1.reserve(data_size);
    allele2.reserve(data_size);
  }
};

struct SmrResult {
  std::string ProbeID;
  int ProbeChr;
  std::string Gene;
  int Probe_bp;
  std::string SNP;
  int SNP_Chr;
  int SNP_bp;
  std::string A1;
  std::string A2;
  float Freq;
  float b_GWAS;
  float se_GWAS;
  double p_GWAS;
  float b_eQTL;
  float se_eQTL;
  double p_eQTL;
  float b_SMR;
  float se_SMR;
  double p_SMR;
  double p_HET;
  int nsnp;
  char Orien;
  double p_SSMR;
};

struct smr_probeinfo {
  int* ptr;
  char* probeId;
  char* genename;
  char* esdpath;
  char* bfilepath;
  int probechr;
  int gd;
  int bp;
  char orien;
};

struct smr_snpinfo {
  int* rstr;
  bool* revs;
  char* snprs;
  char* a1;
  char* a2;
  int snpchr;
  int gd;
  int bp;
  float beta;
  float se;
  float freq;
  float estn;
};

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

void ssmr_heidi_func(std::vector<SmrResult>& smrrlts, char* outFileName, BedData* bdata, GwasData* gdata, EqtlData* esdata,
                     int cis_itvl, bool heidioffFlag, double heidiskipthresh, const char* refSNP, double p_hetero,
                     double ld_top, int m_hetero, double p_smr, double threshpsmrest, double ld_min, int opt_hetero,
                     int expanWind, bool sampleoverlap, double pmecs, int minCor, double ld_top_multi, const RuntimeContext& runtime, const AnalysisOptions& analysis_options);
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

#include "analysis/heidi/heidi_test.hpp"
#include "analysis/heidi/ld_covariance.hpp"
#include "analysis/smr/smr_analysis.hpp"
#include "analysis/smr/smr_workspace.hpp"
