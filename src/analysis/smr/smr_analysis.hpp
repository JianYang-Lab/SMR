#pragma once

#include <cstdio>
#include <string>
#include <unordered_map>
#include <vector>

#include "data/besd/transform.h"
#include "data/genotype/bed_file.hpp"
#include "data/genotype/ld_matrix.hpp"
#include "data/summary/epi_esi_reader.hpp"
#include "data/summary/gwas_reader.hpp"

namespace smr {

struct AnalysisOptions;
struct RuntimeContext;

struct SmrResult {
  std::string probe_id_;
  int probe_chr_;
  std::string gene_;
  int probe_bp_;
  std::string snp_;
  int snp_chr_;
  int snp_bp_;
  std::string a1_;
  std::string a2_;
  float freq_;
  float b_gwas_;
  float se_gwas_;
  double p_gwas_;
  float b_eqtl_;
  float se_eqtl_;
  double p_eqtl_;
  float b_smr_;
  float se_smr_;
  double p_smr_;
  double p_het_;
  int nsnp_;
  char orien_;
  double p_ssmr_;
};

void smr_heidi_func(std::vector<SmrResult>& smrrlts, char* outFileName, BedData* bdata, GwasData* gdata, EqtlData* esdata,
                    int cis_itvl, bool heidioffFlag, double heidiskipthresh, const char* refSNP, double p_hetero,
                    double ld_top, int m_hetero, double p_smr, double threshpsmrest, bool new_het_mtd, bool opt,
                    double ld_min, int opt_hetero, bool sampleoverlap, double pmecs, int minCor,
                    std::unordered_map<std::string, std::string>& prb_snp, bool targetLstFlg, const RuntimeContext& runtime, const AnalysisOptions& analysis_options);
void smr_heidi_func(std::vector<SmrResult>& smrrlts, char* outFileName, LdData* ldinfo, FILE* ldfptr, GwasData* gdata,
                    EqtlData* esdata, int cis_itvl, bool heidioffFlag, double heidiskipthresh, const char* refSNP,
                    double p_hetero, double ld_top, int m_hetero, double p_smr, double threshpsmrest,
                    bool new_heidi_mth, bool opt, double ld_min, int opt_hetero, bool sampleoverlap, double pmecs,
                    int minCor, std::unordered_map<std::string, std::string>& prb_snp, bool targetLstFlg, const RuntimeContext& runtime, const AnalysisOptions& analysis_options);
void run_smr(char* outFileName, char* bFileName, char* bldFileName, char* gwasFileName, char* eqtlFileName, double maf,
         char* indilstName, char* snplstName, char* problstName, bool bFlag, double p_hetero, double ld_top,
         int m_hetero, int opt_hetero, char* indilst2remove, char* snplst2exclde, char* problst2exclde, double p_smr,
         char* refSNP, bool heidioffFlag, double heidiskipthresh, int cis_itvl, char* genelistName, int chr, int prbchr,
         const char* prbname, char* fromprbname, char* toprbname, int prbWind, int fromprbkb, int toprbkb,
         bool prbwindFlag, char* genename, int snpchr, char* snprs, char* fromsnprs, char* tosnprs, int snpWind,
         int fromsnpkb, int tosnpkb, bool snpwindFlag, bool cis_flag, double threshpsmrest, bool new_het_mth, bool opt,
         char* prbseqregion, double ld_min, bool sampleoverlap, double pmecs, int minCor, char* targetsnpproblstName,
         char* snpproblstName, double afthresh, double percenthresh, const RuntimeContext& runtime, const AnalysisOptions& analysis_options);
void slct_trans_per_prb(std::vector<int>& slct_idx, std::vector<int>& regionChr, std::vector<long>& snpNumPerRegion,
                        std::vector<long>& leftbound, std::vector<long>& rightbound, probeinfolst* prbifo,
                        std::vector<info4trans>& snpinfo, long cis_itvl, long trans_itvl, double transThres);
void smr_trans_region(char* outFileName, char* bFileName, char* gwasFileName, char* eqtlFileName, double maf,
                      char* indilstName, char* snplstName, char* problstName, bool bFlag, double p_hetero,
                      double ld_top, int m_hetero, int opt_hetero, char* indilst2remove, char* snplst2exclde,
                      char* problst2exclde, double p_trans, char* refSNP, bool heidioffFlag, int cis_itvl,
                      int trans_itvl, char* genelistName, int chr, int prbchr, const char* prbname, char* fromprbname,
                      char* toprbname, int prbWind, int fromprbkb, int toprbkb, bool prbwindFlag, char* genename,
                      int snpchr, char* snprs, char* fromsnprs, char* tosnprs, int snpWind, int fromsnpkb, int tosnpkb,
                      bool snpwindFlag, bool cis_flag, double threshpsmrest, bool new_het_mth, double p_smr, bool opt,
                      double ld_min, double afthresh, double percenthresh, const RuntimeContext& runtime, const AnalysisOptions& analysis_options);

}  // namespace smr
