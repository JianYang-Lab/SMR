#pragma once

#include "analysis/analysis_options.hpp"
#include "infra/runtime_context.hpp"

namespace smr {

struct SmrRequest {
    // Input and output prefixes. All path pointers are non-owning.
    char* out_file_name_ = nullptr;
    char* b_file_name_ = nullptr;
    char* bld_file_name_ = nullptr;
    char* gwas_file_name_ = nullptr;
    char* eqtl_file_name_ = nullptr;

    // Individual, SNP, probe and target list filters.
    char* indilst_name_ = nullptr;
    char* indilst2remove_ = nullptr;
    char* snplst_name_ = nullptr;
    char* snplst2exclde_ = nullptr;
    char* problst_name_ = nullptr;
    char* problst2exclde_ = nullptr;
    char* genelist_name_ = nullptr;
    char* prbseqregion_ = nullptr;
    char* targetsnpproblst_name_ = nullptr;
    char* snpproblst_name_ = nullptr;

    // Standard SMR and HEIDI settings.
    bool b_flag_ = false;
    double maf_ = 0.0;
    double p_hetero_ = 1.5654e-3;
    double ld_prune_ = 0.9;
    double ld_min_ = 0.05;
    int m_hetero_ = 3;
    int opt_hetero_ = 20;
    double p_smr_ = 5.0e-8;
    char* ref_snp_ = nullptr;
    bool heidioff_flag_ = false;
    double heidiskipthresh_ = 1.0;
    bool cis_flag_ = false;
    int cis_itvl_ = 2000;
    double threshpsmrest_ = 1.0;
    bool new_het_mth_ = true;
    bool opt_slct_flag_ = false;
    bool sampleoverlap_ = false;
    double pmecs_ = 0.01;
    int minsnpcor_ = 2;

    // Genomic regions and SNP/probe windows.
    int chr_ = 0;
    int prbchr_ = 0;
    int snpchr_ = 0;
    const char* prbname_ = nullptr;
    char* fromprbname_ = nullptr;
    char* toprbname_ = nullptr;
    int prb_wind_ = 1000;
    int fromprbkb_ = -9;
    int toprbkb_ = -9;
    bool prbwind_flag_ = false;
    char* genename_ = nullptr;
    char* snprs_ = nullptr;
    char* fromsnprs_ = nullptr;
    char* tosnprs_ = nullptr;
    int snp_wind_ = 50;
    int fromsnpkb_ = -9;
    int tosnpkb_ = -9;
    bool snpwind_flag_ = false;

    // Allele-frequency QC and per-invocation execution state.
    double diff_freq_ = 0.2;
    double diff_freq_ratio_ = 0.05;
    RuntimeContext runtime_;
    AnalysisOptions analysis_options_;
};

void run_smr(const SmrRequest& request);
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
