#pragma once

#include "workflows/smr_workflow.h"

#include "data/summary/gwas_reader.hpp"
#include "infra/mmap_read.hpp"

namespace smr {

struct MultiSmrRequest {
    // Shared standard SMR inputs, filters and execution state.
    SmrRequest base_;

    // eQTL list selection.
    char* eqtllist_file_name_ = nullptr;
    int eqtllist_index_ = 0;

    // Multi-SNP set and expansion settings.
    char* setlst_name_ = nullptr;
    char* gene_anno_name_ = nullptr;
    int set_wind_ = -9;
    double ld_prune_multi_ = 0.1;

    // GWAS text parsing.
    bool enable_gwas_comments_ = false;
};

void smr_multiple_snp_core(
    GwasData& gdata, const char* outFileName, char* bFileName, const char* bldFileName, const char* eqtlFileName,
    const MappedFile* besd_mapped, bool perf_trace, double maf, char* indilstName, char* snplstName, char* problstName,
    bool bFlag, double p_hetero, double ld_top, int m_hetero, int opt_hetero, char* indilst2remove, char* snplst2exclde,
    char* problst2exclde, double p_smr, char* refSNP, bool heidioffFlag, double heidiskipthresh, int cis_itvl,
    char* genelistName, int chr, int prbchr, char* prbname, char* fromprbname, char* toprbname, int prbWind,
    int fromprbkb, int toprbkb, bool prbwindFlag, char* genename, int snpchr, char* snprs, char* fromsnprs,
    char* tosnprs, int snpWind, int fromsnpkb, int tosnpkb, bool snpwindFlag, bool cis_flag, char* setlstName,
    char* geneAnnoFileName, int expanWind, double ld_min, double threshpsmrest, bool sampleoverlap, double pmecs,
    int minCor, double ld_top_multi, double afthresh, double percenthresh, bool enableGwasComments,
    const char* freq_check_out_file_name, const RuntimeContext& runtime, const AnalysisOptions& analysis_options);
void smr_multiple_snp_for_each_chr(
    const char* outFileName, char* bFileName, const char* bldFileName, GwasData gdata, const char* eqtlFileName,
    MappedFile besd_mapped, double maf, char* indilstName, char* snplstName, char* problstName, bool bFlag,
    double p_hetero, double ld_top, int m_hetero, int opt_hetero, char* indilst2remove, char* snplst2exclde,
    char* problst2exclde, double p_smr, char* refSNP, bool heidioffFlag, double heidiskipthresh, int cis_itvl,
    char* genelistName, int chr, int prbchr, char* prbname, char* fromprbname, char* toprbname, int prbWind,
    int fromprbkb, int toprbkb, bool prbwindFlag, char* genename, int snpchr, char* snprs, char* fromsnprs,
    char* tosnprs, int snpWind, int fromsnpkb, int tosnpkb, bool snpwindFlag, bool cis_flag, char* setlstName,
    char* geneAnnoFileName, int expanWind, double ld_min, double threshpsmrest, bool sampleoverlap, double pmecs,
    int minCor, double ld_top_multi, double afthresh, double percenthresh, bool enableGwasComments,
    const char* freq_check_out_file_name, const RuntimeContext& runtime, const AnalysisOptions& analysis_options);
void smr_multiple_snp(const MultiSmrRequest& request);
void smr_multiple_snp_v2(const MultiSmrRequest& request);

}  // namespace smr
