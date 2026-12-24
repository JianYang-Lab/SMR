// Multi-SNP SMR and set-based analysis.

#pragma once

#include "analysis/smr/smr_analysis.hpp"
#include "analysis/smr/smr_workspace.hpp"
#include "data/genotype/bed_file.hpp"
#include "data/summary/epi_esi_reader.hpp"
#include "data/summary/gwas_reader.hpp"
#include "infra/mmap_read.hpp"

namespace smr {

struct AnalysisOptions;
struct RuntimeContext;
void ssmr_heidi_func(std::vector<SmrResult>& smrrlts, char* outFileName, BedData* bdata, GwasData* gdata, EqtlData* esdata,
    int cis_itvl, bool heidioffFlag, double heidiskipthresh, const char* refSNP, double p_hetero,
    double ld_top, int m_hetero, double p_smr, double threshpsmrest, double ld_min, int opt_hetero,
    int expanWind, bool sampleoverlap, double pmecs, int minCor, double ld_top_multi, const RuntimeContext& runtime, const AnalysisOptions& analysis_options);
void smr_multiple_snp(char* outFileName, char* bFileName, char* bldFileName, char* gwasFileName, char* eqtlFileName,
                     double maf, char* indilstName, char* snplstName, char* problstName, bool bFlag, double p_hetero,
                     double ld_top, int m_hetero, int opt_hetero, char* indilst2remove, char* snplst2exclde,
                     char* problst2exclde, double p_smr, char* refSNP, bool heidioffFlag, double heidiskipthresh,
                     int cis_itvl, char* genelistName, int chr, int prbchr, char* prbname, char* fromprbname,
                     char* toprbname, int prbWind, int fromprbkb, int toprbkb, bool prbwindFlag, char* genename,
                     int snpchr, char* snprs, char* fromsnprs, char* tosnprs, int snpWind, int fromsnpkb, int tosnpkb,
                     bool snpwindFlag, bool cis_flag, char* setlstName, char* geneAnnoFileName, int expanWind,
                     double ld_min, double threshpsmrest, bool sampleoverlap, double pmecs, int minCor,
                     double ld_top_multi, double afthresh, double percenthresh, bool enableGwasComments, const RuntimeContext& runtime, const AnalysisOptions& analysis_options);
void smr_multiple_snp_v2(char* outFileName, char* bFileName, char* bldFileName, char* gwasFileName,
                        char* qtlListFileName, int qtl_index, double maf, char* indilstName, char* snplstName,
                        char* problstName, bool bFlag, double p_hetero, double ld_top, int m_hetero, int opt_hetero,
                        char* indilst2remove, char* snplst2exclde, char* problst2exclde, double p_smr, char* refSNP,
                        bool heidioffFlag, double heidiskipthresh, int cis_itvl, char* genelistName, int chr,
                        int prbchr, char* prbname, char* fromprbname, char* toprbname, int prbWind, int fromprbkb,
                        int toprbkb, bool prbwindFlag, char* genename, int snpchr, char* snprs, char* fromsnprs,
                        char* tosnprs, int snpWind, int fromsnpkb, int tosnpkb, bool snpwindFlag, bool cis_flag,
                        char* setlstName, char* geneAnnoFileName, int expanWind, double ld_min, double threshpsmrest,
                        bool sampleoverlap, double pmecs, int minCor, double ld_top_multi, double afthresh,
                        double percenthresh, bool enableGwasComments, const RuntimeContext& runtime, const AnalysisOptions& analysis_options);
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
void init_smr_wk(SmrWorkspace* smrwk);
long fill_smr_wk(BedData* bdata, GwasData* gdata, EqtlData* esdata, SmrWorkspace* smrwk, const char* refSNP, int cis_itvl,
                 bool heidioffFlag);
}  // namespace smr
