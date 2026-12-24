// Multi-SNP SMR and set-based analysis.

#pragma once

#include "SMR_data.hpp"
#include "infra/mmap_read.hpp"

namespace SMRDATA {
void smr_multipleSNP(char* outFileName, char* bFileName, char* bldFileName, char* gwasFileName, char* eqtlFileName,
                     double maf, char* indilstName, char* snplstName, char* problstName, bool bFlag, double p_hetero,
                     double ld_top, int m_hetero, int opt_hetero, char* indilst2remove, char* snplst2exclde,
                     char* problst2exclde, double p_smr, char* refSNP, bool heidioffFlag, double heidiskipthresh,
                     int cis_itvl, char* genelistName, int chr, int prbchr, char* prbname, char* fromprbname,
                     char* toprbname, int prbWind, int fromprbkb, int toprbkb, bool prbwindFlag, char* genename,
                     int snpchr, char* snprs, char* fromsnprs, char* tosnprs, int snpWind, int fromsnpkb, int tosnpkb,
                     bool snpwindFlag, bool cis_flag, char* setlstName, char* geneAnnoFileName, int expanWind,
                     double ld_min, double threshpsmrest, bool sampleoverlap, double pmecs, int minCor,
                     double ld_top_multi, double afthresh, double percenthresh, bool enableGwasComments);
void smr_multipleSNP_v2(char* outFileName, char* bFileName, char* bldFileName, char* gwasFileName,
                        char* qtlListFileName, int qtl_index, double maf, char* indilstName, char* snplstName,
                        char* problstName, bool bFlag, double p_hetero, double ld_top, int m_hetero, int opt_hetero,
                        char* indilst2remove, char* snplst2exclde, char* problst2exclde, double p_smr, char* refSNP,
                        bool heidioffFlag, double heidiskipthresh, int cis_itvl, char* genelistName, int chr,
                        int prbchr, char* prbname, char* fromprbname, char* toprbname, int prbWind, int fromprbkb,
                        int toprbkb, bool prbwindFlag, char* genename, int snpchr, char* snprs, char* fromsnprs,
                        char* tosnprs, int snpWind, int fromsnpkb, int tosnpkb, bool snpwindFlag, bool cis_flag,
                        char* setlstName, char* geneAnnoFileName, int expanWind, double ld_min, double threshpsmrest,
                        bool sampleoverlap, double pmecs, int minCor, double ld_top_multi, double afthresh,
                        double percenthresh, bool enableGwasComments);
void smr_multipleSNP_for_each_chr(
    const char* outFileName, char* bFileName, const char* bldFileName, gwasData gdata, const char* eqtlFileName,
    MappedFile besd_mapped, double maf, char* indilstName, char* snplstName, char* problstName, bool bFlag,
    double p_hetero, double ld_top, int m_hetero, int opt_hetero, char* indilst2remove, char* snplst2exclde,
    char* problst2exclde, double p_smr, char* refSNP, bool heidioffFlag, double heidiskipthresh, int cis_itvl,
    char* genelistName, int chr, int prbchr, char* prbname, char* fromprbname, char* toprbname, int prbWind,
    int fromprbkb, int toprbkb, bool prbwindFlag, char* genename, int snpchr, char* snprs, char* fromsnprs,
    char* tosnprs, int snpWind, int fromsnpkb, int tosnpkb, bool snpwindFlag, bool cis_flag, char* setlstName,
    char* geneAnnoFileName, int expanWind, double ld_min, double threshpsmrest, bool sampleoverlap, double pmecs,
    int minCor, double ld_top_multi, double afthresh, double percenthresh, bool enableGwasComments);
void init_smr_wk(SMRWK* smrwk);
long fill_smr_wk(bInfo* bdata, gwasData* gdata, eqtlInfo* esdata, SMRWK* smrwk, const char* refSNP, int cis_itvl,
                 bool heidioffFlag);
}  // namespace SMRDATA
