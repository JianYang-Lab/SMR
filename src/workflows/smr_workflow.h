#pragma once

namespace smr {

struct AnalysisOptions;
struct RuntimeContext;

void run_smr(char* outFileName, char* bFileName, char* bldFileName, char* gwasFileName, char* eqtlFileName, double maf,
    char* indilstName, char* snplstName, char* problstName, bool bFlag, double p_hetero, double ld_top,
    int m_hetero, int opt_hetero, char* indilst2remove, char* snplst2exclde, char* problst2exclde, double p_smr,
    char* refSNP, bool heidioffFlag, double heidiskipthresh, int cis_itvl, char* genelistName, int chr, int prbchr,
    const char* prbname, char* fromprbname, char* toprbname, int prbWind, int fromprbkb, int toprbkb,
    bool prbwindFlag, char* genename, int snpchr, char* snprs, char* fromsnprs, char* tosnprs, int snpWind,
    int fromsnpkb, int tosnpkb, bool snpwindFlag, bool cis_flag, double threshpsmrest, bool new_het_mth, bool opt,
    char* prbseqregion, double ld_min, bool sampleoverlap, double pmecs, int minCor, char* targetsnpproblstName,
    char* snpproblstName, double afthresh, double percenthresh, const RuntimeContext& runtime, const AnalysisOptions& analysis_options);

}  // namespace smr
