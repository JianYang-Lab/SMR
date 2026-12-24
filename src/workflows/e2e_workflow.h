#pragma once

namespace smr {

struct AnalysisOptions;
struct RuntimeContext;

void smr_e2e(char* outFileName, char* bFileName, char* eqtlFileName, char* eqtlFileName2, double maf, char* indilstName,
             char* snplstName, char* problstName, char* oproblstName, char* eproblstName, bool bFlag, double p_hetero,
             double ld_top, int m_hetero, int opt_hetero, char* indilst2remove, char* snplst2exclde,
             char* problst2exclde, char* oproblst2exclde, char* eproblst2exclde, double p_smr, char* refSNP,
             bool heidioffFlag, double heidiskipthresh, int cis_itvl, char* traitlstName, int op_wind, char* oprobe,
             char* eprobe, char* oprobe2rm, char* eprobe2rm, double threshpsmrest, bool new_het_mth, bool opt,
             double ld_min, bool cis2all, bool sampleoverlap, double pmecs, int minCor, bool ssmrflag, int expanWind,
             double ld_top_multi, char* targetsnpproblstName, char* snpproblstName, double afthresh,
             double percenthresh, const RuntimeContext& runtime, const AnalysisOptions& analysis_options);

}  // namespace smr
