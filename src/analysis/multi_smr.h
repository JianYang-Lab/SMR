// Multi-SNP SMR and set-based analysis.

#pragma once

#include "analysis/smr/smr_analysis.hpp"
#include "analysis/smr/smr_workspace.hpp"
#include "data/genotype/bed_file.hpp"
#include "data/summary/epi_esi_reader.hpp"
#include "data/summary/gwas_reader.hpp"

namespace smr {

struct AnalysisOptions;
struct RuntimeContext;
void ssmr_heidi_func(std::vector<SmrResult>& smrrlts, char* outFileName, BedData* bdata, GwasData* gdata, EqtlData* esdata,
    int cis_itvl, bool heidioffFlag, double heidiskipthresh, const char* refSNP, double p_hetero,
    double ld_top, int m_hetero, double p_smr, double threshpsmrest, double ld_min, int opt_hetero,
    int expanWind, bool sampleoverlap, double pmecs, int minCor, double ld_top_multi, const RuntimeContext& runtime, const AnalysisOptions& analysis_options);
int smr_setbased_test(BedData* bdata, std::vector<std::uint32_t>& slctId, std::vector<double>& slct_bxz,
                      std::vector<double>& slct_sexz, std::vector<double>& slct_byz, std::vector<double>& slct_seyz,
                      double p_smr, double ld_top, double& set_pval_smr, double& set_pval_gwas, double& set_pval_eqtl,
                      std::vector<std::string>& snp4msmr, int num_threads);
int smr_setbased_test(LdData* ldinfo, FILE* ldfptr, EqtlData* esdata, std::vector<std::uint32_t>& slctId,
                      std::vector<double>& slct_bxz, std::vector<double>& slct_sexz, std::vector<double>& slct_byz,
                      std::vector<double>& slct_seyz, double p_smr, double ld_top, double& set_pval_smr,
                      double& set_pval_gwas, double& set_pval_eqtl, std::vector<std::string>& snp4msmr, int num_threads);

void init_smr_wk(SmrWorkspace* smrwk);
long fill_smr_wk(BedData* bdata, GwasData* gdata, EqtlData* esdata, SmrWorkspace* smrwk, const char* refSNP, int cis_itvl,
                 bool heidioffFlag);
}  // namespace smr
