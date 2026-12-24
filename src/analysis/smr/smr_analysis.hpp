#pragma once

#include <cstdio>
#include <string>
#include <unordered_map>
#include <vector>

#include "analysis/smr/smr_result.h"
#include "data/besd/import.h"
#include "data/besd/transform.h"
#include "data/genotype/bed_file.hpp"
#include "data/genotype/ld_matrix.hpp"
#include "data/summary/epi_esi_reader.hpp"
#include "data/summary/gwas_reader.hpp"

namespace smr {

struct AnalysisOptions;
struct RuntimeContext;
class SmrReportWriter;

void smr_heidi_func(std::vector<SmrResult>& smrrlts, SmrReportWriter* writer, BedData* bdata, GwasData* gdata, EqtlData* esdata,
                    int cis_itvl, bool heidioffFlag, double heidiskipthresh, const char* refSNP, double p_hetero,
                    double ld_top, int m_hetero, double p_smr, double threshpsmrest, bool new_het_mtd, bool opt,
                    double ld_min, int opt_hetero, bool sampleoverlap, double pmecs, int minCor,
                    std::unordered_map<std::string, std::string>& prb_snp, bool targetLstFlg, const RuntimeContext& runtime, const AnalysisOptions& analysis_options);
void smr_heidi_func(std::vector<SmrResult>& smrrlts, SmrReportWriter* writer, LdData* ldinfo, FILE* ldfptr, GwasData* gdata,
                    EqtlData* esdata, int cis_itvl, bool heidioffFlag, double heidiskipthresh, const char* refSNP,
                    double p_hetero, double ld_top, int m_hetero, double p_smr, double threshpsmrest,
                    bool new_heidi_mth, bool opt, double ld_min, int opt_hetero, bool sampleoverlap, double pmecs,
                    int minCor, std::unordered_map<std::string, std::string>& prb_snp, bool targetLstFlg, const RuntimeContext& runtime, const AnalysisOptions& analysis_options);
void slct_trans_per_prb(std::vector<int>& slct_idx, std::vector<int>& regionChr, std::vector<long>& snpNumPerRegion,
                        std::vector<long>& leftbound, std::vector<long>& rightbound, probeinfolst* prbifo,
                        std::vector<info4trans>& snpinfo, long cis_itvl, long trans_itvl, double transThres);
void smr_heidi_trans_region_func(std::vector<SmrResult>& smrrlts, SmrReportWriter* writer, BedData* bdata, GwasData* gdata,
                                 EqtlData* esdata, int cis_itvl, int trans_itvl, double p_trans, bool heidioffFlag,
                                 const char* refSNP, double p_hetero, double ld_top, int m_hetero, double p_smr,
                                 double threshpsmrest, bool new_heidi_mth, bool opt, double ld_min, int opt_hetero, const RuntimeContext& runtime, const AnalysisOptions& analysis_options);

}  // namespace smr
