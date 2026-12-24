#pragma once

#include <cstdint>
#include <utility>
#include <vector>

#include "SMR_data.hpp"

namespace SMRDATA {

void init_smr_wk(SMRWK* smrwk);
std::pair<int, int> dense_snp_window(const eqtlInfo* esdata, int chromosome, std::int64_t lower_bp,
                                     std::int64_t upper_bp);
long fill_smr_wk(bInfo* bdata, gwasData* gdata, eqtlInfo* esdata, SMRWK* smrwk, const char* refSNP, int lowerbp,
                 int upperbp, bool heidioffFlag);
long fill_smr_wk(bInfo* bdata, gwasData* gdata, eqtlInfo* esdata, SMRWK* smrwk, const char* refSNP, int cis_itvl,
                 bool heidioffFlag);
long fill_smr_wk(ldInfo* ldinfo, gwasData* gdata, eqtlInfo* esdata, SMRWK* smrwk, const char* refSNP, int cis_itvl,
                 bool heidioffFlag);
long fill_smr_wk_bounds(ldInfo* ldinfo, gwasData* gdata, eqtlInfo* esdata, SMRWK* smrwk, const char* refSNP,
                        std::int64_t lowerbp, std::int64_t upperbp, bool heidioffFlag);
long fill_trans_smr_wk(bInfo* bdata, gwasData* gdata, eqtlInfo* esdata, SMRWK* smrwk, std::vector<int>& topTransRowid,
                       std::vector<int>& topTransBP, std::vector<int>& topTransChr, const char* refSNP, int cis_itvl,
                       int trans_itvl, bool heidioffFlag, int tridx);
long fill_trans_smr_wk(ldInfo* ldinfo, gwasData* gdata, eqtlInfo* esdata, SMRWK* smrwk,
                       std::vector<int>& topTransRowid, std::vector<int>& topTransBP, std::vector<int>& topTransChr,
                       const char* refSNP, int cis_itvl, int trans_itvl, bool heidioffFlag, int tridx);
int max_zsmr_id(SMRWK* smrwk, double p_smr);

}  // namespace SMRDATA
