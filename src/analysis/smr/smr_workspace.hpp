#pragma once

#include <cstdint>
#include <utility>
#include <vector>

#include "SMR_data.hpp"

namespace smr {

void init_smr_wk(SmrWorkspace* smrwk);
std::pair<int, int> dense_snp_window(const EqtlData* esdata, int chromosome, std::int64_t lower_bp,
                                     std::int64_t upper_bp);
long fill_smr_wk(BedData* bdata, GwasData* gdata, EqtlData* esdata, SmrWorkspace* smrwk, const char* refSNP, int lowerbp,
                 int upperbp, bool heidioffFlag);
long fill_smr_wk(BedData* bdata, GwasData* gdata, EqtlData* esdata, SmrWorkspace* smrwk, const char* refSNP, int cis_itvl,
                 bool heidioffFlag);
long fill_smr_wk(LdData* ldinfo, GwasData* gdata, EqtlData* esdata, SmrWorkspace* smrwk, const char* refSNP, int cis_itvl,
                 bool heidioffFlag);
long fill_smr_wk_bounds(LdData* ldinfo, GwasData* gdata, EqtlData* esdata, SmrWorkspace* smrwk, const char* refSNP,
                        std::int64_t lowerbp, std::int64_t upperbp, bool heidioffFlag);
long fill_trans_smr_wk(BedData* bdata, GwasData* gdata, EqtlData* esdata, SmrWorkspace* smrwk, std::vector<int>& topTransRowid,
                       std::vector<int>& topTransBP, std::vector<int>& topTransChr, const char* refSNP, int cis_itvl,
                       int trans_itvl, bool heidioffFlag, int tridx);
long fill_trans_smr_wk(LdData* ldinfo, GwasData* gdata, EqtlData* esdata, SmrWorkspace* smrwk,
                       std::vector<int>& topTransRowid, std::vector<int>& topTransBP, std::vector<int>& topTransChr,
                       const char* refSNP, int cis_itvl, int trans_itvl, bool heidioffFlag, int tridx);
int max_zsmr_id(SmrWorkspace* smrwk, double p_smr);

}  // namespace smr
