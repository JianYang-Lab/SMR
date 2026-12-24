// BESD binary readers, compaction, and full-BESD export declarations.

#pragma once

#include <string>

#include "SMR_data.hpp"

namespace SMRDATA {

bool is_na(const std::string& val);
void update_epi(eqtlInfo* eqtlinfo);
void update_esi(eqtlInfo* eqtlinfo);
void filter_probe_null(eqtlInfo* eqtlinfo);

}  // namespace SMRDATA
