// BESD binary readers, compaction, and full-BESD export declarations.

#pragma once

#include <string>

#include "SMR_data.hpp"

namespace smr {

bool is_na(const std::string& val);
void update_epi(EqtlData* eqtlinfo);
void update_esi(EqtlData* eqtlinfo);
void filter_probe_null(EqtlData* eqtlinfo);

}  // namespace smr
