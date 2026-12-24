// BESD binary readers, compaction, and full-BESD export declarations.

#pragma once

#include <string>

#include "data/summary/epi_esi_reader.hpp"
#include "infra/mmap_read.hpp"

namespace smr {

void read_besd_file(EqtlData* eqtlinfo, const std::string& besdfile, bool prtscr = true);
void read_besd_file_mmap(EqtlData* eqtlinfo, MappedFile mapped, bool prtscr = true);

bool is_na(const std::string& val);
void update_epi(EqtlData* eqtlinfo);
void update_esi(EqtlData* eqtlinfo);
void filter_probe_null(EqtlData* eqtlinfo);

}  // namespace smr
