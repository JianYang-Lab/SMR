// ESI and EPI summary metadata reader interface.

#pragma once

#include <string>

namespace smr {

struct EqtlData;
void read_esi_file(EqtlData* eqtlinfo, const std::string& esifile, bool prtscr);
void read_esi_file_by_chr(EqtlData* eqtlinfo, const std::string& esifile, int snpchr, bool prtscr);
void read_epi_file(EqtlData* eqtlinfo, const std::string& epifile, bool prtscr);

}  // namespace smr
