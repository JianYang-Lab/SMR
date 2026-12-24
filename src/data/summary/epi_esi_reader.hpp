// ESI and EPI summary metadata reader interface.

#pragma once

#include <string>

namespace smr {

struct eqtlInfo;
void read_esi_file(eqtlInfo* eqtlinfo, const std::string& esifile, bool prtscr);
void read_esi_file_by_chr(eqtlInfo* eqtlinfo, const std::string& esifile, int snpchr, bool prtscr);
void read_epi_file(eqtlInfo* eqtlinfo, const std::string& epifile, bool prtscr);

}  // namespace smr
