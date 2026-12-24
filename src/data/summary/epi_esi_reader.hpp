// ESI and EPI summary metadata reader interface.

#pragma once

#include <string>

namespace SMRDATA {

struct eqtlInfo;
void read_esifile(eqtlInfo* eqtlinfo, const std::string& esifile, bool prtscr);
void read_esifile_by_chr(eqtlInfo* eqtlinfo, const std::string& esifile, int snpchr, bool prtscr);
void read_epifile(eqtlInfo* eqtlinfo, const std::string& epifile, bool prtscr);

}  // namespace SMRDATA
