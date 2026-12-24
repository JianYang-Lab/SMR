// BESD metadata updates.

#pragma once

namespace smr {
void update_esifile(char* eqtlFileName, char* s_esiFileName);
void update_epifile(char* eqtlFileName, char* s_epiFileName);
void update_freq(char* eqtlFileName, char* frqfile);
}  // namespace smr
