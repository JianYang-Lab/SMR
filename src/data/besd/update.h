// BESD metadata updates.

#pragma once

namespace smr {
void update_esi_file(char* eqtlFileName, char* s_esiFileName);
void update_epi_file(char* eqtlFileName, char* s_epiFileName);
void update_freq(char* eqtlFileName, char* frqfile);
}  // namespace smr
