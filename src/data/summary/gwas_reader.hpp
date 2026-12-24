// GWAS summary text reader interface.

#pragma once

namespace smr {

struct GwasData;
void read_gwas_data(GwasData* gdata, char* gwasFileName, bool enableGwasComments);

}  // namespace smr
