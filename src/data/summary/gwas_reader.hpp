// GWAS summary text reader interface.

#pragma once

namespace SMRDATA {

struct gwasData;
void read_gwas_data(gwasData* gdata, char* gwasFileName, bool enableGwasComments);

}  // namespace SMRDATA
