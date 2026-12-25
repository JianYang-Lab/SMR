#include "data/besd/format.h"

#include <cstdint>
#include <cstdio>

#include "infra/comm_func.hpp"

namespace smr {

void write_besd_header(FILE* file, std::uint32_t file_type, int sample_size, int snp_count, int probe_count) {
  int fields[RESERVEDUNITS];
  fields[0] = file_type;
  fields[1] = sample_size;
  fields[2] = snp_count;
  fields[3] = probe_count;
  for (int i = 4; i < RESERVEDUNITS; ++i) fields[i] = -9;
  fwrite(fields, sizeof(int), RESERVEDUNITS, file);
}

}  // namespace smr
