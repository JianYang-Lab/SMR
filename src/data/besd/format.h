#pragma once

#include <cstdint>
#include <cstdio>

namespace smr {

void write_besd_header(FILE* file, std::uint32_t file_type, int sample_size, int snp_count, int probe_count);

}  // namespace smr
