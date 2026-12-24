#pragma once

#include <cstdint>
#include <cstdio>
#include <vector>

#include "SMR_data.hpp"

namespace smr {

void make_x_mat(BedData* bdata, std::vector<std::uint32_t>& snpids, MatrixXd& X, bool minus_2p = false);
void cor_calc(MatrixXd& LD, MatrixXd& X, int num_threads = 1);
void cor_calc(MatrixXd& LD, LdData* ldinfo, FILE* ldfprt, const std::vector<std::uint32_t>& curId, int indicator);

}  // namespace smr
