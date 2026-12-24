#pragma once

#include <cstdint>
#include <cstdio>
#include <vector>

#include "SMR_data.hpp"

namespace smr {

void make_x_mat(bInfo* bdata, std::vector<std::uint32_t>& snpids, MatrixXd& X, bool minus_2p = false);
void cor_calc(MatrixXd& LD, MatrixXd& X);
void cor_calc(MatrixXd& LD, ldInfo* ldinfo, FILE* ldfprt, const std::vector<std::uint32_t>& curId, int indicator);

}  // namespace smr
