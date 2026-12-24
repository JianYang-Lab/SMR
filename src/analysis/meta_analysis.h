#pragma once

#include <vector>

namespace smr {

bool mecs_per_prob(float* buffer_beta, float* buffer_se, long snpnum, long cohortnum, double pmecs,
                   std::vector<int>& noninvertible, std::vector<int>& negativedeno, int nmecs, int num_threads);
void meta_per_prob(float* buffer_beta, float* buffer_se, long snpnum, long cohortnum);

}  // namespace smr
