#pragma once

namespace smr {

// Numerical method settings forwarded from the CLI to analysis workflows.
struct AnalysisOptions {
    bool force_freq_check_ = true;
    int max_num_ld_ = 500;
};

}  // namespace smr
