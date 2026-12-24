#pragma once

#include "workflows/smr_workflow.h"

namespace smr {

struct MultiSmrRequest {
    // Shared standard SMR inputs, filters and execution state.
    SmrRequest base_;

    // eQTL list selection.
    char* eqtllist_file_name_ = nullptr;
    int eqtllist_index_ = 0;

    // Multi-SNP set and expansion settings.
    char* setlst_name_ = nullptr;
    char* gene_anno_name_ = nullptr;
    int set_wind_ = -9;
    double ld_prune_multi_ = 0.1;

    // GWAS text parsing.
    bool enable_gwas_comments_ = false;
};

void smr_multiple_snp(const MultiSmrRequest& request);
void smr_multiple_snp_v2(const MultiSmrRequest& request);

}  // namespace smr
