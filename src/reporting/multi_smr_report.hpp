#pragma once

#include <string>

#include "reporting/smr_report.hpp"

namespace smr {

struct MultiSmrReportRow {
    SmrReportRow base_;
    double p_smr_multi_;
};

inline std::string make_multi_smr_report_header() {
    return "probeID\tProbeChr\tGene\tProbe_bp\ttopSNP\ttopSNP_chr\ttopSNP_bp\tA1\tA2\tFreq\tb_GWAS\tse_GWAS\tp_GWAS\tb_"
           "eQTL\tse_eQTL\tp_eQTL\tb_SMR\tse_SMR\tp_SMR\tp_SMR_multi\tp_HEIDI\tnsnp_HEIDI\n";
}

inline std::string format_multi_smr_report_row(const MultiSmrReportRow& row) {
    std::string output = format_smr_report_prefix(row.base_);
    output += comm_func::dtos(row.p_smr_multi_) + '\t';
    output += (row.base_.p_het_ > 0 ? comm_func::dtos(row.base_.p_het_) : "NA") + '\t' +
              (row.base_.nsnp_ > 0 ? comm_func::atos(row.base_.nsnp_ + 1) : "NA") + '\n';
    return output; }

}  // namespace smr
