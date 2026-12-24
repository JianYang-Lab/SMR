#pragma once

#include <cstdio>
#include <cstdlib>
#include <string>

#include "infra/comm_func.hpp"

namespace smr {

struct SmrReportRow {
    std::string probe_id_;
    int probe_chr_;
    std::string gene_;
    int probe_bp_;
    std::string snp_;
    int snp_chr_;
    int snp_bp_;
    std::string a1_;
    std::string a2_;
    double freq_;
    double b_gwas_;
    double se_gwas_;
    double p_gwas_;
    double b_eqtl_;
    double se_eqtl_;
    double p_eqtl_;
    double b_smr_;
    double se_smr_;
    double p_smr_;
    double p_het_;
    long nsnp_;
};

inline std::string make_smr_report_header(bool target_snp) {
    if (target_snp) {
        return "probeID\tProbeChr\tGene\tProbe_bp\ttargetSNP\ttargetSNP_chr\ttargetSNP_bp\tA1\tA2\tFreq\tb_GWAS\tse_GWAS\tp_"
               "GWAS\tb_eQTL\tse_eQTL\tp_eQTL\tb_SMR\tse_SMR\tp_SMR\tp_HEIDI\tnsnp_HEIDI\n";
    }
    return "probeID\tProbeChr\tGene\tProbe_bp\ttopSNP\ttopSNP_chr\ttopSNP_bp\tA1\tA2\tFreq\tb_GWAS\tse_GWAS\tp_GWAS\tb_"
           "eQTL\tse_eQTL\tp_eQTL\tb_SMR\tse_SMR\tp_SMR\tp_HEIDI\tnsnp_HEIDI\n";
}

inline std::string format_smr_report_prefix(const SmrReportRow& row) {
    std::string output = row.probe_id_ + '\t' + comm_func::atos(row.probe_chr_) + '\t' + row.gene_ + '\t' +
                         comm_func::atos(row.probe_bp_) + '\t' + row.snp_ + '\t' + comm_func::atos(row.snp_chr_) + '\t' +
                         comm_func::atos(row.snp_bp_) + '\t' + row.a1_ + '\t' + row.a2_ + '\t' +
                         comm_func::atos(row.freq_) + '\t';
    output += comm_func::atos(row.b_gwas_) + '\t' + comm_func::atos(row.se_gwas_) + '\t' +
              comm_func::dtos(row.p_gwas_) + '\t';
    output += comm_func::atos(row.b_eqtl_) + '\t' + comm_func::atos(row.se_eqtl_) + '\t' +
              comm_func::dtos(row.p_eqtl_) + '\t';
    output += comm_func::atos(row.b_smr_) + '\t' + comm_func::atos(row.se_smr_) + '\t' +
              comm_func::dtos(row.p_smr_) + '\t';
    return output;
}

inline std::string format_smr_report_row(const SmrReportRow& row) {
    std::string output = format_smr_report_prefix(row);
    output += (row.p_het_ >= 0 ? comm_func::dtos(row.p_het_) : "NA") + '\t' +
              (row.nsnp_ > 0 ? comm_func::atos(row.nsnp_ + 1) : "NA") + '\n';
    return output;
}

class SmrReportWriter {
public:
    SmrReportWriter() = default;
    SmrReportWriter(const SmrReportWriter&) = delete;
    SmrReportWriter& operator=(const SmrReportWriter&) = delete;

    void open(const char* out_file_name, bool target_snp) {
        file_name_ = std::string(out_file_name) + ".smr";
        file_ = std::fopen(file_name_.c_str(), "w");
        if (file_ == nullptr) {
            std::printf("ERROR: open error %s\n", file_name_.c_str());
            std::exit(1);
        }
        const std::string header = make_smr_report_header(target_snp);
        comm_func::fputs_checked(header.c_str(), file_);
    }

    void write_row(const SmrReportRow& row) {
        const std::string output = format_smr_report_row(row);
        if (comm_func::fputs_checked(output.c_str(), file_)) {
            std::printf("ERROR: in writing file %s .\n", file_name_.c_str());
            std::exit(EXIT_FAILURE);
        }
        ++write_count_;
    }

    void close() {
        std::printf("Results of %ld probes have been saved in file %s.\n", write_count_, file_name_.c_str());
        std::fclose(file_);
    }

    long write_count() const { return write_count_; }

private:
    FILE* file_ = nullptr;
    std::string file_name_;
    long write_count_ = 0;
};

}  // namespace smr
