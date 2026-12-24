#include "workflows/smr_workflow.h"

#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <iostream>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>

#include "data/besd/reader.h"
#include "data/genotype/bed_file.hpp"
#include "data/genotype/ld_matrix.hpp"
#include "data/summary/epi_esi_reader.hpp"
#include "data/summary/gwas_reader.hpp"
#include "data/summary/qc_filter.hpp"
#include "analysis/analysis_options.hpp"
#include "analysis/smr/smr_analysis.hpp"
#include "error_codes.hpp"
#include "infra/comm_func.hpp"
#include "infra/mmap_read.hpp"
#include "infra/runtime_context.hpp"
#include "reporting/smr_report.hpp"

using namespace comm_func;

namespace smr {

void run_smr(const SmrRequest& request) {
  const RuntimeContext& runtime = request.runtime_;
  const AnalysisOptions& analysis_options = request.analysis_options_;
  if (request.ld_min_ > request.ld_prune_) {
    printf("ERROR: --ld-min %f is larger than --ld-top %f.\n", request.ld_min_, request.ld_prune_);
    exit(EXIT_FAILURE);
  }
  if (request.ref_snp_ && request.targetsnpproblst_name_) {
    printf("ERROR: --target-snp and --extract-target-snp-probe both found in your command. please disable one.\n");
    exit(EXIT_FAILURE);
  }
  if (request.snpproblst_name_ && request.targetsnpproblst_name_) {
    printf(
        "ERROR: --extract-target-snp-probe and --extract-snp-probe both found in your command. please disable one.\n");
    exit(EXIT_FAILURE);
  }
  setNbThreads(runtime.num_threads_);

  BedData bdata;
  LdData ldinfo;
  FILE* bld = nullptr;
  GwasData gdata;
  EqtlData esdata;
  bool targetLstflg = false;
  std::unordered_map<std::string, std::string> prb_snp;

  if (!request.heidioff_flag_ && request.b_file_name_ == nullptr && request.bld_file_name_ == nullptr)
    throw std::runtime_error(
        "ERROR: please input Plink file or LD file for the SMR analysis using the flag --bfile or --bld.");
  if (request.gwas_file_name_ == nullptr)
    throw std::runtime_error(
        "ERROR: please input GWAS summary data for the SMR analysis using the flag --gwas-summary.");
  if (request.eqtl_file_name_ == nullptr)
    throw std::runtime_error(
        "ERROR: please input eQTL summary data for the SMR analysis using the flag --eqtl-summary.");

  read_gwas_data(&gdata, request.gwas_file_name_);
  read_esi_file(&esdata, std::string(request.eqtl_file_name_) + ".esi");
  esi_man(&esdata, request.snplst_name_, request.chr_, request.snpchr_, request.snprs_, request.fromsnprs_,
          request.tosnprs_, request.snp_wind_, request.fromsnpkb_, request.tosnpkb_, request.snpwind_flag_, false,
          request.cis_itvl_, request.prbname_);
  if (request.snplst2exclde_ != nullptr) exclude_eqtl_snp(&esdata, request.snplst2exclde_);
  if (!request.heidioff_flag_) {
    if (request.b_file_name_) {
      read_fam_file(&bdata, std::string(request.b_file_name_) + ".fam");
      if (request.indilst_name_ != nullptr) keep_indi(&bdata, request.indilst_name_);
      if (request.indilst2remove_ != nullptr) remove_indi(&bdata, request.indilst2remove_);
      read_bim_file(&bdata, std::string(request.b_file_name_) + ".bim");
      if (request.snplst_name_ != nullptr) extract_snp(&bdata, request.snplst_name_);
      if (request.snplst2exclde_ != nullptr) exclude_snp(&bdata, request.snplst2exclde_);
      allele_check(&bdata, &gdata, &esdata);
      read_bed_file(&bdata, std::string(request.b_file_name_) + ".bed");
      if (bdata.mu_.empty()) calcu_mu(&bdata);
      if (request.maf_ > 0) {
        filter_snp_maf(&bdata, request.maf_);
        update_geIndx(&bdata, &gdata, &esdata);
      }
      if (analysis_options.force_freq_check_) {
        double freq_threshold = request.diff_freq_;
        double proportion_threshold = request.diff_freq_ratio_;
        double prop = freq_check(&bdata, &gdata, &esdata, freq_threshold, proportion_threshold, request.out_file_name_);
        if (prop > proportion_threshold) {
          printf(
              "ERROR: the analysis stopped because more than %0.2f%% of the SNPs were removed by the allele frequency "
              "difference check. You can change the proportion threshold by the flag --diff-freq-prop.\n",
              100 * proportion_threshold);
          exit(EXIT_FAILURE);
        }
      }

    } else {
      char inputname[FNAMESIZE];
      memcpy(inputname, request.bld_file_name_, strlen(request.bld_file_name_) + 1);
      char* suffix = inputname + strlen(request.bld_file_name_);
      memcpy(suffix, ".esi", 5);
      read_ld_esi_file(&ldinfo, inputname);
      ld_esi_man(&ldinfo, request.snplst_name_, request.snplst2exclde_, request.chr_, request.snprs_, request.fromsnprs_,
                 request.tosnprs_, request.snp_wind_, false, request.fromsnpkb_, request.tosnpkb_, nullptr);
      if (ldinfo.esi_include_.size() == 0) {
        printf("Error: no SNP included.\n");
        exit(EXIT_FAILURE);
      }
      double freq_threshold = request.diff_freq_;
      double proportion_threshold = request.diff_freq_ratio_;
      allele_check(&ldinfo, &gdata, &esdata, request.maf_, freq_threshold, proportion_threshold);
      memcpy(suffix, ".bld", 5);
      bld = fopen(inputname, "rb");
      if (bld == nullptr) {
        printf("Error: can't open file %s.\n", inputname);
        exit(EXIT_FAILURE);
      }
      const BldHeader header = read_bld_header(bld);
      if (header.fields_read_ != RESERVEDUNITS) {
        printf("ERROR: File %s read failed!\n", inputname);
        exit(EXIT_FAILURE);
      }
      int indicator = header.fields_[0];
      if (indicator == 0) printf("\nReading ld r from binary file %s...\n", inputname);
      else printf("\nReading ld r-squared from binary file %s...\n", inputname);
      BldLayout layout = read_bld_layout(bld, ldinfo.snp_num_);
      if (!layout.file_size_matches_) {
        printf("ERROR: File %s is broken!\n", inputname);
        exit(EXIT_FAILURE);
      }
      ldinfo.cols_.swap(layout.cols_);
      ldinfo.bld_mapped_ = mmap_file(inputname);
    }
  } else {
    allele_check(&gdata, &esdata);
    if (analysis_options.force_freq_check_) {
      double freq_threshold = request.diff_freq_;
      double proportion_threshold = request.diff_freq_ratio_;
      double prop = freq_check(&gdata, &esdata, freq_threshold, proportion_threshold, request.out_file_name_);
      if (prop > proportion_threshold) {
        printf(
            "ERROR: the analysis stopped because more than %0.2f%% of the SNPs were removed by the allele frequency "
            "difference check. You can change the proportion threshold by the flag --diff-freq-prop.\n",
            100 * proportion_threshold);
        exit(EXIT_FAILURE);
      }
    }
  }
  update_gwas(&gdata);

  std::cout << "Reading eQTL summary data..." << std::endl;
  read_epi_file(&esdata, std::string(request.eqtl_file_name_) + ".epi");
  if (request.prbseqregion_ != nullptr) {
    read_epistartend(&esdata, request.prbseqregion_);
  }
  epi_man(&esdata, request.problst_name_, request.genelist_name_, request.chr_, request.prbchr_, request.prbname_,
          request.fromprbname_, request.toprbname_, request.prb_wind_, request.fromprbkb_, request.toprbkb_,
          request.prbwind_flag_, request.genename_);
  if (request.targetsnpproblst_name_) {
    targetLstflg = true;
    extract_targets(&esdata, request.targetsnpproblst_name_, prb_snp);
  }
  if (request.snpproblst_name_) extract_targets(&esdata, request.snpproblst_name_, prb_snp);

  if (request.problst2exclde_ != nullptr) exclude_prob(&esdata, request.problst2exclde_);
  read_besd_file(&esdata, std::string(request.eqtl_file_name_) + ".besd");
  if (esdata.rowid_.empty() && esdata.bxz_.empty()) {
    printf("ERROR: no data are included in the analysis.\n");
    exit(ERROR_EQTL_NO_DATA);
  }

  std::vector<SmrResult> smrrlts;
  SmrReportWriter report_writer;
  SmrReportWriter* report_writer_ptr = nullptr;
  if (request.out_file_name_ != nullptr) {
    report_writer.open(request.out_file_name_, request.ref_snp_ || targetLstflg);
    report_writer_ptr = &report_writer;
  }
  if (request.b_file_name_) {
    smr_heidi_func(smrrlts, report_writer_ptr, &bdata, &gdata, &esdata, request.cis_itvl_, request.heidioff_flag_,
                   request.heidiskipthresh_, request.ref_snp_, request.p_hetero_, request.ld_prune_, request.m_hetero_,
                   request.p_smr_, request.threshpsmrest_, request.new_het_mth_, request.opt_slct_flag_, request.ld_min_,
                   request.opt_hetero_, request.sampleoverlap_, request.pmecs_, request.minsnpcor_, prb_snp, targetLstflg,
                   runtime, analysis_options);
  } else {
    smr_heidi_func(smrrlts, report_writer_ptr, &ldinfo, bld, &gdata, &esdata, request.cis_itvl_,
                   request.heidioff_flag_, request.heidiskipthresh_, request.ref_snp_, request.p_hetero_,
                   request.ld_prune_, request.m_hetero_, request.p_smr_, request.threshpsmrest_, request.new_het_mth_,
                   request.opt_slct_flag_, request.ld_min_, request.opt_hetero_, request.sampleoverlap_, request.pmecs_,
                   request.minsnpcor_, prb_snp, targetLstflg, runtime, analysis_options);
  }
  if (report_writer_ptr != nullptr) report_writer.close();
  if (bld) {
    fclose(bld);
  }
}

void smr_trans_region(const SmrRequest& request) {
  setNbThreads(request.runtime_.num_threads_);
  if (request.ld_min_ > request.ld_prune_) {
    printf("ERROR: --ld-min %f is larger than --ld-top %f.\n", request.ld_min_, request.ld_prune_);
    exit(EXIT_FAILURE);
  }
  BedData bdata;
  GwasData gdata;
  EqtlData esdata;

  if (!request.heidioff_flag_ && request.b_file_name_ == nullptr)
    throw std::runtime_error("Error: please input Plink file for SMR analysis by the flag --bfile.");
  if (request.gwas_file_name_ == nullptr)
    throw std::runtime_error("Error: please input GWAS summary data for SMR analysis by the flag --gwas-summary.");
  if (request.eqtl_file_name_ == nullptr)
    throw std::runtime_error("Error: please input eQTL summary data for SMR analysis by the flag --eqtl-summary.");
  read_gwas_data(&gdata, request.gwas_file_name_);
  read_esi_file(&esdata, std::string(request.eqtl_file_name_) + ".esi");
  esi_man(&esdata, request.snplst_name_, request.chr_, request.snpchr_, request.snprs_, request.fromsnprs_,
          request.tosnprs_, request.snp_wind_, request.fromsnpkb_, request.tosnpkb_, request.snpwind_flag_, false, 0,
          request.prbname_);
  if (request.snplst2exclde_ != nullptr) exclude_eqtl_snp(&esdata, request.snplst2exclde_);
  if (!request.heidioff_flag_) {
    read_fam_file(&bdata, std::string(request.b_file_name_) + ".fam");
    if (request.indilst_name_ != nullptr) keep_indi(&bdata, request.indilst_name_);
    if (request.indilst2remove_ != nullptr) remove_indi(&bdata, request.indilst2remove_);
    read_bim_file(&bdata, std::string(request.b_file_name_) + ".bim");
    if (request.snplst_name_ != nullptr) extract_snp(&bdata, request.snplst_name_);
    if (request.snplst2exclde_ != nullptr) exclude_snp(&bdata, request.snplst2exclde_);
    allele_check(&bdata, &gdata, &esdata);
    read_bed_file(&bdata, std::string(request.b_file_name_) + ".bed");
    if (bdata.mu_.empty()) calcu_mu(&bdata);
    if (request.maf_ > 0) {
      filter_snp_maf(&bdata, request.maf_);
      update_geIndx(&bdata, &gdata, &esdata);
    }
    if (request.analysis_options_.force_freq_check_) {
      double freq_threshold = request.diff_freq_;
      double proportion_threshold = request.diff_freq_ratio_;
      double prop = freq_check(&bdata, &gdata, &esdata, freq_threshold, proportion_threshold, request.out_file_name_);
      if (prop > proportion_threshold) {
        printf(
            "ERROR: the analysis stopped because more than %0.2f%% of the SNPs were removed by the allele frequency "
            "difference check. You can change the proportion threshold by the flag --diff-freq-prop.\n",
            100 * proportion_threshold);
        exit(EXIT_FAILURE);
      }
    }

  } else {
    allele_check(&gdata, &esdata);
    if (request.analysis_options_.force_freq_check_) {
      double freq_threshold = request.diff_freq_;
      double proportion_threshold = request.diff_freq_ratio_;
      double prop = freq_check(&gdata, &esdata, freq_threshold, proportion_threshold, request.out_file_name_);
      if (prop > proportion_threshold) {
        printf(
            "ERROR: the analysis stopped because more than %0.2f%% of the SNPs were removed by the allele frequency "
            "difference check. You can change the proportion threshold by the flag --diff-freq-prop.\n",
            100 * proportion_threshold);
        exit(EXIT_FAILURE);
      }
    }
  }

  update_gwas(&gdata);
  std::cout << "Reading eQTL summary data..." << std::endl;
  read_epi_file(&esdata, std::string(request.eqtl_file_name_) + ".epi");
  epi_man(&esdata, request.problst_name_, request.genelist_name_, request.chr_, request.prbchr_, request.prbname_,
          request.fromprbname_, request.toprbname_, request.prb_wind_, request.fromprbkb_, request.toprbkb_,
          request.prbwind_flag_, request.genename_);
  if (request.problst2exclde_ != nullptr) exclude_prob(&esdata, request.problst2exclde_);
  read_besd_file(&esdata, std::string(request.eqtl_file_name_) + ".besd");
  if (esdata.rowid_.empty() && esdata.bxz_.empty()) {
    printf("No data included in the analysis.\n");
    exit(EXIT_FAILURE);
  }
  std::vector<SmrResult> smrrlts;
  SmrReportWriter report_writer;
  SmrReportWriter* report_writer_ptr = nullptr;
  if (request.out_file_name_ != nullptr) {
    report_writer.open_with_header(request.out_file_name_, make_trans_smr_report_header());
    report_writer_ptr = &report_writer;
  }
  smr_heidi_trans_region_func(smrrlts, report_writer_ptr, &bdata, &gdata, &esdata, request.cis_itvl_,
                              request.trans_itvl_, request.trans_thres_, request.heidioff_flag_, request.ref_snp_,
                              request.p_hetero_, request.ld_prune_, request.m_hetero_, request.p_smr_,
                              request.threshpsmrest_, request.new_het_mth_, request.opt_slct_flag_, request.ld_min_,
                              request.opt_hetero_, request.runtime_, request.analysis_options_);
  if (report_writer_ptr != nullptr) report_writer.close();
}

}  // namespace smr
