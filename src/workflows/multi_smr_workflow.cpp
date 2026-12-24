#include "workflows/multi_smr_workflow.h"

#include <cstdio>
#include <cstdlib>
#include <ctime>
#include <fstream>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>

#include <spdlog/spdlog.h>

#include "analysis/multi_smr.h"
#include "data/summary/gwas_reader.hpp"
#include "infra/mmap_read.hpp"
#include "infra/perf_timer.hpp"

namespace smr {

void smr_multiple_snp(const MultiSmrRequest& request) {
  const SmrRequest& base = request.base_;
  if (base.gwas_file_name_ == nullptr)
    throw std::runtime_error("Error: please input GWAS summary data for SMR analysis by the flag --gwas-summary.");

  GwasData gdata;

  long int readGwasStart = time(nullptr);

  read_gwas_data(&gdata, base.gwas_file_name_, request.enable_gwas_comments_);

  long int readGwasEnd = time(nullptr);
  long int readGwasUsed = readGwasEnd - readGwasStart;
  std::cout << "read gwas computation time:" << readGwasUsed << std::endl;

  smr_multiple_snp_core(gdata, base.out_file_name_, base.b_file_name_, base.bld_file_name_, base.eqtl_file_name_,
                       nullptr, false, base.maf_, base.indilst_name_, base.snplst_name_, base.problst_name_,
                       base.b_flag_, base.p_hetero_, base.ld_prune_, base.m_hetero_, base.opt_hetero_,
                       base.indilst2remove_, base.snplst2exclde_, base.problst2exclde_, base.p_smr_, base.ref_snp_,
                       base.heidioff_flag_, base.heidiskipthresh_, base.cis_itvl_, base.genelist_name_, base.chr_,
                       base.prbchr_, base.prbname_, base.fromprbname_, base.toprbname_, base.prb_wind_,
                       base.fromprbkb_, base.toprbkb_, base.prbwind_flag_, base.genename_, base.snpchr_, base.snprs_,
                       base.fromsnprs_, base.tosnprs_, base.snp_wind_, base.fromsnpkb_, base.tosnpkb_,
                       base.snpwind_flag_, base.cis_flag_, request.setlst_name_, request.gene_anno_name_,
                       request.set_wind_, base.ld_min_, base.threshpsmrest_, base.sampleoverlap_, base.pmecs_,
                       base.minsnpcor_, request.ld_prune_multi_, base.diff_freq_, base.diff_freq_ratio_,
                       request.enable_gwas_comments_, base.out_file_name_, base.runtime_, base.analysis_options_);
}

void smr_multiple_snp_v2(const MultiSmrRequest& request) {
  const SmrRequest& base = request.base_;
  auto start_mem = get_memory_usage();

  // flags check
  if (base.gwas_file_name_ == nullptr)
    throw std::runtime_error("Error: please input GWAS summary data for SMR analysis by the flag --gwas-summary.");
  if (request.eqtllist_index_ == 0)
    throw std::runtime_error("Error: please input eQTL list index for SMR analysis by the flag --beqtl-list-index.");
  if (base.ld_min_ > base.ld_prune_) {
    printf("ERROR: --ld-min %f is larger than --ld-top %f.\n", base.ld_min_, base.ld_prune_);
    exit(EXIT_FAILURE);
  }

  GwasData gdata;
  MappedFile shared_besd_mapped;

  // read GWAS
  read_gwas_data(&gdata, base.gwas_file_name_, request.enable_gwas_comments_);

  std::string line;
  std::string qtl_name, qtl_data, qtl_chr;
  std::ifstream qtl_list_in(request.eqtllist_file_name_);
  int linenum = 1;
  while (std::getline(qtl_list_in, line)) {
    // `qtl_index` starts from 1.
    if (request.eqtllist_index_ == linenum++) {
      std::istringstream iss(line);
      iss >> qtl_name >> qtl_data >> qtl_chr;
      break;
    }
  }

  spdlog::info("qtl_name: {}, qtl_data: {}, qtl_chr: {}", qtl_name, qtl_data, qtl_chr);

  const bool chr_specific_qtl = qtl_chr == "TRUE";

  if (!chr_specific_qtl) {
    std::string besd_filename = qtl_data + ".besd";
    shared_besd_mapped = mmap_file(besd_filename.c_str());
  }

  for (int i = 1; i <= 22; ++i) {
    std::string qtl_basename = qtl_data;
    MappedFile besd_mapped;
    if (chr_specific_qtl) {
      qtl_basename = qtl_data + std::to_string(i);
      std::string besd_filename = qtl_basename + ".besd";
      besd_mapped = mmap_file(besd_filename.c_str());
    } else {
      besd_mapped = shared_besd_mapped;
    }

    std::string bld_filename;
    if (base.bld_file_name_) {
      const std::string per_chromosome_bld = std::string(base.bld_file_name_) + std::to_string(i);
      if (chr_specific_qtl || std::ifstream(per_chromosome_bld + ".esi").good()) {
        bld_filename = per_chromosome_bld;
      } else {
        bld_filename = base.bld_file_name_;
      }
    }

    std::string out_filename(base.out_file_name_);
    out_filename += ("_" + qtl_name + "_chr" + std::to_string(i));

    try {
      smr_multiple_snp_for_each_chr(
          out_filename.c_str(), base.b_file_name_, base.bld_file_name_ ? bld_filename.c_str() : nullptr, gdata,
          qtl_basename.c_str(), besd_mapped, base.maf_, base.indilst_name_, base.snplst_name_, base.problst_name_,
          base.b_flag_, base.p_hetero_, base.ld_prune_, base.m_hetero_, base.opt_hetero_, base.indilst2remove_,
          base.snplst2exclde_, base.problst2exclde_, base.p_smr_, base.ref_snp_, base.heidioff_flag_,
          base.heidiskipthresh_, base.cis_itvl_, base.genelist_name_, base.chr_, base.prbchr_, base.prbname_,
          base.fromprbname_, base.toprbname_, base.prb_wind_, base.fromprbkb_, base.toprbkb_, base.prbwind_flag_,
          base.genename_, base.snpchr_, base.snprs_, base.fromsnprs_, base.tosnprs_, base.snp_wind_, base.fromsnpkb_,
          base.tosnpkb_, base.snpwind_flag_, base.cis_flag_, request.setlst_name_, request.gene_anno_name_,
          request.set_wind_, base.ld_min_, base.threshpsmrest_, base.sampleoverlap_, base.pmecs_, base.minsnpcor_,
          request.ld_prune_multi_, base.diff_freq_, base.diff_freq_ratio_, request.enable_gwas_comments_,
          base.out_file_name_, base.runtime_, base.analysis_options_);
    } catch (const std::exception& e) {
      std::cerr << "Error, exception: " << e.what() << std::endl;
    }

    if (chr_specific_qtl) {
      besd_mapped.unmap();
    }
  }

  spdlog::info("max memory used: {} bytes", get_memory_usage() - start_mem);
}

}  // namespace smr
