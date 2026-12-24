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

void smr_multiple_snp(char* outFileName, char* bFileName, char* bldFileName, char* gwasFileName, char* eqtlFileName,
                     double maf, char* indilstName, char* snplstName, char* problstName, bool bFlag, double p_hetero,
                     double ld_top, int m_hetero, int opt_hetero, char* indilst2remove, char* snplst2exclde,
                     char* problst2exclde, double p_smr, char* refSNP, bool heidioffFlag, double heidiskipthresh,
                     int cis_itvl, char* genelistName, int chr, int prbchr, char* prbname, char* fromprbname,
                     char* toprbname, int prbWind, int fromprbkb, int toprbkb, bool prbwindFlag, char* genename,
                     int snpchr, char* snprs, char* fromsnprs, char* tosnprs, int snpWind, int fromsnpkb, int tosnpkb,
                     bool snpwindFlag, bool cis_flag, char* setlstName, char* geneAnnoFileName, int expanWind,
                     double ld_min, double threshpsmrest, bool sampleoverlap, double pmecs, int minCor,
                     double ld_top_multi, double afthresh, double percenthresh, bool enableGwasComments, const RuntimeContext& runtime, const AnalysisOptions& analysis_options) {
  if (gwasFileName == nullptr)
    throw std::runtime_error("Error: please input GWAS summary data for SMR analysis by the flag --gwas-summary.");

  GwasData gdata;

  long int readGwasStart = time(nullptr);

  read_gwas_data(&gdata, gwasFileName, enableGwasComments);

  long int readGwasEnd = time(nullptr);
  long int readGwasUsed = readGwasEnd - readGwasStart;
  std::cout << "read gwas computation time:" << readGwasUsed << std::endl;

  smr_multiple_snp_core(gdata, outFileName, bFileName, bldFileName, eqtlFileName, nullptr, false, maf, indilstName,
                       snplstName, problstName, bFlag, p_hetero, ld_top, m_hetero, opt_hetero, indilst2remove,
                       snplst2exclde, problst2exclde, p_smr, refSNP, heidioffFlag, heidiskipthresh, cis_itvl,
                       genelistName, chr, prbchr, prbname, fromprbname, toprbname, prbWind, fromprbkb, toprbkb,
                       prbwindFlag, genename, snpchr, snprs, fromsnprs, tosnprs, snpWind, fromsnpkb, tosnpkb,
                       snpwindFlag, cis_flag, setlstName, geneAnnoFileName, expanWind, ld_min, threshpsmrest,
                       sampleoverlap, pmecs, minCor, ld_top_multi, afthresh, percenthresh, enableGwasComments,
                       outFileName, runtime, analysis_options);
}

void smr_multiple_snp_v2(char* outFileName, char* bFileName, char* bldFileName, char* gwasFileName,
                        char* qtllistFileName, int qtl_index, double maf, char* indilstName, char* snplstName,
                        char* problstName, bool bFlag, double p_hetero, double ld_top, int m_hetero, int opt_hetero,
                        char* indilst2remove, char* snplst2exclde, char* problst2exclde, double p_smr, char* refSNP,
                        bool heidioffFlag, double heidiskipthresh, int cis_itvl, char* genelistName, int chr,
                        int prbchr, char* prbname, char* fromprbname, char* toprbname, int prbWind, int fromprbkb,
                        int toprbkb, bool prbwindFlag, char* genename, int snpchr, char* snprs, char* fromsnprs,
                        char* tosnprs, int snpWind, int fromsnpkb, int tosnpkb, bool snpwindFlag, bool cis_flag,
                        char* setlstName, char* geneAnnoFileName, int expanWind, double ld_min, double threshpsmrest,
                        bool sampleoverlap, double pmecs, int minCor, double ld_top_multi, double afthresh,
                        double percenthresh, bool enableGwasComments, const RuntimeContext& runtime, const AnalysisOptions& analysis_options) {
  auto start_mem = get_memory_usage();

  // flags check
  if (gwasFileName == nullptr)
    throw std::runtime_error("Error: please input GWAS summary data for SMR analysis by the flag --gwas-summary.");
  if (qtl_index == 0)
    throw std::runtime_error("Error: please input eQTL list index for SMR analysis by the flag --beqtl-list-index.");
  if (ld_min > ld_top) {
    printf("ERROR: --ld-min %f is larger than --ld-top %f.\n", ld_min, ld_top);
    exit(EXIT_FAILURE);
  }

  GwasData gdata;
  MappedFile shared_besd_mapped;

  // read GWAS
  read_gwas_data(&gdata, gwasFileName, enableGwasComments);

  std::string line;
  std::string qtl_name, qtl_data, qtl_chr;
  std::ifstream qtl_list_in(qtllistFileName);
  int linenum = 1;
  while (std::getline(qtl_list_in, line)) {
    // `qtl_index` starts from 1.
    if (qtl_index == linenum++) {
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
    if (bldFileName) {
      const std::string per_chromosome_bld = std::string(bldFileName) + std::to_string(i);
      if (chr_specific_qtl || std::ifstream(per_chromosome_bld + ".esi").good()) {
        bld_filename = per_chromosome_bld;
      } else {
        bld_filename = bldFileName;
      }
    }

    std::string out_filename(outFileName);
    out_filename += ("_" + qtl_name + "_chr" + std::to_string(i));

    try {
      smr_multiple_snp_for_each_chr(
          out_filename.c_str(), bFileName, bldFileName ? bld_filename.c_str() : nullptr, gdata, qtl_basename.c_str(),
          besd_mapped, maf, indilstName, snplstName, problstName, bFlag, p_hetero, ld_top, m_hetero, opt_hetero,
          indilst2remove, snplst2exclde, problst2exclde, p_smr, refSNP, heidioffFlag, heidiskipthresh, cis_itvl,
          genelistName, chr, prbchr, prbname, fromprbname, toprbname, prbWind, fromprbkb, toprbkb, prbwindFlag,
          genename, snpchr, snprs, fromsnprs, tosnprs, snpWind, fromsnpkb, tosnpkb, snpwindFlag, cis_flag, setlstName,
          geneAnnoFileName, expanWind, ld_min, threshpsmrest, sampleoverlap, pmecs, minCor, ld_top_multi, afthresh,
          percenthresh, enableGwasComments, outFileName, runtime, analysis_options);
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
