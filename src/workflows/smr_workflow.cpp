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

#include "SMR_data.hpp"
#include "analysis/analysis_options.hpp"
#include "analysis/smr/smr_analysis.hpp"
#include "error_codes.hpp"
#include "infra/comm_func.hpp"
#include "infra/mmap_read.hpp"
#include "infra/runtime_context.hpp"

using namespace comm_func;

namespace smr {

void run_smr(char* outFileName, char* bFileName, char* bldFileName, char* gwasFileName, char* eqtlFileName, double maf,
         char* indilstName, char* snplstName, char* problstName, bool bFlag, double p_hetero, double ld_top,
         int m_hetero, int opt_hetero, char* indilst2remove, char* snplst2exclde, char* problst2exclde, double p_smr,
         char* refSNP, bool heidioffFlag, double heidiskipthresh, int cis_itvl, char* genelistName, int chr, int prbchr,
         const char* prbname, char* fromprbname, char* toprbname, int prbWind, int fromprbkb, int toprbkb,
         bool prbwindFlag, char* genename, int snpchr, char* snprs, char* fromsnprs, char* tosnprs, int snpWind,
         int fromsnpkb, int tosnpkb, bool snpwindFlag, bool cis_flag, double threshpsmrest, bool new_het_mth, bool opt,
         char* prbseqregion, double ld_min, bool sampleoverlap, double pmecs, int minCor, char* targetsnpproblstName,
         char* snpproblstName, double afthresh, double percenthresh, const RuntimeContext& runtime, const AnalysisOptions& analysis_options) {
  if (ld_min > ld_top) {
    printf("ERROR: --ld-min %f is larger than --ld-top %f.\n", ld_min, ld_top);
    exit(EXIT_FAILURE);
  }
  if (refSNP && targetsnpproblstName) {
    printf("ERROR: --target-snp and --extract-target-snp-probe both found in your command. please disable one.\n");
    exit(EXIT_FAILURE);
  }
  if (snpproblstName && targetsnpproblstName) {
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

  if (!heidioffFlag && bFileName == nullptr && bldFileName == nullptr)
    throw std::runtime_error(
        "ERROR: please input Plink file or LD file for the SMR analysis using the flag --bfile or --bld.");
  if (gwasFileName == nullptr)
    throw std::runtime_error(
        "ERROR: please input GWAS summary data for the SMR analysis using the flag --gwas-summary.");
  if (eqtlFileName == nullptr)
    throw std::runtime_error(
        "ERROR: please input eQTL summary data for the SMR analysis using the flag --eqtl-summary.");

  read_gwas_data(&gdata, gwasFileName);
  read_esi_file(&esdata, std::string(eqtlFileName) + ".esi");
  esi_man(&esdata, snplstName, chr, snpchr, snprs, fromsnprs, tosnprs, snpWind, fromsnpkb, tosnpkb, snpwindFlag, false,
          cis_itvl, prbname);
  if (snplst2exclde != nullptr) exclude_eqtl_snp(&esdata, snplst2exclde);
  if (!heidioffFlag) {
    if (bFileName) {
      read_fam_file(&bdata, std::string(bFileName) + ".fam");
      if (indilstName != nullptr) keep_indi(&bdata, indilstName);
      if (indilst2remove != nullptr) remove_indi(&bdata, indilst2remove);
      read_bim_file(&bdata, std::string(bFileName) + ".bim");
      if (snplstName != nullptr) extract_snp(&bdata, snplstName);
      if (snplst2exclde != nullptr) exclude_snp(&bdata, snplst2exclde);
      allele_check(&bdata, &gdata, &esdata);
      read_bed_file(&bdata, std::string(bFileName) + ".bed");
      if (bdata.mu_.empty()) calcu_mu(&bdata);
      if (maf > 0) {
        filter_snp_maf(&bdata, maf);
        update_geIndx(&bdata, &gdata, &esdata);
      }
      if (analysis_options.force_freq_check_) {
        double prop = freq_check(&bdata, &gdata, &esdata, afthresh, percenthresh, outFileName);
        if (prop > percenthresh) {
          printf(
              "ERROR: the analysis stopped because more than %0.2f%% of the SNPs were removed by the allele frequency "
              "difference check. You can change the proportion threshold by the flag --diff-freq-prop.\n",
              100 * percenthresh);
          exit(EXIT_FAILURE);
        }
      }

    } else {
      char inputname[FNAMESIZE];
      memcpy(inputname, bldFileName, strlen(bldFileName) + 1);
      char* suffix = inputname + strlen(bldFileName);
      memcpy(suffix, ".esi", 5);
      read_ld_esi_file(&ldinfo, inputname);
      ld_esi_man(&ldinfo, snplstName, snplst2exclde, chr, snprs, fromsnprs, tosnprs, snpWind, false, fromsnpkb, tosnpkb,
                 nullptr);
      if (ldinfo.esi_include_.size() == 0) {
        printf("Error: no SNP included.\n");
        exit(EXIT_FAILURE);
      }
      allele_check(&ldinfo, &gdata, &esdata, maf, afthresh, percenthresh);
      memcpy(suffix, ".bld", 5);
      std::vector<int> headers;
      headers.resize(RESERVEDUNITS);
      bld = fopen(inputname, "rb");
      if (bld == nullptr) {
        printf("Error: can't open file %s.\n", inputname);
        exit(EXIT_FAILURE);
      }
      if (fread(&headers[0], sizeof(int), RESERVEDUNITS, bld) != RESERVEDUNITS) {
        printf("ERROR: File %s read failed!\n", inputname);
        exit(EXIT_FAILURE);
      }
      int indicator = headers[0];
      if (indicator == 0) printf("\nReading ld r from binary file %s...\n", inputname);
      else printf("\nReading ld r-squared from binary file %s...\n", inputname);
      std::uint64_t valnum = readuint64(bld), colNum = ldinfo.snp_num_ + 1;
      std::uint64_t cur_pos = ftell(bld);
      fseek(bld, 0L, SEEK_END);
      std::uint64_t size_file = ftell(bld);
      fseek(bld, cur_pos, SEEK_SET);
      if (size_file - (RESERVEDUNITS * sizeof(int) + sizeof(std::uint64_t) + colNum * sizeof(std::uint64_t) +
                       valnum * sizeof(float)) !=
          0) {
        printf("ERROR: File %s is broken!\n", inputname);
        exit(EXIT_FAILURE);
      }
      ldinfo.cols_.resize(colNum);
      fread(&ldinfo.cols_[0], sizeof(std::uint64_t), colNum, bld);
      ldinfo.bld_mapped_ = mmap_file(inputname);
    }
  } else {
    allele_check(&gdata, &esdata);
    if (analysis_options.force_freq_check_) {
      double prop = freq_check(&gdata, &esdata, afthresh, percenthresh, outFileName);
      if (prop > percenthresh) {
        printf(
            "ERROR: the analysis stopped because more than %0.2f%% of the SNPs were removed by the allele frequency "
            "difference check. You can change the proportion threshold by the flag --diff-freq-prop.\n",
            100 * percenthresh);
        exit(EXIT_FAILURE);
      }
    }
  }
  update_gwas(&gdata);

  std::cout << "Reading eQTL summary data..." << std::endl;
  read_epi_file(&esdata, std::string(eqtlFileName) + ".epi");
  if (prbseqregion != nullptr) {
    read_epistartend(&esdata, prbseqregion);
  }
  epi_man(&esdata, problstName, genelistName, chr, prbchr, prbname, fromprbname, toprbname, prbWind, fromprbkb, toprbkb,
          prbwindFlag, genename);
  if (targetsnpproblstName) {
    targetLstflg = true;
    extract_targets(&esdata, targetsnpproblstName, prb_snp);
  }
  if (snpproblstName) extract_targets(&esdata, snpproblstName, prb_snp);

  if (problst2exclde != nullptr) exclude_prob(&esdata, problst2exclde);
  read_besd_file(&esdata, std::string(eqtlFileName) + ".besd");
  if (esdata.rowid_.empty() && esdata.bxz_.empty()) {
    printf("ERROR: no data are included in the analysis.\n");
    exit(ERROR_EQTL_NO_DATA);
  }

  std::vector<SmrResult> smrrlts;
  if (bFileName)
    smr_heidi_func(smrrlts, outFileName, &bdata, &gdata, &esdata, cis_itvl, heidioffFlag, heidiskipthresh, refSNP,
                   p_hetero, ld_top, m_hetero, p_smr, threshpsmrest, new_het_mth, opt, ld_min, opt_hetero,
                   sampleoverlap, pmecs, minCor, prb_snp, targetLstflg, runtime, analysis_options);
  else {
    smr_heidi_func(smrrlts, outFileName, &ldinfo, bld, &gdata, &esdata, cis_itvl, heidioffFlag, heidiskipthresh, refSNP,
                   p_hetero, ld_top, m_hetero, p_smr, threshpsmrest, new_het_mth, opt, ld_min, opt_hetero,
                   sampleoverlap, pmecs, minCor, prb_snp, targetLstflg, runtime, analysis_options);
    if (bld) {
      fclose(bld);
    }
  }
}

}  // namespace smr
