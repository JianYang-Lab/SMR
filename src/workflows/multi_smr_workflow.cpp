#include "workflows/multi_smr_workflow.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <ctime>
#include <fstream>
#include <iostream>
#include <optional>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include <spdlog/spdlog.h>

#include "analysis/heidi/heidi_test.hpp"
#include "analysis/heidi/ld_covariance.hpp"
#include "analysis/multi_smr.h"
#include "analysis/smr/smr_analysis.hpp"
#include "analysis/smr/smr_workspace.hpp"
#include "analysis/smr/wald_ratio.hpp"
#include "analysis/analysis_options.hpp"
#include "reporting/multi_smr_report.hpp"
#include "data/besd/reader.h"
#include "data/genotype/bed_file.hpp"
#include "data/genotype/ld_matrix.hpp"
#include "data/summary/annotation.h"
#include "data/summary/epi_esi_reader.hpp"
#include "data/summary/gwas_reader.hpp"
#include "data/summary/qc_filter.hpp"
#include "error_codes.hpp"
#include "infra/comm_func.hpp"
#include "infra/runtime_context.hpp"
#include "infra/distributions.hpp"
#include "infra/string_utils.hpp"
#include "infra/mmap_read.hpp"
#include "infra/perf_timer.hpp"
#include "linalg/DenseSolvers.h"
#include "linalg/ExecutionContext.hpp"

using namespace comm_func;
using namespace distributions;
using namespace string_utils;

namespace smr {

void smr_multiple_snp_core(
    GwasData& gdata, const char* outFileName, char* bFileName, const char* bldFileName, const char* eqtlFileName,
    const MappedFile* besd_mapped, bool perf_trace, double maf, char* indilstName, char* snplstName, char* problstName,
    bool bFlag, double p_hetero, double ld_top, int m_hetero, int opt_hetero, char* indilst2remove, char* snplst2exclde,
    char* problst2exclde, double p_smr, char* refSNP, bool heidioffFlag, double heidiskipthresh, int cis_itvl,
    char* genelistName, int chr, int prbchr, char* prbname, char* fromprbname, char* toprbname, int prbWind,
    int fromprbkb, int toprbkb, bool prbwindFlag, char* genename, int snpchr, char* snprs, char* fromsnprs,
    char* tosnprs, int snpWind, int fromsnpkb, int tosnpkb, bool snpwindFlag, bool cis_flag, char* setlstName,
    char* geneAnnoFileName, int expanWind, double ld_min, double threshpsmrest, bool sampleoverlap, double pmecs,
    int minCor, double ld_top_multi, double afthresh, double percenthresh, bool enableGwasComments,
    const char* freq_check_out_file_name, const RuntimeContext& runtime, const AnalysisOptions& analysis_options) {
  double theta = 0;
  setNbThreads(runtime.num_threads_);

  BedData bdata;
  LdData ldinfo;
  FILE* bld = nullptr;
  EqtlData esdata;
  double threshold = chi_val(1, p_hetero);
  if (ld_min > ld_top) {
    printf("ERROR: --ld-min %f is larger than --ld-top %f.\n", ld_min, ld_top);
    exit(EXIT_FAILURE);
  }

  long int readEsiStart = time(nullptr);

  if (snpchr != 0) {
    read_esi_file_by_chr(&esdata, std::string(eqtlFileName) + ".esi", snpchr);
  } else {
    read_esi_file(&esdata, std::string(eqtlFileName) + ".esi");
  }

  long int readEsiEnd = time(nullptr);
  long int readEsiUsed = readEsiEnd - readEsiStart;
  std::cout << "read esi computation time:" << readEsiUsed << std::endl;

  esi_man(&esdata, snplstName, chr, snpchr, snprs, fromsnprs, tosnprs, snpWind, fromsnpkb, tosnpkb, snpwindFlag, false,
          cis_itvl, prbname);
  if (snplst2exclde != nullptr) exclude_eqtl_snp(&esdata, snplst2exclde);

  // 记录当前chr，用于后面过滤probe

  std::optional<PerfTimer> perf_timer;
  if (perf_trace) perf_timer.emplace(__FUNCTION__);

  if (bFileName) {
    long int readBFileStart = time(nullptr);

    read_fam_file(&bdata, std::string(bFileName) + ".fam");
    if (indilstName != nullptr) keep_indi(&bdata, indilstName);
    if (indilst2remove != nullptr) remove_indi(&bdata, indilst2remove);

    long int readFamEnd = time(nullptr);
    long int readFamUsed = readFamEnd - readBFileStart;
    std::cout << "read fam computation time:" << readFamUsed << std::endl;

    read_bim_file(&bdata, std::string(bFileName) + ".bim");
    if (snplstName != nullptr) extract_snp(&bdata, snplstName);
    if (snplst2exclde != nullptr) exclude_snp(&bdata, snplst2exclde);

    long int readBimEnd = time(nullptr);
    long int readBimUsed = readBimEnd - readFamEnd;
    std::cout << "read bim computation time:" << readBimUsed << std::endl;

    allele_check(&bdata, &gdata, &esdata);

    long int alleleCheckEnd = time(nullptr);
    long int alleleCheckUsed = alleleCheckEnd - readBimEnd;
    std::cout << "allele check computation time:" << alleleCheckUsed << std::endl;

    read_bed_file(&bdata, std::string(bFileName) + ".bed");

    long int readBedEnd = time(nullptr);
    long int readBedUsed = readBedEnd - alleleCheckEnd;
    std::cout << "read bed computation time:" << readBedUsed << std::endl;

    if (bdata.mu_.empty()) calcu_mu(&bdata);

    long int calcumuEnd = time(nullptr);
    long int calcumuUsed = calcumuEnd - readBedEnd;
    std::cout << "calcumu computation time:" << calcumuUsed << std::endl;

    if (maf > 0) {
      filter_snp_maf(&bdata, maf);
      update_geIndx(&bdata, &gdata, &esdata);
    }
    if (analysis_options.force_freq_check_) {
      double prop = freq_check(&bdata, &gdata, &esdata, afthresh, percenthresh, freq_check_out_file_name);
      if (prop > percenthresh) {
        printf(
            "ERROR: the analysis stopped because more than %0.2f%% of the SNPs were removed by the allele frequency "
            "difference check. You can change the proportion threshold by the flag --diff-freq-prop.\n",
            100 * percenthresh);
        exit(EXIT_FAILURE);
      }
    }

    long int readBFileEnd = time(nullptr);
    long int bFileTimeUsed = readBFileEnd - readBFileStart;
    std::cout << "read bfile computation time:" << bFileTimeUsed << std::endl;

  } else {
    // Read "<inputname>.esi" and "<inputname>.bld"

    char inputname[FNAMESIZE];
    memcpy(inputname, bldFileName, strlen(bldFileName) + 1);
    char* suffix = inputname + strlen(bldFileName);
    memcpy(suffix, ".esi", 5);
    read_ld_esi_file(&ldinfo, inputname);
    if (perf_timer) perf_timer->elapsed("read ld esifile");
    ld_esi_man(&ldinfo, snplstName, snplst2exclde, chr, snprs, fromsnprs, tosnprs, snpWind, false, fromsnpkb, tosnpkb,
               nullptr);
    bdata.chr_ = ldinfo.esi_chr_;
    bdata.bp_ = ldinfo.esi_bp_;
    for (int snp_index : ldinfo.esi_include_) {
      bdata.snp_name_map_.emplace(ldinfo.esi_rs_[snp_index], snp_index);
    }
    if (ldinfo.esi_include_.size() == 0) {
      printf("Error: no SNP included.\n");
      exit(EXIT_FAILURE);
    }
    allele_check(&ldinfo, &gdata, &esdata, maf, afthresh, percenthresh);
    if (perf_timer) perf_timer->elapsed("allele check");

    memcpy(suffix, ".bld", 5);
    bld = fopen(inputname, "rb");
    if (bld == nullptr) {
      printf("Error: can't open file %s.\n", inputname);
      exit(EXIT_FAILURE);
    }
    const BldHeader header = read_bld_header(bld);
    if (header.fields_read_ < 1) {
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

  update_gwas(&gdata);

  long int readeQTLStart = time(nullptr);

  std::cout << "Reading eQTL summary data..." << std::endl;
  read_epi_file(&esdata, std::string(eqtlFileName) + ".epi");

  if (perf_timer) perf_timer->elapsed("read epi file");

  epi_man(&esdata, problstName, genelistName, chr, prbchr, prbname, fromprbname, toprbname, prbWind, fromprbkb, toprbkb,
          prbwindFlag, genename);

  if (problst2exclde != nullptr) exclude_prob(&esdata, problst2exclde);
  if (besd_mapped != nullptr) {
    read_besd_file_mmap(&esdata, *besd_mapped);
  } else {
    read_besd_file(&esdata, std::string(eqtlFileName) + ".besd");
  }

  if (perf_timer) perf_timer->elapsed("read besd file");

  if (esdata.rowid_.empty() && esdata.bxz_.empty()) {
    printf("No data included from %s in the analysis.\n", eqtlFileName);
    exit(ERROR_EQTL_NO_DATA);
  }

  long int readeQTLEnd = time(nullptr);
  long int readeQTLUsed = readeQTLEnd - readeQTLStart;

  std::cout << "read eQTL computation time:" << readeQTLUsed << std::endl;

  std::vector<std::string> set_name;
  std::vector<std::vector<std::string>> snpset;
  std::vector<int> gene_chr, gene_bp1, gene_bp2;
  if (setlstName != nullptr) sbat_read_snpset(&bdata, setlstName, set_name, gene_chr, gene_bp1, gene_bp2, snpset);
  else if (geneAnnoFileName != nullptr) read_geneAnno(geneAnnoFileName, set_name, gene_chr, gene_bp1, gene_bp2);

  unsigned int probNum = esdata.prob_num_;

  std::cout << std::endl << "Performing multi-SNP based SMR analysis..... " << std::endl;
  float progr0 = 0.0, progr1;
  progress_print(progr0);

  cis_itvl = cis_itvl * 1000;
  if (expanWind != -9) {
    expanWind = expanWind * 1000;
    if (expanWind > cis_itvl) {
      cis_itvl = expanWind;
      printf("Cis-region window size is extended to %dKb.\n", cis_itvl);
    }
  }

  std::string setlstfile = std::string(outFileName) + ".snps4msmr.list";
  FILE* setlst = nullptr;
  setlst = fopen(setlstfile.c_str(), "w");
  if (!(setlst)) {
    printf("Open error %s\n", setlstfile.c_str());
    exit(1);
  }

  std::string genelstfile = std::string(outFileName) + ".prbregion4msmr.list";
  FILE* glst = nullptr;
  glst = fopen(genelstfile.c_str(), "w");
  if (!(glst)) {
    printf("Open error %s\n", genelstfile.c_str());
    exit(1);
  }

  std::string smrfile = std::string(outFileName) + ".msmr";
  FILE* smr = nullptr;
  smr = fopen(smrfile.c_str(), "w");
  if (!(smr)) {
    printf("Open error %s\n", smrfile.c_str());
    exit(1);
  }

  std::string outstr = make_multi_smr_report_header();
  fputs(outstr.c_str(), smr);
  long write_count = 0;
  std::unordered_map<std::string, int>::iterator iter;
  SmrWorkspace smrwk;

  long int calSMRStart = time(nullptr);

  if (!set_name.empty()) {
    // gene list based or set list based
    for (int ii = 0; ii < set_name.size(); ii++) {
      progr1 = 1.0 * ii / set_name.size();
      if (progr1 - progr0 - 0.05 > 1e-6 || ii + 1 == set_name.size()) {
        if (ii + 1 == probNum) progr1 = 1.0;
        progress_print(progr1);
        progr0 = progr1;
      }

      int probebp = -9;
      int probechr = gene_chr[ii];
      std::string probename = set_name[ii];
      std::string probegene = "";

      printf("\nInitiating the workspace of probe %s for multi-SNP SMR analysis....\n", set_name[ii].c_str());
      init_smr_wk(&smrwk);
      iter = esdata.probe_name_map_.find(set_name[ii]);
      if (iter == esdata.probe_name_map_.end()) {
        printf("%s is not found in BESD file.\n", set_name[ii].c_str());
        continue;
      } else {
        smrwk.cur_prbidx_ = iter->second;
        if (gene_chr[ii] != esdata.epi_chr_[iter->second]) {
          printf("Error: Inconsistency of probe chromosome of probe %s in the BESD file and the set file.\n",
                 set_name[ii].c_str());
          printf("Currently this software only supports multi-SNP SMR analysis for the cis-region.\n");
          exit(EXIT_FAILURE);
        } else {
          smrwk.cur_chr_ = gene_chr[ii];
          probebp = esdata.epi_bp_[iter->second];
          probegene = esdata.epi_gene_[iter->second];
        }
      }

      int lowerbp = gene_bp1[ii];
      int upperbp = gene_bp2[ii];
      long maxid;
      if (bFileName) {
        maxid = fill_smr_wk(&bdata, &gdata, &esdata, &smrwk, refSNP, lowerbp, upperbp, heidioffFlag);
      } else {
        maxid = fill_smr_wk_bounds(&ldinfo, &gdata, &esdata, &smrwk, refSNP, lowerbp, upperbp, heidioffFlag);
      }

      if (refSNP != nullptr && maxid == -9) continue;  // heidi SNP is not in selected SNPs
      if (smrwk.bxz_.size() == 0) continue;

      std::vector<std::uint32_t> slctId;
      std::vector<int> slct_bpsnp, slct_snpchr;
      std::vector<double> slct_bxz, slct_sexz, slct_byz, slct_seyz, slct_zsxz, slct_zxz, slct_pyz,
          slct_freq;  // slct_zsxz,slct_zxz would be removed one of them
      std::vector<std::string> slct_snpName, slct_a1, slct_a2;
      long slct_maxid;
      if (snpset.size() == 0) {
        // gene list
        slctId.swap(smrwk.cur_id_);
        slct_bxz.swap(smrwk.bxz_);
        slct_sexz.swap(smrwk.sexz_);
        slct_byz.swap(smrwk.byz_);
        slct_seyz.swap(smrwk.seyz_);
        slct_snpName.swap(smrwk.rs_);
        slct_bpsnp.swap(smrwk.bpsnp_);
        slct_snpchr.swap(smrwk.snpchrom_);
        slct_a1.swap(smrwk.allele1_);
        slct_a2.swap(smrwk.allele2_);
        slct_freq.swap(smrwk.freq_);
        slct_zxz.swap(smrwk.zxz_);
        slct_pyz.swap(smrwk.pyz_);

      } else {
        // set list
        std::vector<int> matchidx;
        match_only(snpset[ii], smrwk.rs_, matchidx);
        if (refSNP != nullptr && std::find(matchidx.begin(), matchidx.end(), maxid) == matchidx.end()) continue;

        for (int j : matchidx) {
          slctId.push_back(smrwk.cur_id_[j]);
          slct_bxz.push_back(smrwk.bxz_[j]);
          slct_sexz.push_back(smrwk.sexz_[j]);
          slct_byz.push_back(smrwk.byz_[j]);
          slct_seyz.push_back(smrwk.seyz_[j]);
          slct_snpName.push_back(smrwk.rs_[j]);
          slct_pyz.push_back(smrwk.pyz_[j]);
          slct_zxz.push_back(smrwk.zxz_[j]);
          slct_bpsnp.push_back(smrwk.bpsnp_[j]);
          slct_snpchr.push_back(smrwk.snpchrom_[j]);
          slct_a1.push_back(smrwk.allele1_[j]);
          slct_a2.push_back(smrwk.allele2_[j]);
          slct_freq.push_back(smrwk.freq_[j]);
        }
        if (refSNP != nullptr) {
          auto ref_position = std::find(matchidx.begin(), matchidx.end(), maxid);
          if (ref_position == matchidx.end()) continue;
          maxid = std::distance(matchidx.begin(), ref_position);
        }
      }

      Map<VectorXd> ei_bxz(&slct_bxz[0], slct_bxz.size());
      Map<VectorXd> ei_sexz(&slct_sexz[0], slct_sexz.size());
      VectorXd zsxz;
      zsxz = ei_bxz.array() / ei_sexz.array();
      if (refSNP == nullptr) maxid = max_abs_id(zsxz);
      std::string topsnpname = slct_snpName[maxid];
      slct_maxid = maxid;
      for (int j = 0; j < slct_bxz.size(); j++) slct_zsxz.push_back(zsxz(j));

      int out_raw_id = slctId[slct_maxid];
      double bxz_max = slct_bxz[slct_maxid];
      double sexz_max = slct_sexz[slct_maxid];
      double byz_max = slct_byz[slct_maxid];
      double seyz_max = slct_seyz[slct_maxid];
      const SmrEstimate smr_estimate = compute_smr_estimate(byz_max, seyz_max, bxz_max, sexz_max, 0.0, false);
      double bxy_max = smr_estimate.effect_;
      double sexy_max = smr_estimate.standard_error_;
      double zsxz_max = bxz_max / sexz_max;
      double zsyz_max = byz_max / seyz_max;
      double pxz_max = pchisq(zsxz_max * zsxz_max, 1);
      double pyz_max = pchisq(zsyz_max * zsyz_max, 1);
      double pxy_max = smr_estimate.p_value_;

      double set_pval_smr = -9;
      double set_pval_gwas = -9;
      double set_pval_eqtl = -9;
      std::vector<std::string> snp4msmr;
      int snp_count;
      if (bFileName) {
        snp_count = smr_setbased_test(&bdata, slctId, slct_bxz, slct_sexz, slct_byz, slct_seyz, p_smr, ld_top_multi,
                                      set_pval_smr, set_pval_gwas, set_pval_eqtl, snp4msmr, runtime.num_threads_);
      } else {
        snp_count = smr_setbased_test(&ldinfo, bld, &esdata, slctId, slct_bxz, slct_sexz, slct_byz, slct_seyz, p_smr,
                                      ld_top_multi, set_pval_smr, set_pval_gwas, set_pval_eqtl, snp4msmr, runtime.num_threads_);
      }
      if (snp_count == -9) continue;

      // output snp set list of MSMR test
      std::string setstr = probename + '\n';
      if (fputs_checked(setstr.c_str(), setlst)) {
        printf("ERROR: in writing file %s .\n", setlstfile.c_str());
        exit(EXIT_FAILURE);
      }
      for (const auto& j : snp4msmr) {
        setstr = j + '\n';
        if (fputs_checked(setstr.c_str(), setlst)) {
          printf("ERROR: in writing file %s .\n", setlstfile.c_str());
          exit(EXIT_FAILURE);
        }
      }
      setstr = "end\n";
      if (fputs_checked(setstr.c_str(), setlst)) {
        printf("ERROR: in writing file %s .\n", setlstfile.c_str());
        exit(EXIT_FAILURE);
      }
      // end of output

      // step6: HEIDI test

      long nsnp = -9;
      double pdev = -9;
      smrwk.cur_id_.swap(slctId);
      smrwk.bxz_.swap(slct_bxz);
      smrwk.sexz_.swap(slct_sexz);
      smrwk.byz_.swap(slct_byz);
      smrwk.seyz_.swap(slct_seyz);
      smrwk.rs_.swap(slct_snpName);
      smrwk.allele1_.swap(slct_a1);
      smrwk.allele2_.swap(slct_a2);
      smrwk.pyz_.swap(slct_pyz);
      smrwk.zxz_.swap(slct_zxz);
      smrwk.bpsnp_.swap(slct_bpsnp);
      smrwk.snpchrom_.swap(slct_snpchr);
      smrwk.freq_.swap(slct_freq);

      if (!heidioffFlag && pxy_max < heidiskipthresh) {
        printf("Conducting HEIDI test...\n");
        if (bFileName) {
          pdev = heidi_test_new(&bdata, &smrwk, ld_top, threshold, m_hetero, nsnp, ld_min, opt_hetero, sampleoverlap,
                                theta, runtime.num_threads_, analysis_options.max_num_ld_);
        } else {
          pdev = heidi_test_new(&ldinfo, bld, &smrwk, ld_top, threshold, m_hetero, nsnp, ld_min, opt_hetero,
                                sampleoverlap, theta, runtime.num_threads_, analysis_options.max_num_ld_);
        }
      } else {
        printf("skip HEIDI test for probe %s\n", probename.c_str());
      }

      MultiSmrReportRow report_row = {
          {probename, probechr, probegene, probebp, topsnpname, esdata.esi_chr_[out_raw_id], esdata.esi_bp_[out_raw_id],
           esdata.esi_allele1_[out_raw_id], esdata.esi_allele2_[out_raw_id],
           (bFileName ? bdata.mu_[bdata.include_[out_raw_id]] / 2 : smrwk.freq_[slct_maxid]), byz_max, seyz_max,
           pyz_max, bxz_max, sexz_max, pxz_max, bxy_max, sexy_max, pxy_max, pdev, nsnp},
          set_pval_smr};
      outstr = format_multi_smr_report_row(report_row);
      if (fputs_checked(outstr.c_str(), smr)) {
        printf("ERROR: in writing file %s .\n", smrfile.c_str());
        exit(EXIT_FAILURE);
      }
      write_count++;
    }
  } else {
    std::cout << "before probeNum, esdata.esi_include.size(): " << esdata.esi_include_.size() << std::endl;
    // top-SNP (/ ref-SNP) based
    for (int i = 0; i < probNum; i++) {
      progr1 = 1.0 * i / probNum;
      if (progr1 - progr0 - 0.05 > 1e-6 || i + 1 == probNum) {
        if (i + 1 == probNum) progr1 = 1.0;
        progress_print(progr1);
        progr0 = progr1;
      }

      int probebp = esdata.epi_bp_[i];
      int probechr = esdata.epi_chr_[i];

      std::string probename = esdata.epi_prb_id_[i];
      std::string probegene = esdata.epi_gene_[i];

      init_smr_wk(&smrwk);
      smrwk.cur_prbidx_ = i;
      // step1: get cis-eQTLs

      long maxid;
      if (bFileName) {
        maxid = fill_smr_wk(&bdata, &gdata, &esdata, &smrwk, refSNP, cis_itvl, heidioffFlag);
      } else {
        maxid = fill_smr_wk(&ldinfo, &gdata, &esdata, &smrwk, refSNP, cis_itvl, heidioffFlag);
      }

      // 打印curId

      if (refSNP != nullptr && maxid == -9) {
        printf("WARNING: can't find target SNP %s for probe %s.\n", refSNP, probename.c_str());
        continue;
      }  // ref heidi SNP is not in selected SNPs
      if (smrwk.bxz_.size() == 0) {
        continue;
      }
      // now if you sepcify reference SNP, maxid point to this SNP, otherwise maxid is -9

      // step2: get top-SNP
      Map<VectorXd> ei_bxz(&smrwk.bxz_[0], smrwk.bxz_.size());
      Map<VectorXd> ei_sexz(&smrwk.sexz_[0], smrwk.sexz_.size());
      VectorXd zsxz;
      zsxz = ei_bxz.array() / ei_sexz.array();
      if (refSNP == nullptr)
        maxid = max_abs_id(zsxz);  // now maxid point to the sig eQTL SNP or ref SNP in the new datastruct(not the raw).
      double pxz_val = pchisq(zsxz[maxid] * zsxz[maxid], 1);
      // double computing, consistency should be checked
      for (int tid = 0; tid < zsxz.size(); tid++) {
        if (fabs(zsxz(tid) - smrwk.zxz_[tid]) > 1e-3) {
          printf("ERROR: zxz not consistent %f vs %f. please report this.\n", zsxz(tid), smrwk.zxz_[tid]);
          exit(EXIT_FAILURE);
        }
      }
      std::string topsnpname = smrwk.rs_[maxid];
      if (refSNP == nullptr && pxz_val > p_smr) {
        continue;
      } else {
      }

      // step3: extract SNPs around the --set-wind around sig (or ref) SNP
      std::vector<std::uint32_t> slctId;
      std::vector<int> slct_bpsnp, slct_snpchr;
      std::vector<double> slct_bxz, slct_sexz, slct_byz, slct_seyz, slct_zsxz, slct_zxz, slct_pyz,
          slct_freq;  // slct_zsxz,slct_zxz would be removed one of them
      std::vector<std::string> slct_snpName, slct_a1, slct_a2;
      long slct_maxid = -9;
      if (expanWind != -9) {
        for (int j = 0; j < zsxz.size(); j++) {
          int maxid_bp = smrwk.bpsnp_[maxid];
          int tmplower = maxid_bp - expanWind > 0 ? maxid_bp - expanWind : 0;
          int tmpupper = maxid_bp + expanWind;
          if (smrwk.bpsnp_[j] >= tmplower && smrwk.bpsnp_[j] <= tmpupper) {
            slctId.push_back(smrwk.cur_id_[j]);  // for get X
            slct_bxz.push_back(smrwk.bxz_[j]);
            slct_sexz.push_back(smrwk.sexz_[j]);
            slct_byz.push_back(smrwk.byz_[j]);
            slct_seyz.push_back(smrwk.seyz_[j]);
            slct_zsxz.push_back(zsxz(j));
            slct_snpName.push_back(smrwk.rs_[j]);
            if (j == maxid) slct_maxid = slctId.size() - 1;
            slct_zxz.push_back(smrwk.zxz_[j]);
            slct_pyz.push_back(smrwk.pyz_[j]);
            slct_bpsnp.push_back(smrwk.bpsnp_[j]);
            slct_snpchr.push_back(smrwk.snpchrom_[j]);
            slct_a1.push_back(smrwk.allele1_[j]);
            slct_a2.push_back(smrwk.allele2_[j]);
            slct_freq.push_back(smrwk.freq_[j]);
          }
        }
      } else {
        slctId.swap(smrwk.cur_id_);
        slct_bxz.swap(smrwk.bxz_);
        slct_sexz.swap(smrwk.sexz_);
        slct_byz.swap(smrwk.byz_);
        slct_seyz.swap(smrwk.seyz_);
        slct_snpName.swap(smrwk.rs_);
        slct_maxid = maxid;
        for (int j = 0; j < slct_bxz.size(); j++) slct_zsxz.push_back(zsxz(j));
        slct_zxz.swap(smrwk.zxz_);
        slct_pyz.swap(smrwk.pyz_);
        slct_bpsnp.swap(smrwk.bpsnp_);
        slct_snpchr.swap(smrwk.snpchrom_);
        slct_a1.swap(smrwk.allele1_);
        slct_a2.swap(smrwk.allele2_);
        slct_freq.swap(smrwk.freq_);
      }

      int out_raw_id = slctId[slct_maxid];
      double bxz_max = slct_bxz[slct_maxid];
      double sexz_max = slct_sexz[slct_maxid];
      double byz_max = slct_byz[slct_maxid];
      double seyz_max = slct_seyz[slct_maxid];
      const SmrEstimate smr_estimate = compute_smr_estimate(byz_max, seyz_max, bxz_max, sexz_max, 0.0, false);
      double bxy_max = smr_estimate.effect_;
      double sexy_max = smr_estimate.standard_error_;
      double zsxz_max = bxz_max / sexz_max;
      double zsyz_max = byz_max / seyz_max;
      double pxz_max = pchisq(zsxz_max * zsxz_max, 1);
      double pyz_max = pchisq(zsyz_max * zsyz_max, 1);
      double pxy_max = smr_estimate.p_value_;

      double set_pval_smr = -9;
      double set_pval_gwas = -9;
      double set_pval_eqtl = -9;
      std::vector<std::string> snp4msmr;

      int snp_count;

      if (bFileName) {
        snp_count = smr_setbased_test(&bdata, slctId, slct_bxz, slct_sexz, slct_byz, slct_seyz, p_smr, ld_top_multi,
                                      set_pval_smr, set_pval_gwas, set_pval_eqtl, snp4msmr, runtime.num_threads_);
      } else {
        snp_count = smr_setbased_test(&ldinfo, bld, &esdata, slctId, slct_bxz, slct_sexz, slct_byz, slct_seyz, p_smr,
                                      ld_top_multi, set_pval_smr, set_pval_gwas, set_pval_eqtl, snp4msmr, runtime.num_threads_);
      }

      if (snp_count == -9) continue;
      // output snp set list
      std::string setstr = probename + '\n';
      if (fputs_checked(setstr.c_str(), setlst)) {
        printf("ERROR: in writing file %s .\n", setlstfile.c_str());
        exit(EXIT_FAILURE);
      }
      for (const auto& j : snp4msmr) {
        setstr = j + '\n';
        if (fputs_checked(setstr.c_str(), setlst)) {
          printf("ERROR: in writing file %s .\n", setlstfile.c_str());
          exit(EXIT_FAILURE);
        }
      }
      setstr = "end\n";
      if (fputs_checked(setstr.c_str(), setlst)) {
        printf("ERROR: in writing file %s .\n", setlstfile.c_str());
        exit(EXIT_FAILURE);
      }
      // end of output

      // output gene list
      int Lbp = *std::min_element(slct_bpsnp.begin(), slct_bpsnp.end());
      int Rbp = *std::max_element(slct_bpsnp.begin(), slct_bpsnp.end());
      std::string gstr = atos(probechr) + "\t" + atos(Lbp) + "\t" + atos(Rbp) + "\t" + probename + "\n";
      if (fputs_checked(gstr.c_str(), glst)) {
        printf("ERROR: in writing file %s .\n", genelstfile.c_str());
        exit(EXIT_FAILURE);
      }
      // end of output

      // step6: HEIDI test
      long nsnp = -9;
      double pdev = -9;
      smrwk.cur_id_.swap(slctId);
      smrwk.bxz_.swap(slct_bxz);
      smrwk.sexz_.swap(slct_sexz);
      smrwk.byz_.swap(slct_byz);
      smrwk.seyz_.swap(slct_seyz);
      smrwk.rs_.swap(slct_snpName);
      smrwk.zxz_.swap(slct_zsxz);
      smrwk.allele1_.swap(slct_a1);
      smrwk.allele2_.swap(slct_a2);
      smrwk.pyz_.swap(slct_pyz);
      smrwk.bpsnp_.swap(slct_bpsnp);
      smrwk.snpchrom_.swap(slct_snpchr);
      smrwk.freq_.swap(slct_freq);

      if (!heidioffFlag && pxy_max < heidiskipthresh) {
        if (bFileName) {
          pdev = heidi_test_new(&bdata, &smrwk, ld_top, threshold, m_hetero, nsnp, ld_min, opt_hetero, sampleoverlap,
                                theta, runtime.num_threads_, analysis_options.max_num_ld_);
        } else {
          pdev = heidi_test_new(&ldinfo, bld, &smrwk, ld_top, threshold, m_hetero, nsnp, ld_min, opt_hetero,
                                sampleoverlap, theta, runtime.num_threads_, analysis_options.max_num_ld_);
        }

      } else {
        printf("skip HEIDI test for probe %s\n", probename.c_str());
      }

      MultiSmrReportRow report_row = {
          {probename, probechr, probegene, probebp, topsnpname, esdata.esi_chr_[out_raw_id], esdata.esi_bp_[out_raw_id],
           esdata.esi_allele1_[out_raw_id], esdata.esi_allele2_[out_raw_id],
           (bFileName ? bdata.mu_[bdata.include_[out_raw_id]] / 2 : smrwk.freq_[slct_maxid]), byz_max, seyz_max,
           pyz_max, bxz_max, sexz_max, pxz_max, bxy_max, sexy_max, pxy_max, pdev, nsnp},
          set_pval_smr};
      outstr = format_multi_smr_report_row(report_row);
      if (fputs_checked(outstr.c_str(), smr)) {
        printf("ERROR: in writing file %s .\n", smrfile.c_str());
        exit(EXIT_FAILURE);
      }
      write_count++;
    }
  }

  if (perf_timer) perf_timer->elapsed("read probenum finished");

  long int calSMREnd = time(nullptr);
  long int calSMRUsed = calSMREnd - calSMRStart;

  std::cout << "cal smr computation time:" << calSMRUsed << std::endl;

  std::cout << "\nMultiple-SNP SMR and HEIDI analyses completed.\nSMR and heterogeneity analysis results of "
            << write_count << " sets have been saved in the file [" + smrfile + "]." << std::endl;
  std::cout << "SNP sets included in multi-SNP SMR have been saved in the file [" + setlstfile + "]." << std::endl;
  fclose(smr);
  fclose(setlst);
  fclose(glst);
  free_gwas_data(&gdata);
}

void smr_multiple_snp_for_each_chr(
    const char* outFileName, char* bFileName, const char* bldFileName, GwasData gdata, const char* eqtlFileName,
    MappedFile besd_mapped, double maf, char* indilstName, char* snplstName, char* problstName, bool bFlag,
    double p_hetero, double ld_top, int m_hetero, int opt_hetero, char* indilst2remove, char* snplst2exclde,
    char* problst2exclde, double p_smr, char* refSNP, bool heidioffFlag, double heidiskipthresh, int cis_itvl,
    char* genelistName, int chr, int prbchr, char* prbname, char* fromprbname, char* toprbname, int prbWind,
    int fromprbkb, int toprbkb, bool prbwindFlag, char* genename, int snpchr, char* snprs, char* fromsnprs,
    char* tosnprs, int snpWind, int fromsnpkb, int tosnpkb, bool snpwindFlag, bool cis_flag, char* setlstName,
    char* geneAnnoFileName, int expanWind, double ld_min, double threshpsmrest, bool sampleoverlap, double pmecs,
    int minCor, double ld_top_multi, double afthresh, double percenthresh, bool enableGwasComments,
    const char* freq_check_out_file_name, const RuntimeContext& runtime, const AnalysisOptions& analysis_options) {
  smr_multiple_snp_core(gdata, outFileName, bFileName, bldFileName, eqtlFileName, &besd_mapped, true, maf, indilstName,
                       snplstName, problstName, bFlag, p_hetero, ld_top, m_hetero, opt_hetero, indilst2remove,
                       snplst2exclde, problst2exclde, p_smr, refSNP, heidioffFlag, heidiskipthresh, cis_itvl,
                       genelistName, chr, prbchr, prbname, fromprbname, toprbname, prbWind, fromprbkb, toprbkb,
                       prbwindFlag, genename, snpchr, snprs, fromsnprs, tosnprs, snpWind, fromsnpkb, tosnpkb,
                       snpwindFlag, cis_flag, setlstName, geneAnnoFileName, expanWind, ld_min, threshpsmrest,
                       sampleoverlap, pmecs, minCor, ld_top_multi, afthresh, percenthresh, enableGwasComments,
                       freq_check_out_file_name, runtime, analysis_options);
}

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
