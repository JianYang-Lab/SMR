//  SMR.cpp
//  SRM_CPP
//
//  Created by Futao Zhang on 29/06/15.
//  Copyright (c) 2015 Futao Zhang. All rights reserved.
//  Modified by fanghl in 20210511

#include "cli/option_parser.hpp"

#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <iostream>
#include <unordered_map>
#include <unordered_set>
#include <sstream>
#include <string>

#include <omp.h>

#include <CLI/CLI.hpp>

#include "infra/comm_func.hpp"
#include "infra/runtime_context.hpp"
#include "analysis/analysis_options.hpp"
#include "data/besd/import.h"
#include "workflows/e2e.h"
#include "workflows/meta.h"
#include "data/besd/query.h"
#include "data/besd/reader.h"
#include "data/besd/transform.h"
#include "data/besd/update.h"
#include "workflows/multi_smr.h"
#include "workflows/plot.hpp"
#include "workflows/smr.h"
#include "data/genotype/ld_matrix.hpp"

using namespace comm_func;
using namespace smr;

namespace smr::cli {

namespace {

constexpr const char* SMR_FLAGS[] = {
  "--bfile",
  "--gwas-summary",
  "--beqtl-summary",
  "--beqtl-list",
  "--beqtl-list-index",
  "--maf",
  "--keep",
  "--remove",
  "--extract-snp",
  "--exclude-snp",
  "--extract-probe",
  "--extract-outcome-probe",
  "--extract-exposure-probe",
  "--exclude-probe",
  "--exclude-outcome-probe",
  "--exclude-exposure-probe",
  "--eqtl-summary",
  "--ld-upper-limit",
  "--peqtl-heidi",
  "--heidi-min-m",
  "--make-besd",
  "--out",
  "--peqtl-smr",
  "--smr",
  "--cis-wind",
  "--peqtl-trans",
  "--peqtl-cis",
  "--peqtl-other",
  "--efile",
  "--query",
  "--heidi-off",
  "--heidi-skip-thresh",
  "--target-snp",
  "--extract-trait",
  "--thread-num",
  "--besd-flist",
  "--trans-wind",
  "--plot",
  "--eqtl-flist",
  "--smr-format",
  "--merlin-fastassoc-format",
  "--plink-qassoc-format",
  "--gemma-format",
  "--update-freq",
  "--genes",
  "--smr-wind",
  "--smr-file",
  "--recode",
  "--probe-var",
  "--chr",
  "--probe-chr",
  "--snp-chr",
  "--snp",
  "--from-snp",
  "--to-snp",
  "--probe",
  "--from-probe",
  "--to-probe",
  "--snp-wind",
  "--probe-wind",
  "--gene",
  "--from-snp-kb",
  "--to-snp-kb",
  "--from-probe-kb",
  "--to-probe-kb",
  "--extract-single-exposure-probe",
  "--extract-single-outcome-probe",
  "--exclude-single-exposure-probe",
  "--exclude-single-outcome-probe",
  "--gene-list",
  "--set-list",
  "--set-wind",
  "--smr-multi",
  "--qfile",
  "--make-besd-dense",
  "--bolt-assoc-format",
  "--geno-uni",
  "--psmr",
  "--beqtl-qc",
  "--z-thresh",
  "--heidi-mtd",
  "--phet",
  "--descriptive-trans",
  "--descriptive-cis",
  "--meta",
  "--trans",
  "--extract-cis",
  "--rm-technical",
  "--p-technical",
  "--ld-lower-limit",
  "--max_num_ld",
  "--heidi-max-m",
  "--extract-snp-p",
  "--exclude-snp-p",
  "--matrix-eqtl-format",
  "--fastqtl-nominal-format",
  "--fastqtl-permu-format",
  "--add-n",
  "--show-n",
  "--update-epi",
  "--update-esi",
  "--cis-to-all",
  "--mecs",
  "--pmecs",
  "--mmecs",
  "--sample-overlap",
  "--ld-multi-snp",
  "--extract-target-snp-probe",
  "--extract-snp-probe",
  "--disable-freq-ck",
  "--diff-freq",
  "--diff-freq-prop",
  "--r",
  "--r2",
  "--ld-wind",
  "--bld",
  "--make-bld",
  "--snp-rm",
  "--qtltools-nominal-format",
  "--qtltools-permu-format",
  "--nmecs",
  "--outcome-wind",
  "--enable-gwas-comments",
  "--esd-std",
  "--est-n",
  "--opt-selection",
};
constexpr std::size_t SMR_FLAG_COUNT = sizeof(SMR_FLAGS) / sizeof(SMR_FLAGS[0]);
static_assert(SMR_FLAG_COUNT == 126);

// Internal legacy engine used for one CLI11 occurrence at a time. The initial
// options value carries the state established by all preceding occurrences.
CliOptions parse_options(int option_num, char* option_str[], CliOptions options, bool single_occurrence) {
  /* parsing options and arguments, using flage to indicat whether the
   * options is show up, and some flags have a argument followed it.
   */
  for (int i = 0; i < option_num; i++) {
    // Plink files for LD from a reference sample
    if (0 == strcmp(option_str[i], "--bfile")) {
      options.b_file_name_ = option_str[++i];
      FLAG_VALID_CK("--bfile", options.b_file_name_);
      printf("--bfile %s\n", options.b_file_name_);
    } else if (0 == strcmp(option_str[i], "--bld")) {
      options.bld_file_name_ = option_str[++i];
      FLAG_VALID_CK("--bld", options.bld_file_name_);
      printf("--bld %s\n", options.bld_file_name_);
    } else if (strcmp(option_str[i], "--make-bld") == 0) {
      options.make_bld_flag_ = true;
      std::cout << "--make-bld " << std::endl;
    }
    // gwas data file as cojo format
    else if (0 == strcmp(option_str[i], "--gwas-summary")) {
      if (options.gwas_file_name_ == nullptr) {
        options.gwas_file_name_ = option_str[++i];
        FLAG_VALID_CK("--gwas-summary", options.gwas_file_name_);
        printf("--gwas-summary %s\n", options.gwas_file_name_);
        comm_func::file_exist(options.gwas_file_name_);
      } else {
        options.gwas_file_name2_ = option_str[++i];
        FLAG_VALID_CK("--gwas-summary", options.gwas_file_name2_);
        printf("--gwas-summary %s\n", options.gwas_file_name2_);
        comm_func::file_exist(options.gwas_file_name2_);
      }
    }
    // eQTL files
    else if (0 == strcmp(option_str[i], "--eqtl-summary")) {
      if (options.eqtl_file_name_ == nullptr) {
        options.eqtl_file_name_ = option_str[++i];
        FLAG_VALID_CK("--eqtl-summary", options.eqtl_file_name_);
        printf("--eqtl-summary %s\n", options.eqtl_file_name_);
      } else {
        options.eqtl_file_name2_ = option_str[++i];
        FLAG_VALID_CK("--eqtl-summary", options.eqtl_file_name2_);
        printf("--eqtl-summary %s\n", options.eqtl_file_name2_);
      }
    } else if (0 == strcmp(option_str[i], "--beqtl-summary")) {
      options.b_flag_ = true;
      if (options.eqtl_file_name_ == nullptr) {
        options.eqtl_file_name_ = option_str[++i];
        FLAG_VALID_CK("--beqtl-summary", options.eqtl_file_name_);
        printf("--beqtl-summary %s\n", options.eqtl_file_name_);
      } else {
        options.eqtl_file_name2_ = option_str[++i];
        FLAG_VALID_CK("--beqtl-summary", options.eqtl_file_name2_);
        printf("--beqtl-summary %s\n", options.eqtl_file_name2_);
      }
    } else if (strcmp(option_str[i], "--beqtl-list") == 0) {
      if (options.eqtllist_file_name_ == nullptr) {
        options.eqtllist_file_name_ = option_str[++i];
        FLAG_VALID_CK("--beqtl-list", options.eqtllist_file_name_);
        printf("--beqtl-list %s\n", options.eqtllist_file_name_);
      }
    } else if (strcmp(option_str[i], "--beqtl-list-index") == 0) {
      if (options.eqtllist_index_ == 0) {
        char* str = option_str[++i];
        FLAG_VALID_CK("--beqtl-list-index", str);
        printf("--beqtl-list-index %s\n", str);
        options.eqtllist_index_ = std::stoi(str);
      }
    } else if (strcmp(option_str[i], "--keep") == 0) {
      options.indilst_name_ = option_str[++i];
      FLAG_VALID_CK("--keep", options.indilst_name_);
      std::cout << "--keep " << options.indilst_name_ << std::endl;
      comm_func::file_exist(options.indilst_name_);
    } else if (strcmp(option_str[i], "--remove") == 0) {
      options.indilst2remove_ = option_str[++i];
      FLAG_VALID_CK("--remove", options.indilst2remove_);
      std::cout << "--remove " << options.indilst2remove_ << std::endl;
      comm_func::file_exist(options.indilst2remove_);
    } else if (strcmp(option_str[i], "--extract-snp") == 0) {
      options.snplst_name_ = option_str[++i];
      FLAG_VALID_CK("--extract-snp", options.snplst_name_);
      std::cout << "--extract-snp " << options.snplst_name_ << std::endl;
      comm_func::file_exist(options.snplst_name_);
    } else if (strcmp(option_str[i], "--extract-snp-p") == 0) {
      options.pinsnp_ = atof(option_str[++i]);
      std::cout << "--extract-snp-p " << options.pinsnp_ << std::endl;
      if (options.pinsnp_ < 0 || options.pinsnp_ > 1) {
        fprintf(stderr, "Error: --extract-snp-p should be within the range from 0 to 1.\n");
        exit(EXIT_FAILURE);
      }
    } else if (strcmp(option_str[i], "--exclude-snp-p") == 0) {
      options.pexsnp_ = atof(option_str[++i]);
      std::cout << "--exclude-snp-p " << options.pexsnp_ << std::endl;
      if (options.pexsnp_ < 0 || options.pexsnp_ > 1) {
        fprintf(stderr, "Error: --exclude-snp-p should be within the range from 0 to 1.\n");
        exit(EXIT_FAILURE);
      }
    }

    else if (strcmp(option_str[i], "--extract-probe") == 0) {
      options.problst_name_ = option_str[++i];
      FLAG_VALID_CK("--extract-probe", options.problst_name_);
      std::cout << "--extract-probe " << options.problst_name_ << std::endl;
      comm_func::file_exist(options.problst_name_);
    } else if (strcmp(option_str[i], "--extract-exposure-probe") == 0) {
      options.eproblst_name_ = option_str[++i];
      FLAG_VALID_CK("--extract-exposure-probe", options.eproblst_name_);
      std::cout << "--extract-exposure-probe " << options.eproblst_name_ << std::endl;
      comm_func::file_exist(options.eproblst_name_);
    } else if (strcmp(option_str[i], "--extract-outcome-probe") == 0) {
      options.oproblst_name_ = option_str[++i];
      FLAG_VALID_CK("--extract-outcome-probe", options.oproblst_name_);
      std::cout << "--extract-outcome-probe " << options.oproblst_name_ << std::endl;
      comm_func::file_exist(options.oproblst_name_);
    } else if (strcmp(option_str[i], "--exclude-snp") == 0) {
      options.snplst2exclde_ = option_str[++i];
      FLAG_VALID_CK("--exclude-snp", options.snplst2exclde_);
      std::cout << "--exclude-snp " << options.snplst2exclde_ << std::endl;
      comm_func::file_exist(options.snplst2exclde_);
    } else if (strcmp(option_str[i], "--exclude-probe") == 0) {
      options.problst2exclde_ = option_str[++i];
      FLAG_VALID_CK("--exclude-probe", options.problst2exclde_);
      std::cout << "--exclude-probe " << options.problst2exclde_ << std::endl;
      comm_func::file_exist(options.problst2exclde_);
    } else if (strcmp(option_str[i], "--exclude-exposure-probe") == 0) {
      options.eproblst2exclde_ = option_str[++i];
      FLAG_VALID_CK("--exclude-exposure-probe", options.eproblst2exclde_);
      std::cout << "--exclude-exposure-probe " << options.eproblst2exclde_ << std::endl;
      comm_func::file_exist(options.eproblst2exclde_);
    } else if (strcmp(option_str[i], "--exclude-outcome-probe") == 0) {
      options.oproblst2exclde_ = option_str[++i];
      FLAG_VALID_CK("--exclude-outcome-probe", options.oproblst2exclde_);
      std::cout << "--exclude-outcome-probe " << options.oproblst2exclde_ << std::endl;
      comm_func::file_exist(options.oproblst2exclde_);
    }

    else if (strcmp(option_str[i], "--maf") == 0) {
      options.maf_ = atof(option_str[++i]);
      std::cout << "--maf " << options.maf_ << std::endl;
      if (options.maf_ < 0 || options.maf_ > 0.5) {
        fprintf(stderr, "Error: --maf should be within the range from 0 to 0.5.\n");
        exit(EXIT_FAILURE);
      }
    } else if (strcmp(option_str[i], "--make-besd") == 0) {
      options.make_besd_flag_ = true;
      std::cout << "--make-besd " << std::endl;
    } else if (0 == strcmp(option_str[i], "--out")) {
      options.out_file_name_ = option_str[++i];
      if (options.out_file_name_ != nullptr && has_prefix(options.out_file_name_, "--")) {
        options.out_file_name_ = nullptr;
        i--;
      } else printf("--out %s\n", options.out_file_name_);
    } else if (0 == strcmp(option_str[i], "--peqtl-smr")) {
      options.p_smr_ = atof(option_str[++i]);
      printf("--peqtl-smr %10.2e\n", options.p_smr_);
      if (options.p_smr_ < 0 || options.p_smr_ > 1) {
        fprintf(stderr, "Error: --peqtl-smr should be within the range from 0 to 1.\n");
        exit(EXIT_FAILURE);
      }
    } else if (0 == strcmp(option_str[i], "--peqtl-heidi")) {
      options.p_hetero_ = atof(option_str[++i]);
      printf("--peqtl-heidi %10.2e\n", options.p_hetero_);
      if (options.p_hetero_ < 0 || options.p_hetero_ > 1) {
        fprintf(stderr, "Error: --peqtl-heidi should be within the range from 0 to 1.\n");
        exit(EXIT_FAILURE);
      }

    } else if (0 == strcmp(option_str[i], "--heidi-min-m")) {
      options.m_hetero_ = atoi(option_str[++i]);
      printf("--heidi-min-m %d\n", options.m_hetero_);
    } else if (0 == strcmp(option_str[i], "--heidi-max-m")) {
      options.opt_hetero_ = atoi(option_str[++i]);
      printf("--heidi-max-m %d\n", options.opt_hetero_);
    } else if (0 == strcmp(option_str[i], "--heidi-mtd")) {
      int mtd = atoi(option_str[++i]);
      if (mtd == 0) options.new_het_mth_ = false;
      else if (mtd == 1) options.new_het_mth_ = true;
      else {
        printf("ERROR: only tow HEIDI methold avaliable.\n");
        exit(EXIT_FAILURE);
      }
      printf("--heidi-mtd %d\n", mtd);
    } else if (0 == strcmp(option_str[i], "--smr-multi")) {
      options.ssmrflg_ = true;
      printf("--smr-multi \n");
    } else if (0 == strcmp(option_str[i], "--ld-upper-limit")) {
      options.ld_prune_ = atof(option_str[++i]);
      printf("--ld-upper-limit %f\n", options.ld_prune_);
      if (options.ld_prune_ < 0 || options.ld_prune_ > 1) {
        fprintf(stderr, "Error: --ld-upper-limit should be within the range from 0 to 1.\n");
        exit(EXIT_FAILURE);
      }
    } else if (0 == strcmp(option_str[i], "--ld-multi-snp")) {
      options.ld_prune_multi_ = atof(option_str[++i]);
      printf("--ld-multi-snp %f\n", options.ld_prune_multi_);
      if (options.ld_prune_multi_ < 0 || options.ld_prune_multi_ > 1) {
        fprintf(stderr, "Error: --ld-multi-snp should be within the range from 0 to 1.\n");
        exit(EXIT_FAILURE);
      }
    } else if (0 == strcmp(option_str[i], "--smr")) {
      options.smr_flag_ = true;
      printf("--smr \n");
    } else if (0 == strcmp(option_str[i], "--make-besd-dense")) {
      options.make_besd_flag_ = true;
      options.save_dense_flag_ = true;
      printf("--make-besd-dense \n");
    } else if (strcmp(option_str[i], "--cis-wind") == 0) {
      options.cis_flag_ = true;
      options.cis_itvl_ = atoi(option_str[++i]);
      printf("--cis-wind %d Kb\n", options.cis_itvl_);
      if (options.cis_itvl_ <= 0) {
        fprintf(stderr, "Error: --cis-wind should be over 0.\n");
        exit(EXIT_FAILURE);
      }
    } else if (strcmp(option_str[i], "--trans-wind") == 0) {
      options.trans_itvl_ = atoi(option_str[++i]);
      printf("--trans-wind %d Kb\n", options.trans_itvl_);
      if (options.trans_itvl_ < 0) {
        fprintf(stderr, "Error: --trans-wind should be over 0.\n");
        exit(EXIT_FAILURE);
      }
    } else if (strcmp(option_str[i], "--peqtl-trans") == 0) {
      options.trans_thres_ = atof(option_str[++i]);
      printf("--peqtl-trans %10.2e\n", options.trans_thres_);
      if (options.trans_thres_ < 0 || options.trans_thres_ > 1) {
        fprintf(stderr, "Error: --peqtl-trans should be within the range from 0 to 1.\n");
        exit(EXIT_FAILURE);
      }
    } else if (strcmp(option_str[i], "--peqtl-cis") == 0) {
      options.cis_thres_ = atof(option_str[++i]);
      printf("--peqtl-cis %10.2e\n", options.cis_thres_);
      if (options.cis_thres_ < 0 || options.cis_thres_ > 1) {
        fprintf(stderr, "Error: --peqtl-cis should be within the range from 0 to 1.\n");
        exit(EXIT_FAILURE);
      }
    } else if (strcmp(option_str[i], "--peqtl-other") == 0) {
      options.rest_thres_ = atof(option_str[++i]);
      printf("--peqtl-other %10.2e\n", options.rest_thres_);
      if (options.rest_thres_ < 0 || options.rest_thres_ > 1) {
        fprintf(stderr, "Error: --peqtl-other should be within the range from 0 to 1.\n");
        exit(EXIT_FAILURE);
      }
    } else if (0 == strcmp(option_str[i], "--efile")) {
      options.ereml_flag_ = true;
      options.e_file_name_ = option_str[++i];
      FLAG_VALID_CK("--efile", options.e_file_name_);
      printf("--efile %s\n", options.e_file_name_);
    } else if (0 == strcmp(option_str[i], "--query")) {
      options.lookup_flag_ = true;
      if (i + 1 == option_num || has_prefix(option_str[i + 1], "--")) options.plookup_ = 5.0e-8;
      else options.plookup_ = atof(option_str[++i]);
      if (options.bld_file_name_) printf("--query\n");
      else printf("--query %10.2e\n", options.plookup_);
      if (options.plookup_ < 0 || options.plookup_ > 1) {
        fprintf(stderr, "Error: --query should be within the range from 0 to 1.\n");
        exit(EXIT_FAILURE);
      }
    } else if (strcmp(option_str[i], "--genes") == 0) {
      options.genelist_name_ = option_str[++i];
      FLAG_VALID_CK("--genes", options.genelist_name_);
      std::cout << "--genes " << options.genelist_name_ << std::endl;
      comm_func::file_exist(options.genelist_name_);
    } else if (strcmp(option_str[i], "--gene-list") == 0) {
      options.gene_anno_name_ = option_str[++i];
      FLAG_VALID_CK("--gene-list", options.gene_anno_name_);
      std::cout << "--gene-list " << options.gene_anno_name_ << std::endl;
      comm_func::file_exist(options.gene_anno_name_);
    } else if (strcmp(option_str[i], "--set-list") == 0) {
      options.setlst_name_ = option_str[++i];
      FLAG_VALID_CK("--set-list", options.setlst_name_);
      std::cout << "--set-list " << options.setlst_name_ << std::endl;
      comm_func::file_exist(options.setlst_name_);
    } else if (0 == strcmp(option_str[i], "--target-snp")) {
      options.ref_snp_ = option_str[++i];
      FLAG_VALID_CK("--target-snp", options.ref_snp_);
      printf("--target-snp %s\n", options.ref_snp_);
    } else if (0 == strcmp(option_str[i], "--heidi-off")) {
      options.heidioff_flag_ = true;
      printf("--heidi-off \n");
    } else if (0 == strcmp(option_str[i], "--heidi-skip-thresh")) {
      options.heidiskipthresh_ = atof(option_str[++i]);
      printf("--heidi-skip-thresh %10.2e\n", options.heidiskipthresh_);
      if (options.heidiskipthresh_ < 0 || options.heidiskipthresh_ > 1) {
        fprintf(stderr, "Error: --heidi-skip-thresh should be within the range from 0 to 1.\n");
        exit(EXIT_FAILURE);
      }
    } else if (0 == strcmp(option_str[i], "--thread-num")) {
      options.thread_num_ = atoi(option_str[++i]);
      printf("--thread-num %d\n", options.thread_num_);
      if (options.thread_num_ < 1) {
        printf("ERROR: --thread-num must be a positive integer.\n");
        exit(EXIT_FAILURE);
      }
    } else if (0 == strcmp(option_str[i], "--besd-flist")) {
      options.combine_flg_ = true;
      options.eqtlsmaslst_name_ = option_str[++i];
      FLAG_VALID_CK("--besd-flist", options.eqtlsmaslst_name_);
      printf("--besd-flist %s\n", options.eqtlsmaslst_name_);
      comm_func::file_exist(options.eqtlsmaslst_name_);
    } else if (0 == strcmp(option_str[i], "--plot")) {
      options.plotflg_ = true;
      printf("--plot \n");
    } else if (0 == strcmp(option_str[i], "--trans")) {
      options.smr_trans_flag_ = true;
      if (!options.cis_flag_) options.cis_itvl_ = 5000;
      printf("--trans \n");
    } else if (0 == strcmp(option_str[i], "--eqtl-flist")) {
      options.syllabus_name_ = option_str[++i];
      options.gctaflag_ = true;
      if (options.syllabus_name_ != nullptr && has_prefix(options.syllabus_name_, "--")) {
        options.syllabus_name_ = nullptr;
        i--;
      } else printf("--eqtl-flist %s\n", options.syllabus_name_);
    } else if (0 == strcmp(option_str[i], "--smr-format")) {
      options.gctaflag_ = true;
      printf("--smr-format \n");
    } else if (0 == strcmp(option_str[i], "--plink-qassoc-format")) {
      options.plinkflag_ = true;
      options.gctaflag_ = false;
      printf("--plink-qassoc-format \n");
    } else if (0 == strcmp(option_str[i], "--gemma-format")) {
      options.gemmaflag_ = true;
      options.gctaflag_ = false;
      printf("--gemma-format \n");
    } else if (0 == strcmp(option_str[i], "--bolt-assoc-format")) {
      options.boltflag_ = true;
      options.gctaflag_ = false;
      printf("--bolt-assoc-format \n");
    } else if (0 == strcmp(option_str[i], "--geno-uni")) {
      options.genouni_ = true;
      printf("--geno-uni \n");
    } else if (0 == strcmp(option_str[i], "--merlin-fastassoc-format")) {
      options.merlinflag_ = true;
      options.gctaflag_ = false;
      printf("--merlin-fastassoc-format \n");
    } else if (0 == strcmp(option_str[i], "--matrix-eqtl-format")) {
      options.mateqtlflag_ = true;
      options.gctaflag_ = false;
      printf("--matrix-eqtl-format \n");
    } else if (0 == strcmp(option_str[i], "--fastqtl-nominal-format")) {
      options.fastqtlnflag_ = true;
      options.gctaflag_ = false;
      printf("--fastqtl-nominal-format \n");
    } else if (0 == strcmp(option_str[i], "--fastqtl-permu-format")) {
      options.fastqtlpflag_ = true;
      options.gctaflag_ = false;
      printf("--fastqtl-permu-format \n");
    } else if (strcmp(option_str[i], "--extract-trait") == 0) {
      options.traitlst_name_ = option_str[++i];
      FLAG_VALID_CK("--extract-trait", options.traitlst_name_);
      std::cout << "--extract-trait " << options.traitlst_name_ << std::endl;
      comm_func::file_exist(options.traitlst_name_);
    } else if (strcmp(option_str[i], "--esd-std") == 0) {
      options.esdstd_ = true;
      std::cout << "--esd-std " << std::endl;
    } else if (strcmp(option_str[i], "--update-freq") == 0) {
      options.freq_name_ = option_str[++i];
      FLAG_VALID_CK("--update-freq", options.freq_name_);
      std::cout << "--update-freq " << options.freq_name_ << std::endl;
      comm_func::file_exist(options.freq_name_);
    } else if (strcmp(option_str[i], "--probe-var") == 0) {
      options.vp_file_name_ = option_str[++i];
      FLAG_VALID_CK("--probe-var", options.vp_file_name_);
      std::cout << "--probe-var " << options.vp_file_name_ << std::endl;
      comm_func::file_exist(options.vp_file_name_);
    } else if (strcmp(option_str[i], "--meta") == 0) {
      options.metaflg_ = true;
      options.combine_flg_ = false;
      options.smr_flag_ = false;
      std::cout << "--meta " << std::endl;
    } else if (0 == strcmp(option_str[i], "--mecs")) {
      options.metaflg_ = true;
      options.meta_mtd_ = 1;
      printf("--mecs\n");
    } else if (0 == strcmp(option_str[i], "--pmecs")) {
      options.pmecs_ = atof(option_str[++i]);
      if (options.pmecs_ < 0 || options.pmecs_ > 1) {
        printf("\nError: --pmecs should be between 0 to 1.\n");
        exit(EXIT_FAILURE);
      }
      printf("--pmecs %0.2e\n", options.pmecs_);
    } else if (0 == strcmp(option_str[i], "--nmecs")) {
      options.nmecs_ = atoi(option_str[++i]);
      if (options.nmecs_ <= 0) {
        printf("\nError: --nmecs should be over 0.\n");
        exit(EXIT_FAILURE);
      }
      printf("--nmecs %d\n", options.nmecs_);
    } else if (strcmp(option_str[i], "--smr-wind") == 0) {
      if (options.smr_trans_flag_) {
        options.trans_itvl_ = atoi(option_str[++i]);
        printf("--smr-wind %d Kb\n", options.trans_itvl_);
        if (options.trans_itvl_ < 0) {
          fprintf(stderr, "Error: --smr-wind should be over 0.\n");
          exit(EXIT_FAILURE);
        }
      } else {
        options.cis_itvl_ = atoi(option_str[++i]);
        printf("--smr-wind %d Kb\n", options.cis_itvl_);
        if (options.cis_itvl_ < 0) {
          fprintf(stderr, "Error: --smr-wind should be over 0.\n");
          exit(EXIT_FAILURE);
        }
      }

    } else if (strcmp(option_str[i], "--outcome-wind") == 0) {
      options.outcome_prb_wind_ = atoi(option_str[++i]);
      printf("--outcome-wind %d Kb\n", options.outcome_prb_wind_);
      if (options.outcome_prb_wind_ < 0) {
        fprintf(stderr, "Error: --outcome-wind should be over 0.\n");
        exit(EXIT_FAILURE);
      }
    } else if (strcmp(option_str[i], "--set-wind") == 0) {
      options.set_wind_ = atoi(option_str[++i]);
      printf("--set-wind %d kb\n", options.set_wind_);
      if (options.set_wind_ <= 0) {
        fprintf(stderr, "Error: --set-wind should be over 0.\n");
        exit(EXIT_FAILURE);
      }
    } else if (strcmp(option_str[i], "--est-n") == 0) {
      options.est_effe_spl_size_flg_ = true;
      options.combine_flg_ = false;
      std::cout << "--est-n " << std::endl;
    } else if (strcmp(option_str[i], "--smr-file") == 0) {
      options.smr_rlt_file_name_ = option_str[++i];
      FLAG_VALID_CK("--smr-file", options.smr_rlt_file_name_);
      std::cout << "--smr-file " << options.smr_rlt_file_name_ << std::endl;
      comm_func::file_exist(options.smr_rlt_file_name_);
    } else if (strcmp(option_str[i], "--recode") == 0) {
      options.recodeflg_ = true;
      std::cout << "--recode " << std::endl;
    } else if (strcmp(option_str[i], "--chr") == 0) {
      char* tmpstr = option_str[++i];
      if (strncmp(tmpstr, "X", 1) == 0) options.chr_ = 23;
      else if (strncmp(tmpstr, "Y", 1) == 0) options.chr_ = 24;
      else options.chr_ = atoi(tmpstr);
      FLAG_VALID_CK("--chr", tmpstr);
      std::cout << "--chr " << tmpstr << std::endl;
    } else if (strcmp(option_str[i], "--probe-chr") == 0) {
      char* tmpstr = option_str[++i];
      if (strncmp(tmpstr, "X", 1) == 0) options.prbchr_ = 23;
      else if (strncmp(tmpstr, "Y", 1) == 0) options.prbchr_ = 24;
      else options.prbchr_ = atoi(tmpstr);
      FLAG_VALID_CK("--probe-chr", tmpstr);
      std::cout << "--probe-chr " << tmpstr << std::endl;
    } else if (strcmp(option_str[i], "--snp-chr") == 0) {
      char* tmpstr = option_str[++i];
      if (strncmp(tmpstr, "X", 1) == 0) options.snpchr_ = 23;
      else if (strncmp(tmpstr, "Y", 1) == 0) options.snpchr_ = 24;
      else options.snpchr_ = atoi(tmpstr);
      FLAG_VALID_CK("--snp-chr", tmpstr);
      std::cout << "--snp-chr " << tmpstr << std::endl;
    } else if (strcmp(option_str[i], "--snp-rm") == 0) {
      options.snp2rm_ = option_str[++i];
      FLAG_VALID_CK("--snp-rm", options.snp2rm_);
      printf("--snp-rm %s\n", options.snp2rm_);
    } else if (0 == strcmp(option_str[i], "--snp")) {
      options.snprs_ = option_str[++i];
      FLAG_VALID_CK("--snp", options.snprs_);
      printf("--snp %s\n", options.snprs_);
    } else if (0 == strcmp(option_str[i], "--from-snp")) {
      options.fromsnprs_ = option_str[++i];
      FLAG_VALID_CK("--from-snp", options.fromsnprs_);
      printf("--from-snp %s\n", options.fromsnprs_);
    } else if (0 == strcmp(option_str[i], "--to-snp")) {
      options.tosnprs_ = option_str[++i];
      FLAG_VALID_CK("--to-snp", options.tosnprs_);
      printf("--to-snp %s\n", options.tosnprs_);
    } else if (0 == strcmp(option_str[i], "--probe")) {
      options.prbname_ = option_str[++i];
      FLAG_VALID_CK("--probe", options.prbname_);
      printf("--probe %s\n", options.prbname_);
    } else if (0 == strcmp(option_str[i], "--from-probe")) {
      options.fromprbname_ = option_str[++i];
      FLAG_VALID_CK("--from-probe", options.fromprbname_);
      printf("--from-probe %s\n", options.fromprbname_);
    } else if (0 == strcmp(option_str[i], "--to-probe")) {
      options.toprbname_ = option_str[++i];
      FLAG_VALID_CK("--to-probe", options.toprbname_);
      printf("--to-probe %s\n", options.toprbname_);
    } else if (strcmp(option_str[i], "--snp-wind") == 0) {
      options.snpwind_flag_ = true;
      char* tmpstr = option_str[++i];
      if (tmpstr == nullptr || smr::has_prefix(tmpstr, "--")) i--;
      else options.snp_wind_ = atoi(tmpstr);
      printf("--snp-wind %d Kb\n", options.snp_wind_);
      if (options.snp_wind_ < 0) {
        fprintf(stderr, "Error: --snp-wind should be over 0.\n");
        exit(EXIT_FAILURE);
      }
    } else if (strcmp(option_str[i], "--probe-wind") == 0) {
      options.prbwind_flag_ = true;
      char* tmpstr = option_str[++i];
      if (tmpstr == nullptr || smr::has_prefix(tmpstr, "--")) i--;
      else options.prb_wind_ = atoi(tmpstr);
      printf("--probe-wind %d Kb\n", options.prb_wind_);
      if (options.prb_wind_ < 0) {
        fprintf(stderr, "Error: --probe-wind should be over 0.\n");
        exit(EXIT_FAILURE);
      }
    } else if (0 == strcmp(option_str[i], "--gene")) {
      options.genename_ = option_str[++i];
      FLAG_VALID_CK("--gene", options.genename_);
      printf("--gene %s\n", options.genename_);
    } else if (strcmp(option_str[i], "--from-snp-kb") == 0) {
      options.fromsnpkb_ = atoi(option_str[++i]);
      printf("--from-snp-kb %d Kb\n", options.fromsnpkb_);
      if (options.fromsnpkb_ < 0) {
        fprintf(stderr, "Error: --from-snp-kb should be over 0.\n");
        exit(EXIT_FAILURE);
      }
    } else if (strcmp(option_str[i], "--to-snp-kb") == 0) {
      options.tosnpkb_ = atoi(option_str[++i]);
      printf("--to-snp-kb %d Kb\n", options.tosnpkb_);
      if (options.tosnpkb_ < 0) {
        fprintf(stderr, "Error: --to-snp-kb should be over 0.\n");
        exit(EXIT_FAILURE);
      }
    } else if (strcmp(option_str[i], "--from-probe-kb") == 0) {
      options.fromprbkb_ = atoi(option_str[++i]);
      printf("--from-probe-kb %d Kb\n", options.fromprbkb_);
      if (options.fromprbkb_ < 0) {
        fprintf(stderr, "Error: --from-probe-kb should be over 0.\n");
        exit(EXIT_FAILURE);
      }
    } else if (strcmp(option_str[i], "--to-probe-kb") == 0) {
      options.toprbkb_ = atoi(option_str[++i]);
      printf("--to-probe-kb %d Kb\n", options.toprbkb_);
      if (options.toprbkb_ < 0) {
        fprintf(stderr, "Error: --to-probe-kb should be over 0.\n");
        exit(EXIT_FAILURE);
      }
    } else if (strcmp(option_str[i], "--extract-single-exposure-probe") == 0) {
      options.eprobe_ = option_str[++i];
      FLAG_VALID_CK("--extract-single-exposure-probe", options.eprobe_);
      std::cout << "--extract-single-exposure-probe " << options.eprobe_ << std::endl;
    } else if (strcmp(option_str[i], "--extract-single-outcome-probe") == 0) {
      options.oprobe_ = option_str[++i];
      FLAG_VALID_CK("--extract-single-outcome-probe", options.oprobe_);
      std::cout << "--extract-single-outcome-probe " << options.oprobe_ << std::endl;
    } else if (strcmp(option_str[i], "--exclude-single-exposure-probe") == 0) {
      options.eprobe2rm_ = option_str[++i];
      FLAG_VALID_CK("--exclude-single-exposure-probe", options.eprobe2rm_);
      std::cout << "--exclude-single-exposure-probe " << options.eprobe2rm_ << std::endl;
    } else if (strcmp(option_str[i], "--exclude-single-outcome-probe") == 0) {
      options.oprobe2rm_ = option_str[++i];
      FLAG_VALID_CK("--exclude-single-outcome-probe", options.oprobe2rm_);
      std::cout << "--exclude-single-outcome-probe " << options.oprobe2rm_ << std::endl;
    } else if (0 == strcmp(option_str[i], "--qfile")) {
      options.queryfileflg_ = true;
      options.query_file_name_ = option_str[++i];
      FLAG_VALID_CK("--qfile", options.query_file_name_);
      printf("--qfile %s\n", options.query_file_name_);
    } else if (strcmp(option_str[i], "--beqtl-qc") == 0) {
      options.qcflag_ = true;
      options.qcmtd_ = atoi(option_str[++i]);
      if (options.qcmtd_ < 0 || options.qcmtd_ > 2) {
        fprintf(stderr, "Error: --beqtl-qc should be 0,1 or 2.\n");  // 1 for SD, 2 for MAD
        exit(EXIT_FAILURE);
      }
      std::cout << "--beqtl-qc " << options.qcmtd_ << std::endl;
    } else if (strcmp(option_str[i], "--z-thresh") == 0) {
      options.z_thresh_ = atoi(option_str[++i]);
      if (options.z_thresh_ < 0) {
        fprintf(stderr, "Error: --z-thresh should be positive.\n");
        exit(EXIT_FAILURE);
      }
      std::cout << "--z-thresh " << options.z_thresh_ << std::endl;
    } else if (0 == strcmp(option_str[i], "--psmr")) {
      options.threshpsmrest_ = atof(option_str[++i]);
      printf("--psmr %10.2e\n", options.threshpsmrest_);
      if (options.threshpsmrest_ < 0 || options.threshpsmrest_ > 1) {
        fprintf(stderr, "Error: --psmr should be within the range from 0 to 1.\n");
        exit(EXIT_FAILURE);
      }
    } else if (0 == strcmp(option_str[i], "--phet")) {
      options.threshphet_ = atof(option_str[++i]);
      printf("--phet %10.2e\n", options.threshphet_);
      if (options.threshphet_ < 0 || options.threshphet_ > 1) {
        fprintf(stderr, "Error: --phet should be within the range from 0 to 1.\n");
        exit(EXIT_FAILURE);
      }
    } else if (0 == strcmp(option_str[i], "--descriptive-cis")) {
      options.count_cis_flag_ = true;
      printf("--descriptive-cis\n");
    } else if (0 == strcmp(option_str[i], "--descriptive-trans")) {
      options.count_trans_flag_ = true;
      if (!options.cis_flag_) options.cis_itvl_ = 5000;
      printf("--descriptive-trans\n");
    } else if (0 == strcmp(option_str[i], "--opt-selection")) {
      options.opt_slct_flag_ = true;
      printf("--opt-selection\n");
    } else if (0 == strcmp(option_str[i], "--extract-cis")) {
      options.extract_cis_only_ = true;
      printf("--extract-cis \n");
    } else if (0 == strcmp(option_str[i], "--rm-technical")) {
      options.prbseqregion_ = option_str[++i];
      printf("--rm-technical %s\n", options.prbseqregion_);
    } else if (0 == strcmp(option_str[i], "--p-technical")) {
      options.ptech_ = atof(option_str[++i]);
      printf("--p-technical %10.2e\n", options.ptech_);
      if (options.ptech_ < 0 || options.ptech_ > 1) {
        fprintf(stderr, "Error: --p-technical should be within the range from 0 to 1.\n");
        exit(EXIT_FAILURE);
      }
    } else if (0 == strcmp(option_str[i], "--ld-lower-limit")) {
      options.ld_min_ = atof(option_str[++i]);
      printf("--ld-lower-limit %f\n", options.ld_min_);
      if (options.ld_min_ < 0 || options.ld_min_ > 1) {
        fprintf(stderr, "Error: --ld-lower-limit should be within the range from 0 to 1.\n");
        exit(EXIT_FAILURE);
      }
    } else if (strcmp(option_str[i], "--add-n") == 0) {
      options.addn_ = atoi(option_str[++i]);
      printf("--add-n %d\n", options.addn_);
      if (options.addn_ < 0) {
        fprintf(stderr, "Error: --add-n should be over 0.\n");
        exit(EXIT_FAILURE);
      }
    } else if (strcmp(option_str[i], "--show-n") == 0) {
      options.shownflag_ = true;
      printf("--show-n \n");
    } else if (strcmp(option_str[i], "--update-esi") == 0) {
      options.refesi_name_ = option_str[++i];
      FLAG_VALID_CK("--update-esi", options.refesi_name_);
      std::cout << "--update-esi " << options.refesi_name_ << std::endl;
      file_exist(options.refesi_name_);
    } else if (strcmp(option_str[i], "--update-epi") == 0) {
      options.refepi_name_ = option_str[++i];
      FLAG_VALID_CK("--update-epi", options.refepi_name_);
      std::cout << "--update-epi " << options.refepi_name_ << std::endl;
      file_exist(options.refepi_name_);
    } else if (strcmp(option_str[i], "--cis-to-all") == 0) {
      options.cis2all_ = true;
      printf("--cis-to-all \n");
    } else if (0 == strcmp(option_str[i], "--sample-overlap")) {
      options.sampleoverlap_ = true;
      printf("--sample-overlap \n");
    } else if (0 == strcmp(option_str[i], "--mmecs")) {
      options.minsnpcor_ = atoi(option_str[++i]);
      printf("--mmecs \n");
    } else if (0 == strcmp(option_str[i], "--extract-target-snp-probe")) {
      options.targetsnpproblst_name_ = option_str[++i];
      FLAG_VALID_CK("--extract-target-snp-probe", options.targetsnpproblst_name_);
      printf("--extract-target-snp-probe %s\n", options.targetsnpproblst_name_);
      file_exist(options.targetsnpproblst_name_);
    } else if (0 == strcmp(option_str[i], "--extract-snp-probe")) {
      options.snpproblst_name_ = option_str[++i];
      FLAG_VALID_CK("--extract-snp-probe", options.snpproblst_name_);
      printf("--extract-snp-probe %s\n", options.snpproblst_name_);
      file_exist(options.snpproblst_name_);
    } else if (0 == strcmp(option_str[i], "--disable-freq-ck")) {
      options.force_freq_check_ = false;
      printf("--disable-freq-ck\n");
    } else if (0 == strcmp(option_str[i], "--diff-freq")) {
      options.diff_freq_ = atof(option_str[++i]);
      if (options.diff_freq_ < 0 || options.diff_freq_ > 1) {
        printf("Error: --diff-freq should be within the range from 0 to 1.\n");
        exit(EXIT_FAILURE);
      }
      printf("--diff-freq %f\n", options.diff_freq_);
    } else if (0 == strcmp(option_str[i], "--diff-freq-prop")) {
      options.diff_freq_ratio_ = atof(option_str[++i]);
      if (options.diff_freq_ratio_ < 0 || options.diff_freq_ratio_ > 1) {
        printf("Error: --diff-freq-prop should be within the range from 0 to 1.\n");
        exit(EXIT_FAILURE);
      }
      printf("--diff-freq-prop %f\n", options.diff_freq_ratio_);
    } else if (0 == strcmp(option_str[i], "--r")) {
      options.ldr_ = true;
      printf("--r\n");
    } else if (0 == strcmp(option_str[i], "--r2")) {
      options.ldr2_ = true;
      printf("--r2\n");
    } else if (0 == strcmp(option_str[i], "--ld-wind")) {
      options.ld_wind_ = atoi(option_str[++i]);
      printf("--ld-wind %d kb\n", options.ld_wind_);
      if (options.ld_wind_ <= 0) {
        fprintf(stderr, "Error: --ld-wind should be over 0.\n");
        exit(EXIT_FAILURE);
      }
    } else if (0 == strcmp(option_str[i], "--qtltools-nominal-format")) {
      options.qtltoolsnflag_ = true;
      options.gctaflag_ = false;
      printf("--qtltools-nominal-format \n");
    } else if (0 == strcmp(option_str[i], "--qtltools-permu-format")) {
      options.qtltoolspflag_ = true;
      options.gctaflag_ = false;
      printf("--qtltools-permu-format \n");
    } else if (0 == strcmp(option_str[i], "--max_num_ld")) {
      const char* val_str = option_str[++i];

      // 检查是否是纯整数
      char* endptr;
      long val = strtol(val_str, &endptr, 10);
      if (*endptr != '\0') {
        printf("ERROR: --max_num_ld must be an integer.\n");
        exit(EXIT_FAILURE);
      }

      // 检查是否在合法范围内
      if (val < 500 || val > 10000) {
        printf("ERROR: --max_num_ld must be between 500 and 10000.\n");
        exit(EXIT_FAILURE);
      }

      options.max_num_ld_ = static_cast<int>(val);
      printf("--max_num_ld %d\n", options.max_num_ld_);
    } else if (0 == strcmp(option_str[i], "--enable-gwas-comments")) {
      options.enable_gwas_comments_ = true;
      printf("--enable-gwas-comments \n");
    }
    if (single_occurrence) break;
  }
  return options;
}

bool is_valueless_flag(const std::string& name) {
  static const std::unordered_set<std::string> flags = {
  "--bolt-assoc-format",
  "--cis-to-all",
  "--descriptive-cis",
  "--descriptive-trans",
  "--disable-freq-ck",
  "--enable-gwas-comments",
  "--esd-std",
  "--est-n",
  "--extract-cis",
  "--fastqtl-nominal-format",
  "--fastqtl-permu-format",
  "--gemma-format",
  "--geno-uni",
  "--heidi-off",
  "--make-besd",
  "--make-besd-dense",
  "--make-bld",
  "--matrix-eqtl-format",
  "--mecs",
  "--merlin-fastassoc-format",
  "--meta",
  "--opt-selection",
  "--plink-qassoc-format",
  "--plot",
  "--qtltools-nominal-format",
  "--qtltools-permu-format",
  "--r",
  "--r2",
  "--recode",
  "--sample-overlap",
  "--show-n",
  "--smr",
  "--smr-format",
  "--smr-multi",
  "--trans",
  };
  return flags.find(name) != flags.end();
}

bool is_optional_value_flag(const std::string& name) {
  static const std::unordered_set<std::string> flags = {
  "--eqtl-flist",
  "--out",
  "--probe-wind",
  "--query",
  "--snp-wind",
  };
  return flags.find(name) != flags.end();
}

bool is_first_only_flag(const std::string& name) {
  return name == "--beqtl-list" || name == "--beqtl-list-index";
}

bool uses_required_arity(const std::string& name) {
  return !is_valueless_flag(name) && !is_optional_value_flag(name) && !is_first_only_flag(name);
}

class LegacyOptionCallbacks {
 public:
  // Replay only the old lexer consumption, not its semantics. In particular,
  // required numeric options can consume a following flag as their raw value.
  LegacyOptionCallbacks(int option_num, char* option_str[]) : known_flags_(SMR_FLAGS, SMR_FLAGS + SMR_FLAG_COUNT) {
    std::unordered_set<std::string> seen_first_only;
    for (int i = 1; i < option_num; ++i) {
      const std::string name(option_str[i]);
      if (known_flags_.find(name) == known_flags_.end()) continue;
      positions_[name].push_back(i);
      if (is_valueless_flag(name)) continue;

      if (is_optional_value_flag(name)) {
        if (i + 1 < option_num && !smr::has_prefix(option_str[i + 1], "--")) ++i;
      } else if (is_first_only_flag(name)) {
        if (seen_first_only.insert(name).second && i + 1 < option_num) ++i;
      } else if (i + 1 < option_num) {
        ++i;
      } else {
        trailing_required_index_ = i;
      }
    }
  }

  int next(const std::string& name) {
    return positions_.at(name).at(counts_[name]++);
  }

  int trailing_required_index() const {
    return trailing_required_index_;
  }

 private:
  std::unordered_set<std::string> known_flags_;
  std::unordered_map<std::string, std::vector<int>> positions_;
  std::unordered_map<std::string, int> counts_;
  int trailing_required_index_ = -1;
};

void apply_legacy_occurrence(const std::string& name, int option_num, char* option_str[], CliOptions& options,
                             LegacyOptionCallbacks& callbacks) {
  const int index = callbacks.next(name);
  // Keep the following raw token: optional-value branches inspect it and may
  // rewind. single_occurrence prevents that token from being applied twice.
  std::vector<char*> occurrence{option_str[index]};
  if (index + 1 < option_num) occurrence.push_back(option_str[index + 1]);
  occurrence.push_back(nullptr);
  options = parse_options(static_cast<int>(occurrence.size()) - 1, occurrence.data(), options, true);
}

CLI::callback_t make_legacy_callback(const std::string& name, int option_num, char* option_str[], CliOptions& options,
                                     LegacyOptionCallbacks& callbacks) {
  return [name, option_num, option_str, &options, &callbacks](const CLI::results_t&) -> bool {
    apply_legacy_occurrence(name, option_num, option_str, options, callbacks);
    return true;
  };
}

}  // namespace

CliOptions parse_options(int option_num, char* option_str[]) {
  CliOptions options;
  CLI::App app{"SMR options"};
  app.set_help_flag();
  app.allow_extras();
  LegacyOptionCallbacks callbacks(option_num, option_str);
  const int trailing_required_index = callbacks.trailing_required_index();

  for (const char* flag : SMR_FLAGS) {
    const std::string name(flag);
    auto* option = app.add_option(name, make_legacy_callback(name, option_num, option_str, options, callbacks));
    if (is_valueless_flag(name)) option->expected(0);
    else if (uses_required_arity(name)) option->expected(1);
    else option->expected(0, 1);
    option->trigger_on_parse();
  }

  try {
    // CLI11 would otherwise reject a trailing required value before the old
    // branch can issue its own diagnostic (or perform its original conversion).
    app.parse(trailing_required_index >= 0 ? trailing_required_index : option_num, option_str);
    if (trailing_required_index >= 0) {
      apply_legacy_occurrence(option_str[trailing_required_index], option_num, option_str, options, callbacks);
    }
  } catch (const CLI::ParseError&) {
    // Unknown tokens retain the pre-scan diagnostic; an argument mismatch can
    // only be a missing required value and uses the old per-flag diagnostic.
    FLAGS_VALID_CK(option_num, option_str);
    FLAG_VALID_CK(option_str[option_num - 1], nullptr);
  }
  return options;
}

static SmrRequest make_smr_request(const CliOptions& options, char* out_file_name, const RuntimeContext& runtime,
                                   const AnalysisOptions& analysis_options) {
  SmrRequest request;
  request.out_file_name_ = out_file_name;
  request.b_file_name_ = options.b_file_name_;
  request.bld_file_name_ = options.bld_file_name_;
  request.gwas_file_name_ = options.gwas_file_name_;
  request.eqtl_file_name_ = options.eqtl_file_name_;

  request.indilst_name_ = options.indilst_name_;
  request.indilst2remove_ = options.indilst2remove_;
  request.snplst_name_ = options.snplst_name_;
  request.snplst2exclde_ = options.snplst2exclde_;
  request.problst_name_ = options.problst_name_;
  request.problst2exclde_ = options.problst2exclde_;
  request.genelist_name_ = options.genelist_name_;
  request.prbseqregion_ = options.prbseqregion_;
  request.targetsnpproblst_name_ = options.targetsnpproblst_name_;
  request.snpproblst_name_ = options.snpproblst_name_;

  request.b_flag_ = options.b_flag_;
  request.maf_ = options.maf_;
  request.p_hetero_ = options.p_hetero_;
  request.ld_prune_ = options.ld_prune_;
  request.ld_min_ = options.ld_min_;
  request.m_hetero_ = options.m_hetero_;
  request.opt_hetero_ = options.opt_hetero_;
  request.p_smr_ = options.p_smr_;
  request.ref_snp_ = options.ref_snp_;
  request.heidioff_flag_ = options.heidioff_flag_;
  request.heidiskipthresh_ = options.heidiskipthresh_;
  request.cis_flag_ = options.cis_flag_;
  request.cis_itvl_ = options.cis_itvl_;
  request.threshpsmrest_ = options.threshpsmrest_;
  request.new_het_mth_ = options.new_het_mth_;
  request.opt_slct_flag_ = options.opt_slct_flag_;
  request.sampleoverlap_ = options.sampleoverlap_;
  request.pmecs_ = options.pmecs_;
  request.minsnpcor_ = options.minsnpcor_;
  request.trans_itvl_ = options.trans_itvl_;
  request.trans_thres_ = options.trans_thres_;

  request.chr_ = options.chr_;
  request.prbchr_ = options.prbchr_;
  request.snpchr_ = options.snpchr_;
  request.prbname_ = options.prbname_;
  request.fromprbname_ = options.fromprbname_;
  request.toprbname_ = options.toprbname_;
  request.prb_wind_ = options.prb_wind_;
  request.fromprbkb_ = options.fromprbkb_;
  request.toprbkb_ = options.toprbkb_;
  request.prbwind_flag_ = options.prbwind_flag_;
  request.genename_ = options.genename_;
  request.snprs_ = options.snprs_;
  request.fromsnprs_ = options.fromsnprs_;
  request.tosnprs_ = options.tosnprs_;
  request.snp_wind_ = options.snp_wind_;
  request.fromsnpkb_ = options.fromsnpkb_;
  request.tosnpkb_ = options.tosnpkb_;
  request.snpwind_flag_ = options.snpwind_flag_;

  request.diff_freq_ = options.diff_freq_;
  request.diff_freq_ratio_ = options.diff_freq_ratio_;
  request.runtime_ = runtime;
  request.analysis_options_ = analysis_options;
  return request;
}

static MultiSmrRequest make_multi_smr_request(const CliOptions& options, char* out_file_name,
                                              const RuntimeContext& runtime, const AnalysisOptions& analysis_options) {
  MultiSmrRequest request;
  request.base_ = make_smr_request(options, out_file_name, runtime, analysis_options);
  request.eqtllist_file_name_ = options.eqtllist_file_name_;
  request.eqtllist_index_ = options.eqtllist_index_;
  request.setlst_name_ = options.setlst_name_;
  request.gene_anno_name_ = options.gene_anno_name_;
  request.set_wind_ = options.set_wind_;
  request.ld_prune_multi_ = options.ld_prune_multi_;
  request.enable_gwas_comments_ = options.enable_gwas_comments_;
  return request;
}

static MetaRequest make_meta_request(const CliOptions& options, char* out_file_name) {
  MetaRequest request;
  request.besdlist_file_name_ = options.eqtlsmaslst_name_;
  request.out_file_name_ = out_file_name;
  request.meta_mth_ = options.meta_mtd_;
  request.pmecs_ = options.pmecs_;
  request.cis_flag_ = true;  // for later update. !!!
  request.cis_itvl_ = options.cis_itvl_;
  request.nmecs_ = options.nmecs_;

  request.problst_name_ = options.problst_name_;
  request.problst2exclde_ = options.problst2exclde_;
  request.genelist_name_ = options.genelist_name_;
  request.chr_ = options.chr_;
  request.prbchr_ = options.prbchr_;
  request.prbname_ = options.prbname_;
  request.fromprbname_ = options.fromprbname_;
  request.toprbname_ = options.toprbname_;
  request.prb_wind_ = options.prb_wind_;
  request.fromprbkb_ = options.fromprbkb_;
  request.toprbkb_ = options.toprbkb_;
  request.prbwind_flag_ = options.prbwind_flag_;
  request.genename_ = options.genename_;

  request.snplst_name_ = options.snplst_name_;
  request.snplst2exclde_ = options.snplst2exclde_;
  request.snpchr_ = options.snpchr_;
  request.snprs_ = options.snprs_;
  request.fromsnprs_ = options.fromsnprs_;
  request.tosnprs_ = options.tosnprs_;
  request.snp_wind_ = options.snp_wind_;
  request.fromsnpkb_ = options.fromsnpkb_;
  request.tosnpkb_ = options.tosnpkb_;
  request.snpwind_flag_ = options.snpwind_flag_;
  request.num_threads_ = options.thread_num_;
  return request;
}

void dispatch_options(const CliOptions& options) {
#ifndef __APPLE__
  #if defined _WIN64 || defined _WIN32
  omp_set_num_threads(options.thread_num_);
  #else
  std::stringstream ss;
  ss << options.thread_num_;
  setenv("OMP_NUM_THREADS", ss.str().c_str(), 1);
  omp_set_num_threads(options.thread_num_);

  #endif
#endif

  std::cout << std::endl;
  char default_out_name[] = "smr";
  char* out_file_name = options.out_file_name_ != nullptr ? options.out_file_name_ : default_out_name;
  const RuntimeContext runtime{options.thread_num_, false};
  const AnalysisOptions analysis_options{options.force_freq_check_, options.max_num_ld_};
  SmrRequest smr_request;
  if (options.smr_flag_)
    smr_request = make_smr_request(options, out_file_name, runtime, analysis_options);
  MultiSmrRequest multi_smr_request;
  if (options.ssmrflg_)
    multi_smr_request = make_multi_smr_request(options, out_file_name, runtime, analysis_options);
  MetaRequest meta_request;
  if (options.metaflg_)
    meta_request = make_meta_request(options, out_file_name);

  /*
      show sample size/
      eqtlFileName: eqtl summary data file prefix.
   */
  if (options.shownflag_) shown(options.eqtl_file_name_);
  /*
      make bld file from
   */
  else if (options.make_bld_flag_)
    ld_report(out_file_name, options.b_file_name_, options.indilst_name_, options.indilst2remove_, options.snplst_name_, options.snplst2exclde_, options.chr_, options.snprs_, options.maf_, options.ldr_,
              options.ldr2_, options.ld_wind_);

  else if (options.make_besd_flag_ && (options.mateqtlflag_ || options.fastqtlnflag_ || options.fastqtlpflag_ || options.qtltoolsnflag_ || options.qtltoolspflag_))
    make_besd_fmat(options.eqtl_file_name_, out_file_name, options.mateqtlflag_, options.fastqtlnflag_, options.fastqtlpflag_, options.qtltoolsnflag_, options.qtltoolspflag_,
                   options.addn_);

  else if (options.make_besd_flag_ && (options.gctaflag_ || options.plinkflag_ || options.gemmaflag_ || options.boltflag_ || options.merlinflag_))
    make_besd(out_file_name, options.syllabus_name_, options.gctaflag_, options.plinkflag_, options.gemmaflag_, options.merlinflag_, options.boltflag_, options.save_dense_flag_,
              options.cis_itvl_, options.trans_itvl_, options.trans_thres_, options.rest_thres_, options.genouni_, options.addn_);

  /* Make besd file from qfile. use --qfile and --make-besd flags to trigger this function.
     The varible make_besd_flag == True and queryfileflg == True if these two flag added, and
     varble queryFileName == qfile_name.

     Arguments:
         queryFileName: qfile name.
         cis_itvl: dafault is 2000kbp
         trans_itvl: default is 1000kbp.
         addn: default is -9.
   */
  else if (options.make_besd_flag_ && options.queryfileflg_)
    make_besd_by_qfile(options.query_file_name_, out_file_name, options.save_dense_flag_, options.cis_itvl_, options.trans_itvl_, options.trans_thres_, options.rest_thres_, options.addn_);

  else if (options.metaflg_)
    meta(meta_request);

  else if (options.combine_flg_ && !options.metaflg_)
    combine_besd(options.eqtlsmaslst_name_, out_file_name, options.save_dense_flag_, options.cis_itvl_, options.trans_itvl_, options.trans_thres_, options.rest_thres_, options.genouni_,
                options.addn_);

  else if (options.save_dense_flag_)
    make_full_besd(out_file_name, options.eqtl_file_name_, options.snplst_name_, options.problst_name_, options.b_flag_, options.make_besd_flag_, options.snplst2exclde_,
                   options.problst2exclde_, options.cis_itvl_, options.genelist_name_, options.chr_, options.prbchr_, options.prbname_, options.fromprbname_, options.toprbname_, options.prb_wind_,
                   options.fromprbkb_, options.toprbkb_, options.prbwind_flag_, options.genename_, options.snpchr_, options.snprs_, options.fromsnprs_, options.tosnprs_, options.snp_wind_, options.fromsnpkb_,
                   options.tosnpkb_, options.snpwind_flag_, options.cis_flag_, options.addn_);

  else if (options.make_besd_flag_)
    make_sparse_besd(options.eqtl_file_name_, out_file_name, options.cis_itvl_, options.trans_itvl_, options.trans_thres_, options.rest_thres_, options.genelist_name_, options.chr_, options.prbchr_,
                     options.prbname_, options.fromprbname_, options.toprbname_, options.prb_wind_, options.fromprbkb_, options.toprbkb_, options.prbwind_flag_, options.genename_, options.snpchr_, options.snprs_,
                     options.fromsnprs_, options.tosnprs_, options.snp_wind_, options.fromsnpkb_, options.tosnpkb_, options.snpwind_flag_, options.cis_flag_, options.snplst_name_, options.problst_name_,
                     options.snplst2exclde_, options.problst2exclde_, options.qcflag_, options.qcmtd_, options.z_thresh_, options.extract_cis_only_, options.prbseqregion_, options.ptech_,
                     options.pinsnp_, options.pexsnp_, options.addn_);

  else if (options.plotflg_ && options.eqtl_file_name2_ != nullptr)
    plot_triple(out_file_name, options.b_file_name_, options.gwas_file_name_, options.eqtl_file_name2_, options.eqtl_file_name_, options.maf_, options.indilst_name_, options.snplst_name_,
                options.p_hetero_, options.ld_prune_, options.m_hetero_, options.opt_hetero_, options.indilst2remove_, options.snplst2exclde_, options.p_smr_, options.ref_snp_, options.cis_itvl_,
                options.prbname_, options.prb_wind_, options.prbwind_flag_, options.snpchr_, options.snprs_, options.fromsnprs_, options.tosnprs_, options.snp_wind_, options.fromsnpkb_, options.tosnpkb_,
                options.snpwind_flag_, options.cis_flag_, options.gene_anno_name_, options.pthres_me2esmr_, options.threshpsmrest_, options.new_het_mth_, options.threshphet_,
                options.opt_slct_flag_, options.ld_min_, options.sampleoverlap_, options.pmecs_, options.minsnpcor_, options.targetsnpproblst_name_, options.diff_freq_,
                options.diff_freq_ratio_, options.heidiskipthresh_, runtime, analysis_options);

  else if (options.plotflg_)
    plot_newheidi(out_file_name, options.b_file_name_, options.gwas_file_name_, options.eqtl_file_name_, options.maf_, options.indilst_name_, options.snplst_name_, options.problst_name_, options.b_flag_,
                  options.p_hetero_, options.ld_prune_, options.m_hetero_, options.opt_hetero_, options.indilst2remove_, options.snplst2exclde_, options.problst2exclde_, options.p_smr_,
                  options.ref_snp_, options.heidioff_flag_, options.cis_itvl_, options.genelist_name_, options.chr_, options.prbchr_, options.prbname_, options.fromprbname_, options.toprbname_, options.prb_wind_,
                  options.fromprbkb_, options.toprbkb_, options.prbwind_flag_, options.genename_, options.snpchr_, options.snprs_, options.fromsnprs_, options.tosnprs_, options.snp_wind_, options.fromsnpkb_,
                  options.tosnpkb_, options.snpwind_flag_, options.cis_flag_, options.gene_anno_name_, options.threshpsmrest_, options.new_het_mth_, options.threshphet_, options.ld_min_,
                  options.sampleoverlap_, options.pmecs_, options.minsnpcor_, options.diff_freq_, options.diff_freq_ratio_, runtime, analysis_options);

  // step 1, smr_e2e is in SMR_data.cpp
  else if (options.eqtl_file_name2_ != nullptr)
    smr_e2e(out_file_name, options.b_file_name_, options.eqtl_file_name2_, options.eqtl_file_name_, options.maf_, options.indilst_name_, options.snplst_name_, options.problst_name_,
            options.oproblst_name_, options.eproblst_name_, options.b_flag_, options.p_hetero_, options.ld_prune_, options.m_hetero_, options.opt_hetero_, options.indilst2remove_, options.snplst2exclde_,
            options.problst2exclde_, options.oproblst2exclde_, options.eproblst2exclde_, options.p_smr_, options.ref_snp_, options.heidioff_flag_, options.heidiskipthresh_, options.cis_itvl_,
            options.traitlst_name_, options.outcome_prb_wind_, options.oprobe_, options.eprobe_, options.oprobe2rm_, options.eprobe2rm_, options.threshpsmrest_, options.new_het_mth_,
            options.opt_slct_flag_, options.ld_min_, options.cis2all_, options.sampleoverlap_, options.pmecs_, options.minsnpcor_, options.ssmrflg_, options.set_wind_, options.ld_prune_multi_,
            options.targetsnpproblst_name_, options.snpproblst_name_, options.diff_freq_, options.diff_freq_ratio_, runtime, analysis_options);

  // Query by p_value. triggered by --query flag. and lookup_flag will be set to true
  // by this flag.
  else if (options.lookup_flag_) {
    if (options.bld_file_name_)
      lookup(out_file_name, options.bld_file_name_, options.snplst_name_, options.snplst2exclde_, options.chr_, options.snprs_, options.snp2rm_, options.fromsnprs_, options.tosnprs_, options.snp_wind_,
             options.snpwind_flag_, options.fromsnpkb_, options.tosnpkb_, options.ld_wind_);

    /*  if --bld flag is not used and --beqtl-summary should used to indicat beqtl summary
        Fuctions:
            filter eqtl summary data by conditions.
        Argument:
            out_file_name: set by --out flag.
            eqtlFileName: set by --beqtl-summary flag.
            snplstName: list file name which contain snp name want to extract. set by --extract-snp flag.
            problstName: list file name which contain probe name want to extract. set by --extract-probe flag.
            genelistName: list file name which contain gene want to extract, set by --genes flag.
            plookup: p value set by --query. default is 5e-8.
            bFlag: bool set by --beqtl-summary, default is false.
            chr: set by --chr flag, default = 0.
            prbchr: set by --prob-chr, default = 0.
            snpchr: set by --snp-chr, default = 0.
            snprs:
            fromsnprs:
            tosnprs:
            prbname: set by --probe flag, indicat extract snp of this probe.
            fromprbname:
            toprbname:
            snpWind:
            prbWind:
            genename:
            fromsnpkb:
            tosnpkb:
            fromprbkb:
            toprbkb:
            snpwindFlag:
            prbwindFlag:
            cis_flag:
            cis_itvl:
            snpproblstName:
     */
    else
      lookup(out_file_name, options.eqtl_file_name_, options.snplst_name_, options.problst_name_, options.genelist_name_, options.plookup_, options.b_flag_, options.chr_, options.prbchr_, options.snpchr_,
             options.snprs_, options.fromsnprs_, options.tosnprs_, options.prbname_, options.fromprbname_, options.toprbname_, options.snp_wind_, options.prb_wind_, options.genename_, options.fromsnpkb_, options.tosnpkb_,
             options.fromprbkb_, options.toprbkb_, options.snpwind_flag_, options.prbwind_flag_, options.cis_flag_, options.cis_itvl_, options.snpproblst_name_);
  } else if (options.count_cis_flag_)
    // output top-SNP in the cis-regions
    count_cis(out_file_name, options.eqtl_file_name_, options.cis_thres_, options.cis_itvl_);

  else if (options.count_trans_flag_)
    // output top-SNP in the trans-regions. trans-region is defined as the region aside of the cis_itvl
    count_trans(out_file_name, options.eqtl_file_name_, options.trans_thres_, options.cis_itvl_, options.trans_itvl_);

  else if (options.freq_name_) update_freq(options.eqtl_file_name_, options.freq_name_);

  else if (options.refepi_name_ || options.refesi_name_) {
    if (options.refepi_name_) update_epi_file(options.eqtl_file_name_, options.refepi_name_);
    if (options.refesi_name_) update_esi_file(options.eqtl_file_name_, options.refesi_name_);
  }

  else if (options.recodeflg_)
    make_cojo(out_file_name, options.eqtl_file_name_, options.snplst_name_, options.snplst2exclde_, options.problst_name_, options.problst2exclde_, options.genelist_name_, options.b_flag_);

  else if (options.ssmrflg_ && options.eqtl_file_name_) {
    smr_multiple_snp(multi_smr_request);
  }

  else if (options.ssmrflg_ && options.eqtllist_file_name_) {
    smr_multiple_snp_v2(multi_smr_request);
  }

  else if (options.smr_flag_ && !options.smr_trans_flag_)
    run_smr(smr_request);

  else if (options.est_effe_spl_size_flg_)
    est_effect_splsize(options.eqtlsmaslst_name_, options.eqtl_file_name_, options.snplst_name_, options.problst_name_, options.snplst2exclde_, options.problst2exclde_, options.p_smr_);

  else if (options.smr_flag_ && options.smr_trans_flag_)
    smr_trans_region(smr_request);
}

void run(int option_num, char* option_str[]) {
  dispatch_options(parse_options(option_num, option_str));
}

}  // namespace smr::cli
