#pragma once

namespace smr::cli {

// Complete parsed configuration for one legacy SMR invocation. Path pointers
// refer to argv and remain valid for the lifetime of the dispatch call.
struct CliOptions {
    char* out_file_name_ = nullptr;
    int thread_num_ = 1;
    bool force_freq_check_ = true;
    int max_num_ld_ = 500;
    char* b_file_name_ = nullptr;
    char* gwas_file_name_ = nullptr;
    char* eqtl_file_name_ = nullptr;
    char* eqtllist_file_name_ = nullptr;
    int eqtllist_index_ = 0;
    char* indilst_name_ = nullptr;
    char* snplst_name_ = nullptr;
    char* indilst2remove_ = nullptr;
    char* snplst2exclde_ = nullptr;
    char* problst2exclde_ = nullptr;
    char* eproblst2exclde_ = nullptr;
    char* oproblst2exclde_ = nullptr;
    bool b_flag_ = false;  // for binary file
    double maf_ = 0.0;
    double p_hetero_ = 1.5654e-3;
    double p_smr_ = 5.0e-8;
    double ld_prune_ = 0.9;
    double ld_min_ = 0.05;
    double ld_prune_multi_ = 0.1;
    unsigned int m_hetero_ = 3;
    int opt_hetero_ = 20;
    bool smr_flag_ = true;
    bool smr_trans_flag_ = false;

    // for data management
    bool make_besd_flag_ = false;
    char* problst_name_ = nullptr;
    char* eproblst_name_ = nullptr;
    char* oproblst_name_ = nullptr;
    char* targetsnpproblst_name_ = nullptr;
    char* snpproblst_name_ = nullptr;
    char* e_file_name_ = nullptr;
    bool ereml_flag_ = false;
    double pexsnp_ = -9;
    double pinsnp_ = -9;

    // for filtering
    bool cis_flag_ = false;
    int cis_itvl_ = 2000;
    int trans_itvl_ = 1000;
    double trans_thres_ = 5.0e-8;
    double cis_thres_ = 5.0e-8;
    double rest_thres_ = 1.0e-5;

    // for lookup
    double plookup_ = 5e-8;
    bool lookup_flag_ = false;
    char* genelist_name_ = nullptr;
    int chr_ = 0;
    int prbchr_ = 0;
    int snpchr_ = 0;
    char* snprs_ = nullptr;
    char* snp2rm_ = nullptr;
    char* prbname_ = nullptr;
    char* fromsnprs_ = nullptr;
    char* tosnprs_ = nullptr;
    char* fromprbname_ = nullptr;
    char* toprbname_ = nullptr;
    int snp_wind_ = 50;    // Kb
    int prb_wind_ = 1000;  // Kb
    char* genename_ = nullptr;
    int fromsnpkb_ = -9;
    int tosnpkb_ = -9;
    int fromprbkb_ = -9;
    int toprbkb_ = -9;
    bool snpwind_flag_ = false;
    bool prbwind_flag_ = false;

    char* ref_snp_ = nullptr;
    bool heidioff_flag_ = false;
    double heidiskipthresh_ = 1.0;

    bool combine_flg_ = false;
    char* eqtlsmaslst_name_ = nullptr;
    char* gwas_file_name2_ = nullptr;
    char* eqtl_file_name2_ = nullptr;  // for the outcome trait
    char* traitlst_name_ = nullptr;
    bool plotflg_ = false;
    char* syllabus_name_ = nullptr;
    bool gctaflag_ = false;
    bool plinkflag_ = false;
    bool gemmaflag_ = false;
    bool merlinflag_ = false;
    bool boltflag_ = false;
    bool mateqtlflag_ = false;
    bool fastqtlnflag_ = false;
    bool fastqtlpflag_ = false;
    bool qtltoolsnflag_ = false;
    bool qtltoolspflag_ = false;
    bool genouni_ = false;

    char* freq_name_ = nullptr;
    bool esdstd_ = false;
    char* vp_file_name_ = nullptr;

    bool metaflg_ = false;
    bool est_effe_spl_size_flg_ = false;

    // for SMR e2me
    int outcome_prb_wind_ = 2000;  // kb
    char* eprobe_ = nullptr;
    char* oprobe_ = nullptr;
    char* eprobe2rm_ = nullptr;
    char* oprobe2rm_ = nullptr;

    // for internal test
    char* smr_rlt_file_name_ = nullptr;
    bool recodeflg_ = false;

    // for setBased SMR
    char* gene_anno_name_ = nullptr;
    char* setlst_name_ = nullptr;
    int set_wind_ = -9;
    bool ssmrflg_ = false;

    char* query_file_name_ = nullptr;
    bool queryfileflg_ = false;

    bool save_dense_flag_ = false;

    double pthres_me2esmr_ = 1.0;

    double threshpsmrest_ = 1.0;
    double threshphet_ = 0.0;
    bool qcflag_ = false;
    int qcmtd_ = 0;
    int z_thresh_ = 3;
    bool new_het_mth_ = true;

    bool count_cis_flag_ = false;
    bool count_trans_flag_ = false;

    // for pick up instrument.// inflation, DO NOT USE
    bool opt_slct_flag_ = false;

    int meta_mtd_ = 0;  // 0 for meta, 1 for mecs
    double pmecs_ = 0.01;
    int nmecs_ = 100;  // the number of common SNPs to calculation the correlation in MeCS

    bool extract_cis_only_ = false;
    bool rm_technical_ = false;
    char* prbseqregion_ = nullptr;
    double ptech_ = 5.0e-8;

    int addn_ = -9;
    bool shownflag_ = false;

    char* refepi_name_ = nullptr;
    char* refesi_name_ = nullptr;

    // for molecular trait
    bool cis2all_ = false;

    bool sampleoverlap_ = false;
    int minsnpcor_ = 2;

    double diff_freq_ = 0.2;
    double diff_freq_ratio_ = 0.05;

    int ld_wind_ = 4000;
    bool ldr_ = false;
    bool ldr2_ = false;

    char* bld_file_name_ = nullptr;
    bool make_bld_flag_ = false;

    // for gwas comments
    bool enable_gwas_comments_ = false;
};

}  // namespace smr::cli
