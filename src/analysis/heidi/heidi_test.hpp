#pragma once

#include <string>
#include <vector>

#include "SMR_data.hpp"

namespace smr {

void get_square_idxes(std::vector<int>& sn_ids, VectorXd& zsxz, double threshold);
void get_square_ldpruning_idxes(std::vector<int>& sn_ids, VectorXd& zsxz, double threshold, VectorXd& ld_v, long maxid,
                                double ld_top);
void est_cov_bxy(MatrixXd& covbxy, VectorXd& _zsxz, VectorXd& _bxy, VectorXd& _seyz, VectorXd& _bxz,
                 MatrixXd& _LD_heidi);
void est_cov_bxy_so(MatrixXd& covbxy, VectorXd& _byz, VectorXd& _bxz, VectorXd& _seyz, VectorXd& _sexz,
                    MatrixXd& _LD_heidi, double theta);
double bxy_hetero3(VectorXd& _byz, VectorXd& _bxz, VectorXd& _seyz, VectorXd& _sexz, VectorXd& _zsxz,
                   MatrixXd& _LD_heidi, long* snp_num);
float bxy_mltheter_so(VectorXd& _byz, VectorXd& _bxz, VectorXd& _seyz, VectorXd& _sexz, VectorXd& _zsxz,
                      MatrixXd& _LD_heidi, long* snp_num, double theta);
double heidi_test(BedData* bdata, SmrWorkspace* smrwk, long maxid, double ld_top, double threshold, int m_hetero, long& nsnp);
double heidi_test_new(BedData* bdata, SmrWorkspace* smrwk, double ldr2_top, double threshold, int m_hetero, long& nsnp,
                      double ld_min, int opt_hetero, bool sampleoverlap, double theta);
double heidi_test_new(LdData* ldinfo, FILE* ldfptr, SmrWorkspace* smrwk, double ldr2_top, double threshold, int m_hetero,
                      long& nsnp, double ld_min, int opt_hetero, bool sampleoverlap, double theta);
double heidi_test_ref_new(BedData* bdata, SmrWorkspace* smrwk, double ldr2_top, double threshold, int m_hetero, long& nsnp,
                          int refid, double ld_min, int opt_hetero, bool sampleoverlap, double theta);
double heidi_test_ref_new(LdData* ldinfo, FILE* ldfptr, SmrWorkspace* smrwk, double ldr2_top, double threshold, int m_hetero,
                          long& nsnp, int refid, double ld_min, int opt_hetero, bool sampleoverlap, double theta);
void update_snidx(SmrWorkspace* smrwk, std::vector<int>& sn_ids, int max_snp_slct, std::string forwhat);
void extract_smrwk(SmrWorkspace* smrwk, std::vector<int>& sn_ids, SmrWorkspace* smrwk2);
void rm_cor_sbat(const MatrixXd& R, double R_cutoff, int m, std::vector<int>& rm_ID1);
void update_smrwk_x(SmrWorkspace* smrwk, std::vector<int>& sn_ids, MatrixXd& X);

}  // namespace smr
