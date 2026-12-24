#pragma once

namespace smr {

struct MetaRequest {
  char* besdlist_file_name_ = nullptr;
  char* out_file_name_ = nullptr;
  int meta_mth_ = 0;
  double pmecs_ = 0.01;
  bool cis_flag_ = false;
  int cis_itvl_ = 2000;
  int nmecs_ = 100;

  char* problst_name_ = nullptr;
  char* problst2exclde_ = nullptr;
  char* genelist_name_ = nullptr;
  int chr_ = 0;
  int prbchr_ = 0;
  const char* prbname_ = nullptr;
  char* fromprbname_ = nullptr;
  char* toprbname_ = nullptr;
  int prb_wind_ = 1000;
  int fromprbkb_ = -9;
  int toprbkb_ = -9;
  bool prbwind_flag_ = false;
  char* genename_ = nullptr;

  char* snplst_name_ = nullptr;
  char* snplst2exclde_ = nullptr;
  int snpchr_ = 0;
  char* snprs_ = nullptr;
  char* fromsnprs_ = nullptr;
  char* tosnprs_ = nullptr;
  int snp_wind_ = 50;
  int fromsnpkb_ = -9;
  int tosnpkb_ = -9;
  bool snpwind_flag_ = false;

  int num_threads_ = 1;
};

void meta(const MetaRequest& request);

}  // namespace smr
