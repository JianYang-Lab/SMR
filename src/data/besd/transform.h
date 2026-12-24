// BESD merging, subsetting and transformation.
//
// Created by Futao Zhang on 15/06/2016.
// Copyright (c) 2016 Futao Zhang. All rights reserved.

#pragma once

#include <cstdint>
#include <string>
#include <vector>

#include "data/besd/import.h"

namespace smr {

struct probeinfolst2 {
  std::vector<std::string> besdpath_;
  char* probe_id_;
  char* genename_;
  int probechr_;
  int gd_;
  int bp_;
  char orien_;
  std::uint64_t vnum_;
  std::uint32_t* rowid_;
  float* beta_se_;
  snpinfolst* sinfo_;
};

struct info4trans {
  char* snprs_;
  char* a1_;
  char* a2_;
  int snpchr_;
  int gd_;  // to store curID
  int bp_;
  float beta_;
  float se_;
  float freq_;
  float byz_;
  float seyz_;
  float pyz_;
};

struct F2Prb {
  std::vector<int> pid_;
  std::string besdpath_;
};

void combine_besd(char* eqtlsmaslstName, char* outFileName, bool save_dense_flag, int cis_itvl, int trans_itvl,
                 float transThres, float restThres, bool genouni, int addn);
void make_sparse_besd(char* eqtlFileName, char* outFileName, int cis_itvl, int trans_itvl, float transThres,
                      float restThres, char* genelistName, int chr, int prbchr, char* prbname, char* fromprbname,
                      char* toprbname, int prbWind, int fromprbkb, int toprbkb, bool prbwindFlag, char* genename,
                      int snpchr, char* snprs, char* fromsnprs, char* tosnprs, int snpWind, int fromsnpkb, int tosnpkb,
                      bool snpwindFlag, bool cis_flag, char* snplstName, char* problstName, char* snplst2exclde,
                      char* problst2exclde, bool qcflag, int qcmtd, int z_thresh, bool extract_cis_only,
                      char* prbseqregion, double ptech, double pinsnp, double pexsnp, int addn);
}  // namespace smr
