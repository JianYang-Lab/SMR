// BESD import from external summary formats.
//
// Created by Futao Zhang on 10/06/2016.
// Copyright (c) 2016 Futao Zhang. All rights reserved.
// Modified by fanghl 20210412

#pragma once

#include <cstdio>
#include <vector>

extern FILE* techeQTLfile;

namespace smr {

struct probeinfolst {
  char* probe_id_;
  char* genename_;
  char* esdpath_;
  char* bfilepath_;
  int probechr_;
  int gd_;
  int bp_;
  char orien_;
  int start_;
  int end_;
};

struct snpinfolst {
  char* snprs_;
  char* a1_;
  char* a2_;
  int snpchr_;
  int gd_;
  int bp_;
  float beta_;
  float se_;
  float freq_;
  float estn_;
};

void make_besd(char* outFileName, char* syllabusName, bool gctaflag, bool plinkflag, bool gemmaflag, bool merlinflag,
               bool boltflag, bool save_dense_flag, int cis_itvl, int trans_itvl, float transThres, float restThres,
               bool samegeno, int addn);
void make_besd_by_qfile(char* qfile, char* outFileName, bool save_dense_flag, int cis_itvl, int trans_itvl,
                       float transThres, float restThres, int addn);
void make_besd_fmat(char* fmatfileName, char* outFileName, bool mateqtlflag, bool fastnflag, bool fastpflag,
                    bool qtltoolsnflag, bool qtltoolspflag, int addn);
void slct_sparse_per_prb(std::vector<int>& slct_idx, probeinfolst* prbifo, std::vector<snpinfolst>& snpinfo,
                         long cis_itvl, long trans_itvl, double transThres, double restThres, FILE* logfile,
                         bool extract_cis_only, bool techHit = false);
}  // namespace smr
