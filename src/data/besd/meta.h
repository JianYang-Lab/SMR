// BESD meta-analysis and MeCS combination.

#pragma once

#include "analysis/meta_analysis.h"

namespace smr {

struct smr_probeinfo {
  int* ptr_;
  char* probe_id_;
  char* genename_;
  char* esdpath_;
  char* bfilepath_;
  int probechr_;
  int gd_;
  int bp_;
  char orien_;
};

struct smr_snpinfo {
  int* rstr_;
  bool* revs_;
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

void meta(char* besdlistFileName, char* outFileName, int meta_mth, double pthresh, bool cis_flag, int cis_itvl,
          int nmecs, char* problstName, char* problst2exclde, char* genelistName, int chr, int prbchr,
          const char* prbname, char* fromprbname, char* toprbname, int prbWind, int fromprbkb, int toprbkb,
          bool prbwindFlag, char* genename, char* snplstName, char* snplst2exclde, int snpchr, char* snprs,
          char* fromsnprs, char* tosnprs, int snpWind, int fromsnpkb, int tosnpkb, bool smpwindFlag, int num_threads);
}  // namespace smr
