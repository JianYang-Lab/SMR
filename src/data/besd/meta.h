// BESD meta-analysis and MeCS combination.

#pragma once

namespace smr {
void meta(char* besdlistFileName, char* outFileName, int meta_mth, double pthresh, bool cis_flag, int cis_itvl,
          int nmecs, char* problstName, char* problst2exclde, char* genelistName, int chr, int prbchr,
          const char* prbname, char* fromprbname, char* toprbname, int prbWind, int fromprbkb, int toprbkb,
          bool prbwindFlag, char* genename, char* snplstName, char* snplst2exclde, int snpchr, char* snprs,
          char* fromsnprs, char* tosnprs, int snpWind, int fromsnpkb, int tosnpkb, bool smpwindFlag, int num_threads);
}  // namespace smr
