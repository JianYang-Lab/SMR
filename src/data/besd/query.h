// BESD query, recode and effective sample-size estimation.

#pragma once

namespace SMRDATA {
void est_effect_splsize(char* eqtlsmaslstName, char* eqtlFileName, char* snplstName, char* problstName,
                        char* snplst2exclde, char* problst2exclde, float thres);
void make_cojo(char* outFileName, char* eqtlFileName, char* snplstName, char* snplst2exclde, char* problstName,
               char* problst2exclde, char* genelistName, bool bFlag);
void lookup(char* outFileName, char* eqtlFileName, char* snplstName, char* problstName, char* genelistName,
            double plookup, bool bFlag, int chr, int prbchr, int snpchr, char* snprs, char* fromsnprs, char* tosnprs,
            char* prbname, char* fromprbname, char* toprbname, int snpWind, int prbWind, char* genename,
            int fromsnpkb, int tosnpkb, int fromprbkb, int toprbkb, bool snpwindFlag, bool prbwindFlag, bool cis_flag,
            int cis_itvl, char* snpproblstName);
}  // namespace SMRDATA
