#include "workflows/multi_smr_workflow.h"

#include <ctime>
#include <iostream>
#include <stdexcept>

#include "analysis/multi_smr.h"
#include "data/summary/gwas_reader.hpp"

namespace smr {

void smr_multiple_snp(char* outFileName, char* bFileName, char* bldFileName, char* gwasFileName, char* eqtlFileName,
                     double maf, char* indilstName, char* snplstName, char* problstName, bool bFlag, double p_hetero,
                     double ld_top, int m_hetero, int opt_hetero, char* indilst2remove, char* snplst2exclde,
                     char* problst2exclde, double p_smr, char* refSNP, bool heidioffFlag, double heidiskipthresh,
                     int cis_itvl, char* genelistName, int chr, int prbchr, char* prbname, char* fromprbname,
                     char* toprbname, int prbWind, int fromprbkb, int toprbkb, bool prbwindFlag, char* genename,
                     int snpchr, char* snprs, char* fromsnprs, char* tosnprs, int snpWind, int fromsnpkb, int tosnpkb,
                     bool snpwindFlag, bool cis_flag, char* setlstName, char* geneAnnoFileName, int expanWind,
                     double ld_min, double threshpsmrest, bool sampleoverlap, double pmecs, int minCor,
                     double ld_top_multi, double afthresh, double percenthresh, bool enableGwasComments, const RuntimeContext& runtime, const AnalysisOptions& analysis_options) {
  if (gwasFileName == nullptr)
    throw std::runtime_error("Error: please input GWAS summary data for SMR analysis by the flag --gwas-summary.");

  GwasData gdata;

  long int readGwasStart = time(nullptr);

  read_gwas_data(&gdata, gwasFileName, enableGwasComments);

  long int readGwasEnd = time(nullptr);
  long int readGwasUsed = readGwasEnd - readGwasStart;
  std::cout << "read gwas computation time:" << readGwasUsed << std::endl;

  smr_multiple_snp_core(gdata, outFileName, bFileName, bldFileName, eqtlFileName, nullptr, false, maf, indilstName,
                       snplstName, problstName, bFlag, p_hetero, ld_top, m_hetero, opt_hetero, indilst2remove,
                       snplst2exclde, problst2exclde, p_smr, refSNP, heidioffFlag, heidiskipthresh, cis_itvl,
                       genelistName, chr, prbchr, prbname, fromprbname, toprbname, prbWind, fromprbkb, toprbkb,
                       prbwindFlag, genename, snpchr, snprs, fromsnprs, tosnprs, snpWind, fromsnpkb, tosnpkb,
                       snpwindFlag, cis_flag, setlstName, geneAnnoFileName, expanWind, ld_min, threshpsmrest,
                       sampleoverlap, pmecs, minCor, ld_top_multi, afthresh, percenthresh, enableGwasComments,
                       outFileName, runtime, analysis_options);
}

}  // namespace smr
