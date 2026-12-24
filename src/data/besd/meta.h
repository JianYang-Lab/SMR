// BESD meta-analysis and MeCS combination.

#pragma once

#include <cstdint>
#include <cstdio>
#include <string>
#include <vector>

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

void combine_epi(std::vector<smr_probeinfo>& probeinfo, std::vector<std::string>& besds,
                 std::vector<std::uint64_t>& nprb, char* problstName, char* problst2exclde, char* genelistName, int chr,
                 int prbchr, const char* prbname, char* fromprbname, char* toprbname, int prbWind, int fromprbkb,
                 int toprbkb, bool prbwindFlag, char* genename);
void combine_esi(std::vector<smr_snpinfo>& snpinfo, std::vector<std::string>& besds, std::vector<std::uint64_t>& nsnp,
                 char* snplstName, char* snplst2exclde, int chr, int snpchr, char* snprs, char* fromsnprs,
                 char* tosnprs, int snpWind, int fromsnpkb, int tosnpkb, bool smpwindFlag);
void check_besds_format(std::vector<std::string>& besds, std::vector<int>& format, std::vector<int>& smpsize);
void extract_prb_sparse(FILE* fptr, std::uint64_t pid, std::uint64_t probnum, std::vector<std::uint32_t>& row_ids,
                        std::vector<float>& betases);
void extract_prb_dense(FILE* fptr, std::uint64_t pid, std::uint64_t epinum, std::uint64_t esinum,
                       std::vector<float>& betases);

struct sort_snpinfo {
  inline bool operator()(const smr_snpinfo& a, const smr_snpinfo& b) {
    return ((a.snpchr_ < b.snpchr_) || ((a.snpchr_ == b.snpchr_) && (a.bp_ < b.bp_)));
  }
};
struct sort_probeinfo {
  inline bool operator()(const smr_probeinfo& a, const smr_probeinfo& b) {
    return ((a.probechr_ < b.probechr_) || ((a.probechr_ == b.probechr_) && (a.bp_ < b.bp_)));
  }
};
}  // namespace smr
