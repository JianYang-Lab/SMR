// BESD binary readers, compaction, and full-BESD export declarations.

#pragma once

#include <string>
#include <vector>

#include "data/besd/import.h"
#include "data/besd/transform.h"
#include "data/summary/epi_esi_reader.hpp"
#include "infra/mmap_read.hpp"

namespace smr {

void read_besd_file(EqtlData* eqtlinfo, const std::string& besdfile, bool prtscr = true);
void read_besd_file_mmap(EqtlData* eqtlinfo, MappedFile mapped, bool prtscr = true);

bool has_prefix(const std::string& str, const std::string& prefix);
bool has_suffix(const std::string& str, const std::string& suffix);
void make_full_besd(char* outFileName, char* eqtlFileName, char* snplstName, char* problstName, bool bFlag,
                    bool make_besd_flag, char* snplst2exclde, char* problst2exclde, int cis_itvl, char* genelistName,
                    int chr, int prbchr, char* prbname, char* fromprbname, char* toprbname, int prbWind, int fromprbkb,
                    int toprbkb, bool prbwindFlag, char* genename, int snpchr, char* snprs, char* fromsnprs,
                    char* tosnprs, int snpWind, int fromsnpkb, int tosnpkb, bool snpwindFlag, bool cis_flag, int addn);
void progress_print(float progress);
int shown(const std::string& besdfile);

int comp_esi(const void* a, const void* b);
int comp(const void* a, const void* b);
int comp2(const void* a, const void* b);
int comp_estn(const void* a, const void* b);
int comp_i4tran(const void* a, const void* b);

void free_snplist(std::vector<snpinfolst>& a);
void free_probelist(std::vector<probeinfolst>& a);
void free_snplist(std::vector<info4trans>& a);
void free_probelist(std::vector<probeinfolst2>& a);

bool is_na(const std::string& val);
void update_epi(EqtlData* eqtlinfo);
void update_esi(EqtlData* eqtlinfo);
void filter_probe_null(EqtlData* eqtlinfo);

}  // namespace smr
