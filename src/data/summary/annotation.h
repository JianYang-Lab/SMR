#pragma once

#include <string>
#include <vector>

#include "SMR_data.hpp"

namespace SMRDATA {

void rm_unmatched_snp(gwasData* gdata, eqtlInfo* esdata);
void rm_unmatched_snp(eqtlInfo* etrait, eqtlInfo* esdata);
void read_gene_anno_strand(char* geneAnnoName, std::vector<int>& chr, std::vector<std::string>& genename,
                           std::vector<int>& start, std::vector<int>& end, std::vector<std::string>& strand);
void read_geneAnno(std::string gAnno_file, std::vector<std::string>& gene_name, std::vector<int>& gene_chr,
                   std::vector<int>& gene_bp1, std::vector<int>& gene_bp2);
void sbat_read_snpset(bInfo* bdata, char* snpset_file, std::vector<std::string>& set_name, std::vector<int>& gene_chr,
                      std::vector<int>& gene_bp1, std::vector<int>& gene_bp2,
                      std::vector<std::vector<std::string>>& snpset);

}  // namespace SMRDATA
