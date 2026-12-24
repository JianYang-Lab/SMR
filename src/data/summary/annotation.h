#pragma once

#include <string>
#include <vector>

#include "data/genotype/bed_file.hpp"
#include "data/summary/epi_esi_reader.hpp"
#include "data/summary/gwas_reader.hpp"

namespace smr {

void rm_unmatched_snp(GwasData* gdata, EqtlData* esdata);
void rm_unmatched_snp(EqtlData* etrait, EqtlData* esdata);
void read_gene_anno_strand(char* geneAnnoName, std::vector<int>& chr, std::vector<std::string>& genename,
                           std::vector<int>& start, std::vector<int>& end, std::vector<std::string>& strand);
void read_geneAnno(std::string gAnno_file, std::vector<std::string>& gene_name, std::vector<int>& gene_chr,
                   std::vector<int>& gene_bp1, std::vector<int>& gene_bp2);
void sbat_read_snpset(BedData* bdata, char* snpset_file, std::vector<std::string>& set_name, std::vector<int>& gene_chr,
                      std::vector<int>& gene_bp1, std::vector<int>& gene_bp2,
                      std::vector<std::vector<std::string>>& snpset);

}  // namespace smr
