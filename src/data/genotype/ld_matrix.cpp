//
//  ld_matrix.cpp
//  SMR_CPP
//
//  Created by Futao Zhang on 5/07/2018.
//  Copyright © 2018 Futao Zhang. All rights reserved.
//

#include "data/genotype/ld_matrix.hpp"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <limits>
#include <stdexcept>

#include <fmt/base.h>
#include <Eigen/Eigen>

#include "infra/comm_func.hpp"
#include "infra/string_utils.hpp"
#include "linalg/ExecutionContext.hpp"
#include "linalg/Gemm.h"

using namespace comm_func;
using namespace string_utils;

#include "data/genotype/bed_file.hpp"

namespace smr {
// Count, for every SNP i, the number of following SNPs within --ld-wind (ldnum_i), and
// return m = the smallest power of two strictly greater than max(ldnum_i). m is the width
// of the rolling genotype window used by ld_report (SNP i's genotype column is i & (m-1)).
//
// Because r(i,j) = r(j,i), LD is computed and stored only for pairs with j > i (the upper
// triangle): each unordered in-window pair appears exactly once, in the earlier SNP's
// segment; a pair (i, j) with i > j is read back from SNP j's segment.
//
// cols (output): cumulative LD-value counts, cols[i+1] = cols[i] + ldnum_i; SNP i's LD
// values in the .bld values array occupy [cols[i], cols[i+1]) and cols[snpNum] = valnum.
//
// ldWind is in Kb (converted to bp here). SNPs are sorted by (chr, bp). A single forward
// pointer p tracks the first SNP not within the current window, moving monotonically:
// for SNP i, ldnum_i = p - i - 1. Cost is O(n + total partners).
int get_ld_layout(BedData* bdata, int ldWind, std::vector<std::uint64_t>& cols) {
  int p = 0;
  const std::int64_t window = static_cast<std::int64_t>(ldWind) * 1000;
  int maxldnum = 0;
  const int N = bdata->_include.size();
  cols.resize(N + 1);
  for (int i = 0; i < N; i++) {
    const int snpi = bdata->_include[i];  // raw SNP index of the i-th included SNP
    const int chri = bdata->_chr[snpi];
    const int bpi = bdata->_bp[snpi];
    if (p <= i) p = i + 1;
    while (p < N) {
      const int snpp = bdata->_include[p];  // raw SNP index of the p-th included SNP
      const int chrp = bdata->_chr[snpp];
      const int bpp = bdata->_bp[snpp];
      if (chrp != chri || static_cast<std::int64_t>(bpp) - bpi > window) break;
      p++;
    }
    int ldnum = p - i - 1;
    cols[i + 1] = cols[i] + ldnum;
    maxldnum = std::max(maxldnum, ldnum);
  }
  if (maxldnum == 0) return 1;

  // The ring needs maxldnum + 1 columns. Round up, including exact powers of two.
  const std::uint64_t required = static_cast<std::uint64_t>(maxldnum) + 1;
  std::uint64_t window_size = 1;
  while (window_size < required) window_size <<= 1;
  if (window_size > static_cast<std::uint64_t>(std::numeric_limits<int>::max()))
    throw std::runtime_error("Error: LD window is too large to address.");
  return static_cast<int>(window_size);
}

void ld_calc_o2m(VectorXd& ld_v, long target, const MatrixXd& X, bool centered) {
  const Eigen::Index n = X.rows();
  const Eigen::Index size = X.cols();

  // Safety: resize output and validate target
  ld_v.resize(size);
  if (target < 0 || target >= size) throw std::runtime_error("target SNP index out of bounds");

  const auto y = X.col(target);
  auto n_d = static_cast<double>(n);

  if (centered) {
    // Vectorized: X' * y computes all dot products at once
    const VectorXd xy = X.transpose() * y;
    const VectorXd x_norm = X.colwise().squaredNorm();
    const double y_norm = y.squaredNorm();

    // Array operations for element-wise sqrt and division
    ld_v = xy.array() / (x_norm.array().sqrt() * std::sqrt(y_norm));
  } else {
    // Vectorized statistics computation
    const VectorXd sum_x = X.colwise().sum();
    const VectorXd sum_x2 = X.colwise().squaredNorm();
    const VectorXd xy = X.transpose() * y;

    const double sum_y = y.sum();
    const double sum_y2 = y.squaredNorm();

    // Pearson correlation: cov(x,y) / (sigma_x * sigma_y)
    const VectorXd cov_numer = xy * n_d - sum_x * sum_y;

    // max(0) guards against numerical errors causing negative variance
    const VectorXd var_x = (sum_x2.array() * n_d - sum_x.array().square()).max(0.0);
    const double var_y = std::max(0.0, sum_y2 * n_d - sum_y * sum_y);

    ld_v = cov_numer.array() / (var_x.array() * var_y).sqrt();
  }
}

void ld_report(char* outFileName, char* bFileName, char* indilstName, char* indilst2remove, char* snplstName,
               char* snplst2exclde, int chr, char* rs, double maf, bool ldr, bool ldr2, int ldWind) {
  if (!(ldr || ldr2)) {
    printf("Please specify --r or --r2 \n");
    exit(EXIT_FAILURE);
  }
  BedData bdata;
  std::vector<std::uint64_t> cols;
  read_fam_file(&bdata, std::string(bFileName) + ".fam");
  if (indilstName != nullptr) keep_indi(&bdata, indilstName);
  if (indilst2remove != nullptr) remove_indi(&bdata, indilst2remove);
  read_bim_file(&bdata, std::string(bFileName) + ".bim");
  if (chr) extract_snp(&bdata, chr);
  if (rs != nullptr) extract_snp_kb(&bdata, rs, ldWind);
  if (snplstName != nullptr) extract_snp(&bdata, snplstName);
  if (snplst2exclde != nullptr) exclude_snp(&bdata, snplst2exclde);

  read_bed_file(&bdata, std::string(bFileName) + ".bed");
  if (bdata._mu.empty()) calcu_mu(&bdata);
  if (maf > 0) filter_snp_maf(&bdata, maf);

  // use_bitmask: m is a power of two, so ring columns are idx & (m-1); false when m was
  // clamped to snp_total below -- then every index < m and the mod is the identity.
  bool use_bitmask = true;
  const int m = [&]() {
    int w = get_ld_layout(&bdata, ldWind, cols);
    if (w == 1) {
      printf("No SNP pair included in %d Kb.\n", ldWind);
      exit(EXIT_FAILURE);
    }
    if (w > bdata._include.size()) {
      w = static_cast<int>(bdata._include.size());
      use_bitmask = false;
    }
    return w;
  }();

  write_smr_esi(outFileName, &bdata);
  std::string bldname = std::string(outFileName) + ".bld";
  FILE* outfile = fopen(bldname.c_str(), "wb");
  if (!(outfile)) {
    printf("Error: Failed to open file %s.\n", bldname.c_str());
    exit(EXIT_FAILURE);
  }
  // Write header: 16 reserved ints (r/r2 flag, indi count, SNP count, window Kb, -9 pad),
  // then uint64 valnum, then snpNum+1 uint64 cols (cumulative per-SNP value counts).
  std::vector<int> reserved(RESERVEDUNITS);
  if (ldr) reserved[0] = 0;
  else if (ldr2) reserved[0] = 1;
  reserved[1] = static_cast<int>(bdata._keep.size());
  reserved[2] = static_cast<int>(bdata._include.size());
  reserved[3] = ldWind;
  for (int i = 4; i < RESERVEDUNITS; i++) reserved[i] = -9;
  fwrite(&reserved[0], sizeof(int), RESERVEDUNITS, outfile);
  std::uint64_t valnum = cols[bdata._include.size()];
  fwrite(&valnum, sizeof(std::uint64_t), 1, outfile);
  fwrite(&cols[0], sizeof(std::uint64_t), bdata._include.size() + 1, outfile);
  long window = ldWind * 1000;
  std::uint64_t values_written = 0;
  double cr = 0;
  const int snp_total = static_cast<int>(bdata._include.size());
  const int blk = std::min(512, m);

  MatrixXf zwin;    // Rolling genotype z-score window (indi x m): column i & (m-1) holds SNP i.
  MatrixXf ld_blk;  // gemm result: LD of block SNPs vs all m window columns (m x b)
  VectorXf geno;    // decode buffer for one incoming z-score column
  VectorXf ldv;     // per-SNP LD row, indexed by rolling column (m floats)
  init_zwin(&bdata, zwin, m);
  geno.resize(zwin.rows());
  ldv.resize(m);
  // ring_col: SNP index -> its column in the zwin ring (idx mod m; identity if m == snp_total).
  auto ring_col = [&](auto idx) { return use_bitmask ? (idx & (m - 1)) : idx; };
  // flush_ldv: fwrite the pending contiguous run ldv[st..ed], count the values, reset.
  auto flush_ldv = [&](int& st, int& ed) {
    fwrite(ldv.data() + st, sizeof(float), ed - st + 1, outfile);
    values_written += ed - st + 1;
    st = -1;
    ed = -1;
  };
  // LD(i,j) = Pearson r of z-scored genotypes = (z_i . z_j)/(n-1). Only pairs within
  // --ld-wind are needed (a band of width m around the diagonal), so zwin keeps just m
  // resident SNPs as a ring buffer, and one gemm per block of blk SNPs replaces one gemv
  // per SNP: zwin is read once per block instead of once per SNP.
  for (int blki = 0; blki < snp_total; blki += blk) {
    const int bsize = std::min(blk, snp_total - blki);  // last block may be short
    const int blk_col = ring_col(blki);                 // this block's first column in zwin

    // snapshot BEFORE the updates below overwrite these columns; /(n-1) makes gemm yield r
    MatrixXf zwin_blk = zwin.middleCols(blk_col, bsize) / (zwin.rows() - 1);

    ld_blk.resize(zwin.cols(), bsize);
    const gcta_linalg::ExecutionContext linalg_context{};
    gcta_linalg::gemm<float>(linalg_context, gcta_linalg::ConstMatrixView<float>(zwin),
                             gcta_linalg::ConstMatrixView<float>(zwin_blk), gcta_linalg::MatrixView<float>(ld_blk),
                             gcta_linalg::Transpose::Yes, gcta_linalg::Transpose::No);

    // rolling updates (must come after the gemm): decode incoming SNPs [blki+m, blki+m+b)
    // into this block's freed columns
    for (int t = 0; t < bsize; t++) {
      const int i = blki + t;
      if (i + m < snp_total) {
        make_geno_zscore_vec(&bdata, i + m, geno, false);
        zwin.col(ring_col(i)) = geno;
      }
    }

    // LD vs the just-decoded columns: partners of block SNPs beyond the pre-update window
    MatrixXf ld_tail;
    if (blki + m < snp_total) {
      ld_tail.resize(bsize, bsize);
      const auto updated_block = zwin.middleCols(blk_col, bsize);
      gcta_linalg::gemm<float>(
          linalg_context,
          gcta_linalg::ConstMatrixView<float>(updated_block.data(), updated_block.rows(), updated_block.cols(),
                                              updated_block.outerStride()),
          gcta_linalg::ConstMatrixView<float>(zwin_blk), gcta_linalg::MatrixView<float>(ld_tail),
          gcta_linalg::Transpose::Yes, gcta_linalg::Transpose::No);
    }

    if (ldr2) {  // report r^2 instead of r
      ld_blk = ld_blk.array().square();
      if (ld_tail.size() != 0) ld_tail = ld_tail.array().square();
    }

    // write phase: emit each block SNP's forward LD values to the .bld file
    for (int t = 0; t < bsize; t++) {
      const int i = blki + t;
      progress(i, cr, snp_total);

      // row of SNP i indexed by rolling column; patch the t tail partners from ld_tail
      ldv = ld_blk.col(t);
      if (t > 0 && ld_tail.size() != 0) ldv.segment(blk_col, t) = ld_tail.col(t).head(t);

      // write partners j = 1.. in increasing order; a contiguous column run flushes with
      // one fwrite, split only at the ring wrap (column m-1 -> 0)
      const int start = ring_col(i);
      const int snpi = bdata._include[i];
      const int chri = bdata._chr[snpi];
      const int bpi = bdata._bp[snpi];
      int st = -1, ed = -1;
      for (int j = 1; j < m && i + j < snp_total; j++) {
        const int snpj = bdata._include[i + j];
        const int chrj = bdata._chr[snpj];
        const int bpj = bdata._bp[snpj];
        // out of window: matches get_ld_layout, partners are consecutive so stop here
        if (chri != chrj || std::abs(bpj - bpi) > window) break;
        const int cur = ring_col(start + j);
        if (st < 0) st = cur;
        ed = cur;
        if (ed == m - 1) flush_ldv(st, ed);  // run wraps past the last column
      }
      if (ed >= 0 && st >= 0) flush_ldv(st, ed);
    }
  }
  if (values_written != valnum) {
    printf("Error: predicted number vs observed number: %llu, %llu.\n", static_cast<unsigned long long>(values_written),
           static_cast<unsigned long long>(valnum));
    printf("Please repot this bug.\n");
    exit(EXIT_FAILURE);
  }
  fclose(outfile);
  printf("LD information is saved in the binary file %s.\n", bldname.c_str());
}

void read_ld_esi_file(LdData* ldinfo, char* esiFileName) {
  std::vector<std::string> strlist;
  std::uint32_t line_idx = 0;
  int colnum = 7;
  FILE* esifile = fopen(esiFileName, "r");
  if (!(esifile)) {
    printf("Error: Failed to open file %s.\n", esiFileName);
    exit(EXIT_FAILURE);
  }
  printf("Reading SNP information from %s ...\n", esiFileName);
  ldinfo->_esi_chr.clear();
  ldinfo->_esi_rs.clear();
  ldinfo->_esi_gd.clear();
  ldinfo->_esi_bp.clear();
  ldinfo->_esi_allele1.clear();
  ldinfo->_esi_allele2.clear();
  ldinfo->_esi_include.clear();
  ldinfo->_snp_name_map.clear();
  ldinfo->_esi_freq.clear();

  bool chrwarning = false;
  bool feqwarning = false, allele1warning = false, allele2warning = false;
  bool orienwarning = false;
  char Tbuf[MAX_LINE_SIZE];
  while (fgets(Tbuf, MAX_LINE_SIZE, esifile)) {
    split_string(Tbuf, strlist, ", \t\n");
    if (Tbuf[0] == '\0') {
      printf("ERROR: Line %u is blank.\n", line_idx);
      exit(EXIT_FAILURE);
    }
    if (strlist.size() < colnum - 1) {
      printf("ERROR: Line %u has less than %d items.\n", line_idx, colnum - 1);
      exit(EXIT_FAILURE);
    } else if (strlist.size() == colnum - 1) {
      if (!feqwarning) {
        printf("WARNING: Maybe this is an old .esi file which doesn't contain frequency information. \n");
        feqwarning = true;
      }
    } else if (strlist.size() > colnum) {
    }

    ldinfo->_snp_name_map.emplace(strlist[1], line_idx);
    if (ldinfo->_snp_name_map.size() == line_idx) {
      printf("ERROR: Duplicate SNP : %s.\n", strlist[1].c_str());
      exit(EXIT_FAILURE);
    }
    if (strlist[0] == "X" || strlist[0] == "x") ldinfo->_esi_chr.push_back(23);
    else if (strlist[0] == "Y" || strlist[0] == "y") ldinfo->_esi_chr.push_back(24);
    else if (strlist[0] == "NA" || strlist[0] == "na") {
      ldinfo->_esi_chr.push_back(-9);
      if (!chrwarning) {
        printf("WARNING: At least one SNP chr is missing.\n");
        chrwarning = true;
      }
    } else if (atoi(strlist[0].c_str()) == 0) {
      ldinfo->_esi_chr.push_back(atoi(strlist[0].c_str()));
    } else if (atoi(strlist[0].c_str()) > 24 || atoi(strlist[0].c_str()) < 0) {
      ldinfo->_esi_chr.push_back(atoi(strlist[0].c_str()));
    } else ldinfo->_esi_chr.push_back(atoi(strlist[0].c_str()));

    if (strlist[1] == "NA" || strlist[1] == "na") {
      printf("ERROR: NA SNP ID found:\n");
      printf("%s\n", Tbuf);
      exit(EXIT_FAILURE);
    }
    ldinfo->_esi_rs.push_back(strlist[1]);
    ldinfo->_esi_gd.push_back(atoi(strlist[2].c_str()));
    if (strlist[3] == "NA" || strlist[3] == "na") ldinfo->_esi_bp.push_back(-9);
    else ldinfo->_esi_bp.push_back(atoi(strlist[3].c_str()));
    if (strlist[4] == "NA" || strlist[4] == "na") {
      if (!allele1warning) {
        allele1warning = true;
      }
    }
    to_upper(strlist[4]);
    ldinfo->_esi_allele1.emplace_back(strlist[4].c_str());
    if (strlist[5] == "NA" || strlist[5] == "na") {
      if (!allele2warning) {
        allele2warning = true;
      }
    }
    to_upper(strlist[5]);
    ldinfo->_esi_allele2.emplace_back(strlist[5].c_str());
    if (strlist.size() == colnum) {
      if (strlist[6] == "NA" || strlist[6] == "na") {
        if (!orienwarning) {
          orienwarning = true;
        }
        ldinfo->_esi_freq.push_back(-9);
      } else {
        ldinfo->_esi_freq.push_back(atof(strlist[6].c_str()));
      }
    } else {
      ldinfo->_esi_freq.push_back(-9);
    }
    ldinfo->_esi_include.push_back(line_idx);
    line_idx++;
  }
  ldinfo->_snpNum = line_idx;
  fclose(esifile);
  printf("%lu SNPs to be included from  %s .\n", ldinfo->_snpNum, esiFileName);
}

void extract_ld_esi_by_chr(LdData* ldinfo, int snpchr) {
  std::vector<int> newIcld;
  ldinfo->_snp_name_map.clear();
  for (int i = 0; i < ldinfo->_esi_include.size(); i++) {
    int tmpint = ldinfo->_esi_include[i];
    if (ldinfo->_esi_chr[tmpint] == snpchr) {
      newIcld.push_back(tmpint);
      ldinfo->_snp_name_map.emplace(ldinfo->_esi_rs[tmpint], tmpint);
    }
  }
  ldinfo->_esi_include.swap(newIcld);
  printf("%ld SNPs are extracted from chromosome %d. \n", ldinfo->_esi_include.size(), snpchr);
}

void extract_ld_esi_snps(LdData* ldinfo, std::string snplstName) {
  std::vector<std::string> snplist;
  std::string msg = "SNPs";
  read_msg_list(snplstName, snplist, msg);
  update_map_kp(snplist, ldinfo->_snp_name_map, ldinfo->_esi_include);
  printf("%ld SNPs are extracted from %s.\n", ldinfo->_esi_include.size(), snplstName.c_str());
}

void extract_ld_esi_snps(LdData* ldinfo, std::string snp, int Wind) {
  int bp = -9;
  int chr = -9;
  std::map<std::string, int>::iterator iter;
  iter = ldinfo->_snp_name_map.find(snp);
  if (iter == ldinfo->_snp_name_map.end()) {
    printf("ERROR: Can't find SNP %s.\n", snp.c_str());
    exit(EXIT_FAILURE);
  }
  bp = ldinfo->_esi_bp[iter->second];
  chr = ldinfo->_esi_chr[iter->second];
  if (chr < 0) {
    printf("ERROR: Missing Chromosome found of SNP %s.\n", snp.c_str());
    exit(EXIT_FAILURE);
  }
  if (bp < 0) {
    printf("ERROR: Missing BP found of SNP %s.\n", snp.c_str());
    exit(EXIT_FAILURE);
  }

  int upbound = bp + Wind * 1000;
  int tmpint = bp - Wind * 1000;
  int lowbound = tmpint > 0 ? tmpint : 0;
  std::vector<int> newIcld;
  ldinfo->_snp_name_map.clear();
  for (int i = 0; i < ldinfo->_esi_include.size(); i++) {
    tmpint = ldinfo->_esi_include[i];
    if (ldinfo->_esi_chr[tmpint] == chr && ldinfo->_esi_bp[tmpint] >= lowbound && ldinfo->_esi_bp[tmpint] <= upbound) {
      newIcld.push_back(tmpint);
      ldinfo->_snp_name_map.emplace(ldinfo->_esi_rs[tmpint], tmpint);
    }
  }
  ldinfo->_esi_include.swap(newIcld);
  printf("%ld SNPs are extracted from the region: %d Kb around SNP %s.\n", ldinfo->_esi_include.size(), Wind,
         snp.c_str());
}

void extract_ld_esi_single_snp(LdData* ldinfo, std::string snprs) {
  std::map<std::string, int>::iterator iter;
  iter = ldinfo->_snp_name_map.find(snprs);
  if (iter == ldinfo->_snp_name_map.end()) {
    printf("ERROR: Can't find SNP %s.\n", snprs.c_str());
    exit(EXIT_FAILURE);
  }
  long idx = iter->second;
  ldinfo->_esi_include.clear();
  ldinfo->_esi_include.push_back(static_cast<int>(idx));
  ldinfo->_snp_name_map.clear();
  ldinfo->_snp_name_map.emplace(snprs, idx);
  printf("SNP %s is extracted.\n", snprs.c_str());
}

void extract_ld_esi_snps(LdData* ldinfo, std::string fromsnprs, std::string tosnprs) {
  std::map<std::string, int>::iterator iter;
  iter = ldinfo->_snp_name_map.find(fromsnprs);
  if (iter == ldinfo->_snp_name_map.end()) {
    printf("ERROR: Can't find probe %s.\n", fromsnprs.c_str());
    exit(EXIT_FAILURE);
  }
  int fromsnpbp = ldinfo->_esi_bp[iter->second];
  int snpchr = ldinfo->_esi_chr[iter->second];

  iter = ldinfo->_snp_name_map.find(tosnprs);
  if (iter == ldinfo->_snp_name_map.end()) {
    printf("ERROR: Can't find probe %s.\n", tosnprs.c_str());
    exit(EXIT_FAILURE);
  }
  int tosnpbp = ldinfo->_esi_bp[iter->second];
  int tosnpchr = ldinfo->_esi_chr[iter->second];
  if (tosnpchr != snpchr) {
    printf("ERROR: SNP %s and SNP %s are not from the same chromosome.\n", fromsnprs.c_str(), tosnprs.c_str());
    exit(EXIT_FAILURE);
  }
  if (fromsnpbp > tosnpbp) {
    int tmp = fromsnpbp;
    fromsnpbp = tosnpbp;
    tosnpbp = tmp;
  }

  std::vector<std::string> snplst;
  for (int i = 0; i < ldinfo->_esi_include.size(); i++) {
    int tmpint = ldinfo->_esi_include[i];
    if (ldinfo->_esi_chr[tmpint] == snpchr && ldinfo->_esi_bp[tmpint] >= fromsnpbp &&
        ldinfo->_esi_bp[tmpint] <= tosnpbp)
      snplst.push_back(ldinfo->_esi_rs[tmpint]);
  }
  update_map_kp(snplst, ldinfo->_snp_name_map, ldinfo->_esi_include);
  printf("%ld SNPs are extracted from SNP %s to SNP %s.\n", ldinfo->_esi_include.size(), fromsnprs.c_str(),
         tosnprs.c_str());
}

void extract_ld_esi_snps(LdData* ldinfo, int chr, int fromsnpkb, int tosnpkb) {
  int fromsnpbp = fromsnpkb * 1000;
  int tosnpbp = tosnpkb * 1000;

  if (fromsnpbp > tosnpbp) {
    int tmp = fromsnpbp;
    fromsnpbp = tosnpbp;
    tosnpbp = tmp;
  }

  std::vector<int> newIcld;
  ldinfo->_snp_name_map.clear();
  for (int i = 0; i < ldinfo->_esi_include.size(); i++) {
    int tmpint = ldinfo->_esi_include[i];
    if (ldinfo->_esi_chr[tmpint] == chr && ldinfo->_esi_bp[tmpint] >= fromsnpbp && ldinfo->_esi_bp[tmpint] <= tosnpbp) {
      newIcld.push_back(tmpint);
      ldinfo->_snp_name_map.emplace(ldinfo->_esi_rs[tmpint], tmpint);
    }
  }
  ldinfo->_esi_include.swap(newIcld);
  printf("%ld SNPs are extracted from SNP BP:  %dKb to SNP BP: %dKb on chromosome %d.\n", ldinfo->_esi_include.size(),
         fromsnpkb, tosnpkb, chr);
}

void exclude_ld_esi_snp(LdData* ldinfo, std::string snplstName) {
  std::vector<std::string> snplist;
  std::string msg = "SNPs";
  read_msg_list(snplstName, snplist, msg);
  long pre_num = ldinfo->_esi_include.size();
  update_map_rm(snplist, ldinfo->_snp_name_map, ldinfo->_esi_include);
  printf("%ld SNPs are excluded from %s and there are %ld SNPs remaining.\n", pre_num - ldinfo->_esi_include.size(),
         snplstName.c_str(), ldinfo->_esi_include.size());
}

void exclude_ld_esi_snps(LdData* ldinfo, std::string snprs2exclde) {
  std::vector<std::string> snplist;
  snplist.push_back(snprs2exclde);
  update_map_rm(snplist, ldinfo->_snp_name_map, ldinfo->_esi_include);
  printf("SNP %s are excluded and there are %ld probe remaining.\n", snprs2exclde.c_str(), ldinfo->_esi_include.size());
}

void ld_esi_man(LdData* ldinfo, char* snplstName, char* snplst2exclde, int chr, char* snprs, char* fromsnprs,
                char* tosnprs, int snpWind, bool snpwindFlag, int fromsnpkb, int tosnpkb, char* snprs2exclde) {
  std::string logstr;
  int flags4snp = 0;
  if (snplstName != nullptr) flags4snp++;
  if (snprs != nullptr) flags4snp++;
  if (fromsnprs != nullptr) flags4snp++;
  if (fromsnpkb >= 0) flags4snp++;
  if (flags4snp > 1) {
    printf(
        "WARNING: Flags for SNPs in this section are mutual exclusive. The priority order (from high to low) is: "
        "--extract-snp, --snp-wind, --snp, --from(to)--snp, --from(to)-snp-kb.\n");
  }
  if (chr > 0) {
    extract_ld_esi_by_chr(ldinfo, chr);
  }

  if (snplstName != nullptr) extract_ld_esi_snps(ldinfo, snplstName);
  else if (snpwindFlag) {
    if (snprs == nullptr) {
      printf("ERROR: please specify the SNP name by --snp when using --snp-wind.\n");
      exit(EXIT_FAILURE);
    }
    extract_ld_esi_snps(ldinfo, snprs, snpWind);
  } else if (snprs != nullptr) {
    extract_ld_esi_single_snp(ldinfo, snprs);
  } else if (fromsnprs != nullptr) {
    if (tosnprs == nullptr) {
      printf("ERROR: please specify the SNP name by --to-snp.\n");
      exit(EXIT_FAILURE);
    }
    extract_ld_esi_snps(ldinfo, fromsnprs, tosnprs);
  } else if (fromsnpkb >= 0) {
    if (fromsnpkb >= 0 && chr == 0) {
      printf("ERROR: please specify the chromosome by --chr.\n");
      exit(EXIT_FAILURE);
    }

    if (tosnpkb < 0) {
      printf("ERROR: SNP BP can't be negative.\n");
      exit(EXIT_FAILURE);
    }
    extract_ld_esi_snps(ldinfo, chr, fromsnpkb, tosnpkb);
  }
  if (snplst2exclde != nullptr) exclude_ld_esi_snp(ldinfo, snplst2exclde);
  if (snprs2exclde != nullptr) exclude_ld_esi_snps(ldinfo, snprs2exclde);
}

void fetch_ld_by_id(LdData* ldinfo, FILE* ldfprt, std::vector<std::uint32_t>& curId, int sid, std::vector<float>& ld) {
  ld.resize(curId.size());
  int testid = ldinfo->_esi_include[curId[sid]];
  const std::uint64_t valSTART =
      RESERVEDUNITS * sizeof(int) + sizeof(std::uint64_t) + (ldinfo->_snpNum + 1) * sizeof(std::uint64_t);
  const bool use_mmap = ldinfo->_bld_mapped.valid();
  const std::size_t mapped_size = use_mmap ? ldinfo->_bld_mapped.size() : 0;
  for (std::size_t i = 0; i < curId.size(); ++i) {
    const int toid = ldinfo->_esi_include[curId[i]];
    if (testid == toid) {
      ld[i] = 1.0f;
      continue;
    }
    const std::uint64_t elem_offset = (testid > toid)
                                          ? (ldinfo->_cols[toid] + static_cast<std::uint64_t>(testid - toid - 1))
                                          : (ldinfo->_cols[testid] + static_cast<std::uint64_t>(toid - testid - 1));
    const std::uint64_t byte_offset = elem_offset * sizeof(float) + valSTART;
    if (use_mmap && elem_offset <= (mapped_size - valSTART) / sizeof(float) &&
        byte_offset + sizeof(float) <= mapped_size) {
      ld[i] = ldinfo->_bld_mapped.read_from<float>(static_cast<std::size_t>(byte_offset));
    } else {
      if (fseek(ldfprt, static_cast<long>(byte_offset), SEEK_SET) != 0) {
        printf("ERROR: File seek failed!\n");
        exit(EXIT_FAILURE);
      }
      ld[i] = readfloat(ldfprt);
    }
  }
}

void lookup(char* outFileName, char* bldFileName, char* snplstName, char* snplst2exclde, int chr, char* snprs,
            char* snprs2exclde, char* fromsnprs, char* tosnprs, int snpWind, bool snpWindflg, int fromsnpkb,
            int tosnpkb, int ld_wind) {
  LdData ldinfo;
  char inputname[FNAMESIZE];
  memcpy(inputname, bldFileName, strlen(bldFileName) + 1);
  char* suffix = inputname + strlen(bldFileName);
  memcpy(suffix, ".esi", 5);
  read_ld_esi_file(&ldinfo, inputname);

  memcpy(suffix, ".bld", 5);
  std::vector<int> headers;
  headers.resize(RESERVEDUNITS);
  FILE* bld = fopen(inputname, "rb");
  if (bld == nullptr) {
    printf("Error: can't open file %s.\n", inputname);
    exit(EXIT_FAILURE);
  }
  if (fread(&headers[0], sizeof(int), RESERVEDUNITS, bld) != RESERVEDUNITS) {
    printf("ERROR: File %s read failed!\n", inputname);
    exit(EXIT_FAILURE);
  }
  int ldwind = headers[3];
  if (ldwind > ld_wind) ldwind = ld_wind;
  ld_esi_man(&ldinfo, snplstName, snplst2exclde, chr, snprs, fromsnprs, tosnprs, snpWind, snpWindflg, fromsnpkb,
             tosnpkb, snprs2exclde);
  if (ldinfo._esi_include.size() == 0) {
    printf("Error: no SNP included.\n");
    exit(EXIT_FAILURE);
  }
  int indicator = headers[0];
  if (indicator == 0) printf("\nReading ld r from binary file %s...\n", inputname);
  else printf("\nReading ld r-squared from binary file %s...\n", inputname);
  std::uint64_t valnum = readuint64(bld), colNum = ldinfo._snpNum + 1;
  std::uint64_t cur_pos = ftell(bld);
  fseek(bld, 0L, SEEK_END);
  std::uint64_t size_file = ftell(bld);
  fseek(bld, cur_pos, SEEK_SET);
  if (size_file - (RESERVEDUNITS * sizeof(int) + sizeof(std::uint64_t) + colNum * sizeof(std::uint64_t) +
                   valnum * sizeof(float)) !=
      0) {
    printf("ERROR: File %s is broken!\n", inputname);
    exit(EXIT_FAILURE);
  }

  ldinfo._cols.resize(colNum);
  fread(&ldinfo._cols[0], sizeof(std::uint64_t), colNum, bld);
  long maxnum = 0;
  for (int i = 1; i < colNum; i++) {
    long numtmp = ldinfo._cols[i] - ldinfo._cols[i - 1];
    if (numtmp > maxnum) maxnum = numtmp;
  }
  FILE* outfile = fopen(outFileName, "w");
  if (!(outfile)) {
    printf("Error: Failed to open file %s.\n", outFileName);
    exit(EXIT_FAILURE);
  }
  std::string tmpstr = "CHR_A\tBP_A\tSNP_A\tCHR_B\tBP_B\tSNP_B\tR\n";
  if (indicator) tmpstr = "CHR_A\tBP_A\tSNP_A\tCHR_B\tBP_B\tSNP_B\tR2\n";
  fputs(tmpstr.c_str(), outfile);
  std::uint64_t valSTART = RESERVEDUNITS * sizeof(int) + sizeof(std::uint64_t) + colNum * sizeof(std::uint64_t);
  long wcount = 0;
  auto* buffer = static_cast<float*>(malloc(sizeof(float) * maxnum));
  if (buffer == nullptr) {
    printf("ERROR: memory allocation failed to read %s.\n", inputname);
    exit(EXIT_FAILURE);
  }
  if (ldinfo._esi_include.size() == 1) {
    std::vector<int> snplist;
    int sid = ldinfo._esi_include[0];
    int chri = ldinfo._esi_chr[sid];
    int bpi = ldinfo._esi_bp[sid];
    std::string rsi = ldinfo._esi_rs[sid];
    for (int i = sid - 1; i >= 0; i--) {
      int chrj = ldinfo._esi_chr[i];
      int bpj = ldinfo._esi_bp[i];
      if (chri == chrj && bpi - bpj < ldwind * 1000) snplist.push_back(i);
    }
    for (int i = static_cast<int>(snplist.size()) - 1; i >= 0; i--) {
      int sidi = snplist[i];
      int chrj = ldinfo._esi_chr[sidi];
      int bpj = ldinfo._esi_bp[sidi];
      std::string rsj = ldinfo._esi_rs[sidi];
      std::uint64_t poss = ldinfo._cols[sidi];
      if (fseek(bld, (poss + sid - sidi - 1) * sizeof(float) + valSTART, SEEK_SET) != 0) {
        printf("ERROR: File seek failed!\n");
        exit(EXIT_FAILURE);
      }
      float ldv = readfloat(bld);
      std::string tmpstr = atos(chrj) + '\t' + atos(bpj) + '\t' + rsj + '\t' + atos(chri) + '\t' + atos(bpi) + '\t' +
                           rsi + '\t' + atos(ldv) + '\n';
      fputs(tmpstr.c_str(), outfile);
      wcount++;
    }
  }
  for (int i = 0; i < ldinfo._esi_include.size(); i++) {
    int sid = ldinfo._esi_include[i];
    int chri = ldinfo._esi_chr[sid];
    int bpi = ldinfo._esi_bp[sid];
    std::string rsi = ldinfo._esi_rs[sid];
    std::uint64_t poss = ldinfo._cols[sid];
    std::uint64_t post = ldinfo._cols[sid + 1];
    long num = post - poss;
    if (fseek(bld, poss * sizeof(float) + valSTART, SEEK_SET) != 0) {
      printf("ERROR: File seek failed!\n");
      exit(EXIT_FAILURE);
    }
    if (fread(buffer, sizeof(float), num, bld) != num) {
      printf("ERROR: File %s read failed!\n", inputname);
      exit(EXIT_FAILURE);
    }
    for (int j = 0; j < num; j++) {
      int sid2 = sid + j + 1;
      int chrj = ldinfo._esi_chr[sid2];
      int bpj = ldinfo._esi_bp[sid2];
      std::string rsj = ldinfo._esi_rs[sid2];
      float ldv = buffer[j];
      std::string tmpstr = atos(chri) + '\t' + atos(bpi) + '\t' + rsi + '\t' + atos(chrj) + '\t' + atos(bpj) + '\t' +
                           rsj + '\t' + atos(ldv) + '\n';
      fputs(tmpstr.c_str(), outfile);
      wcount++;
    }
  }
  free(buffer);
  fclose(bld);
  fclose(outfile);
  printf("%ld pairs of ld value are saved in the file %s.\n", wcount, outFileName);
}
}  // namespace smr
