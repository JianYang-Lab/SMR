#pragma once

#include <cstdint>
#include <string>
#include <utility>
#include <vector>

#include "data/genotype/bed_file.hpp"
#include "data/genotype/ld_matrix.hpp"
#include "data/summary/epi_esi_reader.hpp"
#include "data/summary/gwas_reader.hpp"

namespace smr {

struct SmrWorkspace {
  int cur_chr_;
  int cur_prbidx_;
  std::vector<double> bxz_, sexz_, freq_, byz_, seyz_;
  std::vector<double> pyz_, zxz_;
  std::vector<std::uint32_t> cur_id_;
  std::vector<int> bpsnp_, snpchrom_;
  std::vector<std::string> rs_, allele1_, allele2_;

  void init(int chr, int prbidx, size_t data_size) {
    cur_chr_ = chr;
    cur_prbidx_ = prbidx;
    bxz_.reserve(data_size);
    sexz_.reserve(data_size);
    freq_.reserve(data_size);
    byz_.reserve(data_size);
    seyz_.reserve(data_size);
    pyz_.reserve(data_size);
    zxz_.reserve(data_size);
    cur_id_.reserve(data_size);
    bpsnp_.reserve(data_size);
    snpchrom_.reserve(data_size);
    rs_.reserve(data_size);
    allele1_.reserve(data_size);
    allele2_.reserve(data_size);
  }
};

/// Clear all per-SNP vectors in `smrwk` (effects, standard errors, frequencies,
/// GWAS effects/standard errors/p-values, eQTL $z$ scores, raw SNP row indices,
/// positions, chromosomes, rsIDs and alleles) without shrinking their capacity.
/// Leaves the current chromosome and probe index in `smrwk` unchanged. Call
/// between probes before refilling, because `fill_smr_wk` and `fill_trans_smr_wk`
/// append to existing vectors rather than overwriting them.
void init_smr_wk(SmrWorkspace* smrwk);

/// Return a half-open index range $[\text{begin}, \text{end})$ into the SNP arrays
/// of `esdata` covering SNPs on `chromosome` with $\text{lower\_bp} \le \text{bp}
/// \le \text{upper\_bp}$ (inclusive bounds), via binary search when SNP positions
/// are marked sorted. If positions are not marked sorted, returns `{0, count}`
/// (all SNPs regardless of chromosome or position), so callers must still apply
/// their own chromosome and position checks.
std::pair<int, int> dense_snp_window(const EqtlData* esdata, int chromosome, std::int64_t lower_bp,
                                     std::int64_t upper_bp);

/// Append aligned eQTL/GWAS summary statistics for the current probe (the
/// workspace's current probe index) to `smrwk` for SNPs on the probe chromosome
/// with `lowerbp <= bp <= upperbp` that also match the workspace's current
/// chromosome and have non-missing eQTL SE ($|s_{xz} + 9| > 10^{-6}$). Unlike the
/// cis-window overload, this overload neither filters on GWAS SE validity nor
/// excludes technical eQTL intervals.
///
/// Each appended record aligns eQTL $(b_{xz}, s_{xz})$ with GWAS $(b_{yz},
/// s_{yz}, p_{yz})$ at the same raw SNP row index (from dense per-probe arrays,
/// or per-probe sparse beta/SE columns indexed through the probe's row-id list),
/// sets $z_{xz} = b_{xz}/s_{xz}$, and records the raw SNP row index, position,
/// chromosome, rsID and alleles. Frequency is the reference allele frequency
/// from genotype mean dosage $2p$ divided by 2 when `heidioffFlag` is false, and
/// the eQTL frequency when `heidioffFlag` is true.
/// @param[in] refSNP Optional rsID C string (nullable); not mutated.
/// @return Position in the accumulated workspace SNP vectors (`rs` length minus
///         1 at push time, hence including any entries already present before
///         the call) of the last appended SNP matching `refSNP`; `-9` if
///         `refSNP` is null or no appended SNP matched.
long fill_smr_wk(BedData* bdata, GwasData* gdata, EqtlData* esdata, SmrWorkspace* smrwk, const char* refSNP, int lowerbp,
                 int upperbp, bool heidioffFlag);

/// Append aligned cis-window eQTL/GWAS records to `smrwk` (without clearing
/// existing entries) for SNPs on the probe chromosome (`snpchr == probe_chr`)
/// with $|bp - bp_{\text{probe}}| \le \text{cis\_itvl}$ and non-missing eQTL and
/// GWAS SEs ($|s_{xz} + 9| > 10^{-6}$ and $s_{yz} + 9 > 10^{-6}$). Does not check
/// the SNP chromosome against the workspace's current chromosome. When probe
/// start/end interval metadata are present, technical eQTLs inside the interval
/// $[\text{start}, \text{end}]$ are excluded (skipped, with details printed to
/// stdout) unless $\text{end} = -9$ or $bp < \text{start}$ or $bp > \text{end}$.
/// Record layout and frequency source match the bounds-based overload.
/// @return Position in the accumulated workspace SNP vectors of the last
///         appended SNP matching `refSNP`; `-9` if `refSNP` is null or unmatched.
long fill_smr_wk(BedData* bdata, GwasData* gdata, EqtlData* esdata, SmrWorkspace* smrwk, const char* refSNP, int cis_itvl,
                 bool heidioffFlag);

/// Append aligned cis-window records from an LD reference structure to
/// `smrwk` by delegating to the bounds overload over
/// $[bp_{\text{probe}} - \text{cis\_itvl},\, bp_{\text{probe}} + \text{cis\_itvl}]$.
/// @return Position in the accumulated workspace SNP vectors of the last
///         appended SNP matching `refSNP`; `-9` if unmatched or `refSNP` null.
long fill_smr_wk(LdData* ldinfo, GwasData* gdata, EqtlData* esdata, SmrWorkspace* smrwk, const char* refSNP, int cis_itvl,
                 bool heidioffFlag);

/// Append aligned records from an LD reference structure to `smrwk` for SNPs on
/// the probe chromosome with `lowerbp <= bp <= upperbp` and non-missing eQTL and
/// GWAS SEs (same SE checks and technical-eQTL exclusion/printing as the
/// cis-window overload; no check against the workspace's current chromosome).
/// Frequency comes from the LD reference allele frequency (indexed via the LD
/// SNP-include mapping) when `heidioffFlag` is false, or the eQTL frequency when
/// `heidioffFlag` is true.
/// @return Position in the accumulated workspace SNP vectors of the last
///         appended SNP matching `refSNP`; `-9` if `refSNP` is null or unmatched.
long fill_smr_wk_bounds(LdData* ldinfo, GwasData* gdata, EqtlData* esdata, SmrWorkspace* smrwk, const char* refSNP,
                        std::int64_t lowerbp, std::int64_t upperbp, bool heidioffFlag);

/// Append aligned eQTL/GWAS records around trans anchor `tridx` to `smrwk`:
/// SNPs on chromosome `topTransChr[tridx]` with $|bp - \text{topTransBP}[tridx]|
/// \le \text{trans\_itvl}$ and non-missing eQTL and GWAS SEs. No technical-eQTL
/// interval exclusion is applied. For dense eQTL storage, SNPs are visited in
/// two passes ordered by `topTransRowid[tridx]` (descending from that row down
/// to 0, then ascending from `topTransRowid[tridx] + 1` to the end of the SNP
/// array); for sparse per-probe storage, in stored non-zero SNP order. `cis_itvl`
/// is unused. Record fields and frequency source match `fill_smr_wk`.
/// @return Position in the accumulated workspace SNP vectors of the last
///         appended SNP whose rsID matches `refSNP` or whose position equals
///         `topTransBP[tridx]`; `-9` if neither matched.
long fill_trans_smr_wk(BedData* bdata, GwasData* gdata, EqtlData* esdata, SmrWorkspace* smrwk, std::vector<int>& topTransRowid,
                       std::vector<int>& topTransBP, std::vector<int>& topTransChr, const char* refSNP, int cis_itvl,
                       int trans_itvl, bool heidioffFlag, int tridx);

/// LD-reference counterpart of the BedData trans-window overload: same window,
/// SE filters, traversal order, frequency source rule (using LD reference
/// frequencies when `heidioffFlag` is false) and unused `cis_itvl`.
/// @return Position in the accumulated workspace SNP vectors of the last
///         appended SNP whose rsID matches `refSNP` or whose position equals
///         `topTransBP[tridx]`; `-9` if neither matched.
long fill_trans_smr_wk(LdData* ldinfo, GwasData* gdata, EqtlData* esdata, SmrWorkspace* smrwk,
                       std::vector<int>& topTransRowid, std::vector<int>& topTransBP, std::vector<int>& topTransChr,
                       const char* refSNP, int cis_itvl, int trans_itvl, bool heidioffFlag, int tridx);

/// Select an instrument SNP from `smrwk` among candidates whose eQTL association
/// passes $p_{xz} = P(\chi^2_1 \ge z_{xz}^2) \le p_{smr}$. Among candidates,
/// maximizes the SMR chi-square-like statistic
/// $\chi^2_{\text{SMR}} = \dfrac{z_{xz}^2 z_{yz}^2}{z_{xz}^2 + z_{yz}^2}$ with
/// $z_{xz} = b_{xz}/s_{xz}$ and $z_{yz} = b_{yz}/s_{yz}$ (strict inequality, so
/// the first maximum wins on ties). Also finds the largest $z_{xz}^2$ candidate
/// and prints both choices and the candidate count to stdout.
/// @return 0-based position in `smrwk`'s SNP vectors of the top SMR candidate, or
///         `-9` if no candidate passes `p_smr`.
int max_zsmr_id(SmrWorkspace* smrwk, double p_smr);

}  // namespace smr
