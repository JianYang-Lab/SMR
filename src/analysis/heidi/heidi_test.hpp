#pragma once

#include <cstdio>
#include <string>
#include <vector>

#include "analysis/smr/smr_workspace.hpp"
#include "data/genotype/bed_file.hpp"
#include "data/genotype/ld_matrix.hpp"

namespace smr {

/// Append (without clearing) to `sn_ids` the indices $i$ of `zsxz` satisfying
/// $z_{x,i}^2 - \text{threshold} > 10^{-6}$, where $z_{x,i} = b_{xz,i}/s_{xz,i}$.
void get_square_idxes(std::vector<int>& sn_ids, VectorXd& zsxz, double threshold);

/// Append (without clearing) to `sn_ids` the indices $i$ satisfying
/// $z_{x,i}^2 - \text{threshold} > 10^{-6}$ and, for $i \ne \text{maxid}$,
/// $r_{i,\text{maxid}}^2 - \text{ld\_top} < 10^{-6}$ where $r_{i,\text{maxid}} =
/// \text{ld\_v}[i]$ is the LD correlation with reference SNP `maxid` (a position
/// in `zsxz` and `ld_v`). The index `maxid` itself is exempt from the LD cutoff
/// but still must pass the $z_x^2$ threshold.
void get_square_ldpruning_idxes(std::vector<int>& sn_ids, VectorXd& zsxz, double threshold, VectorXd& ld_v, long maxid,
                                double ld_top);

/// Estimate the covariance matrix $C$ of the per-SNP ratio estimates
/// $\hat b_{xy,i} = b_{y,i}/b_{x,i}$ (passed in `_bxy`) by the delta-method
/// approximation with LD matrix $R =$ `_LD_heidi`:
/// $C_{ij} = r_{ij}\left(\dfrac{s_{y,i}s_{y,j}}{b_{x,i}b_{x,j}} +
/// \dfrac{b_{xy,i}b_{xy,j}}{z_{x,i}z_{x,j}}\right) -
/// \dfrac{b_{xy,i}b_{xy,j}}{z_{x,i}^2 z_{x,j}^2}$,
/// where $z_{x,i} =$ `_zsxz`$[i]$, $b_{x,i} =$ `bxz_`$[i]$ and $s_{y,i} =$
/// `_seyz`$[i]$. Note that $r_{ij}$ multiplies the first two terms only, not the
/// final term. Only computed and assigned to `covbxy` when $m > 1$; for
/// $m \le 1$, `covbxy` is left untouched (callers pre-size it).
void est_cov_bxy(MatrixXd& covbxy, VectorXd& _zsxz, VectorXd& _bxy, VectorXd& _seyz, VectorXd& bxz_,
                 MatrixXd& _LD_heidi);

/// Sample-overlap variant of the ratio-estimate covariance for $m > 1$ SNPs
/// (leaves `covbxy` unchanged when $m \le 1$). Computes elementwise, with
/// $b_{y,i} =$ `_byz`$[i]$, $b_{x,i} =$ `bxz_`$[i]$, $s_{y,i} =$ `_seyz`$[i]$ and
/// $s_{x,i} =$ `sexz_`$[i]$:
/// $C_{ij} = r_{ij}\left(\dfrac{s_{y,i}s_{y,j}}{b_{x,i}b_{x,j}} +
/// \dfrac{s_{x,i}s_{x,j}b_{y,i}b_{y,j}}{b_{x,i}^2 b_{x,j}^2}\right) -
/// 2\theta\, r_{ij}\dfrac{s_{y,i}s_{x,j}b_{y,i}}{b_{x,i}^2 b_{x,j}}$,
/// where $r_{ij}$ is the LD entry `_LD_heidi`$(i,j)$ and `theta` ($\theta$) is
/// the correlation between exposure and outcome effect estimates induced by
/// overlapping samples. Because the $\theta$ term uses $s_{y,i}s_{x,j}b_{y,i}$,
/// `covbxy` is generally not symmetric here and is not symmetrized in this
/// function (downstream deviation-correlation construction symmetrizes it).
void est_cov_bxy_so(MatrixXd& covbxy, VectorXd& _byz, VectorXd& bxz_, VectorXd& _seyz, VectorXd& sexz_,
                    MatrixXd& _LD_heidi, double theta);

/// HEIDI heterogeneity test over $m = {}$`*snp_num` SNPs with LD matrix
/// `_LD_heidi`, using the top eQTL SNP selected from `zsxz` by `max_abs_id`:
/// the running candidate is replaced whenever its absolute $z_x$ minus the new
/// candidate's is less than $10^{-6}$, so a later near-tie can win even when it
/// is slightly smaller than the running maximum.
///
/// For $m > 1$, let $t$ be that selected position, form ratio estimates
/// $\hat b_{xy,i} = b_{y,i}/b_{x,i}$ and
/// deviations $d_k = \hat b_{xy,t} - \hat b_{xy,j_k}$ over the $m-1$ non-top SNPs.
/// Uses `est_cov_bxy` (with LD correlations $R$, first-order ratio covariance
/// $C$) to build the deviation covariance
/// $V_{d,k\ell} = C_{t,t} + C_{j_k,j_\ell} - C_{t,j_\ell} - C_{j_k,t}$ and adds
/// $10^{-8}$ to its diagonal entries. This implementation does not evaluate the
/// full quadratic form $d^\top V_d^{-1}d$: it computes the diagonal-variance sum
/// $q = \sum_{k=1}^{m-1} d_k^2 / v_k$ where $v_k = C_{t,t} + C_{j_k,j_k} - 2C_{t,j_k}
/// + 10^{-8}$. It then forms the deviation correlation matrix $R_{d,k\ell} =
/// V_{d,k\ell}/\sqrt{V_{d,kk}V_{d,\ell\ell}}$, computes its eigenvalues $\lambda$
/// by symmetric eigendecomposition (`num_threads` threads), and evaluates the
/// upper-tail p-value of $\sum_k \lambda_k \chi^2_{1,k}$ at $q$ via `pchisqsum`
/// (Kuonen saddlepoint approximation, falling back to Satterthwaite's scaled
/// $\chi^2$ approximation when the saddlepoint result exceeds 1).
/// @param[in,out] snp_num Input $m$; set to $m-1$ (eigenvalue count) when $m > 1$,
///                        or set to `-9` when $m \le 1$.
/// @return The HEIDI p-value, or `-1.0` when $m \le 1$.
double bxy_hetero3(VectorXd& _byz, VectorXd& bxz_, VectorXd& _seyz, VectorXd& sexz_, VectorXd& _zsxz,
                   MatrixXd& _LD_heidi, long* snp_num, int num_threads = 1);

/// Sample-overlap HEIDI heterogeneity test with the same inputs, `max_abs_id`
/// top-SNP selection, deviation vector $d$, diagonal-based
/// statistic $q = \sum_k d_k^2/v_k$ (not $d^\top V_d^{-1}d$), and `pchisqsum`
/// evaluation on eigenvalues $\lambda$ of $R_d$ as `bxy_hetero3`, except that
/// the base ratio covariance $C$ comes from `est_cov_bxy_so` using overlap
/// correlation `theta`. Before eigendecomposition, the strict lower triangle of
/// $R_d$ is overwritten by the transpose of the upper triangle (i.e., upper
/// triangle values are mirrored to symmetrize $R_d$).
/// @param[in,out] snp_num Input $m$; set to $m-1$ when $m > 1$, or `-9` when $m \le 1$.
/// @return The HEIDI p-value as float, or `-1.0` when $m \le 1$.
float bxy_mltheter_so(VectorXd& _byz, VectorXd& bxz_, VectorXd& _seyz, VectorXd& sexz_, VectorXd& _zsxz,
                      MatrixXd& _LD_heidi, long* snp_num, double theta, int num_threads = 1);

/// Legacy HEIDI test on workspace SNPs using genotype LD from `bdata` and
/// reference SNP at workspace position `maxid`. Selects SNPs with $z_{x,i}^2 >
/// \text{threshold} + 10^{-6}$; if $|\text{ld\_top} - 1| \ge 10^{-6}$, also prunes
/// non-`maxid` SNPs with $r_{i,\text{maxid}}^2 \ge \text{ld\_top} + 10^{-6}$
/// (Pearson $r$ with `maxid`; `maxid` itself retained only if its $z_x^2$ passes).
/// If fewer than `m_hetero` SNPs are selected, returns `-9` without modifying
/// `nsnp` or `smrwk`. Otherwise sets `nsnp` to the selected count, computes their
/// genotype correlation matrix and returns `bxy_hetero3` (which overwrites
/// `nsnp` with selected count minus 1). No sample-overlap correction is applied.
double heidi_test(BedData* bdata, SmrWorkspace* smrwk, long maxid, double ld_top, double threshold, int m_hetero, long& nsnp, int num_threads = 1);

/// Default HEIDI procedure (`--heidi-mtd 1`) with genotype LD computed from
/// `bdata` without mutating `smrwk`:
/// 1. Candidates with $z_{x,i}^2 > \text{threshold} + 10^{-6}$; returns `-9`
///    (leaving `nsnp` unchanged) if fewer than `m_hetero` candidates exist.
/// 2. Truncates to at most `max_num_ld` candidates by largest $|z_{x,i}|$
///    (`update_snidx`) and copies them into a local workspace. Reference SNP is
///    the largest $|z_{x,i}|$ in this copy.
/// 3. Pairwise LD $r^2$ filter relative to the reference SNP: non-reference SNPs
///    must satisfy $r^2 < \text{ldr2\_top}$ and $r^2 > \text{ld\_min}$ (reference
///    SNP always kept here). Applied only when $|\text{ldr2\_top} - 1| > 10^{-6}$
///    or $\text{ld\_min} > 0$; returns `-9` if fewer than `m_hetero` remain.
/// 4. Builds SNP correlation matrix $C$ and, when $\sqrt{\text{ldr2\_top}} < 1$,
///    greedily removes correlated nodes (`rm_cor_sbat` at $|r| >
///    \sqrt{\text{ldr2\_top}}$); returns `-9` if survivors are fewer than
///    `m_hetero`.
/// 5. Truncates to `opt_hetero` SNPs by largest $|z_{x,i}|$ (descending $|z_x|$
///    order when truncation occurs), sets `nsnp` to this final count, subsets $C$,
///    and calls `bxy_mltheter_so` with `theta` if `sampleoverlap` is true (else
///    `bxy_hetero3`). Returns the resulting p-value (`nsnp` then updated to the
///    deviation dimension or `-9`).
double heidi_test_new(BedData* bdata, SmrWorkspace* smrwk, double ldr2_top, double threshold, int m_hetero, long& nsnp,
                      double ld_min, int opt_hetero, bool sampleoverlap, double theta, int num_threads = 1, int max_num_ld = 500);

/// BLD-based overload of `heidi_test_new` with the same selection, LD pruning,
/// decorrelation, final truncation and heterogeneity dispatch, except that the
/// non-reference upper LD comparison accepts $r^2-\text{ldr2\_top}<10^{-6}$
/// (the genotype overload uses strict $r^2<\text{ldr2\_top}$). Positions
/// `ldfptr` at offset 0 to read the LD format `indicator` word (mutating the
/// file position; `indicator != 0` means stored values are $r^2$). Reference-SNP
/// LD $r$ for pruning is read directly and squared when `indicator == 0` to
/// obtain $r^2$; the full matrix $C$ is read from BLD via `cor_calc`.
double heidi_test_new(LdData* ldinfo, FILE* ldfptr, SmrWorkspace* smrwk, double ldr2_top, double threshold, int m_hetero,
                      long& nsnp, double ld_min, int opt_hetero, bool sampleoverlap, double theta, int num_threads = 1, int max_num_ld = 500);

/// Reference-anchored HEIDI procedure with genotype LD from `bdata`. Follows
/// `heidi_test_new` steps 2–5 except:
/// - Initial candidates are SNPs with $z_{x,i}^2 > \text{threshold} + 10^{-6}$
///   plus the target SNP at workspace position `refid` (always included in
///   initial candidates and LD pruning anchor; `nsnp` untouched on `-9` skip).
/// - After `max_num_ld` truncation by $|z_{x,i}|`, `refid` is re-appended if
///   absent, so the LD-pruning candidate count can reach `max_num_ld + 1`.
/// - Non-target SNPs pass LD pruning when $r^2 < \text{ldr2\_top} + 10^{-6}$ and
///   $r^2 > \text{ld\_min}$ (upper-bound slack of $10^{-6}$ unlike `heidi_test_new`).
/// - If `refid` is absent after final `opt_hetero` truncation, its index
///   overwrites the last entry of the selected index list (list length is not
///   increased; that last SNP is dropped). LD rows/columns and effect vectors
///   are then aligned to this final list.
/// Dispatches to `bxy_mltheter_so` (with `theta`) when `sampleoverlap` is true or
/// `bxy_hetero3` otherwise; returns `-9` without writing `nsnp` on early skips.
double heidi_test_ref_new(BedData* bdata, SmrWorkspace* smrwk, double ldr2_top, double threshold, int m_hetero, long& nsnp,
                          int refid, double ld_min, int opt_hetero, bool sampleoverlap, double theta, int num_threads = 1, int max_num_ld = 500);

/// BLD-based overload of `heidi_test_ref_new`: same target-anchored selection,
/// LD-pruning bounds, last-slot target reinsertion and heterogeneity dispatch.
/// Repositions `ldfptr` to offset 0 to read the `indicator` header word (leaving
/// file position advanced), squares stored reference LD values for pruning when
/// `indicator == 0`, and reads the retained LD matrix $C$ from BLD via `cor_calc`.
double heidi_test_ref_new(LdData* ldinfo, FILE* ldfptr, SmrWorkspace* smrwk, double ldr2_top, double threshold, int m_hetero,
                          long& nsnp, int refid, double ld_min, int opt_hetero, bool sampleoverlap, double theta, int num_threads = 1, int max_num_ld = 500);

/// If `sn_ids` contains more than `max_snp_slct` entries, reduces it in place to
/// the `max_snp_slct` entries with largest $|z_{x,i}| = |b_{xz,i}/s_{xz,i}|$
/// computed from `smrwk`, ordered by descending $|z_{x,i}|$ (`nth_element`
/// followed by sort). Otherwise leaves `sn_ids` size and order unchanged.
/// `forwhat` is unused.
void update_snidx(SmrWorkspace* smrwk, std::vector<int>& sn_ids, int max_snp_slct, std::string forwhat);

/// Extracts the SNPs at positions `sn_ids` of `smrwk` (in `sn_ids` order) into a
/// fresh workspace `smrwk2`, preserving alignment of all per-SNP summary
/// statistics, raw SNP row indices, positions, chromosomes, rsIDs and alleles,
/// and copying `smrwk`'s current chromosome and probe index. Initializes
/// `smrwk2` by setting its chromosome/probe and reserving capacity for
/// `sn_ids.size()` items; reservation does not clear existing vectors, so
/// `smrwk2` should be a fresh or cleared workspace owned by the caller.
void extract_smrwk(SmrWorkspace* smrwk, std::vector<int>& sn_ids, SmrWorkspace* smrwk2);

/// Greedy heuristic approximation to a maximum independent set on the leading
/// $m \times m$ block of correlation matrix $R$. Considers pairs $(j, i)$ with
/// $0 \le j < i < m$ and $|R_{ij}| > R_{\text{cutoff}}$, computes each index's
/// degree in this edge set, and marks the higher-degree endpoint of every edge
/// (ties mark the smaller index $j$). Assigns the sorted unique marked indices
/// to `rm_ID1` (overwriting its previous contents via assignment), or leaves
/// `rm_ID1` untouched if no pair exceeds `R_cutoff`.
void rm_cor_sbat(const MatrixXd& R, double R_cutoff, int m, std::vector<int>& rm_ID1);

/// Subsets and reorders all per-SNP vectors of `smrwk` to positions `sn_ids` (in
/// `sn_ids` order), leaving its current chromosome and probe index unchanged,
/// and simultaneously permutes the columns of `X` to the same order so that new
/// column $j$ equals old column `sn_ids[j]`. Both `smrwk`'s vectors and `X` are
/// replaced in place through temporary copies (`X` keeps its row count and gets
/// `sn_ids.size()` columns).
void update_smrwk_x(SmrWorkspace* smrwk, std::vector<int>& sn_ids, MatrixXd& X);

}  // namespace smr
