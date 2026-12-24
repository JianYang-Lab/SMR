#pragma once

#include <cstdint>
#include <cstdio>
#include <vector>

#include "data/genotype/bed_file.hpp"
#include "data/genotype/ld_matrix.hpp"

namespace smr {

/// Build the $n \times m$ genotype matrix $X$ for the $n$ retained individuals
/// (rows, in the genotype data's retained-individual order) and the $m$ SNPs in
/// `snpids` (columns, in `snpids` order). Each `snpids` entry indexes the shared
/// SNP space and is resolved through the genotype SNP-include mapping to its
/// internal genotype column. Entries are dosages of the reference allele ($0$,
/// $1$ or $2$, flipping allele-1 homozygote coding when allele 1 is not the
/// reference allele); missing calls are imputed to the mean dosage $\mu_j = 2p_j$.
/// When `minus_2p` is true, $\mu_j$ is subtracted from every entry of column $j$
/// (including imputed missing values); otherwise columns are left uncentered.
/// Resizes `X` in place.
void make_x_mat(BedData* bdata, std::vector<std::uint32_t>& snpids, MatrixXd& X, bool minus_2p = false);

/// Compute the $p \times p$ sample correlation matrix $R$ of the $p$ columns of
/// $X$ over its $n$ rows, resizing `LD` in place. Uses column sums $s_j$, squared
/// sums $q_j$ and the cross-product matrix:
/// $R_{jk} = \dfrac{n(X^\top X)_{jk} - s_j s_k}
/// {\sqrt{n q_j - s_j^2}\sqrt{n q_k - s_k^2}}$.
/// The cross-product is formed from the lower triangle via a SYRK on $X^\top$
/// followed by a rank-1 update and mirrored to both triangles. Each denominator
/// factor $\sqrt{n q_j - s_j^2}$ is floored at machine epsilon, so a zero-variance
/// column yields zero off-diagonals rather than NaN.
void cor_calc(MatrixXd& LD, MatrixXd& X, int num_threads = 1);

/// Fill `LD` ($m \times m$ with $m =$ `curId.size()` and unit diagonal) from a
/// binary LD reference for raw SNP row indices `curId` (mapped through the LD
/// SNP-include table to internal LD indices). Off-diagonals are read from packed
/// lower-triangular float32 storage after the BLD header, using memory mapping
/// when valid and in bounds (otherwise `fseek`/`readfloat` on `ldfprt`, exiting
/// on seek failure). Uses $\sqrt{\text{stored}}$ when `indicator != 0` (stored
/// values are $r^2$) and the stored value itself when `indicator == 0` (stored
/// values are $r$); each entry is then negated if the two SNPs have different
/// allele-direction codes, and assigned symmetrically to `LD(i,j)` and `LD(j,i)`.
void cor_calc(MatrixXd& LD, LdData* ldinfo, FILE* ldfprt, const std::vector<std::uint32_t>& curId, int indicator);

}  // namespace smr
