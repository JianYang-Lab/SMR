# Blocked LD computation in `make-bld`

This document describes how the original `make-bld` LD computation worked, why it
was slow on dense SNP panels, and how it was restructured into the current
blocked (BLAS-3) implementation while preserving output compatibility.

Relevant code: `src/bfile.cpp`, function `ld_report()` (and helpers `get_ld_layout()`,
`init_zwin()`, `make_geno_zscore_vec()`).

---

## 0. TL;DR

Read `.fam`/`.bim`/`.bed` → z-score the genotype matrix per SNP
(`z = (g − μ)/σ`, missing → 0). LD between two SNPs is the Pearson r of their
z-score columns: `r(i,j) = (z_i · z_j)/(n−1)`. The full `Xᵀ·X` (snp × snp) is
memory-infeasible and only pairs within `--ld-wind` are needed, so `ld_report`
keeps a rolling window of `m` SNP columns (ring buffer) and computes one gemm
per block of ≤512 SNPs: `ld_blk = zwinᵀ · zwin_blk` (block rows × **all** `m`
window columns — not block × block). Only the banded upper triangle is written
to `.bld`, per the `cols[]` layout below.

---

## 1. What `make-bld` produces

`smr --bfile <prefix> --make-bld --r|--r2 --ld-wind <Kb> --out <out>` computes,
for every SNP `i` in the (possibly chromosome-restricted) panel, the LD
correlation (or squared correlation) between `i` and every following SNP `j`
within `--ld-wind` kilobases, and writes them to `<out>.bld` (binary) plus
`<out>.esi` (text SNP information).

`.bld` layout (unchanged by this work), byte offsets from file start:

| offset              | field                 | content                                                                                            |
|---------------------|-----------------------|----------------------------------------------------------------------------------------------------|
| 0                   | 16 × int (64 B)       | header: [0]=0 for `r` / 1 for `r2`, [1]=individual count, [2]=SNP count, [3]=window Kb, [4..15]=-9 |
| 64                  | uint64                | `valnum` = total number of stored LD values = `cols[snpNum]`                                       |
| 72                  | uint64 × (`snpNum+1`) | `cols`: cumulative value counts, `cols[i+1] = cols[i] + ldnum_i`, `cols[0] = 0`                    |
| `72 + 8×(snpNum+1)` | float × `valnum`      | the LD values (this offset is `valSTART` in the reader code)                                       |

**Where is r(i, j)?** Only the strict upper triangle within the window is
stored — the diagonal r(i, i) is never written (it is 1 by definition; the
write loop starts at partner offset `j = 1`). SNP `i`'s segment occupies
`values[cols[i] .. cols[i+1])` and contains, **in increasing partner order**:

```
values[cols[i] + 0]        = r(i, i+1)
values[cols[i] + 1]        = r(i, i+2)
...
values[cols[i] + ldnum_i-1]= r(i, i+ldnum_i)
```

so for a pair `(i, j)` with `i < j`:

```
r(i, j) = values[ cols[i] + (j - i - 1) ]        (valid iff j - i <= ldnum_i)
byte offset = valSTART + 4 * (cols[i] + j - i - 1)
```

For `i > j`, read the symmetric entry from SNP `j`'s segment. This is exactly
what the readers do (`src/bfile.cpp`: single-pair lookup seeks to
`(cols[sidi] + sid - sidi - 1) * 4 + valSTART`; the whole-segment read maps
`buffer[j]` to partner `sid + j + 1`).

Example: 5 SNPs, partner counts `ldnum = [2, 1, 2, 0, 0]` →
`cols = [0, 2, 3, 5, 5, 5]`, `valnum = 5`, and the values array is
`[r01, r02, r12, r23, r24]`. SNP 2's segment is `values[3..5)` = `[r23, r24]`;
SNPs 3 and 4 have empty segments.

`get_ld_layout()` precomputes `cols` (computing the base-pair window in `int64`)
and returns `m`: `1` when no SNP pairs exist (`max(ldnum_i) == 0`), otherwise the
smallest power of two greater than `max(ldnum_i)` (i.e. rounding `max(ldnum_i) + 1`
up to a power of two without doubling an exact power of two). In `ld_report()`,
`m == 1` is treated as "no SNP pairs in window" and exits; otherwise `m` is capped
at the included SNP count (disabling bitmask wrapping when capped) and determines
the width of the genotype buffer.

## 2. The original algorithm

The original code kept a **rolling genotype window** `zwin` (individuals × `m`,
float). For SNP `i`, its genotype lives in column `i & (m-1)`; the columns hold
SNPs `[i, i+m)` at any time. Per SNP `i`:

```cpp
VectorXf ldv = zwin.col(start) / (zwin.rows() - 1);   // start = i & (m-1)
ldv = zwin.transpose() * ldv;                       // gemv over the WHOLE X
```

then the in-window band `[st..ed]` was written to the file, and the next
genotype (SNP `i+m`) was decoded into the freed column (`make_geno_zscore_vec`).
LD values are therefore Pearson-style dot products of *centered/standardized*
genotype columns, produced by `init_zwin()`/`make_geno_zscore_vec()`.

### Why it is slow at production scale

On the UK Biobank chr1 test panel (**600,843 SNPs × 10,000 individuals**, densest
4 Mb window = 14,847 SNPs → `m = 16384`):

* `zwin` = 10,000 × 16,384 floats = **655 MB**.
* The gemv `zwin.transpose() * ldv` **re-reads all 655 MB once per SNP**:
  600K × 655 MB ≈ **~400 TB of memory traffic** (hours at tens of GB/s).
* The flops (~60-200 TF) are secondary; the kernel is a BLAS-2 gemv, which is
  memory-bound and runs at a fraction of peak BLAS-3 throughput.
* Measured (`--ld-wind 100`, `m = 512`): **10 min 26 s** for the full panel.
  At the production default `--ld-wind 4000` (`m = 16384`) the same run is
  infeasible in practice (many hours).

The unit costs that remain even at small `m`: per-SNP genotype decode
(`make_geno_zscore_vec`, bit-unpacking through `vector<bool>` proxies), one-time
`calcu_mu`, and the `.bld` writes.

## 3. The blocked algorithm (this work)

### 3.0 What `zwin` contains, and the role of `zwin.rows() - 1` (worked example)

The rolling buffer `zwin` holds **standardized genotype columns**, produced by
`init_zwin()` (initial `m` columns) and `make_geno_zscore_vec()` (rolling updates):

1. `calcu_mu` computes per-SNP mean dosage `μ_k` over **non-missing** individuals.
2. Per individual `i` and SNP `k`: dosage `g_i ∈ {0,1,2}` (allele count, flipped
   to the reference allele: `g_i → 2 - g_i` when `allele1 != ref_A`), then
   `z_i = g_i - μ_k`; **missing genotypes become `z_i = 0`** (mean imputation).
3. Each column is scaled by `1/sd_k`, where `sd_k = sqrt(Σ z_i² / (n-1))` is the
   empirical standard deviation (`n = zwin.rows()` = kept individuals).

So for SNPs `a` and `b`, the Pearson correlation is

```
r = Σ_i x_i,a · x_i,b / (n - 1)
```

because the columns already have `Σ x²/(n-1) = 1`. The original loop divides
**one** column by `(zwin.rows() - 1)` *before* the dot product, which produces `r`
directly; squaring elementwise produces `r²`.

**Example** (2 SNPs, 5 individuals, one missing genotype for SNP A):

```
individual:        1    2    3    4    5
SNP A dosage g:    0    1    2    1   NA
SNP B dosage g:    1    1    2    0    2

μ_A = 4/4 = 1.0            μ_B = 6/5 = 1.2
z_A = [-1, 0, +1, 0, 0]    z_B = [-0.2, -0.2, +0.8, -1.2, +0.8]   (NA -> 0)
Σz_A² = 2.0  -> sd_A = sqrt(2.0/4) = 0.7071
Σz_B² = 2.8  -> sd_B = sqrt(2.8/4) = 0.8367

x_A = [-1.4142, 0, +1.4142, 0, 0]
x_B = [-0.2390, -0.2390, +0.9565, -1.4348, +0.9565]

Σ x_A·x_B = (-1.4142)(-0.2390) + 0 + (1.4142)(0.9565) + 0 + 0 = 0.6906
r = 0.6906 / (5 - 1) = 0.1726
```

Note the convention: the denominator is `n-1` over **all** kept individuals,
and `μ`, `sd` include mean-imputed zeros — i.e. the GCTA/PLINK-style LD, *not*
the textbook pairwise-complete correlation (which would give `r = 0.5` here
using only the 4 complete pairs). The `.bld` values follow the former
convention consistently.

The computation is restructured to **one BLAS-3 gemm per block of SNPs** instead
of one BLAS-2 gemv per SNP. `blk = min(512, m)`; SNPs are processed in blocks
`[blki, blki+bsize)`.

### Correctness constraints

Two subtleties make a naive blocked version *wrong* (an initial version of this
patch had exactly this bug and produced LD values off by ~0.15 on average):

1. **Rolling updates overwrite the block's own columns.** In the original loop
   the update for SNP `i` (decoding SNP `i+m` into column `i & (m-1)`) happens
   *after* SNP `i`'s LD computation. If all `b` updates run *before* the block's
   gemm, the buffer no longer holds the block's own genotypes.
2. **The partner-column space collides.** A partner SNP `q` maps to column
   `q & (m-1)`. After pre-updates, that column holds SNP `q+m`, not `q` —
   so partners *within* the block would read stale genotypes.

### The scheme

For each block `[blki, blki+bsize)` (`blk_col = blki & (m-1)`):

1. **Snapshot**: `zwin_blk = zwin.middleCols(blk_col, bsize) / (zwin.rows() - 1)` — a copy of
   the block's own genotypes, pre-scaled exactly like the original `ldv`.
2. **ld_blk**: `ld_blk = zwin.transpose() * zwin_blk` (before any updates). Valid for
   partners `q ∈ [blki, blki+m)`.
3. **Rolling updates** (unchanged order): decode SNPs `[blki+m, blki+b+m)` into
   the rolling columns.
4. **ld_tail**: `ld_tail = zwin.middleCols(blk_col, bsize).transpose() * zwin_blk` — the
   newly decoded columns, valid for partners `q ∈ [blki+m, blki+m+b)`.
5. **Assemble each SNP's row into the `ldv` buffer** so it is *exactly* what
   the original loop produced:
   `ldv = ld_blk.col(t)` for all `m` entries, then patch the tail
   `ldv[blk_col .. blk_col+t) = ld_tail.col(t)[0..t)`.

   The cur-space partition is exact: forward in-block partners map to
   `[blk_col+t, m)` (ld_blk), tail partners `q ≥ blki+m` map to
   `[blk_col, blk_col+t)` (ld_tail); the two ranges never overlap, and the tail
   never exceeds `t` entries because a SNP's band has at most `m-1` partners.
6. The **band scan and segment writes are byte-for-byte the original logic**
   (same `cur = (start+j) & (m-1)` mapping, same mid-band flush at `ed == m-1`,
   same partner order). `vc == valnum` accounting is unchanged.

For `--r2`, squaring is applied to `ld_blk` and `ld_tail` once per block,
identical to the original per-element square.

`use_bitmask == false` (when `m` is capped at the SNP count) works unchanged: no
rolling updates happen, `ld_tail` is empty, all partners come from `ld_blk`.

### Why it is fast

* The rolling `zwin` is now read **once per block of 512 SNPs** instead of once per
  SNP: traffic drops from ~400 TB to ~0.5-1 TB (full panel, `m = 16384`).
* The kernel is BLAS-3 `sgemm` via the configured BLAS backend
  (`SMR_BLAS_BACKEND`, e.g. multithreaded Intel oneMKL or OpenBLAS) instead of
  memory-bound BLAS-2 `sgemv`: the same ~200 TF of math executes at hundreds of
  GFLOP/s.
* Genotype decode order and count are unchanged (still once per SNP), and
  `get_ld_layout()`/header/cols generation are untouched.

## 4. Output compatibility

The figures in Sections 4 and 5 are **historical benchmark results** recorded when
the blocked implementation was introduced (measured with Intel oneMKL on the
UK Biobank panel, before later layout-boundary cleanups); they are not re-measured
in CI, and absolute timings depend on the configured BLAS backend and hardware.

Current automated coverage (see `README.md` for CTest invocation):

* `unit.ld_layout` (`tests/ld_layout_test.cpp`) directly tests `get_ld_layout()`:
  no-partner (`m = 1`, zero `cols` growth), one/three/four/seven-partner window
  rounding (exact power-of-two boundaries), cross-chromosome boundaries, and
  large `--ld-wind` values (`INT_MAX` Kb) without `int` overflow.
* `regression.synthetic` (and its `n63`/`n65` variants, plus optional
  `SMR_REFERENCE_BINARY` byte-identical comparison) exercises `--make-bld`
  with `--r` and `--r2`, `--bld --query`, and downstream SMR runs using BLD LD.

| Item                    | Result                                                                                                        |
|-------------------------|---------------------------------------------------------------------------------------------------------------|
| `.esi`                  | byte-identical                                                                                                |
| `.bld` header (16 ints) | byte-identical                                                                                                |
| `valnum`, `cols`        | byte-identical                                                                                                |
| LD values               | **drift ≤ ~2e-05 absolute** (max), mean ~1e-06, p99 ~1e-05                                                    |
| Downstream `.smr`       | identical SNP sets (`nsnp_HEIDI` unchanged on all 1523 probes); `p_HEIDI` shifts at 5th-6th significant digit |

The drift comes from summation-order differences between `sgemm` (blocked,
possibly FMA) and `sgemv` (sequential), and from pre-scaling `zwin_blk` by `1/(n-1)`
before the product. It is at the level of float rounding error and is
scientifically irrelevant (typical HEIDI thresholds are 0.01-0.05), but it does
mean `.bld` files are **not bit-identical** to the old implementation.

## 5. Measured performance

Full UK Biobank chr1 panel (600,843 SNPs, 10,000 individuals):

| Command                         | old (gemv)                                | new (blocked)   |
|---------------------------------|-------------------------------------------|-----------------|
| `--make-bld --r --ld-wind 100`  | **10 min 26 s**                           | **2 min 59 s**  |
| `--make-bld --r --ld-wind 4000` | infeasible (hours; killed at 30 min, <5%) | **23 min 19 s** |

Notes:

* At small `m` the shared costs dominate (per-SNP decode, one-time `calcu_mu`,
  `.bld` writes — 26 GB at `--ld-wind 4000`), so the ratio is ~3.5×.
  At the production default (`--ld-wind 4000`, `m = 16384`) where the gemv
  traffic dominates, the speedup is in the **~50-100×** range.
* Remaining cost breakdown at `--ld-wind 4000` (new): gemm ~16 min (BLAS-3,
  197 TF), genotype decode ~2 min, row assembly ~1 min, file I/O ~2 min.

## 6. Future work (not done)

* **OpenMP over blocks**: blocks are dependent through the rolling update, but
  the gemm itself can be parallelized per block; the decode phase could also be
  parallelized (independent columns). Multithreaded BLAS backends (such as oneMKL
  or OpenBLAS) already parallelize the gemm internally.
* **`--chr` full-genome runs**: the same algorithm applies per chromosome;
  runtime scales with panel size and window density, not chromosome count.
* **Float → double accumulation** in the gemm would reduce the ~1e-5 absolute
  error to ~1e-8 at ~2× the flops; currently deemed unnecessary.
