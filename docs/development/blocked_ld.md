# Blocked LD computation in `--make-bld`

`--make-bld` writes the LD between nearby SNPs of a PLINK reference panel (`--bfile`) to a binary
`.bld` file. `ld_report()` and `get_ld_layout()` are in `src/data/genotype/ld_matrix.cpp`;
`calcu_mu()`, `make_geno_zscore_vec()` and `init_zwin()` are in `src/data/genotype/bed_file.cpp`.

## Output files

`smr --bfile <prefix> --make-bld --r|--r2 [--ld-wind <Kb>] --out <out>` requires `--r` or `--r2`.
`<out>.esi` has one line per included SNP. `<out>.bld` stores the LD of each SNP with the SNPs
after it inside the `--ld-wind` window, at these byte offsets from the start of the file:

| Offset | Field | Content |
|---|---|---|
| 0 | 16 `int` (`RESERVEDUNITS`) | [0] 0 for `--r`, 1 for `--r2`; [1] individuals; [2] SNPs; [3] `--ld-wind` in Kb; [4..15] `-9` |
| 64 | `uint64` | `valnum`, the number of stored values |
| 72 | `snpNum + 1` `uint64` | `cols`, cumulative value counts: `cols[0] = 0`, `cols[i + 1] = cols[i] + ldnum_i` |
| `72 + 8 * (snpNum + 1)` | `valnum` `float` | the LD values |

Only pairs with `j` after `i` are stored and the diagonal is never written. SNP `i` owns
`values[cols[i] .. cols[i + 1])` in increasing partner order, so for a pair inside the window,
with `i` and `j` as `.esi` row numbers:

```text
LD(i, j)    = values[cols[i] + (j - i - 1)]        swap i and j when i > j
byte offset = 72 + 8 * (snpNum + 1) + 4 * (cols[i] + j - i - 1)
```

`BldReader::read()` reads the element `cols[min(i, j)] + abs(i - j) - 1` after the header, and
`lookup()` maps element `j` of a whole segment to the partner `i + j + 1`.

## Correlation and window

`calcu_mu()` sets `mu` to the mean A1 dosage over kept, non-missing individuals (males count 0.5
on X). `make_geno_zscore_vec()` builds one SNP column: `z = g - mu` for an observed dosage `g`
and `z = 0` for a missing genotype (mean imputation), then scales the column by `1 / sd` with
`sd = sqrt(sum(z^2) / (n - 1))`, so that `sum(x^2) / (n - 1) = 1`. With `n` kept individuals the
stored value is `LD(i, j) = sum(x[:, i] * x[:, j]) / (n - 1)`: `mu` averages the observed dosages
only, while `n - 1` counts every kept individual, so this is not the correlation of the
pairwise-complete subset. `--r2` squares each value.

`--ld-wind` is a number of Kb (default 4000, must be positive). SNP `j` is a partner of SNP `i` when
`j` follows `i` in the filtered `.bim` order, both are on the same chromosome and
`bp[j] - bp[i] <= ldWind * 1000`; `ldnum_i` is the number of partners of `i` and `valnum` is
their sum. `get_ld_layout()` and the write loop in `ld_report()` both stop at the first SNP that
fails the test, and nothing sorts the `.bim` file, so it must be sorted by chromosome and position.

## Blocked algorithm

`get_ld_layout()` returns `m`, the smallest power of two greater than `max(ldnum_i)`, or 1 when no
SNP has a partner, which makes `ld_report()` exit with `No SNP pair included`. When `m` exceeds
the SNP count it is clamped to it, so SNP `i` uses column `i` and no rolling update runs;
otherwise SNP `i` uses column `i & (m - 1)` of a ring of `m` columns. `ld_report()` keeps these
columns in `zwin` (individuals by `m`), filled with SNPs `[0, m)` by `init_zwin()`, and processes
SNPs in blocks of `blk = min(512, m)`, so `zwin` is read once per block instead of once per SNP.
For a block `[blki, blki + bsize)` with first column `blk_col`:

1. Snapshot the block: `zwin_blk = zwin.middleCols(blk_col, bsize) / (n - 1)`.
2. `ld_blk = zwin^T * zwin_blk` (`m` by `bsize`): the correlation of the block SNPs with every
   resident SNP, that is with the partners in `[blki, blki + m)`.
3. Rolling update: for each block SNP `i` with `i + m < snp_total`, decode SNP `i + m` with
   `make_geno_zscore_vec()` into column `ring_col(i)`.
4. `ld_tail = zwin.middleCols(blk_col, bsize)^T * zwin_blk`, only when `blki + m < snp_total`:
   the correlation with the SNPs decoded in step 3, the partners in `[blki + m, blki + m + bsize)`.
5. Square both products for `--r2`.
6. For block SNP `t`, copy `ldv = ld_blk.col(t)` and, when `t > 0` and the tail exists, overwrite
   `ldv[blk_col .. blk_col + t)` with `ld_tail.col(t).head(t)`.

Both products are `gcta_linalg::gemm<float>` calls. The write loop writes `ldv[ring_col(i + j)]`
for the partners `j = 1, 2, ...` of SNP `i` that are in the window, one `fwrite` per run of
adjacent ring columns, and `ld_report()` exits with an error when the count differs from `valnum`.
Two constraints keep each row equal to what a per-SNP loop produces:

- The snapshot and `ld_blk` come before the rolling update, because the update writes SNP `i + m`
  into column `ring_col(i)`, a column of the block itself.
- The SNPs decoded in step 3 land in the block's own columns `[blk_col, blk_col + bsize)`. For SNP
  `blki + t`, the columns `[blk_col, blk_col + t)` hold its partners from `blki + m` on, whose
  values come from `ld_tail`; the other columns hold its later partners inside the block and keep
  their `ld_blk` values. The ranges never overlap, and a SNP has at most `m - 1` partners.

## Compatibility

Commit `a143e4d` replaced a per-SNP gemv loop with this algorithm. `.esi`, the header, `valnum` and
`cols` come from `write_smr_esi()`, the header block and `get_ld_layout()`, which the change did not
touch, and are byte-identical to the loop's output. LD values are not bit-identical to it: a gemm
sums each dot product in a different order from a gemv, so values differ at float-rounding level.

No test runs the earlier loop. Many CTest entries run `--make-bld`, some indirectly (for
example `regression.mcp` through the MCP server's `make_bld` tool). `validate_bld()` in
`tests/run_regression.py` checks the header, `cols` and every value against an independent
dosage model, and `unit.ld_layout` tests `get_ld_layout()` directly. With `SMR_REFERENCE_BINARY` set, the suites that byte-compare
artifacts, for example `regression.synthetic` and `regression.stat_oracle`, require `.bld` and
`.esi` to match the reference binary byte for byte; that binary is the `3b7130f` baseline, which
already contains this algorithm. The [build guide](../build.md#tests-and-gates) describes how to
run them.
