# CLI guide

This is the user-facing entry point for the `smr` command line. SMR has one
executable that takes raw `--flag` options: there are no subcommands, no
`--help` and no configuration file. Each invocation runs exactly one action,
selected by a fixed order of triggers (Actions); without an action flag the
SMR and HEIDI test runs. The website
<https://yanglab.westlake.edu.cn/software/smr/> documents the methods and the
file formats. The complete option reference is the flag list `smr` prints
when given fewer than two arguments (Run contract) and the
[capability ledger](../../tests/cli_capability_ledger.json)
(`tests/cli_capability_ledger.json`), which records all 126 options with
their arity, category and applicable actions, and the 24 actions with their
triggers and outputs. Building the executable is covered in
[build.md](../build.md).

## Invocation

```text
smr --<flag> [<value>] ... [--out <prefix>]
smr                              # fewer than two arguments: flag list, exit 1
```

- A flag takes either no value or exactly one value, the token after it.
  `--flag=value` is not accepted.
- Tokens that do not start with `--` and are not the value of a flag are
  ignored.
- Flags are applied in command-line order and echoed with their values under
  `Options:`; the few order-sensitive cases are noted below.

## Run contract

- **Fewer than two arguments** (`smr` alone, `smr -h` or `smr --bfile`): exit 1
  with empty stderr and 40 stdout lines: the banner, then `flags include:`
  and all 126 flags (four per line, two on the last line). Neither
  `Analysis started` nor `Hostname` is printed. This is the only usage help
  (`--help` is not a flag): `smr --help` prints the same list and
  `smr --help extra` is an unknown flag.
- **Unknown flag.** Any argument starting with `--` that is not one of the
  126 flags stops the run before options are parsed:
  `<argument>: Invalid option` on stderr, exit 1. `--help extra`,
  `--maf=0.1` and a bare `--` are rejected this way.
- **Missing value.** A file option followed by a flag instead of a value
  prints `Please verify the flag --<flag>!:` on stderr and exits 1, for
  example `--keep --out x`. A numeric option converts the next token instead,
  so `--maf --out x` reads `--maf 0` and the `--out` option is lost.
- **Invalid value**, for example `--maf 0.51` or `--thread-num 0`: exit 1 and
  no output file. The diagnostic goes to stderr
  (`Error: --maf should be within the range from 0 to 0.5.`) or to stdout
  (`ERROR: --thread-num must be a positive integer.`), so check both streams.
- **Runtime error** (an input that cannot be opened, a missing `--bfile`):
  exit 1; the message follows an empty line on stderr (checks that exit
  directly print theirs on stdout or stderr, without the empty line), for example
  `ERROR: can not open the file [nothere.epi] to read.`, and the closing
  `Analysis finished` line is not printed.
- **Success.** Exit 0; the last two lines are `Analysis finished: <date>`
  and `Computational time: <hours>:<minutes>:<seconds>`.
- **Banner and run start.** Every invocation prints the banner first (the
  program name, `Version <version> <OS>`, build date, time and compiler on
  Linux with GCC, the copyright line and the bug-report address). Once option
  parsing succeeds and an action starts executing, `smr` prints
  `Analysis started at <time> <zone> on <weekday> <date>.` and `Hostname:
  <host>` (in `smr::cli::run`, between `parse_options` and `dispatch_options`),
  right after the option echoes on a terminal; on captured or redirected
  stdout these `printf` lines share the buffered C stream with the other
  `printf` output. Help and option-parse errors never print them; a run that
  fails later during execution has already printed them.
- **`--out <prefix>`** is optional and defaults to `smr`, so
  `smr --beqtl-summary eqtl --query` writes `smr.txt`; a bare `--out`
  followed by a flag or by nothing also selects the default. Output paths are
  relative to the working directory, and some actions write fixed names into
  it (`failed.snp.list`, `tst.top.bse.txt`, `plot/`), so run `smr` from a
  writable working directory.

## Actions

The actions are checked in the order of the table and the first one whose
trigger is set runs; nothing else runs (`--query` wins over
`--descriptive-cis`, `--recode` wins over `--smr`). `<out>` is the `--out`
prefix and `<cwd>` the working directory.

| # | Action | Trigger | What it does | Outputs |
|---|---|---|---|---|
| 1 | `shown` | `--show-n` | Prints the sample size stored in a BESD (`--beqtl-summary <prefix>`). | stdout sample-size report |
| 2 | `make_bld` | `--make-bld` | Computes LD between SNP pairs up to `--ld-wind` kb apart from PLINK genotypes (`--bfile`); `--r` or `--r2` (one is required) selects r or r². | `<out>.bld`, `<out>.esi` |
| 3 | `fmat` | `--make-besd` (or `--make-besd-dense`) with one of `--matrix-eqtl-format`, `--fastqtl-nominal-format`, `--fastqtl-permu-format`, `--qtltools-nominal-format`, `--qtltools-permu-format` | Converts one text file in a Matrix eQTL, FastQTL or QTLtools layout (`--eqtl-summary`) to BESD. | `<out>.besd`, `<out>.esi`, `<out>.epi` |
| 4 | `text` | `--make-besd` (or `--make-besd-dense`) with `--eqtl-flist` (the SMR format; `--smr-format` names it), `--plink-qassoc-format`, `--gemma-format`, `--bolt-assoc-format` or `--merlin-fastassoc-format` | Converts the per-probe ESD files listed by `--eqtl-flist` to BESD; `--make-besd` keeps the selected cis- and trans-eQTLs, `--make-besd-dense` every row. | `<out>.besd`, `<out>.esi`, `<out>.epi` |
| 5 | `qfile` | `--make-besd` (or `--make-besd-dense`) with `--qfile <file>` | Converts a query file (the table written by `--query`) to BESD. | `<out>.besd`, `<out>.esi`, `<out>.epi` |
| 6 | `meta` | `--meta` (or `--mecs`) | Meta-analyses the cis-region of the at least two BESD files listed in `--besd-flist`; `--mecs` selects MeCS. | `<out>.besd`, `<out>.esi`, `<out>.epi`, `<cwd>/failed.snp.list` |
| 7 | `combine` | `--besd-flist <list>` without `--meta` or `--mecs` | Merges the listed BESD files into one; the selected cis- and trans-eQTLs are recorded in the summary file. | `<out>.besd`, `<out>.esi`, `<out>.epi`, `<out>.summary` |
| 8 | `full_besd` | `--make-besd-dense` with a BESD prefix (`--beqtl-summary` or `--eqtl-summary`) | Rewrites an existing BESD (`make_full_besd`, keeping the input's sparse or dense type) with the SNP, probe and region filters applied. | `<out>.besd`, `<out>.esi`, `<out>.epi` |
| 9 | `sparse_besd` | `--make-besd` with a BESD prefix | Selects the cis- and trans-eQTLs of an existing BESD into a sparse BESD (`--cis-wind`, `--trans-wind`, `--peqtl-trans`, `--peqtl-other`). | `<out>.besd`, `<out>.esi`, `<out>.epi` |
| 10 | `plot_triple` | `--plot` and a second eQTL summary file | Writes the plot data of one probe for GWAS and two probe traits. | `<cwd>/plot/<out>.<probe>.txt` |
| 11 | `plot_single` | `--plot` | Writes the plot data of one probe (`--probe`, `--probe-wind`, `--gene-list`). | `<cwd>/plot/<out>.<probe>.txt` |
| 12 | `e2e` | a second eQTL summary file, no `--plot` | SMR and HEIDI between two molecular traits: the first file is the exposure, the second the outcome. | `<out>.smr (or <out>.msmr in multi-SNP mode)` |
| 13 | `query_bld` | `--query` with `--bld` | Extracts the LD of SNP pairs from a BLD file. | `<out> (LD pair table written to exact path)` |
| 13 | `query_besd` | `--query` without `--bld` | Extracts the eQTL results with p below the `--query` threshold from a BESD prefix. | `<out>.txt` |
| 14 | `count_cis` | `--descriptive-cis` | Writes the top SNP in the cis-region of each probe. | `<out>.cis.summary.txt` |
| 15 | `count_trans` | `--descriptive-trans` | Writes the top SNP in the trans-regions of each probe. | `<out>.trans.summary.txt` |
| 16 | `update_freq` | `--update-freq <file>` | Updates the allele frequencies in the `.esi` of a BESD prefix from a frequency file. | `<besd>.esi frequency update`, `<freqfile>.unmatched.snp.list` |
| 17 | `update_epi_esi` | `--update-epi <file>` and/or `--update-esi <file>` | Updates the probe and SNP annotation of a BESD prefix from reference files. | `in-place <besd>.epi and/or <besd>.esi rewrite with .bak backup` |
| 18 | `recode` | `--recode` | Writes a BESD as a COJO-format text table. | `<out>.raw` |
| 19 | `multi_v1` | `--smr-multi` with `--beqtl-summary` (or `--eqtl-summary`) | Multi-SNP SMR and set test from one BESD. | `<out>.msmr`, `<out>.snps4msmr.list` |
| 20 | `multi_v2` | `--smr-multi` with `--beqtl-list` | Multi-SNP SMR on chromosomes 1-22 from the listed BESDs; `--beqtl-list-index <k>` (required, rejects 0) selects the 1-based list entry, whose first column is `<name>` below. | `<out>_<name>_chr<N>.msmr`, `<out>_<name>_chr<N>.snps4msmr.list` (the ledger's output strings omit `_<name>`; a `<out>_<name>_chr<N>.prbregion4msmr.list` is also written) |
| 21 | `smr` | no earlier trigger (`--smr` is on by default) and no `--trans` | SMR and HEIDI test of each probe on the GWAS trait, with LD from `--bfile` or `--bld`. | `<out>.smr` |
| 22 | `est_n` | `--est-n` after `--besd-flist`, or with `--beqtl-summary`, together with `--trans` (otherwise an earlier action wins) | Estimates one effective sample size from the eQTLs with p below `--peqtl-smr` (default 5e-8) of the listed BESDs or of one `--beqtl-summary` prefix. | `<cwd>/tst.top.bse.txt`, stdout effective sample-size estimate |
| 23 | `trans` | `--trans` (`--smr` is on by default) | SMR test on trans-eQTL regions. | `<out>.smr` |

## Option groups

The ledger sorts the 126 options into 11 categories; the table names the main
flags of each, the ledger and the printed flag list hold the full set.

| Category | Main flags | What they control |
|---|---|---|
| `input` | `--bfile`, `--bld`, `--gwas-summary`, `--beqtl-summary`, `--eqtl-summary`, `--eqtl-flist`, `--qfile`, `--besd-flist`, `--beqtl-list`, `--beqtl-list-index` | The data read: LD reference (`--bfile` PLINK prefix or `--bld` BLD prefix), GWAS summary data (`--gwas-summary`), eQTL summary data (`--beqtl-summary` BESD prefix; `--eqtl-summary` text file or BESD prefix) and the list files of the import, combine and multi-SNP actions. A second `--eqtl-summary` or `--beqtl-summary` names a second eQTL data set and selects the `e2e` or `plot_triple` action. |
| `action` | `--smr`, `--trans`, `--smr-multi`, `--make-besd`, `--make-besd-dense`, `--make-bld`, `--query`, `--recode`, `--plot`, `--meta`, `--mecs`, `--descriptive-cis`, `--descriptive-trans`, `--show-n`, `--update-freq`, `--update-epi`, `--update-esi`, `--est-n` | Which action runs (Actions). `--update-freq`, `--update-epi` and `--update-esi` take the reference file and `--query` an optional threshold; the rest are valueless. |
| `output` | `--out` | The output prefix; default `smr`. |
| `filter` | `--keep`, `--remove`, `--extract-snp`, `--exclude-snp`, `--extract-probe`, `--exclude-probe`, `--snp`, `--probe`, `--chr`, `--cis-wind`, `--trans-wind`, `--smr-wind`, `--gene-list`, `--set-list`, `--disable-freq-ck`, `--diff-freq` | Which individuals, SNPs, probes, regions, genes and sets are used, the window sizes, and the allele-frequency check between data sets. The ledger lists the remaining options of this category. |
| `threshold` | `--maf`, `--peqtl-smr`, `--peqtl-cis`, `--peqtl-trans`, `--peqtl-other` | The MAF threshold and the p-value cut-offs that select probes, SNPs and BESD cells (four more p-value thresholds are in the ledger). |
| `ld` | `--ld-upper-limit`, `--ld-lower-limit`, `--ld-multi-snp`, `--max_num_ld`, `--ld-wind`, `--r`, `--r2` | The SNPs entering HEIDI (the candidates are truncated to `--max_num_ld` by absolute z and must have r² with the top SNP between `--ld-lower-limit` and `--ld-upper-limit`), the LD pruning of multi-SNP SMR (`--ld-multi-snp`) and the BLD computation (`--r` or `--r2`, window `--ld-wind`). |
| `heidi` | `--peqtl-heidi`, `--heidi-min-m`, `--heidi-max-m`, `--heidi-mtd`, `--heidi-off`, `--opt-selection` | The HEIDI test: the eQTL p-value of the SNPs included, the minimum and maximum number of SNPs, the method and switching the test off. `--opt-selection` is marked *do not use* in the source. |
| `format` | `--smr-format` and the nine other format flags (Text input formats), `--geno-uni` | The layout of a text import. |
| `meta` | `--pmecs`, `--nmecs`, `--mmecs` | MeCS and overlapping samples: `--pmecs` is the p-value threshold of the SNPs used to estimate the correlation between studies, `--nmecs` (default 100) the minimum number of such SNPs for a pair of cohorts in MeCS (`--mecs`), and `--mmecs` (default 2) the minimum number required on the SMR actions when `--sample-overlap` is set. |
| `runtime` | `--thread-num`, `--add-n`, `--enable-gwas-comments` | The number of threads (default 1, at least 1), the sample size stored in a new BESD (`--add-n <n>`, read back by `--show-n`) and comment lines in the GWAS file (multi-SNP actions only). |
| `noop` | `--efile`, `--extract-trait`, `--smr-file`, `--probe-var`, `--esd-std` | Nothing: no action reads them (below). |

**Optional values.** `--out`, `--query`, `--eqtl-flist`, `--snp-wind` and
`--probe-wind` take the next token only when it does not start with `--`;
otherwise they keep their default (`smr`, `5e-8`, none, 50 Kb and 1000 Kb).
The `--query` threshold is not used with `--bld`. A bare `--eqtl-flist` leaves
the text action without input and stops with
`Error: please input eQTL file list by the flag --eqtl-flist.`; `--snp-wind`
needs `--snp` and `--probe-wind` needs `--probe`.

**Accepted without effect.** `--efile`, `--extract-trait`, `--smr-file`,
`--probe-var` and `--esd-std` are echoed but no action reads them
(`noop_kind: global_noop` in the ledger). They keep their parser checks: all
but `--esd-std` require a value (`Please verify the flag --efile!:`), and the
file must exist for `--extract-trait`, `--smr-file` and `--probe-var`.

## Text input formats

Ten external formats can be imported to BESD (actions `text` and `fmat`).
Each is selected by one format flag together with `--make-besd` (sparse) or
`--make-besd-dense`, and writes `<out>.besd`, `<out>.esi` and `<out>.epi`.
Only one format may be selected: two text format flags stop with
`Only one flag can be specified.`, two matrix format flags with
`ERROR: Please specify only one file type.`; a text flag combined with a
matrix flag runs the matrix action. Write `--eqtl-flist` before the format
flag, as in the table: given after `--plink-qassoc-format`,
`--gemma-format`, `--bolt-assoc-format` or `--merlin-fastassoc-format` it
leaves two formats selected and the run stops with the same conflict. Paths
in the list files are relative to the working directory.

| Format | Flags | Input |
|---|---|---|
| SMR ESD | `--eqtl-flist <list>` (the default text format; `--smr-format` names it) | A list file with 7 or 8 columns (`Chr Probe gd Probe_bp Gene Orientation PathOfEsd [PathOfBim]`) and one plain or gzipped ESD file per probe with 9 columns (`Chr SNP Bp A1 A2 Freq Beta se p`); both start with a header line |
| PLINK qassoc | `--eqtl-flist <list>` + `--plink-qassoc-format` | The same list; per-probe files with 9 columns (`CHR SNP BP NMISS BETA SE L95 U95 P`). The eighth column names a PLINK prefix whose `.bim` supplies the alleles |
| GEMMA | `--eqtl-flist <list>` + `--gemma-format` | The same list; per-probe files with 11 columns (`chr rs ps n_miss allele1 allele0 af beta se l_remle p_wald`) |
| BOLT-LMM | `--eqtl-flist <list>` + `--bolt-assoc-format` | The same list; per-probe files with 12 columns (`SNP CHR BP GENPOS A1 A2 FREQ INFO BETA SE X P`) |
| Merlin fast-association | `--eqtl-flist <list>` + `--merlin-fastassoc-format` | The same list; per-probe files with 11 columns, and the eighth column names the map file. `smr` warns that this format is for personal use with `--make-besd-dense` only |
| Matrix eQTL | `--eqtl-summary <file>` + `--matrix-eqtl-format` | One file with a header line and 5 columns (`SNP gene beta t-stat p-value`; 6 are accepted); SE is beta over t |
| FastQTL nominal | `--eqtl-summary <file>` + `--fastqtl-nominal-format` | One file with 5 columns; no header line is skipped |
| FastQTL permutation | `--eqtl-summary <file>` + `--fastqtl-permu-format` | One file with 11 columns; no header line is skipped |
| QTLtools nominal | `--eqtl-summary <file>` + `--qtltools-nominal-format` | One file with 14 columns; no header line is skipped |
| QTLtools permutation | `--eqtl-summary <file>` + `--qtltools-permu-format` | One file with 19 columns; no header line is skipped |

The Matrix eQTL and FastQTL formats carry no coordinates, so the `.esi` and
`.epi` written from them contain `NA` for chromosome and position; the
QTLtools formats provide both. In the FastQTL and QTLtools formats the SE is
derived from beta and p. `--geno-uni` declares that all ESD files of a text
import list the same SNPs and alleles, so only one file is scanned for
the `.esi`.

## Examples

Inputs are named as in a typical working directory: `gwas` is a PLINK prefix
(`.bed`, `.bim`, `.fam`), `gwas.ma` the GWAS summary statistics, `eqtl.flist`
the list of per-probe ESD files, `eqtl` and `eqtl_dense` the BESD prefixes
(`.besd`, `.esi`, `.epi`) made by the first block, and `besd.list` a file with
at least two BESD prefixes, one per line.

```sh
# Sparse and dense BESD from text
smr --eqtl-flist eqtl.flist --make-besd --out eqtl
smr --eqtl-flist eqtl.flist --make-besd-dense --out eqtl_dense
```

```sh
# LD correlations (r²) as a BLD file
smr --bfile gwas --make-bld --r2 --out myld
```

```sh
# SMR and HEIDI with LD from PLINK genotypes
smr --bfile gwas --gwas-summary gwas.ma --beqtl-summary eqtl --out smr_bfile
```

```sh
# SMR and HEIDI with LD from the BLD file
smr --bld myld --gwas-summary gwas.ma --beqtl-summary eqtl --out smr_bld
```

```sh
# Multi-SNP SMR
smr --bfile gwas --gwas-summary gwas.ma --beqtl-summary eqtl --smr-multi --out msmr
```

```sh
# Query: eQTL results with p below 5e-8, and LD of SNP pairs
smr --beqtl-summary eqtl --query 5e-8 --out query
smr --bld myld --query --out ld_pairs.txt
```

```sh
# Recode a BESD to COJO format (eqtl.cojo.raw)
smr --beqtl-summary eqtl --recode --out eqtl.cojo
```

```sh
# Meta-analysis of cohort BESDs (eqtl_meta.* and failed.snp.list)
smr --besd-flist besd.list --meta --out eqtl_meta
```
