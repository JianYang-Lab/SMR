# SMR

The SMR software tool was originally developed to implement the SMR & HEIDI methods to test for pleiotropic association between the expression level of a gene and a complex trait of interest using summary-level data from GWAS and expression quantitative trait loci (eQTL) studies ([Zhu et al. 2016 Nature Genetics](https://www.nature.com/articles/ng.3538/)). The SMR & HEIDI methodology can be interpreted as an analysis to test if the effect size of a SNP on the phenotype is mediated by gene expression. This tool can therefore be used to prioritize genes underlying GWAS hits for follow-up functional studies. The methods are applicable to all kinds of molecular QTL (xQTL) data, including DNA methylation QTL (mQTL) and protein abundance QTL (pQTL).

## Requirements

A C++17 compiler, CMake ≥ 3.18, OpenMP, and Python 3 (for running tests; Python standard library only). SMR links the linear algebra library of [GCTA](https://github.com/jianyangqt/gcta) from its `gcta_linalg` CMake package: in a GCTA checkout run `scripts/package_linalg.sh`, extract `gcta_linalg-<os>-<arch>.tar.gz` and point `GCTA_LINALG_DIR` at the extracted directory. A Linux package carries the `mkl` and `eigen` trees, a macOS package the `eigen` tree. Dependencies (Eigen, zlib, fmt, spdlog, and optionally mimalloc) are fetched automatically by CMake via CPM — no manual library installation is needed.

## Installation

### Build

#### Using the Makefile wrapper (local Linux/macOS)

In the SMR source directory, run:

```shell
make build
```

Plain `make` only prints help; `make build` runs `./scripts/local/build.sh -g` (CMake + Ninja). It builds into `build/RelWithDebInfo` by default (`BUILD_TYPE=RelWithDebInfo`), producing `build/RelWithDebInfo/smr`. Other Makefile targets: `make fmt`, `make fmt-check`, `make clean`, `make distclean`.

#### Using CMake directly

```shell
cmake -S . -B build -DGCTA_LINALG_DIR=/path/to/gcta_linalg-linux-x86_64
cmake --build build
```

Direct CMake configuration defaults to `CMAKE_BUILD_TYPE=Release` (`build/smr` on single-config generators), whereas the wrapper `scripts/local/build.sh` defaults to `RelWithDebInfo` and writes to `build/<BUILD_TYPE>`. To use a different build type directly with CMake:

```shell
cmake -S . -B build -DCMAKE_BUILD_TYPE=Debug
cmake --build build
```

Useful CMake options:

- `-DSMR_BLAS_BACKEND=mkl|openblas|none` (default `mkl`): BLAS backend for Eigen.
  - `mkl`: Intel oneMKL. Searched via `MKL_DIR` (`.../lib/cmake/mkl`), `MKL_ROOT`, the `MKLROOT` environment variable, or `/opt/intel/oneapi/mkl/latest`. Falls back to Eigen's native backend with a warning if MKL is not found, and is always disabled on macOS (native fallback).
  - `openblas`: uses a system OpenBLAS when found (hint with `-DOPENBLAS_ROOT=...` or the `OPENBLAS_ROOT` environment variable); otherwise fetches and builds OpenBLAS v0.3.30 from source (static, `DYNAMIC_ARCH=ON` for runtime CPU dispatch).
  - `none`: Eigen's native backend (no external BLAS).
- `-DBUILD_WITH_MKL=ON/OFF` (default `ON`): legacy switch; `OFF` maps `SMR_BLAS_BACKEND` to `none` only when `SMR_BLAS_BACKEND` was not explicitly set.
- `-DBUILD_WITH_MIMALLOC=ON/OFF` (default `ON`): link mimalloc for faster memory allocation.
- `-DGCTA_LINALG_DIR=<path>` (or the `GCTA_LINALG_DIR` environment variable; required): the extracted `gcta_linalg-<os>-<arch>` directory of the GCTA package, one of its install trees, or the directory of `gcta_linalgConfig.cmake`. `SMR_BLAS_BACKEND=mkl` links the `mkl` tree when oneMKL is found; every other configuration links the `eigen` tree.
- `-DSMR_VERBOSE_CONFIGURE=ON`: print extended BLAS configuration diagnostics.

**CPU architecture flags:** The `-march` flag compiled into the `gcta_linalg` package (`-march=x86-64-v3` on x86-64 unless the package was built with another `GCTA_LINALG_ARCH`) applies to every SMR translation unit through the package: Eigen types cross the library boundary, so SMR does not set a flag of its own. Binaries built this way require a CPU supporting that ISA level (for example AVX2 on x86-64) and are not portable to older CPUs.

#### Helper build scripts

All helper scripts accept `-f`/`--fresh` (fresh CMake configure) and `-g`/`--generate` (force CMake configure), plus environment variable overrides:

- `scripts/local/build.sh` (Linux/macOS): defaults to `BUILD_TYPE=RelWithDebInfo`, `SMR_BLAS_BACKEND=mkl`, Ninja generator, build dir `build/<BUILD_TYPE>`; on macOS sets `OpenMP_ROOT=/opt/homebrew/opt/libomp`. `MKL_DIR` and `GCTA_LINALG_DIR` come from the environment. Example: `SMR_BLAS_BACKEND=openblas ./scripts/local/build.sh -f -g`.
- `scripts/macos/build.sh` (macOS): defaults to `BUILD_TYPE=Release`, `SMR_BLAS_BACKEND=none` (`none|openblas` recommended on macOS), `OpenMP_ROOT=/opt/homebrew/opt/libomp`, build dir `build/<BUILD_TYPE>`; `GCTA_LINALG_DIR` comes from the environment and selects the `eigen` tree of the macOS package. Pass `-p`/`--package` to bundle non-system dylibs with `dylibbundler` and create `smr-<version>-macOS-<arch>.zip` (requires `dylibbundler` and `zip`).
- `scripts/hpc/build.sh` (HPC clusters): loads `gcc/11.2.0 cmake intelmkl` modules, defaults to `BUILD_TYPE=Release` and `SMR_BLAS_BACKEND=mkl` with `cmake/hpc-toolchain.cmake`; pass `-i`/`--install` to install and build an AppImage (requires `LINUX_DEPLOY_BIN`, `APP_IMAGE_TOOL_BIN`, and `APP_IMAGE_RUNTIME_FILE`).

## Testing

Configure with CMake (`BUILD_TESTING` is ON by default via CTest) and run:

```shell
cmake --build build
ctest --test-dir build --output-on-failure
```

Tests are registered when CMake finds a Python 3 interpreter (standard library only). The current 28 CTest tests cover:

- `regression.synthetic`, `regression.synthetic_n63`, `regression.synthetic_n65`: BESD/BLD creation and query, SMR/HEIDI, truncated-input diagnostics, and packed-BED tail boundaries.
- `regression.mmap_dense`: equivalence of mmap and ordinary dense BESD readers for multi-SNP SMR.
- `regression.analysis_workflows`: active single-xQTL plot, trans SMR, multi-cohort meta analysis and plot validation errors.
- `regression.cli_contract`: no-op parser side effects, optional values, defaults, numeric validation and format conflicts.
- `regression.formats`: all ten external summary formats, gzip, sparse/dense conversion and independent BESD decoding.
- `regression.data_management`: recode, sample sizes, in-place updates, descriptive summaries, sparse filters, technical eQTL and QC.
- `regression.filters`: SNP/probe/region selection, target pairs, BLD lookup and frequency QC.
- `regression.e2e`: dual-xQTL SMR, multi-SNP mode and triple plots.
- `regression.remaining`: HEIDI limits, SNP sets, MeCS, GWAS comments, effective-N estimation and target selection.
- `regression.combine`: dense/sparse and legacy BESD combine writers, density branches, alleles, sample sizes and invalid inputs.
- `regression.mcp`: stdio initialize/list/ping, execution-directory output discovery and plot tool argument spelling.
- `regression.multi_backend`: bfile/BLD equivalence for default, HEIDI-off, set-list and sample-overlap multi-SNP SMR.
- `regression.multi_v2`: multi-SNP v2 QTL lists, refSNP, set/gene lists, filters, comments and LD backends.
- `regression.readers`: GWAS/ESI/EPI/BESD/BLD/PLINK readers, legacy formats, mmap and malformed-input diagnostics.
- `regression.imports`: all external text import formats, gzip streams, malformed inputs and independent BESD decoding.
- `regression.bfile_options`: BLD creation with chromosome, SNP-window and extract/exclude filters.
- `regression.qfile_output`: qfile conversion, BESD/text writers, null-probe/update-freq logs and output open/write failures.
- `regression.optional_workflows`: trans-SMR, e2e SMR, `plot_newheidi` and `plot_triple` optional branches and diagnostics.
- `regression.besd_ops`: meta/MeCS, `--update-epi`/`--update-esi`/`--add-n`, `--est-n`, BESD/BLD queries and `.esi`/`.bld` edge diagnostics.
- `regression.import_transform_edge`: text/gz importer edge cases, sparse/dense conversion, QC/technical filters and BESD combine paths.
- `regression.bld_e2e_multi`: multi-SNP e2e SMR, BLD single-SNP SMR options, technical filters and allele-harmonization edges.
- `regression.plot_edge`: `plot_newheidi`/`plot_triple` validation, sparse/dense combinations, HEIDI skip branches and buffered write failures.
- `unit.ld_layout`: direct LD window and `cols` layout unit tests.
- `unit.smr_numeric`: direct SMR workspace, allele harmonization, LD pruning and numeric-helper tests.
- `unit.utilities`: string matching, binary short reads, statistical boundaries, mmap failures and timer lifecycle.
- `cli.capability_ledger.audit`: all 126 canonical flags, parser arity, dispatch order and ledger-linked scenarios.

Set `SMR_REFERENCE_BINARY=/path/to/reference/smr` to make `run_regression.py` (used by the three `regression.synthetic*` tests) also run a pinned reference binary on the same inputs and require byte-identical output artifacts. The regression CTest tests are marked `RUN_SERIAL` and take a temporary/work directory under the build tree.

## Coverage

Coverage measurement requires `gcovr` and the `gcta_linalg` package (`GCTA_LINALG_DIR`), whose `mkl` tree the coverage build links. To build the first-party sources with GCC coverage instrumentation, run all CTest tests, and generate per-file text and JSON reports:

```shell
SMR_COVERAGE_REPORT_ONLY=1 GCTA_LINALG_DIR=/path/to/gcta_linalg-linux-x86_64 bash tests/run_coverage.sh build/Coverage
```

Reports are written under `build/Coverage/coverage/`. The Coverage build directory is recreated by default so stale object/gcov files cannot survive a source move; set `SMR_COVERAGE_CLEAN=0` only for incremental runs where no files were added, removed or renamed. The floors for project-owned C++ under `src/` are 98% effective total line coverage and 95% per-file line coverage; `third_party/` is excluded. `tests/audit_coverage.py` applies them and prints raw and effective percentages: only documented unreachable or gcov-artifact lines (with call-chain evidence in `EXEMPT_LINES`) leave the denominators, and each entry must disappear with its dead code. During coverage expansion, report-only mode records progress without enforcing the targets. Omit it to enforce the floors (override `SMR_COVERAGE_MIN_LINE` for the raw gcovr backstop, `SMR_COVERAGE_MIN_TOTAL`, `SMR_COVERAGE_MIN_FILE_LINE` or `SMR_COVERAGE_MIN_BRANCH` when needed):

```shell
bash tests/run_coverage.sh build/Coverage
```

## Benchmarking

`tests/run_benchmark.py` (Python standard library only) runs interleaved A/B benchmarks between two SMR binaries across seven scenarios (`make-besd`, `query-besd`, `combine-besd`, `make-bld`, `smr-bfile`, `smr-bld`, `smr-only`):

```shell
python3 tests/run_benchmark.py \
  --baseline /path/to/baseline/smr \
  --candidate /path/to/candidate/smr \
  --work-dir /path/to/bench-work
```

- **POSIX requirement:** uses `os.fork` and `os.wait4` to measure per-process wall/CPU time and max RSS, so it requires a POSIX platform and exits with an error where those calls are unavailable.
- **Strict output hashing:** computes SHA-256 hashes of every scenario's output artifacts on each timed run. Outputs must be identical across all repeats for each binary and identical between baseline and candidate; any mismatch is recorded in `<work-dir>/report.json` and causes a non-zero exit after the report is written.
- Useful flags: `--threads 1 4` (default), `--warmups` (default 1), `--repeats` (default 5), `--scenarios ...`, `--individuals`, `--snps`, `--probes`, `--ld-wind`.

## Usage

Visit https://yanglab.westlake.edu.cn/software/smr/ for the software's documentation.

## Using SMR with AI Tools (MCP)

This repository contains an experimental MCP (Model Context Protocol) server at `.claude/mcp/smr_mcp_server.py` (Python standard library only) that lets MCP-compatible clients (such as Claude Code, Claude Desktop, OpenCode, and Codex) invoke SMR commands via 17 predefined tools plus a raw-command escape hatch. It is a source-tree component and is not claimed to be part of binary release packages; point `SMR_BIN` at your built `smr` binary when configuring a client.

For configuration instructions and tool details, see [`.claude/mcp/CLAUDE_CODE_USAGE.md`](.claude/mcp/CLAUDE_CODE_USAGE.md).
