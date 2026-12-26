---
name: smr-codebase
description: >
  Teaches AI coding agents how to work effectively with the SMR
  (Summary-data-based Mendelian Randomization) C++ codebase. Covers
  architecture, data formats, build system, statistical methods, and
  common pitfalls.
triggers:
  - SMR
  - smr codebase
  - mendelian randomization
  - eQTL
  - BESD
  - HEIDI
  - GWAS summary
---

# SMR Codebase Skill

## Project Overview

**SMR** (Summary-data-based Mendelian Randomization) is a C++17 command-line tool testing pleiotropic associations between molecular traits (gene expression, DNA methylation, protein abundance) and complex traits from GWAS and xQTL summary data, via the SMR test and the HEIDI (Heterogeneity in Dependent Instruments) test.

- **Lab**: Yang Lab, Westlake University
- **License**: GNU General Public License v2.0 (GPLv2) — see root `LICENSE`.
  Source file headers still carry historical copyright/license banners (e.g., "All rights reserved"). Treat the root `LICENSE` as the project license statement, and **do not rewrite or "harmonize" source-file banners or legal headers** without explicit maintainer approval.
- **Version**: single source of truth is `#define SMR_VERSION` in `src/config.h` (CMake reads it from there; do not hardcode versions elsewhere).
- **Reference**: Zhu et al. (2016), Nature Genetics
- **Scope note**: a broader modular architecture rewrite has **not** been implemented. Work within the current layout below rather than assuming planned modules exist.

## Tech Stack and Dependencies

| Component | Detail |
|-----------|--------|
| Language | C++17 (plus C for `third_party/dcdflib/`) |
| Build | CMake ≥ 3.16 (primary); root `Makefile` is a thin wrapper around CMake scripts |
| Linear algebra / BLAS | Eigen 3.4.0 (CPM); BLAS backend selected by `SMR_BLAS_BACKEND` (`mkl` default, `openblas`, `none`) |
| Compression / logging / alloc | zlib 1.3.1, spdlog 1.15.3 + fmt 12.1.0, mimalloc 2.2.7 (optional, default ON) |
| Parallelism | OpenMP (required; `--thread-num` sets `thread_num`) |
| Numerical CDFs | `third_party/dcdflib/` (`dcdflib.c`, `ipmpar.c` — C sources, not in `src/`) |

CMake fetches C++ dependencies automatically through CPM (`cmake/CPM.cmake`); network access is needed on a cold configure.

## Directory Structure

Headers and sources **live together in `src/`** — there is **no separate top-level header directory**.

```
SMR/
├── src/
│   ├── SMR.cpp / SMR.hpp          # main(), CLI dispatch; option list (flgs[]) and option() declaration
│   ├── SMR_data.cpp / .hpp        # Core data I/O, filtering, allele checks, SMR/HEIDI, core structs
│   ├── analysis/multi_smr.cpp / .h # Multi-SNP SMR, HEIDI and set-based analysis workflows
│   ├── data/besd/import.cpp / .h  # External summary import and BESD creation (make_besd, make_besd_byQfile, etc.)
│   ├── data/besd/transform.cpp / .h # Existing BESD merge, subset and transform workflows
│   ├── data/besd/update.cpp / .h  # EPI/ESI metadata reading, writing and in-place updates
│   ├── data/besd/meta.cpp / .h    # Multi-cohort BESD meta-analysis and MeCS combination
│   ├── data/besd/query.cpp / .h   # BESD query, recode and effective sample-size estimation
│   ├── bfile.cpp / .hpp           # PLINK bed/bim/fam I/O (bInfo), LD (ldInfo, ld_report, get_ld_layout)
│   ├── SMR_plot.cpp / .hpp        # Plot data output / visualization support
│   ├── mmap_read.cpp / .hpp       # Memory-mapped file wrapper (MappedFile)
│   ├── perf_timer.cpp / .hpp      # Timing helpers
│   ├── CommFunc.cpp / .hpp        # Utilities and BESD file-type constants (namespace CommFunc)
│   ├── StatFunc.cpp / .hpp        # Statistical wrappers and p-value functions (namespace StatFunc)
│   ├── StrFunc.cpp / .hpp         # String parsing (namespace StrFunc)
│   ├── config.h                   # SMR_VERSION
│   └── error_codes.hpp            # Exit error codes
├── third_party/dcdflib/           # Third-party C CDF library (do not modify)
├── cmake/                         # CPM.cmake, SMRBlas.cmake, SMRMKL.cmake, hpc-toolchain.cmake
├── scripts/local/build.sh         # Local build wrapper (RelWithDebInfo default, Ninja)
├── scripts/macos/build.sh         # macOS build/packaging wrapper (Release, BLAS none default)
├── scripts/hpc/build.sh           # HPC build / AppImage packaging script
├── tests/                         # Python regression/benchmark scripts and ld_layout_test.cpp
├── CMakeLists.txt                 # Build definition (version from src/config.h)
├── Makefile                       # Wrapper: make build, fmt, fmt-check, clean, distclean
├── ChangeLog                      # Changelog (root file)
└── LICENSE                        # GPLv2
```

There is **no legacy GNU Make source build**: `make` alone prints help, and `make build` runs `./scripts/local/build.sh -g`. Do not use old direct-Makefile build targets or obsolete static-binary cache flags; drive the build through CMake or `scripts/local/build.sh`.

## Build and Tests (README.md is Authoritative)

See root `README.md` for the authoritative, current build options, BLAS backends, CPU `-march` flags, and test/benchmark instructions. Quick reference:

```bash
# Makefile wrapper -> scripts/local/build.sh (RelWithDebInfo, build/RelWithDebInfo/smr)
make build

# Direct CMake (defaults to Release, build/smr)
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build

# Run all registered CTest tests (Python 3 stdlib required at configure time)
ctest --test-dir build --output-on-failure

# Optional byte-identical comparison against a pinned reference binary
SMR_REFERENCE_BINARY=/path/to/smr ctest --test-dir build --output-on-failure

# A/B benchmark (POSIX fork/wait4 only; strict SHA-256 output checks; stdlib only)
python3 tests/run_benchmark.py --baseline /path/old/smr --candidate build/smr --work-dir /tmp/smr-bench
```

CTest covers synthetic BESD/BLD and SMR workflows, dense mmap, active plot/trans/meta paths, CLI contracts, external formats, data management, filters, dual-xQTL analysis, remaining analysis options, LD layout and the 126-flag capability ledger. See `README.md` for the current registered test names; do not state that SMR lacks automated tests or that CLI scenario coverage implies complete line coverage.

## Core Data Structures and Conventions

Main structs are declared in `src/data/summary/gwas_reader.hpp` (`GwasData`), `src/data/summary/epi_esi_reader.hpp` (`EqtlData`), `src/analysis/smr/smr_workspace.hpp` (`SmrWorkspace`), `src/analysis/smr/smr_result.h` (`SmrResult`), and `src/data/genotype/bed_file.hpp` / `src/data/genotype/ld_matrix.hpp` (`BedData` / `LdData`).

- **SoA layout**: structs store parallel `std::vector` fields per attribute rather than vectors of per-SNP structs (for cache locality and Eigen/SIMD loops). Adding a field means adding a parallel vector and keeping every filter, resize, swap, and `reset()` path in sync.
- **Indexing**: `_include` vectors map compact indices to raw indices (e.g., in `bInfo`/`gwasData`); do not confuse compact and raw SNP indices.
- **Namespaces**: `SMRDATA` (core data and SMR/LD functions), `StatFunc` (statistics/p-values), `CommFunc` (utilities), `StrFunc` (strings).
- **Naming is mixed — match surrounding code**: core functions are mostly `snake_case` (`read_gwas_data`, `allele_check`, `heidi_test_new`), `bInfo` members use a leading underscore (`_chr`, `_bp`), and `gwasData` mixes plain (`snpName`, `byz`) and underscored (`_include`) names.
- **Platform guards**: respect existing `#if defined _WIN32 || _WIN64` / `_WIN64`, `__APPLE__`, `__linux__` branches. Do not remove `_ftelli64` for large-file offsets on Windows (`src/data/besd/transform.cpp`).

## BESD Format and Statistical Constraints (Critical)

BESD (Binary Effect Size Data) datasets consist of `.besd` (data) + `.esi` (SNP index) + `.epi` (probe index).

- File-type constants are defined in `src/CommFunc.hpp`: `SPARSE_FILE_TYPE_3` (`3`), `DENSE_FILE_TYPE_3` (`5`), and `SPARSE_FILE_TYPE_3F` (`0x40400000`). **Never change these constants or the binary layout** — existing user datasets depend on them.
- Real I/O and analysis entry points (verify signatures in headers before calling):
  - Reading: `read_besd_file`, `read_besd_file_mmap` (`src/data/besd/reader.h`), `read_gwas_data` (`src/data/summary/gwas_reader.hpp`), `read_bim_file`, `read_fam_file`, `read_bed_file` (`src/data/genotype/bed_file.hpp`), `ld_report` / BLD readers (`src/data/genotype/ld_matrix.hpp`).
  - Creation: `make_besd`, `make_besd_byQfile` (`src/data/besd/import.h`).
  - Allele harmonization: `allele_check` overloads (`src/data/summary/qc_filter.hpp`); A/T and C/G strand-ambiguous SNPs have subtle logic — read the implementation fully before editing.
  - SMR / HEIDI: `run_smr`, `smr_trans_region` (`src/workflows/smr.h`), `smr_heidi_func` (`src/analysis/smr/smr_analysis.hpp`), `heidi_test`, `heidi_test_new`, `heidi_test_ref_new` (`src/analysis/heidi/heidi_test.hpp`). `--heidi-off` skips HEIDI.
  - LD helpers: `cor_calc` (`src/analysis/heidi/ld_covariance.hpp`), `ld_calc_o2m` (`src/data/genotype/ld_matrix.hpp`), `get_square_ldpruning_idxes` (`src/analysis/heidi/heidi_test.hpp`); LD pruning cap `MAX_NUM_LD` is controlled by `--max_num_ld` (underscore, default 500, allowed 500–10000 in `src/SMR.cpp`).
- **P-value / CDF functions**: route through `StatFunc` wrappers; do not modify `third_party/dcdflib/`.
- **OpenMP**: globals `thread_num` and `mute` (defined in `src/SMR.cpp`) influence parallel regions and output. Avoid mutating shared state inside OpenMP loops.

## Data Flow: SMR Analysis

```
src/SMR.cpp main()
  ├─ FLAGS_VALID_CK() / option()       (declared in src/SMR.hpp; option() defined in src/SMR.cpp)
  └─ SMRDATA::smr(...) / smr_trans_region(...) / etc. in src/SMR_data.cpp
        ├─ read_gwas_data()            -> gwasData
        ├─ read_besdfile() / mmap      -> eqtlInfo
        ├─ read_bimfile() / bfile.cpp  -> bInfo (PLINK reference LD panel, when --bfile is used)
        ├─ allele_check()              -> harmonize alleles/frequencies across datasets
        ├─ filtering + update_snidx()  -> prune SNPs (MAF, LD r² limits, MAX_NUM_LD)
        └─ smr_heidi_func()            -> Wald ratio + heidi_test_*() -> writes <out>.smr
```

## CLI Options and Adding Features

- The valid flag whitelist is `flgs[]` in `src/SMR.hpp` (`FLAGS_VALID_CK`); flags are parsed via `strcmp` branches in `option()` in `src/SMR.cpp` and dispatched in `main()` in `src/SMR.cpp`.
- Common flags: `--bfile`, `--bld`, `--gwas-summary`, `--beqtl-summary`, `--eqtl-summary`, `--smr`, `--smr-multi`, `--heidi-off`, `--trans`, `--plot`, `--make-besd`, `--make-besd-dense`, `--query`, `--ld-upper-limit`, `--ld-lower-limit`, `--max_num_ld`, `--maf`, `--out`, `--thread-num`.

Checklist for a new CLI flag or output column:

- [ ] Add the flag string to `flgs[]` in `src/SMR.hpp` and a `strcmp` parse branch in `option()` (`src/SMR.cpp`), including argument-count validation and error handling consistent with neighboring flags.
- [ ] Pass parameters through the relevant `SMRDATA` function signature (update matching `src/*.hpp` declarations and all call sites).
- [ ] For new struct fields: add the parallel vector and update all filter/resize/`reset()` paths.
- [ ] For new output columns: update both the result struct (`SMRRLT` or relevant struct) and the output writer (check header column count and row format).
- [ ] Build with `cmake --build` and run `ctest --test-dir <build-dir> --output-on-failure`. Extend `tests/run_regression.py` or add focused tests if behavior or output format changes. If changing binary formats or `.smr` output, note that `SMR_REFERENCE_BINARY` byte-identical comparisons will fail unless intended.

## Resources

- Official documentation: https://yanglab.westlake.edu.cn/software/smr/
- Build/test/benchmark details: root `README.md`
- Changelog: root `ChangeLog`
- Blocked LD design, `.bld` layout, and historical benchmarks: `docs/development/blocked_ld.md`
