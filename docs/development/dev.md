# Development guide

[AGENTS.md](../../AGENTS.md) holds the top-level compatibility and third-party rules and the
pre-commit gate block; this guide holds the detailed compatibility, commit, style, architecture
and reference policy and how evidence is produced. [Build SMR](../build.md) covers configuring
and building, [Blocked LD computation](blocked_ld.md) the `.bld` layout.

## Task map

Identify the owning layer and read its callers before editing; for a flag,
`tests/cli_capability_ledger.json` names its scenarios. Paths are relative to the repository root.

| Change | Files to inspect | Tests that pin it |
|---|---|---|
| Flag, value, arity or dispatch order | `src/cli/option_parser.hpp`, `src/cli/option_parser.cpp`, `src/cli/cli_options.hpp`, `tests/cli_capability_ledger.json` | `regression.cli_contract`, `cli.capability_ledger.audit` |
| SMR, HEIDI or multi-SNP numerics, result columns | `src/analysis/smr/`, `src/analysis/heidi/`, `src/analysis/multi_smr.cpp`, the plot variants in `src/workflows/plot.cpp`, `src/reporting/` | `regression.stat_oracle`, `unit.smr_numeric`, `regression.synthetic`, `regression.plot_edge` |
| A workflow | `src/workflows/`; `SmrRequest`, `MultiSmrRequest` and `MetaRequest` in its headers | `regression.analysis_workflows`, `regression.e2e`, `regression.multi_v2`, `regression.bld_e2e_multi`, `regression.optional_workflows`, `regression.plot_edge`, `regression.mmap_dense`, `regression.multi_backend` |
| BESD or BLD readers, writers, import, combine, query | `src/data/besd/`, `src/data/genotype/`, `src/data/summary/` | `regression.readers`, `regression.formats`, `regression.imports`, `regression.import_transform_edge`, `regression.combine`, `regression.besd_ops`, `regression.qfile_output`, `regression.data_management`, `regression.synthetic`, `unit.ld_layout` |
| SNP, probe or individual selection | `allele_check`, `freq_check`, `update_geIndx`, `esi_man`, `epi_man` in `src/data/summary/qc_filter.cpp`; `ld_esi_man` in `src/data/genotype/ld_matrix.cpp` | `regression.filters`, `regression.bfile_options`, `regression.bld_e2e_multi`, `unit.smr_numeric` |
| Infrastructure | `src/infra/` | `unit.utilities`, `regression.mmap_dense` |
| Module sources, links, test registration | `CMakeLists.txt`, `cmake/`, `tests/CMakeLists.txt` | `architecture.dependency_audit`, `cli.capability_ledger.audit` |
| MCP server | `scripts/mcp/smr_mcp_server.py` | `regression.mcp` |

## Source layout

Headers live beside their sources under `src/`; there is no separate include tree. `CMakeLists.txt`
builds one static library per module with `smr_add_module`
([cmake/SMRModule.cmake](../../cmake/SMRModule.cmake)). Lowest first:

```text
smr_infra           src/infra/
smr_plink           src/data/genotype/
smr_data_summary    src/data/summary/, src/data/besd/format.cpp, src/data/besd/reader.cpp
smr_analysis_meta   src/analysis/meta_analysis.cpp
smr_besd            src/data/besd/ (import, meta, query, transform, update)
smr_analysis_smr    src/analysis/heidi/, src/analysis/smr/
smr_analysis_multi  src/analysis/multi_smr.cpp
smr_workflows       src/workflows/
smr_cli             src/cli/option_parser.cpp
smr                 src/main.cpp (the executable; src/reporting/ is header-only)
```

Links point downwards in this list; the one edge from Data to Analysis is that `smr_besd` links
`smr_analysis_meta`, although only `src/workflows/meta.cpp` calls it.

`architecture.dependency_audit` ([tests/audit_architecture.py](../../tests/audit_architecture.py))
fails when `src/SMR_data.hpp` exists, when a source under `src/data/` includes `analysis/` or one
under `src/analysis/` includes `workflows/`, when `src/cli/option_parser.cpp` includes
`analysis/smr/` or `analysis/multi_smr.h`, when the `PUBLIC` link block of `smr_cli` names
`smr_analysis_smr` or `smr_analysis_multi`, or when that of `smr_workflows` omits `smr_besd` or
`smr_analysis_meta`. It reads nothing else but `#include` lines, those two link blocks and the
presence of that file.

New code follows `CLI -> Workflow -> Analysis -> Operator -> Backend`: CLI parses typed options
and calls a Workflow; Workflow owns orchestration, data lifetimes and output selection; Analysis
implements statistical methods on in-memory data without reading paths, writing files or printing
result tables; Data/I/O serves Workflow and stays outside the numerical core and must not call
upward into Analysis; Operators hold backend-neutral numerical work with platform implementations
below them; Reporting formats results without computing statistics. Preserve SoA storage, avoid
per-value virtual dispatch in hot loops and prefer runtime context objects over new mutable globals.

## Style and commit rules

- Follow GCTA's project-owned style for new and renamed modules; legacy code keeps its current
  spelling until its owning module is migrated, and legacy files are never bulk-reformatted
  (format only in a standalone style commit or a reviewed vertical migration).
- Functions, variables and namespaces `lower_snake_case`, types `UpperCamelCase`, data members
  with trailing underscore (`sample_count_`), macros and constants `UPPER_CASE`. Use role names
  (`num_xxx` count, `idx` index, `pval`, `se`, `sd`), not `temp`/`tmp` or single letters outside
  plain loop counters.
- 4-space indentation in new domain modules, `#pragma once`, `.h` for interfaces and `.hpp` for
  header-only/templates; include only what the file uses and write `std::`/`Eigen::`
  qualifications rather than namespace-level `using`. Use `std::size_t` for container loops and
  `Eigen::Index` for Eigen bounds; align each `#pragma omp` with its statement.
- Domain module and file names (`data/besd/import.cpp`, `analysis/multi_smr.cpp`), not `p1`, `p2`
  or `p3`; do not merge unrelated modules merely to cut file count.
- Separate pure moves, renames, dead-code deletion, correctness fixes and numerical changes into
  different commits. Compatibility-preserving work requires reference-identical artifacts.

## Compatibility contract

- Preserve every CLI flag, argument arity, parser side effect, dispatch order, output name and
  output format unless the user explicitly approves a compatibility change (including accepted
  no-op flags and order-sensitive behavior). `tests/cli_capability_ledger.json` is the interface
  inventory; run `cli.capability_ledger.audit` after changing CLI parsing, dispatch or test
  coverage, and never remove a flag merely because its current action ignores it.
- Keep the BESD/BLD binary layouts and `SPARSE_FILE_TYPE_3`, `SPARSE_FILE_TYPE_3F` and
  `DENSE_FILE_TYPE_3` unchanged (see [Data conventions](#data-conventions)). Never modify
  `third_party/` or `cmake/CPM.cmake`.

## Command dispatch

`main` (`src/main.cpp`) prints the banner, calls `FLAGS_VALID_CK` (`src/cli/option_parser.hpp`) and
then `smr::cli::run`, which parses options with `parse_options(argc, argv)` in
`src/cli/option_parser.cpp`, prints `Analysis started` and `Hostname` once parsing succeeds, and
calls `dispatch_options`. `FLAGS_VALID_CK` exits with `EXIT_FAILURE` when fewer than two
arguments follow the program name (it then lists `SMR_FLAGS`) or when an argument starting with
`--` is not one of them; an exception that escapes is printed and also ends with `EXIT_FAILURE`.

`parse_options` builds a CLI11 app without CLI11's help flag and registers every name in
`SMR_FLAGS` with `trigger_on_parse()`, so callbacks run in command-line order. CLI11 decides
only how many tokens an occurrence takes: valueless flags none, the optional-value and first-only
flags zero or one, every other flag one. `LegacyOptionCallbacks` first replays the token
consumption of the old lexer to locate each occurrence. Each callback hands its occurrence and the
next raw token to `apply_legacy_option`, whose `strcmp` branches keep every semantic (conversion,
range checks, `FLAG_VALID_CK`, the echo, the `CliOptions` update; `src/cli/cli_options.hpp`). A
required option left without its value at the end of the command is applied after the scan; any
other CLI11 parse error falls back to `FLAGS_VALID_CK` and `FLAG_VALID_CK`, which exit.

`dispatch_options` sets the OpenMP thread count and `OMP_NUM_THREADS` (on macOS it sets neither), defaults
the output prefix to `smr`, builds the `RuntimeContext` (`src/infra/runtime_context.hpp`) and
`AnalysisOptions` (`src/analysis/analysis_options.hpp`), and runs the first matching branch of a
fixed chain of 23. `smr_flag_` defaults to true, so an invocation without an action flag runs
`run_smr`, and order-sensitive flags shadow each other: `--est-n` reaches `est_effect_splsize`
only together with `--trans`.

`cli.capability_ledger.audit` ([tests/audit_cli_ledger.py](../../tests/audit_cli_ledger.py))
checks `tests/cli_capability_ledger.json` against that code and `tests/CMakeLists.txt`: the 126
names and order of `SMR_FLAGS` against the ledger `options`, one `apply_legacy_option` branch per
flag with a matching arity (0, 1 or `0..1`), and each ledger route's id, order, condition and
called functions against the dispatch chain, which must still start at `if (options.shownflag_)`
with `lookup` as the 13th branch. Every `test_cases` and `behavioral_cases` entry must name a
registered CTest test and a scenario string present in its Python driver, and
`behavioral_required` is `all`, so an empty `behavioral_cases` list fails. The parser side
effects of the global no-ops `--efile`, `--esd-std`, `--probe-var`, `--smr-file` and
`--extract-trait` are pinned by `must_preserve`. A new flag or route also changes the pinned
counts and ids in `option_parser.hpp`, the audit and the ledger.

## Data conventions

`BedData` and `LdData` (`src/data/genotype/`), `EqtlData` (`src/data/summary/epi_esi_reader.hpp`)
and `GwasData` (`src/data/summary/gwas_reader.hpp`) are structures of arrays: one `std::vector`
per attribute and a name-to-index map. A new attribute is a parallel vector that every filter,
compaction and `reset_*` path must carry. Each struct maps a compact index (position of a
retained item) to the raw index in file order: `BedData::include_` and `keep_`,
`LdData::esi_include_`, `EqtlData::esi_include_` and `include_`, `GwasData::include_`. After
`allele_check` the i-th entries of `BedData::include_`, `GwasData::include_` and
`EqtlData::esi_include_` name the same SNP. `update_gwas` (`src/data/summary/qc_filter.cpp`),
`update_esi` and `update_epi` (`src/data/besd/reader.cpp`) compact a struct in place and turn its
vector into the identity, so the compact index `j` addresses the GWAS and eQTL arrays directly
and the genotype arrays through `bdata->include_[j]`. In sparse BESD storage `rowid_` holds the
compact SNP index of each value, remapped by `read_besd_file` when SNPs were filtered.

The BESD file-type constants are global `constexpr` values in `src/infra/comm_func.hpp`:
`DENSE_FILE_TYPE_1` (0), `SPARSE_FILE_TYPE_3F` (`0x40400000`), `SPARSE_FILE_TYPE_3` (3) and
`DENSE_FILE_TYPE_3` (5). Never change them or the BESD and BLD layouts (the compatibility
contract above): the readers in `src/data/besd/` branch on them. Allele harmonisation is
`allele_check` (`src/data/summary/qc_filter.cpp`, five overloads): PLINK, GWAS and eQTL; BLD, GWAS
and eQTL; GWAS and eQTL alone (`--heidi-off`); and two overloads for the exposure and outcome eQTL datasets of
a dual-xQTL run, with and without PLINK. The eQTL
alleles are the reference: a SNP is kept when the other datasets carry the same alleles or the
swapped pair, with the GWAS effect, allele labels and frequency, the genotype reference allele or
the BLD entry flipped to match, and is dropped otherwise. In `run_smr`, `freq_check` follows on
the `--bfile` and `--heidi-off` routes unless `--disable-freq-ck` is given; the `--bld` route
checks frequencies inside `allele_check`.

The SMR and HEIDI call chain of `--smr`:

```text
run_smr             src/workflows/smr.cpp: read_gwas_data, read_esi_file, esi_man, LD reference
                      (--bfile: read_bim_file, allele_check, read_bed_file, calcu_mu, filter_snp_maf, freq_check;
                       --bld: read_ld_esi_file, ld_esi_man, allele_check, read_bld_header, read_bld_layout),
                      update_gwas, read_epi_file, epi_man, read_besd_file
  smr_heidi_func    src/analysis/smr/smr_analysis.cpp: fill_smr_wk per probe, top SNP (max_abs_id or
                    max_zsmr_id), compute_smr_estimate, HEIDI (heidi_test_ref_new, heidi_test_new,
                    heidi_test; src/analysis/heidi/heidi_test.cpp)
    SmrReportWriter::write_row   src/reporting/smr_report.hpp
```

`--heidi-off` skips the LD reference and makes `smr_heidi_func` write `NA` for `p_HEIDI` and
`nsnp_HEIDI`. `--heidi-mtd 1` (the default) selects `heidi_test_new` on the `--bfile` route
(`heidi_test_ref_new` when a target SNP is given by `--target-snp` or a target list) and
`heidi_test_ref_new` on the trans route, and `--heidi-mtd 0` selects the legacy `heidi_test` on
both; the `--bld` route runs `heidi_test_ref_new` for any `--heidi-mtd` value. LD matrices come from `cor_calc`
(`src/analysis/heidi/ld_covariance.hpp`) and `--max_num_ld` caps the candidates through
`AnalysisOptions::max_num_ld_`; p-values come from `distributions::` in `src/infra/`.

## Tests

`tests/CMakeLists.txt` registers 30 tests: 25 `regression.*` tests (23 drivers; `run_regression.py`
three times), three `unit.*` executables and two audits. A regression driver is a Python script that
receives `--smr` and `--work-dir`, runs the binary on inputs it generates and checks the result;
drivers are marked `RUN_SERIAL` and write below `<build>/tests/output/<test name>`.

- Synthetic input: `tests/generate_synthetic.py` writes a PLINK reference panel, `gwas.ma`,
  `eqtl.qfile`, an ESD list with per-probe `.esd` files and `manifest.json` from
  `random.Random(seed)` alone, so the same arguments give the same bytes for a given
  `--output-dir` (`my.flist` embeds absolute ESD paths, and `manifest.json` embeds the hash of `my.flist`).
- Independent oracles: the drivers decode `.besd` and `.bld` with `struct`, read `.esi` and
  `.epi` as text tables, and recompute the expected values in float64 Python;
  `regression.synthetic` also requires byte-identical `.smr` output for one and four threads.
- Negative scenarios assert a diagnostic and a nonzero exit code; most drivers require exit
  code 1, while `run_import_regression.py` and one check in `run_format_regression.py` accept
  any nonzero exit code, including a crash.

The statistical oracle is `tests/stat_oracle.py`, a float64 implementation with two HEIDI
procedures, the published quadratic forms and SMR's C++ algorithm. `regression.stat_oracle` runs
`run_stat_oracle_regression.py` on a 48-SNP, 4-probe fixture, asserts the reported statistics
against the C++-convention pipeline, and asserts, rather than tunes away, its known deviations
from the published formulas, recorded in `stat_oracle_summary.json`. The `unit.*` tests are C++
executables built from `tests/` with `check` helpers and a nonzero exit on failure:
`unit.ld_layout` (`get_ld_layout`), `unit.smr_numeric` (workspace filling, allele harmonisation,
HEIDI selection) and `unit.utilities` (`src/infra/`). The audits run no binary (see
[Source layout](#source-layout) and [Command dispatch](#command-dispatch)).

## Regression requirements

The commands are in [Tests and gates](../build.md#tests-and-gates); the complete gate before a
commit is the block in [AGENTS.md](../../AGENTS.md#verification). CI (`.github/workflows/ci.yml`)
runs the Linux `mkl` and `none` builds and macOS arm64 (`none`) without `SMR_REFERENCE_BINARY`:
all 30 tests still run, but reference byte comparisons do not. Never set `SMR_REFERENCE_BINARY`
on a non-`mkl` backend.

- **Coverage** (`tests/run_coverage.sh`): the script removes an existing build directory
  (`SMR_COVERAGE_CLEAN=0` keeps it), rebuilds with `--coverage -O0 -g`, runs CTest with
  `SMR_REFERENCE_BINARY` cleared and applies `tests/audit_coverage.py` to the gcovr summary of
  `src/`. The floors are 98% effective total line coverage and 95% per file
  (`SMR_COVERAGE_MIN_TOTAL`, `SMR_COVERAGE_MIN_FILE_LINE`), backed by a 95% raw gcovr floor
  (`SMR_COVERAGE_MIN_LINE`). `SMR_COVERAGE_REPORT_ONLY=1` enforces nothing and only prints the
  raw and effective percentages; use it while coverage is being expanded, but never reduce an
  achieved floor or exclude first-party files / delete live functionality to inflate coverage.
  `EXEMPT_LINES` in `audit_coverage.py` maps a file to a reason with call-chain evidence and line
  ranges that leave the denominators; a larger entry aborts the audit as stale: delete it with
  its dead code. Report pre-existing failures separately rather than hiding them.
- **Sanitizers**: for a C++ behaviour, ownership or concurrency change, build separately and run:

  ```sh
  cmake -S . -B build/Sanitizer -G Ninja \
    -DCMAKE_BUILD_TYPE=RelWithDebInfo -DBUILD_WITH_MIMALLOC=OFF \
    -DCMAKE_C_FLAGS="-fsanitize=address,undefined -fno-omit-frame-pointer" \
    -DCMAKE_CXX_FLAGS="-fsanitize=address,undefined -fno-omit-frame-pointer" \
    -DCMAKE_EXE_LINKER_FLAGS="-fsanitize=address,undefined"
  cmake --build build/Sanitizer --parallel 8
  LD_PRELOAD=/lib64/libasan.so.8 ctest --test-dir build/Sanitizer --output-on-failure
  ```
  On this development host `/etc/ld.so.preload` loads `liblsp.so` into every process ahead of the
  ASan runtime, so a sanitized binary stops at startup with `ASan runtime does not come first in
  initial library list`; the preload is required for every sanitized command, including a
  `unit.*` test run by hand. `build/Sanitizer/CMakeCache.txt` records these flags.

## Reference binary

The differential reference is `smr` built from commit `3b7130f` with `SMR_BLAS_BACKEND=mkl`; the
gate block in AGENTS.md names it `/tmp/opencode/smr-structure-baseline-3b7130f`. Keep it outside
the build trees in a location that survives them (`make distclean` removes `build/` and the
coverage script deletes its directory), and never replace it with another commit or backend.
Set `SMR_REFERENCE_BINARY` to it for the Release suite. The byte comparison holds only for a build
configured like the reference: with `SMR_BLAS_BACKEND=none`, or any configuration that links the
`eigen` tree of the `gcta_linalg` package, LD correlations differ in the last digits and so do the
`.bld` files and the comparisons that include them, which is a backend difference, not a defect.
Drivers compare the files an invocation produces, never its log; the banner carries the build date
and time, and the run-start lines carry the start time and the host name.

## Benchmarking

`tests/run_benchmark.py` is not a CTest test, but performance changes need interleaved A/B
evidence and matching artifacts:
`python3 tests/run_benchmark.py --baseline <old>/smr --candidate <new>/smr --work-dir <dir>`.
It generates one synthetic input, lets the baseline binary derive the BESD and BLD inputs, and
runs seven scenarios (`make-besd`, `query-besd`, `combine-besd`, `make-bld`, `smr-bfile`, `smr-bld`,
`smr-only`) at each count of `--threads` (default `1 4`). Each iteration runs both binaries back to
back and reverses their order on alternate iterations; `--warmups` iterations (default 1) are
discarded and the medians of `--repeats` (default 5) give the wall, CPU and peak-memory ratios.
Every timed run pins the thread variables and SHA-256-hashes its output files; the hashes must
agree across the repeats of one binary and between the two binaries, or the script exits nonzero
after writing `<work-dir>/report.json`. The measurement uses `os.fork` and `os.wait4`, so the
script needs a POSIX platform and stops with an error where they are missing.
