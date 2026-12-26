# SMR development

## Compatibility contract

- Preserve every existing CLI flag, argument arity, parser side effect, dispatch order, output name and output format unless the user explicitly approves a compatibility change. This includes accepted no-op flags and order-sensitive behavior.
- `tests/cli_capability_ledger.json` is the machine-readable interface inventory. Run `cli.capability_ledger.audit` after changing CLI parsing, dispatch or test coverage. Do not remove a flag merely because its current action ignores it.
- Keep BESD/BLD binary layouts and the `SPARSE_FILE_TYPE_3`, `SPARSE_FILE_TYPE_3F` and `DENSE_FILE_TYPE_3` constants unchanged. Never modify `third_party/` to make a refactor pass.
- Separate pure moves, renames, dead-code deletion, correctness fixes and numerical changes into different commits. Require reference-identical artifacts for compatibility-preserving work.

## Style for new and renamed code

Follow GCTA's project-owned style for new and renamed modules; legacy code keeps its current spelling until its owning module is migrated.

- Functions, variables and namespaces: `lower_snake_case`; types: `UpperCamelCase`; data members: trailing underscore (`sample_count_`); macros and constants: `UPPER_CASE`.
- Use meaningful role names rather than `temp`, `tmp` or single-letter names outside plain loop counters. Use `num_xxx` for a number of items, `idx` for an index and `pval`, `se`, `sd` for those statistics.
- Use 4-space indentation in new domain modules, `#pragma once`, `.h` for interfaces and `.hpp` for header-only/template definitions. Include only what the file uses and write `std::`/`Eigen::` qualifications instead of namespace-level `using` declarations.
- Use `std::size_t` for standard-container loops and `Eigen::Index` for Eigen bounds. Align each `#pragma omp` with its associated statement.
- Do not bulk-reformat legacy files. Format a module only in its own standalone style commit or as part of an explicitly reviewed vertical migration.

## Target architecture

New code follows `CLI -> Workflow -> Analysis -> Operator -> Backend`; Data/I/O is used by Workflow and stays outside the numerical core. Reporting formats results without computing statistics.

- CLI parses typed options and calls a Workflow.
- Workflow owns command orchestration, data lifetimes and output selection.
- Analysis implements statistical methods on in-memory data and does not read paths, write files or print result tables.
- Data owns summary/genotype readers, writers, filtering and format conversion. It must not call upward into Analysis.
- Operators contain backend-neutral numerical work; platform implementation belongs below them.
- New module and file names describe their domain (`data/besd/import.cpp`, `analysis/multi_smr.cpp`), not `p1`, `p2` or `p3`. Do not merge unrelated modules merely to reduce file count.
- Preserve SoA storage and avoid per-value virtual dispatch in hot loops. Introduce runtime context objects instead of adding more mutable globals.

## Documentation

Keep `README.md` to the introduction, website link and documentation index. Details live under `docs/`: [build guide](docs/build.md), [CLI guide](docs/user/cli_guide.md) and [development guide](docs/development/dev.md). Documentation must match the current source: when a document and the code disagree, check the source and report the conflict rather than silently choosing one.

## Verification

Run the relevant checks after each logical change and the complete gates before committing:

```bash
cmake --build build/Release --parallel 8
SMR_REFERENCE_BINARY=/tmp/opencode/smr-structure-baseline-3b7130f ctest --test-dir build/Release --output-on-failure
SMR_COVERAGE_REPORT_ONLY=1 bash tests/run_coverage.sh build/Coverage
```

Run the ASan/UBSan suite for C++ behavior, ownership or concurrency changes. Report pre-existing failures separately rather than hiding them.

The required final floors are 98% effective total line coverage and 95% per-file line coverage for project-owned C++ under `src/`; `third_party/` is excluded. `tests/audit_coverage.py` removes only documented unreachable/gcov-artifact lines (with call-chain evidence) from the denominators and prints raw and effective percentages; delete each registry entry together with its dead code. While coverage is being expanded, use report-only mode and never reduce an achieved floor. Do not exclude difficult first-party files or delete live functionality to inflate coverage. Benchmark timing is not a CTest gate, but performance changes need interleaved A/B evidence and matching artifacts.
