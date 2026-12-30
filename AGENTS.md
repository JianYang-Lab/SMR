# SMR development

Follow the [build guide](docs/build.md) for build, test, coverage and formatting commands and the [development guide](docs/development/dev.md) for the compatibility contract, style, target architecture, commit and reference policy. Read the [CLI guide](docs/user/cli_guide.md) before changing options or actions. Keep `README.md` to the introduction, website link and documentation index; documentation must match current source, and document/code conflicts are reported rather than silently resolved.

## Compatibility contract

Preserve CLI flags, argument arity, parser side effects, dispatch order and output names/formats (including no-op flags and order-sensitive behavior) unless the user explicitly approves; never drop a flag just because its action ignores it. Keep BESD/BLD layouts and the `SPARSE_FILE_TYPE_3`, `SPARSE_FILE_TYPE_3F` and `DENSE_FILE_TYPE_3` constants unchanged. Pinned-reference artifacts must stay byte-identical for `SMR_BLAS_BACKEND=mkl` builds; do not replace the reference binary.

## Third-party policy

Never touch `third_party/` or `cmake/CPM.cmake`.

## License

The root `LICENSE` is GPL v2. Do not rewrite or harmonize source-file copyright or license headers without explicit maintainer approval.

## Verification

Run these gates before committing (full policy in the [development guide](docs/development/dev.md#regression-requirements)):

```bash
cmake --build build/Release --parallel 8
SMR_REFERENCE_BINARY=/tmp/opencode/smr-structure-baseline-3b7130f ctest --test-dir build/Release --output-on-failure
SMR_COVERAGE_REPORT_ONLY=1 bash tests/run_coverage.sh build/Coverage
```
