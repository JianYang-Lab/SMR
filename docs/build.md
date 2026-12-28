# Build SMR

## Requirements

Prerequisites:

- CMake 3.18 or later (`CMakeLists.txt` declares `cmake_minimum_required(VERSION 3.18...)`).
- Ninja for `make build` and for `tests/run_coverage.sh`, which configure with `-G Ninja`. A manual configure uses the default generator.
- A C and C++ compiler with C++17 support. The project requires the C++17 standard and checks neither compiler vendor nor version.
- OpenMP (`find_package(OpenMP REQUIRED)`).
- Python 3.10 or later, standard library only, for the tests (`tests/run_optional_workflow_regression.py` uses `itertools.pairwise`). CMake registers them with any Python 3 interpreter it finds, whatever its version, and prints a warning when it finds none.
- `gcovr` for the coverage gate; `tests/run_coverage.sh` exits before configuring without it.

CPM fetches the remaining dependencies when you configure, so the first configure needs network access: Eigen, zlib, fmt, spdlog, CLI11 and, unless `BUILD_WITH_MIMALLOC=OFF`, mimalloc, each pinned in `CMakeLists.txt`. Set the `CPM_SOURCE_CACHE` environment variable to share the downloads between build trees. With `SMR_BLAS_BACKEND=openblas` and no system OpenBLAS, CPM also builds OpenBLAS v0.3.30 from source.

SMR links the linear algebra operator library `gcta::linalg` of [GCTA](https://github.com/jianyangqt/gcta) from that project's `gcta_linalg` CMake package instead of building it (`cmake/SMRLinalg.cmake`). When `GCTA_LINALG_DIR` is not set, configure downloads `GCTA_LINALG_VERSION` (default `2.0.0`) from GCTA's GitHub releases into `<build>/_deps/gcta_linalg-<version>/` and reuses that cache on later configures of the same build tree without network access; `make distclean` removes `build/` and the cache with it. Verified SHA256 hashes are pinned in `cmake/SMRLinalg.cmake` (`2.0.0` has `linux-x86_64` and `macos-arm64` prebuilt archives).

Each archive holds one directory, `gcta_linalg-<os>-<arch>`, with one install tree per math backend: `mkl/`, built against oneMKL, and `eigen/`, which needs no math library, in `linux-x86_64`; only `eigen/` in `macos-arm64`. The package carries no oneMKL binaries, so a build that links `mkl/` must find oneMKL itself. The prebuilt `linux-x86_64` archive was built on Ubuntu 22.04 (glibc 2.35 or newer) and with `-march=x86-64-v3`. On an older-glibc system, on a platform without a prebuilt archive (for example `linux-arm64` or Intel macOS), or for a custom build, set `GCTA_LINALG_DIR` to a local package instead. Build a local package in a GCTA checkout:

```sh
scripts/package_linalg.sh        # build/gcta_linalg-<os>-<arch>.tar.gz
```

The script runs on Linux and macOS and needs `tar`, `cmake`, `ninja` and `sha256sum` or `shasum`. Extract its tarball and point `GCTA_LINALG_DIR` at the extracted directory, at one of the trees, or at the directory that holds `gcta_linalgConfig.cmake`.

Through `gcta::math_abi` the package carries the `-march` flag in both trees, and in the `mkl` tree also the Eigen definitions (`EIGEN_USE_MKL_ALL`, `EIGEN_MKL_NO_DIRECT_CALL`) and oneMKL (`MKL::MKL`); in the `mkl` case SMR adds no Eigen definitions or oneMKL libraries of its own, only `-fpermissive` on GCC/Clang. With `SMR_BLAS_BACKEND=openblas` (and in every other configuration that does not link `mkl`) the build links the package's `eigen` tree, whose `gcta::math_abi` carries only `-march`; for `openblas` SMR adds `EIGEN_USE_BLAS` and the OpenBLAS library itself (`cmake/SMRLinalg.cmake`, `cmake/SMRModule.cmake`, `cmake/SMRBlas.cmake`). That flag is fixed when the package is built (`GCTA_LINALG_ARCH` in GCTA's `linalg/` project; `auto` selects `-march=x86-64-v3` on x86-64 and `-march=armv8.5-a` on arm64), and the configure summary reports it as `arch:`. Do not add an architecture flag of your own: Eigen types cross the library boundary. The executable requires a CPU that supports the package's ISA level.

## Configure and build

The Makefile wraps local Linux builds. Plain `make` prints help; `make build` runs `./scripts/linux/build.sh -g`. On macOS, build with `scripts/macos/build.sh` instead.

```sh
make build
```

The script defaults to `BUILD_TYPE=RelWithDebInfo`, `SMR_BLAS_BACKEND=mkl` and `MKL_DIR=/opt/intel/oneapi/mkl/latest/lib/cmake/mkl`, configures with Ninja into `build/<BUILD_TYPE>` and produces `build/RelWithDebInfo/smr`. The Makefile exports `BUILD_TYPE`, `SMR_BLAS_BACKEND` and `MKL_DIR`: a value from the environment or the `make` command line replaces each default. `GCTA_LINALG_DIR` is passed through only when given in the environment or on the `make` command line; otherwise CMake downloads the package into `build/<BUILD_TYPE>/_deps`. The remaining targets are `make clean` (the `clean` target of `build/<BUILD_TYPE>`; the CMake cache and fetched dependencies stay), `make distclean` (removes `build/`) and the formatting pair described in [Tests and gates](#tests-and-gates).

A manual configure needs no Ninja and defaults to `CMAKE_BUILD_TYPE=Release`, so `cmake -S . -B build` writes `build/smr` with a single-config generator. The gate commands below use `build/Release`:

```sh
cmake -S . -B build/Release -DCMAKE_BUILD_TYPE=Release
cmake --build build/Release --parallel 8
```

The variables to decide at configure time:

- `CMAKE_BUILD_TYPE`: `Release` when it is not set; the helper scripts pass their `BUILD_TYPE` (`RelWithDebInfo` for `scripts/linux/build.sh`, `Release` for `scripts/macos/build.sh` and `scripts/hpc/build.sh`).
- `GCTA_LINALG_DIR` (cache variable or environment variable): optional local package override, as described above; when set it takes precedence over downloading and is not checked against `GCTA_LINALG_VERSION`.
- `GCTA_LINALG_VERSION` (cache variable or environment variable, default `2.0.0`): GCTA release version to download from GitHub when `GCTA_LINALG_DIR` is unset. Only versions with a pinned SHA256 hash in `cmake/SMRLinalg.cmake` and the current platform are accepted.
- `SMR_BLAS_BACKEND`: the BLAS backend of Eigen; `mkl` (default), `openblas` or `none`.
  - `mkl`: Intel oneMKL, searched through `MKL_DIR` (the directory of `MKLConfig.cmake`), `MKL_ROOT`, the `MKLROOT` environment variable and `/opt/intel/oneapi/mkl/latest`. A missing oneMKL produces a warning and Eigen's native backend; `mkl` never applies on macOS. With oneMKL found on Linux the build links the `mkl` tree of the package; every other configuration links the `eigen` tree, and the configure stops when the tree does not match the backend.
  - `openblas`: a system OpenBLAS, found on the default library search paths or under `OPENBLAS_ROOT` (a cache entry or an environment variable); when none is installed, CPM builds OpenBLAS from source.
  - `none`: Eigen's native backend.
  - `-DBUILD_WITH_MKL=OFF` is the legacy switch that turns the `mkl` backend into `none`.
- `BUILD_WITH_MIMALLOC` (default `ON`): links mimalloc as the global allocator: the static library, except on macOS, where the single mimalloc object file is linked because an archive leaves out the malloc-zone registration that routes allocations made inside system libraries through mimalloc.
- `SMR_STATIC_LINK` (default `OFF`): Linux-only option that statically links the C++ runtime, `libgomp`, zlib and, for the `mkl` backend, oneMKL into `smr`, leaving only glibc base libraries dynamically linked (an `ON` value outside Linux fails at configure time). It requires GCC's static C++ and OpenMP runtime archives and, for `mkl`, an installed oneMKL with its static libraries. `scripts/linux/package.sh` requires a build configured with it.
- `BUILD_TESTING` (default `ON`, from CTest): registers the tests.

The configure ends with one summary line: `smr <version> | <build type> | BLAS: <backend> | linalg: gcta_linalg <version>, <mkl|eigen> package | mimalloc: <ON|OFF> | arch: <flag or none>`. The remaining variables, such as the oneMKL threading layer and interface width, are documented in `cmake/SMRBlas.cmake`, `cmake/SMRMKL.cmake` and `cmake/SMRLinalg.cmake`.

All three build helper scripts (`scripts/linux/build.sh`, `scripts/macos/build.sh` and `scripts/hpc/build.sh`) accept `-f` (`--fresh` to CMake, a fresh configure), `-g` (run the configure step) and `--help`. The first two also configure when `build/<BUILD_TYPE>` does not exist.

## Tests and gates

`BUILD_TESTING` is on by default; CMake registers the tests when it finds a Python 3 interpreter. Build and run them with (the directories of the configure above; `build/RelWithDebInfo` after `make build`):

```sh
cmake --build build/Release --parallel 8
SMR_REFERENCE_BINARY=/path/to/reference/smr ctest --test-dir build/Release --output-on-failure
```

The 30 registered CTest tests fall into three kinds; `tests/CMakeLists.txt` is the authority for the names. The 25 `regression.*` tests are Python drivers that run the `smr` binary on inputs they generate and check the outputs; the module docstring of each driver states what it covers, and most also describe how the output is checked. They are marked `RUN_SERIAL` and write under `<build>/tests/output/<test name>`. `run_regression.py` is registered three times (`regression.synthetic`, with `--individuals 63` and `65`); the other 22 drivers have one test each. The three `unit.*` tests are C++ executables built from `tests/`: `unit.ld_layout`, `unit.smr_numeric` and `unit.utilities`. The two audits read the source tree and do not run `smr`: `cli.capability_ledger.audit` (`tests/audit_cli_ledger.py`) checks `tests/cli_capability_ledger.json` against the flag registry and dispatch chain in `src/cli/` and against the registered CTest names, and `architecture.dependency_audit` (`tests/audit_architecture.py`) checks the include and link boundaries between the source layers.

`SMR_REFERENCE_BINARY` turns the suite into a differential test. Nineteen of the 23 regression drivers take `--reference`, which defaults to that variable; when a binary is given they also run it on the same inputs and compare the produced files byte for byte. The four drivers that ignore it are `run_mmap_regression.py`, `run_mcp_regression.py`, `run_multi_backend_regression.py` and `run_bfile_option_regression.py`.

The complete gate before a commit is the one in `AGENTS.md` (the reference binary path here is a placeholder; coverage runs against a local `mkl` package only when `GCTA_LINALG_DIR` is set, otherwise downloads `gcta_linalg` into `build/Coverage/_deps`):

```sh
cmake --build build/Release --parallel 8
SMR_REFERENCE_BINARY=/path/to/reference/smr ctest --test-dir build/Release --output-on-failure
SMR_COVERAGE_REPORT_ONLY=1 bash tests/run_coverage.sh build/Coverage
```

The first command builds, the second runs the whole suite against the reference binary and the third measures line coverage. Gate policy, the reference binary and the coverage floors are in [Regression requirements](development/dev.md#regression-requirements).

`tests/run_coverage.sh` takes the build directory as its only argument (`build/Coverage` by default) and passes `GCTA_LINALG_DIR` from the environment when set (otherwise CMake downloads `gcta_linalg` into `<build>/_deps`). It links the `mkl` backend, so oneMKL must be found. It removes an existing build directory (`SMR_COVERAGE_CLEAN=0` keeps it), configures a Debug build with `--coverage -O0 -g`, the `mkl` backend and `BUILD_WITH_MIMALLOC=OFF`, builds with `TEST_JOBS` (default 8) jobs and runs CTest with `SMR_REFERENCE_BINARY` cleared. gcovr then reports the lines of `src/` in `coverage.txt` and `coverage.json` under `<build>/coverage/`, and `tests/audit_coverage.py` applies the floors: 98% effective total line coverage and 95% per file by default (`SMR_COVERAGE_MIN_TOTAL`, `SMR_COVERAGE_MIN_FILE_LINE`), with a 95% raw gcovr backstop (`SMR_COVERAGE_MIN_LINE`). Report-only mode prints the percentages without enforcing them; omit `SMR_COVERAGE_REPORT_ONLY=1` to enforce the floors.

`make fmt-check` is the formatting counterpart: it lists the `src/` files of the Makefile's `SOURCES` list that `make fmt` (clang-format plus `scripts/dev/indent_omp_pragma.pl`) would rewrite, and needs `clang-format` and `perl`.

`.github/workflows/ci.yml` runs on pushes to `main` and pull requests: `ubuntu-22.04` with `SMR_BLAS_BACKEND=mkl` (installs `intel-oneapi-mkl-devel`) and `none`, and `macos-15` (arm64) with `none`. It caches CPM sources and `build/Release/_deps/gcta_linalg-2.0.0`, builds and runs `ctest` with `SMR_REFERENCE_BINARY` empty, so CI checks the independent oracles, unit tests and audits without reference byte comparisons.

`tests/run_benchmark.py` is not a CTest test. It interleaves two binaries over seven scenarios (`make-besd`, `query-besd`, `combine-besd`, `make-bld`, `smr-bfile`, `smr-bld`, `smr-only`), measures wall time, CPU time and peak memory of every run with `os.fork` and `os.wait4` (so it needs a POSIX platform), and hashes the output artifacts of every timed run. It writes `<work-dir>/report.json` and exits non-zero when the hashes differ between repeats or between the two binaries.

```sh
python3 tests/run_benchmark.py --baseline /path/to/baseline/smr --candidate build/Release/smr --work-dir /tmp/opencode/smr-bench
```

## Install and packages

CMake installs the `smr` executable and the desktop entry and icons from `resources/` that `linuxdeploy` needs for the AppImage: `bin/smr`, `share/applications/smr.desktop`, `share/icons/hicolor/256x256/apps/smr.png` and `share/icons/hicolor/scalable/apps/smr.svg` below the prefix. Choose the prefix at configure time (`CMAKE_INSTALL_PREFIX`) or at install time:

```sh
cmake --install build/Release                      # the configured prefix
cmake --install build/Release --prefix /opt/smr    # override
```

`scripts/linux/build.sh` and `scripts/hpc/build.sh` configure the prefix as `build/<BUILD_TYPE>/installed/usr`; a manual configure and `scripts/macos/build.sh` leave it untouched.

Three scripts package a binary:

- `scripts/linux/package.sh` packages an existing build of `smr` into `smr-<version>-Linux-<arch>.tar.gz` in `OUTPUT_DIR` (default `<repo>/build`), from `BUILD_DIR` (default `<repo>/build/Release`, relative paths resolved against the repository root) which must contain `smr` and be configured with `SMR_STATIC_LINK=ON`. The tarball has one top-level directory `smr-<version>-Linux-<arch>` containing only `smr`, with the version from `src/config.h` and `<arch>` from `uname -m` (for example `smr-1.4.3-Linux-x86_64.tar.gz` with directory `smr-1.4.3-Linux-x86_64`). It needs `tar`, `readelf`, `ldd`, `sha256sum` and `install`, checks that the staged and extracted binary links only glibc base libraries with no unresolved `ldd` entries (warning when glibc exceeds 2.35), and from another directory with `LD_PRELOAD` and `LD_LIBRARY_PATH` unset runs the extracted `smr` on the no-argument flag list (exit 1, `* Version <version> Linux` banner) and, when `python3` and `tests/generate_synthetic.py` are available, on `--make-besd` and an SMR analysis run (skipped with a warning otherwise). Pass `-h` for usage or `KEEP_STAGE=1` to keep staging files; it prints the tarball path and SHA256 at the end.
- `scripts/macos/package.sh` packages an existing macOS build (run `scripts/macos/build.sh` first): it takes `smr` from `build/<BUILD_TYPE>` (`BUILD_TYPE` environment variable, default `Release`), copies it into `build/<BUILD_TYPE>/package` and runs `dylibbundler` to collect non-system dylibs (libz, libomp) in `libs/` and rewrite install names to `@executable_path/libs/`, writing `build/<BUILD_TYPE>/smr-<version>-macOS-<arch>.zip` with one top-level directory `smr-<version>-macOS-<arch>` holding `smr` and `libs/`. It needs `dylibbundler`, `zip`, `codesign` and `otool`, with the version from `src/config.h` and `<arch>` from `uname -m`. After `dylibbundler` it re-signs `libs/*.dylib` and `smr` ad hoc with `codesign` and verifies the signatures, and refuses to archive when `otool -L` on `smr` lists dependencies outside `@executable_path/`, `/usr/lib/` or `/System/Library/`. It creates the zip with `COPYFILE_DISABLE=1` and `zip -r -X` so macOS extended attributes do not add `._*` entries. Pass `-h` for usage.
- `scripts/hpc/package.sh` packages an existing HPC build (run `scripts/hpc/build.sh -g` first to configure and build with the install prefix): after loading the site modules `gcc/11.2.0 cmake intelmkl`, it runs `cmake --install` into the configured prefix, copies the oneMKL kernels `libmkl_avx512.so.2`, `libmkl_avx2.so.2` and `libmkl_def.so.2` into its `lib/` and strips them, and builds an AppImage of the install tree with `linuxdeploy` and `appimagetool`, which it takes from `LINUX_DEPLOY_BIN` and `APP_IMAGE_TOOL_BIN` with the runtime file from `APP_IMAGE_RUNTIME_FILE`. Pass `-h` for usage.

### GitHub releases

`.github/workflows/tagged.yml` runs when a tag is pushed (`push` on tags matching `"**"` except `nightly-dev`, which `nightly.yml` owns; there is no `workflow_dispatch`) and calls the reusable workflow `.github/workflows/package.yml`, which builds and publishes the release packages. Before any build starts, a version check fails unless the tag, with one optional leading `v` removed, equals `SMR_VERSION` in `src/config.h` (for `1.5.0`, both `1.5.0` and `v1.5.0` pass).

- Linux is built on `ubuntu-22.04` with the `mkl` backend and static linking, and runs the full CTest suite before packaging; macOS is built on `macos-15` (arm64) with the `none` backend. The release files are `smr-<version>-Linux-x86_64.tar.gz` (top-level directory `smr-<version>-Linux-x86_64/` containing `smr`) and `smr-<version>-macOS-arm64.zip` (top-level directory `smr-<version>-macOS-arm64/` containing `smr` and `libs/`).
- Each archive is extracted and smoke-tested before upload: the Linux tarball is tested on the runner by `scripts/linux/package.sh` and again in a clean `ubuntu:22.04` container without compilers or oneMKL, and the macOS zip is tested unzipped on `macos-15`, each checking the no-argument flag list, `--make-besd` and an SMR analysis run.
- The publish job writes `SHA256SUMS` for the two archives and uses `gh` (`gh release create` with `--verify-tag`, title `SMR <version>`) to create the GitHub Release as an immediately published, non-draft, non-prerelease release; when the release already exists it runs `gh release upload --clobber` only to replace the assets (the two archives and `SHA256SUMS`).
- The Linux package runs on glibc 2.35 (Ubuntu 22.04) or newer with a CPU supporting `x86-64-v3`, without oneMKL, a compiler or shared C++/OpenMP runtimes installed; the macOS package requires Apple Silicon (`arm64`).

`.github/workflows/nightly.yml` runs daily at 02:37 UTC+8 (`37 18 * * *`) and on `workflow_dispatch`, only on the default branch, and calls `.github/workflows/package.yml` with `source_ref: dev`, `release_tag: nightly-dev` and `rolling: true`. A rolling run skips the version check and skips the whole run when `nightly-dev` already points at the `dev` HEAD or when that commit carries a formal release tag. The publish job creates or updates one prerelease Release `nightly-dev` (title `Nightly dev (<UTC build time>)`, never marked latest) with `gh release upload --clobber`, then moves the tag to the built commit; if the first upload of a new draft fails it deletes the draft and its tag so the next run retries. The archives keep the `smr-<version>-...` names of the current `SMR_VERSION`, and the release notes identify a nightly build by commit and build time.

## macOS

On macOS, build with `scripts/macos/build.sh` (or configure manually). It sets `OpenMP_ROOT` to `/opt/homebrew/opt/libomp` by default, the Homebrew `libomp` prefix, so that `find_package(OpenMP REQUIRED)` finds the library, and keeps a value given in the environment. It defaults to `BUILD_TYPE=Release`, `SMR_BLAS_BACKEND=none` and the default generator, and writes `build/Release/smr`. OneMKL is disabled on macOS, so every macOS build links the `eigen` tree of the package and uses Eigen's native backend unless `SMR_BLAS_BACKEND=openblas` is chosen. On Apple Silicon CMake downloads `gcta_linalg` (`macos-arm64`) into `<build>/_deps` unless `GCTA_LINALG_DIR` is set in the environment.

Ordinary builds with `scripts/macos/build.sh` need neither `dylibbundler` nor `zip`; `scripts/macos/package.sh` needs `dylibbundler`, `zip` and `codesign`, and after `dylibbundler` it re-signs `libs/*.dylib` and `smr` ad hoc with `codesign` and verifies the signatures ([Install and packages](#install-and-packages)).

## HPC clusters

`scripts/hpc/build.sh` targets a cluster that provides the `module` command. It runs `module load gcc/11.2.0 cmake intelmkl`, defaults to `BUILD_TYPE=Release` and `SMR_BLAS_BACKEND=mkl`, and configures `build/<BUILD_TYPE>` with `-DCMAKE_TOOLCHAIN_FILE=cmake/hpc-toolchain.cmake`, which pins `gcc` and `g++` under `/soft/compiler/gcc/gcc-11.2.0/bin` and `MKL_DIR` to `/soft/compiler/intel/oneapi-2022.2/mkl/2022.1.0/lib/cmake/mkl`. The module names and paths belong to one site; adapt them to your cluster. Unlike the other two scripts it configures only when `-g` is given, so pass `-g` on the first run. CMake downloads `gcta_linalg` into `<build>/_deps` when `GCTA_LINALG_DIR` is unset in the environment; on a cluster whose glibc is older than the prebuilt archive's, build a local package and set `GCTA_LINALG_DIR`.

`scripts/hpc/package.sh` installs and builds an AppImage ([Install and packages](#install-and-packages)) from a build configured with `scripts/hpc/build.sh -g`. It bundles the oneMKL kernels from `MKL_LIBDIR`, which defaults to `$MKLROOT/lib/intel64` or, without `MKLROOT`, to `/soft/compiler/intel/oneapi-2022.2/mkl/2022.1.0/lib/intel64`.
