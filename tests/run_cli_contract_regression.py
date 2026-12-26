#!/usr/bin/env python3
"""End-to-end CLI compatibility contract regression for SMR.

Covers global no-op side effects, default versus explicit parser values, stable
optional-value bare/repeated branches, numeric range checks, format/LD mode
conflicts, parser-order effects, dual eQTL/multi-SNP route sources, key route
priority combinations, and lexer boundaries. Negative cases run on --smr only;
every positive scenario also runs on --reference (when supplied) and is compared
byte-for-byte on its produced artifact tree.
"""

import argparse
import json
import os
from pathlib import Path
import struct
import sys
import tempfile


SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from run_regression import (  # noqa: E402
    GENERATOR,
    read_besd,
    read_bld,
    read_table,
    run_command,
    validate_bld,
    validate_smr,
)


SEED = 20261222
INDIVIDUALS = 64

GLOBAL_NOOPS = (
    ("--efile", True, False),
    ("--esd-std", False, False),
    ("--probe-var", True, True),
    ("--smr-file", True, True),
    ("--extract-trait", True, True),
)

FMAT_FORMAT_FLAGS = (
    "--matrix-eqtl-format",
    "--fastqtl-nominal-format",
    "--fastqtl-permu-format",
    "--qtltools-nominal-format",
    "--qtltools-permu-format",
)


def snapshot_files(directory):
    directory = Path(directory)
    return {
        path.relative_to(directory).as_posix(): path.read_bytes()
        for path in sorted(directory.rglob("*"))
        if path.is_file()
    }


def normalized_lines(stdout):
    return {" ".join(line.split()) for line in stdout.splitlines()}


def assert_echo(stdout, expected_lines):
    lines = normalized_lines(stdout)
    for expected in expected_lines:
        normalized = " ".join(expected.split())
        if normalized not in lines:
            raise AssertionError(f"Missing option echo {expected!r} in stdout lines: {sorted(lines)}")


def assert_no_echo_prefix(stdout, prefix):
    normalized_prefix = " ".join(prefix.split())
    for line in normalized_lines(stdout):
        if line.startswith(normalized_prefix + " "):
            raise AssertionError(f"Unexpected option echo starting with {prefix!r}: {line!r}")


def assert_exact_echo_lines(stdout, prefix, expected):
    actual = [
        " ".join(line.split())
        for line in stdout.splitlines()
        if line.startswith(prefix + " ")
    ]
    normalized_expected = [" ".join(line.split()) for line in expected]
    if actual != normalized_expected:
        raise AssertionError(
            f"Echo lines for {prefix!r} differ: got {actual!r}, expected {normalized_expected!r}"
        )


def run_in_directory(binary, arguments, cwd, log_path, expected_returncode=0):
    cwd = Path(cwd).resolve()
    log_path = Path(log_path).resolve()
    previous = Path.cwd()
    try:
        os.chdir(cwd)
        return run_command(
            [str(binary), *[str(item) for item in arguments]],
            log_path,
            timeout=60,
            expected_returncode=expected_returncode,
        )
    finally:
        os.chdir(previous)


def check_smr_result(filename="result.smr"):
    def check(cwd):
        validate_smr(Path(cwd) / filename)

    return check


def check_query_besd_result(filename="result.txt"):
    def check(cwd):
        path = Path(cwd) / filename
        _, rows = read_table(path)
        if not rows:
            raise AssertionError(f"{path}: expected non-empty query results")

    return check


def check_query_bld_result(filename="result"):
    def check(cwd):
        path = Path(cwd) / filename
        _, rows = read_table(path)
        if not rows:
            raise AssertionError(f"{path}: expected non-empty BLD query results")

    return check


def check_besd_result(prefix_name="result"):
    def check(cwd):
        besd = read_besd(Path(cwd) / prefix_name)
        if besd["snp_count"] <= 0 or besd["probe_count"] <= 0:
            raise AssertionError(f"{cwd}/{prefix_name}: unexpected empty BESD dimensions")

    return check


def check_both_ld_modes(cwd):
    header, _, _ = read_bld(Path(cwd) / "result")
    if header[0] != 0:
        raise AssertionError(f"--r --r2 header mode flag changed: {header[0]} != 0 (r)")


def check_trans_smr_result(cwd):
    path = Path(cwd) / "result.smr"
    rows = validate_smr(path)
    if len(rows) != 1:
        raise AssertionError(f"{path}: expected one trans SMR row, got {len(rows)}")
    row = rows[0]
    if row["ProbeID"] != "PROBE4" or row["trans_chr"] != "2":
        raise AssertionError(f"{path}: unexpected trans row {row}")


def check_descriptive_trans_regions(expected_rows, expected_chrs):
    def check(cwd):
        path = Path(cwd) / "result.trans.summary.txt"
        _, rows = read_table(path)
        if len(rows) != expected_rows:
            raise AssertionError(f"{path}: expected {expected_rows} rows, got {len(rows)}")
        actual_chrs = [row["Trans_Chr"] for row in rows]
        if actual_chrs != expected_chrs:
            raise AssertionError(f"{path}: trans chromosomes {actual_chrs} != {expected_chrs}")

    return check


def check_table_nonempty(filename):
    def check(cwd):
        path = Path(cwd) / filename
        if not path.is_file() or path.stat().st_size == 0:
            raise AssertionError(f"{path}: missing or empty")
        _, rows = read_table(path)
        if not rows:
            raise AssertionError(f"{path}: expected rows")

    return check


def check_dual_plot_triple(cwd):
    cwd = Path(cwd)
    path = cwd / "plot" / "result.PROBE1.txt"
    if not path.is_file() or path.stat().st_size == 0:
        raise AssertionError(f"{path}: missing or empty plot output")
    lines = path.read_text(encoding="utf-8").splitlines()
    for section in ("$eprobe ", "$mprobe ", "$m2eprobe ", "$SNP ", "$GWAS ", "$eQTL ", "$mQTL ", "$Gene "):
        if not any(line.startswith(section) for line in lines):
            raise AssertionError(f"{path}: missing {section!r} section")
    if (cwd / "result.smr").exists():
        raise AssertionError(f"{cwd}: dual eqtl --plot unexpectedly took the e2e route")


def check_multi_v1_output(cwd):
    cwd = Path(cwd)
    for suffix in (".msmr", ".snps4msmr.list", ".prbregion4msmr.list"):
        path = Path(str(cwd / "result") + suffix)
        if not path.is_file():
            raise AssertionError(f"{path}: missing multi_v1 artifact")
    _, rows = read_table(cwd / "result.msmr")
    if not rows:
        raise AssertionError(f"{cwd / 'result.msmr'}: expected multi-SNP rows")
    for path in cwd.iterdir():
        if "_alpha_" in path.name or "_beta_" in path.name or "_gamma_" in path.name:
            raise AssertionError(f"{path}: multi_v2-style artifact appeared on multi_v1 route")


def check_multi_v2_output(cwd):
    cwd = Path(cwd)
    for chrom in range(1, 23):
        for suffix in (".msmr", ".snps4msmr.list", ".prbregion4msmr.list"):
            path = cwd / f"result_alpha_chr{chrom}{suffix}"
            if not path.is_file():
                raise AssertionError(f"{path}: missing multi_v2 artifact")
    _, rows = read_table(cwd / "result_alpha_chr1.msmr")
    if not rows:
        raise AssertionError(f"{cwd / 'result_alpha_chr1.msmr'}: expected multi-SNP rows")
    for path in cwd.iterdir():
        if "_beta_" in path.name or "_gamma_" in path.name:
            raise AssertionError(f"{path}: second list/index entry leaked into outputs")


class ContractSuite:
    def __init__(self, binary, reference, work_dir):
        self.binary = Path(binary).resolve()
        self.reference = Path(reference).resolve() if reference else None
        self.work_dir = Path(work_dir).resolve()
        self.work_dir.mkdir(parents=True, exist_ok=True)
        self.run_root = Path(tempfile.mkdtemp(prefix="cli_contract_", dir=self.work_dir))
        self.log_counter = 0
        self.covered_flags = set()
        self.negative_count = 0
        self.negative_names = []

    def new_directory(self, category, label):
        parent = self.run_root / category
        parent.mkdir(parents=True, exist_ok=True)
        safe_label = "".join(ch if ch.isalnum() or ch in "-_" else "_" for ch in label)
        return Path(tempfile.mkdtemp(prefix=safe_label + "_", dir=parent))

    def next_log(self, label):
        self.log_counter += 1
        safe_label = "".join(ch if ch.isalnum() or ch in "-_" else "_" for ch in label)
        return self.run_root / "logs" / f"{self.log_counter:04d}_{safe_label}.log"

    def run_smr(self, binary, arguments, cwd, label, expected_returncode=0):
        return run_in_directory(
            binary,
            arguments,
            cwd,
            self.next_log(label),
            expected_returncode=expected_returncode,
        )

    def build_fixtures(self):
        input_dir = self.run_root / "input"
        input_dir.mkdir(parents=True, exist_ok=True)
        run_command(
            [
                sys.executable,
                GENERATOR,
                "--output-dir",
                input_dir,
                "--seed",
                str(SEED),
                "--individuals",
                str(INDIVIDUALS),
            ],
            self.next_log("generate_synthetic"),
        )
        manifest = json.loads((input_dir / "manifest.json").read_text(encoding="utf-8"))

        fixture_dir = self.new_directory("fixtures", "prepared")
        sparse_prefix = fixture_dir / "eqtl_sparse"
        dense_prefix = fixture_dir / "eqtl_dense"
        self.run_smr(
            self.binary,
            ["--qfile", input_dir / "eqtl.qfile", "--make-besd", "--out", sparse_prefix.name],
            fixture_dir,
            "fixture_sparse_besd",
        )
        self.run_smr(
            self.binary,
            ["--qfile", input_dir / "eqtl.qfile", "--make-besd-dense", "--out", dense_prefix.name],
            fixture_dir,
            "fixture_dense_besd",
        )
        for name, mode_flag, squared in (("bld_r", "--r", False), ("bld_r2", "--r2", True)):
            self.run_smr(
                self.binary,
                [
                    "--bfile",
                    input_dir / "reference",
                    "--make-bld",
                    mode_flag,
                    "--ld-wind",
                    "100",
                    "--out",
                    name,
                ],
                fixture_dir,
                f"fixture_{name}",
            )
            validate_bld(fixture_dir / name, manifest, squared=squared)

        for prefix in (sparse_prefix, dense_prefix):
            besd = read_besd(prefix)
            if besd["snp_count"] <= 0 or besd["probe_count"] <= 0:
                raise AssertionError(f"Prepared fixture BESD is empty: {prefix}")

        gene_anno = fixture_dir / "genes.txt"
        gene_anno.write_text(
            "".join(
                f"{probe['chr']} {probe['bp'] - 1000} {probe['bp'] + 1000} "
                f"{probe['gene']} {probe['orientation']}\n"
                for probe in manifest["probe"]
            ),
            encoding="utf-8",
        )
        multi_list_a = fixture_dir / "multi_a.list"
        multi_list_a.write_text(
            f"alpha {dense_prefix} FALSE\nbeta {sparse_prefix} FALSE\n", encoding="utf-8"
        )
        multi_list_b = fixture_dir / "multi_b.list"
        multi_list_b.write_text(f"gamma {dense_prefix} FALSE\n", encoding="utf-8")

        trans_input_dir = self.run_root / "input_trans"
        run_command(
            [
                sys.executable,
                GENERATOR,
                "--output-dir",
                trans_input_dir,
                "--seed",
                str(SEED),
                "--individuals",
                str(INDIVIDUALS),
                "--include-trans",
            ],
            self.next_log("generate_synthetic_trans"),
        )
        trans_fixture_dir = self.new_directory("fixtures", "prepared_trans")
        trans_sparse = trans_fixture_dir / "eqtl_sparse"
        self.run_smr(
            self.binary,
            ["--qfile", trans_input_dir / "eqtl.qfile", "--make-besd", "--out", trans_sparse.name],
            trans_fixture_dir,
            "fixture_trans_sparse",
        )
        trans_besd = read_besd(trans_sparse)
        if trans_besd["snp_count"] <= 0 or trans_besd["probe_count"] <= 0:
            raise AssertionError(f"Prepared trans fixture BESD is empty: {trans_sparse}")

        return {
            "input_dir": input_dir,
            "manifest": manifest,
            "bfile": input_dir / "reference",
            "gwas": input_dir / "gwas.ma",
            "qfile": input_dir / "eqtl.qfile",
            "flist": input_dir / "my.flist",
            "sparse": sparse_prefix,
            "dense": dense_prefix,
            "bld_r": fixture_dir / "bld_r",
            "bld_r2": fixture_dir / "bld_r2",
            "gene_anno": gene_anno,
            "multi_list_a": multi_list_a,
            "multi_list_b": multi_list_b,
            "trans_bfile": trans_input_dir / "reference",
            "trans_gwas": trans_input_dir / "gwas.ma",
            "trans_sparse": trans_sparse,
        }

    def run_positive_spec(self, binary, spec, category):
        cwd = self.new_directory(category, spec["name"])
        result = self.run_smr(binary, spec["args"], cwd, f"{category}_{spec['name']}")
        artifacts = snapshot_files(cwd)
        if not artifacts:
            raise AssertionError(f"{category}/{spec['name']}: command produced no artifacts")
        if spec.get("check"):
            spec["check"](cwd)
        if spec.get("stdout_check"):
            spec["stdout_check"](result.stdout)
        if spec.get("stderr_empty") and result.stderr:
            raise AssertionError(
                f"{category}/{spec['name']}: expected empty stderr, got {result.stderr!r}"
            )
        assert_echo(result.stdout, spec.get("echo", ()))
        for prefix in spec.get("no_echo_prefix", ()):
            assert_no_echo_prefix(result.stdout, prefix)
        return artifacts

    @staticmethod
    def compare_artifact_sets(left, right, label):
        if set(left) != set(right):
            raise AssertionError(
                f"{label}: artifact paths differ: {sorted(set(left) ^ set(right))}"
            )
        for name in sorted(left):
            if left[name] != right[name]:
                raise AssertionError(
                    f"{label}: artifact {name} differs ({len(left[name])} vs {len(right[name])} bytes)"
                )

    def run_positive_suite(self, fixtures):
        input_dir = fixtures["input_dir"]
        manifest = fixtures["manifest"]
        bfile = str(fixtures["bfile"])
        gwas = str(fixtures["gwas"])
        sparse = str(fixtures["sparse"])
        dense = str(fixtures["dense"])
        flist = str(fixtures["flist"])
        bld_r = str(fixtures["bld_r"])
        gene_anno = str(fixtures["gene_anno"])
        multi_list_a = str(fixtures["multi_list_a"])
        multi_list_b = str(fixtures["multi_list_b"])
        trans_bfile = str(fixtures["trans_bfile"])
        trans_gwas = str(fixtures["trans_gwas"])
        trans_sparse = str(fixtures["trans_sparse"])
        first_snp = manifest["snp"][0]["id"]
        first_probe = manifest["probe"][0]["probe_id"]

        shared = fixtures["input_dir"].parent / "noop_inputs"
        shared.mkdir(parents=True, exist_ok=True)
        vp_file = shared / "probe_var.txt"
        smr_file = shared / "previous.smr"
        trait_file = shared / "traits.list"
        vp_file.write_text("synthetic probe variance placeholder\n", encoding="utf-8")
        smr_file.write_text("probeID\tb_SMR\n", encoding="utf-8")
        trait_file.write_text("PROBE1\n", encoding="utf-8")
        efile_missing = str(shared / "efile_intentionally_absent")
        noop_values = {
            "--efile": (efile_missing, False),
            "--esd-std": (None, False),
            "--probe-var": (str(vp_file), False),
            "--smr-file": (str(smr_file), False),
            "--extract-trait": (str(trait_file), False),
        }

        specs = []

        def add(
            name,
            args,
            flags=(),
            check=None,
            echo=(),
            no_echo_prefix=(),
            stdout_check=None,
            stderr_empty=False,
        ):
            specs.append(
                {
                    "name": name,
                    "args": [str(item) for item in args],
                    "flags": set(flags),
                    "check": check,
                    "stdout_check": stdout_check,
                    "echo": echo,
                    "no_echo_prefix": no_echo_prefix,
                    "stderr_empty": stderr_empty,
                }
            )

        smr_core = [
            "--bfile",
            bfile,
            "--gwas-summary",
            gwas,
            "--beqtl-summary",
            sparse,
            "--smr",
        ]
        smr_base = [*smr_core, "--out", "result"]
        query_core = ["--beqtl-summary", dense, "--query", "5e-8"]
        query_base = [*query_core, "--out", "result"]

        add("smr_default", smr_base, flags=("--smr", "--out"), check=check_smr_result(), echo=("--smr", "--out result"))
        add(
            "smr_without_action_flag",
            ["--bfile", bfile, "--gwas-summary", gwas, "--beqtl-summary", sparse, "--out", "result"],
            flags=("--out",),
            check=check_smr_result(),
        )
        explicit_defaults = [
            "--thread-num", "1",
            "--peqtl-smr", "5e-8",
            "--peqtl-heidi", "1.5654e-3",
            "--ld-upper-limit", "0.9",
            "--ld-lower-limit", "0.05",
            "--maf", "0",
            "--heidi-mtd", "1",
            "--heidi-skip-thresh", "1",
            "--max_num_ld", "500",
            "--psmr", "1",
            "--phet", "0",
            "--diff-freq", "0.2",
            "--diff-freq-prop", "0.05",
        ]
        add(
            "smr_explicit_defaults",
            [*smr_core, *explicit_defaults, "--out", "result"],
            flags=(
                "--thread-num", "--peqtl-smr", "--peqtl-heidi", "--ld-upper-limit",
                "--ld-lower-limit", "--maf", "--heidi-mtd", "--heidi-skip-thresh",
                "--max_num_ld", "--psmr", "--phet", "--diff-freq", "--diff-freq-prop",
            ),
            check=check_smr_result(),
            echo=("--thread-num 1", "--heidi-mtd 1", "--max_num_ld 500"),
        )
        add(
            "smr_max_num_ld_10000",
            [*smr_core, "--max_num_ld", "10000", "--out", "result"],
            flags=("--max_num_ld",),
            check=check_smr_result(),
            echo=("--max_num_ld 10000",),
        )
        add(
            "smr_heidi_mtd0",
            [*smr_core, "--heidi-mtd", "0", "--out", "result"],
            flags=("--heidi-mtd",),
            check=check_smr_result(),
            echo=("--heidi-mtd 0",),
        )
        add(
            "smr_trans_wind_zero_accepted",
            [*smr_core, "--trans-wind", "0", "--out", "result"],
            flags=("--trans-wind",),
            check=check_smr_result(),
            echo=("--trans-wind 0 Kb",),
        )

        smr_noop_specs = (
            ("noop_smr_efile", "--efile"),
            ("noop_smr_esd_std", "--esd-std"),
            ("noop_smr_probe_var", "--probe-var"),
            ("noop_smr_smr_file", "--smr-file"),
            ("noop_smr_extract_trait", "--extract-trait"),
        )
        for scenario_name, flag in smr_noop_specs:
            value = noop_values[flag][0]
            tokens = [flag] if value is None else [flag, value]
            expected_echo = flag if value is None else f"{flag} {value}"
            add(
                scenario_name,
                [*smr_core, *tokens, "--out", "result"],
                flags=(flag,),
                check=check_smr_result(),
                echo=(expected_echo, "--out result"),
            )

        add("query_besd_default", query_base, flags=("--query", "--out"), check=check_query_besd_result())
        query_noop_specs = (
            ("noop_query_efile", "--efile"),
            ("noop_query_esd_std", "--esd-std"),
            ("noop_query_probe_var", "--probe-var"),
            ("noop_query_smr_file", "--smr-file"),
            ("noop_query_extract_trait", "--extract-trait"),
        )
        for scenario_name, flag in query_noop_specs:
            value = noop_values[flag][0]
            tokens = [flag] if value is None else [flag, value]
            expected_echo = flag if value is None else f"{flag} {value}"
            add(
                scenario_name,
                [*query_core, *tokens, "--out", "result"],
                flags=(flag,),
                check=check_query_besd_result(),
                echo=(expected_echo, "--out result"),
            )

        add(
            "query_besd_value_1",
            ["--beqtl-summary", dense, "--query", "1", "--out", "result"],
            flags=("--query",),
            check=check_query_besd_result(),
        )
        add(
            "query_besd_bare_before_flag",
            ["--beqtl-summary", dense, "--query", "--out", "result"],
            flags=("--query",),
            check=check_query_besd_result(),
            echo=("--query 5.00e-08", "--out result"),
        )
        add(
            "query_besd_bare_at_end",
            ["--beqtl-summary", dense, "--out", "result", "--query"],
            flags=("--query", "--out"),
            check=check_query_besd_result(),
            echo=("--query 5.00e-08",),
        )
        add(
            "query_bld_bare",
            ["--bld", bld_r, "--query", "--out", "result"],
            flags=("--query",),
            check=check_query_bld_result(),
            echo=("--query",),
            no_echo_prefix=("--query ",),
        )
        add(
            "query_bld_explicit_value",
            ["--bld", bld_r, "--query", "0.25", "--out", "result"],
            flags=("--query",),
            check=check_query_bld_result(),
            echo=("--query",),
            no_echo_prefix=("--query ",),
        )
        add(
            "query_snp_wind_bare",
            ["--beqtl-summary", dense, "--query", "1", "--snp", first_snp, "--snp-wind", "--out", "result"],
            flags=("--snp-wind",),
            check=check_query_besd_result(),
            echo=("--snp-wind 50 Kb", "--out result"),
        )
        add(
            "query_snp_wind_explicit50",
            ["--beqtl-summary", dense, "--query", "1", "--snp", first_snp, "--snp-wind", "50", "--out", "result"],
            flags=("--snp-wind",),
            check=check_query_besd_result(),
            echo=("--snp-wind 50 Kb",),
        )
        add(
            "query_probe_wind_bare",
            [
                "--beqtl-summary", dense, "--query", "1", "--probe", first_probe,
                "--probe-wind", "--out", "result",
            ],
            flags=("--probe-wind",),
            check=check_query_besd_result(),
            echo=("--probe-wind 1000 Kb", "--out result"),
        )
        add(
            "query_probe_wind_explicit1000",
            [
                "--beqtl-summary", dense, "--query", "1", "--probe", first_probe,
                "--probe-wind", "1000", "--out", "result",
            ],
            flags=("--probe-wind",),
            check=check_query_besd_result(),
            echo=("--probe-wind 1000 Kb",),
        )
        add("query_default_out", ["--beqtl-summary", dense, "--query", "1"], flags=("--out",), check=check_query_besd_result("smr.txt"))
        add(
            "query_bare_out_at_end",
            ["--beqtl-summary", dense, "--query", "1", "--out"],
            flags=("--out",),
            check=check_query_besd_result("smr.txt"),
        )
        add(
            "query_bare_out_before_flag",
            ["--beqtl-summary", dense, "--query", "1", "--out", "--thread-num", "2"],
            flags=("--out",),
            check=check_query_besd_result("smr.txt"),
            echo=("--thread-num 2",),
            no_echo_prefix=("--out",),
        )
        add(
            "query_before_bld_explicit_value",
            ["--query", "0.25", "--bld", bld_r, "--out", "result"],
            flags=("--query", "--bld"),
            check=check_query_bld_result(),
            echo=(f"--bld {bld_r}", "--out result"),
            stdout_check=lambda stdout: assert_exact_echo_lines(
                stdout, "--query", ["--query 2.50e-01"]
            ),
            stderr_empty=True,
        )
        add(
            "query_before_bld_bare",
            ["--query", "--bld", bld_r, "--out", "result"],
            flags=("--query", "--bld"),
            check=check_query_bld_result(),
            echo=(f"--bld {bld_r}", "--out result"),
            stdout_check=lambda stdout: assert_exact_echo_lines(
                stdout, "--query", ["--query 5.00e-08"]
            ),
            stderr_empty=True,
        )
        add(
            "out_repeat_last_wins",
            ["--beqtl-summary", dense, "--query", "1", "--out", "first", "--out", "result"],
            flags=("--out",),
            check=check_query_besd_result(),
            echo=("--out first", "--out result"),
            stdout_check=lambda stdout: assert_exact_echo_lines(
                stdout, "--out", ["--out first", "--out result"]
            ),
            stderr_empty=True,
        )
        add(
            "out_bare_resets_previous",
            [
                "--beqtl-summary", dense, "--query", "1", "--out", "first",
                "--out", "--thread-num", "2",
            ],
            flags=("--out",),
            check=check_query_besd_result("smr.txt"),
            echo=("--out first", "--thread-num 2"),
            stdout_check=lambda stdout: assert_exact_echo_lines(
                stdout, "--out", ["--out first"]
            ),
            stderr_empty=True,
        )
        add(
            "query_repeat_bare_resets",
            ["--beqtl-summary", dense, "--query", "1", "--query", "--out", "result"],
            flags=("--query",),
            check=check_query_besd_result(),
            echo=("--out result",),
            stdout_check=lambda stdout: assert_exact_echo_lines(
                stdout, "--query", ["--query 1.00e+00", "--query 5.00e-08"]
            ),
            stderr_empty=True,
        )

        bld_r_100 = ["--bfile", bfile, "--make-bld", "--r", "--ld-wind", "100", "--out", "result"]
        add("make_bld_r_default_wind", ["--bfile", bfile, "--make-bld", "--r", "--out", "result"], flags=("--make-bld", "--r"), check=lambda cwd: validate_bld(Path(cwd) / "result", manifest, squared=False))
        add("make_bld_r_explicit_wind", ["--bfile", bfile, "--make-bld", "--r", "--ld-wind", "4000", "--out", "result"], flags=("--make-bld", "--r", "--ld-wind"), check=lambda cwd: validate_bld(Path(cwd) / "result", manifest, squared=False))
        add("make_bld_r_100", bld_r_100, flags=("--make-bld", "--r", "--ld-wind"), check=lambda cwd: validate_bld(Path(cwd) / "result", manifest, squared=False))
        add("make_bld_r2", ["--bfile", bfile, "--make-bld", "--r2", "--ld-wind", "100", "--out", "result"], flags=("--make-bld", "--r2", "--ld-wind"), check=lambda cwd: validate_bld(Path(cwd) / "result", manifest, squared=True))
        add("make_bld_both_r_r2", ["--bfile", bfile, "--make-bld", "--r", "--r2", "--ld-wind", "100", "--out", "result"], flags=("--make-bld", "--r", "--r2"), check=check_both_ld_modes)

        def check_single_flist_echo(stdout):
            # A bare --eqtl-flist rewinds without echoing; only the explicit one echoes.
            lines = [line for line in stdout.splitlines() if line.startswith("--eqtl-flist ")]
            if lines != [f"--eqtl-flist {flist}"]:
                raise AssertionError(f"Unexpected --eqtl-flist echo lines: {lines}")

        add("make_besd_flist_explicit", ["--eqtl-flist", flist, "--make-besd", "--out", "result"], flags=("--eqtl-flist", "--make-besd"), check=check_besd_result(), stdout_check=check_single_flist_echo)
        add(
            "make_besd_flist_bare_then_explicit",
            ["--make-besd", "--eqtl-flist", "--eqtl-flist", flist, "--out", "result"],
            flags=("--eqtl-flist", "--make-besd"),
            check=check_besd_result(),
            echo=(f"--eqtl-flist {flist}", "--out result"),
            stdout_check=check_single_flist_echo,
        )
        add(
            "make_besd_smr_format_with_flist",
            ["--smr-format", "--eqtl-flist", flist, "--make-besd", "--out", "result"],
            flags=("--smr-format", "--eqtl-flist", "--make-besd"),
            check=check_besd_result(),
        )
        missing_earlier_flist = str(input_dir / "missing_earlier_flist.txt")
        add(
            "eqtl_flist_duplicate_last_wins",
            [
                "--make-besd", "--eqtl-flist", missing_earlier_flist,
                "--eqtl-flist", flist, "--out", "result",
            ],
            flags=("--eqtl-flist", "--make-besd"),
            check=check_besd_result(),
            echo=(
                f"--eqtl-flist {missing_earlier_flist}",
                f"--eqtl-flist {flist}",
                "--out result",
            ),
            stdout_check=lambda stdout: assert_exact_echo_lines(
                stdout,
                "--eqtl-flist",
                [f"--eqtl-flist {missing_earlier_flist}", f"--eqtl-flist {flist}"],
            ),
            stderr_empty=True,
        )

        desc_trans_tail = ["--descriptive-trans", "--peqtl-trans", "1"]
        add(
            "descriptive_trans_default_cis",
            ["--beqtl-summary", dense, *desc_trans_tail, "--out", "result"],
            flags=("--descriptive-trans", "--peqtl-trans"),
            check=check_descriptive_trans_regions(4, ["4"] * 4),
            echo=("--descriptive-trans", "--peqtl-trans 1.00e+00", "--out result"),
            stderr_empty=True,
        )
        add(
            "descriptive_trans_smr_wind_before",
            [
                "--beqtl-summary", dense, "--smr-wind", "12",
                *desc_trans_tail, "--out", "result",
            ],
            flags=("--descriptive-trans", "--peqtl-trans", "--smr-wind"),
            check=check_descriptive_trans_regions(4, ["4"] * 4),
            echo=("--descriptive-trans", "--smr-wind 12 Kb", "--out result"),
            stderr_empty=True,
        )
        add(
            "descriptive_trans_smr_wind_after",
            [
                "--beqtl-summary", dense, *desc_trans_tail,
                "--smr-wind", "12", "--out", "result",
            ],
            flags=("--descriptive-trans", "--peqtl-trans", "--smr-wind"),
            check=check_descriptive_trans_regions(8, ["1", "4"] * 4),
            echo=("--descriptive-trans", "--smr-wind 12 Kb", "--out result"),
            stderr_empty=True,
        )

        def check_trans_diag(window_kb):
            expected = (
                "Trans-eQTLs would be selected aside 5000 Kb from the target probe. "
                f"{window_kb} Kb will be opened around the top trans-SNP as the trans-region."
            )

            def check(stdout):
                if expected not in stdout:
                    raise AssertionError(f"Missing trans window diagnostic {expected!r}")

            return check

        add(
            "trans_smr_wind_before_trans",
            ["--bfile", trans_bfile, "--gwas-summary", trans_gwas,
             "--beqtl-summary", trans_sparse, "--smr", "--smr-wind", "12",
             "--trans", "--out", "result"],
            flags=("--smr", "--trans", "--smr-wind"),
            check=check_trans_smr_result,
            echo=("--smr", "--trans", "--smr-wind 12 Kb", "--out result"),
            stdout_check=check_trans_diag(1000),
            stderr_empty=True,
        )
        add(
            "trans_smr_wind_after_trans",
            ["--bfile", trans_bfile, "--gwas-summary", trans_gwas,
             "--beqtl-summary", trans_sparse, "--smr", "--trans",
             "--smr-wind", "12", "--out", "result"],
            flags=("--smr", "--trans", "--smr-wind"),
            check=check_trans_smr_result,
            echo=("--smr", "--trans", "--smr-wind 12 Kb", "--out result"),
            stdout_check=check_trans_diag(12),
            stderr_empty=True,
        )

        add(
            "multi_v1_from_beqtl_summary",
            ["--smr-multi", "--gwas-summary", gwas, "--beqtl-summary", dense,
             "--bfile", bfile, "--out", "result"],
            flags=("--smr-multi", "--beqtl-summary"),
            check=check_multi_v1_output,
            echo=("--smr-multi", "--out result"),
            stderr_empty=True,
        )
        add(
            "multi_v1_beqtl_summary_redirects_multi_v2",
            [
                "--smr-multi", "--gwas-summary", gwas, "--beqtl-summary", dense,
                "--beqtl-list", multi_list_a, "--beqtl-list-index", "1",
                "--bfile", bfile, "--out", "result",
            ],
            flags=("--smr-multi", "--beqtl-summary", "--beqtl-list", "--beqtl-list-index"),
            check=check_multi_v1_output,
            echo=("--smr-multi", "--out result"),
            stdout_check=lambda stdout: assert_exact_echo_lines(
                stdout, "--beqtl-list", [f"--beqtl-list {multi_list_a}"]
            ),
            stderr_empty=True,
        )
        add(
            "multi_v2_from_beqtl_list",
            [
                "--smr-multi", "--gwas-summary", gwas, "--bfile", bfile,
                "--beqtl-list", multi_list_a, "--beqtl-list-index", "1",
                "--out", "result",
            ],
            flags=("--smr-multi", "--beqtl-list", "--beqtl-list-index"),
            check=check_multi_v2_output,
            echo=("--smr-multi", "--out result"),
            stderr_empty=True,
        )
        def check_duplicate_list_and_zero_index_echo(stdout):
            assert_exact_echo_lines(stdout, "--beqtl-list", [f"--beqtl-list {multi_list_a}"])
            assert_exact_echo_lines(
                stdout,
                "--beqtl-list-index",
                ["--beqtl-list-index 0", "--beqtl-list-index 1"],
            )

        add(
            "multi_v2_duplicate_beqtl_list_zero_index_overwrite",
            [
                "--smr-multi", "--gwas-summary", gwas, "--bfile", bfile,
                "--beqtl-list", multi_list_a, "--beqtl-list", multi_list_b,
                "--beqtl-list-index", "0", "--beqtl-list-index", "1",
                "--out", "result",
            ],
            flags=("--smr-multi", "--beqtl-list", "--beqtl-list-index"),
            check=check_multi_v2_output,
            echo=("--smr-multi", "--out result"),
            stdout_check=check_duplicate_list_and_zero_index_echo,
            stderr_empty=True,
        )
        add(
            "multi_v2_duplicate_index_first_nonzero_wins",
            [
                "--smr-multi", "--gwas-summary", gwas, "--bfile", bfile,
                "--beqtl-list", multi_list_a, "--beqtl-list-index", "1",
                "--beqtl-list-index", "2", "--out", "result",
            ],
            flags=("--smr-multi", "--beqtl-list", "--beqtl-list-index"),
            check=check_multi_v2_output,
            echo=("--smr-multi", "--out result"),
            stdout_check=lambda stdout: assert_exact_echo_lines(
                stdout, "--beqtl-list-index", ["--beqtl-list-index 1"]
            ),
            stderr_empty=True,
        )

        add(
            "dual_beqtl_summary_plot_triple",
            [
                "--bfile", bfile, "--gwas-summary", gwas,
                "--beqtl-summary", dense, "--beqtl-summary", sparse,
                "--plot", "--probe", first_probe, "--probe-wind", "200",
                "--gene-list", gene_anno, "--ld-lower-limit", "0",
                "--ld-upper-limit", "1", "--out", "result",
            ],
            flags=("--plot", "--beqtl-summary", "--probe", "--probe-wind", "--gene-list"),
            check=check_dual_plot_triple,
            echo=(f"--beqtl-summary {dense}", f"--beqtl-summary {sparse}", "--plot", "--out result"),
            stderr_empty=True,
        )
        add(
            "pos_nonflag_tokens_ignored",
            [
                "positional_before", "--beqtl-summary", dense, "-single_dash",
                "positional_between", "--query", "1", "--out", "result",
                "positional_after",
            ],
            flags=("--query",),
            check=check_query_besd_result(),
            echo=("--query 1.00e+00", "--out result"),
            stderr_empty=True,
        )

        def check_query_priority(cwd):
            check_query_besd_result()(cwd)
            if (Path(cwd) / "result.cis.summary.txt").exists():
                raise AssertionError("query route priority lost to --descriptive-cis")

        def check_cis_priority(cwd):
            check_table_nonempty("result.cis.summary.txt")(cwd)
            if (Path(cwd) / "result.trans.summary.txt").exists():
                raise AssertionError("count_cis route priority lost to --descriptive-trans")

        def check_recode_priority(cwd):
            check_table_nonempty("result.raw")(cwd)
            if (Path(cwd) / "result.smr").exists():
                raise AssertionError("recode route priority lost to --smr")

        def check_bld_priority(cwd):
            validate_bld(Path(cwd) / "result", manifest, squared=False)
            if (Path(cwd) / "plot").exists() or (Path(cwd) / "result.besd").exists():
                raise AssertionError("make_bld route priority lost to --plot")

        add(
            "priority_query_over_descriptive_cis",
            ["--beqtl-summary", dense, "--query", "1", "--descriptive-cis", "--out", "result"],
            flags=("--query", "--descriptive-cis"),
            check=check_query_priority,
            echo=("--query 1.00e+00", "--descriptive-cis", "--out result"),
            stderr_empty=True,
        )
        add(
            "priority_descriptive_cis_over_descriptive_trans",
            ["--beqtl-summary", dense, "--descriptive-cis", "--descriptive-trans", "--out", "result"],
            flags=("--descriptive-cis", "--descriptive-trans"),
            check=check_cis_priority,
            echo=("--descriptive-cis", "--descriptive-trans", "--out result"),
            stderr_empty=True,
        )
        add(
            "priority_recode_over_smr",
            ["--beqtl-summary", dense, "--recode", "--smr", "--out", "result"],
            flags=("--recode", "--smr"),
            check=check_recode_priority,
            echo=("--recode", "--smr", "--out result"),
            stderr_empty=True,
        )
        add(
            "priority_make_bld_over_plot",
            [
                "--bfile", bfile, "--gwas-summary", gwas, "--beqtl-summary", sparse,
                "--make-bld", "--r", "--ld-wind", "100", "--plot", "--out", "result",
            ],
            flags=("--make-bld", "--r", "--plot"),
            check=check_bld_priority,
            echo=("--make-bld", "--plot", "--out result"),
            stderr_empty=True,
        )

        equivalence_groups = [
            ("smr action default", ["smr_default", "smr_without_action_flag"]),
            ("smr explicit defaults", ["smr_default", "smr_explicit_defaults", "smr_max_num_ld_10000"]),
            ("smr trans-wind 0 ignored", ["smr_default", "smr_trans_wind_zero_accepted"]),
            ("noop on SMR route", ["smr_default"] + [name for name, _ in smr_noop_specs]),
            ("noop on query route", ["query_besd_default"] + [name for name, _ in query_noop_specs]),
            ("bare query default plookup", ["query_besd_default", "query_besd_bare_before_flag", "query_besd_bare_at_end"]),
            ("bare query on BLD ignores plookup", ["query_bld_bare", "query_bld_explicit_value"]),
            ("bare snp-wind default 50", ["query_snp_wind_bare", "query_snp_wind_explicit50"]),
            ("bare probe-wind default 1000", ["query_probe_wind_bare", "query_probe_wind_explicit1000"]),
            ("bare out default prefix", ["query_default_out", "query_bare_out_at_end", "query_bare_out_before_flag"]),
            ("BLD default ld-wind 4000", ["make_bld_r_default_wind", "make_bld_r_explicit_wind"]),
            ("bare eqtl-flist then explicit value", ["make_besd_flist_explicit", "make_besd_flist_bare_then_explicit"]),
            ("smr-format default text format", ["make_besd_flist_explicit", "make_besd_smr_format_with_flist"]),
            ("query before bld changes only echo", ["query_bld_bare", "query_before_bld_bare", "query_before_bld_explicit_value"]),
            ("out repeat last wins", ["query_besd_value_1", "out_repeat_last_wins"]),
            ("out bare reset uses default", ["query_default_out", "out_bare_resets_previous"]),
            ("query bare reset uses default threshold", ["query_besd_default", "query_repeat_bare_resets"]),
            ("eqtl-flist duplicate last wins", ["make_besd_flist_explicit", "eqtl_flist_duplicate_last_wins"]),
            ("descriptive-trans default cis 5000", ["descriptive_trans_default_cis", "descriptive_trans_smr_wind_before"]),
            ("multi_v1 redirects from v2", ["multi_v1_from_beqtl_summary", "multi_v1_beqtl_summary_redirects_multi_v2"]),
            ("multi_v2 duplicate first-wins", ["multi_v2_from_beqtl_list", "multi_v2_duplicate_beqtl_list_zero_index_overwrite", "multi_v2_duplicate_index_first_nonzero_wins"]),
            ("query route priority", ["query_besd_value_1", "priority_query_over_descriptive_cis"]),
        ]

        names = [spec["name"] for spec in specs]
        if len(names) != len(set(names)):
            raise AssertionError("Duplicate positive scenario names")
        for spec in specs:
            self.covered_flags.update(spec["flags"])

        candidate = {}
        for spec in specs:
            candidate[spec["name"]] = self.run_positive_spec(self.binary, spec, "candidate")

        def check_groups(results, label):
            for group_name, members in equivalence_groups:
                baseline = results[members[0]]
                for member in members[1:]:
                    self.compare_artifact_sets(baseline, results[member], f"{label} {group_name}: {member}")

        check_groups(candidate, "candidate equivalence")

        for left, right, artifact, label in (
            (
                "descriptive_trans_default_cis",
                "descriptive_trans_smr_wind_after",
                "result.trans.summary.txt",
                "descriptive-trans/smr-wind order must affect the summary",
            ),
            (
                "trans_smr_wind_before_trans",
                "trans_smr_wind_after_trans",
                "result.smr",
                "trans/smr-wind order must affect the trans SMR output",
            ),
        ):
            if candidate[left][artifact] == candidate[right][artifact]:
                raise AssertionError(f"{label}: {left} and {right} produced identical {artifact}")

        # Both --r and --r2 set ldr2 (values squared) while header flag checks ldr first.
        both_bld = candidate["make_bld_both_r_r2"]["result.bld"]
        r2_bld = candidate["make_bld_r2"]["result.bld"]
        if struct.unpack_from("=i", both_bld, 0)[0] != 0 or both_bld[4:] != r2_bld[4:]:
            raise AssertionError("--r --r2 no longer writes r-mode header with r2 payload")

        reference_artifacts_checked = 0
        if self.reference is not None:
            reference = {}
            for spec in specs:
                reference[spec["name"]] = self.run_positive_spec(self.reference, spec, "reference")
                self.compare_artifact_sets(
                    candidate[spec["name"]], reference[spec["name"]],
                    f"candidate vs reference {spec['name']}",
                )
                reference_artifacts_checked += 1
            check_groups(reference, "reference equivalence")

        return len(specs), reference_artifacts_checked, len(equivalence_groups)

    def run_negative(
        self,
        name,
        args,
        diagnostic,
        flags=(),
        echo=(),
        absent=(),
        stdout_has=(),
        stderr_has=(),
        stdout_lacks=(),
        stderr_empty=False,
    ):
        cwd = self.new_directory("negative", name)
        result = self.run_smr(self.binary, args, cwd, f"negative_{name}", expected_returncode=1)
        combined = result.stdout + "\n" + result.stderr
        if diagnostic not in combined:
            raise AssertionError(
                f"{name}: missing diagnostic {diagnostic!r} (exit {result.returncode})\n"
                f"stdout tail: {result.stdout[-1500:]}\nstderr tail: {result.stderr[-1500:]}"
            )
        for forbidden in absent:
            if forbidden in combined:
                raise AssertionError(f"{name}: unexpected diagnostic {forbidden!r} in output")
        for expected in stdout_has:
            if expected not in result.stdout:
                raise AssertionError(f"{name}: missing stdout text {expected!r}")
        for expected in stderr_has:
            if expected not in result.stderr:
                raise AssertionError(f"{name}: missing stderr text {expected!r}")
        for forbidden in stdout_lacks:
            if forbidden in result.stdout:
                raise AssertionError(f"{name}: unexpected stdout text {forbidden!r}")
        if stderr_empty and result.stderr:
            raise AssertionError(f"{name}: expected empty stderr, got {result.stderr!r}")
        assert_echo(result.stdout, echo)
        files = snapshot_files(cwd)
        if files:
            raise AssertionError(f"{name}: negative case unexpectedly left artifacts: {sorted(files)}")
        self.covered_flags.update(flags)
        self.negative_count += 1
        self.negative_names.append(name)

    def run_negative_suite(self, fixtures):
        input_dir = fixtures["input_dir"]
        bfile = str(fixtures["bfile"])
        dense = str(fixtures["dense"])
        flist = str(fixtures["flist"])
        missing_file = input_dir / "definitely_missing_noop_input.txt"
        if missing_file.exists():
            raise AssertionError(f"Negative-test path unexpectedly exists: {missing_file}")

        # Scenario names are kept as string literals so CTest/ledger references name
        # the exact scenario executed by each negative invocation.
        unit_interval_overrides = {
            "--pmecs": "Error: --pmecs should be between 0 to 1.",
        }
        unit_interval_flags = (
            "--extract-snp-p",
            "--exclude-snp-p",
            "--peqtl-smr",
            "--peqtl-heidi",
            "--ld-upper-limit",
            "--ld-multi-snp",
            "--peqtl-trans",
            "--peqtl-cis",
            "--peqtl-other",
            "--query",
            "--heidi-skip-thresh",
            "--pmecs",
            "--psmr",
            "--phet",
            "--p-technical",
            "--ld-lower-limit",
            "--diff-freq",
            "--diff-freq-prop",
        )
        unit_names = (
            "range_extract_snp_p_below", "range_extract_snp_p_above",
            "range_exclude_snp_p_below", "range_exclude_snp_p_above",
            "range_peqtl_smr_below", "range_peqtl_smr_above",
            "range_peqtl_heidi_below", "range_peqtl_heidi_above",
            "range_ld_upper_limit_below", "range_ld_upper_limit_above",
            "range_ld_multi_snp_below", "range_ld_multi_snp_above",
            "range_peqtl_trans_below", "range_peqtl_trans_above",
            "range_peqtl_cis_below", "range_peqtl_cis_above",
            "range_peqtl_other_below", "range_peqtl_other_above",
            "range_query_below", "range_query_above",
            "range_heidi_skip_thresh_below", "range_heidi_skip_thresh_above",
            "range_pmecs_below", "range_pmecs_above",
            "range_psmr_below", "range_psmr_above",
            "range_phet_below", "range_phet_above",
            "range_p_technical_below", "range_p_technical_above",
            "range_ld_lower_limit_below", "range_ld_lower_limit_above",
            "range_diff_freq_below", "range_diff_freq_above",
            "range_diff_freq_prop_below", "range_diff_freq_prop_above",
        )
        unit_params = [
            (flag, value)
            for flag in unit_interval_flags
            for value in ("-0.01", "1.01")
        ]
        if len(unit_names) != len(unit_params):
            raise AssertionError("unit_names does not match unit_interval cases")
        for name, (flag, value) in zip(unit_names, unit_params):
            diagnostic = unit_interval_overrides.get(
                flag, f"Error: {flag} should be within the range from 0 to 1."
            )
            self.run_negative(name, [flag, value], diagnostic, flags=(flag,))

        for name, value in (("range_maf_below", "-0.01"), ("range_maf_above", "0.51")):
            self.run_negative(
                name, ["--maf", value],
                "Error: --maf should be within the range from 0 to 0.5.", flags=("--maf",),
            )
        for name, value in (("thread_num_zero", "0"), ("thread_num_negative", "-1")):
            self.run_negative(
                name, ["--thread-num", value],
                "ERROR: --thread-num must be a positive integer.", flags=("--thread-num",),
            )
        for name, value in (("heidi_mtd_two", "2"), ("heidi_mtd_negative", "-1")):
            self.run_negative(
                name, ["--heidi-mtd", value],
                "ERROR: only tow HEIDI methold avaliable.", flags=("--heidi-mtd",),
            )
        for name, value in (("max_num_ld_range_499", "499"), ("max_num_ld_range_10001", "10001")):
            self.run_negative(
                name, ["--max_num_ld", value],
                "ERROR: --max_num_ld must be between 500 and 10000.", flags=("--max_num_ld",),
            )
        self.run_negative(
            "max_num_ld_noninteger_12x", ["--max_num_ld", "12x"],
            "ERROR: --max_num_ld must be an integer.", flags=("--max_num_ld",),
        )
        for name, value in (("ld_wind_zero", "0"), ("ld_wind_negative", "-1")):
            self.run_negative(
                name, ["--ld-wind", value],
                "Error: --ld-wind should be over 0.", flags=("--ld-wind",),
            )
        zero_invalid_cases = (
            ("cis_wind_zero", "--cis-wind", "0"),
            ("cis_wind_negative", "--cis-wind", "-1"),
            ("set_wind_zero", "--set-wind", "0"),
            ("set_wind_negative", "--set-wind", "-1"),
        )
        for name, flag, value in zero_invalid_cases:
            self.run_negative(
                name, [flag, value], f"Error: {flag} should be over 0.", flags=(flag,),
            )
        over_zero_negative_cases = (
            ("trans_wind_negative", "--trans-wind"),
            ("smr_wind_negative", "--smr-wind"),
            ("outcome_wind_negative", "--outcome-wind"),
            ("snp_wind_negative", "--snp-wind"),
            ("probe_wind_negative", "--probe-wind"),
            ("from_snp_kb_negative", "--from-snp-kb"),
            ("to_snp_kb_negative", "--to-snp-kb"),
            ("from_probe_kb_negative", "--from-probe-kb"),
            ("to_probe_kb_negative", "--to-probe-kb"),
        )
        for name, flag in over_zero_negative_cases:
            self.run_negative(
                name, [flag, "-1"], f"Error: {flag} should be over 0.", flags=(flag,),
            )
        self.run_negative(
            "smr_wind_negative_trans", ["--trans", "--smr-wind", "-1"],
            "Error: --smr-wind should be over 0.", flags=("--smr-wind",),
        )
        self.run_negative(
            "z_thresh_negative", ["--z-thresh", "-1"],
            "Error: --z-thresh should be positive.", flags=("--z-thresh",),
        )
        for name, value in (("nmecs_zero", "0"), ("nmecs_negative", "-1")):
            self.run_negative(
                name, ["--nmecs", value],
                "Error: --nmecs should be over 0.", flags=("--nmecs",),
            )
        for name, value in (("beqtl_qc_negative", "-1"), ("beqtl_qc_three", "3")):
            self.run_negative(
                name, ["--beqtl-qc", value],
                "Error: --beqtl-qc should be 0,1 or 2.", flags=("--beqtl-qc",),
            )

        self.run_negative(
            "make_bld_without_r_or_r2",
            ["--bfile", bfile, "--make-bld", "--out", "result"],
            "Please specify --r or --r2",
            flags=("--make-bld",),
        )

        # Every pair inside the fmat format family conflicts (tcount != 1).
        fmat_conflict_cases = (
            ("fmat_conflict_matrix_eqtl_fastqtl_nominal", "--matrix-eqtl-format", "--fastqtl-nominal-format"),
            ("fmat_conflict_matrix_eqtl_fastqtl_permu", "--matrix-eqtl-format", "--fastqtl-permu-format"),
            ("fmat_conflict_matrix_eqtl_qtltools_nominal", "--matrix-eqtl-format", "--qtltools-nominal-format"),
            ("fmat_conflict_matrix_eqtl_qtltools_permu", "--matrix-eqtl-format", "--qtltools-permu-format"),
            ("fmat_conflict_fastqtl_nominal_fastqtl_permu", "--fastqtl-nominal-format", "--fastqtl-permu-format"),
            ("fmat_conflict_fastqtl_nominal_qtltools_nominal", "--fastqtl-nominal-format", "--qtltools-nominal-format"),
            ("fmat_conflict_fastqtl_nominal_qtltools_permu", "--fastqtl-nominal-format", "--qtltools-permu-format"),
            ("fmat_conflict_fastqtl_permu_qtltools_nominal", "--fastqtl-permu-format", "--qtltools-nominal-format"),
            ("fmat_conflict_fastqtl_permu_qtltools_permu", "--fastqtl-permu-format", "--qtltools-permu-format"),
            ("fmat_conflict_qtltools_nominal_qtltools_permu", "--qtltools-nominal-format", "--qtltools-permu-format"),
        )
        expected_fmat_pairs = {
            frozenset((left, right))
            for index, left in enumerate(FMAT_FORMAT_FLAGS)
            for right in FMAT_FORMAT_FLAGS[index + 1 :]
        }
        if {frozenset((left, right)) for _, left, right in fmat_conflict_cases} != expected_fmat_pairs:
            raise AssertionError("fmat_conflict_cases must cover every fmat format pair exactly")
        for name, left_flag, right_flag in fmat_conflict_cases:
            self.run_negative(
                name,
                ["--make-besd", "--eqtl-summary", str(fixtures["qfile"]), left_flag, right_flag, "--out", "result"],
                "ERROR: Please specify only one file type.",
                flags=(left_flag, right_flag, "--make-besd"),
            )

        # Non-gcta format booleans accumulate; --eqtl-flist last restores gctaflag so
        # even --smr-format pairs have two selected text formats before flagcount runs.
        text_conflict_cases = (
            ("text_conflict_gemma_bolt_forward", "--gemma-format", "--bolt-assoc-format"),
            ("text_conflict_gemma_bolt_reverse", "--bolt-assoc-format", "--gemma-format"),
            ("text_conflict_plink_gemma_forward", "--plink-qassoc-format", "--gemma-format"),
            ("text_conflict_plink_gemma_reverse", "--gemma-format", "--plink-qassoc-format"),
            ("text_conflict_smr_format_gemma_forward", "--smr-format", "--gemma-format"),
            ("text_conflict_smr_format_gemma_reverse", "--gemma-format", "--smr-format"),
            ("text_conflict_gemma_merlin_forward", "--gemma-format", "--merlin-fastassoc-format"),
            ("text_conflict_gemma_merlin_reverse", "--merlin-fastassoc-format", "--gemma-format"),
        )
        for name, left_flag, right_flag in text_conflict_cases:
            self.run_negative(
                name,
                ["--make-besd", left_flag, right_flag, "--eqtl-flist", flist, "--out", "result"],
                "Only one flag can be specified.",
                flags=(left_flag, right_flag),
            )

        # Order-dependent gctaflag reset: --gemma-format / --plink-qassoc-format after
        # --eqtl-flist clears gctaflag (no conflict); the reverse order keeps two flags.
        missing_flist = str(input_dir / "missing_order_sensitive.flist")
        order_cases = (
            (
                "gemma_after_eqflist_not_conflict",
                ["--eqtl-flist", missing_flist, "--gemma-format"],
                f"ERROR: can not open the file {missing_flist} to read.",
            ),
            (
                "gemma_before_eqflist_conflict",
                ["--gemma-format", "--eqtl-flist", missing_flist],
                "Only one flag can be specified.",
            ),
            (
                "plink_after_smr_format_not_conflict",
                ["--eqtl-flist", missing_flist, "--smr-format", "--plink-qassoc-format"],
                f"ERROR: can not open the file {missing_flist} to read.",
            ),
            (
                "smr_format_after_plink_conflict",
                ["--eqtl-flist", missing_flist, "--plink-qassoc-format", "--smr-format"],
                "Only one flag can be specified.",
            ),
        )
        for name, middle_args, diagnostic in order_cases:
            self.run_negative(
                name,
                ["--make-besd", *middle_args, "--out", "result"],
                diagnostic,
                flags=(item for item in middle_args if item.startswith("--")),
                absent=("Only one flag can be specified.",) if "not_conflict" in name else (),
            )

        # Cross-family format flags do not conflict: the fmat dispatch branch runs first.
        missing_fmat_input = str(input_dir / "missing_fmat_input.txt")
        cross_family_cases = (
            ("cross_family_format_precedence_matrix_eqtl_gemma", "--matrix-eqtl-format", "--gemma-format"),
            ("cross_family_format_precedence_gemma_matrix_eqtl", "--gemma-format", "--matrix-eqtl-format"),
        )
        for name, left_flag, right_flag in cross_family_cases:
            self.run_negative(
                name,
                ["--make-besd", "--eqtl-summary", missing_fmat_input, left_flag, right_flag, "--out", "result"],
                f"ERROR: Can't open file {missing_fmat_input}",
                flags=(left_flag, right_flag),
                absent=("Only one file type.", "Only one flag can be specified."),
            )

        # Stable bare optional branches with downstream semantic checks.
        self.run_negative(
            "bare_snp_wind_without_snp",
            ["--beqtl-summary", dense, "--query", "1", "--snp-wind", "--out", "result"],
            "ERROR: please specify the SNP name by --snp when using --snp-wind.",
            flags=("--snp-wind", "--query"),
        )
        self.run_negative(
            "bare_probe_wind_without_probe",
            ["--beqtl-summary", dense, "--query", "1", "--probe-wind", "--out", "result"],
            "ERROR: Please identify the probe name by --probe when using --probe-wind.",
            flags=("--probe-wind", "--query"),
        )
        self.run_negative(
            "bare_eqtl_flist_null_syllabus",
            ["--make-besd", "--eqtl-flist", "--out", "result"],
            "Error: please input eQTL file list by the flag --eqtl-flist.",
            flags=("--eqtl-flist", "--make-besd"),
            echo=("--make-besd", "--out result"),
        )
        self.run_negative(
            "eqtl_flist_explicit_then_bare_resets",
            ["--make-besd", "--eqtl-flist", flist, "--eqtl-flist", "--out", "result"],
            "Error: please input eQTL file list by the flag --eqtl-flist.",
            flags=("--eqtl-flist", "--make-besd"),
            echo=(f"--eqtl-flist {flist}", "--make-besd", "--out result"),
            stdout_has=(f"--eqtl-flist {flist}",),
            stderr_has=("Error: please input eQTL file list by the flag --eqtl-flist.",),
        )

        # Lexer boundaries: argc<3 flag list, unknown --token in pre-scan.
        self.run_negative(
            "lexer_help_short_argc_prints_flags",
            ["--help"],
            "flags include:",
            stdout_has=(
                "flags include:",
                "--bfile,--gwas-summary,--beqtl-summary,--beqtl-list,",
                "--est-n,--opt-selection,",
            ),
            stdout_lacks=("Invalid option", "Analysis started", "Hostname:"),
            stderr_empty=True,
        )
        self.run_negative(
            "lexer_help_with_arg_invalid",
            ["--help", "extra"],
            "--help: Invalid option",
            stderr_has=("--help: Invalid option",),
            stdout_lacks=("flags include:",),
        )
        self.run_negative(
            "lexer_flag_equals_value_invalid",
            ["--maf=0.1", "--out", "result"],
            "--maf=0.1: Invalid option",
            stderr_has=("--maf=0.1: Invalid option",),
        )
        self.run_negative(
            "lexer_double_dash_invalid",
            ["--", "--out", "result"],
            "--: Invalid option",
            stderr_has=("--: Invalid option",),
        )

        # Global noop parser side effects: FileExist, FLAG_VALID_CK, and zero-arity argv preservation.
        smr_core = ["--bfile", bfile, "--gwas-summary", str(fixtures["gwas"]), "--beqtl-summary", str(fixtures["sparse"]), "--smr"]
        file_exist_names = ("file_exist_probe_var", "file_exist_smr_file", "file_exist_extract_trait")
        file_exist_flags = [flag for flag, _, required in GLOBAL_NOOPS if required]
        for name, flag in zip(file_exist_names, file_exist_flags):
            absent_value = input_dir / f"missing_for_{flag[2:]}.dat"
            self.run_negative(
                name,
                [*smr_core, flag, absent_value, "--out", "result"],
                f"Error: can not open the file [{absent_value}] to read.",
                flags=(flag,),
                echo=(f"{flag} {absent_value}",),
            )
        flag_valid_ck_names = (
            "flag_valid_ck_efile",
            "flag_valid_ck_probe_var",
            "flag_valid_ck_smr_file",
            "flag_valid_ck_extract_trait",
        )
        flag_valid_ck_flags = [flag for flag, needed, _ in GLOBAL_NOOPS if needed]
        for name, flag in zip(flag_valid_ck_names, flag_valid_ck_flags):
            self.run_negative(
                name,
                [flag, "--out", "result"],
                f"Please verify the flag {flag}!",
                flags=(flag,),
            )
        self.run_negative(
            "esd_std_does_not_consume_next_flag",
            ["--esd-std", "--thread-num", "0"],
            "ERROR: --thread-num must be a positive integer.",
            flags=("--esd-std", "--thread-num"),
            echo=("--esd-std", "--thread-num 0"),
        )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--smr", required=True, type=Path)
    parser.add_argument(
        "--reference",
        type=Path,
        default=os.environ.get("SMR_REFERENCE_BINARY") or None,
    )
    parser.add_argument("--work-dir", required=True, type=Path)
    args = parser.parse_args()

    suite = ContractSuite(args.smr, args.reference, args.work_dir)
    fixtures = suite.build_fixtures()
    positive_count, reference_checked, equivalence_group_count = suite.run_positive_suite(fixtures)
    suite.run_negative_suite(fixtures)

    covered = sorted(suite.covered_flags)
    print(
        f"SMR CLI contract regression passed: {len(covered)} flags covered "
        f"({', '.join(covered)})."
    )
    print(
        f"Positive scenarios: {positive_count} ({equivalence_group_count} default/bare/noop "
        f"equivalence groups; {reference_checked} reference differential comparisons; "
        f"negative cases run candidate-only)."
    )
    print(f"Negative cases passed (exit code 1 + diagnostic substring): {suite.negative_count}.")
    print(
        "Documented pre-existing inconsistencies preserved by this regression:\n"
        "  - Text format conflicts are order-dependent because several format flags clear gctaflag; "
        "fmat+text cross-family combinations are not rejected as conflicts (fmat dispatch wins).\n"
        "  - --r --r2 writes header mode 0 (r) while storing squared LD values (r2 payload).\n"
        "  - With --bld, explicit --query <value> echoes only '--query' and BLD lookup ignores plookup.\n"
        "  - Validation diagnostics mix stdout and stderr (--thread-num/--max_num_ld/--heidi-mtd/etc. use stdout); "
        "--heidi-mtd keeps the typo 'only tow HEIDI methold avaliable.'\n"
        "  - Several messages say 'over 0' or 'positive' while parser checks accept 0 (e.g. --trans-wind 0)."
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
