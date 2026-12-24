#!/usr/bin/env python3
"""Regression coverage for multi-SNP SMR v2 (--beqtl-list) and shared core paths.

Covers smr_multipleSNP_v2, the bfile/BLD backends, HEIDI/set-based branches,
refSNP/set-list/gene-list/eQTL-list queues, comments, sample-overlap,
ld-multi-snp, cis/set windows, SNP/probe filter lists, and error branches.

Every positive scenario is checked with an independent BESD/GWAS/ESI oracle
and/or byte/ID comparison against the v1 route or the other LD backend.
Every negative scenario asserts a non-zero exit code and a stable diagnostic.

Usage:
  python3 tests/run_multi_v2_regression.py --smr build/Release/smr \
      --work-dir /tmp/opencode/smr-multi-v2-regression \
      [--reference /path/to/reference/smr]

Suggested CTest registration name: regression.multi_v2
"""

import argparse
import json
import math
import os
import shutil
import struct
import subprocess
import sys
from pathlib import Path
from statistics import NormalDist

SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from run_regression import (
    DENSE_FILE_TYPE_3,
    GENERATOR,
    assert_close,
    read_besd,
    read_epi,
    read_esi,
    read_table,
)

MSMR_HEADER = [
    "probeID",
    "ProbeChr",
    "Gene",
    "Probe_bp",
    "topSNP",
    "topSNP_chr",
    "topSNP_bp",
    "A1",
    "A2",
    "Freq",
    "b_GWAS",
    "se_GWAS",
    "p_GWAS",
    "b_eQTL",
    "se_eQTL",
    "p_eQTL",
    "b_SMR",
    "se_SMR",
    "p_SMR",
    "p_SMR_multi",
    "p_HEIDI",
    "nsnp_HEIDI",
]


def write_text(path, lines):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    if isinstance(lines, str):
        path.write_text(lines, encoding="utf-8")
    else:
        path.write_text("".join(line + "\n" for line in lines), encoding="utf-8")


def copy_triad(source, destination):
    source = Path(source)
    destination = Path(destination)
    destination.parent.mkdir(parents=True, exist_ok=True)
    for suffix in (".besd", ".esi", ".epi"):
        shutil.copy2(str(source) + suffix, str(destination) + suffix)


def snapshot_files(directory):
    directory = Path(directory)
    return {
        path.relative_to(directory).as_posix(): path.read_bytes()
        for path in sorted(directory.rglob("*"))
        if path.is_file()
    }


def chi2_sf_1df(value):
    return math.erfc(math.sqrt(value / 2.0))


def z_smr_threshold(p_smr):
    if p_smr <= 0:
        return 0.0
    if p_smr >= 1:
        return 0.0
    return NormalDist().inv_cdf(1.0 - p_smr / 2.0)


def smr_max_abs_index(values):
    if not values:
        raise AssertionError("smr_max_abs_index called with empty sequence")
    idx = 0
    cmp_val = abs(values[0])
    for i in range(1, len(values)):
        tmp_val = abs(values[i])
        if cmp_val - tmp_val < 1e-6:
            cmp_val = tmp_val
            idx = i
    return idx


def read_msmr(path):
    path = Path(path)
    lines = [line for line in path.read_text(encoding="utf-8").splitlines() if line.strip()]
    if not lines:
        raise AssertionError(f"{path}: empty MSMR table")
    header = lines[0].split()
    if header != MSMR_HEADER:
        raise AssertionError(f"{path}: unexpected header {header}")
    rows = []
    for lineno, line in enumerate(lines[1:], start=2):
        fields = line.split()
        if len(fields) != len(MSMR_HEADER):
            raise AssertionError(f"{path}: row {lineno} has {len(fields)} fields: {line}")
        rows.append(dict(zip(MSMR_HEADER, fields)))
    return rows


def parse_snps4msmr(path):
    path = Path(path)
    tokens = path.read_text(encoding="utf-8").split()
    blocks = []
    index = 0
    while index < len(tokens):
        probe = tokens[index]
        index += 1
        snps = []
        while index < len(tokens) and tokens[index] != "end":
            snps.append(tokens[index])
            index += 1
        if index >= len(tokens) or tokens[index] != "end":
            raise AssertionError(f"{path}: unterminated SNP set block for {probe}")
        index += 1
        if not snps:
            raise AssertionError(f"{path}: empty SNP block for {probe}")
        blocks.append((probe, snps))
    return blocks


def parse_prbregion(path):
    entries = []
    for line in Path(path).read_text(encoding="utf-8").splitlines():
        if not line.strip():
            continue
        fields = line.split()
        if len(fields) != 4:
            raise AssertionError(f"{path}: malformed prbregion row: {line}")
        entries.append((int(fields[0]), int(fields[1]), int(fields[2]), fields[3]))
    return entries


class Oracle:
    """Independent oracle built from BESD/ESI/EPI/GWAS fixture files."""

    def __init__(self, prefix, gwas_path):
        prefix = Path(prefix)
        self.prefix = prefix
        self.besd = read_besd(prefix)
        self.esi = read_esi(str(prefix) + ".esi")
        self.epi = read_epi(str(prefix) + ".epi")
        self.esi_by_id = {row["id"]: row for row in self.esi}
        self.epi_by_id = {row["id"]: row for row in self.epi}
        self.epi_order = [row["id"] for row in self.epi]
        self.esi_order = [row["id"] for row in self.esi]
        _, gwas_rows = read_table(gwas_path)
        self.gwas = {row["SNP"]: row for row in gwas_rows}
        self.cells = {}
        for (probe_index, snp_index), (beta, se) in self.besd["cells"].items():
            pid = self.epi[probe_index]["id"]
            sid = self.esi[snp_index]["id"]
            self.cells[(pid, sid)] = (beta, se)

    def active_ids(self, snplst=None, excl_snplst=None, maf=None, chr_filter=None):
        snpset = set(snplst) if snplst is not None else None
        exclset = set(excl_snplst) if excl_snplst is not None else None
        active = []
        for sid in self.esi_order:
            if snpset is not None and sid not in snpset:
                continue
            if exclset is not None and sid in exclset:
                continue
            if chr_filter is not None and self.esi_by_id[sid]["chr"] != chr_filter:
                continue
            if maf is not None:
                freq = self.esi_by_id[sid]["freq"]
                if freq <= maf or (1.0 - freq) <= maf:
                    continue
            active.append(sid)
        return active

    def cis_candidates(self, probe_id, active_ids, cis_kb=2000, bounds=None):
        probe = self.epi_by_id[probe_id]
        result = []
        for sid in active_ids:
            if (probe_id, sid) not in self.cells:
                continue
            row = self.esi_by_id[sid]
            if row["chr"] != probe["chr"]:
                continue
            if bounds is not None:
                if not (bounds[0] <= row["bp"] <= bounds[1]):
                    continue
            else:
                if abs(row["bp"] - probe["bp"]) > cis_kb * 1000:
                    continue
            gwas_row = self.gwas.get(sid)
            if gwas_row is None or float(gwas_row["se"]) + 9 <= 1e-6:
                continue
            result.append(sid)
        return result

    def top_snp(self, probe_id, candidates):
        values = []
        for sid in candidates:
            beta, se = self.cells[(probe_id, sid)]
            values.append(beta / se)
        if not values:
            return None
        return candidates[smr_max_abs_index(values)]

    def top_snp_for_probe(self, probe_id, active_ids, cis_kb=2000, bounds=None):
        candidates = self.cis_candidates(probe_id, active_ids, cis_kb, bounds)
        return self.top_snp(probe_id, candidates)

    def probe_z(self, probe_id, sid):
        beta, se = self.cells[(probe_id, sid)]
        return beta / se

    def validate_row(
        self,
        row,
        label,
        *,
        expected_top=None,
        expect_heidi=None,
        expected_freq=None,
    ):
        pid = row["probeID"]
        if pid not in self.epi_by_id:
            raise AssertionError(f"{label}: unknown probe {pid}")
        probe = self.epi_by_id[pid]
        if int(row["ProbeChr"]) != probe["chr"]:
            raise AssertionError(f"{label}: {pid} ProbeChr {row['ProbeChr']} != {probe['chr']}")
        if row["Gene"] != probe["gene"]:
            raise AssertionError(f"{label}: {pid} Gene {row['Gene']} != {probe['gene']}")
        if int(row["Probe_bp"]) != probe["bp"]:
            raise AssertionError(f"{label}: {pid} Probe_bp {row['Probe_bp']} != {probe['bp']}")

        sid = row["topSNP"]
        if sid not in self.esi_by_id:
            raise AssertionError(f"{label}: {pid} unknown topSNP {sid}")
        if expected_top is not None and sid != expected_top:
            raise AssertionError(f"{label}: {pid} topSNP {sid} != oracle {expected_top}")
        snp = self.esi_by_id[sid]
        if int(row["topSNP_chr"]) != snp["chr"]:
            raise AssertionError(f"{label}: {pid}/{sid} topSNP_chr mismatch")
        if int(row["topSNP_bp"]) != snp["bp"]:
            raise AssertionError(f"{label}: {pid}/{sid} topSNP_bp mismatch")
        if row["A1"] != snp["a1"] or row["A2"] != snp["a2"]:
            raise AssertionError(f"{label}: {pid}/{sid} allele mismatch {row['A1']}/{row['A2']}")
        expected_freq_row = expected_freq if expected_freq is not None else snp["freq"]
        assert_close(row["Freq"], expected_freq_row, f"{label} {pid} Freq", rel_tol=2e-3, abs_tol=2e-5)

        if (pid, sid) not in self.cells:
            raise AssertionError(f"{label}: {pid}/{sid} missing BESD cell")
        if sid not in self.gwas:
            raise AssertionError(f"{label}: {pid}/{sid} missing GWAS row")
        gwas = self.gwas[sid]
        beta_e, se_e = self.cells[(pid, sid)]
        beta_g, se_g = float(gwas["b"]), float(gwas["se"])
        assert_close(row["b_GWAS"], beta_g, f"{label} {pid} b_GWAS", rel_tol=2e-4, abs_tol=1e-6)
        assert_close(row["se_GWAS"], se_g, f"{label} {pid} se_GWAS", rel_tol=2e-4, abs_tol=1e-7)
        expected_p_gwas = chi2_sf_1df((beta_g / se_g) ** 2)
        assert_close(row["p_GWAS"], expected_p_gwas, f"{label} {pid} p_GWAS", rel_tol=2e-3, abs_tol=1e-12)
        assert_close(row["b_eQTL"], beta_e, f"{label} {pid} b_eQTL", rel_tol=2e-4, abs_tol=1e-6)
        assert_close(row["se_eQTL"], se_e, f"{label} {pid} se_eQTL", rel_tol=2e-4, abs_tol=1e-7)

        expected_b = beta_g / beta_e
        expected_se = math.sqrt(
            (se_g * se_g * beta_e * beta_e + se_e * se_e * beta_g * beta_g) / (beta_e**4)
        )
        assert_close(row["b_SMR"], expected_b, f"{label} {pid} b_SMR", rel_tol=2e-4, abs_tol=2e-6)
        assert_close(row["se_SMR"], expected_se, f"{label} {pid} se_SMR", rel_tol=2e-4, abs_tol=2e-6)
        expected_p_smr = chi2_sf_1df((expected_b / expected_se) ** 2)
        assert_close(row["p_SMR"], expected_p_smr, f"{label} {pid} p_SMR", rel_tol=5e-3, abs_tol=1e-12)

        p_multi = float(row["p_SMR_multi"])
        if not (0.0 <= p_multi <= 1.0):
            raise AssertionError(f"{label}: {pid} invalid p_SMR_multi {row['p_SMR_multi']}")
        if row["p_HEIDI"] != "NA":
            p_heidi = float(row["p_HEIDI"])
            if not (0.0 < p_heidi <= 1.0):
                raise AssertionError(f"{label}: {pid} invalid p_HEIDI {row['p_HEIDI']}")
            if row["nsnp_HEIDI"] == "NA":
                raise AssertionError(f"{label}: {pid} p_HEIDI numeric but nsnp_HEIDI NA")
            if int(row["nsnp_HEIDI"]) < 1:
                raise AssertionError(f"{label}: {pid} invalid nsnp_HEIDI {row['nsnp_HEIDI']}")
        if expect_heidi is True and row["p_HEIDI"] == "NA":
            raise AssertionError(f"{label}: {pid} expected numeric p_HEIDI")
        if expect_heidi is False and row["p_HEIDI"] != "NA":
            raise AssertionError(f"{label}: {pid} expected NA p_HEIDI, got {row['p_HEIDI']}")


def compare_rows(left_rows, right_rows, label, *, tol=3e-4, abs_tol=1e-12, check_heidi=True):
    left = {row["probeID"]: row for row in left_rows}
    right = {row["probeID"]: row for row in right_rows}
    if set(left) != set(right):
        raise AssertionError(f"{label}: probe sets differ {sorted(set(left) ^ set(right))}")
    string_fields = ("ProbeChr", "Gene", "Probe_bp", "topSNP", "topSNP_chr", "topSNP_bp", "A1", "A2")
    numeric_fields = (
        "Freq",
        "b_GWAS",
        "se_GWAS",
        "p_GWAS",
        "b_eQTL",
        "se_eQTL",
        "p_eQTL",
        "b_SMR",
        "se_SMR",
        "p_SMR",
        "p_SMR_multi",
    )
    for pid in sorted(left):
        lrow, rrow = left[pid], right[pid]
        for field in string_fields:
            if lrow[field] != rrow[field]:
                raise AssertionError(f"{label}/{pid}: {field} differs {lrow[field]} vs {rrow[field]}")
        for field in numeric_fields:
            assert_close(lrow[field], rrow[field], f"{label}/{pid} {field}", rel_tol=tol, abs_tol=abs_tol)
        if check_heidi:
            if (lrow["p_HEIDI"] == "NA") != (rrow["p_HEIDI"] == "NA"):
                raise AssertionError(f"{label}/{pid}: HEIDI NA mismatch")
            if lrow["nsnp_HEIDI"] != rrow["nsnp_HEIDI"]:
                raise AssertionError(f"{label}/{pid}: nsnp_HEIDI differs {lrow['nsnp_HEIDI']} vs {rrow['nsnp_HEIDI']}")
            if lrow["p_HEIDI"] != "NA":
                assert_close(lrow["p_HEIDI"], rrow["p_HEIDI"], f"{label}/{pid} p_HEIDI", rel_tol=tol, abs_tol=abs_tol)


def compare_text_artifacts(left_prefix, right_prefix, suffixes, label):
    for suffix in suffixes:
        left_path = Path(str(left_prefix) + suffix)
        right_path = Path(str(right_prefix) + suffix)
        if not left_path.is_file() or not right_path.is_file():
            raise AssertionError(f"{label}: missing artifact {suffix}")
        if left_path.read_bytes() != right_path.read_bytes():
            raise AssertionError(f"{label}: artifact {suffix} is not byte-identical")


class Runner:
    def __init__(self, binary, logs_dir, side, name, cwd):
        self.binary = Path(binary).resolve()
        self.logs_dir = Path(logs_dir)
        self.side = side
        self.name = name
        self.cwd = Path(cwd)

    def run(self, args, tag, expected_rc=0, timeout=120):
        environment = os.environ.copy()
        environment.update(
            {
                "OMP_NUM_THREADS": "1",
                "OMP_DYNAMIC": "FALSE",
                "MKL_NUM_THREADS": "1",
                "MKL_DYNAMIC": "FALSE",
                "OPENBLAS_NUM_THREADS": "1",
                "VECLIB_MAXIMUM_THREADS": "1",
            }
        )
        command = [str(self.binary), *[str(item) for item in args]]
        result = subprocess.run(
            command,
            cwd=str(self.cwd),
            capture_output=True,
            text=True,
            env=environment,
            timeout=timeout,
            check=False,
        )
        log_path = self.logs_dir / f"{self.side}_{self.name}_{tag}.log"
        log_path.parent.mkdir(parents=True, exist_ok=True)
        log_path.write_text(
            "$ " + " ".join(command) + "\n" + result.stdout + result.stderr,
            encoding="utf-8",
        )
        if result.returncode != expected_rc:
            tail = (result.stdout + result.stderr)[-4000:]
            raise AssertionError(
                f"{self.name}/{tag}: exit {result.returncode}, expected {expected_rc}\n"
                f"command: {' '.join(command)}\n{tail}"
            )
        return result


class MultiV2Suite:
    def __init__(self, binary, reference, work_dir):
        self.binary = Path(binary).resolve()
        self.reference = Path(reference).resolve() if reference else None
        self.work_dir = Path(work_dir).resolve()
        if self.work_dir.exists():
            shutil.rmtree(self.work_dir)
        self.work_dir.mkdir(parents=True)
        self.logs_dir = self.work_dir / "logs"
        self.logs_dir.mkdir(parents=True)
        self.positive_names = []
        self.negative_names = []
        self.reference_checked = 0
        self.fx = {}

    def fresh_cwd(self, side, name):
        cwd = self.work_dir / side / name
        if cwd.exists():
            shutil.rmtree(cwd)
        cwd.mkdir(parents=True)
        return cwd

    def run_command(self, args, log_name, cwd=None, expected_rc=0):
        environment = os.environ.copy()
        environment.update(
            {
                "OMP_NUM_THREADS": "1",
                "OMP_DYNAMIC": "FALSE",
                "MKL_NUM_THREADS": "1",
                "MKL_DYNAMIC": "FALSE",
                "OPENBLAS_NUM_THREADS": "1",
                "VECLIB_MAXIMUM_THREADS": "1",
            }
        )
        result = subprocess.run(
            [str(item) for item in args],
            cwd=str(cwd) if cwd else None,
            capture_output=True,
            text=True,
            env=environment,
            timeout=120,
            check=False,
        )
        log_path = self.logs_dir / log_name
        log_path.write_text(
            "$ " + " ".join(str(item) for item in args) + "\n" + result.stdout + result.stderr,
            encoding="utf-8",
        )
        if result.returncode != expected_rc:
            raise AssertionError(f"{log_name}: exit {result.returncode} != {expected_rc}\n{(result.stdout + result.stderr)[-3000:]}")
        return result

    # ------------------------------------------------------------------
    # Fixtures
    # ------------------------------------------------------------------
    def build_fixtures(self):
        input_dir = self.work_dir / "input"
        input_dir.mkdir()
        gen_a = input_dir / "gen_a"
        self.run_command(
            [sys.executable, str(GENERATOR), "--output-dir", str(gen_a), "--seed", "20261222"],
            "generate_a.log",
        )
        prefix_a = input_dir / "eqtl_a_dense"
        prefix_b = input_dir / "eqtl_b_dense"
        self.run_command(
            [str(self.binary), "--qfile", str(gen_a / "eqtl.qfile"), "--make-besd-dense", "--out", str(prefix_a)],
            "make_besd_a.log",
        )
        # Dataset B: same ESI/EPI/frequencies, sign-flipped eQTL betas.
        copy_triad(prefix_a, prefix_b)
        data = bytearray(Path(str(prefix_b) + ".besd").read_bytes())
        header = struct.unpack_from("=16i", data, 0)
        snp_count, probe_count = header[2], header[3]
        offset = 16 * 4
        value_count = 2 * snp_count * probe_count
        values = list(struct.unpack_from(f"={value_count}f", data, offset))
        for probe_index in range(probe_count):
            base = probe_index * 2 * snp_count
            for snp_index in range(snp_count):
                values[base + snp_index] = -values[base + snp_index]
        Path(str(prefix_b) + ".besd").write_bytes(
            data[:offset] + struct.pack(f"={value_count}f", *values)
        )
        bld_r_raw = input_dir / "bld_a_r"
        bld_r2_raw = input_dir / "bld_a_r2"
        self.run_command(
            [str(self.binary), "--bfile", str(gen_a / "reference"), "--make-bld", "--r", "--ld-wind", "100", "--out", str(bld_r_raw)],
            "make_bld_r.log",
        )
        self.run_command(
            [str(self.binary), "--bfile", str(gen_a / "reference"), "--make-bld", "--r2", "--ld-wind", "100", "--out", str(bld_r2_raw)],
            "make_bld_r2.log",
        )
        bld_r_tree = self._make_bld_tree(input_dir / "bld_r_tree", bld_r_raw)
        bld_r2_tree = self._make_bld_tree(input_dir / "bld_r2_tree", bld_r2_raw)

        # Multi-entry eqtl list.
        list_multi = input_dir / "qtl_multi.list"
        write_text(list_multi, [f"main {prefix_a} FALSE", f"alt {prefix_b} FALSE"])
        list_a = input_dir / "qtl_a.list"
        write_text(list_a, [f"main {prefix_a} FALSE"])
        list_b = input_dir / "qtl_b.list"
        write_text(list_b, [f"alt {prefix_b} FALSE"])

        # Chromosome-specific qtl list: chr1=A, chr2=B, chr3..22 missing (caught).
        chr_base = input_dir / "qtl_chr"
        copy_triad(prefix_a, Path(str(chr_base) + "1"))
        copy_triad(prefix_b, Path(str(chr_base) + "2"))
        list_chrspec = input_dir / "qtl_chrspec.list"
        write_text(list_chrspec, [f"chrspec {chr_base} TRUE"])

        # Commented GWAS (clean file with '#' comments after the header).
        raw_gwas_lines = (gen_a / "gwas.ma").read_text(encoding="utf-8").splitlines()
        commented = [raw_gwas_lines[0], "# SMR comment header line"]
        commented.extend(raw_gwas_lines[1:6])
        commented.append("# interspersed comment with SNP-like text rs9999")
        commented.extend(raw_gwas_lines[6:])
        commented_gwas = input_dir / "gwas_commented.ma"
        write_text(commented_gwas, commented)

        oracle_a = Oracle(prefix_a, gen_a / "gwas.ma")
        oracle_b = Oracle(prefix_b, gen_a / "gwas.ma")
        manifest_a = json.loads((gen_a / "manifest.json").read_text(encoding="utf-8"))
        manifest_probe = {row["probe_id"]: row for row in manifest_a["probe"]}
        for pid in oracle_a.epi_by_id:
            expected = manifest_probe[pid]["expected_top_snp"]
            actual = oracle_a.top_snp_for_probe(pid, oracle_a.esi_order)
            if actual != expected:
                raise AssertionError(f"fixture oracle mismatch for {pid}: {actual} != manifest {expected}")

        # Lists used by filter/list scenarios.
        lists_dir = input_dir / "lists"
        lists_dir.mkdir()
        top1 = oracle_a.top_snp_for_probe("PROBE1", oracle_a.esi_order)
        top2 = oracle_a.top_snp_for_probe("PROBE2", oracle_a.esi_order)
        weak_target = None
        weak_candidates = []
        for sid in oracle_a.esi_order:
            snp = oracle_a.esi_by_id[sid]
            if snp["chr"] != 1:
                continue
            if all((pid, sid) in oracle_a.cells for pid in oracle_a.epi_by_id):
                z = abs(oracle_a.probe_z("PROBE1", sid))
                if z < 1.0:
                    weak_candidates.append((z, sid))
        if not weak_candidates:
            raise AssertionError("No weak target SNP found in fixture")
        weak_candidates.sort()
        weak_target = weak_candidates[0][1]

        probes_subset = lists_dir / "probes_subset.txt"
        write_text(probes_subset, ["PROBE1", "PROBE3"])
        snps_subset = lists_dir / "snps_subset.txt"
        write_text(snps_subset, [top1, top2])
        exclude_probes = lists_dir / "exclude_probes.txt"
        write_text(exclude_probes, ["PROBE2"])
        exclude_snps = lists_dir / "exclude_snps.txt"
        write_text(exclude_snps, [top1])
        single_probe = lists_dir / "single_probe.txt"
        write_text(single_probe, ["PROBE1"])
        missing_snp_list = lists_dir / "missing_snp.txt"
        write_text(missing_snp_list, ["rsDOES_NOT_EXIST"])

        # Set list: PROBE1/PROBE2 with strong + weak + unknown SNPs, plus GHOST probe.
        p1_strong = []
        p2_strong = []
        for pid, bucket in (("PROBE1", p1_strong), ("PROBE2", p2_strong)):
            candidates = oracle_a.cis_candidates(pid, oracle_a.esi_order, 2000)
            scored = sorted(
                ((abs(oracle_a.probe_z(pid, sid)), sid) for sid in candidates),
                key=lambda item: (-item[0], item[1]),
            )
            for _, sid in scored:
                if abs(oracle_a.probe_z(pid, sid)) >= 5.5 and sid not in bucket:
                    bucket.append(sid)
        p1_snps = p1_strong[:6] + [weak_target, "rsNO_SUCH_SNP"]
        p2_snps = p2_strong[:4] + ["rsNO_SUCH_SNP"]
        set_file = lists_dir / "sets.list"
        write_text(
            set_file,
            [
                "PROBE1 " + " ".join(p1_snps) + " END",
                "PROBE2 " + " ".join(p2_snps) + " END",
                "GHOST_PROBE rs1000 END",
            ],
        )

        # Gene list fixtures: broad interval covers all chr1 SNPs; narrow restricts PROBE1.
        chr1_bps = [row["bp"] for row in oracle_a.esi if row["chr"] == 1]
        broad_low, broad_high = min(chr1_bps), max(chr1_bps)
        broad_genes = lists_dir / "genes_broad.txt"
        write_text(
            broad_genes,
            [
                f"1 {broad_low} {broad_high} PROBE1",
                f"1 {broad_low} {broad_high} PROBE2",
                f"1 {broad_low} {broad_high} GHOST_PROBE",
            ],
        )
        narrow_genes = lists_dir / "genes_narrow.txt"
        write_text(narrow_genes, ["1 1024000 1048000 PROBE1"])
        bad_chr_genes = lists_dir / "genes_bad_chr.txt"
        write_text(bad_chr_genes, ["2 900000 1200000 PROBE1"])
        chr1_snp = next(sid for sid in oracle_a.esi_order if oracle_a.esi_by_id[sid]["chr"] == 1)
        chr4_snp = next(sid for sid in oracle_a.esi_order if oracle_a.esi_by_id[sid]["chr"] == 4)
        bad_chr_set = lists_dir / "sets_bad_chr.txt"
        write_text(bad_chr_set, [f"BAD {chr1_snp} {chr4_snp} END"])

        # Bad-frequency BESD ESI copy for frequency-QC abort in bfile branch.
        badfreq_prefix = input_dir / "eqtl_badfreq"
        copy_triad(prefix_a, badfreq_prefix)
        esi_lines = (Path(str(badfreq_prefix) + ".esi")).read_text(encoding="utf-8").splitlines()
        bad_esi = []
        for line in esi_lines:
            fields = line.split()
            fields[6] = "0.01"
            bad_esi.append("\t".join(fields))
        write_text(Path(str(badfreq_prefix) + ".esi"), bad_esi)
        list_badfreq = input_dir / "qtl_badfreq.list"
        write_text(list_badfreq, [f"badfreq {badfreq_prefix} FALSE"])

        # BLD error fixtures (v2 appends chromosome number to --bld prefix).
        bld_err_dir = input_dir / "bld_errors"
        bld_err_dir.mkdir()
        missing_dir = bld_err_dir / "missing"
        missing_dir.mkdir()
        shutil.copy2(str(bld_r_raw) + ".esi", str(missing_dir / "bld1.esi"))
        zero_dir = bld_err_dir / "zero_header"
        zero_dir.mkdir()
        shutil.copy2(str(bld_r_raw) + ".esi", str(zero_dir / "bld1.esi"))
        (zero_dir / "bld1.bld").write_bytes(b"\x00\x00")
        partial_dir = bld_err_dir / "partial_header"
        partial_dir.mkdir()
        shutil.copy2(str(bld_r_raw) + ".esi", str(partial_dir / "bld1.esi"))
        (partial_dir / "bld1.bld").write_bytes(b"\x00" * 20)
        broken_dir = bld_err_dir / "broken_size"
        broken_dir.mkdir()
        shutil.copy2(str(bld_r_raw) + ".esi", str(broken_dir / "bld1.esi"))
        (broken_dir / "bld1.bld").write_bytes(Path(str(bld_r_raw) + ".bld").read_bytes() + b"\x00\x00\x00\x00")

        # Minimal fixture for >1Mb SNP-set warning.
        mini_dir = input_dir / "mini"
        mini_dir.mkdir()
        mini_prefix = mini_dir / "mini_eqtl"
        mini_snps = [
            {"chr": 1, "id": "chr1_snpA", "gd": 0, "bp": 1_000_000, "a1": "A", "a2": "G", "freq": 0.25},
            {"chr": 1, "id": "chr1_snpB", "gd": 0, "bp": 2_500_000, "a1": "C", "a2": "T", "freq": 0.25},
        ]
        mini_probes = [
            {"chr": 1, "id": "SETPROBE", "gd": 0, "bp": 1_750_000, "gene": "GENESET", "orien": "+"},
        ]
        self._write_dense_besd(mini_prefix, mini_snps, mini_probes, {(0, 0): (0.6, 0.1), (0, 1): (-0.6, 0.1)})
        mini_bfile = mini_dir / "reference"
        fam_lines = [f"F1 I{i + 1} 0 0 {1 if i % 2 == 0 else 2} -9" for i in range(8)]
        bim_lines = ["1 chr1_snpA 0 1000000 A G", "1 chr1_snpB 0 2500000 C T"]
        write_text(Path(str(mini_bfile) + ".fam"), fam_lines)
        write_text(Path(str(mini_bfile) + ".bim"), bim_lines)
        Path(str(mini_bfile) + ".bed").write_bytes(b"\x6c\x1b\x01" + bytes([0xF0, 0xFF, 0xF0, 0xFF]))
        mini_gwas = mini_dir / "gwas.ma"
        write_text(
            mini_gwas,
            [
                "SNP A1 A2 Freq b se p N",
                "chr1_snpA A G 0.25 0.3 0.05 1e-9 1000",
                "chr1_snpB C T 0.25 -0.3 0.05 1.5e-9 1000",
            ],
        )
        mini_list = mini_dir / "qtl.list"
        write_text(mini_list, [f"mini {mini_prefix} FALSE"])
        mini_sets = mini_dir / "sets.list"
        write_text(mini_sets, ["SETPROBE chr1_snpA chr1_snpB END"])
        mini_oracle = Oracle(mini_prefix, mini_gwas)

        self.fx = {
            "input_dir": input_dir,
            "gen_a": gen_a,
            "gwas_a": gen_a / "gwas.ma",
            "commented_gwas": commented_gwas,
            "bfile_a": gen_a / "reference",
            "prefix_a": prefix_a,
            "prefix_b": prefix_b,
            "bld_r_raw": bld_r_raw,
            "bld_r2_raw": bld_r2_raw,
            "bld_r_tree": bld_r_tree,
            "bld_r2_tree": bld_r2_tree,
            "list_multi": list_multi,
            "list_a": list_a,
            "list_b": list_b,
            "list_chrspec": list_chrspec,
            "oracle_a": oracle_a,
            "oracle_b": oracle_b,
            "manifest_a": manifest_a,
            "top1": top1,
            "top2": top2,
            "weak_target": weak_target,
            "probes_subset": probes_subset,
            "snps_subset": snps_subset,
            "exclude_probes": exclude_probes,
            "exclude_snps": exclude_snps,
            "single_probe": single_probe,
            "missing_snp_list": missing_snp_list,
            "set_file": set_file,
            "p1_snps": p1_snps,
            "p2_snps": p2_snps,
            "broad_genes": broad_genes,
            "narrow_genes": narrow_genes,
            "bad_chr_genes": bad_chr_genes,
            "bad_chr_set": bad_chr_set,
            "broad_low": broad_low,
            "broad_high": broad_high,
            "list_badfreq": list_badfreq,
            "bld_missing": missing_dir / "bld",
            "bld_zero_header": zero_dir / "bld",
            "bld_partial_header": partial_dir / "bld",
            "bld_broken_size": broken_dir / "bld",
            "mini_bfile": mini_bfile,
            "mini_gwas": mini_gwas,
            "mini_list": mini_list,
            "mini_sets": mini_sets,
            "mini_oracle": mini_oracle,
        }

    def _make_bld_tree(self, tree_dir, raw_prefix):
        tree_dir.mkdir()
        raw_prefix = Path(raw_prefix)
        for chrom in range(1, 23):
            os.symlink(str(raw_prefix) + ".esi", str(tree_dir / f"bld{chrom}.esi"))
            os.symlink(str(raw_prefix) + ".bld", str(tree_dir / f"bld{chrom}.bld"))
        return tree_dir / "bld"

    @staticmethod
    def _write_dense_besd(prefix, snps, probes, cells):
        prefix = Path(prefix)
        prefix.parent.mkdir(parents=True, exist_ok=True)
        esi_lines = [
            "\t".join(str(s[k]) for k in ("chr", "id", "gd", "bp", "a1", "a2")) + "\t" + format(s["freq"], ".10g")
            for s in snps
        ]
        epi_lines = ["\t".join(str(p[k]) for k in ("chr", "id", "gd", "bp", "gene", "orien")) for p in probes]
        write_text(Path(str(prefix) + ".esi"), esi_lines)
        write_text(Path(str(prefix) + ".epi"), epi_lines)
        header = [DENSE_FILE_TYPE_3, -9, len(snps), len(probes)] + [-9] * 12
        buffer = bytearray(struct.pack("=16i", *header))
        for probe_index in range(len(probes)):
            betas, ses = [], []
            for snp_index in range(len(snps)):
                beta, se = cells.get((probe_index, snp_index), (0.0, -9.0))
                betas.append(beta)
                ses.append(se)
            buffer += struct.pack(f"={2 * len(snps)}f", *(betas + ses))
        Path(str(prefix) + ".besd").write_bytes(buffer)

    # ------------------------------------------------------------------
    # Command helpers
    # ------------------------------------------------------------------
    def v2_args(self, fx, backend="bfile", index=1, list_path=None, gwas=None, extra=(), out="result"):
        args = [
            "--smr-multi",
            "--gwas-summary",
            str(gwas if gwas is not None else fx["gwas_a"]),
            "--beqtl-list",
            str(list_path if list_path is not None else fx["list_multi"]),
            "--beqtl-list-index",
            str(index),
            "--thread-num",
            "1",
            "--out",
            out,
        ]
        if backend == "bfile":
            args += ["--bfile", str(fx["bfile_a"])]
        elif backend == "bld":
            args += ["--bld", str(fx["bld_r_tree"])]
        elif backend == "bld_r2":
            args += ["--bld", str(fx["bld_r2_tree"])]
        elif backend == "custom_bld":
            args += ["--bld", str(extra[0])]
            extra = extra[1:]
        else:
            raise AssertionError(f"unknown backend {backend}")
        args += [str(item) for item in extra]
        return args

    def v1_args(self, fx, backend="bfile", prefix_key="prefix_a", list_name="main", extra=(), out="v1_result"):
        args = [
            "--smr-multi",
            "--gwas-summary",
            str(fx["gwas_a"]),
            "--beqtl-summary",
            str(fx[prefix_key]),
            "--thread-num",
            "1",
            "--out",
            out,
        ]
        if backend == "bfile":
            args += ["--bfile", str(fx["bfile_a"])]
        elif backend == "bld":
            args += ["--bld", str(fx["bld_r_raw"])]
        else:
            raise AssertionError(f"unknown v1 backend {backend}")
        args += [str(item) for item in extra]
        return args

    def output_prefix(self, cwd, out, qtl_name="main", chrom=1):
        return Path(cwd) / f"{out}_{qtl_name}_chr{chrom}"

    # ------------------------------------------------------------------
    # Validation helpers
    # ------------------------------------------------------------------
    def check_top_branch(
        self,
        cwd,
        out,
        oracle,
        active_ids,
        label,
        *,
        qtl_name="main",
        chrom=1,
        cis_kb=2000,
        expan_wind_kb=None,
        ref_snp=None,
        expected_probes=None,
        expect_heidi=None,
        expected_blocks=None,
        p_smr=5e-8,
        check_prbregion=True,
    ):
        prefix = self.output_prefix(cwd, out, qtl_name, chrom)
        rows = read_msmr(Path(str(prefix) + ".msmr"))
        blocks = parse_snps4msmr(Path(str(prefix) + ".snps4msmr.list"))
        prb = parse_prbregion(Path(str(prefix) + ".prbregion4msmr.list"))
        if expected_probes is not None:
            actual_probes = [row["probeID"] for row in rows]
            if actual_probes != list(expected_probes):
                raise AssertionError(f"{label}: probe order {actual_probes} != {list(expected_probes)}")
        if len(blocks) != len(rows):
            raise AssertionError(f"{label}: {len(blocks)} SNP blocks vs {len(rows)} rows")
        if [probe for probe, _ in blocks] != [row["probeID"] for row in rows]:
            raise AssertionError(f"{label}: SNP block probe order differs from rows")
        zmin = z_smr_threshold(p_smr)
        for row, (probe, snps) in zip(rows, blocks):
            if probe != row["probeID"]:
                raise AssertionError(f"{label}: block probe mismatch")
            if expected_blocks is not None and snps != expected_blocks.get(probe):
                raise AssertionError(f"{label}/{probe}: SNP block {snps} != oracle {expected_blocks.get(probe)}")
            if not snps:
                raise AssertionError(f"{label}/{probe}: empty SNP block")
            for sid in snps:
                if (probe, sid) not in oracle.cells:
                    raise AssertionError(f"{label}/{probe}: block SNP {sid} not in BESD")
                if oracle.esi_by_id[sid]["chr"] != oracle.epi_by_id[probe]["chr"]:
                    raise AssertionError(f"{label}/{probe}: block SNP {sid} not on probe chromosome")
                z = abs(oracle.probe_z(probe, sid))
                if z + 1e-9 < zmin:
                    raise AssertionError(f"{label}/{probe}: block SNP {sid} z={z} below p_smr threshold {zmin}")
            if ref_snp is None and row["topSNP"] not in snps:
                raise AssertionError(f"{label}/{probe}: topSNP {row['topSNP']} missing from block {snps}")
            if ref_snp is not None:
                expected_top = ref_snp
            else:
                candidates = oracle.cis_candidates(probe, active_ids, cis_kb)
                expected_top = oracle.top_snp(probe, candidates)
            oracle.validate_row(row, label, expected_top=expected_top, expect_heidi=expect_heidi)

        if check_prbregion:
            if rows:
                if len(prb) != len(rows):
                    raise AssertionError(f"{label}: prbregion rows {len(prb)} != {len(rows)}")
                for row, (chr_val, left, right, probename) in zip(rows, prb):
                    if probename != row["probeID"] or chr_val != int(row["ProbeChr"]):
                        raise AssertionError(f"{label}: prbregion metadata mismatch {probename}/{chr_val}")
                    candidates = oracle.cis_candidates(row["probeID"], active_ids, cis_kb)
                    if expan_wind_kb is not None:
                        top_bp = oracle.esi_by_id[row["topSNP"]]["bp"]
                        candidates = [
                            sid
                            for sid in candidates
                            if abs(oracle.esi_by_id[sid]["bp"] - top_bp) <= expan_wind_kb * 1000
                        ]
                    bps = [oracle.esi_by_id[sid]["bp"] for sid in candidates]
                    if not bps:
                        raise AssertionError(f"{label}/{row['probeID']}: no candidate SNPs for prbregion")
                    if (left, right) != (min(bps), max(bps)):
                        raise AssertionError(
                            f"{label}/{row['probeID']}: prbregion {(left, right)} != {(min(bps), max(bps))}"
                        )
            elif prb:
                raise AssertionError(f"{label}: unexpected prbregion rows for empty MSMR")
        else:
            if Path(str(prefix) + ".prbregion4msmr.list").read_text(encoding="utf-8") != "":
                raise AssertionError(f"{label}: expected empty prbregion list")
        return rows, blocks, prb

    def check_set_branch(
        self,
        cwd,
        out,
        oracle,
        active_ids,
        label,
        probe_sets,
        p_smr=5e-8,
        ld_multi_snp=1.0,
        expect_heidi=None,
        qtl_name="main",
    ):
        prefix = self.output_prefix(cwd, out, qtl_name)
        rows = read_msmr(Path(str(prefix) + ".msmr"))
        blocks = parse_snps4msmr(Path(str(prefix) + ".snps4msmr.list"))
        prb = parse_prbregion(Path(str(prefix) + ".prbregion4msmr.list"))
        expected_order = [probe for probe, _ in probe_sets if probe in oracle.epi_by_id]
        if [row["probeID"] for row in rows] != expected_order:
            raise AssertionError(f"{label}: set-row order {[r['probeID'] for r in rows]} != {expected_order}")
        if [probe for probe, _ in blocks] != expected_order:
            raise AssertionError(f"{label}: set-block order differs")
        zmin = z_smr_threshold(p_smr)
        for row, (probe, snps), (_, set_snps) in zip(rows, blocks, [item for item in probe_sets if item[0] in oracle.epi_by_id]):
            present = [sid for sid in set_snps if (probe, sid) in oracle.cells and sid in set(active_ids)]
            expected_block = [sid for sid in present if abs(oracle.probe_z(probe, sid)) >= zmin]
            if ld_multi_snp >= 1.0:
                if snps != expected_block:
                    raise AssertionError(f"{label}/{probe}: set block {snps} != oracle {expected_block}")
            else:
                if not set(snps).issubset(set(expected_block)):
                    raise AssertionError(f"{label}/{probe}: set block {snps} not subset of {expected_block}")
            zvals = [oracle.probe_z(probe, sid) for sid in present]
            expected_top = present[smr_max_abs_index(zvals)] if present else None
            oracle.validate_row(row, label, expected_top=expected_top, expect_heidi=expect_heidi)
        if prb:
            raise AssertionError(f"{label}: set/gene branch must write empty prbregion list")
        return rows, blocks

    def check_gene_branch(
        self,
        cwd,
        out,
        oracle,
        active_ids,
        label,
        gene_entries,
        *,
        expect_heidi=None,
        qtl_name="main",
        check_block_exact=False,
    ):
        prefix = self.output_prefix(cwd, out, qtl_name)
        rows = read_msmr(Path(str(prefix) + ".msmr"))
        blocks = parse_snps4msmr(Path(str(prefix) + ".snps4msmr.list"))
        prb = parse_prbregion(Path(str(prefix) + ".prbregion4msmr.list"))
        expected_order = [pid for pid, _, _ in gene_entries if pid in oracle.epi_by_id]
        if [row["probeID"] for row in rows] != expected_order:
            raise AssertionError(f"{label}: gene-row order {[r['probeID'] for r in rows]} != {expected_order}")
        if [probe for probe, _ in blocks] != expected_order:
            raise AssertionError(f"{label}: gene-block order differs")
        for row, (probe, snps), (pid, low, high) in zip(rows, blocks, [e for e in gene_entries if e[0] in oracle.epi_by_id]):
            bounds = (low, high)
            candidates = oracle.cis_candidates(probe, active_ids, 2000, bounds)
            expected_top = oracle.top_snp(probe, candidates) if candidates else None
            zmin = z_smr_threshold(5e-8)
            expected_all = [sid for sid in candidates if abs(oracle.probe_z(probe, sid)) >= zmin]
            if check_block_exact:
                if snps != expected_all:
                    raise AssertionError(f"{label}/{probe}: gene block {snps} != {expected_all}")
            else:
                if not set(snps).issubset(set(expected_all)) or row["topSNP"] not in snps:
                    raise AssertionError(f"{label}/{probe}: gene block {snps} not subset of {expected_all}")
            oracle.validate_row(row, label, expected_top=expected_top, expect_heidi=expect_heidi)
        if prb:
            raise AssertionError(f"{label}: set/gene branch must write empty prbregion list")
        return rows, blocks

    # ------------------------------------------------------------------
    # Positive scenario functions
    # ------------------------------------------------------------------
    def scenario_default_bfile(self, runner, cwd, fx):
        args = self.v2_args(fx, "bfile", out="result")
        res = runner.run(args, "v2")
        text = res.stdout + res.stderr
        if "Multiple-SNP SMR and HEIDI analyses completed." not in text:
            raise AssertionError("default v2: missing completion diagnostic")
        oracle = fx["oracle_a"]
        active = oracle.active_ids()
        expected_probes = oracle.epi_order
        self.check_top_branch(
            cwd,
            "result",
            oracle,
            active,
            "v2_default_bfile",
            expected_probes=expected_probes,
            expect_heidi=True,
        )
        for chrom in range(1, 23):
            prefix = self.output_prefix(cwd, "result", "main", chrom)
            for suffix in (".msmr", ".snps4msmr.list", ".prbregion4msmr.list"):
                path = Path(str(prefix) + suffix)
                if not path.is_file():
                    raise AssertionError(f"v2_default_bfile: missing chr{chrom} artifact {path.name}")
            compare_text_artifacts(
                self.output_prefix(cwd, "result", "main", 1),
                prefix,
                (".msmr", ".snps4msmr.list", ".prbregion4msmr.list"),
                f"v2_default_bfile chr1 vs chr{chrom}",
            )
        runner.run(self.v1_args(fx, "bfile", out="v1_result"), "v1")
        compare_text_artifacts(
            self.output_prefix(cwd, "result", "main", 1),
            Path(cwd) / "v1_result",
            (".msmr", ".snps4msmr.list", ".prbregion4msmr.list"),
            "v2_default_bfile vs v1",
        )

    def scenario_default_bld(self, runner, cwd, fx):
        res = runner.run(self.v2_args(fx, "bld", out="result"), "v2_bld")
        text = res.stdout + res.stderr
        if "Reading ld r from binary file" not in text:
            raise AssertionError("v2_default_bld: missing BLD r diagnostic")
        oracle = fx["oracle_a"]
        active = oracle.active_ids()
        self.check_top_branch(
            cwd, "result", oracle, active, "v2_default_bld", expect_heidi=True
        )
        runner.run(self.v2_args(fx, "bfile", out="result_bfile"), "v2_bfile")
        compare_text_artifacts(
            self.output_prefix(cwd, "result_bfile", "main", 1),
            self.output_prefix(cwd, "result", "main", 1),
            (".snps4msmr.list", ".prbregion4msmr.list"),
            "v2_default_bld vs bfile lists",
        )
        bld_rows = read_msmr(Path(str(self.output_prefix(cwd, "result", "main", 1)) + ".msmr"))
        bfile_rows = read_msmr(Path(str(self.output_prefix(cwd, "result_bfile", "main", 1)) + ".msmr"))
        compare_rows(bfile_rows, bld_rows, "v2_default_bld vs bfile", tol=5e-4)
        runner.run(self.v1_args(fx, "bld", out="v1_bld"), "v1_bld")
        compare_text_artifacts(
            self.output_prefix(cwd, "result", "main", 1),
            Path(cwd) / "v1_bld",
            (".msmr", ".snps4msmr.list", ".prbregion4msmr.list"),
            "v2_default_bld vs v1_bld",
        )

    def scenario_shared_bld_prefix(self, runner, cwd, fx):
        runner.run(
            self.v2_args(fx, "custom_bld", extra=[fx["bld_r_raw"]], out="result_shared"),
            "v2_shared_bld",
        )
        self.check_top_branch(cwd, "result_shared", fx["oracle_a"], fx["oracle_a"].active_ids(), "v2_shared_bld", expect_heidi=True)
        runner.run(self.v2_args(fx, "bld", out="result_tree"), "v2_tree_bld")
        compare_text_artifacts(
            self.output_prefix(cwd, "result_shared", "main", 1),
            self.output_prefix(cwd, "result_tree", "main", 1),
            (".msmr", ".snps4msmr.list", ".prbregion4msmr.list"),
            "v2 shared BLD prefix vs per-chromosome tree",
        )

    def scenario_bld_r2(self, runner, cwd, fx):
        res_r2 = runner.run(self.v2_args(fx, "bld_r2", out="result_r2"), "v2_bld_r2")
        if "Reading ld r-squared from binary file" not in (res_r2.stdout + res_r2.stderr):
            raise AssertionError("v2_bld_r2: missing BLD r2 diagnostic")
        runner.run(self.v2_args(fx, "bld", out="result_r"), "v2_bld_r")
        oracle = fx["oracle_a"]
        active = oracle.active_ids()
        self.check_top_branch(cwd, "result_r2", oracle, active, "v2_bld_r2", expect_heidi=True)
        compare_text_artifacts(
            self.output_prefix(cwd, "result_r", "main", 1),
            self.output_prefix(cwd, "result_r2", "main", 1),
            (".snps4msmr.list", ".prbregion4msmr.list"),
            "v2_bld_r2 vs r lists",
        )
        compare_rows(
            read_msmr(Path(str(self.output_prefix(cwd, "result_r", "main", 1)) + ".msmr")),
            read_msmr(Path(str(self.output_prefix(cwd, "result_r2", "main", 1)) + ".msmr")),
            "v2_bld_r2 vs r",
            tol=5e-4,
        )

    def scenario_eqtl_list_multi_entries(self, runner, cwd, fx):
        for index, qtl_name, oracle in ((1, "main", fx["oracle_a"]), (2, "alt", fx["oracle_b"])):
            out = f"result_idx{index}"
            runner.run(self.v2_args(fx, "bfile", index=index, out=out), f"v2_idx{index}")
            self.check_top_branch(
                cwd,
                out,
                oracle,
                oracle.active_ids(),
                f"v2_list_idx{index}",
                qtl_name=qtl_name,
                expect_heidi=True,
            )
            # Wrong qtl name must not exist.
            other = "alt" if qtl_name == "main" else "main"
            if self.output_prefix(cwd, out, other).with_suffix(".msmr").exists():
                raise AssertionError(f"v2_list_idx{index}: wrong qtl output exists")
            runner.run(self.v1_args(fx, "bfile", prefix_key=f"prefix_{'a' if index == 1 else 'b'}", out=f"v1_{index}"), f"v1_idx{index}")
            compare_text_artifacts(
                self.output_prefix(cwd, out, qtl_name, 1),
                Path(cwd) / f"v1_{index}",
                (".msmr", ".snps4msmr.list", ".prbregion4msmr.list"),
                f"v2_list_idx{index} vs v1",
            )
        if (Path(cwd) / "result_idx1_main_chr1.msmr").read_bytes() == (
            Path(cwd) / "result_idx2_alt_chr1.msmr"
        ).read_bytes():
            raise AssertionError("v2_list: index 1 and index 2 outputs unexpectedly equal")

    def scenario_eqtl_list_chr_specific(self, runner, cwd, fx):
        res = runner.run(self.v2_args(fx, "bfile", list_path=fx["list_chrspec"], out="result"), "v2_chrspec")
        text = res.stdout + res.stderr
        if "Error, exception: ERROR: can not open the file" not in text:
            raise AssertionError("v2_chrspec: missing per-chromosome exception diagnostic")
        if text.count("Error, exception:") != 20:
            raise AssertionError(f"v2_chrspec: expected 20 caught missing-chr exceptions, got {text.count('Error, exception:')}")
        for chrom, oracle, v1prefix in ((1, fx["oracle_a"], "prefix_a"), (2, fx["oracle_b"], "prefix_b")):
            out_prefix = self.output_prefix(cwd, "result", "chrspec", chrom)
            self.check_top_branch(
                cwd,
                "result",
                oracle,
                oracle.active_ids(),
                f"v2_chrspec_chr{chrom}",
                qtl_name="chrspec",
                chrom=chrom,
                expect_heidi=True,
            )
            runner.run(
                self.v1_args(fx, "bfile", prefix_key=v1prefix, out=f"v1_chr{chrom}"),
                f"v1_chr{chrom}",
            )
            compare_text_artifacts(
                out_prefix,
                Path(cwd) / f"v1_chr{chrom}",
                (".msmr", ".snps4msmr.list", ".prbregion4msmr.list"),
                f"v2_chrspec_chr{chrom} vs v1",
            )
        if self.output_prefix(cwd, "result", "chrspec", 3).with_suffix(".msmr").exists():
            raise AssertionError("v2_chrspec: unexpected chr3 output for missing per-chr BESD")

    def scenario_set_list(self, runner, cwd, fx):
        oracle = fx["oracle_a"]
        active = oracle.active_ids()
        extra = ["--set-list", str(fx["set_file"]), "--ld-multi-snp", "1"]
        res = runner.run(self.v2_args(fx, "bfile", extra=extra, out="result_bf"), "v2_set_bf")
        text = res.stdout + res.stderr
        if "GHOST_PROBE is not found in BESD file." not in text:
            raise AssertionError("v2_set_list: missing GHOST_PROBE warning")
        if "sets have been matched and included" not in text:
            raise AssertionError("v2_set_list: missing set-list summary")
        probe_sets = [("PROBE1", fx["p1_snps"]), ("PROBE2", fx["p2_snps"]), ("GHOST_PROBE", ["rs1000"])]
        self.check_set_branch(
            cwd,
            "result_bf",
            oracle,
            active,
            "v2_set_list_bfile",
            probe_sets,
            ld_multi_snp=1.0,
            expect_heidi=True,
            qtl_name="main",
        )
        runner.run(self.v1_args(fx, "bfile", extra=extra, out="v1_set"), "v1_set")
        compare_text_artifacts(
            self.output_prefix(cwd, "result_bf", "main", 1),
            Path(cwd) / "v1_set",
            (".msmr", ".snps4msmr.list", ".prbregion4msmr.list"),
            "v2_set_list_bfile vs v1",
        )
        # BLD backend with set-list + HEIDI (same semantic results within float32 tolerance).
        runner.run(self.v2_args(fx, "bld", extra=extra, out="result_bld"), "v2_set_bld")
        self.check_set_branch(
            cwd,
            "result_bld",
            oracle,
            active,
            "v2_set_list_bld",
            probe_sets,
            ld_multi_snp=1.0,
            expect_heidi=True,
            qtl_name="main",
        )
        compare_text_artifacts(
            self.output_prefix(cwd, "result_bf", "main", 1),
            self.output_prefix(cwd, "result_bld", "main", 1),
            (".snps4msmr.list",),
            "v2_set_list bf vs bld lists",
        )
        compare_rows(
            read_msmr(Path(str(self.output_prefix(cwd, "result_bf", "main", 1)) + ".msmr")),
            read_msmr(Path(str(self.output_prefix(cwd, "result_bld", "main", 1)) + ".msmr")),
            "v2_set_list bf vs bld",
            tol=5e-4,
        )
        runner.run(self.v1_args(fx, "bld", extra=extra, out="v1_set_bld"), "v1_set_bld")
        compare_text_artifacts(
            self.output_prefix(cwd, "result_bld", "main", 1),
            Path(cwd) / "v1_set_bld",
            (".msmr", ".snps4msmr.list", ".prbregion4msmr.list"),
            "v2_set_list_bld vs v1_bld",
        )

    def scenario_refsnp_set_list(self, runner, cwd, fx):
        target = fx["weak_target"]
        extra = ["--set-list", str(fx["set_file"]), "--target-snp", target, "--ld-multi-snp", "1"]
        for backend in ("bfile", "bld"):
            runner.run(self.v2_args(fx, backend, extra=extra, out=f"result_{backend}"), f"v2_set_target_{backend}")
            rows = read_msmr(Path(str(self.output_prefix(cwd, f"result_{backend}", "main", 1)) + ".msmr"))
            if not rows or any(row["topSNP"] != target for row in rows):
                raise AssertionError(f"v2_refsnp_set_list {backend}: missing rows or wrong target SNP")
            runner.run(self.v1_args(fx, backend, extra=extra, out=f"v1_{backend}"), f"v1_set_target_{backend}")
            compare_text_artifacts(
                self.output_prefix(cwd, f"result_{backend}", "main", 1),
                Path(cwd) / f"v1_{backend}",
                (".msmr", ".snps4msmr.list", ".prbregion4msmr.list"),
                f"v2_refsnp_set_list {backend} vs v1",
            )

    def scenario_set_list_heidi_skip(self, runner, cwd, fx):
        oracle = fx["oracle_a"]
        active = oracle.active_ids()
        extra = ["--set-list", str(fx["set_file"]), "--ld-multi-snp", "1", "--heidi-skip-thresh", "0"]
        res = runner.run(self.v2_args(fx, "bfile", extra=extra, out="result"), "v2_set_skip")
        if "skip HEIDI test for probe PROBE1" not in (res.stdout + res.stderr):
            raise AssertionError("v2_set_list_heidi_skip: missing skip diagnostic")
        probe_sets = [("PROBE1", fx["p1_snps"]), ("PROBE2", fx["p2_snps"]), ("GHOST_PROBE", ["rs1000"])]
        rows, _ = self.check_set_branch(
            cwd,
            "result",
            oracle,
            active,
            "v2_set_list_heidi_skip",
            probe_sets,
            ld_multi_snp=1.0,
            expect_heidi=False,
        )
        for row in rows:
            if row["nsnp_HEIDI"] != "NA":
                raise AssertionError("v2_set_list_heidi_skip: nsnp_HEIDI should be NA")
        runner.run(self.v1_args(fx, "bfile", extra=extra, out="v1_result"), "v1_set_skip")
        compare_text_artifacts(
            self.output_prefix(cwd, "result", "main", 1),
            Path(cwd) / "v1_result",
            (".msmr", ".snps4msmr.list", ".prbregion4msmr.list"),
            "v2_set_list_heidi_skip vs v1",
        )

    def scenario_gene_list_broad(self, runner, cwd, fx):
        oracle = fx["oracle_a"]
        active = oracle.active_ids()
        extra = ["--gene-list", str(fx["broad_genes"])]
        res = runner.run(self.v2_args(fx, "bfile", extra=extra, out="result_bf"), "v2_gene_bf")
        if "GHOST_PROBE is not found in BESD file." not in (res.stdout + res.stderr):
            raise AssertionError("v2_gene_list_broad: missing GHOST_PROBE warning")
        gene_entries = [
            ("PROBE1", fx["broad_low"], fx["broad_high"]),
            ("PROBE2", fx["broad_low"], fx["broad_high"]),
        ]
        self.check_gene_branch(
            cwd,
            "result_bf",
            oracle,
            active,
            "v2_gene_list_broad_bfile",
            gene_entries,
            expect_heidi=True,
        )
        runner.run(self.v1_args(fx, "bfile", extra=extra, out="v1_gene_bf"), "v1_gene_bf")
        compare_text_artifacts(
            self.output_prefix(cwd, "result_bf", "main", 1),
            Path(cwd) / "v1_gene_bf",
            (".msmr", ".snps4msmr.list", ".prbregion4msmr.list"),
            "v2_gene_list_broad_bfile vs v1",
        )
        runner.run(self.v2_args(fx, "bld", extra=extra, out="result_bld"), "v2_gene_bld")
        self.check_gene_branch(
            cwd,
            "result_bld",
            oracle,
            active,
            "v2_gene_list_broad_bld",
            gene_entries,
            expect_heidi=True,
        )
        compare_text_artifacts(
            self.output_prefix(cwd, "result_bf", "main", 1),
            self.output_prefix(cwd, "result_bld", "main", 1),
            (".snps4msmr.list",),
            "v2_gene_list_broad bf vs bld lists",
        )
        compare_rows(
            read_msmr(Path(str(self.output_prefix(cwd, "result_bf", "main", 1)) + ".msmr")),
            read_msmr(Path(str(self.output_prefix(cwd, "result_bld", "main", 1)) + ".msmr")),
            "v2_gene_list_broad bf vs bld",
            tol=5e-4,
        )

    def scenario_gene_list_narrow(self, runner, cwd, fx):
        oracle = fx["oracle_a"]
        active = oracle.active_ids()
        extra = ["--gene-list", str(fx["narrow_genes"])]
        runner.run(self.v2_args(fx, "bfile", extra=extra, out="result"), "v2_gene_narrow")
        gene_entries = [("PROBE1", 1024000, 1048000)]
        rows, _ = self.check_gene_branch(
            cwd,
            "result",
            oracle,
            active,
            "v2_gene_list_narrow_bfile",
            gene_entries,
            expect_heidi=True,
        )
        for row in rows:
            if int(row["topSNP_bp"]) < 1024000 or int(row["topSNP_bp"]) > 1048000:
                raise AssertionError("v2_gene_list_narrow: topSNP outside gene bounds")
        runner.run(self.v2_args(fx, "bld", extra=extra, out="result_bld"), "v2_gene_narrow_bld")
        self.check_gene_branch(
            cwd,
            "result_bld",
            oracle,
            active,
            "v2_gene_list_narrow_bld",
            gene_entries,
            expect_heidi=True,
        )
        compare_rows(
            rows,
            read_msmr(Path(str(self.output_prefix(cwd, "result_bld", "main", 1)) + ".msmr")),
            "v2_gene_list_narrow bf vs bld",
            tol=5e-4,
        )
        compare_text_artifacts(
            self.output_prefix(cwd, "result", "main", 1),
            self.output_prefix(cwd, "result_bld", "main", 1),
            (".snps4msmr.list", ".prbregion4msmr.list"),
            "v2_gene_list_narrow bf vs bld lists",
        )
        runner.run(self.v1_args(fx, "bfile", extra=extra, out="v1_result"), "v1_gene_narrow")
        compare_text_artifacts(
            self.output_prefix(cwd, "result", "main", 1),
            Path(cwd) / "v1_result",
            (".msmr", ".snps4msmr.list", ".prbregion4msmr.list"),
            "v2_gene_list_narrow vs v1",
        )

    def scenario_cis_wind(self, runner, cwd, fx):
        oracle = fx["oracle_a"]
        active = oracle.active_ids()
        extra = ["--cis-wind", "10"]
        res = runner.run(self.v2_args(fx, "bfile", extra=extra, out="result_bf"), "v2_cw_bf")
        if "--cis-wind 10 Kb" not in (res.stdout + res.stderr):
            raise AssertionError("v2_cis_wind: missing --cis-wind echo")
        self.check_top_branch(
            cwd,
            "result_bf",
            oracle,
            active,
            "v2_cis_wind_bfile",
            cis_kb=10,
            expect_heidi=None,
        )
        runner.run(self.v2_args(fx, "bld", extra=extra, out="result_bld"), "v2_cw_bld")
        self.check_top_branch(
            cwd,
            "result_bld",
            oracle,
            active,
            "v2_cis_wind_bld",
            cis_kb=10,
            expect_heidi=None,
        )
        compare_text_artifacts(
            self.output_prefix(cwd, "result_bf", "main", 1),
            self.output_prefix(cwd, "result_bld", "main", 1),
            (".snps4msmr.list", ".prbregion4msmr.list"),
            "v2_cis_wind bf vs bld lists",
        )
        compare_rows(
            read_msmr(Path(str(self.output_prefix(cwd, "result_bf", "main", 1)) + ".msmr")),
            read_msmr(Path(str(self.output_prefix(cwd, "result_bld", "main", 1)) + ".msmr")),
            "v2_cis_wind bf vs bld",
            tol=5e-4,
        )
        runner.run(self.v1_args(fx, "bfile", extra=extra, out="v1_bf"), "v1_cw_bf")
        compare_text_artifacts(
            self.output_prefix(cwd, "result_bf", "main", 1),
            Path(cwd) / "v1_bf",
            (".msmr", ".snps4msmr.list", ".prbregion4msmr.list"),
            "v2_cis_wind_bfile vs v1",
        )
        runner.run(self.v1_args(fx, "bld", extra=extra, out="v1_bld"), "v1_cw_bld")
        compare_text_artifacts(
            self.output_prefix(cwd, "result_bld", "main", 1),
            Path(cwd) / "v1_bld",
            (".msmr", ".snps4msmr.list", ".prbregion4msmr.list"),
            "v2_cis_wind_bld vs v1_bld",
        )

    def scenario_set_wind(self, runner, cwd, fx):
        oracle = fx["oracle_a"]
        active = oracle.active_ids()
        extra = ["--set-wind", "20", "--cis-wind", "5"]
        res = runner.run(self.v2_args(fx, "bfile", extra=extra, out="result_bf"), "v2_sw_bf")
        text = res.stdout + res.stderr
        if "Cis-region window size is extended to 20000Kb." not in text:
            raise AssertionError("v2_set_wind: missing cis-region extension diagnostic")
        self.check_top_branch(
            cwd,
            "result_bf",
            oracle,
            active,
            "v2_set_wind_bfile",
            cis_kb=20,
            expan_wind_kb=20,
            expect_heidi=None,
        )
        runner.run(self.v2_args(fx, "bld", extra=extra, out="result_bld"), "v2_sw_bld")
        self.check_top_branch(
            cwd,
            "result_bld",
            oracle,
            active,
            "v2_set_wind_bld",
            cis_kb=20,
            expan_wind_kb=20,
            expect_heidi=None,
        )
        compare_text_artifacts(
            self.output_prefix(cwd, "result_bf", "main", 1),
            self.output_prefix(cwd, "result_bld", "main", 1),
            (".snps4msmr.list", ".prbregion4msmr.list"),
            "v2_set_wind bf vs bld lists",
        )
        compare_rows(
            read_msmr(Path(str(self.output_prefix(cwd, "result_bf", "main", 1)) + ".msmr")),
            read_msmr(Path(str(self.output_prefix(cwd, "result_bld", "main", 1)) + ".msmr")),
            "v2_set_wind bf vs bld",
            tol=5e-4,
        )
        runner.run(self.v1_args(fx, "bfile", extra=extra, out="v1_bf"), "v1_sw_bf")
        compare_text_artifacts(
            self.output_prefix(cwd, "result_bf", "main", 1),
            Path(cwd) / "v1_bf",
            (".msmr", ".snps4msmr.list", ".prbregion4msmr.list"),
            "v2_set_wind_bfile vs v1",
        )

    def scenario_refsnp(self, runner, cwd, fx):
        oracle = fx["oracle_a"]
        active = oracle.active_ids()
        target = fx["weak_target"]
        extra = ["--target-snp", target]
        runner.run(self.v2_args(fx, "bfile", extra=extra, out="result_bf"), "v2_target_bf")
        rows_bf, blocks_bf, _ = self.check_top_branch(
            cwd,
            "result_bf",
            oracle,
            active,
            "v2_refsnp_bfile",
            ref_snp=target,
            expect_heidi=None,
        )
        runner.run(self.v2_args(fx, "bld", extra=extra, out="result_bld"), "v2_target_bld")
        rows_bld, _blocks_bld, _ = self.check_top_branch(
            cwd,
            "result_bld",
            oracle,
            active,
            "v2_refsnp_bld",
            ref_snp=target,
            expect_heidi=None,
        )
        compare_text_artifacts(
            self.output_prefix(cwd, "result_bf", "main", 1),
            self.output_prefix(cwd, "result_bld", "main", 1),
            (".snps4msmr.list", ".prbregion4msmr.list"),
            "v2_refsnp bf vs bld lists",
        )
        compare_rows(rows_bf, rows_bld, "v2_refsnp bf vs bld", tol=5e-4)
        # Set-based test uses the significant cis-eQTL SNPs, independent of refSNP choice:
        # its selected SNP lists and p_SMR_multi must match the default run.
        runner.run(self.v2_args(fx, "bfile", out="result_default"), "v2_default")
        default_rows = read_msmr(Path(str(self.output_prefix(cwd, "result_default", "main", 1)) + ".msmr"))
        default_blocks = parse_snps4msmr(Path(str(self.output_prefix(cwd, "result_default", "main", 1)) + ".snps4msmr.list"))
        default_map = {r["probeID"]: r for r in default_rows}
        for row in rows_bf:
            if row["topSNP"] != target:
                raise AssertionError(f"v2_refsnp: topSNP {row['topSNP']} != target {target}")
            assert_close(
                row["p_SMR_multi"],
                default_map[row["probeID"]]["p_SMR_multi"],
                f"v2_refsnp {row['probeID']} p_SMR_multi equals default",
                rel_tol=5e-4,
                abs_tol=1e-30,
            )
        if blocks_bf != default_blocks:
            raise AssertionError("v2_refsnp: .snps4msmr.list should equal default significant-SNP sets")
        runner.run(self.v1_args(fx, "bfile", extra=extra, out="v1_bf"), "v1_target_bf")
        compare_text_artifacts(
            self.output_prefix(cwd, "result_bf", "main", 1),
            Path(cwd) / "v1_bf",
            (".msmr", ".snps4msmr.list", ".prbregion4msmr.list"),
            "v2_refsnp_bfile vs v1",
        )
        runner.run(self.v1_args(fx, "bld", extra=extra, out="v1_bld"), "v1_target_bld")
        compare_text_artifacts(
            self.output_prefix(cwd, "result_bld", "main", 1),
            Path(cwd) / "v1_bld",
            (".msmr", ".snps4msmr.list", ".prbregion4msmr.list"),
            "v2_refsnp_bld vs v1_bld",
        )

    def scenario_refsnp_missing(self, runner, cwd, fx):
        oracle = fx["oracle_a"]
        res = runner.run(
            self.v2_args(fx, "bfile", extra=["--target-snp", "rsNO_SUCH_TARGET"], out="result"),
            "v2_missing_target",
        )
        text = res.stdout + res.stderr
        for probe in oracle.epi_order:
            expected_warning = f"WARNING: can't find target SNP rsNO_SUCH_TARGET for probe {probe}."
            if expected_warning not in text:
                raise AssertionError(f"v2_refsnp_missing: missing warning for {probe}")
        rows = read_msmr(Path(str(self.output_prefix(cwd, "result", "main", 1)) + ".msmr"))
        if rows:
            raise AssertionError("v2_refsnp_missing: expected header-only MSMR")
        if Path(str(self.output_prefix(cwd, "result", "main", 1)) + ".snps4msmr.list").read_text(encoding="utf-8") != "":
            raise AssertionError("v2_refsnp_missing: expected empty snps4msmr list")
        if Path(str(self.output_prefix(cwd, "result", "main", 1)) + ".prbregion4msmr.list").read_text(encoding="utf-8") != "":
            raise AssertionError("v2_refsnp_missing: expected empty prbregion list")
        runner.run(
            self.v1_args(fx, "bfile", extra=["--target-snp", "rsNO_SUCH_TARGET"], out="v1_result"),
            "v1_missing_target",
        )
        compare_text_artifacts(
            self.output_prefix(cwd, "result", "main", 1),
            Path(cwd) / "v1_result",
            (".msmr", ".snps4msmr.list", ".prbregion4msmr.list"),
            "v2_refsnp_missing vs v1",
        )

    def scenario_ld_multi_snp(self, runner, cwd, fx):
        oracle = fx["oracle_a"]
        active = oracle.active_ids()
        extra = ["--ld-multi-snp", "0.5"]
        runner.run(self.v2_args(fx, "bfile", extra=extra, out="result_bf"), "v2_ld_bf")
        rows_bf, blocks_bf, _ = self.check_top_branch(
            cwd, "result_bf", oracle, active, "v2_ld_multi_snp_bfile", expect_heidi=True
        )
        if not any(len(snps) > 1 for _, snps in blocks_bf):
            raise AssertionError("v2_ld_multi_snp: fixture should retain >1 SNP for at least one set")
        runner.run(self.v2_args(fx, "bld", extra=extra, out="result_bld"), "v2_ld_bld")
        rows_bld, _blocks_bld, _ = self.check_top_branch(
            cwd, "result_bld", oracle, active, "v2_ld_multi_snp_bld", expect_heidi=True
        )
        compare_text_artifacts(
            self.output_prefix(cwd, "result_bf", "main", 1),
            self.output_prefix(cwd, "result_bld", "main", 1),
            (".snps4msmr.list", ".prbregion4msmr.list"),
            "v2_ld_multi_snp bf vs bld lists",
        )
        compare_rows(rows_bf, rows_bld, "v2_ld_multi_snp bf vs bld", tol=5e-4)
        runner.run(self.v1_args(fx, "bfile", extra=extra, out="v1_bf"), "v1_ld_bf")
        compare_text_artifacts(
            self.output_prefix(cwd, "result_bf", "main", 1),
            Path(cwd) / "v1_bf",
            (".msmr", ".snps4msmr.list", ".prbregion4msmr.list"),
            "v2_ld_multi_snp_bfile vs v1",
        )
        runner.run(self.v1_args(fx, "bld", extra=extra, out="v1_bld"), "v1_ld_bld")
        compare_text_artifacts(
            self.output_prefix(cwd, "result_bld", "main", 1),
            Path(cwd) / "v1_bld",
            (".msmr", ".snps4msmr.list", ".prbregion4msmr.list"),
            "v2_ld_multi_snp_bld vs v1_bld",
        )

    def scenario_sample_overlap(self, runner, cwd, fx):
        oracle = fx["oracle_a"]
        active = oracle.active_ids()
        extra = ["--sample-overlap", "--pmecs", "0.1", "--mmecs", "5"]
        runner.run(self.v2_args(fx, "bfile", extra=extra, out="result_bf"), "v2_so_bf")
        rows_bf, _, _ = self.check_top_branch(
            cwd, "result_bf", oracle, active, "v2_sample_overlap_bfile", expect_heidi=True
        )
        runner.run(self.v2_args(fx, "bld", extra=extra, out="result_bld"), "v2_so_bld")
        rows_bld, _, _ = self.check_top_branch(
            cwd, "result_bld", oracle, active, "v2_sample_overlap_bld", expect_heidi=True
        )
        compare_text_artifacts(
            self.output_prefix(cwd, "result_bf", "main", 1),
            self.output_prefix(cwd, "result_bld", "main", 1),
            (".snps4msmr.list", ".prbregion4msmr.list"),
            "v2_sample_overlap bf vs bld lists",
        )
        compare_rows(rows_bf, rows_bld, "v2_sample_overlap bf vs bld", tol=5e-4)
        runner.run(self.v1_args(fx, "bfile", extra=extra, out="v1_bf"), "v1_so_bf")
        compare_text_artifacts(
            self.output_prefix(cwd, "result_bf", "main", 1),
            Path(cwd) / "v1_bf",
            (".msmr", ".snps4msmr.list", ".prbregion4msmr.list"),
            "v2_sample_overlap_bfile vs v1",
        )
        runner.run(self.v1_args(fx, "bfile", out="v1_default"), "v1_default")
        default_map = {
            r["probeID"]: r
            for r in read_msmr(Path(cwd) / "v1_default.msmr")
        }
        if not any(
            row["p_HEIDI"] != default_map[row["probeID"]]["p_HEIDI"] for row in rows_bf
        ):
            raise AssertionError("v2_sample_overlap: p_HEIDI did not change versus non-overlap run")

    def scenario_enable_gwas_comments(self, runner, cwd, fx):
        oracle = fx["oracle_a"]
        active = oracle.active_ids()
        extra_clean = ["--enable-gwas-comments"]
        res = runner.run(
            self.v2_args(fx, "bfile", gwas=fx["commented_gwas"], extra=extra_clean, out="result_cmt"),
            "v2_cmt_bf",
        )
        if "--enable-gwas-comments" not in (res.stdout + res.stderr):
            raise AssertionError("v2_enable_gwas_comments: missing flag echo")
        runner.run(self.v2_args(fx, "bfile", extra=extra_clean, out="result_clean"), "v2_clean_bf")
        self.check_top_branch(
            cwd, "result_cmt", oracle, active, "v2_comments_bfile", expect_heidi=True
        )
        compare_text_artifacts(
            self.output_prefix(cwd, "result_clean", "main", 1),
            self.output_prefix(cwd, "result_cmt", "main", 1),
            (".msmr", ".snps4msmr.list", ".prbregion4msmr.list"),
            "v2_comments vs clean bfile",
        )
        runner.run(
            self.v2_args(fx, "bld", gwas=fx["commented_gwas"], extra=extra_clean, out="result_cmt_bld"),
            "v2_cmt_bld",
        )
        runner.run(self.v2_args(fx, "bld", extra=extra_clean, out="result_clean_bld"), "v2_clean_bld")
        self.check_top_branch(
            cwd, "result_cmt_bld", oracle, active, "v2_comments_bld", expect_heidi=True
        )
        compare_text_artifacts(
            self.output_prefix(cwd, "result_clean_bld", "main", 1),
            self.output_prefix(cwd, "result_cmt_bld", "main", 1),
            (".msmr", ".snps4msmr.list", ".prbregion4msmr.list"),
            "v2_comments vs clean bld",
        )

    def scenario_maf_filter(self, runner, cwd, fx):
        oracle = fx["oracle_a"]
        active = oracle.active_ids(maf=0.2)
        extra = ["--maf", "0.2"]
        res = runner.run(self.v2_args(fx, "bfile", extra=extra, out="result_bf"), "v2_maf_bf")
        if "Pruning SNPs with MAF > 0.2" not in (res.stdout + res.stderr):
            raise AssertionError("v2_maf_filter: missing MAF pruning diagnostic")
        rows_bf, _, _ = self.check_top_branch(
            cwd, "result_bf", oracle, active, "v2_maf_filter_bfile", expect_heidi=None
        )
        for row in rows_bf:
            freq = oracle.esi_by_id[row["topSNP"]]["freq"]
            if not (0.2 < freq < 0.8):
                raise AssertionError("v2_maf_filter: topSNP failed MAF threshold")
        runner.run(self.v2_args(fx, "bld", extra=extra, out="result_bld"), "v2_maf_bld")
        rows_bld, _, _ = self.check_top_branch(
            cwd, "result_bld", oracle, active, "v2_maf_filter_bld", expect_heidi=None
        )
        compare_text_artifacts(
            self.output_prefix(cwd, "result_bf", "main", 1),
            self.output_prefix(cwd, "result_bld", "main", 1),
            (".snps4msmr.list", ".prbregion4msmr.list"),
            "v2_maf_filter bf vs bld lists",
        )
        compare_rows(rows_bf, rows_bld, "v2_maf_filter bf vs bld", tol=5e-4)
        runner.run(self.v1_args(fx, "bfile", extra=extra, out="v1_bf"), "v1_maf_bf")
        compare_text_artifacts(
            self.output_prefix(cwd, "result_bf", "main", 1),
            Path(cwd) / "v1_bf",
            (".msmr", ".snps4msmr.list", ".prbregion4msmr.list"),
            "v2_maf_filter_bfile vs v1",
        )

    def scenario_extract_exclude_lists(self, runner, cwd, fx):
        oracle = fx["oracle_a"]
        # 1) extract-probe + extract-snp on bfile and BLD.
        extra = ["--extract-probe", str(fx["probes_subset"]), "--extract-snp", str(fx["snps_subset"])]
        active = oracle.active_ids(snplst=[fx["top1"], fx["top2"]])
        expected_probes = [pid for pid in oracle.epi_order if pid in {"PROBE1", "PROBE3"}]
        runner.run(self.v2_args(fx, "bfile", extra=extra, out="result_ext_bf"), "v2_ext_bf")
        rows_bf, _, _ = self.check_top_branch(
            cwd,
            "result_ext_bf",
            oracle,
            active,
            "v2_extract_lists_bfile",
            expected_probes=expected_probes,
            expect_heidi=None,
        )
        runner.run(self.v1_args(fx, "bfile", extra=extra, out="v1_ext_bf"), "v1_ext_bf")
        compare_text_artifacts(
            self.output_prefix(cwd, "result_ext_bf", "main", 1),
            Path(cwd) / "v1_ext_bf",
            (".msmr", ".snps4msmr.list", ".prbregion4msmr.list"),
            "v2_extract_lists_bfile vs v1",
        )
        runner.run(self.v2_args(fx, "bld", extra=extra, out="result_ext_bld"), "v2_ext_bld")
        rows_bld, _, _ = self.check_top_branch(
            cwd,
            "result_ext_bld",
            oracle,
            active,
            "v2_extract_lists_bld",
            expected_probes=expected_probes,
            expect_heidi=None,
        )
        compare_text_artifacts(
            self.output_prefix(cwd, "result_ext_bf", "main", 1),
            self.output_prefix(cwd, "result_ext_bld", "main", 1),
            (".snps4msmr.list", ".prbregion4msmr.list"),
            "v2_extract_lists bf vs bld lists",
        )
        compare_rows(rows_bf, rows_bld, "v2_extract_lists bf vs bld", tol=5e-4)

        # 2) exclude-probe + exclude-snp on bfile and BLD.
        extra_excl = ["--exclude-probe", str(fx["exclude_probes"]), "--exclude-snp", str(fx["exclude_snps"])]
        active_excl = oracle.active_ids(excl_snplst=[fx["top1"]])
        expected_excl = [pid for pid in oracle.epi_order if pid != "PROBE2"]
        runner.run(self.v2_args(fx, "bfile", extra=extra_excl, out="result_excl_bf"), "v2_excl_bf")
        rows_ex_bf, _, _ = self.check_top_branch(
            cwd,
            "result_excl_bf",
            oracle,
            active_excl,
            "v2_exclude_lists_bfile",
            expected_probes=expected_excl,
            expect_heidi=None,
        )
        runner.run(self.v1_args(fx, "bfile", extra=extra_excl, out="v1_excl_bf"), "v1_excl_bf")
        compare_text_artifacts(
            self.output_prefix(cwd, "result_excl_bf", "main", 1),
            Path(cwd) / "v1_excl_bf",
            (".msmr", ".snps4msmr.list", ".prbregion4msmr.list"),
            "v2_exclude_lists_bfile vs v1",
        )
        runner.run(self.v2_args(fx, "bld", extra=extra_excl, out="result_excl_bld"), "v2_excl_bld")
        rows_ex_bld, _, _ = self.check_top_branch(
            cwd,
            "result_excl_bld",
            oracle,
            active_excl,
            "v2_exclude_lists_bld",
            expected_probes=expected_excl,
            expect_heidi=None,
        )
        compare_text_artifacts(
            self.output_prefix(cwd, "result_excl_bf", "main", 1),
            self.output_prefix(cwd, "result_excl_bld", "main", 1),
            (".snps4msmr.list", ".prbregion4msmr.list"),
            "v2_exclude_lists bf vs bld lists",
        )
        compare_rows(rows_ex_bf, rows_ex_bld, "v2_exclude_lists bf vs bld", tol=5e-4)
        for row in rows_ex_bf:
            if row["topSNP"] == fx["top1"] or row["probeID"] == "PROBE2":
                raise AssertionError("v2_exclude_lists: excluded probe/SNP leaked into output")

        # 3) --probe single probe selection.
        runner.run(self.v2_args(fx, "bfile", extra=["--probe", "PROBE1"], out="result_probe"), "v2_single_probe")
        self.check_top_branch(
            cwd,
            "result_probe",
            oracle,
            oracle.active_ids(),
            "v2_single_probe",
            expected_probes=["PROBE1"],
            expect_heidi=True,
        )

    def scenario_chr_filter(self, runner, cwd, fx):
        oracle = fx["oracle_a"]
        active = oracle.active_ids(chr_filter=1)
        extra = ["--chr", "1", "--probe-chr", "1"]
        runner.run(self.v2_args(fx, "bfile", extra=extra, out="result_bf"), "v2_chr_bf")
        rows_bf, _, _ = self.check_top_branch(
            cwd, "result_bf", oracle, active, "v2_chr_filter_bfile", expect_heidi=True
        )
        runner.run(self.v2_args(fx, "bld", extra=extra, out="result_bld"), "v2_chr_bld")
        rows_bld, _, _ = self.check_top_branch(
            cwd, "result_bld", oracle, active, "v2_chr_filter_bld", expect_heidi=True
        )
        compare_text_artifacts(
            self.output_prefix(cwd, "result_bf", "main", 1),
            self.output_prefix(cwd, "result_bld", "main", 1),
            (".snps4msmr.list", ".prbregion4msmr.list"),
            "v2_chr_filter bf vs bld lists",
        )
        compare_rows(rows_bf, rows_bld, "v2_chr_filter bf vs bld", tol=5e-4)
        runner.run(self.v1_args(fx, "bfile", extra=extra, out="v1_bf"), "v1_chr_bf")
        compare_text_artifacts(
            self.output_prefix(cwd, "result_bf", "main", 1),
            Path(cwd) / "v1_bf",
            (".msmr", ".snps4msmr.list", ".prbregion4msmr.list"),
            "v2_chr_filter_bfile vs v1",
        )

    def scenario_heidi_skip(self, runner, cwd, fx):
        oracle = fx["oracle_a"]
        active = oracle.active_ids()
        extra = ["--heidi-skip-thresh", "0"]
        res = runner.run(self.v2_args(fx, "bfile", extra=extra, out="result_bf"), "v2_hskip_bf")
        if "skip HEIDI test for probe" not in (res.stdout + res.stderr):
            raise AssertionError("v2_heidi_skip: missing skip diagnostic")
        rows_bf, _, _ = self.check_top_branch(
            cwd,
            "result_bf",
            oracle,
            active,
            "v2_heidi_skip_bfile",
            expect_heidi=False,
        )
        for row in rows_bf:
            if row["nsnp_HEIDI"] != "NA":
                raise AssertionError("v2_heidi_skip: nsnp_HEIDI should be NA")
        runner.run(self.v2_args(fx, "bld", extra=extra, out="result_bld"), "v2_hskip_bld")
        rows_bld, _, _ = self.check_top_branch(
            cwd,
            "result_bld",
            oracle,
            active,
            "v2_heidi_skip_bld",
            expect_heidi=False,
        )
        compare_rows(rows_bf, rows_bld, "v2_heidi_skip bf vs bld", tol=5e-4)
        runner.run(self.v1_args(fx, "bfile", extra=extra, out="v1_bf"), "v1_hskip_bf")
        compare_text_artifacts(
            self.output_prefix(cwd, "result_bf", "main", 1),
            Path(cwd) / "v1_bf",
            (".msmr", ".snps4msmr.list", ".prbregion4msmr.list"),
            "v2_heidi_skip_bfile vs v1",
        )

    def scenario_heidi_off(self, runner, cwd, fx):
        oracle = fx["oracle_a"]
        active = oracle.active_ids()
        extra = ["--heidi-off"]
        runner.run(self.v2_args(fx, "bfile", extra=extra, out="result_bf"), "v2_hoff_bf")
        rows_bf, _, _ = self.check_top_branch(
            cwd, "result_bf", oracle, active, "v2_heidi_off_bfile", expect_heidi=False
        )
        for row in rows_bf:
            if row["nsnp_HEIDI"] != "NA":
                raise AssertionError("v2_heidi_off: nsnp_HEIDI should be NA")
        runner.run(self.v2_args(fx, "bld", extra=extra, out="result_bld"), "v2_hoff_bld")
        rows_bld, _, _ = self.check_top_branch(
            cwd, "result_bld", oracle, active, "v2_heidi_off_bld", expect_heidi=False
        )
        compare_text_artifacts(
            self.output_prefix(cwd, "result_bf", "main", 1),
            self.output_prefix(cwd, "result_bld", "main", 1),
            (".snps4msmr.list", ".prbregion4msmr.list"),
            "v2_heidi_off bf vs bld lists",
        )
        compare_rows(rows_bf, rows_bld, "v2_heidi_off bf vs bld", tol=5e-4)
        runner.run(self.v1_args(fx, "bfile", extra=extra, out="v1_bf"), "v1_hoff_bf")
        compare_text_artifacts(
            self.output_prefix(cwd, "result_bf", "main", 1),
            Path(cwd) / "v1_bf",
            (".msmr", ".snps4msmr.list", ".prbregion4msmr.list"),
            "v2_heidi_off_bfile vs v1",
        )

    def scenario_no_probe_pass(self, runner, cwd, fx):
        extra = ["--peqtl-smr", "1e-60"]
        runner.run(self.v2_args(fx, "bfile", extra=extra, out="result"), "v2_nopass")
        prefix = self.output_prefix(cwd, "result", "main", 1)
        rows = read_msmr(Path(str(prefix) + ".msmr"))
        if rows:
            raise AssertionError("v2_no_probe_pass: expected no result rows")
        for suffix in (".snps4msmr.list", ".prbregion4msmr.list"):
            if Path(str(prefix) + suffix).read_text(encoding="utf-8") != "":
                raise AssertionError(f"v2_no_probe_pass: expected empty {suffix}")
        runner.run(self.v1_args(fx, "bfile", extra=extra, out="v1_result"), "v1_nopass")
        compare_text_artifacts(
            prefix,
            Path(cwd) / "v1_result",
            (".msmr", ".snps4msmr.list", ".prbregion4msmr.list"),
            "v2_no_probe_pass vs v1",
        )

    def scenario_mini_set_warning(self, runner, cwd, fx):
        args = [
            "--smr-multi",
            "--gwas-summary",
            str(fx["mini_gwas"]),
            "--beqtl-list",
            str(fx["mini_list"]),
            "--beqtl-list-index",
            "1",
            "--bfile",
            str(fx["mini_bfile"]),
            "--set-list",
            str(fx["mini_sets"]),
            "--ld-multi-snp",
            "1",
            "--thread-num",
            "1",
            "--out",
            "result",
        ]
        res = runner.run(args, "v2_mini")
        text = res.stdout + res.stderr
        if "WARNING: The size of at least one SNP set is over 1Mb." not in text:
            raise AssertionError("v2_mini_set_warning: missing >1Mb SNP-set warning")
        oracle = fx["mini_oracle"]
        active = oracle.active_ids()
        probe_sets = [("SETPROBE", ["chr1_snpA", "chr1_snpB"])]
        self.check_set_branch(
            cwd,
            "result",
            oracle,
            active,
            "v2_mini_set_warning",
            probe_sets,
            ld_multi_snp=1.0,
            expect_heidi=False,
            qtl_name="mini",
        )
        v1_args = [
            "--smr-multi",
            "--gwas-summary",
            str(fx["mini_gwas"]),
            "--beqtl-summary",
            str(Path(str(fx["mini_list"].parent / "mini_eqtl"))),
            "--bfile",
            str(fx["mini_bfile"]),
            "--set-list",
            str(fx["mini_sets"]),
            "--ld-multi-snp",
            "1",
            "--thread-num",
            "1",
            "--out",
            "v1_result",
        ]
        runner.run(v1_args, "v1_mini")
        compare_text_artifacts(
            self.output_prefix(cwd, "result", "mini", 1),
            Path(cwd) / "v1_result",
            (".msmr", ".snps4msmr.list", ".prbregion4msmr.list"),
            "v2_mini_set_warning vs v1",
        )

    # ------------------------------------------------------------------
    # Suite driver
    # ------------------------------------------------------------------
    def add_positive(self, name, func, reference_ok=True):
        self.positive_names.append((name, func, reference_ok))

    def add_negative(self, name, args_fn, diagnostic, expected_rc=1, check=None):
        self.negative_names.append((name, args_fn, diagnostic, expected_rc, check))

    def run(self):
        self.build_fixtures()
        positives = [
            ("v2_default_bfile", self.scenario_default_bfile, True),
            ("v2_default_bld", self.scenario_default_bld, True),
            ("v2_shared_bld_prefix", self.scenario_shared_bld_prefix, False),
            ("v2_bld_r2", self.scenario_bld_r2, True),
            ("v2_eqtl_list_multi_entries", self.scenario_eqtl_list_multi_entries, True),
            ("v2_eqtl_list_chr_specific", self.scenario_eqtl_list_chr_specific, True),
            ("v2_set_list_bfile_bld", self.scenario_set_list, False),
            ("v2_set_list_heidi_skip", self.scenario_set_list_heidi_skip, True),
            ("v2_gene_list_broad", self.scenario_gene_list_broad, False),
            ("v2_gene_list_narrow", self.scenario_gene_list_narrow, False),
            ("v2_cis_wind", self.scenario_cis_wind, True),
            ("v2_set_wind", self.scenario_set_wind, True),
            ("v2_refsnp", self.scenario_refsnp, True),
            ("v2_refsnp_set_list", self.scenario_refsnp_set_list, False),
            ("v2_refsnp_missing", self.scenario_refsnp_missing, True),
            ("v2_ld_multi_snp", self.scenario_ld_multi_snp, True),
            ("v2_sample_overlap", self.scenario_sample_overlap, True),
            ("v2_enable_gwas_comments", self.scenario_enable_gwas_comments, True),
            ("v2_maf_filter", self.scenario_maf_filter, True),
            ("v2_extract_exclude_lists", self.scenario_extract_exclude_lists, True),
            ("v2_chr_filter", self.scenario_chr_filter, True),
            ("v2_heidi_skip", self.scenario_heidi_skip, True),
            ("v2_heidi_off", self.scenario_heidi_off, True),
            ("v2_no_probe_pass", self.scenario_no_probe_pass, True),
            ("v2_mini_set_warning", self.scenario_mini_set_warning, True),
        ]
        for name, func, reference_ok in positives:
            cand_cwd = self.fresh_cwd("candidate", name)
            cand_runner = Runner(self.binary, self.logs_dir, "candidate", name, cand_cwd)
            func(cand_runner, cand_cwd, self.fx)
            cand_snapshot = snapshot_files(cand_cwd)
            if reference_ok and self.reference is not None:
                ref_cwd = self.fresh_cwd("reference", name)
                ref_runner = Runner(self.reference, self.logs_dir, "reference", name, ref_cwd)
                func(ref_runner, ref_cwd, self.fx)
                ref_snapshot = snapshot_files(ref_cwd)
                if set(cand_snapshot) != set(ref_snapshot):
                    raise AssertionError(
                        f"{name}: candidate/reference artifact sets differ: "
                        f"{sorted(cand_snapshot)} vs {sorted(ref_snapshot)}"
                    )
                for rel in sorted(cand_snapshot):
                    if cand_snapshot[rel] != ref_snapshot[rel]:
                        raise AssertionError(f"{name}: candidate differs from reference byte-for-byte: {rel}")
                self.reference_checked += 1

        fx = self.fx

        def v2_neg_args(extra=(), list_path=None, index=1, gwas=None, backend="bfile"):
            args = ["--smr-multi"]
            if gwas is not False:
                args += ["--gwas-summary", str(gwas if gwas is not None else fx["gwas_a"])]
            args += ["--beqtl-list", str(list_path if list_path is not None else fx["list_a"])]
            if index is not None:
                args += ["--beqtl-list-index", str(index)]
            if backend == "bfile":
                args += ["--bfile", str(fx["bfile_a"])]
            elif backend == "bld":
                args += ["--bld", str(fx["bld_r_tree"])]
            elif backend == "bld_missing":
                args += ["--bld", str(fx["bld_missing"])]
            elif backend == "bld_zero":
                args += ["--bld", str(fx["bld_zero_header"])]
            elif backend == "bld_partial":
                args += ["--bld", str(fx["bld_partial_header"])]
            elif backend == "bld_broken":
                args += ["--bld", str(fx["bld_broken_size"])]
            args += ["--thread-num", "1", "--out", "result", *[str(item) for item in extra]]
            return args

        negatives = [
            (
                "v2_missing_beqtl_list_index",
                lambda: v2_neg_args(index=None),
                "Error: please input eQTL list index for SMR analysis by the flag --beqtl-list-index.",
            ),
            (
                "v2_zero_beqtl_list_index",
                lambda: v2_neg_args(index=0),
                "Error: please input eQTL list index for SMR analysis by the flag --beqtl-list-index.",
            ),
            (
                "v2_missing_gwas",
                lambda: v2_neg_args(gwas=False),
                "Error: please input GWAS summary data for SMR analysis by the flag --gwas-summary.",
            ),
            (
                "v2_ld_min_above_ld_top",
                lambda: v2_neg_args(extra=["--ld-lower-limit", "0.9", "--ld-upper-limit", "0.1"]),
                "ERROR: --ld-min 0.900000 is larger than --ld-top 0.100000.",
            ),
            (
                "v1_missing_gwas",
                lambda: [
                    "--smr-multi",
                    "--beqtl-summary",
                    str(fx["prefix_a"]),
                    "--bfile",
                    str(fx["bfile_a"]),
                    "--thread-num",
                    "1",
                    "--out",
                    "result",
                ],
                "Error: please input GWAS summary data for SMR analysis by the flag --gwas-summary.",
            ),
            (
                "v1_ld_min_above_ld_top",
                lambda: [
                    "--smr-multi",
                    "--beqtl-summary",
                    str(fx["prefix_a"]),
                    "--bfile",
                    str(fx["bfile_a"]),
                    "--gwas-summary",
                    str(fx["gwas_a"]),
                    "--ld-lower-limit",
                    "0.9",
                    "--ld-upper-limit",
                    "0.1",
                    "--thread-num",
                    "1",
                    "--out",
                    "result",
                ],
                "ERROR: --ld-min 0.900000 is larger than --ld-top 0.100000.",
            ),
            (
                "v2_comments_without_flag",
                lambda: v2_neg_args(gwas=Path(fx["commented_gwas"])),
                "ERROR: column number is not correct in row 2!",
            ),
            (
                "v2_gene_list_wrong_chromosome",
                lambda: v2_neg_args(extra=["--gene-list", str(fx["bad_chr_genes"])]),
                "Error: Inconsistency of probe chromosome of probe PROBE1 in the BESD file and the set file.",
            ),
            (
                "v2_set_list_different_chromosomes",
                lambda: v2_neg_args(extra=["--set-list", str(fx["bad_chr_set"])]),
                "ERROR: SNPs from different chromosomes found in SNP set: BAD.",
            ),
            (
                "v2_bld_missing_file",
                lambda: v2_neg_args(backend="bld_missing"),
                "Error: can't open file",
            ),
            (
                "v2_bld_truncated_header",
                lambda: v2_neg_args(backend="bld_zero"),
                "read failed!",
            ),
            (
                "v2_bld_partial_header",
                lambda: v2_neg_args(backend="bld_partial"),
                "unexpected end of file or read error while reading uint64 data.",
            ),
            (
                "v2_bld_broken_size",
                lambda: v2_neg_args(backend="bld_broken"),
                "is broken!",
            ),
            (
                "v2_bld_no_snp_included",
                lambda: v2_neg_args(extra=["--extract-snp", str(fx["missing_snp_list"])], backend="bld"),
                "Error: no SNP included.",
            ),
            (
                "v2_freq_check_abort",
                lambda: v2_neg_args(list_path=fx["list_badfreq"]),
                "ERROR: the analysis stopped because more than",
            ),
            (
                "v2_output_open_error_snps4msmr",
                lambda: v2_neg_args(),
                "Open error result_main_chr1.snps4msmr.list",
            ),
            (
                "v2_output_open_error_prbregion",
                lambda: v2_neg_args(),
                "Open error result_main_chr1.prbregion4msmr.list",
            ),
            (
                "v2_output_open_error_msmr",
                lambda: v2_neg_args(),
                "Open error result_main_chr1.msmr",
            ),
        ]
        for name, args_fn, diagnostic in negatives:
            cwd = self.fresh_cwd("candidate_negative", name)
            if name == "v2_output_open_error_snps4msmr":
                (cwd / "result_main_chr1.snps4msmr.list").mkdir()
            elif name == "v2_output_open_error_prbregion":
                (cwd / "result_main_chr1.prbregion4msmr.list").mkdir()
            elif name == "v2_output_open_error_msmr":
                (cwd / "result_main_chr1.msmr").mkdir()
            runner = Runner(self.binary, self.logs_dir, "candidate_negative", name, cwd)
            res = runner.run(args_fn(), "neg", expected_rc=1)
            combined = res.stdout + res.stderr
            if diagnostic not in combined:
                raise AssertionError(
                    f"{name}: missing diagnostic {diagnostic!r}\n{combined[-3000:]}"
                )

        print(
            f"Multi-SNP SMR v2 regression passed: {len(positives)} positive, "
            f"{len(negatives)} negative scenarios."
        )
        if self.reference is not None:
            print(f"Reference byte comparison passed for {self.reference_checked} compatible positive scenarios.")
        else:
            print("Reference byte comparison skipped (no --reference / SMR_REFERENCE_BINARY given).")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--smr", required=True, type=Path)
    parser.add_argument("--work-dir", required=True, type=Path)
    parser.add_argument("--reference", type=Path, default=os.environ.get("SMR_REFERENCE_BINARY") or None)
    args = parser.parse_args()
    if not args.smr.is_file():
        raise AssertionError(f"SMR binary not found: {args.smr}")
    if args.reference is not None and not args.reference.is_file():
        raise AssertionError(f"Reference SMR binary not found: {args.reference}")
    suite = MultiV2Suite(args.smr, args.reference, args.work_dir)
    suite.run()


if __name__ == "__main__":
    main()
