#!/usr/bin/env python3
"""Import-reader and make_besd error-path regression tests.

Covers the text readers in src/data/besd/import.cpp for the SMR, PLINK,
GEMMA, BOLT, Merlin, Matrix-eQTL, fastQTL nominal/permu and QTLTools
nominal/permu file types (plain text and .gz), including malformed input,
missing/truncated inputs, corrupt gzip, allele/BIM/map errors, --geno-uni
inconsistencies and unwritable output paths.

Positive cases are decoded with an independent struct-level BESD parser and
checked against source-derived ESI/EPI rows and beta/SE expectations.  With
--reference (or SMR_REFERENCE_BINARY), compatible positive artifacts are
compared byte for byte.  Pre-existing bugs observed during these probes are
reported separately and are never asserted as correct behavior.
"""

import argparse
import gzip
import math
import os
import shutil
import struct
import subprocess
from pathlib import Path
from statistics import NormalDist

REPO_ROOT = Path(__file__).resolve().parent.parent
DENSE_FILE_TYPE_3 = 5
SPARSE_FILE_TYPE_3 = 3
RESERVED_UNITS = 16
NORMAL = NormalDist()

MAKE_BESD_FLAGS = {
    "smr": "--smr-format",
    "plink": "--plink-qassoc-format",
    "gemma": "--gemma-format",
    "bolt": "--bolt-assoc-format",
    "merlin": "--merlin-fastassoc-format",
}

MAKE_BESD_EXT = {
    "smr": ".esd",
    "plink": ".qassoc",
    "gemma": ".assoc.txt",
    "bolt": ".bolt",
    "merlin": ".fastassoc",
}

FMAT_FLAGS = {
    "mateqtl": "--matrix-eqtl-format",
    "fastn": "--fastqtl-nominal-format",
    "fastp": "--fastqtl-permu-format",
    "qtn": "--qtltools-nominal-format",
    "qtp": "--qtltools-permu-format",
}

MAKE_BESD_HEADERS = {
    "smr": "Chr SNP BP A1 A2 Freq Beta SE P",
    "plink": "CHR SNP BP NMISS BETA SE L95 U95 P",
    "gemma": "chr rs ps n_miss allele1 allele0 af beta se l_remle p_wald",
    "bolt": "SNP CHR BP GENPOS A1 A2 FREQ INFO BETA SE X P",
    "merlin": "CHR SNP A1 A2 FREQ X BETA SE Y Z P",
}

BASE_SNPS = [
    {
        "chr": "1",
        "id": "rs1",
        "bp": "1000",
        "a1": "A",
        "a2": "G",
        "freq": "0.30",
        "b": "0.20",
        "se": "0.05",
    },
    {
        "chr": "2",
        "id": "rs2",
        "bp": "2000",
        "a1": "C",
        "a2": "T",
        "freq": "0.40",
        "b": "-0.15",
        "se": "0.04",
    },
]

FIELD_INDEX = {
    "smr": {"chr": 0, "snp": 1, "bp": 2, "a1": 3, "a2": 4, "freq": 5, "beta": 6, "se": 7},
    "plink": {"chr": 0, "snp": 1, "bp": 2, "beta": 4, "se": 5},
    "gemma": {"chr": 0, "snp": 1, "bp": 2, "a1": 4, "a2": 5, "freq": 6, "beta": 7, "se": 8},
    "bolt": {"snp": 0, "chr": 1, "bp": 2, "a1": 4, "a2": 5, "freq": 6, "beta": 8, "se": 9},
    "merlin": {"chr": 0, "snp": 1, "a1": 2, "a2": 3, "freq": 4, "beta": 6, "se": 7},
}

FMAT_BASE = {
    "mateqtl": {
        "header": ["SNP gene beta t_stat p"],
        "row": "rs1 P1 0.2 4.0 0.01",
        "idx": {"snp": 0, "probe": 1, "beta": 2, "t": 3, "p": 4},
    },
    "fastn": {
        "header": [],
        "row": "P1 rs1 0 0.01 0.2",
        "idx": {"probe": 0, "snp": 1, "p": 3, "beta": 4},
    },
    "fastp": {
        "header": [],
        "row": "P1 1 1480 1520 + rs1 10 0.01 0.2 0.1 0.2",
        "idx": {"probe": 0, "snp": 5, "p": 7, "beta": 8},
    },
    "qtn": {
        "header": [],
        "row": "P1 1 1480 1520 + 10 0 rs1 1 990 1010 0.01 0.2 0.05",
        "idx": {"probe": 0, "snp": 7, "p": 11, "beta": 12},
    },
    "qtp": {
        "header": [],
        "row": "P1 1 1480 1520 + 10 0 rs1 1 990 1010 0.9 0.99 0.1 0.2 0.01 0.2 0.05 0.3",
        "idx": {"probe": 0, "snp": 7, "p": 15, "beta": 16},
    },
}


def assert_close(actual, expected, label, rel_tol=2e-5, abs_tol=1e-6):
    actual = float(actual)
    expected = float(expected)
    if not math.isclose(actual, expected, rel_tol=rel_tol, abs_tol=abs_tol):
        raise AssertionError(f"{label}: got {actual:.17g}, expected {expected:.17g}")


def lines_bytes(lines):
    if not lines:
        return b""
    return ("\n".join(lines) + "\n").encode("utf-8")


def write_file(path, lines=None, gz=False, raw_bytes=None):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    data = lines_bytes(lines) if raw_bytes is None else raw_bytes
    if gz:
        data = gzip.compress(data, mtime=0)
    path.write_bytes(data)
    return path


def gzip_bytes(lines):
    return gzip.compress(lines_bytes(lines), mtime=0)


def corrupt_gzip_bytes(lines):
    raw = gzip_bytes(lines)
    if len(raw) < 28:
        raise AssertionError("Fixture compressed stream is unexpectedly short")
    return raw[:15] + b"\xff" * 8 + raw[23:]


def default_bim_lines():
    return [f"{s['chr']} {s['id']} 0 {s['bp']} {s['a1']} {s['a2']}" for s in BASE_SNPS]


def default_map_lines():
    return [f"{s['chr']} {s['id']} {s['bp']}" for s in BASE_SNPS]


def field_value(row, key):
    value = row.get(key)
    return "NA" if value is None else str(value)


def format_row(fmt_key, row):
    if fmt_key == "smr":
        return (
            f"{field_value(row, 'chr')} {field_value(row, 'id')} {field_value(row, 'bp')} "
            f"{field_value(row, 'a1')} {field_value(row, 'a2')} {field_value(row, 'freq')} "
            f"{field_value(row, 'b')} {field_value(row, 'se')} 0.01"
        )
    if fmt_key == "plink":
        return (
            f"{field_value(row, 'chr')} {field_value(row, 'id')} {field_value(row, 'bp')} 200 "
            f"{field_value(row, 'b')} {field_value(row, 'se')} 0.0 0.0 0.01"
        )
    if fmt_key == "gemma":
        return (
            f"{field_value(row, 'chr')} {field_value(row, 'id')} {field_value(row, 'bp')} 0 "
            f"{field_value(row, 'a1')} {field_value(row, 'a2')} {field_value(row, 'freq')} "
            f"{field_value(row, 'b')} {field_value(row, 'se')} 1.1 0.01"
        )
    if fmt_key == "bolt":
        return (
            f"{field_value(row, 'id')} {field_value(row, 'chr')} {field_value(row, 'bp')} 0.1 "
            f"{field_value(row, 'a1')} {field_value(row, 'a2')} {field_value(row, 'freq')} 0.99 "
            f"{field_value(row, 'b')} {field_value(row, 'se')} 0.5 0.01"
        )
    if fmt_key == "merlin":
        return (
            f"{field_value(row, 'chr')} {field_value(row, 'id')} {field_value(row, 'a1')} "
            f"{field_value(row, 'a2')} {field_value(row, 'freq')} 0 {field_value(row, 'b')} "
            f"{field_value(row, 'se')} 1 2 0.01"
        )
    raise ValueError(fmt_key)


def base_lines(fmt_key, rows=None):
    rows = BASE_SNPS if rows is None else rows
    return [MAKE_BESD_HEADERS[fmt_key]] + [format_row(fmt_key, row) for row in rows]


def mutate_line(fmt_key, line, field, value):
    tokens = line.split()
    tokens[FIELD_INDEX[fmt_key][field]] = str(value)
    return " ".join(tokens)


def drop_last_token(line):
    return " ".join(line.split()[:-1])


def write_single_probe_case(
    input_dir,
    name,
    fmt_key,
    lines,
    gz=False,
    dense=True,
    geno_uni=False,
    side_lines=None,
    omit_side=False,
    raw_esd=None,
    probe_meta=None,
):
    case_dir = Path(input_dir) / name
    case_dir.mkdir(parents=True, exist_ok=True)
    ext = MAKE_BESD_EXT[fmt_key] + (".gz" if gz else "")
    esd_path = write_file(case_dir / f"P1{ext}", lines=lines, raw_bytes=raw_esd)

    side_arg = None
    side_path = None
    if fmt_key == "plink":
        bim_prefix = case_dir / f"{name}_bim"
        side_path = Path(str(bim_prefix) + ".bim")
        if not omit_side:
            write_file(side_path, side_lines or default_bim_lines())
        side_arg = str(bim_prefix)
    elif fmt_key == "merlin":
        side_path = case_dir / "P1.map"
        if not omit_side:
            write_file(side_path, side_lines or default_map_lines())
        side_arg = str(side_path)

    meta = {"chr": "1", "id": "P1", "bp": "1500", "gene": "GENE1", "orien": "+"}
    if probe_meta:
        meta.update(probe_meta)

    header = "Chr Probe GD BP Gene Orientation Path"
    if fmt_key in ("plink", "merlin"):
        header += " Bfile"
    flist_row = (
        f"{meta['chr']} {meta['id']} 0 {meta['bp']} {meta['gene']} {meta['orien']} {esd_path}"
    )
    if side_arg is not None:
        flist_row += f" {side_arg}"
    flist_path = write_file(case_dir / "flist.txt", [header, flist_row])

    args = [
        "--eqtl-flist",
        flist_path,
        MAKE_BESD_FLAGS[fmt_key],
        "--make-besd-dense" if dense else "--make-besd",
    ]
    if geno_uni:
        args.append("--geno-uni")
    return {
        "dir": case_dir,
        "esd": esd_path,
        "flist": flist_path,
        "side": side_path,
        "side_arg": side_arg,
        "args": args,
    }


def write_multi_probe_smr_case(input_dir, name, probes, dense=True, geno_uni=False):
    case_dir = Path(input_dir) / name
    case_dir.mkdir(parents=True, exist_ok=True)
    flist_lines = ["Chr Probe GD BP Gene Orientation Path"]
    for probe in probes:
        meta = probe["meta"]
        esd_path = write_file(case_dir / f"{meta['id']}.esd", probe["lines"])
        flist_lines.append(
            f"{meta['chr']} {meta['id']} 0 {meta['bp']} {meta['gene']} {meta['orien']} {esd_path}"
        )
    flist_path = write_file(case_dir / "flist.txt", flist_lines)
    args = [
        "--eqtl-flist",
        flist_path,
        "--smr-format",
        "--make-besd-dense" if dense else "--make-besd",
    ]
    if geno_uni:
        args.append("--geno-uni")
    return {"dir": case_dir, "flist": flist_path, "args": args}


def write_fmat_case(input_dir, name, kind, lines, gz=False, raw_bytes=None):
    case_dir = Path(input_dir) / name
    case_dir.mkdir(parents=True, exist_ok=True)
    suffix = ".txt.gz" if gz else ".txt"
    path = case_dir / f"in{suffix}"
    write_file(path, lines=lines, raw_bytes=raw_bytes)
    args = ["--eqtl-summary", path, FMAT_FLAGS[kind], "--make-besd"]
    return {"dir": case_dir, "path": path, "args": args}


def invoke(binary, arguments, log_path, timeout=20):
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
    command = [str(binary), *[str(item) for item in arguments]]
    result = subprocess.run(
        command,
        capture_output=True,
        text=True,
        env=environment,
        timeout=timeout,
        check=False,
    )
    log_path = Path(log_path)
    log_path.parent.mkdir(parents=True, exist_ok=True)
    log_path.write_text(
        "$ " + " ".join(command) + "\n" + result.stdout + result.stderr,
        encoding="utf-8",
    )
    return result


def parse_esi(prefix):
    rows = []
    for line in Path(f"{prefix}.esi").read_text(encoding="utf-8").splitlines():
        if not line.strip():
            continue
        fields = line.split()
        if len(fields) != 7:
            raise AssertionError(f"{prefix}.esi: expected 7 columns, got {len(fields)}: {line!r}")
        rows.append(fields)
    return rows


def parse_epi(prefix):
    rows = []
    for line in Path(f"{prefix}.epi").read_text(encoding="utf-8").splitlines():
        if not line.strip():
            continue
        fields = line.split()
        if len(fields) != 6:
            raise AssertionError(f"{prefix}.epi: expected 6 columns, got {len(fields)}: {line!r}")
        rows.append(fields)
    return rows


def decode_besd(prefix):
    prefix = Path(prefix)
    besd_path = prefix.with_suffix(".besd")
    data = besd_path.read_bytes()
    if len(data) < RESERVED_UNITS * 4:
        raise AssertionError(f"{prefix}: truncated BESD header ({len(data)} bytes)")
    header = struct.unpack_from("=16i", data, 0)
    file_type = header[0]
    if file_type not in (DENSE_FILE_TYPE_3, SPARSE_FILE_TYPE_3):
        raise AssertionError(f"{prefix}: unsupported BESD type {file_type}")
    if any(value != -9 for value in header[4:]):
        raise AssertionError(f"{prefix}: reserved header units are not -9: {header[4:]}")
    snp_count, probe_count = header[2], header[3]
    if snp_count < 0 or probe_count < 0:
        raise AssertionError(f"{prefix}: negative BESD dimensions {snp_count}x{probe_count}")
    cells = {}
    offset = RESERVED_UNITS * 4

    if file_type == DENSE_FILE_TYPE_3:
        expected_size = offset + probe_count * snp_count * 2 * 4
        if len(data) != expected_size:
            raise AssertionError(f"{prefix}: dense BESD size {len(data)} != {expected_size}")
        values = struct.unpack_from(f"={probe_count * snp_count * 2}f", data, offset)
        for probe in range(probe_count):
            base = probe * snp_count * 2
            for snp in range(snp_count):
                beta = values[base + snp]
                se = values[base + snp_count + snp]
                se_missing = abs(se + 9.0) < 1e-6
                beta_missing = abs(beta + 9.0) < 1e-6
                if se_missing:
                    if not beta_missing:
                        raise AssertionError(
                            f"{prefix}: dense missing cell ({probe},{snp}) has beta {beta} and SE {se}"
                        )
                    continue
                if beta_missing:
                    raise AssertionError(
                        f"{prefix}: dense cell ({probe},{snp}) has beta sentinel {beta} and SE {se}"
                    )
                cells[probe, snp] = (beta, se)
    else:
        value_count = struct.unpack_from("=Q", data, offset)[0]
        offset += 8
        column_count = probe_count * 2 + 1
        columns = struct.unpack_from(f"={column_count}Q", data, offset)
        offset += column_count * 8
        row_ids = struct.unpack_from(f"={value_count}I", data, offset)
        offset += value_count * 4
        values = struct.unpack_from(f"={value_count}f", data, offset)
        offset += value_count * 4
        if offset != len(data):
            raise AssertionError(f"{prefix}: sparse BESD trailing bytes ({len(data)} != {offset})")
        if columns[0] != 0 or columns[-1] != value_count:
            raise AssertionError(f"{prefix}: sparse column pointers do not span value_count")
        for probe in range(probe_count):
            beta_start, se_start, end = columns[2 * probe : 2 * probe + 3]
            if se_start - beta_start != end - se_start:
                raise AssertionError(f"{prefix}: probe {probe} beta/SE counts differ")
            beta_rows = row_ids[beta_start:se_start]
            se_rows = row_ids[se_start:end]
            if list(beta_rows) != list(se_rows):
                raise AssertionError(f"{prefix}: probe {probe} beta/SE row ids differ")
            if len(set(beta_rows)) != len(beta_rows):
                raise AssertionError(f"{prefix}: probe {probe} has duplicate row ids")
            for index in range(beta_start, se_start):
                snp = row_ids[index]
                if snp >= snp_count:
                    raise AssertionError(f"{prefix}: row id {snp} >= snp_count {snp_count}")
                se = values[se_start + (index - beta_start)]
                beta = values[index]
                if abs(se + 9.0) < 1e-6 or abs(beta + 9.0) < 1e-6:
                    raise AssertionError(f"{prefix}: sparse cell stores sentinel value")
                cells[probe, snp] = (beta, se)
    return {
        "type": file_type,
        "sample_size": header[1],
        "snp_count": snp_count,
        "probe_count": probe_count,
        "cells": cells,
    }


def verify_positive_output(prefix, expected, log_text, label):
    besd = decode_besd(prefix)
    if besd["type"] != expected["type"]:
        raise AssertionError(f"{label}: BESD type {besd['type']} != expected {expected['type']}")
    if besd["sample_size"] != -9:
        raise AssertionError(f"{label}: unexpected default sample size {besd['sample_size']}")

    esi_rows = parse_esi(prefix)
    epi_rows = parse_epi(prefix)
    if len(esi_rows) != besd["snp_count"] or len(epi_rows) != besd["probe_count"]:
        raise AssertionError(f"{label}: ESI/EPI row counts disagree with BESD header")
    if len(esi_rows) != len(expected["esi"]) or len(epi_rows) != len(expected["epi"]):
        raise AssertionError(
            f"{label}: expected {len(expected['esi'])} ESI / {len(expected['epi'])} EPI rows, "
            f"got {len(esi_rows)} / {len(epi_rows)}"
        )

    esi_ids = []
    for index, (row, expected_row) in enumerate(zip(esi_rows, expected["esi"])):
        chr_s, snp_id, bp_s, a1, a2, freq = expected_row
        if row[0] != str(chr_s) or row[1] != snp_id or row[2] != "0" or row[3] != str(bp_s):
            raise AssertionError(
                f"{label}: ESI row {index} {row[:4]} != expected "
                f"{[str(chr_s), snp_id, '0', str(bp_s)]}"
            )
        if row[4] != a1 or row[5] != a2:
            raise AssertionError(f"{label}: ESI row {index} alleles {row[4:6]} != {(a1, a2)}")
        if freq is None:
            if row[6].upper() != "NA":
                raise AssertionError(f"{label}: ESI row {index} expected NA frequency, got {row[6]}")
        else:
            assert_close(row[6], freq, f"{label} ESI frequency {snp_id}", rel_tol=1e-5, abs_tol=1e-6)
        esi_ids.append(snp_id)
    if len(set(esi_ids)) != len(esi_ids):
        raise AssertionError(f"{label}: duplicate SNP IDs in ESI")

    epi_ids = []
    for index, (row, expected_row) in enumerate(zip(epi_rows, expected["epi"])):
        chr_s, probe_id, bp_s, gene, orien = expected_row
        actual = (row[0], row[1], row[2], row[3], row[4], row[5])
        wanted = (str(chr_s), probe_id, "0", str(bp_s), gene, orien)
        if actual != wanted:
            raise AssertionError(f"{label}: EPI row {index} {actual} != expected {wanted}")
        epi_ids.append(probe_id)
    if len(set(epi_ids)) != len(epi_ids):
        raise AssertionError(f"{label}: duplicate probe IDs in EPI")

    cells_by_id = {}
    for (probe_index, snp_index), value in besd["cells"].items():
        key = (epi_ids[probe_index], esi_ids[snp_index])
        if key in cells_by_id:
            raise AssertionError(f"{label}: duplicate BESD cell {key}")
        cells_by_id[key] = value
    expected_cells = expected["cells"]
    if set(cells_by_id) != set(expected_cells):
        missing = sorted(set(expected_cells) - set(cells_by_id))
        extra = sorted(set(cells_by_id) - set(expected_cells))
        raise AssertionError(
            f"{label}: BESD cell set differs (got {len(cells_by_id)}, expected {len(expected_cells)}); "
            f"missing={missing[:5]}, extra={extra[:5]}"
        )
    for key, expectation in expected_cells.items():
        if len(expectation) == 3:
            exp_beta, exp_se, rel_tol = expectation
        else:
            exp_beta, exp_se = expectation
            rel_tol = 2e-5
        actual_beta, actual_se = cells_by_id[key]
        assert_close(actual_beta, exp_beta, f"{label} beta {key}", rel_tol=rel_tol, abs_tol=1e-6)
        assert_close(actual_se, exp_se, f"{label} SE {key}", rel_tol=rel_tol, abs_tol=1e-6)

    for text in expected.get("log_substrings", []):
        if text not in log_text:
            raise AssertionError(f"{label}: missing expected diagnostic text {text!r}")
    if expected.get("summary_expected") and not Path(f"{prefix}.summary").exists():
        raise AssertionError(f"{label}: expected .summary output")
    return besd


def adj_se_oracle(beta, p_value):
    if p_value == 0.0:
        p_value = 1e-300
    if p_value == 1.0:
        return 1e10
    if p_value <= 1e-20:
        low, high = 0.0, 40.0
        for _ in range(160):
            mid = (low + high) / 2.0
            if math.erfc(mid / math.sqrt(2.0)) > p_value:
                low = mid
            else:
                high = mid
        z = (low + high) / 2.0
    else:
        z = NORMAL.inv_cdf(1.0 - p_value / 2.0)
    return abs(beta) / z


def artifact_bytes(prefix):
    prefix = Path(prefix)
    result = {}
    for suffix in (".besd", ".esi", ".epi", ".summary"):
        path = Path(f"{prefix}{suffix}")
        if path.exists() and path.is_file():
            result[path.name] = path.read_bytes()
    return result


def prepare_collision(output_prefix, suffix):
    target = Path(f"{output_prefix}{suffix}")
    target.parent.mkdir(parents=True, exist_ok=True)
    if target.exists():
        if target.is_dir():
            shutil.rmtree(target)
        else:
            target.unlink()
    target.mkdir()


def add_negative(cases, name, args, expected, collision=None, expected_returncode=None, absent_outputs=()):
    cases.append(
        {
            "name": name,
            "args": args,
            "expected": expected,
            "collision": collision,
            "absent_outputs": tuple(absent_outputs),
        }
    )


# ---------------------------------------------------------------------------
# Negative fixture construction
# ---------------------------------------------------------------------------


def build_flist_negative_cases(input_dir, cases):
    header = "Chr Probe GD BP Gene Orientation Path"
    add_negative(
        cases,
        "flist_missing_file",
        [
            "--eqtl-flist",
            input_dir / "flist_missing_file" / "absent.txt",
            "--smr-format",
            "--make-besd-dense",
        ],
        ["ERROR: can not open the file", "absent.txt"],
    )

    def add_flist(name, lines, expected, raw_bytes=None):
        case_dir = input_dir / name
        path = write_file(case_dir / "flist.txt", lines=lines, raw_bytes=raw_bytes)
        add_negative(
            cases,
            name,
            ["--eqtl-flist", path, "--smr-format", "--make-besd-dense"],
            expected,
        )

    add_flist(
        "flist_empty_file",
        None,
        ["ERROR: the first row of the file", "flist_empty_file/flist.txt", "is empty"],
        raw_bytes=b"",
    )
    add_flist(
        "flist_blank_header",
        ["", "1 P1 0 1500 GENE1 + x.esd"],
        ["ERROR: the first row of the file", "flist_blank_header/flist.txt", "is empty"],
    )
    add_flist(
        "flist_bad_header",
        ["Foo Bar Baz Qux Quux Corge Grault"],
        ["should have headers that start with \"Chr\""],
    )
    add_flist(
        "flist_bad_columns",
        [header, "1 P1 0 1500 GENE1 +"],
        ["ERROR: column number is not correct in row 2", "probe name P1"],
    )
    add_flist(
        "flist_na_probe",
        [header, "1 NA 0 1500 GENE1 + p1.esd"],
        ["ERROR: probe name is missing in row 2."],
    )
    add_flist(
        "flist_na_chr",
        [header, "NA P1 0 1500 GENE1 + p1.esd"],
        ["ERROR: probe chromosome information or probe position information", "probe P1", "row 2"],
    )
    add_flist(
        "flist_na_bp",
        [header, "1 P1 0 NA GENE1 + p1.esd"],
        ["ERROR: probe chromosome information or probe position information", "probe P1", "row 2"],
    )
    add_flist(
        "flist_na_path",
        [header, "1 P1 0 1500 GENE1 + NA"],
        ["ERROR: ESD file path of probe P1 is missing in row 2."],
    )
    add_flist(
        "flist_multiple_positions",
        [header, "1 P1 0 1500 GENE1 + a.esd", "1 P1 0 1600 GENE1 + b.esd"],
        ["ERROR: probe P1 has multiple positions."],
    )
    add_flist(
        "flist_duplicate_path",
        [header, "1 P1 0 1500 GENE1 + same.esd", "1 P2 0 1600 GENE2 + same.esd"],
        ["ERROR: Duplicated ESD file name found for same.esd."],
    )


def build_make_besd_negative_cases(input_dir, cases):
    for fmt_key in ("smr", "plink", "gemma", "bolt", "merlin"):
        normal_rows = BASE_SNPS
        normal_lines = base_lines(fmt_key, normal_rows)
        row1 = normal_lines[1]
        row2 = normal_lines[2]

        def add_case(
            name,
            lines,
            expected,
            gz=False,
            dense=True,
            side_lines=None,
            omit_side=False,
            raw_esd=None,
            extra_args=None,
            collision=None,
            _fmt_key=fmt_key,
        ):
            fixture = write_single_probe_case(
                input_dir,
                name,
                _fmt_key,
                lines,
                gz=gz,
                dense=dense,
                side_lines=side_lines,
                omit_side=omit_side,
                raw_esd=raw_esd,
            )
            args = list(fixture["args"])
            if extra_args:
                args.extend(extra_args)
            add_negative(cases, name, args, expected, collision=collision)
            return fixture

        # Empty file / blank first row / wrong header.
        add_case(
            f"{fmt_key}_empty_file",
            None,
            ["ERROR: the first row of the file", str(input_dir / f"{fmt_key}_empty_file" / f"P1{MAKE_BESD_EXT[fmt_key]}"), "is empty"],
            raw_esd=b"",
        )
        add_case(
            f"{fmt_key}_blank_header",
            [""],
            ["ERROR: the first row of the file", f"{fmt_key}_blank_header", "is empty"],
        )
        expected_header = (
            ["ERROR: the headers of file", f"{fmt_key}_bad_header", 'should start with "SNP".']
            if fmt_key == "bolt"
            else ["ERROR: the headers of file", f"{fmt_key}_bad_header", 'should start with "Chr".']
        )
        add_case(
            f"{fmt_key}_bad_header",
            ["BAD HEADER FORMAT", row1],
            expected_header,
        )

        # Column count errors reachable in the appropriate reader.
        if fmt_key == "smr":
            expected_cols = ["ERROR: the number of columns is incorrect", "row 3"]
        else:
            expected_cols = ["ERROR: the number of columns is incorrect in row 3"]
        short_lines = [MAKE_BESD_HEADERS[fmt_key], row1, drop_last_token(row2)]
        add_case(f"{fmt_key}_short_columns_dense", short_lines, expected_cols)
        if fmt_key == "gemma":
            add_case(
                "gemma_short_columns_sparse_gz",
                short_lines,
                ["ERROR: column number is not correct in row 3"],
                gz=True,
                dense=False,
            )
        elif fmt_key in ("plink", "bolt"):
            add_case(
                f"{fmt_key}_short_columns_sparse_gz",
                short_lines,
                expected_cols,
                gz=True,
                dense=False,
            )

        # NA chromosome / SNP / BP fields.
        na_lines = {
            field: [MAKE_BESD_HEADERS[fmt_key], row1, mutate_line(fmt_key, row2, field, "NA")]
            for field in ("chr", "snp", "bp")
            if field in FIELD_INDEX[fmt_key]
        }
        if fmt_key == "smr":
            for field_name, lines in na_lines.items():
                add_case(
                    f"smr_na_{field_name}",
                    lines,
                    [
                        "ERROR: chromosome or SNP name or SNP position of row 3 can't be \"NA\"",
                        "esd file",
                    ],
                )
        elif fmt_key == "plink":
            add_case("plink_na_chr", na_lines["chr"], ["ERROR: chromosome", "can't be \"NA\"", "P1.qassoc"])
            add_case("plink_na_snp", na_lines["snp"], ["ERROR: SNP name", "can't be \"NA\"", "P1.qassoc"])
            add_case("plink_na_bp", na_lines["bp"], ['ERROR: SNP BP is "NA"', "P1.qassoc"])

        if fmt_key == "gemma":
            add_case(
                "gemma_na_chr",
                na_lines["chr"],
                ["ERROR: chromosome can't be \"NA\"", "P1.assoc.txt"],
            )
            add_case(
                "gemma_na_snp",
                na_lines["snp"],
                ["ERROR: SNP name can't be \"NA\"", "P1.assoc.txt"],
            )
            add_case(
                "gemma_na_bp",
                na_lines["bp"],
                ["ERROR: SNP position can't be \"NA\"", "P1.assoc.txt"],
            )
            add_case(
                "gemma_na_snp_gz",
                [MAKE_BESD_HEADERS["gemma"], row1, mutate_line("gemma", row2, "snp", "NA")],
                ["ERROR: SNP name can't be \"NA\"", "P1.assoc.txt.gz"],
                gz=True,
            )
        elif fmt_key == "bolt":
            add_case("bolt_na_snp", na_lines["snp"], ["ERROR: SNP name", "can't be \"NA\"", "P1.bolt"])
            add_case("bolt_na_chr", na_lines["chr"], ["ERROR: chromosome", "can't be \"NA\"", "P1.bolt"])
            add_case("bolt_na_bp", na_lines["bp"], ['ERROR: SNP position is "NA"', "P1.bolt"])
            add_case(
                "bolt_na_chr_gz",
                [MAKE_BESD_HEADERS["bolt"], row1, mutate_line("bolt", row2, "chr", "NA")],
                ["ERROR: chromosome", "can't be \"NA\"", "P1.bolt.gz"],
                gz=True,
            )
        elif fmt_key == "merlin":
            add_case("merlin_na_chr", na_lines["chr"], ["ERROR:", "chromosome", "can't be \"NA\"", "P1.fastassoc"])
            add_case("merlin_na_snp", na_lines["snp"], ["ERROR:", "SNP name", "can't be \"NA\"", "P1.fastassoc"])

        # Illegal allele frequency (formats that carry FREQ; PLINK gets it from BIM only).
        if fmt_key == "smr":
            bad_freq = [MAKE_BESD_HEADERS["smr"], row1, mutate_line("smr", row2, "freq", "1.5")]
            add_case("smr_bad_freq_dense", bad_freq, ["ERROR: allele frequency should be between 0 and 1 in row 3."])
            add_case(
                "smr_bad_freq_sparse",
                bad_freq,
                ["ERROR: freq should be between 0 and 1 in row 3."],
                dense=False,
            )
        elif fmt_key == "gemma":
            add_case(
                "gemma_bad_freq_dense",
                [MAKE_BESD_HEADERS["gemma"], row1, mutate_line("gemma", row2, "freq", "-0.2")],
                ["ERROR: freq should be between 0 and 1 in row 3."],
            )
            add_case(
                "gemma_bad_freq_sparse_gz",
                [MAKE_BESD_HEADERS["gemma"], row1, mutate_line("gemma", row2, "freq", "1.5")],
                ["ERROR: allele frequency should be between 0 and 1 in row 3."],
                gz=True,
                dense=False,
            )
        elif fmt_key == "bolt":
            add_case(
                "bolt_bad_freq_dense",
                [MAKE_BESD_HEADERS["bolt"], row1, mutate_line("bolt", row2, "freq", "0")],
                ["ERROR: Allele frequency should be between 0 and 1 in row 3."],
            )
            add_case(
                "bolt_bad_freq_sparse_gz",
                [MAKE_BESD_HEADERS["bolt"], row1, mutate_line("bolt", row2, "freq", "-0.2")],
                ["ERROR: allele frequency should be between 0 and 1 in row 3."],
                gz=True,
                dense=False,
            )
        elif fmt_key == "merlin":
            add_case(
                "merlin_bad_freq",
                [MAKE_BESD_HEADERS["merlin"], row1, mutate_line("merlin", row2, "freq", "1.5")],
                ["ERROR: allele frequency should be between 0 and 1 in file", "P1.fastassoc"],
            )

        # Missing data file and corrupt gzip.
        if fmt_key in ("smr", "plink", "gemma", "bolt"):
            missing_case = write_single_probe_case(
                input_dir, f"{fmt_key}_missing_data_file", fmt_key, normal_lines
            )
            missing_case["esd"].unlink()
            add_negative(
                cases,
                f"{fmt_key}_missing_data_file",
                missing_case["args"],
                ["Error: can not open the file", f"P1{MAKE_BESD_EXT[fmt_key]}"],
            )
        if fmt_key == "smr":
            missing_gz_case = write_single_probe_case(
                input_dir,
                "smr_missing_data_file_gz",
                "smr",
                normal_lines,
                gz=True,
            )
            missing_gz_case["esd"].unlink()
            add_negative(
                cases,
                "smr_missing_data_file_gz",
                missing_gz_case["args"],
                ["Couldn't open file", "P1.esd.gz"],
            )
        if fmt_key == "plink":
            missing_gz_case = write_single_probe_case(
                input_dir,
                "plink_missing_data_file_gz",
                "plink",
                normal_lines,
                gz=True,
            )
            missing_gz_case["esd"].unlink()
            add_negative(
                cases,
                "plink_missing_data_file_gz",
                missing_gz_case["args"],
                ["Couldn't open file", "P1.qassoc.gz"],
            )

        add_case(
            f"{fmt_key}_corrupt_gzip",
            None,
            ["ERROR: failed to read the gzip stream."],
            gz=True,
            raw_esd=corrupt_gzip_bytes(normal_lines),
        )

        # Side-file (BIM / Merlin map) errors.
        if fmt_key == "plink":
            add_case(
                "plink_missing_bim",
                normal_lines,
                ["can not open the file", f"plink_missing_bim/{'plink_missing_bim_bim.bim'}"],
                omit_side=True,
            )
            add_case(
                "plink_bim_missing_snp",
                normal_lines,
                ["ERROR: can not find SNP rs2 in the bim file", "plink_bim_missing_snp"],
                side_lines=default_bim_lines()[:-1],
            )
        if fmt_key == "merlin":
            add_case(
                "merlin_missing_map",
                normal_lines,
                ["can not open the file", "P1.map"],
                omit_side=True,
            )
            add_case(
                "merlin_map_missing_snp",
                normal_lines,
                ["ERROR: can not find SNP rs2 in the bim file", "P1.map"],
                side_lines=default_map_lines()[:-1],
            )

    # A .qassoc.gz cut exactly at a row boundary: zlib signals it only through
    # the stream state (Z_BUF_ERROR) and every line it hands back looks
    # complete, so the file must be rejected with the gzip read diagnostic
    # before any data file is written rather than silently converted.  The
    # .epi is written before any ESD file is read, so it is not checked.
    plink_raw = gzip_bytes(base_lines("plink"))
    plink_truncated = write_single_probe_case(
        input_dir,
        "plink_truncated_gz_dense",
        "plink",
        None,
        gz=True,
        dense=True,
        raw_esd=plink_raw[:-8],
    )
    add_negative(
        cases,
        "plink_truncated_gz_dense",
        plink_truncated["args"],
        ["ERROR: failed to read the gzip stream."],
        absent_outputs=(".besd", ".esi", ".summary"),
    )


def build_geno_uni_negative_cases(input_dir, cases):
    def probe_meta(pid, bp):
        return {"chr": "1", "id": pid, "bp": bp, "gene": f"GENE_{pid}", "orien": "+"}

    p1_rs1 = base_lines("smr", [dict(BASE_SNPS[0], chr="1", bp="1000")])
    p2_rs2 = base_lines("smr", [dict(BASE_SNPS[1], id="rs2", chr="1", bp="2000")])
    missing_fixture = write_multi_probe_smr_case(
        input_dir,
        "geno_uni_missing_snp",
        [
            {"meta": probe_meta("P1", "1500"), "lines": p1_rs1},
            {"meta": probe_meta("P2", "1600"), "lines": p2_rs2},
        ],
        dense=True,
        geno_uni=True,
    )
    add_negative(
        cases,
        "geno_uni_missing_snp",
        missing_fixture["args"],
        ['ERROR: SNP rs2 is not in output SNP set', "--geno-uni"],
    )

    mismatch_lines = base_lines(
        "smr",
        [dict(BASE_SNPS[0], chr="1", bp="1000", a1="A", a2="C")],
    )
    allele_fixture = write_multi_probe_smr_case(
        input_dir,
        "geno_uni_allele_mismatch",
        [
            {"meta": probe_meta("P1", "1500"), "lines": p1_rs1},
            {"meta": probe_meta("P2", "1600"), "lines": mismatch_lines},
        ],
        dense=True,
        geno_uni=True,
    )
    add_negative(
        cases,
        "geno_uni_allele_mismatch",
        allele_fixture["args"],
        ["ERROR: inconsistent allele pairs of SNP rs1 found", "Discrepant Allele pairs"],
    )

    allele_sparse_fixture = write_multi_probe_smr_case(
        input_dir,
        "geno_uni_allele_mismatch_sparse",
        [
            {"meta": probe_meta("P1", "1500"), "lines": p1_rs1},
            {"meta": probe_meta("P2", "1600"), "lines": mismatch_lines},
        ],
        dense=False,
        geno_uni=True,
    )
    add_negative(
        cases,
        "geno_uni_allele_mismatch_sparse",
        allele_sparse_fixture["args"],
        ["ERROR: inconsistent allele pairs of SNP rs1 found", "Discrepant Allele pairs"],
    )


def build_output_and_config_negative_cases(input_dir, cases):
    # make_besd configuration errors.
    add_negative(
        cases,
        "make_besd_missing_flist",
        ["--smr-format", "--make-besd-dense"],
        ["Error: please input eQTL file list by the flag --eqtl-flist."],
    )
    multi_fixture = write_single_probe_case(
        input_dir, "make_besd_multiple_formats", "smr", base_lines("smr")
    )
    add_negative(
        cases,
        "make_besd_multiple_formats",
        [
            "--eqtl-flist",
            multi_fixture["flist"],
            "--plink-qassoc-format",
            "--gemma-format",
            "--make-besd-dense",
        ],
        ["ERROR: please verify the file format flags. Only one flag can be specified."],
    )
    fmat_multi = write_fmat_case(
        input_dir, "make_besd_fmat_multiple_formats", "mateqtl", FMAT_BASE["mateqtl"]["header"] + [FMAT_BASE["mateqtl"]["row"]]
    )
    add_negative(
        cases,
        "make_besd_fmat_multiple_formats",
        [
            "--eqtl-summary",
            fmat_multi["path"],
            "--matrix-eqtl-format",
            "--fastqtl-nominal-format",
            "--make-besd",
        ],
        ["ERROR: Please specify only one file type."],
    )

    # Output path collisions (.besd/.epi/.esi are directories).
    smr_fixture = write_single_probe_case(
        input_dir, "smr_dense_besd_unwritable", "smr", base_lines("smr")
    )
    add_negative(
        cases,
        "smr_dense_besd_unwritable",
        smr_fixture["args"],
        ["ERROR: failed to open file", "smr_dense_besd_unwritable.besd"],
        collision="besd",
    )
    smr_sparse_fixture = write_single_probe_case(
        input_dir, "smr_sparse_besd_unwritable", "smr", base_lines("smr"), dense=False
    )
    add_negative(
        cases,
        "smr_sparse_besd_unwritable",
        smr_sparse_fixture["args"],
        ["ERROR: failed to open file", "smr_sparse_besd_unwritable.besd"],
        collision="besd",
    )

    lowsp_probes = []
    for idx in range(3):
        meta = {
            "chr": "1",
            "id": f"P{idx + 1}",
            "bp": str(1500 + idx * 1000),
            "gene": f"GENE{idx + 1}",
            "orien": "+",
        }
        lines = base_lines(
            "smr",
            [dict(BASE_SNPS[0], id=f"rs{idx + 1}", chr="1", bp=str(1000 + idx * 1000))],
        )
        lowsp_probes.append({"meta": meta, "lines": lines})
    lowsp_fixture = write_multi_probe_smr_case(
        input_dir, "smr_dense_lowsparsity_besd_unwritable", lowsp_probes, dense=True
    )
    add_negative(
        cases,
        "smr_dense_lowsparsity_besd_unwritable",
        lowsp_fixture["args"],
        ["ERROR: failed to open file", "smr_dense_lowsparsity_besd_unwritable.besd"],
        collision="besd",
    )

    epi_fixture = write_single_probe_case(
        input_dir, "smr_epi_unwritable", "smr", base_lines("smr")
    )
    add_negative(
        cases,
        "smr_epi_unwritable",
        epi_fixture["args"],
        ["ERROR: can not open the EPI file", "smr_epi_unwritable.epi"],
        collision="epi",
    )
    esi_fixture = write_single_probe_case(
        input_dir, "smr_esi_unwritable", "smr", base_lines("smr")
    )
    add_negative(
        cases,
        "smr_esi_unwritable",
        esi_fixture["args"],
        ["ERROR: can not open the ESI file to save!"],
        collision="esi",
    )

    fmat_dense_fixture = write_fmat_case(
        input_dir,
        "fmat_dense_besd_unwritable",
        "mateqtl",
        FMAT_BASE["mateqtl"]["header"] + [FMAT_BASE["mateqtl"]["row"]],
    )
    add_negative(
        cases,
        "fmat_dense_besd_unwritable",
        fmat_dense_fixture["args"],
        ["ERROR: failed to open file", "fmat_dense_besd_unwritable.besd"],
        collision="besd",
    )
    fmat_sparse_fixture = write_fmat_case(
        input_dir,
        "fmat_sparse_besd_unwritable",
        "fastn",
        [
            "P1 rs1 0 0.01 0.2",
            "P2 rs2 0 0.01 0.2",
            "P3 rs3 0 0.01 0.2",
        ],
    )
    add_negative(
        cases,
        "fmat_sparse_besd_unwritable",
        fmat_sparse_fixture["args"],
        ["ERROR: failed to open file", "fmat_sparse_besd_unwritable.besd"],
        collision="besd",
    )
    fmat_epi_fixture = write_fmat_case(
        input_dir, "fmat_epi_unwritable", "fastn", ["P1 rs1 0 0.01 0.2"]
    )
    add_negative(
        cases,
        "fmat_epi_unwritable",
        fmat_epi_fixture["args"],
        ["Error: can not open the EPI file", "fmat_epi_unwritable.epi", "to save!"],
        collision="epi",
    )
    fmat_esi_fixture = write_fmat_case(
        input_dir, "fmat_esi_unwritable", "fastn", ["P1 rs1 0 0.01 0.2"]
    )
    add_negative(
        cases,
        "fmat_esi_unwritable",
        fmat_esi_fixture["args"],
        ["Error: can not open the ESI file to save!"],
        collision="esi",
    )


def build_fmat_negative_cases(input_dir, cases):
    for kind in ("mateqtl", "fastn", "fastp", "qtn", "qtp"):
        spec = FMAT_BASE[kind]
        header = list(spec["header"])
        row = spec["row"]
        idx = spec["idx"]

        def add_case(name, lines, expected, gz=False, raw_bytes=None, absent_outputs=(), _kind=kind):
            fixture = write_fmat_case(input_dir, name, _kind, lines, gz=gz, raw_bytes=raw_bytes)
            add_negative(cases, name, fixture["args"], expected, absent_outputs=absent_outputs)

        # Wrong column count in a text row.
        add_case(
            f"fmat_{kind}_short_columns",
            header + [drop_last_token(row)],
            ["ERROR: the number of columns is incorrect in row 1."],
        )
        # Same column error read through a valid gzip stream.
        add_case(
            f"fmat_{kind}_short_columns_gz",
            header + [drop_last_token(row)],
            ["ERROR: the number of columns is incorrect in row 1."],
            gz=True,
        )
        if kind != "mateqtl":
            add_case(
                f"fmat_{kind}_blank_first_row",
                None,
                ["ERROR: the number of columns is incorrect in row 1."],
                raw_bytes=b"\n",
            )

        def mutate(field, value, _row=row, _idx=idx):
            tokens = _row.split()
            tokens[_idx[field]] = value
            return " ".join(tokens)

        add_case(
            f"fmat_{kind}_na_snp",
            header + [mutate("snp", "NA")],
            ['ERROR: the SNP name is "NA".'],
        )
        add_case(
            f"fmat_{kind}_na_probe",
            header + [mutate("probe", "NA")],
            ['ERROR: the probe name is "NA".'],
        )
        add_case(
            f"fmat_{kind}_negative_p",
            header + [mutate("p", "-0.01")],
            ["ERROR: p-value should be positive in row 2."],
        )

        # Truncated gzip streams.  zlib still hands back the partial last line
        # of a truncated stream, so the reader has to check the stream error
        # after every line: the file is rejected with the gzip read diagnostic
        # instead of parsing a fragment as a row, and no output is written.
        raw = gzip_bytes(header + [row])
        if kind == "qtp":
            truncated = raw[:40]
        else:
            truncated = raw[: len(raw) // 2]
        add_case(
            f"fmat_{kind}_corrupt_gzip",
            None,
            ["ERROR: failed to read the gzip stream."],
            gz=True,
            raw_bytes=truncated,
            absent_outputs=(".besd", ".esi", ".epi"),
        )

        if kind == "mateqtl":
            add_case(
                "fmat_mateqtl_bad_header",
                ["FOO gene beta t_stat p", row],
                ['ERROR: the headers of query file should start with "SNP".'],
            )
            add_case(
                "fmat_mateqtl_header_column_range",
                ["SNP gene beta t_stat p extra1 extra2 extra3", row],
                ["ERROR: the input file is not in Matrix eQTL output format."],
            )
            add_case(
                "fmat_mateqtl_t_stat_zero",
                header + ["rs1 P1 0.2 0 0.01"],
                ["ERROR: t-stat is 0 at row 2, which is invalid."],
            )
            add_case(
                "fmat_mateqtl_opposite_signs",
                header + ["rs1 P1 0.2 -4.0 0.01"],
                ["ERROR: beta and t-stat have opposite signs"],
            )
            add_case(
                "fmat_mateqtl_duplicate_record",
                header + [row, row],
                ["ERROR: duplicated records found"],
            )

    # Missing fmat text and gzip files.
    missing_plain = input_dir / "fmat_missing_plain" / "missing.txt"
    add_negative(
        cases,
        "fmat_missing_plain",
        [
            "--eqtl-summary",
            missing_plain,
            FMAT_FLAGS["fastn"],
            "--make-besd",
        ],
        ["ERROR: Can't open file", str(missing_plain)],
    )
    missing_gz = input_dir / "fmat_missing_gz" / "missing.txt.gz"
    add_negative(
        cases,
        "fmat_missing_gz",
        [
            "--eqtl-summary",
            missing_gz,
            FMAT_FLAGS["qtn"],
            "--make-besd",
        ],
        ["Couldn't open file", str(missing_gz)],
    )


# ---------------------------------------------------------------------------
# Positive fixture construction (independent oracle expectations)
# ---------------------------------------------------------------------------


def build_positive_cases(input_dir):
    cases = []

    def add_positive(case):
        cases.append(case)

    # SMR: X/Y chromosome mapping and NA frequency, plain and gz must match.
    smr_rows = [
        dict(BASE_SNPS[0], chr="X", id="rs1", bp="1000", freq="0.30", b="0.20", se="0.05"),
        dict(BASE_SNPS[1], chr="Y", id="rs2", bp="2000", freq=None, b="0.35", se="0.07"),
    ]
    smr_lines = base_lines("smr", smr_rows)
    smr_expected = {
        "type": DENSE_FILE_TYPE_3,
        "esi": [
            ("23", "rs1", "1000", "A", "G", 0.30),
            ("24", "rs2", "2000", "C", "T", None),
        ],
        "epi": [("23", "P1", "1500", "GENE1", "+")],
        "cells": {("P1", "rs1"): (0.20, 0.05), ("P1", "rs2"): (0.35, 0.07)},
    }
    for suffix, gz in (("plain", False), ("gz", True)):
        name = f"pos_smr_xy_nafreq_{suffix}"
        fixture = write_single_probe_case(
            input_dir,
            name,
            "smr",
            smr_lines,
            gz=gz,
            dense=True,
            probe_meta={"chr": "X"},
        )
        case = {
            "name": name,
            "args": fixture["args"],
            "expected": dict(smr_expected),
        }
        if suffix == "gz":
            case["byte_equal_to"] = "pos_smr_xy_nafreq_plain"
        add_positive(case)

    # PLINK sparse route, plain and gz, with a beta=NA row and BIM allele lookup.
    plink_rows = [
        dict(BASE_SNPS[0], chr="1", id="rs1", bp="1000", b="0.25", se="0.05"),
        dict(BASE_SNPS[1], chr="1", id="rs2", bp="2000", b=None, se="0.06"),
        {"chr": "1", "id": "rs3", "bp": "3000", "a1": "G", "a2": "A", "freq": None, "b": "-0.18", "se": "0.03"},
    ]
    plink_lines = base_lines("plink", plink_rows)
    plink_side = [
        "1 rs1 0 1000 A G",
        "1 rs2 0 2000 C T",
        "1 rs3 0 3000 G A",
    ]
    plink_expected = {
        "type": SPARSE_FILE_TYPE_3,
        "esi": [
            ("1", "rs1", "1000", "A", "G", None),
            ("1", "rs2", "2000", "C", "T", None),
            ("1", "rs3", "3000", "G", "A", None),
        ],
        "epi": [("1", "P1", "1500", "GENE1", "+")],
        "cells": {("P1", "rs1"): (0.25, 0.05), ("P1", "rs3"): (-0.18, 0.03)},
        "log_substrings": ["WARNING: this row is omitted because beta or SE is missing"],
        "summary_expected": True,
    }
    for suffix, gz in (("plain", False), ("gz", True)):
        name = f"pos_plink_sparse_na_{suffix}"
        fixture = write_single_probe_case(
            input_dir,
            name,
            "plink",
            plink_lines,
            gz=gz,
            dense=False,
            side_lines=plink_side,
        )
        case = {
            "name": name,
            "args": fixture["args"],
            "expected": dict(plink_expected),
        }
        if suffix == "gz":
            case["byte_equal_to"] = "pos_plink_sparse_na_plain"
        add_positive(case)

    # GEMMA dense gz, NA frequency and NA beta/SE row.
    gemma_lines = base_lines(
        "gemma",
        [
            dict(BASE_SNPS[0], chr="1", id="rs1", bp="1000", freq="0.30", b="0.20", se="0.05"),
            dict(BASE_SNPS[1], chr="1", id="rs2", bp="2000", freq=None, b=None, se=None),
        ],
    )
    gemma_fixture = write_single_probe_case(
        input_dir, "pos_gemma_dense_na_gz", "gemma", gemma_lines, gz=True, dense=True
    )
    add_positive(
        {
            "name": "pos_gemma_dense_na_gz",
            "args": gemma_fixture["args"],
            "expected": {
                "type": DENSE_FILE_TYPE_3,
                "esi": [
                    ("1", "rs1", "1000", "A", "G", 0.30),
                    ("1", "rs2", "2000", "C", "T", None),
                ],
                "epi": [("1", "P1", "1500", "GENE1", "+")],
                "cells": {("P1", "rs1"): (0.20, 0.05)},
                "log_substrings": ["WARNING: this row is omitted because beta or SE is missing"],
            },
        }
    )

    # BOLT dense gz with chromosome X mapping and mixed NA/finite frequencies.
    bolt_lines = base_lines(
        "bolt",
        [
            dict(BASE_SNPS[0], chr="X", id="rs1", bp="1000", freq=None, b="0.30", se="0.04"),
            dict(BASE_SNPS[1], chr="X", id="rs2", bp="2000", freq="0.45", b="-0.25", se="0.06"),
        ],
    )
    bolt_fixture = write_single_probe_case(
        input_dir,
        "pos_bolt_dense_xy_gz",
        "bolt",
        bolt_lines,
        gz=True,
        dense=True,
        probe_meta={"chr": "X"},
    )
    add_positive(
        {
            "name": "pos_bolt_dense_xy_gz",
            "args": bolt_fixture["args"],
            "expected": {
                "type": DENSE_FILE_TYPE_3,
                "esi": [
                    ("23", "rs1", "1000", "A", "G", None),
                    ("23", "rs2", "2000", "C", "T", 0.45),
                ],
                "epi": [("23", "P1", "1500", "GENE1", "+")],
                "cells": {
                    ("P1", "rs1"): (0.30, 0.04),
                    ("P1", "rs2"): (-0.25, 0.06),
                },
            },
        }
    )

    # Merlin dense gz with NA frequencies and NA beta/SE.  Frequencies stay NA
    # so this compatible positive is byte-identical across the reference binary.
    merlin_lines = base_lines(
        "merlin",
        [
            dict(BASE_SNPS[0], chr="1", id="rs1", bp="1000", freq=None, b="0.20", se="0.05"),
            dict(BASE_SNPS[1], chr="1", id="rs2", bp="2000", freq=None, b=None, se=None),
        ],
    )
    merlin_fixture = write_single_probe_case(
        input_dir,
        "pos_merlin_dense_na_gz",
        "merlin",
        merlin_lines,
        gz=True,
        dense=True,
        side_lines=["1 rs1 1000", "1 rs2 2000"],
    )
    add_positive(
        {
            "name": "pos_merlin_dense_na_gz",
            "args": merlin_fixture["args"],
            # The older baseline reference binary has the pre-fix inverted Merlin
            # frequency condition and rejects NA frequency, so this candidate
            # positive is verified by the oracle but excluded from reference bytes.
            "reference_compatible": False,
            "expected": {
                "type": DENSE_FILE_TYPE_3,
                "esi": [
                    ("1", "rs1", "1000", "A", "G", None),
                    ("1", "rs2", "2000", "C", "T", None),
                ],
                "epi": [("1", "P1", "1500", "GENE1", "+")],
                "cells": {("P1", "rs1"): (0.20, 0.05)},
                "log_substrings": ["WARNING: this row is omitted because beta or SE is missing"],
            },
        }
    )

    # Matrix-eQTL gz: valid row plus a row with NA t-stat (omitted with warning).
    mateqtl_lines = [
        "SNP gene beta t_stat p",
        "rs1 P1 0.4 2.0 0.01",
        "rs2 P1 -0.3 NA 0.02",
    ]
    mateqtl_fixture = write_fmat_case(input_dir, "pos_fmat_mateqtl_gz_tna", "mateqtl", mateqtl_lines, gz=True)
    add_positive(
        {
            "name": "pos_fmat_mateqtl_gz_tna",
            "args": mateqtl_fixture["args"],
            "expected": {
                "type": DENSE_FILE_TYPE_3,
                "esi": [("NA", "rs1", "NA", "NA", "NA", None)],
                "epi": [("NA", "P1", "NA", "NA", "NA")],
                "cells": {("P1", "rs1"): (0.4, 0.2)},
                "log_substrings": ["WARNING: the t_statpos of the SNP is missing"],
            },
        }
    )

    # fastQTL nominal gz: p=0 (min_p) and p=1 (1e10 SE) branches in adjSE.
    fastn_lines = ["P1 rs1 0 0 0.2", "P1 rs2 0 1 0.3"]
    fastn_fixture = write_fmat_case(input_dir, "pos_fmat_fastn_gz_p_edges", "fastn", fastn_lines, gz=True)
    add_positive(
        {
            "name": "pos_fmat_fastn_gz_p_edges",
            "args": fastn_fixture["args"],
            "expected": {
                "type": DENSE_FILE_TYPE_3,
                "esi": [
                    ("NA", "rs1", "NA", "NA", "NA", None),
                    ("NA", "rs2", "NA", "NA", "NA", None),
                ],
                "epi": [("NA", "P1", "NA", "NA", "NA")],
                "cells": {
                    ("P1", "rs1"): (0.2, adj_se_oracle(0.2, 0.0), 1e-4),
                    ("P1", "rs2"): (0.3, 1e10),
                },
            },
        }
    )

    # fastQTL permu plain: beta=NA row is skipped before SNP/probe registration.
    fastp_lines = [
        "P1 1 1480 1520 + rs1 10 0.01 0.2 0.1 0.2",
        "P1 1 1480 1520 + rs2 10 0.01 NA 0.1 0.2",
    ]
    fastp_fixture = write_fmat_case(input_dir, "pos_fmat_fastp_skip_na", "fastp", fastp_lines)
    add_positive(
        {
            "name": "pos_fmat_fastp_skip_na",
            "args": fastp_fixture["args"],
            "expected": {
                "type": DENSE_FILE_TYPE_3,
                "esi": [("NA", "rs1", "NA", "NA", "NA", None)],
                "epi": [("NA", "P1", "NA", "NA", "NA")],
                "cells": {("P1", "rs1"): (0.2, adj_se_oracle(0.2, 0.01))},
            },
        }
    )

    # QTLTools nominal plain: native coordinates, p=0, plus p=NA row skipped.
    qtn_lines = [
        "P1 1 1480 1520 + 10 0 rs1 1 990 1010 0 0.2 0.05",
        "P1 1 1480 1520 + 10 0 rs2 1 990 1010 NA 0.3 0.05",
    ]
    qtn_fixture = write_fmat_case(input_dir, "pos_fmat_qtn_coords_p0", "qtn", qtn_lines)
    add_positive(
        {
            "name": "pos_fmat_qtn_coords_p0",
            "args": qtn_fixture["args"],
            "expected": {
                "type": DENSE_FILE_TYPE_3,
                "esi": [("1", "rs1", "1000", "NA", "NA", None)],
                "epi": [("1", "P1", "1500", "NA", "+")],
                "cells": {("P1", "rs1"): (0.2, adj_se_oracle(0.2, 0.0), 1e-4)},
            },
        }
    )

    # QTLTools permu plain: chr-prefixed coordinates and p=1 with negative beta.
    qtp_lines = [
        "P1 chr1 1480 1520 + 10 0 rs1 chr1 990 1010 0.9 0.99 0.1 0.2 1 -0.4 0.05 0.3",
    ]
    qtp_fixture = write_fmat_case(input_dir, "pos_fmat_qtp_coords_p1", "qtp", qtp_lines)
    add_positive(
        {
            "name": "pos_fmat_qtp_coords_p1",
            "args": qtp_fixture["args"],
            "expected": {
                "type": DENSE_FILE_TYPE_3,
                "esi": [("1", "rs1", "1000", "NA", "NA", None)],
                "epi": [("1", "P1", "1500", "NA", "+")],
                "cells": {("P1", "rs1"): (-0.4, 1e10)},
            },
        }
    )

    return cases


# ---------------------------------------------------------------------------
# Execution
# ---------------------------------------------------------------------------


def run_negative_cases(binary, cases, out_dir, log_dir):
    for case in cases:
        prefix = Path(out_dir) / case["name"]
        prefix.parent.mkdir(parents=True, exist_ok=True)
        if case.get("collision"):
            prepare_collision(prefix, "." + case["collision"])
        result = invoke(
            binary,
            [*case["args"], "--out", prefix],
            Path(log_dir) / f"{case['name']}.log",
            timeout=case.get("timeout", 20),
        )
        log_text = (Path(log_dir) / f"{case['name']}.log").read_text(encoding="utf-8")
        if result.returncode == 0:
            raise AssertionError(
                f"Negative case {case['name']} exited 0 unexpectedly.\nLog tail:\n{log_text[-2000:]}"
            )
        for expected in case["expected"]:
            if expected not in log_text:
                raise AssertionError(
                    f"Negative case {case['name']} missing diagnostic substring {expected!r}.\n"
                    f"Log tail:\n{log_text[-2500:]}"
                )
        for suffix in case.get("absent_outputs", ()):
            if Path(f"{prefix}{suffix}").exists():
                raise AssertionError(
                    f"Negative case {case['name']} wrote {suffix} despite failing.\n"
                    f"Log tail:\n{log_text[-2000:]}"
                )
    return len(cases)


def run_positive_cases(binary, cases, out_dir, log_dir):
    artifacts = {}
    for case in cases:
        prefix = Path(out_dir) / case["name"]
        prefix.parent.mkdir(parents=True, exist_ok=True)
        log_path = Path(log_dir) / f"{case['name']}.log"
        result = invoke(binary, [*case["args"], "--out", prefix], log_path, timeout=30)
        log_text = log_path.read_text(encoding="utf-8")
        if result.returncode != 0:
            raise AssertionError(
                f"Positive case {case['name']} exited {result.returncode}.\nLog tail:\n{log_text[-2500:]}"
            )
        verify_positive_output(prefix, case["expected"], log_text, case["name"])
        for name, data in artifact_bytes(prefix).items():
            artifact_key = f"{case['name']}/{name}"
            if artifact_key in artifacts:
                raise AssertionError(f"Duplicate positive artifact key {artifact_key}")
            artifacts[artifact_key] = data
    for case in cases:
        target = case.get("byte_equal_to")
        if not target:
            continue
        for suffix in (".besd", ".esi", ".epi", ".summary"):
            left = Path(out_dir) / f"{case['name']}{suffix}"
            right = Path(out_dir) / f"{target}{suffix}"
            if left.exists() != right.exists():
                raise AssertionError(
                    f"{case['name']}: {suffix} presence differs from {target}"
                )
            if left.exists() and left.read_bytes() != right.read_bytes():
                raise AssertionError(
                    f"{case['name']}: {suffix} is not byte-identical to {target}"
                )
    return artifacts


# ---------------------------------------------------------------------------
# Known pre-existing issues: observed and reported, never asserted as correct
# ---------------------------------------------------------------------------


def probe_known_issues(binary, input_dir, work_dir, log_dir):
    findings = []

    def record(issue_id, observed, summary):
        findings.append((issue_id, observed, summary))

    def run_probe(issue_id, args, timeout=3.0):
        prefix = Path(work_dir) / "findings" / "out" / issue_id
        prefix.parent.mkdir(parents=True, exist_ok=True)
        log_path = Path(log_dir) / f"finding_{issue_id}.log"
        log_path.parent.mkdir(parents=True, exist_ok=True)
        environment = os.environ.copy()
        environment.update(
            {
                "OMP_NUM_THREADS": "1",
                "OMP_DYNAMIC": "FALSE",
                "MKL_NUM_THREADS": "1",
                "MKL_DYNAMIC": "FALSE",
                "OPENBLAS_NUM_THREADS": "1",
            }
        )
        command = [str(binary), *[str(a) for a in args], "--out", str(prefix)]
        try:
            result = subprocess.run(
                command,
                capture_output=True,
                text=True,
                env=environment,
                timeout=timeout,
                check=False,
            )
            log_text = result.stdout + result.stderr
            log_path.write_text(
                "$ " + " ".join(command) + "\n" + log_text,
                encoding="utf-8",
            )
            return result.returncode, log_text, prefix
        except subprocess.TimeoutExpired as timeout_error:
            output = timeout_error.stdout or ""
            if isinstance(output, bytes):
                output = output.decode("utf-8", errors="replace")
            err = timeout_error.stderr or ""
            if isinstance(err, bytes):
                err = err.decode("utf-8", errors="replace")
            log_path.write_text(
                "$ " + " ".join(command) + "\n[timed out]\n" + output + err,
                encoding="utf-8",
            )
            return "timeout", output + err, prefix

    # 1. --geno-uni accepts same SNP ID at different BP without a diagnostic.
    meta1 = {"chr": "1", "id": "P1", "bp": "1500", "gene": "GENE1", "orien": "+"}
    meta2 = {"chr": "1", "id": "P2", "bp": "1600", "gene": "GENE2", "orien": "+"}
    lines_bp1 = base_lines("smr", [dict(BASE_SNPS[0], chr="1", bp="1000")])
    lines_bp2 = base_lines("smr", [dict(BASE_SNPS[0], chr="1", bp="2000")])
    fixture = write_multi_probe_smr_case(
        input_dir / "findings",
        "geno_uni_bp_mismatch",
        [
            {"meta": meta1, "lines": lines_bp1},
            {"meta": meta2, "lines": lines_bp2},
        ],
        dense=True,
        geno_uni=True,
    )
    rc, text, prefix = run_probe("geno_uni_bp_mismatch", fixture["args"])
    observed = rc == 0 and Path(f"{prefix}.besd").exists()
    record(
        "geno_uni_position_mismatch_accepted",
        observed,
        "same SNP id with different BP under --geno-uni is accepted "
        f"(rc={rc}); expected a nonzero inconsistency diagnostic"
        if observed
        else f"not reproduced (rc={rc})",
    )

    # 2. Headerless fmat empty 0-byte input silently writes an empty BESD.
    fastn_empty = write_fmat_case(
        input_dir / "findings", "fmat_headerless_empty", "fastn", None, raw_bytes=b""
    )
    rc, text, prefix = run_probe("fmat_headerless_empty", fastn_empty["args"])
    observed = rc == 0 and Path(f"{prefix}.besd").exists()
    if rc == 0 or "No data retained for analysis" not in text:
        raise AssertionError(f"Empty fmat input was not rejected explicitly: rc={rc}\n{text[-2000:]}")
    record(
        "fmat_headerless_empty_input_silent_success",
        observed,
        "0-byte headerless fmat input exits 0 and writes an empty BESD instead of rejecting the file"
        if observed
        else f"not reproduced (rc={rc})",
    )

    # 3. Matrix-eQTL blank header line crashes instead of producing a diagnostic.
    mateqtl_blank = write_fmat_case(
        input_dir / "findings", "fmat_mateqtl_blank_header", "mateqtl", None, raw_bytes=b"\n"
    )
    rc, text, prefix = run_probe("fmat_mateqtl_blank_header", mateqtl_blank["args"])
    observed = rc == "timeout" or (isinstance(rc, int) and rc < 0) or (
        isinstance(rc, int) and rc != 0 and "ERROR:" not in text
    )
    if rc == 0 or rc == "timeout" or "the first row of the file" not in text:
        raise AssertionError(f"Blank Matrix-eQTL header was not rejected cleanly: rc={rc}\n{text[-2000:]}")
    record(
        "fmat_mateqtl_blank_header_crash",
        observed,
        f"blank first line exits with rc={rc} without a clean matrix-eQTL header diagnostic"
        if observed
        else f"handled cleanly (rc={rc})",
    )

    # 4. Corrupt fmat gzip stream can loop indefinitely instead of failing.
    raw = b"\x1f\x8b\x08\x00" + b"garbage" * 10
    corrupt_gz = write_fmat_case(
        input_dir / "findings", "fmat_corrupt_gz_hang", "fastn", None, gz=True, raw_bytes=raw
    )
    rc, text, prefix = run_probe("fmat_corrupt_gz_hang", corrupt_gz["args"], timeout=1.5)
    observed = rc == "timeout"
    if rc == "timeout" or rc == 0 or "failed to read the gzip stream" not in text:
        raise AssertionError(f"Corrupt fmat gzip was not rejected promptly: rc={rc}\n{text[-2000:]}")
    record(
        "fmat_corrupt_gzip_hang",
        observed,
        "corrupt fmat gzip stream did not terminate within timeout" if observed else f"terminated with rc={rc}",
    )

    # 5. Truncated make_besd gzip input can silently produce an empty BESD.
    smr_lines = base_lines(
        "smr",
        [
            dict(BASE_SNPS[0], chr="1", bp="1000"),
            dict(BASE_SNPS[1], chr="1", bp="2000"),
        ],
    )
    raw = gzip_bytes(smr_lines)
    truncated = write_single_probe_case(
        input_dir / "findings",
        "smr_truncated_gz",
        "smr",
        smr_lines,
        gz=True,
        raw_esd=raw[: len(raw) // 2],
    )
    rc, text, prefix = run_probe("smr_truncated_gz", truncated["args"])
    observed = rc == 0 and Path(f"{prefix}.besd").exists()
    if rc == 0 or not (
        "failed to read the gzip stream" in text or "No SNP is retained for analysis" in text
    ):
        raise AssertionError(f"Truncated SMR gzip was not rejected explicitly: rc={rc}\n{text[-2000:]}")
    record(
        "make_besd_truncated_gzip_silent_success",
        observed,
        "truncated .esd.gz exits 0 and writes a 0-SNP BESD instead of reporting gzip corruption"
        if observed
        else f"not reproduced (rc={rc})",
    )

    # 6. gzip readers reprocess the final record at EOF.
    unique_gz = write_single_probe_case(
        input_dir / "findings",
        "gzip_eof_duplicate_last_row",
        "smr",
        smr_lines,
        gz=True,
    )
    rc, text, prefix = run_probe("gzip_eof_duplicate_last_row", unique_gz["args"])
    observed = rc == 0 and "duplicated SNP ID rs2" in text
    if rc != 0 or observed or not Path(f"{prefix}.besd").exists():
        raise AssertionError(f"Valid gzip did not terminate exactly at EOF: rc={rc}, duplicate={observed}\n{text[-2000:]}")
    record(
        "gzip_eof_reprocesses_last_record",
        observed,
        "a valid .esd.gz with unique SNP ids reports a duplicated last SNP at EOF"
        if observed
        else f"not reproduced (rc={rc})",
    )

    # 7. GEMMA dense reader accepts boundary allele frequencies 0 and 1.
    gemma_boundary = write_single_probe_case(
        input_dir / "findings",
        "gemma_dense_freq_zero",
        "gemma",
        base_lines(
            "gemma",
            [
                dict(BASE_SNPS[0], chr="1", id="rs1", freq="0"),
                dict(BASE_SNPS[1], chr="1", id="rs2", freq="0.4"),
            ],
        ),
        dense=True,
    )
    rc, text, prefix = run_probe("gemma_dense_freq_zero", gemma_boundary["args"])
    observed = rc == 0 and Path(f"{prefix}.besd").exists()
    record(
        "gemma_dense_boundary_frequency_accepted",
        observed,
        "GEMMA dense reader accepts af=0 while the sparse reader rejects boundary frequencies"
        if observed
        else f"not reproduced (rc={rc})",
    )

    # 8. A QTLTools permu .txt.gz truncated mid-row must be rejected with the
    # gzip read diagnostic before its partial last row is parsed as a record;
    # it must never exit 0 with a .besd.
    qtp_row = FMAT_BASE["qtp"]["row"]
    raw = gzip_bytes([qtp_row])
    qtp_truncated = write_fmat_case(
        input_dir / "findings",
        "fmat_qtp_truncated_gz",
        "qtp",
        None,
        gz=True,
        raw_bytes=raw[: len(raw) // 2],
    )
    rc, text, prefix = run_probe("fmat_qtp_truncated_gz", qtp_truncated["args"])
    observed = rc == 0 and Path(f"{prefix}.besd").exists()
    if rc == 0 or "failed to read the gzip stream" not in text:
        raise AssertionError(f"Truncated QTLTools gzip was not rejected explicitly: rc={rc}\n{text[-2000:]}")
    record(
        "fmat_qtp_truncated_gzip_silent_success",
        observed,
        "truncated QTLTools permu .txt.gz exits 0 with 0 input rows instead of reporting gzip corruption"
        if observed
        else f"not reproduced (rc={rc})",
    )

    # 9. Non-matrix fmat duplicate-record diagnostic prints swapped SNP/probe labels.
    fastn_dup = write_fmat_case(
        input_dir / "findings",
        "fmat_fastn_duplicate_labels",
        "fastn",
        ["P1 rs1 0 0.01 0.2", "P1 rs1 0 0.01 0.2"],
    )
    rc, text, prefix = run_probe("fmat_fastn_duplicate_labels", fastn_dup["args"])
    observed = (
        rc != 0
        and "duplicated records found for the SNP P1 and the probe rs1" in text
    )
    record(
        "fmat_duplicate_diagnostic_swapped_labels",
        observed,
        "duplicate-record error for fastQTL prints the probe id as SNP and SNP id as probe"
        if observed
        else f"not reproduced (rc={rc})",
    )

    return findings


def main():
    parser = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument(
        "--smr",
        type=Path,
        default=REPO_ROOT / "build" / "Release" / "smr",
        help="SMR executable to test (default: build/Release/smr)",
    )
    parser.add_argument(
        "--work-dir",
        type=Path,
        default=Path("/tmp/opencode/smr-import-regression"),
        help="Working directory for fixtures, outputs and logs",
    )
    parser.add_argument(
        "--reference",
        type=Path,
        default=os.environ.get("SMR_REFERENCE_BINARY") or None,
        help="Optional reference SMR binary for byte-for-byte positive artifact comparison",
    )
    args = parser.parse_args()

    binary = args.smr.resolve()
    if not binary.is_file():
        raise AssertionError(f"SMR binary not found: {binary}")

    work_dir = args.work_dir.resolve()
    work_dir.mkdir(parents=True, exist_ok=True)
    input_dir = work_dir / "input"
    for directory in (input_dir, work_dir / "candidate", work_dir / "reference", work_dir / "findings"):
        if directory.exists():
            shutil.rmtree(directory)
    input_dir.mkdir(parents=True, exist_ok=True)

    negative_cases = []
    build_flist_negative_cases(input_dir, negative_cases)
    build_make_besd_negative_cases(input_dir, negative_cases)
    build_geno_uni_negative_cases(input_dir, negative_cases)
    build_output_and_config_negative_cases(input_dir, negative_cases)
    build_fmat_negative_cases(input_dir, negative_cases)

    positive_cases = build_positive_cases(input_dir)

    candidate_negative_dir = work_dir / "candidate" / "out_negative"
    candidate_positive_dir = work_dir / "candidate" / "out_positive"
    candidate_log_dir = work_dir / "candidate" / "logs"
    for directory in (candidate_negative_dir, candidate_positive_dir, candidate_log_dir):
        directory.mkdir(parents=True, exist_ok=True)

    negative_count = run_negative_cases(
        binary, negative_cases, candidate_negative_dir, candidate_log_dir / "negative"
    )
    candidate_artifacts = run_positive_cases(
        binary, positive_cases, candidate_positive_dir, candidate_log_dir / "positive"
    )

    if args.reference:
        reference_binary = args.reference.resolve()
        if not reference_binary.is_file():
            raise AssertionError(f"Reference SMR binary not found: {reference_binary}")
        reference_positive_dir = work_dir / "reference" / "out_positive"
        reference_log_dir = work_dir / "reference" / "logs"
        reference_positive_dir.mkdir(parents=True, exist_ok=True)
        reference_log_dir.mkdir(parents=True, exist_ok=True)
        reference_cases = [
            case for case in positive_cases if case.get("reference_compatible", True)
        ]
        skipped_reference = [
            case["name"] for case in positive_cases if not case.get("reference_compatible", True)
        ]
        reference_artifacts = run_positive_cases(
            reference_binary, reference_cases, reference_positive_dir, reference_log_dir
        )
        reference_names = {case["name"] for case in reference_cases}
        candidate_for_reference = {
            key: value
            for key, value in candidate_artifacts.items()
            if key.split("/", 1)[0] in reference_names
        }
        if set(candidate_for_reference) != set(reference_artifacts):
            missing = sorted(set(reference_artifacts) - set(candidate_for_reference))[:10]
            extra = sorted(set(candidate_for_reference) - set(reference_artifacts))[:10]
            raise AssertionError(
                f"Candidate/reference positive artifact sets differ: missing={missing}, extra={extra}"
            )
        for key in sorted(candidate_for_reference):
            if candidate_for_reference[key] != reference_artifacts[key]:
                raise AssertionError(
                    f"Candidate artifact differs byte-for-byte from reference: {key}"
                )
        reference_artifact_count = len(reference_artifacts)
        reference_case_count = len(reference_cases)
        reference_skipped_cases = skipped_reference

    findings = probe_known_issues(
        binary, input_dir, work_dir, candidate_log_dir / "findings"
    )

    print(
        f"Import regression passed: {negative_count} negative cases asserted nonzero with diagnostics; "
        f"{len(positive_cases)} positive cases independently decoded/verified."
    )
    print(
        "Formats covered: SMR, PLINK, GEMMA, BOLT, Merlin, Matrix-eQTL, fastQTL nominal/permu, "
        "QTLTools nominal/permu (plain text and .gz)."
    )
    print(
        "Branch categories covered: column count, empty/blank/wrong headers, NA chromosome/SNP/BP, "
        "illegal frequency, NA beta/SE/frequency/t/p handling, corrupt gzip, missing BIM/map/SNP, "
        "missing/truncated files, unwritable EPI/ESI/BESD, --geno-uni mismatch, make_besd config errors, "
        "adjSE p=0/p=1 and calSE sign/t=0, fmat row omission/coordinate/prefix handling."
    )
    if args.reference:
        print(
            f"Reference byte comparison passed for {reference_artifact_count} artifacts from "
            f"{reference_case_count} compatible positive cases"
            + (
                f" (reference-incompatible known-bug positive skipped: {reference_skipped_cases})"
                if reference_skipped_cases
                else "."
            )
        )
    else:
        print("Reference byte comparison skipped (no --reference / SMR_REFERENCE_BINARY given).")

    print("Known pre-existing issues observed and recorded separately (not treated as passing assertions):")
    for issue_id, observed, summary in findings:
        state = "observed" if observed else "not reproduced (may be fixed)"
        print(f"  - [{state}] {issue_id}: {summary}")


if __name__ == "__main__":
    main()
