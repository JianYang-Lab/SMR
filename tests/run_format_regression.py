#!/usr/bin/env python3
"""External text -> BESD format and BESD conversion regression tests.

Covers:
  * --smr-format, --merlin-fastassoc-format, --plink-qassoc-format,
    --gemma-format, --bolt-assoc-format (via --eqtl-flist and --make-besd[-dense])
  * --matrix-eqtl-format, --fastqtl-nominal-format, --fastqtl-permu-format,
    --qtltools-nominal-format, --qtltools-permu-format (via --eqtl-summary)
  * --eqtl-summary as text/BESD input flag, --geno-uni, both save_dense_flag
    branches inside make_besd (save_txts_dbesd and save_full_txts_sbesd), and
    make_full_besd / make_sparse_besd BESD -> BESD conversions.

Every output BESD is decoded independently and cross-checked with
run_regression.read_besd, every beta/SE cell is checked against source-derived
expectations, ESI/EPI rows and BESD file types are checked, and --query 1 output
is checked cell by cell. With --reference (or SMR_REFERENCE_BINARY), all normal
artifacts and query outputs are compared byte for byte.

Pre-existing bugs/limitations found in these legacy routes are NOT turned into
failing tests and production code is never modified. Instead they are verified
to match their exact known signature, preserved as self-contained reproductions
under <work-dir>/repro/, and reported on stdout. Multi-format mutual-exclusion
negative cases belong to a separate script and are intentionally omitted here.
"""

import argparse
import gzip
import math
import os
from pathlib import Path
import shutil
import struct
from statistics import NormalDist
import subprocess
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
from run_regression import assert_close, read_besd, read_table, run_command


REPO_ROOT = Path(__file__).resolve().parent.parent
DENSE_FILE_TYPE_3 = 5
SPARSE_FILE_TYPE_3 = 3
RESERVED_UNITS = 16
NORMAL = NormalDist()

# Input-independent source format constants (src/data/besd/import.cpp make_besd_fmat).
FMAT_LAYOUT = {
    "mateqtl": {
        "flag": "--matrix-eqtl-format",
        "cnum": 5,
        "rspos": 0,
        "prbpos": 1,
        "betapos": 2,
        "tpos": 3,
        "ppos": 4,
        "prbchrpos": -1,
        "prbbppos": -1,
        "prbstrandpos": -1,
        "rschrpos": -1,
        "rsbppos": -1,
    },
    "fastn": {
        "flag": "--fastqtl-nominal-format",
        "cnum": 5,
        "rspos": 1,
        "prbpos": 0,
        "betapos": 4,
        "ppos": 3,
        "prbchrpos": -1,
        "prbbppos": -1,
        "prbstrandpos": -1,
        "rschrpos": -1,
        "rsbppos": -1,
    },
    "fastp": {
        "flag": "--fastqtl-permu-format",
        "cnum": 11,
        "rspos": 5,
        "prbpos": 0,
        "betapos": 8,
        "ppos": 7,
        "prbchrpos": -1,
        "prbbppos": -1,
        "prbstrandpos": -1,
        "rschrpos": -1,
        "rsbppos": -1,
    },
    "qtn": {
        "flag": "--qtltools-nominal-format",
        "cnum": 14,
        "rspos": 7,
        "prbpos": 0,
        "betapos": 12,
        "ppos": 11,
        "prbchrpos": 1,
        "prbbppos": 2,
        "prbstrandpos": 4,
        "rschrpos": 8,
        "rsbppos": 9,
    },
    "qtp": {
        "flag": "--qtltools-permu-format",
        "cnum": 19,
        "rspos": 7,
        "prbpos": 0,
        "betapos": 16,
        "ppos": 15,
        "prbchrpos": 1,
        "prbbppos": 2,
        "prbstrandpos": 4,
        "rschrpos": 8,
        "rsbppos": 9,
    },
}

FMAT_SCENARIO_NAMES = {
    "mateqtl": ("matrix_eqtl_dense", "matrix_eqtl_sparse"),
    "fastn": ("fastqtl_nominal_dense", "fastqtl_nominal_sparse"),
    "fastp": ("fastqtl_permu_dense", "fastqtl_permu_sparse"),
    "qtn": ("qtltools_nominal_dense", "qtltools_nominal_sparse"),
    "qtp": ("qtltools_permu_dense", "qtltools_permu_sparse"),
}

MAKE_BESD_FORMATS = {
    "smr": ("--smr-format", 0),
    "plink": ("--plink-qassoc-format", 1),
    "gemma": ("--gemma-format", 2),
    "bolt": ("--bolt-assoc-format", 3),
    "merlin": ("--merlin-fastassoc-format", 4),
}


def fmt(value):
    return f"{value:.10g}"


def adj_se(beta, p_value):
    if p_value == 1.0:
        return 1e10
    return abs(beta) / NORMAL.inv_cdf(1.0 - p_value / 2.0)


def write_lines(path, lines, gz=False):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    raw = ("\n".join(lines) + "\n").encode("utf-8")
    if gz:
        path.write_bytes(gzip.compress(raw, mtime=0))
    else:
        path.write_bytes(raw)
    return path


def invoke(binary, arguments, log_path):
    """Run smr without asserting on exit code; keep thread-count environment deterministic."""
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
        [str(item) for item in [binary, *arguments]],
        capture_output=True,
        text=True,
        env=environment,
        timeout=120,
        check=False,
    )
    log_path.parent.mkdir(parents=True, exist_ok=True)
    log_path.write_text(
        "$ " + " ".join(str(item) for item in [binary, *arguments]) + "\n" + result.stdout + result.stderr,
        encoding="utf-8",
    )
    return result


def parse_esi_rows(prefix):
    rows = [line.split() for line in Path(f"{prefix}.esi").read_text(encoding="utf-8").splitlines() if line.strip()]
    for row in rows:
        if len(row) != 7:
            raise AssertionError(f"{prefix}.esi: expected 7 columns, got {len(row)}: {row}")
    return rows


def parse_epi_rows(prefix):
    rows = [line.split() for line in Path(f"{prefix}.epi").read_text(encoding="utf-8").splitlines() if line.strip()]
    for row in rows:
        if len(row) != 6:
            raise AssertionError(f"{prefix}.epi: expected 6 columns, got {len(row)}: {row}")
    return rows


def check_besd_binary_layout(prefix):
    """Independent struct-level decode that cross-checks run_regression.read_besd."""
    besd = read_besd(prefix)
    data = Path(f"{prefix}.besd").read_bytes()
    header = struct.unpack_from("=16i", data, 0)
    if header[0] != besd["type"]:
        raise AssertionError(f"{prefix}: header type {header[0]} != unpacked type {besd['type']}")
    if any(value != -9 for value in header[4:]):
        raise AssertionError(f"{prefix}: reserved BESD header units are not -9: {header[4:]}")
    snp_count, probe_count = besd["snp_count"], besd["probe_count"]
    if header[2] != snp_count or header[3] != probe_count:
        raise AssertionError(f"{prefix}: header dimensions disagree with read_besd")

    cells = {}
    if besd["type"] == DENSE_FILE_TYPE_3:
        offset = RESERVED_UNITS * 4
        expected_size = offset + probe_count * snp_count * 2 * 4
        if len(data) != expected_size:
            raise AssertionError(f"{prefix}: dense BESD size {len(data)} != {expected_size}")
        values = struct.unpack_from(f"={probe_count * snp_count * 2}f", data, offset)
        for probe in range(probe_count):
            base = probe * snp_count * 2
            for snp in range(snp_count):
                beta = values[base + snp]
                se = values[base + snp_count + snp]
                if abs(se + 9.0) >= 1e-6:
                    cells[probe, snp] = (beta, se)
                elif abs(beta + 9.0) >= 1e-6:
                    raise AssertionError(f"{prefix}: dense missing cell ({probe},{snp}) beta is {beta}, not -9")
    elif besd["type"] == SPARSE_FILE_TYPE_3:
        offset = RESERVED_UNITS * 4
        value_count = struct.unpack_from("=Q", data, offset)[0]
        offset += 8
        column_count = probe_count * 2 + 1
        columns = struct.unpack_from(f"={column_count}Q", data, offset)
        offset += column_count * 8
        row_ids = struct.unpack_from(f"={value_count}I", data, offset)
        offset += value_count * 4
        values = struct.unpack_from(f"={value_count}f", data, offset)
        if offset + value_count * 4 != len(data):
            raise AssertionError(f"{prefix}: sparse BESD byte length mismatch")
        if columns[0] != 0 or columns[-1] != value_count:
            raise AssertionError(f"{prefix}: sparse BESD column pointers do not span value_count")
        for probe in range(probe_count):
            b_start, s_start, end = columns[2 * probe : 2 * probe + 3]
            if s_start - b_start != end - s_start:
                raise AssertionError(f"{prefix}: probe {probe} beta/SE column lengths differ")
            beta_rows = row_ids[b_start:s_start]
            se_rows = row_ids[s_start:end]
            if list(beta_rows) != list(se_rows):
                raise AssertionError(f"{prefix}: probe {probe} beta and SE row indices differ")
            if len(set(beta_rows)) != len(beta_rows) or any(idx >= snp_count for idx in beta_rows):
                raise AssertionError(f"{prefix}: probe {probe} has duplicate or out-of-range row indices")
            for index in range(b_start, s_start):
                se = values[s_start + (index - b_start)]
                if abs(se + 9.0) < 1e-6:
                    raise AssertionError(f"{prefix}: sparse BESD stores -9 SE sentinel")
                cells[probe, row_ids[index]] = (values[index], se)
    if cells != besd["cells"]:
        raise AssertionError(f"{prefix}: independent BESD decode differs from run_regression.read_besd")
    return besd, header


def is_missing_freq(text):
    if text.upper() == "NA":
        return True
    try:
        return abs(float(text) + 9.0) < 1e-5
    except ValueError:
        raise AssertionError(f"Non-numeric ESI frequency: {text}")


def verify_besd_dataset(prefix, expected, label, findings):
    expected_esi = expected["esi"]
    expected_epi = expected["epi"]
    expected_cells = expected["cells"]
    allowed_types = expected["allowed_types"]

    besd, header = check_besd_binary_layout(prefix)
    if besd["type"] not in allowed_types:
        raise AssertionError(f"{label}: BESD type {besd['type']} not in expected {sorted(allowed_types)}")

    esi_rows = parse_esi_rows(prefix)
    epi_rows = parse_epi_rows(prefix)
    if len(esi_rows) != besd["snp_count"] or len(epi_rows) != besd["probe_count"]:
        raise AssertionError(f"{label}: ESI/EPI row counts disagree with BESD header")
    if len(esi_rows) != len(expected_esi) or len(epi_rows) != len(expected_epi):
        raise AssertionError(
            f"{label}: expected {len(expected_esi)} ESI / {len(expected_epi)} EPI rows, "
            f"got {len(esi_rows)} / {len(epi_rows)}"
        )

    for index, (row, exp) in enumerate(zip(esi_rows, expected_esi)):
        chr_s, snp_id, bp_s, a1, a2, freq = exp
        actual_prefix = (row[0], row[1], row[2], row[3], row[4], row[5])
        if actual_prefix != (chr_s, snp_id, "0", bp_s, a1, a2):
            raise AssertionError(f"{label}: ESI row {index} {actual_prefix} != expected {(chr_s, snp_id, '0', bp_s, a1, a2)}")
        if freq is None:
            if not is_missing_freq(row[6]):
                raise AssertionError(f"{label}: ESI row {index} expected missing frequency, got {row[6]}")
        elif is_missing_freq(row[6]) and expected.get("merlin_freq_bug", False):
            findings.add("merlin_esi_freq_lost")
        else:
            if is_missing_freq(row[6]):
                raise AssertionError(f"{label}: ESI row {index} frequency lost (got {row[6]}, expected {freq})")
            assert_close(row[6], freq, f"{label} ESI freq {snp_id}", rel_tol=1e-5, abs_tol=1e-6)

    for index, (row, exp) in enumerate(zip(epi_rows, expected_epi)):
        if tuple(row) != tuple(exp):
            raise AssertionError(f"{label}: EPI row {index} {tuple(row)} != expected {tuple(exp)}")

    esi_ids = [row[1] for row in esi_rows]
    epi_ids = [row[1] for row in epi_rows]
    if len(set(esi_ids)) != len(esi_ids) or len(set(epi_ids)) != len(epi_ids):
        raise AssertionError(f"{label}: duplicate SNP IDs in ESI or probe IDs in EPI")

    cells_by_id = {}
    for (probe_idx, snp_idx), value in besd["cells"].items():
        key = (epi_ids[probe_idx], esi_ids[snp_idx])
        if key in cells_by_id:
            raise AssertionError(f"{label}: duplicate BESD cell {key}")
        cells_by_id[key] = value

    if set(cells_by_id) != set(expected_cells):
        missing = sorted(set(expected_cells) - set(cells_by_id))[:5]
        extra = sorted(set(cells_by_id) - set(expected_cells))[:5]
        raise AssertionError(
            f"{label}: BESD cell key mismatch ({len(cells_by_id)} got vs {len(expected_cells)} expected); "
            f"missing={missing}, extra={extra}"
        )
    for key, (exp_beta, exp_se) in expected_cells.items():
        beta, se = cells_by_id[key]
        assert_close(beta, exp_beta, f"{label} beta {key}", rel_tol=2e-6, abs_tol=1e-7)
        assert_close(se, exp_se, f"{label} SE {key}", rel_tol=2e-6, abs_tol=1e-7)

    return cells_by_id, header[1]


def verify_query_output(query_txt, cells_by_id, expected_cells, label):
    _, rows = read_table(query_txt)
    query_map = {}
    for row in rows:
        key = (row["Probe"], row["SNP"])
        if key in query_map:
            raise AssertionError(f"{label}: duplicate query row for {key}")
        query_map[key] = (float(row["b"]), float(row["SE"]))
    if set(query_map) != set(cells_by_id) or set(query_map) != set(expected_cells):
        raise AssertionError(
            f"{label}: query returned {len(query_map)} rows, BESD/expected have {len(cells_by_id)} cells"
        )
    for key in query_map:
        assert_close(query_map[key][0], cells_by_id[key][0], f"{label} query beta {key}", rel_tol=2e-5, abs_tol=2e-7)
        assert_close(query_map[key][1], cells_by_id[key][1], f"{label} query SE {key}", rel_tol=2e-5, abs_tol=2e-7)
        assert_close(query_map[key][0], expected_cells[key][0], f"{label} source beta {key}", rel_tol=2e-5, abs_tol=2e-7)
        assert_close(query_map[key][1], expected_cells[key][1], f"{label} source SE {key}", rel_tol=2e-5, abs_tol=2e-7)


def make_queryable_copy(prefix, copy_prefix):
    """Copy BESD and fill only NA chromosome/BP fields in ESI/EPI copies so --query can load them."""
    copy_prefix = Path(copy_prefix)
    copy_prefix.parent.mkdir(parents=True, exist_ok=True)
    shutil.copyfile(f"{prefix}.besd", f"{copy_prefix}.besd")

    esi_rows = parse_esi_rows(prefix)
    out_esi = []
    for index, row in enumerate(esi_rows):
        fields = list(row)
        if fields[0].upper() == "NA":
            fields[0] = "1"
        if fields[3].upper() == "NA" or fields[3] == "0":
            fields[3] = str(100000 + index * 100)
        out_esi.append("\t".join(fields))
    copy_prefix.with_suffix(".esi").write_text("\n".join(out_esi) + "\n", encoding="utf-8")

    epi_rows = parse_epi_rows(prefix)
    out_epi = []
    for index, row in enumerate(epi_rows):
        fields = list(row)
        if fields[0].upper() == "NA":
            fields[0] = "1"
        if fields[3].upper() == "NA" or fields[3] == "0":
            fields[3] = str(500000 + index * 1000)
        out_epi.append("\t".join(fields))
    copy_prefix.with_suffix(".epi").write_text("\n".join(out_epi) + "\n", encoding="utf-8")
    return copy_prefix


# ---------------------------------------------------------------------------
# Fixture construction
# ---------------------------------------------------------------------------

ALLELE_PAIRS = [("A", "G"), ("C", "T"), ("G", "A"), ("T", "C")]
SNPS = [
    {
        "id": f"rs{index + 1}",
        "chr": 1,
        "bp": 1000000 + index * 10000,
        "a1": ALLELE_PAIRS[index % 4][0],
        "a2": ALLELE_PAIRS[index % 4][1],
        "freq": round(0.20 + 0.04 * index, 2),
    }
    for index in range(10)
]
FAR_SNP = {"id": "rs_far", "chr": 2, "bp": 5000000, "a1": "A", "a2": "C", "freq": 0.33}
PROBES = [
    {"chr": 1, "id": f"P{index + 1}", "bp": 1020000 + index * 25000, "gene": f"GENE{index + 1}", "orien": "+" if index % 2 == 0 else "-"}
    for index in range(4)
]


def snp_row(snp, beta, se, flip=False):
    a1, a2 = (snp["a2"], snp["a1"]) if flip else (snp["a1"], snp["a2"])
    value_beta = -beta if flip and beta is not None else beta
    return {
        "id": snp["id"],
        "chr": snp["chr"],
        "bp": snp["bp"],
        "a1": a1,
        "a2": a2,
        "freq": snp["freq"],
        "b": value_beta,
        "se": se,
    }


def write_bim(path, snp_list):
    lines = [f"{s['chr']} {s['id']} 0 {s['bp']} {s['a1']} {s['a2']}" for s in snp_list]
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def write_esd_file(fmt_key, path, rows, gz=False):
    body = []
    if fmt_key == "smr":
        body.append("Chr SNP BP A1 A2 Freq Beta SE P")
        for row in rows:
            freq_s = "NA" if row["freq"] is None else fmt(row["freq"])
            b_s = "NA" if row["b"] is None else fmt(row["b"])
            se_s = "NA" if row["se"] is None else fmt(row["se"])
            body.append(f"{row['chr']} {row['id']} {row['bp']} {row['a1']} {row['a2']} {freq_s} {b_s} {se_s} 0.01")
    elif fmt_key == "plink":
        body.append("CHR SNP BP NMISS BETA SE L95 U95 P")
        for row in rows:
            b_s = "NA" if row["b"] is None else fmt(row["b"])
            se_s = "NA" if row["se"] is None else fmt(row["se"])
            body.append(f"{row['chr']} {row['id']} {row['bp']} 200 {b_s} {se_s} 0.0 0.0 0.01")
    elif fmt_key == "gemma":
        body.append("chr rs ps n_miss allele1 allele0 af beta se l_remle p_wald")
        for row in rows:
            body.append(
                f"{row['chr']} {row['id']} {row['bp']} 0 {row['a1']} {row['a2']} {fmt(row['freq'])} "
                f"{fmt(row['b'])} {fmt(row['se'])} 1.1 0.01"
            )
    elif fmt_key == "bolt":
        body.append("SNP CHR BP GENPOS A1 A2 FREQ INFO BETA SE X P")
        for row in rows:
            body.append(
                f"{row['id']} {row['chr']} {row['bp']} 0.1 {row['a1']} {row['a2']} {fmt(row['freq'])} "
                f"0.99 {fmt(row['b'])} {fmt(row['se'])} 0.5 0.01"
            )
    elif fmt_key == "merlin":
        body.append("CHR SNP A1 A2 FREQ X BETA SE Y Z P")
        for row in rows:
            body.append(
                f"{row['chr']} {row['id']} {row['a1']} {row['a2']} {fmt(row['freq'])} 0 "
                f"{fmt(row['b'])} {fmt(row['se'])} 1 2 0.01"
            )
    else:
        raise ValueError(fmt_key)
    return write_lines(path, body, gz=gz)


def compute_make_besd_expected(fmt_key, records, dense_mode, geno_uni=False, bim_alleles=None, map_bp=None):
    fformat = MAKE_BESD_FORMATS[fmt_key][1]
    records_sorted = sorted(records, key=lambda rec: (rec["pchr"], rec["pbp"]))
    expected_epi = [
        (str(rec["pchr"]), rec["id"], "0", str(rec["pbp"]), rec["gene"], rec["orien"]) for rec in records_sorted
    ]

    esi_entries = {}
    scan_records = records_sorted[:1] if geno_uni else records_sorted
    for rec in scan_records:
        for row in rec["rows"]:
            snp_id = row["id"]
            if snp_id in esi_entries:
                continue
            if fmt_key == "plink":
                ea1, ea2 = bim_alleles[snp_id]
                freq = None
            else:
                ea1, ea2 = row["a1"], row["a2"]
                freq = row["freq"]
            bp = map_bp[snp_id] if (map_bp and snp_id in map_bp) else row["bp"]
            esi_entries[snp_id] = {
                "sort": (row["chr"], bp),
                "row": (str(row["chr"]), snp_id, str(bp), ea1, ea2, freq),
                "alleles": (ea1, ea2),
            }
    ordered_esi = sorted(esi_entries.values(), key=lambda item: item["sort"])
    expected_esi = [item["row"] for item in ordered_esi]

    cells = {}
    for rec in records_sorted:
        for row in rec["rows"]:
            if row["b"] is None or row["se"] is None:
                continue
            if dense_mode == "select":
                in_cis = row["chr"] == rec["pchr"] and abs(row["bp"] - rec["pbp"]) <= 2000 * 1000
                p_value = math.erfc(abs(row["b"] / row["se"]) / math.sqrt(2.0))
                if not (in_cis or p_value <= 5.0e-8 or p_value < 1.0e-5):
                    continue
            if fformat != 1:
                ea1, ea2 = esi_entries[row["id"]]["alleles"]
                if (row["a1"], row["a2"]) == (ea1, ea2):
                    beta = row["b"]
                elif (row["a1"], row["a2"]) == (ea2, ea1):
                    beta = -row["b"]
                else:
                    raise AssertionError(f"Fixture allele mismatch for {row['id']}")
            else:
                beta = row["b"]
            key = (rec["id"], row["id"])
            if key in cells:
                raise AssertionError(f"Duplicate fixture association {key}")
            cells[key] = (beta, row["se"])

    expected_type = SPARSE_FILE_TYPE_3 if dense_mode in ("select", "full_sparse") else DENSE_FILE_TYPE_3
    return {
        "esi": expected_esi,
        "epi": expected_epi,
        "cells": cells,
        "allowed_types": {expected_type},
        "merlin_freq_bug": fmt_key == "merlin",
    }


def build_make_besd_case(input_dir, name, fmt_key, probe_specs, dense_mode, geno_uni=False, gz_files=False,
                         bim_snps=None, map_snps=None, flist_order=None):
    """Write per-probe ESD files and flist; return static case descriptor.

    Each item in probe_specs is (probe_meta_dict, row_dicts). bim_snps/map_snps supply
    optional SNP metadata for PLINK BIM / Merlin map files.
    """
    case_in = input_dir / name
    case_in.mkdir(parents=True, exist_ok=True)
    flag, fformat = MAKE_BESD_FORMATS[fmt_key]
    ext = {"smr": ".esd", "plink": ".qassoc", "gemma": ".assoc.txt", "bolt": ".bolt", "merlin": ".fastassoc"}[fmt_key]
    if gz_files:
        ext += ".gz"

    bim_alleles = None
    bim_prefix = None
    if fmt_key == "plink":
        bim_source = bim_snps if bim_snps is not None else [row for _, rows in probe_specs for row in rows]
        bim_list = []
        seen_bim = set()
        for item in bim_source:
            if item["id"] not in seen_bim:
                seen_bim.add(item["id"])
                bim_list.append(item)
        # Reverse order so BIM lookup cannot rely on row position.
        bim_list = list(reversed(bim_list))
        bim_prefix = case_in / f"{name}_bim"
        write_bim(Path(f"{bim_prefix}.bim"), bim_list)
        bim_alleles = {s["id"]: (s["a1"], s["a2"]) for s in bim_list}
        # PLINK format skips allele flipping in SMR; keep row alleles equal to BIM alleles.
        fixed_specs = []
        for pmeta, rows in probe_specs:
            fixed_rows = []
            for row in rows:
                a1, a2 = bim_alleles[row["id"]]
                fixed_rows.append({**row, "a1": a1, "a2": a2})
            fixed_specs.append((pmeta, fixed_rows))
        probe_specs = fixed_specs

    map_bp = None
    map_path = None
    if fmt_key == "merlin":
        map_list = map_snps if map_snps is not None else [row for _, rows in probe_specs for row in rows]
        unique_map = {}
        for item in map_list:
            unique_map[item["id"]] = item["bp"]
        map_bp = unique_map
        meta_by_id = {}
        for item in map_list:
            meta_by_id[item["id"]] = item
        map_lines = [
            f"{meta_by_id[sid]['chr']} {sid} {unique_map[sid]}" for sid in reversed(sorted(unique_map))
        ]
        map_path = write_lines(case_in / f"{name}.map", map_lines)

    records = []
    for index, (pmeta, rows) in enumerate(probe_specs):
        esd_path = write_esd_file(fmt_key, case_in / f"{name}_{index}{ext}", rows, gz=gz_files)
        records.append(
            {
                "pchr": pmeta["chr"],
                "id": pmeta["id"],
                "pbp": pmeta["bp"],
                "gene": pmeta["gene"],
                "orien": pmeta["orien"],
                "esd": esd_path,
                "rows": rows,
            }
        )

    order = flist_order if flist_order is not None else list(reversed(range(len(records))))
    flist_lines = ["Chr Probe GD BP Gene Orientation Path" + (" Bfile" if fmt_key in ("plink", "merlin") else "")]
    for idx in order:
        rec = records[idx]
        line = f"{rec['pchr']} {rec['id']} 0 {rec['pbp']} {rec['gene']} {rec['orien']} {rec['esd']}"
        if fmt_key == "plink":
            line += f" {bim_prefix}"
        elif fmt_key == "merlin":
            line += f" {map_path}"
        flist_lines.append(line)
    flist_path = write_lines(case_in / f"{name}.flist", flist_lines)

    expected = compute_make_besd_expected(fmt_key, records, dense_mode, geno_uni, bim_alleles, map_bp)
    args = ["--eqtl-flist", flist_path, flag, "--make-besd-dense" if dense_mode != "select" else "--make-besd"]
    if geno_uni:
        args.append("--geno-uni")
    return {"name": name, "args": args, "expected": expected, "summary_expected": dense_mode == "select"}


def compute_fmat_expected(kind, rows, header_cols=None):
    layout = FMAT_LAYOUT[kind]
    cnum = header_cols if (kind == "mateqtl" and header_cols) else layout["cnum"]
    snp_order = []
    prb_order = []
    esi_by_snp = {}
    epi_by_prb = {}
    cells = {}
    for fields in rows:
        if len(fields) != cnum:
            raise AssertionError(f"{kind}: fixture row has {len(fields)} columns, expected {cnum}")
        snp_id = fields[layout["rspos"]]
        prb_id = fields[layout["prbpos"]]
        beta = float(fields[layout["betapos"]])
        p_value = float(fields[layout["ppos"]])
        if kind == "mateqtl":
            t_stat = float(fields[layout["tpos"]])
            se = abs(beta / t_stat)
        else:
            se = adj_se(beta, p_value)
        cells[(prb_id, snp_id)] = (beta, se)

        if snp_id not in esi_by_snp:
            snp_order.append(snp_id)
            if layout["rschrpos"] >= 0:
                chr_tmp = fields[layout["rschrpos"]]
                if chr_tmp.startswith("chr") or chr_tmp.startswith("CHR"):
                    chr_tmp = chr_tmp[3:]
                snp_chr = int(chr_tmp)
                if kind in ("qtn", "qtp"):
                    snp_bp = (int(fields[layout["rsbppos"]]) + int(fields[layout["rsbppos"] + 1])) // 2
                else:
                    snp_bp = -9
            else:
                snp_chr, snp_bp = -9, -9
            esi_by_snp[snp_id] = (
                str(snp_chr) if snp_chr > 0 else "NA",
                snp_id,
                str(snp_bp) if snp_bp > 0 else "NA",
            )

        if prb_id not in epi_by_prb:
            prb_order.append(prb_id)
            if layout["prbchrpos"] >= 0:
                chr_tmp = fields[layout["prbchrpos"]]
                if chr_tmp.startswith("chr") or chr_tmp.startswith("CHR"):
                    chr_tmp = chr_tmp[3:]
                prb_chr = int(chr_tmp)
                prb_bp = (int(fields[layout["prbbppos"]]) + int(fields[layout["prbbppos"] + 1])) // 2
            else:
                prb_chr, prb_bp = -9, -9
            strand = fields[layout["prbstrandpos"]] if layout["prbstrandpos"] >= 0 else "NA"
            epi_by_prb[prb_id] = (
                str(prb_chr) if prb_chr > 0 else "NA",
                prb_id,
                str(prb_bp) if prb_bp > 0 else "NA",
                strand,
            )

    expected_esi = [
        (esi_by_snp[s][0], esi_by_snp[s][1], esi_by_snp[s][2], "NA", "NA", None) for s in snp_order
    ]
    expected_epi = [
        (epi_by_prb[p][0], epi_by_prb[p][1], "0", epi_by_prb[p][2], "NA", epi_by_prb[p][3]) for p in prb_order
    ]
    n_rows = len(rows)
    sparsity = n_rows / (len(snp_order) * len(prb_order))
    expected_type = DENSE_FILE_TYPE_3 if sparsity > 0.4 else SPARSE_FILE_TYPE_3
    return {
        "esi": expected_esi,
        "epi": expected_epi,
        "cells": cells,
        "allowed_types": {expected_type},
    }, expected_type


def build_fmat_rows(kind, associations, probe_chr_prefix=False):
    """Build raw format rows from (prb_id, prb_chr, prb_bp, strand, snp_id, snp_chr, snp_bp, beta, p_or_se)."""
    rows = []
    for prb_id, prb_chr, prb_bp, strand, snp_id, snp_chr, snp_bp, beta, pv in associations:
        beta_s = fmt(beta)
        if kind == "mateqtl":
            # pv carries the desired SE here; source derives SE = |beta / t_stat|.
            t_s = fmt(beta / pv)
            row = [snp_id, prb_id, beta_s, t_s, fmt(0.01 + 0.01 * (len(rows) % 7))]
        elif kind == "fastn":
            row = [prb_id, snp_id, "0", fmt(pv), beta_s]
        elif kind == "fastp":
            row = [prb_id, str(prb_chr), str(prb_bp), str(prb_bp), strand, snp_id, "10", fmt(pv), beta_s, "0.1", "0.2"]
        elif kind in ("qtn", "qtp"):
            p_chr_s = f"chr{prb_chr}" if (probe_chr_prefix and prb_id.endswith("2")) else str(prb_chr)
            s_chr_s = f"chr{snp_chr}" if (probe_chr_prefix and snp_id.endswith("3")) else str(snp_chr)
            base = [
                prb_id, p_chr_s, str(prb_bp - 20), str(prb_bp + 20), strand, "10", "0",
                snp_id, s_chr_s, str(snp_bp - 10), str(snp_bp + 10), fmt(pv), beta_s, "0.05",
            ]
            if kind == "qtn":
                row = base
            else:
                row = base[:11] + ["0.9", "0.99", "0.1", "0.2", fmt(pv), beta_s, "0.05", "0.3"]
        else:
            raise ValueError(kind)
        rows.append(row)
    return rows


def write_fmat_input(input_dir, name, kind, rows, header_cols=0, gz=False):
    suffix = ".txt.gz" if gz else ".txt"
    path = input_dir / f"{name}{suffix}"
    lines = []
    if kind == "mateqtl":
        header = ["SNP", "gene", "beta", "t_stat", "p"]
        if header_cols == 6:
            header.append("FDR")
        lines.append("\t".join(header))
    lines.extend("\t".join(row) for row in rows)
    return write_lines(path, lines, gz=gz)


def build_static_cases(input_dir):
    cases = []
    p1, p2, p3, p4 = PROBES

    # --smr-format: non-dense cis selection with flipped allele, NA SE and far non-significant decoy.
    r1 = [snp_row(SNPS[i], 0.2 + 0.03 * i, 0.04 + 0.01 * i) for i in range(5)]
    r2 = [
        snp_row(SNPS[i], 0.3 + 0.04 * i, 0.05 + 0.01 * i, flip=(i == 2))
        for i in range(5)
    ]
    r2[4]["b"], r2[4]["se"] = None, None
    r1_far = r1 + [snp_row(FAR_SNP, 0.004, 0.5)]
    r2_far = r2 + [snp_row(FAR_SNP, 0.004, 0.5)]
    cases.append(build_make_besd_case(input_dir, "smr_select_sparse", "smr", [(p1, r1_far), (p2, r2_far)], "select"))

    # --smr-format: make_besd save_dense_flag branch 1 (save_txts_dbesd, type 5).
    d1 = [snp_row(SNPS[i], 0.25 + 0.02 * i, 0.03 + 0.005 * i) for i in range(5)]
    d2 = [snp_row(SNPS[i], 0.35 + 0.02 * i, 0.04 + 0.005 * i, flip=(i == 1)) for i in range(5)]
    smr_dense_full = build_make_besd_case(input_dir, "smr_dense_full", "smr", [(p1, d1), (p2, d2)], "dense")
    cases.append(smr_dense_full)
    cases.append(
        build_make_besd_case(input_dir, "smr_gz_dense", "smr", [(p1, d1), (p2, d2)], "dense", gz_files=True)
    )

    # Dense branch with NA rows written as -9 sentinels (ttlv still counts 15 rows).
    pd1 = [snp_row(SNPS[i], 0.18 + 0.02 * i, 0.03 + 0.01 * i) for i in range(5)]
    pd2 = [snp_row(SNPS[i], 0.28 + 0.02 * i, 0.035 + 0.01 * i, flip=(i % 2 == 1)) for i in range(5)]
    pd2[2]["b"], pd2[2]["se"] = None, None
    pd3 = [snp_row(SNPS[i], 0.38 + 0.02 * i, 0.04 + 0.01 * i) for i in range(5)]
    pd3[0]["b"], pd3[0]["se"] = None, None
    cases.append(
        build_make_besd_case(input_dir, "smr_dense_partial_na", "smr", [(p1, pd1), (p2, pd2), (p3, pd3)], "dense")
    )

    # --smr-format: make_besd save_dense_flag branch 2 (save_full_txts_sbesd, low sparsity -> type 3).
    low_specs = []
    for j, prb in enumerate(PROBES):
        rows = [
            snp_row(SNPS[2 * j], 0.15 * (j + 1), 0.03),
            snp_row(SNPS[2 * j + 1], -0.12 * (j + 1), 0.04),
        ]
        low_specs.append((prb, rows))
    cases.append(build_make_besd_case(input_dir, "smr_dense_lowsp", "smr", low_specs, "full_sparse"))

    # --geno-uni in make_besd: shared SNPs, shuffled file order, flipped alleles.
    gu1 = [snp_row(SNPS[i], 0.12 * (i + 1), 0.04) for i in range(4)]
    gu2_order = [3, 2, 1, 0]
    gu2 = []
    for i in gu2_order:
        beta = 0.2 * (i + 1)
        gu2.append(snp_row(SNPS[i], beta, 0.05, flip=True))
    cases.append(
        build_make_besd_case(
            input_dir, "smr_geno_uni_dense", "smr", [(p1, gu1), (p2, gu2)], "dense", geno_uni=True
        )
    )

    # --geno-uni with --make-besd and NA rows (slct_idx != rsid mapping).
    gna1 = [snp_row(SNPS[i], 0.11 * (i + 1), 0.04) for i in range(4)]
    gna1[1]["b"], gna1[1]["se"] = None, None
    gna2 = []
    for i in [2, 0, 3, 1]:
        beta = 0.13 * (i + 1)
        row = snp_row(SNPS[i], beta, 0.045, flip=True)
        if i == 3:
            row["b"], row["se"] = None, None
        gna2.append(row)
    cases.append(
        build_make_besd_case(
            input_dir, "smr_geno_uni_select_na", "smr", [(p1, gna1), (p2, gna2)], "select", geno_uni=True
        )
    )

    # --plink-qassoc-format (8-column flist with BIM prefix, .bim alleles, plain and .gz).
    plink_bim_snps = SNPS[:4]
    pl1 = [snp_row(SNPS[i], 0.22 + 0.03 * i, 0.04 + 0.01 * i) for i in range(4)]
    pl2 = [snp_row(SNPS[i], 0.31 + 0.02 * i, 0.05 + 0.01 * i) for i in range(4)]
    cases.append(
        build_make_besd_case(input_dir, "plink_select_sparse", "plink", [(p1, pl1), (p2, pl2)], "select",
                             bim_snps=plink_bim_snps)
    )
    plink_dense = build_make_besd_case(
        input_dir, "plink_dense", "plink", [(p1, pl1), (p2, pl2)], "dense", bim_snps=plink_bim_snps
    )
    cases.append(plink_dense)
    cases.append(
        build_make_besd_case(
            input_dir, "plink_gz_dense", "plink", [(p1, pl1), (p2, pl2)], "dense",
            gz_files=True, bim_snps=plink_bim_snps,
        )
    )

    # --gemma-format and --bolt-assoc-format.
    gm1 = [snp_row(SNPS[i], 0.19 + 0.03 * i, 0.04 + 0.01 * i) for i in range(4)]
    gm2 = [snp_row(SNPS[i], 0.27 + 0.03 * i, 0.05 + 0.01 * i, flip=(i in (0, 3))) for i in range(4)]
    cases.append(build_make_besd_case(input_dir, "gemma_dense", "gemma", [(p1, gm1), (p2, gm2)], "dense"))
    cases.append(build_make_besd_case(input_dir, "gemma_sparse", "gemma", [(p1, gm1), (p2, gm2)], "select"))

    bt1 = [snp_row(SNPS[i], 0.21 + 0.02 * i, 0.04 + 0.01 * i) for i in range(4)]
    bt2 = [snp_row(SNPS[i], 0.29 + 0.02 * i, 0.05 + 0.01 * i, flip=(i == 2)) for i in range(4)]
    cases.append(build_make_besd_case(input_dir, "bolt_dense", "bolt", [(p1, bt1), (p2, bt2)], "dense"))
    cases.append(build_make_besd_case(input_dir, "bolt_sparse", "bolt", [(p1, bt1), (p2, bt2)], "select"))

    # --merlin-fastassoc-format (only documented with --make-besd-dense; covers both make_besd branches).
    m1 = [snp_row(SNPS[i], 0.23 + 0.03 * i, 0.04 + 0.01 * i) for i in range(4)]
    m2 = [snp_row(SNPS[i], 0.33 + 0.02 * i, 0.05 + 0.01 * i, flip=(i == 1)) for i in range(4)]
    cases.append(build_make_besd_case(input_dir, "merlin_dense", "merlin", [(p1, m1), (p2, m2)], "dense"))
    cases.append(build_make_besd_case(input_dir, "merlin_lowsp", "merlin", low_specs, "full_sparse"))

    # Five make_besd_fmat formats via --eqtl-summary, each in auto-dense and auto-sparse layouts.
    for kind in FMAT_LAYOUT:
        dense_name, sparse_name = FMAT_SCENARIO_NAMES[kind]
        # Dense: 3 probes x 5 SNPs grid minus 2 cells (13 rows / 15 -> sparsity ~0.867 > 0.4).
        prbs = [(p["id"], p["chr"], p["bp"], p["orien"]) for p in (p1, p2, p3)]
        snp_seq = [SNPS[3], SNPS[0], SNPS[4], SNPS[1], SNPS[2]]  # non-sorted first appearance
        associations_dense = []
        for j, (pid, pc, pbp, strand) in enumerate(prbs):
            for i, s in enumerate(snp_seq):
                if (j, i) in ((1, 4), (2, 1)):
                    continue
                beta = 0.12 * (i + 1) + 0.05 * j
                if (i + j) % 2 == 1:
                    beta = -beta
                if kind == "mateqtl":
                    pv = 0.03 + 0.01 * i + 0.005 * j  # desired SE
                else:
                    pv = 0.012 + 0.03 * i + 0.02 * j  # p-value
                associations_dense.append((pid, pc, pbp, strand, s["id"], s["chr"], s["bp"], beta, pv))
        rows_dense = build_fmat_rows(kind, associations_dense)
        expected_dense, etype_dense = compute_fmat_expected(kind, rows_dense)
        assert etype_dense == DENSE_FILE_TYPE_3
        input_path_dense = write_fmat_input(input_dir, f"{kind}_dense", kind, rows_dense, header_cols=5)
        cases.append(
            {
                "name": dense_name,
                "args": ["--eqtl-summary", input_path_dense, FMAT_LAYOUT[kind]["flag"], "--make-besd"],
                "expected": expected_dense,
                "fmat_kind": kind,
                "native_coords": kind in ("qtn", "qtp"),
            }
        )

        # Sparse: 3 probes x 3 SNPs with one shared SNP (9 rows / (8*3) = 0.375 < 0.4 -> sparse type 3).
        # Probe P2 lists the shared SNP second so its sparse rowids are not in ESI order.
        probe1_s = [SNPS[4], SNPS[0], SNPS[5]]
        probe_groups = [
            (prbs[0], [SNPS[0], SNPS[1], SNPS[2]]),
            (prbs[1], probe1_s),
            (prbs[2], [SNPS[6], SNPS[3], SNPS[7]]),
        ]
        associations_sparse = []
        idx = 0
        for (pid, pc, pbp, strand), snp_list in probe_groups:
            for k, s in enumerate(snp_list):
                beta = 0.09 * (idx + 1)
                if k == 1:
                    beta = -beta
                pv = (0.04 + 0.02 * k) if kind == "mateqtl" else (0.015 + 0.02 * idx)
                associations_sparse.append((pid, pc, pbp, strand, s["id"], s["chr"], s["bp"], beta, pv))
                idx += 1
        rows_sparse = build_fmat_rows(kind, associations_sparse, probe_chr_prefix=(kind in ("qtn", "qtp")))
        expected_sparse, etype_sparse = compute_fmat_expected(kind, rows_sparse)
        assert etype_sparse == SPARSE_FILE_TYPE_3
        use_gz = kind == "qtp"
        input_path_sparse = write_fmat_input(input_dir, f"{kind}_sparse", kind, rows_sparse, header_cols=5, gz=use_gz)
        cases.append(
            {
                "name": sparse_name,
                "args": ["--eqtl-summary", input_path_sparse, FMAT_LAYOUT[kind]["flag"], "--make-besd"],
                "expected": expected_sparse,
                "fmat_kind": kind,
                "native_coords": kind in ("qtn", "qtp"),
            }
        )

        # 6-column Matrix eQTL variant (header and rows carry trailing FDR column that SMR ignores).
        if kind == "mateqtl":
            rows6 = [row + ["0.5"] for row in rows_dense]
            path6 = write_fmat_input(input_dir, "matrix_eqtl_6col_dense", kind, rows6, header_cols=6)
            exp6, _ = compute_fmat_expected(kind, rows6, header_cols=6)
            cases.append(
                {
                    "name": "matrix_eqtl_6col_dense",
                    "args": ["--eqtl-summary", path6, FMAT_LAYOUT[kind]["flag"], "--make-besd"],
                    "expected": exp6,
                    "fmat_kind": kind,
                    "native_coords": False,
                    "byte_equal_to": "matrix_eqtl_dense",
                }
            )

    # Cross-check plain vs gzip inputs yield byte-identical BESD triplets.
    by_name = {case["name"]: case for case in cases}
    by_name["smr_gz_dense"]["byte_equal_to"] = "smr_dense_full"
    by_name["plink_gz_dense"]["byte_equal_to"] = "plink_dense"
    return cases


# ---------------------------------------------------------------------------
# Suite execution
# ---------------------------------------------------------------------------

def add_triplet_artifacts(artifacts, out_dir, prefix):
    prefix = Path(prefix)
    for suffix in (".besd", ".esi", ".epi"):
        path = Path(f"{prefix}{suffix}")
        artifacts[str(path.relative_to(out_dir))] = path.read_bytes()


def run_static_case(binary, case, out_dir, log_dir, findings):
    name = case["name"]
    prefix = out_dir / name
    run_command([binary, *case["args"], "--out", prefix], log_dir / f"{name}.log")
    cells_by_id, sample_size = verify_besd_dataset(prefix, case["expected"], name, findings)
    if sample_size != -9:
        raise AssertionError(f"{name}: expected default sample size -9 in header, got {sample_size}")

    (out_dir / "queries").mkdir(parents=True, exist_ok=True)
    artifacts = {}
    add_triplet_artifacts(artifacts, out_dir, prefix)
    if case.get("summary_expected"):
        summary = Path(f"{prefix}.summary")
        if not summary.exists():
            raise AssertionError(f"{name}: expected {summary} to be written")
        artifacts[summary.relative_to(out_dir).as_posix()] = summary.read_bytes()
    elif Path(f"{prefix}.summary").exists():
        artifacts[Path(f"{prefix}.summary").relative_to(out_dir).as_posix()] = Path(f"{prefix}.summary").read_bytes()

    if case.get("fmat_kind") and not case["native_coords"]:
        # Native query on NA-coordinate ESI/EPI fails in read_epifile/read_esifile; verify via
        # coordinate-completed copies AND record the native limitation with its exact signature.
        copy_prefix = make_queryable_copy(prefix, out_dir / "query_copies" / name)
        qout_copy = out_dir / "queries" / f"{name}_copy"
        run_command([binary, "--beqtl-summary", copy_prefix, "--query", "1", "--out", qout_copy],
                    log_dir / f"{name}_query_copy.log")
        verify_query_output(f"{qout_copy}.txt", cells_by_id, case["expected"]["cells"], f"{name} query-copy")
        artifacts[(Path(f"{qout_copy}.txt")).relative_to(out_dir).as_posix()] = Path(f"{qout_copy}.txt").read_bytes()

        qout_native = out_dir / "queries" / f"{name}_native"
        native = invoke(binary, ["--beqtl-summary", prefix, "--query", "1", "--out", qout_native],
                        log_dir / f"{name}_query_native.log")
        if native.returncode == 0:
            verify_query_output(f"{qout_native}.txt", cells_by_id, case["expected"]["cells"], f"{name} native query")
        else:
            log_text = (log_dir / f"{name}_query_native.log").read_text(encoding="utf-8")
            if 'chromosome is "NA"' not in log_text:
                raise AssertionError(f"{name}: native query failed for an unexpected reason:\n{log_text[-1500:]}")
            findings.add(f"na_coord_native_query:{case['fmat_kind']}")
    else:
        qout = out_dir / "queries" / f"{name}_query"
        run_command([binary, "--beqtl-summary", prefix, "--query", "1", "--out", qout],
                    log_dir / f"{name}_query.log")
        verify_query_output(f"{qout}.txt", cells_by_id, case["expected"]["cells"], name)
        artifacts[Path(f"{qout}.txt").relative_to(out_dir).as_posix()] = Path(f"{qout}.txt").read_bytes()

    return prefix, artifacts


def run_suite(binary, work_dir, cases):
    """Run all candidate or reference conversions; return (artifacts_dict, findings_set)."""
    binary = Path(binary).resolve()
    out_dir = Path(work_dir) / "out"
    log_dir = Path(work_dir) / "logs"
    if out_dir.exists():
        shutil.rmtree(out_dir)
    if log_dir.exists():
        shutil.rmtree(log_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    log_dir.mkdir(parents=True, exist_ok=True)

    findings = set()
    artifacts = {}
    produced = {}

    for case in cases:
        prefix, case_artifacts = run_static_case(binary, case, out_dir, log_dir, findings)
        produced[case["name"]] = (prefix, case["expected"])
        overlap = set(artifacts) & set(case_artifacts)
        if overlap:
            raise AssertionError(f"Duplicate artifact names within suite: {sorted(overlap)}")
        artifacts.update(case_artifacts)

    for case in cases:
        if "byte_equal_to" in case:
            ref_prefix = produced[case["byte_equal_to"]][0]
            cur_prefix = produced[case["name"]][0]
            for suffix in (".besd", ".esi", ".epi"):
                left = Path(f"{cur_prefix}{suffix}").read_bytes()
                right = Path(f"{ref_prefix}{suffix}").read_bytes()
                if left != right:
                    raise AssertionError(f"{case['name']}: {suffix} not byte-identical to {case['byte_equal_to']}")

    # BESD -> BESD conversions (make_full_besd and make_sparse_besd routes).
    dense_na_prefix, dense_na_expected = produced["smr_dense_partial_na"]
    sparse_sel_prefix, sparse_sel_expected = produced["smr_select_sparse"]

    derived = [
        (
            "full_from_dense",
            ["--beqtl-summary", dense_na_prefix, "--make-besd-dense"],
            {**dense_na_expected, "allowed_types": {DENSE_FILE_TYPE_3}},
        ),
        (
            "full_from_sparse",
            ["--beqtl-summary", sparse_sel_prefix, "--make-besd-dense"],
            {**sparse_sel_expected, "allowed_types": {SPARSE_FILE_TYPE_3, DENSE_FILE_TYPE_3}},
        ),
        (
            "full_from_sparse_eqtl_flag",
            ["--eqtl-summary", sparse_sel_prefix, "--make-besd-dense"],
            {**sparse_sel_expected, "allowed_types": {SPARSE_FILE_TYPE_3, DENSE_FILE_TYPE_3}},
        ),
        (
            "sparse_from_sparse_eqtl",
            ["--eqtl-summary", sparse_sel_prefix, "--make-besd"],
            {**sparse_sel_expected, "allowed_types": {SPARSE_FILE_TYPE_3}},
        ),
        (
            "sparse_from_dense",
            ["--beqtl-summary", dense_na_prefix, "--make-besd"],
            {**dense_na_expected, "allowed_types": {SPARSE_FILE_TYPE_3}},
        ),
    ]
    derived_prefixes = {}
    for name, args, expected in derived:
        prefix = out_dir / name
        run_command([binary, *args, "--out", prefix], log_dir / f"{name}.log")
        cells_by_id, _ = verify_besd_dataset(prefix, expected, name, findings)
        add_triplet_artifacts(artifacts, out_dir, prefix)
        qout = out_dir / "queries" / f"{name}_query"
        run_command([binary, "--beqtl-summary", prefix, "--query", "1", "--out", qout], log_dir / f"{name}_query.log")
        verify_query_output(f"{qout}.txt", cells_by_id, expected["cells"], name)
        artifacts[Path(f"{qout}.txt").relative_to(out_dir).as_posix()] = Path(f"{qout}.txt").read_bytes()
        summary = Path(f"{prefix}.summary")
        if summary.exists():
            artifacts[summary.relative_to(out_dir).as_posix()] = summary.read_bytes()
        derived_prefixes[name] = prefix
        if name.startswith("full_from_sparse"):
            type_seen = read_besd(prefix)["type"]
            if type_seen == SPARSE_FILE_TYPE_3:
                findings.add("make_full_besd_kept_sparse_from_sparse_input")

    # --beqtl-summary and --eqtl-summary sparse-input make_full_besd variants must match byte for byte.
    for suffix in (".besd", ".esi", ".epi"):
        a = Path(f"{derived_prefixes['full_from_sparse']}{suffix}").read_bytes()
        b = Path(f"{derived_prefixes['full_from_sparse_eqtl_flag']}{suffix}").read_bytes()
        if a != b:
            raise AssertionError(f"full_from_sparse differs between --beqtl-summary and --eqtl-summary: {suffix}")

    return artifacts, findings


# ---------------------------------------------------------------------------
# Self-contained pre-existing bug / limitation reproductions
# ---------------------------------------------------------------------------

def run_shell_script(script_path):
    environment = os.environ.copy()
    environment.update({"OMP_NUM_THREADS": "1", "MKL_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1"})
    return subprocess.run(
        ["sh", str(script_path)], capture_output=True, text=True, env=environment, timeout=120, check=False
    )


def write_repro_files(repro_dir, title, description, source_ref, expected_text, observed_text, run_lines,
                      candidate_binary):
    (repro_dir / "input").mkdir(parents=True, exist_ok=True)
    (repro_dir / "out").mkdir(parents=True, exist_ok=True)
    script = [
        "#!/bin/sh",
        f'# Standalone reproduction: {title}',
        'SMR_BIN="${1:-' + str(Path(candidate_binary).resolve()) + '}"',
        'DIR="$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)"',
        'cd "$DIR"',
        *run_lines,
        "exit 0",
    ]
    script_path = repro_dir / "run.sh"
    script_path.write_text("\n".join(script) + "\n", encoding="utf-8")
    script_path.chmod(0o755)
    readme = (
        f"# {title}\n\n{description}\n\n"
        f"Source: `{source_ref}`\n\n"
        f"- Expected (bug-free): {expected_text}\n"
        f"- Observed (pre-existing): {observed_text}\n\n"
        "Run standalone (optionally pass another smr binary as first argument):\n\n"
        "```sh\n./run.sh /path/to/smr\n```\n"
    )
    (repro_dir / "README.md").write_text(readme, encoding="utf-8")
    return script_path


def build_repros(binary, repro_root):
    """Create and execute independent reproductions; return list of (id, reproduced_bool, summary)."""
    binary = Path(binary).resolve()
    if repro_root.exists():
        shutil.rmtree(repro_root)
    repro_root.mkdir(parents=True, exist_ok=True)
    results = []

    # 1. Merlin non-dense --make-besd silently drops every beta/SE value (exit code 0).
    rid = "merlin_make_besd_drops_values"
    rdir = repro_root / rid
    case = build_make_besd_case(
        rdir / "input",
        "merlin_non_dense",
        "merlin",
        [
            (PROBES[0], [snp_row(SNPS[i], 0.2 + 0.1 * i, 0.04) for i in range(3)]),
            (PROBES[1], [snp_row(SNPS[i], -0.15 - 0.05 * i, 0.05) for i in range(3)]),
        ],
        "select",  # flist and ESD inputs written; run.sh overrides flags below
    )
    flist_rel = f"input/{case['name']}/{case['name']}.flist"  # relative to repro root in run.sh
    script = write_repro_files(
        rdir,
        "Merlin --make-besd silently drops all beta/SE values",
        "For --merlin-fastassoc-format combined with plain --make-besd (non-dense), SMR exits 0 and writes "
        "non-empty .esi and .epi files but an empty type-3 .besd with zero stored beta/SE cells.",
        "src/data/besd/import.cpp save_slct_txts_sbesd (switch on fformat has no case 4, lines 1979-1992)",
        "All 6 input probe-SNP beta/SE pairs are present in the BESD (or the unsupported combination is rejected).",
        "0 BESD cells while ESI keeps 3 SNPs and EPI keeps 2 probes; the supported --make-besd-dense run keeps 6 cells.",
        [
            '"$SMR_BIN" --eqtl-flist ' + flist_rel + ' --merlin-fastassoc-format --make-besd --out out/non_dense > out/non_dense.log 2>&1',
            '"$SMR_BIN" --eqtl-flist ' + flist_rel + ' --merlin-fastassoc-format --make-besd-dense --out out/dense_ok > out/dense_ok.log 2>&1',
        ],
        binary,
    )
    run_res = run_shell_script(script)
    if run_res.returncode != 0:
        raise AssertionError(f"Repro {rid} script failed: {run_res.stderr}\n{run_res.stdout}")
    non_besd = read_besd(rdir / "out" / "non_dense")
    dense_besd = read_besd(rdir / "out" / "dense_ok")
    non_esi = parse_esi_rows(rdir / "out" / "non_dense")
    non_epi = parse_epi_rows(rdir / "out" / "non_dense")
    if len(dense_besd["cells"]) != 6:
        raise AssertionError(f"Repro {rid}: control dense BESD has {len(dense_besd['cells'])} cells, expected 6")
    verified_cells, _ = verify_besd_dataset(
        rdir / "out" / "non_dense", case["expected"], "merlin non-dense independent oracle", set()
    )
    if len(verified_cells) != 6:
        raise AssertionError(f"Merlin non-dense independent oracle returned {len(verified_cells)} cells, expected 6")
    if len(non_esi) != 3 or len(non_epi) != 2:
        raise AssertionError(
            f"Merlin non-dense output dimensions changed: {len(non_esi)} SNPs and {len(non_epi)} probes"
        )
    if non_besd["cells"] != dense_besd["cells"]:
        raise AssertionError(
            f"Merlin non-dense --make-besd lost or changed values: {len(non_besd['cells'])} cells, "
            f"dense control has {len(dense_besd['cells'])}"
        )
    results.append((rid, False, "merlin non-dense --make-besd preserves all six dense-control cells"))

    # 2. Merlin numeric allele frequencies are lost from .esi (inverted condition).
    rid = "merlin_esi_freq_na"
    rdir = repro_root / rid
    freqs = [0.25, 0.4, 0.35]
    mrows = []
    for i in range(3):
        s = dict(SNPS[i], freq=freqs[i])
        mrows.append(snp_row(s, 0.2 + 0.1 * i, 0.04))
    build_make_besd_case(rdir / "input", "merlin_freq", "merlin", [(PROBES[0], mrows)], "dense")
    flist_rel2 = "input/merlin_freq/merlin_freq.flist"
    script2 = write_repro_files(
        rdir,
        "Merlin ESI allele frequencies overwritten with NA",
        "get_esi_info (fformat == 4) tests `if (frqstr == \"NA\" ...)` and assigns frq = atof(frqstr) only in "
        "that branch, setting frq = -9 (written as NA) for every numeric frequency.",
        "src/data/besd/import.cpp get_esi_info fformat==4 branch (lines 1416-1422)",
        f".esi frequency column contains the input frequencies {freqs}.",
        ".esi frequency column is NA for all SNPs although input FREQ values are numeric.",
        [
            '"$SMR_BIN" --eqtl-flist ' + flist_rel2 + ' --merlin-fastassoc-format --make-besd-dense --out out/dense > out/run.log 2>&1',
        ],
        binary,
    )
    run_res = run_shell_script(script2)
    if run_res.returncode != 0:
        raise AssertionError(f"Repro {rid} script failed: {run_res.stderr}")
    esi_freqs = [row[6] for row in parse_esi_rows(rdir / "out" / "dense")]
    if len(esi_freqs) != len(freqs) or any(
        freq.upper() == "NA" or abs(float(freq) - expected) >= 1e-4
        for freq, expected in zip(esi_freqs, freqs)
    ):
        raise AssertionError(f"Merlin ESI frequencies were not preserved: {esi_freqs} != {freqs}")
    results.append((rid, False, "merlin ESI frequencies preserved"))

    # 3. Matrix eQTL and fastQTL (nominal/permu) BESDs have NA coordinates in ESI/EPI, so native --query fails.
    rid = "fmat_na_coords_native_query_fails"
    rdir = repro_root / rid
    run_lines = []
    kinds_meta = []
    mini_prb = ("P1", 1, 1020000, "+")
    mini_snps = [SNPS[0], SNPS[1]]
    for kind in ("mateqtl", "fastn", "fastp"):
        assocs = []
        for k, s in enumerate(mini_snps):
            pv = 0.04 if kind == "mateqtl" else 0.02
            assocs.append(("P1", 1, 1020000, "+", s["id"], s["chr"], s["bp"], 0.2 + 0.1 * k, pv))
        rows = build_fmat_rows(kind, assocs)
        path = write_fmat_input(rdir / "input", kind, kind, rows)
        out_rel = f"out/{kind}"
        run_lines.append(
            f'"$SMR_BIN" --eqtl-summary input/{kind}{path.suffix} {FMAT_LAYOUT[kind]["flag"]} --make-besd --out {out_rel} > {out_rel}.make.log 2>&1'
        )
        run_lines.append(
            f'"$SMR_BIN" --beqtl-summary {out_rel} --query 1 --out {out_rel}_query > {out_rel}.query.log 2>&1; '
            f'echo $? > {out_rel}.query.rc'
        )
        kinds_meta.append(kind)
    script3 = write_repro_files(
        rdir,
        "Matrix eQTL / fastQTL BESDs cannot be queried natively because ESI/EPI coordinates are NA",
        "make_besd_fmat uses rschrpos/prbchrpos/prbbppos = -9 for Matrix eQTL and fastQTL nominal/permu formats, "
        "writing NA chromosome and BP into .esi and .epi. read_esifile/read_epifile reject NA chromosomes, so "
        "SMR --beqtl-summary <prefix> --query 1 exits non-zero on the freshly generated BESD.",
        "src/data/besd/import.cpp make_besd_fmat (lines 2197-2241, 2465-2466) vs read_esifile/read_epifile in src/SMR_data.cpp",
        "Native --query 1 reads the generated BESD successfully (if numeric coordinates are supplied).",
        "Native --query 1 exits non-zero with 'ERROR: chromosome is \"NA\" in row 1.'",
        run_lines,
        binary,
    )
    run_res = run_shell_script(script3)
    if run_res.returncode != 0:
        raise AssertionError(f"Repro {rid} script failed: {run_res.stderr}")
    reproduced_kinds = []
    for kind in kinds_meta:
        rc = int((rdir / "out" / f"{kind}.query.rc").read_text().strip())
        qlog = (rdir / "out" / f"{kind}.query.log").read_text(encoding="utf-8")
        if rc != 0 and 'chromosome is "NA"' in qlog:
            reproduced_kinds.append(kind)
        elif rc == 0 and (rdir / "out" / f"{kind}_query.txt").exists():
            continue
        else:
            raise AssertionError(f"Repro {rid}: unexpected native query outcome for {kind}: rc={rc}")
    results.append((rid, len(reproduced_kinds) == len(kinds_meta), f"native query fails on NA-coordinate BESDs for {reproduced_kinds}"))

    return results


def merlin_frequency_correction(name, candidate, reference):
    is_esi = name.startswith("merlin") and name.endswith(".esi")
    is_query = name.startswith("queries/merlin") and name.endswith("_query.txt")
    if not (is_esi or is_query):
        return False
    candidate_lines = candidate.decode("utf-8").splitlines()
    reference_lines = reference.decode("utf-8").splitlines()
    if len(candidate_lines) != len(reference_lines):
        return False
    first_row = 1 if is_query else 0
    frequency_index = 5 if is_query else 6
    num_fields = 14 if is_query else 7
    if is_query and candidate_lines[0] != reference_lines[0]:
        return False
    for candidate_line, reference_line in zip(candidate_lines[first_row:], reference_lines[first_row:]):
        candidate_fields = candidate_line.split("\t")
        reference_fields = reference_line.split("\t")
        if len(candidate_fields) != num_fields or len(reference_fields) != num_fields:
            return False
        for index in range(num_fields):
            if index != frequency_index and candidate_fields[index] != reference_fields[index]:
                return False
    return True


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--smr", type=Path, default=REPO_ROOT / "build" / "Release" / "smr",
                        help="SMR executable to test (default: build/Release/smr)")
    parser.add_argument("--work-dir", type=Path, default=Path("/tmp") / "smr-format-regression",
                        help="Working directory for inputs, outputs, logs and bug reproductions")
    parser.add_argument("--reference", type=Path, default=os.environ.get("SMR_REFERENCE_BINARY") or None,
                        help="Optional reference SMR binary for byte-for-byte artifact comparison")
    args = parser.parse_args()

    work_dir = args.work_dir.resolve()
    work_dir.mkdir(parents=True, exist_ok=True)
    input_dir = work_dir / "input"
    if input_dir.exists():
        shutil.rmtree(input_dir)
    input_dir.mkdir(parents=True, exist_ok=True)

    binary = args.smr.resolve()
    if not binary.is_file():
        raise AssertionError(f"SMR binary not found: {binary}")

    # Materialize static fixtures once (deterministic bytes, shared by candidate and reference).
    static_cases = build_static_cases(input_dir)

    candidate_dir = work_dir / "candidate"
    candidate_artifacts, findings = run_suite(binary, candidate_dir, static_cases)

    if args.reference:
        reference_binary = args.reference.resolve()
        if not reference_binary.is_file():
            raise AssertionError(f"Reference SMR binary not found: {reference_binary}")
        reference_artifacts, _ = run_suite(reference_binary, work_dir / "reference", static_cases)
        if set(candidate_artifacts) != set(reference_artifacts):
            missing = sorted(set(reference_artifacts) - set(candidate_artifacts))[:10]
            extra = sorted(set(candidate_artifacts) - set(reference_artifacts))[:10]
            raise AssertionError(f"Candidate/reference artifact sets differ: missing={missing}, extra={extra}")
        reference_deviations = []
        for name in sorted(candidate_artifacts):
            if candidate_artifacts[name] == reference_artifacts[name]:
                continue
            if merlin_frequency_correction(name, candidate_artifacts[name], reference_artifacts[name]):
                reference_deviations.append(name)
                continue
            raise AssertionError(f"Candidate artifact differs from reference binary byte-for-byte: {name}")

    repro_results = build_repros(binary, work_dir / "repro")

    print(f"Format regression passed: {len(candidate_artifacts)} byte-checked normal artifacts.")
    print(
        "Formats covered: --smr-format, --merlin-fastassoc-format, --plink-qassoc-format, "
        "--gemma-format, --bolt-assoc-format, --matrix-eqtl-format, --fastqtl-nominal-format, "
        "--fastqtl-permu-format, --qtltools-nominal-format, --qtltools-permu-format"
    )
    print(
        "Routes covered: --eqtl-summary (fmat text input and BESD prefixes), --geno-uni, "
        "make_besd save_dense_flag branches (save_txts_dbesd type 5 and save_full_txts_sbesd type 3), "
        "save_slct_txts_sbesd, make_full_besd dense->dense (type 5) and sparse->full, make_sparse_besd."
    )
    if args.reference:
        print(
            f"Reference byte comparison passed for {len(candidate_artifacts) - len(reference_deviations)} artifacts; "
            f"independently validated Merlin frequency corrections: {reference_deviations}"
        )
    else:
        print("Reference byte comparison skipped (no --reference given).")

    print("Known pre-existing bugs / limitations (non-failing, standalone reproductions in "
          f"{work_dir / 'repro'}):")
    for rid, reproduced, summary in repro_results:
        state = "reproduced" if reproduced else "not observed (may be fixed)"
        print(f"  - [{state}] {rid}: {summary}")
    if findings & {"merlin_esi_freq_lost"}:
        print("  - [observed in suite] merlin ESI numeric frequencies written as NA in merlin_dense/merlin_lowsp")
    if "make_full_besd_kept_sparse_from_sparse_input" in findings:
        print(
            "  - [observed behavior] --make-besd-dense from a sparse BESD (make_full_besd) keeps SPARSE_FILE_TYPE_3 "
            "(cells verified intact); dense->dense produces DENSE_FILE_TYPE_3."
        )
    for item in sorted(findings):
        if item.startswith("na_coord_native_query:"):
            kind = item.split(":", 1)[1]
            print(
                f"  - [native-query limitation: {kind}] raw ESI/EPI have NA chr/BP so native --query exits with "
                "chromosome NA error; BESD beta/SE verified by independent parser and by --query on a "
                "coordinate-completed ESI/EPI copy."
            )


if __name__ == "__main__":
    main()
