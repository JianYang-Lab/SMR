#!/usr/bin/env python3
"""Reader and format-validation error-branch regression for SMR.

Exercises the readers in src/SMR_data.cpp (GWAS, ESI/EPI, BESD, BLD validation,
minimal PLINK FAM/BIM/BED fixtures) with minimal synthetic files created by
Python stdlib only.  Every scenario runs in its own directory; negative cases
assert both an exact exit code and a stable diagnostic substring.

Usage:
  python3 tests/run_reader_regression.py --smr build/Release/smr \
      --work-dir /tmp/opencode/smr-reader-regression \
      [--reference /path/to/reference/smr]

Only expected-compatible positive scenarios are compared byte-for-byte with
--reference (or SMR_REFERENCE_BINARY).  Known broken/incompatible outputs are
never used as positive oracles.
"""

import argparse
import math
import os
import shutil
import struct
import subprocess
import sys
from pathlib import Path

SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from run_regression import (
    DENSE_FILE_TYPE_3,
    SPARSE_FILE_TYPE_3,
    read_table,
)

RESERVED_UNITS = 16
DENSE_FILE_TYPE_1 = 0
SPARSE_FILE_TYPE_3F = 0x40400000
OLD_SPARSE_TYPE = 0x40000000
OLD_FLOAT_SPARSE = 0x3F800000
UNSUPPORTED_TYPE = 0x12345678

SNPS = [
    {"chr": 1, "id": "rs1", "gd": 0, "bp": 1_000_000, "a1": "A", "a2": "G", "freq": 0.25},
    {"chr": 1, "id": "rs2", "gd": 0, "bp": 1_100_000, "a1": "C", "a2": "T", "freq": 0.25},
]
PROBES = [
    {"chr": 1, "id": "P1", "gd": 0, "bp": 1_000_000, "gene": "G1", "orien": "+"},
    {"chr": 1, "id": "P2", "gd": 0, "bp": 1_100_000, "gene": "G2", "orien": "-"},
]
CELLS_FULL = {
    (0, 0): (-1.5, 0.1),
    (0, 1): (0.8, 0.1),
    (1, 0): (0.2, 0.05),
    (1, 1): (1.2, 0.1),
}
CELLS_SPARSE_EMPTY_PROBE = {
    (0, 0): (-1.5, 0.1),
    (0, 1): (0.8, 0.1),
}


# ---------------------------------------------------------------------------
# Small fixture writers
# ---------------------------------------------------------------------------

def write_text(path, lines):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    if isinstance(lines, str):
        path.write_text(lines, encoding="utf-8")
    else:
        path.write_text("".join(line + "\n" for line in lines), encoding="utf-8")


def write_bytes(path, data):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(data)


def copy_triad(source, destination):
    source = Path(source)
    destination = Path(destination)
    for suffix in (".besd", ".esi", ".epi"):
        src = source.with_suffix(suffix)
        dst = destination.with_suffix(suffix)
        dst.parent.mkdir(parents=True, exist_ok=True)
        if src.exists():
            shutil.copy2(src, dst)
        elif dst.exists():
            dst.unlink()


def esi_text(snps=SNPS):
    return [
        "\t".join(str(s[k]) for k in ("chr", "id", "gd", "bp", "a1", "a2", "freq"))
        for s in snps
    ]


def epi_text(probes=PROBES):
    return [
        "\t".join(str(p[k]) for k in ("chr", "id", "gd", "bp", "gene", "orien"))
        for p in probes
    ]


def write_triplet_text(prefix, snps=SNPS, probes=PROBES):
    prefix = Path(prefix)
    write_text(prefix.with_suffix(".esi"), esi_text(snps))
    write_text(prefix.with_suffix(".epi"), epi_text(probes))


def sparse_payload(cells, n_probes, n_snps):
    columns = [0] * (2 * n_probes + 1)
    row_ids = []
    values = []
    cur = 0
    for probe_index in range(n_probes):
        items = sorted(
            (snp_index, pair)
            for (p_idx, snp_index), pair in cells.items()
            if p_idx == probe_index
        )
        count = len(items)
        columns[2 * probe_index] = cur
        columns[2 * probe_index + 1] = cur + count
        columns[2 * probe_index + 2] = cur + 2 * count
        cur += 2 * count
        row_ids.extend(snp_index for snp_index, _ in items)
        row_ids.extend(snp_index for snp_index, _ in items)
        values.extend(pair[0] for _, pair in items)
        values.extend(pair[1] for _, pair in items)
    return columns, row_ids, values


def write_dense3(prefix, snps=SNPS, probes=PROBES, cells=CELLS_FULL, sample_size=-9):
    prefix = Path(prefix)
    write_triplet_text(prefix, snps, probes)
    header = [DENSE_FILE_TYPE_3, sample_size, len(snps), len(probes)] + [-9] * 12
    buffer = bytearray(struct.pack("=16i", *header))
    for probe_index in range(len(probes)):
        betas = []
        ses = []
        for snp_index in range(len(snps)):
            if (probe_index, snp_index) in cells:
                beta, se = cells[(probe_index, snp_index)]
            else:
                beta, se = 0.0, -9.0
            betas.append(beta)
            ses.append(se)
        buffer += struct.pack(f"={2 * len(snps)}f", *(betas + ses))
    write_bytes(prefix.with_suffix(".besd"), buffer)


def write_dense1(prefix, snps=SNPS, probes=PROBES, cells=CELLS_FULL):
    prefix = Path(prefix)
    write_triplet_text(prefix, snps, probes)
    buffer = bytearray(struct.pack("=I", DENSE_FILE_TYPE_1))
    for probe_index in range(len(probes)):
        betas = []
        ses = []
        for snp_index in range(len(snps)):
            if (probe_index, snp_index) in cells:
                beta, se = cells[(probe_index, snp_index)]
            else:
                beta, se = 0.0, -9.0
            betas.append(beta)
            ses.append(se)
        buffer += struct.pack(f"={2 * len(snps)}f", *(betas + ses))
    write_bytes(prefix.with_suffix(".besd"), buffer)


def write_sparse3(prefix, snps=SNPS, probes=PROBES, cells=CELLS_FULL, sample_size=-9):
    prefix = Path(prefix)
    write_triplet_text(prefix, snps, probes)
    columns, row_ids, values = sparse_payload(cells, len(probes), len(snps))
    header = [SPARSE_FILE_TYPE_3, sample_size, len(snps), len(probes)] + [-9] * 12
    buffer = bytearray(struct.pack("=16i", *header))
    buffer += struct.pack("=Q", len(values))
    buffer += struct.pack(f"={len(columns)}Q", *columns)
    if row_ids:
        buffer += struct.pack(f"={len(row_ids)}I", *row_ids)
    if values:
        buffer += struct.pack(f"={len(values)}f", *values)
    write_bytes(prefix.with_suffix(".besd"), buffer)


def write_sparse3f(prefix, snps=SNPS, probes=PROBES, cells=CELLS_FULL):
    prefix = Path(prefix)
    write_triplet_text(prefix, snps, probes)
    columns, row_ids, values = sparse_payload(cells, len(probes), len(snps))
    buffer = bytearray(struct.pack("=IQ", SPARSE_FILE_TYPE_3F, len(values)))
    buffer += struct.pack(f"={len(columns)}Q", *columns)
    if row_ids:
        buffer += struct.pack(f"={len(row_ids)}I", *row_ids)
    if values:
        buffer += struct.pack(f"={len(values)}f", *values)
    write_bytes(prefix.with_suffix(".besd"), buffer)


def write_old_u32_sparse(prefix, snps=SNPS, probes=PROBES, cells=CELLS_FULL):
    prefix = Path(prefix)
    write_triplet_text(prefix, snps, probes)
    columns, row_ids, values = sparse_payload(cells, len(probes), len(snps))
    buffer = bytearray(struct.pack("=IQ", OLD_SPARSE_TYPE, len(values)))
    buffer += struct.pack(f"={len(columns)}I", *columns)
    if row_ids:
        buffer += struct.pack(f"={len(row_ids)}I", *row_ids)
    if values:
        buffer += struct.pack(f"={len(values)}f", *values)
    write_bytes(prefix.with_suffix(".besd"), buffer)


def write_old_float_sparse(prefix, snps=SNPS, probes=PROBES, cells=CELLS_FULL):
    prefix = Path(prefix)
    write_triplet_text(prefix, snps, probes)
    columns, row_ids, values = sparse_payload(cells, len(probes), len(snps))
    buffer = bytearray(struct.pack("=ff", 1.0, float(len(values))))
    buffer += struct.pack(f"={len(columns)}f", *[float(v) for v in columns])
    if row_ids:
        buffer += struct.pack(f"={len(row_ids)}f", *[float(v) for v in row_ids])
    if values:
        buffer += struct.pack(f"={len(values)}f", *values)
    write_bytes(prefix.with_suffix(".besd"), buffer)


def patch_header_int(prefix, index, value):
    path = Path(prefix).with_suffix(".besd")
    data = bytearray(path.read_bytes())
    struct.pack_into("=i", data, index * 4, value)
    path.write_bytes(data)


def append_besd_bytes(prefix, count=4):
    path = Path(prefix).with_suffix(".besd")
    with path.open("ab") as handle:
        handle.write(b"\x00" * count)


def truncate_besd(prefix, count):
    path = Path(prefix).with_suffix(".besd")
    data = path.read_bytes()
    path.write_bytes(data[:-count])


def pack_plink_bed(rows):
    """rows: list of 2-bit PLINK SNP-major genotype rows (one byte per 4 inds)."""
    return b"\x6c\x1b\x01" + b"".join(bytes(row) for row in rows)


def write_plink(prefix, fam_lines=None, bim_lines=None, bed_bytes=None):
    prefix = Path(prefix)
    prefix.parent.mkdir(parents=True, exist_ok=True)
    if fam_lines is not None:
        write_text(prefix.with_suffix(".fam"), fam_lines)
    if bim_lines is not None:
        write_text(prefix.with_suffix(".bim"), bim_lines)
    if bed_bytes is not None:
        write_bytes(prefix.with_suffix(".bed"), bed_bytes)


def write_qtl_list(path, prefix, qtl_name="reader"):
    write_text(path, f"{qtl_name} {prefix} TRUE")


# ---------------------------------------------------------------------------
# Fixture construction
# ---------------------------------------------------------------------------

def build_fixtures(work_dir):
    fixture_root = work_dir / "fixtures"
    if fixture_root.exists():
        shutil.rmtree(fixture_root)
    fixture_root.mkdir(parents=True)
    fx = {"root": fixture_root}

    # --- Shared base tables -------------------------------------------------
    base_gwas = fixture_root / "gwas" / "base.ma"
    write_text(
        base_gwas,
        [
            "SNP A1 A2 Freq b se p N",
            "rs1 A G 0.25 0.5 0.05 1e-20 1000",
            "rs2 C T 0.25 0.4 0.05 1e-15 1000",
        ],
    )
    fx["gwas"] = base_gwas

    gwas_freq_high = fixture_root / "gwas" / "freq_high.ma"
    write_text(
        gwas_freq_high,
        [
            "SNP A1 A2 Freq b se p N",
            "rs1 A G 0.55 0.5 0.05 1e-20 1000",
            "rs2 C T 0.25 0.4 0.05 1e-15 1000",
        ],
    )
    fx["gwas_freq_high"] = gwas_freq_high

    # GWAS parser negative fixtures.
    gwas_cases = {
        "empty_first_row": "\nSNP A1 A2 Freq b se p N\nrs1 A G 0.25 0.5 0.05 1e-20 1000\n",
        "bad_header": "NOT_SNP A1 A2 Freq b se p N\nrs1 A G 0.25 0.5 0.05 1e-20 1000\n",
        "bad_columns": "SNP A1 A2 Freq b se p N\nrs1 A G 0.25 0.5\n",
        "na_snp": "SNP A1 A2 Freq b se p N\nNA A G 0.25 0.5 0.05 1e-20 1000\n",
        "na_allele1": "SNP A1 A2 Freq b se p N\nrs1 NA G 0.25 0.5 0.05 1e-20 1000\n",
        "na_allele2": "SNP A1 A2 Freq b se p N\nrs1 A NA 0.25 0.5 0.05 1e-20 1000\n",
    }
    for name, text in gwas_cases.items():
        path = fixture_root / "gwas" / f"{name}.ma"
        write_text(path, text)
        fx[f"gwas_{name}"] = path

    gwas_warnings = fixture_root / "gwas" / "warnings.ma"
    write_text(
        gwas_warnings,
        [
            "SNP A1 A2 Freq b se p N",
            "",
            "rs1 A G 0.25 0.5 0.05 1e-20 1000",
            "rs1 A G 0.25 0.5 0.05 1e-20 1000",
            "rs_na_freq G T NA 0.1 0.05 0.1 100",
            "rs_na_beta G T 0.25 NA 0.05 0.1 100",
            "rs_na_se G T 0.25 0.1 NA 0.1 100",
        ],
    )
    fx["gwas_warnings"] = gwas_warnings

    # --- Minimal PLINK reference panel -------------------------------------
    fam_lines = [
        "F1 I1 0 0 1 -9",
        "F1 I2 0 0 2 -9",
        "F1 I3 0 0 1 -9",
        "F1 I4 0 0 2 -9",
        "F1 I5 0 0 1 -9",
        "F1 I6 0 0 2 -9",
        "F1 I7 0 0 1 -9",
        "F1 I8 0 0 2 -9",
    ]
    bim_lines = [
        "1 rs1 0 1000000 A G",
        "1 rs2 0 1100000 C T",
    ]
    # PLINK codes: 00=hom A1(2 copies), 10=het(1), 11=hom A2(0), 01=missing.
    # For 8 individuals, each SNP row is 2 bytes.
    # rs1: [2,2,0,0,0,0,0,0] => codes [0,0,3,3,3,3,3,3] freq 4/16=0.25
    # rs2: [2,1,1,0,0,0,0,0] => codes [0,2,2,3,3,3,3,3] freq 4/16=0.25
    bed_rows = [(0xF0, 0xFF), (0xE8, 0xFF)]
    plink = fixture_root / "plink" / "reference"
    write_plink(plink, fam_lines, bim_lines, pack_plink_bed(bed_rows))
    fx["plink"] = plink

    # PLINK corruption variants.
    write_plink(
        fixture_root / "plink_bad_fam" / "reference",
        fam_lines[:-1] + ["F1 I8 0 0 2 -9", "F1 I1 0 0 1 -9"],
    )
    fx["plink_dup_fam"] = fixture_root / "plink_bad_fam" / "reference"

    write_plink(
        fixture_root / "plink_missing_fam" / "reference",
        fam_lines=None,
        bim_lines=bim_lines,
        bed_bytes=pack_plink_bed(bed_rows),
    )
    fx["plink_missing_fam"] = fixture_root / "plink_missing_fam" / "reference"

    write_plink(
        fixture_root / "plink_dup_bim" / "reference",
        fam_lines=fam_lines,
        bim_lines=["1 rs1 0 1000000 A G", "1 rs1 0 1100000 C T"],
        bed_bytes=pack_plink_bed(bed_rows),
    )
    fx["plink_dup_bim"] = fixture_root / "plink_dup_bim" / "reference"

    write_plink(
        fixture_root / "plink_missing_bim" / "reference",
        fam_lines=fam_lines,
        bim_lines=None,
        bed_bytes=pack_plink_bed(bed_rows),
    )
    fx["plink_missing_bim"] = fixture_root / "plink_missing_bim" / "reference"

    write_plink(
        fixture_root / "plink_missing_bed" / "reference",
        fam_lines=fam_lines,
        bim_lines=bim_lines,
        bed_bytes=None,
    )
    fx["plink_missing_bed"] = fixture_root / "plink_missing_bed" / "reference"

    write_plink(
        fixture_root / "plink_bad_bed" / "reference",
        fam_lines=fam_lines,
        bim_lines=bim_lines,
        bed_bytes=b"\x00\x01\x02" + bytes([0xF0, 0xFF, 0xE8, 0xFF]),
    )
    fx["plink_bad_bed"] = fixture_root / "plink_bad_bed" / "reference"

    write_plink(
        fixture_root / "plink_short_bed" / "reference",
        fam_lines=fam_lines,
        bim_lines=bim_lines,
        bed_bytes=b"\x6c\x1b\x01\xf0",
    )
    fx["plink_short_bed"] = fixture_root / "plink_short_bed" / "reference"

    # Autosomal (chr1) and X-linked (chr23) SNPs sharing the same packed genotypes:
    # males (sex 1) hom A2, females (sex 2) hom A1 -> xfac weighting separates is_x from is_autosome.
    plink_x_bim = [
        "1 rs1 0 1000000 A G",
        "1 rs2 0 1050000 A G",
        "23 rsx1 0 1000000 A G",
        "23 rsx2 0 1050000 A G",
    ]
    plink_x = fixture_root / "plink_x" / "reference"
    write_plink(plink_x, fam_lines, plink_x_bim, pack_plink_bed([(0x33, 0x33)] * 4))
    fx["plink_x"] = plink_x

    # --- Simple list files ---------------------------------------------------
    list_dir = fixture_root / "lists"
    write_text(list_dir / "p1.list", "P1")
    write_text(list_dir / "rs1.list", "rs1")
    write_text(list_dir / "rs2.list", "rs2")
    write_text(list_dir / "unknown_snp.list", "rsMISSING")
    write_text(list_dir / "unknown_probe.list", "P_MISSING")
    write_text(list_dir / "bad_snpprb_three.txt", "rs1 P1 extra")
    write_text(list_dir / "dup_snpprb.txt", ["rs1 P1", "rs2 P1"])
    fx["list_p1"] = list_dir / "p1.list"
    fx["list_rs1"] = list_dir / "rs1.list"
    fx["list_rs2"] = list_dir / "rs2.list"
    fx["list_unknown_snp"] = list_dir / "unknown_snp.list"
    fx["list_unknown_probe"] = list_dir / "unknown_probe.list"
    fx["bad_snpprb_three"] = list_dir / "bad_snpprb_three.txt"
    fx["dup_snpprb"] = list_dir / "dup_snpprb.txt"

    # --- Base and mutated BESD triplets -------------------------------------
    eqtl = fixture_root / "eqtl" / "base"
    write_dense3(eqtl)
    fx["eqtl"] = eqtl

    dense_sample = fixture_root / "eqtl" / "dense_sample500"
    write_dense3(dense_sample, sample_size=500)
    fx["dense_sample500"] = dense_sample

    dense_snp_mismatch = fixture_root / "eqtl" / "dense_snp_mismatch"
    write_dense3(dense_snp_mismatch)
    patch_header_int(dense_snp_mismatch, 2, 3)
    fx["dense_snp_mismatch"] = dense_snp_mismatch

    dense_probe_mismatch = fixture_root / "eqtl" / "dense_probe_mismatch"
    write_dense3(dense_probe_mismatch)
    patch_header_int(dense_probe_mismatch, 3, 3)
    fx["dense_probe_mismatch"] = dense_probe_mismatch

    dense_bad_size = fixture_root / "eqtl" / "dense_bad_size"
    write_dense3(dense_bad_size, sample_size=500)
    truncate_besd(dense_bad_size, 4)
    fx["dense_bad_size"] = dense_bad_size

    sparse3 = fixture_root / "eqtl" / "sparse3_sample500"
    write_sparse3(sparse3, cells=CELLS_SPARSE_EMPTY_PROBE, sample_size=500)
    fx["sparse3_sample500"] = sparse3

    sparse3_empty = fixture_root / "eqtl" / "sparse3_empty"
    write_sparse3(sparse3_empty, cells={})
    fx["sparse3_empty"] = sparse3_empty

    sparse3_snp_mismatch = fixture_root / "eqtl" / "sparse3_snp_mismatch"
    write_sparse3(sparse3_snp_mismatch, cells=CELLS_SPARSE_EMPTY_PROBE)
    patch_header_int(sparse3_snp_mismatch, 2, 3)
    fx["sparse3_snp_mismatch"] = sparse3_snp_mismatch

    sparse3_probe_mismatch = fixture_root / "eqtl" / "sparse3_probe_mismatch"
    write_sparse3(sparse3_probe_mismatch, cells=CELLS_SPARSE_EMPTY_PROBE)
    patch_header_int(sparse3_probe_mismatch, 3, 3)
    fx["sparse3_probe_mismatch"] = sparse3_probe_mismatch

    sparse3_bad_size = fixture_root / "eqtl" / "sparse3_bad_size"
    write_sparse3(sparse3_bad_size, cells=CELLS_SPARSE_EMPTY_PROBE)
    append_besd_bytes(sparse3_bad_size)
    fx["sparse3_bad_size"] = sparse3_bad_size

    sparse3f = fixture_root / "eqtl" / "sparse3f"
    write_sparse3f(sparse3f, cells=CELLS_SPARSE_EMPTY_PROBE)
    fx["sparse3f"] = sparse3f

    sparse3f_bad_size = fixture_root / "eqtl" / "sparse3f_bad_size"
    write_sparse3f(sparse3f_bad_size, cells=CELLS_SPARSE_EMPTY_PROBE)
    append_besd_bytes(sparse3f_bad_size)
    fx["sparse3f_bad_size"] = sparse3f_bad_size

    old_u32 = fixture_root / "eqtl" / "old_u32"
    write_old_u32_sparse(old_u32)
    fx["old_u32"] = old_u32

    old_u32_bad_size = fixture_root / "eqtl" / "old_u32_bad_size"
    write_old_u32_sparse(old_u32_bad_size)
    append_besd_bytes(old_u32_bad_size)
    fx["old_u32_bad_size"] = old_u32_bad_size

    old_float = fixture_root / "eqtl" / "old_float"
    write_old_float_sparse(old_float)
    fx["old_float"] = old_float

    old_float_bad_size = fixture_root / "eqtl" / "old_float_bad_size"
    write_old_float_sparse(old_float_bad_size)
    append_besd_bytes(old_float_bad_size)
    fx["old_float_bad_size"] = old_float_bad_size

    besd_missing = fixture_root / "eqtl" / "besd_missing"
    copy_triad(eqtl, besd_missing)
    besd_missing.with_suffix(".besd").unlink()
    fx["besd_missing"] = besd_missing

    besd_unsupported = fixture_root / "eqtl" / "besd_unsupported"
    write_triplet_text(besd_unsupported)
    write_bytes(besd_unsupported.with_suffix(".besd"), struct.pack("=I", UNSUPPORTED_TYPE))
    fx["besd_unsupported"] = besd_unsupported

    # --- ESI / EPI error and warning triplets -------------------------------
    esi_cases = {
        "esi_bad_cols": ["1 rs1 0 1000000 A"],
        "esi_chr_na": ["NA rs1 0 1000000 A G 0.25"],
        "esi_snp_na": ["1 NA 0 1000000 A G 0.25"],
        "esi_bp_na": ["1 rs1 0 NA A G 0.25"],
        "esi_dup_snp": esi_text([SNPS[0], {"chr": 1, "id": "rs1", "gd": 0, "bp": 1_100_000, "a1": "C", "a2": "T", "freq": 0.25}]),
    }
    for name, lines in esi_cases.items():
        prefix = fixture_root / "eqtl" / name
        copy_triad(eqtl, prefix)
        write_text(prefix.with_suffix(".esi"), lines)
        fx[name] = prefix

    epi_cases = {
        "epi_bad_cols": ["1 P1 0 1000000 G1"],
        "epi_bp_na": ["1 P1 0 NA G1 +"],
        "epi_dup_probe": epi_text([PROBES[0], {"chr": 1, "id": "P1", "gd": 0, "bp": 1_100_000, "gene": "G2", "orien": "-"}]),
    }
    for name, lines in epi_cases.items():
        prefix = fixture_root / "eqtl" / name
        copy_triad(eqtl, prefix)
        write_text(prefix.with_suffix(".epi"), lines)
        fx[name] = prefix

    # EQTl with shifted ESI frequency for frequency-QC hard-stop branches.
    eqtl_freq_shift = fixture_root / "eqtl" / "freq_shift"
    copy_triad(eqtl, eqtl_freq_shift)
    shifted = [dict(s) for s in SNPS]
    shifted[0]["freq"] = 0.5
    write_text(eqtl_freq_shift.with_suffix(".esi"), esi_text(shifted))
    fx["eqtl_freq_shift"] = eqtl_freq_shift

    # --- ESI-by-chr (multi-SMR --snp-chr) fixtures --------------------------
    chr_dir = fixture_root / "eqtl_chr"
    chr_prefix = chr_dir / "warnings"
    chr_snps = [
        {"chr": 1, "id": "rs1", "gd": 0, "bp": 1_000_000, "a1": "A", "a2": "G", "freq": 0.25},
        {"chr": 2, "id": "rs2", "gd": 0, "bp": 1_200_000, "a1": "C", "a2": "T", "freq": 0.25},
        {"chr": 1, "id": "rs1_dup", "gd": 0, "bp": 1_000_010, "a1": "A", "a2": "G", "freq": 0.25},
        {"chr": 1, "id": "rs3", "gd": 0, "bp": 1_000_020, "a1": "A", "a2": "G", "freq": 0.25},
        {"chr": 1, "id": "rs4", "gd": 0, "bp": 1_000_030, "a1": "A", "a2": "G", "freq": 0.25},
    ]
    chr_lines = [
        "1 rs1 0 1000000 A G 0.25",
        "2 rs2 0 1200000 C T 0.25",
        "1 rs1 0 1000010 A G NA",
        "1 rs3 0 1000020 NA NA",
        "1 rs4 0 1000030 A G",
    ]
    write_dense3(chr_prefix, snps=chr_snps, probes=PROBES[:1], cells={(0, 0): (-1.5, 0.1)})
    write_text(chr_prefix.with_suffix(".esi"), chr_lines)
    fx["chr_warnings"] = chr_prefix

    chr_bad_cases = {
        "chr_bad_cols": ["1 rs1 0 1000000 A"],
        "chr_na": ["NA rs1 0 1000000 A G 0.25"],
        "chr_snp_na": ["1 NA 0 1000000 A G 0.25"],
        "chr_bp_na": ["1 rs1 0 NA A G 0.25"],
    }
    for name, lines in chr_bad_cases.items():
        prefix = chr_dir / name
        write_text(prefix.with_suffix(".esi"), lines)
        fx[name] = prefix

    # --- Old/legacy and mmap BESD prefixes ---------------------------------
    mmap_dir = fixture_root / "mmap"
    mmap_dir.mkdir(parents=True, exist_ok=True)
    qtl_list_dir = fixture_root / "qtl_lists"
    qtl_list_dir.mkdir(parents=True, exist_ok=True)

    def register_mmap(name, writer, **kwargs):
        base = mmap_dir / name  # files are <base>1.{esi,epi,besd}
        writer(Path(str(base) + "1"), **kwargs)
        list_path = qtl_list_dir / f"{name}.list"
        write_qtl_list(list_path, base)
        return base, list_path

    fx["mmap"] = {}
    fx["mmap"]["dense3"] = register_mmap(
        "dense3", write_dense3, cells=CELLS_FULL, sample_size=500
    )
    fx["mmap"]["dense1"] = register_mmap("dense1", write_dense1, cells=CELLS_FULL)
    fx["mmap"]["sparse3f"] = register_mmap(
        "sparse3f", write_sparse3f, cells=CELLS_SPARSE_EMPTY_PROBE
    )
    fx["mmap"]["sparse3"] = register_mmap(
        "sparse3", write_sparse3, cells=CELLS_SPARSE_EMPTY_PROBE, sample_size=500
    )
    fx["mmap"]["old_u32"] = register_mmap("old_u32", write_old_u32_sparse, cells=CELLS_FULL)

    # mmap negative variants (all end with chromosome suffix 1).
    def register_mmap_clone(name, source_base, mutate):
        base = mmap_dir / name
        src = Path(str(source_base) + "1")
        dst = Path(str(base) + "1")
        copy_triad(src, dst)
        mutate(dst)
        list_path = qtl_list_dir / f"{name}.list"
        write_qtl_list(list_path, base)
        return base, list_path

    fx["mmap"]["missing_besd"] = register_mmap_clone(
        "missing_besd", fx["mmap"]["dense3"][0],
        lambda p: p.with_suffix(".besd").unlink(),
    )
    fx["mmap"]["dense3_snp_mismatch"] = register_mmap_clone(
        "dense3_snp_mismatch", fx["mmap"]["dense3"][0],
        lambda p: patch_header_int(p, 2, 3),
    )
    fx["mmap"]["dense3_probe_mismatch"] = register_mmap_clone(
        "dense3_probe_mismatch", fx["mmap"]["dense3"][0],
        lambda p: patch_header_int(p, 3, 3),
    )
    fx["mmap"]["dense3_bad_size"] = register_mmap_clone(
        "dense3_bad_size", fx["mmap"]["dense3"][0],
        lambda p: truncate_besd(p, 4),
    )
    fx["mmap"]["sparse3_snp_mismatch"] = register_mmap_clone(
        "sparse3_snp_mismatch", fx["mmap"]["sparse3"][0],
        lambda p: patch_header_int(p, 2, 3),
    )
    fx["mmap"]["sparse3_probe_mismatch"] = register_mmap_clone(
        "sparse3_probe_mismatch", fx["mmap"]["sparse3"][0],
        lambda p: patch_header_int(p, 3, 3),
    )
    fx["mmap"]["sparse3f_bad_size"] = register_mmap_clone(
        "sparse3f_bad_size", fx["mmap"]["sparse3f"][0],
        lambda p: append_besd_bytes(p),
    )
    fx["mmap"]["sparse3_bad_size"] = register_mmap_clone(
        "sparse3_bad_size", fx["mmap"]["sparse3"][0],
        lambda p: append_besd_bytes(p),
    )
    fx["mmap"]["old_u32_bad_size"] = register_mmap_clone(
        "old_u32_bad_size", fx["mmap"]["old_u32"][0],
        lambda p: append_besd_bytes(p),
    )
    # Legacy float sparse is accepted by read_besdfile, but read_besdfile_mmap
    # reads raw uint32 at offset 4 instead of the float-encoded count used by
    # the legacy format, so even a valid legacy file is rejected by its size
    # check (minimal reproducer scenario below, never a positive oracle).
    fx["mmap"]["old_float_valid"] = register_mmap(
        "old_float_valid", write_old_float_sparse, cells=CELLS_FULL
    )
    fx["mmap"]["old_float_bad_size"] = register_mmap(
        "old_float_bad_size", write_old_float_sparse, cells=CELLS_FULL
    )
    append_besd_bytes(Path(str(fx["mmap"]["old_float_bad_size"][0]) + "1"))
    fx["mmap"]["unsupported"] = register_mmap_clone(
        "unsupported", fx["mmap"]["dense3"][0],
        lambda p: write_bytes(p.with_suffix(".besd"), struct.pack("=I", UNSUPPORTED_TYPE)),
    )

    # --- BLD fixtures --------------------------------------------------------
    bld_dir = fixture_root / "bld"
    bld_dir.mkdir(parents=True, exist_ok=True)
    bld_esi_lines = esi_text()

    def make_bld(name, esi=True, bld_bytes=None):
        prefix = bld_dir / name
        if esi:
            write_text(prefix.with_suffix(".esi"), bld_esi_lines)
        if bld_bytes is not None:
            write_bytes(prefix.with_suffix(".bld"), bld_bytes)
        return prefix

    header_ok = list(struct.unpack("=16i", struct.pack("=i", 0) + struct.pack("=15i", *([-9] * 15))))
    broken_bld = struct.pack("=16i", *header_ok) + struct.pack("=Q", 0)
    fx["bld_missing"] = make_bld("missing", esi=True, bld_bytes=None)
    fx["bld_short_header"] = make_bld("short_header", esi=True, bld_bytes=b"\x00" * 8)
    fx["bld_broken_size"] = make_bld("broken_size", esi=True, bld_bytes=broken_bld)
    fx["bld_missing_esi"] = make_bld("missing_esi", esi=False, bld_bytes=broken_bld)
    fx["bld_no_snp"] = make_bld("no_snp", esi=True, bld_bytes=broken_bld)

    # --- Update-frequency error inputs --------------------------------------
    uf_dir = fixture_root / "update_freq"
    uf_prefix = uf_dir / "prefix"
    copy_triad(eqtl, uf_prefix)
    fx["uf_prefix"] = uf_prefix
    for name, lines in {
        "bad_cols": ["rs1 A G"],
        "na_snp": ["NA A G 0.25"],
        "na_freq": ["rs1 A G NA"],
    }.items():
        path = uf_dir / f"{name}.frq"
        write_text(path, lines)
        fx[f"uf_{name}"] = path

    # --- Probe seq-region error inputs (read_epistartend) -------------------
    region_dir = fixture_root / "regions"
    region_cases = {
        "few_fields": ["1 P1 1000000"],
        "neg_start": ["1 P1 -1 1001000"],
        "neg_end": ["1 P1 1000000 -2"],
        "start_gt_end": ["1 P1 1001000 1000000"],
    }
    for name, lines in region_cases.items():
        path = region_dir / f"{name}.txt"
        write_text(path, lines)
        fx[f"region_{name}"] = path

    return fx


# ---------------------------------------------------------------------------
# Checkers
# ---------------------------------------------------------------------------

def expected_query_cells(cell_map=CELLS_FULL):
    out = {}
    for (probe_index, snp_index), (beta, se) in cell_map.items():
        out[(PROBES[probe_index]["id"], SNPS[snp_index]["id"])] = (beta, se)
    return out


def check_query_cells(expected):
    def checker(cwd, _combined):
        path = Path(cwd) / "query.txt"
        if not path.exists():
            raise AssertionError(f"Expected query output {path}")
        _, rows = read_table(path)
        got = {(row["Probe"], row["SNP"]): (float(row["b"]), float(row["SE"])) for row in rows}
        if set(got) != set(expected):
            raise AssertionError(f"Query cell set mismatch: got {sorted(got)}, expected {sorted(expected)}")
        for key, (exp_b, exp_se) in expected.items():
            got_b, got_se = got[key]
            if not math.isclose(got_b, exp_b, rel_tol=2e-5, abs_tol=2e-6):
                raise AssertionError(f"Query beta mismatch for {key}: {got_b} != {exp_b}")
            if not math.isclose(got_se, exp_se, rel_tol=2e-5, abs_tol=2e-6):
                raise AssertionError(f"Query SE mismatch for {key}: {got_se} != {exp_se}")
    return checker


def check_files(*names):
    def checker(cwd, _combined):
        for name in names:
            path = Path(cwd) / name
            if not path.exists() or path.stat().st_size == 0:
                raise AssertionError(f"Expected non-empty artifact {path}")
    return checker


def check_mmap_output(qtl_name="reader"):
    def checker(cwd, _combined):
        prefix = Path(cwd) / f"out_{qtl_name}_chr1"
        msmr = prefix.with_suffix(".msmr")
        for path in (msmr, prefix.with_suffix(".snps4msmr.list"), prefix.with_suffix(".prbregion4msmr.list")):
            if not path.exists():
                raise AssertionError(f"Missing mmap output {path}")
        if not msmr.read_text(encoding="utf-8").startswith("probeID\t"):
            raise AssertionError(f"Unexpected mmap .msmr header in {msmr}")
    return checker


def check_flag_listing(cwd, combined):
    marker = "flags include:\n"
    if marker not in combined:
        raise AssertionError("Missing 'flags include:' header")
    tail = combined.split(marker, 1)[1]
    lines = tail.splitlines()
    if len(lines) < 32:
        raise AssertionError(f"Expected at least 32 flag lines, got {len(lines)}")
    flag_lines = lines[:32]
    for index, line in enumerate(flag_lines):
        expected_commas = 4 if index < 31 else 2
        if line.count(",") != expected_commas or not line.endswith(","):
            raise AssertionError(f"Flag line {index} grouping mismatch: {line!r}")
        tokens = line.split(",")[:-1]
        if any(not token.startswith("--") for token in tokens):
            raise AssertionError(f"Flag line {index} has invalid flag token: {line!r}")
    if flag_lines[0] != "--bfile,--gwas-summary,--beqtl-summary,--beqtl-list,":
        raise AssertionError(f"Unexpected first flag line: {flag_lines[0]!r}")
    if flag_lines[31] != "--est-n,--opt-selection,":
        raise AssertionError(f"Unexpected last flag line: {flag_lines[31]!r}")


def check_x_freq_esi(cwd, _combined):
    esi_path = Path(cwd) / "result.esi"
    if not esi_path.exists():
        raise AssertionError(f"Missing .esi output {esi_path}")
    rows = {}
    for line in esi_path.read_text(encoding="utf-8").splitlines():
        fields = line.split("\t")
        rows[fields[1]] = fields
    expected = {
        "rs1": ("1", "0.5"),
        "rs2": ("1", "0.5"),
        "rsx1": ("X", "0.666667"),
        "rsx2": ("X", "0.666667"),
    }
    if set(rows) != set(expected):
        raise AssertionError(f".esi SNP set mismatch: {sorted(rows)}")
    for snp_id, (exp_chr, exp_freq) in expected.items():
        got_chr, got_freq = rows[snp_id][0], rows[snp_id][6]
        if got_chr != exp_chr or got_freq != exp_freq:
            raise AssertionError(
                f"{snp_id}: expected chr={exp_chr} freq={exp_freq}, got chr={got_chr} freq={got_freq}"
            )


# ---------------------------------------------------------------------------
# Scenario list
# ---------------------------------------------------------------------------

def build_cases(fx):
    cases = []

    def add(name, category, args, expected_rc=0, diagnostics=(), reference=False,
            checker=None, notes=""):
        cases.append(
            {
                "name": name,
                "category": category,
                "args": [str(a) for a in args],
                "expected_rc": expected_rc,
                "diagnostics": list(diagnostics),
                "reference": reference,
                "checker": checker,
                "notes": notes,
            }
        )

    multi_base = [
        "--smr-multi", "--heidi-off",
        "--bfile", str(fx["plink"]),
        "--gwas-summary", str(fx["gwas"]),
        "--out", "out",
    ]

    def query_args(prefix, extra=()):
        return ["--beqtl-summary", str(prefix), "--query", "1", *extra, "--out", "query"]

    def mmap_args(name, extra=()):
        _base, list_path = fx["mmap"][name]
        return [*multi_base, "--beqtl-list", str(list_path), "--beqtl-list-index", "1", *extra]

    # --- GWAS reader --------------------------------------------------------
    add(
        "gwas_parse_warnings", "GWAS reader",
        ["--smr", "--heidi-off", "--gwas-summary", fx["gwas_warnings"],
         "--beqtl-summary", fx["eqtl"], "--out", "result"],
        reference=True,
        diagnostics=(
            "WARNING: Duplicated SNP ID 'rs1' has been changed to",
            "WARNING: frequency is 'NA' in one or more rows.",
            "WARNING: effect size is 'NA' in row",
            "WARNING: standard error is 'NA' in row",
        ),
        checker=check_files("result.smr"),
        notes="blank line, duplicate ID, NA frequency/effect/SE",
    )
    add(
        "gwas_empty_first_row", "GWAS reader error",
        ["--smr", "--heidi-off", "--gwas-summary", fx["gwas_empty_first_row"],
         "--beqtl-summary", fx["eqtl"], "--out", "result"],
        expected_rc=1, diagnostics=("ERROR: the first row of the file", "is empty."),
    )
    add(
        "gwas_bad_header", "GWAS reader error",
        ["--smr", "--heidi-off", "--gwas-summary", fx["gwas_bad_header"],
         "--beqtl-summary", fx["eqtl"], "--out", "result"],
        expected_rc=1, diagnostics=('should have headers that start with "snp".',),
    )
    add(
        "gwas_bad_columns", "GWAS reader error",
        ["--smr", "--heidi-off", "--gwas-summary", fx["gwas_bad_columns"],
         "--beqtl-summary", fx["eqtl"], "--out", "result"],
        expected_rc=1, diagnostics=("column number is not correct in row 2!",),
    )
    add(
        "gwas_na_snp", "GWAS reader error",
        ["--smr", "--heidi-off", "--gwas-summary", fx["gwas_na_snp"],
         "--beqtl-summary", fx["eqtl"], "--out", "result"],
        expected_rc=1, diagnostics=("ERROR: the SNP name is 'NA' in row 2.",),
    )
    add(
        "gwas_na_allele1", "GWAS reader error",
        ["--smr", "--heidi-off", "--gwas-summary", fx["gwas_na_allele1"],
         "--beqtl-summary", fx["eqtl"], "--out", "result"],
        expected_rc=1, diagnostics=("ERROR: allele1 is 'NA' in row 2.",),
    )
    add(
        "gwas_na_allele2", "GWAS reader error",
        ["--smr", "--heidi-off", "--gwas-summary", fx["gwas_na_allele2"],
         "--beqtl-summary", fx["eqtl"], "--out", "result"],
        expected_rc=1, diagnostics=("ERROR: allele2 is 'NA' in row 2.",),
    )

    # --- ESI reader via --query --------------------------------------------
    add(
        "esi_bad_columns", "ESI reader error", query_args(fx["esi_bad_cols"]),
        expected_rc=1, diagnostics=("ERROR: the number of columns is incorrect in row 1!",),
    )
    add(
        "esi_na_chromosome", "ESI reader error", query_args(fx["esi_chr_na"]),
        expected_rc=1, diagnostics=('ERROR: chromosome is "NA" in row 1.',),
    )
    add(
        "esi_na_snp", "ESI reader error", query_args(fx["esi_snp_na"]),
        expected_rc=1, diagnostics=("ERROR: the SNP name is 'NA' in row 1.",),
    )
    add(
        "esi_na_bp", "ESI reader error", query_args(fx["esi_bp_na"]),
        expected_rc=1, diagnostics=("ERROR: SNP BP is 'NA' in row 1.",),
    )
    add(
        "esi_duplicate_snp_warning", "ESI reader warning", query_args(fx["esi_dup_snp"]),
        expected_rc=0, reference=True,
        diagnostics=("WARNING: Duplicated SNP ID 'rs1', has been changed to",),
        checker=check_files("query.txt"),
    )

    # --- EPI reader via --query --------------------------------------------
    add(
        "epi_bad_columns", "EPI reader error", query_args(fx["epi_bad_cols"]),
        expected_rc=1, diagnostics=("ERROR: the number of columns is incorrect in row 1.",),
    )
    add(
        "epi_na_bp", "EPI reader error", query_args(fx["epi_bp_na"]),
        expected_rc=1, diagnostics=('ERROR: probe BP is "NA" in row 1.',),
    )
    add(
        "epi_duplicate_probe_warning", "EPI reader warning", query_args(fx["epi_dup_probe"]),
        expected_rc=0, reference=True,
        diagnostics=('Warning: Duplicated probe ID "P1" has been changed to "P1_2".',),
        checker=check_files("query.txt"),
    )
    add(
        "query_chr_filter_positive", "ESI/EPI chromosome filter",
        query_args(fx["eqtl"], ["--chr", "1"]),
        expected_rc=0, reference=True,
        diagnostics=("SNPs are extracted from chromosome [1].", "probes are extracted from chromosome [1]."),
        checker=check_query_cells(expected_query_cells(CELLS_FULL)),
    )

    # --- shown() header/sample-size truncation ------------------------------
    show_short = fx["root"] / "show_n" / "short"
    write_bytes(Path(str(show_short) + ".besd"), b"\x01\x02")
    add(
        "show_n_short_indicator", "BESD show-n error",
        ["--beqtl-summary", show_short, "--show-n"],
        expected_rc=1, diagnostics=("ERROR: File", "read failed!"),
    )
    show_sample_short = fx["root"] / "show_n" / "sample_short"
    write_bytes(Path(str(show_sample_short) + ".besd"), struct.pack("=I", SPARSE_FILE_TYPE_3))
    add(
        "show_n_short_sample_size", "BESD show-n error",
        ["--beqtl-summary", show_sample_short, "--show-n"],
        expected_rc=1, diagnostics=("ERROR: File", "read failed!"),
    )

    # --- read_besdfile positive legacy formats & negative validation --------
    query_expected_all = expected_query_cells(CELLS_FULL)
    query_expected_subset = {("P1", "rs1"): CELLS_FULL[(0, 0)]}

    for label, key in (("old_u32", "old_u32"), ("old_float", "old_float")):
        add(
            f"query_{label}_full", "BESD legacy reader",
            query_args(fx[key]), reference=True,
            checker=check_query_cells(query_expected_all),
        )
        add(
            f"query_{label}_subset", "BESD legacy reader",
            query_args(
                fx[key],
                [
                    "--extract-probe", fx["list_p1"],
                    "--extract-snp", fx["list_rs1"],
                ],
            ),
            reference=True,
            checker=check_query_cells(query_expected_subset),
        )
        add(
            f"query_{label}_bad_size", "BESD legacy validation",
            query_args(fx[f"{key}_bad_size"]),
            expected_rc=1,
            diagnostics=("ERROR: failed in binary file check.",),
        )

    add(
        "query_dense_snp_count_mismatch", "BESD validation",
        query_args(fx["dense_snp_mismatch"]),
        expected_rc=1,
        diagnostics=("ERROR: The SNPs in your .esi file are not in consistency",),
    )
    add(
        "query_dense_probe_count_mismatch", "BESD validation",
        query_args(fx["dense_probe_mismatch"]),
        expected_rc=1,
        diagnostics=("ERROR: The probes in your .epi file are not in consistency",),
    )
    add(
        "query_sparse_snp_count_mismatch", "BESD validation",
        query_args(fx["sparse3_snp_mismatch"]),
        expected_rc=1,
        diagnostics=("ERROR: The SNPs in your .esi file are not in consistency",),
    )
    add(
        "query_sparse_probe_count_mismatch", "BESD validation",
        query_args(fx["sparse3_probe_mismatch"]),
        expected_rc=1,
        diagnostics=("ERROR: The probes in your .epi file are not in consistency",),
    )
    add(
        "query_sparse3f_bad_size", "BESD validation",
        query_args(fx["sparse3f_bad_size"]),
        expected_rc=1,
        diagnostics=("ERROR: wrong value number. File", "is ruined."),
    )
    add(
        "query_sparse3_bad_size", "BESD validation",
        query_args(fx["sparse3_bad_size"]),
        expected_rc=1,
        diagnostics=("ERROR: wrong value number. File", "is ruined."),
    )
    add(
        "query_unsupported_format", "BESD validation",
        query_args(fx["besd_unsupported"]),
        expected_rc=1, diagnostics=("SMR doesn't support this format.", "No data included from"),
    )
    add(
        "query_missing_besd_file", "BESD reader error",
        query_args(fx["besd_missing"]),
        expected_rc=1, diagnostics=("Couldn't open file",),
    )

    # --- read_besdfile_mmap via --smr-multi --beqtl-list --------------------
    mmap_positives = [
        ("dense3_full", "dense3", []),
        ("dense3_subset", "dense3", ["--extract-probe", fx["list_p1"], "--extract-snp", fx["list_rs1"]]),
        ("dense1_full", "dense1", []),
        ("sparse3f_full", "sparse3f", []),
        ("sparse3f_subset", "sparse3f", ["--extract-snp", fx["list_rs1"]]),
        ("sparse3_full", "sparse3", []),
        ("sparse3_subset", "sparse3", ["--extract-snp", fx["list_rs1"]]),
        ("old_u32_full", "old_u32", []),
        ("old_u32_subset", "old_u32", ["--extract-probe", fx["list_p1"], "--extract-snp", fx["list_rs1"]]),
    ]
    for label, key, extra in mmap_positives:
        add(
            f"mmap_{label}", "BESD mmap reader",
            mmap_args(key, extra), reference=True, checker=check_mmap_output(),
        )

    add(
        "mmap_invalid_mapping", "BESD mmap error",
        mmap_args("missing_besd"),
        expected_rc=1, diagnostics=("besd file mapped failed, path=",),
    )
    add(
        "mmap_dense_snp_count_mismatch", "BESD mmap validation",
        mmap_args("dense3_snp_mismatch"),
        expected_rc=1,
        diagnostics=("ERROR: The SNPs in your .esi file are not in consistency",),
    )
    add(
        "mmap_dense_probe_count_mismatch", "BESD mmap validation",
        mmap_args("dense3_probe_mismatch"),
        expected_rc=1,
        diagnostics=("ERROR: The probes in your .epi file are not in consistency",),
    )
    add(
        "mmap_dense_invalid_size_exception", "BESD mmap validation",
        mmap_args("dense3_bad_size"),
        expected_rc=0,
        diagnostics=("Error: dense BESD file has an invalid size:",),
        notes="smr_multipleSNP_v2 catches the per-chromosome exception and exits 0",
    )
    add(
        "mmap_sparse_snp_count_mismatch", "BESD mmap validation",
        mmap_args("sparse3_snp_mismatch"),
        expected_rc=1,
        diagnostics=("ERROR: The SNPs in your .esi file are not in consistency",),
    )
    add(
        "mmap_sparse_probe_count_mismatch", "BESD mmap validation",
        mmap_args("sparse3_probe_mismatch"),
        expected_rc=1,
        diagnostics=("ERROR: The probes in your .epi file are not in consistency",),
    )
    add(
        "mmap_sparse3f_bad_size", "BESD mmap validation",
        mmap_args("sparse3f_bad_size"),
        expected_rc=1,
        diagnostics=("ERROR: wrong value number. File", "is ruined."),
    )
    add(
        "mmap_sparse3_bad_size", "BESD mmap validation",
        mmap_args("sparse3_bad_size"),
        expected_rc=1,
        diagnostics=("ERROR: wrong value number. File", "is ruined."),
    )
    add(
        "mmap_old_u32_bad_size", "BESD mmap validation",
        mmap_args("old_u32_bad_size"),
        expected_rc=1,
        diagnostics=("ERROR: failed in binary file check.",),
    )
    add(
        "mmap_old_float_bad_size", "BESD mmap validation",
        mmap_args("old_float_bad_size"),
        expected_rc=1,
        diagnostics=("ERROR: failed in binary file check.",),
    )
    add(
        "mmap_old_float_full", "BESD mmap reader",
        mmap_args("old_float_valid"),
        reference=False,
        checker=check_mmap_output(),
    )
    add(
        "mmap_old_float_subset", "BESD mmap reader",
        mmap_args("old_float_valid", ["--extract-probe", fx["list_p1"], "--extract-snp", fx["list_rs1"]]),
        reference=False,
        checker=check_mmap_output(),
    )
    add(
        "mmap_unsupported_format", "BESD mmap validation",
        mmap_args("unsupported"),
        expected_rc=99,
        diagnostics=("SMR doesn't support this format.", "No data included from"),
    )

    # --- read_esifile_by_chr via --smr-multi --snp-chr ----------------------
    add(
        "esi_by_chr_warnings_and_filter", "ESI by-chr reader",
        [*multi_base, "--beqtl-summary", fx["chr_warnings"], "--snp-chr", "1"],
        expected_rc=0, reference=True,
        diagnostics=(
            "WARNING: Duplicated SNP ID 'rs1' has been changed to",
            "WARNING: at least one allele1 is \"NA\".",
            "WARNING: at lease one allele2 is \"NA\".",
            "WARNING: frequency is \"NA\" in one or more rows.",
        ),
        checker=check_files("out.snps4msmr.list"),
        notes="filters chr2, warns on duplicate/NA alleles/NA and missing frequency",
    )
    for label, key, diag in (
        ("bad_columns", "chr_bad_cols", "ERROR: the number of columns is incorrect in row 1!"),
        ("na_chromosome", "chr_na", 'ERROR: chromosome is "NA" in row 1.'),
        ("na_snp", "chr_snp_na", "ERROR: the SNP name is 'NA' in row 1."),
        ("na_bp", "chr_bp_na", "ERROR: SNP BP is 'NA' in row 1."),
    ):
        add(
            f"esi_by_chr_{label}", "ESI by-chr reader error",
            [*multi_base, "--beqtl-summary", fx[key], "--snp-chr", "1"],
            expected_rc=1, diagnostics=(diag,),
        )

    # --- BLD in src/SMR_data.cpp and bfile query reader ---------------------
    add(
        "smr_bld_missing_file", "BLD reader error",
        ["--smr", "--bld", fx["bld_missing"], "--gwas-summary", fx["gwas"],
         "--beqtl-summary", fx["eqtl"], "--out", "result"],
        expected_rc=1, diagnostics=("Error: can't open file",),
    )
    add(
        "smr_bld_short_header", "BLD reader error",
        ["--smr", "--bld", fx["bld_short_header"], "--gwas-summary", fx["gwas"],
         "--beqtl-summary", fx["eqtl"], "--out", "result"],
        expected_rc=1, diagnostics=("ERROR: File", "read failed!"),
    )
    add(
        "smr_bld_broken_size", "BLD validation",
        ["--smr", "--bld", fx["bld_broken_size"], "--gwas-summary", fx["gwas"],
         "--beqtl-summary", fx["eqtl"], "--out", "result"],
        expected_rc=1, diagnostics=("ERROR: File", "is broken!"),
    )
    add(
        "smr_bld_no_snp_included", "BLD filter error",
        ["--smr", "--bld", fx["bld_no_snp"], "--gwas-summary", fx["gwas"],
         "--beqtl-summary", fx["eqtl"], "--extract-snp", fx["list_unknown_snp"],
         "--out", "result"],
        expected_rc=1, diagnostics=("Error: no SNP included.",),
    )
    add(
        "smr_bld_missing_esi", "BLD reader error",
        ["--smr", "--bld", fx["bld_missing_esi"], "--gwas-summary", fx["gwas"],
         "--beqtl-summary", fx["eqtl"], "--out", "result"],
        expected_rc=1, diagnostics=("Error: Failed to open file",),
    )
    for label, key, diag in (
        ("missing_file", "bld_missing", "Error: can't open file"),
        ("short_header", "bld_short_header", "ERROR: File"),
        ("broken_size", "bld_broken_size", "ERROR: File"),
    ):
        add(
            f"bld_query_{label}", "BLD query reader error",
            ["--bld", fx[key], "--query", "--out", "query"],
            expected_rc=1,
            diagnostics=(diag,),
        )

    # --- FAM / BIM / BED errors and duplicate-ID warning --------------------
    add(
        "fam_missing_file", "FAM reader error",
        ["--bfile", fx["plink_missing_fam"], "--make-bld", "--r", "--ld-wind", "100", "--out", "result"],
        expected_rc=1, diagnostics=("Error: can not open the file",),
    )
    add(
        "fam_duplicate_individual", "FAM validation",
        ["--bfile", fx["plink_dup_fam"], "--make-bld", "--r", "--ld-wind", "100", "--out", "result"],
        expected_rc=1, diagnostics=("Error: Duplicate individual ID found:",),
    )
    add(
        "bim_missing_file", "BIM reader error",
        ["--bfile", fx["plink_missing_bim"], "--make-bld", "--r", "--ld-wind", "100", "--out", "result"],
        expected_rc=1, diagnostics=("Error: can not open the file",),
    )
    add(
        "bim_duplicate_snp_warning", "BIM reader warning",
        ["--bfile", fx["plink_dup_bim"], "--make-bld", "--r", "--ld-wind", "100", "--out", "result"],
        expected_rc=0, reference=True,
        diagnostics=("Warning: Duplicated SNP ID 'rs1' has been changed to",),
        checker=check_files("result.bld", "result.esi"),
    )
    add(
        "bed_missing_file", "BED reader error",
        ["--bfile", fx["plink_missing_bed"], "--make-bld", "--r", "--ld-wind", "100", "--out", "result"],
        expected_rc=1, diagnostics=("Error: can not open the file",),
    )
    add(
        "bed_invalid_magic", "BED validation",
        ["--bfile", fx["plink_bad_bed"], "--make-bld", "--r", "--ld-wind", "100", "--out", "result"],
        expected_rc=1, diagnostics=("is not a valid PLINK BED file in SNP-major format.",),
    )
    add(
        "bed_truncated_row", "BED validation",
        ["--bfile", fx["plink_short_bed"], "--make-bld", "--r", "--ld-wind", "100", "--out", "result"],
        expected_rc=1, diagnostics=("problem with the BED file",),
    )
    add(
        "bed_skip_unselected_snp", "BED reader",
        ["--bfile", fx["plink"], "--extract-snp", fx["list_rs2"], "--make-bld", "--r", "--ld-wind", "100",
         "--out", "result"],
        expected_rc=1,
        diagnostics=("1 SNPs are extracted from", "No SNP pair included in"),
    )

    # --- read_epistartend via smr --rm-technical ----------------------------
    for label, key, diag in (
        ("few_fields", "region_few_fields", "ERROR: line 0 has more than 5 items."),
        ("negative_start", "region_neg_start", "ERROR: the start position -1 should not be negative."),
        ("negative_end", "region_neg_end", "ERROR: the end position -2 should not be negative."),
        ("start_gt_end", "region_start_gt_end",
         "ERROR: the start position 1001000 should not be larger than the end position 1000000."),
    ):
        add(
            f"smr_probe_region_{label}", "probe-region reader error",
            ["--smr", "--heidi-off", "--gwas-summary", fx["gwas"],
             "--beqtl-summary", fx["eqtl"], "--rm-technical", fx[key], "--out", "result"],
            expected_rc=1, diagnostics=(diag,),
        )

    # --- read_snpprblist via smr --extract-target-snp-probe -----------------
    add(
        "target_probe_list_bad_columns", "SNP-probe list reader error",
        ["--smr", "--heidi-off", "--gwas-summary", fx["gwas"],
         "--beqtl-summary", fx["eqtl"], "--extract-target-snp-probe", fx["bad_snpprb_three"],
         "--out", "result"],
        expected_rc=1, diagnostics=("ERROR: line 0 doesn't have 2 items.",),
    )
    add(
        "target_probe_list_duplicate_probe", "SNP-probe list reader error",
        ["--smr", "--heidi-off", "--gwas-summary", fx["gwas"],
         "--beqtl-summary", fx["eqtl"], "--extract-target-snp-probe", fx["dup_snpprb"],
         "--out", "result"],
        expected_rc=1, diagnostics=("ERROR: Duplicate probe found : P1.",),
    )

    # --- update_freq reader format errors -----------------------------------
    add(
        "update_freq_missing_eqtl_summary", "frequency reader error",
        ["--update-freq", fx["uf_bad_cols"]],
        expected_rc=1,
        diagnostics=(
            "please input eQTL summary data for updating allele frequency information by the flag --eqtl-summary.",
        ),
    )
    for label, key, diag in (
        ("bad_columns", "uf_bad_cols", "ERROR: column number is not correct in row 1!"),
        ("na_snp", "uf_na_snp", 'ERROR: SNP name is "NA" in row 1.'),
        ("na_frequency", "uf_na_freq", 'ERROR: frequency of the effect allele is "NA" in row 1.'),
    ):
        add(
            f"update_freq_{label}", "frequency reader error",
            ["--beqtl-summary", fx["uf_prefix"], "--update-freq", fx[key]],
            expected_rc=1, diagnostics=(diag,),
        )

    # --- SMR / SMR-trans input and frequency validation branches ------------
    add(
        "smr_missing_gwas_input", "SMR input error",
        ["--smr", "--bfile", fx["plink"], "--beqtl-summary", fx["eqtl"], "--out", "result"],
        expected_rc=1,
        diagnostics=("ERROR: please input GWAS summary data for the SMR analysis using the flag --gwas-summary.",),
    )
    add(
        "smr_missing_eqtl_input", "SMR input error",
        ["--smr", "--bfile", fx["plink"], "--gwas-summary", fx["gwas"], "--out", "result"],
        expected_rc=1,
        diagnostics=("ERROR: please input eQTL summary data for the SMR analysis using the flag --eqtl-summary.",),
    )
    add(
        "smr_trans_missing_plink_input", "SMR trans input error",
        ["--smr", "--trans", "--gwas-summary", fx["gwas"], "--beqtl-summary", fx["eqtl"], "--out", "result"],
        expected_rc=1,
        diagnostics=("Error: please input Plink file for SMR analysis by the flag --bfile.",),
    )
    add(
        "smr_trans_missing_gwas_input", "SMR trans input error",
        ["--smr", "--trans", "--bfile", fx["plink"], "--beqtl-summary", fx["eqtl"], "--out", "result"],
        expected_rc=1,
        diagnostics=("Error: please input GWAS summary data for SMR analysis by the flag --gwas-summary.",),
    )
    add(
        "smr_trans_missing_eqtl_input", "SMR trans input error",
        ["--smr", "--trans", "--bfile", fx["plink"], "--gwas-summary", fx["gwas"], "--out", "result"],
        expected_rc=1,
        diagnostics=("Error: please input eQTL summary data for SMR analysis by the flag --eqtl-summary.",),
    )
    add(
        "smr_ld_min_gt_ld_top", "SMR input validation",
        ["--smr", "--ld-lower-limit", "0.9", "--ld-upper-limit", "0.1", "--out", "result"],
        expected_rc=1, diagnostics=("ERROR: --ld-min", "is larger than --ld-top"),
    )
    add(
        "smr_trans_ld_min_gt_ld_top", "SMR trans input validation",
        ["--smr", "--trans", "--ld-lower-limit", "0.9", "--ld-upper-limit", "0.1", "--out", "result"],
        expected_rc=1, diagnostics=("ERROR: --ld-min", "is larger than --ld-top"),
    )
    add(
        "smr_heidi_off_frequency_hard_stop", "frequency validation",
        ["--smr", "--heidi-off", "--gwas-summary", fx["gwas"],
         "--beqtl-summary", fx["eqtl_freq_shift"], "--diff-freq", "0.05", "--out", "result"],
        expected_rc=1,
        diagnostics=("ERROR: the analysis stopped because more than", "allele frequency difference check"),
    )
    add(
        "smr_trans_heidi_off_frequency_hard_stop", "frequency validation",
        ["--smr", "--trans", "--heidi-off", "--gwas-summary", fx["gwas"],
         "--beqtl-summary", fx["eqtl_freq_shift"], "--diff-freq", "0.05", "--out", "result"],
        expected_rc=1,
        diagnostics=("ERROR: the analysis stopped because more than", "allele frequency difference check"),
    )
    add(
        "smr_trans_bfile_frequency_hard_stop", "frequency validation",
        ["--smr", "--trans", "--bfile", fx["plink"], "--gwas-summary", fx["gwas_freq_high"],
         "--beqtl-summary", fx["eqtl"], "--diff-freq", "0.05", "--out", "result"],
        expected_rc=1,
        diagnostics=("ERROR: the analysis stopped because more than", "allele frequency difference check"),
    )
    add(
        "smr_trans_maf_filter_positive", "SMR trans reader",
        ["--smr", "--trans", "--bfile", fx["plink"], "--gwas-summary", fx["gwas"],
         "--beqtl-summary", fx["eqtl"], "--maf", "0.2", "--out", "result"],
        expected_rc=0, reference=True,
        diagnostics=("Pruning SNPs with MAF >",),
    )
    add(
        "smr_trans_empty_besd_no_data", "BESD empty data error",
        ["--smr", "--trans", "--bfile", fx["plink"], "--gwas-summary", fx["gwas"],
         "--beqtl-summary", fx["sparse3_empty"], "--out", "result"],
        expected_rc=1, diagnostics=("No data included in the analysis.",),
    )

    # --- Short argv flag listing (FLAGS_VALID_CK option_num < 3) -------------
    for label, args in (
        ("no_args", []),
        ("single_option", ["--smr"]),
    ):
        add(
            f"flags_valid_ck_{label}", "CLI flag listing",
            args, expected_rc=1,
            diagnostics=("flags include:", "--bfile,--gwas-summary,--beqtl-summary,--beqtl-list,"),
            checker=check_flag_listing,
            notes="argc < 3 prints grouped flags and exits with failure",
        )

    # --- X-chromosome allele frequency weighting (bInfo::is_x in calcu_mu) ---
    add(
        "make_bld_x_chromosome_weighting", "PLINK X chromosome frequency",
        ["--bfile", fx["plink_x"], "--make-bld", "--r", "--ld-wind", "100", "--out", "result"],
        expected_rc=0,
        diagnostics=("Calculating allele frequencies ...",),
        checker=check_x_freq_esi,
        notes="chr23 maps to is_x (_autosome_num+1) and uses sex-weighted mu; chr1 stays autosomal",
    )

    return cases


# ---------------------------------------------------------------------------
# Runner
# ---------------------------------------------------------------------------

def run_one(case, binary, side_root, log_root):
    cwd = Path(side_root) / case["name"]
    if cwd.exists():
        shutil.rmtree(cwd)
    cwd.mkdir(parents=True)
    log_path = Path(log_root) / f"{case['name']}.log"
    log_path.parent.mkdir(parents=True, exist_ok=True)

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
    command = [str(binary), *case["args"]]
    result = subprocess.run(
        command,
        cwd=str(cwd),
        capture_output=True,
        text=True,
        env=environment,
        timeout=60,
        check=False,
    )
    combined = result.stdout + result.stderr
    log_path.write_text(
        "$ " + " ".join(command) + f"\n[cwd={cwd}]\n" + combined,
        encoding="utf-8",
    )
    if result.returncode != case["expected_rc"]:
        raise AssertionError(
            f"{case['name']}: exit {result.returncode}, expected {case['expected_rc']}\n"
            f"args: {command}\n--- output tail ---\n{combined[-3000:]}"
        )
    for needle in case["diagnostics"]:
        if needle not in combined:
            raise AssertionError(
                f"{case['name']}: missing diagnostic {needle!r}\n--- output tail ---\n{combined[-3000:]}"
            )
    if case["checker"] is not None:
        case["checker"](cwd, combined)
    return cwd


def snapshot_tree(directory):
    directory = Path(directory)
    return {
        path.relative_to(directory).as_posix(): path.read_bytes()
        for path in sorted(directory.rglob("*"))
        if path.is_file()
    }


def run_suite(binary, cases, side_root, log_root):
    side_root = Path(side_root)
    if side_root.exists():
        shutil.rmtree(side_root)
    side_root.mkdir(parents=True)
    artifact_snapshots = {}
    passed = 0
    for case in cases:
        cwd = run_one(case, binary, side_root, log_root)
        artifact_snapshots[case["name"]] = snapshot_tree(cwd)
        passed += 1
    return artifact_snapshots, passed


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--smr", type=Path, default=Path(__file__).resolve().parent.parent / "build" / "Release" / "smr",
                        help="SMR executable to test (default: build/Release/smr)")
    parser.add_argument("--work-dir", type=Path, default=Path("/tmp") / "opencode" / "smr-reader-regression",
                        help="Working directory for fixtures, scenario cwds and logs")
    parser.add_argument("--reference", type=Path, default=os.environ.get("SMR_REFERENCE_BINARY") or None,
                        help="Optional reference SMR binary for byte-for-byte positive artifact comparison")
    args = parser.parse_args()

    binary = args.smr.resolve()
    if not binary.is_file():
        raise AssertionError(f"SMR binary not found: {binary}")
    work_dir = args.work_dir.resolve()
    work_dir.mkdir(parents=True, exist_ok=True)

    fx = build_fixtures(work_dir)
    cases = build_cases(fx)

    candidate_root = work_dir / "candidate"
    log_root = work_dir / "logs"
    for path in (candidate_root, log_root, work_dir / "reference"):
        if path.exists():
            shutil.rmtree(path)

    candidate_artifacts, passed = run_suite(binary, cases, candidate_root, log_root / "candidate")

    reference_cases = [case for case in cases if case["reference"]]
    reference_compared = 0
    if args.reference:
        reference_binary = args.reference.resolve()
        if not reference_binary.is_file():
            raise AssertionError(f"Reference SMR binary not found: {reference_binary}")
        reference_artifacts, _ = run_suite(
            reference_binary, reference_cases, work_dir / "reference", log_root / "reference"
        )
        for case in reference_cases:
            name = case["name"]
            candidate = candidate_artifacts[name]
            reference = reference_artifacts[name]
            if set(candidate) != set(reference):
                raise AssertionError(
                    f"{name}: artifact sets differ: candidate={sorted(candidate)}, reference={sorted(reference)}"
                )
            for artifact in sorted(candidate):
                if candidate[artifact] != reference[artifact]:
                    raise AssertionError(f"{name}: candidate/reference bytes differ for {artifact}")
            reference_compared += 1

    categories = {}
    for case in cases:
        categories.setdefault(case["category"], 0)
        categories[case["category"]] += 1

    print(f"Reader regression passed: {passed} scenarios in {len(categories)} categories.")
    print("Categories:")
    for category in sorted(categories):
        print(f"  - {category}: {categories[category]}")
    if args.reference:
        print(f"Reference byte comparison passed for {reference_compared} compatible positive scenarios.")
    else:
        print("Reference byte comparison skipped (no --reference / SMR_REFERENCE_BINARY given).")


if __name__ == "__main__":
    main()
