#!/usr/bin/env python3
"""Edge-path regression tests for BESD import.cpp and transform.cpp.

This script targets the error, NA, duplicate, allele, threshold, and output
failure branches left uncovered in src/data/besd/import.cpp and
src/data/besd/transform.cpp.  It uses only the Python standard library.

Positive cases are decoded from the generated .besd/.esi/.epi/.summary files
and, when --reference is supplied, compared byte-for-byte against artifacts
produced by the reference binary.  Negative cases assert a clean nonzero exit
and the expected diagnostic; crashes (negative return codes) are never treated
as passing behavior.
"""

import argparse
import gzip
import math
import os
import shutil
import struct
import subprocess
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent.parent
DENSE_FILE_TYPE_3 = 5
SPARSE_FILE_TYPE_3 = 3
SPARSE_FILE_TYPE_3F = 0x40400000
DENSE_FILE_TYPE_1 = 0
OLD_SPARSE_TYPE = 0x40000000
LEGACY_SPARSE_TYPE = 0x3F800000
RESERVED_UNITS = 16

IMPORT_FORMATS = {
    "smr": {
        "flag": "--smr-format",
        "ext": ".esd",
        "header": "Chr SNP BP A1 A2 Freq Beta SE P",
    },
    "plink": {
        "flag": "--plink-qassoc-format",
        "ext": ".qassoc",
        "header": "CHR SNP BP NMISS BETA SE L95 U95 P",
    },
    "gemma": {
        "flag": "--gemma-format",
        "ext": ".assoc.txt",
        "header": "chr rs ps n_miss allele1 allele0 af beta se l_remle p_wald",
    },
    "bolt": {
        "flag": "--bolt-assoc-format",
        "ext": ".bolt",
        "header": "SNP CHR BP GENPOS A1 A2 FREQ INFO BETA SE X P",
    },
    "merlin": {
        "flag": "--merlin-fastassoc-format",
        "ext": ".fastassoc",
        "header": "CHR SNP A1 A2 FREQ X BETA SE Y Z P",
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


def write_file(path, lines=None, raw_bytes=None, gz=False):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    data = lines_bytes(lines) if raw_bytes is None else raw_bytes
    if gz:
        data = gzip.compress(data, mtime=0)
    path.write_bytes(data)
    return path


def write_gzip_lines(path, lines):
    return write_file(path, lines=lines, gz=True)


def prepare_collision(prefix, suffix):
    target = Path(f"{prefix}{suffix}")
    target.parent.mkdir(parents=True, exist_ok=True)
    if target.exists():
        if target.is_dir():
            shutil.rmtree(target)
        else:
            target.unlink()
    target.mkdir()
    return target


def invoke(binary, arguments, log_path, timeout=60):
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


# ---------------------------------------------------------------------------
# BESD fixture writers and decoder
# ---------------------------------------------------------------------------


def write_esi_file(path, snps):
    rows = []
    for snp in snps:
        freq = snp.get("freq", -9)
        if freq is None or str(freq).upper() == "NA":
            freq_text = "NA"
        else:
            freq_text = str(freq)
        rows.append(
            "\t".join(
                str(snp[key])
                for key in ("chr", "id", "gd", "bp", "a1", "a2")
            )
            + "\t"
            + freq_text
        )
    return write_file(path, lines=rows)


def write_epi_file(path, probes):
    rows = []
    for probe in probes:
        rows.append(
            "\t".join(
                str(probe[key])
                for key in ("chr", "id", "gd", "bp", "gene", "orien")
            )
        )
    return write_file(path, lines=rows)


def cells_to_indices(snps, probes, by_id):
    probe_index = {probe["id"]: index for index, probe in enumerate(probes)}
    snp_index = {snp["id"]: index for index, snp in enumerate(snps)}
    result = {}
    for (probe_id, snp_id), value in by_id.items():
        if probe_id not in probe_index or snp_id not in snp_index:
            raise AssertionError(f"Unknown cell {probe_id}/{snp_id}")
        beta, se = value
        result[(probe_index[probe_id], snp_index[snp_id])] = (float(beta), float(se))
    return result


def sparse_blocks(probes, cells):
    columns = [0] * (2 * len(probes) + 1)
    row_ids = []
    values = []
    for probe_index in range(len(probes)):
        items = sorted(
            (snp_index, pair)
            for (p_index, snp_index), pair in cells.items()
            if p_index == probe_index
        )
        count = len(items)
        start = columns[2 * probe_index]
        columns[2 * probe_index + 1] = start + count
        columns[2 * probe_index + 2] = start + 2 * count
        row_ids.extend(snp_index for snp_index, _ in items)
        row_ids.extend(snp_index for snp_index, _ in items)
        values.extend(pair[0] for _, pair in items)
        values.extend(pair[1] for _, pair in items)
    return columns, row_ids, values


def write_dense3_source(prefix, snps, probes, by_id, sample_size=-9):
    prefix = Path(prefix)
    prefix.parent.mkdir(parents=True, exist_ok=True)
    cells = cells_to_indices(snps, probes, by_id)
    write_esi_file(Path(str(prefix) + ".esi"), snps)
    write_epi_file(Path(str(prefix) + ".epi"), probes)
    header = [DENSE_FILE_TYPE_3, sample_size, len(snps), len(probes)] + [-9] * 12
    buffer = bytearray(struct.pack("=16i", *header))
    for probe_index in range(len(probes)):
        betas = []
        ses = []
        for snp_index in range(len(snps)):
            if (probe_index, snp_index) in cells:
                beta, se = cells[(probe_index, snp_index)]
                betas.append(beta)
                ses.append(se)
            else:
                betas.append(0.0)
                ses.append(-9.0)
        buffer += struct.pack(f"={2 * len(snps)}f", *(betas + ses))
    Path(str(prefix) + ".besd").write_bytes(buffer)
    return prefix


def write_sparse3_source(prefix, snps, probes, by_id, sample_size=-9):
    prefix = Path(prefix)
    prefix.parent.mkdir(parents=True, exist_ok=True)
    cells = cells_to_indices(snps, probes, by_id)
    write_esi_file(Path(str(prefix) + ".esi"), snps)
    write_epi_file(Path(str(prefix) + ".epi"), probes)
    columns, row_ids, values = sparse_blocks(probes, cells)
    header = [SPARSE_FILE_TYPE_3, sample_size, len(snps), len(probes)] + [-9] * 12
    buffer = bytearray(struct.pack("=16i", *header))
    buffer += struct.pack("=Q", len(values))
    buffer += struct.pack(f"={len(columns)}Q", *columns)
    buffer += struct.pack(f"={len(row_ids)}I", *row_ids)
    buffer += struct.pack(f"={len(values)}f", *values)
    Path(str(prefix) + ".besd").write_bytes(buffer)
    return prefix


def write_sparse3f_source(prefix, snps, probes, by_id):
    prefix = Path(prefix)
    prefix.parent.mkdir(parents=True, exist_ok=True)
    cells = cells_to_indices(snps, probes, by_id)
    write_esi_file(Path(str(prefix) + ".esi"), snps)
    write_epi_file(Path(str(prefix) + ".epi"), probes)
    columns, row_ids, values = sparse_blocks(probes, cells)
    buffer = bytearray(struct.pack("=IQ", SPARSE_FILE_TYPE_3F, len(values)))
    buffer += struct.pack(f"={len(columns)}Q", *columns)
    buffer += struct.pack(f"={len(row_ids)}I", *row_ids)
    buffer += struct.pack(f"={len(values)}f", *values)
    Path(str(prefix) + ".besd").write_bytes(buffer)
    return prefix


def write_dense1_source(prefix, snps, probes, by_id):
    prefix = Path(prefix)
    prefix.parent.mkdir(parents=True, exist_ok=True)
    cells = cells_to_indices(snps, probes, by_id)
    write_esi_file(Path(str(prefix) + ".esi"), snps)
    write_epi_file(Path(str(prefix) + ".epi"), probes)
    values = []
    for probe_index in range(len(probes)):
        for snp_index in range(len(snps)):
            beta, se = cells.get((probe_index, snp_index), (-9.0, -9.0))
            values.append(beta)
        for snp_index in range(len(snps)):
            beta, se = cells.get((probe_index, snp_index), (-9.0, -9.0))
            values.append(se)
    buffer = bytearray(struct.pack("=I", DENSE_FILE_TYPE_1))
    if values:
        buffer += struct.pack(f"={len(values)}f", *values)
    Path(str(prefix) + ".besd").write_bytes(buffer)
    return prefix


def parse_esi_rows(prefix):
    path = Path(f"{prefix}.esi")
    rows = []
    for line in path.read_text(encoding="utf-8").splitlines():
        if not line.strip():
            continue
        fields = line.split()
        if len(fields) not in (6, 7):
            raise AssertionError(f"{path}: unexpected ESI columns {fields}")
        rows.append(fields)
    return rows


def parse_epi_rows(prefix):
    path = Path(f"{prefix}.epi")
    rows = []
    for line in path.read_text(encoding="utf-8").splitlines():
        if not line.strip():
            continue
        fields = line.split()
        if len(fields) != 6:
            raise AssertionError(f"{path}: unexpected EPI columns {fields}")
        rows.append(fields)
    return rows


def decode_besd(prefix):
    path = Path(f"{prefix}.besd")
    data = path.read_bytes()
    if len(data) < RESERVED_UNITS * 4:
        raise AssertionError(f"{path}: truncated BESD header ({len(data)} bytes)")
    header = struct.unpack_from("=16i", data, 0)
    file_type = header[0]
    if file_type not in (DENSE_FILE_TYPE_3, SPARSE_FILE_TYPE_3):
        raise AssertionError(f"{path}: unsupported BESD type {file_type}")
    if any(value != -9 for value in header[4:]):
        raise AssertionError(f"{path}: reserved header units are not -9: {header[4:]}")
    sample_size, snp_count, probe_count = header[1], header[2], header[3]
    if snp_count < 0 or probe_count < 0:
        raise AssertionError(f"{path}: negative dimensions {snp_count}x{probe_count}")
    esi_rows = parse_esi_rows(prefix)
    epi_rows = parse_epi_rows(prefix)
    if len(esi_rows) != snp_count or len(epi_rows) != probe_count:
        raise AssertionError(
            f"{path}: row counts ESI={len(esi_rows)}/EPI={len(epi_rows)} "
            f"disagree with header {snp_count}/{probe_count}"
        )
    snp_ids = [row[1] for row in esi_rows]
    probe_ids = [row[1] for row in epi_rows]
    cells = {}
    offset = RESERVED_UNITS * 4
    if file_type == DENSE_FILE_TYPE_3:
        expected_size = offset + probe_count * snp_count * 2 * 4
        if len(data) != expected_size:
            raise AssertionError(f"{path}: dense size {len(data)} != {expected_size}")
        values = struct.unpack_from(f"={probe_count * snp_count * 2}f", data, offset)
        for probe_index in range(probe_count):
            base = probe_index * snp_count * 2
            for snp_index in range(snp_count):
                beta = values[base + snp_index]
                se = values[base + snp_count + snp_index]
                if abs(se + 9.0) < 1e-6:
                    continue
                if abs(beta + 9.0) < 1e-6:
                    raise AssertionError(
                        f"{path}: cell ({probe_ids[probe_index]},{snp_ids[snp_index]}) "
                        "has beta sentinel with non-missing SE"
                    )
                cells[(probe_ids[probe_index], snp_ids[snp_index])] = (beta, se)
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
            raise AssertionError(f"{path}: sparse trailing bytes ({len(data)} != {offset})")
        if columns[0] != 0 or columns[-1] != value_count:
            raise AssertionError(f"{path}: sparse column pointers do not span value_count")
        for probe_index in range(probe_count):
            beta_start = columns[2 * probe_index]
            se_start = columns[2 * probe_index + 1]
            end = columns[2 * probe_index + 2]
            if se_start - beta_start != end - se_start:
                raise AssertionError(f"{path}: probe {probe_index} beta/SE counts differ")
            for local in range(se_start - beta_start):
                first_id = row_ids[beta_start + local]
                second_id = row_ids[se_start + local]
                if first_id != second_id:
                    raise AssertionError(f"{path}: probe {probe_index} row ids differ")
                if first_id >= snp_count:
                    raise AssertionError(f"{path}: row id {first_id} out of range")
                beta = values[beta_start + local]
                se = values[se_start + local]
                if abs(beta + 9.0) < 1e-6 or abs(se + 9.0) < 1e-6:
                    raise AssertionError(f"{path}: sparse cell stores sentinel value")
                cells[(probe_ids[probe_index], snp_ids[first_id])] = (beta, se)
    return {
        "raw": data,
        "type": file_type,
        "sample_size": sample_size,
        "snp_count": snp_count,
        "probe_count": probe_count,
        "esi_rows": esi_rows,
        "epi_rows": epi_rows,
        "cells": cells,
    }


def parse_expected_freq(value):
    if value is None or str(value).upper() == "NA":
        return None
    return float(value)


def verify_output(prefix, spec, log_text, label):
    besd = decode_besd(prefix)
    if spec.get("type") is not None and besd["type"] != spec["type"]:
        raise AssertionError(
            f"{label}: BESD type {besd['type']} != expected {spec['type']}"
        )
    expected_sample = spec.get("sample_size", -9)
    if expected_sample is not None and besd["sample_size"] != expected_sample:
        raise AssertionError(
            f"{label}: sample size {besd['sample_size']} != expected {expected_sample}"
        )

    if "esi" in spec:
        expected_esi = spec["esi"]
        if len(besd["esi_rows"]) != len(expected_esi):
            raise AssertionError(
                f"{label}: ESI row count {len(besd['esi_rows'])} != {len(expected_esi)}"
            )
        actual_by_id = {row[1]: row for row in besd["esi_rows"]}
        if len(actual_by_id) != len(besd["esi_rows"]):
            raise AssertionError(f"{label}: duplicate SNP IDs in output ESI")
        for expected_row in expected_esi:
            snp_id = expected_row["id"]
            if snp_id not in actual_by_id:
                raise AssertionError(f"{label}: ESI missing SNP {snp_id}")
            row = actual_by_id[snp_id]
            if str(expected_row["chr"]) != row[0]:
                raise AssertionError(f"{label}: ESI chr mismatch for {snp_id}: {row[0]}")
            if str(expected_row["bp"]) != row[3]:
                raise AssertionError(f"{label}: ESI bp mismatch for {snp_id}: {row[3]}")
            if str(expected_row["a1"]).upper() != row[4].upper():
                raise AssertionError(f"{label}: ESI a1 mismatch for {snp_id}: {row[4]}")
            if str(expected_row["a2"]).upper() != row[5].upper():
                raise AssertionError(f"{label}: ESI a2 mismatch for {snp_id}: {row[5]}")
            expected_freq = parse_expected_freq(expected_row.get("freq"))
            actual_freq = parse_expected_freq(row[6])
            if expected_freq is None:
                if actual_freq is not None:
                    raise AssertionError(
                        f"{label}: ESI freq for {snp_id} expected NA, got {row[6]}"
                    )
            else:
                if actual_freq is None:
                    raise AssertionError(
                        f"{label}: ESI freq for {snp_id} is NA, expected {expected_freq}"
                    )
                assert_close(
                    actual_freq,
                    expected_freq,
                    f"{label} ESI freq {snp_id}",
                    rel_tol=1e-5,
                )

    if "epi" in spec:
        expected_epi = spec["epi"]
        if len(besd["epi_rows"]) != len(expected_epi):
            raise AssertionError(
                f"{label}: EPI row count {len(besd['epi_rows'])} != {len(expected_epi)}"
            )
        actual_by_id = {row[1]: row for row in besd["epi_rows"]}
        if len(actual_by_id) != len(besd["epi_rows"]):
            raise AssertionError(f"{label}: duplicate probe IDs in output EPI")
        for expected_row in expected_epi:
            probe_id = expected_row["id"]
            if probe_id not in actual_by_id:
                raise AssertionError(f"{label}: EPI missing probe {probe_id}")
            row = actual_by_id[probe_id]
            if str(expected_row["chr"]) != row[0]:
                raise AssertionError(f"{label}: EPI chr mismatch for {probe_id}: {row[0]}")
            if str(expected_row["bp"]) != row[3]:
                raise AssertionError(f"{label}: EPI bp mismatch for {probe_id}: {row[3]}")
            if str(expected_row["gene"]) != row[4]:
                raise AssertionError(f"{label}: EPI gene mismatch for {probe_id}: {row[4]}")
            if str(expected_row["orien"])[0] != row[5][0]:
                raise AssertionError(
                    f"{label}: EPI orientation mismatch for {probe_id}: {row[5]}"
                )

    if "cells" in spec:
        expected_cells = spec["cells"]
        if set(besd["cells"]) != set(expected_cells):
            missing = sorted(set(expected_cells) - set(besd["cells"]))
            extra = sorted(set(besd["cells"]) - set(expected_cells))
            raise AssertionError(
                f"{label}: cell set mismatch; missing={missing}, extra={extra}"
            )
        for key, (expected_beta, expected_se) in expected_cells.items():
            actual_beta, actual_se = besd["cells"][key]
            assert_close(actual_beta, expected_beta, f"{label} beta {key}")
            assert_close(actual_se, expected_se, f"{label} se {key}")

    for substring in spec.get("log_substrings", []):
        if substring not in log_text:
            raise AssertionError(
                f"{label}: missing log diagnostic {substring!r}\n{log_text[-2000:]}"
            )
    if spec.get("summary_expected") and not Path(f"{prefix}.summary").is_file():
        raise AssertionError(f"{label}: expected .summary output")
    for suffix in spec.get("files_expected", []):
        if not Path(f"{prefix}{suffix}").is_file():
            raise AssertionError(f"{label}: expected {suffix} output")
    return besd


def artifact_bytes(prefix):
    prefix = Path(prefix)
    out = {}
    for suffix in (".besd", ".esi", ".epi", ".summary", ".technical_eQTL.txt"):
        path = Path(f"{prefix}{suffix}")
        if path.is_file():
            out[suffix] = path.read_bytes()
    return out


# ---------------------------------------------------------------------------
# Import fixture helpers
# ---------------------------------------------------------------------------


def base_import_row(**overrides):
    row = {
        "chr": "1",
        "id": "rs1",
        "bp": "1000",
        "a1": "A",
        "a2": "G",
        "freq": "0.30",
        "beta": "0.20",
        "se": "0.05",
    }
    row.update(overrides)
    return row


def field_text(value):
    if value is None:
        return "NA"
    return str(value)


def format_import_row(fmt_key, row):
    if fmt_key == "smr":
        return (
            f"{field_text(row['chr'])} {field_text(row['id'])} {field_text(row['bp'])} "
            f"{field_text(row['a1'])} {field_text(row['a2'])} {field_text(row['freq'])} "
            f"{field_text(row['beta'])} {field_text(row['se'])} 0.01"
        )
    if fmt_key == "plink":
        return (
            f"{field_text(row['chr'])} {field_text(row['id'])} {field_text(row['bp'])} 200 "
            f"{field_text(row['beta'])} {field_text(row['se'])} 0.0 0.0 0.01"
        )
    if fmt_key == "gemma":
        return (
            f"{field_text(row['chr'])} {field_text(row['id'])} {field_text(row['bp'])} 0 "
            f"{field_text(row['a1'])} {field_text(row['a2'])} {field_text(row['freq'])} "
            f"{field_text(row['beta'])} {field_text(row['se'])} 1.1 0.01"
        )
    if fmt_key == "bolt":
        return (
            f"{field_text(row['id'])} {field_text(row['chr'])} {field_text(row['bp'])} 0.1 "
            f"{field_text(row['a1'])} {field_text(row['a2'])} {field_text(row['freq'])} 0.99 "
            f"{field_text(row['beta'])} {field_text(row['se'])} 0.5 0.01"
        )
    if fmt_key == "merlin":
        return (
            f"{field_text(row['chr'])} {field_text(row['id'])} {field_text(row['a1'])} "
            f"{field_text(row['a2'])} {field_text(row['freq'])} 0 {field_text(row['beta'])} "
            f"{field_text(row['se'])} 1 2 0.01"
        )
    raise ValueError(fmt_key)


def import_lines(fmt_key, rows):
    return [IMPORT_FORMATS[fmt_key]["header"]] + [
        format_import_row(fmt_key, row) for row in rows
    ]


def default_bim_lines(rows):
    return [
        f"{row['chr']} {row['id']} 0 {row['bp']} {row['a1']} {row['a2']}"
        for row in rows
    ]


def default_map_lines(rows):
    return [f"{row['chr']} {row['id']} {row['bp']}" for row in rows]


def write_import_probe_file(
    case_dir,
    fmt_key,
    probe_id,
    rows=None,
    lines=None,
    raw_bytes=None,
    gz=False,
    create=True,
    side_lines=None,
    create_side=True,
):
    case_dir = Path(case_dir)
    case_dir.mkdir(parents=True, exist_ok=True)
    suffix = IMPORT_FORMATS[fmt_key]["ext"] + (".gz" if gz else "")
    data_path = case_dir / f"{probe_id}{suffix}"
    if create:
        if raw_bytes is not None:
            payload = raw_bytes
        elif lines is not None:
            payload = lines_bytes(lines)
        else:
            payload = lines_bytes(import_lines(fmt_key, rows or []))
        if gz:
            payload = gzip.compress(payload, mtime=0)
        data_path.write_bytes(payload)
    side_arg = None
    if fmt_key == "plink":
        side_prefix = case_dir / f"{probe_id}_bim"
        if create_side:
            if side_lines is None:
                side_lines = default_bim_lines(rows or [])
            write_file(Path(f"{side_prefix}.bim"), lines=side_lines)
        side_arg = str(side_prefix)
    elif fmt_key == "merlin":
        side_path = case_dir / f"{probe_id}.map"
        if create_side:
            if side_lines is None:
                side_lines = default_map_lines(rows or [])
            write_file(side_path, lines=side_lines)
        side_arg = str(side_path)
    return data_path, side_arg


def probe_meta(probe_id, chr="1", bp="1500", gene=None):
    return {
        "chr": chr,
        "id": probe_id,
        "bp": bp,
        "gene": gene or f"GENE_{probe_id}",
        "orien": "+",
    }


def write_import_flist(case_dir, fmt_key, entries):
    header = "Chr Probe GD BP Gene Orientation Path"
    if fmt_key in ("plink", "merlin"):
        header += " Bfile"
    lines = [header]
    for meta, data_path, side_arg in entries:
        row = (
            f"{meta['chr']} {meta['id']} 0 {meta['bp']} "
            f"{meta['gene']} {meta['orien']} {data_path}"
        )
        if fmt_key in ("plink", "merlin"):
            row += f" {side_arg}"
        lines.append(row)
    return write_file(Path(case_dir) / "flist.txt", lines=lines)


def make_import_positive(
    input_dir,
    name,
    fmt_key,
    probe_specs,
    dense=True,
    extra_args=(),
):
    case_dir = Path(input_dir) / name
    case_dir.mkdir(parents=True, exist_ok=True)
    entries = []
    for spec in probe_specs:
        meta = spec["meta"]
        data_path, side_arg = write_import_probe_file(
            case_dir,
            fmt_key,
            meta["id"],
            rows=spec.get("rows"),
            lines=spec.get("lines"),
            raw_bytes=spec.get("raw_bytes"),
            gz=spec.get("gz", False),
            create=spec.get("create", True),
            side_lines=spec.get("side_lines"),
            create_side=spec.get("create_side", True),
        )
        entries.append((meta, data_path, side_arg))
    flist = write_import_flist(case_dir, fmt_key, entries)
    args = [
        "--eqtl-flist",
        flist,
        IMPORT_FORMATS[fmt_key]["flag"],
        "--make-besd-dense" if dense else "--make-besd",
    ]
    if extra_args:
        args.extend(extra_args)
    return args


def make_import_geno_uni_negative(
    input_dir,
    name,
    fmt_key,
    dense,
    second_rows=None,
    second_lines=None,
    second_raw=None,
    second_gz=False,
    second_create=True,
    expected=(),
):
    case_dir = Path(input_dir) / name
    case_dir.mkdir(parents=True, exist_ok=True)
    first_rows = [base_import_row(id="rs1", bp="1000")]
    p1_path, p1_side = write_import_probe_file(
        case_dir, fmt_key, "P1", rows=first_rows
    )
    p2_path, p2_side = write_import_probe_file(
        case_dir,
        fmt_key,
        "P2",
        rows=second_rows,
        lines=second_lines,
        raw_bytes=second_raw,
        gz=second_gz,
        create=second_create,
    )
    entries = [
        (probe_meta("P1", bp="1500"), p1_path, p1_side),
        (probe_meta("P2", bp="1600"), p2_path, p2_side),
    ]
    flist = write_import_flist(case_dir, fmt_key, entries)
    args = [
        "--eqtl-flist",
        flist,
        IMPORT_FORMATS[fmt_key]["flag"],
        "--make-besd-dense" if dense else "--make-besd",
        "--geno-uni",
    ]
    return {"name": name, "args": args, "expected": list(expected)}


# ---------------------------------------------------------------------------
# Transform fixture helpers
# ---------------------------------------------------------------------------


def make_snp(chr_id, bp, name, a1="A", a2="G", freq=0.25, gd=0):
    return {
        "chr": chr_id,
        "id": name,
        "gd": gd,
        "bp": bp,
        "a1": a1,
        "a2": a2,
        "freq": freq,
    }


def make_probe(chr_id, bp, name, gene=None, orien="+", gd=0):
    return {
        "chr": chr_id,
        "id": name,
        "gd": gd,
        "bp": bp,
        "gene": gene or f"GENE_{name}",
        "orien": orien,
    }


def make_source(prefix, fmt, snps, probes, by_id, sample_size=-9):
    if fmt == "dense3":
        return write_dense3_source(prefix, snps, probes, by_id, sample_size)
    if fmt == "sparse3":
        return write_sparse3_source(prefix, snps, probes, by_id, sample_size)
    if fmt == "sparse3f":
        return write_sparse3f_source(prefix, snps, probes, by_id)
    if fmt == "dense1":
        return write_dense1_source(prefix, snps, probes, by_id)
    if fmt == "old_sparse":
        prefix = Path(prefix)
        write_esi_file(Path(f"{prefix}.esi"), snps)
        write_epi_file(Path(f"{prefix}.epi"), probes)
        Path(f"{prefix}.besd").write_bytes(struct.pack("=IQ", OLD_SPARSE_TYPE, 0))
        return prefix
    raise ValueError(fmt)


def write_list_file(path, prefixes):
    return write_file(path, lines=[str(prefix) for prefix in prefixes])


def expected_esi_from_snps(snps):
    out = []
    for snp in snps:
        out.append(
            {
                "chr": snp["chr"],
                "id": snp["id"],
                "bp": snp["bp"],
                "a1": str(snp["a1"]).upper(),
                "a2": str(snp["a2"]).upper(),
                "freq": snp.get("freq", -9),
            }
        )
    return out


def expected_epi_from_probes(probes):
    out = []
    for probe in probes:
        out.append(
            {
                "chr": probe["chr"],
                "id": probe["id"],
                "bp": probe["bp"],
                "gene": probe["gene"],
                "orien": probe["orien"],
            }
        )
    return out


# ---------------------------------------------------------------------------
# Case construction: import.cpp
# ---------------------------------------------------------------------------


def build_import_cases(input_dir):
    positive_cases = []
    negative_cases = []

    def add_positive(
        name,
        args,
        expected,
        reference_compatible=True,
        byte_equal_to=None,
    ):
        positive_cases.append(
            {
                "name": name,
                "args": args,
                "expected": expected,
                "reference_compatible": reference_compatible,
                "byte_equal_to": byte_equal_to,
            }
        )

    def add_negative(spec):
        negative_cases.append(spec)

    # Dense SMR reader error branches (vector<string> overload): use a valid
    # first probe and a malformed second probe under --geno-uni so get_esi_info
    # only scans the first file.
    smr_dense_errors = [
        (
            "smr_dense_gz_open",
            {"second_create": False, "second_gz": True},
            ["Error: can not open the file"],
        ),
        (
            "smr_dense_empty_first_row",
            {"second_create": True, "second_raw": b""},
            ["ERROR: the first row of the file", "is empty"],
        ),
        (
            "smr_dense_bad_header",
            {"second_create": True, "second_lines": ["FOO SNP BP A1 A2 Freq Beta SE P"]},
            ['ERROR: the headers should start with "Chr"'],
        ),
        (
            "smr_dense_short_row",
            {
                "second_create": True,
                "second_rows": [base_import_row()],
                "second_lines": None,
            },
            ["ERROR: column number is not correct in row 2."],
        ),
        (
            "smr_dense_na_snp",
            {
                "second_create": True,
                "second_rows": [base_import_row(id="NA")],
            },
            ["ERROR: the SNP name is 'NA' in row 2."],
        ),
        (
            "smr_dense_na_chr",
            {
                "second_create": True,
                "second_rows": [base_import_row(chr="NA")],
            },
            ["ERROR: the chromosome is 'NA' in row 2."],
        ),
        (
            "smr_dense_na_bp",
            {
                "second_create": True,
                "second_rows": [base_import_row(bp="NA")],
            },
            ["ERROR: the SNP position is 'NA' in row 2."],
        ),
    ]
    for name, kwargs, expected in smr_dense_errors:
        if name == "smr_dense_short_row":
            case_dir = Path(input_dir) / name
            case_dir.mkdir(parents=True, exist_ok=True)
            first_rows = [base_import_row(id="rs1", bp="1000")]
            p1, s1 = write_import_probe_file(case_dir, "smr", "P1", rows=first_rows)
            p2, s2 = write_import_probe_file(
                case_dir,
                "smr",
                "P2",
                lines=[
                    IMPORT_FORMATS["smr"]["header"],
                    " ".join(format_import_row("smr", base_import_row()).split()[:-1]),
                ],
            )
            flist = write_import_flist(
                case_dir,
                "smr",
                [
                    (probe_meta("P1", bp="1500"), p1, s1),
                    (probe_meta("P2", bp="1600"), p2, s2),
                ],
            )
            add_negative(
                {
                    "name": name,
                    "args": [
                        "--eqtl-flist",
                        flist,
                        "--smr-format",
                        "--make-besd-dense",
                        "--geno-uni",
                    ],
                    "expected": expected,
                }
            )
        else:
            add_negative(
                make_import_geno_uni_negative(
                    input_dir,
                    name,
                    "smr",
                    dense=True,
                    expected=expected,
                    **kwargs,
                )
            )

    # Sparse SMR reader error branches (snpinfolst overload).
    smr_sparse_errors = [
        (
            "smr_sparse_gz_open",
            {"second_create": False, "second_gz": True},
            ["Couldn't open file"],
        ),
        (
            "smr_sparse_empty_first_row",
            {"second_create": True, "second_raw": b""},
            ["ERROR: the first row of the file", "is empty"],
        ),
        (
            "smr_sparse_bad_header",
            {"second_create": True, "second_lines": ["FOO SNP BP A1 A2 Freq Beta SE P"]},
            ['ERROR: the headers should start with "Chr"'],
        ),
        (
            "smr_sparse_short_row",
            {
                "second_create": True,
                "second_lines": [
                    IMPORT_FORMATS["smr"]["header"],
                    " ".join(format_import_row("smr", base_import_row()).split()[:-1]),
                ],
            },
            ["ERROR: the number of columns is incorrect in row 2."],
        ),
        (
            "smr_sparse_na_snp",
            {
                "second_create": True,
                "second_rows": [base_import_row(id="NA")],
            },
            ["ERROR: the SNP name is 'NA' in row 2."],
        ),
        (
            "smr_sparse_na_chr",
            {
                "second_create": True,
                "second_rows": [base_import_row(chr="NA")],
            },
            ["ERROR: the chromosome is 'NA' in row 2."],
        ),
        (
            "smr_sparse_na_bp",
            {
                "second_create": True,
                "second_rows": [base_import_row(bp="NA")],
            },
            ["ERROR: the SNP position is 'NA' in row 2."],
        ),
    ]
    for name, kwargs, expected in smr_sparse_errors:
        add_negative(
            make_import_geno_uni_negative(
                input_dir,
                name,
                "smr",
                dense=False,
                expected=expected,
                **kwargs,
            )
        )

    # PLINK dense vector reader errors for gz and plain paths.
    plink_dense_errors = [
        (
            "plink_dense_plain_empty",
            {"second_raw": b"", "second_gz": False},
            ["ERROR: the first row of the file", "is empty"],
        ),
        (
            "plink_dense_plain_bad_header",
            {
                "second_lines": ["FOO SNP BP NMISS BETA SE L95 U95 P"],
                "second_gz": False,
            },
            ['ERROR: the headers should start with "CHR"'],
        ),
        (
            "plink_dense_plain_na_chr",
            {"second_rows": [base_import_row(chr="NA")], "second_gz": False},
            ["ERROR: the chromosome is 'NA' in row 2."],
        ),
        (
            "plink_dense_plain_na_snp",
            {"second_rows": [base_import_row(id="NA")], "second_gz": False},
            ["ERROR: the SNP name is 'NA' in row 2."],
        ),
        (
            "plink_dense_plain_na_bp",
            {"second_rows": [base_import_row(bp="NA")], "second_gz": False},
            ["ERROR: the SNP position is 'NA' in row 2."],
        ),
        (
            "plink_dense_gz_open",
            {"second_create": False, "second_gz": True},
            ["Couldn't open file"],
        ),
        (
            "plink_dense_gz_empty",
            {"second_raw": b"", "second_gz": True},
            ["ERROR: the first row of the file", "is empty"],
        ),
        (
            "plink_dense_gz_bad_header",
            {
                "second_lines": ["FOO SNP BP NMISS BETA SE L95 U95 P"],
                "second_gz": True,
            },
            ['ERROR: the headers should start with "CHR"'],
        ),
        (
            "plink_dense_gz_short_row",
            {
                "second_lines": [
                    IMPORT_FORMATS["plink"]["header"],
                    " ".join(format_import_row("plink", base_import_row()).split()[:-1]),
                ],
                "second_gz": True,
            },
            ["ERROR: the number of columns is incorrect in row 2."],
        ),
        (
            "plink_dense_gz_na_chr",
            {"second_rows": [base_import_row(chr="NA")], "second_gz": True},
            ["ERROR: the chromosome is 'NA' in row 2."],
        ),
        (
            "plink_dense_gz_na_snp",
            {"second_rows": [base_import_row(id="NA")], "second_gz": True},
            ["ERROR: the SNP name is 'NA' in row 2."],
        ),
        (
            "plink_dense_gz_na_bp",
            {"second_rows": [base_import_row(bp="NA")], "second_gz": True},
            ["ERROR: the SNP position is 'NA' in row 2."],
        ),
    ]
    for name, kwargs, expected in plink_dense_errors:
        add_negative(
            make_import_geno_uni_negative(
                input_dir,
                name,
                "plink",
                dense=True,
                expected=expected,
                **kwargs,
            )
        )

    # PLINK sparse snpinfolst reader error branches.
    for name, kwargs, expected in plink_dense_errors:
        if "plain" in name or "gz_short" in name:
            continue
        add_negative(
            make_import_geno_uni_negative(
                input_dir,
                name.replace("plink_dense_", "plink_sparse_"),
                "plink",
                dense=False,
                expected=expected,
                **kwargs,
            )
        )

    # Merlin reader error branches (shared by dense/full and selection paths).
    merlin_errors = [
        (
            "merlin_open_failure",
            {"second_create": False},
            ["Couldn't open file"],
        ),
        (
            "merlin_empty_first_row",
            {"second_raw": b""},
            ["ERROR: the first row of the file", "is empty"],
        ),
        (
            "merlin_bad_header",
            {"second_lines": ["FOO SNP A1 A2 FREQ X BETA SE Y Z P"]},
            ['ERROR: the headers should start with "CHR"'],
        ),
        (
            "merlin_na_chr",
            {"second_rows": [base_import_row(chr="NA")]},
            ["ERROR: the chromosome is 'NA' in row 2."],
        ),
        (
            "merlin_na_snp",
            {"second_rows": [base_import_row(id="NA")]},
            ["ERROR: the SNP name is 'NA' in row 2."],
        ),
        (
            "merlin_bad_freq",
            {"second_rows": [base_import_row(freq="0")]},
            ["ERROR: Allele frequency should be between 0 and 1 in row 2."],
        ),
    ]
    for name, kwargs, expected in merlin_errors:
        add_negative(
            make_import_geno_uni_negative(
                input_dir,
                name,
                "merlin",
                dense=True,
                expected=expected,
                **kwargs,
            )
        )

    # GEMMA dense vector reader error branches.
    gemma_dense_errors = [
        (
            "gemma_dense_gz_open",
            {"second_create": False, "second_gz": True},
            ["Couldn't open file"],
        ),
        (
            "gemma_dense_empty",
            {"second_raw": b"", "second_gz": False},
            ["ERROR: the first row of the file", "is empty"],
        ),
        (
            "gemma_dense_bad_header",
            {
                "second_lines": ["FOO rs ps n_miss allele1 allele0 af beta se l_remle p_wald"],
                "second_gz": False,
            },
            ['ERROR: the headers should start with "chr"'],
        ),
        (
            "gemma_dense_na_chr",
            {"second_rows": [base_import_row(chr="NA")], "second_gz": False},
            ["ERROR: the chromosome is 'NA' in row 2."],
        ),
        (
            "gemma_dense_na_snp",
            {"second_rows": [base_import_row(id="NA")], "second_gz": False},
            ["ERROR: the SNP name is 'NA' in row 2."],
        ),
        (
            "gemma_dense_na_bp",
            {"second_rows": [base_import_row(bp="NA")], "second_gz": False},
            ["ERROR: the SNP position is 'NA' in row 2."],
        ),
    ]
    for name, kwargs, expected in gemma_dense_errors:
        add_negative(
            make_import_geno_uni_negative(
                input_dir,
                name,
                "gemma",
                dense=True,
                expected=expected,
                **kwargs,
            )
        )

    # GEMMA sparse snpinfolst reader error branches.
    for name, kwargs, expected in gemma_dense_errors:
        add_negative(
            make_import_geno_uni_negative(
                input_dir,
                name.replace("gemma_dense_", "gemma_sparse_"),
                "gemma",
                dense=False,
                expected=expected,
                **kwargs,
            )
        )

    # BOLT dense vector reader error branches.
    bolt_dense_errors = [
        (
            "bolt_dense_gz_open",
            {"second_create": False, "second_gz": True},
            ["Couldn't open file"],
        ),
        (
            "bolt_dense_empty",
            {"second_raw": b"", "second_gz": False},
            ["ERROR: the first row of the file", "is empty"],
        ),
        (
            "bolt_dense_bad_header",
            {
                "second_lines": ["FOO CHR BP GENPOS A1 A2 FREQ INFO BETA SE X P"],
                "second_gz": False,
            },
            ['ERROR: the headers should start with "SNP"'],
        ),
        (
            "bolt_dense_na_snp",
            {"second_rows": [base_import_row(id="NA")], "second_gz": False},
            ["ERROR: the SNP name is 'NA' in row 2."],
        ),
        (
            "bolt_dense_na_chr",
            {"second_rows": [base_import_row(chr="NA")], "second_gz": False},
            ["ERROR: the chromosome is 'NA' in row 2."],
        ),
        (
            "bolt_dense_na_bp",
            {"second_rows": [base_import_row(bp="NA")], "second_gz": False},
            ["ERROR: the SNP position is 'NA' in row 2."],
        ),
    ]
    for name, kwargs, expected in bolt_dense_errors:
        add_negative(
            make_import_geno_uni_negative(
                input_dir,
                name,
                "bolt",
                dense=True,
                expected=expected,
                **kwargs,
            )
        )

    # BOLT sparse snpinfolst reader error branches.
    for name, kwargs, expected in bolt_dense_errors:
        add_negative(
            make_import_geno_uni_negative(
                input_dir,
                name.replace("bolt_dense_", "bolt_sparse_"),
                "bolt",
                dense=False,
                expected=expected,
                **kwargs,
            )
        )

    # Positive dense SMR with X/Y chromosomes and NA alleles in get_esi_info.
    smr_xy_rows = [
        base_import_row(
            chr="X",
            id="rsX",
            bp="1000",
            a1="NA",
            a2="G",
            freq="0.30",
            beta="0.20",
            se="0.05",
        ),
        base_import_row(
            chr="Y",
            id="rsY",
            bp="2000",
            a1="A",
            a2="NA",
            freq="0.40",
            beta="0.30",
            se="0.06",
        ),
    ]
    args = make_import_positive(
        input_dir,
        "pos_smr_dense_na_alleles_xy",
        "smr",
        [
            {
                "meta": probe_meta("P1", chr="X", bp="1500"),
                "rows": smr_xy_rows,
            }
        ],
        dense=True,
    )
    add_positive(
        "pos_smr_dense_na_alleles_xy",
        args,
        {
            "type": DENSE_FILE_TYPE_3,
            "esi": [
                {
                    "chr": "23",
                    "id": "rsX",
                    "bp": "1000",
                    "a1": "NA",
                    "a2": "G",
                    "freq": "0.30",
                },
                {
                    "chr": "24",
                    "id": "rsY",
                    "bp": "2000",
                    "a1": "A",
                    "a2": "NA",
                    "freq": "0.40",
                },
            ],
            "epi": [
                {
                    "chr": "23",
                    "id": "P1",
                    "bp": "1500",
                    "gene": "GENE_P1",
                    "orien": "+",
                }
            ],
            "cells": {
                ("P1", "rsX"): (0.20, 0.05),
                ("P1", "rsY"): (0.30, 0.06),
            },
            "log_substrings": ["WARNING: Allele infomation of row"],
        },
    )

    # Positive dense SMR with a duplicated SNP row (reader warning).
    dup_rows = [
        base_import_row(id="rs1", bp="1000", beta="0.20", se="0.05"),
        base_import_row(id="rs1", bp="1000", beta="0.40", se="0.08"),
    ]
    args = make_import_positive(
        input_dir,
        "pos_smr_dense_duplicate_row",
        "smr",
        [{"meta": probe_meta("P1", bp="1500"), "rows": dup_rows}],
        dense=True,
    )
    add_positive(
        "pos_smr_dense_duplicate_row",
        args,
        {
            "type": DENSE_FILE_TYPE_3,
            "esi": [
                {
                    "chr": "1",
                    "id": "rs1",
                    "bp": "1000",
                    "a1": "A",
                    "a2": "G",
                    "freq": "0.30",
                }
            ],
            "epi": [
                {
                    "chr": "1",
                    "id": "P1",
                    "bp": "1500",
                    "gene": "GENE_P1",
                    "orien": "+",
                }
            ],
            "cells": {("P1", "rs1"): (0.20, 0.05)},
            "log_substrings": ["WARNING: duplicated SNP ID rs1"],
        },
    )

    # Positive sparse SMR: NA frequency branch and duplicate row warning.
    sparse_smr_rows = [
        base_import_row(id="rs1", bp="1000", freq=None, beta="0.20", se="0.05"),
        base_import_row(id="rs1", bp="1000", freq="0.40", beta="0.45", se="0.09"),
    ]
    args = make_import_positive(
        input_dir,
        "pos_smr_sparse_freq_na_duplicate",
        "smr",
        [{"meta": probe_meta("P1", bp="1500"), "rows": sparse_smr_rows}],
        dense=False,
    )
    add_positive(
        "pos_smr_sparse_freq_na_duplicate",
        args,
        {
            "type": SPARSE_FILE_TYPE_3,
            "esi": [
                {
                    "chr": "1",
                    "id": "rs1",
                    "bp": "1000",
                    "a1": "A",
                    "a2": "G",
                    "freq": None,
                }
            ],
            "epi": [
                {
                    "chr": "1",
                    "id": "P1",
                    "bp": "1500",
                    "gene": "GENE_P1",
                    "orien": "+",
                }
            ],
            "cells": {("P1", "rs1"): (0.20, 0.05)},
            "log_substrings": ["WARNING: duplicated SNP ID rs1"],
            "summary_expected": True,
        },
    )

    # Positive PLINK dense gz and plain with NA beta/SE row (warnings + missing
    # cell).  Both should produce byte-identical artifacts.
    plink_na_rows = [
        base_import_row(id="rs1", bp="1000", beta="0.25", se="0.05"),
        base_import_row(id="rs2", bp="2000", beta=None, se="0.06"),
    ]
    plink_expected = {
        "type": DENSE_FILE_TYPE_3,
        "esi": [
            {
                "chr": "1",
                "id": "rs1",
                "bp": "1000",
                "a1": "A",
                "a2": "G",
                "freq": None,
            },
            {
                "chr": "1",
                "id": "rs2",
                "bp": "2000",
                "a1": "A",
                "a2": "G",
                "freq": None,
            },
        ],
        "epi": [
            {
                "chr": "1",
                "id": "P1",
                "bp": "1500",
                "gene": "GENE_P1",
                "orien": "+",
            }
        ],
        "cells": {("P1", "rs1"): (0.25, 0.05)},
        "log_substrings": ["WARNING: this row is omitted because beta or SE is missing"],
    }
    for suffix, gz in (("plain", False), ("gz", True)):
        name = f"pos_plink_dense_na_{suffix}"
        args = make_import_positive(
            input_dir,
            name,
            "plink",
            [
                {
                    "meta": probe_meta("P1", bp="1500"),
                    "rows": plink_na_rows,
                    "gz": gz,
                }
            ],
            dense=True,
        )
        add_positive(
            name,
            args,
            plink_expected,
            byte_equal_to=(
                "pos_plink_dense_na_plain" if suffix == "gz" else None
            ),
        )

    # Positive sparse GEMMA with NA freq branch and NA beta/SE warning.
    gemma_sparse_rows = [
        base_import_row(id="rs1", bp="1000", freq=None, beta="0.20", se="0.05"),
        base_import_row(id="rs2", bp="2000", freq="0.40", beta=None, se=None),
    ]
    args = make_import_positive(
        input_dir,
        "pos_gemma_sparse_freq_na_na_beta",
        "gemma",
        [{"meta": probe_meta("P1", bp="1500"), "rows": gemma_sparse_rows}],
        dense=False,
    )
    add_positive(
        "pos_gemma_sparse_freq_na_na_beta",
        args,
        {
            "type": SPARSE_FILE_TYPE_3,
            "esi": [
                {
                    "chr": "1",
                    "id": "rs1",
                    "bp": "1000",
                    "a1": "A",
                    "a2": "G",
                    "freq": None,
                },
                {
                    "chr": "1",
                    "id": "rs2",
                    "bp": "2000",
                    "a1": "A",
                    "a2": "G",
                    "freq": "0.40",
                },
            ],
            "epi": [
                {
                    "chr": "1",
                    "id": "P1",
                    "bp": "1500",
                    "gene": "GENE_P1",
                    "orien": "+",
                }
            ],
            "cells": {("P1", "rs1"): (0.20, 0.05)},
            "log_substrings": ["WARNING: this row is omitted because beta or SE is missing"],
            "summary_expected": True,
        },
    )

    # Positive sparse BOLT with NA freq branch and NA beta/SE warning.
    bolt_sparse_rows = [
        base_import_row(id="rs1", bp="1000", freq=None, beta="0.20", se="0.05"),
        base_import_row(id="rs2", bp="2000", freq="0.40", beta=None, se=None),
    ]
    args = make_import_positive(
        input_dir,
        "pos_bolt_sparse_freq_na_na_beta",
        "bolt",
        [{"meta": probe_meta("P1", bp="1500"), "rows": bolt_sparse_rows}],
        dense=False,
    )
    add_positive(
        "pos_bolt_sparse_freq_na_na_beta",
        args,
        {
            "type": SPARSE_FILE_TYPE_3,
            "esi": [
                {
                    "chr": "1",
                    "id": "rs1",
                    "bp": "1000",
                    "a1": "A",
                    "a2": "G",
                    "freq": None,
                },
                {
                    "chr": "1",
                    "id": "rs2",
                    "bp": "2000",
                    "a1": "A",
                    "a2": "G",
                    "freq": "0.40",
                },
            ],
            "epi": [
                {
                    "chr": "1",
                    "id": "P1",
                    "bp": "1500",
                    "gene": "GENE_P1",
                    "orien": "+",
                }
            ],
            "cells": {("P1", "rs1"): (0.20, 0.05)},
            "log_substrings": ["WARNING: this row is omitted because beta or SE is missing"],
            "summary_expected": True,
        },
    )

    # Positive dense BOLT with NA beta/SE warning.
    args = make_import_positive(
        input_dir,
        "pos_bolt_dense_na_beta",
        "bolt",
        [
            {
                "meta": probe_meta("P1", bp="1500"),
                "rows": [
                    base_import_row(id="rs1", bp="1000", beta="0.20", se="0.05"),
                    base_import_row(id="rs2", bp="2000", beta=None, se=None),
                ],
            }
        ],
        dense=True,
    )
    add_positive(
        "pos_bolt_dense_na_beta",
        args,
        {
            "type": DENSE_FILE_TYPE_3,
            "esi": [
                {
                    "chr": "1",
                    "id": "rs1",
                    "bp": "1000",
                    "a1": "A",
                    "a2": "G",
                    "freq": "0.30",
                },
                {
                    "chr": "1",
                    "id": "rs2",
                    "bp": "2000",
                    "a1": "A",
                    "a2": "G",
                    "freq": "0.30",
                },
            ],
            "epi": [
                {
                    "chr": "1",
                    "id": "P1",
                    "bp": "1500",
                    "gene": "GENE_P1",
                    "orien": "+",
                }
            ],
            "cells": {("P1", "rs1"): (0.20, 0.05)},
            "log_substrings": ["WARNING: this row is omitted because beta or SE is missing"],
        },
    )

    # Positive dense Merlin with duplicate SNP IDs in the map file (read_mapfile
    # warning and rename branch).
    args = make_import_positive(
        input_dir,
        "pos_merlin_duplicate_map_snp",
        "merlin",
        [
            {
                "meta": probe_meta("P1", bp="1500"),
                "rows": [
                    base_import_row(id="rs1", bp="1000", beta="0.20", se="0.05")
                ],
                "side_lines": ["1 rs1 1000", "1 rs1 2000"],
            }
        ],
        dense=True,
    )
    add_positive(
        "pos_merlin_duplicate_map_snp",
        args,
        {
            "type": DENSE_FILE_TYPE_3,
            "esi": [
                {
                    "chr": "1",
                    "id": "rs1",
                    "bp": "1000",
                    "a1": "A",
                    "a2": "G",
                    "freq": "0.30",
                }
            ],
            "epi": [
                {
                    "chr": "1",
                    "id": "P1",
                    "bp": "1500",
                    "gene": "GENE_P1",
                    "orien": "+",
                }
            ],
            "cells": {("P1", "rs1"): (0.20, 0.05)},
            "log_substrings": ["Warning: Duplicated SNP ID"],
        },
        reference_compatible=False,
    )

    # Low-sparsity dense --make-besd-dense paths call save_full_txts_sbesd.
    def build_low_sparsity_probes(fmt_key, count=3, gz=False):
        specs = []
        for idx in range(count):
            snp_id = f"rs{idx + 1}"
            rows = [
                base_import_row(
                    id=snp_id,
                    bp=str(1000 * (idx + 1)),
                    beta=str(0.1 * (idx + 1)),
                    se="0.05",
                )
            ]
            specs.append(
                {
                    "meta": probe_meta(
                        f"P{idx + 1}", bp=str(1500 + 1000 * idx)
                    ),
                    "rows": rows,
                    "gz": gz,
                }
            )
        return specs

    def expected_low_sparsity(count=3):
        esi = []
        epi = []
        cells = {}
        for idx in range(count):
            snp_id = f"rs{idx + 1}"
            probe_id = f"P{idx + 1}"
            esi.append(
                {
                    "chr": "1",
                    "id": snp_id,
                    "bp": str(1000 * (idx + 1)),
                    "a1": "A",
                    "a2": "G",
                    "freq": "0.30",
                }
            )
            epi.append(
                {
                    "chr": "1",
                    "id": probe_id,
                    "bp": str(1500 + 1000 * idx),
                    "gene": f"GENE_{probe_id}",
                    "orien": "+",
                }
            )
            cells[(probe_id, snp_id)] = (0.1 * (idx + 1), 0.05)
        return {
            "type": SPARSE_FILE_TYPE_3,
            "esi": esi,
            "epi": epi,
            "cells": cells,
        }

    for fmt_key, suffix in (
        ("plink", "plain"),
        ("plink", "gz"),
        ("gemma", "plain"),
        ("bolt", "plain"),
    ):
        name = f"pos_full_dense_{fmt_key}_lowsp_{suffix}"
        gz = suffix == "gz"
        args = make_import_positive(
            input_dir,
            name,
            fmt_key,
            build_low_sparsity_probes(fmt_key, gz=gz),
            dense=True,
        )
        spec = expected_low_sparsity()
        if fmt_key == "plink":
            for row in spec["esi"]:
                row["freq"] = None
        add_positive(
            name,
            args,
            spec,
            # The older baseline reference re-processes the final gzip record
            # at EOF in read_plink_qassoc_gz, flipping the low-density branch.
            reference_compatible=not (fmt_key == "plink" and gz),
            byte_equal_to=(
                "pos_full_dense_plink_lowsp_plain"
                if fmt_key == "plink" and gz
                else None
            ),
        )

    # Full sparse path: allele flip branch (line 1662-1666).
    flip_probes = [
        {
            "meta": probe_meta("P1", bp="1500"),
            "rows": [
                base_import_row(id="rs1", bp="1000", a1="A", a2="G", beta="0.20", se="0.05")
            ],
        },
        {
            "meta": probe_meta("P2", bp="2500"),
            "rows": [
                base_import_row(id="rs2", bp="2000", a1="A", a2="G", beta="0.30", se="0.06")
            ],
        },
        {
            "meta": probe_meta("P3", bp="3500"),
            "rows": [
                base_import_row(id="rs3", bp="3000", a1="A", a2="G", beta="0.40", se="0.07")
            ],
        },
        {
            "meta": probe_meta("P4", bp="4500"),
            "rows": [
                base_import_row(id="rs1", bp="1000", a1="G", a2="A", beta="0.50", se="0.08")
            ],
        },
    ]
    args = make_import_positive(
        input_dir, "pos_full_dense_smr_allele_flip", "smr", flip_probes, dense=True
    )
    add_positive(
        "pos_full_dense_smr_allele_flip",
        args,
        {
            "type": SPARSE_FILE_TYPE_3,
            "esi": [
                {
                    "chr": "1",
                    "id": "rs1",
                    "bp": "1000",
                    "a1": "A",
                    "a2": "G",
                    "freq": "0.30",
                },
                {
                    "chr": "1",
                    "id": "rs2",
                    "bp": "2000",
                    "a1": "A",
                    "a2": "G",
                    "freq": "0.30",
                },
                {
                    "chr": "1",
                    "id": "rs3",
                    "bp": "3000",
                    "a1": "A",
                    "a2": "G",
                    "freq": "0.30",
                },
            ],
            "epi": [
                {
                    "chr": "1",
                    "id": f"P{idx}",
                    "bp": str(500 + 1000 * idx),
                    "gene": f"GENE_P{idx}",
                    "orien": "+",
                }
                for idx in range(1, 5)
            ],
            "cells": {
                ("P1", "rs1"): (0.20, 0.05),
                ("P2", "rs2"): (0.30, 0.06),
                ("P3", "rs3"): (0.40, 0.07),
                ("P4", "rs1"): (-0.50, 0.08),
            },
        },
    )

    # Full sparse path: allele mismatch error (line 1668-1671).
    mismatch_probes = [dict(item) for item in flip_probes]
    mismatch_probes[3] = {
        "meta": probe_meta("P4", bp="4500"),
        "rows": [
            base_import_row(id="rs1", bp="1000", a1="A", a2="C", beta="0.50", se="0.08")
        ],
    }
    mismatch_dir = Path(input_dir) / "neg_full_dense_smr_allele_mismatch"
    mismatch_dir.mkdir(parents=True, exist_ok=True)
    entries = []
    for spec in mismatch_probes:
        meta = spec["meta"]
        path, side = write_import_probe_file(
            mismatch_dir, "smr", meta["id"], rows=spec["rows"]
        )
        entries.append((meta, path, side))
    flist = write_import_flist(mismatch_dir, "smr", entries)
    add_negative(
        {
            "name": "neg_full_dense_smr_allele_mismatch",
            "args": [
                "--eqtl-flist",
                flist,
                "--smr-format",
                "--make-besd-dense",
            ],
            "expected": [
                "ERROR: inconsistent allele pairs of SNP rs1 found",
                "Discrepant Allele pairs",
            ],
        }
    )

    # Full sparse path: duplicate SNP warning (line 1681-1682) using GEMMA.
    dup_gemma_probes = build_low_sparsity_probes("gemma", count=5)
    dup_gemma_probes[0]["rows"] = [
        base_import_row(id="rs1", bp="1000", beta="0.10", se="0.05"),
        base_import_row(id="rs1", bp="1000", beta="0.11", se="0.05"),
    ]
    args = make_import_positive(
        input_dir,
        "pos_full_dense_gemma_dup_row",
        "gemma",
        dup_gemma_probes,
        dense=True,
    )
    add_positive(
        "pos_full_dense_gemma_dup_row",
        args,
        {
            "type": SPARSE_FILE_TYPE_3,
            "esi": [
                {
                    "chr": "1",
                    "id": f"rs{idx + 1}",
                    "bp": str(1000 * (idx + 1)),
                    "a1": "A",
                    "a2": "G",
                    "freq": "0.30",
                }
                for idx in range(5)
            ],
            "epi": [
                {
                    "chr": "1",
                    "id": f"P{idx + 1}",
                    "bp": str(1500 + 1000 * idx),
                    "gene": f"GENE_P{idx + 1}",
                    "orien": "+",
                }
                for idx in range(5)
            ],
            "cells": {
                (f"P{idx + 1}", f"rs{idx + 1}"): (
                    0.1 * (idx + 1) if idx else 0.10,
                    0.05,
                )
                for idx in range(5)
            },
            "log_substrings": ["WARNING: duplicated SNP ID rs1 for the probe P1"],
        },
    )

    # Full sparse path: NA value skipped warning (line 1685) using SMR.
    na_probes = build_low_sparsity_probes("smr", count=4)
    na_probes[3]["rows"] = [
        base_import_row(id="rs4", bp="4000", beta=None, se=None)
    ]
    args = make_import_positive(
        input_dir,
        "pos_full_dense_smr_na_row_skip",
        "smr",
        na_probes,
        dense=True,
    )
    add_positive(
        "pos_full_dense_smr_na_row_skip",
        args,
        {
            "type": SPARSE_FILE_TYPE_3,
            "esi": [
                {
                    "chr": "1",
                    "id": f"rs{idx + 1}",
                    "bp": str(1000 * (idx + 1)),
                    "a1": "A",
                    "a2": "G",
                    "freq": "0.30",
                }
                for idx in range(4)
            ],
            "epi": [
                {
                    "chr": "1",
                    "id": f"P{idx + 1}",
                    "bp": str(1500 + 1000 * idx),
                    "gene": f"GENE_P{idx + 1}",
                    "orien": "+",
                }
                for idx in range(4)
            ],
            "cells": {
                (f"P{idx + 1}", f"rs{idx + 1}"): (0.1 * (idx + 1), 0.05)
                for idx in range(3)
            },
            "log_substrings": ['WARNING: SNP rs4  with "NA" value is found and skipped.'],
        },
    )

    # slct_sparse_per_prb: trans region erases a previously selected "other"
    # SNP from other_idx (lines 1802-1803).  Probe is on chr 2; both SNPs are on
    # chr 1: the first is an "other" hit (5e-8 < p < 1e-5), the second is a
    # trans hit (p <= 5e-8) within the 1 Mb trans window.
    trans_rows = [
        base_import_row(
            chr="1", id="rs_other", bp="1000000", beta="0.47", se="0.10"
        ),
        base_import_row(
            chr="1", id="rs_trans", bp="1500000", beta="0.60", se="0.10"
        ),
    ]
    args = make_import_positive(
        input_dir,
        "pos_slct_trans_merges_other",
        "smr",
        [
            {
                "meta": probe_meta("P1", chr="2", bp="1000"),
                "rows": trans_rows,
            }
        ],
        dense=False,
    )
    add_positive(
        "pos_slct_trans_merges_other",
        args,
        {
            "type": SPARSE_FILE_TYPE_3,
            "esi": [
                {
                    "chr": "1",
                    "id": "rs_other",
                    "bp": "1000000",
                    "a1": "A",
                    "a2": "G",
                    "freq": "0.30",
                },
                {
                    "chr": "1",
                    "id": "rs_trans",
                    "bp": "1500000",
                    "a1": "A",
                    "a2": "G",
                    "freq": "0.30",
                },
            ],
            "epi": [
                {
                    "chr": "2",
                    "id": "P1",
                    "bp": "1000",
                    "gene": "GENE_P1",
                    "orien": "+",
                }
            ],
            "cells": {
                ("P1", "rs_other"): (0.47, 0.10),
                ("P1", "rs_trans"): (0.60, 0.10),
            },
            "summary_expected": True,
        },
    )

    # Sparse selection path: SNP not in output SNP set under --geno-uni
    # (lines 2059, 2062-2063 of import.cpp).
    case_dir = Path(input_dir) / "neg_sparse_geno_uni_missing_snp"
    case_dir.mkdir(parents=True, exist_ok=True)
    p1_path, s1 = write_import_probe_file(
        case_dir, "smr", "P1", rows=[base_import_row(id="rs1", bp="1000")]
    )
    p2_path, s2 = write_import_probe_file(
        case_dir,
        "smr",
        "P2",
        rows=[base_import_row(id="rs2", bp="2000")],
    )
    flist = write_import_flist(
        case_dir,
        "smr",
        [
            (probe_meta("P1", bp="1500"), p1_path, s1),
            (probe_meta("P2", bp="1600"), p2_path, s2),
        ],
    )
    add_negative(
        {
            "name": "neg_sparse_geno_uni_missing_snp",
            "args": [
                "--eqtl-flist",
                flist,
                "--smr-format",
                "--make-besd",
                "--geno-uni",
            ],
            "expected": [
                "ERROR: SNP rs2 is not in the output SNP set",
            ],
        }
    )

    # Sparse selection Merlin path: SNP missing from .map (lines 2012-2014).
    case_dir = Path(input_dir) / "neg_sparse_merlin_missing_map_snp"
    case_dir.mkdir(parents=True, exist_ok=True)
    p1_path, s1 = write_import_probe_file(
        case_dir,
        "merlin",
        "P1",
        rows=[base_import_row(id="rs1", bp="1000")],
        side_lines=["1 rs1 1000"],
    )
    p2_path, s2 = write_import_probe_file(
        case_dir,
        "merlin",
        "P2",
        rows=[base_import_row(id="rs2", bp="2000")],
        side_lines=["1 rs1 1000"],
    )
    flist = write_import_flist(
        case_dir,
        "merlin",
        [
            (probe_meta("P1", bp="1500"), p1_path, s1),
            (probe_meta("P2", bp="1600"), p2_path, s2),
        ],
    )
    add_negative(
        {
            "name": "neg_sparse_merlin_missing_map_snp",
            "args": [
                "--eqtl-flist",
                flist,
                "--merlin-fastassoc-format",
                "--make-besd",
                "--geno-uni",
            ],
            "expected": [
                "ERROR: can not find SNP rs2 in the bim file",
            ],
        }
    )

    # make_besd_fmat: Matrix-eQTL t-stat 0 on an already-registered probe
    # (lines 2430-2432).
    case_dir = Path(input_dir) / "neg_fmat_mateqtl_existing_probe_t0"
    fmat_path = write_file(
        case_dir / "in.txt",
        lines=[
            "SNP gene beta t_stat p",
            "rs1 P1 0.2 4.0 0.01",
            "rs2 P1 -0.3 0 0.01",
        ],
    )
    add_negative(
        {
            "name": "neg_fmat_mateqtl_existing_probe_t0",
            "args": [
                "--eqtl-summary",
                fmat_path,
                "--matrix-eqtl-format",
                "--make-besd",
            ],
            "expected": [
                "ERROR: t-stat is 0 at row 3, which is invalid.",
            ],
        }
    )

    return positive_cases, negative_cases


# ---------------------------------------------------------------------------
# Case construction: transform.cpp
# ---------------------------------------------------------------------------


def build_transform_cases(input_dir):
    positive_cases = []
    negative_cases = []

    def add_positive(
        name,
        args,
        expected,
        reference_compatible=True,
        byte_equal_to=None,
    ):
        positive_cases.append(
            {
                "name": name,
                "args": args,
                "expected": expected,
                "reference_compatible": reference_compatible,
                "byte_equal_to": byte_equal_to,
            }
        )

    def add_negative(
        name,
        args,
        expected,
        collision_suffix=None,
        setup=None,
    ):
        negative_cases.append(
            {
                "name": name,
                "args": args,
                "expected": list(expected),
                "collision_suffix": collision_suffix,
                "setup": setup,
            }
        )

    base_snp = make_snp(1, 1000, "rs1", "A", "G", 0.3)
    base_probe = make_probe(1, 1000, "P1")

    # make_sparse_besd: SPARSE_FILE_TYPE_3F success path (lines 2637-2638).
    src = make_source(
        Path(input_dir) / "msb_sparse3f_success_src",
        "sparse3f",
        [base_snp],
        [base_probe],
        {("P1", "rs1"): (0.25, 0.05)},
    )
    add_positive(
        "pos_msb_sparse3f_success",
        [
            "--beqtl-summary",
            src,
            "--make-besd",
            "--extract-cis",
        ],
        {
            "type": SPARSE_FILE_TYPE_3,
            "sample_size": -9,
            "esi": expected_esi_from_snps([base_snp]),
            "epi": expected_epi_from_probes([base_probe]),
            "cells": {("P1", "rs1"): (0.25, 0.05)},
            "summary_expected": True,
        },
    )

    # make_sparse_besd: dense source sample-size preservation.
    src = make_source(
        Path(input_dir) / "msb_dense_sample_size_src",
        "dense3",
        [base_snp],
        [base_probe],
        {("P1", "rs1"): (0.25, 0.05)},
        sample_size=500,
    )
    add_positive(
        "pos_msb_dense_sample_size_preserved",
        [
            "--beqtl-summary",
            src,
            "--make-besd",
            "--extract-cis",
        ],
        {
            "type": SPARSE_FILE_TYPE_3,
            "sample_size": 500,
            "esi": expected_esi_from_snps([base_snp]),
            "epi": expected_epi_from_probes([base_probe]),
            "cells": {("P1", "rs1"): (0.25, 0.05)},
            "summary_expected": True,
        },
        # The older baseline loses the dense sample size in make_sparse_besd.
        reference_compatible=False,
    )

    # make_sparse_besd: old dense Type-1 source accepted.
    src = make_source(
        Path(input_dir) / "msb_dense1_source",
        "dense1",
        [base_snp],
        [base_probe],
        {("P1", "rs1"): (0.25, 0.05)},
    )
    add_positive(
        "pos_msb_dense1_source",
        [
            "--beqtl-summary",
            src,
            "--make-besd",
            "--extract-cis",
        ],
        {
            "type": SPARSE_FILE_TYPE_3,
            "sample_size": -9,
            "esi": expected_esi_from_snps([base_snp]),
            "epi": expected_epi_from_probes([base_probe]),
            "cells": {("P1", "rs1"): (0.25, 0.05)},
            "summary_expected": True,
        },
    )

    # make_sparse_besd: QC zero-frequency warning in dense and sparse sources
    # (lines 2789-2790 and 2361-2362).
    qc_zero_snps = [
        make_snp(1, 1000, "rs_zero", "A", "G", 0.0),
        make_snp(1, 2000, "rs1", "A", "G", 0.3),
        make_snp(1, 3000, "rs2", "A", "G", 0.4),
        make_snp(1, 4000, "rs3", "A", "G", 0.25),
        make_snp(1, 5000, "rs4", "A", "G", 0.2),
    ]
    qc_zero_probe = make_probe(1, 2000, "P1")
    qc_zero_cells = {
        ("P1", "rs_zero"): (0.2, 0.05),
        ("P1", "rs1"): (0.2, 0.05),
        ("P1", "rs2"): (0.15, 0.04),
        ("P1", "rs3"): (0.25, 0.06),
        ("P1", "rs4"): (0.30, 0.07),
    }
    for fmt_key, label, missing_line in (
        ("dense3", "dense", "2789"),
        ("sparse3", "sparse", "2361"),
    ):
        src = make_source(
            Path(input_dir) / f"msb_qc_freq0_{label}_src",
            fmt_key,
            qc_zero_snps,
            [qc_zero_probe],
            qc_zero_cells,
            sample_size=-9,
        )
        add_positive(
            f"pos_msb_qc_freq0_warn_{label}_{missing_line}",
            [
                "--beqtl-summary",
                src,
                "--make-besd",
                "--beqtl-qc",
                "0",
                "--extract-cis",
            ],
            {
                "type": SPARSE_FILE_TYPE_3,
                "sample_size": -9,
                "log_substrings": [
                    "frequency is 0. This SNP would be excluded."
                ],
                "summary_expected": True,
                "files_expected": [".qc.summary", ".outlier"],
            },
        )

    # make_sparse_besd: sparse source --exclude-snp-p branch (line 2346).
    two_snps = [
        make_snp(1, 1000, "rs_sig", "A", "G", 0.3),
        make_snp(1, 1200, "rs_ns", "A", "G", 0.3),
    ]
    src = make_source(
        Path(input_dir) / "msb_exclude_snp_p_sparse_src",
        "sparse3",
        two_snps,
        [make_probe(1, 1000, "P1")],
        {
            ("P1", "rs_sig"): (0.5, 0.1),
            ("P1", "rs_ns"): (0.01, 0.1),
        },
    )
    add_positive(
        "pos_msb_exclude_snp_p_sparse",
        [
            "--beqtl-summary",
            src,
            "--make-besd",
            "--exclude-snp-p",
            "0.5",
            "--extract-cis",
        ],
        {
            "type": SPARSE_FILE_TYPE_3,
            "esi": expected_esi_from_snps(two_snps),
            "epi": expected_epi_from_probes([make_probe(1, 1000, "P1")]),
            "cells": {("P1", "rs_ns"): (0.01, 0.1)},
            "summary_expected": True,
        },
    )

    # make_sparse_besd: sparse source --rm-technical branch (lines 2299-2300,
    # 2349-2351).
    tech_snp = make_snp(1, 1000, "rs_tech", "A", "G", 0.3)
    trans_snp = make_snp(2, 1000, "rs_trans", "C", "T", 0.3)
    tech_probe = make_probe(1, 1000, "P1")
    src = make_source(
        Path(input_dir) / "msb_rm_technical_sparse_src",
        "sparse3",
        [tech_snp, trans_snp],
        [tech_probe],
        {
            ("P1", "rs_tech"): (0.5, 0.1),
            ("P1", "rs_trans"): (0.6, 0.1),
        },
    )
    regions = write_file(
        Path(input_dir) / "msb_rm_technical_sparse_regions.txt",
        lines=["1 P1 900 1100"],
    )
    add_positive(
        "pos_msb_rm_technical_sparse",
        [
            "--beqtl-summary",
            src,
            "--make-besd",
            "--rm-technical",
            regions,
            "--p-technical",
            "1",
        ],
        {
            "type": SPARSE_FILE_TYPE_3,
            "esi": expected_esi_from_snps([tech_snp, trans_snp]),
            "epi": expected_epi_from_probes([tech_probe]),
            "cells": {("P1", "rs_trans"): (0.6, 0.1)},
            "log_substrings": ["contains technical SNPs"],
            "summary_expected": True,
            "files_expected": [".technical_eQTL.txt"],
        },
    )

    empty_src = make_source(
        Path(input_dir) / "msb_rm_technical_sparse_empty_src",
        "sparse3",
        [tech_snp],
        [tech_probe],
        {("P1", "rs_tech"): (0.5, 0.1)},
    )
    add_positive(
        "pos_msb_rm_technical_sparse_empty_rows",
        [
            "--beqtl-summary",
            empty_src,
            "--make-besd",
            "--rm-technical",
            regions,
            "--p-technical",
            "1",
        ],
        {
            "type": SPARSE_FILE_TYPE_3,
            "esi": expected_esi_from_snps([tech_snp]),
            "epi": expected_epi_from_probes([tech_probe]),
            "cells": {},
            "log_substrings": ["contains technical SNPs"],
            "summary_expected": True,
            "files_expected": [".technical_eQTL.txt"],
        },
    )

    # make_sparse_besd negative paths.
    base_src = make_source(
        Path(input_dir) / "msb_base_src",
        "dense3",
        [base_snp],
        [base_probe],
        {("P1", "rs1"): (0.25, 0.05)},
    )
    base_arg = ["--beqtl-summary", base_src, "--make-besd"]
    # Duplicate --extract-snp entries produce duplicate _esi_include indices;
    # make_sparse_besd rejects them explicitly (line 2574).
    dup_list = write_file(
        Path(input_dir) / "msb_duplicate_extract_snp.txt",
        lines=["rs1", "rs1"],
    )
    add_negative(
        "neg_msb_duplicate_extract_snp",
        [
            "--beqtl-summary",
            base_src,
            "--make-besd",
            "--extract-snp",
            dup_list,
        ],
        ['Error: Duplicated SNP IDs found: "rs1".'],
    )
    add_negative(
        "neg_msb_tech_output_collision",
        [*base_arg, "--rm-technical", regions, "--p-technical", "1"],
        ["Error: Failed to open techeQTL file."],
        collision_suffix=".technical_eQTL.txt",
    )
    add_negative(
        "neg_msb_besd_output_collision",
        base_arg,
        ["ERROR: failed to open file", ".besd"],
        collision_suffix=".besd",
    )
    add_negative(
        "neg_msb_summary_collision",
        base_arg,
        ["Error: Failed to open log file."],
        collision_suffix=".summary",
    )
    add_negative(
        "neg_msb_qc_outlier_collision",
        [*base_arg, "--beqtl-qc", "0"],
        ["Error: Failed to open log file."],
        collision_suffix=".outlier",
    )
    add_negative(
        "neg_msb_qc_summary_collision",
        [*base_arg, "--beqtl-qc", "0"],
        ["Error: Failed to open log file."],
        collision_suffix=".qc.summary",
    )

    # Source .besd missing after writing output files (lines 2565-2566).
    missing_src_prefix = Path(input_dir) / "msb_missing_besd_src"
    write_esi_file(Path(f"{missing_src_prefix}.esi"), [base_snp])
    write_epi_file(Path(f"{missing_src_prefix}.epi"), [base_probe])
    add_negative(
        "neg_msb_source_besd_missing",
        ["--beqtl-summary", missing_src_prefix, "--make-besd"],
        ["ERROR: Couldn't open file", "msb_missing_besd_src.besd"],
    )

    # Sparse Type-3 source header inconsistency (lines 2598-2600, 2604-2606).
    for name, offset, expected in (
        (
            "neg_msb_sparse3_snp_header_mismatch",
            8,
            "ERROR: The SNPs in your .esi file are not in consistency",
        ),
        (
            "neg_msb_sparse3_probe_header_mismatch",
            12,
            "ERROR: The probes in your .epi file are not in consistency",
        ),
    ):
        src = make_source(
            Path(input_dir) / f"{name}_src",
            "sparse3",
            [base_snp],
            [base_probe],
            {("P1", "rs1"): (0.25, 0.05)},
        )
        data = bytearray(Path(f"{src}.besd").read_bytes())
        struct.pack_into("=i", data, offset, 99)
        Path(f"{src}.besd").write_bytes(data)
        add_negative(
            name,
            ["--beqtl-summary", src, "--make-besd"],
            [expected],
        )

    # Sparse Type-3F and Type-3 ruined file size checks (2613-2617, 2623-2624).
    for fmt_key, name, expected in (
        (
            "sparse3f",
            "neg_msb_sparse3f_ruined_size",
            "ERROR: wrong value number. File",
        ),
        (
            "sparse3",
            "neg_msb_sparse3_ruined_size",
            "ERROR: wrong value number. File",
        ),
    ):
        src = make_source(
            Path(input_dir) / f"{name}_src",
            fmt_key,
            [base_snp],
            [base_probe],
            {("P1", "rs1"): (0.25, 0.05)},
        )
        with open(f"{src}.besd", "ab") as handle:
            handle.write(b"\x00\x00\x00\x00")
        add_negative(
            name,
            ["--beqtl-summary", src, "--make-besd"],
            [expected],
        )

    # Dense Type-3 source header inconsistency (lines 2654-2656, 2660-2662).
    for name, offset, expected in (
        (
            "neg_msb_dense3_snp_header_mismatch",
            8,
            "ERROR: The SNPs in your .esi file are not in consistency",
        ),
        (
            "neg_msb_dense3_probe_header_mismatch",
            12,
            "ERROR: The probes in your .epi file are not in consistency",
        ),
    ):
        src = make_source(
            Path(input_dir) / f"{name}_src",
            "dense3",
            [base_snp],
            [base_probe],
            {("P1", "rs1"): (0.25, 0.05)},
        )
        data = bytearray(Path(f"{src}.besd").read_bytes())
        struct.pack_into("=i", data, offset, 99)
        Path(f"{src}.besd").write_bytes(data)
        add_negative(
            name,
            ["--beqtl-summary", src, "--make-besd"],
            [expected],
        )

    # Old sparse source rejected (lines 2673-2674).
    old_src = make_source(
        Path(input_dir) / "msb_old_sparse_src",
        "old_sparse",
        [base_snp],
        [base_probe],
        {("P1", "rs1"): (0.25, 0.05)},
    )
    add_negative(
        "neg_msb_old_sparse_rejected",
        ["--beqtl-summary", old_src, "--make-besd"],
        ["Your file is in the old sparse format."],
    )

    # Negative estimated sample size under QC in dense and sparse sources
    # (lines 2794-2795 and 2366-2367).
    bad_est_snp = make_snp(1, 1000, "rs_bad", "A", "G", 0.01)
    bad_est_probe = make_probe(1, 1000, "P1")
    for fmt_key, label, expected in (
        (
            "dense3",
            "dense",
            "ERROR: Negative estimated sample size found of SNP rs_bad.",
        ),
        (
            "sparse3",
            "sparse",
            "ERROR: Negative estimated sample size found of SNP rs_bad.",
        ),
    ):
        src = make_source(
            Path(input_dir) / f"msb_qc_bad_est_{label}_src",
            fmt_key,
            [bad_est_snp],
            [bad_est_probe],
            {("P1", "rs_bad"): (10.0, 0.1)},
        )
        add_negative(
            f"neg_msb_qc_bad_est_{label}",
            [
                "--beqtl-summary",
                src,
                "--make-besd",
                "--beqtl-qc",
                "0",
            ],
            [expected],
        )

    # ------------------------------------------------------------------
    # combineBesd (--besd-flist) paths
    # ------------------------------------------------------------------

    combine_snps = [
        make_snp(1, 100000, "rs1", "A", "G", 0.25),
        make_snp(1, 200000, "rs2", "C", "T", 0.35),
    ]
    probe_p1 = make_probe(1, 150000, "P1")
    probe_p2 = make_probe(1, 250000, "P2")
    probe_p3 = make_probe(1, 350000, "P3")

    # Dense+dense high-density combine -> dense output; sample size 300.
    src_a = make_source(
        Path(input_dir) / "combine_dd_a",
        "dense3",
        combine_snps,
        [probe_p1, probe_p2],
        {
            ("P1", "rs1"): (0.20, 0.05),
            ("P1", "rs2"): (0.25, 0.05),
            ("P2", "rs1"): (-0.10, 0.04),
            ("P2", "rs2"): (0.15, 0.06),
        },
        sample_size=300,
    )
    src_b = make_source(
        Path(input_dir) / "combine_dd_b",
        "dense3",
        combine_snps,
        [probe_p3],
        {
            ("P3", "rs1"): (0.30, 0.07),
            ("P3", "rs2"): (-0.20, 0.08),
        },
        sample_size=300,
    )
    list_path = write_list_file(
        Path(input_dir) / "combine_dd.list", [src_a, src_b]
    )
    add_positive(
        "pos_combine_dense_dense_high",
        ["--besd-flist", list_path, "--make-besd-dense"],
        {
            "type": DENSE_FILE_TYPE_3,
            "sample_size": 300,
            "esi": expected_esi_from_snps(combine_snps),
            "epi": expected_epi_from_probes([probe_p1, probe_p2, probe_p3]),
            "cells": {
                ("P1", "rs1"): (0.20, 0.05),
                ("P1", "rs2"): (0.25, 0.05),
                ("P2", "rs1"): (-0.10, 0.04),
                ("P2", "rs2"): (0.15, 0.06),
                ("P3", "rs1"): (0.30, 0.07),
                ("P3", "rs2"): (-0.20, 0.08),
            },
        },
    )

    # Dense+sparse high-density combine -> dense output.
    src_c = make_source(
        Path(input_dir) / "combine_ds_c",
        "sparse3",
        combine_snps,
        [probe_p3],
        {
            ("P3", "rs1"): (0.30, 0.07),
            ("P3", "rs2"): (-0.20, 0.08),
        },
        sample_size=300,
    )
    list_path = write_list_file(
        Path(input_dir) / "combine_ds.list", [src_a, src_c]
    )
    add_positive(
        "pos_combine_dense_sparse_high",
        ["--besd-flist", list_path, "--make-besd-dense"],
        {
            "type": DENSE_FILE_TYPE_3,
            "sample_size": 300,
            "esi": expected_esi_from_snps(combine_snps),
            "epi": expected_epi_from_probes([probe_p1, probe_p2, probe_p3]),
            "cells": {
                ("P1", "rs1"): (0.20, 0.05),
                ("P1", "rs2"): (0.25, 0.05),
                ("P2", "rs1"): (-0.10, 0.04),
                ("P2", "rs2"): (0.15, 0.06),
                ("P3", "rs1"): (0.30, 0.07),
                ("P3", "rs2"): (-0.20, 0.08),
            },
        },
    )

    # Sparse+sparse low-density with duplicate probe across cohort files and
    # missing cells; threshold switches --make-besd-dense to sparse output.
    many_snps = [
        make_snp(1, 100000 + 10000 * idx, f"rs{idx + 1}", "A", "G", 0.25)
        for idx in range(8)
    ]
    dup_probe = make_probe(1, 150000, "P_DUP")
    src_s1 = make_source(
        Path(input_dir) / "combine_ss_dup_a",
        "sparse3",
        many_snps,
        [dup_probe],
        {("P_DUP", "rs1"): (0.21, 0.05)},
    )
    src_s2 = make_source(
        Path(input_dir) / "combine_ss_dup_b",
        "sparse3",
        many_snps,
        [dup_probe],
        {("P_DUP", "rs2"): (0.31, 0.06)},
    )
    list_path = write_list_file(
        Path(input_dir) / "combine_ss_dup.list", [src_s1, src_s2]
    )
    add_positive(
        "pos_combine_sparse_sparse_dup_probe_low",
        ["--besd-flist", list_path, "--make-besd-dense"],
        {
            "type": SPARSE_FILE_TYPE_3,
            "esi": expected_esi_from_snps(many_snps),
            "epi": expected_epi_from_probes([dup_probe]),
            "cells": {
                ("P_DUP", "rs1"): (0.21, 0.05),
                ("P_DUP", "rs2"): (0.31, 0.06),
            },
        },
    )

    # Sparse+sparse low-density with --geno-uni -> genouni full sparse path.
    genouni_snps = [
        make_snp(1, 100000, "rs1", "A", "G", 0.25),
        make_snp(1, 200000, "rs2", "C", "T", 0.35),
        make_snp(1, 300000, "rs3", "G", "A", 0.45),
    ]
    src_g1 = make_source(
        Path(input_dir) / "combine_uni_a",
        "sparse3",
        genouni_snps,
        [probe_p1],
        {("P1", "rs1"): (0.20, 0.05)},
    )
    src_g2 = make_source(
        Path(input_dir) / "combine_uni_b",
        "sparse3",
        genouni_snps,
        [probe_p2, probe_p3],
        {
            ("P2", "rs2"): (0.30, 0.06),
            ("P3", "rs3"): (0.40, 0.07),
        },
    )
    list_path = write_list_file(
        Path(input_dir) / "combine_uni.list", [src_g1, src_g2]
    )
    add_positive(
        "pos_combine_sparse_sparse_genouni_low",
        ["--besd-flist", list_path, "--make-besd-dense", "--geno-uni"],
        {
            "type": SPARSE_FILE_TYPE_3,
            "esi": expected_esi_from_snps(genouni_snps),
            "epi": expected_epi_from_probes([probe_p1, probe_p2, probe_p3]),
            "cells": {
                ("P1", "rs1"): (0.20, 0.05),
                ("P2", "rs2"): (0.30, 0.06),
                ("P3", "rs3"): (0.40, 0.07),
            },
        },
    )

    # Allele flip in the second source changes the sign of beta.
    flip_snp_a = make_snp(1, 100000, "rs1", "A", "G", 0.25)
    flip_snp_b = make_snp(1, 100000, "rs1", "G", "A", 0.25)
    src_fa = make_source(
        Path(input_dir) / "combine_flip_a",
        "sparse3",
        [flip_snp_a],
        [probe_p1],
        {("P1", "rs1"): (0.20, 0.05)},
    )
    src_fb = make_source(
        Path(input_dir) / "combine_flip_b",
        "sparse3",
        [flip_snp_b],
        [probe_p2],
        {("P2", "rs1"): (0.30, 0.06)},
    )
    list_path = write_list_file(
        Path(input_dir) / "combine_flip.list", [src_fa, src_fb]
    )
    add_positive(
        "pos_combine_allele_flip",
        ["--besd-flist", list_path, "--make-besd-dense"],
        {
            "type": DENSE_FILE_TYPE_3,
            "esi": expected_esi_from_snps([flip_snp_a]),
            "epi": expected_epi_from_probes([probe_p1, probe_p2]),
            "cells": {
                ("P1", "rs1"): (0.20, 0.05),
                ("P2", "rs1"): (-0.30, 0.06),
            },
        },
    )

    # Old DENSE_FILE_TYPE_1 source combined with a dense source.
    src_old_dense = make_source(
        Path(input_dir) / "combine_dense1_src",
        "dense1",
        [flip_snp_a],
        [probe_p1],
        {("P1", "rs1"): (0.20, 0.05)},
    )
    src_dense_other = make_source(
        Path(input_dir) / "combine_dense1_other",
        "dense3",
        [flip_snp_a],
        [probe_p2],
        {("P2", "rs1"): (0.30, 0.06)},
    )
    list_path = write_list_file(
        Path(input_dir) / "combine_dense1.list",
        [src_old_dense, src_dense_other],
    )
    add_positive(
        "pos_combine_dense1_source",
        ["--besd-flist", list_path, "--make-besd-dense"],
        {
            "type": DENSE_FILE_TYPE_3,
            "esi": expected_esi_from_snps([flip_snp_a]),
            "epi": expected_epi_from_probes([probe_p1, probe_p2]),
            "cells": {
                ("P1", "rs1"): (0.20, 0.05),
                ("P2", "rs1"): (0.30, 0.06),
            },
        },
    )

    # Default selection combine writes sparse summary output.
    sel_snps = [make_snp(1, 100000, "rs1", "A", "G", 0.25)]
    sel_probe = make_probe(1, 150000, "P1")
    src_sel = make_source(
        Path(input_dir) / "combine_select_src",
        "sparse3",
        sel_snps,
        [sel_probe],
        {("P1", "rs1"): (0.25, 0.05)},
        sample_size=123,
    )
    list_path = write_list_file(
        Path(input_dir) / "combine_select.list", [src_sel]
    )
    add_positive(
        "pos_combine_selection_summary",
        ["--besd-flist", list_path],
        {
            "type": SPARSE_FILE_TYPE_3,
            "sample_size": 123,
            "esi": expected_esi_from_snps(sel_snps),
            "epi": expected_epi_from_probes([sel_probe]),
            "cells": {("P1", "rs1"): (0.25, 0.05)},
            "summary_expected": True,
        },
    )

    # Combine output collisions: .epi, .esi, .besd, .summary.
    base_list = write_list_file(
        Path(input_dir) / "combine_base.list", [src_sel]
    )
    add_negative(
        "neg_combine_epi_collision",
        ["--besd-flist", base_list],
        ["Error: can not open the EPI file"],
        collision_suffix=".epi",
    )
    add_negative(
        "neg_combine_esi_collision",
        ["--besd-flist", base_list],
        ["Error: can not open the ESI file"],
        collision_suffix=".esi",
    )
    add_negative(
        "neg_combine_besd_collision",
        ["--besd-flist", base_list, "--make-besd-dense"],
        ["ERROR: failed to open file", ".besd"],
        collision_suffix=".besd",
    )
    add_negative(
        "neg_combine_summary_collision",
        ["--besd-flist", base_list],
        ["Error: Failed to open log file."],
        collision_suffix=".summary",
    )

    # Combine old sparse format rejection.
    old_combine_src = make_source(
        Path(input_dir) / "combine_old_sparse_src",
        "old_sparse",
        [base_snp],
        [base_probe],
        {("P1", "rs1"): (0.25, 0.05)},
    )
    old_list = write_list_file(
        Path(input_dir) / "combine_old_sparse.list", [old_combine_src]
    )
    add_negative(
        "neg_combine_old_sparse_rejected",
        ["--besd-flist", old_list, "--make-besd-dense"],
        ["Your file is in the old sparse format."],
    )

    return positive_cases, negative_cases


# ---------------------------------------------------------------------------
# Execution
# ---------------------------------------------------------------------------


def run_positive_cases(binary, cases, out_root, log_root):
    artifacts = {}
    logs = {}
    for case in cases:
        prefix = Path(out_root) / case["name"]
        prefix.parent.mkdir(parents=True, exist_ok=True)
        log_path = Path(log_root) / f"{case['name']}.log"
        result = invoke(binary, [*case["args"], "--out", prefix], log_path)
        log_text = log_path.read_text(encoding="utf-8")
        if result.returncode != 0:
            if result.returncode < 0:
                raise AssertionError(
                    f"Positive case {case['name']} crashed with signal "
                    f"{-result.returncode}.\n{log_text[-2500:]}"
                )
            raise AssertionError(
                f"Positive case {case['name']} exited {result.returncode}.\n"
                f"{log_text[-2500:]}"
            )
        verify_output(prefix, case["expected"], log_text, case["name"])
        artifacts[case["name"]] = artifact_bytes(prefix)
        logs[case["name"]] = log_text
    for case in cases:
        target = case.get("byte_equal_to")
        if not target:
            continue
        if artifacts[case["name"]] != artifacts[target]:
            raise AssertionError(
                f"{case['name']}: artifacts are not byte-identical to {target}"
            )
    return artifacts, logs


def run_negative_cases(binary, cases, out_root, log_root):
    for case in cases:
        prefix = Path(out_root) / case["name"]
        prefix.parent.mkdir(parents=True, exist_ok=True)
        collision_suffix = case.get("collision_suffix")
        if collision_suffix:
            prepare_collision(prefix, collision_suffix)
        if case.get("setup"):
            case["setup"](prefix)
        log_path = Path(log_root) / f"{case['name']}.log"
        result = invoke(binary, [*case["args"], "--out", prefix], log_path)
        log_text = log_path.read_text(encoding="utf-8")
        if result.returncode == 0:
            raise AssertionError(
                f"Negative case {case['name']} exited 0 unexpectedly.\n"
                f"{log_text[-2500:]}"
            )
        if result.returncode < 0:
            raise AssertionError(
                f"Negative case {case['name']} crashed with signal "
                f"{-result.returncode}.\n{log_text[-2500:]}"
            )
        for expected in case["expected"]:
            if expected not in log_text:
                raise AssertionError(
                    f"Negative case {case['name']} missing diagnostic "
                    f"{expected!r}.\n{log_text[-3000:]}"
                )
    return len(cases)


def compare_reference(binary, positive_cases, work_dir):
    reference_dir = work_dir / "reference"
    if reference_dir.exists():
        shutil.rmtree(reference_dir)
    compatibility_cases = [
        case for case in positive_cases if case.get("reference_compatible", True)
    ]
    reference_artifacts, _ = run_positive_cases(
        binary,
        compatibility_cases,
        reference_dir / "out",
        reference_dir / "logs",
    )
    return reference_artifacts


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
        default=Path("/tmp/opencode/smr-import-transform-edge"),
        help="Working directory for fixtures, outputs, and logs",
    )
    parser.add_argument(
        "--reference",
        type=Path,
        default=os.environ.get("SMR_REFERENCE_BINARY") or None,
        help="Optional reference SMR binary for byte-for-byte artifact checks",
    )
    args = parser.parse_args()

    binary = args.smr.resolve()
    if not binary.is_file():
        raise AssertionError(f"SMR binary not found: {binary}")

    work_dir = args.work_dir.resolve()
    work_dir.mkdir(parents=True, exist_ok=True)
    input_dir = work_dir / "input"
    candidate_dir = work_dir / "candidate"
    for directory in (input_dir, candidate_dir, work_dir / "reference"):
        if directory.exists():
            shutil.rmtree(directory)
    input_dir.mkdir(parents=True, exist_ok=True)

    import_positive, import_negative = build_import_cases(input_dir)
    transform_positive, transform_negative = build_transform_cases(input_dir)
    positive_cases = import_positive + transform_positive

    candidate_artifacts, _ = run_positive_cases(
        binary,
        positive_cases,
        candidate_dir / "out",
        candidate_dir / "logs" / "positive",
    )
    negative_import_count = run_negative_cases(
        binary,
        import_negative,
        candidate_dir / "out_negative_import",
        candidate_dir / "logs" / "negative_import",
    )
    negative_transform_count = run_negative_cases(
        binary,
        transform_negative,
        candidate_dir / "out_negative_transform",
        candidate_dir / "logs" / "negative_transform",
    )

    reference_count = 0
    if args.reference:
        reference_binary = args.reference.resolve()
        if not reference_binary.is_file():
            raise AssertionError(f"Reference binary not found: {reference_binary}")
        reference_artifacts = compare_reference(
            reference_binary, positive_cases, work_dir
        )
        compatible_names = [
            case["name"]
            for case in positive_cases
            if case.get("reference_compatible", True)
        ]
        for name in compatible_names:
            candidate_bytes = candidate_artifacts[name]
            reference_bytes = reference_artifacts[name]
            if set(candidate_bytes) != set(reference_bytes):
                raise AssertionError(
                    f"{name}: artifact set differs from reference: "
                    f"{sorted(candidate_bytes)} vs {sorted(reference_bytes)}"
                )
            for suffix in sorted(candidate_bytes):
                if candidate_bytes[suffix] != reference_bytes[suffix]:
                    raise AssertionError(
                        f"{name}: {suffix} differs byte-for-byte from reference"
                    )
        reference_count = len(compatible_names)

    print(
        f"Import/transform edge regression passed: "
        f"{len(import_positive)} import positives, {len(transform_positive)} "
        f"transform positives, {negative_import_count} import negatives, "
        f"{negative_transform_count} transform negatives "
        f"({len(positive_cases) + negative_import_count + negative_transform_count} "
        "scenarios total)."
    )
    if reference_count:
        print(
            f"Reference byte comparison passed for {reference_count} positive cases."
        )
    else:
        print("Reference byte comparison skipped (no --reference given).")


if __name__ == "__main__":
    main()
