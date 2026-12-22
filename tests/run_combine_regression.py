#!/usr/bin/env python3
"""Independent regression tests for --besd-flist (combineBesd in src/data/besd/transform.cpp).

Covers:
* Multi-cohort combine of DENSE_FILE_TYPE_3, SPARSE_FILE_TYPE_3, SPARSE_FILE_TYPE_3F,
  DENSE_FILE_TYPE_1 and legacy 0x3f800000 sparse BESDs (where the combine readers
  support them).
* Both save_dense_flag states: --make-besd-dense (true) and default (false).
  For save_dense_flag=true both sides of the 0.4 density cut-off are exercised and
  asserted via the on-screen density diagnostic and exact output file type.
* --geno-uni present (true) and absent (false); --geno-uni has arity 0 in SMR.cpp,
  so trailing tokens such as `--geno-uni false` are verified to leave genouni=true.
* Duplicate probes across cohorts (merge in non-genouni paths, rejection in
  --geno-uni paths), allele flips, incompatible alleles, missing SNPs/probes,
  empty sparse columns, stored SE=-9 entries and sample-size consistency/conflict.

Every positive scenario checks exact ESI/EPI text and schema, exact .besd header,
file type and byte layout AND an independent cell-by-cell decode, and exact
.summary text (including presence/absence per path). With --reference (or
SMR_REFERENCE_BINARY), non-known-issue positive artifacts are compared
byte-for-byte against the reference binary. Known bugs are reproduced in a
separate capture_known_issues section without encoding buggy behavior as a pass
oracle.

Usage:
    python3 tests/run_combine_regression.py --smr build/Release/smr \
        --work-dir /tmp/combine-regression [--reference /path/to/ref/smr]
"""

import argparse
import json
import math
import os
import shutil
import struct
import sys
from pathlib import Path

SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from run_data_management_regression import (
    fresh_dir,
    snapshot_tree,
    write_dense_besd,
    write_sparse_besd,
)
from run_regression import (
    DENSE_FILE_TYPE_3,
    SPARSE_FILE_TYPE_3,
    run_command,
)

SPARSE_FILE_TYPE_3F = 0x40400000
DENSE_FILE_TYPE_1 = 0
LEGACY_SPARSE_FLOAT = 0x3F800000
OLD_SPARSE_TYPE = 0x40000000
RESERVED_UNITS = 16

DEFAULT_CIS_KB = 2000
DEFAULT_TRANS_KB = 1000
DEFAULT_TRANS_THRES = 5.0e-8
DEFAULT_REST_THRES = 1.0e-5


def f32(value):
    return struct.unpack("=f", struct.pack("=f", float(value)))[0]


def f32_div(a, b):
    return f32(f32(a) / f32(b))


def z_pvalue(beta, se):
    z = f32_div(beta, se)
    return math.erfc(abs(z) / math.sqrt(2.0))


def cpp_esi_float(value):
    # C++ stringstream << float uses default precision 6 (%g-like).
    return format(float(f32(value)), ".6g")


def cpp_dtos(value):
    # std::stringstream << std::scientific << double (default precision 6).
    return format(float(value), ".6e")


def snp(chrom, bp, name, a1="A", a2="G", freq=0.25, gd=None):
    return {
        "chr": chrom,
        "id": name,
        "gd": bp // 1000 if gd is None else gd,
        "bp": bp,
        "a1": a1,
        "a2": a2,
        "freq": freq,
    }


def probe(chrom, bp, name, gene=None, orien="+", gd=7):
    return {
        "chr": chrom,
        "id": name,
        "gd": gd,
        "bp": bp,
        "gene": gene or f"gene_{name}",
        "orien": orien,
    }


def normalize_snp_fields(row):
    # Mirrors read_esifile(): chromosome X/Y mapped to 23/24, alleles uppercased,
    # missing or 6-column frequency stored as -9 float.
    chrom = row["chr"]
    if chrom in ("X", "x"):
        chrom = 23
    elif chrom in ("Y", "y"):
        chrom = 24
    else:
        chrom = int(chrom)
    freq = row.get("freq", -9)
    if freq is None or str(freq).upper() == "NA" or abs(float(freq) + 9.0) <= 1e-6:
        freq_val = -9.0
    else:
        freq_val = f32(freq)
    return {
        "chr": chrom,
        "id": row["id"],
        "gd": int(row["gd"]),
        "bp": int(row["bp"]),
        "a1": str(row["a1"]).upper(),
        "a2": str(row["a2"]).upper(),
        "freq": freq_val,
    }


def normalize_probe_fields(row):
    chrom = row["chr"]
    if chrom in ("X", "x"):
        chrom = 23
    elif chrom in ("Y", "y"):
        chrom = 24
    else:
        chrom = int(chrom)
    return {
        "chr": chrom,
        "id": row["id"],
        "gd": int(row["gd"]),
        "bp": int(row["bp"]),
        "gene": row["gene"],
        "orien": str(row["orien"])[0],
    }


def cells_from_ids(snps, probes, by_id):
    pi_of = {p["id"]: i for i, p in enumerate(probes)}
    si_of = {s["id"]: i for i, s in enumerate(snps)}
    out = {}
    for (p_id, s_id), val in by_id.items():
        if p_id not in pi_of or s_id not in si_of:
            raise AssertionError(
                f"Fixture cell references absent row/column: {(p_id, s_id)}"
            )
        out[(pi_of[p_id], si_of[s_id])] = (float(val[0]), float(val[1]))
    return out


class Source:
    """In-memory BESD cohort fixture plus its on-disk triplet prefix."""

    def __init__(self, prefix, fmt, snps, probes, by_id, sample_size=-9):
        self.prefix = Path(prefix)
        self.fmt = fmt  # dense3, sparse3, sparse3f, dense1, legacy_s
        self.snps = list(snps)
        self.probes = list(probes)
        self.by_id = dict(by_id)
        self.cells = cells_from_ids(self.snps, self.probes, by_id)
        self.sample_size = sample_size

    def probe_local_index(self, probe_id):
        for idx, prb in enumerate(self.probes):
            if prb["id"] == probe_id:
                return idx
        raise KeyError(f"{probe_id} not in {self.prefix}")

    def dense_row(self, local_probe_index):
        out = []
        for si in range(len(self.snps)):
            out.append(self.cells.get((local_probe_index, si), (0.0, -9.0)))
        return out

    def sparse_items(self, local_probe_index):
        # Stored sparse row entries in on-disk order (all writers sort by SNP index).
        return [
            (
                si,
                self.cells[(local_probe_index, si)][0],
                self.cells[(local_probe_index, si)][1],
            )
            for si in range(len(self.snps))
            if (local_probe_index, si) in self.cells
        ]


def make_source(prefix, fmt, snps, probes, by_id, sample_size=-9):
    src = Source(prefix, fmt, snps, probes, by_id, sample_size)
    prefix = src.prefix
    if fmt == "dense3":
        write_dense_besd(prefix, snps, probes, src.cells, sample_size=sample_size)
    elif fmt == "sparse3":
        write_sparse_besd(prefix, snps, probes, src.cells, sample_size=sample_size)
    elif fmt == "sparse3f":
        write_sparse_besd_3f(prefix, snps, probes, src.cells)
    elif fmt == "dense1":
        write_dense_besd_1(prefix, snps, probes, src.cells)
    elif fmt == "legacy_s":
        write_legacy_sparse_float(prefix, snps, probes, src.cells)
    else:
        raise ValueError(f"Unknown source format {fmt}")
    return src


def write_esi_custom(prefix, snps, omit_freq_ids=()):
    lines = []
    for s in snps:
        base = "\t".join(str(s[k]) for k in ("chr", "id", "gd", "bp", "a1", "a2"))
        if s["id"] not in omit_freq_ids:
            freq = s.get("freq", -9)
            base += "\t" + (
                "NA" if freq is None or str(freq).upper() == "NA" else str(freq)
            )
        lines.append(base)
    Path(str(prefix) + ".esi").write_text(
        "".join(line + "\n" for line in lines), encoding="utf-8"
    )


def write_sparse_besd_3f(prefix, snps, probes, cells):
    """SPARSE_FILE_TYPE_3F: uint32 tag, uint64 valNum, 64-bit cols, 32-bit rids, floats."""
    prefix = Path(prefix)
    prefix.parent.mkdir(parents=True, exist_ok=True)
    write_lines_simple(Path(str(prefix) + ".esi"), [esi_text(s) for s in snps])
    write_lines_simple(Path(str(prefix) + ".epi"), [epi_text(p) for p in probes])
    columns = [0] * (2 * len(probes) + 1)
    row_ids = []
    values = []
    for pi in range(len(probes)):
        items = sorted((si, pair) for (p_idx, si), pair in cells.items() if p_idx == pi)
        count = len(items)
        start = columns[2 * pi]
        columns[2 * pi + 1] = start + count
        columns[2 * pi + 2] = start + 2 * count
        row_ids.extend(si for si, _ in items)
        row_ids.extend(si for si, _ in items)
        values.extend(pair[0] for _, pair in items)
        values.extend(pair[1] for _, pair in items)
    buffer = bytearray(struct.pack("=IQ", SPARSE_FILE_TYPE_3F, len(values)))
    buffer += struct.pack(f"={len(columns)}Q", *columns)
    buffer += struct.pack(f"={len(row_ids)}I", *row_ids)
    buffer += struct.pack(f"={len(values)}f", *values)
    Path(str(prefix) + ".besd").write_bytes(buffer)


def write_dense_besd_1(prefix, snps, probes, cells):
    """DENSE_FILE_TYPE_1: uint32 tag (0) only, then probe-major beta/SE float blocks."""
    prefix = Path(prefix)
    prefix.parent.mkdir(parents=True, exist_ok=True)
    write_lines_simple(Path(str(prefix) + ".esi"), [esi_text(s) for s in snps])
    write_lines_simple(Path(str(prefix) + ".epi"), [epi_text(p) for p in probes])
    values = []
    for pi in range(len(probes)):
        betas = []
        ses = []
        for si in range(len(snps)):
            beta, se = cells.get((pi, si), (0.0, -9.0))
            betas.append(beta)
            ses.append(se if (pi, si) in cells else -9.0)
        values.extend(betas)
        values.extend(ses)
    buffer = bytearray(struct.pack("=I", DENSE_FILE_TYPE_1))
    if values:
        buffer += struct.pack(f"={len(values)}f", *values)
    Path(str(prefix) + ".besd").write_bytes(buffer)


def write_legacy_sparse_float(prefix, snps, probes, cells):
    """Legacy 0x3f800000 sparse layout (float-typed cols and row indices, 32-bit header)."""
    prefix = Path(prefix)
    prefix.parent.mkdir(parents=True, exist_ok=True)
    write_lines_simple(Path(str(prefix) + ".esi"), [esi_text(s) for s in snps])
    write_lines_simple(Path(str(prefix) + ".epi"), [epi_text(p) for p in probes])
    columns = [0] * (2 * len(probes) + 1)
    row_ids = []
    values = []
    for pi in range(len(probes)):
        items = sorted((si, pair) for (p_idx, si), pair in cells.items() if p_idx == pi)
        count = len(items)
        start = columns[2 * pi]
        columns[2 * pi + 1] = start + count
        columns[2 * pi + 2] = start + 2 * count
        row_ids.extend(si for si, _ in items)
        row_ids.extend(si for si, _ in items)
        values.extend(pair[0] for _, pair in items)
        values.extend(pair[1] for _, pair in items)
    buffer = bytearray(struct.pack("=ff", 1.0, float(len(values))))
    buffer += struct.pack(f"={len(columns)}f", *[float(c) for c in columns])
    buffer += struct.pack(f"={len(row_ids)}f", *[float(r) for r in row_ids])
    buffer += struct.pack(f"={len(values)}f", *values)
    Path(str(prefix) + ".besd").write_bytes(buffer)


def write_lines_simple(path, lines):
    Path(path).write_text("".join(line + "\n" for line in lines), encoding="utf-8")


def esi_text(s):
    freq = s.get("freq", -9)
    freq_s = "NA" if freq is None or str(freq).upper() == "NA" else str(freq)
    return (
        "\t".join(str(s[k]) for k in ("chr", "id", "gd", "bp", "a1", "a2"))
        + "\t"
        + freq_s
    )


def epi_text(p):
    return "\t".join(str(p[k]) for k in ("chr", "id", "gd", "bp", "gene", "orien"))


def parse_esi_strict(path):
    raw = Path(path).read_bytes()
    if not raw:
        return raw, []
    rows = []
    for line in raw.decode("utf-8").splitlines():
        cols = line.split("\t")
        if len(cols) not in (6, 7):
            raise AssertionError(
                f"ESI schema violation (expected 6/7 tab columns): {line!r}"
            )
        chrom = (
            23
            if cols[0] in ("X", "x")
            else 24
            if cols[0] in ("Y", "y")
            else int(cols[0])
        )
        freq = float(cols[6]) if len(cols) == 7 and cols[6] != "NA" else -9.0
        rows.append(
            {
                "chr": chrom,
                "id": cols[1],
                "gd": int(cols[2]),
                "bp": int(cols[3]),
                "a1": cols[4],
                "a2": cols[5],
                "freq": freq,
                "freq_str": cols[6] if len(cols) == 7 else None,
            }
        )
    return raw, rows


def parse_epi_strict(path):
    raw = Path(path).read_bytes()
    if not raw:
        return raw, []
    rows = []
    for line in raw.decode("utf-8").splitlines():
        cols = line.split("\t")
        if len(cols) != 6:
            raise AssertionError(
                f"EPI schema violation (expected 6 tab columns): {line!r}"
            )
        rows.append(
            {
                "chr": int(cols[0]),
                "id": cols[1],
                "gd": int(cols[2]),
                "bp": int(cols[3]),
                "gene": cols[4],
                "orien": cols[5],
            }
        )
    return raw, rows


def decode_besd_strict(prefix):
    """Independently decode BESD header, columns and cells by SNP/probe ID."""
    prefix = Path(prefix)
    esi_raw, esi_rows = parse_esi_strict(str(prefix) + ".esi")
    epi_raw, epi_rows = parse_epi_strict(str(prefix) + ".epi")
    data = Path(str(prefix) + ".besd").read_bytes()
    if len(data) < 64:
        raise AssertionError(f"Truncated BESD header: {prefix}")
    header = struct.unpack("=16i", data[:64])
    ftype = header[0]
    if header[4:] != tuple([-9] * 12):
        raise AssertionError(
            f"Reserved header words modified in {prefix}: {header[4:]}"
        )
    n_snps, n_probes = header[2], header[3]
    if (n_snps, n_probes) != (len(esi_rows), len(epi_rows)):
        raise AssertionError(
            f"BESD/ESI/EPI count mismatch at {prefix}: header=({n_snps},{n_probes}) "
            f"esi={len(esi_rows)} epi={len(epi_rows)}"
        )

    result = {
        "type": ftype,
        "ss": header[1],
        "header": header,
        "esi_raw": esi_raw,
        "epi_raw": epi_raw,
        "esi_rows": esi_rows,
        "epi_rows": epi_rows,
        "besd_raw": data,
    }

    if ftype == DENSE_FILE_TYPE_3:
        expected_len = 64 + n_probes * n_snps * 8
        if len(data) != expected_len:
            raise AssertionError(
                f"Dense BESD byte size mismatch at {prefix}: {len(data)} != {expected_len}"
            )
        values = struct.unpack_from(f"={n_probes * n_snps * 2}f", data, 64)
        dense_rows = []
        cells = {}
        for pi in range(n_probes):
            start = pi * 2 * n_snps
            row = []
            for si in range(n_snps):
                beta, se = values[start + si], values[start + n_snps + si]
                row.append((beta, se))
                if abs(se + 9.0) >= 1e-6:
                    cells[(epi_rows[pi]["id"], esi_rows[si]["id"])] = (beta, se)
            dense_rows.append(row)
        result["dense_rows"] = dense_rows
        result["cells"] = cells
    elif ftype == SPARSE_FILE_TYPE_3:
        val_num = struct.unpack_from("=Q", data, 64)[0]
        n_cols = 2 * n_probes + 1
        cols = struct.unpack_from(f"={n_cols}Q", data, 72)
        row_off = 72 + n_cols * 8
        val_off = row_off + val_num * 4
        if val_off + val_num * 4 != len(data):
            raise AssertionError(f"Sparse BESD byte size mismatch at {prefix}")
        if (
            cols[0] != 0
            or (n_probes and cols[-1] != val_num)
            or (not n_probes and val_num != 0)
        ):
            raise AssertionError(
                f"Sparse cols endpoints inconsistent at {prefix}: {cols}"
            )
        row_ids = struct.unpack_from(f"={val_num}I", data, row_off)
        values = struct.unpack_from(f"={val_num}f", data, val_off)
        sparse_rows = []
        cells = {}
        for pi in range(n_probes):
            pos, se_pos, nxt = cols[2 * pi : 2 * pi + 3]
            num = se_pos - pos
            if nxt != pos + 2 * num or pos > se_pos:
                raise AssertionError(
                    f"Sparse cols non-monotonic at {prefix} probe {pi}: {cols}"
                )
            half_rids = row_ids[pos : pos + num]
            row_items = []
            for j in range(num):
                si = half_rids[j]
                beta, se = values[pos + j], values[se_pos + j]
                if si >= n_snps:
                    raise AssertionError(
                        f"Sparse rowid out of range at {prefix}: {si} >= {n_snps}"
                    )
                row_items.append((si, beta, se))
                cells[(epi_rows[pi]["id"], esi_rows[si]["id"])] = (beta, se)
            sparse_rows.append(row_items)
        result["val_num"] = val_num
        result["cols"] = cols
        result["cols_bytes"] = data[72:row_off]
        result["val_bytes"] = data[val_off : val_off + val_num * 4]
        result["first_half_rids"] = [
            [item[0] for item in sparse_rows[pi]] for pi in range(n_probes)
        ]
        result["sparse_rows"] = sparse_rows
        result["cells"] = cells
    else:
        raise AssertionError(f"Unexpected output BESD file type {ftype} at {prefix}")
    return result


def pack_dense_besd_bytes(ss, n_snps, dense_rows):
    header = [DENSE_FILE_TYPE_3, ss, n_snps, len(dense_rows)] + [-9] * 12
    out = bytearray(struct.pack("=16i", *header))
    for row in dense_rows:
        betas = [pair[0] for pair in row]
        ses = [pair[1] for pair in row]
        out += struct.pack(f"={2 * n_snps}f", *(betas + ses))
    return bytes(out)


def pack_sparse_besd_bytes(ss, n_snps, sparse_blocks):
    """sparse_blocks: list per output probe of (half_rids, betas, ses)."""
    n_probes = len(sparse_blocks)
    cols = [0] * (2 * n_probes + 1)
    row_ids = []
    values = []
    cur = 0
    for pi, (half_rids, betas, ses) in enumerate(sparse_blocks):
        num = len(betas)
        if len(half_rids) != num or len(ses) != num:
            raise AssertionError("Model sparse block length mismatch")
        cols[2 * pi] = cur
        cols[2 * pi + 1] = cur + num
        cols[2 * pi + 2] = cur + 2 * num
        cur += 2 * num
        row_ids.extend(half_rids)
        row_ids.extend(half_rids)
        values.extend(f32(b) for b in betas)
        values.extend(f32(s) for s in ses)
    header = [SPARSE_FILE_TYPE_3, ss, n_snps, n_probes] + [-9] * 12
    out = bytearray(struct.pack("=16i", *header))
    out += struct.pack("=Q", len(values))
    out += struct.pack(f"={len(cols)}Q", *cols)
    if row_ids:
        out += struct.pack(f"={len(row_ids)}I", *row_ids)
    if values:
        out += struct.pack(f"={len(values)}f", *values)
    return bytes(out)


# ---------------------------------------------------------------------------
# Independent combineBesd metadata, countNotNullNum and save_* models
# ---------------------------------------------------------------------------


def model_esi(sources, genouni):
    use_sources = sources[:1] if genouni else sources
    rs_map = {}
    rsbp_map = {}
    records = []
    counter = 0
    for src in use_sources:
        seen_in_file = {}
        for raw_s in src.snps:
            norm = normalize_snp_fields(raw_s)
            rs_id = norm["id"]
            if rs_id in seen_in_file:
                # read_esifile renames duplicate SNP IDs inside one .esi; positive fixtures avoid this.
                raise AssertionError(
                    f"Unexpected duplicate SNP {rs_id} inside {src.prefix}"
                )
            seen_in_file[rs_id] = True
            crsbp = f"{rs_id}:{norm['bp']}"
            rs_map.setdefault(rs_id, counter)
            rsbp_map.setdefault(crsbp, counter)
            if len(rs_map) != len(rsbp_map):
                raise ValueError(f"Inconsistent position for SNP {rs_id}")
            if counter < len(rs_map):
                counter = len(rs_map)
                records.append(norm)
    records.sort(key=lambda r: (r["chr"], r["bp"]))
    lines = []
    for r in records:
        freq_str = cpp_esi_float(r["freq"]) if abs(r["freq"] + 9.0) > 1e-6 else "NA"
        lines.append(
            f"{r['chr']}\t{r['id']}\t{r['gd']}\t{r['bp']}\t{r['a1']}\t{r['a2']}\t{freq_str}"
        )
    text = "".join(line + "\n" for line in lines)
    return records, text


def model_epi(sources):
    prb_map = {}
    prbbp_map = {}
    records = []
    counter = 0
    for src in sources:
        for raw_p in src.probes:
            norm = normalize_probe_fields(raw_p)
            pid = norm["id"]
            crsbp = f"{pid}:{norm['bp']}"
            prb_map.setdefault(pid, counter)
            prbbp_map.setdefault(crsbp, counter)
            if len(prb_map) != len(prbbp_map):
                raise ValueError(f"Inconsistent position for probe {pid}")
            if counter < len(prb_map):
                counter = len(prb_map)
                norm["sources"] = [src]
                records.append(norm)
            else:
                idx = prb_map[pid]
                records[idx]["sources"].append(src)
    records.sort(key=lambda r: (r["chr"], r["bp"]))
    lines = [
        f"{p['chr']}\t{p['id']}\t0\t{p['bp']}\t{p['gene']}\t{p['orien']}"
        for p in records
    ]
    text = "".join(line + "\n" for line in lines)
    return records, text


def model_count_not_null(sources, out_probe_count, out_snp_count):
    """Exact Python model of countNotNullNum in transform.cpp."""
    count = 0
    dense_fnum = 0
    sparse_fnum = 0
    for src in sources:
        data = Path(str(src.prefix) + ".besd").read_bytes()
        filetype = struct.unpack_from("=I", data, 0)[0]
        valnum = 0
        if filetype in (SPARSE_FILE_TYPE_3F, OLD_SPARSE_TYPE):
            valnum = struct.unpack_from("=Q", data, 4)[0]
            sparse_fnum += 1
        if filetype == SPARSE_FILE_TYPE_3:
            valnum = struct.unpack_from("=Q", data, 64)[0]
            sparse_fnum += 1
        if filetype == LEGACY_SPARSE_FLOAT:
            valnum = int(struct.unpack_from("=f", data, 4)[0])
            sparse_fnum += 1
        if filetype == DENSE_FILE_TYPE_1:
            dense_fnum += 1
            offset = 4
            while offset + 4 <= len(data):
                tmp = struct.unpack_from("=f", data, offset)[0]
                offset += 4
                if abs(tmp + 9.0) > 1e-6:
                    valnum += 1
        if filetype == DENSE_FILE_TYPE_3:
            header = struct.unpack_from("=16i", data, 0)
            esinum, epinum = header[2], header[3]
            if esinum == -9 or epinum == -9:
                raise ValueError("File is ruined")
            valnum = esinum * epinum
            dense_fnum += 1
        count += valnum >> 1
    denom = out_probe_count * out_snp_count
    sparsity = (count / denom) if denom else 0.0
    return count, sparsity, dense_fnum, sparse_fnum


def combine_mode(save_dense_flag, sparsity):
    if save_dense_flag:
        return "dbesd" if sparsity >= 0.4 else "sbesd"
    return "slct"


def shown_ss(src):
    # shown() reads header[1] only for type 3 and type 5 BESDs.
    if src.fmt in ("sparse3", "dense3"):
        return int(src.sample_size)
    return -9


def has_header_ss(src):
    # Direct readers check ten_ints[1] only for SPARSE_FILE_TYPE_3 and DENSE_FILE_TYPE_3.
    return src.fmt in ("sparse3", "dense3")


def check_ss_accumulator(ssck, tmp):
    if tmp != -9:
        if ssck == -9:
            return tmp
        if ssck != tmp:
            raise ValueError(
                "You are trying merge BESD files with different sample sizes."
            )
    return ssck


def source_alleles_flipped_item(src, si, beta, se, out_snp):
    s = normalize_snp_fields(src.snps[si])
    a1, a2 = s["a1"], s["a2"]
    if out_snp["a1"] == a1 and out_snp["a2"] == a2:
        return beta, se
    if out_snp["a1"] == a2 and out_snp["a2"] == a1:
        return f32(-1.0 * f32(beta)), se
    raise ValueError(
        f"Allele mismatch for {s['id']}: ({out_snp['a1']},{out_snp['a2']}) vs ({a1},{a2})"
    )


def model_dbesd_nonuni(esi_rows, probes_sorted, sources, addn):
    esi_map = {s["id"]: i for i, s in enumerate(esi_rows)}
    n = len(esi_rows)
    dense_rows = []
    ssck = -9
    ssck_after_first_probe = -9
    for j, prb in enumerate(probes_sorted):
        beta_buf = [-9.0] * n
        se_buf = [-9.0] * n
        for src in prb["sources"]:
            ssck = check_ss_accumulator(ssck, shown_ss(src))
            lp = src.probe_local_index(prb["id"])
            items = []  # (si_local, beta, se) respecting dbesd branch filters
            if src.fmt in ("dense3", "dense1"):
                row = src.dense_row(lp)
                for si in range(len(src.snps)):
                    beta, se = row[si]
                    if abs(se + 9.0) < 1e-6:
                        continue
                    items.append((si, beta, se))
            else:
                # Sparse branch reads every stored entry in read_besdfile output (no SE=-9 skip here).
                for si, beta, se in src.sparse_items(lp):
                    items.append((si, beta, se))
            for si, beta, se in items:
                rs_id = normalize_snp_fields(src.snps[si])["id"]
                if rs_id not in esi_map:
                    raise ValueError(f"SNP {rs_id} not in output SNP set")
                out_idx = esi_map[rs_id]
                b_out, se_out = source_alleles_flipped_item(
                    src, si, beta, se, esi_rows[out_idx]
                )
                beta_buf[out_idx] = b_out
                se_buf[out_idx] = se_out
        dense_rows.append([(f32(beta_buf[k]), f32(se_buf[k])) for k in range(n)])
        if j == 0:
            ssck_after_first_probe = ssck
    ss_out = (
        addn
        if addn != -9
        else (ssck_after_first_probe if ssck_after_first_probe != -9 else -9)
    )
    return ss_out, dense_rows


def model_dbesd_uni(esi_rows, probes_sorted, sources, addn):
    n = len(esi_rows)
    ssck = -9
    for src in sources:
        if has_header_ss(src):
            ssck = check_ss_accumulator(ssck, int(src.sample_size))
    probe_values = {}
    for prb in probes_sorted:
        if len(prb["sources"]) > 1:
            raise ValueError("Duplicate probe in --geno-uni dense merge")
        src = prb["sources"][0]
        lp = src.probe_local_index(prb["id"])
        if len(src.snps) != n:
            raise ValueError("ESI SNP count mismatch under --geno-uni")
        row = [(-9.0, -9.0)] * n
        if src.fmt in ("sparse3", "sparse3f"):
            for si, beta, se in src.sparse_items(lp):
                row[si] = (f32(beta), f32(se))
        elif src.fmt in ("dense3", "dense1"):
            row = [(f32(b), f32(se)) for b, se in src.dense_row(lp)]
        else:
            raise ValueError(f"Unsupported old sparse format in {src.prefix}")
        probe_values[prb["id"]] = row
    dense_rows = [probe_values[prb["id"]] for prb in probes_sorted]
    ss_out = addn if addn != -9 else ssck
    return ss_out, dense_rows


def model_sbesd_nonuni(esi_rows, probes_sorted, sources, addn):
    esi_map = {s["id"]: i for i, s in enumerate(esi_rows)}
    epi_map = {p["id"]: i for i, p in enumerate(probes_sorted)}
    # Per output probe state: (rowids, betas, ses) with vnum = len(rowids).
    state = [([], [], []) for _ in probes_sorted]
    ssck = -9
    for src in sources:
        if has_header_ss(src):
            ssck = check_ss_accumulator(ssck, int(src.sample_size))
        for lp, praw in enumerate(src.probes):
            cur_prb = normalize_probe_fields(praw)["id"]
            prbindx = epi_map[cur_prb]
            mapped = []
            if src.fmt in ("sparse3", "sparse3f"):
                items = src.sparse_items(lp)
                for si, beta, se in items:
                    out_idx = esi_map[normalize_snp_fields(src.snps[si])["id"]]
                    b_out, se_out = source_alleles_flipped_item(
                        src, si, beta, se, esi_rows[out_idx]
                    )
                    mapped.append((out_idx, b_out, se_out))
            elif src.fmt in ("dense3", "dense1"):
                row = src.dense_row(lp)
                for si in range(len(src.snps)):
                    beta, se = row[si]
                    # C++ uses tmpbetase[snpNum + k] + 9 > 1e-6 (not fabs) in sbesd_nonuni.
                    if se + 9.0 > 1e-6:
                        out_idx = esi_map[normalize_snp_fields(src.snps[si])["id"]]
                        b_out, se_out = source_alleles_flipped_item(
                            src, si, beta, se, esi_rows[out_idx]
                        )
                        mapped.append((out_idx, b_out, se_out))
            else:
                raise ValueError("Old sparse format rejected in sbesd_nonuni")
            if not mapped:
                continue  # "Probe has no values" branch
            rowids, betas, ses = state[prbindx]
            if len(rowids) == 0:
                new_rowids = [m[0] for m in mapped]
                new_betas = [m[1] for m in mapped]
                new_ses = [m[2] for m in mapped]
            else:
                existing = set(rowids)
                keep = []
                for m in mapped:
                    if abs(m[2] + 9.0) > 1e-6 and m[0] not in existing:
                        keep.append(m)
                        existing.add(m[0])
                    # else NA warning and skip
                new_rowids = rowids + [m[0] for m in keep]
                new_betas = betas + [m[1] for m in keep]
                new_ses = ses + [m[2] for m in keep]
            state[prbindx] = (new_rowids, new_betas, new_ses)
    blocks = [(r, b, s) for r, b, s in state]
    ss_out = addn if addn != -9 else ssck
    return ss_out, blocks


def model_sbesd_uni(esi_rows, probes_sorted, sources, addn):
    epi_map = {p["id"]: i for i, p in enumerate(probes_sorted)}
    n = len(esi_rows)
    if len(sources[0].snps) != n:
        raise ValueError("ESI SNP count mismatch under --geno-uni")
    # Map output probe index -> block (initialized empty as probeinfo[].vnum = 0).
    blocks_by_idx = {i: ([], [], []) for i in range(len(probes_sorted))}
    ssck = -9
    for src in sources:
        if has_header_ss(src):
            ssck = check_ss_accumulator(ssck, int(src.sample_size))
        for lp, praw in enumerate(src.probes):
            cur_prb = normalize_probe_fields(praw)["id"]
            prbindx = epi_map[cur_prb]
            if len(probes_sorted[prbindx]["sources"]) > 1:
                raise ValueError("Duplicate probe in --geno-uni sparse full merge")
            if src.fmt in ("sparse3", "sparse3f"):
                items = src.sparse_items(lp)
                if items:
                    half_rids = [si for si, _, _ in items]
                    betas = [f32(b) for _, b, _ in items]
                    ses = [f32(s) for _, _, s in items]
                    blocks_by_idx[prbindx] = (half_rids, betas, ses)
            elif src.fmt in ("dense3", "dense1"):
                row = src.dense_row(lp)
                idxs = [
                    si for si in range(len(src.snps)) if abs(row[si][1] + 9.0) > 1e-6
                ]
                half_rids = list(idxs)
                betas = [f32(row[si][0]) for si in idxs]
                ses = [f32(row[si][1]) for si in idxs]
                blocks_by_idx[prbindx] = (half_rids, betas, ses)
            else:
                raise ValueError("Old sparse format rejected in sbesd_uni")
    blocks = [blocks_by_idx[i] for i in range(len(probes_sorted))]
    ss_out = addn if addn != -9 else ssck
    return ss_out, blocks


def select_sparse_per_prb_model(
    snpinfo, probid, probchr, probbp, cis_itvl, trans_itvl, trans_thres, rest_thres
):
    """Line-by-line port of import.cpp slct_sparse_per_prb (extract_cis_only=false, techHit=false)."""
    rsa_keys = set()
    slct_idx = []
    cis_idx = []
    tran_chr = []
    lower_bp = []
    upper_bp = []
    nsnp = []
    other_idx = {}

    cis_upper = probbp + cis_itvl
    cis_lower = max(0, probbp - cis_itvl)
    n = len(snpinfo)
    l = 0
    while l < n:
        s = snpinfo[l]
        if abs(s["se"] + 9.0) > 1e-6:
            pxz = z_pvalue(s["beta"], s["se"])
            if s["snpchr"] == probchr and s["bp"] <= cis_upper and s["bp"] >= cis_lower:
                if s["snprs"] not in rsa_keys:
                    rsa_keys.add(s["snprs"])
                    slct_idx.append(l)
                    cis_idx.append(l)
            elif pxz <= trans_thres:
                trans_num = 0
                cur_chr = s["snpchr"]
                if s["snprs"] not in rsa_keys:
                    rsa_keys.add(s["snprs"])
                    slct_idx.append(l)
                    trans_num += 1
                transbp = s["bp"]
                trans_lower = max(0, transbp - trans_itvl)
                trans_upper = transbp + trans_itvl
                merged = False

                startptr = l - 1
                while (
                    startptr >= 0
                    and cur_chr == snpinfo[startptr]["snpchr"]
                    and transbp - snpinfo[startptr]["bp"] <= trans_itvl
                ):
                    sp = snpinfo[startptr]
                    if abs(sp["se"] + 9.0) > 1e-6:
                        trans_lower = sp["bp"]
                        if (
                            len(upper_bp) > 0
                            and trans_lower <= upper_bp[-1]
                            and tran_chr[-1] == sp["snpchr"]
                        ):
                            merged = True
                            trans_num = trans_num + nsnp[-1]
                            break
                        if (
                            sp["snpchr"] == probchr
                            and trans_lower <= cis_upper
                            and trans_lower >= cis_lower
                        ):
                            break
                        if sp["snprs"] in other_idx:
                            del other_idx[sp["snprs"]]
                            trans_num += 1
                        else:
                            if sp["snprs"] not in rsa_keys:
                                rsa_keys.add(sp["snprs"])
                                slct_idx.append(startptr)
                                trans_num += 1
                    startptr -= 1

                startptr = l + 1
                while (
                    startptr < n
                    and cur_chr == snpinfo[startptr]["snpchr"]
                    and snpinfo[startptr]["bp"] - transbp <= trans_itvl
                ):
                    sp = snpinfo[startptr]
                    if abs(sp["se"] + 9.0) > 1e-6:
                        trans_upper = sp["bp"]
                        if (
                            sp["snpchr"] == probchr
                            and trans_upper >= cis_lower
                            and trans_upper <= cis_upper
                        ):
                            break
                        else:
                            if sp["snprs"] not in rsa_keys:
                                rsa_keys.add(sp["snprs"])
                                slct_idx.append(startptr)
                                trans_num += 1
                                pxz_tmp = z_pvalue(sp["beta"], sp["se"])
                                if pxz_tmp < trans_thres:
                                    transbp = sp["bp"]
                                    l = startptr
                    startptr += 1

                if merged:
                    upper_bp[-1] = trans_upper
                    nsnp[-1] = trans_num
                else:
                    tran_chr.append(cur_chr)
                    upper_bp.append(trans_upper)
                    lower_bp.append(trans_lower)
                    nsnp.append(trans_num)
            elif pxz < rest_thres and s["snprs"] not in rsa_keys:
                rsa_keys.add(s["snprs"])
                slct_idx.append(l)
                other_idx[s["snprs"]] = l
        l += 1

    transsnpnum = sum(nsnp)
    if len(slct_idx) - len(cis_idx) - transsnpnum - len(other_idx) != 0:
        raise AssertionError(
            "Model slct_sparse_per_prb internal selection count mismatch"
        )

    log_line = f"{{{probid},{probchr},{probbp}}}\t"
    if cis_idx:
        log_line += f"[{probchr},{snpinfo[cis_idx[0]]['bp']},{snpinfo[cis_idx[-1]]['bp']},{len(cis_idx)}]\t"
    else:
        log_line += "[]\t"
    if nsnp:
        for h in range(len(nsnp)):
            log_line += f"<{tran_chr[h]},{lower_bp[h]},{upper_bp[h]},{nsnp[h]}>\t"
    else:
        log_line += "<>\t"
    log_line += f"({len(other_idx)})\n" if other_idx else "()\n"
    return slct_idx, log_line


def summary_header_text(cis_kb, trans_kb, trans_thres, rest_thres, genouni):
    text = (
        f"cis-window:\t{cis_kb}Kb\n"
        f"trans-window:\t{trans_kb}Kb\n"
        f"p-value threshold of trans:\t{cpp_dtos(f32(trans_thres))}\n"
        f"p-value threshold of others:\t{cpp_dtos(f32(rest_thres))}\n"
    )
    if genouni:
        text += (
            "\ncis region is indicated by [Chr, Start bp, End bp, nsnp];"
            "\ntrans region is indicated by <Chr, Start bp, End bp, nsnp>;"
            "\nthe number of other SNPs selected is indicated by (NumSNPs beyond cis and trans).\n"
        )
    else:
        # Non-genouni overload uses a backslash-newline inside the string literal:
        # "indicated " followed by 12 source-indent spaces and "by" (13 spaces total).
        text += (
            "\ncis region is indicated by [Chr, Start bp, End bp, nsnp];"
            "\ntrans region is indicated "
            + " "
            * 12
            + "by <Chr, Start bp, End bp, nsnp>;"
            "\nthe number of other SNPs selected is indicated by (NumSNPs beyond cis and trans).\n"
        )
    text += (
        "\n{ProbeID, ProbeChr, ProbeBP}\t[Chr,cis_startBP,cis_endBP,NumSNPs]\t"
        "<Chr,trans_startBP,trans_endBP,NumSNPs>\t(NumSNPs)\n"
    )
    return text


def model_slct_nonuni(
    esi_rows, probes_sorted, sources, addn, cis_kb, trans_kb, trans_thres, rest_thres
):
    esi_map = {s["id"]: i for i, s in enumerate(esi_rows)}
    header_text = summary_header_text(cis_kb, trans_kb, trans_thres, rest_thres, False)
    log_lines = []
    ssck = -9
    blocks = []
    cis_bp = cis_kb * 1000
    trans_bp = trans_kb * 1000

    for prb in probes_sorted:
        prbname = prb["id"]
        snp_entries = []
        snp_map_keys = set()
        for src in prb["sources"]:
            ssck = check_ss_accumulator(ssck, shown_ss(src))
            lp = src.probe_local_index(prbname)
            if src.fmt in ("dense3", "dense1"):
                row = src.dense_row(lp)
                raw_items = []
                for jj in range(len(src.snps)):
                    beta, se = row[jj]
                    s_norm = normalize_snp_fields(src.snps[jj])
                    raw_items.append((jj, s_norm["id"], s_norm, beta, se))
            elif src.fmt in ("sparse3", "sparse3f", "legacy_s"):
                raw_items = []
                for jj, (si, beta, se) in enumerate(src.sparse_items(lp)):
                    s_norm = normalize_snp_fields(src.snps[si])
                    key_name = normalize_snp_fields(src.snps[jj])[
                        "id"
                    ]  # C++ uses _esi_rs[jj] key
                    raw_items.append((si, key_name, s_norm, beta, se))
            else:
                raise ValueError("Unsupported format in slct_nonuni")

            for _rowid, key_name, s_norm, beta, se in raw_items:
                if abs(se + 9.0) < 1e-6:
                    continue
                if key_name not in snp_map_keys:
                    snp_map_keys.add(key_name)
                    snp_entries.append(
                        {
                            "beta": f32(beta),
                            "se": f32(se),
                            "snprs": s_norm["id"],
                            "a1": s_norm["a1"],
                            "a2": s_norm["a2"],
                            "snpchr": s_norm["chr"],
                            "bp": s_norm["bp"],
                        }
                    )

        if snp_entries:
            snp_entries.sort(key=lambda r: (r["snpchr"], r["bp"]))
            slct_idx, log_line = select_sparse_per_prb_model(
                snp_entries,
                prbname,
                prb["chr"],
                prb["bp"],
                cis_bp,
                trans_bp,
                trans_thres,
                rest_thres,
            )
            log_lines.append(log_line)
            slct_idx = sorted(slct_idx)
            half_rids = []
            betas = []
            ses = []
            for idx in slct_idx:
                entry = snp_entries[idx]
                out_idx = esi_map[entry["snprs"]]
                out_snp = esi_rows[out_idx]
                if out_snp["a1"] == entry["a1"] and out_snp["a2"] == entry["a2"]:
                    b_val = entry["beta"]
                elif out_snp["a1"] == entry["a2"] and out_snp["a2"] == entry["a1"]:
                    b_val = f32(-1.0 * entry["beta"])
                else:
                    raise ValueError("Inconsistent allele pairs in slct_nonuni")
                half_rids.append(out_idx)
                betas.append(f32(b_val))
                ses.append(f32(entry["se"]))
            blocks.append((half_rids, betas, ses))
        else:
            # C++ still writes the log line via slct_sparse_per_prb only inside snpinfo.size() > 0!
            blocks.append(([], [], []))

    ss_out = addn if addn != -9 else ssck
    summary_text = header_text + "".join(log_lines)
    return ss_out, blocks, summary_text


def model_slct_uni(
    esi_rows, probes_sorted, sources, addn, cis_kb, trans_kb, trans_thres, rest_thres
):
    epi_map = {p["id"]: i for i, p in enumerate(probes_sorted)}
    header_text = summary_header_text(cis_kb, trans_kb, trans_thres, rest_thres, True)
    log_by_out_idx = {}
    blocks_by_idx = {i: ([], [], []) for i in range(len(probes_sorted))}
    ssck = -9
    cis_bp = cis_kb * 1000
    trans_bp = trans_kb * 1000
    last_src_snp_num = len(esi_rows)

    for src in sources:
        if has_header_ss(src):
            ssck = check_ss_accumulator(ssck, int(src.sample_size))
        last_src_snp_num = len(src.snps)
        for j, praw in enumerate(src.probes):
            cur_prb = normalize_probe_fields(praw)["id"]
            prbindx = epi_map[cur_prb]
            if len(probes_sorted[prbindx]["sources"]) > 1:
                raise ValueError("Duplicate probe in --geno-uni selective merge")
            snp_entries = []
            rowidx = []
            if src.fmt in ("sparse3", "sparse3f"):
                for si, beta, se in src.sparse_items(j):
                    if abs(se + 9.0) < 1e-6:
                        continue
                    s_norm = normalize_snp_fields(src.snps[si])
                    snp_entries.append(
                        {
                            "beta": f32(beta),
                            "se": f32(se),
                            "snprs": s_norm["id"],
                            "snpchr": s_norm["chr"],
                            "bp": s_norm["bp"],
                        }
                    )
                    rowidx.append(si)
            elif src.fmt in ("dense3", "dense1"):
                row = src.dense_row(j)
                for si in range(len(src.snps)):
                    beta, se = row[si]
                    if abs(se + 9.0) < 1e-6:
                        continue
                    s_norm = normalize_snp_fields(src.snps[si])
                    snp_entries.append(
                        {
                            "beta": f32(beta),
                            "se": f32(se),
                            "snprs": s_norm["id"],
                            "snpchr": s_norm["chr"],
                            "bp": s_norm["bp"],
                        }
                    )
                    rowidx.append(si)
            else:
                raise ValueError("Old sparse format rejected in slct_uni")

            if snp_entries:
                snp_entries.sort(key=lambda r: (r["snpchr"], r["bp"]))
                slct_idx, log_line = select_sparse_per_prb_model(
                    snp_entries,
                    cur_prb,
                    normalize_probe_fields(praw)["chr"],
                    normalize_probe_fields(praw)["bp"],
                    cis_bp,
                    trans_bp,
                    trans_thres,
                    rest_thres,
                )
                log_by_out_idx[prbindx] = log_line
                slct_idx = sorted(slct_idx)
                half_rids = [rowidx[k] for k in slct_idx]
                betas = [snp_entries[k]["beta"] for k in slct_idx]
                ses = [snp_entries[k]["se"] for k in slct_idx]
                blocks_by_idx[prbindx] = (half_rids, betas, ses)

    # Log lines written during source-file/probe iteration order.
    ordered_log = []
    for src in sources:
        for praw in src.probes:
            pid = normalize_probe_fields(praw)["id"]
            prbindx = epi_map[pid]
            if prbindx in log_by_out_idx:
                ordered_log.append(log_by_out_idx[prbindx])
    # Probes with snpinfo empty never write a log line in the genouni overload (unlike non-genouni)!
    blocks = [blocks_by_idx[i] for i in range(len(probes_sorted))]
    ss_out = addn if addn != -9 else ssck
    # Verify header snp field expectation matches last source snp count (C++ line 2118).
    if last_src_snp_num != len(esi_rows):
        raise AssertionError(
            "Model slct_uni requires equal SNP count across genouni sources"
        )
    summary_text = header_text + "".join(ordered_log)
    return ss_out, blocks, summary_text


# ---------------------------------------------------------------------------
# Scenario execution and strict artifact verification
# ---------------------------------------------------------------------------


def run_in_dir(binary, arguments, log_path, cwd, expected_returncode=0):
    log_path = Path(log_path).resolve()
    log_path.parent.mkdir(parents=True, exist_ok=True)
    # Optional child-only LD_PRELOAD (e.g. libasan.so.8 on hosts with /etc/ld.so.preload)
    # so Python itself is neither instrumented nor checked by LeakSanitizer.
    child_preload = os.environ.get("SMR_TEST_LD_PRELOAD")
    old_preload = os.environ.get("LD_PRELOAD")
    previous = Path.cwd()
    try:
        os.chdir(cwd)
        if child_preload is not None:
            os.environ["LD_PRELOAD"] = child_preload
        return run_command(
            [Path(binary).resolve(), *arguments],
            log_path,
            timeout=180,
            expected_returncode=expected_returncode,
        )
    finally:
        if child_preload is not None:
            if old_preload is None:
                os.environ.pop("LD_PRELOAD", None)
            else:
                os.environ["LD_PRELOAD"] = old_preload
        os.chdir(previous)


def build_list_file(path, sources, quirky=False):
    lines = [str(src.prefix) for src in sources]
    if quirky and sources:
        lines = [
            lines[0],
            "",  # truly empty line skipped silently by buf[0] check
            "   ",  # whitespace-only row -> col_num == 0 branch
            f"{sources[0].prefix} extra_column",  # col_num > 1 branch
            lines[0],  # duplicate summary file name -> skipped
            *lines[1:],
        ]
    write_lines_simple(path, lines)


def compute_expected(spec, sources, addn):
    esi_rows, esi_text_expected = model_esi(sources, spec["genouni"])
    probes_sorted, epi_text_expected = model_epi(sources)
    count_val, sparsity, dense_fnum, sparse_fnum = model_count_not_null(
        sources, len(probes_sorted), len(esi_rows)
    )
    mode = combine_mode(spec["save_dense"], sparsity)
    options = spec["options"]
    if mode == "dbesd":
        if spec["genouni"]:
            ss_out, dense_rows = model_dbesd_uni(esi_rows, probes_sorted, sources, addn)
        else:
            ss_out, dense_rows = model_dbesd_nonuni(
                esi_rows, probes_sorted, sources, addn
            )
        besd_bytes = pack_dense_besd_bytes(ss_out, len(esi_rows), dense_rows)
        blocks = None
        expected_type = DENSE_FILE_TYPE_3
        summary_expected = None
    elif mode == "sbesd":
        if spec["genouni"]:
            ss_out, blocks = model_sbesd_uni(esi_rows, probes_sorted, sources, addn)
        else:
            ss_out, blocks = model_sbesd_nonuni(esi_rows, probes_sorted, sources, addn)
        besd_bytes = pack_sparse_besd_bytes(ss_out, len(esi_rows), blocks)
        dense_rows = None
        expected_type = SPARSE_FILE_TYPE_3
        summary_expected = None
    else:
        if spec["genouni"]:
            ss_out, blocks, summary_expected = model_slct_uni(
                esi_rows,
                probes_sorted,
                sources,
                addn,
                options["cis_kb"],
                options["trans_kb"],
                options["trans_thres"],
                options["rest_thres"],
            )
        else:
            ss_out, blocks, summary_expected = model_slct_nonuni(
                esi_rows,
                probes_sorted,
                sources,
                addn,
                options["cis_kb"],
                options["trans_kb"],
                options["trans_thres"],
                options["rest_thres"],
            )
        besd_bytes = pack_sparse_besd_bytes(ss_out, len(esi_rows), blocks)
        dense_rows = None
        expected_type = SPARSE_FILE_TYPE_3

    expected_cells = {}
    if dense_rows is not None:
        for pi, row in enumerate(dense_rows):
            for si, (beta, se) in enumerate(row):
                if abs(se + 9.0) >= 1e-6:
                    expected_cells[(probes_sorted[pi]["id"], esi_rows[si]["id"])] = (
                        beta,
                        se,
                    )
    else:
        for pi, (half_rids, betas, ses) in enumerate(blocks):
            for rid, beta, se in zip(half_rids, betas, ses):
                expected_cells[(probes_sorted[pi]["id"], esi_rows[rid]["id"])] = (
                    f32(beta),
                    f32(se),
                )

    return {
        "esi_rows": esi_rows,
        "esi_text": esi_text_expected,
        "probes": probes_sorted,
        "epi_text": epi_text_expected,
        "ss": ss_out,
        "type": expected_type,
        "besd_bytes": besd_bytes,
        "cells": expected_cells,
        "blocks": blocks,
        "summary": summary_expected,
        "mode": mode,
        "sparsity": sparsity,
        "count_val": count_val,
        "dense_fnum": dense_fnum,
        "sparse_fnum": sparse_fnum,
    }


def scenario_options(spec):
    opts = {
        "cis_kb": DEFAULT_CIS_KB,
        "trans_kb": DEFAULT_TRANS_KB,
        "trans_thres": DEFAULT_TRANS_THRES,
        "rest_thres": DEFAULT_REST_THRES,
    }
    opts.update(spec.get("options", {}))
    return opts


def run_positive_scenario(binary, spec, run_root):
    case_dir = Path(run_root) / spec["name"]
    if case_dir.exists():
        shutil.rmtree(case_dir)
    case_dir.mkdir(parents=True)
    list_path = case_dir / "besd.list"
    # Sources are already deduplicated in spec["sources"] in list-first-occurrence order.
    sources = spec["sources"]
    build_list_file(list_path, sources, quirky=spec.get("list_quirky", False))
    out_prefix = case_dir / "out"
    options = scenario_options(spec)
    spec_with_options = dict(spec)
    spec_with_options["options"] = options

    expected = compute_expected(spec_with_options, sources, spec.get("addn", -9))
    spec["options"] = options  # persist normalized options for must_equal comparisons

    args = ["--besd-flist", str(list_path), "--out", str(out_prefix)]
    if spec["save_dense"]:
        args.append("--make-besd-dense")
    if spec["genouni"]:
        args.append("--geno-uni")
    if spec.get("addn", -9) != -9:
        args.extend(["--add-n", str(spec["addn"])])
    if spec.get("pass_windows", True):
        args.extend(
            [
                "--cis-wind",
                str(options["cis_kb"]),
                "--trans-wind",
                str(options["trans_kb"]),
                "--peqtl-trans",
                str(options["trans_thres"]),
                "--peqtl-other",
                str(options["rest_thres"]),
            ]
        )
    args.extend(spec.get("extra_args", []))

    result = run_in_dir(
        binary, args, case_dir / "run.log", case_dir, expected_returncode=0
    )
    stdout = result.stdout + result.stderr

    expected_names = {"out.besd", "out.esi", "out.epi"}
    if expected["summary"] is not None:
        expected_names.add("out.summary")
    actual_names = {p.name for p in case_dir.iterdir() if p.is_file()} - {
        "besd.list",
        "run.log",
    }
    if actual_names != expected_names:
        raise AssertionError(
            f"{spec['name']}: output file set mismatch {actual_names} != {expected_names}"
        )

    esi_raw, esi_rows_parsed = parse_esi_strict(out_prefix.with_suffix(".esi"))
    epi_raw, epi_rows_parsed = parse_epi_strict(out_prefix.with_suffix(".epi"))
    if esi_raw != expected["esi_text"].encode("utf-8"):
        raise AssertionError(
            f"{spec['name']}: .esi text mismatch\nactual={esi_raw!r}\nexpect={expected['esi_text']!r}"
        )
    if epi_raw != expected["epi_text"].encode("utf-8"):
        raise AssertionError(
            f"{spec['name']}: .epi text mismatch\nactual={epi_raw!r}\nexpect={expected['epi_text']!r}"
        )
    if [r["id"] for r in esi_rows_parsed] != [r["id"] for r in expected["esi_rows"]]:
        raise AssertionError(f"{spec['name']}: parsed ESI order mismatch")
    if [r["id"] for r in epi_rows_parsed] != [r["id"] for r in expected["probes"]]:
        raise AssertionError(f"{spec['name']}: parsed EPI order mismatch")
    for r in epi_rows_parsed:
        if r["gd"] != 0 or r["orien"] not in ("+", "-"):
            raise AssertionError(f"{spec['name']}: EPI gd/orien contract broken: {r}")

    decoded = decode_besd_strict(out_prefix)
    if decoded["type"] != expected["type"]:
        raise AssertionError(
            f"{spec['name']}: BESD type {decoded['type']} != {expected['type']}"
        )
    if decoded["ss"] != expected["ss"]:
        raise AssertionError(
            f"{spec['name']}: BESD sample size {decoded['ss']} != {expected['ss']}"
        )
    if (
        len(decoded["besd_raw"]) != len(expected["besd_bytes"])
        or decoded["besd_raw"][:64] != expected["besd_bytes"][:64]
    ):
        raise AssertionError(
            f"{spec['name']}: .besd size or 64-byte header differs from independent model"
        )
    if decoded["type"] == SPARSE_FILE_TYPE_3:
        n_cols = 2 * len(expected["probes"]) + 1
        exp_cols_bytes = expected["besd_bytes"][72 : 72 + n_cols * 8]
        exp_val_off = (
            72
            + n_cols * 8
            + struct.unpack_from("=Q", expected["besd_bytes"], 64)[0] * 4
        )
        exp_val_bytes = expected["besd_bytes"][exp_val_off:]
        if (
            decoded["cols_bytes"] != exp_cols_bytes
            or decoded["val_bytes"] != exp_val_bytes
        ):
            raise AssertionError(
                f"{spec['name']}: .besd cols or beta/SE float bytes differ from model"
            )
        for pi, (half_rids, _b, _s) in enumerate(expected["blocks"]):
            if list(decoded["first_half_rids"][pi]) != list(half_rids):
                raise AssertionError(
                    f"{spec['name']}: probe {pi} first-half rowids differ from model"
                )
    if decoded["cells"] != expected["cells"]:
        only_actual = {
            k: decoded["cells"][k]
            for k in list(set(decoded["cells"]) - set(expected["cells"]))[:5]
        }
        only_model = {
            k: expected["cells"][k]
            for k in list(set(expected["cells"]) - set(decoded["cells"]))[:5]
        }
        mismatched = [
            (k, decoded["cells"][k], expected["cells"][k])
            for k in set(decoded["cells"]) & set(expected["cells"])
            if decoded["cells"][k] != expected["cells"][k]
        ][:5]
        raise AssertionError(
            f"{spec['name']}: decoded cell map mismatch only_actual={only_actual} "
            f"only_model={only_model} mismatched={mismatched}"
        )

    summary_path = Path(str(out_prefix) + ".summary")
    summary_actual = ""
    if expected["summary"] is None:
        if summary_path.exists():
            raise AssertionError(f"{spec['name']}: unexpected .summary file produced")
    else:
        summary_actual = summary_path.read_text(encoding="utf-8")
        if summary_actual != expected["summary"]:
            raise AssertionError(
                f"{spec['name']}: .summary mismatch\nACTUAL:\n{summary_actual}\nEXPECTED:\n{expected['summary']}"
            )
        lines = summary_actual.splitlines()
        if lines[0] != f"cis-window:\t{options['cis_kb']}Kb":
            raise AssertionError(
                f"{spec['name']}: .summary first header line schema wrong"
            )

    if f"{len(sources)} eQTL summary file names are included from" not in stdout:
        raise AssertionError(f"{spec['name']}: list dedup count diagnostic missing")
    if spec.get("list_quirky"):
        for marker in (
            "Blank row found and skipped!",
            "Column number is not correct with this row",
            "duplicate summary file name",
        ):
            if marker not in stdout:
                raise AssertionError(
                    f"{spec['name']}: expected list-parser diagnostic missing: {marker}"
                )
    if spec["genouni"] and "WARNING: --geno-uni is enable." not in stdout:
        raise AssertionError(f"{spec['name']}: --geno-uni warning missing")
    if spec["save_dense"]:
        decision = "dense" if expected["sparsity"] >= 0.4 else "sparse"
        if f"The data will be saved in {decision} format." not in stdout:
            raise AssertionError(
                f"{spec['name']}: density decision diagnostic for {decision} missing; sparsity={expected['sparsity']}"
            )

    if spec.get("check") is not None:
        spec["check"](decoded, expected, stdout, summary_actual)

    artifacts = {}
    for name in sorted(expected_names):
        artifacts[name] = (case_dir / name).read_bytes()
    flags_used = {str(a) for a in args if str(a).startswith("--")}
    return artifacts, expected, decoded, flags_used


# ---------------------------------------------------------------------------
# Positive scenario fixtures
# ---------------------------------------------------------------------------


def flip(s):
    out = dict(s)
    out["a1"], out["a2"] = s["a2"], s["a1"]
    return out


def with_freq(s, freq):
    out = dict(s)
    out["freq"] = freq
    return out


def build_positive_scenarios(input_dir):
    input_dir = Path(input_dir)
    specs = []

    # 1. Non-genouni dense output from dense3 + sparse3 + sparse3F (density >= 0.4),
    #    list-file blank/bad-column/duplicate rows and first-wins SNP metadata.
    s1_snps_a = [
        snp(1, 103000, "rs_a3", "G", "A", -9),
        snp(1, 101000, "rs_a1", "A", "G", 0.2),
        snp(2, 201000, "rs_a4", "T", "C", 0.4),
        snp(1, 102000, "rs_a2", "C", "T", 0.35),
        snp(2, 202000, "rs_a5", "A", "C", 0.1),
    ]
    s1_snps_b = [
        flip(snp(1, 101000, "rs_a1", "A", "G", 0.3)),
        flip(snp(1, 102000, "rs_a2", "C", "T", 0.31)),
        snp(1, 103000, "rs_a3", "G", "A", 0.22),
        snp(2, 202000, "rs_a5", "A", "C", 0.12),
        snp(3, 302000, "rs_a7", "C", "G", 0.15),
    ]
    s1_snps_c = [
        snp(1, 102000, "rs_a2", "C", "T", 0.33),
        snp(2, 201000, "rs_a4", "T", "C", 0.41),
        snp(3, 301000, "rs_a6", "A", "T", 0.5),
        snp(4, 401000, "rs_a8", "G", "T", 0.28),
    ]
    p1 = probe(1, 100500, "p1", "GeneP1", "+", gd=11)
    p2 = probe(1, 200500, "p2", "GeneP2", "-", gd=12)
    p4 = probe(2, 250000, "p4", "GeneP4", "+", gd=13)
    p3 = probe(3, 300500, "p3", "GeneP3", "-", gd=14)
    p5 = probe(4, 400500, "p5", "GeneP5", "+", gd=15)
    s1_a = make_source(
        input_dir / "n1_a",
        "dense3",
        s1_snps_a,
        [p2, p1, p4],
        {
            ("p1", "rs_a1"): (0.4, 0.05),
            ("p1", "rs_a2"): (0.35, 0.07),
            ("p1", "rs_a4"): (0.5, 0.08),
            ("p2", "rs_a1"): (0.2, 0.04),
            ("p2", "rs_a2"): (-0.3, 0.06),
            ("p2", "rs_a5"): (0.25, 0.05),
            ("p4", "rs_a1"): (0.6, 0.09),
            ("p4", "rs_a4"): (0.15, 0.03),
        },
        sample_size=500,
    )
    # Omit the 7th frequency column on rs_a3 (already -9) to cover 6-column ESI input.
    write_esi_custom(s1_a.prefix, s1_snps_a, omit_freq_ids={"rs_a3"})
    s1_b = make_source(
        input_dir / "n1_b",
        "sparse3",
        s1_snps_b,
        [p1, p3],
        {
            ("p1", "rs_a1"): (0.55, 0.06),
            ("p1", "rs_a2"): (-0.9, 0.12),
            ("p1", "rs_a7"): (0.31, 0.05),
            ("p3", "rs_a2"): (0.21, 0.04),
            ("p3", "rs_a5"): (0.44, 0.06),
            ("p3", "rs_a7"): (0.12, 0.03),
        },
        sample_size=500,
    )
    s1_c = make_source(
        input_dir / "n1_c",
        "sparse3f",
        s1_snps_c,
        [p2, p5],
        {
            ("p2", "rs_a2"): (0.28, 0.05),
            ("p2", "rs_a4"): (0.33, 0.06),
            ("p2", "rs_a6"): (0.19, 0.04),
            ("p5", "rs_a4"): (0.77, 0.09),
            ("p5", "rs_a6"): (0.66, 0.07),
            ("p5", "rs_a8"): (0.88, 0.11),
            ("p5", "rs_a2"): (0.41, 0.06),
        },
    )

    def check1(dec, exp, stdout, summary_text=""):
        assert exp["sparsity"] >= 0.4, exp["sparsity"]
        assert dec["type"] == DENSE_FILE_TYPE_3 and dec["ss"] == 500
        # B comes after A in list: p1/rs_a1 overwritten by B and sign-flipped (flipped alleles G/A).
        assert_close_cell(dec, ("p1", "rs_a1"), (-0.55, 0.06))
        # B's -0.9 on flipped alleles (T,C) becomes +0.9 on output (C,T).
        assert_close_cell(dec, ("p1", "rs_a2"), (0.9, 0.12))
        # 3F source value mapped by SNP ID.
        assert_close_cell(dec, ("p5", "rs_a8"), (0.88, 0.11))
        assert ("p3", "rs_a1") not in dec["cells"]
        esi_by_id = {r["id"]: r for r in dec["esi_rows"]}
        # First source A has -9 frequency for rs_a3 -> NA despite B having numeric freq.
        assert esi_by_id["rs_a3"]["freq_str"] == "NA"
        assert esi_by_id["rs_a1"]["freq_str"] == "0.2"

    specs.append(
        {
            "name": "nonuni_dense_from_mixed_high_density",
            "sources": [s1_a, s1_b, s1_c],
            "genouni": False,
            "save_dense": True,
            "list_quirky": True,
            "pass_windows": False,
            "check": check1,
        }
    )

    # 2. Non-genouni dense output including DENSE_FILE_TYPE_1 (type 0) and legacy
    #    0x3f800000 sparse sources, empty sparse probe columns and --add-n override.
    s2_snps_a = [
        snp(2, 510000 + 10000 * i, f"rs_b{i + 1}", "A", "G", 0.2 + 0.03 * i)
        for i in range(6)
    ]
    s2_snps_b = [
        snp(2, 510000, "rs_b1"),
        snp(2, 530000, "rs_b3"),
        snp(2, 570000, "rs_b7"),
        snp(2, 580000, "rs_b8"),
    ]
    pb1 = probe(2, 505000, "pb1")
    pb2 = probe(2, 515000, "pb2")
    pb3 = probe(2, 605000, "pb3")
    pb4 = probe(2, 705000, "pb4")
    pb5 = probe(2, 805000, "pb5")
    s2_a = make_source(
        input_dir / "n2_a",
        "dense1",
        s2_snps_a,
        [pb1, pb2, pb3],
        {("pb1", f"rs_b{i}"): (0.1 * i, 0.04) for i in range(1, 7)}
        | {("pb2", f"rs_b{i}"): (0.2 * i, 0.05) for i in range(1, 7)}
        | {("pb3", "rs_b1"): (0.33, 0.04), ("pb3", "rs_b5"): (-0.27, 0.05)},
        sample_size=500,  # type 0 header cannot store sample size -> shown() returns -9
    )
    s2_b = make_source(
        input_dir / "n2_b",
        "legacy_s",
        s2_snps_b,
        [pb2, pb4],
        {
            ("pb2", "rs_b3"): (0.91, 0.11),
            ("pb2", "rs_b7"): (0.92, 0.12),
            ("pb4", "rs_b7"): (0.71, 0.08),
        },
    )
    s2_c = make_source(
        input_dir / "n2_c",
        "sparse3",
        s2_snps_a,
        [pb1, pb5],
        {("pb1", "rs_b6"): (0.44, 0.06)},  # pb5 has an empty sparse column (num == 0)
        sample_size=-9,
    )

    def check2(dec, exp, stdout, summary_text=""):
        assert exp["sparsity"] >= 0.4, exp["sparsity"]
        assert dec["ss"] == 912 and dec["type"] == DENSE_FILE_TYPE_3
        assert not any(pid == "pb5" for pid, _ in dec["cells"])
        assert_close_cell(dec, ("pb2", "rs_b3"), (0.91, 0.11))
        assert ("pb1", "rs_b3") in dec["cells"]

    specs.append(
        {
            "name": "nonuni_dense_type1_legacy_and_empty_sparse",
            "sources": [s2_a, s2_b, s2_c],
            "genouni": False,
            "save_dense": True,
            "addn": 912,
            "pass_windows": False,
            "check": check2,
        }
    )

    # 3. save_dense_flag=true with computed sparsity < 0.4 -> sbesd_nonuni output from dense inputs.
    s3_snps1 = [snp(5, 1000000 + 10000 * i, f"rs_d{i + 1}") for i in range(6)]
    s3_snps2 = [snp(6, 1000000 + 10000 * i, f"rs_d{i + 7}") for i in range(6)]
    s3_snps3 = [snp(7, 1000000 + 10000 * i, f"rs_d{i + 13}") for i in range(12)]
    pd1, pd2, pd3 = (
        probe(5, 900000, "pd1"),
        probe(5, 950000, "pd2"),
        probe(5, 990000, "pd3"),
    )
    pd4 = probe(6, 980000, "pd4")
    ps_probes = [probe(7, 900000 + 1000 * i, f"ps{i + 1}") for i in range(6)]
    s3_a = make_source(
        input_dir / "n3_a",
        "dense3",
        s3_snps1,
        [pd1, pd2, pd3],
        {("pd1", f"rs_d{i}"): (0.2, 0.04) for i in range(1, 7)}
        | {("pd2", f"rs_d{i}"): (0.3, 0.04) for i in range(1, 7)},
        sample_size=640,
    )
    s3_b = make_source(
        input_dir / "n3_b",
        "dense3",
        s3_snps2,
        [pd1, pd2, pd4],
        {("pd4", f"rs_d{i}"): (0.25, 0.05) for i in range(7, 13)},
        sample_size=-9,
    )
    s3_c = make_source(
        input_dir / "n3_c",
        "sparse3",
        s3_snps3,
        ps_probes,
        {(f"ps{i}", f"rs_d{12 + i}"): (0.18, 0.04) for i in range(1, 7)},
        sample_size=-9,
    )

    def check3(dec, exp, stdout, summary_text=""):
        assert exp["sparsity"] < 0.4, exp["sparsity"]
        assert dec["type"] == SPARSE_FILE_TYPE_3 and dec["ss"] == 640

    specs.append(
        {
            "name": "nonuni_dense_flag_lowsp_to_sparse",
            "sources": [s3_a, s3_b, s3_c],
            "genouni": False,
            "save_dense": True,
            "pass_windows": False,
            "check": check3,
        }
    )

    # 4. sbesd_nonuni rich merge across sparse3, sparse3F, dense3 and dense1:
    #    covers num==0/realnum==0 no-value branches, both keepid.size() branches,
    #    allele flips in sparse and dense readers and ssck sample size check.
    s4_base_snps = [
        snp(8, 200000 + 50000 * i, f"rs_q{i + 1}", "A", "G", 0.2) for i in range(12)
    ]
    q_snps_s1 = s4_base_snps[:5]
    q_snps_s2 = [
        flip(s4_base_snps[0]),
        s4_base_snps[1],
        s4_base_snps[4],
        s4_base_snps[5],
    ]
    [
        s4_base_snps[1],
        s4_base_snps[2],
        s4_base_snps[7],
        s4_base_snps[8],
        s4_base_snps[9],
    ]
    q_snps_s4 = s4_base_snps[3:12]
    pq1, pq2, pq3 = (
        probe(8, 150000, "pq1"),
        probe(8, 350000, "pq2"),
        probe(8, 550000, "pq3"),
    )
    pq4 = probe(8, 750000, "pq4")
    s4_1 = make_source(
        input_dir / "n4_a",
        "sparse3",
        q_snps_s1,
        [pq1, pq2, pq3],
        {
            ("pq1", "rs_q1"): (0.4, 0.05),
            ("pq1", "rs_q2"): (0.5, 0.06),
            ("pq1", "rs_q3"): (0.6, 0.07),
            ("pq2", "rs_q2"): (0.3, 0.05),
            ("pq2", "rs_q4"): (0.4, 0.05),
        },
        sample_size=650,
    )
    s4_2 = make_source(
        input_dir / "n4_b",
        "sparse3f",
        q_snps_s2,
        [pq1, pq4],
        # pq1 has rs_q1 flipped (duplicate skipped on merge) plus all-new rs_q5, rs_q6;
        # rs_q4 absent from first source of pq1? rs_q1 duplicate triggers keepid.size() < num.
        {
            ("pq1", "rs_q1"): (-0.77, 0.08),
            ("pq1", "rs_q5"): (0.71, 0.09),
            ("pq1", "rs_q6"): (0.72, 0.1),
            ("pq4", "rs_q1"): (0.33, 0.05),
        },
    )
    q_snps_s3_mod = [
        flip(s4_base_snps[1]),
        s4_base_snps[2],
        s4_base_snps[7],
        s4_base_snps[8],
        s4_base_snps[9],
    ]
    s4_3 = make_source(
        input_dir / "n4_c",
        "dense3",
        q_snps_s3_mod,
        [pq2, pq4, probe(8, 950000, "pq_empty_dense")],
        {
            ("pq2", "rs_q2"): (-0.99, 0.13),
            ("pq2", "rs_q8"): (0.81, 0.1),
            ("pq4", "rs_q9"): (0.5, 0.05),
        },
        sample_size=650,
    )

    s4_4 = make_source(
        input_dir / "n4_d",
        "dense1",
        q_snps_s4,
        [pq1],
        {("pq1", "rs_q10"): (0.42, 0.06), ("pq1", "rs_q11"): (0.43, 0.07)},
    )

    def check4(dec, exp, stdout, summary_text=""):
        assert exp["sparsity"] < 0.4, exp["sparsity"]
        assert dec["ss"] == 650 and dec["type"] == SPARSE_FILE_TYPE_3
        assert not any(pid in ("pq3", "pq_empty_dense") for pid, _ in dec["cells"])
        assert_close_cell(
            dec, ("pq1", "rs_q1"), (0.4, 0.05)
        )  # first value kept on duplicate
        assert_close_cell(
            dec, ("pq2", "rs_q2"), (0.3, 0.05)
        )  # first value kept on duplicate
        assert_close_cell(dec, ("pq1", "rs_q5"), (0.71, 0.09))
        assert "Reading summary data of the probe" in stdout
        assert "WARNING: duplicated SNP" in stdout

    specs.append(
        {
            "name": "nonuni_sbesd_full_merge_sparse_dense_3f_type1",
            "sources": [s4_1, s4_2, s4_3, s4_4],
            "genouni": False,
            "save_dense": True,
            "pass_windows": False,
            "check": check4,
        }
    )

    # 5. Stored SE=-9 entries in sparse input: first-source block keeps its stored
    #    entries while later-source merge skips SE=-9 and duplicate rows.
    sn5 = [snp(9, 100000 + 20000 * i, f"rs_n{i + 1}") for i in range(16)]
    pn1 = probe(9, 90000, "pn1")
    s5_1 = make_source(
        input_dir / "n5_a",
        "sparse3",
        sn5[:8],
        [pn1],
        {
            ("pn1", "rs_n1"): (0.5, 0.05),
            ("pn1", "rs_n2"): (0.4, -9.0),
            ("pn1", "rs_n3"): (0.6, 0.06),
        },
        sample_size=510,
    )
    s5_2 = make_source(
        input_dir / "n5_b",
        "sparse3",
        sn5,
        [pn1],
        {
            ("pn1", "rs_n1"): (0.99, 0.1),
            ("pn1", "rs_n4"): (0.88, -9.0),
            ("pn1", "rs_n5"): (0.77, 0.08),
        },
        sample_size=510,
    )

    def check5(dec, exp, stdout, summary_text=""):
        assert exp["sparsity"] < 0.4
        assert dec["ss"] == 510
        assert 'with "NA" value found and skipped.' in stdout
        assert "WARNING: duplicated SNP" in stdout
        assert_close_cell(dec, ("pn1", "rs_n5"), (0.77, 0.08))
        # rs_n4 from second source was skipped due to SE=-9; rs_n2 survived first-source store.
        assert ("pn1", "rs_n4") not in dec["cells"]
        assert dec["cells"][("pn1", "rs_n2")][1] == -9.0

    specs.append(
        {
            "name": "nonuni_sbesd_na_sparse_values",
            "sources": [s5_1, s5_2],
            "genouni": False,
            "save_dense": True,
            "pass_windows": False,
            "check": check5,
        }
    )

    # 6. Selective non-genouni with default cis/trans windows and p thresholds,
    #    default frequencies and cross-source allele flips.
    sn6 = [
        snp(1, 1000000, "rs_cis1", "A", "G", 0.25),
        snp(1, 1100000, "rs_cis2", "C", "T", 0.3),
        snp(1, 1500000, "rs_other1", "G", "A", -9),
        snp(2, 5000000, "rs_trans1", "T", "C", 0.4),
        snp(3, 7000000, "rs_far_no", "A", "T", 0.2),
    ]
    pc1 = probe(1, 1005000, "pc1")
    s6_a = make_source(
        input_dir / "n6_a",
        "dense3",
        sn6,
        [pc1],
        {("pc1", "rs_cis1"): (0.3, 0.05), ("pc1", "rs_other1"): (0.05, 0.05)},
        sample_size=330,
    )
    s6_b = make_source(
        input_dir / "n6_b",
        "sparse3",
        [flip(sn6[1]), sn6[2], sn6[3], sn6[4]],
        [pc1],
        {
            ("pc1", "rs_cis2"): (-0.7, 0.1),
            ("pc1", "rs_other1"): (-0.1, 0.05),
            ("pc1", "rs_trans1"): (1.5, 0.15),
            ("pc1", "rs_far_no"): (0.01, 0.05),
        },
        sample_size=330,
    )

    def check6(dec, exp, stdout, summary_text):
        assert dec["type"] == SPARSE_FILE_TYPE_3 and dec["ss"] == 330
        assert_close_cell(dec, ("pc1", "rs_cis2"), (0.7, 0.1))  # flipped from -0.7
        assert ("pc1", "rs_other1") in dec["cells"]  # inside 2Mb default cis window
        assert_close_cell(
            dec, ("pc1", "rs_trans1"), (1.5, 0.15)
        )  # p ~ 1e-25 <= 5e-8 trans
        assert ("pc1", "rs_far_no") not in dec["cells"]
        assert "p-value threshold of trans:\t5.000000e-08" in summary_text
        assert "trans region is indicated             by <Chr" in summary_text

    specs.append(
        {
            "name": "nonuni_select_default_thresholds",
            "sources": [s6_a, s6_b],
            "genouni": False,
            "save_dense": False,
            "pass_windows": False,
            "check": check6,
        }
    )

    # 7. Rich selective non-genouni exercising cis clamp/boundary, trans seed,
    #    extension, l-jump, neighbor inclusion, merging regions, touching-cis break,
    #    other<->trans absorption, and empty/none-selected probes.
    rich_snps = [
        snp(1, 900000, "rs_cis_lo"),
        snp(1, 950000, "rs_cis_weak"),
        snp(1, 1100000, "rs_cis_hi"),
        snp(1, 600000, "rs_keep_other"),
        snp(1, 700000, "rs_t_seed1"),
        snp(1, 710000, "rs_t_ext1"),
        snp(1, 725000, "rs_t_neigh1"),
        snp(1, 750000, "rs_t_far"),
        snp(1, 765000, "rs_absorb_other"),
        snp(1, 775000, "rs_t_seed2"),
        snp(1, 1125000, "rs_touch_cis"),
        snp(2, 10000, "rs_c2_a"),
        snp(2, 140000, "rs_c2_b"),
        snp(2, 250000, "rs_c2_out"),
        snp(3, 500000, "rs_m_seedA"),
        snp(3, 515000, "rs_m_neighB"),
        snp(3, 525000, "rs_m_seedC"),
        snp(1, 960000, "rs_cis_dup"),
        snp(4, 2000000, "rs_none1"),
        snp(6, 500000, "rs_p2_cis"),
    ]
    pr_p1 = probe(1, 1000000, "pr_p1")
    pr_near0 = probe(2, 50000, "pr_near0")
    pr_m = probe(4, 8000000, "pr_m")
    pr_none = probe(4, 9000000, "pr_none")
    pr_empty = probe(5, 100000, "pr_empty")
    pr_p2 = probe(6, 500500, "pr_p2")
    s7_a = make_source(
        input_dir / "n7_a",
        "dense3",
        rich_snps,
        [pr_p1, pr_near0, pr_m],
        {
            ("pr_p1", "rs_cis_lo"): (0.01, 0.05),
            ("pr_p1", "rs_cis_weak"): (0.02, 0.05),
            ("pr_p1", "rs_cis_hi"): (0.4, 0.1),
            ("pr_p1", "rs_cis_dup"): (0.33, 0.05),
            ("pr_p1", "rs_keep_other"): (0.14, 0.05),
            ("pr_p1", "rs_t_seed1"): (0.25, 0.05),
            ("pr_p1", "rs_t_ext1"): (0.26, 0.05),
            ("pr_p1", "rs_t_neigh1"): (0.19, 0.05),
            ("pr_p1", "rs_t_far"): (0.25, 0.05),
            ("pr_p1", "rs_absorb_other"): (0.14, 0.05),
            ("pr_p1", "rs_t_seed2"): (0.3, 0.05),
            ("pr_p1", "rs_touch_cis"): (0.3, 0.05),
            ("pr_near0", "rs_c2_a"): (0.3, 0.05),
            ("pr_near0", "rs_c2_b"): (0.3, 0.05),
            ("pr_near0", "rs_c2_out"): (0.02, 0.05),
            ("pr_m", "rs_m_seedA"): (0.25, 0.05),
            ("pr_m", "rs_m_neighB"): (0.19, 0.05),
            ("pr_m", "rs_m_seedC"): (0.3, 0.05),
        },
        sample_size=420,
    )
    s7_b = make_source(
        input_dir / "n7_b",
        "sparse3",
        rich_snps,
        [pr_p2, pr_none, pr_empty],
        {("pr_p2", "rs_p2_cis"): (0.5, 0.05), ("pr_none", "rs_none1"): (0.01, 0.05)},
        sample_size=420,
    )

    def check7(dec, exp, stdout, summary_text):
        assert dec["ss"] == 420 and dec["type"] == SPARSE_FILE_TYPE_3
        for selected in (
            "rs_cis_lo",
            "rs_cis_weak",
            "rs_cis_hi",
            "rs_t_seed1",
            "rs_t_ext1",
        ):
            assert ("pr_p1", selected) in dec["cells"], f"missing {selected}"
        assert ("pr_p1", "rs_c2_out") not in dec["cells"]
        assert ("pr_near0", "rs_c2_a") in dec["cells"]
        assert not any(pid in ("pr_empty", "pr_none") for pid, _ in dec["cells"])
        assert ("pr_p2", "rs_p2_cis") in dec["cells"]
        assert (
            "{pr_none,4,9000000}\t[]\t<>\t()\n" in summary_text
        )  # snpinfo non-empty, nothing selected
        assert (
            "{pr_empty," not in summary_text
        )  # snpinfo empty -> slct_sparse_per_prb not called
        assert "trans region is indicated             by" in summary_text

    specs.append(
        {
            "name": "nonuni_select_rich_windows",
            "sources": [s7_a, s7_b],
            "genouni": False,
            "save_dense": False,
            "options": {
                "cis_kb": 100,
                "trans_kb": 20,
                "trans_thres": 1e-4,
                "rest_thres": 0.01,
            },
            "pass_windows": True,
            "check": check7,
        }
    )

    # 8. Selective non-genouni --add-n override + dense cross-source duplicate SNP warning.
    s8_b = make_source(
        input_dir / "n8_b",
        "dense3",
        sn6,
        [pc1],
        {("pc1", "rs_cis1"): (9.9, 0.5), ("pc1", "rs_cis2"): (0.44, 0.06)},
        sample_size=-9,
    )

    def check8(dec, exp, stdout, summary_text):
        assert dec["ss"] == 1234
        assert_close_cell(
            dec, ("pc1", "rs_cis1"), (0.3, 0.05)
        )  # first source value wins duplicate
        assert "WARNING: duplicate SNP rs_cis1 of probe pc1" in stdout

    specs.append(
        {
            "name": "nonuni_select_addn_override_dup_dense",
            "sources": [s6_a, s8_b],
            "genouni": False,
            "save_dense": False,
            "addn": 1234,
            "pass_windows": False,
            "check": check8,
        }
    )

    # 9. Non-selected SNP with non-flippable alleles passes slct_nonuni (checked post-selection only).
    # rs_badal (A,C) incompatible with output (A,G), placed outside cis and with weak p so unselected.
    s9_b_snps = [snp(5, 9000000, "rs_badal", "A", "C", 0.2), sn6[0]]
    s9_b = make_source(
        input_dir / "n9_b",
        "dense3",
        s9_b_snps,
        [pc1],
        {("pc1", "rs_badal"): (0.01, 0.05), ("pc1", "rs_cis1"): (-0.4, 0.05)},
    )

    def check9(dec, exp, stdout, summary_text):
        assert ("pc1", "rs_badal") not in dec["cells"]
        # rs_cis1 in B is (-0.4,0.05) with same alleles (A,G) as A -> overwrites nothing (first wins) -> A value.
        assert_close_cell(dec, ("pc1", "rs_cis1"), (0.3, 0.05))

    specs.append(
        {
            "name": "nonuni_select_unselected_bad_alleles_ok",
            "sources": [s6_a, s9_b],
            "genouni": False,
            "save_dense": False,
            "options": {
                "cis_kb": 100,
                "trans_kb": 10,
                "trans_thres": 1e-5,
                "rest_thres": 1e-4,
            },
            "pass_windows": True,
            "check": check9,
        }
    )

    # 10. Selective non-genouni from 3F + type-1 dense (no header sample size) -> ss stays -9.
    sn10 = [snp(10, 1000000 + 5000 * i, f"rs_z{i}") for i in range(6)]
    pz1 = probe(10, 1002000, "pz1")
    s10_a = make_source(
        input_dir / "n10_a",
        "sparse3f",
        sn10,
        [pz1],
        {("pz1", "rs_z0"): (0.4, 0.05), ("pz1", "rs_z1"): (0.3, 0.06)},
    )
    s10_b = make_source(
        input_dir / "n10_b",
        "dense1",
        sn10,
        [pz1, probe(10, 2000000, "pz2")],
        {("pz2", "rs_z4"): (0.7, 0.08)},
    )

    def check10(dec, exp, stdout, summary_text):
        assert dec["ss"] == -9 and dec["type"] == SPARSE_FILE_TYPE_3
        assert_close_cell(dec, ("pz2", "rs_z4"), (0.7, 0.08))

    specs.append(
        {
            "name": "nonuni_select_3f_type1_missing_ss",
            "sources": [s10_a, s10_b],
            "genouni": False,
            "save_dense": False,
            "options": {
                "cis_kb": 50,
                "trans_kb": 10,
                "trans_thres": 1e-5,
                "rest_thres": 1e-4,
            },
            "pass_windows": True,
            "check": check10,
        }
    )

    # 11. Genouni dense output from all 4 direct-reader formats (dense3, sparse3,
    #     sparse3F, dense1); combine_esi reads ONLY first ESI (distinct freqs test it).
    u_snps_base = [
        snp(11, 1000000 + 50000 * i, f"rs_u{i + 1}", "A", "G", 0.2) for i in range(8)
    ]
    up1, up2 = probe(11, 500000, "up1"), probe(11, 600000, "up2")
    up3, up4 = probe(11, 700000, "up3"), probe(11, 800000, "up4")
    up5, up6 = probe(12, 500000, "up5"), probe(12, 600000, "up6")
    up7, up8 = probe(13, 500000, "up7"), probe(13, 600000, "up8")
    u_freq_mods = []
    for k in range(4):
        u_freq_mods.append(
            [with_freq(s, 0.1 * (k + 1) + 0.01 * i) for i, s in enumerate(u_snps_base)]
        )
    s11_1 = make_source(
        input_dir / "u11_a",
        "dense3",
        u_freq_mods[0],
        [up2, up1],
        {
            ("up1", "rs_u1"): (0.11, 0.02),
            ("up1", "rs_u2"): (0.12, 0.02),
            ("up1", "rs_u5"): (0.15, 0.03),
            ("up2", "rs_u3"): (0.23, 0.03),
        },
        sample_size=700,
    )
    s11_2 = make_source(
        input_dir / "u11_b",
        "sparse3",
        u_freq_mods[1],
        [up3, up4],
        {("up3", f"rs_u{i}"): (0.2 + 0.03 * i, 0.04) for i in range(1, 7)}
        | {("up4", f"rs_u{i}"): (0.3 + 0.03 * i, 0.05) for i in range(3, 9)},
        sample_size=700,
    )
    s11_3 = make_source(
        input_dir / "u11_c",
        "sparse3f",
        u_freq_mods[2],
        [up5, up6],
        {("up5", f"rs_u{i}"): (0.4 + 0.03 * i, 0.06) for i in range(2, 8)}
        | {("up6", f"rs_u{i}"): (0.5 + 0.03 * i, 0.07) for i in range(1, 7)},
    )
    s11_4 = make_source(
        input_dir / "u11_d",
        "dense1",
        u_freq_mods[3],
        [up7, up8],
        {
            ("up7", "rs_u1"): (0.71, 0.08),
            ("up7", "rs_u2"): (0.72, 0.08),
            ("up8", "rs_u6"): (0.86, 0.09),
        },
    )

    def check11_clean(dec, exp, stdout, summary_text):
        assert exp["sparsity"] >= 0.4, exp["sparsity"]
        assert dec["type"] == DENSE_FILE_TYPE_3 and dec["ss"] == 700
        assert "Total 8 SNPs to be included from 1 esi files." in stdout
        assert_close_cell(dec, ("up1", "rs_u1"), (0.11, 0.02))
        assert_close_cell(dec, ("up5", "rs_u2"), (0.4 + 0.06, 0.06))
        assert ("up7", "rs_u6") not in dec["cells"]
        assert dec["esi_rows"][0]["freq_str"] == cpp_esi_float(
            u_freq_mods[0][0]["freq"]
        )

    specs.append(
        {
            "name": "uni_dense_all_formats",
            "sources": [s11_1, s11_2, s11_3, s11_4],
            "genouni": True,
            "save_dense": True,
            "pass_windows": False,
            "check": check11_clean,
        }
    )

    # 12. Genouni --make-besd-dense with low sparsity -> sbesd_uni sparse output.
    u2_snps = [snp(14, 1000000 + 100000 * i, f"rs_v{i + 1}") for i in range(20)]
    uv1, uv2, uv3 = (
        probe(14, 500000, "uv1"),
        probe(14, 600000, "uv2"),
        probe(14, 700000, "uv3"),
    )
    uv4 = probe(14, 800000, "uv4")
    s12_a = make_source(
        input_dir / "u12_a",
        "sparse3",
        u2_snps,
        [uv1, uv2],
        {
            ("uv1", "rs_v1"): (0.3, 0.04),
            ("uv1", "rs_v2"): (0.4, 0.05),
        },  # uv2 empty (num==0)
        sample_size=640,
    )
    s12_b = make_source(
        input_dir / "u12_b",
        "dense3",
        u2_snps,
        [uv3],
        {
            ("uv3", "rs_v3"): (0.5, 0.05),
            ("uv3", "rs_v4"): (0.6, 0.06),
            ("uv3", "rs_v5"): (0.1, -9.0),
        },
        sample_size=640,
    )
    s12_c = make_source(
        input_dir / "u12_c",
        "sparse3f",
        u2_snps,
        [uv4],
        {("uv4", "rs_v10"): (0.7, 0.07)},
    )

    def check12_clean(dec, exp, stdout, summary_text):
        assert exp["sparsity"] < 0.4, exp["sparsity"]
        assert dec["type"] == SPARSE_FILE_TYPE_3 and dec["ss"] == 640
        assert not any(pid == "uv2" for pid, _ in dec["cells"])
        assert ("uv3", "rs_v5") not in dec[
            "cells"
        ]  # dense realnum filter excludes SE=-9
        assert_close_cell(dec, ("uv4", "rs_v10"), (0.7, 0.07))

    specs.append(
        {
            "name": "uni_dense_flag_lowsp_sbesd_uni",
            "sources": [s12_a, s12_b, s12_c],
            "genouni": True,
            "save_dense": True,
            "pass_windows": False,
            "check": check12_clean,
        }
    )

    # 13. Genouni sbesd_uni with --add-n override (dense input branch covered too).
    def check13(dec, exp, stdout, summary_text):
        assert dec["ss"] == 777 and dec["type"] == SPARSE_FILE_TYPE_3

    specs.append(
        {
            "name": "uni_sbesd_addn_override",
            "sources": [s12_a, s12_b, s12_c],
            "genouni": True,
            "save_dense": True,
            "addn": 777,
            "pass_windows": False,
            "check": check13,
        }
    )

    # 14. Genouni selective save_slct_besds_sbesd (genouni overload) from sparse/dense/3F.
    u3_snps = [
        snp(15, 1000000, "rs_w0", "A", "G", 0.2),
        snp(15, 1010000, "rs_w1", "C", "T", 0.3),
        snp(15, 1050000, "rs_w2", "G", "A", 0.4),
        snp(16, 3000000, "rs_w3", "T", "C", 0.25),
        snp(16, 3500000, "rs_w4", "A", "C", 0.35),
        snp(17, 9000000, "rs_w5", "G", "T", -9),
    ]
    uw1, uw2, uw3, uw4 = (
        probe(15, 1005000, "uw1"),
        probe(15, 1010000, "uw2"),
        probe(16, 3200000, "uw3"),
        probe(18, 500000, "uw4"),
    )
    uw5 = probe(19, 100000, "uw5")
    s14_a = make_source(
        input_dir / "u14_a",
        "sparse3",
        u3_snps,
        [uw1, uw2],
        {
            ("uw1", "rs_w0"): (0.4, 0.05),
            ("uw1", "rs_w1"): (0.2, 0.05),
            ("uw1", "rs_w3"): (1.4, 0.14),
        },
        sample_size=350,
    )
    s14_b = make_source(
        input_dir / "u14_b",
        "dense3",
        u3_snps,
        [uw3, uw4],
        {
            ("uw3", "rs_w3"): (0.02, 0.05)
        },  # uw3 snpinfo non-empty but nothing selected; uw4 all -9 -> snpinfo empty
        sample_size=350,
    )
    s14_c = make_source(
        input_dir / "u14_c",
        "sparse3f",
        u3_snps,
        [uw5],
        {("uw5", "rs_w5"): (0.5, 0.05)},
    )

    def check14(dec, exp, stdout, summary_text):
        assert dec["ss"] == 350 and dec["type"] == SPARSE_FILE_TYPE_3
        assert "p-value threshold of trans:\t" in summary_text
        assert (
            "trans region is indicated by <Chr, Start bp, End bp, nsnp>;"
            in summary_text
        )
        assert "indicated             by" not in summary_text
        assert ("uw1", "rs_w0") in dec["cells"]
        assert ("uw3", "rs_w3") not in dec["cells"]
        assert (
            "{uw3,16,3200000}\t[]\t<>\t()\n" in summary_text
        )  # empty selection logged
        assert "{uw4," not in summary_text  # snpinfo empty -> no log row written
        assert dec["header"][2] == len(u3_snps)

    options14 = {"cis_kb": 50, "trans_kb": 10, "trans_thres": 1e-4, "rest_thres": 0.01}
    specs.append(
        {
            "name": "uni_select_sparse_and_dense",
            "sources": [s14_a, s14_b, s14_c],
            "genouni": True,
            "save_dense": False,
            "options": options14,
            "pass_windows": True,
            "check": check14,
        }
    )

    # 15. Genouni slct with --add-n override and arity-0 trailing "false" token check.
    specs.append(
        {
            "name": "uni_select_addn_override",
            "sources": [s14_a, s14_b, s14_c],
            "genouni": True,
            "save_dense": False,
            "addn": 888,
            "options": options14,
            "pass_windows": True,
            "check": lambda dec, exp, stdout, st: assert_true(
                dec["ss"] == 888, "ss 888"
            ),
        }
    )
    specs.append(
        {
            "name": "uni_geno_uni_trailing_false_token",
            "sources": [s14_a, s14_b, s14_c],
            "genouni": True,
            "save_dense": False,
            "options": dict(options14),
            "pass_windows": True,
            "extra_args": ["false"],
            "must_equal": "uni_select_sparse_and_dense",
        }
    )

    # 16. dbesd_nonuni header ss = -9 when neither --add-n nor source headers supply ss.
    sp_n_ss = [snp(20, 100000 + 20000 * i, f"rs_ns{i}") for i in range(4)]
    nsp_a = make_source(
        input_dir / "ns_a",
        "dense3",
        sp_n_ss,
        [probe(20, 50000, "nsp1"), probe(20, 80000, "nsp2")],
        {(f"nsp{j}", f"rs_ns{i}"): (0.2, 0.04) for j in (1, 2) for i in range(4)},
        sample_size=-9,
    )
    # Share probes (P_out=2) with disjoint SNPs (N_out=8) -> density = 8/16 = 0.5 >= 0.4.
    nsp_b = make_source(
        input_dir / "ns_b",
        "dense3",
        [snp(21, 100000 + 20000 * i, f"rs_nb{i}") for i in range(4)],
        [probe(20, 50000, "nsp1"), probe(20, 80000, "nsp2")],
        {(f"nsp{j}", f"rs_nb{i}"): (0.3, 0.05) for j in (1, 2) for i in range(4)},
        sample_size=-9,
    )

    specs.append(
        {
            "name": "nonuni_dense_no_ss_header",
            "sources": [nsp_a, nsp_b],
            "genouni": False,
            "save_dense": True,
            "pass_windows": False,
            "check": lambda dec, exp, stdout, st: assert_true(
                dec["ss"] == -9 and dec["type"] == DENSE_FILE_TYPE_3, "no-ss dense"
            ),
        }
    )

    # 17. sbesd_nonuni --add-n override and missing ssck (-9) header branches.
    specs.append(
        {
            "name": "nonuni_sbesd_addn_override",
            "sources": [s3_a, s3_b, s3_c],
            "genouni": False,
            "save_dense": True,
            "addn": 850,
            "pass_windows": False,
            "check": lambda dec, exp, stdout, st: assert_true(
                dec["ss"] == 850 and dec["type"] == SPARSE_FILE_TYPE_3, "sbesd addn"
            ),
        }
    )
    s17_noss_a = make_source(
        input_dir / "n17_a",
        "sparse3",
        s3_snps1,
        [pd1, pd2],
        {("pd1", f"rs_d{i}"): (0.2, 0.04) for i in range(1, 5)},
        sample_size=-9,
    )
    s17_noss_b = make_source(
        input_dir / "n17_b",
        "sparse3",
        s3_snps2,
        [pd3],
        {("pd3", f"rs_d{i + 7}"): (0.2, 0.04) for i in range(1, 5)},
        sample_size=-9,
    )
    specs.append(
        {
            "name": "nonuni_sbesd_no_ss_header",
            "sources": [s17_noss_a, s17_noss_b],
            "genouni": False,
            "save_dense": True,
            "pass_windows": False,
            "check": lambda dec, exp, stdout, st: assert_true(
                dec["ss"] == -9 and dec["type"] == SPARSE_FILE_TYPE_3, "sbesd no ss"
            ),
        }
    )

    # 18. sbesd_nonuni merge where later sources bring ONLY new non-NA SNPs for an
    #     existing probe (keepid.size() == num `else` branches in sparse and dense).
    mg_snps = [snp(22, 100000 + 15000 * i, f"rs_mg{i}") for i in range(20)]
    mg_p = probe(22, 95000, "mg_probe")
    mg_s1 = make_source(
        input_dir / "mg1",
        "sparse3",
        mg_snps,
        [mg_p],
        {("mg_probe", "rs_mg0"): (0.3, 0.04), ("mg_probe", "rs_mg1"): (0.4, 0.05)},
    )
    mg_s2 = make_source(
        input_dir / "mg2",
        "sparse3",
        mg_snps,
        [mg_p],
        {("mg_probe", "rs_mg5"): (0.5, 0.06), ("mg_probe", "rs_mg6"): (0.6, 0.07)},
    )
    mg_s3 = make_source(
        input_dir / "mg3",
        "dense3",
        mg_snps[:4],
        [mg_p],
        {("mg_probe", "rs_mg3"): (0.7, 0.08)},
    )

    def check18(dec, exp, stdout, st):
        assert exp["sparsity"] < 0.4
        for snp_id, val in (
            ("rs_mg0", (0.3, 0.04)),
            ("rs_mg5", (0.5, 0.06)),
            ("rs_mg3", (0.7, 0.08)),
        ):
            assert_close_cell(dec, ("mg_probe", snp_id), val)
        assert len([p for p, _ in dec["cells"] if p == "mg_probe"]) == 5

    specs.append(
        {
            "name": "nonuni_sbesd_all_new_merge_branch",
            "sources": [mg_s1, mg_s2, mg_s3],
            "genouni": False,
            "save_dense": True,
            "pass_windows": False,
            "check": check18,
        }
    )

    # 19. dbesd_uni --add-n override and ss=-9 header branches.
    specs.append(
        {
            "name": "uni_dense_addn_override",
            "sources": [s11_1, s11_2, s11_3, s11_4],
            "genouni": True,
            "save_dense": True,
            "addn": 555,
            "pass_windows": False,
            "check": lambda dec, exp, stdout, st: assert_true(
                dec["ss"] == 555 and dec["type"] == DENSE_FILE_TYPE_3, "uni dense addn"
            ),
        }
    )
    u_noss_a = make_source(
        input_dir / "un_a",
        "sparse3",
        u_snps_base,
        [up1, up2],
        {(p["id"], s["id"]): (0.3, 0.04) for p in (up1, up2) for s in u_snps_base[:6]},
        sample_size=-9,
    )
    u_noss_b = make_source(
        input_dir / "un_b",
        "dense3",
        u_snps_base,
        [up3, up4],
        {(p["id"], s["id"]): (0.4, 0.05) for p in (up3, up4) for s in u_snps_base[:6]},
        sample_size=-9,
    )
    specs.append(
        {
            "name": "uni_dense_no_ss_header",
            "sources": [u_noss_a, u_noss_b],
            "genouni": True,
            "save_dense": True,
            "pass_windows": False,
            "check": lambda dec, exp, stdout, st: assert_true(
                dec["ss"] == -9 and dec["type"] == DENSE_FILE_TYPE_3, "uni dense no ss"
            ),
        }
    )

    # 20. dbesd_uni where first probe's source in f2prb is sparse3 with non--9 ss:
    #     covers ssck first-set inside sparse header branch (line 443). Low bp probe
    #     assigned to sparse source ensures f2prb order visits sparse source first.
    u_ssp_snps = [snp(23, 100000 + 20000 * i, f"rs_us{i}") for i in range(8)]
    u_first_sp_p = probe(23, 10000, "uf_sp_first")  # smallest bp -> first output probe
    u_second_dn_p = probe(23, 90000, "uf_dn_second")
    u_sp_first = make_source(
        input_dir / "usf_a",
        "sparse3",
        u_ssp_snps,
        [u_first_sp_p],
        {(u_first_sp_p["id"], s["id"]): (0.3, 0.04) for s in u_ssp_snps},
        sample_size=760,
    )
    u_dn_second = make_source(
        input_dir / "usf_b",
        "dense3",
        u_ssp_snps,
        [u_second_dn_p],
        {(u_second_dn_p["id"], s["id"]): (0.4, 0.05) for s in u_ssp_snps},
        sample_size=760,
    )
    specs.append(
        {
            "name": "uni_dense_sparse_source_first_ss",
            "sources": [u_dn_second, u_sp_first],
            "genouni": True,
            "save_dense": True,
            "pass_windows": False,
            "check": lambda dec, exp, stdout, st: assert_true(
                dec["ss"] == 760 and dec["type"] == DENSE_FILE_TYPE_3, "sparse first ss"
            ),
        }
    )

    # 21. sbesd_uni dense source first for ssck set in dense header branch (line 1321),
    #     and sbesd_uni ss=-9 header branch (line 1442).
    specs.append(
        {
            "name": "uni_sbesd_dense_source_first_ss",
            "sources": [s12_b, s12_a, s12_c],
            "genouni": True,
            "save_dense": True,
            "pass_windows": False,
            "check": lambda dec, exp, stdout, st: assert_true(
                dec["ss"] == 640 and dec["type"] == SPARSE_FILE_TYPE_3,
                "uni sbesd dn first",
            ),
        }
    )
    s21_a = make_source(
        input_dir / "usn_a",
        "sparse3",
        u2_snps,
        [uv1, uv2],
        {("uv1", "rs_v1"): (0.3, 0.04), ("uv1", "rs_v2"): (0.4, 0.05)},
        sample_size=-9,
    )
    s21_b = make_source(
        input_dir / "usn_b",
        "sparse3",
        u2_snps,
        [uv3, uv4],
        {("uv3", "rs_v3"): (0.5, 0.05)},
        sample_size=-9,
    )
    specs.append(
        {
            "name": "uni_sbesd_no_ss_header",
            "sources": [s21_a, s21_b],
            "genouni": True,
            "save_dense": True,
            "pass_windows": False,
            "check": lambda dec, exp, stdout, st: assert_true(
                dec["ss"] == -9 and dec["type"] == SPARSE_FILE_TYPE_3, "uni sbesd no ss"
            ),
        }
    )

    # 22. slct_uni ss=-9 header branch (line 2116).
    s22_a = make_source(
        input_dir / "ul_noss",
        "sparse3",
        u3_snps,
        [uw1],
        {("uw1", "rs_w0"): (0.4, 0.05), ("uw1", "rs_w1"): (0.2, 0.05)},
        sample_size=-9,
    )
    specs.append(
        {
            "name": "uni_select_no_ss_header",
            "sources": [s22_a],
            "genouni": True,
            "save_dense": False,
            "options": options14,
            "pass_windows": True,
            "check": lambda dec, exp, stdout, st: assert_true(
                dec["ss"] == -9 and dec["type"] == SPARSE_FILE_TYPE_3, "uni slct no ss"
            ),
        }
    )

    return specs


def assert_true(cond, label):
    if not cond:
        raise AssertionError(f"Assertion failed: {label}")


def assert_close_cell(dec, key, expected_pair, tol=1e-6):
    if key not in dec["cells"]:
        raise AssertionError(
            f"Expected cell {key} missing; available sample={list(dec['cells'])[:8]}"
        )
    actual = dec["cells"][key]
    for a, e in zip(actual, expected_pair):
        if abs(a - e) > tol:
            raise AssertionError(f"Cell {key}: got {actual}, expected {expected_pair}")


# ---------------------------------------------------------------------------
# Suite orchestration
# ---------------------------------------------------------------------------


def run_suite(binary, specs, work_dir):
    work_dir = Path(work_dir)
    work_dir.mkdir(parents=True, exist_ok=True)
    results = {}
    modes_covered = set()
    sparsity_buckets = set()
    formats_covered = set()
    executed_records = []

    for spec in specs:
        artifacts, expected, _decoded, flags_used = run_positive_scenario(
            binary, spec, work_dir
        )
        executed_records.append((spec["name"], "positive", flags_used))
        results[spec["name"]] = artifacts
        modes_covered.add((expected["mode"], spec["genouni"]))
        if spec["save_dense"]:
            sparsity_buckets.add("ge_0.4" if expected["sparsity"] >= 0.4 else "lt_0.4")
        for src in spec["sources"]:
            formats_covered.add(src.fmt)

    expected_modes = {
        ("dbesd", False),
        ("dbesd", True),
        ("sbesd", False),
        ("sbesd", True),
        ("slct", False),
        ("slct", True),
    }
    if modes_covered != expected_modes:
        raise AssertionError(
            f"Combine mode overload matrix incomplete: {modes_covered}"
        )
    if sparsity_buckets != {"ge_0.4", "lt_0.4"}:
        raise AssertionError(f"Sparsity >=/<0.4 buckets incomplete: {sparsity_buckets}")
    if not {"dense3", "sparse3", "sparse3f", "dense1"}.issubset(formats_covered):
        raise AssertionError(f"Input format matrix incomplete: {formats_covered}")

    for spec in specs:
        if "must_equal" in spec:
            name, target = spec["name"], spec["must_equal"]
            if results[name] != results[target]:
                raise AssertionError(f"Scenario {name} artifacts differ from {target}")

    flat_artifacts = {}
    for scen_name, files in results.items():
        for fname, content in files.items():
            flat_artifacts[f"{scen_name}/{fname}"] = content
    return flat_artifacts, modes_covered, formats_covered, executed_records


# ---------------------------------------------------------------------------
# Negative / error-exit checks (candidate binary only)
# ---------------------------------------------------------------------------


def copy_triplet(src_prefix, dst_prefix):
    dst_prefix = Path(dst_prefix)
    dst_prefix.parent.mkdir(parents=True, exist_ok=True)
    for ext in (".besd", ".esi", ".epi"):
        shutil.copy2(str(src_prefix) + ext, str(dst_prefix) + ext)
    return Source(dst_prefix, "copy", [], [], {})


def patch_besd_header_int(prefix, word_index, value):
    p = Path(str(prefix) + ".besd")
    data = bytearray(p.read_bytes())
    struct.pack_into("=i", data, 4 * word_index, value)
    p.write_bytes(data)


def run_negative_checks(binary, neg_root):
    neg_root = fresh_dir(neg_root)
    fx = neg_root / "fixtures"
    fx.mkdir(parents=True)

    n_snps_a = [
        snp(1, 100000, "rs_ng1", "A", "G", 0.2),
        snp(1, 110000, "rs_ng2", "C", "T", 0.3),
        snp(1, 120000, "rs_ng3", "G", "A", 0.4),
    ]
    n_snps_b = [
        n_snps_a[0],
        n_snps_a[1],
        n_snps_a[2],
        snp(1, 130000, "rs_ng4", "T", "C", 0.25),
    ]
    np1 = probe(1, 105000, "ngp1")
    np2 = probe(1, 205000, "ngp2")
    np3 = probe(2, 305000, "ngp3")
    b_dense_a = make_source(
        fx / "d_a",
        "dense3",
        n_snps_a,
        [np1, np2],
        {
            ("ngp1", "rs_ng1"): (0.4, 0.05),
            ("ngp1", "rs_ng2"): (0.5, 0.06),
            ("ngp1", "rs_ng3"): (0.3, 0.04),
            ("ngp2", "rs_ng1"): (0.2, 0.03),
            ("ngp2", "rs_ng3"): (0.6, 0.08),
        },
        sample_size=500,
    )
    b_dense_a2 = make_source(
        fx / "d_a2",
        "dense3",
        n_snps_a,
        [np3, probe(2, 405000, "ngp4")],
        {
            ("ngp3", "rs_ng1"): (0.4, 0.05),
            ("ngp3", "rs_ng2"): (0.5, 0.06),
            ("ngp4", "rs_ng3"): (0.3, 0.04),
            ("ngp4", "rs_ng1"): (0.2, 0.03),
            ("ngp4", "rs_ng2"): (0.1, 0.04),
        },
        sample_size=900,
    )
    b_sparse_b = make_source(
        fx / "s_b",
        "sparse3",
        n_snps_b,
        [np1, np3],
        {
            ("ngp1", "rs_ng1"): (0.33, 0.05),
            ("ngp1", "rs_ng4"): (0.44, 0.05),
            ("ngp3", "rs_ng2"): (0.2, 0.04),
            ("ngp3", "rs_ng4"): (0.5, 0.06),
        },
        sample_size=500,
    )
    b_sparse_b2 = make_source(
        fx / "s_b2",
        "sparse3",
        n_snps_b,
        [np1, np3],
        {
            ("ngp1", "rs_ng1"): (0.35, 0.05),
            ("ngp1", "rs_ng4"): (0.45, 0.05),
            ("ngp3", "rs_ng3"): (0.25, 0.05),
        },
        sample_size=900,
    )
    # Disjoint-probe sparse sources with identical large SNP set for --geno-uni low-density paths.
    u_snps20 = [snp(1, 700000 + 1000 * i, f"rs_un{i}") for i in range(20)]
    up_a, up_b = probe(1, 650000, "unp_a"), probe(1, 655000, "unp_b")
    u_sparse_a = make_source(
        fx / "u_s_a",
        "sparse3",
        u_snps20,
        [up_a],
        {("unp_a", "rs_un1"): (0.4, 0.05), ("unp_a", "rs_un2"): (0.5, 0.06)},
        sample_size=500,
    )
    u_sparse_b = make_source(
        fx / "u_s_b",
        "sparse3",
        u_snps20,
        [up_b],
        {("unp_b", "rs_un3"): (0.3, 0.05), ("unp_b", "rs_un4"): (0.2, 0.05)},
        sample_size=900,
    )
    u_dense_a = make_source(
        fx / "u_d_a",
        "dense3",
        n_snps_a,
        [up_a],
        {("unp_a", "rs_ng1"): (0.4, 0.05), ("unp_a", "rs_ng2"): (0.3, 0.04)},
        sample_size=500,
    )
    make_source(
        fx / "u_d_b",
        "dense3",
        n_snps_a,
        [up_b],
        {("unp_b", "rs_ng3"): (0.5, 0.06)},
        sample_size=900,
    )
    # Larger dense pair (N=4, 3 disjoint probes each) so computed density is 0.5 >= 0.4 for dbesd_uni.
    ud4_snps = [snp(2, 800000 + 10000 * i, f"rs_ud4_{i}") for i in range(4)]
    ud_pa = [probe(2, 790000 + 100 * i, f"udpa{i}") for i in range(3)]
    ud_pb = [probe(2, 795000 + 100 * i, f"udpb{i}") for i in range(3)]
    ud_cells_a = {(p["id"], s["id"]): (0.3, 0.05) for p in ud_pa for s in ud4_snps}
    ud_cells_b = {(p["id"], s["id"]): (0.4, 0.06) for p in ud_pb for s in ud4_snps}
    u_ss_dense_a = make_source(
        fx / "uss_d_a", "dense3", ud4_snps, ud_pa, ud_cells_a, sample_size=500
    )
    u_ss_dense_b = make_source(
        fx / "uss_d_b", "dense3", ud4_snps, ud_pb, ud_cells_b, sample_size=900
    )

    # Dedicated genouni ESI-size mismatch sources (A has 4 SNPs & 4 probes, B has 3 SNPs & low-bp probe).
    m_snps_a = [snp(3, 100000 + 1000 * i, f"rs_ms{i}") for i in range(4)]
    m_snps_b = m_snps_a[:3]
    m_pa1, m_pa2, m_pa3, m_pa4 = [
        probe(3, 500000 + 10000 * i, f"mspa{i}") for i in range(4)
    ]
    m_pb0 = probe(
        3, 10000, "mspb0"
    )  # lowest (chr,bp) -> probeinfo[0] comes from source B
    m_size_a = make_source(
        fx / "m_size_a",
        "dense3",
        m_snps_a,
        [m_pa1, m_pa2, m_pa3, m_pa4],
        {
            (p["id"], s["id"]): (0.3, 0.05)
            for p in (m_pa1, m_pa2, m_pa3, m_pa4)
            for s in m_snps_a
        },
    )
    m_size_b = make_source(
        fx / "m_size_b",
        "dense3",
        m_snps_b,
        [m_pb0],
        {("mspb0", s["id"]): (0.2, 0.04) for s in m_snps_b},
    )
    make_source(
        fx / "ms_s_a",
        "sparse3",
        u_snps20,
        [m_pa1],
        {("mspa0", "rs_un1"): (0.3, 0.05), ("mspa0", "rs_un2"): (0.4, 0.05)},
    )
    # 4-SNP sparse source A for sbesd_uni mismatch needs combine_esi count 4 while probeinfo[0] from B (3 SNPs):
    ms4_snps_a = m_snps_a
    ms4_a = make_source(
        fx / "ms4_a",
        "sparse3",
        ms4_snps_a,
        [m_pa1],
        {("mspa0", "rs_ms0"): (0.3, 0.05), ("mspa0", "rs_ms1"): (0.4, 0.05)},
    )
    ms3_b = make_source(
        fx / "ms3_b", "sparse3", m_snps_b, [m_pb0], {("mspb0", "rs_ms0"): (0.2, 0.04)}
    )

    def make_list(name, sources):
        p = neg_root / f"{name}.list"
        write_lines_simple(p, [str(s.prefix) for s in sources])
        return p

    def clone_for(name, src, fmt):
        src_prefix = Path(src.prefix if isinstance(src, Source) else src)
        dst = neg_root / "clones" / f"{name}_{src_prefix.name}"
        copy_triplet(src_prefix, dst)
        return dst

    cases = []  # (name, args_fn(out_prefix, neg_root), diagnostic_substrings, extra_stdout_markers)

    cases.append(
        (
            "missing_list_file",
            lambda out: [
                "--besd-flist",
                str(neg_root / "no_such.list"),
                "--out",
                str(out),
            ],
            ["can not open the file"],
            [],
        )
    )
    empty_list = neg_root / "empty.list"
    write_lines_simple(empty_list, [])
    cases.append(
        (
            "empty_list_file",
            lambda out: ["--besd-flist", str(empty_list), "--out", str(out)],
            ["No eqtl summary file list"],
            [],
        )
    )

    # Missing .esi file for a listed prefix.
    no_esi_prefix = neg_root / "no_esi_prefix"
    shutil.copy2(str(b_dense_a.prefix) + ".besd", str(no_esi_prefix) + ".besd")
    shutil.copy2(str(b_dense_a.prefix) + ".epi", str(no_esi_prefix) + ".epi")
    l_no_esi = make_list("no_esi", [type("P", (), {"prefix": no_esi_prefix})()])
    cases.append(
        (
            "missing_source_esi_file",
            lambda out, l=l_no_esi: ["--besd-flist", str(l), "--out", str(out)],
            ["can not open the file"],
            [],
        )
    )

    # Empty .esi in all sources -> No SNP to be included!
    empty_esi_prefixes = []
    for tag, src in (("ea", b_dense_a), ("eb", b_sparse_b)):
        p = clone_for("empty_esi", src, src.fmt)
        Path(str(p) + ".esi").write_text("", encoding="utf-8")
        empty_esi_prefixes.append(p)
    l_empty_esi = neg_root / "empty_esi.list"
    write_lines_simple(l_empty_esi, [str(p) for p in empty_esi_prefixes])
    cases.append(
        (
            "empty_esi_no_snp_exit",
            lambda out, l=l_empty_esi: ["--besd-flist", str(l), "--out", str(out)],
            ["ERROR: No SNP to be included!"],
            [],
        )
    )

    # Non-empty .esi, empty .epi -> No probe to be included!
    ep1 = clone_for("empty_epi1", b_dense_a, b_dense_a.fmt)
    Path(str(ep1) + ".epi").write_text("", encoding="utf-8")
    l_empty_epi = neg_root / "empty_epi.list"
    write_lines_simple(l_empty_epi, [str(ep1)])
    cases.append(
        (
            "empty_epi_no_probe_exit",
            lambda out, l=l_empty_epi: ["--besd-flist", str(l), "--out", str(out)],
            ["ERROR: No probe to be included!"],
            [],
        )
    )

    # Inconsistent SNP position across ESI files.
    p_snp_pos = clone_for("snp_pos", b_sparse_b, b_sparse_b.fmt)
    lines = Path(str(p_snp_pos) + ".esi").read_text().splitlines()
    cols = lines[0].split("\t")
    cols[3] = "999999"
    lines[0] = "\t".join(cols)
    write_lines_simple(Path(str(p_snp_pos) + ".esi"), lines)
    l_snp_pos = make_list(
        "snp_pos", [b_dense_a, type("P", (), {"prefix": p_snp_pos})()]
    )
    cases.append(
        (
            "snp_position_conflict_across_esi",
            lambda out, l=l_snp_pos: ["--besd-flist", str(l), "--out", str(out)],
            ["inconsistent position for the SNP"],
            [],
        )
    )

    # Inconsistent probe position across EPI files.
    p_prb_pos = clone_for("prb_pos", b_sparse_b, b_sparse_b.fmt)
    lines = Path(str(p_prb_pos) + ".epi").read_text().splitlines()
    cols = lines[0].split("\t")
    cols[3] = "555000"
    lines[0] = "\t".join(cols)
    write_lines_simple(Path(str(p_prb_pos) + ".epi"), lines)
    l_prb_pos = make_list(
        "prb_pos", [b_dense_a, type("P", (), {"prefix": p_prb_pos})()]
    )
    cases.append(
        (
            "probe_position_conflict_across_epi",
            lambda out, l=l_prb_pos: ["--besd-flist", str(l), "--out", str(out)],
            ["inconsistent position for the probe"],
            [],
        )
    )

    # Missing .besd file -> countNotNullNum fopen error.
    p_no_besd = neg_root / "no_besd_clone"
    shutil.copy2(str(b_dense_a.prefix) + ".esi", str(p_no_besd) + ".esi")
    shutil.copy2(str(b_dense_a.prefix) + ".epi", str(p_no_besd) + ".epi")
    l_no_besd = make_list("no_besd", [type("P", (), {"prefix": p_no_besd})()])
    cases.append(
        (
            "missing_besd_binary_count_not_null",
            lambda out, l=l_no_besd: ["--besd-flist", str(l), "--out", str(out)],
            ["Couldn't open file"],
            [],
        )
    )

    # Ruined dense header (-9 SNP count) detected by countNotNullNum.
    p_ruined = clone_for("ruined_hdr", b_dense_a, b_dense_a.fmt)
    patch_besd_header_int(p_ruined, 2, -9)
    l_ruined = make_list("ruined_hdr", [type("P", (), {"prefix": p_ruined})()])
    cases.append(
        (
            "dense_header_minus9_count_not_null",
            lambda out, l=l_ruined: ["--besd-flist", str(l), "--out", str(out)],
            ["ERROR: File is ruined"],
            [],
        )
    )

    # Allele mismatches on four separate code paths.
    p_bad_al = clone_for("bad_allele", b_sparse_b, b_sparse_b.fmt)
    lines = Path(str(p_bad_al) + ".esi").read_text().splitlines()
    cols = lines[0].split("\t")
    cols[4], cols[5] = "A", "C"  # incompatible with output (A,G)
    lines[0] = "\t".join(cols)
    write_lines_simple(Path(str(p_bad_al) + ".esi"), lines)
    bad_al_prefix = type("P", (), {"prefix": p_bad_al})()
    l_bad_al_dense = make_list("bad_al_dense", [b_dense_a, bad_al_prefix])
    cases.append(
        (
            "allele_mismatch_dbesd_nonuni",
            lambda out, l=l_bad_al_dense: [
                "--besd-flist",
                str(l),
                "--make-besd-dense",
                "--out",
                str(out),
            ],
            ["inconsistent allele pairs of SNP"],
            ["will be saved in dense format"],
        )
    )
    # Also unselected bad allele still rejected in full dense merge (contrast with scenario 9).
    neg_root / "far_bad_allele"
    far_snps_a = [
        snp(1, 50000, "rs_fb1", "A", "G", 0.2),
        snp(9, 9000000, "rs_fb_bad", "A", "C", 0.2),
    ]
    far_src_a = make_source(
        neg_root / "fixtures" / "far_a",
        "dense3",
        far_snps_a,
        [np1],
        {("ngp1", "rs_fb1"): (0.3, 0.05)},
        sample_size=500,
    )
    far_snps_b = [
        snp(9, 9000000, "rs_fb_bad", "A", "G", 0.2)
    ]  # swapped G? need (C,A) mismatch: set below
    far_snps_b = [
        snp(9, 9000000, "rs_fb_bad", "C", "T", 0.2),
        snp(1, 50000, "rs_fb1", "A", "G", 0.2),
    ]
    far_src_b = make_source(
        neg_root / "fixtures" / "far_b",
        "sparse3",
        far_snps_b,
        [np1],
        {("ngp1", "rs_fb_bad"): (0.5, 0.05)},
        sample_size=500,
    )
    l_far_bad_dense = make_list("far_bad_dense", [far_src_a, far_src_b])
    cases.append(
        (
            "allele_mismatch_dbesd_nonuni_unselected_snp",
            lambda out, l=l_far_bad_dense: [
                "--besd-flist",
                str(l),
                "--make-besd-dense",
                "--out",
                str(out),
            ],
            ["inconsistent allele pairs of SNP"],
            ["will be saved in dense format"],
        )
    )

    # sbesd_nonuni sparse allele check: first source defines (A,G) in output ESI, second
    # sparse source has incompatible (A,C) and is processed after it; low density -> sbesd.
    sp20_snps = [
        snp(6, 700000 + 5000 * i, f"rs_sp20_{i}", "A", "G", 0.25) for i in range(20)
    ]
    sp20_probes = [probe(6, 695000, "sp20_pa"), probe(6, 696000, "sp20_pb")]
    sp20_first = make_source(
        neg_root / "fixtures" / "sp20_first",
        "sparse3",
        sp20_snps,
        sp20_probes,
        {("sp20_pa", "rs_sp20_0"): (0.3, 0.05), ("sp20_pa", "rs_sp20_1"): (0.4, 0.05)},
        sample_size=500,
    )
    p_bad_sp = clone_for("bad_sp", sp20_first, "sparse3")
    lines = Path(str(p_bad_sp) + ".esi").read_text().splitlines()
    cols = lines[0].split("\t")
    cols[4], cols[5] = "A", "C"
    lines[0] = "\t".join(cols)
    write_lines_simple(Path(str(p_bad_sp) + ".esi"), lines)
    low_s_snps = [snp(6, 100000 + 10000 * i, f"rs_ls{i}") for i in range(10)]
    low_sp_probe = probe(6, 90000, "low_sp_p")
    low_sp_src = make_source(
        neg_root / "fixtures" / "low_sp_extra",
        "sparse3",
        low_s_snps,
        [low_sp_probe],
        {("low_sp_p", f"rs_ls{i}"): (0.3, 0.05) for i in range(3)},
    )
    l_bad_sp_sbesd = make_list(
        "bad_sp_sbesd", [sp20_first, type("P", (), {"prefix": p_bad_sp})()]
    )
    cases.append(
        (
            "allele_mismatch_sbesd_nonuni_sparse_branch",
            lambda out, l=l_bad_sp_sbesd: [
                "--besd-flist",
                str(l),
                "--make-besd-dense",
                "--out",
                str(out),
            ],
            ["does not pass the allele check"],
            ["will be saved in sparse format"],
        )
    )

    # sbesd_nonuni dense allele check: first source defines (A,G), second dense source (A,C), low density.
    p_bad_dn = clone_for("bad_dn", b_dense_a, b_dense_a.fmt)
    lines = Path(str(p_bad_dn) + ".esi").read_text().splitlines()
    cols = lines[0].split("\t")
    cols[4], cols[5] = "A", "C"
    lines[0] = "\t".join(cols)
    write_lines_simple(Path(str(p_bad_dn) + ".esi"), lines)
    l_bad_dn_sbesd = make_list(
        "bad_dn_sbesd", [b_dense_a, type("P", (), {"prefix": p_bad_dn})(), low_sp_src]
    )
    cases.append(
        (
            "allele_mismatch_sbesd_nonuni_dense_branch",
            lambda out, l=l_bad_dn_sbesd: [
                "--besd-flist",
                str(l),
                "--make-besd-dense",
                "--out",
                str(out),
            ],
            ["does not pass the allele check"],
            ["will be saved in sparse format"],
        )
    )

    # slct_nonuni selected SNP allele mismatch: dense source 2 supplies only rs_ng4 (not
    # present in source 1's ngp1 row) with incompatible (A,C) alleles -> selected via cis.
    b_dense_bad_slct = make_source(
        fx / "dense_bad_slct",
        "dense3",
        [snp(1, 130000, "rs_ng4", "A", "C", 0.25)],
        [np1],
        {("ngp1", "rs_ng4"): (0.5, 0.05)},
        sample_size=500,
    )
    # Change its single SNP alleles to (A,C) whereas source 1's ESI for rs_ng4 has (T,C):
    # output ESI for rs_ng4 comes from source 2 itself (first occurrence of rs_ng4!). Put
    # rs_ng4 in source 1's ESI first with (T,C) and no value, so output ESI keeps (T,C).
    b_dense_ng4_esi = make_source(
        fx / "dense_ng4_esi",
        "dense3",
        [n_snps_a[0], n_snps_b[3]],
        [np1],
        {("ngp1", "rs_ng1"): (0.4, 0.05)},
        sample_size=500,
    )
    l_bad_al_slct = make_list("bad_al_slct", [b_dense_ng4_esi, b_dense_bad_slct])
    cases.append(
        (
            "allele_mismatch_slct_nonuni_selected",
            lambda out, l=l_bad_al_slct: [
                "--besd-flist",
                str(l),
                "--cis-wind",
                "2000",
                "--out",
                str(out),
            ],
            ["inconsistent allele pairs of SNP"],
            [],
        )
    )
    cases.append(
        (
            "allele_mismatch_slct_with_trans_thresholds",
            lambda out, l=l_bad_al_slct: [
                "--besd-flist",
                str(l),
                "--cis-wind",
                "200",
                "--trans-wind",
                "50",
                "--peqtl-trans",
                "0.001",
                "--peqtl-other",
                "0.01",
                "--out",
                str(out),
            ],
            ["inconsistent allele pairs of SNP"],
            [],
        )
    )

    # Sample-size conflicts across all six overloads (+ conflict not masked by --add-n).
    cases.append(
        (
            "ss_conflict_dbesd_nonuni",
            lambda out: [
                "--besd-flist",
                str(make_list("ssc_dnu", [b_dense_a, b_dense_a2])),
                "--make-besd-dense",
                "--out",
                str(out),
            ],
            ["different sample sizes"],
            ["will be saved in dense format"],
        )
    )
    cases.append(
        (
            "ss_conflict_dbesd_uni",
            lambda out: [
                "--besd-flist",
                str(make_list("ssc_du", [u_ss_dense_a, u_ss_dense_b])),
                "--make-besd-dense",
                "--geno-uni",
                "--out",
                str(out),
            ],
            ["different sample sizes"],
            ["will be saved in dense format"],
        )
    )
    cases.append(
        (
            "ss_conflict_sbesd_nonuni",
            lambda out: [
                "--besd-flist",
                str(make_list("ssc_snu", [u_sparse_a, u_sparse_b])),
                "--make-besd-dense",
                "--out",
                str(out),
            ],
            ["different sample sizes"],
            ["will be saved in sparse format"],
        )
    )
    cases.append(
        (
            "ss_conflict_sbesd_uni",
            lambda out: [
                "--besd-flist",
                str(make_list("ssc_su", [u_sparse_a, u_sparse_b])),
                "--make-besd-dense",
                "--geno-uni",
                "--out",
                str(out),
            ],
            ["different sample sizes"],
            ["will be saved in sparse format"],
        )
    )
    cases.append(
        (
            "ss_conflict_slct_nonuni",
            lambda out: [
                "--besd-flist",
                str(make_list("ssc_lnu", [b_dense_a, b_dense_a2])),
                "--out",
                str(out),
            ],
            ["different sample sizes"],
            [],
        )
    )
    cases.append(
        (
            "ss_conflict_slct_uni",
            lambda out: [
                "--besd-flist",
                str(make_list("ssc_lu", [u_sparse_a, u_sparse_b])),
                "--geno-uni",
                "--out",
                str(out),
            ],
            ["different sample sizes"],
            [],
        )
    )
    cases.append(
        (
            "ss_conflict_not_masked_by_addn",
            lambda out: [
                "--besd-flist",
                str(make_list("ssc_addn", [b_sparse_b, b_sparse_b2])),
                "--add-n",
                "777",
                "--out",
                str(out),
            ],
            ["different sample sizes"],
            [],
        )
    )

    # --geno-uni duplicate probe rejections on three save overloads.
    make_source(
        neg_root / "fixtures" / "dup_a",
        "sparse3",
        n_snps_a,
        [np1],
        {("ngp1", "rs_ng1"): (0.4, 0.05), ("ngp1", "rs_ng2"): (0.3, 0.05)},
    )
    make_source(
        neg_root / "fixtures" / "dup_b",
        "sparse3",
        n_snps_a,
        [np1],
        {("ngp1", "rs_ng3"): (0.5, 0.05), ("ngp1", "rs_ng2"): (0.2, 0.04)},
    )
    dup_dense_a = make_source(
        neg_root / "fixtures" / "dup_da",
        "dense3",
        n_snps_a,
        [np1],
        {("ngp1", "rs_ng1"): (0.4, 0.05), ("ngp1", "rs_ng2"): (0.3, 0.05)},
    )
    dup_dense_b = make_source(
        neg_root / "fixtures" / "dup_db",
        "dense3",
        n_snps_a,
        [np1],
        {("ngp1", "rs_ng1"): (0.5, 0.05)},
    )
    l_dup_d = make_list("dup_dbesd", [dup_dense_a, dup_dense_b])
    cases.append(
        (
            "geno_uni_duplicate_probe_dbesd",
            lambda out, l=l_dup_d: [
                "--besd-flist",
                str(l),
                "--geno-uni",
                "--make-besd-dense",
                "--out",
                str(out),
            ],
            ["is found in 2 BESD files"],
            ["will be saved in dense format"],
        )
    )
    u_dup_snps = [snp(1, 700000 + 5000 * i, f"rs_ud{i}") for i in range(20)]
    u_dup_a = make_source(
        neg_root / "fixtures" / "ud_a",
        "sparse3",
        u_dup_snps,
        [np1],
        {("ngp1", "rs_ud0"): (0.4, 0.05), ("ngp1", "rs_ud1"): (0.3, 0.05)},
    )
    u_dup_b = make_source(
        neg_root / "fixtures" / "ud_b",
        "sparse3",
        u_dup_snps,
        [np1],
        {("ngp1", "rs_ud2"): (0.5, 0.05)},
    )
    l_dup_s = make_list("dup_sbesd", [u_dup_a, u_dup_b])
    cases.append(
        (
            "geno_uni_duplicate_probe_sbesd_sparse",
            lambda out, l=l_dup_s: [
                "--besd-flist",
                str(l),
                "--geno-uni",
                "--make-besd-dense",
                "--out",
                str(out),
            ],
            ["is found in 2 BESD files"],
            ["will be saved in sparse format"],
        )
    )
    # Dense duplicate probe inside sbesd_uni dense branch (lines 1359) and slct_uni dense branch (line 2015).
    dilute_snps = [snp(7, 100000 + 20000 * i, f"rs_dil{i}") for i in range(100)]
    dilute_probes = [probe(7, 50000 + 500 * i, f"dilp{i}") for i in range(20)]
    diluter = make_source(
        neg_root / "fixtures" / "diluter",
        "sparse3",
        dilute_snps,
        dilute_probes,
        {(p["id"], f"rs_dil{pi}"): (0.3, 0.05) for pi, p in enumerate(dilute_probes)},
    )
    u_dup_dn_a = make_source(
        neg_root / "fixtures" / "ud_da",
        "dense3",
        u_dup_snps,
        [np1],
        {("ngp1", f"rs_ud{i}"): (0.4, 0.05) for i in range(20)},
    )
    u_dup_dn_b = make_source(
        neg_root / "fixtures" / "ud_db",
        "dense3",
        u_dup_snps,
        [np1],
        {("ngp1", "rs_ud5"): (0.5, 0.05)},
    )
    l_dup_sd = make_list("dup_sbesd_dense", [u_dup_dn_a, u_dup_dn_b, diluter])
    cases.append(
        (
            "geno_uni_duplicate_probe_sbesd_dense",
            lambda out, l=l_dup_sd: [
                "--besd-flist",
                str(l),
                "--geno-uni",
                "--make-besd-dense",
                "--out",
                str(out),
            ],
            ["is found in 2 BESD files"],
            ["will be saved in sparse format"],
        )
    )
    cases.append(
        (
            "geno_uni_duplicate_probe_slct",
            lambda out, l=l_dup_s: [
                "--besd-flist",
                str(l),
                "--geno-uni",
                "--out",
                str(out),
            ],
            ["is found in 2 BESD files"],
            [],
        )
    )
    l_dup_sd_slct = make_list("dup_slct_dense", [u_dup_dn_a, u_dup_dn_b])
    cases.append(
        (
            "geno_uni_duplicate_probe_slct_dense",
            lambda out, l=l_dup_sd_slct: [
                "--besd-flist",
                str(l),
                "--geno-uni",
                "--out",
                str(out),
            ],
            ["is found in 2 BESD files"],
            [],
        )
    )

    # --geno-uni ESI SNP count mismatch against probeinfo[0] source ESI.
    l_ms_d = make_list("ms_dbesd", [m_size_a, m_size_b])
    cases.append(
        (
            "geno_uni_esi_snp_count_mismatch_dbesd",
            lambda out, l=l_ms_d: [
                "--besd-flist",
                str(l),
                "--geno-uni",
                "--make-besd-dense",
                "--out",
                str(out),
            ],
            ["the SNPs in the .esi files are not consistent"],
            ["will be saved in dense format"],
        )
    )
    l_ms_s = make_list("ms_sbesd", [ms4_a, ms3_b])
    cases.append(
        (
            "geno_uni_esi_snp_count_mismatch_sbesd",
            lambda out, l=l_ms_s: [
                "--besd-flist",
                str(l),
                "--geno-uni",
                "--make-besd-dense",
                "--out",
                str(out),
            ],
            ["The SNPs in your .esi files are not in consistency"],
            ["will be saved in sparse format"],
        )
    )

    # Direct-reader header consistency checks (SNP count and probe count fields).
    # Use equal sample sizes so ssck check passes and count checks are reached.
    u_dense_eq = make_source(
        fx / "u_dense_eq",
        "dense3",
        n_snps_a,
        [up_b],
        {("unp_b", "rs_ng3"): (0.5, 0.06)},
        sample_size=500,
    )
    hdr_mut_a = clone_for("hdr_mut", u_dense_a, "dense3")
    patch_besd_header_int(hdr_mut_a, 2, len(n_snps_a) + 5)
    l_hdr_snp = make_list(
        "hdr_snp", [u_dense_eq, type("P", (), {"prefix": hdr_mut_a})()]
    )
    cases.append(
        (
            "direct_reader_besd_esi_snp_count_mismatch",
            lambda out, l=l_hdr_snp: [
                "--besd-flist",
                str(l),
                "--geno-uni",
                "--out",
                str(out),
            ],
            ["The SNPs in your .esi file are not in consistency"],
            [],
        )
    )
    hdr_mut_b = clone_for("hdr_mut_p", u_dense_a, "dense3")
    patch_besd_header_int(hdr_mut_b, 3, 1 + 5)
    l_hdr_prb = make_list(
        "hdr_prb", [u_dense_eq, type("P", (), {"prefix": hdr_mut_b})()]
    )
    cases.append(
        (
            "direct_reader_besd_epi_probe_count_mismatch",
            lambda out, l=l_hdr_prb: [
                "--besd-flist",
                str(l),
                "--geno-uni",
                "--out",
                str(out),
            ],
            ["The probes in your .epi file are not in consistency"],
            [],
        )
    )

    # Old sparse 0x40000000 rejected by direct readers after countNotNullNum counts it.
    old_s3f = make_source(
        neg_root / "fixtures" / "old_3f_src",
        "sparse3f",
        u_snps20,
        [up_a],
        {("unp_a", "rs_un1"): (0.4, 0.05), ("unp_a", "rs_un2"): (0.5, 0.06)},
    )
    p_old = clone_for("old_sparse", old_s3f, "sparse3f")
    data_old = bytearray(Path(str(p_old) + ".besd").read_bytes())
    struct.pack_into("=I", data_old, 0, OLD_SPARSE_TYPE)
    Path(str(p_old) + ".besd").write_bytes(data_old)
    old_prefix_obj = type("P", (), {"prefix": p_old})()
    other_u_dense = make_source(
        neg_root / "fixtures" / "old_comp_d",
        "dense3",
        u_snps20,
        [up_b],
        {("unp_b", f"rs_un{i}"): (0.4, 0.05) for i in range(20)},
        sample_size=-9,
    )
    l_old_uni = make_list("old_uni", [other_u_dense, old_prefix_obj])
    cases.append(
        (
            "old_sparse_0x40000000_rejected_sbesd_uni",
            lambda out, l=l_old_uni: [
                "--besd-flist",
                str(l),
                "--geno-uni",
                "--make-besd-dense",
                "--out",
                str(out),
            ],
            ["Your file is in the old sparse format"],
            ["will be saved in sparse format"],
        )
    )
    cases.append(
        (
            "old_sparse_0x40000000_rejected_slct_uni",
            lambda out, l=l_old_uni: [
                "--besd-flist",
                str(l),
                "--geno-uni",
                "--out",
                str(out),
            ],
            ["Your file is in the old sparse format"],
            [],
        )
    )
    # Non-genouni sbesd_nonuni sparse-format rejection via 0x40000000 source first.
    l_old_nonuni = make_list("old_nonuni", [old_prefix_obj, low_sp_src])
    cases.append(
        (
            "old_sparse_0x40000000_rejected_sbesd_nonuni",
            lambda out, l=l_old_nonuni: [
                "--besd-flist",
                str(l),
                "--make-besd-dense",
                "--out",
                str(out),
            ],
            ["Your file is in the old sparse format"],
            ["will be saved in sparse format"],
        )
    )
    # Legacy float-header 0x3f800000 also rejected by direct reader in slct_uni.
    legacy_u = make_source(
        neg_root / "fixtures" / "leg_u",
        "legacy_s",
        u_snps20,
        [probe(5, 50000, "leg_up")],
        {("leg_up", "rs_un1"): (0.4, 0.05)},
    )
    l_leg_uni = make_list("leg_uni", [legacy_u, u_sparse_b])
    cases.append(
        (
            "legacy_float_sparse_rejected_slct_uni",
            lambda out, l=l_leg_uni: [
                "--besd-flist",
                str(l),
                "--geno-uni",
                "--out",
                str(out),
            ],
            ["Your file is in the old sparse format"],
            [],
        )
    )

    # 3F wrong file byte size in slct_uni size check.
    p_bad_size = clone_for("bad_3f_size", s12f_fixture_for_neg(neg_root), "sparse3f")
    with open(str(p_bad_size) + ".besd", "ab") as fh:
        fh.write(b"\x00\x00\x00\x00")
    l_bad_size = make_list("bad_3f_size", [type("P", (), {"prefix": p_bad_size})()])
    cases.append(
        (
            "sparse3f_wrong_file_size_slct_uni",
            lambda out, l=l_bad_size: [
                "--besd-flist",
                str(l),
                "--geno-uni",
                "--out",
                str(out),
            ],
            ["wrong value number. File"],
            [],
        )
    )

    # Output fopen/ofstream failure branches (pre-created directories at output paths).
    l_ok = make_list("ok_base", [b_dense_a])
    l_ok_two = make_list("ok_base2", [b_dense_a, b_sparse_b])
    cases.append(
        (
            "epi_ofstream_open_failure",
            lambda out, l=l_ok: ["--besd-flist", str(l), "--out", str(out)],
            ["Error: can not open the EPI file"],
            [],
            lambda out: Path(str(out) + ".epi").mkdir(),
        )
    )
    cases.append(
        (
            "esi_ofstream_open_failure",
            lambda out, l=l_ok: ["--besd-flist", str(l), "--out", str(out)],
            ["Error: can not open the ESI file"],
            [],
            lambda out: Path(str(out) + ".esi").mkdir(),
        )
    )
    cases.append(
        (
            "besd_fopen_open_failure_slct",
            lambda out, l=l_ok: ["--besd-flist", str(l), "--out", str(out)],
            ["ERROR: failed to open file"],
            [],
            lambda out: Path(str(out) + ".besd").mkdir(),
        )
    )
    cases.append(
        (
            "summary_fopen_open_failure_slct_nonuni",
            lambda out, l=l_ok_two: ["--besd-flist", str(l), "--out", str(out)],
            ["Error: Failed to open log file."],
            [],
            lambda out: Path(str(out) + ".summary").mkdir(),
        )
    )

    # -----------------------------------------------------------------------
    # Parameterized negative matrix covering per-overload header/size/fopen/branch arms
    # -----------------------------------------------------------------------

    def count_not_null_files(prefixes):
        total = 0
        for p in prefixes:
            data = Path(str(p) + ".besd").read_bytes()
            ftype = struct.unpack_from("=I", data, 0)[0]
            valnum = 0
            if ftype in (SPARSE_FILE_TYPE_3F, OLD_SPARSE_TYPE):
                valnum = struct.unpack_from("=Q", data, 4)[0]
            elif ftype == SPARSE_FILE_TYPE_3:
                valnum = struct.unpack_from("=Q", data, 64)[0]
            elif ftype == LEGACY_SPARSE_FLOAT:
                valnum = int(struct.unpack_from("=f", data, 4)[0])
            elif ftype == DENSE_FILE_TYPE_1:
                off = 4
                while off + 4 <= len(data):
                    if abs(struct.unpack_from("=f", data, off)[0] + 9.0) > 1e-6:
                        valnum += 1
                    off += 4
            elif ftype == DENSE_FILE_TYPE_3:
                h = struct.unpack_from("=16i", data, 0)
                valnum = h[2] * h[3]
            total += valnum >> 1
        return total

    def predict_route(prefixes, save_dense_flag, genouni):
        if not save_dense_flag:
            return "slct"
        snp_ids = set()
        prb_ids = set()
        first_snps = None
        for i, p in enumerate(prefixes):
            srows = [l for l in Path(str(p) + ".esi").read_text().splitlines() if l]
            prows = [l for l in Path(str(p) + ".epi").read_text().splitlines() if l]
            if i == 0:
                first_snps = len(srows)
            for l in srows:
                snp_ids.add(l.split("\t")[1])
            for l in prows:
                prb_ids.add(l.split("\t")[1])
        n_out = first_snps if genouni else len(snp_ids)
        denom = n_out * len(prb_ids)
        count = count_not_null_files(prefixes)
        sp = count / denom if denom else 0.0
        if sp >= 0.4:
            return "dbesd"
        return "sbesd"

    def add_checked_case(
        name,
        prefixes,
        extra_args,
        save_dense_flag,
        genouni,
        needles,
        expected_route,
        fopen_target=None,
    ):
        list_path = make_list(
            name, [type("P", (), {"prefix": Path(p)})() for p in prefixes]
        )
        route = predict_route(prefixes, save_dense_flag, genouni)
        if route != expected_route:
            raise AssertionError(
                f"Negative case {name} sized for {expected_route} but model predicts {route}"
            )
        base_args = ["--besd-flist", str(list_path), *extra_args]

        def args_fn(out, a=base_args):
            return [*a, "--out", str(out)]

        markers = []
        if save_dense_flag and expected_route in ("dbesd", "sbesd"):
            markers.append(
                "will be saved in dense format"
                if expected_route == "dbesd"
                else "will be saved in sparse format"
            )
        if fopen_target is not None:
            pre = fopen_target
            cases.append((name, args_fn, needles, markers, pre))
        else:
            cases.append((name, args_fn, needles, markers))

    # Output fopen failures on each remaining save overload + slct_uni summary fopen.
    f6_snps = [snp(1, 100000 + 5000 * i, f"rs_f6_{i}", "A", "G", 0.2) for i in range(6)]
    full_d_a = make_source(
        fx / "fd_a",
        "dense3",
        f6_snps,
        [np1],
        {("ngp1", s["id"]): (0.3, 0.05) for s in f6_snps},
        sample_size=-9,
    )
    full_d_b = make_source(
        fx / "fd_b",
        "dense3",
        f6_snps,
        [np2],
        {("ngp2", s["id"]): (0.4, 0.05) for s in f6_snps},
        sample_size=-9,
    )
    sp_low_a = make_source(
        fx / "spl_a",
        "sparse3",
        u_snps20,
        [probe(1, 60000, "spl_pa")],
        {("spl_pa", "rs_un1"): (0.3, 0.05)},
        sample_size=-9,
    )
    sp_low_b = make_source(
        fx / "spl_b",
        "sparse3",
        u_snps20,
        [probe(1, 61000, "spl_pb")],
        {("spl_pb", "rs_un2"): (0.4, 0.05)},
        sample_size=-9,
    )

    add_checked_case(
        "fopen_besd_fail_dbesd_nonuni",
        [full_d_a.prefix, full_d_b.prefix],
        ["--make-besd-dense"],
        True,
        False,
        ["ERROR: failed to open file"],
        "dbesd",
        lambda out: Path(str(out) + ".besd").mkdir(),
    )
    add_checked_case(
        "fopen_besd_fail_dbesd_uni",
        [full_d_a.prefix, full_d_b.prefix],
        ["--make-besd-dense", "--geno-uni"],
        True,
        True,
        ["ERROR: failed to open file"],
        "dbesd",
        lambda out: Path(str(out) + ".besd").mkdir(),
    )
    add_checked_case(
        "fopen_besd_fail_sbesd_nonuni",
        [sp_low_a.prefix, sp_low_b.prefix],
        ["--make-besd-dense"],
        True,
        False,
        ["ERROR: failed to open file"],
        "sbesd",
        lambda out: Path(str(out) + ".besd").mkdir(),
    )
    add_checked_case(
        "fopen_besd_fail_sbesd_uni",
        [sp_low_a.prefix, sp_low_b.prefix],
        ["--make-besd-dense", "--geno-uni"],
        True,
        True,
        ["ERROR: failed to open file"],
        "sbesd",
        lambda out: Path(str(out) + ".besd").mkdir(),
    )
    add_checked_case(
        "fopen_besd_fail_slct_uni",
        [sp_low_a.prefix],
        ["--geno-uni"],
        False,
        True,
        ["ERROR: failed to open file"],
        "slct",
        lambda out: Path(str(out) + ".besd").mkdir(),
    )
    add_checked_case(
        "fopen_summary_fail_slct_uni",
        [sp_low_a.prefix],
        ["--geno-uni"],
        False,
        True,
        ["Error: Failed to open log file."],
        "slct",
        lambda out: Path(str(out) + ".summary").mkdir(),
    )

    # Sample-size conflicts in specific sparse/dense header branches not hit earlier.
    make_source(
        fx / "ss_sp_a",
        "sparse3",
        n_snps_a,
        [np1, probe(1, 205000, "ss_sp_pa2")],
        {
            ("ngp1", "rs_ng1"): (0.3, 0.05),
            ("ngp1", "rs_ng2"): (0.4, 0.05),
            ("ss_sp_pa2", "rs_ng3"): (0.5, 0.05),
        },
        sample_size=500,
    )
    # High-density sparse pair for dbesd_uni sparse ss conflict (2 probes per source, disjoint).
    hssp_a = make_source(
        fx / "hssp_a",
        "sparse3",
        u_snps20,
        [probe(1, 600000, "hsp_a1"), probe(1, 601000, "hsp_a2")],
        {
            (p, f"rs_un{i}"): (0.4, 0.05)
            for p in ("hsp_a1", "hsp_a2")
            for i in range(10)
        },
        sample_size=500,
    )
    hssp_b = make_source(
        fx / "hssp_b",
        "sparse3",
        u_snps20,
        [probe(1, 610000, "hsp_b1"), probe(1, 611000, "hsp_b2")],
        {
            (p, f"rs_un{i}"): (0.4, 0.05)
            for p in ("hsp_b1", "hsp_b2")
            for i in range(10)
        },
        sample_size=900,
    )
    add_checked_case(
        "ss_conflict_dbesd_uni_sparse_branch",
        [hssp_a.prefix, hssp_b.prefix],
        ["--make-besd-dense", "--geno-uni"],
        True,
        True,
        ["different sample sizes"],
        "dbesd",
    )

    # Low-density dense pairs for sbesd_uni/slct_uni/sbesd_nonuni dense ssck conflict branches.
    dn_conf_a = make_source(
        fx / "dnc_a",
        "dense3",
        u_snps20,
        [probe(2, 1000 * (i + 1), f"dnca{i}") for i in range(4)],
        {("dnca0", "rs_un1"): (0.3, 0.05)},
        sample_size=500,
    )
    dn_conf_b = make_source(
        fx / "dnc_b",
        "dense3",
        u_snps20,
        [probe(2, 1000 * (i + 10), f"dncb{i}") for i in range(4)],
        {("dncb0", "rs_un2"): (0.4, 0.05)},
        sample_size=900,
    )
    # Ensure disjoint probe IDs between dn_conf_a and dn_conf_b (they are dnca0..3 vs dncb0..3).
    add_checked_case(
        "ss_conflict_sbesd_uni_dense_branch",
        [dn_conf_a.prefix, dn_conf_b.prefix, diluter.prefix],
        ["--make-besd-dense", "--geno-uni"],
        True,
        True,
        ["different sample sizes"],
        "sbesd",
    )
    add_checked_case(
        "ss_conflict_slct_uni_dense_branch",
        [dn_conf_a.prefix, dn_conf_b.prefix],
        ["--geno-uni"],
        False,
        True,
        ["different sample sizes"],
        "slct",
    )
    add_checked_case(
        "ss_conflict_sbesd_nonuni_dense_branch",
        [dn_conf_a.prefix, dn_conf_b.prefix, diluter.prefix],
        ["--make-besd-dense"],
        True,
        False,
        ["different sample sizes"],
        "sbesd",
    )

    # Header SNP/probe count mismatch on sparse3 and dense3 for each direct reader overload.
    hdr_sp_a = make_source(
        fx / "hsp_a",
        "sparse3",
        n_snps_a,
        [np1],
        {("ngp1", "rs_ng1"): (0.3, 0.05)},
        sample_size=-9,
    )
    hdr_sp_b = make_source(
        fx / "hsp_b",
        "sparse3",
        n_snps_a,
        [np2],
        {("ngp2", "rs_ng2"): (0.4, 0.05)},
        sample_size=-9,
    )
    make_source(
        fx / "hdn_a",
        "dense3",
        n_snps_a,
        [np1],
        {("ngp1", "rs_ng1"): (0.3, 0.05)},
        sample_size=-9,
    )
    make_source(
        fx / "hdn_b",
        "dense3",
        n_snps_a,
        [np2],
        {("ngp2", "rs_ng2"): (0.4, 0.05)},
        sample_size=-9,
    )

    # Full-fill sources for dbesd route (N=4, P=2, probes disjoint? share probes via non-geno or high fill sparse).
    make_source(
        fx / "hfsp_a",
        "sparse3",
        n_snps_a,
        [np1, np2],
        {(p, s["id"]): (0.3, 0.05) for p in ("ngp1", "ngp2") for s in n_snps_a},
    )
    make_source(
        fx / "hfsp_b",
        "sparse3",
        n_snps_a,
        [np1, np2],
        {(p, s["id"]): (0.4, 0.06) for p in ("ngp1", "ngp2") for s in n_snps_a},
    )
    # Use sparse3 sources with different probe sets to keep genouni duplicate-probe check from firing first:
    # For dbesd_uni negative header tests probes must be disjoint across sources (else dup-probe check runs inside loop AFTER header checks? Header checks at top of file loop before inner probe loop -> dup check inside probe loop AFTER header check! Verify: header checks lines 450-462 precede for(p:l.pid) probe loop at 500 -> header check fires first even with shared probes? combine_epi besdpath.size()>1 check is INSIDE probe loop -> file header check comes first! Still keep probes disjoint to be safe; use 4 probes per source -> N=4,P=8 -> sparse count nnz 16 each? Use N=4, P=4 disjoint probes per source with all 4 SNPs filled per probe -> count 16 each = 32; N_out=4, P_out=8 -> denom=32 -> sparsity 1.0.)
    db_sp_a = make_source(
        fx / "dbsp_a",
        "sparse3",
        n_snps_a,
        [probe(3, 10000 * (i + 1), f"dbspa{i}") for i in range(4)],
        {(f"dbspa{i}", s["id"]): (0.3, 0.05) for i in range(4) for s in n_snps_a},
    )
    db_sp_b = make_source(
        fx / "dbsp_b",
        "sparse3",
        n_snps_a,
        [probe(3, 10000 * (i + 10), f"dbspb{i}") for i in range(4)],
        {(f"dbspb{i}", s["id"]): (0.3, 0.05) for i in range(4) for s in n_snps_a},
    )
    db_dn_a = make_source(
        fx / "dbdn_a",
        "dense3",
        n_snps_a,
        [probe(3, 10000 * (i + 20), f"dbdna{i}") for i in range(4)],
        {(f"dbdna{i}", s["id"]): (0.3, 0.05) for i in range(4) for s in n_snps_a},
    )
    db_dn_b = make_source(
        fx / "dbdn_b",
        "dense3",
        n_snps_a,
        [probe(3, 10000 * (i + 30), f"dbndb{i}") for i in range(4)],
        {(f"dbndb{i}", s["id"]): (0.3, 0.05) for i in range(4) for s in n_snps_a},
    )

    header_jobs = [
        (
            "dbesd_uni_sp",
            [db_sp_a, db_sp_b],
            ["--make-besd-dense", "--geno-uni"],
            True,
            True,
            "dbesd",
            True,
        ),
        (
            "dbesd_uni_dn",
            [db_dn_a, db_dn_b],
            ["--make-besd-dense", "--geno-uni"],
            True,
            True,
            "dbesd",
            False,
        ),
        (
            "sbesd_nonuni_sp",
            [hdr_sp_a, hdr_sp_b],
            ["--make-besd-dense"],
            True,
            False,
            "sbesd",
            False,
        ),
        (
            "sbesd_nonuni_dn",
            [dn_conf_a, dn_conf_b, diluter],
            ["--make-besd-dense"],
            True,
            False,
            "sbesd",
            False,
        ),
        (
            "sbesd_uni_sp",
            [hdr_sp_a, hdr_sp_b],
            ["--make-besd-dense", "--geno-uni"],
            True,
            True,
            "sbesd",
            True,
        ),
        (
            "sbesd_uni_dn",
            [dn_conf_a, dn_conf_b, diluter],
            ["--make-besd-dense", "--geno-uni"],
            True,
            True,
            "sbesd",
            False,
        ),
        (
            "slct_uni_sp",
            [hdr_sp_a, hdr_sp_b],
            ["--geno-uni"],
            False,
            True,
            "slct",
            True,
        ),
        (
            "slct_uni_dn",
            [dn_conf_a, dn_conf_b],
            ["--geno-uni"],
            False,
            True,
            "slct",
            False,
        ),
    ]
    for label, src_pair, extra, save_d, uni, route, is_sp3 in header_jobs:
        for word_idx, needle, tag in (
            (2, "The SNPs in your .esi file are not in consistency", "snp_count"),
            (3, "The probes in your .epi file are not in consistency", "probe_count"),
        ):
            bad_pref = clone_for(f"{label}_{tag}", src_pair[1].prefix, "any")
            orig_h = struct.unpack_from(
                "=16i", Path(str(bad_pref) + ".besd").read_bytes(), 0
            )
            patch_besd_header_int(bad_pref, word_idx, int(orig_h[word_idx]) + 5)
            # ssck in dbesd_uni sources default -9 so fine; pair sources used have -9 or matching? db_sp have -9, dn_conf has 500 vs 900 -> ssck conflict precedes header check!
            # For dn_conf sources used above set both header ss to -9 in clone AND companion clone to avoid ss conflict:
            comp_pref = clone_for(f"{label}_comp", src_pair[0].prefix, "any")
            patch_besd_header_int(bad_pref, 1, -9)
            patch_besd_header_int(comp_pref, 1, -9)
            rest_prefixes = [s.prefix for s in src_pair[2:]]
            add_checked_case(
                f"hdr_{label}_{tag}",
                [comp_pref, bad_pref, *rest_prefixes],
                extra,
                save_d,
                uni,
                [needle],
                route,
            )

    # Size corruption (+4 bytes) on second source for type 3 and 3F across direct readers.
    size_pairs = {
        "type3": make_source(
            fx / "sz_t3_b",
            "sparse3",
            n_snps_a,
            [np2],
            {("ngp2", "rs_ng2"): (0.4, 0.05)},
            sample_size=-9,
        ),
        "type3f": make_source(
            fx / "sz_3f_b",
            "sparse3f",
            n_snps_a,
            [np2],
            {("ngp2", "rs_ng2"): (0.4, 0.05)},
            sample_size=-9,
        ),
    }
    # First-source companions per route/uniformity:
    t3_first_nonuni = make_source(
        fx / "sz_t3_a",
        "sparse3",
        n_snps_a,
        [np1],
        {("ngp1", "rs_ng1"): (0.3, 0.05)},
        sample_size=-9,
    )
    t3f_first_nonuni = make_source(
        fx / "sz_3f_a",
        "sparse3f",
        n_snps_a,
        [np1],
        {("ngp1", "rs_ng1"): (0.3, 0.05)},
        sample_size=-9,
    )
    # For dbesd size tests need high density and non-dup probes for genouni: use 4-probe sources with full sparse fill.
    size_high_a = make_source(
        fx / "szh_a",
        "sparse3",
        n_snps_a,
        [probe(4, 10000 * (i + 1), f"sza{i}") for i in range(4)],
        {(f"sza{i}", s["id"]): (0.3, 0.05) for i in range(4) for s in n_snps_a},
    )
    size_high_3f_b = make_source(
        fx / "szh_3fb",
        "sparse3f",
        n_snps_a,
        [probe(4, 10000 * (i + 10), f"szb{i}") for i in range(4)],
        {(f"szb{i}", s["id"]): (0.3, 0.05) for i in range(4) for s in n_snps_a},
    )
    size_high_3_b = make_source(
        fx / "szh_3b",
        "sparse3",
        n_snps_a,
        [probe(4, 10000 * (i + 20), f"szc{i}") for i in range(4)],
        {(f"szc{i}", s["id"]): (0.3, 0.05) for i in range(4) for s in n_snps_a},
    )

    size_jobs = [
        (
            "dbesd_uni_3f",
            [size_high_a, size_high_3f_b],
            ["--make-besd-dense", "--geno-uni"],
            True,
            True,
            "dbesd",
        ),
        (
            "dbesd_uni_t3",
            [size_high_a, size_high_3_b],
            ["--make-besd-dense", "--geno-uni"],
            True,
            True,
            "dbesd",
        ),
        (
            "sbesd_nonuni_3f",
            [t3f_first_nonuni, size_pairs["type3f"]],
            ["--make-besd-dense"],
            True,
            False,
            "sbesd",
        ),
        (
            "sbesd_nonuni_t3",
            [t3_first_nonuni, size_pairs["type3"]],
            ["--make-besd-dense"],
            True,
            False,
            "sbesd",
        ),
        (
            "sbesd_uni_3f",
            [t3f_first_nonuni, size_pairs["type3f"]],
            ["--make-besd-dense", "--geno-uni"],
            True,
            True,
            "sbesd",
        ),
        (
            "sbesd_uni_t3",
            [t3_first_nonuni, size_pairs["type3"]],
            ["--make-besd-dense", "--geno-uni"],
            True,
            True,
            "sbesd",
        ),
        (
            "slct_uni_t3",
            [t3_first_nonuni, size_pairs["type3"]],
            ["--geno-uni"],
            False,
            True,
            "slct",
        ),
    ]
    for label, pair, extra, save_d, uni, route in size_jobs:
        bad_pref = clone_for(f"sz_{label}", pair[1].prefix, "any")
        with open(str(bad_pref) + ".besd", "ab") as fh:
            fh.write(b"\x00\x00\x00\x00")
        first_pref = clone_for(f"sz_first_{label}", pair[0].prefix, "any")
        add_checked_case(
            f"size_{label}",
            [first_pref, bad_pref],
            extra,
            save_d,
            uni,
            ["wrong value number. File"],
            route,
        )

    # Old sparse 0x40000000 rejection inside dbesd_uni (high density via full dense sources).
    old_probes_d = [probe(6, 50000 + 1000 * i, f"oldpd{i}") for i in range(10)]
    old_d_pair = make_source(
        fx / "old_hi_d",
        "dense3",
        u_snps20,
        old_probes_d,
        {(p["id"], s["id"]): (0.3, 0.05) for p in old_probes_d for s in u_snps20},
    )
    add_checked_case(
        "old_sparse_0x40000000_rejected_dbesd_uni",
        [old_d_pair.prefix, old_prefix_obj.prefix],
        ["--make-besd-dense", "--geno-uni"],
        True,
        True,
        ["Your file is in the old sparse format"],
        "dbesd",
    )

    executed = 0
    executed_records = []
    for entry in cases:
        name, args_fn, needles, required_stdout = entry[:4]
        pre_hook = entry[4] if len(entry) > 4 else None
        case_dir = neg_root / "runs" / name
        case_dir.mkdir(parents=True, exist_ok=True)
        out_prefix = case_dir / "out"
        if pre_hook is not None:
            pre_hook(out_prefix)
        args = args_fn(out_prefix)
        result = run_in_dir(
            binary, args, case_dir / "negative.log", case_dir, expected_returncode=1
        )
        combined = result.stdout + result.stderr
        for needle in needles:
            if needle not in combined:
                raise AssertionError(
                    f"Negative case {name}: diagnostic {needle!r} not found in output:\n{combined[-3000:]}"
                )
        for marker in required_stdout:
            if marker not in result.stdout:
                raise AssertionError(
                    f"Negative case {name}: expected pre-error stdout marker {marker!r} missing; "
                    f"branch not reached?\n{result.stdout[-3000:]}"
                )
        executed += 1
        executed_records.append(
            (name, "negative", {str(a) for a in args if str(a).startswith("--")})
        )
    return executed, executed_records


def s12f_fixture_for_neg(neg_root):
    return make_source(
        neg_root / "fixtures" / "ok_3f_neg",
        "sparse3f",
        [snp(1, 100000 + 1000 * i, f"rs_ok3f{i}") for i in range(3)],
        [probe(1, 95000, "ok3fp")],
        {("ok3fp", "rs_ok3f0"): (0.4, 0.05)},
    )


# ---------------------------------------------------------------------------
# Known-issue reproductions (never treated as pass oracles; never fatal either way)
# ---------------------------------------------------------------------------


def capture_known_issues(binary, known_root):
    """Preserve repros of pre-existing BESD transform defects without encoding them as pass oracles."""
    known_dir = fresh_dir(known_root)
    fx = known_dir / "inputs"
    fx.mkdir(parents=True)
    findings = []

    # Issue 1: make_sparse_besd dense branch reads sample size into a local variable
    # and never assigns ssck -> dense->sparse without --add-n loses sample size.
    iss1 = known_dir / "dense_to_sparse_sample_size"
    iss1.mkdir(parents=True)
    k_snps = [snp(1, 100000 + 5000 * i, f"rs_kn{i}", "A", "G", 0.3) for i in range(8)]
    k_probes = [probe(1, 120000, "kp1", "Kg1", "+")]
    k_cells = {("kp1", f"rs_kn{i}"): (0.4 + 0.05 * i, 0.08) for i in range(8)}
    kd_dense = make_source(
        fx / "kd_dense", "dense3", k_snps, k_probes, k_cells, sample_size=500
    )
    kd_sparse = make_source(
        fx / "kd_sparse", "sparse3", k_snps, k_probes, k_cells, sample_size=500
    )
    dense_out = iss1 / "from_dense"
    sparse_out = iss1 / "from_sparse"
    addn_out = iss1 / "from_dense_addn"
    common = [
        "--make-besd",
        "--extract-cis",
        "--cis-wind",
        "100",
        "--peqtl-trans",
        "0",
        "--peqtl-other",
        "0",
    ]
    run_in_dir(
        binary,
        ["--beqtl-summary", str(kd_dense.prefix), *common, "--out", str(dense_out)],
        iss1 / "from_dense.log",
        iss1,
    )
    run_in_dir(
        binary,
        ["--beqtl-summary", str(kd_sparse.prefix), *common, "--out", str(sparse_out)],
        iss1 / "from_sparse.log",
        iss1,
    )
    run_in_dir(
        binary,
        [
            "--beqtl-summary",
            str(kd_dense.prefix),
            *common,
            "--add-n",
            "777",
            "--out",
            str(addn_out),
        ],
        iss1 / "from_dense_addn.log",
        iss1,
    )

    from_dense_dec = decode_besd_strict(dense_out)
    from_sparse_dec = decode_besd_strict(sparse_out)
    addn_dec = decode_besd_strict(addn_out)
    from_dense_ss = from_dense_dec["ss"]
    from_sparse_ss = from_sparse_dec["ss"]
    # Non-sample-size invariants are asserted strictly regardless of whether the bug is fixed.
    if from_sparse_ss != 500 or addn_dec["ss"] != 777:
        raise AssertionError(
            f"Unexpected control sample sizes: sparse={from_sparse_ss} (expected 500), addn={addn_dec['ss']} (expected 777)"
        )
    if (
        not from_dense_dec["cells"]
        or from_dense_dec["cells"].keys() != from_sparse_dec["cells"].keys()
    ):
        raise AssertionError(
            "dense->sparse make_sparse_besd cell keys corrupted or empty in known-issue repro"
        )
    dense_drop_reproduced = from_dense_ss != 500 and from_sparse_ss == 500

    # Also verify combineBesd's own dense->sparse outputs DO propagate sample size (guard main-agent fix scope).
    flist_combine = iss1 / "combine.list"
    write_lines_simple(flist_combine, [str(kd_dense.prefix)])
    combine_sparse_full = iss1 / "combine_full_sparse"
    combine_sparse_slct = iss1 / "combine_select_sparse"
    run_in_dir(
        binary,
        [
            "--besd-flist",
            str(flist_combine),
            "--make-besd-dense",
            "--out",
            str(combine_sparse_full),
        ],
        iss1 / "combine_full_sparse.log",
        iss1,
    )
    run_in_dir(
        binary,
        ["--besd-flist", str(flist_combine), "--out", str(combine_sparse_slct)],
        iss1 / "combine_select_sparse.log",
        iss1,
    )
    combine_ss_full = decode_besd_strict(combine_sparse_full)["ss"]
    combine_ss_slct = decode_besd_strict(combine_sparse_slct)["ss"]
    if combine_ss_full != 500 or combine_ss_slct != 500:
        raise AssertionError(
            f"combineBesd dense->sparse lost sample size: full={combine_ss_full}, slct={combine_ss_slct}"
        )

    (iss1 / "reproduce.sh").write_text(
        "#!/bin/sh\nset -eu\n"
        f'rerun={iss1}/rerun\nmkdir -p "$rerun"\n'
        f'{binary} --beqtl-summary {kd_dense.prefix} {" ".join(common)} --out "$rerun/from_dense"\n'
        f'{binary} --beqtl-summary {kd_sparse.prefix} {" ".join(common)} --out "$rerun/from_sparse"\n',
        encoding="utf-8",
    )
    findings.append(
        {
            "id": "make_sparse_besd_dense_drops_sample_size_without_add_n",
            "expected_sample_size": 500,
            "actual_from_dense_sample_size": from_dense_ss,
            "actual_from_sparse_sample_size": from_sparse_ss,
            "combine_dense_to_sparse_full_sample_size": combine_ss_full,
            "combine_dense_to_sparse_select_sample_size": combine_ss_slct,
            "reproduced": dense_drop_reproduced,
            "repro_dir": str(iss1),
        }
    )

    # Issue 2: save_slct_besds_sbesd (non-genouni) sparse branch inserts dedup key
    # eqtlinfo._esi_rs[jj] (loop index) instead of _esi_rs[rowid], so a second sparse
    # cohort's SNPs are misreported as duplicates and silently dropped.
    iss2 = known_dir / "slct_nonuni_sparse_dedup_loop_index"
    iss2.mkdir(parents=True)
    k2_snps = [
        snp(2, 500000 + 10000 * i, f"rs_k2_{i}", "A", "G", 0.2) for i in range(10)
    ]
    kp2 = [probe(2, 510000, "k2_probe", "K2Gene", "+")]
    k2_c1 = {
        ("k2_probe", "rs_k2_5"): (0.41, 0.05),
        ("k2_probe", "rs_k2_6"): (0.61, 0.06),
    }
    k2_c2 = {
        ("k2_probe", "rs_k2_2"): (0.23, 0.05),
        ("k2_probe", "rs_k2_3"): (0.33, 0.05),
    }
    k2_s1 = make_source(fx / "k2_s1", "sparse3", k2_snps, kp2, k2_c1, sample_size=-9)
    k2_s2 = make_source(fx / "k2_s2", "sparse3", k2_snps, kp2, k2_c2, sample_size=-9)
    k2_list = iss2 / "cohorts.list"
    write_lines_simple(k2_list, [str(k2_s1.prefix), str(k2_s2.prefix)])
    k2_out = iss2 / "merged"
    res2 = run_in_dir(
        binary,
        ["--besd-flist", str(k2_list), "--out", str(k2_out)],
        iss2 / "merge.log",
        iss2,
    )
    k2_dec = decode_besd_strict(k2_out)
    expected_union = {
        ("k2_probe", "rs_k2_5"),
        ("k2_probe", "rs_k2_6"),
        ("k2_probe", "rs_k2_2"),
        ("k2_probe", "rs_k2_3"),
    }
    actual_keys = set(k2_dec["cells"])
    missing_keys = sorted(expected_union - actual_keys)
    dup_warn = "duplicate SNP" in (res2.stdout + res2.stderr)
    iss2_reproduced = len(missing_keys) == 2 and dup_warn
    if not (actual_keys == expected_union or iss2_reproduced):
        raise AssertionError(
            f"Unexpected cells in dedup-key repro (neither full union nor clean 2-SNP drop): {sorted(actual_keys)}"
        )
    (iss2 / "reproduce.sh").write_text(
        "#!/bin/sh\nset -eu\n"
        f'rerun={iss2}/rerun\nmkdir -p "$rerun"\n'
        f'{binary} --besd-flist {k2_list} --out "$rerun/merged"\n',
        encoding="utf-8",
    )
    findings.append(
        {
            "id": "slct_nonuni_sparse_dedup_uses_loop_index_key_and_drops_later_cohort_snps",
            "location": "save_slct_besds_sbesd (non-genouni overload): snp_map key uses eqtlinfo._esi_rs[jj] instead of rowid",
            "expected_union_cells": sorted(expected_union),
            "actual_cell_keys": sorted(actual_keys),
            "missing_snp_cells": missing_keys,
            "duplicate_warning_printed": dup_warn,
            "reproduced": iss2_reproduced,
            "repro_dir": str(iss2),
        }
    )

    if actual_keys != expected_union:
        raise AssertionError(
            f"Later sparse cohort SNPs were dropped: missing {sorted(expected_union - actual_keys)}"
        )

    (known_dir / "known_issues.json").write_text(
        json.dumps(findings, indent=2) + "\n", encoding="utf-8"
    )
    for finding in findings:
        if finding["reproduced"]:
            print(
                f"KNOWN ISSUE reproduced (repro preserved): {finding['id']}",
                file=sys.stderr,
            )
        else:
            print(
                f"KNOWN ISSUE no longer reproduced (fixed): {finding['id']}",
                file=sys.stderr,
            )
    return findings


def compare_artifact_maps(candidate, reference, context):
    if set(candidate) != set(reference):
        only_cand = sorted(set(candidate) - set(reference))[:10]
        only_ref = sorted(set(reference) - set(candidate))[:10]
        raise AssertionError(
            f"{context}: artifact sets differ: only_candidate={only_cand}, only_reference={only_ref}"
        )
    for name in sorted(candidate):
        if candidate[name] != reference[name]:
            a, b = candidate[name], reference[name]
            first_diff = next(
                (i for i in range(min(len(a), len(b))) if a[i] != b[i]),
                min(len(a), len(b)),
            )
            raise AssertionError(
                f"{context}: candidate differs from reference byte-for-byte in {name} "
                f"(first diff at {first_diff}, sizes {len(a)} vs {len(b)})"
            )


# Ledger references for CTest regression.combine: (flag, kind, scenario).
# Every entry is verified at runtime against the executed positive/negative runs
# (scenario name, kind and actual --flag presence in argv). Known-issue repros are
# intentionally excluded.
LEDGER_REFERENCES = [
    ("--besd-flist", "positive", "nonuni_dense_from_mixed_high_density"),
    ("--besd-flist", "positive", "uni_dense_all_formats"),
    ("--besd-flist", "negative", "missing_list_file"),
    ("--besd-flist", "negative", "empty_list_file"),
    ("--out", "positive", "nonuni_dense_from_mixed_high_density"),
    ("--out", "positive", "nonuni_select_rich_windows"),
    ("--out", "negative", "missing_list_file"),
    ("--out", "negative", "epi_ofstream_open_failure"),
    ("--make-besd-dense", "positive", "nonuni_dense_from_mixed_high_density"),
    ("--make-besd-dense", "positive", "uni_dense_all_formats"),
    ("--make-besd-dense", "negative", "allele_mismatch_dbesd_nonuni"),
    ("--make-besd-dense", "negative", "ss_conflict_dbesd_uni"),
    ("--geno-uni", "positive", "uni_dense_all_formats"),
    ("--geno-uni", "positive", "uni_select_addn_override"),
    ("--geno-uni", "negative", "ss_conflict_dbesd_uni"),
    ("--geno-uni", "negative", "geno_uni_duplicate_probe_slct"),
    ("--add-n", "positive", "uni_select_addn_override"),
    ("--add-n", "positive", "nonuni_sbesd_addn_override"),
    ("--add-n", "negative", "ss_conflict_not_masked_by_addn"),
    ("--cis-wind", "positive", "nonuni_select_rich_windows"),
    ("--cis-wind", "negative", "allele_mismatch_slct_nonuni_selected"),
    ("--trans-wind", "positive", "nonuni_select_rich_windows"),
    ("--trans-wind", "negative", "allele_mismatch_slct_with_trans_thresholds"),
    ("--peqtl-trans", "positive", "nonuni_select_rich_windows"),
    ("--peqtl-trans", "negative", "allele_mismatch_slct_with_trans_thresholds"),
    ("--peqtl-other", "positive", "nonuni_select_rich_windows"),
    ("--peqtl-other", "negative", "allele_mismatch_slct_with_trans_thresholds"),
]


def verify_ledger_references(records):
    script_text = Path(__file__).read_text(encoding="utf-8")
    seen_keys = set()
    for flag, kind, scenario in LEDGER_REFERENCES:
        if kind not in ("positive", "negative"):
            raise AssertionError(f"Invalid ledger kind {kind!r}")
        if scenario not in script_text:
            raise AssertionError(
                f"Ledger scenario {scenario!r} not literal in script source"
            )
        key = (scenario, kind)
        if (flag, key) in seen_keys:
            raise AssertionError(f"Duplicate ledger reference {(flag, scenario, kind)}")
        seen_keys.add((flag, key))
        matching = [
            flags for scen, k, flags in records if scen == scenario and k == kind
        ]
        if not matching:
            raise AssertionError(
                f"Ledger scenario {scenario!r} ({kind}) was not executed on candidate"
            )
        if not any(flag in flags for flags in matching):
            raise AssertionError(
                f"Flag {flag} was not actually passed by scenario {scenario!r} ({kind})"
            )
    return len(LEDGER_REFERENCES)


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--smr", required=True, type=Path)
    parser.add_argument(
        "--reference", type=Path, default=os.environ.get("SMR_REFERENCE_BINARY") or None
    )
    parser.add_argument("--work-dir", required=True, type=Path)
    args = parser.parse_args()

    work_dir = args.work_dir.resolve()
    work_dir.mkdir(parents=True, exist_ok=True)
    binary = args.smr.resolve()
    if not binary.is_file():
        raise AssertionError(f"--smr binary not found: {binary}")
    reference = None
    if args.reference is not None:
        reference = args.reference.resolve()
        if not reference.is_file():
            raise AssertionError(f"--reference binary not found: {reference}")

    try:
        input_dir = fresh_dir(work_dir / "input")
        specs = build_positive_scenarios(input_dir)
        input_snapshot = snapshot_tree(input_dir)

        (
            candidate_artifacts,
            modes_covered,
            formats_covered,
            positive_records,
        ) = run_suite(binary, specs, work_dir / "candidate")
        negative_count, negative_records = run_negative_checks(
            binary, work_dir / "negative"
        )
        ledger_ref_count = verify_ledger_references(positive_records + negative_records)
        findings = capture_known_issues(binary, work_dir / "known_issues")

        if snapshot_tree(input_dir) != input_snapshot:
            raise AssertionError("Candidate runs modified shared input fixtures")

        reference_count = None
        if reference is not None:
            ref_artifacts, _, _, _ = run_suite(reference, specs, work_dir / "reference")
            compare_artifact_maps(
                candidate_artifacts, ref_artifacts, "candidate vs reference combine"
            )
            reference_count = len(ref_artifacts)
            if snapshot_tree(input_dir) != input_snapshot:
                raise AssertionError("Reference runs modified shared input fixtures")

        mode_names = sorted(
            f"{mode}/genouni={str(uni).lower()}" for mode, uni in modes_covered
        )
        reproduced = sum(1 for f in findings if f["reproduced"])
        summary = (
            f"Combine regression passed: {len(specs)} independent positive scenarios "
            f"({len(candidate_artifacts)} artifacts byte-checked against model, decoded cell-by-cell), "
            f"{negative_count} negative checks (exit 1 + diagnostics), "
            f"6 save overloads covered ({', '.join(mode_names)}), "
            f"input formats {sorted(formats_covered)}; "
            f"known issues: {reproduced}/{len(findings)} currently reproduced (not used as pass oracles); "
            f"{ledger_ref_count} ledger references self-verified against executed argv"
        )
        if reference is not None:
            summary += f", reference byte-identical on {reference_count} artifacts"
        else:
            summary += ", reference diff skipped"
        print(summary)
    except Exception as exc:
        print(
            f"Combine regression FAILED (artifacts/logs preserved in {work_dir}): {exc}",
            file=sys.stderr,
        )
        raise


if __name__ == "__main__":
    main()
