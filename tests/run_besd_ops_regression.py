#!/usr/bin/env python3
"""Regression tests for BESD metadata/update/query operations and bfile/BLD helpers.

Targets coverage gaps in:
  * src/data/besd/meta.cpp   -- --meta / --mecs combination and diagnostics
  * src/data/besd/update.cpp -- --update-epi / --update-esi readers and writers
  * src/data/besd/query.cpp  -- --query / --recode / --est-n on dense & sparse BESD
  * src/data/besd/transform.cpp -- --besd-flist combination and --make-besd allocation errors
  * src/bfile.cpp            -- PLINK/BLD creation, .esi parsing, BLD query filters

Uses only the Python standard library. All unreadable/unwritable paths are
injected with directory collisions, missing parent paths, or symlinks to
/dev/full (never chmod 000). Input fixtures under <work-dir>/.../input are
treated as read-only; mutable test triplets are copied into per-scenario dirs.
"""

import argparse
import math
import os
import resource
import shutil
import struct
import subprocess
import sys
from pathlib import Path

RESERVED_UNITS = 16
DENSE_FILE_TYPE_3 = 5
SPARSE_FILE_TYPE_3 = 3
MAX_LINE_SIZE = 0x80000
THREAD_ENV = {
    "OMP_NUM_THREADS": "1",
    "OMP_DYNAMIC": "FALSE",
    "MKL_NUM_THREADS": "1",
    "MKL_DYNAMIC": "FALSE",
    "OPENBLAS_NUM_THREADS": "1",
    "VECLIB_MAXIMUM_THREADS": "1",
}


def f32(value):
    return struct.unpack("=f", struct.pack("=f", float(value)))[0]


def with_ext(prefix, suffix):
    return Path(str(prefix) + suffix)


def write_lines(path, lines):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("".join(line + "\n" for line in lines), encoding="utf-8")


def write_bytes(path, data):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(data)


def fresh_dir(path):
    path = Path(path)
    if path.exists():
        shutil.rmtree(path)
    path.mkdir(parents=True)
    return path


def remove_path(path):
    path = Path(path)
    if path.is_symlink() or path.is_file():
        path.unlink()
    elif path.is_dir():
        shutil.rmtree(path)


def block_as_directory(path):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    remove_path(path)
    path.mkdir()


# Returned by symlink_to_full when /dev/full is unavailable on this platform.
DEV_FULL_SKIP = object()
DEV_FULL_SKIP_REASON = "/dev/full is not available on this platform"


def dev_full_available():
    """True when /dev/full exists and is a character device (write-failure target)."""
    full = Path("/dev/full")
    try:
        return full.exists() and full.is_char_device()
    except OSError:
        return False


def procfs_read_only_target(target):
    """True when target can be read but cannot be opened for writing, the property
    the /proc symlink output-open-failure scenarios rely on (macOS has no /proc)."""
    try:
        open(target, "rb").close()
    except OSError:
        return False
    try:
        open(target, "r+b").close()
    except OSError:
        return True
    return False


def symlink_to_full(path):
    """Symlink path to /dev/full; returns DEV_FULL_SKIP when unavailable, True otherwise."""
    if not dev_full_available():
        return DEV_FULL_SKIP
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    remove_path(path)
    os.symlink("/dev/full", path)
    return True


def copy_triplet(source_prefix, destination_prefix):
    source_prefix = Path(source_prefix)
    destination_prefix = Path(destination_prefix)
    destination_prefix.parent.mkdir(parents=True, exist_ok=True)
    for suffix in (".besd", ".esi", ".epi"):
        shutil.copy2(str(source_prefix) + suffix, str(destination_prefix) + suffix)


def copy_pair(source_prefix, destination_prefix, suffixes=(".besd", ".esi", ".epi")):
    destination_prefix = Path(destination_prefix)
    destination_prefix.parent.mkdir(parents=True, exist_ok=True)
    for suffix in suffixes:
        shutil.copy2(str(source_prefix) + suffix, str(destination_prefix) + suffix)


def snapshot_files(directory):
    directory = Path(directory)
    return {
        path.relative_to(directory).as_posix(): path.read_bytes()
        for path in sorted(directory.rglob("*"))
        if path.is_file() and not path.is_symlink()
    }


def rlimit_as_preexec_fn(address_space_mb):
    """Return a preexec_fn bounding the virtual address space of the child to address_space_mb."""
    limit_bytes = int(address_space_mb) * 1024 * 1024

    def preexec_fn():
        resource.setrlimit(resource.RLIMIT_AS, (limit_bytes, limit_bytes))

    return preexec_fn


def run_command(command, log_path, cwd, timeout=120, expected_returncode=0, address_space_mb=None):
    environment = os.environ.copy()
    environment.update(THREAD_ENV)
    preexec_fn = None if address_space_mb is None else rlimit_as_preexec_fn(address_space_mb)

    result = subprocess.run(
        [str(item) for item in command],
        cwd=str(cwd),
        capture_output=True,
        text=True,
        env=environment,
        timeout=timeout,
        check=False,
        preexec_fn=preexec_fn,
    )
    log_path = Path(log_path)
    log_path.parent.mkdir(parents=True, exist_ok=True)
    log_path.write_text(
        "$ " + " ".join(str(item) for item in command) + "\n" + result.stdout + result.stderr,
        encoding="utf-8",
    )
    if result.returncode != expected_returncode:
        tail = (result.stdout + result.stderr)[-4000:]
        raise AssertionError(
            f"Command exited {result.returncode}, expected {expected_returncode}: {command}\n{tail}"
        )
    return result


def esi_line(snp):
    freq = "-9" if abs(float(snp["freq"]) + 9.0) < 1e-9 else format(float(snp["freq"]), ".10g")
    return "\t".join(str(snp[key]) for key in ("chr", "id", "gd", "bp", "a1", "a2")) + "\t" + freq


def epi_line(probe):
    return "\t".join(str(probe[key]) for key in ("chr", "id", "gd", "bp", "gene", "orien"))


def write_dense_besd(prefix, snps, probes, cells, sample_size=-9):
    prefix = Path(prefix)
    prefix.parent.mkdir(parents=True, exist_ok=True)
    write_lines(with_ext(prefix, ".esi"), [esi_line(snp) for snp in snps])
    write_lines(with_ext(prefix, ".epi"), [epi_line(probe) for probe in probes])
    header = [DENSE_FILE_TYPE_3, sample_size, len(snps), len(probes)] + [-9] * 12
    buffer = bytearray(struct.pack("=16i", *header))
    for probe_index in range(len(probes)):
        betas = []
        ses = []
        for snp_index in range(len(snps)):
            beta, se = cells.get((probe_index, snp_index), (0.0, -9.0))
            betas.append(beta)
            ses.append(se if (probe_index, snp_index) in cells else -9.0)
        buffer += struct.pack(f"={2 * len(snps)}f", *(betas + ses))
    write_bytes(with_ext(prefix, ".besd"), buffer)


def write_sparse_besd(prefix, snps, probes, cells, sample_size=-9):
    prefix = Path(prefix)
    prefix.parent.mkdir(parents=True, exist_ok=True)
    write_lines(with_ext(prefix, ".esi"), [esi_line(snp) for snp in snps])
    write_lines(with_ext(prefix, ".epi"), [epi_line(probe) for probe in probes])
    header = [SPARSE_FILE_TYPE_3, sample_size, len(snps), len(probes)] + [-9] * 12
    columns = [0] * (2 * len(probes) + 1)
    row_ids = []
    values = []
    for probe_index in range(len(probes)):
        items = sorted(
            (snp_index, pair)
            for (probe, snp_index), pair in cells.items()
            if probe == probe_index
        )
        count = len(items)
        start = columns[2 * probe_index]
        columns[2 * probe_index + 1] = start + count
        columns[2 * probe_index + 2] = start + 2 * count
        row_ids.extend(snp_index for snp_index, _ in items)
        row_ids.extend(snp_index for snp_index, _ in items)
        values.extend(pair[0] for _, pair in items)
        values.extend(pair[1] for _, pair in items)
    buffer = bytearray(struct.pack("=16i", *header))
    buffer += struct.pack("=Q", len(values))
    buffer += struct.pack(f"={len(columns)}Q", *columns)
    buffer += struct.pack(f"={len(row_ids)}I", *row_ids)
    buffer += struct.pack(f"={len(values)}f", *values)
    write_bytes(with_ext(prefix, ".besd"), buffer)


def patch_sparse_columns(prefix, col_updates):
    """Overwrite sparse column offsets without touching valNum or file size."""
    besd_path = with_ext(prefix, ".besd")
    data = bytearray(besd_path.read_bytes())
    file_type = struct.unpack_from("=I", data, 0)[0]
    if file_type != SPARSE_FILE_TYPE_3:
        raise AssertionError(f"Expected sparse BESD type 3 in {besd_path}, got {file_type}")
    for col_index, value in col_updates.items():
        struct.pack_into("=Q", data, RESERVED_UNITS * 4 + 8 + col_index * 8, value)
    write_bytes(besd_path, data)


def write_bld_fixture(prefix, snps, dosages, ld_wind, squared=False):
    """Write an independent .esi/.bld pair from explicit genotype dosages."""
    prefix = Path(prefix)
    prefix.parent.mkdir(parents=True, exist_ok=True)
    num_indi = len(dosages[0])
    esi_rows = []
    standardized = []
    for snp, values in zip(snps, dosages):
        observed = [value for value in values if value is not None]
        if len(set(observed)) < 2:
            raise AssertionError(f"Fixture SNP {snp['id']} is monomorphic")
        mean = sum(observed) / len(observed)
        centered = [0.0 if value is None else value - mean for value in values]
        sd = math.sqrt(sum(value * value for value in centered) / (num_indi - 1))
        standardized.append([value / sd for value in centered])
        freq = mean / 2.0
        esi_rows.append(
            "\t".join(
                str(value)
                for value in (
                    snp["chr"],
                    snp["id"],
                    0,
                    snp["bp"],
                    snp["a1"],
                    snp["a2"],
                )
            )
            + "\t"
            + format(freq, ".10g")
        )
    write_lines(with_ext(prefix, ".esi"), esi_rows)
    window = ld_wind * 1000
    columns = [0]
    values = []
    for left in range(len(snps)):
        count = 0
        for right in range(left + 1, len(snps)):
            if snps[right]["chr"] != snps[left]["chr"] or snps[right]["bp"] - snps[left]["bp"] > window:
                break
            r = sum(
                standardized[left][i] * standardized[right][i] for i in range(num_indi)
            ) / (num_indi - 1)
            if squared:
                r *= r
            values.append(f32(r))
            count += 1
        columns.append(columns[-1] + count)
    header = [1 if squared else 0, num_indi, len(snps), ld_wind] + [-9] * 12
    buffer = bytearray(struct.pack("=16i", *header))
    buffer += struct.pack("=Q", len(values))
    buffer += struct.pack(f"={len(columns)}Q", *columns)
    if values:
        buffer += struct.pack(f"={len(values)}f", *values)
    write_bytes(with_ext(prefix, ".bld"), buffer)


def write_custom_bld(prefix, snps, columns, valnum=0, header=None, squared=False):
    prefix = Path(prefix)
    write_lines(with_ext(prefix, ".esi"), [esi_line(snp) for snp in snps])
    if header is None:
        header = [1 if squared else 0, 8, len(snps), 100] + [-9] * 12
    buffer = bytearray(struct.pack("=16i", *header))
    buffer += struct.pack("=Q", valnum)
    buffer += struct.pack(f"={len(columns)}Q", *columns)
    if valnum:
        buffer += struct.pack(f"={valnum}f", *([0.0] * valnum))
    write_bytes(with_ext(prefix, ".bld"), buffer)


def write_plink_fixture(prefix, individual_count=12, ld_wind=100):
    snps = [
        {"chr": 1, "id": "rs1", "bp": 100_000, "a1": "A", "a2": "G"},
        {"chr": 1, "id": "rs2", "bp": 120_000, "a1": "C", "a2": "T"},
        {"chr": 1, "id": "rs3", "bp": 140_000, "a1": "G", "a2": "A"},
        {"chr": 1, "id": "rs4", "bp": 160_000, "a1": "A", "a2": "C"},
        {"chr": 1, "id": "rs5", "bp": 180_000, "a1": "C", "a2": "A"},
        {"chr": 1, "id": "rs6", "bp": 200_000, "a1": "T", "a2": "G"},
        {"chr": 2, "id": "rs7", "bp": 300_000, "a1": "A", "a2": "G"},
        {"chr": 2, "id": "rs8", "bp": 320_000, "a1": "C", "a2": "T"},
        {"chr": 2, "id": "rs9", "bp": 340_000, "a1": "G", "a2": "A"},
    ]
    prefix = Path(prefix)
    prefix.parent.mkdir(parents=True, exist_ok=True)
    fam_lines = []
    for i in range(individual_count):
        sex = 1 if i % 2 == 0 else 2
        fam_lines.append(f"FAM{i} IND{i} 0 0 {sex} 0")
    write_lines(with_ext(prefix, ".fam"), fam_lines)
    write_lines(
        with_ext(prefix, ".bim"),
        [
            f"{snp['chr']} {snp['id']} 0 {snp['bp']} {snp['a1']} {snp['a2']}"
            for snp in snps
        ],
    )
    dosages = []
    bytes_per_snp = (individual_count + 3) // 4
    bed = bytearray(b"\x6c\x1b\x01")
    for j in range(len(snps)):
        values = []
        for i in range(individual_count):
            if (i * 3 + j * 5) % 17 == 16:
                values.append(None)
            else:
                values.append((i * 7 + j * 5 + (i * j) % 4) % 3)
        valid = {value for value in values if value is not None}
        if len(valid) < 2:
            raise AssertionError(f"PLINK fixture SNP index {j} is monomorphic")
        dosages.append(values)
        row = bytearray(bytes_per_snp)
        for i, dosage in enumerate(values):
            if dosage is None:
                code = 1
            elif dosage == 2:
                code = 0
            elif dosage == 1:
                code = 2
            else:
                code = 3
            row[i >> 2] |= code << (2 * (i & 3))
        bed += row
    write_bytes(with_ext(prefix, ".bed"), bed)
    bld_prefix = Path(prefix).parent / f"{Path(prefix).name}_bld"
    write_bld_fixture(bld_prefix, snps, dosages, ld_wind, squared=False)
    write_bld_fixture(
        Path(str(bld_prefix) + "_r2"), snps, dosages, ld_wind, squared=True
    )
    return snps, dosages, bld_prefix


def write_long_name_plink_fixture(source_prefix, destination_prefix):
    copy_pair(source_prefix, destination_prefix, suffixes=(".fam", ".bed", ".bim"))
    bim_path = with_ext(destination_prefix, ".bim")
    rows = [line.split() for line in bim_path.read_text(encoding="utf-8").splitlines() if line.strip()]
    long_id = "rsLONG_" + ("A" * 9000)
    rows[0][1] = long_id
    write_lines(
        bim_path,
        [" ".join(row) for row in rows],
    )
    return long_id


def read_besd(prefix):
    prefix = Path(prefix)
    data = with_ext(prefix, ".besd").read_bytes()
    if len(data) < RESERVED_UNITS * 4:
        raise AssertionError(f"Truncated BESD header: {prefix}")
    file_type = struct.unpack_from("=I", data, 0)[0]
    if file_type not in (DENSE_FILE_TYPE_3, SPARSE_FILE_TYPE_3):
        raise AssertionError(f"Unsupported BESD type {file_type} in {prefix}")
    header = struct.unpack_from("=16i", data, 0)
    snp_count, probe_count = header[2], header[3]
    cells = {}
    if file_type == DENSE_FILE_TYPE_3:
        offset = RESERVED_UNITS * 4
        expected = offset + probe_count * snp_count * 2 * 4
        if len(data) != expected:
            raise AssertionError(f"Dense BESD size mismatch in {prefix}: {len(data)} != {expected}")
        values = struct.unpack_from(f"={probe_count * snp_count * 2}f", data, offset)
        for probe in range(probe_count):
            base = probe * snp_count * 2
            for snp in range(snp_count):
                beta = values[base + snp]
                se = values[base + snp_count + snp]
                if abs(se + 9.0) >= 1e-6:
                    cells[(probe, snp)] = (beta, se)
    else:
        offset = RESERVED_UNITS * 4
        valnum = struct.unpack_from("=Q", data, offset)[0]
        offset += 8
        col_count = probe_count * 2 + 1
        columns = struct.unpack_from(f"={col_count}Q", data, offset)
        offset += col_count * 8
        row_ids = struct.unpack_from(f"={valnum}I", data, offset)
        offset += valnum * 4
        values = struct.unpack_from(f"={valnum}f", data, offset)
        if offset + valnum * 4 != len(data):
            raise AssertionError(f"Sparse BESD size mismatch in {prefix}")
        for probe in range(probe_count):
            start = columns[probe * 2]
            se_start = columns[probe * 2 + 1]
            count = se_start - start
            for k in range(count):
                cells[(probe, row_ids[start + k])] = (
                    values[start + k],
                    values[se_start + k],
                )
    return {
        "type": file_type,
        "header": header,
        "snp_count": snp_count,
        "probe_count": probe_count,
        "cells": cells,
    }


def parse_chr(token):
    if token in ("NA", "na"):
        return -9
    if token in ("X", "x"):
        return 23
    if token in ("Y", "y"):
        return 24
    return int(token)


def read_esi(prefix):
    path = with_ext(prefix, ".esi") if not str(prefix).endswith(".esi") else Path(prefix)
    rows = []
    for line in path.read_text(encoding="utf-8").splitlines():
        fields = line.split()
        if not fields:
            continue
        freq = -9.0 if fields[6] in ("NA", "na") else float(fields[6])
        rows.append(
            {
                "chr": parse_chr(fields[0]),
                "id": fields[1],
                "gd": int(fields[2]),
                "bp": -9 if fields[3] in ("NA", "na") else int(fields[3]),
                "a1": fields[4].upper(),
                "a2": fields[5].upper(),
                "freq": freq,
            }
        )
    return rows


def read_epi(prefix):
    path = with_ext(prefix, ".epi") if not str(prefix).endswith(".epi") else Path(prefix)
    rows = []
    for line in path.read_text(encoding="utf-8").splitlines():
        fields = line.split()
        if not fields:
            continue
        rows.append(
            {
                "chr": parse_chr(fields[0]),
                "id": fields[1],
                "gd": int(fields[2]),
                "bp": -9 if fields[3] in ("NA", "na") else int(fields[3]),
                "gene": fields[4],
                "orien": fields[5],
            }
        )
    return rows


def read_table(path, header=True):
    lines = [line for line in Path(path).read_text(encoding="utf-8").splitlines() if line.strip()]
    if not lines:
        return [], []
    names = lines[0].split() if header else None
    rows = []
    for line in lines[1:] if header else lines:
        fields = line.split()
        rows.append(dict(zip(names, fields)) if header else fields)
    return (names, rows)


def read_bld(prefix):
    data = with_ext(prefix, ".bld").read_bytes()
    header = struct.unpack_from("=16i", data, 0)
    valnum = struct.unpack_from("=Q", data, RESERVED_UNITS * 4)[0]
    snp_count = header[2]
    columns_offset = RESERVED_UNITS * 4 + 8
    columns = struct.unpack_from(f"={snp_count + 1}Q", data, columns_offset)
    values_offset = columns_offset + (snp_count + 1) * 8
    values = struct.unpack_from(f"={valnum}f", data, values_offset)
    if values_offset + valnum * 4 != len(data):
        raise AssertionError(f"BLD size mismatch in {prefix}")
    if columns[-1] != valnum:
        raise AssertionError(f"BLD column total mismatch in {prefix}")
    return header, list(columns), list(values)


def assert_close(actual, expected, label, rel_tol=2e-5, abs_tol=2e-7):
    actual = float(actual)
    expected = float(expected)
    if not math.isclose(actual, expected, rel_tol=rel_tol, abs_tol=abs_tol):
        raise AssertionError(f"{label}: got {actual:.17g}, expected {expected:.17g}")


def binary_uses_asan(binary):
    """Return True only when ldd confirms libasan linkage on Linux; default False."""
    if sys.platform != "linux":
        return False
    environment = os.environ.copy()
    environment.pop("LD_PRELOAD", None)
    try:
        result = subprocess.run(
            ["ldd", str(binary)],
            capture_output=True,
            text=True,
            env=environment,
            timeout=30,
            check=False,
        )
    except (OSError, subprocess.SubprocessError):
        return False
    if result.returncode != 0:
        return False
    return "libasan" in (result.stdout + "\n" + result.stderr).lower()


def rlimit_as_applicable():
    """Return True unless a throwaway child cannot be given RLIMIT_AS, as on macOS."""
    probe_mb = 300  # The smallest limit a scenario uses.
    try:
        subprocess.run(
            [sys.executable, "-c", "pass"],
            preexec_fn=rlimit_as_preexec_fn(probe_mb),
            check=False,
            timeout=30,
        )
    except subprocess.TimeoutExpired:
        raise
    except subprocess.SubprocessError:
        # Only the preexec_fn, i.e. setrlimit itself, can raise here.
        return False
    return True


class Suite:
    def __init__(self, binary, reference, work_dir):
        self.binary = Path(binary).resolve()
        self.asan_instrumented = binary_uses_asan(self.binary)
        self.rlimit_as_applicable = rlimit_as_applicable()
        self.skipped = []
        self.reference = Path(reference).resolve() if reference else None
        self.work_dir = Path(work_dir).resolve()
        self.root = self.work_dir / "besd_ops_regression_runs"
        if self.root.exists():
            shutil.rmtree(self.root)
        self.root.mkdir(parents=True)
        self.input_dir = self.root / "input"
        self.input_dir.mkdir()
        self.lists_dir = self.root / "lists"
        self.lists_dir.mkdir()
        self.logs_dir = self.root / "logs"
        self.logs_dir.mkdir()
        self.positive_count = 0
        self.negative_count = 0
        self.reference_checked = 0
        self.covered_flags = set()

    def fresh_cwd(self, side, name):
        cwd = self.root / side / name
        if cwd.exists():
            shutil.rmtree(cwd)
        cwd.mkdir(parents=True)
        return cwd

    def step(self, binary, arguments, cwd, tag, expected_returncode=0, address_space_mb=None):
        log_path = self.logs_dir / f"{cwd.parent.name}_{cwd.name}_{tag}.log"
        command = [Path(binary).resolve(), *[str(item) for item in arguments]]
        return run_command(
            command,
            log_path,
            cwd,
            expected_returncode=expected_returncode,
            address_space_mb=address_space_mb,
        )

    def record(self, arguments):
        for item in arguments:
            if isinstance(item, str) and item.startswith("--"):
                self.covered_flags.add(item)

    def skip_if_incompatible_rlimit(self, name, address_space_mb):
        if address_space_mb is None:
            return False
        if self.asan_instrumented:
            reason = (
                f"uses RLIMIT_AS ({address_space_mb} MB), which prevents ASan shadow memory mapping"
            )
        elif not self.rlimit_as_applicable:
            reason = "RLIMIT_AS cannot be applied on this platform"
        else:
            return False
        self.skipped.append((name, reason))
        return True

    def positive(
        self,
        name,
        arguments,
        check=None,
        stdout_has=(),
        stdout_lacks=(),
        compare_reference=True,
        setup=None,
        flags=(),
        address_space_mb=None,
    ):
        if self.skip_if_incompatible_rlimit(name, address_space_mb):
            return None
        self.record(arguments)
        self.covered_flags.update(flags)
        cand_cwd = self.fresh_cwd("candidate", name)
        if setup is not None:
            if setup(cand_cwd) is DEV_FULL_SKIP:
                self.skipped.append((name, DEV_FULL_SKIP_REASON))
                return None
        cand_res = self.step(
            self.binary, arguments, cand_cwd, "main", address_space_mb=address_space_mb
        )
        cand_text = cand_res.stdout + "\n" + cand_res.stderr
        if check is not None:
            check(cand_cwd, self.binary)
        for text in stdout_has:
            if text not in cand_text:
                raise AssertionError(f"{name}: missing stdout/stderr text {text!r}\n{cand_text[-2500:]}")
        for text in stdout_lacks:
            if text in cand_text:
                raise AssertionError(f"{name}: unexpected stdout/stderr text {text!r}")
        cand_snapshot = snapshot_files(cand_cwd)

        if self.reference is not None and compare_reference:
            ref_cwd = self.fresh_cwd("reference", name)
            if setup is not None:
                setup(ref_cwd)
            ref_res = self.step(
                self.reference, arguments, ref_cwd, "main", address_space_mb=address_space_mb
            )
            ref_text = ref_res.stdout + "\n" + ref_res.stderr
            if check is not None:
                check(ref_cwd, self.reference)
            for text in stdout_has:
                if text not in ref_text:
                    raise AssertionError(f"{name} [reference]: missing text {text!r}")
            for text in stdout_lacks:
                if text in ref_text:
                    raise AssertionError(f"{name} [reference]: unexpected text {text!r}")
            ref_snapshot = snapshot_files(ref_cwd)
            if set(cand_snapshot) != set(ref_snapshot):
                raise AssertionError(
                    f"{name}: candidate/reference artifact sets differ: "
                    f"{sorted(cand_snapshot)} vs {sorted(ref_snapshot)}"
                )
            for rel_name in sorted(cand_snapshot):
                if cand_snapshot[rel_name] != ref_snapshot[rel_name]:
                    raise AssertionError(
                        f"{name}: candidate differs byte-for-byte from reference: {rel_name}"
                    )
            self.reference_checked += 1
        self.positive_count += 1
        return cand_snapshot, cand_res.stdout

    def negative(
        self,
        name,
        arguments,
        diagnostic=None,
        expected_returncode=1,
        setup=None,
        check=None,
        flags=(),
        address_space_mb=None,
    ):
        if self.skip_if_incompatible_rlimit(name, address_space_mb):
            return None
        self.record(arguments)
        self.covered_flags.update(flags)
        cwd = self.fresh_cwd("candidate_negative", name)
        if setup is not None:
            if setup(cwd) is DEV_FULL_SKIP:
                self.skipped.append((name, DEV_FULL_SKIP_REASON))
                return None
        result = self.step(
            self.binary,
            arguments,
            cwd,
            "neg",
            expected_returncode=expected_returncode,
            address_space_mb=address_space_mb,
        )
        combined = result.stdout + "\n" + result.stderr
        if diagnostic is not None and diagnostic not in combined:
            raise AssertionError(
                f"{name}: missing diagnostic {diagnostic!r}\n{combined[-2500:]}"
            )
        if check is not None:
            check(cwd, self.binary)
        self.negative_count += 1
        return cwd, result


def make_meta_cells(probe_list, snp_list, seed, skip_mod=0, skip_rem=-1):
    pidx = {probe["id"]: idx for idx, probe in enumerate(probe_list)}
    sidx = {snp["id"]: idx for idx, snp in enumerate(snp_list)}
    cells = {}
    for pi, probe in enumerate(probe_list):
        for si, snp in enumerate(snp_list):
            if snp["chr"] != probe["chr"]:
                continue
            if abs(snp["bp"] - probe["bp"]) > 2_000_000:
                continue
            if skip_mod and (pi * 3 + si * 5 + seed) % skip_mod == skip_rem:
                continue
            beta = 0.01 * ((((pi + 1 + seed) * 5 + (si + 2) * 7) % 17) - 8)
            se = 0.035 + 0.003 * ((pi + 2 * si + seed) % 5)
            cells[(pi, si)] = (f32(beta), f32(se))
    return cells, pidx, sidx


def build_fixtures(input_dir, lists_dir):
    input_dir = Path(input_dir)
    lists_dir = Path(lists_dir)

    # ----- Meta cohorts: base dense A, sparse B with an allele flip and
    # an extra probe/SNP only present in B.
    base_snps = [
        {"chr": 1, "id": "rs1", "gd": 0, "bp": 1_000_000, "a1": "A", "a2": "G", "freq": 0.20},
        {"chr": 1, "id": "rs2", "gd": 0, "bp": 1_020_000, "a1": "C", "a2": "T", "freq": 0.30},
        {"chr": 1, "id": "rs3", "gd": 0, "bp": 1_050_000, "a1": "G", "a2": "A", "freq": 0.40},
        {"chr": 1, "id": "rs4", "gd": 0, "bp": 1_200_000, "a1": "A", "a2": "C", "freq": -9.0},
        {"chr": 1, "id": "rs5", "gd": 0, "bp": 1_500_000, "a1": "T", "a2": "C", "freq": 0.25},
        {"chr": 2, "id": "rs6", "gd": 0, "bp": 2_000_000, "a1": "A", "a2": "G", "freq": 0.35},
        {"chr": 23, "id": "rs7", "gd": 0, "bp": 3_000_000, "a1": "C", "a2": "T", "freq": 0.45},
    ]
    base_probes = [
        {"chr": 1, "id": "P1", "gd": 0, "bp": 1_000_000, "gene": "G1", "orien": "+"},
        {"chr": 1, "id": "P2", "gd": 0, "bp": 1_300_000, "gene": "G2", "orien": "-"},
        {"chr": 23, "id": "P3", "gd": 0, "bp": 3_000_000, "gene": "G3", "orien": "*"},
    ]
    meta_a_probes = list(base_probes)
    meta_a_snps = list(base_snps)
    meta_a_cells, _, _ = make_meta_cells(meta_a_probes, meta_a_snps, seed=1, skip_mod=11, skip_rem=6)
    prefix_a = input_dir / "meta_a_dense"
    write_dense_besd(prefix_a, meta_a_snps, meta_a_probes, meta_a_cells)

    meta_b_snps = [dict(snp) for snp in base_snps]
    for snp in meta_b_snps:
        if snp["id"] == "rs3":
            snp["a1"], snp["a2"] = "A", "G"
    meta_b_snps.append(
        {"chr": 1, "id": "rsX", "gd": 0, "bp": 1_100_000, "a1": "G", "a2": "T", "freq": 0.33}
    )
    meta_b_snps.sort(key=lambda snp: (snp["chr"], snp["bp"]))
    meta_b_probes = list(base_probes) + [
        {"chr": 1, "id": "P4", "gd": 0, "bp": 1_100_000, "gene": "G4", "orien": "+"}
    ]
    meta_b_probes.sort(key=lambda probe: (probe["chr"], probe["bp"]))
    meta_b_cells, _, _ = make_meta_cells(meta_b_probes, meta_b_snps, seed=4, skip_mod=13, skip_rem=7)
    prefix_b = input_dir / "meta_b_sparse"
    write_sparse_besd(prefix_b, meta_b_snps, meta_b_probes, meta_b_cells)

    meta_list = lists_dir / "meta_pair.list"
    write_lines(meta_list, [str(prefix_a), str(prefix_b)])
    meta_extract_probes = lists_dir / "meta_extract_probes.txt"
    write_lines(meta_extract_probes, ["P1", "P2"])
    meta_exclude_snps = lists_dir / "meta_exclude_snps.txt"
    write_lines(meta_exclude_snps, ["rs2", "rsX"])
    meta_extract_snps = lists_dir / "meta_extract_snps.txt"
    write_lines(meta_extract_snps, ["rs1", "rs3", "rs7"])
    meta_single_list = lists_dir / "meta_single.list"
    write_lines(meta_single_list, [str(prefix_a)])
    meta_empty_list = lists_dir / "meta_empty.list"
    write_lines(meta_empty_list, [])

    # ----- Conflict fixtures for combine_epi/combine_esi errors.
    conflict_snp = {"chr": 1, "id": "sx", "gd": 0, "bp": 1_000_000, "a1": "A", "a2": "G", "freq": 0.2}
    conflict_snp_alt = dict(conflict_snp)
    conflict_snp_alt["bp"] = 1_000_100
    conflict_probe = {"chr": 1, "id": "PX", "gd": 0, "bp": 1_000_000, "gene": "GX", "orien": "+"}
    conflict_probe_alt = dict(conflict_probe)
    conflict_probe_alt["bp"] = 1_000_100
    conflict_cells = {(0, 0): (f32(0.1), f32(0.05))}
    conflict_probe_a = input_dir / "conflict_probe_a"
    conflict_probe_b = input_dir / "conflict_probe_b"
    write_dense_besd(conflict_probe_a, [conflict_snp], [conflict_probe], conflict_cells)
    write_dense_besd(conflict_probe_b, [conflict_snp], [conflict_probe_alt], conflict_cells)
    conflict_snp_a = input_dir / "conflict_snp_a"
    conflict_snp_b = input_dir / "conflict_snp_b"
    write_dense_besd(conflict_snp_a, [conflict_snp], [conflict_probe], conflict_cells)
    write_dense_besd(conflict_snp_b, [conflict_snp_alt], [conflict_probe], conflict_cells)
    conflict_list_probe = lists_dir / "conflict_probe.list"
    write_lines(conflict_list_probe, [str(conflict_probe_a), str(conflict_probe_b)])
    conflict_list_snp = lists_dir / "conflict_snp.list"
    write_lines(conflict_list_snp, [str(conflict_snp_a), str(conflict_snp_b)])

    # ----- Allele mismatch fixture (one SNP succeeds, one SNP is excluded).
    allele_snps_a = [
        {"chr": 1, "id": "rsOK", "gd": 0, "bp": 1_000_000, "a1": "A", "a2": "G", "freq": 0.2},
        {"chr": 1, "id": "rsBAD", "gd": 0, "bp": 1_020_000, "a1": "A", "a2": "G", "freq": 0.3},
    ]
    allele_snps_b = [
        dict(allele_snps_a[0]),
        {"chr": 1, "id": "rsBAD", "gd": 0, "bp": 1_020_000, "a1": "C", "a2": "T", "freq": 0.3},
    ]
    allele_cells = {(0, 0): (f32(0.1), f32(0.05)), (0, 1): (f32(0.2), f32(0.05))}
    allele_a = input_dir / "meta_allele_a"
    allele_b = input_dir / "meta_allele_b"
    write_dense_besd(allele_a, allele_snps_a, [conflict_probe], allele_cells)
    write_sparse_besd(allele_b, allele_snps_b, [conflict_probe], allele_cells)
    allele_list = lists_dir / "meta_allele.list"
    write_lines(allele_list, [str(allele_a), str(allele_b)])

    # ----- Bulk metadata for write-failure branch coverage.
    bulk_count = 700
    bulk_snps = [
        {
            "chr": 1,
            "id": f"bulk_snp_{i:04d}_padding",
            "gd": 0,
            "bp": 1_000_000 + i * 1_000,
            "a1": "A",
            "a2": "G",
            "freq": 0.25,
        }
        for i in range(bulk_count)
    ]
    bulk_probes = [
        {
            "chr": 1,
            "id": f"bulk_probe_{i:04d}_padding",
            "gd": 0,
            "bp": 1_000_000 + i * 1_000,
            "gene": "GENEBULK",
            "orien": "+",
        }
        for i in range(bulk_count)
    ]
    bulk_a = input_dir / "bulk_a"
    bulk_b = input_dir / "bulk_b"
    write_sparse_besd(bulk_a, bulk_snps, bulk_probes, {})
    write_sparse_besd(bulk_b, bulk_snps, bulk_probes, {})
    bulk_mismatch_snps = [dict(snp) for snp in bulk_snps]
    for snp in bulk_mismatch_snps:
        snp["a1"], snp["a2"] = "C", "T"
    bulk_b_mismatch = input_dir / "bulk_b_mismatch"
    write_sparse_besd(bulk_b_mismatch, bulk_mismatch_snps, bulk_probes, {})
    bulk_list = lists_dir / "bulk.list"
    write_lines(bulk_list, [str(bulk_a), str(bulk_b)])
    bulk_mismatch_list = lists_dir / "bulk_mismatch.list"
    write_lines(bulk_mismatch_list, [str(bulk_a), str(bulk_b_mismatch)])

    # ----- Dense file with an empty .esi file (extract_prb_dense empty error).
    dense_no_esi_a = input_dir / "dense_no_esi_a"
    write_dense_besd(
        dense_no_esi_a,
        [],
        [{"chr": 1, "id": "P0", "gd": 0, "bp": 1_000_000, "gene": "G0", "orien": "+"}],
        {},
    )
    dense_no_esi_b = input_dir / "dense_no_esi_b"
    write_dense_besd(
        dense_no_esi_b,
        [{"chr": 1, "id": "s1", "gd": 0, "bp": 1_000_000, "a1": "A", "a2": "G", "freq": 0.2}],
        [{"chr": 1, "id": "P0", "gd": 0, "bp": 1_000_000, "gene": "G0", "orien": "+"}],
        {(0, 0): (f32(0.1), f32(0.05))},
    )
    dense_no_esi_list = lists_dir / "dense_no_esi.list"
    write_lines(dense_no_esi_list, [str(dense_no_esi_a), str(dense_no_esi_b)])

    # ----- Old / missing / truncated BESD header fixtures.
    old_a = input_dir / "old_format_a"
    old_b = input_dir / "old_format_b"
    for prefix in (old_a, old_b):
        header = [0x40000000] + [-9] * 15
        write_bytes(with_ext(prefix, ".besd"), struct.pack("=16i", *header))
    old_list = lists_dir / "old_format.list"
    write_lines(old_list, [str(old_a), str(old_b)])

    missing_prefix = input_dir / "missing_besd_prefix"
    missing_list = lists_dir / "missing_besd.list"
    write_lines(missing_list, [str(missing_prefix), str(prefix_b)])

    truncated_prefix = input_dir / "truncated_besd_prefix"
    write_lines(with_ext(truncated_prefix, ".epi"), [epi_line(base_probes[0])])
    write_lines(with_ext(truncated_prefix, ".esi"), [esi_line(base_snps[0])])
    write_bytes(with_ext(truncated_prefix, ".besd"), b"\x01\x02")
    truncated_list = lists_dir / "truncated_besd.list"
    write_lines(truncated_list, [str(truncated_prefix), str(prefix_b)])

    # ----- MeCS three-cohort fixture covering correlation fallback, submatrix,
    # singular, negative-denominator, and insufficient-null-SNP probes.
    mecs_snps = [
        {
            "chr": 1,
            "id": f"sci{i}",
            "gd": 0,
            "bp": 1_000_000 + i * 10_000,
            "a1": "A",
            "a2": "G",
            "freq": 0.25,
        }
        for i in range(6)
    ]
    mecs_probes = [
        {"chr": 1, "id": "M_PARTIAL", "gd": 0, "bp": 1_020_000, "gene": "MG1", "orien": "+"},
        {"chr": 1, "id": "M_SING", "gd": 0, "bp": 1_030_000, "gene": "MG2", "orien": "-"},
        {"chr": 1, "id": "M_FEW", "gd": 0, "bp": 1_040_000, "gene": "MG3", "orien": "+"},
        {"chr": 1, "id": "M_NEG", "gd": 0, "bp": 1_050_000, "gene": "MG4", "orien": "-"},
    ]
    partial_a = [0.01, -0.02, 0.03, -0.01, 0.02, -0.03]
    partial_b = [0.008, -0.015, 0.025, 0.005, -0.01, -0.02]
    sing_vals = [0.01, 0.02, 0.03, 0.04, 0.05, 0.06]
    neg_a = [0.01, -0.02, 0.03, -0.04, 0.02, -0.03]
    neg_b = [-0.01, 0.02, -0.03, 0.04, -0.02, 0.03]
    neg_c = [0.5, 0.6, 0.7, 0.8, 0.9, 1.0]
    mecs_cells = [{}, {}, {}]
    for k in range(6):
        mecs_cells[0][(0, k)] = (f32(partial_a[k]), f32(0.04))
        mecs_cells[1][(0, k)] = (f32(partial_b[k]), f32(0.04))
        if k < 2:
            mecs_cells[2][(0, k)] = (f32(partial_a[k]), f32(0.04))
        mecs_cells[0][(1, k)] = (f32(sing_vals[k]), f32(0.04))
        mecs_cells[1][(1, k)] = (f32(sing_vals[k]), f32(0.04))
        mecs_cells[2][(1, k)] = (f32(sing_vals[k]), f32(0.04))
        if k < 2:
            mecs_cells[0][(2, k)] = (f32(partial_a[k]), f32(0.04))
            mecs_cells[1][(2, k)] = (f32(partial_b[k]), f32(0.04))
            mecs_cells[2][(2, k)] = (f32(partial_a[k]), f32(0.04))
        mecs_cells[0][(3, k)] = (f32(neg_a[k]), f32(0.04))
        mecs_cells[1][(3, k)] = (f32(neg_b[k]), f32(0.04))
        mecs_cells[2][(3, k)] = (f32(neg_c[k]), f32(0.04))
    mecs_prefixes = [input_dir / f"mecs3_{name}" for name in ("a", "b", "c")]
    for prefix, cells in zip(mecs_prefixes, mecs_cells):
        write_dense_besd(prefix, mecs_snps, mecs_probes, cells)
    mecs_list = lists_dir / "mecs3.list"
    write_lines(mecs_list, [str(prefix) for prefix in mecs_prefixes])
    mecs_single_list = lists_dir / "mecs3_single.list"
    write_lines(mecs_single_list, [str(mecs_prefixes[0])])

    # Sparse cohort whose probe block has zero stored values (num == 0 path).
    empty_probe_snps = [
        {"chr": 1, "id": "eps", "gd": 0, "bp": 1_000_000, "a1": "A", "a2": "G", "freq": 0.2}
    ]
    empty_probe_probes = [
        {"chr": 1, "id": "E_EMPTY", "gd": 0, "bp": 1_000_000, "gene": "EG", "orien": "+"}
    ]
    empty_probe_a = input_dir / "empty_probe_a"
    empty_probe_b = input_dir / "empty_probe_b"
    write_sparse_besd(empty_probe_a, empty_probe_snps, empty_probe_probes, {})
    write_sparse_besd(
        empty_probe_b,
        empty_probe_snps,
        empty_probe_probes,
        {(0, 0): (f32(0.25), f32(0.05))},
    )
    empty_probe_list = lists_dir / "empty_probe.list"
    write_lines(empty_probe_list, [str(empty_probe_a), str(empty_probe_b)])

    # ----- Query / est-n / recode fixtures.
    query_snps = [
        {"chr": 1, "id": "q1", "gd": 0, "bp": 1_000_000, "a1": "A", "a2": "G", "freq": 0.20},
        {"chr": 1, "id": "q2", "gd": 0, "bp": 1_020_000, "a1": "C", "a2": "T", "freq": 0.30},
        {"chr": 1, "id": "q3", "gd": 0, "bp": 1_040_000, "a1": "G", "a2": "A", "freq": 0.40},
        {"chr": 1, "id": "q4", "gd": 0, "bp": 1_060_000, "a1": "A", "a2": "C", "freq": 0.50},
        {"chr": 1, "id": "q5", "gd": 0, "bp": 1_200_000, "a1": "T", "a2": "C", "freq": -9.0},
        {"chr": 2, "id": "q6", "gd": 0, "bp": 2_000_000, "a1": "A", "a2": "G", "freq": 0.35},
        {"chr": 23, "id": "q7", "gd": 0, "bp": 3_000_000, "a1": "C", "a2": "T", "freq": 0.45},
    ]
    query_probes = [
        {"chr": 1, "id": "QP1", "gd": 0, "bp": 1_010_000, "gene": "QG1", "orien": "+"},
        {"chr": 1, "id": "QP2", "gd": 0, "bp": 1_210_000, "gene": "QG2", "orien": "-"},
        {"chr": 2, "id": "QP3", "gd": 0, "bp": 2_000_000, "gene": "QG3", "orien": "*"},
    ]
    query_cells = {}
    target_n = 20_000.0
    y0 = 0.02
    for k in range(4):
        x2 = 20.0 + 3.5 * k
        se2 = y0 - x2 / target_n
        beta = math.sqrt(x2 + se2)
        se = math.sqrt(se2)
        query_cells[(0, k)] = (f32(beta), f32(se))
        query_cells[(1, k)] = (f32(beta * 1.05), f32(se))
    query_cells[(0, 4)] = (f32(0.1), f32(0.05))
    query_cells[(0, 5)] = (f32(0.2), f32(0.05))
    query_cells[(1, 4)] = (f32(0.15), f32(0.05))
    query_cells[(2, 5)] = (f32(30.0), f32(0.05))
    query_cells[(2, 6)] = (f32(-0.3), f32(0.06))
    q_dense = input_dir / "query_dense"
    q_sparse = input_dir / "query_sparse"
    write_dense_besd(q_dense, query_snps, query_probes, query_cells, sample_size=500)
    write_sparse_besd(q_sparse, query_snps, query_probes, query_cells, sample_size=500)
    q_empty_sparse = input_dir / "query_empty_sparse"
    write_sparse_besd(q_empty_sparse, query_snps, query_probes, {})
    q_empty_list = lists_dir / "query_empty.list"
    write_lines(q_empty_list, [str(q_empty_sparse)])
    q_combined_list = lists_dir / "query_pair.list"
    write_lines(q_combined_list, [str(q_dense), str(q_sparse)])
    empty_list = lists_dir / "empty.list"
    write_lines(empty_list, [])

    edge_snps = [
        {"chr": 1, "id": "e1", "gd": 0, "bp": 1_000_000, "a1": "A", "a2": "G", "freq": 0.2},
        {"chr": 1, "id": "e2", "gd": 0, "bp": 1_010_000, "a1": "C", "a2": "T", "freq": 0.3},
    ]
    edge_probes = [
        {"chr": 1, "id": "EP1", "gd": 0, "bp": 1_000_000, "gene": "EG1", "orien": "+"}
    ]
    edge_cells = {
        (0, 0): (f32(0.0), f32(0.0)),
        (0, 1): (f32(1.0e10), f32(1.0e-5)),
    }
    edge_dense = input_dir / "edge_dense"
    edge_sparse = input_dir / "edge_sparse"
    write_dense_besd(edge_dense, edge_snps, edge_probes, edge_cells)
    write_sparse_besd(edge_sparse, edge_snps, edge_probes, edge_cells)

    q_snp_extract = lists_dir / "q_extract_snps.txt"
    write_lines(q_snp_extract, ["q1", "q2", "q3", "q5", "q6"])
    q_snp_exclude = lists_dir / "q_exclude_snps.txt"
    write_lines(q_snp_exclude, ["q2", "q6"])
    q_probe_extract = lists_dir / "q_extract_probes.txt"
    write_lines(q_probe_extract, ["QP1", "QP2"])
    q_probe_exclude = lists_dir / "q_exclude_probes.txt"
    write_lines(q_probe_exclude, ["QP2"])
    q_gene_list = lists_dir / "q_genes.txt"
    write_lines(q_gene_list, ["QG1"])
    est_probe_filter = lists_dir / "est_probe_filter.txt"
    write_lines(est_probe_filter, ["QP1"])
    est_snp_extract = lists_dir / "est_snp_extract.txt"
    write_lines(est_snp_extract, ["q1", "q2", "q3", "q4"])
    est_snp_exclude = lists_dir / "est_snp_exclude.txt"
    write_lines(est_snp_exclude, ["q2"])
    est_list_one = lists_dir / "est_list_one.txt"
    write_lines(est_list_one, [str(q_dense)])
    est_list_pair = lists_dir / "est_list_pair.txt"
    write_lines(est_list_pair, [str(q_dense), str(q_sparse)])
    snp_probe_target = lists_dir / "q_snp_probe.txt"
    write_lines(snp_probe_target, ["q2\tQP1"])

    # ----- PLINK/BLD fixture and derived long-name / SMR-BLD fixtures.
    bfile_prefix = input_dir / "plink_ref"
    bfile_snps, bfile_dosages, bld_fixture = write_plink_fixture(bfile_prefix, ld_wind=100)
    bld_r2_fixture = Path(str(bld_fixture) + "_r2")
    long_prefix = input_dir / "plink_long"
    long_id = write_long_name_plink_fixture(bfile_prefix, long_prefix)

    bld_esi_snps = [
        dict(snp)
        for snp in read_esi(bld_fixture)
    ]
    # Dense eQTL BESDs with strong cis effects and different top SNPs.
    smr_epi = [{"chr": 1, "id": "BP1", "gd": 0, "bp": 160_000, "gene": "BG1", "orien": "+"}]
    smr_eqtl_dense = {}
    for tag, top_id in (("top_late", "rs4"), ("top_first", "rs1")):
        cells = {}
        for si, snp in enumerate(bld_esi_snps):
            if snp["chr"] != 1:
                continue
            beta = 0.5 if snp["id"] == top_id else 0.3
            cells[(0, si)] = (f32(beta), f32(0.01))
        prefix = input_dir / f"smr_eqtl_{tag}"
        write_dense_besd(prefix, bld_esi_snps, smr_epi, cells)
        smr_eqtl_dense[tag] = prefix
    gwas_path = input_dir / "smr_gwas.ma"
    gwas_rows = ["SNP\tA1\tA2\tfreq\tb\tse\tp\tN"]
    for snp in bld_esi_snps:
        gwas_rows.append(
            "\t".join(
                str(value)
                for value in (
                    snp["id"],
                    snp["a1"],
                    snp["a2"],
                    format(snp["freq"], ".10g"),
                    0.5,
                    0.05,
                    1e-5,
                    1000,
                )
            )
        )
    write_lines(gwas_path, gwas_rows)
    # Corrupt BLD copy: all columns patched huge to force fseek failures.
    bld_corrupt = input_dir / "bld_corrupt_cols"
    copy_pair(bld_fixture, bld_corrupt, suffixes=(".esi", ".bld"))
    bld_bytes = bytearray(with_ext(bld_corrupt, ".bld").read_bytes())
    col_count = len(bld_esi_snps) + 1
    for idx in range(col_count):
        struct.pack_into("=Q", bld_bytes, RESERVED_UNITS * 4 + 8 + idx * 8, 1 << 61)
    write_bytes(with_ext(bld_corrupt, ".bld"), bld_bytes)

    # BLD query filter lists.
    bld_extract = lists_dir / "bld_extract.txt"
    write_lines(bld_extract, ["rs2", "rs4", "rs6", "rs7"])
    bld_exclude = lists_dir / "bld_exclude.txt"
    write_lines(bld_exclude, ["rs4"])

    return {
        "meta_a": {
            "prefix": prefix_a,
            "probes": meta_a_probes,
            "snps": meta_a_snps,
            "cells": meta_a_cells,
        },
        "meta_b": {
            "prefix": prefix_b,
            "probes": meta_b_probes,
            "snps": meta_b_snps,
            "cells": meta_b_cells,
        },
        "meta_list": meta_list,
        "meta_extract_probes": meta_extract_probes,
        "meta_exclude_snps": meta_exclude_snps,
        "meta_extract_snps": meta_extract_snps,
        "meta_single_list": meta_single_list,
        "meta_empty_list": meta_empty_list,
        "conflict_list_probe": conflict_list_probe,
        "conflict_list_snp": conflict_list_snp,
        "allele_list": allele_list,
        "allele_bad_snp": "rsBAD",
        "bulk_list": bulk_list,
        "bulk_mismatch_list": bulk_mismatch_list,
        "dense_no_esi_list": dense_no_esi_list,
        "old_list": old_list,
        "missing_list": missing_list,
        "truncated_list": truncated_list,
        "mecs_list": mecs_list,
        "mecs_single_list": mecs_single_list,
        "mecs_prefixes": mecs_prefixes,
        "empty_probe_list": empty_probe_list,
        "q_dense": q_dense,
        "q_sparse": q_sparse,
        "q_empty_sparse": q_empty_sparse,
        "q_empty_list": q_empty_list,
        "q_combined_list": q_combined_list,
        "empty_list": empty_list,
        "edge_dense": edge_dense,
        "edge_sparse": edge_sparse,
        "q_snps": query_snps,
        "q_probes": query_probes,
        "q_cells": query_cells,
        "q_snp_extract": q_snp_extract,
        "q_snp_exclude": q_snp_exclude,
        "q_probe_extract": q_probe_extract,
        "q_probe_exclude": q_probe_exclude,
        "q_gene_list": q_gene_list,
        "est_probe_filter": est_probe_filter,
        "est_snp_extract": est_snp_extract,
        "est_snp_exclude": est_snp_exclude,
        "est_list_one": est_list_one,
        "est_list_pair": est_list_pair,
        "snp_probe_target": snp_probe_target,
        "bfile_prefix": bfile_prefix,
        "bfile_snps": bfile_snps,
        "bfile_dosages": bfile_dosages,
        "bld_fixture": bld_fixture,
        "bld_r2_fixture": bld_r2_fixture,
        "long_prefix": long_prefix,
        "long_id": long_id,
        "bld_esi_snps": bld_esi_snps,
        "smr_eqtl_dense": smr_eqtl_dense,
        "gwas_path": gwas_path,
        "bld_corrupt": bld_corrupt,
        "bld_extract": bld_extract,
        "bld_exclude": bld_exclude,
    }


# ---------------------------------------------------------------------------
# Checkers
# ---------------------------------------------------------------------------


def check_meta_result(prefix, cohorts, cis_kb, failed_expected=None):
    besd = read_besd(prefix)
    epi = read_epi(prefix)
    esi = read_esi(prefix)
    if besd["type"] != SPARSE_FILE_TYPE_3:
        raise AssertionError(f"{prefix}: meta output must be sparse type 3")
    if len(esi) != besd["snp_count"] or len(epi) != besd["probe_count"]:
        raise AssertionError(f"{prefix}: ESI/EPI dimensions disagree with BESD")
    if [(row["chr"], row["bp"]) for row in epi] != sorted((row["chr"], row["bp"]) for row in epi):
        raise AssertionError(f"{prefix}: EPI not sorted by (chr, bp)")
    if [(row["chr"], row["bp"]) for row in esi] != sorted((row["chr"], row["bp"]) for row in esi):
        raise AssertionError(f"{prefix}: ESI not sorted by (chr, bp)")

    cohort_info = []
    for cohort in cohorts:
        cells_by_name = {}
        for (pi, si), pair in cohort["cells"].items():
            if abs(pair[1] + 9.0) <= 1e-6:
                continue
            cells_by_name[
                (cohort["probes"][pi]["id"], cohort["snps"][si]["id"])
            ] = pair
        cohort_info.append(
            {
                "cells": cells_by_name,
                "alleles": {snp["id"]: (snp["a1"], snp["a2"]) for snp in cohort["snps"]},
                "probes": {probe["id"] for probe in cohort["probes"]},
            }
        )

    expected = {}
    for mi, mprobe in enumerate(epi):
        for mj, msnp in enumerate(esi):
            if msnp["chr"] != mprobe["chr"]:
                continue
            if abs(msnp["bp"] - mprobe["bp"]) > cis_kb * 1000:
                continue
            observations = []
            for info in cohort_info:
                if mprobe["id"] not in info["probes"]:
                    continue
                pair = info["cells"].get((mprobe["id"], msnp["id"]))
                if pair is None:
                    continue
                ca1, ca2 = info["alleles"][msnp["id"]]
                if (msnp["a1"], msnp["a2"]) == (ca1, ca2):
                    sign = 1.0
                elif (msnp["a1"], msnp["a2"]) == (ca2, ca1):
                    sign = -1.0
                else:
                    raise AssertionError(
                        f"{prefix}: incompatible alleles for {msnp['id']}: "
                        f"{(msnp['a1'], msnp['a2'])} vs {(ca1, ca2)}"
                    )
                observations.append((pair[0] * sign, pair[1]))
            if not observations:
                continue
            if len(observations) == 1:
                expected_beta, expected_se = observations[0]
            else:
                weights = [1.0 / (se * se) for _, se in observations]
                weight_sum = sum(weights)
                expected_beta = sum(w * obs[0] for w, obs in zip(weights, observations)) / weight_sum
                expected_se = 1.0 / math.sqrt(weight_sum)
            expected[(mi, mj)] = (expected_beta, expected_se)

    actual_keys = set(besd["cells"])
    if actual_keys != set(expected):
        missing = sorted(set(expected) - actual_keys)[:5]
        extra = sorted(actual_keys - set(expected))[:5]
        raise AssertionError(
            f"{prefix}: meta cells mismatch (got {len(actual_keys)}, expected {len(expected)}); "
            f"missing={missing} extra={extra}"
        )
    for key, (exp_beta, exp_se) in expected.items():
        act_beta, act_se = besd["cells"][key]
        assert_close(act_beta, exp_beta, f"{prefix} beta {key}")
        assert_close(act_se, exp_se, f"{prefix} se {key}")

    if failed_expected is not None:
        failed_path = Path(prefix).parent / "failed.snp.list"
        if not failed_path.is_file():
            raise AssertionError(f"{prefix}: missing failed.snp.list in working dir")
        failed_ids = failed_path.read_text(encoding="utf-8").split()
        if sorted(failed_ids) != sorted(failed_expected):
            raise AssertionError(f"{prefix}: failed.snp.list {failed_ids} != {failed_expected}")


def check_mecs_diagnostics(cwd, binary=None):
    prefix = cwd / "out"
    besd = read_besd(prefix)
    if besd["type"] != SPARSE_FILE_TYPE_3:
        raise AssertionError("MeCS output must be sparse type 3")
    epi = read_epi(prefix)
    esi = read_esi(prefix)
    if {row["id"] for row in epi} != {"M_PARTIAL", "M_SING", "M_FEW", "M_NEG"}:
        raise AssertionError("MeCS output probes mismatch")
    if len(esi) != 6:
        raise AssertionError("MeCS output SNP count mismatch")
    nmecs_path = cwd / "out.nmecs4.probe.list"
    noninv_path = cwd / "out.non-invertible.probe.list"
    neg_path = cwd / "out.negative.probe.list"
    for path in (nmecs_path, noninv_path, neg_path):
        if not path.is_file():
            raise AssertionError(f"Missing expected MeCS diagnostic {path}")
    if nmecs_path.read_text(encoding="utf-8").split() != ["M_FEW"]:
        raise AssertionError(f"Unexpected nmecs probe list: {nmecs_path.read_text(encoding='utf-8')}")
    if "M_SING" not in noninv_path.read_text(encoding="utf-8").split():
        raise AssertionError("M_SING should be reported as non-invertible")
    if "M_NEG" not in neg_path.read_text(encoding="utf-8").split():
        raise AssertionError("M_NEG should be reported as negative-denominator")


def check_mecs_queryable(cwd, binary, suite):
    check_mecs_diagnostics(cwd)
    suite.step(
        binary,
        ["--beqtl-summary", cwd / "out", "--query", "1", "--out", cwd / "q"],
        cwd,
        "query",
    )
    names, rows = read_table(cwd / "q.txt")
    if not names:
        raise AssertionError("MeCS query output has no header")
    if not rows:
        raise AssertionError("MeCS query output unexpectedly empty")


def check_query_pairs(path, expected_pairs):
    names, rows = read_table(path)
    expected_header = [
        "SNP",
        "Chr",
        "BP",
        "A1",
        "A2",
        "Freq",
        "Probe",
        "Probe_Chr",
        "Probe_bp",
        "Gene",
        "Orientation",
        "b",
        "SE",
        "p",
    ]
    if names != expected_header:
        raise AssertionError(f"{path}: unexpected query header {names}")
    actual = {(row["Probe"], row["SNP"]) for row in rows}
    if actual != set(expected_pairs):
        raise AssertionError(
            f"{path}: query pairs {sorted(actual)} != expected {sorted(expected_pairs)}"
        )


def expected_query_cells(snps, probes, cells, probe_ids, snp_ids):
    pidx = {probe["id"]: i for i, probe in enumerate(probes)}
    sidx = {snp["id"]: i for i, snp in enumerate(snps)}
    result = set()
    for pid in probe_ids:
        for sid in snp_ids:
            key = (pidx[pid], sidx[sid])
            if key in cells and abs(cells[key][1] + 9.0) > 1e-6:
                result.add((pid, sid))
    return result


def check_bld_query(path, expected_pairs, esi_ids, squared=False):
    lines = [line for line in Path(path).read_text(encoding="utf-8").splitlines() if line.strip()]
    expected_header = "\t".join(
        ("CHR_A", "BP_A", "SNP_A", "CHR_B", "BP_B", "SNP_B", "R2" if squared else "R")
    )
    if not lines or lines[0] != expected_header:
        raise AssertionError(f"{path}: unexpected BLD query header {lines[:1]}")
    index = {rs: i for i, rs in enumerate(esi_ids)}
    actual = set()
    for line in lines[1:]:
        fields = line.split()
        if len(fields) != 7:
            raise AssertionError(f"{path}: malformed BLD query row: {line}")
        actual.add((index[fields[2]], index[fields[5]]))
    if actual != set(expected_pairs):
        raise AssertionError(f"{path}: BLD pairs mismatch: got {len(actual)} expected {len(expected_pairs)}")


def expected_bld_query_pairs(bld_prefix, include_indices, ld_wind_option=4000):
    header, columns, _ = read_bld(bld_prefix)
    esi = read_esi(bld_prefix)
    ldwind = min(header[3], ld_wind_option)
    pairs = set()
    if len(include_indices) == 1:
        sid = include_indices[0]
        for i in range(sid):
            if (
                esi[i]["chr"] == esi[sid]["chr"]
                and esi[sid]["bp"] - esi[i]["bp"] < ldwind * 1000
            ):
                pairs.add((i, sid))
    for sid in include_indices:
        num = columns[sid + 1] - columns[sid]
        for j in range(num):
            pairs.add((sid, sid + j + 1))
    return pairs


def parse_bld_query_pairs(path):
    lines = [line for line in Path(path).read_text(encoding="utf-8").splitlines() if line.strip()]
    return lines


# ---------------------------------------------------------------------------
# Scenario groups
# ---------------------------------------------------------------------------


def setup_copy_bld(source_prefix, destination_name="ds"):
    def setup(cwd):
        copy_pair(source_prefix, cwd / destination_name, suffixes=(".esi", ".bld"))

    return setup


def modify_esi_lines(path, mutator):
    lines = path.read_text(encoding="utf-8").splitlines()
    lines = mutator(lines)
    write_lines(path, lines)


def run_meta_scenarios(suite, fx):
    meta_a = fx["meta_a"]
    meta_b = fx["meta_b"]
    cohorts = [meta_a, meta_b]

    def check_meta_default(cwd, binary):
        check_meta_result(cwd / "out", cohorts, 2000)

    suite.positive(
        "meta_dense_sparse_default",
        [
            "--besd-flist",
            fx["meta_list"],
            "--meta",
            "--mmecs",
            "2",
            "--out",
            "out",
        ],
        check_meta_default,
        stdout_has=("Performing Meta analysis", "Only the data in the cis-region"),
    )

    def check_meta_cis(cwd, binary):
        check_meta_result(cwd / "out", cohorts, 100)

    suite.positive(
        "meta_cis_wind_100",
        [
            "--besd-flist",
            fx["meta_list"],
            "--meta",
            "--cis-wind",
            "100",
            "--out",
            "out",
        ],
        check_meta_cis,
        stdout_has=("--cis-wind 100 Kb", "Performing Meta analysis"),
    )

    def check_meta_filters(cwd, binary):
        check_meta_result(cwd / "out", [meta_a, meta_b], 2000)

    suite.positive(
        "meta_profile_filters",
        [
            "--besd-flist",
            fx["meta_list"],
            "--meta",
            "--extract-probe",
            fx["meta_extract_probes"],
            "--exclude-snp",
            fx["meta_exclude_snps"],
            "--extract-snp",
            fx["meta_extract_snps"],
            "--out",
            "out",
        ],
        check_meta_filters,
    )

    def check_allele_mismatch(cwd, binary):
        prefix = cwd / "out"
        besd = read_besd(prefix)
        esi = read_esi(prefix)
        if fx["allele_bad_snp"] in {row["id"] for row in esi}:
            raise AssertionError("Incompatible SNP leaked into meta output ESI")
        if besd["snp_count"] != 1:
            raise AssertionError("Expected exactly one retained SNP after allele mismatch")
        failed_path = cwd / "failed.snp.list"
        if not failed_path.is_file():
            raise AssertionError("Missing failed.snp.list")
        if failed_path.read_text(encoding="utf-8").split() != [fx["allele_bad_snp"]]:
            raise AssertionError("failed.snp.list content mismatch")

    suite.positive(
        "meta_allele_mismatch_failed_list",
        ["--besd-flist", fx["allele_list"], "--meta", "--out", "out"],
        check_allele_mismatch,
        stdout_has=("SNPs failed in allele check",),
    )

    suite.negative(
        "meta_neg_single_cohort_list",
        ["--besd-flist", fx["meta_single_list"], "--meta", "--out", "out"],
        "ERROR: at least two eQTL summary files are required in the list",
    )
    suite.negative(
        "meta_neg_empty_cohort_list",
        ["--besd-flist", fx["meta_empty_list"], "--meta", "--out", "out"],
        "ERROR: at least two eQTL summary files are required in the list",
    )
    suite.negative(
        "meta_neg_missing_list_file",
        ["--besd-flist", suite.lists_dir / "no_such_meta.list", "--meta", "--out", "out"],
        "can not open the file",
    )
    suite.negative(
        "meta_neg_old_besd_format",
        ["--besd-flist", fx["old_list"], "--meta", "--out", "out"],
        "ERROR: some BESDs are of old sparse format",
    )
    suite.negative(
        "meta_neg_missing_besd_header",
        ["--besd-flist", fx["missing_list"], "--meta", "--out", "out"],
        None,
    )
    suite.negative(
        "meta_neg_truncated_besd_header",
        ["--besd-flist", fx["truncated_list"], "--meta", "--out", "out"],
        "read failed!",
    )
    suite.negative(
        "meta_neg_conflicting_probe_position",
        ["--besd-flist", fx["conflict_list_probe"], "--meta", "--out", "out"],
        "ERROR: inconsistent physical position of probe",
    )
    suite.negative(
        "meta_neg_conflicting_snp_position",
        ["--besd-flist", fx["conflict_list_snp"], "--meta", "--out", "out"],
        "ERROR: inconsistent physical positions of the SNP",
    )
    suite.negative(
        "meta_neg_no_probe_selected",
        [
            "--besd-flist",
            fx["meta_list"],
            "--meta",
            "--extract-probe",
            suite.lists_dir / "no_such_probes.txt",
            "--out",
            "out",
        ],
        "ERROR: No probe to be included!",
        setup=lambda cwd: write_lines(suite.lists_dir / "no_such_probes.txt", ["NOT_A_PROBE"]),
    )
    suite.negative(
        "meta_neg_no_snp_selected",
        [
            "--besd-flist",
            fx["meta_list"],
            "--meta",
            "--extract-snp",
            suite.lists_dir / "no_such_snps.txt",
            "--out",
            "out",
        ],
        "ERROR: No SNP to be included!",
        setup=lambda cwd: write_lines(suite.lists_dir / "no_such_snps.txt", ["NOT_A_SNP"]),
    )
    suite.negative(
        "meta_neg_dense_empty_esi",
        ["--besd-flist", fx["dense_no_esi_list"], "--meta", "--out", "out"],
        "ERROR: .epi file or .esi file is empty. please check.",
    )

    # failed.snp.list open/write failures.
    suite.negative(
        "meta_neg_failed_list_open_error",
        ["--besd-flist", fx["allele_list"], "--meta", "--out", "out"],
        "ERROR: failed in open file failed.snp.list",
        setup=lambda cwd: block_as_directory(cwd / "failed.snp.list"),
    )
    suite.negative(
        "meta_neg_failed_list_write_error",
        ["--besd-flist", fx["bulk_mismatch_list"], "--meta", "--out", "out"],
        "ERROR: in writing file failed.snp.list",
        setup=lambda cwd: symlink_to_full(cwd / "failed.snp.list"),
    )

    # Output open/write failures for .epi/.esi/.besd.
    suite.negative(
        "meta_neg_epi_open_error",
        ["--besd-flist", fx["meta_list"], "--meta", "--out", "out"],
        None,
        setup=lambda cwd: block_as_directory(cwd / "out.epi"),
    )
    suite.negative(
        "meta_neg_esi_open_error",
        ["--besd-flist", fx["meta_list"], "--meta", "--out", "out"],
        None,
        setup=lambda cwd: block_as_directory(cwd / "out.esi"),
    )
    suite.negative(
        "meta_neg_besd_open_error",
        ["--besd-flist", fx["meta_list"], "--meta", "--out", "out"],
        None,
        setup=lambda cwd: block_as_directory(cwd / "out.besd"),
    )
    suite.negative(
        "meta_neg_epi_write_error",
        ["--besd-flist", fx["bulk_list"], "--meta", "--out", "out"],
        "ERROR: writing file out.epi failed.",
        setup=lambda cwd: symlink_to_full(cwd / "out.epi"),
    )
    suite.negative(
        "meta_neg_esi_write_error",
        ["--besd-flist", fx["bulk_list"], "--meta", "--out", "out"],
        "ERROR: writing file out.esi failed.",
        setup=lambda cwd: symlink_to_full(cwd / "out.esi"),
    )

    def check_empty_probe(cwd, binary):
        prefix = cwd / "out"
        besd = read_besd(prefix)
        if len(besd["cells"]) != 1:
            raise AssertionError(f"Expected one sparse empty-block meta cell, got {besd['cells']}")
        actual_beta, actual_se = besd["cells"][(0, 0)]
        assert_close(actual_beta, 0.25, "empty probe beta")
        assert_close(actual_se, 0.05, "empty probe se")

    suite.positive(
        "meta_sparse_empty_probe_block",
        ["--besd-flist", fx["empty_probe_list"], "--meta", "--out", "out"],
        check_empty_probe,
    )

    # MeCS positive diagnostics and list-file open failures.
    def check_mecs_and_query(cwd, binary):
        check_mecs_queryable(cwd, binary, suite)

    suite.positive(
        "mecs_three_cohort_diagnostics",
        [
            "--besd-flist",
            fx["mecs_list"],
            "--mecs",
            "--nmecs",
            "4",
            "--pmecs",
            "0.01",
            "--out",
            "out",
        ],
        check_mecs_and_query,
        stdout_has=("Performing MeCS analysis", "Estimate the cohort correlation"),
    )
    suite.positive(
        "mecs_pmecs_mmecs_extra_flags",
        [
            "--besd-flist",
            fx["mecs_list"],
            "--mecs",
            "--nmecs",
            "4",
            "--pmecs",
            "0.05",
            "--mmecs",
            "2",
            "--out",
            "out",
        ],
        check_mecs_diagnostics,
        stdout_has=("--pmecs 5.00e-02", "--mmecs"),
        compare_reference=True,
    )
    suite.negative(
        "mecs_neg_single_cohort_list",
        ["--besd-flist", fx["mecs_single_list"], "--mecs", "--out", "out"],
        "ERROR: at least two eQTL summary files are required in the list",
    )
    suite.negative(
        "mecs_neg_pmecs_out_of_range",
        [
            "--besd-flist",
            fx["mecs_list"],
            "--mecs",
            "--pmecs",
            "1.5",
            "--out",
            "out",
        ],
        "Error: --pmecs should be between 0 to 1.",
    )
    suite.negative(
        "mecs_neg_nmecs_zero",
        [
            "--besd-flist",
            fx["mecs_list"],
            "--mecs",
            "--nmecs",
            "0",
            "--out",
            "out",
        ],
        "Error: --nmecs should be over 0.",
    )
    suite.negative(
        "mecs_neg_nmecs_list_open_error",
        [
            "--besd-flist",
            fx["mecs_list"],
            "--mecs",
            "--nmecs",
            "4",
            "--pmecs",
            "0.01",
            "--out",
            "out",
        ],
        "ERROR: open file out.nmecs4.probe.list.",
        setup=lambda cwd: block_as_directory(cwd / "out.nmecs4.probe.list"),
    )
    suite.negative(
        "mecs_neg_noninvertible_list_open_error",
        [
            "--besd-flist",
            fx["mecs_list"],
            "--mecs",
            "--nmecs",
            "4",
            "--pmecs",
            "0.01",
            "--out",
            "out",
        ],
        "ERROR: open file out.non-invertible.probe.list.",
        setup=lambda cwd: block_as_directory(cwd / "out.non-invertible.probe.list"),
    )
    suite.negative(
        "mecs_neg_negative_list_open_error",
        [
            "--besd-flist",
            fx["mecs_list"],
            "--mecs",
            "--nmecs",
            "4",
            "--pmecs",
            "0.01",
            "--out",
            "out",
        ],
        "ERROR: open file out.negative.probe.list.",
        setup=lambda cwd: block_as_directory(cwd / "out.negative.probe.list"),
    )


def run_update_scenarios(suite, fx):
    q_dense = fx["q_dense"]

    def setup_update_epi_target(cwd):
        copy_triplet(q_dense, cwd / "ds")
        write_lines(
            with_ext(cwd / "ds", ".epi"),
            [
                "NA\tP_CHR_NA\t0\t1000\tG0\t+",
                "1\tP_DUP\t0\t2000\tG1\t+",
                "1\tP_DUP\t0\t3000\tG2\t-",
                "1\tP_BP_NA\t0\tNA\tG3\tNA",
                "1\tP_ORI\t0\t4000\tG4\t+",
            ],
        )
        write_lines(
            cwd / "ref.epi.txt",
            [
                "X\tP_CHR_NA\t0\t111\tNEWG\tNA",
                "25\tP_DUP\t0\t222\tGENE2\t+",
                "Y\tP_DUP_3\t0\t333\tGENE3\t-",
                "1\tUNKNOWN_PROBE\t0\t444\tIGNORED\t+",
            ],
        )

    def check_update_epi_positive(cwd, binary):
        rows = read_epi(cwd / "ds")
        if len(rows) != 5:
            raise AssertionError("update-epi row count changed")
        if rows[0]["chr"] != 23 or rows[0]["bp"] != 111 or rows[0]["gene"] != "NEWG":
            raise AssertionError(f"P_CHR_NA update incorrect: {rows[0]}")
        if rows[0]["orien"] != "*":
            raise AssertionError(f"NA orientation update should become '*': {rows[0]}")
        if rows[1]["id"] != "P_DUP" or rows[2]["id"] != "P_DUP_3":
            raise AssertionError(f"Duplicate probe rename missing: {[r['id'] for r in rows]}")
        if rows[1]["chr"] != 25 or rows[1]["bp"] != 222 or rows[1]["gene"] != "GENE2":
            raise AssertionError(f"P_DUP update incorrect: {rows[1]}")
        if rows[2]["chr"] != 24 or rows[2]["bp"] != 333 or rows[2]["gene"] != "GENE3":
            raise AssertionError(f"P_DUP_3 update incorrect: {rows[2]}")
        if rows[3]["bp"] != -9 or rows[3]["orien"] != "NA":
            raise AssertionError(f"NA target bp/orientation not preserved: {rows[3]}")
        if rows[4]["bp"] != 4000 or rows[4]["gene"] != "G4":
            raise AssertionError(f"Unmatched row was modified: {rows[4]}")
        if not with_ext(cwd / "ds", ".bak.epi").is_file():
            raise AssertionError("update-epi did not write .bak.epi")

    suite.positive(
        "update_epi_positive_na_duplicates_and_partial",
        ["--beqtl-summary", "ds", "--update-epi", "ref.epi.txt"],
        check_update_epi_positive,
        stdout_has=("3 of 5 probes are updated.", "Duplicated probe ID"),
        setup=setup_update_epi_target,
    )

    def setup_update_esi_target(cwd):
        copy_triplet(q_dense, cwd / "ds")
        write_lines(
            with_ext(cwd / "ds", ".esi"),
            [
                "NA\tS_CHR_NA\t0\t1000\tA\tG\t0.2",
                "1\tS_DUP\t0\t2000\tA\tG\tNA",
                "1\tS_DUP\t0\t3000\tC\tT\t0.3",
                "1\tS_BP_NA\t0\tNA\tG\tA\t0.4",
                "X\tS_X\t0\t5000\tT\tC",
            ],
        )
        write_lines(
            cwd / "ref.esi.txt",
            [
                "x\tS_X\t0\t555\tT\tC\t0.6",
                "25\tS_DUP\t0\t222\tC\tG\tNA",
                "Y\tS_DUP_3\t0\t333\tNA\tNA\t0.35",
                "2\tS_BP_NA\t9\t444\tA\tC",
                "1\tUNKNOWN_SNP\t0\t555\tA\tG\t0.1",
            ],
        )

    def check_update_esi_positive(cwd, binary):
        rows = read_esi(cwd / "ds")
        if len(rows) != 5:
            raise AssertionError("update-esi row count changed")
        if rows[0]["chr"] != -9 or rows[0]["bp"] != 1000:
            raise AssertionError(f"NA chr target not preserved: {rows[0]}")
        if rows[1]["id"] != "S_DUP" or rows[2]["id"] != "S_DUP_3":
            raise AssertionError(f"Duplicate SNP rename missing: {[r['id'] for r in rows]}")
        if rows[1]["chr"] != 25 or rows[1]["bp"] != 222:
            raise AssertionError(f"S_DUP update incorrect: {rows[1]}")
        if rows[1]["freq"] != -9.0:
            raise AssertionError(f"NA update freq should preserve -9/NA: {rows[1]}")
        if rows[2]["chr"] != 24 or rows[2]["bp"] != 333:
            raise AssertionError(f"S_DUP_3 update incorrect: {rows[2]}")
        if rows[2]["a1"] != "NA" or rows[2]["a2"] != "NA":
            raise AssertionError(f"NA alleles not written: {rows[2]}")
        assert_close(rows[2]["freq"], 0.35, "S_DUP_3 freq")
        if rows[3]["bp"] != 444 or rows[3]["chr"] != 2:
            raise AssertionError(f"S_BP_NA update incorrect: {rows[3]}")
        if rows[4]["chr"] != 23 or rows[4]["bp"] != 555:
            raise AssertionError(f"S_X update incorrect: {rows[4]}")
        assert_close(rows[4]["freq"], 0.6, "S_X freq")
        if not with_ext(cwd / "ds", ".bak.esi").is_file():
            raise AssertionError("update-esi did not write .bak.esi")

    suite.positive(
        "update_esi_positive_na_duplicates_and_partial",
        ["--beqtl-summary", "ds", "--update-esi", "ref.esi.txt"],
        check_update_esi_positive,
        stdout_has=("4 of 5 SNPs are updated.", "WARNING: Duplicated SNP ID"),
        setup=setup_update_esi_target,
    )

    # Missing eqtl prefix arguments.
    valid_epi_update = suite.lists_dir / "valid_update.epi"
    write_lines(valid_epi_update, ["1\tP1\t0\t1000\tG1\t+"])
    valid_esi_update = suite.lists_dir / "valid_update.esi"
    write_lines(valid_esi_update, ["1\trs1\t0\t1000\tA\tG\t0.2"])
    suite.negative(
        "update_epi_neg_missing_beqtl_summary",
        ["--update-epi", valid_epi_update],
        "Error: please input the BESD file by the option --beqtl-summary.",
    )
    suite.negative(
        "update_esi_neg_missing_beqtl_summary",
        ["--update-esi", valid_esi_update],
        "Error: please input the BESD file by the option --beqtl-summary.",
    )

    # Missing / malformed update files.
    suite.negative(
        "update_epi_neg_missing_update_file",
        [
            "--beqtl-summary",
            "ds",
            "--update-epi",
            suite.lists_dir / "missing_update.epi",
        ],
        "can not open the file",
        setup=lambda cwd: copy_triplet(q_dense, cwd / "ds"),
    )
    suite.negative(
        "update_esi_neg_missing_update_file",
        [
            "--beqtl-summary",
            "ds",
            "--update-esi",
            suite.lists_dir / "missing_update.esi",
        ],
        "can not open the file",
        setup=lambda cwd: copy_triplet(q_dense, cwd / "ds"),
    )

    def setup_epi_bad_update(cwd, lines):
        copy_triplet(q_dense, cwd / "ds")
        write_lines(cwd / "bad.epi.txt", lines)

    suite.negative(
        "update_epi_neg_short_line",
        ["--beqtl-summary", "ds", "--update-epi", "bad.epi.txt"],
        "ERROR: line 0 has less than 6 items.",
        setup=lambda cwd: setup_epi_bad_update(cwd, ["1\tP1\t0\t100"]),
    )
    suite.negative(
        "update_esi_neg_short_line",
        ["--beqtl-summary", "ds", "--update-esi", "bad.esi.txt"],
        "ERROR: line 0 has less than 6 items.",
        setup=lambda cwd: (
            copy_triplet(q_dense, cwd / "ds"),
            write_lines(cwd / "bad.esi.txt", ["1\trs1\t0\t100"]),
        ),
    )
    suite.negative(
        "update_epi_neg_blank_line",
        ["--beqtl-summary", "ds", "--update-epi", "bad.epi.txt"],
        "ERROR: line 0 has less than 6 items.",
        setup=lambda cwd: setup_epi_bad_update(cwd, ["", "1\tP1\t0\t100\tG\t+"]),
    )

    # Target .epi/.esi malformed reader branches.
    def setup_target_epi(cwd, lines):
        copy_triplet(q_dense, cwd / "ds")
        write_lines(with_ext(cwd / "ds", ".epi"), lines)
        write_lines(cwd / "ref.epi.txt", ["1\tP1\t0\t1000\tG1\t+"])

    def setup_target_esi(cwd, lines):
        copy_triplet(q_dense, cwd / "ds")
        write_lines(with_ext(cwd / "ds", ".esi"), lines)
        write_lines(cwd / "ref.esi.txt", ["1\trs1\t0\t1000\tA\tG\t0.2"])

    suite.negative(
        "update_epi_neg_missing_target_epi",
        ["--beqtl-summary", "ds", "--update-epi", "ref.epi.txt"],
        "ERROR: can not open the file [ds.epi] to read.",
        setup=lambda cwd: (
            copy_triplet(q_dense, cwd / "ds"),
            remove_path(with_ext(cwd / "ds", ".epi")),
            write_lines(cwd / "ref.epi.txt", ["1\tP1\t0\t1000\tG1\t+"]),
        ),
    )
    suite.negative(
        "update_esi_neg_wrong_column_count",
        ["--beqtl-summary", "ds", "--update-esi", "ref.esi.txt"],
        "ERROR: the number of columns is incorrect in row 1!",
        setup=lambda cwd: setup_target_esi(cwd, ["1\trs1\t0\t100\tA"]),
    )
    suite.negative(
        "update_esi_neg_na_snp_id",
        ["--beqtl-summary", "ds", "--update-esi", "ref.esi.txt"],
        "ERROR: the SNP name is 'NA' in row 1.",
        setup=lambda cwd: setup_target_esi(cwd, ["1\tNA\t0\t100\tA\tG\t0.2"]),
    )
    suite.negative(
        "update_epi_neg_chr_zero",
        ["--beqtl-summary", "ds", "--update-epi", "ref.epi.txt"],
        "ERROR: unrecongized chromomose found:",
        setup=lambda cwd: (
            setup_target_epi(cwd, ["1\tP1\t0\t1000\tG1\t+"]),
            write_lines(cwd / "ref.epi.txt", ["0\tP1\t0\t2000\tG2\t-"]),
        ),
    )
    suite.negative(
        "update_epi_neg_na_bp",
        ["--beqtl-summary", "ds", "--update-epi", "ref.epi.txt"],
        "ERROR: probe BP is missing:",
        setup=lambda cwd: (
            setup_target_epi(cwd, ["1\tP1\t0\t1000\tG1\t+"]),
            write_lines(cwd / "ref.epi.txt", ["1\tP1\t0\tNA\tG2\t-"]),
        ),
    )
    suite.negative(
        "update_esi_neg_chr_zero",
        ["--beqtl-summary", "ds", "--update-esi", "ref.esi.txt"],
        "ERROR: unrecongized chromomose found:",
        setup=lambda cwd: (
            setup_target_esi(cwd, ["1\trs1\t0\t1000\tA\tG\t0.2"]),
            write_lines(cwd / "ref.esi.txt", ["0\trs1\t0\t2000\tA\tG\t0.3"]),
        ),
    )
    suite.negative(
        "update_esi_neg_na_bp",
        ["--beqtl-summary", "ds", "--update-esi", "ref.esi.txt"],
        "ERROR: SNP BP is missing:",
        setup=lambda cwd: (
            setup_target_esi(cwd, ["1\trs1\t0\t1000\tA\tG\t0.2"]),
            write_lines(cwd / "ref.esi.txt", ["1\trs1\t0\tNA\tA\tG\t0.3"]),
        ),
    )

    # Unwritable backup / output targets.
    suite.negative(
        "update_epi_neg_backup_open_error",
        ["--beqtl-summary", "ds", "--update-epi", valid_epi_update],
        "Error: can not open the EPI file ds.bak.epi to save!",
        setup=lambda cwd: (
            copy_triplet(q_dense, cwd / "ds"),
            block_as_directory(cwd / "ds.bak.epi"),
        ),
    )
    suite.negative(
        "update_esi_neg_backup_open_error",
        ["--beqtl-summary", "ds", "--update-esi", valid_esi_update],
        "Error: can not open the ESI file to save!",
        setup=lambda cwd: (
            copy_triplet(q_dense, cwd / "ds"),
            block_as_directory(cwd / "ds.bak.esi"),
        ),
    )

    # Final output open failures via read-only /proc targets (skipped when the
    # platform has no /proc, e.g. macOS, so the symlink target is unusable).
    if procfs_read_only_target("/proc/version"):
        suite.negative(
            "update_epi_neg_final_output_error",
            ["--beqtl-summary", "ds", "--update-epi", valid_epi_update],
            "Error: can not open the EPI file ds.epi to save!",
            setup=lambda cwd: (
                copy_triplet(q_dense, cwd / "ds"),
                remove_path(with_ext(cwd / "ds", ".epi")),
                os.symlink("/proc/version", str(with_ext(cwd / "ds", ".epi"))),
            ),
        )
    else:
        suite.skipped.append(
            ("update_epi_neg_final_output_error", "/proc/version is not available on this platform")
        )
    if procfs_read_only_target("/proc/self/statm"):
        suite.negative(
            "update_esi_neg_final_output_error",
            ["--beqtl-summary", "ds", "--update-esi", valid_esi_update],
            "Error: can not open the ESI file to save!",
            setup=lambda cwd: (
                copy_triplet(q_dense, cwd / "ds"),
                remove_path(with_ext(cwd / "ds", ".esi")),
                os.symlink("/proc/self/statm", str(with_ext(cwd / "ds", ".esi"))),
            ),
        )
    else:
        suite.skipped.append(
            ("update_esi_neg_final_output_error", "/proc/self/statm is not available on this platform")
        )

    # --add-n positive and negative (grouped with update workflows).
    def check_add_n(cwd, binary):
        header = read_besd(cwd / "out")["header"]
        if header[1] != 12345:
            raise AssertionError(f"--add-n did not set sample size: {header[1]}")

    suite.positive(
        "add_n_positive",
        ["--beqtl-summary", q_dense, "--make-besd", "--add-n", "12345", "--out", "out"],
        check_add_n,
        stdout_has=("--add-n 12345", "Adding the sample size  12345 to the file out.besd."),
    )

    def check_ssck_sample_log(cwd, binary):
        header = read_besd(cwd / "out")["header"]
        if header[1] != 500:
            raise AssertionError(f"ssck sample size was not preserved: {header[1]}")

    # The pinned reference drops ssck from the header on this path, so this
    # scenario characterizes the restored log rather than comparing artifacts.
    suite.positive(
        "ssck_sample_size_log",
        ["--beqtl-summary", q_dense, "--make-besd", "--out", "out"],
        check_ssck_sample_log,
        stdout_has=("Saving the sample size 500 to the file out.besd.",),
        stdout_lacks=("Adding the sample size",),
        compare_reference=False,
    )
    suite.negative(
        "add_n_neg_negative_value",
        ["--beqtl-summary", q_dense, "--make-besd", "--add-n", "-1", "--out", "out"],
        "Error: --add-n should be over 0.",
    )


def run_query_scenarios(suite, fx):
    q_dense = fx["q_dense"]
    q_sparse = fx["q_sparse"]
    q_snps = fx["q_snps"]
    q_probes = fx["q_probes"]
    q_cells = fx["q_cells"]
    all_probe_ids = [probe["id"] for probe in q_probes]
    all_snp_ids = [snp["id"] for snp in q_snps]

    def check_dense_cells(cwd, binary):
        expected = expected_query_cells(q_snps, q_probes, q_cells, all_probe_ids, all_snp_ids)
        check_query_pairs(cwd / "res.txt", expected)
        names, rows = read_table(cwd / "res.txt")
        if names[5] != "Freq":
            raise AssertionError("Query header lacks Freq column")
        for row in rows:
            if row["SNP"] == "q5" and row["Freq"] != "NA":
                raise AssertionError(f"Missing frequency should be written as NA: {row}")
            if row["Probe"] == "QP3" and row["Orientation"] != "*":
                raise AssertionError(f"Unexpected orientation for QP3: {row}")

    suite.positive(
        "query_dense_basic",
        ["--beqtl-summary", q_dense, "--query", "1", "--out", "res"],
        check_dense_cells,
    )

    def check_sparse_cells(cwd, binary):
        expected = expected_query_cells(q_snps, q_probes, q_cells, all_probe_ids, all_snp_ids)
        check_query_pairs(cwd / "res.txt", expected)

    suite.positive(
        "query_sparse_basic",
        ["--beqtl-summary", q_sparse, "--query", "1", "--out", "res"],
        check_sparse_cells,
    )

    def check_filters(cwd, binary):
        expected = expected_query_cells(
            q_snps, q_probes, q_cells, ["QP1", "QP2"], ["q1", "q2", "q3", "q5"]
        )
        check_query_pairs(cwd / "res.txt", expected)

    suite.positive(
        "query_dense_extract_filters",
        [
            "--beqtl-summary",
            q_dense,
            "--query",
            "1",
            "--chr",
            "1",
            "--extract-snp",
            fx["q_snp_extract"],
            "--extract-probe",
            fx["q_probe_extract"],
            "--out",
            "res",
        ],
        check_filters,
    )

    def check_sparse_snp_window_gene(cwd, binary):
        expected = expected_query_cells(
            q_snps, q_probes, q_cells, ["QP1"], ["q1", "q2", "q3", "q4"]
        )
        check_query_pairs(cwd / "res.txt", expected)

    suite.positive(
        "query_sparse_gene_and_snp_window",
        [
            "--beqtl-summary",
            q_sparse,
            "--query",
            "1",
            "--genes",
            fx["q_gene_list"],
            "--snp",
            "q3",
            "--snp-wind",
            "50",
            "--out",
            "res",
        ],
        check_sparse_snp_window_gene,
    )

    def check_range_filters(cwd, binary):
        expected = expected_query_cells(
            q_snps, q_probes, q_cells, ["QP1", "QP2"], ["q1", "q2", "q3", "q4"]
        )
        check_query_pairs(cwd / "res.txt", expected)

    suite.positive(
        "query_dense_probe_and_snp_ranges",
        [
            "--beqtl-summary",
            q_dense,
            "--query",
            "1",
            "--from-probe",
            "QP1",
            "--to-probe",
            "QP2",
            "--from-snp",
            "q1",
            "--to-snp",
            "q4",
            "--out",
            "res",
        ],
        check_range_filters,
    )

    def check_kb_ranges(cwd, binary):
        expected = expected_query_cells(
            q_snps, q_probes, q_cells, ["QP1"], ["q1", "q2", "q3"]
        )
        check_query_pairs(cwd / "res.txt", expected)

    suite.positive(
        "query_sparse_kb_ranges",
        [
            "--beqtl-summary",
            q_sparse,
            "--query",
            "1",
            "--snp-chr",
            "1",
            "--from-snp-kb",
            "1000",
            "--to-snp-kb",
            "1050",
            "--probe-chr",
            "1",
            "--from-probe-kb",
            "1000",
            "--to-probe-kb",
            "1100",
            "--out",
            "res",
        ],
        check_kb_ranges,
    )

    def check_snp_probe_target(cwd, binary):
        check_query_pairs(cwd / "res.txt", {("QP1", "q2")})

    suite.positive(
        "query_dense_extract_snp_probe",
        [
            "--beqtl-summary",
            q_dense,
            "--query",
            "1",
            "--extract-snp-probe",
            fx["snp_probe_target"],
            "--out",
            "res",
        ],
        check_snp_probe_target,
    )
    suite.positive(
        "query_sparse_extract_snp_probe",
        [
            "--beqtl-summary",
            q_sparse,
            "--query",
            "1",
            "--extract-snp-probe",
            fx["snp_probe_target"],
            "--out",
            "res",
        ],
        check_snp_probe_target,
    )

    def check_edge_query(cwd, binary):
        names, rows = read_table(cwd / "res.txt")
        if not names or len(rows) != 2:
            raise AssertionError(f"Edge query expected 2 rows, got {rows}")
        if {(row["Probe"], row["SNP"]) for row in rows} != {("EP1", "e1"), ("EP1", "e2")}:
            raise AssertionError(f"Edge query pairs mismatch: {rows}")
        if any(float(row["p"]) > 1.0 for row in rows):
            raise AssertionError("Edge query returned p > 1")

    suite.positive(
        "query_dense_edge_pvalues",
        ["--beqtl-summary", fx["edge_dense"], "--query", "1", "--out", "res"],
        check_edge_query,
        stdout_has=("WARNING: p-value of 0 found",),
    )
    suite.positive(
        "query_sparse_edge_pvalues",
        ["--beqtl-summary", fx["edge_sparse"], "--query", "1", "--out", "res"],
        check_edge_query,
        stdout_has=("WARNING: p-value of 0 found",),
    )

    def check_empty_query(cwd, binary):
        names, rows = read_table(cwd / "res.txt")
        if not names or rows:
            raise AssertionError(f"Threshold-filtered query expected header only, got {rows}")

    suite.positive(
        "query_threshold_filtered_empty",
        ["--beqtl-summary", q_dense, "--query", "0", "--out", "res"],
        check_empty_query,
        stdout_has=("Extracted results of 0 SNPs",),
    )
    suite.negative(
        "query_neg_without_input",
        ["--query", "1", "--out", "res"],
        "please input the eQTL summary information for the eQTL data files by the option --beqtl-summary",
    )
    suite.negative(
        "query_neg_missing_input_files",
        [
            "--beqtl-summary",
            suite.input_dir / "no_such_eqtl",
            "--query",
            "1",
            "--out",
            "res",
        ],
        "can not open the file",
    )
    suite.negative(
        "query_neg_output_open_error",
        ["--beqtl-summary", q_dense, "--query", "1", "--out", "res"],
        "can not open the file res.txt to save!",
        setup=lambda cwd: block_as_directory(cwd / "res.txt"),
    )

    # Dense round-trip via --make-besd-dense on an already-dense BESD.
    def check_make_dense(cwd, binary):
        besd = read_besd(cwd / "converted")
        source = read_besd(q_dense)
        if besd["type"] != DENSE_FILE_TYPE_3:
            raise AssertionError("--make-besd-dense did not preserve dense type 5")
        if set(besd["cells"]) != set(source["cells"]):
            raise AssertionError("--make-besd-dense changed cell set")
        suite.step(
            binary,
            ["--beqtl-summary", cwd / "converted", "--query", "1", "--out", cwd / "q"],
            cwd,
            "query",
        )
        expected = expected_query_cells(
            q_snps, q_probes, q_cells, all_probe_ids, all_snp_ids
        )
        check_query_pairs(cwd / "q.txt", expected)

    suite.positive(
        "make_besd_dense_positive",
        [
            "--beqtl-summary",
            q_dense,
            "--make-besd-dense",
            "--out",
            "converted",
        ],
        check_make_dense,
    )

    # --recode / make_cojo.
    def check_recode(cwd, binary):
        names, rows = read_table(cwd / "raw.raw")
        expected_header = ["ProbeID", "SNP", "Chr", "A1", "A2", "b", "SE", "p"]
        if names != expected_header:
            raise AssertionError(f"Unexpected recode header: {names}")
        expected = expected_query_cells(q_snps, q_probes, q_cells, all_probe_ids, all_snp_ids)
        if {(row["ProbeID"], row["SNP"]) for row in rows} != expected:
            raise AssertionError("Recode pair set mismatch")

    suite.positive(
        "recode_sparse_positive",
        ["--beqtl-summary", q_sparse, "--recode", "--out", "raw"],
        check_recode,
    )
    suite.positive(
        "recode_dense_positive",
        ["--beqtl-summary", q_dense, "--recode", "--out", "raw"],
        check_recode,
    )
    suite.negative(
        "recode_neg_no_data",
        ["--beqtl-summary", fx["q_empty_sparse"], "--recode", "--out", "raw"],
        "No data included from",
    )
    suite.negative(
        "recode_neg_without_input",
        ["--recode", "--out", "raw"],
        "please input the eQTL summary information for the eQTL data files by the option --beqtl-summary",
    )

    # --est-n positive and negative branches.
    def check_est_n_single(cwd, binary):
        if not (cwd / "tst.top.bse.txt").is_file():
            raise AssertionError("--est-n did not write tst.top.bse.txt")
        names, rows = read_table(cwd / "tst.top.bse.txt")
        if names != ["Probe", "SNP", "b", "se"] or len(rows) < 3:
            raise AssertionError(f"Unexpected tst.top.bse.txt content: {names}, {len(rows)}")

    suite.positive(
        "est_n_dense_single_prefix",
        ["--beqtl-summary", q_dense, "--est-n", "--trans"],
        check_est_n_single,
        stdout_has=("eQTLs are inluded to estimate the effective population size",),
    )
    suite.positive(
        "est_n_sparse_single_prefix",
        ["--beqtl-summary", q_sparse, "--est-n", "--trans"],
        check_est_n_single,
        stdout_has=("eQTLs are inluded to estimate the effective population size",),
    )

    def check_est_n_filters(cwd, binary):
        names, rows = read_table(cwd / "tst.top.bse.txt")
        if names != ["Probe", "SNP", "b", "se"]:
            raise AssertionError("Unexpected est-n header")
        if {(row["Probe"], row["SNP"]) for row in rows} != {
            ("QP1", "q1"),
            ("QP1", "q3"),
            ("QP1", "q4"),
        }:
            raise AssertionError(f"Unexpected filtered est-n rows: {rows}")

    suite.positive(
        "est_n_besd_flist_with_filters",
        [
            "--besd-flist",
            fx["est_list_one"],
            "--est-n",
            "--trans",
            "--extract-probe",
            fx["est_probe_filter"],
            "--extract-snp",
            fx["est_snp_extract"],
            "--exclude-snp",
            fx["est_snp_exclude"],
            "--out",
            "ignored",
        ],
        check_est_n_filters,
        stdout_has=("--est-n", "--besd-flist"),
    )
    suite.positive(
        "est_n_besd_flist_pair",
        [
            "--besd-flist",
            fx["est_list_pair"],
            "--est-n",
            "--trans",
            "--peqtl-smr",
            "1e-6",
        ],
        check_est_n_single,
        stdout_has=("2 eQTL summary file names are included",),
    )
    suite.negative(
        "est_n_neg_empty_besd_flist",
        ["--besd-flist", fx["empty_list"], "--est-n", "--trans"],
        "No eqtl summary file list in [",
    )
    suite.negative(
        "est_n_neg_no_data_in_list",
        ["--besd-flist", fx["q_empty_list"], "--est-n", "--trans"],
        "No data included from",
    )
    suite.negative(
        "est_n_neg_no_data_single",
        ["--beqtl-summary", fx["q_empty_sparse"], "--est-n", "--trans"],
        "No data included from",
    )
    suite.negative(
        "est_n_neg_without_input",
        ["--est-n", "--trans"],
        "please input eQTL summary data files list or eQTL summary data by the flag",
    )


def run_bfile_scenarios(suite, fx):
    bfile = fx["bfile_prefix"]
    bld_fixture = fx["bld_fixture"]
    bld_ids = [snp["id"] for snp in fx["bld_esi_snps"]]

    # Make BLD positive and validate values against the independent Python model.
    def check_make_bld(cwd, binary, squared=False):
        prefix = cwd / "res"
        header, columns, values = read_bld(prefix)
        if header[0] != int(squared):
            raise AssertionError("Unexpected BLD R/R2 indicator")
        if header[1] != 12 or header[2] != len(fx["bfile_snps"]):
            raise AssertionError(f"Unexpected BLD dimensions: {header[:4]}")
        if columns[-1] != len(values):
            raise AssertionError("BLD column count mismatch")
        # Compare against the independent fixture with the same SNPs/dosages.
        _ref_header, ref_columns, ref_values = read_bld(
            fx["bld_r2_fixture"] if squared else bld_fixture
        )
        if columns != ref_columns:
            raise AssertionError("Generated BLD columns differ from independent model")
        for got, want in zip(values, ref_values):
            assert_close(got, want, "BLD r value", rel_tol=2e-5, abs_tol=1e-5)
        suite.step(
            binary,
            ["--bld", prefix, "--query", "--out", cwd / "pairs"],
            cwd,
            "query",
        )
        check_bld_query(
            cwd / "pairs", expected_bld_query_pairs(prefix, list(range(len(bld_ids)))), bld_ids, squared
        )

    suite.positive(
        "bld_make_r_positive",
        ["--bfile", bfile, "--make-bld", "--r", "--ld-wind", "100", "--out", "res"],
        lambda cwd, binary: check_make_bld(cwd, binary, squared=False),
        stdout_has=("LD information is saved",),
    )
    suite.positive(
        "bld_make_r2_positive",
        ["--bfile", bfile, "--make-bld", "--r2", "--ld-wind", "100", "--out", "res"],
        lambda cwd, binary: check_make_bld(cwd, binary, squared=True),
        stdout_has=("LD information is saved",),
    )

    # make-bld option filter positive + missing SNP negative.
    def check_make_bld_snp_filter(cwd, binary):
        esi = read_esi(cwd / "res")
        if {row["id"] for row in esi} != {"rs1", "rs2", "rs3", "rs4", "rs5", "rs6"}:
            raise AssertionError(f"Unexpected --snp extract_snp_kb result: {[r['id'] for r in esi]}")

    suite.positive(
        "bld_make_snp_window_positive",
        ["--bfile", bfile, "--make-bld", "--r", "--ld-wind", "100", "--snp", "rs4", "--out", "res"],
        check_make_bld_snp_filter,
    )
    suite.negative(
        "bld_make_neg_missing_snp",
        ["--bfile", bfile, "--make-bld", "--r", "--ld-wind", "100", "--snp", "rsMISSING", "--out", "res"],
        "ERROR: Can't find SNP rsMISSING.",
    )
    suite.negative(
        "bld_make_neg_esi_open_error",
        ["--bfile", bfile, "--make-bld", "--r", "--ld-wind", "100", "--out", "res"],
        "Error: Failed to open file res.esi.",
        setup=lambda cwd: block_as_directory(cwd / "res.esi"),
    )
    suite.negative(
        "bld_make_neg_bld_open_error",
        ["--bfile", bfile, "--make-bld", "--r", "--ld-wind", "100", "--out", "res"],
        "Error: Failed to open file res.bld.",
        setup=lambda cwd: block_as_directory(cwd / "res.bld"),
    )

    # Write failure in write_smr_esi (fputs error is printed but processing continues).
    def check_long_esi_write_error(cwd, binary):
        if not (cwd / "res.bld").is_file():
            raise AssertionError("Expected BLD output to continue after .esi write error")

    suite.positive(
        "bld_make_esi_write_error_devfull",
        ["--bfile", fx["long_prefix"], "--make-bld", "--r", "--ld-wind", "100", "--out", "res"],
        check_long_esi_write_error,
        stdout_has=("ERROR: in writing file res.esi .",),
        compare_reference=False,
        setup=lambda cwd: symlink_to_full(cwd / "res.esi"),
    )

    # BLD query positive filters (copy fixture into cwd for isolation).
    def check_bld_snp_window(cwd, binary):
        target = "rs4"
        esi = read_esi(bld_fixture)
        target_row = next(row for row in esi if row["id"] == target)
        selected = [
            idx
            for idx, row in enumerate(esi)
            if row["chr"] == target_row["chr"]
            and target_row["bp"] - 30_000 <= row["bp"] <= target_row["bp"] + 30_000
        ]
        expected = expected_bld_query_pairs(bld_fixture, selected)
        check_bld_query(cwd / "res", expected, bld_ids)

    suite.positive(
        "bld_query_snp_window_positive",
        ["--bld", "ds", "--query", "--snp", "rs4", "--snp-wind", "30", "--out", "res"],
        check_bld_snp_window,
        setup=setup_copy_bld(bld_fixture),
    )

    def check_bld_single_snp(cwd, binary):
        esi = read_esi(bld_fixture)
        sid = next(idx for idx, row in enumerate(esi) if row["id"] == "rs4")
        expected = expected_bld_query_pairs(bld_fixture, [sid])
        check_bld_query(cwd / "res", expected, bld_ids)

    suite.positive(
        "bld_query_single_snp_positive",
        ["--bld", "ds", "--query", "--snp", "rs4", "--out", "res"],
        check_bld_single_snp,
        setup=setup_copy_bld(bld_fixture),
    )

    def check_bld_chr_extract_exclude(cwd, binary):
        selected = [1, 5]  # rs2 and rs6 after chr 1 + extract {rs2,rs4,rs6,rs7} - exclude rs4
        expected = expected_bld_query_pairs(bld_fixture, selected)
        check_bld_query(cwd / "res", expected, bld_ids)

    suite.positive(
        "bld_query_chr_extract_exclude_positive",
        [
            "--bld",
            "ds",
            "--query",
            "--chr",
            "1",
            "--extract-snp",
            fx["bld_extract"],
            "--exclude-snp",
            fx["bld_exclude"],
            "--out",
            "res",
        ],
        check_bld_chr_extract_exclude,
        setup=setup_copy_bld(bld_fixture),
    )

    def check_bld_from_to_snp(cwd, binary):
        expected = expected_bld_query_pairs(bld_fixture, [1, 2, 3, 4])
        check_bld_query(cwd / "res", expected, bld_ids)

    suite.positive(
        "bld_query_from_to_snp_positive",
        ["--bld", "ds", "--query", "--from-snp", "rs2", "--to-snp", "rs5", "--out", "res"],
        check_bld_from_to_snp,
        setup=setup_copy_bld(bld_fixture),
    )

    def check_bld_reversed_kb(cwd, binary):
        expected = expected_bld_query_pairs(bld_fixture, list(range(6)))
        check_bld_query(cwd / "res", expected, bld_ids)

    suite.positive(
        "bld_query_from_to_kb_reversed_positive",
        [
            "--bld",
            "ds",
            "--query",
            "--chr",
            "1",
            "--from-snp-kb",
            "300",
            "--to-snp-kb",
            "100",
            "--out",
            "res",
        ],
        check_bld_reversed_kb,
        setup=setup_copy_bld(bld_fixture),
    )

    # BLD query .esi parsing branches.
    suite.positive(
        "bld_query_old_esi_no_freq",
        ["--bld", "ds", "--query", "--out", "res"],
        lambda cwd, binary: check_bld_query(
            cwd / "res",
            expected_bld_query_pairs(bld_fixture, list(range(len(bld_ids)))),
            bld_ids,
        ),
        stdout_has=("old .esi file which doesn't contain frequency information",),
        setup=lambda cwd: (
            copy_pair(bld_fixture, cwd / "ds", suffixes=(".esi", ".bld")),
            modify_esi_lines(
                with_ext(cwd / "ds", ".esi"),
                lambda lines: ["\t".join(line.split()[:6]) for line in lines],
            ),
        ),
    )

    def setup_esi_na_chr(cwd):
        copy_pair(bld_fixture, cwd / "ds", suffixes=(".esi", ".bld"))
        modify_esi_lines(with_ext(cwd / "ds", ".esi"), lambda lines: ["\t".join(["NA"] + lines[0].split()[1:])] + lines[1:])

    suite.positive(
        "bld_query_esi_na_chr",
        ["--bld", "ds", "--query", "--out", "res"],
        lambda cwd, binary: check_bld_query(
            cwd / "res",
            expected_bld_query_pairs(bld_fixture, list(range(len(bld_ids)))),
            bld_ids,
        ),
        stdout_has=("At least one SNP chr is missing",),
        setup=setup_esi_na_chr,
    )

    def setup_esi_chr_zero_and_high(cwd):
        copy_pair(bld_fixture, cwd / "ds", suffixes=(".esi", ".bld"))
        lines = with_ext(cwd / "ds", ".esi").read_text(encoding="utf-8").splitlines()
        fields0 = lines[0].split()
        fields0[0] = "0"
        fields1 = lines[1].split()
        fields1[0] = "25"
        lines[0] = "\t".join(fields0)
        lines[1] = "\t".join(fields1)
        write_lines(with_ext(cwd / "ds", ".esi"), lines)

    def check_esi_chr_zero_high(cwd, binary):
        lines = [line for line in (cwd / "res").read_text(encoding="utf-8").splitlines() if line.strip()]
        chr_values = {line.split()[0] for line in lines[1:]} | {line.split()[3] for line in lines[1:]}
        if "0" not in chr_values or "25" not in chr_values:
            raise AssertionError("Unexpected chr 0/25 output in BLD query")
        check_bld_query(
            cwd / "res",
            expected_bld_query_pairs(bld_fixture, list(range(len(bld_ids)))),
            bld_ids,
        )

    suite.positive(
        "bld_query_esi_chr_zero_and_high",
        ["--bld", "ds", "--query", "--out", "res"],
        check_esi_chr_zero_high,
        setup=setup_esi_chr_zero_and_high,
    )

    def setup_esi_na_alleles_freq(cwd):
        copy_pair(bld_fixture, cwd / "ds", suffixes=(".esi", ".bld"))
        lines = with_ext(cwd / "ds", ".esi").read_text(encoding="utf-8").splitlines()
        fields0 = lines[0].split()
        fields0[4] = "NA"
        lines[0] = "\t".join(fields0)
        fields1 = lines[1].split()
        fields1[5] = "NA"
        lines[1] = "\t".join(fields1)
        fields2 = lines[2].split()
        fields2[6] = "NA"
        lines[2] = "\t".join(fields2)
        write_lines(with_ext(cwd / "ds", ".esi"), lines)

    suite.positive(
        "bld_query_esi_na_alleles_freq",
        ["--bld", "ds", "--query", "--out", "res"],
        lambda cwd, binary: check_bld_query(
            cwd / "res",
            expected_bld_query_pairs(bld_fixture, list(range(len(bld_ids)))),
            bld_ids,
        ),
        setup=setup_esi_na_alleles_freq,
    )

    suite.negative(
        "bld_query_neg_na_snp_id",
        ["--bld", "ds", "--query", "--out", "res"],
        "ERROR: NA SNP ID found:",
        setup=lambda cwd: (
            copy_pair(bld_fixture, cwd / "ds", suffixes=(".esi", ".bld")),
            modify_esi_lines(
                with_ext(cwd / "ds", ".esi"),
                lambda lines: ["\t".join([lines[0].split()[0], "NA"] + lines[0].split()[2:])]
                + lines[1:],
            ),
        ),
    )
    suite.negative(
        "bld_query_neg_short_esi_line",
        ["--bld", "ds", "--query", "--out", "res"],
        "ERROR: Line 0 has less than 6 items.",
        setup=lambda cwd: (
            copy_pair(bld_fixture, cwd / "ds", suffixes=(".esi", ".bld")),
            write_lines(with_ext(cwd / "ds", ".esi"), ["1 rs1 0 100 A"]),
        ),
    )
    suite.negative(
        "bld_query_neg_blank_nul_esi_line",
        ["--bld", "ds", "--query", "--out", "res"],
        "ERROR: Line 0 is blank.",
        setup=lambda cwd: (
            copy_pair(bld_fixture, cwd / "ds", suffixes=(".esi", ".bld")),
            write_bytes(with_ext(cwd / "ds", ".esi"), b"\x00\n"),
        ),
    )
    suite.negative(
        "bld_query_neg_duplicate_esi_snp",
        ["--bld", "ds", "--query", "--out", "res"],
        "ERROR: Duplicate SNP : rs1.",
        setup=lambda cwd: (
            copy_pair(bld_fixture, cwd / "ds", suffixes=(".esi", ".bld")),
            modify_esi_lines(
                with_ext(cwd / "ds", ".esi"),
                lambda lines: [lines[0], lines[0]] + lines[1:],
            ),
        ),
    )

    # BLD query --snp-wind errors and from/to SNP missing branches.
    suite.negative(
        "bld_query_neg_snp_window_missing_snp",
        ["--bld", "ds", "--query", "--snp", "rsMISSING", "--snp-wind", "30", "--out", "res"],
        "ERROR: Can't find SNP rsMISSING.",
        setup=setup_copy_bld(bld_fixture),
    )
    suite.negative(
        "bld_query_neg_snp_window_missing_chr",
        ["--bld", "ds", "--query", "--snp", "rs4", "--snp-wind", "30", "--out", "res"],
        "ERROR: Missing Chromosome found of SNP rs4.",
        setup=lambda cwd: (
            copy_pair(bld_fixture, cwd / "ds", suffixes=(".esi", ".bld")),
            modify_esi_lines(
                with_ext(cwd / "ds", ".esi"),
                lambda lines: [
                    (
                        "\t".join([("NA" if idx == 3 else line.split()[0])] + line.split()[1:])
                        if idx == 3
                        else line
                    )
                    for idx, line in enumerate(lines)
                ],
            ),
        ),
    )
    suite.negative(
        "bld_query_neg_snp_window_missing_bp",
        ["--bld", "ds", "--query", "--snp", "rs4", "--snp-wind", "30", "--out", "res"],
        "ERROR: Missing BP found of SNP rs4.",
        setup=lambda cwd: (
            copy_pair(bld_fixture, cwd / "ds", suffixes=(".esi", ".bld")),
            modify_esi_lines(
                with_ext(cwd / "ds", ".esi"),
                lambda lines: [
                    (
                        "\t".join([line.split()[0], line.split()[1], line.split()[2], "NA"] + line.split()[4:])
                        if idx == 3
                        else line
                    )
                    for idx, line in enumerate(lines)
                ],
            ),
        ),
    )
    suite.negative(
        "bld_query_neg_snp_wind_without_snp",
        ["--bld", "ds", "--query", "--snp-wind", "30", "--out", "res"],
        "ERROR: please specify the SNP name by --snp when using --snp-wind.",
        setup=setup_copy_bld(bld_fixture),
    )
    suite.negative(
        "bld_query_neg_from_snp_missing",
        ["--bld", "ds", "--query", "--from-snp", "rsMISSING", "--to-snp", "rs5", "--out", "res"],
        "ERROR: Can't find probe rsMISSING.",
        setup=setup_copy_bld(bld_fixture),
    )
    suite.negative(
        "bld_query_neg_to_snp_missing",
        ["--bld", "ds", "--query", "--from-snp", "rs2", "--to-snp", "rsMISSING", "--out", "res"],
        "ERROR: Can't find probe rsMISSING.",
        setup=setup_copy_bld(bld_fixture),
    )

    # BLD query missing/corrupt files and output failure.
    suite.negative(
        "bld_query_neg_missing_esi",
        ["--bld", "ds", "--query", "--out", "res"],
        "Error: Failed to open file ds.esi.",
        setup=lambda cwd: copy_pair(bld_fixture, cwd / "ds", suffixes=(".bld",)),
    )
    suite.negative(
        "bld_query_neg_missing_bld",
        ["--bld", "ds", "--query", "--out", "res"],
        "Error: can't open file ds.bld.",
        setup=lambda cwd: copy_pair(bld_fixture, cwd / "ds", suffixes=(".esi",)),
    )
    suite.negative(
        "bld_query_neg_truncated_header",
        ["--bld", "ds", "--query", "--out", "res"],
        "ERROR: File ds.bld read failed!",
        setup=lambda cwd: (
            copy_pair(bld_fixture, cwd / "ds", suffixes=(".esi",)),
            write_bytes(with_ext(cwd / "ds", ".bld"), b"\x00" * 20),
        ),
    )
    suite.negative(
        "bld_query_neg_corrupt_size",
        ["--bld", "ds", "--query", "--out", "res"],
        "ERROR: File ds.bld is broken!",
        setup=lambda cwd: (
            copy_pair(bld_fixture, cwd / "ds", suffixes=(".esi", ".bld")),
            write_bytes(
                with_ext(cwd / "ds", ".bld"),
                with_ext(cwd / "ds", ".bld").read_bytes() + b"\x00\x00\x00\x00",
            ),
        ),
    )
    suite.negative(
        "bld_query_neg_output_open_error",
        ["--bld", "ds", "--query", "--out", "res"],
        "Error: Failed to open file res.",
        setup=lambda cwd: (
            copy_pair(bld_fixture, cwd / "ds", suffixes=(".esi", ".bld")),
            block_as_directory(cwd / "res"),
        ),
    )

    corrupt_snps = [
        {"chr": 1, "id": "cs1", "gd": 0, "bp": 100_000, "a1": "A", "a2": "G", "freq": 0.2},
        {"chr": 1, "id": "cs2", "gd": 0, "bp": 120_000, "a1": "C", "a2": "T", "freq": 0.3},
    ]
    suite.negative(
        "bld_query_neg_corrupt_cols_single_seek",
        ["--bld", "ds", "--query", "--snp", "cs2", "--out", "res"],
        "ERROR: File seek failed!",
        setup=lambda cwd: write_custom_bld(
            cwd / "ds", corrupt_snps, [(1 << 61), (1 << 61) + 1, (1 << 61) + 1]
        ),
    )
    suite.negative(
        "bld_query_neg_corrupt_cols_regular_seek",
        ["--bld", "ds", "--query", "--out", "res"],
        "ERROR: File seek failed!",
        setup=lambda cwd: write_custom_bld(
            cwd / "ds", corrupt_snps, [(1 << 61), (1 << 61) + 1, (1 << 61) + 1]
        ),
    )
    suite.negative(
        "bld_query_neg_corrupt_cols_read",
        ["--bld", "ds", "--query", "--out", "res"],
        "ERROR: File ds.bld read failed!",
        setup=lambda cwd: write_custom_bld(cwd / "ds", corrupt_snps, [0, 5, 5]),
    )

    # SMR with BLD: force fetch_ld_by_id fseek failures in both index directions.
    for tag, eqtl_prefix in (
        ("top_late", fx["smr_eqtl_dense"]["top_late"]),
        ("top_first", fx["smr_eqtl_dense"]["top_first"]),
    ):
        suite.negative(
            f"smr_bld_neg_fetch_seek_{tag}",
            [
                "--bld",
                fx["bld_corrupt"],
                "--gwas-summary",
                fx["gwas_path"],
                "--beqtl-summary",
                eqtl_prefix,
                "--smr",
                "--disable-freq-ck",
                "--out",
                "res",
            ],
            "ERROR: File seek failed!",
        )


def run_transform_scenarios(suite):
    """Exercise transform.cpp combineBesd/make_sparse_besd allocation fallbacks.

    RLIMIT_AS bounds virtual address space in the child only. Oversized requests
    therefore fail cleanly (malloc -> nullptr) without touching physical pages or
    relying on host memory pressure. Column offsets of tiny sparse fixtures are
    inflated solely for negative cases so the requested buffer sizes are wide
    enough for deterministic address-space-limit failures.
    """

    def make_dense_shrink_fixture(cwd):
        snps = [
            {"chr": 1, "id": f"rs{i}", "gd": 0, "bp": 1_000_000 + i * 10_000, "a1": "A", "a2": "G", "freq": 0.2}
            for i in range(10)
        ]
        probes_a = [
            {"chr": 1, "id": "P0", "gd": 0, "bp": 1_100_000, "gene": "GA0", "orien": "+"},
            {"chr": 1, "id": "P1", "gd": 0, "bp": 1_200_000, "gene": "GA1", "orien": "-"},
        ]
        probes_b = [
            {"chr": 1, "id": "Q0", "gd": 0, "bp": 1_300_000, "gene": "GB0", "orien": "+"},
            {"chr": 1, "id": "Q1", "gd": 0, "bp": 1_400_000, "gene": "GB1", "orien": "+"},
        ]
        cells_a = {
            (pi, si): (f32(0.1 + 0.01 * si + 0.05 * pi), f32(0.04 + 0.002 * si))
            for pi in range(2)
            for si in range(10)
            if not (pi == 1 and si in (3, 7))
        }
        cells_b = {
            (pi, si): (f32(-0.2 - 0.01 * si - 0.03 * pi), f32(0.05 + 0.003 * si))
            for pi in range(2)
            for si in range(10)
            if not (pi == 0 and si == 4)
        }
        write_sparse_besd(cwd / "src_a", snps, probes_a, cells_a, sample_size=321)
        write_sparse_besd(cwd / "src_b", snps, probes_b, cells_b, sample_size=321)
        write_lines(cwd / "list.txt", ["src_a", "src_b"])

    def check_dense_shrink(cwd, binary):
        besd = read_besd(cwd / "out")
        if besd["type"] != DENSE_FILE_TYPE_3:
            raise AssertionError(f"Expected dense BESD type 5, got {besd['type']}")
        if besd["header"][1] != 321 or besd["snp_count"] != 10 or besd["probe_count"] != 4:
            raise AssertionError(f"Unexpected dense header: {besd['header']}")
        expected_cells = {}
        for pi, si in [(p, s) for p in range(2) for s in range(10) if not (p == 1 and s in (3, 7))]:
            expected_cells[(pi, si)] = (f32(0.1 + 0.01 * si + 0.05 * pi), f32(0.04 + 0.002 * si))
        for pi, si in [(p, s) for p in range(2) for s in range(10) if not (p == 0 and s == 4)]:
            expected_cells[(pi + 2, si)] = (f32(-0.2 - 0.01 * si - 0.03 * pi), f32(0.05 + 0.003 * si))
        if besd["cells"] != expected_cells:
            raise AssertionError(f"Dense cells mismatch after buffer shrink: {besd['cells']} != {expected_cells}")
        if [row["id"] for row in read_epi(cwd / "out")] != ["P0", "P1", "Q0", "Q1"]:
            raise AssertionError("Unexpected combined probe order in out.epi")

    suite.positive(
        "transform_combine_dense_buffer_shrink",
        ["--besd-flist", "list.txt", "--make-besd-dense", "--geno-uni", "--out", "out"],
        check=check_dense_shrink,
        stdout_has=(
            "The data will be saved in dense format.",
            "MB memory has been allocated as the reading buffer.",
        ),
        stdout_lacks=("2047 MB memory has been allocated",),
        setup=make_dense_shrink_fixture,
        address_space_mb=300,
    )

    def make_allele_merge_fixture(cwd):
        order_ids = ["rs1", "rs2", "rs3"] + [f"filler{i}" for i in range(12)]
        snps_a = [
            {
                "chr": 1,
                "id": sid,
                "gd": 0,
                "bp": 1_000_000 + idx * 10_000,
                "a1": "C" if sid == "rs2" else "A",
                "a2": "T" if sid == "rs2" else "G",
                "freq": 0.25,
            }
            for idx, sid in enumerate(order_ids)
        ]
        snps_b = [dict(snp) for snp in snps_a]
        snps_b[1]["a1"], snps_b[1]["a2"] = "T", "C"
        probe = [{"chr": 1, "id": "P0", "gd": 0, "bp": 1_010_000, "gene": "G0", "orien": "+"}]
        write_sparse_besd(
            cwd / "src_a",
            snps_a,
            probe,
            {(0, 0): (f32(0.5), f32(0.1)), (0, 2): (f32(0.7), f32(0.14))},
            sample_size=456,
        )
        write_sparse_besd(
            cwd / "src_b",
            snps_b,
            probe,
            {(0, 0): (f32(0.9), f32(0.18)), (0, 1): (f32(0.4), f32(0.2))},
            sample_size=456,
        )
        write_lines(cwd / "list.txt", ["src_a", "src_b"])

    def check_allele_merge(cwd, binary):
        besd = read_besd(cwd / "out")
        if besd["type"] != SPARSE_FILE_TYPE_3:
            raise AssertionError(f"Low-density --make-besd-dense should stay sparse, got {besd['type']}")
        if besd["header"][1] != 456 or besd["snp_count"] != 15 or besd["probe_count"] != 1:
            raise AssertionError(f"Unexpected merged sparse header: {besd['header']}")
        expected_cells = {
            (0, 0): (f32(0.5), f32(0.1)),
            (0, 1): (f32(-0.4), f32(0.2)),
            (0, 2): (f32(0.7), f32(0.14)),
        }
        if besd["cells"] != expected_cells:
            raise AssertionError(f"Merged sparse cells mismatch: {besd['cells']} != {expected_cells}")

    suite.positive(
        "transform_combine_sparse_allele_merge",
        ["--besd-flist", "list.txt", "--make-besd-dense", "--out", "out"],
        check=check_allele_merge,
        stdout_has=(
            "The data will be saved in sparse format.",
            "Reading summary data of the probe P0 from 2 BESD files",
            "duplicated SNP rs1",
        ),
        setup=make_allele_merge_fixture,
    )

    def check_empty_partial_besd(cwd, binary):
        besd_path = with_ext(cwd / "out", ".besd")
        if not besd_path.is_file() or besd_path.stat().st_size != 0:
            raise AssertionError(f"Expected zero-byte partial BESD after early exit: {besd_path}")

    def setup_dense_row_oom(col_value):
        def setup(cwd):
            snps = [
                {
                    "chr": 1,
                    "id": f"rs{i}",
                    "gd": 0,
                    "bp": 1_000_000 + i * 10_000,
                    "a1": "A",
                    "a2": "G",
                    "freq": 0.2,
                }
                for i in range(10)
            ]
            probe = [{"chr": 1, "id": "P0", "gd": 0, "bp": 1_010_000, "gene": "G0", "orien": "+"}]
            cells = {(0, si): (0.1 + 0.01 * si, 0.05) for si in range(8)}
            write_sparse_besd(cwd / "src", snps, probe, cells)
            patch_sparse_columns(cwd / "src", {1: col_value})
            write_lines(cwd / "list.txt", ["src"])

        return setup

    # save_besds_dbesd (geno-uni): 4 GiB row-buffer malloc fails; then 1 GiB val-buffer
    # malloc fails after the 1 GiB row-buffer malloc succeeds (memset runs later).
    suite.negative(
        "transform_combine_dense_row_buf_oom",
        ["--besd-flist", "list.txt", "--make-besd-dense", "--geno-uni", "--out", "out"],
        diagnostic="Memory error",
        setup=setup_dense_row_oom(536_870_912),
        check=check_empty_partial_besd,
        address_space_mb=3500,
    )
    suite.negative(
        "transform_combine_dense_val_buf_oom",
        ["--besd-flist", "list.txt", "--make-besd-dense", "--geno-uni", "--out", "out"],
        diagnostic="Memory error",
        setup=setup_dense_row_oom(134_217_728),
        check=check_empty_partial_besd,
        address_space_mb=3750,
    )

    def setup_low_density_oom(col_value):
        def setup(cwd):
            snps = [
                {
                    "chr": 1,
                    "id": f"rs{i}",
                    "gd": 0,
                    "bp": 1_000_000 + i * 10_000,
                    "a1": "A",
                    "a2": "G",
                    "freq": 0.2,
                }
                for i in range(20)
            ]
            probe = [{"chr": 1, "id": "P0", "gd": 0, "bp": 1_010_000, "gene": "G0", "orien": "+"}]
            cells = {(0, 0): (0.1, 0.05), (0, 1): (0.2, 0.05)}
            write_sparse_besd(cwd / "src", snps, probe, cells)
            patch_sparse_columns(cwd / "src", {1: col_value})
            write_lines(cwd / "list.txt", ["src"])

        return setup

    probe_alloc_diag = "ERROR: Memory allocation error when when reading the probe P0"

    # save_besds_sbesd (non-geno-uni) ridbuff / betasebuff allocation failures.
    suite.negative(
        "transform_combine_sparse_na_row_buf_oom",
        ["--besd-flist", "list.txt", "--make-besd-dense", "--out", "out"],
        diagnostic=probe_alloc_diag,
        setup=setup_low_density_oom(300_000_000),
        check=check_empty_partial_besd,
        address_space_mb=1400,
    )
    suite.negative(
        "transform_combine_sparse_na_val_buf_oom",
        ["--besd-flist", "list.txt", "--make-besd-dense", "--out", "out"],
        diagnostic=probe_alloc_diag,
        setup=setup_low_density_oom(50_331_648),
        check=check_empty_partial_besd,
        address_space_mb=736,
    )

    # save_besds_sbesd (geno-uni) ridbuff / betasebuff allocation failures.
    suite.negative(
        "transform_combine_sparse_gu_row_buf_oom",
        ["--besd-flist", "list.txt", "--make-besd-dense", "--geno-uni", "--out", "out"],
        diagnostic=probe_alloc_diag,
        setup=setup_low_density_oom(300_000_000),
        check=check_empty_partial_besd,
        address_space_mb=1400,
    )
    suite.negative(
        "transform_combine_sparse_gu_val_buf_oom",
        ["--besd-flist", "list.txt", "--make-besd-dense", "--geno-uni", "--out", "out"],
        diagnostic=probe_alloc_diag,
        setup=setup_low_density_oom(50_331_648),
        check=check_empty_partial_besd,
        address_space_mb=736,
    )

    # save_slct_besds_sbesd (geno-uni) ridbuff / betasebuff allocation failures.
    suite.negative(
        "transform_combine_select_gu_row_buf_oom",
        ["--besd-flist", "list.txt", "--geno-uni", "--out", "out"],
        diagnostic=probe_alloc_diag,
        setup=setup_low_density_oom(300_000_000),
        check=check_empty_partial_besd,
        address_space_mb=1400,
    )
    suite.negative(
        "transform_combine_select_gu_val_buf_oom",
        ["--besd-flist", "list.txt", "--geno-uni", "--out", "out"],
        diagnostic=probe_alloc_diag,
        setup=setup_low_density_oom(50_331_648),
        check=check_empty_partial_besd,
        address_space_mb=736,
    )

    def setup_make_besd_oom(col_value):
        def setup(cwd):
            snps = [
                {
                    "chr": 1,
                    "id": f"rs{i}",
                    "gd": 0,
                    "bp": 1_000_000 + i * 10_000,
                    "a1": "A",
                    "a2": "G",
                    "freq": 0.2,
                }
                for i in range(10)
            ]
            probe = [{"chr": 1, "id": "P0", "gd": 0, "bp": 1_010_000, "gene": "G0", "orien": "+"}]
            cells = {(0, si): (0.1 + 0.01 * si, 0.05) for si in range(5)}
            write_sparse_besd(cwd / "src", snps, probe, cells)
            patch_sparse_columns(cwd / "src", {1: col_value})

        return setup

    # get_snpinfo_cur_prb_sparse row_char_ptr / val_char_ptr allocation failures.
    suite.negative(
        "transform_make_besd_sparse_row_buf_oom",
        ["--beqtl-summary", "src", "--make-besd", "--out", "out"],
        diagnostic="Memory error",
        setup=setup_make_besd_oom(300_000_000),
        check=check_empty_partial_besd,
        address_space_mb=1400,
    )
    suite.negative(
        "transform_make_besd_sparse_val_buf_oom",
        ["--beqtl-summary", "src", "--make-besd", "--out", "out"],
        diagnostic="Memory error",
        setup=setup_make_besd_oom(78_643_200),
        check=check_empty_partial_besd,
        address_space_mb=1060,
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--smr", required=True, type=Path)
    parser.add_argument(
        "--reference",
        type=Path,
        default=os.environ.get("SMR_REFERENCE_BINARY") or None,
    )
    parser.add_argument("--work-dir", required=True, type=Path)
    args = parser.parse_args()

    smr_bin = args.smr.resolve()
    if not smr_bin.is_file():
        parser.error(f"--smr binary not found: {smr_bin}")
    ref_bin = args.reference.resolve() if args.reference else None
    if ref_bin is not None and not ref_bin.is_file():
        parser.error(f"--reference binary not found: {ref_bin}")

    work_dir = args.work_dir.resolve()
    work_dir.mkdir(parents=True, exist_ok=True)
    suite = Suite(smr_bin, ref_bin, work_dir)
    fx = build_fixtures(suite.input_dir, suite.lists_dir)

    run_meta_scenarios(suite, fx)
    run_update_scenarios(suite, fx)
    run_query_scenarios(suite, fx)
    run_bfile_scenarios(suite, fx)
    run_transform_scenarios(suite)

    print(
        f"BESD ops regression passed: {suite.positive_count} positive, "
        f"{suite.negative_count} negative scenarios."
    )
    print(f"Skipped {len(suite.skipped)} scenarios.")
    for skipped_name, skip_reason in suite.skipped:
        print(f"  SKIP {skipped_name}: {skip_reason}")
    if ref_bin is not None:
        print(f"Reference byte comparison passed for {suite.reference_checked} positive scenarios.")
    else:
        print("Reference byte comparison skipped (pass --reference or SMR_REFERENCE_BINARY).")


if __name__ == "__main__":
    main()
