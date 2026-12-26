#!/usr/bin/env python3
"""Plot edge-case regression tests for SMR_plot.cpp and SMR.cpp options.

Targets the remaining CLI-reachable branches in src/SMR_plot.cpp
(HEIDI new-method LD pruning, smr_heidi_plot skips, plot_triple/newheidi
validation, sparse/dense combinations, e2m/mQTL/eQTL stage guards, unique
eQTL SNP insertion, count_cis/trans empty/missing input, and buffered output
write failures) plus duplicate --gwas-summary/--eqtl-summary parsing and
diagnostic error handling in src/SMR.cpp.

Known plot bugs intentionally not treated as failures:
  * plot modes ignore --heidi-off for the main eSMR/mSMR tests.
  * plot_triple truncates the last character of gene names for mSMR/e2m
    annotation lookup (the fixture includes both full and truncated names).
"""

import argparse
import copy
import math
import os
import random
import shutil
import struct
import subprocess
from pathlib import Path

from run_regression import assert_close, read_table
from stat_oracle import heidi_cpp_core

DENSE_FILE_TYPE_3 = 5
SPARSE_FILE_TYPE_3 = 3
RESERVED_UNITS = 16

BUFFER_LIMIT = 4096
TRIPLE_MARKER = "PADGENETRIPLE"
NEWHEIDI_MARKER = "PADGENENEWHEIDI"


def f32(value):
    return struct.unpack("=f", struct.pack("=f", float(value)))[0]


def write_lines(path, lines):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("".join(line + "\n" for line in lines), encoding="utf-8")


def write_dataset(prefix, snps, probes, cells, dense):
    """Write a .esi/.epi/.besd triplet for sparse or dense type-3 BESD."""
    prefix = Path(prefix)
    prefix.parent.mkdir(parents=True, exist_ok=True)
    esi_lines = [
        "\t".join(
            [
                str(snp["chr"]),
                snp["id"],
                "0",
                str(snp["bp"]),
                snp["a1"],
                snp["a2"],
                format(snp["freq"], ".12g"),
            ]
        )
        for snp in snps
    ]
    epi_lines = [
        "\t".join(
            [
                str(probe["chr"]),
                probe["id"],
                "0",
                str(probe["bp"]),
                probe["gene"],
                probe["orien"],
            ]
        )
        for probe in probes
    ]
    write_lines(str(prefix) + ".esi", esi_lines)
    write_lines(str(prefix) + ".epi", epi_lines)

    if dense:
        header = [DENSE_FILE_TYPE_3, -9, len(snps), len(probes)] + [-9] * 12
        payload = bytearray(struct.pack("=16i", *header))
        for probe_index in range(len(probes)):
            betas = []
            ses = []
            for snp_index in range(len(snps)):
                if (probe_index, snp_index) in cells:
                    beta, se = cells[(probe_index, snp_index)]
                    betas.append(f32(beta))
                    ses.append(f32(se))
                else:
                    betas.append(0.0)
                    ses.append(-9.0)
            payload += struct.pack(f"={2 * len(snps)}f", *(betas + ses))
        prefix.with_suffix(".besd").write_bytes(payload)
        return

    header = [SPARSE_FILE_TYPE_3, -9, len(snps), len(probes)] + [-9] * 12
    columns = [0] * (2 * len(probes) + 1)
    row_ids = []
    values = []
    for probe_index in range(len(probes)):
        items = sorted(
            (snp_index, cells[(probe_index, snp_index)])
            for snp_index in range(len(snps))
            if (probe_index, snp_index) in cells
        )
        count = len(items)
        start = columns[2 * probe_index]
        columns[2 * probe_index + 1] = start + count
        columns[2 * probe_index + 2] = start + 2 * count
        row_ids.extend(snp_index for snp_index, _ in items)
        row_ids.extend(snp_index for snp_index, _ in items)
        values.extend(f32(pair[0]) for _, pair in items)
        values.extend(f32(pair[1]) for _, pair in items)
    payload = bytearray(struct.pack("=16i", *header))
    payload += struct.pack("=Q", len(values))
    payload += struct.pack(f"={len(columns)}Q", *columns)
    payload += struct.pack(f"={len(row_ids)}I", *row_ids)
    payload += struct.pack(f"={len(values)}f", *values)
    prefix.with_suffix(".besd").write_bytes(payload)


def pack_dosages(dosages):
    packed = bytearray((len(dosages) + 3) // 4)
    for index, dosage in enumerate(dosages):
        code = {2: 0, 1: 2, 0: 3}.get(dosage, 1)
        packed[index // 4] |= code << (2 * (index % 4))
    return bytes(packed)


def write_plink(prefix, snps, genotypes):
    prefix = Path(prefix)
    prefix.parent.mkdir(parents=True, exist_ok=True)
    individual_count = len(genotypes[0])
    write_lines(
        str(prefix) + ".fam",
        [f"F{i} I{i} 0 0 1 -9" for i in range(individual_count)],
    )
    write_lines(
        str(prefix) + ".bim",
        [
            f"{snp['chr']} {snp['id']} 0 {snp['bp']} {snp['a1']} {snp['a2']}"
            for snp in snps
        ],
    )
    payload = bytearray(b"\x6c\x1b\x01")
    for row in genotypes:
        payload += pack_dosages(row)
    Path(str(prefix) + ".bed").write_bytes(bytes(payload))


def write_gwas(path, snps, values):
    lines = ["SNP\tA1\tA2\tfreq\tb\tse\tp\tN"]
    for snp, (beta, se, pvalue) in zip(snps, values):
        lines.append(
            f"{snp['id']}\t{snp['a1']}\t{snp['a2']}\t"
            f"{format(snp['freq'], '.12g')}\t{beta}\t{se}\t{pvalue}\t100"
        )
    write_lines(path, lines)


def write_genes(path, rows):
    write_lines(path, ["\t".join(str(value) for value in row) for row in rows])


def replace_epi_gene(prefix, probe_id, new_gene):
    epi_path = Path(str(prefix) + ".epi")
    lines = epi_path.read_text(encoding="utf-8").splitlines()
    changed = 0
    updated = []
    for line in lines:
        fields = line.split("\t")
        if len(fields) >= 5 and fields[1] == probe_id:
            fields[4] = new_gene
            changed += 1
        updated.append("\t".join(fields))
    if changed == 0:
        raise AssertionError(f"probe {probe_id} not found in {epi_path}")
    epi_path.write_text("\n".join(updated) + "\n", encoding="utf-8")


def copy_triplet(source_prefix, destination_prefix):
    source_prefix = Path(source_prefix)
    destination_prefix = Path(destination_prefix)
    destination_prefix.parent.mkdir(parents=True, exist_ok=True)
    for suffix in (".besd", ".esi", ".epi"):
        shutil.copyfile(str(source_prefix) + suffix, str(destination_prefix) + suffix)


def invoke(binary, args, cwd, log_path=None, timeout=120):
    env = os.environ.copy()
    env.update(
        {
            "OMP_NUM_THREADS": "1",
            "OMP_DYNAMIC": "FALSE",
            "MKL_NUM_THREADS": "1",
            "MKL_DYNAMIC": "FALSE",
            "OPENBLAS_NUM_THREADS": "1",
            "VECLIB_MAXIMUM_THREADS": "1",
        }
    )
    command = [str(binary), *[str(arg) for arg in args]]
    result = subprocess.run(
        command,
        cwd=str(cwd),
        env=env,
        capture_output=True,
        text=True,
        timeout=timeout,
        check=False,
    )
    if log_path is not None:
        log_path = Path(log_path)
        log_path.parent.mkdir(parents=True, exist_ok=True)
        log_path.write_text(
            "$ " + " ".join(command) + "\n" + result.stdout + result.stderr,
            encoding="utf-8",
        )
    output = result.stdout + result.stderr
    for marker in ("AddressSanitizer", "UndefinedBehaviorSanitizer", "runtime error:"):
        if marker in output:
            raise AssertionError(f"{marker} in output for {command}:\n{output[-4000:]}")
    if result.returncode < 0:
        raise AssertionError(
            f"process crashed with signal {-result.returncode}: {command}\n{output[-4000:]}"
        )
    return result


def dev_full_available():
    """True when /dev/full exists and is a character device (write-failure target)."""
    full = Path("/dev/full")
    try:
        return full.exists() and full.is_char_device()
    except OSError:
        return False


def skip_dev_full_scenario(name):
    """Print a skip notice and return True when /dev/full is unavailable on this platform."""
    if dev_full_available():
        return False
    print(f"SKIPPED {name}: /dev/full is not available on this platform")
    return True


class Runner:
    def __init__(self, binary, work_dir, reference):
        self.binary = Path(binary).resolve()
        self.work_dir = Path(work_dir).resolve()
        self.reference = Path(reference).resolve() if reference is not None else None
        self.log_dir = self.work_dir / "logs"
        self.scenario_dir = self.work_dir / "scenarios"
        self.positive_count = 0
        self.negative_count = 0

    def run(self, name, args, cwd, expected=0, stdout_has=(), stderr_has=()):
        cwd = Path(cwd)
        cwd.mkdir(parents=True, exist_ok=True)
        result = invoke(
            self.binary,
            args,
            cwd,
            log_path=self.log_dir / f"{name}.log",
        )
        output = result.stdout + result.stderr
        if result.returncode != expected:
            raise AssertionError(
                f"{name}: exit {result.returncode} != expected {expected}\n"
                f"args={args}\n{output[-4000:]}"
            )
        for needle in stdout_has:
            if needle not in result.stdout:
                raise AssertionError(f"{name}: stdout missing {needle!r}\n{result.stdout[-2000:]}")
        for needle in stderr_has:
            if needle not in result.stderr:
                raise AssertionError(f"{name}: stderr missing {needle!r}\n{result.stderr[-2000:]}")
        if expected == 0:
            self.positive_count += 1
        else:
            self.negative_count += 1
        return result

    def fresh(self, name):
        cwd = self.scenario_dir / name
        if cwd.exists():
            shutil.rmtree(cwd)
        cwd.mkdir(parents=True)
        return cwd


def build_basic_fixture(root):
    root = Path(root)
    if root.exists():
        shutil.rmtree(root)
    root.mkdir(parents=True)

    rng = random.Random(4242)
    individual_count = 40
    snps = [
        {"chr": 1, "id": "rs1", "bp": 995000, "a1": "A", "a2": "G"},
        {"chr": 1, "id": "rs2", "bp": 1000000, "a1": "A", "a2": "G"},
        {"chr": 1, "id": "rs3", "bp": 1005000, "a1": "A", "a2": "G"},
        {"chr": 1, "id": "rs4", "bp": 1010000, "a1": "A", "a2": "G"},
    ]
    genotypes = []
    for snp in snps:
        row = [rng.choice([0, 1, 2]) for _ in range(individual_count)]
        if len(set(row)) < 2:
            row[0] = 2 - row[0]
            row[1] = 2 - row[1]
        snp["freq"] = round(sum(row) / len(row) / 2.0, 8)
        genotypes.append(row)

    write_plink(root / "ref", snps, genotypes)
    write_gwas(
        root / "gwas.ma",
        snps,
        [(0.3, 0.1, 1e-4), (0.5, 0.12, 1e-5), (-0.2, 0.08, 1e-2), (0.4, 0.11, 1e-3)],
    )
    genes = [
        (1, 960000, 990000, "MGENE", "+"),
        (1, 980000, 1000000, "MGENE1", "+"),
        (1, 990000, 1010000, "EGENE1", "+"),
        (1, 1005000, 1030000, "MGENE2", "-"),
        (1, 1010001, 1040000, "EGENE2", "-"),
    ]
    write_genes(root / "genes.txt", genes)

    m_probes = [
        {"chr": 1, "id": "M1", "bp": 1000000, "gene": "MGENE1", "orien": "+"},
        {"chr": 1, "id": "M2", "bp": 1020000, "gene": "MGENE2", "orien": "-"},
    ]
    e_probes = [
        {"chr": 1, "id": "E1", "bp": 1000000, "gene": "EGENE1", "orien": "+"},
        {"chr": 1, "id": "E2", "bp": 1020000, "gene": "EGENE2", "orien": "-"},
    ]
    eqtl_values = [(0.8, 0.05), (1.1, 0.07), (0.6, 0.04), (1.3, 0.08)]
    cells = {
        (probe_index, snp_index): (
            eqtl_values[snp_index][0] * (1.0 + 0.05 * probe_index),
            eqtl_values[snp_index][1],
        )
        for probe_index in range(2)
        for snp_index in range(4)
    }
    for name, probes in (("m_sparse", m_probes), ("m_dense", m_probes), ("e_sparse", e_probes), ("e_dense", e_probes)):
        write_dataset(root / name, snps, probes, cells, dense=name.endswith("dense"))

    return {
        "root": root,
        "snps": snps,
        "genotypes": genotypes,
        "m_probes": m_probes,
        "e_probes": e_probes,
        "cells": cells,
        "ref": root / "ref",
        "gwas": root / "gwas.ma",
        "genes": root / "genes.txt",
        "m_sparse": root / "m_sparse",
        "m_dense": root / "m_dense",
        "e_sparse": root / "e_sparse",
        "e_dense": root / "e_dense",
    }


def build_heidi_ld_fixture(root):
    root = Path(root)
    if root.exists():
        shutil.rmtree(root)
    root.mkdir(parents=True)
    vectors = {
        "T": [
            1, 1, 0, 1, 2, 1, 1, 1, 1, 1, 2, 0, 2, 0, 1, 0, 0, 2, 1, 2,
            2, 2, 0, 1, 0, 2, 0, 2, 1, 1, 2, 0, 1, 1, 1, 2, 2, 0, 2, 1,
        ],
        "A": [
            0, 0, 1, 0, 0, 0, 0, 2, 1, 2, 1, 1, 2, 0, 2, 2, 2, 2, 1, 2,
            2, 1, 2, 1, 1, 2, 0, 0, 1, 2, 1, 0, 0, 0, 1, 1, 1, 1, 2, 0,
        ],
        "C": [
            2, 1, 0, 0, 0, 1, 1, 1, 1, 1, 2, 2, 1, 0, 2, 0, 0, 2, 2, 1,
            0, 1, 0, 0, 0, 1, 2, 0, 0, 0, 1, 1, 1, 2, 0, 0, 2, 0, 1, 0,
        ],
    }
    vectors["B"] = list(vectors["A"])
    order = ["T", "A", "B", "C"]
    positions = [995000, 1000000, 1005000, 1010000]
    snps = []
    for snp_id, bp in zip(order, positions):
        vector = vectors[snp_id]
        snps.append(
            {
                "chr": 1,
                "id": snp_id,
                "bp": bp,
                "a1": "A",
                "a2": "G",
                "freq": sum(vector) / len(vector) / 2.0,
            }
        )
    write_plink(root / "ref", snps, [vectors[snp_id] for snp_id in order])
    write_gwas(root / "gwas.ma", snps, [(0.4, 0.1, 1e-4)] * 4)
    write_genes(
        root / "genes.txt",
        [(1, 900000, 1100000, "G1", "+"), (1, 900000, 1100000, "G", "-")],
    )
    probes = [{"chr": 1, "id": "P1", "bp": 1000000, "gene": "G1", "orien": "+"}]
    zscores = {"T": 1.0, "A": 0.9, "B": 0.85, "C": 0.8}
    cells = {(0, index): (zscores[snp_id], 0.001) for index, snp_id in enumerate(order)}
    write_dataset(root / "ds", snps, probes, cells, dense=False)
    return {
        "root": root,
        "ref": root / "ref",
        "gwas": root / "gwas.ma",
        "genes": root / "genes.txt",
        "ds": root / "ds",
    }


def dosage_correlation(left, right):
    """Pearson correlation from integer dosages, without using SMR output."""
    count = len(left)
    left_mean = sum(left) / count
    right_mean = sum(right) / count
    covariance = sum(
        (left[index] - left_mean) * (right[index] - right_mean)
        for index in range(count)
    )
    left_ss = sum((value - left_mean) ** 2 for value in left)
    right_ss = sum((value - right_mean) ** 2 for value in right)
    return covariance / math.sqrt(left_ss * right_ss)


def build_heidi_boundary_fixture(root):
    """Exact r(T,A)=-0.5 and r(T,C)=r(A,C)=0.25 dose fixture.

    T=(0,0,0,0,1,1), A=(0,0,1,1,0,0), C=(0,0,0,1,0,1)
    gives integer scatter-matrix covariance entries -4, 2 and 2, with all
    variances 8. Thus r^2(T,A)=1/4 exactly, including ld_calc_o2m's raw-dosage
    calculation, while C passes the strict ld_min=0 lower bound. P1/P2 use
    non-equal Wald ratios (2, 1.92, 1.875 and 2, 1.5, 1.875), avoiding the
    existing pchisqsum(0) NaN branch and yielding finite independent p-values.
    Pempty has only T above the eQTL threshold, forcing the empty-candidate
    early return while retaining a significant SMR top SNP.
    """
    root = Path(root)
    if root.exists():
        shutil.rmtree(root)
    root.mkdir(parents=True)

    order = ["T", "A", "C"]
    vectors = {
        "T": [0, 0, 0, 0, 1, 1],
        "A": [0, 0, 1, 1, 0, 0],
        "C": [0, 0, 0, 1, 0, 1],
    }
    if dosage_correlation(vectors["T"], vectors["A"]) != -0.5:
        raise AssertionError("HEIDI boundary fixture no longer has exact r(T,A)=-0.5")
    for pair in (("T", "C"), ("A", "C")):
        if dosage_correlation(vectors[pair[0]], vectors[pair[1]]) != 0.25:
            raise AssertionError(f"HEIDI boundary fixture correlation changed for {pair}")

    positions = [995000, 1000000, 1005000]
    snps = [
        {
            "chr": 1,
            "id": snp_id,
            "bp": bp,
            "a1": "A",
            "a2": "G",
            "freq": sum(vectors[snp_id]) / len(vectors[snp_id]) / 2.0,
        }
        for snp_id, bp in zip(order, positions)
    ]
    write_plink(root / "ref", snps, [vectors[snp_id] for snp_id in order])

    # Binary fractions keep the expected ratios exact after BESD float32
    # storage. P2 changes only A: its ratio is 1.5 and |z| remains below T
    # but above C, so selection/top-SNP identity stays controlled.
    gwas_values = {
        "T": (0.25, 0.0125, 1.0e-8),
        "A": (0.1875, 0.0125, 1.0e-8),
        "C": (0.1171875, 0.0125, 1.0e-8),
    }
    write_gwas(root / "gwas.ma", snps, [gwas_values[snp_id] for snp_id in order])
    common_cells = {
        "T": (0.125, 0.015625),
        "C": (0.0625, 0.015625),
    }
    cells = {
        "P1": {**common_cells, "A": (0.09765625, 0.015625)},
        "P2": {**common_cells, "A": (0.125, 0.025)},
        "Pempty": {
            "T": common_cells["T"],
            "A": (0.015625, 0.015625),
            "C": (0.015625, 0.015625),
        },
    }
    probes = [
        {"chr": 1, "id": "P1", "bp": 1000000, "gene": "G1", "orien": "+"},
        {"chr": 1, "id": "P2", "bp": 1000100, "gene": "G2", "orien": "+"},
        {"chr": 1, "id": "Pempty", "bp": 1000200, "gene": "G3", "orien": "+"},
    ]
    besd_cells = {
        (probe_index, snp_index): cells[probe["id"]][snp_id]
        for probe_index, probe in enumerate(probes)
        for snp_index, snp_id in enumerate(order)
    }
    write_dataset(root / "ds", snps, probes, besd_cells, dense=False)
    write_genes(
        root / "genes.txt",
        [(1, 900000, 1100000, f"G{index}", "+") for index in range(1, 4)],
    )
    return {
        "root": root,
        "ref": root / "ref",
        "gwas": root / "gwas.ma",
        "genes": root / "genes.txt",
        "ds": root / "ds",
        "order": order,
        "vectors": vectors,
        "gwas_values": gwas_values,
        "cells": cells,
    }


def parse_plot_roles(text, mode):
    lines = text.splitlines(keepends=True)
    roles = {}
    index = 0

    def consume(role):
        nonlocal index
        if index >= len(lines):
            raise AssertionError(f"truncated plot while expecting {role}")
        roles.setdefault(role, index)
        index += 1

    def take_header(expected_tag):
        if index >= len(lines):
            raise AssertionError(f"missing {expected_tag} header")
        tokens = lines[index].split()
        if not tokens or tokens[0] != expected_tag:
            raise AssertionError(f"expected {expected_tag}, got {lines[index]!r}")
        return int(tokens[1])

    if mode == "triple":
        count = take_header("$eprobe")
        consume("eprobe_header")
        for _ in range(count):
            consume("eprobe_row")
        count = take_header("$mprobe")
        consume("mprobe_header")
        for _ in range(count):
            consume("mprobe_row")
        count = take_header("$m2eprobe")
        consume("m2eprobe_header")
        for _ in range(count):
            consume("m2eprobe_row")
        count = take_header("$SNP")
        consume("snp_header")
        for _ in range(count):
            consume("snp_row")
        count = take_header("$GWAS")
        consume("gwas_header")
        for _ in range(count):
            consume("gwas_row")
        block_count = take_header("$eQTL")
        consume("eqtl_header")
        for _ in range(block_count):
            block_tokens = lines[index].split()
            consume("eqtl_block_header")
            for _ in range(int(block_tokens[1])):
                consume("eqtl_row")
        block_count = take_header("$mQTL")
        consume("mqtl_header")
        for _ in range(block_count):
            block_tokens = lines[index].split()
            consume("mqtl_block_header")
            for _ in range(int(block_tokens[1])):
                consume("mqtl_row")
        count = take_header("$Gene")
        consume("gene_header")
        for _ in range(count):
            consume("gene_row")
    else:
        count = take_header("$probe")
        consume("probe_header")
        for _ in range(count):
            consume("probe_row")
        count = take_header("$SNP")
        consume("snp_header")
        for _ in range(count):
            consume("snp_row")
        count = take_header("$GWAS")
        consume("gwas_header")
        for _ in range(count):
            consume("gwas_row")
        block_count = take_header("$eQTL")
        consume("eqtl_header")
        for _ in range(block_count):
            block_tokens = lines[index].split()
            consume("eqtl_block_header")
            for _ in range(int(block_tokens[1])):
                consume("eqtl_row")
        if index < len(lines):
            count = take_header("$Gene")
            consume("gene_header")
            for _ in range(count):
                consume("gene_row")

    if index != len(lines):
        raise AssertionError(f"unparsed trailing plot lines: {lines[index:]!r}")
    return lines, roles


def parse_probe_rows_and_blocks(text, mode, probe_role, qtl_role):
    lines, roles = parse_plot_roles(text, mode)
    probe_index = roles[f"{probe_role}_header"]
    probe_count = int(lines[probe_index].split()[1])
    probe_rows = [
        lines[probe_index + 1 + offset].split()
        for offset in range(probe_count)
    ]
    block_index = roles[f"{qtl_role}_header"]
    block_count = int(lines[block_index].split()[1])
    cursor = block_index + 1
    block_ids = []
    for _ in range(block_count):
        tokens = lines[cursor].split()
        block_ids.append(tokens[0])
        cursor += 1 + int(tokens[1])
    return probe_rows, block_ids


def solve_pad_length(base_lines, pad_line_index, target_index):
    lengths = [len(line) for line in base_lines]
    base_before = sum(lengths[:target_index])
    if pad_line_index == target_index:
        return max(0, BUFFER_LIMIT + 1 - base_before - lengths[target_index])
    if pad_line_index > target_index:
        raise AssertionError("padding line must not follow target line")
    target_length = lengths[target_index]
    desired_before = BUFFER_LIMIT - target_length // 2
    if desired_before < base_before + 1:
        raise AssertionError(
            f"baseline output too large before target: {base_before} vs {desired_before}"
        )
    return desired_before - base_before


def triple_args(fixt, first_prefix, second_prefix, probe="E1", extra=(), summary_flag="--beqtl-summary"):
    return [
        "--bfile", fixt["ref"],
        "--gwas-summary", fixt["gwas"],
        summary_flag, first_prefix,
        summary_flag, second_prefix,
        "--plot",
        "--probe", probe,
        "--probe-wind", "200",
        "--gene-list", fixt["genes"],
        "--ld-lower-limit", "0",
        "--ld-upper-limit", "1",
        "--out", "res",
        *extra,
    ]


def newheidi_args(fixt, prefix, probe="M1", extra=()):
    return [
        "--bfile", fixt["ref"],
        "--gwas-summary", fixt["gwas"],
        "--beqtl-summary", prefix,
        "--plot",
        "--probe", probe,
        "--probe-wind", "200",
        "--gene-list", fixt["genes"],
        "--ld-lower-limit", "0",
        "--ld-upper-limit", "1",
        "--out", "res",
        *extra,
    ]


def verify_triple_positive(path, label):
    if not path.is_file():
        raise AssertionError(f"{label}: missing plot file {path}")
    text = path.read_text(encoding="utf-8")
    expected = [
        "$eprobe 2 E1",
        "$mprobe 2",
        "$m2eprobe 2",
        "$SNP 4",
        "$GWAS 4",
        "$eQTL 2",
        "$mQTL 2",
        "$Gene 5",
    ]
    for marker in expected:
        if marker not in text:
            raise AssertionError(f"{label}: missing {marker!r}")
    # Annotation lookup for mSMR/e2m probes finds the gene (either the truncated
    # name used by the current plot_triple code or the full name if fixed).
    mprobe_annotated = text.count("M1 1 1000000 MGENE1 960000 990000 +") + text.count(
        "M1 1 1000000 MGENE1 980000 1000000 +"
    )
    if mprobe_annotated != 2:
        raise AssertionError(f"{label}: mprobe/m2eprobe gene annotation lookup missing")
    if "E1 1 1000000 EGENE1 990000 1010000 +" not in text:
        raise AssertionError(f"{label}: eprobe GP annotation row missing")


def verify_newheidi_positive(path, label):
    if not path.is_file():
        raise AssertionError(f"{label}: missing plot file {path}")
    text = path.read_text(encoding="utf-8")
    for marker in ("$probe 2 M1", "$SNP 4", "$GWAS 4", "$eQTL 2", "$Gene 5"):
        if marker not in text:
            raise AssertionError(f"{label}: missing {marker!r}")
    if "M1 1 1000000 MGENE1 980000 1000000 +" not in text:
        raise AssertionError(f"{label}: newheidi probe row missing")


def build_edge_datasets(fixt):
    root = fixt["root"]
    snps = fixt["snps"]
    m_probes = fixt["m_probes"]
    e_probes = fixt["e_probes"]
    cells = fixt["cells"]
    datasets = {}

    empty_prefix = root / "empty_sparse"
    write_dataset(empty_prefix, snps[:1], m_probes[:1], {}, dense=False)
    datasets["empty_sparse"] = empty_prefix

    e_nocells = root / "e_nocells"
    write_dataset(e_nocells, snps, e_probes, {}, dense=False)
    datasets["e_nocells"] = e_nocells

    m_nocells = root / "m_nocells"
    write_dataset(m_nocells, snps, m_probes, {}, dense=False)
    datasets["m_nocells"] = m_nocells

    partial_cells = {(1, snp_index): cells[(1, snp_index)] for snp_index in range(4)}
    e_partial = root / "e_partial"
    write_dataset(e_partial, snps, e_probes, partial_cells, dense=False)
    datasets["e_partial"] = e_partial

    m725_cells = {(0, 0): (1.0, 0.1)}
    m725 = root / "m725"
    write_dataset(m725, snps, m_probes[:1], m725_cells, dense=False)
    datasets["m725"] = m725
    e725_cells = {
        (0, 1): (0.8, 0.05),
        (0, 2): (1.1, 0.07),
        (0, 3): (1.3, 0.08),
    }
    e725 = root / "e725"
    write_dataset(e725, snps, e_probes[:1], e725_cells, dense=False)
    datasets["e725"] = e725

    snps_m_freq = copy.deepcopy(snps)
    snps_e_freq = copy.deepcopy(snps)
    for index in range(1, 4):
        snps_m_freq[index]["freq"] = snps[index]["freq"] + 0.12
        snps_e_freq[index]["freq"] = snps[index]["freq"] - 0.12
    m_freq = root / "m_freq"
    e_freq = root / "e_freq"
    write_dataset(m_freq, snps_m_freq, m_probes, cells, dense=False)
    write_dataset(e_freq, snps_e_freq, e_probes, cells, dense=False)
    datasets["m_freq"] = m_freq
    datasets["e_freq"] = e_freq

    extra_snps = copy.deepcopy(snps)
    extra_snps.append(
        {"chr": 1, "id": "rsEXTRA", "bp": 1020000, "a1": "A", "a2": "G", "freq": 0.5}
    )
    eqtl_values = [(0.8, 0.05), (1.1, 0.07), (0.6, 0.04), (1.3, 0.08), (0.9, 0.06)]
    extra_cells = {}
    for probe_index in range(2):
        for snp_index in range(5):
            beta, se = eqtl_values[snp_index]
            extra_cells[(probe_index, snp_index)] = (
                beta * (1.0 + 0.05 * probe_index),
                se,
            )
    e_extra = root / "e_extra"
    write_dataset(e_extra, extra_snps, e_probes, extra_cells, dense=False)
    datasets["e_extra"] = e_extra

    skip_probes = [
        {"chr": 1, "id": "Pstrong", "bp": 1000000, "gene": "MGENE1", "orien": "+"},
        {"chr": 1, "id": "Pweak", "bp": 1010000, "gene": "MGENE2", "orien": "-"},
        {"chr": 1, "id": "Pempty", "bp": 1020000, "gene": "EGENE1", "orien": "+"},
    ]
    eqtl = [(0.8, 0.05), (1.1, 0.07), (0.6, 0.04), (1.3, 0.08)]
    skip_cells = {}
    for snp_index in range(4):
        skip_cells[(0, snp_index)] = eqtl[snp_index]
        skip_cells[(1, snp_index)] = (0.0005, 1.0)
    ds_skip = root / "ds_skip"
    write_dataset(ds_skip, snps, skip_probes, skip_cells, dense=False)
    datasets["ds_skip"] = ds_skip

    m_alt_cells_values = [(1.5, 0.05), (0.7, 0.06), (0.5, 0.05), (0.6, 0.06)]
    m_alt_cells = {
        (probe_index, snp_index): (
            m_alt_cells_values[snp_index][0] * (1.0 + 0.03 * probe_index),
            m_alt_cells_values[snp_index][1],
        )
        for probe_index in range(2)
        for snp_index in range(4)
    }
    m_alt = root / "m_alt"
    write_dataset(m_alt, snps, m_probes, m_alt_cells, dense=False)
    datasets["m_alt"] = m_alt

    return datasets


def prepare_write_baselines(runner, fixt, data_root):
    """Create padded-gene base datasets and return baseline line/role metadata."""
    results = {}
    triple_data = data_root / "triple_pad_base"
    copy_triplet(fixt["e_sparse"], triple_data)
    replace_epi_gene(triple_data, "E1", TRIPLE_MARKER)
    triple_base_cwd = data_root / "triple_pad_base_cwd"
    triple_base_cwd.mkdir(parents=True, exist_ok=True)
    triple_base_args = triple_args(fixt, fixt["m_sparse"], triple_data)
    result = invoke(
        runner.binary,
        triple_base_args,
        triple_base_cwd,
        log_path=runner.log_dir / "baseline_triple_pad.log",
    )
    if result.returncode != 0:
        raise AssertionError("baseline padded triple plot failed")
    triple_text = (triple_base_cwd / "plot" / "res.E1.txt").read_text(encoding="utf-8")
    lines, roles = parse_plot_roles(triple_text, "triple")
    marker_lines = [i for i, line in enumerate(lines) if TRIPLE_MARKER in line]
    if len(marker_lines) != 1:
        raise AssertionError(f"triple marker lines not unique: {marker_lines}")
    results["triple"] = {
        "data": triple_data,
        "args": triple_base_args,
        "lines": lines,
        "roles": roles,
        "pad_index": marker_lines[0],
        "probe": "E1",
        "marker": TRIPLE_MARKER,
    }

    new_data = data_root / "newheidi_pad_base"
    copy_triplet(fixt["m_sparse"], new_data)
    replace_epi_gene(new_data, "M1", NEWHEIDI_MARKER)
    new_base_cwd = data_root / "newheidi_pad_base_cwd"
    new_base_cwd.mkdir(parents=True, exist_ok=True)
    new_base_args = newheidi_args(fixt, new_data)
    result = invoke(
        runner.binary,
        new_base_args,
        new_base_cwd,
        log_path=runner.log_dir / "baseline_newheidi_pad.log",
    )
    if result.returncode != 0:
        raise AssertionError("baseline padded newheidi plot failed")
    new_text = (new_base_cwd / "plot" / "res.M1.txt").read_text(encoding="utf-8")
    lines, roles = parse_plot_roles(new_text, "newheidi")
    marker_lines = [i for i, line in enumerate(lines) if NEWHEIDI_MARKER in line]
    if len(marker_lines) != 1:
        raise AssertionError(f"newheidi marker lines not unique: {marker_lines}")
    results["newheidi"] = {
        "data": new_data,
        "args": new_base_args,
        "lines": lines,
        "roles": roles,
        "pad_index": marker_lines[0],
        "probe": "M1",
        "marker": NEWHEIDI_MARKER,
    }
    return results


def run_write_failure_suite(runner, fixt, write_bases):
    triple_roles = [
        "eprobe_row",
        "mprobe_header",
        "mprobe_row",
        "m2eprobe_header",
        "m2eprobe_row",
        "snp_header",
        "snp_row",
        "gwas_header",
        "gwas_row",
        "eqtl_header",
        "eqtl_block_header",
        "eqtl_row",
        "mqtl_header",
        "mqtl_block_header",
        "mqtl_row",
        "gene_header",
        "gene_row",
    ]
    for role in triple_roles:
        base = write_bases["triple"]
        if role not in base["roles"]:
            raise AssertionError(f"triple baseline has no role {role}")
        target_index = base["roles"][role]
        pad = solve_pad_length(base["lines"], base["pad_index"], target_index)
        name = f"plot_triple_write_{role}"
        if skip_dev_full_scenario(name):
            continue
        cwd = runner.fresh(name)
        case_data = cwd / "data"
        copy_triplet(base["data"], case_data)
        replace_epi_gene(case_data, "E1", base["marker"] + "X" * pad)
        plot_dir = cwd / "plot"
        plot_dir.mkdir()
        (plot_dir / "res.E1.txt").symlink_to("/dev/full")
        args = triple_args(fixt, fixt["m_sparse"], case_data)
        result = runner.run(
            name,
            args,
            cwd,
            expected=1,
            stdout_has=("ERROR: in writing file",),
        )
        if "ERROR: in writing file" not in result.stdout:
            raise AssertionError(f"{name}: missing write failure diagnostic")

    new_roles = [
        "probe_row",
        "snp_header",
        "snp_row",
        "gwas_header",
        "gwas_row",
        "eqtl_header",
        "eqtl_block_header",
        "eqtl_row",
        "gene_header",
        "gene_row",
    ]
    for role in new_roles:
        base = write_bases["newheidi"]
        if role not in base["roles"]:
            raise AssertionError(f"newheidi baseline has no role {role}")
        target_index = base["roles"][role]
        pad = solve_pad_length(base["lines"], base["pad_index"], target_index)
        name = f"plot_newheidi_write_{role}"
        if skip_dev_full_scenario(name):
            continue
        cwd = runner.fresh(name)
        case_data = cwd / "data"
        copy_triplet(base["data"], case_data)
        replace_epi_gene(case_data, "M1", base["marker"] + "X" * pad)
        plot_dir = cwd / "plot"
        plot_dir.mkdir()
        (plot_dir / "res.M1.txt").symlink_to("/dev/full")
        args = newheidi_args(fixt, case_data)
        runner.run(name, args, cwd, expected=1, stdout_has=("ERROR: in writing file",))


def run_open_failure_suite(runner, fixt):
    for mode in ("newheidi", "triple"):
        if mode == "newheidi":
            filename = "res.M1.txt"
            base_args = newheidi_args(fixt, fixt["m_sparse"])
        else:
            filename = "res.E1.txt"
            base_args = triple_args(fixt, fixt["m_sparse"], fixt["e_sparse"])

        name = f"plot_{mode}_plotdir_blocked"
        cwd = runner.fresh(name)
        (cwd / "plot").write_text("blocked\n", encoding="utf-8")
        runner.run(
            name,
            base_args,
            cwd,
            expected=1,
            stdout_has=(f"Open error ./plot/{filename}",),
        )

        name = f"plot_{mode}_target_dir_blocked"
        cwd = runner.fresh(name)
        (cwd / "plot" / filename).mkdir(parents=True)
        runner.run(
            name,
            base_args,
            cwd,
            expected=1,
            stdout_has=(f"Open error ./plot/{filename}",),
        )

        name = f"plot_{mode}_missing_parent"
        cwd = runner.fresh(name)
        args = [*base_args]
        out_index = args.index("--out")
        args[out_index + 1] = "absent/res"
        args.append("--disable-freq-ck")
        runner.run(
            name,
            args,
            cwd,
            expected=1,
            stdout_has=(f"Open error absent/plot/{filename}",),
        )


def expected_boundary_heidi(fixt, probe_id, retained):
    """Independent p/nsnp expectation for an explicitly selected SNP set."""
    by = [fixt["gwas_values"][snp_id][0] for snp_id in retained]
    se_y = [fixt["gwas_values"][snp_id][1] for snp_id in retained]
    bx = [f32(fixt["cells"][probe_id][snp_id][0]) for snp_id in retained]
    se_x = [f32(fixt["cells"][probe_id][snp_id][1]) for snp_id in retained]
    ld = [
        [dosage_correlation(fixt["vectors"][left], fixt["vectors"][right]) for right in retained]
        for left in retained
    ]
    ratios = [by[index] / bx[index] for index in range(len(retained))]
    if all(ratio == ratios[0] for ratio in ratios[1:]):
        # Every contrast in bxy_hetero3 is exactly zero, so its weighted
        # chi-square statistic is zero and the survival probability is one.
        # stat_oracle's saddlepoint implementation intentionally divides by
        # the statistic and therefore is not called for this degenerate case.
        return 1.0, len(retained)
    p_value, internal_nsnp = heidi_cpp_core(by, bx, se_y, se_x, ld)
    if internal_nsnp != len(retained) - 1:
        raise AssertionError(
            f"independent HEIDI oracle returned nsnp={internal_nsnp} for {retained}"
        )
    return p_value, len(retained)


def parse_newheidi_heidi_output(path):
    lines = Path(path).read_text(encoding="utf-8").splitlines()
    if not lines or not lines[0].startswith("$probe "):
        raise AssertionError(f"missing $probe header in {path}")
    probe_count = int(lines[0].split()[1])
    probe_rows = {}
    for line in lines[1:1 + probe_count]:
        fields = line.split()
        probe_rows[fields[0]] = fields
    eqtl_header = next(
        (index for index, line in enumerate(lines) if line.startswith("$eQTL ")),
        None,
    )
    if eqtl_header is None:
        raise AssertionError(f"missing $eQTL header in {path}")
    block_count = int(lines[eqtl_header].split()[1])
    blocks = {}
    block_order = []
    cursor = eqtl_header + 1
    for _ in range(block_count):
        header = lines[cursor].split()
        probe_id, count = header[0], int(header[1])
        cursor += 1
        rows = []
        for line in lines[cursor:cursor + count]:
            fields = line.split()
            rows.append((fields[0], fields[3]))
        cursor += count
        blocks[probe_id] = rows
        block_order.append(probe_id)
    return probe_rows, blocks, block_order


def boundary_plot_args(fixt, ld_top, extra=()):
    args = newheidi_args(fixt, fixt["ds"], probe="P1", extra=extra)
    args[args.index("--ld-upper-limit") + 1] = format(ld_top, ".17g")
    return args


def boundary_standard_args(fixt, ld_top):
    return [
        "--bfile", fixt["ref"],
        "--gwas-summary", fixt["gwas"],
        "--beqtl-summary", fixt["ds"],
        "--smr",
        "--ld-lower-limit", "0",
        "--ld-upper-limit", format(ld_top, ".17g"),
        "--heidi-min-m", "2",
        "--out", "res",
    ]


def expected_boundary_ld_rows(fixt, retained):
    # The retained table is in test order and its first entry has the largest
    # |z| in every non-degenerate case. outld is C(reference, current), while
    # SNPs absent from ldrs retain the writer's NA sentinel.
    reference = retained[0]
    retained_set = set(retained)
    rows = []
    for snp_id in fixt["order"]:
        if snp_id not in retained_set:
            ld_text = "NA"
        else:
            value = dosage_correlation(fixt["vectors"][reference], fixt["vectors"][snp_id])
            ld_text = format(value, ".6g")
        rows.append((snp_id, ld_text))
    return rows


def verify_boundary_plot(path, fixt, retained):
    probe_rows, blocks, block_order = parse_newheidi_heidi_output(path)
    if block_order != ["P1", "P2", "Pempty"]:
        raise AssertionError(f"{path}: unexpected eQTL block order {block_order}")
    expected_ld = expected_boundary_ld_rows(fixt, retained)
    for probe_id in ("P1", "P2"):
        expected_p, _ = expected_boundary_heidi(fixt, probe_id, retained)
        p_text = probe_rows[probe_id][-1]
        if p_text == "NA":
            raise AssertionError(f"{path} {probe_id}: unexpected NA p_HET")
        assert_close(p_text, expected_p, f"{path} {probe_id} p_HET", rel_tol=1.0e-6, abs_tol=0.0)
        if blocks[probe_id] != expected_ld:
            raise AssertionError(
                f"{path} {probe_id}: ldrs/outld projection {blocks[probe_id]} != {expected_ld}"
            )
    if probe_rows["Pempty"][-1] != "NA":
        raise AssertionError(f"{path}: empty HEIDI candidate set should return NA")
    if blocks["Pempty"] != [(snp_id, "NA") for snp_id in fixt["order"]]:
        raise AssertionError(f"{path}: empty HEIDI candidate set emitted LD diagnostics")
    return probe_rows, blocks


def run_heidi_boundary_characterization(runner, fixt):
    # Expected sets are derived from the exact dose correlations, not captured
    # from either binary. Standard uses r2 < top. Plot admits r2 < top+1e-6,
    # then applies strict |r| > sqrt(top) pairwise pruning. In particular:
    # * exact top: plot keeps A; equality does not trigger pairwise pruning.
    # * top-0.5e-6: plot's first filter keeps A, but pairwise pruning removes
    #   T (the lower index in the tied-degree pair), leaving A,C.
    # * top-2e-6: both first filters reject A.
    # * above top: both retain all SNPs and pairwise pruning is a no-op.
    all_snps = ("T", "A", "C")
    without_a = ("T", "C")
    cases = [
        ("exact", 0.25, without_a, all_snps),
        ("below_within_slack", 0.25 - 0.5e-6, without_a, ("A", "C")),
        ("below_outside_slack", 0.25 - 2.0e-6, without_a, without_a),
        ("above_within_slack", 0.25 + 0.5e-6, all_snps, all_snps),
        ("above_outside_slack", 0.25 + 2.0e-6, all_snps, all_snps),
    ]
    normal_plot = None
    normal_top = None
    for label, ld_top, standard_set, plot_set in cases:
        standard_name = f"heidi_boundary_standard_{label}"
        standard_result = runner.run(
            standard_name,
            boundary_standard_args(fixt, ld_top),
            runner.fresh(standard_name),
            expected=0,
        )
        _, standard_rows = read_table(runner.scenario_dir / standard_name / "res.smr")
        standard_by_probe = {row["probeID"]: row for row in standard_rows}
        if set(standard_by_probe) != {"P1", "P2", "Pempty"}:
            raise AssertionError(f"{standard_name}: unexpected probes {sorted(standard_by_probe)}")
        for probe_id in ("P1", "P2"):
            expected_p, expected_nsnp = expected_boundary_heidi(fixt, probe_id, standard_set)
            row = standard_by_probe[probe_id]
            if int(row["nsnp_HEIDI"]) != expected_nsnp:
                raise AssertionError(
                    f"{standard_name} {probe_id}: nsnp {row['nsnp_HEIDI']} != {expected_nsnp}; "
                    f"independent retained set {standard_set}"
                )
            assert_close(
                row["p_HEIDI"], expected_p, f"{standard_name} {probe_id} p_HEIDI",
                rel_tol=1.0e-6, abs_tol=0.0,
            )
        empty_row = standard_by_probe["Pempty"]
        if empty_row["p_HEIDI"] != "NA" or empty_row["nsnp_HEIDI"] != "NA":
            raise AssertionError(f"{standard_name}: empty candidate set did not return NA/NA")

        plot_name = f"heidi_boundary_plot_{label}"
        runner.run(
            plot_name,
            boundary_plot_args(fixt, ld_top, extra=("--heidi-min-m", "2")),
            runner.fresh(plot_name),
            expected=0,
        )
        plot_path = runner.scenario_dir / plot_name / "plot" / "res.P1.txt"
        verify_boundary_plot(plot_path, fixt, plot_set)

        # At default spdlog info level neither path emits the standard-only
        # debug messages. The two spdlog::debug calls remain a source-level
        # standard/plot difference to preserve if the algorithms are shared.
        combined = standard_result.stdout + standard_result.stderr
        if "Removing SNPs with LD r-squared" in combined or "SNPs are removed and" in combined:
            raise AssertionError(f"{standard_name}: unexpected default-level debug output")
        if label == "above_within_slack":
            normal_top = ld_top
            normal_plot = plot_path.read_bytes()

    # No SNP is pruned in this all-three-SNP case. Thus plot's historical
    # sn_ids.size() < C.size() full-matrix rebuild is taken (3 < 9), whereas
    # standard's sn_ids.size() < C.rows() condition is false (3 == 3).
    # Comparing one and four OpenMP threads also pins deterministic filling
    # of _byz/_seyz/bxz_/sexz_/_zsxz and identical ldnperprb/ldrs/outld output.
    threaded_name = "heidi_boundary_plot_no_prune_four_threads"
    runner.run(
        threaded_name,
        boundary_plot_args(fixt, normal_top, extra=("--heidi-min-m", "2", "--thread-num", "4")),
        runner.fresh(threaded_name),
        expected=0,
    )
    threaded_plot = runner.scenario_dir / threaded_name / "plot" / "res.P1.txt"
    if threaded_plot.read_bytes() != normal_plot:
        raise AssertionError("no-prune plot output differs between one and four OpenMP threads")

    # plot_newheidi currently drops its heidioffFlag when calling
    # smr_heidi_plot (the argument is literal false). Characterize, rather
    # than repair, that existing behavior: --heidi-off is byte-identical to
    # the normal plot, including all LD diagnostics.
    off_name = "heidi_boundary_plot_heidi_off_current_behavior"
    runner.run(
        off_name,
        boundary_plot_args(fixt, normal_top, extra=("--heidi-min-m", "2", "--heidi-off")),
        runner.fresh(off_name),
        expected=0,
    )
    off_plot = runner.scenario_dir / off_name / "plot" / "res.P1.txt"
    if off_plot.read_bytes() != normal_plot:
        raise AssertionError("current plot --heidi-off behavior changed")

    # p_SMR skip happens before heidi_test_new_plot: no successful probe adds
    # an ldnperprb endpoint, ldrs/outld stay empty, and every LD cell is NA.
    skip_name = "heidi_boundary_plot_psmr_skip"
    runner.run(
        skip_name,
        boundary_plot_args(fixt, normal_top, extra=("--heidi-min-m", "2", "--psmr", "0")),
        runner.fresh(skip_name),
        expected=0,
        stdout_has=("INFO: the HEIDI test for probe P1 is skipped",),
    )
    skip_path = runner.scenario_dir / skip_name / "plot" / "res.P1.txt"
    probe_rows, blocks, block_order = parse_newheidi_heidi_output(skip_path)
    if block_order != ["P1", "P2", "Pempty"]:
        raise AssertionError(f"PSMR-skip block order changed: {block_order}")
    for probe_id in block_order:
        if probe_rows[probe_id][-1] != "NA":
            raise AssertionError(f"PSMR-skip {probe_id}: expected NA p_HET")
        if blocks[probe_id] != [(snp_id, "NA") for snp_id in fixt["order"]]:
            raise AssertionError(f"PSMR-skip {probe_id}: expected all-NA LD diagnostics")

    # With --phet 0.94, P1 (independent p=0.952542110544...) still emits
    # diagnostics and its eQTL block; P2 (p=0.562125437597...) and Pempty emit
    # neither. This pins the pdev >= threshpheidiest gate without changing
    # production behavior.
    phet_name = "heidi_boundary_plot_phet_diagnostic_gate"
    runner.run(
        phet_name,
        boundary_plot_args(fixt, normal_top, extra=("--heidi-min-m", "2", "--phet", "0.94")),
        runner.fresh(phet_name),
        expected=0,
    )
    phet_path = runner.scenario_dir / phet_name / "plot" / "res.P1.txt"
    _, phet_blocks, phet_order = parse_newheidi_heidi_output(phet_path)
    if phet_order != ["P1"]:
        raise AssertionError(f"phet diagnostic gate emitted unexpected blocks: {phet_order}")
    expected_ld = expected_boundary_ld_rows(fixt, all_snps)
    if phet_blocks["P1"] != expected_ld:
        raise AssertionError("phet diagnostic gate changed P1 ldrs/outld order")


def run_suite(runner, fixtures):
    fixt = fixtures["basic"]
    heidi = fixtures["heidi"]
    datasets = fixtures["datasets"]

    run_heidi_boundary_characterization(runner, fixtures["heidi_boundary"])

    # SMR.cpp duplicate --gwas-summary parsing (lines 296-299).
    cwd = runner.fresh("smr_duplicate_gwas_summary")
    gwas_copy = fixt["root"] / "gwas_copy.ma"
    shutil.copyfile(fixt["gwas"], gwas_copy)
    runner.run(
        "smr_duplicate_gwas_summary",
        [
            "--bfile", fixt["ref"],
            "--gwas-summary", fixt["gwas"],
            "--gwas-summary", gwas_copy,
            "--beqtl-summary", fixt["m_sparse"],
            "--smr",
            "--ld-lower-limit", "0",
            "--ld-upper-limit", "1",
            "--out", "res",
        ],
        cwd,
        expected=0,
        stdout_has=(f"--gwas-summary {gwas_copy}",),
    )
    if not (cwd / "res.smr").is_file() or (cwd / "res.smr").stat().st_size == 0:
        raise AssertionError("smr_duplicate_gwas_summary: missing res.smr")

    # SMR.cpp CLI diagnostics: invalid option, missing value, missing file.
    runner.run(
        "cli_invalid_option",
        ["--bfile", fixt["ref"], "--not-a-real-option"],
        runner.fresh("cli_invalid_option"),
        expected=1,
        stderr_has=("Invalid option",),
    )
    runner.run(
        "cli_missing_flag_value",
        ["--bfile", "--gwas-summary", fixt["gwas"]],
        runner.fresh("cli_missing_flag_value"),
        expected=1,
        stderr_has=("Please verify the flag --bfile!",),
    )
    runner.run(
        "cli_missing_input_file",
        [
            "--bfile", fixt["ref"],
            "--gwas-summary", fixt["root"] / "missing_gwas.ma",
            "--beqtl-summary", fixt["m_sparse"],
            "--smr",
            "--out", "res",
        ],
        runner.fresh("cli_missing_input_file"),
        expected=1,
        stderr_has=("Error: can not open the file",),
    )

    # plot_triple / plot_newheidi required-flag validation.
    missing_cases = [
        (
            "plot_triple_missing_probe",
            [
                "--bfile", fixt["ref"],
                "--gwas-summary", fixt["gwas"],
                "--beqtl-summary", fixt["m_sparse"],
                "--beqtl-summary", fixt["e_sparse"],
                "--plot", "--probe-wind", "200",
                "--gene-list", fixt["genes"], "--out", "res",
            ],
            "please input probe to plot by the flag --probe",
        ),
        (
            "plot_triple_missing_probe_wind",
            [
                "--bfile", fixt["ref"],
                "--gwas-summary", fixt["gwas"],
                "--beqtl-summary", fixt["m_sparse"],
                "--beqtl-summary", fixt["e_sparse"],
                "--plot", "--probe", "E1",
                "--gene-list", fixt["genes"], "--out", "res",
            ],
            "please input probe window by the flag --probe-wind",
        ),
        (
            "plot_triple_missing_bfile",
            [
                "--gwas-summary", fixt["gwas"],
                "--beqtl-summary", fixt["m_sparse"],
                "--beqtl-summary", fixt["e_sparse"],
                "--plot", "--probe", "E1", "--probe-wind", "200",
                "--gene-list", fixt["genes"], "--out", "res",
            ],
            "please input Plink file by the flag --bfile",
        ),
        (
            "plot_triple_missing_gwas",
            [
                "--bfile", fixt["ref"],
                "--beqtl-summary", fixt["m_sparse"],
                "--beqtl-summary", fixt["e_sparse"],
                "--plot", "--probe", "E1", "--probe-wind", "200",
                "--gene-list", fixt["genes"], "--out", "res",
            ],
            "please input GWAS summary data",
        ),
        (
            "plot_triple_missing_gene_list",
            [
                "--bfile", fixt["ref"],
                "--gwas-summary", fixt["gwas"],
                "--beqtl-summary", fixt["m_sparse"],
                "--beqtl-summary", fixt["e_sparse"],
                "--plot", "--probe", "E1", "--probe-wind", "200",
                "--out", "res",
            ],
            "please input gene annotation file by the flag --gene-list",
        ),
        (
            "plot_newheidi_missing_summary",
            [
                "--bfile", fixt["ref"],
                "--gwas-summary", fixt["gwas"],
                "--plot", "--probe", "M1", "--probe-wind", "200",
                "--gene-list", fixt["genes"], "--out", "res",
            ],
            "please input eQTL summary data",
        ),
        (
            "plot_newheidi_missing_bfile",
            [
                "--gwas-summary", fixt["gwas"],
                "--beqtl-summary", fixt["m_sparse"],
                "--plot", "--probe", "M1", "--probe-wind", "200",
                "--gene-list", fixt["genes"], "--out", "res",
            ],
            "please input Plink file by the flag --bfile",
        ),
        (
            "plot_newheidi_heidi_off_missing_bfile",
            [
                "--gwas-summary", fixt["gwas"],
                "--beqtl-summary", fixt["m_sparse"],
                "--plot", "--heidi-off", "--probe", "M1", "--probe-wind", "200",
                "--gene-list", fixt["genes"], "--out", "res",
            ],
            "please input Plink file by the flag --bfile",
        ),
        (
            "plot_newheidi_missing_gwas",
            [
                "--bfile", fixt["ref"],
                "--beqtl-summary", fixt["m_sparse"],
                "--plot", "--probe", "M1", "--probe-wind", "200",
                "--gene-list", fixt["genes"], "--out", "res",
            ],
            "please input GWAS summary data",
        ),
        (
            "plot_newheidi_missing_gene_list",
            [
                "--bfile", fixt["ref"],
                "--gwas-summary", fixt["gwas"],
                "--beqtl-summary", fixt["m_sparse"],
                "--plot", "--probe", "M1", "--probe-wind", "200",
                "--out", "res",
            ],
            "please input gene annotation file by the flag --gene-list",
        ),
    ]
    for name, args, diagnostic in missing_cases:
        runner.run(
            name,
            args,
            runner.fresh(name),
            expected=1,
            stderr_has=(diagnostic,),
        )

    # Sparse/dense plot_triple combinations and duplicate --eqtl-summary parsing
    # (SMR.cpp lines 309-311) via the all-eqtl-summary sparse/sparse positive.
    combos = [
        ("plot_triple_combo_sparse_sparse", "m_sparse", "e_sparse", "--eqtl-summary"),
        ("plot_triple_combo_dense_dense", "m_dense", "e_dense", "--beqtl-summary"),
        ("plot_triple_combo_sparse_dense", "m_sparse", "e_dense", "--beqtl-summary"),
        ("plot_triple_combo_dense_sparse", "m_dense", "e_sparse", "--beqtl-summary"),
    ]
    for name, first_key, second_key, summary_flag in combos:
        cwd = runner.fresh(name)
        args = triple_args(
            fixt,
            fixt[first_key],
            fixt[second_key],
            summary_flag=summary_flag,
        )
        runner.run(name, args, cwd, expected=0)
        verify_triple_positive(cwd / "plot" / "res.E1.txt", name)

    # Dense and sparse plot_newheidi.
    for name, prefix_key in (
        ("plot_newheidi_sparse", "m_sparse"),
        ("plot_newheidi_dense", "m_dense"),
    ):
        cwd = runner.fresh(name)
        runner.run(name, newheidi_args(fixt, fixt[prefix_key]), cwd, expected=0)
        verify_newheidi_positive(cwd / "plot" / "res.M1.txt", name)

    # --phet positive HEIDI-threshold filtering in plot_newheidi. With --phet 1
    # on m_sparse all p_HET values are < 1, so 0 probes survive and SMR exits
    # with "No data included" before writing plot output; 0.00092 sits strictly
    # between M2 (9.138854e-04) and M1 (9.382408e-04) p_HET and discriminates.
    phet_threshold = 0.00092
    phet_base_cwd = runner.fresh("plot_newheidi_phet_threshold_baseline")
    runner.run(
        "plot_newheidi_phet_threshold_baseline",
        newheidi_args(fixt, fixt["m_sparse"], probe="M1"),
        phet_base_cwd,
        expected=0,
    )
    phet_base_plot = phet_base_cwd / "plot" / "res.M1.txt"
    if not phet_base_plot.is_file():
        raise AssertionError("plot_newheidi_phet_threshold: missing baseline plot file")
    probe_rows, baseline_block_ids = parse_probe_rows_and_blocks(
        phet_base_plot.read_text(encoding="utf-8"), "newheidi", "probe", "eqtl"
    )
    for fields in probe_rows:
        if len(fields) != 9:
            raise AssertionError(
                f"plot_newheidi_phet_threshold: unexpected $probe row fields {fields!r}"
            )
    baseline_ids = {fields[0] for fields in probe_rows}
    if set(baseline_block_ids) != baseline_ids or not baseline_ids:
        raise AssertionError(
            f"plot_newheidi_phet_threshold: baseline $eQTL IDs {baseline_block_ids} "
            f"do not match $probe IDs {sorted(baseline_ids)}"
        )
    expected_ids = {
        fields[0]
        for fields in probe_rows
        if fields[8] != "NA" and float(fields[8]) >= phet_threshold
    }
    if not expected_ids or expected_ids == baseline_ids:
        raise AssertionError(
            f"plot_newheidi_phet_threshold: threshold {phet_threshold} is not "
            f"discriminating on baseline IDs {sorted(baseline_ids)} (p_HETs: "
            f"{[(fields[0], fields[8]) for fields in probe_rows]})"
        )

    name = "plot_newheidi_phet_threshold"
    cwd = runner.fresh(name)
    runner.run(
        name,
        newheidi_args(
            fixt,
            fixt["m_sparse"],
            probe="M1",
            extra=("--phet", str(phet_threshold)),
        ),
        cwd,
        expected=0,
        stdout_has=(
            f"{len(expected_ids)} eQTL probes are extracted by the estimated SMR test threshold",
            "and the estimated HEIDI test threshold 0.000920.",
        ),
    )
    filtered_plot = cwd / "plot" / "res.M1.txt"
    if not filtered_plot.is_file():
        raise AssertionError(f"{name}: missing filtered plot file {filtered_plot}")
    _, filtered_block_ids = parse_probe_rows_and_blocks(
        filtered_plot.read_text(encoding="utf-8"), "newheidi", "probe", "eqtl"
    )
    if set(filtered_block_ids) != expected_ids or len(filtered_block_ids) != len(expected_ids):
        raise AssertionError(
            f"{name}: filtered $eQTL block IDs {filtered_block_ids} != expected {sorted(expected_ids)}"
        )
    if set(filtered_block_ids) == baseline_ids:
        raise AssertionError(
            f"{name}: filtered $eQTL block IDs unexpectedly equal all baseline probes"
        )

    if runner.reference is not None:
        for name, args, artifact, verifier in (
            (
                "plot_triple_combo_sparse_sparse",
                triple_args(
                    fixt,
                    fixt["m_sparse"],
                    fixt["e_sparse"],
                    summary_flag="--eqtl-summary",
                ),
                "plot/res.E1.txt",
                verify_triple_positive,
            ),
            (
                "plot_newheidi_sparse",
                newheidi_args(fixt, fixt["m_sparse"]),
                "plot/res.M1.txt",
                verify_newheidi_positive,
            ),
        ):
            ref_cwd = runner.fresh(f"reference_{name}")
            ref_result = invoke(
                runner.reference,
                args,
                ref_cwd,
                log_path=runner.log_dir / f"reference_{name}.log",
            )
            if ref_result.returncode != 0:
                raise AssertionError(f"reference {name} failed: {ref_result.returncode}")
            ref_path = ref_cwd / artifact
            verifier(ref_path, f"reference_{name}")
            candidate_path = runner.scenario_dir / name / artifact
            if candidate_path.read_bytes() != ref_path.read_bytes():
                raise AssertionError(f"{name}: candidate/reference plot artifacts differ")

    # smr_heidi_plot skip branches: Pempty -> no cis SNPs, Pweak -> p_SMR gate,
    # Pstrong -> normal/skip path.
    cwd = runner.fresh("probe_skip_branches")
    runner.run(
        "probe_skip_branches",
        newheidi_args(fixt, datasets["ds_skip"], probe="Pstrong"),
        cwd,
        expected=0,
        stdout_has=("Results of 1 probes have been returned.",),
    )
    skip_text = (cwd / "plot" / "res.Pstrong.txt").read_text(encoding="utf-8")
    if not skip_text.startswith("$probe 1 Pstrong"):
        raise AssertionError("probe_skip_branches: only Pstrong should be plotted")

    cwd = runner.fresh("plot_newheidi_heidi_skip_threshold")
    runner.run(
        "plot_newheidi_heidi_skip_threshold",
        newheidi_args(fixt, datasets["ds_skip"], probe="Pstrong", extra=("--psmr", "0")),
        cwd,
        expected=0,
        stdout_has=(
            "INFO: the HEIDI test for probe Pstrong is skipped because HEIDI test is turned off",
        ),
    )
    skip_threshold_text = (cwd / "plot" / "res.Pstrong.txt").read_text(encoding="utf-8")
    if " NA\n" not in skip_threshold_text:
        raise AssertionError("plot_newheidi_heidi_skip_threshold: expected NA p_HET")

    # heidi_test_new_plot early return (line 147) and removed-SNP index loop (155-156).
    for name, min_m in (
        ("heidi_new_plot_early_return", 4),
        ("heidi_new_plot_remove_snp_loop", 3),
    ):
        cwd = runner.fresh(name)
        args = [
            "--bfile", heidi["ref"],
            "--gwas-summary", heidi["gwas"],
            "--beqtl-summary", heidi["ds"],
            "--plot", "--probe", "P1", "--probe-wind", "200",
            "--gene-list", heidi["genes"],
            "--ld-lower-limit", "0",
            "--ld-upper-limit", "0.05",
            "--heidi-min-m", str(min_m),
            "--out", "res",
        ]
        runner.run(name, args, cwd, expected=0)
        text = (cwd / "plot" / "res.P1.txt").read_text(encoding="utf-8")
        if "$probe 1 P1" not in text:
            raise AssertionError(f"{name}: missing probe section")
        if name.endswith("early_return") and not text.splitlines()[1].endswith(" NA"):
            raise AssertionError(f"{name}: expected NA p_HET from -9 return")
        if name.endswith("remove_snp_loop") and text.splitlines()[1].endswith(" NA"):
            raise AssertionError(f"{name}: expected computed p_HET after LD pruning loop")

    # plot_triple m2e/e2m branches: unique e2m probe, unique eQTL SNP,
    # m2e frequency abort.
    cwd = runner.fresh("plot_triple_unique_e2m_probe")
    runner.run(
        "plot_triple_unique_e2m_probe",
        triple_args(
            fixt,
            datasets["m_alt"],
            fixt["e_sparse"],
            extra=("--heidi-skip-thresh", "1e-3"),
        ),
        cwd,
        expected=0,
    )
    unique_text = (cwd / "plot" / "res.E1.txt").read_text(encoding="utf-8")
    mqtl_section = unique_text.split("$mQTL", 1)[1].split("$Gene", 1)[0]
    if "M1 4" not in mqtl_section or "M2 4" not in mqtl_section:
        raise AssertionError("plot_triple_unique_e2m_probe: e2m probes missing from $mQTL")
    mprobe_section = unique_text.split("$mprobe", 1)[1].split("$m2eprobe", 1)[0]
    if mprobe_section.count(" NA") != 2:
        raise AssertionError("plot_triple_unique_e2m_probe: expected skipped mSMR HEIDI rows")

    cwd = runner.fresh("plot_triple_unique_eqtl_snp")
    runner.run(
        "plot_triple_unique_eqtl_snp",
        triple_args(fixt, fixt["m_sparse"], datasets["e_extra"]),
        cwd,
        expected=0,
    )
    extra_text = (cwd / "plot" / "res.E1.txt").read_text(encoding="utf-8")
    snp_section = extra_text.split("$SNP", 1)[1].split("$GWAS", 1)[0]
    if "rsEXTRA 1 1020000 A G" not in snp_section:
        raise AssertionError("plot_triple_unique_eqtl_snp: unique eQTL SNP missing from $SNP")

    cwd = runner.fresh("plot_triple_m2e_freq_abort")
    runner.run(
        "plot_triple_m2e_freq_abort",
        triple_args(fixt, datasets["m_freq"], datasets["e_freq"]),
        cwd,
        expected=1,
        stdout_has=(
            "Performing SMR analysis of molecular traits",
            "ERROR: the analysis stopped because more than 5.00%",
        ),
    )

    # Empty-data exits across plot_triple, plot_newheidi and count_cis/trans.
    empty_cases = [
        (
            "plot_triple_empty_esmr",
            triple_args(fixt, fixt["m_sparse"], datasets["e_nocells"]),
            (),
        ),
        (
            "plot_triple_empty_msmr",
            triple_args(fixt, datasets["m_nocells"], fixt["e_sparse"]),
            (),
        ),
        (
            "plot_triple_empty_m2e_single_probe",
            triple_args(fixt, fixt["m_sparse"], datasets["e_partial"]),
            ("Performing SMR analysis of molecular traits",),
        ),
        (
            "plot_triple_m2e_empty_mdata_after_etrait",
            triple_args(fixt, datasets["m725"], datasets["e725"]),
            ("Performing SMR analysis of molecular traits",),
        ),
        (
            "plot_newheidi_empty_data",
            newheidi_args(fixt, datasets["e_nocells"], probe="E1"),
            (),
        ),
        (
            "descriptive_cis_empty_data",
            ["--beqtl-summary", datasets["empty_sparse"], "--descriptive-cis", "--out", "res"],
            (),
        ),
        (
            "descriptive_trans_empty_data",
            ["--beqtl-summary", datasets["empty_sparse"], "--descriptive-trans", "--out", "res"],
            (),
        ),
    ]
    for name, args, required_stdout in empty_cases:
        result = runner.run(
            name,
            args,
            runner.fresh(name),
            expected=1,
            stdout_has=("No data included", *required_stdout),
        )
        if "No data included" not in result.stdout:
            raise AssertionError(f"{name}: missing empty-data diagnostic")

    for name, flag in (
        ("descriptive_cis_missing_summary", "--descriptive-cis"),
        ("descriptive_trans_missing_summary", "--descriptive-trans"),
    ):
        runner.run(
            name,
            [flag, "--out", "res"],
            runner.fresh(name),
            expected=1,
            stderr_has=("Error: please input the eQTL summary information",),
        )

    # Buffered /dev/full output write failure branches.
    write_bases = prepare_write_baselines(runner, fixt, fixt["root"] / "write_baselines")
    run_write_failure_suite(runner, fixt, write_bases)

    # Directory-blocked/missing-parent plot output open failures.
    run_open_failure_suite(runner, fixt)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--smr", required=True, type=Path)
    parser.add_argument("--work-dir", required=True, type=Path)
    parser.add_argument(
        "--reference",
        type=Path,
        default=os.environ.get("SMR_REFERENCE_BINARY") or None,
    )
    args = parser.parse_args()

    binary = Path(args.smr).resolve()
    if not binary.is_file():
        raise SystemExit(f"SMR binary not found: {binary}")
    reference = Path(args.reference).resolve() if args.reference is not None else None
    if reference is not None and not reference.is_file():
        raise SystemExit(f"reference binary not found: {reference}")

    work_dir = Path(args.work_dir).resolve()
    if work_dir.exists():
        shutil.rmtree(work_dir)
    work_dir.mkdir(parents=True)

    fixture_root = work_dir / "fixtures"
    basic = build_basic_fixture(fixture_root / "basic")
    heidi = build_heidi_ld_fixture(fixture_root / "heidi_ld")
    heidi_boundary = build_heidi_boundary_fixture(fixture_root / "heidi_boundary")
    datasets = build_edge_datasets(basic)
    fixtures = {
        "basic": basic,
        "heidi": heidi,
        "heidi_boundary": heidi_boundary,
        "datasets": datasets,
    }

    runner = Runner(binary, work_dir, reference)
    run_suite(runner, fixtures)

    print(
        f"Plot edge regression passed: {runner.positive_count} positive and "
        f"{runner.negative_count} negative scenarios "
        f"({runner.positive_count + runner.negative_count} total)."
    )


if __name__ == "__main__":
    main()
