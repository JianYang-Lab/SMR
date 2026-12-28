#!/usr/bin/env python3
"""Regression tests for SMR data-management CLI entry points.

Covers --recode, --add-n/--show-n, --update-freq, --update-epi/--update-esi,
--descriptive-cis/--peqtl-cis, --descriptive-trans, --make-besd from a BESD
prefix (sparse_besd), --extract-snp-p/--exclude-snp-p, --extract-cis,
--rm-technical/--p-technical, and --beqtl-qc/--z-thresh.

Only Python stdlib and existing tests helpers are used. All in-place commands
operate on private BESD copies inside per-scenario directories; shared fixtures
under <work-dir>/input are verified byte-for-byte unchanged at the end.

Notes on current on-disk contracts asserted here:
* --update-epi / --update-esi write backups to <prefix>.bak.epi / <prefix>.bak.esi
  (via write_epi/write_esi), not a bare <prefix>.bak file. Direct backup restoration
  is supported: update input is buffered before either output path is rewritten.
* --update-freq writes <freqfile>.unmatched.snp.list next to the frequency file,
  so frequency files are also placed inside each private scenario directory.
"""

import argparse
import json
import math
import os
from pathlib import Path
import shutil
import struct
import sys
from statistics import NormalDist

from run_regression import (
    DENSE_FILE_TYPE_3,
    SPARSE_FILE_TYPE_3,
    assert_close,
    normal_p,
    read_besd,
    read_esi,
    read_table,
    run_command,
)


RAW_HEADER = ["ProbeID", "SNP", "Chr", "A1", "A2", "b", "SE", "p"]
CIS_SUMMARY_HEADER = [
    "Probe",
    "Probe_Chr",
    "Probe_bp",
    "Gene",
    "Orientation",
    "cis_Chr",
    "cis_left",
    "cis_right",
    "TopSNP",
    "SNP_Chr",
    "BP",
    "A1",
    "A2",
    "Freq",
    "b",
    "se",
    "p",
]
TRANS_SUMMARY_HEADER = [
    "Probe",
    "Probe_Chr",
    "Probe_bp",
    "Gene",
    "Orientation",
    "Trans_Chr",
    "Trans_left",
    "Trans_right",
    "TopSNP",
    "Chr",
    "BP",
    "A1",
    "A2",
    "Freq",
    "b",
    "se",
    "p",
]
TECH_HEADER = [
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
QC_OUTLIER_HEADER = [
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
    "se",
    "est_n",
]
QC_SUMMARY_HEADER = ["ProbeID", "maxn", "minn", "avgn", "mediann", "sdn", "ttlnum", "rmnum"]
SUMMARY_FIXED_LINES = [
    "",
    "cis region is indicated by [Chr, Start bp, End bp, nsnp];",
    "trans region is indicated by <Chr, Start bp, End bp, nsnp>;",
    "the number of other SNPs selected is indicated by (NumSNPs beyond cis and trans).",
    "",
    "{ProbeID, ProbeChr, ProbeBP}\t[Chr,cis_startBP,cis_endBP,NumSNPs]\t<Chr,trans_startBP,trans_endBP,NumSNPs>\t(NumSNPs)",
]

DEFAULT_CIS_KB = 2000
DEFAULT_TRANS_KB = 1000
DEFAULT_TRANS_P = 5.0e-8
DEFAULT_OTHER_P = 1.0e-5
DEFAULT_PTECH = 5.0e-8

NORM = NormalDist()


def f32(value):
    return struct.unpack("=f", struct.pack("=f", float(value)))[0]


def run_in_dir(binary, arguments, log_path, cwd, expected_returncode=0):
    """Run SMR with cwd set to a private directory, reusing run_command."""
    log_path = Path(log_path).resolve()
    previous = Path.cwd()
    try:
        os.chdir(cwd)
        return run_command(
            [Path(binary).resolve(), *arguments],
            log_path,
            expected_returncode=expected_returncode,
        )
    finally:
        os.chdir(previous)


def fresh_dir(path):
    path = Path(path)
    if path.exists():
        shutil.rmtree(path)
    path.mkdir(parents=True)
    return path


def write_lines(path, lines):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("".join(line + "\n" for line in lines), encoding="utf-8")


def esi_line(snp):
    freq = "-9" if snp["freq"] == -9 else format(snp["freq"], ".10g")
    return "\t".join(
        str(snp[key]) for key in ("chr", "id", "gd", "bp", "a1", "a2")
    ) + "\t" + freq


def epi_line(probe):
    return "\t".join(str(probe[key]) for key in ("chr", "id", "gd", "bp", "gene", "orien"))


def besd_header(prefix):
    data = Path(prefix).with_suffix(".besd").read_bytes()
    if len(data) < 64:
        raise AssertionError(f"Truncated BESD header: {prefix}")
    return struct.unpack_from("=16i", data)


def write_dense_besd(prefix, snps, probes, cells, sample_size=-9):
    """Write a Type-5 dense BESD triplet from explicit (probe, snp) cells."""
    prefix = Path(prefix)
    prefix.parent.mkdir(parents=True, exist_ok=True)
    write_lines(prefix.with_suffix(".esi"), [esi_line(snp) for snp in snps])
    write_lines(prefix.with_suffix(".epi"), [epi_line(probe) for probe in probes])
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
    prefix.with_suffix(".besd").write_bytes(buffer)


def write_sparse_besd(prefix, snps, probes, cells, sample_size=-9):
    """Write a Type-3 sparse BESD triplet with the on-disk per-probe beta/SE blocks."""
    prefix = Path(prefix)
    prefix.parent.mkdir(parents=True, exist_ok=True)
    write_lines(prefix.with_suffix(".esi"), [esi_line(snp) for snp in snps])
    write_lines(prefix.with_suffix(".epi"), [epi_line(probe) for probe in probes])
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
    prefix.with_suffix(".besd").write_bytes(buffer)


def copy_besd_triplet(source_prefix, destination_prefix):
    destination_prefix = Path(destination_prefix)
    destination_prefix.parent.mkdir(parents=True, exist_ok=True)
    for suffix in (".besd", ".esi", ".epi"):
        shutil.copy2(str(source_prefix) + suffix, str(destination_prefix) + suffix)


def snapshot_tree(root):
    root = Path(root)
    return {
        path.relative_to(root).as_posix(): path.read_bytes()
        for path in sorted(root.rglob("*"))
        if path.is_file()
    }


def z_for_p(p_value, sign=1.0):
    return sign * abs(NORM.inv_cdf(p_value / 2.0))


def build_input_fixtures(input_dir):
    """Create deterministic dense and sparse fixtures with known statistics."""
    input_dir = Path(input_dir)
    input_dir.mkdir(parents=True, exist_ok=True)

    positions = []
    positions += [(1, 950_000 + 4_000 * i) for i in range(25)]
    positions += [(1, 1_000_000), (1, 900_000), (1, 1_100_000), (1, 899_999), (1, 1_100_001)]
    positions += [(1, 1_160_000 + 4_000 * i) for i in range(25)]
    positions += [(1, 4_950_000 + 5_000 * i) for i in range(20)]
    positions += [(3, 1_960_000 + 4_000 * i) for i in range(15)]
    positions += [(2, 12_000_000), (2, 12_012_000), (2, 12_025_000), (2, 12_040_000)]
    positions += [(2, 12_500_000), (2, 12_510_000)]
    positions += [(2, 13_000_000), (2, 13_300_000), (2, 13_600_000)]
    positions += [(4, 20_000_000 + 500_000 * i) for i in range(4)]
    if len(positions) != len(set(positions)):
        raise AssertionError("Fixture SNP positions must be unique")

    positions.sort()
    allele_pairs = [("A", "G"), ("C", "T"), ("G", "A"), ("T", "C")]
    main_snps = []
    for index, (chrom, bp) in enumerate(positions):
        a1, a2 = allele_pairs[index % len(allele_pairs)]
        main_snps.append(
            {
                "chr": chrom,
                "id": f"rs{chrom}_{bp}",
                "gd": 0,
                "bp": bp,
                "a1": a1,
                "a2": a2,
                "freq": round(0.15 + 0.015 * (index % 20), 4),
            }
        )

    main_probes = [
        {"chr": 1, "id": "P_A", "gd": 0, "bp": 1_000_000, "gene": "GENE_A", "orien": "+"},
        {"chr": 1, "id": "P_B", "gd": 0, "bp": 1_200_000, "gene": "GENE_B", "orien": "-"},
        {"chr": 1, "id": "P_C", "gd": 0, "bp": 5_000_000, "gene": "GENE_C", "orien": "+"},
        {"chr": 3, "id": "P_D", "gd": 0, "bp": 2_000_000, "gene": "GENE_D", "orien": "-"},
    ]

    # Explicit p-value overrides keyed by (probe index, chrom, bp), independent of SNP order.
    p_overrides = {}

    def set_p(pi, chrom, bp, p_value, sign=1.0):
        p_overrides[pi, chrom, bp] = (p_value, sign)

    # Cis minima: P_A ~ 1e-30, P_B ~ 1e-10, P_C = 1e-3, P_D = 0.02.
    set_p(0, 1, 1_000_000, 1e-30)
    set_p(1, 1, 1_200_000, 1e-10)
    set_p(2, 1, 4_995_000, 1e-3)
    set_p(3, 3, 2_000_000, 0.02)

    # Multi-SNP trans clusters and isolated rest/trans candidates on chr 2.
    set_p(0, 2, 12_000_000, 1e-12)
    set_p(0, 2, 12_012_000, 1e-9, -1.0)
    set_p(0, 2, 12_025_000, 0.25)
    set_p(1, 2, 12_012_000, 2e-6)
    set_p(2, 2, 12_500_000, 1e-15)
    set_p(3, 2, 12_510_000, 3e-6, -1.0)
    set_p(0, 2, 13_000_000, 2e-5)
    set_p(2, 2, 13_000_000, 3e-5, -1.0)
    set_p(1, 2, 13_300_000, 5e-7)
    set_p(3, 2, 13_600_000, 2e-8)

    # One non-cis p=0.004 candidate per probe keeps band-filter scenarios non-degenerate.
    for pi in range(4):
        set_p(pi, 4, 20_000_000 + 500_000 * pi, 0.004, -1.0 if pi % 2 else 1.0)

    # Verify exact cis window boundary choices for P_A under --cis-wind 100 (kb).
    set_p(0, 1, 900_000, 0.04, -1.0)  # exactly cis_left (inclusive)
    set_p(0, 1, 1_100_000, 0.06)  # exactly cis_right (inclusive)
    set_p(0, 1, 899_999, 0.0007)  # 1 bp outside cis_left: non-cis, may pass rest/other filters
    set_p(0, 1, 1_100_001, 0.0008, -1.0)  # 1 bp outside cis_right

    snp_lookup = {(snp["chr"], snp["bp"]): si for si, snp in enumerate(main_snps)}
    cis_min_keys = {
        (0, snp_lookup[1, 1_000_000]),
        (1, snp_lookup[1, 1_200_000]),
        (2, snp_lookup[1, 4_995_000]),
        (3, snp_lookup[3, 2_000_000]),
    }
    override_pairs = {
        (pi, snp_lookup[chrom, bp]) for (pi, chrom, bp) in p_overrides
    }

    # Deterministic missing cells (se = -9) that never remove designated p-value anchors.
    missing = set()
    for pi in range(4):
        for si in range(len(main_snps)):
            if (pi, si) not in override_pairs and (pi, si) not in cis_min_keys:
                if (pi * 5 + si) % 17 == 3:
                    missing.add((pi, si))

    cis_background = [0.08, 0.2, 0.5, 0.7, 0.03]
    noncis_background = [0.8, 0.5, 0.3, 0.12, 0.07]

    main_cells = {}
    for pi, probe in enumerate(main_probes):
        for si, snp in enumerate(main_snps):
            if (pi, si) in missing:
                continue
            is_cis = snp["chr"] == probe["chr"] and abs(snp["bp"] - probe["bp"]) <= 100_000
            key = (pi, snp["chr"], snp["bp"])
            if key in p_overrides:
                p_target, sign = p_overrides[key]
            else:
                p_target = (cis_background if is_cis else noncis_background)[
                    (si + 2 * pi) % (5)
                ]
                sign = -1.0 if (si + pi) % 2 else 1.0
            z = z_for_p(p_target, sign)
            se = f32(0.05 + 0.004 * ((si + 3 * pi) % 11))
            main_cells[pi, si] = (f32(z * se), se)

    dense_prefix = input_dir / "main_dense"
    sparse_prefix = input_dir / "main_sparse"
    write_dense_besd(dense_prefix, main_snps, main_probes, main_cells, sample_size=-9)
    write_sparse_besd(sparse_prefix, main_snps, main_probes, main_cells, sample_size=-9)

    # QC fixture: controlled estimated sample sizes per probe with known outliers.
    qc_snps = []
    qc_probes = [
        {"chr": 1, "id": "QP1", "gd": 0, "bp": 1_040_000, "gene": "QG1", "orien": "+"},
        {"chr": 1, "id": "QP2", "gd": 0, "bp": 3_040_000, "gene": "QG2", "orien": "-"},
    ]
    for group in range(2):
        base_bp = 1_000_000 if group == 0 else 3_000_000
        for k in range(41):
            freq = -9.0 if (group == 0 and k == 40) else 0.25
            qc_snps.append(
                {
                    "chr": 1,
                    "id": f"q{group}_{k}",
                    "gd": 0,
                    "bp": base_bp + k * 2_000,
                    "a1": "A",
                    "a2": "G",
                    "freq": freq,
                }
            )
    qc_snps.sort(key=lambda s: (s["chr"], s["bp"]))
    qc_si = {(snp["chr"], snp["bp"]): si for si, snp in enumerate(qc_snps)}

    def cell_for_estn(freq, target_estn, z_mag):
        denom = 2.0 * freq * (1.0 - freq) * (target_estn + z_mag * z_mag)
        se = f32(math.sqrt(1.0 / denom))
        beta = f32(z_mag * se)
        return beta, se

    def design_targets(n_normal):
        # Stride 17 is coprime to both n_normal values (38 and 39), so this permutes
        # n_normal distinct targets spaced by 0.05 (~816 binary32 ULPs apart in estn).
        # The previous modulo-17 formula squeezed 38-39 targets onto 17 levels 0.04
        # apart, producing exact estn ties right at method 0's fixed rank cut, which the
        # former qsort ordered differently across C libraries. qc() now keeps the input
        # order of ties (std::stable_sort, pinned by qc_method0_tied_estn); these targets
        # stay distinct so the method 1 margins searched for below do not rely on ties.
        base = [1000.0 + ((k * 17) % n_normal - (n_normal - 1) / 2.0) * 0.05 for k in range(n_normal)]
        for low_drop in range(8, 40):
            for high_gain in range(15, 60):
                targets = base + [1000.0 - low_drop, 1000.0 + high_gain]
                items = []
                for k, target in enumerate(targets):
                    beta, se = cell_for_estn(0.25, target, 1.0 + 0.03 * (k % 5))
                    items.append({"estn": est_sample_size_model(0.25, beta, se)})
                _, stats, _ = model_qc(items, 1, 4)
                ordered_estns = sorted(item["estn"] for item in items)
                z_low = (ordered_estns[0] - stats["avgn"]) / stats["sdn"]
                z_high = (ordered_estns[-1] - stats["avgn"]) / stats["sdn"]
                # Keep z_low well past method 1's hardcoded |z| > 3 lower cutoff and
                # z_high well past 4 for --z-thresh 4 yet far below 50 for --z-thresh 50.
                if (
                    -10.0 < z_low < -3.5
                    and 4.5 < z_high < 30.0
                    and stats["rmnum"] == 2
                    and model_qc(items, 1, 50)[1]["rmnum"] == 1
                    and model_qc(items, 0, 3)[1]["rmnum"] == 2
                ):
                    return targets
        raise AssertionError("Could not construct stable QC fixture distribution")

    qc_cells = {}
    for pi, group in enumerate((0, 1)):
        n_normal = 38 if group == 0 else 39
        targets = design_targets(n_normal)
        base_bp = 1_000_000 if group == 0 else 3_000_000
        for k in range(41):
            si = qc_si[1, base_bp + k * 2_000]
            target = targets[k] if k < len(targets) else 1000.0
            beta, se = cell_for_estn(0.25, target, 1.0 + 0.03 * (k % 5))
            qc_cells[pi, si] = (beta, se)

    qc_dense = input_dir / "qc_dense"
    qc_sparse = input_dir / "qc_sparse"
    write_dense_besd(qc_dense, qc_snps, qc_probes, qc_cells, sample_size=500)
    write_sparse_besd(qc_sparse, qc_snps, qc_probes, qc_cells, sample_size=500)

    # qc_method0_tied_estn: the three lowest-estn SNPs of each probe share one (beta, se)
    # cell, so their estimates are bit-identical in C++ and in the model. Method 0 then cuts
    # exactly the first two of them in (chr, bp) order only while qc() keeps the input order
    # of tied SNPs; an unstable sort drops a different pair per C library.
    tied_low_cell = cell_for_estn(0.25, 980.0, 1.0)
    qc_tied_cells = {}
    for pi, group in enumerate((0, 1)):
        base_bp = 1_000_000 if group == 0 else 3_000_000
        for k in range(41):
            si = qc_si[1, base_bp + k * 2_000]
            if k < 3:
                qc_tied_cells[pi, si] = tied_low_cell
            else:
                qc_tied_cells[pi, si] = cell_for_estn(0.25, 1000.0, 1.0 + 0.03 * (k % 5))
    qc_tied_dense = input_dir / "qc_tied_dense"
    write_dense_besd(qc_tied_dense, qc_snps, qc_probes, qc_tied_cells, sample_size=500)

    for prefix in (dense_prefix, sparse_prefix, qc_dense, qc_sparse, qc_tied_dense):
        check_written_besd(prefix)

    return {
        "main_snps": main_snps,
        "main_probes": main_probes,
        "main_dense": dense_prefix,
        "main_sparse": sparse_prefix,
        "qc_snps": qc_snps,
        "qc_probes": qc_probes,
        "qc_dense": qc_dense,
        "qc_sparse": qc_sparse,
        "qc_tied_dense": qc_tied_dense,
    }


def check_written_besd(prefix):
    besd = read_besd(prefix)
    esi_rows = read_table(Path(str(prefix) + ".esi"), header=False)[1]
    epi_rows = read_table(Path(str(prefix) + ".epi"), header=False)[1]
    header = besd_header(prefix)
    if header[2] != len(esi_rows) or header[3] != len(epi_rows):
        raise AssertionError(f"Fixture BESD header dimensions disagree: {prefix}")
    if besd["snp_count"] != len(esi_rows) or besd["probe_count"] != len(epi_rows):
        raise AssertionError(f"Fixture read_besd dimensions disagree: {prefix}")


def est_sample_size_model(freq, beta, se):
    # Mirror C++ est_sample_size: the product chains round to binary32 at each float
    # multiply, whereas the 1.0 literal makes the subtraction and division double
    # precision before the result is converted back to float.
    scale = f32(f32(2.0 * freq) * f32(1.0 - freq))
    beta_term = f32(f32(scale * beta) * beta)
    se_term = f32(f32(scale * se) * se)
    return f32((1.0 - beta_term) / se_term)


def model_qc(items, qc_mtd, z_thresh):
    """Independent Python model of qc() returning survivors, summary stats, outlier items."""
    ordered = sorted(items, key=lambda item: item["estn"])
    n = len(ordered)
    estns = [item["estn"] for item in ordered]
    minn, maxn = estns[0], estns[-1]
    mediann = estns[n // 2]
    avgn = f32(sum(estns) / n)
    sdn = f32(math.sqrt(sum((e - avgn) * (e - avgn) for e in estns) / (n - 1)))
    lowidx = -1
    upidx = n
    if qc_mtd == 0:
        cutnum = math.ceil(0.0005 * n)
        lowidx = cutnum
        upidx = n - cutnum + 1
    elif qc_mtd == 1:
        for i in range(n):
            if abs((estns[i] - avgn) / sdn) > 3.0:
                lowidx = i
            else:
                break
        for i in range(n - 1, -1, -1):
            if abs((estns[i] - avgn) / sdn) > z_thresh:
                upidx = i
            else:
                break

    outlier_items = []
    rm_low = 0
    if lowidx > -1:
        outlier_items.extend(ordered[i] for i in range(lowidx + 1))
        rm_low = lowidx + 1
    rm_high = 0
    if upidx < n:
        outlier_items.extend(ordered[i] for i in range(n - 1, upidx - 1, -1))
        rm_high = n - upidx

    # Survivors are indices [lowidx+1 .. upidx-1] of the estn-sorted list.
    survivors = ordered[lowidx + 1 : upidx] if upidx > lowidx + 1 else []
    summary = {
        "maxn": maxn,
        "minn": minn,
        "avgn": avgn,
        "mediann": mediann,
        "sdn": sdn,
        "ttlnum": n,
        "rmnum": rm_low + rm_high,
    }
    return survivors, summary, outlier_items


def item_p(item):
    return normal_p(item["beta"] / item["se"])


def select_sparse_model(candidates, probe, cis_kb, trans_kb, trans_thres, rest_thres, extract_cis, tech_hit):
    """Independent model of slct_sparse_per_prb; candidates pre-sorted by (chr, bp)."""
    probbp = probe["bp"]
    probchr = probe["chr"]
    cis_itvl = cis_kb * 1000
    trans_itvl = trans_kb * 1000
    cis_u = probbp + cis_itvl
    cis_l = max(0, probbp - cis_itvl)

    slct = []
    cis_idx = []
    other_idx = {}
    rsa = set()
    tran_chr = []
    lower_bp = []
    upper_bp = []
    nsnp = []

    l = 0
    n_items = len(candidates)
    while l < n_items:
        current = candidates[l]
        pxz = item_p(current)
        is_cis = current["chr"] == probchr and cis_l <= current["bp"] <= cis_u
        if is_cis:
            if not tech_hit:
                key = current["id"]
                if key not in rsa:
                    rsa.add(key)
                    slct.append(l)
                    cis_idx.append(l)
        elif not extract_cis and pxz <= trans_thres:
            trans_num = 0
            cur_chr = current["chr"]
            key = current["id"]
            if key not in rsa:
                rsa.add(key)
                slct.append(l)
                trans_num += 1

            trans_bp = current["bp"]
            trans_lower = max(0, trans_bp - trans_itvl)
            trans_upper = trans_bp + trans_itvl
            merged = False

            startptr = l - 1
            while (
                startptr >= 0
                and cur_chr == candidates[startptr]["chr"]
                and trans_bp - candidates[startptr]["bp"] <= trans_itvl
            ):
                trans_lower = candidates[startptr]["bp"]
                if upper_bp and trans_lower <= upper_bp[-1] and tran_chr[-1] == candidates[startptr]["chr"]:
                    merged = True
                    trans_num += nsnp[-1]
                    break
                if (
                    candidates[startptr]["chr"] == probchr
                    and cis_l <= trans_lower <= cis_u
                ):
                    break
                skey = candidates[startptr]["id"]
                if skey in other_idx:
                    del other_idx[skey]
                    trans_num += 1
                elif skey not in rsa:
                    rsa.add(skey)
                    slct.append(startptr)
                    trans_num += 1
                startptr -= 1

            startptr = l + 1
            while (
                startptr < n_items
                and cur_chr == candidates[startptr]["chr"]
                and candidates[startptr]["bp"] - trans_bp <= trans_itvl
            ):
                trans_upper = candidates[startptr]["bp"]
                if (
                    candidates[startptr]["chr"] == probchr
                    and cis_l <= candidates[startptr]["bp"] <= cis_u
                ):
                    break
                skey = candidates[startptr]["id"]
                if skey not in rsa:
                    rsa.add(skey)
                    slct.append(startptr)
                    trans_num += 1
                    if item_p(candidates[startptr]) < trans_thres:
                        trans_bp = candidates[startptr]["bp"]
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
        elif not extract_cis and pxz < rest_thres:
            key = current["id"]
            if key not in rsa:
                rsa.add(key)
                slct.append(l)
                other_idx[key] = l
        l += 1

    if cis_idx:
        cis_text = f"[{probchr},{candidates[cis_idx[0]]['bp']},{candidates[cis_idx[-1]]['bp']},{len(cis_idx)}]"
    else:
        cis_text = "[]"
    trans_text = "".join(
        f"<{tran_chr[h]},{lower_bp[h]},{upper_bp[h]},{nsnp[h]}>\t" for h in range(len(nsnp))
    )
    if not nsnp:
        trans_text = "<>\t"
    other_text = f"({len(other_idx)})" if other_idx else "()"
    summary_line = f"{{{probe['id']},{probchr},{probbp}}}\t{cis_text}\t{trans_text}{other_text}"

    selected_keys = {candidates[index]["id"] for index in slct}
    return selected_keys, summary_line


def sparse_selection_options(**overrides):
    options = {
        "cis_kb": DEFAULT_CIS_KB,
        "trans_kb": DEFAULT_TRANS_KB,
        "trans_p": DEFAULT_TRANS_P,
        "other_p": DEFAULT_OTHER_P,
        "extract_cis": False,
        "pinsnp": None,
        "pexsnp": None,
        "hybrid": None,
        "hybrid_file": None,
        "ptech": DEFAULT_PTECH,
        "qc": None,
        "addn": -9,
    }
    options.update(overrides)
    return options


def expected_sparse_result(input_prefix, options):
    """Compute exact expected BESD cells, .epi/.esi rows, and summary/technical/QC files."""
    besd = read_besd(input_prefix)
    esi = read_esi(Path(str(input_prefix) + ".esi"))
    epi_raw = read_table(Path(str(input_prefix) + ".epi"), header=False)[1]
    probes = [
        {"chr": int(r[0]), "id": r[1], "gd": int(r[2]), "bp": int(r[3]), "gene": r[4], "orien": r[5]}
        for r in epi_raw
    ]
    cells_by_name = {}
    for (pi, si), (beta, se) in besd["cells"].items():
        cells_by_name[probes[pi]["id"], esi[si]["id"]] = (beta, se)

    header_ss = options["addn"] if options["addn"] != -9 else besd_header(input_prefix)[1]
    expected_cells = {}
    summary_lines = list(SUMMARY_FIXED_LINES)
    summary_lines[0:0] = [
        f"cis-window:\t{options['cis_kb']}Kb",
        f"trans-window:\t{options['trans_kb']}Kb",
        f"p-value threshold of trans:\t{options['trans_p']:.6e}",
        f"p-value threshold of others:\t{options['other_p']:.6e}",
    ]
    expected_tech_rows = []
    expected_qc_summary = []
    expected_qc_outliers = []

    for pi, probe in enumerate(probes):
        hybrid_range = options["hybrid"].get(probe["id"]) if options["hybrid"] is not None else None
        raw_items = []
        for si, snp in enumerate(esi):
            pair = cells_by_name.get((probe["id"], snp["id"]))
            if pair is None:
                continue
            beta, se = pair
            if abs(se + 9.0) <= 1e-6:
                continue
            pval = normal_p(beta / se)
            if options["pinsnp"] is not None and pval > options["pinsnp"]:
                continue
            if options["pexsnp"] is not None and pval < options["pexsnp"]:
                continue
            raw_items.append(
                {
                    "pi": pi,
                    "si": si,
                    "id": snp["id"],
                    "chr": snp["chr"],
                    "bp": snp["bp"],
                    "a1": snp["a1"],
                    "a2": snp["a2"],
                    "freq": snp["freq"],
                    "beta": beta,
                    "se": se,
                    "p": pval,
                }
            )
        raw_items.sort(key=lambda item: (item["chr"], item["bp"]))

        tech_hit = False
        if hybrid_range is not None:
            start, end = hybrid_range
            for item in raw_items:
                if item["chr"] == probe["chr"] and start <= item["bp"] <= end and item["p"] <= options["ptech"]:
                    tech_hit = True
                    break

        items = list(raw_items)
        if options["qc"] is not None:
            qc_mtd, z_thresh = options["qc"][:2]
            eligible = []
            for item in items:
                freq = item["freq"]
                if abs(freq + 9.0) < 1e-6 or freq < 1e-8:
                    continue
                item = dict(item)
                item["estn"] = est_sample_size_model(freq, item["beta"], item["se"])
                if item["estn"] < 0:
                    raise AssertionError(f"Fixture produced negative estn for {item['id']}")
                eligible.append(item)
            survivors, stats, outliers = model_qc(eligible, qc_mtd, z_thresh)
            items = survivors
            expected_qc_summary.append((probe["id"], stats))
            for outlier in outliers:
                expected_qc_outliers.append((probe, outlier))

        # slct_sparse_per_prb operates on candidates sorted by (chr, bp).
        items.sort(key=lambda item: (item["chr"], item["bp"]))
        selected_ids, summary_line = select_sparse_model(
            items,
            probe,
            options["cis_kb"],
            options["trans_kb"],
            options["trans_p"],
            options["other_p"],
            options["extract_cis"],
            tech_hit,
        )
        summary_lines.append(summary_line)
        for item in items:
            if item["id"] in selected_ids:
                expected_cells[probe["id"], item["id"]] = (item["beta"], item["se"])
            elif tech_hit and item["chr"] == probe["chr"] and max(0, probe["bp"] - options["cis_kb"] * 1000) <= item["bp"] <= probe["bp"] + options["cis_kb"] * 1000:
                expected_tech_rows.append((probe, item))

    esi_raw = read_table(Path(str(input_prefix) + ".esi"), header=False)[1]
    return {
        "cells": expected_cells,
        "esi_raw": esi_raw,
        "epi_raw": epi_raw,
        "summary_lines": summary_lines,
        "tech_rows": expected_tech_rows,
        "qc_summary": expected_qc_summary,
        "qc_outliers": expected_qc_outliers,
        "sample_size": header_ss,
        "n_snps": len(esi),
        "n_probes": len(probes),
    }


def check_sparse_besd(prefix, expected, label):
    """Strong schema, header, dimension, and cell-value oracle for sparse_besd outputs."""
    prefix = Path(prefix)
    header = besd_header(prefix)
    if header[0] != SPARSE_FILE_TYPE_3:
        raise AssertionError(f"{label}: expected sparse BESD type 3, got {header[0]}")
    if header[1] != expected["sample_size"]:
        raise AssertionError(f"{label}: sample size {header[1]} != {expected['sample_size']}")
    if list(header[4:]) != [-9] * 12:
        raise AssertionError(f"{label}: unexpected reserved header words {header[4:]}")
    if header[2] != expected["n_snps"] or header[3] != expected["n_probes"]:
        raise AssertionError(f"{label}: BESD header dimensions {header[2:4]} mismatch")

    esi_raw = read_table(prefix.with_suffix(".esi"), header=False)[1]
    epi_raw = read_table(prefix.with_suffix(".epi"), header=False)[1]
    if len(esi_raw) != expected["n_snps"] or any(len(r) != 7 for r in esi_raw):
        raise AssertionError(f"{label}: malformed ESI rows")
    if len(epi_raw) != expected["n_probes"] or any(len(r) != 6 for r in epi_raw):
        raise AssertionError(f"{label}: malformed EPI rows")
    for got, want in zip(esi_raw, expected["esi_raw"]):
        if got[:6] != want[:6]:
            raise AssertionError(f"{label}: ESI metadata mismatch {got} != {want}")
        assert_close(got[6], float(want[6]), f"{label} ESI freq {got[1]}", rel_tol=2e-5, abs_tol=1e-7)
    for got, want in zip(epi_raw, expected["epi_raw"]):
        if got != want:
            raise AssertionError(f"{label}: EPI row mismatch {got} != {want}")

    besd = read_besd(prefix)
    epi_ids = [r[1] for r in epi_raw]
    esi_ids = [r[1] for r in esi_raw]
    actual_cells = {
        (epi_ids[pi], esi_ids[si]): pair for (pi, si), pair in besd["cells"].items()
    }
    expected_cells = expected["cells"]
    if set(actual_cells) != set(expected_cells):
        missing_keys = sorted(set(expected_cells) - set(actual_cells))[:5]
        extra_keys = sorted(set(actual_cells) - set(expected_cells))[:5]
        raise AssertionError(
            f"{label}: BESD cell keys mismatch (got {len(actual_cells)}, expected {len(expected_cells)}); "
            f"missing={missing_keys} extra={extra_keys}"
        )
    for key, (beta, se) in expected_cells.items():
        got_beta, got_se = actual_cells[key]
        assert_close(got_beta, beta, f"{label} beta {key}", rel_tol=2e-6, abs_tol=1e-8)
        assert_close(got_se, se, f"{label} se {key}", rel_tol=2e-6, abs_tol=1e-8)

    summary_path = prefix.with_suffix(".summary")
    summary_lines = summary_path.read_text(encoding="utf-8").splitlines()
    if summary_lines != expected["summary_lines"]:
        for index in range(max(len(summary_lines), len(expected["summary_lines"]))):
            got_line = summary_lines[index] if index < len(summary_lines) else "<EOF>"
            want_line = expected["summary_lines"][index] if index < len(expected["summary_lines"]) else "<EOF>"
            if got_line != want_line:
                raise AssertionError(f"{label}: .summary line {index + 1} mismatch:\n  got  {got_line}\n  want {want_line}")

    tech_path = prefix.parent / (prefix.name + ".technical_eQTL.txt")
    if expected["tech_rows"] or tech_path.exists():
        if not tech_path.is_file():
            raise AssertionError(f"{label}: missing technical eQTL output {tech_path}")
        raw_lines = tech_path.read_text(encoding="utf-8").splitlines()
        if not raw_lines or raw_lines[0].split("\t") != TECH_HEADER:
            raise AssertionError(f"{label}: unexpected technical header {raw_lines[:1]}")
        names, rows = read_table(tech_path)
        if names != TECH_HEADER or len(rows) != len(expected["tech_rows"]):
            raise AssertionError(f"{label}: technical row count/schema mismatch {len(rows)} != {len(expected['tech_rows'])}")
        for line in raw_lines[1:]:
            if len(line.split("\t")) != 14:
                raise AssertionError(f"{label}: malformed technical column count")
        for row, (probe, item) in zip(rows, expected["tech_rows"]):
            want = {
                "SNP": item["id"],
                "Chr": item["chr"],
                "BP": item["bp"],
                "A1": item["a1"],
                "A2": item["a2"],
                "Probe": probe["id"],
                "Probe_Chr": probe["chr"],
                "Probe_bp": probe["bp"],
                "Gene": probe["gene"],
                "Orientation": probe["orien"],
            }
            for key, value in want.items():
                if row[key] != str(value):
                    raise AssertionError(f"{label}: technical field {key} mismatch {row[key]} != {value}")
            assert_close(row["Freq"], item["freq"], f"{label} tech freq", rel_tol=2e-5, abs_tol=1e-7)
            assert_close(row["b"], item["beta"], f"{label} tech b", rel_tol=2e-5, abs_tol=1e-8)
            assert_close(row["SE"], item["se"], f"{label} tech se", rel_tol=2e-5, abs_tol=1e-8)
            assert_close(row["p"], item["p"], f"{label} tech p", rel_tol=2e-5, abs_tol=1e-300)

    qc_summary_path = prefix.parent / (prefix.name + ".qc.summary")
    if expected["qc_summary"] or qc_summary_path.exists():
        raw_lines = qc_summary_path.read_text(encoding="utf-8").splitlines()
        if not raw_lines or raw_lines[0].split("\t") != QC_SUMMARY_HEADER:
            raise AssertionError(f"{label}: unexpected qc.summary header")
        _, rows = read_table(qc_summary_path)
        if len(rows) != len(expected["qc_summary"]):
            raise AssertionError(f"{label}: qc.summary row count mismatch")
        for row, (probe_id, stats) in zip(rows, expected["qc_summary"]):
            if row["ProbeID"] != probe_id or int(row["ttlnum"]) != stats["ttlnum"] or int(row["rmnum"]) != stats["rmnum"]:
                raise AssertionError(f"{label}: qc.summary metadata mismatch {row} vs {stats}")
            for field in ("maxn", "minn", "avgn", "mediann", "sdn"):
                assert_close(row[field], stats[field], f"{label} qc {field}", rel_tol=2e-5, abs_tol=1e-3)

        outlier_path = prefix.parent / (prefix.name + ".outlier")
        out_raw = outlier_path.read_text(encoding="utf-8").splitlines()
        if not out_raw or out_raw[0].split("\t") != QC_OUTLIER_HEADER:
            raise AssertionError(f"{label}: unexpected outlier header")
        names, out_rows = read_table(outlier_path)
        if names != QC_OUTLIER_HEADER or len(out_rows) != len(expected["qc_outliers"]):
            raise AssertionError(f"{label}: outlier row count mismatch {len(out_rows)} != {len(expected['qc_outliers'])}")
        if any(len(line.split()) != 14 for line in out_raw[1:]):
            raise AssertionError(f"{label}: outlier row does not have 14 values")
        for row, (probe, item) in zip(out_rows, expected["qc_outliers"]):
            want = {
                "SNP": item["id"],
                "Chr": item["chr"],
                "BP": item["bp"],
                "A1": item["a1"],
                "A2": item["a2"],
                "Probe": probe["id"],
                "Probe_Chr": probe["chr"],
                "Probe_bp": probe["bp"],
                "Gene": probe["gene"],
                "Orientation": probe["orien"],
            }
            for key, value in want.items():
                if row[key] != str(value):
                    raise AssertionError(f"{label}: outlier field {key} mismatch {row[key]} != {value}")
            assert_close(row["Freq"], item["freq"], f"{label} outlier freq", rel_tol=2e-5, abs_tol=1e-7)
            assert_close(row["b"], item["beta"], f"{label} outlier b", rel_tol=2e-5, abs_tol=1e-8)
            assert_close(row["se"], item["se"], f"{label} outlier se", rel_tol=2e-5, abs_tol=1e-8)
            assert_close(row["est_n"], item["estn"], f"{label} outlier est_n", rel_tol=2e-4, abs_tol=1e-3)


def make_sparse_and_check(binary, label, input_prefix, out_prefix, options, case_dir, log_dir):
    case_dir = Path(case_dir)
    case_dir.mkdir(parents=True, exist_ok=True)
    args = [
        "--beqtl-summary",
        Path(input_prefix),
        "--make-besd",
        "--cis-wind",
        str(options["cis_kb"]),
        "--trans-wind",
        str(options["trans_kb"]),
        "--peqtl-trans",
        repr(options["trans_p"]),
        "--peqtl-other",
        repr(options["other_p"]),
        "--out",
        Path(out_prefix),
    ]
    if options["extract_cis"]:
        args.append("--extract-cis")
    if options["pinsnp"] is not None:
        args += ["--extract-snp-p", repr(options["pinsnp"])]
    if options["pexsnp"] is not None:
        args += ["--exclude-snp-p", repr(options["pexsnp"])]
    if options["hybrid"] is not None:
        args += ["--rm-technical", Path(options["hybrid_file"]), "--p-technical", repr(options["ptech"])]
    if options["qc"] is not None:
        args += ["--beqtl-qc", str(options["qc"][0])]
        if options["qc"][2]:
            args += ["--z-thresh", str(options["qc"][1])]
    if options["addn"] != -9:
        args += ["--add-n", str(options["addn"])]

    run_in_dir(binary, args, Path(log_dir) / f"{label}.log", case_dir)
    expected = expected_sparse_result(input_prefix, options)
    check_sparse_besd(out_prefix, expected, label)
    return expected


def show_n(binary, label, besd_prefix, expected_ss, case_dir, log_dir):
    result = run_in_dir(
        binary,
        ["--beqtl-summary", Path(besd_prefix), "--show-n"],
        Path(log_dir) / f"{label}.log",
        case_dir,
    )
    text = result.stdout + result.stderr
    if expected_ss == -9:
        expected_message = "The sample size is missing. You may use --add-n to add it to the BESD file."
    else:
        expected_message = f"The sample size is {expected_ss}\n"
    if expected_message not in text:
        raise AssertionError(f"{label}: unexpected --show-n output: {text[-600:]}")
    if besd_header(besd_prefix)[1] != expected_ss:
        raise AssertionError(f"{label}: on-disk sample size disagrees with expected {expected_ss}")


def check_raw(raw_path, source_prefix, label):
    raw_path = Path(raw_path)
    lines = raw_path.read_text(encoding="utf-8").splitlines()
    if not lines or lines[0].split("\t") != RAW_HEADER:
        raise AssertionError(f"{label}: unexpected .raw header: {lines[:1]}")
    if any(len(line.split("\t")) != 8 for line in lines[1:]):
        raise AssertionError(f"{label}: .raw rows must have 8 tab-separated columns")

    names, rows = read_table(raw_path)
    if names != RAW_HEADER:
        raise AssertionError(f"{label}: read_table header mismatch {names}")
    besd = read_besd(source_prefix)
    esi = read_esi(Path(str(source_prefix) + ".esi"))
    epi_raw = read_table(Path(str(source_prefix) + ".epi"), header=False)[1]
    expected = {
        (epi_raw[pi][1], esi[si]["id"]): (pi, si, beta, se)
        for (pi, si), (beta, se) in besd["cells"].items()
    }
    seen = {}
    for row in rows:
        key = (row["ProbeID"], row["SNP"])
        if key not in expected:
            raise AssertionError(f"{label}: unexpected .raw key {key}")
        if key in seen:
            raise AssertionError(f"{label}: duplicate .raw key {key}")
        seen[key] = row
        pi, si, beta, se = expected[key]
        snp = esi[si]
        if (
            int(row["Chr"]) != snp["chr"]
            or row["A1"] != snp["a1"]
            or row["A2"] != snp["a2"]
        ):
            raise AssertionError(f"{label}: .raw allele/chr mismatch {row} vs ESI {snp}")
        assert_close(row["b"], beta, f"{label} b {key}", rel_tol=1e-5, abs_tol=1e-8)
        assert_close(row["SE"], se, f"{label} SE {key}", rel_tol=1e-5, abs_tol=1e-8)
        expected_p = normal_p(beta / se)
        assert_close(row["p"], expected_p, f"{label} p {key}", rel_tol=3e-5, abs_tol=1e-300)
        if not 0.0 < float(row["p"]) <= 1.0:
            raise AssertionError(f"{label}: invalid p value in .raw {row['p']}")
    if set(seen) != set(expected) or len(rows) != len(expected):
        raise AssertionError(f"{label}: .raw rows {len(rows)} != source BESD cells {len(expected)}")
    return rows


def expected_cis_rows(source_prefix, cis_kb, peqtl_cis):
    besd = read_besd(source_prefix)
    esi = read_esi(Path(str(source_prefix) + ".esi"))
    epi_raw = read_table(Path(str(source_prefix) + ".epi"), header=False)[1]
    rows = []
    for pi, ep in enumerate(epi_raw):
        prbchr, prbbp = int(ep[0]), int(ep[3])
        cis_l = max(0, prbbp - cis_kb * 1000)
        cis_r = prbbp + cis_kb * 1000
        best_p = 1.0
        best_si = None
        best_beta = best_se = 0.0
        for si, snp in enumerate(esi):
            pair = besd["cells"].get((pi, si))
            if pair is None:
                continue
            if snp["chr"] == prbchr and cis_l <= snp["bp"] <= cis_r:
                beta, se = pair
                pxz = normal_p(beta / se)
                if pxz <= best_p:
                    best_p = pxz
                    best_si = si
                    best_beta, best_se = beta, se
        if best_si is not None and best_p <= peqtl_cis:
            snp = esi[best_si]
            rows.append(
                {
                    "Probe": ep[1],
                    "Probe_Chr": prbchr,
                    "Probe_bp": prbbp,
                    "Gene": ep[4],
                    "Orientation": ep[5],
                    "cis_Chr": snp["chr"],
                    "cis_left": cis_l,
                    "cis_right": cis_r,
                    "TopSNP": snp["id"],
                    "SNP_Chr": snp["chr"],
                    "BP": snp["bp"],
                    "A1": snp["a1"],
                    "A2": snp["a2"],
                    "Freq": snp["freq"],
                    "b": best_beta,
                    "se": best_se,
                    "p": best_p,
                }
            )
    return rows


def check_summary_rows(path, header, expected_rows, label):
    raw_lines = Path(path).read_text(encoding="utf-8").splitlines()
    if not raw_lines or raw_lines[0].split("\t") != header:
        raise AssertionError(f"{label}: unexpected header {raw_lines[:1]}")
    names, rows = read_table(path)
    if names != header or len(rows) != len(expected_rows):
        raise AssertionError(f"{label}: row count mismatch {len(rows)} != {len(expected_rows)}")
    for row, want in zip(rows, expected_rows):
        for field in header:
            if field in ("b", "se", "p", "Freq"):
                continue
            if row[field] != str(want[field]):
                raise AssertionError(f"{label}: {field} mismatch {row[field]} != {want[field]}")
        if want["Freq"] == -9:
            if row["Freq"] != "NA":
                raise AssertionError(f"{label}: missing freq not written as NA: {row}")
        else:
            assert_close(row["Freq"], want["Freq"], f"{label} Freq", rel_tol=2e-5, abs_tol=1e-7)
        assert_close(row["b"], want["b"], f"{label} b", rel_tol=2e-5, abs_tol=1e-8)
        assert_close(row["se"], want["se"], f"{label} se", rel_tol=2e-5, abs_tol=1e-8)
        assert_close(row["p"], want["p"], f"{label} p", rel_tol=2e-4, abs_tol=1e-300)
    return rows


def select_trans_model(items, probe, cis_kb, trans_kb, trans_thres):
    """Independent model of slct_trans_per_prb on non-cis items sorted by (chr, bp)."""
    probbp = probe["bp"]
    probchr = probe["chr"]
    cis_itvl = cis_kb * 1000
    trans_itvl = trans_kb * 1000
    cis_u = probbp + cis_itvl
    cis_l = max(0, probbp - cis_itvl)

    slct = []
    region_chr = []
    leftbound = []
    rightbound = []
    snp_num_per_region = []
    rsa = set()

    l = 0
    n_items = len(items)
    while l < n_items:
        current = items[l]
        pxz = item_p(current)
        if not (current["chr"] == probchr and cis_l <= current["bp"] <= cis_u) and pxz <= trans_thres:
            trans_num = 0
            cur_chr = current["chr"]
            key = f"{current['id']}:{current['a1']}:{current['a2']}"
            if key not in rsa:
                rsa.add(key)
                slct.append(l)
                trans_num += 1

            trans_bp = current["bp"]
            trans_lower = max(0, trans_bp - trans_itvl)
            trans_upper = trans_bp + trans_itvl
            merged = False

            startptr = l - 1
            while (
                startptr >= 0
                and cur_chr == items[startptr]["chr"]
                and trans_bp - items[startptr]["bp"] <= trans_itvl
            ):
                trans_lower = items[startptr]["bp"]
                if rightbound and trans_lower <= rightbound[-1] and region_chr[-1] == items[startptr]["chr"]:
                    merged = True
                    trans_num += snp_num_per_region[-1]
                    break
                if items[startptr]["chr"] == probchr and cis_l <= trans_lower <= cis_u:
                    break
                skey = f"{items[startptr]['id']}:{items[startptr]['a1']}:{items[startptr]['a2']}"
                if skey not in rsa:
                    rsa.add(skey)
                    slct.append(startptr)
                    trans_num += 1
                startptr -= 1

            startptr = l + 1
            while (
                startptr < n_items
                and cur_chr == items[startptr]["chr"]
                and items[startptr]["bp"] - trans_bp <= trans_itvl
            ):
                trans_upper = items[startptr]["bp"]
                if items[startptr]["chr"] == probchr and cis_l <= items[startptr]["bp"] <= cis_u:
                    break
                skey = f"{items[startptr]['id']}:{items[startptr]['a1']}:{items[startptr]['a2']}"
                if skey not in rsa:
                    rsa.add(skey)
                    slct.append(startptr)
                    trans_num += 1
                    if item_p(items[startptr]) < trans_thres:
                        trans_bp = items[startptr]["bp"]
                    l = startptr
                startptr += 1

            if merged:
                rightbound[-1] = trans_upper
                snp_num_per_region[-1] = trans_num
            else:
                region_chr.append(cur_chr)
                rightbound.append(trans_upper)
                leftbound.append(trans_lower)
                snp_num_per_region.append(trans_num)
        l += 1
    return slct, region_chr, snp_num_per_region, leftbound, rightbound


def expected_trans_rows(source_prefix, cis_kb, trans_kb, trans_thres):
    besd = read_besd(source_prefix)
    esi = read_esi(Path(str(source_prefix) + ".esi"))
    epi_raw = read_table(Path(str(source_prefix) + ".epi"), header=False)[1]
    rows = []
    cis_bp = cis_kb * 1000
    for pi, ep in enumerate(epi_raw):
        probe = {"chr": int(ep[0]), "id": ep[1], "bp": int(ep[3]), "gene": ep[4], "orien": ep[5]}
        items = []
        for si, snp in enumerate(esi):
            pair = besd["cells"].get((pi, si))
            if pair is None:
                continue
            is_noncis = snp["chr"] != probe["chr"] or abs(probe["bp"] - snp["bp"]) > cis_bp
            if is_noncis:
                beta, se = pair
                items.append(
                    {
                        "si": si,
                        "id": snp["id"],
                        "chr": snp["chr"],
                        "bp": snp["bp"],
                        "a1": snp["a1"],
                        "a2": snp["a2"],
                        "freq": snp["freq"],
                        "beta": beta,
                        "se": se,
                    }
                )
        items.sort(key=lambda item: (item["chr"], item["bp"]))
        slct, region_chr, counts, lefts, rights = select_trans_model(
            items, probe, cis_kb, trans_kb, trans_thres
        )
        statidx = 0
        for jj, count in enumerate(counts):
            topid = 0
            topz2 = 0.0
            for k in range(count):
                idx = slct[statidx + k]
                z2 = (items[idx]["beta"] / items[idx]["se"]) ** 2
                if z2 > topz2:
                    topid = idx
                    topz2 = z2
            top = items[topid]
            rows.append(
                {
                    "Probe": probe["id"],
                    "Probe_Chr": probe["chr"],
                    "Probe_bp": probe["bp"],
                    "Gene": probe["gene"],
                    "Orientation": probe["orien"],
                    "Trans_Chr": region_chr[jj],
                    "Trans_left": lefts[jj],
                    "Trans_right": rights[jj],
                    "TopSNP": top["id"],
                    "Chr": top["chr"],
                    "BP": top["bp"],
                    "A1": top["a1"],
                    "A2": top["a2"],
                    "Freq": top["freq"],
                    "b": top["beta"],
                    "se": top["se"],
                    "p": normal_p(top["beta"] / top["se"]),
                }
            )
            statidx += count
    return rows


def run_descriptive_cis(binary, source_prefix, cis_kb, peqtl_cis, out_prefix, case_dir, log_dir, label):
    run_in_dir(
        binary,
        [
            "--beqtl-summary",
            source_prefix,
            "--descriptive-cis",
            "--peqtl-cis",
            repr(peqtl_cis),
            "--cis-wind",
            str(cis_kb),
            "--out",
            out_prefix,
        ],
        Path(log_dir) / f"{label}.log",
        case_dir,
    )
    path = Path(out_prefix).parent / (Path(out_prefix).name + ".cis.summary.txt")
    expected = expected_cis_rows(source_prefix, cis_kb, peqtl_cis)
    check_summary_rows(path, CIS_SUMMARY_HEADER, expected, label)
    return path, expected


def run_descriptive_trans(binary, source_prefix, cis_kb, trans_kb, trans_thres, out_prefix, case_dir, log_dir, label, pass_cis_wind=True):
    args = [
        "--beqtl-summary",
        source_prefix,
        "--descriptive-trans",
        "--peqtl-trans",
        repr(trans_thres),
        "--trans-wind",
        str(trans_kb),
        "--out",
        out_prefix,
    ]
    if pass_cis_wind:
        args += ["--cis-wind", str(cis_kb)]
    run_in_dir(binary, args, Path(log_dir) / f"{label}.log", case_dir)
    path = Path(out_prefix).parent / (Path(out_prefix).name + ".trans.summary.txt")
    expected = expected_trans_rows(source_prefix, cis_kb, trans_kb, trans_thres)
    check_summary_rows(path, TRANS_SUMMARY_HEADER, expected, label)
    return path, expected


def parse_actual_cells_by_name(prefix):
    prefix = Path(prefix)
    if prefix.suffix == ".besd":
        prefix = prefix.with_suffix("")
    besd = read_besd(prefix)
    epi_ids = [r[1] for r in read_table(Path(str(prefix) + ".epi"), header=False)[1]]
    esi_ids = [r[1] for r in read_table(Path(str(prefix) + ".esi"), header=False)[1]]
    return {(epi_ids[pi], esi_ids[si]): pair for (pi, si), pair in besd["cells"].items()}


def run_update_freq(binary, case_dir, input_prefix, log_dir, label):
    case_dir = fresh_dir(case_dir)
    prefix = case_dir / "ds"
    copy_besd_triplet(input_prefix, prefix)
    original_besd = prefix.with_suffix(".besd").read_bytes()
    original_epi = prefix.with_suffix(".epi").read_bytes()
    original_esi = prefix.with_suffix(".esi").read_bytes()
    esi = read_esi(prefix.with_suffix(".esi"))

    s0, s1, s2 = esi[0], esi[1], esi[2]
    freq_file = case_dir / "update.frq"
    frq_lines = [
        f"{s0['id']}\t{s0['a1']}\t{s0['a2']}\t0.12345",
        f"{s1['id']}\t{s1['a2']}\t{s1['a1']}\t0.23456",
        f"{s2['id']}\tX\tY\t0.4",
        "rs_missing_dm\tA\tG\t0.5",
    ]
    write_lines(freq_file, frq_lines)
    frq_before = freq_file.read_bytes()

    result = run_in_dir(
        binary,
        ["--beqtl-summary", prefix, "--update-freq", freq_file],
        Path(log_dir) / f"{label}_1.log",
        case_dir,
    )
    if "2 SNPs hitted, 1 SNPs failed in SNP match and 1 SNPs failed in allele check." not in result.stdout:
        raise AssertionError(f"{label}: unexpected update-freq stdout summary: {result.stdout[-500:]}")

    unmatched_path = Path(str(freq_file) + ".unmatched.snp.list")
    expected_unmatched = f"{s2['id']}\tfailedAlleleCheck\nrs_missing_dm\tfailedSNPMatch\n"
    if not unmatched_path.is_file() or unmatched_path.read_text(encoding="utf-8") != expected_unmatched:
        raise AssertionError(f"{label}: unmatched SNP file content mismatch")

    if prefix.with_suffix(".besd").read_bytes() != original_besd or prefix.with_suffix(".epi").read_bytes() != original_epi:
        raise AssertionError(f"{label}: update-freq modified .besd or .epi bytes")
    if freq_file.read_bytes() != frq_before:
        raise AssertionError(f"{label}: input frequency file modified")
    esi_lines_after = prefix.with_suffix(".esi").read_text(encoding="utf-8").splitlines()
    if len(esi_lines_after) != len(esi) or any(len(line.split()) != 7 for line in esi_lines_after):
        raise AssertionError(f"{label}: rewritten ESI schema/row count mismatch")
    updated_esi = read_esi(prefix.with_suffix(".esi"))
    for index, row in enumerate(updated_esi):
        before = esi[index]
        if (row["chr"], row["id"], row["bp"], row["a1"], row["a2"]) != (
            before["chr"], before["id"], before["bp"], before["a1"], before["a2"]
        ):
            raise AssertionError(f"{label}: ESI non-frequency field changed at row {index}")
    assert_close(updated_esi[0]["freq"], 0.12345, f"{label} direct freq", rel_tol=1e-6, abs_tol=1e-8)
    assert_close(updated_esi[1]["freq"], 1.0 - 0.23456, f"{label} flipped freq", rel_tol=1e-6, abs_tol=1e-8)
    assert_close(updated_esi[2]["freq"], s2["freq"], f"{label} allele-mismatch freq unchanged")

    # Clean second update on the same private copy truncates the unmatched file to zero bytes.
    clean_file = case_dir / "clean.frq"
    write_lines(
        clean_file,
        [
            f"{s0['id']}\t{s0['a1']}\t{s0['a2']}\t0.321",
            f"{s1['id']}\t{s1['a2']}\t{s1['a1']}\t0.125",
        ],
    )
    run_in_dir(
        binary,
        ["--beqtl-summary", prefix, "--update-freq", clean_file],
        Path(log_dir) / f"{label}_2.log",
        case_dir,
    )
    clean_unmatched = Path(str(clean_file) + ".unmatched.snp.list")
    if not clean_unmatched.is_file() or clean_unmatched.read_bytes() != b"":
        raise AssertionError(f"{label}: clean update-freq did not produce an empty unmatched file")
    if unmatched_path.read_text(encoding="utf-8") != expected_unmatched:
        raise AssertionError(f"{label}: clean run clobbered the first run's unmatched file")
    updated_again = read_esi(prefix.with_suffix(".esi"))
    assert_close(updated_again[0]["freq"], 0.321, f"{label} second update freq0")
    assert_close(updated_again[1]["freq"], 1.0 - 0.125, f"{label} second update flipped freq1")
    assert_close(updated_again[2]["freq"], s2["freq"], f"{label} second update preserves prior freq2")


def run_update_epi(binary, case_dir, input_prefix, log_dir, label):
    case_dir = fresh_dir(case_dir)
    prefix = case_dir / "ds"
    copy_besd_triplet(input_prefix, prefix)
    original_besd = prefix.with_suffix(".besd").read_bytes()
    original_esi = prefix.with_suffix(".esi").read_bytes()
    original_epi_bytes = prefix.with_suffix(".epi").read_bytes()
    epi_rows_before = read_table(prefix.with_suffix(".epi"), header=False)[1]

    target0 = epi_rows_before[0][1]
    target2 = epi_rows_before[2][1]
    ref_path = case_dir / "reference.epi.txt"
    write_lines(
        ref_path,
        [
            f"4\t{target0}\t999\t1111111\tNEW_GENE_0\t-",
            f"X\t{target2}\t888\t1234567\tNEW_GENE_2\t+",
            "2\tUNKNOWN_PROBE\t0\t500\tIGNORED\t+",
        ],
    )
    ref_before = ref_path.read_bytes()
    result = run_in_dir(
        binary,
        ["--beqtl-summary", prefix, "--update-epi", ref_path],
        Path(log_dir) / f"{label}_update.log",
        case_dir,
    )
    if f"2 of {len(epi_rows_before)} probes are updated." not in result.stdout:
        raise AssertionError(f"{label}: unexpected update-epi hit summary")

    expected_rows = []
    for row in epi_rows_before:
        fields = list(row)
        if fields[1] == target0:
            fields = ["4", fields[1], fields[2], "1111111", "NEW_GENE_0", "-"]
        elif fields[1] == target2:
            fields = ["23", fields[1], fields[2], "1234567", "NEW_GENE_2", "+"]
        expected_rows.append(fields)
    epi_after = read_table(prefix.with_suffix(".epi"), header=False)[1]
    if epi_after != expected_rows or any(len(r) != 6 for r in epi_after):
        raise AssertionError(f"{label}: updated EPI content mismatch")
    bak_path = Path(str(prefix) + ".bak.epi")
    if not bak_path.is_file() or bak_path.read_bytes() != original_epi_bytes:
        raise AssertionError(f"{label}: <prefix>.bak.epi backup does not match original .epi bytes")
    if Path(str(prefix) + ".bak").exists():
        raise AssertionError(f"{label}: unexpected bare <prefix>.bak file created by update-epi")
    if prefix.with_suffix(".besd").read_bytes() != original_besd or prefix.with_suffix(".esi").read_bytes() != original_esi:
        raise AssertionError(f"{label}: update-epi touched .besd or .esi")
    if ref_path.read_bytes() != ref_before:
        raise AssertionError(f"{label}: update-epi reference input modified")

    # Also cover restoration through an independent copy; direct .bak.epi input has a dedicated regression below.
    restore_input = case_dir / "restore_input.epi"
    shutil.copy2(bak_path, restore_input)
    run_in_dir(
        binary,
        ["--beqtl-summary", prefix, "--update-epi", restore_input],
        Path(log_dir) / f"{label}_restore.log",
        case_dir,
    )
    if prefix.with_suffix(".epi").read_bytes() != original_epi_bytes:
        raise AssertionError(f"{label}: restoring .epi from backup copy did not restore exact bytes")


def run_update_esi(binary, case_dir, input_prefix, log_dir, label):
    case_dir = fresh_dir(case_dir)
    prefix = case_dir / "ds"
    copy_besd_triplet(input_prefix, prefix)
    original_besd = prefix.with_suffix(".besd").read_bytes()
    original_epi = prefix.with_suffix(".epi").read_bytes()
    original_esi_bytes = prefix.with_suffix(".esi").read_bytes()
    esi_rows_before = read_table(prefix.with_suffix(".esi"), header=False)[1]

    id0 = esi_rows_before[0][1]
    id1 = esi_rows_before[1][1]
    orig_freq1 = float(esi_rows_before[1][6])
    ref_path = case_dir / "reference.esi.txt"
    write_lines(
        ref_path,
        [
            f"4\t{id0}\t777\t2222222\tT\tG\t0.4567",
            f"5\t{id1}\t777\t3333333\tA\tC",
            "6\tUNKNOWN_SNP\t0\t400\tA\tG\t0.5",
        ],
    )
    result = run_in_dir(
        binary,
        ["--beqtl-summary", prefix, "--update-esi", ref_path],
        Path(log_dir) / f"{label}_update.log",
        case_dir,
    )
    if f"2 of {len(esi_rows_before)} SNPs are updated." not in result.stdout:
        raise AssertionError(f"{label}: unexpected update-esi hit summary")

    esi_after_raw = read_table(prefix.with_suffix(".esi"), header=False)[1]
    if len(esi_after_raw) != len(esi_rows_before) or any(len(r) != 7 for r in esi_after_raw):
        raise AssertionError(f"{label}: updated ESI schema mismatch")
    for before, after in zip(esi_rows_before, esi_after_raw):
        if after[1] == id0:
            if after[:6] != ["4", id0, before[2], "2222222", "T", "G"]:
                raise AssertionError(f"{label}: 7-column ESI update mismatch (gd must be preserved): {after}")
            assert_close(after[6], 0.4567, f"{label} updated freq0", rel_tol=1e-5, abs_tol=1e-8)
        elif after[1] == id1:
            if after[:6] != ["5", id1, before[2], "3333333", "A", "C"]:
                raise AssertionError(f"{label}: 6-column ESI update mismatch: {after}")
            assert_close(after[6], orig_freq1, f"{label} 6-column freq preserved", rel_tol=1e-5, abs_tol=1e-7)
        elif after != before:
            raise AssertionError(f"{label}: unmentioned SNP row changed: {before} -> {after}")

    bak_path = Path(str(prefix) + ".bak.esi")
    if not bak_path.is_file() or bak_path.read_bytes() != original_esi_bytes:
        raise AssertionError(f"{label}: <prefix>.bak.esi backup does not match original .esi bytes")
    if Path(str(prefix) + ".bak").exists():
        raise AssertionError(f"{label}: unexpected bare <prefix>.bak file created by update-esi")
    if prefix.with_suffix(".besd").read_bytes() != original_besd or prefix.with_suffix(".epi").read_bytes() != original_epi:
        raise AssertionError(f"{label}: update-esi touched .besd or .epi")

    restore_input = case_dir / "restore_input.esi"
    shutil.copy2(bak_path, restore_input)
    run_in_dir(
        binary,
        ["--beqtl-summary", prefix, "--update-esi", restore_input],
        Path(log_dir) / f"{label}_restore.log",
        case_dir,
    )
    if prefix.with_suffix(".esi").read_bytes() != original_esi_bytes:
        raise AssertionError(f"{label}: restoring .esi from backup copy did not restore exact bytes")


def run_update_both(binary, case_dir, input_prefix, log_dir, label):
    case_dir = fresh_dir(case_dir)
    prefix = case_dir / "ds"
    copy_besd_triplet(input_prefix, prefix)
    original_besd = prefix.with_suffix(".besd").read_bytes()
    original_epi_bytes = prefix.with_suffix(".epi").read_bytes()
    original_esi_bytes = prefix.with_suffix(".esi").read_bytes()
    epi0 = read_table(prefix.with_suffix(".epi"), header=False)[1][0]
    esi0 = read_table(prefix.with_suffix(".esi"), header=False)[1][0]

    ref_epi = case_dir / "both.epi"
    ref_esi = case_dir / "both.esi"
    write_lines(ref_epi, [f"2\t{epi0[1]}\t0\t{epi0[3]}\tBOTH_G\t+"])
    write_lines(ref_esi, [f"2\t{esi0[1]}\t0\t{esi0[3]}\t{esi0[4]}\t{esi0[5]}\t0.33"])
    run_in_dir(
        binary,
        ["--beqtl-summary", prefix, "--update-epi", ref_epi, "--update-esi", ref_esi],
        Path(log_dir) / f"{label}.log",
        case_dir,
    )
    if Path(str(prefix) + ".bak.epi").read_bytes() != original_epi_bytes or Path(str(prefix) + ".bak.esi").read_bytes() != original_esi_bytes:
        raise AssertionError(f"{label}: combined update did not write both original backups")
    if prefix.with_suffix(".besd").read_bytes() != original_besd:
        raise AssertionError(f"{label}: combined update modified .besd")
    epi_after_gene = read_table(prefix.with_suffix(".epi"), header=False)[1][0][4]
    if epi_after_gene != "BOTH_G" or not math.isclose(read_esi(prefix.with_suffix(".esi"))[0]["freq"], 0.33, rel_tol=1e-5):
        raise AssertionError(f"{label}: combined update did not apply both updates")


def pack_plink_dosages(dosages):
    """Pack PLINK SNP-major bed dosages; code 0 counts two copies toward _mu."""
    packed = bytearray((len(dosages) + 3) // 4)
    for index, dosage in enumerate(dosages):
        code = {2: 0, 1: 2, 0: 3}.get(dosage, 1)
        packed[index // 4] |= code << (2 * (index % 4))
    return bytes(packed)


def write_plink_ref(prefix, snps, genotypes):
    prefix = Path(prefix)
    prefix.parent.mkdir(parents=True, exist_ok=True)
    indi_count = len(genotypes[0])
    write_lines(prefix.with_suffix(".fam"), [f"F{i} I{i} 0 0 2 -9" for i in range(indi_count)])
    write_lines(
        prefix.with_suffix(".bim"),
        [f"{snp['chr']} {snp['id']} 0 {snp['bp']} {snp['a1']} {snp['a2']}" for snp in snps],
    )
    payload = bytearray(b"\x6c\x1b\x01")
    for row in genotypes:
        payload += pack_plink_dosages(row)
    prefix.with_suffix(".bed").write_bytes(bytes(payload))


def write_gwas_ma(path, rows):
    """Write an 8-column GWAS summary file: (id, a1, a2, freq_str, b, se, p)."""
    lines = ["SNP\tA1\tA2\tfreq\tb\tse\tp\tN"]
    for row in rows:
        lines.append("\t".join(str(value) for value in row) + "\t1000")
    write_lines(path, lines)


def write_ld_bld(prefix, ld_snps, r_value=0.1, ld_wind=1000):
    """Write a minimal .bld/.esi LD reference with pairwise r on the strict upper triangle."""
    prefix = Path(prefix)
    snp_count = len(ld_snps)
    write_lines(
        prefix.with_suffix(".esi"),
        [
            f"{snp['chr']}\t{snp['id']}\t0\t{snp['bp']}\t{snp['a1']}\t{snp['a2']}\t{snp['freq']}"
            for snp in ld_snps
        ],
    )
    cols = [0]
    for i in range(snp_count):
        cols.append(cols[-1] + (snp_count - 1 - i))
    valnum = cols[-1]
    header = [0, 40, snp_count, ld_wind] + [-9] * 12
    buffer = bytearray(struct.pack("=16i", *header))
    buffer += struct.pack("=Q", valnum)
    buffer += struct.pack(f"={snp_count + 1}Q", *cols)
    buffer += struct.pack(f"={valnum}f", *([r_value] * valnum))
    prefix.with_suffix(".bld").write_bytes(bytes(buffer))


def build_region_qc_inputs(root):
    root = Path(root)
    root.mkdir(parents=True, exist_ok=True)
    snps = []
    pairs = [("A", "G"), ("C", "T")]
    for i in range(16):
        a1, a2 = pairs[i % 2]
        snps.append(
            {
                "chr": 1,
                "id": f"rs{i}",
                "gd": 0,
                "bp": 1_000_000 + 20_000 * i,
                "a1": a1,
                "a2": a2,
                "freq": 0.2,
            }
        )
    probes = [
        {"chr": 1, "id": "P1", "gd": 0, "bp": 1_050_000, "gene": "G1", "orien": "+"},
        {"chr": 1, "id": "P2", "gd": 0, "bp": 1_250_000, "gene": "G2", "orien": "-"},
    ]
    cells = {}
    for pi in range(len(probes)):
        for si in range(len(snps)):
            cells[pi, si] = (0.4 if (si % 4 == pi) else 0.05, 0.02)
    eqtl = root / "eqtl"
    write_dense_besd(eqtl, snps, probes, cells, sample_size=1000)
    p2_list = root / "only_p2.probes"
    write_lines(p2_list, ["P2"])
    return {"snps": snps, "probes": probes, "cells": cells, "eqtl": eqtl, "p2_list": p2_list}


def build_freq_qc_inputs(root):
    root = Path(root)
    base = build_region_qc_inputs(root)
    snps, probes, cells = base["snps"], base["probes"], base["cells"]

    # n2 controls exact reference-panel frequency n2/40 of bim allele1.
    n2_mix = {0: 20, 1: 10, 2: 8, 3: 24, 4: 14, 5: 8, 6: 12, 7: 28}
    for i in range(8, 16):
        n2_mix[i] = 8
    n2_e2e = {i: (8 if i != 1 else 28) for i in range(16)}

    def genotypes_for(n2_map):
        rows = []
        for si in range(len(snps)):
            n2 = n2_map[si]
            raw = [2] * n2 + [0] * (40 - n2)
            row = [raw[(ind * 13) % 40] for ind in range(40)]
            if row.count(2) != n2:
                raise AssertionError("Genotype permutation must preserve allele counts")
            rows.append(row)
        return rows

    bfile_mix = root / "ref_mix"
    write_plink_ref(bfile_mix, snps, genotypes_for(n2_mix))
    bfile_e2e = root / "ref_e2e"
    write_plink_ref(bfile_e2e, snps, genotypes_for(n2_e2e))

    eqtl_mix_snps = []
    for i, snp in enumerate(snps):
        freq = 0.2
        if i in (3, 4, 6, 7):
            freq = -9
        eqtl_mix_snps.append(dict(snp, freq=freq))
    eqtl_mix = root / "eqtl_mix"
    write_dense_besd(eqtl_mix, eqtl_mix_snps, probes, cells, sample_size=1000)

    gwas_mix = root / "gwas_mix.ma"
    gwas_rows = []
    for i, snp in enumerate(snps):
        freq = "NA" if i in (0, 1, 2, 6, 7) else ("0.3" if i in (3, 4) else "0.2")
        gwas_rows.append((snp["id"], snp["a1"], snp["a2"], freq, "0.05", "0.02", "0.01"))
    write_gwas_ma(gwas_mix, gwas_rows)

    gwas_hi = root / "gwas_hi.ma"
    write_gwas_ma(gwas_hi, [(s["id"], s["a1"], s["a2"], "0.9", "0.05", "0.02", "0.01") for s in snps])
    eqtl_lo = root / "eqtl_lo"
    eqtl_hi = root / "eqtl_hi"
    write_dense_besd(eqtl_lo, [dict(s, freq=0.1) for s in snps], probes, cells, sample_size=1000)
    write_dense_besd(eqtl_hi, [dict(s, freq=0.9) for s in snps], probes, cells, sample_size=1000)

    # Dual-xQTL fixtures with distinct probe IDs on exposure and outcome.
    exp_probes = [
        {"chr": 1, "id": "EXP1", "gd": 0, "bp": 1_050_000, "gene": "EG1", "orien": "+"},
        {"chr": 1, "id": "EXP2", "gd": 0, "bp": 1_250_000, "gene": "EG2", "orien": "-"},
    ]
    out_probes = [
        {"chr": 1, "id": "OUT1", "gd": 0, "bp": 1_050_000, "gene": "OG1", "orien": "+"},
        {"chr": 1, "id": "OUT2", "gd": 0, "bp": 1_250_000, "gene": "OG2", "orien": "-"},
    ]
    exp_plain = root / "exp_plain"
    out_plain = root / "out_plain"
    write_dense_besd(exp_plain, snps, exp_probes, cells, sample_size=1000)
    write_dense_besd(out_plain, snps, out_probes, cells, sample_size=1000)

    # e2e with --bfile: SNP 0 puts exposure alleles (and outcome alleles) opposite to bim so
    # allele_check swaps _ref_A/_other_A; SNP 1 exercises the mirror frequency-failure arm.
    exp_bfile_snps = []
    out_bfile_snps = []
    for i, snp in enumerate(snps):
        a1, a2 = snp["a1"], snp["a2"]
        if i == 0:
            exp_bfile_snps.append(dict(snp, a1=a2, a2=a1, freq=0.2))
            out_bfile_snps.append(dict(snp, a1=a2, a2=a1, freq=-9))
        elif i == 1:
            exp_bfile_snps.append(dict(snp, freq=-9))
            out_bfile_snps.append(dict(snp, freq=0.3))
        else:
            exp_bfile_snps.append(dict(snp, freq=0.2))
            out_bfile_snps.append(dict(snp, freq=0.2))
    exp_e2e_bfile = root / "exp_e2e_bfile"
    out_e2e_bfile = root / "out_e2e_bfile"
    write_dense_besd(exp_e2e_bfile, exp_bfile_snps, exp_probes, cells, sample_size=1000)
    write_dense_besd(out_e2e_bfile, out_bfile_snps, out_probes, cells, sample_size=1000)

    # Synthetic BLD reference plus eQTL/GWAS inputs for ldInfo allele_check branches.
    ld_snps = [dict(snp) for snp in snps]
    ld_ref = root / "ld_ref"
    write_ld_bld(ld_ref, ld_snps)
    bld_es_snps = []
    bld_gwas_rows = []
    ld_excluded_ids = set()
    for i, ls in enumerate(ld_snps):
        la1, la2, lf = ls["a1"], ls["a2"], ls["freq"]
        if i == 0:
            # ea1==a2, ea2==a1 and GWAS matches eQTL: freq check after flipping LD freq fails.
            ea1, ea2, ef, ga1, ga2, gf = la2, la1, 0.5, la2, la1, 0.95
            ld_excluded_ids.add(ls["id"])
        elif i == 1:
            # ea1==a2, ea2==a1 and GWAS matches LD: both flipped before freq check -> fails.
            ea1, ea2, ef, ga1, ga2, gf = la2, la1, 0.5, la1, la2, 0.95
            ld_excluded_ids.add(ls["id"])
        elif i == 2:
            # eQTL alleles match LD in neither orientation: fail_allele branch.
            candidates = [("A", "C"), ("G", "T"), ("A", "T"), ("C", "G")]
            ea1, ea2 = next(
                pair for pair in candidates if pair not in ((la1, la2), (la2, la1))
            )
            ef, ga1, ga2, gf = 0.3, la1, la2, lf
            ld_excluded_ids.add(ls["id"])
        else:
            ea1, ea2, ef, ga1, ga2, gf = la1, la2, lf, la1, la2, lf
        bld_es_snps.append({"chr": 1, "id": ls["id"], "gd": 0, "bp": ls["bp"], "a1": ea1, "a2": ea2, "freq": ef})
        bld_gwas_rows.append((ls["id"], ga1, ga2, gf, "0.05", "0.02", "0.01"))
    bld_es = root / "es_bld"
    bld_gwas = root / "gwas_bld.ma"
    write_dense_besd(bld_es, bld_es_snps, probes, cells, sample_size=1000)
    write_gwas_ma(bld_gwas, bld_gwas_rows)

    base.update(
        {
            "bfile_mix": bfile_mix,
            "bfile_e2e": bfile_e2e,
            "eqtl_mix": eqtl_mix,
            "gwas_mix": gwas_mix,
            "gwas_hi": gwas_hi,
            "eqtl_lo": eqtl_lo,
            "eqtl_hi": eqtl_hi,
            "exp_plain": exp_plain,
            "out_plain": out_plain,
            "exp_e2e_bfile": exp_e2e_bfile,
            "out_e2e_bfile": out_e2e_bfile,
            "exp_probes": exp_probes,
            "out_probes": out_probes,
            "ld_ref": ld_ref,
            "bld_es": bld_es,
            "bld_gwas": bld_gwas,
            "ld_excluded_ids": ld_excluded_ids,
        }
    )
    return base


def check_failed_freq_list(path, expected_header, expected_rows, label):
    """Assert exact header, exact failed-SNP order, and numeric columns of .snp_failed_freq_ck.list."""
    raw_lines = Path(path).read_text(encoding="utf-8").splitlines()
    if not raw_lines or raw_lines[0].split("\t") != expected_header:
        raise AssertionError(f"{label}: unexpected failed-freq header {raw_lines[:1]}")
    if len(raw_lines) - 1 != len(expected_rows):
        raise AssertionError(f"{label}: expected {len(expected_rows)} failed rows, got {len(raw_lines) - 1}")
    _, rows = read_table(path)
    for row, want in zip(rows, expected_rows):
        for field in expected_header[:2]:
            if row[field] != str(want[field]):
                raise AssertionError(f"{label}: {field} mismatch {row[field]} != {want[field]}")
        for field in expected_header[2:]:
            assert_close(row[field], want[field], f"{label} {row['SNP']} {field}", rel_tol=1e-5, abs_tol=1e-7)
    return rows


def check_lookup_pairs(out_txt, source_prefix, allowed_probe_ids, allowed_snp_ids, label):
    """Assert lookup .txt contains exactly the non-missing BESD cells for allowed probes and SNPs."""
    besd = read_besd(source_prefix)
    esi = read_esi(Path(str(source_prefix) + ".esi"))
    epi_ids = [r[1] for r in read_table(Path(str(source_prefix) + ".epi"), header=False)[1]]
    expected = {
        (epi_ids[pi], esi[si]["id"]): (beta, se)
        for (pi, si), (beta, se) in besd["cells"].items()
        if epi_ids[pi] in allowed_probe_ids and esi[si]["id"] in allowed_snp_ids
    }
    names, rows = read_table(out_txt)
    if names[:5] != ["SNP", "Chr", "BP", "A1", "A2"]:
        raise AssertionError(f"{label}: unexpected lookup header {names}")
    actual = {}
    for row in rows:
        key = (row["Probe"], row["SNP"])
        if key in actual:
            raise AssertionError(f"{label}: duplicate lookup pair {key}")
        actual[key] = row
    if set(actual) != set(expected) or len(rows) != len(expected):
        raise AssertionError(
            f"{label}: lookup pair set mismatch (got {len(actual)}, expected {len(expected)})"
        )
    for key, (beta, se) in expected.items():
        assert_close(actual[key]["b"], beta, f"{label} {key} b", rel_tol=2e-5, abs_tol=1e-8)
        assert_close(actual[key]["SE"], se, f"{label} {key} SE", rel_tol=2e-5, abs_tol=1e-8)
    return rows


def run_region_and_freq_qc_scenarios(binary, fixtures, suite_dir, log_dir):
    """Cover esi_man/epi_man window/chromosome filters and allele/frequency QC overloads."""
    region_in = build_region_qc_inputs(Path(suite_dir).parent / (Path(suite_dir).name + "_region_inputs"))
    freq_in = build_freq_qc_inputs(Path(suite_dir).parent / (Path(suite_dir).name + "_freq_inputs"))
    eqtl = region_in["eqtl"]

    # 1. --probe with --cis-wind in --query: epi_man keeps the probe, esi_man extracts its cis window.
    for label, wind in (("region_cis_w50", 50), ("region_cis_w30", 30)):
        case_dir = fresh_dir(suite_dir / label)
        out = case_dir / "out"
        result = run_in_dir(
            binary,
            ["--query", "1", "--beqtl-summary", eqtl, "--probe", "P1", "--cis-wind", str(wind), "--out", out],
            log_dir / f"{label}.log",
            case_dir,
        )
        prob_bp = 1_050_000
        expected_snps = {
            s["id"] for s in region_in["snps"] if prob_bp - wind * 1000 <= s["bp"] <= prob_bp + wind * 1000
        }
        check_lookup_pairs(out.with_suffix(".txt"), eqtl, {"P1"}, expected_snps, label)
        expected_msg = f"{len(expected_snps)} SNPs are extracted from the region: {wind} Kb around [P1]."
        if expected_msg not in result.stdout:
            raise AssertionError(f"{label}: missing cis-window extraction message {expected_msg!r}")
    w50_snps = {s["id"] for s in region_in["snps"] if 1_000_000 <= s["bp"] <= 1_100_000}
    w30_snps = {s["id"] for s in region_in["snps"] if 1_020_000 <= s["bp"] <= 1_080_000}
    if len(w50_snps) != 6 or len(w30_snps) != 4 or not w30_snps < w50_snps:
        raise AssertionError("Probe cis-window boundary fixtures must give nested 6-SNP and 4-SNP sets")

    # 2. Chromosome filters on the multi-chromosome fixture.
    main_snps = read_esi(Path(str(fixtures["main_dense"]) + ".esi"))
    main_epis = read_table(Path(str(fixtures["main_dense"]) + ".epi"), header=False)[1]
    chr_cases = [
        ("region_snpchr_3", ["--snp-chr", "3"], {r[1] for r in main_epis}, {s["id"] for s in main_snps if s["chr"] == 3}),
        ("region_probechr_3", ["--probe-chr", "3"], {"P_D"}, {s["id"] for s in main_snps}),
        (
            "region_chr_1",
            ["--chr", "1"],
            {r[1] for r in main_epis if int(r[0]) == 1},
            {s["id"] for s in main_snps if s["chr"] == 1},
        ),
    ]
    for label, flag_args, want_probes, want_snps in chr_cases:
        case_dir = fresh_dir(suite_dir / label)
        out = case_dir / "out"
        result = run_in_dir(
            binary,
            ["--query", "1", "--beqtl-summary", fixtures["main_dense"], *flag_args, "--out", out],
            log_dir / f"{label}.log",
            case_dir,
        )
        check_lookup_pairs(out.with_suffix(".txt"), fixtures["main_dense"], want_probes, want_snps, label)
        rows = read_table(out.with_suffix(".txt"))[1]
        if (
            {r["Probe"] for r in rows} != want_probes
            or not {r["SNP"] for r in rows} <= want_snps
            or not rows
        ):
            raise AssertionError(f"{label}: chromosome filter leaked or dropped expected probes/SNPs")
        if label == "region_chr_1" and "probes are extracted from chromosome [1]." not in result.stdout:
            raise AssertionError(f"{label}: missing by-chromosome probe extraction summary")
        if label == "region_snpchr_3" and "SNPs are extracted from chromosome [3]." not in result.stdout:
            raise AssertionError(f"{label}: missing by-chromosome SNP extraction summary")

    # 3. --from-probe-kb / --to-probe-kb with swapped bounds and --probe-chr.
    case_dir = fresh_dir(suite_dir / "region_probe_kb_swap")
    out = case_dir / "out"
    result = run_in_dir(
        binary,
        [
            "--query", "1", "--beqtl-summary", eqtl, "--probe-chr", "1",
            "--from-probe-kb", "1100", "--to-probe-kb", "900", "--out", out,
        ],
        log_dir / "region_probe_kb_swap.log",
        case_dir,
    )
    check_lookup_pairs(
        out.with_suffix(".txt"), eqtl, {"P1"}, {s["id"] for s in region_in["snps"]}, "region_probe_kb_swap"
    )
    if "1 probes are extracted from probe BP: 1100Kb to probe BP: 900Kb." not in result.stdout:
        raise AssertionError("region_probe_kb_swap: missing swapped probe-kb extraction message")

    # 4. SMR --bfile freq_check(bInfo, gwasData, eqtlInfo): missing/present freq combinations.
    case_dir = fresh_dir(suite_dir / "smr_freq_ref_mix")
    out = case_dir / "out"
    result = run_in_dir(
        binary,
        [
            "--bfile", freq_in["bfile_mix"], "--gwas-summary", freq_in["gwas_mix"],
            "--beqtl-summary", freq_in["eqtl_mix"], "--diff-freq", "0.2", "--diff-freq-prop", "0.5",
            "--out", out,
        ],
        log_dir / "smr_freq_ref_mix.log",
        case_dir,
    )
    check_failed_freq_list(
        out.parent / (out.name + ".snp_failed_freq_ck.list"),
        ["SNP", "Allele", "ReferencePanel", "GWAS", "eQTL"],
        [
            {"SNP": "rs0", "Allele": "A", "ReferencePanel": 0.5, "GWAS": -9, "eQTL": 0.2},
            {"SNP": "rs3", "Allele": "C", "ReferencePanel": 0.6, "GWAS": 0.3, "eQTL": -9},
        ],
        "smr_freq_ref_mix",
    )
    if (
        "2 SNPs (12.50% <= 50.00%) with allele frequency differences > 0.20 between any pair of the data sets "
        "are excluded from the analysis."
    ) not in result.stdout:
        raise AssertionError("smr_freq_ref_mix: missing 2/16 (12.50%) freq-check exclusion summary")
    smr_rows = read_table(out.with_suffix(".smr"))[1]
    if not smr_rows or any(r["topSNP"] in ("rs0", "rs3") for r in smr_rows):
        raise AssertionError("smr_freq_ref_mix: freq-failed SNPs must not be selected as topSNP")

    # 5. Dual-xQTL with --bfile: allele_check LD-ref allele swap + freq_check(etrait, esdata) arms.
    case_dir = fresh_dir(suite_dir / "e2e_freq_ref_mix")
    out = case_dir / "out"
    result = run_in_dir(
        binary,
        [
            "--bfile", freq_in["bfile_e2e"], "--beqtl-summary", freq_in["exp_e2e_bfile"],
            "--beqtl-summary", freq_in["out_e2e_bfile"], "--diff-freq", "0.2", "--diff-freq-prop", "0.5",
            "--out", out,
        ],
        log_dir / "e2e_freq_ref_mix.log",
        case_dir,
    )
    # SNP 0 has bim A/G with 0.2 A-frequency; exposure/outcome are G/A, so bfreq is frequency of G = 0.8.
    check_failed_freq_list(
        out.parent / (out.name + ".snp_failed_freq_ck.list"),
        ["SNP", "Allele", "ReferencePanel", "GWAS", "eQTL"],
        [
            {"SNP": "rs0", "Allele": "G", "ReferencePanel": 0.8, "GWAS": -9, "eQTL": 0.2},
            {"SNP": "rs1", "Allele": "C", "ReferencePanel": 0.7, "GWAS": 0.3, "eQTL": -9},
        ],
        "e2e_freq_ref_mix",
    )
    if "16 SNPs are included after allele check." not in result.stdout:
        raise AssertionError("e2e_freq_ref_mix: expected all 16 harmonized SNPs before frequency check")

    # 6. SMR --bld ldInfo allele_check: MAF (off), freq-check fail in both flipped arms, and fail_allele.
    case_dir = fresh_dir(suite_dir / "bld_allele_freq_qc")
    out = case_dir / "out"
    result = run_in_dir(
        binary,
        [
            "--bld", freq_in["ld_ref"], "--gwas-summary", freq_in["bld_gwas"],
            "--beqtl-summary", freq_in["bld_es"], "--out", out,
        ],
        log_dir / "bld_allele_freq_qc.log",
        case_dir,
    )
    if (
        "Total 16 SNPs in common, among which 1 failed in allele check and 2 failed in frequency check."
        not in result.stdout
    ):
        raise AssertionError("bld_allele_freq_qc: unexpected common/allele/freq failure summary")
    if "13 SNPs are finally included." not in result.stdout:
        raise AssertionError("bld_allele_freq_qc: expected 13 surviving SNPs after allele/freq checks")
    bld_rows = read_table(out.with_suffix(".smr"))[1]
    if any(r["topSNP"] in freq_in["ld_excluded_ids"] for r in bld_rows):
        raise AssertionError("bld_allele_freq_qc: SNP failing allele/freq QC selected as topSNP")

    # 7. exclude_eqtl_single_probe: absent probe warns without changing output; present probe removes it.
    e2e_base_dir = fresh_dir(suite_dir / "e2e_exclude_probe_base")
    base_out = e2e_base_dir / "res"
    run_in_dir(
        binary,
        [
            "--heidi-off", "--beqtl-summary", freq_in["exp_plain"], "--beqtl-summary", freq_in["out_plain"],
            "--out", base_out,
        ],
        log_dir / "e2e_exclude_probe_base.log",
        e2e_base_dir,
    )

    e2e_miss_dir = fresh_dir(suite_dir / "e2e_exclude_missing_probe")
    miss_out = e2e_miss_dir / "res"
    miss_res = run_in_dir(
        binary,
        [
            "--heidi-off", "--beqtl-summary", freq_in["exp_plain"], "--beqtl-summary", freq_in["out_plain"],
            "--exclude-single-exposure-probe", "NO_SUCH_EXP", "--exclude-single-outcome-probe", "NO_SUCH_OUT",
            "--out", miss_out,
        ],
        log_dir / "e2e_exclude_missing_probe.log",
        e2e_miss_dir,
    )
    for prb in ("NO_SUCH_EXP", "NO_SUCH_OUT"):
        warning = f"WARNING: Can't find probe {prb} in the dataset. Nothing to exclude."
        if warning not in miss_res.stdout:
            raise AssertionError(f"e2e_exclude_missing_probe: missing warning {warning!r}")
    if miss_out.with_suffix(".smr").read_bytes() != base_out.with_suffix(".smr").read_bytes():
        raise AssertionError("Excluding nonexistent probes must leave .smr results byte-identical")

    e2e_hit_dir = fresh_dir(suite_dir / "e2e_exclude_present_probe")
    hit_out = e2e_hit_dir / "res"
    hit_res = run_in_dir(
        binary,
        [
            "--heidi-off", "--beqtl-summary", freq_in["exp_plain"], "--beqtl-summary", freq_in["out_plain"],
            "--exclude-single-exposure-probe", "EXP2", "--exclude-single-outcome-probe", "OUT1",
            "--out", hit_out,
        ],
        log_dir / "e2e_exclude_present_probe.log",
        e2e_hit_dir,
    )
    for prb in ("EXP2", "OUT1"):
        if f"{prb} is excluded from the dataset." not in hit_res.stdout:
            raise AssertionError(f"e2e_exclude_present_probe: missing exclusion message for {prb}")
    hit_rows = read_table(hit_out.with_suffix(".smr"))[1]
    if {r["Expo_ID"] for r in hit_rows} != {"EXP1"} or {r["Outco_ID"] for r in hit_rows} != {"OUT2"}:
        raise AssertionError("Single-probe exclusion removed the wrong exposure/outcome probes")


def run_suite(binary, fixtures, suite_dir, log_dir):
    suite_dir = fresh_dir(suite_dir)
    log_dir = fresh_dir(log_dir)
    fx = fixtures

    # 1. --recode on dense and full sparse BESDs, compared to source BESD cells.
    recode_raws = {}
    for label, source in (("recode_dense", fx["main_dense"]), ("recode_sparse", fx["main_sparse"])):
        case_dir = fresh_dir(suite_dir / label)
        out = case_dir / "recode"
        result = run_in_dir(
            binary,
            ["--beqtl-summary", source, "--recode", "--out", out],
            log_dir / f"{label}.log",
            case_dir,
        )
        raw_path = out.with_suffix(".raw")
        rows = check_raw(raw_path, source, label)
        if f"Extracted results of {len(rows)} items" not in result.stdout:
            raise AssertionError(f"{label}: stdout extracted-item count mismatch")
        recode_raws[label] = raw_path
    if recode_raws["recode_dense"].read_bytes() != recode_raws["recode_sparse"].read_bytes():
        raise AssertionError("--recode .raw differs between dense and sparse inputs of the same dataset")

    # 2. --add-n / --show-n roundtrip and byte-level sample-size slot isolation.
    addn_opts = sparse_selection_options(cis_kb=100, trans_kb=30, trans_p=1e-6, other_p=1e-4, addn=4321)
    case_dir = fresh_dir(suite_dir / "addn_roundtrip")
    sp1 = case_dir / "sp1"
    make_sparse_and_check(binary, "addn_sp1", fx["main_dense"], sp1, addn_opts, case_dir, log_dir)
    show_n(binary, "addn_show_4321", sp1, 4321, case_dir, log_dir)

    sp2_opts = dict(addn_opts, addn=-9)
    sp2 = case_dir / "sp2_roundtrip"
    make_sparse_and_check(binary, "addn_sp2_roundtrip", sp1, sp2, sp2_opts, case_dir, log_dir)
    show_n(binary, "addn_show_preserved", sp2, 4321, case_dir, log_dir)
    for suffix in (".besd", ".esi", ".epi", ".summary"):
        if sp1.with_suffix(suffix).read_bytes() != sp2.with_suffix(suffix).read_bytes():
            raise AssertionError(f"--add-n roundtrip changed {suffix} bytes")

    sp_no = case_dir / "sp_no_addn"
    make_sparse_and_check(binary, "addn_sp_no", fx["main_dense"], sp_no, sp2_opts, case_dir, log_dir)
    show_n(binary, "show_missing_original", fx["main_dense"], -9, case_dir, log_dir)
    b1 = sp1.with_suffix(".besd").read_bytes()
    b0 = sp_no.with_suffix(".besd").read_bytes()
    if len(b1) != len(b0):
        raise AssertionError("--add-n changed BESD size")
    diff_offsets = {i for i in range(len(b1)) if b1[i] != b0[i]}
    if not diff_offsets or not diff_offsets.issubset({4, 5, 6, 7}):
        raise AssertionError(f"--add-n altered bytes outside sample-size slot: {sorted(diff_offsets)[:20]}")
    show_n(binary, "show_missing_control", sp_no, -9, case_dir, log_dir)

    sp_override = case_dir / "sp_override"
    make_sparse_and_check(
        binary,
        "addn_override",
        sp1,
        sp_override,
        dict(sp2_opts, addn=5432),
        case_dir,
        log_dir,
    )
    show_n(binary, "show_override_5432", sp_override, 5432, case_dir, log_dir)

    # 3. Bare --make-besd on a BESD prefix -> sparse_besd route (dense and sparse inputs).
    conv_opts = sparse_selection_options(cis_kb=120, trans_kb=40, trans_p=1e-5, other_p=2e-4)
    conv_outputs = []
    for label, source in (
        ("sparse_besd_from_dense", fx["main_dense"]),
        ("sparse_besd_from_sparse", fx["main_sparse"]),
    ):
        case_dir = fresh_dir(suite_dir / label)
        out = case_dir / "sparse_out"
        make_sparse_and_check(binary, label, source, out, conv_opts, case_dir, log_dir)
        conv_outputs.append(out)
    for suffix in (".besd", ".esi", ".epi", ".summary"):
        if conv_outputs[0].with_suffix(suffix).read_bytes() != conv_outputs[1].with_suffix(suffix).read_bytes():
            raise AssertionError(f"sparse_besd dense-input and sparse-input conversions differ in {suffix}")

    # Default-threshold sparse_besd with no window/p flags at all.
    case_dir = fresh_dir(suite_dir / "sparse_besd_defaults")
    default_out = case_dir / "defaults"
    run_in_dir(
        binary,
        ["--beqtl-summary", fx["main_dense"], "--make-besd", "--out", default_out],
        log_dir / "sparse_besd_defaults.log",
        case_dir,
    )
    check_sparse_besd(default_out, expected_sparse_result(fx["main_dense"], sparse_selection_options()), "sparse_besd_defaults")

    # 4. In-place frequency / EPI / ESI updates on private copies only.
    run_update_freq(binary, suite_dir / "update_freq", fx["main_dense"], log_dir, "update_freq")
    run_update_epi(binary, suite_dir / "update_epi", fx["main_dense"], log_dir, "update_epi")
    run_update_esi(binary, suite_dir / "update_esi", fx["main_dense"], log_dir, "update_esi")
    run_update_both(binary, suite_dir / "update_both", fx["main_dense"], log_dir, "update_both")

    # 5. --descriptive-cis with --peqtl-cis and --descriptive-trans with --peqtl-trans.
    cis_paths = []
    cis_probe_sets = []
    for label, source, cis_kb, threshold in (
        ("cis_strict", fx["main_dense"], 100, 1e-4),
        ("cis_mid", fx["main_dense"], 100, 1e-2),
        ("cis_loose", fx["main_dense"], 100, 5e-2),
        ("cis_w60", fx["main_dense"], 60, 0.05),
        ("cis_sparse", fx["main_sparse"], 100, 1e-2),
    ):
        case_dir = fresh_dir(suite_dir / label)
        path, rows = run_descriptive_cis(binary, source, cis_kb, threshold, case_dir / "out", case_dir, log_dir, label)
        cis_paths.append(path)
        cis_probe_sets.append({row["Probe"] for row in rows})
        if not rows:
            raise AssertionError(f"{label}: expected non-empty cis summary")

    if [len(s) for s in cis_probe_sets[:3]] != [2, 3, 4]:
        raise AssertionError(f"--peqtl-cis probe counts { [len(s) for s in cis_probe_sets[:3]] } != [2, 3, 4]")
    if not (cis_probe_sets[0] < cis_probe_sets[1] < cis_probe_sets[2]):
        raise AssertionError("--peqtl-cis thresholds did not produce nested probe sets")
    if cis_paths[1].read_bytes() != cis_paths[4].read_bytes():
        raise AssertionError("--descriptive-cis output differs between dense and sparse BESD inputs")

    trans_specs = [
        ("trans_t1", fx["main_dense"], 100, 30, 1e-6, True),
        ("trans_t2", fx["main_dense"], 100, 30, 1e-5, True),
        ("trans_sparse", fx["main_sparse"], 100, 30, 1e-6, True),
        ("trans_default_cis", fx["main_dense"], 5000, 50, 1e-4, False),
    ]
    trans_paths = {}
    t1_rows = []
    for label, source, cis_kb, trans_kb, trans_thres, pass_cis in trans_specs:
        case_dir = fresh_dir(suite_dir / label)
        path, rows = run_descriptive_trans(
            binary, source, cis_kb, trans_kb, trans_thres, case_dir / "out", case_dir, log_dir, label, pass_cis_wind=pass_cis
        )
        trans_paths[label] = path
        if label == "trans_t1":
            t1_rows = rows
    t1_path = trans_paths["trans_t1"]
    t2_path = trans_paths["trans_t2"]
    ts_path = trans_paths["trans_sparse"]
    if not t1_rows or all(row["Trans_left"] == row["Trans_right"] for row in t1_rows):
        raise AssertionError("--descriptive-trans fixture should produce non-empty bounded trans regions")
    if t1_path.read_bytes() == t2_path.read_bytes():
        raise AssertionError("--peqtl-trans thresholds produced identical trans summaries")
    if t1_path.read_bytes() != ts_path.read_bytes():
        raise AssertionError("--descriptive-trans differs between dense and sparse BESD inputs")

    # 6. sparse_besd filters: --extract-snp-p, --exclude-snp-p, --extract-cis.
    filter_base_opts = sparse_selection_options(cis_kb=100, trans_kb=30, trans_p=1e-4, other_p=0.01)
    case_dir = fresh_dir(suite_dir / "filter_base")
    base_out = case_dir / "out"
    make_sparse_and_check(binary, "filter_base", fx["main_dense"], base_out, filter_base_opts, case_dir, log_dir)

    case_dir = fresh_dir(suite_dir / "pin_loose")
    loose_exp = make_sparse_and_check(
        binary, "pin_loose", fx["main_dense"], case_dir / "out",
        dict(filter_base_opts, pinsnp=0.02), case_dir, log_dir,
    )
    case_dir = fresh_dir(suite_dir / "pin_strict")
    strict_exp = make_sparse_and_check(
        binary, "pin_strict", fx["main_dense"], case_dir / "out",
        dict(filter_base_opts, pinsnp=0.0005), case_dir, log_dir,
    )
    loose_keys, strict_keys = set(loose_exp["cells"]), set(strict_exp["cells"])
    if not strict_keys or not strict_keys < loose_keys:
        raise AssertionError("--extract-snp-p strict threshold did not yield a strict non-empty subset")

    case_dir = fresh_dir(suite_dir / "exclude_p")
    excl_exp = make_sparse_and_check(
        binary, "exclude_p", fx["main_dense"], case_dir / "out",
        dict(filter_base_opts, pexsnp=0.02), case_dir, log_dir,
    )
    source_besd = read_besd(fx["main_dense"])
    esi_models = read_esi(fx["main_dense"].with_suffix(".esi"))
    epi_ids = [r[1] for r in read_table(fx["main_dense"].with_suffix(".epi"), header=False)[1]]
    esi_index_by_id = {s["id"]: index for index, s in enumerate(esi_models)}
    for probe_id, snp_id in excl_exp["cells"]:
        pi = epi_ids.index(probe_id)
        beta, se = source_besd["cells"][pi, esi_index_by_id[snp_id]]
        if normal_p(beta / se) < 0.02:
            raise AssertionError(f"--exclude-snp-p retained cell {probe_id}/{snp_id} with p < 0.02")
    if not set(excl_exp["cells"]) < set(parse_actual_cells_by_name(fx["main_dense"])):
        raise AssertionError("--exclude-snp-p did not remove any significant cells")

    case_dir = fresh_dir(suite_dir / "band_p")
    band_opts = dict(filter_base_opts, pinsnp=0.01, pexsnp=0.001)
    make_sparse_and_check(binary, "band_p", fx["main_dense"], case_dir / "out", band_opts, case_dir, log_dir)

    cis_only_opts = sparse_selection_options(cis_kb=100, trans_kb=30, trans_p=0.01, other_p=0.05, extract_cis=True)
    case_dir = fresh_dir(suite_dir / "extract_cis")
    cis_only_exp = make_sparse_and_check(binary, "extract_cis", fx["main_dense"], case_dir / "out", cis_only_opts, case_dir, log_dir)
    case_dir = fresh_dir(suite_dir / "no_extract_cis")
    permissive_exp = make_sparse_and_check(
        binary, "no_extract_cis", fx["main_dense"], case_dir / "out", dict(cis_only_opts, extract_cis=False), case_dir, log_dir
    )
    cis_keys, perm_keys = set(cis_only_exp["cells"]), set(permissive_exp["cells"])
    if not cis_keys < perm_keys:
        raise AssertionError("--extract-cis did not produce a strict subset of permissive trans/rest selection")
    if not any(line.endswith("\t<>\t()") for line in [l for l in cis_only_exp["summary_lines"] if l.startswith("{")]):
        raise AssertionError("--extract-cis summary did not record empty trans/other regions")

    # 7. --rm-technical / --p-technical.
    tech_case = fresh_dir(suite_dir / "tech_shared_inputs")
    hybrid_file = tech_case / "hybrid.regions.txt"
    write_lines(
        hybrid_file,
        [
            "1\tP_A\t950000\t1050000",
            "1\tP_C\t4950000\t5050000",
        ],
    )
    tech_base_opts = sparse_selection_options(cis_kb=100, trans_kb=30, trans_p=1e-4, other_p=0.01)

    # Copy hybrid file into each case directory so cases are self-contained and deterministic.
    for label, ptech, extract_cis in (
        ("tech_on", 1e-4, False),
        ("tech_ptech_tight", 1e-40, False),
        ("tech_plus_cis", 1e-4, True),
    ):
        case_dir = fresh_dir(suite_dir / label)
        local_hybrid = case_dir / "hybrid.regions.txt"
        shutil.copy2(hybrid_file, local_hybrid)
        opts = dict(tech_base_opts, hybrid={"P_A": (950000, 1050000), "P_C": (4950000, 5050000)}, hybrid_file=local_hybrid, ptech=ptech, extract_cis=extract_cis)
        out = case_dir / "out"
        expected = make_sparse_and_check(binary, label, fx["main_dense"], out, opts, case_dir, log_dir)
        if label == "tech_on":
            tech_probes = {probe["id"] for probe, _ in expected["tech_rows"]}
            if tech_probes != {"P_A"} or len(expected["tech_rows"]) < 5:
                raise AssertionError(f"tech_on expected technical rows only for P_A, got {tech_probes} ({len(expected['tech_rows'])})")
        elif label == "tech_ptech_tight":
            tech_lines = (out.parent / (out.name + ".technical_eQTL.txt")).read_text(encoding="utf-8").splitlines()
            if tech_lines != ["\t".join(TECH_HEADER)]:
                raise AssertionError("tech_ptech_tight should write a header-only technical file")

    tech_tight_besd = (suite_dir / "tech_ptech_tight" / "out.besd").read_bytes()
    case_dir = fresh_dir(suite_dir / "tech_off_baseline")
    baseline_opts = dict(tech_base_opts, extract_cis=False)
    make_sparse_and_check(binary, "tech_off_baseline", fx["main_dense"], case_dir / "out", baseline_opts, case_dir, log_dir)
    if tech_tight_besd != (case_dir / "out.besd").read_bytes():
        raise AssertionError("--rm-technical with non-triggering --p-technical changed BESD output")

    tech_cis_cells = parse_actual_cells_by_name(suite_dir / "tech_plus_cis" / "out.besd")
    if any(probe_id == "P_A" for probe_id, _ in tech_cis_cells) or not tech_cis_cells:
        raise AssertionError("--rm-technical with --extract-cis should remove all P_A cells and keep other probes")

    # 8. --beqtl-qc / --z-thresh on controlled dense and sparse fixtures.
    qc_z4_opts = sparse_selection_options(cis_kb=100, trans_kb=30, trans_p=0, other_p=0, extract_cis=True, qc=(1, 4, True), addn=500)
    qc_z4_dense_dir = fresh_dir(suite_dir / "qc_z4_dense")
    qc_z4_dense_exp = make_sparse_and_check(binary, "qc_z4_dense", fx["qc_dense"], qc_z4_dense_dir / "out", qc_z4_opts, qc_z4_dense_dir, log_dir)
    qc_z4_sparse_dir = fresh_dir(suite_dir / "qc_z4_sparse")
    make_sparse_and_check(binary, "qc_z4_sparse", fx["qc_sparse"], qc_z4_sparse_dir / "out", qc_z4_opts, qc_z4_sparse_dir, log_dir)
    for suffix in (".besd", ".qc.summary", ".outlier"):
        if (qc_z4_dense_dir / f"out{suffix}").read_bytes() != (qc_z4_sparse_dir / f"out{suffix}").read_bytes():
            raise AssertionError(f"--beqtl-qc outputs differ between dense and sparse inputs ({suffix})")

    if [stats["rmnum"] for _, stats in qc_z4_dense_exp["qc_summary"]] != [2, 2]:
        raise AssertionError("QC method 1 z-thresh 4 should remove exactly 2 SNPs per probe")
    outlier_ids_z4 = {item["id"] for _, item in qc_z4_dense_exp["qc_outliers"]}
    if "q0_40" in outlier_ids_z4 or any("q0_40" in key for key in qc_z4_dense_exp["cells"]):
        raise AssertionError("NA-frequency SNP was not excluded before QC")

    qc_z50_opts = dict(qc_z4_opts, qc=(1, 50, True))
    qc_z50_dir = fresh_dir(suite_dir / "qc_z50")
    qc_z50_exp = make_sparse_and_check(binary, "qc_z50", fx["qc_dense"], qc_z50_dir / "out", qc_z50_opts, qc_z50_dir, log_dir)
    if [stats["rmnum"] for _, stats in qc_z50_exp["qc_summary"]] != [1, 1]:
        raise AssertionError("--z-thresh 50 should only remove low outliers via the fixed |z| > 3 lower cutoff")

    z4_cells = parse_actual_cells_by_name(qc_z4_dense_dir / "out.besd")
    z50_cells = parse_actual_cells_by_name(qc_z50_dir / "out.besd")
    outlier_ids_z50 = {item["id"] for _, item in qc_z50_exp["qc_outliers"]}
    high_outliers = outlier_ids_z4 - outlier_ids_z50
    if len(high_outliers) != 2 or not outlier_ids_z50.issubset(outlier_ids_z4):
        raise AssertionError(f"Unexpected high-outlier difference between z-thresh 4 and 50: {high_outliers}")
    for high_id in high_outliers:
        if any(snp_id == high_id for _, snp_id in z4_cells):
            raise AssertionError(f"High outlier {high_id} survived --z-thresh 4")
        if not any(snp_id == high_id for _, snp_id in z50_cells):
            raise AssertionError(f"High outlier {high_id} did not survive --z-thresh 50")

    # Default z-thresh (no --z-thresh flag) must equal explicit --z-thresh 3.
    qc_z3_dir = fresh_dir(suite_dir / "qc_z3_explicit")
    make_sparse_and_check(
        binary, "qc_z3_explicit", fx["qc_dense"], qc_z3_dir / "out",
        dict(qc_z4_opts, qc=(1, 3, True)), qc_z3_dir, log_dir,
    )
    qc_default_dir = fresh_dir(suite_dir / "qc_z3_default")
    make_sparse_and_check(
        binary, "qc_z3_default", fx["qc_dense"], qc_default_dir / "out",
        dict(qc_z4_opts, qc=(1, 3, False)), qc_default_dir, log_dir,
    )
    for suffix in (".besd", ".qc.summary", ".outlier"):
        if (qc_z3_dir / f"out{suffix}").read_bytes() != (qc_default_dir / f"out{suffix}").read_bytes():
            raise AssertionError(f"Default --z-thresh differs from explicit 3 ({suffix})")

    # Method 0 ignores z-thresh and removes the two lowest-estn SNPs for small probe SNP counts.
    qc0_dir = fresh_dir(suite_dir / "qc_method0")
    qc0_exp = make_sparse_and_check(
        binary, "qc_method0", fx["qc_dense"], qc0_dir / "out",
        sparse_selection_options(cis_kb=100, trans_kb=30, trans_p=0, other_p=0, extract_cis=True, qc=(0, 99, True), addn=500),
        qc0_dir, log_dir,
    )
    if [stats["rmnum"] for _, stats in qc0_exp["qc_summary"]] != [2, 2] or len(qc0_exp["qc_outliers"]) != 4:
        raise AssertionError("QC method 0 small-sample expectation mismatch")

    # qc() keeps the input order of SNPs tied on estimated sample size, so method 0 cuts
    # exactly the first two of three bit-identical low cells per probe, in (chr, bp) order.
    qc0_tied_dir = fresh_dir(suite_dir / "qc_method0_tied_estn")
    qc0_tied_exp = make_sparse_and_check(
        binary, "qc_method0_tied_estn", fx["qc_tied_dense"], qc0_tied_dir / "out",
        sparse_selection_options(cis_kb=100, trans_kb=30, trans_p=0, other_p=0, extract_cis=True, qc=(0, 99, True), addn=500),
        qc0_tied_dir, log_dir,
    )
    tied_cut = [(probe["id"], item["id"]) for probe, item in qc0_tied_exp["qc_outliers"]]
    if tied_cut != [("QP1", "q0_0"), ("QP1", "q0_1"), ("QP2", "q1_0"), ("QP2", "q1_1")]:
        raise AssertionError(f"Tied estn SNPs lost their input order at method 0's cut: {tied_cut}")

    # 9. Region extraction windows/chromosomes and allele/frequency QC overloads.
    run_region_and_freq_qc_scenarios(binary, fixtures, suite_dir, log_dir)

    return snapshot_tree(suite_dir)


def run_negative_checks(binary, fixtures, neg_dir, log_dir):
    neg_dir = fresh_dir(neg_dir)
    log_dir = fresh_dir(log_dir)
    fx = fixtures
    missing_prefix = neg_dir / "nonexistent_besd"

    # Private BESD copies and invalid reference files for in-place negative scenarios.
    neg_freq_prefix = neg_dir / "neg_freq_ds"
    copy_besd_triplet(fx["main_dense"], neg_freq_prefix)
    first_esi = read_esi(neg_freq_prefix.with_suffix(".esi"))[0]
    bad_frq = neg_dir / "invalid_value.frq"
    write_lines(bad_frq, [f"{first_esi['id']}\t{first_esi['a1']}\t{first_esi['a2']}\t1.5"])

    neg_epi_prefix = neg_dir / "neg_epi_ds"
    copy_besd_triplet(fx["main_dense"], neg_epi_prefix)
    bad_epi_ref = neg_dir / "short_rows.epi"
    write_lines(bad_epi_ref, ["1\tP_A\t0"])

    neg_esi_prefix = neg_dir / "neg_esi_ds"
    copy_besd_triplet(fx["main_dense"], neg_esi_prefix)
    bad_esi_ref = neg_dir / "short_rows.esi"
    write_lines(bad_esi_ref, ["1\trs_bad\t0\t100"])

    qc_region_neg = build_region_qc_inputs(neg_dir / "qc_region_inputs")
    qc_freq_neg = build_freq_qc_inputs(neg_dir / "qc_freq_inputs")
    neg_eqtl = qc_region_neg["eqtl"]

    # (name, args, required diagnostic); every case expects exit code 1.
    cases = [
        (
            "qc_mad_unimplemented",
            ["--beqtl-summary", fx["qc_dense"], "--make-besd", "--beqtl-qc", "2", "--out", neg_dir / "mad_out"],
            "MAD method is comming soon.",
        ),
        (
            "pin_less_than_pex",
            [
                "--beqtl-summary", fx["main_dense"], "--make-besd",
                "--extract-snp-p", "0.001", "--exclude-snp-p", "0.01",
                "--out", neg_dir / "pin_pex_out",
            ],
            "should be larger than",
        ),
        (
            "qc_bad_method",
            ["--beqtl-summary", fx["qc_dense"], "--make-besd", "--beqtl-qc", "3", "--out", neg_dir / "qc3_out"],
            "--beqtl-qc should be 0,1 or 2.",
        ),
        (
            "z_thresh_negative",
            ["--beqtl-summary", fx["qc_dense"], "--make-besd", "--beqtl-qc", "1", "--z-thresh", "-1", "--out", neg_dir / "zneg_out"],
            "--z-thresh should be positive.",
        ),
        (
            "peqtl_cis_out_of_range",
            ["--beqtl-summary", fx["main_dense"], "--descriptive-cis", "--peqtl-cis", "1.5", "--out", neg_dir / "pcis_out"],
            "--peqtl-cis should be within the range from 0 to 1.",
        ),
        (
            "p_technical_out_of_range",
            ["--beqtl-summary", fx["main_dense"], "--make-besd", "--p-technical", "1.2", "--out", neg_dir / "ptech_out"],
            "--p-technical should be within the range from 0 to 1.",
        ),
        (
            "recode_missing_input",
            ["--beqtl-summary", missing_prefix, "--recode", "--out", neg_dir / "recode_neg_out"],
            "can not open the file",
        ),
        (
            "addn_negative_value",
            ["--beqtl-summary", fx["main_dense"], "--make-besd", "--add-n", "-1", "--out", neg_dir / "addn_neg_out"],
            "Error: --add-n should be over 0.",
        ),
        (
            "show_n_missing_besd_file",
            ["--beqtl-summary", missing_prefix, "--show-n"],
            "Couldn't open file",
        ),
        (
            "update_freq_bad_frequency_value",
            ["--beqtl-summary", neg_freq_prefix, "--update-freq", bad_frq],
            "frequency should be between (0 , 1)",
        ),
        (
            "update_epi_too_few_columns",
            ["--beqtl-summary", neg_epi_prefix, "--update-epi", bad_epi_ref],
            "has less than 6 items.",
        ),
        (
            "update_esi_too_few_columns",
            ["--beqtl-summary", neg_esi_prefix, "--update-esi", bad_esi_ref],
            "has less than 6 items.",
        ),
        (
            "descriptive_cis_missing_input",
            ["--beqtl-summary", missing_prefix, "--descriptive-cis", "--out", neg_dir / "dcis_neg_out"],
            "can not open the file",
        ),
        (
            "descriptive_trans_missing_input",
            ["--beqtl-summary", missing_prefix, "--descriptive-trans", "--out", neg_dir / "dtrans_neg_out"],
            "can not open the file",
        ),
        (
            "peqtl_trans_out_of_range",
            ["--beqtl-summary", fx["main_dense"], "--descriptive-trans", "--peqtl-trans", "-0.1", "--out", neg_dir / "ptrans_out"],
            "--peqtl-trans should be within the range from 0 to 1.",
        ),
        (
            "extract_snp_p_out_of_range",
            ["--beqtl-summary", fx["main_dense"], "--make-besd", "--extract-snp-p", "1.2", "--out", neg_dir / "pin_range_out"],
            "--extract-snp-p should be within the range from 0 to 1.",
        ),
        (
            "exclude_snp_p_out_of_range",
            ["--beqtl-summary", fx["main_dense"], "--make-besd", "--exclude-snp-p", "-0.1", "--out", neg_dir / "pex_range_out"],
            "--exclude-snp-p should be within the range from 0 to 1.",
        ),
        (
            "rm_technical_missing_region_file",
            [
                "--beqtl-summary", fx["main_dense"], "--make-besd",
                "--rm-technical", neg_dir / "missing_hybrid_regions.txt",
                "--out", neg_dir / "rmtech_neg_out",
            ],
            "open failed.",
        ),
        (
            "region_cis_probe_not_in_include",
            [
                "--query", "1", "--beqtl-summary", neg_eqtl, "--extract-probe", qc_region_neg["p2_list"],
                "--probe", "P1", "--cis-wind", "50", "--out", neg_dir / "cis_inc_miss",
            ],
            "ERROR: Can't find the probe P1. Please check.",
        ),
        (
            "region_cis_probe_unknown",
            [
                "--query", "1", "--beqtl-summary", neg_eqtl, "--extract-probe", qc_region_neg["p2_list"],
                "--probe", "P_UNKNOWN_CIS", "--cis-wind", "50", "--out", neg_dir / "cis_map_miss",
            ],
            "ERROR: Can't find the probe P_UNKNOWN_CIS. Please check.",
        ),
        (
            "region_from_snp_missing",
            [
                "--query", "1", "--beqtl-summary", neg_eqtl, "--from-snp", "rs_NOT_FROM",
                "--to-snp", "rs3", "--out", neg_dir / "from_snp_miss",
            ],
            "ERROR: Can't find the SNP rs_NOT_FROM in the dataset. Please check.",
        ),
        (
            "region_to_snp_missing",
            [
                "--query", "1", "--beqtl-summary", neg_eqtl, "--from-snp", "rs1",
                "--to-snp", "rs_NOT_TO", "--out", neg_dir / "to_snp_miss",
            ],
            "ERROR: Can't find the SNP rs_NOT_TO in the dataset. Please check.",
        ),
        (
            "region_single_probe_missing",
            ["--query", "1", "--beqtl-summary", neg_eqtl, "--probe", "NO_SINGLE_PRB", "--out", neg_dir / "prb_miss"],
            "ERROR: Can't find probe NO_SINGLE_PRB. Please check.",
        ),
        (
            "region_from_probe_missing",
            [
                "--query", "1", "--beqtl-summary", neg_eqtl, "--from-probe", "NO_FROM_PRB",
                "--to-probe", "P2", "--out", neg_dir / "from_prb_miss",
            ],
            "ERROR: Can't find SNP NO_FROM_PRB in the dataset. Please check.",
        ),
        (
            "region_to_probe_missing",
            [
                "--query", "1", "--beqtl-summary", neg_eqtl, "--from-probe", "P1",
                "--to-probe", "NO_TO_PRB", "--out", neg_dir / "to_prb_miss",
            ],
            "ERROR: Can't find SNP NO_TO_PRB in the dataset. Please check.",
        ),
        (
            # Both snp-probe flags run FileExist() during option parsing, so read_snpprblist's
            # own fopen-failure branch cannot be reached from the CLI.
            "snp_probe_list_missing_blocked_at_parse",
            [
                "--query", "1", "--beqtl-summary", neg_eqtl, "--extract-snp-probe",
                neg_dir / "missing_snp_probe_list.txt", "--out", neg_dir / "sp_list_miss",
            ],
            "Error: can not open the file",
        ),
        (
            "smr_freq_noref_all_fail",
            [
                "--heidi-off", "--gwas-summary", qc_freq_neg["gwas_hi"], "--beqtl-summary", qc_freq_neg["eqtl_lo"],
                "--diff-freq", "0.2", "--out", neg_dir / "smr_nf_allfail",
            ],
            "Error: No SNP passed Allele Frequency check",
        ),
        (
            "e2e_freq_noref_all_fail",
            [
                "--heidi-off", "--beqtl-summary", qc_freq_neg["eqtl_lo"], "--beqtl-summary", qc_freq_neg["eqtl_hi"],
                "--diff-freq", "0.2", "--out", neg_dir / "e2e_nf_allfail",
            ],
            "Error: No SNP passed Allele Frequency check",
        ),
        (
            "e2e_freq_bref_all_fail",
            [
                "--bfile", qc_freq_neg["bfile_mix"], "--beqtl-summary", qc_freq_neg["eqtl_lo"],
                "--beqtl-summary", qc_freq_neg["eqtl_hi"], "--diff-freq", "0.2",
                "--out", neg_dir / "e2e_bf_allfail",
            ],
            "Error: No SNP passed Allele Frequency check",
        ),
        (
            "smr_freq_prop_threshold_abort",
            [
                "--bfile", qc_freq_neg["bfile_mix"], "--gwas-summary", qc_freq_neg["gwas_mix"],
                "--beqtl-summary", qc_freq_neg["eqtl_mix"], "--diff-freq", "0.2", "--diff-freq-prop", "0.1",
                "--out", neg_dir / "smr_freq_abort",
            ],
            "ERROR: the analysis stopped because more than 10.00% of the SNPs were removed by the allele frequency difference check.",
        ),
    ]
    for name, args, diagnostic in cases:
        result = run_in_dir(
            binary,
            args,
            log_dir / f"{name}.log",
            neg_dir,
            expected_returncode=1,
        )
        combined = result.stdout + result.stderr
        if diagnostic not in combined:
            raise AssertionError(f"negative case {name}: missing diagnostic {diagnostic!r} in {combined[-800:]}")

    if (neg_dir / "pin_pex_out.besd").exists():
        raise AssertionError("pin < pex invalid combination wrote a BESD before exiting")

    for stem in ("cis_inc_miss", "cis_map_miss", "from_snp_miss", "to_snp_miss", "prb_miss", "from_prb_miss", "to_prb_miss"):
        if (neg_dir / f"{stem}.txt").exists():
            raise AssertionError(f"failed region selection unexpectedly wrote {stem}.txt")

    # Every common SNP failed the frequency check (hence paseid empty), recorded in the list before exit.
    all_snp_ids = {s["id"] for s in qc_region_neg["snps"]}
    for stem, header in (
        ("smr_nf_allfail", ["SNP", "Allele", "GWAS", "eQTL"]),
        ("e2e_nf_allfail", ["SNP", "Allele", "Outcome", "Exposure"]),
        ("e2e_bf_allfail", ["SNP", "Allele", "ReferencePanel", "GWAS", "eQTL"]),
    ):
        list_path = neg_dir / f"{stem}.snp_failed_freq_ck.list"
        raw_lines = list_path.read_text(encoding="utf-8").splitlines()
        if not raw_lines or raw_lines[0].split("\t") != header:
            raise AssertionError(f"{stem}: unexpected failed-freq header {raw_lines[:1]}")
        _, rows = read_table(list_path)
        if len(rows) != 16 or {r["SNP"] for r in rows} != all_snp_ids:
            raise AssertionError(f"{stem}: expected all 16 SNPs in failed-freq list, got {len(rows)}")
        if (neg_dir / f"{stem}.smr").exists():
            raise AssertionError(f"{stem}: SMR output written despite frequency-check failure")

    check_failed_freq_list(
        neg_dir / "smr_freq_abort.snp_failed_freq_ck.list",
        ["SNP", "Allele", "ReferencePanel", "GWAS", "eQTL"],
        [
            {"SNP": "rs0", "Allele": "A", "ReferencePanel": 0.5, "GWAS": -9, "eQTL": 0.2},
            {"SNP": "rs3", "Allele": "C", "ReferencePanel": 0.6, "GWAS": 0.3, "eQTL": -9},
        ],
        "smr_freq_prop_threshold_abort",
    )


def capture_known_issues(binary, fixtures, known_dir):
    """Run and preserve reproductions of existing non-CLI-fatal defects without encoding them as pass oracles."""
    known_dir = fresh_dir(known_dir)
    fx = fixtures
    findings = []

    # Issue 1: make_sparse_besd dense branch reads sample size into a local variable and drops it (ssck stays -9).
    issue1_dir = known_dir / "dense_to_sparse_sample_size"
    issue1_dir.mkdir(parents=True)
    dense_out = issue1_dir / "from_dense"
    sparse_out = issue1_dir / "from_sparse"
    common = ["--make-besd", "--extract-cis", "--cis-wind", "100", "--peqtl-trans", "0", "--peqtl-other", "0"]
    run_in_dir(binary, ["--beqtl-summary", fx["qc_dense"], *common, "--out", dense_out], issue1_dir / "from_dense.log", issue1_dir)
    run_in_dir(binary, ["--beqtl-summary", fx["qc_sparse"], *common, "--out", sparse_out], issue1_dir / "from_sparse.log", issue1_dir)
    from_dense_ss = besd_header(dense_out)[1]
    from_sparse_ss = besd_header(sparse_out)[1]
    dense_drop_reproduced = from_dense_ss != 500 and from_sparse_ss == 500
    (issue1_dir / "reproduce.sh").write_text(
        "#!/bin/sh\nset -eu\n"
        f"rerun={issue1_dir}/rerun\nmkdir -p \"$rerun\"\n"
        f"{binary} --beqtl-summary {fx['qc_dense']} {' '.join(common)} --out \"$rerun/from_dense\"\n"
        f"{binary} --beqtl-summary {fx['qc_sparse']} {' '.join(common)} --out \"$rerun/from_sparse\"\n",
        encoding="utf-8",
    )
    findings.append(
        {
            "id": "make_sparse_besd_dense_drops_sample_size_without_add_n",
            "expected_sample_size": 500,
            "actual_from_dense_sample_size": from_dense_ss,
            "actual_from_sparse_sample_size": from_sparse_ss,
            "reproduced": dense_drop_reproduced,
            "repro_dir": str(issue1_dir),
        }
    )

    if from_dense_ss != 500 or from_sparse_ss != 500:
        raise AssertionError(
            f"dense-to-sparse sample size was not preserved: dense={from_dense_ss}, sparse={from_sparse_ss}"
        )

    # Issue 2: passing <prefix>.bak.epi directly as --update-epi overwrites the backup before reading it.
    issue2_dir = known_dir / "epi_backup_self_overwrite"
    issue2_dir.mkdir(parents=True)
    prefix = issue2_dir / "ds"
    copy_besd_triplet(fx["main_dense"], prefix)
    orig_epi = prefix.with_suffix(".epi").read_bytes()
    rows0 = read_table(prefix.with_suffix(".epi"), header=False)[1][0]
    ref = issue2_dir / "change.epi"
    write_lines(ref, [f"4\t{rows0[1]}\t0\t{rows0[3]}\tCLOBBER_TEST\t+"])
    run_in_dir(binary, ["--beqtl-summary", prefix, "--update-epi", ref], issue2_dir / "first.log", issue2_dir)
    modified_epi = prefix.with_suffix(".epi").read_bytes()
    bak = Path(str(prefix) + ".bak.epi")
    run_in_dir(binary, ["--beqtl-summary", prefix, "--update-epi", bak], issue2_dir / "second.log", issue2_dir)
    if prefix.with_suffix(".epi").read_bytes() != orig_epi or bak.read_bytes() != modified_epi:
        raise AssertionError(
            "Direct .bak.epi restore did not preserve both generations: "
            "target must equal the original EPI and backup must equal the pre-restore EPI"
        )
    self_overwrite_reproduced = False
    rerun_prefix = issue2_dir / "rerun" / "ds"
    (issue2_dir / "reproduce.sh").write_text(
        "#!/bin/sh\nset -eu\n"
        f"mkdir -p {rerun_prefix.parent}\n"
        f"for ext in .besd .esi .epi; do cp {str(fx['main_dense']) + '$ext'} {str(rerun_prefix) + '$ext'}; done\n"
        f"{binary} --beqtl-summary {rerun_prefix} --update-epi {ref}\n"
        f"{binary} --beqtl-summary {rerun_prefix} --update-epi {Path(str(rerun_prefix) + '.bak.epi')}\n",
        encoding="utf-8",
    )
    findings.append(
        {
            "id": "update_epi_direct_bak_input_overwrites_backup_before_read",
            "reproduced": self_overwrite_reproduced,
            "repro_dir": str(issue2_dir),
        }
    )

    issue3_dir = known_dir / "esi_backup_self_overwrite"
    issue3_dir.mkdir(parents=True)
    esi_prefix = issue3_dir / "ds"
    copy_besd_triplet(fx["main_dense"], esi_prefix)
    orig_esi = esi_prefix.with_suffix(".esi").read_bytes()
    esi_row = read_table(esi_prefix.with_suffix(".esi"), header=False)[1][0]
    esi_ref = issue3_dir / "change.esi"
    write_lines(esi_ref, [f"4\t{esi_row[1]}\t0\t{esi_row[3]}\tT\tC\t0.4567"])
    run_in_dir(
        binary,
        ["--beqtl-summary", esi_prefix, "--update-esi", esi_ref],
        issue3_dir / "first.log",
        issue3_dir,
    )
    modified_esi = esi_prefix.with_suffix(".esi").read_bytes()
    esi_bak = Path(str(esi_prefix) + ".bak.esi")
    if esi_bak.read_bytes() != orig_esi:
        raise AssertionError("Initial update-esi backup does not match the original ESI")
    run_in_dir(
        binary,
        ["--beqtl-summary", esi_prefix, "--update-esi", esi_bak],
        issue3_dir / "second.log",
        issue3_dir,
    )
    if esi_prefix.with_suffix(".esi").read_bytes() != orig_esi or esi_bak.read_bytes() != modified_esi:
        raise AssertionError(
            "Direct .bak.esi restore did not preserve both generations: "
            "target must equal the original ESI and backup must equal the pre-restore ESI"
        )
    esi_rerun_prefix = issue3_dir / "rerun" / "ds"
    (issue3_dir / "reproduce.sh").write_text(
        "#!/bin/sh\nset -eu\n"
        f"mkdir -p {esi_rerun_prefix.parent}\n"
        f"for ext in .besd .esi .epi; do cp {str(fx['main_dense']) + '$ext'} {str(esi_rerun_prefix) + '$ext'}; done\n"
        f"{binary} --beqtl-summary {esi_rerun_prefix} --update-esi {esi_ref}\n"
        f"{binary} --beqtl-summary {esi_rerun_prefix} --update-esi {Path(str(esi_rerun_prefix) + '.bak.esi')}\n",
        encoding="utf-8",
    )
    findings.append(
        {
            "id": "update_esi_direct_bak_input_overwrites_backup_before_read",
            "reproduced": False,
            "repro_dir": str(issue3_dir),
        }
    )

    (known_dir / "known_issues.json").write_text(
        json.dumps(findings, indent=2) + "\n",
        encoding="utf-8",
    )
    return findings


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--smr", required=True, type=Path)
    parser.add_argument("--reference", type=Path, default=os.environ.get("SMR_REFERENCE_BINARY") or None)
    parser.add_argument("--work-dir", required=True, type=Path)
    args = parser.parse_args()

    work_dir = args.work_dir.resolve()
    work_dir.mkdir(parents=True, exist_ok=True)
    try:
        input_dir = fresh_dir(work_dir / "input")
        fixtures = build_input_fixtures(input_dir)
        input_snapshot = snapshot_tree(input_dir)

        binary = args.smr.resolve()
        candidate_artifacts = run_suite(
            binary, fixtures, work_dir / "candidate", work_dir / "logs_candidate"
        )
        run_negative_checks(
            binary, fixtures, work_dir / "negative", work_dir / "logs_negative"
        )
        known_findings = capture_known_issues(
            binary, fixtures, work_dir / "known_issues"
        )
        for finding in known_findings:
            if finding["reproduced"]:
                print(f"KNOWN ISSUE reproduced (repro preserved): {finding['id']}", file=sys.stderr)
        if snapshot_tree(input_dir) != input_snapshot:
            raise AssertionError("Candidate suite or negative checks modified shared input fixtures")

        reference_count = None
        if args.reference is not None:
            reference_artifacts = run_suite(
                args.reference.resolve(),
                fixtures,
                work_dir / "reference",
                work_dir / "logs_reference",
            )
            if set(candidate_artifacts) != set(reference_artifacts):
                only_cand = sorted(set(candidate_artifacts) - set(reference_artifacts))[:10]
                only_ref = sorted(set(reference_artifacts) - set(candidate_artifacts))[:10]
                raise AssertionError(
                    f"Candidate/reference artifact sets differ: only_candidate={only_cand}, only_reference={only_ref}"
                )
            for name in sorted(candidate_artifacts):
                if candidate_artifacts[name] != reference_artifacts[name]:
                    cand_bytes = candidate_artifacts[name]
                    ref_bytes = reference_artifacts[name]
                    first_diff = next(
                        (i for i in range(min(len(cand_bytes), len(ref_bytes))) if cand_bytes[i] != ref_bytes[i]),
                        min(len(cand_bytes), len(ref_bytes)),
                    )
                    raise AssertionError(
                        f"Candidate differs from reference binary in {name} "
                        f"(first byte diff at {first_diff}, sizes {len(cand_bytes)} vs {len(ref_bytes)})"
                    )
            reference_count = len(reference_artifacts)
            if snapshot_tree(input_dir) != input_snapshot:
                raise AssertionError("Reference suite modified shared input fixtures")
    except Exception as exc:
        print(f"Data-management regression FAILED (artifacts/logs preserved in {work_dir}): {exc}", file=sys.stderr)
        raise

    message = (
        f"SMR data-management regression passed ({len(candidate_artifacts)} byte-checked artifacts"
        + (f", reference byte-identical on {reference_count} artifacts" if reference_count is not None else "")
        + ")"
    )
    print(message)


if __name__ == "__main__":
    main()
