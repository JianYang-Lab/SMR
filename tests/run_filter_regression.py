#!/usr/bin/env python3
"""Synthetic regression tests for SMR filtering, region, and frequency-QC options.

Usage:
    python3 tests/run_filter_regression.py --smr build/Release/smr \
        --work-dir /tmp/opencode/smr-filter-regression \
        [--reference /path/to/reference/smr]

Positive scenarios assert exact ID sets, inclusive boundaries, output metadata,
and numerical values. With --reference (or SMR_REFERENCE_BINARY), every positive
scenario also runs the reference binary with the same argv in a sibling fresh
directory and compares all produced files byte-for-byte. Negative scenarios check
the expected nonzero exit code (1, or SMR's ERROR_EQTL_NO_DATA=99 for an empty
post-filter BESD cell set) plus stable diagnostic substrings on the candidate.

Covered routes and intentional contract notes (no production workarounds):
* --exclude-snp and --exclude-probe are verified on SMR (and exclusions on BLD
  query); BESD --query's lookup overload does not receive them, and two explicit
  characterization cases lock down their current no-op behavior there.
* --remove filters PLINK individuals. It is verified on --make-bld (kept sample
  count, recomputed LD) and SMR (top-SNP frequency over retained individuals).
* --snp-rm is routed to BLD --query and verified there.
* BLD query filters anchor SNPs, not both endpoints of every pair: each selected
  anchor emits its stored forward LD entries, and a single selected anchor also
  emits preceding same-chromosome entries strictly within ld-wind. The independent
  model below asserts those exact pairs and R values. --snp-chr is not passed to
  BLD query and one characterization case asserts that.
* --chr is an alias for chromosome selection in probe-kb intervals: the BP filter
  uses --probe-chr when present and otherwise --chr. Dense/sparse query and SMR
  positive cases verify the combined probe/SNP selection independently.
* SNP/probe selector mutual exclusions in esi_man/epi_man/ld_esi_man are soft
  warnings with priority order; --chr conflicts with --probe-chr/--snp-chr in BESD
  query are soft warnings that disable --chr. Both are tested as exact priority
  cases. Hard conflicts (missing range partners, cross-chromosome ranges,
  --target-snp with --extract-target-snp-probe, parser bounds, frequency-QC aborts)
  are negative tests.
"""

import argparse
import json
import math
import os
from pathlib import Path
import shutil
import struct
import sys


SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from run_regression import (  # noqa: E402
    DENSE_FILE_TYPE_3,
    GENERATOR,
    SPARSE_FILE_TYPE_3,
    assert_close,
    normal_p,
    read_besd,
    read_bld,
    read_epi,
    read_esi,
    read_table,
    run_command,
    validate_bld,
)


REQUIRED_FLAGS = {
    "--remove",
    "--keep",
    "--smr-wind",
    "--extract-snp",
    "--exclude-snp",
    "--extract-probe",
    "--exclude-probe",
    "--genes",
    "--chr",
    "--probe-chr",
    "--snp-chr",
    "--snp",
    "--from-snp",
    "--to-snp",
    "--from-probe",
    "--to-probe",
    "--gene",
    "--from-snp-kb",
    "--to-snp-kb",
    "--from-probe-kb",
    "--to-probe-kb",
    "--target-snp",
    "--snp-rm",
    "--heidi-max-m",
    "--maf",
    "--diff-freq",
    "--diff-freq-prop",
    "--disable-freq-ck",
}

# Scenario/kind pairs referenced by the regression.filters entries in the ledger.
# main() verifies that every entry actually executed with the same kind and flag.
LEDGER_CASES_BY_FLAG = {
    '--remove': [
        ('smr_remove_individuals', 'positive'),
        ('make_bld_remove_individuals', 'positive'),
        ('make_bld_remove_exclude_maf', 'positive'),
        ('parser_missing_value_remove', 'negative'),
    ],
    '--keep': [
        ('smr_keep_individuals', 'positive'),
        ('parser_missing_value_keep', 'negative'),
        ('smr_neg_keep_missing_file', 'negative'),
    ],
    '--smr-wind': [
        ('smr_wind_12kb', 'positive'),
    ],
    '--extract-snp': [
        ('query_dense_extract_snp', 'positive'),
        ('query_sparse_extract_snp', 'positive'),
        ('bld_query_extract_snp', 'positive'),
        ('smr_priority_extract_snp_over_snp', 'positive'),
        ('query_dense_priority_extract_snp_over_snp_from_kb', 'positive'),
        ('query_dense_neg_extract_snp_empty_selection', 'negative'),
        ('parser_missing_value_extract_snp', 'negative'),
    ],
    '--exclude-snp': [
        ('smr_exclude_snp', 'positive'),
        ('bld_query_exclude_snp', 'positive'),
        ('bld_query_extract_then_exclude', 'positive'),
        ('make_bld_remove_exclude_maf', 'positive'),
        ('query_dense_exclude_snp_noop_contract', 'positive'),
        ('query_sparse_exclude_snp_noop_contract', 'positive'),
        ('bld_query_neg_exclude_all_snps_empty', 'negative'),
        ('parser_missing_value_exclude_snp', 'negative'),
    ],
    '--extract-probe': [
        ('query_dense_extract_probe', 'positive'),
        ('query_sparse_extract_probe', 'positive'),
        ('smr_extract_probe', 'positive'),
        ('smr_extract_and_exclude_probe', 'positive'),
        ('query_dense_extract_probe_and_genes_intersect', 'positive'),
        ('parser_missing_value_extract_probe', 'negative'),
    ],
    '--exclude-probe': [
        ('smr_exclude_probe', 'positive'),
        ('smr_extract_and_exclude_probe', 'positive'),
        ('query_dense_exclude_probe_noop_contract', 'positive'),
        ('query_sparse_exclude_probe_noop_contract', 'positive'),
        ('parser_missing_value_exclude_probe', 'negative'),
    ],
    '--genes': [
        ('query_dense_genes_alias_and_direct', 'positive'),
        ('query_sparse_genes_alias_and_direct', 'positive'),
        ('smr_genes', 'positive'),
        ('query_dense_extract_probe_and_genes_intersect', 'positive'),
        ('query_dense_genes_over_gene_without_warning', 'positive'),
        ('parser_missing_value_genes', 'negative'),
    ],
    '--chr': [
        ('query_dense_chr_1', 'positive'),
        ('query_dense_chr_X', 'positive'),
        ('query_dense_snp_kb_with_chr_also_filters_probes', 'positive'),
        ('bld_query_chr_4', 'positive'),
        ('smr_chr_1', 'positive'),
        ('query_dense_chr_with_probe_kb', 'positive'),
        ('smr_chr_with_probe_kb', 'positive'),
        ('smr_neg_chr_1_snp_chr_4_disjoint_no_data', 'negative'),
        ('parser_missing_value_chr', 'negative'),
    ],
    '--probe-chr': [
        ('query_dense_probe_chr_2', 'positive'),
        ('query_sparse_probe_chr_2', 'positive'),
        ('query_dense_probe_kb_inclusive', 'positive'),
        ('smr_probe_and_snp_chr_1', 'positive'),
        ('query_dense_neg_probe_kb_missing_to', 'negative'),
        ('parser_missing_value_probe_chr', 'negative'),
    ],
    '--snp-chr': [
        ('query_dense_snp_chr_2', 'positive'),
        ('query_dense_snp_chr_X', 'positive'),
        ('query_dense_extract_snp_with_snp_chr', 'positive'),
        ('smr_probe_and_snp_chr_1', 'positive'),
        ('bld_query_snp_chr_context_noop_contract', 'positive'),
        ('query_dense_neg_snp_kb_missing_to', 'negative'),
        ('smr_neg_snp_chr_4_disjoint_from_probe_chr_no_data', 'negative'),
        ('smr_neg_chr_1_snp_chr_4_disjoint_no_data', 'negative'),
        ('parser_missing_value_snp_chr', 'negative'),
    ],
    '--snp': [
        ('query_dense_snp_single', 'positive'),
        ('bld_query_snp_single', 'positive'),
        ('smr_snp_single', 'positive'),
        ('query_dense_priority_snp_over_from_kb', 'positive'),
        ('query_dense_neg_snp_not_found', 'negative'),
        ('query_dense_neg_snp_wind_center_not_found', 'negative'),
        ('bld_query_neg_snp_not_found', 'negative'),
        ('parser_missing_value_snp', 'negative'),
    ],
    '--from-snp': [
        ('query_dense_from_to_snp_inclusive', 'positive'),
        ('query_dense_from_to_snp_reversed_swaps', 'positive'),
        ('bld_query_from_to_snp_inclusive', 'positive'),
        ('smr_from_to_snp', 'positive'),
        ('query_dense_neg_from_snp_missing_to', 'negative'),
        ('query_dense_neg_snp_range_cross_chr', 'negative'),
        ('bld_query_neg_from_missing_to', 'negative'),
        ('smr_neg_from_snp_missing_to', 'negative'),
        ('parser_missing_value_from_snp', 'negative'),
    ],
    '--to-snp': [
        ('query_dense_from_to_snp_inclusive', 'positive'),
        ('query_dense_from_to_snp_reversed_swaps', 'positive'),
        ('bld_query_from_to_snp_inclusive', 'positive'),
        ('smr_from_to_snp', 'positive'),
        ('query_dense_neg_snp_range_cross_chr', 'negative'),
        ('bld_query_neg_cross_chr_from_to', 'negative'),
        ('parser_missing_value_to_snp', 'negative'),
    ],
    '--from-probe': [
        ('query_dense_from_to_probe_inclusive', 'positive'),
        ('query_dense_from_to_probe_reversed_swaps', 'positive'),
        ('query_dense_priority_from_probe_over_kb_gene', 'positive'),
        ('query_dense_neg_from_probe_missing_to', 'negative'),
        ('query_dense_neg_probe_range_cross_chr', 'negative'),
        ('smr_neg_from_probe_missing_to', 'negative'),
        ('parser_missing_value_from_probe', 'negative'),
    ],
    '--to-probe': [
        ('query_dense_from_to_probe_inclusive', 'positive'),
        ('query_dense_from_to_probe_reversed_swaps', 'positive'),
        ('query_dense_neg_probe_range_cross_chr', 'negative'),
        ('parser_missing_value_to_probe', 'negative'),
    ],
    '--gene': [
        ('query_dense_gene_exact', 'positive'),
        ('query_dense_gene_exact_semicolon_gene_field', 'positive'),
        ('smr_gene', 'positive'),
        ('query_dense_priority_probe_kb_over_gene', 'positive'),
        ('query_dense_neg_gene_alias_not_exact_match', 'negative'),
        ('parser_missing_value_gene', 'negative'),
    ],
    '--from-snp-kb': [
        ('query_dense_snp_kb_inclusive', 'positive'),
        ('query_sparse_snp_kb_inclusive', 'positive'),
        ('query_dense_snp_kb_reversed_swaps', 'positive'),
        ('bld_query_from_to_snp_kb', 'positive'),
        ('smr_from_to_snp_kb_with_chr', 'positive'),
        ('query_dense_neg_snp_kb_missing_chr', 'negative'),
        ('query_dense_neg_snp_kb_missing_to', 'negative'),
        ('bld_query_neg_from_kb_missing_to', 'negative'),
        ('smr_neg_from_snp_kb_missing_chr', 'negative'),
        ('parser_negative_kb_from_snp_kb', 'negative'),
    ],
    '--to-snp-kb': [
        ('query_dense_snp_kb_inclusive', 'positive'),
        ('bld_query_from_to_snp_kb', 'positive'),
        ('smr_from_to_snp_kb_with_chr', 'positive'),
        ('query_dense_to_snp_kb_without_from_is_ignored', 'positive'),
        ('query_dense_neg_snp_kb_missing_chr', 'negative'),
        ('bld_query_neg_from_kb_snp_chr_ignored_missing_chr', 'negative'),
        ('parser_negative_kb_to_snp_kb', 'negative'),
    ],
    '--from-probe-kb': [
        ('query_dense_probe_kb_inclusive', 'positive'),
        ('query_sparse_probe_kb_inclusive', 'positive'),
        ('query_dense_probe_kb_reversed_swaps', 'positive'),
        ('query_dense_priority_probe_kb_over_gene', 'positive'),
        ('query_dense_neg_probe_kb_missing_chr', 'negative'),
        ('query_dense_neg_probe_kb_missing_to', 'negative'),
        ('query_dense_chr_with_probe_kb', 'positive'),
        ('parser_negative_kb_from_probe_kb', 'negative'),
    ],
    '--to-probe-kb': [
        ('query_dense_probe_kb_inclusive', 'positive'),
        ('query_dense_probe_kb_reversed_swaps', 'positive'),
        ('query_dense_to_probe_kb_without_from_is_ignored', 'positive'),
        ('query_dense_neg_probe_kb_missing_chr', 'negative'),
        ('query_dense_chr_with_probe_kb', 'positive'),
        ('parser_negative_kb_to_probe_kb', 'negative'),
    ],
    '--target-snp': [
        ('smr_target_snp', 'positive'),
        ('smr_target_snp_retained_by_extract_snp', 'positive'),
        ('smr_target_snp_dropped_by_extract_snp', 'positive'),
        ('smr_neg_target_snp_conflicts_extract_target_snp_probe', 'negative'),
        ('parser_missing_value_target_snp', 'negative'),
    ],
    '--snp-rm': [
        ('bld_query_snp_rm', 'positive'),
        ('bld_query_snp_rm_and_exclude_snp_compose', 'positive'),
        ('smr_snp_rm_context_noop_contract', 'positive'),
        ('parser_missing_value_snp_rm', 'negative'),
    ],
    '--heidi-max-m': [
        ('smr_heidi_max_m_5', 'positive'),
    ],
    '--maf': [
        ('make_bld_maf_exact_equality_boundary', 'positive'),
        ('make_bld_remove_exclude_maf', 'positive'),
        ('smr_maf_filter', 'positive'),
        ('parser_range_0_maf', 'negative'),
        ('parser_range_1_maf', 'negative'),
    ],
    '--diff-freq': [
        ('freq_qc_diff_freq_0_05_catches_small_shift', 'positive'),
        ('parser_range_2_diff_freq', 'negative'),
        ('parser_range_3_diff_freq', 'negative'),
    ],
    '--diff-freq-prop': [
        ('freq_qc_diff_freq_prop_exact_equality_boundary', 'positive'),
        ('freq_qc_explicit_prop_abort_below_exact_boundary', 'negative'),
        ('parser_range_4_diff_freq_prop', 'negative'),
        ('parser_range_5_diff_freq_prop', 'negative'),
    ],
    '--disable-freq-ck': [
        ('freq_qc_disable_freq_ck_main_branch', 'positive'),
        ('freq_qc_disable_freq_ck_heidi_off_branch', 'positive'),
    ],
    '--snp-wind': [
        ('query_dense_neg_snp_wind_missing_snp', 'negative'),
        ('query_dense_neg_snp_wind_center_not_found', 'negative'),
        ('query_sparse_neg_snp_wind_missing_snp', 'negative'),
    ],
    '--probe-wind': [
        ('query_dense_neg_probe_wind_missing_probe', 'negative'),
    ],
    '--extract-target-snp-probe': [
        ('smr_neg_target_snp_conflicts_extract_target_snp_probe', 'negative'),
        ('smr_neg_extract_target_snp_probe_conflicts_extract_snp_probe', 'negative'),
    ],
    '--extract-snp-probe': [
        ('smr_neg_extract_target_snp_probe_conflicts_extract_snp_probe', 'negative'),
    ],
}

CUSTOM_SNPS = [
    (1, "rsA0", 90000),
    (1, "rsA1", 100000),
    (1, "rsA2", 110000),
    (1, "rsA3", 120000),
    (1, "rsA4", 130000),
    (1, "rsA5", 140000),
    (1, "rsA6", 150000),
    (1, "rsA7", 160000),
    (1, "rsA8", 170000),
    (1, "rsA9", 180000),
    (2, "rsB0", 105000),
    (2, "rsB1", 120000),
    (2, "rsB2", 135000),
    (2, "rsB3", 150000),
    (23, "rsX0", 95000),
    (23, "rsX1", 120000),
    (23, "rsX2", 150000),
]

# (chr, probe_id, bp, gene, orientation)
CUSTOM_PROBES = [
    (1, "PRB_A0", 100000, "GENEA", "+"),
    (1, "PRB_A1", 120000, "GENEB;ALIASB", "-"),
    (1, "PRB_A2", 140000, "GENEC", "+"),
    (1, "PRB_A3", 160000, "GENED", "-"),
    (1, "PRB_A4", 180000, "GENEE", "+"),
    (2, "PRB_B0", 110000, "GENEF", "-"),
    (2, "PRB_B1", 150000, "GENEG", "+"),
    (23, "PRB_X0", 120000, "GENEX", "-"),
]

QUERY_HEADER = [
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

BLD_QUERY_HEADER = ["CHR_A", "BP_A", "SNP_A", "CHR_B", "BP_B", "SNP_B", "R"]


def f32(value):
    return struct.unpack("<f", struct.pack("<f", float(value)))[0]


def snapshot_files(directory):
    directory = Path(directory)
    return {
        path.relative_to(directory).as_posix(): path.read_bytes()
        for path in sorted(directory.rglob("*"))
        if path.is_file()
    }


def write_lines(path, lines):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("".join(line + "\n" for line in lines), encoding="utf-8")


def run_in_dir(binary, arguments, cwd, log_path, expected_returncode=0):
    cwd = Path(cwd).resolve()
    log_path = Path(log_path).resolve()
    previous = Path.cwd()
    try:
        os.chdir(cwd)
        return run_command(
            [str(Path(binary).resolve()), *[str(item) for item in arguments]],
            log_path,
            timeout=90,
            expected_returncode=expected_returncode,
        )
    finally:
        os.chdir(previous)


def build_custom_besd_data():
    cells = {}
    missing = {(0, 11), (5, 2)}
    for probe_index in range(len(CUSTOM_PROBES)):
        for snp_index in range(len(CUSTOM_SNPS)):
            if (probe_index, snp_index) in missing:
                continue
            se = 0.1 + 0.01 * probe_index + 0.003 * snp_index
            z = (1.0 if (probe_index + snp_index) % 2 == 0 else -1.0) * (
                1.2 + 0.2 * snp_index + 0.3 * probe_index
            )
            cells[probe_index, snp_index] = (f32(z * se), f32(se))
    freqs = [0.15 + 0.025 * (index % 8) for index in range(len(CUSTOM_SNPS))]
    return {"cells": cells, "freqs": freqs, "missing": missing}


def write_custom_besd(prefix, data, dense):
    prefix = Path(prefix)
    write_lines(
        prefix.with_suffix(".esi"),
        [
            f"{chrom}\t{snp_id}\t0\t{bp}\tA\tG\t{data['freqs'][index]:.12g}"
            for index, (chrom, snp_id, bp) in enumerate(CUSTOM_SNPS)
        ],
    )
    write_lines(
        prefix.with_suffix(".epi"),
        [f"{chrom}\t{probe_id}\t0\t{bp}\t{gene}\t{orientation}" for chrom, probe_id, bp, gene, orientation in CUSTOM_PROBES],
    )
    snp_count = len(CUSTOM_SNPS)
    probe_count = len(CUSTOM_PROBES)
    header = [DENSE_FILE_TYPE_3 if dense else SPARSE_FILE_TYPE_3, -9, snp_count, probe_count] + [-9] * 12
    buffer = bytearray(struct.pack("<16i", *header))
    if dense:
        for probe_index in range(probe_count):
            pairs = [data["cells"].get((probe_index, s), (0.0, -9.0)) for s in range(snp_count)]
            buffer += struct.pack(f"<{snp_count}f", *(pair[0] for pair in pairs))
            buffer += struct.pack(f"<{snp_count}f", *(pair[1] for pair in pairs))
    else:
        columns = [0] * (2 * probe_count + 1)
        row_ids = []
        values = []
        for probe_index in range(probe_count):
            items = [(s, data["cells"][probe_index, s]) for s in range(snp_count) if (probe_index, s) in data["cells"]]
            count = len(items)
            start = columns[2 * probe_index]
            columns[2 * probe_index + 1] = start + count
            columns[2 * probe_index + 2] = start + 2 * count
            row_ids.extend(snp_index for snp_index, _ in items)
            row_ids.extend(snp_index for snp_index, _ in items)
            values.extend(pair[0] for _, pair in items)
            values.extend(pair[1] for _, pair in items)
        buffer += struct.pack("<Q", len(values))
        buffer += struct.pack(f"<{len(columns)}Q", *columns)
        buffer += struct.pack(f"<{len(row_ids)}I", *row_ids)
        buffer += struct.pack(f"<{len(values)}f", *values)
    prefix.with_suffix(".besd").write_bytes(buffer)


def make_query_checker(data, probe_ids, snp_ids, label):
    expected_pairs = []
    for probe_index, (_, probe_id, _, _, _) in enumerate(CUSTOM_PROBES):
        if probe_id not in probe_ids:
            continue
        for snp_index, (_, snp_id, _) in enumerate(CUSTOM_SNPS):
            if snp_id in snp_ids and (probe_index, snp_index) in data["cells"]:
                expected_pairs.append((probe_id, snp_id, probe_index, snp_index))
    expected_key_list = [(item[0], item[1]) for item in expected_pairs]

    def check(cwd):
        path = Path(cwd) / "result.txt"
        if not path.is_file():
            raise AssertionError(f"{label}: missing {path}")
        header, rows = read_table(path)
        if header != QUERY_HEADER:
            raise AssertionError(f"{label}: unexpected header {header}")
        actual_keys = [(row["Probe"], row["SNP"]) for row in rows]
        if len(actual_keys) != len(set(actual_keys)):
            raise AssertionError(f"{label}: duplicate (Probe, SNP) pairs in output")
        if set(actual_keys) != set(expected_key_list) or actual_keys != expected_key_list:
            missing = sorted(set(expected_key_list) - set(actual_keys))[:10]
            extra = sorted(set(actual_keys) - set(expected_key_list))[:10]
            raise AssertionError(
                f"{label}: query pair mismatch (missing={missing}, extra={extra}, "
                f"order_matches={actual_keys == expected_key_list})"
            )
        snp_by_id = {snp_id: (index, chrom, bp) for index, (chrom, snp_id, bp) in enumerate(CUSTOM_SNPS)}
        probe_by_id = {
            probe_id: (index, chrom, bp, gene, orientation)
            for index, (chrom, probe_id, bp, gene, orientation) in enumerate(CUSTOM_PROBES)
        }
        for row in rows:
            snp_index, snp_chr, snp_bp = snp_by_id[row["SNP"]]
            probe_index, probe_chr, probe_bp, gene, orientation = probe_by_id[row["Probe"]]
            beta, se = data["cells"][probe_index, snp_index]
            tag = f"{label} {row['Probe']}/{row['SNP']}"
            if int(row["Chr"]) != snp_chr or int(row["BP"]) != snp_bp:
                raise AssertionError(f"{tag}: SNP position mismatch {row['Chr']}:{row['BP']}")
            if row["A1"] != "A" or row["A2"] != "G":
                raise AssertionError(f"{tag}: allele mismatch")
            if int(row["Probe_Chr"]) != probe_chr or int(row["Probe_bp"]) != probe_bp:
                raise AssertionError(f"{tag}: probe position mismatch")
            if row["Gene"] != gene or row["Orientation"] != orientation:
                raise AssertionError(f"{tag}: gene/orientation mismatch {row['Gene']}/{row['Orientation']}")
            assert_close(row["Freq"], data["freqs"][snp_index], f"{tag} Freq", rel_tol=2e-5, abs_tol=1e-6)
            assert_close(row["b"], beta, f"{tag} b", rel_tol=2e-5, abs_tol=1e-7)
            assert_close(row["SE"], se, f"{tag} SE", rel_tol=2e-5, abs_tol=1e-8)
            expected_p = math.erfc(abs(beta / se) / math.sqrt(2.0))
            assert_close(row["p"], expected_p, f"{tag} p", rel_tol=2e-4, abs_tol=1e-14)

    return check


class SmrOracle:
    """Independent top-SNP oracle over generator BESD, ESI, EPI and GWAS tables."""

    def __init__(self, besd_prefix, gwas_path):
        self.besd = read_besd(besd_prefix)
        self.esi = read_esi(str(besd_prefix) + ".esi")
        self.epi = read_epi(str(besd_prefix) + ".epi")
        _, gwas_rows = read_table(gwas_path)
        self.gwas = {row["SNP"]: row for row in gwas_rows}

    def expected_rows(self, allowed_snp_ids=None, probe_ids=None, removed_snp_ids=frozenset(), p_smr=5.0e-8, window_bp=2_000_000):
        expected = {}
        for probe_index, probe in enumerate(self.epi):
            if probe_ids is not None and probe["id"] not in probe_ids:
                continue
            candidates = []
            for snp_index, snp in enumerate(self.esi):
                if allowed_snp_ids is not None and snp["id"] not in allowed_snp_ids:
                    continue
                if snp["id"] in removed_snp_ids:
                    continue
                if snp["chr"] != probe["chr"] or abs(snp["bp"] - probe["bp"]) > window_bp:
                    continue
                pair = self.besd["cells"].get((probe_index, snp_index))
                if pair is None:
                    continue
                beta, se = pair
                candidates.append((snp["id"], beta, se, snp["bp"], snp["chr"]))
            if not candidates:
                continue
            # CommFunc::max_abs_id updates on cmp - val < 1e-6 (including slightly smaller near-ties).
            snp_id, beta, se, bp, chrom = candidates[0]
            cmp_value = abs(beta / se)
            for snp_id2, beta2, se2, bp2, chrom2 in candidates[1:]:
                value = abs(beta2 / se2)
                if cmp_value - value < 1e-6:
                    cmp_value = value
                    snp_id, beta, se, bp, chrom = snp_id2, beta2, se2, bp2, chrom2
            p_eqtl = math.erfc(abs(beta / se) / math.sqrt(2.0))
            if p_eqtl > p_smr:
                continue
            gwas_row = self.gwas[snp_id]
            expected[probe["id"]] = {
                "snp": snp_id,
                "bp": bp,
                "chr": chrom,
                "b_eQTL": beta,
                "se_eQTL": se,
                "b_GWAS": float(gwas_row["b"]),
                "se_GWAS": float(gwas_row["se"]),
            }
        return expected


def check_smr_math(rows, snp_field="topSNP"):
    for row in rows:
        b_gwas, se_gwas = float(row["b_GWAS"]), float(row["se_GWAS"])
        b_eqtl, se_eqtl = float(row["b_eQTL"]), float(row["se_eQTL"])
        b_smr = b_gwas / b_eqtl
        se_smr = math.sqrt((se_gwas * se_gwas * b_eqtl**2 + se_eqtl**2 * b_gwas**2) / b_eqtl**4)
        tag = f"{row['probeID']}/{row[snp_field]}"
        assert_close(row["b_SMR"], b_smr, f"{tag} b_SMR", rel_tol=3e-4, abs_tol=1e-6)
        assert_close(row["se_SMR"], se_smr, f"{tag} se_SMR", rel_tol=3e-4, abs_tol=1e-6)
        p_smr = normal_p(b_smr / se_smr)
        if p_smr > 1e-12:
            assert_close(row["p_SMR"], p_smr, f"{tag} p_SMR", rel_tol=3e-3, abs_tol=1e-12)


def make_smr_checker(oracle, expected, label, target_snp=None, check_baseline_lines=None):
    def check(cwd):
        path = Path(cwd) / "result.smr"
        if not path.is_file():
            raise AssertionError(f"{label}: missing {path}")
        lines = path.read_text(encoding="utf-8").splitlines()
        if not lines:
            raise AssertionError(f"{label}: empty .smr file")
        header = lines[0].split("\t")
        expected_snp_header = "targetSNP" if target_snp is not None else "topSNP"
        if not header or header[0] != "probeID" or header[4] != expected_snp_header:
            raise AssertionError(f"{label}: unexpected .smr header {header}")
        rows = [dict(zip(header, line.split("\t"))) for line in lines[1:] if line.strip()]
        snp_field = "targetSNP" if target_snp is not None else "topSNP"
        ids = [row["probeID"] for row in rows]
        if len(ids) != len(set(ids)) or set(ids) != set(expected):
            raise AssertionError(f"{label}: probe IDs {sorted(ids)} != expected {sorted(expected)}")
        for row in rows:
            item = expected[row["probeID"]]
            tag = f"{label} {row['probeID']}"
            expected_snp = target_snp if target_snp is not None else item["snp"]
            if row[snp_field] != expected_snp:
                raise AssertionError(f"{tag}: SNP {row[snp_field]} != {expected_snp}")
            if target_snp is not None and row["targetSNP"] != item["snp"]:
                raise AssertionError(f"{tag}: target row SNP {row['targetSNP']} != {item['snp']}")
            assert_close(row["b_GWAS"], item["b_GWAS"], f"{tag} b_GWAS", rel_tol=2e-4, abs_tol=1e-6)
            assert_close(row["se_GWAS"], item["se_GWAS"], f"{tag} se_GWAS", rel_tol=2e-4, abs_tol=1e-6)
            assert_close(row["b_eQTL"], item["b_eQTL"], f"{tag} b_eQTL", rel_tol=2e-4, abs_tol=1e-5)
            assert_close(row["se_eQTL"], item["se_eQTL"], f"{tag} se_eQTL", rel_tol=2e-4, abs_tol=1e-6)
        check_smr_math(rows, snp_field=snp_field)
        if check_baseline_lines is not None:
            by_id = {line.split("\t")[0]: line for line in lines[1:]}
            for probe_id in expected:
                if by_id[probe_id] != check_baseline_lines[probe_id]:
                    raise AssertionError(f"{label}: row for {probe_id} differs from baseline row")

    return check


class BldQueryModel:
    def __init__(self, bld_prefix):
        self.bld_prefix = Path(bld_prefix)
        self.header, self.columns, self.values = read_bld(self.bld_prefix)
        self.esi = read_esi(self.bld_prefix.with_suffix(".esi"))
        self.window_bp = min(self.header[3], 4000) * 1000

    def indices_for_ids(self, snp_ids):
        return sorted(index for index, row in enumerate(self.esi) if row["id"] in snp_ids)

    def expected_pairs(self, included):
        included = sorted(included)
        pairs = []
        if len(included) == 1:
            sid = included[0]
            chrom = self.esi[sid]["chr"]
            bp = self.esi[sid]["bp"]
            previous = [
                index
                for index in range(sid - 1, -1, -1)
                if self.esi[index]["chr"] == chrom and bp - self.esi[index]["bp"] < self.window_bp
            ]
            for index in reversed(previous):
                pairs.append((index, sid))
        for sid in included:
            start, stop = self.columns[sid], self.columns[sid + 1]
            for offset in range(stop - start):
                pairs.append((sid, sid + offset + 1))
        return pairs

    def check(self, cwd, included_ids, label):
        path = Path(cwd) / "result"
        if not path.is_file():
            raise AssertionError(f"{label}: missing BLD query output {path}")
        lines = path.read_text(encoding="utf-8").splitlines()
        if not lines or lines[0].split("\t") != BLD_QUERY_HEADER:
            raise AssertionError(f"{label}: unexpected BLD query header {lines[:1]}")
        included = self.indices_for_ids(included_ids)
        expected = self.expected_pairs(included)
        rows = [line.split("\t") for line in lines[1:] if line.strip()]
        actual_ids = [(row[2], row[5]) for row in rows]
        expected_ids = [(self.esi[a]["id"], self.esi[b]["id"]) for a, b in expected]
        if actual_ids != expected_ids:
            raise AssertionError(
                f"{label}: BLD query pairs mismatch: got {len(actual_ids)} rows, expected {len(expected_ids)}; "
                f"first diff next={next(((x, y) for x, y in zip(actual_ids, expected_ids) if x != y), None)}"
            )
        for row, (left, right) in zip(rows, expected):
            tag = f"{label} {row[2]}->{row[5]}"
            if int(row[0]) != self.esi[left]["chr"] or int(row[1]) != self.esi[left]["bp"]:
                raise AssertionError(f"{tag}: left coordinate mismatch")
            if int(row[3]) != self.esi[right]["chr"] or int(row[4]) != self.esi[right]["bp"]:
                raise AssertionError(f"{tag}: right coordinate mismatch")
            stored = self.values[self.columns[left] + right - left - 1]
            assert_close(row[6], stored, f"{tag} R", rel_tol=2e-5, abs_tol=1e-5)


class FilterSuite:
    def __init__(self, binary, reference, work_dir):
        self.binary = Path(binary).resolve()
        self.reference = Path(reference).resolve() if reference else None
        self.work_dir = Path(work_dir).resolve()
        self.work_dir.mkdir(parents=True, exist_ok=True)
        self.root = self.work_dir / "filter_regression_runs"
        if self.root.exists():
            shutil.rmtree(self.root)
        self.root.mkdir(parents=True)
        self.input_dir = self.root / "input"
        self.lists_dir = self.root / "lists"
        self.logs_dir = self.root / "logs"
        self.lists_dir.mkdir(parents=True)
        self.covered_flags = set()
        self.positive_count = 0
        self.negative_count = 0
        self.reference_checked = 0
        self.positive_names = []
        self.executed_cases = {}

    def fresh_cwd(self, side, name):
        cwd = self.root / side / name
        if cwd.exists():
            shutil.rmtree(cwd)
        cwd.mkdir(parents=True)
        return cwd

    def run_one(self, binary, side, name, arguments, expected_returncode=0):
        cwd = self.fresh_cwd(side, name)
        log_path = self.logs_dir / f"{side}_{name}.log"
        result = run_in_dir(binary, arguments, cwd, log_path, expected_returncode=expected_returncode)
        return cwd, result

    def track(self, arguments):
        for item in arguments:
            if isinstance(item, str) and item.startswith("--"):
                self.covered_flags.add(item)

    def record_case(self, name, kind, arguments):
        if name in self.executed_cases:
            raise AssertionError(f"Duplicate scenario name: {name}")
        self.executed_cases[name] = (
            kind,
            {item for item in arguments if isinstance(item, str) and item.startswith("--")},
        )

    def positive(
        self, name, arguments, check, expect_files=None, stdout_has=(), stdout_lacks=(), compare_reference=True
    ):
        self.record_case(name, "positive", arguments)
        self.track(arguments)
        cand_dir, cand_result = self.run_one(self.binary, "candidate", name, arguments, expected_returncode=0)
        check(cand_dir)
        cand_snapshot = snapshot_files(cand_dir)
        if expect_files is not None and set(cand_snapshot) != set(expect_files):
            raise AssertionError(f"{name}: candidate artifact set {sorted(cand_snapshot)} != {sorted(expect_files)}")
        combined_stdout = cand_result.stdout + "\n" + cand_result.stderr
        for text in stdout_has:
            if text not in combined_stdout:
                raise AssertionError(f"{name}: missing expected stdout/stderr text {text!r}")
        for text in stdout_lacks:
            if text in combined_stdout:
                raise AssertionError(f"{name}: unexpected stdout/stderr text {text!r}")

        if self.reference is not None and compare_reference:
            ref_dir, ref_result = self.run_one(self.reference, "reference", name, arguments, expected_returncode=0)
            check(ref_dir)
            ref_snapshot = snapshot_files(ref_dir)
            if set(cand_snapshot) != set(ref_snapshot):
                raise AssertionError(
                    f"{name}: candidate/reference artifact sets differ: "
                    f"{sorted(cand_snapshot)} vs {sorted(ref_snapshot)}"
                )
            for rel_name in sorted(cand_snapshot):
                if cand_snapshot[rel_name] != ref_snapshot[rel_name]:
                    raise AssertionError(f"{name}: candidate differs byte-for-byte from reference: {rel_name}")
            ref_stdout = ref_result.stdout + "\n" + ref_result.stderr
            for text in stdout_has:
                if text not in ref_stdout:
                    raise AssertionError(f"{name}: reference missing expected text {text!r}")
            for text in stdout_lacks:
                if text in ref_stdout:
                    raise AssertionError(f"{name}: reference has unexpected text {text!r}")
            self.reference_checked += 1

        self.positive_count += 1
        self.positive_names.append(name)
        return cand_snapshot, cand_result.stdout

    def negative(self, name, arguments, diagnostic, extra_check=None, expected_returncode=1, flags=()):
        self.record_case(name, "negative", arguments)
        self.track(arguments)
        for flag in flags:
            self.covered_flags.add(flag)
        cwd, result = self.run_one(self.binary, "candidate_negative", name, arguments, expected_returncode=expected_returncode)
        combined = result.stdout + "\n" + result.stderr
        if diagnostic not in combined:
            raise AssertionError(f"{name}: missing diagnostic {diagnostic!r}\n{combined[-2500:]}")
        if extra_check is not None:
            extra_check(cwd)
        self.negative_count += 1
        return cwd, result

    def make_list(self, name, values):
        path = self.lists_dir / f"{name}.txt"
        write_lines(path, values)
        return str(path)

    def build_fixtures(self):
        run_command(
            [sys.executable, GENERATOR, "--output-dir", self.input_dir, "--seed", "42"],
            self.logs_dir / "generator.log",
            timeout=90,
        )
        manifest = json.loads((self.input_dir / "manifest.json").read_text(encoding="utf-8"))
        fixture_cwd = self.fresh_cwd("fixtures", "shared")
        sparse_prefix = self.input_dir / "sparse"
        dense_prefix = self.input_dir / "dense"
        for prefix, flag in ((sparse_prefix, "--make-besd"), (dense_prefix, "--make-besd-dense")):
            run_in_dir(
                self.binary,
                ["--qfile", self.input_dir / "eqtl.qfile", flag, "--out", prefix],
                fixture_cwd,
                self.logs_dir / f"fixture_{prefix.name}.log",
            )
        bld_prefix = self.input_dir / "bld_r"
        run_in_dir(
            self.binary,
            ["--bfile", self.input_dir / "reference", "--make-bld", "--r", "--ld-wind", "100", "--out", bld_prefix],
            fixture_cwd,
            self.logs_dir / "fixture_bld.log",
        )
        validate_bld(bld_prefix, manifest, squared=False)

        custom_data = build_custom_besd_data()
        custom_dense = self.input_dir / "custom_dense"
        custom_sparse = self.input_dir / "custom_sparse"
        write_custom_besd(custom_dense, custom_data, dense=True)
        write_custom_besd(custom_sparse, custom_data, dense=False)

        return {
            "manifest": manifest,
            "sparse": sparse_prefix,
            "dense": dense_prefix,
            "bld": bld_prefix,
            "custom_data": custom_data,
            "custom_dense": custom_dense,
            "custom_sparse": custom_sparse,
        }

    def run_custom_query_suite(self, fixtures):
        data = fixtures["custom_data"]
        p_all = {item[1] for item in CUSTOM_PROBES}
        s_all = {item[1] for item in CUSTOM_SNPS}

        def p_chr(chrom):
            return {item[1] for item in CUSTOM_PROBES if item[0] == chrom}

        def s_chr(chrom):
            return {item[1] for item in CUSTOM_SNPS if item[0] == chrom}

        snp_list = self.make_list("q_extract_snps", ["rsA1", "rsA3", "rsB0", "rsX1", "rsUNKNOWN"])
        exclude_snp_list = self.make_list("q_exclude_snps", ["rsA1", "rsB2", "rsUNKNOWN"])
        probe_list = self.make_list("q_extract_probes", ["PRB_A1", "PRB_B1", "PRB_UNKNOWN"])
        exclude_probe_list = self.make_list("q_exclude_probes", ["PRB_A0", "PRB_B0"])
        genes_list = self.make_list("q_genes", ["GENEA", "ALIASB", "GENEG"])
        genes_overlap = self.make_list("q_genes_overlap", ["GENEA", "ALIASB"])
        unknown_only_list = self.make_list("q_unknown_snps_only", ["rsUNKNOWN_ONLY"])
        extract_set = {"rsA1", "rsA3", "rsB0", "rsX1"}
        extract_probes_set = {"PRB_A1", "PRB_B1"}
        a1_a5 = {item[1] for item in CUSTOM_SNPS if item[0] == 1 and 100000 <= item[2] <= 140000}
        snp_warn = "Flags for SNPs in this section are mutual exclusive."
        probe_warn = "Flags for probes in this section are mutual exclusive."

        # (label, extra args, expected probes, expected SNPs, stdout_has, stdout_lacks)
        cases = [
            ("all", [], p_all, s_all, (), ()),
            ("extract_snp", ["--extract-snp", snp_list], p_all, extract_set, (), ()),
            ("extract_snp_with_snp_chr", ["--extract-snp", snp_list, "--snp-chr", "1"], p_all, extract_set & s_chr(1), (), ()),
            ("extract_probe", ["--extract-probe", probe_list], extract_probes_set, s_all, (), ()),
            ("genes_alias_and_direct", ["--genes", genes_list], {"PRB_A0", "PRB_A1", "PRB_B1"}, s_all, (), ()),
            ("gene_exact", ["--gene", "GENEC"], {"PRB_A2"}, s_all, (), ()),
            ("gene_exact_semicolon_gene_field", ["--gene", "GENEB;ALIASB"], {"PRB_A1"}, s_all, (), ()),
            ("chr_1", ["--chr", "1"], p_chr(1), s_chr(1), (), ()),
            ("chr_X", ["--chr", "X"], p_chr(23), s_chr(23), (), ()),
            ("probe_chr_2", ["--probe-chr", "2"], p_chr(2), s_all, (), ()),
            ("snp_chr_2", ["--snp-chr", "2"], p_all, s_chr(2), (), ()),
            ("snp_chr_X", ["--snp-chr", "X"], p_all, s_chr(23), (), ()),
            (
                "chr_disabled_by_snp_chr",
                ["--chr", "1", "--snp-chr", "2"],
                p_all,
                s_chr(2),
                ("--chr will be disabled.",),
                (),
            ),
            ("snp_single", ["--snp", "rsA4"], p_all, {"rsA4"}, (), ()),
            ("from_to_snp_inclusive", ["--from-snp", "rsA1", "--to-snp", "rsA3"], p_all, {"rsA1", "rsA2", "rsA3"}, (), ()),
            ("from_to_snp_reversed_swaps", ["--from-snp", "rsA3", "--to-snp", "rsA1"], p_all, {"rsA1", "rsA2", "rsA3"}, (), ()),
            (
                "from_to_probe_inclusive",
                ["--from-probe", "PRB_A1", "--to-probe", "PRB_A3"],
                {"PRB_A1", "PRB_A2", "PRB_A3"},
                s_all,
                (),
                (),
            ),
            (
                "from_to_probe_reversed_swaps",
                ["--from-probe", "PRB_A3", "--to-probe", "PRB_A1"],
                {"PRB_A1", "PRB_A2", "PRB_A3"},
                s_all,
                (),
                (),
            ),
            ("snp_kb_inclusive", ["--snp-chr", "1", "--from-snp-kb", "100", "--to-snp-kb", "140"], p_all, a1_a5, (), ()),
            ("snp_kb_with_chr_also_filters_probes", ["--chr", "1", "--from-snp-kb", "100", "--to-snp-kb", "140"], p_chr(1), a1_a5, (), ()),
            ("snp_kb_reversed_swaps", ["--snp-chr", "1", "--from-snp-kb", "140", "--to-snp-kb", "100"], p_all, a1_a5, (), ()),
            (
                "probe_kb_inclusive",
                ["--probe-chr", "1", "--from-probe-kb", "120", "--to-probe-kb", "160"],
                {"PRB_A1", "PRB_A2", "PRB_A3"},
                s_all,
                (),
                (),
            ),
            (
                "probe_kb_reversed_swaps",
                ["--probe-chr", "1", "--from-probe-kb", "160", "--to-probe-kb", "120"],
                {"PRB_A1", "PRB_A2", "PRB_A3"},
                s_all,
                (),
                (),
            ),
            ("to_snp_kb_without_from_is_ignored", ["--snp-chr", "1", "--to-snp-kb", "120"], p_all, s_chr(1), (), ()),
            ("to_probe_kb_without_from_is_ignored", ["--probe-chr", "1", "--to-probe-kb", "130"], p_chr(1), s_all, (), ()),
            (
                "priority_extract_snp_over_snp_from_kb",
                [
                    "--extract-snp", snp_list,
                    "--snp", "rsA4",
                    "--from-snp", "rsA0", "--to-snp", "rsA9",
                    "--from-snp-kb", "90", "--to-snp-kb", "180",
                    "--snp-chr", "1",
                ],
                p_all,
                extract_set & s_chr(1),
                (snp_warn,),
                (),
            ),
            (
                "priority_snp_over_from_kb",
                ["--snp", "rsA4", "--from-snp", "rsA1", "--to-snp", "rsA3", "--from-snp-kb", "100", "--to-snp-kb", "150"],
                p_all,
                {"rsA4"},
                (snp_warn,),
                (),
            ),
            (
                "priority_from_snp_over_kb",
                ["--from-snp", "rsA2", "--to-snp", "rsA5", "--from-snp-kb", "100", "--to-snp-kb", "150"],
                p_all,
                {"rsA2", "rsA3", "rsA4", "rsA5"},
                (snp_warn,),
                (),
            ),
            (
                "exclude_snp_noop_contract",
                ["--exclude-snp", exclude_snp_list],
                p_all,
                s_all,
                ("--exclude-snp",),
                (),
            ),
            (
                "exclude_probe_noop_contract",
                ["--exclude-probe", exclude_probe_list],
                p_all,
                s_all,
                ("--exclude-probe",),
                (),
            ),
            (
                "priority_extract_probe_over_from_gene_kb",
                [
                    "--extract-probe", probe_list,
                    "--from-probe", "PRB_A0", "--to-probe", "PRB_A4",
                    "--gene", "GENED",
                    "--from-probe-kb", "100", "--to-probe-kb", "180",
                ],
                extract_probes_set,
                s_all,
                (probe_warn,),
                (),
            ),
            (
                "extract_probe_and_genes_intersect",
                ["--extract-probe", probe_list, "--genes", genes_overlap],
                {"PRB_A1"},
                s_all,
                (),
                (probe_warn,),
            ),
            (
                "priority_from_probe_over_kb_gene",
                [
                    "--from-probe", "PRB_A1", "--to-probe", "PRB_A3",
                    "--from-probe-kb", "100", "--to-probe-kb", "180",
                    "--gene", "GENEA",
                ],
                {"PRB_A1", "PRB_A2", "PRB_A3"},
                s_all,
                (probe_warn,),
                (),
            ),
            (
                "priority_probe_kb_over_gene",
                ["--probe-chr", "1", "--from-probe-kb", "120", "--to-probe-kb", "160", "--gene", "GENEA"],
                {"PRB_A1", "PRB_A2", "PRB_A3"},
                s_all,
                (probe_warn,),
                (),
            ),
            (
                "genes_over_gene_without_warning",
                ["--genes", genes_list, "--gene", "GENED"],
                {"PRB_A0", "PRB_A1", "PRB_B1"},
                s_all,
                (),
                (probe_warn,),
            ),
        ]

        for format_name, prefix in (("dense", fixtures["custom_dense"]), ("sparse", fixtures["custom_sparse"])):
            for label, extra, p_ids, s_ids, has, lacks in cases:
                arguments = ["--beqtl-summary", str(prefix), "--query", "1", *extra, "--out", "result"]
                self.positive(
                    f"query_{format_name}_{label}",
                    arguments,
                    make_query_checker(data, p_ids, s_ids, f"query_{format_name}_{label}"),
                    expect_files={"result.txt"},
                    stdout_has=has,
                    stdout_lacks=lacks,
                )

            self.positive(
                f"query_{format_name}_chr_with_probe_kb",
                [
                    "--beqtl-summary", str(prefix), "--query", "1",
                    "--chr", "1", "--from-probe-kb", "120", "--to-probe-kb", "160",
                    "--out", "result",
                ],
                make_query_checker(
                    data,
                    {"PRB_A1", "PRB_A2", "PRB_A3"},
                    s_chr(1),
                    f"query_{format_name}_chr_with_probe_kb",
                ),
                expect_files={"result.txt"},
                compare_reference=False,
            )

            base = ["--beqtl-summary", str(prefix), "--query", "1"]
            negative_cases = [
                ("from_snp_missing_to", ["--from-snp", "rsA1"], "ERROR: please specify the SNP name by --to-snp."),
                ("from_probe_missing_to", ["--from-probe", "PRB_A1"], "ERROR: Please identify the probe name by --to-probe."),
                ("snp_wind_missing_snp", ["--snp-wind", "10"], "ERROR: please specify the SNP name by --snp when using --snp-wind."),
                ("probe_wind_missing_probe", ["--probe-wind", "10"], "ERROR: Please identify the probe name by --probe when using --probe-wind."),
                ("snp_kb_missing_chr", ["--from-snp-kb", "100", "--to-snp-kb", "140"], "ERROR: please specify the chromosome by --snp-chr or --chr."),
                ("probe_kb_missing_chr", ["--from-probe-kb", "120", "--to-probe-kb", "160"], "ERROR: Please identify the chromosome by --probe-chr or --chr."),
                ("snp_kb_missing_to", ["--snp-chr", "1", "--from-snp-kb", "100"], "ERROR: SNP BP can't be negative."),
                ("probe_kb_missing_to", ["--probe-chr", "1", "--from-probe-kb", "120"], "ERROR: probe BP can't be negative."),
                ("snp_range_cross_chr", ["--from-snp", "rsA2", "--to-snp", "rsB1"], "are not one the same chromosome."),
                ("probe_range_cross_chr", ["--from-probe", "PRB_A2", "--to-probe", "PRB_B0"], "are not on the same chromosome."),
                ("snp_not_found", ["--snp", "rsDOESNOTEXIST"], "ERROR: Can't find the SNP rsDOESNOTEXIST in the dataset."),
                ("snp_wind_center_not_found", ["--snp-wind", "5", "--snp", "rsMISSING"], "ERROR: Can't find the SNP rsMISSING."),
                ("extract_snp_empty_selection", ["--extract-snp", unknown_only_list], "Error: No SNP is retained for analysis."),
                ("gene_alias_not_exact_match", ["--gene", "ALIASB"], "Error: No probe is retained for analysis."),
            ]
            for label, extra, diagnostic in negative_cases:
                self.negative(
                    f"query_{format_name}_neg_{label}",
                    [*base, *extra, "--out", "result"],
                    diagnostic,
                )

    def run_bld_query_suite(self, fixtures):
        model = BldQueryModel(fixtures["bld"])
        all_ids = {row["id"] for row in model.esi}
        chr1_ids = {row["id"] for row in model.esi if row["chr"] == 1}
        chr4_ids = {row["id"] for row in model.esi if row["chr"] == 4}
        extract_list = self.make_list("bld_extract", ["rs1005", "rs1008", "rs1012", "rsUNKNOWN"])
        exclude_list = self.make_list("bld_exclude", ["rs1005", "rs1010", "rsUNKNOWN"])
        all_list = self.make_list("bld_all_ids", sorted(all_ids))
        snp_warn = "Flags for SNPs in this section are mutual exclusive."

        cases = [
            ("all_bare_query", ["--query"], all_ids, (), ()),
            ("snp_single", ["--query", "--snp", "rs1008"], {"rs1008"}, (), ()),
            ("extract_snp", ["--query", "--extract-snp", extract_list], {"rs1005", "rs1008", "rs1012"}, (), ()),
            (
                "extract_then_exclude",
                ["--query", "--extract-snp", extract_list, "--exclude-snp", exclude_list],
                {"rs1008", "rs1012"},
                (),
                (),
            ),
            ("exclude_snp", ["--query", "--exclude-snp", exclude_list], all_ids - {"rs1005", "rs1010"}, (), ()),
            ("snp_rm", ["--query", "--snp-rm", "rs1008"], all_ids - {"rs1008"}, (), ()),
            (
                "snp_rm_and_exclude_snp_compose",
                ["--query", "--extract-snp", extract_list, "--exclude-snp", exclude_list, "--snp-rm", "rs1012"],
                {"rs1008"},
                (),
                (),
            ),
            ("chr_4", ["--query", "--chr", "4"], chr4_ids, (), ()),
            ("from_to_snp_inclusive", ["--query", "--from-snp", "rs1005", "--to-snp", "rs1008"], {"rs1005", "rs1006", "rs1007", "rs1008"}, (), ()),
            ("from_to_snp_reversed", ["--query", "--from-snp", "rs1008", "--to-snp", "rs1005"], {"rs1005", "rs1006", "rs1007", "rs1008"}, (), ()),
            (
                "from_to_snp_kb",
                ["--query", "--chr", "1", "--from-snp-kb", "1040", "--to-snp-kb", "1064"],
                {"rs1005", "rs1006", "rs1007", "rs1008"},
                (),
                (),
            ),
            (
                "priority_extract_snp",
                ["--query", "--extract-snp", extract_list, "--snp", "rs1020", "--from-snp", "rs1000", "--to-snp", "rs1002"],
                {"rs1005", "rs1008", "rs1012"},
                (snp_warn,),
                (),
            ),
            (
                "priority_snp_over_from",
                ["--query", "--snp", "rs1006", "--from-snp", "rs1000", "--to-snp", "rs1002"],
                {"rs1006"},
                (snp_warn,),
                (),
            ),
            ("explicit_plookup_ignored_on_bld", ["--query", "0.25"], all_ids, (), ()),
            ("snp_chr_context_noop_contract", ["--query", "--snp-chr", "4"], all_ids, (), ()),
        ]
        for label, extra, expected_ids, has, lacks in cases:
            arguments = ["--bld", str(fixtures["bld"]), *extra, "--out", "result"]
            self.positive(
                f"bld_query_{label}",
                arguments,
                lambda cwd, ids=expected_ids, lbl=label: model.check(cwd, ids, f"bld_query_{lbl}"),
                expect_files={"result"},
                stdout_has=has,
                stdout_lacks=lacks,
            )

        base = ["--bld", str(fixtures["bld"]), "--query"]
        negatives = [
            ("from_missing_to", ["--from-snp", "rs1005"], "ERROR: please specify the SNP name by --to-snp."),
            ("from_kb_snp_chr_ignored_missing_chr", ["--snp-chr", "1", "--from-snp-kb", "1040", "--to-snp-kb", "1064"], "ERROR: please specify the chromosome by --chr."),
            ("from_kb_missing_to", ["--chr", "1", "--from-snp-kb", "1040"], "ERROR: SNP BP can't be negative."),
            ("cross_chr_from_to", ["--from-snp", "rs1005", "--to-snp", "rs1042"], "are not from the same chromosome."),
            ("snp_not_found", ["--snp", "rsMISSING"], "ERROR: Can't find SNP rsMISSING."),
            ("exclude_all_snps_empty", ["--exclude-snp", all_list], "Error: no SNP included."),
        ]
        for label, extra, diagnostic in negatives:
            self.negative(f"bld_query_neg_{label}", [*base, *extra, "--out", "result"], diagnostic)

    def run_make_bld_filter_suite(self, fixtures):
        manifest = fixtures["manifest"]
        bfile = self.input_dir / "reference"
        bim_rows = [line.split() for line in (Path(str(bfile) + ".bim")).read_text(encoding="utf-8").splitlines() if line.strip()]
        fam_lines = [line.split() for line in (Path(str(bfile) + ".fam")).read_text(encoding="utf-8").splitlines() if line.strip()]
        indi_keys = [f"{row[0]}:{row[1]}" for row in fam_lines]
        dosage_by_id = {snp["id"]: manifest["dosages"][index] for index, snp in enumerate(manifest["snp"])}

        removed_keys = [indi_keys[index] for index in range(0, 12, 2)] + [indi_keys[63]]
        remove_list = self.make_list("remove_individuals", [key.replace(":", "\t") for key in removed_keys] + ["UNKNOWN\tUNKNOWN"])
        removed_set = set(removed_keys)
        keep_indices = [index for index, key in enumerate(indi_keys) if key not in removed_set]

        def expected_make_bld_ids(keep, maf=None, excluded_ids=frozenset()):
            kept_ids = []
            freq_map = {}
            for row in bim_rows:
                snp_id, bp, chrom = row[1], int(row[3]), int(row[0])
                if snp_id in excluded_ids:
                    continue
                dosages = dosage_by_id[snp_id]
                observed = [dosages[i] for i in keep if dosages[i] is not None]
                freq = sum(observed) / len(observed) / 2.0
                if maf is not None and (freq <= maf or (1.0 - freq) <= maf):
                    continue
                kept_ids.append(snp_id)
                freq_map[snp_id] = (freq, chrom, bp, dosages)
            return kept_ids, freq_map

        def make_bld_checker(keep, maf=None, excluded_ids=frozenset(), label="make-bld"):
            kept_ids, freq_map = expected_make_bld_ids(keep, maf, excluded_ids)
            ldwind_bp = 100_000

            def check(cwd):
                prefix = Path(cwd) / "result"
                header, columns, values = read_bld(prefix)
                esi = read_esi(prefix.with_suffix(".esi"))
                actual_ids = [row["id"] for row in esi]
                if actual_ids != kept_ids:
                    raise AssertionError(f"{label}: .esi IDs {actual_ids[:20]}... != expected {len(kept_ids)} IDs (exact order/set mismatch)")
                if header[1] != len(keep) or header[2] != len(kept_ids) or header[3] != 100 or header[0] != 0:
                    raise AssertionError(f"{label}: unexpected BLD header {header[:4]}")
                for row in esi:
                    freq, _, _, _ = freq_map[row["id"]]
                    assert_close(row["freq"], freq, f"{label} {row['id']} Freq", rel_tol=2e-4, abs_tol=2e-5)

                expected_columns = [0]
                expected_pairs = []
                for left in range(len(kept_ids)):
                    count = 0
                    left_chrom = int(bim_row_by_id[kept_ids[left]][0])
                    left_bp = int(bim_row_by_id[kept_ids[left]][3])
                    for right in range(left + 1, len(kept_ids)):
                        right_chrom = int(bim_row_by_id[kept_ids[right]][0])
                        right_bp = int(bim_row_by_id[kept_ids[right]][3])
                        if right_chrom != left_chrom or right_bp - left_bp > ldwind_bp:
                            break
                        expected_pairs.append((left, right))
                        count += 1
                    expected_columns.append(expected_columns[-1] + count)
                if list(columns) != expected_columns:
                    raise AssertionError(f"{label}: BLD columns mismatch after filtering")

                centered = {}
                for snp_id in kept_ids:
                    dosages = freq_map[snp_id][3]
                    obs = [dosages[i] for i in keep if dosages[i] is not None]
                    mean = sum(obs) / len(obs)
                    centered[snp_id] = [0.0 if dosages[i] is None else dosages[i] - mean for i in keep]
                for pos, (left, right) in enumerate(expected_pairs):
                    left_vec = centered[kept_ids[left]]
                    right_vec = centered[kept_ids[right]]
                    numerator = sum(x * y for x, y in zip(left_vec, right_vec))
                    denominator = math.sqrt(
                        sum(x * x for x in left_vec) * sum(y * y for y in right_vec)
                    )
                    assert_close(values[pos], numerator / denominator, f"{label} LD({left},{right})", rel_tol=3e-4, abs_tol=3e-5)

            return check

        bim_row_by_id = {row[1]: row for row in bim_rows}
        self.positive(
            "make_bld_remove_individuals",
            ["--bfile", str(bfile), "--make-bld", "--r", "--ld-wind", "100", "--remove", remove_list, "--out", "result"],
            make_bld_checker(keep_indices, label="make_bld_remove"),
            expect_files={"result.bld", "result.esi"},
        )

        exclude_list = self.make_list("make_bld_exclude", ["rs1001", "rs1042"])
        self.positive(
            "make_bld_remove_exclude_maf",
            [
                "--bfile", str(bfile), "--make-bld", "--r", "--ld-wind", "100",
                "--remove", remove_list, "--exclude-snp", exclude_list, "--maf", "0.15", "--out", "result",
            ],
            make_bld_checker(keep_indices, maf=0.15, excluded_ids={"rs1001", "rs1042"}, label="make_bld_remove_exclude_maf"),
            expect_files={"result.bld", "result.esi"},
        )

        obs0 = [value for value in manifest["dosages"][0] if value is not None]
        exact_threshold = sum(obs0) / len(obs0) / 2.0
        self.positive(
            "make_bld_maf_exact_equality_boundary",
            ["--bfile", str(bfile), "--make-bld", "--r", "--ld-wind", "100", "--maf", repr(exact_threshold), "--out", "result"],
            make_bld_checker(list(range(len(indi_keys))), maf=exact_threshold, label="make_bld_maf_boundary"),
            expect_files={"result.bld", "result.esi"},
        )

    def run_smr_suite(self, fixtures):
        oracle = SmrOracle(fixtures["sparse"], self.input_dir / "gwas.ma")
        bfile = str(self.input_dir / "reference")
        sparse = str(fixtures["sparse"])
        gwas = str(self.input_dir / "gwas.ma")
        all_probe_ids = {row["id"] for row in oracle.epi}
        all_snp_ids = {row["id"] for row in oracle.esi}

        def smr_args(extra=(), ld_flag="--bfile", ld_path=bfile, eqtl=sparse, gwas_path=gwas):
            return [ld_flag, ld_path, "--gwas-summary", str(gwas_path), "--beqtl-summary", str(eqtl), "--smr", *extra, "--out", "result"]

        base_snapshot, _ = self.positive(
            "smr_baseline",
            smr_args(),
            lambda cwd: self.check_smr_general(oracle, oracle.expected_rows(), "smr_baseline", cwd),
            expect_files={"result.smr", "result.snp_failed_freq_ck.list"},
        )
        base_lines_raw = base_snapshot["result.smr"].decode("utf-8").splitlines()[1:]
        baseline_lines = {line.split("\t")[0]: line for line in base_lines_raw}

        base_expected = oracle.expected_rows()
        if set(base_expected) != all_probe_ids:
            raise AssertionError("Fixture baseline must return all four generator probes")

        fam_lines = (self.input_dir / "reference.fam").read_text(encoding="utf-8").splitlines()
        indi_keys = [f"{line.split()[0]}:{line.split()[1]}" for line in fam_lines]
        removed_keys = {indi_keys[index] for index in range(0, 12, 2)} | {indi_keys[63]}
        remove_list = self.make_list("smr_remove_individuals", [key.replace(":", "\t") for key in sorted(removed_keys)])
        keep_indices = [index for index, key in enumerate(indi_keys) if key not in removed_keys]
        manifest = json.loads((self.input_dir / "manifest.json").read_text(encoding="utf-8"))
        dosage_by_id = {snp["id"]: manifest["dosages"][index] for index, snp in enumerate(manifest["snp"])}

        def check_remove_smr(cwd):
            self.check_smr_general(oracle, oracle.expected_rows(), "smr_remove", cwd)
            _, rows = read_table(Path(cwd) / "result.smr")
            for row in rows:
                dosages = dosage_by_id[row["topSNP"]]
                obs = [dosages[index] for index in keep_indices if dosages[index] is not None]
                expected_freq = sum(obs) / len(obs) / 2.0
                assert_close(row["Freq"], expected_freq, f"smr --remove Freq {row['topSNP']}", rel_tol=2e-4, abs_tol=2e-5)

        # --keep retains only the first 32 FAM individuals (positive complement of --remove).
        keep_fam_rows = [line.split() for line in fam_lines[:32] if line.strip()]
        keep_only_indices = list(range(len(keep_fam_rows)))
        keep_individuals_list = self.make_list(
            "smr_keep_individuals", [f"{row[0]}\t{row[1]}" for row in keep_fam_rows]
        )

        def check_keep_smr(cwd):
            self.check_smr_general(oracle, oracle.expected_rows(), "smr_keep_individuals", cwd)
            _, rows = read_table(Path(cwd) / "result.smr")
            for row in rows:
                dosages = dosage_by_id[row["topSNP"]]
                obs = [dosages[index] for index in keep_only_indices if dosages[index] is not None]
                expected_freq = sum(obs) / len(obs) / 2.0
                assert_close(row["Freq"], expected_freq, f"smr --keep Freq {row['topSNP']}", rel_tol=2e-4, abs_tol=2e-5)

        self.negative(
            "smr_neg_keep_missing_file",
            smr_args(["--keep", str(self.input_dir / "absent_keep_individuals.list")]),
            "Error: can not open the file",
        )

        # --smr-wind 12 (kb) restricts each chr-1 probe to SNPs within +/-12,000 bp on chr 1.
        # allowed_snp_ids alone is a union across probes, so pass window_bp per probe as well.
        wind_bp = 12_000
        chr1_probe_ids = {probe["id"] for probe in oracle.epi if probe["chr"] == 1}
        wind_allowed_snp_ids = {
            snp["id"]
            for snp in oracle.esi
            if snp["chr"] == 1
            and any(probe["chr"] == 1 and abs(snp["bp"] - probe["bp"]) <= wind_bp for probe in oracle.epi)
        }
        wind_expected = oracle.expected_rows(
            allowed_snp_ids=wind_allowed_snp_ids,
            probe_ids=chr1_probe_ids,
            window_bp=wind_bp,
        )
        if not wind_expected or wind_expected == base_expected:
            raise AssertionError("smr --smr-wind 12 expectation must be non-empty and differ from default window")

        def check_wind_smr(cwd):
            self.check_smr_general(oracle, wind_expected, "smr_wind_12kb", cwd)
            _, rows = read_table(Path(cwd) / "result.smr")
            for row in rows:
                tag = f"smr_wind_12kb {row['probeID']}/{row['topSNP']}"
                if int(row["ProbeChr"]) != 1 or int(row["topSNP_chr"]) != 1:
                    raise AssertionError(f"{tag}: expected chromosome 1 rows")
                if abs(int(row["topSNP_bp"]) - int(row["Probe_bp"])) > wind_bp:
                    raise AssertionError(f"{tag}: topSNP outside +/-{wind_bp} bp of probe")

        extract_probe_smr = self.make_list("smr_extract_probes", ["PROBE1", "PROBE3", "UNKNOWN_PROBE"])
        exclude_probe_smr = self.make_list("smr_exclude_probes", ["PROBE2"])
        extract_exclude_probe = self.make_list("smr_extract_123", ["PROBE1", "PROBE2", "PROBE3"])
        smr_genes = self.make_list("smr_genes", ["GENE2", "GENE4"])
        exclude_top_snps = self.make_list("smr_exclude_top_snps", ["rs1005", "rs1008"])
        priority_extract_snp = self.make_list("smr_priority_extract_snp", ["rs1008", "rs1009"])

        def target_expected(target_id, selected_snp_ids=None):
            target_index = next((i for i, row in enumerate(oracle.esi) if row["id"] == target_id), None)
            if target_index is None or (selected_snp_ids is not None and target_id not in selected_snp_ids):
                return {}
            result = {}
            for probe_index, probe in enumerate(oracle.epi):
                pair = oracle.besd["cells"].get((probe_index, target_index))
                if pair is None:
                    continue
                gwas_row = oracle.gwas[target_id]
                result[probe["id"]] = {
                    "snp": target_id,
                    "bp": oracle.esi[target_index]["bp"],
                    "chr": oracle.esi[target_index]["chr"],
                    "b_eQTL": pair[0],
                    "se_eQTL": pair[1],
                    "b_GWAS": float(gwas_row["b"]),
                    "se_GWAS": float(gwas_row["se"]),
                }
            return result

        def target_checker(expected, target_id, label):
            def check(cwd):
                lines = (Path(cwd) / "result.smr").read_text(encoding="utf-8").splitlines()
                header = lines[0].split("\t")
                if header[4] != "targetSNP":
                    raise AssertionError(f"{label}: expected targetSNP column, got {header}")
                rows = [dict(zip(header, line.split("\t"))) for line in lines[1:] if line.strip()]
                if {row["probeID"] for row in rows} != set(expected) or len(rows) != len(expected):
                    raise AssertionError(f"{label}: target ProbeIDs {sorted(r['probeID'] for r in rows)} != {sorted(expected)}")
                for row in rows:
                    item = expected[row["probeID"]]
                    if row["targetSNP"] != target_id:
                        raise AssertionError(f"{label}: targetSNP {row['targetSNP']} != {target_id}")
                    assert_close(row["b_eQTL"], item["b_eQTL"], f"{label} b_eQTL", rel_tol=2e-4, abs_tol=1e-5)
                    assert_close(row["se_eQTL"], item["se_eQTL"], f"{label} se_eQTL", rel_tol=2e-4, abs_tol=1e-6)
                    assert_close(row["b_GWAS"], item["b_GWAS"], f"{label} b_GWAS", rel_tol=2e-4, abs_tol=1e-5)
                check_smr_math(rows, snp_field="targetSNP")

            return check

        extract_keep_target = self.make_list("smr_extract_with_target", ["rs1005", "rs1008"])
        extract_drop_target = self.make_list("smr_extract_without_target", ["rs1005"])

        smr_cases = [
            ("remove_individuals", ["--remove", remove_list], check_remove_smr, (), ()),
            ("keep_individuals", ["--keep", keep_individuals_list], check_keep_smr, (), ()),
            (
                "extract_probe",
                ["--extract-probe", extract_probe_smr],
                make_smr_checker(oracle, {k: v for k, v in base_expected.items() if k in {"PROBE1", "PROBE3"}}, "smr extract_probe", check_baseline_lines=baseline_lines),
                (),
                (),
            ),
            (
                "exclude_probe",
                ["--exclude-probe", exclude_probe_smr],
                make_smr_checker(oracle, {k: v for k, v in base_expected.items() if k != "PROBE2"}, "smr exclude_probe", check_baseline_lines=baseline_lines),
                (),
                (),
            ),
            (
                "extract_and_exclude_probe",
                ["--extract-probe", extract_exclude_probe, "--exclude-probe", exclude_probe_smr],
                make_smr_checker(oracle, {k: v for k, v in base_expected.items() if k in {"PROBE1", "PROBE3"}}, "smr extract+exclude probe", check_baseline_lines=baseline_lines),
                (),
                (),
            ),
            (
                "genes",
                ["--genes", smr_genes],
                make_smr_checker(oracle, {k: v for k, v in base_expected.items() if k in {"PROBE2", "PROBE4"}}, "smr genes", check_baseline_lines=baseline_lines),
                (),
                (),
            ),
            (
                "gene",
                ["--gene", "GENE3"],
                make_smr_checker(oracle, {k: v for k, v in base_expected.items() if k == "PROBE3"}, "smr gene", check_baseline_lines=baseline_lines),
                (),
                (),
            ),
            ("chr_1", ["--chr", "1"], lambda cwd: self.check_smr_general(oracle, base_expected, "smr chr1", cwd), (), ()),
            ("wind_12kb", ["--chr", "1", "--smr-wind", "12"], check_wind_smr, (), ()),
            ("probe_and_snp_chr_1", ["--probe-chr", "1", "--snp-chr", "1"], lambda cwd: self.check_smr_general(oracle, base_expected, "smr chr1 pair", cwd), (), ()),
            (
                "snp_single",
                ["--snp", "rs1008"],
                make_smr_checker(oracle, oracle.expected_rows(allowed_snp_ids={"rs1008"}), "smr --snp rs1008"),
                (),
                (),
            ),
            (
                "from_to_snp",
                ["--from-snp", "rs1005", "--to-snp", "rs1008"],
                make_smr_checker(oracle, oracle.expected_rows(allowed_snp_ids={"rs1005", "rs1006", "rs1007", "rs1008"}), "smr from-to"),
                (),
                (),
            ),
            (
                "from_to_snp_kb_with_chr",
                ["--chr", "1", "--from-snp-kb", "1040", "--to-snp-kb", "1064"],
                make_smr_checker(oracle, oracle.expected_rows(allowed_snp_ids={"rs1005", "rs1006", "rs1007", "rs1008"}), "smr snp kb"),
                (),
                (),
            ),
            (
                "priority_extract_snp_over_snp",
                ["--extract-snp", priority_extract_snp, "--snp", "rs1005", "--from-snp", "rs1000", "--to-snp", "rs1003"],
                make_smr_checker(oracle, oracle.expected_rows(allowed_snp_ids={"rs1008", "rs1009"}), "smr snp priority"),
                ("Flags for SNPs in this section are mutual exclusive.",),
                (),
            ),
            (
                "exclude_snp",
                ["--exclude-snp", exclude_top_snps],
                make_smr_checker(oracle, oracle.expected_rows(removed_snp_ids={"rs1005", "rs1008"}), "smr exclude_snp"),
                (),
                (),
            ),
            ("target_snp", ["--target-snp", "rs1008"], target_checker(target_expected("rs1008"), "rs1008", "smr target"), (), ()),
            (
                "target_snp_retained_by_extract_snp",
                ["--target-snp", "rs1008", "--extract-snp", extract_keep_target],
                target_checker(target_expected("rs1008", {"rs1005", "rs1008"}), "rs1008", "smr target+extract hit"),
                (),
                (),
            ),
            (
                "target_snp_dropped_by_extract_snp",
                ["--target-snp", "rs1008", "--extract-snp", extract_drop_target],
                target_checker({}, "rs1008", "smr target+extract miss"),
                (),
                (),
            ),
            (
                "heidi_max_m_5",
                ["--heidi-max-m", "5"],
                self.make_heidi_max_checker(5, base_lines_raw),
                (),
                (),
            ),
        ]
        for label, extra, check, has, lacks in smr_cases:
            self.positive(f"smr_{label}", smr_args(extra), check, stdout_has=has, stdout_lacks=lacks)

        range_probe_ids = {
            probe["id"] for probe in oracle.epi
            if probe["chr"] == 1 and 1_000_000 <= probe["bp"] <= 1_100_000
        }
        range_snp_ids = {snp["id"] for snp in oracle.esi if snp["chr"] == 1}
        range_expected = oracle.expected_rows(
            allowed_snp_ids=range_snp_ids,
            probe_ids=range_probe_ids,
        )
        if not range_expected:
            raise AssertionError("SMR --chr/probe-kb fixture unexpectedly has no expected rows")
        self.positive(
            "smr_chr_with_probe_kb",
            smr_args(["--chr", "1", "--from-probe-kb", "1000", "--to-probe-kb", "1100"]),
            make_smr_checker(
                oracle,
                range_expected,
                "smr --chr with probe kb",
                check_baseline_lines=baseline_lines,
            ),
            compare_reference=False,
        )

        # MAF on the SMR route as well (independent of the exact-threshold make-bld test).
        low_maf_ids = set()
        for index, snp in enumerate(manifest["snp"]):
            obs = [value for value in manifest["dosages"][index] if value is not None]
            freq = sum(obs) / len(obs) / 2.0
            if freq <= 0.15 or (1.0 - freq) <= 0.15:
                low_maf_ids.add(snp["id"])
        self.positive(
            "smr_maf_filter",
            smr_args(["--maf", "0.15"]),
            make_smr_checker(oracle, oracle.expected_rows(removed_snp_ids=low_maf_ids), "smr maf"),
        )

        # SMR on the --bld LD backend with SNP filtering.
        bld_path = str(fixtures["bld"])
        self.positive(
            "smr_bld_backend_snp_filter",
            smr_args(["--snp", "rs1008"], ld_flag="--bld", ld_path=bld_path),
            make_smr_checker(oracle, oracle.expected_rows(allowed_snp_ids={"rs1008"}), "smr bld --snp"),
        )

        # Frequency QC variants on SMR --bfile.
        _, gwas_rows = read_table(gwas)
        base_freq = {row["SNP"]: float(row["freq"]) for row in gwas_rows}

        def write_modified_gwas(name, shifts):
            path = self.input_dir / f"{name}.ma"
            with path.open("w", encoding="utf-8") as handle:
                handle.write("SNP\tA1\tA2\tfreq\tb\tse\tp\tN\n")
                for row in gwas_rows:
                    values = [row[key] for key in ("SNP", "A1", "A2", "freq", "b", "se", "p", "N")]
                    if row["SNP"] in shifts:
                        values[3] = repr(shifts[row["SNP"]])
                    handle.write("\t".join(values) + "\n")
            return str(path)

        def shifted_freqs(snp_ids, delta):
            result = {}
            for snp_id in snp_ids:
                value = base_freq[snp_id] + delta
                if value >= 0.95 or value <= 0.05:
                    value = base_freq[snp_id] - delta
                result[snp_id] = value
            return result

        default_pair_ids = ["rs1020", "rs1021"]
        default_gwas = write_modified_gwas("freq_default_pair", shifted_freqs(default_pair_ids, 0.3))

        def check_failed_freq_list(expected_ids, header):
            def check(cwd):
                fail_path = Path(cwd) / "result.snp_failed_freq_ck.list"
                if not fail_path.is_file():
                    raise AssertionError(f"missing frequency failure list {fail_path}")
                lines = fail_path.read_text(encoding="utf-8").splitlines()
                if not lines or lines[0] != header:
                    raise AssertionError(f"unexpected failed-freq header {lines[:1]}")
                got = [line.split("\t")[0] for line in lines[1:]]
                if set(got) != set(expected_ids) or len(got) != len(expected_ids):
                    raise AssertionError(f"failed-freq IDs {sorted(got)} != expected {sorted(expected_ids)}")

            return check

        def combined_check(smr_check, fail_check):
            def check(cwd):
                smr_check(cwd)
                fail_check(cwd)

            return check

        freq_header = "SNP\tAllele\tReferencePanel\tGWAS\teQTL"
        self.positive(
            "freq_qc_default_threshold_and_prop_pass",
            smr_args(gwas_path=default_gwas),
            combined_check(
                make_smr_checker(oracle, oracle.expected_rows(removed_snp_ids=set(default_pair_ids)), "freq default2"),
                check_failed_freq_list(set(default_pair_ids), freq_header),
            ),
            expect_files={"result.smr", "result.snp_failed_freq_ck.list"},
            stdout_has=("2 SNPs (4.17% <= 5.00%)",),
        )

        small_shift_ids = ["rs1022", "rs1023"]
        small_gwas = write_modified_gwas("freq_small_shift", shifted_freqs(small_shift_ids, 0.1))
        self.positive(
            "freq_qc_small_shift_passes_default_0_2",
            smr_args(gwas_path=small_gwas),
            combined_check(
                make_smr_checker(oracle, base_expected, "freq small default", check_baseline_lines=baseline_lines),
                check_failed_freq_list(set(), freq_header),
            ),
            expect_files={"result.smr", "result.snp_failed_freq_ck.list"},
        )
        self.positive(
            "freq_qc_diff_freq_0_05_catches_small_shift",
            smr_args(["--diff-freq", "0.05"], gwas_path=small_gwas),
            combined_check(
                make_smr_checker(oracle, oracle.expected_rows(removed_snp_ids=set(small_shift_ids)), "freq small 0.05"),
                check_failed_freq_list(set(small_shift_ids), freq_header),
            ),
            expect_files={"result.smr", "result.snp_failed_freq_ck.list"},
            stdout_has=("2 SNPs (4.17% <= 5.00%)",),
        )

        big_shift_ids = ["rs1015", "rs1016", "rs1017", "rs1018", "rs1019", "rs1024", "rs1025", "rs1026"]
        big_gwas = write_modified_gwas("freq_big_shift", shifted_freqs(big_shift_ids, 0.4))
        self.positive(
            "freq_qc_diff_freq_prop_exact_equality_boundary",
            smr_args(["--diff-freq-prop", repr(8 / 48)], gwas_path=big_gwas),
            combined_check(
                make_smr_checker(oracle, oracle.expected_rows(removed_snp_ids=set(big_shift_ids)), "freq big exact prop"),
                check_failed_freq_list(set(big_shift_ids), freq_header),
            ),
            expect_files={"result.smr", "result.snp_failed_freq_ck.list"},
        )

        # --disable-freq-ck on GWAS-only (no-LD) branch as well as the main branch.
        self.positive(
            "freq_qc_disable_freq_ck_main_branch",
            smr_args(["--disable-freq-ck"], gwas_path=big_gwas),
            make_smr_checker(oracle, base_expected, "freq disabled main", check_baseline_lines=baseline_lines),
            expect_files={"result.smr"},
        )
        self.positive(
            "freq_qc_disable_freq_ck_heidi_off_branch",
            smr_args(["--disable-freq-ck", "--heidi-off"], gwas_path=big_gwas),
            lambda cwd: self.check_smr_rows_nonempty(Path(cwd) / "result.smr", all_probe_ids),
            expect_files={"result.smr"},
        )

        # Negative frequency-QC hard stops (both write their failed list before aborting).
        self.negative(
            "freq_qc_default_prop_abort",
            smr_args(gwas_path=big_gwas),
            "ERROR: the analysis stopped because more than 5.00% of the SNPs were removed by the allele frequency",
            extra_check=lambda cwd: check_failed_freq_list(set(big_shift_ids), freq_header)(cwd),
        )
        self.negative(
            "freq_qc_explicit_prop_abort_below_exact_boundary",
            smr_args(["--diff-freq-prop", "0.16"], gwas_path=big_gwas),
            "more than 16.00% of the SNPs",
            extra_check=lambda cwd: check_failed_freq_list(set(big_shift_ids), freq_header)(cwd),
        )

        all_fail_gwas = write_modified_gwas(
            "freq_all_fail",
            {row["SNP"]: (0.97 if float(row["freq"]) < 0.5 else 0.03) for row in gwas_rows},
        )
        self.negative(
            "freq_qc_all_snps_fail_hard_stop",
            smr_args(gwas_path=all_fail_gwas),
            "Error: No SNP passed Allele Frequency check.",
            extra_check=lambda cwd: check_failed_freq_list(all_snp_ids, freq_header)(cwd),
        )

        # SMR hard conflicts and missing partners.
        target_list = self.make_list("smr_target_pair_list", ["rs1008\tPROBE1"])
        target_list_2 = self.make_list("smr_target_pair_list2", ["rs1005\tPROBE1"])
        target_hard_negatives = [
            ("from_snp_missing_to", ["--from-snp", "rs1005"], "ERROR: please specify the SNP name by --to-snp."),
            ("from_probe_missing_to", ["--from-probe", "PROBE1"], "ERROR: Please identify the probe name by --to-probe."),
            ("from_snp_kb_missing_chr", ["--from-snp-kb", "1040", "--to-snp-kb", "1064"], "ERROR: please specify the chromosome by --snp-chr or --chr."),
            (
                "target_snp_conflicts_extract_target_snp_probe",
                ["--target-snp", "rs1008", "--extract-target-snp-probe", target_list],
                "ERROR: --target-snp and --extract-target-snp-probe both found in your command. please disable one.",
            ),
            (
                "extract_target_snp_probe_conflicts_extract_snp_probe",
                ["--extract-target-snp-probe", target_list, "--extract-snp-probe", target_list_2],
                "ERROR: --extract-target-snp-probe and --extract-snp-probe both found in your command. please disable one.",
            ),
        ]
        for label, extra, diagnostic in target_hard_negatives:
            self.negative(f"smr_neg_{label}", smr_args(extra), diagnostic)
        for label, extra in (
            ("snp_chr_4_disjoint_from_probe_chr_no_data", ["--snp-chr", "4"]),
            ("chr_1_snp_chr_4_disjoint_no_data", ["--chr", "1", "--snp-chr", "4"]),
        ):
            self.negative(
                f"smr_neg_{label}",
                smr_args(extra),
                "ERROR: no data are included in the analysis.",
                expected_returncode=99,
            )

        # Verify --snp-rm is parsed on SMR (accepted no-op on SMR) for interface preservation.
        self.positive(
            "smr_snp_rm_context_noop_contract",
            smr_args(["--snp-rm", "rs1005"]),
            make_smr_checker(oracle, base_expected, "smr snp-rm not forwarded", check_baseline_lines=baseline_lines),
        )

    def check_smr_general(self, oracle, expected, label, cwd):
        lines = (Path(cwd) / "result.smr").read_text(encoding="utf-8").splitlines()
        header = lines[0].split("\t")
        rows = [dict(zip(header, line.split("\t"))) for line in lines[1:] if line.strip()]
        ids = [row["probeID"] for row in rows]
        if len(ids) != len(set(ids)) or set(ids) != set(expected):
            raise AssertionError(f"{label}: ProbeID set mismatch {sorted(ids)} != {sorted(expected)}")
        for row in rows:
            item = expected[row["probeID"]]
            if row["topSNP"] != item["snp"]:
                raise AssertionError(f"{label} {row['probeID']}: topSNP {row['topSNP']} != {item['snp']}")
            assert_close(row["b_GWAS"], item["b_GWAS"], f"{label} b_GWAS", rel_tol=2e-4, abs_tol=1e-6)
            assert_close(row["se_GWAS"], item["se_GWAS"], f"{label} se_GWAS", rel_tol=2e-4, abs_tol=1e-6)
            assert_close(row["b_eQTL"], item["b_eQTL"], f"{label} b_eQTL", rel_tol=2e-4, abs_tol=1e-5)
            assert_close(row["se_eQTL"], item["se_eQTL"], f"{label} se_eQTL", rel_tol=2e-4, abs_tol=1e-6)
        if rows:
            normalized = []
            for row in rows:
                copy = dict(row)
                copy["SNP"] = copy["topSNP"]
                normalized.append(copy)
            # Check SMR ratio math directly without requiring a temp file.
            check_smr_math(normalized)

    @staticmethod
    def check_smr_rows_nonempty(path, expected_probe_ids):
        _, rows = read_table(path)
        if {row["probeID"] for row in rows} != set(expected_probe_ids):
            raise AssertionError(f"{path}: unexpected probe set")

    @staticmethod
    def make_heidi_max_checker(max_m, baseline_lines_raw):
        baseline_by_id = {line.split("\t")[0]: line.split("\t") for line in baseline_lines_raw}

        def check(cwd):
            path = Path(cwd) / "result.smr"
            header, rows = read_table(path)
            if not rows or {row["probeID"] for row in rows} != set(baseline_by_id):
                raise AssertionError("--heidi-max-m 5 changed expected probe set")
            for row in rows:
                base = baseline_by_id[row["probeID"]]
                base_row = dict(zip(header, base))
                if row["topSNP"] != base_row["topSNP"]:
                    raise AssertionError("--heidi-max-m changed topSNP")
                if row["nsnp_HEIDI"] != str(max_m) or row["p_HEIDI"] == "NA":
                    raise AssertionError(
                        f"--heidi-max-m {max_m}: probe {row['probeID']} got nsnp={row['nsnp_HEIDI']} p={row['p_HEIDI']}"
                    )
                assert_close(row["b_SMR"], base_row["b_SMR"], f"{row['probeID']} b_SMR", rel_tol=1e-6, abs_tol=1e-8)

        return check

    def run_parser_and_bound_negatives(self):
        # Every one of these flags calls FLAG_VALID_CK on its consumed value.
        # --maf (atof) and --heidi-max-m (atoi) do not call FLAG_VALID_CK.
        flag_valid_ck_flags = [
            "--remove",
            "--keep",
            "--extract-snp",
            "--exclude-snp",
            "--extract-probe",
            "--exclude-probe",
            "--genes",
            "--chr",
            "--probe-chr",
            "--snp-chr",
            "--snp",
            "--from-snp",
            "--to-snp",
            "--from-probe",
            "--to-probe",
            "--gene",
            "--target-snp",
            "--snp-rm",
        ]
        for flag in flag_valid_ck_flags:
            self.negative(
                f"parser_missing_value_{flag[2:].replace('-', '_')}",
                [flag, "--out", "result"],
                f"Please verify the flag {flag}!",
                flags=(flag,),
            )

        for flag in ("--from-snp-kb", "--to-snp-kb", "--from-probe-kb", "--to-probe-kb"):
            self.negative(
                f"parser_negative_kb_{flag[2:].replace('-', '_')}",
                [flag, "-1", "--out", "result"],
                f"Error: {flag} should be over 0.",
            )

        range_cases = [
            ("--maf", "-0.01", "Error: --maf should be within the range from 0 to 0.5."),
            ("--maf", "0.51", "Error: --maf should be within the range from 0 to 0.5."),
            ("--diff-freq", "-0.01", "Error: --diff-freq should be within the range from 0 to 1."),
            ("--diff-freq", "1.01", "Error: --diff-freq should be within the range from 0 to 1."),
            ("--diff-freq-prop", "-0.01", "Error: --diff-freq-prop should be within the range from 0 to 1."),
            ("--diff-freq-prop", "1.01", "Error: --diff-freq-prop should be within the range from 0 to 1."),
        ]
        for index, (flag, value, diagnostic) in enumerate(range_cases):
            self.negative(f"parser_range_{index}_{flag[2:].replace('-', '_')}", [flag, value, "--out", "result"], diagnostic)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--smr", required=True, type=Path)
    parser.add_argument("--reference", type=Path, default=os.environ.get("SMR_REFERENCE_BINARY") or None)
    parser.add_argument("--work-dir", required=True, type=Path)
    args = parser.parse_args()

    if not args.smr.is_file():
        parser.error(f"--smr binary not found: {args.smr}")
    if args.reference is not None and not args.reference.is_file():
        parser.error(f"--reference binary not found: {args.reference}")

    suite = FilterSuite(args.smr, args.reference, args.work_dir)
    fixtures = suite.build_fixtures()
    suite.run_custom_query_suite(fixtures)
    suite.run_bld_query_suite(fixtures)
    suite.run_make_bld_filter_suite(fixtures)
    suite.run_smr_suite(fixtures)
    suite.run_parser_and_bound_negatives()

    expected_references = {
        (scenario, kind, flag)
        for flag, refs in LEDGER_CASES_BY_FLAG.items()
        for scenario, kind in refs
    }
    for scenario, kind, flag in sorted(expected_references):
        if scenario not in suite.executed_cases:
            raise AssertionError(f"Ledger scenario did not execute: {scenario}")
        actual_kind, actual_flags = suite.executed_cases[scenario]
        if actual_kind != kind:
            raise AssertionError(f"Ledger kind mismatch for {scenario}: {kind} != {actual_kind}")
        if flag not in actual_flags:
            raise AssertionError(f"Scenario {scenario} does not pass referenced flag {flag}")

    missing_flags = sorted(REQUIRED_FLAGS - suite.covered_flags)
    if missing_flags:
        raise AssertionError(f"Required flags not covered: {missing_flags}")

    covered = sorted(REQUIRED_FLAGS)
    print(
        f"Filter regression passed: {suite.positive_count} positive cases, "
        f"{suite.negative_count} negative cases, "
        f"{suite.reference_checked} byte-for-byte reference comparisons; "
        f"{len(covered)} required flags covered ({', '.join(covered)})."
    )
    print(f"Additional routed flags exercised: {', '.join(sorted(suite.covered_flags - REQUIRED_FLAGS))}.")
    print(
        "Documented pre-existing behaviors surfaced (not worked around in production):\n"
        "  - BESD --query does not receive --exclude-snp or --exclude-probe (current no-op asserted explicitly).\n"
        "  - BLD query filters LD anchors rather than pair endpoints; --snp-chr is not forwarded to BLD lookup.\n"
        "  - --snp-rm is only forwarded to BLD lookup (accepted without filtering on the SMR route).\n"
        "  - SNP/probe selector conflicts inside esi_man/epi_man/ld_esi_man are warnings with priority order, not hard errors."
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
