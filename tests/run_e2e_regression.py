#!/usr/bin/env python3
"""End-to-end regression for dual-eQTL smr_e2e (e2e route) and plot_triple.

Covers dual --beqtl-summary --smr/multi (smr_e2e), --plot with two --beqtl-summary
files (plot_triple), and the probe-pair, window, target-SNP, sample-overlap, and
multi-SNP LD flags exposed on these routes. Every scenario runs in its own fresh
working directory, checks output pair/probe/SNP sets and b/se/p or plot sections
against independent BESD/GWAS oracles, and optionally diffs artifact bytes against
a reference binary (--reference or SMR_REFERENCE_BINARY).
"""

import argparse
import json
import math
import os
from pathlib import Path
import shutil
import subprocess
import sys
from statistics import NormalDist


TESTS_DIR = Path(__file__).resolve().parent
if str(TESTS_DIR) not in sys.path:
    sys.path.insert(0, str(TESTS_DIR))

from run_regression import (  # noqa: E402
    GENERATOR,
    assert_close,
    read_besd,
    read_epi,
    read_esi,
    read_table,
    run_command,
)
from run_analysis_regression import (  # noqa: E402
    convert_and_validate_besd,
    write_gene_annotation,
)
from run_data_management_regression import f32, write_dense_besd  # noqa: E402


P_SMR_CUTOFF = 5.0e-8
CIS_ITVL_KB = 2000
PLOT_PROBE_WIND_KB = 200

E2E_HEADER = [
    "Expo_ID",
    "Expo_Chr",
    "Expo_Gene",
    "Expo_bp",
    "Outco_ID",
    "Outco_Chr",
    "Outco_Gene",
    "Outco_bp",
    "topSNP",
    "topSNP_chr",
    "topSNP_bp",
    "A1",
    "A2",
    "Freq",
    "b_Outco",
    "se_Outco",
    "p_Outco",
    "b_Expo",
    "se_Expo",
    "p_Expo",
    "b_SMR",
    "se_SMR",
    "p_SMR",
    "p_HEIDI",
    "nsnp_HEIDI",
]
E2E_MULTI_HEADER = E2E_HEADER[:23] + ["p_SMR_multi"] + E2E_HEADER[23:]

TRIPLE_SECTION_TAGS = [
    "$eprobe",
    "$mprobe",
    "$m2eprobe",
    "$SNP",
    "$GWAS",
    "$eQTL",
    "$mQTL",
    "$Gene",
]

# (scenario, kind) references added under regression.e2e in the capability ledger.
# main() verifies that every reference executed with the same kind and passed flag.
LEDGER_CASES_BY_FLAG = {
    "--beqtl-summary": [
        ("smr_e2e_base_dense", "positive"),
        ("smr_e2e_base_sparse", "positive"),
        ("plot_triple_base", "positive"),
        ("plot_triple_swapped", "positive"),
    ],
    "--bfile": [
        ("smr_e2e_base_dense", "positive"),
        ("plot_triple_base", "positive"),
    ],
    "--gwas-summary": [
        ("plot_triple_base", "positive"),
    ],
    "--out": [
        ("smr_e2e_base_dense", "positive"),
        ("plot_triple_base", "positive"),
    ],
    "--plot": [
        ("plot_triple_base", "positive"),
        ("plot_triple_swapped", "positive"),
    ],
    "--probe": [
        ("plot_triple_base", "positive"),
        ("plot_triple_swapped", "positive"),
    ],
    "--probe-wind": [
        ("plot_triple_base", "positive"),
        ("plot_triple_sample_overlap", "positive"),
    ],
    "--gene-list": [
        ("plot_triple_base", "positive"),
    ],
    "--smr-multi": [
        ("smr_e2e_multi", "positive"),
        ("smr_e2e_multi_ld_multi_snp", "positive"),
    ],
    "--ld-multi-snp": [
        ("smr_e2e_multi_ld_multi_snp", "positive"),
    ],
    "--extract-outcome-probe": [
        ("smr_e2e_extract_outcome_probe", "positive"),
    ],
    "--extract-exposure-probe": [
        ("smr_e2e_extract_exposure_probe", "positive"),
    ],
    "--exclude-outcome-probe": [
        ("smr_e2e_exclude_outcome_probe", "positive"),
    ],
    "--exclude-exposure-probe": [
        ("smr_e2e_exclude_exposure_probe", "positive"),
    ],
    "--extract-single-outcome-probe": [
        ("smr_e2e_extract_single_outcome_probe", "positive"),
    ],
    "--extract-single-exposure-probe": [
        ("smr_e2e_extract_single_exposure_probe", "positive"),
    ],
    "--exclude-single-outcome-probe": [
        ("smr_e2e_exclude_single_outcome_probe", "positive"),
    ],
    "--exclude-single-exposure-probe": [
        ("smr_e2e_exclude_single_exposure_probe", "positive"),
    ],
    "--outcome-wind": [
        ("smr_e2e_outcome_wind_1", "positive"),
        ("smr_e2e_outcome_wind_40", "positive"),
    ],
    "--cis-to-all": [
        ("smr_e2e_cis_to_all", "positive"),
    ],
    "--extract-target-snp-probe": [
        ("smr_e2e_extract_target_snp_probe", "positive"),
        ("plot_triple_extract_target_snp_probe_rejected", "negative"),
    ],
    "--extract-snp-probe": [
        ("smr_e2e_extract_snp_probe", "positive"),
    ],
    "--sample-overlap": [
        ("smr_e2e_sample_overlap", "positive"),
        ("plot_triple_sample_overlap", "positive"),
    ],
    "--pmecs": [
        ("smr_e2e_sample_overlap_pmecs", "positive"),
        ("plot_triple_sample_overlap", "positive"),
    ],
    "--mmecs": [
        ("smr_e2e_sample_overlap_mmecs", "positive"),
        ("smr_e2e_sample_overlap_mmecs_empty", "positive"),
        ("plot_triple_sample_overlap", "positive"),
    ],
}


def thread_environment():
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
    return environment


def fresh_dir(path):
    path = Path(path).resolve()
    if path.exists():
        shutil.rmtree(path)
    path.mkdir(parents=True, exist_ok=False)
    return path


def write_lines(path, lines):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("".join(f"{line}\n" for line in lines), encoding="utf-8")
    return path


def run_smr(binary, arguments, cwd, log_path, expected_returncode=0):
    """Run SMR in cwd with single-threaded math libraries and capture its log."""
    binary = Path(binary).resolve()
    cwd = Path(cwd).resolve()
    log_path = Path(log_path).resolve()
    result = subprocess.run(
        [str(binary), *[str(item) for item in arguments]],
        cwd=str(cwd),
        env=thread_environment(),
        capture_output=True,
        text=True,
        timeout=120,
        check=False,
    )
    log_path.parent.mkdir(parents=True, exist_ok=True)
    log_path.write_text(
        "$ " + " ".join([str(binary), *[str(item) for item in arguments]]) + "\n" + result.stdout + result.stderr,
        encoding="utf-8",
    )
    if result.returncode != expected_returncode:
        tail = (result.stdout + result.stderr)[-4000:]
        raise AssertionError(
            f"SMR exited {result.returncode}, expected {expected_returncode}: "
            f"{' '.join(map(str, arguments))}\n{tail}"
        )
    return result


def snapshot_bytes(root):
    root = Path(root)
    return {
        str(path.relative_to(root)): path.read_bytes()
        for path in sorted(root.rglob("*"))
        if path.is_file()
    }


def read_besd_lookup(prefix):
    prefix = Path(prefix)
    besd = read_besd(prefix)
    epi = read_epi(Path(f"{prefix}.epi"))
    esi = read_esi(Path(f"{prefix}.esi"))
    if len(epi) != besd["probe_count"] or len(esi) != besd["snp_count"]:
        raise AssertionError(f"{prefix}: BESD dimensions disagree with EPI/ESI")
    epi_by_id = {row["id"]: row for row in epi}
    esi_by_id = {row["id"]: row for row in esi}
    cells = {
        (epi[probe]["id"], esi[snp]["id"]): (beta, se)
        for (probe, snp), (beta, se) in besd["cells"].items()
    }
    return {
        "prefix": prefix,
        "epi": epi,
        "esi": esi,
        "epi_by_id": epi_by_id,
        "esi_by_id": esi_by_id,
        "cells": cells,
    }


def z_pvalue(z_value):
    return math.erfc(abs(z_value) / math.sqrt(2.0))


def pearson(xs, ys):
    count = len(xs)
    mean_x = sum(xs) / count
    mean_y = sum(ys) / count
    cov = sum((x - mean_x) * (y - mean_y) for x, y in zip(xs, ys))
    var_x = sum((x - mean_x) ** 2 for x in xs)
    var_y = sum((y - mean_y) ** 2 for y in ys)
    if var_x <= 0 or var_y <= 0:
        raise AssertionError("Degenerate zero-variance z-score subset in fixture")
    return cov / math.sqrt(var_x * var_y)


def predict_e2e(
    exp_lookup,
    out_lookup,
    exp_ids,
    out_ids,
    outcome_wind_kb=2000,
    cis2all=False,
    cis_itvl_kb=CIS_ITVL_KB,
    p_smr=P_SMR_CUTOFF,
    sample_overlap=False,
    pmecs=0.01,
    min_cor=2,
    target_map=None,
    snp_map=None,
):
    """Independent pair/SNP/statistic oracle from SMR's smr_e2e semantics."""
    cis_itvl_bp = cis_itvl_kb * 1000
    window_bp = outcome_wind_kb * 1000
    zmecs = NormalDist().inv_cdf(1.0 - pmecs / 2.0) if sample_overlap else None
    exp_probes = [p for p in exp_lookup["epi"] if p["id"] in exp_ids]
    out_probes = [p for p in out_lookup["epi"] if p["id"] in out_ids]
    expected = {}

    for outcome in out_probes:
        if cis2all:
            candidates = exp_probes
        else:
            candidates = [
                e
                for e in exp_probes
                if e["chr"] == outcome["chr"] and abs(e["bp"] - outcome["bp"]) <= window_bp
            ]
        for exposure in candidates:
            pair_pool = []
            for snp in exp_lookup["esi"]:
                ec = exp_lookup["cells"].get((exposure["id"], snp["id"]))
                oc = out_lookup["cells"].get((outcome["id"], snp["id"]))
                if ec is not None and oc is not None:
                    pair_pool.append((snp, ec, oc))
            if not pair_pool:
                continue

            if target_map is not None or snp_map is not None:
                tsnp_id = (target_map or snp_map)[exposure["id"]]
                tsnp = exp_lookup["esi_by_id"].get(tsnp_id) or out_lookup["esi_by_id"][tsnp_id]
                pool = [
                    item
                    for item in pair_pool
                    if item[0]["chr"] == tsnp["chr"] and abs(item[0]["bp"] - tsnp["bp"]) <= cis_itvl_bp
                ]
                pool_ids = {item[0]["id"] for item in pool}
                if tsnp_id not in pool_ids:
                    continue
                if target_map is not None:
                    top_snp = tsnp_id
                else:
                    top_snp = max(pool, key=lambda item: abs(item[1][0] / item[1][1]))[0]["id"]
                    bx, sex = exp_lookup["cells"][(exposure["id"], top_snp)]
                    if z_pvalue(bx / sex) > p_smr:
                        continue
            else:
                pool = [
                    item
                    for item in pair_pool
                    if item[0]["chr"] == exposure["chr"]
                    and abs(item[0]["bp"] - exposure["bp"]) <= cis_itvl_bp
                ]
                if not pool:
                    continue
                top_snp = max(pool, key=lambda item: abs(item[1][0] / item[1][1]))[0]["id"]
                bx, sex = exp_lookup["cells"][(exposure["id"], top_snp)]
                if z_pvalue(bx / sex) > p_smr:
                    continue

            theta = None
            if sample_overlap:
                selected = []
                for snp, ec, oc in pool:
                    z1, z2 = ec[0] / ec[1], oc[0] / oc[1]
                    if abs(z1) < zmecs and abs(z2) < zmecs:
                        selected.append((z1, z2))
                if len(selected) < min_cor:
                    continue
                theta = pearson([a for a, _ in selected], [b for _, b in selected])

            bx, sex = exp_lookup["cells"][(exposure["id"], top_snp)]
            by, sey = out_lookup["cells"][(outcome["id"], top_snp)]
            b_smr = by / bx
            variance = sey * sey / (bx * bx) + sex * sex * by * by / (bx**4)
            if theta is not None:
                variance -= 2.0 * theta * sey * sex * by / (bx**3)
            if variance <= 0:
                raise AssertionError(
                    f"Non-positive SMR variance for {exposure['id']}/{outcome['id']}; "
                    "choose non-degenerate fixture parameters instead of relaxing checks"
                )
            se_smr = math.sqrt(variance)
            expected[(exposure["id"], outcome["id"])] = {
                "top_snp": top_snp,
                "b_Expo": bx,
                "se_Expo": sex,
                "p_Expo": z_pvalue(bx / sex),
                "b_Outco": by,
                "se_Outco": sey,
                "p_Outco": z_pvalue(by / sey),
                "b_SMR": b_smr,
                "se_SMR": se_smr,
                "p_SMR": z_pvalue(b_smr / se_smr),
            }
    return expected


def verify_e2e_output(run_dir, multi, expected, exp_lookup, out_lookup, label):
    suffix = ".msmr" if multi else ".smr"
    result_path = Path(run_dir) / f"res{suffix}"
    if not result_path.is_file() or result_path.stat().st_size == 0:
        raise AssertionError(f"{label}: missing or empty result file {result_path}")
    header, rows = read_table(result_path)
    wanted_header = E2E_MULTI_HEADER if multi else E2E_HEADER
    if header != wanted_header:
        raise AssertionError(f"{label}: unexpected header {header}")

    actual = {}
    for row in rows:
        key = (row["Expo_ID"], row["Outco_ID"])
        if key in actual:
            raise AssertionError(f"{label}: duplicate exposure/outcome pair {key}")
        actual[key] = row

    if set(actual) != set(expected):
        missing = sorted(set(expected) - set(actual))[:5]
        extra = sorted(set(actual) - set(expected))[:5]
        raise AssertionError(
            f"{label}: pair set mismatch (got {len(actual)}, expected {len(expected)}); "
            f"missing {missing}, unexpected {extra}"
        )

    for key, exp in expected.items():
        row = actual[key]
        ex, ox = key
        epi_e = exp_lookup["epi_by_id"][ex]
        epi_o = out_lookup["epi_by_id"][ox]
        snp = exp["top_snp"]
        esi_t = exp_lookup["esi_by_id"][snp]
        if (
            int(row["Expo_Chr"]) != epi_e["chr"]
            or row["Expo_Gene"] != epi_e["gene"]
            or int(row["Expo_bp"]) != epi_e["bp"]
            or int(row["Outco_Chr"]) != epi_o["chr"]
            or row["Outco_Gene"] != epi_o["gene"]
            or int(row["Outco_bp"]) != epi_o["bp"]
            or row["topSNP"] != snp
            or int(row["topSNP_chr"]) != esi_t["chr"]
            or int(row["topSNP_bp"]) != esi_t["bp"]
            or row["A1"] != esi_t["a1"]
            or row["A2"] != esi_t["a2"]
        ):
            raise AssertionError(f"{label} {key}: metadata or topSNP mismatch {row}")

        for column in ("b_Expo", "se_Expo", "b_Outco", "se_Outco", "b_SMR", "se_SMR"):
            assert_close(row[column], exp[column], f"{label} {key} {column}", rel_tol=2e-4, abs_tol=1e-5)
        for column in ("p_Expo", "p_Outco", "p_SMR"):
            value = float(row[column])
            if not math.isfinite(value) or value <= 0.0 or value > 1.0:
                raise AssertionError(f"{label} {key}: invalid {column} {row[column]}")
            if not math.isclose(value, exp[column], rel_tol=2e-4, abs_tol=0.0):
                raise AssertionError(f"{label} {key}: {column} got {value} expected {exp[column]}")

        if row["p_HEIDI"] != "NA":
            p_heidi = float(row["p_HEIDI"])
            if not math.isfinite(p_heidi) or not 0.0 <= p_heidi <= 1.0:
                raise AssertionError(f"{label} {key}: invalid p_HEIDI {row['p_HEIDI']}")
        if row["nsnp_HEIDI"] != "NA" and int(row["nsnp_HEIDI"]) <= 0:
            raise AssertionError(f"{label} {key}: invalid nsnp_HEIDI {row['nsnp_HEIDI']}")
        if multi:
            p_multi = float(row["p_SMR_multi"])
            if not math.isfinite(p_multi) or not 0.0 < p_multi <= 1.0:
                raise AssertionError(f"{label} {key}: invalid p_SMR_multi {row['p_SMR_multi']}")

    return actual


def parse_triple_plot(path):
    lines = [line for line in Path(path).read_text(encoding="utf-8").splitlines() if line.strip()]
    sections = {}
    order = []
    index = 0
    while index < len(lines):
        header = lines[index].split()
        index += 1
        tag = header[0]
        order.append(tag)
        if tag in sections:
            raise AssertionError(f"{path}: duplicate section {tag}")
        if tag in ("$eprobe", "$mprobe", "$m2eprobe", "$SNP", "$GWAS", "$Gene"):
            if tag == "$eprobe":
                if len(header) != 3:
                    raise AssertionError(f"{path}: malformed $eprobe header {header}")
            elif len(header) != 2:
                raise AssertionError(f"{path}: malformed {tag} header {header}")
            count = int(header[1])
            rows = [line.split() for line in lines[index : index + count]]
            if len(rows) != count:
                raise AssertionError(f"{path}: truncated {tag} section")
            index += count
            sections[tag] = (header[1:], rows)
        elif tag in ("$eQTL", "$mQTL"):
            if len(header) != 2:
                raise AssertionError(f"{path}: malformed {tag} header {header}")
            block_count = int(header[1])
            blocks = {}
            for _ in range(block_count):
                if index >= len(lines):
                    raise AssertionError(f"{path}: truncated {tag} block header")
                block_header = lines[index].split()
                index += 1
                probe_id, count_text = block_header
                count = int(count_text)
                rows = [line.split() for line in lines[index : index + count]]
                if len(rows) != count:
                    raise AssertionError(f"{path}: truncated {tag} rows for {probe_id}")
                index += count
                if probe_id in blocks:
                    raise AssertionError(f"{path}: duplicate {tag} block for {probe_id}")
                blocks[probe_id] = rows
            sections[tag] = (header[1:], blocks)
        else:
            raise AssertionError(f"{path}: unexpected section {tag}")
    if order != TRIPLE_SECTION_TAGS or index != len(lines):
        raise AssertionError(f"{path}: unexpected section order {order} or trailing lines")
    return sections


def block_beta_se_map(blocks):
    return {(probe_id, row[0]): (float(row[1]), float(row[2])) for probe_id, rows in blocks.items() for row in rows}


def verify_triple_plot(
    run_dir,
    target_probe,
    m_lookup,
    e_lookup,
    gene_annotations,
    gwas_rows,
    label,
):
    plot_path = Path(run_dir) / "plot" / f"res.{target_probe}.txt"
    if not plot_path.is_file() or plot_path.stat().st_size == 0:
        raise AssertionError(f"{label}: missing or empty triple plot file {plot_path}")
    sections = parse_triple_plot(plot_path)

    target_row = e_lookup["epi_by_id"][target_probe]
    target_bp = target_row["bp"]
    target_chr = target_row["chr"]
    plot_from = max(0, target_bp - PLOT_PROBE_WIND_KB * 1000)
    plot_to = target_bp + PLOT_PROBE_WIND_KB * 1000
    anno_by_gene = {entry[3]: entry for entry in gene_annotations}

    for tag in ("$eprobe", "$mprobe", "$m2eprobe"):
        meta, rows = sections[tag]
        if int(meta[0]) != len(rows) or not rows:
            raise AssertionError(f"{label}: {tag} count mismatch or empty section")
        source_lookup = e_lookup if tag == "$eprobe" else m_lookup
        seen = set()
        p_values = []
        for row in rows:
            if len(row) != 9 or row[0] in seen or row[0] not in source_lookup["epi_by_id"]:
                raise AssertionError(f"{label}: malformed or unexpected {tag} row {row}")
            seen.add(row[0])
            probe = source_lookup["epi_by_id"][row[0]]
            if int(row[1]) != probe["chr"] or int(row[2]) != probe["bp"] or row[3] != probe["gene"]:
                raise AssertionError(f"{label}: {tag} probe metadata mismatch {row}")
            gene = row[3]
            if row[4] != "NA" and row[5] != "NA":
                if gene not in anno_by_gene or int(row[4]) != anno_by_gene[gene][1] or int(row[5]) != anno_by_gene[gene][2]:
                    raise AssertionError(f"{label}: {tag} gene coordinates mismatch {row}")
            p_smr = float(row[7])
            if not math.isfinite(p_smr) or not 0.0 < p_smr <= 1.0:
                raise AssertionError(f"{label}: {tag} invalid p_SMR {row[7]}")
            p_values.append(p_smr)
            if row[8] != "NA" and (not math.isfinite(float(row[8])) or not 0.0 <= float(row[8]) <= 1.0):
                raise AssertionError(f"{label}: {tag} invalid p_HEIDI {row[8]}")
        if tag in ("$eprobe", "$mprobe") and min(p_values) > P_SMR_CUTOFF:
            raise AssertionError(f"{label}: {tag} has no significant SMR probe")

    eprobe_header = sections["$eprobe"][0]
    if eprobe_header[1] != target_probe:
        raise AssertionError(f"{label}: $eprobe target probe {eprobe_header} != {target_probe}")
    expected_eprobes = {
        p["id"]
        for p in e_lookup["epi"]
        if p["chr"] == target_chr and abs(p["bp"] - target_bp) <= PLOT_PROBE_WIND_KB * 1000
    }
    eprobe_ids = {row[0] for row in sections["$eprobe"][1]}
    if not eprobe_ids.issubset(expected_eprobes) or target_probe not in eprobe_ids:
        raise AssertionError(f"{label}: $eprobe IDs fall outside target plot window or miss target")

    snp_meta, snp_rows = sections["$SNP"]
    if int(snp_meta[0]) != len(snp_rows) or not snp_rows:
        raise AssertionError(f"{label}: $SNP count mismatch")
    snp_ids = {row[0] for row in snp_rows}
    snp_bps = [int(row[2]) for row in snp_rows]
    if len(snp_ids) != len(snp_rows) or any(bps > bpn for bps, bpn in zip(snp_bps, snp_bps[1:])):
        raise AssertionError(f"{label}: $SNP IDs duplicated or positions unsorted")
    if any(len(row) != 5 or int(row[1]) != target_chr for row in snp_rows):
        raise AssertionError(f"{label}: malformed $SNP row")

    gwas_meta, gwas_plot_rows = sections["$GWAS"]
    gwas_source = {row["SNP"]: row for row in gwas_rows}
    if int(gwas_meta[0]) != len(gwas_plot_rows) or not gwas_plot_rows:
        raise AssertionError(f"{label}: $GWAS count mismatch")
    for row in gwas_plot_rows:
        if len(row) != 3 or row[0] not in snp_ids or row[0] not in gwas_source:
            raise AssertionError(f"{label}: unexpected $GWAS row {row}")
        assert_close(row[1], gwas_source[row[0]]["b"], f"{label} GWAS b {row[0]}", rel_tol=2e-4, abs_tol=1e-6)
        assert_close(row[2], gwas_source[row[0]]["se"], f"{label} GWAS se {row[0]}", rel_tol=2e-4, abs_tol=1e-7)

    for tag, lookup in (("$eQTL", e_lookup), ("$mQTL", m_lookup)):
        meta, blocks = sections[tag]
        if int(meta[0]) != len(blocks) or not blocks:
            raise AssertionError(f"{label}: {tag} block count mismatch or empty blocks")
        num_cells = 0
        for probe_id, rows in blocks.items():
            if probe_id not in lookup["epi_by_id"] or not rows:
                raise AssertionError(f"{label}: unexpected or empty {tag} block for {probe_id}")
            for row in rows:
                if len(row) != 4 or row[0] not in snp_ids or (probe_id, row[0]) not in lookup["cells"]:
                    raise AssertionError(f"{label}: unexpected {tag} cell {probe_id} {row}")
                beta, se = lookup["cells"][(probe_id, row[0])]
                assert_close(row[1], beta, f"{label} {tag} b {probe_id}/{row[0]}", rel_tol=2e-4, abs_tol=1e-5)
                assert_close(row[2], se, f"{label} {tag} se {probe_id}/{row[0]}", rel_tol=2e-4, abs_tol=1e-5)
                if row[3] != "NA" and not -1.0001 <= float(row[3]) <= 1.0001:
                    raise AssertionError(f"{label}: invalid {tag} LD {row[3]}")
                num_cells += 1
        if num_cells < 20:
            raise AssertionError(f"{label}: too few {tag} cells verified ({num_cells})")

    e_cell_map = block_beta_se_map(sections["$eQTL"][1])
    m_cell_map = block_beta_se_map(sections["$mQTL"][1])
    shared_cells = set(e_cell_map) & set(m_cell_map)
    if shared_cells and all(e_cell_map[k] == m_cell_map[k] for k in shared_cells):
        raise AssertionError(f"{label}: $eQTL and $mQTL tracks are identical; dual eQTLs not distinguished")

    gene_meta, gene_rows = sections["$Gene"]
    expected_genes = {
        tuple([int(entry[0]), entry[1], entry[2], entry[3], entry[4]])
        for entry in gene_annotations
        if int(entry[0]) == target_chr and entry[1] >= plot_from and entry[2] <= plot_to
    }
    actual_genes = {
        (int(r[0]), int(r[1]), int(r[2]), r[3], r[4]) for r in gene_rows if len(r) == 5
    }
    if int(gene_meta[0]) != len(gene_rows) or len(gene_rows) != len(actual_genes) or actual_genes != expected_genes:
        raise AssertionError(f"{label}: $Gene section does not match in-window annotations")
    if not expected_genes:
        raise AssertionError(f"{label}: fixture produced empty $Gene section")

    return sections


def prepare_fixtures(binary, work_dir, seed, individuals):
    work_dir = Path(work_dir)
    input_dirs = [work_dir / "input" / "exposure", work_dir / "input" / "outcome"]
    manifests = []
    for index, input_dir in enumerate(input_dirs):
        if input_dir.exists():
            shutil.rmtree(input_dir)
        input_dir.mkdir(parents=True, exist_ok=True)
        run_command(
            [
                sys.executable,
                GENERATOR,
                "--output-dir",
                input_dir,
                "--seed",
                str(seed + index),
                "--individuals",
                str(individuals),
                "--probes",
                "7",
                "--include-trans",
            ],
            work_dir / "logs" / f"generator_{input_dir.name}.log",
        )
        manifests.append(json.loads((input_dir / "manifest.json").read_text(encoding="utf-8")))

    layout0 = [(p["probe_id"], p["chr"], p["bp"]) for p in manifests[0]["probe"]]
    layout1 = [(p["probe_id"], p["chr"], p["bp"]) for p in manifests[1]["probe"]]
    if layout0 != layout1:
        raise AssertionError("Exposure and outcome fixtures must share probe layout")
    snps0 = [(s["id"], s["chr"], s["bp"], s["A1"], s["A2"]) for s in manifests[0]["snp"]]
    snps1 = [(s["id"], s["chr"], s["bp"], s["A1"], s["A2"]) for s in manifests[1]["snp"]]
    if snps0 != snps1:
        raise AssertionError("Exposure and outcome fixtures must share SNP layout and alleles")

    prep_dir = fresh_dir(work_dir / "prep")
    prefixes = {
        "exp_dense": prep_dir / "exp_dense",
        "exp_sparse": prep_dir / "exp_sparse",
        "out_dense": prep_dir / "out_dense",
        "out_sparse": prep_dir / "out_sparse",
    }
    convert_and_validate_besd(binary, input_dirs[0], prefixes["exp_dense"], True, prep_dir)
    convert_and_validate_besd(binary, input_dirs[0], prefixes["exp_sparse"], False, prep_dir)
    convert_and_validate_besd(binary, input_dirs[1], prefixes["out_dense"], True, prep_dir)
    convert_and_validate_besd(binary, input_dirs[1], prefixes["out_sparse"], False, prep_dir)

    gene_anno = prep_dir / "gene_anno.txt"
    annotations = write_gene_annotation(gene_anno, manifests[0])
    _, gwas_rows = read_table(input_dirs[0] / "gwas.ma")

    return {
        "bfile": input_dirs[0] / "reference",
        "gwas": input_dirs[0] / "gwas.ma",
        "gwas_rows": gwas_rows,
        "gene_anno": gene_anno,
        "annotations": annotations,
        "manifest": manifests[0],
        "prefixes": prefixes,
        "exp_dense": read_besd_lookup(prefixes["exp_dense"]),
        "out_dense": read_besd_lookup(prefixes["out_dense"]),
        "exp_sparse": read_besd_lookup(prefixes["exp_sparse"]),
        "out_sparse": read_besd_lookup(prefixes["out_sparse"]),
        "list_dir": fresh_dir(prep_dir / "lists"),
    }


def build_scenarios(fixtures):
    cis_ids = [p["probe_id"] for p in fixtures["manifest"]["probe"] if p["mode"] == "cis"]
    trans_ids = [p["probe_id"] for p in fixtures["manifest"]["probe"] if p["mode"] == "trans"]
    if len(cis_ids) < 5 or len(trans_ids) != 1:
        raise AssertionError(f"Unexpected synthetic probe design: cis={cis_ids}, trans={trans_ids}")
    trans_id = trans_ids[0]
    c0, c1, c2, c3 = cis_ids[0], cis_ids[1], cis_ids[2], cis_ids[3]

    exp_d = fixtures["exp_dense"]
    out_d = fixtures["out_dense"]
    all_exp_ids = {p["id"] for p in exp_d["epi"]}
    all_out_ids = {p["id"] for p in out_d["epi"]}

    # Choose a non-top cis SNP with weak eQTL (p > P_SMR) for both target probes so
    # --extract-target-snp-probe's bypass of the p_smr gate is directly observable.
    top_c0 = max(
        (
            s
            for s in exp_d["esi"]
            if (c0, s["id"]) in exp_d["cells"] and s["chr"] == 1
        ),
        key=lambda s: abs(exp_d["cells"][(c0, s["id"])][0] / exp_d["cells"][(c0, s["id"])][1]),
    )
    target_candidates = []
    for snp in exp_d["esi"]:
        ec0 = exp_d["cells"].get((c0, snp["id"]))
        ec3 = exp_d["cells"].get((c3, snp["id"]))
        if (
            snp["chr"] == 1
            and snp["id"] != top_c0["id"]
            and ec0 is not None
            and ec3 is not None
            and (c0, snp["id"]) in out_d["cells"]
            and (c3, snp["id"]) in out_d["cells"]
            and z_pvalue(ec0[0] / ec0[1]) > P_SMR_CUTOFF
            and z_pvalue(ec3[0] / ec3[1]) > P_SMR_CUTOFF
            and abs(snp["bp"] - exp_d["epi_by_id"][c0]["bp"]) <= CIS_ITVL_KB * 1000
            and abs(snp["bp"] - exp_d["epi_by_id"][c3]["bp"]) <= CIS_ITVL_KB * 1000
        ):
            target_candidates.append(snp["id"])
    if not target_candidates:
        raise AssertionError("No weak non-top target SNP available in fixture for target-snp flags")
    target_snp = sorted(target_candidates)[len(target_candidates) // 2]

    list_dir = fixtures["list_dir"]
    lists = {
        "out_pair": write_lines(list_dir / "out_pair.txt", [c0, c2]),
        "exp_pair": write_lines(list_dir / "exp_pair.txt", [c1, c3]),
        "target_pair": write_lines(list_dir / "target_pair.txt", [f"{target_snp} {c0}", f"{target_snp} {c3}"]),
    }

    base_common = dict(exp_ids=all_exp_ids, out_ids=all_out_ids)
    e2e_specs = [
        {
            "name": "smr_e2e_base_dense",
            "besds": (fixtures["prefixes"]["exp_dense"], fixtures["prefixes"]["out_dense"]),
            "lookups": (exp_d, out_d),
            "extra": [],
            "oracle": base_common,
        },
        {
            "name": "smr_e2e_base_sparse",
            "besds": (fixtures["prefixes"]["exp_sparse"], fixtures["prefixes"]["out_sparse"]),
            "lookups": (fixtures["exp_sparse"], fixtures["out_sparse"]),
            "extra": [],
            "oracle": dict(exp_ids={p["id"] for p in fixtures["exp_sparse"]["epi"]}, out_ids={p["id"] for p in fixtures["out_sparse"]["epi"]}),
        },
        {
            "name": "smr_e2e_multi",
            "besds": (fixtures["prefixes"]["exp_dense"], fixtures["prefixes"]["out_dense"]),
            "lookups": (exp_d, out_d),
            "extra": ["--smr-multi"],
            "multi": True,
            "oracle": base_common,
        },
        {
            "name": "smr_e2e_multi_ld_multi_snp",
            "besds": (fixtures["prefixes"]["exp_dense"], fixtures["prefixes"]["out_dense"]),
            "lookups": (exp_d, out_d),
            "extra": ["--smr-multi", "--ld-multi-snp", "0.9"],
            "multi": True,
            "oracle": base_common,
        },
        {
            "name": "smr_e2e_extract_outcome_probe",
            "besds": (fixtures["prefixes"]["exp_dense"], fixtures["prefixes"]["out_dense"]),
            "lookups": (exp_d, out_d),
            "extra": ["--extract-outcome-probe", lists["out_pair"]],
            "oracle": dict(exp_ids=all_exp_ids, out_ids={c0, c2}),
            "expected_out_set": {c0, c2},
        },
        {
            "name": "smr_e2e_extract_exposure_probe",
            "besds": (fixtures["prefixes"]["exp_dense"], fixtures["prefixes"]["out_dense"]),
            "lookups": (exp_d, out_d),
            "extra": ["--extract-exposure-probe", lists["exp_pair"]],
            "oracle": dict(exp_ids={c1, c3}, out_ids=all_out_ids),
            "expected_exp_set": {c1, c3},
        },
        {
            "name": "smr_e2e_exclude_outcome_probe",
            "besds": (fixtures["prefixes"]["exp_dense"], fixtures["prefixes"]["out_dense"]),
            "lookups": (exp_d, out_d),
            "extra": ["--exclude-outcome-probe", lists["out_pair"]],
            "oracle": dict(exp_ids=all_exp_ids, out_ids=all_out_ids - {c0, c2}),
            "forbidden_out": {c0, c2},
        },
        {
            "name": "smr_e2e_exclude_exposure_probe",
            "besds": (fixtures["prefixes"]["exp_dense"], fixtures["prefixes"]["out_dense"]),
            "lookups": (exp_d, out_d),
            "extra": ["--exclude-exposure-probe", lists["exp_pair"]],
            "oracle": dict(exp_ids=all_exp_ids - {c1, c3}, out_ids=all_out_ids),
            "forbidden_exp": {c1, c3},
        },
        {
            "name": "smr_e2e_extract_single_outcome_probe",
            "besds": (fixtures["prefixes"]["exp_dense"], fixtures["prefixes"]["out_dense"]),
            "lookups": (exp_d, out_d),
            "extra": ["--extract-single-outcome-probe", c1],
            "oracle": dict(exp_ids=all_exp_ids, out_ids={c1}),
            "expected_out_set": {c1},
        },
        {
            "name": "smr_e2e_extract_single_exposure_probe",
            "besds": (fixtures["prefixes"]["exp_dense"], fixtures["prefixes"]["out_dense"]),
            "lookups": (exp_d, out_d),
            "extra": ["--extract-single-exposure-probe", c1],
            "oracle": dict(exp_ids={c1}, out_ids=all_out_ids),
            "expected_exp_set": {c1},
        },
        {
            "name": "smr_e2e_exclude_single_outcome_probe",
            "besds": (fixtures["prefixes"]["exp_dense"], fixtures["prefixes"]["out_dense"]),
            "lookups": (exp_d, out_d),
            "extra": ["--exclude-single-outcome-probe", c1],
            "oracle": dict(exp_ids=all_exp_ids, out_ids=all_out_ids - {c1}),
            "forbidden_out": {c1},
        },
        {
            "name": "smr_e2e_exclude_single_exposure_probe",
            "besds": (fixtures["prefixes"]["exp_dense"], fixtures["prefixes"]["out_dense"]),
            "lookups": (exp_d, out_d),
            "extra": ["--exclude-single-exposure-probe", c1],
            "oracle": dict(exp_ids=all_exp_ids - {c1}, out_ids=all_out_ids),
            "forbidden_exp": {c1},
        },
        {
            "name": "smr_e2e_outcome_wind_1",
            "besds": (fixtures["prefixes"]["exp_dense"], fixtures["prefixes"]["out_dense"]),
            "lookups": (exp_d, out_d),
            "extra": ["--outcome-wind", "1"],
            "oracle": dict(base_common, outcome_wind_kb=1),
            "all_diagonal": True,
        },
        {
            "name": "smr_e2e_outcome_wind_40",
            "besds": (fixtures["prefixes"]["exp_dense"], fixtures["prefixes"]["out_dense"]),
            "lookups": (exp_d, out_d),
            "extra": ["--outcome-wind", "40"],
            "oracle": dict(base_common, outcome_wind_kb=40),
        },
        {
            "name": "smr_e2e_cis_to_all",
            "besds": (fixtures["prefixes"]["exp_dense"], fixtures["prefixes"]["out_dense"]),
            "lookups": (exp_d, out_d),
            "extra": ["--cis-to-all"],
            "oracle": dict(base_common, cis2all=True),
            "require_out": {trans_id},
        },
        {
            "name": "smr_e2e_extract_target_snp_probe",
            "besds": (fixtures["prefixes"]["exp_dense"], fixtures["prefixes"]["out_dense"]),
            "lookups": (exp_d, out_d),
            "extra": ["--extract-target-snp-probe", lists["target_pair"]],
            "oracle": dict(exp_ids={c0, c3}, out_ids=all_out_ids, target_map={c0: target_snp, c3: target_snp}),
            "forced_snp": target_snp,
            "expected_exp_set": {c0, c3},
        },
        {
            "name": "smr_e2e_extract_snp_probe",
            "besds": (fixtures["prefixes"]["exp_dense"], fixtures["prefixes"]["out_dense"]),
            "lookups": (exp_d, out_d),
            "extra": ["--extract-snp-probe", lists["target_pair"]],
            "oracle": dict(exp_ids={c0, c3}, out_ids=all_out_ids, snp_map={c0: target_snp, c3: target_snp}),
            "non_forced_snp": target_snp,
            "expected_exp_set": {c0, c3},
        },
        {
            "name": "smr_e2e_sample_overlap",
            "besds": (fixtures["prefixes"]["exp_dense"], fixtures["prefixes"]["out_dense"]),
            "lookups": (exp_d, out_d),
            "extra": ["--sample-overlap"],
            "oracle": dict(base_common, sample_overlap=True),
        },
        {
            "name": "smr_e2e_sample_overlap_pmecs",
            "besds": (fixtures["prefixes"]["exp_dense"], fixtures["prefixes"]["out_dense"]),
            "lookups": (exp_d, out_d),
            "extra": ["--sample-overlap", "--pmecs", "0.1"],
            "oracle": dict(base_common, sample_overlap=True, pmecs=0.1),
        },
        {
            "name": "smr_e2e_sample_overlap_mmecs",
            "besds": (fixtures["prefixes"]["exp_dense"], fixtures["prefixes"]["out_dense"]),
            "lookups": (exp_d, out_d),
            "extra": ["--sample-overlap", "--pmecs", "0.1", "--mmecs", "14"],
            "oracle": dict(base_common, sample_overlap=True, pmecs=0.1, min_cor=14),
        },
        {
            "name": "smr_e2e_sample_overlap_mmecs_empty",
            "besds": (fixtures["prefixes"]["exp_dense"], fixtures["prefixes"]["out_dense"]),
            "lookups": (exp_d, out_d),
            "extra": ["--sample-overlap", "--mmecs", "1000"],
            "oracle": dict(base_common, sample_overlap=True, min_cor=1000),
            "allow_empty": True,
        },
    ]

    plot_specs = [
        {
            "name": "plot_triple_base",
            "besds": (fixtures["prefixes"]["exp_dense"], fixtures["prefixes"]["out_dense"]),
            "probe": c0,
            "extra": [],
        },
        {
            "name": "plot_triple_swapped",
            "besds": (fixtures["prefixes"]["out_dense"], fixtures["prefixes"]["exp_dense"]),
            "probe": c0,
            "extra": [],
        },
        {
            "name": "plot_triple_sample_overlap",
            "besds": (fixtures["prefixes"]["exp_dense"], fixtures["prefixes"]["out_dense"]),
            "probe": c1,
            "extra": ["--sample-overlap", "--pmecs", "0.05", "--mmecs", "5"],
        },
    ]
    return e2e_specs, plot_specs, target_snp, lists["target_pair"]


def passed_flags(arguments):
    return {str(item) for item in arguments if str(item).startswith("--")}


def run_all(binary, work_dir, fixtures, e2e_specs, plot_specs, target_pair_list):
    work_dir = Path(work_dir)
    label = work_dir.name
    results = {}
    executed_cases = {}
    e2e_maps = {}
    triple_sections = {}

    for spec in e2e_specs:
        name = spec["name"]
        run_dir = fresh_dir(work_dir / name)
        exp_besd, out_besd = spec["besds"]
        exp_lookup, out_lookup = spec["lookups"]
        arguments = [
            "--bfile",
            fixtures["bfile"],
            "--beqtl-summary",
            exp_besd,
            "--beqtl-summary",
            out_besd,
            "--out",
            run_dir / "res",
            *spec["extra"],
        ]
        run_smr(binary, arguments, run_dir, work_dir.parent / "logs" / label / f"{name}.log")

        expected = predict_e2e(
            exp_lookup,
            out_lookup,
            exp_ids=spec["oracle"]["exp_ids"],
            out_ids=spec["oracle"]["out_ids"],
            **{k: v for k, v in spec["oracle"].items() if k not in ("exp_ids", "out_ids")},
        )
        row_map = verify_e2e_output(
            run_dir, spec.get("multi", False), expected, exp_lookup, out_lookup, f"{label}/{name}"
        )
        if not spec.get("allow_empty") and not row_map:
            raise AssertionError(f"{label}/{name}: unexpectedly produced zero result rows")

        if "expected_exp_set" in spec and {k[0] for k in row_map} != spec["expected_exp_set"]:
            raise AssertionError(f"{label}/{name}: Expo_ID set {sorted({k[0] for k in row_map})} != {sorted(spec['expected_exp_set'])}")
        if "expected_out_set" in spec and {k[1] for k in row_map} != spec["expected_out_set"]:
            raise AssertionError(f"{label}/{name}: Outco_ID set {sorted({k[1] for k in row_map})} != {sorted(spec['expected_out_set'])}")
        if (spec.get("forbidden_exp") or set()) & {k[0] for k in row_map}:
            raise AssertionError(f"{label}/{name}: excluded exposure probe present")
        if (spec.get("forbidden_out") or set()) & {k[1] for k in row_map}:
            raise AssertionError(f"{label}/{name}: excluded outcome probe present")
        if spec.get("require_out") and not spec["require_out"].issubset({k[1] for k in row_map}):
            raise AssertionError(f"{label}/{name}: required outcome probes {spec['require_out']} missing")
        if spec.get("all_diagonal") and any(a != b for a, b in row_map):
            raise AssertionError(f"{label}/{name}: --outcome-wind 1 produced non-diagonal pairs")
        if "forced_snp" in spec and any(r["topSNP"] != spec["forced_snp"] for r in row_map.values()):
            raise AssertionError(f"{label}/{name}: --extract-target-snp-probe did not force target SNP {spec['forced_snp']}")
        if "non_forced_snp" in spec and all(r["topSNP"] == spec["non_forced_snp"] for r in row_map.values()):
            raise AssertionError(f"{label}/{name}: --extract-snp-probe unexpectedly forced target SNP")

        e2e_maps[name] = row_map
        results[name] = snapshot_bytes(run_dir)
        executed_cases[name] = ("positive", passed_flags(arguments))

    # Cross-scenario invariants that isolate each flag's incremental semantics.
    base_map = e2e_maps["smr_e2e_base_dense"]
    w1_keys = set(e2e_maps["smr_e2e_outcome_wind_1"])
    w40_keys = set(e2e_maps["smr_e2e_outcome_wind_40"])
    if not (len(w1_keys) < len(w40_keys) < len(base_map)):
        raise AssertionError(f"--outcome-wind pair counts not ordered: {len(w1_keys)}, {len(w40_keys)}, {len(base_map)}")

    cis_pairs = set(e2e_maps["smr_e2e_cis_to_all"])
    if not set(base_map).issubset(cis_pairs):
        raise AssertionError("--cis-to-all lost baseline pairs")

    so_map = e2e_maps["smr_e2e_sample_overlap"]
    if set(so_map) != set(base_map):
        raise AssertionError("--sample-overlap default changed pair set unexpectedly")
    if any(so_map[k]["b_SMR"] != base_map[k]["b_SMR"] for k in so_map):
        raise AssertionError("--sample-overlap altered point estimate b_SMR")
    if all(so_map[k]["se_SMR"] == base_map[k]["se_SMR"] for k in so_map):
        raise AssertionError("--sample-overlap did not alter any se_SMR")

    pm_map = e2e_maps["smr_e2e_sample_overlap_pmecs"]
    if set(pm_map) != set(so_map):
        raise AssertionError("--pmecs 0.1 unexpectedly changed pair set from --sample-overlap")
    if all(pm_map[k]["se_SMR"] == so_map[k]["se_SMR"] for k in pm_map):
        raise AssertionError("--pmecs 0.1 did not change theta-adjusted se_SMR")
    for k in pm_map:
        assert_close(pm_map[k]["b_SMR"], so_map[k]["b_SMR"], "pmecs b_SMR invariance", rel_tol=1e-6, abs_tol=1e-8)

    mm_map = e2e_maps["smr_e2e_sample_overlap_mmecs"]
    if not (mm_map and set(mm_map) < set(pm_map)):
        raise AssertionError("--mmecs 14 did not strictly reduce the --pmecs 0.1 pair set")
    for k in mm_map:
        assert_close(mm_map[k]["se_SMR"], pm_map[k]["se_SMR"], "mmecs common-pair se_SMR", rel_tol=1e-6, abs_tol=1e-9)

    multi_map = e2e_maps["smr_e2e_multi"]
    ld_map = e2e_maps["smr_e2e_multi_ld_multi_snp"]
    if set(multi_map) != set(ld_map):
        raise AssertionError("--ld-multi-snp changed multi-SNP pair set unexpectedly")
    changed_multi_p = sum(1 for k in multi_map if multi_map[k]["p_SMR_multi"] != ld_map[k]["p_SMR_multi"])
    if changed_multi_p < 3:
        raise AssertionError(f"--ld-multi-snp changed too few p_SMR_multi values ({changed_multi_p})")
    if any(multi_map[k]["topSNP"] != ld_map[k]["topSNP"] for k in multi_map):
        raise AssertionError("--ld-multi-snp changed multi-SNP topSNP")

    for spec in plot_specs:
        name = spec["name"]
        run_dir = fresh_dir(work_dir / name)
        first_besd, second_besd = spec["besds"]
        arguments = [
            "--bfile",
            fixtures["bfile"],
            "--gwas-summary",
            fixtures["gwas"],
            "--beqtl-summary",
            first_besd,
            "--beqtl-summary",
            second_besd,
            "--plot",
            "--probe",
            spec["probe"],
            "--probe-wind",
            str(PLOT_PROBE_WIND_KB),
            "--gene-list",
            fixtures["gene_anno"],
            "--out",
            run_dir / "res",
            *spec["extra"],
        ]
        run_smr(binary, arguments, run_dir, work_dir.parent / "logs" / label / f"{name}.log")
        m_lookup = read_besd_lookup(first_besd)
        e_lookup = read_besd_lookup(second_besd)
        sections = verify_triple_plot(
            run_dir,
            spec["probe"],
            m_lookup,
            e_lookup,
            fixtures["annotations"],
            fixtures["gwas_rows"],
            f"{label}/{name}",
        )
        triple_sections[name] = sections
        results[name] = snapshot_bytes(run_dir)
        executed_cases[name] = ("positive", passed_flags(arguments))

    # Swapping dual --beqtl-summary order must swap $mQTL and $eQTL data tracks.
    base_m = block_beta_se_map(triple_sections["plot_triple_base"]["$mQTL"][1])
    base_e = block_beta_se_map(triple_sections["plot_triple_base"]["$eQTL"][1])
    swap_m = block_beta_se_map(triple_sections["plot_triple_swapped"]["$mQTL"][1])
    swap_e = block_beta_se_map(triple_sections["plot_triple_swapped"]["$eQTL"][1])
    common_e = set(base_e) & set(swap_m)
    common_m = set(base_m) & set(swap_e)
    if len(common_e) < 20 or len(common_m) < 20:
        raise AssertionError("plot_triple swap shares too few cells to verify track exchange")
    for key in common_e:
        assert_close(swap_m[key][0], base_e[key][0], "swapped mQTL b vs base eQTL b", rel_tol=2e-4, abs_tol=1e-5)
        assert_close(swap_m[key][1], base_e[key][1], "swapped mQTL se vs base eQTL se", rel_tol=2e-4, abs_tol=1e-5)
    for key in common_m:
        assert_close(swap_e[key][0], base_m[key][0], "swapped eQTL b vs base mQTL b", rel_tol=2e-4, abs_tol=1e-5)
        assert_close(swap_e[key][1], base_m[key][1], "swapped eQTL se vs base mQTL se", rel_tol=2e-4, abs_tol=1e-5)

    neg_name = "plot_triple_extract_target_snp_probe_rejected"
    neg_dir = fresh_dir(work_dir / neg_name)
    neg_arguments = [
        "--bfile",
        fixtures["bfile"],
        "--gwas-summary",
        fixtures["gwas"],
        "--beqtl-summary",
        fixtures["prefixes"]["exp_dense"],
        "--beqtl-summary",
        fixtures["prefixes"]["out_dense"],
        "--plot",
        "--probe",
        plot_specs[0]["probe"],
        "--probe-wind",
        str(PLOT_PROBE_WIND_KB),
        "--gene-list",
        fixtures["gene_anno"],
        "--out",
        neg_dir / "res",
        "--extract-target-snp-probe",
        target_pair_list,
    ]
    neg_result = run_smr(
        binary,
        neg_arguments,
        neg_dir,
        work_dir.parent / "logs" / label / f"{neg_name}.log",
        expected_returncode=1,
    )
    if "can't be applied for the time being" not in (neg_result.stdout + neg_result.stderr):
        raise AssertionError(f"{label}/{neg_name}: unexpected rejection diagnostic: {neg_result.stdout[-500:]}")
    neg_artifacts = snapshot_bytes(neg_dir)
    if neg_artifacts:
        raise AssertionError(f"{label}/{neg_name}: rejected plot_triple wrote files {sorted(neg_artifacts)}")
    results[neg_name] = neg_artifacts
    executed_cases[neg_name] = ("negative", passed_flags(neg_arguments))

    return results, executed_cases


def run_degenerate_sample_overlap(binary, fixtures, work_dir):
    """Perfect null-z correlation must not turn a zero delta variance into NaN."""
    run_dir = fresh_dir(work_dir)
    manifest = fixtures["manifest"]
    snp_by_id = {snp["id"]: snp for snp in manifest["snp"]}
    snp_ids = [f"rs{index}" for index in range(1000, 1005)]
    snps = []
    for snp_id in snp_ids:
        source = snp_by_id[snp_id]
        snps.append(
            {
                "chr": source["chr"],
                "id": snp_id,
                "gd": 0,
                "bp": source["bp"],
                "a1": source["A1"],
                "a2": source["A2"],
                "freq": source["freq"],
            }
        )
    source_probe = next(probe for probe in manifest["probe"] if probe["probe_id"] == "PROBE1")
    probes = [
        {
            "chr": source_probe["chr"],
            "id": source_probe["probe_id"],
            "gd": 0,
            "bp": source_probe["bp"],
            "gene": source_probe["gene"],
            "orien": source_probe["orientation"],
        }
    ]

    null_exp_z = [f32(value) for value in (
        -0.9952932596206665,
        0.9937006235122681,
        0.3602815270423889,
        0.41197097301483154,
    )]
    null_out_z = [f32(0.3 * value) for value in null_exp_z]
    exp_cells = {(0, 0): (10.0, 1.0)}
    out_cells = {(0, 0): (10.0, 1.0)}
    for snp_index, (exp_z, out_z) in enumerate(zip(null_exp_z, null_out_z), start=1):
        exp_cells[(0, snp_index)] = (exp_z, 1.0)
        out_cells[(0, snp_index)] = (out_z, 1.0)
    write_dense_besd(run_dir / "exp", snps, probes, exp_cells)
    write_dense_besd(run_dir / "outcome", snps, probes, out_cells)

    count = len(null_exp_z)
    exp_mean = sum(null_exp_z) / count
    out_mean = sum(null_out_z) / count
    exp_var = sum((value - exp_mean) ** 2 for value in null_exp_z) / (count - 1.0)
    out_var = sum((value - out_mean) ** 2 for value in null_out_z) / (count - 1.0)
    covariance = sum(
        (exp_z - exp_mean) * (out_z - out_mean)
        for exp_z, out_z in zip(null_exp_z, null_out_z)
    ) / (count - 1.0)
    unbounded_theta = covariance / math.sqrt(exp_var * out_var)
    unbounded_variance = 0.01 + 0.01 - 2.0 * unbounded_theta * 10.0 / 1000.0
    if unbounded_theta <= 1.0 or unbounded_variance >= 0.0:
        raise AssertionError("Degenerate overlap fixture no longer exercises upward correlation rounding")

    arguments = [
        "--bfile", fixtures["bfile"],
        "--beqtl-summary", run_dir / "exp",
        "--beqtl-summary", run_dir / "outcome",
        "--sample-overlap",
        "--heidi-off",
        "--out", run_dir / "res",
    ]
    run_smr(binary, arguments, run_dir, run_dir / "run.log")
    _, rows = read_table(run_dir / "res.smr")
    if len(rows) != 1:
        raise AssertionError(f"Degenerate overlap returned {len(rows)} rows, expected one")
    row = rows[0]
    if row["topSNP"] != "rs1000":
        raise AssertionError(f"Degenerate overlap selected unexpected top SNP {row['topSNP']}")
    for column, expected in (("b_SMR", 1.0), ("se_SMR", 0.0), ("p_SMR", 0.0)):
        value = float(row[column])
        if not math.isfinite(value) or value != expected:
            raise AssertionError(f"Degenerate overlap {column}={row[column]}, expected finite {expected}")


def verify_ledger_references(executed_cases):
    for flag, refs in LEDGER_CASES_BY_FLAG.items():
        for scenario, kind in refs:
            if scenario not in executed_cases:
                raise AssertionError(f"Ledger scenario did not execute: {scenario}")
            actual_kind, actual_flags = executed_cases[scenario]
            if actual_kind != kind:
                raise AssertionError(f"Ledger kind mismatch for {scenario}: {actual_kind} != {kind}")
            if flag not in actual_flags:
                raise AssertionError(f"Scenario {scenario} did not pass referenced flag {flag}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--smr", required=True, type=Path)
    parser.add_argument("--work-dir", required=True, type=Path)
    parser.add_argument(
        "--reference",
        type=Path,
        default=os.environ.get("SMR_REFERENCE_BINARY") or None,
    )
    parser.add_argument("--seed", type=int, default=20261222)
    parser.add_argument("--individuals", type=int, default=80)
    args = parser.parse_args()

    work_dir = fresh_dir(args.work_dir)
    fixtures = prepare_fixtures(args.smr.resolve(), work_dir, args.seed, args.individuals)
    e2e_specs, plot_specs, target_snp, target_pair_list = build_scenarios(fixtures)

    candidate_dir = fresh_dir(work_dir / "candidate")
    candidate, candidate_cases = run_all(
        args.smr.resolve(), candidate_dir, fixtures, e2e_specs, plot_specs, target_pair_list
    )
    verify_ledger_references(candidate_cases)
    run_degenerate_sample_overlap(
        args.smr.resolve(), fixtures, work_dir / "degenerate_sample_overlap"
    )

    positive_count = sum(1 for kind, _ in candidate_cases.values() if kind == "positive")
    negative_count = sum(1 for kind, _ in candidate_cases.values() if kind == "negative")
    byte_checked = 0
    if args.reference is not None:
        reference_dir = fresh_dir(work_dir / "reference")
        reference, reference_cases = run_all(
            args.reference.resolve(), reference_dir, fixtures, e2e_specs, plot_specs, target_pair_list
        )
        if reference_cases != candidate_cases:
            raise AssertionError("Candidate and reference executed case sets/kinds differ")
        if set(candidate) != set(reference):
            raise AssertionError(f"Candidate/reference scenario sets differ: {set(candidate) ^ set(reference)}")
        for name in sorted(candidate):
            if set(candidate[name]) != set(reference[name]):
                raise AssertionError(
                    f"{name}: artifact path sets differ: {set(candidate[name]) ^ set(reference[name])}"
                )
            for relpath, content in candidate[name].items():
                if content != reference[name][relpath]:
                    raise AssertionError(f"{name}: candidate differs from reference binary: {relpath}")
                byte_checked += 1

    mode = f"{byte_checked} byte-checked artifacts vs reference" if args.reference is not None else "reference diff skipped"
    print(
        f"SMR e2e/plot_triple regression passed: {positive_count} positive and {negative_count} negative "
        f"independent scenarios ({mode}); {len(LEDGER_CASES_BY_FLAG)} ledger-referenced flags"
    )
    print("Referenced flags:", ", ".join(sorted(LEDGER_CASES_BY_FLAG)))


if __name__ == "__main__":
    main()
