#!/usr/bin/env python3
"""Optional-path regression for smr_trans_region, smr_e2e and plot_newheidi/plot_triple.

The suite reuses the deterministic synthetic fixture and the independent e2e /
analysis oracles from the existing regression scripts.  It targets optional
workflow paths not exercised by the existing suites: trans-wind boundaries,
target/ref SNP forcing and misses, extract/exclude probe/SNP/genes, cis-to-all
combinations, sample-overlap minCor boundaries, new/legacy HEIDI thresholds,
LD-window boundaries, missing frequencies, probe-window edges, multi/empty gene
annotations and the main validation/error diagnostics.

Usage:
    python3 tests/run_optional_workflow_regression.py --smr build/Release/smr \\
        --work-dir /tmp/opencode/smr-optional-workflow-regression \\
        [--reference /path/to/reference/smr]

Suggested CTest registration name: regression.optional_workflows.
"""

import argparse
import itertools
import math
import os
import shutil
import sys
from pathlib import Path
from statistics import NormalDist

SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from run_analysis_regression import TRANS_HEADER, parse_plot_file
from run_data_management_regression import write_dense_besd, write_sparse_besd
from run_e2e_regression import (
    parse_triple_plot,
    predict_e2e,
    prepare_fixtures,
    read_besd_lookup,
    verify_e2e_output,
    verify_triple_plot,
)
from run_regression import (
    assert_close,
    read_table,
    run_command,
)

P_SMR_CUTOFF = 5.0e-8
CIS_ITVL_KB = 2000
TRANS_THRESHOLD = 5.0e-8


def f32(value):
    import struct

    return struct.unpack("=f", struct.pack("=f", float(value)))[0]


def sidecar(prefix, suffix):
    return Path(str(prefix) + suffix)


def fresh_dir(path):
    path = Path(path)
    if path.exists():
        shutil.rmtree(path)
    path.mkdir(parents=True, exist_ok=True)
    return path


def symlink_to_full(path):
    # Returns False without linking when /dev/full is unavailable (e.g. on macOS).
    if not Path("/dev/full").exists():
        return False
    Path(path).symlink_to("/dev/full")
    return True


def write_lines(path, lines):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("".join(f"{line}\n" for line in lines), encoding="utf-8")
    return path


def snapshot_files(directory):
    directory = Path(directory)
    return {
        path.relative_to(directory).as_posix(): path.read_bytes()
        for path in sorted(directory.rglob("*"))
        if path.is_file()
    }


def z_pvalue(z_value):
    return math.erfc(abs(z_value) / math.sqrt(2.0))


def max_abs_index(values):
    if not values:
        raise AssertionError("max_abs_index called with an empty sequence")
    idx = 0
    cmp_value = abs(values[0])
    for index in range(1, len(values)):
        value = abs(values[index])
        if cmp_value - value < 1e-6:
            cmp_value = value
            idx = index
    return idx


def read_annotations(path):
    annotations = []
    for line in Path(path).read_text(encoding="utf-8").splitlines():
        if not line.strip():
            continue
        fields = line.split()
        annotations.append((int(fields[0]), int(fields[1]), int(fields[2]), fields[3], fields[4]))
    return annotations


def gwas_map_from_rows(rows):
    return {row["SNP"]: row for row in rows}


def filter_lookup(lookup, snp_ids=None, probe_ids=None):
    epi = [probe for probe in lookup["epi"] if probe_ids is None or probe["id"] in probe_ids]
    esi = [snp for snp in lookup["esi"] if snp_ids is None or snp["id"] in snp_ids]
    allowed_probes = {probe["id"] for probe in epi}
    allowed_snps = {snp["id"] for snp in esi}
    filtered = dict(lookup)
    filtered["epi"] = epi
    filtered["esi"] = esi
    filtered["epi_by_id"] = {probe["id"]: probe for probe in epi}
    filtered["esi_by_id"] = {snp["id"]: snp for snp in esi}
    filtered["cells"] = {
        key: value
        for key, value in lookup["cells"].items()
        if key[0] in allowed_probes and key[1] in allowed_snps
    }
    return filtered


def copy_besd_with_esi_freq(source_prefix, destination_prefix, mutate):
    source_prefix = Path(source_prefix)
    destination_prefix = Path(destination_prefix)
    destination_prefix.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(sidecar(source_prefix, ".besd"), sidecar(destination_prefix, ".besd"))
    shutil.copy2(sidecar(source_prefix, ".epi"), sidecar(destination_prefix, ".epi"))
    lines = sidecar(source_prefix, ".esi").read_text(encoding="utf-8").splitlines()
    mutated = []
    for index, line in enumerate(lines):
        fields = line.split("\t")
        new_freq = mutate(index, fields[1], fields[6])
        if new_freq is not None:
            fields[6] = str(new_freq)
        mutated.append("\t".join(fields))
    write_lines(sidecar(destination_prefix, ".esi"), mutated)


def write_gwas_variant(source_gwas, destination, mutate):
    lines = Path(source_gwas).read_text(encoding="utf-8").splitlines()
    output = [lines[0]]
    for index, line in enumerate(lines[1:]):
        fields = line.split("\t")
        new_freq = mutate(index, fields[0], fields[3])
        if new_freq is not None:
            fields[3] = str(new_freq)
        output.append("\t".join(fields))
    write_lines(destination, output)
    return Path(destination)


def maf_allowed_snps(manifest, threshold):
    allowed = set()
    removed = set()
    for index, snp in enumerate(manifest["snp"]):
        dosages = manifest["dosages"][index]
        observed = [value for value in dosages if value is not None]
        freq = sum(observed) / (2.0 * len(observed))
        if freq <= threshold or (1.0 - freq) <= threshold:
            removed.add(snp["id"])
        else:
            allowed.add(snp["id"])
    return allowed, removed


def frequency_map(manifest):
    result = {}
    for index, snp in enumerate(manifest["snp"]):
        dosages = manifest["dosages"][index]
        observed = [value for value in dosages if value is not None]
        result[snp["id"]] = sum(observed) / (2.0 * len(observed))
    return result


def single_snp_smr(cell, gwas_row):
    # smr_heidi_trans_region_func stores beta/se/freq/byz/seyz/pyz as float32
    # in info4trans; model that quantization in the independent oracle.
    bx, sex = f32(cell[0]), f32(cell[1])
    by, sey = f32(gwas_row["b"]), f32(gwas_row["se"])
    b_smr = by / bx
    se_smr = math.sqrt(
        (sey * sey * bx * bx + sex * sex * by * by) / (bx * bx * bx * bx)
    )
    return {
        "b_GWAS": by,
        "se_GWAS": sey,
        "p_GWAS": f32(gwas_row["p"]),
        "b_eQTL": bx,
        "se_eQTL": sex,
        "p_eQTL": z_pvalue(bx / sex),
        "b_SMR": b_smr,
        "se_SMR": se_smr,
        "p_SMR": z_pvalue(b_smr / se_smr),
    }


def trans_candidates(lookup, gwas_map, probe_id, allowed_snp_ids=None, excluded_snp_ids=()):
    probe = lookup["epi_by_id"][probe_id]
    candidates = []
    for snp in lookup["esi"]:
        if allowed_snp_ids is not None and snp["id"] not in allowed_snp_ids:
            continue
        if snp["id"] in excluded_snp_ids:
            continue
        cell = lookup["cells"].get((probe_id, snp["id"]))
        gwas_row = gwas_map.get(snp["id"])
        if cell is None or gwas_row is None:
            continue
        if snp["chr"] == probe["chr"] and abs(snp["bp"] - probe["bp"]) <= CIS_ITVL_KB * 1000:
            continue
        candidates.append((snp, cell, gwas_row))
    return candidates


def expected_trans_row(
    lookup,
    gwas_map,
    probe_id,
    allowed_snp_ids=None,
    excluded_snp_ids=(),
    target_snp=None,
    opt=False,
    p_trans=TRANS_THRESHOLD,
    p_smr=P_SMR_CUTOFF,
    require_region=True,
):
    probe = lookup["epi_by_id"][probe_id]
    candidates = trans_candidates(lookup, gwas_map, probe_id, allowed_snp_ids, excluded_snp_ids)
    if not candidates:
        return None
    significant = [
        item for item in candidates if z_pvalue(item[1][0] / item[1][1]) <= p_trans
    ]
    if require_region and not significant:
        return None
    pool = significant if significant else candidates
    if target_snp is not None:
        matching = [item for item in candidates if item[0]["id"] == target_snp]
        if not matching:
            return None
        top = matching[0]
    elif opt:
        z_candid = [
            item for item in candidates if z_pvalue(item[1][0] / item[1][1]) <= p_smr
        ]
        if not z_candid:
            return None
        best = None
        best_score = None
        for item in z_candid:
            z_e = item[1][0] / item[1][1]
            z_y = float(item[2]["b"]) / float(item[2]["se"])
            score = (z_e * z_e * z_y * z_y) / (z_e * z_e + z_y * z_y)
            if best_score is None or score > best_score:
                best_score = score
                best = item
        top = best
    else:
        z_pool = [item[1][0] / item[1][1] for item in pool]
        top = pool[max_abs_index(z_pool)]
    snp, cell, gwas_row = top
    expected = single_snp_smr(cell, gwas_row)
    expected.update(
        {
            "probeID": probe_id,
            "ProbeChr": probe["chr"],
            "Gene": probe["gene"],
            "Probe_bp": probe["bp"],
            "topSNP": snp["id"],
            "topSNP_chr": snp["chr"],
            "topSNP_bp": snp["bp"],
            "A1": snp["a1"],
            "A2": snp["a2"],
            "Freq": snp["freq"],
            "trans_chr": snp["chr"],
        }
    )
    return expected


def expected_trans_wind_zero_rows(lookup, gwas_map, probe_id, p_trans=TRANS_THRESHOLD, p_smr=P_SMR_CUTOFF):
    candidates = trans_candidates(lookup, gwas_map, probe_id)
    significant = [
        item for item in candidates if z_pvalue(item[1][0] / item[1][1]) <= p_trans
    ]
    significant.sort(key=lambda item: (item[0]["chr"], item[0]["bp"]))
    rows = []
    probe = lookup["epi_by_id"][probe_id]
    for snp, cell, gwas_row in significant:
        expected = single_snp_smr(cell, gwas_row)
        expected.update(
            {
                "probeID": probe_id,
                "ProbeChr": probe["chr"],
                "Gene": probe["gene"],
                "Probe_bp": probe["bp"],
                "topSNP": snp["id"],
                "topSNP_chr": snp["chr"],
                "topSNP_bp": snp["bp"],
                "A1": snp["a1"],
                "A2": snp["a2"],
                "Freq": snp["freq"],
                "trans_chr": snp["chr"],
                "trans_leftBound": snp["bp"],
                "trans_rightBound": snp["bp"],
            }
        )
        rows.append(expected)
    return rows


def verify_trans_output(
    cwd,
    expected_rows,
    label,
    expected_empty=False,
    expect_freq_na=False,
    expect_heidi_na=False,
    check_region_contains=False,
):
    path = Path(cwd) / "res.smr"
    if not path.is_file():
        raise AssertionError(f"{label}: missing {path}")
    header, rows = read_table(path)
    if header != TRANS_HEADER:
        raise AssertionError(f"{label}: unexpected trans header {header}")
    if expected_empty:
        if rows:
            raise AssertionError(f"{label}: expected no rows, got {len(rows)}")
        return rows
    if len(rows) != len(expected_rows):
        raise AssertionError(
            f"{label}: expected {len(expected_rows)} rows, got {len(rows)}: {rows[:3]}"
        )
    keyed_rows = {(row["probeID"], row["topSNP"], row["topSNP_bp"]): row for row in rows}
    if len(keyed_rows) != len(rows):
        raise AssertionError(f"{label}: duplicate trans row keys")
    for expected in expected_rows:
        key = (expected["probeID"], expected["topSNP"], str(expected["topSNP_bp"]))
        if key not in keyed_rows:
            raise AssertionError(f"{label}: missing trans row {key}; got {sorted(keyed_rows)}")
        row = keyed_rows[key]
        if (
            int(row["ProbeChr"]) != expected["ProbeChr"]
            or row["Gene"] != expected["Gene"]
            or int(row["Probe_bp"]) != expected["Probe_bp"]
            or int(row["topSNP_chr"]) != expected["topSNP_chr"]
            or int(row["topSNP_bp"]) != expected["topSNP_bp"]
            or row["A1"] != expected["A1"]
            or row["A2"] != expected["A2"]
            or int(row["trans_chr"]) != expected["trans_chr"]
        ):
            raise AssertionError(f"{label} {key}: metadata mismatch {row}")
        if expect_freq_na or abs(float(expected["Freq"]) + 9) < 1e-6:
            if row["Freq"] != "-9":
                raise AssertionError(f"{label} {key}: expected missing Freq -9, got {row['Freq']}")
        else:
            assert_close(row["Freq"], expected["Freq"], f"{label} {key} Freq", rel_tol=2e-4, abs_tol=2e-5)
        for column in ("b_GWAS", "se_GWAS", "b_eQTL", "se_eQTL", "b_SMR", "se_SMR"):
            assert_close(row[column], expected[column], f"{label} {key} {column}", rel_tol=2e-4, abs_tol=1e-5)
        for column in ("p_GWAS", "p_eQTL", "p_SMR"):
            value = float(row[column])
            if not math.isfinite(value) or value <= 0.0 or value > 1.0:
                raise AssertionError(f"{label} {key}: invalid {column} {row[column]}")
            assert_close(value, expected[column], f"{label} {key} {column}", rel_tol=2e-4, abs_tol=0.0)
        if "trans_leftBound" in expected and "trans_rightBound" in expected:
            if (
                int(row["trans_leftBound"]) != expected["trans_leftBound"]
                or int(row["trans_rightBound"]) != expected["trans_rightBound"]
            ):
                raise AssertionError(
                    f"{label} {key}: bounds ({row['trans_leftBound']},{row['trans_rightBound']}) "
                    f"!= ({expected['trans_leftBound']},{expected['trans_rightBound']})"
                )
        elif check_region_contains:
            left, right = int(row["trans_leftBound"]), int(row["trans_rightBound"])
            if not (left <= int(row["topSNP_bp"]) <= right):
                raise AssertionError(f"{label} {key}: topSNP outside trans bounds [{left},{right}]")
        if expect_heidi_na:
            if row["p_HEIDI"] != "NA" or row["nsnp_HEIDI"] != "NA":
                raise AssertionError(f"{label} {key}: expected NA HEIDI columns, got {row['p_HEIDI']}/{row['nsnp_HEIDI']}")
        else:
            if row["p_HEIDI"] != "NA":
                p_het = float(row["p_HEIDI"])
                if not math.isfinite(p_het) or not 0.0 <= p_het <= 1.0:
                    raise AssertionError(f"{label} {key}: invalid p_HEIDI {row['p_HEIDI']}")
            if row["nsnp_HEIDI"] != "NA" and int(row["nsnp_HEIDI"]) <= 0:
                raise AssertionError(f"{label} {key}: invalid nsnp_HEIDI {row['nsnp_HEIDI']}")
    return rows


def oracle_plot_newheidi_probes(
    lookup,
    gwas_map,
    probe_ids,
    allowed_snp_ids=None,
    target_snp=None,
    sample_overlap=None,
    p_smr=P_SMR_CUTOFF,
    cis_itvl_kb=CIS_ITVL_KB,
):
    results = {}
    for probe_id in probe_ids:
        probe = lookup["epi_by_id"][probe_id]
        candidates = []
        for snp in lookup["esi"]:
            if allowed_snp_ids is not None and snp["id"] not in allowed_snp_ids:
                continue
            if snp["chr"] != probe["chr"]:
                continue
            if abs(snp["bp"] - probe["bp"]) > cis_itvl_kb * 1000:
                continue
            cell = lookup["cells"].get((probe_id, snp["id"]))
            gwas_row = gwas_map.get(snp["id"])
            if cell is None or gwas_row is None:
                continue
            candidates.append((snp, cell, gwas_row))
        if not candidates:
            continue
        if target_snp is not None:
            matching = [item for item in candidates if item[0]["id"] == target_snp]
            if not matching:
                continue
            top = matching[0]
        else:
            zs = [item[1][0] / item[1][1] for item in candidates]
            top = candidates[max_abs_index(zs)]
            if z_pvalue(float(top[1][0]) / float(top[1][1])) > p_smr:
                continue
        theta = None
        if sample_overlap is not None:
            pmecs, min_cor = sample_overlap
            if pmecs <= 0.0:
                zmecs = 0.0
            else:
                zmecs = NormalDist().inv_cdf(1.0 - pmecs / 2.0)
            zxz = []
            zyz = []
            for _, cell, gwas_row in candidates:
                z1 = float(cell[0]) / float(cell[1])
                z2 = float(gwas_row["b"]) / float(gwas_row["se"])
                if abs(z1) < zmecs and abs(z2) < zmecs:
                    zxz.append(z1)
                    zyz.append(z2)
            if len(zxz) < min_cor:
                continue
            if len(zxz) < 2:
                raise AssertionError(f"{probe_id}: sample-overlap oracle needs >=2 null SNPs")
            mean_x = sum(zxz) / len(zxz)
            mean_y = sum(zyz) / len(zyz)
            cov = sum((x - mean_x) * (y - mean_y) for x, y in zip(zxz, zyz))
            var_x = sum((x - mean_x) ** 2 for x in zxz)
            var_y = sum((y - mean_y) ** 2 for y in zyz)
            theta = cov / math.sqrt(var_x * var_y)
        bx, sex = float(top[1][0]), float(top[1][1])
        by, sey = float(top[2]["b"]), float(top[2]["se"])
        b_smr = by / bx
        variance = sey * sey / (bx * bx) + sex * sex * by * by / (bx ** 4)
        if theta is not None:
            variance -= 2.0 * theta * sey * sex * by / (bx ** 3)
        if variance <= 0.0:
            raise AssertionError(f"{probe_id}: non-positive sample-overlap SMR variance")
        se_smr = math.sqrt(variance)
        results[probe_id] = {
            "top_snp": top[0]["id"],
            "b_smr": b_smr,
            "se_smr": se_smr,
            "p_smr": z_pvalue(b_smr / se_smr),
        }
    return results


def verify_newheidi_plot(
    cwd,
    out_name,
    target_probe,
    lookup,
    gwas_rows,
    annotations,
    window_kb,
    expected_probe_ids,
    expected_probe_stats=None,
    allowed_snp_ids=None,
    expect_gene_section=True,
    expected_na_phet=None,
    label="plot_newheidi",
    extra_check=None,
    prefix="plot_newheidi",
):
    plot_path = Path(cwd) / "plot" / f"{out_name}.{target_probe}.txt"
    if not plot_path.is_file() or plot_path.stat().st_size == 0:
        raise AssertionError(f"{label}: missing or empty plot file {plot_path}")
    sections = parse_plot_file(plot_path)
    expected_tags = {"$probe", "$SNP", "$GWAS", "$eQTL"}
    if expect_gene_section:
        expected_tags.add("$Gene")
    if set(sections) != expected_tags:
        raise AssertionError(f"{label}: plot sections {sorted(sections)} != {sorted(expected_tags)}")

    probe_meta = lookup["epi_by_id"]
    target = probe_meta[target_probe]
    target_bp = target["bp"]
    target_chr = target["chr"]
    plot_from = max(0, target_bp - window_kb * 1000)
    plot_to = target_bp + window_kb * 1000
    orientation = read_epi_orientations_from_lookup(lookup)
    annotations_map = {entry[3]: entry for entry in annotations}

    probe_header, probe_rows = sections["$probe"]
    if probe_header != [str(len(probe_rows)), target_probe]:
        raise AssertionError(f"{label}: malformed $probe header {probe_header}")
    if len(probe_rows) != len(expected_probe_ids):
        raise AssertionError(
            f"{label}: plotted probes {len(probe_rows)} != expected {len(expected_probe_ids)}: {probe_rows}"
        )
    actual_ids = [row[0] for row in probe_rows]
    if len(actual_ids) != len(set(actual_ids)) or set(actual_ids) != set(expected_probe_ids):
        raise AssertionError(f"{label}: plotted probe IDs {actual_ids} != {sorted(expected_probe_ids)}")
    for row in probe_rows:
        if len(row) != 9:
            raise AssertionError(f"{label}: malformed $probe row {row}")
        probe_id = row[0]
        probe = probe_meta[probe_id]
        if (
            int(row[1]) != probe["chr"]
            or int(row[2]) != probe["bp"]
            or row[3] != probe["gene"]
            or row[6] != orientation[probe_id]
        ):
            raise AssertionError(f"{label} {probe_id}: $probe metadata mismatch {row}")
        annotation = annotations_map.get(probe["gene"])
        if annotation is None:
            if row[4] != "NA" or row[5] != "NA":
                raise AssertionError(f"{label} {probe_id}: expected NA gene coords, got {row[4]}/{row[5]}")
        else:
            if row[4] != str(annotation[1]) or row[5] != str(annotation[2]):
                raise AssertionError(f"{label} {probe_id}: gene coords mismatch {row}")
        p_smr = float(row[7])
        if not math.isfinite(p_smr) or not 0.0 < p_smr <= 1.0:
            raise AssertionError(f"{label} {probe_id}: invalid p_SMR {row[7]}")
        if expected_probe_stats is not None:
            assert_close(
                p_smr,
                expected_probe_stats[probe_id]["p_smr"],
                f"{label} {probe_id} p_SMR",
                rel_tol=6e-4,
                abs_tol=1e-45,
            )
        if row[8] == "NA":
            if expected_na_phet is not None and probe_id not in expected_na_phet:
                raise AssertionError(f"{label} {probe_id}: unexpected NA p_HEIDI")
        else:
            p_het = float(row[8])
            if not math.isfinite(p_het) or not 0.0 <= p_het <= 1.0:
                raise AssertionError(f"{label} {probe_id}: invalid p_HEIDI {row[8]}")
            if expected_na_phet is not None and probe_id in expected_na_phet:
                raise AssertionError(f"{label} {probe_id}: expected NA p_HEIDI, got {row[8]}")

    gwas_map = gwas_map_from_rows(gwas_rows)
    common_snps = []
    for snp in lookup["esi"]:
        if snp["chr"] != target_chr:
            continue
        if allowed_snp_ids is not None and snp["id"] not in allowed_snp_ids:
            continue
        if snp["id"] in gwas_map:
            common_snps.append(snp)
    common_by_id = {snp["id"]: snp for snp in common_snps}
    expected_snp_ids = set()
    for probe_id in expected_probe_ids:
        for snp in common_snps:
            if (probe_id, snp["id"]) in lookup["cells"]:
                expected_snp_ids.add(snp["id"])
    expected_snp_ids.update(
        snp["id"]
        for snp in common_snps
        if plot_from <= snp["bp"] <= plot_to
    )

    snp_header, snp_rows = sections["$SNP"]
    if len(snp_rows) != int(snp_header[0]) or not snp_rows:
        raise AssertionError(f"{label}: $SNP count mismatch")
    snp_ids = [row[0] for row in snp_rows]
    if len(snp_ids) != len(set(snp_ids)) or set(snp_ids) != expected_snp_ids:
        missing = sorted(expected_snp_ids - set(snp_ids))[:8]
        extra = sorted(set(snp_ids) - expected_snp_ids)[:8]
        raise AssertionError(f"{label}: $SNP IDs mismatch missing={missing} extra={extra}")
    snp_bps = [int(row[2]) for row in snp_rows]
    if any(int(row[1]) != target_chr or len(row) != 5 for row in snp_rows):
        raise AssertionError(f"{label}: malformed $SNP rows")
    if any(bp > next_bp for bp, next_bp in itertools.pairwise(snp_bps)):
        raise AssertionError(f"{label}: $SNP rows not sorted by BP")
    for row in snp_rows:
        snp = common_by_id.get(row[0])
        if snp is None:
            raise AssertionError(f"{label}: unexpected $SNP row {row}")
        if int(row[2]) != snp["bp"] or row[3] != snp["a1"] or row[4] != snp["a2"]:
            raise AssertionError(f"{label}: $SNP metadata mismatch for {row[0]}: {row}")

    gwas_header, gwas_plot_rows = sections["$GWAS"]
    expected_gwas_plot = [
        snp
        for snp in common_snps
        if plot_from <= snp["bp"] <= plot_to
    ]
    if len(gwas_plot_rows) != int(gwas_header[0]) or len(gwas_plot_rows) != len(expected_gwas_plot):
        raise AssertionError(f"{label}: $GWAS row count mismatch {len(gwas_plot_rows)} != {len(expected_gwas_plot)}")
    if {row[0] for row in gwas_plot_rows} != {snp["id"] for snp in expected_gwas_plot}:
        raise AssertionError(f"{label}: $GWAS SNP set mismatch")
    for row in gwas_plot_rows:
        if len(row) != 3 or row[0] not in gwas_map or row[0] not in snp_ids:
            raise AssertionError(f"{label}: malformed $GWAS row {row}")
        source = gwas_map[row[0]]
        assert_close(row[1], source["b"], f"{label} GWAS b {row[0]}", rel_tol=2e-4, abs_tol=1e-6)
        assert_close(row[2], source["se"], f"{label} GWAS se {row[0]}", rel_tol=2e-4, abs_tol=1e-7)

    eqtl_header, eqtl_blocks = sections["$eQTL"]
    if int(eqtl_header[0]) != len(eqtl_blocks) or set(eqtl_blocks) != set(expected_probe_ids):
        raise AssertionError(
            f"{label}: $eQTL block probes {sorted(eqtl_blocks)} != {sorted(expected_probe_ids)}"
        )
    for probe_id, rows in eqtl_blocks.items():
        expected_cell_snps = {
            snp["id"]
            for snp in common_snps
            if (probe_id, snp["id"]) in lookup["cells"]
        }
        if not rows or {row[0] for row in rows} != expected_cell_snps:
            raise AssertionError(f"{label} {probe_id}: $eQTL SNP set mismatch")
        for row in rows:
            if len(row) != 4 or (probe_id, row[0]) not in lookup["cells"]:
                raise AssertionError(f"{label} {probe_id}: malformed $eQTL row {row}")
            beta, se = lookup["cells"][(probe_id, row[0])]
            assert_close(row[1], beta, f"{label} {probe_id}/{row[0]} eQTL b", rel_tol=2e-4, abs_tol=1e-5)
            assert_close(row[2], se, f"{label} {probe_id}/{row[0]} eQTL se", rel_tol=2e-4, abs_tol=1e-5)
            if row[3] != "NA" and not -1.0001 <= float(row[3]) <= 1.0001:
                raise AssertionError(f"{label} {probe_id}/{row[0]}: invalid LD {row[3]}")

    if expect_gene_section:
        gene_header, gene_rows = sections["$Gene"]
        expected_genes = {
            (entry[0], entry[1], entry[2], entry[3], entry[4])
            for entry in annotations
            if entry[0] == target_chr and entry[1] >= plot_from and entry[2] <= plot_to
        }
        actual_genes = {
            (int(r[0]), int(r[1]), int(r[2]), r[3], r[4])
            for r in gene_rows
            if len(r) == 5
        }
        if int(gene_header[0]) != len(gene_rows) or actual_genes != expected_genes:
            raise AssertionError(f"{label}: $Gene rows {actual_genes} != expected {expected_genes}")

    if extra_check is not None:
        extra_check(sections, probe_rows, gwas_plot_rows, eqtl_blocks)


def read_epi_orientations_from_lookup(lookup):
    if "orientations" in lookup:
        return lookup["orientations"]
    # read_besd_lookup stores only chr/id/bp/gene metadata; fixtures have known
    # orientations and the caller can attach them before verification.
    raise AssertionError("lookup is missing orientation metadata")


def make_orientations_from_manifest(manifest):
    return {
        probe["probe_id"]: probe["orientation"] for probe in manifest["probe"]
    }


def attach_orientations(lookup, manifest):
    enriched = dict(lookup)
    enriched["orientations"] = make_orientations_from_manifest(manifest)
    return enriched


def e2e_checker(
    exp_lookup,
    out_lookup,
    exp_ids,
    out_ids,
    label,
    oracle_kwargs=None,
    extra_check=None,
    allow_empty=False,
    expected_override=None,
):
    oracle_kwargs = oracle_kwargs or {}

    def check(cwd):
        if expected_override is not None:
            expected = expected_override
        else:
            expected = predict_e2e(
                exp_lookup,
                out_lookup,
                exp_ids=exp_ids,
                out_ids=out_ids,
                **oracle_kwargs,
            )
        rows = verify_e2e_output(Path(cwd), False, expected, exp_lookup, out_lookup, label)
        if not allow_empty and not rows:
            raise AssertionError(f"{label}: expected non-empty e2e output")
        if extra_check is not None:
            extra_check(rows, Path(cwd), expected)
        return rows

    return check


def write_custom_trans_opt_fixture(manifest, base_dir):
    base_dir = Path(base_dir)
    if base_dir.exists():
        shutil.rmtree(base_dir)
    base_dir.mkdir(parents=True)
    chr2_snps = sorted(
        [snp for snp in manifest["snp"] if snp["chr"] == 2],
        key=lambda snp: snp["bp"],
    )
    if len(chr2_snps) < 3:
        raise AssertionError("trans opt fixture requires >=3 chr2 SNPs")
    selected = chr2_snps[:3]
    snps = [
        {
            "chr": snp["chr"],
            "id": snp["id"],
            "gd": 0,
            "bp": snp["bp"],
            "a1": snp["A1"],
            "a2": snp["A2"],
            "freq": snp["freq"],
        }
        for snp in selected
    ]
    probes = [
        {
            "chr": 3,
            "id": "OPT_TRANS",
            "gd": 0,
            "bp": 2_000_000,
            "gene": "GENE_OPT",
            "orien": "+",
        }
    ]
    triplet = [
        (1.0, 0.05, 0.4, 0.1),   # max |z_e| = 20, z_smr score ~15.4
        (0.6, 0.05, 1.1, 0.1),   # |z_e| = 12, z_smr score ~65.7 (opt target)
        (0.75, 0.05, 0.1, 0.1),  # |z_e| = 15, z_smr score ~1.0
    ]
    cells = {(0, index): (f32(be), f32(se)) for index, (be, se, _, _) in enumerate(triplet)}
    prefix = base_dir / "opt_trans_sparse"
    write_sparse_besd(prefix, snps, probes, cells, sample_size=10000)
    gwas_lines = ["SNP A1 A2 freq b se p N"]
    for index, (be, se, by, sy) in enumerate(triplet):
        snp = snps[index]
        gwas_lines.append(
            "\t".join(
                str(value)
                for value in (
                    snp["id"],
                    snp["a1"],
                    snp["a2"],
                    format(snp["freq"], ".12g"),
                    format(by, ".12g"),
                    sy,
                    format(z_pvalue(by / sy), ".12g"),
                    10000,
                )
            )
        )
    gwas_path = base_dir / "opt_trans_gwas.ma"
    write_lines(gwas_path, gwas_lines)
    lookup = read_besd_lookup(prefix)
    lookup = attach_orientations(lookup, {"probe": [{"probe_id": "OPT_TRANS", "orientation": "+"}]})
    gwas_map = gwas_map_from_rows(read_table(gwas_path)[1])
    default_row = expected_trans_row(lookup, gwas_map, "OPT_TRANS", require_region=True)
    opt_row = expected_trans_row(lookup, gwas_map, "OPT_TRANS", opt=True, require_region=True)
    if default_row["topSNP"] != snps[0]["id"] or opt_row["topSNP"] != snps[1]["id"]:
        raise AssertionError("custom opt-selection fixture no longer separates max|z_e| from max z_SMR")
    return {
        "prefix": prefix,
        "gwas": gwas_path,
        "lookup": lookup,
        "gwas_map": gwas_map,
        "default_row": default_row,
        "opt_row": opt_row,
    }


def write_dense_lookup_subset(source_lookup, manifest, destination_prefix, omit_cell_snp=None):
    snps = [
        {
            "chr": snp["chr"],
            "id": snp["id"],
            "gd": 0,
            "bp": snp["bp"],
            "a1": snp["A1"],
            "a2": snp["A2"],
            "freq": snp["freq"],
        }
        for snp in manifest["snp"]
    ]
    probes = []
    for probe in manifest["probe"]:
        probes.append(
            {
                "chr": probe["chr"],
                "id": probe["probe_id"],
                "gd": 0,
                "bp": probe["bp"],
                "gene": probe["gene"],
                "orien": probe["orientation"],
            }
        )
    snp_index = {snp["id"]: index for index, snp in enumerate(snps)}
    probe_index = {probe["id"]: index for index, probe in enumerate(probes)}
    cells = {}
    for (probe_id, snp_id), (beta, se) in source_lookup["cells"].items():
        if snp_id == omit_cell_snp:
            continue
        if probe_id not in probe_index or snp_id not in snp_index:
            continue
        cells[(probe_index[probe_id], snp_index[snp_id])] = (f32(beta), f32(se))
    write_dense_besd(destination_prefix, snps, probes, cells, sample_size=-9)
    return read_besd_lookup(destination_prefix)


def verify_triple_plot_window(
    cwd,
    target_probe,
    window_kb,
    m_lookup,
    e_lookup,
    annotations,
    gwas_rows,
    expected_probe_ids,
    label,
    extra_check=None,
):
    plot_path = Path(cwd) / "plot" / f"res.{target_probe}.txt"
    if not plot_path.is_file() or plot_path.stat().st_size == 0:
        raise AssertionError(f"{label}: missing or empty triple plot file {plot_path}")
    sections = parse_triple_plot(plot_path)
    target = e_lookup["epi_by_id"][target_probe]
    target_bp = target["bp"]
    target_chr = target["chr"]
    plot_from = max(0, target_bp - window_kb * 1000)
    plot_to = target_bp + window_kb * 1000
    annotations_map = {entry[3]: entry for entry in annotations}
    gwas_map = gwas_map_from_rows(gwas_rows)

    for tag, lookup in (("$eprobe", e_lookup), ("$mprobe", m_lookup), ("$m2eprobe", m_lookup)):
        meta, rows = sections[tag]
        if int(meta[0]) != len(rows) or not rows:
            raise AssertionError(f"{label}: {tag} count mismatch or empty section")
        if {row[0] for row in rows} != set(expected_probe_ids):
            raise AssertionError(
                f"{label}: {tag} IDs {sorted({row[0] for row in rows})} != {sorted(expected_probe_ids)}"
            )
        for row in rows:
            if len(row) != 9 or row[0] not in lookup["epi_by_id"]:
                raise AssertionError(f"{label}: malformed or unexpected {tag} row {row}")
            probe = lookup["epi_by_id"][row[0]]
            if int(row[1]) != probe["chr"] or int(row[2]) != probe["bp"] or row[3] != probe["gene"]:
                raise AssertionError(f"{label}: {tag} probe metadata mismatch {row}")
            annotation = annotations_map.get(probe["gene"])
            if row[4] == "NA" and row[5] == "NA":
                pass
            elif annotation is None or row[4] != str(annotation[1]) or row[5] != str(annotation[2]):
                raise AssertionError(f"{label}: {tag} gene coordinate mismatch {row}")
            p_smr = float(row[7])
            if not math.isfinite(p_smr) or not 0.0 < p_smr <= 1.0:
                raise AssertionError(f"{label}: {tag} invalid p_SMR {row[7]}")
            if row[8] != "NA":
                p_het = float(row[8])
                if not math.isfinite(p_het) or not 0.0 <= p_het <= 1.0:
                    raise AssertionError(f"{label}: {tag} invalid p_HEIDI {row[8]}")

    snp_meta, snp_rows = sections["$SNP"]
    if int(snp_meta[0]) != len(snp_rows) or not snp_rows:
        raise AssertionError(f"{label}: $SNP count mismatch")
    snp_ids = [row[0] for row in snp_rows]
    if len(snp_ids) != len(set(snp_ids)):
        raise AssertionError(f"{label}: duplicate $SNP IDs")
    if any(len(row) != 5 or int(row[1]) != target_chr for row in snp_rows):
        raise AssertionError(f"{label}: malformed $SNP row")
    snp_bps = [int(row[2]) for row in snp_rows]
    if any(bp > next_bp for bp, next_bp in itertools.pairwise(snp_bps)):
        raise AssertionError(f"{label}: $SNP rows not sorted")
    snp_id_set = set(snp_ids)

    gwas_meta, gwas_plot_rows = sections["$GWAS"]
    expected_gwas_snps = {
        snp["id"]
        for snp in m_lookup["esi"]
        if snp["chr"] == target_chr
        and plot_from <= snp["bp"] <= plot_to
        and snp["id"] in gwas_map
    }
    if len(gwas_plot_rows) != int(gwas_meta[0]) or {row[0] for row in gwas_plot_rows} != expected_gwas_snps:
        raise AssertionError(f"{label}: $GWAS rows {len(gwas_plot_rows)} != expected {len(expected_gwas_snps)}")
    for row in gwas_plot_rows:
        if len(row) != 3 or row[0] not in snp_id_set or row[0] not in gwas_map:
            raise AssertionError(f"{label}: unexpected $GWAS row {row}")
        source = gwas_map[row[0]]
        assert_close(row[1], source["b"], f"{label} GWAS b {row[0]}", rel_tol=2e-4, abs_tol=1e-6)
        assert_close(row[2], source["se"], f"{label} GWAS se {row[0]}", rel_tol=2e-4, abs_tol=1e-7)

    for tag, lookup in (("$eQTL", e_lookup), ("$mQTL", m_lookup)):
        meta, blocks = sections[tag]
        if int(meta[0]) != len(blocks) or set(blocks) != set(expected_probe_ids):
            raise AssertionError(f"{label}: {tag} block probes mismatch {sorted(blocks)}")
        num_cells = 0
        for probe_id, rows in blocks.items():
            if not rows:
                raise AssertionError(f"{label}: empty {tag} block {probe_id}")
            for row in rows:
                if len(row) != 4 or row[0] not in snp_id_set or (probe_id, row[0]) not in lookup["cells"]:
                    raise AssertionError(f"{label}: unexpected {tag} cell {probe_id}/{row}")
                beta, se = lookup["cells"][(probe_id, row[0])]
                assert_close(row[1], beta, f"{label} {tag} b {probe_id}/{row[0]}", rel_tol=2e-4, abs_tol=1e-5)
                assert_close(row[2], se, f"{label} {tag} se {probe_id}/{row[0]}", rel_tol=2e-4, abs_tol=1e-5)
                if row[3] != "NA" and not -1.0001 <= float(row[3]) <= 1.0001:
                    raise AssertionError(f"{label}: invalid {tag} LD {row[3]}")
                num_cells += 1
        if num_cells < 10:
            raise AssertionError(f"{label}: too few {tag} cells verified ({num_cells})")

    gene_meta, gene_rows = sections["$Gene"]
    expected_genes = {
        (entry[0], entry[1], entry[2], entry[3], entry[4])
        for entry in annotations
        if entry[0] == target_chr and entry[1] >= plot_from and entry[2] <= plot_to
    }
    actual_genes = {
        (int(row[0]), int(row[1]), int(row[2]), row[3], row[4])
        for row in gene_rows
        if len(row) == 5
    }
    if int(gene_meta[0]) != len(gene_rows) or actual_genes != expected_genes:
        raise AssertionError(f"{label}: $Gene rows differ from in-window annotations")
    if extra_check is not None:
        extra_check(sections, cwd)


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


class OptionalWorkflowSuite:
    def __init__(self, binary, reference, work_dir):
        self.binary = Path(binary).resolve()
        self.reference = Path(reference).resolve() if reference else None
        self.work_dir = Path(work_dir).resolve()
        self.root = self.work_dir / "optional_runs"
        if self.root.exists():
            shutil.rmtree(self.root)
        self.root.mkdir(parents=True)
        self.logs_dir = self.root / "logs"
        self.logs_dir.mkdir(parents=True)
        self.positive_count = 0
        self.negative_count = 0
        self.reference_checked = 0
        self.executed_cases = {}
        self.covered_flags = set()
        self.skipped_write_failures = []

    def fresh_cwd(self, side, name):
        cwd = self.root / side / name
        if cwd.exists():
            shutil.rmtree(cwd)
        cwd.mkdir(parents=True)
        return cwd

    def step(self, binary, arguments, cwd, tag, expected_returncode=0):
        log_path = self.logs_dir / f"{cwd.parent.name}_{cwd.name}_{tag}.log"
        previous = Path.cwd()
        try:
            os.chdir(cwd)
            return run_command(
                [str(Path(binary).resolve()), *[str(item) for item in arguments]],
                log_path,
                timeout=120,
                expected_returncode=expected_returncode,
            )
        finally:
            os.chdir(previous)

    def record(self, name, kind, arguments):
        if name in self.executed_cases:
            raise AssertionError(f"Duplicate scenario name: {name}")
        flags = {item for item in arguments if isinstance(item, str) and item.startswith("--")}
        self.executed_cases[name] = (kind, flags)
        self.covered_flags.update(flags)

    def positive(
        self,
        name,
        arguments,
        check,
        stdout_has=(),
        stdout_lacks=(),
        compare_reference=True,
    ):
        self.record(name, "positive", arguments)
        cand_cwd = self.fresh_cwd("candidate", name)
        cand_result = self.step(self.binary, arguments, cand_cwd, "main")
        cand_text = cand_result.stdout + "\n" + cand_result.stderr
        check(cand_cwd)
        for text in stdout_has:
            if text not in cand_text:
                raise AssertionError(f"{name}: missing stdout/stderr text {text!r}")
        for text in stdout_lacks:
            if text in cand_text:
                raise AssertionError(f"{name}: unexpected stdout/stderr text {text!r}")
        cand_snapshot = snapshot_files(cand_cwd)
        if self.reference is not None and compare_reference:
            ref_cwd = self.fresh_cwd("reference", name)
            ref_result = self.step(self.reference, arguments, ref_cwd, "main")
            ref_text = ref_result.stdout + "\n" + ref_result.stderr
            check(ref_cwd)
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
            for rel in sorted(cand_snapshot):
                if cand_snapshot[rel] != ref_snapshot[rel]:
                    raise AssertionError(f"{name}: candidate differs byte-for-byte from reference: {rel}")
            self.reference_checked += 1
        self.positive_count += 1

    def negative(
        self,
        name,
        arguments,
        diagnostic,
        expected_returncode=1,
        check=None,
        flags=(),
    ):
        self.record(name, "negative", arguments)
        for flag in flags:
            self.covered_flags.add(flag)
        cwd = self.fresh_cwd("candidate_negative", name)
        result = self.step(self.binary, arguments, cwd, "neg", expected_returncode=expected_returncode)
        combined = result.stdout + "\n" + result.stderr
        if diagnostic not in combined:
            raise AssertionError(f"{name}: missing diagnostic {diagnostic!r}\n{combined[-2500:]}")
        if check is not None:
            check(cwd)
        self.negative_count += 1


def run_suite(suite, fixtures, args):
    work_dir = suite.root
    exp_dense_lookup = fixtures["exp_dense"]
    out_dense_lookup = fixtures["out_dense"]
    exp_sparse_lookup = fixtures["exp_sparse"]
    out_sparse_lookup = fixtures["out_sparse"]
    manifest = fixtures["manifest"]
    bfile = fixtures["bfile"]
    gwas = fixtures["gwas"]
    gwas_rows = fixtures["gwas_rows"]
    gwas_map = gwas_map_from_rows(gwas_rows)
    gene_anno = fixtures["gene_anno"]
    annotations = fixtures["annotations"]
    prefixes = fixtures["prefixes"]

    # Attach orientation metadata from the manifest for plot oracles.
    for lookup in (
        exp_dense_lookup,
        out_dense_lookup,
        exp_sparse_lookup,
        out_sparse_lookup,
    ):
        lookup["orientations"] = make_orientations_from_manifest(manifest)

    fixture_dir = fresh_dir(work_dir / "derived")
    lists_dir = fresh_dir(fixture_dir / "lists")

    def write_list(name, values):
        return write_lines(lists_dir / f"{name}.txt", values)

    cis_ids = [probe["probe_id"] for probe in manifest["probe"] if probe["mode"] == "cis"]
    trans_probe = next(probe for probe in manifest["probe"] if probe["mode"] == "trans")
    trans_probe_id = trans_probe["probe_id"]
    c0, c1, c2, c3, c4, _c5 = cis_ids[:6]

    # ------------------------------------------------------------------
    # Derived fixtures: gene annotations, modified frequencies, custom BESDs
    # ------------------------------------------------------------------
    gene_anno_multi = write_lines(
        fixture_dir / "gene_anno_multi.txt",
        [
            "1\t1052000\t1054000\tGENE1\t+",
            "1\t1082000\t1084000\tGENE2\t-",
            "1\t1100000\t1101000\tGENE_EXTRA\t+",
            "1\t1200000\t1350000\tGENE_OUT\t-",
        ],
    )
    annotations_multi = read_annotations(gene_anno_multi)
    gene_anno_empty = write_lines(fixture_dir / "gene_anno_empty.txt", [])
    gene_anno_far = write_lines(
        fixture_dir / "gene_anno_far.txt",
        ["1\t2000000\t2001000\tGENE_FAR\t+"],
    )
    annotations_far = read_annotations(gene_anno_far)

    exp_missing_mixed = fixture_dir / "exp_missing_mixed"
    out_missing_mixed = fixture_dir / "out_missing_mixed"
    copy_besd_with_esi_freq(
        prefixes["exp_dense"],
        exp_missing_mixed,
        lambda i, sid, freq: "-9" if 5 <= i < 10 else (None if not (10 <= i < 12) else "-9"),
    )
    copy_besd_with_esi_freq(
        prefixes["out_dense"],
        out_missing_mixed,
        lambda i, sid, freq: "-9" if i < 5 else (None if not (10 <= i < 12) else "-9"),
    )
    exp_all_missing = fixture_dir / "exp_all_missing"
    copy_besd_with_esi_freq(prefixes["exp_dense"], exp_all_missing, lambda i, sid, freq: "-9")
    exp_sparse_all_missing = fixture_dir / "exp_sparse_all_missing"
    copy_besd_with_esi_freq(prefixes["exp_sparse"], exp_sparse_all_missing, lambda i, sid, freq: "-9")

    gwas_missing_freq = write_gwas_variant(
        gwas,
        fixture_dir / "gwas_missing_freq.ma",
        lambda i, sid, freq: "-9" if i < 8 else None,
    )
    gwas_wrong_freq = write_gwas_variant(
        gwas,
        fixture_dir / "gwas_wrong_freq.ma",
        lambda i, sid, freq: "0.95" if i < 12 else None,
    )
    out_wrong_freq = fixture_dir / "out_wrong_freq"
    copy_besd_with_esi_freq(
        prefixes["out_dense"],
        out_wrong_freq,
        lambda i, sid, freq: "0.95" if i < 8 else None,
    )
    eqtl_wrong_freq = fixture_dir / "eqtl_wrong_freq"
    copy_besd_with_esi_freq(
        prefixes["out_dense"],
        eqtl_wrong_freq,
        lambda i, sid, freq: "0.95" if i < 12 else None,
    )
    mqtl_wrong_freq = fixture_dir / "mqtl_wrong_freq"
    copy_besd_with_esi_freq(
        prefixes["exp_dense"],
        mqtl_wrong_freq,
        lambda i, sid, freq: "0.95" if i < 12 else None,
    )
    mqtl_missing_freq = fixture_dir / "mqtl_missing_freq"
    copy_besd_with_esi_freq(
        prefixes["exp_dense"],
        mqtl_missing_freq,
        lambda i, sid, freq: "-9" if 16 <= i < 24 else None,
    )
    eqtl_missing_freq = fixture_dir / "eqtl_missing_freq"
    copy_besd_with_esi_freq(
        prefixes["out_dense"],
        eqtl_missing_freq,
        lambda i, sid, freq: "-9" if 24 <= i < 32 else None,
    )

    custom_opt = write_custom_trans_opt_fixture(manifest, fixture_dir / "trans_opt")

    # A dense BESD keeping every SNP in ESI/gwas but missing all cells for one
    # in-window SNP, forcing the GWAS-only SNP insertion path in both plot modes.
    target_probe = c0
    target_meta = exp_dense_lookup["epi_by_id"][target_probe]
    plot_window_bp = 200_000
    missing_cell_snp = next(
        snp["id"]
        for snp in exp_dense_lookup["esi"]
        if snp["chr"] == target_meta["chr"]
        and abs(snp["bp"] - target_meta["bp"]) <= plot_window_bp
        and snp["id"] != target_meta.get("top_snp", "")
    )
    no_cell_exp_lookup = write_dense_lookup_subset(
        exp_dense_lookup,
        manifest,
        fixture_dir / "exp_no_cells_snp",
        omit_cell_snp=missing_cell_snp,
    )
    no_cell_out_lookup = write_dense_lookup_subset(
        out_dense_lookup,
        manifest,
        fixture_dir / "out_no_cells_snp",
        omit_cell_snp=missing_cell_snp,
    )
    no_cell_exp_lookup["orientations"] = make_orientations_from_manifest(manifest)
    no_cell_out_lookup["orientations"] = make_orientations_from_manifest(manifest)

    # ------------------------------------------------------------------
    # Shared SNP/probe choices
    # ------------------------------------------------------------------
    weak_snps = []
    for snp in exp_dense_lookup["esi"]:
        if snp["chr"] != 1:
            continue
        cell = exp_dense_lookup["cells"].get((target_probe, snp["id"]))
        if cell is None:
            continue
        if z_pvalue(cell[0] / cell[1]) > 5e-2:
            weak_snps.append(snp["id"])
    if not weak_snps:
        raise AssertionError("fixture has no weak cis SNP for target/ref tests")
    weak_snp = weak_snps[len(weak_snps) // 2]

    trans_top = expected_trans_row(exp_sparse_lookup, gwas_map, trans_probe_id)
    if trans_top is None:
        raise AssertionError("fixture trans probe has no default result")
    trans_secondary = None
    for snp, cell, gwas_row in trans_candidates(exp_sparse_lookup, gwas_map, trans_probe_id):
        if snp["id"] == trans_top["topSNP"]:
            continue
        if z_pvalue(cell[0] / cell[1]) <= TRANS_THRESHOLD:
            trans_secondary = snp["id"]
            break
    if trans_secondary is None:
        raise AssertionError("fixture has no secondary significant trans SNP")

    background_snp = next(
        snp["id"]
        for snp in out_sparse_lookup["esi"]
        if not any(
            (probe["id"], snp["id"]) in out_sparse_lookup["cells"]
            for probe in out_sparse_lookup["epi"]
        )
    )

    # ------------------------------------------------------------------
    # smr_trans_region / smr_heidi_trans_region_func scenarios
    # ------------------------------------------------------------------
    def check_trans_heidi_off_missing_freq(cwd):
        lookup = read_besd_lookup(exp_sparse_all_missing)
        expected = expected_trans_row(lookup, gwas_map, trans_probe_id)
        if expected is None:
            raise AssertionError("missing-freq trans oracle unexpectedly empty")
        verify_trans_output(
            cwd,
            [expected],
            "trans_heidi_off_sparse_missing_freq",
            expect_freq_na=True,
            expect_heidi_na=True,
            check_region_contains=True,
        )

    suite.positive(
        "trans_heidi_off_sparse_missing_freq",
        [
            "--gwas-summary", gwas,
            "--beqtl-summary", exp_sparse_all_missing,
            "--smr", "--trans", "--heidi-off",
            "--out", "res",
        ],
        check_trans_heidi_off_missing_freq,
        stdout_has=("frequency", "Results of 1 probes have been saved"),
    )

    def check_trans_wind_zero(cwd):
        lookup = read_besd_lookup(prefixes["exp_sparse"])
        expected_rows = expected_trans_wind_zero_rows(lookup, gwas_map, trans_probe_id)
        if len(expected_rows) < 2:
            raise AssertionError("trans-wind 0 fixture should have multiple significant trans SNPs")
        verify_trans_output(
            cwd,
            expected_rows,
            "trans_wind_zero_sparse_heidi_off",
            expect_heidi_na=True,
            check_region_contains=False,
        )

    suite.positive(
        "trans_wind_zero_sparse_heidi_off",
        [
            "--gwas-summary", gwas,
            "--beqtl-summary", prefixes["exp_sparse"],
            "--smr", "--trans", "--heidi-off",
            "--trans-wind", "0",
            "--out", "res",
        ],
        check_trans_wind_zero,
        stdout_has=("Results of 7 probes have been saved",),
    )

    def check_trans_target(cwd):
        lookup = read_besd_lookup(prefixes["exp_sparse"])
        expected = expected_trans_row(
            lookup, gwas_map, trans_probe_id, target_snp=trans_secondary
        )
        if expected is None or expected["topSNP"] != trans_secondary:
            raise AssertionError("trans target SNP oracle failed")
        verify_trans_output(
            cwd,
            [expected],
            "trans_target_snp_sparse_heidi_off",
            expect_heidi_na=True,
            check_region_contains=True,
        )

    suite.positive(
        "trans_target_snp_sparse_heidi_off",
        [
            "--gwas-summary", gwas,
            "--beqtl-summary", prefixes["exp_sparse"],
            "--smr", "--trans", "--heidi-off",
            "--target-snp", trans_secondary,
            "--out", "res",
        ],
        check_trans_target,
        stdout_has=(f"--target-snp {trans_secondary}",),
    )

    def check_trans_target_missing(cwd):
        verify_trans_output(
            cwd,
            [],
            "trans_target_snp_missing_warning",
            expected_empty=True,
        )

    suite.positive(
        "trans_target_snp_missing_warning",
        [
            "--gwas-summary", gwas,
            "--beqtl-summary", prefixes["exp_sparse"],
            "--smr", "--trans", "--heidi-off",
            "--target-snp", "rs9999",
            "--out", "res",
        ],
        check_trans_target_missing,
        stdout_has=("WARNING: can't find target SNP rs9999 for probe PROBE7.",),
    )

    def check_trans_opt(cwd):
        verify_trans_output(
            cwd,
            [custom_opt["opt_row"]],
            "trans_opt_selection",
            expect_heidi_na=True,
            check_region_contains=True,
        )

    suite.positive(
        "trans_opt_selection",
        [
            "--gwas-summary", custom_opt["gwas"],
            "--beqtl-summary", custom_opt["prefix"],
            "--smr", "--trans", "--heidi-off",
            "--opt-selection",
            "--out", "res",
        ],
        check_trans_opt,
        stdout_has=("selecting candidiate instrument", "We pick up SNP"),
    )

    def check_trans_opt_no_candidate(cwd):
        verify_trans_output(
            cwd,
            [],
            "trans_opt_selection_no_candidate_smr_p",
            expected_empty=True,
        )

    suite.positive(
        "trans_opt_selection_no_candidate_smr_p",
        [
            "--gwas-summary", custom_opt["gwas"],
            "--beqtl-summary", custom_opt["prefix"],
            "--smr", "--trans", "--heidi-off",
            "--opt-selection", "--peqtl-smr", "0",
            "--out", "res",
        ],
        check_trans_opt_no_candidate,
        stdout_has=("NO eQTLs found in this region that passed a p value threshold",),
    )

    def check_trans_tight_p_smr(cwd):
        verify_trans_output(
            cwd,
            [],
            "trans_loose_p_trans_tight_p_smr",
            expected_empty=True,
        )

    suite.positive(
        "trans_loose_p_trans_tight_p_smr",
        [
            "--gwas-summary", gwas,
            "--beqtl-summary", prefixes["exp_sparse"],
            "--smr", "--trans", "--heidi-off",
            "--peqtl-trans", "1", "--peqtl-smr", "1e-300",
            "--out", "res",
        ],
        check_trans_tight_p_smr,
        stdout_has=("doen's pass a p-value threshold (--peqtl-smr)",),
    )

    def check_trans_heidi_mtd0(cwd):
        lookup = read_besd_lookup(prefixes["exp_dense"])
        expected = expected_trans_row(lookup, gwas_map, trans_probe_id)
        verify_trans_output(
            cwd,
            [expected],
            "trans_heidi_mtd0_legacy",
            check_region_contains=True,
        )

    suite.positive(
        "trans_heidi_mtd0_legacy",
        [
            "--bfile", bfile,
            "--gwas-summary", gwas,
            "--beqtl-summary", prefixes["exp_dense"],
            "--smr", "--trans", "--heidi-mtd", "0",
            "--out", "res",
        ],
        check_trans_heidi_mtd0,
    )

    def check_trans_extract_probe(cwd):
        lookup = read_besd_lookup(prefixes["exp_sparse"])
        expected = expected_trans_row(lookup, gwas_map, trans_probe_id)
        verify_trans_output(
            cwd,
            [expected],
            "trans_extract_probe_sparse_heidi_off",
            expect_heidi_na=True,
            check_region_contains=True,
        )

    probe_list = write_list("trans_probe_list", [trans_probe_id])
    suite.positive(
        "trans_extract_probe_sparse_heidi_off",
        [
            "--gwas-summary", gwas,
            "--beqtl-summary", prefixes["exp_sparse"],
            "--smr", "--trans", "--heidi-off",
            "--extract-probe", probe_list,
            "--out", "res",
        ],
        check_trans_extract_probe,
        stdout_has=("1 probes are extracted from",),
    )

    def check_trans_extract_snp(cwd):
        lookup = read_besd_lookup(prefixes["exp_sparse"])
        lookup_filtered = filter_lookup(lookup, snp_ids={trans_top["topSNP"]})
        expected = expected_trans_row(lookup_filtered, gwas_map, trans_probe_id)
        expected["trans_leftBound"] = expected["topSNP_bp"] - 1000 * 1000
        expected["trans_rightBound"] = expected["topSNP_bp"] + 1000 * 1000
        verify_trans_output(
            cwd,
            [expected],
            "trans_extract_snp_sparse_heidi_off",
            expect_heidi_na=True,
        )

    snp_list_single = write_list("trans_snp_single", [trans_top["topSNP"]])
    suite.positive(
        "trans_extract_snp_sparse_heidi_off",
        [
            "--gwas-summary", gwas,
            "--beqtl-summary", prefixes["exp_sparse"],
            "--smr", "--trans", "--heidi-off",
            "--extract-snp", snp_list_single,
            "--out", "res",
        ],
        check_trans_extract_snp,
    )

    def check_trans_exclude_snp(cwd):
        lookup = read_besd_lookup(prefixes["exp_sparse"])
        lookup_filtered = filter_lookup(
            lookup, snp_ids={snp["id"] for snp in lookup["esi"] if snp["id"] != trans_top["topSNP"]}
        )
        expected = expected_trans_row(lookup_filtered, gwas_map, trans_probe_id)
        verify_trans_output(
            cwd,
            [expected],
            "trans_exclude_snp_sparse_heidi_off",
            expect_heidi_na=True,
            check_region_contains=True,
        )

    snp_list_exclude = write_list("trans_snp_exclude", [trans_top["topSNP"]])
    suite.positive(
        "trans_exclude_snp_sparse_heidi_off",
        [
            "--gwas-summary", gwas,
            "--beqtl-summary", prefixes["exp_sparse"],
            "--smr", "--trans", "--heidi-off",
            "--exclude-snp", snp_list_exclude,
            "--out", "res",
        ],
        check_trans_exclude_snp,
    )

    genes_multi = write_list("trans_genes_multi", ["GENE1", "GENE7"])
    suite.positive(
        "trans_genes_multi_sparse_heidi_off",
        [
            "--gwas-summary", gwas,
            "--beqtl-summary", prefixes["exp_sparse"],
            "--smr", "--trans", "--heidi-off",
            "--genes", genes_multi,
            "--out", "res",
        ],
        lambda cwd: verify_trans_output(
            cwd,
            [expected_trans_row(read_besd_lookup(prefixes["exp_sparse"]), gwas_map, trans_probe_id)],
            "trans_genes_multi_sparse_heidi_off",
            expect_heidi_na=True,
            check_region_contains=True,
        ),
        stdout_has=("2 probes are extracted from",),
    )

    def check_trans_ld_boundary(cwd):
        lookup = read_besd_lookup(prefixes["exp_dense"])
        expected = expected_trans_row(lookup, gwas_map, trans_probe_id)
        verify_trans_output(
            cwd,
            [expected],
            "trans_ld_limits_tight_heidi_na",
            expect_heidi_na=True,
            check_region_contains=True,
        )

    suite.positive(
        "trans_ld_limits_tight_heidi_na",
        [
            "--bfile", bfile,
            "--gwas-summary", gwas,
            "--beqtl-summary", prefixes["exp_dense"],
            "--smr", "--trans",
            "--ld-lower-limit", "0", "--ld-upper-limit", "0",
            "--out", "res",
        ],
        check_trans_ld_boundary,
    )

    # Trans negatives / diagnostics.
    suite.negative(
        "trans_neg_missing_bfile",
        ["--gwas-summary", gwas, "--beqtl-summary", prefixes["exp_sparse"],
         "--smr", "--trans", "--out", "res"],
        "Error: please input Plink file for SMR analysis by the flag --bfile.",
    )
    suite.negative(
        "trans_neg_missing_gwas",
        ["--bfile", bfile, "--beqtl-summary", prefixes["exp_sparse"],
         "--smr", "--trans", "--out", "res"],
        "Error: please input GWAS summary data for SMR analysis by the flag --gwas-summary.",
    )
    suite.negative(
        "trans_neg_missing_eqtl",
        ["--bfile", bfile, "--gwas-summary", gwas, "--smr", "--trans", "--out", "res"],
        "Error: please input eQTL summary data for SMR analysis by the flag --eqtl-summary.",
    )
    suite.negative(
        "trans_neg_ld_min_above_top",
        [
            "--bfile", bfile, "--gwas-summary", gwas,
            "--beqtl-summary", prefixes["exp_sparse"],
            "--smr", "--trans",
            "--ld-lower-limit", "0.9", "--ld-upper-limit", "0.1",
            "--out", "res",
        ],
        "ERROR: --ld-min 0.900000 is larger than --ld-top 0.100000.",
        flags=("--ld-lower-limit", "--ld-upper-limit"),
    )
    suite.negative(
        "trans_neg_freq_abort_bfile",
        [
            "--bfile", bfile, "--gwas-summary", gwas_wrong_freq,
            "--beqtl-summary", prefixes["exp_dense"],
            "--smr", "--trans", "--out", "res",
        ],
        "ERROR: the analysis stopped because more than 5.00% of the SNPs were removed by the allele frequency difference check.",
    )
    suite.negative(
        "trans_neg_freq_abort_heidi_off",
        [
            "--gwas-summary", gwas_wrong_freq,
            "--beqtl-summary", prefixes["exp_sparse"],
            "--smr", "--trans", "--heidi-off", "--out", "res",
        ],
        "ERROR: the analysis stopped because more than 5.00% of the SNPs were removed by the allele frequency difference check.",
    )
    unknown_genes = write_list("unknown_genes", ["NO_SUCH_GENE"])
    suite.negative(
        "trans_neg_genes_no_probe_retained",
        [
            "--gwas-summary", gwas,
            "--beqtl-summary", prefixes["exp_sparse"],
            "--smr", "--trans", "--heidi-off",
            "--genes", unknown_genes, "--out", "res",
        ],
        "Error: No probe is retained for analysis.",
    )
    suite.negative(
        "trans_neg_open_error",
        [
            "--gwas-summary", gwas,
            "--beqtl-summary", prefixes["exp_sparse"],
            "--smr", "--trans", "--heidi-off", "--disable-freq-ck",
            "--out", "missing_dir/res",
        ],
        "ERROR: open error missing_dir/res.smr",
    )

    # ------------------------------------------------------------------
    # smr_e2e scenarios
    # ------------------------------------------------------------------
    all_exp_ids = {probe["id"] for probe in exp_dense_lookup["epi"]}
    all_out_ids = {probe["id"] for probe in out_dense_lookup["epi"]}

    # Conflict warnings on all four single/list pairs; list forms win.
    out_extract = write_list("e2e_out_extract", [c0, c2])
    exp_extract = write_list("e2e_exp_extract", [c1, c3])
    out_exclude = write_list("e2e_out_exclude", [c2])
    exp_exclude = write_list("e2e_exp_exclude", [c3])
    conflict_exp_ids = {c1}
    conflict_out_ids = {c0}
    conflict_args = [
        "--bfile", bfile,
        "--beqtl-summary", prefixes["exp_dense"],
        "--beqtl-summary", prefixes["out_dense"],
        "--extract-outcome-probe", out_extract,
        "--extract-single-outcome-probe", c1,
        "--extract-exposure-probe", exp_extract,
        "--extract-single-exposure-probe", c4,
        "--exclude-outcome-probe", out_exclude,
        "--exclude-single-outcome-probe", c0,
        "--exclude-exposure-probe", exp_exclude,
        "--exclude-single-exposure-probe", c1,
        "--out", "res",
    ]
    suite.positive(
        "e2e_probe_conflict_warnings_list_precedence",
        conflict_args,
        e2e_checker(
            exp_dense_lookup,
            out_dense_lookup,
            conflict_exp_ids,
            conflict_out_ids,
            "e2e_probe_conflict_warnings_list_precedence",
        ),
        stdout_has=(
            "--extract-single-outcome-probe will be disabled.",
            "--extract-single-exposure-probe will be disabled.",
            "--exclude-single-outcome-probe will be disabled.",
            "--exclude-single-exposure-probe will be disabled.",
        ),
    )

    generic_probe_list = write_list("e2e_generic_probes", [c0, c3])
    suite.positive(
        "e2e_generic_extract_probe_both",
        [
            "--bfile", bfile,
            "--beqtl-summary", prefixes["exp_dense"],
            "--beqtl-summary", prefixes["out_dense"],
            "--extract-probe", generic_probe_list,
            "--out", "res",
        ],
        e2e_checker(
            exp_dense_lookup,
            out_dense_lookup,
            {c0, c3},
            {c0, c3},
            "e2e_generic_extract_probe_both",
        ),
        stdout_has=("WARNING: --extract-probe works when the probes are used as either exposures dataset or outcomes.",),
    )

    extract_snps = write_list("e2e_extract_snps", ["rs1005", "rs1006", "rs1010", "rs1011"])
    extract_snp_set = {"rs1005", "rs1006", "rs1010", "rs1011"}
    filtered_exp_extract_snp = filter_lookup(exp_dense_lookup, snp_ids=extract_snp_set)
    filtered_out_extract_snp = filter_lookup(out_dense_lookup, snp_ids=extract_snp_set)
    suite.positive(
        "e2e_extract_snp_subset",
        [
            "--bfile", bfile,
            "--beqtl-summary", prefixes["exp_dense"],
            "--beqtl-summary", prefixes["out_dense"],
            "--extract-snp", extract_snps,
            "--out", "res",
        ],
        e2e_checker(
            filtered_exp_extract_snp,
            filtered_out_extract_snp,
            all_exp_ids,
            all_out_ids,
            "e2e_extract_snp_subset",
        ),
    )

    exclude_snps = write_list("e2e_exclude_snps", ["rs1006"])
    exclude_snp_set = {"rs1006"}
    filtered_exp_exclude_snp = filter_lookup(
        exp_dense_lookup,
        snp_ids={snp["id"] for snp in exp_dense_lookup["esi"] if snp["id"] not in exclude_snp_set},
    )
    filtered_out_exclude_snp = filter_lookup(
        out_dense_lookup,
        snp_ids={snp["id"] for snp in out_dense_lookup["esi"] if snp["id"] not in exclude_snp_set},
    )
    suite.positive(
        "e2e_exclude_snp_top",
        [
            "--bfile", bfile,
            "--beqtl-summary", prefixes["exp_dense"],
            "--beqtl-summary", prefixes["out_dense"],
            "--exclude-snp", exclude_snps,
            "--out", "res",
        ],
        e2e_checker(
            filtered_exp_exclude_snp,
            filtered_out_exclude_snp,
            all_exp_ids,
            all_out_ids,
            "e2e_exclude_snp_top",
        ),
    )

    single_snp_list = write_list("e2e_single_snp", ["rs1006"])
    filtered_single_exp = filter_lookup(exp_dense_lookup, snp_ids={"rs1006"})
    filtered_single_out = filter_lookup(out_dense_lookup, snp_ids={"rs1006"})
    suite.positive(
        "e2e_extract_single_snp_below_m_hetero",
        [
            "--bfile", bfile,
            "--beqtl-summary", prefixes["exp_dense"],
            "--beqtl-summary", prefixes["out_dense"],
            "--extract-snp", single_snp_list,
            "--out", "res",
        ],
        e2e_checker(
            filtered_single_exp,
            filtered_single_out,
            all_exp_ids,
            all_out_ids,
            "e2e_extract_single_snp_below_m_hetero",
            allow_empty=True,
            expected_override={},
        ),
        stdout_has=("SMR and HEIDI analyses completed.",),
    )

    target_map = {probe_id: weak_snp for probe_id in all_exp_ids}
    suite.positive(
        "e2e_target_snp_global",
        [
            "--bfile", bfile,
            "--beqtl-summary", prefixes["exp_dense"],
            "--beqtl-summary", prefixes["out_dense"],
            "--target-snp", weak_snp,
            "--out", "res",
        ],
        e2e_checker(
            exp_dense_lookup,
            out_dense_lookup,
            all_exp_ids,
            all_out_ids,
            "e2e_target_snp_global",
            oracle_kwargs={"target_map": target_map},
        ),
        stdout_has=(f"--target-snp {weak_snp}",),
    )

    cis_out_subset = write_list("e2e_cis_out_subset", [c0, trans_probe_id])
    suite.positive(
        "e2e_cis_to_all_extract_outcome_probe",
        [
            "--bfile", bfile,
            "--beqtl-summary", prefixes["exp_dense"],
            "--beqtl-summary", prefixes["out_dense"],
            "--cis-to-all",
            "--extract-outcome-probe", cis_out_subset,
            "--out", "res",
        ],
        e2e_checker(
            exp_dense_lookup,
            out_dense_lookup,
            all_exp_ids,
            {c0, trans_probe_id},
            "e2e_cis_to_all_extract_outcome_probe",
            oracle_kwargs={"cis2all": True},
        ),
        stdout_has=("--cis-to-all",),
    )

    allowed_maf, removed_maf = maf_allowed_snps(manifest, 0.15)
    if not removed_maf or not allowed_maf:
        raise AssertionError("fixture MAF filter did not select a non-empty mix")
    filtered_exp_maf = filter_lookup(exp_dense_lookup, snp_ids=allowed_maf)
    filtered_out_maf = filter_lookup(out_dense_lookup, snp_ids=allowed_maf)
    freq_manifest = frequency_map(manifest)

    def check_e2e_maf(rows, cwd, expected):
        for row in rows.values():
            snp_id = row["topSNP"]
            if snp_id in removed_maf:
                raise AssertionError(f"e2e_maf_filter: removed SNP {snp_id} present")
            assert_close(
                row["Freq"],
                freq_manifest[snp_id],
                f"e2e_maf_filter Freq {snp_id}",
                rel_tol=2e-4,
                abs_tol=2e-5,
            )

    suite.positive(
        "e2e_maf_filter",
        [
            "--bfile", bfile,
            "--beqtl-summary", prefixes["exp_dense"],
            "--beqtl-summary", prefixes["out_dense"],
            "--maf", "0.15",
            "--out", "res",
        ],
        e2e_checker(
            filtered_exp_maf,
            filtered_out_maf,
            all_exp_ids,
            all_out_ids,
            "e2e_maf_filter",
            extra_check=check_e2e_maf,
        ),
        stdout_has=("After pruning SNPs with MAF > 0.15",),
    )

    def check_e2e_missing_freq_mixed(rows, cwd, expected):
        if len(rows) != len(expected):
            raise AssertionError("e2e_missing_freq_mixed: pair count changed by missing frequency")
        for row in rows.values():
            snp_id = row["topSNP"]
            assert_close(
                row["Freq"],
                freq_manifest[snp_id],
                f"e2e_missing_freq_mixed Freq {snp_id}",
                rel_tol=2e-4,
                abs_tol=2e-5,
            )

    suite.positive(
        "e2e_missing_freq_mixed_bfile",
        [
            "--bfile", bfile,
            "--beqtl-summary", exp_missing_mixed,
            "--beqtl-summary", out_missing_mixed,
            "--out", "res",
        ],
        e2e_checker(
            exp_dense_lookup,
            out_dense_lookup,
            all_exp_ids,
            all_out_ids,
            "e2e_missing_freq_mixed_bfile",
            extra_check=check_e2e_missing_freq_mixed,
        ),
        stdout_has=("0 SNPs (0.00% <= 5.00%)",),
    )

    def check_e2e_heidi_off_freq(rows, cwd, expected):
        for row in rows.values():
            if row["Freq"] != "-9":
                raise AssertionError(f"e2e_heidi_off_missing_freq: expected Freq -9, got {row['Freq']}")
            if row["p_HEIDI"] != "NA" or row["nsnp_HEIDI"] != "NA":
                raise AssertionError("e2e_heidi_off_missing_freq: expected NA HEIDI columns")

    suite.positive(
        "e2e_heidi_off_missing_esi_freq_no_bfile",
        [
            "--heidi-off",
            "--beqtl-summary", exp_all_missing,
            "--beqtl-summary", prefixes["out_dense"],
            "--out", "res",
        ],
        e2e_checker(
            exp_dense_lookup,
            out_dense_lookup,
            all_exp_ids,
            all_out_ids,
            "e2e_heidi_off_missing_esi_freq_no_bfile",
            extra_check=check_e2e_heidi_off_freq,
        ),
        stdout_has=("0 SNPs (0.00% <= 5.00%)",),
    )

    def check_e2e_ld_na(rows, cwd, expected):
        for row in rows.values():
            if row["p_HEIDI"] != "NA" or row["nsnp_HEIDI"] != "NA":
                raise AssertionError("e2e_ld_limits_tight_heidi_na: expected NA HEIDI columns")

    suite.positive(
        "e2e_ld_limits_tight_heidi_na",
        [
            "--bfile", bfile,
            "--beqtl-summary", prefixes["exp_dense"],
            "--beqtl-summary", prefixes["out_dense"],
            "--ld-lower-limit", "0", "--ld-upper-limit", "0",
            "--out", "res",
        ],
        e2e_checker(
            exp_dense_lookup,
            out_dense_lookup,
            all_exp_ids,
            all_out_ids,
            "e2e_ld_limits_tight_heidi_na",
            extra_check=check_e2e_ld_na,
        ),
    )

    suite.positive(
        "e2e_sample_overlap_mmecs_exact_boundary",
        [
            "--bfile", bfile,
            "--beqtl-summary", prefixes["exp_dense"],
            "--beqtl-summary", prefixes["out_dense"],
            "--sample-overlap", "--pmecs", "0.1", "--mmecs", "10",
            "--out", "res",
        ],
        e2e_checker(
            exp_dense_lookup,
            out_dense_lookup,
            all_exp_ids,
            all_out_ids,
            "e2e_sample_overlap_mmecs_exact_boundary",
            oracle_kwargs={"sample_overlap": True, "pmecs": 0.1, "min_cor": 10},
        ),
    )

    suite.positive(
        "e2e_sample_overlap_mmecs_just_above_boundary",
        [
            "--bfile", bfile,
            "--beqtl-summary", prefixes["exp_dense"],
            "--beqtl-summary", prefixes["out_dense"],
            "--sample-overlap", "--pmecs", "0.1", "--mmecs", "11",
            "--out", "res",
        ],
        e2e_checker(
            exp_dense_lookup,
            out_dense_lookup,
            all_exp_ids,
            all_out_ids,
            "e2e_sample_overlap_mmecs_just_above_boundary",
            oracle_kwargs={"sample_overlap": True, "pmecs": 0.1, "min_cor": 11},
        ),
    )

    # e2e negatives / diagnostics.
    target_pair = write_list(
        "e2e_target_pair",
        [f"{weak_snp}\t{c0}", f"{weak_snp}\t{c3}"],
    )
    suite.negative(
        "e2e_neg_target_snp_conflict_target_list",
        [
            "--bfile", bfile,
            "--beqtl-summary", prefixes["exp_dense"],
            "--beqtl-summary", prefixes["out_dense"],
            "--target-snp", weak_snp,
            "--extract-target-snp-probe", target_pair,
            "--out", "res",
        ],
        "ERROR: --target-snp and --target-snp-probe-list both found in your command. please disable one.",
    )
    suite.negative(
        "e2e_neg_target_list_conflict_snp_list",
        [
            "--bfile", bfile,
            "--beqtl-summary", prefixes["exp_dense"],
            "--beqtl-summary", prefixes["out_dense"],
            "--extract-target-snp-probe", target_pair,
            "--extract-snp-probe", target_pair,
            "--out", "res",
        ],
        "ERROR: --extract-target-snp-probe and --extract-snp-probe both found in your command. please disable one.",
    )
    suite.negative(
        "e2e_neg_ld_min_above_top",
        [
            "--bfile", bfile,
            "--beqtl-summary", prefixes["exp_dense"],
            "--beqtl-summary", prefixes["out_dense"],
            "--ld-lower-limit", "0.9", "--ld-upper-limit", "0.1",
            "--out", "res",
        ],
        "ERROR: --ld-min 0.900000 is larger than --ld-top 0.100000.",
    )
    suite.negative(
        "e2e_neg_missing_bfile",
        [
            "--beqtl-summary", prefixes["exp_dense"],
            "--beqtl-summary", prefixes["out_dense"],
            "--out", "res",
        ],
        "Error: please input Plink file for SMR analysis by the flag --bfile.",
    )
    suite.negative(
        "e2e_neg_freq_abort_bfile",
        [
            "--bfile", bfile,
            "--beqtl-summary", prefixes["exp_dense"],
            "--beqtl-summary", out_wrong_freq,
            "--out", "res",
        ],
        "ERROR: the analysis stopped because more than 5.00% of the SNPs were removed by the allele frequency difference check.",
    )
    suite.negative(
        "e2e_neg_freq_abort_heidi_off",
        [
            "--heidi-off",
            "--beqtl-summary", prefixes["exp_dense"],
            "--beqtl-summary", out_wrong_freq,
            "--out", "res",
        ],
        "ERROR: the analysis stopped because more than 5.00% of the SNPs were removed by the allele frequency difference check.",
    )
    background_list = write_list("e2e_background_snp", [background_snp])
    suite.negative(
        "e2e_neg_outcome_no_cells_after_extract_snp",
        [
            "--bfile", bfile,
            "--beqtl-summary", prefixes["exp_dense"],
            "--beqtl-summary", prefixes["out_sparse"],
            "--extract-snp", background_list,
            "--out", "res",
        ],
        "No data included in the analysis.",
    )
    suite.negative(
        "e2e_neg_exposure_no_cells_after_extract_snp",
        [
            "--heidi-off",
            "--beqtl-summary", prefixes["exp_sparse"],
            "--beqtl-summary", prefixes["out_dense"],
            "--extract-snp", background_list,
            "--out", "res",
        ],
        "ERROR: no data included in the analysis.",
    )
    suite.negative(
        "e2e_neg_output_open_error",
        [
            "--bfile", bfile,
            "--beqtl-summary", prefixes["exp_dense"],
            "--beqtl-summary", prefixes["out_dense"],
            "--disable-freq-ck",
            "--out", "missing_dir/res",
        ],
        "ERROR: open error missing_dir/res.smr",
    )

    name = "e2e_neg_header_write_error"
    suite.record(name, "negative", ["--out", "res"])
    if not skip_dev_full_scenario(name):
        cwd = suite.fresh_cwd("candidate_negative", name)
        symlink_to_full(cwd / "res.smr")
        result = suite.step(
            suite.binary,
            [
                "--bfile", bfile,
                "--beqtl-summary", prefixes["exp_dense"],
                "--beqtl-summary", prefixes["out_dense"],
                "--out", "res",
            ],
            cwd,
            "neg",
            expected_returncode=1,
        )
        combined = result.stdout + "\n" + result.stderr
        if "ERROR: in writing file res.smr" not in combined:
            raise AssertionError(f"{name}: missing write diagnostic\n{combined[-1500:]}")
        suite.negative_count += 1
    else:
        suite.skipped_write_failures.append(name)

    # ------------------------------------------------------------------
    # plot_newheidi scenarios
    # ------------------------------------------------------------------
    all_cis_ids = {probe["id"] for probe in exp_dense_lookup["epi"] if probe["chr"] == target_meta["chr"]}

    # Probe-window exact boundaries using existing probe positions:
    # PROBE1=1053000, PROBE2=1083000. wind=30 includes the exact edge, 29 excludes.
    p1_target_probe = c0
    p2_target_probe = c1
    p1_bp = exp_dense_lookup["epi_by_id"][p1_target_probe]["bp"]
    p2_bp = exp_dense_lookup["epi_by_id"][p2_target_probe]["bp"]
    if p2_bp - p1_bp != 30_000:
        raise AssertionError("fixture PROBE1/PROBE2 spacing no longer matches window boundary test")

    def make_newheidi_common_checker(
        scenario,
        target_id,
        lookup,
        rows,
        annotations_for_check,
        window_kb,
        expected_ids,
        **kwargs
    ):
        def check(cwd):
            stats = oracle_plot_newheidi_probes(
                lookup,
                gwas_map_from_rows(rows),
                expected_ids,
                allowed_snp_ids=kwargs.get("allowed_snp_ids"),
                target_snp=kwargs.get("target_snp"),
                sample_overlap=kwargs.get("sample_overlap"),
            )
            if set(stats) != set(expected_ids):
                raise AssertionError(
                    f"{scenario}: oracle expected probes {sorted(stats)} != {sorted(expected_ids)}"
                )
            verify_newheidi_plot(
                cwd,
                "res",
                target_id,
                lookup,
                rows,
                annotations_for_check,
                window_kb,
                expected_ids,
                expected_probe_stats=stats,
                allowed_snp_ids=kwargs.get("allowed_snp_ids"),
                expect_gene_section=kwargs.get("expect_gene_section", True),
                expected_na_phet=kwargs.get("expected_na_phet"),
                label=scenario,
                extra_check=kwargs.get("extra_check"),
            )

        return check

    suite.positive(
        "plot_newheidi_probe_window_right_edge_inclusive",
        [
            "--bfile", bfile,
            "--gwas-summary", gwas,
            "--beqtl-summary", prefixes["exp_dense"],
            "--plot", "--probe", p1_target_probe,
            "--probe-wind", "30",
            "--gene-list", gene_anno,
            "--out", "res",
        ],
        make_newheidi_common_checker(
            "plot_newheidi_probe_window_right_edge_inclusive",
            p1_target_probe,
            exp_dense_lookup,
            gwas_rows,
            annotations,
            30,
            {p1_target_probe, p2_target_probe},
        ),
    )

    suite.positive(
        "plot_newheidi_probe_window_right_edge_excluded",
        [
            "--bfile", bfile,
            "--gwas-summary", gwas,
            "--beqtl-summary", prefixes["exp_dense"],
            "--plot", "--probe", p1_target_probe,
            "--probe-wind", "29",
            "--gene-list", gene_anno,
            "--out", "res",
        ],
        make_newheidi_common_checker(
            "plot_newheidi_probe_window_right_edge_excluded",
            p1_target_probe,
            exp_dense_lookup,
            gwas_rows,
            annotations,
            29,
            {p1_target_probe},
        ),
    )

    suite.positive(
        "plot_newheidi_probe_window_left_edge_inclusive",
        [
            "--bfile", bfile,
            "--gwas-summary", gwas,
            "--beqtl-summary", prefixes["exp_dense"],
            "--plot", "--probe", p2_target_probe,
            "--probe-wind", "30",
            "--gene-list", gene_anno,
            "--out", "res",
        ],
        make_newheidi_common_checker(
            "plot_newheidi_probe_window_left_edge_inclusive",
            p2_target_probe,
            exp_dense_lookup,
            gwas_rows,
            annotations,
            30,
            {p1_target_probe, p2_target_probe},
        ),
    )

    # plot_newheidi sample-overlap minCor boundary: pmecs=0.1 null counts per
    # probe are 9,7,9,6,9,10; minCor=7 keeps PROBE3 exactly, 8 excludes it.
    pmecs_plot = 0.1
    pm_counts = {}
    for probe_id in all_cis_ids:
        probe = exp_dense_lookup["epi_by_id"][probe_id]
        zmecs = NormalDist().inv_cdf(1.0 - pmecs_plot / 2.0)
        count = 0
        for snp in exp_dense_lookup["esi"]:
            if snp["chr"] != probe["chr"] or abs(snp["bp"] - probe["bp"]) > CIS_ITVL_KB * 1000:
                continue
            cell = exp_dense_lookup["cells"].get((probe_id, snp["id"]))
            grow = gwas_map.get(snp["id"])
            if cell is None or grow is None:
                continue
            if abs(cell[0] / cell[1]) < zmecs and abs(float(grow["b"]) / float(grow["se"])) < zmecs:
                count += 1
        pm_counts[probe_id] = count
    sorted_counts = sorted(pm_counts.items(), key=lambda item: (item[1], item[0]))
    boundary_count = sorted_counts[0][1]
    expected_at_boundary = {
        probe_id for probe_id, count in pm_counts.items() if count >= boundary_count
    }
    expected_above_boundary = {
        probe_id for probe_id, count in pm_counts.items() if count >= boundary_count + 1
    }
    if len(expected_at_boundary) == len(expected_above_boundary):
        raise AssertionError("sample-overlap minCor fixture has no boundary probe")

    suite.positive(
        "plot_newheidi_sample_overlap_mmecs_exact_boundary",
        [
            "--bfile", bfile,
            "--gwas-summary", gwas,
            "--beqtl-summary", prefixes["exp_dense"],
            "--plot", "--probe", p1_target_probe,
            "--probe-wind", "200",
            "--gene-list", gene_anno,
            "--sample-overlap", "--pmecs", str(pmecs_plot),
            "--mmecs", str(boundary_count),
            "--out", "res",
        ],
        make_newheidi_common_checker(
            "plot_newheidi_sample_overlap_mmecs_exact_boundary",
            p1_target_probe,
            exp_dense_lookup,
            gwas_rows,
            annotations,
            200,
            expected_at_boundary,
            sample_overlap=(pmecs_plot, boundary_count),
        ),
    )

    suite.positive(
        "plot_newheidi_sample_overlap_mmecs_just_above_boundary",
        [
            "--bfile", bfile,
            "--gwas-summary", gwas,
            "--beqtl-summary", prefixes["exp_dense"],
            "--plot", "--probe", p1_target_probe,
            "--probe-wind", "200",
            "--gene-list", gene_anno,
            "--sample-overlap", "--pmecs", str(pmecs_plot),
            "--mmecs", str(boundary_count + 1),
            "--out", "res",
        ],
        make_newheidi_common_checker(
            "plot_newheidi_sample_overlap_mmecs_just_above_boundary",
            p1_target_probe,
            exp_dense_lookup,
            gwas_rows,
            annotations,
            200,
            expected_above_boundary,
            sample_overlap=(pmecs_plot, boundary_count + 1),
        ),
    )

    suite.positive(
        "plot_newheidi_gene_list_multi_and_missing",
        [
            "--bfile", bfile,
            "--gwas-summary", gwas,
            "--beqtl-summary", prefixes["exp_dense"],
            "--plot", "--probe", p1_target_probe,
            "--probe-wind", "200",
            "--gene-list", gene_anno_multi,
            "--out", "res",
        ],
        make_newheidi_common_checker(
            "plot_newheidi_gene_list_multi_and_missing",
            p1_target_probe,
            exp_dense_lookup,
            gwas_rows,
            annotations_multi,
            200,
            all_cis_ids,
        ),
    )

    suite.positive(
        "plot_newheidi_gene_list_empty_omits_gene_section",
        [
            "--bfile", bfile,
            "--gwas-summary", gwas,
            "--beqtl-summary", prefixes["exp_dense"],
            "--plot", "--probe", p1_target_probe,
            "--probe-wind", "200",
            "--gene-list", gene_anno_empty,
            "--out", "res",
        ],
        make_newheidi_common_checker(
            "plot_newheidi_gene_list_empty_omits_gene_section",
            p1_target_probe,
            exp_dense_lookup,
            gwas_rows,
            [],
            200,
            all_cis_ids,
            expect_gene_section=False,
        ),
    )

    probe5_id = c4
    suite.positive(
        "plot_newheidi_gene_list_no_gene_in_window",
        [
            "--bfile", bfile,
            "--gwas-summary", gwas,
            "--beqtl-summary", prefixes["exp_dense"],
            "--plot", "--probe", probe5_id,
            "--probe-wind", "10",
            "--gene-list", gene_anno_far,
            "--out", "res",
        ],
        make_newheidi_common_checker(
            "plot_newheidi_gene_list_no_gene_in_window",
            probe5_id,
            exp_dense_lookup,
            gwas_rows,
            annotations_far,
            10,
            {probe5_id},
        ),
    )

    suite.positive(
        "plot_newheidi_heidi_mtd0_legacy_default",
        [
            "--bfile", bfile,
            "--gwas-summary", gwas,
            "--beqtl-summary", prefixes["exp_dense"],
            "--plot", "--probe", p1_target_probe,
            "--probe-wind", "200",
            "--gene-list", gene_anno,
            "--heidi-mtd", "0",
            "--out", "res",
        ],
        make_newheidi_common_checker(
            "plot_newheidi_heidi_mtd0_legacy_default",
            p1_target_probe,
            exp_dense_lookup,
            gwas_rows,
            annotations,
            200,
            all_cis_ids,
        ),
    )

    suite.positive(
        "plot_newheidi_heidi_mtd0_min_m_skip",
        [
            "--bfile", bfile,
            "--gwas-summary", gwas,
            "--beqtl-summary", prefixes["exp_dense"],
            "--plot", "--probe", p1_target_probe,
            "--probe-wind", "200",
            "--gene-list", gene_anno,
            "--heidi-mtd", "0", "--heidi-min-m", "100",
            "--out", "res",
        ],
        make_newheidi_common_checker(
            "plot_newheidi_heidi_mtd0_min_m_skip",
            p1_target_probe,
            exp_dense_lookup,
            gwas_rows,
            annotations,
            200,
            all_cis_ids,
            expected_na_phet=all_cis_ids,
        ),
        stdout_has=("INFO: HEIDI test is skipped because the number of SNPs",),
    )

    suite.positive(
        "plot_newheidi_heidi_new_min_m_skip",
        [
            "--bfile", bfile,
            "--gwas-summary", gwas,
            "--beqtl-summary", prefixes["exp_dense"],
            "--plot", "--probe", p1_target_probe,
            "--probe-wind", "200",
            "--gene-list", gene_anno,
            "--heidi-min-m", "100",
            "--out", "res",
        ],
        make_newheidi_common_checker(
            "plot_newheidi_heidi_new_min_m_skip",
            p1_target_probe,
            exp_dense_lookup,
            gwas_rows,
            annotations,
            200,
            all_cis_ids,
            expected_na_phet=all_cis_ids,
        ),
    )

    suite.positive(
        "plot_newheidi_ld_limits_tight_heidi_na",
        [
            "--bfile", bfile,
            "--gwas-summary", gwas,
            "--beqtl-summary", prefixes["exp_dense"],
            "--plot", "--probe", p1_target_probe,
            "--probe-wind", "200",
            "--gene-list", gene_anno,
            "--ld-lower-limit", "0", "--ld-upper-limit", "0",
            "--out", "res",
        ],
        make_newheidi_common_checker(
            "plot_newheidi_ld_limits_tight_heidi_na",
            p1_target_probe,
            exp_dense_lookup,
            gwas_rows,
            annotations,
            200,
            all_cis_ids,
            expected_na_phet=all_cis_ids,
        ),
    )

    suite.positive(
        "plot_newheidi_ld_filter_disabled",
        [
            "--bfile", bfile,
            "--gwas-summary", gwas,
            "--beqtl-summary", prefixes["exp_dense"],
            "--plot", "--probe", p1_target_probe,
            "--probe-wind", "200",
            "--gene-list", gene_anno,
            "--ld-lower-limit", "0", "--ld-upper-limit", "1",
            "--out", "res",
        ],
        make_newheidi_common_checker(
            "plot_newheidi_ld_filter_disabled",
            p1_target_probe,
            exp_dense_lookup,
            gwas_rows,
            annotations,
            200,
            all_cis_ids,
        ),
    )

    exclude_for_plot = write_list("plot_exclude_snp", ["rs1006"])
    plot_exclude_allowed = {
        snp["id"] for snp in exp_dense_lookup["esi"] if snp["id"] != "rs1006"
    }
    plot_exclude_lookup = filter_lookup(exp_dense_lookup, snp_ids=plot_exclude_allowed)

    def check_plot_exclude(cwd):
        verify_newheidi_plot(
            cwd,
            "res",
            p1_target_probe,
            plot_exclude_lookup,
            gwas_rows,
            annotations,
            200,
            all_cis_ids,
            expected_probe_stats=oracle_plot_newheidi_probes(
                plot_exclude_lookup,
                gwas_map_from_rows(gwas_rows),
                all_cis_ids,
                allowed_snp_ids=plot_exclude_allowed,
            ),
            allowed_snp_ids=plot_exclude_allowed,
            label="plot_newheidi_exclude_snp_top",
        )

    suite.positive(
        "plot_newheidi_exclude_snp_top",
        [
            "--bfile", bfile,
            "--gwas-summary", gwas,
            "--beqtl-summary", prefixes["exp_dense"],
            "--plot", "--probe", p1_target_probe,
            "--probe-wind", "200",
            "--gene-list", gene_anno,
            "--exclude-snp", exclude_for_plot,
            "--out", "res",
        ],
        check_plot_exclude,
    )

    mqtl_missing_lookup = read_besd_lookup(mqtl_missing_freq)
    mqtl_missing_lookup["orientations"] = make_orientations_from_manifest(manifest)
    gwas_missing_rows = read_table(gwas_missing_freq)[1]

    def check_plot_missing_freq(cwd):
        stats = oracle_plot_newheidi_probes(
            mqtl_missing_lookup,
            gwas_map_from_rows(gwas_missing_rows),
            all_cis_ids,
        )
        verify_newheidi_plot(
            cwd,
            "res",
            p1_target_probe,
            mqtl_missing_lookup,
            gwas_missing_rows,
            annotations,
            200,
            all_cis_ids,
            expected_probe_stats=stats,
            label="plot_newheidi_missing_freq_mixed",
        )

    suite.positive(
        "plot_newheidi_missing_freq_mixed",
        [
            "--bfile", bfile,
            "--gwas-summary", gwas_missing_freq,
            "--beqtl-summary", mqtl_missing_freq,
            "--plot", "--probe", p1_target_probe,
            "--probe-wind", "200",
            "--gene-list", gene_anno,
            "--out", "res",
        ],
        check_plot_missing_freq,
        stdout_has=("frequency",),
    )

    def check_plot_target(cwd):
        stats = oracle_plot_newheidi_probes(
            exp_dense_lookup,
            gwas_map,
            all_cis_ids,
            target_snp=weak_snp,
        )
        verify_newheidi_plot(
            cwd,
            "res",
            p1_target_probe,
            exp_dense_lookup,
            gwas_rows,
            annotations,
            200,
            all_cis_ids,
            expected_probe_stats=stats,
            label="plot_newheidi_target_snp",
        )

    suite.positive(
        "plot_newheidi_target_snp",
        [
            "--bfile", bfile,
            "--gwas-summary", gwas,
            "--beqtl-summary", prefixes["exp_dense"],
            "--plot", "--probe", p1_target_probe,
            "--probe-wind", "200",
            "--gene-list", gene_anno,
            "--target-snp", weak_snp,
            "--out", "res",
        ],
        check_plot_target,
    )

    def check_plot_gwas_only(cwd):
        stats = oracle_plot_newheidi_probes(
            no_cell_exp_lookup,
            gwas_map,
            all_cis_ids,
        )
        verify_newheidi_plot(
            cwd,
            "res",
            p1_target_probe,
            no_cell_exp_lookup,
            gwas_rows,
            annotations,
            200,
            all_cis_ids,
            expected_probe_stats=stats,
            label="plot_newheidi_gwas_only_snp",
        )
        sections = parse_plot_file(Path(cwd) / "plot" / f"res.{p1_target_probe}.txt")
        if missing_cell_snp not in {row[0] for row in sections["$SNP"][1]}:
            raise AssertionError("plot_newheidi_gwas_only_snp: missing-cell SNP absent from $SNP")

    suite.positive(
        "plot_newheidi_gwas_only_snp",
        [
            "--bfile", bfile,
            "--gwas-summary", gwas,
            "--beqtl-summary", fixture_dir / "exp_no_cells_snp",
            "--plot", "--probe", p1_target_probe,
            "--probe-wind", "200",
            "--gene-list", gene_anno,
            "--out", "res",
        ],
        check_plot_gwas_only,
    )

    # plot_newheidi negatives / diagnostics.
    suite.negative(
        "plot_newheidi_neg_freq_abort",
        [
            "--bfile", bfile,
            "--gwas-summary", gwas_wrong_freq,
            "--beqtl-summary", prefixes["exp_dense"],
            "--plot", "--probe", p1_target_probe,
            "--probe-wind", "200",
            "--gene-list", gene_anno,
            "--out", "res",
        ],
        "ERROR: the analysis stopped because more than 5.00% of the SNPs were removed by the allele frequency difference check.",
    )
    suite.negative(
        "plot_newheidi_neg_missing_probe",
        [
            "--bfile", bfile,
            "--gwas-summary", gwas,
            "--beqtl-summary", prefixes["exp_dense"],
            "--plot", "--probe", "PROBE_DOES_NOT_EXIST",
            "--probe-wind", "200",
            "--gene-list", gene_anno,
            "--out", "res",
        ],
        "ERROR: Can't find probe PROBE_DOES_NOT_EXIST in the dataset. Please check.",
    )
    suite.negative(
        "plot_newheidi_neg_target_snp_missing",
        [
            "--bfile", bfile,
            "--gwas-summary", gwas,
            "--beqtl-summary", prefixes["exp_dense"],
            "--plot", "--probe", p1_target_probe,
            "--probe-wind", "200",
            "--gene-list", gene_anno,
            "--target-snp", "rs9999",
            "--out", "res",
        ],
        "Error: No probe is retained for analysis.",
    )
    suite.negative(
        "plot_newheidi_neg_sample_overlap_no_probe",
        [
            "--bfile", bfile,
            "--gwas-summary", gwas,
            "--beqtl-summary", prefixes["exp_dense"],
            "--plot", "--probe", p1_target_probe,
            "--probe-wind", "200",
            "--gene-list", gene_anno,
            "--sample-overlap", "--mmecs", "100",
            "--heidi-off",
            "--out", "res",
        ],
        "Error: No probe is retained for analysis.",
    )

    name = "plot_newheidi_neg_plot_write_error"
    suite.record(name, "negative", ["--out", "res"])
    if not skip_dev_full_scenario(name):
        cwd = suite.fresh_cwd("candidate_negative", name)
        (cwd / "plot").mkdir()
        symlink_to_full(cwd / "plot" / f"res.{p1_target_probe}.txt")
        result = suite.step(
            suite.binary,
            [
                "--bfile", bfile,
                "--gwas-summary", gwas,
                "--beqtl-summary", prefixes["exp_dense"],
                "--plot", "--probe", p1_target_probe,
                "--probe-wind", "200",
                "--gene-list", gene_anno,
                "--out", "res",
            ],
            cwd,
            "neg",
            expected_returncode=1,
        )
        combined = result.stdout + "\n" + result.stderr
        if "ERROR: in writing file" not in combined:
            raise AssertionError(f"{name}: missing write diagnostic\n{combined[-1500:]}")
        suite.negative_count += 1
    else:
        suite.skipped_write_failures.append(name)

    # ------------------------------------------------------------------
    # plot_triple scenarios
    # ------------------------------------------------------------------
    def triple_checker(
        target_id,
        window_kb,
        first_prefix,
        second_prefix,
        gwas_rows_for_check,
        annotations_for_check,
        label,
        extra_check=None,
        expected_probe_ids=None,
    ):
        def check(cwd):
            m_lookup = read_besd_lookup(first_prefix)
            e_lookup = read_besd_lookup(second_prefix)
            if window_kb == 200 and expected_probe_ids is None:
                sections = verify_triple_plot(
                    Path(cwd),
                    target_id,
                    m_lookup,
                    e_lookup,
                    annotations_for_check,
                    gwas_rows_for_check,
                    label,
                )
                if extra_check is not None:
                    extra_check(sections, cwd)
                return
            ids = expected_probe_ids
            if ids is None:
                ids = {
                    probe["id"] for probe in e_lookup["epi"] if probe["chr"] == e_lookup["epi_by_id"][target_id]["chr"]
                }
            verify_triple_plot_window(
                cwd,
                target_id,
                window_kb,
                m_lookup,
                e_lookup,
                annotations_for_check,
                gwas_rows_for_check,
                ids,
                label,
                extra_check=extra_check,
            )

        return check

    def assert_triple_probe_ids(expected_ids):
        def check(sections, cwd):
            for tag in ("$eprobe", "$mprobe", "$m2eprobe"):
                ids = {row[0] for row in sections[tag][1]}
                if ids != expected_ids:
                    raise AssertionError(f"{tag} IDs {sorted(ids)} != {sorted(expected_ids)}")

        return check

    suite.positive(
        "plot_triple_sparse",
        [
            "--bfile", bfile,
            "--gwas-summary", gwas,
            "--beqtl-summary", prefixes["exp_sparse"],
            "--beqtl-summary", prefixes["out_sparse"],
            "--plot", "--probe", p1_target_probe,
            "--probe-wind", "200",
            "--gene-list", gene_anno,
            "--out", "res",
        ],
        triple_checker(
            p1_target_probe,
            200,
            prefixes["exp_sparse"],
            prefixes["out_sparse"],
            gwas_rows,
            annotations,
            "plot_triple_sparse",
        ),
    )

    suite.positive(
        "plot_triple_probe_window_edge_inclusive",
        [
            "--bfile", bfile,
            "--gwas-summary", gwas,
            "--beqtl-summary", prefixes["exp_dense"],
            "--beqtl-summary", prefixes["out_dense"],
            "--plot", "--probe", p1_target_probe,
            "--probe-wind", "30",
            "--gene-list", gene_anno,
            "--out", "res",
        ],
        triple_checker(
            p1_target_probe,
            30,
            prefixes["exp_dense"],
            prefixes["out_dense"],
            gwas_rows,
            annotations,
            "plot_triple_probe_window_edge_inclusive",
            extra_check=assert_triple_probe_ids({p1_target_probe, p2_target_probe}),
            expected_probe_ids={p1_target_probe, p2_target_probe},
        ),
    )

    suite.positive(
        "plot_triple_probe_window_edge_excluded",
        [
            "--bfile", bfile,
            "--gwas-summary", gwas,
            "--beqtl-summary", prefixes["exp_dense"],
            "--beqtl-summary", prefixes["out_dense"],
            "--plot", "--probe", p1_target_probe,
            "--probe-wind", "29",
            "--gene-list", gene_anno,
            "--out", "res",
        ],
        triple_checker(
            p1_target_probe,
            29,
            prefixes["exp_dense"],
            prefixes["out_dense"],
            gwas_rows,
            annotations,
            "plot_triple_probe_window_edge_excluded",
            extra_check=assert_triple_probe_ids({p1_target_probe}),
            expected_probe_ids={p1_target_probe},
        ),
    )

    suite.positive(
        "plot_triple_maf_filter",
        [
            "--bfile", bfile,
            "--gwas-summary", gwas,
            "--beqtl-summary", prefixes["exp_dense"],
            "--beqtl-summary", prefixes["out_dense"],
            "--plot", "--probe", p1_target_probe,
            "--probe-wind", "200",
            "--gene-list", gene_anno,
            "--maf", "0.15",
            "--out", "res",
        ],
        triple_checker(
            p1_target_probe,
            200,
            prefixes["exp_dense"],
            prefixes["out_dense"],
            gwas_rows,
            annotations,
            "plot_triple_maf_filter",
        ),
        stdout_has=("After pruning SNPs with MAF > 0.15",),
    )

    suite.positive(
        "plot_triple_ld_filter_disabled",
        [
            "--bfile", bfile,
            "--gwas-summary", gwas,
            "--beqtl-summary", prefixes["exp_dense"],
            "--beqtl-summary", prefixes["out_dense"],
            "--plot", "--probe", p1_target_probe,
            "--probe-wind", "200",
            "--gene-list", gene_anno,
            "--ld-lower-limit", "0", "--ld-upper-limit", "1",
            "--out", "res",
        ],
        triple_checker(
            p1_target_probe,
            200,
            prefixes["exp_dense"],
            prefixes["out_dense"],
            gwas_rows,
            annotations,
            "plot_triple_ld_filter_disabled",
        ),
    )

    def check_triple_missing_freq(cwd):
        m_lookup = read_besd_lookup(mqtl_missing_freq)
        e_lookup = read_besd_lookup(eqtl_missing_freq)
        verify_triple_plot(
            Path(cwd),
            p1_target_probe,
            m_lookup,
            e_lookup,
            annotations,
            read_table(gwas_missing_freq)[1],
            "plot_triple_missing_freq_mixed",
        )

    suite.positive(
        "plot_triple_missing_freq_mixed",
        [
            "--bfile", bfile,
            "--gwas-summary", gwas_missing_freq,
            "--beqtl-summary", mqtl_missing_freq,
            "--beqtl-summary", eqtl_missing_freq,
            "--plot", "--probe", p1_target_probe,
            "--probe-wind", "200",
            "--gene-list", gene_anno,
            "--out", "res",
        ],
        check_triple_missing_freq,
        stdout_has=("frequency",),
    )

    suite.positive(
        "plot_triple_gene_list_multi_missing",
        [
            "--bfile", bfile,
            "--gwas-summary", gwas,
            "--beqtl-summary", prefixes["exp_dense"],
            "--beqtl-summary", prefixes["out_dense"],
            "--plot", "--probe", p1_target_probe,
            "--probe-wind", "200",
            "--gene-list", gene_anno_multi,
            "--out", "res",
        ],
        triple_checker(
            p1_target_probe,
            200,
            prefixes["exp_dense"],
            prefixes["out_dense"],
            gwas_rows,
            annotations_multi,
            "plot_triple_gene_list_multi_missing",
        ),
    )

    suite.positive(
        "plot_triple_heidi_mtd0_legacy",
        [
            "--bfile", bfile,
            "--gwas-summary", gwas,
            "--beqtl-summary", prefixes["exp_dense"],
            "--beqtl-summary", prefixes["out_dense"],
            "--plot", "--probe", p1_target_probe,
            "--probe-wind", "200",
            "--gene-list", gene_anno,
            "--heidi-mtd", "0",
            "--out", "res",
        ],
        triple_checker(
            p1_target_probe,
            200,
            prefixes["exp_dense"],
            prefixes["out_dense"],
            gwas_rows,
            annotations,
            "plot_triple_heidi_mtd0_legacy",
        ),
    )

    def check_triple_gwas_only(cwd):
        verify_triple_plot(
            Path(cwd),
            p1_target_probe,
            no_cell_exp_lookup,
            no_cell_out_lookup,
            annotations,
            gwas_rows,
            "plot_triple_gwas_only_snp",
        )
        sections = parse_triple_plot(Path(cwd) / "plot" / f"res.{p1_target_probe}.txt")
        if missing_cell_snp not in {row[0] for row in sections["$SNP"][1]}:
            raise AssertionError("plot_triple_gwas_only_snp: missing-cell SNP absent from $SNP")
        if missing_cell_snp in {
            row[0] for rows in sections["$eQTL"][1].values() for row in rows
        }:
            raise AssertionError("plot_triple_gwas_only_snp: missing-cell SNP appears in $eQTL")

    suite.positive(
        "plot_triple_gwas_only_snp",
        [
            "--bfile", bfile,
            "--gwas-summary", gwas,
            "--beqtl-summary", fixture_dir / "exp_no_cells_snp",
            "--beqtl-summary", fixture_dir / "out_no_cells_snp",
            "--plot", "--probe", p1_target_probe,
            "--probe-wind", "200",
            "--gene-list", gene_anno,
            "--out", "res",
        ],
        check_triple_gwas_only,
    )

    # plot_triple negatives / diagnostics.
    suite.negative(
        "plot_triple_neg_empty_gene_list",
        [
            "--bfile", bfile,
            "--gwas-summary", gwas,
            "--beqtl-summary", prefixes["exp_dense"],
            "--beqtl-summary", prefixes["out_dense"],
            "--plot", "--probe", p1_target_probe,
            "--probe-wind", "200",
            "--gene-list", gene_anno_empty,
            "--out", "res",
        ],
        "ERROR: please input the gene list file containing strand information.",
    )
    suite.negative(
        "plot_triple_neg_ld_min_above_top",
        [
            "--bfile", bfile,
            "--gwas-summary", gwas,
            "--beqtl-summary", prefixes["exp_dense"],
            "--beqtl-summary", prefixes["out_dense"],
            "--plot", "--probe", p1_target_probe,
            "--probe-wind", "200",
            "--gene-list", gene_anno,
            "--ld-lower-limit", "0.9", "--ld-upper-limit", "0.1",
            "--out", "res",
        ],
        "ERROR: --ld-min 0.900000 is larger than --ld-top 0.100000.",
    )
    suite.negative(
        "plot_triple_neg_ld_upper_zero_no_probe",
        [
            "--bfile", bfile,
            "--gwas-summary", gwas,
            "--beqtl-summary", prefixes["exp_dense"],
            "--beqtl-summary", prefixes["out_dense"],
            "--plot", "--probe", p1_target_probe,
            "--probe-wind", "200",
            "--gene-list", gene_anno,
            "--ld-lower-limit", "0", "--ld-upper-limit", "0",
            "--out", "res",
        ],
        "Error: No probe is retained for analysis.",
    )
    suite.negative(
        "plot_triple_neg_freq_abort_eqtl_stage",
        [
            "--bfile", bfile,
            "--gwas-summary", gwas_wrong_freq,
            "--beqtl-summary", prefixes["exp_dense"],
            "--beqtl-summary", prefixes["out_dense"],
            "--plot", "--probe", p1_target_probe,
            "--probe-wind", "200",
            "--gene-list", gene_anno,
            "--out", "res",
        ],
        "ERROR: the analysis stopped because more than 5.00% of the SNPs were removed by the allele frequency difference check.",
    )
    suite.negative(
        "plot_triple_neg_freq_abort_mqtl_stage",
        [
            "--bfile", bfile,
            "--gwas-summary", gwas,
            "--beqtl-summary", mqtl_wrong_freq,
            "--beqtl-summary", prefixes["out_dense"],
            "--plot", "--probe", p1_target_probe,
            "--probe-wind", "200",
            "--gene-list", gene_anno,
            "--out", "res",
        ],
        "ERROR: the analysis stopped because more than 5.00% of the SNPs were removed by the allele frequency difference check.",
    )
    suite.negative(
        "plot_triple_neg_heidi_min_m_too_large",
        [
            "--bfile", bfile,
            "--gwas-summary", gwas,
            "--beqtl-summary", prefixes["exp_dense"],
            "--beqtl-summary", prefixes["out_dense"],
            "--plot", "--probe", p1_target_probe,
            "--probe-wind", "200",
            "--gene-list", gene_anno,
            "--heidi-min-m", "100",
            "--out", "res",
        ],
        "ERROR: 34  common SNPs (less than parameter m_hetero: 100 are included from eTrait",
    )

    name = "plot_triple_neg_plot_write_error"
    suite.record(name, "negative", ["--out", "res"])
    if not skip_dev_full_scenario(name):
        cwd = suite.fresh_cwd("candidate_negative", name)
        (cwd / "plot").mkdir()
        symlink_to_full(cwd / "plot" / f"res.{p1_target_probe}.txt")
        result = suite.step(
            suite.binary,
            [
                "--bfile", bfile,
                "--gwas-summary", gwas,
                "--beqtl-summary", prefixes["exp_dense"],
                "--beqtl-summary", prefixes["out_dense"],
                "--plot", "--probe", p1_target_probe,
                "--probe-wind", "200",
                "--gene-list", gene_anno,
                "--out", "res",
            ],
            cwd,
            "neg",
            expected_returncode=1,
        )
        combined = result.stdout + "\n" + result.stderr
        if "ERROR: in writing file" not in combined:
            raise AssertionError(f"{name}: missing write diagnostic\n{combined[-1500:]}")
        suite.negative_count += 1
    else:
        suite.skipped_write_failures.append(name)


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

    work_dir = Path(args.work_dir).resolve()
    if work_dir.exists():
        shutil.rmtree(work_dir)
    work_dir.mkdir(parents=True, exist_ok=True)
    fixtures = prepare_fixtures(args.smr.resolve(), work_dir, args.seed, args.individuals)
    suite = OptionalWorkflowSuite(args.smr.resolve(), args.reference, work_dir)
    run_suite(suite, fixtures, args)
    print(
        f"Optional workflow regression passed: {suite.positive_count} positive and "
        f"{suite.negative_count} negative scenarios "
        f"({suite.reference_checked} reference byte-checked)"
    )
    if suite.skipped_write_failures:
        print(
            f"Skipped {len(suite.skipped_write_failures)} write-failure scenarios: "
            "/dev/full is not available on this platform"
        )


if __name__ == "__main__":
    main()
