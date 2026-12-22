#!/usr/bin/env python3
"""End-to-end synthetic-data regression tests for the SMR executable."""

import argparse
import json
import math
import os
from pathlib import Path
import struct
import subprocess
import sys


GENERATOR = Path(__file__).with_name("generate_synthetic.py")
RESERVED_UNITS = 16
DENSE_FILE_TYPE_3 = 5
SPARSE_FILE_TYPE_3 = 3


def run_command(command, log_path, timeout=120, expected_returncode=0):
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
        [str(item) for item in command],
        capture_output=True,
        text=True,
        env=environment,
        timeout=timeout,
        check=False,
    )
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


def assert_close(actual, expected, label, rel_tol=2e-4, abs_tol=2e-6):
    actual = float(actual)
    expected = float(expected)
    if not math.isclose(actual, expected, rel_tol=rel_tol, abs_tol=abs_tol):
        raise AssertionError(f"{label}: got {actual:.17g}, expected {expected:.17g}")


def normal_p(z):
    return math.erfc(abs(z) / math.sqrt(2.0))


def read_besd(prefix):
    prefix = Path(prefix)
    data = prefix.with_suffix(".besd").read_bytes()
    if len(data) < 4:
        raise AssertionError(f"Truncated BESD: {prefix}")
    file_type = struct.unpack_from("=I", data)[0]
    if file_type not in (DENSE_FILE_TYPE_3, SPARSE_FILE_TYPE_3):
        raise AssertionError(f"Unsupported BESD type {file_type} in {prefix}")
    header = struct.unpack_from("=16i", data)
    snp_count, probe_count = header[2], header[3]
    cells = {}

    if file_type == DENSE_FILE_TYPE_3:
        offset = RESERVED_UNITS * 4
        expected_size = offset + probe_count * snp_count * 2 * 4
        if len(data) != expected_size:
            raise AssertionError(f"Dense BESD size mismatch: {len(data)} != {expected_size}")
        values = struct.unpack_from(f"={probe_count * snp_count * 2}f", data, offset)
        for probe in range(probe_count):
            start = probe * snp_count * 2
            for snp in range(snp_count):
                beta, se = values[start + snp], values[start + snp_count + snp]
                if abs(se + 9.0) >= 1e-6:
                    cells[probe, snp] = beta, se
    else:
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
            raise AssertionError(f"Sparse BESD size mismatch in {prefix}")
        for probe in range(probe_count):
            start, se_start = columns[probe * 2 : probe * 2 + 2]
            count = se_start - start
            for index in range(count):
                cells[probe, row_ids[start + index]] = values[start + index], values[se_start + index]

    return {
        "type": file_type,
        "snp_count": snp_count,
        "probe_count": probe_count,
        "cells": cells,
    }


def make_unsorted_dense(source_prefix, destination_prefix):
    source_prefix = Path(source_prefix)
    destination_prefix = Path(destination_prefix)
    data = source_prefix.with_suffix(".besd").read_bytes()
    header = struct.unpack_from("=16i", data)
    if header[0] != DENSE_FILE_TYPE_3:
        raise AssertionError("Unsorted fixture source must be dense Type3 BESD")
    snp_count, probe_count = header[2], header[3]
    values = struct.unpack_from(f"={probe_count * snp_count * 2}f", data, RESERVED_UNITS * 4)
    permutation = list(reversed(range(snp_count)))
    reordered = []
    for probe in range(probe_count):
        start = probe * snp_count * 2
        beta = values[start : start + snp_count]
        se = values[start + snp_count : start + snp_count * 2]
        reordered.extend(beta[index] for index in permutation)
        reordered.extend(se[index] for index in permutation)
    destination_prefix.with_suffix(".besd").write_bytes(
        data[: RESERVED_UNITS * 4] + struct.pack(f"={len(reordered)}f", *reordered)
    )
    esi_lines = source_prefix.with_suffix(".esi").read_bytes().splitlines(keepends=True)
    destination_prefix.with_suffix(".esi").write_bytes(b"".join(esi_lines[index] for index in permutation))
    destination_prefix.with_suffix(".epi").write_bytes(source_prefix.with_suffix(".epi").read_bytes())


def read_esi(path):
    rows = read_table(path, header=False)[1]
    return [
        {
            "chr": int(row[0]),
            "id": row[1],
            "bp": int(row[3]),
            "a1": row[4],
            "a2": row[5],
            "freq": float(row[6]),
        }
        for row in rows
    ]


def read_epi(path):
    rows = read_table(path, header=False)[1]
    return [{"chr": int(row[0]), "id": row[1], "bp": int(row[3]), "gene": row[4]} for row in rows]


def validate_besd(prefix, query_path, source_rows, expect_type=None):
    prefix = Path(prefix)
    besd = read_besd(prefix)
    if expect_type is not None and besd["type"] != expect_type:
        raise AssertionError(f"{prefix}: BESD type {besd['type']} != {expect_type}")
    esi = read_esi(prefix.with_suffix(".esi"))
    epi = read_epi(prefix.with_suffix(".epi"))
    if len(esi) != besd["snp_count"] or len(epi) != besd["probe_count"]:
        raise AssertionError(f"{prefix}: ESI/EPI dimensions disagree with BESD")
    snp_index = {row["id"]: index for index, row in enumerate(esi)}
    probe_index = {row["id"]: index for index, row in enumerate(epi)}

    _, query_rows = read_table(query_path)
    expected_keys = {(probe, snp) for probe, snp in besd["cells"]}
    query_keys = set()
    for row in query_rows:
        key = probe_index[row["Probe"]], snp_index[row["SNP"]]
        query_keys.add(key)
        beta, se = besd["cells"][key]
        assert_close(row["b"], beta, f"{prefix} query beta {key}", rel_tol=2e-5, abs_tol=2e-7)
        assert_close(row["SE"], se, f"{prefix} query SE {key}", rel_tol=2e-5, abs_tol=2e-7)
    if query_keys != expected_keys:
        raise AssertionError(f"{prefix}: query returned {len(query_keys)} cells, expected {len(expected_keys)}")

    for row in source_rows:
        key = probe_index[row["Probe"]], snp_index[row["SNP"]]
        if key not in besd["cells"]:
            continue
        beta, se = besd["cells"][key]
        assert_close(row["b"], beta, f"{prefix} source beta {key}")
        assert_close(row["SE"], se, f"{prefix} source SE {key}")
    return besd, query_rows


def compare_queries(left_rows, right_rows, label):
    def keyed(rows):
        return {(row["Probe"], row["SNP"]): row for row in rows}

    left, right = keyed(left_rows), keyed(right_rows)
    if left.keys() != right.keys():
        raise AssertionError(f"{label}: query key sets differ")
    for key in left:
        assert_close(left[key]["b"], right[key]["b"], f"{label} beta {key}")
        assert_close(left[key]["SE"], right[key]["SE"], f"{label} SE {key}")


def read_bld(prefix):
    prefix = Path(prefix)
    data = prefix.with_suffix(".bld").read_bytes()
    header = struct.unpack_from("=16i", data)
    value_count = struct.unpack_from("=Q", data, RESERVED_UNITS * 4)[0]
    snp_count = header[2]
    columns_offset = RESERVED_UNITS * 4 + 8
    columns = struct.unpack_from(f"={snp_count + 1}Q", data, columns_offset)
    values_offset = columns_offset + (snp_count + 1) * 8
    values = struct.unpack_from(f"={value_count}f", data, values_offset)
    if values_offset + value_count * 4 != len(data):
        raise AssertionError(f"BLD size mismatch in {prefix}")
    if columns[-1] != value_count:
        raise AssertionError(f"BLD column total mismatch in {prefix}")
    return header, columns, values


def validate_bld(prefix, manifest, squared=False):
    header, columns, values = read_bld(prefix)
    if header[0] != int(squared):
        raise AssertionError(f"{prefix}: incorrect R/R2 flag")
    snps = manifest["snp"]
    dosages = manifest["dosages"]
    sample_count = len(dosages[0])
    if header[1] != sample_count or header[2] != len(snps):
        raise AssertionError(f"{prefix}: incorrect BLD dimensions")
    standardized = []
    for snp_dosages in dosages:
        observed = [value for value in snp_dosages if value is not None]
        mean = sum(observed) / len(observed)
        centered = [0.0 if value is None else value - mean for value in snp_dosages]
        sd = math.sqrt(sum(value * value for value in centered) / (sample_count - 1))
        if sd == 0:
            raise AssertionError("Synthetic data must not contain monomorphic SNPs")
        standardized.append([value / sd for value in centered])

    expected_columns = [0]
    expected_pairs = []
    window = header[3] * 1000
    for left, left_snp in enumerate(snps):
        count = 0
        for right in range(left + 1, len(snps)):
            right_snp = snps[right]
            if right_snp["chr"] != left_snp["chr"] or right_snp["bp"] - left_snp["bp"] > window:
                break
            expected_pairs.append((left, right))
            count += 1
        expected_columns.append(expected_columns[-1] + count)
    if list(columns) != expected_columns:
        raise AssertionError(f"{prefix}: BLD columns differ from independent layout")

    for left, right in expected_pairs:
        index = columns[left] + right - left - 1
        expected = sum(a * b for a, b in zip(standardized[left], standardized[right])) / (sample_count - 1)
        if squared:
            expected *= expected
        assert_close(values[index], expected, f"{prefix} LD({left},{right})", rel_tol=2e-4, abs_tol=3e-5)


def validate_bld_query(query_path, bld_prefix, manifest, squared=False):
    _, columns, values = read_bld(bld_prefix)
    snp_index = {row["id"]: index for index, row in enumerate(manifest["snp"])}
    _, rows = read_table(query_path)
    for row in rows:
        left, right = snp_index[row["SNP_A"]], snp_index[row["SNP_B"]]
        if left > right:
            left, right = right, left
        value = values[columns[left] + right - left - 1]
        assert_close(row["R2" if squared else "R"], value, f"BLD query {left},{right}", abs_tol=1e-6)


def validate_smr(path):
    _, rows = read_table(path)
    if not rows:
        raise AssertionError(f"{path}: no SMR results")
    for row in rows:
        if "ProbeID" not in row:
            row["ProbeID"] = row["probeID"]
        if "SNP" not in row:
            row["SNP"] = row["topSNP"]
        label = f"{path} {row['ProbeID']}"
        b_gwas, se_gwas = float(row["b_GWAS"]), float(row["se_GWAS"])
        b_eqtl, se_eqtl = float(row["b_eQTL"]), float(row["se_eQTL"])
        expected_b = b_gwas / b_eqtl
        expected_se = math.sqrt(
            (se_gwas * se_gwas * b_eqtl * b_eqtl + se_eqtl * se_eqtl * b_gwas * b_gwas)
            / (b_eqtl**4)
        )
        assert_close(row["b_SMR"], expected_b, f"{label} b_SMR")
        assert_close(row["se_SMR"], expected_se, f"{label} se_SMR")
        expected_p = normal_p(expected_b / expected_se)
        if expected_p > 1e-12:
            assert_close(row["p_SMR"], expected_p, f"{label} p_SMR", rel_tol=2e-3, abs_tol=1e-12)
    return rows


def run_suite(binary, input_dir, output_dir):
    output_dir.mkdir(parents=True, exist_ok=True)
    artifacts = set()

    def command(name, arguments):
        run_command([binary, *arguments], output_dir / "logs" / f"{name}.log")

    def besd_conversion(name, source_flag, source, dense=False):
        prefix = output_dir / name
        command(name, [source_flag, source, "--make-besd-dense" if dense else "--make-besd", "--out", prefix])
        artifacts.update(str(prefix.relative_to(output_dir)) + suffix for suffix in (".besd", ".esi", ".epi"))
        query = output_dir / f"{name}_query"
        command(f"{name}_query", ["--beqtl-summary", prefix, "--query", "1", "--out", query])
        artifacts.add(str(query.relative_to(output_dir)) + ".txt")
        return prefix, query.with_suffix(".txt")

    q_sparse = besd_conversion("q_sparse", "--qfile", input_dir / "eqtl.qfile")
    q_dense = besd_conversion("q_dense", "--qfile", input_dir / "eqtl.qfile", dense=True)
    esd_sparse = besd_conversion("esd_sparse", "--eqtl-flist", input_dir / "my.flist")

    combine_list = output_dir / "combine.list"
    combine_list.write_text(f"{q_sparse[0]}\n", encoding="utf-8")
    combined_prefix = output_dir / "combined"
    command("combined", ["--besd-flist", combine_list, "--out", combined_prefix])
    for suffix in (".besd", ".esi", ".epi", ".summary"):
        artifacts.add(str(combined_prefix.relative_to(output_dir)) + suffix)
    combined_query = output_dir / "combined_query"
    command("combined_query", ["--beqtl-summary", combined_prefix, "--query", "1", "--out", combined_query])
    artifacts.add(str(combined_query.relative_to(output_dir)) + ".txt")

    bld_prefixes = {}
    for name, flag in (("bld_r", "--r"), ("bld_r2", "--r2")):
        prefix = output_dir / name
        command(name, ["--bfile", input_dir / "reference", "--make-bld", flag, "--ld-wind", "100", "--out", prefix])
        artifacts.update(str(prefix.relative_to(output_dir)) + suffix for suffix in (".bld", ".esi"))
        query = output_dir / f"{name}_pairs.tsv"
        command(f"{name}_query", ["--bld", prefix, "--query", "--out", query])
        artifacts.add(str(query.relative_to(output_dir)))
        bld_prefixes[name] = prefix

    smr_outputs = {}
    scenarios = {
        "smr_sparse_bfile": ("--bfile", input_dir / "reference", q_sparse[0], 1),
        "smr_dense_bfile": ("--bfile", input_dir / "reference", q_dense[0], 1),
        "smr_sparse_bld_r": ("--bld", bld_prefixes["bld_r"], q_sparse[0], 1),
        "smr_dense_bld_r2": ("--bld", bld_prefixes["bld_r2"], q_dense[0], 1),
        "smr_dense_bfile_t4": ("--bfile", input_dir / "reference", q_dense[0], 4),
    }
    for name, (reference_flag, reference, eqtl, threads) in scenarios.items():
        output = output_dir / name
        command(
            name,
            [
                reference_flag,
                reference,
                "--gwas-summary",
                input_dir / "gwas.ma",
                "--beqtl-summary",
                eqtl,
                "--smr",
                "--thread-num",
                threads,
                "--out",
                output,
            ],
        )
        smr_outputs[name] = output.with_suffix(".smr")
        artifacts.add(str(output.relative_to(output_dir)) + ".smr")

    output = output_dir / "smr_dense_bfile_p0"
    command(
        "smr_dense_bfile_p0",
        [
            "--bfile",
            input_dir / "reference",
            "--gwas-summary",
            input_dir / "gwas.ma",
            "--beqtl-summary",
            q_dense[0],
            "--smr",
            "--peqtl-smr",
            "0",
            "--out",
            output,
        ],
    )
    artifacts.add(str(output.relative_to(output_dir)) + ".smr")

    fam_lines = (input_dir / "reference.fam").read_text(encoding="utf-8").splitlines()
    keep_list = input_dir / "keep.list"
    keep_individuals = ["\t".join(line.split()[:2]) for line in fam_lines[: max(16, len(fam_lines) // 2)]]
    keep_list.write_text("\n".join(keep_individuals) + "\n", encoding="utf-8")
    output = output_dir / "smr_dense_bfile_keep"
    command(
        "smr_dense_bfile_keep",
        [
            "--bfile",
            input_dir / "reference",
            "--keep",
            keep_list,
            "--gwas-summary",
            input_dir / "gwas.ma",
            "--beqtl-summary",
            q_dense[0],
            "--smr",
            "--out",
            output,
        ],
    )
    smr_outputs["smr_dense_bfile_keep"] = output.with_suffix(".smr")
    artifacts.add(str(output.relative_to(output_dir)) + ".smr")

    output = output_dir / "smr_only"
    command(
        "smr_only",
        [
            "--gwas-summary",
            input_dir / "gwas.ma",
            "--beqtl-summary",
            q_dense[0],
            "--smr",
            "--heidi-off",
            "--out",
            output,
        ],
    )
    smr_outputs["smr_only"] = output.with_suffix(".smr")
    artifacts.add(str(output.relative_to(output_dir)) + ".smr")

    unsorted_prefix = output_dir / "q_dense_unsorted"
    make_unsorted_dense(q_dense[0], unsorted_prefix)
    output = output_dir / "smr_only_unsorted"
    command(
        "smr_only_unsorted",
        [
            "--gwas-summary",
            input_dir / "gwas.ma",
            "--beqtl-summary",
            unsorted_prefix,
            "--smr",
            "--heidi-off",
            "--out",
            output,
        ],
    )
    smr_outputs["smr_only_unsorted"] = output.with_suffix(".smr")
    artifacts.add(str(output.relative_to(output_dir)) + ".smr")

    return {
        "artifacts": artifacts,
        "q_sparse": q_sparse,
        "q_dense": q_dense,
        "esd_sparse": esd_sparse,
        "combined_query": combined_query.with_suffix(".txt"),
        "bld": bld_prefixes,
        "smr": smr_outputs,
        "smr_p0": output_dir / "smr_dense_bfile_p0.smr",
    }


def validate_suite(input_dir, suite):
    _, qfile_rows = read_table(input_dir / "eqtl.qfile")
    sparse, sparse_rows = validate_besd(*suite["q_sparse"], qfile_rows, expect_type=SPARSE_FILE_TYPE_3)
    dense, dense_rows = validate_besd(*suite["q_dense"], qfile_rows, expect_type=DENSE_FILE_TYPE_3)
    _, esd_rows = validate_besd(*suite["esd_sparse"], qfile_rows, expect_type=SPARSE_FILE_TYPE_3)
    compare_queries(sparse_rows, esd_rows, "qfile versus ESD")
    _, combined_rows = read_table(suite["combined_query"])
    compare_queries(sparse_rows, combined_rows, "qfile versus combined BESD")
    common = {(row["Probe"], row["SNP"]) for row in sparse_rows}
    dense_subset = [row for row in dense_rows if (row["Probe"], row["SNP"]) in common]
    compare_queries(sparse_rows, dense_subset, "sparse versus dense")
    if len(dense["cells"]) <= len(sparse["cells"]):
        raise AssertionError("Dense fixture should contain more cells than sparse fixture")

    manifest = json.loads((input_dir / "manifest.json").read_text(encoding="utf-8"))
    validate_bld(suite["bld"]["bld_r"], manifest, squared=False)
    validate_bld(suite["bld"]["bld_r2"], manifest, squared=True)
    validate_bld_query(suite["bld"]["bld_r"].parent / "bld_r_pairs.tsv", suite["bld"]["bld_r"], manifest)
    validate_bld_query(
        suite["bld"]["bld_r2"].parent / "bld_r2_pairs.tsv", suite["bld"]["bld_r2"], manifest, squared=True
    )

    _, p0_rows = read_table(suite["smr_p0"])
    if p0_rows:
        raise AssertionError("--peqtl-smr 0 should not return positive-p associations")
    p0_log = (suite["smr_p0"].parent / "logs" / "smr_dense_bfile_p0.log").read_text(encoding="utf-8")
    if "for 0 probes" not in p0_log:
        raise AssertionError("--peqtl-smr 0 significant-probe count differs")

    rows = {name: validate_smr(path) for name, path in suite["smr"].items()}
    if (suite["smr"]["smr_dense_bfile"].read_bytes() != suite["smr"]["smr_dense_bfile_t4"].read_bytes()):
        raise AssertionError("SMR output differs between one and four threads")
    if len(rows["smr_dense_bfile"]) != len(rows["smr_only"]):
        raise AssertionError("HEIDI and SMR-only result rows differ")
    count_log = (suite["smr"]["smr_dense_bfile"].parent / "logs" / "smr_dense_bfile.log").read_text(encoding="utf-8")
    expected_count = f"for {len(rows['smr_dense_bfile'])} probes"
    if expected_count not in count_log:
        raise AssertionError(f"Significant-probe count is incorrect; expected '{expected_count}'")
    for name in ("smr_sparse_bfile", "smr_sparse_bld_r", "smr_dense_bld_r2"):
        reference = {(row["ProbeID"], row["SNP"]): row for row in rows["smr_dense_bfile"]}
        current = {(row["ProbeID"], row["SNP"]): row for row in rows[name]}
        if reference.keys() != current.keys():
            raise AssertionError(f"{name}: result SNP/probe keys differ")
        for key in reference:
            for field in ("b_SMR", "se_SMR", "p_SMR", "p_HEIDI"):
                if reference[key][field] != "NA" and current[key][field] != "NA":
                    assert_close(current[key][field], reference[key][field], f"{name} {key} {field}")
            if reference[key]["nsnp_HEIDI"] != current[key]["nsnp_HEIDI"]:
                raise AssertionError(f"{name} {key}: nsnp_HEIDI differs")

    reference = {(row["ProbeID"], row["SNP"]): row for row in rows["smr_only"]}
    current = {(row["ProbeID"], row["SNP"]): row for row in rows["smr_only_unsorted"]}
    if reference.keys() != current.keys():
        raise AssertionError("Unsorted dense input changed result SNP/probe keys")
    for key in reference:
        for field in ("b_SMR", "se_SMR", "p_SMR"):
            assert_close(current[key][field], reference[key][field], f"unsorted dense {key} {field}")


def validate_truncated_dense(binary, dense_prefix, work_dir):
    negative_dir = work_dir / "negative"
    negative_dir.mkdir(parents=True, exist_ok=True)
    truncated_prefix = negative_dir / "truncated_dense"
    dense_prefix = Path(dense_prefix)
    for suffix in (".esi", ".epi"):
        truncated_prefix.with_suffix(suffix).write_bytes(dense_prefix.with_suffix(suffix).read_bytes())
    data = dense_prefix.with_suffix(".besd").read_bytes()
    truncated_prefix.with_suffix(".besd").write_bytes(data[:-1])
    result = run_command(
        [binary, "--beqtl-summary", truncated_prefix, "--query", "1", "--out", negative_dir / "truncated_query"],
        negative_dir / "truncated.log",
        timeout=10,
        expected_returncode=1,
    )
    if "failed to read complete dense BESD data" not in result.stdout + result.stderr:
        raise AssertionError("Truncated dense BESD did not produce the expected diagnostic")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--smr", required=True, type=Path)
    parser.add_argument("--reference", type=Path, default=os.environ.get("SMR_REFERENCE_BINARY") or None)
    parser.add_argument("--work-dir", required=True, type=Path)
    parser.add_argument("--seed", type=int, default=20261222)
    parser.add_argument("--individuals", type=int, default=64)
    args = parser.parse_args()

    input_dir = args.work_dir / "input"
    input_dir.mkdir(parents=True, exist_ok=True)
    run_command(
        [sys.executable, GENERATOR, "--output-dir", input_dir, "--seed", args.seed, "--individuals", args.individuals],
        args.work_dir / "generator.log",
    )
    suite = run_suite(args.smr.resolve(), input_dir, args.work_dir / "candidate")
    validate_suite(input_dir, suite)

    if args.reference:
        reference_suite = run_suite(args.reference.resolve(), input_dir, args.work_dir / "reference")
        if suite["artifacts"] != reference_suite["artifacts"]:
            raise AssertionError("Candidate and reference artifact sets differ")
        for name in sorted(suite["artifacts"]):
            candidate_path = args.work_dir / "candidate" / name
            reference_path = args.work_dir / "reference" / name
            if candidate_path.read_bytes() != reference_path.read_bytes():
                raise AssertionError(f"Candidate differs from pinned reference: {name}")

    validate_truncated_dense(args.smr.resolve(), suite["q_dense"][0], args.work_dir)
    print(f"SMR synthetic regression passed ({len(suite['artifacts'])} artifacts checked)")


if __name__ == "__main__":
    main()
