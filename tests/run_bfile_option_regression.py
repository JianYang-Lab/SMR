#!/usr/bin/env python3
"""Validate chromosome, SNP-window and list filters when creating BLD files."""

import argparse
import json
import shutil
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent.parent
if str(REPO_ROOT / "tests") not in sys.path:
    sys.path.insert(0, str(REPO_ROOT / "tests"))

from run_filter_regression import BldQueryModel
from run_regression import GENERATOR, run_command


def bim_records(path):
    rows = []
    for line in path.read_text(encoding="utf-8").splitlines():
        fields = line.split()
        if len(fields) != 6:
            raise AssertionError(f"Malformed BIM row: {line}")
        rows.append(
            {
                "chr": int(fields[0]),
                "id": fields[1],
                "gd": int(fields[2]),
                "bp": int(fields[3]),
                "a1": fields[4],
                "a2": fields[5],
                "freq": -9.0,
            }
        )
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--smr", required=True, type=Path)
    parser.add_argument("--work-dir", required=True, type=Path)
    args = parser.parse_args()
    binary = args.smr.resolve()
    work_dir = args.work_dir.resolve()
    if work_dir.exists():
        shutil.rmtree(work_dir)
    work_dir.mkdir(parents=True)
    generated = work_dir / "input"
    run_command(
        [sys.executable, GENERATOR, "--output-dir", generated, "--seed", "20261222"],
        work_dir / "generator.log",
        timeout=90,
    )
    records = bim_records(generated / "reference.bim")
    manifest = json.loads((generated / "manifest.json").read_text(encoding="utf-8"))
    if records[0]["id"] != manifest["snp"][0]["id"]:
        raise AssertionError("BIM and manifest SNP order differs")
    bfile = generated / "reference"
    extract = work_dir / "extract.txt"
    extract.write_text("rs1005\nrs1006\nrs1007\nrs1008\nrs1009\nUNKNOWN\n", encoding="utf-8")
    exclude = work_dir / "exclude.txt"
    exclude.write_text("rs1007\nUNKNOWN\n", encoding="utf-8")

    cases = [
        ("chr1", ["--chr", "1"], {row["id"] for row in records if row["chr"] == 1}),
        (
            "snp_window",
            ["--snp", "rs1008", "--ld-wind", "10"],
            {
                row["id"]
                for row in records
                if row["chr"] == 1
                and abs(row["bp"] - next(item["bp"] for item in records if item["id"] == "rs1008")) <= 10000
            },
        ),
        (
            "extract_exclude",
            ["--extract-snp", str(extract), "--exclude-snp", str(exclude)],
            {row["id"] for row in records if row["id"] in {"rs1005", "rs1006", "rs1007", "rs1008", "rs1009"}}
            - {"rs1007"},
        ),
    ]
    for name, extra, expected_ids in cases:
        out_prefix = work_dir / name
        run_command(
            [
                binary,
                "--bfile",
                bfile,
                "--make-bld",
                "--r",
                "--ld-wind",
                "100",
                *extra,
                "--out",
                out_prefix,
            ],
            work_dir / f"{name}.log",
        )
        model = BldQueryModel(out_prefix)
        actual_ids = {row["id"] for row in model.esi}
        if actual_ids != expected_ids:
            raise AssertionError(f"{name}: BLD SNP set {sorted(actual_ids)} != expected {sorted(expected_ids)}")
        query_cwd = work_dir / f"{name}_query"
        query_cwd.mkdir()
        run_command(
            [binary, "--bld", out_prefix, "--query", "--out", query_cwd / "result"],
            work_dir / f"{name}_query.log",
        )
        model.check(query_cwd, expected_ids, name)

    print("BLD creation option regression passed: chr, SNP window and extract/exclude filters.")


if __name__ == "__main__":
    main()
