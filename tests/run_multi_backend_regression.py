#!/usr/bin/env python3
"""Compare multi-SNP SMR on PLINK bfile and BLD LD backends."""

import argparse
import json
import shutil
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent.parent
if str(REPO_ROOT / "tests") not in sys.path:
    sys.path.insert(0, str(REPO_ROOT / "tests"))

from run_regression import GENERATOR, assert_close, read_table, run_command


def read_rows(path):
    if not path.is_file():
        raise AssertionError(f"Missing multi-SMR output {path}")
    return read_table(path)[1]


def compare_rows(bfile_rows, bld_rows, label):
    bfile_map = {(row["probeID"], row["topSNP"]): row for row in bfile_rows}
    bld_map = {(row["probeID"], row["topSNP"]): row for row in bld_rows}
    if set(bfile_map) != set(bld_map):
        raise AssertionError(f"{label}: backend probe/topSNP sets differ: {set(bfile_map) ^ set(bld_map)}")
    for key, bfile_row in bfile_map.items():
        bld_row = bld_map[key]
        for column in ("b_GWAS", "se_GWAS", "b_eQTL", "se_eQTL", "b_SMR", "se_SMR", "p_SMR", "p_SMR_multi"):
            assert_close(bld_row[column], bfile_row[column], f"{label} {key} {column}", rel_tol=3e-4, abs_tol=1e-7)
        if (bfile_row["p_HEIDI"] == "NA") != (bld_row["p_HEIDI"] == "NA"):
            raise AssertionError(f"{label} {key}: HEIDI availability differs")


def compare_snp_lists(bfile_list, bld_list, label):
    bfile_text = bfile_list.read_text(encoding="utf-8") if bfile_list.is_file() else ""
    bld_text = bld_list.read_text(encoding="utf-8") if bld_list.is_file() else ""
    if bfile_text != bld_text:
        raise AssertionError(f"{label}: selected SNP lists differ between LD backends")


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
    besd = work_dir / "eqtl"
    run_command(
        [binary, "--qfile", generated / "eqtl.qfile", "--make-besd-dense", "--out", besd],
        work_dir / "make_besd.log",
    )
    bld = work_dir / "reference"
    run_command(
        [
            binary,
            "--bfile",
            generated / "reference",
            "--make-bld",
            "--r",
            "--ld-wind",
            "1000",
            "--out",
            bld,
        ],
        work_dir / "make_bld.log",
    )
    common = {
        "bfile": generated / "reference",
        "bld": bld,
        "--gwas-summary": generated / "gwas.ma",
        "--beqtl-summary": besd,
        "--smr-multi": None,
        "--thread-num": "1",
    }

    def arguments(ld_backend):
        values = []
        for key, value in common.items():
            if key in ("bfile", "bld"):
                continue
            values.extend([key, value] if value is not None else [key])
        values.extend(["--" + ld_backend, common[ld_backend]])
        return values

    output_root = work_dir / "outputs"
    output_root.mkdir()

    def pair(name, extra, allow_empty=False):
        bfile_out = output_root / f"{name}_bfile"
        bld_out = output_root / f"{name}_bld"
        run_command(
            [binary, *arguments("bfile"), "--out", bfile_out, *extra],
            output_root / f"{name}_bfile.log",
        )
        run_command(
            [binary, *arguments("bld"), "--out", bld_out, *extra],
            output_root / f"{name}_bld.log",
        )
        bfile_rows = read_rows(bfile_out.with_suffix(".msmr"))
        bld_rows = read_rows(bld_out.with_suffix(".msmr"))
        if not allow_empty and (not bfile_rows or not bld_rows):
            raise AssertionError(f"{name}: expected non-empty multi-SMR results on both backends")
        compare_rows(bfile_rows, bld_rows, name)
        compare_snp_lists(bfile_out.with_suffix(".snps4msmr.list"), bld_out.with_suffix(".snps4msmr.list"), name)
        return bfile_rows, bld_rows

    pair("default", [])
    pair("heidi_off", ["--heidi-off"])

    manifest = json.loads((generated / "manifest.json").read_text(encoding="utf-8"))
    set_file = work_dir / "set.list"
    snp_ids = [snp["id"] for snp in manifest["snp"][:12]]
    probe_id = manifest["probe"][0]["probe_id"]
    set_file.write_text(f"{probe_id} {' '.join(snp_ids)} END\n", encoding="utf-8")
    pair("set_list", ["--set-list", str(set_file), "--ld-multi-snp", "1"], allow_empty=True)
    pair("sample_overlap", ["--sample-overlap", "--pmecs", "0.1", "--mmecs", "5"])

    print("Multi-SMR bfile/BLD backend regression passed: default, HEIDI-off, set-list and sample-overlap.")


if __name__ == "__main__":
    main()
