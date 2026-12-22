#!/usr/bin/env python3
"""Regression for dense BESD mmap input through multi-SNP SMR."""

import argparse
from pathlib import Path
import sys

from run_regression import run_command


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--smr", required=True, type=Path)
    parser.add_argument("--work-dir", required=True, type=Path)
    args = parser.parse_args()

    input_dir = args.work_dir / "input"
    output_dir = args.work_dir / "output"
    input_dir.mkdir(parents=True, exist_ok=True)
    output_dir.mkdir(parents=True, exist_ok=True)
    generator = Path(__file__).with_name("generate_synthetic.py")
    run_command(
        [sys.executable, generator, "--output-dir", input_dir, "--seed", "20261222"],
        args.work_dir / "generator.log",
    )

    binary = args.smr.resolve()
    eqtl_prefix = output_dir / "eqtl_dense"
    run_command(
        [binary, "--qfile", input_dir / "eqtl.qfile", "--make-besd-dense", "--out", eqtl_prefix],
        output_dir / "make-dense.log",
    )
    common = [
        "--bfile",
        input_dir / "reference",
        "--gwas-summary",
        input_dir / "gwas.ma",
        "--smr-multi",
    ]
    standard_prefix = output_dir / "standard"
    run_command(
        [binary, *common, "--beqtl-summary", eqtl_prefix, "--out", standard_prefix],
        output_dir / "standard.log",
    )

    qtl_list = output_dir / "beqtl.list"
    qtl_list.write_text(f"synthetic {eqtl_prefix} FALSE\n", encoding="utf-8")
    mmap_prefix = output_dir / "mmap"
    run_command(
        [
            binary,
            *common,
            "--beqtl-list",
            qtl_list,
            "--beqtl-list-index",
            "1",
            "--out",
            mmap_prefix,
        ],
        output_dir / "mmap.log",
    )

    mmap_prefix = Path(f"{mmap_prefix}_synthetic_chr1")
    for suffix in (".msmr", ".snps4msmr.list"):
        expected = standard_prefix.with_suffix(suffix).read_bytes()
        actual = mmap_prefix.with_suffix(suffix).read_bytes()
        if actual != expected:
            raise AssertionError(f"Dense mmap result differs from ordinary reader: {suffix}")
    print("Dense BESD mmap regression passed")


if __name__ == "__main__":
    main()
