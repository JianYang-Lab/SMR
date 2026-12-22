#!/usr/bin/env python3
"""Regression for SMR.cpp's active --plot, --smr --trans, and --meta entry points."""

import argparse
import json
import os
from pathlib import Path
import shutil
import sys

from run_regression import (
    DENSE_FILE_TYPE_3,
    GENERATOR,
    SPARSE_FILE_TYPE_3,
    assert_close,
    read_besd,
    read_epi,
    read_esi,
    read_table,
    run_command,
    validate_besd,
    validate_smr,
)


P_SMR_CUTOFF = 5.0e-8
P_HETERO_EQTL = 1.5654e-3
CIS_ITVL_KB = 2000
PROBE_WIND_KB = 200
META_CIS_ITVL_KB = 2000

TRANS_HEADER = [
    "probeID",
    "ProbeChr",
    "Gene",
    "Probe_bp",
    "trans_chr",
    "trans_leftBound",
    "trans_rightBound",
    "topSNP",
    "topSNP_chr",
    "topSNP_bp",
    "A1",
    "A2",
    "Freq",
    "b_GWAS",
    "se_GWAS",
    "p_GWAS",
    "b_eQTL",
    "se_eQTL",
    "p_eQTL",
    "b_SMR",
    "se_SMR",
    "p_SMR",
    "p_HEIDI",
    "nsnp_HEIDI",
]


def run_smr(binary, arguments, log_path, cwd):
    """Run SMR through run_command inside a dedicated working directory."""
    log_path = Path(log_path).resolve()
    previous = Path.cwd()
    try:
        os.chdir(cwd)
        return run_command([Path(binary).resolve(), *arguments], log_path)
    finally:
        os.chdir(previous)


def convert_and_validate_besd(binary, input_dir, out_prefix, dense, cwd):
    flag = "--make-besd-dense" if dense else "--make-besd"
    out_prefix = Path(out_prefix)
    run_smr(
        binary,
        ["--qfile", input_dir / "eqtl.qfile", flag, "--out", out_prefix],
        cwd / "logs" / f"{out_prefix.name}_make.log",
        cwd,
    )
    query_out = cwd / "queries" / out_prefix.name
    query_out.parent.mkdir(parents=True, exist_ok=True)
    run_smr(
        binary,
        ["--beqtl-summary", out_prefix, "--query", "1", "--out", query_out],
        cwd / "logs" / f"{out_prefix.name}_query.log",
        cwd,
    )
    _, qfile_rows = read_table(input_dir / "eqtl.qfile")
    validate_besd(
        out_prefix,
        query_out.with_suffix(".txt"),
        qfile_rows,
        expect_type=DENSE_FILE_TYPE_3 if dense else SPARSE_FILE_TYPE_3,
    )


def write_gene_annotation(path, manifest):
    lines = []
    annotations = []
    for probe in manifest["probe"]:
        start, end = probe["bp"] - 1000, probe["bp"] + 1000
        fields = (probe["chr"], start, end, probe["gene"], probe["orientation"])
        annotations.append(fields)
        lines.append("\t".join(str(value) for value in fields))
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return annotations


def parse_plot_file(path):
    lines = [line for line in Path(path).read_text(encoding="utf-8").splitlines() if line.strip()]
    sections = {}
    index = 0
    while index < len(lines):
        header = lines[index].split()
        index += 1
        tag = header[0]
        if tag in sections:
            raise AssertionError(f"{path}: duplicate section {tag}")
        if tag in ("$probe", "$SNP", "$GWAS", "$Gene"):
            count = int(header[1])
            rows = [line.split() for line in lines[index : index + count]]
            if len(rows) != count:
                raise AssertionError(f"{path}: truncated {tag} section")
            index += count
            sections[tag] = (header[1:], rows)
        elif tag == "$eQTL":
            block_count = int(header[1])
            blocks = {}
            for _ in range(block_count):
                if index >= len(lines):
                    raise AssertionError(f"{path}: truncated $eQTL block header")
                block_header = lines[index].split()
                index += 1
                probe_id, count_text = block_header
                count = int(count_text)
                rows = [line.split() for line in lines[index : index + count]]
                if len(rows) != count:
                    raise AssertionError(f"{path}: truncated $eQTL rows for {probe_id}")
                index += count
                if probe_id in blocks:
                    raise AssertionError(f"{path}: duplicate $eQTL block for {probe_id}")
                blocks[probe_id] = rows
            sections[tag] = (header[1:], blocks)
        else:
            raise AssertionError(f"{path}: unexpected section {tag}")
    if index != len(lines):
        raise AssertionError(f"{path}: unparsed trailing lines")
    return sections


def check_plot(binary, input_dir, manifest, besd_prefix, gene_anno, annotations, out_prefix, cwd, label):
    target = next(probe for probe in manifest["probe"] if probe["mode"] == "cis")
    target_id = target["probe_id"]
    target_bp = target["bp"]
    target_chr = target["chr"]
    plot_from = max(0, target_bp - PROBE_WIND_KB * 1000)
    plot_to = target_bp + PROBE_WIND_KB * 1000

    run_smr(
        binary,
        [
            "--bfile",
            input_dir / "reference",
            "--gwas-summary",
            input_dir / "gwas.ma",
            "--beqtl-summary",
            besd_prefix,
            "--plot",
            "--probe",
            target_id,
            "--probe-wind",
            str(PROBE_WIND_KB),
            "--gene-list",
            gene_anno,
            "--out",
            out_prefix,
        ],
        cwd / "logs" / f"{label}.log",
        cwd,
    )

    plot_path = Path(out_prefix).parent / "plot" / f"{Path(out_prefix).name}.{target_id}.txt"
    if not plot_path.is_file() or plot_path.stat().st_size == 0:
        raise AssertionError(f"{label}: expected plot output missing or empty: {plot_path}")
    sections = parse_plot_file(plot_path)
    if set(sections) != {"$probe", "$SNP", "$GWAS", "$eQTL", "$Gene"}:
        raise AssertionError(f"{label}: unexpected plot section set {sorted(sections)}")

    probe_header, probe_rows = sections["$probe"]
    if probe_header != [str(len(probe_rows)), target_id]:
        raise AssertionError(f"{label}: malformed $probe header {probe_header}")
    expected_probes = {
        probe["probe_id"]: probe
        for probe in manifest["probe"]
        if probe["mode"] == "cis"
        and abs(probe["bp"] - target_bp) <= PROBE_WIND_KB * 1000
        and probe["top_eqtl_p"] <= P_SMR_CUTOFF
    }
    if len(expected_probes) < 2:
        raise AssertionError(f"{label}: fixture should yield multiple plotted probes")
    probe_ids = [row[0] for row in probe_rows]
    if len(probe_ids) != len(set(probe_ids)) or set(probe_ids) != set(expected_probes):
        raise AssertionError(f"{label}: plotted probe IDs {probe_ids} != {sorted(expected_probes)}")
    anno_by_gene = {entry[3]: entry for entry in annotations}
    for row in probe_rows:
        if len(row) != 9:
            raise AssertionError(f"{label}: malformed $probe row {row}")
        probe = expected_probes[row[0]]
        anno = anno_by_gene[probe["gene"]]
        if (
            int(row[1]) != probe["chr"]
            or int(row[2]) != probe["bp"]
            or row[3] != probe["gene"]
            or int(row[4]) != anno[1]
            or int(row[5]) != anno[2]
            or row[6] != probe["orientation"]
        ):
            raise AssertionError(f"{label}: $probe metadata mismatch {row}")
        assert_close(row[7], probe["expected_smr_p"], f"{label} {row[0]} plot p_SMR", rel_tol=2e-5, abs_tol=1e-45)
        p_het = row[8]
        if probe["heterogeneity"]:
            if p_het == "NA" or float(p_het) >= P_HETERO_EQTL:
                raise AssertionError(f"{label}: heterogeneity probe {row[0]} p_HEIDI {p_het} not significant")
        elif p_het != "NA" and float(p_het) <= 0.05:
            raise AssertionError(f"{label}: homogeneous probe {row[0]} p_HEIDI {p_het} unexpectedly small")

    snp_header, snp_rows = sections["$SNP"]
    if len(snp_rows) != int(snp_header[0]) or not snp_rows:
        raise AssertionError(f"{label}: $SNP count mismatch")
    snp_ids = [row[0] for row in snp_rows]
    snp_positions = [int(row[2]) for row in snp_rows]
    if len(snp_ids) != len(set(snp_ids)) or snp_positions != sorted(snp_positions):
        raise AssertionError(f"{label}: $SNP IDs duplicated or positions unsorted")
    if any(len(row) != 5 or int(row[1]) != target_chr for row in snp_rows):
        raise AssertionError(f"{label}: malformed $SNP row")
    if target["expected_top_snp"] not in snp_ids:
        raise AssertionError(f"{label}: target top SNP missing from $SNP section")

    gwas_header, gwas_rows = sections["$GWAS"]
    if len(gwas_rows) != int(gwas_header[0]) or not gwas_rows:
        raise AssertionError(f"{label}: $GWAS count mismatch")
    _, gwas_source_rows = read_table(input_dir / "gwas.ma")
    gwas_source = {row["SNP"]: row for row in gwas_source_rows}
    for row in gwas_rows:
        if len(row) != 3 or row[0] not in snp_ids or row[0] not in gwas_source:
            raise AssertionError(f"{label}: unexpected $GWAS row {row}")
        assert_close(row[1], gwas_source[row[0]]["b"], f"{label} GWAS b {row[0]}", rel_tol=2e-5, abs_tol=1e-6)
        assert_close(row[2], gwas_source[row[0]]["se"], f"{label} GWAS se {row[0]}", rel_tol=2e-5, abs_tol=1e-7)

    eqtl_header, eqtl_blocks = sections["$eQTL"]
    if int(eqtl_header[0]) != len(eqtl_blocks) or set(eqtl_blocks) != set(expected_probes):
        raise AssertionError(f"{label}: $eQTL block probes differ from plotted probes")
    besd = read_besd(besd_prefix)
    epi = read_epi(Path(besd_prefix).with_suffix(".epi"))
    esi = read_esi(Path(besd_prefix).with_suffix(".esi"))
    cells = {
        (epi[p]["id"], esi[s]["id"]): (beta, se)
        for (p, s), (beta, se) in besd["cells"].items()
    }
    eqtl_cell_count = 0
    for probe_id, rows in eqtl_blocks.items():
        if not rows:
            raise AssertionError(f"{label}: empty $eQTL block for {probe_id}")
        for row in rows:
            if len(row) != 4 or (probe_id, row[0]) not in cells:
                raise AssertionError(f"{label}: unexpected $eQTL row {probe_id} {row}")
            beta, se = cells[(probe_id, row[0])]
            assert_close(row[1], beta, f"{label} eQTL b {probe_id}/{row[0]}", rel_tol=2e-5, abs_tol=1e-7)
            assert_close(row[2], se, f"{label} eQTL SE {probe_id}/{row[0]}", rel_tol=2e-5, abs_tol=1e-7)
            if row[3] != "NA" and not -1.0001 <= float(row[3]) <= 1.0001:
                raise AssertionError(f"{label}: invalid LD value {row[3]}")
            eqtl_cell_count += 1
    if eqtl_cell_count < 50:
        raise AssertionError(f"{label}: too few eQTL cells plotted ({eqtl_cell_count})")

    gene_header, gene_rows = sections["$Gene"]
    expected_genes = {
        entry for entry in annotations if entry[0] == target_chr and entry[1] >= plot_from and entry[2] <= plot_to
    }
    actual_genes = {tuple([int(r[0]), int(r[1]), int(r[2]), r[3], r[4]]) for r in gene_rows if len(r) == 5}
    if len(gene_rows) != int(gene_header[0]) or len(gene_rows) != len(actual_genes) or actual_genes != expected_genes:
        raise AssertionError(f"{label}: $Gene section does not match in-window gene annotations")
    if not expected_genes:
        raise AssertionError(f"{label}: $Gene section is empty")

    return plot_path


def check_trans(binary, input_dir, manifest, besd_prefix, out_prefix, cwd, label):
    run_smr(
        binary,
        [
            "--bfile",
            input_dir / "reference",
            "--gwas-summary",
            input_dir / "gwas.ma",
            "--beqtl-summary",
            besd_prefix,
            "--smr",
            "--trans",
            "--out",
            out_prefix,
        ],
        cwd / "logs" / f"{label}.log",
        cwd,
    )
    smr_path = Path(out_prefix).with_suffix(".smr")
    if not smr_path.is_file():
        raise AssertionError(f"{label}: missing trans output {smr_path}")
    names, _ = read_table(smr_path)
    if names != TRANS_HEADER:
        raise AssertionError(f"{label}: unexpected trans .smr header {names}")
    rows = validate_smr(smr_path)
    if len(rows) != 1:
        raise AssertionError(f"{label}: expected exactly 1 trans result row, got {len(rows)}")

    row = rows[0]
    trans_probes = [probe for probe in manifest["probe"] if probe["mode"] == "trans"]
    if len(trans_probes) != 1:
        raise AssertionError("Synthetic fixture must have exactly one designated trans probe")
    probe = trans_probes[0]
    top_snp = next(snp for snp in manifest["snp"] if snp["id"] == probe["expected_top_snp"])
    if (
        row["probeID"] != probe["probe_id"]
        or int(row["ProbeChr"]) != probe["chr"]
        or row["Gene"] != probe["gene"]
        or int(row["Probe_bp"]) != probe["bp"]
        or row["topSNP"] != top_snp["id"]
        or int(row["topSNP_chr"]) != top_snp["chr"]
        or int(row["topSNP_bp"]) != top_snp["bp"]
        or int(row["trans_chr"]) != top_snp["chr"]
        or row["A1"] != top_snp["A1"]
        or row["A2"] != top_snp["A2"]
    ):
        raise AssertionError(f"{label}: trans row metadata mismatch {row}")
    if top_snp["chr"] == probe["chr"]:
        raise AssertionError(f"{label}: expected cross-chromosome trans signal")
    left, right = int(row["trans_leftBound"]), int(row["trans_rightBound"])
    if not (left <= int(row["topSNP_bp"]) <= right):
        raise AssertionError(f"{label}: top SNP outside trans region [{left}, {right}]")
    assert_close(row["b_SMR"], probe["expected_smr_b"], f"{label} trans b_SMR", rel_tol=2e-5, abs_tol=1e-6)
    assert_close(row["se_SMR"], probe["expected_smr_se"], f"{label} trans se_SMR", rel_tol=2e-5, abs_tol=1e-7)
    if row["p_HEIDI"] != "NA" and not 0.0 < float(row["p_HEIDI"]) <= 1.0:
        raise AssertionError(f"{label}: invalid p_HEIDI {row['p_HEIDI']}")
    return smr_path


def check_meta(binary, cohorts, out_prefix, cwd):
    """Run p1 multi-cohort --meta on real BESDs and verify IVW estimates cell by cell."""
    cwd = Path(cwd)
    list_path = cwd / "meta_besds.list"
    list_path.write_text("".join(f"{Path(c['prefix']).resolve()}\n" for c in cohorts), encoding="utf-8")
    run_smr(
        binary,
        [
            "--meta",
            "--besd-flist",
            list_path,
            "--cis-wind",
            str(META_CIS_ITVL_KB),
            "--out",
            out_prefix,
        ],
        cwd / "logs" / "meta.log",
        cwd,
    )
    out_prefix = Path(out_prefix)
    for suffix in (".besd", ".esi", ".epi"):
        path = Path(str(out_prefix) + suffix)
        if not path.is_file() or path.stat().st_size == 0:
            raise AssertionError(f"meta output missing or empty: {path}")
    if not (cwd / "failed.snp.list").is_file():
        raise AssertionError("meta run did not write failed.snp.list in its working directory")

    query_out = cwd / "queries" / "meta_query"
    query_out.parent.mkdir(parents=True, exist_ok=True)
    run_smr(
        binary,
        ["--beqtl-summary", out_prefix, "--query", "1", "--out", query_out],
        cwd / "logs" / "meta_query.log",
        cwd,
    )
    meta_besd, _ = validate_besd(
        out_prefix, query_out.with_suffix(".txt"), [], expect_type=SPARSE_FILE_TYPE_3
    )

    epi_m = read_epi(out_prefix.with_suffix(".epi"))
    esi_m = read_esi(out_prefix.with_suffix(".esi"))
    expected_probe_ids = {p["id"] for c in cohorts for p in c["epi"]}
    expected_snp_ids = {s["id"] for c in cohorts for s in c["esi"]}
    if (
        len(epi_m) != len(expected_probe_ids)
        or {row["id"] for row in epi_m} != expected_probe_ids
        or len(esi_m) != len(expected_snp_ids)
        or {row["id"] for row in esi_m} != expected_snp_ids
    ):
        raise AssertionError("meta EPI/ESI probe or SNP membership differs from input cohorts")
    if [(r["chr"], r["bp"]) for r in epi_m] != sorted((r["chr"], r["bp"]) for r in epi_m):
        raise AssertionError("meta EPI is not sorted by (chr, bp)")
    if [(r["chr"], r["bp"]) for r in esi_m] != sorted((r["chr"], r["bp"]) for r in esi_m):
        raise AssertionError("meta ESI is not sorted by (chr, bp)")

    meta_alleles = {s["id"]: (s["a1"], s["a2"]) for s in esi_m}
    cohort_cells = []
    for cohort in cohorts:
        alleles_c = {s["id"]: (s["a1"], s["a2"]) for s in cohort["esi"]}
        by_name = {
            (cohort["epi"][p]["id"], cohort["esi"][s]["id"]): (beta, se)
            for (p, s), (beta, se) in cohort["besd"]["cells"].items()
        }
        signs = {}
        for snp_id, (a1, a2) in meta_alleles.items():
            ca1, ca2 = alleles_c[snp_id]
            if (a1, a2) == (ca1, ca2):
                signs[snp_id] = 1.0
            elif (a1, a2) == (ca2, ca1):
                signs[snp_id] = -1.0
            else:
                raise AssertionError(f"incompatible alleles for {snp_id}: {(a1, a2)} vs {(ca1, ca2)}")
        cohort_cells.append((by_name, signs))

    expected_keys = set()
    verified = 0
    for mi, mp in enumerate(epi_m):
        for mj, ms in enumerate(esi_m):
            key = (mi, mj)
            is_cis = ms["chr"] == mp["chr"] and abs(ms["bp"] - mp["bp"]) <= META_CIS_ITVL_KB * 1000
            observations = []
            if is_cis:
                pair = (mp["id"], ms["id"])
                for by_name, signs in cohort_cells:
                    if pair in by_name:
                        beta, se = by_name[pair]
                        observations.append((beta * signs[ms["id"]], se))
            if not observations:
                if key in meta_besd["cells"]:
                    raise AssertionError(f"unexpected meta cell at probe {mp['id']} SNP {ms['id']}")
                continue
            expected_keys.add(key)
            if len(observations) == 1:
                exp_beta, exp_se = observations[0]
            else:
                weights = [1.0 / (se * se) for _, se in observations]
                weight_sum = sum(weights)
                exp_beta = sum(w * obs[0] for w, obs in zip(weights, observations)) / weight_sum
                exp_se = 1.0 / (weight_sum**0.5)
            actual_beta, actual_se = meta_besd["cells"][key]
            label = f"meta {mp['id']}/{ms['id']}"
            assert_close(actual_beta, exp_beta, f"{label} beta", rel_tol=2e-5, abs_tol=2e-7)
            assert_close(actual_se, exp_se, f"{label} SE", rel_tol=2e-5, abs_tol=2e-7)
            verified += 1

    if set(meta_besd["cells"]) != expected_keys:
        raise AssertionError(
            f"meta cell keys mismatch: got {len(meta_besd['cells'])}, expected {len(expected_keys)}"
        )
    if verified < 50:
        raise AssertionError(f"too few meta cells verified ({verified})")


def check_plot_validation(binary, input_dir, manifest, besd_prefix, gene_anno, run_dir):
    target = next(probe for probe in manifest["probe"] if probe["mode"] == "cis")
    base = [
        "--bfile", input_dir / "reference",
        "--gwas-summary", input_dir / "gwas.ma",
        "--beqtl-summary", besd_prefix,
        "--plot",
        "--probe", target["probe_id"],
        "--probe-wind", str(PROBE_WIND_KB),
        "--gene-list", gene_anno,
        "--out", run_dir / "plot_validation" / "result",
    ]

    def remove_option(arguments, flag):
        index = arguments.index(flag)
        return arguments[:index] + arguments[index + 2 :]

    bad_gene = run_dir / "bad_gene_columns.txt"
    bad_gene.write_text("only-one-field\n", encoding="utf-8")
    inconsistent_gene = run_dir / "inconsistent_gene_columns.txt"
    inconsistent_gene.write_text("1 100 200 GENE1 +\n1 300 400 GENE2\n", encoding="utf-8")
    blocked_plot = run_dir / "blocked" / "plot"
    blocked_plot.parent.mkdir(parents=True)
    blocked_plot.write_text("not a directory\n", encoding="utf-8")
    cases = [
        ("missing_probe", remove_option(base, "--probe"), "please input probe to plot"),
        ("missing_probe_wind", remove_option(base, "--probe-wind"), "please input probe window"),
        ("missing_gene_list", remove_option(base, "--gene-list"), "please input gene annotation"),
        ("missing_bfile", remove_option(base, "--bfile"), "please input Plink file"),
        ("missing_gwas", remove_option(base, "--gwas-summary"), "please input GWAS summary"),
        ("missing_besd", remove_option(base, "--beqtl-summary"), "please input eQTL summary"),
        ("ld_min_above_top", [*base, "--ld-lower-limit", "0.9", "--ld-upper-limit", "0.1"], "is larger than"),
        (
            "bad_gene_columns",
            [*remove_option(base, "--gene-list"), "--gene-list", bad_gene],
            "column number is not correct",
        ),
        (
            "inconsistent_gene_columns",
            [*remove_option(base, "--gene-list"), "--gene-list", inconsistent_gene],
            "column number is not correct",
        ),
        (
            "missing_gene_file",
            [*remove_option(base, "--gene-list"), "--gene-list", run_dir / "absent_gene.txt"],
            "can not open the file",
        ),
        (
            "blocked_plot_directory",
            [*remove_option(base, "--out"), "--out", run_dir / "blocked" / "result"],
            "Open error",
        ),
    ]
    for name, arguments, diagnostic in cases:
        log_path = run_dir / "logs" / f"plot_validation_{name}.log"
        run_command([binary, *arguments], log_path, expected_returncode=1)
        if diagnostic not in log_path.read_text(encoding="utf-8"):
            raise AssertionError(f"plot validation {name}: missing diagnostic {diagnostic!r}")


def run_suite(binary, input_dirs, manifests, run_dir):
    run_dir = Path(run_dir).resolve()
    if run_dir.exists():
        shutil.rmtree(run_dir)
    run_dir.mkdir(parents=True, exist_ok=True)

    manifest = manifests[0]
    c1_sparse = run_dir / "c1_sparse"
    c1_dense = run_dir / "c1_dense"
    c2_sparse = run_dir / "c2_sparse"
    convert_and_validate_besd(binary, input_dirs[0], c1_sparse, False, run_dir)
    convert_and_validate_besd(binary, input_dirs[0], c1_dense, True, run_dir)
    convert_and_validate_besd(binary, input_dirs[1], c2_sparse, False, run_dir)

    gene_anno = run_dir / "gene_anno.txt"
    annotations = write_gene_annotation(gene_anno, manifest)
    plot_sparse = check_plot(
        binary, input_dirs[0], manifest, c1_sparse, gene_anno, annotations, run_dir / "plot_sparse", run_dir, "plot_sparse"
    )
    plot_dense = check_plot(
        binary, input_dirs[0], manifest, c1_dense, gene_anno, annotations, run_dir / "plot_dense", run_dir, "plot_dense"
    )
    if plot_sparse.read_bytes() != plot_dense.read_bytes():
        raise AssertionError("plot_newheidi output differs between sparse and dense BESD inputs")

    check_plot_validation(binary, input_dirs[0], manifest, c1_dense, gene_anno, run_dir)

    trans_sparse = check_trans(
        binary, input_dirs[0], manifest, c1_sparse, run_dir / "trans_sparse", run_dir, "trans_sparse"
    )
    trans_dense = check_trans(
        binary, input_dirs[0], manifest, c1_dense, run_dir / "trans_dense", run_dir, "trans_dense"
    )
    if trans_sparse.read_bytes() != trans_dense.read_bytes():
        raise AssertionError("smr_trans_region output differs between sparse and dense BESD inputs")

    cohorts = []
    for prefix in (c1_sparse, c2_sparse):
        cohorts.append(
            {
                "prefix": prefix,
                "besd": read_besd(prefix),
                "epi": read_epi(prefix.with_suffix(".epi")),
                "esi": read_esi(prefix.with_suffix(".esi")),
            }
        )
    meta_prefix = run_dir / "meta"
    check_meta(binary, cohorts, meta_prefix, run_dir)

    return {
        str(path.relative_to(run_dir))
        for path in (
            plot_sparse,
            plot_dense,
            trans_sparse,
            trans_dense,
            Path(str(meta_prefix) + ".besd"),
            Path(str(meta_prefix) + ".esi"),
            Path(str(meta_prefix) + ".epi"),
        )
    }


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--smr", required=True, type=Path)
    parser.add_argument("--reference", type=Path, default=os.environ.get("SMR_REFERENCE_BINARY") or None)
    parser.add_argument("--work-dir", required=True, type=Path)
    parser.add_argument("--seed", type=int, default=20261222)
    parser.add_argument("--individuals", type=int, default=64)
    args = parser.parse_args()

    work_dir = args.work_dir.resolve()
    input_dirs = [work_dir / "input" / "cohort1", work_dir / "input" / "cohort2"]
    for index, input_dir in enumerate(input_dirs):
        input_dir.mkdir(parents=True, exist_ok=True)
        run_command(
            [
                sys.executable,
                GENERATOR,
                "--output-dir",
                input_dir,
                "--seed",
                str(args.seed + index),
                "--individuals",
                str(args.individuals),
                "--include-trans",
            ],
            work_dir / f"generator_cohort{index + 1}.log",
        )

    manifests = [json.loads((input_dir / "manifest.json").read_text(encoding="utf-8")) for input_dir in input_dirs]
    layout0 = [(p["probe_id"], p["chr"], p["bp"]) for p in manifests[0]["probe"]]
    layout1 = [(p["probe_id"], p["chr"], p["bp"]) for p in manifests[1]["probe"]]
    if layout0 != layout1:
        raise AssertionError("meta cohorts must share probe IDs and positions")
    snp_layout0 = [(s["id"], s["chr"], s["bp"], s["A1"], s["A2"]) for s in manifests[0]["snp"]]
    snp_layout1 = [(s["id"], s["chr"], s["bp"], s["A1"], s["A2"]) for s in manifests[1]["snp"]]
    if snp_layout0 != snp_layout1:
        raise AssertionError("meta cohorts must share SNP IDs, positions, and alleles")

    binary = args.smr.resolve()
    candidate_dir = work_dir / "candidate"
    artifacts = run_suite(binary, input_dirs, manifests, candidate_dir)

    if args.reference:
        reference_dir = work_dir / "reference"
        reference_artifacts = run_suite(args.reference.resolve(), input_dirs, manifests, reference_dir)
        if artifacts != reference_artifacts:
            raise AssertionError("Candidate and reference artifact sets differ")
        for name in sorted(artifacts):
            if (candidate_dir / name).read_bytes() != (reference_dir / name).read_bytes():
                raise AssertionError(f"Candidate differs from reference binary: {name}")

    print(
        f"SMR analysis workflow regression passed "
        f"(plot_newheidi, smr_trans_region, p1 meta; {len(artifacts)} byte-checked artifacts)"
    )


if __name__ == "__main__":
    main()
