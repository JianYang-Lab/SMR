#!/usr/bin/env python3
"""Qfile conversion, writer failure, and output-failure regression tests.

Covers:
  * --qfile / --make-besd[-dense] positive artifacts and error paths in
    src/data/besd/import.cpp (make_besd_byQfile and the text/fmat BESD writers),
    including column counts, blank data lines, NA fields, duplicate probes/SNPs,
    missing files, format-flag conflicts, and unwritable .epi/.esi/.besd/.summary
    or missing parent paths.
  * Output opening/writing failures in src/SMR_data.cpp and src/SMR_plot.cpp:
    frequency-check logs, --update-freq, --smr/--bld/--trans/--e2e outputs,
    plot and descriptive-summary outputs, plus --query/--recode output failures.
    Target paths are blocked with directories, missing parents, or symlinks to
    /dev/full (never chmod 000).
  * Positive qfile-derived sparse, dense, low-sparsity dense-fallback, warnings,
    query, BLD query, update-freq, recode, plot, SMR, trans, e2e, and null-probe
    artifacts are verified by independent BESD/ESI/EPI/text decoders.

With --reference (or SMR_REFERENCE_BINARY), all compatible positive artifacts
are compared byte-for-byte against the reference binary.
"""

import argparse
import math
import os
import re
import shutil
import struct
import subprocess
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent.parent
DENSE_FILE_TYPE_3 = 5
SPARSE_FILE_TYPE_3 = 3
RESERVED_UNITS = 16
QFILE_HEADER = "SNP\tChr\tBP\tA1\tA2\tFreq\tProbe\tProbe_Chr\tProbe_bp\tGene\tOrientation\tb\tSE\tp"
GWAS_HEADER = "SNP\tA1\tA2\tfreq\tb\tse\tp\tN"

BASE_SNPS = [
    {"chr": "1", "id": "rs1", "bp": "1000", "a1": "A", "a2": "G", "freq": 0.75},
    {"chr": "1", "id": "rs2", "bp": "2000", "a1": "C", "a2": "T", "freq": 0.75},
]
BASE_PROBES = [
    {"chr": "1", "id": "P1", "bp": "1500", "gene": "GENE1", "orien": "+"},
    {"chr": "1", "id": "P2", "bp": "1600", "gene": "GENE2", "orien": "-"},
]
# Stored cells after qfile allele checking (P2/rs1 row is written switched G/A).
BASE_CELLS = {
    ("P1", "rs1"): (0.40, 0.05),
    ("P1", "rs2"): (-0.60, 0.06),
    ("P2", "rs1"): (0.40, 0.05),
    ("P2", "rs2"): (0.70, 0.07),
}
BASE_GWAS = [
    {"id": "rs1", "a1": "A", "a2": "G", "freq": "0.75", "b": 0.50, "se": 0.05},
    {"id": "rs2", "a1": "C", "a2": "T", "freq": "0.75", "b": -0.60, "se": 0.06},
]
BASE_QFILE_ROWS = [
    "rs1\t1\t1000\tA\tG\t0.75\tP1\t1\t1500\tGENE1\t+\t0.40\t0.05\t1e-12",
    "rs2\t1\t2000\tC\tT\t0.75\tP1\t1\t1500\tGENE1\t+\t-0.60\t0.06\t1e-12",
    "rs1\t1\t1000\tG\tA\t0.75\tP2\t1\t1600\tGENE2\t-\t-0.40\t0.05\t1e-12",
    "rs2\t1\t2000\tC\tT\t0.75\tP2\t1\t1600\tGENE2\t-\t0.70\t0.07\t1e-12",
]
BASE_GENES = [("1", "1400", "1600", "GENE1", "+"), ("1", "1500", "1700", "GENE2", "-")]
LOWSPARSE_QFILE_ROWS = [
    "rs1\t1\t1000\tA\tG\t0.75\tP1\t1\t1500\tGENE1\t+\t0.20\t0.05\t0.01",
    "rs2\t1\t2000\tC\tT\t0.75\tP2\t1\t2500\tGENE2\t-\t-0.30\t0.06\t0.02",
    "rs3\t1\t3000\tG\tA\t0.75\tP3\t1\t3500\tGENE3\t+\t0.40\t0.07\t0.03",
]
LOWSPARSE_CELLS = {("P1", "rs1"): (0.20, 0.05), ("P2", "rs2"): (-0.30, 0.06), ("P3", "rs3"): (0.40, 0.07)}
TRANS_QFILE_ROWS = [
    "rsT\t2\t5000\tA\tG\t0.75\tPT\t1\t1500\tGENET\t+\t0.50\t0.05\t1e-12",
    "rsT\t2\t5000\tG\tA\t0.75\tPT2\t1\t1600\tGENET2\t-\t-0.50\t0.05\t1e-12",
]
TRANS_CELLS = {("PT", "rsT"): (0.50, 0.05), ("PT2", "rsT"): (0.50, 0.05)}


def f32(value):
    return struct.unpack("=f", struct.pack("=f", float(value)))[0]


def write_text(path, lines=None, raw=None):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    data = raw if raw is not None else ("\n".join(lines) + "\n").encode("utf-8")
    path.write_bytes(data)
    return path


def pack_codes(codes):
    out = bytearray((len(codes) + 3) // 4)
    for index, code in enumerate(codes):
        out[index // 4] |= code << (2 * (index % 4))
    return bytes(out)


def make_bed_bytes(rows_of_dosages):
    data = bytearray(b"\x6c\x1b\x01")
    for dosages in rows_of_dosages:
        codes = []
        for dosage in dosages:
            if dosage == 2:
                codes.append(0)
            elif dosage == 1:
                codes.append(2)
            elif dosage == 0:
                codes.append(3)
            else:
                codes.append(1)
        data.extend(pack_codes(codes))
    return bytes(data)


def write_plink(prefix, snp_specs, bed_rows):
    write_text(Path(str(prefix) + ".fam"), [f"F{i} I{i} 0 0 1 -9" for i in range(8)])
    write_text(
        Path(str(prefix) + ".bim"),
        [
            f"{snp['chr']} {snp['id']} 0 {snp['bp']} {snp['a1']} {snp['a2']}"
            for snp in snp_specs
        ],
    )
    Path(str(prefix) + ".bed").write_bytes(make_bed_bytes(bed_rows))


def write_bld_fixture(prefix):
    write_text(
        Path(str(prefix) + ".esi"),
        [
            "1\trs1\t0\t1000\tA\tG\t0.75",
            "1\trs2\t0\t2000\tC\tT\t0.75",
            "1\trs3\t0\t3000\tG\tA\t0.25",
        ],
    )
    header = [0, 8, 3, 4000] + [-9] * 12
    columns = [0, 2, 3, 3]
    values = [0.5, -0.25, 0.75]
    data = (
        struct.pack("=16i", *header)
        + struct.pack("=Q", 3)
        + struct.pack("=4Q", *columns)
        + struct.pack("=3f", *values)
    )
    Path(str(prefix) + ".bld").write_bytes(data)


def write_qfile(path, rows, header=QFILE_HEADER):
    return write_text(path, [header] + rows)


def mutate_row(row, replacements):
    fields = row.split("\t")
    for index, value in replacements.items():
        fields[index] = value
    return "\t".join(fields)


def build_static_inputs(input_dir):
    input_dir = Path(input_dir)
    if input_dir.exists():
        shutil.rmtree(input_dir)
    input_dir.mkdir(parents=True)

    write_qfile(input_dir / "eqtl.qfile", BASE_QFILE_ROWS)

    # 8 individuals: SNP1 dosages [2,2,2,2,1,1,1,1], SNP2 [2,2,2,1,2,1,1,1],
    # both freq 0.75, pairwise r=0.5 so HEIDI has a non-degenerate LD partner.
    snp1_dosage = [2, 2, 2, 2, 1, 1, 1, 1]
    snp2_dosage = [2, 2, 2, 1, 2, 1, 1, 1]
    ref_prefix = input_dir / "ref"
    write_plink(ref_prefix, BASE_SNPS, [snp1_dosage, snp2_dosage])
    gwas = write_text(
        input_dir / "gwas.ma",
        [
            GWAS_HEADER,
            *[
                "\t".join(
                    str(v)
                    for v in (g["id"], g["a1"], g["a2"], g["freq"], g["b"], g["se"], "1e-12", "1000")
                )
                for g in BASE_GWAS
            ],
        ],
    )
    genes = write_text(input_dir / "genes.txt", ["\t".join(row) for row in BASE_GENES])
    freq = write_text(
        input_dir / "freq.txt",
        [
            "rs1\tA\tG\t0.25",
            "rs2\tT\tC\t0.40",
            "rs_missing\tA\tG\t0.5",
            "rs1\tC\tT\t0.5",
        ],
    )

    long_gene_1 = "G" * 5000 + "1"
    long_gene_2 = "G" * 5000 + "2"
    long_rows = [
        row.replace("GENE1", long_gene_1).replace("GENE2", long_gene_2)
        for row in BASE_QFILE_ROWS
    ]
    long_qfile = write_qfile(input_dir / "eqtl_long.qfile", long_rows)

    # Low-sparsity dense fallback fixture (3 probes x 3 SNPs, 3 cells).
    lowsparse_qfile = write_qfile(input_dir / "lowsparse.qfile", LOWSPARSE_QFILE_ROWS)

    # Warnings/NA/skip positive fixture (dense, sparsity 4/(4*2)=0.5).
    warning_rows = [
        "rs1\t1\t1000\tNA\tG\tNA\tP1\t1\t1500\tGENE1\t+\t0.20\t0.05\t0.01",
        "rs2\t1\t2000\tC\tT\t0.5\tP1\t1\t1500\tGENE1\t+\t0.30\tNA\t0.01",
        "rs3\t1\t2100\tC\tT\t0.5\tP2\t1\t1600\tGENE2\t-\t0.50\tNA\t0.01",
        "rs4\t1\t2200\tC\tT\t0.5\tP2\t1\t1600\tGENE2\t-\t0.60\t0.02\t0.02",
        "rs5\t1\t2300\tC\tT\t0.5\tP1\t1\t1500\tGENE1\t+\tNA\t0.02\t0.01",
        "rs6\t1\t2400\tC\tT\t0.5\tP2\t1\t1600\tGENE2\t-\t0.40\tNA\tNA",
        "rs7\t1\t2500\tNA\tG\tNA\tP1\t1\t1500\tGENE1\t+\tNA\t0.02\t0.01",
    ]
    warning_qfile = write_qfile(input_dir / "warnings.qfile", warning_rows)

    # Numeric fallback characterization: from_chars rejects a leading '+', then
    # atoi/atof accepts it; trailing text leaves result.ptr != last, after which
    # atoi/atof applies its usual prefix parsing. Other cells remain BASE_CELLS.
    parse_edge_qfile = write_qfile(
        input_dir / "parse_edges.qfile",
        [
            "rs1\t+1\t+1000\tA\tG\t+0.75\tP1\t1\t1500\tGENE1\t+\t+0.40\t+0.05\t1e-12",
            "rs2\t1\t2000junk\tC\tT\t0.75\tP1\t1\t1500\tGENE1\t+\t-0.60junk\t0.06junk\t1e-12",
            "rs1\t1\t1000\tG\tA\t0.75\tP2\t1\t1600\tGENE2\t-\t-0.40\t0.05\t1e-12",
            "rs2\t1\t2000\tC\tT\t0.75\tP2\t1\t1600\tGENE2\t-\t0.70\t0.07\t1e-12",
        ],
    )

    # Trans fixture: probe on chr1, eQTL SNP on chr2.
    trans_qfile = write_qfile(input_dir / "eqtl_trans.qfile", TRANS_QFILE_ROWS)
    trans_ref = input_dir / "ref_trans"
    write_plink(
        trans_ref,
        [{"chr": "2", "id": "rsT", "bp": "5000", "a1": "A", "a2": "G"}],
        [snp1_dosage],
    )
    # Adjust BIM chromosome/bp for the trans SNP.
    write_text(Path(str(trans_ref) + ".bim"), ["2 rsT 0 5000 A G"])
    trans_gwas = write_text(
        input_dir / "gwas_trans.ma",
        [GWAS_HEADER, "rsT\tA\tG\t0.75\t0.60\t0.06\t1e-12\t1000"],
    )
    trans_genes = write_text(input_dir / "genes_trans.txt", ["1\t1400\t1600\tGENET\t+"])
    long_trans_rows = [
        row.replace("GENET2", long_gene_2).replace("GENET", long_gene_1) for row in TRANS_QFILE_ROWS
    ]
    long_trans_qfile = write_qfile(input_dir / "eqtl_trans_long.qfile", long_trans_rows)

    # Null-probe fixture for filter_probe_null: PN has only SE=NA cells, P1 is valid.
    null_rows = [
        "rs1\t1\t1000\tA\tG\t0.75\tPN\t1\t1500\tGENEN\t+\t0.20\tNA\t0.01",
        "rs2\t1\t2000\tC\tT\t0.75\tPN\t1\t1500\tGENEN\t+\t-0.20\tNA\t0.01",
        "rs1\t1\t1000\tA\tG\t0.75\tP1\t1\t1550\tGENE1\t+\t0.40\t0.05\t1e-12",
        "rs2\t1\t2000\tC\tT\t0.75\tP1\t1\t1550\tGENE1\t+\t-0.60\t0.06\t1e-12",
    ]
    null_qfile = write_qfile(input_dir / "null_probe.qfile", null_rows)

    # BLD fixture (3 SNPs, r values 0.5, -0.25, 0.75).
    bld_prefix = input_dir / "bld"
    write_bld_fixture(bld_prefix)

    # Text --eqtl-flist fixture (high sparsity, one probe with two SNPs).
    esd_high = write_text(
        input_dir / "esd" / "P1.esd",
        [
            "Chr\tSNP\tBp\tA1\tA2\tFreq\tBeta\tse\tp",
            "1\trs1\t1000\tA\tG\t0.75\t0.40\t0.05\t1e-12",
            "1\trs2\t2000\tC\tT\t0.75\t-0.60\t0.06\t1e-12",
        ],
    )
    flist_high = write_text(
        input_dir / "flist_high.txt",
        [
            "Chr\tProbe\tgd\tProbe_bp\tGene\tOrientation\tPathOfEsd",
            f"1\tP1\t0\t1500\tGENE1\t+\t{esd_high}",
        ],
    )
    # Text low-sparsity fixture (3 probes x 3 SNPs, sparsity 1/3).
    flist_low_lines = ["Chr\tProbe\tgd\tProbe_bp\tGene\tOrientation\tPathOfEsd"]
    for index in range(1, 4):
        esd_low = write_text(
            input_dir / "esd" / f"PL{index}.esd",
            [
                "Chr\tSNP\tBp\tA1\tA2\tFreq\tBeta\tse\tp",
                f"1\trs{index}\t{index * 1000}\tA\tG\t0.75\t0.40\t0.05\t1e-12",
            ],
        )
        flist_low_lines.append(f"1\tPL{index}\t0\t{index * 1000 + 500}\tGENEL{index}\t+\t{esd_low}")
    flist_low = write_text(input_dir / "flist_low.txt", flist_low_lines)

    # Matrix eQTL fmat fixtures: one cell (dense) and three probes/SNPs (sparse).
    fmat_high = write_text(
        input_dir / "fmat_high.txt",
        ["SNP gene beta t_stat p", "rs1 P1 0.40 8 1e-12"],
    )
    fmat_low = write_text(
        input_dir / "fmat_low.txt",
        [
            "SNP gene beta t_stat p",
            "rs1 P1 0.40 8 1e-12",
            "rs2 P2 -0.30 -6 0.001",
            "rs3 P3 0.20 5 0.01",
        ],
    )

    # Qfile negative input fixtures.
    qdir = input_dir / "qfiles"
    qdir.mkdir()
    write_text(qdir / "empty.qfile", raw=b"")
    write_qfile(qdir / "wrong_header.qfile", BASE_QFILE_ROWS, header="BAD\tHEADER")
    old_header = "\t".join(QFILE_HEADER.split("\t")[:-1])
    write_text(
        qdir / "old13.qfile",
        [old_header] + ["\t".join(row.split("\t")[:-1]) for row in BASE_QFILE_ROWS],
    )
    short_row = "\t".join(BASE_QFILE_ROWS[3].split("\t")[:-1])
    write_qfile(qdir / "short_columns.qfile", BASE_QFILE_ROWS[:3] + [short_row])
    write_text(
        qdir / "blank_data_line.qfile",
        [QFILE_HEADER, BASE_QFILE_ROWS[0], "", BASE_QFILE_ROWS[1]],
    )
    row0 = BASE_QFILE_ROWS[0]
    row1 = BASE_QFILE_ROWS[1]
    row2 = BASE_QFILE_ROWS[2]
    write_qfile(qdir / "na_snp.qfile", [mutate_row(row0, {0: "NA"})])
    write_qfile(qdir / "na_chr.qfile", [mutate_row(row0, {1: "NA"})])
    write_qfile(qdir / "na_probe.qfile", [mutate_row(row0, {6: "NA"})])
    write_qfile(qdir / "na_probe_chr.qfile", [mutate_row(row0, {7: "NA"})])
    write_qfile(qdir / "na_snp_bp.qfile", [mutate_row(row0, {2: "NA"})])
    write_qfile(qdir / "na_probe_bp.qfile", [mutate_row(row0, {8: "NA"})])
    write_qfile(qdir / "bad_freq.qfile", [mutate_row(row0, {5: "1.5"})])
    write_qfile(qdir / "negative_p.qfile", [mutate_row(row0, {13: "-0.1"})])
    write_qfile(qdir / "duplicate_pair.qfile", [row0, row0])
    write_qfile(qdir / "snp_diff_chr.qfile", [row0, mutate_row(row2, {1: "2"})])
    write_qfile(qdir / "snp_diff_bp.qfile", [row0, mutate_row(row2, {2: "1100"})])
    write_qfile(qdir / "snp_bad_allele.qfile", [row0, mutate_row(row2, {3: "C", 4: "T"})])
    write_qfile(qdir / "probe_diff_chr.qfile", [row0, mutate_row(row1, {7: "2"})])
    write_qfile(qdir / "probe_diff_bp.qfile", [row0, mutate_row(row1, {8: "1600"})])

    return {
        "input_dir": input_dir,
        "base_qfile": input_dir / "eqtl.qfile",
        "long_qfile": long_qfile,
        "lowsparse_qfile": lowsparse_qfile,
        "warning_qfile": warning_qfile,
        "parse_edge_qfile": parse_edge_qfile,
        "trans_qfile": trans_qfile,
        "long_trans_qfile": long_trans_qfile,
        "null_qfile": null_qfile,
        "ref": ref_prefix,
        "gwas": gwas,
        "genes": genes,
        "freq": freq,
        "trans_ref": trans_ref,
        "trans_gwas": trans_gwas,
        "trans_genes": trans_genes,
        "bld": bld_prefix,
        "flist_high": flist_high,
        "flist_low": flist_low,
        "fmat_high": fmat_high,
        "fmat_low": fmat_low,
        "qdir": qdir,
        "long_gene_1": long_gene_1,
        "long_gene_2": long_gene_2,
    }


def thread_env():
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
    return env


def normalized(text):
    return re.sub(r"\s+", " ", text).strip()


def invoke(binary, args, cwd, log_path, timeout=60):
    cwd = Path(cwd)
    cwd.mkdir(parents=True, exist_ok=True)
    command = [str(binary), *[str(arg) for arg in args]]
    result = subprocess.run(
        command,
        cwd=cwd,
        env=thread_env(),
        capture_output=True,
        text=True,
        timeout=timeout,
        check=False,
    )
    log_path = Path(log_path)
    log_path.parent.mkdir(parents=True, exist_ok=True)
    log_path.write_text(
        "$ " + " ".join(command) + "\n" + result.stdout + result.stderr,
        encoding="utf-8",
    )
    return result


def remove_path(path):
    path = Path(path)
    if path.is_symlink() or path.is_file():
        path.unlink()
    elif path.is_dir():
        shutil.rmtree(path)


def block_as_directory(path):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    remove_path(path)
    path.mkdir()


def block_as_file(path, content="not a directory\n"):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    remove_path(path)
    path.write_text(content, encoding="utf-8")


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


def symlink_to_full(path):
    # Returns False without linking when /dev/full is unavailable (e.g. on macOS).
    if not dev_full_available():
        return False
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    remove_path(path)
    os.symlink("/dev/full", path)
    return True


def copy_triplet(source_prefix, destination_prefix):
    destination_prefix = Path(destination_prefix)
    destination_prefix.parent.mkdir(parents=True, exist_ok=True)
    for suffix in (".besd", ".esi", ".epi"):
        shutil.copy2(str(source_prefix) + suffix, str(destination_prefix) + suffix)


def decode_besd(prefix, expected_type=None):
    prefix = Path(prefix)
    path = Path(str(prefix) + ".besd")
    data = path.read_bytes()
    if len(data) < RESERVED_UNITS * 4:
        raise AssertionError(f"{path}: truncated BESD header")
    header = struct.unpack_from("=16i", data, 0)
    file_type, sample_size, snp_count, probe_count = header[:4]
    if expected_type is not None and file_type != expected_type:
        raise AssertionError(f"{path}: type {file_type} != expected {expected_type}")
    if file_type not in (DENSE_FILE_TYPE_3, SPARSE_FILE_TYPE_3):
        raise AssertionError(f"{path}: unsupported type {file_type}")
    if any(value != -9 for value in header[4:]):
        raise AssertionError(f"{path}: reserved header units not -9: {header[4:]}")
    if snp_count < 0 or probe_count < 0:
        raise AssertionError(f"{path}: negative dimensions {snp_count}x{probe_count}")
    raw_cells = {}
    offset = RESERVED_UNITS * 4
    if file_type == DENSE_FILE_TYPE_3:
        expected_size = offset + probe_count * snp_count * 2 * 4
        if len(data) != expected_size:
            raise AssertionError(f"{path}: dense size {len(data)} != {expected_size}")
        values = struct.unpack_from(f"={probe_count * snp_count * 2}f", data, offset)
        for probe in range(probe_count):
            base = probe * snp_count * 2
            for snp in range(snp_count):
                raw_cells[(probe, snp)] = (values[base + snp], values[base + snp_count + snp])
    else:
        value_count = struct.unpack_from("=Q", data, offset)[0]
        offset += 8
        column_count = probe_count * 2 + 1
        columns = struct.unpack_from(f"={column_count}Q", data, offset)
        offset += column_count * 8
        row_ids = struct.unpack_from(f"={value_count}I", data, offset)
        offset += value_count * 4
        values = struct.unpack_from(f"={value_count}f", data, offset)
        offset += value_count * 4
        if offset != len(data):
            raise AssertionError(f"{path}: sparse trailing bytes {len(data) - offset}")
        if columns[0] != 0 or columns[-1] != value_count:
            raise AssertionError(f"{path}: sparse columns do not span {value_count}")
        for probe in range(probe_count):
            beta_start, se_start, end = columns[2 * probe : 2 * probe + 3]
            if se_start - beta_start != end - se_start:
                raise AssertionError(f"{path}: sparse probe {probe} beta/SE counts differ")
            beta_rows = row_ids[beta_start:se_start]
            se_rows = row_ids[se_start:end]
            if list(beta_rows) != list(se_rows):
                raise AssertionError(f"{path}: sparse probe {probe} row ids differ")
            if len(set(beta_rows)) != len(beta_rows):
                raise AssertionError(f"{path}: sparse probe {probe} duplicate row ids")
            for index in range(beta_start, se_start):
                snp = row_ids[index]
                if snp >= snp_count:
                    raise AssertionError(f"{path}: row id {snp} >= {snp_count}")
                raw_cells[(probe, snp)] = (
                    values[index],
                    values[se_start + (index - beta_start)],
                )
    cells = {
        key: value
        for key, value in raw_cells.items()
        if not (abs(value[1] + 9.0) < 1e-6)
    }
    return {
        "type": file_type,
        "sample_size": sample_size,
        "snp_count": snp_count,
        "probe_count": probe_count,
        "raw_cells": raw_cells,
        "cells": cells,
    }


def read_rows(path):
    return [
        line.split("\t")
        for line in Path(path).read_text(encoding="utf-8").splitlines()
        if line.strip()
    ]


def decode_esi(prefix):
    rows = read_rows(Path(str(prefix) + ".esi"))
    result = []
    for row in rows:
        if len(row) != 7:
            raise AssertionError(f"{prefix}.esi: expected 7 columns, got {len(row)}")
        result.append(
            {
                "chr": row[0],
                "id": row[1],
                "gd": row[2],
                "bp": row[3],
                "a1": row[4],
                "a2": row[5],
                "freq": row[6],
            }
        )
    return result


def decode_epi(prefix):
    rows = read_rows(Path(str(prefix) + ".epi"))
    result = []
    for row in rows:
        if len(row) != 6:
            raise AssertionError(f"{prefix}.epi: expected 6 columns, got {len(row)}")
        result.append(
            {
                "chr": row[0],
                "id": row[1],
                "gd": row[2],
                "bp": row[3],
                "gene": row[4],
                "orien": row[5],
            }
        )
    return result


def decode_query_txt(path):
    rows = read_rows(path)
    expected_header = [
        "SNP", "Chr", "BP", "A1", "A2", "Freq", "Probe", "Probe_Chr",
        "Probe_bp", "Gene", "Orientation", "b", "SE", "p",
    ]
    if not rows or rows[0] != expected_header:
        raise AssertionError(f"{path}: unexpected query header {rows[:1]}")
    result = []
    for row in rows[1:]:
        if len(row) != 14:
            raise AssertionError(f"{path}: bad query row width {len(row)}: {row}")
        result.append(
            {
                "SNP": row[0],
                "Chr": row[1],
                "BP": row[2],
                "A1": row[3],
                "A2": row[4],
                "Freq": row[5],
                "Probe": row[6],
                "Probe_Chr": row[7],
                "Probe_bp": row[8],
                "Gene": row[9],
                "Orientation": row[10],
                "b": row[11],
                "SE": row[12],
                "p": row[13],
            }
        )
    return result


def assert_close(actual, expected, label, rel_tol=1e-4, abs_tol=1e-6):
    actual = float(actual)
    expected = float(expected)
    if not math.isclose(actual, expected, rel_tol=rel_tol, abs_tol=abs_tol):
        raise AssertionError(f"{label}: got {actual:.17g}, expected {expected:.17g}")


def expected_p_from_bse(beta, se):
    z = abs(beta / se)
    return math.erfc(z / math.sqrt(2.0))


def cells_by_ids(prefix):
    besd = decode_besd(prefix)
    esi = decode_esi(prefix)
    epi = decode_epi(prefix)
    if len(esi) != besd["snp_count"] or len(epi) != besd["probe_count"]:
        raise AssertionError(f"{prefix}: ESI/EPI dimensions disagree with BESD")
    cells = {}
    for (probe_index, snp_index), (beta, se) in besd["cells"].items():
        cells[(epi[probe_index]["id"], esi[snp_index]["id"])] = (beta, se)
    return besd, esi, epi, cells


def verify_besd_against(prefix, expected_type, expected_snps, expected_probes, expected_cells, expect_raw=None,
                        expected_sample_size=-9):
    besd, esi, epi, cells = cells_by_ids(prefix)
    if besd["type"] != expected_type:
        raise AssertionError(f"{prefix}: type {besd['type']} != {expected_type}")
    if besd["sample_size"] != expected_sample_size:
        raise AssertionError(f"{prefix}: sample size {besd['sample_size']} != {expected_sample_size}")
    if len(esi) != len(expected_snps):
        raise AssertionError(f"{prefix}: ESI count {len(esi)} != {len(expected_snps)}")
    for index, (row, expected) in enumerate(zip(esi, expected_snps)):
        if (
            row["chr"] != str(expected["chr"])
            or row["id"] != expected["id"]
            or row["gd"] != "0"
            or row["bp"] != str(expected["bp"])
            or row["a1"] != expected["a1"]
            or row["a2"] != expected["a2"]
        ):
            raise AssertionError(f"{prefix}: ESI row {index} mismatch {row} vs {expected}")
        if expected["freq"] is None:
            if row["freq"] != "NA":
                raise AssertionError(f"{prefix}: ESI row {index} expected NA freq, got {row['freq']}")
        else:
            assert_close(row["freq"], expected["freq"], f"{prefix} ESI freq row {index}", rel_tol=1e-4, abs_tol=1e-6)
    if len(epi) != len(expected_probes):
        raise AssertionError(f"{prefix}: EPI count {len(epi)} != {len(expected_probes)}")
    for index, (row, expected) in enumerate(zip(epi, expected_probes)):
        wanted = {
            "chr": str(expected["chr"]),
            "id": expected["id"],
            "gd": "0",
            "bp": str(expected["bp"]),
            "gene": expected["gene"],
            "orien": expected["orien"],
        }
        if row != wanted:
            raise AssertionError(f"{prefix}: EPI row {index} {row} != {wanted}")
    if set(cells) != set(expected_cells):
        raise AssertionError(
            f"{prefix}: cell keys differ; got {sorted(cells)}, expected {sorted(expected_cells)}"
        )
    for key, (expected_beta, expected_se) in expected_cells.items():
        actual_beta, actual_se = cells[key]
        assert_close(actual_beta, expected_beta, f"{prefix} beta {key}", rel_tol=1e-5, abs_tol=1e-7)
        assert_close(actual_se, expected_se, f"{prefix} se {key}", rel_tol=1e-5, abs_tol=1e-7)
    if expect_raw is not None:
        raw = {
            (epi[p]["id"], esi[s]["id"]): value
            for (p, s), value in besd["raw_cells"].items()
        }
        for key, (beta, se) in expect_raw.items():
            if key not in raw:
                raise AssertionError(f"{prefix}: missing raw cell {key}")
            if abs(raw[key][0] - beta) > 1e-5 or abs(raw[key][1] - se) > 1e-5:
                raise AssertionError(f"{prefix}: raw cell {key} {raw[key]} != {(beta, se)}")


def parse_plot_file(path):
    lines = [line for line in Path(path).read_text(encoding="utf-8").splitlines() if line.strip()]
    sections = {}
    index = 0

    def take_rows(count, label):
        nonlocal index
        rows = [line.split() for line in lines[index : index + count]]
        if len(rows) != count:
            raise AssertionError(f"{path}: truncated {label} section")
        index += count
        return rows

    while index < len(lines):
        header = lines[index].split()
        index += 1
        tag = header[0]
        if tag in sections:
            raise AssertionError(f"{path}: duplicate section {tag}")
        if tag in ("$probe", "$eprobe", "$SNP", "$GWAS", "$Gene") or tag in ("$mprobe", "$m2eprobe"):
            count = int(header[1])
            sections[tag] = (header[1:], take_rows(count, tag))
        elif tag in ("$eQTL", "$mQTL"):
            block_count = int(header[1])
            blocks = {}
            for _ in range(block_count):
                if index >= len(lines):
                    raise AssertionError(f"{path}: truncated {tag} block header")
                block_header = lines[index].split()
                index += 1
                if len(block_header) != 2:
                    raise AssertionError(f"{path}: malformed {tag} block header {block_header}")
                probe_id, count_text = block_header
                rows = take_rows(int(count_text), f"{tag} {probe_id}")
                if probe_id in blocks:
                    raise AssertionError(f"{path}: duplicate {tag} block {probe_id}")
                blocks[probe_id] = rows
            sections[tag] = (header[1:], blocks)
        else:
            raise AssertionError(f"{path}: unexpected plot section {tag}")
    return sections


def snapshot_artifacts(cwd, relpaths):
    cwd = Path(cwd)
    result = {}
    for relpath in relpaths:
        path = cwd / relpath
        if not path.is_file():
            raise AssertionError(f"{cwd}: expected positive artifact missing: {relpath}")
        result[relpath] = path.read_bytes()
    return result


class RegressionSuite:
    def __init__(self, binary, work_dir, fixtures, reference=None):
        self.binary = Path(binary).resolve()
        self.work_dir = Path(work_dir).resolve()
        self.fixtures = fixtures
        self.reference = Path(reference).resolve() if reference else None
        self.positive_results = {}
        self.positive_specs = []
        self.negative_count = 0
        self.positive_count = 0
        self.reference_artifact_count = 0
        self.categories = {}
        self.skipped_write_failures = []
        self.candidate_root = self.work_dir / "candidate"
        self.reference_root = self.work_dir / "reference"
        self.log_root = self.work_dir / "logs"

    def _count(self, category, positive):
        key = (category, positive)
        self.categories[key] = self.categories.get(key, 0) + 1
        if positive:
            self.positive_count += 1
        else:
            self.negative_count += 1

    def prepare_fixture_besds(self):
        fixture_dir = self.work_dir / "fixtures"
        if fixture_dir.exists():
            shutil.rmtree(fixture_dir)
        fixture_dir.mkdir(parents=True)
        specs = [
            ("base_sparse", self.fixtures["base_qfile"], "--make-besd"),
            ("base_dense", self.fixtures["base_qfile"], "--make-besd-dense"),
            ("trans_sparse", self.fixtures["trans_qfile"], "--make-besd"),
            ("trans_dense", self.fixtures["trans_qfile"], "--make-besd-dense"),
            ("long_sparse", self.fixtures["long_qfile"], "--make-besd"),
            ("long_dense", self.fixtures["long_qfile"], "--make-besd-dense"),
            ("trans_long_sparse", self.fixtures["long_trans_qfile"], "--make-besd"),
            ("trans_long_dense", self.fixtures["long_trans_qfile"], "--make-besd-dense"),
            ("null_dense", self.fixtures["null_qfile"], "--make-besd-dense"),
        ]
        result = {}
        for name, qfile, flag in specs:
            result[name] = fixture_dir / name
            result[name].parent.mkdir(parents=True, exist_ok=True)
            log_path = self.log_root / "fixtures" / f"{name}.log"
            res = invoke(
                self.binary,
                ["--qfile", qfile, flag, "--out", name],
                fixture_dir,
                log_path,
            )
            if res.returncode != 0:
                raise AssertionError(
                    f"fixture build {name} failed with exit {res.returncode}\n"
                    f"{(res.stdout + res.stderr)[-2000:]}"
                )
        self.fixtures["besds"] = result
        return result

    def add_positive(self, name, category, prepare, args, verify, artifacts, reference_ok=True):
        self.positive_specs.append(
            {
                "name": name,
                "category": category,
                "prepare": prepare,
                "args": args,
                "verify": verify,
                "artifacts": artifacts,
                "reference_ok": reference_ok,
            }
        )

    def run_positives(self, binary, root, specs=None):
        results = {}
        for spec in (self.positive_specs if specs is None else specs):
            cwd = Path(root) / spec["name"]
            if cwd.exists():
                shutil.rmtree(cwd)
            cwd.mkdir(parents=True)
            if spec["prepare"] is not None:
                spec["prepare"](cwd)
            args = [str(arg) for arg in spec["args"]]
            log_path = self.log_root / Path(root).name / f"{spec['name']}.log"
            result = invoke(binary, args, cwd, log_path)
            output = result.stdout + result.stderr
            if result.returncode != 0:
                raise AssertionError(
                    f"positive {spec['name']} exited {result.returncode}\n{output[-4000:]}"
                )
            if spec["verify"] is not None:
                spec["verify"](cwd, output)
            artifacts = snapshot_artifacts(cwd, spec["artifacts"])
            results[spec["name"]] = artifacts
        return results

    def run_positive_suite(self):
        self.positive_results = self.run_positives(self.binary, self.candidate_root)
        for spec in self.positive_specs:
            self._count(spec["category"], True)
        if self.reference:
            compatible_specs = [spec for spec in self.positive_specs if spec["reference_ok"]]
            reference_results = self.run_positives(self.reference, self.reference_root, compatible_specs)
            for spec in compatible_specs:
                name = spec["name"]
                candidate = self.positive_results[name]
                reference = reference_results[name]
                if set(candidate) != set(reference):
                    raise AssertionError(
                        f"reference artifacts differ in paths for {name}: "
                        f"{sorted(set(candidate) ^ set(reference))}"
                    )
                for relpath in sorted(candidate):
                    if candidate[relpath] != reference[relpath]:
                        raise AssertionError(
                            f"reference byte mismatch for {name}/{relpath} "
                            f"(candidate {len(candidate[relpath])} bytes, reference {len(reference[relpath])} bytes)"
                        )
                    self.reference_artifact_count += 1

    def run_negative(self, name, category, cwd, args, diagnostics):
        cwd = Path(cwd)
        cwd.mkdir(parents=True, exist_ok=True)
        args = [str(arg) for arg in args]
        log_path = self.log_root / "negative" / f"{name}.log"
        result = invoke(self.binary, args, cwd, log_path)
        output = result.stdout + result.stderr
        if result.returncode == 0:
            raise AssertionError(
                f"negative {name} unexpectedly succeeded\n{output[-3000:]}"
            )
        if result.returncode < 0:
            raise AssertionError(
                f"negative {name} crashed with signal {-result.returncode}\n{output[-3000:]}"
            )
        normalized_output = normalized(output)
        for diagnostic in diagnostics:
            if normalized(diagnostic) not in normalized_output:
                raise AssertionError(
                    f"negative {name}: missing diagnostic {diagnostic!r} "
                    f"(exit {result.returncode})\n{output[-3000:]}"
                )
        self._count(category, False)


def main():
    parser = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument(
        "--smr",
        type=Path,
        default=REPO_ROOT / "build" / "Release" / "smr",
        help="SMR executable to test (default: build/Release/smr)",
    )
    parser.add_argument(
        "--work-dir",
        type=Path,
        default=Path("/tmp/opencode/smr-qfile-output-regression"),
        help="Working directory for fixtures, outputs and logs",
    )
    parser.add_argument(
        "--reference",
        type=Path,
        default=os.environ.get("SMR_REFERENCE_BINARY") or None,
        help="Optional reference SMR binary for byte-for-byte positive artifact comparison",
    )
    opts = parser.parse_args()

    binary = opts.smr.resolve()
    if not binary.is_file():
        raise AssertionError(f"SMR binary not found: {binary}")

    work_dir = opts.work_dir.resolve()
    work_dir.mkdir(parents=True, exist_ok=True)
    for child in ("input", "fixtures", "candidate", "reference", "logs", "defects"):
        path = work_dir / child
        if path.exists():
            shutil.rmtree(path)

    fixtures = build_static_inputs(work_dir / "input")
    suite = RegressionSuite(binary, work_dir, fixtures, opts.reference)
    besds = suite.prepare_fixture_besds()
    input_dir = fixtures["input_dir"]
    qdir = fixtures["qdir"]

    # ------------------------------------------------------------------
    # Positive scenarios (independent BESD and text decoding oracles)
    # ------------------------------------------------------------------
    for name, flag, expected_type in (
        ("qfile_sparse_positive", "--make-besd", SPARSE_FILE_TYPE_3),
        ("qfile_dense_positive", "--make-besd-dense", DENSE_FILE_TYPE_3),
    ):
        def make_verify(prefix, file_type, require_warning=False, expected_sample_size=-9):
            def verify(cwd, output):
                verify_besd_against(
                    Path(cwd) / prefix,
                    file_type,
                    BASE_SNPS,
                    BASE_PROBES,
                    BASE_CELLS,
                    expected_sample_size=expected_sample_size,
                )
                if require_warning and "switched ref allele with alt allele" not in normalized(output):
                    raise AssertionError(f"{prefix}: missing switched-allele warning")
                if file_type == SPARSE_FILE_TYPE_3:
                    summary = (Path(cwd) / f"{prefix}.summary").read_text(encoding="utf-8")
                    if "{P1,1,1500}" not in summary or "{P2,1,1600}" not in summary:
                        raise AssertionError(f"{prefix}: summary missing probe entries")
                if name == "qfile_sparse_positive" and "Saving sample size" in output:
                    raise AssertionError("default qfile unexpectedly emitted an add-n sample-size log")
            return verify
        suite.add_positive(
            name,
            "qfile_positive",
            None,
            ["--qfile", fixtures["base_qfile"], flag, "--out", "result"],
            make_verify("result", expected_type, require_warning=True),
            ["result.besd", "result.esi", "result.epi"]
            + (["result.summary"] if expected_type == SPARSE_FILE_TYPE_3 else []),
        )

    def verify_qfile_addn(cwd, output):
        make_verify("result", SPARSE_FILE_TYPE_3, require_warning=True, expected_sample_size=321)(cwd, output)
        expected_log = "Saving sample size 321 to the file result.besd."
        if expected_log not in output:
            raise AssertionError(f"qfile add-n missing exact log {expected_log!r}")
        if decode_besd(Path(cwd) / "result")["sample_size"] != 321:
            raise AssertionError("qfile add-n header does not contain 321")

    suite.add_positive(
        "qfile_addn_sample_size_log",
        "qfile_positive",
        None,
        ["--qfile", fixtures["base_qfile"], "--make-besd", "--add-n", "321", "--out", "result"],
        verify_qfile_addn,
        ["result.besd", "result.esi", "result.epi", "result.summary"],
    )

    suite.add_positive(
        "qfile_parse_plus_and_prefix",
        "qfile_positive",
        None,
        ["--qfile", fixtures["parse_edge_qfile"], "--make-besd", "--out", "result"],
        make_verify("result", SPARSE_FILE_TYPE_3, require_warning=True),
        ["result.besd", "result.esi", "result.epi", "result.summary"],
    )

    def verify_lowsparse(cwd, output):
        expected_snps = [
            {"chr": "1", "id": "rs1", "bp": "1000", "a1": "A", "a2": "G", "freq": 0.75},
            {"chr": "1", "id": "rs2", "bp": "2000", "a1": "C", "a2": "T", "freq": 0.75},
            {"chr": "1", "id": "rs3", "bp": "3000", "a1": "G", "a2": "A", "freq": 0.75},
        ]
        expected_probes = [
            {"chr": "1", "id": "P1", "bp": "1500", "gene": "GENE1", "orien": "+"},
            {"chr": "1", "id": "P2", "bp": "2500", "gene": "GENE2", "orien": "-"},
            {"chr": "1", "id": "P3", "bp": "3500", "gene": "GENE3", "orien": "+"},
        ]
        verify_besd_against(
            Path(cwd) / "result",
            SPARSE_FILE_TYPE_3,
            expected_snps,
            expected_probes,
            LOWSPARSE_CELLS,
        )

    suite.add_positive(
        "qfile_dense_low_sparsity_positive",
        "qfile_positive",
        None,
        ["--qfile", fixtures["lowsparse_qfile"], "--make-besd-dense", "--out", "result"],
        verify_lowsparse,
        ["result.besd", "result.esi", "result.epi"],
    )

    def verify_warnings(cwd, output):
        expected_snps = [
            {"chr": "1", "id": "rs1", "bp": "1000", "a1": "NA", "a2": "G", "freq": None},
            {"chr": "1", "id": "rs2", "bp": "2000", "a1": "C", "a2": "T", "freq": 0.5},
            {"chr": "1", "id": "rs3", "bp": "2100", "a1": "C", "a2": "T", "freq": 0.5},
            {"chr": "1", "id": "rs4", "bp": "2200", "a1": "C", "a2": "T", "freq": 0.5},
        ]
        expected_probes = [
            {"chr": "1", "id": "P1", "bp": "1500", "gene": "GENE1", "orien": "+"},
            {"chr": "1", "id": "P2", "bp": "1600", "gene": "GENE2", "orien": "-"},
        ]
        expected_raw = {
            ("P1", "rs1"): (0.20, 0.05),
            ("P1", "rs2"): (0.30, -9.0),
            ("P2", "rs3"): (0.50, -9.0),
            ("P2", "rs4"): (0.60, 0.02),
        }
        verify_besd_against(
            Path(cwd) / "result",
            DENSE_FILE_TYPE_3,
            expected_snps,
            expected_probes,
            {key: value for key, value in expected_raw.items() if abs(value[1] + 9.0) >= 1e-6},
            expect_raw=expected_raw,
        )
        norm = normalized(output)
        required = [
            'WARING: Allele information of one or more SNPs is "NA"',
            "WARING: allele frequency of one or more SNPs are missing.",
            'WARNING: SE is missing ("NA")',
            "WARNING: this row is omitted because the effect size of the SNP",
            'WARNING: both of SE and P are missing ("NA"), this row is omitted.',
        ]
        for text in required:
            if text not in norm:
                raise AssertionError(f"warnings positive missing {text!r}")
        if norm.count('WARNING: SE is missing ("NA")') < 2:
            raise AssertionError("warnings positive did not emit both SE-missing warnings")

    suite.add_positive(
        "qfile_warnings_positive",
        "qfile_positive",
        None,
        ["--qfile", fixtures["warning_qfile"], "--make-besd-dense", "--out", "result"],
        verify_warnings,
        ["result.besd", "result.esi", "result.epi"],
    )

    def verify_query_besd(cwd, output):
        rows = decode_query_txt(Path(cwd) / "query.txt")
        cells = BASE_CELLS
        if len(rows) != len(cells):
            raise AssertionError(f"query positive row count {len(rows)} != {len(cells)}")
        seen = set()
        probe_by_id = {probe["id"]: probe for probe in BASE_PROBES}
        snp_by_id = {snp["id"]: snp for snp in BASE_SNPS}
        for row in rows:
            key = (row["Probe"], row["SNP"])
            if key in seen or key not in cells:
                raise AssertionError(f"query positive unexpected/duplicate key {key}")
            seen.add(key)
            probe = probe_by_id[row["Probe"]]
            snp = snp_by_id[row["SNP"]]
            if (
                row["Chr"] != snp["chr"]
                or row["BP"] != snp["bp"]
                or row["A1"] != snp["a1"]
                or row["A2"] != snp["a2"]
                or row["Probe_Chr"] != probe["chr"]
                or row["Probe_bp"] != probe["bp"]
                or row["Gene"] != probe["gene"]
                or row["Orientation"] != probe["orien"]
            ):
                raise AssertionError(f"query positive metadata mismatch {row}")
            beta, se = cells[key]
            assert_close(row["b"], beta, f"query beta {key}", rel_tol=1e-5, abs_tol=1e-6)
            assert_close(row["SE"], se, f"query SE {key}", rel_tol=1e-5, abs_tol=1e-6)
            assert_close(row["p"], expected_p_from_bse(beta, se), f"query p {key}", rel_tol=1e-3, abs_tol=1e-300)

    suite.add_positive(
        "query_besd_positive",
        "query_positive",
        None,
        ["--beqtl-summary", besds["base_sparse"], "--query", "1", "--out", "query"],
        verify_query_besd,
        ["query.txt"],
    )

    def verify_query_bld(cwd, output):
        rows = read_rows(Path(cwd) / "bld_query")
        expected_header = ["CHR_A", "BP_A", "SNP_A", "CHR_B", "BP_B", "SNP_B", "R"]
        if not rows or rows[0] != expected_header:
            raise AssertionError(f"BLD query header mismatch: {rows[:1]}")
        expected = {
            ("1", "1000", "rs1", "1", "2000", "rs2"): 0.5,
            ("1", "1000", "rs1", "1", "3000", "rs3"): -0.25,
            ("1", "2000", "rs2", "1", "3000", "rs3"): 0.75,
        }
        seen = set()
        for row in rows[1:]:
            key = tuple(row[:6])
            if key not in expected or key in seen:
                raise AssertionError(f"BLD query unexpected row {row}")
            seen.add(key)
            assert_close(row[6], expected[key], f"BLD query R {key}", rel_tol=1e-6, abs_tol=1e-7)
        if seen != set(expected):
            raise AssertionError(f"BLD query missing rows: {set(expected) - seen}")

    suite.add_positive(
        "query_bld_positive",
        "query_positive",
        None,
        ["--bld", fixtures["bld"], "--query", "0.5", "--out", "bld_query"],
        verify_query_bld,
        ["bld_query"],
    )

    def verify_recode(cwd, output):
        rows = read_rows(Path(cwd) / "raw.raw")
        expected_header = ["ProbeID", "SNP", "Chr", "A1", "A2", "b", "SE", "p"]
        if not rows or rows[0] != expected_header:
            raise AssertionError(f"recode header mismatch: {rows[:1]}")
        snp_by_id = {snp["id"]: snp for snp in BASE_SNPS}
        seen = set()
        for row in rows[1:]:
            if len(row) != 8:
                raise AssertionError(f"recode row width mismatch: {row}")
            key = (row[0], row[1])
            if key not in BASE_CELLS or key in seen:
                raise AssertionError(f"recode unexpected/duplicate key {key}")
            seen.add(key)
            snp = snp_by_id[row[1]]
            if (row[2], row[3], row[4]) != (snp["chr"], snp["a1"], snp["a2"]):
                raise AssertionError(f"recode metadata mismatch {row}")
            beta, se = BASE_CELLS[key]
            assert_close(row[5], beta, f"recode beta {key}", rel_tol=1e-5, abs_tol=1e-6)
            assert_close(row[6], se, f"recode SE {key}", rel_tol=1e-5, abs_tol=1e-6)
            assert_close(row[7], expected_p_from_bse(beta, se), f"recode p {key}", rel_tol=1e-3, abs_tol=1e-300)
        if seen != set(BASE_CELLS):
            raise AssertionError(f"recode missing keys: {set(BASE_CELLS) - seen}")

    suite.add_positive(
        "recode_positive",
        "recode_positive",
        None,
        ["--beqtl-summary", besds["base_sparse"], "--recode", "--out", "raw"],
        verify_recode,
        ["raw.raw"],
    )

    def prepare_update(cwd):
        copy_triplet(besds["base_sparse"], Path(cwd) / "ds")
        shutil.copy2(fixtures["freq"], Path(cwd) / "freq.txt")

    def verify_update(cwd, output):
        esi_rows = decode_esi(Path(cwd) / "ds")
        if len(esi_rows) != 2:
            raise AssertionError(f"update positive ESI rows {len(esi_rows)} != 2")
        if (esi_rows[0]["a1"], esi_rows[0]["a2"]) != ("A", "G"):
            raise AssertionError(f"update positive rs1 alleles changed: {esi_rows[0]}")
        if (esi_rows[1]["a1"], esi_rows[1]["a2"]) != ("C", "T"):
            raise AssertionError(f"update positive rs2 alleles changed: {esi_rows[1]}")
        assert_close(esi_rows[0]["freq"], 0.25, "update positive rs1 freq", rel_tol=1e-5, abs_tol=1e-7)
        assert_close(esi_rows[1]["freq"], 0.60, "update positive rs2 freq", rel_tol=1e-5, abs_tol=1e-7)
        unmatched = (Path(cwd) / "freq.txt.unmatched.snp.list").read_text(encoding="utf-8")
        expected_unmatched = "rs_missing\tfailedSNPMatch\nrs1\tfailedAlleleCheck\n"
        if unmatched != expected_unmatched:
            raise AssertionError(f"update positive unmatched file {unmatched!r} != {expected_unmatched!r}")
        if "2 SNPs hitted, 1 SNPs failed in SNP match and 1 SNPs failed in allele check." not in normalized(output):
            raise AssertionError("update positive missing expected hit summary")

    suite.add_positive(
        "update_freq_positive",
        "update_positive",
        prepare_update,
        ["--beqtl-summary", "ds", "--update-freq", "freq.txt"],
        verify_update,
        ["ds.esi", "freq.txt.unmatched.snp.list"],
    )

    def verify_plot_newheidi(cwd, output):
        path = Path(cwd) / "plot" / "plotout.P1.txt"
        sections = parse_plot_file(path)
        expected_tags = {"$probe", "$SNP", "$GWAS", "$eQTL", "$Gene"}
        if set(sections) != expected_tags:
            raise AssertionError(f"plot positive tags {sorted(sections)} != {sorted(expected_tags)}")
        header, probe_rows = sections["$probe"]
        if header != ["2", "P1"] or len(probe_rows) != 2:
            raise AssertionError(f"plot positive $probe header/rows mismatch {header} {probe_rows}")
        if {row[0] for row in probe_rows} != {"P1", "P2"}:
            raise AssertionError("plot positive probes mismatch")
        gene_by_name = {row[3]: row for row in BASE_GENES}
        probe_by_id = {probe["id"]: probe for probe in BASE_PROBES}
        for row in probe_rows:
            if len(row) != 9:
                raise AssertionError(f"plot positive malformed $probe row {row}")
            probe = probe_by_id[row[0]]
            gene = gene_by_name[probe["gene"]]
            if (
                row[1] != probe["chr"]
                or row[2] != probe["bp"]
                or row[3] != probe["gene"]
                or row[4] != gene[1]
                or row[5] != gene[2]
                or row[6] != probe["orien"]
            ):
                raise AssertionError(f"plot positive $probe metadata mismatch {row}")
        snp_header, snp_rows = sections["$SNP"]
        if snp_header != ["2"] or [row[0] for row in snp_rows] != ["rs1", "rs2"]:
            raise AssertionError(f"plot positive $SNP section mismatch {snp_rows}")
        gwas_header, gwas_rows = sections["$GWAS"]
        if gwas_header != ["2"] or len(gwas_rows) != 2:
            raise AssertionError("plot positive $GWAS count mismatch")
        gwas_by_id = {row[0]: row for row in gwas_rows}
        for gwas in BASE_GWAS:
            row = gwas_by_id[gwas["id"]]
            assert_close(row[1], gwas["b"], f"plot $GWAS b {gwas['id']}", rel_tol=1e-5, abs_tol=1e-7)
            assert_close(row[2], gwas["se"], f"plot $GWAS se {gwas['id']}", rel_tol=1e-5, abs_tol=1e-7)
        eqtl_header, blocks = sections["$eQTL"]
        if eqtl_header != ["2"] or set(blocks) != {"P1", "P2"}:
            raise AssertionError(f"plot positive $eQTL block set mismatch {blocks.keys()}")
        for probe_id, rows in blocks.items():
            if len(rows) != 2:
                raise AssertionError(f"plot positive $eQTL block {probe_id} row count {len(rows)}")
            for row in rows:
                key = (probe_id, row[0])
                beta, se = BASE_CELLS[key]
                assert_close(row[1], beta, f"plot eQTL b {key}", rel_tol=1e-5, abs_tol=1e-6)
                assert_close(row[2], se, f"plot eQTL se {key}", rel_tol=1e-5, abs_tol=1e-6)
                if row[3] != "NA" and not (-1.0001 <= float(row[3]) <= 1.0001):
                    raise AssertionError(f"plot positive bad LD {row}")
        gene_header, gene_rows = sections["$Gene"]
        if gene_header != ["2"] or [tuple(row) for row in gene_rows] != BASE_GENES:
            raise AssertionError(f"plot positive $Gene mismatch {gene_rows}")

    suite.add_positive(
        "plot_newheidi_positive",
        "plot_positive",
        None,
        [
            "--bfile", fixtures["ref"],
            "--gwas-summary", fixtures["gwas"],
            "--beqtl-summary", besds["base_sparse"],
            "--plot", "--probe", "P1", "--probe-wind", "200",
            "--gene-list", fixtures["genes"],
            "--heidi-min-m", "2",
            "--out", "plotout",
        ],
        verify_plot_newheidi,
        ["plot/plotout.P1.txt"],
    )

    def verify_plot_triple(cwd, output):
        path = Path(cwd) / "plot" / "triple.P1.txt"
        sections = parse_plot_file(path)
        expected_tags = {
            "$eprobe", "$mprobe", "$m2eprobe", "$SNP", "$GWAS", "$eQTL", "$mQTL", "$Gene",
        }
        if set(sections) != expected_tags:
            raise AssertionError(f"plot triple tags {sorted(sections)} != {sorted(expected_tags)}")
        for tag in ("$eprobe", "$mprobe", "$m2eprobe"):
            header, rows = sections[tag]
            if len(rows) != 2 or {row[0] for row in rows} != {"P1", "P2"}:
                raise AssertionError(f"plot triple {tag} rows mismatch: {header} {rows}")
        if sections["$SNP"][1][0][0] != "rs1" or sections["$SNP"][1][1][0] != "rs2":
            raise AssertionError("plot triple $SNP rows mismatch")
        if len(sections["$GWAS"][1]) != 2:
            raise AssertionError("plot triple $GWAS row count mismatch")
        for tag in ("$eQTL", "$mQTL"):
            _, blocks = sections[tag]
            if set(blocks) != {"P1", "P2"}:
                raise AssertionError(f"plot triple {tag} blocks {blocks.keys()}")
            for probe_id, rows in blocks.items():
                if len(rows) != 2:
                    raise AssertionError(f"plot triple {tag} {probe_id} row count mismatch")
                for row in rows:
                    key = (probe_id, row[0])
                    beta, se = BASE_CELLS[key]
                    assert_close(row[1], beta, f"plot triple {tag} b {key}", rel_tol=1e-5, abs_tol=1e-6)
                    assert_close(row[2], se, f"plot triple {tag} se {key}", rel_tol=1e-5, abs_tol=1e-6)
        if [tuple(row) for row in sections["$Gene"][1]] != BASE_GENES:
            raise AssertionError("plot triple $Gene rows mismatch")

    suite.add_positive(
        "plot_triple_positive",
        "plot_positive",
        None,
        [
            "--bfile", fixtures["ref"],
            "--gwas-summary", fixtures["gwas"],
            "--beqtl-summary", besds["base_sparse"],
            "--beqtl-summary", besds["base_dense"],
            "--plot", "--probe", "P1", "--probe-wind", "200",
            "--gene-list", fixtures["genes"],
            "--heidi-min-m", "2",
            "--out", "triple",
        ],
        verify_plot_triple,
        ["plot/triple.P1.txt"],
    )

    def verify_smr(cwd, output):
        rows = read_rows(Path(cwd) / "res.smr")
        expected_header = [
            "probeID", "ProbeChr", "Gene", "Probe_bp", "topSNP", "topSNP_chr",
            "topSNP_bp", "A1", "A2", "Freq", "b_GWAS", "se_GWAS", "p_GWAS",
            "b_eQTL", "se_eQTL", "p_eQTL", "b_SMR", "se_SMR", "p_SMR",
            "p_HEIDI", "nsnp_HEIDI",
        ]
        if not rows or rows[0] != expected_header:
            raise AssertionError(f"SMR header mismatch: {rows[:1]}")
        if len(rows) != 3:
            raise AssertionError(f"SMR row count {len(rows) - 1} != 2")
        probe_by_id = {probe["id"]: probe for probe in BASE_PROBES}
        snp_by_id = {snp["id"]: snp for snp in BASE_SNPS}
        gwas_by_id = {gwas["id"]: gwas for gwas in BASE_GWAS}
        for row in rows[1:]:
            probe_id = row[0]
            probe = probe_by_id[probe_id]
            top_id = row[4]
            snp = snp_by_id[top_id]
            if (
                row[1] != probe["chr"]
                or row[2] != probe["gene"]
                or row[3] != probe["bp"]
                or row[5] != snp["chr"]
                or row[6] != snp["bp"]
                or row[7] != snp["a1"]
                or row[8] != snp["a2"]
            ):
                raise AssertionError(f"SMR metadata mismatch: {row}")
            # Top eQTL SNP is the largest |beta/se| among the probe's cells.
            beta_e, se_e = BASE_CELLS[(probe_id, top_id)]
            for snp_id in ("rs1", "rs2"):
                candidate_beta, candidate_se = BASE_CELLS[(probe_id, snp_id)]
                if abs(candidate_beta / candidate_se) > abs(beta_e / se_e):
                    raise AssertionError(f"SMR top SNP choice wrong for {probe_id}: {top_id}")
            gwas = gwas_by_id[top_id]
            beta_g, se_g = gwas["b"], gwas["se"]
            b_smr = beta_g / beta_e
            se_smr = math.sqrt(
                (se_g * se_g * beta_e * beta_e + se_e * se_e * beta_g * beta_g)
                / (beta_e ** 4)
            )
            assert_close(row[10], beta_g, f"SMR b_GWAS {probe_id}", rel_tol=1e-5, abs_tol=1e-6)
            assert_close(row[11], se_g, f"SMR se_GWAS {probe_id}", rel_tol=1e-5, abs_tol=1e-6)
            assert_close(row[13], beta_e, f"SMR b_eQTL {probe_id}", rel_tol=1e-5, abs_tol=1e-6)
            assert_close(row[14], se_e, f"SMR se_eQTL {probe_id}", rel_tol=1e-5, abs_tol=1e-6)
            assert_close(row[16], b_smr, f"SMR b_SMR {probe_id}", rel_tol=1e-4, abs_tol=1e-5)
            assert_close(row[17], se_smr, f"SMR se_SMR {probe_id}", rel_tol=1e-4, abs_tol=1e-5)
            if row[19] != "NA" and not (0.0 <= float(row[19]) <= 1.0):
                raise AssertionError(f"SMR p_HEIDI out of range: {row}")

    suite.add_positive(
        "smr_positive",
        "smr_positive",
        None,
        [
            "--bfile", fixtures["ref"],
            "--gwas-summary", fixtures["gwas"],
            "--beqtl-summary", besds["base_sparse"],
            "--smr", "--heidi-min-m", "2", "--out", "res",
        ],
        verify_smr,
        ["res.smr"],
    )

    suite.add_positive(
        "smr_bld_positive",
        "smr_positive",
        None,
        [
            "--bld", fixtures["bld"],
            "--gwas-summary", fixtures["gwas"],
            "--beqtl-summary", besds["base_sparse"],
            "--smr", "--heidi-min-m", "2", "--out", "res",
        ],
        verify_smr,
        ["res.smr"],
    )

    def verify_trans(cwd, output):
        rows = read_rows(Path(cwd) / "res.smr")
        expected_header = [
            "probeID", "ProbeChr", "Gene", "Probe_bp", "trans_chr",
            "trans_leftBound", "trans_rightBound", "topSNP", "topSNP_chr",
            "topSNP_bp", "A1", "A2", "Freq", "b_GWAS", "se_GWAS", "p_GWAS",
            "b_eQTL", "se_eQTL", "p_eQTL", "b_SMR", "se_SMR", "p_SMR",
            "p_HEIDI", "nsnp_HEIDI",
        ]
        if not rows or rows[0] != expected_header:
            raise AssertionError(f"trans SMR header mismatch: {rows[:1]}")
        if len(rows) != 3 or {row[0] for row in rows[1:]} != {"PT", "PT2"}:
            raise AssertionError(f"trans SMR rows mismatch: {rows}")
        for row in rows[1:]:
            probe_id = row[0]
            if (
                row[1] != "1"
                or row[4] != "2"
                or row[7] != "rsT"
                or row[8] != "2"
                or row[9] != "5000"
                or row[10] != "A"
                or row[11] != "G"
            ):
                raise AssertionError(f"trans SMR metadata mismatch: {row}")
            beta_e, se_e = TRANS_CELLS[(probe_id, "rsT")]
            beta_g, se_g = 0.60, 0.06
            b_smr = beta_g / beta_e
            se_smr = math.sqrt(
                (se_g * se_g * beta_e * beta_e + se_e * se_e * beta_g * beta_g)
                / (beta_e ** 4)
            )
            assert_close(row[13], beta_g, f"trans b_GWAS {probe_id}", rel_tol=1e-5, abs_tol=1e-6)
            assert_close(row[16], beta_e, f"trans b_eQTL {probe_id}", rel_tol=1e-5, abs_tol=1e-6)
            assert_close(row[19], b_smr, f"trans b_SMR {probe_id}", rel_tol=1e-4, abs_tol=1e-5)
            assert_close(row[20], se_smr, f"trans se_SMR {probe_id}", rel_tol=1e-4, abs_tol=1e-5)
            if row[22] != "NA" or row[23] != "NA":
                raise AssertionError(f"trans --heidi-off expected NA HEIDI columns: {row}")

    suite.add_positive(
        "smr_trans_positive",
        "smr_positive",
        None,
        [
            "--bfile", fixtures["trans_ref"],
            "--gwas-summary", fixtures["trans_gwas"],
            "--beqtl-summary", besds["trans_sparse"],
            "--smr", "--trans", "--heidi-off", "--out", "res",
        ],
        verify_trans,
        ["res.smr"],
    )

    suite.add_positive(
        "smr_trans_dense_heidi_off_positive",
        "smr_positive",
        None,
        [
            "--bfile", fixtures["trans_ref"],
            "--gwas-summary", fixtures["trans_gwas"],
            "--beqtl-summary", besds["trans_dense"],
            "--smr", "--trans", "--heidi-off", "--out", "res",
        ],
        verify_trans,
        ["res.smr"],
        reference_ok=False,
    )

    def verify_e2e(cwd, output):
        rows = read_rows(Path(cwd) / "res.smr")
        expected_header = [
            "Expo_ID", "Expo_Chr", "Expo_Gene", "Expo_bp", "Outco_ID",
            "Outco_Chr", "Outco_Gene", "Outco_bp", "topSNP", "topSNP_chr",
            "topSNP_bp", "A1", "A2", "Freq", "b_Outco", "se_Outco", "p_Outco",
            "b_Expo", "se_Expo", "p_Expo", "b_SMR", "se_SMR", "p_SMR",
            "p_HEIDI", "nsnp_HEIDI",
        ]
        if not rows or rows[0] != expected_header:
            raise AssertionError(f"e2e SMR header mismatch: {rows[:1]}")
        expected_pairs = {("P1", "P1"), ("P1", "P2"), ("P2", "P1"), ("P2", "P2")}
        seen = set()
        probe_by_id = {probe["id"]: probe for probe in BASE_PROBES}
        for row in rows[1:]:
            key = (row[0], row[4])
            if key not in expected_pairs or key in seen:
                raise AssertionError(f"e2e unexpected/duplicate pair {key}")
            seen.add(key)
            top_id = row[8]
            if top_id != "rs2":
                raise AssertionError(f"e2e unexpected top SNP {top_id} for {key}")
            expo = probe_by_id[key[0]]
            outco = probe_by_id[key[1]]
            snp = BASE_SNPS[1]
            if (
                row[1] != expo["chr"]
                or row[2] != expo["gene"]
                or row[3] != expo["bp"]
                or row[5] != outco["chr"]
                or row[6] != outco["gene"]
                or row[7] != outco["bp"]
                or row[9] != snp["chr"]
                or row[10] != snp["bp"]
                or row[11] != snp["a1"]
                or row[12] != snp["a2"]
            ):
                raise AssertionError(f"e2e metadata mismatch {row}")
            beta_out, se_out = BASE_CELLS[(key[1], top_id)]
            beta_exp, se_exp = BASE_CELLS[(key[0], top_id)]
            assert_close(row[14], beta_out, f"e2e b_Outco {key}", rel_tol=1e-5, abs_tol=1e-6)
            assert_close(row[15], se_out, f"e2e se_Outco {key}", rel_tol=1e-5, abs_tol=1e-6)
            assert_close(row[17], beta_exp, f"e2e b_Expo {key}", rel_tol=1e-5, abs_tol=1e-6)
            assert_close(row[18], se_exp, f"e2e se_Expo {key}", rel_tol=1e-5, abs_tol=1e-6)
            assert_close(row[20], beta_out / beta_exp, f"e2e b_SMR {key}", rel_tol=1e-4, abs_tol=1e-5)
        if seen != expected_pairs:
            raise AssertionError(f"e2e missing pairs: {expected_pairs - seen}")

    suite.add_positive(
        "smr_e2e_positive",
        "smr_positive",
        None,
        [
            "--bfile", fixtures["ref"],
            "--gwas-summary", fixtures["gwas"],
            "--beqtl-summary", besds["base_sparse"],
            "--beqtl-summary", besds["base_dense"],
            "--smr", "--heidi-min-m", "2", "--out", "res",
        ],
        verify_e2e,
        ["res.smr"],
    )

    def verify_filter_null(cwd, output):
        expected_snps = BASE_SNPS
        expected_probes = [
            {"chr": "1", "id": "P1", "bp": "1550", "gene": "GENE1", "orien": "+"},
        ]
        expected_cells = {("P1", "rs1"): (0.40, 0.05), ("P1", "rs2"): (-0.60, 0.06)}
        verify_besd_against(
            Path(cwd) / "out",
            DENSE_FILE_TYPE_3,
            expected_snps,
            expected_probes,
            expected_cells,
        )
        log = Path(cwd) / "chr1.nullprobes.log"
        if not log.is_file() or log.read_text(encoding="utf-8") != "PN\n":
            raise AssertionError(f"filter_probe_null positive log mismatch: {log.read_text() if log.exists() else 'missing'}")

    suite.add_positive(
        "filter_probe_null_positive",
        "filter_positive",
        None,
        ["--beqtl-summary", besds["null_dense"], "--make-besd-dense", "--out", "out"],
        verify_filter_null,
        ["out.besd", "out.esi", "out.epi", "chr1.nullprobes.log"],
    )

    suite.run_positive_suite()

    # ------------------------------------------------------------------
    # Negative scenarios
    # ------------------------------------------------------------------
    neg_root = suite.candidate_root / "negative"

    # Qfile input validation errors.
    qfile_cases = [
        (
            "qfile_missing_file",
            ["--qfile", input_dir / "absent.qfile", "--make-besd", "--out", "out"],
            ["ERROR: Can't open file", "absent.qfile"],
        ),
        (
            "qfile_empty_file",
            ["--qfile", qdir / "empty.qfile", "--make-besd", "--out", "out"],
            ["ERROR: the first row of the file", "empty.qfile", "is empty."],
        ),
        (
            "qfile_wrong_header",
            ["--qfile", qdir / "wrong_header.qfile", "--make-besd", "--out", "out"],
            ['headers of query file should start with "SNP".'],
        ),
        (
            "qfile_old_13_column_header",
            ["--qfile", qdir / "old13.qfile", "--make-besd", "--out", "out"],
            ["input file could be in the old Query format"],
        ),
        (
            "qfile_short_row",
            ["--qfile", qdir / "short_columns.qfile", "--make-besd", "--out", "out"],
            ["number of columns is incorrect in row 5."],
        ),
        (
            "qfile_blank_data_line",
            ["--qfile", qdir / "blank_data_line.qfile", "--make-besd", "--out", "out"],
            ["number of columns is incorrect in row 3."],
        ),
        (
            "qfile_na_snp_name",
            ["--qfile", qdir / "na_snp.qfile", "--make-besd", "--out", "out"],
            ['ERROR: SNP name is "NA".'],
        ),
        (
            "qfile_na_snp_chr",
            ["--qfile", qdir / "na_chr.qfile", "--make-besd", "--out", "out"],
            ['ERROR: chromosome infomation of SNP is "NA".'],
        ),
        (
            "qfile_na_probe_name",
            ["--qfile", qdir / "na_probe.qfile", "--make-besd", "--out", "out"],
            ["ERROR: Probe name is missing."],
        ),
        (
            "qfile_na_probe_chr",
            ["--qfile", qdir / "na_probe_chr.qfile", "--make-besd", "--out", "out"],
            ['ERROR: chromosome infomation of probe is "NA".'],
        ),
        (
            "qfile_na_snp_bp",
            ["--qfile", qdir / "na_snp_bp.qfile", "--make-besd", "--out", "out"],
            ['ERROR: SNP position is "NA".'],
        ),
        (
            "qfile_na_probe_bp",
            ["--qfile", qdir / "na_probe_bp.qfile", "--make-besd", "--out", "out"],
            ['ERROR: probe position is "NA".'],
        ),
        (
            "qfile_bad_frequency",
            ["--qfile", qdir / "bad_freq.qfile", "--make-besd", "--out", "out"],
            ["ERROR: Allele frequency should be between 0 and 1"],
        ),
        (
            "qfile_negative_pvalue",
            ["--qfile", qdir / "negative_p.qfile", "--make-besd", "--out", "out"],
            ["ERROR: p-value should be positive"],
        ),
        (
            "qfile_duplicate_snp_probe_record",
            ["--qfile", qdir / "duplicate_pair.qfile", "--make-besd", "--out", "out"],
            ["ERROR: duplicated records found for the SNP rs1 and the probe P1."],
        ),
        (
            "qfile_snp_different_chromosome",
            ["--qfile", qdir / "snp_diff_chr.qfile", "--make-besd", "--out", "out"],
            ["ERROR: the same SNP ID rs1 on different chromosomes"],
        ),
        (
            "qfile_snp_multiple_positions",
            ["--qfile", qdir / "snp_diff_bp.qfile", "--make-besd", "--out", "out"],
            ["ERROR: multiple positions found for the same SNP rs1 on Chromosome 1"],
        ),
        (
            "qfile_inconsistent_snp_alleles",
            ["--qfile", qdir / "snp_bad_allele.qfile", "--make-besd", "--out", "out"],
            ["ERROR: inconsistent alleles for the SNP rs1"],
        ),
        (
            "qfile_probe_different_chromosome",
            ["--qfile", qdir / "probe_diff_chr.qfile", "--make-besd", "--out", "out"],
            ["ERROR: the same probe ID P1 found on differentchromosomes."],
        ),
        (
            "qfile_probe_multiple_positions",
            ["--qfile", qdir / "probe_diff_bp.qfile", "--make-besd", "--out", "out"],
            ["ERROR: multiple possions found for the sameprobe P1."],
        ),
    ]
    for name, args, diagnostics in qfile_cases:
        suite.run_negative(name, "qfile_negative", neg_root / name, args, diagnostics)

    # Invalid format flags combined with --qfile.
    suite.run_negative(
        "qfile_with_text_format_flag",
        "format_negative",
        neg_root / "qfile_with_text_format_flag",
        ["--qfile", fixtures["base_qfile"], "--smr-format", "--make-besd", "--out", "out"],
        ["Error: please input eQTL file list by the flag --eqtl-flist."],
    )
    suite.run_negative(
        "qfile_with_conflicting_format_flags",
        "format_negative",
        neg_root / "qfile_with_conflicting_format_flags",
        [
            "--qfile", fixtures["base_qfile"], "--eqtl-flist", fixtures["flist_high"],
            "--gemma-format", "--smr-format", "--make-besd", "--out", "out",
        ],
        ["Only one flag can be specified."],
    )
    suite.run_negative(
        "text_make_besd_conflicting_format_flags",
        "format_negative",
        neg_root / "text_make_besd_conflicting_format_flags",
        [
            "--eqtl-flist", fixtures["flist_high"], "--gemma-format", "--bolt-assoc-format",
            "--make-besd", "--out", "out",
        ],
        ["Only one flag can be specified."],
    )

    # Qfile output path failures (blocked extension paths and missing parents).
    def add_blocked_qfile(name, flag, blocked_ext, diagnostics):
        cwd = neg_root / name
        block_as_directory(cwd / f"out{blocked_ext}")
        suite.run_negative(
            name,
            "qfile_output_negative",
            cwd,
            ["--qfile", fixtures["base_qfile"], flag, "--out", "out"],
            diagnostics,
        )

    add_blocked_qfile(
        "qfile_sparse_epi_blocked", "--make-besd", ".epi",
        ["Error: can not open the EPI file out.epi to save!"],
    )
    add_blocked_qfile(
        "qfile_sparse_esi_blocked", "--make-besd", ".esi",
        ["Error: can not open the ESI file to save!"],
    )
    add_blocked_qfile(
        "qfile_sparse_besd_blocked", "--make-besd", ".besd",
        ["ERROR: failed to open file out.besd."],
    )
    add_blocked_qfile(
        "qfile_sparse_summary_blocked", "--make-besd", ".summary",
        ["Error: Failed to open log file."],
    )
    add_blocked_qfile(
        "qfile_dense_epi_blocked", "--make-besd-dense", ".epi",
        ["Error: can not open the EPI file out.epi to save!"],
    )
    add_blocked_qfile(
        "qfile_dense_esi_blocked", "--make-besd-dense", ".esi",
        ["Error: can not open the ESI file to save!"],
    )
    add_blocked_qfile(
        "qfile_dense_besd_blocked", "--make-besd-dense", ".besd",
        ["ERROR: failed to open file out.besd."],
    )

    lowsparse_blocked = neg_root / "qfile_dense_low_sparsity_besd_blocked"
    block_as_directory(lowsparse_blocked / "out.besd")
    suite.run_negative(
        "qfile_dense_low_sparsity_besd_blocked",
        "qfile_output_negative",
        lowsparse_blocked,
        ["--qfile", fixtures["lowsparse_qfile"], "--make-besd-dense", "--out", "out"],
        ["ERROR: failed to open file out.besd."],
    )
    for name, flag in (
        ("qfile_sparse_missing_parent", "--make-besd"),
        ("qfile_dense_missing_parent", "--make-besd-dense"),
    ):
        cwd = neg_root / name
        cwd.mkdir(parents=True, exist_ok=True)
        suite.run_negative(
            name,
            "qfile_output_negative",
            cwd,
            ["--qfile", fixtures["base_qfile"], flag, "--out", "missing/out"],
            ["Error: can not open the EPI file missing/out.epi to save!"],
        )

    # Text (--eqtl-flist) and fmat writer output failures.
    def add_writer_blocked(name, category, args, blocked_rel, diagnostics):
        cwd = neg_root / name
        block_as_directory(cwd / blocked_rel)
        suite.run_negative(name, category, cwd, args, diagnostics)

    text_high_args = ["--eqtl-flist", fixtures["flist_high"], "--smr-format"]
    text_low_args = ["--eqtl-flist", fixtures["flist_low"], "--smr-format"]
    add_writer_blocked(
        "text_make_besd_epi_blocked", "writer_negative",
        [*text_high_args, "--make-besd", "--out", "out"], "out.epi",
        ["ERROR: can not open the EPI file out.epi to save!"],
    )
    add_writer_blocked(
        "text_make_besd_esi_blocked", "writer_negative",
        [*text_high_args, "--make-besd", "--out", "out"], "out.esi",
        ["ERROR: can not open the ESI file to save!"],
    )
    add_writer_blocked(
        "text_make_besd_sparse_besd_blocked", "writer_negative",
        [*text_high_args, "--make-besd", "--out", "out"], "out.besd",
        ["ERROR: failed to open file out.besd."],
    )
    add_writer_blocked(
        "text_make_besd_sparse_summary_blocked", "writer_negative",
        [*text_high_args, "--make-besd", "--out", "out"], "out.summary",
        ["Error: Failed to open log file."],
    )
    add_writer_blocked(
        "text_make_besd_dense_high_sparsity_besd_blocked", "writer_negative",
        [*text_high_args, "--make-besd-dense", "--out", "out"], "out.besd",
        ["ERROR: failed to open file out.besd."],
    )
    add_writer_blocked(
        "text_make_besd_dense_low_sparsity_besd_blocked", "writer_negative",
        [*text_low_args, "--make-besd-dense", "--out", "out"], "out.besd",
        ["ERROR: failed to open file out.besd."],
    )

    fmat_high_args = ["--eqtl-summary", fixtures["fmat_high"], "--matrix-eqtl-format"]
    fmat_low_args = ["--eqtl-summary", fixtures["fmat_low"], "--matrix-eqtl-format"]
    add_writer_blocked(
        "fmat_make_besd_epi_blocked", "writer_negative",
        [*fmat_high_args, "--make-besd", "--out", "out"], "out.epi",
        ["Error: can not open the EPI file out.epi to save!"],
    )
    add_writer_blocked(
        "fmat_make_besd_esi_blocked", "writer_negative",
        [*fmat_high_args, "--make-besd", "--out", "out"], "out.esi",
        ["Error: can not open the ESI file to save!"],
    )
    add_writer_blocked(
        "fmat_make_besd_dense_besd_blocked", "writer_negative",
        [*fmat_high_args, "--make-besd", "--out", "out"], "out.besd",
        ["ERROR: failed to open file out.besd."],
    )
    add_writer_blocked(
        "fmat_make_besd_sparse_besd_blocked", "writer_negative",
        [*fmat_low_args, "--make-besd", "--out", "out"], "out.besd",
        ["ERROR: failed to open file out.besd."],
    )

    add_writer_blocked(
        "full_besd_esi_blocked", "writer_negative",
        ["--beqtl-summary", besds["base_sparse"], "--make-besd-dense", "--out", "out"], "out.esi",
        ["Error: can not open the ESI file out.esi to save!"],
    )
    add_writer_blocked(
        "full_besd_epi_blocked", "writer_negative",
        ["--beqtl-summary", besds["base_sparse"], "--make-besd-dense", "--out", "out"], "out.epi",
        ["Error: can not open the EPI file out.epi to save!"],
    )

    # --update-freq output failures.
    def prepare_update_collision(cwd, block_esi=False, block_log=False):
        copy_triplet(besds["base_sparse"], Path(cwd) / "ds")
        shutil.copy2(fixtures["freq"], Path(cwd) / "freq.txt")
        if block_esi:
            remove_path(Path(cwd) / "ds.esi")
            block_as_directory(Path(cwd) / "ds.esi")
        if block_log:
            block_as_directory(Path(cwd) / "freq.txt.unmatched.snp.list")

    update_esi_cwd = neg_root / "update_freq_esi_blocked"
    prepare_update_collision(update_esi_cwd, block_esi=True)
    suite.run_negative(
        "update_freq_esi_blocked",
        "update_query_recode_negative",
        update_esi_cwd,
        ["--beqtl-summary", "ds", "--update-freq", "freq.txt"],
        ["Error: can not open the ESI file ds.esi to save!"],
    )
    update_log_cwd = neg_root / "update_freq_unmatched_log_blocked"
    prepare_update_collision(update_log_cwd, block_log=True)
    suite.run_negative(
        "update_freq_unmatched_log_blocked",
        "update_query_recode_negative",
        update_log_cwd,
        ["--beqtl-summary", "ds", "--update-freq", "freq.txt"],
        ["Error: Failed to open unmatched SNP log file."],
    )

    # --query output failures (BESD and BLD routes).
    for name, args, blocked_rel, diagnostics in (
        (
            "query_besd_output_blocked",
            ["--beqtl-summary", besds["base_sparse"], "--query", "1", "--out", "qout"],
            "qout.txt",
            ["Error: can not open the file qout.txt to save!"],
        ),
        (
            "query_besd_output_missing_parent",
            ["--beqtl-summary", besds["base_sparse"], "--query", "1", "--out", "missing/qout"],
            None,
            ["Error: can not open the file missing/qout.txt to save!"],
        ),
        (
            "query_bld_output_blocked",
            ["--bld", fixtures["bld"], "--query", "0.5", "--out", "bout"],
            "bout",
            ["Error: Failed to open file bout."],
        ),
        (
            "query_bld_output_missing_parent",
            ["--bld", fixtures["bld"], "--query", "0.5", "--out", "missing/bout"],
            None,
            ["Error: Failed to open file missing/bout."],
        ),
    ):
        cwd = neg_root / name
        if blocked_rel:
            block_as_directory(cwd / blocked_rel)
        else:
            cwd.mkdir(parents=True, exist_ok=True)
        suite.run_negative(name, "update_query_recode_negative", cwd, args, diagnostics)

    # --recode output failures.
    for name, out_prefix, blocked_rel in (
        ("recode_output_blocked", "rawout", "rawout.raw"),
        ("recode_output_missing_parent", "missing/rawout", None),
    ):
        cwd = neg_root / name
        if blocked_rel:
            block_as_directory(cwd / blocked_rel)
        else:
            cwd.mkdir(parents=True, exist_ok=True)
        suite.run_negative(
            name,
            "update_query_recode_negative",
            cwd,
            ["--beqtl-summary", besds["base_sparse"], "--recode", "--out", out_prefix],
            [f"Error: can not open the fam file {out_prefix}.raw to save!"],
        )

    # --plot and descriptive plot outputs.
    plot_base = [
        "--bfile", fixtures["ref"],
        "--gwas-summary", fixtures["gwas"],
        "--beqtl-summary", besds["base_sparse"],
        "--plot", "--probe", "P1", "--probe-wind", "200",
        "--gene-list", fixtures["genes"], "--heidi-min-m", "2",
    ]
    plot_dir_blocked = neg_root / "plot_newheidi_plotdir_blocked"
    block_as_file(plot_dir_blocked / "plot")
    suite.run_negative(
        "plot_newheidi_plotdir_blocked",
        "plot_negative",
        plot_dir_blocked,
        [*plot_base, "--out", "plotout"],
        ["Open error ./plot/plotout.P1.txt"],
    )
    plot_target_blocked = neg_root / "plot_newheidi_target_blocked"
    block_as_directory(plot_target_blocked / "plot" / "plotout.P1.txt")
    suite.run_negative(
        "plot_newheidi_target_blocked",
        "plot_negative",
        plot_target_blocked,
        [*plot_base, "--out", "plotout"],
        ["Open error ./plot/plotout.P1.txt"],
    )
    plot_missing_parent = neg_root / "plot_newheidi_missing_parent"
    plot_missing_parent.mkdir(parents=True, exist_ok=True)
    suite.run_negative(
        "plot_newheidi_missing_parent",
        "plot_negative",
        plot_missing_parent,
        [*plot_base, "--disable-freq-ck", "--out", "absent/plotout"],
        ["Open error absent/plot/plotout.P1.txt"],
    )

    plot_write = neg_root / "plot_newheidi_write_failure"
    if not skip_dev_full_scenario("plot_newheidi_write_failure"):
        symlink_to_full(plot_write / "plot" / "plotout.P1.txt")
        long_plot_base = [
            "--bfile", fixtures["ref"],
            "--gwas-summary", fixtures["gwas"],
            "--beqtl-summary", besds["long_sparse"],
            "--plot", "--probe", "P1", "--probe-wind", "200",
            "--gene-list", fixtures["genes"], "--heidi-min-m", "2",
        ]
        suite.run_negative(
            "plot_newheidi_write_failure",
            "plot_negative",
            plot_write,
            [*long_plot_base, "--out", "plotout"],
            ["ERROR: in writing file ./plot/plotout.P1.txt ."],
        )
    else:
        suite.skipped_write_failures.append("plot_newheidi_write_failure")

    triple_base = [
        "--bfile", fixtures["ref"],
        "--gwas-summary", fixtures["gwas"],
        "--beqtl-summary", besds["base_sparse"],
        "--beqtl-summary", besds["base_dense"],
        "--plot", "--probe", "P1", "--probe-wind", "200",
        "--gene-list", fixtures["genes"], "--heidi-min-m", "2",
    ]
    triple_open = neg_root / "plot_triple_open_blocked"
    block_as_file(triple_open / "plot")
    suite.run_negative(
        "plot_triple_open_blocked",
        "plot_negative",
        triple_open,
        [*triple_base, "--out", "triple"],
        ["Open error ./plot/triple.P1.txt"],
    )
    triple_missing_parent = neg_root / "plot_triple_missing_parent"
    triple_missing_parent.mkdir(parents=True, exist_ok=True)
    suite.run_negative(
        "plot_triple_missing_parent",
        "plot_negative",
        triple_missing_parent,
        [*triple_base, "--disable-freq-ck", "--out", "absent/triple"],
        ["Open error absent/plot/triple.P1.txt"],
    )
    triple_write = neg_root / "plot_triple_write_failure"
    if not skip_dev_full_scenario("plot_triple_write_failure"):
        symlink_to_full(triple_write / "plot" / "triple.P1.txt")
        long_triple_base = [
            "--bfile", fixtures["ref"],
            "--gwas-summary", fixtures["gwas"],
            "--beqtl-summary", besds["long_sparse"],
            "--beqtl-summary", besds["long_dense"],
            "--plot", "--probe", "P1", "--probe-wind", "200",
            "--gene-list", fixtures["genes"], "--heidi-min-m", "2",
        ]
        suite.run_negative(
            "plot_triple_write_failure",
            "plot_negative",
            triple_write,
            [*long_triple_base, "--out", "triple"],
            ["ERROR: in writing file ./plot/triple.P1.txt ."],
        )
    else:
        suite.skipped_write_failures.append("plot_triple_write_failure")

    for name, flag, suffix, blocked_file in (
        ("descriptive_cis_output_blocked", "--descriptive-cis", ".cis.summary.txt", "cis.cis.summary.txt"),
        ("descriptive_trans_output_blocked", "--descriptive-trans", ".trans.summary.txt", "trans.trans.summary.txt"),
    ):
        cwd = neg_root / name
        block_as_directory(cwd / blocked_file)
        suite.run_negative(
            name,
            "plot_negative",
            cwd,
            ["--beqtl-summary", besds["base_sparse"], flag, "--out", "cis" if "cis" in name else "trans"],
            [f"Error: can not open the file {'cis' if 'cis' in name else 'trans'}{suffix} to save!"],
        )

    # Frequency-check log opening failures in SMR and SMR-e2e routes.
    freq_cases = [
        (
            "freq_check_binfo_log_blocked",
            [
                "--bfile", fixtures["ref"],
                "--gwas-summary", fixtures["gwas"],
                "--beqtl-summary", besds["base_sparse"],
                "--smr", "--out", "res",
            ],
        ),
        (
            "freq_check_gwas_log_blocked",
            [
                "--heidi-off",
                "--gwas-summary", fixtures["gwas"],
                "--beqtl-summary", besds["base_sparse"],
                "--smr", "--out", "res",
            ],
        ),
        (
            "freq_check_e2e_binfo_log_blocked",
            [
                "--bfile", fixtures["ref"],
                "--gwas-summary", fixtures["gwas"],
                "--beqtl-summary", besds["base_sparse"],
                "--beqtl-summary", besds["base_dense"],
                "--smr", "--heidi-min-m", "2", "--out", "res",
            ],
        ),
        (
            "freq_check_e2e_heidi_log_blocked",
            [
                "--heidi-off",
                "--gwas-summary", fixtures["gwas"],
                "--beqtl-summary", besds["base_sparse"],
                "--beqtl-summary", besds["base_dense"],
                "--smr", "--out", "res",
            ],
        ),
    ]
    for name, args in freq_cases:
        cwd = neg_root / name
        block_as_directory(cwd / "res.snp_failed_freq_ck.list")
        suite.run_negative(
            name,
            "freq_check_negative",
            cwd,
            args,
            ["Error: Failed to open file res.snp_failed_freq_ck.list."],
        )

    # filter_probe_null log open failure.
    null_blocked = neg_root / "filter_probe_null_log_blocked"
    block_as_directory(null_blocked / "chr1.nullprobes.log")
    suite.run_negative(
        "filter_probe_null_log_blocked",
        "freq_check_negative",
        null_blocked,
        ["--beqtl-summary", besds["null_dense"], "--make-besd-dense", "--out", "out"],
        ["Error: Failed to open null probe log file."],
    )

    # SMR (bInfo / BLD / trans / e2e) output open and write failures.
    smr_base = [
        "--bfile", fixtures["ref"],
        "--gwas-summary", fixtures["gwas"],
        "--beqtl-summary", besds["base_sparse"],
        "--smr", "--heidi-min-m", "2",
    ]
    smr_long_base = [
        "--bfile", fixtures["ref"],
        "--gwas-summary", fixtures["gwas"],
        "--beqtl-summary", besds["long_sparse"],
        "--smr", "--heidi-min-m", "2",
    ]
    for name, cwd, args, diagnostics, pty_mode in (
        (
            "smr_output_open_blocked",
            neg_root / "smr_output_open_blocked",
            [*smr_base, "--out", "res"],
            ["ERROR: open error res.smr"],
            False,
        ),
        (
            "smr_output_prefix_missing_parent",
            neg_root / "smr_output_prefix_missing_parent",
            [*smr_base, "--disable-freq-ck", "--out", "absent/res"],
            ["ERROR: open error absent/res.smr"],
            False,
        ),
        (
            "smr_output_write_failure_heidi_off",
            neg_root / "smr_output_write_failure_heidi_off",
            [*smr_long_base, "--heidi-off", "--out", "res"],
            ["ERROR: in writing file res.smr ."],
            False,
        ),
        (
            "smr_output_write_failure_heidi",
            neg_root / "smr_output_write_failure_heidi",
            [*smr_long_base, "--out", "res"],
            ["ERROR: in writing file res.smr ."],
            False,
        ),
        (
            "smr_bld_output_open_blocked",
            neg_root / "smr_bld_output_open_blocked",
            [
                "--bld", fixtures["bld"],
                "--gwas-summary", fixtures["gwas"],
                "--beqtl-summary", besds["base_sparse"],
                "--smr", "--out", "res",
            ],
            ["ERROR: open error res.smr"],
            False,
        ),
        (
            "smr_bld_output_write_failure_heidi_off",
            neg_root / "smr_bld_output_write_failure_heidi_off",
            [
                "--bld", fixtures["bld"],
                "--gwas-summary", fixtures["gwas"],
                "--beqtl-summary", besds["long_sparse"],
                "--smr", "--heidi-off", "--out", "res",
            ],
            ["ERROR: in writing file res.smr ."],
            False,
        ),
        (
            "smr_bld_output_write_failure_heidi",
            neg_root / "smr_bld_output_write_failure_heidi",
            [
                "--bld", fixtures["bld"],
                "--gwas-summary", fixtures["gwas"],
                "--beqtl-summary", besds["long_sparse"],
                "--smr", "--out", "res",
            ],
            ["ERROR: in writing file res.smr ."],
            False,
        ),
        (
            "smr_trans_output_open_blocked",
            neg_root / "smr_trans_output_open_blocked",
            [
                "--bfile", fixtures["trans_ref"],
                "--gwas-summary", fixtures["trans_gwas"],
                "--beqtl-summary", besds["trans_sparse"],
                "--smr", "--trans", "--heidi-off", "--out", "trans",
            ],
            ["ERROR: open error trans.smr"],
            False,
        ),
        (
            "smr_trans_output_prefix_missing_parent",
            neg_root / "smr_trans_output_prefix_missing_parent",
            [
                "--bfile", fixtures["trans_ref"],
                "--gwas-summary", fixtures["trans_gwas"],
                "--beqtl-summary", besds["trans_sparse"],
                "--smr", "--trans", "--heidi-off", "--disable-freq-ck", "--out", "absent/trans",
            ],
            ["ERROR: open error absent/trans.smr"],
            False,
        ),
        (
            "smr_trans_output_write_failure_heidi_off",
            neg_root / "smr_trans_output_write_failure_heidi_off",
            [
                "--bfile", fixtures["trans_ref"],
                "--gwas-summary", fixtures["trans_gwas"],
                "--beqtl-summary", besds["trans_long_sparse"],
                "--smr", "--trans", "--heidi-off", "--out", "res",
            ],
            ["ERROR: in writing file res.smr ."],
            False,
        ),
        (
            "smr_trans_output_write_failure_heidi",
            neg_root / "smr_trans_output_write_failure_heidi",
            [
                "--bfile", fixtures["trans_ref"],
                "--gwas-summary", fixtures["trans_gwas"],
                "--beqtl-summary", besds["trans_long_sparse"],
                "--smr", "--trans", "--out", "res",
            ],
            ["ERROR: in writing file res.smr ."],
            False,
        ),
        (
            "smr_e2e_output_open_blocked",
            neg_root / "smr_e2e_output_open_blocked",
            [
                "--bfile", fixtures["ref"],
                "--gwas-summary", fixtures["gwas"],
                "--beqtl-summary", besds["base_sparse"],
                "--beqtl-summary", besds["base_dense"],
                "--smr", "--heidi-min-m", "2", "--out", "res",
            ],
            ["ERROR: open error res.smr"],
            False,
        ),
        (
            "smr_e2e_output_prefix_missing_parent",
            neg_root / "smr_e2e_output_prefix_missing_parent",
            [
                "--bfile", fixtures["ref"],
                "--gwas-summary", fixtures["gwas"],
                "--beqtl-summary", besds["base_sparse"],
                "--beqtl-summary", besds["base_dense"],
                "--smr", "--heidi-min-m", "2", "--disable-freq-ck", "--out", "absent/res",
            ],
            ["ERROR: open error absent/res.smr"],
            False,
        ),
        (
            "smr_e2e_output_write_failure",
            neg_root / "smr_e2e_output_write_failure",
            [
                "--bfile", fixtures["ref"],
                "--gwas-summary", fixtures["gwas"],
                "--beqtl-summary", besds["long_sparse"],
                "--beqtl-summary", besds["long_dense"],
                "--smr", "--heidi-min-m", "2", "--out", "res",
            ],
            ["ERROR: in writing file res.smr ."],
            False,
        ),
    ):
        if name.endswith(("open_blocked",)) or "prefix_missing_parent" in name:
            block_as_directory(cwd / (Path(args[args.index("--out") + 1]).name + ".smr"))
        if "write_failure" in name:
            if skip_dev_full_scenario(name):
                suite.skipped_write_failures.append(name)
                continue
            symlink_to_full(cwd / "res.smr")
        else:
            cwd.mkdir(parents=True, exist_ok=True)
        suite.run_negative(name, "smr_output_negative", cwd, args, diagnostics)

    # ------------------------------------------------------------------
    # Additional regression guards (formerly crashing/silent defects)
    # ------------------------------------------------------------------
    blank_q = write_text(qdir / "blank_header.qfile", raw=b"\n")
    suite.run_negative(
        "qfile_blank_first_line",
        "qfile_negative",
        neg_root / "qfile_blank_first_line",
        ["--qfile", blank_q, "--make-besd", "--out", "out"],
        ["ERROR: the first row of the file", "blank_header.qfile", "is empty."],
    )

    full_cwd = neg_root / "full_besd_besd_blocked"
    block_as_directory(full_cwd / "out.besd")
    suite.run_negative(
        "full_besd_besd_blocked",
        "writer_negative",
        full_cwd,
        ["--beqtl-summary", besds["base_sparse"], "--make-besd-dense", "--out", "out"],
        ["Error: can not open the BESD file", "out.besd", "to save!"],
    )

    # ------------------------------------------------------------------
    # Report
    # ------------------------------------------------------------------
    total = suite.positive_count + suite.negative_count
    categories = {}
    for (category, positive), count in suite.categories.items():
        label = f"{category} ({'positive' if positive else 'negative'})"
        categories[label] = count
    print(
        f"Qfile/output regression passed: {total} scenarios "
        f"({suite.positive_count} positive, {suite.negative_count} negative) in "
        f"{len(categories)} categories."
    )
    for label in sorted(categories):
        print(f"  - {label}: {categories[label]}")
    if suite.skipped_write_failures:
        print(
            f"Skipped {len(suite.skipped_write_failures)} write-failure scenarios: "
            "/dev/full is not available on this platform"
        )
    if opts.reference:
        compatible_count = sum(1 for spec in suite.positive_specs if spec["reference_ok"])
        print(
            f"Reference byte comparisons matched for {compatible_count} compatible positive scenarios "
            f"({suite.reference_artifact_count} artifacts)."
        )
    else:
        print("Reference byte comparison skipped (no --reference / SMR_REFERENCE_BINARY given).")


if __name__ == "__main__":
    main()
