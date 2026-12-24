#!/usr/bin/env python3
"""Focused positive/negative regression for seven remaining SMR CLI options.

Covered flags:
  --heidi-min-m, --set-list, --mecs, --nmecs (positive routes; parser negatives
  live in run_cli_contract_regression.py), --enable-gwas-comments, --est-n,
  and --opt-selection.

Usage:
  python3 tests/run_remaining_regression.py --smr build/Release/smr \
      --work-dir /tmp/opencode/smr-remaining-regression \
      [--reference /path/to/reference/smr]

Suggested CTest registration name: regression.remaining (this script is not
wired into tests/CMakeLists.txt or tests/cli_capability_ledger.json by itself).
LEDGER_CASES_BY_FLAG below lists exact (scenario, kind) pairs for the ledger;
every scenario name is also passed as a string literal in main()/run_suite.

Route and contract notes verified against src/SMR.cpp and the implementations:
* --heidi-min-m is m_hetero for --smr. Boundary checks use each probe's baseline
  HEIDI nsnp: at m == min_nsnp probes at min_nsnp still run HEIDI; at m == min+1
  exactly those probes report p_HEIDI=NA, nsnp_HEIDI=NA while SMR estimates and
  probes with larger nsnp stay unchanged. Also exercised with --heidi-mtd 0.
* --set-list is read by sbat_read_snpset (whitespace tokens "<probe> <snp>... END").
  Each set name must be a probe ID present in the BESD (not merely a gene symbol);
  SNPs not in the LD reference or outside the BESD are ignored. It is only passed
  on --smr-multi routes. Outputs checked: .msmr, .snps4msmr.list and the empty
  .prbregion4msmr.list written by the set-list branch. With --ld-multi-snp 1 the
  multi-SNP LD-pruning cutoff is skipped so the SNP-list blocks equal the exact
  set SNPs passing the p_SMR threshold in input set order.
* --mecs sets metaflg=true and meta_mtd=1 and consumes --besd-flist through the
  meta() route. --nmecs sets the minimum number of null common SNP pairs for
  cohort-correlation estimation; --pmecs sets the upper-tail chi-square(1) p
  cutoff used to define null SNPs; --cis-wind bounds each probe's cis SNPs.
  Successful probes are checked with an independent 2x2 precision-matrix MeCS
  oracle (including pcc Pearson correlation and inverse_V's 1e-6 eigenvalue
  floor). Probes failing MeCS correlation estimation are listed in
  .nmecs<nmecs>.probe.list and currently fall through to writing cohort-slot-0
  raw cells (explicitly characterized, not silently treated as meta results).
  Non-invertible probes are listed in .non-invertible.probe.list, and allele-
  incompatible SNPs are listed in failed.snp.list. Every output BESD is also
  queried with --query 1 and cross-checked via validate_besd.
* --enable-gwas-comments is forwarded on the --smr-multi (multi_v1) route, not
  plain --smr. Comment lines must start with '#' in column 1 after the header.
* --est-n is order-sensitive because parse_options() mutates shared options:
  --besd-flist sets combineFlg=true whereas --est-n sets combineFlg=false and
  est_effe_spl_size_flg=true. smr_flag defaults to true, so --trans (setting
  smr_trans_flag=true) is required to pass the `smr_flag && !smr_trans_flag`
  branch and reach `est_effe_spl_size_flg`. Therefore
  `--besd-flist list --est-n --trans` runs est_effect_splsize, which always
  writes fixed file `tst.top.bse.txt` in the working directory (ignoring --out)
  and prints the estimated N. Reversing to `--est-n --besd-flist list --trans`
  leaves combineFlg=true and routes to combineBesd instead (checked).
* --opt-selection replaces default max|z_e| instrument choice with
  max_zsmr_id (maximizing z_e^2*z_y^2/(z_e^2+z_y^2) among eQTL candidates with
  p_eQTL <= p_smr). Fixture has distinct max|z_e| and max-zSMR SNPs, plus a
  --peqtl-smr threshold combination that removes the opt target from candidates.

With --reference (or SMR_REFERENCE_BINARY), every positive scenario runs on both
binaries in fresh sibling directories with identical argv, checks both against
the same oracle, and compares complete file sets and file bytes (artifact diff).
Negative scenarios run on --smr only. No production files are modified.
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

from run_data_management_regression import write_dense_besd, write_sparse_besd  # noqa: E402
from run_regression import (  # noqa: E402
    DENSE_FILE_TYPE_3,
    GENERATOR,
    SPARSE_FILE_TYPE_3,
    assert_close,
    normal_p,
    read_besd,
    read_epi,
    read_esi,
    read_table,
    run_command,
    validate_besd,
    validate_smr,
)

# Scenario/kind pairs that can be mirrored into tests/cli_capability_ledger.json
# with ctest="regression.remaining". Kept in sync and verified in main().
LEDGER_CASES_BY_FLAG = {
    "--heidi-min-m": [
        ("heidi_min_m_boundary_at_nsnp", "positive"),
        ("heidi_min_m_above_max_all_na", "positive"),
        ("heidi_min_m_legacy_heidi_boundary", "positive"),
    ],
    "--set-list": [
        ("set_list_explicit_snp_sets", "positive"),
        ("set_list_priority_over_gene_list_and_default_ld", "positive"),
    ],
    "--set-wind": [
        ("set_wind_10kb", "positive"),
    ],
    "--mecs": [
        ("mecs_default_nmecs_diagnostics", "positive"),
        ("mecs_nmecs5_exact_correlated_meta", "positive"),
        ("mecs_nmecs_pmecs_combination", "positive"),
        ("mecs_cis_wind_changes_null_pool", "positive"),
        ("mecs_extract_probe_filter", "positive"),
    ],
    "--nmecs": [
        ("mecs_nmecs5_exact_correlated_meta", "positive"),
        ("mecs_nmecs_pmecs_combination", "positive"),
        ("mecs_cis_wind_changes_null_pool", "positive"),
        ("mecs_extract_probe_filter", "positive"),
    ],
    "--enable-gwas-comments": [
        ("enable_gwas_comments_smr_multi", "positive"),
        ("enable_gwas_comments_without_flag_fails", "negative"),
    ],
    "--est-n": [
        ("est_n_besd_flist_est_n_trans", "positive"),
        ("est_n_extract_and_threshold_combination", "positive"),
        ("est_n_two_besd_flist", "positive"),
        ("est_n_single_besd_summary_trans", "positive"),
        ("est_n_order_reversed_routes_to_combine", "positive"),
        ("est_n_without_trans_routes_to_smr", "negative"),
    ],
    "--opt-selection": [
        ("opt_selection_changes_target", "positive"),
        ("opt_selection_without_heidi_off", "positive"),
        ("opt_selection_peqtl_candidate_filter", "positive"),
    ],
    "--ld-upper-limit": [
        ("ld_upper_limit_r2_pruning", "positive"),
    ],
    "--ld-lower-limit": [
        ("ld_lower_limit_r2_pruning", "positive"),
    ],
    "--peqtl-heidi": [
        ("peqtl_heidi_loose_increases_nsnp", "positive"),
    ],
    "--max_num_ld": [
        ("max_num_ld_cap_500_vs_1000", "positive"),
    ],
    "--heidi-skip-thresh": [
        ("heidi_skip_thresh_plain_smr", "positive"),
    ],
    "--heidi-mtd": [
        ("heidi_mtd0_smr_skip_message", "positive"),
    ],
}

REQUIRED_FLAGS = set(LEDGER_CASES_BY_FLAG)

MSM_R_HEADER = [
    "probeID",
    "ProbeChr",
    "Gene",
    "Probe_bp",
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
    "p_SMR_multi",
    "p_HEIDI",
    "nsnp_HEIDI",
]


def f32(value):
    return struct.unpack("=f", struct.pack("=f", float(value)))[0]


def snapshot_files(directory):
    directory = Path(directory)
    return {
        path.relative_to(directory).as_posix(): path.read_bytes()
        for path in sorted(directory.rglob("*"))
        if path.is_file()
    }


def read_strict_table(path, expected_header=None):
    lines = [line for line in Path(path).read_text(encoding="utf-8").splitlines() if line.strip()]
    if not lines:
        raise AssertionError(f"{path}: empty table")
    header = lines[0].split()
    if expected_header is not None and header != expected_header:
        raise AssertionError(f"{path}: header {header} != {expected_header}")
    rows = []
    for lineno, line in enumerate(lines[1:], start=2):
        fields = line.split()
        if len(fields) != len(header):
            raise AssertionError(
                f"{path}: row {lineno} has {len(fields)} fields, expected {len(header)}: {line}"
            )
        rows.append(dict(zip(header, fields)))
    return header, rows


def smr_max_abs_index(values):
    """Index rule of CommFunc::max_abs_id (1e-6 tie window updates to later index)."""
    if not values:
        raise AssertionError("smr_max_abs_index called with empty sequence")
    idx = 0
    cmp_val = abs(values[0])
    for i in range(1, len(values)):
        tmp_val = abs(values[i])
        if cmp_val - tmp_val < 1e-6:
            cmp_val = tmp_val
            idx = i
    return idx


def parse_snps4msmr(path):
    tokens = Path(path).read_text(encoding="utf-8").split()
    blocks = []
    index = 0
    while index < len(tokens):
        probe = tokens[index]
        index += 1
        snps = []
        while index < len(tokens) and tokens[index] != "end":
            snps.append(tokens[index])
            index += 1
        if index >= len(tokens) or tokens[index] != "end":
            raise AssertionError(f"{path}: unterminated SNP set block for {probe}")
        index += 1
        if not snps:
            raise AssertionError(f"{path}: empty SNP block for {probe}")
        blocks.append((probe, snps))
    return blocks


def clean_smr_outputs(prefix):
    for suffix in (".smr", ".snp_failed_freq_ck.list"):
        path = Path(str(prefix) + suffix)
        if path.exists():
            path.unlink()


def read_gwas_se_valid_snps(gwas_path):
    snps = set()
    with open(gwas_path, "r", encoding="utf-8") as handle:
        header = handle.readline().split()
        snp_col = header.index("SNP")
        se_col = header.index("se")
        for line in handle:
            if not line.strip():
                continue
            fields = line.split()
            if float(fields[se_col]) + 9.0 > 1e-6:
                snps.add(fields[snp_col])
    return snps


def make_dosage_pair_r(dosages):
    """Cached Pearson correlation of mean-imputed A1 dosage columns."""
    n_ind = len(dosages[0])
    columns = []
    for row in dosages:
        called = [float(g) for g in row if g is not None]
        mean = sum(called) / len(called)
        columns.append([(float(g) if g is not None else mean) for g in row])
    cache = {}

    def pair_r(i, j):
        if i == j:
            return 1.0
        key = (i, j) if i < j else (j, i)
        if key not in cache:
            ci, cj = columns[key[0]], columns[key[1]]
            mi = sum(ci) / n_ind
            mj = sum(cj) / n_ind
            num = 0.0
            vi = 0.0
            vj = 0.0
            for a, b in zip(ci, cj):
                da, db = a - mi, b - mj
                num += da * db
                vi += da * da
                vj += db * db
            cache[key] = num / math.sqrt(vi * vj)
        return cache[key]

    return pair_r


def rm_cor_sbat_remove_set(r_mat, cutoff):
    """Port of SMR's rm_cor_sbat greedy most-connected-node removal."""
    m = len(r_mat)
    edges = []
    degree = {}
    for i in range(1, m):
        for j in range(i):
            if abs(r_mat[i][j]) > cutoff:
                edges.append((j, i))
    for a, b in edges:
        degree[a] = degree.get(a, 0) + 1
        degree[b] = degree.get(b, 0) + 1
    removed = set()
    for a, b in edges:
        removed.add(a if degree[a] >= degree[b] else b)
    return removed


def heidi_new_survivor_counts(
    besd_data,
    esi,
    epi,
    gwas_snps,
    snp_row_by_id,
    pair_r,
    p_hetero,
    ld_top,
    ld_min,
    cis_wind_kb=2000,
    m_hetero=3,
    max_num_ld=500,
    opt_hetero=20,
):
    """Independent heidi_test_new (--bfile) survivor count per probe.

    Returns nsnp_HEIDI-equivalent survivor counts (None when HEIDI returns NA).
    Also includes the pre-LD z-passing count per probe for cap checks.
    """
    thresh = qchisq_upper_tail_1df(p_hetero)
    counts = {}
    z_pass_counts = {}
    for pi, probe in enumerate(epi):
        probe_bp = probe["bp"]
        probe_chr = probe["chr"]
        cand_rows = []
        zmap = []
        for si, snp in enumerate(esi):
            if (pi, si) not in besd_data["cells"]:
                continue
            if snp["chr"] != probe_chr or abs(snp["bp"] - probe_bp) > cis_wind_kb * 1000:
                continue
            beta, se = besd_data["cells"][pi, si]
            if abs(se + 9.0) <= 1e-6 or snp["id"] not in gwas_snps:
                continue
            cand_rows.append(si)
            zmap.append(beta / se)

        sn_ids = [i for i in range(len(zmap)) if zmap[i] * zmap[i] - thresh > 1e-6]
        z_pass_counts[probe["id"]] = len(sn_ids)
        if len(sn_ids) < m_hetero:
            counts[probe["id"]] = None
            continue
        if len(sn_ids) > max_num_ld:
            sn_ids = sorted(sn_ids, key=lambda i: (-abs(zmap[i]), i))[:max_num_ld]
            sn_ids = sorted(sn_ids)

        sub_z = [zmap[i] for i in sn_ids]
        maxid_h = smr_max_abs_index(sub_z)
        top_gi = snp_row_by_id[esi[cand_rows[sn_ids[maxid_h]]]["id"]]

        if abs(ld_top - 1.0) > 1e-6 or ld_min > 0:
            kept = []
            for loc, orig in enumerate(sn_ids):
                if loc == maxid_h:
                    kept.append(orig)
                    continue
                gi = snp_row_by_id[esi[cand_rows[orig]]["id"]]
                r2 = pair_r(gi, top_gi) ** 2
                if ld_min < r2 < ld_top:
                    kept.append(orig)
            sn_ids = kept
        if len(sn_ids) < m_hetero:
            counts[probe["id"]] = None
            continue

        ld_top_r = math.sqrt(ld_top)
        if ld_top_r < 1.0:
            kept_gi = [snp_row_by_id[esi[cand_rows[i]]["id"]] for i in sn_ids]
            r_mat = [[pair_r(a, b) for b in kept_gi] for a in kept_gi]
            rm_ids = rm_cor_sbat_remove_set(r_mat, ld_top_r)
            after_rm = [sn_ids[i] for i in range(len(sn_ids)) if i not in rm_ids]
        else:
            after_rm = list(sn_ids)
        if len(after_rm) < m_hetero:
            counts[probe["id"]] = None
            continue

        if len(after_rm) > opt_hetero:
            top_cap = sorted(after_rm, key=lambda i: (-abs(zmap[i]), i))[:opt_hetero]
            keep_set = set(top_cap)
            after_rm = [i for i in after_rm if i in keep_set]
        counts[probe["id"]] = len(after_rm)
    return counts, z_pass_counts


def chi2_sf_1df(z2):
    return math.erfc(math.sqrt(z2 / 2.0))


def qchisq_upper_tail_1df(p_value):
    """Upper-tail chi-square(1) quantile used by StatFunc::qchisq(p, 1)."""
    lo, hi = 0.0, 1000.0
    for _ in range(100):
        mid = 0.5 * (lo + hi)
        if chi2_sf_1df(mid) > p_value:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def ols_est_n(pairs):
    """Independent OLS slope of se^2 on (b^2 - se^2), matching est_n()."""
    xs = [b * b - se * se for b, se in pairs]
    ys = [se * se for b, se in pairs]
    if len(xs) < 2:
        raise AssertionError(f"est_n oracle needs >=2 observations, got {len(xs)}")
    mean_x = sum(xs) / len(xs)
    mean_y = sum(ys) / len(ys)
    sxx = sum((x - mean_x) ** 2 for x in xs)
    sxy = sum((x - mean_x) * (y - mean_y) for x, y in zip(xs, ys))
    if sxx == 0 or sxy == 0:
        raise AssertionError("est_n fixture has degenerate slope")
    slope = sxy / sxx
    raw_n = -1.0 / slope
    return int(raw_n), raw_n


def invert_sym2_pinv(w00, w01, w11):
    """2x2 symmetric inverse with inverse_V's abs(eigenvalue) < 1e-6 floor."""
    half_trace = 0.5 * (w00 + w11)
    half_diff = 0.5 * (w00 - w11)
    radius = math.sqrt(half_diff * half_diff + w01 * w01)
    lam_big = half_trace + radius
    # Stable smaller eigenvalue via det/lam_big to avoid cancellation near r=1.
    lam_small = (w00 * w11 - w01 * w01) / lam_big if lam_big != 0.0 else (half_trace - radius)
    pieces = []
    for lam in (lam_small, lam_big):
        inv = 0.0 if abs(lam) < 1e-6 else 1.0 / lam
        if abs(w01) > 1e-30 or abs(lam - w00) > 1e-30:
            vx, vy = w01, lam - w00
        else:
            vx, vy = 1.0, 0.0
        norm = math.hypot(vx, vy)
        pieces.append((inv, vx / norm, vy / norm))
    (i0, x0, y0), (i1, x1, y1) = pieces
    return i0 * x0 * x0 + i1 * x1 * x1, i0 * x0 * y0 + i1 * x1 * y1, i0 * y0 * y0 + i1 * y1 * y1


class RemainingSuite:
    def __init__(self, binary, reference, work_dir):
        self.binary = Path(binary).resolve()
        self.reference = Path(reference).resolve() if reference else None
        self.work_dir = Path(work_dir).resolve()
        self.root = self.work_dir / "remaining_regression_runs"
        if self.root.exists():
            shutil.rmtree(self.root)
        self.root.mkdir(parents=True)
        self.input_dir = self.root / "input"
        self.input_dir.mkdir()
        self.logs_dir = self.root / "logs"
        self.logs_dir.mkdir()
        self.executed_cases = {}
        self.covered_flags = set()
        self.positive_count = 0
        self.negative_count = 0
        self.reference_checked = 0
        self.known_observations = []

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

    def positive(self, name, arguments, check, stdout_has=(), stdout_lacks=()):
        self.record(name, "positive", arguments)
        cand_cwd = self.fresh_cwd("candidate", name)
        cand_res = self.step(self.binary, arguments, cand_cwd, "main")
        cand_text = cand_res.stdout + "\n" + cand_res.stderr
        check(cand_cwd, self.binary)
        for text in stdout_has:
            if text not in cand_text:
                raise AssertionError(f"{name}: missing stdout/stderr text {text!r}")
        for text in stdout_lacks:
            if text in cand_text:
                raise AssertionError(f"{name}: unexpected stdout/stderr text {text!r}")
        cand_snapshot = snapshot_files(cand_cwd)

        if self.reference is not None:
            ref_cwd = self.fresh_cwd("reference", name)
            ref_res = self.step(self.reference, arguments, ref_cwd, "main")
            ref_text = ref_res.stdout + "\n" + ref_res.stderr
            check(ref_cwd, self.reference)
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
                    raise AssertionError(f"{name}: candidate differs from reference byte-for-byte: {rel}")
            self.reference_checked += 1
        self.positive_count += 1

    def negative(self, name, arguments, diagnostic, expected_returncode=1, check=None, flags=()):
        self.record(name, "negative", arguments)
        for flag in flags:
            self.executed_cases[name][1].add(flag)
            self.covered_flags.add(flag)
        cwd = self.fresh_cwd("candidate_negative", name)
        result = self.step(self.binary, arguments, cwd, "neg", expected_returncode=expected_returncode)
        combined = result.stdout + "\n" + result.stderr
        if diagnostic not in combined:
            raise AssertionError(f"{name}: missing diagnostic {diagnostic!r}\n{combined[-2500:]}")
        if check is not None:
            check(cwd)
        self.negative_count += 1

    def build_fixtures(self):
        gen = self.input_dir / "gen"
        run_command(
            [sys.executable, str(GENERATOR), "--output-dir", str(gen)],
            self.logs_dir / "generate_synthetic.log",
        )
        gen_besd = self.input_dir / "gen_besd"
        run_command(
            [
                self.binary,
                "--qfile",
                gen / "eqtl.qfile",
                "--make-besd",
                "--out",
                gen_besd,
            ],
            self.logs_dir / "make_gen_besd.log",
        )
        bim = [line.split() for line in (gen / "reference.bim").read_text(encoding="utf-8").splitlines()]
        manifest = json.loads((gen / "manifest.json").read_text(encoding="utf-8"))
        manifest_snp = {row["id"]: row for row in manifest["snp"]}

        def snp_rec(bim_row, flip=False, bad_allele=False):
            freq = float(manifest_snp[bim_row[1]]["freq"])
            a1, a2 = bim_row[4], bim_row[5]
            if flip:
                a1, a2 = a2, a1
                freq = 1.0 - freq
            if bad_allele:
                a1, a2, freq = "C", "G", 0.4
            return {
                "chr": int(bim_row[0]),
                "id": bim_row[1],
                "gd": bim_row[2],
                "bp": int(bim_row[3]),
                "a1": a1,
                "a2": a2,
                "freq": freq,
            }

        fixtures = {
            "gen": gen,
            "gen_besd": gen_besd,
            "bfile": gen / "reference",
            "snp_rec": snp_rec,
            "chr1_bim": [b for b in bim if b[0] == "1"],
            "bim": bim,
        }
        self._build_opt_and_comments_fixtures(fixtures, snp_rec)
        self._build_mecs_fixtures(fixtures, snp_rec)
        self._build_est_n_fixtures(fixtures)
        return fixtures

    def _build_opt_and_comments_fixtures(self, fixtures, snp_rec):
        chr1_bim = fixtures["chr1_bim"]
        snps = [snp_rec(b) for b in chr1_bim[:12]]
        probes = [
            {"chr": 1, "id": "OP1", "gd": "0", "bp": 1045000, "gene": "GENEA", "orien": "+"},
            {"chr": 1, "id": "OP2", "gd": "0", "bp": 1060000, "gene": "GENEB", "orien": "-"},
            {"chr": 1, "id": "OP3", "gd": "0", "bp": 1075000, "gene": "GENEC", "orien": "+"},
        ]
        # SNP0: max|z_e|=20, z_y=4 -> zxy2=15.385; SNP1: z_e=12, z_y=11 -> zxy2=65.73;
        # SNP2: z_e=15, z_y=1 -> zxy2~1. So max|z_e| picks SNP0, opt picks SNP1.
        triplet = [
            (1.0, 0.05, 0.4, 0.1),
            (0.6, 0.05, 1.1, 0.1),
            (0.75, 0.05, 0.1, 0.1),
        ]
        cells = {}
        gwas_lines = ["SNP A1 A2 freq b se p N"]
        for si, (be, se, by, sy) in enumerate(triplet):
            for pi in range(len(probes)):
                cells[(pi, si)] = (be * (1.0 + 0.05 * pi), se)
            row_be = cells[(0, si)][0]
            b_y = by * (row_be / be)
            z_y = b_y / sy
            p_y = normal_p(z_y)
            gwas_lines.append(
                " ".join(
                    str(v)
                    for v in (
                        snps[si]["id"],
                        snps[si]["a1"],
                        snps[si]["a2"],
                        format(snps[si]["freq"], ".12g"),
                        format(b_y, ".12g"),
                        sy,
                        format(p_y, ".10e"),
                        10000,
                    )
                )
            )
        for si in range(3, len(snps)):
            for pi in range(len(probes)):
                cells[(pi, si)] = (0.01 * (si % 3), 0.05)
            gwas_lines.append(
                " ".join(
                    str(v)
                    for v in (
                        snps[si]["id"],
                        snps[si]["a1"],
                        snps[si]["a2"],
                        format(snps[si]["freq"], ".12g"),
                        0.01,
                        0.1,
                        0.92,
                        10000,
                    )
                )
            )
        besd_prefix = self.input_dir / "opt_besd"
        write_dense_besd(besd_prefix, snps, probes, cells, sample_size=10000)
        clean_gwas = self.input_dir / "opt_clean.ma"
        clean_gwas.write_text("\n".join(gwas_lines) + "\n", encoding="utf-8")

        # Interspersed full-line '#' comments (including non-8-column text) after header.
        commented_lines = [gwas_lines[0], "# SMR GWAS comment block: cohort alpha"]
        commented_lines.extend(gwas_lines[1:4])
        commented_lines.append("# another comment line with spaces and SNP-looking text rs9999")
        commented_lines.extend(gwas_lines[4:8])
        commented_lines.append("# comment before remaining SNPs")
        commented_lines.extend(gwas_lines[8:])
        commented_lines.append("# trailing comment")
        commented_gwas = self.input_dir / "opt_commented.ma"
        commented_gwas.write_text("\n".join(commented_lines) + "\n", encoding="utf-8")

        fixtures["opt_besd"] = besd_prefix
        fixtures["opt_snps"] = snps
        fixtures["opt_probes"] = probes
        fixtures["opt_cells"] = cells
        fixtures["opt_gwas"] = clean_gwas
        fixtures["opt_gwas_commented"] = commented_gwas
        # Expected targets: max|z_e| is index 0 (rs1000), opt target index 1 (rs1001).
        fixtures["opt_default_target"] = snps[0]["id"]
        fixtures["opt_best_target"] = snps[1]["id"]

    def _build_mecs_fixtures(self, fixtures, snp_rec):
        import random

        rng = random.Random(2026)
        chr1_bim = fixtures["chr1_bim"]
        c1_snps = [snp_rec(b) for b in chr1_bim[:30]]
        # Cohort 2 lacks last 3 of first 30 SNPs and adds 2 SNPs outside cohort 1's ESI;
        # some alleles flipped; one SNP has incompatible alleles -> failed.snp.list.
        c2_bim_rows = list(chr1_bim[:27]) + list(chr1_bim[32:34])
        flip_ids = {c1_snps[i]["id"] for i in range(1, 25, 7)}
        bad_snp_id = c1_snps[25]["id"]
        c2_snps = []
        for b in c2_bim_rows:
            if b[1] == bad_snp_id:
                c2_snps.append(snp_rec(b, bad_allele=True))
            else:
                c2_snps.append(snp_rec(b, flip=(b[1] in flip_ids)))

        probes = [
            {"chr": 1, "id": "CP_OK", "gd": "0", "bp": 1045000, "gene": "CG1", "orien": "+"},
            {"chr": 1, "id": "CP_FEW", "gd": "0", "bp": 1048000, "gene": "CG2", "orien": "-"},
            {"chr": 1, "id": "CP_SING", "gd": "0", "bp": 1051000, "gene": "CG3", "orien": "+"},
        ]
        m1 = {s["id"]: i for i, s in enumerate(c1_snps)}
        m2 = {s["id"]: i for i, s in enumerate(c2_snps)}
        cells1, cells2 = {}, {}

        def put(pi, sid, b1, se1, b2, se2):
            # b1 and b2 are both expressed on cohort-1's A1 orientation here.
            if b1 is not None:
                cells1[(pi, m1[sid])] = (b1, se1)
            if b2 is not None and sid in m2 and sid != bad_snp_id:
                flipped = c2_snps[m2[sid]]["a1"] != c1_snps[m1[sid]]["a1"]
                cells2[(pi, m2[sid])] = ((-b2 if flipped else b2), se2)

        # CP_OK: 20 null correlated SNP pairs + 4 strong eQTLs + missing patterns.
        for k in range(20):
            sid = c1_snps[k]["id"]
            b1 = rng.uniform(-0.10, 0.10)
            b2 = 0.7 * b1 + rng.uniform(-0.04, 0.04)
            put(0, sid, b1, 0.04, b2, 0.045)
        for k in range(20, 24):
            sid = c1_snps[k]["id"]
            put(0, sid, 0.6 + 0.05 * k, 0.03, 1.1 + 0.05 * k, 0.035)
        put(0, c1_snps[24]["id"], 0.05, 0.04, None, None)
        put(0, c1_snps[25]["id"], 0.05, 0.04, 0.05, 0.04)
        put(0, c1_snps[26]["id"], None, None, 0.06, 0.04)

        # CP_FEW: 4 null common pairs + 8 strong eQTL pairs -> fails nmecs=5 at pmecs=0.01.
        for k in range(4):
            sid = c1_snps[k]["id"]
            put(1, sid, -0.03 + 0.02 * k, 0.05, -0.02 + 0.03 * k, 0.05)
        for k in range(4, 12):
            sid = c1_snps[k]["id"]
            put(1, sid, 0.4, 0.02, 0.55, 0.025)

        # CP_SING: 10 null pairs with b2 = 2*b1 -> Pearson r ~ 1 -> non-invertible W.
        for k in range(10):
            sid = c1_snps[k]["id"]
            b1 = -0.0225 + 0.005 * k
            put(2, sid, b1, 0.03, 2.0 * b1, 0.04)

        p1 = self.input_dir / "mecs_cohort1_sparse"
        p2 = self.input_dir / "mecs_cohort2_dense"
        write_sparse_besd(p1, c1_snps, probes, cells1, sample_size=3000)
        write_dense_besd(p2, c2_snps, probes, cells2, sample_size=4000)
        flist = self.input_dir / "mecs_besd.list"
        flist.write_text(f"{p1}\n{p2}\n", encoding="utf-8")
        extract_list = self.input_dir / "mecs_extract_probes.txt"
        extract_list.write_text("CP_OK\n", encoding="utf-8")

        fixtures.update(
            {
                "mecs_p1": p1,
                "mecs_p2": p2,
                "mecs_flist": flist,
                "mecs_extract_list": extract_list,
                "mecs_bad_snp": bad_snp_id,
            }
        )

    def _build_est_n_fixtures(self, fixtures):
        # Exact linear relation se^2 = y0 - (b^2 - se^2)/N_TARGET in real arithmetic.
        # Actual expected integer N is computed from float32 BESD values in the oracle.
        n_target = 20000
        y0 = 0.02
        bim_rows = [b for b in fixtures["bim"] if b[0] == "1"][:30]
        snps = []
        for b in bim_rows:
            snps.append(
                {
                    "chr": int(b[0]),
                    "id": b[1],
                    "gd": b[2],
                    "bp": int(b[3]),
                    "a1": b[4],
                    "a2": b[5],
                    "freq": 0.3,
                }
            )
        probes = [
            {"chr": 1, "id": "EP1", "gd": "0", "bp": 1045000, "gene": "EG1", "orien": "+"},
            {"chr": 1, "id": "EP2", "gd": "0", "bp": 1060000, "gene": "EG2", "orien": "+"},
            # EP3 is on chr 2, so its chr-1 SNPs fail get_thres_sets' snpchr==probechr filter.
            {"chr": 2, "id": "EP3", "gd": "0", "bp": 1045000, "gene": "EG3", "orien": "+"},
        ]
        cells_a, cells_b = {}, {}
        for i in range(12):
            x2 = 20.0 + 3.5 * i
            se2 = y0 - x2 / n_target
            cells_a[(0, i)] = (math.sqrt(x2 + se2), math.sqrt(se2))
        for i in range(8):
            x2 = 27.0 + 3.0 * i
            se2 = y0 - x2 / n_target
            cells_a[(1, i)] = (math.sqrt(x2 + se2), math.sqrt(se2))
        for i in range(12, 20):
            # Weak cis SNPs (|z| = 1) excluded by default p_smr=5e-8 but kept if --peqtl-smr 0.9.
            cells_a[(0, i)] = (0.05, 0.05)
        for i in range(8):
            cells_a[(2, i)] = (math.sqrt(60.0), math.sqrt(0.015))

        # Second BESD for multi-list accumulation: different probe IDs so union is clean.
        probes_b = [
            {"chr": 1, "id": "EPB1", "gd": "0", "bp": 1045000, "gene": "EB1", "orien": "+"},
        ]
        for i in range(10):
            x2 = 23.0 + 4.0 * i
            se2 = y0 - x2 / n_target
            cells_b[(0, i)] = (math.sqrt(x2 + se2), math.sqrt(se2))

        prefix_a = self.input_dir / "est_cohort_a"
        prefix_b = self.input_dir / "est_cohort_b"
        write_sparse_besd(prefix_a, snps, probes, cells_a, sample_size=n_target)
        write_sparse_besd(prefix_b, snps, probes_b, cells_b, sample_size=n_target)
        flist1 = self.input_dir / "est_list_one.txt"
        flist1.write_text(f"{prefix_a}\n", encoding="utf-8")
        flist2 = self.input_dir / "est_list_two.txt"
        flist2.write_text(f"{prefix_a}\n{prefix_b}\n", encoding="utf-8")
        probe_filter = self.input_dir / "est_probe_filter.txt"
        probe_filter.write_text("EP1\n", encoding="utf-8")
        snp_filter = self.input_dir / "est_snp_filter.txt"
        # First 6 SNPs overlap EP1's strong cis SNPs; rest of EP1 SNPs excluded.
        snp_filter.write_text("\n".join(s["id"] for s in snps[:6]) + "\n", encoding="utf-8")
        fixtures.update(
            {
                "est_besd_a": prefix_a,
                "est_besd_b": prefix_b,
                "est_flist_one": flist1,
                "est_flist_two": flist2,
                "est_probe_filter": probe_filter,
                "est_snp_filter": snp_filter,
            }
        )


def mecs_expected_for_probe(
    probe_row,
    out_esi,
    cohort_inputs,
    nmecs,
    pmecs,
    cis_kb,
):
    """Independent MeCS oracle for one output probe.

    Returns (expected_cells_dict_for_k, succeeded_flag, noninvertible_flag,
    negative_deno_flag) where k indexes out_esi.
    """
    slot_b = [[None] * len(out_esi) for _ in cohort_inputs]
    slot_s = [[None] * len(out_esi) for _ in cohort_inputs]
    for slot, cohort in enumerate(cohort_inputs):
        pi_src = cohort["probe_map"].get(probe_row["id"])
        if pi_src is None:
            continue
        for k, s_out in enumerate(out_esi):
            sid = s_out["id"]
            if s_out["chr"] != probe_row["chr"]:
                continue
            if s_out["bp"] < max(0, probe_row["bp"] - cis_kb * 1000) or s_out["bp"] > probe_row["bp"] + cis_kb * 1000:
                continue
            snp_src = cohort["snp_map"].get(sid)
            if snp_src is None or (pi_src, snp_src) not in cohort["besd"]["cells"]:
                continue
            er = cohort["esi"][snp_src]
            be, se = cohort["besd"]["cells"][(pi_src, snp_src)]
            if er["a1"] == s_out["a1"] and er["a2"] == s_out["a2"]:
                pass
            elif er["a1"] == s_out["a2"] and er["a2"] == s_out["a1"]:
                be = -be
            else:
                continue
            slot_b[slot][k], slot_s[slot][k] = be, se

    # pcc: pairwise complete obs, z^2 < qchisq(pmecs, 1) (upper-tail chi2 quantile).
    zm2 = qchisq_upper_tail_1df(pmecs)
    null_b1, null_b2 = [], []
    for k in range(len(out_esi)):
        if slot_s[0][k] is None or slot_s[1][k] is None:
            continue
        z0 = slot_b[0][k] / slot_s[0][k]
        z1 = slot_b[1][k] / slot_s[1][k]
        if z0 * z0 < zm2 and z1 * z1 < zm2:
            null_b1.append(slot_b[0][k])
            null_b2.append(slot_b[1][k])
    # For 2 cohorts there is a single pair: MeCS fails iff pair has < nmecs null SNPs
    # (or nmiss==0 for all SNPs -> cor undefined; our fixture always has >=4 null SNPs).
    if len(null_b1) < nmecs:
        exp = {}
        # Current implementation's fall-through for failed MeCS: slot-0 raw cells.
        for k in range(len(out_esi)):
            if slot_s[0][k] is not None:
                exp[k] = (slot_b[0][k], slot_s[0][k])
        return exp, False, False, False

    mean1 = sum(null_b1) / len(null_b1)
    mean2 = sum(null_b2) / len(null_b2)
    cov = sum((a - mean1) * (b - mean2) for a, b in zip(null_b1, null_b2))
    var1 = sum((a - mean1) ** 2 for a in null_b1)
    var2 = sum((b - mean2) ** 2 for b in null_b2)
    r = cov / math.sqrt(var1 * var2)

    exp = {}
    probe_noninv = False
    probe_neg = False
    for k in range(len(out_esi)):
        present_slots = [s for s in range(2) if slot_s[s][k] is not None]
        if len(present_slots) == 0:
            continue
        if len(present_slots) == 1:
            s_only = present_slots[0]
            exp[k] = (slot_b[s_only][k], slot_s[s_only][k])
            continue
        se0, se1 = slot_s[0][k], slot_s[1][k]
        b0, b1 = slot_b[0][k], slot_b[1][k]
        # W = se*se^T * Corr before inverse_V (rebuilt from beta/se after pcc).
        w00, w11, w01 = se0 * se0, se1 * se1, r * se0 * se1
        half_tr = 0.5 * (w00 + w11)
        half_diff = 0.5 * (w00 - w11)
        lam_small = 0.5 * (w00 * w11 - w01 * w01) / (half_tr + math.sqrt(half_diff * half_diff + w01 * w01))
        if abs(lam_small) < 1e-6:
            probe_noninv = True
        i00, i01, i11 = invert_sym2_pinv(w00, w01, w11)
        col0, col1 = i00 + i01, i01 + i11
        deno = col0 + col1
        if deno <= 0:
            probe_neg = True
            continue
        exp[k] = ((col0 * b0 + col1 * b1) / deno, 1.0 / math.sqrt(deno))
    return exp, True, probe_noninv, probe_neg


def make_mecs_checker(suite, fixtures, nmecs, pmecs, cis_kb, expected_probes, expect_nmecs_file_probes=None,
                      expect_noninv_probes=None, expect_failed_snp=True, snpdef_extra_check=None):
    """Checker factory for a --mecs scenario (then runs --query 1 in the same cwd)."""
    if read_besd(fixtures["mecs_p1"])["type"] != SPARSE_FILE_TYPE_3:
        raise AssertionError("MeCS fixture cohort 1 must be sparse Type-3 BESD")
    if read_besd(fixtures["mecs_p2"])["type"] != DENSE_FILE_TYPE_3:
        raise AssertionError("MeCS fixture cohort 2 must be dense Type-5 BESD")
    cohort_inputs = []
    for prefix in (fixtures["mecs_p1"], fixtures["mecs_p2"]):
        esi = read_esi(str(prefix) + ".esi")
        epi = read_epi(str(prefix) + ".epi")
        cohort_inputs.append(
            {
                "besd": read_besd(prefix),
                "esi": esi,
                "epi": epi,
                "snp_map": {row["id"]: i for i, row in enumerate(esi)},
                "probe_map": {row["id"]: i for i, row in enumerate(epi)},
            }
        )

    def check(cwd, binary):
        out_prefix = cwd / "out"
        # Main run already produced out.* via suite.positive arguments; run query here.
        q_prefix = cwd / "query_out"
        suite.step(binary, ["--beqtl-summary", out_prefix, "--query", "1", "--out", q_prefix], cwd, "query")

        for suffix in (".besd", ".esi", ".epi"):
            path = Path(str(out_prefix) + suffix)
            if not path.is_file() or path.stat().st_size == 0:
                raise AssertionError(f"MeCS missing output {path}")

        out_esi = read_esi(str(out_prefix) + ".esi")
        out_epi = read_epi(str(out_prefix) + ".epi")
        if [row["id"] for row in out_epi] != expected_probes:
            raise AssertionError(
                f"MeCS output probes {[r['id'] for r in out_epi]} != {expected_probes}"
            )
        if fixtures["mecs_bad_snp"] in {row["id"] for row in out_esi}:
            raise AssertionError(f"Incompatible SNP {fixtures['mecs_bad_snp']} leaked into output ESI")

        out_besd = read_besd(out_prefix)
        if out_besd["type"] != SPARSE_FILE_TYPE_3:
            raise AssertionError(f"MeCS output BESD type {out_besd['type']} != sparse 3")
        if out_besd["snp_count"] != len(out_esi) or out_besd["probe_count"] != len(out_epi):
            raise AssertionError("MeCS BESD header dimensions disagree with ESI/EPI")

        exp_all = {}
        computed_snpdef = []
        computed_noninv = []
        computed_neg = []
        for pidx, prow in enumerate(out_epi):
            exp_cells, succeeded, noninv, neg = mecs_expected_for_probe(
                prow,
                out_esi,
                cohort_inputs,
                nmecs,
                pmecs,
                cis_kb,
            )
            for k, val in exp_cells.items():
                exp_all[(pidx, k)] = val
            if not succeeded:
                computed_snpdef.append(prow["id"])
            if noninv:
                computed_noninv.append(prow["id"])
            if neg:
                computed_neg.append(prow["id"])

        if expect_nmecs_file_probes is not None and computed_snpdef != list(expect_nmecs_file_probes):
            raise AssertionError(
                f"MeCS insufficient-null probes oracle {computed_snpdef} != expected {list(expect_nmecs_file_probes)}"
            )
        if expect_noninv_probes is not None and computed_noninv != list(expect_noninv_probes):
            raise AssertionError(
                f"MeCS non-invertible probes oracle {computed_noninv} != expected {list(expect_noninv_probes)}"
            )
        if snpdef_extra_check is not None:
            snpdef_extra_check(computed_snpdef, computed_noninv)
        if computed_neg:
            raise AssertionError(f"Unexpected negative-denominator probes in fixture: {computed_neg}")

        if set(out_besd["cells"]) != set(exp_all):
            missing = set(exp_all) - set(out_besd["cells"])
            extra = set(out_besd["cells"]) - set(exp_all)
            raise AssertionError(f"MeCS BESD cell keys differ: missing={len(missing)}, extra={len(extra)}")
        for key, (eb, es) in exp_all.items():
            gb, gs = out_besd["cells"][key]
            assert_close(gb, eb, f"MeCS beta at {key}", rel_tol=2e-5, abs_tol=1e-7)
            assert_close(gs, es, f"MeCS se at {key}", rel_tol=2e-5, abs_tol=1e-7)

        # Diagnostic files: presence iff non-empty and exact line lists in probe order.
        nmecs_file = cwd / f"out.nmecs{nmecs}.probe.list"
        if computed_snpdef:
            if not nmecs_file.is_file():
                raise AssertionError(f"Missing expected diagnostic {nmecs_file}")
            actual = nmecs_file.read_text(encoding="utf-8").split()
            if actual != computed_snpdef:
                raise AssertionError(f"{nmecs_file}: {actual} != {computed_snpdef}")
        elif nmecs_file.exists():
            raise AssertionError(f"Unexpected {nmecs_file} when no probes lack null SNPs")

        noninv_file = cwd / "out.non-invertible.probe.list"
        if computed_noninv:
            if not noninv_file.is_file():
                raise AssertionError(f"Missing expected diagnostic {noninv_file}")
            actual = noninv_file.read_text(encoding="utf-8").split()
            if actual != computed_noninv:
                raise AssertionError(f"{noninv_file}: {actual} != {computed_noninv}")
        elif noninv_file.exists():
            raise AssertionError(f"Unexpected {noninv_file} when no non-invertible probes")

        failed_file = cwd / "failed.snp.list"
        if not failed_file.is_file():
            raise AssertionError("meta() should write failed.snp.list")
        failed_ids = failed_file.read_text(encoding="utf-8").split()
        if expect_failed_snp:
            if failed_ids != [fixtures["mecs_bad_snp"]]:
                raise AssertionError(f"failed.snp.list {failed_ids} != {[fixtures['mecs_bad_snp']]}")
        elif failed_ids:
            raise AssertionError(f"Unexpected failed.snp.list entries {failed_ids}")

        query_file = Path(str(q_prefix) + ".txt")
        validate_besd(out_prefix, query_file, [], expect_type=SPARSE_FILE_TYPE_3)
        _, qrows = read_table(query_file)
        if len(qrows) != len(out_besd["cells"]):
            raise AssertionError(f"MeCS query rows {len(qrows)} != BESD non-missing cells {len(out_besd['cells'])}")

    return check


def run_suite(binary, reference, work_dir):
    suite = RemainingSuite(binary, reference, work_dir)
    fx = suite.build_fixtures()
    gen_besd = fx["gen_besd"]
    bfile = fx["bfile"]
    gen_gwas = fx["gen"] / "gwas.ma"

    # ------------------------------------------------------------------
    # 1) --heidi-min-m on --smr: boundary at baseline nsnp and above max nsnp.
    # ------------------------------------------------------------------
    def check_heidi_boundary(cwd, binary):
        common = [
            "--bfile",
            bfile,
            "--gwas-summary",
            gen_gwas,
            "--beqtl-summary",
            gen_besd,
            "--smr",
            "--thread-num",
            "1",
        ]
        suite.step(binary, [*common, "--out", "base"], cwd, "hmm_base")
        suite.step(binary, [*common, "--heidi-min-m", "10", "--out", "m10"], cwd, "hmm_m10")
        suite.step(binary, [*common, "--heidi-min-m", "11", "--out", "m11"], cwd, "hmm_m11")
        base_rows = validate_smr(cwd / "base.smr")
        at10_rows = validate_smr(cwd / "m10.smr")
        at11_rows = validate_smr(cwd / "m11.smr")
        if not base_rows:
            raise AssertionError("Baseline --smr produced no rows")
        nsnp_by_probe = {}
        for r in base_rows:
            if r["p_HEIDI"] != "NA" and r["nsnp_HEIDI"] != "NA":
                nsnp_by_probe[r["probeID"]] = int(r["nsnp_HEIDI"])
        if len(nsnp_by_probe) != len(base_rows) or len(set(nsnp_by_probe.values())) < 2:
            raise AssertionError(f"Fixture needs >=2 HEIDI nsnp tiers, got {nsnp_by_probe}")
        min_nsnp = min(nsnp_by_probe.values())
        # Recompute exact boundary runs from observed baseline min_nsnp as well.
        suite.step(binary, [*common, "--heidi-min-m", str(min_nsnp), "--out", "mmin"], cwd, "hmm_mmin")
        suite.step(binary, [*common, "--heidi-min-m", str(min_nsnp + 1), "--out", "mmin1"], cwd, "hmm_mmin1")
        mmin = {r["probeID"]: r for r in validate_smr(cwd / "mmin.smr")}
        mmin1 = {r["probeID"]: r for r in validate_smr(cwd / "mmin1.smr")}
        base_map = {r["probeID"]: r for r in base_rows}
        if set(mmin1) != set(base_map):
            raise AssertionError("heidi-min-m should not change the SMR probe set")
        changed_nsnp = set()
        for pid, br in base_map.items():
            r_pass, r_fail = mmin[pid], mmin1[pid]
            for r in (r_pass, r_fail):
                for col in ("topSNP", "b_SMR", "se_SMR", "p_SMR"):
                    if r[col] != br[col]:
                        raise AssertionError(f"{pid}: --heidi-min-m changed SMR {col}")
            if br["nsnp_HEIDI"] == str(min_nsnp):
                # m == min_nsnp is inclusive (< m_hetero fails only when nsnp < m).
                if r_pass["p_HEIDI"] == "NA" or r_pass["nsnp_HEIDI"] != br["nsnp_HEIDI"]:
                    raise AssertionError(f"{pid}: boundary m={min_nsnp} unexpectedly skipped HEIDI")
                assert_close(r_pass["p_HEIDI"], br["p_HEIDI"], f"{pid} boundary p_HEIDI", rel_tol=1e-9)
                if r_fail["p_HEIDI"] != "NA" or r_fail["nsnp_HEIDI"] != "NA":
                    raise AssertionError(f"{pid}: m={min_nsnp + 1} should skip HEIDI with NA/NA")
                changed_nsnp.add(int(br["nsnp_HEIDI"]))
            else:
                if r_fail["p_HEIDI"] == "NA" or r_fail["nsnp_HEIDI"] != br["nsnp_HEIDI"]:
                    raise AssertionError(f"{pid}: m={min_nsnp + 1} wrongly affected larger-nsnp probe")
        if not changed_nsnp:
            raise AssertionError("No probe transitioned HEIDI NA at min_nsnp boundary")
        # Sanity fixed values used by the explicit m10/m11 runs above (fixture has min 10).
        if min_nsnp != 10 or max(nsnp_by_probe.values()) != 11:
            raise AssertionError(f"Unexpected fixture HEIDI tiers {nsnp_by_probe}")
        if [r for r in at10_rows] != [r for r in base_rows]:
            raise AssertionError("--heidi-min-m 10 should equal default m=3 on this fixture")
        at11_map = {r["probeID"]: r for r in at11_rows}
        for pid, n in nsnp_by_probe.items():
            if n == 10 and at11_map[pid]["p_HEIDI"] != "NA":
                raise AssertionError(f"{pid}: m11 run expected NA")

    suite.positive(
        "heidi_min_m_boundary_at_nsnp",
        [
            "--bfile",
            bfile,
            "--gwas-summary",
            gen_gwas,
            "--beqtl-summary",
            gen_besd,
            "--smr",
            "--heidi-min-m",
            "10",
            "--out",
            "out",
        ],
        check_heidi_boundary,
        stdout_has=("--heidi-min-m 10",),
    )

    def check_heidi_above(cwd, binary):
        suite.step(
            binary,
            [
                "--bfile",
                bfile,
                "--gwas-summary",
                gen_gwas,
                "--beqtl-summary",
                gen_besd,
                "--smr",
                "--heidi-min-m",
                "1000",
                "--out",
                "high",
            ],
            cwd,
            "hmm_high_inner",
        )
        for filename, label in (("result.smr", "--heidi-min-m 12"), ("high.smr", "--heidi-min-m 1000")):
            rows = validate_smr(cwd / filename)
            if len(rows) != 4:
                raise AssertionError(f"Expected 4 SMR rows for {label}, got {len(rows)}")
            for r in rows:
                if r["p_HEIDI"] != "NA" or r["nsnp_HEIDI"] != "NA":
                    raise AssertionError(f"{label} left HEIDI values: {r}")

    suite.positive(
        "heidi_min_m_above_max_all_na",
        [
            "--bfile",
            bfile,
            "--gwas-summary",
            gen_gwas,
            "--beqtl-summary",
            gen_besd,
            "--smr",
            "--heidi-min-m",
            "12",
            "--out",
            "result",
        ],
        check_heidi_above,
        stdout_has=("--heidi-min-m 12",),
    )

    # Main command for legacy route uses --heidi-mtd 0 with a probe filter file prepared in fixtures dir.
    legacy_filter = suite.input_dir / "legacy_probe.txt"
    legacy_filter.write_text("PROBE1\n", encoding="utf-8")

    def check_legacy(cwd, binary):
        common = [
            "--bfile",
            bfile,
            "--gwas-summary",
            gen_gwas,
            "--beqtl-summary",
            gen_besd,
            "--smr",
            "--heidi-mtd",
            "0",
            "--extract-probe",
            legacy_filter,
        ]
        suite.step(binary, [*common, "--heidi-min-m", "3", "--out", "b0"], cwd, "h0_base")
        base = validate_smr(cwd / "b0.smr")
        if len(base) != 1 or base[0]["p_HEIDI"] == "NA":
            raise AssertionError("Legacy HEIDI baseline should yield one non-NA PROBE1 row")
        nsnp = int(base[0]["nsnp_HEIDI"])
        suite.step(binary, [*common, "--heidi-min-m", str(nsnp), "--out", "bp"], cwd, "h0_pass")
        suite.step(binary, [*common, "--heidi-min-m", str(nsnp + 1), "--out", "bf"], cwd, "h0_fail")
        rp = validate_smr(cwd / "bp.smr")[0]
        rf = validate_smr(cwd / "bf.smr")[0]
        if rp["p_HEIDI"] == "NA" or rp["nsnp_HEIDI"] != str(nsnp):
            raise AssertionError("Legacy HEIDI exact m boundary failed")
        if rf["p_HEIDI"] != "NA" or rf["nsnp_HEIDI"] != "NA":
            raise AssertionError("Legacy HEIDI m=nsnp+1 should be NA")
        # Main scenario output uses --heidi-min-m 10; PROBE1 legacy nsnp is 11, so non-NA.
        main_rows = validate_smr(cwd / "main_legacy.smr")
        if len(main_rows) != 1 or main_rows[0]["probeID"] != "PROBE1":
            raise AssertionError("Legacy main scenario should only output PROBE1")

    suite.positive(
        "heidi_min_m_legacy_heidi_boundary",
        [
            "--bfile",
            bfile,
            "--gwas-summary",
            gen_gwas,
            "--beqtl-summary",
            gen_besd,
            "--smr",
            "--heidi-mtd",
            "0",
            "--extract-probe",
            legacy_filter,
            "--heidi-min-m",
            "10",
            "--out",
            "main_legacy",
        ],
        check_legacy,
    )

    # ------------------------------------------------------------------
    # 2) --set-list on --smr-multi.
    # ------------------------------------------------------------------
    gen_esi = read_esi(str(gen_besd) + ".esi")
    gen_epi = read_epi(str(gen_besd) + ".epi")
    gen_besd_data = read_besd(gen_besd)
    probe_besd_cells = {}
    for (pi, si), val in gen_besd_data["cells"].items():
        probe_besd_cells.setdefault(gen_epi[pi]["id"], {})[gen_esi[si]["id"]] = val

    def top_z_snps(probe_id, count, exclude=()):
        entries = [
            (abs(be / se), sid)
            for sid, (be, se) in probe_besd_cells[probe_id].items()
            if sid not in exclude
        ]
        entries.sort(key=lambda item: (-item[0], item[1]))
        return [sid for _, sid in entries[:count]]

    p1_set = top_z_snps("PROBE1", 4)
    p2_global_top = top_z_snps("PROBE2", 1)[0]
    p2_set = top_z_snps("PROBE2", 5, exclude={p2_global_top})[:4]
    for pid, snp_ids in (("PROBE1", p1_set), ("PROBE2", p2_set)):
        for s in snp_ids:
            be, se = probe_besd_cells[pid][s]
            if abs(be / se) < 7.0:
                raise AssertionError(f"Set fixture SNP {s} z={be / se} too weak for default p_smr")

    set_file = suite.input_dir / "sets.list"
    set_file.write_text(
        f"PROBE1 {' '.join(p1_set)} rsNO_SUCH_SNP END\n"
        f"PROBE2 {' '.join(p2_set)} END\n"
        "GHOST_PROBE rs1006 rs1007 END\n",
        encoding="utf-8",
    )

    def check_set_list_exact(cwd, binary):
        msmr = cwd / "result.msmr"
        _, rows = read_strict_table(msmr, MSM_R_HEADER)
        if [r["probeID"] for r in rows] != ["PROBE1", "PROBE2"]:
            raise AssertionError(f"Set-list .msmr probe order/set wrong: {[r['probeID'] for r in rows]}")
        blocks = parse_snps4msmr(cwd / "result.snps4msmr.list")
        expected_blocks = [("PROBE1", p1_set), ("PROBE2", p2_set)]
        if blocks != expected_blocks:
            raise AssertionError(f".snps4msmr.list blocks {blocks} != {expected_blocks}")

        # slct_* vectors in the set-list branch follow snpset[ii] (input set SNP) order.
        expected_top = {}
        for pid, snp_order in (("PROBE1", p1_set), ("PROBE2", p2_set)):
            abs_zs = [
                abs(probe_besd_cells[pid][sid][0] / probe_besd_cells[pid][sid][1])
                for sid in snp_order
            ]
            expected_top[pid] = snp_order[smr_max_abs_index(abs_zs)]
        if expected_top["PROBE2"] == p2_global_top:
            raise AssertionError("Set-list PROBE2 target fixture failed to exclude global top")
        for r in rows:
            pid = r["probeID"]
            if r["topSNP"] != expected_top[pid]:
                raise AssertionError(f"{pid}: topSNP {r['topSNP']} != expected {expected_top[pid]}")
            ts = r["topSNP"]
            be_besd, se_besd = probe_besd_cells[pid][ts]
            assert_close(r["b_eQTL"], be_besd, f"{pid} b_eQTL", rel_tol=2e-5, abs_tol=1e-6)
            assert_close(r["se_eQTL"], se_besd, f"{pid} se_besd", rel_tol=2e-5, abs_tol=1e-6)
            b_g, se_g, b_e, se_e = (float(r[k]) for k in ("b_GWAS", "se_GWAS", "b_eQTL", "se_eQTL"))
            assert_close(r["b_SMR"], b_g / b_e, f"{pid} b_SMR")
            se_expected = math.sqrt((se_g**2 * b_e**2 + se_e**2 * b_g**2) / b_e**4)
            assert_close(r["se_SMR"], se_expected, f"{pid} se_SMR")
            p_multi = float(r["p_SMR_multi"])
            if not (0.0 < p_multi <= 1.0):
                raise AssertionError(f"{pid}: invalid p_SMR_multi {p_multi}")
        prbregion = cwd / "result.prbregion4msmr.list"
        if not prbregion.is_file() or prbregion.stat().st_size != 0:
            raise AssertionError("Set-list branch creates an empty .prbregion4msmr.list")

    suite.positive(
        "set_list_explicit_snp_sets",
        [
            "--bfile",
            bfile,
            "--gwas-summary",
            gen_gwas,
            "--beqtl-summary",
            gen_besd,
            "--smr-multi",
            "--set-list",
            set_file,
            "--ld-multi-snp",
            "1",
            "--out",
            "result",
        ],
        check_set_list_exact,
        stdout_has=("GHOST_PROBE is not found in BESD file.", "sets have been matched and included."),
        stdout_lacks=("Error: Inconsistency of probe chromosome",),
    )

    def check_set_list_priority(cwd, binary):
        base = [
            "--bfile",
            bfile,
            "--gwas-summary",
            gen_gwas,
            "--beqtl-summary",
            gen_besd,
            "--smr-multi",
        ]
        # Default LD pruning (--ld-multi-snp default 0.1) + default p_smr (5e-8).
        suite.step(binary, [*base, "--set-list", set_file, "--out", "set_only"], cwd, "set_only")
        gene_anno = suite.input_dir / "gene_anno_4col.txt"
        gene_anno.write_text("1 1000000 1080000 PROBE3\n1 1000000 1120000 PROBE4\n", encoding="utf-8")
        suite.step(
            binary,
            [*base, "--set-list", set_file, "--gene-list", gene_anno, "--out", "both"],
            cwd,
            "set_and_gene",
        )
        suite.step(binary, [*base, "--gene-list", gene_anno, "--out", "gene_only"], cwd, "gene_only")

        for suffix in (".msmr", ".snps4msmr.list"):
            if (cwd / f"set_only{suffix}").read_bytes() != (cwd / f"both{suffix}").read_bytes():
                raise AssertionError(f"--set-list should take precedence over --gene-list for {suffix}")

        _, set_rows = read_strict_table(cwd / "set_only.msmr", MSM_R_HEADER)
        set_ids = {r["probeID"] for r in set_rows}
        if set_ids != {"PROBE1", "PROBE2"}:
            raise AssertionError(f"Default-LD set-list probe set {set_ids}")
        blocks = dict(parse_snps4msmr(cwd / "set_only.snps4msmr.list"))
        if set(blocks) != set_ids:
            raise AssertionError("Every set-list .msmr probe must have a .snps4msmr.list block")
        chosen = {"PROBE1": set(p1_set), "PROBE2": set(p2_set)}
        for pid, snps_in_block in blocks.items():
            if not set(snps_in_block).issubset(chosen[pid]):
                raise AssertionError(f"{pid}: block SNPs {snps_in_block} not subset of input set {chosen[pid]}")

        _, gene_rows = read_strict_table(cwd / "gene_only.msmr", MSM_R_HEADER)
        gene_ids = {r["probeID"] for r in gene_rows}
        if not gene_ids or not gene_ids.issubset({"PROBE3", "PROBE4"}):
            raise AssertionError(f"Gene-list control run should select PROBE3/PROBE4, got {gene_ids}")
        if set_ids & gene_ids:
            raise AssertionError("Set-list and gene-list controls should select disjoint probe IDs")

    suite.positive(
        "set_list_priority_over_gene_list_and_default_ld",
        [
            "--bfile",
            bfile,
            "--gwas-summary",
            gen_gwas,
            "--beqtl-summary",
            gen_besd,
            "--smr-multi",
            "--set-list",
            set_file,
            "--out",
            "main_result",
        ],
        check_set_list_priority,
    )

    # ------------------------------------------------------------------
    # 2b) --set-wind positive path on --smr-multi (top/ref-SNP window).
    # ------------------------------------------------------------------
    target_snp = "rs1006"
    snp_bp_by_id = {row["id"]: row["bp"] for row in gen_esi}
    target_bp = snp_bp_by_id[target_snp]
    set_wind_kb = 10

    def check_set_wind_10kb(cwd, binary):
        base_multi = [
            "--bfile",
            bfile,
            "--gwas-summary",
            gen_gwas,
            "--beqtl-summary",
            gen_besd,
            "--smr-multi",
            "--ld-multi-snp",
            "1",
        ]
        # Control run without --set-wind (default setWind=-9 keeps full cis-region).
        suite.step(
            binary,
            [*base_multi, "--target-snp", target_snp, "--out", "cis_control"],
            cwd,
            "set_wind_cis_control",
        )
        _, win_rows = read_strict_table(cwd / "result.msmr", MSM_R_HEADER)
        _, cis_rows = read_strict_table(cwd / "cis_control.msmr", MSM_R_HEADER)
        win_probe_ids = {r["probeID"] for r in win_rows}
        if not win_rows or win_probe_ids != {r["probeID"] for r in cis_rows}:
            raise AssertionError(f"set-wind and control probe sets differ: {win_probe_ids}")
        for r in win_rows:
            if r["topSNP"] != target_snp or int(r["topSNP_bp"]) != target_bp:
                raise AssertionError(
                    f"{r['probeID']}: expected target SNP {target_snp} at {target_bp}, "
                    f"got {r['topSNP']} at {r['topSNP_bp']}"
                )

        win_blocks = parse_snps4msmr(cwd / "result.snps4msmr.list")
        cis_blocks = dict(parse_snps4msmr(cwd / "cis_control.snps4msmr.list"))
        if len(dict(win_blocks)) != len(win_blocks) or set(dict(win_blocks)) != win_probe_ids:
            raise AssertionError("set-wind .snps4msmr.list blocks do not match .msmr probes")

        window_bp = set_wind_kb * 1000
        lower_bp = max(0, target_bp - window_bp)
        upper_bp = target_bp + window_bp
        if lower_bp != target_bp - 10000 or upper_bp != target_bp + 10000:
            raise AssertionError(f"Unexpected window bounds [{lower_bp}, {upper_bp}]")

        win_map = dict(win_blocks)
        if len(win_map) != len(win_blocks):
            raise AssertionError("Duplicate probe blocks in set-wind output")
        for pid, snps_win in win_blocks:
            snps_cis = cis_blocks.get(pid, [])
            if not snps_cis or not snps_win:
                raise AssertionError(f"{pid}: empty window or cis SNP block")
            outside = [
                s
                for s in snps_win
                if not (lower_bp <= snp_bp_by_id[s] <= upper_bp)
            ]
            if outside:
                raise AssertionError(f"{pid}: window SNPs outside [{lower_bp}, {upper_bp}]: {outside}")
            if not set(snps_win).issubset(snps_cis):
                raise AssertionError(f"{pid}: window SNPs {snps_win} not subset of cis SNPs {snps_cis}")
            if len(snps_win) >= len(snps_cis):
                raise AssertionError(
                    f"{pid}: window block size {len(snps_win)} not strictly smaller "
                    f"than full-cis baseline {len(snps_cis)}"
                )

        # The two 'Extracting SNPs...' diagnostics live in ssmr_heidi_func (lines 432-433),
        # which is reached on the dual-BESD e2e --smr-multi route and passes a null outFileName
        # (so no .snps4msmr.list there); plain --smr-multi (smr_multipleSNP_core) applies the
        # same window filter into .snps4msmr.list without printing either message.
        e2e_base = [
            "--bfile",
            bfile,
            "--beqtl-summary",
            gen_besd,
            "--beqtl-summary",
            gen_besd,
            "--smr-multi",
            "--ld-multi-snp",
            "1",
            "--outcome-wind",
            "1000",
            "--target-snp",
            target_snp,
        ]
        win_msg = "Extracting SNPs in a specified window around top-SNP/ref-SNP...."
        cis_msg = "Extracting SNPs in the cis-region...."
        e2e_win = suite.step(
            binary, [*e2e_base, "--set-wind", str(set_wind_kb), "--out", "e2e_win"], cwd, "set_wind_e2e_win"
        )
        e2e_win_text = e2e_win.stdout + "\n" + e2e_win.stderr
        if win_msg not in e2e_win_text or cis_msg in e2e_win_text:
            raise AssertionError("e2e --set-wind run missing specified-window message or printed cis message")
        e2e_ctrl = suite.step(
            binary, [*e2e_base, "--out", "e2e_ctrl"], cwd, "set_wind_e2e_ctrl"
        )
        e2e_ctrl_text = e2e_ctrl.stdout + "\n" + e2e_ctrl.stderr
        if cis_msg not in e2e_ctrl_text or win_msg in e2e_ctrl_text:
            raise AssertionError("e2e control run missing cis-region message or printed window message")

    suite.positive(
        "set_wind_10kb",
        [
            "--bfile",
            bfile,
            "--gwas-summary",
            gen_gwas,
            "--beqtl-summary",
            gen_besd,
            "--smr-multi",
            "--ld-multi-snp",
            "1",
            "--set-wind",
            "10",
            "--target-snp",
            target_snp,
            "--out",
            "result",
        ],
        check_set_wind_10kb,
        stdout_has=("--set-wind 10 kb", f"--target-snp {target_snp}"),
    )

    # ------------------------------------------------------------------
    # 3) --mecs and --nmecs (positive combinations, exact math + query + files).
    # ------------------------------------------------------------------
    all_cp = ["CP_OK", "CP_FEW", "CP_SING"]
    suite.positive(
        "mecs_default_nmecs_diagnostics",
        [
            "--besd-flist",
            fx["mecs_flist"],
            "--mecs",
            "--out",
            "out",
        ],
        make_mecs_checker(
            suite,
            fx,
            nmecs=100,
            pmecs=0.01,
            cis_kb=2000,
            expected_probes=all_cp,
            expect_nmecs_file_probes=all_cp,
            expect_noninv_probes=[],
        ),
        stdout_has=("--mecs", "Performing MeCS analysis", "Only the data in the cis-region"),
    )
    suite.known_observations.append(
        "MeCS probes failing the --nmecs null-SNP threshold are listed in .nmecs<nmecs>.probe.list "
        "and still emit cohort-slot-0 raw beta/SE cells into the output BESD (locked down as current behavior)."
    )

    # For nmecs=5, pmecs=0.01 we verified in exploration: CP_FEW fails MeCS, CP_SING is non-invertible.
    suite.positive(
        "mecs_nmecs5_exact_correlated_meta",
        [
            "--besd-flist",
            fx["mecs_flist"],
            "--mecs",
            "--nmecs",
            "5",
            "--out",
            "out",
        ],
        make_mecs_checker(
            suite,
            fx,
            nmecs=5,
            pmecs=0.01,
            cis_kb=2000,
            expected_probes=all_cp,
            expect_nmecs_file_probes=["CP_FEW"],
            expect_noninv_probes=["CP_SING"],
        ),
        stdout_has=("--mecs", "--nmecs 5", "Estimate the cohort correlation"),
    )

    # With pmecs=0.1 (less strict null cutoff) CP_FEW reaches >=3 null SNPs -> no nmecs file;
    # oracle also derives non-invertible list dynamically and asserts it matches.
    # Compute expected non-invertible dynamically via a preflight check closure wrapper that
    # uses expected_noninv_probes derived from running oracle? Better: compute expected list
    # directly here using a tiny pre-evaluation on a temporary directory is unnecessary; we
    # verified in exploration CP_FEW and CP_SING are non-invertible for nmecs=3, pmecs=0.1.
    suite.positive(
        "mecs_nmecs_pmecs_combination",
        [
            "--besd-flist",
            fx["mecs_flist"],
            "--mecs",
            "--nmecs",
            "3",
            "--pmecs",
            "0.1",
            "--out",
            "out",
        ],
        make_mecs_checker(
            suite,
            fx,
            nmecs=3,
            pmecs=0.1,
            cis_kb=2000,
            expected_probes=all_cp,
            expect_nmecs_file_probes=[],
            expect_noninv_probes=["CP_FEW", "CP_SING"],
        ),
        stdout_has=("--mecs", "--nmecs 3", "--pmecs 1.00e-01"),
    )

    def check_cis_wind_starves_more(snpdef, noninv):
        if len(snpdef) <= 1:
            raise AssertionError(
                f"15kb cis window should starve more probes of null SNPs than 2000kb, got {snpdef}"
            )

    suite.positive(
        "mecs_cis_wind_changes_null_pool",
        [
            "--besd-flist",
            fx["mecs_flist"],
            "--mecs",
            "--nmecs",
            "5",
            "--cis-wind",
            "15",
            "--out",
            "out",
        ],
        make_mecs_checker(
            suite,
            fx,
            nmecs=5,
            pmecs=0.01,
            cis_kb=15,
            expected_probes=all_cp,
            snpdef_extra_check=check_cis_wind_starves_more,
        ),
        stdout_has=("--mecs", "--nmecs 5", "--cis-wind 15 Kb"),
    )

    suite.positive(
        "mecs_extract_probe_filter",
        [
            "--besd-flist",
            fx["mecs_flist"],
            "--mecs",
            "--nmecs",
            "5",
            "--extract-probe",
            fx["mecs_extract_list"],
            "--out",
            "out",
        ],
        make_mecs_checker(
            suite,
            fx,
            nmecs=5,
            pmecs=0.01,
            cis_kb=2000,
            expected_probes=["CP_OK"],
            expect_nmecs_file_probes=[],
            expect_noninv_probes=[],
        ),
        stdout_has=("--mecs", "--extract-probe", "--nmecs 5"),
    )

    # ------------------------------------------------------------------
    # 4) --enable-gwas-comments on --smr-multi (positive + negative control).
    # ------------------------------------------------------------------
    def check_comments(cwd, binary):
        base = [
            "--bfile",
            bfile,
            "--gwas-summary",
            fx["opt_gwas"],
            "--beqtl-summary",
            fx["opt_besd"],
            "--smr-multi",
        ]
        suite.step(binary, [*base, "--out", "clean"], cwd, "cmt_clean")
        # Main scenario argv produced 'result.*' using commented GWAS + flag.
        for suffix in (".msmr", ".snps4msmr.list"):
            clean_bytes = (cwd / f"clean{suffix}").read_bytes()
            result_bytes = (cwd / f"result{suffix}").read_bytes()
            if not clean_bytes or clean_bytes != result_bytes:
                raise AssertionError(f"Commented GWAS with --enable-gwas-comments differs in {suffix}")

        _, rows = read_strict_table(cwd / "result.msmr", MSM_R_HEADER)
        expected_probes = [p["id"] for p in fx["opt_probes"]]
        if sorted(r["probeID"] for r in rows) != sorted(expected_probes):
            raise AssertionError(f"Multi on commented GWAS probe IDs {rows} != {expected_probes}")
        for r in rows:
            if r["topSNP"] != fx["opt_default_target"]:
                raise AssertionError(f"{r['probeID']}: multi topSNP {r['topSNP']} != {fx['opt_default_target']}")
            assert_close(r["b_SMR"], float(r["b_GWAS"]) / float(r["b_eQTL"]), "comments multi b_SMR")
        blocks = parse_snps4msmr(cwd / "result.snps4msmr.list")
        if sorted(p for p, _ in blocks) != sorted(expected_probes):
            raise AssertionError(f"Unexpected .snps4msmr.list probes: {blocks}")

    suite.positive(
        "enable_gwas_comments_smr_multi",
        [
            "--bfile",
            bfile,
            "--gwas-summary",
            fx["opt_gwas_commented"],
            "--beqtl-summary",
            fx["opt_besd"],
            "--smr-multi",
            "--enable-gwas-comments",
            "--out",
            "result",
        ],
        check_comments,
        stdout_has=("--enable-gwas-comments", "Reading GWAS summary data"),
    )

    def check_comments_disabled_no_partial(cwd):
        if (cwd / "result.msmr").exists():
            raise AssertionError("Failed run without --enable-gwas-comments should not write result.msmr")

    suite.negative(
        "enable_gwas_comments_without_flag_fails",
        [
            "--bfile",
            bfile,
            "--gwas-summary",
            fx["opt_gwas_commented"],
            "--beqtl-summary",
            fx["opt_besd"],
            "--smr-multi",
            "--out",
            "result",
        ],
        "ERROR: column number is not correct in row 2!",
        check=check_comments_disabled_no_partial,
        flags=("--enable-gwas-comments",),
    )

    # ------------------------------------------------------------------
    # 5) --est-n on --besd-flist ... --est-n --trans (and route contrasts).
    # ------------------------------------------------------------------
    est_a_besd = read_besd(fx["est_besd_a"])
    est_b_besd = read_besd(fx["est_besd_b"])
    est_a_esi = read_esi(str(fx["est_besd_a"]) + ".esi")
    est_b_esi = read_esi(str(fx["est_besd_b"]) + ".esi")
    est_a_epi = read_epi(str(fx["est_besd_a"]) + ".epi")
    est_b_epi = read_epi(str(fx["est_besd_b"]) + ".epi")

    def expected_est_pairs_from_besd(besd, esi, epi, p_smr=5.0e-8, allowed_probes=None, allowed_snps=None):
        """Replicate get_thres_sets on the float32 BESD values, returning ordered pairs."""
        thres = f32(p_smr)
        # Sparse get_thres_sets iterates probes in EPI order and stored column order
        # (write_sparse_besd stores SNPs sorted by ESI index). For each probe: (ESI order).
        selected = []
        for pi, prow in enumerate(epi):
            pid = prow["id"]
            if allowed_probes is not None and pid not in allowed_probes:
                continue
            for si, srow in enumerate(esi):
                if (pi, si) not in besd["cells"]:
                    continue
                if allowed_snps is not None and srow["id"] not in allowed_snps:
                    continue
                if srow["chr"] != prow["chr"]:
                    continue
                be, se = besd["cells"][(pi, si)]
                z = f32(be / se)
                z2 = f32(z * z)
                if chi2_sf_1df(z2) < thres:
                    selected.append((pid, srow["id"], be, se))
        return selected

    def check_tst_file(tst_path, expected):
        if not tst_path.is_file():
            raise AssertionError(f"Missing fixed est-n file {tst_path}")
        raw_lines = tst_path.read_text(encoding="utf-8").splitlines()
        if not raw_lines or raw_lines[0] != "Probe\tSNP\tb\tse":
            raise AssertionError(f"{tst_path} header must be 'Probe\\tSNP\\tb\\tse': {raw_lines[:1]}")
        data_lines = raw_lines[1:]
        if len(data_lines) != len(expected):
            raise AssertionError(f"{tst_path} rows {len(data_lines)} != expected {len(expected)}")
        actual_keys = []
        for line, (epid, esid, ebe, ese) in zip(data_lines, expected):
            fields = line.split("\t")
            if len(fields) != 4:
                raise AssertionError(f"{tst_path}: malformed tab row {line!r}")
            pid, sid, b_txt, se_txt = fields
            actual_keys.append((pid, sid))
            if (pid, sid) != (epid, esid):
                raise AssertionError(f"{tst_path}: row ({pid},{sid}) != expected ({epid},{esid})")
            # ostream default precision is 6 significant digits.
            assert_close(b_txt, ebe, f"{tst_path} {pid},{sid} b", rel_tol=1e-5, abs_tol=1e-7)
            assert_close(se_txt, ese, f"{tst_path} {pid},{sid} se", rel_tol=1e-5, abs_tol=1e-7)
        return actual_keys

    def assert_main_est_n(cwd, n_est, label):
        main_log = suite.logs_dir / f"{cwd.parent.name}_{cwd.name}_main.log"
        text = main_log.read_text(encoding="utf-8")
        needle = f"The estimated effective population size is: {n_est}"
        if needle not in [line.strip() for line in text.splitlines()]:
            raise AssertionError(f"{label}: {main_log} lacks exact line {needle!r}")

    def check_est_primary(cwd, binary):
        exp = expected_est_pairs_from_besd(est_a_besd, est_a_esi, est_a_epi)
        check_tst_file(cwd / "tst.top.bse.txt", exp)
        if (cwd / "custom_name.tst.top.bse.txt").exists() or (cwd / "custom_name.smr").exists():
            raise AssertionError("est-n should write fixed tst.top.bse.txt, not --out-derived tables")
        n_est, n_raw = ols_est_n([(b, se) for _, _, b, se in exp])
        if not (18000 <= n_est <= 22000):
            raise AssertionError(f"Estimated N {n_est} (raw {n_raw}) far from fixture target 20000")
        assert_main_est_n(cwd, n_est, "est_n_besd_flist_est_n_trans")

    suite.positive(
        "est_n_besd_flist_est_n_trans",
        [
            "--besd-flist",
            fx["est_flist_one"],
            "--est-n",
            "--trans",
            "--out",
            "custom_name",
        ],
        check_est_primary,
        stdout_has=(
            "eQTLs are inluded to estimate the effective population size.",
            "The estimated effective population size is: 19999",
        ),
        stdout_lacks=("Performing SMR analysis",),
    )

    def check_est_extract(cwd, binary):
        allowed_probes = {"EP1"}
        allowed_snps = {s["id"] for s in read_esi(str(fx["est_besd_a"]) + ".esi")[:6]}
        exp = expected_est_pairs_from_besd(
            est_a_besd,
            est_a_esi,
            est_a_epi,
            p_smr=1e-6,
            allowed_probes=allowed_probes,
            allowed_snps=allowed_snps,
        )
        if len(exp) != 6:
            raise AssertionError(f"Expected 6 filtered est-n SNPs, got {len(exp)}")
        check_tst_file(cwd / "tst.top.bse.txt", exp)
        exp_n, _ = ols_est_n([(b, se) for _, _, b, se in exp])
        assert_main_est_n(cwd, exp_n, "est_n_extract_and_threshold_combination")

    suite.positive(
        "est_n_extract_and_threshold_combination",
        [
            "--besd-flist",
            fx["est_flist_one"],
            "--est-n",
            "--trans",
            "--extract-probe",
            fx["est_probe_filter"],
            "--extract-snp",
            fx["est_snp_filter"],
            "--peqtl-smr",
            "1e-6",
            "--out",
            "ignored",
        ],
        check_est_extract,
        stdout_has=("The estimated effective population size is:",),
    )

    def check_est_two(cwd, binary):
        exp_a = expected_est_pairs_from_besd(est_a_besd, est_a_esi, est_a_epi)
        exp_b = expected_est_pairs_from_besd(est_b_besd, est_b_esi, est_b_epi)
        combined = exp_a + exp_b
        check_tst_file(cwd / "tst.top.bse.txt", combined)
        exp_n, _ = ols_est_n([(b, se) for _, _, b, se in combined])
        if abs(exp_n - 20000) > 5:
            raise AssertionError(f"Combined two-file estimated N {exp_n} far from target")
        assert_main_est_n(cwd, exp_n, "est_n_two_besd_flist")

    suite.positive(
        "est_n_two_besd_flist",
        [
            "--besd-flist",
            fx["est_flist_two"],
            "--est-n",
            "--trans",
        ],
        check_est_two,
        stdout_has=("2 eQTL summary file names are included", "The estimated effective population size is:"),
    )

    def check_est_single_besd(cwd, binary):
        exp = expected_est_pairs_from_besd(est_a_besd, est_a_esi, est_a_epi)
        check_tst_file(cwd / "tst.top.bse.txt", exp)
        exp_n, _ = ols_est_n([(b, se) for _, _, b, se in exp])
        assert_main_est_n(cwd, exp_n, "est_n_single_besd_summary_trans")

    suite.positive(
        "est_n_single_besd_summary_trans",
        [
            "--beqtl-summary",
            fx["est_besd_a"],
            "--est-n",
            "--trans",
        ],
        check_est_single_besd,
        stdout_has=("The estimated effective population size is: 19999",),
    )

    def check_est_order_reversed(cwd, binary):
        # --est-n --besd-flist list --trans: --besd-flist after --est-n sets combineFlg=true,
        # so dispatch takes combineBesd instead of est_effect_splsize.
        if (cwd / "tst.top.bse.txt").exists():
            raise AssertionError("Reversed --est-n --besd-flist order must NOT write tst.top.bse.txt")
        combined_prefix = cwd / "combined"
        for suffix in (".besd", ".esi", ".epi", ".summary"):
            path = Path(str(combined_prefix) + suffix)
            if not path.is_file() or path.stat().st_size == 0:
                raise AssertionError(f"Reversed order combineBesd output missing {path}")
        # Validate combined BESD is queryable and contains expected ESI/EPI SNP/probe union.
        q_prefix = cwd / "combined_query"
        suite.step(binary, ["--beqtl-summary", combined_prefix, "--query", "1", "--out", q_prefix], cwd, "comb_q")
        validate_besd(combined_prefix, Path(str(q_prefix) + ".txt"), [])
        _, crows = read_table(Path(str(q_prefix) + ".txt"))
        if not crows:
            raise AssertionError("Combined BESD from reversed --est-n order has no queryable cells")

    suite.positive(
        "est_n_order_reversed_routes_to_combine",
        [
            "--est-n",
            "--besd-flist",
            fx["est_flist_one"],
            "--trans",
            "--out",
            "combined",
        ],
        check_est_order_reversed,
        stdout_has=("Total", "SNP"),
        stdout_lacks=("estimated effective population size is:",),
    )

    suite.negative(
        "est_n_without_trans_routes_to_smr",
        [
            "--besd-flist",
            fx["est_flist_one"],
            "--est-n",
            "--out",
            "unused",
        ],
        "ERROR: please input Plink file or LD file for the SMR analysis using the flag --bfile or --bld.",
    )

    # ------------------------------------------------------------------
    # 6) --opt-selection: max|z_e| vs max|z_SMR| (zxy2 score) target change.
    # ------------------------------------------------------------------
    def check_opt_target(cwd, binary):
        def run_pair(extra, prefix):
            suite.step(
                binary,
                [
                    "--bfile",
                    bfile,
                    "--gwas-summary",
                    fx["opt_gwas"],
                    "--beqtl-summary",
                    fx["opt_besd"],
                    "--smr",
                    "--thread-num",
                    "1",
                    *extra,
                    "--out",
                    prefix,
                ],
                cwd,
                prefix,
            )
            return validate_smr(cwd / f"{prefix}.smr")

        base_rows = run_pair(["--heidi-off"], "base_heidi_off")
        opt_rows = run_pair(["--heidi-off", "--opt-selection"], "opt_heidi_off")
        base_map = {r["probeID"]: r for r in base_rows}
        opt_map = {r["probeID"]: r for r in opt_rows}
        expected_ids = {p["id"] for p in fx["opt_probes"]}
        if set(base_map) != expected_ids or set(opt_map) != expected_ids:
            raise AssertionError("opt-selection runs must report all three fixture probes")
        for pid in sorted(expected_ids):
            br, orow = base_map[pid], opt_map[pid]
            if br["topSNP"] != fx["opt_default_target"]:
                raise AssertionError(f"{pid}: default topSNP {br['topSNP']} != {fx['opt_default_target']}")
            if orow["topSNP"] != fx["opt_best_target"]:
                raise AssertionError(f"{pid}: --opt-selection topSNP {orow['topSNP']} != {fx['opt_best_target']}")
            if br["topSNP"] == orow["topSNP"]:
                raise AssertionError(f"{pid}: --opt-selection did not change target SNP")
            # Verify numeric target change in b_SMR and eQTL beta.
            if math.isclose(float(br["b_eQTL"]), float(orow["b_eQTL"]), rel_tol=1e-6):
                raise AssertionError(f"{pid}: b_eQTL did not change with target SNP")
            assert_close(orow["p_eQTL"], chi2_sf_1df((float(orow["b_eQTL"]) / float(orow["se_eQTL"])) ** 2), f"{pid} p_eQTL", rel_tol=2e-5)

        # Also check with HEIDI enabled (main run uses default without --heidi-off).
        main_rows = validate_smr(cwd / "result.smr")
        for r in main_rows:
            if r["topSNP"] != fx["opt_best_target"]:
                raise AssertionError(f"Main --opt-selection row target {r['topSNP']} != {fx['opt_best_target']}")
            if r["p_HEIDI"] == "NA" and r["nsnp_HEIDI"] != "NA":
                raise AssertionError("Malformed HEIDI columns")

    suite.positive(
        "opt_selection_changes_target",
        [
            "--bfile",
            bfile,
            "--gwas-summary",
            fx["opt_gwas"],
            "--beqtl-summary",
            fx["opt_besd"],
            "--smr",
            "--opt-selection",
            "--out",
            "result",
        ],
        check_opt_target,
        stdout_has=("selecting candidiate instrument", "We pick up SNP"),
    )

    def check_opt_heidi_on(cwd, binary):
        rows = validate_smr(cwd / "with_heidi.smr")
        for r in rows:
            if r["topSNP"] != fx["opt_best_target"]:
                raise AssertionError("opt-selection with HEIDI enabled chose wrong target")

    suite.positive(
        "opt_selection_without_heidi_off",
        [
            "--bfile",
            bfile,
            "--gwas-summary",
            fx["opt_gwas"],
            "--beqtl-summary",
            fx["opt_besd"],
            "--smr",
            "--opt-selection",
            "--out",
            "with_heidi",
        ],
        check_opt_heidi_on,
    )

    def check_opt_threshold(cwd, binary):
        suite.step(
            binary,
            [
                "--bfile",
                bfile,
                "--gwas-summary",
                fx["opt_gwas"],
                "--beqtl-summary",
                fx["opt_besd"],
                "--smr",
                "--heidi-off",
                "--opt-selection",
                "--peqtl-smr",
                "1e-20",
                "--out",
                "relaxed",
            ],
            cwd,
            "opt_relaxed",
        )
        relaxed = validate_smr(cwd / "relaxed.smr")
        for r in relaxed:
            if r["topSNP"] != fx["opt_best_target"]:
                raise AssertionError("At --peqtl-smr 1e-20 SNP_OPT (z=12, p~3.5e-33) should pass")

    def check_opt_peqtl_combined(cwd, binary):
        # At 1e-40 SNP_OPT (z_e=12, p~3.5e-33) is excluded from z_candid, while SNP_E
        # (z_e=20) and SNP2 (z_e=15, tiny z_y) remain -> max zxy2 reverts to SNP_E.
        rows = validate_smr(cwd / "result.smr")
        for r in rows:
            if r["topSNP"] != fx["opt_default_target"]:
                raise AssertionError(
                    f"Strict --peqtl-smr 1e-40 should filter out SNP_OPT and pick "
                    f"{fx['opt_default_target']}, got {r['topSNP']}"
                )
        check_opt_threshold(cwd, binary)

    suite.positive(
        "opt_selection_peqtl_candidate_filter",
        [
            "--bfile",
            bfile,
            "--gwas-summary",
            fx["opt_gwas"],
            "--beqtl-summary",
            fx["opt_besd"],
            "--smr",
            "--opt-selection",
            "--heidi-off",
            "--peqtl-smr",
            "1e-40",
            "--out",
            "result",
        ],
        check_opt_peqtl_combined,
        stdout_has=("selecting candidiate instrument",),
    )

    # ------------------------------------------------------------------
    # 7) Positive coverage for LD bounds, peqtl-heidi, max_num_ld,
    #    heidi-skip-thresh and heidi-mtd on the plain --smr route.
    # ------------------------------------------------------------------
    heidi_common = [
        "--bfile",
        bfile,
        "--gwas-summary",
        gen_gwas,
        "--beqtl-summary",
        gen_besd,
        "--smr",
        "--thread-num",
        "1",
    ]
    gen_dense_prefix = suite.input_dir / "gen_dense_besd"
    run_command(
        [
            str(binary),
            "--qfile",
            fx["gen"] / "eqtl.qfile",
            "--make-besd-dense",
            "--out",
            gen_dense_prefix,
        ],
        suite.logs_dir / "make_gen_dense_besd.log",
    )
    gen_dense_besd_data = read_besd(gen_dense_prefix)
    gen_dense_esi = read_esi(str(gen_dense_prefix) + ".esi")
    gen_dense_epi = read_epi(str(gen_dense_prefix) + ".epi")
    gen_manifest = json.loads((fx["gen"] / "manifest.json").read_text(encoding="utf-8"))
    gen_gwas_snps = read_gwas_se_valid_snps(gen_gwas)
    gen_snp_row_by_id = {row["id"]: i for i, row in enumerate(gen_manifest["snp"])}
    gen_pair_r = make_dosage_pair_r(gen_manifest["dosages"])
    base_nsnp_expected = {"PROBE1": 10, "PROBE2": 11, "PROBE3": 10, "PROBE4": 10}

    def check_pruning_against_oracle(expected_map, p_hetero, ld_top, ld_min, expect_increase=False):
        def check(cwd, binary):
            oracle_nsnp, _ = heidi_new_survivor_counts(
                gen_dense_besd_data,
                gen_dense_esi,
                gen_dense_epi,
                gen_gwas_snps,
                gen_snp_row_by_id,
                gen_pair_r,
                p_hetero=p_hetero,
                ld_top=ld_top,
                ld_min=ld_min,
            )
            if oracle_nsnp != expected_map:
                raise AssertionError(f"Independent survivor oracle {oracle_nsnp} != expected {expected_map}")

            suite.step(binary, [*heidi_common, "--out", "prune_base_inner"], cwd, "prune_base")
            base_map = {r["probeID"]: r for r in validate_smr(cwd / "prune_base_inner.smr")}
            rows = validate_smr(cwd / "result.smr")
            row_map = {r["probeID"]: r for r in rows}
            try:
                base_nsnp = {}
                for pid, br in base_map.items():
                    if br["p_HEIDI"] != "NA" and br["nsnp_HEIDI"] != "NA":
                        base_nsnp[pid] = int(br["nsnp_HEIDI"])
                if base_nsnp != base_nsnp_expected:
                    raise AssertionError(f"Baseline nsnp map {base_nsnp} != {base_nsnp_expected}")
                if set(row_map) != set(base_map) or len(rows) != len(base_map):
                    raise AssertionError("Pruning run must preserve the baseline probe set")
                for pid, row in row_map.items():
                    if row["p_HEIDI"] == "NA" or row["nsnp_HEIDI"] != str(expected_map[pid]):
                        raise AssertionError(
                            f"{pid}: nsnp_HEIDI {row['nsnp_HEIDI']} != oracle {expected_map[pid]} "
                            f"or p_HEIDI NA ({row['p_HEIDI']})"
                        )
                    br = base_map[pid]
                    for col in ("topSNP", "b_SMR", "se_SMR", "p_SMR"):
                        if row[col] != br[col]:
                            raise AssertionError(f"{pid}: SMR {col} changed from {br[col]} to {row[col]}")
                    if expect_increase and int(row["nsnp_HEIDI"]) < base_nsnp[pid]:
                        raise AssertionError(f"{pid}: nsnp_HEIDI decreased below baseline")
                if expect_increase and sum(int(r["nsnp_HEIDI"]) for r in rows) <= sum(base_nsnp.values()):
                    raise AssertionError("--peqtl-heidi 0.5 should increase total HEIDI nsnp over baseline")
            finally:
                clean_smr_outputs(cwd / "prune_base_inner")

        return check

    suite.positive(
        "ld_upper_limit_r2_pruning",
        [*heidi_common, "--ld-upper-limit", "0.3", "--out", "result"],
        check_pruning_against_oracle(
            {"PROBE1": 5, "PROBE2": 6, "PROBE3": 5, "PROBE4": 5},
            p_hetero=1.5654e-3,
            ld_top=0.3,
            ld_min=0.05,
        ),
    )

    suite.positive(
        "ld_lower_limit_r2_pruning",
        [*heidi_common, "--ld-lower-limit", "0.2", "--out", "result"],
        check_pruning_against_oracle(
            {"PROBE1": 9, "PROBE2": 6, "PROBE3": 9, "PROBE4": 9},
            p_hetero=1.5654e-3,
            ld_top=0.9,
            ld_min=0.2,
        ),
    )

    suite.positive(
        "peqtl_heidi_loose_increases_nsnp",
        [*heidi_common, "--peqtl-heidi", "0.5", "--out", "result"],
        check_pruning_against_oracle(
            {"PROBE1": 11, "PROBE2": 13, "PROBE3": 11, "PROBE4": 10},
            p_hetero=0.5,
            ld_top=0.9,
            ld_min=0.05,
            expect_increase=True,
        ),
    )

    # --max_num_ld caps z-passing SNPs before LD filtering in heidi_test_new.
    # With 600 SNPs, >500 SNPs pass --peqtl-heidi 0.8 on every probe, so run A
    # (cap 500) retains 500 SNPs while run B (cap 1000) retains all passing SNPs.
    # --ld-lower-limit 1e-9 keeps the LD filter branch active (avoiding stale-index
    # indexing when LD filtering is skipped) while removing zero z-passing SNPs.
    gen600_dir = suite.input_dir / "gen600"
    run_command(
        [
            sys.executable,
            str(GENERATOR),
            "--output-dir",
            str(gen600_dir),
            "--seed",
            "42",
            "--snps",
            "600",
        ],
        suite.logs_dir / "generate_synthetic_600.log",
    )
    dense600_prefix = suite.input_dir / "gen600_dense"
    run_command(
        [
            str(binary),
            "--qfile",
            gen600_dir / "eqtl.qfile",
            "--make-besd-dense",
            "--out",
            dense600_prefix,
        ],
        suite.logs_dir / "make_gen600_dense_besd.log",
    )
    dense600_besd_data = read_besd(dense600_prefix)
    if dense600_besd_data["type"] != DENSE_FILE_TYPE_3:
        raise AssertionError(f"Expected dense BESD from --make-besd-dense, got {dense600_besd_data['type']}")
    dense600_esi = read_esi(str(dense600_prefix) + ".esi")
    dense600_epi = read_epi(str(dense600_prefix) + ".epi")
    manifest600 = json.loads((gen600_dir / "manifest.json").read_text(encoding="utf-8"))
    gwas600_snps = read_gwas_se_valid_snps(gen600_dir / "gwas.ma")
    snp600_row_by_id = {row["id"]: i for i, row in enumerate(manifest600["snp"])}
    pair_r_600 = make_dosage_pair_r(manifest600["dosages"])

    s4_common = [
        "--bfile",
        gen600_dir / "reference",
        "--gwas-summary",
        gen600_dir / "gwas.ma",
        "--beqtl-summary",
        dense600_prefix,
        "--smr",
        "--cis-wind",
        "10000",
        "--peqtl-heidi",
        "0.8",
        "--ld-lower-limit",
        "1e-9",
        "--ld-upper-limit",
        "1",
        "--heidi-max-m",
        "2000",
        "--heidi-min-m",
        "3",
        "--thread-num",
        "1",
    ]

    def check_max_num_ld(cwd, binary):
        # Expected passing-SNP counts computed independently from dense BESD.
        thresh = qchisq_upper_tail_1df(0.8)
        expected_pass = {}
        for pi, probe in enumerate(dense600_epi):
            cnt = 0
            for si, snp in enumerate(dense600_esi):
                if (pi, si) not in dense600_besd_data["cells"]:
                    continue
                if snp["chr"] != probe["chr"] or abs(snp["bp"] - probe["bp"]) > 10000 * 1000:
                    continue
                beta, se = dense600_besd_data["cells"][pi, si]
                if abs(se + 9.0) <= 1e-6 or snp["id"] not in gwas600_snps:
                    continue
                if (beta / se) ** 2 - thresh > 1e-6:
                    cnt += 1
            expected_pass[probe["id"]] = cnt
        if any(cnt <= 500 for cnt in expected_pass.values()):
            raise AssertionError(f"Fixture must yield >500 passing SNPs per probe, got {expected_pass}")

        oracle_a, _ = heidi_new_survivor_counts(
            dense600_besd_data, dense600_esi, dense600_epi, gwas600_snps,
            snp600_row_by_id, pair_r_600, p_hetero=0.8, ld_top=1.0, ld_min=1e-9,
            cis_wind_kb=10000, max_num_ld=500, opt_hetero=2000,
        )
        oracle_b, _ = heidi_new_survivor_counts(
            dense600_besd_data, dense600_esi, dense600_epi, gwas600_snps,
            snp600_row_by_id, pair_r_600, p_hetero=0.8, ld_top=1.0, ld_min=1e-9,
            cis_wind_kb=10000, max_num_ld=1000, opt_hetero=2000,
        )
        if oracle_a != {pid: 500 for pid in expected_pass}:
            raise AssertionError(f"Oracle run A {oracle_a} != all 500")
        if oracle_b != expected_pass:
            raise AssertionError(f"Oracle run B {oracle_b} != passing counts {expected_pass}")

        suite.step(
            binary,
            [*s4_common, "--max_num_ld", "500", "--out", "cap500_inner"],
            cwd,
            "max_num_ld_500",
        )
        suite.step(
            binary,
            [*s4_common, "--max_num_ld", "1000", "--out", "cap1000_inner"],
            cwd,
            "max_num_ld_1000",
        )
        rows_a = {r["probeID"]: r for r in validate_smr(cwd / "cap500_inner.smr")}
        rows_b = {r["probeID"]: r for r in validate_smr(cwd / "cap1000_inner.smr")}
        try:
            if set(rows_a) != set(expected_pass) or set(rows_b) != set(expected_pass):
                raise AssertionError(f"max_num_ld runs changed probe set: {sorted(rows_a)}")
            for pid in expected_pass:
                ra, rb = rows_a[pid], rows_b[pid]
                if ra["nsnp_HEIDI"] != "500":
                    raise AssertionError(f"{pid}: run A nsnp_HEIDI {ra['nsnp_HEIDI']} != 500")
                if rb["nsnp_HEIDI"] != str(expected_pass[pid]) or int(rb["nsnp_HEIDI"]) <= 500:
                    raise AssertionError(
                        f"{pid}: run B nsnp_HEIDI {rb['nsnp_HEIDI']} != expected {expected_pass[pid]} (>500)"
                    )
                # Note: p_HEIDI on 500+ unpruned SNPs here is numerically unstable
                # (heterogeneous ratios and near-singular covariance make the
                # saddlepoint/chi-square approximation return varying values or
                # negative/NaN -> NA across identical runs on the same binary).
                # nsnp_HEIDI is exact and deterministic, so only nsnp_HEIDI and
                # SMR columns are asserted for the large cap comparison.
                for col in ("topSNP", "b_SMR", "se_SMR", "p_SMR"):
                    if ra[col] != rb[col]:
                        raise AssertionError(f"{pid}: max_num_ld changed SMR {col}")
        finally:
            clean_smr_outputs(cwd / "cap500_inner")
            clean_smr_outputs(cwd / "cap1000_inner")

    # Main artifact runs with --heidi-off because p_HEIDI on 500+ weakly LD-pruned
    # SNPs is numerically ill-conditioned and non-deterministic across runs;
    # the HEIDI-enabled cap assertions above run on both binaries inside check.
    suite.positive(
        "max_num_ld_cap_500_vs_1000",
        [*s4_common, "--max_num_ld", "500", "--heidi-off", "--out", "result"],
        check_max_num_ld,
    )

    def check_skip_thresh(cwd, binary):
        suite.step(binary, [*heidi_common, "--out", "skip_base_inner"], cwd, "skip_base")
        base_rows = validate_smr(cwd / "skip_base_inner.smr")
        rows = validate_smr(cwd / "result.smr")
        try:
            if not rows or not base_rows:
                raise AssertionError("Expected non-empty SMR output rows")
            if [r["probeID"] for r in rows] != [r["probeID"] for r in base_rows]:
                raise AssertionError("--heidi-skip-thresh 0 should preserve probeID set and order")
            for r in rows:
                if r["p_HEIDI"] != "NA" or r["nsnp_HEIDI"] != "NA":
                    raise AssertionError(f"--heidi-skip-thresh 0 should leave HEIDI NA: {r}")
            if any(br["p_HEIDI"] == "NA" or br["nsnp_HEIDI"] == "NA" for br in base_rows):
                raise AssertionError("Baseline should have non-NA HEIDI columns")
        finally:
            clean_smr_outputs(cwd / "skip_base_inner")

    suite.positive(
        "heidi_skip_thresh_plain_smr",
        [*heidi_common, "--heidi-skip-thresh", "0", "--out", "result"],
        check_skip_thresh,
    )

    skip_msg = "INFO: HEIDI test is skipped because the number of SNPs"

    def check_mtd0_skip_message(cwd, binary):
        main_rows = validate_smr(cwd / "result.smr")
        if not main_rows:
            raise AssertionError("Legacy --heidi-mtd 0 run produced no rows")
        for r in main_rows:
            if r["p_HEIDI"] != "NA" or r["nsnp_HEIDI"] != "NA":
                raise AssertionError(f"--heidi-min-m 100 should make HEIDI NA: {r}")
        # New default (no --heidi-mtd) returns NA without the legacy skip message.
        res_new = suite.step(
            binary,
            [*heidi_common, "--heidi-min-m", "100", "--out", "mtd_default_inner"],
            cwd,
            "mtd_default",
        )
        try:
            new_text = res_new.stdout + "\n" + res_new.stderr
            if skip_msg in new_text:
                raise AssertionError("Default heidi_test_new must not print the legacy skip message")
            new_rows = validate_smr(cwd / "mtd_default_inner.smr")
            if [r["probeID"] for r in new_rows] != [r["probeID"] for r in main_rows]:
                raise AssertionError("Default HEIDI run probe set differs from --heidi-mtd 0 run")
            for r in new_rows:
                if r["p_HEIDI"] != "NA" or r["nsnp_HEIDI"] != "NA":
                    raise AssertionError(f"Default heidi_test_new with min-m 100 should be NA: {r}")
        finally:
            clean_smr_outputs(cwd / "mtd_default_inner")

    suite.positive(
        "heidi_mtd0_smr_skip_message",
        [*heidi_common, "--heidi-min-m", "100", "--heidi-mtd", "0", "--out", "result"],
        check_mtd0_skip_message,
        stdout_has=(skip_msg,),
    )

    return suite


def verify_ledger_mapping(executed_cases):
    expected_pairs = {}
    for flag, pairs in LEDGER_CASES_BY_FLAG.items():
        for scenario, kind in pairs:
            key = (scenario, kind)
            expected_pairs.setdefault(key, set()).add(flag)
    for (scenario, kind), flags in expected_pairs.items():
        if scenario not in executed_cases:
            raise AssertionError(f"Ledger-listed scenario did not execute: {scenario}")
        actual_kind = executed_cases[scenario][0]
        if actual_kind != kind:
            raise AssertionError(f"{scenario}: executed kind {actual_kind} != ledger kind {kind}")
        for flag in flags:
            if flag not in executed_cases[scenario][1]:
                raise AssertionError(f"{scenario} is not associated with mapped flag {flag}")


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--smr", required=True, type=Path)
    parser.add_argument(
        "--reference",
        type=Path,
        default=os.environ.get("SMR_REFERENCE_BINARY") or None,
    )
    parser.add_argument("--work-dir", required=True, type=Path)
    args = parser.parse_args()

    smr_bin = args.smr.resolve()
    if not smr_bin.is_file():
        parser.error(f"--smr binary not found: {smr_bin}")
    ref_bin = args.reference.resolve() if args.reference else None
    if ref_bin is not None and not ref_bin.is_file():
        parser.error(f"--reference binary not found: {ref_bin}")

    suite = run_suite(smr_bin, ref_bin, args.work_dir.resolve())
    missing = REQUIRED_FLAGS - suite.covered_flags
    if missing:
        raise AssertionError(f"Required flags not covered in main scenario argv: {sorted(missing)}")
    verify_ledger_mapping(suite.executed_cases)

    summary = {
        "smr": str(smr_bin),
        "reference": str(ref_bin) if ref_bin else None,
        "positive_scenarios": suite.positive_count,
        "negative_scenarios": suite.negative_count,
        "reference_byte_compared_scenarios": suite.reference_checked,
        "required_flags": sorted(REQUIRED_FLAGS),
        "executed_cases": {
            name: {"kind": kind, "flags": sorted(flags)}
            for name, (kind, flags) in sorted(suite.executed_cases.items())
        },
        "ledger_cases_by_flag": LEDGER_CASES_BY_FLAG,
        "behavior_observations": suite.known_observations,
    }
    summary_path = suite.root / "summary.json"
    summary_path.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(f"Remaining-flag regression passed: {suite.positive_count} positive, {suite.negative_count} negative scenarios.")
    if ref_bin is not None:
        print(f"Reference artifact byte comparison passed for {suite.reference_checked} positive scenarios.")
    else:
        print("Reference byte comparison skipped (pass --reference or SMR_REFERENCE_BINARY).")
    print(f"Summary and ledger case mapping: {summary_path}")


if __name__ == "__main__":
    main()
